//! The annotation compiler: GTF → transcript/gene models arranged for molecule-compatibility
//! queries.
//!
//! This is the half of replay that changes per annotation; the archive side never changes. The
//! model deliberately contains only what STAR's own assignment consults: each transcript's strand
//! and exon structure, and each gene's identity. It contains no sequence-derived fields.

pub mod assign;
pub mod intent;
pub mod segments;

use anyhow::{bail, Context, Result};
use hashbrown::HashMap as FxHashMap;
use rayon::prelude::*;
use std::io::{Read, Write};
use std::path::Path;

const COMPILED_MAGIC: [u8; 8] = *b"GRVLXAIC";
const COMPILED_VERSION: u32 = 2;
const COMPILED_VERSION_WITHOUT_IDENTIFIERS: u32 = 1;
const COMPILED_HEADER_LEN: usize = 8 + 4 + 8 + 32;

/// Hash exactly the bytes consumed by an annotation parser. This keeps content binding on the
/// same open file description without adding a separate full-file read before parsing.
struct DigestingReader<R> {
    inner: R,
    hasher: blake3::Hasher,
}

impl<R> DigestingReader<R> {
    fn new(inner: R) -> Self {
        Self {
            inner,
            hasher: blake3::Hasher::new(),
        }
    }

    fn digest(self) -> String {
        format!("blake3:{}", self.hasher.finalize().to_hex())
    }
}

impl<R: Read> Read for DigestingReader<R> {
    fn read(&mut self, buffer: &mut [u8]) -> std::io::Result<usize> {
        let read = self.inner.read(buffer)?;
        self.hasher.update(&buffer[..read]);
        Ok(read)
    }
}

/// Half-open exon `[start, end)`, 0-based, matching `evidence_io::Block` conventions.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Exon {
    pub start: u32,
    pub end: u32,
}

/// One exon record exactly as it appeared in the source annotation. Assignment uses the merged
/// exons in [`Transcript::exons`]; identifier resolution uses these unmerged records so an
/// `exon_id` never acquires the union of a touching or overlapping neighbour's coordinates.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SourceExon {
    pub interval: Exon,
    pub id: Option<String>,
}

#[derive(Debug, Clone)]
pub struct Transcript {
    pub gene: u32,
    pub chrom: u32,
    pub strand_rev: bool,
    /// Exons sorted by start; genomic order regardless of transcript orientation.
    pub exons: Vec<Exon>,
}

impl Transcript {
    pub fn span(&self) -> (u32, u32) {
        (
            self.exons.first().map(|e| e.start).unwrap_or(0),
            self.exons.last().map(|e| e.end).unwrap_or(0),
        )
    }
}

pub struct Annotation {
    pub gene_ids: Vec<String>,
    pub gene_names: Vec<String>,
    /// Stable transcript identifiers, parallel to [`Self::transcripts`]. Legacy compiled v1
    /// annotations contain `None` because that format did not retain transcript identity.
    pub transcript_ids: Vec<Option<String>>,
    /// Exact, unmerged source exon records, parallel to [`Self::transcripts`]. Legacy compiled v1
    /// annotations contain empty vectors because that format did not retain exon identity.
    pub source_exons: Vec<Vec<SourceExon>>,
    pub transcripts: Vec<Transcript>,
    /// Chromosome name → id, as encountered in the GTF. Callers must translate BAM reference ids
    /// through names, never assume the orders coincide.
    pub chrom_ids: FxHashMap<String, u32>,
    /// Per chromosome: transcript indices sorted by span start, with a running maximum of span
    /// ends alongside — the classic augmented array for stabbing queries without a tree.
    index: FxHashMap<u32, ChromIndex>,
}

#[derive(Debug, PartialEq, Eq)]
struct ChromIndex {
    starts: Vec<u32>,
    /// Span end per entry, parallel to `starts` — the overlap test reads these flat arrays
    /// instead of chasing into each Transcript (a cache miss per candidate in the hot walk).
    ends: Vec<u32>,
    max_end_prefix: Vec<u32>,
    tx: Vec<u32>,
}

fn build_index(transcripts: &[Transcript]) -> FxHashMap<u32, ChromIndex> {
    let mut index: FxHashMap<u32, ChromIndex> = FxHashMap::new();
    let mut by_chrom: FxHashMap<u32, Vec<u32>> = FxHashMap::new();
    for (i, t) in transcripts.iter().enumerate() {
        by_chrom.entry(t.chrom).or_default().push(i as u32);
    }
    for (chrom, mut txs) in by_chrom {
        txs.sort_by_key(|&i| transcripts[i as usize].span().0);
        let starts: Vec<u32> = txs
            .iter()
            .map(|&i| transcripts[i as usize].span().0)
            .collect();
        let ends: Vec<u32> = txs
            .iter()
            .map(|&i| transcripts[i as usize].span().1)
            .collect();
        let mut max_end_prefix = Vec::with_capacity(txs.len());
        let mut m = 0u32;
        for &i in &txs {
            m = m.max(transcripts[i as usize].span().1);
            max_end_prefix.push(m);
        }
        index.insert(
            chrom,
            ChromIndex {
                starts,
                ends,
                max_end_prefix,
                tx: txs,
            },
        );
    }
    index
}

fn push_u32(out: &mut Vec<u8>, value: usize, label: &str) -> Result<()> {
    out.extend_from_slice(
        &u32::try_from(value)
            .with_context(|| format!("{label} exceeds compiled-annotation u32 limit"))?
            .to_le_bytes(),
    );
    Ok(())
}

fn push_string(out: &mut Vec<u8>, value: &str, label: &str) -> Result<()> {
    push_u32(out, value.len(), label)?;
    out.extend_from_slice(value.as_bytes());
    Ok(())
}

/// Whether to load the identifiers of transcripts and exons.
#[derive(Clone, Copy, PartialEq, Eq)]
enum Identifiers {
    Read,
    Skip,
}

struct CompiledCursor<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl<'a> CompiledCursor<'a> {
    fn new(bytes: &'a [u8]) -> Self {
        Self { bytes, at: 0 }
    }

    fn take(&mut self, n: usize, label: &str) -> Result<&'a [u8]> {
        let end = self
            .at
            .checked_add(n)
            .context("compiled annotation offset overflow")?;
        if end > self.bytes.len() {
            bail!("truncated compiled annotation while reading {label}");
        }
        let out = &self.bytes[self.at..end];
        self.at = end;
        Ok(out)
    }

    fn u8(&mut self, label: &str) -> Result<u8> {
        Ok(self.take(1, label)?[0])
    }

    fn u32(&mut self, label: &str) -> Result<u32> {
        Ok(u32::from_le_bytes(self.take(4, label)?.try_into().unwrap()))
    }

    fn count(&mut self, label: &str, minimum_bytes_per_item: usize) -> Result<usize> {
        let count = self.u32(label)? as usize;
        let remaining = self.bytes.len() - self.at;
        if count > remaining / minimum_bytes_per_item {
            bail!(
                "compiled annotation {label} {count} cannot fit in the remaining {remaining} bytes"
            );
        }
        Ok(count)
    }

    fn string(&mut self, label: &str) -> Result<String> {
        let n = self.u32(label)? as usize;
        let bytes = self.take(n, label)?;
        Ok(std::str::from_utf8(bytes)
            .with_context(|| format!("compiled annotation {label} is not UTF-8"))?
            .to_owned())
    }

    /// Step over the identifiers of one transcript.
    fn skip_identifiers(&mut self) -> Result<()> {
        if self.u8("transcript id presence")? != 0 {
            self.skip_string("transcript id")?;
        }
        for _ in 0..self.count("source exon count", 9)? {
            self.take(8, "source exon")?;
            if self.u8("source exon id presence")? != 0 {
                self.skip_string("exon id")?;
            }
        }
        Ok(())
    }

    fn skip_string(&mut self, label: &str) -> Result<()> {
        let n = self.u32(label)? as usize;
        self.take(n, label).map(|_| ())
    }

    fn finish(self) -> Result<()> {
        if self.at != self.bytes.len() {
            bail!(
                "compiled annotation payload has {} trailing bytes",
                self.bytes.len() - self.at
            );
        }
        Ok(())
    }
}

#[cfg_attr(not(test), allow(dead_code))]
fn attr<'a>(attrs: &'a str, key: &str) -> Option<&'a str> {
    // str shim over the byte scanner, kept for the tests.
    attr_b(attrs.as_bytes(), key.as_bytes()).and_then(|v| std::str::from_utf8(v).ok())
}

/// Decimal u32 from ASCII bytes; `None` on anything else (mirrors `str::parse::<u32>` failures).
fn parse_u32(b: &[u8]) -> Option<u32> {
    if b.is_empty() {
        return None;
    }
    let mut v: u32 = 0;
    for &c in b {
        if !c.is_ascii_digit() {
            return None;
        }
        v = v.checked_mul(10)?.checked_add((c - b'0') as u32)?;
    }
    Some(v)
}

/// GTF attributes: `key "value"; key "value";`. A byte scan beats both a regex and per-line
/// UTF-8 validation here — this parser sees ~1.7M exon lines per annotation (GTF is ASCII).
fn attr_b<'a>(attrs: &'a [u8], key: &[u8]) -> Option<&'a [u8]> {
    let mut rest = attrs;
    while let Some(p) = rest.windows(key.len()).position(|w| w == key) {
        let after = &rest[p + key.len()..];
        if p == 0 || rest[p - 1] == b';' || rest[p - 1].is_ascii_whitespace() {
            let after = &after[after.iter().take_while(|b| b.is_ascii_whitespace()).count()..];
            if let Some(stripped) = after.strip_prefix(b"\"") {
                if let Some(q) = stripped.iter().position(|&b| b == b'"') {
                    return Some(&stripped[..q]);
                }
            }
        }
        rest = &rest[p + key.len()..];
    }
    None
}

/// Bytes read from a GTF at a time, and the size of the pieces parsed in parallel.
const GTF_BATCH: usize = 128 << 20;
const GTF_PIECE: usize = 2 << 20;

/// Whole lines of a file, followed by the start of the line the last read ended in.
#[derive(Default)]
struct LineBatch {
    bytes: Vec<u8>,
    /// End of the last complete line.
    end: usize,
}

impl LineBatch {
    fn lines(&self) -> &[u8] {
        &self.bytes[..self.end]
    }

    fn rest(&self) -> &[u8] {
        &self.bytes[self.end..]
    }

    fn start_with(&mut self, rest: &[u8]) {
        self.bytes.clear();
        self.bytes.extend_from_slice(rest);
        self.end = 0;
    }

    /// Read `size` bytes, and more if they do not hold a complete line. The last line of the file
    /// may lack its line end.
    fn fill(&mut self, reader: &mut impl Read, size: usize) -> Result<()> {
        self.bytes.reserve(size);
        loop {
            let before = self.bytes.len();
            let read = reader.by_ref().take(size as u64).read_to_end(&mut self.bytes)?;
            if read < size {
                self.end = self.bytes.len();
                return Ok(());
            }
            if let Some(at) = self.bytes[before..].iter().rposition(|&b| b == b'\n') {
                self.end = before + at + 1;
                return Ok(());
            }
        }
    }
}

/// Split whole lines into ranges of about `size` bytes that end at line ends.
fn line_ranges(mut data: &[u8], size: usize) -> Vec<&[u8]> {
    let mut ranges = Vec::with_capacity(data.len() / size + 1);
    while data.len() > size {
        let Some(at) = data[size..].iter().position(|&b| b == b'\n') else {
            break;
        };
        let (range, rest) = data.split_at(size + at + 1);
        ranges.push(range);
        data = rest;
    }
    if !data.is_empty() {
        ranges.push(data);
    }
    ranges
}

/// Names numbered by first occurrence. Neighbouring lines mostly repeat the last name.
#[derive(Default)]
struct Names {
    ids: FxHashMap<Vec<u8>, u32>,
    last: Option<(Vec<u8>, u32)>,
}

impl Names {
    fn get(&mut self, name: &[u8]) -> Option<u32> {
        if let Some((last, id)) = &self.last {
            if last == name {
                return Some(*id);
            }
        }
        let id = *self.ids.get(name)?;
        self.remember(name, id);
        Some(id)
    }

    fn insert(&mut self, name: &[u8]) -> u32 {
        let id = self.ids.len() as u32;
        self.ids.insert(name.to_vec(), id);
        self.remember(name, id);
        id
    }

    fn remember(&mut self, name: &[u8], id: u32) {
        let (last, last_id) = self.last.get_or_insert_with(Default::default);
        last.clear();
        last.extend_from_slice(name);
        *last_id = id;
    }
}

fn utf8<'a>(bytes: &'a [u8], what: &str) -> Result<&'a str> {
    std::str::from_utf8(bytes).with_context(|| format!("GTF {what} is not UTF-8"))
}

struct GtfTranscript {
    id: String,
    gene: u32,
    chrom: u32,
    strand_rev: bool,
    exons: Vec<SourceExon>,
}

/// The exons in one range of lines. Its ids count from zero, by first occurrence in the range.
#[derive(Default)]
struct GtfPiece {
    chroms: Vec<String>,
    /// Identifier and name.
    genes: Vec<(String, String)>,
    transcripts: Vec<GtfTranscript>,
}

fn check_same_transcript(id: &str, a: (u32, u32, bool), b: (u32, u32, bool)) -> Result<()> {
    if a != b {
        bail!("transcript_id {id:?} is reused with a different gene, chromosome, or strand");
    }
    Ok(())
}

impl GtfPiece {
    fn parse(lines: &[u8]) -> Result<Self> {
        let mut piece = Self::default();
        let (mut chroms, mut genes, mut transcripts) =
            (Names::default(), Names::default(), Names::default());
        for line in lines.split(|&b| b == b'\n') {
            if line.is_empty() || line.first() == Some(&b'#') {
                continue;
            }
            let lossy = || String::from_utf8_lossy(line).into_owned();
            let mut f = line.split(|&b| b == b'\t');
            let (Some(chrom), Some(_src), Some(feat)) = (f.next(), f.next(), f.next()) else {
                bail!("malformed GTF line (fewer than 3 fields): {}", lossy())
            };
            if feat != b"exon" {
                continue;
            }
            let (Some(start), Some(end), _, Some(strand), _, Some(attrs)) =
                (f.next(), f.next(), f.next(), f.next(), f.next(), f.next())
            else {
                bail!("malformed exon line (expected 9 fields): {}", lossy())
            };
            let Some(gid) = attr_b(attrs, b"gene_id") else {
                bail!("exon without gene_id: {}", lossy())
            };
            let Some(tid) = attr_b(attrs, b"transcript_id") else {
                bail!("exon without transcript_id: {}", lossy())
            };
            let start_1: u32 = parse_u32(start).context("invalid exon start")?;
            let end: u32 = parse_u32(end).context("exon end")?;
            if start_1 == 0 || end < start_1 {
                bail!("invalid exon interval {start_1}..{end}: {}", lossy());
            }
            let strand_rev = match strand {
                b"+" => false,
                b"-" => true,
                _ => bail!(
                    "invalid exon strand {:?}: {}",
                    String::from_utf8_lossy(strand),
                    lossy()
                ),
            };

            let chrom = match chroms.get(chrom) {
                Some(id) => id,
                None => {
                    piece.chroms.push(utf8(chrom, "chromosome name")?.to_owned());
                    chroms.insert(chrom)
                }
            };
            let gene_name = utf8(attr_b(attrs, b"gene_name").unwrap_or(gid), "gene_name")?;
            let gene = match genes.get(gid) {
                Some(id) => id,
                None => {
                    let id = utf8(gid, "gene_id")?;
                    piece.genes.push((id.to_owned(), gene_name.to_owned()));
                    genes.insert(gid)
                }
            };
            let transcript = match transcripts.get(tid) {
                Some(id) => {
                    let t = &piece.transcripts[id as usize];
                    let known = (t.gene, t.chrom, t.strand_rev);
                    check_same_transcript(&t.id, known, (gene, chrom, strand_rev))?;
                    id
                }
                None => {
                    let id = utf8(tid, "transcript_id")?.to_owned();
                    let exons = Vec::new();
                    piece.transcripts.push(GtfTranscript { id, gene, chrom, strand_rev, exons });
                    transcripts.insert(tid)
                }
            };
            let id = attr_b(attrs, b"exon_id")
                .map(|id| utf8(id, "exon_id").map(str::to_owned))
                .transpose()?;
            let interval = Exon { start: start_1 - 1, end };
            piece.transcripts[transcript as usize].exons.push(SourceExon { interval, id });
        }
        Ok(piece)
    }
}

/// The merged pieces of a GTF.
#[derive(Default)]
struct Models {
    chroms: FxHashMap<String, u32>,
    genes: FxHashMap<String, u32>,
    gene_names: Vec<String>,
    transcript_ids: FxHashMap<String, u32>,
    transcripts: Vec<Transcript>,
    source_exons: Vec<Vec<SourceExon>>,
}

impl Models {
    /// Add the next piece of the file.
    fn append(&mut self, piece: GtfPiece) -> Result<()> {
        let chroms: Vec<u32> = piece
            .chroms
            .into_iter()
            .map(|name| {
                let next = self.chroms.len() as u32;
                *self.chroms.entry(name).or_insert(next)
            })
            .collect();
        let genes: Vec<u32> = piece
            .genes
            .into_iter()
            .map(|(id, name)| {
                let next = self.genes.len() as u32;
                *self.genes.entry(id).or_insert_with(|| {
                    self.gene_names.push(name);
                    next
                })
            })
            .collect();
        for t in piece.transcripts {
            let (gene, chrom) = (genes[t.gene as usize], chroms[t.chrom as usize]);
            if let Some(&at) = self.transcript_ids.get(&t.id) {
                let known = &self.transcripts[at as usize];
                let known = (known.gene, known.chrom, known.strand_rev);
                check_same_transcript(&t.id, known, (gene, chrom, t.strand_rev))?;
                self.source_exons[at as usize].extend(t.exons);
            } else {
                self.transcript_ids.insert(t.id, self.transcripts.len() as u32);
                self.source_exons.push(t.exons);
                let exons = Vec::new();
                self.transcripts.push(Transcript { gene, chrom, strand_rev: t.strand_rev, exons });
            }
        }
        Ok(())
    }

    fn finish(mut self) -> Annotation {
        self.transcripts
            .par_iter_mut()
            .zip(self.source_exons.par_iter_mut())
            .for_each(|(transcript, exons)| {
                exons.sort_by(|a, b| {
                    let key = |e: &SourceExon| (e.interval.start, e.interval.end);
                    key(a).cmp(&key(b)).then_with(|| a.id.cmp(&b.id))
                });
                transcript.exons = merge_exons(exons);
            });
        let index = build_index(&self.transcripts);
        Annotation {
            gene_ids: in_id_order(self.genes),
            gene_names: self.gene_names,
            transcript_ids: in_id_order(self.transcript_ids).into_iter().map(Some).collect(),
            source_exons: self.source_exons,
            transcripts: self.transcripts,
            chrom_ids: self.chroms,
            index,
        }
    }
}

/// Merge touching and overlapping exons of a sorted list: some GENCODE transcripts carry duplicate
/// exon records, and the assignment walk assumes disjoint sorted exons.
fn merge_exons(sorted: &[SourceExon]) -> Vec<Exon> {
    let mut merged: Vec<Exon> = Vec::with_capacity(sorted.len());
    for exon in sorted.iter().map(|e| e.interval) {
        match merged.last_mut() {
            Some(last) if exon.start <= last.end => last.end = last.end.max(exon.end),
            _ => merged.push(exon),
        }
    }
    merged
}

fn in_id_order(names: FxHashMap<String, u32>) -> Vec<String> {
    let mut ordered = vec![String::new(); names.len()];
    for (name, id) in names {
        ordered[id as usize] = name;
    }
    ordered
}

impl Annotation {
    /// Load either an ordinary uncompressed GTF or a guarded Gravlax compiled annotation.
    /// Existing `--gtf` CLI arguments call this method so compiled artifacts are transparent.
    pub fn from_path(path: &Path) -> Result<Annotation> {
        Self::from_path_with(path, Identifiers::Read)
    }

    /// Like [`Self::from_path`], for counting. Identifiers of transcripts and exons take most of the
    /// time and memory of loading a compiled annotation, and are left out as if it had none.
    pub fn from_path_for_counting(path: &Path) -> Result<Annotation> {
        Self::from_path_with(path, Identifiers::Skip)
    }

    fn from_path_with(path: &Path, identifiers: Identifiers) -> Result<Annotation> {
        let file =
            std::fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
        Self::from_open_file(file, path, identifiers)
    }

    /// Parse an annotation from an already-open file. Keeping format detection and parsing on
    /// this descriptor lets callers bind a digest to the exact snapshot that is parsed, even if
    /// the pathname is atomically replaced while loading.
    fn from_open_file(
        mut file: std::fs::File,
        path: &Path,
        identifiers: Identifiers,
    ) -> Result<Annotation> {
        use std::io::{Read, Seek, SeekFrom};
        let mut magic = [0u8; 8];
        let n = file.read(&mut magic)?;
        file.seek(SeekFrom::Start(0))?;
        if n == magic.len() && magic == COMPILED_MAGIC {
            return Self::from_compiled_reader(file, path, identifiers);
        }
        if path.extension().is_some_and(|ext| ext == "aic") {
            bail!(
                "{} does not have Gravlax compiled-annotation magic",
                path.display()
            );
        }
        Self::from_gtf_file(file)
    }

    /// Parse and content-bind one annotation snapshot in a single pass over the already-open
    /// descriptor. The returned digest uses the public `blake3:<hex>` identity syntax.
    pub fn from_open_file_with_digest(
        mut file: std::fs::File,
        path: &Path,
    ) -> Result<(Annotation, String)> {
        use std::io::{Seek, SeekFrom};

        let mut magic = [0u8; 8];
        let n = file.read(&mut magic)?;
        file.seek(SeekFrom::Start(0))?;
        let mut reader = DigestingReader::new(file);
        let annotation = if n == magic.len() && magic == COMPILED_MAGIC {
            Self::from_compiled_reader(&mut reader, path, Identifiers::Read)?
        } else {
            if path.extension().is_some_and(|ext| ext == "aic") {
                bail!(
                    "{} does not have Gravlax compiled-annotation magic",
                    path.display()
                );
            }
            Self::from_gtf_reader(&mut reader)?
        };
        Ok((annotation, reader.digest()))
    }

    fn compiled_payload(&self, include_identifiers: bool) -> Result<Vec<u8>> {
        let mut payload = Vec::new();
        if self.gene_ids.len() != self.gene_names.len() {
            bail!("annotation has different gene-id and gene-name counts");
        }
        push_u32(&mut payload, self.gene_ids.len(), "gene count")?;
        for id in &self.gene_ids {
            push_string(&mut payload, id, "gene id")?;
        }
        for name in &self.gene_names {
            push_string(&mut payload, name, "gene name")?;
        }

        let mut chrom_names = vec![None; self.chrom_ids.len()];
        for (name, &id) in &self.chrom_ids {
            let slot = chrom_names
                .get_mut(id as usize)
                .with_context(|| format!("chromosome id {id} is outside dictionary"))?;
            if slot.replace(name.as_str()).is_some() {
                bail!("duplicate compiled chromosome id {id}");
            }
        }
        push_u32(&mut payload, chrom_names.len(), "chromosome count")?;
        for (id, name) in chrom_names.into_iter().enumerate() {
            push_string(
                &mut payload,
                name.with_context(|| format!("missing chromosome id {id}"))?,
                "chromosome name",
            )?;
        }

        push_u32(&mut payload, self.transcripts.len(), "transcript count")?;
        for transcript in &self.transcripts {
            payload.extend_from_slice(&transcript.gene.to_le_bytes());
            payload.extend_from_slice(&transcript.chrom.to_le_bytes());
            payload.push(u8::from(transcript.strand_rev));
            push_u32(&mut payload, transcript.exons.len(), "exon count")?;
            for exon in &transcript.exons {
                payload.extend_from_slice(&exon.start.to_le_bytes());
                payload.extend_from_slice(&exon.end.to_le_bytes());
            }
        }

        let mut indexed_chroms: Vec<u32> = self.index.keys().copied().collect();
        indexed_chroms.sort_unstable();
        push_u32(
            &mut payload,
            indexed_chroms.len(),
            "indexed chromosome count",
        )?;
        for chrom in indexed_chroms {
            payload.extend_from_slice(&chrom.to_le_bytes());
            let ix = &self.index[&chrom];
            let n = ix.tx.len();
            if ix.starts.len() != n || ix.ends.len() != n || ix.max_end_prefix.len() != n {
                bail!("annotation chromosome {chrom} has inconsistent overlap-index arrays");
            }
            push_u32(&mut payload, n, "chromosome index length")?;
            for k in 0..n {
                payload.extend_from_slice(&ix.starts[k].to_le_bytes());
                payload.extend_from_slice(&ix.ends[k].to_le_bytes());
                payload.extend_from_slice(&ix.max_end_prefix[k].to_le_bytes());
                payload.extend_from_slice(&ix.tx[k].to_le_bytes());
            }
        }

        if include_identifiers {
            if self.transcript_ids.len() != self.transcripts.len()
                || self.source_exons.len() != self.transcripts.len()
            {
                bail!("annotation identifier metadata is not parallel to its transcripts");
            }
            push_u32(
                &mut payload,
                self.transcripts.len(),
                "transcript metadata count",
            )?;
            for (tx_index, ((transcript, transcript_id), source_exons)) in self
                .transcripts
                .iter()
                .zip(&self.transcript_ids)
                .zip(&self.source_exons)
                .enumerate()
            {
                match transcript_id {
                    Some(id) => {
                        payload.push(1);
                        push_string(&mut payload, id, "transcript id")?;
                    }
                    None => payload.push(0),
                }
                push_u32(&mut payload, source_exons.len(), "source exon count")?;
                for source in source_exons {
                    if source.interval.start >= source.interval.end {
                        bail!("annotation transcript {tx_index} has an invalid source exon");
                    }
                    if !transcript.exons.iter().any(|assignment| {
                        assignment.start <= source.interval.start
                            && source.interval.end <= assignment.end
                    }) {
                        bail!(
                            "annotation transcript {tx_index} has a source exon outside its assignment exons"
                        );
                    }
                    payload.extend_from_slice(&source.interval.start.to_le_bytes());
                    payload.extend_from_slice(&source.interval.end.to_le_bytes());
                    match &source.id {
                        Some(id) => {
                            payload.push(1);
                            push_string(&mut payload, id, "exon id")?;
                        }
                        None => payload.push(0),
                    }
                }
            }
        }
        Ok(payload)
    }

    /// Serialize the fully compiled annotation model and overlap index. The payload checksum and
    /// structural validation make the artifact safe to reuse across replay/query commands.
    /// Version 2 additionally retains transcript and exon identifiers for scientific-intent
    /// resolution. The reader remains compatible with version 1 artifacts.
    pub fn write_compiled(&self, path: &Path) -> Result<()> {
        self.write_compiled_with_identity(path).map(|_| ())
    }

    /// Serialize a compiled annotation and return the payload identity already embedded in its
    /// deterministic header. This avoids rereading a potentially large artifact just to report
    /// the bytes that were written.
    pub fn write_compiled_with_identity(&self, path: &Path) -> Result<String> {
        let mut writer = std::io::BufWriter::new(
            std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(path)
                .with_context(|| format!("creating {}", path.display()))?,
        );
        let (identity, _) = self.write_compiled_to(&mut writer)?;
        writer.flush()?;
        Ok(identity)
    }

    /// Write a compiled annotation to an already-owned sink and return its embedded payload
    /// identity and exact byte length. Callers that publish atomically can keep their staging
    /// descriptor open through the no-clobber commit instead of reopening a replaceable pathname.
    pub fn write_compiled_to<W: Write>(&self, writer: &mut W) -> Result<(String, u64)> {
        let payload = self.compiled_payload(true)?;
        let payload_len =
            u64::try_from(payload.len()).context("compiled annotation exceeds u64")?;
        let checksum = blake3::hash(&payload);
        writer.write_all(&COMPILED_MAGIC)?;
        writer.write_all(&COMPILED_VERSION.to_le_bytes())?;
        writer.write_all(&payload_len.to_le_bytes())?;
        writer.write_all(checksum.as_bytes())?;
        writer.write_all(&payload)?;
        let bytes = (COMPILED_HEADER_LEN as u64)
            .checked_add(payload_len)
            .context("compiled annotation byte count overflow")?;
        Ok((
            format!(
                "aic-v{COMPILED_VERSION}-payload-blake3:{}",
                checksum.to_hex()
            ),
            bytes,
        ))
    }

    pub fn from_compiled(path: &Path) -> Result<Annotation> {
        let file = std::fs::File::open(path)
            .with_context(|| format!("opening compiled annotation {}", path.display()))?;
        Self::from_compiled_reader(file, path, Identifiers::Read)
    }

    fn from_compiled_reader<R: Read>(
        mut reader: R,
        path: &Path,
        identifiers: Identifiers,
    ) -> Result<Annotation> {
        let mut bytes = Vec::new();
        reader
            .read_to_end(&mut bytes)
            .with_context(|| format!("reading compiled annotation {}", path.display()))?;
        if bytes.len() < COMPILED_HEADER_LEN {
            bail!("truncated compiled annotation header");
        }
        if bytes[..8] != COMPILED_MAGIC {
            bail!("invalid compiled annotation magic");
        }
        let version = u32::from_le_bytes(bytes[8..12].try_into().unwrap());
        if version != COMPILED_VERSION && version != COMPILED_VERSION_WITHOUT_IDENTIFIERS {
            bail!(
                "unsupported compiled annotation version {version}; expected {} or {COMPILED_VERSION}",
                COMPILED_VERSION_WITHOUT_IDENTIFIERS
            );
        }
        let payload_len = usize::try_from(u64::from_le_bytes(bytes[12..20].try_into().unwrap()))
            .context("compiled annotation payload length exceeds usize")?;
        let expected_len = COMPILED_HEADER_LEN
            .checked_add(payload_len)
            .context("compiled annotation length overflow")?;
        if bytes.len() != expected_len {
            bail!(
                "compiled annotation length mismatch: header declares {expected_len} bytes, file has {}",
                bytes.len()
            );
        }
        let payload = &bytes[COMPILED_HEADER_LEN..];
        // Damage is reported as such, whatever parsing makes of it.
        let (checksum, annotation) = rayon::join(
            || blake3::hash(payload),
            || Self::from_compiled_payload(payload, version, identifiers),
        );
        if checksum.as_bytes() != &bytes[20..52] {
            bail!("compiled annotation payload checksum mismatch");
        }
        annotation
    }

    fn from_compiled_payload(
        payload: &[u8],
        version: u32,
        identifiers: Identifiers,
    ) -> Result<Annotation> {
        let mut cursor = CompiledCursor::new(payload);
        // Validate all serialized counts against a conservative minimum record
        // size before using them as allocation capacities. The checksum catches
        // accidental damage; these checks also make checksum-valid hostile files
        // fail without attempting attacker-sized allocations.
        let gene_count = cursor.count("gene count", 8)?;
        let mut gene_ids = Vec::with_capacity(gene_count);
        for _ in 0..gene_count {
            gene_ids.push(cursor.string("gene id")?);
        }
        let mut gene_names = Vec::with_capacity(gene_count);
        for _ in 0..gene_count {
            gene_names.push(cursor.string("gene name")?);
        }
        let chrom_count = cursor.count("chromosome count", 4)?;
        let mut chrom_ids = FxHashMap::with_capacity(chrom_count);
        for id in 0..chrom_count {
            let name = cursor.string("chromosome name")?;
            if chrom_ids.insert(name, id as u32).is_some() {
                bail!("compiled annotation has a duplicate chromosome name");
            }
        }
        let transcript_count = cursor.count("transcript count", 13)?;
        let mut transcripts = Vec::with_capacity(transcript_count);
        for _ in 0..transcript_count {
            let gene = cursor.u32("transcript gene")?;
            let chrom = cursor.u32("transcript chromosome")?;
            if gene as usize >= gene_count || chrom as usize >= chrom_count {
                bail!("compiled annotation transcript references an invalid dictionary id");
            }
            let strand_rev = match cursor.u8("transcript strand")? {
                0 => false,
                1 => true,
                value => bail!("compiled annotation has invalid strand byte {value}"),
            };
            let exon_count = cursor.count("exon count", 8)?;
            if exon_count == 0 {
                bail!("compiled annotation transcript has no exons");
            }
            let mut exons = Vec::with_capacity(exon_count);
            for _ in 0..exon_count {
                let exon = Exon {
                    start: cursor.u32("exon start")?,
                    end: cursor.u32("exon end")?,
                };
                if exon.start >= exon.end
                    || exons
                        .last()
                        .is_some_and(|previous: &Exon| previous.end >= exon.start)
                {
                    bail!("compiled annotation has invalid or unsorted exons");
                }
                exons.push(exon);
            }
            transcripts.push(Transcript {
                gene,
                chrom,
                strand_rev,
                exons,
            });
        }

        let indexed_chrom_count = cursor.count("indexed chromosome count", 8)?;
        let mut index = FxHashMap::with_capacity(indexed_chrom_count);
        for _ in 0..indexed_chrom_count {
            let chrom = cursor.u32("indexed chromosome")?;
            if chrom as usize >= chrom_count || index.contains_key(&chrom) {
                bail!("compiled annotation has an invalid or duplicate indexed chromosome");
            }
            let n = cursor.count("chromosome index length", 16)?;
            let mut ix = ChromIndex {
                starts: Vec::with_capacity(n),
                ends: Vec::with_capacity(n),
                max_end_prefix: Vec::with_capacity(n),
                tx: Vec::with_capacity(n),
            };
            for _ in 0..n {
                ix.starts.push(cursor.u32("index start")?);
                ix.ends.push(cursor.u32("index end")?);
                ix.max_end_prefix.push(cursor.u32("index prefix maximum")?);
                ix.tx.push(cursor.u32("index transcript")?);
            }
            index.insert(chrom, ix);
        }
        if version == COMPILED_VERSION {
            let metadata_count = cursor.count("transcript metadata count", 5)?;
            if metadata_count != transcript_count {
                bail!(
                    "compiled annotation has {transcript_count} transcripts but {metadata_count} transcript metadata records"
                );
            }
        }
        let (transcript_ids, source_exons) = if version == COMPILED_VERSION
            && identifiers == Identifiers::Read
        {
            let mut transcript_ids = Vec::with_capacity(transcript_count);
            let mut source_exons = Vec::with_capacity(transcript_count);
            for (tx_index, transcript) in transcripts.iter().enumerate() {
                let transcript_id = match cursor.u8("transcript id presence")? {
                    0 => None,
                    1 => Some(cursor.string("transcript id")?),
                    value => {
                        bail!("compiled annotation has invalid transcript-id presence byte {value}")
                    }
                };
                let source_count = cursor.count("source exon count", 9)?;
                let mut transcript_sources = Vec::with_capacity(source_count);
                for _ in 0..source_count {
                    let interval = Exon {
                        start: cursor.u32("source exon start")?,
                        end: cursor.u32("source exon end")?,
                    };
                    if interval.start >= interval.end
                        || !transcript.exons.iter().any(|assignment| {
                            assignment.start <= interval.start && interval.end <= assignment.end
                        })
                    {
                        bail!(
                            "compiled annotation transcript {tx_index} has an invalid source exon"
                        );
                    }
                    let id = match cursor.u8("source exon id presence")? {
                        0 => None,
                        1 => Some(cursor.string("exon id")?),
                        value => {
                            bail!("compiled annotation has invalid exon-id presence byte {value}")
                        }
                    };
                    transcript_sources.push(SourceExon { interval, id });
                }
                transcript_ids.push(transcript_id);
                source_exons.push(transcript_sources);
            }
            (transcript_ids, source_exons)
        } else {
            if version == COMPILED_VERSION {
                (0..transcript_count).try_for_each(|_| cursor.skip_identifiers())?;
            }
            // AIC v1 deliberately omitted transcript identity. Preserve that absence explicitly;
            // resolvers can still answer gene queries and can explain why transcript/exon lookup
            // is unavailable instead of fabricating identifiers.
            (
                vec![None; transcript_count],
                vec![Vec::new(); transcript_count],
            )
        };
        cursor.finish()?;
        if index != build_index(&transcripts) {
            bail!("compiled annotation overlap index is inconsistent with its transcripts");
        }
        Ok(Annotation {
            gene_ids,
            gene_names,
            transcript_ids,
            source_exons,
            transcripts,
            chrom_ids,
            index,
        })
    }

    /// Parse a (possibly gzip-compressed is NOT handled — pass the uncompressed GTF) annotation.
    /// Only `exon` lines are consulted; transcript and gene records are derived from them, so a
    /// GTF whose feature hierarchy is unusual still compiles as long as its exons are attributed.
    pub fn from_gtf(path: &Path) -> Result<Annotation> {
        let file =
            std::fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
        Self::from_gtf_file(file)
    }

    /// Parse a GTF and bind the model to the exact bytes consumed from the same open descriptor.
    /// The returned identity uses the public `blake3:<hex>` syntax.
    pub fn from_gtf_with_digest(path: &Path) -> Result<(Annotation, String)> {
        let file =
            std::fs::File::open(path).with_context(|| format!("opening {}", path.display()))?;
        let mut reader = DigestingReader::new(file);
        let annotation = Self::from_gtf_reader(&mut reader)?;
        Ok((annotation, reader.digest()))
    }

    fn from_gtf_file(file: std::fs::File) -> Result<Annotation> {
        Self::from_gtf_reader(file)
    }

    /// Ids are assigned by first occurrence in the file. The file is read in batches of whole
    /// lines, one batch ahead of the parser. Every batch is split into pieces that are parsed in
    /// parallel, each with ids of its own, and the pieces are then merged in file order. The
    /// merge handles a transcript once per piece and not once per exon.
    fn from_gtf_reader<R: Read + Send>(reader: R) -> Result<Annotation> {
        Self::from_gtf_batches(reader, GTF_BATCH, GTF_PIECE)
    }

    fn from_gtf_batches(
        mut reader: impl Read + Send,
        batch: usize,
        piece: usize,
    ) -> Result<Annotation> {
        let mut models = Models::default();
        let (mut data, mut next) = (LineBatch::default(), LineBatch::default());
        data.fill(&mut reader, batch)?;
        while !data.lines().is_empty() {
            next.start_with(data.rest());
            let (read, pieces) = rayon::join(
                || next.fill(&mut reader, batch),
                || {
                    line_ranges(data.lines(), piece)
                        .into_par_iter()
                        .map(GtfPiece::parse)
                        .collect::<Result<Vec<_>>>()
                },
            );
            for piece in pieces? {
                models.append(piece)?;
            }
            read?;
            std::mem::swap(&mut data, &mut next);
        }
        Ok(models.finish())
    }

    /// Transcript indices whose span overlaps `[qs, qe)` on `chrom`. The prefix-max lets the
    /// leftward walk stop at the first position where nothing further left can still reach `qs`.
    pub fn overlapping(&self, chrom: u32, qs: u32, qe: u32) -> Vec<u32> {
        let mut out = Vec::new();
        self.overlapping_into(chrom, qs, qe, &mut out);
        out
    }

    /// Allocation-free variant of [`Self::overlapping`]: clears `out` and appends the hits in the
    /// same order. The per-row classifiers call this millions of times per replay.
    pub fn overlapping_into(&self, chrom: u32, qs: u32, qe: u32, out: &mut Vec<u32>) {
        out.clear();
        let Some(ix) = self.index.get(&chrom) else {
            return;
        };
        let hi = ix.starts.partition_point(|&s| s < qe);
        for k in (0..hi).rev() {
            if ix.max_end_prefix[k] <= qs {
                break;
            }
            // starts[k] < qe holds by construction of hi; only the end needs testing.
            if ix.ends[k] > qs {
                out.push(ix.tx[k]);
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::io::Write;

    fn write_gtf(lines: &[&str]) -> temppath::TempPath {
        let mut f = temppath::NamedTemp::new();
        for l in lines {
            writeln!(f.file, "{l}").unwrap();
        }
        f.into_path()
    }

    // Minimal in-crate temp-file helper so tests need no extra dependency.
    mod temppath {
        pub struct NamedTemp {
            pub file: std::fs::File,
            path: std::path::PathBuf,
        }
        pub struct TempPath(pub std::path::PathBuf);
        impl TempPath {
            pub fn path(&self) -> &std::path::Path {
                &self.0
            }
        }
        impl Drop for TempPath {
            fn drop(&mut self) {
                let _ = std::fs::remove_file(&self.0);
            }
        }
        impl NamedTemp {
            pub fn new() -> NamedTemp {
                let path = std::env::temp_dir().join(format!(
                    "anno-test-{}-{:x}.gtf",
                    std::process::id(),
                    std::time::SystemTime::now()
                        .duration_since(std::time::UNIX_EPOCH)
                        .unwrap()
                        .as_nanos()
                ));
                NamedTemp {
                    file: std::fs::File::create(&path).unwrap(),
                    path,
                }
            }
            pub fn into_path(self) -> TempPath {
                TempPath(self.path)
            }
        }
    }

    const A: &str =
        r#"chr1	X	exon	101	200	.	+	.	gene_id "G1"; transcript_id "T1"; gene_name "Alpha";"#;
    const B: &str =
        r#"chr1	X	exon	301	400	.	+	.	gene_id "G1"; transcript_id "T1"; gene_name "Alpha";"#;
    const C: &str =
        r#"chr1	X	exon	150	260	.	-	.	gene_id "G2"; transcript_id "T2"; gene_name "Beta";"#;

    #[test]
    fn parses_exons_into_transcripts_with_correct_coordinates() {
        let p = write_gtf(&[A, B, C]);
        let a = Annotation::from_gtf(p.path()).unwrap();
        assert_eq!(a.gene_ids, vec!["G1", "G2"]);
        assert_eq!(a.transcript_ids, vec![Some("T1".into()), Some("T2".into())]);
        assert_eq!(a.transcripts.len(), 2);
        let t1 = &a.transcripts[0];
        // 1-based inclusive 101..200 becomes 0-based half-open [100, 200).
        assert_eq!(
            t1.exons,
            vec![
                Exon {
                    start: 100,
                    end: 200
                },
                Exon {
                    start: 300,
                    end: 400
                }
            ]
        );
        assert!(!t1.strand_rev);
        assert!(a.transcripts[1].strand_rev);
    }

    /// Where the file is cut into batches and pieces must not matter, also when a gene or a
    /// transcript continues in the next piece or comes back later.
    #[test]
    fn parses_the_same_models_in_pieces_of_any_size() {
        let mut text = String::from("#!genome-build test\n");
        for i in 0..40u32 {
            let (gene, tx, chrom) = (i % 7, i % 14, i % 7 / 3);
            let strand = if gene % 2 == 0 { '+' } else { '-' };
            let start = 1 + 100 * (39 - i);
            text.push_str(&format!(
                "chr{chrom}\tx\tgene\t{start}\t{}\t.\t{strand}\t.\tgene_id \"g{gene}\";\n",
                start + 5
            ));
            text.push_str(&format!(
                "chr{chrom}\tx\texon\t{start}\t{}\t.\t{strand}\t.\tgene_id \"g{gene}\"; \
                 transcript_id \"t{tx}\"; gene_name \"N{gene}-{i}\"; exon_id \"e{i}\";\n",
                start + 1500
            ));
        }
        let parse = |text: &str, batch, piece| {
            Annotation::from_gtf_batches(text.as_bytes(), batch, piece).unwrap()
        };
        let whole = parse(&text, 1 << 20, 1 << 20);
        assert_eq!(whole.gene_ids[..3], ["g0", "g1", "g2"]);
        assert_eq!(whole.gene_names[..3], ["N0-0", "N1-1", "N2-2"], "the first name counts");
        let merged = whole.transcripts.iter().zip(&whole.source_exons);
        assert!(merged.clone().any(|(t, exons)| t.exons.len() < exons.len()));
        let bytes = whole.compiled_payload(true).unwrap();
        for (batch, piece) in [(1, 1), (64, 16), (100, 1 << 20), (333, 50), (4096, 700)] {
            for text in [text.as_str(), text.trim_end()] {
                let cut = parse(text, batch, piece);
                assert!(cut.compiled_payload(true).unwrap() == bytes, "{batch} {piece}");
                assert_eq!(cut.chrom_ids, whole.chrom_ids);
                assert_eq!(cut.index, whole.index);
            }
        }
        assert!(parse("", 64, 16).transcripts.is_empty());
        let reused = text.clone() + &text.replace("chr2\t", "chr1\t");
        let error = Annotation::from_gtf_batches(reused.as_bytes(), 64, 16).err().unwrap();
        assert!(error.to_string().contains("reused"), "{error}");
    }

    #[test]
    fn overlap_query_respects_span_not_exons() {
        let p = write_gtf(&[A, B, C]);
        let a = Annotation::from_gtf(p.path()).unwrap();
        let chr1 = a.chrom_ids["chr1"];
        // Query inside T1's intron still returns T1 (span overlap); assignment decides exon/intron.
        let hits = a.overlapping(chr1, 250, 260);
        assert!(hits.iter().any(|&i| a.transcripts[i as usize].gene == 0));
        assert!(hits.iter().any(|&i| a.transcripts[i as usize].gene == 1));
        // Far outside everything.
        assert!(a.overlapping(chr1, 5000, 5100).is_empty());
    }

    #[test]
    fn duplicate_exon_records_are_merged() {
        let p = write_gtf(&[A, A, B]);
        let a = Annotation::from_gtf(p.path()).unwrap();
        assert_eq!(a.transcripts[0].exons.len(), 2);
    }

    #[test]
    fn attr_parser_handles_adjacent_keys() {
        let s = r#"gene_id "G1"; transcript_id "T1"; gene_name "N";"#;
        assert_eq!(attr(s, "gene_id"), Some("G1"));
        assert_eq!(attr(s, "transcript_id"), Some("T1"));
        assert_eq!(attr(s, "gene_name"), Some("N"));
        assert_eq!(attr(s, "absent"), None);
    }

    #[test]
    fn rejects_zero_based_or_reversed_gtf_intervals() {
        let zero =
            write_gtf(&["chr1\tX\texon\t0\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";"]);
        assert!(Annotation::from_gtf(zero.path()).is_err());

        let reversed =
            write_gtf(&["chr1\tX\texon\t200\t100\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";"]);
        assert!(Annotation::from_gtf(reversed.path()).is_err());
    }

    #[test]
    fn rejects_truncated_exons_and_invalid_strands() {
        let truncated = write_gtf(&["chr1\tX\texon\t1\t100"]);
        assert!(Annotation::from_gtf(truncated.path()).is_err());

        let unstranded =
            write_gtf(&["chr1\tX\texon\t1\t100\t.\t.\t.\tgene_id \"G1\"; transcript_id \"T1\";"]);
        assert!(Annotation::from_gtf(unstranded.path()).is_err());
    }

    #[test]
    fn rejects_reused_transcript_ids_with_conflicting_context() {
        let conflicting_gene = write_gtf(&[
            A,
            "chr1\tX\texon\t301\t400\t.\t+\t.\tgene_id \"G2\"; transcript_id \"T1\"; gene_name \"Beta\";",
        ]);
        let error = Annotation::from_gtf(conflicting_gene.path())
            .err()
            .unwrap()
            .to_string();
        assert!(error.contains("transcript_id") && error.contains("reused"));

        let conflicting_strand = write_gtf(&[
            A,
            "chr1\tX\texon\t301\t400\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_name \"Alpha\";",
        ]);
        assert!(Annotation::from_gtf(conflicting_strand.path()).is_err());
    }

    #[test]
    fn rejects_non_utf8_annotation_identifiers() {
        for invalid_field in ["chromosome", "gene", "transcript", "exon", "name"] {
            let mut line = b"chr1\tX\texon\t101\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; exon_id \"E1\"; gene_name \"Alpha\";\n".to_vec();
            let needle: &[u8] = match invalid_field {
                "chromosome" => b"chr1",
                "gene" => b"G1",
                "transcript" => b"T1",
                "exon" => b"E1",
                "name" => b"Alpha",
                _ => unreachable!(),
            };
            let offset = line
                .windows(needle.len())
                .position(|value| value == needle)
                .unwrap();
            line[offset] = 0xff;
            let mut file = temppath::NamedTemp::new();
            file.file.write_all(&line).unwrap();
            let path = file.into_path();
            let error = Annotation::from_gtf(path.path()).err().unwrap().to_string();
            assert!(error.contains("UTF-8"), "{invalid_field}: {error}");
        }
    }

    fn compiled_path(label: &str) -> temppath::TempPath {
        let path = std::env::temp_dir().join(format!(
            "anno-test-{}-{:x}-{label}.aic",
            std::process::id(),
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .unwrap()
                .as_nanos()
        ));
        temppath::TempPath(path)
    }

    #[test]
    fn compiled_annotation_is_deterministic_and_semantically_identical() {
        let gtf = write_gtf(&[A, B, C]);
        let annotation = Annotation::from_gtf(gtf.path()).unwrap();
        let first = compiled_path("first");
        let second = compiled_path("second");
        annotation.write_compiled(first.path()).unwrap();
        annotation.write_compiled(second.path()).unwrap();
        assert_eq!(
            std::fs::read(first.path()).unwrap(),
            std::fs::read(second.path()).unwrap()
        );

        let restored = Annotation::from_path(first.path()).unwrap();
        assert_eq!(restored.gene_ids, annotation.gene_ids);
        assert_eq!(restored.gene_names, annotation.gene_names);
        assert_eq!(restored.transcript_ids, annotation.transcript_ids);
        assert_eq!(restored.source_exons, annotation.source_exons);
        assert_eq!(restored.chrom_ids, annotation.chrom_ids);
        assert_eq!(restored.transcripts.len(), annotation.transcripts.len());
        for (actual, expected) in restored.transcripts.iter().zip(&annotation.transcripts) {
            assert_eq!(
                (actual.gene, actual.chrom, actual.strand_rev),
                (expected.gene, expected.chrom, expected.strand_rev)
            );
            assert_eq!(actual.exons, expected.exons);
        }
        let chr1 = restored.chrom_ids["chr1"];
        assert_eq!(
            restored.overlapping(chr1, 180, 320),
            annotation.overlapping(chr1, 180, 320)
        );
    }

    #[test]
    fn legacy_v1_compiled_annotation_loads_with_explicitly_unavailable_identifiers() {
        let gtf = write_gtf(&[A, B, C]);
        let annotation = Annotation::from_gtf(gtf.path()).unwrap();
        let legacy = compiled_path("legacy-v1");
        let payload = annotation.compiled_payload(false).unwrap();
        let mut writer = std::io::BufWriter::new(std::fs::File::create(legacy.path()).unwrap());
        writer.write_all(&COMPILED_MAGIC).unwrap();
        writer
            .write_all(&COMPILED_VERSION_WITHOUT_IDENTIFIERS.to_le_bytes())
            .unwrap();
        writer
            .write_all(&(payload.len() as u64).to_le_bytes())
            .unwrap();
        writer.write_all(blake3::hash(&payload).as_bytes()).unwrap();
        writer.write_all(&payload).unwrap();
        writer.flush().unwrap();

        let restored = Annotation::from_compiled(legacy.path()).unwrap();
        assert_eq!(restored.gene_ids, annotation.gene_ids);
        assert_eq!(
            restored.transcript_ids,
            vec![None; restored.transcripts.len()]
        );
        assert!(restored.source_exons.iter().all(Vec::is_empty));

        let resolver = intent::IntentResolver::from_annotation(
            &restored,
            intent::AnnotationIdentity::new("GRCh38", "legacy test").unwrap(),
        )
        .unwrap();
        assert_eq!(resolver.resolve_str("gene:G1").unwrap().stable_id, "G1");
        assert!(matches!(
            resolver.resolve_str("transcript:T1"),
            Err(intent::ResolutionError::IdentifierMetadataUnavailable { .. })
        ));
    }

    #[test]
    fn counting_leaves_out_identifiers_only() {
        let gtf = write_gtf(&[A, B, C]);
        let annotation = Annotation::from_gtf(gtf.path()).unwrap();
        let compiled = compiled_path("for-counting");
        annotation.write_compiled(compiled.path()).unwrap();
        let counting = Annotation::from_path_for_counting(compiled.path()).unwrap();
        assert_eq!(counting.gene_ids, annotation.gene_ids);
        assert_eq!(counting.gene_names, annotation.gene_names);
        assert_eq!(counting.chrom_ids, annotation.chrom_ids);
        assert!(counting.index == annotation.index);
        assert_eq!(counting.transcripts.len(), annotation.transcripts.len());
        for (a, b) in counting.transcripts.iter().zip(&annotation.transcripts) {
            assert_eq!((a.gene, a.chrom, a.strand_rev), (b.gene, b.chrom, b.strand_rev));
            assert_eq!(a.exons, b.exons);
        }
        assert!(annotation.transcript_ids.iter().all(Option::is_some));
        assert_eq!(counting.transcript_ids, vec![None; annotation.transcripts.len()]);
        assert!(counting.source_exons.iter().all(Vec::is_empty));

        // Damage is noticed there as well.
        let mut bytes = std::fs::read(compiled.path()).unwrap();
        *bytes.last_mut().unwrap() ^= 1;
        let damaged = compiled_path("for-counting-damaged");
        std::fs::write(damaged.path(), &bytes).unwrap();
        let error = Annotation::from_path_for_counting(damaged.path()).err().unwrap();
        assert!(error.to_string().contains("checksum mismatch"));
        let end = bytes.len() - 1;
        let checksum = blake3::hash(&bytes[COMPILED_HEADER_LEN..end]);
        bytes[12..20].copy_from_slice(&((end - COMPILED_HEADER_LEN) as u64).to_le_bytes());
        bytes[20..52].copy_from_slice(checksum.as_bytes());
        std::fs::write(damaged.path(), &bytes[..end]).unwrap();
        assert!(Annotation::from_path_for_counting(damaged.path()).is_err());
    }

    #[test]
    fn compiled_annotation_rejects_bad_version_length_checksum_and_structure() {
        let gtf = write_gtf(&[A, B, C]);
        let annotation = Annotation::from_gtf(gtf.path()).unwrap();
        let valid = compiled_path("valid");
        annotation.write_compiled(valid.path()).unwrap();
        let bytes = std::fs::read(valid.path()).unwrap();

        let future = compiled_path("future");
        let mut changed = bytes.clone();
        changed[8..12].copy_from_slice(&(COMPILED_VERSION + 1).to_le_bytes());
        std::fs::write(future.path(), changed).unwrap();
        assert!(Annotation::from_compiled(future.path())
            .err()
            .unwrap()
            .to_string()
            .contains("unsupported compiled annotation version"));

        let truncated = compiled_path("truncated");
        std::fs::write(truncated.path(), &bytes[..bytes.len() - 1]).unwrap();
        assert!(Annotation::from_compiled(truncated.path()).is_err());

        let trailing = compiled_path("trailing");
        let mut changed = bytes.clone();
        changed.push(0);
        std::fs::write(trailing.path(), changed).unwrap();
        assert!(Annotation::from_compiled(trailing.path()).is_err());

        let corrupt = compiled_path("corrupt");
        let mut changed = bytes.clone();
        *changed.last_mut().unwrap() ^= 1;
        std::fs::write(corrupt.path(), changed).unwrap();
        assert!(Annotation::from_compiled(corrupt.path())
            .err()
            .unwrap()
            .to_string()
            .contains("checksum mismatch"));

        let hostile_count = compiled_path("hostile-count");
        let mut changed = bytes.clone();
        changed[COMPILED_HEADER_LEN..COMPILED_HEADER_LEN + 4]
            .copy_from_slice(&u32::MAX.to_le_bytes());
        let checksum = blake3::hash(&changed[COMPILED_HEADER_LEN..]);
        changed[20..52].copy_from_slice(checksum.as_bytes());
        std::fs::write(hostile_count.path(), changed).unwrap();
        assert!(Annotation::from_compiled(hostile_count.path())
            .err()
            .unwrap()
            .to_string()
            .contains("cannot fit"));

        let invalid = compiled_path("invalid");
        let mut structurally_bad = Annotation::from_gtf(gtf.path()).unwrap();
        structurally_bad.transcripts[0].gene = u32::MAX;
        structurally_bad.write_compiled(invalid.path()).unwrap();
        assert!(Annotation::from_compiled(invalid.path())
            .err()
            .unwrap()
            .to_string()
            .contains("invalid dictionary id"));
    }
}
