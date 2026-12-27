//! Writing a molecule store as an archive.
//!
//! Records stay in their compact in-memory form until a worker encodes the chunk they belong to.
//! One pass over the store counts what every statistical context sees, a second one encodes, and
//! finished sections go to disk in order. Peak memory is therefore that of the store itself.

use super::read::{ALTERNATIVE_CHAINS, CHAIN_INDEX};
use super::{BARCODE_BLOCK, COC_BLOCK, CODEC, CODEC_STREAMS};
use crate::extract::{Clock, MoleculeStore, UmiEvidence};
use crate::rows::Extracted;
use anyhow::{bail, Context, Result};
use evidence_io::alignment_provenance::{
    AlignmentProvenanceManifest, GenomeReferenceBinding, ALIGNMENT_PROVENANCE_SCHEMA,
    ALIGNMENT_PROVENANCE_SECTION, JUNCTION_CATALOGUE_SECTION, MOLECULAR_EVIDENCE_SCHEMA,
};
use evidence_io::archive::{put_svarint, put_varint};
use evidence_io::cell_class::{self, CellModel};
use evidence_io::chain::Junctions;
use evidence_io::chain_index::{ChainIndex, Stretch};
use evidence_io::chunk::{Column, ColumnBits, Counting, Encoding, Layout, Starts, Tally, COLUMNS};
use evidence_io::format::{compress, SectionWriter};
use evidence_io::genome::GenomeSig;
use evidence_io::terminal_tail::{
    self, EncodedTerminalTailEvent, EncodedTerminalTailMolecule, TerminalTailMetadata,
    TerminalTailRoute,
};
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use serde_json::json;
use std::collections::BTreeMap;
use std::path::Path;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::Mutex;

/// Write records held as whole shapes, without provenance. Fixtures use this.
#[allow(dead_code)]
pub fn write_archive(
    x: &Extracted,
    out: &Path,
    level: i32,
    chunk_bp: u32,
    genome_sig: Option<&GenomeSig>,
) -> Result<Vec<(String, u64, u64)>> {
    let store = MoleculeStore::from_extracted(x, None, chunk_bp, 0)?;
    let umis = match &x.umi_hybrid {
        Some(hybrid) => UmiEvidence::Hybrid(hybrid.encode()?),
        None => UmiEvidence::Edges(x.edges.clone()),
    };
    let options = WriteOptions {
        level,
        chunk_bp,
        genome_sig,
        ..Default::default()
    };
    write_archive_sections(&store, &umis, SectionWriter::create(out, level)?, &options)?
        .0
        .finish()
}

#[derive(Clone, Copy, Default)]
pub(crate) struct WriteOptions<'a> {
    pub(crate) level: i32,
    pub(crate) chunk_bp: u32,
    /// Recorded for readers; the store is already split.
    pub(crate) chunk_records: usize,
    pub(crate) access_index: bool,
    /// The store was asked to collect terminal tails.
    pub(crate) terminal_tails: bool,
    pub(crate) genome_sig: Option<&'a GenomeSig>,
    pub(crate) alignment_provenance: Option<&'a AlignmentProvenanceManifest>,
    pub(crate) junction_catalogue_bytes: Option<&'a [u8]>,
    pub(crate) genome_reference_binding: Option<&'a GenomeReferenceBinding>,
    /// The store holds the molecules whose barcode could not be corrected.
    pub(crate) uncorrected: bool,
}

impl WriteOptions<'_> {
    fn check(&self) -> Result<()> {
        if self.terminal_tails && self.alignment_provenance.is_none() {
            bail!("terminal-tail evidence requires a logical v2 alignment-provenance manifest");
        }
        if let Some(manifest) = self.alignment_provenance {
            let rule_declared = manifest.ingest.terminal_tail_rule.as_deref()
                == Some(terminal_tail::TERMINAL_TAIL_RULE);
            if rule_declared != self.terminal_tails {
                bail!("terminal-tail capability and provenance extraction rule disagree");
            }
        }
        let catalogue = self
            .alignment_provenance
            .and_then(|m| m.alignment.junction_catalogue.as_ref());
        match (catalogue, self.junction_catalogue_bytes) {
            (Some(catalogue), Some(bytes)) => {
                if catalogue.identity.bytes != bytes.len() as u64
                    || catalogue.identity.blake3 != blake3::hash(bytes).to_hex().as_str()
                {
                    bail!("junction catalogue bytes disagree with their provenance identity");
                }
            }
            (None, None) => {}
            _ => bail!("junction catalogue manifest and exact-byte section must occur together"),
        }
        if self.alignment_provenance.is_some() {
            match (self.genome_sig, self.genome_reference_binding) {
                (Some(signature), Some(binding)) if &binding.signature == signature => {
                    binding.validate()?;
                }
                (None, None) => {}
                _ => bail!("logical-v2 genome signature and reference binding must occur together"),
            }
        }
        Ok(())
    }
}

/// What a writer learned that is not visible in the section list.
pub(crate) struct Written {
    /// Coded size of each column of the molecule records, in bits.
    pub(crate) columns: ColumnBits,
    pub(crate) terminal_tails: Option<TerminalTailMetadata>,
}

/// A compressed section.
struct Section {
    name: String,
    raw_len: u64,
    bytes: Vec<u8>,
}

impl Section {
    fn new(name: impl Into<String>, raw: &[u8], level: i32) -> Result<Self> {
        Ok(Self {
            name: name.into(),
            raw_len: raw.len() as u64,
            bytes: compress(raw, level)?,
        })
    }
}

type Job<'a> = Box<dyn Fn() -> Result<Section> + Send + Sync + 'a>;

/// Run jobs on all threads and write their sections in order. `first` lists long jobs that should
/// not be left for the end.
fn write_sections(w: &mut SectionWriter, jobs: &[Job<'_>], first: &[usize]) -> Result<()> {
    struct Queue<'a> {
        next: usize,
        waiting: BTreeMap<usize, Section>,
        writer: &'a mut SectionWriter,
    }
    let queue = Mutex::new(Queue {
        next: 0,
        waiting: BTreeMap::new(),
        writer: w,
    });
    let rest = (0..jobs.len()).filter(|i| !first.contains(i));
    let schedule: Vec<usize> = first.iter().copied().chain(rest).collect();
    let (taken, failed) = (AtomicUsize::new(0), AtomicBool::new(false));
    let work = || -> Result<()> {
        while let Some(&index) = schedule.get(taken.fetch_add(1, Ordering::Relaxed)) {
            if failed.load(Ordering::Relaxed) {
                break;
            }
            let section = jobs[index]()?;
            let mut queue = queue.lock().expect("no writer panicked");
            queue.waiting.insert(index, section);
            while let Some(section) = {
                let next = queue.next;
                queue.waiting.remove(&next)
            } {
                queue.writer.section_precompressed(
                    &section.name,
                    section.raw_len,
                    &section.bytes,
                )?;
                queue.next += 1;
            }
        }
        Ok(())
    };
    rayon::broadcast(|_| work().inspect_err(|_| failed.store(true, Ordering::Relaxed)))
        .into_iter()
        .collect()
}

/// What counting a chunk reveals besides the statistics.
struct Survey {
    cells: u32,
    /// Placements per junction.
    junctions: Vec<(u32, u32)>,
    stretch: Stretch,
}

/// Count every value in the context it will be coded in.
fn count(store: &MoleculeStore, junctions: &Junctions) -> Result<(Tally, Vec<Survey>)> {
    // Statistics take megabytes, so threads share as few copies as possible.
    let spare: Mutex<Vec<Tally>> = Mutex::new(Vec::new());
    let surveys = store
        .chunks
        .par_iter()
        .with_max_len(1)
        .map(|chunk| {
            let mut tally = spare.lock().unwrap().pop().unwrap_or_default();
            let starts = Starts::new(&store.class_starts, chunk.classes())?;
            let mut counting = Counting::new(
                &mut tally,
                store.typical_len,
                &chunk.head,
                &store.chains,
                starts,
                chunk.pattern_base,
            );
            let mut cells = FxHashSet::default();
            let mut chains: FxHashMap<u32, u32> = FxHashMap::default();
            store.visit(chunk, |m| {
                cells.insert(m.cell);
                for e in &m.chains {
                    *chains.entry(e.chain).or_default() += 1 + e.second.is_some() as u32;
                }
                for s in &m.signatures {
                    *chains.entry(s.at.chain).or_default() += 1;
                }
                counting.record(m)
            })?;
            let stretch = counting.stretch();
            spare.lock().unwrap().push(tally);
            let mut uses: FxHashMap<u32, u32> = FxHashMap::default();
            for (chain, n) in chains {
                for &junction in junctions.of(chain) {
                    *uses.entry(junction).or_default() += n;
                }
            }
            Ok(Survey {
                cells: cells.len() as u32,
                junctions: uses.into_iter().collect(),
                stretch,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let mut tally = Tally::default();
    for block in 0..store.class_cells.len().div_ceil(cell_class::BLOCK) {
        let first = block * cell_class::BLOCK;
        let n = cell_class::BLOCK.min(store.class_cells.len() - first);
        let starts = |i| store.class_starts.get(first + i);
        cell_class::tally(&mut tally.0, Column::Run.base(), n, starts)?;
    }
    for part in spare.into_inner().unwrap() {
        tally.0.merge(&part.0);
    }
    Ok((tally, surveys))
}

/// Write all sections of a store. The caller finishes the container.
pub(crate) fn write_archive_sections(
    store: &MoleculeStore,
    umis: &UmiEvidence,
    mut w: SectionWriter,
    options: &WriteOptions<'_>,
) -> Result<(SectionWriter, Written)> {
    options.check()?;
    let level = options.level;
    let clock = Clock::new();
    let tails = options
        .terminal_tails
        .then(|| prepare_terminal_tails(store))
        .transpose()?;
    let junctions = Junctions::new(&store.chains);
    let (tally, surveys) = count(store, &junctions)?;
    let layout = Layout::fit(&tally, store.typical_len)?;
    drop(tally);
    let chains = &store.chains;
    let chain_index = ChainIndex::new(chains, surveys.iter().map(|s| s.stretch).collect());
    let postings = postings(&surveys, &junctions, &chain_index);
    let cell_model = CellModel::fit(&store.classes_per_cell())?;
    clock.stage("count");

    let meta = serde_json::to_vec(&metadata(store, umis, tails.as_ref(), options)?)?;
    w.section("meta", &meta)?;
    if let Some(manifest) = options.alignment_provenance {
        w.section(ALIGNMENT_PROVENANCE_SECTION, &manifest.to_canonical_json()?)?;
    }
    if let Some(bytes) = options.junction_catalogue_bytes {
        w.section(JUNCTION_CATALOGUE_SECTION, bytes)?;
    }
    w.section("chroms", store.chrom_names.join("\n").as_bytes())?;

    let columns = Mutex::new([0f64; COLUMNS.len()]);
    let mut jobs: Vec<Job<'_>> = Vec::new();
    for (index, first) in (0..store.n_cells()).step_by(BARCODE_BLOCK).enumerate() {
        let cells = first..(first + BARCODE_BLOCK).min(store.n_cells());
        jobs.push(Box::new(move || {
            let raw = match &store.cell_names {
                Some(names) => {
                    let names = names[cells.clone()].iter().map(String::as_str);
                    evidence_io::barcode::encode(names, level)?
                }
                None => {
                    let text: Vec<u8> = store.packed_cells[cells.clone()]
                        .iter()
                        .flat_map(|&cell| evidence_io::umi::unpack(cell, 16))
                        .collect();
                    let text = std::str::from_utf8(&text)?;
                    let names = (0..cells.len()).map(|i| &text[16 * i..16 * (i + 1)]);
                    evidence_io::barcode::encode(names, level)?
                }
            };
            Section::new(format!("barcodes.{index}"), &raw, level)
        }));
    }
    let dictionaries = jobs.len();
    jobs.push(Box::new(|| {
        let mut raw = Vec::new();
        let alternatives = chains.part(chains.primary_len()..chains.len());
        alternatives.write(&mut raw);
        Section::new(ALTERNATIVE_CHAINS, &raw, level)
    }));
    jobs.push(Box::new(|| {
        let mut raw = Vec::new();
        store.patterns.write(&mut raw);
        Section::new("patterns", &raw, level)
    }));
    jobs.push(Box::new(|| {
        let mut raw = Vec::new();
        layout.write(&mut raw);
        cell_model.write(&mut raw);
        Section::new("models", &raw, level)
    }));
    jobs.push(Box::new(|| {
        let mut raw = Vec::new();
        chain_index.write(&mut raw);
        Section::new(CHAIN_INDEX, &raw, level)
    }));
    for (index, postings) in postings.iter().enumerate() {
        let entries = chain_index.entries(index);
        jobs.push(Box::new(move || {
            let mut raw = Vec::new();
            chains.part(entries.clone()).write(&mut raw);
            raw.extend_from_slice(postings);
            Section::new(format!("chains.{index}"), &raw, level)
        }));
    }
    for (index, chunk) in store.chunks.iter().enumerate() {
        let (layout, columns) = (&layout, &columns);
        jobs.push(Box::new(move || {
            let starts = Starts::new(&store.class_starts, chunk.classes())?;
            let mut encoding = Encoding::new(
                layout,
                &chunk.head,
                &store.chains,
                starts,
                chunk.pattern_base,
            );
            store.visit(chunk, |m| encoding.record(m))?;
            let (raw, bits) = encoding.finish(level)?;
            let mut columns = columns.lock().unwrap();
            columns
                .iter_mut()
                .zip(bits)
                .for_each(|(sum, bits)| *sum += bits);
            drop(columns);
            // Entropy-coded bytes do not compress further.
            Section::new(format!("c{index}"), &raw, 1)
        }));
    }
    jobs.push(Box::new(|| {
        let mut raw = Vec::new();
        for (chunk, survey) in store.chunks.iter().zip(&surveys) {
            let head = &chunk.head;
            for value in [
                head.chrom,
                head.start,
                head.records,
                chunk.classes().len() as u32,
                head.max_anchor - head.start,
                survey.cells,
            ] {
                put_varint(&mut raw, value as u64);
            }
        }
        Section::new("index.chunks", &raw, level)
    }));
    if options.access_index {
        jobs.push(Box::new(|| {
            let index = crate::accessindex::Index::build(store)?;
            Section::new(crate::accessindex::SECTION, &index.encode(), level)
        }));
    }
    for (index, cells) in store.class_cells.chunks(COC_BLOCK as usize).enumerate() {
        let (model, cell_model) = (&layout.model, &cell_model);
        jobs.push(Box::new(move || {
            let starts = |i| store.class_starts.get(index * COC_BLOCK as usize + i);
            let runs = Column::Run.base();
            let raw = cell_class::encode_section(cells, starts, cell_model, model, runs)?;
            Section::new(format!("coc.{index}"), &raw, 1)
        }));
    }
    if let Some(tails) = &tails {
        jobs.push(Box::new(|| {
            let raw = terminal_tail::encode_index(&tails.routes)?;
            Section::new(terminal_tail::TERMINAL_TAIL_INDEX_SECTION, &raw, level)
        }));
        for (name, raw) in &tails.sections {
            jobs.push(Box::new(move || Section::new(name.as_str(), raw, level)));
        }
    }
    jobs.push(Box::new(|| match umis {
        UmiEvidence::Hybrid(hybrid) => Section::new(crate::umicodec::SECTION, &hybrid.bytes, level),
        UmiEvidence::Edges(edges) => {
            let (mut raw, mut last) = (Vec::new(), 0i64);
            for &(a, b) in edges {
                put_svarint(&mut raw, a as i64 - last);
                last = a as i64;
                put_varint(&mut raw, (b - a) as u64);
            }
            Section::new("edges", &raw, level)
        }
    }));
    let umi_job = jobs.len() - 1;
    write_sections(&mut w, &jobs, &[umi_job, dictionaries + 1, dictionaries])?;
    drop(jobs);
    clock.stage("encode");
    let written = Written {
        columns: columns.into_inner().unwrap(),
        terminal_tails: tails.map(|t| t.metadata),
    };
    Ok((w, written))
}

/// Chunks that use each junction: number of placements, number of chunks, and the chunks as
/// differences, the first one from that of the previous junction. One list per block of splice
/// chains.
fn postings(surveys: &[Survey], junctions: &Junctions, index: &ChainIndex) -> Vec<Vec<u8>> {
    let mut lists: Vec<(u64, Vec<u32>)> = vec![(0, Vec::new()); junctions.len()];
    for (chunk, survey) in surveys.iter().enumerate() {
        for &(junction, n) in &survey.junctions {
            let (total, chunks) = &mut lists[junction as usize];
            *total += n as u64;
            chunks.push(chunk as u32);
        }
    }
    let mut blocks = vec![Vec::new(); index.blocks()];
    let mut firsts = vec![0i64; index.blocks()];
    for (&(chrom, donor, _), (total, chunks)) in junctions.sites().iter().zip(lists) {
        let block = index.block_of(chrom, donor);
        let raw = &mut blocks[block];
        put_varint(raw, total);
        put_varint(raw, chunks.len() as u64);
        let Some(&first) = chunks.first() else {
            continue;
        };
        put_svarint(raw, first as i64 - firsts[block]);
        firsts[block] = first as i64;
        for pair in chunks.windows(2) {
            put_varint(raw, (pair[1] - pair[0]) as u64);
        }
    }
    blocks
}

fn metadata(
    store: &MoleculeStore,
    umis: &UmiEvidence,
    tails: Option<&PreparedTerminalTails>,
    options: &WriteOptions<'_>,
) -> Result<serde_json::Map<String, serde_json::Value>> {
    let mut meta = serde_json::Map::new();
    let mut set = |key: &str, value: serde_json::Value| meta.insert(key.into(), value);
    set("mols", json!(store.n_records));
    set("cells", json!(store.n_cells()));
    set("classes", json!(store.n_classes));
    set("chains", json!(store.chains.len()));
    set("patterns", json!(store.patterns.len()));
    set("chunk_bp", json!(options.chunk_bp));
    set("chunk_streams", json!(CODEC_STREAMS));
    set("coc_block", json!(COC_BLOCK));
    set("barcode_block", json!(BARCODE_BLOCK));
    set("codec", json!(CODEC));
    if options.chunk_records != 0 {
        set("chunk_record_target", json!(options.chunk_records));
    }
    if options.access_index {
        set("access_index", json!(crate::accessindex::SCHEMA));
    }
    if let Some(signature) = options.genome_sig {
        set("genome_sig", serde_json::to_value(signature)?);
    }
    if let Some(binding) = options.genome_reference_binding {
        set("genome_reference_binding", serde_json::to_value(binding)?);
    }
    if options.alignment_provenance.is_some() {
        set("evidence_schema", json!(MOLECULAR_EVIDENCE_SCHEMA));
        set("alignment_provenance", json!(ALIGNMENT_PROVENANCE_SCHEMA));
    }
    if let Some(tails) = tails {
        set("terminal_tail", serde_json::to_value(&tails.metadata)?);
    }
    if store.cell_names.is_some() {
        set("cell_barcode_encoding", json!("names"));
    }
    if options.uncorrected {
        set("cell_barcodes", json!("uncorrected"));
    }
    match umis {
        UmiEvidence::Edges(edges) => {
            set("edges", json!(edges.len()));
        }
        UmiEvidence::Hybrid(hybrid) => {
            set("edges", json!(0));
            set("umi_encoding", json!(hybrid.encoding()));
            set("umi_hybrid", serde_json::to_value(&hybrid.stats)?);
        }
    }
    Ok(meta)
}

struct PreparedTerminalTails {
    metadata: TerminalTailMetadata,
    routes: Vec<TerminalTailRoute>,
    sections: Vec<(String, Vec<u8>)>,
}

fn prepare_terminal_tails(store: &MoleculeStore) -> Result<PreparedTerminalTails> {
    let parts: Vec<Option<(TerminalTailRoute, Vec<u8>)>> = store
        .chunks
        .par_iter()
        .enumerate()
        .map(|(index, chunk)| {
            let mut selected = Vec::new();
            let (mut min_anchor, mut max_anchor, mut count) = (u32::MAX, 0, 0u32);
            let mut ordinal = 0u32;
            store.visit(chunk, |m| {
                if !m.tails.is_empty() {
                    let event = |&(anchor, signal): &(u32, _)| EncodedTerminalTailEvent {
                        anchor_delta: i64::from(anchor) - i64::from(m.anchor),
                        reverse: m.reverse,
                        signal,
                    };
                    for &(anchor, _) in &m.tails {
                        min_anchor = min_anchor.min(anchor);
                        max_anchor = max_anchor.max(anchor);
                        count += 1;
                    }
                    selected.push(EncodedTerminalTailMolecule {
                        local_ordinal: ordinal,
                        events: m.tails.iter().map(event).collect(),
                    });
                }
                ordinal += 1;
                Ok(())
            })?;
            if selected.is_empty() {
                return Ok(None);
            }
            let route = TerminalTailRoute {
                chunk: u32::try_from(index).context("terminal-tail chunk id overflow")?,
                chrom: chunk.head.chrom,
                min_anchor,
                max_anchor,
                selected_molecules: u32::try_from(selected.len())?,
                events: count,
            };
            Ok(Some((
                route,
                terminal_tail::encode_chunk(chunk.head.records, &selected)?,
            )))
        })
        .collect::<Result<_>>()?;
    let (routes, sections): (Vec<_>, Vec<_>) = parts
        .into_iter()
        .flatten()
        .map(|(route, raw)| (route, (format!("tail.c{}", route.chunk), raw)))
        .unzip();
    let metadata = TerminalTailMetadata::new(
        routes.iter().map(|r| u64::from(r.selected_molecules)).sum(),
        routes.iter().map(|r| u64::from(r.events)).sum(),
        u32::try_from(routes.len()).context("terminal-tail route count exceeds u32")?,
    );
    metadata.validate()?;
    Ok(PreparedTerminalTails {
        metadata,
        routes,
        sections,
    })
}
