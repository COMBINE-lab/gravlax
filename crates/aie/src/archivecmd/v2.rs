//! The layout archives had before native geometry.
//!
//! Placements refer to an archive-wide dictionary of whole shapes, multimapper patterns list all
//! alternatives with their shapes, and a chunk holds ten separately coded streams. Existing
//! archives stay readable; nothing writes this layout any more.

use super::{ChunkInfo, MoleculeIdentity, COC_BLOCK};
use crate::rows::{MolChain, MolRec, PatAlt, SAME_SHAPE};
use anyhow::{bail, Context, Result};
use evidence_io::archive::Shape;
use evidence_io::format::{Cursor, SectionReader};
use evidence_io::rans::Table;
use smallvec::SmallVec;
use std::sync::Arc;

pub(super) const CODEC: &str = "rans2";
pub(super) const CODEC_STREAMS: u64 = 10;

/// Archive-wide parts that decoding chunks requires.
pub struct Codec {
    pub tables: Vec<Table>,
    shapes: Option<Arc<Vec<Shape>>>,
    patterns: Option<Arc<Vec<Vec<PatAlt>>>>,
}

impl Codec {
    pub(super) fn open(reader: &mut SectionReader) -> Result<Self> {
        Ok(Self {
            tables: read_rans_tables(reader)?,
            shapes: None,
            patterns: None,
        })
    }

    pub(super) fn load(&mut self, reader: &mut SectionReader, alternatives: bool) -> Result<()> {
        if self.shapes.is_none() {
            self.shapes = Some(Arc::new(read_shapes(reader)?));
        }
        if alternatives && self.patterns.is_none() {
            self.patterns = Some(Arc::new(decode_patterns(&reader.read("patterns")?)?));
        }
        Ok(())
    }

    /// Empty unless loaded.
    pub fn shapes(&self) -> Arc<Vec<Shape>> {
        self.shapes.clone().unwrap_or_default()
    }

    /// Empty unless loaded.
    pub fn patterns(&self) -> Arc<Vec<Vec<PatAlt>>> {
        self.patterns.clone().unwrap_or_default()
    }
}

/// The six rANS tables: five chunk streams (class, weight, rep.pos, mm.pos, mm.weight) plus the
/// cell-of-class value table used by rANS-coded coc blocks.
pub fn read_rans_tables(r: &mut SectionReader) -> Result<Vec<Table>> {
    let raw = r.read("rans.tables")?;
    let mut c = Cursor::new(&raw);
    let tables: Vec<_> = (0..6)
        .map(|_| Table::deserialize(&mut c))
        .collect::<Result<_>>()?;
    if !c.is_empty() {
        bail!(
            "rans.tables has {} trailing bytes",
            raw.len() - c.position()
        );
    }
    Ok(tables)
}

/// Decode one coc block. First byte tags the codec the writer chose for this block:
/// 0 = absolute-then-deltas, 1 = rANS over absolute ids (global coc table).
pub(super) fn decode_coc_block(comp: &[u8], raw_len: usize, coc_table: &Table) -> Result<Vec<u32>> {
    let raw = evidence_io::format::decompress(comp, raw_len)?;
    if raw.is_empty() {
        return Ok(Vec::new());
    }
    match raw[0] {
        0 => {
            let mut c = Cursor::new(&raw[1..]);
            let mut out = Vec::with_capacity(COC_BLOCK as usize);
            if c.is_empty() {
                return Ok(out);
            }
            let mut last = i64::try_from(c.varint()?).context("cell id exceeds i64")?;
            out.push(u32::try_from(last).context("cell id exceeds u32")?);
            while !c.is_empty() {
                last = last
                    .checked_add(c.svarint()?)
                    .context("cell-id delta overflow")?;
                out.push(u32::try_from(last).context("cell id is negative or exceeds u32")?);
            }
            Ok(out)
        }
        1 => evidence_io::rans::decode_limited(&raw[1..], coc_table, COC_BLOCK as usize)?
            .into_iter()
            .map(|v| u32::try_from(v).context("cell id exceeds u32"))
            .collect(),
        2 => {
            let mut c = Cursor::new(&raw[1..]);
            let mut out = Vec::new();
            while !c.is_empty() {
                let value = u32::try_from(c.varint()?).context("cell id exceeds u32")?;
                let count = usize::try_from(c.varint()?).context("cell run exceeds usize")?;
                if count == 0 || count > COC_BLOCK as usize - out.len() {
                    bail!("invalid cell run length");
                }
                out.resize(out.len() + count, value);
            }
            Ok(out)
        }
        b => bail!("unknown coc block codec {b}"),
    }
}

fn decode_shapes(raw: &[u8]) -> Result<Vec<Shape>> {
    let mut c = Cursor::new(raw);
    let mut shapes = Vec::new();
    while !c.is_empty() {
        let n = usize::try_from(c.varint()?).context("shape block count exceeds usize")?;
        let remaining = raw.len() - c.position();
        if n > remaining / 2 {
            bail!("shape declares {n} blocks in only {remaining} remaining bytes");
        }
        let mut blocks = Vec::with_capacity(n);
        for _ in 0..n {
            let offset = u32::try_from(c.varint()?).context("shape block offset exceeds u32")?;
            let length = u32::try_from(c.varint()?).context("shape block length exceeds u32")?;
            offset
                .checked_add(length)
                .context("shape block coordinate overflow")?;
            blocks.push((offset, length));
        }
        shapes.push(Shape { blocks });
    }
    Ok(shapes)
}

fn read_shapes(reader: &mut SectionReader) -> Result<Vec<Shape>> {
    match (reader.has("shapes"), reader.has(crate::shapecodec::SECTION)) {
        (true, false) => decode_shapes(&reader.read("shapes")?),
        (false, true) => crate::shapecodec::decode(&reader.read(crate::shapecodec::SECTION)?),
        _ => bail!("archive must have exactly one supported shape dictionary"),
    }
}

fn decode_patterns(raw: &[u8]) -> Result<Vec<Vec<PatAlt>>> {
    let mut c = Cursor::new(raw);
    let mut patterns = Vec::new();
    while !c.is_empty() {
        let n = usize::try_from(c.varint()?).context("pattern length exceeds usize")?;
        let remaining = raw.len() - c.position();
        if n > remaining / 2 {
            bail!("pattern declares {n} alternatives in only {remaining} remaining bytes");
        }
        let mut alts = Vec::with_capacity(n);
        for _ in 0..n {
            let cf = c.varint()?;
            let same = (cf >> 1) & 1 == 1;
            alts.push(PatAlt {
                chrom: u32::try_from(cf >> 2).context("pattern chromosome exceeds u32")?,
                strand_flip: cf & 1 == 1,
                offset: c.svarint()?,
                shape: if same {
                    SAME_SHAPE
                } else {
                    u32::try_from(c.varint()?).context("pattern shape exceeds u32")?
                },
            });
        }
        patterns.push(alts);
    }
    Ok(patterns)
}

pub fn decode_chunk_identities(
    raw: &[u8],
    info: &ChunkInfo,
    tables: &[Table],
) -> Result<Vec<MoleculeIdentity>> {
    let mut c = Cursor::new(raw);
    let mut streams = [&[][..]; 10];
    for stream in &mut streams {
        let len = usize::try_from(c.varint()?).context("chunk stream length overflow")?;
        *stream = c.take(len)?;
    }
    if !c.is_empty() {
        bail!("chunk has trailing bytes");
    }
    let table = tables.first().context("missing class rANS table")?;
    let classes = evidence_io::rans::decode_limited(streams[1], table, info.n_mols as usize)?;
    if classes.len() != info.n_mols as usize || streams[2].len() < info.n_mols as usize * 3 {
        bail!("identity projection cardinality mismatch");
    }
    let mut anchors = Cursor::new(streams[0]);
    let mut layout = Cursor::new(streams[2]);
    let (mut anchor, mut next) = (info.bin_start, info.class_base);
    let mut out = Vec::with_capacity(classes.len());
    for token in classes {
        anchor = anchor
            .checked_add(u32::try_from(anchors.varint()?)?)
            .context("anchor overflow")?;
        if anchor > info.max_anchor {
            bail!("anchor outside chunk envelope");
        }
        let class = if token == 0 {
            let class = next;
            next = next.checked_add(1).context("class overflow")?;
            class
        } else {
            next.checked_sub(u32::try_from(token)?)
                .context("class backreference underflow")?
        };
        let strand = layout.byte()?;
        let chains = layout.varint()?;
        let mms = layout.varint()?;
        if strand > 1 || (chains == 0 && mms == 0) {
            bail!("invalid projected molecule layout");
        }
        out.push(MoleculeIdentity {
            class,
            anchor,
            reverse: strand != 0,
        });
    }
    if !anchors.is_empty() || !layout.is_empty() {
        bail!("identity projection has trailing values");
    }
    Ok(out)
}

/// Decode one chunk section into molecule records. `cell_of_class` is the global per-class cell
/// table from the dictionaries; backref molecules routinely reference classes introduced in other
/// chunks (same cell+UMI at another locus), so cell resolution is global by construction. Pass
/// `None` to defer cell resolution (lazy queries): `cell` is then `u32::MAX` and callers resolve
/// via `LazyArchive::cell_of` for the molecules they actually touch.
pub fn decode_chunk(
    raw: &[u8],
    info: &ChunkInfo,
    cell_of_class: Option<&[u32]>,
    tables: &[Table],
) -> Result<Vec<MolRec>> {
    if tables.len() < 5 {
        bail!("chunk decoder needs five rANS tables, got {}", tables.len());
    }
    let mut top = Cursor::new(raw);
    let mut streams: Vec<&[u8]> = Vec::with_capacity(10);
    for _ in 0..10 {
        let len = usize::try_from(top.varint()?).context("chunk stream length is too large")?;
        streams.push(top.take(len)?);
    }
    if !top.is_empty() {
        bail!("chunk has {} trailing bytes", raw.len() - top.position());
    }
    let (mut anchor_c, mut layout_c) = (Cursor::new(streams[0]), Cursor::new(streams[2]));
    let (mut rep_shape_c, mut mm_shape_c, mut mm_pat_c) = (
        Cursor::new(streams[5]),
        Cursor::new(streams[7]),
        Cursor::new(streams[8]),
    );
    // The byte-layout stream gives tight bounds for every rANS stream. Probe it before allocating
    // decoded vectors so a corrupt count cannot amplify a small chunk into unbounded work.
    let mut layout_probe = Cursor::new(streams[2]);
    if info.n_mols as usize > streams[2].len() / 3 {
        bail!("layout stream is too short for {} molecules", info.n_mols);
    }
    let (mut n_chains_total, mut n_mms_total, mut mols_with_chains) = (0usize, 0usize, 0usize);
    for _ in 0..info.n_mols {
        layout_probe.byte()?;
        let n_chains =
            usize::try_from(layout_probe.varint()?).context("chain count is too large")?;
        let n_mms =
            usize::try_from(layout_probe.varint()?).context("multimapper count is too large")?;
        n_chains_total = n_chains_total
            .checked_add(n_chains)
            .context("chain count overflow")?;
        n_mms_total = n_mms_total
            .checked_add(n_mms)
            .context("multimapper count overflow")?;
        mols_with_chains += usize::from(n_chains > 0);
    }
    if !layout_probe.is_empty() {
        bail!("layout stream has trailing bytes");
    }
    // rANS streams pre-decode fully; the chunk is the access unit so this is the working set.
    let class_v = evidence_io::rans::decode_limited(streams[1], &tables[0], info.n_mols as usize)?;
    let weight_v = evidence_io::rans::decode_limited(streams[3], &tables[1], n_chains_total)?;
    if weight_v.len() != n_chains_total {
        bail!(
            "weight stream has {} values for {n_chains_total} chains",
            weight_v.len()
        );
    }
    let n_reps_total = weight_v.iter().try_fold(0usize, |sum, w| {
        sum.checked_add(if w & 1 == 1 { 2 } else { 1 })
            .context("representative count overflow")
    })?;
    let n_rep_positions = n_reps_total
        .checked_sub(mols_with_chains)
        .context("representative elision count underflow")?;
    let rep_pos_v = evidence_io::rans::decode_limited(streams[4], &tables[2], n_rep_positions)?;
    let mm_pos_v = evidence_io::rans::decode_limited(streams[6], &tables[3], n_mms_total)?;
    let mm_w_v = evidence_io::rans::decode_limited(streams[9], &tables[4], n_mms_total)?;
    if class_v.len() != info.n_mols as usize {
        bail!(
            "class stream has {} values for {} molecules",
            class_v.len(),
            info.n_mols
        );
    }
    let (mut ci, mut wi, mut rpi, mut mpi, mut mwi) = (0usize, 0usize, 0usize, 0usize, 0usize);

    let mut mols = Vec::with_capacity(info.n_mols as usize);
    let (mut lanchor, mut next_class) = (info.bin_start, info.class_base);
    for _ in 0..info.n_mols {
        let anchor_delta = u32::try_from(anchor_c.varint()?).context("anchor delta exceeds u32")?;
        let anchor = lanchor
            .checked_add(anchor_delta)
            .context("anchor coordinate overflow")?;
        lanchor = anchor;
        let ctok = *class_v.get(ci).context("class stream underrun")?;
        ci += 1;
        let umi_class = if ctok == 0 {
            let id = next_class;
            next_class = next_class.checked_add(1).context("UMI class id overflow")?;
            id
        } else {
            let backref = u32::try_from(ctok).context("UMI class back-reference exceeds u32")?;
            next_class
                .checked_sub(backref)
                .context("UMI class back-reference underflow")?
        };
        let cell = match cell_of_class {
            Some(t) => *t
                .get(umi_class as usize)
                .ok_or_else(|| anyhow::anyhow!("class {umi_class} beyond cellofclass table"))?,
            None => u32::MAX,
        };
        let strand_rev = layout_c.byte()? != 0;
        let n_chains = usize::try_from(layout_c.varint()?).context("chain count is too large")?;
        let elide_first_rep = n_chains > 0;
        let n_mms =
            usize::try_from(layout_c.varint()?).context("multimapper count is too large")?;
        if n_chains > weight_v.len().saturating_sub(wi) {
            bail!("chunk declares more chains than the weight stream contains");
        }
        if n_mms > mm_pos_v.len().saturating_sub(mpi) || n_mms > mm_w_v.len().saturating_sub(mwi) {
            bail!("chunk declares more multimappers than its value streams contain");
        }
        let mut chains: SmallVec<[MolChain; 1]> = SmallVec::with_capacity(n_chains);
        let mut first_rep = true;
        for _ in 0..n_chains {
            let wv = *weight_v.get(wi).context("chain-weight stream underrun")?;
            wi += 1;
            let weight = u32::try_from(wv >> 1).context("chain weight exceeds u32")?;
            let two = wv & 1 == 1;
            let mut reps: SmallVec<[(u32, u32); 2]> = SmallVec::new();
            for _ in 0..if two { 2 } else { 1 } {
                let pos = if first_rep && elide_first_rep {
                    anchor
                } else {
                    let delta = u32::try_from(
                        *rep_pos_v
                            .get(rpi)
                            .context("representative-position stream underrun")?,
                    )
                    .context("representative-position delta exceeds u32")?;
                    rpi += 1;
                    anchor
                        .checked_add(delta)
                        .context("representative position overflow")?
                };
                first_rep = false;
                let shape = u32::try_from(rep_shape_c.varint()?)
                    .context("representative shape id exceeds u32")?;
                reps.push((pos, shape));
            }
            chains.push(MolChain { weight, reps });
        }
        let mut mms: SmallVec<[(u32, u32, u32, u32); 1]> = SmallVec::with_capacity(n_mms);
        for _ in 0..n_mms {
            let delta = u32::try_from(
                *mm_pos_v
                    .get(mpi)
                    .context("multimapper-position stream underrun")?,
            )
            .context("multimapper-position delta exceeds u32")?;
            let mp = anchor
                .checked_add(delta)
                .context("multimapper position overflow")?;
            mpi += 1;
            let mw = u32::try_from(
                *mm_w_v
                    .get(mwi)
                    .context("multimapper-weight stream underrun")?,
            )
            .context("multimapper weight exceeds u32")?;
            mwi += 1;
            let shape =
                u32::try_from(mm_shape_c.varint()?).context("multimapper shape id exceeds u32")?;
            let pattern =
                u32::try_from(mm_pat_c.varint()?).context("multimapper pattern id exceeds u32")?;
            mms.push((mp, shape, pattern, mw));
        }
        mols.push(MolRec {
            cell,
            umi_class,
            chrom: info.chrom,
            strand_rev,
            chains,
            mms,
        });
    }
    if ci != class_v.len()
        || wi != weight_v.len()
        || rpi != rep_pos_v.len()
        || mpi != mm_pos_v.len()
        || mwi != mm_w_v.len()
    {
        bail!(
            "chunk value-stream length mismatch: class {ci}/{}, weight {wi}/{}, rep.pos {rpi}/{}, mm.pos {mpi}/{}, mm.weight {mwi}/{}",
            class_v.len(),
            weight_v.len(),
            rep_pos_v.len(),
            mm_pos_v.len(),
            mm_w_v.len()
        );
    }
    for (name, cursor) in [
        ("anchor", &anchor_c),
        ("layout", &layout_c),
        ("rep.shape", &rep_shape_c),
        ("mm.shape", &mm_shape_c),
        ("mm.pattern", &mm_pat_c),
    ] {
        if !cursor.is_empty() {
            bail!("chunk {name} stream has trailing bytes");
        }
    }
    Ok(mols)
}

/// Junction catalogue `(chromosome, donor, acceptor)`, which must be in strict coordinate order.
pub(super) fn decode_junctions(raw: &[u8]) -> Result<Vec<(u32, u32, u32)>> {
    let mut c = Cursor::new(raw);
    let mut next = |what: &str| -> Result<Option<u32>> {
        if c.is_empty() {
            return Ok(None);
        }
        Ok(Some(
            u32::try_from(c.varint()?).with_context(|| format!("junction {what} exceeds u32"))?,
        ))
    };
    let mut out: Vec<(u32, u32, u32)> = Vec::new();
    while let Some(chrom) = next("chromosome")? {
        let last = out.last().filter(|j| j.0 == chrom).map_or(0, |j| j.1);
        let donor = next("donor")?.context("junction catalogue ends early")?;
        let donor = last.checked_add(donor).context("junction donor overflow")?;
        let span = next("span")?.context("junction catalogue ends early")?;
        let acceptor = donor
            .checked_add(span)
            .context("junction acceptor overflow")?;
        out.push((chrom, donor, acceptor));
    }
    if out.windows(2).any(|pair| pair[0] >= pair[1]) {
        bail!("archive junction catalogue is not strictly coordinate-sorted");
    }
    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use evidence_io::archive::put_varint;

    #[test]
    fn junction_catalogue_restarts_donors_per_chromosome() {
        let mut raw = Vec::new();
        for value in [0, 100, 100, 0, 50, 100, 1, 10, 10] {
            put_varint(&mut raw, value);
        }
        let expected = vec![(0, 100, 200), (0, 150, 250), (1, 10, 20)];
        assert_eq!(decode_junctions(&raw).unwrap(), expected);
        assert!(decode_junctions(&raw[..raw.len() - 1]).is_err());
    }

    #[test]
    fn cell_runs_roundtrip_and_reject_invalid_expansion() {
        let table = Table::from_counts(&[0; evidence_io::rans::NSYM]).unwrap();
        let decode = |raw: &[u8]| {
            decode_coc_block(
                &evidence_io::format::compress(raw, 1).unwrap(),
                raw.len(),
                &table,
            )
        };
        assert_eq!(decode(&[2, 7, 3, 9, 1]).unwrap(), vec![7, 7, 7, 9]);
        assert!(decode(&[2, 7]).is_err());
        assert!(decode(&[2, 7, 0]).is_err());
        assert!(decode(&[99]).is_err());
        let mut overflow = vec![2, 7];
        put_varint(&mut overflow, COC_BLOCK as u64 + 1);
        assert!(decode(&overflow).is_err());
    }
}
