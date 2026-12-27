//! Reading archives of either layout.
//!
//! Everything that depends on how records are stored sits behind [`ChunkReader`]: callers name a
//! chunk and get its records together with the dictionaries their ids refer to.

use super::{
    archive_capabilities, archive_identity, check_layout, required_meta_u32, required_meta_usize,
    v2, ArchiveContentIdentity, COC_BLOCK,
};
use crate::barcodes::{BarcodeBlock, Barcodes};
use crate::rows::{concat, Extracted, MolRec, ReplayCounts, ReplayRowsAccumulator, UmiFilter};
use crate::shapes::{merge, ChunkRecords, Expander};
use crate::umicodec::HybridUmiStore;
use crate::velocity::{VelocityAccumulator, VelocityCounts};
use anyhow::{bail, Context, Result};
use evidence_io::barcode;
use evidence_io::cell_class::{self, Bits, CellModel};
use evidence_io::chain::ChainDict;
use evidence_io::chain_index::{ChainIndex, Stretch};
use evidence_io::chunk::{
    self, Chains, ChunkHead, Column, ColumnBits, Detail, Layout, Molecule, Starts,
};
use evidence_io::format::{decompress, Cursor, SectionReader};
use evidence_io::pattern::PatternDict;
use evidence_io::terminal_tail::{
    self, TerminalTailMetadata, TerminalTailRoute, TerminalTailSignal,
};
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet};
use std::ops::Range;
use std::path::Path;
use std::sync::OnceLock;

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ChunkInfo {
    pub chrom: u32,
    pub bin_start: u32,
    pub n_mols: u32,
    pub class_base: u32,
    pub max_anchor: u32,
    pub n_cells: u32,
}

/// One decoded terminal-tail event attached to a stable serialized molecule record.
/// `molecule_ordinal` is global within the archive; `(chunk, local_molecule_ordinal)` is the
/// equivalent routing key for bounded readers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct TerminalTailRecord {
    pub molecule_ordinal: u64,
    pub chunk: u32,
    pub local_molecule_ordinal: u32,
    pub cell: u32,
    pub umi_class: u32,
    pub chrom: u32,
    pub strand_rev: bool,
    pub anchor: u32,
    pub signal: TerminalTailSignal,
}

/// Projection sufficient to resolve sparse tail attachments. The complete chunk
/// payload remains authenticated, but unrelated child geometry is not decoded.
pub struct MoleculeIdentity {
    pub class: u32,
    pub anchor: u32,
    pub reverse: bool,
}

/// How an archive stores its records, with the archive-wide parts loaded so far.
pub enum Codec {
    /// Whole shapes in ten streams.
    V2(v2::Codec),
    /// Splice chains with positions, coded with context models.
    V3(Box<Native>),
}

/// Archive-wide parts of the native layout.
pub struct Native {
    layout: Layout,
    cells: CellModel,
    /// Read when the first splice chain is needed.
    chain_index: Option<ChainIndex>,
    /// Blocks of the splice chain dictionary read so far, unless all are in `chains`.
    chain_blocks: BTreeMap<usize, ChainBlock>,
    /// The part of the dictionary that consists of the blocks `joined`.
    chains: ChainDict,
    joined: BTreeSet<usize>,
    patterns: Option<PatternDict>,
}

struct ChainBlock {
    chains: ChainDict,
    /// Rows of the junctions that belong to the block, see [`for_each_posting`].
    postings: Vec<u8>,
}

pub(super) const CHAIN_INDEX: &str = "index.chains";
/// Whether a section is a block of the splice chain dictionary.
pub(crate) fn is_chain_block(section: &str) -> bool {
    let block = section.strip_prefix("chains.").unwrap_or("");
    !block.is_empty() && block.bytes().all(|byte| byte.is_ascii_digit())
}

/// Chains that only occur in alternative placements.
pub(super) const ALTERNATIVE_CHAINS: &str = "chains.alt";

impl Codec {
    fn open(reader: &mut SectionReader, n_cells: u32) -> Result<Self> {
        if !is_native(reader) {
            return Ok(Self::V2(v2::Codec::open(reader)?));
        }
        if !reader.has(CHAIN_INDEX) {
            bail!("archive has no {CHAIN_INDEX}: a development version wrote it; ingest it again");
        }
        let raw = reader.read("models")?;
        let mut c = Cursor::new(&raw);
        let layout = Layout::read(&mut c)?;
        let cells = CellModel::read(&mut c, n_cells)?;
        if !c.is_empty() {
            bail!("archive models have trailing bytes");
        }
        Ok(Self::V3(Box::new(Native {
            layout,
            cells,
            chain_index: None,
            chain_blocks: BTreeMap::new(),
            chains: ChainDict::default(),
            joined: BTreeSet::new(),
            patterns: None,
        })))
    }
}

impl Native {
    fn chain_index(&mut self, reader: &SectionReader) -> Result<&ChainIndex> {
        if self.chain_index.is_none() {
            self.chain_index = Some(ChainIndex::read(&read_raw(reader, CHAIN_INDEX)?)?);
        }
        Ok(self.chain_index.as_ref().expect("just loaded"))
    }

    /// Read those of the given blocks that have not been read yet.
    fn load_blocks(&mut self, reader: &SectionReader, blocks: &BTreeSet<usize>) -> Result<()> {
        self.chain_index(reader)?;
        let index = self.chain_index.as_ref().expect("just loaded");
        let read = blocks
            .iter()
            .filter(|block| !self.chain_blocks.contains_key(block))
            .collect::<Vec<_>>()
            .into_par_iter()
            .map(|&block| Ok((block, ChainBlock::read(reader, index, block)?)))
            .collect::<Result<Vec<_>>>()?;
        self.chain_blocks.extend(read);
        Ok(())
    }

    /// Load the splice chains that the given chunks depend on.
    fn load_chains(
        &mut self,
        reader: &SectionReader,
        chunks: impl IntoIterator<Item = usize>,
    ) -> Result<()> {
        let index = self.chain_index(reader)?;
        let mut needed = BTreeSet::new();
        for chunk in chunks {
            needed.extend(index.blocks_of_chunk(chunk)?);
        }
        self.join_blocks(reader, needed)
    }

    /// Load the alternatives of multimapped reads. They may name any splice chain.
    fn load_alternatives(&mut self, reader: &SectionReader) -> Result<()> {
        if self.patterns.is_none() {
            let blocks = 0..self.chain_index(reader)?.blocks();
            self.join_blocks(reader, blocks.collect())?;
            let alternatives = ChainDict::read(&read_raw(reader, ALTERNATIVE_CHAINS)?)?;
            self.chains.append(&alternatives)?;
            self.patterns = Some(PatternDict::read(&read_raw(reader, "patterns")?)?);
        }
        Ok(())
    }

    fn join_blocks(&mut self, reader: &SectionReader, mut needed: BTreeSet<usize>) -> Result<()> {
        let all = self.chain_index(reader)?.blocks();
        if needed.is_subset(&self.joined) {
            return Ok(());
        }
        needed.append(&mut self.joined);
        self.load_blocks(reader, &needed)?;
        self.chains = ChainDict::default();
        for block in &needed {
            self.chains.append(&self.chain_blocks[block].chains)?;
        }
        self.joined = needed;
        if self.joined.len() == all {
            self.chain_blocks.clear();
        }
        Ok(())
    }

    /// Splice chains for decoding one chunk.
    fn chains(&self, chunk: usize) -> Result<Chains<'_>> {
        let index = self
            .chain_index
            .as_ref()
            .context("splice chains are not loaded")?;
        if !index
            .blocks_of_chunk(chunk)?
            .all(|block| self.joined.contains(&block))
        {
            bail!("splice chains of chunk {chunk} are not loaded");
        }
        Ok(Chains {
            dict: &self.chains,
            reach: index.stretch(chunk)?.len,
        })
    }

    /// Junctions of some consecutive blocks with their support and chunks, in coordinate order.
    fn junction_postings(
        &mut self,
        reader: &SectionReader,
        blocks: Range<usize>,
    ) -> Result<Vec<JunctionPosting>> {
        let index = self.chain_index(reader)?;
        let sources = blocks
            .clone()
            .flat_map(|block| index.sources(block))
            .collect();
        self.load_blocks(reader, &sources)?;
        let index = self.chain_index.as_ref().expect("just loaded");
        let rows = blocks
            .into_par_iter()
            .map(|block| {
                let sources = index.sources(block).map(|b| &self.chain_blocks[&b].chains);
                let junctions = index.junctions(block, sources);
                let raw = &self.chain_blocks[&block].postings;
                let mut out = Vec::with_capacity(junctions.len());
                for_each_posting(
                    raw,
                    junctions.len(),
                    true,
                    |row, supporting_children, posts| {
                        if posts
                            .last()
                            .is_some_and(|&post| post as usize >= index.chunks())
                        {
                            bail!("junction postings name a missing chunk");
                        }
                        let (chrom, donor, acceptor) = junctions[row];
                        out.push(JunctionPosting {
                            chrom,
                            donor,
                            acceptor,
                            supporting_children,
                            posts: posts.to_vec(),
                        });
                        Ok(())
                    },
                )?;
                Ok(out)
            })
            .collect::<Result<Vec<_>>>()?;
        Ok(rows.into_iter().flatten().collect())
    }
}

impl ChainBlock {
    fn read(reader: &SectionReader, index: &ChainIndex, block: usize) -> Result<Self> {
        let raw = read_raw(reader, &format!("chains.{block}"))?;
        let mut c = Cursor::new(&raw);
        let chains = ChainDict::read_from(&mut c)?;
        index.check(block, &chains)?;
        Ok(Self {
            chains,
            postings: raw[c.position()..].to_vec(),
        })
    }
}

fn read_raw(reader: &SectionReader, section: &str) -> Result<Vec<u8>> {
    let (bytes, raw_len) = reader.read_compressed_at(section)?;
    decompress(&bytes, raw_len)
}

fn is_native(reader: &SectionReader) -> bool {
    reader.has("models")
}

/// The whole splice chain dictionary with its index.
fn read_chains(reader: &SectionReader) -> Result<(ChainDict, ChainIndex)> {
    let index = ChainIndex::read(&read_raw(reader, CHAIN_INDEX)?)?;
    let (blocks, alternatives) = rayon::join(
        || {
            let blocks = (0..index.blocks()).into_par_iter();
            let read = |block| Ok(ChainBlock::read(reader, &index, block)?.chains);
            blocks.map(read).collect::<Result<Vec<_>>>()
        },
        || ChainDict::read(&read_raw(reader, ALTERNATIVE_CHAINS)?),
    );
    let mut chains = ChainDict::default();
    for block in &blocks? {
        chains.append(block)?;
    }
    chains.append(&alternatives?)?;
    if chains.primary_len() != index.chains() {
        bail!("{ALTERNATIVE_CHAINS} lists chains that records use");
    }
    Ok((chains, index))
}

/// Both dictionaries of the native layout.
fn read_native_dictionaries(
    reader: &SectionReader,
) -> Result<((ChainDict, ChainIndex), PatternDict)> {
    let (chains, patterns) = rayon::join(
        || read_chains(reader),
        || PatternDict::read(&read_raw(reader, "patterns")?),
    );
    Ok((chains?, patterns?))
}

/// Cells of UMI classes, decoded block by block when first needed.
struct ClassBlocks {
    n_classes: u32,
    /// Classes per block.
    size: u32,
    blocks: Vec<OnceLock<ClassBlock>>,
    /// Sections of the native layout, which hold several blocks. In the older layout, a section is
    /// a block.
    sections: Vec<OnceLock<ClassSection>>,
}

struct ClassBlock {
    cells: OnceLock<Vec<u32>>,
    /// Which classes begin a run; the older layout has no use for it.
    starts: Bits,
}

struct ClassSection {
    raw: Vec<u8>,
    blocks: Vec<Range<usize>>,
}

impl ClassBlocks {
    fn new(n_classes: u32, codec: &Codec) -> Self {
        let size = match codec {
            Codec::V2(_) => COC_BLOCK,
            Codec::V3(_) => cell_class::BLOCK as u32,
        };
        Self::empty(n_classes, size)
    }

    fn empty(n_classes: u32, size: u32) -> Self {
        fn slots<T>(n: u32) -> Vec<OnceLock<T>> {
            (0..n).map(|_| OnceLock::new()).collect()
        }
        Self {
            n_classes,
            size,
            blocks: slots(n_classes.div_ceil(size)),
            sections: slots(n_classes.div_ceil(COC_BLOCK)),
        }
    }

    /// Number of classes in the block or section `index` that holds up to `size` of them.
    fn classes_in(&self, index: usize, size: u32) -> usize {
        (self.n_classes as usize - index * size as usize).min(size as usize)
    }

    /// Encoded bytes of a block of the native layout.
    fn encoded(&self, reader: &SectionReader, block: usize) -> Result<&[u8]> {
        let blocks_per_section = COC_BLOCK as usize / cell_class::BLOCK;
        let index = block / blocks_per_section;
        let slot = &self.sections[index];
        let section = match slot.get() {
            Some(section) => section,
            None => {
                let (bytes, raw_len) = reader.read_compressed_at(&format!("coc.{index}"))?;
                let raw = decompress(&bytes, raw_len)?;
                let blocks = cell_class::locate(&raw, self.classes_in(index, COC_BLOCK))?;
                slot.get_or_init(|| ClassSection { raw, blocks })
            }
        };
        Ok(&section.raw[section.blocks[block % blocks_per_section].clone()])
    }

    /// Decode the cells of the given ascending blocks in parallel.
    fn load(&self, reader: &SectionReader, codec: &Codec, blocks: &[u32]) -> Result<()> {
        let blocks_per_section = COC_BLOCK / self.size;
        blocks
            .par_chunk_by(|a, b| a / blocks_per_section == b / blocks_per_section)
            .try_for_each(|blocks| {
                // The first block reads the section that the others share.
                self.cells(reader, codec, blocks[0] as usize)?;
                blocks[1..]
                    .par_iter()
                    .try_for_each(|&block| self.cells(reader, codec, block as usize).map(|_| ()))
            })
    }

    /// The cell of every class, and which classes begin a run.
    fn read(self, reader: &SectionReader, codec: &Codec) -> Result<(Vec<u32>, Bits)> {
        let all: Vec<u32> = (0..self.blocks.len() as u32).collect();
        self.load(reader, codec, &all)?;
        let mut cells = Vec::with_capacity(self.blocks.len());
        let mut starts = Bits::default();
        for block in self.blocks {
            let block = block.into_inner().expect("every block was decoded");
            starts.extend(&block.starts, 0..block.starts.len());
            cells.push(block.cells.into_inner().expect("cells were decoded"));
        }
        Ok((concat(cells), starts))
    }

    fn block(&self, reader: &SectionReader, codec: &Codec, index: usize) -> Result<&ClassBlock> {
        let slot = self
            .blocks
            .get(index)
            .context("UMI class lies beyond the archive's classes")?;
        if let Some(block) = slot.get() {
            return Ok(block);
        }
        let n = self.classes_in(index, self.size);
        let block = match codec {
            Codec::V2(codec) => {
                let (bytes, raw_len) = reader.read_compressed_at(&format!("coc.{index}"))?;
                let cells = v2::decode_coc_block(&bytes, raw_len, &codec.tables[5])?;
                if cells.len() != n {
                    bail!(
                        "cell-of-class block {index} holds {} of {n} classes",
                        cells.len()
                    );
                }
                ClassBlock {
                    cells: cells.into(),
                    starts: Bits::default(),
                }
            }
            Codec::V3(native) => {
                let (raw, runs) = (self.encoded(reader, index)?, Column::Run.base());
                ClassBlock {
                    cells: OnceLock::new(),
                    starts: cell_class::decode_starts(raw, n, &native.layout.model, runs)?,
                }
            }
        };
        // Another thread may have been faster; both results are the same.
        Ok(slot.get_or_init(|| block))
    }

    fn cells(&self, reader: &SectionReader, codec: &Codec, index: usize) -> Result<&[u32]> {
        let block = self.block(reader, codec, index)?;
        if let Some(cells) = block.cells.get() {
            return Ok(cells);
        }
        let Codec::V3(native) = codec else {
            unreachable!("the older layout decodes cells at once");
        };
        let raw = self.encoded(reader, index)?;
        let cells = cell_class::decode_cells(raw, &block.starts, &native.cells)?;
        Ok(block.cells.get_or_init(|| cells))
    }

    /// Run starts of consecutive classes, which may span several blocks.
    fn starts(&self, reader: &SectionReader, codec: &Codec, range: Range<usize>) -> Result<Bits> {
        let mut out = Bits::default();
        let mut at = range.start;
        while at < range.end {
            let index = at / self.size as usize;
            let first = index * self.size as usize;
            let block = self.block(reader, codec, index)?;
            let end = (range.end - first).min(block.starts.len());
            if end <= at - first {
                bail!("chunk introduces UMI classes beyond the archive's");
            }
            out.extend(&block.starts, at - first..end);
            at = first + end;
        }
        Ok(out)
    }
}

/// What a chunk decoder knows about UMI classes.
#[derive(Clone, Copy)]
enum Classes<'a> {
    /// Everything is loaded, and records get their cells.
    Loaded { cells: &'a [u32], starts: &'a Bits },
    /// Blocks are decoded as chunks touch them; records carry `u32::MAX` instead of a cell.
    Lazy(&'a ClassBlocks),
}

/// Decodes chunks of one archive. Worker threads share it.
#[derive(Clone, Copy)]
pub struct ChunkReader<'a> {
    reader: &'a SectionReader,
    codec: &'a Codec,
    classes: Classes<'a>,
    alternatives: bool,
}

impl ChunkReader<'_> {
    fn raw(&self, index: usize) -> Result<Vec<u8>> {
        let (bytes, raw_len) = self.reader.read_compressed_at(&format!("c{index}"))?;
        decompress(&bytes, raw_len)
    }

    /// Records of one chunk. Without cells loaded, `cell` is `u32::MAX` and callers resolve
    /// classes through [`LazyArchive::cell_of`] for the records they keep.
    pub fn read(&self, index: usize, info: &ChunkInfo) -> Result<ChunkRecords> {
        let raw = self.raw(index)?;
        match self.codec {
            Codec::V2(codec) => {
                let cells = match self.classes {
                    Classes::Loaded { cells, .. } => Some(cells),
                    Classes::Lazy(_) => None,
                };
                Ok(ChunkRecords {
                    mols: v2::decode_chunk(&raw, info, cells, &codec.tables)?,
                    shapes: codec.shapes(),
                    patterns: if self.alternatives {
                        codec.patterns()
                    } else {
                        Default::default()
                    },
                })
            }
            Codec::V3(native) => {
                let chains = native.chains(index)?;
                let patterns = if self.alternatives {
                    Some(
                        native
                            .patterns
                            .as_ref()
                            .context("multimapper patterns are not loaded")?,
                    )
                } else {
                    None
                };
                let mut out = Expander::new(info.chrom, info.n_mols, chains.dict, patterns);
                self.decode(native, &raw, info, chains, Detail::Full, |m| out.push(m))?;
                Ok(out.finish())
            }
        }
    }

    /// Visit the records of one chunk as the archive numbers their cells, classes, splice chains and
    /// patterns. Terminal tails are not among them.
    pub(super) fn molecules(
        &self,
        index: usize,
        info: &ChunkInfo,
        visit: impl FnMut(&mut Molecule) -> Result<()>,
    ) -> Result<()> {
        let Codec::V3(native) = self.codec else {
            bail!("records of the older archive layout have no splice chains");
        };
        let (raw, chains) = (self.raw(index)?, native.chains(index)?);
        self.decode(native, &raw, info, chains, Detail::Full, visit)
    }

    fn identities(&self, index: usize, info: &ChunkInfo) -> Result<Vec<MoleculeIdentity>> {
        let raw = self.raw(index)?;
        match self.codec {
            Codec::V2(codec) => v2::decode_chunk_identities(&raw, info, &codec.tables),
            Codec::V3(native) => {
                let mut out = Vec::with_capacity(info.n_mols as usize);
                // Identities do not depend on splice chains.
                let chains = Chains::all(&native.chains);
                self.decode(native, &raw, info, chains, Detail::Identity, |m| {
                    out.push(MoleculeIdentity {
                        class: m.class,
                        anchor: m.anchor,
                        reverse: m.reverse,
                    });
                    Ok(())
                })?;
                Ok(out)
            }
        }
    }

    /// Bits that each column takes in one chunk.
    pub fn column_bits(&self, index: usize, info: &ChunkInfo) -> Result<ColumnBits> {
        self.examine(index, info, chunk::column_bits)
    }

    /// The splice chains that decoding a chunk really depends on.
    fn stretch(&self, index: usize, info: &ChunkInfo) -> Result<Stretch> {
        self.examine(index, info, chunk::stretch)
    }

    fn examine<T>(
        &self,
        index: usize,
        info: &ChunkInfo,
        with: impl Fn(&[u8], &ChunkHead, &Layout, Chains<'_>, Starts<'_>) -> Result<T>,
    ) -> Result<T> {
        let (Codec::V3(native), Classes::Loaded { starts, .. }) = (self.codec, self.classes) else {
            bail!("only fully loaded archives of the current layout can be examined");
        };
        let raw = self.raw(index)?;
        let first = info.class_base as usize;
        let introduced = first..first + chunk::introduced(&raw)? as usize;
        let starts = Starts::new(starts, introduced)?;
        with(
            &raw,
            &info.head(),
            &native.layout,
            native.chains(index)?,
            starts,
        )
    }

    fn decode(
        &self,
        native: &Native,
        raw: &[u8],
        info: &ChunkInfo,
        chains: Chains<'_>,
        detail: Detail,
        mut visit: impl FnMut(&mut Molecule) -> Result<()>,
    ) -> Result<()> {
        let head = info.head();
        let first = info.class_base as usize;
        let introduced = first..first + chunk::introduced(raw)? as usize;
        match self.classes {
            Classes::Loaded { cells, starts } => {
                let starts = Starts::new(starts, introduced)?;
                chunk::decode(raw, &head, detail, &native.layout, chains, starts, |m| {
                    let cell = cells.get(m.class as usize);
                    m.cell = *cell.context("record names a UMI class beyond the archive's")?;
                    visit(m)
                })
            }
            Classes::Lazy(blocks) => {
                let starts = blocks.starts(self.reader, self.codec, introduced)?;
                let starts = Starts::new(&starts, 0..starts.len())?;
                chunk::decode(raw, &head, detail, &native.layout, chains, starts, |m| {
                    m.cell = u32::MAX;
                    visit(m)
                })
            }
        }
    }
}

impl ChunkInfo {
    pub(super) fn head(&self) -> ChunkHead {
        ChunkHead {
            chrom: self.chrom,
            start: self.bin_start,
            max_anchor: self.max_anchor,
            records: self.n_mols,
            class_base: self.class_base,
        }
    }
}

pub fn read_chunk_index(r: &mut SectionReader) -> Result<Vec<ChunkInfo>> {
    // The newer layout lists how many classes each chunk introduces instead of their running sum.
    let native = is_native(r);
    let raw = r.read("index.chunks")?;
    let mut c = Cursor::new(&raw);
    let mut out = Vec::new();
    let mut classes = 0u32;
    while !c.is_empty() {
        let chrom = u32::try_from(c.varint()?).context("chunk chromosome id exceeds u32")?;
        let bin_start = u32::try_from(c.varint()?).context("chunk start exceeds u32")?;
        let n_mols = u32::try_from(c.varint()?).context("chunk molecule count exceeds u32")?;
        let mut class_base = u32::try_from(c.varint()?).context("chunk class count exceeds u32")?;
        if native {
            let next = classes
                .checked_add(class_base)
                .context("UMI class count exceeds u32")?;
            class_base = std::mem::replace(&mut classes, next);
        }
        let max_delta = u32::try_from(c.varint()?).context("chunk max-anchor delta exceeds u32")?;
        let max_anchor = bin_start
            .checked_add(max_delta)
            .context("chunk max-anchor overflow")?;
        let n_cells = u32::try_from(c.varint()?).context("chunk cell count exceeds u32")?;
        out.push(ChunkInfo {
            chrom,
            bin_start,
            n_mols,
            class_base,
            max_anchor,
            n_cells,
        });
    }
    Ok(out)
}

/// Whether barcodes are arbitrary text; otherwise they all have 16 bases.
fn barcodes_are_text(meta: &serde_json::Value) -> Result<bool> {
    match meta.get("cell_barcode_encoding").map(|v| v.as_str()) {
        None => Ok(false),
        Some(Some("names")) => Ok(true),
        Some(other) => bail!("unsupported cell_barcode_encoding {other:?}"),
    }
}

/// Barcodes of the current layout before any is loaded. Gravlax 0.3.0 wrote them all to one section.
fn unloaded_barcodes(r: &SectionReader, meta: &serde_json::Value) -> Result<Barcodes> {
    let cells = required_meta_u32(meta, "cells")? as usize;
    let block = match meta.get("barcode_block") {
        None => cells.max(1),
        Some(_) => required_meta_u32(meta, "barcode_block")? as usize,
    };
    if block == 0 || cells.div_ceil(block) > r.entries().len() {
        bail!("archive cannot have {cells} barcodes in blocks of {block}");
    }
    Ok(Barcodes::unloaded(cells, block))
}

fn barcode_section(meta: &serde_json::Value, block: usize) -> String {
    match meta.get("barcode_block") {
        None => "barcodes".into(),
        Some(_) => format!("barcodes.{block}"),
    }
}

/// Load blocks of the barcodes of the current layout, in parallel.
fn load_barcodes(
    r: &SectionReader,
    meta: &serde_json::Value,
    barcodes: &mut Barcodes,
    blocks: Vec<usize>,
) -> Result<()> {
    let text = barcodes_are_text(meta)?;
    let read = |&block: &usize| -> Result<_> {
        let name = barcode_section(meta, block);
        let (bytes, raw_len) = r.read_compressed_at(&name)?;
        let n = barcodes.cells_in(block).len();
        let raw = decompress(&bytes, raw_len)?;
        let cells = if text {
            barcode::decode(&raw, n).map(BarcodeBlock::Text)
        } else {
            barcode::decode_packed(&raw, n).map(BarcodeBlock::Packed)
        };
        Ok((block, cells.with_context(|| format!("section {name}"))?))
    };
    let loaded: Vec<_> = blocks.par_iter().map(read).collect::<Result<_>>()?;
    for (block, cells) in loaded {
        barcodes.insert(block, cells);
    }
    Ok(())
}

/// Cell barcodes: packed 16-mers, or text with sequential numbers in place of packed values.
fn read_barcodes(
    r: &mut SectionReader,
    meta: &serde_json::Value,
) -> Result<(Vec<u32>, Option<Vec<String>>)> {
    let text = barcodes_are_text(meta)?;
    if is_native(r) {
        let mut barcodes = unloaded_barcodes(r, meta)?;
        let all = barcodes.missing();
        load_barcodes(r, meta, &mut barcodes, all)?;
        return Ok(barcodes.into_parts(text));
    }
    let raw = r.read("cells")?;
    if raw.len() % 4 != 0 {
        bail!("cells section has {} trailing byte(s)", raw.len() % 4);
    }
    let cells: Vec<u32> = raw
        .as_chunks::<4>()
        .0
        .iter()
        .map(|&bytes| u32::from_le_bytes(bytes))
        .collect();
    if !text {
        return Ok((cells, None));
    }
    let raw = r.read("cell_names")?;
    let names = std::str::from_utf8(&raw).context("archive cell_names dictionary is not UTF-8")?;
    let names: Vec<String> = if names.is_empty() {
        Vec::new()
    } else {
        names.split('\n').map(str::to_owned).collect()
    };
    if names.len() != cells.len() {
        bail!(
            "cell_names section has {} entries for {} cells",
            names.len(),
            cells.len()
        );
    }
    Ok((cells, Some(names)))
}

/// A splice junction and where it occurs.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct JunctionPosting {
    pub chrom: u32,
    pub donor: u32,
    pub acceptor: u32,
    /// Groups of reads that contain it.
    pub supporting_children: u64,
    /// Chunks that contain it, ascending.
    pub posts: Vec<u32>,
}

/// Visit the rows of junction postings: row number, support and ascending chunk indices.
/// `relative` rows store their first chunk as the signed difference from that of the row before.
fn for_each_posting(
    raw: &[u8],
    rows: usize,
    relative: bool,
    mut visit: impl FnMut(usize, u64, &[u32]) -> Result<()>,
) -> Result<()> {
    let mut c = Cursor::new(raw);
    let mut posts: Vec<u32> = Vec::new();
    let mut first = 0i64;
    for row in 0..rows {
        let support = c.varint().context("junction postings end early")?;
        posts.clear();
        for i in 0..c.varint()? {
            if i == 0 && relative {
                first = first
                    .checked_add(c.svarint()?)
                    .context("junction posting overflow")?;
                posts.push(u32::try_from(first).context("junction posting exceeds u32")?);
                continue;
            }
            let delta = u32::try_from(c.varint()?).context("junction posting exceeds u32")?;
            if i > 0 && delta == 0 {
                bail!("junction postings are not strictly chunk-sorted");
            }
            let last = posts.last().copied().unwrap_or(0);
            posts.push(
                last.checked_add(delta)
                    .context("junction posting overflow")?,
            );
        }
        visit(row, support, &posts)?;
    }
    if !c.is_empty() {
        bail!("junction postings have more rows than there are junctions");
    }
    Ok(())
}

/// Everything about an archive except its records, ready for decoding all of them.
pub struct Dicts {
    pub cells: Vec<u32>,
    pub cell_names: Option<Vec<String>>,
    pub umi_hybrid: Option<HybridUmiStore>,
    pub chrom_names: Vec<String>,
    /// Cell id per UMI class, in class order. Cell is a pure function of class, so it is stored
    /// once per class instead of once per molecule in each chunk.
    pub cell_of_class: Vec<u32>,
    pub n_classes: u32,
    pub n_mols: usize,
    codec: Codec,
    starts: Bits,
}

impl Dicts {
    pub fn chunks<'a>(&'a self, reader: &'a SectionReader) -> ChunkReader<'a> {
        ChunkReader {
            reader,
            codec: &self.codec,
            classes: Classes::Loaded {
                cells: &self.cell_of_class,
                starts: &self.starts,
            },
            alternatives: true,
        }
    }

    /// Move everything that [`Extracted`] keeps besides records and their dictionaries.
    fn take_extracted(&mut self, edges: Vec<(u32, u32)>) -> Extracted {
        Extracted {
            mols: Vec::new(),
            edges,
            umi_hybrid: self.umi_hybrid.take(),
            cells: std::mem::take(&mut self.cells),
            cell_names: self.cell_names.take(),
            shapes: Vec::new(),
            patterns: Vec::new(),
            n_classes: self.n_classes,
            chrom_names: std::mem::take(&mut self.chrom_names),
        }
    }

    pub fn is_native(&self) -> bool {
        matches!(self.codec, Codec::V3(_))
    }

    /// Number of entries decoded for each count that archive metadata declares.
    pub fn counts(&self) -> Vec<(&'static str, u64)> {
        let mut counts = vec![
            ("cells", self.cells.len()),
            ("classes", self.cell_of_class.len()),
        ];
        match &self.codec {
            Codec::V2(codec) => {
                counts.push(("shapes", codec.shapes().len()));
                counts.push(("patterns", codec.patterns().len()));
            }
            Codec::V3(native) => {
                counts.push(("chains", native.chains.len()));
                counts.push((
                    "patterns",
                    native.patterns.as_ref().map_or(0, PatternDict::len),
                ));
            }
        }
        counts
            .into_iter()
            .map(|(field, n)| (field, n as u64))
            .collect()
    }

    /// Splice chains and multimapper patterns of the current layout.
    pub(super) fn native(&self) -> Result<(&ChainDict, &PatternDict)> {
        match &self.codec {
            Codec::V3(native) => Ok((
                &native.chains,
                native.patterns.as_ref().context("multimapper patterns are not loaded")?,
            )),
            Codec::V2(_) => bail!(
                "this archive has the layout of Gravlax 0.2 or earlier, which cannot be rewritten; \
                 build it again from its alignments"
            ),
        }
    }

    /// Dictionaries of the older layout, for experiments with its encoding.
    pub fn v2(&self) -> Result<&v2::Codec> {
        match &self.codec {
            Codec::V2(codec) => Ok(codec),
            Codec::V3(_) => bail!("this experiment reads the older archive layout only"),
        }
    }
}

pub fn read_dicts(r: &mut SectionReader) -> Result<Dicts> {
    let meta: serde_json::Value = serde_json::from_slice(&r.read("meta")?)?;
    // Decoding with the wrong layout produces garbage rather than an error.
    check_layout(&meta)?;
    let chrom_names: Vec<String> = String::from_utf8_lossy(&r.read("chroms")?)
        .lines()
        .map(str::to_owned)
        .collect();
    let (cells, cell_names) = read_barcodes(r, &meta)?;
    let mut codec = Codec::open(r, cells.len() as u32)?;
    let n_classes = required_meta_u32(&meta, "classes")?;
    let umis = match meta.get("umi_encoding").and_then(serde_json::Value::as_str) {
        None => None,
        Some(enc) if crate::umicodec::ENCODING_IDS.contains(&enc) => {
            Some(r.read(crate::umicodec::SECTION)?)
        }
        Some(other) => bail!("unsupported umi_encoding {other:?}"),
    };
    let reader = &*r;
    let classes = || -> Result<_> {
        let (cell_of_class, starts) = ClassBlocks::new(n_classes, &codec).read(reader, &codec)?;
        let umis = umis.map(|raw| HybridUmiStore::decode(&raw, cells.len(), &cell_of_class));
        Ok((cell_of_class, starts, umis.transpose()?))
    };
    let dictionaries = || is_native(reader).then(|| read_native_dictionaries(reader)).transpose();
    let (dictionaries, classes) = rayon::join(dictionaries, classes);
    let (dictionaries, (cell_of_class, starts, umi_hybrid)) = (dictionaries?, classes?);
    match (&mut codec, dictionaries) {
        (Codec::V3(native), Some(((chains, index), patterns))) => {
            native.joined = (0..index.blocks()).collect();
            (native.chains, native.chain_index) = (chains, Some(index));
            native.patterns = Some(patterns);
        }
        (Codec::V2(codec), _) => codec.load(r, true)?,
        (Codec::V3(_), None) => unreachable!("native archives have native dictionaries"),
    }
    Ok(Dicts {
        cells,
        cell_names,
        umi_hybrid,
        chrom_names,
        cell_of_class,
        n_classes,
        n_mols: required_meta_usize(&meta, "mols")?,
        codec,
        starts,
    })
}

/// Lazy archive access for queries: opens with little more than meta and chromosome names; every
/// dictionary loads on first use, and cell-of-class blocks decompress individually as classes are
/// touched. This keeps query-open cost flat as archives grow; eager loading took 0.69 s on an
/// approximately 100-million-molecule benchmark archive.
pub struct LazyArchive {
    access_index: Option<crate::accessindex::Index>,
    has_access_index: bool,
    r: SectionReader,
    pub chrom_names: Vec<String>,
    pub chrom_digest: String,
    /// Present iff the archive was stamped with the reference genome's signature.
    pub genome_sig: Option<evidence_io::genome::GenomeSig>,
    meta: serde_json::Value,
    codec: Codec,
    classes: ClassBlocks,
    cells: Option<Barcodes>,
    /// Chromosome of every chunk, read when postings are first checked.
    chunk_chroms: Option<Vec<u32>>,
    /// `None` means the extraction rule was not run and callers must report unavailable, never
    /// biological zero. An empty, present capability is represented by zero metadata counts.
    terminal_tail: Option<TerminalTailMetadata>,
    terminal_tail_routes: Option<Vec<TerminalTailRoute>>,
}

impl LazyArchive {
    pub fn class_count(&self) -> u32 {
        self.classes.n_classes
    }

    /// Whether records are stored as splice chains with positions, not as interned shapes.
    pub fn is_native(&self) -> bool {
        matches!(self.codec, Codec::V3(_))
    }

    pub fn open(path: &Path) -> Result<LazyArchive> {
        Self::from_reader(SectionReader::open(path)?)
    }

    pub fn from_reader(mut r: SectionReader) -> Result<LazyArchive> {
        let meta: serde_json::Value = serde_json::from_slice(&r.read("meta")?)?;
        check_layout(&meta)?;
        let (_, terminal_tail, _) = archive_capabilities(&mut r, &meta, false)?;
        let has_access_index = r.has(crate::accessindex::SECTION);
        let chrom_bytes = r.read("chroms")?;
        let chrom_text = std::str::from_utf8(&chrom_bytes)
            .context("archive chromosome dictionary is not UTF-8")?;
        let chrom_names = chrom_text.lines().map(|s| s.to_string()).collect();
        let chrom_digest = blake3::hash(&chrom_bytes).to_hex().to_string();
        let codec = Codec::open(&mut r, required_meta_u32(&meta, "cells")?)?;
        let genome_sig = meta
            .get("genome_sig")
            .and_then(|v| serde_json::from_value(v.clone()).ok());
        Ok(LazyArchive {
            access_index: None,
            has_access_index,
            r,
            chrom_names,
            chrom_digest,
            genome_sig,
            classes: ClassBlocks::new(required_meta_u32(&meta, "classes")?, &codec),
            codec,
            meta,
            cells: None,
            chunk_chroms: None,
            terminal_tail,
            terminal_tail_routes: None,
        })
    }

    /// Whether the terminal-tail extraction rule was evaluated. `Some` with zero events is a
    /// measured zero; `None` is unavailable evidence and must fail a requested tail predicate.
    pub fn terminal_tail_capability(&self) -> Option<&TerminalTailMetadata> {
        self.terminal_tail.as_ref()
    }

    /// Sparse terminal-tail routes, decoded only when requested.
    pub fn terminal_tail_routes(&mut self) -> Result<Option<&[TerminalTailRoute]>> {
        let Some(metadata) = self.terminal_tail.as_ref() else {
            return Ok(None);
        };
        if self.terminal_tail_routes.is_none() {
            let chunks = read_chunk_index(&mut self.r)?;
            let raw = self.r.read(terminal_tail::TERMINAL_TAIL_INDEX_SECTION)?;
            let routes = terminal_tail::decode_index(&raw, chunks.len())?;
            let selected = routes.iter().try_fold(0u64, |sum, route| {
                sum.checked_add(u64::from(route.selected_molecules))
                    .context("terminal-tail selected-molecule total overflow")
            })?;
            let events = routes.iter().try_fold(0u64, |sum, route| {
                sum.checked_add(u64::from(route.events))
                    .context("terminal-tail event total overflow")
            })?;
            if routes.len() != metadata.chunks as usize
                || selected != metadata.selected_molecules
                || events != metadata.events
            {
                bail!("terminal-tail index cardinalities disagree with capability metadata");
            }
            let routed_sections: BTreeSet<String> = routes
                .iter()
                .map(|route| format!("tail.c{}", route.chunk))
                .collect();
            let actual_sections: BTreeSet<String> = self
                .r
                .names()
                .filter(|name| name.starts_with("tail.c"))
                .map(str::to_owned)
                .collect();
            if routed_sections != actual_sections {
                bail!("terminal-tail sparse index and routed sections disagree");
            }
            self.terminal_tail_routes = Some(routes);
        }
        Ok(self.terminal_tail_routes.as_deref())
    }

    /// Decode one routed tail section and attach it to its already-decoded ordinary molecule
    /// chunk. This validates chromosome, strand, route envelope, counts, and local identity before
    /// returning query-friendly records; corrupt or mismatched side evidence therefore fails
    /// closed rather than being silently detached from its molecule.
    pub fn terminal_tail_records(
        &mut self,
        route: TerminalTailRoute,
        info: &ChunkInfo,
        molecule_base: u64,
        molecules: &[MolRec],
    ) -> Result<Vec<TerminalTailRecord>> {
        let identities = molecules
            .iter()
            .map(|m| MoleculeIdentity {
                class: m.umi_class,
                anchor: m.anchor(),
                reverse: m.strand_rev,
            })
            .collect::<Vec<_>>();
        if molecules.iter().any(|m| m.chrom != info.chrom) {
            bail!("terminal-tail molecule chromosome mismatch");
        }
        self.terminal_tail_records_projected(route, info, molecule_base, &identities)
    }

    pub fn terminal_tail_records_projected(
        &mut self,
        route: TerminalTailRoute,
        info: &ChunkInfo,
        molecule_base: u64,
        molecules: &[MoleculeIdentity],
    ) -> Result<Vec<TerminalTailRecord>> {
        let known_route = self
            .terminal_tail_routes()?
            .context("terminal-tail capability is unavailable")?
            .contains(&route);
        if !known_route {
            bail!("terminal-tail route is not present in the archive index");
        }
        if route.chrom != info.chrom || molecules.len() != info.n_mols as usize {
            bail!("terminal-tail route does not match its ordinary molecule chunk");
        }
        let raw = self.r.read(&format!("tail.c{}", route.chunk))?;
        let decoded = terminal_tail::decode_chunk(&raw, info.n_mols)?;
        if decoded.len() != route.selected_molecules as usize {
            bail!("terminal-tail routed selected-molecule count mismatch");
        }
        let mut records = Vec::with_capacity(route.events as usize);
        let mut min_anchor = u32::MAX;
        let mut max_anchor = 0u32;
        for selected in decoded {
            let molecule = &molecules[selected.local_ordinal as usize];
            let cell = self.cell_of(molecule.class)?;
            for event in selected.events {
                if event.reverse != molecule.reverse {
                    bail!("terminal-tail event strand disagrees with its attached molecule");
                }
                let anchor = i64::from(molecule.anchor)
                    .checked_add(event.anchor_delta)
                    .and_then(|value| u32::try_from(value).ok())
                    .context("terminal-tail anchor is outside the u32 coordinate range")?;
                min_anchor = min_anchor.min(anchor);
                max_anchor = max_anchor.max(anchor);
                records.push(TerminalTailRecord {
                    molecule_ordinal: molecule_base
                        .checked_add(u64::from(selected.local_ordinal))
                        .context("terminal-tail global molecule ordinal overflow")?,
                    chunk: route.chunk,
                    local_molecule_ordinal: selected.local_ordinal,
                    cell,
                    umi_class: molecule.class,
                    chrom: info.chrom,
                    strand_rev: molecule.reverse,
                    anchor,
                    signal: event.signal,
                });
            }
        }
        if records.len() != route.events as usize
            || min_anchor != route.min_anchor
            || max_anchor != route.max_anchor
        {
            bail!("terminal-tail route envelope or event count disagrees with its section");
        }
        Ok(records)
    }

    pub fn reader(&mut self) -> &mut SectionReader {
        &mut self.r
    }

    pub fn access_index(&mut self) -> Result<Option<&crate::accessindex::Index>> {
        if self.has_access_index && self.access_index.is_none() {
            let chunks = read_chunk_index(&mut self.r)?;
            let raw = self.r.read(crate::accessindex::SECTION)?;
            let index = crate::accessindex::Index::decode(
                &raw,
                chunks.len(),
                self.classes.n_classes,
                self.chrom_names.len(),
            )?;
            index.validate_bases(chunks.iter().map(|c| c.class_base))?;
            self.access_index = Some(index);
        }
        Ok(self.access_index.as_ref())
    }

    /// Prepare to decode the given chunks, for which as much of the splice chain dictionary is read
    /// as they depend on. The alternatives of multimapped reads need dictionaries that are often
    /// larger than the chunks a query touches, so they come only if asked for.
    pub fn chunks(
        &mut self,
        chunks: impl IntoIterator<Item = usize>,
        alternatives: bool,
    ) -> Result<ChunkReader<'_>> {
        match &mut self.codec {
            Codec::V2(codec) => codec.load(&mut self.r, alternatives)?,
            Codec::V3(native) if alternatives => native.load_alternatives(&self.r)?,
            Codec::V3(native) => native.load_chains(&self.r, chunks)?,
        }
        Ok(self.chunk_reader(alternatives))
    }

    fn chunk_reader(&self, alternatives: bool) -> ChunkReader<'_> {
        ChunkReader {
            reader: &self.r,
            codec: &self.codec,
            classes: Classes::Lazy(&self.classes),
            alternatives,
        }
    }

    /// Decode the selected chunks in parallel and pass them to `each` in the given order. A fixed
    /// number of molecules bounds the memory, whatever the number of threads.
    pub fn scan(
        &mut self,
        chunks: &[ChunkInfo],
        mut selected: &[usize],
        mut each: impl FnMut(&mut Self, usize, ChunkRecords) -> Result<()>,
    ) -> Result<()> {
        const MAX_MOLECULES: u64 = 2_000_000;
        self.chunks(selected.iter().copied(), false)?;
        while !selected.is_empty() {
            let mut molecules = 0;
            let fitting = selected.iter().take_while(|&&index| {
                molecules += u64::from(chunks[index].n_mols);
                molecules <= MAX_MOLECULES
            });
            let (batch, rest) = selected.split_at(fitting.count().max(1));
            selected = rest;
            let reader = self.chunk_reader(false);
            let decoded: Vec<ChunkRecords> = batch
                .par_iter()
                .with_max_len(1)
                .map(|&index| reader.read(index, &chunks[index]))
                .collect::<Result<_>>()?;
            for (&index, records) in batch.iter().zip(decoded) {
                each(self, index, records)?;
            }
        }
        Ok(())
    }

    /// Class, anchor and strand of a chunk's records, without their alignments.
    pub fn identities(&mut self, index: usize, info: &ChunkInfo) -> Result<Vec<MoleculeIdentity>> {
        self.chunk_reader(false).identities(index, info)
    }

    /// Prepare to decode an older archive without its shape dictionary, for callers that hold a
    /// route from shape ids to junctions. Records come without shapes.
    pub fn chunks_by_shape_id(&mut self) -> Result<ChunkReader<'_>> {
        if !matches!(self.codec, Codec::V2(_)) {
            bail!("shape routes apply to the older archive layout only");
        }
        Ok(self.chunk_reader(false))
    }

    /// Every splice junction of the archive's anchors with the chunks that contain it, in
    /// coordinate order.
    pub fn junction_postings(&mut self) -> Result<Vec<JunctionPosting>> {
        let rows = match &mut self.codec {
            Codec::V2(_) => {
                let junctions = v2::decode_junctions(&self.r.read("index.junctions")?)?;
                let raw = self.r.read("index.jpost")?;
                let mut out = Vec::with_capacity(junctions.len());
                for_each_posting(
                    &raw,
                    junctions.len(),
                    false,
                    |row, supporting_children, posts| {
                        let (chrom, donor, acceptor) = junctions[row];
                        out.push(JunctionPosting {
                            chrom,
                            donor,
                            acceptor,
                            supporting_children,
                            posts: posts.to_vec(),
                        });
                        Ok(())
                    },
                )?;
                out
            }
            Codec::V3(native) => {
                let blocks = 0..native.chain_index(&self.r)?.blocks();
                native.junction_postings(&self.r, blocks)?
            }
        };
        self.check_postings(&rows)?;
        Ok(rows)
    }

    /// Junctions with a donor in the given range, in coordinate order. Only the part of the splice
    /// chain dictionary around the range is read.
    pub fn junction_postings_at(
        &mut self,
        chrom: u32,
        donors: Range<u32>,
    ) -> Result<Vec<JunctionPosting>> {
        let mut rows = match &mut self.codec {
            Codec::V2(_) => self.junction_postings()?,
            Codec::V3(native) => {
                let blocks = native
                    .chain_index(&self.r)?
                    .blocks_of_donors(chrom, donors.clone());
                native.junction_postings(&self.r, blocks)?
            }
        };
        rows.retain(|row| row.chrom == chrom && donors.contains(&row.donor));
        self.check_postings(&rows)?;
        Ok(rows)
    }

    /// Those of the given junctions `(chromosome, donor, acceptor)` that the archive has, in
    /// coordinate order and without duplicates.
    pub fn junction_postings_of(
        &mut self,
        junctions: impl IntoIterator<Item = (u32, u32, u32)>,
    ) -> Result<Vec<JunctionPosting>> {
        let wanted: BTreeSet<_> = junctions.into_iter().collect();
        let mut rows = match &mut self.codec {
            Codec::V2(_) => self.junction_postings()?,
            Codec::V3(native) => {
                let index = native.chain_index(&self.r)?;
                let blocks: BTreeSet<usize> = wanted
                    .iter()
                    .flat_map(|&(chrom, donor, _)| {
                        index.blocks_of_donors(chrom, donor..donor.saturating_add(1))
                    })
                    .collect();
                let mut rows = Vec::new();
                for block in blocks {
                    rows.extend(native.junction_postings(&self.r, block..block + 1)?);
                }
                rows
            }
        };
        rows.retain(|row| wanted.contains(&(row.chrom, row.donor, row.acceptor)));
        self.check_postings(&rows)?;
        Ok(rows)
    }

    /// Fail if a posting names a chunk that is missing or of another chromosome.
    fn check_postings(&mut self, rows: &[JunctionPosting]) -> Result<()> {
        if self.chunk_chroms.is_none() {
            let chunks = read_chunk_index(&mut self.r)?;
            self.chunk_chroms = Some(chunks.iter().map(|chunk| chunk.chrom).collect());
        }
        let chunk_chroms = self.chunk_chroms.as_ref().expect("just loaded");
        for row in rows {
            for &post in &row.posts {
                match chunk_chroms.get(post as usize) {
                    None => bail!("junction posting references missing chunk {post}"),
                    Some(&chrom) if chrom != row.chrom => bail!(
                        "junction posting references chromosome {chrom} chunk for chromosome {} junction",
                        row.chrom
                    ),
                    Some(_) => {}
                }
            }
        }
        Ok(())
    }

    /// Number of blocks of the splice chain dictionary; none in the older layout.
    pub(crate) fn chain_blocks(&mut self) -> Result<usize> {
        Ok(match &mut self.codec {
            Codec::V2(_) => 0,
            Codec::V3(native) => native.chain_index(&self.r)?.blocks(),
        })
    }

    /// Fail unless the index of splice chains is what the records of the archive call for.
    /// `dicts` are the archive's.
    pub(crate) fn check_chain_index(&self, dicts: &Dicts, chunks: &[ChunkInfo]) -> Result<()> {
        let Codec::V3(native) = &dicts.codec else {
            return Ok(());
        };
        let reader = dicts.chunks(&self.r);
        let stretches = chunks
            .par_iter()
            .enumerate()
            .with_max_len(1)
            .map(|(index, info)| reader.stretch(index, info))
            .collect::<Result<Vec<_>>>()?;
        let expected = ChainIndex::new(&native.chains, stretches);
        if native.chain_index.as_ref() != Some(&expected) {
            bail!("{CHAIN_INDEX} disagrees with the splice chains that records use");
        }
        Ok(())
    }

    /// Number of cells, without loading the barcode dictionary if the archive allows it.
    pub fn n_cells(&mut self) -> Result<usize> {
        if is_native(&self.r) {
            return Ok(required_meta_u32(&self.meta, "cells")? as usize);
        }
        Ok(self.cells()?.len())
    }

    /// Barcodes by cell id (loads the barcode dictionary on first call).
    pub fn cells(&mut self) -> Result<&Barcodes> {
        self.load_cells(|barcodes| Ok(barcodes.missing()))
    }

    /// Barcodes by cell id, of which only those of the given cells can be used. This loads just the
    /// parts of the barcode dictionary that hold them.
    pub fn cells_of(&mut self, cells: impl IntoIterator<Item = u32>) -> Result<&Barcodes> {
        self.load_cells(|barcodes| barcodes.missing_of(cells))
    }

    fn load_cells(
        &mut self,
        blocks: impl FnOnce(&Barcodes) -> Result<Vec<usize>>,
    ) -> Result<&Barcodes> {
        if self.cells.is_none() {
            self.cells = Some(if is_native(&self.r) {
                unloaded_barcodes(&self.r, &self.meta)?
            } else {
                let (cells, names) = read_barcodes(&mut self.r, &self.meta)?;
                Barcodes::new(cells, names)
            });
        }
        let barcodes = self.cells.as_mut().expect("just set");
        let blocks = blocks(barcodes)?;
        load_barcodes(&self.r, &self.meta, barcodes, blocks)?;
        Ok(barcodes)
    }

    /// Names of the sections that hold the barcodes of an archive of the current layout.
    pub(crate) fn barcode_sections(&self) -> Result<Vec<String>> {
        let blocks = unloaded_barcodes(&self.r, &self.meta)?.missing();
        let section = |block| barcode_section(&self.meta, block);
        Ok(blocks.into_iter().map(section).collect())
    }

    /// Decode (in parallel) every cell-of-class block the given classes touch, into the cache.
    /// `cell_of` then serves the callers' per-class lookups without serial block decodes — the
    /// serial path was 60%+ of a junction query's wall.
    pub fn prefetch_coc(&mut self, classes: impl Iterator<Item = u32>) -> Result<()> {
        let mut need: Vec<u32> = classes.map(|c| c / self.classes.size).collect();
        need.sort_unstable();
        need.dedup();
        self.classes.load(&self.r, &self.codec, &need)
    }

    /// Release decoded cell-of-class blocks between bounded full-scan batches. Targeted queries
    /// benefit from retaining this cache, while a cohort reducer can safely re-prefetch a block
    /// if a later chromosome touches it again.
    pub fn clear_coc_cache(&mut self) {
        self.classes = ClassBlocks::empty(self.classes.n_classes, self.classes.size);
    }

    /// Cell id for a class whose COC block has already been prefetched. This read-only variant
    /// lets full-scan reducers classify independent decoded chunks in parallel.
    pub fn cell_of_cached(&self, class: u32) -> Result<u32> {
        if class >= self.classes.n_classes {
            bail!("class {class} beyond {} classes", self.classes.n_classes);
        }
        let block = class / self.classes.size;
        self.classes.blocks[block as usize]
            .get()
            .and_then(|b| b.cells.get())
            .map(|cells| cells[(class % self.classes.size) as usize])
            .with_context(|| {
                format!("cell-of-class block {block} was not prefetched for class {class}")
            })
    }

    /// Cell id for one class, decoding only that class's coc block.
    pub fn cell_of(&mut self, class: u32) -> Result<u32> {
        if class >= self.classes.n_classes {
            bail!("class {class} beyond {} classes", self.classes.n_classes);
        }
        let size = self.classes.size;
        let cells = self
            .classes
            .cells(&self.r, &self.codec, (class / size) as usize)?;
        Ok(cells[(class % size) as usize])
    }
}

/// Global class-pair edges; archives with per-cell UMI evidence may omit the section.
pub(crate) fn read_edges(r: &mut SectionReader) -> Result<Vec<(u32, u32)>> {
    if !r.has("edges") && r.has(crate::umicodec::SECTION) {
        return Ok(Vec::new());
    }
    let raw = r.read("edges")?;
    let mut c = Cursor::new(&raw);
    let mut edges = Vec::new();
    let mut la = 0i64;
    while !c.is_empty() {
        let a = (la + c.svarint()?) as u32;
        la = a as i64;
        let b = a + c.varint()? as u32;
        edges.push((a, b));
    }
    Ok(edges)
}

/// Dictionaries and directory for bounded Gene replay. `x.mols` and the shape and pattern
/// dictionaries of `x` stay empty: decoded records come with their own dictionaries and are
/// classified and released batch by batch.
pub(super) struct StreamingReplayArchive {
    pub(super) reader: SectionReader,
    pub(super) chunks: Vec<ChunkInfo>,
    pub(super) x: Extracted,
    dicts: Dicts,
    pub(super) n_mols: usize,
}

impl StreamingReplayArchive {
    pub(super) fn open(path: &Path) -> Result<Self> {
        Self::from_reader(SectionReader::open(path)?)
    }

    pub(super) fn from_reader(mut reader: SectionReader) -> Result<Self> {
        let mut dicts = read_dicts(&mut reader)?;
        let chunks = read_chunk_index(&mut reader)?;
        let edges = read_edges(&mut reader)?;
        let n_mols = dicts.n_mols;
        let indexed_mols: usize = chunks.iter().map(|c| c.n_mols as usize).sum();
        if indexed_mols != n_mols {
            bail!("molecule count mismatch: {indexed_mols} indexed vs {n_mols} in meta");
        }
        let x = dicts.take_extracted(edges);
        Ok(Self {
            reader,
            chunks,
            x,
            dicts,
            n_mols,
        })
    }

    pub(super) fn cell_of_class(&self) -> &[u32] {
        &self.dicts.cell_of_class
    }

    /// Keep the cell of every class when dropping the archive.
    pub(super) fn into_cell_of_class(self) -> Vec<u32> {
        self.dicts.cell_of_class
    }

    /// Decode all chunks in parallel and call `each` with every one before it is released again.
    /// Returns the results in the order of the chunks.
    fn map_chunks<T: Send>(&self, each: impl Fn(&ChunkRecords) -> T + Sync) -> Result<Vec<T>> {
        let reader = self.dicts.chunks(&self.reader);
        let results: Vec<(usize, T)> = self
            .chunks
            .par_iter()
            .with_max_len(1)
            .enumerate()
            .map(|(i, info)| {
                let chunk = reader.read(i, info)?;
                Ok((chunk.mols.len(), each(&chunk)))
            })
            .collect::<Result<_>>()?;
        let decoded: usize = results.iter().map(|(n, _)| n).sum();
        if decoded != self.n_mols {
            bail!("molecule count mismatch: {decoded} decoded vs {} in meta", self.n_mols);
        }
        Ok(results.into_iter().map(|(_, result)| result).collect())
    }

    /// Decode consecutive chunks in parallel, `first` being the index of the first one.
    pub(super) fn read(&self, first: usize, batch: &[ChunkInfo]) -> Result<Vec<ChunkRecords>> {
        let reader = self.dicts.chunks(&self.reader);
        batch
            .par_iter()
            .with_max_len(1)
            .enumerate()
            .map(|(j, info)| reader.read(first + j, info))
            .collect()
    }

    pub(super) fn replay(
        &self,
        anno: &anno::Annotation,
        solo_strand: anno::assign::SoloStrand,
        gene_full: bool,
        umi_filter: UmiFilter,
    ) -> Result<ReplayCounts> {
        let mut replay = ReplayRowsAccumulator::with_model(&self.x, anno, solo_strand, gene_full)
            .with_umi_filter(umi_filter);
        let parts = self.map_chunks(|chunk| replay.assign(&chunk.mols, chunk.dictionary()))?;
        parts.into_iter().flatten().for_each(|part| replay.append(part));
        replay.finish_with_stats()
    }

    /// Spliced, unspliced and ambiguous counts, and the number of UMIs in them.
    pub(super) fn velocity(
        &self,
        anno: &anno::Annotation,
        solo_strand: anno::assign::SoloStrand,
        umi_filter: UmiFilter,
    ) -> Result<(VelocityCounts, u64)> {
        let mut velocity = VelocityAccumulator::new(&self.x, anno, solo_strand, umi_filter);
        let parts = self.map_chunks(|chunk| velocity.assign(&chunk.mols, chunk.dictionary()))?;
        parts.into_iter().flatten().for_each(|part| velocity.append(part));
        velocity.finish()
    }

    /// Decode the archive in the same bounded batches as streaming Gene replay, but reduce each
    /// batch immediately to packed (class,gene,evidence-kind) support words.  The final EM owns
    /// only CSR labels and shard-local numeric state; `x.mols` remains empty throughout.
    pub(super) fn packed_em_accumulator(
        &self,
        anno: &anno::Annotation,
        gene_full: bool,
        solo_strand: anno::assign::SoloStrand,
        support_memory_budget: usize,
    ) -> Result<crate::rows::PackedEmAccumulator> {
        let mut em = crate::rows::PackedEmAccumulator::new(
            &self.x,
            anno,
            self.n_mols,
            gene_full,
            solo_strand,
            support_memory_budget,
        )?;
        let threads = rayon::current_num_threads().max(1);
        // Record count is only a decode-window hint, not the support-spill decision. Eight
        // access units keep large-input decoder scratch small; classification still subdivides
        // them into 65k tasks and uses the Rayon pool. Actual support volume controls spilling.
        // Small estimated inputs retain the two-per-thread decode window.
        let batch_size = if em.small_decode_window() {
            threads.min(8)
        } else {
            threads * 2
        };
        let mut decoded_mols = 0usize;
        for (batch_no, batch) in self.chunks.chunks(batch_size).enumerate() {
            let decoded = self.read(batch_no * batch_size, batch)?;
            decoded_mols += decoded.iter().map(|c| c.mols.len()).sum::<usize>();
            em.add_archive_chunks(&decoded, anno)?;
        }
        if decoded_mols != self.n_mols {
            bail!(
                "molecule count mismatch: {decoded_mols} decoded vs {} in meta",
                self.n_mols
            );
        }
        Ok(em)
    }
}

/// Open an archive, or the molecules with uncorrected barcodes in the same file.
pub(crate) fn open_part(path: &Path, uncorrected: bool) -> Result<SectionReader> {
    let reader = SectionReader::open(path)?;
    if !uncorrected {
        return Ok(reader);
    }
    reader.uncorrected()?.with_context(|| {
        format!(
            "{} holds no molecules with uncorrected barcodes; `aie ingest-archive \
             --keep-uncorrected` keeps them",
            path.display()
        )
    })
}

pub fn read_archive(path: &Path) -> Result<Extracted> {
    let mut r = SectionReader::open(path)?;
    read_archive_from_reader(&mut r)
}

/// Decode the complete archive and bind provenance to that exact open reader. Rooted v2 identity
/// is directory-only; the additional legacy full-file scan occurs only on this opt-in path.
pub(crate) fn read_archive_with_identity(
    mut reader: SectionReader,
) -> Result<(Extracted, ArchiveContentIdentity)> {
    let extracted = read_archive_from_reader(&mut reader)?;
    let identity = archive_identity(&reader)?;
    Ok((extracted, identity))
}

pub(super) fn read_archive_from_reader(r: &mut SectionReader) -> Result<Extracted> {
    let mut dicts = read_dicts(r)?;
    let chunks = read_chunk_index(r)?;
    let edges = read_edges(r)?;
    let reader = dicts.chunks(r);
    let decoded: Vec<ChunkRecords> = chunks
        .par_iter()
        .with_max_len(1)
        .enumerate()
        .map(|(i, info)| reader.read(i, info))
        .collect::<Result<_>>()?;
    let ChunkRecords {
        mols,
        shapes,
        patterns,
    } = merge(decoded);
    if mols.len() != dicts.n_mols {
        bail!(
            "molecule count mismatch: {} decoded vs {} in meta",
            mols.len(),
            dicts.n_mols
        );
    }
    let x = dicts.take_extracted(edges);
    drop(dicts);
    Ok(Extracted {
        mols,
        shapes: std::sync::Arc::unwrap_or_clone(shapes),
        patterns: std::sync::Arc::unwrap_or_clone(patterns),
        ..x
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use evidence_io::archive::put_varint;

    #[test]
    fn postings_are_parsed_and_checked() {
        let encode = |values: &[u64]| {
            let mut raw = Vec::new();
            values.iter().for_each(|&value| put_varint(&mut raw, value));
            raw
        };
        type Rows = Vec<(usize, u64, Vec<u32>)>;
        let parse_as = |raw: &[u8], rows: usize, relative| -> Result<Rows> {
            let mut out = Vec::new();
            for_each_posting(raw, rows, relative, |row, support, posts| {
                out.push((row, support, posts.to_vec()));
                Ok(())
            })?;
            Ok(out)
        };
        let parse = |raw: &[u8], rows| parse_as(raw, rows, false);
        // Support, number of chunks, then chunk distances.
        let raw = encode(&[4, 2, 1, 2, 8, 1, 2, 3, 0]);
        let expected = vec![(0, 4, vec![1, 3]), (1, 8, vec![2]), (2, 3, vec![])];
        assert_eq!(parse(&raw, 3).unwrap(), expected);
        assert!(parse(&raw, 2).is_err());
        assert!(parse(&raw, 4).is_err());
        assert!(parse(&encode(&[4, 2, 1, 0]), 1).is_err());

        // Zigzag differences between the first chunks: +3, -1, -3.
        let raw = encode(&[4, 2, 6, 2, 8, 1, 1]);
        let expected = vec![(0, 4, vec![3, 5]), (1, 8, vec![2])];
        assert_eq!(parse_as(&raw, 2, true).unwrap(), expected);
        assert!(parse_as(&encode(&[4, 1, 6, 8, 1, 7]), 2, true).is_err());
    }
}
