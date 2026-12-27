//! Reduced molecule records in archive order.
//!
//! Records stay byte-coded (roughly fifteen bytes each) and are decoded one at a time, so the
//! archive writer can pass over a run of a hundred million molecules several times without ever
//! holding them as structures.

use super::reads::ItemReader;
use super::reduce::{Reduced, FLAG_BITS, FRESH, MIXED, MULTI, REVERSE, TAILS};
use super::schedule::{in_order, Shelf};
use super::{Tiles, REGIONS};
use anyhow::{bail, Context, Result};
use evidence_io::archive::put_varint;
use evidence_io::cell_class::Bits;
use evidence_io::chain::{ChainDict, Geometry, UNSPLICED};
use evidence_io::chunk::{ChainEvidence, ChunkHead, Molecule, Signature};
use evidence_io::pattern::{Alternative, Form, PatternDict};
use evidence_io::terminal_tail::TerminalTailSignal;
use rayon::prelude::*;
use rustc_hash::{FxHashMap, FxHashSet};
use std::ops::Range;
use std::sync::atomic::{AtomicBool, AtomicU32, Ordering};

/// A run of consecutive records inside one genomic tile.
pub(crate) struct Chunk {
    pub(crate) head: ChunkHead,
    /// Classes the chunk introduces, which follow those of `head.class_base`.
    fresh: u32,
    /// Multimapper patterns that occurred before this chunk.
    pub(crate) pattern_base: u32,
    bytes: Vec<u8>,
}

impl Chunk {
    /// The UMI classes this chunk introduces.
    pub(crate) fn classes(&self) -> Range<usize> {
        let base = self.head.class_base as usize;
        base..base + self.fresh as usize
    }
}

/// The UMI classes of one partition's cells, for building per-cell UMI structures.
#[derive(Default)]
pub(crate) struct CellClasses {
    /// Archive cell id, archive class id and number within the partition of each class, ascending.
    order: Vec<(u32, u32, u32)>,
    /// UMI of each class, in the same order.
    pub(crate) umis: Vec<u32>,
    /// Sorted chromosomes of the classes, by number within the partition, and where each set ends.
    chroms: Vec<u32>,
    chrom_ends: Vec<u32>,
}

impl CellClasses {
    /// Every cell with the positions of its classes.
    pub(crate) fn cells(&self) -> impl Iterator<Item = (u32, std::ops::Range<usize>)> + '_ {
        let mut start = 0;
        self.order.chunk_by(|a, b| a.0 == b.0).map(move |classes| {
            let mine = start..start + classes.len();
            start = mine.end;
            (classes[0].0, mine)
        })
    }

    /// Archive id of the class at a position.
    pub(crate) fn class(&self, at: usize) -> u32 {
        self.order[at].1
    }

    /// Chromosomes on which the class at a position has reads, if the store keeps them.
    pub(crate) fn chroms(&self, at: usize) -> &[u32] {
        let index = self.order[at].2 as usize;
        let start = index.checked_sub(1).map_or(0, |i| self.chrom_ends[i]);
        &self.chroms[start as usize..self.chrom_ends[index] as usize]
    }
}

pub(crate) struct MoleculeStore {
    pub(crate) chrom_names: Vec<String>,
    pub(crate) chunks: Vec<Chunk>,
    pub(crate) chains: ChainDict,
    pub(crate) patterns: PatternDict,
    /// Packed 16-bp barcodes in archive cell order, unless the barcodes are text.
    pub(crate) packed_cells: Vec<u32>,
    pub(crate) cell_names: Option<Vec<String>>,
    pub(crate) umi_len: u8,
    pub(crate) n_records: u64,
    pub(crate) n_classes: u32,
    /// Most common aligned length.
    pub(crate) typical_len: u32,
    /// Cell of each UMI class, and whether the class is the first new one at its position.
    pub(crate) class_cells: Vec<u32>,
    pub(crate) class_starts: Bits,
    partitions: Vec<Partition>,
    /// Archive class id of each partition's classes, partition after partition.
    class_ids: Vec<AtomicU32>,
    /// Dictionary ids that records are stored with, translated to those of the dictionaries.
    chain_ids: Vec<u32>,
    pattern_ids: Vec<u32>,
}

/// What outlives a partition's records: its cells and UMI classes.
pub(super) struct Partition {
    /// Archive cell id of each local cell.
    cells: Vec<u32>,
    class_base: usize,
    class_cell: Vec<u32>,
    class_umi: Vec<u32>,
    class_chroms: Vec<u8>,
}

#[derive(Clone)]
pub(crate) struct Dictionaries {
    pub(crate) chrom_names: Vec<String>,
    pub(crate) chains: ChainDict,
    pub(crate) patterns: PatternDict,
    pub(crate) packed_cells: Vec<u32>,
    pub(crate) cell_names: Option<Vec<String>>,
    pub(crate) umi_len: u8,
}

impl MoleculeStore {
    /// Put every partition's records into archive order: by tile, anchor, cell, class appearance
    /// and strand. `cell_ids` holds the archive cell ids of each partition's local cells.
    pub(super) fn arrange(
        mut parts: Vec<Reduced>,
        cell_ids: Vec<Vec<u32>>,
        dictionaries: Dictionaries,
        tiles: &Tiles,
        max_chunk_records: usize,
    ) -> Result<Self> {
        let mut records = vec![0u64; tiles.len()];
        let mut fresh = vec![0u32; tiles.len()];
        let mut class_total = 0usize;
        let mut class_bases = Vec::with_capacity(parts.len());
        for part in &parts {
            for (&(tile, _), &(n, f)) in part.tiles.iter().zip(&part.counts) {
                records[tile as usize] += n as u64;
                fresh[tile as usize] += f;
            }
            class_bases.push(class_total);
            class_total += part.class_umi.len();
        }
        let n_classes = u32::try_from(class_total).context("UMI class count exceeds u32")?;
        let mut first_class = 0u32;
        let used: Vec<(usize, u32)> = (0..tiles.len())
            .filter(|&t| records[t] > 0)
            .map(|t| {
                let base = first_class;
                first_class += fresh[t];
                (t, base)
            })
            .collect();
        debug_assert_eq!(first_class, n_classes);

        // Records leave memory region by region, while their arranged copies take their place.
        // Within a region the largest tile comes first; one can hold a tenth of a library.
        let region = |i: &usize| tiles.region(used[*i].0 as u32);
        let size = |i: &usize| std::cmp::Reverse(records[used[*i].0]);
        let mut schedule: Vec<usize> = (0..used.len()).collect();
        schedule.sort_unstable_by_key(|i| (region(i), size(i)));
        let mut by_region: Vec<&[usize]> =
            schedule.chunk_by(|a, b| region(a) == region(b)).collect();
        by_region.sort_by_key(|tiles| size(&tiles[0]));
        let mut uses = [0; REGIONS];
        by_region
            .iter()
            .for_each(|tiles| uses[region(&tiles[0])] = tiles.len());
        let mut bytes: Vec<Vec<Box<[u8]>>> = (0..REGIONS)
            .map(|_| Vec::with_capacity(parts.len()))
            .collect();
        for part in &mut parts {
            for (region, part) in bytes.iter_mut().zip(std::mem::take(&mut part.regions)) {
                region.push(part);
            }
        }
        let bytes = Shelf::new(bytes.into_iter().zip(uses));
        let schedule = by_region.concat();

        let class_ids: Vec<AtomicU32> =
            (0..class_total).map(|_| AtomicU32::new(u32::MAX)).collect();
        let arranger = Arranger {
            parts: &parts,
            cell_ids: &cell_ids,
            tiles,
            max_chunk_records,
            class_bases: &class_bases,
            class_ids: &class_ids,
        };
        let mut arranged: Vec<(usize, Vec<Chunk>)> = in_order(schedule.len(), |job| {
            let i = schedule[job];
            let (tile, class_base) = used[i];
            let chunks = bytes.with(tiles.region(tile as u32), |bytes| {
                arranger.tile(tile as u32, records[tile] as usize, class_base, bytes)
            })?;
            Ok((i, chunks))
        })?;
        arranged.sort_unstable_by_key(|a| a.0);
        let partitions = parts
            .into_iter()
            .zip(cell_ids)
            .zip(class_bases)
            .map(|((part, cells), class_base)| Partition {
                cells,
                class_base,
                class_cell: part.class_cell,
                class_umi: part.class_umi,
                class_chroms: part.class_chroms,
            })
            .collect();
        let chunks = arranged.into_iter().flat_map(|a| a.1).collect();
        Self::settled(dictionaries, chunks, partitions, class_ids, n_classes)
    }

    fn settled(
        dictionaries: Dictionaries,
        chunks: Vec<Chunk>,
        partitions: Vec<Partition>,
        class_ids: Vec<AtomicU32>,
        n_classes: u32,
    ) -> Result<Self> {
        let Dictionaries {
            chrom_names,
            chains,
            patterns,
            packed_cells,
            cell_names,
            umi_len,
        } = dictionaries;
        let mut store = Self {
            chrom_names,
            n_records: chunks.iter().map(|c| c.head.records as u64).sum(),
            chunks,
            chain_ids: (0..=chains.len() as u32).collect(),
            pattern_ids: (0..patterns.len() as u32).collect(),
            chains,
            patterns,
            packed_cells,
            cell_names,
            umi_len,
            n_classes,
            typical_len: 0,
            class_cells: Vec::new(),
            class_starts: Bits::default(),
            partitions,
            class_ids,
        };
        store.settle()?;
        Ok(store)
    }

    /// Rebuild the dictionaries around what the records use: drop unused entries, move splice
    /// chains that only alternative placements have behind the others, and number patterns by
    /// first occurrence. The same pass lists the cell of every UMI class.
    fn settle(&mut self) -> Result<()> {
        #[derive(Default)]
        struct Survey {
            patterns: Vec<u32>,
            lengths: FxHashMap<u32, u64>,
            cells: Vec<u32>,
            starts: Bits,
        }
        let used: Vec<AtomicBool> = (0..=self.chains.len())
            .map(|_| AtomicBool::new(false))
            .collect();
        let surveys: Vec<Survey> = self
            .chunks
            .par_iter()
            .with_max_len(1)
            .map(|chunk| {
                let mut survey = Survey::default();
                let mut seen = FxHashSet::default();
                let mut run = None;
                self.visit(chunk, |m| {
                    if m.fresh {
                        // A run lists the classes new at one position by cell.
                        let next = (m.anchor, m.cell);
                        let goes_on =
                            run.is_some_and(|r: (u32, u32)| r.0 == next.0 && r.1 <= next.1);
                        survey.starts.push(!goes_on);
                        survey.cells.push(m.cell);
                        run = Some(next);
                    }
                    for c in &m.chains {
                        used[c.chain as usize].store(true, Ordering::Relaxed);
                        *survey.lengths.entry(c.len).or_default() += 1;
                    }
                    for s in &m.signatures {
                        used[s.at.chain as usize].store(true, Ordering::Relaxed);
                        *survey.lengths.entry(s.at.len).or_default() += 1;
                        if seen.insert(s.pattern) {
                            survey.patterns.push(s.pattern);
                        }
                    }
                    Ok(())
                })?;
                Ok(survey)
            })
            .collect::<Result<_>>()?;

        let mut pattern_ids = vec![u32::MAX; self.patterns.len()];
        let mut pattern_order = Vec::new();
        let mut lengths: FxHashMap<u32, u64> = FxHashMap::default();
        self.class_cells = Vec::with_capacity(self.n_classes as usize);
        for (chunk, survey) in self.chunks.iter_mut().zip(surveys) {
            chunk.pattern_base = pattern_order.len() as u32;
            for pattern in survey.patterns {
                if pattern_ids[pattern as usize] == u32::MAX {
                    pattern_ids[pattern as usize] = pattern_order.len() as u32;
                    pattern_order.push(pattern);
                }
            }
            for (len, n) in survey.lengths {
                *lengths.entry(len).or_default() += n;
            }
            self.class_cells.extend_from_slice(&survey.cells);
            self.class_starts
                .extend(&survey.starts, 0..survey.starts.len());
        }
        self.typical_len = lengths
            .into_iter()
            .max_by_key(|&(len, n)| (n, std::cmp::Reverse(len)))
            .map_or(0, |(len, _)| len);

        let primary: Vec<bool> = used.into_iter().map(AtomicBool::into_inner).collect();
        let mut alternate = vec![false; primary.len()];
        for &pattern in &pattern_order {
            for alternative in self.patterns.get(pattern)? {
                if let Form::Chain { chain, .. } = alternative.form {
                    alternate[chain as usize] = !primary[chain as usize];
                }
            }
        }
        let mut chain_ids = vec![u32::MAX; primary.len()];
        chain_ids[UNSPLICED as usize] = UNSPLICED;
        let mut chains = ChainDict::default();
        for part in [&primary, &alternate] {
            for (chain, _) in part.iter().enumerate().skip(1).filter(|p| *p.1) {
                let chrom = self
                    .chains
                    .chrom(chain as u32)
                    .context("splice chain is not listed")?;
                chains.push(chrom, self.chains.introns(chain as u32))?;
                chain_ids[chain] = chains.len() as u32;
            }
            if chains.is_open() {
                chains.end_primary();
            }
        }
        let mut patterns = PatternDict::default();
        for &pattern in &pattern_order {
            patterns.push(self.patterns.get(pattern)?.iter().map(|a| match a.form {
                Form::Same => *a,
                Form::Chain { chain, len_delta } => {
                    let form = Form::Chain {
                        chain: chain_ids[chain as usize],
                        len_delta,
                    };
                    Alternative { form, ..*a }
                }
            }))?;
        }
        (self.chains, self.patterns) = (chains, patterns);
        (self.chain_ids, self.pattern_ids) = (chain_ids, pattern_ids);
        Ok(())
    }

    /// Number of UMI classes of each cell.
    pub(crate) fn classes_per_cell(&self) -> Vec<u32> {
        let mut sizes = vec![0; self.n_cells()];
        self.class_cells
            .iter()
            .for_each(|&cell| sizes[cell as usize] += 1);
        sizes
    }

    pub(crate) fn n_cells(&self) -> usize {
        self.cell_names
            .as_ref()
            .map_or(self.packed_cells.len(), Vec::len)
    }

    /// Visit a chunk's records in archive order. The record is reused between calls.
    pub(crate) fn visit(
        &self,
        chunk: &Chunk,
        mut visit: impl FnMut(&mut Molecule) -> Result<()>,
    ) -> Result<()> {
        let mut items = ItemReader::new(&chunk.bytes);
        let mut m = Molecule {
            anchor: chunk.head.start,
            ..Default::default()
        };
        let mut next_class = chunk.head.class_base;
        for _ in 0..chunk.head.records {
            m.anchor += items.get();
            m.cell = items.get();
            let head = items.get();
            m.reverse = head & REVERSE != 0;
            m.fresh = head & FRESH != 0;
            m.class = if m.fresh {
                next_class += 1;
                next_class - 1
            } else {
                self.class_ids[items.get() as usize].load(Ordering::Relaxed)
            };
            m.chains.clear();
            m.signatures.clear();
            m.tails.clear();
            let children = head >> FLAG_BITS;
            let (chains, signatures) = match head & (MULTI | MIXED) {
                MULTI => (0, children),
                MIXED => (children, items.get()),
                _ => (children, 0),
            };
            let mut pos = m.anchor;
            for _ in 0..chains {
                let weight = items.wide();
                pos += items.get();
                let (chain, len) = (self.chain_ids[items.get() as usize], items.get());
                let second = (weight & 1 != 0).then(|| (pos + items.get(), items.get()));
                let weight = (weight >> 1) as u32;
                m.chains.push(ChainEvidence {
                    weight,
                    chain,
                    pos,
                    len,
                    second,
                });
            }
            let mut pos = m.anchor;
            for _ in 0..signatures {
                pos += items.get();
                let chain = self.chain_ids[items.get() as usize];
                let at = Geometry {
                    pos,
                    chain,
                    len: items.get(),
                };
                let pattern = self.pattern_ids[items.get() as usize];
                m.signatures.push(Signature {
                    at,
                    pattern,
                    weight: items.get(),
                });
            }
            if head & TAILS != 0 {
                for _ in 0..items.get() {
                    let cleavage = items.get();
                    let &[clip_len, tail_bases, terminal_run] = items.take(3) else {
                        unreachable!()
                    };
                    let signal = TerminalTailSignal {
                        clip_len,
                        tail_bases,
                        terminal_run,
                    };
                    m.tails.push((cleavage, signal));
                }
            }
            visit(&mut m)?;
        }
        Ok(())
    }

    /// Store records that are in archive order and carry final class and cell ids.
    pub(super) fn from_records(
        records: Vec<Record>,
        dictionaries: Dictionaries,
        tile_bp: u32,
        max_chunk_records: usize,
    ) -> Result<Self> {
        if tile_bp == 0 {
            bail!("archive chunk size must be positive");
        }
        let tile = |r: &Record| (r.chrom, r.molecule.anchor / tile_bp);
        if !records.is_sorted_by_key(|r| (r.chrom, r.molecule.anchor)) {
            bail!("records are not in genomic order");
        }
        let mut chunks = Vec::new();
        let mut n_classes = 0u32;
        for records in records.chunk_by(|a, b| tile(a) == tile(b)) {
            let mut rest = records;
            while !rest.is_empty() {
                let mut cut = rest.len();
                if max_chunk_records > 0 && rest.len() > max_chunk_records {
                    let last = rest[max_chunk_records - 1].molecule.anchor;
                    cut = max_chunk_records
                        + rest[max_chunk_records..].partition_point(|r| r.molecule.anchor == last);
                }
                let (run, tail) = rest.split_at(cut);
                let first = &run[0];
                let start = if run.len() == records.len() {
                    first.molecule.anchor / tile_bp * tile_bp
                } else {
                    first.molecule.anchor
                };
                let mut chunk = Chunk {
                    head: ChunkHead {
                        chrom: first.chrom,
                        start,
                        max_anchor: run[run.len() - 1].molecule.anchor,
                        records: u32::try_from(run.len())?,
                        class_base: n_classes,
                    },
                    fresh: run.iter().filter(|r| r.molecule.fresh).count() as u32,
                    pattern_base: 0,
                    bytes: Vec::new(),
                };
                let mut at = start;
                for record in run {
                    put_molecule(&mut chunk.bytes, at, &record.molecule)?;
                    at = record.molecule.anchor;
                }
                n_classes += chunk.fresh;
                chunks.push(chunk);
                rest = tail;
            }
        }
        let class_ids = (0..n_classes).map(AtomicU32::new).collect();
        Self::settled(dictionaries, chunks, Vec::new(), class_ids, n_classes)
    }

    /// Store the records of an archive's chunks, which `decode` hands over one by one.
    pub(crate) fn from_chunks(
        dictionaries: Dictionaries,
        heads: &[ChunkHead],
        n_classes: u32,
        decode: impl Fn(usize, &mut dyn FnMut(&Molecule) -> Result<()>) -> Result<()> + Sync,
    ) -> Result<Self> {
        let chunks = heads.par_iter().with_max_len(1).enumerate().map(|(index, &head)| {
            let (mut bytes, mut at, mut fresh) = (Vec::new(), head.start, 0);
            decode(index, &mut |m| {
                put_molecule(&mut bytes, at, m)?;
                at = m.anchor;
                fresh += m.fresh as u32;
                Ok(())
            })?;
            bytes.shrink_to_fit();
            Ok(Chunk {
                head,
                fresh,
                pattern_base: 0,
                bytes,
            })
        });
        let chunks = chunks.collect::<Result<_>>()?;
        let class_ids = (0..n_classes).map(AtomicU32::new).collect();
        Self::settled(dictionaries, chunks, Vec::new(), class_ids, n_classes)
    }

    /// Whether another store has the same records, cells and dictionaries.
    pub(crate) fn holds_the_same_as(&self, other: &Self) -> Result<bool> {
        if self.chrom_names != other.chrom_names
            || self.packed_cells != other.packed_cells
            || self.cell_names != other.cell_names
            || self.chains != other.chains
            || self.patterns != other.patterns
            || self.class_cells != other.class_cells
            || self.class_starts != other.class_starts
            || self.chunks.len() != other.chunks.len()
        {
            return Ok(false);
        }
        // Stored ids may differ from those of the dictionaries, so compare visited records.
        let records = |store: &Self, chunk: &Chunk| -> Result<Vec<u8>> {
            let (mut bytes, mut at) = (Vec::with_capacity(chunk.bytes.len()), chunk.head.start);
            store.visit(chunk, |m| {
                put_molecule(&mut bytes, at, m)?;
                at = m.anchor;
                Ok(())
            })?;
            Ok(bytes)
        };
        let same = self.chunks.par_iter().zip(&other.chunks).map(|(a, b)| {
            Ok(a.head == b.head
                && a.pattern_base == b.pattern_base
                && records(self, a)? == records(other, b)?)
        });
        same.try_reduce(|| true, |a, b| Ok(a && b))
    }

    /// Forget the UMI values once [`MoleculeStore::umi_evidence`] has been derived from them.
    pub(crate) fn drop_umis(&mut self) {
        self.partitions = Vec::new();
    }

    /// Number of cell partitions, each independent of the others.
    pub(crate) fn n_partitions(&self) -> usize {
        self.partitions.len()
    }

    /// List the UMI classes of one partition's cells in archive order.
    pub(crate) fn cell_classes(&self, partition: usize, out: &mut CellClasses) -> Result<()> {
        let part = &self.partitions[partition];
        let n = part.class_umi.len();
        let ids = &self.class_ids[part.class_base..part.class_base + n];
        out.order.clear();
        out.order.extend((0..n).map(|i| {
            let cell = part.cells[part.class_cell[i] as usize];
            (cell, ids[i].load(Ordering::Relaxed), i as u32)
        }));
        out.order.sort_unstable();
        out.umis.clear();
        out.umis
            .extend(out.order.iter().map(|o| part.class_umi[o.2 as usize]));
        out.chroms.clear();
        out.chrom_ends.clear();
        let mut items = ItemReader::new(&part.class_chroms);
        while !items.is_empty() {
            let mut chrom = 0;
            for _ in 0..items.get() {
                chrom += items.get();
                out.chroms.push(chrom);
            }
            let end = u32::try_from(out.chroms.len()).context("a cell partition is too large")?;
            out.chrom_ends.push(end);
        }
        Ok(())
    }
}

/// A record with final ids, for [`MoleculeStore::from_records`].
pub(super) struct Record {
    pub(super) chrom: u32,
    pub(super) molecule: Molecule,
}

/// Append a record in the form that [`MoleculeStore::visit`] reads. `at` is the anchor before it.
fn put_molecule(out: &mut Vec<u8>, at: u32, m: &Molecule) -> Result<()> {
    let (chains, signatures) = (m.chains.len(), m.signatures.len());
    let mut head = if chains == 0 { signatures } else { chains } as u64;
    head <<= FLAG_BITS;
    for (flag, set) in [
        (REVERSE, m.reverse),
        (MULTI, chains == 0),
        (MIXED, chains > 0 && signatures > 0),
        (FRESH, m.fresh),
        (TAILS, !m.tails.is_empty()),
    ] {
        head |= if set { flag as u64 } else { 0 };
    }
    put_varint(out, (m.anchor - at) as u64);
    put_varint(out, m.cell as u64);
    put_varint(out, head);
    if !m.fresh {
        put_varint(out, m.class as u64);
    }
    if head & MIXED as u64 != 0 {
        put_varint(out, signatures as u64);
    }
    let gap = |pos: u32, at: u32| {
        pos.checked_sub(at)
            .context("the reads of a record are not in genomic order")
    };
    let mut at = m.anchor;
    for e in &m.chains {
        put_varint(out, (e.weight as u64) << 1 | e.second.is_some() as u64);
        for value in [gap(e.pos, at)?, e.chain, e.len] {
            put_varint(out, value as u64);
        }
        if let Some((pos, len)) = e.second {
            put_varint(out, gap(pos, e.pos)? as u64);
            put_varint(out, len as u64);
        }
        at = e.pos;
    }
    let mut at = m.anchor;
    for s in &m.signatures {
        for value in [
            gap(s.at.pos, at)?,
            s.at.chain,
            s.at.len,
            s.pattern,
            s.weight,
        ] {
            put_varint(out, value as u64);
        }
        at = s.at.pos;
    }
    if !m.tails.is_empty() {
        put_varint(out, m.tails.len() as u64);
        for &(cleavage, signal) in &m.tails {
            put_varint(out, cleavage as u64);
            out.extend([signal.clip_len, signal.tail_bases, signal.terminal_run]);
        }
    }
    Ok(())
}

/// Merges the partitions' records of a tile into archive order.
struct Arranger<'a> {
    parts: &'a [Reduced],
    /// Archive cell id of each partition's cells.
    cell_ids: &'a [Vec<u32>],
    tiles: &'a Tiles,
    max_chunk_records: usize,
    /// Where each partition's classes begin in `class_ids`, which receives their archive ids.
    class_bases: &'a [usize],
    class_ids: &'a [AtomicU32],
}

/// Where a record belongs and where it is: `anchor | cell`, `class | strand, kind, fresh`,
/// `partition | byte offset`. The fresh bit rides along below a key that is already unique.
type RecordKey = [u64; 3];

fn anchor(key: &RecordKey) -> u32 {
    (key[0] >> 32) as u32
}

impl Arranger<'_> {
    /// Chunks of one tile. `bytes` holds the records of its region for every partition, and
    /// `class_base` is the first class id the tile introduces.
    fn tile(
        &self,
        tile: u32,
        records: usize,
        class_base: u32,
        bytes: &[Box<[u8]>],
    ) -> Result<Vec<Chunk>> {
        let keys = self.sorted_keys(tile, records, bytes);
        let mut runs: Vec<&[RecordKey]> = Vec::new();
        let mut rest = keys.as_slice();
        while self.max_chunk_records > 0 && rest.len() > self.max_chunk_records {
            // Equal anchors stay together, so a single pile-up may exceed the target.
            let max = self.max_chunk_records;
            let last = anchor(&rest[max - 1]);
            let cut = max + rest[max..].partition_point(|k| anchor(k) == last);
            if cut == rest.len() {
                break;
            }
            let (run, tail) = rest.split_at(cut);
            runs.push(run);
            rest = tail;
        }
        runs.push(rest);

        let mut next_class = class_base;
        let runs: Vec<(u32, u32, &[RecordKey])> = runs
            .into_iter()
            .map(|run| {
                let fresh = run.iter().filter(|k| k[1] & 1 != 0).count() as u32;
                next_class += fresh;
                (next_class - fresh, fresh, run)
            })
            .collect();
        let origin = self.tiles.start(tile);
        let split = runs.len() > 1;
        runs.par_iter()
            .map(|&(class_base, fresh, run)| {
                let start = if split {
                    origin + anchor(&run[0])
                } else {
                    origin
                };
                let (coded, last) = self.copy(run, bytes, start - origin, class_base);
                let head = ChunkHead {
                    chrom: self.tiles.chrom(tile),
                    start,
                    max_anchor: origin + last,
                    records: u32::try_from(run.len()).context("chunk record count exceeds u32")?,
                    class_base,
                };
                Ok(Chunk {
                    head,
                    fresh,
                    pattern_base: 0,
                    bytes: coded,
                })
            })
            .collect()
    }

    fn sorted_keys(&self, tile: u32, records: usize, bytes: &[Box<[u8]>]) -> Vec<RecordKey> {
        let region = self.tiles.region(tile);
        let mut keys = Vec::with_capacity(records);
        for (p, (part, bytes)) in self.parts.iter().zip(bytes).enumerate() {
            let Ok(index) = part.tiles.binary_search_by_key(&tile, |t| t.0) else {
                continue;
            };
            let before = index.checked_sub(1).map(|i| part.tiles[i]);
            let start = before
                .filter(|b| self.tiles.region(b.0) == region)
                .map_or(0, |b| b.1);
            let start = start as usize;
            let bytes = &bytes[start..part.tiles[index].1 as usize];
            let mut items = ItemReader::new(bytes);
            while !items.is_empty() {
                let at = start + (bytes.len() - items.remaining());
                let (anchor, class, head) = (items.get(), items.get(), items.get());
                let body = items.get();
                items.take(body as usize);
                let cell = self.cell_ids[p][part.class_cell[class as usize] as usize];
                let order = (head & REVERSE) << 2
                    | u32::from(head & MULTI != 0) << 1
                    | u32::from(head & FRESH != 0);
                keys.push([
                    (anchor as u64) << 32 | cell as u64,
                    (class as u64) << 32 | order as u64,
                    (p as u64) << 32 | at as u64,
                ]);
            }
        }
        if keys.len() > 1 << 17 {
            keys.par_sort_unstable();
        } else {
            keys.sort_unstable();
        }
        keys
    }

    /// Records of a run in the form that [`MoleculeStore::visit`] reads, and the last anchor.
    fn copy(
        &self,
        run: &[RecordKey],
        bytes: &[Box<[u8]>],
        start: u32,
        class_base: u32,
    ) -> (Vec<u8>, u32) {
        let mut out = Vec::with_capacity(run.len() * 16);
        let (mut at, mut class_id) = (start, class_base);
        for key in run {
            let p = (key[2] >> 32) as usize;
            let mut items = ItemReader::new(&bytes[p][key[2] as u32 as usize..]);
            let (anchor, class, head) = (items.get(), items.get(), items.get());
            let body = items.get();
            let body = items.take(body as usize);
            put_varint(&mut out, (anchor - at) as u64);
            at = anchor;
            put_varint(&mut out, key[0] & u32::MAX as u64);
            put_varint(&mut out, head as u64);
            let provisional = self.class_bases[p] + class as usize;
            if head & FRESH != 0 {
                self.class_ids[provisional].store(class_id, Ordering::Relaxed);
                class_id += 1;
            } else {
                put_varint(&mut out, provisional as u64);
            }
            out.extend_from_slice(body);
        }
        out.shrink_to_fit();
        (out, at)
    }
}
