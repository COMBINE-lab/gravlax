//! Joining multimapped reads and reducing each cell's reads to molecule records.
//!
//! Work is split by cell, so a partition sees every read of its cells and can decide on its own
//! which record introduces each UMI class. Only the numbering of classes and cells is global, and
//! that needs nothing but per-tile and per-cell counts.

use super::reads::{Alignment, ItemBuffer, ItemReader, Owner, Piece, Shared, UniqueRead, NO_CHAIN};
use super::tail::RawTailSignal;
use super::{Tiles, REGIONS};
use anyhow::{Context, Result};
use evidence_io::archive::put_varint;
use evidence_io::chain::{ChainDict, Geometry};
use evidence_io::pattern::{Alternative, PatternDict, Placed, Scratch};
use std::cmp::Reverse;

/// Pieces of one group, released when its last partition is done.
pub(super) type Pieces<'a> = Vec<&'a [u8]>;

/// A multimapped read after joining its alignments.
#[derive(Clone, Copy)]
pub(super) struct JoinedRead {
    pub(super) cell: u32,
    pub(super) umi: u32,
    pub(super) chrom: u32,
    pub(super) reverse: bool,
    pub(super) at: Geometry,
    pub(super) pattern: u32,
}

impl JoinedRead {
    fn put(&self, out: &mut ItemBuffer, partition_bits: u32) {
        out.put_place(self.chrom, self.at.pos, self.reverse as u32, 1);
        for v in [
            self.cell >> partition_bits,
            self.umi,
            self.at.chain,
            self.at.len,
            self.pattern,
        ] {
            out.put(v);
        }
    }

    fn read(items: &mut ItemReader<'_>, partition: u32, partition_bits: u32) -> Self {
        let (chrom, pos, flags) = items.place(1);
        let cell = items.get() << partition_bits | partition;
        let umi = items.get();
        let at = Geometry {
            pos,
            chain: items.get(),
            len: items.get(),
        };
        Self {
            cell,
            umi,
            chrom,
            reverse: flags != 0,
            at,
            pattern: items.get(),
        }
    }
}

/// Group the alignments of one name partition by read and describe each read relative to its
/// primary alignment. `rank` translates provisional chain words.
pub(super) fn join(
    pieces: &Pieces<'_>,
    shared: &Shared,
    chains: &ChainDict,
    rank: &[u32],
    patterns: &super::intern::Interner<u32>,
) -> Result<Vec<Option<Piece>>> {
    let mut alignments = Vec::new();
    for bytes in pieces {
        let mut items = ItemReader::new(bytes);
        while !items.is_empty() {
            alignments.push(Alignment::read(&mut items));
        }
    }
    // A stable sort keeps file order inside a read, which decides between several primary records.
    alignments.sort_by_key(|a| a.name);

    let partitions = 1usize << shared.partition_bits;
    let mut out: Vec<ItemBuffer> = (0..partitions).map(|_| ItemBuffer::default()).collect();
    let mut scratch = Scratch::default();
    let (mut others, mut words) = (Vec::new(), Vec::new());
    for read in alignments.chunk_by(|a, b| a.name == b.name) {
        let Some(primary) = read.iter().rposition(|a| a.owner.is_some()) else {
            continue;
        };
        let owner = match read[primary].owner {
            Some(Owner::Cell(cell, umi)) => Some((cell, umi)),
            Some(Owner::Waiting(barcode, umi)) => shared
                .cells
                .resolve_pending(&barcode)
                .map(|cell| (cell, umi)),
            _ => None,
        };
        let Some((cell, umi)) = owner else { continue };
        let place = |a: &Alignment| Placed {
            chrom: a.chrom,
            reverse: a.reverse,
            at: Geometry {
                pos: a.pos,
                chain: translate(a.chain, rank),
                len: a.len,
            },
        };
        let anchor = place(&read[primary]);
        others.clear();
        others.extend(
            read.iter()
                .enumerate()
                .filter(|(i, _)| *i != primary)
                .map(|(_, a)| place(a)),
        );
        others.sort_unstable();
        words.clear();
        for other in &others {
            let alternative = Alternative::relate(&anchor, other, chains, &mut scratch)?;
            words.extend(alternative.words());
        }
        JoinedRead {
            cell,
            umi,
            chrom: anchor.chrom,
            reverse: anchor.reverse,
            at: anchor.at,
            pattern: patterns.intern(&words),
        }
        .put(
            &mut out[cell as usize & (partitions - 1)],
            shared.partition_bits,
        );
    }
    Piece::pack(&mut out)
}

pub(super) fn translate(chain: u32, rank: &[u32]) -> u32 {
    if chain == NO_CHAIN {
        evidence_io::chain::UNSPLICED
    } else {
        rank[chain as usize - 1] + 1
    }
}

pub(super) const REVERSE: u32 = 1;
/// The record holds multimapper signatures instead of splice chains.
pub(super) const MULTI: u32 = 2;
/// First record of its UMI class in archive order.
pub(super) const FRESH: u32 = 4;
pub(super) const TAILS: u32 = 8;
/// The record holds splice chains and then a counted list of multimapper signatures. Extraction
/// keeps the two apart; only records converted from elsewhere combine them.
pub(super) const MIXED: u32 = 16;
pub(super) const FLAG_BITS: u32 = 5;

/// Molecule records of one cell partition.
pub(super) struct Reduced {
    /// Every record, grouped by genomic tile: `anchor - tile start`, `class`,
    /// `flags | children << 5`, and the length of the child bytes that follow. Each region of the
    /// genome has its own allocation, so that it can be dropped when its tiles are arranged.
    pub(super) regions: Vec<Box<[u8]>>,
    /// `(tile, end offset in the bytes of its region)`, ascending by tile.
    pub(super) tiles: Vec<(u32, u32)>,
    /// `(tile, records, fresh classes)`, parallel to `tiles`.
    pub(super) counts: Vec<(u32, u32)>,
    /// Provisional cell and record count, ascending by cell.
    pub(super) cells: Vec<(u32, u32)>,
    /// Per class, in order of first appearance: index into `cells`, then UMI.
    pub(super) class_cell: Vec<u32>,
    pub(super) class_umi: Vec<u32>,
    /// Per class: number of chromosomes, then their delta-coded ascending ids. Empty unless
    /// chromosome sets were requested.
    pub(super) class_chroms: Vec<u8>,
}

/// What the reducer needs besides reads.
pub(super) struct ReduceContext<'a> {
    pub(super) rank: &'a [u32],
    pub(super) pattern_rank: &'a [u32],
    pub(super) patterns: &'a PatternDict,
    pub(super) tiles: &'a Tiles,
    pub(super) partition_bits: u32,
    pub(super) locus_gap: u32,
    pub(super) all_geometries: bool,
    pub(super) class_chroms: bool,
    /// The first cell whose barcode is uncorrected, if there are any.
    pub(super) first_uncorrected: Option<u32>,
}

/// A record before it knows its class.
struct Draft {
    cell: u32,
    umi: u32,
    chrom: u32,
    anchor: u32,
    flags: u32,
    children: u32,
    /// End of its child bytes.
    end: usize,
    class: u32,
}

#[derive(Default)]
struct Drafts {
    records: Vec<Draft>,
    bytes: Vec<u8>,
    /// `(class-less record index, cleavage anchor, signal)`.
    tails: Vec<(u32, u32, RawTailSignal)>,
    patterns: Vec<(u32, u32)>,
}

/// Reduce a partition. Cells with uncorrected barcodes have their own records and classes.
pub(super) fn reduce(
    partition: u32,
    unique: &Pieces<'_>,
    multi: &Pieces<'_>,
    cx: &ReduceContext<'_>,
) -> Result<(Reduced, Option<Reduced>)> {
    let mut reads: Vec<UniqueRead> = Vec::new();
    for bytes in unique {
        let mut items = ItemReader::new(bytes);
        while !items.is_empty() {
            reads.push(UniqueRead::read(&mut items, partition, cx.partition_bits));
        }
    }
    for read in &mut reads {
        read.chain = translate(read.chain, cx.rank);
    }
    let mut joined = Vec::new();
    for bytes in multi {
        let mut items = ItemReader::new(bytes);
        while !items.is_empty() {
            let mut read = JoinedRead::read(&mut items, partition, cx.partition_bits);
            read.pattern = cx.pattern_rank[read.pattern as usize];
            joined.push(read);
        }
    }
    let uncorrected = cx.first_uncorrected.map(|first| {
        let (kept, unique) = reads.drain(..).partition(|r| r.cell < first);
        reads = kept;
        let (kept, multi) = joined.drain(..).partition(|r| r.cell < first);
        joined = kept;
        reduce_cells(unique, multi, cx)
    });
    Ok((reduce_cells(reads, joined, cx)?, uncorrected.transpose()?))
}

fn reduce_cells(
    mut reads: Vec<UniqueRead>,
    mut joined: Vec<JoinedRead>,
    cx: &ReduceContext<'_>,
) -> Result<Reduced> {
    let key = |chrom: u32, cell: u32| (chrom as u64) << 32 | cell as u64;
    reads.sort_unstable_by_key(|r| {
        (
            key(r.chrom, r.cell),
            (r.reverse as u64) << 32 | r.pos as u64,
        )
    });
    joined.sort_unstable_by_key(|r| (key(r.chrom, r.cell), r.reverse, r.umi, r.at, r.pattern));

    // Walk (chromosome, cell, strand) groups of both kinds in step. Within a cell this visits
    // records in the order that fixes how UMI classes of one anchor are ranked.
    let mut drafts = Drafts::default();
    let (mut u, mut m) = (0usize, 0usize);
    let mut locus = Vec::new();
    while u < reads.len() || m < joined.len() {
        let group = |chrom, cell, reverse| (key(chrom, cell), reverse);
        let next_unique = reads.get(u).map(|r| group(r.chrom, r.cell, r.reverse));
        let next_multi = joined.get(m).map(|r| group(r.chrom, r.cell, r.reverse));
        let at = match (next_unique, next_multi) {
            (Some(a), Some(b)) => a.min(b),
            (Some(a), None) | (None, Some(a)) => a,
            (None, None) => break,
        };
        let start = u;
        while u < reads.len() && group(reads[u].chrom, reads[u].cell, reads[u].reverse) == at {
            u += 1;
        }
        for reads in reads[start..u].chunk_by(|a, b| b.pos - a.pos <= cx.locus_gap) {
            locus.clear();
            locus.extend_from_slice(reads);
            reduce_locus(&mut locus, cx.all_geometries, &mut drafts)?;
        }
        let start = m;
        while m < joined.len() && group(joined[m].chrom, joined[m].cell, joined[m].reverse) == at {
            m += 1;
        }
        reduce_multi(&joined[start..m], &mut drafts)?;
    }
    drop((reads, joined));
    assign(drafts, cx)
}

/// Position, splice chain, length and number of reads of a chain's first alignment, and position
/// and length of its last one if that differs.
type LocusChain = (u32, u32, u32, u32, Option<(u32, u32)>);

/// One record per UMI of a locus: its splice chains, each with one or two span extremes.
fn reduce_locus(reads: &mut [UniqueRead], all_geometries: bool, out: &mut Drafts) -> Result<()> {
    // Same chain and start means a longer alignment ends later, so length orders the ends.
    reads.sort_unstable_by_key(|r| (r.umi, r.chain, r.pos, Reverse(r.len)));
    let mut chains: Vec<LocusChain> = Vec::new();
    for molecule in reads.chunk_by(|a, b| a.umi == b.umi) {
        chains.clear();
        for chain in molecule.chunk_by(|a, b| {
            a.chain == b.chain && (!all_geometries || (a.pos, a.len) == (b.pos, b.len))
        }) {
            let (first, last) = (&chain[0], &chain[chain.len() - 1]);
            let two = (first.pos, first.len) != (last.pos, last.len);
            let copies = chain.iter().map(|r| r.copies as u64).sum::<u64>();
            let weight = u32::try_from(copies).context("read count exceeds u32")?;
            chains.push((
                first.pos,
                first.chain,
                first.len,
                weight,
                two.then_some((last.pos, last.len)),
            ));
        }
        chains.sort_unstable();
        let anchor = chains[0].0;
        let mut at = anchor;
        for &(pos, chain, len, weight, second) in &chains {
            put_varint(
                &mut out.bytes,
                (weight as u64) << 1 | second.is_some() as u64,
            );
            for value in [pos - at, chain, len] {
                put_varint(&mut out.bytes, value as u64);
            }
            at = pos;
            if let Some((far, far_len)) = second {
                put_varint(&mut out.bytes, (far - pos) as u64);
                put_varint(&mut out.bytes, far_len as u64);
            }
        }
        let record = out.records.len() as u32;
        for read in molecule {
            if let Some((cleavage, signal)) = read.tail {
                out.tails.push((record, cleavage, signal));
            }
        }
        let first = &molecule[0];
        out.records.push(Draft {
            cell: first.cell,
            umi: first.umi,
            chrom: first.chrom,
            anchor,
            flags: if first.reverse { REVERSE } else { 0 },
            children: chains.len() as u32,
            end: out.bytes.len(),
            class: 0,
        });
    }
    Ok(())
}

/// One record per UMI: its distinct multimapper signatures with read counts.
fn reduce_multi(reads: &[JoinedRead], out: &mut Drafts) -> Result<()> {
    for molecule in reads.chunk_by(|a, b| a.umi == b.umi) {
        let first = &molecule[0];
        let anchor = first.at.pos;
        let (mut at, mut children) = (anchor, 0u32);
        for signature in molecule.chunk_by(|a, b| (a.at, a.pattern) == (b.at, b.pattern)) {
            let JoinedRead { at: g, pattern, .. } = signature[0];
            let weight = u32::try_from(signature.len()).context("read count exceeds u32")?;
            for value in [g.pos - at, g.chain, g.len, pattern, weight] {
                put_varint(&mut out.bytes, value as u64);
            }
            at = g.pos;
            children += 1;
            out.patterns.push((out.records.len() as u32, pattern));
        }
        out.records.push(Draft {
            cell: first.cell,
            umi: first.umi,
            chrom: first.chrom,
            anchor,
            flags: MULTI | if first.reverse { REVERSE } else { 0 },
            children,
            end: out.bytes.len(),
            class: 0,
        });
    }
    Ok(())
}

/// Number UMI classes in order of appearance, mark the record that introduces each one, and lay
/// the records out by tile.
fn assign(drafts: Drafts, cx: &ReduceContext<'_>) -> Result<Reduced> {
    let Drafts {
        mut records,
        bytes,
        tails,
        patterns,
    } = drafts;
    u32::try_from(records.len()).context("a cell partition holds too many records")?;
    u32::try_from(bytes.len()).context("a cell partition exceeds 4 GiB")?;
    let mut by_class: Vec<(u32, u32, u32)> = records
        .iter()
        .enumerate()
        .map(|(i, r)| (r.cell, r.umi, i as u32))
        .collect();
    by_class.sort_unstable();
    // Each run's first member is the class's first appearance; rank classes by it.
    let mut firsts: Vec<(u32, u32, u32)> = Vec::new();
    let mut at = 0usize;
    for class in by_class.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)) {
        firsts.push((class[0].2, at as u32, class.len() as u32));
        at += class.len();
    }
    firsts.sort_unstable();

    let mut cells: Vec<(u32, u32)> = by_class.iter().map(|c| (c.0, 0)).collect();
    cells.dedup_by_key(|c| c.0);
    for record in &records {
        let index = cells
            .binary_search_by_key(&record.cell, |c| c.0)
            .expect("cell is listed");
        cells[index].1 += 1;
    }

    let mut out = Reduced {
        regions: Vec::with_capacity(REGIONS),
        tiles: Vec::new(),
        counts: Vec::new(),
        cells,
        class_cell: Vec::with_capacity(firsts.len()),
        class_umi: Vec::with_capacity(firsts.len()),
        class_chroms: Vec::new(),
    };
    let mut chroms: Vec<u32> = Vec::new();
    for (class, &(first, start, n)) in firsts.iter().enumerate() {
        let members = &by_class[start as usize..(start + n) as usize];
        let Draft { cell, umi, .. } = records[first as usize];
        let index = out
            .cells
            .binary_search_by_key(&cell, |c| c.0)
            .expect("cell is listed");
        out.class_cell.push(index as u32);
        out.class_umi.push(umi);
        let fresh = members
            .iter()
            .map(|m| m.2 as usize)
            .min_by_key(|&i| {
                let r = &records[i];
                (r.chrom, r.anchor, r.flags & REVERSE, r.flags & MULTI)
            })
            .expect("a class has at least one record");
        records[fresh].flags |= FRESH;
        for member in members {
            records[member.2 as usize].class = class as u32;
        }
        if cx.class_chroms {
            chroms.clear();
            for member in members {
                chroms.push(records[member.2 as usize].chrom);
                let from = patterns.partition_point(|p| p.0 < member.2);
                for &(_, pattern) in patterns[from..].iter().take_while(|p| p.0 == member.2) {
                    chroms.extend(cx.patterns.get(pattern)?.iter().map(|a| a.chrom));
                }
            }
            chroms.sort_unstable();
            chroms.dedup();
            put_varint(&mut out.class_chroms, chroms.len() as u64);
            let mut last = 0;
            for &chrom in &chroms {
                put_varint(&mut out.class_chroms, (chrom - last) as u64);
                last = chrom;
            }
        }
    }
    drop((by_class, firsts));

    let tails = select_tails(tails, &records);
    let mut order: Vec<(u32, u32)> = records
        .iter()
        .enumerate()
        .map(|(i, r)| Ok((cx.tiles.of(r.chrom, r.anchor)?, i as u32)))
        .collect::<Result<_>>()?;
    order.sort_unstable();
    let (mut stored, mut tail_bytes) = (Vec::new(), Vec::new());
    for tile in order.chunk_by(|a, b| a.0 == b.0) {
        while out.regions.len() < cx.tiles.region(tile[0].0) {
            out.regions
                .push(std::mem::take(&mut stored).into_boxed_slice());
        }
        let mut fresh = 0u32;
        for &(_, i) in tile {
            let i = i as usize;
            let record = &records[i];
            fresh += u32::from(record.flags & FRESH != 0);
            let mine = tails.partition_point(|t| t.0 < i as u32);
            let mine = &tails[mine..mine + tails[mine..].partition_point(|t| t.0 == i as u32)];
            let flags = record.flags | if mine.is_empty() { 0 } else { TAILS };
            put_varint(
                &mut stored,
                (record.anchor - cx.tiles.start(tile[0].0)) as u64,
            );
            put_varint(&mut stored, record.class as u64);
            put_varint(
                &mut stored,
                (record.children as u64) << FLAG_BITS | flags as u64,
            );
            tail_bytes.clear();
            if !mine.is_empty() {
                put_varint(&mut tail_bytes, mine.len() as u64);
                for &(_, cleavage, signal) in mine {
                    let stored = signal.stored();
                    put_varint(&mut tail_bytes, cleavage as u64);
                    tail_bytes.extend([stored.clip_len, stored.tail_bases, stored.terminal_run]);
                }
            }
            let body = &bytes[i.checked_sub(1).map_or(0, |p| records[p].end)..record.end];
            put_varint(&mut stored, (body.len() + tail_bytes.len()) as u64);
            stored.extend_from_slice(body);
            stored.extend_from_slice(&tail_bytes);
        }
        out.tiles.push((
            tile[0].0,
            u32::try_from(stored.len()).context("a cell partition exceeds 4 GiB")?,
        ));
        out.counts.push((tile.len() as u32, fresh));
    }
    while out.regions.len() < REGIONS {
        out.regions
            .push(std::mem::take(&mut stored).into_boxed_slice());
    }
    Ok(out)
}

/// Keep the strongest signal per `(chromosome, cleavage position, strand, class)`, attached to the
/// record it came from. Equal signals choose the first record in archive order.
fn select_tails(
    mut tails: Vec<(u32, u32, RawTailSignal)>,
    records: &[Draft],
) -> Vec<(u32, u32, RawTailSignal)> {
    let site = |t: &(u32, u32, RawTailSignal)| {
        let r = &records[t.0 as usize];
        (r.class, r.chrom, t.1, r.flags & REVERSE)
    };
    tails.sort_unstable_by_key(|t| (site(t), records[t.0 as usize].anchor));
    let mut kept: Vec<(u32, u32, RawTailSignal)> = tails
        .chunk_by(|a, b| site(a) == site(b))
        .map(|same| {
            let mut best = same[0];
            for &candidate in &same[1..] {
                if candidate.2.stronger_than(best.2) {
                    best = candidate;
                }
            }
            best
        })
        .collect();
    kept.sort_unstable_by_key(|t| (t.0, t.1, t.2.stored()));
    kept
}
