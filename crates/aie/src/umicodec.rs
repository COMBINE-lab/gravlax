//! Density-adaptive per-cell UMI adjacency & concrete-UMI hybrid codec (`cell-hybrid-v1`).
//!
//! Gravlax serializes molecule records in genome-major order and assigns global `umi_class` IDs
//! in first-occurrence order so that chunk stream 1 (`class_v`) elides every class's first
//! occurrence to a single `0` token (~0.3 bits). Because `cell_of_class` (`coc.*`) already fixes
//! the exact genome-major order of classes belonging to each cell `c`, every global class has a
//! deterministic per-cell local ID `0..M_c` at zero extra storage cost.
//!
//! Per cell `c`, this module selects the smallest exact representation:
//! - `Mode 0 (Empty)`: zero edges in the cell (1-byte tag).
//! - `Mode 1 (LocalEdges)`: sorted per-cell local Hamming-`<=d` edges `(u_loc, v_loc)`,
//!   delta-coded in `u_loc` and `v_loc`, optionally pruned to co-assignable pairs sharing at least
//!   one chromosome across *all* alignments (primary + every multimapper alternative).
//! - `Mode 2 (ConcreteUmisRaw)` / `Mode 3 (ConcreteUmisDelta)`: exact packed `2L`-bit UMIs in
//!   genome-major local order (with optional 12-bit local 1-MM deltas within window 64). Activated
//!   automatically above the per-cell phase transition where dense birthday collisions exceed `2L`
//!   bits/class, with an analytical short-circuit that skips edge construction on deeply saturated
//!   cells.
//!
//! Version 2 adds the little that STARsolo's counting rule needs to know about UMI sequences: which
//! classes have a UMI that repeats one base, and how the sequences of neighbours are ordered. The
//! latter takes one bit for a pair of neighbours. Comparisons never leave a group of classes that
//! are connected by neighbour links, so the order within each group is all there is to store.

use anyhow::{bail, Context, Result};
use evidence_io::archive::put_varint;
use evidence_io::format::Cursor;
use rayon::prelude::*;

pub const SECTION: &str = "umi.hybrid";
/// Names of the versions in `meta`.
pub const ENCODING_IDS: [&str; 2] = ["cell-hybrid-v1", "cell-hybrid-v2"];
const LOCAL_DELTA_WINDOW: usize = 64;

/// Which cell-local Hamming-`<=d` UMI edges are retained during ingest.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum UmiEdgeScope {
    /// Retain every Hamming-`<=d` pair in the cell regardless of genomic coordinates.
    All = 0,
    /// Retain a Hamming-`<=d` pair `(u, v)` iff the sets of chromosomes across *all* alignments
    /// (unique chains, primary multimappers, and every multimapper alternative) of `u` and `v`
    /// intersect. Preserves exact replay for every single-contig gene annotation including
    /// cross-chromosome paralogs while discarding ~80–95% of chance cross-chromosome collisions.
    SameChrom = 1,
}

impl UmiEdgeScope {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::All => "all",
            Self::SameChrom => "same-chrom",
        }
    }

    pub fn from_name(name: &str) -> Option<Self> {
        [Self::All, Self::SameChrom].into_iter().find(|scope| scope.as_str() == name)
    }

    fn from_byte(b: u8) -> Result<Self> {
        match b {
            0 => Ok(Self::All),
            1 => Ok(Self::SameChrom),
            other => bail!("unknown umi.hybrid edge scope tag {other}"),
        }
    }
}

/// Exact base-level Hamming distance between two 2-bit-packed UMIs (`L <= 16`).
#[inline(always)]
pub fn hamming_2bit(a: u32, b: u32) -> u32 {
    let x = a ^ b;
    let diff = (x | (x >> 1)) & 0x5555_5555;
    diff.count_ones()
}

/// Exact Hamming-`<=d` ball volume `B_d(L)` over the 4-letter DNA alphabet.
fn hamming_ball_size(umi_len: u8, d: u8) -> f64 {
    let l = umi_len as f64;
    match d {
        1 => 3.0 * l,
        2 => 3.0 * l + 4.5 * l * (l - 1.0),
        _ => 0.0,
    }
}

/// Find all pairs `i < j` of distinct UMIs that differ in at most `d` bases and that `keep`
/// accepts, in ascending order.
pub fn find_hamming_edges<F>(
    umis: &[u32],
    umi_len: u8,
    d: u8,
    keep: F,
    out: &mut Vec<(u32, u32)>,
) where
    F: Fn(u32, u32) -> bool,
{
    out.clear();
    if umis.len() <= 1 || d == 0 {
        return;
    }
    let near = |a: u32, b: u32| hamming_2bit(a, b) <= d as u32;
    if umis.len() <= 64 || umi_len <= d {
        for (i, &a) in umis.iter().enumerate() {
            for (j, &b) in umis.iter().enumerate().skip(i + 1) {
                if near(a, b) && keep(i as u32, j as u32) {
                    out.push((i as u32, j as u32));
                }
            }
        }
        return;
    }

    // Cut UMIs into `d + 1` parts. Neighbours agree on at least one of them, and are reported for
    // the first such part.
    let mut parts: Vec<(u8, u32)> = Vec::new(); // (shift, mask)
    let mut from = 0;
    for left in (1..=d + 1).rev() {
        let len = (umi_len - from) / left;
        parts.push((2 * from, (1 << (2 * len)) - 1));
        from += len;
    }
    let part = |umi: u32, (shift, mask): (u8, u32)| (umi >> shift) & mask;
    let mut buckets: Vec<(u32, u32, u32)> = Vec::with_capacity(umis.len()); // (part, index, UMI)
    for (p, &this) in parts.iter().enumerate() {
        buckets.clear();
        buckets.extend(umis.iter().enumerate().map(|(i, &umi)| (part(umi, this), i as u32, umi)));
        buckets.sort_unstable();
        for bucket in buckets.chunk_by(|a, b| a.0 == b.0) {
            for (at, &(_, i, a)) in bucket.iter().enumerate() {
                for &(_, j, b) in &bucket[at + 1..] {
                    let reported = || parts[..p].iter().any(|&q| part(a, q) == part(b, q));
                    if near(a, b) && !reported() && keep(i, j) {
                        out.push((i, j));
                    }
                }
            }
        }
    }
    out.sort_unstable();
}

#[inline]
pub(crate) fn has_shared_chrom(a: &[u32], b: &[u32]) -> bool {
    let (mut i, mut j) = (0usize, 0usize);
    while i < a.len() && j < b.len() {
        match a[i].cmp(&b[j]) {
            std::cmp::Ordering::Equal => return true,
            std::cmp::Ordering::Less => i += 1,
            std::cmp::Ordering::Greater => j += 1,
        }
    }
    false
}

/// Tight LSB-first bit packer/unpacker for `<= 32`-bit values.
struct BitWriter {
    bytes: Vec<u8>,
    acc: u64,
    nbits: u32,
}

impl BitWriter {
    fn with_capacity_bits(bits: usize) -> Self {
        Self {
            bytes: Vec::with_capacity(bits.div_ceil(8)),
            acc: 0,
            nbits: 0,
        }
    }

    #[inline]
    fn push(&mut self, val: u32, width: u32) {
        self.acc |= (val as u64) << self.nbits;
        self.nbits += width;
        while self.nbits >= 8 {
            self.bytes.push(self.acc as u8);
            self.acc >>= 8;
            self.nbits -= 8;
        }
    }

    fn finish(mut self) -> Vec<u8> {
        if self.nbits > 0 {
            self.bytes.push(self.acc as u8);
        }
        self.bytes
    }
}

struct BitReader<'a> {
    bytes: &'a [u8],
    pos: usize,
    acc: u64,
    nbits: u32,
}

impl<'a> BitReader<'a> {
    fn new(bytes: &'a [u8]) -> Self {
        Self {
            bytes,
            pos: 0,
            acc: 0,
            nbits: 0,
        }
    }

    #[inline]
    fn read(&mut self, width: u32) -> Result<u32> {
        while self.nbits < width {
            if self.pos >= self.bytes.len() {
                bail!("unexpected end of packed UMI bitstream");
            }
            self.acc |= (self.bytes[self.pos] as u64) << self.nbits;
            self.pos += 1;
            self.nbits += 8;
        }
        let mask = if width == 32 {
            u64::from(u32::MAX)
        } else {
            (1u64 << width) - 1
        };
        let v = (self.acc & mask) as u32;
        self.acc >>= width;
        self.nbits -= width;
        Ok(v)
    }
}

fn encode_local_edges(edges: &[(u32, u32)], out: &mut Vec<u8>) {
    out.push(1u8); // Mode 1: LocalEdges
    put_varint(out, edges.len() as u64);
    let mut last_u = 0u32;
    let mut last_v = 0u32;
    let mut first = true;
    for &(u, v) in edges {
        let du = u - last_u;
        put_varint(out, du as u64);
        if du == 0 && !first {
            put_varint(out, (v - last_v - 1) as u64);
        } else {
            put_varint(out, (v - u - 1) as u64);
        }
        last_u = u;
        last_v = v;
        first = false;
    }
}

fn encode_concrete_umis_raw(umis: &[u32], umi_len: u8, out: &mut Vec<u8>) {
    out.clear();
    out.push(2u8); // Mode 2: ConcreteUmisRaw
    let width = 2 * umi_len as u32;
    let mut bw = BitWriter::with_capacity_bits(umis.len() * width as usize);
    for &u in umis {
        bw.push(u, width);
    }
    out.extend_from_slice(&bw.finish());
}

fn encode_concrete_umis_delta(umis: &[u32], umi_len: u8, out: &mut Vec<u8>) {
    out.clear();
    out.push(3u8); // Mode 3: ConcreteUmisDelta
    let m = umis.len();
    let flag_bytes = m.div_ceil(8);
    let mut flags = vec![0u8; flag_bytes];
    let width = 2 * umi_len as u32;
    let mut raw_bw = BitWriter::with_capacity_bits(m * width as usize);
    let mut err_bw = BitWriter::with_capacity_bits((m / 8) * 12);

    for i in 0..m {
        let u = umis[i];
        let start = i.saturating_sub(LOCAL_DELTA_WINDOW);
        let mut found: Option<(usize, u32)> = None;
        for j in (start..i).rev() {
            if hamming_2bit(umis[j], u) == 1 {
                found = Some((i - j, umis[j] ^ u));
                break;
            }
        }
        if let Some((delta, xor)) = found {
            flags[i >> 3] |= 1u8 << (i & 7);
            let diff = (xor | (xor >> 1)) & 0x5555_5555;
            let pos = diff.trailing_zeros() / 2;
            let alt_xor = (xor >> (2 * pos)) & 0b11; // 1, 2, or 3
            let code = ((delta as u32 - 1) & 0x3F) | ((pos & 0xF) << 6) | (((alt_xor - 1) & 0x3) << 10);
            err_bw.push(code, 12);
        } else {
            raw_bw.push(u, width);
        }
    }
    out.extend_from_slice(&flags);
    out.extend_from_slice(&raw_bw.finish());
    out.extend_from_slice(&err_bw.finish());
}

/// The smaller of the two forms that keep UMI values.
fn encode_concrete_umis(umis: &[u32], umi_len: u8) -> Vec<u8> {
    let (mut raw, mut delta) = (Vec::new(), Vec::new());
    encode_concrete_umis_raw(umis, umi_len, &mut raw);
    encode_concrete_umis_delta(umis, umi_len, &mut delta);
    if delta.len() < raw.len() {
        delta
    } else {
        raw
    }
}

/// Groups of classes that neighbour links connect: `(first member, member)`, ascending.
fn groups(n: usize, edges: impl Iterator<Item = (u32, u32)> + Clone) -> Vec<(u32, u32)> {
    fn find(parent: &mut [u32], mut class: u32) -> u32 {
        while parent[class as usize] != class {
            let above = parent[parent[class as usize] as usize];
            parent[class as usize] = above;
            class = above;
        }
        class
    }
    let mut parent: Vec<u32> = (0..n as u32).collect();
    let mut members = Vec::new();
    for (a, b) in edges {
        members.extend([a, b]);
        let (a, b) = (find(&mut parent, a), find(&mut parent, b));
        parent[a.max(b) as usize] = a.min(b);
    }
    members.sort_unstable();
    members.dedup();
    let mut out: Vec<_> = members.into_iter().map(|m| (find(&mut parent, m), m)).collect();
    out.sort_unstable();
    out
}

/// Bits that tell where a member goes among the `before` earlier ones.
fn place_bits(before: usize) -> u32 {
    usize::BITS - before.leading_zeros()
}

/// Write how the UMIs of each group are ordered: for every member after the first, how many of the
/// earlier ones have a smaller UMI.
fn encode_order(umis: &[u32], groups: &[(u32, u32)]) -> Vec<u8> {
    let (mut out, mut sorted) = (BitWriter::with_capacity_bits(groups.len()), Vec::new());
    for group in groups.chunk_by(|a, b| a.0 == b.0) {
        sorted.clear();
        for &(_, member) in group {
            let umi = umis[member as usize];
            let place = sorted.partition_point(|&other| other < umi);
            out.push(place as u32, place_bits(sorted.len()));
            sorted.insert(place, umi);
        }
    }
    out.finish()
}

/// Read what [`encode_order`] wrote for one cell. Sets the rank of every member in its group.
/// Length of what [`encode_order`] returns.
fn order_bytes(groups: &[(u32, u32)]) -> usize {
    let bits: usize = groups
        .chunk_by(|a, b| a.0 == b.0)
        .map(|group| (0..group.len()).map(|n| place_bits(n) as usize).sum::<usize>())
        .sum();
    bits.div_ceil(8)
}

fn decode_order(bytes: &[u8], groups: &[(u32, u32)], ranks: &mut [u32]) -> Result<()> {
    let (mut bits, mut sorted) = (BitReader::new(bytes), Vec::new());
    for group in groups.chunk_by(|a, b| a.0 == b.0) {
        sorted.clear();
        for &(_, member) in group {
            let place = bits.read(place_bits(sorted.len()))? as usize;
            if place > sorted.len() {
                bail!("order of neighbouring UMIs is malformed");
            }
            sorted.insert(place, member);
        }
        for (rank, &member) in (0..).zip(&sorted) {
            ranks[member as usize] = rank;
        }
    }
    Ok(())
}

/// What version 2 knows about UMI sequences, besides which are neighbours.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Sequences {
    /// Order of the UMIs in each group of neighbours, for one cell after another. Cells that keep
    /// their UMIs need none.
    order: Vec<u8>,
    /// Classes whose UMI repeats a single base.
    pub homopolymers: Vec<u32>,
}

/// Whether a packed UMI repeats a single base.
pub fn is_homopolymer(umi: u32, umi_len: u8) -> bool {
    let shift = 32 - 2 * u32::from(umi_len);
    umi == (umi & 3) * (0x5555_5555 >> shift)
}

/// Summary of the per-cell adaptive mode choices inside an `umi.hybrid` section.
#[derive(Clone, Debug, Default, PartialEq, Eq, serde::Serialize)]
pub struct HybridUmiStats {
    pub umi_len: u8,
    pub hamming_d: u8,
    pub edge_scope: String,
    pub cells_empty: u64,
    pub cells_local_edges: u64,
    pub cells_concrete_raw: u64,
    pub cells_concrete_delta: u64,
    pub classes_empty: u64,
    pub classes_local_edges: u64,
    pub classes_concrete_umis: u64,
    pub stored_local_edges: u64,
    pub short_circuited_cells: u64,
}

/// The serialized `umi.hybrid` section and how its cells are represented.
#[derive(Clone, Debug)]
pub struct HybridSection {
    pub bytes: Vec<u8>,
    pub stats: HybridUmiStats,
}

impl HybridSection {
    /// Name of its version in `meta`.
    pub fn encoding(&self) -> &'static str {
        ENCODING_IDS[self.bytes[0] as usize - 1]
    }
}

/// Encoded cells in the order in which they were added.
#[derive(Default)]
pub struct CellBlocks {
    bytes: Vec<u8>,
    order: Vec<u8>,
    cells: Vec<BlockInfo>,
}

struct BlockInfo {
    end: usize,
    order_end: usize,
    edges: u64,
    classes: u64,
    short_circuited: bool,
}

/// One cell's share of the section.
#[derive(Clone, Copy)]
pub struct CellBlock<'a> {
    bytes: &'a [u8],
    order: &'a [u8],
    info: &'a BlockInfo,
}

impl CellBlocks {
    fn close(&mut self, classes: usize, edges: usize, short_circuited: bool) {
        self.cells.push(BlockInfo {
            end: self.bytes.len(),
            order_end: self.order.len(),
            edges: edges as u64,
            classes: classes as u64,
            short_circuited,
        });
    }

    pub fn get(&self, index: usize) -> CellBlock<'_> {
        let before = index.checked_sub(1).map(|i| &self.cells[i]);
        let (start, order_start) = before.map_or((0, 0), |b| (b.end, b.order_end));
        let info = &self.cells[index];
        CellBlock {
            bytes: &self.bytes[start..info.end],
            order: &self.order[order_start..info.order_end],
            info,
        }
    }

    pub fn iter(&self) -> impl ExactSizeIterator<Item = CellBlock<'_>> + Clone {
        (0..self.cells.len()).map(|i| self.get(i))
    }

    pub fn shrink_to_fit(&mut self) {
        self.bytes.shrink_to_fit();
        self.order.shrink_to_fit();
        self.cells.shrink_to_fit();
    }
}

/// Chooses the smallest exact representation for each cell. Cells are independent, so callers may
/// encode them in any order and on any thread.
#[derive(Clone, Copy, Debug)]
pub struct HybridEncoder {
    umi_len: u8,
    hamming_d: u8,
    edge_scope: UmiEdgeScope,
}

impl HybridEncoder {
    pub fn new(umi_len: u8, hamming_d: u8, edge_scope: UmiEdgeScope) -> Result<Self> {
        if umi_len == 0 || umi_len > 16 {
            bail!("cell-hybrid UMI codec requires umi_len in 1..=16, got {umi_len}");
        }
        if hamming_d != 1 && hamming_d != 2 {
            bail!("cell-hybrid UMI codec supports hamming_d in {{1, 2}}, got {hamming_d}");
        }
        Ok(Self { umi_len, hamming_d, edge_scope })
    }

    /// Encode the packed UMIs of one cell's classes, listed in genome-major order. The same-chrom
    /// scope asks whether the classes at two positions of that list share a chromosome.
    pub fn cell(
        &self,
        umis: &[u32],
        share_chrom: impl Fn(u32, u32) -> bool,
        out: &mut CellBlocks,
    ) {
        let Self { umi_len, hamming_d, edge_scope } = *self;
        let m = umis.len();
        if m <= 1 {
            out.bytes.push(0);
            return out.close(m, 0, false);
        }

        // Skip graph construction when chance collisions clearly outweigh storing 2L-bit UMIs.
        let raw_bytes = (m * 2 * umi_len as usize).div_ceil(8);
        let scope_factor = match edge_scope {
            UmiEdgeScope::All => 1.0,
            UmiEdgeScope::SameChrom => 0.15,
        };
        let density = hamming_ball_size(umi_len, hamming_d) / 4.0f64.powi(umi_len as i32);
        let expected_edges = ((m as f64) * ((m - 1) as f64) * 0.5) * density * scope_factor;
        if expected_edges > 2.5 * (raw_bytes as f64) {
            out.bytes.extend_from_slice(&encode_concrete_umis(umis, umi_len));
            return out.close(m, 0, true);
        }

        let mut edges = Vec::new();
        match edge_scope {
            UmiEdgeScope::SameChrom => {
                find_hamming_edges(umis, umi_len, hamming_d, share_chrom, &mut edges)
            }
            UmiEdgeScope::All => {
                find_hamming_edges(umis, umi_len, hamming_d, |_, _| true, &mut edges)
            }
        }
        if edges.is_empty() {
            out.bytes.push(0);
            return out.close(m, 0, false);
        }
        let start = out.bytes.len();
        encode_local_edges(&edges, &mut out.bytes);
        let order = encode_order(umis, &groups(m, edges.iter().copied()));
        // Local edge varints compress ~0.82x under zstd-19 vs ~0.98x for packed UMIs. Encode the
        // UMIs only if the edges could lose.
        let graph = (out.bytes.len() - start) * 82 + order.len() * 100;
        if graph > raw_bytes * 90 {
            let concrete = encode_concrete_umis(umis, umi_len);
            if concrete.len() * 98 < graph {
                out.bytes.truncate(start);
                out.bytes.extend_from_slice(&concrete);
                return out.close(m, 0, false);
            }
        }
        out.order.extend_from_slice(&order);
        out.close(m, edges.len(), false)
    }

    /// Join the blocks of all cells, given in cell order. `homopolymers` lists the classes whose
    /// UMI repeats one base, in ascending order.
    pub fn assemble<'a>(
        &self,
        blocks: impl ExactSizeIterator<Item = CellBlock<'a>> + Clone,
        homopolymers: Vec<u32>,
    ) -> HybridSection {
        let order = blocks.clone().flat_map(|block| block.order).copied().collect();
        self.join(blocks, Some(&Sequences { order, homopolymers }))
    }

    /// Without `sequences`, the result is a section of version 1.
    fn join<'a>(
        &self,
        blocks: impl ExactSizeIterator<Item = CellBlock<'a>>,
        sequences: Option<&Sequences>,
    ) -> HybridSection {
        let version = 1 + sequences.is_some() as u8;
        let mut bytes = vec![version, self.umi_len, self.hamming_d, self.edge_scope as u8];
        put_varint(&mut bytes, blocks.len() as u64);
        let mut stats = HybridUmiStats {
            umi_len: self.umi_len,
            hamming_d: self.hamming_d,
            edge_scope: self.edge_scope.as_str().to_string(),
            ..Default::default()
        };
        for CellBlock { bytes: block, info, .. } in blocks {
            bytes.extend_from_slice(block);
            stats.short_circuited_cells += u64::from(info.short_circuited);
            stats.stored_local_edges += info.edges;
            let (cells, classes) = match block[0] {
                0 => (&mut stats.cells_empty, &mut stats.classes_empty),
                1 => (&mut stats.cells_local_edges, &mut stats.classes_local_edges),
                2 => (&mut stats.cells_concrete_raw, &mut stats.classes_concrete_umis),
                _ => (&mut stats.cells_concrete_delta, &mut stats.classes_concrete_umis),
            };
            *cells += 1;
            *classes += info.classes;
        }
        if let Some(Sequences { order, homopolymers }) = sequences {
            put_varint(&mut bytes, order.len() as u64);
            bytes.extend_from_slice(order);
            put_varint(&mut bytes, homopolymers.len() as u64);
            let mut last = 0;
            for &class in homopolymers {
                put_varint(&mut bytes, (class - last) as u64);
                last = class;
            }
        }
        HybridSection { bytes, stats }
    }
}

/// Number the classes of every cell from 0. Returns the numbers and how many there are per cell.
fn number_classes(cell_of_class: &[u32], n_cells: usize) -> Result<(Vec<u32>, Vec<u32>)> {
    if let Some(class) = cell_of_class.par_iter().position_any(|&cell| cell as usize >= n_cells) {
        bail!("cell_of_class[{class}] = {} >= {n_cells}", cell_of_class[class]);
    }
    // Threads number a part of the classes each, and need to know how many of a cell come before.
    let n = cell_of_class.len();
    let parts = (n / n_cells.max(1)).clamp(1, rayon::current_num_threads());
    let part = n.div_ceil(parts).max(1);
    let mut starts: Vec<Vec<u32>> = cell_of_class
        .par_chunks(part)
        .map(|cells| {
            let mut counts = vec![0; n_cells];
            cells.iter().for_each(|&cell| counts[cell as usize] += 1);
            counts
        })
        .collect();
    let mut totals = vec![0; n_cells];
    for counts in &mut starts {
        counts.par_iter_mut().zip(&mut totals).with_min_len(1 << 14).for_each(|(count, total)| {
            *total += std::mem::replace(count, *total);
        });
    }
    let mut numbers = vec![0; n];
    let numbered = numbers.par_chunks_mut(part).zip(cell_of_class.par_chunks(part));
    numbered.zip(starts).for_each(|((numbers, cells), mut next)| {
        for (number, &cell) in numbers.iter_mut().zip(cells) {
            let next = &mut next[cell as usize];
            *number = *next;
            *next += 1;
        }
    });
    Ok((numbers, totals))
}

/// Cells that threads take at a time. Archives number cells by size, so the first ones hold most of
/// the UMIs and should not end up in one task.
const TASK_CELLS: usize = 64;

/// The part of a section that belongs to one cell.
struct EncodedCell<'a> {
    classes: usize,
    mode: u8,
    bytes: &'a [u8],
}

impl<'a> EncodedCell<'a> {
    /// Step over the next cell of `raw`. Checks where it ends, but not what it says.
    fn read(raw: &'a [u8], c: &mut Cursor<'_>, classes: usize, umi_len: u8) -> Result<Self> {
        let mode = c.byte()?;
        let start = c.position();
        let width = 2 * usize::from(umi_len);
        match mode {
            0 => {}
            1 => {
                let numbers = usize::try_from(c.varint()?).ok().and_then(|n| n.checked_mul(2));
                c.skip_varints(numbers.context("umi.hybrid cell edge count overflow")?)?;
            }
            2 => {
                c.take((classes * width).div_ceil(8))?;
            }
            3 => {
                let flags = c.take(classes.div_ceil(8))?;
                let n_err = (0..classes).filter(|&i| is_flagged(flags, i)).count();
                c.take(((classes - n_err) * width).div_ceil(8))?;
                c.take((n_err * 12).div_ceil(8))?;
            }
            other => bail!("unknown umi.hybrid cell mode tag {other}"),
        }
        Ok(Self { classes, mode, bytes: &raw[start..c.position()] })
    }

    /// `edges` is a buffer.
    fn decode(&self, umi_len: u8, edges: &mut Vec<(u32, u32)>) -> Result<CellUmiData> {
        let (m, width) = (self.classes, 2 * u32::from(umi_len));
        let mut c = Cursor::new(self.bytes);
        Ok(match self.mode {
            0 => CellUmiData::Empty,
            1 => {
                edges.clear();
                let (mut last_u, mut last_v) = (0u32, 0u32);
                for i in 0..c.varint()? {
                    let du = u32::try_from(c.varint()?).context("edge du overflow")?;
                    let u = last_u.checked_add(du).context("edge u overflow")?;
                    let dv = u32::try_from(c.varint()?).context("edge dv overflow")?;
                    let after = if du == 0 && i > 0 { last_v } else { u };
                    let v = after.checked_add(dv).and_then(|v| v.checked_add(1));
                    let v = v.context("edge v overflow")?;
                    if v as usize >= m {
                        bail!("umi.hybrid local edge ({u}, {v}) exceeds cell size {m}");
                    }
                    edges.push((u, v));
                    (last_u, last_v) = (u, v);
                }
                let mut off = vec![0u32; m + 1];
                for &(a, b) in &*edges {
                    off[a as usize + 1] += 1;
                    off[b as usize + 1] += 1;
                }
                for i in 0..m {
                    off[i + 1] += off[i];
                }
                let mut next = off[..m].to_vec();
                let mut nbrs = vec![0u32; off[m] as usize];
                for &(a, b) in &*edges {
                    for (from, to) in [(a, b), (b, a)] {
                        nbrs[next[from as usize] as usize] = to;
                        next[from as usize] += 1;
                    }
                }
                CellUmiData::LocalAdj { off, nbrs }
            }
            2 => {
                let mut umis = BitReader::new(self.bytes);
                CellUmiData::ConcreteUmis((0..m).map(|_| umis.read(width)).collect::<Result<_>>()?)
            }
            _ => {
                let flags = c.take(m.div_ceil(8))?;
                let n_err = (0..m).filter(|&i| is_flagged(flags, i)).count();
                let mut raw = BitReader::new(c.take(((m - n_err) * width as usize).div_ceil(8))?);
                let mut derived = BitReader::new(c.take((n_err * 12).div_ceil(8))?);
                let mut umis = Vec::with_capacity(m);
                for i in 0..m {
                    if !is_flagged(flags, i) {
                        umis.push(raw.read(width)?);
                        continue;
                    }
                    let code = derived.read(12)?;
                    let delta = ((code & 0x3F) + 1) as usize;
                    let pos = (code >> 6) & 0xF;
                    let alt_xor = ((code >> 10) & 0x3) + 1;
                    if delta > i {
                        bail!("umi.hybrid delta {delta} exceeds index {i}");
                    }
                    umis.push(umis[i - delta] ^ (alt_xor << (2 * pos)));
                }
                CellUmiData::ConcreteUmis(umis)
            }
        })
    }
}

fn is_flagged(flags: &[u8], i: usize) -> bool {
    (flags[i >> 3] >> (i & 7)) & 1 != 0
}

/// Decoded per-cell UMI adjacency representation used during replay.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CellUmiData {
    Empty,
    LocalAdj { off: Vec<u32>, nbrs: Vec<u32> },
    ConcreteUmis(Vec<u32>),
}

/// Complete decoded `umi.hybrid` section attached to [`crate::rows::Extracted`].
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct HybridUmiStore {
    pub umi_len: u8,
    pub hamming_d: u8,
    pub edge_scope: UmiEdgeScope,
    pub stats: HybridUmiStats,
    /// Global class id -> per-cell local ordinal (`0..M_c`), in exact genome-major order.
    pub local_id_of_class: Vec<u32>,
    /// Per-cell adjacency or concrete UMI vector, indexed by dense `cell_id`.
    pub cells: Vec<CellUmiData>,
    /// Not known from version 1.
    pub sequences: Option<Sequences>,
}

impl CellUmiData {
    /// Neighbours as pairs `(u, v)` with `u < v`, by `u`. Cells that keep UMIs have none listed.
    fn listed_edges(&self) -> impl Iterator<Item = (u32, u32)> + Clone + '_ {
        let (off, nbrs): (&[u32], &[u32]) = match self {
            Self::LocalAdj { off, nbrs } => (off, nbrs),
            _ => (&[], &[]),
        };
        (0..).zip(off.windows(2)).flat_map(|(u, range)| {
            let peers = &nbrs[range[0] as usize..range[1] as usize];
            peers.iter().filter(move |&&v| v > u).map(move |&v| (u, v))
        })
    }
}

/// Reusable scratch buffers for allocation-free per-`(cell, gene)` collapse in `HybridUmiStore`.
#[derive(Default)]
pub struct HybridCollapseScratch {
    by_local: Vec<(u32, u32)>, // (local_id, rank)
    gene_umis: Vec<u32>,
    gene_edges: Vec<(u32, u32)>,
    pub targets: Vec<u32>,
}

/// Compares UMIs by sequence, see [`HybridUmiStore::sequence_order`].
pub struct SequenceOrder<'a> {
    store: &'a HybridUmiStore,
    /// For cells that list neighbours, the rank of each class in its group.
    ranks: Vec<Vec<u32>>,
}

impl SequenceOrder<'_> {
    /// Classes that are linked compare like their UMIs. Others may compare in any way.
    #[inline]
    pub fn key(&self, cell: u32, class: u32) -> u32 {
        let local = self.store.local_id_of_class[class as usize] as usize;
        match &self.store.cells[cell as usize] {
            CellUmiData::Empty => 0,
            CellUmiData::LocalAdj { .. } => self.ranks[cell as usize][local],
            CellUmiData::ConcreteUmis(umis) => umis[local],
        }
    }
}

impl HybridUmiStore {
    /// Serialize again what [`HybridUmiStore::decode`] read.
    pub fn encode(&self) -> Result<HybridSection> {
        let encoder = HybridEncoder::new(self.umi_len, self.hamming_d, self.edge_scope)?;
        let mut out = CellBlocks::default();
        for data in &self.cells {
            match data {
                CellUmiData::Empty => {
                    out.bytes.push(0);
                    out.close(0, 0, false);
                }
                CellUmiData::LocalAdj { off, .. } => {
                    let mut edges: Vec<_> = data.listed_edges().collect();
                    edges.sort_unstable();
                    encode_local_edges(&edges, &mut out.bytes);
                    out.close(off.len() - 1, edges.len(), false);
                }
                CellUmiData::ConcreteUmis(umis) => {
                    out.bytes.extend_from_slice(&encode_concrete_umis(umis, self.umi_len));
                    out.close(umis.len(), 0, false);
                }
            }
        }
        let mut section = encoder.join(out.iter(), self.sequences.as_ref());
        // Cells without neighbours do not know how many classes they have.
        section.stats.classes_empty = self.stats.classes_empty;
        Ok(section)
    }

    /// For every class a number that orders neighbours, and whatever else is linked to them, like
    /// their UMI sequences. `None` if the archive does not have it.
    pub fn sequence_order(&self) -> Result<Option<SequenceOrder<'_>>> {
        let Some(sequences) = &self.sequences else { return Ok(None) };
        let groups: Vec<_> = self
            .cells
            .par_iter()
            .with_max_len(TASK_CELLS)
            .map(|cell| {
                let CellUmiData::LocalAdj { off, .. } = cell else { return (Vec::new(), 0) };
                let groups = groups(off.len() - 1, cell.listed_edges());
                let bytes = order_bytes(&groups);
                (groups, bytes)
            })
            .collect();
        let mut c = Cursor::new(&sequences.order);
        let orders: Vec<_> = groups.iter().map(|(_, bytes)| c.take(*bytes)).collect::<Result<_>>()?;
        if !c.is_empty() {
            bail!("order of neighbouring UMIs has trailing bytes");
        }
        let ranks = (&self.cells, groups, orders)
            .into_par_iter()
            .with_max_len(TASK_CELLS)
            .map(|(cell, (groups, _), order)| {
                let CellUmiData::LocalAdj { off, .. } = cell else { return Ok(Vec::new()) };
                let mut ranks = vec![0; off.len() - 1];
                decode_order(order, &groups, &mut ranks)?;
                Ok(ranks)
            })
            .collect::<Result<_>>()?;
        Ok(Some(SequenceOrder { store: self, ranks }))
    }

    /// For every class in one of the pairs of [`Self::edges`], the rank of its UMI among all that
    /// the pairs connect it with, by sequence. `None` if the archive does not have it.
    pub fn sequence_ranks(
        &self,
        cell_of_class: &[u32],
        edges: &[(u32, u32)],
    ) -> Result<Option<Vec<u32>>> {
        let Some(order) = self.sequence_order()? else { return Ok(None) };
        let mut ranks = vec![0; cell_of_class.len()];
        let mut groups = groups(ranks.len(), edges.iter().copied());
        for group in groups.chunk_by_mut(|a, b| a.0 == b.0) {
            group.sort_unstable_by_key(|&(_, class)| order.key(cell_of_class[class as usize], class));
            for (rank, &(_, class)) in (0..).zip(&*group) {
                ranks[class as usize] = rank;
            }
        }
        Ok(Some(ranks))
    }

    /// Build a store from what [`Self::edges`] and [`Self::sequence_ranks`] return, in which every
    /// cell lists its pairs.
    pub fn from_edges(
        encoder: HybridEncoder,
        n_cells: usize,
        cell_of_class: &[u32],
        edges: &[(u32, u32)],
        ranks: &[u32],
        homopolymers: Vec<u32>,
    ) -> Result<Self> {
        let mut cell_ranks = vec![Vec::new(); n_cells];
        let mut cell_edges = vec![Vec::new(); n_cells];
        let mut local = Vec::with_capacity(cell_of_class.len());
        for (&cell, &rank) in cell_of_class.iter().zip(ranks) {
            let ranks: &mut Vec<u32> = &mut cell_ranks[cell as usize];
            local.push(ranks.len() as u32);
            ranks.push(rank);
        }
        for &(a, b) in edges {
            let [a_local, b_local] = [a, b].map(|class| local[class as usize]);
            cell_edges[cell_of_class[a as usize] as usize].push((a_local, b_local));
        }
        let mut out = CellBlocks::default();
        for (ranks, edges) in cell_ranks.iter().zip(&cell_edges) {
            if edges.is_empty() {
                out.bytes.push(0);
                out.close(ranks.len(), 0, false);
                continue;
            }
            let groups = groups(ranks.len(), edges.iter().copied());
            for group in groups.chunk_by(|a, b| a.0 == b.0) {
                let mut ranks: Vec<u32> = group.iter().map(|m| ranks[m.1 as usize]).collect();
                ranks.sort_unstable();
                if ranks.windows(2).any(|pair| pair[0] == pair[1]) {
                    bail!("neighbouring UMIs have equal ranks");
                }
            }
            encode_local_edges(edges, &mut out.bytes);
            out.order.extend_from_slice(&encode_order(ranks, &groups));
            out.close(ranks.len(), edges.len(), false);
        }
        let section = encoder.assemble(out.iter(), homopolymers);
        Self::decode(&section.bytes, n_cells, cell_of_class)
    }

    /// Whether the UMI of a class repeats a single base. False if the archive does not tell.
    pub fn is_homopolymer(&self, class: u32) -> bool {
        self.sequences.as_ref().is_some_and(|s| s.homopolymers.binary_search(&class).is_ok())
    }

    /// All neighbours as ascending pairs of archive class ids, which is how other formats keep them.
    pub fn edges(&self, cell_of_class: &[u32]) -> Vec<(u32, u32)> {
        let mut classes: Vec<Vec<u32>> = vec![Vec::new(); self.cells.len()];
        for (class, &cell) in (0..).zip(cell_of_class) {
            classes[cell as usize].push(class);
        }
        let (mut out, mut pairs) = (Vec::new(), Vec::new());
        for (data, classes) in self.cells.iter().zip(&classes) {
            match data {
                CellUmiData::Empty => continue,
                CellUmiData::LocalAdj { .. } => {
                    pairs.clear();
                    pairs.extend(data.listed_edges());
                }
                CellUmiData::ConcreteUmis(umis) => {
                    find_hamming_edges(umis, self.umi_len, self.hamming_d, |_, _| true, &mut pairs)
                }
            }
            out.extend(pairs.iter().map(|&(a, b)| (classes[a as usize], classes[b as usize])));
        }
        out.sort_unstable();
        out
    }

    /// Decode `umi.hybrid` section bytes using `cell_of_class` (from `coc.*`).
    pub fn decode(raw: &[u8], n_cells: usize, cell_of_class: &[u32]) -> Result<Self> {
        let mut c = Cursor::new(raw);
        let version = c.byte()?;
        if !(1..=2).contains(&version) {
            bail!("unsupported umi.hybrid format version {version}");
        }
        let umi_len = c.byte()?;
        if umi_len == 0 || umi_len > 16 {
            bail!("invalid umi.hybrid umi_len {umi_len}");
        }
        let hamming_d = c.byte()?;
        if hamming_d != 1 && hamming_d != 2 {
            bail!("invalid umi.hybrid hamming_d {hamming_d}");
        }
        let edge_scope = UmiEdgeScope::from_byte(c.byte()?)?;
        let header_cells = usize::try_from(c.varint()?).context("umi.hybrid n_cells overflow")?;
        if header_cells != n_cells {
            bail!("umi.hybrid declares {header_cells} cells but archive has {n_cells}");
        }

        let nc = cell_of_class.len();
        let (local_id_of_class, cell_counts) = number_classes(cell_of_class, n_cells)?;
        let encoded: Vec<EncodedCell<'_>> = cell_counts
            .iter()
            .map(|&classes| EncodedCell::read(raw, &mut c, classes as usize, umi_len))
            .collect::<Result<_>>()?;
        let cells: Vec<CellUmiData> = encoded
            .par_iter()
            .with_max_len(TASK_CELLS)
            .map_init(Vec::new, |edges, cell| cell.decode(umi_len, edges))
            .collect::<Result<_>>()?;
        let mut stats = HybridUmiStats {
            umi_len,
            hamming_d,
            edge_scope: edge_scope.as_str().to_string(),
            ..Default::default()
        };
        for (cell, data) in encoded.iter().zip(&cells) {
            let classes = cell.classes as u64;
            match data {
                CellUmiData::Empty => {
                    stats.cells_empty += 1;
                    stats.classes_empty += classes;
                }
                CellUmiData::LocalAdj { nbrs, .. } => {
                    stats.cells_local_edges += 1;
                    stats.classes_local_edges += classes;
                    stats.stored_local_edges += nbrs.len() as u64 / 2;
                }
                CellUmiData::ConcreteUmis(_) => {
                    stats.cells_concrete_raw += u64::from(cell.mode == 2);
                    stats.cells_concrete_delta += u64::from(cell.mode == 3);
                    stats.classes_concrete_umis += classes;
                }
            }
        }
        let sequences = if version == 2 {
            let len = usize::try_from(c.varint()?).context("umi.hybrid order is too long")?;
            let order = c.take(len)?.to_vec();
            let (mut homopolymers, mut next) = (Vec::new(), 0u64);
            for _ in 0..c.varint()? {
                let class = next.saturating_add(c.varint()?);
                if class >= nc as u64 {
                    bail!("umi.hybrid homopolymer names a missing UMI class");
                }
                if homopolymers.last().is_some_and(|&last| class <= last as u64) {
                    bail!("umi.hybrid homopolymers are not in ascending order");
                }
                homopolymers.push(class as u32);
                next = class;
            }
            Some(Sequences { order, homopolymers })
        } else {
            None
        };
        if !c.is_empty() {
            bail!(
                "umi.hybrid section has {} trailing bytes",
                raw.len() - c.position()
            );
        }

        Ok(Self {
            umi_len,
            hamming_d,
            edge_scope,
            stats,
            local_id_of_class,
            cells,
            sequences,
        })
    }

    /// Find the class that each class of one gene is corrected to: its neighbour with the most
    /// reads. `order` lists classes and read counts by decreasing count, then class. For each
    /// entry `scratch.targets` receives the rank of its target, or its own rank.
    pub fn targets(&self, cell: u32, order: &[(u32, u32)], scratch: &mut HybridCollapseScratch) {
        let HybridCollapseScratch { by_local, gene_umis, gene_edges, targets } = scratch;
        let local = |entry: &(u32, u32)| self.local_id_of_class[entry.0 as usize];
        targets.clear();
        targets.extend(0..order.len() as u32);
        match &self.cells[cell as usize] {
            CellUmiData::Empty => {}
            CellUmiData::LocalAdj { off, nbrs } => {
                by_local.clear();
                by_local.extend(order.iter().map(local).zip(0..));
                by_local.sort_unstable();
                for (target, entry) in targets.iter_mut().zip(order) {
                    let class = local(entry) as usize;
                    for neighbour in &nbrs[off[class] as usize..off[class + 1] as usize] {
                        if let Ok(at) = by_local.binary_search_by_key(neighbour, |l| l.0) {
                            *target = by_local[at].1.min(*target);
                        }
                    }
                }
            }
            CellUmiData::ConcreteUmis(umis) => {
                gene_umis.clear();
                gene_umis.extend(order.iter().map(|entry| umis[local(entry) as usize]));
                if order.len() <= 64 {
                    for (rank, target) in targets.iter_mut().enumerate() {
                        let near = |&umi: &u32| {
                            hamming_2bit(umi, gene_umis[rank]) <= u32::from(self.hamming_d)
                        };
                        if let Some(first) = gene_umis[..rank].iter().position(near) {
                            *target = first as u32;
                        }
                    }
                } else {
                    let all = |_, _| true;
                    find_hamming_edges(gene_umis, self.umi_len, self.hamming_d, all, gene_edges);
                    // The first of a pair always ranks higher.
                    for &(first, second) in gene_edges.iter() {
                        let target = &mut targets[second as usize];
                        *target = first.min(*target);
                    }
                }
            }
        }
    }
}

/// Follow corrections to their end. Every rank names the one it is corrected to, which is never a
/// later one. Returns how many are not corrected.
pub fn follow(targets: &mut [u32]) -> u32 {
    let mut roots = 0;
    for rank in 0..targets.len() {
        let target = targets[rank] as usize;
        roots += u32::from(target == rank);
        targets[rank] = targets[target];
    }
    roots
}

#[cfg(test)]
mod tests {
    use super::*;
    use smallvec::{smallvec, SmallVec};

    struct Lcg(u64);
    impl Lcg {
        fn next_u32(&mut self) -> u32 {
            self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            (self.0 >> 32) as u32
        }
    }

    fn random_unique_umis(rng: &mut Lcg, len: u8, n_true: usize, n_err: usize) -> Vec<u32> {
        let mask = if 2 * len as u32 >= 32 {
            u32::MAX
        } else {
            (1u32 << (2 * len as u32)) - 1
        };
        let mut set = rustc_hash::FxHashSet::default();
        let mut out = Vec::with_capacity(n_true + n_err);
        while out.len() < n_true {
            let u = rng.next_u32() & mask;
            if set.insert(u) {
                out.push(u);
            }
        }
        let mut attempts = 0;
        while out.len() < n_true + n_err && attempts < n_err * 20 + 100 {
            attempts += 1;
            let parent = out[(rng.next_u32() as usize) % out.len()];
            let pos = (rng.next_u32() % (len as u32)) * 2;
            let alt = (rng.next_u32() % 3) + 1;
            let child = parent ^ (alt << pos);
            if set.insert(child) {
                out.push(child);
            }
        }
        out
    }

    /// Encode classes given in genome-major order.
    fn section(
        encoder: HybridEncoder,
        n_cells: u32,
        cells: &[u32],
        umis: &[u32],
        chroms: &[SmallVec<[u32; 4]>],
    ) -> HybridSection {
        let mut blocks = CellBlocks::default();
        for cell in 0..n_cells {
            let mine = || (0..cells.len()).filter(|&i| cells[i] == cell);
            let umis: Vec<u32> = mine().map(|i| umis[i]).collect();
            let chroms: Vec<_> = mine().filter_map(|i| chroms.get(i).cloned()).collect();
            let share = |a, b| has_shared_chrom(&chroms[a as usize], &chroms[b as usize]);
            encoder.cell(&umis, share, &mut blocks);
        }
        let homopolymers = (0..umis.len() as u32)
            .filter(|&class| is_homopolymer(umis[class as usize], encoder.umi_len))
            .collect();
        encoder.assemble(blocks.iter(), homopolymers)
    }

    fn brute_force_edges(umis: &[u32], d: u8) -> Vec<(u32, u32)> {
        let mut out = Vec::new();
        for i in 0..umis.len() {
            for j in (i + 1)..umis.len() {
                if hamming_2bit(umis[i], umis[j]) <= d as u32 {
                    out.push((i as u32, j as u32));
                }
            }
        }
        out
    }

    #[test]
    fn pigeonhole_matches_bruteforce_across_lengths_and_radii() {
        let mut rng = Lcg(0x1234_5678_9abc_def0);
        let mut got = Vec::new();
        for &len in &[2u8, 3, 4, 5, 8, 9, 10, 12, 14, 15, 16] {
            for &d in &[1u8, 2] {
                for &(n_true, n_err) in &[(10, 3), (80, 15), (250, 40)] {
                    let cap = (1usize << (2 * (len.min(10) as usize))).min(n_true);
                    let umis = random_unique_umis(&mut rng, len, cap, n_err.min(cap / 2));
                    find_hamming_edges(&umis, len, d, |_, _| true, &mut got);
                    let expected = brute_force_edges(&umis, d);
                    assert_eq!(got, expected, "mismatch for len={len}, d={d}, m={}", umis.len());
                }
            }
        }
    }

    #[test]
    fn hybrid_store_roundtrips_and_matches_bruteforce_collapse_across_all_modes() {
        let mut rng = Lcg(0xdead_beef_cafe_babe);
        // Cell 0: empty (1 UMI); Cell 1: sparse (LocalEdges); Cell 2: saturated L=8 (ConcreteUmis)
        let c0 = vec![0u32];
        let c1 = random_unique_umis(&mut rng, 8, 25, 5);
        let c2 = random_unique_umis(&mut rng, 8, 5000, 300);
        let mut cell_of_class = Vec::new();
        let mut umi_of_class = Vec::new();
        for (cid, vec) in [c0, c1, c2].iter().enumerate() {
            for &u in vec {
                cell_of_class.push(cid as u32);
                umi_of_class.push(u);
            }
        }
        for &d in &[1u8, 2] {
            let encoder = HybridEncoder::new(8, d, UmiEdgeScope::All).unwrap();
            let built = section(encoder, 3, &cell_of_class, &umi_of_class, &[]);
            let decoded = HybridUmiStore::decode(&built.bytes, 3, &cell_of_class).unwrap();
            assert_eq!(decoded.encode().unwrap().bytes, built.bytes);
            let mut expected_stats = built.stats.clone();
            expected_stats.short_circuited_cells = 0; // ingest-only telemetry
            assert_eq!(expected_stats, decoded.stats);
            assert_eq!(built.stats.short_circuited_cells, u64::from(d == 2));
            // Cell 2 (1320 L=8 UMIs) must switch to ConcreteUmis under All edges!
            assert!(matches!(decoded.cells[2], CellUmiData::ConcreteUmis(_)));

            let mut pairs = brute_force_edges(&umi_of_class, d);
            pairs.retain(|&(a, b)| cell_of_class[a as usize] == cell_of_class[b as usize]);
            assert_eq!(decoded.edges(&cell_of_class), pairs);

            // Verify exact gene-group collapse equivalence against brute-force global edges on cell 1 & cell 2
            let mut scratch = HybridCollapseScratch::default();
            for cid in 0..3u32 {
                let globals: Vec<u32> = (0..cell_of_class.len() as u32)
                    .filter(|&cls| cell_of_class[cls as usize] == cid)
                    .collect();
                let sub_len = globals.len().min(90);
                let mut order: Vec<(u32, u32)> = globals[..sub_len]
                    .iter()
                    .enumerate()
                    .map(|(i, &cls)| (cls, ((i * 7) % 5 + 1) as u32))
                    .collect();
                order.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));

                decoded.targets(cid, &order, &mut scratch);
                let roots_hyb = follow(&mut scratch.targets);
                let canon_hyb = scratch.targets.clone();

                // Reference brute-force collapse directly on concrete UMI values
                let mut canon_ref = vec![0u32; order.len()];
                let mut roots_ref = 0u32;
                for idx in 0..order.len() {
                    let ui = umi_of_class[order[idx].0 as usize];
                    let mut tgt = None;
                    for r in 0..idx {
                        let ur = umi_of_class[order[r].0 as usize];
                        if hamming_2bit(ur, ui) <= d as u32 {
                            tgt = Some(r);
                            break;
                        }
                    }
                    match tgt {
                        Some(r) => canon_ref[idx] = canon_ref[r],
                        None => {
                            canon_ref[idx] = idx as u32;
                            roots_ref += 1;
                        }
                    }
                }
                assert_eq!(roots_hyb, roots_ref, "roots mismatch cell={cid} d={d}");
                assert_eq!(canon_hyb, canon_ref, "canon mismatch cell={cid} d={d}");
            }
        }
    }

    #[test]
    fn classes_are_numbered_in_order_by_any_number_of_threads() {
        let mut rng = Lcg(7);
        for (n, n_cells) in [(0, 0), (0, 3), (1, 1), (5, 40), (1000, 7), (5000, 1)] {
            let cells: Vec<u32> = (0..n).map(|_| rng.next_u32() % n_cells as u32).collect();
            let mut counts = vec![0; n_cells];
            let expected: Vec<u32> = cells
                .iter()
                .map(|&cell| {
                    counts[cell as usize] += 1;
                    counts[cell as usize] - 1
                })
                .collect();
            for threads in [1, 3, 16] {
                let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
                let numbered = pool.install(|| number_classes(&cells, n_cells)).unwrap();
                assert_eq!(numbered, (expected.clone(), counts.clone()));
            }
        }
        assert!(number_classes(&[0, 2], 2).is_err());
    }

    #[test]
    fn neighbours_compare_like_their_sequences() {
        let mut rng = Lcg(0x0123_4567_89ab_cdef);
        for (len, d) in [(6, 1), (6, 2), (8, 1), (12, 1), (16, 1)] {
            let (mut cells, mut umis) = (Vec::new(), Vec::new());
            for (cell, n) in (0..).zip([1, 2, 40, 300]) {
                let mut mine = random_unique_umis(&mut rng, len, n, n / 2);
                for base in 0..4 {
                    let repeated = (0..len).fold(0, |umi, _| umi << 2 | base);
                    if !mine.contains(&repeated) {
                        mine.push(repeated);
                    }
                }
                cells.resize(cells.len() + mine.len(), cell);
                umis.extend(mine);
            }
            let encoder = HybridEncoder::new(len, d, UmiEdgeScope::All).unwrap();
            let built = section(encoder, 4, &cells, &umis, &[]);
            assert_eq!(built.encoding(), "cell-hybrid-v2");
            let store = HybridUmiStore::decode(&built.bytes, 4, &cells).unwrap();
            let order = store.sequence_order().unwrap().unwrap();
            let unpacked = |class: usize| evidence_io::umi::unpack(umis[class], len as usize);
            for class in 0..umis.len() {
                let mut bases = unpacked(class);
                bases.dedup();
                assert_eq!(store.is_homopolymer(class as u32), bases.len() == 1);
            }
            // Any two members of a group must compare correctly, not only direct neighbours.
            let mut linked = 0;
            for group in groups(umis.len(), store.edges(&cells).into_iter())
                .chunk_by(|a, b| a.0 == b.0)
            {
                for &(_, a) in group {
                    for &(_, b) in group {
                        let cell = cells[a as usize];
                        assert_eq!(cell, cells[b as usize]);
                        assert_eq!(
                            order.key(cell, a).cmp(&order.key(cell, b)),
                            unpacked(a as usize).cmp(&unpacked(b as usize)),
                        );
                        linked += 1;
                    }
                }
            }
            assert!(linked > 100);

            // Version 1 keeps none of this and is written again as it was.
            let blocks = |cells: &[CellUmiData]| {
                HybridUmiStore { cells: cells.to_vec(), sequences: None, ..store.clone() }
                    .encode()
                    .unwrap()
            };
            let old = blocks(&store.cells);
            assert_eq!(old.encoding(), "cell-hybrid-v1");
            let read = HybridUmiStore::decode(&old.bytes, 4, &cells).unwrap();
            assert!(read.sequence_order().unwrap().is_none());
            assert_eq!(read.encode().unwrap().bytes, old.bytes);
            assert_eq!(read.cells, store.cells);
            // Bits that are missing or left over are noticed.
            for change in [-1i32, 1] {
                let mut broken = store.clone();
                let bits = &mut broken.sequences.as_mut().unwrap().order;
                bits.resize((bits.len() as i32 + change) as usize, 0);
                assert!(broken.sequence_order().is_err());
            }
        }
    }

    #[test]
    fn non_monotonicity_path_and_cross_chrom_paralog_preservation() {
        // Canonical 3-vertex Hamming-1 path: u = AAAAAAAA (0), v = AAAAAAAT (3), w = AAAAAATT (15)
        let u = evidence_io::umi::pack(b"AAAAAAAA").unwrap();
        let v = evidence_io::umi::pack(b"AAAAAAAT").unwrap();
        let w = evidence_io::umi::pack(b"AAAAAATT").unwrap();
        assert_eq!(hamming_2bit(u, v), 1);
        assert_eq!(hamming_2bit(v, w), 1);
        assert_eq!(hamming_2bit(u, w), 2);

        // Cross-chrom paralog check: u maps to {chr1, chr7}, v maps to {chr7}, w maps to {chr7},
        // and unrelated z maps to {chr2} (1MM from u!). Under SameChrom:
        // (u, v) MUST be kept (shared chr7), (v, w) kept, (u, z) pruned (disjoint chroms).
        let z = evidence_io::umi::pack(b"AAAAAAAC").unwrap();
        let cell_of_class = [0u32, 0, 0, 0];
        let umi_of_class = [u, v, w, z];
        let chroms: Vec<SmallVec<[u32; 4]>> = vec![
            smallvec![0, 6], // u: chr1 + chr7 paralog
            smallvec![6],    // v: chr7
            smallvec![6],    // w: chr7
            smallvec![1],    // z: chr2 (disjoint!)
        ];
        let encoder = HybridEncoder::new(8, 1, UmiEdgeScope::SameChrom).unwrap();
        let built = section(encoder, 1, &cell_of_class, &umi_of_class, &chroms);
        let decoded = HybridUmiStore::decode(&built.bytes, 1, &cell_of_class).unwrap();
        assert_eq!(decoded.stats.stored_local_edges, 2); // (u, v) and (v, w); (u, z) pruned!

        // Non-monotonicity check on (u, v, w) = classes (0, 1, 2):
        // Case A: counts (2, 4, 2) -> v(4) absorbs both u(2) and w(2) => 1 molecule!
        let mut scratch = HybridCollapseScratch::default();
        let mut order_a = vec![(0u32, 2u32), (1, 4), (2, 2)];
        order_a.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        decoded.targets(0, &order_a, &mut scratch);
        assert_eq!(follow(&mut scratch.targets), 1);

        // Case B: counts (4, 2, 4) -> u(4) absorbs v(2), leaving w(4) separate => 2 molecules!
        let mut order_b = vec![(0u32, 4u32), (1, 2), (2, 4)];
        order_b.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        decoded.targets(0, &order_b, &mut scratch);
        assert_eq!(follow(&mut scratch.targets), 2);
    }
}
