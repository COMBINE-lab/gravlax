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

use anyhow::{bail, Context, Result};
use evidence_io::archive::put_varint;
use evidence_io::format::Cursor;
use rayon::prelude::*;
use smallvec::SmallVec;

pub const SECTION: &str = "umi.hybrid";
pub const ENCODING_ID: &str = "cell-hybrid-v1";
const FORMAT_VERSION: u8 = 1;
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

/// Exact `(d+1)`-part pigeonhole Hamming-`<=d` pair finder for unique packed 2-bit UMIs (`L <= 16`).
/// Emits sorted unique undirected pairs `(i, j)` with `0 <= i < j < umis.len()` and `keep(i, j)`.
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
    let m = umis.len();
    if m <= 1 || d == 0 {
        return;
    }
    let d_u32 = d as u32;
    if m <= 64 || (d == 1 && umi_len <= 1) || (d == 2 && umi_len <= 2) {
        for i in 0..m {
            let ui = umis[i];
            for j in (i + 1)..m {
                if hamming_2bit(ui, umis[j]) <= d_u32 && keep(i as u32, j as u32) {
                    out.push((i as u32, j as u32));
                }
            }
        }
        return;
    }

    let mut work: Vec<(u32, u32, u32)> = Vec::with_capacity(m); // (key, umi, idx)

    if d == 1 {
        let lo_bases = (umi_len / 2).max(1) as u32;
        let hi_shift = 2 * lo_bases;
        let lo_mask = (1u32 << hi_shift) - 1;

        // Pass 0: match on low half (differences only in high half)
        work.clear();
        for (idx, &u) in umis.iter().enumerate() {
            work.push((u & lo_mask, u, idx as u32));
        }
        work.sort_unstable_by_key(|&(k, _, idx)| (k, idx));
        let mut s = 0;
        while s < m {
            let k = work[s].0;
            let mut e = s + 1;
            while e < m && work[e].0 == k {
                e += 1;
            }
            for i in s..e {
                let (_, ui, id_i) = work[i];
                for j in (i + 1)..e {
                    let (_, uj, id_j) = work[j];
                    if hamming_2bit(ui, uj) == 1 {
                        let (a, b) = if id_i < id_j { (id_i, id_j) } else { (id_j, id_i) };
                        if keep(a, b) {
                            out.push((a, b));
                        }
                    }
                }
            }
            s = e;
        }

        // Pass 1: match on high half (differences only in low half; disjoint from Pass 0)
        work.clear();
        for (idx, &u) in umis.iter().enumerate() {
            work.push((u >> hi_shift, u, idx as u32));
        }
        work.sort_unstable_by_key(|&(k, _, idx)| (k, idx));
        let mut s = 0;
        while s < m {
            let k = work[s].0;
            let mut e = s + 1;
            while e < m && work[e].0 == k {
                e += 1;
            }
            for i in s..e {
                let (_, ui, id_i) = work[i];
                for j in (i + 1)..e {
                    let (_, uj, id_j) = work[j];
                    if hamming_2bit(ui, uj) == 1 {
                        let (a, b) = if id_i < id_j { (id_i, id_j) } else { (id_j, id_i) };
                        if keep(a, b) {
                            out.push((a, b));
                        }
                    }
                }
            }
            s = e;
        }
    } else {
        // d == 2: 3-part pigeonhole split; emit in pass p only if no earlier chunk q < p matched.
        let l = umi_len as u32;
        let b0 = l / 3;
        let b1 = (l - b0) / 2;
        let b2 = l - b0 - b1;
        let shifts = [0u32, 2 * b0, 2 * (b0 + b1)];
        let masks = [
            (1u32 << (2 * b0)) - 1,
            (1u32 << (2 * b1)) - 1,
            if 2 * b2 >= 32 {
                u32::MAX
            } else {
                (1u32 << (2 * b2)) - 1
            },
        ];
        let chunk = |u: u32, p: usize| (u >> shifts[p]) & masks[p];

        for p in 0..3 {
            work.clear();
            for (idx, &u) in umis.iter().enumerate() {
                work.push((chunk(u, p), u, idx as u32));
            }
            work.sort_unstable_by_key(|&(k, _, idx)| (k, idx));
            let mut s = 0;
            while s < m {
                let k = work[s].0;
                let mut e = s + 1;
                while e < m && work[e].0 == k {
                    e += 1;
                }
                for i in s..e {
                    let (_, ui, id_i) = work[i];
                    for j in (i + 1)..e {
                        let (_, uj, id_j) = work[j];
                        if hamming_2bit(ui, uj) <= 2 {
                            let mut dup = false;
                            for q in 0..p {
                                if chunk(ui, q) == chunk(uj, q) {
                                    dup = true;
                                    break;
                                }
                            }
                            if !dup {
                                let (a, b) =
                                    if id_i < id_j { (id_i, id_j) } else { (id_j, id_i) };
                                if keep(a, b) {
                                    out.push((a, b));
                                }
                            }
                        }
                    }
                }
                s = e;
            }
        }
    }

    out.sort_unstable();
}

#[inline]
fn has_shared_chrom(a: &[u32], b: &[u32]) -> bool {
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
    out.clear();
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

/// Telemetry summarizing per-cell adaptive mode choices inside a `cell-hybrid-v1` UMI section.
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

/// Decoded per-cell UMI adjacency representation used during replay.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CellUmiData {
    Empty,
    LocalAdj { off: Vec<u32>, nbrs: Vec<u32> },
    ConcreteUmis(Vec<u32>),
}

/// Complete decoded `cell-hybrid-v1` store attached to [`crate::rows::Extracted`].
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
    /// Exact serialized bytes of the `umi.hybrid` section (populated at ingest so
    /// `write_archive_sections` writes the exact adaptive bytes without recomputing).
    pub encoded_bytes: Option<Vec<u8>>,
}

/// Reusable scratch buffers for allocation-free per-`(cell, gene)` collapse in `HybridUmiStore`.
#[derive(Default)]
pub struct HybridCollapseScratch {
    by_local: Vec<(u32, u32)>, // (local_id, rank)
    gene_umis: Vec<u32>,
    gene_edges: Vec<(u32, u32)>,
    min_earlier: Vec<u32>,
    pub canon: Vec<u32>,
}

impl HybridUmiStore {
    /// Build a `HybridUmiStore` (both encoded bytes for archiving and live decoded state for
    /// immediate `--from-bam` replay!) from per-class packed UMIs, `cell_of_class`, and
    /// per-class all-placement chromosome sets.
    pub fn build(
        n_cells: usize,
        umi_len: u8,
        hamming_d: u8,
        edge_scope: UmiEdgeScope,
        cell_of_class: &[u32],
        umi_of_class: &[u32],
        all_chroms_of_class: Option<&[SmallVec<[u32; 4]>]>,
    ) -> Result<Self> {
        if umi_len == 0 || umi_len > 16 {
            bail!("cell-hybrid UMI codec requires umi_len in 1..=16, got {umi_len}");
        }
        if hamming_d != 1 && hamming_d != 2 {
            bail!("cell-hybrid UMI codec supports hamming_d in {{1, 2}}, got {hamming_d}");
        }
        if edge_scope == UmiEdgeScope::SameChrom && all_chroms_of_class.is_none() {
            bail!("same-chrom edge scope requires per-class chromosome sets");
        }
        let nc = cell_of_class.len();
        if umi_of_class.len() != nc {
            bail!("umi_of_class length disagrees with cell_of_class length");
        }

        // 1. Group global classes per cell in exact genome-major order (0 bits mapping cost!)
        let mut cell_counts = vec![0u32; n_cells];
        let mut local_id_of_class = vec![0u32; nc];
        for cls in 0..nc {
            let c = cell_of_class[cls] as usize;
            local_id_of_class[cls] = cell_counts[c];
            cell_counts[c] += 1;
        }
        let mut cell_offsets = vec![0usize; n_cells + 1];
        for c in 0..n_cells {
            cell_offsets[c + 1] = cell_offsets[c] + cell_counts[c] as usize;
        }
        let mut cell_umis_flat = vec![0u32; nc];
        let mut cell_globals_flat = vec![0u32; nc];
        let mut cur = cell_offsets[..n_cells].to_vec();
        for cls in 0..nc {
            let c = cell_of_class[cls] as usize;
            let pos = cur[c];
            cell_umis_flat[pos] = umi_of_class[cls];
            cell_globals_flat[pos] = cls as u32;
            cur[c] += 1;
        }
        drop(cur);

        let universe = 4.0f64.powi(umi_len as i32);
        let ball = hamming_ball_size(umi_len, hamming_d);
        let scope_factor = match edge_scope {
            UmiEdgeScope::All => 1.0,
            UmiEdgeScope::SameChrom => 0.15,
        };

        // 2. Parallel per-cell adaptive encoding
        struct CellResult {
            bytes: Vec<u8>,
            data: CellUmiData,
            mode: u8,
            n_edges: u64,
            n_classes: u64,
            short_circuited: bool,
        }

        let per_cell: Vec<CellResult> = (0..n_cells)
            .into_par_iter()
            .map(|c| {
                let lo = cell_offsets[c];
                let hi = cell_offsets[c + 1];
                let m = hi - lo;
                let umis = &cell_umis_flat[lo..hi];
                let globals = &cell_globals_flat[lo..hi];

                if m <= 1 {
                    return CellResult {
                        bytes: vec![0u8],
                        data: CellUmiData::Empty,
                        mode: 0,
                        n_edges: 0,
                        n_classes: m as u64,
                        short_circuited: false,
                    };
                }

                // Analytical super-critical short-circuit: skip graph construction when dense
                // birthday collisions clearly overwhelm concrete 2L-bit UMI storage.
                let raw_bytes = (m * 2 * umi_len as usize).div_ceil(8);
                let e_est = ((m as f64) * ((m - 1) as f64) * 0.5) * (ball / universe) * scope_factor;
                if e_est > 2.5 * (raw_bytes as f64) {
                    let mut raw_buf = Vec::new();
                    let mut delta_buf = Vec::new();
                    encode_concrete_umis_raw(umis, umi_len, &mut raw_buf);
                    encode_concrete_umis_delta(umis, umi_len, &mut delta_buf);
                    let (bytes, mode) = if delta_buf.len() < raw_buf.len() {
                        (delta_buf, 3u8)
                    } else {
                        (raw_buf, 2u8)
                    };
                    return CellResult {
                        bytes,
                        data: CellUmiData::ConcreteUmis(umis.to_vec()),
                        mode,
                        n_edges: 0,
                        n_classes: m as u64,
                        short_circuited: true,
                    };
                }

                let mut edges = Vec::new();
                match (edge_scope, all_chroms_of_class) {
                    (UmiEdgeScope::SameChrom, Some(chroms)) => {
                        find_hamming_edges(
                            umis,
                            umi_len,
                            hamming_d,
                            |a, b| {
                                has_shared_chrom(
                                    &chroms[globals[a as usize] as usize],
                                    &chroms[globals[b as usize] as usize],
                                )
                            },
                            &mut edges,
                        );
                    }
                    _ => {
                        find_hamming_edges(umis, umi_len, hamming_d, |_, _| true, &mut edges);
                    }
                }

                if edges.is_empty() {
                    return CellResult {
                        bytes: vec![0u8],
                        data: CellUmiData::Empty,
                        mode: 0,
                        n_edges: 0,
                        n_classes: m as u64,
                        short_circuited: false,
                    };
                }

                let mut graph_buf = Vec::new();
                encode_local_edges(&edges, &mut graph_buf);

                // Only spend time encoding ConcreteUmis candidates if graph_buf could lose to raw_bytes.
                if graph_buf.len() * 82 > raw_bytes * 90 {
                    let mut raw_buf = Vec::new();
                    let mut delta_buf = Vec::new();
                    encode_concrete_umis_raw(umis, umi_len, &mut raw_buf);
                    encode_concrete_umis_delta(umis, umi_len, &mut delta_buf);
                    let (umi_buf, umi_mode) = if delta_buf.len() < raw_buf.len() {
                        (delta_buf, 3u8)
                    } else {
                        (raw_buf, 2u8)
                    };
                    // Local edge varints compress ~0.82x under zstd-19 vs ~0.98x for packed UMIs.
                    if umi_buf.len() * 98 < graph_buf.len() * 82 {
                        return CellResult {
                            bytes: umi_buf,
                            data: CellUmiData::ConcreteUmis(umis.to_vec()),
                            mode: umi_mode,
                            n_edges: 0,
                            n_classes: m as u64,
                            short_circuited: false,
                        };
                    }
                }

                // Keep LocalEdges and build compact per-cell CSR for immediate replay.
                let mut off = vec![0u32; m + 1];
                for &(a, b) in &edges {
                    off[a as usize + 1] += 1;
                    off[b as usize + 1] += 1;
                }
                for i in 0..m {
                    off[i + 1] += off[i];
                }
                let mut cpos = off[..m].to_vec();
                let mut nbrs = vec![0u32; *off.last().unwrap() as usize];
                for &(a, b) in &edges {
                    nbrs[cpos[a as usize] as usize] = b;
                    cpos[a as usize] += 1;
                    nbrs[cpos[b as usize] as usize] = a;
                    cpos[b as usize] += 1;
                }
                CellResult {
                    bytes: graph_buf,
                    data: CellUmiData::LocalAdj { off, nbrs },
                    mode: 1,
                    n_edges: edges.len() as u64,
                    n_classes: m as u64,
                    short_circuited: false,
                }
            })
            .collect();

        // 3. Assemble serialized `umi.hybrid` section + telemetry
        let total_payload: usize = per_cell.iter().map(|r| r.bytes.len()).sum();
        let mut encoded = Vec::with_capacity(total_payload + 16);
        encoded.push(FORMAT_VERSION);
        encoded.push(umi_len);
        encoded.push(hamming_d);
        encoded.push(edge_scope as u8);
        put_varint(&mut encoded, n_cells as u64);

        let mut stats = HybridUmiStats {
            umi_len,
            hamming_d,
            edge_scope: edge_scope.as_str().to_string(),
            ..Default::default()
        };
        let mut cells = Vec::with_capacity(n_cells);
        for r in per_cell {
            encoded.extend_from_slice(&r.bytes);
            cells.push(r.data);
            if r.short_circuited {
                stats.short_circuited_cells += 1;
            }
            match r.mode {
                0 => {
                    stats.cells_empty += 1;
                    stats.classes_empty += r.n_classes;
                }
                1 => {
                    stats.cells_local_edges += 1;
                    stats.classes_local_edges += r.n_classes;
                    stats.stored_local_edges += r.n_edges;
                }
                2 => {
                    stats.cells_concrete_raw += 1;
                    stats.classes_concrete_umis += r.n_classes;
                }
                3 => {
                    stats.cells_concrete_delta += 1;
                    stats.classes_concrete_umis += r.n_classes;
                }
                _ => unreachable!(),
            }
        }

        Ok(Self {
            umi_len,
            hamming_d,
            edge_scope,
            stats,
            local_id_of_class,
            cells,
            encoded_bytes: Some(encoded),
        })
    }

    /// Decode `umi.hybrid` section bytes using `cell_of_class` (from `coc.*`).
    pub fn decode(raw: &[u8], n_cells: usize, cell_of_class: &[u32]) -> Result<Self> {
        let mut c = Cursor::new(raw);
        let version = c.byte()?;
        if version != FORMAT_VERSION {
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
        let mut cell_counts = vec![0u32; n_cells];
        let mut local_id_of_class = vec![0u32; nc];
        for cls in 0..nc {
            let cell = cell_of_class[cls] as usize;
            if cell >= n_cells {
                bail!("cell_of_class[{cls}] = {cell} >= {n_cells}");
            }
            local_id_of_class[cls] = cell_counts[cell];
            cell_counts[cell] += 1;
        }

        let width = 2 * umi_len as u32;
        let mut stats = HybridUmiStats {
            umi_len,
            hamming_d,
            edge_scope: edge_scope.as_str().to_string(),
            ..Default::default()
        };
        let mut cells = Vec::with_capacity(n_cells);
        let mut edge_scratch: Vec<(u32, u32)> = Vec::new();

        for cell in 0..n_cells {
            let m = cell_counts[cell] as usize;
            let mode = c.byte()?;
            match mode {
                0 => {
                    stats.cells_empty += 1;
                    stats.classes_empty += m as u64;
                    cells.push(CellUmiData::Empty);
                }
                1 => {
                    let n_edges =
                        usize::try_from(c.varint()?).context("umi.hybrid cell edge count overflow")?;
                    edge_scratch.clear();
                    edge_scratch.reserve(n_edges);
                    let mut last_u = 0u32;
                    let mut last_v = 0u32;
                    for i in 0..n_edges {
                        let du = u32::try_from(c.varint()?).context("edge du overflow")?;
                        let u = last_u.checked_add(du).context("edge u overflow")?;
                        let dv = u32::try_from(c.varint()?).context("edge dv overflow")?;
                        let v = if du == 0 && i > 0 {
                            last_v
                                .checked_add(dv)
                                .and_then(|x| x.checked_add(1))
                                .context("edge v overflow")?
                        } else {
                            u.checked_add(dv)
                                .and_then(|x| x.checked_add(1))
                                .context("edge v overflow")?
                        };
                        if (v as usize) >= m {
                            bail!("umi.hybrid local edge ({u}, {v}) exceeds cell size {m}");
                        }
                        edge_scratch.push((u, v));
                        last_u = u;
                        last_v = v;
                    }
                    let mut off = vec![0u32; m + 1];
                    for &(a, b) in &edge_scratch {
                        off[a as usize + 1] += 1;
                        off[b as usize + 1] += 1;
                    }
                    for i in 0..m {
                        off[i + 1] += off[i];
                    }
                    let mut cpos = off[..m].to_vec();
                    let mut nbrs = vec![0u32; *off.last().unwrap() as usize];
                    for &(a, b) in &edge_scratch {
                        nbrs[cpos[a as usize] as usize] = b;
                        cpos[a as usize] += 1;
                        nbrs[cpos[b as usize] as usize] = a;
                        cpos[b as usize] += 1;
                    }
                    stats.cells_local_edges += 1;
                    stats.classes_local_edges += m as u64;
                    stats.stored_local_edges += n_edges as u64;
                    cells.push(CellUmiData::LocalAdj { off, nbrs });
                }
                2 => {
                    let n_bytes = (m * width as usize).div_ceil(8);
                    let slice = c.take(n_bytes)?;
                    let mut br = BitReader::new(slice);
                    let mut umis = Vec::with_capacity(m);
                    for _ in 0..m {
                        umis.push(br.read(width)?);
                    }
                    stats.cells_concrete_raw += 1;
                    stats.classes_concrete_umis += m as u64;
                    cells.push(CellUmiData::ConcreteUmis(umis));
                }
                3 => {
                    let flag_bytes = m.div_ceil(8);
                    let flags = c.take(flag_bytes)?;
                    let mut n_err = 0usize;
                    for i in 0..m {
                        if (flags[i >> 3] >> (i & 7)) & 1 != 0 {
                            n_err += 1;
                        }
                    }
                    let n_raw = m - n_err;
                    let raw_bytes = (n_raw * width as usize).div_ceil(8);
                    let err_bytes = (n_err * 12).div_ceil(8);
                    let raw_slice = c.take(raw_bytes)?;
                    let err_slice = c.take(err_bytes)?;
                    let mut raw_br = BitReader::new(raw_slice);
                    let mut err_br = BitReader::new(err_slice);
                    let mut umis = Vec::with_capacity(m);
                    for i in 0..m {
                        if (flags[i >> 3] >> (i & 7)) & 1 != 0 {
                            let code = err_br.read(12)?;
                            let delta = ((code & 0x3F) + 1) as usize;
                            let pos = (code >> 6) & 0xF;
                            let alt_xor = ((code >> 10) & 0x3) + 1;
                            if delta > i {
                                bail!("umi.hybrid delta {delta} exceeds index {i}");
                            }
                            let parent = umis[i - delta];
                            umis.push(parent ^ (alt_xor << (2 * pos)));
                        } else {
                            umis.push(raw_br.read(width)?);
                        }
                    }
                    stats.cells_concrete_delta += 1;
                    stats.classes_concrete_umis += m as u64;
                    cells.push(CellUmiData::ConcreteUmis(umis));
                }
                other => bail!("unknown umi.hybrid cell mode tag {other}"),
            }
        }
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
            encoded_bytes: None,
        })
    }

    /// Collapse one `(cell, gene)` group `order: &[(global_cls, read_count)]` (already sorted by
    /// `(Reverse(read_count), global_cls)`), writing each item's canonical root rank into
    /// `scratch.canon` and returning the surviving root UMI count.
    ///
    /// Semantics are bit-for-bit identical to the legacy CSR collapse in `rows.rs`: greedy
    /// most-abundant-first with class-id tie order, transitive to the earliest surviving neighbor.
    pub fn collapse_gene_group(
        &self,
        cell: u32,
        order: &[(u32, u32)],
        scratch: &mut HybridCollapseScratch,
    ) -> u32 {
        let len = order.len();
        scratch.canon.clear();
        scratch.canon.resize(len, 0);
        if len == 0 {
            return 0;
        }
        match &self.cells[cell as usize] {
            CellUmiData::Empty => {
                for idx in 0..len {
                    scratch.canon[idx] = idx as u32;
                }
                len as u32
            }
            CellUmiData::LocalAdj { off, nbrs } => {
                scratch.by_local.clear();
                for (r, &(gcls, _)) in order.iter().enumerate() {
                    scratch
                        .by_local
                        .push((self.local_id_of_class[gcls as usize], r as u32));
                }
                scratch.by_local.sort_unstable();
                let mut roots = 0u32;
                for (idx, &(gcls, _)) in order.iter().enumerate() {
                    let loc = self.local_id_of_class[gcls as usize] as usize;
                    let mut tgt: Option<u32> = None;
                    for &nb in &nbrs[off[loc] as usize..off[loc + 1] as usize] {
                        if let Ok(p) = scratch.by_local.binary_search_by_key(&nb, |&(l, _)| l) {
                            let r = scratch.by_local[p].1;
                            if (r as usize) < idx {
                                tgt = Some(tgt.map_or(r, |t| t.min(r)));
                            }
                        }
                    }
                    match tgt {
                        Some(r) => scratch.canon[idx] = scratch.canon[r as usize],
                        None => {
                            scratch.canon[idx] = idx as u32;
                            roots += 1;
                        }
                    }
                }
                roots
            }
            CellUmiData::ConcreteUmis(umis) => {
                let d = self.hamming_d as u32;
                scratch.gene_umis.clear();
                for &(gcls, _) in order {
                    let loc = self.local_id_of_class[gcls as usize] as usize;
                    scratch.gene_umis.push(umis[loc]);
                }
                if len <= 64 {
                    let mut roots = 0u32;
                    for idx in 0..len {
                        let ui = scratch.gene_umis[idx];
                        let mut tgt: Option<usize> = None;
                        for r in 0..idx {
                            if hamming_2bit(scratch.gene_umis[r], ui) <= d {
                                tgt = Some(r);
                                break;
                            }
                        }
                        match tgt {
                            Some(r) => scratch.canon[idx] = scratch.canon[r],
                            None => {
                                scratch.canon[idx] = idx as u32;
                                roots += 1;
                            }
                        }
                    }
                    roots
                } else {
                    find_hamming_edges(
                        &scratch.gene_umis,
                        self.umi_len,
                        self.hamming_d,
                        |_, _| true,
                        &mut scratch.gene_edges,
                    );
                    scratch.min_earlier.clear();
                    scratch.min_earlier.resize(len, u32::MAX);
                    for &(a, b) in &scratch.gene_edges {
                        // a < b by construction of find_hamming_edges
                        let slot = &mut scratch.min_earlier[b as usize];
                        if a < *slot {
                            *slot = a;
                        }
                    }
                    let mut roots = 0u32;
                    for idx in 0..len {
                        let r = scratch.min_earlier[idx];
                        if r != u32::MAX {
                            scratch.canon[idx] = scratch.canon[r as usize];
                        } else {
                            scratch.canon[idx] = idx as u32;
                            roots += 1;
                        }
                    }
                    roots
                }
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use smallvec::smallvec;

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
        for &len in &[2u8, 4, 8, 10, 12, 14, 16] {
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
            let built = HybridUmiStore::build(
                3,
                8,
                d,
                UmiEdgeScope::All,
                &cell_of_class,
                &umi_of_class,
                None,
            )
            .unwrap();
            let raw = built.encoded_bytes.as_ref().unwrap();
            let decoded = HybridUmiStore::decode(raw, 3, &cell_of_class).unwrap();
            assert_eq!(built.cells, decoded.cells);
            let mut expected_stats = built.stats.clone();
            expected_stats.short_circuited_cells = 0; // ingest-only telemetry
            assert_eq!(expected_stats, decoded.stats);
            assert_eq!(built.stats.short_circuited_cells, u64::from(d == 2));
            // Cell 2 (1320 L=8 UMIs) must switch to ConcreteUmis under All edges!
            assert!(matches!(decoded.cells[2], CellUmiData::ConcreteUmis(_)));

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

                let roots_hyb = decoded.collapse_gene_group(cid, &order, &mut scratch);
                let canon_hyb = scratch.canon.clone();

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
        let store = HybridUmiStore::build(
            1,
            8,
            1,
            UmiEdgeScope::SameChrom,
            &cell_of_class,
            &umi_of_class,
            Some(&chroms),
        )
        .unwrap();
        let decoded =
            HybridUmiStore::decode(store.encoded_bytes.as_ref().unwrap(), 1, &cell_of_class)
                .unwrap();
        assert_eq!(decoded.stats.stored_local_edges, 2); // (u, v) and (v, w); (u, z) pruned!

        // Non-monotonicity check on (u, v, w) = classes (0, 1, 2):
        // Case A: counts (2, 4, 2) -> v(4) absorbs both u(2) and w(2) => 1 molecule!
        let mut scratch = HybridCollapseScratch::default();
        let mut order_a = vec![(0u32, 2u32), (1, 4), (2, 2)];
        order_a.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        assert_eq!(decoded.collapse_gene_group(0, &order_a, &mut scratch), 1);

        // Case B: counts (4, 2, 4) -> u(4) absorbs v(2), leaving w(4) separate => 2 molecules!
        let mut order_b = vec![(0u32, 4u32), (1, 2), (2, 4)];
        order_b.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        assert_eq!(decoded.collapse_gene_group(0, &order_b, &mut scratch), 2);
    }
}
