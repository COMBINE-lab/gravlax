//! Cell-barcode resolution during a single pass over the reads.
//!
//! STARsolo-style correction weighs candidate barcodes by how often each was seen exactly, which is
//! only known once every read has been read. Almost no read needs that weight: an exact match is
//! final, and a barcode with a single whitelist neighbour has a posterior of one whatever the
//! frequencies are. Only barcodes with two or more candidates wait for the end of the scan.

use super::intern::{Interner, Sorted};
use evidence_io::umi;
use rustc_hash::FxHashSet;
use std::sync::atomic::{AtomicU32, Ordering};

const PREFIX_BITS: u32 = 20;
/// Posterior a candidate must exceed to be accepted (the Cell Ranger and STARsolo threshold).
const POSTERIOR: f64 = 0.975;

/// Sorted 16-bp barcodes with a direct index on their leading bases.
pub(crate) struct Whitelist {
    keys: Vec<u32>,
    starts: Vec<u32>,
}

impl Whitelist {
    pub(crate) fn new(barcodes: &FxHashSet<u32>) -> Self {
        let mut keys: Vec<u32> = barcodes.iter().copied().collect();
        keys.sort_unstable();
        let mut starts = vec![0u32; (1 << PREFIX_BITS) + 1];
        for &key in &keys {
            starts[(key >> (32 - PREFIX_BITS)) as usize + 1] += 1;
        }
        for i in 1..starts.len() {
            starts[i] += starts[i - 1];
        }
        Self { keys, starts }
    }

    fn index(&self, barcode: u32) -> Option<u32> {
        let prefix = (barcode >> (32 - PREFIX_BITS)) as usize;
        let (lo, hi) = (
            self.starts[prefix] as usize,
            self.starts[prefix + 1] as usize,
        );
        let at = self.keys[lo..hi].binary_search(&barcode).ok()?;
        Some((lo + at) as u32)
    }
}

/// A 16-bp raw barcode whose resolution needs whole-run frequencies.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct Pending {
    pub(crate) raw: [u8; 16],
    pub(crate) qual: [u8; 16],
}

pub(crate) enum Resolution {
    Cell(u32),
    Wait(Pending),
    Reject,
}

fn is_base(b: u8) -> bool {
    matches!(b, b'A' | b'C' | b'G' | b'T' | b'a' | b'c' | b'g' | b't')
}

/// Calls `visit(candidate whitelist index, substituted position)`; position is `None` for the free
/// mismatch at a single unreadable base.
fn candidates(wl: &Whitelist, raw: &[u8; 16], mut visit: impl FnMut(u32, Option<usize>)) {
    let mut unreadable = raw
        .iter()
        .enumerate()
        .filter(|(_, &b)| !is_base(b))
        .map(|(i, _)| i);
    match (unreadable.next(), unreadable.next()) {
        (Some(_), Some(_)) => {}
        (Some(at), None) => {
            let mut fixed = *raw;
            for base in *b"ACGT" {
                fixed[at] = base;
                if let Some(index) = umi::pack(&fixed).and_then(|p| wl.index(p)) {
                    visit(index, None);
                }
            }
        }
        _ => {
            let packed = umi::pack(raw).expect("all sixteen bases are readable");
            for at in 0..16usize {
                let shift = 2 * (15 - at);
                for base in 0..4u32 {
                    let candidate = (packed & !(0b11 << shift)) | (base << shift);
                    if candidate != packed {
                        if let Some(index) = wl.index(candidate) {
                            visit(index, Some(at));
                        }
                    }
                }
            }
        }
    }
}

/// Where a read's cell comes from.
pub(crate) enum CellResolver {
    /// Raw 16-bp barcodes corrected against a whitelist. Cell ids index the sorted whitelist.
    Whitelist {
        wl: Whitelist,
        exact: Vec<AtomicU32>,
        /// Raw barcodes that cannot be corrected, if they are kept. Their ids follow the whitelist's.
        uncorrected: Option<Interner<u8>>,
    },
    /// Barcodes assigned upstream, taken verbatim. Cell ids are interner ids.
    Names { names: Interner<u8>, reject_n: bool },
}

impl CellResolver {
    pub(crate) fn whitelist(barcodes: &FxHashSet<u32>, keep_uncorrected: bool) -> Self {
        let wl = Whitelist::new(barcodes);
        let exact = (0..wl.keys.len()).map(|_| AtomicU32::new(0)).collect();
        Self::Whitelist {
            wl,
            exact,
            uncorrected: keep_uncorrected.then(Interner::new),
        }
    }

    /// The first cell id of uncorrected barcodes, if they are kept.
    pub(crate) fn first_uncorrected(&self) -> Option<u32> {
        match self {
            Self::Whitelist {
                wl,
                uncorrected: Some(_),
                ..
            } => Some(wl.keys.len() as u32),
            _ => None,
        }
    }

    /// Cell id of a barcode that cannot be corrected, if such barcodes are kept.
    fn keep(&self, raw: &[u8]) -> Option<u32> {
        let Self::Whitelist {
            wl,
            uncorrected: Some(names),
            ..
        } = self
        else {
            return None;
        };
        let id = crate::rows::is_valid_bam_tag_cb(raw, false).then(|| names.intern(raw))?;
        let id = id.checked_add(wl.keys.len() as u32);
        Some(id.expect("distinct barcodes do not exhaust 32-bit cell ids"))
    }

    pub(crate) fn names(reject_n: bool) -> Self {
        Self::Names {
            names: Interner::new(),
            reject_n,
        }
    }

    /// Whitelist index of an exactly matching raw barcode.
    pub(crate) fn exact(&self, raw: &[u8]) -> Option<u32> {
        match self {
            Self::Whitelist { wl, .. } if raw.len() == 16 => wl.index(umi::pack(raw)?),
            _ => None,
        }
    }

    pub(crate) fn count_exact(&self, indices: &[u32]) {
        if let Self::Whitelist { exact, .. } = self {
            for &index in indices {
                exact[index as usize].fetch_add(1, Ordering::Relaxed);
            }
        }
    }

    pub(crate) fn resolve(&self, raw: &[u8], qual: Option<&[u8]>) -> Resolution {
        match self {
            Self::Names { names, reject_n } => {
                if crate::rows::is_valid_bam_tag_cb(raw, *reject_n) {
                    Resolution::Cell(names.intern(raw))
                } else {
                    Resolution::Reject
                }
            }
            Self::Whitelist { wl, .. } => {
                if let Some(index) = self.exact(raw) {
                    return Resolution::Cell(index);
                }
                let uncorrected = |raw| self.keep(raw).map_or(Resolution::Reject, Resolution::Cell);
                let Ok(raw) = <&[u8; 16]>::try_from(raw) else {
                    return uncorrected(raw);
                };
                let (mut first, mut several) = (None, false);
                candidates(wl, raw, |index, _| {
                    several |= first.is_some();
                    first.get_or_insert(index);
                });
                match first {
                    None => uncorrected(raw),
                    Some(index) if !several => Resolution::Cell(index),
                    Some(_) => {
                        // A missing quality counts as Phred 20.
                        let mut padded = [b'5'; 16];
                        for (to, from) in padded.iter_mut().zip(qual.unwrap_or_default()) {
                            *to = *from;
                        }
                        Resolution::Wait(Pending {
                            raw: *raw,
                            qual: padded,
                        })
                    }
                }
            }
        }
    }

    /// Resolve a waiting barcode. Call only after every slice has been counted.
    pub(crate) fn resolve_pending(&self, pending: &Pending) -> Option<u32> {
        let Self::Whitelist { wl, exact, .. } = self else {
            return None;
        };
        let (mut total, mut best) = (0f64, (0u32, 0f64));
        candidates(wl, &pending.raw, |index, at| {
            let error = at.map_or(1.0, |at| {
                // STARsolo caps quality at 33 so one very low base cannot dominate.
                10f64.powf(-((pending.qual[at].saturating_sub(33).min(33)) as f64) / 10.0)
            });
            let weight = (exact[index as usize].load(Ordering::Relaxed) as f64 + 1.0) * error;
            total += weight;
            if weight >= best.1 {
                best = (index, weight);
            }
        });
        let corrected = (best.1 / total > POSTERIOR).then_some(best.0);
        corrected.or_else(|| self.keep(&pending.raw))
    }

    /// Barcodes of the cells, and of those that stay uncorrected if they are kept.
    pub(crate) fn finish(self) -> (CellNames, Option<CellNames>) {
        let text = |names: Interner<u8>, first| {
            let (sorted, rank) = names.into_sorted();
            CellNames::Text {
                sorted,
                rank,
                first,
            }
        };
        match self {
            Self::Whitelist {
                wl, uncorrected, ..
            } => {
                let uncorrected = uncorrected.map(|names| text(names, wl.keys.len() as u32));
                (CellNames::Packed(wl.keys), uncorrected)
            }
            Self::Names { names, .. } => (text(names, 0), None),
        }
    }
}

/// Barcodes behind the provisional cell ids.
pub(crate) enum CellNames {
    Packed(Vec<u32>),
    Text {
        sorted: Sorted<u8>,
        rank: Vec<u32>,
        /// Provisional id of the first of these cells.
        first: u32,
    },
}

impl CellNames {
    /// Position of a cell's barcode in barcode order.
    pub(crate) fn order(&self, cell: u32) -> u32 {
        match self {
            Self::Packed(_) => cell,
            Self::Text { rank, first, .. } => rank[(cell - first) as usize],
        }
    }

    pub(crate) fn packed(&self, cell: u32) -> Option<u32> {
        match self {
            Self::Packed(keys) => Some(keys[cell as usize]),
            Self::Text { .. } => None,
        }
    }

    pub(crate) fn text(&self, cell: u32) -> Option<String> {
        match self {
            Self::Packed(_) => None,
            Self::Text { sorted, .. } => {
                let bytes = sorted.get(self.order(cell) as usize);
                Some(String::from_utf8(bytes.to_vec()).expect("barcode text was validated"))
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::build::BcCorrector;
    use rustc_hash::FxHashMap;

    /// The immediate and deferred paths together equal the reference corrector on every read.
    #[test]
    fn single_pass_resolution_equals_the_two_pass_corrector() {
        let mut state = 0x1234_5678_9abc_def1u64;
        let mut next = |n: u64| {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state % n
        };
        // A dense neighbourhood makes ambiguous barcodes common.
        let centre = 0x1b2d_4e8fu32;
        let mut set = FxHashSet::default();
        for _ in 0..60 {
            let mut key = centre;
            for _ in 0..next(3) {
                key ^= (1 + next(3) as u32) << (2 * next(16));
            }
            set.insert(key);
        }
        let keys: Vec<u32> = set.iter().copied().collect();
        let mut reads: Vec<(Vec<u8>, Option<Vec<u8>>)> = Vec::new();
        for i in 0..20_000 {
            let mut raw = umi::unpack(
                keys[next(keys.len() as u64).min(next(60)) as usize % keys.len()],
                16,
            );
            for _ in 0..next(3) {
                raw[next(16) as usize] = b"ACGTNacgt"[next(9) as usize];
            }
            if i % 97 == 0 {
                raw.truncate(next(16) as usize);
            }
            let qual = (i % 5 != 0).then(|| {
                (0..if i % 11 == 0 { 9 } else { 16 })
                    .map(|_| 33 + next(42) as u8)
                    .collect()
            });
            reads.push((raw, qual));
        }
        let mut counts: FxHashMap<u32, u32> = FxHashMap::default();
        for (raw, _) in &reads {
            if raw.len() == 16 {
                if let Some(p) = umi::pack(raw).filter(|p| set.contains(p)) {
                    *counts.entry(p).or_default() += 1;
                }
            }
        }
        let reference = BcCorrector::new(set.clone(), counts);
        let resolver = CellResolver::whitelist(&set, false);
        for (raw, _) in &reads {
            resolver.count_exact(resolver.exact(raw).as_slice());
        }
        let (mut waited, mut accepted) = (0, 0);
        let outcomes: Vec<Option<u32>> = reads
            .iter()
            .map(|(raw, qual)| match resolver.resolve(raw, qual.as_deref()) {
                Resolution::Cell(cell) => Some(cell),
                Resolution::Reject => None,
                Resolution::Wait(pending) => {
                    waited += 1;
                    let cell = resolver.resolve_pending(&pending);
                    accepted += u32::from(cell.is_some());
                    cell
                }
            })
            .collect();
        assert!(waited > 100 && accepted > 10, "{waited} {accepted}");
        let (names, none) = resolver.finish();
        assert!(none.is_none());
        for ((raw, qual), &cell) in reads.iter().zip(&outcomes) {
            assert_eq!(
                cell.map(|c| names.packed(c).unwrap()),
                reference.correct(raw, qual.as_deref()),
                "{:?}",
                String::from_utf8_lossy(raw)
            );
        }

        // Keeping the others changes no correction, and leaves them as they are.
        let resolver = CellResolver::whitelist(&set, true);
        for (raw, _) in &reads {
            resolver.count_exact(resolver.exact(raw).as_slice());
        }
        let first = resolver.first_uncorrected().unwrap();
        let kept: Vec<Option<u32>> = reads
            .iter()
            .map(|(raw, qual)| match resolver.resolve(raw, qual.as_deref()) {
                Resolution::Cell(cell) => Some(cell),
                Resolution::Reject => None,
                Resolution::Wait(pending) => resolver.resolve_pending(&pending),
            })
            .collect();
        let (_, uncorrected) = resolver.finish();
        let uncorrected = uncorrected.unwrap();
        let mut orders = Vec::new();
        for (((raw, _), cell), kept) in reads.iter().zip(outcomes).zip(kept) {
            match (cell, kept) {
                (Some(cell), kept) => assert_eq!(kept, Some(cell)),
                (None, Some(kept)) => {
                    assert!(kept >= first);
                    assert_eq!(uncorrected.text(kept).unwrap().as_bytes(), raw);
                    orders.push((raw, uncorrected.order(kept)));
                }
                (None, None) => assert!(raw.is_empty()),
            }
        }
        assert!(orders.len() > 100);
        orders.sort();
        assert!(orders.is_sorted_by_key(|o| o.1));
    }
}
