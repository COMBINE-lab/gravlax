//! The cell of every UMI class.
//!
//! Classes are numbered by first appearance along the genome, so the cells of consecutive classes
//! are unrelated and each costs the entropy of the cell-size distribution. Their *order* is not
//! information, though: classes introduced at one position are listed by cell, and a sorted list of
//! `n` cells carries `log2(n!)` bits less than a sequence. The coder claims those bits back by
//! drawing the order in which it stores a run's cells from the entropy coder's own state; the
//! decoder sorts, sees which order was drawn, and returns the bits.
//!
//! Blocks hold a fixed number of classes and decode independently. A section of an archive lists the
//! lengths of its blocks and then holds the blocks.

use crate::archive::put_varint;
use crate::entropy::{entropy_term, normalize, Decoder, Encoder, Histograms, Model, Stack};
use crate::format::Cursor;
use anyhow::{bail, Context, Result};
use std::ops::Range;

/// Classes per block. For every class of a region that first occurred elsewhere on the genome, a
/// query decodes one block, so blocks are much smaller than the sections that hold them.
pub const BLOCK: usize = 1 << 13;
/// Runs are cut here, which bounds the work of keeping one sorted.
const GROUP: usize = 1 << 12;
/// Precision of cell frequencies and of order draws.
const SCALE: u32 = 16;
const TOTAL: u32 = 1 << SCALE;
/// Contexts used by run lengths.
pub const RUN_CONTEXTS: usize = 100;

/// A growable bit vector.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Bits {
    words: Vec<u64>,
    len: usize,
}

impl Bits {
    pub fn len(&self) -> usize {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    pub fn push(&mut self, bit: bool) {
        if self.len % 64 == 0 {
            self.words.push(0);
        }
        self.words[self.len / 64] |= (bit as u64) << (self.len % 64);
        self.len += 1;
    }

    #[inline]
    pub fn get(&self, index: usize) -> bool {
        assert!(index < self.len);
        self.words[index / 64] >> (index % 64) & 1 != 0
    }

    pub fn extend(&mut self, other: &Bits, range: Range<usize>) {
        if self.len % 64 == 0 && range == (0..other.len) {
            // Bits beyond the length are zero, so whole words can be taken over.
            self.words.extend_from_slice(&other.words);
            self.len += other.len;
            return;
        }
        range.for_each(|i| self.push(other.get(i)));
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Bucket {
    first: u32,
    /// The bucket spans `1 << bits` cells.
    bits: u32,
    start: u32,
    freq: u32,
}

/// Probability of each cell. Archive cell ids are ordered by size, so neighbours are about equally
/// likely and a few hundred uniform buckets describe millions of cells.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct CellModel {
    n_cells: u32,
    buckets: Vec<Bucket>,
    lookup: Vec<u16>,
}

impl CellModel {
    pub fn fit(classes_per_cell: &[u32]) -> Result<Self> {
        let n_cells = u32::try_from(classes_per_cell.len()).context("too many cells")?;
        let mut price = 20i64 << 16;
        loop {
            let buckets = partition(classes_per_cell, price);
            if buckets.len() <= 1 << 12 {
                let masses: Vec<u64> = buckets.iter().map(|b| b.1).collect();
                let freq = if masses.is_empty() {
                    Vec::new()
                } else {
                    normalize(&masses, TOTAL)
                };
                return Self::new(n_cells, buckets.iter().map(|b| b.0).zip(freq));
            }
            price *= 2;
        }
    }

    fn new(n_cells: u32, parts: impl Iterator<Item = (u32, u32)>) -> Result<Self> {
        let (mut buckets, mut lookup) = (Vec::new(), Vec::new());
        let mut first = 0u64;
        for (bits, freq) in parts {
            if first >= n_cells as u64 || bits > 32 || freq as usize > TOTAL as usize - lookup.len()
            {
                bail!("cell model is malformed");
            }
            let index = u16::try_from(buckets.len()).context("cell model is too large")?;
            buckets.push(Bucket {
                first: first as u32,
                bits,
                start: lookup.len() as u32,
                freq,
            });
            lookup.resize(lookup.len() + freq as usize, index);
            first += 1 << bits;
        }
        if first < n_cells as u64 || lookup.len() != TOTAL as usize * (n_cells > 0) as usize {
            bail!("cell model does not cover all cells");
        }
        Ok(Self {
            n_cells,
            buckets,
            lookup,
        })
    }

    pub fn write(&self, out: &mut Vec<u8>) {
        put_varint(out, self.buckets.len() as u64);
        for bucket in &self.buckets {
            put_varint(out, (bucket.freq as u64) << 6 | bucket.bits as u64);
        }
    }

    pub fn read(c: &mut Cursor<'_>, n_cells: u32) -> Result<Self> {
        let n = c.varint()?;
        if n > u16::MAX as u64 {
            bail!("cell model is too large");
        }
        let parts: Vec<(u32, u32)> = (0..n)
            .map(|_| {
                let v = c.varint()?;
                Ok((
                    (v & 63) as u32,
                    u32::try_from(v >> 6).context("cell frequency is too large")?,
                ))
            })
            .collect::<Result<_>>()?;
        Self::new(n_cells, parts.into_iter())
    }

    fn push(&self, stack: &mut Stack, cell: u32) -> Result<()> {
        let index = self.buckets.partition_point(|b| b.first <= cell);
        let bucket = self.buckets[index
            .checked_sub(1)
            .context("cell is outside the cell model")?];
        if cell >= self.n_cells || bucket.freq == 0 {
            bail!("cell {cell} is outside the cell model");
        }
        stack.push_bits((cell - bucket.first) as u64, bucket.bits);
        stack.push(bucket.start, bucket.freq, SCALE);
        Ok(())
    }

    #[inline]
    fn pop(&self, stack: &mut Stack) -> Result<u32> {
        let index = *self
            .lookup
            .get(stack.peek(SCALE) as usize)
            .context("cell model is empty")?;
        let bucket = self.buckets[index as usize];
        stack.pop(bucket.start, bucket.freq, SCALE);
        let cell = bucket.first as u64 + stack.pop_bits(bucket.bits);
        if cell >= self.n_cells as u64 {
            bail!("stored cell {cell} does not exist");
        }
        Ok(cell as u32)
    }
}

/// Cheapest partition of the cells into aligned power-of-two buckets of uniform probability, when
/// describing one bucket costs `price` (1/65536 bits). Returns `(log2 size, classes)`.
fn partition(classes: &[u32], price: i64) -> Vec<(u32, u64)> {
    let coded =
        |mass: u64, bits: u32| (((mass * bits as u64) << 16) as i128 - entropy_term(mass)) as i64;
    let mut mass: Vec<u64> = classes.iter().map(|&c| c as u64).collect();
    let mut cost: Vec<i64> = mass.iter().map(|&m| coded(m, 0) + price).collect();
    let mut whole: Vec<Vec<bool>> = vec![vec![true; mass.len()]];
    let mut bits = 0;
    while mass.len() > 1 {
        bits += 1;
        let mut keep = Vec::with_capacity(mass.len().div_ceil(2));
        let pairs = mass.chunks(2).zip(cost.chunks(2));
        (mass, cost) = pairs
            .map(|(m, c)| {
                let (m, split) = (m.iter().sum::<u64>(), c.iter().sum::<i64>());
                let joined = coded(m, bits) + price;
                keep.push(joined <= split);
                (m, joined.min(split))
            })
            .unzip();
        whole.push(keep);
    }
    let mut out = Vec::new();
    let mut first = 0usize;
    while first < classes.len() {
        // The largest kept bucket that starts here and is not inside a larger one.
        let level = (0..=bits)
            .rev()
            .find(|&b| first & ((1 << b) - 1) == 0 && whole[b as usize][first >> b])
            .expect("single cells are always buckets");
        let end = classes.len().min(first + (1 << level));
        out.push((level, classes[first..end].iter().map(|&c| c as u64).sum()));
        first += 1 << level;
    }
    out
}

/// Context of a run length: the sizes of the two runs before it.
struct RunContext([usize; 2]);

impl RunContext {
    fn next(&mut self, run: usize) {
        self.0 = [
            (usize::BITS - run.leading_zeros()).min(9) as usize,
            self.0[0],
        ];
    }

    fn index(&self) -> usize {
        self.0[0] * 10 + self.0[1]
    }
}

/// Run lengths of one block. `starts` marks the classes that begin a run; the block's first class
/// always begins a run piece.
fn run_lengths(n: usize, starts: impl Fn(usize) -> bool) -> impl Iterator<Item = usize> {
    let mut at = 0;
    std::iter::from_fn(move || {
        if at == n {
            return None;
        }
        let begin = at;
        at += 1;
        while at < n && !starts(at) {
            at += 1;
        }
        Some(at - begin)
    })
}

/// Count the run lengths of one block. `contexts` is where this column's contexts begin.
pub fn tally(
    histograms: &mut Histograms,
    contexts: usize,
    n: usize,
    starts: impl Fn(usize) -> bool,
) -> Result<()> {
    let mut context = RunContext([0; 2]);
    for run in run_lengths(n, starts) {
        histograms.add(contexts + context.index(), run as u64)?;
        context.next(run);
    }
    Ok(())
}

/// Encode a block. Cells must not decrease within a run.
pub fn encode(
    cells: &[u32],
    starts: impl Fn(usize) -> bool,
    cell_model: &CellModel,
    model: &Model,
    contexts: usize,
    out: &mut Vec<u8>,
) -> Result<()> {
    if cells.is_empty() || cells.len() > BLOCK {
        bail!("cell block holds an invalid number of classes");
    }
    out.push(starts(0) as u8);
    let runs: Vec<usize> = run_lengths(cells.len(), starts).collect();
    let (mut encoder, mut context) = (Encoder::default(), RunContext([0; 2]));
    for &run in &runs {
        encoder.put(model, contexts + context.index(), run as u64, false)?;
        context.next(run);
    }
    let mut payload = Vec::new();
    encoder.finish(model, false, &mut payload)?;
    put_varint(out, payload.len() as u64);
    out.extend_from_slice(&payload);

    let mut stack = Stack::default();
    let (mut pool, mut end) = (Vec::with_capacity(GROUP), cells.len());
    for &run in runs.iter().rev() {
        let run = &cells[end - run..end];
        end -= run.len();
        if run.windows(2).any(|w| w[0] > w[1]) {
            bail!("cells are not sorted within a run of new UMI classes");
        }
        for group in run.chunks(GROUP).rev() {
            pool.clear();
            pool.extend_from_slice(group);
            while pool.len() > 1 {
                let left = pool.len() as u32;
                let draw = ((stack.peek(SCALE) + 1) * left - 1) >> SCALE;
                let cell = pool[draw as usize];
                let (start, freq) = share(&pool, cell);
                stack.pop(start, freq, SCALE);
                pool.remove(draw as usize);
                cell_model.push(&mut stack, cell)?;
            }
            cell_model.push(&mut stack, pool[0])?;
        }
    }
    stack.write(out);
    Ok(())
}

/// Encode the classes of a section block by block. Arguments are those of [`encode`].
pub fn encode_section(
    cells: &[u32],
    starts: impl Fn(usize) -> bool,
    cell_model: &CellModel,
    model: &Model,
    contexts: usize,
) -> Result<Vec<u8>> {
    let (mut out, mut blocks) = (Vec::new(), Vec::new());
    for (index, cells) in cells.chunks(BLOCK).enumerate() {
        let (before, starts) = (blocks.len(), |i| starts(index * BLOCK + i));
        encode(cells, starts, cell_model, model, contexts, &mut blocks)?;
        put_varint(&mut out, (blocks.len() - before) as u64);
    }
    out.extend_from_slice(&blocks);
    Ok(out)
}

/// Where the blocks of a section of `n` classes are.
pub fn locate(raw: &[u8], n: usize) -> Result<Vec<Range<usize>>> {
    let mut c = Cursor::new(raw);
    let lengths: Vec<u64> = (0..n.div_ceil(BLOCK))
        .map(|_| c.varint())
        .collect::<Result<_>>()?;
    let mut end = c.position();
    let blocks = lengths
        .into_iter()
        .map(|length| {
            let start = end;
            end = usize::try_from(length)
                .ok()
                .and_then(|length| start.checked_add(length))
                .filter(|&end| end <= raw.len())
                .context("cell section ends early")?;
            Ok(start..end)
        })
        .collect::<Result<_>>()?;
    if end != raw.len() {
        bail!("cell section has trailing bytes");
    }
    Ok(blocks)
}

/// Slots of the order draw that select `cell` from a sorted pool containing it.
#[inline]
fn share(pool: &[u32], cell: u32) -> (u32, u32) {
    let low = pool.partition_point(|&c| c < cell);
    let high = low + pool[low..].iter().take_while(|&&c| c == cell).count();
    let slot = |rank: usize| ((rank as u32) << SCALE) / pool.len() as u32;
    (slot(low), slot(high) - slot(low))
}

fn split(raw: &[u8]) -> Result<(bool, &[u8], &[u8])> {
    let mut c = Cursor::new(raw);
    let begins = match c.byte()? {
        0 => false,
        1 => true,
        _ => bail!("cell block header is malformed"),
    };
    let len = usize::try_from(c.varint()?).context("cell block is malformed")?;
    let runs = c.take(len)?;
    Ok((begins, runs, &raw[c.position()..]))
}

/// Decode which of a block's `n` classes begin a run.
pub fn decode_starts(raw: &[u8], n: usize, model: &Model, contexts: usize) -> Result<Bits> {
    let (begins, runs, _) = split(raw)?;
    let (mut decoder, mut context) = (Decoder::new(runs)?, RunContext([0; 2]));
    let mut starts = Bits::default();
    while starts.len() < n {
        let run = decoder.get(model, contexts + context.index());
        if run == 0 || run > (n - starts.len()) as u64 {
            bail!("cell block runs do not add up to its classes");
        }
        starts.push(begins || !starts.is_empty());
        (1..run).for_each(|_| starts.push(false));
        context.next(run as usize);
    }
    decoder.finish()?;
    Ok(starts)
}

/// Decode a block of `n` classes: their cells and which of them begin a run.
pub fn decode(
    raw: &[u8],
    n: usize,
    cell_model: &CellModel,
    model: &Model,
    contexts: usize,
) -> Result<(Vec<u32>, Bits)> {
    let starts = decode_starts(raw, n, model, contexts)?;
    let cells = decode_cells(raw, &starts, cell_model)?;
    Ok((cells, starts))
}

/// Decode the cells of a block whose runs are known.
pub fn decode_cells(raw: &[u8], starts: &Bits, cell_model: &CellModel) -> Result<Vec<u32>> {
    let n = starts.len();
    let mut stack = Stack::read(split(raw)?.2)?;
    let mut cells: Vec<u32> = Vec::with_capacity(n);
    for run in run_lengths(n, |i| starts.get(i)) {
        let mut left = run;
        while left > 0 {
            let base = cells.len();
            for size in 1..=left.min(GROUP) {
                let cell = cell_model.pop(&mut stack)?;
                let pool = &cells[base..];
                let at = if pool.last().is_none_or(|&c| c <= cell) {
                    pool.len()
                } else {
                    pool.partition_point(|&c| c < cell)
                };
                cells.insert(base + at, cell);
                if size > 1 {
                    let (start, freq) = share(&cells[base..], cell);
                    stack.push(start, freq, SCALE);
                }
            }
            left -= left.min(GROUP);
        }
    }
    if !stack.is_spent() {
        bail!("cell block does not match its contents");
    }
    Ok(cells)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random(seed: &mut u64) -> u64 {
        *seed ^= *seed << 13;
        *seed ^= *seed >> 7;
        *seed ^= *seed << 17;
        *seed
    }

    /// Runs of sorted cells whose ids are ordered by size, as in an archive.
    fn fixture(n: usize, n_cells: u64, mean_run: u64) -> (Vec<u32>, Bits) {
        let mut seed = 5 + n as u64;
        let mut cells: Vec<u32> = (0..n)
            .map(|_| {
                let (a, b) = (random(&mut seed) % n_cells, random(&mut seed) % n_cells);
                (a * b / n_cells) as u32
            })
            .collect();
        let mut sizes = vec![0u32; n_cells as usize];
        cells.iter().for_each(|&c| sizes[c as usize] += 1);
        let mut order: Vec<u32> = (0..n_cells as u32).collect();
        order.sort_unstable_by_key(|&c| std::cmp::Reverse(sizes[c as usize]));
        let mut rank = vec![0u32; n_cells as usize];
        order
            .iter()
            .enumerate()
            .for_each(|(i, &c)| rank[c as usize] = i as u32);
        cells.iter_mut().for_each(|c| *c = rank[*c as usize]);
        let (mut starts, mut at) = (Bits::default(), 0);
        while at < n {
            let run = (1 + random(&mut seed) % (2 * mean_run)) as usize;
            let run = run.min(n - at);
            cells[at..at + run].sort_unstable();
            (0..run).for_each(|i| starts.push(i == 0));
            at += run;
        }
        (cells, starts)
    }

    fn models(cells: &[u32], starts: &Bits, n_cells: usize) -> (CellModel, Model) {
        let mut sizes = vec![0u32; n_cells];
        cells.iter().for_each(|&c| sizes[c as usize] += 1);
        let cell_model = CellModel::fit(&sizes).unwrap();
        let mut raw = Vec::new();
        cell_model.write(&mut raw);
        let mut c = Cursor::new(&raw);
        assert_eq!(CellModel::read(&mut c, n_cells as u32).unwrap(), cell_model);
        assert!(c.is_empty());

        let mut histograms = Histograms::new(RUN_CONTEXTS);
        for first in (0..cells.len()).step_by(BLOCK) {
            let n = BLOCK.min(cells.len() - first);
            tally(&mut histograms, 0, n, |i| starts.get(first + i)).unwrap();
        }
        let model = Model::fit(&histograms, std::slice::from_ref(&(0..RUN_CONTEXTS))).unwrap();
        let mut raw = Vec::new();
        model.write(&mut raw);
        (
            cell_model,
            Model::read(&mut Cursor::new(&raw), RUN_CONTEXTS).unwrap(),
        )
    }

    #[test]
    fn blocks_round_trip_and_save_the_order_of_runs() {
        for (n, n_cells, mean_run) in [
            (1, 1, 1),
            (900, 7, 3),
            (BLOCK, 5_000, 40),
            (BLOCK, 900, 9_000),
        ] {
            let (cells, starts) = fixture(n, n_cells, mean_run);
            let (cell_model, model) = models(&cells, &starts, n_cells as usize);
            let mut raw = Vec::new();
            encode(&cells, |i| starts.get(i), &cell_model, &model, 0, &mut raw).unwrap();
            let decoded = decode(&raw, n, &cell_model, &model, 0).unwrap();
            assert_eq!(decoded, (cells.clone(), starts.clone()));

            // Within half a percent of the information in the sorted lists, and 32 bytes.
            let mut sizes = vec![0f64; n_cells as usize];
            cells.iter().for_each(|&c| sizes[c as usize] += 1.0);
            let mut ideal: f64 = sizes
                .iter()
                .filter(|&&s| s > 0.0)
                .map(|&s| -s * (s / n as f64).log2())
                .sum();
            let log2_factorial = |n: usize| (2..=n).map(|i| (i as f64).log2()).sum::<f64>();
            let mut at = 0;
            for run in run_lengths(n, |i| starts.get(i)) {
                for group in cells[at..at + run].chunks(GROUP) {
                    ideal -= log2_factorial(group.len());
                    for same in group.chunk_by(|a, b| a == b) {
                        ideal += log2_factorial(same.len());
                    }
                }
                at += run;
            }
            let bits = 8.0 * split(&raw).unwrap().2.len() as f64;
            assert!(bits < 1.005 * ideal + 256.0, "{n}: {bits} against {ideal}");
        }
    }

    #[test]
    fn blocks_of_a_section_decode_alone() {
        let n = 2 * BLOCK + 100;
        let (cells, starts) = fixture(n, 500, 30);
        let (cell_model, model) = models(&cells, &starts, 500);
        let raw = encode_section(&cells, |i| starts.get(i), &cell_model, &model, 0).unwrap();
        let blocks = locate(&raw, n).unwrap();
        assert_eq!(blocks.len(), 3);
        for (index, (block, cells)) in blocks.into_iter().zip(cells.chunks(BLOCK)).enumerate() {
            let (decoded, begins) =
                decode(&raw[block], cells.len(), &cell_model, &model, 0).unwrap();
            assert_eq!(decoded, cells);
            assert!((0..cells.len()).all(|i| begins.get(i) == starts.get(index * BLOCK + i)));
        }
        assert!(locate(&raw, n - BLOCK).is_err());
        assert!(locate(&raw, n + BLOCK).is_err());
        assert!(locate(&raw[..raw.len() - 1], n).is_err());
        assert!(locate(&[], 0).unwrap().is_empty());
    }

    #[test]
    fn malformed_blocks_are_rejected() {
        let (cells, starts) = fixture(3_000, 100, 5);
        let (cell_model, model) = models(&cells, &starts, 100);
        let mut unsorted = cells.clone();
        unsorted.reverse();
        let begin = |i| starts.get(i);
        assert!(encode(&unsorted, begin, &cell_model, &model, 0, &mut Vec::new()).is_err());
        let mut raw = Vec::new();
        encode(&cells, begin, &cell_model, &model, 0, &mut raw).unwrap();
        assert!(decode(&raw, 2_999, &cell_model, &model, 0).is_err());
        assert!(decode(&raw, 3_001, &cell_model, &model, 0).is_err());
        assert!(decode(&raw[..raw.len() - 4], 3_000, &cell_model, &model, 0).is_err());
        for i in 0..raw.len() {
            raw[i] ^= 0x10;
            let _ = decode(&raw, 3_000, &cell_model, &model, 0);
            raw[i] ^= 0x10;
        }
    }
}
