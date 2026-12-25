//! Static, context-modelled entropy coding for integer columns.
//!
//! A value is split into a *token*, which is coded with rANS under a distribution selected by the
//! value's context, and low-order bits, which are stored as they are. Contexts are cheap to
//! propose: the encoder counts every context a layout distinguishes and then groups those whose
//! distributions are alike, so a distinction survives only where it saves more than the table it
//! costs. The tables are shared by the whole archive, which is what keeps small, independently
//! decodable chunks affordable.
//!
//! Everything here is integer arithmetic, so the same evidence gives the same bytes everywhere.

use crate::archive::put_varint;
use crate::format::Cursor;
use anyhow::{bail, Context, Result};
use std::ops::Range;
use std::sync::OnceLock;

/// Values below this are their own token.
const DIRECT: u64 = 64;
/// Exponents from here on keep two instead of three leading mantissa bits.
const COARSE: u32 = 18;
/// First exponent that is not representable.
const LIMIT: u32 = 36;
pub const TOKENS: usize = 64 + 12 * 8 + 18 * 4;

/// Token, number of low-order bits, and those bits.
#[inline]
fn tokenize(value: u64) -> Result<(u8, u32, u64)> {
    if value < DIRECT {
        return Ok((value as u8, 0, 0));
    }
    let exponent = 63 - value.leading_zeros();
    let (token, bits) = if exponent < COARSE {
        let bits = exponent - 3;
        (64 + (exponent - 6) * 8 + ((value >> bits) as u32 & 7), bits)
    } else if exponent < LIMIT {
        let bits = exponent - 2;
        (
            160 + (exponent - COARSE) * 4 + ((value >> bits) as u32 & 3),
            bits,
        )
    } else {
        bail!("value {value} exceeds the range of the entropy coder");
    };
    Ok((token as u8, bits, value & ((1 << bits) - 1)))
}

/// Smallest value of a token and its number of low-order bits.
const fn token_base(token: usize) -> (u64, u32) {
    if token < 64 {
        (token as u64, 0)
    } else if token < 160 {
        let bits = (token as u32 - 64) / 8 + 3;
        ((8 + (token as u64 - 64) % 8) << bits, bits)
    } else {
        let bits = (token as u32 - 160) / 4 + COARSE - 2;
        ((4 + (token as u64 - 160) % 4) << bits, bits)
    }
}

const BASES: [(u64, u32); TOKENS] = {
    let mut out = [(0, 0); TOKENS];
    let mut token = 0;
    while token < TOKENS {
        out[token] = token_base(token);
        token += 1;
    }
    out
};

// ---- rANS with a 64-bit state and 32-bit renormalization ----

/// Lower bound of the state between operations.
const LOW: u64 = 1 << 31;

/// A last-in, first-out entropy coder. Popping is the exact inverse of pushing, which lets an
/// encoder also *draw* choices from the state and get their information back at decode time.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Stack {
    state: u64,
    words: Vec<u32>,
}

impl Default for Stack {
    fn default() -> Self {
        Self {
            state: LOW,
            words: Vec::new(),
        }
    }
}

impl Stack {
    /// Code an event that owns `freq` of `1 << scale` slots beginning at `start`.
    #[inline]
    pub fn push(&mut self, start: u32, freq: u32, scale: u32) {
        if self.state >= ((LOW >> scale) << 32) * freq as u64 {
            self.words.push(self.state as u32);
            self.state >>= 32;
        }
        let freq = freq as u64;
        self.state = ((self.state / freq) << scale) + self.state % freq + start as u64;
    }

    /// The slot that the next [`Stack::pop`] with this scale refers to.
    #[inline]
    pub fn peek(&self, scale: u32) -> u32 {
        (self.state & ((1 << scale) - 1)) as u32
    }

    #[inline]
    pub fn pop(&mut self, start: u32, freq: u32, scale: u32) {
        self.state = freq as u64 * (self.state >> scale) + self.peek(scale) as u64 - start as u64;
        if self.state < LOW {
            // An exhausted stack continues with zeros, which end up below everything pushed.
            self.state = self.state << 32 | self.words.pop().unwrap_or(0) as u64;
        }
    }

    #[inline]
    pub fn push_bits(&mut self, value: u64, bits: u32) {
        let low = bits.min(16);
        if bits > low {
            self.push_bits(value >> low, bits - low);
        }
        if low > 0 {
            self.push((value & ((1 << low) - 1)) as u32, 1, low);
        }
    }

    #[inline]
    pub fn pop_bits(&mut self, bits: u32) -> u64 {
        let (mut value, mut done) = (0u64, 0);
        while done < bits {
            let take = (bits - done).min(16);
            let slot = self.peek(take);
            self.pop(slot, 1, take);
            value |= (slot as u64) << done;
            done += take;
        }
        value
    }

    /// Serialize so that words come back in the order they are popped. Zeros at the bottom are
    /// left out, because an exhausted stack supplies them.
    pub fn write(&self, out: &mut Vec<u8>) {
        self.write_from(self.words.iter().take_while(|&&w| w == 0).count(), out);
    }

    fn write_all(&self, out: &mut Vec<u8>) {
        self.write_from(0, out);
    }

    fn write_from(&self, bottom: usize, out: &mut Vec<u8>) {
        out.reserve(8 + 4 * self.words.len());
        out.extend_from_slice(&self.state.to_le_bytes());
        for word in self.words[bottom..].iter().rev() {
            out.extend_from_slice(&word.to_le_bytes());
        }
    }

    pub fn read(bytes: &[u8]) -> Result<Self> {
        let (state, words) = split_payload(bytes)?;
        Ok(Self {
            state,
            words: words.iter().rev().map(|&w| u32::from_le_bytes(w)).collect(),
        })
    }

    /// Whether every pushed event has been popped again, up to borrowed zeros.
    pub fn is_spent(&self) -> bool {
        self.state == LOW && self.words.iter().all(|&w| w == 0)
    }
}

fn split_payload(bytes: &[u8]) -> Result<(u64, &[[u8; 4]])> {
    let (state, words) = bytes
        .split_first_chunk::<8>()
        .context("entropy payload is truncated")?;
    let state = u64::from_le_bytes(*state);
    let (words, rest) = words.as_chunks::<4>();
    if !rest.is_empty() || !(LOW..LOW << 32).contains(&state) {
        bail!("entropy payload is malformed");
    }
    Ok((state, words))
}

// ---- Models ----

/// Precision of token frequencies.
const SCALE: u32 = 14;
const TOTAL: u32 = 1 << SCALE;
/// Distributions one column may keep, and an archive altogether.
const MAX_TABLES: usize = 64;
const MAX_MODEL: usize = 1 << 11;

/// Token counts of every context.
#[derive(Clone)]
pub struct Histograms {
    counts: Vec<[u64; TOKENS]>,
}

impl Histograms {
    pub fn new(contexts: usize) -> Self {
        Self {
            counts: vec![[0; TOKENS]; contexts],
        }
    }

    #[inline]
    pub fn add(&mut self, context: usize, value: u64) -> Result<()> {
        self.counts[context][tokenize(value)?.0 as usize] += 1;
        Ok(())
    }

    pub fn merge(&mut self, other: &Self) {
        for (a, b) in self.counts.iter_mut().zip(&other.counts) {
            for (a, b) in a.iter_mut().zip(b) {
                *a += b;
            }
        }
    }
}

struct Table {
    /// `(start, frequency)` of each token.
    slots: [(u16, u16); TOKENS],
    /// Built only for decoding.
    symbols: Symbols,
}

impl Table {
    fn from_frequencies(freq: &[u32]) -> Result<Self> {
        let (mut slots, mut start) = ([(0u16, 0u16); TOKENS], 0u32);
        for (slot, &f) in slots.iter_mut().zip(freq) {
            *slot = (start as u16, f as u16);
            start += f;
        }
        if start != TOTAL {
            bail!("entropy table frequencies sum to {start} instead of {TOTAL}");
        }
        Ok(Self {
            slots,
            symbols: Symbols::default(),
        })
    }

    fn for_decoding(mut self) -> Self {
        self.symbols = Symbols::new(&self.slots);
        self
    }
}

/// What a decoder needs to know about a token that occurs.
struct Symbol {
    base: u64,
    /// End of its slots.
    end: u16,
    freq: u16,
    /// Number of low-order bits.
    bits: u8,
}

/// Finds the symbol owning a slot. An archive has a few hundred tables, and which one comes next
/// changes with every value, so they are kept small enough to stay in cache together instead of
/// listing the owner of each slot.
#[derive(Default)]
struct Symbols {
    /// First symbol that reaches into each run of `1 << BUCKET` slots.
    first: Box<[u8]>,
    symbols: Box<[Symbol]>,
}

const BUCKET: u32 = 6;

impl Symbols {
    fn new(slots: &[(u16, u16); TOKENS]) -> Self {
        let symbols: Box<[Symbol]> = slots
            .iter()
            .zip(&BASES)
            .filter(|(slot, _)| slot.1 > 0)
            .map(|(&(start, freq), &(base, bits))| Symbol {
                base,
                end: start + freq,
                freq,
                bits: bits as u8,
            })
            .collect();
        let first = (0..TOTAL >> BUCKET)
            .map(|bucket| symbols.partition_point(|s| s.end as u32 <= bucket << BUCKET) as u8)
            .collect();
        Self { first, symbols }
    }

    #[inline(always)]
    fn at(&self, slot: u32) -> &Symbol {
        let mut index = self.first[(slot >> BUCKET) as usize] as usize;
        while self.symbols[index].end as u32 <= slot {
            index += 1;
        }
        &self.symbols[index]
    }
}

/// Scale counts so that they sum to `total`, keeping everything that occurs.
pub(crate) fn normalize(counts: &[u64], total: u32) -> Vec<u32> {
    let sum: u128 = counts.iter().map(|&c| c as u128).sum();
    let mut freq = vec![0u32; counts.len()];
    if sum == 0 {
        freq[0] = total;
        return freq;
    }
    for (f, &c) in freq.iter_mut().zip(counts) {
        if c > 0 {
            *f = ((c as u128 * total as u128 / sum) as u32).max(1);
        }
    }
    let mut left = total as i64 - freq.iter().map(|&f| f as i64).sum::<i64>();
    while left != 0 {
        // Move one unit where it changes the coded size least.
        let step = left.signum();
        let index = (0..counts.len())
            .filter(|&i| if step > 0 { counts[i] > 0 } else { freq[i] > 1 })
            .max_by_key(|&i| {
                let (c, f) = (counts[i] as u128, freq[i] as u128);
                let per_unit = (c << 32) / if step > 0 { f } else { f - 1 };
                if step > 0 {
                    per_unit
                } else {
                    u128::MAX - per_unit
                }
            })
            .expect("a normalized table has room to move");
        freq[index] = (freq[index] as i64 + step) as u32;
        left -= step;
    }
    freq
}

/// `log2(x)` with 16 fractional bits; `x > 0`.
fn log2(x: u64) -> u64 {
    static TABLE: OnceLock<Vec<u32>> = OnceLock::new();
    let table = TABLE.get_or_init(|| {
        (0..=1024u64)
            .map(|i| {
                // Repeated squaring yields one fractional bit at a time.
                let (mut m, mut bits) = ((1024 + i) << 21, 0u32);
                if i == 1024 {
                    return 1 << 16;
                }
                for _ in 0..16 {
                    m = ((m as u128 * m as u128) >> 31) as u64;
                    bits <<= 1;
                    if m >= 1 << 32 {
                        m >>= 1;
                        bits |= 1;
                    }
                }
                bits
            })
            .collect()
    });
    let exponent = 63 - x.leading_zeros() as u64;
    let mantissa = (x << (63 - exponent)) & (u64::MAX >> 1);
    let (index, rest) = ((mantissa >> 53) as usize, mantissa >> 37 & 0xffff);
    let (a, b) = (table[index] as u64, table[index + 1] as u64);
    (exponent << 16) + a + (((b - a) * rest) >> 16)
}

/// `x log2(x)` in 1/65536 bits.
pub(crate) fn entropy_term(x: u64) -> i128 {
    if x < 2 {
        0
    } else {
        x as i128 * log2(x) as i128
    }
}

/// Stored size of one table entry, in the same unit.
const ENTRY_COST: i128 = 13 << 16;
const TABLE_COST: i128 = 24 << 16;

#[derive(Clone)]
struct Cluster {
    counts: [u64; TOKENS],
    total: u64,
}

impl Cluster {
    fn cost(&self) -> i128 {
        let entries = self.counts.iter().filter(|&&c| c > 0).count() as i128;
        let coded: i128 = self.counts.iter().map(|&c| entropy_term(c)).sum();
        entropy_term(self.total) - coded + entries * ENTRY_COST + TABLE_COST
    }

    /// Growth in cost when `other` is coded with the same table.
    fn growth(&self, other: &Sparse) -> i128 {
        let mut cost = entropy_term(self.total + other.total) - entropy_term(self.total);
        for &(token, count) in &other.counts {
            let mine = self.counts[token as usize];
            cost -= entropy_term(mine + count) - entropy_term(mine);
            if mine == 0 {
                cost += ENTRY_COST;
            }
        }
        cost
    }

    fn add(&mut self, other: &Sparse) {
        self.total += other.total;
        for &(token, count) in &other.counts {
            self.counts[token as usize] += count;
        }
    }

    fn remove(&mut self, other: &Sparse) {
        self.total -= other.total;
        for &(token, count) in &other.counts {
            self.counts[token as usize] -= count;
        }
    }

    fn sparse(&self) -> Sparse {
        Sparse::new(&self.counts)
    }
}

struct Sparse {
    counts: Vec<(u8, u64)>,
    total: u64,
}

impl Sparse {
    fn new(counts: &[u64; TOKENS]) -> Self {
        let counts: Vec<_> = (0..TOKENS)
            .filter(|&t| counts[t] > 0)
            .map(|t| (t as u8, counts[t]))
            .collect();
        Self {
            total: counts.iter().map(|c| c.1).sum(),
            counts,
        }
    }

    fn cluster(&self) -> Cluster {
        let mut out = Cluster {
            counts: [0; TOKENS],
            total: 0,
        };
        out.add(self);
        out
    }
}

/// Assign contexts to shared distributions. Returns each context's cluster and the clusters.
fn cluster(contexts: &[Sparse]) -> (Vec<usize>, Vec<Cluster>) {
    let mut order: Vec<usize> = (0..contexts.len())
        .filter(|&i| contexts[i].total > 0)
        .collect();
    order.sort_unstable_by_key(|&i| (std::cmp::Reverse(contexts[i].total), i));
    let mut clusters: Vec<Cluster> = Vec::new();
    let mut of = vec![0usize; contexts.len()];
    let best = |clusters: &[Cluster], context: &Sparse| {
        clusters
            .iter()
            .map(|c| c.growth(context))
            .enumerate()
            .min_by_key(|&(i, cost)| (cost, i))
    };
    for &i in &order {
        let own = contexts[i].cluster();
        match best(&clusters, &contexts[i]) {
            Some((c, cost)) if cost <= own.cost() || clusters.len() >= MAX_TABLES => {
                clusters[c].add(&contexts[i]);
                of[i] = c;
            }
            _ => {
                of[i] = clusters.len();
                clusters.push(own);
            }
        }
    }
    // Early choices were made against incomplete clusters; let every context reconsider.
    for _ in 0..3 {
        for &i in &order {
            clusters[of[i]].remove(&contexts[i]);
            let (c, _) = best(&clusters, &contexts[i]).expect("a cluster exists");
            clusters[c].add(&contexts[i]);
            of[i] = c;
        }
    }
    loop {
        let mut merge: Option<(i128, usize, usize)> = None;
        for a in 0..clusters.len() {
            for b in a + 1..clusters.len() {
                let gain = clusters[b].cost() - clusters[a].growth(&clusters[b].sparse());
                if gain >= 0 && merge.is_none_or(|m| gain > m.0) {
                    merge = Some((gain, a, b));
                }
            }
        }
        let Some((_, a, b)) = merge else { break };
        let gone = clusters.swap_remove(b);
        clusters[a].add(&gone.sparse());
        let moved = clusters.len();
        for c in &mut of {
            if *c == b {
                *c = a;
            } else if *c == moved {
                *c = b;
            }
        }
    }
    (of, clusters)
}

/// The distributions of all columns of an archive.
pub struct Model {
    /// Table of each context.
    map: Vec<u16>,
    tables: Vec<Table>,
}

impl Model {
    /// Fit distributions to counts. `columns` partitions the contexts; only contexts of the same
    /// column share tables.
    pub fn fit(histograms: &Histograms, columns: &[Range<usize>]) -> Result<Self> {
        let mut out = Self {
            map: vec![0; histograms.counts.len()],
            tables: Vec::new(),
        };
        for column in columns {
            let contexts: Vec<Sparse> = histograms.counts[column.clone()]
                .iter()
                .map(Sparse::new)
                .collect();
            let (of, clusters) = cluster(&contexts);
            let base = out.tables.len();
            for (context, cluster) in column.clone().zip(of) {
                out.map[context] = u16::try_from(base + cluster)?;
            }
            if clusters.is_empty() {
                out.tables
                    .push(Table::from_frequencies(&normalize(&[0; TOKENS], TOTAL))?);
            }
            for cluster in &clusters {
                out.tables
                    .push(Table::from_frequencies(&normalize(&cluster.counts, TOTAL))?);
            }
        }
        if out.tables.len() > MAX_MODEL {
            bail!("entropy model has too many distributions");
        }
        Ok(out)
    }

    pub fn write(&self, out: &mut Vec<u8>) {
        put_varint(out, self.map.len() as u64);
        for run in self.map.chunk_by(|a, b| a == b) {
            put_varint(out, run[0] as u64);
            put_varint(out, run.len() as u64);
        }
        put_varint(out, self.tables.len() as u64);
        for table in &self.tables {
            let used = || (0..TOKENS).filter(|&t| table.slots[t].1 > 0);
            put_varint(out, used().count() as u64);
            let mut next = 0;
            for token in used() {
                put_varint(out, (token - next) as u64);
                put_varint(out, table.slots[token].1 as u64);
                next = token + 1;
            }
        }
    }

    /// Read a model for decoding with exactly `contexts` contexts.
    pub fn read(c: &mut Cursor<'_>, contexts: usize) -> Result<Self> {
        if c.varint()? != contexts as u64 {
            bail!("entropy model describes another number of contexts");
        }
        let mut map = Vec::with_capacity(contexts);
        while map.len() < contexts {
            let table = u16::try_from(c.varint()?).context("entropy table id is too large")?;
            let run = usize::try_from(c.varint()?)?;
            if run == 0 || run > contexts - map.len() {
                bail!("entropy context map is malformed");
            }
            map.resize(map.len() + run, table);
        }
        let n = usize::try_from(c.varint()?)?;
        if n == 0 || n > u16::MAX as usize || map.iter().any(|&t| t as usize >= n) {
            bail!("entropy context map names a missing table");
        }
        let mut tables = Vec::new();
        for _ in 0..n {
            let (mut freq, mut next) = ([0u32; TOKENS], 0usize);
            for _ in 0..c.varint()? {
                let token = usize::try_from(c.varint()?)?
                    .checked_add(next)
                    .filter(|&t| t < TOKENS)
                    .context("entropy table token is out of range")?;
                let f = c.varint()?;
                if f == 0 || f > TOTAL as u64 {
                    bail!("entropy table frequency is out of range");
                }
                freq[token] = f as u32;
                next = token + 1;
            }
            tables.push(Table::from_frequencies(&freq)?.for_decoding());
        }
        Ok(Self { map, tables })
    }

    /// Coded size of a value in 1/65536 bits.
    pub fn cost(&self, context: usize, value: u64) -> Result<u64> {
        let (token, bits, _) = tokenize(value)?;
        let (_, freq) = self.tables[self.map[context] as usize].slots[token as usize];
        if freq == 0 {
            bail!("value was not counted when the entropy model was fitted");
        }
        Ok(((SCALE as u64 + bits as u64) << 16) - log2(freq as u64))
    }
}

/// Collects values in the order a [`Decoder`] will ask for them.
#[derive(Default)]
pub struct Encoder {
    /// Low-order bits (12), token (8) and table (11) of each value, and whether it is optional.
    ops: Vec<u32>,
    /// Low-order bits of the values that have more of them.
    wide: Vec<u64>,
}

impl Encoder {
    const EXTRA: u32 = 12;
    const TABLE: u32 = Self::EXTRA + 8;
    const OPTIONAL: u32 = 1 << 31;

    /// Add a value. Optional values can still be left out by [`Encoder::finish`].
    #[inline]
    pub fn put(&mut self, model: &Model, context: usize, value: u64, optional: bool) -> Result<()> {
        let (token, bits, extra) = tokenize(value)?;
        let mut op = (model.map[context] as u32) << Self::TABLE | (token as u32) << Self::EXTRA;
        if bits > Self::EXTRA {
            self.wide.push(extra);
        } else {
            op |= extra as u32;
        }
        self.ops
            .push(op | if optional { Self::OPTIONAL } else { 0 });
        Ok(())
    }

    /// Serialize the collected values and start over.
    pub fn finish(&mut self, model: &Model, skip_optional: bool, out: &mut Vec<u8>) -> Result<()> {
        let mut stack = Stack::default();
        for op in self.ops.drain(..).rev() {
            let token = (op >> Self::EXTRA) as u8 as usize;
            let bits = BASES[token].1;
            let extra = if bits > Self::EXTRA {
                self.wide.pop().expect("every wide value was stored")
            } else {
                (op & ((1 << Self::EXTRA) - 1)) as u64
            };
            if op & Self::OPTIONAL != 0 && skip_optional {
                continue;
            }
            let table = (op & !Self::OPTIONAL) >> Self::TABLE;
            let (start, freq) = model.tables[table as usize].slots[token];
            if freq == 0 {
                bail!("value was not counted when the entropy model was fitted");
            }
            stack.push_bits(extra, bits);
            stack.push(start as u32, freq as u32, SCALE);
        }
        stack.write_all(out);
        Ok(())
    }
}

/// Reads values back. Reading past the end is remembered instead of reported, so that callers can
/// check once per record rather than once per value.
pub struct Decoder<'a> {
    state: u64,
    words: std::slice::Iter<'a, [u8; 4]>,
    overrun: bool,
}

impl<'a> Decoder<'a> {
    pub fn new(bytes: &'a [u8]) -> Result<Self> {
        let (state, words) = split_payload(bytes)?;
        Ok(Self {
            state,
            words: words.iter(),
            overrun: false,
        })
    }

    #[inline]
    fn renormalize(&mut self) {
        if self.state < LOW {
            let word = match self.words.next() {
                Some(&word) => u32::from_le_bytes(word),
                None => {
                    self.overrun = true;
                    0
                }
            };
            self.state = self.state << 32 | word as u64;
        }
    }

    #[inline]
    pub fn get(&mut self, model: &Model, context: usize) -> u64 {
        let slot = self.state as u32 & (TOTAL - 1);
        let symbol = model.tables[model.map[context] as usize].symbols.at(slot);
        self.state = symbol.freq as u64 * (self.state >> SCALE)
            + (slot + symbol.freq as u32 - symbol.end as u32) as u64;
        self.renormalize();
        if symbol.bits == 0 {
            return symbol.base;
        }
        let (mut value, mut done) = (0u64, 0);
        while done < symbol.bits {
            let take = (symbol.bits - done).min(16);
            value |= (self.state & ((1 << take) - 1)) << done;
            self.state >>= take;
            self.renormalize();
            done += take;
        }
        symbol.base + value
    }

    pub fn overrun(&self) -> bool {
        self.overrun
    }

    /// Check that exactly the encoded values were read.
    pub fn finish(self) -> Result<()> {
        if self.overrun || self.state != LOW || !self.words.as_slice().is_empty() {
            bail!("entropy payload does not match its contents");
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// xorshift64*
    fn random(seed: &mut u64) -> u64 {
        *seed ^= *seed >> 12;
        *seed ^= *seed << 25;
        *seed ^= *seed >> 27;
        seed.wrapping_mul(0x2545_f491_4f6c_dd1d)
    }

    #[test]
    fn tokens_partition_the_value_range() {
        let mut next = 0u64;
        for (token, &(base, bits)) in BASES.iter().enumerate() {
            assert_eq!(base, next, "token {token}");
            assert_eq!(tokenize(base).unwrap(), (token as u8, bits, 0));
            let last = base + (1 << bits) - 1;
            assert_eq!(
                tokenize(last).unwrap(),
                (token as u8, bits, (1 << bits) - 1)
            );
            next = last + 1;
        }
        assert_eq!(next, 1 << LIMIT);
        assert!(tokenize(next).is_err());
    }

    #[test]
    fn logarithms_are_accurate() {
        for x in [1u64, 2, 3, 7, 1000, 65_537, 1 << 40, u64::MAX] {
            let error = log2(x) as f64 / 65536.0 - (x as f64).log2();
            assert!(error.abs() < 1e-4, "{x}: {error}");
        }
    }

    #[test]
    fn values_survive_and_similar_contexts_share_tables() {
        let mut seed = 7;
        // Contexts 0..4 follow two different distributions; context 4 is a second column.
        let values: Vec<(usize, u64)> = (0..60_000)
            .map(|_| {
                let context = (random(&mut seed) % 5) as usize;
                let r = random(&mut seed);
                let value = match context {
                    0 | 2 => r % 3,
                    1 | 3 => r % 5_000,
                    _ => r >> (28 + r % 36),
                };
                (context, value)
            })
            .collect();
        let mut histograms = Histograms::new(6);
        for &(context, value) in &values {
            histograms.add(context, value).unwrap();
        }
        let model = Model::fit(&histograms, &[0..4, 4..5, 5..6]).unwrap();
        assert_eq!(model.map[0], model.map[2]);
        assert_eq!(model.map[1], model.map[3]);
        assert_eq!(model.tables.len(), 4);

        let (mut encoder, mut payload) = (Encoder::default(), Vec::new());
        let mut cost = 0;
        for &(context, value) in &values {
            encoder.put(&model, context, value, false).unwrap();
            cost += model.cost(context, value).unwrap();
        }
        encoder.finish(&model, false, &mut payload).unwrap();
        let predicted = (cost >> 19) as i64;
        assert!(
            (payload.len() as i64 - predicted).abs() < 64,
            "{} {predicted}",
            payload.len()
        );

        let mut raw = Vec::new();
        model.write(&mut raw);
        let mut cursor = Cursor::new(&raw);
        let model = Model::read(&mut cursor, 6).unwrap();
        assert!(cursor.is_empty());
        let mut decoder = Decoder::new(&payload).unwrap();
        for &(context, value) in &values {
            assert_eq!(decoder.get(&model, context), value);
        }
        decoder.finish().unwrap();
    }

    #[test]
    fn optional_values_can_be_left_out() {
        let mut seed = 5;
        let values: Vec<(u64, bool)> = (0..5_000)
            .map(|_| {
                let r = random(&mut seed);
                (r >> (28 + r % 36), r & 64 != 0)
            })
            .collect();
        let mut histograms = Histograms::new(1);
        values.iter().for_each(|v| histograms.add(0, v.0).unwrap());
        let mut raw = Vec::new();
        Model::fit(&histograms, std::slice::from_ref(&(0..1)))
            .unwrap()
            .write(&mut raw);
        let model = Model::read(&mut Cursor::new(&raw), 1).unwrap();
        let mut encoder = Encoder::default();
        for skip in [false, true, false] {
            values
                .iter()
                .for_each(|v| encoder.put(&model, 0, v.0, v.1).unwrap());
            let mut payload = Vec::new();
            encoder.finish(&model, skip, &mut payload).unwrap();
            let mut decoder = Decoder::new(&payload).unwrap();
            for v in values.iter().filter(|v| !(skip && v.1)) {
                assert_eq!(decoder.get(&model, 0), v.0);
            }
            decoder.finish().unwrap();
        }
    }

    #[test]
    fn truncation_is_noticed_and_damage_does_not_panic() {
        let mut histograms = Histograms::new(1);
        (0..1000u64).for_each(|v| histograms.add(0, v * v).unwrap());
        let model = Model::fit(&histograms, std::slice::from_ref(&(0..1))).unwrap();
        let (mut encoder, mut payload) = (Encoder::default(), Vec::new());
        (0..1000u64).for_each(|v| encoder.put(&model, 0, v * v, false).unwrap());
        encoder.finish(&model, false, &mut payload).unwrap();
        let mut raw = Vec::new();
        model.write(&mut raw);
        let model = Model::read(&mut Cursor::new(&raw), 1).unwrap();
        let decode = |bytes: &[u8]| -> Result<Vec<u64>> {
            let mut decoder = Decoder::new(bytes)?;
            let values = (0..1000).map(|_| decoder.get(&model, 0)).collect();
            decoder.finish().map(|()| values)
        };
        let expected: Vec<u64> = (0..1000).map(|v| v * v).collect();
        assert_eq!(decode(&payload).unwrap(), expected);
        assert!(decode(&payload[..payload.len() - 4]).is_err());
        assert!(decode(&payload[..payload.len() - 1]).is_err());
        // Flipped low-order bits are legal contents; the container's digests catch them.
        for byte in 0..payload.len() {
            payload[byte] ^= 1;
            assert_ne!(decode(&payload).ok().as_ref(), Some(&expected));
            payload[byte] ^= 1;
        }
    }

    #[test]
    fn stack_operations_invert_each_other() {
        let mut seed = 99;
        let events: Vec<(u32, u32, u32)> = (0..5_000)
            .map(|_| {
                let scale = 1 + (random(&mut seed) % 16) as u32;
                let start = (random(&mut seed) % (1 << scale)) as u32;
                let freq = 1 + (random(&mut seed) % ((1 << scale) - start) as u64) as u32;
                (start, freq, scale)
            })
            .collect();
        let mut stack = Stack::default();
        let mut trail = vec![stack.clone()];
        for (i, &(start, freq, scale)) in events.iter().enumerate() {
            stack.push(start, freq, scale);
            stack.push_bits(i as u64 * 1_000_003, 33);
            if i % 50 == 0 {
                trail.push(stack.clone());
            }
        }
        let mut bytes = Vec::new();
        stack.write(&mut bytes);
        let mut stack = Stack::read(&bytes).unwrap();
        for (i, &(start, freq, scale)) in events.iter().enumerate().rev() {
            if i % 50 == 0 {
                assert_eq!(stack, trail.pop().unwrap());
            }
            assert_eq!(stack.pop_bits(33), i as u64 * 1_000_003);
            assert!((start..start + freq).contains(&stack.peek(scale)));
            stack.pop(start, freq, scale);
        }
        assert!(stack.is_spent());
    }
}
