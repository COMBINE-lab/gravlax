//! Molecule records and the layout of a chunk.
//!
//! A chunk is an independently decodable run of records in archive order. Its values are coded
//! column by column in statistical terms but record by record in the byte stream, so any value may
//! serve as context for the ones after it. The layout is written down once, in [`Walk`], and run
//! by three coders: one counts, one encodes and one decodes. Encoder and decoder cannot disagree
//! about a context because they execute the same code.

use crate::archive::put_varint;
use crate::cell_class::{Bits, RUN_CONTEXTS};
use crate::chain::{ChainDict, Geometry, UNSPLICED};
use crate::chain_index::Stretch;
use crate::entropy::{Decoder, Encoder, Histograms, Model};
use crate::format::{compress, decompress, Cursor};
use crate::terminal_tail::TerminalTailSignal;
use anyhow::{bail, Context, Result};
use rustc_hash::FxHashMap;
use smallvec::SmallVec;
use std::ops::Range;

/// Reads of one splice chain: their number and the one or two extreme placements that stand for
/// them.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct ChainEvidence {
    pub weight: u32,
    pub chain: u32,
    pub pos: u32,
    pub len: u32,
    /// Start and aligned length of the other extreme.
    pub second: Option<(u32, u32)>,
}

/// Reads sharing one multimapper signature.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Signature {
    pub at: Geometry,
    pub pattern: u32,
    pub weight: u32,
}

/// One molecule record.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Molecule {
    pub anchor: u32,
    /// Not part of a chunk: the cell follows from the class.
    pub cell: u32,
    pub class: u32,
    pub reverse: bool,
    /// Introduces its UMI class.
    pub fresh: bool,
    pub chains: SmallVec<[ChainEvidence; 2]>,
    pub signatures: SmallVec<[Signature; 2]>,
    /// Not part of a chunk: terminal tails have sections of their own.
    pub tails: Vec<(u32, TerminalTailSignal)>,
}

/// Records or children one chunk may hold.
const MAX_ITEMS: u64 = 1 << 27;

// ---- Columns ----

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[repr(usize)]
pub enum Column {
    // Which molecule: decodable without the rest.
    Class,
    Anchor,
    Strand,
    Children,
    MoreSignatures,
    // Uniquely mapped reads.
    Weight,
    Recent,
    Rank,
    Span,
    Length,
    // Multimapped reads.
    SignatureStart,
    SignatureRecent,
    SignatureRank,
    SignatureLength,
    Pattern,
    SignatureWeight,
    /// Runs of new classes at one position; coded in the class-to-cell blocks.
    Run,
}

pub const COLUMNS: [(Column, &str, usize); 17] = [
    (Column::Class, "class", 6 * 4 * 16),
    (Column::Anchor, "anchor", 12 * 81),
    (Column::Strand, "strand", 32),
    (Column::Children, "children", 192),
    (Column::MoreSignatures, "children.both", 1),
    (Column::Weight, "reads", 8 * 16 * 9),
    (Column::Recent, "chain.recent", 135),
    (Column::Rank, "chain.rank", 5),
    (Column::Span, "span", 320),
    (Column::Length, "length", 64),
    (Column::SignatureStart, "multi.span", 6),
    (Column::SignatureRecent, "multi.chain.recent", 135),
    (Column::SignatureRank, "multi.chain.rank", 5),
    (Column::SignatureLength, "multi.length", 64),
    (Column::Pattern, "multi.pattern", 12),
    (Column::SignatureWeight, "multi.reads", 48),
    (Column::Run, "cell.runs", RUN_CONTEXTS),
];

const BASES: [usize; COLUMNS.len() + 1] = {
    let mut out = [0; COLUMNS.len() + 1];
    let mut i = 0;
    while i < COLUMNS.len() {
        assert!(COLUMNS[i].0 as usize == i);
        out[i + 1] = out[i] + COLUMNS[i].2;
        i += 1;
    }
    out
};
const CONTEXTS: usize = BASES[COLUMNS.len()];

impl Column {
    pub const fn base(self) -> usize {
        BASES[self as usize]
    }

    /// Belongs to the part that identifies molecules.
    const fn identifies(self) -> bool {
        (self as usize) < Column::Weight as usize
    }
}

fn column_ranges() -> Vec<Range<usize>> {
    BASES.windows(2).map(|w| w[0]..w[1]).collect()
}

/// Archive-wide parameters that decoding any chunk requires.
pub struct Layout {
    /// The most common aligned length; others are stored as deviations from it.
    typical_len: u32,
    pub model: Model,
}

impl Layout {
    pub fn fit(tally: &Tally, typical_len: u32) -> Result<Self> {
        Ok(Self {
            typical_len,
            model: Model::fit(&tally.0, &column_ranges())?,
        })
    }

    pub fn write(&self, out: &mut Vec<u8>) {
        put_varint(out, self.typical_len as u64);
        self.model.write(out);
    }

    pub fn read(c: &mut Cursor<'_>) -> Result<Self> {
        let typical_len = u32::try_from(c.varint()?).context("typical length exceeds u32")?;
        Ok(Self {
            typical_len,
            model: Model::read(c, CONTEXTS)?,
        })
    }
}

/// Moves values between a [`Walk`] and wherever they are counted or stored.
trait Coder {
    const DECODES: bool = false;
    /// Encoders consume `value` and return it; the decoder ignores it and returns the stored one.
    fn code(&mut self, column: Column, context: usize, value: u64) -> Result<u64>;
}

/// Counts what each context sees.
#[derive(Clone)]
pub struct Tally(pub Histograms);

impl Default for Tally {
    fn default() -> Self {
        Self(Histograms::new(CONTEXTS))
    }
}

impl Coder for Tally {
    #[inline(always)]
    fn code(&mut self, column: Column, context: usize, value: u64) -> Result<u64> {
        debug_assert!(context < COLUMNS[column as usize].2, "{column:?} {context}");
        self.0.add(column.base() + context, value)?;
        Ok(value)
    }
}

// ---- The walk over a chunk's records ----

/// What the chunk index says about a chunk.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ChunkHead {
    pub chrom: u32,
    /// Position the first anchor is relative to.
    pub start: u32,
    pub max_anchor: u32,
    pub records: u32,
    /// Classes introduced before this chunk.
    pub class_base: u32,
}

/// The splice chain dictionary, or enough of it for one chunk.
#[derive(Clone, Copy)]
pub struct Chains<'a> {
    pub dict: &'a ChainDict,
    /// Number of entries behind the start of the chunk that it may refer to.
    pub reach: u32,
}

impl<'a> Chains<'a> {
    pub fn all(dict: &'a ChainDict) -> Self {
        Self {
            dict,
            reach: u32::MAX,
        }
    }
}

/// Which of the classes that a chunk introduces begin a run, i.e. are the first new class at their
/// position. Known from the class-to-cell blocks before a chunk is decoded.
#[derive(Clone, Copy)]
pub struct Starts<'a> {
    bits: &'a Bits,
    first: usize,
    len: usize,
}

impl<'a> Starts<'a> {
    pub fn new(bits: &'a Bits, range: Range<usize>) -> Result<Self> {
        if range.start > range.end || range.end > bits.len() {
            bail!("chunk introduces UMI classes beyond the archive's");
        }
        Ok(Self {
            bits,
            first: range.start,
            len: range.len(),
        })
    }

    #[inline]
    fn get(&self, index: usize) -> Option<bool> {
        (index < self.len).then(|| self.bits.get(self.first + index))
    }
}

/// Bit length, a logarithmic size class.
#[inline]
fn size(value: u64) -> usize {
    (u64::BITS - value.leading_zeros()) as usize
}

/// Size class of a back reference or deviation as context for the next one.
#[inline]
fn coarse(value: u64) -> usize {
    match value {
        0 => 0,
        1..=4 => 1,
        5..=16 => 2,
        _ => 3,
    }
}

#[inline]
fn offset(base: u32, delta: u64) -> Result<u32> {
    u32::try_from(delta)
        .ok()
        .and_then(|d| base.checked_add(d))
        .context("position exceeds u32")
}

/// Exponentially weighted mean of small counts, in 1/256.
#[derive(Clone, Copy)]
struct Mean(i32);

impl Mean {
    fn add(&mut self, value: u32) {
        self.0 += (((value.min(255) as i32) << 8) - self.0) / 24;
    }

    fn level(self) -> usize {
        const STEPS: [i32; 15] = [
            272, 288, 307, 333, 371, 410, 461, 512, 589, 691, 819, 1024, 1280, 1664, 2304,
        ];
        STEPS.partition_point(|&s| s <= self.0)
    }
}

/// The first dictionary entry whose first donor lies beyond a position identifies the set of
/// splice chains a read starting there can use. Reads of one slot tend to use few of them.
struct Slot {
    /// Rank of the last chain, capped; [`Slot::NEW`] before the first.
    last: usize,
    /// Chains by recency.
    recent: SmallVec<[u32; 6]>,
}

impl Slot {
    const NEW: usize = 8;
    /// Recency symbol of a chain that is not listed; also the capacity of the list.
    const UNLISTED: usize = 31;
}

/// Aligned lengths near the current position.
#[derive(Clone, Copy, Default)]
struct LengthState([(u32, usize); 2]);

/// Contexts carried from record to record. One method per group of columns codes them in either
/// direction.
struct Walk<'a> {
    typical_len: u32,
    donors: &'a [u32],
    /// First entry whose first donor lies beyond the current anchor.
    cursor: usize,
    /// End of the entries that the chunk may refer to.
    chains_end: usize,
    /// First entry behind the start of the chunk, and the end of those that values or contexts
    /// have depended on so far.
    used: Range<usize>,
    starts: Starts<'a>,
    introduced: usize,
    anchor: u32,
    next_class: u32,
    /// The anchor has moved since a class was last introduced.
    moved: bool,
    /// The current record shares its anchor with the previous one.
    here: bool,
    fresh_history: usize,
    gaps: [usize; 2],
    strands: usize,
    children: [usize; 2],
    last_children: usize,
    /// Children a decoder may still accept.
    budget: u64,

    slots: [FxHashMap<u32, Slot>; 2],
    weights: [Mean; 2],
    /// Sum and number of counts at the current anchor.
    pile: (u32, u32),
    /// Farthest recent start on each strand, and how long ago it was seen.
    farthest: [(u32, u32); 2],
    lengths: [LengthState; 2],
    signature_weights: [Mean; 2],
    next_pattern: u32,
    last_pattern: usize,
}

impl<'a> Walk<'a> {
    fn new(
        typical_len: u32,
        head: &ChunkHead,
        chains: Chains<'a>,
        starts: Starts<'a>,
        pattern_base: u32,
    ) -> Self {
        let range = chains.dict.chrom_range(head.chrom);
        let donors = chains.dict.first_donors();
        let cursor = range.start + donors[range.clone()].partition_point(|&d| d <= head.start);
        Self {
            typical_len,
            donors,
            cursor,
            chains_end: range.end.min(cursor.saturating_add(chains.reach as usize)),
            used: cursor..cursor,
            starts,
            introduced: 0,
            anchor: head.start,
            next_class: head.class_base,
            moved: false,
            here: false,
            fresh_history: 0,
            gaps: [0; 2],
            strands: 0,
            children: [0; 2],
            last_children: 0,
            budget: u64::MAX,
            slots: Default::default(),
            weights: [Mean(256); 2],
            pile: (0, 0),
            farthest: [(0, 0); 2],
            lengths: Default::default(),
            signature_weights: [Mean(256); 2],
            next_pattern: pattern_base,
            last_pattern: 0,
        }
    }

    /// Class, anchor, strand and number of children.
    #[inline(always)]
    fn identity<C: Coder>(&mut self, c: &mut C, m: &mut Molecule) -> Result<()> {
        // While the next new class continues a run, no record can leave the current anchor.
        let hint = self.starts.get(self.introduced).map_or(2, usize::from);
        let magnitude = size(self.next_class as u64).clamp(12, 27) - 12;
        let context = ((hint * 2 + self.moved as usize) * 4 + self.fresh_history) * 16 + magnitude;
        let back = if m.fresh {
            0
        } else {
            self.next_class.wrapping_sub(m.class)
        };
        let back = c.code(Column::Class, context, back as u64)?;
        m.fresh = back == 0;
        if m.fresh {
            if hint == 2 {
                bail!("chunk introduces more UMI classes than its index declares");
            }
            m.class = self.next_class;
        } else {
            m.class = u32::try_from(back)
                .ok()
                .and_then(|back| self.next_class.checked_sub(back))
                .context("UMI class reference precedes the first class")?;
        }

        let state = (hint * 2 + m.fresh as usize) * 2 + self.moved as usize;
        let context = (state * 9 + self.gaps[0]) * 9 + self.gaps[1];
        let gap = c.code(
            Column::Anchor,
            context,
            m.anchor.wrapping_sub(self.anchor) as u64,
        )?;
        m.anchor = offset(self.anchor, gap)?;
        self.anchor = m.anchor;
        self.here = gap == 0;
        self.gaps = [size(gap).min(8), self.gaps[0]];
        self.moved = !m.fresh && (self.moved || gap > 0);
        self.fresh_history = (self.fresh_history << 1 | m.fresh as usize) & 3;
        if m.fresh {
            self.introduced += 1;
            self.next_class = self
                .next_class
                .checked_add(1)
                .context("UMI class id overflow")?;
        }

        let context = (self.strands * 2 + self.here as usize) * 2 + m.fresh as usize;
        m.reverse = match c.code(Column::Strand, context, m.reverse as u64)? {
            0 => false,
            1 => true,
            _ => bail!("record strand is malformed"),
        };
        let strand = m.reverse as usize;
        self.strands = (self.strands << 1 | strand) & 7;

        let (chains, signatures) = (m.chains.len() as u64, m.signatures.len() as u64);
        let value = match (chains, signatures) {
            (0, n) => n.wrapping_mul(3).wrapping_sub(2),
            (n, 0) => 3 * n - 3,
            (n, _) => 3 * n - 1,
        };
        if !C::DECODES && chains + signatures == 0 {
            bail!("a molecule record needs at least one alignment");
        }
        let context = ((self.children[strand] * 4 + self.last_children) * 2 + self.here as usize)
            * 2
            + m.fresh as usize;
        let value = c.code(Column::Children, context, value)?;
        self.children[strand] = value.min(11) as usize;
        self.last_children = value.min(3) as usize;
        let n = value / 3 + 1;
        let (chains, signatures) = match value % 3 {
            0 => (n, 0),
            1 => (0, n),
            _ => (
                n,
                c.code(Column::MoreSignatures, 0, signatures.wrapping_sub(1))?
                    .saturating_add(1),
            ),
        };
        if C::DECODES {
            self.budget = chains
                .checked_add(signatures)
                .and_then(|n| self.budget.checked_sub(n))
                .context("chunk holds more alignments than it declares")?;
            // What an entry held before does not matter: every field gets decoded.
            m.chains.resize(chains as usize, Default::default());
            m.signatures.resize(signatures as usize, Default::default());
        }
        Ok(())
    }

    /// First entry whose first donor lies beyond `pos`, which is at or after the anchor.
    #[inline]
    fn slot(&self, pos: u32) -> usize {
        let donors = &self.donors[self.cursor..self.chains_end];
        let mut reach = 1;
        while reach <= donors.len() && donors[reach - 1] <= pos {
            reach *= 2;
        }
        let low = reach / 2;
        let high = reach.min(donors.len()).max(low);
        self.cursor + low + donors[low..high].partition_point(|&d| d <= pos)
    }

    /// Splice chain of a read starting at `pos`. `which` separates uniquely mapped reads from
    /// multimapped ones, and `before` tells whether the record's previous child was spliced.
    #[inline(always)]
    fn chain<C: Coder>(
        &mut self,
        c: &mut C,
        which: usize,
        pos: u32,
        chain: u32,
        before: usize,
    ) -> Result<u32> {
        let (recency, ranks) = if which == 0 {
            (Column::Recent, Column::Rank)
        } else {
            (Column::SignatureRecent, Column::SignatureRank)
        };
        let first = self.slot(pos);
        let reachable = self.donors[first..self.chains_end]
            .iter()
            .take(4)
            .take_while(|&&d| d - pos < self.typical_len)
            .count();
        if !C::DECODES {
            self.used.end = self.used.end.max(first + reachable).max(chain as usize);
        }
        let slot = self.slots[which]
            .entry(first as u32)
            .or_insert_with(|| Slot {
                last: Slot::NEW,
                recent: SmallVec::new(),
            });
        let context = (reachable * 9 + slot.last) * 3 + before;
        let listed = slot
            .recent
            .iter()
            .position(|&r| r == chain)
            .unwrap_or(Slot::UNLISTED);
        let listed = c.code(recency, context, listed as u64)? as usize;
        let chain = if listed < Slot::UNLISTED {
            if listed >= slot.recent.len() {
                bail!("splice chain reference is malformed");
            }
            slot.recent.remove(listed)
        } else {
            // A decoder's `chain` is left over from an earlier record.
            let rank = if C::DECODES || chain == UNSPLICED {
                0
            } else {
                (chain as u64)
                    .checked_sub(first as u64)
                    .filter(|&rank| rank > 0)
                    .context("alignment starts after the first donor of its splice chain")?
            };
            let rank = c.code(ranks, reachable, rank)?;
            if rank > (self.chains_end - first) as u64 {
                bail!("splice chain is not listed for this chromosome");
            }
            if rank == 0 {
                UNSPLICED
            } else {
                (first as u64 + rank) as u32
            }
        };
        slot.recent.truncate(Slot::UNLISTED - 1);
        slot.recent.insert(0, chain);
        slot.last = if chain == UNSPLICED {
            0
        } else {
            (chain as usize - first).min(7)
        };
        Ok(chain)
    }

    /// Aligned length of a read; `role` separates kinds of reads that are clipped differently.
    #[inline(always)]
    fn length<C: Coder>(
        &mut self,
        c: &mut C,
        which: usize,
        role: usize,
        strand: usize,
        pos: u32,
        len: u32,
    ) -> Result<u32> {
        let column = if which == 0 {
            Column::Length
        } else {
            Column::SignatureLength
        };
        let (last_pos, last) = self.lengths[which].0[strand];
        let context = ((role * 2 + strand) * 2 + (last_pos == pos) as usize) * 4 + last;
        let deviation = len as i64 - self.typical_len as i64;
        let value = c.code(column, context, (deviation << 1 ^ deviation >> 63) as u64)?;
        self.lengths[which].0[strand] = (pos, coarse(value));
        let deviation = (value >> 1) as i64 ^ -(value as i64 & 1);
        u32::try_from(self.typical_len as i64 + deviation).context("aligned length is malformed")
    }

    /// Distance from `base` to a later start on the same strand.
    #[inline(always)]
    fn span<C: Coder>(
        &self,
        c: &mut C,
        second: bool,
        strand: usize,
        weight: u32,
        base: u32,
        pos: u32,
    ) -> Result<u32> {
        let room = size(self.farthest[strand].0.saturating_sub(base) as u64).min(15);
        let support = size(weight as u64).min(4);
        let context = (((second as usize) * 5 + support) * 16 + room) * 2 + strand;
        offset(
            base,
            c.code(Column::Span, context, pos.wrapping_sub(base) as u64)?,
        )
    }

    fn visited(&mut self, strand: usize, pos: u32) {
        let (farthest, age) = &mut self.farthest[strand];
        *age += 1;
        if pos >= *farthest || *age > 64 {
            (*farthest, *age) = (pos, 0);
        }
    }

    /// Everything about a record's reads.
    #[inline(always)]
    fn alignments<C: Coder>(&mut self, c: &mut C, m: &mut Molecule) -> Result<()> {
        let anchor = m.anchor;
        while self.cursor < self.chains_end && self.donors[self.cursor] <= anchor {
            self.cursor += 1;
        }
        if !self.here {
            self.pile = (0, 0);
        }
        let strand = m.reverse as usize;
        let alone = m.chains.is_empty();
        let n = m.chains.len().min(4);
        let (mut at, mut before) = (anchor, 2);
        for (i, e) in m.chains.iter_mut().enumerate() {
            let pile = match self.pile {
                (_, 0) => 0,
                (sum, n) => {
                    const STEPS: [u32; 7] = [307, 384, 486, 614, 794, 1075, 1536];
                    let mean = ((sum as u64) << 8) / n as u64;
                    1 + STEPS.partition_point(|&s| s as u64 <= mean)
                }
            };
            let role = (n - 1) * 2 + (i > 0) as usize;
            let context = (role * 16 + self.weights[strand].level()) * 9 + pile;
            let value = (e.weight as u64) << 1 | e.second.is_some() as u64;
            let value = c.code(Column::Weight, context, value)?;
            e.weight = u32::try_from(value >> 1).context("read count exceeds u32")?;
            self.weights[strand].add(e.weight);
            if i == 0 {
                self.pile.0 = self.pile.0.saturating_add(e.weight.min(255));
                self.pile.1 = self.pile.1.saturating_add(1);
            }

            // A record is anchored at its first start.
            if i == 0 {
                if !C::DECODES && e.pos != anchor {
                    bail!("the first alignment of a record defines its anchor");
                }
                e.pos = anchor;
            } else {
                e.pos = self.span(c, false, strand, e.weight, at, e.pos)?;
            }
            at = e.pos;
            e.chain = self.chain(c, 0, e.pos, e.chain, before)?;
            before = (e.chain != UNSPLICED) as usize;
            e.len = self.length(c, 0, before, strand, e.pos, e.len)?;
            self.visited(strand, e.pos);
            if value & 1 != 0 {
                let (pos, len) = e.second.unwrap_or_default();
                let pos = self.span(c, true, strand, e.weight, e.pos, pos)?;
                let len = self.length(c, 0, 2 + before, strand, pos, len)?;
                self.visited(strand, pos);
                e.second = Some((pos, len));
            } else {
                e.second = None;
            }
        }

        let n = m.signatures.len().min(3);
        let (mut at, mut before) = (anchor, 2);
        for (i, s) in m.signatures.iter_mut().enumerate() {
            let role = (n - 1) * 2 + (i > 0) as usize;
            if i == 0 && alone {
                if !C::DECODES && s.at.pos != anchor {
                    bail!("the first alignment of a record defines its anchor");
                }
                s.at.pos = anchor;
            } else {
                let delta = s.at.pos.wrapping_sub(at);
                s.at.pos = offset(at, c.code(Column::SignatureStart, role, delta as u64)?)?;
            }
            at = s.at.pos;
            s.at.chain = self.chain(c, 1, at, s.at.chain, before)?;
            before = (s.at.chain != UNSPLICED) as usize;
            s.at.len = self.length(c, 1, before, strand, at, s.at.len)?;

            let back = self.next_pattern.wrapping_sub(s.pattern);
            let back = c.code(Column::Pattern, self.last_pattern * 3 + n - 1, back as u64)?;
            self.last_pattern = coarse(back);
            s.pattern = u32::try_from(back)
                .ok()
                .and_then(|back| self.next_pattern.checked_sub(back))
                .context("multimapper pattern reference is malformed")?;
            if back == 0 {
                self.next_pattern = self
                    .next_pattern
                    .checked_add(1)
                    .context("multimapper pattern id overflow")?;
            }
            let context = (n - 1) * 16 + self.signature_weights[strand].level();
            s.weight = u32::try_from(c.code(Column::SignatureWeight, context, s.weight as u64)?)
                .context("read count exceeds u32")?;
            self.signature_weights[strand].add(s.weight);
        }
        Ok(())
    }

    fn stretch(&self) -> Stretch {
        Stretch {
            first: self.used.start as u32,
            len: self.used.len() as u32,
        }
    }

    fn record<C: Coder>(&mut self, c: &mut C, m: &mut Molecule) -> Result<()> {
        self.identity(c, m)?;
        self.alignments(c, m)
    }

    fn finish(&self) -> Result<()> {
        if self.introduced != self.starts.len {
            bail!("chunk introduces fewer UMI classes than its index declares");
        }
        Ok(())
    }
}

// ---- Counting and encoding ----

/// Counts a chunk's values so that a [`Layout`] can be fitted.
pub struct Counting<'a> {
    walk: Walk<'a>,
    tally: &'a mut Tally,
}

impl<'a> Counting<'a> {
    pub fn new(
        tally: &'a mut Tally,
        typical_len: u32,
        head: &ChunkHead,
        chains: &'a ChainDict,
        starts: Starts<'a>,
        pattern_base: u32,
    ) -> Self {
        Self {
            walk: Walk::new(typical_len, head, Chains::all(chains), starts, pattern_base),
            tally,
        }
    }

    pub fn record(&mut self, m: &mut Molecule) -> Result<()> {
        self.walk.record(self.tally, m)
    }

    /// The dictionary entries that decoding the records so far depends on.
    pub fn stretch(&self) -> Stretch {
        self.walk.stretch()
    }
}

/// Coded size per column in bits, for reports.
pub type ColumnBits = [f64; COLUMNS.len()];

struct Output<'a> {
    model: &'a Model,
    /// Identity and alignment columns.
    parts: [Encoder; 2],
    /// Pattern references repeat in long sequences, which a dictionary coder may exploit better.
    patterns: Vec<u8>,
    /// Coded size per column in 1/65536 bits.
    costs: [u64; COLUMNS.len()],
}

impl Coder for Output<'_> {
    #[inline(always)]
    fn code(&mut self, column: Column, context: usize, value: u64) -> Result<u64> {
        let context = column.base() + context;
        self.costs[column as usize] += self.model.cost(context, value)?;
        let optional = column == Column::Pattern;
        if optional {
            put_varint(&mut self.patterns, value);
        }
        self.parts[!column.identifies() as usize].put(self.model, context, value, optional)?;
        Ok(value)
    }
}

/// Encodes one chunk.
pub struct Encoding<'a> {
    walk: Walk<'a>,
    output: Output<'a>,
    pattern_base: u32,
    children: u64,
    records: u64,
}

impl<'a> Encoding<'a> {
    pub fn new(
        layout: &'a Layout,
        head: &ChunkHead,
        chains: &'a ChainDict,
        starts: Starts<'a>,
        pattern_base: u32,
    ) -> Self {
        Self {
            walk: Walk::new(
                layout.typical_len,
                head,
                Chains::all(chains),
                starts,
                pattern_base,
            ),
            output: Output {
                model: &layout.model,
                parts: Default::default(),
                patterns: Vec::new(),
                costs: [0; COLUMNS.len()],
            },
            pattern_base,
            children: 0,
            records: 0,
        }
    }

    pub fn record(&mut self, m: &mut Molecule) -> Result<()> {
        self.records += 1;
        self.children += (m.chains.len() + m.signatures.len()) as u64;
        self.walk.record(&mut self.output, m)
    }

    /// Bits that each column takes so far, with all pattern references coded by the model.
    fn column_bits(&self) -> ColumnBits {
        self.output.costs.map(|cost| cost as f64 / 65536.0)
    }

    /// Serialize the chunk; `level` is the zstd level for pattern references.
    pub fn finish(mut self, level: i32) -> Result<(Vec<u8>, ColumnBits)> {
        self.walk.finish()?;
        if self.children > MAX_ITEMS || self.records > MAX_ITEMS {
            bail!("a chunk holds too many alignments");
        }
        let mut bits = self.column_bits();
        let output = &mut self.output;
        let packed = compress(&output.patterns, level)?;
        let pack = 8.0 * (packed.len() as f64) < bits[Column::Pattern as usize];
        let mut out = Vec::new();
        put_varint(&mut out, self.walk.introduced as u64);
        put_varint(&mut out, self.children);
        put_varint(&mut out, self.pattern_base as u64);
        let mut payload = Vec::new();
        for part in &mut output.parts {
            payload.clear();
            part.finish(output.model, pack, &mut payload)?;
            put_varint(&mut out, payload.len() as u64);
            out.extend_from_slice(&payload);
        }
        if pack {
            put_varint(&mut out, output.patterns.len() as u64);
            out.extend_from_slice(&packed);
            bits[Column::Pattern as usize] = 8.0 * packed.len() as f64;
        }
        Ok((out, bits))
    }
}

/// Bits that each column takes in an encoded chunk, found by encoding its records again.
pub fn column_bits(
    raw: &[u8],
    head: &ChunkHead,
    layout: &Layout,
    chains: Chains<'_>,
    starts: Starts<'_>,
) -> Result<ColumnBits> {
    let mut c = Cursor::new(raw);
    let [_, _, pattern_base] = [c.varint()?, c.varint()?, c.varint()?];
    let pattern_base = u32::try_from(pattern_base).context("chunk pattern base exceeds u32")?;
    let mut encoding = Encoding::new(layout, head, chains.dict, starts, pattern_base);
    decode(raw, head, Detail::Full, layout, chains, starts, |m| {
        encoding.record(m)
    })?;
    let mut bits = encoding.column_bits();
    for _ in 0..2 {
        let len = usize::try_from(c.varint()?).context("chunk is malformed")?;
        c.take(len)?;
    }
    if !c.is_empty() {
        c.varint()?;
        bits[Column::Pattern as usize] = 8.0 * (raw.len() - c.position()) as f64;
    }
    Ok(bits)
}

/// Follows known records without coding them.
struct Following;

impl Coder for Following {
    #[inline(always)]
    fn code(&mut self, _: Column, _: usize, value: u64) -> Result<u64> {
        Ok(value)
    }
}

/// The dictionary entries that decoding a chunk depends on, found by decoding it.
pub fn stretch(
    raw: &[u8],
    head: &ChunkHead,
    layout: &Layout,
    chains: Chains<'_>,
    starts: Starts<'_>,
) -> Result<Stretch> {
    let mut c = Cursor::new(raw);
    let [_, _, pattern_base] = [c.varint()?, c.varint()?, c.varint()?];
    let pattern_base = u32::try_from(pattern_base).context("chunk pattern base exceeds u32")?;
    let all = Chains::all(chains.dict);
    let mut walk = Walk::new(layout.typical_len, head, all, starts, pattern_base);
    decode(raw, head, Detail::Full, layout, chains, starts, |m| {
        walk.record(&mut Following, m)
    })?;
    Ok(walk.stretch())
}

// ---- Decoding ----

struct Input<'a> {
    model: &'a Model,
    parts: [Decoder<'a>; 2],
    patterns: Option<Cursor<'a>>,
}

impl Coder for Input<'_> {
    const DECODES: bool = true;

    #[inline(always)]
    fn code(&mut self, column: Column, context: usize, _: u64) -> Result<u64> {
        if column == Column::Pattern {
            if let Some(patterns) = &mut self.patterns {
                return patterns.varint();
            }
        }
        let part = &mut self.parts[!column.identifies() as usize];
        Ok(part.get(self.model, column.base() + context))
    }
}

/// What to decode of each record.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Detail {
    /// Class, anchor, strand and number of children only.
    Identity,
    Full,
}

/// Number of UMI classes a chunk introduces, which [`decode`] needs to know the starts of.
pub fn introduced(raw: &[u8]) -> Result<u32> {
    u32::try_from(Cursor::new(raw).varint()?).context("chunk class count exceeds u32")
}

/// Decode a chunk, handing each record to `visit`. The record is reused between calls.
pub fn decode(
    raw: &[u8],
    head: &ChunkHead,
    detail: Detail,
    layout: &Layout,
    chains: Chains<'_>,
    starts: Starts<'_>,
    mut visit: impl FnMut(&mut Molecule) -> Result<()>,
) -> Result<()> {
    let mut c = Cursor::new(raw);
    if c.varint()? != starts.len as u64 {
        bail!("chunk introduces another number of UMI classes than its index declares");
    }
    let children = c.varint()?;
    let pattern_base = u32::try_from(c.varint()?).context("chunk pattern base exceeds u32")?;
    if children > MAX_ITEMS || head.records as u64 > children {
        bail!("chunk declares an impossible number of alignments");
    }
    let mut part = || {
        let len = usize::try_from(c.varint()?).context("chunk is malformed")?;
        c.take(len)
    };
    let parts = [Decoder::new(part()?)?, Decoder::new(part()?)?];
    let patterns = if c.is_empty() || detail == Detail::Identity {
        None
    } else {
        let len = c.varint()?;
        if len > 10 * children {
            bail!("chunk pattern references are malformed");
        }
        Some(decompress(&raw[c.position()..], len as usize)?)
    };
    let mut input = Input {
        model: &layout.model,
        parts,
        patterns: patterns.as_deref().map(Cursor::new),
    };
    let mut walk = Walk::new(layout.typical_len, head, chains, starts, pattern_base);
    walk.budget = children;
    let mut m = Molecule::default();
    for _ in 0..head.records {
        walk.identity(&mut input, &mut m)?;
        if detail == Detail::Full {
            walk.alignments(&mut input, &mut m)?;
        }
        if input.parts.iter().any(Decoder::overrun) {
            bail!("chunk ends before its last record");
        }
        visit(&mut m)?;
    }
    walk.finish()?;
    let Input {
        parts: [identity, alignments],
        patterns,
        ..
    } = input;
    identity.finish()?;
    if detail == Detail::Full {
        alignments.finish()?;
    }
    if walk.budget != 0
        || patterns.is_some_and(|p| !p.is_empty())
        || (head.records > 0 && walk.anchor != head.max_anchor)
    {
        bail!("chunk contents disagree with its index");
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Random(u64);

    impl Random {
        fn below(&mut self, n: u32) -> u32 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((self.0 >> 33) % n as u64) as u32
        }

        fn once_in(&mut self, n: u32) -> bool {
            self.below(n) == 0
        }
    }

    const CHROM: u32 = 1;

    fn chains() -> ChainDict {
        let mut chains = ChainDict::default();
        chains.push(0, &[(50, 80)]).unwrap();
        for donor in (100..4000).step_by(100) {
            chains.push(CHROM, &[(donor, donor + 40)]).unwrap();
            chains
                .push(CHROM, &[(donor, donor + 40), (donor + 60, donor + 70)])
                .unwrap();
        }
        chains.push(2, &[(7, 9)]).unwrap();
        chains
    }

    /// A start at or after `from`, a chain that can start there, and a length.
    fn placement(r: &mut Random, chains: &ChainDict, from: u32) -> Geometry {
        let pos = from + if r.once_in(3) { r.below(90) } else { 0 };
        let usable: Vec<u32> = (1..=chains.len() as u32)
            .filter(|&c| chains.chrom(c) == Some(CHROM))
            .filter(|&c| (pos + 1..pos + 250).contains(&chains.introns(c)[0].0))
            .collect();
        let spliced = !usable.is_empty() && r.once_in(3);
        let chain = if spliced {
            usable[r.below(usable.len() as u32) as usize]
        } else {
            UNSPLICED
        };
        Geometry {
            pos,
            chain,
            len: if r.once_in(5) { 60 + r.below(60) } else { 91 },
        }
    }

    struct Sample {
        head: ChunkHead,
        records: Vec<Molecule>,
        classes: Range<usize>,
        pattern_base: u32,
    }

    /// Consecutive chunks, and which classes start a run.
    fn samples(r: &mut Random, chains: &ChainDict, sizes: &[u32]) -> (Vec<Sample>, Bits) {
        let (mut bits, mut classes, mut patterns) = (Bits::default(), 0u32, 0u32);
        let samples = sizes.iter().map(|&n| {
            let start = r.below(1000);
            let (mut anchor, mut run_open) = (start, false);
            let (class_base, pattern_base) = (classes, patterns);
            let mut records = Vec::new();
            for _ in 0..n {
                if r.once_in(2) {
                    let reach = if r.once_in(20) { 500 } else { 6 };
                    let step = r.below(reach);
                    anchor += step;
                    run_open &= step == 0;
                }
                let fresh = classes == 0 || !r.once_in(6);
                let class = if fresh { classes } else { r.below(classes) };
                if fresh {
                    bits.push(!run_open);
                    run_open = true;
                    classes += 1;
                }
                let mut m = Molecule {
                    anchor,
                    class,
                    fresh,
                    reverse: r.once_in(2),
                    ..Default::default()
                };
                let (n_chains, n_signatures) = match r.below(8) {
                    0 => (0, 1 + r.below(3)),
                    1 => (1 + r.below(5), 1 + r.below(2)),
                    _ => (1 + r.below(2), 0),
                };
                let mut at = anchor;
                for i in 0..n_chains {
                    let mut g = placement(r, chains, at);
                    if i == 0 {
                        g = Geometry {
                            pos: anchor,
                            chain: UNSPLICED,
                            ..g
                        };
                    }
                    at = g.pos;
                    let second = r
                        .once_in(3)
                        .then(|| (g.pos + r.below(200), 91 - r.below(4)));
                    let weight = 1 + second.is_some() as u32 + r.below(3) * r.below(200);
                    m.chains.push(ChainEvidence {
                        weight,
                        chain: g.chain,
                        pos: at,
                        len: g.len,
                        second,
                    });
                }
                at = anchor;
                for i in 0..n_signatures {
                    let mut g = placement(r, chains, at);
                    if i == 0 && n_chains == 0 {
                        g = Geometry {
                            pos: anchor,
                            chain: UNSPLICED,
                            ..g
                        };
                    }
                    at = g.pos;
                    let new = patterns == 0 || r.once_in(2);
                    let pattern = if new { patterns } else { r.below(patterns) };
                    patterns += new as u32;
                    m.signatures.push(Signature {
                        at: g,
                        pattern,
                        weight: 1 + r.below(4),
                    });
                }
                records.push(m);
            }
            let head = ChunkHead {
                chrom: CHROM,
                start,
                max_anchor: anchor,
                records: n,
                class_base,
            };
            Sample {
                head,
                records,
                classes: class_base as usize..classes as usize,
                pattern_base,
            }
        });
        (samples.collect(), bits)
    }

    /// Encode with a layout fitted to the samples. Returns the layout as read back from bytes, and
    /// each chunk with the sizes of its columns.
    fn encode(
        samples: &mut [Sample],
        chains: &ChainDict,
        bits: &Bits,
    ) -> (Layout, Vec<(Vec<u8>, ColumnBits)>) {
        let mut tally = Tally::default();
        for s in samples.iter_mut() {
            let starts = Starts::new(bits, s.classes.clone()).unwrap();
            let mut counting =
                Counting::new(&mut tally, 91, &s.head, chains, starts, s.pattern_base);
            s.records
                .iter_mut()
                .for_each(|m| counting.record(m).unwrap());
        }
        let layout = Layout::fit(&tally, 91).unwrap();
        let chunks = samples.iter_mut().map(|s| {
            let starts = Starts::new(bits, s.classes.clone()).unwrap();
            let mut encoding = Encoding::new(&layout, &s.head, chains, starts, s.pattern_base);
            s.records
                .iter_mut()
                .for_each(|m| encoding.record(m).unwrap());
            encoding.finish(3).unwrap()
        });
        let chunks = chunks.collect();
        let mut raw = Vec::new();
        layout.write(&mut raw);
        (Layout::read(&mut Cursor::new(&raw)).unwrap(), chunks)
    }

    fn decoded(
        raw: &[u8],
        s: &Sample,
        detail: Detail,
        layout: &Layout,
        chains: Chains<'_>,
        starts: Starts<'_>,
    ) -> Result<Vec<Molecule>> {
        let mut out = Vec::new();
        decode(raw, &s.head, detail, layout, chains, starts, |m| {
            out.push(m.clone());
            Ok(())
        })?;
        Ok(out)
    }

    #[test]
    fn chunks_decode_to_the_records_they_were_made_from() {
        let chains = chains();
        for seed in 0..20 {
            let mut r = Random(seed);
            // Few and many pattern references exercise both ways of storing them.
            let (mut samples, bits) = samples(&mut r, &chains, &[1, 700, 0, 40, 3000]);
            let (layout, chunks) = encode(&mut samples, &chains, &bits);
            for (s, (raw, sizes)) in samples.iter().zip(&chunks) {
                assert_eq!(introduced(raw).unwrap() as usize, s.classes.len());
                let starts = Starts::new(&bits, s.classes.clone()).unwrap();
                let dict = Chains::all(&chains);
                let measured = column_bits(raw, &s.head, &layout, dict, starts).unwrap();
                assert_eq!(&measured, sizes);
                let all = decoded(raw, s, Detail::Full, &layout, dict, starts).unwrap();
                assert_eq!(all, s.records);
                let brief = decoded(raw, s, Detail::Identity, &layout, dict, starts).unwrap();
                assert_eq!(brief.len(), s.records.len());
                for (a, b) in brief.iter().zip(&s.records) {
                    assert_eq!(
                        (
                            a.anchor,
                            a.class,
                            a.reverse,
                            a.fresh,
                            a.chains.len(),
                            a.signatures.len()
                        ),
                        (
                            b.anchor,
                            b.class,
                            b.reverse,
                            b.fresh,
                            b.chains.len(),
                            b.signatures.len()
                        )
                    );
                }
            }
        }
    }

    #[test]
    fn a_chunk_decodes_with_the_chains_it_depends_on() {
        let chains = chains();
        let mut r = Random(5);
        for sizes in [[1, 40, 900], [0, 300, 7]] {
            let (mut samples, bits) = samples(&mut r, &chains, &sizes);
            let (layout, chunks) = encode(&mut samples, &chains, &bits);
            for (s, (raw, _)) in samples.iter().zip(&chunks) {
                let starts = Starts::new(&bits, s.classes.clone()).unwrap();
                let Stretch { first, len } =
                    stretch(raw, &s.head, &layout, Chains::all(&chains), starts).unwrap();
                let part = chains.part(first as usize..(first + len) as usize);
                let few = Chains {
                    dict: &part,
                    reach: len,
                };
                let mut found = decoded(raw, s, Detail::Full, &layout, few, starts).unwrap();
                // Chains are numbered from the start of the part.
                for m in &mut found {
                    let chains = m.chains.iter_mut().map(|e| &mut e.chain);
                    let signatures = m.signatures.iter_mut().map(|s| &mut s.at.chain);
                    for chain in chains.chain(signatures).filter(|c| **c != UNSPLICED) {
                        *chain += first;
                    }
                }
                assert_eq!(found, s.records);
            }
        }
    }

    /// Archives are authenticated, but a decoder must also survive bytes that no writer produced.
    #[test]
    fn damaged_chunks_are_errors_and_not_panics() {
        let chains = chains();
        let mut r = Random(99);
        let (mut samples, bits) = samples(&mut r, &chains, &[400]);
        let (layout, chunks) = encode(&mut samples, &chains, &bits);
        let (s, raw) = (&samples[0], &chunks[0].0);
        let starts = Starts::new(&bits, s.classes.clone()).unwrap();
        let read = |raw: &[u8], s: &Sample, starts| {
            decoded(raw, s, Detail::Full, &layout, Chains::all(&chains), starts)
        };
        for end in 0..raw.len() {
            assert!(read(&raw[..end], s, starts).is_err(), "cut at {end}");
        }
        let mut noticed = 0;
        for _ in 0..2000 {
            let mut bad = raw.clone();
            bad[r.below(raw.len() as u32) as usize] ^= 1 << r.below(8);
            match read(&bad, s, starts) {
                Err(_) => noticed += 1,
                Ok(records) => assert_ne!(records, s.records),
            }
        }
        // The rest decodes to other values, which only the checksums of an archive can reveal.
        assert!(noticed > 1000, "{noticed}");

        // An index that disagrees with the chunk.
        let with = |change: &dyn Fn(&mut ChunkHead)| {
            let mut head = s.head;
            change(&mut head);
            let (records, classes) = (Vec::new(), s.classes.clone());
            read(
                raw,
                &Sample {
                    head,
                    records,
                    classes,
                    pattern_base: 0,
                },
                starts,
            )
        };
        assert!(with(&|_| ()).is_ok());
        assert!(with(&|h| h.records += 1).is_err());
        assert!(with(&|h| h.records -= 1).is_err());
        assert!(with(&|h| h.max_anchor += 1).is_err());
        assert!(with(&|h| h.start += 1).is_err());
        let fewer = Starts::new(&bits, 0..s.classes.len() - 1).unwrap();
        assert!(read(raw, s, fewer).is_err());
        assert!(Starts::new(&bits, 0..s.classes.len() + 1).is_err());
    }
}
