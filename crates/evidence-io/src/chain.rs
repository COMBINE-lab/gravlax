//! Aligned geometry as a splice chain, a start and an aligned length.
//!
//! A read's blocks are determined by three facts of very different character: which introns it
//! crosses (shared by every read of a transcript region), where it starts, and how many reference
//! bases it covers (almost always the read length). Keeping them apart lets each be modelled on
//! its own. The introns are absolute, so a chain names the same splicing event wherever a read
//! happens to start, and the number of distinct chains is bounded by biology rather than by depth.

use crate::archive::{put_svarint, put_varint};
use crate::format::Cursor;
use anyhow::{bail, Context, Result};
use std::ops::Range;

/// Chain id of an alignment without introns.
pub const UNSPLICED: u32 = 0;

/// One aligned placement. `chain` is [`UNSPLICED`] or one more than a [`ChainDict`] index.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Geometry {
    pub pos: u32,
    pub chain: u32,
    /// Reference bases inside aligned blocks (deletions included, introns excluded).
    pub len: u32,
}

/// Distinct splice chains in canonical order: by chromosome, then by their intron coordinates.
///
/// Chains that only occur in alternative placements of multimapped reads form a second part with
/// its own canonical order. They would otherwise crowd the neighbourhoods in which records look up
/// their chains.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ChainDict {
    chroms: Vec<u32>,
    first_donors: Vec<u32>,
    /// Size of the first part once it is closed.
    primary: Option<usize>,
    /// End of each chain's introns in `introns`.
    ends: Vec<u32>,
    /// `(donor, acceptor)`: end of one block and start of the next, 0-based.
    introns: Vec<(u32, u32)>,
}

impl ChainDict {
    pub fn len(&self) -> usize {
        self.chroms.len()
    }

    pub fn is_empty(&self) -> bool {
        self.chroms.is_empty()
    }

    /// Close the first part; later chains are used by alternative placements only.
    pub fn end_primary(&mut self) {
        self.primary = Some(self.len());
    }

    /// Whether chains are still being added to the first part.
    pub fn is_open(&self) -> bool {
        self.primary.is_none()
    }

    /// Number of chains that records themselves use.
    pub fn primary_len(&self) -> usize {
        self.primary.unwrap_or(self.len())
    }

    /// Append a chain. Entries of a part must arrive in canonical order without duplicates.
    pub fn push(&mut self, chrom: u32, introns: &[(u32, u32)]) -> Result<()> {
        if introns.is_empty() {
            bail!("a splice chain needs at least one intron");
        }
        let mut last = 0u32;
        for &(donor, acceptor) in introns {
            if donor < last || acceptor < donor {
                bail!("splice chain introns are not ordered");
            }
            last = acceptor;
        }
        if let Some(previous) = self
            .len()
            .checked_sub(1)
            .filter(|_| self.primary != Some(self.len()))
        {
            if (self.chroms[previous], self.introns_at(previous)) >= (chrom, introns) {
                bail!("splice chains are not in canonical order");
            }
        }
        self.introns.extend_from_slice(introns);
        self.chroms.push(chrom);
        self.first_donors.push(introns[0].0);
        self.ends.push(
            u32::try_from(self.introns.len()).context("splice chain dictionary is too large")?,
        );
        Ok(())
    }

    fn introns_at(&self, index: usize) -> &[(u32, u32)] {
        let start = index.checked_sub(1).map_or(0, |i| self.ends[i]) as usize;
        &self.introns[start..self.ends[index] as usize]
    }

    /// Chromosome and introns of dictionary entry `index` (not a chain id).
    pub fn entry(&self, index: usize) -> (u32, &[(u32, u32)]) {
        (self.chroms[index], self.introns_at(index))
    }

    pub fn iter(&self) -> impl Iterator<Item = (u32, &[(u32, u32)])> {
        (0..self.len()).map(|index| self.entry(index))
    }

    /// Introns of a chain id; empty for [`UNSPLICED`].
    pub fn introns(&self, chain: u32) -> &[(u32, u32)] {
        match chain.checked_sub(1) {
            Some(index) => self.introns_at(index as usize),
            None => &[],
        }
    }

    pub fn chrom(&self, chain: u32) -> Option<u32> {
        self.chroms.get(chain.checked_sub(1)? as usize).copied()
    }

    /// First donors of all entries.
    pub fn first_donors(&self) -> &[u32] {
        &self.first_donors
    }

    /// Consecutive entries as a dictionary of their own.
    pub fn part(&self, range: Range<usize>) -> Self {
        let introns = |entries: usize| entries.checked_sub(1).map_or(0, |i| self.ends[i]);
        let base = introns(range.start);
        Self {
            chroms: self.chroms[range.clone()].to_vec(),
            first_donors: self.first_donors[range.clone()].to_vec(),
            primary: Some(self.primary_len().clamp(range.start, range.end) - range.start),
            introns: self.introns[base as usize..introns(range.end) as usize].to_vec(),
            ends: self.ends[range].iter().map(|end| end - base).collect(),
        }
    }

    /// Append chains that all belong to one part of the dictionary, the last one begun so far or
    /// the one after it.
    pub fn append(&mut self, chains: &ChainDict) -> Result<()> {
        if chains.is_empty() {
            return Ok(());
        }
        let primary = match chains.primary_len() {
            0 => self.primary_len(),
            n if n == chains.len() && self.primary_len() == self.len() => self.len() + n,
            _ => bail!("splice chains are not in canonical order"),
        };
        let continues = primary != self.len();
        if continues && !self.is_empty() && self.entry(self.len() - 1) >= chains.entry(0) {
            bail!("splice chains are not in canonical order");
        }
        let total = self.introns.len() + chains.introns.len();
        u32::try_from(total).context("splice chain dictionary is too large")?;
        let base = self.introns.len() as u32;
        self.chroms.extend_from_slice(&chains.chroms);
        self.first_donors.extend_from_slice(&chains.first_donors);
        self.introns.extend_from_slice(&chains.introns);
        self.ends.extend(chains.ends.iter().map(|end| base + end));
        self.primary = Some(primary);
        Ok(())
    }

    /// Entries of one chromosome that records use.
    pub fn chrom_range(&self, chrom: u32) -> Range<usize> {
        let chroms = &self.chroms[..self.primary_len()];
        chroms.partition_point(|&c| c < chrom)..chroms.partition_point(|&c| c <= chrom)
    }

    /// Column-wise serialization.
    pub fn write(&self, out: &mut Vec<u8>) {
        put_varint(out, self.primary_len() as u64);
        put_varint(out, self.len() as u64);
        for index in 0..self.len() {
            put_varint(out, self.introns_at(index).len() as u64 - 1);
        }
        let mut chrom = 0;
        for index in 0..self.len() {
            // Chromosomes ascend within each part.
            put_svarint(out, self.chroms[index] as i64 - chrom);
            chrom = self.chroms[index] as i64;
        }
        for index in 0..self.len() {
            let previous = index
                .checked_sub(1)
                .filter(|&p| self.chroms[p] == self.chroms[index] && self.primary != Some(index));
            let base = previous.map_or(0, |p| self.first_donors[p]);
            put_varint(out, (self.first_donors[index] - base) as u64);
        }
        for index in 0..self.len() {
            let first = self.introns_at(index)[0];
            put_varint(out, (first.1 - first.0) as u64);
        }
        for index in 0..self.len() {
            for pair in self.introns_at(index).windows(2) {
                put_varint(out, (pair[1].0 - pair[0].1) as u64);
                put_varint(out, (pair[1].1 - pair[1].0) as u64);
            }
        }
    }

    pub fn read(raw: &[u8]) -> Result<Self> {
        let mut c = Cursor::new(raw);
        let out = Self::read_from(&mut c)?;
        if !c.is_empty() {
            bail!("splice chain dictionary has trailing bytes");
        }
        Ok(out)
    }

    /// Read a dictionary that other data may follow.
    pub fn read_from(c: &mut Cursor<'_>) -> Result<Self> {
        let available = c.remaining();
        let (primary, n) = (usize::try_from(c.varint()?)?, usize::try_from(c.varint()?)?);
        if primary > n || n > available {
            bail!("splice chain dictionary declares {n} chains in {available} bytes");
        }
        let mut ends: Vec<u32> = Vec::with_capacity(n);
        let mut total = 0u64;
        for _ in 0..n {
            total = total.saturating_add(c.varint()?).saturating_add(1);
            // Every intron takes at least one byte.
            if total > available as u64 {
                bail!("splice chain dictionary ends early");
            }
            ends.push(u32::try_from(total).context("splice chain dictionary is too large")?);
        }
        let mut chroms: Vec<u32> = Vec::with_capacity(n);
        let mut chrom = 0i64;
        for _ in 0..n {
            chrom = chrom
                .checked_add(c.svarint()?)
                .context("chromosome id overflow")?;
            chroms
                .push(u32::try_from(chrom).context("splice chain names an invalid chromosome")?);
        }
        let add = |base: u32, delta: u64| {
            u32::try_from(base as u64 + delta.min(1 << 33)).context("splice site exceeds u32")
        };
        let mut first_donors: Vec<u32> = Vec::with_capacity(n);
        for index in 0..n {
            let same = index > 0 && index != primary && chroms[index - 1] == chroms[index];
            let base = if same { first_donors[index - 1] } else { 0 };
            first_donors.push(add(base, c.varint()?)?);
        }
        let mut introns = vec![(0u32, 0u32); total as usize];
        let mut start = 0;
        for (&donor, &end) in first_donors.iter().zip(&ends) {
            introns[start] = (donor, add(donor, c.varint()?)?);
            start = end as usize;
        }
        let mut start = 0;
        for &end in &ends {
            for index in start + 1..end as usize {
                let donor = add(introns[index - 1].1, c.varint()?)?;
                introns[index] = (donor, add(donor, c.varint()?)?);
            }
            start = end as usize;
        }
        let out = Self {
            chroms,
            first_donors,
            primary: Some(primary),
            ends,
            introns,
        };
        // Introns of a chain are ordered by construction; chains need not be.
        for index in (1..n).filter(|&index| index != primary) {
            if out.entry(index - 1) >= out.entry(index) {
                bail!("splice chains are not in canonical order");
            }
        }
        Ok(out)
    }

    /// Aligned blocks `(start, end)` of a placement, rejecting geometry its chain cannot carry.
    pub fn blocks(&self, g: Geometry, out: &mut Vec<(u32, u32)>) -> Result<()> {
        out.clear();
        if g.chain as usize > self.len() {
            bail!("splice chain id {} is outside the dictionary", g.chain);
        }
        let (mut start, mut left) = (g.pos, g.len);
        for &(donor, acceptor) in self.introns(g.chain) {
            let len = donor
                .checked_sub(start)
                .context("alignment starts after its first donor")?;
            left = left
                .checked_sub(len)
                .context("alignment is shorter than its splice chain")?;
            out.push((start, donor));
            start = acceptor;
        }
        out.push((
            start,
            start
                .checked_add(left)
                .context("alignment end exceeds u32")?,
        ));
        Ok(())
    }

    /// End of a placement already known to be valid.
    pub fn end(&self, g: Geometry) -> u32 {
        let (mut start, mut left) = (g.pos, g.len);
        for &(donor, acceptor) in self.introns(g.chain) {
            left -= donor - start;
            start = acceptor;
        }
        start + left
    }
}

/// Chain introns and aligned length of a block list.
pub fn factor(blocks: &[(u32, u32)], introns: &mut Vec<(u32, u32)>) -> u32 {
    introns.clear();
    introns.extend(blocks.windows(2).map(|w| (w[0].1, w[1].0)));
    blocks.iter().map(|b| b.1 - b.0).sum()
}

/// Distinct introns of the chains that records use as `(chromosome, donor, acceptor)`, in
/// coordinate order.
pub fn sites(chains: &ChainDict) -> Vec<(u32, u32, u32)> {
    let mut sites = Vec::new();
    let mut entry = 0;
    while entry < chains.primary_len() {
        let chrom = chains.chroms[entry];
        let start = entry.checked_sub(1).map_or(0, |i| chains.ends[i]) as usize;
        entry = chains.chrom_range(chrom).end;
        let introns = &chains.introns[start..chains.ends[entry - 1] as usize];
        // One number per intron sorts several times faster than a tuple.
        let mut keys: Vec<u64> = introns
            .iter()
            .map(|&(donor, acceptor)| (donor as u64) << 32 | acceptor as u64)
            .collect();
        keys.sort_unstable();
        keys.dedup();
        sites.extend(
            keys.iter()
                .map(|&key| (chrom, (key >> 32) as u32, key as u32)),
        );
    }
    sites
}

/// The [`sites`] of an archive and which of them every chain has.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Junctions {
    /// `(chromosome, donor, acceptor)`.
    sites: Vec<(u32, u32, u32)>,
    /// Index into `sites` of every intron, chain after chain, and where each chain's end.
    of_intron: Vec<u32>,
    ends: Vec<u32>,
}

impl Junctions {
    pub fn new(chains: &ChainDict) -> Self {
        let sites = sites(chains);
        let of_intron = chains
            .iter()
            .take(chains.primary_len())
            .flat_map(|(chrom, introns)| introns.iter().map(move |&(d, a)| (chrom, d, a)))
            .map(|site| sites.binary_search(&site).expect("every intron is listed") as u32)
            .collect();
        Self {
            sites,
            of_intron,
            ends: chains.ends[..chains.primary_len()].to_vec(),
        }
    }

    pub fn len(&self) -> usize {
        self.sites.len()
    }

    pub fn sites(&self) -> &[(u32, u32, u32)] {
        &self.sites
    }

    pub fn is_empty(&self) -> bool {
        self.sites.is_empty()
    }

    /// Junctions of a chain that records use, as indices into the list of [`sites`].
    pub fn of(&self, chain: u32) -> &[u32] {
        let Some(index) = chain.checked_sub(1) else {
            return &[];
        };
        let start = index.checked_sub(1).map_or(0, |i| self.ends[i as usize]);
        &self.of_intron[start as usize..self.ends[index as usize] as usize]
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn dict() -> ChainDict {
        let mut d = ChainDict::default();
        d.push(0, &[(100, 200)]).unwrap();
        d.push(0, &[(100, 200), (250, 400)]).unwrap();
        d.push(0, &[(100, 300)]).unwrap();
        d.push(2, &[(50, 60)]).unwrap();
        d
    }

    #[test]
    fn blocks_round_trip_through_chain_start_and_length() {
        let d = dict();
        let mut introns = Vec::new();
        let mut out = Vec::new();
        for (chain, blocks) in [
            (0u32, vec![(10u32, 101u32)]),
            (1, vec![(80, 100), (200, 271)]),
            (2, vec![(80, 100), (200, 250), (400, 421)]),
            (3, vec![(99, 100), (300, 390)]),
        ] {
            let len = factor(&blocks, &mut introns);
            assert_eq!(introns, d.introns(chain));
            let g = Geometry {
                pos: blocks[0].0,
                chain,
                len,
            };
            d.blocks(g, &mut out).unwrap();
            assert_eq!(out, blocks);
            assert_eq!(d.end(g), blocks.last().unwrap().1);
        }
    }

    #[test]
    fn impossible_geometry_and_disorder_are_rejected() {
        let mut d = dict();
        let mut out = Vec::new();
        for g in [
            Geometry {
                pos: 101,
                chain: 1,
                len: 50,
            },
            Geometry {
                pos: 80,
                chain: 2,
                len: 69,
            },
            Geometry {
                pos: 80,
                chain: 5,
                len: 69,
            },
            Geometry {
                pos: u32::MAX,
                chain: 0,
                len: 2,
            },
        ] {
            assert!(d.blocks(g, &mut out).is_err(), "{g:?}");
        }
        assert!(d.push(2, &[(50, 60)]).is_err());
        assert!(d.push(1, &[(5, 6)]).is_err());
        assert!(d.push(3, &[]).is_err());
        assert!(d.push(3, &[(9, 8)]).is_err());
    }

    #[test]
    fn parts_join_to_the_whole() {
        let mut whole = dict();
        whole.end_primary();
        whole.push(0, &[(5, 9)]).unwrap();
        whole.push(1, &[(5, 9), (20, 30)]).unwrap();
        let n = whole.primary_len();
        let mut joined = ChainDict::default();
        for part in [0..1, 1..n, n..n, n..n + 1, n + 1..n + 2] {
            joined.append(&whole.part(part)).unwrap();
        }
        assert_eq!(joined, whole);
        assert_eq!(whole.part(0..whole.len()), whole);
        // Out of order, and records' chains behind those of alternatives.
        let mut joined = whole.part(1..n);
        assert!(joined.append(&whole.part(0..1)).is_err());
        joined.append(&whole.part(n..n + 1)).unwrap();
        assert!(joined.append(&whole.part(n - 1..n)).is_err());
        assert!(joined.append(&whole.part(n..n + 1)).is_err());
    }

    #[test]
    fn parts_are_ordered_separately_and_survive_serialization() {
        let mut d = dict();
        d.end_primary();
        d.push(0, &[(90, 95)]).unwrap();
        d.push(0, &[(100, 200)]).unwrap();
        assert!(d.push(0, &[(100, 200)]).is_err());
        assert_eq!((d.primary_len(), d.len()), (4, 6));
        assert_eq!(d.chrom_range(0), 0..3);
        assert_eq!(d.chrom_range(1), 3..3);
        assert_eq!(d.chrom_range(2), 3..4);
        assert_eq!(d.first_donors(), [100, 100, 100, 50, 90, 100]);
        assert_eq!(
            (d.chrom(0), d.chrom(4), d.chrom(5)),
            (None, Some(2), Some(0))
        );

        // The later part contributes no junctions.
        let j = Junctions::new(&d);
        assert_eq!(
            j.sites,
            [(0, 100, 200), (0, 100, 300), (0, 250, 400), (2, 50, 60)]
        );
        assert_eq!(
            (j.of(0), j.of(2), j.of(4)),
            (&[][..], &[0, 2][..], &[3][..])
        );

        let mut raw = Vec::new();
        d.write(&mut raw);
        assert_eq!(ChainDict::read(&raw).unwrap(), d);
        for end in 0..raw.len() {
            assert!(ChainDict::read(&raw[..end]).is_err());
        }
        // Chains that are out of order are rejected.
        let mut swapped = d.clone();
        swapped.introns.swap(0, 3);
        let mut raw = Vec::new();
        swapped.write(&mut raw);
        assert!(ChainDict::read(&raw).is_err());

        let mut raw = Vec::new();
        let mut empty = ChainDict::default();
        empty.end_primary();
        empty.write(&mut raw);
        assert_eq!(ChainDict::read(&raw).unwrap(), empty);
    }
}
