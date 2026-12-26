//! The splice chain dictionary in blocks, and an index of which blocks a query needs.
//!
//! Chains are sorted by position, and a record names its chain by rank among those that start
//! ahead of it. A chunk therefore decodes with a short stretch of the dictionary, which
//! [`ChainIndex`] lists for every chunk. The same order serves junctions: those whose donor lies
//! between the first donors of two consecutive blocks belong to the first of the two, which holds
//! their postings, and they occur only in chains of that block and of a few before it.

use crate::archive::{put_svarint, put_varint};
use crate::chain::ChainDict;
use crate::format::Cursor;
use anyhow::{bail, Context, Result};
use std::ops::Range;

/// Chains per block; the last block may have fewer.
pub const BLOCK: usize = 2048;

/// Part of the dictionary that decoding a chunk depends on.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Stretch {
    /// First entry whose first donor lies beyond the start of the chunk.
    pub first: u32,
    pub len: u32,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Block {
    /// Chromosome and first donor of the first chain.
    start: (u32, u32),
    /// How many blocks before this one have chains with its junctions.
    back: u32,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct ChainIndex {
    /// Number of chains that records use.
    chains: usize,
    blocks: Vec<Block>,
    /// One per chunk.
    stretches: Vec<Stretch>,
}

impl ChainIndex {
    pub fn new(chains: &ChainDict, stretches: Vec<Stretch>) -> Self {
        let n = chains.primary_len();
        let mut blocks: Vec<Block> = (0..n)
            .step_by(BLOCK)
            .map(|entry| {
                let (chrom, introns) = chains.entry(entry);
                Block {
                    start: (chrom, introns[0].0),
                    back: 0,
                }
            })
            .collect();
        for entry in 0..n {
            let (chrom, introns) = chains.entry(entry);
            for &(donor, _) in introns {
                let block = owner(&blocks, (chrom, donor));
                let back = (block - entry / BLOCK) as u32;
                blocks[block].back = blocks[block].back.max(back);
            }
        }
        Self {
            chains: n,
            blocks,
            stretches,
        }
    }

    pub fn blocks(&self) -> usize {
        self.blocks.len()
    }

    /// Number of chains that records use.
    pub fn chains(&self) -> usize {
        self.chains
    }

    pub fn chunks(&self) -> usize {
        self.stretches.len()
    }

    /// Entries of a block.
    pub fn entries(&self, block: usize) -> Range<usize> {
        block * BLOCK..((block + 1) * BLOCK).min(self.chains)
    }

    pub fn stretch(&self, chunk: usize) -> Result<Stretch> {
        let stretch = self.stretches.get(chunk);
        stretch
            .copied()
            .context("splice chain index does not list every chunk")
    }

    /// Blocks that decoding a chunk requires.
    pub fn blocks_of_chunk(&self, chunk: usize) -> Result<Range<usize>> {
        let Stretch { first, len } = self.stretch(chunk)?;
        let (first, len) = (first as usize, len as usize);
        Ok(match len {
            0 => 0..0,
            _ => first / BLOCK..(first + len).div_ceil(BLOCK),
        })
    }

    /// Block that holds the postings of junctions with this donor.
    pub fn block_of(&self, chrom: u32, donor: u32) -> usize {
        owner(&self.blocks, (chrom, donor))
    }

    /// Blocks that hold the postings of junctions with donors in a range.
    pub fn blocks_of_donors(&self, chrom: u32, donors: Range<u32>) -> Range<usize> {
        if self.blocks.is_empty() || donors.is_empty() {
            return 0..0;
        }
        self.block_of(chrom, donors.start)..self.block_of(chrom, donors.end - 1) + 1
    }

    /// Blocks whose chains have the junctions of a block, which is the last of them.
    pub fn sources(&self, block: usize) -> Range<usize> {
        block - self.blocks[block].back as usize..block + 1
    }

    /// Junctions of a block as `(chromosome, donor, acceptor)` in coordinate order, collected from
    /// its [`ChainIndex::sources`].
    pub fn junctions<'a>(
        &self,
        block: usize,
        sources: impl IntoIterator<Item = &'a ChainDict>,
    ) -> Vec<(u32, u32, u32)> {
        let mut out: Vec<(u32, u32, u32)> = sources
            .into_iter()
            .flat_map(ChainDict::iter)
            .flat_map(|(chrom, introns)| introns.iter().map(move |&(d, a)| (chrom, d, a)))
            .filter(|&(chrom, donor, _)| self.block_of(chrom, donor) == block)
            .collect();
        out.sort_unstable();
        out.dedup();
        out
    }

    /// Fail unless `chains` can be the given block.
    pub fn check(&self, block: usize, chains: &ChainDict) -> Result<()> {
        let expected = self.entries(block);
        if chains.primary_len() != chains.len() || chains.len() != expected.len() {
            bail!("block {block} of the splice chains has another size than its index declares");
        }
        let (chrom, introns) = chains.entry(0);
        if self.blocks[block].start != (chrom, introns[0].0) {
            bail!("block {block} of the splice chains starts elsewhere than its index declares");
        }
        Ok(())
    }

    pub fn write(&self, out: &mut Vec<u8>) {
        put_varint(out, self.chains as u64);
        let (mut chrom, mut donor) = (0, 0i64);
        for block in &self.blocks {
            put_varint(out, (block.start.0 - chrom) as u64);
            chrom = block.start.0;
            put_svarint(out, block.start.1 as i64 - donor);
            donor = block.start.1 as i64;
            put_varint(out, block.back as u64);
        }
        let mut last = 0i64;
        for stretch in &self.stretches {
            put_svarint(out, stretch.first as i64 - last);
            put_varint(out, stretch.len as u64);
            last = stretch.first as i64;
        }
    }

    pub fn read(raw: &[u8]) -> Result<Self> {
        let mut c = Cursor::new(raw);
        let chains = c.varint()?;
        // Every block takes at least three bytes.
        if chains.div_ceil(BLOCK as u64) > raw.len() as u64 {
            bail!("splice chain index ends early");
        }
        let chains = chains as usize;
        let mut blocks: Vec<Block> = Vec::with_capacity(chains.div_ceil(BLOCK));
        let (mut chrom, mut donor) = (0u32, 0i64);
        for index in 0..chains.div_ceil(BLOCK) {
            chrom = u32::try_from(c.varint()?)
                .ok()
                .and_then(|step| chrom.checked_add(step))
                .context("splice chain index names an invalid chromosome")?;
            donor = donor
                .checked_add(c.svarint()?)
                .context("splice site exceeds u32")?;
            let start = (
                chrom,
                u32::try_from(donor).context("splice site exceeds u32")?,
            );
            let back = c.varint()?;
            if back > index as u64 || blocks.last().is_some_and(|last| last.start > start) {
                bail!("splice chain index is not in order");
            }
            blocks.push(Block {
                start,
                back: back as u32,
            });
        }
        let (mut stretches, mut first) = (Vec::new(), 0i64);
        while !c.is_empty() {
            first = first
                .checked_add(c.svarint()?)
                .context("splice chain index overflows")?;
            let len = c.varint()?;
            if first < 0 || (first as u64).saturating_add(len) > chains as u64 {
                bail!("splice chain index names chains beyond the dictionary");
            }
            stretches.push(Stretch {
                first: u32::try_from(first).context("splice chain dictionary is too large")?,
                len: len as u32,
            });
        }
        Ok(Self {
            chains,
            blocks,
            stretches,
        })
    }
}

/// The last block that starts at or before a donor; the first one if none does.
fn owner(blocks: &[Block], at: (u32, u32)) -> usize {
    blocks
        .partition_point(|block| block.start <= at)
        .saturating_sub(1)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::chain::sites;

    /// Chains whose later introns reach into following blocks, on two chromosomes, with more
    /// chains at one donor than a block holds.
    fn dictionary() -> ChainDict {
        let mut chains = ChainDict::default();
        for i in 0..3000u32 {
            let donor = 100 + 10 * i;
            let far = donor + 200 + 7000 * (i % 3);
            chains
                .push(0, &[(donor, donor + 200), (far + 50, far + 300)])
                .unwrap();
        }
        for i in 0..5000 {
            chains.push(2, &[(40, 100 + i)]).unwrap();
        }
        for i in 0..10 {
            chains.push(2, &[(50 + i, 90)]).unwrap();
        }
        chains.end_primary();
        chains.push(0, &[(1, 2)]).unwrap();
        chains
    }

    #[test]
    fn blocks_and_their_sources_give_every_junction_once() {
        let chains = dictionary();
        let index = ChainIndex::new(&chains, Vec::new());
        assert_eq!(index.blocks(), 8010usize.div_ceil(BLOCK));
        let blocks: Vec<ChainDict> = (0..index.blocks())
            .map(|block| chains.part(index.entries(block)))
            .collect();
        let mut found = Vec::new();
        for (block, own) in blocks.iter().enumerate() {
            index.check(block, own).unwrap();
            let junctions = index.junctions(block, &blocks[index.sources(block)]);
            for &(chrom, donor, _) in &junctions {
                assert_eq!(index.block_of(chrom, donor), block);
                assert_eq!(
                    index.blocks_of_donors(chrom, donor..donor + 1),
                    block..block + 1
                );
            }
            found.extend(junctions);
        }
        assert_eq!(found, sites(&chains));
        assert!((0..index.blocks()).any(|block| index.sources(block).len() > 1));
        assert!(index.check(1, &blocks[0]).is_err());
        assert!(index.check(index.blocks() - 1, &blocks[0]).is_err());
    }

    #[test]
    fn index_survives_serialization_and_rejects_nonsense() {
        let stretch = |first, len| Stretch { first, len };
        let stretches = vec![stretch(0, 0), stretch(2000, 100), stretch(2048, 5962)];
        let index = ChainIndex::new(&dictionary(), stretches);
        assert_eq!(index.blocks_of_chunk(0).unwrap(), 0..0);
        assert_eq!(index.blocks_of_chunk(1).unwrap(), 0..2);
        assert_eq!(index.blocks_of_chunk(2).unwrap(), 1..4);
        assert!(index.blocks_of_chunk(3).is_err());
        let mut raw = Vec::new();
        index.write(&mut raw);
        assert_eq!(ChainIndex::read(&raw).unwrap(), index);
        for n in 0..12 {
            assert!(ChainIndex::read(&raw[..n]).is_err(), "{n} bytes");
        }
        let mut beyond = raw.clone();
        put_svarint(&mut beyond, 0);
        put_varint(&mut beyond, 5963);
        assert!(ChainIndex::read(&beyond).is_err());

        let empty = ChainIndex::new(&ChainDict::default(), vec![stretch(0, 0)]);
        assert_eq!(empty.blocks_of_donors(0, 0..10), 0..0);
        assert_eq!(empty.blocks_of_chunk(0).unwrap(), 0..0);
    }
}
