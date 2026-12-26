//! Multimapper patterns: where else a read aligns, relative to where it was anchored.
//!
//! Two things keep the dictionary small. Alternatives on the opposite strand are described by a
//! reflection, not a translation: as the anchor of a read slides along one copy of an inverted
//! repeat, its counterpart slides the other way, so `start(alternative) + end(anchor)` is constant
//! while the plain offset is not. And a spliced alternative names its splice chain, which is
//! shared by all reads crossing the same introns.

use crate::archive::{put_svarint, put_varint};
use crate::chain::{ChainDict, Geometry, UNSPLICED};
use crate::format::Cursor;
use anyhow::{bail, Context, Result};

/// Geometry of an alternative relative to the anchor it applies to.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Form {
    /// The anchor's own blocks, mirrored when the alternative is on the opposite strand.
    Same,
    /// `chain`, with an aligned length that differs from the anchor's by `len_delta`.
    Chain { chain: u32, len_delta: i32 },
}

/// One alternative placement. The anchor itself is implied and never listed.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Alternative {
    pub chrom: u32,
    /// On the opposite strand to the anchor.
    pub flipped: bool,
    /// `start - anchor start`, or `start + anchor end` when flipped.
    pub offset: i64,
    pub form: Form,
}

/// An absolute placement of a multimapped read.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Placed {
    pub chrom: u32,
    pub reverse: bool,
    pub at: Geometry,
}

/// Block lists reused across calls.
#[derive(Default)]
pub struct Scratch {
    anchor: Vec<(u32, u32)>,
    other: Vec<(u32, u32)>,
}

/// `(offset from start, length)` of blocks, optionally read from the far end.
fn relative(blocks: &[(u32, u32)], mirrored: bool) -> impl Iterator<Item = (u32, u32)> + '_ {
    let (first, last) = (blocks[0].0, blocks[blocks.len() - 1].1);
    (0..blocks.len()).map(move |i| {
        if mirrored {
            let (start, end) = blocks[blocks.len() - 1 - i];
            (last - end, end - start)
        } else {
            let (start, end) = blocks[i];
            (start - first, end - start)
        }
    })
}

impl Alternative {
    /// Describe `other` relative to `anchor`.
    pub fn relate(
        anchor: &Placed,
        other: &Placed,
        chains: &ChainDict,
        scratch: &mut Scratch,
    ) -> Result<Self> {
        let flipped = anchor.reverse != other.reverse;
        chains.blocks(anchor.at, &mut scratch.anchor)?;
        chains.blocks(other.at, &mut scratch.other)?;
        let end = scratch.anchor[scratch.anchor.len() - 1].1;
        let same = anchor.at.len == other.at.len
            && scratch.anchor.len() == scratch.other.len()
            && relative(&scratch.anchor, flipped).eq(relative(&scratch.other, false));
        Ok(Self {
            chrom: other.chrom,
            flipped,
            offset: if flipped {
                other.at.pos as i64 + end as i64
            } else {
                other.at.pos as i64 - anchor.at.pos as i64
            },
            form: if same {
                Form::Same
            } else {
                Form::Chain {
                    chain: other.at.chain,
                    len_delta: i32::try_from(other.at.len as i64 - anchor.at.len as i64)
                        .context("alternative length differs from its anchor by over 2 Gb")?,
                }
            },
        })
    }

    /// Absolute blocks of this alternative for a given anchor placement; returns its strand.
    pub fn place(
        &self,
        reverse: bool,
        anchor: Geometry,
        chains: &ChainDict,
        scratch: &mut Scratch,
        out: &mut Vec<(u32, u32)>,
    ) -> Result<bool> {
        chains.blocks(anchor, &mut scratch.anchor)?;
        let end = scratch.anchor[scratch.anchor.len() - 1].1;
        let start = if self.flipped {
            self.offset - end as i64
        } else {
            anchor.pos as i64 + self.offset
        };
        let start = u32::try_from(start).context("alternative lies outside its chromosome")?;
        match self.form {
            Form::Same => {
                out.clear();
                for (offset, len) in relative(&scratch.anchor, self.flipped) {
                    let from = start
                        .checked_add(offset)
                        .context("alternative exceeds u32")?;
                    out.push((
                        from,
                        from.checked_add(len).context("alternative exceeds u32")?,
                    ));
                }
            }
            Form::Chain { chain, len_delta } => {
                if chain != UNSPLICED && chains.chrom(chain) != Some(self.chrom) {
                    bail!("alternative names a splice chain of another chromosome");
                }
                let len = u32::try_from(anchor.len as i64 + len_delta as i64)
                    .context("alternative has a negative aligned length")?;
                chains.blocks(
                    Geometry {
                        pos: start,
                        chain,
                        len,
                    },
                    out,
                )?;
            }
        }
        Ok(reverse != self.flipped)
    }

    const WORDS: usize = 5;

    /// Order-preserving, self-inverse word form used while patterns are interned.
    pub fn words(&self) -> [u32; Self::WORDS] {
        let offset = self.offset as u64;
        let (form, delta) = match self.form {
            Form::Same => (0, 0),
            Form::Chain { chain, len_delta } => (chain + 1, len_delta as u32),
        };
        [
            self.chrom << 1 | self.flipped as u32,
            (offset >> 32) as u32,
            offset as u32,
            form,
            delta,
        ]
    }

    pub fn from_words(words: &[u32]) -> impl Iterator<Item = Self> + '_ {
        words.chunks_exact(Self::WORDS).map(|w| Self {
            chrom: w[0] >> 1,
            flipped: w[0] & 1 != 0,
            offset: ((w[1] as u64) << 32 | w[2] as u64) as i64,
            form: match w[3].checked_sub(1) {
                None => Form::Same,
                Some(chain) => Form::Chain {
                    chain,
                    len_delta: w[4] as i32,
                },
            },
        })
    }
}

/// Distinct patterns, addressed by a dense id.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PatternDict {
    ends: Vec<u32>,
    alternatives: Vec<Alternative>,
}

impl PatternDict {
    pub fn len(&self) -> usize {
        self.ends.len()
    }

    pub fn push(&mut self, alternatives: impl IntoIterator<Item = Alternative>) -> Result<()> {
        self.alternatives.extend(alternatives);
        let end =
            u32::try_from(self.alternatives.len()).context("pattern dictionary is too large")?;
        self.ends.push(end);
        Ok(())
    }

    pub fn is_empty(&self) -> bool {
        self.ends.is_empty()
    }

    pub fn iter(&self) -> impl Iterator<Item = &[Alternative]> {
        let starts = std::iter::once(0).chain(self.ends.iter().copied());
        starts
            .zip(&self.ends)
            .map(|(a, &b)| &self.alternatives[a as usize..b as usize])
    }

    pub fn get(&self, id: u32) -> Result<&[Alternative]> {
        let index = id as usize;
        let &end = self
            .ends
            .get(index)
            .with_context(|| format!("no multimapper pattern {id}"))?;
        let start = index.checked_sub(1).map_or(0, |i| self.ends[i]);
        Ok(&self.alternatives[start as usize..end as usize])
    }

    /// Column-wise serialization.
    pub fn write(&self, out: &mut Vec<u8>) {
        put_varint(out, self.len() as u64);
        for pattern in self.iter() {
            put_varint(out, pattern.len() as u64);
        }
        for a in &self.alternatives {
            let kind = match a.form {
                Form::Same => 0,
                Form::Chain {
                    chain: UNSPLICED, ..
                } => 1,
                Form::Chain { .. } => 2,
            };
            put_varint(out, (a.chrom as u64) << 3 | kind << 1 | a.flipped as u64);
        }
        for a in &self.alternatives {
            put_svarint(out, a.offset);
        }
        for a in &self.alternatives {
            if let Form::Chain {
                chain: chain @ 1.., ..
            } = a.form
            {
                put_varint(out, chain as u64 - 1);
            }
        }
        for a in &self.alternatives {
            if let Form::Chain { len_delta, .. } = a.form {
                put_svarint(out, len_delta as i64);
            }
        }
    }

    pub fn read(raw: &[u8]) -> Result<Self> {
        let mut c = Cursor::new(raw);
        let n = usize::try_from(c.varint()?)?;
        if n > raw.len() {
            bail!(
                "pattern dictionary declares {n} patterns in {} bytes",
                raw.len()
            );
        }
        let (mut ends, mut end) = (Vec::with_capacity(n), 0u32);
        for _ in 0..n {
            end = u32::try_from(c.varint()?)
                .ok()
                .and_then(|size| end.checked_add(size))
                .filter(|&end| end as usize <= raw.len())
                .context("pattern dictionary is malformed")?;
            ends.push(end);
        }
        let mut alternatives = Vec::with_capacity(end as usize);
        for _ in 0..end {
            let head = c.varint()?;
            alternatives.push(Alternative {
                chrom: u32::try_from(head >> 3).context("pattern chromosome exceeds u32")?,
                flipped: head & 1 != 0,
                offset: 0,
                form: match head >> 1 & 3 {
                    0 => Form::Same,
                    1 => Form::Chain {
                        chain: UNSPLICED,
                        len_delta: 0,
                    },
                    2 => Form::Chain {
                        chain: UNSPLICED + 1,
                        len_delta: 0,
                    },
                    _ => bail!("pattern alternative has an unknown form"),
                },
            });
        }
        for a in &mut alternatives {
            a.offset = c.svarint()?;
        }
        for a in &mut alternatives {
            if let Form::Chain {
                chain: chain @ 1.., ..
            } = &mut a.form
            {
                *chain = u32::try_from(c.varint()?)
                    .ok()
                    .and_then(|index| index.checked_add(1))
                    .context("pattern names an invalid splice chain")?;
            }
        }
        for a in &mut alternatives {
            if let Form::Chain { len_delta, .. } = &mut a.form {
                *len_delta = i32::try_from(c.svarint()?).context("pattern length exceeds i32")?;
            }
        }
        if !c.is_empty() {
            bail!("pattern dictionary has trailing bytes");
        }
        Ok(Self { ends, alternatives })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn placements_survive_relating_and_applying() {
        let mut chains = ChainDict::default();
        chains.push(0, &[(1030, 1100)]).unwrap();
        chains.push(0, &[(1030, 1200)]).unwrap();
        chains.push(3, &[(560, 630)]).unwrap();
        let geometry = |pos, chain, len| Geometry { pos, chain, len };
        let anchor = Placed {
            chrom: 0,
            reverse: false,
            at: geometry(1000, 1, 90),
        };
        let others = [
            // Same blocks elsewhere on the same strand, through another absolute chain.
            (
                Placed {
                    chrom: 3,
                    reverse: false,
                    at: geometry(530, 3, 90),
                },
                true,
            ),
            // The mirror image: 60 bp, the intron, then 30 bp.
            (
                Placed {
                    chrom: 3,
                    reverse: true,
                    at: geometry(500, 3, 90),
                },
                true,
            ),
            (
                Placed {
                    chrom: 3,
                    reverse: true,
                    at: geometry(530, 3, 90),
                },
                false,
            ),
            (
                Placed {
                    chrom: 1,
                    reverse: false,
                    at: geometry(5, 0, 90),
                },
                false,
            ),
            (
                Placed {
                    chrom: 1,
                    reverse: true,
                    at: geometry(5, 0, 85),
                },
                false,
            ),
            (
                Placed {
                    chrom: 0,
                    reverse: false,
                    at: geometry(1000, 2, 90),
                },
                false,
            ),
        ];
        let mut scratch = Scratch::default();
        let (mut blocks, mut expected) = (Vec::new(), Vec::new());
        let mut dict = PatternDict::default();
        for (other, same) in others {
            let alt = Alternative::relate(&anchor, &other, &chains, &mut scratch).unwrap();
            assert_eq!(alt.form == Form::Same, same, "{other:?}");
            assert!(Alternative::from_words(&alt.words()).eq([alt]));
            dict.push([alt, alt]).unwrap();
            dict.push([]).unwrap();
            let reverse = alt
                .place(
                    anchor.reverse,
                    anchor.at,
                    &chains,
                    &mut scratch,
                    &mut blocks,
                )
                .unwrap();
            chains.blocks(other.at, &mut expected).unwrap();
            assert_eq!((reverse, &blocks), (other.reverse, &expected), "{other:?}");
        }
        let mut raw = Vec::new();
        dict.write(&mut raw);
        assert_eq!(PatternDict::read(&raw).unwrap(), dict);
        for end in 0..raw.len() {
            assert!(PatternDict::read(&raw[..end]).is_err());
        }
    }

    #[test]
    fn inverted_copies_share_one_description() {
        // Two reads 40 bp apart over an inverted repeat: their counterparts move the other way.
        let chains = ChainDict::default();
        let mut scratch = Scratch::default();
        let relate = |shift: u32, scratch: &mut Scratch| {
            let anchor = Placed {
                chrom: 0,
                reverse: false,
                at: Geometry {
                    pos: 1000 + shift,
                    chain: 0,
                    len: 91,
                },
            };
            let other = Placed {
                chrom: 1,
                reverse: true,
                at: Geometry {
                    pos: 5000 - shift,
                    chain: 0,
                    len: 91,
                },
            };
            Alternative::relate(&anchor, &other, &chains, scratch).unwrap()
        };
        assert_eq!(relate(0, &mut scratch), relate(40, &mut scratch));
    }
}
