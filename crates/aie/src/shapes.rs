//! Whole-shape views of native molecule records.
//!
//! An archive stores a placement as splice chain, start and aligned length. Quantification and
//! queries work on [`MolRec`], whose placements refer to a list of aligned blocks and whose
//! multimapper patterns list every alternative explicitly. Expansion happens chunk by chunk with
//! dictionaries local to the chunk, so nothing archive-wide has to be built, held or stored.

use crate::rows::{MolChain, MolRec, PatAlt, SAME_SHAPE};
use anyhow::{Context, Result};
use evidence_io::archive::Shape;
use evidence_io::chain::{ChainDict, Geometry, UNSPLICED};
use evidence_io::chunk::Molecule;
use evidence_io::pattern::{PatternDict, Scratch};
use rayon::prelude::*;
use rustc_hash::FxHashMap;
use smallvec::SmallVec;
use std::sync::Arc;

/// Records of one chunk and the dictionaries their shape and pattern ids refer to.
#[derive(Clone, Default)]
pub struct ChunkRecords {
    pub mols: Vec<MolRec>,
    pub shapes: Arc<Vec<Shape>>,
    /// Empty unless alternatives were asked for.
    pub patterns: Arc<Vec<Vec<PatAlt>>>,
}

/// Whether two chunks share a dictionary, as all chunks of an older archive do.
fn same<T>(a: &Arc<Vec<T>>, b: &Arc<Vec<T>>) -> bool {
    Arc::ptr_eq(a, b) || (a.is_empty() && b.is_empty())
}

/// Dense ids in order of first use.
struct Table<T> {
    ids: FxHashMap<T, u32>,
}

impl<T> Default for Table<T> {
    fn default() -> Self {
        Self {
            ids: FxHashMap::default(),
        }
    }
}

impl<T: std::hash::Hash + Eq> Table<T> {
    fn id(&mut self, value: T) -> u32 {
        let next = self.ids.len() as u32;
        *self.ids.entry(value).or_insert(next)
    }

    fn into_values(self) -> Vec<T> {
        let mut pairs: Vec<(T, u32)> = self.ids.into_iter().collect();
        pairs.sort_unstable_by_key(|p| p.1);
        pairs.into_iter().map(|p| p.0).collect()
    }
}

fn shape(blocks: &[(u32, u32)]) -> Shape {
    let start = blocks[0].0;
    Shape {
        blocks: blocks.iter().map(|b| (b.0 - start, b.1 - b.0)).collect(),
    }
}

/// Collects the records of one chunk.
pub(crate) struct Expander<'a> {
    chrom: u32,
    chains: &'a ChainDict,
    patterns: Option<&'a PatternDict>,
    mols: Vec<MolRec>,
    shapes: Table<Shape>,
    expanded: Table<Vec<PatAlt>>,
    /// Shape ids of unspliced placements by length, and of spliced ones by geometry.
    unspliced: FxHashMap<u32, u32>,
    spliced: FxHashMap<Geometry, u32>,
    blocks: Vec<(u32, u32)>,
    scratch: Scratch,
}

impl<'a> Expander<'a> {
    /// Without a pattern dictionary, pattern ids stay those of the archive and
    /// [`ChunkRecords::patterns`] stays empty.
    pub(crate) fn new(
        chrom: u32,
        records: u32,
        chains: &'a ChainDict,
        patterns: Option<&'a PatternDict>,
    ) -> Self {
        Self {
            chrom,
            chains,
            patterns,
            mols: Vec::with_capacity(records as usize),
            shapes: Table::default(),
            expanded: Table::default(),
            unspliced: FxHashMap::default(),
            spliced: FxHashMap::default(),
            blocks: Vec::new(),
            scratch: Scratch::default(),
        }
    }

    fn shape(&mut self, at: Geometry) -> Result<u32> {
        let known = if at.chain == UNSPLICED {
            self.unspliced.get(&at.len)
        } else {
            self.spliced.get(&at)
        };
        if let Some(&id) = known {
            return Ok(id);
        }
        self.chains.blocks(at, &mut self.blocks)?;
        let id = self.shapes.id(shape(&self.blocks));
        if at.chain == UNSPLICED {
            self.unspliced.insert(at.len, id);
        } else {
            self.spliced.insert(at, id);
        }
        Ok(id)
    }

    fn pattern(&mut self, reverse: bool, at: Geometry, pattern: u32) -> Result<u32> {
        let Some(patterns) = self.patterns else {
            return Ok(pattern);
        };
        let anchor = self.shape(at)?;
        let mut alternatives = vec![(self.chrom, at.pos, reverse, anchor)];
        for alternative in patterns.get(pattern)? {
            let strand = alternative.place(
                reverse,
                at,
                self.chains,
                &mut self.scratch,
                &mut self.blocks,
            )?;
            let id = self.shapes.id(shape(&self.blocks));
            alternatives.push((alternative.chrom, self.blocks[0].0, strand, id));
        }
        // Shape ids are arbitrary; equal places keep the dictionary's order.
        alternatives.sort_by_key(|a| (a.0, a.1, a.2));
        let listed = alternatives
            .iter()
            .map(|&(chrom, pos, strand, shape)| PatAlt {
                chrom,
                offset: pos as i64 - at.pos as i64,
                strand_flip: strand != reverse,
                shape: if shape == anchor { SAME_SHAPE } else { shape },
            })
            .collect();
        Ok(self.expanded.id(listed))
    }

    pub(crate) fn push(&mut self, m: &Molecule) -> Result<()> {
        let mut chains = SmallVec::with_capacity(m.chains.len());
        for c in &m.chains {
            let mut reps = SmallVec::new();
            for (pos, len) in std::iter::once((c.pos, c.len)).chain(c.second) {
                reps.push((
                    pos,
                    self.shape(Geometry {
                        pos,
                        chain: c.chain,
                        len,
                    })?,
                ));
            }
            chains.push(MolChain {
                weight: c.weight,
                reps,
            });
        }
        let mut mms = SmallVec::with_capacity(m.signatures.len());
        for s in &m.signatures {
            let pattern = self.pattern(m.reverse, s.at, s.pattern)?;
            mms.push((s.at.pos, self.shape(s.at)?, pattern, s.weight));
        }
        self.mols.push(MolRec {
            cell: m.cell,
            umi_class: m.class,
            chrom: self.chrom,
            strand_rev: m.reverse,
            chains,
            mms,
        });
        Ok(())
    }

    pub(crate) fn finish(self) -> ChunkRecords {
        ChunkRecords {
            mols: self.mols,
            shapes: Arc::new(self.shapes.into_values()),
            patterns: Arc::new(self.expanded.into_values()),
        }
    }
}

#[cfg(test)]
impl From<&crate::rows::Extracted> for ChunkRecords {
    fn from(x: &crate::rows::Extracted) -> Self {
        Self {
            mols: x.mols.clone(),
            shapes: Arc::new(x.shapes.clone()),
            patterns: Arc::new(x.patterns.clone()),
        }
    }
}

/// Dictionaries of records gathered chunk by chunk.
#[derive(Default)]
pub struct Dictionaries {
    pub shapes: Vec<Shape>,
    pub patterns: Vec<Vec<PatAlt>>,
    /// Chunks of older archives share their dictionaries, which then are adopted once.
    last: Option<Adopted>,
}

/// Dictionaries of a chunk and where they start among all.
struct Adopted {
    shapes: Arc<Vec<Shape>>,
    patterns: Arc<Vec<Vec<PatAlt>>>,
    shape_base: u32,
    pattern_base: u32,
}

impl Dictionaries {
    /// Take over a chunk's dictionaries and renumber its records to match.
    pub fn adopt(&mut self, chunk: ChunkRecords) -> Result<Vec<MolRec>> {
        let ChunkRecords {
            mut mols,
            shapes,
            patterns,
        } = chunk;
        let known = self
            .last
            .as_ref()
            .filter(|last| same(&last.shapes, &shapes) && same(&last.patterns, &patterns))
            .map(|last| (last.shape_base, last.pattern_base));
        let (shape_base, pattern_base) = match known {
            Some(bases) => bases,
            None => {
                let shape_base = u32::try_from(self.shapes.len()).context("too many shapes")?;
                let pattern_base =
                    u32::try_from(self.patterns.len()).context("too many patterns")?;
                self.shapes.extend_from_slice(&shapes);
                self.patterns.extend(patterns.iter().map(|pattern| {
                    let shift = |a: &PatAlt| match a.shape {
                        SAME_SHAPE => a.clone(),
                        shape => PatAlt {
                            shape: shape + shape_base,
                            ..a.clone()
                        },
                    };
                    pattern.iter().map(shift).collect()
                }));
                self.last = Some(Adopted {
                    shapes,
                    patterns,
                    shape_base,
                    pattern_base,
                });
                (shape_base, pattern_base)
            }
        };
        if shape_base > 0 || pattern_base > 0 {
            for m in &mut mols {
                m.chains
                    .iter_mut()
                    .flat_map(|c| &mut c.reps)
                    .for_each(|r| r.1 += shape_base);
                for mm in &mut m.mms {
                    mm.1 += shape_base;
                    mm.2 += pattern_base;
                }
            }
        }
        Ok(mols)
    }
}

/// Join chunks into one list of records that share their dictionaries.
pub(crate) fn merge(mut chunks: Vec<ChunkRecords>) -> ChunkRecords {
    let shared = chunks.windows(2).all(|pair| {
        same(&pair[0].shapes, &pair[1].shapes) && same(&pair[0].patterns, &pair[1].patterns)
    });
    let (shapes, patterns) = if shared {
        chunks
            .first()
            .map(|c| (c.shapes.clone(), c.patterns.clone()))
            .unwrap_or_default()
    } else {
        let (mut shapes, mut patterns) = (Table::default(), Table::default());
        let ids: Vec<(Vec<u32>, Vec<u32>)> = chunks
            .iter_mut()
            .map(|chunk| {
                let local = Arc::unwrap_or_clone(std::mem::take(&mut chunk.shapes));
                let shape_ids: Vec<u32> = local.into_iter().map(|s| shapes.id(s)).collect();
                let local = Arc::unwrap_or_clone(std::mem::take(&mut chunk.patterns));
                let pattern_ids = local
                    .into_iter()
                    .map(|mut pattern| {
                        for alternative in &mut pattern {
                            if alternative.shape != SAME_SHAPE {
                                alternative.shape = shape_ids[alternative.shape as usize];
                            }
                        }
                        patterns.id(pattern)
                    })
                    .collect();
                (shape_ids, pattern_ids)
            })
            .collect();
        chunks
            .par_iter_mut()
            .zip(ids)
            .for_each(|(chunk, (shape_ids, pattern_ids))| {
                for m in &mut chunk.mols {
                    for rep in m.chains.iter_mut().flat_map(|c| c.reps.iter_mut()) {
                        rep.1 = shape_ids[rep.1 as usize];
                    }
                    for mm in &mut m.mms {
                        mm.1 = shape_ids[mm.1 as usize];
                        if !pattern_ids.is_empty() {
                            mm.2 = pattern_ids[mm.2 as usize];
                        }
                    }
                }
            });
        (
            Arc::new(shapes.into_values()),
            Arc::new(patterns.into_values()),
        )
    };
    ChunkRecords {
        mols: concat(chunks.into_iter().map(|c| c.mols).collect()),
        shapes,
        patterns,
    }
}

/// Concatenate by moving in parallel; a hundred million records are about 9 GB.
fn concat(parts: Vec<Vec<MolRec>>) -> Vec<MolRec> {
    let total = parts.iter().map(Vec::len).sum();
    let mut out: Vec<MolRec> = Vec::with_capacity(total);
    let mut targets = Vec::with_capacity(parts.len());
    let mut spare = &mut out.spare_capacity_mut()[..total];
    for part in &parts {
        let (target, rest) = spare.split_at_mut(part.len());
        targets.push(target);
        spare = rest;
    }
    parts
        .into_par_iter()
        .zip(targets)
        .for_each(|(part, target)| {
            for (slot, record) in target.iter_mut().zip(part) {
                slot.write(record);
            }
        });
    // SAFETY: the targets partition the first `total` slots and each was filled completely.
    unsafe { out.set_len(total) };
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use smallvec::smallvec;

    fn blocks(blocks: &[(u32, u32)]) -> Shape {
        Shape {
            blocks: blocks.to_vec(),
        }
    }

    fn alternative(offset: i64, shape: u32) -> PatAlt {
        PatAlt {
            chrom: 1,
            offset,
            strand_flip: false,
            shape,
        }
    }

    /// Two chunks that number the same shapes differently, and one without multimappers.
    fn chunks() -> Vec<ChunkRecords> {
        let record = |cell, shape, mms: &[(u32, u32)]| MolRec {
            cell,
            umi_class: cell,
            chrom: 0,
            strand_rev: false,
            chains: smallvec![MolChain {
                weight: 1,
                reps: smallvec![(10 * cell, shape)]
            }],
            mms: mms
                .iter()
                .map(|&(shape, pattern)| (5, shape, pattern, 1))
                .collect(),
        };
        let chunk = |mols, shapes: &[Shape], patterns: &[Vec<PatAlt>]| ChunkRecords {
            mols,
            shapes: Arc::new(shapes.to_vec()),
            patterns: Arc::new(patterns.to_vec()),
        };
        let (short, long) = (blocks(&[(0, 50)]), blocks(&[(0, 90)]));
        let spliced = blocks(&[(0, 40), (900, 50)]);
        vec![
            chunk(
                vec![record(1, 0, &[(1, 0)]), record(2, 1, &[])],
                &[short.clone(), long.clone()],
                &[vec![alternative(7, SAME_SHAPE), alternative(9, 0)]],
            ),
            chunk(
                vec![record(3, 2, &[(0, 1), (1, 0)])],
                &[long.clone(), short.clone(), spliced],
                &[
                    vec![alternative(3, 2)],
                    vec![alternative(7, SAME_SHAPE), alternative(9, 1)],
                ],
            ),
            chunk(vec![record(4, 0, &[])], &[long], &[]),
        ]
    }

    /// Cell, shapes, and offsets and shapes of alternative places.
    type Spelled = (u32, Vec<Shape>, Vec<(i64, Shape)>);

    /// Records with their dictionary entries in place of ids.
    fn spelled_out(mols: &[MolRec], shapes: &[Shape], patterns: &[Vec<PatAlt>]) -> Vec<Spelled> {
        let shape = |id: u32| shapes[id as usize].clone();
        mols.iter()
            .map(|m| {
                let reps = m.chains.iter().flat_map(|c| &c.reps).map(|r| shape(r.1));
                let own = m.mms.iter().map(|mm| shape(mm.1));
                let places = m.mms.iter().flat_map(|mm| {
                    patterns[mm.2 as usize].iter().map(move |alternative| {
                        let id = Some(alternative.shape).filter(|&id| id != SAME_SHAPE);
                        (alternative.offset, shape(id.unwrap_or(mm.1)))
                    })
                });
                (m.cell, reps.chain(own).collect(), places.collect())
            })
            .collect()
    }

    fn expected() -> Vec<Spelled> {
        let spell = |c: &ChunkRecords| spelled_out(&c.mols, &c.shapes, &c.patterns);
        chunks().iter().flat_map(spell).collect()
    }

    #[test]
    fn merged_chunks_share_each_entry_once() {
        let merged = merge(chunks());
        assert_eq!(
            spelled_out(&merged.mols, &merged.shapes, &merged.patterns),
            expected()
        );
        assert_eq!((merged.shapes.len(), merged.patterns.len()), (3, 2));
        assert!(merge(Vec::new()).mols.is_empty());
    }

    #[test]
    fn adopted_chunks_keep_their_meaning() {
        let mut all = Dictionaries::default();
        let mut mols = Vec::new();
        for chunk in chunks() {
            mols.extend(all.adopt(chunk).unwrap());
        }
        assert_eq!(spelled_out(&mols, &all.shapes, &all.patterns), expected());
    }

    #[test]
    fn dictionaries_shared_by_chunks_are_taken_once() {
        let first = chunks().swap_remove(0);
        let mut all = Dictionaries::default();
        for _ in 0..3 {
            let copy = ChunkRecords {
                mols: first.mols.clone(),
                shapes: first.shapes.clone(),
                patterns: first.patterns.clone(),
            };
            let mols = all.adopt(copy).unwrap();
            let expected = spelled_out(&first.mols, &first.shapes, &first.patterns);
            assert_eq!(spelled_out(&mols, &all.shapes, &all.patterns), expected);
        }
        assert_eq!((all.shapes.len(), all.patterns.len()), (2, 1));
    }
}
