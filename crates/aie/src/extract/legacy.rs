//! Conversion between a molecule store and whole-shape records.
//!
//! Direct-BAM replay and several diagnostics work on [`Extracted`]. The opposite direction brings
//! records that exist only in that form, such as those of older archives, into a store that can be
//! written.

use super::schedule::in_order_with;
use super::store::{CellClasses, Record};
use super::{Extraction, MoleculeStore};
use crate::rows::{
    ConsumedFileIdentity, Extracted, ExtractedTerminalTails, MolRec, UmiExtractConfig, SAME_SHAPE,
};
use crate::shapes::{merge, ChunkRecords, Expander};
use crate::umicodec::{
    has_shared_chrom, is_homopolymer, CellBlock, CellBlocks, HybridEncoder, HybridSection,
    HybridUmiStore,
};
use anyhow::{bail, Context, Result};
use evidence_io::chain::{factor, ChainDict, Geometry, UNSPLICED};
use evidence_io::chunk::{ChainEvidence, Molecule, Signature};
use evidence_io::pattern::{Alternative, PatternDict, Placed, Scratch};
use rayon::prelude::*;
use rustc_hash::FxHashMap;

/// UMI adjacency in the form an archive stores it.
pub(crate) enum UmiEvidence {
    /// Hamming-one pairs of UMI classes within each cell.
    Edges(Vec<(u32, u32)>),
    Hybrid(HybridSection),
}

impl MoleculeStore {
    pub(crate) fn umi_evidence(&self, config: UmiExtractConfig) -> Result<UmiEvidence> {
        Ok(match config {
            UmiExtractConfig::GlobalEdges => UmiEvidence::Edges(self.global_edges()?),
            UmiExtractConfig::CellHybrid {
                hamming_d,
                edge_scope,
            } => {
                let encoder = HybridEncoder::new(self.umi_len.max(1), hamming_d, edge_scope)?;
                let parts = in_order_with(self.n_partitions(), |classes: &mut CellClasses, p| {
                    self.cell_classes(p, classes)?;
                    let (mut cells, mut blocks) = (Vec::new(), CellBlocks::default());
                    let mut homopolymers = Vec::new();
                    for (cell, mine) in classes.cells() {
                        let chroms = |i: u32| classes.chroms(mine.start + i as usize);
                        let related = |a, b| has_shared_chrom(chroms(a), chroms(b));
                        encoder.cell(&classes.umis[mine.clone()], related, &mut blocks);
                        cells.push(cell);
                        let repeats = |&i: &usize| is_homopolymer(classes.umis[i], self.umi_len);
                        homopolymers.extend(mine.filter(repeats).map(|i| classes.class(i)));
                    }
                    cells.shrink_to_fit();
                    blocks.shrink_to_fit();
                    Ok((cells, blocks, homopolymers))
                })?;
                let mut cells: Vec<(u32, CellBlock<'_>)> = parts
                    .iter()
                    .flat_map(|(cells, blocks, _)| cells.iter().copied().zip(blocks.iter()))
                    .collect();
                cells.par_sort_unstable_by_key(|c| c.0);
                let mut homopolymers: Vec<u32> = parts.iter().flat_map(|p| &p.2).copied().collect();
                homopolymers.sort_unstable();
                let blocks = cells.iter().map(|c| c.1);
                UmiEvidence::Hybrid(encoder.assemble(blocks, homopolymers))
            }
        })
    }

    fn global_edges(&self) -> Result<Vec<(u32, u32)>> {
        let edges = in_order_with(self.n_partitions(), |classes: &mut CellClasses, p| {
            self.cell_classes(p, classes)?;
            let mut edges = Vec::new();
            for (_, mine) in classes.cells() {
                let mut by_umi: Vec<(u32, u32)> =
                    mine.map(|i| (classes.umis[i], classes.class(i))).collect();
                by_umi.sort_unstable();
                for &(umi, class) in &by_umi {
                    for other in crate::graph::neighbors_1mm_pub(umi) {
                        if other > umi {
                            if let Ok(i) = by_umi.binary_search_by_key(&other, |u| u.0) {
                                let peer = by_umi[i].1;
                                edges.push((class.min(peer), class.max(peer)));
                            }
                        }
                    }
                }
            }
            Ok(edges)
        })?;
        let mut edges = edges.concat();
        edges.par_sort_unstable();
        edges.dedup();
        Ok(edges)
    }

    /// Expand every record.
    pub(crate) fn to_extracted(&self, umi: UmiExtractConfig) -> Result<Extracted> {
        let chunks: Vec<ChunkRecords> = self
            .chunks
            .par_iter()
            .with_max_len(1)
            .map(|chunk| {
                let head = &chunk.head;
                let mut out =
                    Expander::new(head.chrom, head.records, &self.chains, Some(&self.patterns));
                self.visit(chunk, |m| out.push(m))?;
                Ok(out.finish())
            })
            .collect::<Result<_>>()?;
        let ChunkRecords {
            mols,
            shapes,
            patterns,
        } = merge(chunks);
        let (edges, umi_hybrid) = match self.umi_evidence(umi)? {
            UmiEvidence::Edges(edges) => (edges, None),
            UmiEvidence::Hybrid(section) => {
                let decoded =
                    HybridUmiStore::decode(&section.bytes, self.n_cells(), &self.class_cells)?;
                (Vec::new(), Some(decoded))
            }
        };
        Ok(Extracted {
            mols,
            edges,
            umi_hybrid,
            cells: if self.cell_names.is_some() {
                (0..self.n_cells() as u32).collect()
            } else {
                self.packed_cells.clone()
            },
            cell_names: self.cell_names.clone(),
            shapes: std::sync::Arc::unwrap_or_clone(shapes),
            patterns: std::sync::Arc::unwrap_or_clone(patterns),
            n_classes: self.n_classes,
            chrom_names: self.chrom_names.clone(),
        })
    }

    /// Describe whole-shape records natively. They keep their order, cells and classes; UMI values
    /// are not part of [`Extracted`], so the result has no [`MoleculeStore::umi_evidence`].
    pub(crate) fn from_extracted(
        x: &Extracted,
        tails: Option<&ExtractedTerminalTails>,
        tile_bp: u32,
        max_chunk_records: usize,
    ) -> Result<Self> {
        let mut absolute = Vec::new();
        let mut blocks = |pos: u32, shape: u32| -> Result<Vec<(u32, u32)>> {
            absolute.clear();
            let shape = x
                .shapes
                .get(shape as usize)
                .context("record names a missing shape")?;
            for &(offset, len) in &shape.blocks {
                let start = pos
                    .checked_add(offset)
                    .context("aligned block exceeds u32")?;
                absolute.push((
                    start,
                    start
                        .checked_add(len)
                        .context("aligned block exceeds u32")?,
                ));
            }
            Ok(absolute.clone())
        };

        // Every placement, first as provisional chains.
        let mut chain_ids: FxHashMap<(u32, Vec<(u32, u32)>), u32> = FxHashMap::default();
        let mut geometry = |chrom: u32, pos: u32, shape: u32| -> Result<Geometry> {
            let mut introns = Vec::new();
            let blocks = blocks(pos, shape)?;
            if blocks.is_empty() {
                bail!("record names an empty shape");
            }
            let len = factor(&blocks, &mut introns);
            let chain = if introns.is_empty() {
                UNSPLICED
            } else {
                let next = chain_ids.len() as u32 + 1;
                *chain_ids.entry((chrom, introns)).or_insert(next)
            };
            Ok(Geometry { pos, chain, len })
        };
        struct Read {
            at: Geometry,
            others: Vec<Placed>,
            weight: u32,
        }
        let mut records: Vec<(Molecule, Vec<Read>)> = Vec::with_capacity(x.mols.len());
        let mut tails = tails.map_or(&[][..], |t| &t.molecules).iter().peekable();
        let mut next_class = 0u32;
        for (ordinal, m) in x.mols.iter().enumerate() {
            let MolRec {
                cell,
                umi_class: class,
                chrom,
                strand_rev: reverse,
                ..
            } = *m;
            let fresh = class == next_class;
            if class > next_class || x.cells.len() <= cell as usize {
                bail!("record {ordinal} breaks the numbering of UMI classes or cells");
            }
            next_class += u32::from(fresh);
            let mut out = Molecule {
                anchor: m.anchor(),
                cell,
                class,
                reverse,
                fresh,
                ..Default::default()
            };
            for chain in &m.chains {
                let &(pos, shape) = chain.reps.first().context("splice chain without a read")?;
                let first = geometry(chrom, pos, shape)?;
                let second = match chain.reps.get(1) {
                    Some(&(pos, shape)) => {
                        let second = geometry(chrom, pos, shape)?;
                        if second.chain != first.chain || second.pos < first.pos {
                            bail!("the two reads kept for a splice chain disagree");
                        }
                        Some((second.pos, second.len))
                    }
                    None => None,
                };
                let Geometry {
                    pos,
                    chain: id,
                    len,
                } = first;
                out.chains.push(ChainEvidence {
                    weight: chain.weight,
                    chain: id,
                    pos,
                    len,
                    second,
                });
            }
            let mut reads = Vec::new();
            for &(pos, shape, pattern, weight) in &m.mms {
                let at = geometry(chrom, pos, shape)?;
                let listed = x
                    .patterns
                    .get(pattern as usize)
                    .context("missing pattern")?;
                let mut others = Vec::with_capacity(listed.len());
                let mut anchor_seen = false;
                for a in listed {
                    let start = u32::try_from(pos as i64 + a.offset)
                        .context("multimapper alternative lies outside its chromosome")?;
                    let shape = if a.shape == SAME_SHAPE {
                        shape
                    } else {
                        a.shape
                    };
                    let placed = Placed {
                        chrom: a.chrom,
                        reverse: reverse != a.strand_flip,
                        at: geometry(a.chrom, start, shape)?,
                    };
                    // The anchor is one of the alternatives; a native pattern implies it.
                    if !anchor_seen && placed == (Placed { chrom, reverse, at }) {
                        anchor_seen = true;
                    } else {
                        others.push(placed);
                    }
                }
                reads.push(Read { at, others, weight });
            }
            if let Some(mine) = tails.next_if(|t| t.molecule_ordinal == ordinal as u64) {
                out.tails = mine.events.clone();
            }
            records.push((out, reads));
        }
        if tails.next().is_some() || next_class != x.n_classes {
            bail!("terminal tails or UMI classes refer to missing records");
        }

        // Canonical chain ids, then patterns relative to their anchors.
        let mut sorted: Vec<_> = chain_ids.into_iter().collect();
        sorted.sort_unstable();
        let mut chains = ChainDict::default();
        let mut rank = vec![UNSPLICED; sorted.len() + 1];
        for ((chrom, introns), id) in &sorted {
            chains.push(*chrom, introns)?;
            rank[*id as usize] = chains.len() as u32;
        }
        let ranked = |at: Geometry| Geometry {
            chain: rank[at.chain as usize],
            ..at
        };
        let mut patterns = PatternDict::default();
        let mut pattern_ids: FxHashMap<Vec<Alternative>, u32> = FxHashMap::default();
        let mut scratch = Scratch::default();
        let mut out = Vec::with_capacity(records.len());
        for ((mut m, reads), source) in records.into_iter().zip(&x.mols) {
            for e in &mut m.chains {
                e.chain = rank[e.chain as usize];
            }
            m.chains
                .sort_unstable_by_key(|e| (e.pos, e.chain, std::cmp::Reverse(e.len)));
            for read in reads {
                let anchor = Placed {
                    chrom: source.chrom,
                    reverse: m.reverse,
                    at: ranked(read.at),
                };
                let mut others = read.others;
                others.iter_mut().for_each(|o| o.at = ranked(o.at));
                others.sort_unstable();
                let pattern: Vec<Alternative> = others
                    .iter()
                    .map(|other| Alternative::relate(&anchor, other, &chains, &mut scratch))
                    .collect::<Result<_>>()?;
                let next = patterns.len() as u32;
                let id = match pattern_ids.get(&pattern) {
                    Some(&id) => id,
                    None => {
                        patterns.push(pattern.iter().copied())?;
                        pattern_ids.insert(pattern, next);
                        next
                    }
                };
                let same = |s: &&mut Signature| s.at == anchor.at && s.pattern == id;
                match m.signatures.iter_mut().find(same) {
                    Some(s) => s.weight += read.weight,
                    None => m.signatures.push(Signature {
                        at: anchor.at,
                        pattern: id,
                        weight: read.weight,
                    }),
                }
            }
            m.signatures.sort_by_key(|s| s.at);
            out.push(Record {
                chrom: source.chrom,
                molecule: m,
            });
        }
        let (packed_cells, cell_names) = match &x.cell_names {
            Some(names) => (Vec::new(), Some(names.clone())),
            None => (x.cells.clone(), None),
        };
        Self::from_records(
            out,
            super::store::Dictionaries {
                chrom_names: x.chrom_names.clone(),
                chains,
                patterns,
                packed_cells,
                cell_names,
                umi_len: 0,
            },
            tile_bp,
            max_chunk_records,
        )
    }
}

impl Extraction {
    pub(crate) fn into_extracted(
        self,
        umi: UmiExtractConfig,
    ) -> Result<(Extracted, Option<ConsumedFileIdentity>)> {
        Ok((self.evidence.to_extracted(umi)?, self.identity))
    }

    pub(crate) fn required_identity(&mut self) -> Result<ConsumedFileIdentity> {
        self.identity
            .take()
            .context("extraction did not record a BAM identity")
    }
}
