//! Genes and transcripts that reads are compatible with, each worked out once.
//!
//! The rules compare the ends of a read with exon boundaries and its junctions with introns. Reads
//! on the same strand with the same junctions therefore get the same answer if their first bases
//! lie between the same two neighbouring boundaries, and their last bases do too. Most reads repeat
//! such a combination, so the annotation is consulted only for the first of them.

use crate::rows::placement_from_parts_into;
use anno::assign::{
    align_vs_transcript_min_overlap, concordant_genes_stranded_into, velocyto_bits, GeneFullIndex,
    SoloStrand, BOUNDARY_TOLERANCE,
};
use anno::segments::Segments;
use anno::Annotation;
use evidence_io::archive::Shape;
use evidence_io::{Placement, Strand};
use rustc_hash::FxHashMap;
use smallvec::SmallVec;
use std::hash::Hash;
use std::sync::atomic::{AtomicU32, Ordering};

/// One alignment of a read, on a chromosome of the annotation.
#[derive(Clone, Copy)]
pub(crate) struct Read<'a> {
    pub chrom: u32,
    pub pos: u32,
    pub reverse: bool,
    pub shape: &'a Shape,
}

impl Read<'_> {
    fn blocks(&self) -> impl Iterator<Item = (u32, u32)> + '_ {
        let blocks = self.shape.blocks.iter();
        blocks.map(|&(offset, len)| (self.pos + offset, self.pos + offset + len))
    }

    /// The first and the last base. `None` if one of the outer blocks is empty.
    fn ends(&self) -> Option<(u32, u32)> {
        let (&(_, first), &(offset, last)) =
            (self.shape.blocks.first()?, self.shape.blocks.last()?);
        (first > 0 && last > 0).then(|| (self.pos, self.pos + offset + last - 1))
    }

    fn place(&self, place: &mut Placement) {
        placement_from_parts_into(place, self.chrom, self.pos, self.reverse, self.shape, 1);
    }
}

type Junctions = SmallVec<[(u32, u32); 3]>;

/// What a thread knows about reads, by the segments of their ends and by their junctions.
struct Memo<T> {
    unspliced: FxHashMap<(u32, u32), T>,
    spliced: FxHashMap<(u32, u32, Junctions), T>,
}

impl<T> Default for Memo<T> {
    fn default() -> Self {
        Self {
            unspliced: FxHashMap::default(),
            spliced: FxHashMap::default(),
        }
    }
}

impl<T: Copy> Memo<T> {
    fn get(&mut self, (first, last): (u32, u32), read: Read<'_>, ask: impl FnOnce() -> T) -> T {
        fn get<K: Hash + Eq, T: Copy>(
            known: &mut FxHashMap<K, T>,
            key: K,
            ask: impl FnOnce() -> T,
        ) -> T {
            *known.entry(key).or_insert_with(ask)
        }
        let blocks = &read.shape.blocks;
        if blocks.len() == 1 {
            return get(&mut self.unspliced, (first, last), ask);
        }
        let end = |block: (u32, u32)| read.pos + block.0 + block.1;
        let junctions = blocks
            .windows(2)
            .map(|pair| (end(pair[0]), read.pos + pair[1].0));
        get(&mut self.spliced, (first, last, junctions.collect()), ask)
    }

    fn clear(&mut self) {
        self.unspliced.clear();
        self.spliced.clear();
    }
}

fn no_placement() -> Placement {
    Placement {
        chrom: 0,
        strand: Strand::Forward,
        blocks: Vec::new(),
        junctions: Vec::new(),
        nm: 0,
        score: 0,
        nh: 1,
        clip: (0, 0),
    }
}

/// The genes of a read, as far as counting needs to know them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Genes {
    None,
    One(u32),
    Many,
}

impl Genes {
    fn of(genes: &[u32]) -> Self {
        match *genes {
            [] => Self::None,
            [gene] => Self::One(gene),
            _ => Self::Many,
        }
    }

    pub(crate) fn union(self, other: Self) -> Self {
        match (self, other) {
            (Self::None, genes) | (genes, Self::None) => genes,
            (Self::One(a), Self::One(b)) if a == b => self,
            _ => Self::Many,
        }
    }

    pub(crate) fn only(self) -> Option<u32> {
        match self {
            Self::One(gene) => Some(gene),
            _ => None,
        }
    }
}

/// [`Genes`] that threads share. Zero stands for genes that are not known yet.
#[derive(Default)]
struct SharedGenes(AtomicU32);

impl SharedGenes {
    const NONE: u32 = u32::MAX;
    const MANY: u32 = u32::MAX - 1;

    fn get(&self) -> Option<Genes> {
        match self.0.load(Ordering::Relaxed) {
            0 => None,
            Self::NONE => Some(Genes::None),
            Self::MANY => Some(Genes::Many),
            gene => Some(Genes::One(gene - 1)),
        }
    }

    fn set(&self, genes: Genes) {
        let value = match genes {
            Genes::None => Self::NONE,
            Genes::Many => Self::MANY,
            Genes::One(gene) => gene + 1,
        };
        self.0.store(value, Ordering::Relaxed);
    }
}

/// Finds the genes of reads by the rule of STARsolo's `Gene` or `GeneFull`.
pub(crate) struct GeneLookup<'a> {
    anno: &'a Annotation,
    solo_strand: SoloStrand,
    gene_full: Option<GeneFullIndex>,
    segments: Segments,
    /// Genes of unspliced reads that lie in one segment, by segment and strand.
    within: Vec<SharedGenes>,
}

/// Per-thread state of [`GeneLookup`].
pub(crate) struct GeneScratch {
    place: Placement,
    overlapping: Vec<u32>,
    genes: Vec<u32>,
    memo: Memo<Genes>,
}

impl Default for GeneScratch {
    fn default() -> Self {
        Self {
            place: no_placement(),
            overlapping: Vec::new(),
            genes: Vec::new(),
            memo: Memo::default(),
        }
    }
}

impl GeneScratch {
    /// Forget all reads, which bounds the memory for them.
    pub(crate) fn clear(&mut self) {
        self.memo.clear();
    }
}

impl<'a> GeneLookup<'a> {
    pub(crate) fn new(anno: &'a Annotation, solo_strand: SoloStrand, gene_full: bool) -> Self {
        let segments = Segments::new(anno, 0);
        Self {
            anno,
            solo_strand,
            gene_full: gene_full.then(|| GeneFullIndex::new(anno)),
            within: (0..2 * segments.len())
                .map(|_| SharedGenes::default())
                .collect(),
            segments,
        }
    }

    pub(crate) fn genes(&self, read: Read<'_>, scratch: &mut GeneScratch) -> Genes {
        let GeneScratch {
            place,
            overlapping,
            genes,
            memo,
        } = scratch;
        let mut ask = || {
            if let Some(index) = &self.gene_full {
                let (strand, blocks) = (self.solo_strand, read.blocks());
                index.genes_for_blocks_into(read.chrom, read.reverse, strand, blocks, genes);
            } else {
                read.place(place);
                let (anno, strand) = (self.anno, self.solo_strand);
                concordant_genes_stranded_into(place, anno, read.chrom, strand, overlapping, genes);
            }
            Genes::of(genes)
        };
        let segment = |pos| Some(self.segments.at(read.chrom, pos)? << 1 | u32::from(read.reverse));
        let ends = read
            .ends()
            .and_then(|(first, last)| Some((segment(first)?, segment(last)?)));
        let Some((first, last)) = ends else {
            return ask();
        };
        if first == last && read.shape.blocks.len() == 1 {
            let shared = &self.within[first as usize];
            return shared.get().unwrap_or_else(|| {
                let genes = ask();
                shared.set(genes);
                genes
            });
        }
        memo.get((first, last), read, ask)
    }
}

/// Finds the transcripts that reads are compatible with by the rule of STARsolo's `Velocyto`, and
/// in which ways they are.
pub(crate) struct TranscriptLookup<'a> {
    anno: &'a Annotation,
    solo_strand: SoloStrand,
    segments: Segments,
}

/// Per-thread state of [`TranscriptLookup`].
pub(crate) struct TranscriptScratch {
    place: Placement,
    overlapping: Vec<u32>,
    memo: Memo<(u32, u32)>,
    /// Lists that `memo` points into.
    lists: Vec<(u32, u8)>,
}

impl Default for TranscriptScratch {
    fn default() -> Self {
        Self {
            place: no_placement(),
            overlapping: Vec::new(),
            memo: Memo::default(),
            lists: Vec::new(),
        }
    }
}

impl TranscriptScratch {
    /// Forget all reads, which bounds the memory for them.
    pub(crate) fn clear(&mut self) {
        self.memo.clear();
        self.lists.clear();
    }
}

impl<'a> TranscriptLookup<'a> {
    pub(crate) fn new(anno: &'a Annotation, solo_strand: SoloStrand) -> Self {
        Self {
            anno,
            solo_strand,
            segments: Segments::new(anno, BOUNDARY_TOLERANCE),
        }
    }

    /// Transcripts in increasing order, with their type bits.
    pub(crate) fn transcripts<'s>(
        &self,
        read: Read<'_>,
        scratch: &'s mut TranscriptScratch,
    ) -> &'s [(u32, u8)] {
        let TranscriptScratch {
            place,
            overlapping,
            memo,
            lists,
        } = scratch;
        let mut ask = || {
            read.place(place);
            self.anno
                .overlapping_into(read.chrom, place.start(), place.end(), overlapping);
            let from = lists.len();
            for &t in overlapping.iter() {
                let transcript = &self.anno.transcripts[t as usize];
                if self
                    .solo_strand
                    .accepts(read.reverse, transcript.strand_rev)
                {
                    let kind = align_vs_transcript_min_overlap(place, transcript);
                    lists.extend(kind.map(|kind| (t, velocyto_bits(kind))));
                }
            }
            lists[from..].sort_unstable();
            (from as u32, lists.len() as u32)
        };
        // Short blocks are not judged. The lengths of inner blocks follow from the junctions.
        let short = |block: Option<&(u32, u32)>| block.is_some_and(|b| b.1 <= BOUNDARY_TOLERANCE);
        let blocks = &read.shape.blocks;
        let key = |pos, flag| Some(self.segments.at(read.chrom, pos)? << 1 | u32::from(flag));
        let ends = read.ends().and_then(|(first, last)| {
            let (first, last) = (
                key(first, short(blocks.first()))?,
                key(last, short(blocks.last()))?,
            );
            Some((first << 1 | u32::from(read.reverse), last))
        });
        let (from, to) = match ends {
            Some(ends) => memo.get(ends, read, ask),
            None => ask(),
        };
        &lists[from as usize..to as usize]
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use anno::Exon;

    /// Pseudorandom numbers below a limit.
    struct Numbers(u64);

    impl Numbers {
        fn below(&mut self, limit: u32) -> u32 {
            self.0 = self
                .0
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            ((self.0 >> 33) % u64::from(limit)) as u32
        }
    }

    /// Exons of 1 to 40 bases with introns of the same size, so that many reads end near one.
    fn annotation(numbers: &mut Numbers) -> Annotation {
        let mut gtf = String::new();
        for t in 0..30 {
            let (chrom, gene) = (1 + t % 2, t / 3);
            let strand = if gene % 2 == 0 { '+' } else { '-' };
            let mut start = 1 + numbers.below(600);
            for _ in 0..1 + numbers.below(6) {
                let end = start + numbers.below(40);
                gtf += &format!(
                    "chr{chrom}\tX\texon\t{start}\t{end}\t.\t{strand}\t.\tgene_id \"G{gene}_{chrom}\"; transcript_id \"T{t}\";\n"
                );
                start = end + 2 + numbers.below(40);
            }
        }
        let path = std::env::temp_dir().join(format!("gravlax-lookup-{}.gtf", std::process::id()));
        std::fs::write(&path, gtf).unwrap();
        let anno = Annotation::from_gtf(&path).unwrap();
        std::fs::remove_file(path).unwrap();
        anno
    }

    /// A read that takes most of its junctions from a transcript.
    fn shape(numbers: &mut Numbers, exons: &[Exon]) -> (u32, Shape) {
        let first = numbers.below(exons.len() as u32) as usize;
        let last = first + numbers.below((exons.len() - first) as u32) as usize;
        let start = (exons[first].start + numbers.below(50))
            .saturating_sub(10)
            .min(exons[first].end - 1);
        let (mut at, mut blocks) = (start, Vec::new());
        for pair in exons[first..=last].windows(2) {
            let end = pair[0].end + u32::from(numbers.below(20) == 0);
            blocks.push((at - start, end - at));
            at = pair[1].start.max(end + 1);
        }
        blocks.push((at - start, 1 + numbers.below(50)));
        (start, Shape { blocks })
    }

    #[test]
    fn remembered_answers_equal_fresh_ones() {
        let mut numbers = Numbers(1);
        let anno = annotation(&mut numbers);
        for strand in [
            SoloStrand::Forward,
            SoloStrand::Reverse,
            SoloStrand::Unstranded,
        ] {
            let lookups = [false, true].map(|full| GeneLookup::new(&anno, strand, full));
            let mut scratches = [GeneScratch::default(), GeneScratch::default()];
            let transcripts = TranscriptLookup::new(&anno, strand);
            let mut known = TranscriptScratch::default();
            let (mut place, mut buffer, mut genes) = (no_placement(), Vec::new(), Vec::new());
            let mut spliced = 0;
            for _ in 0..40_000 {
                let t = &anno.transcripts[numbers.below(anno.transcripts.len() as u32) as usize];
                let (pos, shape) = shape(&mut numbers, &t.exons);
                spliced += u32::from(shape.blocks.len() > 1);
                let read = Read {
                    chrom: t.chrom,
                    pos,
                    reverse: numbers.below(2) == 1,
                    shape: &shape,
                };
                read.place(&mut place);

                let mut genes_of = |i: usize| lookups[i].genes(read, &mut scratches[i]);
                concordant_genes_stranded_into(
                    &place,
                    &anno,
                    t.chrom,
                    strand,
                    &mut buffer,
                    &mut genes,
                );
                assert_eq!(genes_of(0), Genes::of(&genes), "{place:?}");
                let index = lookups[1].gene_full.as_ref().unwrap();
                index.genes_into(&place, t.chrom, strand, &mut genes);
                assert_eq!(genes_of(1), Genes::of(&genes), "{place:?}");

                let mut expected = Vec::new();
                for (i, t) in (0..).zip(&anno.transcripts) {
                    if t.chrom == read.chrom && strand.accepts(read.reverse, t.strand_rev) {
                        let kind = align_vs_transcript_min_overlap(&place, t);
                        expected.extend(kind.map(|kind| (i, velocyto_bits(kind))));
                    }
                }
                let found = transcripts.transcripts(read, &mut known);
                assert_eq!(found, expected, "{place:?}");
            }
            // The answers were mostly remembered ones, or this shows nothing.
            let remembered = |memo: usize| (1..20_000).contains(&memo);
            assert!(remembered(known.memo.unspliced.len()) && remembered(known.memo.spliced.len()));
            assert!(spliced > 10_000);
        }
    }

    #[test]
    fn genes_unite() {
        let all = [Genes::None, Genes::One(0), Genes::One(1), Genes::Many];
        for (a, b) in all.iter().flat_map(|&a| all.map(|b| (a, b))) {
            let expected = match (a, b) {
                (Genes::None, other) | (other, Genes::None) => other,
                (a, b) if a == b => a,
                _ => Genes::Many,
            };
            assert_eq!(a.union(b), expected);
            let shared = SharedGenes::default();
            assert_eq!(shared.get(), None);
            shared.set(a);
            assert_eq!(shared.get(), Some(a));
        }
    }
}
