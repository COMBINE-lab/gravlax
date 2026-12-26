//! STARsolo's Velocyto counts from archive records: a port of `SoloFeature_countVelocyto.cpp` and
//! `alignToTranscriptMinOverlap`.
//!
//! Only uniquely mapped reads count, as in STAR. Each read is compatible with some transcripts,
//! in one or more ways (exonic, intronic, across the boundary). A UMI is compatible with the
//! transcripts that all its reads share, and the ways add up. UMI classes are numbered per cell
//! and not per locus, so a UMI seen at two loci shares no transcript and drops out, as with
//! STAR's `cuTrTypes[iCB][umi]`. The one or two stored reads of a splice chain stand in for all
//! of its reads.
//!
//! UMIs are corrected as for the Gene feature. With [`UmiFilter::BestGene`] all reads of a class
//! follow the correction of the gene that the class counts for. STAR corrects the reads of every
//! gene separately, drops those whose UMI does not count for their gene, and leaves reads without
//! a gene as they are, which [`UmiFilter::Starsolo`] does as well.

use crate::rows::{
    placement_from_parts_into, Assigned, Correction, Dictionary, Extracted, MolRec,
    ReplayRowsAccumulator, Row, RowScratch, UmiFilter, REPLAY_SHARDS, TASK_RECORDS,
};
use anno::assign::{VB_CONCORDANT, VB_EXONINTRON, VB_INTRON, VB_SPAN};
use anyhow::Result;
use evidence_io::archive::put_varint;
use evidence_io::{Placement, Strand};
use rayon::prelude::*;
use rustc_hash::FxHashMap;

/// Per (cell, gene): spliced, unspliced and ambiguous UMIs, and whether the archive holds every
/// distinct read behind them.
pub type VelocityCounts = Vec<((u32, u32), ([u32; 3], bool))>;

/// Compatible transcripts in increasing order, with the ways they are compatible.
type Transcripts = Vec<(u32, u8)>;

/// The compatible transcripts of the records of some cells, byte-coded.
#[derive(Default)]
pub(crate) struct Evidence {
    /// Cell and UMI class.
    records: Vec<(u32, u32)>,
    /// The gene of the reads behind each record, if it matters for their correction.
    genes: Vec<Option<u32>>,
    /// Per record: number of transcripts and completeness, then the step to each transcript
    /// together with its four type bits.
    lists: Vec<u8>,
}

impl Evidence {
    fn push(&mut self, cell: u32, class: u32, complete: bool, transcripts: &[(u32, u8)]) {
        self.records.push((cell, class));
        put_varint(
            &mut self.lists,
            (transcripts.len() as u64) << 1 | u64::from(complete),
        );
        let mut previous = 0;
        for &(transcript, bits) in transcripts {
            put_varint(
                &mut self.lists,
                u64::from(transcript - previous) << 4 | u64::from(bits),
            );
            previous = transcript;
        }
    }

    fn concat(pieces: Vec<Self>) -> Self {
        fn join<T: Copy>(pieces: &[Evidence], part: impl Fn(&Evidence) -> &Vec<T>) -> Vec<T> {
            let mut all = Vec::with_capacity(pieces.iter().map(|p| part(p).len()).sum());
            pieces.iter().for_each(|p| all.extend_from_slice(part(p)));
            all
        }
        Self {
            records: join(&pieces, |p| &p.records),
            genes: join(&pieces, |p| &p.genes),
            lists: join(&pieces, |p| &p.lists),
        }
    }

    /// Count UMIs. `corrections` tells which reads belong to another class or to none.
    fn count(
        self,
        corrections: Vec<Correction>,
        anno: &anno::Annotation,
    ) -> (VelocityCounts, u64) {
        let corrections: FxHashMap<_, _> = corrections.into_iter().collect();
        let mut lists = Lists {
            bytes: &self.lists,
            at: 0,
        };
        let mut records: Vec<(u32, u32, usize)> = self
            .records
            .iter()
            .enumerate()
            .filter_map(|(i, &(cell, class))| {
                let start = lists.at;
                lists.skip();
                let reads = (class, self.genes.get(i).copied().flatten());
                let class = corrections.get(&reads).copied().unwrap_or(Some(class))?;
                Some((cell, class, start))
            })
            .collect();
        records.sort_unstable();

        let mut umis: Vec<(u32, u32, usize, bool)> = Vec::new();
        let (mut shared, mut next) = (Transcripts::new(), Transcripts::new());
        for umi in records.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)) {
            lists.at = umi[0].2;
            let mut complete = lists.read(&mut shared);
            for record in &umi[1..] {
                lists.at = record.2;
                complete &= lists.read(&mut next);
                intersect(&mut shared, &next);
            }
            if let Some((gene, kind)) = classify(&shared, anno) {
                umis.push((umi[0].0, gene, kind, complete));
            }
        }
        umis.sort_unstable();
        let counts = umis
            .chunk_by(|a, b| (a.0, a.1) == (b.0, b.1))
            .map(|umis| {
                let mut kinds = [0; 3];
                umis.iter().for_each(|umi| kinds[umi.2] += 1);
                (
                    (umis[0].0, umis[0].1),
                    (kinds, umis.iter().all(|umi| umi.3)),
                )
            })
            .collect();
        (counts, umis.len() as u64)
    }
}

/// Reads what [`Evidence::push`] wrote.
struct Lists<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl Lists<'_> {
    fn varint(&mut self) -> u64 {
        let (mut value, mut shift) = (0, 0);
        loop {
            let byte = self.bytes[self.at];
            self.at += 1;
            value |= u64::from(byte & 0x7f) << shift;
            if byte < 0x80 {
                return value;
            }
            shift += 7;
        }
    }

    fn skip(&mut self) {
        for _ in 0..self.varint() >> 1 {
            self.varint();
        }
    }

    /// Returns whether the record is complete.
    fn read(&mut self, out: &mut Transcripts) -> bool {
        out.clear();
        let header = self.varint();
        let mut transcript = 0;
        for _ in 0..header >> 1 {
            let step = self.varint();
            transcript += (step >> 4) as u32;
            out.push((transcript, step as u8 & 15));
        }
        header & 1 == 1
    }
}

/// Keep the transcripts that are also in `other`, and add up the ways they are compatible.
fn intersect(shared: &mut Transcripts, other: &[(u32, u8)]) {
    let mut other = other.iter().peekable();
    shared.retain_mut(|(transcript, bits)| {
        while other.next_if(|(t, _)| t < transcript).is_some() {}
        match other.peek() {
            Some((t, more)) if t == transcript => {
                *bits |= more;
                true
            }
            _ => false,
        }
    });
}

/// The gene of a UMI and which of the three counts it belongs to. `None` if it is compatible with
/// no gene or with several.
fn classify(transcripts: &[(u32, u8)], anno: &anno::Annotation) -> Option<(u32, usize)> {
    let gene_of = |transcript: u32| anno.transcripts[transcript as usize].gene;
    let gene = gene_of(transcripts.first()?.0);
    if transcripts.iter().any(|(t, _)| gene_of(*t) != gene) {
        return None;
    }
    let (mut exon, mut intron, mut mixed, mut span) = (false, false, false, true);
    for (_, bits) in transcripts {
        let has = |bit: u8| bits & bit != 0;
        let (i, e, both, s) = (
            has(VB_INTRON),
            has(VB_CONCORDANT),
            has(VB_EXONINTRON),
            has(VB_SPAN),
        );
        mixed |= ((i && e) || both) && !s;
        span &= s;
        exon |= e && !i && !both;
        intron |= i && !both && !e;
    }
    let kind = if exon && !intron && !mixed {
        0
    } else if span || ((intron || mixed) && !exon) {
        1
    } else {
        2
    };
    Some((gene, kind))
}

struct Scratch {
    place: Placement,
    overlapping: Vec<u32>,
    /// Of the read looked at last, which the next record often repeats.
    read: Transcripts,
    last: Option<(u32, u32, u32, bool)>,
    record: Transcripts,
    /// The gene of every read of a record.
    genes: Vec<Option<u32>>,
    rows: RowScratch,
}

impl Default for Scratch {
    fn default() -> Self {
        let place = Placement {
            chrom: 0,
            strand: Strand::Forward,
            blocks: Vec::new(),
            junctions: Vec::new(),
            nm: 0,
            score: 0,
            nh: 1,
            clip: (0, 0),
        };
        let (overlapping, read, record) = (Vec::new(), Vec::new(), Vec::new());
        Self {
            place,
            overlapping,
            read,
            last: None,
            record,
            genes: Vec::new(),
            rows: RowScratch::default(),
        }
    }
}

/// The genes of the reads of some records, and their transcripts by shard.
pub(crate) type Part = (Assigned, Vec<Evidence>);

/// Takes records in parts and keeps only their compatible transcripts.
pub(crate) struct VelocityAccumulator<'a> {
    /// The Gene feature, whose UMI corrections STAR reuses for Velocyto.
    genes: ReplayRowsAccumulator<'a>,
    anno: &'a anno::Annotation,
    /// Annotation chromosome of every archive chromosome.
    chroms: Vec<Option<u32>>,
    solo_strand: anno::assign::SoloStrand,
    umi_filter: UmiFilter,
    /// Cells are spread over the shards by their number. Every part of the records adds a piece.
    shards: Vec<Vec<Evidence>>,
}

impl<'a> VelocityAccumulator<'a> {
    /// `x` provides chromosome names and UMI links; records are added separately.
    pub(crate) fn new(
        x: &'a Extracted,
        anno: &'a anno::Annotation,
        solo_strand: anno::assign::SoloStrand,
        umi_filter: UmiFilter,
    ) -> Self {
        Self {
            genes: ReplayRowsAccumulator::with_model(x, anno, solo_strand, false)
                .with_umi_filter(umi_filter),
            anno,
            chroms: x
                .chrom_names
                .iter()
                .map(|n| anno.chrom_ids.get(n).copied())
                .collect(),
            solo_strand,
            umi_filter,
            shards: (0..REPLAY_SHARDS).map(|_| Vec::new()).collect(),
        }
    }

    /// Find the genes and transcripts of the reads of some records.
    pub(crate) fn assign(&self, mols: &[MolRec], x: Dictionary<'_>) -> Vec<Part> {
        mols.par_chunks(TASK_RECORDS)
            .map_init(Scratch::default, |scratch, part| {
                let genes = self.genes.classify(part, x, &mut scratch.rows);
                (genes, self.collect(part, x, scratch))
            })
            .collect()
    }

    /// Take in what [`Self::assign`] returned.
    pub(crate) fn append(&mut self, (genes, pieces): Part) {
        self.genes.append(genes);
        for (shard, piece) in self.shards.iter_mut().zip(pieces) {
            shard.push(piece);
        }
    }

    pub(crate) fn add(&mut self, mols: &[MolRec], x: Dictionary<'_>) {
        let parts = self.assign(mols, x);
        parts.into_iter().for_each(|part| self.append(part));
    }

    fn collect(&self, mols: &[MolRec], x: Dictionary<'_>, scratch: &mut Scratch) -> Vec<Evidence> {
        let mut shards: Vec<Evidence> = (0..REPLAY_SHARDS).map(|_| Evidence::default()).collect();
        // Ids of another chunk mean something else.
        scratch.last = None;
        scratch.rows = RowScratch::default();
        for m in mols {
            // A chain keeps its two outermost reads, so it lacks any read between them.
            let complete = m.chains.iter().all(|c| c.reps.len() < 2 || c.weight <= 2);
            let shard = &mut shards[m.cell as usize % REPLAY_SHARDS];
            if self.umi_filter == UmiFilter::BestGene {
                if self.record(m, x, scratch, None) {
                    shard.push(m.cell, m.umi_class, complete, &scratch.record);
                }
                continue;
            }
            if self.genes.ignores(m.umi_class) {
                continue;
            }
            self.genes_of_reads(m, x, scratch);
            for i in 0..scratch.genes.len() {
                let gene = scratch.genes[i];
                let first = !scratch.genes[..i].contains(&gene);
                if first && self.record(m, x, scratch, Some(gene)) {
                    shard.push(m.cell, m.umi_class, complete, &scratch.record);
                    shard.genes.push(gene);
                }
            }
        }
        for shard in &mut shards {
            shard.records.shrink_to_fit();
            shard.genes.shrink_to_fit();
            shard.lists.shrink_to_fit();
        }
        shards
    }

    /// Set `scratch.genes` to the genes that the unique reads of a record count for.
    fn genes_of_reads(&self, m: &MolRec, x: Dictionary<'_>, scratch: &mut Scratch) {
        let Scratch { genes, rows, .. } = scratch;
        genes.clear();
        genes.extend(m.chains.iter().flat_map(|c| &c.reps).map(|&(pos, shape)| {
            let row = Row {
                cell: m.cell,
                umi_class: m.umi_class,
                chrom: m.chrom,
                pos,
                strand_rev: m.strand_rev,
                shape,
                weight: 1,
                pattern: u32::MAX,
            };
            self.genes.gene(&row, x, rows)
        }));
    }

    /// Find the transcripts that the unique reads of a record share, or only those reads that
    /// count for `gene`. Returns false if no read is compatible with any transcript; such a record
    /// does not count against its UMI.
    fn record(
        &self,
        m: &MolRec,
        x: Dictionary<'_>,
        scratch: &mut Scratch,
        gene: Option<Option<u32>>,
    ) -> bool {
        let Some(&Some(chrom)) = self.chroms.get(m.chrom as usize) else {
            return false;
        };
        let mut found = false;
        for (i, &(pos, shape)) in m.chains.iter().flat_map(|c| &c.reps).enumerate() {
            if gene.is_some_and(|gene| scratch.genes[i] != gene) {
                continue;
            }
            self.read((m.chrom, pos, shape, m.strand_rev), chrom, x, scratch);
            if scratch.read.is_empty() {
                // STAR passes no such read on to its Velocyto stage.
                continue;
            }
            if found {
                intersect(&mut scratch.record, &scratch.read);
            } else {
                scratch.record.clone_from(&scratch.read);
                found = true;
            }
            if scratch.record.is_empty() {
                break;
            }
        }
        found
    }

    /// Set `scratch.read` to the transcripts compatible with one read.
    fn read(
        &self,
        read: (u32, u32, u32, bool),
        anno_chrom: u32,
        x: Dictionary<'_>,
        scratch: &mut Scratch,
    ) {
        if scratch.last.replace(read) == Some(read) {
            return;
        }
        let (chrom, pos, shape, strand_rev) = read;
        let Scratch {
            place,
            overlapping,
            read: out,
            ..
        } = scratch;
        placement_from_parts_into(place, chrom, pos, strand_rev, &x.shapes[shape as usize], 1);
        self.anno
            .overlapping_into(anno_chrom, place.start(), place.end(), overlapping);
        out.clear();
        for &t in overlapping.iter() {
            let transcript = &self.anno.transcripts[t as usize];
            if self.solo_strand.accepts(strand_rev, transcript.strand_rev) {
                let overlap = anno::assign::align_vs_transcript_min_overlap(place, transcript);
                out.extend(overlap.map(|kind| (t, anno::assign::velocyto_bits(kind))));
            }
        }
        out.sort_unstable();
    }

    /// The counts, and the number of UMIs in them.
    pub(crate) fn finish(self) -> Result<(VelocityCounts, u64)> {
        let Self {
            genes,
            anno,
            shards,
            ..
        } = self;
        // STAR corrects UMIs once, for the Gene feature. UMIs with intronic reads only take no
        // part in that and stay as they are.
        let corrections = genes.finish_corrections()?;
        let parts: Vec<_> = shards
            .into_par_iter()
            .zip(corrections)
            .map(|(pieces, corrections)| Evidence::concat(pieces).count(corrections, anno))
            .collect();
        let umis = parts.iter().map(|(_, n)| n).sum();
        let counts = parts.into_iter().flat_map(|(counts, _)| counts).collect();
        Ok((counts, umis))
    }
}

/// [`VelocityAccumulator`] for records that are all in memory.
pub(crate) fn velocity_rows(
    x: &Extracted,
    anno: &anno::Annotation,
    solo_strand: anno::assign::SoloStrand,
    umi_filter: UmiFilter,
) -> Result<(VelocityCounts, u64)> {
    let mut velocity = VelocityAccumulator::new(x, anno, solo_strand, umi_filter);
    velocity.add(&x.mols, x.dictionary());
    velocity.finish()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::rows::MolChain;
    use crate::umicodec::{
        is_homopolymer, CellBlocks, HybridEncoder, HybridUmiStore, UmiEdgeScope,
    };
    use evidence_io::archive::Shape;
    use smallvec::smallvec;

    /// Counts per gene for UMIs of one cell, given as sequence, start and reads.
    fn count(
        umis: &[&str],
        reads: &[(u32, u32, u32)],
        umi_filter: UmiFilter,
    ) -> Vec<(String, [u32; 3])> {
        static CALLS: std::sync::atomic::AtomicU32 = std::sync::atomic::AtomicU32::new(0);
        let call = CALLS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let path = std::env::temp_dir().join(format!(
            "gravlax-velocity-{}-{call}.gtf",
            std::process::id()
        ));
        let exon = |gene: &str, start, end| {
            format!("chr1\tX\texon\t{start}\t{end}\t.\t+\t.\tgene_id \"{gene}\"; transcript_id \"{gene}\";\n")
        };
        let gtf = [exon("A", 1001, 1200), exon("A", 2001, 2200), exon("B", 5001, 5200)].concat();
        std::fs::write(&path, gtf).unwrap();
        let anno = anno::Annotation::from_gtf(&path).unwrap();
        std::fs::remove_file(path).unwrap();

        let packed: Vec<u32> =
            umis.iter().map(|umi| evidence_io::umi::pack(umi.as_bytes()).unwrap()).collect();
        let length = umis[0].len() as u8;
        let encoder = HybridEncoder::new(length, 1, UmiEdgeScope::All).unwrap();
        let mut blocks = CellBlocks::default();
        encoder.cell(&packed, |_, _| true, &mut blocks);
        let homopolymers = (0..umis.len() as u32)
            .filter(|&class| is_homopolymer(packed[class as usize], length))
            .collect();
        let section = encoder.assemble(blocks.iter(), homopolymers);
        let x = Extracted {
            mols: reads
                .iter()
                .map(|&(umi_class, pos, weight)| MolRec {
                    cell: 0,
                    umi_class,
                    chrom: 0,
                    strand_rev: false,
                    chains: smallvec![MolChain { weight, reps: smallvec![(pos, 0)] }],
                    mms: smallvec![],
                })
                .collect(),
            edges: vec![],
            umi_hybrid: Some(
                HybridUmiStore::decode(&section.bytes, 1, &vec![0; umis.len()]).unwrap(),
            ),
            cells: vec![0],
            cell_names: None,
            shapes: vec![Shape { blocks: vec![(0, 50)] }],
            patterns: vec![],
            n_classes: umis.len() as u32,
            chrom_names: vec!["chr1".into()],
        };
        let forward = anno::assign::SoloStrand::Forward;
        let (counts, total) = velocity_rows(&x, &anno, forward, umi_filter).unwrap();
        let mut out: Vec<(String, [u32; 3])> = counts
            .into_iter()
            .map(|((_, gene), (kinds, _))| (anno.gene_ids[gene as usize].clone(), kinds))
            .collect();
        out.sort();
        let sum: u32 = out.iter().flat_map(|(_, kinds)| kinds).sum();
        assert_eq!(total, u64::from(sum));
        out
    }

    /// Positions of a read in an exon of A, in its intron, and in B.
    const EXON: u32 = 1_050;
    const INTRON: u32 = 1_500;
    const OTHER: u32 = 5_050;

    #[test]
    fn umis_of_two_genes_count_for_the_winner_only_with_starsolo() {
        let a = |kinds| vec![("A".to_string(), kinds)];
        // Two reads in A outvote one in B. STAR then ignores the read in B. Otherwise it leaves
        // no transcript that all reads share.
        let reads = [(0, EXON, 2), (0, OTHER, 1)];
        assert_eq!(count(&["ACGTAC"], &reads, UmiFilter::Starsolo), a([1, 0, 0]));
        assert_eq!(count(&["ACGTAC"], &reads, UmiFilter::BestGene), []);
        // As many reads in both genes: STAR ignores all of them.
        let reads = [(0, EXON, 1), (0, OTHER, 1)];
        assert_eq!(count(&["ACGTAC"], &reads, UmiFilter::Starsolo), []);
        // Reads in the intron have no gene, so they stay even then.
        let reads = [(0, EXON, 1), (0, OTHER, 1), (0, INTRON, 1)];
        assert_eq!(count(&["ACGTAC"], &reads, UmiFilter::Starsolo), a([0, 1, 0]));
    }

    #[test]
    fn reads_without_a_gene_keep_their_umi() {
        // The second UMI is an error of the first. Its read in the intron joins the first UMI only
        // if whole classes are corrected.
        let umis = ["ACGTAC", "ACGTAA"];
        let reads = [(0, EXON, 3), (1, EXON, 1), (1, INTRON, 1)];
        let a = |kinds| vec![("A".to_string(), kinds)];
        assert_eq!(count(&umis, &reads, UmiFilter::Starsolo), a([1, 1, 0]));
        assert_eq!(count(&umis, &reads, UmiFilter::BestGene), a([0, 1, 0]));
    }

    #[test]
    fn umis_of_a_single_base_are_ignored_by_starsolo() {
        let (umis, reads) = (["AAAAAA", "ACGTAC"], [(0, EXON, 3), (1, INTRON, 1)]);
        let a = |kinds| vec![("A".to_string(), kinds)];
        assert_eq!(count(&umis, &reads, UmiFilter::BestGene), a([1, 1, 0]));
        assert_eq!(count(&umis, &reads, UmiFilter::Starsolo), a([0, 1, 0]));
    }
}
