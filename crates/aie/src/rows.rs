//! The shared row abstraction both replay paths run on.
//!
//! [`crate::extract`] turns the ingest BAM into the evidence stored by the archive: each junction
//! chain has two span-extreme representatives and a read count; each multimapper signature has an
//! anchor and a paralog pattern; UMIs are represented as **classes and 1MM edges**, never values.
//! `replay_rows` quantifies any annotation from those rows alone.
//!
//! Both the BAM-backed and archive-backed replay commands call these same functions, so the
//! archive regression reduces to: serialize → deserialize → identical rows → identical matrix.
//!
//! Value-free collapse: 1MM collapse needs an ordering among equal-count neighbours. The
//! value-based reference broke ties lexicographically on the UMI string; rows carry no values, so
//! ties break on **class id** (global first-occurrence order in the ingest scan), which both paths
//! share by construction. The substitution has been benchmarked against value-based collapse.

use crate::barcodes::Barcodes;
use crate::lookup::{GeneLookup, GeneScratch, Genes, Read as LookupRead};
use crate::shapes::ChunkRecords;
use crate::umicodec::SequenceOrder;
use anyhow::{bail, Context, Result};
use evidence_io::alignment_provenance::{BamProgram, ProvenanceStatus};
use evidence_io::archive::Shape;
use evidence_io::terminal_tail::TerminalTailSignal;
use evidence_io::{umi, Block, Junction, Placement, Strand};
use rayon::prelude::*;
// Hash-map policy: the hot replay pipeline is hash-free (sorted runs + CSR adjacency); the maps
// that remain here are rustc-hash FxHashMap — whose iteration order is deterministic run-to-run —
// because their iteration order leaks into observables: EM float accumulation order (targets are
// built by map iteration and f64 addition is not associative) and the ingest-side interning that
// fixes archive bytes. hashbrown's default foldhash seeds per-process, so putting it on these
// paths would make outputs nondeterministic, not just different.
use rustc_hash::{FxHashMap, FxHashSet};
use smallvec::SmallVec;
use std::borrow::Cow;
use std::cmp::{Ordering, Reverse};
use std::fs::File;
use std::io::{BufWriter, Read, Seek, Write};
use std::path::{Path, PathBuf};
use std::time::{SystemTime, UNIX_EPOCH};

/// Full-file identity captured from the same held file that supplied a raw replay/ingest parse.
/// Keeping this dependency-neutral lets the archive command wrap it in its report schema without
/// making the hot row representation depend on the output crate.
#[derive(Debug)]
pub(crate) struct ConsumedFileIdentity {
    pub(crate) blake3: String,
    pub(crate) bytes: u64,
}

pub(crate) fn stable_file_metadata(before: &std::fs::Metadata, after: &std::fs::Metadata) -> Result<bool> {
    if !before.is_file()
        || !after.is_file()
        || before.len() != after.len()
        || before.modified()? != after.modified()?
    {
        return Ok(false);
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        Ok(before.dev() == after.dev()
            && before.ino() == after.ino()
            && before.mtime() == after.mtime()
            && before.mtime_nsec() == after.mtime_nsec()
            && before.ctime() == after.ctime()
            && before.ctime_nsec() == after.ctime_nsec())
    }
    #[cfg(not(unix))]
    Ok(true)
}

/// Hash a held input from byte zero and reject mutation or pathname replacement across the
/// computation that consumed it. The caller captures `before` before parsing the same `File`.
pub(crate) fn identity_of_consumed_file(
    mut file: File,
    before: std::fs::Metadata,
    path: &Path,
) -> Result<ConsumedFileIdentity> {
    file.rewind()
        .with_context(|| format!("rewinding {} for content identity", path.display()))?;
    let mut hasher = blake3::Hasher::new();
    let mut buffer = vec![0u8; 1 << 20];
    let mut bytes = 0u64;
    loop {
        let read = file.read(&mut buffer)?;
        if read == 0 {
            break;
        }
        hasher.update(&buffer[..read]);
        bytes = bytes
            .checked_add(read as u64)
            .context("content identity byte count overflow")?;
    }
    let after = file.metadata()?;
    if !stable_file_metadata(&before, &after)? || bytes != after.len() {
        bail!(
            "{} changed while it was consumed and identified",
            path.display()
        );
    }
    let path_after = std::fs::metadata(path)
        .with_context(|| format!("rechecking consumed input {}", path.display()))?;
    if !stable_file_metadata(&after, &path_after)? {
        bail!("{} was replaced while it was consumed", path.display());
    }
    Ok(ConsumedFileIdentity {
        blake3: hasher.finalize().to_hex().to_string(),
        bytes,
    })
}

#[cfg(all(test, unix))]
mod consumed_file_identity_tests {
    use super::identity_of_consumed_file;
    use std::io::Read;

    fn scratch_file(name: &str) -> std::path::PathBuf {
        let nonce = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        std::env::temp_dir().join(format!(
            "gravlax-consumed-identity-{}-{nonce}-{name}",
            std::process::id()
        ))
    }

    #[test]
    fn identity_uses_consumed_inode_and_rejects_path_replacement() {
        let path = scratch_file("input");
        let held_path = scratch_file("held");
        std::fs::write(&path, b"consumed bytes").unwrap();
        let mut file = std::fs::File::open(&path).unwrap();
        let before = file.metadata().unwrap();
        let mut consumed = Vec::new();
        file.read_to_end(&mut consumed).unwrap();
        assert_eq!(consumed, b"consumed bytes");

        std::fs::rename(&path, &held_path).unwrap();
        std::fs::write(&path, b"replacement!!").unwrap();
        let error = identity_of_consumed_file(file, before, &path).unwrap_err();
        assert!(
            error.to_string().contains("replaced") || error.to_string().contains("changed"),
            "unexpected stability error: {error:#}"
        );

        std::fs::remove_file(path).ok();
        std::fs::remove_file(held_path).ok();
    }
}

/// One archive row. `pattern == u32::MAX` marks a unique-read chain representative (weight = the
/// chain's read count, carried by both span extremes); otherwise the row is an aggregated
/// multimapper signature whose alternatives are `patterns[pattern]` applied to the anchor.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Row {
    pub cell: u32,
    pub umi_class: u32,
    pub chrom: u32,
    pub pos: u32,
    pub strand_rev: bool,
    pub shape: u32,
    pub weight: u32,
    pub pattern: u32,
}

/// One alternative placement of a paralog pattern, relative to the anchor.
/// `shape == u32::MAX` means "same shape as the applying row's anchor" — measured at 78.7% of
/// alternatives, and making it relative also merges patterns that differ only in absolute shape,
/// increasing dictionary sharing.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct PatAlt {
    pub chrom: u32,
    pub offset: i64,
    pub strand_flip: bool,
    pub shape: u32,
}

pub const SAME_SHAPE: u32 = u32::MAX;

type CellClass = (u32, u32);
type MultigeneClassEvidence = (bool, Option<Vec<u32>>);
type EmRowEvidence = (u32, u32, SmallVec<[u32; 4]>, u32);

pub type EmCalibrationRow = (String, [[u64; 2]; 10], f64, u64);

/// One junction chain of a molecule: its read count and one or two span-extreme representatives.
/// `reps` is inline (never more than 2 entries by construction), so a chain costs no heap.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct MolChain {
    pub weight: u32,
    pub reps: SmallVec<[(u32, u32); 2]>, // (pos, shape), 1 or 2 entries
}

/// A molecule-major record: cell and UMI class paid once; children carry only local geometry.
/// The child vectors are SmallVecs sized for the dominant case (one chain, zero-or-one mm
/// signature). On an approximately 100-million-molecule benchmark archive, the previous
/// per-molecule `Vec` pair created about 200 million small heap allocations, dominating archive
/// load time and teardown.
#[derive(Debug, Clone, PartialEq, Eq, Hash)]
pub struct MolRec {
    pub cell: u32,
    pub umi_class: u32,
    pub chrom: u32,
    pub strand_rev: bool,
    pub chains: SmallVec<[MolChain; 1]>,
    /// Aggregated multimapper signatures: (anchor pos, anchor shape, pattern id, weight).
    pub mms: SmallVec<[(u32, u32, u32, u32); 1]>,
}

impl MolRec {
    pub fn anchor(&self) -> u32 {
        let c = self.chains.iter().flat_map(|c| c.reps.iter().map(|r| r.0)).min();
        let m = self.mms.iter().map(|m| m.0).min();
        match (c, m) {
            (Some(a), Some(b)) => a.min(b),
            (Some(a), None) => a,
            (None, Some(b)) => b,
            (None, None) => 0,
        }
    }
}

pub struct Extracted {
    pub mols: Vec<MolRec>,
    /// Undirected 1MM edges between UMI classes (`a < b`), scoped to one cell (`global-edges`).
    pub edges: Vec<(u32, u32)>,
    /// Optional density-adaptive per-cell UMI adjacency / concrete-UMI store (`cell-hybrid-v1`).
    /// `None` preserves the legacy global-edges representation byte-for-byte.
    pub umi_hybrid: Option<crate::umicodec::HybridUmiStore>,
    /// Dense cell id → packed 16 bp barcode (or sequential index when `cell_names` is `Some`).
    pub cells: Vec<u32>,
    /// Optional explicit UTF-8 cell barcodes for non-16-bp / combinatorial / BAM-tag chemistries.
    /// `None` preserves the legacy 16-bp 2-bit packed `cells` encoding byte-for-byte.
    pub cell_names: Option<Vec<String>>,
    pub shapes: Vec<Shape>,
    pub patterns: Vec<Vec<PatAlt>>,
    pub n_classes: u32,
    pub chrom_names: Vec<String>,
}

impl Extracted {
    pub(crate) fn barcodes(&self) -> Barcodes {
        Barcodes::new(self.cells.clone(), self.cell_names.clone())
    }

    /// Pairs of UMI classes that are a sequencing error apart, whichever way the archive keeps
    /// them. `edges` alone is empty for archives with per-cell UMI evidence.
    pub(crate) fn umi_links(&self, cell_of_class: &[u32]) -> Cow<'_, [(u32, u32)]> {
        match &self.umi_hybrid {
            Some(hybrid) => Cow::Owned(hybrid.edges(cell_of_class)),
            None => Cow::Borrowed(&self.edges),
        }
    }
}

/// What the shape and pattern ids of records refer to.
#[derive(Clone, Copy)]
pub struct Dictionary<'a> {
    pub shapes: &'a [Shape],
    pub patterns: &'a [Vec<PatAlt>],
}

impl Extracted {
    pub fn dictionary(&self) -> Dictionary<'_> {
        Dictionary { shapes: &self.shapes, patterns: &self.patterns }
    }
}

impl ChunkRecords {
    pub fn dictionary(&self) -> Dictionary<'_> {
        Dictionary { shapes: &self.shapes, patterns: &self.patterns }
    }
}

/// How UMI adjacency / deduplication evidence is built during extraction.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum UmiExtractConfig {
    /// Global-class-ID 1MM edge list (exact historical `.aie` encoding).
    GlobalEdges,
    /// Per-cell density-adaptive hybrid encoding (`cell-hybrid-v1`).
    CellHybrid {
        hamming_d: u8,
        edge_scope: crate::umicodec::UmiEdgeScope,
    },
}

impl UmiExtractConfig {
    /// Whether building this representation needs the chromosomes each UMI class touches.
    pub(crate) fn needs_class_chroms(self) -> bool {
        matches!(
            self,
            Self::CellHybrid { edge_scope: crate::umicodec::UmiEdgeScope::SameChrom, .. }
        )
    }
}

/// Source of cell barcodes and UMIs during BAM row extraction.
#[derive(Clone, Debug)]
pub enum BarcodeMode {
    /// 10x-style annotation-free 1MM pseudocount whitelist correction on raw `CR`/`CY`/`UR` tags.
    Whitelist(FxHashSet<u32>),
    /// Upstream-assigned cell barcode and UMI BAM tags (for any UMI chemistry: Drop-seq, Parse
    /// Evercode / SPLiT-seq, BD Rhapsody, PIP-seq, Slide-seq, etc.).
    BamTags {
        cb_tag: [u8; 2],
        ub_tag: [u8; 2],
        reject_n_cb: bool,
    },
}

/// All selected terminal-tail events attached to one stable serialized molecule ordinal.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct MoleculeTerminalTailEvents {
    pub molecule_ordinal: u64,
    pub events: Vec<(u32, TerminalTailSignal)>,
}

/// Optional archive evidence produced by the frozen qualifying-read and global-dedup rule.
/// `Some(empty)` means the capability was evaluated and no reads qualified; `None` means it was
/// not evaluated and must never be interpreted as biological zero.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct ExtractedTerminalTails {
    pub molecules: Vec<MoleculeTerminalTailEvents>,
}

/// Canonical flat rows from molecule records. Both replay paths call this, so any serialization
/// that reproduces the molecule records byte-for-byte reproduces the matrices byte-for-byte.
pub fn flatten(mols: &[MolRec]) -> Vec<Row> {
    let mut rows = flatten_unsorted(mols);
    rows.par_sort_unstable_by_key(|r| {
        (
            r.chrom,
            r.pos,
            r.cell,
            r.umi_class,
            r.pattern,
            r.shape,
            r.weight,
        )
    });
    rows
}

/// Rows in molecule order, without the canonical sort. `replay_rows` uses this directly: its
/// per-row classification is independent and its aggregation sorts full tuples itself, so row
/// order cannot reach the matrix and the big sort is pure cost there. The EM paths keep the
/// sorted [`flatten`]: their candidate-list construction order feeds f64 accumulation, where
/// order is part of the stable, byte-checked output.
pub fn flatten_unsorted(mols: &[MolRec]) -> Vec<Row> {
    mols.par_iter()
        .flat_map_iter(|m| {
            let chains = m.chains.iter().flat_map(move |ch| {
                ch.reps.iter().map(move |(pos, shape)| Row {
                    cell: m.cell, umi_class: m.umi_class, chrom: m.chrom, pos: *pos,
                    strand_rev: m.strand_rev, shape: *shape, weight: ch.weight, pattern: u32::MAX,
                })
            });
            let mms = m.mms.iter().map(move |(pos, shape, pattern, weight)| Row {
                cell: m.cell, umi_class: m.umi_class, chrom: m.chrom, pos: *pos,
                strand_rev: m.strand_rev, shape: *shape, weight: *weight, pattern: *pattern,
            });
            chains.chain(mms)
        })
        .collect()
}

/// EM-0: STARsolo `--soloMultiMappers EM` semantics, ported from `SoloFeature_collapseUMIall.cpp`
/// (lines 270–500, read on this host). Per cell: multi-gene UMIs are classes whose every row is
/// multi-gene (a UMI seen among unique-mapped reads is skipped — our mixed classes — and UMIs are
/// raw values, uncorrected — our classes); a UMI's candidate genes are the INTERSECTION of its
/// reads' gene sets; EM initializes at unique+uniform, zeroes counts < 0.01 each iteration, and
/// stops at max-abs-change < 0.01 or 100 iterations. Unique counts follow [`UmiFilter::Starsolo`],
/// and UMIs that repeat a single base are ignored here as well. Returns unique + EM-multimapper
/// totals per (cell, gene) — the UniqueAndMult-EM matrix.
pub fn em_star_matrix(
    x: &Extracted,
    anno: &anno::Annotation,
    gene_full: bool,
    solo_strand: anno::assign::SoloStrand,
) -> Result<FxHashMap<(u32, u32), f64>> {
    // Unique counts and ambiguous candidates must use the same counting model and strand.
    let (unique_counts, _, _) =
        replay_rows_model(x, anno, solo_strand, gene_full, UmiFilter::Starsolo)?;
    let unique_counts: FxHashMap<_, _> = unique_counts.into_iter().collect();
    let gene_full = gene_full.then(|| anno::assign::GeneFullIndex::new(anno));

    let bam2anno: Vec<Option<u32>> =
        x.chrom_names.iter().map(|n| anno.chrom_ids.get(n).copied()).collect();
    let (rows, dictionary) = (flatten(&x.mols), x.dictionary());
    let per_row: Vec<Option<(u32, u32, Vec<u32>)>> = rows
        .par_iter()
        .map_init(RowScratch::default, |s, r| {
            if x.umi_hybrid.as_ref().is_some_and(|umis| umis.is_homopolymer(r.umi_class)) {
                return None;
            }
            row_genes_model(
                r,
                dictionary,
                anno,
                &bam2anno,
                MmMissing::SkipAlt,
                solo_strand,
                gene_full.as_ref(),
                s,
            )?;
            if s.genes.is_empty() {
                None
            } else {
                Some((r.cell, r.umi_class, s.genes.clone()))
            }
        })
        .collect();

    // Per (cell, class): has_single kills the UMI for the mult side; else intersect gene sets.
    let mut per_class: FxHashMap<CellClass, MultigeneClassEvidence> = FxHashMap::default();
    for e in per_row.into_iter().flatten() {
        let (cell, cls, mut genes) = e;
        genes.sort_unstable();
        let ent = per_class.entry((cell, cls)).or_insert((false, None));
        if genes.len() == 1 {
            ent.0 = true;
        } else {
            ent.1 = Some(match ent.1.take() {
                None => genes,
                Some(old) => old.into_iter().filter(|g| genes.binary_search(g).is_ok()).collect(),
            });
        }
    }
    // Cell -> the multi-gene UMIs' candidate sets.
    let mut cell_umis: FxHashMap<u32, Vec<Vec<u32>>> = FxHashMap::default();
    for ((cell, _), (has_single, inter)) in per_class {
        if has_single {
            continue; // skipped: this UMI was among uniquely-mapped
        }
        if let Some(v) = inter {
            // STAR keeps ANY non-empty intersection: a size-1 set assigns its UMI wholly to that
            // gene inside the EM (SoloFeature_collapseUMIall pushes vg regardless of size).
            if !v.is_empty() {
                cell_umis.entry(cell).or_default().push(v);
            }
        }
    }

    let cells_em: Vec<(u32, Vec<Vec<u32>>)> = cell_umis.into_iter().collect();
    let results: Vec<Vec<((u32, u32), f64)>> = cells_em
        .par_iter()
        .map(|(cell, umis)| {
            // genesM: union of candidates, indexed.
            let mut gidx: FxHashMap<u32, usize> = FxHashMap::default();
            let mut glist: Vec<u32> = Vec::new();
            for ug in umis {
                for g in ug {
                    gidx.entry(*g).or_insert_with(|| {
                        glist.push(*g);
                        glist.len() - 1
                    });
                }
            }
            let n = glist.len();
            let mut g_uniform = vec![0.0f64; n];
            for ug in umis {
                for g in ug {
                    g_uniform[gidx[g]] += 1.0 / ug.len() as f64;
                }
            }
            let mut g_u = vec![0.0f64; n];
            for (i, g) in glist.iter().enumerate() {
                g_u[i] = unique_counts.get(&(*cell, *g)).copied().unwrap_or(0) as f64;
            }
            let mut em_old: Vec<f64> = g_uniform.iter().zip(&g_u).map(|(a, b)| a + b).collect();
            let mut em_new = vec![0.0f64; n];
            let idx_sets: Vec<Vec<usize>> =
                umis.iter().map(|ug| ug.iter().map(|g| gidx[g]).collect()).collect();
            for _iter in 0..100 {
                em_new.copy_from_slice(&g_u);
                for v in em_old.iter_mut() {
                    if *v < 0.01 {
                        *v = 0.0;
                    }
                }
                for ug in &idx_sets {
                    let norm: f64 = ug.iter().map(|&i| em_old[i]).sum();
                    if norm == 0.0 {
                        continue;
                    }
                    for &i in ug {
                        em_new[i] += em_old[i] / norm;
                    }
                }
                let max_change = em_new
                    .iter()
                    .zip(&em_old)
                    .map(|(a, b)| (a - b).abs())
                    .fold(0.0f64, f64::max);
                std::mem::swap(&mut em_old, &mut em_new);
                if max_change < 0.01 {
                    break;
                }
            }
            // em_old now holds the final state: unique + mult. Emit the mult part per gene.
            glist
                .iter()
                .enumerate()
                .map(|(i, g)| ((*cell, *g), (em_old[i] - g_u[i]).max(0.0)))
                .filter(|(_, v)| *v > 1e-9)
                .collect()
        })
        .collect();

    // UniqueAndMult = unique + mult.
    let mut out: FxHashMap<(u32, u32), f64> = FxHashMap::default();
    for ((cell, gene), c) in unique_counts {
        out.insert((cell, gene), c as f64);
    }
    for chunk in results {
        for (k, v) in chunk {
            *out.entry(k).or_insert(0.0) += v;
        }
    }
    Ok(out)
}

/// Measure how much evidence never reaches the Gene matrix because of multi-gene ambiguity.
/// Buckets every row by its concordant-gene count and every `(cell, class)` by its fate; the
/// "recoverable pool" is what an equivalence-class EM could fractionally assign.
#[derive(Clone, Debug, PartialEq, Eq, serde::Serialize)]
pub struct MultigeneAuditSummary {
    pub no_gene_read_weight: u64,
    pub single_gene_read_weight: u64,
    pub multi_gene_read_weight: u64,
    pub no_gene_rows: u64,
    pub single_gene_rows: u64,
    pub multi_gene_rows: u64,
    pub gene_evidence_classes: u64,
    pub single_gene_counted_classes: u64,
    pub multi_only_classes: u64,
    pub mixed_classes: u64,
    pub no_gene_classes: u64,
}

impl MultigeneAuditSummary {
    pub fn total_read_weight(&self) -> u64 {
        self.no_gene_read_weight + self.single_gene_read_weight + self.multi_gene_read_weight
    }
}

pub fn multigene_audit_summary_stranded(
    x: &Extracted,
    anno: &anno::Annotation,
    solo_strand: anno::assign::SoloStrand,
) -> MultigeneAuditSummary {
    let bam2anno: Vec<Option<u32>> = x
        .chrom_names
        .iter()
        .map(|n| anno.chrom_ids.get(n).copied())
        .collect();
    let (rows, dictionary) = (flatten(&x.mols), x.dictionary());
    // Per row: number of concordant genes (unique rows) or union genes (mm rows), plus weight.
    let per_row: Vec<(u32, u32, usize, u32)> = rows
        .par_iter()
        .map_init(RowScratch::default, |s, r| {
            let ngenes = match row_genes_stranded(
                r, dictionary, anno, &bam2anno, MmMissing::SkipAlt, solo_strand, s,
            ) {
                Some(()) => s.genes.len(),
                None => 0, // unique row on an unannotated chromosome counted as 0 genes
            };
            (r.cell, r.umi_class, ngenes, r.weight)
        })
        .collect();

    let (mut w0, mut w1, mut wm) = (0u64, 0u64, 0u64);
    let (mut r0, mut r1, mut rm) = (0u64, 0u64, 0u64);
    // Class fate: has_single (>=1 single-gene row), has_multi (>=1 multi-gene row), has_any.
    let mut class_state: FxHashMap<(u32, u32), (bool, bool)> = FxHashMap::default();
    for (cell, cls, ng, w) in &per_row {
        match ng {
            0 => {
                w0 += *w as u64;
                r0 += 1;
            }
            1 => {
                w1 += *w as u64;
                r1 += 1;
            }
            _ => {
                wm += *w as u64;
                rm += 1;
            }
        }
        let e = class_state.entry((*cell, *cls)).or_insert((false, false));
        e.0 |= *ng == 1;
        e.1 |= *ng >= 2;
    }
    let n_classes = class_state.len() as u64;
    let mut cls_single = 0u64; // counted today
    let mut cls_multi_only = 0u64; // gene-informative, fully discarded — the EM pool
    let mut cls_mixed = 0u64; // counted, but multi-gene evidence ignored
    for (s, m) in class_state.values() {
        match (s, m) {
            (true, false) => cls_single += 1,
            (false, true) => cls_multi_only += 1,
            (true, true) => cls_mixed += 1,
            (false, false) => {}
        }
    }
    MultigeneAuditSummary {
        no_gene_read_weight: w0,
        single_gene_read_weight: w1,
        multi_gene_read_weight: wm,
        no_gene_rows: r0,
        single_gene_rows: r1,
        multi_gene_rows: rm,
        gene_evidence_classes: n_classes,
        single_gene_counted_classes: cls_single,
        multi_only_classes: cls_multi_only,
        mixed_classes: cls_mixed,
        no_gene_classes: n_classes - cls_single - cls_multi_only - cls_mixed,
    }
}

fn write_multigene_audit<W: Write>(
    writer: &mut W,
    summary: &MultigeneAuditSummary,
) -> std::io::Result<()> {
    let weight = summary.total_read_weight();
    writeln!(writer, "== multigene audit (EM upside bound) ==")?;
    writeln!(
        writer,
        "rows by concordant-gene count (read-weighted): 0 genes {:.2}% | 1 gene {:.2}% | >=2 genes {:.2}%  ({} / {} / {} rows)",
        100.0 * summary.no_gene_read_weight as f64 / weight as f64,
        100.0 * summary.single_gene_read_weight as f64 / weight as f64,
        100.0 * summary.multi_gene_read_weight as f64 / weight as f64,
        summary.no_gene_rows,
        summary.single_gene_rows,
        summary.multi_gene_rows,
    )?;
    writeln!(
        writer,
        "classes with gene evidence: single-gene-counted {} | MULTI-ONLY (fully discarded, the EM pool) {} ({:.2}% of counted) | mixed {}; no-gene classes {}",
        summary.single_gene_counted_classes,
        summary.multi_only_classes,
        100.0 * summary.multi_only_classes as f64
            / (summary.single_gene_counted_classes + summary.mixed_classes).max(1) as f64,
        summary.mixed_classes,
        summary.no_gene_classes,
    )
}

pub fn multigene_audit_stranded(
    x: &Extracted,
    anno: &anno::Annotation,
    solo_strand: anno::assign::SoloStrand,
) {
    let summary = multigene_audit_summary_stranded(x, anno, solo_strand);
    let stdout = std::io::stdout();
    write_multigene_audit(&mut stdout.lock(), &summary).expect("writing multigene audit");
}

// The construction layout below follows the same principle as piscem-infer's PackedEqMap and
// Salmon's PackedEqClasses: equivalence-class labels live in one flat u32 array and u64 CSR
// offsets delimit classes.  The archive is decoded in bounded batches and only two u32 words per
// observed (class, gene) support item survive classification.  Cell shards make the sort/reduce
// working set bounded and give the EM a deterministic reduction order.
const EM_SHARDS: usize = 64;
#[cfg(test)]
const EM_IN_MEMORY_SUPPORT_BUDGET: usize = 512 << 20;
const EM_GENE_MASK: u32 = (1 << 30) - 1;
const EM_MULTI_FLAG: u32 = 1 << 30;
const EM_UNIQUE_FLAG: u32 = 1 << 31;
const EM_NO_TRUTH: u32 = u32::MAX;
pub(crate) const EM_NO_GROUP: u32 = u32::MAX;

#[derive(Clone, Copy)]
struct EmSupport {
    class: u32,
    gene_flags: u32,
}

#[derive(Default, Clone, Copy)]
#[cfg_attr(test, derive(Debug, PartialEq))]
struct EmCounters {
    single: u64,
    mixed: u64,
    multi_only: u64,
    masked: u64,
    truth_lost: u64,
}

impl std::ops::AddAssign for EmCounters {
    fn add_assign(&mut self, rhs: Self) {
        self.single += rhs.single;
        self.mixed += rhs.mixed;
        self.multi_only += rhs.multi_only;
        self.masked += rhs.masked;
        self.truth_lost += rhs.truth_lost;
    }
}

#[cfg_attr(test, derive(Debug, PartialEq))]
struct PackedEmShard {
    // Sorted packed (cell,gene) universe needed by either the base counts or a target.
    cell_gene_keys: Vec<u64>,
    unique_base: Vec<f64>,
    // Target i has candidates in target_genes/target_local[starts[i]..starts[i+1]].
    starts: Vec<u64>,
    target_cells: Vec<u32>,
    target_genes: Vec<u32>,
    target_local: Vec<u32>,
    target_truth: Vec<u32>,
    masked_cells: Vec<u32>,
    truth_lost_cells: Vec<u32>,
}

impl PackedEmShard {
    #[inline]
    fn target_range(&self, i: usize) -> std::ops::Range<usize> {
        self.starts[i] as usize..self.starts[i + 1] as usize
    }
}

/// Packed, cell-sharded input to the recovery EM.  It contains no molecule/row table, no hash
/// table, and no per-class or per-target heap allocation.
#[cfg_attr(test, derive(Debug, PartialEq))]
pub(crate) struct PackedEm {
    shards: Vec<PackedEmShard>,
    global_base: Vec<f64>,
    counters: EmCounters,
    mask_frac: f64,
}

/// Optional query-time hierarchy.  `cell_group` covers the archive cell dictionary, while
/// `eval_cell` independently fixes the population on which every mode is scored.  Keeping those
/// roles separate permits an exact all-archive-cells/one-group collapse control without changing
/// the called-cell denominator.
pub(crate) struct EmGroups {
    pub(crate) cell_group: Vec<u32>,
    pub(crate) eval_cell: Vec<bool>,
    pub(crate) names: Vec<String>,
}

/// Candidate-normalized convex partial-pooling parameters. `global_weight` is derived as the
/// simplex remainder so CLI inputs cannot silently be renormalized. `group_prior` is an effective
/// candidate-set pseudo-count mass, unlike the whole-transcriptome alphas retained by the
/// registered additive evaluator.
#[derive(Clone, Copy, Debug)]
pub(crate) struct ConvexEmParams {
    pub(crate) cell_weight: f64,
    pub(crate) group_weight: f64,
    pub(crate) group_prior: f64,
}

impl ConvexEmParams {
    #[inline]
    fn global_weight(self) -> f64 {
        1.0 - self.cell_weight - self.group_weight
    }
}

/// Posterior-mean screening approximation to the reserved hierarchical Dirichlet model. The
/// group posterior borrows `group_prior` candidate-level counts from the sample, and the cell
/// posterior borrows `cell_prior` counts from its leave-one-cell-out group posterior. This makes
/// pooling strength adapt to the evidence depth of each candidate set without fitting latent
/// concentration parameters.
#[derive(Clone, Copy, Debug)]
pub(crate) struct DirichletProxyParams {
    pub(crate) cell_prior: f64,
    pub(crate) group_prior: f64,
}

/// Monotone weight blending the fixed-convex and posterior-mean Dirichlet-proxy probabilities.
/// The weight uses mode-independent fitted unique evidence over the target candidate set. A
/// squared Hill curve keeps shallow targets close to fixed convex while approaching the proxy for
/// deep targets without adding a discontinuous threshold.
#[derive(Clone, Copy, Debug)]
pub(crate) struct DepthHybridParams {
    pub(crate) depth_scale: f64,
    pub(crate) depth_power: f64,
}

#[derive(Clone, Debug)]
pub(crate) struct PackedDepthMetrics {
    pub(crate) name: &'static str,
    pub(crate) top1: u64,
    pub(crate) expected: f64,
    pub(crate) negative_log_loss: f64,
    pub(crate) brier: f64,
    pub(crate) n: u64,
}

#[derive(Clone, Debug)]
pub(crate) struct PackedModeMetrics {
    pub(crate) name: String,
    pub(crate) top1: u64,
    pub(crate) expected: f64,
    pub(crate) negative_log_loss: f64,
    pub(crate) brier: f64,
    pub(crate) n: u64,
    pub(crate) calibration: [[u64; 2]; 10],
    pub(crate) evidence_depth: Vec<PackedDepthMetrics>,
}

#[derive(Clone, Debug)]
struct PackedTargetObservation {
    cell: u32,
    negative_log_loss: f64,
    brier: f64,
    correct: bool,
}

#[derive(Clone, Debug)]
pub(crate) struct PackedPairedMetrics {
    pub(crate) candidate: String,
    pub(crate) reference: String,
    pub(crate) n: u64,
    pub(crate) cells: u64,
    pub(crate) mean_negative_log_loss_difference: f64,
    pub(crate) negative_log_loss_clustered_se: f64,
    pub(crate) negative_log_loss_ci95: [f64; 2],
    pub(crate) negative_log_loss_wins: u64,
    pub(crate) mean_brier_difference: f64,
    pub(crate) brier_clustered_se: f64,
    pub(crate) brier_ci95: [f64; 2],
    pub(crate) brier_wins: u64,
    pub(crate) top1_percentage_point_difference: f64,
}

/// Streaming builder for [`PackedEm`].  Archive batches may be discarded immediately after
/// `add_archive_chunks`; only compact support words remain.
pub(crate) struct PackedEmAccumulator {
    n_classes: u32,
    gene_count: usize,
    gene_full: Option<anno::assign::GeneFullIndex>,
    solo_strand: anno::assign::SoloStrand,
    bam2anno: Vec<Option<u32>>,
    shards: Vec<Vec<EmSupport>>,
    spill: Option<EmSupportSpill>,
    support_memory_budget: usize,
    small_decode_window: bool,
    peak_retained_support_bytes: usize,
}

struct EmSupportSpill {
    dir: PathBuf,
    writers: Vec<Option<BufWriter<File>>>,
    counts: Vec<usize>,
}

impl EmSupportSpill {
    fn new() -> Result<Self> {
        let base = std::env::temp_dir();
        let nonce = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .context("system clock precedes Unix epoch")?
            .as_nanos();
        let mut dir = None;
        for attempt in 0..100u32 {
            let candidate = base.join(format!(
                "gravlax-em-{}-{nonce}-{attempt}",
                std::process::id()
            ));
            match std::fs::create_dir(&candidate) {
                Ok(()) => {
                    dir = Some(candidate);
                    break;
                }
                Err(error) if error.kind() == std::io::ErrorKind::AlreadyExists => {}
                Err(error) => {
                    return Err(error).with_context(|| {
                        format!("create EM spill directory below {}", base.display())
                    });
                }
            }
        }
        let dir = dir.context("could not allocate a unique EM spill directory")?;
        let writers = match (0..EM_SHARDS)
            .map(|shard| {
                File::create(dir.join(format!("shard-{shard:02}.bin")))
                    .map(|file| Some(BufWriter::with_capacity(1 << 20, file)))
            })
            .collect::<std::io::Result<Vec<_>>>()
        {
            Ok(writers) => writers,
            Err(error) => {
                let _ = std::fs::remove_dir_all(&dir);
                return Err(error)
                    .with_context(|| format!("create EM support shards in {}", dir.display()));
            }
        };
        Ok(Self {
            dir,
            writers,
            counts: vec![0; EM_SHARDS],
        })
    }

    fn append(&mut self, shard: usize, support: &[EmSupport]) -> Result<()> {
        let writer = self.writers[shard]
            .as_mut()
            .context("EM support spill writer is already closed")?;
        let mut bytes = Vec::with_capacity(support.len() * 8);
        for row in support {
            bytes.extend_from_slice(&row.class.to_le_bytes());
            bytes.extend_from_slice(&row.gene_flags.to_le_bytes());
        }
        writer
            .write_all(&bytes)
            .with_context(|| format!("write EM support shard {shard}"))?;
        self.counts[shard] += support.len();
        Ok(())
    }

    fn close_writers(&mut self) -> Result<()> {
        for (shard, writer) in self.writers.iter_mut().enumerate() {
            if let Some(mut writer) = writer.take() {
                writer
                    .flush()
                    .with_context(|| format!("flush EM support shard {shard}"))?;
            }
        }
        Ok(())
    }

    fn read_shard(&self, shard: usize) -> Result<Vec<EmSupport>> {
        let path = self.dir.join(format!("shard-{shard:02}.bin"));
        let bytes = std::fs::read(&path)
            .with_context(|| format!("read EM support shard {}", path.display()))?;
        if bytes.len() != self.counts[shard] * 8 {
            bail!(
                "EM support shard {shard} has {} bytes for {} records",
                bytes.len(),
                self.counts[shard]
            );
        }
        Ok(bytes
            .as_chunks::<8>()
            .0
            .iter()
            .map(|record| EmSupport {
                class: u32::from_le_bytes(record[..4].try_into().unwrap()),
                gene_flags: u32::from_le_bytes(record[4..].try_into().unwrap()),
            })
            .collect())
    }
}

impl Drop for EmSupportSpill {
    fn drop(&mut self) {
        self.writers.clear();
        let _ = std::fs::remove_dir_all(&self.dir);
    }
}

impl PackedEmAccumulator {
    pub(crate) fn new(
        x: &Extracted,
        anno: &anno::Annotation,
        expected_molecules: usize,
        gene_full: bool,
        solo_strand: anno::assign::SoloStrand,
        support_memory_budget: usize,
    ) -> Result<Self> {
        if anno.gene_ids.len() > EM_GENE_MASK as usize + 1 {
            bail!("annotation has too many genes for packed EM labels");
        }
        let bam2anno = x
            .chrom_names
            .iter()
            .map(|n| anno.chrom_ids.get(n).copied())
            .collect();
        Ok(Self {
            n_classes: x.n_classes,
            gene_count: anno.gene_ids.len(),
            gene_full: gene_full.then(|| anno::assign::GeneFullIndex::new(anno)),
            solo_strand,
            bam2anno,
            shards: (0..EM_SHARDS).map(|_| Vec::new()).collect(),
            spill: None,
            support_memory_budget,
            small_decode_window: expected_molecules
                .saturating_mul(std::mem::size_of::<EmSupport>())
                > support_memory_budget,
            peak_retained_support_bytes: 0,
        })
    }

    pub(crate) fn small_decode_window(&self) -> bool {
        self.small_decode_window
    }

    pub(crate) fn support_storage(&self) -> serde_json::Value {
        serde_json::json!({
            "spilled": self.spill.is_some(),
            "retained_support_budget_bytes": self.support_memory_budget,
            "peak_retained_support_capacity_bytes": self.peak_retained_support_bytes,
            "scope": "retained compact support arrays; excludes decoder batches, spill buffers and final EM state",
        })
    }

    fn classify(
        &self,
        mols: &[MolRec],
        x: Dictionary<'_>,
        anno: &anno::Annotation,
        s: &mut RowScratch,
    ) -> Vec<Vec<EmSupport>> {
        let mut shards: Vec<Vec<EmSupport>> = (0..EM_SHARDS).map(|_| Vec::new()).collect();
        // Ids of another chunk mean something else.
        s.last_key = None;
        for m in mols {
            let shard = m.cell as usize % EM_SHARDS;
            let mut handle = |r: Row| {
                let missing = if self.gene_full.is_some() {
                    MmMissing::SkipAlt
                } else {
                    MmMissing::DropRow
                };
                if row_genes_model(
                    &r,
                    x,
                    anno,
                    &self.bam2anno,
                    missing,
                    self.solo_strand,
                    self.gene_full.as_ref(),
                    s,
                )
                .is_none()
                    || s.genes.is_empty()
                {
                    return;
                }
                let flag = if r.weight == 0 {
                    0
                } else if s.genes.len() == 1 {
                    EM_UNIQUE_FLAG
                } else {
                    EM_MULTI_FLAG
                };
                for &gene in &s.genes {
                    shards[shard].push(EmSupport {
                        class: r.umi_class,
                        gene_flags: gene | flag,
                    });
                }
            };
            for ch in &m.chains {
                for (pos, shape) in &ch.reps {
                    handle(Row {
                        cell: m.cell,
                        umi_class: m.umi_class,
                        chrom: m.chrom,
                        pos: *pos,
                        strand_rev: m.strand_rev,
                        shape: *shape,
                        weight: ch.weight,
                        pattern: u32::MAX,
                    });
                }
            }
            for (pos, shape, pattern, weight) in &m.mms {
                handle(Row {
                    cell: m.cell,
                    umi_class: m.umi_class,
                    chrom: m.chrom,
                    pos: *pos,
                    strand_rev: m.strand_rev,
                    shape: *shape,
                    weight: *weight,
                    pattern: *pattern,
                });
            }
        }
        shards
    }

    pub(crate) fn add_archive_chunks(
        &mut self,
        chunks: &[ChunkRecords],
        anno: &anno::Annotation,
    ) -> Result<()> {
        let tasks: Vec<(&[MolRec], Dictionary<'_>)> = chunks
            .iter()
            .flat_map(|c| c.mols.chunks(1 << 16).map(|mols| (mols, c.dictionary())))
            .collect();
        let mut parts: Vec<Vec<Vec<EmSupport>>> = tasks
            .into_par_iter()
            .map_init(RowScratch::default, |s, (part, x)| {
                self.classify(part, x, anno, s)
            })
            .collect();
        parts.par_iter_mut().for_each(|worker_shards| {
            for support in worker_shards {
                compact_em_supports(support);
            }
        });
        // Decide from actual compact (class,gene,flags) supports, not one guessed word per
        // molecule. GeneFull can expand a record into many candidate genes. Include existing
        // capacity and the incoming batch before reserving persistent arrays; once spilled,
        // stay on disk. Decoder/worker scratch and final CSR state are separate working sets.
        if self.spill.is_none() {
            let incoming: usize = parts.iter().flatten().map(Vec::len).sum();
            let retained: usize = self.shards.iter().map(Vec::capacity).sum();
            if retained
                .saturating_add(incoming)
                .saturating_mul(std::mem::size_of::<EmSupport>())
                > self.support_memory_budget
            {
                let mut spill = EmSupportSpill::new()?;
                for (shard, support) in self.shards.iter_mut().enumerate() {
                    spill.append(shard, support)?;
                    *support = Vec::new();
                }
                self.spill = Some(spill);
            }
        }
        if let Some(spill) = &mut self.spill {
            for worker_shards in &parts {
                for (shard, support) in worker_shards.iter().enumerate() {
                    spill.append(shard, support)?;
                }
            }
        } else {
            for k in 0..EM_SHARDS {
                self.shards[k].reserve_exact(parts.iter().map(|p| p[k].len()).sum());
            }
            for worker_shards in &mut parts {
                for (dst, src) in self.shards.iter_mut().zip(worker_shards) {
                    dst.append(src);
                }
            }
            self.peak_retained_support_bytes = self.peak_retained_support_bytes.max(
                self.shards.iter().map(Vec::capacity).sum::<usize>()
                    * std::mem::size_of::<EmSupport>(),
            );
        }
        Ok(())
    }

    pub(crate) fn finish(
        mut self,
        cell_of_class: &[u32],
        mask_frac: f64,
        seed: u64,
    ) -> Result<PackedEm> {
        if cell_of_class.len() != self.n_classes as usize {
            bail!(
                "cell-of-class table has {} entries for {} classes",
                cell_of_class.len(),
                self.n_classes
            );
        }
        let mut shards = Vec::with_capacity(EM_SHARDS);
        let mut counters = EmCounters::default();
        if let Some(mut spill) = self.spill.take() {
            spill.close_writers()?;
            for shard_id in 0..EM_SHARDS {
                let mut support = spill.read_shard(shard_id)?;
                support.sort_unstable_by_key(|r| (r.class, r.gene_flags & EM_GENE_MASK));
                let (shard, c) =
                    build_em_shard(shard_id, support, cell_of_class, mask_frac, seed)?;
                shards.push(shard);
                counters += c;
            }
        } else {
            let built: Vec<Result<(PackedEmShard, EmCounters)>> = self
                .shards
                .into_par_iter()
                .enumerate()
                .map(|(shard_id, mut support)| {
                    support.sort_unstable_by_key(|r| (r.class, r.gene_flags & EM_GENE_MASK));
                    build_em_shard(shard_id, support, cell_of_class, mask_frac, seed)
                })
                .collect();
            for item in built {
                let (shard, c) = item?;
                shards.push(shard);
                counters += c;
            }
        }
        let mut global_base = vec![0.0f64; self.gene_count];
        for shard in &shards {
            for (&key, &count) in shard.cell_gene_keys.iter().zip(&shard.unique_base) {
                if count != 0.0 {
                    global_base[(key & u32::MAX as u64) as usize] += count;
                }
            }
        }
        Ok(PackedEm {
            shards,
            global_base,
            counters,
            mask_frac,
        })
    }
}

/// Within one bounded decode task, classification may see the same class/gene through several
/// representatives. Finalization consumes only the OR of their evidence-kind flags, so collapse
/// those duplicates before they enter the resident shard buffers. The final sort/reduction still
/// combines identical keys that span decode tasks or batches.
fn compact_em_supports(support: &mut Vec<EmSupport>) {
    support.sort_unstable_by_key(|row| (row.class, row.gene_flags & EM_GENE_MASK));
    let mut write = 0usize;
    for read in 0..support.len() {
        let row = support[read];
        if write > 0
            && support[write - 1].class == row.class
            && support[write - 1].gene_flags & EM_GENE_MASK == row.gene_flags & EM_GENE_MASK
        {
            support[write - 1].gene_flags |= row.gene_flags & !EM_GENE_MASK;
        } else {
            support[write] = row;
            write += 1;
        }
    }
    support.truncate(write);
}

#[inline]
fn cell_gene_key(cell: u32, gene: u32) -> u64 {
    ((cell as u64) << 32) | gene as u64
}

/// SplitMix64 keyed holdout: selection depends only on the declared seed and biological identity,
/// never on hash-table capacity, allocation order, worker count, or shard scheduling.
#[inline]
fn em_masked(seed: u64, cell: u32, class: u32, frac: f64) -> bool {
    if frac <= 0.0 {
        return false;
    }
    if frac >= 1.0 {
        return true;
    }
    let mut z = seed ^ cell_gene_key(cell, class);
    z = z.wrapping_add(0x9e3779b97f4a7c15);
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^= z >> 31;
    let u = (z >> 11) as f64 * (1.0 / ((1u64 << 53) as f64));
    u < frac
}

#[expect(
    clippy::too_many_arguments,
    reason = "the parallel CSR output buffers are kept explicit to preserve their lockstep updates"
)]
fn push_packed_target(
    cell: u32,
    genes: impl Iterator<Item = u32>,
    truth: u32,
    starts: &mut Vec<u64>,
    target_cells: &mut Vec<u32>,
    target_genes: &mut Vec<u32>,
    target_truth: &mut Vec<u32>,
    key_events: &mut Vec<u64>,
) -> Result<()> {
    target_cells.push(cell);
    target_truth.push(truth);
    for gene in genes {
        target_genes.push(gene);
        key_events.push(cell_gene_key(cell, gene));
    }
    starts.push(u64::try_from(target_genes.len()).context("packed EM incidence count overflow")?);
    Ok(())
}

fn build_em_shard(
    shard_id: usize,
    support: Vec<EmSupport>,
    cell_of_class: &[u32],
    mask_frac: f64,
    seed: u64,
) -> Result<(PackedEmShard, EmCounters)> {
    let mut starts = vec![0u64];
    let mut target_cells = Vec::new();
    let mut target_genes = Vec::new();
    let mut target_truth = Vec::new();
    let mut masked_cells = Vec::new();
    let mut truth_lost_cells = Vec::new();
    let mut unique_events: Vec<u64> = Vec::new();
    let mut key_events: Vec<u64> = Vec::new();
    let mut counters = EmCounters::default();
    let mut class_genes: SmallVec<[(u32, u32); 4]> = SmallVec::new();

    let mut i = 0usize;
    while i < support.len() {
        let class = support[i].class;
        let cell = *cell_of_class
            .get(class as usize)
            .with_context(|| format!("EM support references class {class} beyond cell table"))?;
        if cell as usize % EM_SHARDS != shard_id {
            bail!("class {class} is in EM shard {shard_id} but belongs to cell {cell}");
        }
        class_genes.clear();
        while i < support.len() && support[i].class == class {
            let gene = support[i].gene_flags & EM_GENE_MASK;
            let mut flags = 0u32;
            while i < support.len()
                && support[i].class == class
                && support[i].gene_flags & EM_GENE_MASK == gene
            {
                flags |= support[i].gene_flags & !EM_GENE_MASK;
                i += 1;
            }
            class_genes.push((gene, flags));
        }

        let unique_genes: SmallVec<[u32; 2]> = class_genes
            .iter()
            .filter(|(_, flags)| flags & EM_UNIQUE_FLAG != 0)
            .map(|(gene, _)| *gene)
            .collect();
        if unique_genes.len() == 1 && class_genes.len() == 1 {
            counters.single += 1;
            let key = cell_gene_key(cell, class_genes[0].0);
            unique_events.push(key);
            key_events.push(key);
        } else if unique_genes.len() == 1 {
            counters.mixed += 1;
            let truth = unique_genes[0];
            if em_masked(seed, cell, class, mask_frac) {
                counters.masked += 1;
                masked_cells.push(cell);
                let cands: SmallVec<[u32; 4]> = class_genes
                    .iter()
                    .filter(|(_, flags)| flags & EM_MULTI_FLAG != 0)
                    .map(|(gene, _)| *gene)
                    .collect();
                if cands.len() >= 2 && cands.contains(&truth) {
                    push_packed_target(
                        cell,
                        cands.into_iter(),
                        truth,
                        &mut starts,
                        &mut target_cells,
                        &mut target_genes,
                        &mut target_truth,
                        &mut key_events,
                    )?;
                } else {
                    counters.truth_lost += 1;
                    truth_lost_cells.push(cell);
                }
            } else {
                let key = cell_gene_key(cell, truth);
                unique_events.push(key);
                key_events.push(key);
            }
        } else if unique_genes.is_empty() && class_genes.len() >= 2 {
            counters.multi_only += 1;
            push_packed_target(
                cell,
                class_genes.iter().map(|(gene, _)| *gene),
                EM_NO_TRUTH,
                &mut starts,
                &mut target_cells,
                &mut target_genes,
                &mut target_truth,
                &mut key_events,
            )?;
        }
        // unique_genes >= 2 is contradictory and remains excluded, matching the v1 experiment.
    }
    drop(support);

    unique_events.sort_unstable();
    key_events.sort_unstable();
    key_events.dedup();
    let cell_gene_keys = key_events;
    let mut unique_base = vec![0.0f64; cell_gene_keys.len()];
    let mut j = 0usize;
    while j < unique_events.len() {
        let key = unique_events[j];
        let mut e = j + 1;
        while e < unique_events.len() && unique_events[e] == key {
            e += 1;
        }
        let at = cell_gene_keys
            .binary_search(&key)
            .expect("unique key inserted into universe");
        unique_base[at] = (e - j) as f64;
        j = e;
    }

    let mut target_local = Vec::with_capacity(target_genes.len());
    for (&cell, range) in target_cells.iter().zip(starts.windows(2)) {
        for &gene in &target_genes[range[0] as usize..range[1] as usize] {
            let at = cell_gene_keys
                .binary_search(&cell_gene_key(cell, gene))
                .expect("target key inserted into universe");
            target_local.push(u32::try_from(at).context("EM shard has more than u32::MAX keys")?);
        }
    }
    Ok((
        PackedEmShard {
            cell_gene_keys,
            unique_base,
            starts,
            target_cells,
            target_genes,
            target_local,
            target_truth,
            masked_cells,
            truth_lost_cells,
        },
        counters,
    ))
}

#[derive(Default)]
struct PackedModeStats {
    top1: u64,
    expected: f64,
    negative_log_loss: f64,
    brier: f64,
    n: u64,
    cal: [[u64; 2]; 10],
}

impl PackedModeStats {
    fn add(&mut self, other: &Self) {
        self.top1 += other.top1;
        self.expected += other.expected;
        self.negative_log_loss += other.negative_log_loss;
        self.brier += other.brier;
        self.n += other.n;
        for (a, b) in self.cal.iter_mut().zip(&other.cal) {
            a[0] += b[0];
            a[1] += b[1];
        }
    }

    fn observe(&mut self, correct: bool, truth_r: f64, sum_r_squared: f64, max_r: f64) {
        self.n += 1;
        self.top1 += correct as u64;
        self.expected += truth_r;
        self.negative_log_loss -= truth_r.max(f64::MIN_POSITIVE).ln();
        self.brier += sum_r_squared + 1.0 - 2.0 * truth_r;
        let b = ((max_r * 10.0) as usize).min(9);
        self.cal[b][0] += 1;
        self.cal[b][1] += correct as u64;
    }
}

const EM_EVIDENCE_DEPTH_NAMES: [&str; 4] = ["0-1", "1-4", "4-16", "16+"];

#[inline]
fn evidence_depth_stratum(total: f64) -> usize {
    if total <= 1.0 {
        0
    } else if total <= 4.0 {
        1
    } else if total <= 16.0 {
        2
    } else {
        3
    }
}

#[inline]
fn packed_weight(mode: u8, alpha: f64, total_unique_global: f64, local: f64, global: f64) -> f64 {
    match mode {
        1 => local + 1e-9,
        2 => global + 1e-9,
        _ => local + alpha * (global / total_unique_global) + 1e-9,
    }
}

#[inline]
#[expect(
    clippy::too_many_arguments,
    reason = "the scalar terms mirror the hierarchical weighting equation at its call sites"
)]
fn packed_hierarchical_weight(
    mode: u8,
    group_alpha: f64,
    global_alpha: f64,
    total_group: f64,
    total_global: f64,
    local: f64,
    group: f64,
    global: f64,
) -> f64 {
    match mode {
        // Raw group and global counts differ only by a candidate-independent scale when all cells
        // occupy one group, so this makes the collapse control numerically identical to pooled.
        4 => group + 1e-9,
        _ => {
            local
                + group_alpha * (group / total_group.max(f64::MIN_POSITIVE))
                + global_alpha * (global / total_global.max(f64::MIN_POSITIVE))
                + 1e-9
        }
    }
}

/// One candidate probability under convex partial pooling. Component distributions are
/// normalized over the target's candidate set before mixing. The group component removes the
/// target cell's current abundance, then borrows `group_prior` candidate-level pseudo-counts from
/// the sample distribution. An empty cell or leave-one-cell-out group falls back to the sample
/// distribution. For an ungrouped cell, the group weight is also transferred to the sample.
#[allow(clippy::too_many_arguments)]
#[inline]
fn packed_convex_probability(
    params: ConvexEmParams,
    has_group: bool,
    local: f64,
    group: f64,
    global: f64,
    local_candidate_total: f64,
    loo_group_candidate_total: f64,
    global_candidate_total: f64,
) -> f64 {
    let p_global = (global + 1e-9) / global_candidate_total;
    let p_cell = if local_candidate_total > 0.0 {
        local / local_candidate_total
    } else {
        p_global
    };
    let p_group = if has_group {
        let denom = loo_group_candidate_total + params.group_prior;
        if denom > 0.0 {
            ((group - local).max(0.0) + params.group_prior * p_global) / denom
        } else {
            p_global
        }
    } else {
        p_global
    };
    let group_weight = if has_group { params.group_weight } else { 0.0 };
    let global_weight = params.global_weight() + if has_group { 0.0 } else { params.group_weight };
    params.cell_weight * p_cell + group_weight * p_group + global_weight * p_global
}

/// One posterior-mean probability under the hierarchical Dirichlet screening approximation.
/// Both posterior updates operate on the target candidate set, and the target cell is removed
/// from the group counts. Empty cell or leave-one-cell-out group posteriors fall back toward the
/// next level. This is a cheap test of evidence-adaptive pooling, not full variational inference.
#[allow(clippy::too_many_arguments)]
#[inline]
fn packed_dirichlet_proxy_probability(
    params: DirichletProxyParams,
    has_group: bool,
    local: f64,
    group: f64,
    global: f64,
    local_candidate_total: f64,
    loo_group_candidate_total: f64,
    global_candidate_total: f64,
) -> f64 {
    let p_global = (global + 1e-9) / global_candidate_total;
    let p_group = if has_group {
        let denom = loo_group_candidate_total + params.group_prior;
        if denom > 0.0 {
            ((group - local).max(0.0) + params.group_prior * p_global) / denom
        } else {
            p_global
        }
    } else {
        p_global
    };
    let denom = local_candidate_total + params.cell_prior;
    if denom > 0.0 {
        (local + params.cell_prior * p_group) / denom
    } else {
        p_group
    }
}

#[inline]
fn monotone_depth_gate(base_candidate_total: f64, depth_scale: f64, depth_power: f64) -> f64 {
    if base_candidate_total <= 0.0 {
        return 0.0;
    }
    // Stable logistic form of d^p / (d^p + D^p), avoiding pow overflow at large depth/power.
    let logit = depth_power * (base_candidate_total.ln() - depth_scale.ln());
    if logit >= 0.0 {
        1.0 / (1.0 + (-logit).exp())
    } else {
        let exp = logit.exp();
        exp / (1.0 + exp)
    }
}

/// Blend two already candidate-normalized models with a weight fixed by pre-mode evidence depth.
/// Because the weight is candidate-independent within a target, the result remains normalized.
#[allow(clippy::too_many_arguments)]
#[inline]
fn packed_depth_hybrid_probability(
    hybrid: DepthHybridParams,
    base_candidate_total: f64,
    has_group: bool,
    local: f64,
    group: f64,
    global: f64,
    local_candidate_total: f64,
    loo_group_candidate_total: f64,
    global_candidate_total: f64,
) -> f64 {
    let convex = ConvexEmParams {
        cell_weight: 0.2,
        group_weight: 0.6,
        group_prior: 80.0,
    };
    let dirichlet = DirichletProxyParams {
        cell_prior: 64.0,
        group_prior: 80.0,
    };
    let fixed = packed_convex_probability(
        convex,
        has_group,
        local,
        group,
        global,
        local_candidate_total,
        loo_group_candidate_total,
        global_candidate_total,
    );
    let adaptive = packed_dirichlet_proxy_probability(
        dirichlet,
        has_group,
        local,
        group,
        global,
        local_candidate_total,
        loo_group_candidate_total,
        global_candidate_total,
    );
    let gate = monotone_depth_gate(
        base_candidate_total,
        hybrid.depth_scale,
        hybrid.depth_power,
    );
    fixed + gate * (adaptive - fixed)
}

fn clustered_standard_error(differences: &[f64], cells: &[u32], mean: f64) -> (u64, f64) {
    assert_eq!(differences.len(), cells.len());
    if differences.is_empty() {
        return (0, 0.0);
    }
    let mut cluster_sums = vec![0.0f64; cells.iter().copied().max().unwrap_or(0) as usize + 1];
    let mut used = vec![false; cluster_sums.len()];
    for (&difference, &cell) in differences.iter().zip(cells) {
        cluster_sums[cell as usize] += difference - mean;
        used[cell as usize] = true;
    }
    let clusters = used.iter().filter(|value| **value).count() as u64;
    if clusters <= 1 {
        return (clusters, 0.0);
    }
    let sum_squares: f64 = cluster_sums.iter().map(|value| value * value).sum();
    let correction = clusters as f64 / (clusters - 1) as f64;
    (
        clusters,
        (correction * sum_squares).sqrt() / differences.len() as f64,
    )
}

fn paired_metrics(
    candidate_name: &str,
    candidate: &[PackedTargetObservation],
    reference_name: &str,
    reference: &[PackedTargetObservation],
) -> PackedPairedMetrics {
    assert_eq!(candidate.len(), reference.len());
    let mut cells = Vec::with_capacity(candidate.len());
    let mut nll = Vec::with_capacity(candidate.len());
    let mut brier = Vec::with_capacity(candidate.len());
    let mut nll_wins = 0u64;
    let mut brier_wins = 0u64;
    let mut top1_difference = 0i64;
    for (candidate, reference) in candidate.iter().zip(reference) {
        assert_eq!(candidate.cell, reference.cell);
        cells.push(candidate.cell);
        let nll_difference = candidate.negative_log_loss - reference.negative_log_loss;
        let brier_difference = candidate.brier - reference.brier;
        nll.push(nll_difference);
        brier.push(brier_difference);
        nll_wins += (nll_difference < 0.0) as u64;
        brier_wins += (brier_difference < 0.0) as u64;
        top1_difference += candidate.correct as i64 - reference.correct as i64;
    }
    let denominator = candidate.len().max(1) as f64;
    let mean_nll = nll.iter().sum::<f64>() / denominator;
    let mean_brier = brier.iter().sum::<f64>() / denominator;
    let (clusters, nll_se) = clustered_standard_error(&nll, &cells, mean_nll);
    let (_, brier_se) = clustered_standard_error(&brier, &cells, mean_brier);
    PackedPairedMetrics {
        candidate: candidate_name.to_string(),
        reference: reference_name.to_string(),
        n: candidate.len() as u64,
        cells: clusters,
        mean_negative_log_loss_difference: mean_nll,
        negative_log_loss_clustered_se: nll_se,
        negative_log_loss_ci95: [mean_nll - 1.96 * nll_se, mean_nll + 1.96 * nll_se],
        negative_log_loss_wins: nll_wins,
        mean_brier_difference: mean_brier,
        brier_clustered_se: brier_se,
        brier_ci95: [mean_brier - 1.96 * brier_se, mean_brier + 1.96 * brier_se],
        brier_wins,
        top1_percentage_point_difference: 100.0 * top1_difference as f64 / denominator,
    }
}

impl PackedEm {
    pub(crate) fn evaluation_counts(&self, evaluation_cells: Option<&[bool]>) -> serde_json::Value {
        let selected = |cell: &&u32| evaluation_cells.is_none_or(|cells| cells[**cell as usize]);
        let masked: usize = self
            .shards
            .iter()
            .map(|s| s.masked_cells.iter().filter(selected).count())
            .sum();
        let truth_lost: usize = self
            .shards
            .iter()
            .map(|s| s.truth_lost_cells.iter().filter(selected).count())
            .sum();
        serde_json::json!({
            "unit": "UMI classes before one-mismatch collapse",
            "scored_population_masked_classes": masked,
            "scored_population_truth_lost_classes": truth_lost,
            "scored_population_evaluable_classes": masked - truth_lost,
            "all_input_single_gene_classes": self.counters.single,
            "all_input_mixed_classes": self.counters.mixed,
            "all_input_multi_only_classes": self.counters.multi_only,
            "all_input_masked_classes": self.counters.masked,
            "all_input_truth_lost_classes": self.counters.truth_lost,
            "prior_fit_scope": "all input archive barcodes after masking",
        })
    }

    /// Run the four fixed sharing modes, plus optional group, additive-hierarchical,
    /// candidate-normalized convex, posterior-mean Dirichlet-proxy, and monotone depth-hybrid
    /// modes, over packed CSR labels. Each iteration walks shards in a fixed order and classes in
    /// sorted class order, so
    /// f64 accumulation is reproducible across worker counts. Responsibilities are recomputed from
    /// the previous iteration's fixed state and never stored as one allocation per target.
    #[expect(
        clippy::too_many_arguments,
        reason = "the experimental EM modes and their optional result sinks are intentionally explicit"
    )]
    pub(crate) fn run(
        &self,
        anno: &anno::Annotation,
        alpha: f64,
        groups: Option<&EmGroups>,
        group_alpha: f64,
        global_alpha: f64,
        convex: ConvexEmParams,
        convex_only: bool,
        dirichlet: DirichletProxyParams,
        dirichlet_only: bool,
        hybrid: DepthHybridParams,
        hybrid_only: bool,
        cal_out: Option<&mut Vec<EmCalibrationRow>>,
        metrics_out: Option<&mut Vec<PackedModeMetrics>>,
        paired_metrics_out: Option<&mut Vec<PackedPairedMetrics>>,
        evaluation_cells: Option<&[bool]>,
        selected_modes: &[String],
    ) -> Option<FxHashMap<(u32, u32), f64>> {
        if let Some(groups) = groups {
            assert_eq!(groups.cell_group.len(), groups.eval_cell.len());
        }
        let c = self.counters;
        let eval_targets: usize = self
            .shards
            .iter()
            .map(|s| {
                s.target_truth
                    .iter()
                    .zip(&s.target_cells)
                    .filter(|(truth, cell)| {
                        **truth != EM_NO_TRUTH
                            && evaluation_cells.is_none_or(|v| v[**cell as usize])
                    })
                    .count()
            })
            .sum();
        println!(
            "classes: single {}, mixed {} (masked {}, truth-lost {}), multi-only {}, eval targets {}",
            c.single, c.mixed, c.masked, c.truth_lost, c.multi_only, eval_targets
        );

        let total_unique_global: f64 = self.global_base.iter().sum();
        assert!(
            [convex_only, dirichlet_only, hybrid_only]
                .into_iter()
                .filter(|value| *value)
                .count()
                <= 1
        );
        let mut modes = if convex_only {
            vec![("convex", 6u8)]
        } else if dirichlet_only {
            vec![("dirichlet-proxy", 7u8)]
        } else if hybrid_only {
            vec![("depth-hybrid", 8u8)]
        } else {
            vec![("uniform", 0u8), ("cell", 1), ("pooled", 2), ("blend", 3)]
        };
        if groups.is_some() && !convex_only && !dirichlet_only && !hybrid_only {
            modes.extend([
                ("group", 4),
                ("hierarchical", 5),
                ("convex", 6),
                ("dirichlet-proxy", 7),
                ("depth-hybrid", 8),
            ]);
        }
        if !selected_modes.is_empty() {
            modes.retain(|(name, _)| selected_modes.iter().any(|s| s == name));
        }
        let needs_groups = modes.iter().any(|(_, mode)| *mode >= 4);
        let mut cal_rows = Vec::new();
        let mut metric_rows = Vec::new();
        let collect_paired = paired_metrics_out.is_some()
            && !convex_only
            && !dirichlet_only
            && !hybrid_only
            && groups.is_some();
        let mut target_observations: Vec<(String, Vec<PackedTargetObservation>)> = Vec::new();
        let mut impact: Option<(Vec<Vec<f64>>, Vec<f64>, u64)> = None;

        let group_base = groups.filter(|_| needs_groups).map(|groups| {
            let mut base = vec![0.0f64; groups.names.len() * self.global_base.len()];
            for shard in &self.shards {
                for (&key, &count) in shard.cell_gene_keys.iter().zip(&shard.unique_base) {
                    let group = groups.cell_group[(key >> 32) as usize];
                    if group != EM_NO_GROUP && count != 0.0 {
                        let gene = key as u32 as usize;
                        base[group as usize * self.global_base.len() + gene] += count;
                    }
                }
            }
            base
        });

        for (name, mode) in modes {
            let mut stats = PackedModeStats::default();
            let mut depth_stats: [PackedModeStats; 4] = std::array::from_fn(|_| Default::default());
            let mut observations = (collect_paired && matches!(mode, 2 | 6 | 7 | 8))
                .then(|| Vec::with_capacity(eval_targets));
            if mode == 0 {
                for shard in &self.shards {
                    for i in 0..shard.target_cells.len() {
                        let truth = shard.target_truth[i];
                        if truth == EM_NO_TRUTH
                            || evaluation_cells.is_some_and(|v| !v[shard.target_cells[i] as usize])
                        {
                            continue;
                        }
                        let range = shard.target_range(i);
                        let n = range.len();
                        let ti = shard.target_genes[range.clone()]
                            .iter()
                            .position(|g| *g == truth)
                            .unwrap();
                        // Iterator::max_by keeps the last equal item; uniform therefore chooses
                        // the final packed candidate, matching Rust's v1 tie rule.
                        let argmax = n - 1;
                        let r = 1.0 / n as f64;
                        let correct = argmax == ti;
                        let base_candidate_total: f64 = range
                            .clone()
                            .map(|k| shard.unique_base[shard.target_local[k] as usize])
                            .sum();
                        let depth = evidence_depth_stratum(base_candidate_total);
                        stats.observe(correct, r, 1.0 / n as f64, r);
                        depth_stats[depth].observe(correct, r, 1.0 / n as f64, r);
                    }
                }
            } else {
                let mut pi_cell: Vec<Vec<f64>> =
                    self.shards.iter().map(|s| s.unique_base.clone()).collect();
                let mut pi_global = self.global_base.clone();
                let mut pi_group = (mode >= 4).then(|| {
                    group_base
                        .as_ref()
                        .expect("group mode requires groups")
                        .clone()
                });
                let capture_impact = mode == 2 && self.mask_frac == 0.0;
                let mut recovered = capture_impact.then(|| {
                    self.shards
                        .iter()
                        .map(|s| vec![0.0; s.cell_gene_keys.len()])
                        .collect::<Vec<_>>()
                });
                let mut gene_gain = capture_impact.then(|| vec![0.0f64; self.global_base.len()]);
                let mut confident = 0u64;

                for iter in 0..10 {
                    let final_iter = iter == 9;
                    let mut next_global = self.global_base.clone();
                    let mut next_group = pi_group.as_ref().map(|_| {
                        group_base.as_ref().expect("group mode requires groups").clone()
                    });
                    let iter_total_global: f64 = pi_global.iter().sum();
                    let group_totals = pi_group.as_ref().map(|values| {
                        values
                            .chunks_exact(self.global_base.len())
                            .map(|slice| slice.iter().sum::<f64>())
                            .collect::<Vec<_>>()
                    });
                    for (shard_id, shard) in self.shards.iter().enumerate() {
                        let old_cell = &pi_cell[shard_id];
                        let mut next_cell = shard.unique_base.clone();
                        let mut shard_stats = PackedModeStats::default();
                        let mut shard_depth_stats: [PackedModeStats; 4] =
                            std::array::from_fn(|_| Default::default());
                        for ti in 0..shard.target_cells.len() {
                            let range = shard.target_range(ti);
                            let cell = shard.target_cells[ti] as usize;
                            let group = groups.map_or(EM_NO_GROUP, |g| g.cell_group[cell]);
                            let (denom, candidate_totals) = if mode >= 6 {
                                let mut local_total = 0.0f64;
                                let mut loo_group_total = 0.0f64;
                                let mut global_total = 0.0f64;
                                let mut base_total = 0.0f64;
                                for k in range.clone() {
                                    let gene = shard.target_genes[k] as usize;
                                    let local_idx = shard.target_local[k] as usize;
                                    let local = old_cell[local_idx];
                                    local_total += local;
                                    base_total += shard.unique_base[local_idx];
                                    global_total += pi_global[gene] + 1e-9;
                                    if group != EM_NO_GROUP {
                                        let at = group as usize * self.global_base.len() + gene;
                                        loo_group_total +=
                                            (pi_group.as_ref().unwrap()[at] - local).max(0.0);
                                    }
                                }
                                (
                                    1.0,
                                    Some((local_total, loo_group_total, global_total, base_total)),
                                )
                            } else {
                                let mut denom = 0.0f64;
                                for k in range.clone() {
                                    let gene = shard.target_genes[k] as usize;
                                    let local = old_cell[shard.target_local[k] as usize];
                                    denom += if mode < 4 || group == EM_NO_GROUP {
                                        packed_weight(
                                            if mode == 4 { 2 } else if mode == 5 { 3 } else { mode },
                                            if mode == 5 { global_alpha } else { alpha },
                                            total_unique_global,
                                            local,
                                            pi_global[gene],
                                        )
                                    } else {
                                        let at = group as usize * self.global_base.len() + gene;
                                        packed_hierarchical_weight(
                                            mode,
                                            group_alpha,
                                            global_alpha,
                                            group_totals.as_ref().unwrap()[group as usize],
                                            iter_total_global,
                                            local,
                                            pi_group.as_ref().unwrap()[at],
                                            pi_global[gene],
                                        )
                                    };
                                }
                                (denom, None)
                            };
                            let truth = shard.target_truth[ti];
                            let mut argmax = 0usize;
                            let mut max_r = f64::NEG_INFINITY;
                            let mut truth_r = 0.0f64;
                            let mut sum_r_squared = 0.0f64;
                            for (within, k) in range.clone().enumerate() {
                                let gene = shard.target_genes[k] as usize;
                                let local_idx = shard.target_local[k] as usize;
                                let w = if mode == 6 {
                                    let (local_total, loo_group_total, global_total, _) =
                                        candidate_totals.unwrap();
                                    let group_value = if group == EM_NO_GROUP {
                                        0.0
                                    } else {
                                        let at =
                                            group as usize * self.global_base.len() + gene;
                                        pi_group.as_ref().unwrap()[at]
                                    };
                                    packed_convex_probability(
                                        convex,
                                        group != EM_NO_GROUP,
                                        old_cell[local_idx],
                                        group_value,
                                        pi_global[gene],
                                        local_total,
                                        loo_group_total,
                                        global_total,
                                    )
                                } else if mode == 7 {
                                    let (local_total, loo_group_total, global_total, _) =
                                        candidate_totals.unwrap();
                                    let group_value = if group == EM_NO_GROUP {
                                        0.0
                                    } else {
                                        let at =
                                            group as usize * self.global_base.len() + gene;
                                        pi_group.as_ref().unwrap()[at]
                                    };
                                    packed_dirichlet_proxy_probability(
                                        dirichlet,
                                        group != EM_NO_GROUP,
                                        old_cell[local_idx],
                                        group_value,
                                        pi_global[gene],
                                        local_total,
                                        loo_group_total,
                                        global_total,
                                    )
                                } else if mode == 8 {
                                    let (local_total, loo_group_total, global_total, base_total) =
                                        candidate_totals.unwrap();
                                    let group_value = if group == EM_NO_GROUP {
                                        0.0
                                    } else {
                                        let at =
                                            group as usize * self.global_base.len() + gene;
                                        pi_group.as_ref().unwrap()[at]
                                    };
                                    packed_depth_hybrid_probability(
                                        hybrid,
                                        base_total,
                                        group != EM_NO_GROUP,
                                        old_cell[local_idx],
                                        group_value,
                                        pi_global[gene],
                                        local_total,
                                        loo_group_total,
                                        global_total,
                                    )
                                } else if mode < 4 || group == EM_NO_GROUP {
                                    packed_weight(
                                        if mode == 4 { 2 } else if mode == 5 { 3 } else { mode },
                                        if mode == 5 { global_alpha } else { alpha },
                                        total_unique_global,
                                        old_cell[local_idx],
                                        pi_global[gene],
                                    )
                                } else {
                                    let at = group as usize * self.global_base.len() + gene;
                                    packed_hierarchical_weight(
                                        mode,
                                        group_alpha,
                                        global_alpha,
                                        group_totals.as_ref().unwrap()[group as usize],
                                        iter_total_global,
                                        old_cell[local_idx],
                                        pi_group.as_ref().unwrap()[at],
                                        pi_global[gene],
                                    )
                                };
                                let r = w / denom;
                                next_cell[local_idx] += r;
                                next_global[gene] += r;
                                if let Some(values) = &mut next_group {
                                    if group != EM_NO_GROUP {
                                        values[group as usize * self.global_base.len() + gene] += r;
                                    }
                                }
                                sum_r_squared += r * r;
                                if r >= max_r {
                                    max_r = r;
                                    argmax = within;
                                }
                                if shard.target_genes[k] == truth {
                                    truth_r = r;
                                }
                                if final_iter && capture_impact {
                                    recovered.as_mut().unwrap()[shard_id][local_idx] += r;
                                    gene_gain.as_mut().unwrap()[gene] += r;
                                }
                            }
                            if final_iter
                                && truth != EM_NO_TRUTH
                                && evaluation_cells.is_none_or(|v| v[cell])
                            {
                                let truth_i = shard.target_genes[range.clone()]
                                    .iter()
                                    .position(|g| *g == truth)
                                    .unwrap();
                                let correct = argmax == truth_i;
                                let base_candidate_total: f64 = range
                                    .clone()
                                    .map(|k| shard.unique_base[shard.target_local[k] as usize])
                                    .sum();
                                let depth = evidence_depth_stratum(base_candidate_total);
                                shard_stats.observe(correct, truth_r, sum_r_squared, max_r);
                                shard_depth_stats[depth]
                                    .observe(correct, truth_r, sum_r_squared, max_r);
                                if let Some(observations) = &mut observations {
                                    observations.push(PackedTargetObservation {
                                        cell: cell as u32,
                                        negative_log_loss: -truth_r.max(f64::MIN_POSITIVE).ln(),
                                        brier: sum_r_squared + 1.0 - 2.0 * truth_r,
                                        correct,
                                    });
                                }
                            }
                            if final_iter && capture_impact {
                                confident += (max_r > 0.8) as u64;
                            }
                        }
                        pi_cell[shard_id] = next_cell;
                        if final_iter {
                            stats.add(&shard_stats);
                            for (total, shard_total) in
                                depth_stats.iter_mut().zip(&shard_depth_stats)
                            {
                                total.add(shard_total);
                            }
                        }
                    }
                    pi_global = next_global;
                    pi_group = next_group;
                }
                if capture_impact {
                    impact = Some((recovered.unwrap(), gene_gain.unwrap(), confident));
                }
            }

            println!(
                "mode {name:8}: top-1 {:.1}%  expected-accuracy {:.1}%  (n={})",
                100.0 * stats.top1 as f64 / stats.n.max(1) as f64,
                100.0 * stats.expected / stats.n.max(1) as f64,
                stats.n
            );
            metric_rows.push(PackedModeMetrics {
                name: name.to_string(),
                top1: stats.top1,
                expected: stats.expected,
                negative_log_loss: stats.negative_log_loss,
                brier: stats.brier,
                n: stats.n,
                calibration: stats.cal,
                evidence_depth: EM_EVIDENCE_DEPTH_NAMES
                    .into_iter()
                    .zip(depth_stats)
                    .map(|(name, depth)| PackedDepthMetrics {
                        name,
                        top1: depth.top1,
                        expected: depth.expected,
                        negative_log_loss: depth.negative_log_loss,
                        brier: depth.brier,
                        n: depth.n,
                    })
                    .collect(),
            });
            if let Some(observations) = observations {
                target_observations.push((name.to_string(), observations));
            }
            if stats.n > 0 {
                cal_rows.push((
                    name.to_string(),
                    stats.cal,
                    stats.top1 as f64 / stats.n as f64,
                    stats.n,
                ));
            }
            if mode == 2 {
                print!("  calibration (max-r decile: empirical accuracy | n): ");
                for (i, [cn, cc]) in stats.cal.iter().enumerate() {
                    if *cn > 0 {
                        print!(
                            "{:.1}-: {:.0}%|{} ",
                            i as f64 / 10.0,
                            100.0 * *cc as f64 / *cn as f64,
                            cn
                        );
                    }
                }
                println!();
            }
        }
        if let Some(out) = cal_out {
            *out = cal_rows;
        }
        if let Some(out) = metrics_out {
            *out = metric_rows;
        }
        if let Some(out) = paired_metrics_out {
            if collect_paired {
                let find = |name: &str| {
                    target_observations
                        .iter()
                        .find(|(candidate, _)| candidate == name)
                        .map(|(_, observations)| observations.as_slice())
                };
                *out = [
                    ("depth-hybrid", "pooled"),
                    ("depth-hybrid", "convex"),
                    ("depth-hybrid", "dirichlet-proxy"),
                    ("dirichlet-proxy", "pooled"),
                    ("convex", "pooled"),
                ]
                .into_iter()
                .filter_map(|(candidate, reference)| {
                    Some(paired_metrics(
                        candidate,
                        find(candidate)?,
                        reference,
                        find(reference)?,
                    ))
                })
                .collect();
            }
        }

        if let Some((recovered, gene_gain, confident)) = impact {
            let counted_today = c.single + c.mixed;
            let n_targets: usize = self.shards.iter().map(|s| s.target_cells.len()).sum();
            println!(
                "EM-2: recovered {} multi-only classes (+{:.2}% of {} counted); {:.1}% assigned with r > 0.8",
                n_targets,
                100.0 * n_targets as f64 / counted_today.max(1) as f64,
                counted_today,
                100.0 * confident as f64 / n_targets.max(1) as f64
            );
            let mut top: Vec<(u32, f64)> = gene_gain
                .iter()
                .enumerate()
                .filter(|(_, mass)| **mass > 0.0)
                .map(|(gene, mass)| (gene as u32, *mass))
                .collect();
            top.sort_unstable_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
            for (gene, mass) in top.iter().take(15) {
                println!("  +{:8.0}  {}", mass, anno.gene_names[*gene as usize]);
            }
            let mut out = FxHashMap::default();
            for (shard, values) in self.shards.iter().zip(recovered) {
                for (&key, value) in shard.cell_gene_keys.iter().zip(values) {
                    if value > 1e-6 {
                        out.insert(((key >> 32) as u32, key as u32), value);
                    }
                }
            }
            return Some(out);
        }
        None
    }

    pub(crate) fn candidate_gene_ids(&self, anno: &anno::Annotation) -> Vec<String> {
        let mut used = vec![false; self.global_base.len()];
        for shard in &self.shards {
            for i in 0..shard.target_cells.len() {
                if shard.target_truth[i] == EM_NO_TRUTH {
                    continue;
                }
                for &gene in &shard.target_genes[shard.target_range(i)] {
                    used[gene as usize] = true;
                }
            }
        }
        let mut genes: Vec<String> = used
            .into_iter()
            .zip(&anno.gene_ids)
            .filter(|(used, _)| *used)
            .map(|(_, gene)| gene.clone())
            .collect();
        genes.sort_unstable();
        genes
    }
}

#[cfg(test)]
mod hierarchical_em_tests {
    use super::{
        compact_em_supports, monotone_depth_gate, packed_convex_probability,
        packed_depth_hybrid_probability, packed_dirichlet_proxy_probability,
        packed_hierarchical_weight, packed_weight, paired_metrics, write_multigene_audit,
        ConvexEmParams, DepthHybridParams, DirichletProxyParams, EmSupport, EmSupportSpill,
        MultigeneAuditSummary, PackedTargetObservation, EM_MULTI_FLAG, EM_UNIQUE_FLAG,
    };

    #[test]
    fn multigene_audit_legacy_rendering_is_frozen() {
        let summary = MultigeneAuditSummary {
            no_gene_read_weight: 2,
            single_gene_read_weight: 6,
            multi_gene_read_weight: 2,
            no_gene_rows: 1,
            single_gene_rows: 3,
            multi_gene_rows: 1,
            gene_evidence_classes: 9,
            single_gene_counted_classes: 4,
            multi_only_classes: 2,
            mixed_classes: 1,
            no_gene_classes: 2,
        };
        let mut bytes = Vec::new();
        write_multigene_audit(&mut bytes, &summary).unwrap();
        assert_eq!(
            String::from_utf8(bytes).unwrap(),
            "== multigene audit (EM upside bound) ==\n\
rows by concordant-gene count (read-weighted): 0 genes 20.00% | 1 gene 60.00% | >=2 genes 20.00%  (1 / 3 / 1 rows)\n\
classes with gene evidence: single-gene-counted 4 | MULTI-ONLY (fully discarded, the EM pool) 2 (40.00% of counted) | mixed 1; no-gene classes 2\n"
        );
    }

    #[test]
    fn support_spill_roundtrips_and_cleans_up() {
        let rows = [
            EmSupport {
                class: 1,
                gene_flags: 7 | EM_UNIQUE_FLAG,
            },
            EmSupport {
                class: 2,
                gene_flags: 9 | EM_MULTI_FLAG,
            },
        ];
        let mut spill = EmSupportSpill::new().unwrap();
        let dir = spill.dir.clone();
        spill.append(3, &rows).unwrap();
        spill.close_writers().unwrap();
        let restored = spill.read_shard(3).unwrap();
        assert_eq!(restored.len(), rows.len());
        for (actual, expected) in restored.iter().zip(rows) {
            assert_eq!((actual.class, actual.gene_flags), (expected.class, expected.gene_flags));
        }
        drop(spill);
        assert!(!dir.exists());
    }

    #[test]
    fn batch_support_compaction_ors_flags_without_merging_genes_or_classes() {
        let mut rows = vec![
            EmSupport {
                class: 2,
                gene_flags: 7 | EM_MULTI_FLAG,
            },
            EmSupport {
                class: 1,
                gene_flags: 7 | EM_UNIQUE_FLAG,
            },
            EmSupport {
                class: 1,
                gene_flags: 9 | EM_MULTI_FLAG,
            },
            EmSupport {
                class: 1,
                gene_flags: 7 | EM_MULTI_FLAG,
            },
        ];
        compact_em_supports(&mut rows);
        assert_eq!(rows.len(), 3);
        assert_eq!(rows[0].class, 1);
        assert_eq!(rows[0].gene_flags, 7 | EM_UNIQUE_FLAG | EM_MULTI_FLAG);
        assert_eq!(
            (rows[1].class, rows[1].gene_flags),
            (1, 9 | EM_MULTI_FLAG)
        );
        assert_eq!(
            (rows[2].class, rows[2].gene_flags),
            (2, 7 | EM_MULTI_FLAG)
        );
    }

    #[test]
    fn one_group_weight_is_exactly_pooled_weight() {
        for count in [0.0, 1.0, 17.5, 1_000_000.0] {
            assert_eq!(
                packed_hierarchical_weight(4, 20.0, 5.0, 10.0, 10.0, 3.0, count, count),
                packed_weight(2, 20.0, 10.0, 3.0, count)
            );
        }
    }

    #[test]
    fn convex_probabilities_are_candidate_normalized() {
        let params = ConvexEmParams {
            cell_weight: 0.1,
            group_weight: 0.45,
            group_prior: 20.0,
        };
        let local = [1.0, 3.0, 0.0];
        let group = [6.0, 5.0, 1.0];
        let global = [20.0, 10.0, 5.0];
        let local_total = local.iter().sum();
        let loo_group_total: f64 = group
            .iter()
            .zip(local)
            .map(|(group, local)| f64::max(*group - local, 0.0))
            .sum();
        let global_total: f64 = global.iter().map(|value| value + 1e-9).sum();
        let sum: f64 = local
            .into_iter()
            .zip(group)
            .zip(global)
            .map(|((local, group), global)| {
                packed_convex_probability(
                    params,
                    true,
                    local,
                    group,
                    global,
                    local_total,
                    loo_group_total,
                    global_total,
                )
            })
            .sum();
        assert!((sum - 1.0).abs() < 1e-12, "candidate probabilities sum to {sum}");
    }

    #[test]
    fn convex_global_vertex_matches_pooled_probability() {
        let params = ConvexEmParams {
            cell_weight: 0.0,
            group_weight: 0.0,
            group_prior: 20.0,
        };
        let global = [7.0, 2.0, 0.0];
        let denom: f64 = global.iter().map(|value| value + 1e-9).sum();
        for value in global {
            let convex = packed_convex_probability(
                params, true, 99.0, 123.0, value, 99.0, 24.0, denom,
            );
            assert_eq!(convex, packed_weight(2, 0.0, 1.0, 99.0, value) / denom);
        }
    }

    #[test]
    fn convex_group_component_leaves_target_cell_out() {
        let params = ConvexEmParams {
            cell_weight: 0.0,
            group_weight: 1.0,
            group_prior: 0.0,
        };
        // With no other candidate evidence in the group, group-only convex sharing falls back to
        // the sample distribution rather than recycling the target cell's 9:1 local evidence.
        let global = [2.0, 8.0];
        let global_total: f64 = global.iter().map(|value| value + 1e-9).sum();
        for (local, value) in [9.0, 1.0].into_iter().zip(global) {
            let probability = packed_convex_probability(
                params,
                true,
                local,
                local,
                value,
                10.0,
                0.0,
                global_total,
            );
            assert_eq!(probability, (value + 1e-9) / global_total);
        }
    }

    #[test]
    fn dirichlet_proxy_probabilities_are_candidate_normalized() {
        let params = DirichletProxyParams {
            cell_prior: 16.0,
            group_prior: 20.0,
        };
        let local = [1.0, 3.0, 0.0];
        let group = [6.0, 5.0, 1.0];
        let global = [20.0, 10.0, 5.0];
        let local_total = local.iter().sum();
        let loo_group_total: f64 = group
            .iter()
            .zip(local)
            .map(|(group, local)| f64::max(*group - local, 0.0))
            .sum();
        let global_total: f64 = global.iter().map(|value| value + 1e-9).sum();
        let sum: f64 = local
            .into_iter()
            .zip(group)
            .zip(global)
            .map(|((local, group), global)| {
                packed_dirichlet_proxy_probability(
                    params,
                    true,
                    local,
                    group,
                    global,
                    local_total,
                    loo_group_total,
                    global_total,
                )
            })
            .sum();
        assert!((sum - 1.0).abs() < 1e-12, "candidate probabilities sum to {sum}");
    }

    #[test]
    fn dirichlet_proxy_adapts_pooling_to_cell_evidence_depth() {
        let params = DirichletProxyParams {
            cell_prior: 10.0,
            group_prior: 20.0,
        };
        let global_total = 2.0 + 2e-9;
        let shallow = packed_dirichlet_proxy_probability(
            params,
            false,
            9.0,
            0.0,
            1.0,
            10.0,
            0.0,
            global_total,
        );
        let deep = packed_dirichlet_proxy_probability(
            params,
            false,
            90.0,
            0.0,
            1.0,
            100.0,
            0.0,
            global_total,
        );
        assert!(deep > shallow, "deeper evidence should receive more cell weight");
        assert!((shallow - 0.7).abs() < 1e-9);
        assert!((deep - 95.0 / 110.0).abs() < 1e-9);
    }

    #[test]
    fn depth_hybrid_gate_is_monotone_and_has_locked_midpoint() {
        let scale = 16.0;
        let values = [0.0, 1.0, 4.0, 16.0, 64.0, 1024.0]
            .map(|depth| monotone_depth_gate(depth, scale, 2.0));
        assert_eq!(values[0], 0.0);
        assert_eq!(values[3], 0.5);
        assert!(values.windows(2).all(|pair| pair[0] < pair[1]));
        assert!(values[5] < 1.0 && values[5] > 0.999);
    }

    #[test]
    fn depth_hybrid_probabilities_are_candidate_normalized() {
        let hybrid = DepthHybridParams {
            depth_scale: 16.0,
            depth_power: 2.0,
        };
        let local = [1.0, 3.0, 0.0];
        let group = [6.0, 5.0, 1.0];
        let global = [20.0, 10.0, 5.0];
        let local_total = local.iter().sum();
        let loo_group_total: f64 = group
            .iter()
            .zip(local)
            .map(|(group, local)| f64::max(*group - local, 0.0))
            .sum();
        let global_total: f64 = global.iter().map(|value| value + 1e-9).sum();
        let sum: f64 = local
            .into_iter()
            .zip(group)
            .zip(global)
            .map(|((local, group), global)| {
                packed_depth_hybrid_probability(
                    hybrid,
                    16.0,
                    true,
                    local,
                    group,
                    global,
                    local_total,
                    loo_group_total,
                    global_total,
                )
            })
            .sum();
        assert!((sum - 1.0).abs() < 1e-12, "candidate probabilities sum to {sum}");
    }

    #[test]
    fn depth_hybrid_moves_from_fixed_toward_proxy_with_depth() {
        let convex = ConvexEmParams {
            cell_weight: 0.2,
            group_weight: 0.6,
            group_prior: 80.0,
        };
        let dirichlet = DirichletProxyParams {
            cell_prior: 64.0,
            group_prior: 80.0,
        };
        let hybrid = DepthHybridParams {
            depth_scale: 16.0,
            depth_power: 2.0,
        };
        let args = (true, 8.0, 30.0, 2.0, 10.0, 20.0, 10.0 + 2e-9);
        let fixed = packed_convex_probability(
            convex, args.0, args.1, args.2, args.3, args.4, args.5, args.6,
        );
        let proxy = packed_dirichlet_proxy_probability(
            dirichlet, args.0, args.1, args.2, args.3, args.4, args.5, args.6,
        );
        let shallow = packed_depth_hybrid_probability(
            hybrid, 1.0, args.0, args.1, args.2, args.3, args.4, args.5, args.6,
        );
        let deep = packed_depth_hybrid_probability(
            hybrid, 256.0, args.0, args.1, args.2, args.3, args.4, args.5, args.6,
        );
        assert!((shallow - fixed).abs() < (deep - fixed).abs());
        assert!((deep - proxy).abs() < (shallow - proxy).abs());
    }

    #[test]
    fn paired_metrics_preserve_target_pairing_and_cluster_by_cell() {
        let reference = [
            PackedTargetObservation {
                cell: 0,
                negative_log_loss: 0.3,
                brier: 0.2,
                correct: false,
            },
            PackedTargetObservation {
                cell: 0,
                negative_log_loss: 0.2,
                brier: 0.1,
                correct: true,
            },
            PackedTargetObservation {
                cell: 1,
                negative_log_loss: 0.4,
                brier: 0.3,
                correct: false,
            },
        ];
        let candidate = [
            PackedTargetObservation {
                cell: 0,
                negative_log_loss: 0.2,
                brier: 0.1,
                correct: true,
            },
            PackedTargetObservation {
                cell: 0,
                negative_log_loss: 0.3,
                brier: 0.2,
                correct: true,
            },
            PackedTargetObservation {
                cell: 1,
                negative_log_loss: 0.1,
                brier: 0.2,
                correct: true,
            },
        ];
        let metrics = paired_metrics("candidate", &candidate, "reference", &reference);
        assert_eq!(metrics.n, 3);
        assert_eq!(metrics.cells, 2);
        assert!((metrics.mean_negative_log_loss_difference + 0.1).abs() < 1e-12);
        assert!((metrics.mean_brier_difference + 1.0 / 30.0).abs() < 1e-12);
        assert_eq!(metrics.negative_log_loss_wins, 2);
        assert_eq!(metrics.brier_wins, 2);
        assert!((metrics.top1_percentage_point_difference - 200.0 / 3.0).abs() < 1e-12);
        assert!(metrics.negative_log_loss_clustered_se > 0.0);
        assert!(metrics.brier_clustered_se > 0.0);
    }
}

/// Evaluate EM multimapper recovery with cross-cell sharing. Builds per-`(cell, class)` gene-support
/// vectors, masks a seeded 20% of mixed classes down to their multi-gene evidence (truth is the
/// gene supported by their unique rows), and scores per-cell, pooled, and blended EM against a
/// uniform baseline.
#[allow(clippy::too_many_arguments)]
pub fn em_experiment(
    x: &Extracted,
    anno: &anno::Annotation,
    mask_frac: f64,
    seed: u64,
    alpha: f64,
    cal_out: Option<&mut Vec<EmCalibrationRow>>,
    gene_full: bool,
    solo_strand: anno::assign::SoloStrand,
) -> Option<FxHashMap<(u32, u32), f64>> {
    let gene_full = gene_full.then(|| anno::assign::GeneFullIndex::new(anno));
    let bam2anno: Vec<Option<u32>> = x
        .chrom_names
        .iter()
        .map(|n| anno.chrom_ids.get(n).copied())
        .collect();
    let (rows, dictionary) = (flatten(&x.mols), x.dictionary());
    // Per row: candidate genes + weight, tagged unique(1 gene) / multi(>1). DropRow preserves the
    // historical semantics: an mm alternative on an unannotated chromosome discards the row.
    // SmallVec: candidate lists are 1–2 genes for the overwhelming majority of rows — inline.
    let per_row: Vec<Option<EmRowEvidence>> = rows
        .par_iter()
        .map_init(RowScratch::default, |s, r| {
            let missing = if gene_full.is_some() {
                MmMissing::SkipAlt
            } else {
                MmMissing::DropRow
            };
            row_genes_model(
                r,
                dictionary,
                anno,
                &bam2anno,
                missing,
                solo_strand,
                gene_full.as_ref(),
                s,
            )?;
            if s.genes.is_empty() {
                None
            } else {
                Some((r.cell, r.umi_class, SmallVec::from_slice(&s.genes), r.weight))
            }
        })
        .collect();

    // Class-level support: gene -> (unique weight, multi weight).
    struct Cls {
        support: Vec<(u32, u32, u32)>, // gene, u_w, m_w
    }
    let mut classes: FxHashMap<(u32, u32), Cls> = FxHashMap::default();
    for e in per_row.into_iter().flatten() {
        let (cell, cls, genes, w) = e;
        let uniq = genes.len() == 1;
        let c = classes.entry((cell, cls)).or_insert(Cls { support: Vec::new() });
        for g in genes {
            match c.support.iter_mut().find(|(gg, _, _)| *gg == g) {
                Some(s) => {
                    if uniq {
                        s.1 += w;
                    } else {
                        s.2 += w;
                    }
                }
                None => c.support.push((g, if uniq { w } else { 0 }, if !uniq { w } else { 0 })),
            }
        }
    }

    // Partition: single-gene (π estimators), mixed (labeled truth pool), multi-only (targets).
    // Truth for a mixed class = the gene its unique rows support (unique across genes in
    // practice; classes with unique support for >1 gene are excluded from the eval).
    let mut lcg = seed | 1;
    let mut rng = move || {
        lcg = lcg.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (lcg >> 33) as f64 / (1u64 << 31) as f64
    };
    let mut unique_counts_cell: FxHashMap<(u32, u32), f64> = FxHashMap::default(); // (cell,gene)
    let mut unique_counts_global: FxHashMap<u32, f64> = FxHashMap::default();
    struct Target {
        cell: u32,
        cands: Vec<u32>,
        truth: Option<u32>, // Some = masked eval item
    }
    let mut targets: Vec<Target> = Vec::new();
    let (mut n_single, mut n_mixed, mut n_multi_only, mut n_masked, mut n_truth_lost) =
        (0u64, 0u64, 0u64, 0u64, 0u64);
    for ((cell, _cls), c) in &classes {
        let with_u: Vec<&(u32, u32, u32)> = c.support.iter().filter(|(_, u, _)| *u > 0).collect();
        let all_genes: Vec<u32> = c.support.iter().map(|(g, _, _)| *g).collect();
        if with_u.len() == 1 && all_genes.len() == 1 {
            n_single += 1;
            *unique_counts_cell.entry((*cell, all_genes[0])).or_insert(0.0) += 1.0;
            *unique_counts_global.entry(all_genes[0]).or_insert(0.0) += 1.0;
        } else if with_u.len() == 1 {
            n_mixed += 1;
            let truth = with_u[0].0;
            if mask_frac > 0.0 && rng() < mask_frac {
                // Masked: candidate set = genes with MULTI evidence only (the unique row is
                // hidden). Truth must survive in the candidate set to be recoverable.
                let cands: Vec<u32> =
                    c.support.iter().filter(|(_, _, m)| *m > 0).map(|(g, _, _)| *g).collect();
                n_masked += 1;
                if cands.len() >= 2 && cands.contains(&truth) {
                    targets.push(Target { cell: *cell, cands, truth: Some(truth) });
                } else {
                    n_truth_lost += 1;
                }
            } else {
                // Unmasked mixed classes count as today (best gene = truth) and feed π.
                *unique_counts_cell.entry((*cell, truth)).or_insert(0.0) += 1.0;
                *unique_counts_global.entry(truth).or_insert(0.0) += 1.0;
            }
        } else if with_u.is_empty() && all_genes.len() >= 2 {
            n_multi_only += 1;
            targets.push(Target { cell: *cell, cands: all_genes, truth: None });
        }
        // with_u >= 2: unique evidence for two genes — contradictory, excluded (rare).
    }
    println!(
        "classes: single {n_single}, mixed {n_mixed} (masked {n_masked}, truth-lost {n_truth_lost}), multi-only {n_multi_only}, eval targets {}",
        targets.iter().filter(|t| t.truth.is_some()).count()
    );

    // EM per mode. Responsibilities over candidates from π scope; 10 iterations updating the
    // scope's π with assigned mass.
    //
    // Blend-mode normalizer, hoisted: the old code recomputed
    // `unique_counts_global.values().sum()` inside the per-target per-gene closure —
    // O(targets × candidates × genes) map traversals per iteration, which dominated EM wall time
    // on an approximately 100-million-molecule benchmark archive.
    // The map is never mutated after construction and FxHashMap iteration is deterministic, so
    // this single sum is bit-identical to every one of the sums it replaces.
    let total_unique_global: f64 = unique_counts_global.values().sum();
    let modes: Vec<(&str, u8)> = vec![("uniform", 0), ("cell", 1), ("pooled", 2), ("blend", 3)];
    let mut cal_rows: Vec<(String, [[u64; 2]; 10], f64, u64)> = Vec::new();
    for (name, mode) in modes {
        let mut pi_cell = unique_counts_cell.clone();
        let mut pi_global = unique_counts_global.clone();
        let mut resp: Vec<Vec<f64>> = targets
            .iter()
            .map(|t| vec![1.0 / t.cands.len() as f64; t.cands.len()])
            .collect();
        let iters = if mode == 0 { 1 } else { 10 };
        for _ in 0..iters {
            if mode != 0 {
                // E-step: each target's responsibilities depend only on the fixed π maps, so
                // targets parallelize with bit-identical results (per-target sums keep their
                // serial order; nothing accumulates across targets here). Written in place —
                // the collect-into-fresh-Vec version was ~35% of EM wall in malloc/free.
                targets.par_iter().zip(resp.par_iter_mut()).for_each(|(t, r)| {
                    for (v, g) in r.iter_mut().zip(t.cands.iter()) {
                        *v = match mode {
                            1 => pi_cell.get(&(t.cell, *g)).copied().unwrap_or(0.0) + 1e-9,
                            2 => pi_global.get(g).copied().unwrap_or(0.0) + 1e-9,
                            _ => {
                                pi_cell.get(&(t.cell, *g)).copied().unwrap_or(0.0)
                                    + alpha
                                        * (pi_global.get(g).copied().unwrap_or(0.0)
                                            / total_unique_global)
                                    + 1e-9
                            }
                        };
                    }
                    let s: f64 = r.iter().sum();
                    for v in r.iter_mut() {
                        *v /= s;
                    }
                });
                // M-step: rebuild π = unique base + assigned mass (clone_from reuses the tables).
                pi_cell.clone_from(&unique_counts_cell);
                pi_global.clone_from(&unique_counts_global);
                for (t, r) in targets.iter().zip(resp.iter()) {
                    for (g, v) in t.cands.iter().zip(r.iter()) {
                        *pi_cell.entry((t.cell, *g)).or_insert(0.0) += v;
                        *pi_global.entry(*g).or_insert(0.0) += v;
                    }
                }
            }
        }
        // Score the masked targets, with a calibration curve: does max-responsibility r mean
        // "correct with probability r"?
        let (mut top1, mut expacc, mut n) = (0u64, 0.0f64, 0u64);
        let mut cal = [[0u64; 2]; 10]; // decile of max-r -> [n, n_correct]
        for (t, r) in targets.iter().zip(resp.iter()) {
            let Some(truth) = t.truth else { continue };
            n += 1;
            let ti = t.cands.iter().position(|g| *g == truth).unwrap();
            expacc += r[ti];
            let argmax = r
                .iter()
                .enumerate()
                .max_by(|a, b| a.1.partial_cmp(b.1).unwrap())
                .map(|(i, _)| i)
                .unwrap();
            let correct = argmax == ti;
            top1 += correct as u64;
            let mx = r[argmax];
            let b2 = ((mx * 10.0) as usize).min(9);
            cal[b2][0] += 1;
            cal[b2][1] += correct as u64;
        }
        println!(
            "mode {name:8}: top-1 {:.1}%  expected-accuracy {:.1}%  (n={n})",
            100.0 * top1 as f64 / n.max(1) as f64,
            100.0 * expacc / n.max(1) as f64
        );
        if n > 0 {
            cal_rows.push((name.to_string(), cal, top1 as f64 / n as f64, n));
        }
        if mode == 2 {
            print!("  calibration (max-r decile: empirical accuracy | n): ");
            for (i, [cn, cc]) in cal.iter().enumerate() {
                if *cn > 0 {
                    print!("{:.1}-: {:.0}%|{} ", i as f64 / 10.0, 100.0 * *cc as f64 / *cn as f64, cn);
                }
            }
            println!();
        }
    }
    if let Some(out) = cal_out {
        *out = cal_rows;
    }
    // EM-2 (mask = 0): matrix impact with the winning (pooled) mode over the real multi-only
    // pool — recovered mass, its confidence profile, and where it lands.
    if mask_frac == 0.0 {
        let mut pi_global = unique_counts_global.clone();
        let mut resp: Vec<Vec<f64>> = targets
            .iter()
            .map(|t| vec![1.0 / t.cands.len() as f64; t.cands.len()])
            .collect();
        for _ in 0..10 {
            // Parallel in-place E-step, same bit-identical argument as above.
            targets.par_iter().zip(resp.par_iter_mut()).for_each(|(t, r)| {
                for (v, g) in r.iter_mut().zip(t.cands.iter()) {
                    *v = pi_global.get(g).copied().unwrap_or(0.0) + 1e-9;
                }
                let s: f64 = r.iter().sum();
                for v in r.iter_mut() {
                    *v /= s;
                }
            });
            pi_global.clone_from(&unique_counts_global);
            for (t, r) in targets.iter().zip(resp.iter()) {
                for (g, v) in t.cands.iter().zip(r.iter()) {
                    *pi_global.entry(*g).or_insert(0.0) += v;
                }
            }
        }
        let counted_today = n_single + n_mixed;
        let mut confident = 0u64;
        let mut gene_gain: FxHashMap<u32, f64> = FxHashMap::default();
        for (t, r) in targets.iter().zip(resp.iter()) {
            let mx = r.iter().cloned().fold(0.0f64, f64::max);
            confident += (mx > 0.8) as u64;
            for (g, v) in t.cands.iter().zip(r.iter()) {
                *gene_gain.entry(*g).or_insert(0.0) += v;
            }
        }
        let mut top: Vec<(u32, f64)> = gene_gain.into_iter().collect();
        top.sort_unstable_by(|a, b| b.1.partial_cmp(&a.1).unwrap());
        println!(
            "EM-2: recovered {} multi-only classes (+{:.2}% of {} counted); {:.1}% assigned with r > 0.8",
            targets.len(),
            100.0 * targets.len() as f64 / counted_today as f64,
            counted_today,
            100.0 * confident as f64 / targets.len().max(1) as f64
        );
        for (g, m) in top.iter().take(15) {
            println!("  +{:8.0}  {}", m, anno.gene_names[*g as usize]);
        }
        // Per-(cell, gene) fractional recovered mass, for the additive matrix layer.
        let mut recovered: FxHashMap<(u32, u32), f64> = FxHashMap::default();
        for (t, r) in targets.iter().zip(resp.iter()) {
            for (g, v) in t.cands.iter().zip(r.iter()) {
                if *v > 1e-6 {
                    *recovered.entry((t.cell, *g)).or_insert(0.0) += v;
                }
            }
        }
        return Some(recovered);
    }
    None
}

/// Reconstruct a placement from (chrom, pos, strand, shape), reusing the buffers of `p`. Junctions
/// are the gaps between the shape's blocks; they were never stored separately.
pub fn placement_from_parts_into(
    p: &mut Placement,
    chrom: u32,
    pos: u32,
    strand_rev: bool,
    shape: &Shape,
    nh: u16,
) {
    p.chrom = chrom;
    p.strand = if strand_rev { Strand::Reverse } else { Strand::Forward };
    p.nh = nh;
    p.blocks.clear();
    p.junctions.clear();
    for &(off, len) in &shape.blocks {
        p.blocks.push(Block { start: pos + off, end: pos + off + len });
    }
    for w in shape.blocks.windows(2) {
        p.junctions.push(Junction { donor: pos + w[0].0 + w[0].1, acceptor: pos + w[1].0 });
    }
}

/// Per-worker scratch for the row classifiers (one per rayon split via `map_init`): placement
/// geometry, the transcript-overlap buffer and the gene accumulators are reused across rows
/// instead of allocated per row — this churn was the assignment stage's dominant cost.
pub struct RowScratch {
    place: Placement,
    txbuf: Vec<u32>,
    genes: Vec<u32>,
    alt_genes: Vec<u32>,
    /// (chrom, pos, shape, pattern, strand_rev) of the previous row: those five fields fully
    /// determine the gene set, and rows arrive position-clustered (UMIs pile up at hot loci), so
    /// a one-entry memo skips the whole classification for exact repeats.
    last_key: Option<(u32, u32, u32, u32, bool)>,
    last_none: bool,
}

impl Default for RowScratch {
    fn default() -> RowScratch {
        RowScratch {
            place: Placement {
                chrom: 0,
                strand: Strand::Forward,
                blocks: Vec::new(),
                junctions: Vec::new(),
                nm: 0,
                score: 0,
                nh: 1,
                clip: (0, 0),
            },
            txbuf: Vec::new(),
            genes: Vec::new(),
            alt_genes: Vec::new(),
            last_key: None,
            last_none: false,
        }
    }
}

/// How a multimapper alternative on a chromosome absent from the annotation is treated: `SkipAlt`
/// drops just that alternative (replay/canon/audit/EM-0 semantics); `DropRow` discards the whole
/// row (`em_experiment`'s historical semantics, preserved exactly).
#[derive(Clone, Copy, PartialEq, Eq)]
enum MmMissing {
    SkipAlt,
    DropRow,
}

/// Candidate genes for one row, into `s.genes` — same gene order as the old allocating code.
/// Returns `None` exactly when the old code early-returned before inspecting genes: a unique row
/// on an unannotated chromosome, or (with `DropRow`) any mm alternative on one.
fn row_genes_stranded(
    r: &Row,
    x: Dictionary<'_>,
    anno: &anno::Annotation,
    bam2anno: &[Option<u32>],
    mm_missing: MmMissing,
    solo_strand: anno::assign::SoloStrand,
    s: &mut RowScratch,
) -> Option<()> {
    row_genes_model(r, x, anno, bam2anno, mm_missing, solo_strand, None, s)
}

#[allow(clippy::too_many_arguments)]
fn row_genes_model(
    r: &Row,
    x: Dictionary<'_>,
    anno: &anno::Annotation,
    bam2anno: &[Option<u32>],
    mm_missing: MmMissing,
    solo_strand: anno::assign::SoloStrand,
    gene_full: Option<&anno::assign::GeneFullIndex>,
    s: &mut RowScratch,
) -> Option<()> {
    // One-entry memo: same placement key → same genes (s.genes still holds them). Annotation,
    // counting model, strand policy and missing-contig policy are fixed for each scratch's pass.
    let key = (r.chrom, r.pos, r.shape, r.pattern, r.strand_rev);
    if s.last_key == Some(key) {
        return if s.last_none { None } else { Some(()) };
    }
    s.last_key = Some(key);
    s.last_none = true; // corrected on the success path below
    s.genes.clear();
    if r.pattern == u32::MAX {
        let ac = (*bam2anno.get(r.chrom as usize)?)?;
        if let Some(index) = gene_full {
            index.genes_for_blocks_into(
                ac,
                r.strand_rev,
                solo_strand,
                x.shapes[r.shape as usize]
                    .blocks
                    .iter()
                    .map(|&(off, len)| (r.pos + off, r.pos + off + len)),
                &mut s.genes,
            );
        } else {
            placement_from_parts_into(
                &mut s.place,
                r.chrom,
                r.pos,
                r.strand_rev,
                &x.shapes[r.shape as usize],
                1,
            );
            anno::assign::concordant_genes_stranded_into(
                &s.place, anno, ac, solo_strand, &mut s.txbuf, &mut s.genes,
            );
        }
    } else {
        for alt in &x.patterns[r.pattern as usize] {
            let ac = match bam2anno.get(alt.chrom as usize).copied().flatten() {
                Some(ac) => ac,
                None => match mm_missing {
                    MmMissing::SkipAlt => continue,
                    MmMissing::DropRow => return None,
                },
            };
            let apos = (r.pos as i64 + alt.offset) as u32;
            let arev = r.strand_rev != alt.strand_flip;
            let shape_id = if alt.shape == SAME_SHAPE {
                r.shape
            } else {
                alt.shape
            };
            if let Some(index) = gene_full {
                index.genes_for_blocks_into(
                    ac,
                    arev,
                    solo_strand,
                    x.shapes[shape_id as usize]
                        .blocks
                        .iter()
                        .map(|&(off, len)| (apos + off, apos + off + len)),
                    &mut s.alt_genes,
                );
            } else {
                placement_from_parts_into(
                    &mut s.place,
                    alt.chrom,
                    apos,
                    arev,
                    &x.shapes[shape_id as usize],
                    2,
                );
                anno::assign::concordant_genes_stranded_into(
                    &s.place, anno, ac, solo_strand, &mut s.txbuf, &mut s.alt_genes,
                );
            }
            for &g in &s.alt_genes {
                if !s.genes.contains(&g) {
                    s.genes.push(g);
                }
            }
        }
    }
    s.last_none = false;
    Some(())
}

pub(crate) fn bam_programs(header: &noodles_sam::Header) -> Result<Vec<BamProgram>> {
    use noodles_sam::header::record::value::map::program::tag;

    fn text(value: Option<&[u8]>, field: &str, id: &[u8]) -> Result<Option<String>> {
        value
            .map(|value| {
                String::from_utf8(value.to_vec()).with_context(|| {
                    format!(
                        "BAM @PG {} for program {} is not valid UTF-8",
                        field,
                        String::from_utf8_lossy(id)
                    )
                })
            })
            .transpose()
    }

    header
        .programs()
        .as_ref()
        .iter()
        .map(|(id, program)| {
            let id_text =
                String::from_utf8(id.to_vec()).context("BAM @PG ID is not valid UTF-8")?;
            Ok(BamProgram {
                status: ProvenanceStatus::VerifiedBamHeader,
                id: id_text,
                name: text(
                    program.other_fields().get(&tag::NAME).map(AsRef::as_ref),
                    "PN",
                    id.as_ref(),
                )?,
                version: text(
                    program.other_fields().get(&tag::VERSION).map(AsRef::as_ref),
                    "VN",
                    id.as_ref(),
                )?,
                command_line: text(
                    program
                        .other_fields()
                        .get(&tag::COMMAND_LINE)
                        .map(AsRef::as_ref),
                    "CL",
                    id.as_ref(),
                )?,
                previous_program_id: text(
                    program
                        .other_fields()
                        .get(&tag::PREVIOUS_PROGRAM_ID)
                        .map(AsRef::as_ref),
                    "PP",
                    id.as_ref(),
                )?,
            })
        })
        .collect()
}

/// Parse a snapshotted external cell-barcode scope without allowing the variable-width packed
/// nucleotide representation to alias a short value to a 16 bp barcode. The legacy non-reporting
/// extraction path intentionally retains `load_whitelist` behavior.
pub(crate) fn parse_whitelist_text_strict(whitelist_text: &str) -> Result<FxHashSet<u32>> {
    let mut wl = FxHashSet::default();
    for (line_no, line) in whitelist_text.lines().enumerate() {
        let barcode = line.trim();
        if barcode.is_empty() {
            continue;
        }
        if barcode.len() != 16 {
            bail!(
                "whitelist line {}: barcode must contain exactly 16 A/C/G/T bases",
                line_no + 1
            );
        }
        let packed = umi::pack(barcode.as_bytes()).with_context(|| {
            format!(
                "whitelist line {}: barcode must contain exactly 16 A/C/G/T bases",
                line_no + 1
            )
        })?;
        wl.insert(packed);
    }
    Ok(wl)
}

#[cfg(test)]
mod strict_whitelist_tests {
    use super::parse_whitelist_text_strict;

    #[test]
    fn short_barcode_cannot_alias_a_sixteen_base_whitelist_entry() {
        let short = parse_whitelist_text_strict("A\n").unwrap_err();
        assert!(short
            .to_string()
            .contains("barcode must contain exactly 16 A/C/G/T bases"));

        let parsed = parse_whitelist_text_strict("AAAAAAAAAAAAAAAA\n").unwrap();
        assert_eq!(parsed.len(), 1);
    }
}

pub(crate) fn is_valid_bam_tag_cb(s: &[u8], reject_n_cb: bool) -> bool {
    if s.is_empty() || s == b"-" {
        return false;
    }
    if s.split(|&c| c == b'_').any(|seg| seg.is_empty() || seg == b"-") {
        return false;
    }
    if reject_n_cb && s.iter().any(|&c| c == b'N' || c == b'n') {
        return false;
    }
    std::str::from_utf8(s).is_ok()
}

/// Put parts one after the other. Copying them in parallel saves waiting for fresh memory.
pub(crate) fn concat<T: Copy + Default + Send + Sync>(parts: Vec<Vec<T>>) -> Vec<T> {
    let mut all = vec![T::default(); parts.iter().map(Vec::len).sum()];
    let mut rest = all.as_mut_slice();
    let mut places = Vec::with_capacity(parts.len());
    for part in parts {
        let (place, after) = rest.split_at_mut(part.len());
        places.push((place, part));
        rest = after;
    }
    places.into_par_iter().for_each(|(place, part)| place.copy_from_slice(&part));
    all
}

pub(crate) type ReplayTuple = (u32, u32, u32, u32); // (cell, class, gene, weight)
pub(crate) const REPLAY_SHARDS: usize = 256;

/// Threads share the records of larger chunks, which older archives have.
pub(crate) const TASK_RECORDS: usize = 1 << 18;

/// Assignment counts over all consumed input, not restricted to called nuclei.
/// A molecule record can contain several representative rows, and a UMI class
/// can occur in several records. None of these units is a collapsed UMI.
#[derive(Clone, Copy, Debug, Default, serde::Serialize, PartialEq, Eq)]
pub(crate) struct AssignmentStats {
    pub molecule_records: u64,
    pub assigned_molecule_records: u64,
    pub representative_rows: u64,
    pub assigned_representative_rows: u64,
    pub umi_classes: u64,
    pub assigned_umi_classes: u64,
}

impl AssignmentStats {
    fn add(&mut self, other: Self) {
        self.molecule_records += other.molecule_records;
        self.assigned_molecule_records += other.assigned_molecule_records;
        self.representative_rows += other.representative_rows;
        self.assigned_representative_rows += other.assigned_representative_rows;
    }
}

/// UMIs of every cell and gene that has any, what happened on the way there, and the sum of the
/// counts.
pub(crate) type ReplayCounts = (Vec<((u32, u32), u32)>, AssignmentStats, u64);

/// What happened to some records, and the reads of theirs that count, by shard.
pub(crate) type Assigned = (AssignmentStats, Vec<Vec<ReplayTuple>>);

/// What happens to UMIs that a cell has in several genes, and how UMIs are corrected.
#[derive(
    Clone, Copy, Debug, Default, PartialEq, Eq, clap::ValueEnum, serde::Deserialize, serde::Serialize,
)]
#[serde(rename_all = "kebab-case")]
pub enum UmiFilter {
    /// Count exactly as STARsolo does with `--soloUMIfiltering MultiGeneUMI_CR` and
    /// `--soloUMIdedup 1MM_CR`: merge neighbouring UMIs of a gene first, one step only, and then
    /// discard UMIs that have equally many reads in several genes.
    #[default]
    Starsolo,
    /// The rule of Gravlax 0.2. Count a UMI for the gene with the most reads, the first one in the
    /// annotation if several have equally many. Then merge neighbouring UMIs of a gene, along
    /// chains of neighbours.
    BestGene,
}

impl UmiFilter {
    /// As on the command line.
    pub fn name(self) -> &'static str {
        match self {
            Self::BestGene => "best-gene",
            Self::Starsolo => "starsolo",
        }
    }

    /// Give the reads of a chain to the genes of the ones that were retained.
    pub(crate) fn divide(
        self,
        genes: &[Option<u32>],
        reads: u32,
        mut count: impl FnMut(Option<u32>, u32),
    ) {
        match (self, genes) {
            // The reads between two extremes most likely belong to the gene of both, or else to
            // either of them.
            (Self::Starsolo, &[first, second]) if first == second => count(first, reads),
            (Self::Starsolo, &[first, second]) => {
                count(first, reads.div_ceil(2));
                count(second, reads / 2);
            }
            _ => genes.iter().for_each(|&gene| count(gene, reads)),
        }
    }

    /// What decides between neighbouring UMIs with equally many reads, as far as `x` tells.
    fn sequence_order(self, x: &Extracted) -> Result<Option<SequenceOrder<'_>>> {
        match (self, &x.umi_hybrid) {
            (Self::Starsolo, Some(hybrid)) => hybrid.sequence_order(),
            _ => Ok(None),
        }
    }

    /// Whether the reads of a UMI class do not count at all. STARsolo discards UMIs that repeat
    /// one base when it reads them.
    pub(crate) fn ignores(self, x: &Extracted, class: u32) -> bool {
        self == Self::Starsolo
            && x.umi_hybrid.as_ref().is_some_and(|umis| umis.is_homopolymer(class))
    }
}

/// Counts the UMIs of records that come in parts. Only the genes of their reads are kept, and UMIs
/// are counted when all records are in, so it does not matter how the records are divided.
pub(crate) struct ReplayRowsAccumulator<'a> {
    /// Chromosome names and UMI evidence. Records bring their own dictionaries.
    x: &'a Extracted,
    bam2anno: Vec<Option<u32>>,
    lookup: GeneLookup<'a>,
    /// Cells are spread over the shards by their number. Every part of the records adds a piece.
    shards: Vec<Vec<Vec<ReplayTuple>>>,
    stats: AssignmentStats,
    umi_filter: UmiFilter,
}

impl<'a> ReplayRowsAccumulator<'a> {
    #[cfg(test)]
    pub(crate) fn with_strand(
        x: &'a Extracted,
        anno: &'a anno::Annotation,
        solo_strand: anno::assign::SoloStrand,
    ) -> Self {
        Self::with_model(x, anno, solo_strand, false)
    }

    pub(crate) fn with_model(
        x: &'a Extracted,
        anno: &'a anno::Annotation,
        solo_strand: anno::assign::SoloStrand,
        gene_full: bool,
    ) -> Self {
        let bam2anno: Vec<Option<u32>> = x
            .chrom_names
            .iter()
            .map(|n| anno.chrom_ids.get(n).copied())
            .collect();
        Self {
            x,
            bam2anno,
            lookup: GeneLookup::new(anno, solo_strand, gene_full),
            shards: (0..REPLAY_SHARDS).map(|_| Vec::new()).collect(),
            stats: AssignmentStats::default(),
            umi_filter: UmiFilter::default(),
        }
    }

    pub(crate) fn with_umi_filter(self, umi_filter: UmiFilter) -> Self {
        Self { umi_filter, ..self }
    }

    /// The gene that a read counts for: the only one that it is compatible with.
    pub(crate) fn gene(&self, r: &Row, x: Dictionary<'_>, s: &mut GeneScratch) -> Option<u32> {
        // Alternatives on chromosomes that the annotation does not have are left out.
        let mut genes_at = |chrom: u32, pos, reverse, shape: u32| {
            let Some(&Some(chrom)) = self.bam2anno.get(chrom as usize) else { return Genes::None };
            self.lookup.genes(LookupRead { chrom, pos, reverse, shape: &x.shapes[shape as usize] }, s)
        };
        if r.pattern == u32::MAX {
            return genes_at(r.chrom, r.pos, r.strand_rev, r.shape).only();
        }
        let mut genes = Genes::None;
        for alt in &x.patterns[r.pattern as usize] {
            let pos = (i64::from(r.pos) + alt.offset) as u32;
            let shape = if alt.shape == SAME_SHAPE { r.shape } else { alt.shape };
            genes = genes.union(genes_at(alt.chrom, pos, r.strand_rev != alt.strand_flip, shape));
            if genes == Genes::Many {
                break;
            }
        }
        genes.only()
    }

    /// See [`UmiFilter::ignores`].
    pub(crate) fn ignores(&self, class: u32) -> bool {
        self.umi_filter.ignores(self.x, class)
    }

    /// Find the genes of the reads of some records.
    pub(crate) fn assign(&self, mols: &[MolRec], x: Dictionary<'_>) -> Vec<Assigned> {
        mols.par_chunks(TASK_RECORDS)
            .map_init(GeneScratch::default, |s, part| self.classify(part, x, s))
            .collect()
    }

    pub(crate) fn classify(
        &self,
        mols: &[MolRec],
        x: Dictionary<'_>,
        s: &mut GeneScratch,
    ) -> Assigned {
        let mut shards: Vec<Vec<ReplayTuple>> = (0..REPLAY_SHARDS).map(|_| Vec::new()).collect();
        let mut stats = AssignmentStats::default();
        s.clear();
        for m in mols {
            stats.molecule_records += 1;
            let mut assigned = false;
            let shard = &mut shards[m.cell as usize % REPLAY_SHARDS];
            let ignored = self.ignores(m.umi_class);
            let mut gene_of = |r: Row| {
                stats.representative_rows += 1;
                let gene = self.gene(&r, x, s)?;
                stats.assigned_representative_rows += 1;
                assigned = true;
                Some(gene)
            };
            let mut count = |gene: Option<u32>, reads: u32| {
                if let Some(gene) = gene.filter(|_| reads > 0 && !ignored) {
                    shard.push((m.cell, m.umi_class, gene, reads));
                }
            };
            for ch in &m.chains {
                let genes: SmallVec<[Option<u32>; 2]> = ch
                    .reps
                    .iter()
                    .map(|&(pos, shape)| {
                        gene_of(Row {
                            cell: m.cell,
                            umi_class: m.umi_class,
                            chrom: m.chrom,
                            pos,
                            strand_rev: m.strand_rev,
                            shape,
                            weight: ch.weight,
                            pattern: u32::MAX,
                        })
                    })
                    .collect();
                self.umi_filter.divide(&genes, ch.weight, &mut count);
            }
            for &(pos, shape, pattern, weight) in &m.mms {
                let gene = gene_of(Row {
                    cell: m.cell,
                    umi_class: m.umi_class,
                    chrom: m.chrom,
                    pos,
                    strand_rev: m.strand_rev,
                    shape,
                    weight,
                    pattern,
                });
                count(gene, weight);
            }
            stats.assigned_molecule_records += u64::from(assigned);
        }
        shards.iter_mut().for_each(Vec::shrink_to_fit);
        (stats, shards)
    }

    /// Take in what [`Self::assign`] returned.
    pub(crate) fn append(&mut self, (stats, pieces): Assigned) {
        self.stats.add(stats);
        for (shard, piece) in self.shards.iter_mut().zip(pieces) {
            shard.push(piece);
        }
    }

    pub(crate) fn add(&mut self, mols: &[MolRec], x: Dictionary<'_>) {
        let parts = self.assign(mols, x);
        parts.into_iter().for_each(|part| self.append(part));
    }

    #[cfg(test)]
    pub(crate) fn finish(self) -> (FxHashMap<(u32, u32), u32>, u64, u64) {
        let (counts, stats, total) = self.finish_with_stats().unwrap();
        (counts.into_iter().collect(), stats.assigned_representative_rows, total)
    }

    pub(crate) fn finish_with_stats(self) -> Result<ReplayCounts> {
        let links = UmiLinks::new(self.x);
        let sequences = self.umi_filter.sequence_order(self.x)?;
        let Self { x, shards, mut stats, umi_filter, .. } = self;
        let counted_shards: Vec<_> = shards
            .into_par_iter()
            .map(|pieces| {
                let shard = pieces.concat();
                drop(pieces);
                let mut out: Vec<((u32, u32), u32)> = Vec::new();
                let kept = match umi_filter {
                    UmiFilter::BestGene => collapse_shard(shard, &links, |group| {
                        out.push(((group.cell, group.gene), group.umis));
                    }),
                    UmiFilter::Starsolo => {
                        let count = |cell, gene, umis| out.push(((cell, gene), umis));
                        count_like_starsolo(shard, &links, sequences.as_ref(), count, |_| {})
                    }
                };
                (out, kept)
            })
            .collect();

        stats.umi_classes = u64::from(x.n_classes);
        stats.assigned_umi_classes = counted_shards.iter().map(|(_, n)| *n).sum();
        let counts = concat(counted_shards.into_iter().map(|(rows, _)| rows).collect());
        let total = counts.iter().map(|(_, n)| u64::from(*n)).sum();
        Ok((counts, stats, total))
    }

    /// The UMI corrections behind the counts, by shard, as far as they change anything.
    pub(crate) fn finish_corrections(self) -> Result<Vec<Vec<Correction>>> {
        let links = UmiLinks::new(self.x);
        let umi_filter = self.umi_filter;
        let sequences = umi_filter.sequence_order(self.x)?;
        let of_shard = |pieces: Vec<Vec<ReplayTuple>>| {
            let shard = pieces.concat();
            drop(pieces);
            let mut out = Vec::new();
            match umi_filter {
                UmiFilter::BestGene => collapse_shard(shard, &links, |group| {
                    for (own, &to) in group.classes.iter().zip(group.canonical) {
                        let to = group.classes[to as usize].0;
                        if to != own.0 {
                            out.push(((own.0, None), Some(to)));
                        }
                    }
                }),
                UmiFilter::Starsolo => {
                    let changes = |reads: GeneReads| {
                        let to = reads.counted.then_some(reads.to);
                        if to != Some(reads.class) {
                            out.push(((reads.class, Some(reads.gene)), to));
                        }
                    };
                    count_like_starsolo(shard, &links, sequences.as_ref(), |_, _, _| {}, changes)
                }
            };
            out
        };
        Ok(self.shards.into_par_iter().map(of_shard).collect())
    }
}

/// The reads of a UMI class, all of them or those of one gene, and the class that they are counted
/// as. `None` if they are not counted.
pub(crate) type Correction = ((u32, Option<u32>), Option<u32>);

/// What a counting rule does with the reads that a UMI class has in one gene.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct GeneReads {
    pub class: u32,
    pub gene: u32,
    pub reads: u32,
    /// The class that the reads are moved to, or `class` if they stay.
    pub to: u32,
    /// Whether `to` counts for the gene.
    pub counted: bool,
}

/// UMIs of every cell and gene that has any.
type GeneCounts = Vec<((u32, u32), u32)>;

/// Count UMIs like [`ReplayRowsAccumulator`], and tell what becomes of the reads of every class
/// and gene.
pub(crate) fn count_and_trace(
    x: &Extracted,
    rule: UmiFilter,
    rows: Vec<ReplayTuple>,
) -> Result<(GeneCounts, Vec<GeneReads>)> {
    let links = UmiLinks::new(x);
    let sequences = rule.sequence_order(x)?;
    let mut shards: Vec<Vec<ReplayTuple>> = (0..REPLAY_SHARDS).map(|_| Vec::new()).collect();
    for row in rows {
        shards[row.0 as usize % REPLAY_SHARDS].push(row);
    }
    let parts: Vec<_> = shards
        .into_par_iter()
        .map(|mut shard| {
            let (mut counts, mut trace) = (Vec::new(), Vec::new());
            let lost = |&(_, class, gene, reads): &ReplayTuple| {
                GeneReads { class, gene, reads, to: class, counted: false }
            };
            sum_reads(&mut shard);
            match rule {
                UmiFilter::BestGene => {
                    // The gene that a class is counted for.
                    let mut chosen = Vec::new();
                    collapse_shard(shard.clone(), &links, |group| {
                        counts.push(((group.cell, group.gene), group.umis));
                        for (&(class, reads), &to) in group.classes.iter().zip(group.canonical) {
                            let (gene, to) = (group.gene, group.classes[to as usize].0);
                            chosen.push(GeneReads { class, gene, reads, to, counted: true });
                        }
                    });
                    chosen.sort_unstable();
                    trace.extend(shard.iter().filter_map(|row| {
                        let at = chosen.binary_search_by_key(&row.1, |r| r.class).ok()?;
                        (chosen[at].gene != row.2).then(|| lost(row))
                    }));
                    trace.append(&mut chosen);
                }
                UmiFilter::Starsolo => {
                    shard.retain(|row| {
                        let ignored = rule.ignores(x, row.1);
                        trace.extend(ignored.then(|| lost(row)));
                        !ignored
                    });
                    let count = |cell, gene, umis| counts.push(((cell, gene), umis));
                    let sequences = sequences.as_ref();
                    count_like_starsolo(shard, &links, sequences, count, |r| trace.push(r));
                }
            }
            (counts, trace)
        })
        .collect();
    let (counts, trace): (Vec<_>, Vec<_>) = parts.into_iter().unzip();
    Ok((counts.concat(), trace.concat()))
}

/// Sort rows by cell, class, and gene, and add up the reads of equal ones.
fn sum_reads(rows: &mut Vec<ReplayTuple>) {
    rows.sort_unstable();
    rows.dedup_by(|next, first| {
        let same = (next.0, next.1, next.2) == (first.0, first.1, first.2);
        if same {
            first.3 += next.3;
        }
        same
    });
}

/// Which UMI classes are one sequencing error apart.
enum UmiLinks<'a> {
    Hybrid(&'a crate::umicodec::HybridUmiStore),
    /// The neighbours of class `c` are `neighbours[offsets[c]..offsets[c + 1]]`.
    Edges { offsets: Vec<u32>, neighbours: Vec<u32> },
}

/// Per-thread buffers of [`UmiLinks::targets`].
#[derive(Default)]
struct CollapseScratch {
    /// Class and rank of the members of a group, by class.
    ranks: Vec<(u32, u32)>,
    targets: Vec<u32>,
    hybrid: crate::umicodec::HybridCollapseScratch,
}

impl<'a> UmiLinks<'a> {
    fn new(x: &'a Extracted) -> Self {
        if let Some(hybrid) = &x.umi_hybrid {
            return Self::Hybrid(hybrid);
        }
        let n = x.n_classes as usize;
        let mut offsets = vec![0u32; n + 1];
        for (a, b) in &x.edges {
            offsets[*a as usize + 1] += 1;
            offsets[*b as usize + 1] += 1;
        }
        for i in 0..n {
            offsets[i + 1] += offsets[i];
        }
        let mut next = offsets[..n].to_vec();
        let mut neighbours = vec![0u32; offsets[n] as usize];
        // Only the lowest rank among the neighbours is used, so their order does not matter.
        for &(a, b) in &x.edges {
            for (from, to) in [(a, b), (b, a)] {
                neighbours[next[from as usize] as usize] = to;
                next[from as usize] += 1;
            }
        }
        Self::Edges { offsets, neighbours }
    }

    /// Find the class that each class of one (cell, gene) is corrected to: its neighbour with the
    /// most reads. Classes come by decreasing read count and are named by their rank; those that
    /// stay as they are name themselves.
    fn targets<'s>(
        &self,
        cell: u32,
        classes: &[(u32, u32)],
        scratch: &'s mut CollapseScratch,
    ) -> &'s mut [u32] {
        let (offsets, neighbours) = match self {
            Self::Hybrid(hybrid) => {
                hybrid.targets(cell, classes, &mut scratch.hybrid);
                return &mut scratch.hybrid.targets;
            }
            Self::Edges { offsets, neighbours } => (offsets, neighbours),
        };
        let CollapseScratch { ranks, targets, .. } = scratch;
        ranks.clear();
        ranks.extend(classes.iter().map(|(class, _)| *class).zip(0..));
        ranks.sort_unstable();
        targets.clear();
        targets.extend(classes.iter().zip(0..).map(|((class, _), rank)| {
            let range = offsets[*class as usize] as usize..offsets[*class as usize + 1] as usize;
            neighbours[range]
                .iter()
                .filter_map(|n| ranks.binary_search_by_key(n, |(class, _)| *class).ok())
                .map(|at| ranks[at].1)
                .fold(rank, u32::min)
        }));
        targets
    }
}

/// The UMI classes counted for one gene in one cell.
struct GeneGroup<'a> {
    cell: u32,
    gene: u32,
    /// Class and read count, by decreasing read count and then class.
    classes: &'a [(u32, u32)],
    /// Per class, the rank of the class it counts as.
    canonical: &'a [u32],
    umis: u32,
}

/// Collapse the UMIs of the cells in one shard. Returns the number of classes counted.
fn collapse_shard(
    mut shard: Vec<ReplayTuple>,
    links: &UmiLinks<'_>,
    mut each: impl FnMut(GeneGroup<'_>),
) -> u64 {
    // Sorting groups (cell, class) runs with genes as sub-runs; weight sums, the MultiGeneUMI_CR
    // best-gene choice and the per-(cell, gene) collapse all read off contiguous slices.
    shard.sort_unstable();
    // Per (cell, class): best gene by (weight total, Reverse(gene)); that class then counts only
    // toward its best gene, carrying that gene's weight total.
    let mut kept: Vec<(u32, u32, u32, u32)> = Vec::with_capacity(shard.len()); // (cell, gene, cls, n)
    for class in shard.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)) {
        let mut best: Option<(u32, u32)> = None;
        for gene in class.chunk_by(|a, b| a.2 == b.2) {
            let weight = gene.iter().map(|row| row.3).sum();
            if best.is_none_or(|(_, most)| weight > most) {
                best = Some((gene[0].2, weight));
            }
        }
        kept.extend(best.map(|(gene, weight)| (class[0].0, gene, class[0].1, weight)));
    }
    drop(shard);
    kept.sort_unstable();
    let mut classes: Vec<(u32, u32)> = Vec::new();
    let mut scratch = CollapseScratch::default();
    for group in kept.chunk_by(|a, b| (a.0, a.1) == (b.0, b.1)) {
        classes.clear();
        classes.extend(group.iter().map(|k| (k.2, k.3)));
        classes.sort_unstable_by(|a, b| b.1.cmp(&a.1).then_with(|| a.0.cmp(&b.0)));
        let (cell, gene) = (group[0].0, group[0].1);
        let canonical = links.targets(cell, &classes, &mut scratch);
        let umis = crate::umicodec::follow(canonical);
        each(GeneGroup { cell, gene, classes: &classes, canonical, umis });
    }
    kept.len() as u64
}

/// Count the UMIs of the cells in one shard as `--soloUMIfiltering MultiGeneUMI_CR` of STARsolo
/// does. UMIs are corrected within every gene before genes are compared, and corrections are not
/// followed further. A corrected UMI counts for the gene with the most reads, unless that is a tie
/// or another gene has more of the reads that carried this very UMI from the start. Reports the
/// UMIs of every cell and gene, and what the reads of every class and gene are counted as. Returns
/// the number of classes that had a gene.
fn count_like_starsolo(
    mut shard: Vec<ReplayTuple>,
    links: &UmiLinks<'_>,
    sequences: Option<&SequenceOrder<'_>>,
    mut each: impl FnMut(u32, u32, u32),
    mut trace: impl FnMut(GeneReads),
) -> u64 {
    let key = |cell, class| sequences.map_or(0, |s| s.key(cell, class));
    sum_reads(&mut shard);
    let mut n_classes = 0;
    let (mut by_gene, mut corrected, mut counted) = (Vec::new(), Vec::new(), Vec::new());
    let (mut classes, mut scratch) = (Vec::new(), CollapseScratch::default());
    for rows in shard.chunk_by(|a, b| a.0 == b.0) {
        let cell = rows[0].0;
        n_classes += rows.chunk_by(|a, b| a.1 == b.1).count() as u64;
        by_gene.clear();
        by_gene.extend(rows.iter().map(|&(_, class, gene, reads)| {
            (gene, Reverse(reads), Reverse(key(cell, class)), class)
        }));
        by_gene.sort_unstable();
        corrected.clear();
        for group in by_gene.chunk_by(|a, b| a.0 == b.0) {
            classes.clear();
            classes.extend(group.iter().map(|&(_, Reverse(reads), _, class)| (class, reads)));
            let targets = links.targets(cell, &classes, &mut scratch);
            corrected.extend(
                targets.iter().zip(&classes).map(|(&to, own)| {
                    (classes[to as usize].0, group[0].0, own.0, own.1)
                }),
            );
        }
        corrected.sort_unstable();
        counted.clear();
        for umi in corrected.chunk_by(|a, b| a.0 == b.0) {
            let (mut most, mut best) = (0, None);
            for gene in umi.chunk_by(|a, b| a.1 == b.1) {
                let reads: u32 = gene.iter().map(|row| row.3).sum();
                match reads.cmp(&most) {
                    Ordering::Greater => (most, best) = (reads, Some(gene[0].1)),
                    Ordering::Equal => best = None,
                    Ordering::Less => {}
                }
            }
            let class = umi[0].0;
            let best = best.filter(|&best| {
                let own = rows[rows.partition_point(|row| row.1 < class)..]
                    .iter()
                    .take_while(|row| row.1 == class);
                let reads = own.clone().find(|row| row.2 == best).map_or(0, |row| row.3);
                own.clone().all(|row| row.3 <= reads)
            });
            counted.extend(best);
            for &(to, gene, class, reads) in umi {
                trace(GeneReads { class, gene, reads, to, counted: best == Some(gene) });
            }
        }
        counted.sort_unstable();
        for gene in counted.chunk_by(|a, b| a == b) {
            each(cell, gene[0], gene.len() as u32);
        }
    }
    n_classes
}

#[cfg(test)]
mod starsolo_filter_tests {
    use super::*;
    use crate::umicodec::{is_homopolymer, CellBlocks, HybridEncoder, HybridUmiStore, UmiEdgeScope};
    use std::collections::BTreeMap;

    /// What an archive keeps of the UMIs of one cell, and the number of listed neighbours.
    fn store(umis: &[&str]) -> (HybridUmiStore, u64) {
        let length = umis[0].len() as u8;
        let packed: Vec<u32> = umis.iter().map(|umi| umi::pack(umi.as_bytes()).unwrap()).collect();
        let encoder = HybridEncoder::new(length, 1, UmiEdgeScope::All).unwrap();
        let mut blocks = CellBlocks::default();
        encoder.cell(&packed, |_, _| true, &mut blocks);
        let homopolymers = (0..umis.len() as u32)
            .filter(|&class| is_homopolymer(packed[class as usize], length))
            .collect();
        let section = encoder.assemble(blocks.iter(), homopolymers);
        let store = HybridUmiStore::decode(&section.bytes, 1, &vec![0; umis.len()]).unwrap();
        (store, section.stats.stored_local_edges)
    }

    /// Counts per gene for one cell. Every UMI comes with its reads per gene.
    fn count(umis: &[(&str, &[(u32, u32)])]) -> Vec<(u32, u32)> {
        let (store, _) = store(&umis.iter().map(|umi| umi.0).collect::<Vec<_>>());
        let rows = (0..)
            .zip(umis)
            .filter(|(class, _)| !store.is_homopolymer(*class))
            .flat_map(|(class, umi)| umi.1.iter().map(move |&(gene, n)| (0, class, gene, n)))
            .collect();
        let mut out = Vec::new();
        let sequences = store.sequence_order().unwrap();
        let links = UmiLinks::Hybrid(&store);
        count_like_starsolo(rows, &links, sequences.as_ref(), |_, gene, n| out.push((gene, n)), |_| {});
        out
    }

    /// A direct implementation of the rule on sequences: `collapseUMIperCB` and
    /// `umiArrayCorrect_CR` of STAR 2.7.11b. `reads` holds one (gene, UMI) per read. Returns the
    /// counts, and the UMI that the reads of each gene and UMI end up with.
    #[allow(clippy::type_complexity)]
    fn star(
        reads: &[(u32, String)],
    ) -> (BTreeMap<u32, u32>, BTreeMap<(u32, String), Option<String>>) {
        let mut own: BTreeMap<&str, BTreeMap<u32, u32>> = BTreeMap::new();
        let mut genes: BTreeMap<u32, BTreeMap<&str, u32>> = BTreeMap::new();
        for (gene, umi) in reads {
            if umi.bytes().any(|base| base != umi.as_bytes()[0]) {
                *own.entry(umi).or_default().entry(*gene).or_default() += 1;
                *genes.entry(*gene).or_default().entry(umi).or_default() += 1;
            }
        }
        let mut corrected: BTreeMap<&str, BTreeMap<u32, u32>> = BTreeMap::new();
        let mut targets: BTreeMap<(u32, &str), &str> = BTreeMap::new();
        for (&gene, umis) in &genes {
            let mut order: Vec<(u32, &str)> = umis.iter().map(|(&umi, &n)| (n, umi)).collect();
            order.sort_unstable();
            for (i, &(n, umi)) in order.iter().enumerate() {
                let mismatches = |other: &str| umi.bytes().zip(other.bytes()).filter(|(a, b)| a != b).count();
                let to = order[i + 1..].iter().rev().map(|o| o.1).find(|other| mismatches(other) == 1);
                let to = to.unwrap_or(umi);
                *corrected.entry(to).or_default().entry(gene).or_default() += n;
                targets.insert((gene, umi), to);
            }
        }
        let (mut counts, mut winners) = (BTreeMap::new(), BTreeMap::new());
        for (umi, genes) in &corrected {
            let most = genes.values().max().unwrap();
            let best: Vec<u32> = genes.iter().filter(|g| g.1 == most).map(|g| *g.0).collect();
            let &[best] = best.as_slice() else { continue };
            let reads = own[umi].get(&best).copied().unwrap_or(0);
            if own[umi].values().all(|&n| n <= reads) {
                *counts.entry(best).or_default() += 1;
                winners.insert(*umi, best);
            }
        }
        let outcome = targets.into_iter().map(|((gene, umi), to)| {
            let counted = winners.get(to) == Some(&gene);
            ((gene, umi.to_string()), counted.then(|| to.to_string()))
        });
        (counts, outcome.collect())
    }

    /// Short UMIs in few genes, so that ties, chains of neighbours and single-base UMIs abound.
    #[test]
    fn agrees_with_an_implementation_on_sequences() {
        let mut state = 7u64;
        let mut random = |below: u32| {
            state = state.wrapping_mul(6_364_136_223_846_793_005).wrapping_add(1);
            ((state >> 33) as u32) % below
        };
        let mut listed = 0;
        for round in 0..300 {
            let length = 3 + round % 3;
            let n_reads = 1 + random(if round % 5 == 0 { 400 } else { 60 });
            let reads: Vec<(u32, String)> = (0..n_reads)
                .map(|_| {
                    let umi = (0..length).map(|_| b"ACGT"[random(4) as usize] as char).collect();
                    (random(4), umi)
                })
                .collect();
            let mut classes: Vec<&str> = reads.iter().map(|r| r.1.as_str()).collect();
            classes.sort_unstable();
            classes.dedup();
            for i in (1..classes.len()).rev() {
                classes.swap(i, random(i as u32 + 1) as usize);
            }
            let (store, neighbours) = store(&classes);
            listed += u32::from(neighbours > 0);
            // The same, as other formats keep it: pairs of neighbours, ranks and flags.
            let cells = vec![0; classes.len()];
            let edges = store.edges(&cells);
            let ranks = store.sequence_ranks(&cells, &edges).unwrap().unwrap();
            let single_base = &store.sequences.as_ref().unwrap().homopolymers;
            let encoder = HybridEncoder::new(length as u8, 1, UmiEdgeScope::All).unwrap();
            let from_edges = HybridUmiStore::from_edges(
                encoder,
                1,
                &cells,
                &edges,
                &ranks,
                single_base.clone(),
            );
            for store in [&store, &from_edges.unwrap()] {
                let links = UmiLinks::Hybrid(store);
                let rows = reads.iter().filter_map(|(gene, umi)| {
                    let class = classes.iter().position(|c| c == umi).unwrap() as u32;
                    (!store.is_homopolymer(class)).then_some((0, class, *gene, 1))
                });
                let (mut counts, mut outcome) = (BTreeMap::new(), BTreeMap::new());
                count_like_starsolo(
                    rows.collect(),
                    &links,
                    store.sequence_order().unwrap().as_ref(),
                    |_, gene, umis| {
                        counts.insert(gene, umis);
                    },
                    |r| {
                        let name = |class: u32| classes[class as usize].to_string();
                        outcome.insert((r.gene, name(r.class)), r.counted.then(|| name(r.to)));
                    },
                );
                assert_eq!((counts, outcome), star(&reads));
            }
        }
        assert!((50..250).contains(&listed), "both ways to keep neighbours are tested: {listed}");
    }

    /// Expected counts follow `collapseUMIperCB` and `umiArrayCorrect_CR` of STAR 2.7.11b.
    #[test]
    fn counts_like_starsolo() {
        // The gene with most reads gets the UMI; equally many reads in two genes discard it.
        assert_eq!(count(&[("ACGTAC", &[(1, 2), (2, 3)])]), [(2, 1)]);
        assert_eq!(count(&[("ACGTAC", &[(1, 3), (2, 3)])]), []);
        assert_eq!(count(&[("ACGTAC", &[(1, 3), (2, 3), (4, 5)])]), [(4, 1)]);
        // Corrections are not followed: the second UMI joins the third, but the first becomes the
        // second.
        let chain: [(&str, &[(u32, u32)]); 3] =
            [("ACGTAA", &[(1, 1)]), ("ACGTAC", &[(1, 2)]), ("ACGTCC", &[(1, 3)])];
        assert_eq!(count(&chain), [(1, 2)]);
        // Of equally abundant neighbours the greater sequence remains. Both ends join the middle
        // of the first path, but not that of the second.
        let path = |a, b, c| count(&[(a, &[(1, 1)]), (b, &[(1, 1)]), (c, &[(1, 1)])]);
        assert_eq!(path("ACGTCA", "ACGTCC", "ACGTAC"), [(1, 1)]);
        assert_eq!(path("ACGTAC", "ACGTAA", "ACGTCA"), [(1, 2)]);
        // Correction precedes the comparison of genes. The first UMI wins gene 1 with the reads of
        // the second, but had more reads of its own in gene 2, so neither gene counts it.
        assert_eq!(count(&[("ACGTAC", &[(1, 5), (2, 6)]), ("ACGTAA", &[(1, 3)])]), []);
        // A UMI of a single base is ignored, also as a neighbour.
        assert_eq!(count(&[("GGGGGG", &[(1, 9)]), ("GGGGGA", &[(1, 1)])]), [(1, 1)]);
    }
}

/// Quantify one annotation from rows alone. The eager entry point remains the reference used by
/// BAM, molecule-BAM, EM, velocity helpers, and `replay-rows --eager`.
#[cfg(test)]
pub fn replay_rows(
    x: &Extracted,
    anno: &anno::Annotation,
) -> (FxHashMap<(u32, u32), u32>, u64, u64) {
    replay_rows_stranded(x, anno, anno::assign::SoloStrand::Forward, UmiFilter::BestGene)
}

/// Strand-parameterized [`replay_rows`].
#[cfg(test)]
pub fn replay_rows_stranded(
    x: &Extracted,
    anno: &anno::Annotation,
    solo_strand: anno::assign::SoloStrand,
    umi_filter: UmiFilter,
) -> (FxHashMap<(u32, u32), u32>, u64, u64) {
    let mut replay =
        ReplayRowsAccumulator::with_strand(x, anno, solo_strand).with_umi_filter(umi_filter);
    replay.add(&x.mols, x.dictionary());
    replay.finish()
}

/// Gene or intron-inclusive GeneFull assignment with the same global UMI collapse.
pub(crate) fn replay_rows_model(
    x: &Extracted,
    anno: &anno::Annotation,
    solo_strand: anno::assign::SoloStrand,
    gene_full: bool,
    umi_filter: UmiFilter,
) -> Result<ReplayCounts> {
    let mut replay = ReplayRowsAccumulator::with_model(x, anno, solo_strand, gene_full)
        .with_umi_filter(umi_filter);
    replay.add(&x.mols, x.dictionary());
    replay.finish_with_stats()
}

#[cfg(test)]
mod genefull_replay_tests {
    use super::*;

    /// A chunk with one record of `x`.
    fn single(x: &Extracted, m: &MolRec) -> ChunkRecords {
        ChunkRecords { mols: vec![m.clone()], ..x.into() }
    }

    #[test]
    fn star_em_models_strands_and_mixed_classes() {
        use anno::assign::SoloStrand::{Forward, Reverse, Unstranded};
        let path =
            std::env::temp_dir().join(format!("gravlax-star-strands-{}.gtf", std::process::id()));
        std::fs::write(
            &path,
            concat!(
                "chr1\tX\texon\t101\t200\t.\t+\t.\tgene_id \"A\"; transcript_id \"A\";\n",
                "chr1\tX\texon\t401\t500\t.\t+\t.\tgene_id \"A\"; transcript_id \"A\";\n",
                "chr1\tX\texon\t251\t300\t.\t+\t.\tgene_id \"B\"; transcript_id \"B\";\n",
                "chr1\tX\texon\t101\t500\t.\t-\t.\tgene_id \"C\"; transcript_id \"C\";\n",
            ),
        )
        .unwrap();
        let anno = anno::Annotation::from_gtf(&path).unwrap();
        std::fs::remove_file(path).unwrap();
        let mut x = Extracted {
            mols: [210, 260]
                .into_iter()
                .enumerate()
                .map(|(class, pos)| MolRec {
                    cell: 0,
                    umi_class: class as u32,
                    chrom: 0,
                    strand_rev: false,
                    chains: smallvec::smallvec![MolChain {
                        weight: 1,
                        reps: smallvec::smallvec![(pos, 0)]
                    }],
                    mms: SmallVec::new(),
                })
                .collect(),
            edges: vec![],
            umi_hybrid: None,
            cells: vec![0],
            cell_names: None,
            shapes: vec![Shape {
                blocks: vec![(0, 20)],
            }],
            patterns: vec![],
            n_classes: 2,
            chrom_names: vec!["chr1".into()],
        };
        assert_eq!(
            em_star_matrix(&x, &anno, false, Forward).unwrap(),
            FxHashMap::from_iter([((0, 1), 1.0)])
        );
        // STAR stops once the largest change is below 0.01, before the minor component reaches zero.
        assert_eq!(
            em_star_matrix(&x, &anno, true, Forward).unwrap(),
            FxHashMap::from_iter([((0, 0), 1.9921875), ((0, 1), 0.0078125)])
        );
        for full in [false, true] {
            assert_eq!(
                em_star_matrix(&x, &anno, full, Reverse).unwrap(),
                FxHashMap::from_iter([((0, 2), 2.0)])
            );
            let unstranded = em_star_matrix(&x, &anno, full, Unstranded).unwrap();
            assert!((unstranded.values().sum::<f64>() - 2.0).abs() < 1e-12);
            let forward = em_star_matrix(&x, &anno, full, Forward).unwrap();
            for m in &mut x.mols {
                m.strand_rev = true;
            }
            assert_eq!(em_star_matrix(&x, &anno, full, Reverse).unwrap(), forward);
            assert_eq!(em_star_matrix(&x, &anno, full, Unstranded).unwrap(), unstranded);
            for m in &mut x.mols {
                m.strand_rev = false;
            }
        }
        // Unique and ambiguous records sharing a class must not count twice in STAR-style EM.
        x.mols[1].umi_class = 0;
        x.n_classes = 1;
        assert_eq!(
            em_star_matrix(&x, &anno, true, Forward).unwrap(),
            FxHashMap::from_iter([((0, 0), 1.0)])
        );
        // An alternative may flip orientation relative to its anchor. Missing-contig
        // alternatives do not erase the annotated candidates in the STAR-style path.
        x.mols.truncate(1);
        x.mols[0].chains.clear();
        x.mols[0].mms.push((210, 0, 0, 1));
        x.chrom_names.push("missing".into());
        x.patterns.push(vec![
            PatAlt {
                chrom: 0,
                offset: 0,
                strand_flip: false,
                shape: SAME_SHAPE,
            },
            PatAlt {
                chrom: 0,
                offset: 0,
                strand_flip: true,
                shape: SAME_SHAPE,
            },
            PatAlt {
                chrom: 1,
                offset: 0,
                strand_flip: false,
                shape: SAME_SHAPE,
            },
        ]);
        for strand in [Forward, Reverse, Unstranded] {
            assert_eq!(
                em_star_matrix(&x, &anno, false, strand).unwrap(),
                FxHashMap::from_iter([((0, 2), 1.0)])
            );
            assert_eq!(
                em_star_matrix(&x, &anno, true, strand).unwrap(),
                FxHashMap::from_iter([((0, 0), 0.5), ((0, 2), 0.5)])
            );
        }
    }

    #[test]
    fn genefull_em_masks_nested_candidates_and_audits_scored_classes() {
        let path =
            std::env::temp_dir().join(format!("gravlax-genefull-em-{}.gtf", std::process::id()));
        let mut gtf = String::new();
        for (gene, start, end) in [
            ("A", 101, 200),
            ("A", 401, 500),
            ("B", 251, 300),
            ("C", 601, 700),
            ("D", 801, 900),
        ] {
            gtf.push_str(&format!("chr1\tX\texon\t{start}\t{end}\t.\t+\t.\tgene_id \"{gene}\"; transcript_id \"{gene}1\";\n"));
        }
        std::fs::write(&path, gtf).unwrap();
        let anno = anno::Annotation::from_gtf(&path).unwrap();
        std::fs::remove_file(path).unwrap();
        let molecule = |class, cell, pos| MolRec {
            cell,
            umi_class: class,
            chrom: 0,
            strand_rev: false,
            chains: smallvec::smallvec![MolChain {
                weight: 1,
                reps: smallvec::smallvec![(pos, 0)]
            }],
            mms: SmallVec::new(),
        };
        let mut mols = vec![
            molecule(0, 0, 110),
            molecule(0, 0, 260),
            molecule(1, 0, 210),
            molecule(2, 0, 260),
            molecule(3, 0, 110),
            molecule(3, 0, 610),
            molecule(4, 1, 110),
            molecule(4, 1, 260),
            molecule(5, 0, 210),
        ];
        mols[5].chains.clear();
        mols[5].mms.push((610, 0, 0, 1));
        mols[8].chains.clear();
        mols[8].mms.push((210, 0, 1, 1));
        let alt = |chrom, offset| PatAlt {
            chrom,
            offset,
            strand_flip: false,
            shape: SAME_SHAPE,
        };
        let x = Extracted {
            mols,
            edges: vec![],
            umi_hybrid: None,
            cells: vec![0, 1],
            cell_names: None,
            shapes: vec![Shape {
                blocks: vec![(0, 20)],
            }],
            patterns: vec![vec![alt(0, 0), alt(0, 200)], vec![alt(1, 0), alt(0, 0)]],
            n_classes: 6,
            chrom_names: vec!["chr1".into(), "missing".into()],
        };
        for full in [false, true] {
            let mut em = PackedEmAccumulator::new(
                &x,
                &anno,
                x.mols.len(),
                full,
                anno::assign::SoloStrand::Forward,
                EM_IN_MEMORY_SUPPORT_BUDGET,
            )
            .unwrap();
            // Split repeated classes across decoder batches; the global class is still masked once.
            for m in &x.mols {
                em.add_archive_chunks(&[single(&x, m)], &anno).unwrap();
            }
            let packed = em.finish(&[0, 0, 0, 0, 1, 0], 1.0, 7).unwrap();
            for budget in [0, 16, 40] {
                let mut spilled = PackedEmAccumulator::new(
                    &x,
                    &anno,
                    0,
                    full,
                    anno::assign::SoloStrand::Forward,
                    budget,
                )
                .unwrap();
                for m in &x.mols {
                    spilled.add_archive_chunks(&[single(&x, m)], &anno).unwrap();
                }
                assert!(
                    spilled.spill.is_some(),
                    "actual supports must trigger spill even with a zero record estimate"
                );
                let spill_dir = spilled.spill.as_ref().unwrap().dir.clone();
                assert!(spilled.peak_retained_support_bytes <= budget);
                let observed = spilled.finish(&[0, 0, 0, 0, 1, 0], 1.0, 7).unwrap();
                assert_eq!(observed, packed);
                assert!(!spill_dir.exists(), "completed spill must be cleaned up");
            }
            let all = packed.evaluation_counts(None);
            if full {
                assert_eq!(all["all_input_single_gene_classes"], 2);
                assert_eq!(all["all_input_multi_only_classes"], 1);
                assert_eq!(all["scored_population_masked_classes"], 3);
                assert_eq!(all["scored_population_truth_lost_classes"], 1);
                assert_eq!(all["scored_population_evaluable_classes"], 2);
                let groups = EmGroups {
                    cell_group: vec![0, 0],
                    eval_cell: vec![true, false],
                    names: vec!["fixed".into()],
                };
                let fixed = packed.evaluation_counts(Some(&groups.eval_cell));
                assert_eq!(fixed["scored_population_masked_classes"], 2);
                assert_eq!(fixed["scored_population_truth_lost_classes"], 1);
                assert_eq!(fixed["scored_population_evaluable_classes"], 1);
                let target = &packed.shards[0];
                let at = target
                    .target_truth
                    .iter()
                    .position(|&truth| truth == 0)
                    .unwrap();
                assert_eq!(&target.target_genes[target.target_range(at)], &[0, 1]);
                // Unique A evidence for the masked class cannot leak into the fitted prior.
                assert_eq!(packed.global_base[0], 2.0);
            } else {
                assert_eq!(all["scored_population_masked_classes"], 1);
                assert_eq!(all["scored_population_truth_lost_classes"], 1);
                assert_eq!(all["scored_population_evaluable_classes"], 0);
            }
        }
    }

    #[test]
    fn genefull_alternatives_global_collapse_and_statistic_units() {
        let path =
            std::env::temp_dir().join(format!("gravlax-genefull-{}.gtf", std::process::id()));
        std::fs::write(
            &path,
            concat!(
                "chr1\tX\texon\t101\t200\t.\t+\t.\tgene_id \"A\"; transcript_id \"A1\";\n",
                "chr1\tX\texon\t401\t500\t.\t+\t.\tgene_id \"A\"; transcript_id \"A1\";\n",
                "chr1\tX\texon\t251\t300\t.\t+\t.\tgene_id \"B\"; transcript_id \"B1\";\n"
            ),
        )
        .unwrap();
        let anno = anno::Annotation::from_gtf(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        let molecule = |class, pos| MolRec {
            cell: 0,
            umi_class: class,
            chrom: 0,
            strand_rev: false,
            chains: smallvec::smallvec![MolChain {
                weight: 2,
                reps: smallvec::smallvec![(pos, 0)]
            }],
            mms: SmallVec::new(),
        };
        let mut mols = vec![
            molecule(0, 210),
            molecule(1, 210),
            molecule(0, 410),
            molecule(2, 260),
            molecule(3, 210),
            molecule(4, 210),
            molecule(5, 210),
        ];
        mols[0].chains[0].reps.push((220, 0));
        for (i, pattern) in [(4, 0), (5, 1)] {
            mols[i].chains.clear();
            mols[i].mms.push((210, 0, pattern, 1));
        }
        mols[6].chrom = 1; // missing annotation chromosome
        let alt = |offset| PatAlt {
            chrom: 0,
            offset,
            strand_flip: false,
            shape: SAME_SHAPE,
        };
        let x = Extracted {
            mols,
            edges: vec![(0, 1)],
            umi_hybrid: None,
            cells: vec![0],
            cell_names: None,
            shapes: vec![Shape {
                blocks: vec![(0, 20)],
            }],
            patterns: vec![vec![alt(0), alt(200)], vec![alt(0), alt(50)]],
            n_classes: 6,
            chrom_names: vec!["chr1".into(), "missing".into()],
        };
        let (gene, _, gene_total) = replay_rows(&x, &anno);
        assert_eq!(gene_total, 4);
        assert_eq!(gene.get(&(0, 0)), Some(&2));
        assert_eq!(gene.get(&(0, 1)), Some(&2));
        let (full, stats, total) =
            replay_rows_model(&x, &anno, anno::assign::SoloStrand::Forward, true, UmiFilter::BestGene)
                .unwrap();
        assert_eq!(total, 2);
        assert_eq!(full, [((0, 0), 2)]);
        assert_eq!(
            stats,
            AssignmentStats {
                molecule_records: 7,
                assigned_molecule_records: 4,
                representative_rows: 8,
                assigned_representative_rows: 5,
                umi_classes: 6,
                assigned_umi_classes: 3
            }
        );
        // Related classes and repeated class records cross reducer batch boundaries.
        let mut streaming =
            ReplayRowsAccumulator::with_model(&x, &anno, anno::assign::SoloStrand::Forward, true)
                .with_umi_filter(UmiFilter::BestGene);
        for m in &x.mols {
            let chunk = single(&x, m);
            streaming.add(&chunk.mols, chunk.dictionary());
        }
        assert_eq!(streaming.finish_with_stats().unwrap(), (full, stats, total));
    }
}
