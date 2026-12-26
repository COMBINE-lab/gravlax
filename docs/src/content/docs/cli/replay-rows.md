---
title: aie replay-rows
description: Quantify a compatible GTF from an .aie index using Gene, GeneFull, or Velocyto semantics.
---

Quantify a compatible GTF from an `.aie` archive. Replay uses the fixed genome
alignments and barcode correction recorded at ingest; it does not rerun an
annotation-aware aligner.

## Usage

```sh
aie replay-rows [OPTIONS] --gtf <GTF> --barcodes <BARCODES> --out-dir <OUT_DIR> <INPUT>
```

```sh
aie replay-rows sample.aie \
  --gtf gencode.v49.annotation.gtf \
  --barcodes barcodes.tsv \
  --out-dir counts-v49/
```

## Arguments

| Argument | Description |
|---|---|
| `<INPUT>` | `.aie` archive, ingest BAM with `--from-bam`, or molecule BAM with `--from-molecule-bam` |

## Options

| Option | Default | Description |
|---|---|---|
| `--gtf <GTF/AIC>` | required | The GTF or compiled `.aic` annotation to replay; coordinates and contig names must match the archive's reference genome |
| `--barcodes <BARCODES>` | required | Barcode list defining output column order (e.g. a raw `barcodes.tsv`). Optional with `--uncorrected`, which then gives every barcode a column, in alphabetical order |
| `--uncorrected` | off | Count the molecules with uncorrected barcodes instead of the others, from an archive made with [`ingest-archive --keep-uncorrected`](/gravlax/cli/ingest-archive/#uncorrected-barcodes) |
| `--out-dir <OUT_DIR>` | required | Receives `matrix.mtx`, `features.tsv`, `barcodes.tsv` |
| `--gene-full` | off | Count aligned-block overlaps with full gene spans, including introns; incompatible with `--velocity` and `--audit-multigene` |
| `--velocity` | off | Emit STARsolo Velocyto semantics (spliced/unspliced/ambiguous matrices) instead of Gene |
| `--audit-multigene` | off | Print the multi-gene ambiguity audit (the EM upside bound) instead of emitting a matrix |
| `--umi-filter <RULE>` | `starsolo` | How to count UMIs that a cell has in several genes, and in which order UMIs are corrected: `starsolo`, or `best-gene` for the rule of Gravlax 0.2. See [UMIs in several genes](#umis-in-several-genes) |
| `--solo-strand <STRAND>` | `forward` | STARsolo-compatible assignment strand: `forward`, `reverse`, or `unstranded`; 10x 5′ Gene expression uses `reverse` |
| `--from-bam` | off | Interpret `input` as an ingest BAM and extract rows on the fly |
| `--from-molecule-bam` | off | Read a sequence-free BAM produced by `export-molecule-bam`, including its opaque UMI-class IDs and one-mismatch edges |
| `--whitelist <WHITELIST>` | — | Barcode whitelist; required with `--from-bam` |
| `--locus-gap <GAP>` | `2000` | Locus grouping gap (bp); must match the ingest setting |
| `--eager` | off | Decode the entire archive before replay instead of releasing every chunk once its reads are assigned. Slower, and needs several times the memory; results are identical |
| `--report-format <FORMAT>` | — | Opt in to a versioned `text`, `tsv`, or `json` operation report |
| `--report-output <PATH>` | stdout | Atomically publish the report without replacing an existing file; requires `--report-format` |

## Semantics

The replay implements the relevant STARsolo assignment and collapse rules:
junction concordance against exon structure (`alignToTranscript`), stranded
assignment, per-(cell, gene) aggregation, multi-gene UMI filtering, and
1-mismatch correction over the stored UMI adjacency graph. `--velocity`
additionally ports the Velocyto transcript-set intersection with its
flank-tolerance classifier, applying the same UMI corrections that Gene
counting produces.

### UMIs in several genes

A UMI that a cell has in more than one gene is usually one molecule with a few
misplaced reads, or two molecules that share a UMI by chance. `--umi-filter`
selects how such UMIs count. Both rules merge UMIs that differ by one mismatch,
and both apply to Gene, GeneFull, and velocity counts.

- `starsolo`, the default, counts as STARsolo does with
  `--soloUMIfiltering MultiGeneUMI_CR --soloUMIdedup 1MM_CR`, the rule of Cell
  Ranger. It first corrects UMIs within every gene, by one step to the
  neighbour with the most reads, and then discards UMIs with equally many reads
  in two genes. UMIs that repeat a single base are ignored. For velocity, reads
  without a gene keep their original UMI, and reads of a gene that lost its UMI
  are dropped.
- `best-gene` is the rule of Gravlax 0.2 and earlier. It first gives every UMI to
  the gene with the most reads, or to the first gene of the annotation if there
  is a tie. It then merges neighbouring UMIs of a gene, along whole chains of
  neighbours. Use it to reproduce earlier counts.

Given the same alignments and corrected barcodes, with every read kept,
`starsolo` reproduces STARsolo exactly. This was checked on the BAM files that
STARsolo 2.7.11b wrote for five 10x libraries: the Gene, GeneFull, spliced,
unspliced, and ambiguous matrices are identical for all barcodes. With
`best-gene`, 0.07–0.12% of the UMI mass of Gene counts and 0.10–0.46% of
spliced counts differ in called cells. To repeat the check on your own data:

```sh
aie replay-rows Aligned.sortedByCoord.out.bam --from-bam --geometry-fidelity \
  --barcode-source bam-tags --cb-tag CB --ub-tag UR \
  --gtf v49.gtf --barcodes Solo.out/Gene/raw/barcodes.tsv \
  --ignore-unlisted-barcodes --out-dir check/
```

End to end, starting from annotation-free alignments and archives with the
default options, these are the deviations from fresh STARsolo runs, as moved UMI
mass (half of the summed absolute differences) in percent of all UMIs in called
cells:

| Library | Gene, `starsolo` | Gene, `best-gene` | GeneFull, `starsolo` | GeneFull, `best-gene` |
|---|---|---|---|---|
| 10x 3′ PBMC 1k | 0.15 | 0.24 | 0.50 | 0.68 |
| 10x 3′ PBMC 5k | 0.22 | 0.31 | 0.56 | 0.72 |
| 10x 3′ glioblastoma | 0.38 | 0.43 | 0.29 | 0.38 |
| 10x 3′ brain nuclei | 0.40 | 0.45 | 0.57 | 0.75 |
| 10x 5′ mouse splenocytes | 0.62 | 0.75 | 0.79 | 0.93 |
| 10x 5′ PBMC 1k | 0.24 | 0.40 | 0.52 | 0.68 |
| Drop-seq | 0.37 | 2.56 | 0.33 | 2.55 |
| Parse Evercode | 0.55 | 0.86 | 0.40 | 1.31 |

The rule matters most for short UMIs, which more often coincide by chance: on
Drop-seq, `best-gene` counts 4.3% more UMIs than STARsolo and `starsolo` 0.2%
more.

`starsolo` relies on information that Gravlax records since archives use
`cell-hybrid-v2`: how the sequences of neighbouring UMIs are ordered, and which
UMIs repeat a single base. Archives of Gravlax 0.2, archives written with
`--umi-codec global-edges`, and molecule BAMs exported from either do not have
it. The rule still applies to them, but `replay-rows` prints a note, because a
few ties are then broken differently: the deviation of Gene counts is 0.16
instead of 0.15% for 10x PBMC 1k, and 0.49 instead of 0.37% for Drop-seq. It
expects neighbours with one mismatch, the default of `--umi-hamming`.

### Intron-inclusive GeneFull

`--gene-full` uses the span from the first to the last annotated exon of each
gene, including gaps between disjoint isoforms. It unions genes overlapping
any aligned block on the selected strand. Junction concordance is not
required, and a gene inside a skipped alignment intron is not hit solely
because it lies within the outer alignment span. Gene spans are kept separate
by chromosome and strand when a gene identifier occurs in multiple contexts;
they are never extended across chromosomes or opposing strands.

This is STARsolo `GeneFull`, not `GeneFull_ExonOverIntron` or
`GeneFull_Ex50pAS`. The rule of `--umi-filter` applies after assignment, as for
Gene. Overlapping/nested genes can make evidence
ambiguous, so GeneFull need not increase every individual gene count.

```sh
aie replay-rows nuclei.aie --gene-full --gtf annotation.aic \
  --barcodes raw-barcodes.tsv --out-dir genefull/ --report-format json
```

The barcode file orders columns and must include all counted barcodes. Replay
does not call nuclei. Emit both models with the same raw barcode list, then
subset both matrices to the same called nuclei to isolate counting-model
effects. Evaluate changes in nucleus calling separately. Historical
span-extreme archives retain representative geometry, not every read; use
`--geometry-fidelity` at ingest when exact unique-read geometry is required.
Deletion-spanning blocks and representative reduction can differ from STAR's
per-read geometry. Neither counting model restores discarded sequence or
recomputes genome alignments.

For repeated replay, compile the GTF once with
[`aie compile-annotation`](/gravlax/cli/compile-annotation/) and pass the
resulting `.aic` to the unchanged `--gtf` option. This only removes repeated
GTF parsing and overlap-index construction; matrices are byte-identical.

## Equivalent archive and BAM input

`--from-bam` and archive replay share one row abstraction and produce
byte-identical matrices after the same molecule reduction.

This input equivalence is not a claim of byte identity with a fresh
STARsolo run. Fresh annotation-aware processing can change genome alignments;
the evaluated end-to-end deviation is 0.15–0.40% of UMI mass for the human
3′ datasets and 0.62% in one mouse 5′ v2 dataset for Gene replay, with separate,
larger component-wise values reported for velocity.

```sh
# Compare archive-sourced and BAM-sourced matrices:
aie replay-rows sample.aie      --gtf v49.gtf --barcodes bc.tsv --out-dir a/
aie replay-rows ingest.bam --from-bam --whitelist wl.txt \
                                --gtf v49.gtf --barcodes bc.tsv --out-dir b/
diff a/matrix.mtx b/matrix.mtx
```

## Uniform report and MEX metadata

When `--report-format` is present, replay emits
`gravlax.archive.replay-report.v1`. The typed summary binds the exact archive
(or BAM), the exact annotation snapshot parsed for assignment, the barcode
list, all replay parameters, molecule/assignment/UMI totals, and a manifest of
the MEX files. Matrix, feature, and barcode identities are computed during the
existing write pass; reporting neither clones nor resorts matrix entries.

The scientific `matrix.mtx`, `features.tsv`, and `barcodes.tsv` bytes are
identical with and without reporting. Reporting additionally publishes
`metadata.json` last in the MEX directory using the shared
`gravlax.result-envelope.v1` envelope and
`gravlax.replay.mex-artifact.v1` schema. Gene replay exposes the standard MEX
manifest fields directly, so the shared `read_mex()` path can validate and
open it. Velocity metadata names `spliced.mtx` as its canonical matrix view and
also lists all three component matrices plus `entries.complete.tsv`. The
legacy velocity files retain STARsolo's shared-coordinate layout, including
explicit zero values in an individual component, so the strict single-matrix
reader does not yet claim full velocity-bundle support. The multi-gene audit
also has a typed summary; its legacy human output remains unchanged when
reporting is omitted.

The existing MEX writer creates or updates component files directly in
`--out-dir`. Therefore `metadata.json` is a completion marker, not an atomic
transaction for the whole directory. Report and metadata destinations are
preflighted before replay; each metadata/report file is itself atomically
installed without replacement. For a fresh, unambiguous result, use a new
output directory.

## Counting units

Reports identify `counting_model` as `Gene`, `GeneFull`, or `Velocyto` in
`provenance.parameters`. Gene and GeneFull additionally report
`assignment_statistics`, covering **all consumed input, without restriction to called nuclei**:

| Field | Counting unit and denominator |
|---|---|
| `molecule_records` | Archived locus records; the same cell/UMI class may occur in several records |
| `assigned_molecule_records` | Records with at least one uniquely assigned representative; denominator `molecule_records` |
| `representative_rows` | Unique-chain representatives plus aggregated alternative-placement signatures |
| `assigned_representative_rows` | Rows with exactly one candidate gene; denominator `representative_rows` |
| `umi_classes` | Ingest UMI classes across all input cells |
| `assigned_umi_classes` | Classes with uniquely assigned evidence before 1-mismatch collapse; denominator `umi_classes` |

`assigned_molecules` now aliases `assigned_molecule_records`. Earlier reports
incorrectly populated it with a representative-row count. `counted_umis` and
`matrix_entries` describe the full input count map. Subset the emitted matrix and sum it to
obtain UMIs in a called-nucleus set.
Archive records, representative rows, UMI classes, and final collapsed UMIs
are distinct units and cannot be substituted into one another's fractions.

## Python

```python
from gravlax import Client, read_mex

report = Client().replay(
    "nuclei.aie", "annotation.aic", "raw-barcodes.tsv", "genefull",
    gene_full=True,
)
counts = read_mex("genefull")
```
