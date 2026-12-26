---
title: aie ingest-archive
description: Build the .aie index from a tagged, coordinate-sorted ingest BAM.
---

Build the `.aie` archive from a tagged, coordinate-sorted ingest BAM. This is the
one-time indexing step: after it completes, every replay and query runs from
the archive alone.

## Usage

```sh
aie ingest-archive [OPTIONS] --whitelist <WHITELIST> --out <OUT> <BAM>
```

```sh
aie ingest check align/Aligned.sortedByCoord.out.bam \
  --whitelist 3M-february-2018.txt \
  --chemistry 10x-3p-v3

aie ingest-archive align/Aligned.sortedByCoord.out.bam \
  --whitelist 3M-february-2018.txt \
  --junction-discovery per-library-two-pass \
  --junction-catalogue align/_STARpass1/SJ.out.tab \
  --alignment-chemistry 10x-3p-v3 \
  --terminal-tails \
  --out sample.aie
```

## Arguments

| Argument | Description |
|---|---|
| `<BAM>` | Tagged ingest BAM (`CR`/`UR`/`CY` tags, secondaries included, coordinate-sorted) |

## Options

| Option | Default | Description |
|---|---|---|
| `--whitelist <WHITELIST>` | required | 10x barcode whitelist (one 16 bp barcode per line) |
| `--out <OUT>` | required | Output `.aie` path |
| `--keep-uncorrected` | off | Also keep the molecules whose cell barcode cannot be corrected to the whitelist, in a separate part of the archive. Requires `--whitelist`. See [Uncorrected barcodes](#uncorrected-barcodes) |
| `--locus-gap <GAP>` | `2000` | Single-linkage gap (bp) for grouping reads into loci |
| `--zstd-level <LEVEL>` | `19` | zstd level for dictionaries and indexes. Molecules are entropy-coded without zstd, so the level affects neither their size nor ingest time much |
| `--chunk-mb <MB>` | `4` | Genomic chunk size in megabases — the size-vs-random-access granularity knob; the ingest report prints total size per setting |
| `--chunk-records <N>` | `262144` | Split a genomic chunk once it holds this many records; `0` never splits. Records with equal anchors stay together |
| `--umi-codec <CODEC>` | `cell-hybrid` | How to keep which UMIs of a cell are neighbours. `cell-hybrid` picks the smaller representation for every cell: its pairs of neighbouring UMIs, or the UMIs themselves. `global-edges` writes one list of all pairs, as Gravlax 0.2.3 and earlier did |
| `--umi-edges <SCOPE>` | `same-chrom` | Which neighbouring UMIs to keep: `all`, or only pairs with an alignment on the same chromosome (`same-chrom`), counting all alternatives of multimapped reads. The default for `global-edges` is `all`. See [Neighbouring UMIs](#neighbouring-umis) |
| `--umi-hamming <D>` | `1` | Largest number of mismatches between neighbouring UMIs, `1` or `2`; `2` requires `cell-hybrid` |
| `--genome <FASTA>` | — | Bind a reference for sequence-consulting queries by recording its exact identity and normalized per-contig BLAKE3 signature; its relationship to the alignment is caller-declared, not inferred |
| `--terminal-tails` | off | Apply the frozen forward-stranded 10x 3′ cDNA rule (forward trailing A / reverse leading T) and retain its sparse, sequence-free terminal-tail observable; this is not a chemistry-generic detector. See [The `.aie` format](/gravlax/format/#sparse-terminal-tail-evidence) |
| `--junction-discovery <MODE>` | `unspecified` | Record the alignment's junction source: `one-pass`, `per-library-two-pass`, `frozen-catalogue`, or `unspecified`; this is an explicit declaration, not an inference from `@PG` |
| `--junction-catalogue <PATH>` | — | Exact STAR-style junction table supplied to pass 2; for `per-library-two-pass`, this is the pass-1 output (normally `_STARpass1/SJ.out.tab` for STAR Basic), not pass 2's final `SJ.out.tab`. Required by `per-library-two-pass` and `frozen-catalogue`, forbidden for the other modes, and embedded with its digest and parsed data-row count. Gravlax verifies its bytes; its role in alignment is caller-declared |
| `--alignment-annotation <PATH>` | — | Hash an annotation supplied to the aligner or its index and record its path and caller-declared role |
| `--alignment-index-identity <TEXT>` | — | Record a caller-supplied content identity or reproducible locator for the aligner index; directories are not hashed implicitly |
| `--alignment-input <PATH>` | — | Hash one source-read or other aligner input and retain its locator; repeat in the aligner's original input order |
| `--alignment-log <PATH>` | — | Hash an aligner log that records resolved defaults and retain its locator |
| `--alignment-chemistry <TEXT>` | — | Record the caller-declared library chemistry used for alignment and strand interpretation |
| `--geometry-fidelity` | off | Retain every distinct accepted unique-read geometry with its exact read multiplicity, instead of two coordinate-extreme representatives per junction chain. See [When to use geometry fidelity](#when-to-use-geometry-fidelity) |
| `--report-format <FORMAT>` | — | Opt in to a versioned `text`, `tsv`, or `json` operation report |
| `--report-output <PATH>` | stdout | Atomically publish the report without replacing an existing file; requires `--report-format` |

## Notes

- The archive representation leaves downstream annotation choice open, but
  alignment provenance still matters. For discovery-oriented use, an
  annotation-free alignment can learn junctions from the same library with a
  two-pass run; declare that run with `per-library-two-pass` and preserve its
  pass-1 junction table. If an annotation was supplied to alignment or index
  construction, record it with `--alignment-annotation` so later comparisons
  can distinguish retained evidence from evidence the aligner never emitted.
  Secondary alignments are evidence — do not filter them. `aie ingest check`
  scans the BAM and whitelist before this longer build.
- `per-library-two-pass` means the embedded catalogue came from pass 1 of this
  library. `frozen-catalogue` means an already fixed external catalogue was
  reused, for example a junction seed written by `aie ingest junctions` and
  aligned with `aie ingest recipe --junction-seed ... --one-pass`; the recipe
  prints the matching declaration. Gravlax verifies the supplied file's current bytes but relies on the
  caller for that relationship; it does not infer either mode from the BAM
  header.
- Barcode correction runs here, against the whitelist, using an
  annotation-independent corrector. It is fixed in the index;
  re-correction under a different whitelist is the one replay the index
  cannot perform.
- The ingest report prints per-section byte accounting, which is also
  embedded in the archive footer (`aie dev debug` reprints it later).
- New archives use logical schema `gravlax.molecular-evidence.v2` inside the
  rooted v2 container, and the `context-rans-v3` molecule layout, which Gravlax
  0.2.3 and earlier refuse to open. Archives from those versions remain
  readable. Readers distinguish an absent optional capability from a capability
  that was evaluated and produced zero events.
- The same input, options, and Gravlax version give the same bytes, whatever the
  number of threads.

:::caution[Review provenance before sharing]
The archive records the path strings supplied to provenance options and the
BAM header's `@PG` command lines. They may contain user names, directories,
sample identifiers, or command arguments. The declared junction catalogue is
embedded exactly; source reads, annotations, and logs are represented by
identities and locators rather than copied into the archive.
:::

## Time and memory

Ingest reads the BAM once, on all threads, and splits molecules into groups of
cells that are reduced independently. With 24 threads and `--genome`, on a
shared 128-core AMD EPYC 9575F server:

| Library | Reads | Wall time | Peak memory | Archive |
|---|---|---|---|---|
| 10x 3′ PBMC 1k | 66.6M | 5.0 s | 1.6 GB | 76.7 MB |
| 10x 3′ PBMC 5k | 383.9M | 21 s | 5.4 GB | 385.7 MB |
| 10x 3′ glioblastoma | 250.7M | 15 s | 6.2 GB | 311.1 MB |
| 10x 3′ brain nuclei | 263.4M | 20 s | 5.8 GB | 442.1 MB |

Wall time by number of threads:

| Library | 1 | 2 | 4 | 8 | 16 | 24 | 32 | 64 |
|---|---|---|---|---|---|---|---|---|
| 10x 3′ PBMC 1k | 61 s | 31 s | 17 s | 9.2 s | 6.1 s | 5.0 s | 4.5 s | 4.1 s |
| 10x 3′ PBMC 5k | | | 87 s | 46 s | 27 s | 21 s | 18 s | 15 s |

Gravlax uses up to 24 threads unless `RAYON_NUM_THREADS` is set. More than 64
threads do not help. Memory grows slowly at first: PBMC 5k takes 4.7 GB with 4
threads, 5.8 GB with 32, and 8 GB with 64. The archive is the same for any
number of threads. The BAM should be on a fast local disk or in the page cache;
these files were in the page cache.

## Uncorrected barcodes

By default the archive holds the molecules of all barcodes that are in the
whitelist or can be corrected to it, whether or not they belong to a called
cell. Reads with other barcodes are left out. `--keep-uncorrected` keeps their
molecules too, under the barcode as it was read. This includes barcodes with
unknown bases (`N`) and those that are equally close to several listed ones.
Reads without a valid UMI are still left out.

These molecules go into a separate part of the same file. Replay and queries do
not see them unless they are given `--uncorrected`, and the rest of the archive
is the same as without the option, down to its
[identity](/gravlax/cli/archive-integrity/):

```sh
aie ingest-archive align.bam --whitelist 3M-february-2018.txt \
  --keep-uncorrected --out sample.aie

aie replay-rows sample.aie --uncorrected --gtf gencode.gtf --out-dir uncorrected/
aie query sample.aie --uncorrected region chr1:155234000-155236000

# Remove them again.
aie split-archive sample.aie --corrected smaller.aie
```

What it costs on the libraries of the [table above](#time-and-memory) and two
10x 5′ libraries:

| Library | Uncorrected barcodes | Their molecules | Archive without | Archive with |
|---|---|---|---|---|
| 10x 3′ PBMC 1k | 336,361 | 735,257 | 76.7 MB | 81.0 MB (+5.6%) |
| 10x 3′ PBMC 5k | 1,765,885 | 2,895,829 | 385.7 MB | 403.7 MB (+4.7%) |
| 10x 3′ glioblastoma | 1,260,073 | 2,385,631 | 311.1 MB | 324.5 MB (+4.3%) |
| 10x 3′ brain nuclei | 2,856,793 | 4,120,884 | 442.1 MB | 469.1 MB (+6.1%) |
| 10x 5′ mouse | 288,618 | 506,968 | 34.6 MB | 38.0 MB (+9.9%) |
| 10x 5′ human PBMC | 400,037 | 717,858 | 58.8 MB | 64.5 MB (+9.8%) |

Ingest of the four 10x 3′ libraries takes 6–11% longer and 3–13% more memory.
Replay and queries without `--uncorrected` do not read the additional data.

## Neighbouring UMIs

UMIs that differ in one base are often copies of one molecule, and replay merges
them once it knows their genes. The archive therefore keeps which UMIs of a cell
are neighbours. Cells hold so many UMIs that most neighbours have nothing to do
with each other. `--umi-edges same-chrom`, the default, drops pairs of UMIs
without alignments on a common chromosome. Replay only merges UMIs of the same
gene, so this does not change counts, provided that every gene of the annotation
lies on one chromosome. Use `--umi-edges all` for annotations that give genes of
different chromosomes one identifier, for example the two copies of a
pseudoautosomal gene.

The archive also keeps how the sequences of neighbouring UMIs are ordered, and
which UMIs repeat a single base. `aie replay-rows` uses both to count exactly as
STARsolo does. This takes 0.1–0.2% of the archive for
10x libraries and about 2% for Drop-seq and Parse, whose shorter UMIs have more
neighbours.

## When to use geometry fidelity

By default a UMI class stores each junction chain as a read count plus two
coordinate-extreme representatives. `--geometry-fidelity` (0.2.2) instead keeps
every distinct unique-read geometry once, with its exact multiplicity, inside
the same cell/UMI/locus record. Gene counting does not need it. Use it when a
downstream analysis depends on every read in a UMI class — the ambiguous
component of RNA velocity, or per-read geometry queries — and the storage
premium is acceptable.

Measured on 10x PBMC 5k (383.9M reads, GENCODE v49, 5,038 called cells) with the
rules `starsolo` and `best-gene` of [`--umi-filter`](/gravlax/cli/replay-rows/#umis-in-several-genes);
ingest took 21 and 22 s at 24 threads:

| Quantity | Default | `--geometry-fidelity` |
|---|---|---|
| Archive size | 385.7 MB (8.0 bits/read) | 492.1 MB (10.3 bits/read) |
| Gene deviation from STARsolo, `starsolo` / `best-gene` | 0.222% / 0.307% | 0.168% / 0.253% |
| RNA-velocity spliced deviation | 1.91% / 2.67% | 1.58% / 2.35% |
| RNA-velocity unspliced deviation | 0.84% / 0.86% | 0.82% / 0.85% |
| RNA-velocity ambiguous deviation | 5.81% / 6.13% | 4.30% / 4.67% |

Gene deviations are moved UMI mass, half of the summed absolute differences.
Velocity deviations are the full sum, relative to the UMIs of the component.

The archive grows by 28%. Gene counts barely move, so a workflow that only
replays Gene or GeneFull matrices gains little for that cost. The largest
change is the ambiguous velocity component, and even there representative
reduction accounts for only about a quarter of the 5.81% deviation; the rest
comes from alignment differences and no archive setting recovers it.

Older readers reject the `distinct-unique-geometries-v1` provenance rule, so an
archive built with this switch is not readable by pre-0.2.0 tools. The other
experimental ingest switches are described on
[The `.aie` format](/gravlax/format/#experimental-archive-improvements).

## Uniform operation report

Omitting `--report-format` preserves the established stdout report exactly.
With reporting enabled, stdout contains only the uniform report (or is empty
when `--report-output` is used). The `gravlax.archive.ingest-report.v1`
summary records molecule, class, dictionary, and byte totals; exact BLAKE3
identities for the BAM, whitelist, optional FASTA, and completed archive; and
all build parameters. It also reports the complete parsed alignment manifest,
terminal-tail availability and cardinalities, and every alignment/tail option.
Its `sections` table streams one row per archive section without buffering a
second copy of the section data.

The report path is checked before BAM extraction starts and is installed
atomically without replacing an existing path. It is deliberately separate
from `--out`: the archive remains the primary artifact.
