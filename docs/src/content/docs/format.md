---
title: The .aie format
description: What the evidence index stores, how it is laid out on disk, and the conditions for replay.
---

An `.aie` file is a single seekable container holding molecular evidence from
one fixed tagged alignment: every molecule's placement geometry, UMI
equivalence structure, and multimapping structure, plus the indexes that make
it queryable. The recommended workflow uses annotation-free alignment;
root-bound provenance records a caller declaration when the supplied alignment
used an annotation. This page describes the format at the level a user or tool author needs.

## Design principles

1. **Retained evidence is explicit.** The molecule payload
   summarizes read signatures with up to two span-extreme representatives per
   junction chain. Archive and BAM replay are byte-identical after this shared
   reduction; comparison with fresh STARsolo measures both the reduction and
   changes caused by annotation-aware alignment.
2. **Compression comes from structure the data actually has.** Some of the
   same structures also support indexed queries:
   - geometry → a **shape dictionary** of block-length/junction-offset
     vectors;
   - junctions → a **junction catalogue** with inverted postings (the
     junction-query index);
   - UMI values → an **adjacency graph** of equivalence classes and
     1-mismatch edges (19× smaller than storing the values, and replay
     accuracy *improves*, because merge decisions defer to replay time when
     the gene context is known);
   - multimapping → a **paralog pattern dictionary** (anchor-relative offset
     vectors, interned at 7.9× sharing; the pattern is also the equivalence
     class EM consumes);
   - genomic chunks and cell postings support region and APA scans without a
     whole-archive decode.
3. **Access is genome-major.** Replay is a sequential genome-ordered scan;
   junction/region/discovery queries are range reads; cell postings support scoped
   access. Complete-cell closure in GQ currently requires an explicit full scan.
4. **Evolution is explicit.** A versioned container and named sections allow
   optional evidence to be added. The current core is intentionally lossy:
   barcode correction is fixed at ingest, sequence and qualities are absent, and most
   chains retain two representatives rather than all reads.

## Container version and evidence schema

Two versions describe different layers of an archive:

- **Container v2** is the outer `AIE0` file layout. Its footer commits to the
  ordered section directory and every compressed section digest. Adding a named
  section therefore does not require a new container grammar.
- **`gravlax.molecular-evidence.v2`** is the logical schema written by current
  `ingest-archive`. It adds root-bound alignment provenance and can add the
  optional terminal-tail observable while leaving the ten core molecule streams
  unchanged.

A rooted archive can predate the logical v2 schema. `seal-archive` authenticates
the bytes of an older archive but does not invent provenance or evidence that was
not captured at ingest. Readers treat a missing capability as **unavailable**,
not as an observed count of zero. Unknown logical schemas and partial capability
section sets are errors.

## What is stored per molecule

The core representation stores *quotients* rather than identities —
annotation-dependent processing never consumes raw values, only relations
among them:

- **Junction chains, two representatives each.** Unique-mapping reads group
  into loci (single-linkage, 2 kb gap) and, within a locus, into junction
  chains keyed by absolute junction coordinates. Each chain stores its two
  representatives at the minimum and maximum under `(start, Reverse(end))`
  ordering, plus the chain read count. These are not global bounds on omitted
  ends and do not establish every intermediate aligned-block overlap;
  negative overlap predicates can therefore remain indeterminate. Chains are position-sorted and the span-minimum representative
  comes first, so the anchor offset of the first representative is implied
  and never stored.
- **UMI classes and their neighbours.** UMIs are stored as global (cell, value)
  equivalence classes plus the pairs within a cell that are one mismatch
  apart. Every collapse policy — 1MM tie-merging, multi-gene UMI filtering,
  velocity's cell-scoped intersection — is a function of these relations,
  applied at replay with the target annotation in hand. In very dense cells
  the UMIs themselves take less space than the pairs, and are stored instead.
  Two facts about the sequences are kept besides, because STARsolo's rule
  depends on them: how neighbouring UMIs are ordered, which decides ties, and
  which UMIs repeat a single base, which it ignores.
- **Cell-of-class, once per class.** The cell barcode is a pure function of
  the UMI class, so cell identity is stored once per class in a global
  section, not per molecule.
- **Splice chains, interned.** A read's footprint is a start, the introns it
  crosses, and its number of aligned bases. Reads crossing the same introns
  share one dictionary entry wherever they start, so the dictionary grows with
  the splicing that occurs in a sample and hardly with sequencing depth. The
  dictionary is ordered by position and indexed: a query about one junction or
  region reads the few blocks around it.
- **Paralog patterns, interned.** A multimapper's alternative placements are
  stored relative to its anchor — offsets, strand flips, and whether the shape
  is the same — in a dictionary shared across molecules and cells.

## Layout

```text
header         magic "AIE0", container version
provenance     canonical alignment manifest; optional exact junction catalogue
dictionaries   barcodes (largest cells first, in blocks of 8,192)
               chains (chromosome and introns, by position, in blocks of 2,048;
               each block also has its junctions → chunks, with support totals)
               paralog patterns (placements relative to the anchor)
               models (statistics that the entropy coder uses, archive-wide)
chunks         per 4 Mb genomic bin, split where data are dense: one part
               says which molecules there are, the other how they align
indexes        genomic range → chunk · junction → block of chains ·
               chunk → blocks of chains
cell-of-class  one cell id per UMI class, in sections of 65,536 classes that
               are divided into blocks of 8,192
optional tail  sparse tail route index · one event list per selected core chunk
graph          UMI classes of a cell that are one mismatch apart
optional part  molecules with uncorrected barcodes: all of the above, once more
footer         section directory (name, offset, raw length, compressed length)
```

Molecules are coded value by value with an adaptive choice of statistics: the
probabilities used for a value depend on what precedes it. How far a read
starts behind the last one, for instance, is predicted from the gaps before it,
and its splice chain from what other reads at the same place did. The
[format specification](https://github.com/COMBINE-lab/gravlax/blob/main/docs-notes/format-spec.md)
describes every section.

Gravlax 0.2.3 and earlier wrote another layout, with whole footprints in a
`shapes` dictionary and ten separately compressed streams per chunk. Every
command still reads those archives and gives the same answers. The current
layout holds the same evidence in 26–56% fewer bytes, measured on eight
libraries: 26–31% on 10x 3′, 43–45% on 10x 5′, and more than half on Drop-seq and
Parse. Older versions of Gravlax refuse to open it.

### Molecules with uncorrected barcodes

`ingest-archive --keep-uncorrected` also keeps the molecules whose cell barcode
cannot be corrected to the whitelist. They form a second part of the same file,
behind the other molecules. Each part is a complete archive with its own
dictionaries, indexes, and checksums:

- Commands use the corrected molecules and never read the others, unless they
  are asked to: `replay-rows --uncorrected`, `query --uncorrected`.
- The corrected part has the same identity with and without the second part, so
  collections and earlier results stay valid when it is added or removed.
- Damage to the molecules of one part is detected there and leaves the other
  part usable.
- [`split-archive`](/gravlax/cli/archive-integrity/#separate-the-two-parts-of-an-archive)
  writes either part to a file of its own without recompressing it.

See [Uncorrected barcodes](/gravlax/cli/ingest-archive/#uncorrected-barcodes) for
what this costs.

### Experimental archive improvements

These ingest switches are optional. The producer version recorded in
authenticated provenance changes across releases, so unchanged encoding does not
imply identical whole-file bytes or content roots.

- `--access-index` embeds root-authenticated `index.access` postings for repeated
  UMI classes, aligned-block tiles, and exact junctions in unique, direct and
  all-alternative placement scopes. `cooccur` can use these to avoid its previous
  mandatory whole-archive scan. Geometry postings select candidate chunks only;
  decoded molecular evidence still decides matches. `doctor --verify-content`
  reconstructs every posting and checks for omissions and extras. Construction
  and decoding currently limit this experimental index to ten million postings.
- `--chunk-records 4096` targets smaller access units within genomic bins. The
  default is 262,144 records; 0 never splits a bin. Equal-anchor records stay
  together, so this is not a hard record limit. More chunks cost space.
- `--geometry-fidelity` stores each distinct accepted unique-read geometry once
  with its exact read multiplicity, within its original cell/UMI/locus record.
  A single-geometry chain needs no additional geometry; exceptional multi-geometry
  chains become singleton geometry entries in the existing streams. This is a
  sparse replacement of the reduction, **not a separate geometry sidecar**.
  The provenance rule is `distinct-unique-geometries-v1`. It improves witnessed
  overlap and completeness and can change annotation assignment or velocity
  results. It does not recover sequences, qualities, corrected-away identities,
  absent alignments, or biological absence. Older readers reject the unfamiliar
  provenance rule. The direct-BAM replay reference accepts the same switch with
  `replay-rows --from-bam`.
  On 10x PBMC 5k it costs 28% more archive bytes (385.7 MB to 492.1 MB, 8.0 to
  10.3 bits per read) and moves the ambiguous RNA-velocity component from 6.13%
  to 4.67% deviation while leaving Gene counts near-unchanged; see
  [When to use geometry fidelity](/gravlax/cli/ingest-archive/#when-to-use-geometry-fidelity).
- `--compression-tuning` chose between encodings of the older layout. It is still
  accepted and has no effect.

For example, construct and fully validate an experimental archive with:

```sh
aie ingest-archive input.bam --whitelist barcodes.txt --out improved.aie \
  --access-index --chunk-records 4096 --geometry-fidelity
aie doctor improved.aie --verify-content
```

These switches do not change the outer container version. Benchmark archive plus
index bytes, ingest memory and latency, and actual query/replay workloads before
adopting them. Smaller access units are not automatically smaller archives or
faster whole-archive replay.

### Alignment provenance

Logical v2 archives contain `alignment.provenance`, canonical compact JSON with
schema `gravlax.alignment-provenance.v1`. It records:

- identities computed from the same held BAM and whitelist files that ingest
  consumed, plus the exact genome FASTA identity and normalized genome signature
  when `--genome` is supplied at ingest (the relationship to alignment remains a
  caller declaration);
- BAM `@PG` records in header order, marked as observations from the verified BAM;
- an explicit caller declaration of junction discovery as `one-pass`,
  `per-library-two-pass`, `frozen-catalogue`, or `unspecified`;
- the ordered identities and locators supplied with repeatable
  `--alignment-input`, and optional annotation, aligner log, index identity, and
  chemistry declarations;
- the Gravlax version and every effective molecule-reduction, chunking, codec,
  compression, and optional tail-extraction parameter.

The physical-layout values duplicated in `meta` (`chunk_bp`, `chunk_streams`,
and `codec`) must equal their provenance-manifest counterparts; opening or
inspecting a logical-v2 archive rejects any disagreement. `locus_gap` and
`zstd_level` are root-committed records of the construction settings, but the
finished archive does not independently reveal enough history to verify that
those declared settings were used.

Gravlax never infers junction-discovery mode from an `@PG` command line. A
`verified_from_consumed_bytes` status means Gravlax hashed stable bytes;
`verified_bam_header` means a value was read from that BAM header; and
`declared_by_caller` describes the asserted relationship between a verified file
and the earlier alignment run.

The currently bound reference is recorded separately in
`meta.genome_reference_binding`. Its `bound_by` field distinguishes an
ingest-time binding from a later `stamp-genome` operation, and it records the
verified FASTA identity, normalized signature, and contig-coverage check. A
later stamp never rewrites `alignment.provenance` and does not prove that its
FASTA was the reference used to create the BAM.

For two-pass modes, `alignment.junction-catalogue` stores the exact supplied
catalogue bytes. The manifest records its full-file BLAKE3 digest, byte length,
parsed nonblank/noncomment data-row count, and whether it is the same library's
pass-1 table or an externally frozen catalogue.

:::caution[Provenance can contain sensitive paths]
The manifest retains caller-supplied path strings and BAM `@PG` command lines.
Those values can include user names, directories, sample identifiers, or command
arguments. Inspect them before distributing an archive. Source-read, annotation,
and log contents are not embedded; their identities and locators are. A declared
junction catalogue is embedded exactly.
:::

### Sparse terminal-tail evidence

`--terminal-tails` evaluates the frozen rule
`forward-cdna-terminal-softclip-v1`. A qualifying uniquely mapped (`NH=1`),
primary, mapped, nonsupplementary record must have a corrected cell barcode and
UMI and:

- on the forward genomic strand, a trailing soft clip with at least 6 bases,
  at least 4/5 A, and a terminal A run of at least 4; or
- on the reverse genomic strand, a leading soft clip satisfying the same
  thresholds for T.

Hard clips and padding outside the terminal soft clip do not change which clip
is inspected. The cleavage anchor is the 0-based exclusive aligned end on `+`
and the 0-based inclusive aligned start on `-`. Qualification uses the exact
unsaturated clip counts with overflow-safe integer arithmetic. Duplicate
witnesses are ranked by exact unsaturated tail fraction, then terminal run,
then clip length.

Every qualifying read-level anchor survives the normal span-extreme molecule
reduction, including an anchor observed only on a middle read. Duplicate
witnesses are collapsed globally by `(chromosome, cleavage anchor, strand,
corrected cell, UMI class)`. Each resulting event is attached to a stable
serialized molecule-record ordinal, so terminal predicates can participate in
same-record Boolean queries. When duplicate-key witnesses originated in
different molecule records, the event remains attached to the record containing
the strongest read-level signal selected by the ranking above; exact-signal ties
choose the first serialized record. The signal and its origin record are never
selected independently.

Multi-mapping (`NH>1`) records are excluded because the v1 side section does
not bind a tail observation to one member of a placement pattern. Treating the
BAM-primary placement as an exact cleavage anchor would overstate what the
alignment establishes. Records without an explicit integer `NH=1` tag are also
excluded because unique placement cannot be established from this section.

The retained signal is deliberately bounded: clip length, matching-tail bases,
and terminal run each saturate at 31. Raw clipped sequence, base qualities,
and exact counts above 31 are not stored. “Lossless terminal-tail evidence” means
that every qualifying globally deduplicated cleavage-anchor key selected by this
versioned rule is retained. It does not mean preservation of exact raw counts,
clipped sequence, or base qualities.

The sparse encoding is:

```text
index.tail
  "TAILIDX1" · route_count(varint)
  repeated: chunk_delta · chrom · min_anchor · anchor_span
            · selected_molecules · event_count       (all varints)

tail.cN
  "TAILCHN1" · ordinary_chunk_molecules · selected_molecules · events
  repeated selected molecule:
    local_molecule_ordinal_delta · event_count        (varints)
    repeated event:
      cleavage_anchor_delta_from_molecule             (signed varint)
      signal                                           (little-endian u16)
```

Signal bit 15 is the genomic reverse-strand flag. Bits 10–14, 5–9, and
0–4 hold the three five-bit counts. Route, cardinality, coordinate-envelope,
chromosome, local molecule identity, and molecule/event strand agreement are
validated when the side section is read. `meta.terminal_tail` declares the rule,
unique-mapping alignment scope, thresholds, coordinate convention, total
selected molecules, events, and routed chunks. If that typed declaration is
absent, a tail query fails as unavailable;
only a present declaration with zero counts is a measured zero.

### Chunks are the access unit

A chunk covers 4 Mb of a chromosome or, where that would exceed 262,144 records,
a part of it. Chunks are self-contained given the dictionaries, and the
statistics of the entropy coder live in a dictionary section, so chunks decode
independently and in parallel. Gene-scale queries decode one or two chunks, and
queries that only need the identity of molecules decode half a chunk.

### Lazy open

Opening an index takes a few reads, for the header, section directory, and
chromosome table;
dictionaries load on first use and cell-of-class blocks are decoded
individually as classes are touched. Open cost is **~10 ms, independent of
archive size**. Full replays decode chunks and cell-of-class blocks in
parallel.

### Compatibility fields

`meta` records the stream layout (`chunk_streams`), cell-of-class section size
(`coc_block`), and codec generation (`codec`). Readers **must refuse** values
they do not understand rather than misread the file — the format versions
forward, never silently.

## Size and fidelity

Across four 10x datasets (blood, tumor, brain nuclei; 66.6M–383.9M reads),
the index costs **8–13 bits per input read**:

| artifact | typical size (66.6M-read PBMC) | vs index, all four |
|---|---|---|
| FASTQ (R1+R2) | 5.0 GB | 43–69× |
| BAM (all tags) | 4.2 GB | 37–55× |
| CRAM 3.1 (archive mode, all tags) | 1.40 GB | 12–18× |
| **evidence index (`.aie`)** | **76.7 MB** | — |

Section sizes are available from the container directory, and `aie dev debug`
reports how many bytes each kind of value takes.

## Observable format properties

- **Round-trip**: write → read → identical molecule set, bit for bit.
- **Equivalent replay inputs**: replay-from-archive and replay-from-BAM produce
  **byte-identical matrices** after the shared molecule reduction.
- **Equivalent execution modes**: bounded archive replay and eager archive replay
  produce the same result,
  including UMI classes whose evidence crosses physical chunk boundaries.
- **Fresh-pipeline comparison**: replay from fixed annotation-free alignments
  is distinct from running a fresh annotation-aware alignment. Dataset-specific
  differences between those workflows are reported separately.
