# `.aie` molecular-evidence archive format

Gravlax writes a seekable, authenticated `.aie` v2 container. The archive stores corrected,
molecule-resolved genome-alignment evidence without gene, transcript, or exon annotations. A
compatible annotation can therefore be supplied later for quantification, discovery, or indexed
queries without repeating alignment and barcode/UMI correction.

This document distinguishes two versioned layers:

- **container version 2** defines section layout, content identity, and integrity; and
- the `meta` payload names the molecular layout: `context-rans-v3` with two parts per chunk, or
  the older `rans2` with ten streams per chunk.

Writers emit container v2 with the `context-rans-v3` layout. Readers also accept the earlier
seekable v1 container and the older layout, in any combination. Both layouts hold the same
evidence and give the same answers. They number cells, UMI classes and records differently, so
these internal numbers must not be compared between archives.

## Evidence model

The archive records the post-correction molecular abstraction used by Gravlax replay:

- an ordered chromosome dictionary and optional digest of the aligned reference genome;
- corrected cell barcodes;
- global UMI classes, and which classes of a cell are neighbours, that is, at most one mismatch
  apart (two with `--umi-hamming 2`);
- genome-ordered molecule records containing chromosome, strand, anchor, UMI class, and weights;
- one or two representative placements for each observed splice chain, expressed as a genomic
  start, the chain, and the number of aligned reference bases; and
- multimapper placements expressed with a dictionary of alternative placements relative to the
  anchor.

A *splice chain* is the ordered list of introns `(donor, acceptor)` that an alignment crosses, in
absolute coordinates. Chain, start and aligned length determine the aligned blocks: blocks end at
the donors, continue at the acceptors, and the last one ends when the length is used up. Reads that
cross the same introns share a chain wherever they start. When the reads of one chain have
different footprints, the stored representatives are the first under `(start, Reverse(end))`
ordering and the last; the chain weight records the number of reads. Multimapper patterns retain
the chromosome, displacement, orientation and geometry of every alternative.

The archive does not store gene assignments or transcript identifiers. It also does not claim to
reproduce a new annotation-aware alignment: replay interprets the fixed archived alignments under a
new annotation. Archive-backed and BAM-backed Gravlax replay are exact with respect to the same
post-correction molecular evidence, while comparison with a fresh aligner is a separate fidelity
measurement.

## Authenticated v2 container

All integer fields in the outer container are little-endian. Each payload is an independent zstd
frame.

```text
fixed header
  magic                 4 bytes: "AIE0"
  container version     u32: 2

section area, repeated in physical order
  name length           u8, nonzero
  UTF-8 name             name-length bytes
  raw length            u64
  compressed length     u64
  compressed payload    compressed-length bytes

section terminator      u8: 0

authenticated directory
  section count         u32
  for each physical section:
    name length + name
    physical offset     u64
    raw length          u64
    compressed length   u64
    compressed BLAKE3   32 bytes

footer                  44 bytes
  directory offset      u64
  directory root        32 bytes
  magic                 4 bytes: "AIED"
```

The directory root is a domain-separated BLAKE3 commitment to `AIE0`, container version 2, the
directory offset, and the exact directory bytes. It therefore commits section names, ordering,
physical offsets, raw and compressed lengths, and every compressed-payload digest. This is a
content commitment, not a publisher signature.

Opening a v2 archive verifies the footer and root, requires a contiguous canonical section layout,
and checks every directory entry against its inline section header. It does not read unrelated
payloads. When a section is selected, the reader hashes its exact compressed bytes, compares that
digest with the authenticated directory entry, and then performs bounded decompression to exactly
the declared raw length. `aie inspect-archive --verify-content` selects and verifies every payload.

The native archive identity is the directory root under the scheme `aie-directory-root-v2`.
Gravlax also derives an `aie-encoded-sections-v1` identity from the ordered section names, lengths,
and compressed-payload digests. This second identity intentionally excludes container offsets and
footer representation, so byte-preserving v1-to-v2 sealing retains the same encoded-evidence
identity.

### Molecules with uncorrected barcodes

An archive made with `ingest-archive --keep-uncorrected` has two parts. The main part holds the
molecules whose cell barcode is in the whitelist or was corrected to it. The other part, the
*uncorrected region*, holds the molecules whose barcode was not corrected, under the barcode as it
was read. Each part is a complete archive with its own `meta`, dictionaries, molecule chunks and
indexes, and nothing in one part refers to the other.

The sections of the region follow all sections of the main part, and their names start with
`uncorrected/`: `uncorrected/meta`, `uncorrected/c0`, and so on. Readers reject files in which a
section of the main part follows one of the region, or that have a region but no main part. The
`meta` section of the region also has `"cell_barcodes": "uncorrected"`.

The directory and its root cover the sections of both parts, so changing either part changes the
root in the footer. In addition, each part has its own identity: the directory root of a file with
the sections of only this part, under their names without the prefix and at the offsets they would
have there. Readers derive it from the directory, without reading payloads. It follows that

- the main part has the identity of the archive that ingest writes without `--keep-uncorrected`,
  and adding or removing the region does not change it;
- `aie split-archive` can write each part to a file of its own by copying compressed sections, and
  the native identity of that file is the identity of the part; and
- payload digests are checked per part. Damaged payloads in one part leave the other usable. The
  inline headers of the region are only compared with the directory when the region is opened, so
  damage there does not affect the main part either.

`inspect-archive`, collections, reports and `--verify-content` queries use the identity of the part
they read. Only `inspect-archive` and query plans refer to the root in the footer, as the identity
of the whole file. Earlier versions of Gravlax that read the current molecule layout open such an
archive, use its main part, and report the root in the footer as its identity.

## Molecular sections

All integers are LEB128 varints unless stated otherwise; *signed* varints use zigzag coding.
Dictionaries are stored column by column, so that zstd sees similar values next to each other.

| Section | Contents |
|---|---|
| `meta` | JSON cardinalities and layout guards: molecule, class, cell, chain and pattern counts; `codec`, `chunk_streams`, `coc_block`, `barcode_block`; chunk width and record target; optional reference-genome signature and capabilities. |
| `chroms` | Newline-delimited chromosome names in archive identifier order. |
| `barcodes.N` | Barcodes of 8,192 cells each. Cells are ordered by descending number of records and then by barcode. |
| `chains.N` | Block `N` of the splice chains that records use, and the postings of its junctions. |
| `chains.alt` | Splice chains that only occur in alternative placements. |
| `index.chains` | Where every block begins, and which splice chains every chunk depends on. |
| `patterns` | Alternative placements of multimapped reads. |
| `models` | Typical aligned length, statistics of all columns, and frequencies of cells. |
| `cN` | Molecule chunk `N`. |
| `index.chunks` | Per chunk: chromosome, start, records, UMI classes introduced, maximum anchor minus start, distinct cells. |
| `index.access` | Optional routes of `--access-index`. |
| `coc.N` | Cell of each of 65,536 UMI classes, and which classes begin a run. |
| `index.tail`, `tail.cN` | Optional terminal tails. |
| `umi.hybrid` or `edges` | Neighbouring UMIs; exactly one of the two. |

Junctions are not listed separately. They are the distinct introns of the chains that records use,
sorted by chromosome, donor and acceptor; their postings follow that order. Genomic coordinates are
zero-based. Region intervals are half-open; junction donor and acceptor values are the boundaries
between adjacent aligned blocks.

### `barcodes.N`

Every section holds the barcodes of `meta.barcode_block` consecutive cells, the last one what
remains, and can be decoded alone. Large cells come first, so a query that reports a few cells
usually needs `barcodes.0` and little else. Archives written by Gravlax 0.3.0 have no
`meta.barcode_block`, and hold all barcodes in one section, `barcodes`, of the same encoding.

A barcode is read as a number whose digits are its characters. Each position has its own alphabet,
the characters that occur there, so this covers nucleotide barcodes as well as combinatorial ones
with separators and suffixes. Shorter barcodes are padded with NUL. If all barcodes have 16 bases,
every alphabet is `ACGT` whether or not each base occurs, and the numbers are the barcodes with two
bits per base.

```text
kind                  byte: 0 numbers, 1 text
barcodes, positions
per position          alphabet size, characters in ascending order
stretches
per stretch           length << 1 | sorted, then for sorted ones a byte k
bits                  least significant bit first, stretch after stretch
```

A sorted stretch holds its first number and then the gaps to the next ones minus one, each as a Rice
code: `gap >> k` zeros, a one, and the `k` low-order bits. Quotients of 24 and more are written as 24
zeros and the plain number. Other stretches hold plain numbers, whose width is that of the largest
number the alphabets allow. Kind 1 is for sets that would need more than 64 bits per barcode; it is
the raw length and a zstd frame of the newline-joined text. `meta.cell_barcode_encoding` is `names`
if barcodes are arbitrary text; without it every barcode has 16 bases.

### `chains.N`, `chains.alt` and `index.chains`

Chain identifier 0 stands for alignments without introns, and `k` for entry `k - 1` of a dictionary
with two parts. The first part lists the chains that records use, the second part those that only
occur in alternative placements. Each part is sorted by chromosome and introns and free of
duplicates. Sections `chains.N` hold 2,048 entries of the first part each, the last one what
remains, and `chains.alt` holds the second part.

```text
chains in the first part, chains altogether
introns per chain minus one
chromosome                 signed, minus that of the previous entry
first donor                minus that of the previous entry of the same chromosome and part
length of the first intron
per further intron         length of the exon before it, length of the intron
```

A block starts at the chromosome and first donor of its first entry. A junction belongs to the last
block that starts at or before the junction's own chromosome and donor, or to the first block. After
its chains, a block lists its junctions in coordinate order:

```text
number of stored placements that cross it
number of chunks
first chunk                signed, minus the first chunk of the previous junction
further chunks             differences
```

The chains that contain a junction may begin before its block. `index.chains` tells how far back to
look, and which entries the decoder of a chunk may refer to:

```text
chains in the first part
per block                  chromosome minus that of the previous block
                           first donor, signed, minus that of the previous block
                           blocks to go back for the chains with its junctions
per chunk                  first entry with a donor behind the start of the chunk,
                           signed, minus that of the previous chunk
                           number of entries that the chunk depends on
```

The entries that a chunk depends on include those that only serve as context. A reader that has
these entries, and treats the last of them as the end of the chromosome, decodes the chunk exactly
as with the whole dictionary. Chains are numbered relative to the position of a read, so the chunk
does not need to know which entries were left out.

### `patterns`

A pattern lists where else reads align, relative to the placement that a record holds.

```text
patterns
alternatives per pattern
per alternative            chromosome << 3 | form << 1 | opposite strand
per alternative            offset, signed
form 2                     splice chain minus one
forms 1 and 2              aligned length minus that of the anchor, signed
```

Form 0 has the blocks of the anchor, mirrored on the opposite strand; form 1 is unspliced; form 2
names a splice chain. The offset is `start(alternative) - start(anchor)` on the same strand and
`start(alternative) + end(anchor)` on the opposite strand. The latter stays constant when a read
moves along one copy of an inverted repeat, whereas the difference of the starts does not.

### `models`

Values are coded with rANS (64-bit state, 32-bit words) under distributions that depend on their
context. A value below 64 is its own token. Larger values share a token with values of the same
exponent and the same three leading mantissa bits (two from exponent 18 on), and their low-order
bits are stored as they are. The writer counts how often every token occurs in every context, joins
contexts of a column whose distributions are so similar that separate tables would not pay, and
stores the remaining tables once for the whole archive.

```text
typical aligned length
contexts, then runs of (table, number of contexts)
tables; per table          tokens, then (tokens skipped, frequency); sum 2^14
cell buckets; per bucket   frequency << 6 | log2(cells); sum 2^16
```

## Molecule chunks

Records are sorted by chromosome and anchor, then by cell. A chunk covers one bin of `chunk_bp`
(4,000,000 by default) or, when a bin holds more than `chunk_record_target` records (262,144 by
default), a part of it. Records with equal anchors are never separated. Chunks decode independently
given the dictionaries and `models`.

```text
UMI classes introduced, alignments, first pattern number
length and bytes of part 1       which molecule
length and bytes of part 2       its alignments
if pattern references are packed: raw length and a zstd frame
```

Part 1 can be decoded alone, which is all that class-level routing and tail queries need. Within a
part, values follow each other record by record, so that every value can be the context of later
ones.

| Part | Column | Value |
|---|---|---|
| 1 | `class` | 0 for a new class, otherwise the distance back from the next new one |
| 1 | `anchor` | distance from the previous anchor |
| 1 | `strand` | 1 for reverse |
| 1 | `children` | `3n - 3` for `n` splice chains, `3n - 2` for `n` multimapper signatures, `3n - 1` for `n` chains and also signatures, whose number minus one follows as `children.both` |
| 2 | `reads` | number of reads of a chain << 1 \| has a second representative |
| 2 | `span` | distance from the previous chain, or from the first representative to the second; the first chain starts at the anchor and has none |
| 2 | `chain.recent` | position in the list of the 31 chains most recently used by reads that start between the same two donors; 31 if not listed |
| 2 | `chain.rank` | otherwise the rank of the chain among those whose first donor lies ahead; 0 is unspliced |
| 2 | `length` | deviation from the typical aligned length, zigzag |
| 2 | `multi.*` | the same for multimapper signatures, and their pattern: 0 for the next new one, otherwise the distance back |

The contexts are defined once, by `Walk` in `crates/evidence-io/src/chunk.rs`. Counting, encoding and
decoding all run that code, so the three cannot disagree. Contexts and layout are frozen under the
codec name: a change of either needs a new name.

### `coc.N`

Classes are numbered by first appearance along the genome. A query needs the cells of a region's
classes, and those that first appeared elsewhere are scattered over many sections. Each section is
therefore divided into blocks of 8,192 classes that decode independently. It lists the length of
every block and then holds the blocks.

The new classes at one anchor form a *run* and are sorted by cell. A block holds the lengths of its
runs and then the cells. The order within a run carries no information, so the encoder draws the
order in which it stores the cells of a run from the state of the entropy coder, and the decoder,
which sorts them, returns those bits to the state. This saves `log2(n!)` bits for a run of `n`
different cells.

```text
the first class begins a run     byte
length and bytes of the runs     column `cell.runs` of `models`
cells                            rANS under the cell buckets, up to the end
```

### `umi.hybrid`

The classes of a cell are numbered in class order. For each cell the smallest of these forms is
chosen: no neighbours; a list of neighbouring pairs; the packed UMIs; or packed UMIs in which some
are given by their one mismatch to a recent one. With UMIs present, neighbours are computed when they
are needed. `--umi-edges same-chrom`, the default, only lists pairs whose alignments, including all
alternatives of multimapped reads, share a chromosome. UMIs are only merged within a gene, so counts
do not depend on it unless a gene of the annotation lies on several chromosomes.

```text
version               byte: 1 or 2
UMI length, largest number of mismatches between neighbours, scope (0 all, 1 same-chrom)
cells
per cell              byte 0: no neighbours
                      byte 1: pairs, then per pair (u, v) with u < v, in ascending order:
                              u minus the previous u; v minus the previous v, or minus u if u
                              is new, minus one
                      byte 2: 2 bits per base of every UMI
                      byte 3: a bit per UMI, the UMIs without the bit as in form 2, and 12 bits
                              for each of the others: distance to the similar UMI minus one (6),
                              position of the mismatch (4), XOR of the bases there minus one (2)
from version 2 on:
bytes of the order, order
UMIs that repeat a single base, their classes (deltas)
```

Counting like STARsolo needs to know two things about UMI sequences beyond who is a neighbour. UMIs
that repeat a single base are ignored, so their classes are listed. Among neighbours with equally
many reads the greater sequence wins, so the section tells how neighbours are ordered. Links between
neighbours divide the classes of a cell into groups, and only classes of the same group are ever
compared. For every group of a cell of form 1, by its first class, and every member after the first,
the order holds the number of earlier members with a smaller UMI, as a plain number of the fewest
bits that can hold the number of earlier members. The bits of each cell are padded to whole bytes.
Forms 2 and 3 have the UMIs, and form 0 has nothing to compare. `meta.umi_encoding` is
`cell-hybrid-v1` or `cell-hybrid-v2`.

`--umi-codec global-edges` writes one delta-coded list of pairs, `edges`, instead.

The `meta.codec`, `meta.chunk_streams`, and `meta.coc_block` fields are mandatory decoding guards.
A reader refuses an unfamiliar combination instead of interpreting bytes under a different
molecular layout.

## Older layout (`rans2`)

Gravlax 0.2.3 and earlier wrote this layout. It is still read by every command.

| Section | Contents |
|---|---|
| `cells`, `cell_names` | Barcodes packed as little-endian `u32` values; optional newline-delimited text barcodes. |
| `shapes` | Block vectors `(offset, length)` relative to the start; or `shapes.factored`. |
| `patterns` | Alternative placements; a flag elides the shape when it is that of the anchor. |
| `rans.tables` | Six archive-wide static rANS tables: five molecule value streams and the cell-of-class alternative codec. |
| `cN` | Ten length-prefixed streams: anchor, class, layout, chain weight, representative position and shape, multimapper position, shape, pattern and weight. |
| `coc.N` | A tag and delta-varints, rANS, or runs of absolute cell identifiers. |
| `index.chunks` | As above, but with the number of classes before the chunk instead of those introduced. |
| `index.junctions` | Coordinate-sorted junction catalogue `(chromosome, donor, acceptor)`. |
| `index.cellpost` | Molecule chunks of each cell. |
| `edges` | Neighbouring UMIs; empty if `umi.hybrid` is present. |

Shapes are whole footprints, so their number grows with sequencing depth, and shape and pattern
identifiers refer to the whole archive. In the current layout records are expanded to shapes chunk
by chunk, and those shape numbers mean nothing outside of the chunk.

## Indexed access

Ordinary replay walks `index.chunks` in genome order and releases bounded batches after global
UMI-class aggregation. A region query selects chunks by chromosome and anchor overlap. A junction
query uses `index.chains` to find the block of the junction, reads its candidate chunks there, and
checks the geometry of their records. In both cases only those blocks of `chains.N` are read that
the junction or the selected chunks depend on. Cell and group scopes are applied while reducing the
selected chunks, and only the blocks of `coc.N` that hold their classes are decoded. Of the
barcodes, a query reads the sections of the cells it reports; a scope that lists cells by barcode
needs all of them. Multimapper
patterns are loaded when the selected operation requires them, together with all splice chains.

Indexes route work but do not store query answers. Counts are recomputed from molecule records,
UMI classes, and adjacency edges. The same principle applies to optional federated shape routes in
`.aicollection`: they narrow the candidates for exact point and junction-set predicates but
never supply a count.

## Legacy v1 archives

Seekable v1 has the same named compressed molecular sections and a tail directory, but its
directory has neither per-payload digests nor a root commitment. The reader validates directory
entries against inline headers, but persistent content identity requires a complete file scan and
ordinary selected reads cannot authenticate an uncommitted payload.

```sh
# Report native and cross-container identities.
aie inspect-archive legacy.aie --json

# Copy compressed sections exactly into a new rooted v2 container.
aie seal-archive legacy.aie --out rooted.aie --json

# Authenticate the directory and verify every compressed payload.
aie inspect-archive rooted.aie --verify-content --json
```

`seal-archive` accepts only v1 input and refuses to overwrite its destination. It reads and bounded-
decodes every source frame, copies the compressed bytes without recompression, writes a canonical
v2 directory/footer, verifies every output payload, and requires the source and output
encoded-section identities to match. The source remains unchanged.

For v2, ordinary `inspect-archive` verifies the directory root and reports zero payload bytes read
for content identity; selected payloads are verified when used. For v1, inspection performs a
complete scan to derive its full-file and encoded-section identities. `--verify-content` is the
explicit whole-payload audit for either format.

## Validation and limits

Container readers reject unknown versions, empty or duplicate section names, noncanonical or
overlapping physical layouts, directory/header disagreement, truncation, trailing layout bytes,
unsafe section sizes or compression ratios, arithmetic overflow, root mismatch, and selected
payload digest mismatch. The v2 implementation limits the directory to 1,000,000 sections, each
raw section to 512 MiB, and each compressed section to 528 MiB; decompression is capped at the
declared raw length plus one byte.

Molecular decoders independently validate dictionary identifiers, stream cardinalities, varint and
rANS termination, coordinate arithmetic, class back-references, cell-of-class block lengths,
junction and chunk postings, and the layout fields in `meta`. Integrity failures are errors; they do
not produce partial biological results.

`aie doctor --verify-content` decodes everything and also checks what the indexes promise: the
number of records, classes and cells of each chunk, the junctions of each chunk and the number of
placements that support them, the postings of `index.access`, and that neighbouring UMIs belong to
one cell.
