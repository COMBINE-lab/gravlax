---
title: Archive identity and sealing
description: Inspect authenticated archive identities, separate the parts of an archive, bring an archive to the current layout, and migrate legacy v1 containers to rooted v2.
---

`inspect-archive` reports the identity of an `.aie` archive. `seal-archive`
copies a legacy seekable v1 container into the authenticated v2 container
without decompressing, recompressing, or changing its encoded section
payloads. `split-archive` separates the molecules with corrected and with
uncorrected barcodes. `rewrite-archive` writes an archive again in the layout of
the current version.

## Inspect an archive

```sh
aie inspect-archive sample.aie
aie inspect-archive sample.aie --verify-content
```

Normal v2 inspection authenticates the directory/root and reports the
scheme-independent encoded-section identity. Payload digests are checked when
sections are selected. `--verify-content` additionally reads and verifies
every compressed payload. A v1 archive has no committed directory, so even
ordinary identity inspection requires one complete file scan.

Inspection also reports the archive's logical evidence capabilities. For a
current ingest it includes `gravlax.molecular-evidence.v2`, the full parsed
alignment-provenance manifest, and terminal-tail availability plus its event,
molecule, and routed-chunk counts. It also reports the current genome-reference
binding, including whether it was established at ingest or by `stamp-genome`.
It verifies an embedded junction catalogue's length, BLAKE3 digest, and parsed
row count against the manifest. Older archives state that alignment provenance
and terminal tails are **unavailable**, and label any genome signature as
legacy/unattributed;
inspection never guesses “one pass” or reports a missing tail section as zero.
An unknown logical schema, a declared section that is absent, an undeclared
capability section, or a side-section identity mismatch is an error.

If the archive was made with
[`--keep-uncorrected`](/gravlax/cli/ingest-archive/#uncorrected-barcodes), the
identities and sizes describe the part with corrected barcodes, as if it were a
file of its own. The other part is reported under `uncorrected_barcodes`, with its
own identities and sizes, its numbers of molecules and barcodes, and the size and
identity of the file as a whole. `--verify-content` checks both.

The human output and `--json` object remain available; both include these
capability fields.
For the shared result contract, use:

```sh
aie inspect-archive sample.aie --format json
aie inspect-archive sample.aie --verify-content \
  --format tsv --output sample.identity.tsv
```

`--format` accepts `text`, `tsv`, or `json`. `--output` requires `--format`,
is checked before the archive is opened, and atomically installs a complete
file without replacing an existing path. The
`gravlax.archive.inspect-report.v1` summary contains the native and
encoded-section identities, format and file sizes, verification mode, and
bytes read, together with the same logical-schema, alignment-provenance,
terminal-tail, and genome-reference-binding fields. The streamed `sections`
table carries exact raw and compressed byte counts. Machine-readable stdout
contains no progress text.

## Separate the two parts of an archive

```sh
# Drop the molecules with uncorrected barcodes.
aie split-archive sample.aie --corrected smaller.aie

# Write each part to a file of its own.
aie split-archive sample.aie --corrected smaller.aie --uncorrected other.aie
```

The parts are copied without recompression, and every payload is checked on the
way. The new files have the identities that `inspect-archive` reports for the
parts of the original: `smaller.aie` is the archive that `ingest-archive` writes
without `--keep-uncorrected`. Both files are ordinary archives that every command
accepts. The original stays unchanged, and existing files are not replaced.
`--json` prints a `gravlax.archive.split.v1` record with the identity and size of
each part.

## Bring an archive to the current layout

```sh
aie rewrite-archive old.aie --out new.aie
```

The archive is decoded completely and encoded again, with both of its parts if it
has two. This needs neither the alignments nor the reads, so they do not have to
be kept for later versions of Gravlax. The new archive has the records, cells, UMI
evidence, terminal tails, optional indexes and provenance of the old one, and it is
the file that `ingest-archive` would write now, except that its provenance still
names the version that read the alignments. Before the new file gets its name, it is
read back and compared with the source. The source stays unchanged, and existing
files are not replaced. `--json` prints a `gravlax.archive.rewrite.v1` record.

An archive that already has the current layout gives an identical file, which also
makes this a complete check of an archive: every record was decoded, and nothing in
the file remained unexplained. Collections have to be built again from the new
archives if their identities changed.

Archives of Gravlax 0.2 and earlier cannot be rewritten. They stay readable.

## Seal a legacy archive

```sh
aie seal-archive legacy.aie --out rooted.aie
aie seal-archive legacy.aie --out rooted.aie \
  --report-format json --report-output seal-report.json
```

The destination archive is always installed without replacement. Sealing
validates every legacy frame, copies its exact compressed bytes, builds and
authenticates the v2 directory, verifies the completed output, and checks
that its `aie-encoded-sections-v1` identity equals the source identity before
installation.

Omitting report flags preserves the established human output and `--json`
record. `--report-format text|tsv|json` selects the uniform
`gravlax.archive.seal-report.v1` result; `--report-output` publishes it
atomically without replacement. The report path is preflighted before the
archive conversion starts. Scientific and byte-accounting totals are result
data, while source/output paths and invocation choices remain provenance.

The archive and operation report have separate commit points. A report
publication error can occur after the already-verified archive has been
successfully installed; retrying must use a new report path and must not
re-run sealing against the occupied archive destination.
