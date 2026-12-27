# Archives of earlier versions

`tests/compatibility.rs` checks that archives written before the current layout keep giving the
results they gave then, and that new archives of the same reads agree with them.

- `reads.bam`, `genes.gtf`, `whitelist.txt`, `barcodes.tsv`: a small synthetic library, written by
  `make_reads.py` (then `samtools view --no-PG -b -o reads.bam reads.sam`).
- `global.aie`, `hybrid.aie`, `text.aie`, `fidelity.aie`: archives of these reads in the layout with
  codec `rans2`, written by the code of commit 6d092e8. The test lists their options.
- `hybrid-0.3.0.aie`, `text-0.3.0.aie`: archives with the options of `hybrid.aie` and `text.aie`,
  written by the released version 0.3.0. They have the current molecule layout, but a single section
  with all barcodes.
- `*.expected.txt`: all matrices that the same code counted from its archives. `global.aie` and
  `hybrid.aie` share `whitelist.expected.txt`. That code counted UMIs by the rule that is now
  `--umi-filter best-gene`.

Do not regenerate the archives or the expected results with newer code; that would defeat their
purpose.
