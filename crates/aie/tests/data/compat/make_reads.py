#!/usr/bin/env python3
"""Write the synthetic library of this directory: genes.gtf, whitelist.txt, barcodes.tsv and reads.sam.

The reads are made up. They are few, but dense in what makes ingestion difficult: sequencing errors
in barcodes and UMIs, multimapped reads that cross chromosomes and strands, UMIs seen at several
loci, unmapped, supplementary and untagged records, and clipped poly(A) tails.
"""
import random

R = random.Random(20260912)
CHROMS = [("chr1", 200_000), ("chr2", 120_000), ("chrM", 16_000), ("scaffold_1", 9_000)]
READ = 91

# name: chromosome, strand, transcripts as 0-based half-open exons
GENES = {
    "G1": ("chr1", "+", [[(10_000, 10_400), (12_000, 12_150), (15_000, 16_200)],
                         [(10_000, 10_400), (15_000, 16_200)],
                         [(10_100, 10_400), (12_000, 12_130), (15_000, 15_600)]]),
    "G2": ("chr1", "-", [[(15_900, 17_000), (18_000, 18_300)]]),
    "G3": ("chr1", "+", [[(60_000, 60_900), (64_000, 64_030), (66_000, 66_900)],
                         [(60_000, 60_900), (66_000, 66_900)]]),
    "G4": ("chr2", "-", [[(5_000, 5_800), (7_000, 7_200), (9_000, 9_500)]]),
    "G5": ("chr2", "+", [[(40_000, 42_000)]]),
    "G6": ("chrM", "+", [[(1_000, 2_600)]]),
    # Two copies of one gene and an inverted third one: their reads map to several places.
    "P1": ("chr1", "+", [[(100_000, 100_700), (101_000, 101_500)]]),
    "P2": ("chr2", "+", [[(80_000, 80_700), (81_000, 81_500)]]),
    "P3": ("chr2", "-", [[(100_000, 100_500), (100_800, 101_500)]]),
}


def bases(n):
    return "".join(R.choice("ACGT") for _ in range(n))


def miscall(text):
    at = R.randrange(len(text))
    return text[:at] + R.choice([b for b in "ACGT" if b != text[at]]) + text[at + 1:]


def write_gtf(path):
    with open(path, "w", newline="\n") as out:
        out.write("#!genome-build synthetic\n")
        for gene, (chrom, strand, transcripts) in GENES.items():
            for number, exons in enumerate(transcripts, 1):
                for i, (start, end) in enumerate(exons, 1):
                    out.write(
                        f"{chrom}\ttest\texon\t{start + 1}\t{end}\t.\t{strand}\t.\t"
                        f'gene_id "{gene}.1"; transcript_id "{gene}-{number}"; gene_name "Name{gene}"; '
                        f'exon_id "{gene}-{number}-{i}";\n')


def aligned(exons, offset, length):
    """Blocks of a read that starts `offset` bases into the exons."""
    blocks = []
    for start, end in exons:
        if offset >= end - start:
            offset -= end - start
            continue
        take = min(length, end - start - offset)
        blocks.append((start + offset, start + offset + take))
        length -= take
        offset = 0
        if not length:
            break
    return blocks


def cigar(blocks, clip, reverse):
    """CIGAR of the blocks, now and then with a small indel, and the number of read bases."""
    ops, used = [], 0
    for i, (start, end) in enumerate(blocks):
        if i:
            ops.append((start - blocks[i - 1][1], "N"))
        n = end - start
        if n > 40 and R.random() < 0.04:
            kind = R.choice("ID")
            ops += [(20, "M"), (2, kind), (n - 20 - (2 if kind == "D" else 0), "M")]
            used += n + (2 if kind == "I" else -2)
        else:
            ops.append((n, "M"))
            used += n
    if clip:
        ops.insert(0, (clip, "S")) if reverse else ops.append((clip, "S"))
    return "".join(f"{n}{op}" for n, op in ops), used + clip


def main():
    write_gtf("genes.gtf")
    # Some listed barcodes are one or two errors apart, so corrections can be ambiguous.
    listed = [bases(16) for _ in range(48)]
    listed += [miscall(b) for b in listed[:6]] + [miscall(miscall(b)) for b in listed[6:10]]
    listed = sorted(set(listed))
    cells = R.sample(listed, 36)
    with open("whitelist.txt", "w", newline="\n") as out:
        out.write("\n".join(listed) + "\n")
    # The tagged barcodes are names of unequal length.
    names = {b: f"{b[:8]}_{b[8:]}" if i % 5 else f"{b[:6]}-well{i}" for i, b in enumerate(listed)}
    with open("barcodes.tsv", "w", newline="\n") as out:
        out.write("\n".join(sorted(listed) + sorted(names.values())) + "\n")

    umis = [bases(12) for _ in range(500)]
    umis += [miscall(u) for u in umis[:120]] + ["A" * 12]
    records = []
    genes = list(GENES)
    order = {name: i for i, (name, _) in enumerate(CHROMS)}
    serial = 0
    for _ in range(1700):
        cell = cells[min(int(R.expovariate(0.12)), len(cells) - 1)]
        gene = R.choice(genes)
        chrom, strand, transcripts = GENES[gene]
        exons = R.choice(transcripts)
        if R.random() < 0.2:  # an unspliced molecule
            exons = [(exons[0][0], exons[-1][1])]
        total = sum(end - start for start, end in exons)
        umi = R.choice(umis)
        base = R.randrange(max(1, total - READ))
        antisense = R.random() < 0.05
        for _ in range(min(9, 1 + int(R.expovariate(0.7)))):
            serial += 1
            length = READ if R.random() < 0.9 else R.randrange(25, READ)
            offset = min(max(0, base + R.randrange(-60, 60) * R.randrange(2)), total - length)
            blocks = aligned(exons, offset, length)
            reverse = (strand == "-") != antisense
            clip = 0
            if R.random() < 0.15:
                clip = R.randrange(4, 30)
            raw_cell = cell
            if R.random() < 0.08:
                raw_cell = miscall(cell)
            if R.random() < 0.02:
                at = R.randrange(16)
                raw_cell = cell[:at] + "N" + cell[at + 1:]
            if R.random() < 0.03:
                raw_cell = bases(16)
            raw_umi = miscall(umi) if R.random() < 0.04 else umi
            if R.random() < 0.01:
                raw_umi = "N" + umi[1:]
            tags = [f"CR:Z:{raw_cell}", f"CY:Z:{''.join(R.choice('#-5AI') for _ in range(16))}",
                    f"UR:Z:{raw_umi}", f"XB:Z:{names[cell]}"]
            if R.random() < 0.01:
                tags = tags[1:3]
            name = f"r{serial}"
            if R.random() < 0.03:
                records.append((99, 0, f"{name}\t4\t*\t0\t0\t*\t*\t0\t0\t{'ACGT' * 5}\t*\tNH:i:0\t" + "\t".join(tags)))
                continue

            def add(chrom, blocks, reverse, hits, flag):
                text, size = cigar(blocks, clip, reverse)
                tail = ("T" if reverse else "A") * clip
                body = ("ACGT" * 40)[:size - clip]
                sequence = tail + body if reverse else body + tail
                nh = [] if hits == 1 and R.random() < 0.01 else [f"NH:i:{hits}"]
                records.append((order[chrom], blocks[0][0], "\t".join(
                    [name, str(flag + 16 * reverse), chrom, str(blocks[0][0] + 1),
                     "255" if hits == 1 else "3", text, "*", "0", "0", sequence, "*"] + nh + tags)))

            places = [(chrom, blocks, reverse)]
            if gene.startswith("P") and R.random() < 0.7:
                # The same offsets in the other copies; the third one is inverted.
                for other in ("P1", "P2", "P3"):
                    where, _, (copy, *_) = GENES[other]
                    if other == gene or R.random() < 0.2:
                        continue
                    shift = copy[0][0] - exons[0][0]
                    if "P3" in (gene, other):
                        axis = exons[0][0] + exons[-1][1]
                        moved = [(axis - e + shift, axis - s + shift) for s, e in reversed(blocks)]
                        places.append((where, moved, not reverse))
                    else:
                        places.append((where, [(s + shift, e + shift) for s, e in blocks], reverse))
            primary = R.randrange(len(places))
            for i, (where, where_blocks, where_reverse) in enumerate(places):
                add(where, where_blocks, where_reverse, len(places), 0 if i == primary else 256)
            if R.random() < 0.02:
                add("scaffold_1", [(500 + serial % 50, 560 + serial % 50)], False, 1, 2048)
            if R.random() < 0.01:
                add("scaffold_1", [(2_000, 2_091)], False, 1, 0)

    records.sort(key=lambda r: r[:2])
    with open("reads.sam", "w", newline="\n") as out:
        out.write("@HD\tVN:1.6\tSO:coordinate\n")
        for name, length in CHROMS:
            out.write(f"@SQ\tSN:{name}\tLN:{length}\n")
        out.writelines(record + "\n" for _, _, record in records)


main()
