#!/usr/bin/env python3
"""Check the truth of a NanoSim set on a sample of reads.

  nanosim_check.py prep <reads.fa> <readtruth.tsv> <flanks.tsv> <transcripts.fa> <k> <out_prefix>
      Sample k reads (seed 11). Write <out>.seg.fa, the stated transcript interval of each (reverse-complemented
      for '-' reads), and <out>.mid.fa, the read without its flanks; both named by the read number.
  nanosim_check.py report <out_prefix> <gtruth.tsv> <genome.fa>
      Reads <out>.paf (minimap2 -c of mid.fa on seg.fa): how often the read's middle aligns to its own interval,
      end to end, and at which identity. Then compares the genome blocks of the truth with the interval, base by base.
"""
import random, statistics as st, sys
import pysam

COMP = str.maketrans("ACGTN", "TGCAN")


def rc(s):
    return s.translate(COMP)[::-1]


if sys.argv[1] == "prep":
    reads, truth, flanks, tfa, k, out = sys.argv[2:8]
    rows = [line.split("\t") for line in open(truth)]
    pick = set(random.Random(11).sample(range(len(rows)), int(k)))
    fl = {i: line.split("\t") for i, line in enumerate(open(flanks)) if i in pick}
    tx = pysam.FastaFile(tfa)
    with open(reads) as f, open(out + ".seg.fa", "w") as fs, open(out + ".mid.fa", "w") as fm, open(out + ".seg.tsv", "w") as ft:
        for i, name in enumerate(f):
            seq = f.readline().strip()
            if i not in pick:
                continue
            r, t, s, e = rows[i]
            assert r == name[1:].strip() == fl[i][0]
            seg = tx.fetch(t, int(s), int(e)).upper()
            ft.write(f"{r}\t{seg}\n")
            if r.split("|")[2] == "-":
                seg = rc(seg)
            fs.write(f">{i}\n{seg}\n")
            fm.write(f">{i}\n{seq[int(fl[i][1]):int(fl[i][2])]}\n")
else:
    out, gtruth, genome = sys.argv[2:5]
    n = sum(1 for _ in open(out + ".seg.tsv"))
    seen, ident, own, ends, both, shift = set(), [], 0, [0, 0], 0, {}
    for line in open(out + ".paf"):
        p = line.rstrip("\n").split("\t")
        if p[0] in seen or "tp:A:P" not in p[12:]:
            continue
        seen.add(p[0])
        if p[0] != p[5] or p[4] != "+":
            continue
        own += 1
        a = (p[2], p[7]) == ("0", "0"); b = (p[3], p[8]) == (p[1], p[6])
        ends[0] += a; ends[1] += b; both += a and b
        d = int(p[7]) - int(p[2]); shift[d] = shift.get(d, 0) + 1
        ident.append(int(p[9]) / int(p[10]))
    top = sorted(shift.items(), key=lambda x: -x[1])[:3]
    print(f"sampled {n}; middle aligned to its own interval, same strand: {own} ({100 * own / n:.1f}%)")
    print(f"  alignment reaches both starts: {100 * ends[0] / own:.1f}%, both ends: {100 * ends[1] / own:.1f}%, all four: {100 * both / own:.1f}%")
    print(f"  most frequent start offsets (interval - read): {top}")
    print(f"  identity matches/columns: median {100 * st.median(ident):.2f}%, mean {100 * st.mean(ident):.2f}%, min {100 * min(ident):.2f}%")
    want = dict(line.rstrip("\n").split("\t") for line in open(out + ".seg.tsv"))
    g = pysam.FastaFile(genome)
    same = found = 0
    for line in open(gtruth):
        r, chrom, strand, _, blocks = line.rstrip("\n").split("\t")
        if r not in want:
            continue
        found += 1
        s = "".join(g.fetch(chrom, *map(int, b.split("-"))) for b in blocks.split(",")).upper()
        same += (rc(s) if strand == "-" else s) == want[r]
    print(f"  genome truth: {found} of {n} sampled reads present; blocks spell the transcript interval exactly for {same}")
