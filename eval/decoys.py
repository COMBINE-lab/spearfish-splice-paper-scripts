#!/usr/bin/env python3
"""decoys.py <decoy dir> <reads dir>: what each mapper reports for reads that are not from the genome.
Per set, tool and annotation: reads in the set, reads with a hit, share, hits with a junction, hits with mapping
quality >= 5 and >= 30, and the median share of the read's bases inside the hit."""
import sys, glob, os, statistics
D, R = sys.argv[1], sys.argv[2]
n = {}
print("set\ttool\tann\treads\tmapped\tmapped_%\tspliced\tmapq>=5\tmapq>=30\tmedian_read_cover_%\tmedian_read_len")
for p in sorted(glob.glob(D + "/*.paf")):
    s, tool, ann, _ = os.path.basename(p).split(".")
    if s not in n:
        n[s] = sum(1 for l in open(f"{R}/human.{s}.fa") if l[0] == ">")
    best = {}
    for l in open(p):
        f = l.rstrip("\n").split("\t")
        if any(t in ("tp:A:S",) for t in f[12:]): continue
        cov = int(f[3]) - int(f[2]); spl = False
        for t in f[12:]:
            if t.startswith("cg:Z:"): spl = "N" in t
            elif t.startswith("bl:Z:") or t.startswith("ex:Z:"): spl = spl or "," in t
        # a target span much longer than the read span also marks a junction (exon-block output has no cg tag)
        spl = spl or (int(f[8]) - int(f[7])) - cov > 60
        if f[0] not in best or cov > best[f[0]][0]: best[f[0]] = (cov, int(f[1]), int(f[11]), spl)
    v = list(best.values())
    print(s, tool, ann, n[s], len(v), f"{100 * len(v) / n[s]:.3f}", sum(x[3] for x in v), sum(x[2] >= 5 for x in v),
          sum(x[2] >= 30 for x in v), f"{100 * statistics.median(x[0] / x[1] for x in v):.0f}" if v else "",
          int(statistics.median(x[1] for x in v)) if v else "", sep="\t")
