#!/usr/bin/env python3
"""mapq.py <work dir> [tools...]: what the mapping quality of a read's primary alignment says about its place.
For every simulated set (annotation-free runs in <work dir>/out) and tool: reads, primary alignments at the true locus
(same sequence, spans overlapping), and, at mapping quality >= 5, 10 and 30, the alignments at the true locus and
elsewhere. One record per read: the first that is not secondary (supplementary records of the same read are skipped).
Output (TSV): species, set, tool, reads, right, right5, wrong5, right10, wrong10, right30, wrong30."""
import sys, os
W = sys.argv[1]; tools = sys.argv[2:] or ["sf", "mm2"]
SETS = [f"{sp}.{s}" for sp in ("human", "mouse", "fly") for s in ("ont95", "ont90", "hifi", "ns_cdna", "ns_drna")]
print("species\tset\ttool\treads\tright\t" + "\t".join(f"right{q}\twrong{q}" for q in (5, 10, 30)))
for key in SETS:
    tp = f"{W}/truth/{key}.gtruth.tsv"
    if not os.path.exists(tp): continue
    T = {}
    for l in open(tp):
        f = l.rstrip().split("\t"); b = f[4].split(",")
        T[f[0]] = (f[1], int(b[0].split("-")[0]), int(b[-1].split("-")[1]))
    for tool in tools:
        p = f"{W}/out/{key}.{tool}.none.paf"
        if not os.path.exists(p): continue
        seen = set(); right = 0; c = {(q, ok): 0 for q in (5, 10, 30) for ok in (True, False)}
        for l in open(p):
            f = l.split("\t", 20)
            if f[0] in seen or "tp:A:S" in f[12:]: continue
            seen.add(f[0]); t = T.get(f[0])
            ok = bool(t and t[0] == f[5] and int(f[7]) < t[2] and int(f[8]) > t[1]); right += ok
            for q in (5, 10, 30):
                if int(f[11]) >= q: c[(q, ok)] += 1
        sp, s = key.split(".")
        print(sp, s, tool, len(T), right, *[c[(q, ok)] for q in (5, 10, 30) for ok in (True, False)], sep="\t")
