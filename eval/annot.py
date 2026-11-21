#!/usr/bin/env python3
"""annot.py <junctions.bed12> <paf>...: per PAF (primary records with cg), reads mapped, reads spliced,
junctions per read, share of junctions that are annotated, and annotated junctions per read."""
import re, sys
known = set()
for l in open(sys.argv[1]):
    p = l.rstrip('\n').split('\t')
    if len(p) < 12: continue
    st = int(p[1]); sz = [int(x) for x in p[10].split(',') if x]; bs = [int(x) for x in p[11].split(',') if x]
    for k in range(1, len(sz)):
        known.add((p[0], st + bs[k-1] + sz[k-1], st + bs[k]))
CG = re.compile(r'(\d+)([MIDN=X])')
print("file\treads_mapped\tspliced_reads\tjunctions\tannotated_%\tannotated_per_read\tall_annotated_reads_%")
for f in sys.argv[2:]:
    n = sp = j = a = allok = 0; seen = set()
    for l in open(f):
        p = l.rstrip('\n').split('\t')
        if p[0] in seen or any(t.startswith('tp:A:') and t != 'tp:A:P' for t in p[12:]): continue
        cg = next((t[5:] for t in p[12:] if t.startswith('cg:Z:')), None)
        if cg is None: continue
        seen.add(p[0]); n += 1
        cur = int(p[7]); k = ok = 0
        for m, op in CG.findall(cg):
            m = int(m)
            if op in 'MD=X': cur += m
            elif op == 'N':
                k += 1; ok += (p[5], cur, cur + m) in known; cur += m
        sp += k > 0; j += k; a += ok; allok += (k > 0 and ok == k)
    print(f"{f.split('/')[-1]}\t{n}\t{sp}\t{j}\t{100*a/max(j,1):.2f}\t{a/max(n,1):.3f}\t{100*allok/max(sp,1):.2f}")
