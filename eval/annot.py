#!/usr/bin/env python3
"""annot.py <junctions.bed12> <paf|sam>...: per file (primary records), reads mapped, reads spliced,
junctions, share of junctions that are annotated, annotated junctions per read, and share of spliced
reads whose junctions are all annotated."""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eval_splice import read_alignments
known = set()
for l in open(sys.argv[1]):
    p = l.rstrip('\n').split('\t')
    if len(p) < 12: continue
    st = int(p[1]); sz = [int(x) for x in p[10].split(',') if x]; bs = [int(x) for x in p[11].split(',') if x]
    for k in range(1, len(sz)):
        known.add((p[0], st + bs[k-1] + sz[k-1], st + bs[k]))
print("file\treads_mapped\tspliced_reads\tjunctions\tannotated_%\tannotated_per_read\tall_annotated_reads_%")
for f in sys.argv[2:]:
    n = sp = j = a = allok = 0; seen = set()
    for r, c, strand, s, e, introns in read_alignments(f):
        if r in seen or introns is None: continue
        seen.add(r); n += 1
        k = len(introns); ok = sum((c, x, y) in known for x, y in introns)
        sp += k > 0; j += k; a += ok; allok += (k > 0 and ok == k)
    print(f"{f.split('/')[-1]}\t{n}\t{sp}\t{j}\t{100*a/max(j,1):.2f}\t{a/max(n,1):.3f}\t{100*allok/max(sp,1):.2f}")
