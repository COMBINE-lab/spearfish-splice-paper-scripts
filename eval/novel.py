#!/usr/bin/env python3
"""novel.py <gtruth.tsv> <reduced annotation.bed12> <paf>: true junctions absent from the given annotation
(recall), and reported junctions absent from it (share that are true)."""
import sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from eval_splice import read_alignments
ann = set()
for l in open(sys.argv[2]):
    p = l.rstrip('\n').split('\t')
    if len(p) < 12: continue
    st = int(p[1]); sz = [int(x) for x in p[10].split(',') if x]; bs = [int(x) for x in p[11].split(',') if x]
    for i in range(len(sz) - 1): ann.add((p[0], st + bs[i] + sz[i], st + bs[i + 1]))
truth = {}
for l in open(sys.argv[1]):
    r, c, ts, gs, b = l.rstrip('\n').split('\t')
    tb = [tuple(map(int, x.split('-'))) for x in b.split(',')]
    truth[r] = (c, set((tb[i][1], tb[i + 1][0]) for i in range(len(tb) - 1)))
nt = sum(1 for c, js in truth.values() for j in js if (c, j[0], j[1]) not in ann)
hit = rep = good = 0; seen = set()
for r, c, strand, s, e, introns in read_alignments(sys.argv[3]):
    if r in seen or r not in truth: continue
    seen.add(r); tc, tj = truth[r]
    for j in introns or []:
        if (c, j[0], j[1]) in ann: continue
        rep += 1
        if c == tc and j in tj: good += 1
print(f'  novel: recall {100*good/nt:.2f} precision {100*good/max(rep,1):.2f} (true {nt}, reported {rep})')
