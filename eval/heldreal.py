#!/usr/bin/env python3
"""heldreal.py <full.bed12> <reduced.bed12> <paf>...: real reads mapped with the reduced annotation.
Junctions reported outside the reduced annotation: how many, and how many of them the full annotation holds."""
import sys
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from eval_splice import read_alignments
def load(p):
    a = set()
    for l in open(p):
        f = l.rstrip('\n').split('\t')
        if len(f) < 12: continue
        st = int(f[1]); sz = [int(x) for x in f[10].split(',') if x]; bs = [int(x) for x in f[11].split(',') if x]
        for i in range(len(sz) - 1): a.add((f[0], st + bs[i] + sz[i], st + bs[i + 1]))
    return a
full, red = load(sys.argv[1]), load(sys.argv[2])
for p in sys.argv[3:]:
    tot = inred = nov = val = 0; seen = set()
    for r, c, strand, s, e, introns in read_alignments(p):
        if r in seen: continue
        seen.add(r)
        for j in introns or []:
            k = (c, j[0], j[1]); tot += 1
            if k in red: inred += 1
            else:
                nov += 1; val += k in full
    print(f'{p.split("/")[-1]:22s} junctions {tot}  in given annotation {100*inred/tot:.2f}%  outside it {nov}, of which withheld-annotated {val} ({100*val/max(nov,1):.1f}%)')
