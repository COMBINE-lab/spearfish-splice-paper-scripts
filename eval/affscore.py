#!/usr/bin/env python3
"""affscore.py <paf>...: total affine score of the primary alignments (match 2, mismatch -4, gap -(4 + 2 per base)), from cg and NM."""
import sys, re
for p in sys.argv[1:]:
    tot = 0; gaps = 0
    for l in open(p):
        if 'tp:A:P' not in l: continue
        nm = int(re.search(r'NM:i:(\d+)', l).group(1)); cg = l[l.index('cg:Z:') + 5:]
        mb = ib = g = 0
        for n, t in re.findall(r'(\d+)([MID])', cg):
            n = int(n)
            if t == 'M': mb += n
            else: ib += n; g += 1
        mis = nm - ib
        tot += 2 * (mb - mis) - 4 * mis - 4 * g - 2 * ib; gaps += g
    print(f'{p.split("/")[-1]:28s} score {tot}  gaps {gaps}')
