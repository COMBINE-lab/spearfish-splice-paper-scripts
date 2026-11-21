#!/usr/bin/env python3
"""paf2gtruth.py <paf with cg> <out.gtruth.tsv>: a reference alignment as a truth table (read, chrom, ., strand, blocks);
primary records only, whole reads."""
import re, sys
seen = set()
with open(sys.argv[2], 'w') as o:
    for l in open(sys.argv[1]):
        p = l.rstrip('\n').split('\t')
        if p[0] in seen or 'tp:A:P' not in p[12:]: continue
        cg = next((t[5:] for t in p[12:] if t.startswith('cg:Z:')), None)
        if cg is None: continue
        seen.add(p[0])
        blocks, a, r = [], int(p[7]), int(p[7])
        for n, op in re.findall(r'(\d+)([MIDN=X])', cg):
            n = int(n)
            if op in 'M=XD': r += n
            elif op == 'N': blocks.append((a, r)); r += n; a = r
        blocks.append((a, r))
        o.write(f"{p[0]}\t{p[5]}\t.\t{p[4]}\t{','.join(f'{x}-{y}' for x, y in blocks)}\n")
