#!/usr/bin/env python3
"""runs.py <paf>...: indel runs by length class in the base-level cg of primary records."""
import sys, re, collections
for p in sys.argv[1:]:
    c = collections.Counter()
    for l in open(p):
        if 'tp:A:P' not in l: continue
        cg = l[l.index('cg:Z:') + 5:]
        for n, t in re.findall(r'(\d+)([ID])', cg):
            n = int(n); c[(t, '1' if n == 1 else '2-4' if n < 5 else '5-9' if n < 10 else '10-19' if n < 20 else '20-59' if n < 60 else '60+')] += 1
    print(p.split('/')[-1], ' '.join(f'{t}[{k}]={c[(t,k)]}' for t in 'ID' for k in ('1','2-4','5-9','10-19','20-59','60+')))
