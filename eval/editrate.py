#!/usr/bin/env python3
"""editrate.py <paf>...: edits (NM) per 100 alignment columns (M, =, X, I, D of cg), primary records."""
import re, sys
CG = re.compile(r'(\d+)([MIDN=XSH])')
for f in sys.argv[1:]:
    e = b = 0
    for l in open(f):
        p = l.rstrip('\n').split('\t')
        t = {x[:5]: x[5:] for x in p[12:]}
        if 'NM:i:' not in t or 'cg:Z:' not in t or t.get('tp:A:', 'P') != 'P': continue
        e += int(t['NM:i:']); b += sum(int(n) for n, o in CG.findall(t['cg:Z:']) if o in 'MID=X')
    print(f"{f.split('/')[-1]}\tedits per 100 alignment columns {100*e/max(b,1):.3f}")
