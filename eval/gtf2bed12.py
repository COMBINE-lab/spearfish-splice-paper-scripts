#!/usr/bin/env python3
"""gtf2bed12.py <gtf>: transcript models as BED12 (exon records grouped by transcript_id)."""
import sys, re, collections
tx=collections.OrderedDict()
for l in open(sys.argv[1]):
    if l.startswith('#'): continue
    p=l.rstrip('\n').split('\t')
    if len(p)<9 or p[2]!='exon': continue
    m=re.search(r'transcript_id "([^"]+)"',p[8])
    if not m: continue
    tx.setdefault(m.group(1),[p[0],p[6],[]])[2].append((int(p[3])-1,int(p[4])))
for t,(c,s,ex) in tx.items():
    ex.sort(); a=ex[0][0]; b=ex[-1][1]
    print(c,a,b,t,0,s,a,b,0,len(ex),','.join(str(y-x) for x,y in ex)+',',','.join(str(x-a) for x,y in ex)+',',sep='\t')
