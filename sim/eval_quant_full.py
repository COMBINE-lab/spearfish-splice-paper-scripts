#!/usr/bin/env python3
"""evalfull.py <ids/planned.tsv> <counts.tsv> label=quant...: truth over every annotated transcript (0 where no read
was simulated). Spearman over all transcripts; MARD over all, over those with true reads, and over those with true or
estimated reads (>= 0.5); false positives: estimated >= 1 read where the truth is 0."""
import sys, math
def load(p, col=2):
    d={}
    with open(p) as f:
        next(f)
        for l in f:
            r=l.rstrip("\n").split("\t"); d[r[0].split("|")[0]]=float(r[col])
    return d
def ranks(v):
    o=sorted(range(len(v)), key=lambda i:v[i]); r=[0.0]*len(v); i=0
    while i<len(v):
        j=i
        while j+1<len(v) and v[o[j+1]]==v[o[i]]: j+=1
        for k in range(i,j+1): r[o[k]]=(i+j)/2
        i=j+1
    return r
def pearson(x,y):
    n=len(x); mx,my=sum(x)/n,sum(y)/n
    sxy=sum((a-mx)*(b-my) for a,b in zip(x,y)); sx=math.sqrt(sum((a-mx)**2 for a in x)); sy=math.sqrt(sum((b-my)**2 for b in y))
    return sxy/(sx*sy) if sx and sy else float("nan")
ids=list(load(sys.argv[1])); cnt=load(sys.argv[2]); t=[cnt.get(n,0.0) for n in ids]
mard=lambda idx,e: sum(abs(t[i]-e[i])/(t[i]+e[i]) if t[i]+e[i]>0 else 0.0 for i in idx)/max(1,len(idx))
print("method\ttranscripts\texpressed\tspearman_all\tspearman_expr\tpearson_log1p\tmard_all\tmard_expr\tmard_union\tfalse_pos\treads_on_fp")
for a in sys.argv[3:]:
    lab,p=a.split("=",1); est=load(p); e=[est.get(n,0.0) for n in ids]
    ex=[i for i in range(len(ids)) if t[i]>0]; un=[i for i in range(len(ids)) if t[i]>0 or e[i]>=0.5]
    fp=[i for i in range(len(ids)) if t[i]==0 and e[i]>=1]
    print(f"{lab}\t{len(ids)}\t{len(ex)}\t{pearson(ranks(t),ranks(e)):.4f}\t{pearson(ranks([t[i] for i in ex]),ranks([e[i] for i in ex])):.4f}\t{pearson([math.log1p(x) for x in t],[math.log1p(x) for x in e]):.4f}\t{mard(range(len(ids)),e):.4f}\t{mard(ex,e):.4f}\t{mard(un,e):.4f}\t{len(fp)}\t{sum(e[i] for i in fp):.0f}")
