#!/usr/bin/env python3
"""tails.py <ours.paf> <tool=before.paf,after.paf>...: the reads that this work places at a spliced locus and another
tool places, unspliced, at a locus elsewhere (a gene against its processed copies), and where that tool places the
same reads once the poly(A) tails are cut from them (trimtails.py). Primary records. <ours.paf> is this work on the
reads as sequenced; before/after are the other tool on the reads as sequenced and on the cut reads."""
import os, sys, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from eval_splice import read_alignments
def load(p):
    d = {}
    for r, c, strand, s, e, introns in read_alignments(p):
        if r not in d and introns is not None: d[r] = (c, s, e, len(introns))
    return d
def over(x, y): return x[0] == y[0] and x[1] < y[2] and y[1] < x[2]
ours = load(sys.argv[1])
print("tool\tmapped_by_both\tdisputed\tdisputed_%\tafter:spliced_at_our_locus\t%\tafter:same_copy\t%\tafter:elsewhere\t%\tafter:unmapped\t%")
for a in sys.argv[2:]:
    name, files = a.split('='); fb, fa = files.split(','); b = load(fb); t = load(fa)
    both = [r for r in ours if r in b]
    disp = [r for r in both if ours[r][3] > 0 and b[r][3] == 0 and not over(ours[r], b[r])]
    k = collections.Counter()
    for r in disp:
        if r not in t: k['un'] += 1
        elif over(t[r], ours[r]) and t[r][3] > 0: k['ours'] += 1
        elif over(t[r], b[r]): k['copy'] += 1
        else: k['else'] += 1
    n = max(len(disp), 1)
    print(f"{name}\t{len(both)}\t{len(disp)}\t{100*len(disp)/max(len(both),1):.2f}\t" + "\t".join(f"{k[x]}\t{100*k[x]/n:.1f}" for x in ('ours', 'copy', 'else', 'un')))
