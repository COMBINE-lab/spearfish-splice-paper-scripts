#!/usr/bin/env python3
"""juncdiag.py <gtruth.tsv> <annotation.bed12> <paf> [examples.tsv]
With known junctions given: what the wrong junctions are, and what stands where a true one is missed.
False junction classes: annotated intron (wrong for this read) / both sites annotated, pair not /
one site annotated / neither. Missed true junction classes: read not mapped there / outside the
aligned span (read end) / a junction within 10 bases instead / spanned with no junction near /
other junction overlapping."""
import sys, collections
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))
from eval_splice import read_alignments
ann = set(); left = set(); right = set()
for l in open(sys.argv[2]):
    p = l.rstrip('\n').split('\t')
    if len(p) < 12: continue
    st = int(p[1]); sz = [int(x) for x in p[10].split(',') if x]; bs = [int(x) for x in p[11].split(',') if x]
    for i in range(len(sz) - 1):
        a, b = st + bs[i] + sz[i], st + bs[i + 1]
        ann.add((p[0], a, b)); left.add((p[0], a)); right.add((p[0], b))
truth = {}
for l in open(sys.argv[1]):
    r, c, ts, gs, b = l.rstrip('\n').split('\t')
    tb = [tuple(map(int, x.split('-'))) for x in b.split(',')]
    truth[r] = (c, [(tb[i][1], tb[i + 1][0]) for i in range(len(tb) - 1)], tb[0][0], tb[-1][1])
jo = {}
for l in open(sys.argv[3]):
    f = l.rstrip('\n').split('\t')
    if f[0] not in jo:
        jo[f[0]] = next((x[5:] for x in f[12:] if x.startswith('jo:Z:')), '')
fc = collections.Counter(); mc = collections.Counter(); fo = collections.Counter(); tot = 0; ok = 0; nt = 0
ex = open(sys.argv[4], 'w') if len(sys.argv) > 4 else None
seen = set()
for r, c, strand, s, e, introns in read_alignments(sys.argv[3]):
    if r in seen or r not in truth: continue
    seen.add(r)
    tc, tj, t0, t1 = truth[r]
    introns = introns or []
    if c != tc or e <= t0 or s >= t1:
        nt += len(tj); mc['read mapped elsewhere'] += len(tj); continue
    tset = set(tj); o = jo.get(r, '')
    for k, (a, b) in enumerate(introns):
        tot += 1
        if (a, b) in tset: ok += 1; continue
        if (c, a, b) in ann: k2 = 'annotated intron, not this read\'s'
        elif (c, a) in left and (c, b) in right: k2 = 'both sites annotated, pair is not'
        elif (c, a) in left or (c, b) in right: k2 = 'one site annotated'
        else: k2 = 'neither site annotated'
        near = any(abs(a - x) <= 10 and abs(b - y) <= 10 for x, y in tj)
        k2 += ' (within 10 of true)' if near else ''
        fc[k2] += 1
        if len(o) == len(introns): fo[(k2.split(' (')[0][:12], o[k])] += 1
        if ex: ex.write(f'F\t{k2}\t{r}\t{c}\t{a}\t{b}\t{o}\n')
    iset = set(introns)
    for (x, y) in tj:
        nt += 1
        if (x, y) in iset: continue
        if y <= s or x >= e: k2 = 'outside the aligned span (read end)'
        elif any(abs(a - x) <= 10 and abs(b - y) <= 10 for a, b in introns): k2 = 'a junction within 10 bases instead'
        elif any(a == x or b == y for a, b in introns): k2 = 'one site right, other elsewhere'
        elif any(a < y and b > x for a, b in introns): k2 = 'another junction overlaps'
        else: k2 = 'spanned, no junction'
        mc[k2] += 1
        if ex: ex.write(f'M\t{k2}\t{r}\t{c}\t{x}\t{y}\t{o}\n')
for r in truth:
    if r not in seen: nt += len(truth[r][1]); mc['read unmapped'] += len(truth[r][1])
print(f'junctions reported {tot}, right {ok} ({100*ok/tot:.2f}%), false {tot-ok}; true junctions {nt}, missed {sum(mc.values())} ({100*sum(mc.values())/nt:.2f}%)')
print('false junctions:'); [print(f'  {v:7d}  {k}') for k, v in fc.most_common()]
print('missed true junctions:'); [print(f'  {v:7d}  {k}') for k, v in mc.most_common()]
if fo:
    print('false by origin letter:', ', '.join(f'{k[0]}/{k[1]}={v}' for k, v in fo.most_common(16)))
