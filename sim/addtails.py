#!/usr/bin/env python3
"""addtails.py <sim.fa> <real.fq> <out.fa> <error rate> [seed]: give every simulated read a poly(A) tail. The lengths
are drawn from the tails found in the first 50,000 reads of a real cDNA set (as eval/trimtails.py finds them). A read
in the sense of its transcript ('+' in the third field of its name) gets A's at its end, an antisense read T's at its
start. Each tail base is, at the given rate, replaced, deleted or followed by an inserted base (a third each). Read
names are kept, so the truth of the untailed set applies."""
import sys, random
src, real, out, e = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]); rng = random.Random(int(sys.argv[5]) if len(sys.argv) > 5 else 1)
def best_run(s, ch):
    best = (0, 0, 0); cur = 0; st = 0
    for i, c in enumerate(s):
        if cur <= 0: cur = 0; st = i
        cur += 1 if c == ch else -3
        if cur > best[0]: best = (cur, st, i + 1)
    return best
lens = []
with open(real) as f:
    for k, l in enumerate(f):
        if k % 4 != 1: continue
        if k > 200000: break
        s = l.strip().upper(); w = min(200, len(s)); a = best_run(s[len(s) - w:], 'A'); t = best_run(s[:w], 'T'); b = max(a, t)
        if b[0] >= 15: lens.append(b[2] - b[1])
def tail(ch):
    o = []
    for _ in range(rng.choice(lens)):
        r = rng.random()
        if r < e / 3: o.append(rng.choice([c for c in 'ACGT' if c != ch]))
        elif r < 2 * e / 3: continue
        elif r < e: o.append(ch); o.append(rng.choice('ACGT'))
        else: o.append(ch)
    return ''.join(o)
n = tot = 0
with open(src) as f, open(out, 'w') as o:
    name = None; seq = []
    def flush():
        global n, tot
        if name is None: return
        s = ''.join(seq)
        if name.split('|')[2] == '+': t = tail('A'); s = s + t
        else: t = tail('T'); s = t + s
        n += 1; tot += len(t); o.write(f">{name}\n{s}\n")
    for l in f:
        if l[0] == '>': flush(); name = l[1:].strip(); seq = []
        else: seq.append(l.strip())
    flush()
lens.sort(); print(f"reads {n}, mean tail {tot/max(n,1):.1f}; real tails: {len(lens)} found, median {lens[len(lens)//2]}, 10% {lens[len(lens)//10]}, 90% {lens[9*len(lens)//10]}")
