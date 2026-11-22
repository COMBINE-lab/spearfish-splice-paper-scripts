#!/usr/bin/env python3
"""trimtails.py <reads.fq> <out.fq> [min_score=15] [window=200]: cut the poly(A) tail, and all that follows it, from
cDNA reads. The tail is the best run of A within the last <window> bases (or of T within the first, for a read of the
other strand), scored +1 per base of the run and -3 per other base; the better of the two is cut when it scores at
least <min_score>. Reads without such a run are written unchanged. Prints how many reads were cut and by how much."""
import sys
MIN = int(sys.argv[3]) if len(sys.argv) > 3 else 15; WIN = int(sys.argv[4]) if len(sys.argv) > 4 else 200
def best_run(s, ch):
    """(score, start, end) of the best-scoring run of ch in s"""
    best = (0, 0, 0); cur = 0; st = 0
    for i, c in enumerate(s):
        if cur <= 0: cur = 0; st = i
        cur += 1 if c == ch else -3
        if cur > best[0]: best = (cur, st, i + 1)
    return best
n = cut = bases = tail = 0
with open(sys.argv[1]) as f, open(sys.argv[2], 'w') as o:
    while True:
        h = f.readline()
        if not h: break
        s = f.readline().rstrip('\n').upper(); f.readline(); q = f.readline().rstrip('\n'); n += 1
        L = len(s); w = min(WIN, L)
        a = best_run(s[L - w:], 'A'); t = best_run(s[:w], 'T'); lo, hi = 0, L
        if max(a[0], t[0]) >= MIN:
            if a[0] >= t[0]: hi = L - w + a[1]; tail += a[2] - a[1]
            else: lo = t[2]; tail += t[2] - t[1]
            cut += 1; bases += L - (hi - lo)
        if hi - lo < 1: lo, hi = 0, 1
        o.write(f"{h}{s[lo:hi]}\n+\n{q[lo:hi]}\n")
print(f"reads {n}, cut {cut} ({100*cut/max(n,1):.1f}%), bases removed per cut read {bases/max(cut,1):.1f}, of which tail {tail/max(cut,1):.1f}")
