#!/usr/bin/env python3
"""disagree.py <genome.fa> <annotation.bed12> <reads.fq> <this work.paf> <minimap2.paf> [label]: inner junctions of
real reads on which two mappers, both given the annotation, differ.

A read counts when both mappers report it spliced at overlapping places. Within the span the two alignments share,
an intron of one mapper that the other does not report is paired with the one intron of the other mapper that it
overlaps (cases with more than one overlap are left out). Each pair is classed by which of its two introns is in
the annotation. For the pairs where exactly one is annotated, the read bases are asked: the spliced sequence of
each alignment, from 50 bases before the pair to 50 bases after it, is sought in the read (edit distance of the best
infix match), and the pair goes to the alignment with fewer edits.

One line, tab-separated: label, reads compared, pairs, both annotated, neither, then for "minimap2's annotated, ours
not" and for "ours annotated, minimap2's not": pairs; the unannotated intron has a canonical motif; both ends
within 10 bases; ours has fewer edits; equal; minimap2's has fewer edits. --header prints the column names."""
import sys, os, collections
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
COLS = ["set", "reads", "pairs", "both_annotated", "neither"] + [f"{c}_{k}" for c in ("mm2ann", "sfann") for k in
        ("pairs", "canonical", "near", "sf_fewer", "equal", "mm2_fewer")]
if sys.argv[1] == "--header":
    print("\t".join(COLS)); sys.exit()
from eval_splice import read_alignments
fa, bed, fq, pa, pb = sys.argv[1:6]; label = sys.argv[6] if len(sys.argv) > 6 else os.path.basename(pa)
FLANK = 50
fai = {}
for l in open(fa + ".fai"):
    n, L, off, lb, lw = l.split("\t"); fai[n] = (int(L), int(off), int(lb), int(lw))
G = open(fa, "rb")


def seq(c, s, e):
    L, off, lb, lw = fai[c]; s = max(0, s); e = min(L, e)
    if e <= s: return ""
    G.seek(off + s // lb * lw + s % lb); n = e - s
    return G.read(n + n // lb + 2).replace(b"\n", b"")[:n].decode().upper()


COMP = str.maketrans("ACGTN", "TGCAN")


def infix(p, t):
    """Least edit distance of p against any substring of t (Myers' bit-vector algorithm)."""
    m = len(p)
    if m == 0: return 0
    peq = {}
    for i, c in enumerate(p): peq[c] = peq.get(c, 0) | (1 << i)
    mask = (1 << m) - 1; top = 1 << (m - 1); pv = mask; mv = 0; score = m; best = m
    for c in t:
        eq = peq.get(c, 0); xv = eq | mv; xh = (((eq & pv) + pv) ^ pv) | eq
        ph = (mv | ~(xh | pv)) & mask; mh = pv & xh
        if ph & top: score += 1
        elif mh & top: score -= 1
        ph = (ph << 1) & mask; mh = (mh << 1) & mask
        pv = (mh | ~(xv | ph)) & mask; mv = ph & xv
        if score < best: best = score
    return best


known = set()
for l in open(bed):
    p = l.rstrip("\n").split("\t")
    if len(p) < 12: continue
    st = int(p[1]); sz = [int(x) for x in p[10].split(",") if x]; bs = [int(x) for x in p[11].split(",") if x]
    for k in range(1, len(sz)): known.add((p[0], st + bs[k - 1] + sz[k - 1], st + bs[k]))


def load(f):
    d = {}
    for r, c, strand, s, e, introns in read_alignments(f):
        if r in d or not introns: continue
        d[r] = (c, s, e, [tuple(i) for i in introns], strand)
    return d


A = load(pa); B = load(pb)
todo = collections.defaultdict(list); n = collections.Counter()
for r, a in A.items():
    b = B.get(r)
    if b is None or a[0] != b[0] or not (a[1] < b[2] and b[1] < a[2]): continue
    n["reads"] += 1; lo, hi = max(a[1], b[1]), min(a[2], b[2])
    ia = [i for i in a[3] if lo <= i[0] and i[1] <= hi]; ib = [i for i in b[3] if lo <= i[0] and i[1] <= hi]
    sa = [i for i in ia if i not in ib]; sb = [i for i in ib if i not in ia]
    for x in sa:
        ov = [y for y in sb if y[0] < x[1] and x[0] < y[1]]
        if len(ov) != 1 or sum(1 for z in sa if z[0] < ov[0][1] and ov[0][0] < z[1]) != 1: continue
        y = ov[0]; ka, kb = (a[0],) + x in known, (a[0],) + y in known; n["pairs"] += 1
        if ka and kb: n["both_annotated"] += 1
        elif not ka and not kb: n["neither"] += 1
        else: todo[r].append(("sfann" if ka else "mm2ann", x, y))


def motif(c, i):
    return seq(c, i[0], i[0] + 2) + seq(c, i[1] - 2, i[1]) in ("GTAG", "CTAC", "GCAG", "CTGC", "ATAC", "GTAT")


def spliced(x, g0, g1):
    """The spliced sequence of alignment x between genome positions g0 and g1."""
    c, s, e, introns = x[:4]; cuts = [s] + [v for i in introns for v in i] + [e]; out = []
    for k in range(0, len(cuts), 2):
        u, v = max(cuts[k], g0), min(cuts[k + 1], g1)
        if v > u: out.append(seq(c, u, v))
    return "".join(out)


with open(fq) as f:
    while True:
        h = f.readline()
        if not h: break
        s = f.readline(); f.readline(); f.readline(); r = h[1:].split()[0]
        if r not in todo: continue
        a, b = A[r], B[r]; rd = s.strip().upper().replace("U", "T")
        if a[4] == "-": rd = rd.translate(COMP)[::-1]
        lo, hi = max(a[1], b[1]), min(a[2], b[2])
        for cls, x, y in todo[r]:
            g0, g1 = max(lo, min(x[0], y[0]) - FLANK), min(hi, max(x[1], y[1]) + FLANK)
            ea, eb = infix(spliced(a, g0, g1), rd), infix(spliced(b, g0, g1), rd)
            n[cls + "_pairs"] += 1
            n[cls + "_canonical"] += motif(a[0], y if cls == "sfann" else x)
            n[cls + "_near"] += abs(x[0] - y[0]) <= 10 and abs(x[1] - y[1]) <= 10
            n[cls + ("_sf_fewer" if ea < eb else "_equal" if ea == eb else "_mm2_fewer")] += 1
print("\t".join([label] + [str(n[k]) for k in COLS[1:]]))
