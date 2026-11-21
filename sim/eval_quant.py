#!/usr/bin/env python3
"""Compare transcript read-count estimates with simulation truth.

Usage: eval_quant.py <truth.tsv> <label>=<quant file> [...]

Truth: `spearfish simulate --truth` (transcript, length, reads, weight). Quant files:
`spearfish quant` output (transcript, length, reads) or oarfish `.quant` (tname, len,
num_reads); the counts column is the third. Transcripts absent from a quant file count as 0.
Metrics over all truth transcripts and over those with true reads > 0:
Spearman, Pearson on log(1 + count), MARD (mean |x - y| / (x + y), 0 when both are 0).
"""
import math
import sys


def load(path):
    d = {}
    with open(path) as f:
        next(f)
        for line in f:
            r = line.rstrip("\n").split("\t")
            d[r[0].split("|")[0]] = float(r[2])
    return d


def ranks(v):
    order = sorted(range(len(v)), key=lambda i: v[i])
    r = [0.0] * len(v)
    i = 0
    while i < len(v):
        j = i
        while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
            j += 1
        for k in range(i, j + 1):
            r[order[k]] = (i + j) / 2
        i = j + 1
    return r


def pearson(x, y):
    n = len(x)
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sx = math.sqrt(sum((a - mx) ** 2 for a in x))
    sy = math.sqrt(sum((b - my) ** 2 for b in y))
    return sxy / (sx * sy) if sx and sy else float("nan")


def metrics(t, e):
    spear = pearson(ranks(t), ranks(e))
    plog = pearson([math.log1p(a) for a in t], [math.log1p(b) for b in e])
    mard = sum(abs(a - b) / (a + b) if a + b > 0 else 0.0 for a, b in zip(t, e)) / len(t)
    return spear, plog, mard


truth = load(sys.argv[1])
print("method\tsubset\ttranscripts\tspearman\tpearson_log1p\tmard")
for arg in sys.argv[2:]:
    label, path = arg.split("=", 1)
    est = load(path)
    names = list(truth)
    t = [truth[n] for n in names]
    e = [est.get(n, 0.0) for n in names]
    for subset, idx in (("all", range(len(names))), ("expressed", [i for i in range(len(names)) if t[i] > 0])):
        tt, ee = [t[i] for i in idx], [e[i] for i in idx]
        s, p, m = metrics(tt, ee)
        print(f"{label}\t{subset}\t{len(tt)}\t{s:.4f}\t{p:.4f}\t{m:.4f}")
