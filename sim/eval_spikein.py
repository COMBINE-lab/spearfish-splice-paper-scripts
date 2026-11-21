#!/usr/bin/env python3
"""Spike-in quantification accuracy against known concentrations.

Usage: eval_spikein.py <spikein_truth.tsv> <set>[,<set>...] <label>=<quant> [...]

Truth from spikein_ref.py. Quant files: `spearfish quant` TSV (transcript, length, reads)
or oarfish `.quant` (tname, len, num_reads; GENCODE-style names cut at '|'). Per set:
  n          transcripts in the set
  detected   fraction with >= 1 estimated read
  spearman   rank correlation of estimated reads with concentration
  pearson    Pearson correlation of log(1 + reads) with log(concentration)
  mard       mean |e - t| / (e + t) after scaling the truth to the set's estimated total
  cv         coefficient of variation of the estimates (meaningful for equimolar sets)
"""
import math
import sys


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
    return sxy / (sx * sy) if sx > 0 and sy > 0 else float("nan")


truth_path, sets = sys.argv[1], sys.argv[2].split(",")
truth = {}
for line in open(truth_path):
    t, s, c = line.rstrip("\n").split("\t")
    if s in sets:
        truth.setdefault(s, {})[t] = float(c)

print("method\tset\tn\tdetected\tspearman\tpearson_log\tmard\tcv")
for arg in sys.argv[3:]:
    label, path = arg.split("=", 1)
    est = {}
    with open(path) as f:
        next(f)
        for line in f:
            r = line.rstrip("\n").split("\t")
            est[r[0].split("|")[0]] = float(r[2])
    for s in sets:
        tr = truth.get(s, {})
        txs = [t for t in tr if t in est]  # spike-ins absent from the reference are skipped
        e = [est.get(t, 0.0) for t in txs]
        c = [tr[t] for t in txs]
        n = len(txs)
        scale = sum(e) / sum(c) if sum(c) > 0 else 0
        mard = sum(abs(a - b * scale) / (a + b * scale) if a + b * scale > 0 else 0 for a, b in zip(e, c)) / n
        mean = sum(e) / n
        cv = math.sqrt(sum((a - mean) ** 2 for a in e) / n) / mean if mean > 0 else float("nan")
        sp = pearson(ranks(e), ranks(c))
        pl = pearson([math.log1p(a) for a in e], [math.log(b) for b in c])
        det = sum(a >= 1 for a in e) / n
        print(f"{label}\t{s}\t{n}\t{det:.3f}\t{sp:.4f}\t{pl:.4f}\t{mard:.4f}\t{cv:.3f}")
