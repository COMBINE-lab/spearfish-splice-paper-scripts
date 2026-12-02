#!/usr/bin/env python3
"""Make a PBSIM3 `--strategy trans` input (id, sense, antisense, sequence) with log-normal
abundances, plus the expected-truth TSV.

Usage: pbsim_input.py <transcripts.fa[.gz]> <n_reads> <seed> <out.transcript> <truth.tsv> [sigma | profile.quant]

With a profile (an oarfish .quant of a real sample: tname, len, num_reads) in place of sigma, a
transcript's weight is its estimated read count there, and transcripts absent from it or at zero
get no reads: the abundances are those of a real sample, not draws from a distribution.

Counts are Poisson draws around n_reads × weight / Σweight; half (binomially) antisense.
Truth TSV: transcript, length, reads (as drawn), weight. GENCODE IDs are cut at '|'.
"""
import gzip
import math
import random
import sys

fa, n, seed, out, truth = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
profile = None
try:
    sigma = float(sys.argv[6]) if len(sys.argv) > 6 else 1.5
except ValueError:
    sigma, profile = 0.0, {}
    with open(sys.argv[6]) as f:
        next(f)
        for line in f:
            t, _, x = line.rstrip("\n").split("\t")[:3]
            profile[t.split("|")[0]] = float(x)
rng = random.Random(seed)
opener = gzip.open if fa.endswith(".gz") else open
names, seqs, cur = [], [], []
with opener(fa, "rt") as f:
    for line in f:
        if line.startswith(">"):
            if cur:
                seqs.append("".join(cur))
            names.append(line[1:].split("|")[0].split()[0])
            cur = []
        else:
            cur.append(line.strip())
    if cur:
        seqs.append("".join(cur))
if profile is None:
    weights = [math.exp(rng.gauss(0, sigma)) for _ in names]
else:
    weights = [profile.get(n, 0.0) for n in names]
total = sum(weights)


def poisson(lam):
    if lam > 50:
        return max(0, int(round(rng.gauss(lam, math.sqrt(lam)))))
    l, k, p = math.exp(-lam), 0, 1.0
    while True:
        p *= rng.random()
        if p <= l:
            return k
        k += 1


with open(out, "w") as fo, open(truth, "w") as ft:
    ft.write("transcript\tlength\treads\tweight\n")
    for name, seq, w in zip(names, seqs, weights):
        c = poisson(n * w / total) if len(seq) >= 200 and w > 0 else 0
        anti = sum(rng.random() < 0.5 for _ in range(c))
        ft.write(f"{name}\t{len(seq)}\t{c}\t{w:.6f}\n")
        if c:
            fo.write(f"{name}\t{c - anti}\t{anti}\t{seq}\n")
