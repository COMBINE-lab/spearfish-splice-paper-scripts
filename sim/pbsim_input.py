#!/usr/bin/env python3
"""Make a PBSIM3 `--strategy trans` input (id, sense, antisense, sequence) with log-normal
abundances, plus the expected-truth TSV.

Usage: pbsim_input.py <transcripts.fa[.gz]> <n_reads> <seed> <out.transcript> <truth.tsv> [sigma]

Counts are Poisson draws around n_reads × weight / Σweight; half (binomially) antisense.
Truth TSV: transcript, length, reads (as drawn), weight. GENCODE IDs are cut at '|'.
"""
import gzip
import math
import random
import sys

fa, n, seed, out, truth = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4], sys.argv[5]
sigma = float(sys.argv[6]) if len(sys.argv) > 6 else 1.5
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
weights = [math.exp(rng.gauss(0, sigma)) for _ in names]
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
        c = poisson(n * w / total) if len(seq) >= 200 else 0
        anti = sum(rng.random() < 0.5 for _ in range(c))
        ft.write(f"{name}\t{len(seq)}\t{c}\t{w:.6f}\n")
        if c:
            fo.write(f"{name}\t{c - anti}\t{anti}\t{seq}\n")
