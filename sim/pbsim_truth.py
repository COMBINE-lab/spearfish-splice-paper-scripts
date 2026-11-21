#!/usr/bin/env python3
"""Exact simulated intervals for reads renamed by pbsim_reads.py.

Usage: pbsim_truth.py <reads.fa> <out.tsv> <prefix> [<prefix> ...]

pbsim_reads.py names reads r<i>|<tx>|<strand>|0|<transcript size>; the transcript interval the
read was sampled from is in the MAF. Each run's reads are matched to the FASTA by their sequence
(a run starts where its first read appears), and every read gets the reference interval of its
MAF record (CCS reads: their ZMW's first subread, which covers the same template). Output: read
name, transcript, start, end (0-based, half-open).
"""
import gzip
import os
import sys

fa, out, prefixes = sys.argv[1], sys.argv[2], sys.argv[3:]
runs = {}  # first read's sequence -> list of (start, end) in FASTQ order
for prefix in prefixes:
    span = {}
    with gzip.open(prefix + ".maf.gz", "rt") as f:
        ref = None
        for line in f:
            if line.startswith("s "):
                p = line.split()
                if ref is None:
                    ref = (int(p[2]), int(p[2]) + int(p[3]))
                else:
                    span[p[1]] = ref
                    ref = None
    ccs = os.path.exists(prefix + ".ccs.fq.gz")
    order, first = [], None
    with gzip.open(prefix + (".ccs.fq.gz" if ccs else ".fq.gz"), "rt") as f:
        while True:
            h = f.readline()
            if not h:
                break
            seq = f.readline().strip()
            f.readline()
            f.readline()
            rid = h[1:].split()[0]
            if ccs:
                rid = rid.rsplit("/", 1)[0] + "/0"
            order.append(span[rid])
            first = first or seq
    if order:
        runs[first] = order
cur, k, n = None, 0, 0
with open(fa) as f, open(out, "w") as fo:
    name = None
    for line in f:
        if line.startswith(">"):
            name = line[1:].strip()
            continue
        seq = line.strip()
        if cur is None or k == len(cur):
            cur, k = runs.pop(seq), 0
        s, e = cur[k]
        k += 1
        n += 1
        fo.write(f"{name}\t{name.split('|')[1]}\t{s}\t{e}\n")
print(f"{n} reads; {len(runs)} runs unused", file=sys.stderr)
