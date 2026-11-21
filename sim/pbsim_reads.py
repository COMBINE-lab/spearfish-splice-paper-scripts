#!/usr/bin/env python3
"""Rename PBSIM3 reads with their origin from the MAF: `r<i>|<transcript>|<strand>|0|<len>`,
the convention of `spearfish simulate`, so eval_map.py works on them.

Usage: pbsim_reads.py <out.fa> <prefix> [<prefix> ...]

Each prefix is one PBSIM3 3.0.x run (`<prefix>.fq.gz` and `<prefix>.maf.gz`); read IDs
restart in every run, so each run's MAF is matched to its own FASTQ. For multi-pass runs
(HiFi), `<prefix>.ccs.fq.gz` holds `ccs` output: read `S/<zmw>/ccs` takes the origin of its
first subread `S/<zmw>/0` (the strand label is that subread's; CCS orientation may differ).
"""
import os
import gzip
import sys

out, prefixes = sys.argv[1], sys.argv[2:]
n = 0
with open(out, "w") as fo:
    for prefix in prefixes:
        origin = {}
        with gzip.open(prefix + ".maf.gz", "rt") as f:
            ref = None
            for line in f:
                if line.startswith("s "):
                    parts = line.split()
                    if ref is None:
                        ref = (parts[1], parts[5])  # transcript, its size
                    else:
                        origin[parts[1]] = (ref[0], parts[4], ref[1])  # read strand
                        ref = None
        ccs = os.path.exists(prefix + ".ccs.fq.gz")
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
                tx, strand, size = origin[rid]
                fo.write(f">r{n}|{tx}|{strand}|0|{size}\n{seq}\n")
                n += 1
print(f"{n} reads from {len(prefixes)} runs", file=sys.stderr)
