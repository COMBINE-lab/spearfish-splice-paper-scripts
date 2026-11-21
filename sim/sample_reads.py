#!/usr/bin/env python3
"""sample_reads.py <reads.fa|fq> <k> <out.fa>: k random reads (seed 11) as two-line FASTA, in file order."""
import random, sys

src, k, out = sys.argv[1], int(sys.argv[2]), sys.argv[3]
with open(src) as f:
    step = 4 if f.read(1) == "@" else 2
    f.seek(0)
    n = sum(1 for _ in f) // step
    pick = set(random.Random(11).sample(range(n), min(k, n)))
    f.seek(0)
    with open(out, "w") as fo:
        for i, line in enumerate(f):
            if i // step in pick and i % step < 2:
                fo.write(">" + line[1:].split()[0] + "\n" if i % step == 0 else line)
