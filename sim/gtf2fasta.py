#!/usr/bin/env python3
"""gtf2fasta.py <genome.fa> <annotation.gtf>: spliced sequence of every transcript of the GTF, to stdout.

For a species whose annotation comes without a matching transcript FASTA. The header is the transcript_id alone.
"""
import re
import sys

genome, name = {}, None
for line in open(sys.argv[1]):
    if line.startswith(">"):
        name = line[1:].split()[0]
        genome[name] = []
    else:
        genome[name].append(line.strip())
genome = {k: "".join(v) for k, v in genome.items()}
exons, strand = {}, {}
for line in open(sys.argv[2]):
    f = line.rstrip("\n").split("\t")
    if line.startswith("#") or f[2] != "exon":
        continue
    t = re.search(r'transcript_id "([^"]+)"', f[8]).group(1)
    exons.setdefault(t, []).append((f[0], int(f[3]) - 1, int(f[4])))
    strand[t] = f[6]
comp = str.maketrans("ACGTNacgtn", "TGCANtgcan")
for t, ex in exons.items():
    s = "".join(genome[c][a:b] for c, a, b in sorted(ex)).upper()
    if strand[t] == "-":
        s = s.translate(comp)[::-1]
    print(f">{t}")
    for i in range(0, len(s), 80):
        print(s[i:i + 80])
