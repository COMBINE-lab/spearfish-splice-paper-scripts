#!/usr/bin/env python3
"""Rename Trans-NanoSim aligned reads to the benchmark convention and write their transcript truth.

Usage: nanosim_reads.py <sim_aligned_reads.fasta> <transcripts.fa.fai> <out.fa> <out.readtruth.tsv> <out.flanks.tsv> [max_reads]

NanoSim names a read <tx>_<pos>_aligned_<i>_<F|R>_<head>_<middle>_<tail>: <tx> is the transcript ID cut at
its first '.', <pos> the 0-based transcript offset of the sampled piece, <middle> its length on the transcript,
<head>/<tail> the lengths of the random flanks put before/after it. An R read is the reverse complement of
head + mutated piece + tail, so its flanks swap ends. The read sequence is kept whole (flanks included).

Output reads: r<i>|<versioned tx>|<+ or -: read strand on the transcript>|0|<transcript length>, as
pbsim_reads.py writes them (the fourth field is 0 there too; the interval is in the truth).
Output truth (input of `eval_splice.py truth`): read, transcript, start, end of the piece on the transcript
(0-based, half-open). Output flanks: read, start and end of the piece on the read as written, read length.
"""
import sys

src, fai, out_fa, out_tsv, out_flanks = sys.argv[1:6]
limit = int(sys.argv[6]) if len(sys.argv) > 6 else None
full = {}  # unversioned ID -> (versioned ID, length)
with open(fai) as f:
    for line in f:
        name, size = line.split("\t")[:2]
        if "_" in name:  # cannot be told from the fields NanoSim appends; a read of one fails below
            continue
        assert name.split(".")[0] not in full, name
        full[name.split(".")[0]] = (name, int(size))
n = 0
with open(src) as f, open(out_fa, "w") as fo, open(out_tsv, "w") as ft, open(out_flanks, "w") as fl:
    for head in f:
        seq = f.readline().strip().replace("U", "T")
        if n == limit:
            break
        tx, pos, kind, _, strand, h, mid, t = head[1:].strip().rsplit("_", 7)
        assert kind == "aligned" and strand in "FR", head
        tx, size = full[tx]
        pos, h, mid, t = int(pos), int(h), int(mid), int(t)
        assert 0 <= pos and pos + mid <= size, head
        lead = h if strand == "F" else t  # flank at the start of the read as written
        name = f"r{n}|{tx}|{'+' if strand == 'F' else '-'}|0|{size}"
        fo.write(f">{name}\n{seq}\n")
        ft.write(f"{name}\t{tx}\t{pos}\t{pos + mid}\n")
        fl.write(f"{name}\t{lead}\t{len(seq) - (h + t - lead)}\t{len(seq)}\n")
        n += 1
print(f"{n} reads", file=sys.stderr)
