#!/usr/bin/env python3
"""Read and alignment statistics side by side (one column per set), to compare simulated reads with real ones.

Usage: paf_realism.py <label>:<reads.fa|fq>:<reads_to_transcriptome.paf> ...      (minimap2 -c, primary records used)

Rows: reads, read length mean/median/N50, mapped %, length mean/median of the mapped reads, gap-compressed identity (1 - de) median/mean, BLAST-like
identity (matches / alignment columns) median/mean, mismatches/insertions/deletions per 100 alignment columns
(pooled), median share of the read that is aligned, median unaligned bases at the read start and end, share of
forward-strand alignments, fraction of the transcript covered (quartiles and share >= 0.9), and the median
fraction of the transcript missing at its 5' and 3' ends.
"""
import re, statistics as st, sys

CG = re.compile(r"(\d+)([MID])")


def stats(label, reads, paf):
    lens = []
    with open(reads) as f:
        fq = f.read(1) == "@"
        f.seek(0)
        for i, line in enumerate(f):
            if i % (4 if fq else 2) == 1:
                lens.append(len(line) - 1)
    lens.sort()
    half, acc, n50 = sum(lens) / 2, 0, 0
    for x in reversed(lens):
        acc += x
        if acc >= half:
            n50 = x
            break
    seen, mlen, gci, bli, qfrac, cov, miss5, miss3, lead, trail = set(), [], [], [], [], [], [], [], [], []
    cols = mis = ins = dele = fwd = 0
    with open(paf) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            t = {x[:2]: x[5:] for x in p[12:]}
            if t.get("tp") != "P" or p[0] in seen:
                continue
            seen.add(p[0])
            ql, qs, qe, tl, ts, te = int(p[1]), int(p[2]), int(p[3]), int(p[6]), int(p[7]), int(p[8])
            mlen.append(ql)
            i = d = 0
            for k, op in CG.findall(t["cg"]):
                if op == "I":
                    i += int(k)
                elif op == "D":
                    d += int(k)
            cols += int(p[10]); ins += i; dele += d; mis += int(t["NM"]) - i - d
            gci.append(1 - float(t["de"])); bli.append(int(p[9]) / int(p[10]))
            qfrac.append((qe - qs) / ql); cov.append((te - ts) / tl)
            miss5.append(ts / tl); miss3.append((tl - te) / tl)
            fwd += p[4] == "+"
            lead.append(qs if p[4] == "+" else ql - qe); trail.append(ql - qe if p[4] == "+" else qs)  # in transcript sense
    q = st.quantiles(cov, n=4)
    out = [("set", label), ("reads", len(lens)), ("len_mean", f"{st.mean(lens):.0f}"), ("len_median", f"{st.median(lens):.0f}"),
           ("len_N50", n50), ("mapped%", f"{100 * len(seen) / len(lens):.1f}"),
           ("mapped_len_mean", f"{st.mean(mlen):.0f}"), ("mapped_len_median", f"{st.median(mlen):.0f}"),
           ("gc_id_median", f"{100 * st.median(gci):.2f}"), ("gc_id_mean", f"{100 * st.mean(gci):.2f}"),
           ("blast_id_median", f"{100 * st.median(bli):.2f}"), ("blast_id_mean", f"{100 * st.mean(bli):.2f}"),
           ("mis/100", f"{100 * mis / cols:.2f}"), ("ins/100", f"{100 * ins / cols:.2f}"), ("del/100", f"{100 * dele / cols:.2f}"),
           ("read_aligned_median", f"{st.median(qfrac):.3f}"), ("clip5_median", f"{st.median(lead):.0f}"),
           ("clip3_median", f"{st.median(trail):.0f}"), ("fwd%", f"{100 * fwd / len(seen):.1f}"),
           ("txcov_q25", f"{q[0]:.2f}"), ("txcov_median", f"{q[1]:.2f}"), ("txcov_q75", f"{q[2]:.2f}"),
           ("txcov>=0.9", f"{sum(c >= 0.9 for c in cov) / len(cov):.2f}"),
           ("miss5_median", f"{st.median(miss5):.3f}"), ("miss3_median", f"{st.median(miss3):.3f}")]
    return out


cols = [stats(*a.split(":")) for a in sys.argv[1:]]
for row in zip(*cols):
    print(row[0][0] + "\t" + "\t".join(str(v) for _, v in row))
