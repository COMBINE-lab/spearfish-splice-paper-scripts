#!/usr/bin/env python3
"""Spliced-alignment truth and evaluation for simulated reads.

  eval_splice.py truth <gtf.gz> <read_truth.tsv> <reads.fa> <out.gtruth.tsv>
      Project per-read transcript intervals (read, transcript, start, end; 0-based half-open)
      onto the genome. Only reads present in <reads.fa> are written.

  eval_splice.py eval <gtruth.tsv> <alignments.{paf,sam}|-> [--label L] [--tsv out.tsv]
      Score primary alignments. PAF needs cg:Z (minimap2 -c); SAM is plain text.

Coordinates are 0-based half-open. Introns are (start, end) of the skipped reference interval.
"""
import sys, gzip, os, pickle, re, collections

BINS = [(0, 10, "<10"), (10, 20, "10-19"), (20, 30, "20-29"), (30, 60, "30-59"), (60, 10**9, ">=60")]


def bin_of(n):
    for lo, hi, name in BINS:
        if lo <= n < hi:
            return name


def load_exons(gtf):
    cache = gtf + ".exons.pkl"
    cache = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "truth", os.path.basename(cache))
    if os.path.exists(cache):
        with open(cache, "rb") as f:
            return pickle.load(f)
    tx = {}
    rx = re.compile(r'transcript_id "([^"]+)"')
    op = gzip.open if gtf.endswith(".gz") else open
    with op(gtf, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.split("\t", 9)
            if p[2] != "exon":
                continue
            t = rx.search(p[8]).group(1)
            e = tx.get(t)
            if e is None:
                e = tx[t] = [p[0], p[6], []]
            e[2].append((int(p[3]) - 1, int(p[4])))
    for e in tx.values():
        e[2].sort()
    with open(cache, "wb") as f:
        pickle.dump(tx, f, protocol=4)
    return tx


def project(exons, strand, s, e):
    """Transcript interval [s,e) -> ascending genome blocks."""
    total = sum(b - a for a, b in exons)
    if strand == "-":
        s, e = total - e, total - s
    blocks = []
    off = 0
    for a, b in exons:
        n = b - a
        lo, hi = max(s, off), min(e, off + n)
        if lo < hi:
            blocks.append((a + lo - off, a + hi - off))
        off += n
        if off >= e:
            break
    # merge abutting exons (zero-length introns do not exist, but be safe)
    out = []
    for blk in blocks:
        if out and out[-1][1] == blk[0]:
            out[-1] = (out[-1][0], blk[1])
        else:
            out.append(blk)
    return out


def cmd_truth(gtf, read_truth, reads_fa, out):
    tx = load_exons(gtf)
    want = set()
    with open(reads_fa) as f:
        for line in f:
            if line[0] == ">":
                want.add(line[1:].split()[0])
    n = miss = 0
    with open(read_truth) as f, open(out, "w") as o:
        for line in f:
            r, t, s, e = line.rstrip("\n").split("\t")
            if r not in want:
                continue
            if t not in tx:
                miss += 1
                continue
            chrom, strand, exons = tx[t]
            blocks = project(exons, strand, int(s), int(e))
            rs = r.split("|")[2]
            gs = strand if rs == "+" else ("-" if strand == "+" else "+")
            o.write("\t".join([r, chrom, strand, gs, ",".join(f"{a}-{b}" for a, b in blocks)]) + "\n")
            n += 1
    print(f"wrote {n} reads to {out}; {miss} reads skipped (transcript not in the GTF)", file=sys.stderr)


CG = re.compile(r"(\d+)([MIDNSHP=X])")


def blocks_from_cigar(pos, cigar):
    """Reference blocks split at N. Returns (blocks, introns)."""
    blocks, introns = [], []
    start = cur = pos
    for n, op in CG.findall(cigar):
        n = int(n)
        if op in "M=XD":
            cur += n
        elif op == "N":
            blocks.append((start, cur))
            introns.append((cur, cur + n))
            cur += n
            start = cur
    blocks.append((start, cur))
    return blocks, introns


def read_alignments(path):
    """Yield (read, chrom, strand, start, end, introns or None) for primary records."""
    f = sys.stdin if path == "-" else open(path)
    for line in f:
        if line[0] == "@":
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) >= 12 and p[4] in "+-" and p[1].isdigit() and p[2].isdigit() and p[3].isdigit():
            # PAF
            tags = p[12:]
            if any(t.startswith("tp:A:") and t != "tp:A:P" for t in tags):
                continue
            cg = next((t[5:] for t in tags if t.startswith("cg:Z:")), None)
            start, end = int(p[7]), int(p[8])
            introns = blocks_from_cigar(start, cg)[1] if cg else None
            yield p[0], p[5], p[4], start, end, introns
        else:
            flag = int(p[1])
            if flag & 0x904 or p[5] == "*":
                continue
            start = int(p[3]) - 1
            blocks, introns = blocks_from_cigar(start, p[5])
            yield p[0], p[2], "-" if flag & 16 else "+", start, blocks[-1][1], introns
    if f is not sys.stdin:
        f.close()


def cmd_eval(gtruth, aln, label, tsv):
    truth = {}
    with open(gtruth) as f:
        for line in f:
            r, chrom, ts, gs, b = line.rstrip("\n").split("\t")
            blocks = [tuple(map(int, x.split("-"))) for x in b.split(",")]
            truth[r] = (chrom, gs, blocks)
    c = collections.Counter()
    ex_tot, ex_hit = collections.Counter(), collections.Counter()
    oh_tot, oh_hit = collections.Counter(), collections.Counter()
    seen = set()
    have_introns = True
    for r, chrom, strand, start, end, introns in read_alignments(aln):
        if r in seen or r not in truth:
            continue
        seen.add(r)
        tchrom, gs, tb = truth[r]
        c["mapped"] += 1
        tstart, tend = tb[0][0], tb[-1][1]
        locus = chrom == tchrom and start < tend and tstart < end
        c["locus"] += locus
        c["strand"] += locus and strand == gs
        if introns is None:
            have_introns = False
            continue
        ti = [(tb[i][1], tb[i + 1][0]) for i in range(len(tb) - 1)]
        aset, tset = set(introns), set(ti)
        tp = len(aset & tset)
        c["junc_aln"] += len(aset)
        c["junc_true"] += len(tset)
        c["junc_tp"] += tp
        c["spliced_true"] += bool(ti)
        exact = locus and introns == ti
        c["chain_exact"] += exact
        c["chain_exact_spliced"] += exact and bool(ti)
        near = locus and len(introns) == len(ti) and all(
            abs(a[0] - b[0]) <= 10 and abs(a[1] - b[1]) <= 10 for a, b in zip(introns, ti))
        c["chain_within10"] += near
        inner = [x for x in ti if x[0] >= start and x[1] <= end]
        c["chain_exact_in_span"] += locus and introns == inner
    # exon-level recall needs a second look per read; do it in the same pass next time if slow
        if locus:
            for i in range(1, len(tb) - 1):
                b = bin_of(tb[i][1] - tb[i][0])
                ex_tot[b] += 1
                ex_hit[b] += (ti[i - 1] in aset) and (ti[i] in aset)
            if ti:
                for blk, j in ((tb[0], ti[0]), (tb[-1], ti[-1])):
                    b = bin_of(blk[1] - blk[0])
                    oh_tot[b] += 1
                    oh_hit[b] += j in aset
    n = len(truth)
    c["reads"] = n
    rows = []

    def pct(a, b):
        return 100.0 * a / b if b else float("nan")

    rows.append(("mapped", pct(c["mapped"], n)))
    rows.append(("correct_locus", pct(c["locus"], n)))
    rows.append(("correct_locus_strand", pct(c["strand"], n)))
    if have_introns:
        rows.append(("intron_chain_exact", pct(c["chain_exact"], n)))
        rows.append(("intron_chain_exact_spliced_reads", pct(c["chain_exact_spliced"], c["spliced_true"])))
        rows.append(("intron_chain_within10", pct(c["chain_within10"], n)))
        rows.append(("intron_chain_exact_in_aligned_span", pct(c["chain_exact_in_span"], n)))
        rows.append(("junction_precision", pct(c["junc_tp"], c["junc_aln"])))
        rows.append(("junction_recall", pct(c["junc_tp"], c["junc_true"])))
        for _, _, b in BINS:
            rows.append((f"internal_exon_recall_{b}", pct(ex_hit[b], ex_tot[b])))
            rows.append((f"internal_exon_n_{b}", ex_tot[b]))
        for _, _, b in BINS:
            rows.append((f"end_block_junction_recall_{b}", pct(oh_hit[b], oh_tot[b])))
            rows.append((f"end_block_n_{b}", oh_tot[b]))
    for k, v in rows:
        print(f"{label}\t{k}\t{v:.3f}" if isinstance(v, float) else f"{label}\t{k}\t{v}")
    if tsv:
        with open(tsv, "w") as o:
            for k, v in rows:
                o.write(f"{label}\t{k}\t{v}\n")


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "truth":
        cmd_truth(*a[1:5])
    elif a and a[0] == "eval":
        label = a[a.index("--label") + 1] if "--label" in a else os.path.basename(a[2])
        tsv = a[a.index("--tsv") + 1] if "--tsv" in a else None
        cmd_eval(a[1], a[2], label, tsv)
    else:
        sys.exit(__doc__)
