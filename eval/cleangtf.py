#!/usr/bin/env python3
"""cleangtf.py <in.gtf> <out.gtf> [sequence]: an annotation rebuilt from its exon lines alone, with one gene line and
one transcript line per id, sorted by position. For annotations whose gene and transcript lines are malformed or
repeated. An id that occurs on two sequences is kept on the first. On the named sequence only transcripts of one exon
are kept (the spike-in sequence: its spliced transcripts are withheld, and what is left keeps the sequence in the
annotation, without which IsoQuant does not process it)."""
import sys, re, collections
skip = sys.argv[3] if len(sys.argv) > 3 else None
gid = re.compile(r'gene_id "([^"]+)"'); tid = re.compile(r'transcript_id "([^"]+)"')
tx = collections.OrderedDict(); gene_of = {}; gseq = {}
for l in open(sys.argv[1]):
    f = l.rstrip('\n').split('\t')
    if len(f) < 9 or f[2] != 'exon': continue
    g = gid.search(f[8]).group(1); t = tid.search(f[8]).group(1)
    if g == t: g += '.gene'   # (IsoQuant refuses a gene and a transcript with one id)
    if gseq.setdefault(g, f[0]) != f[0]: continue
    r = tx.setdefault(t, [f[0], f[1], f[6], []])
    if r[0] != f[0]: continue
    gene_of[t] = g; r[3].append((int(f[3]), int(f[4])))
for t in [t for t, r in tx.items() if r[0] == skip and len(set(r[3])) > 1]: del tx[t]
genes = collections.defaultdict(list)
for t, r in tx.items(): r[3] = sorted(set(r[3])); genes[gene_of[t]].append(t)
order = sorted(genes, key=lambda g: (tx[genes[g][0]][0], min(tx[t][3][0][0] for t in genes[g])))
with open(sys.argv[2], 'w') as o:
    for g in order:
        ts = genes[g]; c, src, st = tx[ts[0]][:3]
        o.write(f'{c}\t{src}\tgene\t{min(tx[t][3][0][0] for t in ts)}\t{max(tx[t][3][-1][1] for t in ts)}\t.\t{st}\t.\tgene_id "{g}";\n')
        for t in ts:
            e = tx[t][3]
            o.write(f'{c}\t{src}\ttranscript\t{e[0][0]}\t{e[-1][1]}\t.\t{st}\t.\tgene_id "{g}"; transcript_id "{t}";\n')
            for k, (a, b) in enumerate(e, 1):
                o.write(f'{c}\t{src}\texon\t{a}\t{b}\t.\t{st}\t.\tgene_id "{g}"; transcript_id "{t}"; exon_number "{k}";\n')
