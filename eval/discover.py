#!/usr/bin/env python3
"""discover.py <full.gtf> <held.gtf> <reads.fa> <models.gtf> [--label L] [--tsv out]: score transcript models by exact
intron chain. Truth: the transcripts the simulated reads come from (the id is in the read name). A model is novel when
its intron chain is in no transcript of the reduced annotation. Reported, for transcripts with at least MIN reads
(1 and 5): the share of withheld transcripts found, the share of novel models that are a withheld transcript with
reads, and the share of kept (known) transcripts found. Only transcripts with at least one intron are counted."""
import sys, re, collections, argparse
ap = argparse.ArgumentParser(); ap.add_argument('full'); ap.add_argument('held'); ap.add_argument('reads'); ap.add_argument('models')
ap.add_argument('--label', default=''); ap.add_argument('--tsv'); a = ap.parse_args()
tid = re.compile(r'transcript_id "([^"]+)"')
def chains(path):
    ex = collections.defaultdict(list)
    for l in open(path):
        if l.startswith('#'): continue
        f = l.split('\t')
        if len(f) < 9 or f[2] != 'exon': continue
        ex[tid.search(f[8]).group(1)].append((f[0], f[6], int(f[3]), int(f[4])))
    out = {}
    for t, e in ex.items():
        e.sort(key=lambda x: x[2])
        if len(e) > 1: out[t] = (e[0][0],) + tuple((e[i][3], e[i + 1][2]) for i in range(len(e) - 1))  # strand left out
    return out
full, held, models = chains(a.full), chains(a.held), chains(a.models)
n = collections.Counter()
for l in open(a.reads):
    if l[0] == '>': n[l.split('|')[1]] += 1
held_chains = set(held.values()); model_chains = set(models.values())
novel = model_chains - held_chains
rows = [('models_multi_exon', len(model_chains)), ('novel_models', len(novel))]
for m in (1, 5):
    wh = {c for t, c in full.items() if n[t] >= m and c not in held_chains}       # withheld, with reads
    kn = {c for t, c in full.items() if n[t] >= m and c in held_chains and t in held}
    rows += [(f'withheld_n_min{m}', len(wh)), (f'withheld_found_%_min{m}', 100 * len(wh & novel) / max(1, len(wh))),
             (f'known_n_min{m}', len(kn)), (f'known_found_%_min{m}', 100 * len(kn & model_chains) / max(1, len(kn)))]
wh1 = {c for t, c in full.items() if n[t] >= 1 and c not in held_chains}
rows += [('novel_precision_%', 100 * len(novel & wh1) / max(1, len(novel))), ('novel_false', len(novel - wh1))]
for k, v in rows: print(f'{a.label}\t{k}\t{v:.2f}' if isinstance(v, float) else f'{a.label}\t{k}\t{v}')
if a.tsv: open(a.tsv, 'w').write(''.join(f'{k}\t{v}\n' for k, v in rows))
