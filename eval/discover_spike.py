#!/usr/bin/env python3
"""discover_spike.py <full.gtf> <contig> <models.gtf> [--label L] [--tsv out]: transcript models on the spike-in contig
against the spike-in transcripts, by exact intron chain (transcripts with at least one intron). The spike-in
transcripts were not in the annotation given to the mapper or to the discovery tool, so every one found is novel."""
import re, collections, argparse
ap = argparse.ArgumentParser(); ap.add_argument('full'); ap.add_argument('contig'); ap.add_argument('models')
ap.add_argument('--label', default=''); ap.add_argument('--tsv'); a = ap.parse_args()
tid = re.compile(r'transcript_id "([^"]+)"')
def chains(path):
    ex = collections.defaultdict(list)
    for l in open(path):
        f = l.split('\t')
        if len(f) < 9 or f[2] != 'exon' or f[0] != a.contig: continue
        ex[tid.search(f[8]).group(1)].append((int(f[3]), int(f[4])))
    out = set()
    for e in ex.values():
        e.sort()
        if len(e) > 1: out.add(tuple((e[i][1], e[i + 1][0]) for i in range(len(e) - 1)))
    return out, sum(len(e) == 1 for e in ex.values())
truth, mono = chains(a.full); models, mmono = chains(a.models)
rows = [('spike_multi_exon', len(truth)), ('found', len(truth & models)), ('found_%', 100 * len(truth & models) / max(1, len(truth))),
        ('models_multi_exon', len(models)), ('false_models', len(models - truth)), ('precision_%', 100 * len(truth & models) / max(1, len(models)))]
for k, v in rows: print(f'{a.label}\t{k}\t{v:.2f}' if isinstance(v, float) else f'{a.label}\t{k}\t{v}')
if a.tsv: open(a.tsv, 'w').write(''.join(f'{k}\t{v}\n' for k, v in rows))
