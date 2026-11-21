#!/usr/bin/env python3
"""collect.py <work dir> [out.md]: gather every run's scores and resources into results/runs.tsv and a Markdown summary."""
import sys, os, re, glob, collections
W = sys.argv[1]; out_md = sys.argv[2] if len(sys.argv) > 2 else os.path.join(W, 'results', 'summary.md')
rows = []
for t in sorted(glob.glob(os.path.join(W, 'out', '*.time'))):
    base = t[:-5]; name = os.path.basename(base)
    sp, st, tool, ann = name.split('.')
    r = dict(species=sp, set=st, tool=tool, ann=ann)
    txt = open(t).read()
    g = lambda pat: re.search(pat, txt)
    r['cpu_s'] = float(g(r'User time \(seconds\): ([\d.]+)').group(1)) + float(g(r'System time \(seconds\): ([\d.]+)').group(1))
    w = g(r'Elapsed .*: ([\d:.]+)').group(1).split(':'); r['wall_s'] = sum(float(x) * 60 ** i for i, x in enumerate(reversed(w)))
    r['rss_gb'] = int(g(r'Maximum resident set size \(kbytes\): (\d+)').group(1)) / 1e6
    r['exit'] = g(r'Exit status: (\d+)').group(1) if g(r'Exit status: (\d+)') else '?'
    if os.path.exists(base + '.eval.tsv'):
        for l in open(base + '.eval.tsv'):
            f = l.rstrip('\n').split('\t')
            if len(f) >= 3:
                try: r[f[1]] = float(f[2])
                except ValueError: pass
    if os.path.exists(base + '.novel.txt'):
        m = re.search(r'recall ([\d.]+) precision ([\d.]+)', open(base + '.novel.txt').read())
        if m: r['novel_recall'], r['novel_precision'] = float(m.group(1)), float(m.group(2))
    if os.path.exists(base + '.annot.txt'):
        ls = [l.split() for l in open(base + '.annot.txt') if l.strip()]
        if len(ls) >= 2:
            for k, v in zip(ls[0][1:], ls[-1][1:]):
                try: r['real_' + k] = float(v)
                except ValueError: pass
    if os.path.exists(base + '.heldreal.txt'):
        m = re.search(r'outside it (\d+), of which withheld-annotated (\d+)', open(base + '.heldreal.txt').read())
        if m: r['real_novel'], r['real_novel_validated'] = int(m.group(1)), int(m.group(2))
    rows.append(r)
keys = ['species', 'set', 'tool', 'ann'] + sorted({k for r in rows for k in r} - {'species', 'set', 'tool', 'ann'})
os.makedirs(os.path.join(W, 'results'), exist_ok=True)
with open(os.path.join(W, 'results', 'runs.tsv'), 'w') as o:
    o.write('\t'.join(keys) + '\n')
    for r in rows: o.write('\t'.join(str(r.get(k, '')) for k in keys) + '\n')
TOOLS = ['sf', 'sfb', 'mm2', 'bf', 'ultra']
def table(title, sets, cols, fmt='{:.2f}'):
    s = [f'### {title}', '', '| set | tool | ann | ' + ' | '.join(c for c, _ in cols) + ' |', '|---|---|---|' + '---|' * len(cols)]
    for r in sorted(rows, key=lambda r: (r['species'], r['set'], ['none', 'full', 'held'].index(r['ann']), TOOLS.index(r['tool']))):
        if (r['species'], r['set']) in sets and all(k in r for _, k in cols[:1]):
            s.append(f"| {r['species']}.{r['set']} | {r['tool']} | {r['ann']} | " + ' | '.join(fmt.format(r[k]) if k in r else '' for _, k in cols) + ' |')
    return '\n'.join(s) + '\n'
sim = sorted({(r['species'], r['set']) for r in rows if 'intron_chain_exact' in r})
real = sorted({(r['species'], r['set']) for r in rows if 'real_junctions' in r or 'real_annotated_%' in r})
md = ['# Quick pass: summary', '']
md.append(table('Simulated reads: accuracy', sim, [('mapped %', 'mapped'), ('right locus %', 'correct_locus'), ('exact intron chain %', 'intron_chain_exact'), ('within 10 %', 'intron_chain_within10'), ('junction precision %', 'junction_precision'), ('junction recall %', 'junction_recall'), ('novel recall %', 'novel_recall'), ('novel precision %', 'novel_precision')]))
md.append(table('Simulated reads: internal exon recall by length (%)', sim, [(b, 'internal_exon_recall_' + b) for b in ('<10', '10-19', '20-29', '30-59', '>=60')] + [('end block ' + b, 'end_block_junction_recall_' + b) for b in ('10-19', '20-29', '30-59')]))
md.append(table('Real reads: junctions against the annotation', real, [('reads mapped', 'real_reads_mapped'), ('junctions', 'real_junctions'), ('annotated %', 'real_annotated_%'), ('reads with all junctions annotated %', 'real_all_annotated_reads_%'), ('novel junctions (held)', 'real_novel'), ('of which withheld-annotated', 'real_novel_validated')]))
md.append(table('Resources (32 threads, single runs)', sim + real, [('CPU s', 'cpu_s'), ('wall s', 'wall_s'), ('peak GB', 'rss_gb')], '{:.1f}'))
open(out_md, 'w').write('\n'.join(md))
print(out_md, len(rows), 'runs')
