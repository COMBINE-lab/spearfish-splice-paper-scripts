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
TOOLS = ['sf', 'sfs', 'sfb', 'sfbam', 'mm2', 'bf', 'ultra']
def table(title, sets, cols, fmt='{:.2f}'):
    s = [f'### {title}', '', '| set | tool | ann | ' + ' | '.join(c for c, _ in cols) + ' |', '|---|---|---|' + '---|' * len(cols)]
    for r in sorted(rows, key=lambda r: (r['species'], r['set'], ['none', 'full', 'held'].index(r['ann']), TOOLS.index(r['tool']))):
        if (r['species'], r['set']) in sets and all(k in r for _, k in cols[:1]):
            s.append(f"| {r['species']}.{r['set']} | {r['tool']} | {r['ann']} | " + ' | '.join(fmt.format(r[k]) if k in r else '' for _, k in cols) + ' |')
    return '\n'.join(s) + '\n'
sim = sorted({(r['species'], r['set']) for r in rows if 'intron_chain_exact' in r})
real = sorted({(r['species'], r['set']) for r in rows if 'real_junctions' in r or 'real_annotated_%' in r})
md = [f'# Results: {W}', '']
md.append(table('Simulated reads: accuracy', sim, [('mapped %', 'mapped'), ('right locus %', 'correct_locus'), ('exact intron chain %', 'intron_chain_exact'), ('within 10 %', 'intron_chain_within10'), ('junction precision %', 'junction_precision'), ('junction recall %', 'junction_recall'), ('novel recall %', 'novel_recall'), ('novel precision %', 'novel_precision')]))
md.append(table('Simulated reads: internal exon recall by length (%)', sim, [(b, 'internal_exon_recall_' + b) for b in ('<10', '10-19', '20-29', '30-59', '>=60')] + [('end block ' + b, 'end_block_junction_recall_' + b) for b in ('10-19', '20-29', '30-59')]))
md.append(table('Real reads: junctions against the annotation', real, [('reads mapped', 'real_reads_mapped'), ('junctions', 'real_junctions'), ('annotated %', 'real_annotated_%'), ('reads with all junctions annotated %', 'real_all_annotated_reads_%'), ('novel junctions (held)', 'real_novel'), ('of which withheld-annotated', 'real_novel_validated')]))
md.append(table('Resources (32 threads, single runs)', sim + real, [('CPU s', 'cpu_s'), ('wall s', 'wall_s'), ('peak GB', 'rss_gb')], '{:.1f}'))
# quantification (per set: eval.tsv of quant.sh), timing (timing.sh), base level (baselevel.sh logs), index builds
for e in sorted(glob.glob(os.path.join(W, 'quant', '*', 'eval.tsv'))):
    md.append(f'### Quantification: {os.path.basename(os.path.dirname(e))}\n')
    ls = [l.rstrip('\n').split('\t') for l in open(e) if l.strip()]
    ls = [l for l in ls if len(l) > 2 and l[1] != 'expressed']
    if ls: md.append('| ' + ' | '.join(ls[0]) + ' |\n|' + '---|' * len(ls[0]) + '\n' + '\n'.join('| ' + ' | '.join(l) + ' |' for l in ls[1:]) + '\n')
for e in sorted(glob.glob(os.path.join(W, 'quant', '*', 'eval_full.tsv'))):
    md.append(f'### Quantification, all transcripts: {os.path.basename(os.path.dirname(e))}\n')
    ls = [l.rstrip('\n').split('\t') for l in open(e) if l.strip()]
    if ls: md.append('| ' + ' | '.join(ls[0]) + ' |\n|' + '---|' * len(ls[0]) + '\n' + '\n'.join('| ' + ' | '.join(l) + ' |' for l in ls[1:]) + '\n')
for t in sorted(glob.glob(os.path.join(W, 'timing', '*.tsv'))):
    agg = collections.defaultdict(list)
    for l in list(open(t))[1:]:
        f = l.split('\t'); agg[(f[0], f[1], int(f[2]))].append((float(f[4]), float(f[5]), float(f[6])))
    med = lambda v: sorted(v)[len(v) // 2]
    md.append(f'### Timing, mapping alone, median of rounds: {os.path.basename(t)[:-4]}\n\n| tool | ann | threads | rounds | wall s | CPU s | peak GB |\n|---|---|---|---|---|---|---|')
    for k in sorted(agg, key=lambda k: (k[2], k[1], TOOLS.index(k[0]))):
        v = agg[k]; md.append(f'| {k[0]} | {k[1]} | {k[2]} | {len(v)} | {med([x[0] for x in v]):.1f} | {med([x[1] for x in v]):.1f} | {med([x[2] for x in v]):.1f} |')
    md.append('')
for t in sorted(glob.glob(os.path.join(W, 'results', 'tails.*.txt'))):
    md.append(f'### Tail-cut control: {os.path.basename(t)[6:-4]}\n\n```\n' + open(t).read() + '```\n')
b = os.path.join(W, 'logs', 'baselevel.out')
if os.path.exists(b): md.append('### Base-level alignments (indel runs by length, affine score, edit rate)\n\n```\n' + open(b).read() + '```\n')
md.append('### Index builds\n\n| species | index | wall | CPU s | peak GB | size GB |\n|---|---|---|---|---|---|')
for t in sorted(glob.glob(os.path.join(W, 'logs', 'idx.*.time'))):
    txt = open(t).read(); n = os.path.basename(t).split('.')
    g = lambda pat: re.search(pat, txt)
    if g(r'User time'):
        el = g(r'Elapsed .*: ([\d:.]+)').group(1); us = float(g(r'User time \(seconds\): ([\d.]+)').group(1))
        gb = int(g(r'Maximum resident set size \(kbytes\): (\d+)').group(1)) / 1e6
        us += float(g(r'System time \(seconds\): ([\d.]+)').group(1))
        by = t[:-5] + '.bytes'; size = f'{int(open(by).read()) / 1e9:.2f}' if os.path.exists(by) else ''
        md.append(f"| {n[1]} | {'.'.join(n[2:-1])} | {el} | {us:.0f} | {gb:.1f} | {size} |")
v = os.path.join(W, 'results', 'versions.txt')
if os.path.exists(v): md.append('\n### Versions\n\n```\n' + open(v).read() + '```\n')
open(out_md, 'w').write('\n'.join(md))
print(out_md, len(rows), 'runs')
