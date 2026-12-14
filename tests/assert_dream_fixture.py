#!/usr/bin/env python3
"""Compare published results to simulator truth, never to captured pipeline output."""
import csv
import gzip
import sys
from pathlib import Path
from collections import defaultdict, Counter

fixture, root = map(Path, sys.argv[1:])
def table(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))
def locate(*paths):
    for path in paths:
        if path.exists():
            return path
    raise FileNotFoundError(paths)
def lines(path):
    with gzip.open(path, 'rt') as f:
        return [s.split() for s in f if s.strip() and not s.startswith('%')]

cells = {r['cell'] for r in table(fixture/'cells.tsv')}
truth = {(r['cell'],r['gene']):int(r['umis']) for r in table(fixture/'expression.tsv')}
expr = locate(root/'nelrune/filtered/exprs',root/'nelrune/nelrune_out/filtered/exprs')
features = lines(expr/'features.tsv.gz')
barcodes = [r[0] for r in lines(expr/'barcodes.tsv.gz')]
known = {g for _,g in truth}
genes = [next((g for g in r[:2] if g in known),None) for r in features]
entries = lines(expr/'matrix.mtx.gz')
assert tuple(map(int,entries.pop(0))) == (len(features),len(barcodes),len(entries))
counts = defaultdict(float)
for i,j,v in entries:
    g = genes[int(i)-1]
    if g is not None:
        counts[barcodes[int(j)-1],g] += float(v)
errors = []
if set(barcodes)!=cells:
    errors.append(f'Cell mismatch: missing {len(cells-set(barcodes))}, extra {len(set(barcodes)-cells)}')
bad = [(k,v,counts[k]) for k,v in truth.items() if counts[k]!=v]
print(f'Expression: {len(truth)-len(bad)}/{len(truth)} exact cell/gene counts')
if bad: errors.append(f'Expression mismatches: {len(bad)}; first 10: {bad[:10]}')
airr = table(locate(root/'vdj/airr_rearrangements.tsv',root/'vdj/vdj_out/airr_rearrangements.tsv'))
observed = defaultdict(list)
for r in airr:
    observed[r['cell_id'],r['locus']].append(r)
summary = Counter()
for t in table(fixture/'receptors.tsv'):
    key = t['cell'],t['locus']
    rows = observed[key]
    def gene_match(r,k):
        return t[k] in [x.strip().split('*')[0] for x in r[k+'_call'].split(',')]
    matched = any(r['productive'].lower() in ('t','true','1') and r['junction'].upper()==t['junction'].upper() and all(gene_match(r,k) for k in ('v','j','c')) for r in rows)
    summary[t['scenario'], 'expected'] += 1
    summary[t['scenario'], 'matched'] += matched
    if not matched: errors.append(f'Receptor mismatch {key} {t["scenario"]}: expected {t["v"]}/{t["j"]}/{t["c"]} {t["junction"]}')
for scenario in sorted({s for s,_ in summary}):
    print(f'{scenario}: {summary[scenario,"matched"]}/{summary[scenario,"expected"]} exact productive receptors')
assert locate(root/'clonomap/cells.tsv',root/'clonomap/clonomap_out/cells.tsv').stat().st_size
assert (root/'sc_analysis/analysis.h5ad').stat().st_size
if errors:
    print('\n'.join(errors[:30]),file=sys.stderr)
    sys.exit(f'FAIL: {len(errors)} biological mismatches')
print('PASS: dream expression and expected productive receptors')
