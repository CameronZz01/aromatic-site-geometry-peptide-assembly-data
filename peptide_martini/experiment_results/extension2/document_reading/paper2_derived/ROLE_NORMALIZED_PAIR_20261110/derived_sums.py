#!/usr/bin/env python3
"""Adds up the per-run composition in RESULTS.json into two measures (parallel readings appended after the results had been seen; not on the primary reading list):
  multi-edge share          = 1 − q(one edge)                                                          unchanged when the two peptides are swapped
  target-view shared share  = share of records in which both target sites have a contact (summed over classes)   not O; O is not redefined
Also lists, for the like X|X cell, p(one edge → row strict dual / column strict dual), for comparison with the unlike pairings.
Usage: python3 -I -B derived_sums.py    reads only RESULTS.json, writes DERIVED_SUMS.tsv
"""
import csv
import json
import pathlib

HERE = pathlib.Path(__file__).resolve().parent
res = json.loads((HERE / 'RESULTS.json').read_text())
BLOCKS = {'A': ['A1', 'A2', 'A3'], 'B': ['B1', 'B2', 'B3']}
rows = []


def rel(ref, alt):
    return 'alt_above' if min(alt) > max(ref) else 'alt_below' if max(alt) < min(ref) else 'overlap'


for part in res['parts']:
    run = {(r['cell'], r['block'], r['window'], r['lag_ns']): r for r in part['runs']}

    def multi(cell, b, win):
        return 1.0 - run[(cell, b, win, 1)]['q.E1']

    def target_shared(cell, b, win):
        r = run[(cell, b, win, 1)]
        own = 'q.COL2' if cell == 'Y|X' else 'q.ROW2'      # in the Y|X cell, after normalization the target is the column
        return r[own] + r['q.SAME'] + r['q.CROSS'] + r['q.E3'] + r['q.E4']

    for win in ('primary', 'late'):
        for batch, blocks in BLOCKS.items():
            for name, fn in (('multi_edge_share', multi), ('target_view_shared_share', target_shared)):
                vals = {cell: [fn(cell, b, win) for b in blocks] for cell in ('X|X', 'Y|X', 'X|Y', 'Y|Y')}
                diff = [a - r for r, a in zip(vals['Y|X'], vals['X|Y'])]
                rows.append(dict(part=part['label'], window=win, batch=batch, quantity=name,
                                 XX=sum(vals['X|X']) / 3, XY_in_X_medium=sum(vals['Y|X']) / 3, XY_in_Y_medium=sum(vals['X|Y']) / 3, YY=sum(vals['Y|Y']) / 3,
                                 medium_diff_mean=sum(diff) / 3, medium_diff_blocks=json.dumps([round(x, 6) for x in diff]),
                                 positive=sum(x > 0 for x in diff), negative=sum(x < 0 for x in diff), range_relation=rel(vals['Y|X'], vals['X|Y'])))
            for lag in (1, 10):
                for name in ('p.E1>ROW2', 'p.E1>COL2', 'p.E1>E3'):
                    vals = {cell: [run[(cell, b, win, lag)][name] for b in blocks] for cell in ('X|X', 'Y|X', 'X|Y', 'Y|Y')}
                    rows.append(dict(part=part['label'], window=win, batch=batch, quantity=f'{name}@{lag}ns',
                                     XX=sum(vals['X|X']) / 3, XY_in_X_medium=sum(vals['Y|X']) / 3, XY_in_Y_medium=sum(vals['X|Y']) / 3, YY=sum(vals['Y|Y']) / 3))
keys = list(dict.fromkeys(k for r in rows for k in r))
with (HERE / 'DERIVED_SUMS.tsv').open('w', newline='') as f:
    w = csv.DictWriter(f, fieldnames=keys, delimiter='\t')
    w.writeheader()
    w.writerows(rows)
for r in rows:
    if r['quantity'] in ('multi_edge_share', 'target_view_shared_share'):
        print(f"{r['part'][:12]:12s} {r['window']:8s} {r['batch']} {r['quantity']:26s} XX={r['XX']:.4f} XYx={r['XY_in_X_medium']:.4f} XYy={r['XY_in_Y_medium']:.4f} YY={r['YY']:.4f} "
              f"diff={r['medium_diff_mean']:+.4f} +{r['positive']}/-{r['negative']} {r['range_relation']}")
print()
for r in rows:
    if r['quantity'].startswith('p.E1>') and r['part'].startswith('Main analysis'):
        print(f"{r['window']:8s} {r['batch']} {r['quantity']:16s} XX={r['XX']:.4f} XYx={r['XY_in_X_medium']:.4f} XYy={r['XY_in_Y_medium']:.4f} YY={r['YY']:.4f}")
