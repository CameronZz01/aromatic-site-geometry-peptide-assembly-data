#!/usr/bin/env python3
"""Check the display graphs rebuilt from coordinates against the registered frame arrays (where those exist).

  python3 -I -B validate.py        prints one line per run and frame compared; writes VALIDATION.json
Compared per frame: the set of qualified association links, the largest-component fraction, and the aromatic site keys
folded to molecule pairs with their layout masks.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import mdframes as M

W = Path(__file__).resolve().parents[1]
ORG = W.parent / 'ORGANIZATION_INTEGRATION_20261111'
SOURCES = [('m3', ORG / 'arrays_G4/out_m3', '.npz'), ('m3', ORG / 'arrays_G4/early_m3', '.early.npz'),
           ('xb3n', ORG / 'arrays_G4/out_xb3n', '.npz'), ('xb3n', ORG / 'arrays_G4/early_xb3n', '.early.npz'),
           ('bj1', ORG / 'arrays_G6/out_cache_all', '.npz'), ('bj1', ORG / 'arrays_G6/out_early', '.early.npz'),
           ('bj2', ORG / 'arrays_G1H/out_H', '.npz'), ('bj1', ORG / 'arrays_G1H/out_control', '.npz')]


def registered_frame(z, i, n):
    a, b = int(z['eg_ptr'][i]), int(z['eg_ptr'][i + 1])
    edges = set(zip(z['eg_u'][a:b].tolist(), z['eg_v'][a:b].tolist()))
    a, b = int(z['sk_ptr'][i]), int(z['sk_ptr'][i + 1])
    keys = z['sk_key'][a:b].astype(np.int64)
    ru, rv = keys // (2 * n), keys % (2 * n)
    masks = {}
    for u, su, v, sv in zip((ru // 2).tolist(), (ru % 2).tolist(), (rv // 2).tolist(), (rv % 2).tolist()):
        masks[(u, v)] = masks.get((u, v), 0) | (1 << (2 * su + sv))
    return edges, masks, float(z['lcc'][i])


def main():
    report, bad = [], 0
    for node, folder, suffix in SOURCES:
        for path in sorted(folder.glob('*' + suffix)):
            if suffix == '.npz' and path.name.endswith('.early.npz'):
                continue
            run = path.name[:-len(suffix)]
            frames = W / 'frames_nodes' / node / (run + '.npz')
            if not frames.exists():
                continue
            seq = run.split('_')[0]
            atoms, bonds = M.parse_itp(M.TOPOLOGY / ('PEP_%s.itp' % seq))
            sites = M.sites_of(atoms)
            f = np.load(frames)
            z = np.load(path)
            t_reg = z['time_ps'].astype(float)
            n = z['comp_label'].shape[1]
            for k, t in enumerate(f['time_ps']):
                hit = np.flatnonzero(t_reg == t)
                if len(hit) == 0:
                    continue
                i = int(hit[0])
                box = f['box_nm'][k]
                x = M.make_whole(f['xyz_nm'][k], box, len(atoms))
                assert x.shape[0] == n
                edges = set(map(tuple, M.qualified_edges(x, box).tolist()))
                masks = M.site_masks(x, box, sites)
                reg_edges, reg_masks, reg_lcc = registered_frame(z, i, n)
                label, ranked, counts = M.components(n, sorted(edges))
                row = {'run': run, 'array': suffix, 'time_ps': float(t), 'links_mine': len(edges), 'links_registered': len(reg_edges),
                       'links_only_mine': len(edges - reg_edges), 'links_only_registered': len(reg_edges - edges),
                       'site_pairs_mine': len(masks), 'site_pairs_registered': len(reg_masks), 'site_masks_equal': masks == reg_masks,
                       'lcc_mine': counts[0] / n, 'lcc_registered': reg_lcc}
                row['lcc_mine'] = float(row['lcc_mine'])
                row['equal'] = bool((edges == reg_edges) and row['site_masks_equal'] and abs(row['lcc_mine'] - reg_lcc) < 1e-12)
                bad += int(not row['equal'])
                report.append(row)
    summary = {'frames_compared': len(report), 'frames_not_equal': bad, 'runs': len({r['run'] for r in report}),
               'links_only_mine': sum(r['links_only_mine'] for r in report), 'links_only_registered': sum(r['links_only_registered'] for r in report),
               'links_registered_total': sum(r['links_registered'] for r in report)}
    (W / 'VALIDATION.json').write_text(json.dumps({'summary': summary, 'frames': report}, indent=1) + '\n')
    print(json.dumps(summary))
    for r in report:
        if not r['equal']:
            print(json.dumps(r))
    return 0 if bad == 0 else 1


if __name__ == '__main__':
    sys.exit(main())
