#!/usr/bin/env python3
"""Turn dumped frames into PDB scenes for PyMOL: whole molecules inside the box, chain letter = rank of the connected component.

  python3 -I -B build_scenes.py --node bj1 --run WFD_r2_A --times 349500 [--out ../scenes]
Chains: A = largest component of the qualified association graph; B-F = the next five; G = other components of two or
more molecules; H = single molecules. B-factor = size of the molecule's component as a fraction of the box.
Each scene gets a json with the numbers shown in the gallery (largest component, number of components, spanning).
"""
import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
import mdframes as M

W = Path(__file__).resolve().parents[1]
RANK_CHAINS = 'ABCDEF'


def spans(x, box, edges, members):
    """Does this component connect to its own periodic image (a cycle of links with a non-zero lattice shift)."""
    members = [int(m) for m in members]
    inside = set(members)
    centre = x.mean(axis=1)
    nbr = {m: [] for m in members}
    for u, v in edges:
        if int(u) in inside and int(v) in inside:
            nbr[int(u)].append(int(v))
            nbr[int(v)].append(int(u))
    shift = {members[0]: np.zeros(3)}
    queue = [members[0]]
    while queue:
        i = queue.pop(0)
        for j in nbr[i]:
            s = shift[i] + np.round((centre[j] - centre[i]) / box) * -1.0      # image of j that lies next to the placed image of i
            if j not in shift:
                shift[j] = s
                queue.append(j)
            elif np.abs(shift[j] - s).max() > 0.5:
                return True
    return False


def scene(node, run, time_ps, out):
    seq = run.split('_')[0]
    atoms, bonds = M.parse_itp(M.TOPOLOGY / ('PEP_%s.itp' % seq))
    f = np.load(W / 'frames_nodes' / node / (run + '.npz'))
    k = int(np.flatnonzero(f['time_ps'] == float(time_ps))[0])
    box = f['box_nm'][k].astype(float)
    x = M.wrap_by_molecule(M.make_whole(f['xyz_nm'][k], box, len(atoms)), box)
    n = x.shape[0]
    edges = M.qualified_edges(x, box)
    label, ranked, counts = M.components(n, edges)
    chain, bfac = [], []
    rank_of = {int(l): r for r, l in enumerate(ranked)}
    size_of = {int(l): int(c) for l, c in zip(ranked, counts)}
    for m in range(n):
        r, s = rank_of[int(label[m])], size_of[int(label[m])]
        chain.append('H' if s == 1 else RANK_CHAINS[r] if r < len(RANK_CHAINS) else 'G')
        bfac.append(100.0 * s / n)
    name = '%s_t%07d' % (run, int(time_ps))
    out.mkdir(parents=True, exist_ok=True)
    M.write_pdb(out / (name + '.pdb'), x, atoms, bonds, chain, bfac, box=box, title='%s %.1f ns' % (run, time_ps / 1000.0))
    # second scene: every component that does not span the box is put together across the periodic boundaries and moved
    # so that its centre lies inside the box; a spanning component has no single whole image and is left as it is
    whole, spanning = x.copy(), []
    for l, c in zip(ranked, counts):
        if c == 1:
            continue
        members = np.flatnonzero(label == l)
        if spans(x, box, edges, members):
            spanning.append(int(rank_of[int(l)]))
            continue
        part = M.unfold_component(x, box, edges, members)[members]
        centre = part.reshape(-1, 3).mean(axis=0)
        whole[members] = part - np.floor(centre / box) * box
    M.write_pdb(out / (name + '_whole.pdb'), whole, atoms, bonds, chain, bfac, box=box, title='%s %.1f ns, components made whole' % (run, time_ps / 1000.0))
    top = [int(c) for c in counts[:6]]
    meta = {'scene': name, 'run': run, 'node': node, 'time_ns': time_ps / 1000.0, 'molecules': int(n), 'box_nm': [float(b) for b in box],
            'links': int(len(edges)), 'components': int(len(counts)), 'single_molecules': int((counts == 1).sum()),
            'largest_component': float(counts[0] / n), 'six_largest_sizes': top,
            'largest_component_spans': bool(0 in spanning), 'spanning_component_ranks': spanning,
            'any_component_spans': bool(spanning),
            'graph': 'qualified association: at least two bead contacts within 0.60 nm that share no bead; rebuilt from coordinates (validate.py)',
            'chains': 'A largest component; B-F next five; G other components; H single molecules'}
    (out / (name + '.json')).write_text(json.dumps(meta, indent=1) + '\n')
    return meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--node', required=True)
    ap.add_argument('--run', required=True, nargs='+')
    ap.add_argument('--times', required=True, nargs='+', type=float)
    ap.add_argument('--out', type=Path, default=W / 'scenes')
    a = ap.parse_args()
    for run in a.run:
        for t in a.times:
            m = scene(a.node, run, t, a.out)
            print(json.dumps({k: m[k] for k in ('scene', 'largest_component', 'components', 'largest_component_spans')}))


if __name__ == '__main__':
    main()
