"""Display scenes for Figure 6d: the six pinned frames, every component drawn in one piece where that is possible.

Called by snapshot_panels.py.

The coordinates, the association graph and the component of every molecule are those of the validated gallery scenes
(MORPHOLOGY_RENDER_20261112): the frame is read from the same dumped coordinates with the same functions, and the
chain letter of every molecule is required to equal the one stored in the pinned scene file. Only the picture changes:
  * a component that does not connect to its own periodic image is put together across the periodic boundaries;
  * the box origin, which is arbitrary under periodic boundaries, is translated so that as little as possible of these
    components lies outside the box frame (and, for a component that spans the box, so that the frame cuts as few of
    its links as possible); a spanning component has no single whole image and stays folded into the box.
"""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def chains_of_pdb(path, n_per):
    letters = [ln[21] for ln in Path(path).read_text().splitlines() if ln.startswith('HETATM')]
    assert len(letters) % n_per == 0
    per = [letters[i:i + n_per] for i in range(0, len(letters), n_per)]
    assert all(len(set(p)) == 1 for p in per)
    return [p[0] for p in per]


def build(morpho, run, time_ps, pinned, out, grid=16, cut_weight=40.0):
    sys.path.insert(0, str(morpho / 'scripts'))
    import mdframes as M
    import build_scenes as B
    name = '%s_t%07d' % (run, time_ps)
    pdb, meta_path = morpho / 'scenes' / (name + '.pdb'), morpho / 'scenes' / (name + '.json')
    assert (sha(pdb), sha(meta_path)) == tuple(pinned), name
    meta = json.loads(meta_path.read_text())
    seq = run.split('_')[0]
    atoms, bonds = M.parse_itp(M.TOPOLOGY / ('PEP_%s.itp' % seq))
    f = np.load(morpho / 'frames_nodes' / meta['node'] / (run + '.npz'))
    k = int(np.flatnonzero(f['time_ps'] == float(time_ps))[0])
    box = f['box_nm'][k].astype(float)
    x = M.wrap_by_molecule(M.make_whole(f['xyz_nm'][k], box, len(atoms)), box)
    n = x.shape[0]
    edges = M.qualified_edges(x, box)
    label, ranked, counts = M.components(n, edges)
    rank_of = {int(l): r for r, l in enumerate(ranked)}
    size_of = {int(l): int(c) for l, c in zip(ranked, counts)}
    chain = ['H' if size_of[int(label[m])] == 1 else B.RANK_CHAINS[rank_of[int(label[m])]]
             if rank_of[int(label[m])] < len(B.RANK_CHAINS) else 'G' for m in range(n)]
    assert chain == chains_of_pdb(pdb, len(atoms)), 'component of some molecule differs from the pinned scene'
    assert int(counts[0]) == meta['six_largest_sizes'][0] and n == meta['molecules'] == 600
    # rigid bodies: every non-spanning component in one piece; the molecules of a spanning component one by one
    bodies, spanning_links, spanning = [], [], []
    for l, c in zip(ranked, counts):
        members = np.flatnonzero(label == l)
        if c > 1 and B.spans(x, box, edges, members):
            spanning.append(rank_of[int(l)])
            inside = set(int(m) for m in members)
            spanning_links += [(int(u), int(v)) for u, v in edges if int(u) in inside and int(v) in inside]
            bodies += [(np.array([m]), x[[m]]) for m in members]
        elif c > 1:
            bodies.append((members, M.unfold_component(x, box, edges, members)[members]))
        else:
            bodies.append((members, x[members]))
    assert spanning == meta['spanning_component_ranks']
    centres = np.array([b[1].reshape(-1, 3).mean(axis=0) for b in bodies])
    offsets = [b[1].reshape(-1, 3) - c for b, c in zip(bodies, centres)]
    body_of = {int(m): i for i, b in enumerate(bodies) for m in b[0]}
    links = np.array([(body_of[u], body_of[v]) for u, v in spanning_links], dtype=int).reshape(-1, 2)

    def cost(shift):
        placed = np.mod(centres - shift, box)
        outside = 0.0
        for off, c in zip(offsets, placed):
            p = off + c
            outside += np.clip(-p, 0, None).sum() + np.clip(p - box, 0, None).sum()
        cuts = int((np.abs(placed[links[:, 0]] - placed[links[:, 1]]) > box / 2).any(axis=1).sum()) if len(links) else 0
        return outside + cut_weight * cuts, outside, cuts

    steps = np.arange(grid) / grid
    best = min(((cost(np.array([a, b, c]) * box), (a, b, c)) for a in steps for b in steps for c in steps), key=lambda t: (t[0][0], t[1]))
    (total, outside, cuts), frac = best
    shift = np.array(frac) * box
    shown = x.copy()
    for (members, coords), off, c in zip(bodies, offsets, np.mod(centres - shift, box)):
        shown[members] = (off + c).reshape(coords.shape)
    # a display placement must not change any molecule's internal geometry nor any link of the graph
    assert np.allclose(shown - shown.mean(axis=1, keepdims=True), x - x.mean(axis=1, keepdims=True), atol=1e-9)
    assert np.array_equal(M.qualified_edges(M.wrap_by_molecule(shown, box), box), edges)
    out.mkdir(parents=True, exist_ok=True)
    bfac = [100.0 * size_of[int(label[m])] / n for m in range(n)]
    M.write_pdb(out / (name + '_display.pdb'), shown, atoms, bonds, chain, bfac, box=box, title='%s %.1f ns, display placement' % (run, time_ps / 1000.0))
    beads_out = int(((shown < 0) | (shown > box)).any(axis=2).sum())
    return dict(run=run, time_ns=time_ps / 1000.0, n_largest=int(counts[0]), components=int((counts > 1).sum()),
                sizes=[int(c) for c in counts[:8]], spanning_ranks=spanning, box_nm=[float(b) for b in box],
                origin_shift_fraction=list(frac), beads_outside_frame=beads_out, beads=int(shown.shape[0] * shown.shape[1]),
                links_cut_by_frame=cuts, source_scene_sha256=pinned[0], display_pdb=name + '_display.pdb',
                display_pdb_sha256=sha(out / (name + '_display.pdb')))

