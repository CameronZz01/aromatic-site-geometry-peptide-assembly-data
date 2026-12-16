#!/usr/bin/env python3
"""Scenes for rendering the conformational-intervention boxes (execution line, 2026-11-25). Illustration only: single frames.
Input (read only): the technical coordinate caches accepted by ROOT (GEOMETRIC_OPPORTUNITY_20261124/adequacy/coordinates/<run>/
COORDINATES.npz: 12 saved time points of six runs, heavy atoms made whole, ring centres, registered contact masks). No XTC is decoded,
no statistic of the paper is formed.
Selection rules (fixed before looking at any picture):
  box scene   = the saved time point closest to the middle of the primary window (154.5 ns), every run;
  pair scene  = in that same frame, the FIRST WFD-WDF pair in index order whose registered mask is of the wanted layout class.
Display criterion for 'connected' in the box scenes: any heavy-atom pair of two peptides within 0.45 nm (minimum image). This is NOT
the registered contact (mapped aromatic sites within 0.60 nm); the registered pair counts of the frame are written next to it."""
import json, sys
from pathlib import Path
import numpy as np
SRC, OUT = Path(sys.argv[1]), Path(sys.argv[2])
RUNS = {'AA-C unbiased': 'hetaa__X24Y08__AA_C__N32__HIGH__A__p1', 'AA-C separated': 'ciaa__X24Y08__AA_C__FAR__A__p1', 'AA-C near': 'ciaa__X24Y08__AA_C__NEAR__A__p1',
        'AA-F unbiased': 'hetaa__X24Y08__AA_F__N32__HIGH__A__p1', 'AA-F separated': 'ciaa__X24Y08__AA_F__FAR__A__p1', 'AA-F near': 'ciaa__X24Y08__AA_F__NEAR__A__p1'}
RESN = {'WFD': ('TRP', 'PHE', 'ASP'), 'WDF': ('TRP', 'ASP', 'PHE')}
CLASSES = {'WFD_strict_dual': (5, 10), 'WDF_strict_dual': (3, 12), 'both_two_site': (6, 9, 7, 11, 13, 14, 15)}
MID_PS, DISPLAY_NM = 154500.0, 0.45

def pdb_lines(x_ang, names, elems, resid, species, comp, box_ang, pick=None):
    out = ['CRYST1%9.3f%9.3f%9.3f  90.00  90.00  90.00 P 1           1' % tuple(box_ang)]
    serial = 0
    for m in (range(len(species)) if pick is None else pick):
        chain = 'A' if species[m] == 'WFD' else 'B'
        for a in range(x_ang.shape[1]):
            serial += 1
            r = int(resid[m, a])
            out.append('ATOM  %5d %-4s %3s %s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s' % (
                serial, (' ' + names[m, a]) if len(names[m, a]) < 4 else names[m, a], RESN[species[m]][r - 1], chain, 3 * m + r,
                x_ang[m, a, 0], x_ang[m, a, 1], x_ang[m, a, 2], float(m + 1), float(comp[m]), elems[m, a]))
    return out + ['END']

for label, rid in RUNS.items():
    z = np.load(SRC / rid / 'COORDINATES.npz', allow_pickle=False)
    t = z['time_ps']; f = int(np.argmin(np.abs(t - MID_PS)))
    x, box = z['whole_heavy_nm'][f].copy(), z['box_nm'][f]
    names, elems, resid = z['heavy_atom_names'], z['heavy_elements'], z['heavy_atom_residues']
    species = [str(s) for s in z['species']]
    resid = resid - resid.min(axis=1, keepdims=True) + 1 if resid.max() > 3 else resid
    n = len(species)
    # display graph and the lattice shift that brings the closest atom pair of two molecules together
    adj, shift = np.zeros((n, n), bool), np.zeros((n, n, 3))
    for i in range(n):
        for j in range(i + 1, n):
            d = x[j][None, :, :] - x[i][:, None, :]
            s = -box * np.round(d / box)
            dist = np.linalg.norm(d + s, axis=2)
            k = np.unravel_index(np.argmin(dist), dist.shape)
            if dist[k] <= DISPLAY_NM:
                adj[i, j] = adj[j, i] = True
                shift[i, j], shift[j, i] = s[k], -s[k]
    comp, placed, spans = -np.ones(n, int), np.zeros((n, 3)), []
    for seed in range(n):
        if comp[seed] >= 0: continue
        cid = comp.max() + 1; comp[seed] = cid; queue = [seed]; wraps = False
        while queue:
            i = queue.pop(0)
            for j in np.nonzero(adj[i])[0]:
                want = placed[i] + shift[i, j]
                if comp[j] < 0:
                    comp[j], placed[j] = cid, want; queue.append(j)
                elif not np.allclose(placed[j], want):
                    wraps = True
        spans.append(wraps)
    x += placed[:, None, :]
    sizes = np.bincount(comp)
    for c in range(len(sizes)):                              # put the centre of every piece back into the box
        members = comp == c
        centre = x[members].reshape(-1, 3).mean(axis=0)
        x[members] -= box * np.floor(centre / box)
    rank = np.argsort(np.argsort(-sizes, kind='stable'), kind='stable')
    masks = z['original_contact_masks'][f]
    ix = [m for m in range(n) if species[m] == 'WFD']; iy = [m for m in range(n) if species[m] == 'WDF']
    reg = dict(WFD_WFD=int(np.triu(masks[np.ix_(ix, ix)] != 0, 1).sum()), WFD_WDF=int((masks[np.ix_(ix, iy)] != 0).sum()), WDF_WDF=int(np.triu(masks[np.ix_(iy, iy)] != 0, 1).sum()))
    rc = z['ring_centers_nm'][f]
    ring = np.linalg.norm(rc[:, 0] - rc[:, 1], axis=1)
    stem = label.replace(' ', '_').replace('-', '')
    (OUT / 'scenes' / (stem + '_box.pdb')).write_text('\n'.join(pdb_lines(x * 10, names, elems, resid, species, rank[comp], box * 10)) + '\n')
    info = dict(label=label, run=rid, time_ns=float(t[f]) / 1000, box_nm=[float(v) for v in box], pieces_by_display_criterion=int(len(sizes)), largest_piece_molecules=int(sizes.max()),
                piece_sizes=sorted((int(v) for v in sizes), reverse=True), a_piece_spans_the_box=bool(any(spans)), registered_pairs_in_contact=reg,
                WFD_ring_distance_nm=dict(mean=float(ring[ix].mean()), min=float(ring[ix].min()), max=float(ring[ix].max())), WDF_ring_distance_nm=dict(mean=float(ring[iy].mean())))
    (OUT / 'scenes' / (stem + '_box.json')).write_text(json.dumps(info, indent=1) + '\n')
    for cname, codes in CLASSES.items():
        hit = next(((i, j) for i in ix for j in iy if int(masks[i, j]) in codes), None)
        if hit is None:
            continue
        i, j = hit
        pair = x[[i, j]].copy()
        d = pair[1].mean(axis=0) - pair[0].mean(axis=0)
        pair[1] -= box * np.round(d / box)
        centres = np.stack([rc[i], rc[j]])                          # ring centres, moved with the same image as their molecule
        centres[0] += pair[0].mean(axis=0) - x[i].mean(axis=0) + (x[i].mean(axis=0) - z['whole_heavy_nm'][f][i].mean(axis=0))
        centres[1] += pair[1].mean(axis=0) - z['whole_heavy_nm'][f][j].mean(axis=0)
        m = int(masks[i, j])
        edges = [(sx, sy) for sx in (0, 1) for sy in (0, 1) if m >> (2 * sx + sy) & 1]
        lines = pdb_lines(pair * 10, names[[i, j]], elems[[i, j]], resid[[i, j]], [species[i], species[j]], [0, 0], box * 10)[:-1]
        for k, (mol, s) in enumerate(((0, 0), (0, 1), (1, 0), (1, 1))):
            c = centres[mol, s] * 10
            lines.append('HETATM%5d  RC  RNG %s%4d    %8.3f%8.3f%8.3f  1.00  0.00           X' % (900 + k, 'XY'[mol], 900 + k, c[0], c[1], c[2]))
        (OUT / 'scenes' / ('%s_pair_%s.pdb' % (stem, cname))).write_text('\n'.join(lines + ['END']) + '\n')
        (OUT / 'scenes' / ('%s_pair_%s.json' % (stem, cname))).write_text(json.dumps(dict(label=label, run=rid, time_ns=float(t[f]) / 1000, layout=cname, registered_mask=m, WFD_molecule=i + 1, WDF_molecule=j + 1,
            edges_WFDsite_WDFsite=edges, WFD_ring_distance_nm=float(ring[i]), WDF_ring_distance_nm=float(ring[j]),
            edge_ring_centre_distances_nm=[float(np.linalg.norm(centres[0, sx] - centres[1, sy])) for sx, sy in edges]), indent=1) + '\n')
    print('%-15s frame %5.0f ns | pieces %2d, largest %2d of 32%s | registered pairs in contact WFD-WFD %3d, WFD-WDF %3d, WDF-WDF %2d | WFD ring distance mean %.2f nm' % (
        label, t[f] / 1000, len(sizes), sizes.max(), ' (spans the box)' if any(spans) else '', reg['WFD_WFD'], reg['WFD_WDF'], reg['WDF_WDF'], ring[ix].mean()))
