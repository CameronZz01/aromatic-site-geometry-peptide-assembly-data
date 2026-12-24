#!/usr/bin/env python3
"""Frame processing for rendering: whole molecules, association graphs, components, pair layouts, PDB output."""
import re
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

CUTOFF_NM = 0.60
AROMATIC = ('TRP', 'PHE', 'TYR')
HERE = Path(__file__).resolve().parent
TOPOLOGY = HERE.parent / 'topology'


def parse_itp(path):
    atoms, bonds, section, skip = [], set(), None, False
    for raw in Path(path).read_text().splitlines():
        line = raw.split(';')[0].strip()
        if not line:
            continue
        if line.startswith('#ifdef FLEXIBLE'):
            skip = True  # the same pairs are listed again as constraints
            continue
        if line.startswith('#ifdef') or line.startswith('#ifndef'):
            skip = False if line.startswith('#ifndef FLEXIBLE') else line.startswith('#ifdef POSRES')
            continue
        if line.startswith('#endif'):
            skip = False
            continue
        m = re.match(r'\[\s*(\w+)\s*\]', line)
        if m:
            section = m.group(1)
            continue
        if skip:
            continue
        f = line.split()
        if section == 'atoms':
            atoms.append(dict(type=f[1], resid=int(f[2]), resname=f[3], name=f[4], virtual=(len(f) > 7 and float(f[7]) == 0.0)))
        elif section in ('bonds', 'constraints'):
            bonds.add(tuple(sorted((int(f[0]) - 1, int(f[1]) - 1))))
        elif section == 'virtual_sitesn':
            site = int(f[0]) - 1
            for other in f[2:]:
                bonds.add(tuple(sorted((site, int(other) - 1))))
    return atoms, sorted(bonds)


def bead_radius_nm(bead_type):
    return 0.17 if bead_type.startswith('T') else 0.205 if bead_type.startswith('S') else 0.235


def sites_of(atoms):
    out = {}
    for i, a in enumerate(atoms):
        if a['resname'] in AROMATIC and a['name'] != 'BB':
            out.setdefault(a['resid'], []).append(i)
    return [out[k] for k in sorted(out)]


def make_whole(xyz, box, n_per):
    x = np.asarray(xyz, dtype=np.float64).reshape(-1, n_per, 3)
    d = x - x[:, :1, :]
    d -= box * np.round(d / box)
    return x[:, :1, :] + d


def wrap_by_molecule(x, box):
    """Shift whole molecules so that their geometric centres lie inside the box."""
    centre = x.mean(axis=1)
    return x - (np.floor(centre / box) * box)[:, None, :]


def bead_contacts(x, box, cutoff=CUTOFF_NM, select=None):
    n_mol, n_per, _ = x.shape
    flat = x.reshape(-1, 3)
    index = np.arange(len(flat)) if select is None else np.asarray(select)
    pos = np.mod(flat[index], box)
    pos = np.where(pos >= box, 0.0, pos)
    tree = cKDTree(pos, boxsize=box)
    pairs = tree.query_pairs(cutoff, output_type='ndarray')
    if len(pairs) == 0:
        return np.empty((0, 2), np.int64)
    pairs = index[pairs]
    keep = (pairs[:, 0] // n_per) != (pairs[:, 1] // n_per)
    return np.sort(pairs[keep], axis=1)


def qualified_edges(x, box):
    n_per = x.shape[1]
    pairs = bead_contacts(x, box)
    if len(pairs) == 0:
        return np.empty((0, 2), np.int64)
    mol = pairs // n_per
    swap = mol[:, 0] > mol[:, 1]
    pairs[swap] = pairs[swap][:, ::-1]
    mol = pairs // n_per
    key = mol[:, 0] * x.shape[0] + mol[:, 1]
    order = np.argsort(key, kind='stable')
    key, pairs = key[order], pairs[order]
    cut = np.flatnonzero(np.diff(key)) + 1
    out = []
    for block in np.split(np.arange(len(key)), cut):
        if len(np.unique(pairs[block, 0])) >= 2 and len(np.unique(pairs[block, 1])) >= 2:
            out.append((key[block[0]] // x.shape[0], key[block[0]] % x.shape[0]))
    return np.asarray(out, dtype=np.int64).reshape(-1, 2)


def site_masks(x, box, sites):
    """Aromatic site contacts as {(u, v): mask} with u < v; mask bit = 1 << (2 * site_u + site_v)."""
    n_mol, n_per, _ = x.shape
    per_molecule = sites if (len(sites) == n_mol and isinstance(sites[0][0], (list, tuple))) else [sites] * n_mol
    site_of_bead = np.full((n_mol, n_per), -1)
    for m, mine in enumerate(per_molecule):
        for s, beads in enumerate(mine):
            site_of_bead[m, beads] = s
    select = np.flatnonzero(site_of_bead.ravel() >= 0)
    pairs = bead_contacts(x, box, select=select)
    out = {}
    for a, b in pairs:
        u, v = a // n_per, b // n_per
        su, sv = site_of_bead[u, a % n_per], site_of_bead[v, b % n_per]
        if u > v:
            u, v, su, sv = v, u, sv, su
        out[(int(u), int(v))] = out.get((int(u), int(v)), 0) | (1 << (2 * int(su) + int(sv)))
    return out


def components(n, edges):
    parent = np.arange(n)

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i
    for u, v in np.asarray(edges, dtype=np.int64).reshape(-1, 2):
        a, b = find(int(u)), find(int(v))
        if a != b:
            parent[max(a, b)] = min(a, b)
    label = np.array([find(i) for i in range(n)])
    values, counts = np.unique(label, return_counts=True)
    order = np.lexsort((values, -counts))
    return label, values[order], counts[order]


def unfold_component(x, box, edges, members):
    members = [int(m) for m in members]
    inside = set(members)
    nbr = {m: [] for m in members}
    for u, v in edges:
        if int(u) in inside and int(v) in inside:
            nbr[int(u)].append(int(v))
            nbr[int(v)].append(int(u))
    out, seen, queue = x.copy(), {members[0]}, [members[0]]
    while queue:
        i = queue.pop(0)
        ci = out[i].mean(axis=0)
        for j in nbr[i]:
            if j not in seen:
                d = out[j].mean(axis=0) - ci
                out[j] = out[j] - box * np.round(d / box)
                seen.add(j)
                queue.append(j)
    return out


CLASS_OF_MASK = {}
for _name, _masks in (('one edge', (1, 2, 4, 8)), ('dual, first molecule uses two sites', (5, 10)), ('dual, second molecule uses two sites', (3, 12)),
                      ('parallel', (9,)), ('crossed', (6,)), ('three edges', (7, 11, 13, 14)), ('four edges', (15,))):
    for _m in _masks:
        CLASS_OF_MASK[_m] = _name


def write_pdb(path, x, atoms, bonds, chain_of_mol, b_of_mol, box=None, title='', q_of_mol=None, scale=10.0):
    n_mol, n_per, _ = x.shape
    per_molecule = isinstance(atoms[0], list)
    atoms_of = atoms if per_molecule else [atoms] * n_mol
    bonds_of = bonds if per_molecule else [bonds] * n_mol
    lines = ['TITLE     ' + title[:68]] if title else []
    if box is not None:
        lines.append('CRYST1%9.3f%9.3f%9.3f%7.2f%7.2f%7.2f P 1           1' % (box[0] * scale, box[1] * scale, box[2] * scale, 90, 90, 90))
    serial, resi = 0, 0
    for m in range(n_mol):
        last = None
        for k, a in enumerate(atoms_of[m]):
            serial += 1
            if a['resid'] != last:
                resi += 1
                last = a['resid']
            q = bead_radius_nm(a['type']) * scale if q_of_mol is None else q_of_mol[m]
            px, py, pz = x[m, k] * scale
            lines.append('HETATM%5d %-4s %3s %1s%4d    %8.3f%8.3f%8.3f%6.2f%6.2f      %-4s%2s' % (
                serial % 100000, a['name'][:4], a['resname'][:3], chain_of_mol[m], resi % 10000, px, py, pz, q, b_of_mol[m], ('%04d' % (m % 10000)), 'C'))
    if n_mol * n_per < 99999:
        for m in range(n_mol):
            for i, j in bonds_of[m]:
                lines.append('CONECT%5d%5d' % (m * n_per + i + 1, m * n_per + j + 1))
    lines.append('END')
    Path(path).write_text('\n'.join(lines) + '\n')
