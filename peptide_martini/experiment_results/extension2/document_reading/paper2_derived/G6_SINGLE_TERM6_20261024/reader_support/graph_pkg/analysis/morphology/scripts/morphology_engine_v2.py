#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
morphology_engine_v2 (2026-07-23) — fixes C0/C1/M1/M2/M3/m1/m2 of v1.
★C0 unit contract: everything in nm. Unsuffixed box/cutoff/excl are forbidden. The MDAnalysis entry converts only once (Å×0.1→nm).
★Periodic molecular multigraph (resolves M1/M2/cluster-topology inconsistency in one step):
  node=molecule; edge=intermolecular bead contact, keeping the integer image shift; parallel edges of the same molecule pair with different shifts are kept;
  connected components and winding are computed on [the same molecular graph]; scan all components (no top-5); rank per cluster; the system takes the max.
★rank only denotes the number of independent periodic directions; it does not equal "2D membrane". Periodic proximity ≠ physical binding (for the 0.6nm proximity graph see the two-layer graph of schema v0.2).
"""
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.stats import special_ortho_group
from collections import deque, defaultdict

DEFAULT_CUTOFF_NM = 0.6
DEFAULT_EXCLUSION_NM = 0.21

def _wrap(pos_nm, box_nm):
    w = np.asarray(pos_nm, float) % box_nm
    return np.minimum(w, np.nextafter(np.asarray(box_nm, float), 0.0))

def angstrom_to_nm(x_A):
    return np.asarray(x_A, float) * 0.1

def assert_concentration(N, box_nm, expected_M, tol=0.05):
    """panel assertion: 1200/20³ nm³ ≈ 0.249 M. Guards against mixing Å/nm (mixing would be off by 1000×)."""
    num_density = N / (np.prod(np.asarray(box_nm, float)))     # /nm³
    molar = num_density / 0.6022140857                          # 1 /nm³ = 1/0.602 M
    ok = abs(molar - expected_M) / expected_M < tol
    return ok, molar

def _bead_mol_index(mol_ids):
    umol = np.unique(mol_ids)
    remap = {m: i for i, m in enumerate(umol)}
    return np.array([remap[m] for m in mol_ids]), len(umol)

def _winding_rank_of_edges(edges):
    """edges: list of (u,v,jump_tuple). BFS accumulates integer offsets, non-tree edges give winding vectors, matrix_rank.
    rank is robust to the sign of jump (rank{w}==rank{-w}), so the sign convention does not affect rank."""
    if not edges:
        return 0, []
    nodes = sorted(set([e[0] for e in edges]) | set([e[1] for e in edges]))
    idx = {n: i for i, n in enumerate(nodes)}
    adj = [[] for _ in nodes]
    for (u, v, j) in edges:
        j = np.array(j, int)
        adj[idx[u]].append((idx[v], j)); adj[idx[v]].append((idx[u], -j))
    U = [None] * len(nodes); W = []
    for s in range(len(nodes)):
        if U[s] is not None: continue
        U[s] = np.zeros(3, int); dq = deque([s])
        while dq:
            i = dq.popleft()
            for (jn, shift) in adj[i]:
                if U[jn] is None:
                    U[jn] = U[i] + shift; dq.append(jn)
                else:
                    w = U[i] + shift - U[jn]
                    if np.any(w != 0):
                        nz = np.flatnonzero(w); W.append(tuple(w if w[nz[0]] > 0 else -w))
    W = sorted(set(W))
    rank = int(np.linalg.matrix_rank(np.array(W))) if W else 0
    return rank, W

def molecular_multigraph(pos_nm, mol_ids, box_nm, cutoff_nm=DEFAULT_CUTOFF_NM):
    box = np.asarray(box_nm, float)
    midx, nmol = _bead_mol_index(mol_ids)
    if nmol == 0:
        return dict(status='NA_technical', reason='empty_frame')
    pos = _wrap(pos_nm, box)
    pairs = cKDTree(pos, boxsize=box).query_pairs(r=cutoff_nm, output_type='ndarray')
    mol_edges = []; min_inter = np.inf
    if len(pairs):
        ma, mb = midx[pairs[:, 0]], midx[pairs[:, 1]]
        cross = ma != mb
        if cross.any():
            pa, pb = pairs[cross, 0], pairs[cross, 1]; ma, mb = ma[cross], mb[cross]
            d = pos[pb] - pos[pa]
            jump = np.round(d / box).astype(int)
            dw = d - box * np.round(d / box)
            min_inter = float(np.linalg.norm(dw, axis=1).min())
            for k in range(len(ma)):
                u, v, j = ma[k], mb[k], jump[k]
                if u < v: mol_edges.append((int(u), int(v), tuple(j)))
                else:     mol_edges.append((int(v), int(u), tuple(-j)))
    # connected components (ignoring jump)
    if mol_edges:
        eu = np.array([e[0] for e in mol_edges]); ev = np.array([e[1] for e in mol_edges])
        A = csr_matrix((np.ones(len(eu) * 2), (np.r_[eu, ev], np.r_[ev, eu])), shape=(nmol, nmol))
        ncomp, labels = connected_components(A, directed=False)
    else:
        labels = np.arange(nmol); ncomp = nmol
    # winding rank per component (same molecular graph)
    comp_edges = defaultdict(list)
    for (u, v, j) in mol_edges: comp_edges[labels[u]].append((u, v, j))
    comp_rank = {}
    for comp in range(ncomp):
        comp_rank[comp], _ = _winding_rank_of_edges(comp_edges.get(comp, []))
    # intra: whether the beads within each molecule are connected
    disc = 0
    for i in range(nmol):
        bi = np.where(midx == i)[0]
        if len(bi) <= 1: continue
        p2 = cKDTree(pos[bi], boxsize=box).query_pairs(r=cutoff_nm, output_type='ndarray')
        if len(p2) == 0: disc += 1; continue
        a2 = csr_matrix((np.ones(len(p2) * 2), (np.r_[p2[:, 0], p2[:, 1]], np.r_[p2[:, 1], p2[:, 0]])), shape=(len(bi), len(bi)))
        nc, _ = connected_components(a2, directed=False)
        if nc > 1: disc += 1
    return dict(status='ok', mol_labels=labels, ncomp=int(ncomp), comp_rank=comp_rank,
                intra_disconnect_rate=disc / nmol,
                min_inter_molecular_distance_nm=(min_inter if min_inter < np.inf else np.nan))

def frame_stats(pos_nm, mol_ids, box_nm, cutoff_nm=DEFAULT_CUTOFF_NM):
    g = molecular_multigraph(pos_nm, mol_ids, box_nm, cutoff_nm)
    if g['status'] != 'ok':
        return dict(status=g['status'], reason=g.get('reason'))
    labels = g['mol_labels']; nmol = len(labels)
    sizes = np.bincount(labels)
    largest = int(sizes.max())
    max_rank = max(g['comp_rank'].values()) if g['comp_rank'] else 0     # ★scan all components
    p = sizes / nmol; m = p > 0
    entropy = float(-(p[m] * np.log(p[m])).sum())                        # ★mask, entropy non-negative
    order = np.argsort(sizes)[::-1]
    return dict(status='ok', n_clusters=int(len(sizes)), largest_n=largest,
                largest_frac=largest / nmol, max_winding_rank=int(max_rank),
                any_winding=int(max_rank > 0), cluster_entropy=max(0.0, entropy),
                intra_disconnect_rate=g['intra_disconnect_rate'],
                min_inter_molecular_distance_nm=g['min_inter_molecular_distance_nm'],
                topk=sizes[order[:3]].tolist())

def rigid_null(mono_nm, N, box_nm, exclusion_nm=DEFAULT_EXCLUSION_NM, cutoff_nm=DEFAULT_CUTOFF_NM,
               n_samples=1, rng=None, max_attempts_factor=60):
    """Rigid-body random null. ★C1: placed_N != N raises an error for the whole batch (does not silently return a smaller N). ★M3: Haar rotation.
    Returns frame_stats + placed/requested/tries/acceptance for each sample."""
    if rng is None: rng = np.random.default_rng()
    box = np.asarray(box_nm, float); mono = np.asarray(mono_nm, float); bpm = len(mono)
    results = []
    for si in range(n_samples):
        placed = []; ids = []; tree = None; nok = 0; tries = 0; maxtries = N * max_attempts_factor
        while nok < N and tries < maxtries:
            tries += 1
            R = special_ortho_group.rvs(3, random_state=rng)      # Haar uniform
            center = rng.random(3) * box
            beads = _wrap((mono @ R.T) + center, box)
            if placed:
                dmin, _ = tree.query(beads, k=1)
                if dmin.min() < exclusion_nm: continue
            placed.append(beads); ids += [nok] * bpm; nok += 1
            tree = cKDTree(np.vstack(placed), boxsize=box)
        if nok < N:
            raise RuntimeError(f"null placement exhausted: placed {nok}/{N} (sample {si}, tries={tries}, "
                               f"box_nm={list(box)}, excl_nm={exclusion_nm}). Density too high or unit/box size error — whole batch fails, no misusable null is generated.")
        allb = np.vstack(placed); mol_ids = np.array(ids)
        st = frame_stats(allb, mol_ids, box, cutoff_nm)
        st.update(placed_N=nok, requested_N=N, tries=tries, acceptance_rate=nok / tries)
        results.append(st)
    return results
