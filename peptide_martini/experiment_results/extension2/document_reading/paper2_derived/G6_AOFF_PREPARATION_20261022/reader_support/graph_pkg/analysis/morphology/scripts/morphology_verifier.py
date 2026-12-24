#!/usr/bin/env python3
"""Recompute the graph and its winding with a union-find implementation."""
import json
import hashlib
import numpy as np
from collections import deque, defaultdict


class WitnessError(RuntimeError):
    pass


# integer HNF (row form)
def _hnf(rows):
    M = [list(int(x) for x in r) for r in rows if any(int(x) for x in r)]
    if not M:
        return ()
    ncols = len(M[0])
    M = [row[:] for row in M]
    n = len(M)
    r = 0
    for c in range(ncols):
        while True:
            nz = [i for i in range(r, n) if M[i][c] != 0]
            if not nz:
                break
            piv = min(nz, key=lambda i: abs(M[i][c]))
            M[r], M[piv] = M[piv], M[r]
            changed = False
            for i in range(r + 1, n):
                if M[i][c] != 0:
                    q = M[i][c] // M[r][c]
                    if q:
                        M[i] = [a - q * b for a, b in zip(M[i], M[r])]
                        changed = True
            if not any(M[i][c] != 0 for i in range(r + 1, n)):
                break
            if not changed:
                break
        if any(M[i][c] != 0 for i in range(r, n)):
            if M[r][c] < 0:
                M[r] = [-a for a in M[r]]
            # reduce the rows above mod pivot (for uniqueness)
            for i in range(r):
                if M[r][c] != 0:
                    q = M[i][c] // M[r][c]
                    if q:
                        M[i] = [a - q * b for a, b in zip(M[i], M[r])]
            r += 1
        if r == n:
            break
    basis = tuple(tuple(row) for row in M[:r] if any(row))
    return basis


def sublattice_hnf(gens):
    return _hnf(list(gens))


def same_sublattice(A, B):
    return _hnf(list(A)) == _hnf(list(B))


class _UF:
    def __init__(self, n):
        self.p = list(range(n))

    def find(self, x):
        while self.p[x] != x:
            self.p[x] = self.p[self.p[x]]
            x = self.p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra != rb:
            self.p[ra] = rb


def _cross_edges(pc, cutoff):
    w = np.asarray(pc.wrapped_nm, float)
    k = np.asarray(pc.image_offsets_int, int)
    L = np.diag(pc.box_matrix_nm)
    mid = np.asarray(pc.molecule_ids)
    umol = {m: i for i, m in enumerate(np.unique(mid))}
    midx = np.array([umol[m] for m in mid])
    n = len(w)
    nb = np.maximum(np.floor(L / cutoff).astype(int), 1)  # buckets per axis
    cell = np.minimum((w / L * nb).astype(int), nb - 1)
    buckets = defaultdict(list)
    for i in range(n):
        buckets[(int(cell[i, 0]), int(cell[i, 1]), int(cell[i, 2]))].append(i)
    c2 = cutoff * cutoff
    edges = set()
    offs = [(dx, dy, dz) for dx in (-1, 0, 1) for dy in (-1, 0, 1) for dz in (-1, 0, 1)]
    for (cx, cy, cz), members in buckets.items():
        for (dx, dy, dz) in offs:
            nc = ((cx + dx) % nb[0], (cy + dy) % nb[1], (cz + dz) % nb[2])
            if nc not in buckets:
                continue
            for a in members:
                for b in buckets[nc]:
                    if b <= a or midx[a] == midx[b]:
                        continue
                    d = w[b] - w[a]
                    q = np.round(d / L).astype(int)
                    dmic = d - L * q
                    if float(dmic @ dmic) <= c2:
                        u, v = int(midx[a]), int(midx[b])
                        s = k[a] - k[b] - q
                        if u < v:
                            edges.add((u, v, tuple(int(x) for x in s)))
                        else:
                            edges.add((v, u, tuple(int(-x) for x in s)))
    return sorted(edges), len(umol)


def _sign_norm(v):
    v = np.asarray(v, int)
    nz = np.flatnonzero(v)
    return tuple(int(x) for x in (v if (len(nz) and v[nz[0]] > 0) else -v))


def _rev(e):
    (u, v, s) = e
    return (v, u, tuple(-x for x in s))


def _component_winding(nodes, edges):
    idx = {nd: i for i, nd in enumerate(nodes)}
    adj = [[] for _ in nodes]
    for (u, v, s) in edges:
        adj[idx[u]].append((idx[v], np.array(s, int), (u, v, s)))
        adj[idx[v]].append((idx[u], -np.array(s, int), _rev((u, v, s))))
    U = [None] * len(nodes)
    tree_edge = [None] * len(nodes)
    par_local = [None] * len(nodes)  # parent in local idx
    depth = [0] * len(nodes)
    fundamentals = []  # (gen_vec, node_i_label, node_j_label, nontree_dir_edge)
    for start in range(len(nodes)):
        if U[start] is not None:
            continue
        U[start] = np.zeros(3, int)
        dq = deque([start])
        while dq:
            i = dq.popleft()
            for (j, s, de) in adj[i]:
                if U[j] is None:
                    U[j] = U[i] + s
                    par_local[j] = i
                    depth[j] = depth[i] + 1
                    tree_edge[j] = de  # de: i_label → j_label
                    dq.append(j)
                elif par_local[i] != j or _rev(de) != tree_edge[i]:
                    wvec = U[i] + s - U[j]
                    if np.any(wvec != 0):
                        fundamentals.append((wvec, i, j, de))

    def up_edge(child_local):
        return _rev(tree_edge[child_local])

    def down_edge(child_local):
        return tree_edge[child_local]

    def cycle_for(i, j, nontree):
        a, b = i, j
        pa, pb = [], []
        while depth[a] > depth[b]:
            pa.append(a); a = par_local[a]
        while depth[b] > depth[a]:
            pb.append(b); b = par_local[b]
        while a != b:
            pa.append(a); a = par_local[a]
            pb.append(b); b = par_local[b]
        _ = a
        edges_up = [up_edge(x) for x in pa]  # i → ... → lca
        edges_down = [down_edge(x) for x in reversed(pb)]  # lca → ... → j
        close = _rev(nontree)  # j → i
        return edges_up + edges_down + [close]

    gens = sorted({_sign_norm(wvec) for (wvec, i, j, de) in fundamentals})
    # record one source fundamental cycle for each generator (for the witness)
    src = {}
    for (wvec, i, j, de) in fundamentals:
        g = _sign_norm(wvec)
        src.setdefault(g, (i, j, de))
    wit = {}
    for g in gens:
        i, j, de = src[g]
        cyc = cycle_for(i, j, de)
        ssum = sum((np.array(e[2], int) for e in cyc), np.zeros(3, int))
        if tuple(int(x) for x in ssum) != g:  # cycle direction opposite to sign-norm → negate as a whole
            cyc = [_rev(e) for e in reversed(cyc)]
            ssum = sum((np.array(e[2], int) for e in cyc), np.zeros(3, int))
        if not cyc or cyc[0][0] != cyc[-1][1] or tuple(int(x) for x in ssum) != g:
            raise WitnessError(f'generator {g} has no valid witness (certificate construction failed, label not deleted)')
        wit[g] = cyc
    axis = sorted(set(int(a) for a in np.flatnonzero(np.any(np.array(gens) != 0, axis=0)))) if gens else []
    rank = len(_hnf(gens))
    return rank, [list(g) for g in gens], axis, {g: wit[g] for g in gens}


class _RawPC:
    _is_raw_internal = True

    def __init__(self, wrapped, k, box, mid):
        self.wrapped_nm = np.asarray(wrapped, float)
        self.image_offsets_int = np.asarray(k)
        self.box_matrix_nm = np.asarray(box, float)
        self.molecule_ids = np.asarray(mid)


def validate_raw(wrapped, k, box, mid, cutoff):
    w = np.asarray(wrapped, float)
    kk = np.asarray(k)
    b = np.asarray(box, float)
    m = np.asarray(mid)
    if b.shape != (3, 3):
        return False, 'bad_box_shape'
    if not np.all(np.isfinite(b)):
        return False, 'non_finite_box'
    if np.any(np.abs(b - np.diag(np.diag(b))) > 1e-9):
        return False, 'non_orthorhombic_box'
    L = np.diag(b)
    if np.any(L <= 0):
        return False, 'non_positive_box_length'
    c = float(cutoff)
    if not np.isfinite(c) or c <= 0 or c >= float(L.min()) / 2:
        return False, 'bad_cutoff'
    if w.ndim != 2 or w.shape[1] != 3:
        return False, 'bad_wrapped_shape'
    if m.ndim != 1:
        return False, 'bad_molecule_ids_shape'
    if kk.shape != w.shape:
        return False, 'shape_mismatch'
    if w.shape[0] == 0:
        return False, 'empty_coordinates'
    if w.shape[0] != len(m):
        return False, 'molecule_ids_length_mismatch'
    if not np.all(np.isfinite(w)):
        return False, 'non_finite_coordinate'
    kf = np.asarray(kk, float)
    if not np.all(np.isfinite(kf)) or not np.array_equal(kf, np.round(kf)):
        return False, 'non_integer_offset'
    if np.any(w < 0) or np.any(w >= L):
        return False, 'wrapped_out_of_cell'
    return True, ''


def verify_frame(pc, cutoff):
    if hasattr(pc, 'is_usable') and not pc.is_usable():
        return dict(status='NA_technical',
                    reason=getattr(pc, 'reason_code', 'not_usable'),
                    n_components=None, max_rank=None, components=[])
    ok, reason = validate_raw(pc.wrapped_nm, pc.image_offsets_int,
                              pc.box_matrix_nm, pc.molecule_ids, cutoff)
    if not ok:
        return dict(status='NA_technical', reason=reason,
                    n_components=None, max_rank=None, components=[])
    edges, nmol = _cross_edges(pc, cutoff)
    uf = _UF(nmol)
    for (u, v, s) in edges:
        uf.union(u, v)
    comp_nodes = defaultdict(list)
    for m in range(nmol):
        comp_nodes[uf.find(m)].append(m)
    comp_edges = defaultdict(list)
    for (u, v, s) in edges:
        comp_edges[uf.find(u)].append((u, v, s))
    comps = []
    for root, nodes in comp_nodes.items():
        rank, gens, axis, wit = _component_winding(sorted(nodes), comp_edges.get(root, []))
        comps.append(dict(members=sorted(int(x) for x in nodes), rank=rank, axis=axis,
                          generators=gens, hnf=[list(h) for h in _hnf(gens)],
                          witnesses={tuple(g): wit[tuple(g)] for g in [tuple(x) for x in gens]},
                          edge_multiset=sorted(comp_edges.get(root, []))))
    comps.sort(key=lambda c: c['members'])
    return dict(status='ok', n_components=len(comps),
                max_rank=max((c['rank'] for c in comps), default=0), components=comps)


def certificate_json(vframe):
    def clean(c):
        return dict(members=list(c['members']), rank=c['rank'], axis=list(c['axis']),
                    generators=[list(g) for g in c['generators']],
                    hnf=[list(h) for h in c['hnf']],
                    witnesses={','.join(map(str, g)): [list(e[:2]) + [list(e[2])] for e in cyc]
                               for g, cyc in c['witnesses'].items()},
                    edge_multiset=[list(e[:2]) + [list(e[2])] for e in c['edge_multiset']])
    return json.dumps(dict(n_components=vframe['n_components'], max_rank=vframe['max_rank'],
                           components=[clean(c) for c in vframe['components']]),
                      sort_keys=True)


CERT_VERSION = 'cert-v1-2026-07-24'


def _input_hash(pc, cutoff):
    h = hashlib.sha256()
    for arr in (np.asarray(pc.wrapped_nm), np.asarray(pc.image_offsets_int),
                np.asarray(pc.box_matrix_nm), np.asarray(pc.molecule_ids)):
        h.update(np.ascontiguousarray(arr).tobytes())
    h.update(repr(float(cutoff)).encode())
    return h.hexdigest()[:32]


def issue_certificate(pc, cutoff, seed_material='', frame_fn=None):
    import morphology_engine_v21 as _eng
    if not isinstance(pc, _eng.PeriodicCoordinates):
        raise RuntimeError('issue_certificate accepts only engine.PeriodicCoordinates instances, rejects raw/duck-typed entry')
    vf = verify_frame(pc, cutoff)
    if vf.get('status') != 'ok':
        return dict(certificate_version=CERT_VERSION, status='NA_technical',
                    reason=vf.get('reason'), input_hash=_input_hash(pc, cutoff),
                    units='nm', cutoff_nm=float(cutoff),
                    box_matrix_nm=np.asarray(pc.box_matrix_nm).tolist())
    expected_digest = hashlib.sha256(repr(_frame_signature(vf)).encode()).hexdigest()[:16]
    guard_target = getattr(frame_fn, '_guard_target_id', 'verifier' if frame_fn is None
                           else f'custom:{getattr(frame_fn, "__name__", repr(frame_fn))}')
    guard = gauge_guard(pc, cutoff, seed_material=seed_material, frame_fn=frame_fn)
    if not guard['ok']:
        raise RuntimeError(f'gauge_guard failed, certificate refused: {guard}')
    if guard.get('base_sig_digest') != expected_digest:
        raise RuntimeError('guard actual baseline != verifier (topology_source) baseline, certificate refused (dual-baseline protection)')
    return dict(certificate_version=CERT_VERSION, status='ok',
                input_hash=_input_hash(pc, cutoff), units='nm', cutoff_nm=float(cutoff),
                box_matrix_nm=np.asarray(pc.box_matrix_nm).tolist(),
                seed_material=str(seed_material),
                topology_source='verifier', topology_source_digest=expected_digest,
                guard_target=guard_target, verifier_sha=_self_sha(), gauge_guard=guard,
                topology=json.loads(certificate_json(vf)))


def _self_sha():
    try:
        return hashlib.sha256(open(__file__, 'rb').read()).hexdigest()[:16]
    except Exception:
        return None


def _frame_signature(vframe):
    if vframe.get('status') != 'ok':
        return ('NA', vframe.get('reason'))
    sig = []
    for c in sorted(vframe['components'], key=lambda x: tuple(x['members'])):
        adjacency = tuple(sorted((int(u), int(v)) for (u, v, s) in c['edge_multiset']))
        sig.append((tuple(c['members']), c['rank'], tuple(c['axis']),
                    tuple(tuple(h) for h in c['hnf']), int(c['rank'] > 0), adjacency))
    return tuple(sig)


def _whole(pc):
    return np.asarray(pc.wrapped_nm, float) + np.diag(np.asarray(pc.box_matrix_nm, float)) \
        * np.asarray(pc.image_offsets_int, int)


def _rewrap(whole, box):
    L = np.diag(box)
    k = np.floor(whole / L).astype(int)
    w = np.minimum(whole - L * k, np.nextafter(L, 0.0))
    return w, k


def verifier_frame_fn(wrapped, k, box, mid, cutoff):
    return verify_frame(_RawPC(wrapped, k, box, mid), cutoff)


def make_engine_frame_fn(engine):
    def fn(wrapped, k, box, mid, cutoff):
        whole = np.asarray(wrapped, float) + np.diag(np.asarray(box, float)) * np.asarray(k, int)
        pc = engine.from_exact_whole(whole, mid, box)
        if not pc.is_usable():
            return dict(status='NA_technical', reason=pc.reason_code, components=[])
        st = engine.frame_stats_periodic(pc, cutoff)
        comps = []
        for c in st['components']:
            comps.append(dict(members=sorted(c['members']), rank=c['rank'],
                              axis=list(c['axis']), hnf=[list(h) for h in _hnf(c['generators'])],
                              edge_multiset=list(c.get('edge_multiset', []))))
        return dict(status='ok', components=comps)
    esha = None
    try:
        esha = hashlib.sha256(open(engine.__file__, 'rb').read()).hexdigest()[:16]
    except Exception:
        pass
    fn._guard_target_id = f'engine:{getattr(engine, "__name__", "?")}@{esha}'
    return fn


def gauge_guard(pc, cutoff, seed_material='', n_permol=2, frame_fn=None):
    if frame_fn is None:
        frame_fn = verifier_frame_fn
    box = np.asarray(pc.box_matrix_nm, float)
    L = np.diag(box)
    mid = np.asarray(pc.molecule_ids)
    whole = _whole(pc)
    base = frame_fn(pc.wrapped_nm, pc.image_offsets_int, box, mid, cutoff)
    if base.get('status') != 'ok':
        return dict(ok=False, reason='base_not_status_ok', at='base',
                    base_status=base.get('status'))
    base_sig = _frame_signature(base)

    pos_members = None
    for c in base.get('components', []):
        if c['rank'] > 0:
            pos_members = set(c['members'])
            break
    umol = {m: i for i, m in enumerate(np.unique(mid))}
    midx = np.array([umol[m] for m in mid])
    com = whole[np.isin(midx, list(pos_members))].mean(0) if pos_members else whole.mean(0)
    to_center = L / 2 - com

    hx, hy, hz = L[0] / 2, L[1] / 2, L[2] / 2
    transforms = [('center', to_center),
                  ('face_x', np.array([hx, 0, 0])), ('face_y', np.array([0, hy, 0])),
                  ('face_z', np.array([0, 0, hz])), ('edge_xy', np.array([hx, hy, 0])),
                  ('edge_xz', np.array([hx, 0, hz])), ('edge_yz', np.array([0, hy, hz])),
                  ('corner', np.array([hx, hy, hz]))]

    for name, shift in transforms:
        w2, k2 = _rewrap(whole + shift, box)
        r = frame_fn(w2, k2, box, mid, cutoff)
        if r.get('status') != 'ok':
            return dict(ok=False, reason='transform_not_status_ok', at=name)
        if _frame_signature(r) != base_sig:
            return dict(ok=False, reason='gauge_invariance_failed', at=name)

    seed = int(hashlib.sha256(str(seed_material).encode()).hexdigest()[:15], 16)
    rng = np.random.default_rng(seed)
    nmol = len(np.unique(mid))
    for t in range(n_permol):
        n_i = rng.integers(-3, 4, size=(nmol, 3))
        k3 = np.asarray(pc.image_offsets_int, int) + n_i[midx]
        r = frame_fn(pc.wrapped_nm, k3, box, mid, cutoff)
        if r.get('status') != 'ok':
            return dict(ok=False, reason='transform_not_status_ok', at=f'permol_image_{t}')
        if _frame_signature(r) != base_sig:
            return dict(ok=False, reason='gauge_invariance_failed', at=f'permol_image_{t}')

    transform_names = [n for n, _ in transforms] + [f'permol_image_{t}' for t in range(n_permol)]
    return dict(ok=True, reason='', n_transforms=len(transform_names),
                transform_names=transform_names, n_permol=n_permol,
                base_sig_digest=hashlib.sha256(repr(base_sig).encode()).hexdigest()[:16])


def deterministic_sample(seed_material, rate):
    h = int(hashlib.sha256(str(seed_material).encode()).hexdigest()[:15], 16)
    return (h % 1000000) / 1000000.0 < rate
