#!/usr/bin/env python3
"""Periodic contact graph, winding and shape measures of aggregates (nm)."""
import hashlib
from dataclasses import dataclass, field
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from collections import deque, defaultdict

VERSION = 'v2.1-2026-07-24'
DEFAULT_CUTOFF_NM = 0.6
D_MAX_CHEM_NM = 2.5
_HALF_BOX_TOL = 1e-6
L_BOND_MAX_NM = 0.6
ORTHO_OFFDIAG_TOL_NM = 1e-9

_CTOR_TOKEN = object()


def half_box_tie(ratio):
    r = np.asarray(ratio, float)
    frac = np.abs(r - np.round(r))
    return bool(np.any(np.abs(frac - 0.5) < _HALF_BOX_TOL))


class MalformedInput(ValueError):
    pass


@dataclass(frozen=True)
class PeriodicCoordinates:
    wrapped_nm: np.ndarray
    image_offsets_int: np.ndarray
    molecule_ids: np.ndarray
    box_matrix_nm: np.ndarray  # 3×3 (1D input converted to diagonal automatically)
    validation_status: str = 'unvalidated'
    reason_code: str = ''
    constructor_kind: str = ''
    version: str = VERSION
    _token: object = field(default=None, init=False, repr=False, compare=False)

    def __post_init__(self):
        k = np.asarray(self.image_offsets_int)
        if not np.issubdtype(k.dtype, np.integer):
            if not np.allclose(k, np.round(k)):
                raise MalformedInput('non_integer_image_offset')
        object.__setattr__(self, 'box_matrix_nm', _as_box_matrix(self.box_matrix_nm))
        for name in ('wrapped_nm', 'image_offsets_int', 'molecule_ids', 'box_matrix_nm'):
            a = np.array(getattr(self, name), copy=True)
            a.flags.writeable = False
            object.__setattr__(self, name, a)

    @property
    def box_lengths_nm(self):
        return np.diag(self.box_matrix_nm)

    def is_usable(self):
        return self.validation_status == 'valid' and self._token is _CTOR_TOKEN


def _bless(pc):
    object.__setattr__(pc, '_token', _CTOR_TOKEN)
    return pc


def _as_box_matrix(box):
    b = np.asarray(box, float)
    if b.ndim == 1:
        return np.diag(b)
    if b.shape == (3, 3):
        return b
    raise MalformedInput('bad_box_shape')


def _require_finite_positive_box(box_m):
    b = np.asarray(box_m, float)
    if not np.all(np.isfinite(b)):
        raise MalformedInput('non_finite_box')
    if np.any(np.diag(b) <= 0):
        raise MalformedInput('non_positive_box_length')


def _is_orthorhombic(box_m):
    off = box_m - np.diag(np.diag(box_m))
    return bool(np.all(np.abs(off) < ORTHO_OFFDIAG_TOL_NM)) and bool(np.all(np.diag(box_m) > 0))


def contour_support_bound(bpm, box_lengths_nm, l_bond_max_nm=L_BOND_MAX_NM, r_c_nm=DEFAULT_CUTOFF_NM):
    Lmin = float(np.min(box_lengths_nm))
    D = (int(bpm) - 1) * float(l_bond_max_nm)
    return dict(
        D_contour_nm=D, Lmin_nm=Lmin, l_bond_max_nm=float(l_bond_max_nm), r_c_nm=float(r_c_nm),
        cond1_intramolecular=bool(D < Lmin / 2.0),
        cond2_multiimage=bool(2.0 * D + 2.0 * float(r_c_nm) < Lmin),
        note='operational_support_domain_assumption: harmonic bonds => (bpm-1)*l_bond_max is '
             'NOT a hard mathematical bound; anchor-MIC correctness is CONDITIONAL on this '
             'assumption and must be ENFORCED by the production driver (NOT by the per-frame '
             'extent gate, which is chemical-plausibility only, not a correctness proof)')


def _na(reason, mid, box_m, kind):
    return PeriodicCoordinates(
        wrapped_nm=np.empty((0, 3)), image_offsets_int=np.empty((0, 3), int),
        molecule_ids=np.asarray(mid), box_matrix_nm=box_m,
        validation_status='NA_technical', reason_code=reason, constructor_kind=kind)


def _bead_mol_index(mol_ids):
    umol = np.unique(mol_ids)
    remap = {m: i for i, m in enumerate(umol)}
    return np.array([remap[m] for m in mol_ids]), umol


def _molecule_extent_ok(whole, midx, nmol):
    """Maximum axial extent of each molecule in whole coordinates < D_MAX_CHEM."""
    mx = 0.0
    for i in range(nmol):
        p = whole[midx == i]
        if len(p) <= 1:
            continue
        mx = max(mx, float((p.max(0) - p.min(0)).max()))
    return mx < D_MAX_CHEM_NM, mx


def from_exact_whole(whole_nm, molecule_ids, box):
    kind = 'from_exact_whole'
    box_m = _as_box_matrix(box)
    _require_finite_positive_box(box_m)
    if not _is_orthorhombic(box_m):
        return _na('non_orthorhombic_box', molecule_ids, box_m, kind)
    whole = np.asarray(whole_nm, float)
    if whole.shape[0] != len(np.asarray(molecule_ids)):
        raise MalformedInput('molecule_ids_length_mismatch')
    if not np.all(np.isfinite(whole)):
        raise MalformedInput('non_finite_coordinate')
    L = np.diag(box_m)
    midx, _ = _bead_mol_index(molecule_ids)
    ok, _mx = _molecule_extent_ok(whole, midx, midx.max() + 1)
    if not ok:
        return _na('molecule_exceeds_chem_bound', molecule_ids, box_m, kind)
    k = np.floor(whole / L).astype(int)
    wrapped = np.minimum(whole - L * k, np.nextafter(L, 0.0))
    return _bless(PeriodicCoordinates(
        wrapped_nm=wrapped, image_offsets_int=k, molecule_ids=np.asarray(molecule_ids),
        box_matrix_nm=box_m, validation_status='valid', constructor_kind=kind))


def from_anchor_mic(wrapped_nm, molecule_ids, box, anchor_index=0):
    kind = 'from_anchor_mic'
    box_m = _as_box_matrix(box)
    _require_finite_positive_box(box_m)
    if not _is_orthorhombic(box_m):
        return _na('non_orthorhombic_box', molecule_ids, box_m, kind)
    w = np.asarray(wrapped_nm, float)
    mid = np.asarray(molecule_ids)
    if w.shape[0] != len(mid):
        raise MalformedInput('molecule_ids_length_mismatch')
    if not np.all(np.isfinite(w)):
        raise MalformedInput('non_finite_coordinate')
    L = np.diag(box_m)
    if np.any(w < 0) or np.any(w >= L):
        raise MalformedInput('wrapped_out_of_cell')
    midx, umol = _bead_mol_index(mid)
    nmol = len(umol)
    whole = np.empty_like(w)
    for i in range(nmol):
        idx = np.where(midx == i)[0]
        a = idx[anchor_index % len(idx)]
        d = w[idx] - w[a]
        q = np.round(d / L)
        if np.any(np.abs(np.abs(d / L - np.round(d / L)) - 0.5) < _HALF_BOX_TOL):
            return _na('half_box_tie_intramolecular', mid, box_m, kind)
        whole[idx] = w[a] + (d - L * q)
    ok, _mx = _molecule_extent_ok(whole, midx, nmol)
    if not ok:
        return _na('molecule_exceeds_chem_bound', mid, box_m, kind)
    k = np.round((whole - w) / L).astype(int)
    return _bless(PeriodicCoordinates(
        wrapped_nm=w, image_offsets_int=k, molecule_ids=mid, box_matrix_nm=box_m,
        validation_status='valid', constructor_kind=kind))


def _sign_norm(vec):
    v = np.asarray(vec, int)
    nz = np.flatnonzero(v)
    return tuple(v if (len(nz) and v[nz[0]] > 0) else -v)


def _winding(edges):
    """edges: list[(u,v,shift3)]."""
    if not edges:
        return 0, [], set()
    nodes = sorted({e[0] for e in edges} | {e[1] for e in edges})
    idx = {n: i for i, n in enumerate(nodes)}
    adj = [[] for _ in nodes]
    for (u, v, s) in edges:
        s = np.array(s, int)
        adj[idx[u]].append((idx[v], s)); adj[idx[v]].append((idx[u], -s))
    U = [None] * len(nodes); W = []
    for start in range(len(nodes)):
        if U[start] is not None:
            continue
        U[start] = np.zeros(3, int); dq = deque([start])
        while dq:
            i = dq.popleft()
            for (j, s) in adj[i]:
                if U[j] is None:
                    U[j] = U[i] + s; dq.append(j)
                else:
                    w = U[i] + s - U[j]
                    if np.any(w != 0):
                        W.append(_sign_norm(w))
    gens = sorted(set(W))
    rank = _int_rank_3d(gens)
    axis = set(int(a) for a in np.flatnonzero(np.any(np.array(gens) != 0, axis=0))) if gens else set()
    return rank, [list(g) for g in gens], axis


def _int_rank_3d(vecs):
    def _px(v):
        v = list(v)
        if len(v) != 3:
            raise ValueError('_int_rank_3d accepts only 3-dimensional integer vectors')
        out = []
        for x in v:
            xi = int(round(float(x)))
            if float(x) != xi:
                raise ValueError('_int_rank_3d accepts only integer vectors')
            out.append(xi)
        return out

    def _cross(a, b):
        return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]

    def _dot(a, b):
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]

    vs = [w for w in (_px(v) for v in vecs) if any(x != 0 for x in w)]
    if not vs:
        return 0
    v1 = vs[0]
    v2 = None
    for v in vs[1:]:
        if any(x != 0 for x in _cross(v1, v)):
            v2 = v
            break
    if v2 is None:
        return 1
    n = _cross(v1, v2)
    for v in vs:
        if _dot(n, v) != 0:
            return 3
    return 2


def _hash(obj):
    return hashlib.sha256(repr(obj).encode()).hexdigest()[:16]


def frame_stats_periodic(pc, cutoff_nm=DEFAULT_CUTOFF_NM):
    if not isinstance(pc, PeriodicCoordinates):
        raise MalformedInput('not_periodic_coordinates')
    if not pc.is_usable():
        raise MalformedInput(
            f'graph_core_requires_valid (got status={pc.validation_status}, '
            f'token_ok={pc._token is _CTOR_TOKEN})')
    box_m = pc.box_matrix_nm
    L = np.diag(box_m)
    w = pc.wrapped_nm
    k = pc.image_offsets_int
    if not _is_orthorhombic(box_m):
        raise MalformedInput('graph_core_non_orthorhombic_box')
    if w.shape != k.shape or w.ndim != 2 or w.shape[1] != 3:
        raise MalformedInput('graph_core_shape_mismatch')
    if w.shape[0] != len(np.asarray(pc.molecule_ids)):
        raise MalformedInput('graph_core_molecule_ids_length_mismatch')
    if not np.issubdtype(np.asarray(k).dtype, np.integer):
        raise MalformedInput('graph_core_non_integer_offset')
    if not np.all(np.isfinite(w)) or np.any(w < 0) or np.any(w >= L):
        raise MalformedInput('graph_core_wrapped_out_of_cell')
    midx, umol = _bead_mol_index(pc.molecule_ids)
    nmol = len(umol)
    pairs = cKDTree(w, boxsize=L).query_pairs(r=cutoff_nm, output_type='ndarray')

    mol_edges = []; adjacency = []; min_inter = np.inf
    if len(pairs):
        ma, mb = midx[pairs[:, 0]], midx[pairs[:, 1]]
        cross = ma != mb
        if cross.any():
            pa, pb = pairs[cross, 0], pairs[cross, 1]
            d = w[pb] - w[pa]
            ratio = d / L
            q = np.round(ratio).astype(int)
            if half_box_tie(ratio):
                return dict(status='NA_technical', frame_reason_code='half_box_tie',
                            max_winding_rank=None)
            dw = d - L * q
            min_inter = float(np.linalg.norm(dw, axis=1).min())
            s = k[pa] - k[pb] - q
            ua, ub = midx[pa], midx[pb]
            for t in range(len(ua)):
                u, v = int(ua[t]), int(ub[t])
                sv = tuple(int(x) for x in s[t])
                if u < v:
                    mol_edges.append((u, v, sv)); adjacency.append((u, v))
                else:
                    mol_edges.append((v, u, tuple(-x for x in sv))); adjacency.append((v, u))

    mol_edges = sorted(set(mol_edges))
    # connected components (ignoring s)
    if mol_edges:
        eu = np.array([e[0] for e in mol_edges]); ev = np.array([e[1] for e in mol_edges])
        A = csr_matrix((np.ones(len(eu) * 2), (np.r_[eu, ev], np.r_[ev, eu])), shape=(nmol, nmol))
        ncomp, labels = connected_components(A, directed=False)
    else:
        labels = np.arange(nmol); ncomp = nmol

    comp_edges = defaultdict(list)
    for (u, v, s) in mol_edges:
        comp_edges[labels[u]].append((u, v, s))
    components = []
    for c in range(ncomp):
        r, gens, ax = _winding(comp_edges.get(c, []))
        mem = sorted(int(m) for m in np.where(labels == c)[0])
        components.append(dict(
            component_id=int(c), members=mem, n_molecules=len(mem),
            rank=int(r), axis=sorted(int(a) for a in ax),
            generators=[list(g) for g in gens],
            edge_multiset=sorted(comp_edges.get(c, []))))
    max_rank = max((cc['rank'] for cc in components), default=0)

    sizes = np.bincount(labels, minlength=nmol)
    largest = int(sizes.max()) if nmol else 0
    membership_canon = tuple(sorted(tuple(cc['members']) for cc in components))
    comp_canon = tuple(sorted(
        (tuple(cc['members']), cc['rank'], tuple(cc['axis']),
         tuple(sorted(tuple(g) for g in cc['generators']))) for cc in components))

    return dict(
        status='ok', frame_reason_code='',
        n_clusters=int(len({int(x) for x in labels})),
        largest_n=largest, largest_frac=(largest / nmol if nmol else 0.0),
        max_winding_rank=int(max_rank), any_winding=int(max_rank > 0),
        components=components,
        components_hash=_hash(comp_canon),
        membership_hash=_hash(membership_canon),
        contact_adjacency_hash=_hash(tuple(sorted(adjacency))),
        edge_multiset_hash=_hash(tuple(mol_edges)),
        min_inter_molecular_distance_nm=(min_inter if min_inter < np.inf else np.nan))
