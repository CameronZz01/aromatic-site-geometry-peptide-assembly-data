#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
morphology_verifier — Step ⑤ independent verifier (2026-07-24).

★Independence (user hard constraint): *does not reuse the graph/winding code of morphology_engine_v21*.
  This module, from the raw data of PeriodicCoordinates (wrapped/k/box/mol_ids), *on its own* rebuilds with union-find
  the molecular contact graph, computes per-component winding generators by its own BFS, computes the integer sublattice by its own HNF, and searches witnesses on its own.
  Cross-agreement with the engine output → cross-validation; disagreement → exposes a bug on one side. It receives *data objects*, which does not count as reusing logic.

Provides:
  sublattice_hnf(gens) -> canonical HNF basis (unique representation of the integer sublattice; SNF would lose orientation, hence HNF)
  same_sublattice(A, B) -> whether two sets of generators span *the same integer sublattice*
  verify_frame(pc, cutoff) -> per-component {members, rank, axis, generators, hnf, witnesses, edge_multiset}
  gauge_guard(pc, cutoff, ...) -> deterministic gauge-invariance runtime guard (see the function comment)
"""
import json
import hashlib
import numpy as np
from collections import deque, defaultdict


class WitnessError(RuntimeError):
    """generator has no valid witness → certificate construction failed, fail-hard (no silent rank lowering)."""


# ============================ integer HNF (row form) ============================
def _hnf(rows):
    """Integer lattice spanned by row vectors → canonical Hermite Normal Form (row form).
    Uses only unimodular row operations (swap/negate/add integer multiples), lattice unchanged. Returns a tuple of the nonzero HNF rows (already canonical).
    ★HNF preserves the orientation of the sublattice in ℤ³ (distinguishes ℤe_x from ℤe_y); SNF cannot."""
    M = [list(int(x) for x in r) for r in rows if any(int(x) for x in r)]
    if not M:
        return ()
    ncols = len(M[0])
    M = [row[:] for row in M]
    n = len(M)
    r = 0
    for c in range(ncols):
        # eliminate with gcd: reduce column c within rows [r, n) so that only row r is nonzero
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
                # numerical guard: in theory never reached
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


# ============================ independent union-find ============================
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
    """On its own (without calling the engine), rebuild *intermolecular contact edges* from wrapped/k (u<v, canonical shift s=k_a-k_b-q).
    ★Independent cell-list (own periodic grid, does not borrow the engine's cKDTree): bucket edge = cutoff, only the 27 neighbouring buckets are checked ⇒ near O(N)."""
    w = np.asarray(pc.wrapped_nm, float)
    k = np.asarray(pc.image_offsets_int, int)
    L = np.diag(pc.box_matrix_nm)
    mid = np.asarray(pc.molecule_ids)
    umol = {m: i for i, m in enumerate(np.unique(mid))}
    midx = np.array([umol[m] for m in mid])
    n = len(w)
    nb = np.maximum(np.floor(L / cutoff).astype(int), 1)      # buckets per axis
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
                    # ★⑤.1 issue 4: cutoff contract *distance ≤ cutoff* (consistent with the ≤ of cKDTree.query_pairs).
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
    """(rank, generators[sign-normed sorted], axis, witnesses) of one component.
    witnesses[gen] = closed loop of directed edges [(u,v,shift)...]: closed head to tail, signed shift sum == gen, every edge real."""
    idx = {nd: i for i, nd in enumerate(nodes)}
    adj = [[] for _ in nodes]
    for (u, v, s) in edges:
        adj[idx[u]].append((idx[v], np.array(s, int), (u, v, s)))
        adj[idx[v]].append((idx[u], -np.array(s, int), _rev((u, v, s))))
    U = [None] * len(nodes)
    tree_edge = [None] * len(nodes)   # tree_edge[c] = directed real edge parent_label→child_label
    par_local = [None] * len(nodes)   # parent in local idx
    depth = [0] * len(nodes)
    fundamentals = []                 # (gen_vec, node_i_label, node_j_label, nontree_dir_edge)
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
                    tree_edge[j] = de           # de: i_label → j_label
                    dq.append(j)
                elif par_local[i] != j or _rev(de) != tree_edge[i]:
                    wvec = U[i] + s - U[j]
                    if np.any(wvec != 0):
                        fundamentals.append((wvec, i, j, de))

    def up_edge(child_local):
        """Directed real edge child→parent (tree edge reversed)."""
        return _rev(tree_edge[child_local])

    def down_edge(child_local):
        """Directed real edge parent→child (the tree edge itself)."""
        return tree_edge[child_local]

    def cycle_for(i, j, nontree):
        """Fundamental cycle: along the tree i↑lca↓j, then the non-tree edge j→i (= non-tree edge i→j reversed). Returns a closed loop of directed edges."""
        a, b = i, j
        pa, pb = [], []
        while depth[a] > depth[b]:
            pa.append(a); a = par_local[a]
        while depth[b] > depth[a]:
            pb.append(b); b = par_local[b]
        while a != b:
            pa.append(a); a = par_local[a]
            pb.append(b); b = par_local[b]
        _ = a  # lca (not used directly)
        edges_up = [up_edge(x) for x in pa]                 # i → ... → lca
        edges_down = [down_edge(x) for x in reversed(pb)]   # lca → ... → j
        close = _rev(nontree)                               # j → i
        return edges_up + edges_down + [close]

    # ★⑤.1 issue 3: generators are determined by *all fundamental cycles*, *decoupled* from witnesses.
    #   generators are fixed first; the witness is an independent certificate layer; any generator without a valid witness → fail-hard (label not deleted).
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
        if tuple(int(x) for x in ssum) != g:                # cycle direction opposite to sign-norm → negate as a whole
            cyc = [_rev(e) for e in reversed(cyc)]
            ssum = sum((np.array(e[2], int) for e in cyc), np.zeros(3, int))
        # fail-hard: the witness must be closed and its shift sum == generator; otherwise it is a cycle-construction bug, rank must not be silently lowered
        if not cyc or cyc[0][0] != cyc[-1][1] or tuple(int(x) for x in ssum) != g:
            raise WitnessError(f'generator {g} has no valid witness (certificate construction failed, label not deleted)')
        wit[g] = cyc
    axis = sorted(set(int(a) for a in np.flatnonzero(np.any(np.array(gens) != 0, axis=0)))) if gens else []
    rank = len(_hnf(gens))                                   # ★⑤.1 issue 2: exact integer rank = len(HNF), not float matrix_rank
    return rank, [list(g) for g in gens], axis, {g: wit[g] for g in gens}


# ============================ per-frame independent verification ============================
class _RawPC:
    """★⑤.1b: *internal private* data container of the guard — not a public scientific entry point.
    ★The offset is no longer pre-converted (previously np.asarray(k,int) turned 0.5→0/NaN→garbage, so validate_raw could not see the original error).
    Stored as is and validated by validate_raw *before conversion*; only after validation passes does _cross_edges convert to int."""
    _is_raw_internal = True

    def __init__(self, wrapped, k, box, mid):
        self.wrapped_nm = np.asarray(wrapped, float)
        self.image_offsets_int = np.asarray(k)        # ★not converted to int, original dtype kept for validation
        self.box_matrix_nm = np.asarray(box, float)
        self.molecule_ids = np.asarray(mid)


def validate_raw(wrapped, k, box, mid, cutoff):
    """★⑤.1a/b issue 2: raw validator. ★Must see the original offset *before any conversion* (previously _RawPC pre-converted to int,
    turning 0.5→0/NaN→garbage → bypass). Checks: box type/finite/L>0/0<cutoff<min(L)/2/shape/length/
    non-empty coordinates/integer offset/wrapped range. Returns (ok, reason)."""
    w = np.asarray(wrapped, float)
    kk = np.asarray(k)                                # ★not converted to int, look at the original
    b = np.asarray(box, float)
    m = np.asarray(mid)
    # ★⑤.1c: the raw contract *accepts only 3×3 boxes* (1D would make the np.diag broadcast in _cross_edges crash).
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
        return False, 'bad_cutoff'               # ★0 < cutoff < min(L)/2 (covers Inf/negative/too large)
    if w.ndim != 2 or w.shape[1] != 3:
        return False, 'bad_wrapped_shape'
    if m.ndim != 1:
        return False, 'bad_molecule_ids_shape'   # ★⑤.1c: mid must be 1-dimensional
    if kk.shape != w.shape:
        return False, 'shape_mismatch'
    if w.shape[0] == 0:
        return False, 'empty_coordinates'        # ★empty coordinates are not judged rank0 but NA
    if w.shape[0] != len(m):
        return False, 'molecule_ids_length_mismatch'
    if not np.all(np.isfinite(w)):
        return False, 'non_finite_coordinate'
    kf = np.asarray(kk, float)
    # ★⑤.1c: strict integer (== round, not allclose; otherwise k=1e-9 would be taken as an integer).
    if not np.all(np.isfinite(kf)) or not np.array_equal(kf, np.round(kf)):
        return False, 'non_integer_offset'
    if np.any(w < 0) or np.any(w >= L):
        return False, 'wrapped_out_of_cell'
    return True, ''


def verify_frame(pc, cutoff):
    # ★⑤.1 issue 1: a technical failure must not masquerade as a scientific rank-0. NA_technical/unvalidated object → return NA, no silent computation.
    if hasattr(pc, 'is_usable') and not pc.is_usable():
        return dict(status='NA_technical',
                    reason=getattr(pc, 'reason_code', 'not_usable'),
                    n_components=None, max_rank=None, components=[])
    # ★⑤.1a issue 2: the raw path (_RawPC) is re-checked too, closing the "strip status → silent rank0" bypass.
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


# ============================ certificate JSON round-trip ============================
def certificate_json(vframe):
    """Serialize the verify_frame result to JSON (tuple→list), for writing to disk/auditing."""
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
    """Bind the input frame (wrapped/k/box/mid/cutoff) into a hash, so that the certificate can be attributed."""
    h = hashlib.sha256()
    for arr in (np.asarray(pc.wrapped_nm), np.asarray(pc.image_offsets_int),
                np.asarray(pc.box_matrix_nm), np.asarray(pc.molecule_ids)):
        h.update(np.ascontiguousarray(arr).tobytes())
    h.update(repr(float(cutoff)).encode())
    return h.hexdigest()[:32]


def issue_certificate(pc, cutoff, seed_material='', frame_fn=None):
    """★⑤.1 issue 6: attributable, auditable production certificate.
    Binds input_hash / box / cutoff / units / version / guard result;
    issued only *after gauge_guard has been run and passed*; guard failure → not issued, RuntimeError raised.
    NA_technical frame → a status=NA certificate is issued (reason recorded), no topology label given."""
    # ★⑤.1c issue 2: strict *type gate* — must be an instance of the engine's PeriodicCoordinates (not duck typing;
    #   otherwise FakePC (defining is_usable→True) could also obtain a certificate by deception). The raw entry (_RawPC) stays private to the guard.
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
    # ★⑤.1b issue 3: single-baseline closed loop — the guard computes the target baseline only once and returns its digest;
    #   the certificate compares *that same* baseline with the verifier expected (no longer a second frame_fn call inside issue_certificate).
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
    """gauge-invariant signature: per-component (members, rank, axis, HNF, P, *(u,v) adjacency multiset*).
    ★⑤.1 issue 5: must include adjacency — otherwise deleting an edge (changing adjacency but not rank/membership) leaves the signature unchanged and the guard misses it.
    ★But it uses the multiset of *(u,v) ignoring s* (gauge invariant): the raw edge s under per-molecule image change s→s+n_u−n_v is *not* invariant,
      putting s into the signature would misjudge a legal gauge transformation as a failure; whereas the (u,v) contact-pair multiset is invariant under global translation and per-molecule image change,
      and deleting an edge changes it. NA_technical frame signatures are a special case (not compared with ok frames)."""
    if vframe.get('status') != 'ok':
        return ('NA', vframe.get('reason'))
    sig = []
    for c in sorted(vframe['components'], key=lambda x: tuple(x['members'])):
        adjacency = tuple(sorted((int(u), int(v)) for (u, v, s) in c['edge_multiset']))
        sig.append((tuple(c['members']), c['rank'], tuple(c['axis']),
                    tuple(tuple(h) for h in c['hnf']), int(c['rank'] > 0), adjacency))
    return tuple(sig)


# ============================ deterministic gauge runtime guard ============================
def _whole(pc):
    return np.asarray(pc.wrapped_nm, float) + np.diag(np.asarray(pc.box_matrix_nm, float)) \
        * np.asarray(pc.image_offsets_int, int)


def _rewrap(whole, box):
    L = np.diag(box)
    k = np.floor(whole / L).astype(int)
    w = np.minimum(whole - L * k, np.nextafter(L, 0.0))
    return w, k


def verifier_frame_fn(wrapped, k, box, mid, cutoff):
    """Default analyzer of the guard = the independent verifier."""
    return verify_frame(_RawPC(wrapped, k, box, mid), cutoff)


def make_engine_frame_fn(engine):
    """★⑤.1 issue 5: make the guard *guard the engine* (rather than only guarding the verifier itself).
    Adapts the output of engine.frame_stats_periodic to the guard signature format (adds hnf, uses the engine's own
    per-component edge_multiset as adjacency). Construction goes through engine.from_exact_whole (does not bypass its provenance token)."""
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
    # ★⑤.1b issue 3: record the concrete guard target identity (module name + sha), from which the certificate determines which implementation it certified.
    esha = None
    try:
        esha = hashlib.sha256(open(engine.__file__, 'rb').read()).hexdigest()[:16]
    except Exception:
        pass
    fn._guard_target_id = f'engine:{getattr(engine, "__name__", "?")}@{esha}'
    return fn


def gauge_guard(pc, cutoff, seed_material='', n_permol=2, frame_fn=None):
    """★Deterministic gauge-invariance runtime guard (user ⑤ specification + ⑤.1 fixes).
    Applies a set of *deterministic* gauge transformations to pc, recomputes with frame_fn on each call, and requires the signature
    (membership + (u,v) adjacency + rank + HNF + P) to be completely unchanged; any mismatch → gauge_invariance_failed (*no* majority vote).
    ★⑤.1 issue 5:
      · the signature includes (u,v) adjacency (edge deletion detectable);
      · per-axis L_axis/2 (non-cubic boxes no longer share Lx/2), and edge_yz added;
      · frame_fn is pluggable — guards the verifier by default; passing the engine adapter makes it *guard the engine* (no longer only guarding the verifier itself).
    ★rank-0 frames *are run too* (prevents a false-negative blind spot)."""
    if frame_fn is None:
        frame_fn = verifier_frame_fn
    box = np.asarray(pc.box_matrix_nm, float)
    L = np.diag(box)
    mid = np.asarray(pc.molecule_ids)
    whole = _whole(pc)
    base = frame_fn(pc.wrapped_nm, pc.image_offsets_int, box, mid, cutoff)
    # ★⑤.1a issue 3: fail-closed — a baseline that is not status=ok (e.g. an all-NA analyzer) must not count as "invariance passed".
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

    hx, hy, hz = L[0] / 2, L[1] / 2, L[2] / 2       # ★per-axis L/2
    transforms = [('center', to_center),
                  ('face_x', np.array([hx, 0, 0])), ('face_y', np.array([0, hy, 0])),
                  ('face_z', np.array([0, 0, hz])), ('edge_xy', np.array([hx, hy, 0])),
                  ('edge_xz', np.array([hx, 0, hz])), ('edge_yz', np.array([0, hy, hz])),
                  ('corner', np.array([hx, hy, hz]))]      # ★edge_yz added

    for name, shift in transforms:
        w2, k2 = _rewrap(whole + shift, box)
        r = frame_fn(w2, k2, box, mid, cutoff)
        if r.get('status') != 'ok':                        # ★fail-closed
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
        if r.get('status') != 'ok':                        # ★fail-closed
            return dict(ok=False, reason='transform_not_status_ok', at=f'permol_image_{t}')
        if _frame_signature(r) != base_sig:
            return dict(ok=False, reason='gauge_invariance_failed', at=f'permol_image_{t}')

    transform_names = [n for n, _ in transforms] + [f'permol_image_{t}' for t in range(n_permol)]
    return dict(ok=True, reason='', n_transforms=len(transform_names),
                transform_names=transform_names, n_permol=n_permol,
                base_sig_digest=hashlib.sha256(repr(base_sig).encode()).hexdigest()[:16])


def deterministic_sample(seed_material, rate):
    """Deterministic sampling of rank-0 frames (prevents a false-negative blind spot while controlling cost): selected if the hash mapped into [0,1) is < rate. Reproducible."""
    h = int(hashlib.sha256(str(seed_material).encode()).hexdigest()[:15], 16)
    return (h % 1000000) / 1000000.0 < rate
