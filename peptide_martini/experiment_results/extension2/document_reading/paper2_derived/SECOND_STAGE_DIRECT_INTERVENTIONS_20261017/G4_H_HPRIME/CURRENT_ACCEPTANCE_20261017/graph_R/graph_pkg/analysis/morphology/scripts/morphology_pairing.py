#!/usr/bin/env python3
"""Compare the edge definitions of the two versions of the graph code."""
import os
import json
import hashlib
import struct
import numpy as np
from collections import defaultdict
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

import morphology_engine_v21 as _E
import morphology_engine_v2 as _V2
import morphology_verifier as _MV

CONTRACT_VERSION = 'pairing-v1-2026-07-24'


class PairingContractError(Exception):
    pass


def to_native(obj):
    if isinstance(obj, np.generic):
        return obj.item()
    if isinstance(obj, np.ndarray):
        return [to_native(x) for x in obj.tolist()]
    if isinstance(obj, dict):
        return {to_native(k): to_native(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [to_native(x) for x in obj]
    return obj


def _edge_digest(edges):
    norm = sorted((int(u), int(v), tuple(int(x) for x in s)) for (u, v, s) in edges)
    return hashlib.sha256(repr(norm).encode()).hexdigest()[:16]


def _canonical_array_update(hasher, name, values, dtype):
    arr = np.ascontiguousarray(np.asarray(values, dtype=np.dtype(dtype).newbyteorder('<')))
    label = name.encode('ascii')
    dtype_label = arr.dtype.str.encode('ascii')
    hasher.update(struct.pack('<I', len(label)))
    hasher.update(label)
    hasher.update(struct.pack('<I', len(dtype_label)))
    hasher.update(dtype_label)
    hasher.update(struct.pack('<I', arr.ndim))
    hasher.update(struct.pack('<' + 'Q' * arr.ndim, *arr.shape))
    hasher.update(arr.tobytes(order='C'))


def _raw_contact_evidence(bead_a, bead_b, q, s, mic_nm, d2_nm2):
    a = np.asarray(bead_a, dtype=np.int64)
    b = np.asarray(bead_b, dtype=np.int64)
    q = np.asarray(q, dtype=np.int64).reshape((-1, 3))
    s = np.asarray(s, dtype=np.int64).reshape((-1, 3))
    mic = np.asarray(mic_nm, dtype=np.float64).reshape((-1, 3))
    d2 = np.asarray(d2_nm2, dtype=np.float64).reshape((-1,))
    n = len(a)
    if not (len(b) == len(q) == len(s) == len(mic) == len(d2) == n):
        raise PairingContractError('raw_contact_evidence_length_mismatch')
    if n and (np.any(a >= b) or not np.isfinite(mic).all() or not np.isfinite(d2).all()):
        raise PairingContractError('raw_contact_evidence_noncanonical')
    order = np.lexsort((b, a)) if n else np.empty(0, dtype=np.int64)
    mic = np.array(mic[order], dtype=np.float64, copy=True)
    d2 = np.array(d2[order], dtype=np.float64, copy=True)
    mic[mic == 0.0] = 0.0
    d2[d2 == 0.0] = 0.0
    h = hashlib.sha256(b'raw-cross-bead-contact-v1\0')
    h.update(struct.pack('<Q', n))
    _canonical_array_update(h, 'bead_a', a[order], '<i8')
    _canonical_array_update(h, 'bead_b', b[order], '<i8')
    _canonical_array_update(h, 'q', q[order], '<i8')
    _canonical_array_update(h, 's', s[order], '<i8')
    _canonical_array_update(h, 'mic_nm', mic, '<f8')
    _canonical_array_update(h, 'd2_nm2', d2, '<f8')
    return dict(raw_contact_count=int(n), raw_contact_digest=h.hexdigest())


def build_shared_frame(pc, cutoff=_E.DEFAULT_CUTOFF_NM):
    if not (isinstance(pc, _E.PeriodicCoordinates) and pc.is_usable()):
        raise PairingContractError('pairing_requires_valid_periodic_coordinates')
    L = np.asarray(pc.box_lengths_nm, float)
    w = np.asarray(pc.wrapped_nm, float)
    k = np.asarray(pc.image_offsets_int)
    midx, umol = _E._bead_mol_index(pc.molecule_ids)
    nmol = len(umol)
    pairs = cKDTree(w, boxsize=L).query_pairs(r=cutoff, output_type='ndarray')
    edges_q, edges_s, adjacency = [], [], []
    raw_evidence = _raw_contact_evidence(
        np.empty(0, dtype=np.int64), np.empty(0, dtype=np.int64),
        np.empty((0, 3), dtype=np.int64), np.empty((0, 3), dtype=np.int64),
        np.empty((0, 3), dtype=np.float64), np.empty(0, dtype=np.float64))
    if len(pairs):
        ma, mb = midx[pairs[:, 0]], midx[pairs[:, 1]]
        cross = ma != mb
        if cross.any():
            pa, pb = pairs[cross, 0], pairs[cross, 1]
            d = w[pb] - w[pa]
            ratio = d / L
            if _E.half_box_tie(ratio):
                raise PairingContractError('half_box_tie')
            q = np.round(ratio).astype(int)
            s = k[pa] - k[pb] - q
            mic = d - q * L
            d2 = np.einsum('ij,ij->i', mic, mic)
            raw_evidence = _raw_contact_evidence(pa, pb, q, s, mic, d2)
            ua, ub = midx[pa], midx[pb]
            for t in range(len(ua)):
                u, v = int(ua[t]), int(ub[t])
                qt = tuple(int(x) for x in q[t])
                st = tuple(int(x) for x in s[t])
                if u < v:
                    edges_q.append((u, v, qt)); edges_s.append((u, v, st)); adjacency.append((u, v))
                else:
                    edges_q.append((v, u, tuple(-x for x in qt)))
                    edges_s.append((v, u, tuple(-x for x in st)))
                    adjacency.append((v, u))
    edges_q = sorted(set(edges_q))
    edges_s = sorted(set(edges_s))
    if adjacency:
        eu = np.array([a[0] for a in adjacency]); ev = np.array([a[1] for a in adjacency])
        A = csr_matrix((np.ones(len(eu) * 2), (np.r_[eu, ev], np.r_[ev, eu])), shape=(nmol, nmol))
        ncomp, labels = connected_components(A, directed=False)
    else:
        labels = np.arange(nmol); ncomp = nmol
    sizes = np.bincount(labels, minlength=nmol)
    return dict(nmol=nmol, labels=labels, ncomp=int(ncomp),
                n_clusters=int(len({int(x) for x in labels})),
                largest_frac=(int(sizes.max()) / nmol if nmol else 0.0),
                edges_q=edges_q, edges_s=edges_s, adjacency=sorted(set(adjacency)),
                **raw_evidence)


def _group_by_component(edges, labels):
    g = defaultdict(list)
    for (u, v, s) in edges:
        g[int(labels[u])].append((u, v, s))
    return g


def compare_chains(edges_a, edges_b, labels, ncomp, name_a='q_counterfactual', name_b='fixed_s'):
    ga = _group_by_component(edges_a, labels)
    gb = _group_by_component(edges_b, labels)
    comps = []
    max_a = max_b = 0
    for c in range(int(ncomp)):
        ea, eb = ga.get(c, []), gb.get(c, [])
        ra, gena, _ = _E._winding(ea)
        rb, genb, _ = _E._winding(eb)
        max_a, max_b = max(max_a, ra), max(max_b, rb)
        subgroup_same = _MV.same_sublattice(gena, genb)
        rank_same = (ra == rb)
        Pa, Pb = int(ra > 0), int(rb > 0)
        P_same = (Pa == Pb)
        if (not P_same) and rank_same:
            raise PairingContractError('nesting_violation_L3_not_subset_L2')
        if (not rank_same) and subgroup_same:
            raise PairingContractError('nesting_violation_L2_not_subset_L1')
        members = sorted(int(m) for m in np.where(labels == c)[0])
        da, db = _edge_digest(ea), _edge_digest(eb)
        comps.append(dict(
            component_id=c, members=members, n_molecules=len(members),
            rank_a=ra, rank_b=rb, P_a=Pa, P_b=Pb,
            gens_a=[[int(x) for x in g] for g in gena],
            gens_b=[[int(x) for x in g] for g in genb],
            L1_subgroup_differs=(not subgroup_same),
            L2_rank_differs=(not rank_same),
            L3_P_differs=(not P_same),
            P_direction=(f'{Pa}->{Pb}' if not P_same else None),
            edge_digest_a=da, edge_digest_b=db, edge_shift_differs=(da != db)))
    Pa_sys, Pb_sys = int(max_a > 0), int(max_b > 0)
    return dict(
        name_a=name_a, name_b=name_b,
        max_rank_a=max_a, max_rank_b=max_b, P_a=Pa_sys, P_b=Pb_sys,
        P_flip=(None if Pa_sys == Pb_sys else f'{Pa_sys}->{Pb_sys}'),
        rank_changed=(max_a != max_b),
        any_L1_differs=any(cc['L1_subgroup_differs'] for cc in comps),
        any_L2_differs=any(cc['L2_rank_differs'] for cc in comps),
        any_L3_differs=any(cc['L3_P_differs'] for cc in comps),
        components=comps)


def pair_frame(pc, cutoff=_E.DEFAULT_CUTOFF_NM):
    sh = build_shared_frame(pc, cutoff)
    cmp = compare_chains(sh['edges_q'], sh['edges_s'], sh['labels'], sh['ncomp'])
    cmp['n_clusters'] = sh['n_clusters']
    cmp['largest_frac'] = sh['largest_frac']
    cmp['fixed_s_exact'] = dict(max_rank=cmp['max_rank_b'], P=cmp['P_b'])
    cmp['q_counterfactual_exact'] = dict(max_rank=cmp['max_rank_a'], P=cmp['P_a'])
    return cmp


def legacy_v2_replay(pc, cutoff=_E.DEFAULT_CUTOFF_NM):
    st = _V2.frame_stats(np.asarray(pc.wrapped_nm), np.asarray(pc.molecule_ids),
                         np.asarray(pc.box_lengths_nm), cutoff)
    if st.get('status') != 'ok':
        return dict(status=st.get('status'), reason=st.get('reason'))
    return dict(status='ok', max_winding_rank=int(st['max_winding_rank']),
                any_winding=int(st['any_winding']), n_clusters=int(st['n_clusters']),
                largest_frac=float(st['largest_frac']))


def three_chain_frame(pc, cutoff=_E.DEFAULT_CUTOFF_NM, run_verifier=True):
    pr = pair_frame(pc, cutoff)
    lg = legacy_v2_replay(pc, cutoff)
    if lg.get('status') == 'ok':
        if lg['n_clusters'] != pr['n_clusters']:
            raise PairingContractError(
                f"L4_invariant_broken(n_clusters): legacy {lg['n_clusters']} != shared {pr['n_clusters']}")
        if abs(lg['largest_frac'] - pr['largest_frac']) > 1e-9:
            raise PairingContractError(
                f"L4_invariant_broken(largest_frac): legacy {lg['largest_frac']} != shared {pr['largest_frac']}")
    legacy_matches_q = (lg['max_winding_rank'] == pr['max_rank_a']) if lg.get('status') == 'ok' else None
    out = dict(
        contract_version=CONTRACT_VERSION,
        fixed_s_exact=pr['fixed_s_exact'],
        q_counterfactual_exact=pr['q_counterfactual_exact'],
        legacy_v2_replay=lg,
        legacy_matches_q_counterfactual=legacy_matches_q,
        L4_n_clusters=pr['n_clusters'], L4_largest_frac=pr['largest_frac'],
        bug_impact=dict(P_flip=pr['P_flip'], rank_changed=pr['rank_changed'],
                        any_L1_differs=pr['any_L1_differs'], any_L2_differs=pr['any_L2_differs'],
                        any_L3_differs=pr['any_L3_differs']),
        pairing=pr)
    if run_verifier:
        try:
            vres = _MV.verify_frame(pc, cutoff)
            out['verifier'] = vres
            out['verifier_matches_fixed'] = (
                (vres.get('max_rank') == pr['fixed_s_exact']['max_rank'])
                if vres.get('status') == 'ok' else None)
        except Exception as e:
            out['verifier'] = dict(error=f'{type(e).__name__}: {e}')
            out['verifier_matches_fixed'] = None
    return out


def merged_rank_would_be(edges, labels=None):
    r, _, _ = _E._winding(list(edges))
    return r


def _canon_component_sig(members, rank, axis, gens, edges):
    return (tuple(sorted(int(m) for m in members)), int(rank),
            tuple(sorted(int(a) for a in axis)),
            tuple(tuple(int(x) for x in row)
                  for row in _MV.sublattice_hnf([tuple(int(x) for x in g) for g in gens])),
            tuple(sorted((int(u), int(v), tuple(int(x) for x in s)) for (u, v, s) in edges)))


def _sig_map(components, get, nmol=None):
    m = {}
    seen = set()
    for c in components:
        members, rank, axis, gens, edges = get(c)
        mem = tuple(sorted(int(x) for x in members))
        if not mem:
            raise PairingContractError('sig_map_empty_component_members')
        if mem in m:
            raise PairingContractError(f'sig_map_duplicate_component_key: {mem[:4]}...')
        ov = seen & set(mem)
        if ov:
            raise PairingContractError(f'sig_map_overlapping_members: {sorted(ov)[:4]}')
        seen |= set(mem)
        m[mem] = _canon_component_sig(members, rank, axis, gens, edges)
    if nmol is not None and seen != set(range(int(nmol))):
        raise PairingContractError(f'sig_map_not_complete_partition: |cover|={len(seen)} != nmol={nmol}')
    return m


def _sig_digest(sigmap):
    rows = [[list(k), s[1], list(s[2]), [list(r) for r in s[3]],
             [[e[0], e[1], list(e[2])] for e in s[4]]] for k, s in sorted(sigmap.items())]
    return hashlib.sha256(json.dumps(rows, separators=(',', ':')).encode()).hexdigest()


def crosscheck_frame(pc, cutoff=_E.DEFAULT_CUTOFF_NM, seed_material='', run_guard=True):
    if not (isinstance(pc, _E.PeriodicCoordinates) and pc.is_usable()):
        raise PairingContractError('crosscheck_requires_valid_periodic_coordinates')
    nmol = int(len(np.unique(pc.molecule_ids)))  # reference for the complete-partition check
    eng = _E.frame_stats_periodic(pc, cutoff)
    if eng.get('status') != 'ok':
        raise PairingContractError(f'engine_frame_stats_not_ok: {eng.get("frame_reason_code")}')
    eng_sig = _sig_map(eng['components'],
                       lambda c: (c['members'], c['rank'], c['axis'], c['generators'], c['edge_multiset']),
                       nmol=nmol)
    sh = build_shared_frame(pc, cutoff)
    pair = compare_chains(sh['edges_q'], sh['edges_s'], sh['labels'], sh['ncomp'])
    pair['n_clusters'] = sh['n_clusters']
    pair['largest_frac'] = sh['largest_frac']
    cs = _group_by_component(sh['edges_s'], sh['labels'])

    def _axis(gens):
        return sorted({a for g in gens for a in range(3) if g[a] != 0})
    pair_sig = _sig_map(pair['components'],
                        lambda c: (c['members'], c['rank_b'], _axis(c['gens_b']),
                                   c['gens_b'], cs.get(c['component_id'], [])), nmol=nmol)
    ver = _MV.verify_frame(pc, cutoff)
    if ver.get('status') != 'ok':
        raise PairingContractError(f'verifier_not_ok: {ver.get("reason")}')
    ver_sig = _sig_map(ver['components'],
                       lambda c: (c['members'], c['rank'], c['axis'], c['generators'], c['edge_multiset']),
                       nmol=nmol)
    for name, sig in (('engine', eng_sig), ('verifier', ver_sig)):
        if sig != pair_sig:
            keys = set(pair_sig) | set(sig)
            diff = sorted(k for k in keys if pair_sig.get(k) != sig.get(k))
            raise PairingContractError(
                f'signature_mismatch pairing_vs_{name}: {len(diff)} comp differ; first={diff[0] if diff else None}')
    guard_ok, cert_status, cert_out = None, 'not_scheduled', None
    if run_guard:
        fn = _MV.make_engine_frame_fn(_E)
        try:
            cert = _MV.issue_certificate(pc, cutoff, seed_material=seed_material, frame_fn=fn)
        except RuntimeError as e:
            raise PairingContractError(f'certificate_guard_failed: {e}')
        if cert.get('status') != 'ok':
            raise PairingContractError(f'certificate_not_ok: {cert.get("status")}')
        for k in ('input_hash', 'topology_source', 'topology_source_digest', 'guard_target',
                  'gauge_guard', 'seed_material', 'cutoff_nm', 'topology'):
            if k not in cert or cert.get(k) is None:
                raise PairingContractError(f'certificate_missing_field: {k}')
        if cert.get('topology_source') != 'verifier':
            raise PairingContractError(f'certificate_bad_topology_source: {cert.get("topology_source")}')
        cg = cert.get('gauge_guard') or {}
        if (not cg.get('ok')) or cg.get('base_sig_digest') != cert.get('topology_source_digest'):
            raise PairingContractError('certificate_guard_baseline_mismatch')
        if abs(float(cert.get('cutoff_nm', -1)) - float(cutoff)) > 1e-12:
            raise PairingContractError('certificate_cutoff_mismatch')
        cert_sig = _sig_map((cert.get('topology') or {}).get('components', []),
                            lambda c: (c['members'], c['rank'], c['axis'], c['generators'], c['edge_multiset']),
                            nmol=nmol)
        if cert_sig != pair_sig:
            raise PairingContractError('certificate_topology_mismatch_vs_pairing')
        guard_ok, cert_status, cert_out = True, 'ok', cert
    return dict(status='ok', n_components=len(pair_sig), max_rank=int(pair['max_rank_b']),
                signature_digest=_sig_digest(pair_sig), gauge_guard_ok=guard_ok,
                certificate_status=cert_status, seed_material=str(seed_material),
                shared=sh, pair=pair, certificate=cert_out)


def full_sha256_file(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()


def source_provenance():
    here = os.path.dirname(os.path.abspath(__file__))
    files = {'pairing': os.path.abspath(__file__), 'engine_v21': _E.__file__,
             'engine_v2': _V2.__file__, 'verifier': _MV.__file__,
             'gauge_scan': os.path.join(here, 'gauge_scan.py')}
    out = {'contract_version': CONTRACT_VERSION}
    for name, path in files.items():
        try:
            out[name + '_sha256'] = full_sha256_file(path)
        except Exception:
            out[name + '_sha256'] = None
    return out


def _canon(obj):
    return json.dumps(obj, sort_keys=True, separators=(',', ':'), ensure_ascii=False, allow_nan=False)


def compute_plan_id(frozen_frame_table, params, env, sources=None):
    src = sources if sources is not None else source_provenance()
    return hashlib.sha256(_canon(dict(
        frames=frozen_frame_table, params=params, sources=src, env=env)).encode()).hexdigest()


def compute_result_digest(result_rows, bundle_manifest):
    return hashlib.sha256(_canon(dict(results=result_rows, bundle=bundle_manifest)).encode()).hexdigest()


def compute_analysis_run_id(plan_id, result_digest):
    """analysis_run_id = H(plan_id + result_digest)."""
    return hashlib.sha256(_canon(dict(plan_id=plan_id, result_digest=result_digest)).encode()).hexdigest()


def contract_provenance():
    out = {'contract_version': CONTRACT_VERSION}
    for name, full in source_provenance().items():
        if name.endswith('_sha256') and full:
            out[name[:-7] + '_sha'] = full[:16]
    return out
