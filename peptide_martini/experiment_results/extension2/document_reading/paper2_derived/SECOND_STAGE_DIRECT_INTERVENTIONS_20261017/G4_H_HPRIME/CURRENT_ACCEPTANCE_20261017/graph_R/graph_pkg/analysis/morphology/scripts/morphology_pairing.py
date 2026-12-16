#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
morphology_pairing (2026-07-24) — Step ⑦−1 old/fixed *edge-semantics contract*.

★Three computation chains (*must not* be lumped together as "old"):
  1. legacy_v2_replay      — what the historical old code would output (morphology_engine_v2, float matrix_rank, q edges, contacts built independently).
  2. q_counterfactual_exact— the current *exact integer rank + per-component reducer*, but with the edge shift replaced by the old q. Isolates the causal effect of "changing only q→s".
  3. fixed_s_exact         — the current v2.1 production candidate (s edges, exact rank), for external checking by the Step⑤ independent verifier.
  Lumping 1/2 together would mix the attribution of three effects: "old float rank / merging of disconnected components / q→s bug".

★Contacts/components shared once; old/fixed replace only the edge shift (q vs s); per-component exact rank (*does not use* gauge_scan.dual_chain,
  which sends all edges into a single rank kernel ⇒ two disconnected orthogonal rank-1 loops are combined into rank-2).

★Frozen edge contract (see gauge_scan.py §7-23): contacting beads a∈u, b∈v; wrapped r^w; whole-molecule offset k (p=r^w+L·k).
    q_ab = round((r^w_b − r^w_a)/L)        # old v2 edge (node orientation normalized)
    s_uv = k_a − k_b − q_ab                # v2.1 canonical edge; reverse s_vu=−s_uv
  ★q = −s holds *only when k_a=k_b*, not a general identity; in general W_fixed−W_old = Σ_e σ_e(k_a−k_b−2q_e).

★Four-layer nested estimators (L1⊇L2⊇L3), reported separately:
    L1 winding subgroup (component-level HNF, same_sublattice) ⊇ L2 rank ⊇ L3 P-state.
  L4 graph invariants n_clusters/largest_frac are determined by the *shared contact graph* and are *strictly unchanged* under old/fixed — they are *control quantities*, not a fourth layer
    of difference; if they change ⇒ the two chains did not truly share the graph, *technical STOP* (PairingContractError), not a scientific result.
  s→−s is *invisible* at the rank/subgroup/(sign-normalized) generator layers (captured only by edge-level identity or witness) ⇒ extra edge_digest.
"""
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
    """Technical STOP (not a scientific result): non-valid input / half-box tie / L4 invariant broken / nesting violated / signature mismatch / partition broken."""


def to_native(obj):
    """★#1: recursively convert numpy scalars/arrays to native Python (otherwise the np.int64 of winding generators written to JSON gives a TypeError straight away)."""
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
    """Edge-level identity (captures s→−s: it does not change rank/subgroup/sign-normalized generator, only the raw shift)."""
    norm = sorted((int(u), int(v), tuple(int(x) for x in s)) for (u, v, s) in edges)
    return hashlib.sha256(repr(norm).encode()).hexdigest()[:16]


def _canonical_array_update(hasher, name, values, dtype):
    """Feed a typed ndarray to the digest in fixed little-endian C-order; shape/dtype are also part of the contract."""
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
    """Canonical evidence of intermolecular *raw bead contacts*.

    Each row is fixed in the bead_a<bead_b direction as
    (bead_a, bead_b, q, s, MIC-vector[nm], d2[nm²]); after sorting by bead pair, the
    fixed-width little-endian payload gets a full SHA-256. It keeps the bead-level multiplicity
    before edge deduplication, specifically to prove that the C coordinate assets rebuilt the same set of raw association contacts.
    """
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
    # IEEE -0.0 should not make a geometrically identical contact payload produce two digests.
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
    """From valid PeriodicCoordinates build the shared contacts/components *once*, giving (u,v,q) and (u,v,s) for each cross-edge.
    u<v normalization (reversing negates q and s together). half-box tie / non-valid → PairingContractError (technical STOP).
    ★Contact construction is verbatim identical to engine.frame_stats_periodic (same cKDTree/same q/same s), hence fixed_s_exact == engine production."""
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
            if _E.half_box_tie(ratio):                       # isomorphic to the engine: technical STOP (inter*molecular* contact tie)
                raise PairingContractError('half_box_tie')   # red team: the original 'intramolecular' was a mislabel for the cross-molecule block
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
    # ★Deduplicate only identical (u,v,shift) (allowed by the frozen contract; never fold different shifts of the same molecule pair)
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
    """Per-component exact integer rank (_E._winding, *not merged*) + four-layer comparison. a=counterfactual (q side), b=fixed (s side).
    Nesting self-check: L3 differs ⟹ L2 differs ⟹ L1 differs (mathematically always true; violation=logic error → PairingContractError)."""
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
            gens_a=[[int(x) for x in g] for g in gena],     # ★native int (prevents np.int64 serialization TypeError)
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
    """Share once → per-component four-layer comparison of q_counterfactual (a) vs fixed_s (b). L4 invariants carried along (control quantities)."""
    sh = build_shared_frame(pc, cutoff)
    cmp = compare_chains(sh['edges_q'], sh['edges_s'], sh['labels'], sh['ncomp'])
    cmp['n_clusters'] = sh['n_clusters']
    cmp['largest_frac'] = sh['largest_frac']          # L4 control quantity (q/s share the graph ⇒ identical)
    cmp['fixed_s_exact'] = dict(max_rank=cmp['max_rank_b'], P=cmp['P_b'])
    cmp['q_counterfactual_exact'] = dict(max_rank=cmp['max_rank_a'], P=cmp['P_a'])
    return cmp


def legacy_v2_replay(pc, cutoff=_E.DEFAULT_CUTOFF_NM):
    """Historical v2 (float matrix_rank, q edges, contacts built independently). Answers "what would the old code have output at the time"."""
    st = _V2.frame_stats(np.asarray(pc.wrapped_nm), np.asarray(pc.molecule_ids),
                         np.asarray(pc.box_lengths_nm), cutoff)
    if st.get('status') != 'ok':
        return dict(status=st.get('status'), reason=st.get('reason'))
    return dict(status='ok', max_winding_rank=int(st['max_winding_rank']),
                any_winding=int(st['any_winding']), n_clusters=int(st['n_clusters']),
                largest_frac=float(st['largest_frac']))


def three_chain_frame(pc, cutoff=_E.DEFAULT_CUTOFF_NM, run_verifier=True):
    """Unified record of the three chains + L4 invariant cross-check (legacy independent contacts n_clusters == shared) + optional external verifier check."""
    pr = pair_frame(pc, cutoff)
    lg = legacy_v2_replay(pc, cutoff)
    if lg.get('status') == 'ok':                            # L4 control quantity: legacy independent contacts must agree with the shared graph
        if lg['n_clusters'] != pr['n_clusters']:
            raise PairingContractError(
                f"L4_invariant_broken(n_clusters): legacy {lg['n_clusters']} != shared {pr['n_clusters']}")
        if abs(lg['largest_frac'] - pr['largest_frac']) > 1e-9:   # red team: largest_frac is cross-checked too
            raise PairingContractError(
                f"L4_invariant_broken(largest_frac): legacy {lg['largest_frac']} != shared {pr['largest_frac']}")
    legacy_matches_q = (lg['max_winding_rank'] == pr['max_rank_a']) if lg.get('status') == 'ok' else None
    out = dict(
        contract_version=CONTRACT_VERSION,
        fixed_s_exact=pr['fixed_s_exact'],
        q_counterfactual_exact=pr['q_counterfactual_exact'],
        legacy_v2_replay=lg,
        legacy_matches_q_counterfactual=legacy_matches_q,      # float(legacy) vs exact(q) agree?
        L4_n_clusters=pr['n_clusters'], L4_largest_frac=pr['largest_frac'],
        bug_impact=dict(P_flip=pr['P_flip'], rank_changed=pr['rank_changed'],
                        any_L1_differs=pr['any_L1_differs'], any_L2_differs=pr['any_L2_differs'],
                        any_L3_differs=pr['any_L3_differs']),
        pairing=pr)
    if run_verifier:
        try:
            vres = _MV.verify_frame(pc, cutoff)                # contacts rebuilt independently, external check of fixed
            out['verifier'] = vres
            # red team: explicit cross-check — verifier (independent) max_rank must == fixed_s_exact. Disagreement=technical STOP (mandatory in ⑦A)
            out['verifier_matches_fixed'] = (
                (vres.get('max_rank') == pr['fixed_s_exact']['max_rank'])
                if vres.get('status') == 'ok' else None)
        except Exception as e:
            out['verifier'] = dict(error=f'{type(e).__name__}: {e}')
            out['verifier_matches_fixed'] = None
    return out


def merged_rank_would_be(edges, labels=None):
    """★For contract tests only: send *all* edges into a single rank kernel (= the merging approach of dual_chain).
    Used to prove that with "two disconnected orthogonal loops" merging gives rank-2 while per-component gives rank-1. *Never* used in production."""
    r, _, _ = _E._winding(list(edges))
    return r


# ============================ ⑦.0 production closed loop: four-party full signature check (user §1+§2)============================
def _canon_component_sig(members, rank, axis, gens, edges):
    """per-component canonical signature: (members, rank, axis, subgroup HNF, sorted edge_multiset). The subgroup is compared by HNF (orientation preserving), not by the raw gens."""
    return (tuple(sorted(int(m) for m in members)), int(rank),
            tuple(sorted(int(a) for a in axis)),
            tuple(tuple(int(x) for x in row)
                  for row in _MV.sublattice_hnf([tuple(int(x) for x in g) for g in gens])),
            tuple(sorted((int(u), int(v), tuple(int(x) for x in s)) for (u, v, s) in edges)))


def _sig_map(components, get, nmol=None):
    """★#4: per-component signature map + complete-partition check (seals duplicate-key overwrite/empty members/overlapping members/incomplete coverage).
    A fake verifier returning two components with the same members (the last one correct) would overwrite the first, wrong component — blocked by fail-hard on duplicate keys."""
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
    """★⑦.0 production closed loop — per frame a *three-party* full per-component signature check + (optional) a fourth party guard/certificate.
    Three parties (all frames): ① the engine frame_stats_periodic *explicit production entry* ② pairing fixed_s ③ independent verifier (rebuilds contacts). Any disagreement→STOP.
    ④ gauge_guard (guards the engine)+certificate: run *only when run_guard=True* — ⑦A samples by the preregistered subset (220 frames/4.6%); frames not sampled get
      certificate_status='not_scheduled' (selection by scientific result strictly forbidden). ★#3: the guard runs *once* only, inside issue_certificate (no separate repetition any more).
    Signature = (members + rank + axis + subgroup HNF + sorted edge_multiset). verifier/engine status≠ok, an exception, or any unequal field all STOP."""
    if not (isinstance(pc, _E.PeriodicCoordinates) and pc.is_usable()):
        raise PairingContractError('crosscheck_requires_valid_periodic_coordinates')
    nmol = int(len(np.unique(pc.molecule_ids)))            # reference for the complete-partition check
    eng = _E.frame_stats_periodic(pc, cutoff)               # ① explicit call to the production entry (not just trusting the pairing copy)
    if eng.get('status') != 'ok':
        raise PairingContractError(f'engine_frame_stats_not_ok: {eng.get("frame_reason_code")}')
    eng_sig = _sig_map(eng['components'],
                       lambda c: (c['members'], c['rank'], c['axis'], c['generators'], c['edge_multiset']),
                       nmol=nmol)
    sh = build_shared_frame(pc, cutoff)                     # ② pairing fixed_s (shared contacts)
    pair = compare_chains(sh['edges_q'], sh['edges_s'], sh['labels'], sh['ncomp'])
    pair['n_clusters'] = sh['n_clusters']                   # L4 control quantity carried along (used by driver/three_chain)
    pair['largest_frac'] = sh['largest_frac']
    cs = _group_by_component(sh['edges_s'], sh['labels'])

    def _axis(gens):
        return sorted({a for g in gens for a in range(3) if g[a] != 0})
    pair_sig = _sig_map(pair['components'],
                        lambda c: (c['members'], c['rank_b'], _axis(c['gens_b']),
                                   c['gens_b'], cs.get(c['component_id'], [])), nmol=nmol)
    ver = _MV.verify_frame(pc, cutoff)                      # ③ independent verifier (rebuilds contacts; full signature fail-hard)
    if ver.get('status') != 'ok':
        raise PairingContractError(f'verifier_not_ok: {ver.get("reason")}')
    ver_sig = _sig_map(ver['components'],
                       lambda c: (c['members'], c['rank'], c['axis'], c['generators'], c['edge_multiset']),
                       nmol=nmol)
    for name, sig in (('engine', eng_sig), ('verifier', ver_sig)):
        if sig != pair_sig:                                # full signature verbatim identical (not only comparing max_rank)
            keys = set(pair_sig) | set(sig)
            diff = sorted(k for k in keys if pair_sig.get(k) != sig.get(k))
            raise PairingContractError(
                f'signature_mismatch pairing_vs_{name}: {len(diff)} comp differ; first={diff[0] if diff else None}')
    guard_ok, cert_status, cert_out = None, 'not_scheduled', None
    if run_guard:                                          # ★④ sampled frames only: guard runs *once* inside issue_certificate (#3 de-duplication)
        fn = _MV.make_engine_frame_fn(_E)
        try:
            cert = _MV.issue_certificate(pc, cutoff, seed_material=seed_material, frame_fn=fn)
        except RuntimeError as e:                          # guard failure → issue_certificate raises RuntimeError
            raise PairingContractError(f'certificate_guard_failed: {e}')
        if cert.get('status') != 'ok':                     # ★#3: verify the cert *content* (not only status), sealing the empty shell
            raise PairingContractError(f'certificate_not_ok: {cert.get("status")}')
        for k in ('input_hash', 'topology_source', 'topology_source_digest', 'guard_target',
                  'gauge_guard', 'seed_material', 'cutoff_nm', 'topology'):
            if k not in cert or cert.get(k) is None:        # keys must *exist* (seals the empty shell {'status':'ok'}); a '' seed is legal
                raise PairingContractError(f'certificate_missing_field: {k}')
        if cert.get('topology_source') != 'verifier':
            raise PairingContractError(f'certificate_bad_topology_source: {cert.get("topology_source")}')
        cg = cert.get('gauge_guard') or {}
        if (not cg.get('ok')) or cg.get('base_sig_digest') != cert.get('topology_source_digest'):
            raise PairingContractError('certificate_guard_baseline_mismatch')  # single-baseline closed loop, guard is the only source
        if abs(float(cert.get('cutoff_nm', -1)) - float(cutoff)) > 1e-12:
            raise PairingContractError('certificate_cutoff_mismatch')
        cert_sig = _sig_map((cert.get('topology') or {}).get('components', []),  # cert topology bound to this frame's signature
                            lambda c: (c['members'], c['rank'], c['axis'], c['generators'], c['edge_multiset']),
                            nmol=nmol)
        if cert_sig != pair_sig:
            raise PairingContractError('certificate_topology_mismatch_vs_pairing')
        guard_ok, cert_status, cert_out = True, 'ok', cert
    return dict(status='ok', n_components=len(pair_sig), max_rank=int(pair['max_rank_b']),
                signature_digest=_sig_digest(pair_sig), gauge_guard_ok=guard_ok,
                certificate_status=cert_status, seed_material=str(seed_material),
                shared=sh, pair=pair, certificate=cert_out)  # ★#2: return the objects actually used this time


# ============================ ⑦.0 provenance chain (full 64-hex, bound to results; user §3)============================
def full_sha256_file(path):
    return hashlib.sha256(open(path, 'rb').read()).hexdigest()   # full 64-hex (not a 16-hex digest)


def source_provenance():
    """*Full 64-hex* SHA of all frozen sources (replaces the old 16-hex digest, user §3)."""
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
    """plan_id = H(frozen frame table + parameters + full source 64-hex SHA + env). ★Computed *before* the run; recomputed *after* the run it must agree (enforced by the driver)."""
    src = sources if sources is not None else source_provenance()
    return hashlib.sha256(_canon(dict(
        frames=frozen_frame_table, params=params, sources=src, env=env)).encode()).hexdigest()


def compute_result_digest(result_rows, bundle_manifest):
    """result_digest = H(scientific result table + bundle manifest). ★Excludes wall/nproc/sidecar (reproducible)."""
    return hashlib.sha256(_canon(dict(results=result_rows, bundle=bundle_manifest)).encode()).hexdigest()


def compute_analysis_run_id(plan_id, result_digest):
    """analysis_run_id = H(plan_id + result_digest). Acyclic (does not include itself)."""
    return hashlib.sha256(_canon(dict(plan_id=plan_id, result_digest=result_digest)).encode()).hexdigest()


def contract_provenance():
    """★Backward compatibility: keeps the 16-hex digest keys (used by old tests); production uses source_provenance() (64-hex)."""
    out = {'contract_version': CONTRACT_VERSION}
    for name, full in source_provenance().items():
        if name.endswith('_sha256') and full:
            out[name[:-7] + '_sha'] = full[:16]
    return out
