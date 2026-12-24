"""Classify connected components as finite or percolating."""
from __future__ import annotations

import hashlib
import json
import os
import re
import sys
from collections import deque
from fractions import Fraction

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

COMPONENT_RULER_SCHEMA = "wp2-adapted-m3-component-ruler-v0.1.2"
ACCEPTED_GRAPH_SCHEMA = "wp2-adapted-m3-aggregation-graph-ruler-v0.2.1"
FROZEN_ASSOCIATION_CONTRACT_SHA256 = "75fd31b3610d34f2386e1eae3892ab1187226949962f4d1c633419992e02f81c"
EXPECTED_COMPARATOR = "distance_MIC_nm <= cutoff_nm"
EXPECTED_CUTOFF_NM = 0.600
EXPECTED_SHIFT_FORMULA = "s_uv = k_a - k_b - q_ab ; q_ab = round((b-a)/L)"
EXPECTED_MIN_MATCHING = 2
WINDING_CONVENTION = "edge(u<v) shift s => t_v = t_u + s ; chord residual r = t_u + s - t_v ; finite <=> rank 0"
_GRAPH_RECEIPT_KEYS = frozenset({
    "schema", "cutoff_nm", "comparator", "corrected_shift_formula", "contract_bound",
    "association_contract_sha256", "reconstruction_source_sha256", "min_bead_disjoint_matching",
    "reads_mass", "n_peptides", "box", "n_edges", "n_components", "largest_component",
    "size_histogram", "components", "edges", "frame_digest", "receipt_digest"})
_EDGE_KEYS = frozenset({"u", "v", "matching_size", "witness", "corrected_shift"})


class ComponentRulerError(Exception):
    pass


def _require(cond, err):
    if not cond:
        raise ComponentRulerError(err)


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     ensure_ascii=False, allow_nan=False).encode("utf-8")).hexdigest()


def _is_int3(value):
    return (isinstance(value, (list, tuple)) and len(value) == 3
            and all(type(c) is int for c in value))


def _is_sha(value):
    return isinstance(value, str) and bool(re.fullmatch(r"[0-9a-f]{64}", value))


def _verify_graph_receipt(receipt):
    _require(isinstance(receipt, dict), "graph_receipt_not_dict")
    _require(frozenset(receipt) == _GRAPH_RECEIPT_KEYS, "graph_receipt_keys_ne")
    _require(receipt["schema"] == ACCEPTED_GRAPH_SCHEMA, "graph_schema_ne_accepted")
    _require(receipt["comparator"] == EXPECTED_COMPARATOR, "graph_comparator_ne")
    _require(receipt["cutoff_nm"] == EXPECTED_CUTOFF_NM, "graph_cutoff_ne")
    _require(receipt["corrected_shift_formula"] == EXPECTED_SHIFT_FORMULA, "graph_shift_formula_ne")
    _require(receipt["contract_bound"] is True, "graph_not_contract_bound")
    _require(receipt["association_contract_sha256"] == FROZEN_ASSOCIATION_CONTRACT_SHA256,
             "graph_contract_sha_ne_frozen")
    _require(receipt["min_bead_disjoint_matching"] == EXPECTED_MIN_MATCHING, "graph_min_matching_ne")
    _require(receipt["reads_mass"] is False, "graph_reads_mass")
    _require(_is_sha(receipt["reconstruction_source_sha256"]), "graph_reconstruction_sha_invalid")
    _require(isinstance(receipt["components"], list) and isinstance(receipt["edges"], list),
             "graph_receipt_shape_invalid")
    _require(isinstance(receipt["receipt_digest"], str), "graph_receipt_no_digest")
    body = {k: v for k, v in receipt.items() if k != "receipt_digest"}
    _require(_digest(body) == receipt["receipt_digest"], "graph_receipt_digest_ne")


def _edges_by_pair(receipt):
    edges = {}
    for e in receipt["edges"]:
        _require(isinstance(e, dict) and frozenset(e) == _EDGE_KEYS, "edge_keys_ne")
        u, v, s, ms, w = e["u"], e["v"], e["corrected_shift"], e["matching_size"], e["witness"]
        _require(isinstance(u, str) and isinstance(v, str) and u < v, "edge_not_u_lt_v")
        _require(_is_int3(s), "edge_shift_not_int3")
        _require(type(ms) is int and ms >= EXPECTED_MIN_MATCHING, "edge_matching_below_min")
        _require(isinstance(w, list) and len(w) == ms, "edge_witness_len_ne_matching")
        lefts, rights = set(), set()
        for pair in w:
            _require(isinstance(pair, (list, tuple)) and len(pair) == 2
                     and all(type(x) is int and x >= 0 for x in pair), "edge_witness_entry_invalid")
            lefts.add(pair[0])
            rights.add(pair[1])
        _require(len(lefts) == ms and len(rights) == ms, "edge_witness_not_bead_disjoint")
        _require((u, v) not in edges, f"duplicate_edge_pair:{(u, v)}")
        edges[(u, v)] = [int(c) for c in s]
    return edges


def _components_from_edges(pids, edges):
    parent = {p: p for p in pids}

    def _find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for (u, v) in edges:
        ru, rv = _find(u), _find(v)
        if ru != rv:
            parent[ru] = rv
    groups = {}
    for p in pids:
        groups.setdefault(_find(p), []).append(p)
    return sorted(tuple(sorted(g)) for g in groups.values())


def _cross_check_components(receipt, edges):
    stated = [tuple(c) for c in receipt["components"]]
    for c in stated:
        _require(isinstance(c, tuple) and c and all(isinstance(p, str) for p in c), "component_shape_invalid")
        _require(list(c) == sorted(c), "component_not_sorted")
    pids = [p for c in stated for p in c]
    _require(len(pids) == len(set(pids)), "components_not_disjoint")
    pidset = set(pids)
    for (u, v) in edges:
        _require(u in pidset and v in pidset, "edge_endpoint_outside_components")
    recomputed = _components_from_edges(pids, edges)
    _require(recomputed == sorted(stated), "components_ne_edges")
    return [tuple(sorted(c)) for c in sorted(stated)]


def _verify_graph_structural_claims(receipt, edges, components):
    _require(receipt["n_edges"] == len(edges), "graph_n_edges_ne")
    _require(receipt["n_components"] == len(components), "graph_n_components_ne")
    _require(receipt["n_peptides"] == sum(len(c) for c in components), "graph_n_peptides_ne")
    _require(receipt["largest_component"] == max((len(c) for c in components), default=0),
             "graph_largest_component_ne")
    hist = {}
    for c in components:
        hist[len(c)] = hist.get(len(c), 0) + 1
    _require(receipt["size_histogram"] == {str(k): hist[k] for k in sorted(hist)}, "graph_size_histogram_ne")


def _integer_lattice_rank(vectors):
    rows = [[Fraction(int(c)) for c in v] for v in vectors]
    pivot = 0
    for col in range(3):
        sel = next((r for r in range(pivot, len(rows)) if rows[r][col] != 0), None)
        if sel is None:
            continue
        rows[pivot], rows[sel] = rows[sel], rows[pivot]
        pv = rows[pivot][col]
        for r in range(len(rows)):
            if r != pivot and rows[r][col] != 0:
                f = rows[r][col] / pv
                rows[r] = [rows[r][k] - f * rows[pivot][k] for k in range(3)]
        pivot += 1
    return pivot


def _analyze_component(members, edges):
    members = list(members)
    mset = set(members)
    adjacency = {m: [] for m in members}
    comp_pairs = []
    for (u, v), s in edges.items():
        if u in mset and v in mset:
            adjacency[u].append((v, s))
            adjacency[v].append((u, [-c for c in s]))
            comp_pairs.append((u, v, s))
    for m in members:
        adjacency[m].sort(key=lambda t: t[0])

    root = min(members)
    offsets = {root: [0, 0, 0]}
    tree = set()
    dq = deque([root])
    while dq:
        u = dq.popleft()
        for (v, s) in adjacency[u]:
            if v not in offsets:
                offsets[v] = [offsets[u][k] + s[k] for k in range(3)]
                tree.add(frozenset((u, v)))
                dq.append(v)
    _require(len(offsets) == len(members), "component_not_connected")

    residuals = []
    for (u, v, s) in sorted(comp_pairs):
        if frozenset((u, v)) in tree:
            continue
        residuals.append([offsets[u][k] + s[k] - offsets[v][k] for k in range(3)])
    rank = _integer_lattice_rank(residuals)
    finite = rank == 0
    nonzero = sorted([r for r in residuals if any(r)])
    return {
        "members": sorted(members),
        "size": len(members),
        "winding_rank": rank,
        "finite": finite,
        "n_tree_edges": len(tree),
        "n_cycle_edges": len(residuals),
        "cycle_residuals": [list(r) for r in nonzero],
        "finite_lattice_offsets": ({m: list(offsets[m]) for m in sorted(members)} if finite else None),
    }


def build_component_summary(graph_receipt):
    _verify_graph_receipt(graph_receipt)
    edges = _edges_by_pair(graph_receipt)
    components = _cross_check_components(graph_receipt, edges)
    _verify_graph_structural_claims(graph_receipt, edges, components)
    per_component = [_analyze_component(c, edges) for c in components]

    finite = [c for c in per_component if c["finite"]]
    best = sorted(finite, key=lambda c: (-c["size"], c["members"]))[0] if finite else None
    largest_finite = {"members": best["members"], "size": best["size"]} if best else None

    finite_hist, infinite_hist = {}, {}
    for c in per_component:
        bucket = finite_hist if c["finite"] else infinite_hist
        bucket[c["size"]] = bucket.get(c["size"], 0) + 1

    receipt = {
        "schema": COMPONENT_RULER_SCHEMA,
        "winding_convention": WINDING_CONVENTION,
        "reads_mass": False,
        "reads_coordinates": False,
        "source_authenticated": False,
        "source_authority": "DESERIALIZED_AS_PROVIDED",
        "provenance_note": ("corrected_shift + contract/reconstruction SHAs TRUSTED AS-PROVIDED (not "
                            "re-derived, not authenticated here); an authoritative verdict requires the "
                            "reconstruction producer coordinator (contract v0.2)"),
        "source_graph_schema": ACCEPTED_GRAPH_SCHEMA,
        "source_graph_receipt_digest": graph_receipt["receipt_digest"],
        "source_association_contract_sha256": graph_receipt["association_contract_sha256"],
        "source_reconstruction_source_sha256": graph_receipt["reconstruction_source_sha256"],
        "n_components": len(per_component),
        "n_finite_components": len(finite),
        "n_infinite_components": len(per_component) - len(finite),
        "finite_size_histogram": {str(k): finite_hist[k] for k in sorted(finite_hist)},
        "infinite_size_histogram": {str(k): infinite_hist[k] for k in sorted(infinite_hist)},
        "largest_finite_component": largest_finite,
        "components": per_component,
    }
    receipt["receipt_digest"] = _digest({k: v for k, v in receipt.items()})
    return receipt


def run_raw_frame_association_only(frame, association_contract_bytes):
    import wp2_m3_graph_ruler_v0_2 as graph
    graph_receipt = graph.build_final_aggregation_graph(frame, association_contract_bytes)
    authority = {
        "authority": "RAW_FRAME_ASSOCIATION_ONLY",
        "association_authenticated": True,
        "reconstruction_authenticated": False,
        "source_authenticated": False,
        "note": ("raw-frame path: association contract verified only. reconstruction provenance (identity, "
                 "registry/producer-closure/payload digests, per-peptide gauge, deterministic MIC, unique-"
                 "image support) is NOT validated. source_authenticated=True requires the reconstruction "
                 "producer coordinator defined by reconstruction_output_contract_v0.2."),
    }
    return {"graph": graph_receipt, "component": build_component_summary(graph_receipt), "authority": authority}
