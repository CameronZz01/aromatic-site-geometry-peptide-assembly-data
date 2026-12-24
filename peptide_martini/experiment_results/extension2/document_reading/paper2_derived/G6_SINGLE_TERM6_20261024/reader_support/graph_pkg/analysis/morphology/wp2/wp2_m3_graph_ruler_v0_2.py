"""Contact graph between molecules with periodic shifts (adapted Martini 3)."""
from __future__ import annotations

import hashlib
import json
import math
import re

CUTOFF_NM = 0.600
MIN_BEAD_DISJOINT_MATCHING = 2
GRAPH_RULER_SCHEMA = "wp2-adapted-m3-aggregation-graph-ruler-v0.2.1"
SUPERSEDES = "wp2_m3_graph_ruler_v0_1.py"
FROZEN_ASSOCIATION_CONTRACT_SHA256 = "75fd31b3610d34f2386e1eae3892ab1187226949962f4d1c633419992e02f81c"
FROZEN_ASSOCIATION_CONTRACT_RELPATH = "peptide_martini/analysis/morphology/association_dfp_contract_v0.1.json"
CONTACT_COMPARATOR = "distance_MIC_nm <= cutoff_nm"
CORRECTED_SHIFT_FORMULA = "s_uv = k_a - k_b - q_ab ; q_ab = round((b-a)/L)"
_PEPTIDE_KEYS = ("coords", "image_offsets")


class GraphRulerError(Exception):
    pass


def _require(cond, err):
    if not cond:
        raise GraphRulerError(err)


def _is_sha(value):
    return isinstance(value, str) and bool(re.fullmatch(r"[0-9a-f]{64}", value))


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     ensure_ascii=False, allow_nan=False).encode("utf-8")).hexdigest()


def verify_association_contract(contract_bytes):
    _require(isinstance(contract_bytes, (bytes, bytearray)), "association_contract_not_bytes")
    _require(hashlib.sha256(bytes(contract_bytes)).hexdigest() == FROZEN_ASSOCIATION_CONTRACT_SHA256,
             "association_contract_sha_ne_frozen")
    return FROZEN_ASSOCIATION_CONTRACT_SHA256


def _validate_frame(frame):
    _require(isinstance(frame, dict) and set(frame) == {"box", "reconstruction_source_sha256", "peptides"},
             "frame_keys_invalid")
    box = frame["box"]
    _require(isinstance(box, (list, tuple)) and len(box) == 3
             and all(type(v) in (int, float) and math.isfinite(v) and v > 2 * CUTOFF_NM for v in box),
             "box_not_positive_orthorhombic_gt_2cutoff")
    _require(_is_sha(frame["reconstruction_source_sha256"]), "reconstruction_source_sha_invalid")
    peptides = frame["peptides"]
    _require(isinstance(peptides, dict) and peptides, "peptides_empty")
    for pid, entry in peptides.items():
        _require(isinstance(pid, str) and pid, f"peptide_id_invalid:{pid!r}")
        _require(isinstance(entry, dict) and set(entry) == set(_PEPTIDE_KEYS), f"peptide_keys_invalid:{pid}")
        coords, offsets = entry["coords"], entry["image_offsets"]
        _require(isinstance(coords, list) and coords and isinstance(offsets, list)
                 and len(coords) == len(offsets), f"peptide_coords_offsets_length_ne:{pid}")
        for xyz in coords:
            _require(isinstance(xyz, (list, tuple)) and len(xyz) == 3, f"bead_coord_invalid:{pid}")
            for axis in range(3):
                c = xyz[axis]
                _require(type(c) in (int, float) and math.isfinite(c), f"bead_coord_invalid:{pid}")
                _require(0.0 <= c < box[axis], f"bead_coord_not_wrapped:{pid}")
        for k in offsets:
            _require(isinstance(k, (list, tuple)) and len(k) == 3 and all(type(c) is int for c in k),
                     f"bead_image_offset_not_int3:{pid}")
    return [float(box[0]), float(box[1]), float(box[2])], peptides


def _close_pairs(coords_a, off_a, coords_b, off_b, box, cutoff2):
    out = []
    for i, a in enumerate(coords_a):
        for j, b in enumerate(coords_b):
            d2, shift = 0.0, []
            for k in range(3):
                d = b[k] - a[k]
                q = int(round(d / box[k]))
                wrapped = d - box[k] * q
                d2 += wrapped * wrapped
                shift.append(off_a[i][k] - off_b[j][k] - q)
            if d2 <= cutoff2:
                out.append((i, j, tuple(shift)))
    return out


def _matching_with_witness(close_pairs, n_left):
    adjacency = [[] for _ in range(n_left)]
    for i, j, _s in close_pairs:
        adjacency[i].append(j)
    for row in adjacency:
        row.sort()
    match_right = {}

    def _augment(left, seen):
        for right in adjacency[left]:
            if right in seen:
                continue
            seen.add(right)
            if right not in match_right or _augment(match_right[right], seen):
                match_right[right] = left
                return True
        return False

    for left in range(n_left):
        _augment(left, set())
    witness = sorted((left, right) for right, left in match_right.items())
    return len(witness), witness


def _edge_evidence(entry_a, entry_b, box, cutoff2, u, v):
    close_pairs = _close_pairs(entry_a["coords"], entry_a["image_offsets"],
                               entry_b["coords"], entry_b["image_offsets"], box, cutoff2)
    if not close_pairs:
        return None
    shifts = {p[2] for p in close_pairs}
    _require(len(shifts) == 1, f"molecule_pair_shift_inconsistent:{u}~{v}:{sorted(shifts)}")
    size, witness = _matching_with_witness(close_pairs, len(entry_a["coords"]))
    if size < MIN_BEAD_DISJOINT_MATCHING:
        return None
    return {"u": u, "v": v, "matching_size": size,
            "witness": [[i, j] for i, j in witness], "corrected_shift": list(next(iter(shifts)))}


def _connected_components(peptide_ids, edges):
    parent = {pid: pid for pid in peptide_ids}

    def _find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    for edge in edges:
        ru, rv = _find(edge["u"]), _find(edge["v"])
        if ru != rv:
            parent[ru] = rv
    groups = {}
    for pid in peptide_ids:
        groups.setdefault(_find(pid), []).append(pid)
    return sorted(tuple(sorted(g)) for g in groups.values())


def build_aggregation_graph(frame, association_contract_bytes=None):
    """Form the contact graph + connected components for one frame."""
    contract_bound = association_contract_bytes is not None
    if contract_bound:
        verify_association_contract(association_contract_bytes)
    box, peptides = _validate_frame(frame)
    cutoff2 = CUTOFF_NM * CUTOFF_NM
    pids = sorted(peptides)
    edges = []
    for a in range(len(pids)):
        for b in range(a + 1, len(pids)):
            edge = _edge_evidence(peptides[pids[a]], peptides[pids[b]], box, cutoff2, pids[a], pids[b])
            if edge is not None:
                edges.append(edge)
    components = _connected_components(pids, edges)
    size_histogram = {}
    for comp in components:
        size_histogram[len(comp)] = size_histogram.get(len(comp), 0) + 1
    receipt = {"schema": GRAPH_RULER_SCHEMA, "cutoff_nm": CUTOFF_NM, "comparator": CONTACT_COMPARATOR,
               "corrected_shift_formula": CORRECTED_SHIFT_FORMULA,
               "contract_bound": contract_bound,
               "association_contract_sha256": (FROZEN_ASSOCIATION_CONTRACT_SHA256 if contract_bound else None),
               "reconstruction_source_sha256": frame["reconstruction_source_sha256"],
               "min_bead_disjoint_matching": MIN_BEAD_DISJOINT_MATCHING, "reads_mass": False,
               "n_peptides": len(pids), "box": box, "n_edges": len(edges),
               "n_components": len(components),
               "largest_component": max((len(c) for c in components), default=0),
               "size_histogram": {str(k): size_histogram[k] for k in sorted(size_histogram)},
               "components": [list(c) for c in components], "edges": edges}
    receipt["frame_digest"] = _digest({"box": box, "reconstruction_source_sha256": frame["reconstruction_source_sha256"],
                                       "peptides": {p: peptides[p] for p in pids}})
    receipt["receipt_digest"] = _digest({k: v for k, v in receipt.items()})
    return receipt


def build_final_aggregation_graph(frame, association_contract_bytes):
    _require(association_contract_bytes is not None, "final_graph_requires_contract_bytes")
    receipt = build_aggregation_graph(frame, association_contract_bytes)
    _require(receipt["contract_bound"] is True, "final_graph_not_contract_bound")
    return receipt
