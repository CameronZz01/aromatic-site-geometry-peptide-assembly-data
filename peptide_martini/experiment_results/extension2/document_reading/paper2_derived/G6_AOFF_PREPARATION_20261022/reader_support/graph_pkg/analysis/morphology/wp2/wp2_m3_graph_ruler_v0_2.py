"""WP2 adapted-M3 aggregation GRAPH ruler (CANDIDATE v0.2) -- master-plan M3-3, item 1.

SUPERSEDES wp2_m3_graph_ruler_v0_1.py. Bound BYTE-FOR-BYTE to the frozen association contract
(analysis/morphology/association_dfp_contract_v0.1.json, sha256 pinned below), G_assoc:
  - comparator `distance_MIC_nm <= cutoff_nm` (INCLUSIVE; cutoff = 0.600 nm);
  - primary edge rule `bead_disjoint_matching_ge_2`;
  - corrected periodic shift `s_uv = k_a - k_b - q_ab`, where q_ab = round((b - a) / L) and k_a, k_b are
    the per-bead integer image offsets of the two contacting beads; and
  - `all_contacts_for_one_molecule_pair_must_share_shift` -> STOP if a qualifying pair's contacts span
    more than one CORRECTED shift.

FF-agnostic, COORDINATE-ONLY, mass-free. The per-bead image offsets come from an INDEPENDENT
whole-molecule reconstruction (qualified elsewhere) and are consumed here as input; the frame carries the
reconstruction's provenance SHA. Because the corrected shift uses those offsets, a molecule that spans a
periodic boundary (its wrapped beads split across the box, so raw q differs bead-to-bead) still yields ONE
corrected shift and PASSES, while a genuine multi-image ambiguity STOPs. Each edge emits the evidence the
component/winding ruler needs: matching size, a deterministic witness, and the unique corrected shift.
Reads no science value; runs no GROMACS.
"""
from __future__ import annotations

import hashlib
import json
import math
import re

CUTOFF_NM = 0.600
MIN_BEAD_DISJOINT_MATCHING = 2
# v0.2.1: receipt now declares `contract_bound` (only a real, SHA-verified contract lets a receipt claim the
# frozen SHA); candidate contacts are checked for a single shift BEFORE the matching gate; coordinates are
# pinned to the wrapped domain [0, L). Format changed -> schema bumped so downstream binds the right version.
GRAPH_RULER_SCHEMA = "wp2-adapted-m3-aggregation-graph-ruler-v0.2.1"
SUPERSEDES = "wp2_m3_graph_ruler_v0_1.py"
FROZEN_ASSOCIATION_CONTRACT_SHA256 = "75fd31b3610d34f2386e1eae3892ab1187226949962f4d1c633419992e02f81c"
FROZEN_ASSOCIATION_CONTRACT_RELPATH = "peptide_martini/analysis/morphology/association_dfp_contract_v0.1.json"
CONTACT_COMPARATOR = "distance_MIC_nm <= cutoff_nm"
CORRECTED_SHIFT_FORMULA = "s_uv = k_a - k_b - q_ab ; q_ab = round((b-a)/L)"
_PEPTIDE_KEYS = ("coords", "image_offsets")


class GraphRulerError(Exception):
    """Fail-closed refusal while forming the adapted-M3 aggregation graph."""


def _require(cond, err):
    if not cond:
        raise GraphRulerError(err)


def _is_sha(value):
    return isinstance(value, str) and bool(re.fullmatch(r"[0-9a-f]{64}", value))


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     ensure_ascii=False, allow_nan=False).encode("utf-8")).hexdigest()


def verify_association_contract(contract_bytes):
    """Confirm the association-contract bytes match the pinned SHA (so this ruler provably implements
    THAT contract version). Returns the SHA."""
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
                # wrapped domain [0, L): the producer MUST hand min-image-wrapped coords, so "whole" vs
                # "wrapped" has one unambiguous meaning and the per-bead offsets carry the whole-molecule image.
                _require(0.0 <= c < box[axis], f"bead_coord_not_wrapped:{pid}")
        for k in offsets:
            _require(isinstance(k, (list, tuple)) and len(k) == 3 and all(type(c) is int for c in k),
                     f"bead_image_offset_not_int3:{pid}")
    return [float(box[0]), float(box[1]), float(box[2])], peptides


def _close_pairs(coords_a, off_a, coords_b, off_b, box, cutoff2):
    """Close bead pairs (min-image squared distance <= cutoff^2, INCLUSIVE) with the CORRECTED integer
    shift s = k_a - k_b - q_ab, q_ab = round((b - a) / L). The distance is min-image (k-independent);
    only the shift uses the per-bead offsets."""
    out = []
    for i, a in enumerate(coords_a):
        for j, b in enumerate(coords_b):
            d2, shift = 0.0, []
            for k in range(3):
                d = b[k] - a[k]
                q = int(round(d / box[k]))
                wrapped = d - box[k] * q
                d2 += wrapped * wrapped
                shift.append(off_a[i][k] - off_b[j][k] - q)   # s_uv = k_a - k_b - q_ab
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
    # Contract `all_contacts_for_one_molecule_pair_must_share_shift`: the moment ANY candidate contacts
    # exist, they must all resolve to ONE corrected shift -- checked BEFORE the matching gate, so a bad pair
    # with inconsistent shifts but matching < 2 STOPs instead of being silently dropped as "no edge".
    shifts = {p[2] for p in close_pairs}                       # CORRECTED shifts (with image offsets)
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
    """Form the contact graph + connected components for one frame. This is the SYNTHETIC/candidate entry:
    when `association_contract_bytes` is None the receipt is marked `contract_bound=False` and records NO
    contract SHA (it may NOT claim a binding it does not have); when bytes are given they are SHA-verified and
    the receipt is `contract_bound=True`. Returns a coordinate-only receipt (NO mass): per-edge
    {matching_size, witness, corrected_shift}, components, and the bound contract/source SHAs. FINAL consumers
    must go through build_final_aggregation_graph (forces real bytes)."""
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
    """FINAL entry: real association-contract bytes are MANDATORY (a synthetic, contract-unbound receipt may
    not enter the final component consumer). Returns a `contract_bound=True` receipt."""
    _require(association_contract_bytes is not None, "final_graph_requires_contract_bytes")
    receipt = build_aggregation_graph(frame, association_contract_bytes)
    _require(receipt["contract_bound"] is True, "final_graph_not_contract_bound")
    return receipt
