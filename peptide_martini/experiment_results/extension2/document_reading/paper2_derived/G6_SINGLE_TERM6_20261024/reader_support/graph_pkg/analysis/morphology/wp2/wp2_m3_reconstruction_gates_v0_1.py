"""WP2 adapted-M3 reconstruction-contract v0.2.4 GATES (CANDIDATE) -- minimal, standalone checks.

v0.2.4 adds the one topology shape established by the real exact38 materialization: mass-zero
``virtual_sitesn`` function-2 particles. Physical particles are reconstructed over the SHA-pinned
bond/constraint graph; each dependent site is then reconstructed as the positive-mass COM of its four
authenticated constructors. A dependent site remains an interaction/contact particle, never a fabricated
bonded edge or an independently integrated graph node.

This is NOT the reconstruction producer or the authoritative coordinator (that is the next batch). It exists
ONLY to de-risk the contract: each function is the discriminating logic for one gap, with a targeted trap
proving it catches what a caller could otherwise slip through. Reads no coordinates it is not handed, no
GROMACS. Constructor masses are topology coefficients only; morphology mass analysis remains downstream.

  compute_support_from_itp   -- D_bound RECOMPUTED from the frozen ITP graph (not caller-supplied); the
                                accepted state is OPERATIONAL, never "proven unique" (harmonic bonds are not a
                                hard bound). Emits a digest over physical edges + dependent-site definitions.
  validate_support_evidence  -- cross-check a receipt's support_evidence block against the recomputation.
  mic_reconstruct            -- byte-exact MIC over the frozen ITP graph, AND every non-tree bond/constraint
                                must close with zero cycle residual (a molecule winding the box STOPs).
  verify_source_closure      -- canonical root-relative relpaths + manifest + PHYSICAL re-read of each file
                                (size+SHA) + producer bound to a unique role/path + anti-self-reference anchor.
  bind_peptide_identity      -- registry located by sequence and bound to an EXTERNAL frozen anchor, not a
                                caller-supplied expected digest.
  validate_peptide_index     -- int (not bool) peptide_ordinal bound item-by-item to 1..N + globally-unique
                                non-empty peptide_id (no silent dict-projection overwrite).
"""
from __future__ import annotations

import hashlib
import json
import math
import re
from collections import deque

CONTRACT_SCHEMA = "wp2-adapted-m3-whole-molecule-reconstruction-output-v0.2.4"
HALF_BOX_TOL_NM = 1e-6                       # fixed; pinned in the contract, not left to implementation
D_BOUND_TOL_NM = 1e-9
VSITE_COORD_TOL_NM = 2e-3                   # covers 0.001-nm compressed-coordinate quantization, rejects raw cg
CUTOFF_NM = 0.600
SUPPORT_STATUS = "OPERATIONAL_UNIQUE_IMAGE_SUPPORT_ACCEPTED"     # never "PROVEN_UNIQUE"
_CLOSURE_KEYS = frozenset({"entries", "payload_digest", "closure_digest"})
_CLOSURE_ENTRY_KEYS = frozenset({"relpath", "size", "sha256"})
_BONDED_EDGE_KEYS = frozenset({"i", "j", "reference_length_nm", "kind"})
_VIRTUAL_SITE_KEYS = frozenset({"site", "function", "constructors", "site_mass", "constructor_masses", "weights"})
_SUPPORT_EVIDENCE_KEYS = frozenset({"d_bound_nm", "half_box_nm", "support_kind", "status",
                                    "topology_digest", "n_virtual_sites"})


def _is_canonical_relpath(p):
    """Canonical root-relative POSIX path: non-empty, not absolute, no backslash/NUL, and every component is
    non-empty and neither '.' nor '..' (so no escape and no './' / '../' bypass of the fixed root)."""
    if not (isinstance(p, str) and p) or p.startswith("/") or "\\" in p or "\x00" in p:
        return False
    return all(part and part not in (".", "..") for part in p.split("/"))


class ReconstructionGateError(Exception):
    """Fail-closed refusal in a reconstruction-contract v0.2.4 gate."""


def _require(cond, err):
    if not cond:
        raise ReconstructionGateError(err)


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     ensure_ascii=False, allow_nan=False).encode("utf-8")).hexdigest()


def _is_sha(value):
    return isinstance(value, str) and bool(re.fullmatch(r"[0-9a-f]{64}", value))


def _check_box(box):
    _require(isinstance(box, (list, tuple)) and len(box) == 3
             and all(type(v) in (int, float) and math.isfinite(v) and v > 2 * CUTOFF_NM for v in box),
             "box_not_positive_orthorhombic_gt_2cutoff")
    return [float(box[0]), float(box[1]), float(box[2])]


# ------------------------------------------------------ gap1+gap2: independent, HONEST support from the ITP

def _all_pairs_max_pathlength(n, weighted_edges):
    """Floyd-Warshall diameter (max over pairs of shortest-path weight sum); None if disconnected."""
    inf = float("inf")
    dist = [[inf] * n for _ in range(n)]
    for i in range(n):
        dist[i][i] = 0.0
    for (i, j, w) in weighted_edges:
        dist[i][j] = min(dist[i][j], w)
        dist[j][i] = min(dist[j][i], w)
    for k in range(n):
        dk = dist[k]
        for i in range(n):
            dik = dist[i][k]
            if dik == inf:
                continue
            di = dist[i]
            for j in range(n):
                nd = dik + dk[j]
                if nd < di[j]:
                    di[j] = nd
    if any(dist[i][j] == inf for i in range(n) for j in range(n)):
        return None
    return max(dist[i][j] for i in range(n) for j in range(n))


def _validate_virtual_sites(virtual_sites, n_beads):
    """Validate the exact38 dependent-site domain and return its site-index set.

    Only ``virtual_sitesn`` function 2 is represented here. Constructors must be distinct physical particles;
    nested sites and cycles remain unsupported. The weights are independently recomputed from the authenticated
    positive constructor masses, so a self-consistent caller weight vector cannot move the formula.
    """
    virtual_sites = [] if virtual_sites is None else virtual_sites
    _require(isinstance(virtual_sites, list), "virtual_sites_not_list")
    sites = set()
    for v in virtual_sites:
        _require(isinstance(v, dict) and frozenset(v) == _VIRTUAL_SITE_KEYS, "virtual_site_keys_ne")
        site, function = v["site"], v["function"]
        constructors, masses, weights = v["constructors"], v["constructor_masses"], v["weights"]
        _require(type(site) is int and 0 <= site < n_beads and site not in sites, "virtual_site_index_invalid")
        _require(type(function) is int and function == 2, "virtual_site_function_unsupported")
        _require(isinstance(constructors, list) and len(constructors) == 4
                 and all(type(i) is int and 0 <= i < n_beads for i in constructors)
                 and len(set(constructors)) == 4 and site not in constructors,
                 "virtual_site_constructors_invalid")
        _require(type(v["site_mass"]) in (int, float) and float(v["site_mass"]) == 0.0,
                 "virtual_site_mass_ne_zero")
        _require(isinstance(masses, list) and len(masses) == len(constructors)
                 and all(type(m) in (int, float) and math.isfinite(m) and m > 0.0 for m in masses),
                 "virtual_site_constructor_masses_invalid")
        total = math.fsum(float(m) for m in masses)
        expected = [float(m) / total for m in masses]
        _require(isinstance(weights, list) and len(weights) == len(expected)
                 and all(type(w) in (int, float) and math.isfinite(w) and w > 0.0 for w in weights),
                 "virtual_site_weights_invalid")
        _require(all(abs(float(got) - want) <= 1e-15 for got, want in zip(weights, expected)),
                 "virtual_site_weights_ne_constructor_masses")
        _require(abs(math.fsum(float(w) for w in weights) - 1.0) <= 1e-15,
                 "virtual_site_weights_ne_one")
        sites.add(site)
    for v in virtual_sites:
        _require(not any(i in sites for i in v["constructors"]), "nested_virtual_site_unsupported")
    return sites


def _topology_digest(bonded_edges, virtual_sites):
    """Commit to both the physical graph and the dependent-site construction definitions."""
    edges = sorted([min(e["i"], e["j"]), max(e["i"], e["j"]), float(e["reference_length_nm"]), e["kind"]]
                   for e in bonded_edges)
    sites = [{"site": v["site"], "function": v["function"], "constructors": list(v["constructors"]),
              "site_mass": float(v["site_mass"]),
              "constructor_masses": [float(m) for m in v["constructor_masses"]],
              "weights": [float(w) for w in v["weights"]]}
             for v in sorted(virtual_sites or [], key=lambda x: x["site"])]
    return _digest({"physical_bonded_edges": edges, "virtual_sites": sites})


def compute_support_from_itp(bonded_edges, box, n_beads, receipt_d_bound=None, virtual_sites=None):
    """Recompute D_bound from the physical-particle ITP graph and require D_bound < Lmin/2.

    Function-2 dependent sites use positive COM weights and therefore lie in the convex hull of their physical
    constructors; they cannot expand the physical-particle diameter. Their exact definitions are nevertheless
    included in ``topology_digest``. If ``receipt_d_bound`` is supplied it may only record this recomputation.
    The accepted state stays OPERATIONAL: harmonic reference lengths are not hard upper bounds.
    """
    box = _check_box(box)
    _require(type(n_beads) is int and n_beads >= 1, "n_beads_invalid")
    site_indices = _validate_virtual_sites(virtual_sites, n_beads)
    physical = [i for i in range(n_beads) if i not in site_indices]
    _require(physical, "physical_particle_set_empty")
    remap = {old: new for new, old in enumerate(physical)}
    weighted, all_constraints = [], True
    for e in bonded_edges:
        _require(isinstance(e, dict) and frozenset(e) == _BONDED_EDGE_KEYS, "bonded_edge_keys_ne")
        i, j, w, kind = e["i"], e["j"], e["reference_length_nm"], e["kind"]
        _require(type(i) is int and type(j) is int and 0 <= i < n_beads and 0 <= j < n_beads and i != j,
                 "bonded_edge_index_invalid")
        _require(type(w) in (int, float) and math.isfinite(w) and w > 0, "reference_length_invalid")
        _require(kind in ("constraint", "bond"), "edge_kind_invalid")
        _require(i not in site_indices and j not in site_indices, "virtual_site_in_bonded_edge")
        all_constraints = all_constraints and kind == "constraint"
        weighted.append((remap[i], remap[j], float(w)))
    d_bound = _all_pairs_max_pathlength(len(physical), weighted)
    _require(d_bound is not None, "support_graph_disconnected")
    if receipt_d_bound is not None:
        _require(type(receipt_d_bound) in (int, float) and math.isfinite(receipt_d_bound),
                 "receipt_d_bound_invalid")
        _require(abs(receipt_d_bound - d_bound) <= D_BOUND_TOL_NM, "d_bound_ne_recomputed")
    half_box = min(box) / 2.0
    _require(d_bound < half_box, "support_bound_ge_half_box")
    return {"d_bound_nm": d_bound, "half_box_nm": half_box, "status": SUPPORT_STATUS,
            "all_constraints": all_constraints,
            "support_kind": "hard_bound_constraints_only" if all_constraints
            else "operational_harmonic_bond_reference",
            "topology_digest": _topology_digest(bonded_edges, virtual_sites or []),
            "n_virtual_sites": len(site_indices)}


def validate_support_evidence(support_evidence, bonded_edges, box, n_beads, virtual_sites=None):
    """Cross-check a receipt's per-peptide support_evidence block (which lives INSIDE the payload digest)
    against the recomputation from the ITP graph. The receipt records the coordinator's values; it may not
    invent them (a tampered d_bound / support_kind / graph digest STOPs)."""
    _require(isinstance(support_evidence, dict) and frozenset(support_evidence) == _SUPPORT_EVIDENCE_KEYS,
             "support_evidence_keys_ne")
    computed = compute_support_from_itp(bonded_edges, box, n_beads, virtual_sites=virtual_sites)
    _require(support_evidence["topology_digest"] == computed["topology_digest"],
             "support_evidence_topology_digest_ne")
    _require(type(support_evidence["n_virtual_sites"]) is int
             and support_evidence["n_virtual_sites"] == computed["n_virtual_sites"],
             "support_evidence_n_virtual_sites_ne")
    _require(type(support_evidence["d_bound_nm"]) in (int, float)
             and abs(support_evidence["d_bound_nm"] - computed["d_bound_nm"]) <= D_BOUND_TOL_NM,
             "support_evidence_d_bound_ne")
    _require(support_evidence["half_box_nm"] == computed["half_box_nm"], "support_evidence_half_box_ne")
    _require(support_evidence["support_kind"] == computed["support_kind"], "support_evidence_kind_ne")
    _require(support_evidence["status"] == computed["status"], "support_evidence_status_ne")
    return {"d_bound_nm": computed["d_bound_nm"], "topology_digest": computed["topology_digest"],
            "n_virtual_sites": computed["n_virtual_sites"]}


def folded_span_qc(unwrapped_positions):
    """QC ONLY: per-axis (max - min). NEVER a uniqueness proof -- a folded reconstruction of a too-long
    molecule yields a small span here yet is not unique (that is what compute_support_from_itp guards)."""
    _require(isinstance(unwrapped_positions, list) and unwrapped_positions, "span_positions_empty")
    return [max(p[a] for p in unwrapped_positions) - min(p[a] for p in unwrapped_positions) for a in range(3)]


# ------------------------------------------------------ gap3: physical MIC + dependent function-2 sites

def _validate_wrapped_coords(wrapped_coords, box):
    for xyz in wrapped_coords:
        _require(isinstance(xyz, (list, tuple)) and len(xyz) == 3, "coord_shape_invalid")
        for axis in range(3):
            c = xyz[axis]
            _require(type(c) in (int, float) and math.isfinite(c), "coord_not_finite")
            _require(0.0 <= c < box[axis], "bead_coord_not_wrapped")


def _validate_bonded_graph(bonded_graph, n_beads, site_indices):
    _require(isinstance(bonded_graph, dict) and set(bonded_graph) == set(range(n_beads)),
             "bonded_graph_keys_ne_particles")
    for i in range(n_beads):
        neighbours = bonded_graph[i]
        _require(isinstance(neighbours, list) and neighbours == sorted(set(neighbours)),
                 "bonded_graph_neighbours_invalid")
        _require(all(type(j) is int and 0 <= j < n_beads and j != i for j in neighbours),
                 "bonded_graph_index_invalid")
        _require((i not in site_indices) or not neighbours, "virtual_site_in_bonded_graph")
        for j in neighbours:
            _require(i in bonded_graph[j], "bonded_graph_not_symmetric")
            _require(j not in site_indices, "virtual_site_in_bonded_graph")


def _reconstruct_physical(wrapped_coords, bonded_graph, box, row_ordinals, site_indices):
    """Reconstruct only independently integrated particles, preserving original particle indices."""
    n_beads = len(wrapped_coords)
    physical = [i for i in range(n_beads) if i not in site_indices]
    _require(physical, "physical_particle_set_empty")
    anchor = min(physical, key=lambda i: row_ordinals[i])
    u, image_offset = [None] * n_beads, [None] * n_beads
    u[anchor] = [float(wrapped_coords[anchor][a]) for a in range(3)]
    image_offset[anchor] = [0, 0, 0]
    tree, visited, queue = set(), {anchor}, deque([anchor])
    while queue:
        p = queue.popleft()
        for c in sorted(bonded_graph[p], key=lambda i: row_ordinals[i]):
            if c in visited:
                continue
            visited.add(c)
            uc, kc = [0.0, 0.0, 0.0], [0, 0, 0]
            for axis in range(3):
                L = box[axis]
                delta = wrapped_coords[c][axis] - u[p][axis]
                n = math.floor(delta / L + 0.5)
                w = delta - n * L
                _require(abs(w) < L / 2.0 - HALF_BOX_TOL_NM, "reconstruction_half_box_tie")
                uc[axis] = u[p][axis] + w
                kc[axis] = -int(n)
            u[c], image_offset[c] = uc, kc
            tree.add(frozenset((p, c)))
            queue.append(c)
    _require(visited == set(physical), "topology_disconnected")

    n_nontree = 0
    for i in physical:
        for j in bonded_graph[i]:
            if j <= i or frozenset((i, j)) in tree:
                continue
            n_nontree += 1
            for axis in range(3):
                L = box[axis]
                diff = u[j][axis] - u[i][axis]
                _require(math.floor(diff / L + 0.5) == 0, "cycle_closure_residual_nonzero")
                _require(abs(diff) < L / 2.0 - HALF_BOX_TOL_NM, "reconstruction_half_box_tie")
    return u, image_offset, tree, n_nontree


def _virtual_site_unwrapped(vsite, unwrapped):
    _require(all(unwrapped[i] is not None for i in vsite["constructors"]),
             "virtual_site_constructor_not_reconstructed")
    return [math.fsum(float(w) * unwrapped[i][a]
                      for i, w in zip(vsite["constructors"], vsite["weights"])) for a in range(3)]


def normalize_virtual_site_wrapped_coords(wrapped_coords, bonded_graph, box, row_ordinals, virtual_sites):
    """Return an in-memory copy with dependent-site coordinates normalized from physical constructors.

    This is for the non-scientific Stage-2 smoke frame: raw ``cg_mono`` may carry pre-grompp placeholder site
    coordinates. The physical asset is never rewritten. Formal reconstruction uses :func:`mic_reconstruct`,
    which validates rather than normalizes its input.
    """
    box = _check_box(box)
    n_beads = len(wrapped_coords)
    _require(n_beads >= 1 and len(row_ordinals) == n_beads, "reconstruct_lengths_ne")
    _require(sorted(row_ordinals) == list(range(1, n_beads + 1)), "row_ordinals_not_1_to_n")
    site_indices = _validate_virtual_sites(virtual_sites, n_beads)
    _validate_bonded_graph(bonded_graph, n_beads, site_indices)
    _validate_wrapped_coords(wrapped_coords, box)
    unwrapped, _offsets, _tree, _nnt = _reconstruct_physical(
        wrapped_coords, bonded_graph, box, row_ordinals, site_indices)
    out = [[float(c) for c in xyz] for xyz in wrapped_coords]
    for v in sorted(virtual_sites or [], key=lambda x: row_ordinals[x["site"]]):
        target = _virtual_site_unwrapped(v, unwrapped)
        out[v["site"]] = [target[a] - math.floor(target[a] / box[a]) * box[a] for a in range(3)]
    return out


def mic_reconstruct(wrapped_coords, bonded_graph, box, row_ordinals, virtual_sites=None):
    """Minimum-image reconstruct physical particles, then derive function-2 dependent sites.

    Physical traversal is deterministic BFS over the frozen bond/constraint graph. Every non-tree physical edge
    must close. For a dependent site, its authenticated positive-mass COM is computed in the unwrapped frame;
    the supplied wrapped site must equal that COM modulo the box within ``VSITE_COORD_TOL_NM``. Its image offset
    is derived from that equality. This keeps the site available to downstream contact matching without
    pretending it is an independently integrated bonded-graph node.
    """
    box = _check_box(box)
    n_beads = len(wrapped_coords)
    _require(n_beads >= 1 and len(bonded_graph) == n_beads and len(row_ordinals) == n_beads,
             "reconstruct_lengths_ne")
    _require(sorted(row_ordinals) == list(range(1, n_beads + 1)), "row_ordinals_not_1_to_n")
    site_indices = _validate_virtual_sites(virtual_sites, n_beads)
    _validate_bonded_graph(bonded_graph, n_beads, site_indices)
    _validate_wrapped_coords(wrapped_coords, box)
    u, image_offset, tree, n_nontree = _reconstruct_physical(
        wrapped_coords, bonded_graph, box, row_ordinals, site_indices)

    residual_max = 0.0
    for v in sorted(virtual_sites or [], key=lambda x: row_ordinals[x["site"]]):
        site, target, k_site = v["site"], _virtual_site_unwrapped(v, u), [0, 0, 0]
        for axis in range(3):
            L = box[axis]
            k = math.floor((target[axis] - wrapped_coords[site][axis]) / L + 0.5)
            residual = target[axis] - (wrapped_coords[site][axis] + k * L)
            residual_max = max(residual_max, abs(residual))
            _require(abs(residual) <= VSITE_COORD_TOL_NM, "virtual_site_coordinate_ne_formula")
            k_site[axis] = int(k)
        u[site], image_offset[site] = target, k_site
    _require(all(x is not None for x in u) and all(x is not None for x in image_offset),
             "reconstruction_particle_not_resolved")
    return {"image_offsets": image_offset, "unwrapped": u,
            "n_tree_edges": len(tree), "n_nontree_edges_validated": n_nontree,
            "n_virtual_sites": len(site_indices), "virtual_site_residual_max_nm": residual_max}


# ------------------------------------------------------ gap4: source closure PHYSICAL re-read + unique role

def verify_source_closure(manifest, golden_closure_digest, golden_declaring_relpath, reader,
                          producer_relpath, producer_source_sha256):
    """Verify the source-closure manifest, then PHYSICALLY re-read every entry via `reader(relpath)` and
    require its actual size+sha256 match (a physical drift STOPs -- metadata alone is not enough). The producer
    is bound to a unique role/path: producer_relpath must appear once and its sha256 must equal
    producer_source_sha256. The file declaring the golden anchor must lie OUTSIDE the closure."""
    _require(isinstance(manifest, dict) and frozenset(manifest) == _CLOSURE_KEYS, "closure_keys_ne")
    entries = manifest["entries"]
    _require(isinstance(entries, list) and entries, "closure_entries_empty")
    relpaths = []
    _require(_is_canonical_relpath(golden_declaring_relpath), "golden_declaring_relpath_not_canonical")
    for e in entries:
        _require(isinstance(e, dict) and frozenset(e) == _CLOSURE_ENTRY_KEYS, "closure_entry_keys_ne")
        _require(_is_canonical_relpath(e["relpath"]), "closure_relpath_not_canonical")
        _require(type(e["size"]) is int and e["size"] >= 0, "closure_size_invalid")
        _require(_is_sha(e["sha256"]), "closure_sha_invalid")
        relpaths.append(e["relpath"])
    _require(relpaths == sorted(relpaths), "closure_entries_not_sorted")
    _require(len(relpaths) == len(set(relpaths)), "closure_relpath_duplicate")
    _require(manifest["payload_digest"] == _digest(entries), "closure_payload_digest_ne")
    closure_digest = _digest({"entries": entries, "payload_digest": manifest["payload_digest"]})
    _require(manifest["closure_digest"] == closure_digest, "closure_digest_ne")

    for e in entries:                                             # PHYSICAL re-read
        raw = reader(e["relpath"])
        _require(isinstance(raw, (bytes, bytearray)), "closure_reader_not_bytes")
        _require(len(raw) == e["size"], "closure_physical_size_ne")
        _require(hashlib.sha256(bytes(raw)).hexdigest() == e["sha256"], "closure_physical_sha_ne")

    by_relpath = {e["relpath"]: e for e in entries}               # unique producer role/path
    _require(producer_relpath in by_relpath, "producer_relpath_not_in_closure")
    _require(by_relpath[producer_relpath]["sha256"] == producer_source_sha256, "producer_source_sha_ne_entry")

    _require(_is_sha(golden_closure_digest), "closure_golden_not_frozen")
    _require(closure_digest == golden_closure_digest, "closure_digest_ne_golden")
    _require(golden_declaring_relpath not in set(relpaths), "closure_anchor_self_reference")
    return {"closure_digest": closure_digest, "n_entries": len(entries), "producer_relpath": producer_relpath}


# ------------------------------------------------------ gap5a: registry located by sequence, external anchor

def bind_peptide_identity(sequence, bead_identity_rows, registry, registry_digest, native_itp_manifest_digest,
                          frozen_registry_anchor, frozen_native_itp_anchor):
    """Bind a peptide's identity rows to registry[sequence]. The registry_digest and native_itp_manifest_digest
    carried by the receipt are checked against EXTERNAL frozen anchors (the coordinator's frozen config, from
    running the final exact38 registry validator) -- NOT a caller-supplied expected value. A sentinel anchor is
    itself refused (fail-closed until the registry is frozen)."""
    _require(_is_sha(frozen_registry_anchor), "registry_anchor_not_frozen")
    _require(_is_sha(frozen_native_itp_anchor), "native_itp_anchor_not_frozen")
    _require(registry_digest == frozen_registry_anchor, "registry_digest_ne_anchor")
    _require(native_itp_manifest_digest == frozen_native_itp_anchor, "native_itp_manifest_digest_ne_anchor")
    _require(isinstance(sequence, str) and sequence, "sequence_invalid")
    _require(isinstance(registry, dict) and sequence in registry, "sequence_not_in_registry")
    entry = registry[sequence]                               # real registry shape: registry[seq]["beads"]
    _require(isinstance(entry, dict) and "beads" in entry, "registry_entry_shape_invalid")
    ref = entry["beads"]
    _require(isinstance(bead_identity_rows, list) and len(bead_identity_rows) == len(ref),
             "peptide_row_count_ne")
    for got, want in zip(bead_identity_rows, ref):
        _require(got == want, "registry_identity_mismatch")
    return {"sequence": sequence, "n_rows": len(ref)}


# ------------------------------------------------------ gap5b: unique peptide identity (no silent overwrite)

def validate_peptide_index(peptides):
    """peptide_ordinal must be 1..N contiguous and peptide_id globally non-empty + unique, so projecting the
    peptides into a {peptide_id: ...} graph frame can never silently overwrite a collision."""
    _require(isinstance(peptides, list) and peptides, "peptides_empty")
    ordinals, ids = [], []
    for p in peptides:
        _require(isinstance(p, dict) and "peptide_ordinal" in p and "peptide_id" in p, "peptide_shape_invalid")
        o = p["peptide_ordinal"]
        _require(type(o) is int, "peptide_ordinal_not_int")     # type(True) is bool, not int -> rejects True/False
        ordinals.append(o)
        ids.append(p["peptide_id"])
    # item-by-item (NOT sorted): the i-th peptide MUST carry ordinal i+1, so input order is truly bound
    _require(ordinals == list(range(1, len(peptides) + 1)), "peptide_ordinal_not_1_to_n")
    for pid in ids:
        _require(isinstance(pid, str) and pid, "peptide_id_invalid")
    _require(len(set(ids)) == len(ids), "peptide_id_duplicate")
    return {"n_peptides": len(peptides)}
