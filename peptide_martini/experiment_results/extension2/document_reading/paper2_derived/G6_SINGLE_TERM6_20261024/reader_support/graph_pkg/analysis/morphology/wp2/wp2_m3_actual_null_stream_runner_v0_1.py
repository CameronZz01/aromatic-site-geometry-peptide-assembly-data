"""WP2 adapted-M3 ACTUAL-NULL STREAMING RUNNER (CANDIDATE v0.1) -- P0-B Wave 2B.

The common-null execution mechanism. It consumes ONLY the two accepted preparation receipts, merges their
canonical 114-row ledgers MECHANICALLY into the exact 228-row box table, streams the 38 x 1000 null
configurations through the fixed GROMACS generator one item at a time, and hands the per-config outcomes to
the ALREADY-ACCEPTED final evaluator. It rewrites no statistics.

Scope, deliberately narrow:
  * inputs are exactly `M3_B1_PREP_PASS` + `M3_B2_PREPARATION_PHASE_PASS`; each receipt's own digest is
    recomputed and their Stage-2 / Tier-2 closures must agree;
  * the 228-row box table is MERGED HERE from the two 114-row ledgers -- a caller may not hand in a box table;
  * fixed order: sequence (canonical panel38) x ordinal 0..999, seeds from the FROZEN null namespace, and
    `box = s{1 + ordinal % 6}` resolved against THAT sequence's own six boxes;
  * the manifest-bound raw cg_mono is never rewritten: its funct-2 sites are normalized in memory before a
    future fixed generator serializes the temporary `-ci`; inserted molecules are normalized again and MIC
    image offsets are derived before one frame is handed to both primary and backup graph rules;
  * the generator is fixed; each item is consumed and reduced immediately -- only a canonical summary row is
    retained, never 38,000 coordinate trees;
  * the verdict comes from `wp2_m3_actual_null_final_evaluator_v0_1` alone;
  * on dual rule failure the result is pinned to `topology = NOT_ESTIMABLE` / `production = STOP` and a
    COMMON_NULL PASS can never be emitted.

Cluster assets are UNBOUND and nothing executes here: the public entry fixes the real generator, which is
inert until the launch entrypoint binds it under a common-null AUTH.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import wp2_m3_execution_contract_v0_1 as contract        # noqa: E402
import wp2_m3_association_null_verifier_v0_1 as nullv    # noqa: E402
import wp2_m3_actual_null_final_evaluator_v0_1 as final  # noqa: E402
import wp2_m3_prep_runner_v0_1 as prep                   # noqa: E402
import wp2_m3_smoke_runner_v0_1 as smoke                 # noqa: E402
import wp2_m3_reconstruction_gates_v0_1 as recon_gates   # noqa: E402

STREAM_SCHEMA = "adapted-m3-actual-null-stream-receipt-v0.2"
NORMALIZATION_SCHEMA = "adapted-m3-actual-null-vsite-normalization-v0.1"
TEMPLATE_NORMALIZATION_SCHEMA = "adapted-m3-null-insert-template-normalization-v0.1"
STATUS_CANDIDATE = "ACTUAL_NULL_STREAM_MECHANICS_CANDIDATE"
STATUS_PASS = "M3_COMMON_NULL_PASS"
STATUS_NOT_ESTIMABLE = "TOPOLOGY_NOT_ESTIMABLE_PRODUCTION_STOP"
_CANON = tuple(sorted(contract.SEQUENCES))
_SAMPLES = nullv.SAMPLES_PER_SEQUENCE          # 1000
_N_BOXES = nullv.N_BOXES                       # 6
_N_MOLECULES = nullv.N_MOLECULES               # 1200
AUDIT_SAMPLE_ORDINALS = (0,)                   # the pre-declared audit sample; failures are also retained
OUTCOME_MANIFEST_RELNAME = "actual_null_outcome_manifest.jsonl"
_SUMMARY_KEYS = ("sequence", "ordinal", "seed", "box_replicate", "box_row_digest",
                 "placed", "primary", "backup", "normalization_digest", "item_digest")
_TOPOLOGY_KEYS = frozenset({"bonded_edges", "bonded_graph", "row_ordinals", "virtual_sites"})
_NORMALIZATION_ASSET_KEYS = frozenset({"registry_json_sha256", "native_itp_sha256", "cg_mono_sha256",
                                       "normalizer_source_sha256"})
_NORMALIZATION_BINDING_KEYS = frozenset({"sequence", "n_molecules", "beads_per_molecule",
                                         "virtual_sites_per_molecule", "topology_digest"}) \
                              | _NORMALIZATION_ASSET_KEYS
_NORMALIZATION_KEYS = frozenset({"schema", "sequence", "box_nm", "n_molecules", "beads_per_molecule",
                                 "virtual_sites_per_molecule", "normalized_virtual_sites",
                                 "raw_coordinate_digest", "normalized_coordinate_digest",
                                 "coordinates_persisted", "binding", "binding_digest",
                                 "template_normalization_digest", "normalization_digest"})
_TEMPLATE_NORMALIZATION_KEYS = frozenset({
    "schema", "sequence", "canonical_work_box_nm", "beads_per_molecule", "virtual_sites_per_molecule",
    "normalized_virtual_sites", "raw_coordinate_digest", "positioned_coordinate_digest",
    "normalized_coordinate_digest", "raw_asset_rewritten", "temporary_file_materialized",
    "binding", "binding_digest", "template_normalization_digest"})
_NORMALIZER_SHA_CACHE = None


class ActualNullStreamError(Exception):
    """Fail-closed refusal in the actual-null streaming runner."""


def _require(cond, err):
    if not cond:
        raise ActualNullStreamError(err)


def _delegate(fn, *a, **k):
    try:
        return fn(*a, **k)
    except (contract.ExecutionContractError, nullv.NullVerifierError, final.FinalEvaluatorError,
            prep.PrepRunnerError, smoke.SmokeRunnerError) as exc:
        raise ActualNullStreamError(str(exc)) from exc


def _verify_prep_receipt(receipt, half):
    """A prep receipt is admissible only with the half-specific formal status, a recomputed self-digest, a
    physically produced box ledger, and no scientific value read."""
    expected_status = prep.STATUS_BY_HALF[half]
    _require(isinstance(receipt, dict) and receipt.get("schema") == prep.PREP_RECEIPT_SCHEMA,
             "prep_receipt_schema_ne:%s" % half)
    _require(receipt.get("status") == expected_status, "prep_receipt_status_ne:%s:%s" % (half, receipt.get("status")))
    _require(receipt.get("half") == half, "prep_receipt_half_ne:%s" % half)
    _require(receipt.get("source_authenticated") is True, "prep_receipt_not_authenticated:%s" % half)
    _require(receipt.get("reads_scientific_value") is False, "prep_receipt_reads_science:%s" % half)
    recomputed = contract.digest({k: v for k, v in receipt.items() if k != "prep_receipt_digest"})
    _require(recomputed == receipt.get("prep_receipt_digest"), "prep_receipt_digest_ne:%s" % half)
    ledger = receipt.get("actual_box_manifest_114")
    _require(isinstance(ledger, list) and len(ledger) == contract.RUNS_PER_ARM,
             "prep_box_ledger_ne_114:%s" % half)
    return ledger


def merge_228_box_table(b1_receipt, b2_receipt):
    """MECHANICAL merge of the two canonical 114-row ledgers into the exact 228-row table, indexed by each
    sequence's OWN six replicate boxes. No caller may supply a box table."""
    _require(b1_receipt.get("stage2_source_closure_digest") == b2_receipt.get("stage2_source_closure_digest"),
             "prep_halves_stage2_closure_ne")
    _require(b1_receipt.get("stage2_attempt_id") == b2_receipt.get("stage2_attempt_id"),
             "prep_halves_stage2_attempt_ne")
    _require(b1_receipt.get("tier2_package_outer_digest") == b2_receipt.get("tier2_package_outer_digest"),
             "prep_halves_tier2_package_ne")
    rows = _verify_prep_receipt(b1_receipt, "B1") + _verify_prep_receipt(b2_receipt, "B2")
    _require(len(rows) == contract.TOTAL_RUNS, "merged_rows_ne_228:%d" % len(rows))
    table, seen = {}, set()
    for row in rows:
        rid = row["execution_run_id"]
        _require(rid not in seen, "merged_duplicate_run_id:%s" % rid)
        seen.add(rid)
        seq, rep = rid.rsplit("_", 1)
        _require(seq in _CANON and rep in contract.REPLICATES, "merged_identity_invalid:%s" % rid)
        box = row["box_nm"]
        _require(isinstance(box, list) and len(box) == 3 and all(v > 0 for v in box),
                 "merged_box_invalid:%s" % rid)
        table.setdefault(seq, {})[int(rep[1:])] = list(box)
    _require(set(table) == set(_CANON), "merged_sequences_ne_panel38")
    for seq in _CANON:
        _require(set(table[seq]) == set(range(1, _N_BOXES + 1)), "merged_replicates_ne_1_6:%s" % seq)
    return table


def build_box_manifest_228(box_table, b1_digest, b2_digest):
    """The canonical 228-row box manifest: one row per (sequence, replicate) carrying the ACTUAL box and its
    own row digest, bound to the two prep-receipt digests it was merged from."""
    rows = []
    for seq in _CANON:
        for rep in range(1, _N_BOXES + 1):
            box = box_table[seq][rep]
            row = {"sequence": seq, "replicate": "s%d" % rep, "box_nm": list(box)}
            row["box_row_digest"] = contract.digest(row)
            rows.append(row)
    _require(len(rows) == contract.TOTAL_RUNS, "box_manifest_rows_ne_228:%d" % len(rows))
    manifest = {"schema": "adapted-m3-actual-box-manifest-228-v0.1", "rows": rows,
                "b1_prep_receipt_digest": b1_digest, "b2_prep_receipt_digest": b2_digest}
    manifest["box_manifest_digest"] = contract.digest(manifest)
    index = {(r["sequence"], int(r["replicate"][1:])): r["box_row_digest"] for r in rows}
    return manifest, index


def stream_plan():
    """The FIXED order: sequence (canonical panel38) x ordinal 0..999, with the frozen seed and this
    sequence's own replicate box for every item. Yields plan items lazily -- 38,000 of them, never a list."""
    for seq in _CANON:
        for ordinal in range(_SAMPLES):
            yield {"sequence": seq, "ordinal": ordinal,
                   "seed": _delegate(nullv.derive_seed, seq, ordinal),
                   "box_replicate": _delegate(nullv.box_index_for_ordinal, ordinal)}


def _is_sha(value):
    return isinstance(value, str) and len(value) == 64 and all(c in "0123456789abcdef" for c in value)


def _normalizer_source_sha256():
    """Digest once the exact reconstruction-gates bytes whose accepted funct-2 helper is executed.

    One stream validates 38,000 receipts.  Reopening the same immutable source file for every item would add
    38,000 filesystem reads without strengthening the authority boundary; the future common-null AUTH binds
    this one process-local digest before execution.
    """
    global _NORMALIZER_SHA_CACHE
    if _NORMALIZER_SHA_CACHE is None:
        with open(os.path.abspath(recon_gates.__file__), "rb") as fh:
            _NORMALIZER_SHA_CACHE = hashlib.sha256(fh.read()).hexdigest()
    return _NORMALIZER_SHA_CACHE


def _validate_topology_and_assets(sequence, topology, asset_binding):
    _require(isinstance(sequence, str) and sequence in _CANON, "normalization_sequence_invalid")
    _require(isinstance(topology, dict) and frozenset(topology) == _TOPOLOGY_KEYS,
             "normalization_topology_keys_ne")
    _require(isinstance(asset_binding, dict) and frozenset(asset_binding) == _NORMALIZATION_ASSET_KEYS,
             "normalization_asset_binding_keys_ne")
    for key in _NORMALIZATION_ASSET_KEYS:
        _require(_is_sha(asset_binding[key]), "normalization_asset_sha_invalid:%s" % key)
    _require(asset_binding["normalizer_source_sha256"] == _normalizer_source_sha256(),
             "normalizer_source_sha_ne_executing_bytes")
    rows, graph, sites = topology["row_ordinals"], topology["bonded_graph"], topology["virtual_sites"]
    _require(isinstance(rows, list) and rows == list(range(1, len(rows) + 1)) and rows,
             "normalization_row_ordinals_ne_1_to_n")
    return rows, graph, sites


def _canonicalize_dependent_sites_half_open(coords, virtual_sites, box_nm):
    """Canonicalize only dependent sites at the floating-point half-open seam.

    A funct-2 target infinitesimally below zero can produce the exact upper box
    bound after floating-point modulo.  The upper bound and either signed zero
    represent the same periodic point, but the reconstruction contract requires
    the canonical half-open interval ``[0, L)``.  Physical particles are never
    changed here.
    """
    out = [[float(value) for value in row] for row in coords]
    site_indices = {row["site"] for row in virtual_sites or []}
    for site in sorted(site_indices):
        for axis in range(3):
            value = out[site][axis] % box_nm[axis]
            if value == box_nm[axis] or value == 0.0:
                value = 0.0
            _require(0.0 <= value < box_nm[axis],
                     "dependent_site_wrap_not_in_half_open_box")
            out[site][axis] = value
    _require(all(out[index] == [float(value) for value in coords[index]]
                 for index in range(len(out)) if index not in site_indices),
             "dependent_site_wrap_changed_physical_particle")
    return out


def _prepare_normalized_insert_template(sequence, raw_template_coords, topology, asset_binding):
    """Prepare the in-memory coordinate payload that a future fixed generator must serialize as ``-ci``.

    The manifest-bound ``cg_mono`` bytes remain immutable.  Its one-molecule coordinates (decoded in nm) are
    translated into a mechanically derived canonical work box without changing internal geometry, then function-2 sites are
    derived from the authenticated topology.  This mechanics layer binds canonical coordinate digests only;
    exact temporary-PDB bytes, O_EXCL materialization and the ``gmx insert-molecules`` transcript remain a
    common-null AUTH/cluster-final-bind responsibility.
    """
    rows, graph, sites = _validate_topology_and_assets(sequence, topology, asset_binding)
    _require(isinstance(raw_template_coords, list) and len(raw_template_coords) == len(rows),
             "template_coordinate_count_ne_beads")
    try:
        raw = [[float(x), float(y), float(z)] for x, y, z in raw_template_coords]
    except (TypeError, ValueError) as exc:
        raise ActualNullStreamError("template_coordinate_shape_or_value_invalid") from exc
    # Raw martinize2 coordinates need not already be wrapped.  Translate each axis so min=1 nm and derive
    # L=2*span+2 nm.  Thus every internal coordinate difference is strictly below L/2, mechanically avoiding
    # a half-box ambiguity. This produces ONE template per sequence, independent of the six target boxes;
    # rigid translation changes no pair geometry used by insert.
    lo = [min(x[a] for x in raw) for a in range(3)]
    hi = [max(x[a] for x in raw) for a in range(3)]
    span = [hi[a] - lo[a] for a in range(3)]
    box = [2.0 * span[a] + 2.0 for a in range(3)]
    shift = [1.0 - lo[a] for a in range(3)]
    positioned = [[xyz[a] + shift[a] for a in range(3)] for xyz in raw]
    try:
        normalized_work = recon_gates.normalize_virtual_site_wrapped_coords(
            positioned, graph, box, rows, sites)
        normalized_work = _canonicalize_dependent_sites_half_open(
            normalized_work, sites, box)
        reconstruction = recon_gates.mic_reconstruct(normalized_work, graph, box, rows, sites)
    except recon_gates.ReconstructionGateError as exc:
        raise ActualNullStreamError("insert_template_vsite_normalization_failed:%s" % exc) from exc
    # Undo the helper-only centering before returning the insertion geometry.  Physical rows retain their raw
    # numeric coordinates exactly; only dependent-site rows may change.  A no-site sequence is therefore an
    # exact coordinate-digest no-op rather than a gratuitously translated template.
    normalized = [[xyz[a] - shift[a] for a in range(3)] for xyz in normalized_work]
    site_indices = {v["site"] for v in sites}
    for i in range(len(raw)):
        if i not in site_indices:
            normalized[i] = list(raw[i])
    _require(all(normalized[i] == raw[i] for i in range(len(raw)) if i not in site_indices),
             "template_physical_coordinate_changed")

    binding = {"sequence": sequence, "n_molecules": 1, "beads_per_molecule": len(rows),
               "virtual_sites_per_molecule": len(sites), "topology_digest": contract.digest(topology),
               **asset_binding}
    receipt = {"schema": TEMPLATE_NORMALIZATION_SCHEMA, "sequence": sequence,
               "canonical_work_box_nm": box,
               "beads_per_molecule": len(rows), "virtual_sites_per_molecule": len(sites),
               "normalized_virtual_sites": len(sites), "raw_coordinate_digest": contract.digest(raw),
               "positioned_coordinate_digest": contract.digest(positioned),
               "normalized_coordinate_digest": contract.digest(normalized),
               "raw_asset_rewritten": False, "temporary_file_materialized": False,
               "binding": binding, "binding_digest": contract.digest(binding)}
    receipt["template_normalization_digest"] = contract.digest(receipt)
    _require(frozenset(receipt) == _TEMPLATE_NORMALIZATION_KEYS,
             "template_normalization_receipt_keys_internal")
    return {"normalized_template_coords": normalized, "normalization": receipt,
            "virtual_site_residual_max_nm": float(reconstruction["virtual_site_residual_max_nm"])}


def _validate_template_normalization(sequence, topology, asset_binding, normalization):
    _require(isinstance(normalization, dict) and frozenset(normalization) == _TEMPLATE_NORMALIZATION_KEYS,
             "template_normalization_receipt_keys_ne")
    _require(normalization["schema"] == TEMPLATE_NORMALIZATION_SCHEMA,
             "template_normalization_schema_ne")
    _require(normalization["sequence"] == sequence, "template_normalization_sequence_ne")
    work_box = normalization["canonical_work_box_nm"]
    _require(isinstance(work_box, list) and len(work_box) == 3
             and all(type(v) is float and v > 0.0 for v in work_box),
             "template_normalization_work_box_invalid")
    _require(normalization["raw_asset_rewritten"] is False, "template_raw_asset_rewritten")
    _require(normalization["temporary_file_materialized"] is False,
             "template_file_falsely_materialized_by_mechanics")
    binding = normalization["binding"]
    expected_binding = {"sequence": sequence, "n_molecules": 1,
                        "beads_per_molecule": len(topology["row_ordinals"]),
                        "virtual_sites_per_molecule": len(topology["virtual_sites"]),
                        "topology_digest": contract.digest(topology), **asset_binding}
    _require(binding == expected_binding, "template_normalization_binding_ne_inputs")
    _require(normalization["beads_per_molecule"] == expected_binding["beads_per_molecule"]
             and normalization["virtual_sites_per_molecule"] == expected_binding["virtual_sites_per_molecule"]
             and normalization["normalized_virtual_sites"] == expected_binding["virtual_sites_per_molecule"],
             "template_normalization_counts_ne_inputs")
    for key in ("raw_coordinate_digest", "positioned_coordinate_digest", "normalized_coordinate_digest",
                "binding_digest", "template_normalization_digest"):
        _require(_is_sha(normalization[key]), "template_normalization_digest_invalid:%s" % key)
    _require(contract.digest(binding) == normalization["binding_digest"],
             "template_normalization_binding_digest_ne")
    body = {k: v for k, v in normalization.items() if k != "template_normalization_digest"}
    _require(contract.digest(body) == normalization["template_normalization_digest"],
             "template_normalization_digest_ne")
    return normalization


def _normalize_inserted_configuration(sequence, wrapped_coords, box_nm, topology, asset_binding,
                                      template_normalization_digest, n_molecules=_N_MOLECULES):
    """Normalize every inserted molecule's dependent sites in memory before any association reducer.

    ``gmx insert-molecules`` rigidly rotates/translates the manifest-bound ``cg_mono`` bytes.  Those build-stage
    bytes carry placeholder TRP/SC3 coordinates, so a static null has no force-evaluation step that would make
    funct-2 sites exact.  This helper consumes the Stage-2 topology and replaces only dependent-site coordinates
    in a new in-memory list.  The physical insert output and ``cg_mono`` asset are never rewritten.

    The returned ``frame`` has the exact input shape expected by the accepted graph ruler: all beads, including
    virtual sites, remain contact candidates; image offsets come from the same accepted reconstruction gates.
    """
    _require(type(n_molecules) is int and n_molecules == _N_MOLECULES,
             "normalization_n_molecules_ne_1200")
    _require(_is_sha(template_normalization_digest), "template_normalization_digest_invalid")
    rows, graph, sites = _validate_topology_and_assets(sequence, topology, asset_binding)
    n_beads = len(rows)
    _require(isinstance(wrapped_coords, list) and len(wrapped_coords) == n_molecules * n_beads,
             "inserted_coordinate_count_ne_1200_times_beads")

    # Canonicalize numeric representation once, so a no-virtual-site sequence is a digest-identical no-op.
    try:
        raw = [[float(x), float(y), float(z)] for x, y, z in wrapped_coords]
    except (TypeError, ValueError) as exc:
        raise ActualNullStreamError("inserted_coordinate_shape_or_value_invalid") from exc

    normalized, peptides, residual_max = [], {}, 0.0
    try:
        for molecule in range(n_molecules):
            lo, hi = molecule * n_beads, (molecule + 1) * n_beads
            block = raw[lo:hi]
            norm = recon_gates.normalize_virtual_site_wrapped_coords(block, graph, box_nm, rows, sites)
            norm = _canonicalize_dependent_sites_half_open(norm, sites, box_nm)
            reconstruction = recon_gates.mic_reconstruct(norm, graph, box_nm, rows, sites)
            residual_max = max(residual_max, float(reconstruction["virtual_site_residual_max_nm"]))
            normalized.extend(norm)
            peptides["%s-null-%04d" % (sequence, molecule)] = {
                "coords": norm, "image_offsets": reconstruction["image_offsets"]}
    except recon_gates.ReconstructionGateError as exc:
        raise ActualNullStreamError("inserted_vsite_normalization_failed:%s" % exc) from exc

    n_sites = len(sites)
    binding = {"sequence": sequence, "n_molecules": n_molecules, "beads_per_molecule": n_beads,
               "virtual_sites_per_molecule": n_sites, "topology_digest": contract.digest(topology),
               **asset_binding}
    _require(frozenset(binding) == _NORMALIZATION_BINDING_KEYS, "normalization_binding_keys_internal")
    binding_digest = contract.digest(binding)
    receipt = {"schema": NORMALIZATION_SCHEMA, "sequence": sequence,
               "box_nm": [float(v) for v in box_nm], "n_molecules": n_molecules,
               "beads_per_molecule": n_beads, "virtual_sites_per_molecule": n_sites,
               "normalized_virtual_sites": n_molecules * n_sites,
               "raw_coordinate_digest": contract.digest(raw),
               "normalized_coordinate_digest": contract.digest(normalized),
               "coordinates_persisted": False, "binding": binding, "binding_digest": binding_digest,
               "template_normalization_digest": template_normalization_digest}
    receipt["normalization_digest"] = contract.digest(receipt)
    _require(frozenset(receipt) == _NORMALIZATION_KEYS, "normalization_receipt_keys_internal")
    frame = {"box": [float(v) for v in box_nm],
             "reconstruction_source_sha256": asset_binding["normalizer_source_sha256"],
             "peptides": peptides}
    return {"normalized_coords": normalized, "frame": frame, "normalization": receipt,
            "virtual_site_residual_max_nm": residual_max}


def _reduce_inserted_configuration(sequence, wrapped_coords, box_nm, topology, asset_binding,
                                   template_normalization, association_reducer):
    """PRIVATE mechanics seam: normalization is completed before the fixed association reducer is called."""
    _require(callable(association_reducer), "association_reducer_not_callable")
    _validate_topology_and_assets(sequence, topology, asset_binding)
    template = _validate_template_normalization(
        sequence, topology, asset_binding, template_normalization)
    prepared = _normalize_inserted_configuration(
        sequence, wrapped_coords, box_nm, topology, asset_binding,
        template["template_normalization_digest"])
    outcome = association_reducer(prepared["frame"])
    _require(isinstance(outcome, dict), "association_reducer_outcome_not_dict")
    return {**outcome, "normalization": prepared["normalization"]}


def _validate_normalization(item, box_nm, normalization):
    _require(isinstance(normalization, dict) and frozenset(normalization) == _NORMALIZATION_KEYS,
             "normalization_receipt_keys_ne")
    _require(normalization["schema"] == NORMALIZATION_SCHEMA, "normalization_schema_ne")
    _require(normalization["sequence"] == item["sequence"], "normalization_sequence_ne_item")
    _require(normalization["box_nm"] == [float(v) for v in box_nm], "normalization_box_ne_item")
    _require(normalization["n_molecules"] == _N_MOLECULES, "normalization_n_molecules_ne_1200")
    _require(type(normalization["beads_per_molecule"]) is int and normalization["beads_per_molecule"] > 0,
             "normalization_beads_per_molecule_invalid")
    _require(type(normalization["virtual_sites_per_molecule"]) is int
             and normalization["virtual_sites_per_molecule"] >= 0,
             "normalization_virtual_sites_per_molecule_invalid")
    _require(normalization["normalized_virtual_sites"] ==
             _N_MOLECULES * normalization["virtual_sites_per_molecule"],
             "normalization_site_count_ne_1200_times_per_molecule")
    _require(normalization["coordinates_persisted"] is False, "normalized_coordinates_persisted")
    for key in ("raw_coordinate_digest", "normalized_coordinate_digest", "binding_digest",
                "template_normalization_digest", "normalization_digest"):
        _require(_is_sha(normalization[key]), "normalization_digest_invalid:%s" % key)
    binding = normalization["binding"]
    _require(isinstance(binding, dict) and frozenset(binding) == _NORMALIZATION_BINDING_KEYS,
             "normalization_binding_keys_ne")
    _require(binding["sequence"] == item["sequence"]
             and binding["n_molecules"] == normalization["n_molecules"]
             and binding["beads_per_molecule"] == normalization["beads_per_molecule"]
             and binding["virtual_sites_per_molecule"] == normalization["virtual_sites_per_molecule"],
             "normalization_binding_values_ne_receipt")
    for key in _NORMALIZATION_ASSET_KEYS | {"topology_digest"}:
        _require(_is_sha(binding[key]), "normalization_binding_sha_invalid:%s" % key)
    _require(binding["normalizer_source_sha256"] == _normalizer_source_sha256(),
             "normalizer_source_sha_ne_executing_bytes")
    _require(contract.digest(binding) == normalization["binding_digest"], "normalization_binding_digest_ne")
    body = {k: v for k, v in normalization.items() if k != "normalization_digest"}
    _require(contract.digest(body) == normalization["normalization_digest"], "normalization_digest_ne")
    return normalization


def _summarize(item, outcome, box_row_digest, box_nm):
    """Reduce ONE generated configuration to its canonical summary row. The configuration itself is released
    here -- only failures and the pre-declared audit sample keep their full payload."""
    _require(isinstance(outcome, dict)
             and {"placed", "primary", "backup"} <= set(outcome), "outcome_keys_ne")
    _require(outcome["placed"] == _N_MOLECULES, "outcome_placed_ne_1200:%s/%d"
             % (item["sequence"], item["ordinal"]))
    for rk in ("primary", "backup"):
        blk = outcome[rk]
        _require(isinstance(blk, dict) and type(blk.get("p_assoc")) is int and blk["p_assoc"] in (0, 1)
                 and type(blk.get("largest_n")) is int and 0 <= blk["largest_n"] <= _N_MOLECULES,
                 "outcome_rule_block_bad:%s:%s" % (item["sequence"], rk))
    normalization = _validate_normalization(item, box_nm, outcome.get("normalization"))
    row = {"sequence": item["sequence"], "ordinal": item["ordinal"], "seed": item["seed"],
           "box_replicate": item["box_replicate"], "box_row_digest": box_row_digest,
           "placed": outcome["placed"], "primary": dict(outcome["primary"]),
           "backup": dict(outcome["backup"]),
           "normalization_digest": normalization["normalization_digest"]}
    row["item_digest"] = contract.digest(row)
    _require(tuple(row) == _SUMMARY_KEYS, "summary_row_keys_ne")
    return row


def _stream_core(*, b1_receipt, b2_receipt, generator, outcome_sink):
    """PRIVATE mechanics core (tests inject the generator + sink). Streams every item, PERSISTS a canonical
    38,000-row summary manifest (seed / box / result / digest), and hands the result to the ACCEPTED final
    evaluator with the REAL box-row digests."""
    _require(callable(generator) and callable(outcome_sink), "generator_or_sink_not_callable")
    box_table = merge_228_box_table(b1_receipt, b2_receipt)
    box_manifest, box_index = build_box_manifest_228(
        box_table, b1_receipt["prep_receipt_digest"], b2_receipt["prep_receipt_digest"])

    per_sequence = {s: {"samples": []} for s in _CANON}
    retained, produced, normalization_bindings, template_digests = [], 0, {}, {}
    running = hashlib.sha256()
    for item in stream_plan():
        seq = item["sequence"]
        box_nm = box_table[seq][item["box_replicate"]]                   # this sequence's OWN box
        box_row_digest = box_index[(seq, item["box_replicate"])]
        outcome = generator(item, box_nm)
        row = _summarize(item, outcome, box_row_digest, box_nm)
        binding = outcome["normalization"]["binding"]
        if seq in normalization_bindings:
            _require(binding == normalization_bindings[seq],
                     "normalization_binding_drift_within_sequence:%s" % seq)
        else:
            normalization_bindings[seq] = dict(binding)
        template_key = seq
        template_digest = outcome["normalization"]["template_normalization_digest"]
        if template_key in template_digests:
            _require(template_digest == template_digests[template_key],
                     "template_normalization_drift_within_sequence:%s" % template_key)
        else:
            template_digests[template_key] = template_digest
        outcome_sink(row)                                                # STREAMED to the manifest
        running.update(row["item_digest"].encode("utf-8"))
        per_sequence[seq]["samples"].append(row)
        produced += 1
        failed = outcome.get("failed") is True
        if failed or item["ordinal"] in AUDIT_SAMPLE_ORDINALS:
            retained.append({"sequence": seq, "ordinal": item["ordinal"],
                             "reason": "failure" if failed else "predeclared_audit_sample"})
        _require(not failed, "null_item_failed:%s/%d" % (seq, item["ordinal"]))
    _require(produced == len(_CANON) * _SAMPLES, "streamed_items_ne_38000:%d" % produced)
    _require(set(normalization_bindings) == set(_CANON), "normalization_bindings_ne_panel38")
    _require(set(template_digests) == set(_CANON), "template_normalization_digests_ne_panel38")
    outcome_manifest_digest = running.hexdigest()

    # the evaluator receives the REAL box-row digests -- never a `box_<SEQ>_s<N>` placeholder
    evaluator_box_input = {s: {r: box_index[(s, r)] for r in range(1, _N_BOXES + 1)} for s in _CANON}
    evaluation = _delegate(final.run_actual_null_final_evaluation, per_sequence, evaluator_box_input)
    # The ACCEPTED evaluator digests statistical OUTCOMES, which legitimately do not move when only the box
    # changes. So the stream binds the evaluator's INPUT here: the real box identities plus the per-item
    # outcome stream. A changed box therefore moves this digest (and the stream receipt) without touching
    # the evaluator's own contract.
    evaluation_input_digest = contract.digest({"box_input": evaluator_box_input,
                                               "outcome_manifest_digest": outcome_manifest_digest})
    dual_failed = evaluation["rule_selection"]["active_rule"] == "P_assoc_NO_GO"
    receipt = {"schema": STREAM_SCHEMA,
               "status": STATUS_NOT_ESTIMABLE if dual_failed else STATUS_CANDIDATE,
               "source_authenticated": False,
               "streamed_items": produced, "sequences": len(_CANON), "samples_per_sequence": _SAMPLES,
               "retained_payloads": retained, "full_coordinate_trees_persisted": 0,
               "b1_prep_receipt_digest": b1_receipt["prep_receipt_digest"],
               "b2_prep_receipt_digest": b2_receipt["prep_receipt_digest"],
               "box_manifest_digest": box_manifest["box_manifest_digest"],
               "outcome_manifest_digest": outcome_manifest_digest,
               "outcome_manifest_rows": produced,
               "evaluation_digest": evaluation["evaluation_digest"],
               "evaluation_input_digest": evaluation_input_digest,
               "virtual_site_normalization": {
                   "schema": NORMALIZATION_SCHEMA,
                   "timing": "after_insert_before_G_assoc",
                   "asset_bytes_rewritten": False,
                   "primary_backup_share_one_normalized_frame": True,
                   "template_is_normalized_before_insert": True,
                   "binding_by_sequence": {s: normalization_bindings[s] for s in _CANON},
                   "binding_digest_by_sequence": {
                       s: contract.digest(normalization_bindings[s]) for s in _CANON},
                   "template_normalization_digest_by_sequence": {
                       s: template_digests[s] for s in _CANON}},
               "analysis_graph_rule": evaluation["analysis_graph_rule"],
               "P_assoc_enabled": evaluation["P_assoc_enabled"],
               "lifecycle_topology": evaluation["lifecycle_topology"],
               "production": evaluation["production"],
               "reads_scientific_value": False}
    if dual_failed:      # a COMMON_NULL PASS can never be emitted on dual failure
        _require(receipt["lifecycle_topology"] == "NOT_ESTIMABLE" and receipt["production"] == "STOP",
                 "dual_failure_not_pinned")
        _require(receipt["status"] != STATUS_PASS, "dual_failure_emitted_pass")
    receipt["stream_receipt_digest"] = contract.digest(
        {k: v for k, v in receipt.items() if k != "stream_receipt_digest"})
    return {"receipt": receipt, "box_manifest": box_manifest}


class _FileOutcomeSink:
    """Streams each canonical summary row to a JSONL manifest -- one line per item, never a 38,000-row list
    held in memory, and never a coordinate tree."""

    def __init__(self, path):
        _require(not os.path.lexists(path), "outcome_manifest_path_pre_exists:%s" % path)
        self.path = path
        self._fh = open(path, "w", encoding="utf-8")
        self.rows = 0

    def __call__(self, row):
        self._fh.write(json.dumps(row, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                                  allow_nan=False) + "\n")
        self.rows += 1

    def close(self):
        self._fh.flush()
        os.fsync(self._fh.fileno())
        self._fh.close()
        with open(self.path, "rb") as fh:
            raw = fh.read()
        return {"relpath": os.path.basename(self.path), "size": len(raw),
                "sha256": hashlib.sha256(raw).hexdigest(), "rows": self.rows}


def _fixed_null_generator(item, box_nm):
    """The FIXED GROMACS generator (`gmx insert-molecules` under the frozen null contract). Inert until the
    launch entrypoint binds the real boundary under a common-null AUTH; it never silently succeeds."""
    raise ActualNullStreamError("null_generator_unbound_until_common_null_auth:%s/%d"
                                % (item["sequence"], item["ordinal"]))


def run_actual_null_stream(b1_prep_receipt_path, b2_prep_receipt_path):
    """PUBLIC entry -- STRICTLY the two preparation receipt paths. The 228-row box table is merged here from
    those receipts and the generator is FIXED; a caller can supply neither."""
    b1, _s1 = smoke._read_json(b1_prep_receipt_path)
    b2, _s2 = smoke._read_json(b2_prep_receipt_path)
    sink = _FileOutcomeSink(os.path.join(os.path.dirname(os.path.abspath(b1_prep_receipt_path)),
                                         OUTCOME_MANIFEST_RELNAME))
    try:
        out = _stream_core(b1_receipt=b1, b2_receipt=b2, generator=_fixed_null_generator,
                           outcome_sink=sink)
    finally:
        stat = sink.close()
    receipt = dict(out["receipt"])
    receipt.pop("stream_receipt_digest", None)
    _require(stat["rows"] == receipt["outcome_manifest_rows"], "outcome_manifest_rows_ne_streamed")
    receipt["outcome_manifest"] = stat                      # path / size / sha256 / rows
    receipt["stream_receipt_digest"] = contract.digest(receipt)
    return receipt
