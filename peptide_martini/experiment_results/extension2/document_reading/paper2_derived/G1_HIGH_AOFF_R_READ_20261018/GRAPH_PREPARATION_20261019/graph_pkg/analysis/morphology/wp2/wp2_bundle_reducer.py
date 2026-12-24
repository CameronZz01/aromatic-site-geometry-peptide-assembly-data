"""Reduce the shape marks to the five analysis cells."""
from __future__ import annotations

import hashlib
import json
import math
from collections import defaultdict

import wp2_bundle_functions as W
import wp2_reducer_functions as RF
from wp2_reducer_functions import WP2ReducerError
import gate1b_late_marks_reduce as FROZEN
import panel114_marks_reduce as MR

SCHEMA = "wp2-bundle-reducer-core-v0.3"
TOTAL_BLOCKS = 6
BLOCK_NS_PS = 50000
FIRST_MAIN_PS = 500
LAST_MAIN_PS = 299500

MAIN_CELLS = (
    ("main_F5_m3", "F5", 3, True, True),
    ("main_F5_m2", "F5", 2, False, False),
    ("main_F5_m4", "F5", 4, False, False),
    ("main_F10_m3", "F10", 3, False, False),
)
VOTING_CELL = "main_F5_m3"
CELL_IDS = ("main_F5_m3", "main_F5_m2", "main_F5_m4", "main_F10_m3", "late_jointF5_m3")

_REPEAT_FIELDS = ("icc_absolute_agreement", "icc_sequence_bootstrap_95ci",
                  "sequence_variance_component", "sequence_variance_bootstrap_95ci",
                  "estimable", "reason", "n_sequences", "n_run_summaries",
                  "n_bootstrap_valid", "classification")
_AGREEMENT_ECHO = ("comparison", "estimable", "direction_consistent", "n_common_sequences",
                   "spearman_rho", "centered_sign_consistency_fraction", "threshold_each")


def block_index_of(planned_time_ps):
    if isinstance(planned_time_ps, bool) or not isinstance(planned_time_ps, int):
        raise WP2ReducerError(f"planned_time_ps_not_int:{planned_time_ps!r}")
    if not (FIRST_MAIN_PS <= planned_time_ps <= LAST_MAIN_PS):
        raise WP2ReducerError(f"planned_time_ps_out_of_main:{planned_time_ps}")
    bi = (planned_time_ps - FIRST_MAIN_PS) // BLOCK_NS_PS
    if not (0 <= bi < TOTAL_BLOCKS):
        raise WP2ReducerError(f"block_index_out_of_range:{bi}")
    return bi


def run_support_from_rows(run_rows, dwell, required_blocks, representation=RF.MASS_WEIGHTED_REPR):
    blocks = defaultdict(list)  # block_index -> [kappa2 of eligible frames]
    for r in run_rows:
        if RF.frame_eligible(r, dwell, representation):
            blocks[block_index_of(r["planned_time_ps"])].append(r["relative_shape_anisotropy_kappa2"])
    qualified_blocks = sorted(b for b, ks in blocks.items() if ks)
    sup = W.run_support(len(qualified_blocks), required_blocks, total_blocks=TOTAL_BLOCKS)
    run_summary_val = None
    if sup["supported"]:
        block_values = [W.block_value(blocks[b]) for b in qualified_blocks]
        run_summary_val = W.run_summary(block_values)
    return {"n_qualified_blocks": len(qualified_blocks), "observed_blocks": sup["observed_blocks"],
            "required_blocks": sup["required_blocks"], "total_blocks": sup["total_blocks"],
            "supported": sup["supported"], "reason": sup["reason"], "run_summary": run_summary_val}


def cell_support(marks_by_run, roster, dwell, required_blocks):
    per_run, per_bundle = {}, {}
    n11 = n10 = n01 = n00 = 0
    endpoints = {}
    for seq in sorted(roster):
        arms = roster[seq]
        seq_supported = {}
        for arm in ("B1", "B2"):
            run_ids = arms[arm]
            runs_for_bundle = []
            for rid in run_ids:
                if rid not in marks_by_run:
                    raise WP2ReducerError(f"missing_run_in_marks:{rid}")
                rs = run_support_from_rows(marks_by_run[rid], dwell, required_blocks)
                per_run[rid] = {k: rs[k] for k in ("n_qualified_blocks", "observed_blocks", "required_blocks",
                                                   "total_blocks", "supported", "reason")}
                runs_for_bundle.append({"run_id": rid, "supported": rs["supported"], "summary": rs["run_summary"]})
            be = W.bundle_endpoint(runs_for_bundle, run_ids)
            per_bundle[f"{seq}:{arm}"] = {"supported": be["supported"], "endpoint": be["endpoint"],
                                          "n_qualified_runs": be["n_qualified_runs"], "reason": be.get("reason")}
            seq_supported[arm] = be["supported"]
            endpoints.setdefault(seq, {})[arm] = be["endpoint"]
        b1s, b2s = seq_supported["B1"], seq_supported["B2"]
        n11 += (b1s and b2s)
        n10 += (b1s and not b2s)
        n01 += (not b1s and b2s)
        n00 += (not b1s and not b2s)
    two_by_two = W.support_2x2(n11, n10, n01, n00, N=len(roster))
    return {"per_run": per_run, "per_bundle": per_bundle, "two_by_two": two_by_two,
            "n_common_support": n11, "_endpoints": endpoints}


def _public_support(support):
    return {k: support[k] for k in ("per_run", "per_bundle", "two_by_two", "n_common_support")}


def _project_repeat(assess):
    return {f: assess.get(f) for f in _REPEAT_FIELDS}


def _common_support_groups(endpoints):
    groups, ids = {}, []
    for seq in sorted(endpoints):
        b1, b2 = endpoints[seq].get("B1"), endpoints[seq].get("B2")
        if b1 is not None and b2 is not None:
            groups[seq] = [float(b1), float(b2)]
            ids.append(seq)
    return groups, ids


def cell_shape(endpoints):
    groups, common_ids = _common_support_groups(endpoints)
    raw = W.run_shape_repeatability(groups, arcsin=False)
    arc = W.run_shape_repeatability(groups, arcsin=True)
    est, rep = FROZEN.derive_repeatability_states(raw)
    return {**_project_repeat(raw), "arcsin": _project_repeat(arc),
            "raw_estimation_state": est, "raw_repeatability_state": rep,
            "n_common_support": len(common_ids), "_raw_scale_primary": raw}


def _strip_raw(shape):
    return {k: v for k, v in shape.items() if k != "_raw_scale_primary"}


def apply_representation(shape, agreement):
    if not isinstance(agreement, dict) or "estimable" not in agreement or "direction_consistent" not in agreement:
        raise WP2ReducerError("apply_representation_requires_frozen_agreement")
    raw = shape["_raw_scale_primary"]
    est, rep = shape["raw_estimation_state"], shape["raw_repeatability_state"]
    cs = W.conditional_shape(raw, agreement)
    if cs["raw_estimation_state"] != est or cs["raw_repeatability_state"] != rep:
        raise WP2ReducerError("conditional_shape_chain_disagrees_with_derive_repeatability_states")
    out = _strip_raw(shape)
    out["representation_state"] = cs["representation_state"]
    out["conditional_shape_bundle_state"] = cs["conditional_shape_bundle_state"]
    out["representation_agreement"] = {**{f: agreement.get(f) for f in _AGREEMENT_ECHO},
                                       "representation_basis": "INJECTED_TEST_NOT_FORMAL"}
    return out


def _deferred_representation(shape):
    out = _strip_raw(shape)
    out["representation_state"] = "pending_formal_common_support_recompute"
    out["conditional_shape_bundle_state"] = None
    out["representation_agreement"] = None
    return out


def build_cell(cell_id, dwell, required_blocks, votes, full_eight_state, marks_by_run, roster):
    support = cell_support(marks_by_run, roster, dwell, required_blocks)
    shape = cell_shape(support["_endpoints"])
    shape = _strip_raw(shape) if not full_eight_state else _deferred_representation(shape)
    return {"support": _public_support(support), "shape": shape, "votes": bool(votes)}


_SLOT_INDEX = {"B1": {r: i for i, r in enumerate(W.B1_RUNS)},
               "B2": {r: i for i, r in enumerate(W.B2_RUNS)}}


def run_support_map(marks_by_run, roster, dwell, required_blocks):
    out = {}
    for seq in sorted(roster):
        for arm in ("B1", "B2"):
            for rid in roster[seq][arm]:
                if rid not in marks_by_run:
                    raise WP2ReducerError(f"missing_run_in_marks:{rid}")
                out.setdefault(rid, run_support_from_rows(marks_by_run[rid], dwell, required_blocks))
    return out


def _subbundle_for(run_map, roster, seq, arm, slot_combo):
    ids = [roster[seq][arm][_SLOT_INDEX[arm][s]] for s in slot_combo]
    runs = [{"run_id": rid, "supported": run_map[rid]["supported"], "summary": run_map[rid]["run_summary"]}
            for rid in ids]
    return RF.subbundle_endpoint(runs, ids)


def _partition_support(run_map, roster, b1_combo, b2_combo):
    groups = {}
    n11 = n10 = n01 = n00 = 0
    for seq in sorted(roster):
        b1 = _subbundle_for(run_map, roster, seq, "B1", b1_combo)
        b2 = _subbundle_for(run_map, roster, seq, "B2", b2_combo)
        s1, s2 = b1["supported"], b2["supported"]
        if s1 and s2:
            groups[seq] = [b1["endpoint"], b2["endpoint"]]
        n11 += (s1 and s2); n10 += (s1 and not s2); n01 += (not s1 and s2); n00 += (not s1 and not s2)
    return groups, (n11, n10, n01, n00)


def _k_endpoints(run_map, roster, b1_combo, b2_combo):
    eps = {}
    for seq in sorted(roster):
        b1 = _subbundle_for(run_map, roster, seq, "B1", b1_combo)
        b2 = _subbundle_for(run_map, roster, seq, "B2", b2_combo)
        eps[seq] = {"B1": b1["endpoint"], "B2": b2["endpoint"]}
    return eps


def reliability_vs_k(marks_by_run, roster):
    run_map = run_support_map(marks_by_run, roster, "F5", 3)
    primary_support = cell_support(marks_by_run, roster, "F5", 3)
    primary_groups, _ = _common_support_groups(primary_support["_endpoints"])
    primary_repeat = _project_repeat(W.run_shape_repeatability(primary_groups, arcsin=False))
    primary_2x2 = primary_support["two_by_two"]
    N = len(roster)
    out = {}
    for k in (1, 2, 3):
        parts = W.partitions_cross_half(k)
        per_partition, icc_points, n_ne = [], [], 0
        for (b1_combo, b2_combo) in parts:
            groups, (n11, n10, n01, n00) = _partition_support(run_map, roster, b1_combo, b2_combo)
            repeat = _project_repeat(W.run_shape_repeatability(groups, arcsin=False))
            two_by_two = W.support_2x2(n11, n10, n01, n00, N=N)
            icc = repeat["icc_absolute_agreement"]
            estimable = repeat["estimable"] is True
            if estimable:
                icc_points.append(icc)
            else:
                n_ne += 1
            per_partition.append({
                "b1_slots": list(b1_combo), "b2_slots": list(b2_combo),
                "shape_icc_point": icc, "shape_icc_point_estimable": estimable,
                "icc_not_estimable_reason": repeat["reason"], "icc_classification": repeat["classification"],
                "two_by_two": two_by_two, "coverage": len(groups)})
        entry = {"partitions": len(parts), "per_partition": per_partition,
                 "icc_point_summary": W.layer_summary(icc_points, n_ne)}
        if k == 3:
            (b1_combo, b2_combo), = parts
            groups3, counts3 = _partition_support(run_map, roster, b1_combo, b2_combo)
            repeat3 = _project_repeat(W.run_shape_repeatability(groups3, arcsin=False))
            two_by_two3 = W.support_2x2(*counts3, N=N)
            endpoints3 = _k_endpoints(run_map, roster, b1_combo, b2_combo)
            equals_detail = {"repeat_fields": repeat3 == primary_repeat,
                             "support_2x2": two_by_two3 == primary_2x2,
                             "per_bundle_endpoints": endpoints3 == primary_support["_endpoints"]}
            if not all(equals_detail.values()):
                raise WP2ReducerError(f"k3_subbundle_not_equal_to_primary:{equals_detail}")
            entry.update({**repeat3, "two_by_two": two_by_two3, "per_bundle_endpoints": endpoints3,
                          "equals_primary": all(equals_detail.values()), "equals_primary_detail": equals_detail})
        out[f"k{k}"] = entry
    return out


_CURVE_FIELDS = ("n11", "n10", "n01", "n00", "d38_overall_flip", "d_ever_supported_flip",
                 "b1_support_rate", "b2_support_rate")


def curve_1_to_6(marks_by_run, roster):
    out = {}
    for m in (1, 2, 3, 4, 5, 6):
        sup = cell_support(marks_by_run, roster, "F5", m)
        t = sup["two_by_two"]
        out[f"m{m}"] = {**{k: t[k] for k in _CURVE_FIELDS}, "n_common_support": sup["n_common_support"]}
    return out


def _verdict_from_cell1(cell1):
    shape = cell1["shape"]
    final = shape.get("conditional_shape_bundle_state")
    basis = (shape.get("representation_agreement") or {}).get("representation_basis")
    eligible = ("pending_formal_representation" if final is None
                else "yes" if final == "strong_GO" else "no")
    return {"conditional_shape_bundle_state": final,
            "conditional_shape_bundle_eligible": eligible,
            "representation_basis": basis,
            "support_bundle_qualification": "report_only_not_adjudicated",
            "full_hurdle_bundle_eligible": "not_adjudicated", "task_eligible": 0}


def _canonicalize(v):
    if v is None or isinstance(v, bool) or isinstance(v, str):
        return v
    if isinstance(v, int):
        return v
    if isinstance(v, float):
        if not math.isfinite(v):
            raise WP2ReducerError(f"non_finite_float_in_digest:{v!r}")
        return float(v)
    if isinstance(v, dict):
        return {str(k): _canonicalize(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_canonicalize(x) for x in v]
    raise WP2ReducerError(f"non_serializable_type_in_digest:{type(v).__name__}")


def _digest(obj):
    payload = {k: v for k, v in obj.items() if k != "output_digest"}
    canon = json.dumps(_canonicalize(payload), sort_keys=True, separators=(",", ":"),
                       allow_nan=False, ensure_ascii=False)
    return hashlib.sha256(canon.encode("utf-8")).hexdigest()


def _direction_run_rows(marks_by_run, roster, ordered_ids, *, dwell="F5", required_blocks=3):
    rows = []
    for seq in ordered_ids:
        for arm in ("B1", "B2"):
            for rid in roster[seq][arm]:
                if rid not in marks_by_run:
                    raise WP2ReducerError(f"missing_run_in_marks:{rid}")
                for rep in (RF.MASS_WEIGHTED_REPR, RF.CENTROID_REPR):
                    rs = run_support_from_rows(marks_by_run[rid], dwell, required_blocks, representation=rep)
                    rows.append({
                        "layer": "main", "dwell_ps": MR.PRIMARY_DWELL_PS, "metric": MR.KAPPA2_METRIC,
                        "representation": rep, "run_measurement_eligible": rs["supported"],
                        "sequence": seq, "run": rid, "run_median_of_block_medians": rs["run_summary"],
                    })
    return rows


def compute_representation_agreement(marks_by_run, roster, ordered_ids, *, dwell="F5", required_blocks=3):
    seen = set()
    for seq in ordered_ids:
        for arm in ("B1", "B2"):
            for rid in roster[seq][arm]:
                if rid not in seen:
                    seen.add(rid)
                    RF.validate_marks_rows(marks_by_run[rid])
    rows = _direction_run_rows(marks_by_run, roster, ordered_ids, dwell=dwell, required_blocks=required_blocks)
    agreement = MR.assess_representation_direction(rows)
    measured_ids = sorted({str(s["sequence"]) for s in agreement.get("sequence_values", [])})
    return {"agreement": agreement,
            "requested_domain": list(ordered_ids),
            "measured_domain": measured_ids,
            "support_context": W.support_context("main", VOTING_CELL, measured_ids)}


def b1_positive_control_agreement(marks_by_run, run_to_sequence, *, dwell="F5", required_blocks=3):
    run_rows = []
    for run, rows in marks_by_run.items():
        seq = run_to_sequence[run]
        for rep in (RF.MASS_WEIGHTED_REPR, RF.CENTROID_REPR):
            rs = run_support_from_rows(rows, dwell, required_blocks, representation=rep)
            run_rows.append({"layer": "main", "dwell_ps": MR.PRIMARY_DWELL_PS, "metric": MR.KAPPA2_METRIC,
                             "representation": rep, "run_measurement_eligible": rs["supported"],
                             "sequence": seq, "run": run, "run_median_of_block_medians": rs["run_summary"]})
    return MR.assess_representation_direction(run_rows)


def _cell1_common_support_ids(core, roster):
    pb = core["per_cell"][VOTING_CELL]["support"]["per_bundle"]
    return [seq for seq in sorted(roster)
            if pb[f"{seq}:B1"]["supported"] and pb[f"{seq}:B2"]["supported"]]


def _roster_run_id_digest(roster):
    triples = sorted((str(seq), arm, str(rid))
                     for seq in roster for arm in ("B1", "B2") for rid in roster[seq][arm])
    canon = json.dumps(triples, separators=(",", ":"), ensure_ascii=False)
    return hashlib.sha256(canon.encode("utf-8")).hexdigest()


_REQUIRED_PROVENANCE = ("assessor_code_sha256", "b1_marks_root", "b2_marks_root",
                        "roster_run_id_digest", "core_input_roots")
_STR_PROVENANCE = ("assessor_code_sha256", "b1_marks_root", "b2_marks_root", "roster_run_id_digest")


def finalize_cell1_formal(core, marks_by_run_both_rep, roster, *, provenance):
    if not isinstance(provenance, dict):
        raise WP2ReducerError("formal_finalize_requires_provenance")
    bad = [k for k in _REQUIRED_PROVENANCE if not provenance.get(k)]
    bad += [k for k in _STR_PROVENANCE
            if not (isinstance(provenance.get(k), str) and provenance.get(k).strip())]
    if bad:
        raise WP2ReducerError(f"formal_provenance_missing_or_degenerate:{sorted(set(bad))}")
    actual_run_digest = _roster_run_id_digest(roster)
    if provenance["roster_run_id_digest"] != actual_run_digest:
        raise WP2ReducerError("roster_run_id_digest_mismatch_provenance_vs_roster")
    if core.get("roster_run_id_digest") != actual_run_digest:
        raise WP2ReducerError("roster_run_id_digest_mismatch_core_vs_roster")
    if provenance["core_input_roots"] != core.get("input_roots"):
        raise WP2ReducerError("core_input_roots_mismatch_provenance_vs_core")
    cell1 = core["per_cell"][VOTING_CELL]
    if cell1["shape"].get("conditional_shape_bundle_state") is not None:
        raise WP2ReducerError("cell1_already_adjudicated_refuse_to_overwrite")
    S = _cell1_common_support_ids(core, roster)
    rep = compute_representation_agreement(marks_by_run_both_rep, roster, S)
    repeatability_ctx = W.support_context("main", VOTING_CELL, S)
    try:
        W.assert_matching_support(repeatability_ctx, rep["support_context"])
    except W.Gate1bLateMarksReduceError as exc:
        raise WP2ReducerError(
            f"representation_domain_ne_icc_domain:measured={len(rep['measured_domain'])}_of_icc={len(S)}"
        ) from exc
    agreement = rep["agreement"]
    est_state = cell1["shape"]["raw_estimation_state"]
    rep_state = cell1["shape"]["raw_repeatability_state"]
    representation_state = FROZEN.derive_representation_state(rep_state, agreement)
    final = FROZEN.eight_state_final(est_state, rep_state, representation_state)
    if final not in W.CANONICAL_FINAL_STATES:
        raise WP2ReducerError(f"non_canonical_final:{final!r}")
    new_shape = dict(cell1["shape"])
    new_shape["representation_state"] = representation_state
    new_shape["conditional_shape_bundle_state"] = final
    new_shape["representation_agreement"] = {**{f: agreement.get(f) for f in _AGREEMENT_ECHO},
                                             "representation_basis": "formal_common_support_recompute"}
    new_core = {k: v for k, v in core.items() if k != "output_digest"}
    new_core["per_cell"] = {**core["per_cell"], VOTING_CELL: {**cell1, "shape": new_shape}}
    new_core["verdict"] = _verdict_from_cell1(new_core["per_cell"][VOTING_CELL])
    new_core["status"] = "formal_main_arm"
    new_core["representation_closure"] = {
        "ordered_common_sequence_ids": S,
        "measured_common_sequence_ids": rep["measured_domain"],
        "common_support_digest": repeatability_ctx["common_support_digest"],
        "support_context": rep["support_context"],
        "n_common_sequences": agreement.get("n_common_sequences"),
        "sequence_values": agreement.get("sequence_values"),
        "bound_identity": {
            "assessor_code_sha256": provenance["assessor_code_sha256"],
            "b1_marks_root": provenance["b1_marks_root"],
            "b2_marks_root": provenance["b2_marks_root"],
            "roster_run_id_digest": actual_run_digest,
            "core_input_roots": provenance["core_input_roots"],
            "cell1_common_support_digest": repeatability_ctx["common_support_digest"],
        },
    }
    new_core["output_digest"] = _digest(new_core)
    return new_core


def reduce_wp2_core(marks_by_run, roster, *, provenance=None, input_roots=None):
    for rows in marks_by_run.values():
        RF.validate_marks_rows(rows)
    per_cell = {}
    for (cell_id, dwell, req, votes, full) in MAIN_CELLS:
        per_cell[cell_id] = build_cell(cell_id, dwell, req, votes, full, marks_by_run, roster)
    core = {
        "schema": SCHEMA,
        "status": "core_main_arm_representation_deferred",
        "provenance": provenance,
        "input_roots": input_roots,
        "roster_run_id_digest": _roster_run_id_digest(roster),
        "per_cell": per_cell,
        "reliability_vs_k": reliability_vs_k(marks_by_run, roster),
        "curve_1_to_6": curve_1_to_6(marks_by_run, roster),
        "verdict": _verdict_from_cell1(per_cell[VOTING_CELL]),
        "late_arm": {"cell_id": "late_jointF5_m3", "status": "deferred_formal_io",
                     "note": "pure joint-F5 adapter + synthetic tests written separately; "
                             "formal late/centroid marks I/O (both representations) not closed"},
        "b1_positive_control": {"status": "deferred_formal_io"},
    }
    core["output_digest"] = _digest(core)
    return core
