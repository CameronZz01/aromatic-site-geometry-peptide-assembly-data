#!/usr/bin/env python3
"""Reduce the late-window shape marks: persistence, projection and ICC."""
from __future__ import annotations

import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gate1_analysis as G1
import association_contract as A
import panel114_marks_reduce as MR
from panel114_marks_reduce import (
    KAPPA2_METRIC, PRIMARY_REPRESENTATION, CENTROID_REPRESENTATION,
    PRIMARY_DWELL_PS, SENSITIVITY_DWELL_PS,
)

VALID_DWELLS = frozenset({PRIMARY_DWELL_PS, SENSITIVITY_DWELL_PS})
FROZEN_REPRESENTATIONS = frozenset({
    PRIMARY_REPRESENTATION, CENTROID_REPRESENTATION,
    "backbone_bead_cloud", "all_bead_cloud",
})

KAPPA2_LOW, KAPPA2_HIGH = 0.02, 0.98

_EST_KEY = {"estimable": "estimable",
            "not_estimable_due_to_support": "support",
            "not_estimable_degenerate_endpoint": "endpoint"}
CANONICAL_TRIPLES = {
    ("support", "not_applicable", "not_adjudicative"): "not_estimable_due_to_support",
    ("endpoint", "not_applicable", "not_adjudicative"): "not_estimable_degenerate_endpoint",
    ("estimable", "not_estimable_bootstrap", "not_adjudicative"): "not_estimable_bootstrap",
    ("estimable", "NO", "not_adjudicative"): "NO",
    ("estimable", "pilot", "not_adjudicative"): "pilot",
    ("estimable", "strong_GO", "representation_not_estimable"): "representation_not_estimable",
    ("estimable", "strong_GO", "representation_dependent"): "representation_dependent",
    ("estimable", "strong_GO", "pass"): "strong_GO",
}

LATE_LAYER = "extension"
EXPECTED_STEP_PS = 1000.0
TIME_TOLERANCE_PS = 0.5
N_BOOTSTRAP = 2000
RANDOM_SEED = 20260726
MAIN_ORIGIN_PS = 500
BLOCK_PS = 50_000
DRIFT_MIN_BLOCKS = 3  # >=3 eligible blocks per window
DRIFT_MIN_REPLICATES = 2  # >=2 common-eligible replicates per sequence
DRIFT_MIN_SEQUENCES = 3  # >=3 eligible sequences for the panel point-estimate + CI
VALID_STATES = {"D", "F", "P", "NA_technical"}


class Gate1bLateMarksReduceError(Exception):
    pass


def _ordered_state_seq(frames):
    seq = sorted(((float(f["planned_time_ps"]), str(f["state_raw"])) for f in frames),
                 key=lambda ts: ts[0])
    times = [t for t, _ in seq]
    if len(set(times)) != len(times):
        raise Gate1bLateMarksReduceError("duplicate_planned_time_in_state_history")
    for _, s in seq:
        if s not in VALID_STATES:
            raise Gate1bLateMarksReduceError(f"invalid_state_raw:{s!r}")
    return seq


def joint_persistent_f_times(main_frames, late_frames, dwell_ps):
    main_seq = _ordered_state_seq(main_frames)
    late_seq = _ordered_state_seq(late_frames)
    joint = main_seq + late_seq  # contiguous on the 1000 ps grid across 300 ns
    times = [t for t, _ in joint]
    states = [s for _, s in joint]
    if sorted(times) != times:
        raise Gate1bLateMarksReduceError("main_late_history_not_time_ordered")
    episodes = A.qualifying_state_episodes(
        times, states, target_state="F", dwell_ps=float(dwell_ps),
        expected_step_ps=EXPECTED_STEP_PS, time_tolerance_ps=TIME_TOLERANCE_PS,
    )
    persistent = set()
    for ep in episodes:
        for idx in range(int(ep["start_index"]), int(ep["end_index"]) + 1):
            persistent.add(times[idx])
    return persistent


def _project_row(row, persistent_f_times, representation):
    state_raw = str(row["state_raw"])
    if state_raw not in VALID_STATES:
        raise Gate1bLateMarksReduceError(f"invalid_state_raw:{state_raw!r}")
    rep = row["representations"][representation]
    persistent_f = bool(state_raw == "F" and float(row["planned_time_ps"]) in persistent_f_times)
    persistent_state = ("F" if persistent_f
                        else "P" if state_raw == "P"
                        else "D")  # D / NA_technical / non-persistent-F -> 'D'
    finite = bool(row["component_is_finite"])
    candidate = bool(persistent_f and finite)
    computable_mark = bool(rep["measurement_computable"])
    size_eligible = bool(row["component_size_eligible"])  # n_molecules >= 4
    computable = bool(rep["measurement_analysis_eligible"])
    measurement_eligible = bool(candidate and computable)
    if measurement_eligible:
        reason = None
    elif not computable_mark:
        reason = str(rep["measurement_reason_code"])
    elif not size_eligible:
        reason = "fewer_than_4_molecules"
    else:
        reason = "structural_no_support"
    kappa2 = rep.get(KAPPA2_METRIC)
    return {
        "run": str(row["run"]), "sequence": str(row["sequence"]),
        "replicate": str(row["replicate"]), "layer": str(row["layer"]),
        "frame_index": int(row["frame_index"]), "block_index": int(row["block_index"]),
        "persistent_state": persistent_state,
        "component_is_finite": finite,
        "is_largest_finite_component": finite,
        "measurement_eligible": measurement_eligible,
        "measurement_reason": reason,
        "kappa2_raw": (float(kappa2) if measurement_eligible else None),
    }


def project_primary_rows(late_rows, main_frames):
    by_run = {}
    for row in late_rows:
        by_run.setdefault(str(row["run"]), []).append(row)
    out = []
    for run, rows in by_run.items():
        if run not in main_frames:
            raise Gate1bLateMarksReduceError(f"missing_frozen_main_history:{run}")
        persistent_f5 = joint_persistent_f_times(main_frames[run], rows, PRIMARY_DWELL_PS)
        out.extend(_project_row(r, persistent_f5, PRIMARY_REPRESENTATION) for r in rows)
    return out


def reduce_primary(late_rows, main_frames):
    return reduce_repeatability(late_rows, main_frames,
                                dwell_ps=PRIMARY_DWELL_PS, representation=PRIMARY_REPRESENTATION)


def reduce_repeatability(late_rows, main_frames, *, dwell_ps=PRIMARY_DWELL_PS,
                         representation=PRIMARY_REPRESENTATION):
    if not isinstance(dwell_ps, int) or dwell_ps not in VALID_DWELLS:
        raise Gate1bLateMarksReduceError(f"invalid_dwell_ps:{dwell_ps!r} (strict int 5000/10000)")
    if representation not in FROZEN_REPRESENTATIONS:
        raise Gate1bLateMarksReduceError(f"invalid_representation:{representation!r}")
    by_run = {}
    for row in late_rows:
        by_run.setdefault(str(row["run"]), []).append(row)
    out = []
    for run, rows in by_run.items():
        if run not in main_frames:
            raise Gate1bLateMarksReduceError(f"missing_frozen_main_history:{run}")
        persistent = joint_persistent_f_times(main_frames[run], rows, dwell_ps)
        out.extend(_project_row(r, persistent, representation) for r in rows)
    return G1.analyze_kappa2_marks(
        out, layer=LATE_LAYER, n_bootstrap=N_BOOTSTRAP, random_seed=RANDOM_SEED,
        representation_direction_consistent=None,
    )


def boundary_diagnostics(sequence_kappa2_medians):
    vals = [float(v) for v in sequence_kappa2_medians if v is not None]
    n = len(vals)
    if n == 0:
        return {"n": 0, "low_boundary_fraction": None, "high_boundary_fraction": None,
                "combined_boundary_fraction": None, "iqr": None, "range": None,
                "reported_only_never_a_vote": True}
    a = np.asarray(vals, dtype=float)
    low = float(np.mean(a <= KAPPA2_LOW))
    high = float(np.mean(a >= KAPPA2_HIGH))
    q1 = float(np.quantile(a, 0.25, method="linear"))
    q3 = float(np.quantile(a, 0.75, method="linear"))
    return {"n": n, "low_boundary_fraction": low, "high_boundary_fraction": high,
            "combined_boundary_fraction": low + high, "iqr": q3 - q1,
            "range": float(a.max() - a.min()), "reported_only_never_a_vote": True}


def eight_state_final(raw_estimation_state, raw_repeatability_state, representation_state):
    est_key = _EST_KEY.get(str(raw_estimation_state))
    triple = (est_key, str(raw_repeatability_state), str(representation_state))
    if triple not in CANONICAL_TRIPLES:
        raise Gate1bLateMarksReduceError(f"STATE_MACHINE_CONTRACT_VIOLATION:{triple}")
    return CANONICAL_TRIPLES[triple]


def derive_repeatability_states(raw_scale_primary):
    cls = str(raw_scale_primary["classification"])
    n_seq = int(raw_scale_primary["n_sequences"])
    reason = raw_scale_primary.get("reason")
    if cls == "strong_go":
        return ("estimable", "strong_GO")
    if cls == "no_go":
        return ("estimable", "NO")
    if cls == "pilot":
        return ("estimable", "pilot")
    if cls == "not_estimable":
        if reason == "insufficient_valid_sequence_bootstrap_draws":
            return ("estimable", "not_estimable_bootstrap")
        if reason == "requires_at_least_3_sequences_with_at_least_2_replicates":
            if n_seq < 3:
                return ("not_estimable_due_to_support", "not_applicable")
            return ("not_estimable_degenerate_endpoint", "not_applicable")
        raise Gate1bLateMarksReduceError(f"unmapped_not_estimable_reason:{reason!r}")
    raise Gate1bLateMarksReduceError(f"unknown_repeatability_classification:{cls!r}")


def derive_representation_state(raw_repeatability_state, agreement):
    if raw_repeatability_state != "strong_GO":
        return "not_adjudicative"
    if not bool(agreement["estimable"]):
        return "representation_not_estimable"
    return "pass" if bool(agreement["direction_consistent"]) else "representation_dependent"


def _assess_extension_direction(run_rows):
    for r in run_rows:
        if str(r["layer"]) != "extension":
            raise Gate1bLateMarksReduceError(f"representation_wrapper_expects_extension:{r['layer']!r}")
    aliased = [{**r, "layer": "main"} for r in run_rows]
    result = MR.assess_representation_direction(aliased)
    return {**result, "source_layer": "extension", "layer_alias_for_frozen_kernel": True}


def _late_run_rows(analyze_result, representation):
    rows = []
    for rs in analyze_result["run_summaries"]:
        rows.append({
            "layer": "extension", "dwell_ps": PRIMARY_DWELL_PS, "metric": KAPPA2_METRIC,
            "representation": representation,
            "run_measurement_eligible": bool(rs["repeatability_eligible"]),
            "sequence": str(rs["sequence"]), "run": str(rs["run"]),
            "run_median_of_block_medians": rs.get("kappa2_raw_run_median"),
        })
    return rows


def representation_agreement(late_rows, main_frames):
    mass = reduce_repeatability(late_rows, main_frames,
                                dwell_ps=PRIMARY_DWELL_PS, representation=PRIMARY_REPRESENTATION)
    centroid = reduce_repeatability(late_rows, main_frames,
                                    dwell_ps=PRIMARY_DWELL_PS, representation=CENTROID_REPRESENTATION)
    run_rows = (_late_run_rows(mass, PRIMARY_REPRESENTATION)
                + _late_run_rows(centroid, CENTROID_REPRESENTATION))
    return _assess_extension_direction(run_rows)


def failure_funnel(analyze_result):
    mc = analyze_result["measurement_computability"]
    rl = analyze_result["repeatability_layer"]
    est, rep = derive_repeatability_states(rl["raw_scale_primary"])
    return {
        "frame_level": {
            "n_frame_rows": mc["n_frame_rows"],
            "n_measurement_eligible_frames": mc["n_measurement_eligible_frames"],
            "ineligible_reason_counts": dict(mc["measurement_ineligible_reason_counts"]),
            "structural_absence_is_not_measurement_failure":
                mc["structural_absence_is_not_measurement_failure"],
        },
        "aggregate": {
            "supported_sequences": rl["supported_sequences"],
            "unsupported_sequences": rl["unsupported_sequences"],
            "raw_estimation_state": est,
            "raw_repeatability_state": rep,
        },
        "corruption": "handled upstream as fail-hard STOP; never a science row",
    }


def _project_main_row(row, persistent_f_times):
    state_raw = str(row["state_raw"])
    if state_raw not in VALID_STATES:
        raise Gate1bLateMarksReduceError(f"invalid_state_raw:{state_raw!r}")
    planned = int(row["planned_time_ps"])
    persistent_f = bool(state_raw == "F" and float(planned) in persistent_f_times)
    persistent_state = "F" if persistent_f else "P" if state_raw == "P" else "D"
    finite = bool(row["largest_component_is_finite"])
    candidate = bool(persistent_f and finite)
    computable = bool(row["measurement_analysis_eligible"])
    measurement_eligible = bool(candidate and computable)
    kappa2 = row.get(KAPPA2_METRIC)
    return {
        "run": str(row["run"]), "sequence": str(row["sequence"]),
        "replicate": str(row["replicate"]), "layer": "main",
        "frame_index": int(row["frame_index"]),
        "block_index": (planned - MAIN_ORIGIN_PS) // BLOCK_PS,
        "persistent_state": persistent_state, "component_is_finite": finite,
        "is_largest_finite_component": finite, "measurement_eligible": measurement_eligible,
        "measurement_reason": None,
        "kappa2_raw": (float(kappa2) if measurement_eligible else None),
    }


def _eligible_block_medians_by_run(analyze_result):
    """{run: [eligible block medians]} from an analyze result's block_summaries."""
    by_run = defaultdict(list)
    for b in analyze_result["block_summaries"]:
        if b["measurement_status"] == "eligible":
            by_run[str(b["run"])].append(float(b["kappa2_raw_block_median"]))
    return by_run


def _joint_main_analyze(main_primary_rows, main_frames, late_by_run):
    by_run = defaultdict(list)
    for r in main_primary_rows:
        by_run[str(r["run"])].append(r)
    out = []
    for run, rows in by_run.items():
        if run not in main_frames:
            raise Gate1bLateMarksReduceError(f"missing_frozen_main_history:{run}")
        persistent = joint_persistent_f_times(main_frames[run], late_by_run.get(run, []),
                                               PRIMARY_DWELL_PS)
        out.extend(_project_main_row(r, persistent) for r in rows)
    return G1.analyze_kappa2_marks(out, layer="main", n_bootstrap=N_BOOTSTRAP,
                                   random_seed=RANDOM_SEED,
                                   representation_direction_consistent=None)


def common_support_drift(late_rows, frozen_main, run_set_runs):
    runs = set(str(r) for r in run_set_runs)
    late = [r for r in late_rows if str(r["run"]) in runs]
    main_primary = [r for r in frozen_main.primary_rows if str(r["run"]) in runs]
    main_frames = {k: v for k, v in frozen_main.state_history_by_run.items() if k in runs}
    late_by_run = defaultdict(list)
    for r in late:
        late_by_run[str(r["run"])].append(r)

    run_seq_rep = {}
    for r in main_primary + late:
        run, sr = str(r["run"]), (str(r["sequence"]), str(r["replicate"]))
        if run in run_seq_rep and run_seq_rep[run] != sr:
            raise Gate1bLateMarksReduceError(f"drift_run_maps_multiple_seq_rep:{run}")
        run_seq_rep[run] = sr

    late_blocks = _eligible_block_medians_by_run(
        reduce_repeatability(late, main_frames, dwell_ps=PRIMARY_DWELL_PS,
                             representation=PRIMARY_REPRESENTATION))
    main_blocks = _eligible_block_medians_by_run(
        _joint_main_analyze(main_primary, main_frames, late_by_run))

    run_delta = {}
    for run in sorted(runs):
        lb, mb = late_blocks.get(run, []), main_blocks.get(run, [])
        if len(lb) >= DRIFT_MIN_BLOCKS and len(mb) >= DRIFT_MIN_BLOCKS:
            run_delta[run] = float(np.median(lb) - np.median(mb))

    seq_reps = defaultdict(dict)
    for run, delta in run_delta.items():
        seq, rep = run_seq_rep[run]
        if rep in seq_reps[seq]:
            raise Gate1bLateMarksReduceError(f"drift_duplicate_replicate:{seq}:{rep}")
        seq_reps[seq][rep] = delta
    seq_delta = {s: float(np.median(list(reps.values()))) for s, reps in seq_reps.items()
                 if len(reps) >= DRIFT_MIN_REPLICATES}

    if len(seq_delta) < DRIFT_MIN_SEQUENCES:
        return {"status": "not_estimable_due_to_support", "panel_delta_r": None, "ci95": None,
                "n_eligible_sequences": len(seq_delta), "per_sequence_delta_r": seq_delta,
                "reported_only_never_a_vote": True}
    arr = np.asarray([seq_delta[s] for s in sorted(seq_delta)], dtype=float)
    rng = np.random.default_rng(RANDOM_SEED)
    boot = np.array([float(np.mean(arr[rng.integers(0, arr.size, size=arr.size)]))
                     for _ in range(N_BOOTSTRAP)])
    if boot.size != N_BOOTSTRAP or not np.all(np.isfinite(boot)):  # all 2000 finite
        raise Gate1bLateMarksReduceError("drift_bootstrap_nonfinite")
    return {"status": "estimable", "panel_delta_r": float(np.mean(arr)),
            "ci95": [float(np.quantile(boot, 0.025, method="linear")),
                     float(np.quantile(boot, 0.975, method="linear"))],
            "n_eligible_sequences": len(seq_delta), "per_sequence_delta_r": seq_delta,
            "reported_only_never_a_vote": True}


def _run_set_state(late_rows, frozen_main, run_set_runs):
    runs = set(str(r) for r in run_set_runs)
    late = [r for r in late_rows if str(r["run"]) in runs]
    main_frames = {k: v for k, v in frozen_main.state_history_by_run.items() if k in runs}
    f5 = reduce_repeatability(late, main_frames, dwell_ps=PRIMARY_DWELL_PS,
                              representation=PRIMARY_REPRESENTATION)
    f10 = reduce_repeatability(late, main_frames, dwell_ps=SENSITIVITY_DWELL_PS,
                               representation=PRIMARY_REPRESENTATION)
    raw = f5["repeatability_layer"]["raw_scale_primary"]
    arcsin = f5["repeatability_layer"]["arcsin_sqrt_scale_sensitivity"]
    f10_raw = f10["repeatability_layer"]["raw_scale_primary"]
    est, rep = derive_repeatability_states(raw)
    agreement = representation_agreement(late, main_frames)
    rep_state = derive_representation_state(rep, agreement)
    final = eight_state_final(est, rep, rep_state)
    seq_k = [s["kappa2_raw_sequence_median"] for s in f5["sequence_summaries"]]
    return {
        "raw_estimation_state": est, "raw_repeatability_state": rep,
        "representation_state": rep_state, "final_state": final,
        "tuple": (est, rep, rep_state),
        "raw_kappa2_repeatability": {
            "classification": raw["classification"], "n_sequences": raw["n_sequences"],
            "icc_absolute_agreement": raw["icc_absolute_agreement"],
            "icc_sequence_bootstrap_95ci": raw["icc_sequence_bootstrap_95ci"],
            "sequence_variance_component": raw["sequence_variance_component"],
            "sequence_variance_bootstrap_95ci": raw["sequence_variance_bootstrap_95ci"],
            "n_bootstrap_valid": raw.get("n_bootstrap_valid"),
        },
        "arcsin_sqrt_scale_sensitivity": arcsin,
        "f10_dwell_sensitivity": {
            "classification": f10_raw["classification"],
            "icc_absolute_agreement": f10_raw["icc_absolute_agreement"],
            "icc_sequence_bootstrap_95ci": f10_raw["icc_sequence_bootstrap_95ci"],
        },
        "representation_agreement": agreement,
        "support_funnel": failure_funnel(f5),
        "boundary_diagnostics": boundary_diagnostics(seq_k),
        "_analyze_result": f5,
    }


LEGACY_SEQUENCES = frozenset({"FYI", "IYF", "KYF", "KYY"})
LEGACY_S1_REPLICATE = "s1"


def _frozen_run_identity(frozen_main):
    run_seq_rep = {}
    for r in frozen_main.primary_rows:
        run, sr = str(r["run"]), (str(r["sequence"]), str(r["replicate"]))
        if run in run_seq_rep and run_seq_rep[run] != sr:
            raise Gate1bLateMarksReduceError(f"run_maps_multiple_seq_rep:{run}")
        run_seq_rep[run] = sr
    return run_seq_rep


def reduce_gate1b(late_rows, frozen_main, *, require_production_identity=False):
    run_seq_rep = _frozen_run_identity(frozen_main)
    all_runs = set(run_seq_rep)
    if all_runs != set(frozen_main.state_history_by_run):
        raise Gate1bLateMarksReduceError("primary_rows_vs_state_history_run_mismatch")
    late_runs = {str(r["run"]) for r in late_rows}
    if all_runs != late_runs:
        raise Gate1bLateMarksReduceError(
            f"frozen_main_vs_late_run_coverage_mismatch:"
            f"{len(all_runs - late_runs)}_missing_{len(late_runs - all_runs)}_extra")
    for r in late_rows:
        run, sr = str(r["run"]), (str(r["sequence"]), str(r["replicate"]))
        if run_seq_rep.get(run) != sr:
            raise Gate1bLateMarksReduceError(
                f"late_row_identity_mismatch:{run}:{sr}!={run_seq_rep.get(run)}")
    legacy_s1 = {run for run, (s, rp) in run_seq_rep.items()
                 if s in LEGACY_SEQUENCES and rp == LEGACY_S1_REPLICATE}
    legacy_all = {run for run, (s, _) in run_seq_rep.items() if s in LEGACY_SEQUENCES}
    run_sets = {
        "primary_114run": sorted(all_runs),
        "sensitivity_110run": sorted(all_runs - legacy_s1),
        "sensitivity_34x3_balanced": sorted(all_runs - legacy_all),
    }
    if require_production_identity:
        present_seqs = {s for s, _ in run_seq_rep.values()}
        present_reps = {rp for _, rp in run_seq_rep.values()}
        if not (len(all_runs) == 114 and len(present_seqs) == 38
                and present_reps == {"s1", "s2", "s3"} and LEGACY_SEQUENCES <= present_seqs
                and len(legacy_s1) == 4 and len(legacy_all) == 12
                and len(run_sets["primary_114run"]) == 114
                and len(run_sets["sensitivity_110run"]) == 110
                and len(run_sets["sensitivity_34x3_balanced"]) == 102):
            raise Gate1bLateMarksReduceError(
                f"production_identity_violation:runs={len(all_runs)}_seqs={len(present_seqs)}"
                f"_legacy_s1={len(legacy_s1)}_legacy_all={len(legacy_all)}")

    per = {name: _run_set_state(late_rows, frozen_main, runs)
           for name, runs in run_sets.items()}
    primary = per["primary_114run"]
    discordant = {name: (tuple(per[name]["tuple"]) != tuple(primary["tuple"]))
                  for name in ("sensitivity_110run", "sensitivity_34x3_balanced")}
    return {
        "headline_run_set": "primary_114run",
        "run_set_sizes": {k: len(v) for k, v in run_sets.items()},
        "per_run_set": {name: {k: v for k, v in d.items() if not k.startswith("_")}
                        for name, d in per.items()},
        "repeatability_tuple_discordant": discordant,
        "blindness_sensitivity_discordant": any(discordant.values()),
        "drift": {name: common_support_drift(late_rows, frozen_main, runs)
                  for name, runs in run_sets.items()},
        "late_simulation_label_eligible": ("yes" if primary["final_state"] == "strong_GO"
                                           else "no"),
        "frozen_main_simulation_label_eligible": "no",
        "canonical_task_eligible": 0,
    }
