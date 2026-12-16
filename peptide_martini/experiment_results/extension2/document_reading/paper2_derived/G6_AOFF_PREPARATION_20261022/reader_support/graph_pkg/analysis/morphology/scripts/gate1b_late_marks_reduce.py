#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Gate 1b B+ — LATE-window MORPHOLOGY mark reduction (CORE slice: joint persistence +
projection + frozen ICC binding).

FROZEN pre-registration: GATE1B_LATE_MORPHOLOGY_SCIENCE_SPEC_v0.2.json
(science_payload_digest 7433cca4...). This module performs NO new statistics of its own:
it PROJECTS the extractor's late frame rows into the exact input schema of the frozen
gate1_analysis.analyze_kappa2_marks and calls it with layer='extension'. The block->run->
sequence median + sequence-bootstrap ICC(1,1) (n_bootstrap=2000, random_seed=20260726,
minimum_valid=ceil(0.80*2000)=1600) all live INSIDE that frozen analyzer.

The ONE thing the reducer computes itself here is the JOINT persistent-F flag: unlike the
frozen persistent_F_main_frozen (which qualifying_state_episodes computes per-LAYER, so an
episode restarts at the 300 ns boundary), persistent_F_joint concatenates the frozen main
state history (0-300 ns) with the late state history (300-600 ns) into ONE ordered sequence
and finds episodes over the join -- so an F episode straddling 300 ns is a single episode
(spec persistent_F_namespace_split; gate1b_drift_uses persistent_F_joint).

The projection mirrors panel114_marks_reduce._gate1_frame_rows VERBATIM:
  persistent_f  = (state_raw == 'F') and joint-persistent at this dwell
  persistent_state = 'F' if persistent_f else 'P' if state_raw=='P' else 'D'
  candidate     = persistent_f and component_is_finite
  measurement_eligible = candidate and computable       # computable = n>=4 AND per-rep computable
  kappa2_raw    = value iff measurement_eligible else None (never imputed)

The remaining spec wrappers (support funnel + 4-way taxonomy, layer-aware representation
agreement + F10 sensitivity, common-support drift delta_r over 3 run-sets, A+ boundary
diagnostics [report-only, never a vote], 8-state canonicity-first) are built in subsequent
slices on top of this core. Frozen-main state+kappa2 come from the SHA-bound
selected_frame_marks.parquet (primary-rep rows), injected here (bound in the HOLD manifest);
this module reads NO 110 blind late-mark values."""
from __future__ import annotations

import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gate1_analysis as G1                     # frozen analyze_kappa2_marks (ICC + bootstrap)
import association_contract as A                # qualifying_state_episodes
import panel114_marks_reduce as MR             # frozen assess_representation_direction
from panel114_marks_reduce import (             # frozen constants (never re-chosen)
    KAPPA2_METRIC, PRIMARY_REPRESENTATION, CENTROID_REPRESENTATION,
    PRIMARY_DWELL_PS, SENSITIVITY_DWELL_PS,
)

VALID_DWELLS = frozenset({PRIMARY_DWELL_PS, SENSITIVITY_DWELL_PS})       # 5000 / 10000 only
FROZEN_REPRESENTATIONS = frozenset({
    PRIMARY_REPRESENTATION, CENTROID_REPRESENTATION,
    "backbone_bead_cloud", "all_bead_cloud",
})

# A+ boundary near-endpoint thresholds (topology-arm precedent; DIAGNOSTIC ONLY, never a vote).
KAPPA2_LOW, KAPPA2_HIGH = 0.02, 0.98

# The 8 canonical (raw_estimation, raw_repeatability, representation) -> final state rows, from
# GATE1B_LATE_MORPHOLOGY_SCIENCE_SPEC_v0.2 eligibility_result_tree. Any other triple is a
# STATE_MACHINE_CONTRACT_VIOLATION (canonicity asserted BEFORE mapping).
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
MAIN_ORIGIN_PS = 500          # main window 0.5-299.5 ns block-0 origin (late origin is 300500)
BLOCK_PS = 50_000
DRIFT_MIN_BLOCKS = 3          # >=3 eligible blocks per window
DRIFT_MIN_REPLICATES = 2      # >=2 common-eligible replicates per sequence
DRIFT_MIN_SEQUENCES = 3       # >=3 eligible sequences for the panel point-estimate + CI
VALID_STATES = {"D", "F", "P", "NA_technical"}   # any other state_raw is corruption -> STOP


class Gate1bLateMarksReduceError(Exception):
    """A late-mark reduction that violates an estimand-correctness invariant -> STOP."""


def _ordered_state_seq(frames):
    """frames: iterable of dicts with planned_time_ps + state_raw -> [(time_ps, state)] sorted
    by time. state_raw stays RAW (D/F/P/NA_technical) so qualifying_state_episodes breaks an F
    episode on NA or a time gap exactly as the frozen contract does."""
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
    """Return the SET of planned_time_ps that are persistent-F over the JOINT (main+late)
    history at the given dwell -- NO restart at the 300 ns boundary. main_frames / late_frames
    are frame dicts (planned_time_ps + state_raw)."""
    main_seq = _ordered_state_seq(main_frames)
    late_seq = _ordered_state_seq(late_frames)
    joint = main_seq + late_seq                 # contiguous on the 1000 ps grid across 300 ns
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
    """Project ONE extractor late frame row onto the frozen analyze_kappa2_marks schema for
    the given representation. Mirrors panel114_marks_reduce._gate1_frame_rows exactly."""
    state_raw = str(row["state_raw"])
    if state_raw not in VALID_STATES:           # corrupt state must STOP, never silently -> 'D'
        raise Gate1bLateMarksReduceError(f"invalid_state_raw:{state_raw!r}")
    rep = row["representations"][representation]
    persistent_f = bool(state_raw == "F" and float(row["planned_time_ps"]) in persistent_f_times)
    persistent_state = ("F" if persistent_f
                        else "P" if state_raw == "P"
                        else "D")               # D / NA_technical / non-persistent-F -> 'D'
    finite = bool(row["component_is_finite"])
    candidate = bool(persistent_f and finite)
    computable_mark = bool(rep["measurement_computable"])     # the MARK is computable (per-rep)
    size_eligible = bool(row["component_size_eligible"])      # n_molecules >= 4
    # frozen "computable" == measurement_analysis_eligible == size AND mark-computable,
    # which is exactly the extractor's per-representation measurement_analysis_eligible.
    computable = bool(rep["measurement_analysis_eligible"])
    measurement_eligible = bool(candidate and computable)
    # reason priority inherited VERBATIM from _normalize_selected_row (L442-451) + _gate1_frame_rows:
    #   eligible -> None; mark noncomputable -> representation reason;
    #   computable but n<4 -> 'fewer_than_4_molecules';
    #   computable & n>=4 but not persistent-F-finite candidate -> 'structural_no_support'.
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
    """Project the extractor's late rows (one run OR a panel) onto the analyze_kappa2_marks
    PRIMARY-representation schema, using joint (main+late) F5 persistence per run. main_frames
    maps run -> list of frozen main frame dicts (planned_time_ps + state_raw)."""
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
    """Headline reduction (F5, mass-weighted). The frozen analyzer ALWAYS receives
    representation_direction_consistent=None: final eligibility is derived by the
    3-intermediate-state -> 8-state chain, NEVER injected by a caller."""
    return reduce_repeatability(late_rows, main_frames,
                                dwell_ps=PRIMARY_DWELL_PS, representation=PRIMARY_REPRESENTATION)


def reduce_repeatability(late_rows, main_frames, *, dwell_ps=PRIMARY_DWELL_PS,
                         representation=PRIMARY_REPRESENTATION):
    """Generalized reduction over a FROZEN dwell (F5=5000 / F10=10000) and a FROZEN
    representation, projecting with joint persistence at that dwell and driving the frozen
    analyzer. dwell/representation are validated fail-hard. The frozen analyzer ALWAYS receives
    representation_direction_consistent=None -- the representation verdict is computed separately
    by the same-batch late wrapper and feeds the 3-state -> 8-state chain, never the analyzer
    (so a caller cannot inject a repeatability-changing verdict). Stats LOCKED 2000/20260726."""
    if not isinstance(dwell_ps, int) or dwell_ps not in VALID_DWELLS:  # strict int; 5000.9 STOPs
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
        representation_direction_consistent=None,   # NEVER caller-injected
    )


def boundary_diagnostics(sequence_kappa2_medians):
    """A+ report-only boundary diagnostics on the eligible late SEQUENCE-level kappa2 medians.
    low (<=0.02) and high (>=0.98) fractions are reported SEPARATELY -- a combined fraction
    cannot separate a bimodal panel from one-sided compression, so it is display-only and is
    NEVER a vote on the repeatability verdict. IQR/range via numpy method='linear'."""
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
    """Canonicity-first (spec evaluation_order): assert the 3-tuple is one of the 8 canonical
    rows -> else STATE_MACHINE_CONTRACT_VIOLATION STOP; only THEN map to the final state. The
    priority mapping is never applied to a non-canonical triple (an off-table bug cannot be
    silently absorbed). task_eligible stays 0 regardless of the final state."""
    est_key = _EST_KEY.get(str(raw_estimation_state))
    triple = (est_key, str(raw_repeatability_state), str(representation_state))
    if triple not in CANONICAL_TRIPLES:
        raise Gate1bLateMarksReduceError(f"STATE_MACHINE_CONTRACT_VIOLATION:{triple}")
    return CANONICAL_TRIPLES[triple]


def derive_repeatability_states(raw_scale_primary):
    """Map the frozen assess_repeatability result -> (raw_estimation_state, raw_repeatability_state)
    using JOINT fields (reason + n_sequences), NOT reason alone: the frozen analyzer shares ONE
    reason ('requires_at_least_3_sequences_with_at_least_2_replicates') for both n_sequences<3
    (support) AND base-ICC-None (degenerate endpoint) -- gate1_analysis.py:43. Any unknown reason,
    classification, or field contradiction is a fail-hard STOP."""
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
    """representation_state: not_adjudicative unless raw_repeatability is strong_GO; then pass /
    representation_dependent / representation_not_estimable from the frozen agreement verdict."""
    if raw_repeatability_state != "strong_GO":
        return "not_adjudicative"
    if not bool(agreement["estimable"]):
        return "representation_not_estimable"
    return "pass" if bool(agreement["direction_consistent"]) else "representation_dependent"


def _assess_extension_direction(run_rows):
    """Thin adapter over the FULL frozen assess_representation_direction, whose layer filter is
    hardcoded to 'main'. It fail-hard confirms every input row is 'extension', then aliases ONLY
    the layer to 'main' for the frozen kernel (the algorithm is layer-agnostic), calls the whole
    frozen function (paired-run intersection / sequence median / centering / exact-tie exclusion /
    centered-sign are NOT reimplemented), and records the aliasing in the output."""
    for r in run_rows:
        if str(r["layer"]) != "extension":
            raise Gate1bLateMarksReduceError(f"representation_wrapper_expects_extension:{r['layer']!r}")
    aliased = [{**r, "layer": "main"} for r in run_rows]
    result = MR.assess_representation_direction(aliased)
    return {**result, "source_layer": "extension", "layer_alias_for_frozen_kernel": True}


def _late_run_rows(analyze_result, representation):
    """Build assess_representation_direction run_rows (layer='extension') from a late analyze
    result's run_summaries for one representation."""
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
    """Late-window mass-weighted vs equal-bead-centroid direction agreement (F5, raw kappa2),
    via the frozen kernel adapter. Returns the frozen verdict + aliasing provenance."""
    mass = reduce_repeatability(late_rows, main_frames,
                                dwell_ps=PRIMARY_DWELL_PS, representation=PRIMARY_REPRESENTATION)
    centroid = reduce_repeatability(late_rows, main_frames,
                                    dwell_ps=PRIMARY_DWELL_PS, representation=CENTROID_REPRESENTATION)
    run_rows = (_late_run_rows(mass, PRIMARY_REPRESENTATION)
                + _late_run_rows(centroid, CENTROID_REPRESENTATION))
    return _assess_extension_direction(run_rows)


def failure_funnel(analyze_result):
    """SURFACE (not re-derive) the frozen 4-layer failure/support stratification from an analyze
    result: corruption already STOPped upstream; NA_technical + structural reasons are frame-level
    (measurement_computability.measurement_ineligible_reason_counts); statistical not-estimable is
    the aggregate repeatability state. NOT a flat taxonomy field."""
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
    """Project a frozen-main primary_row (loader flat schema) onto the analyze_kappa2_marks
    schema with layer='main', using JOINT F5 persistence. Mirrors _project_row; main block
    origin is 500 ps. Used ONLY for the joint-main side of the drift."""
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
    """Analyze the MAIN window with JOINT (main+late) F5 persistence -> layer='main'."""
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
    """Common-support joint-main -> joint-late drift delta_r for ONE run-set (F5, mass-weighted).
    Per run delta_r = median(late eligible block medians) - median(joint-main eligible block
    medians), only where BOTH windows have >=3 eligible blocks; sequence delta = median over
    >=2 common replicates; panel = arithmetic mean of >=3 eligible sequence deltas; sequence
    bootstrap n=2000 with an INDEPENDENT default_rng(20260726); percentile 95% CI (linear).
    delta_r is REPORTED only -- it never enters the 8-state or the discordance tuple."""
    runs = set(str(r) for r in run_set_runs)
    late = [r for r in late_rows if str(r["run"]) in runs]
    main_primary = [r for r in frozen_main.primary_rows if str(r["run"]) in runs]
    main_frames = {k: v for k, v in frozen_main.state_history_by_run.items() if k in runs}
    late_by_run = defaultdict(list)
    for r in late:
        late_by_run[str(r["run"])].append(r)

    # unique run -> (sequence, replicate); a silent dict overwrite would corrupt the counts.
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
    for run in sorted(runs):                            # sorted -> deterministic
        lb, mb = late_blocks.get(run, []), main_blocks.get(run, [])
        if len(lb) >= DRIFT_MIN_BLOCKS and len(mb) >= DRIFT_MIN_BLOCKS:
            run_delta[run] = float(np.median(lb) - np.median(mb))

    # per-sequence delta = median over >=2 DISTINCT replicate IDs (not run-row count).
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
    arr = np.asarray([seq_delta[s] for s in sorted(seq_delta)], dtype=float)  # sorted -> stable
    rng = np.random.default_rng(RANDOM_SEED)            # INDEPENDENT rng per run-set
    boot = np.array([float(np.mean(arr[rng.integers(0, arr.size, size=arr.size)]))
                     for _ in range(N_BOOTSTRAP)])
    if boot.size != N_BOOTSTRAP or not np.all(np.isfinite(boot)):   # all 2000 finite
        raise Gate1bLateMarksReduceError("drift_bootstrap_nonfinite")
    return {"status": "estimable", "panel_delta_r": float(np.mean(arr)),
            "ci95": [float(np.quantile(boot, 0.025, method="linear")),
                     float(np.quantile(boot, 0.975, method="linear"))],
            "n_eligible_sequences": len(seq_delta), "per_sequence_delta_r": seq_delta,
            "reported_only_never_a_vote": True}


def _run_set_state(late_rows, frozen_main, run_set_runs):
    """Full COMPLETE per-run-set report: 3-intermediate-state -> canonical 8-state PLUS the
    frozen raw-kappa2 ICC/CI/sequence-variance, arcsin-sqrt sensitivity, F10 dwell sensitivity,
    representation agreement (ALWAYS computed & reported -- only its STATE is not_adjudicative
    when raw != strong_GO), support funnel, and A+ boundary diagnostics."""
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
    # ALWAYS compute + report the representation NUMBERS; only the STATE gates on strong_GO.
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


LEGACY_SEQUENCES = frozenset({"FYI", "IYF", "KYF", "KYY"})   # historically-available late marks
LEGACY_S1_REPLICATE = "s1"


def _frozen_run_identity(frozen_main):
    """Unique run -> (sequence, replicate) from frozen_main.primary_rows; silent overwrite STOPs."""
    run_seq_rep = {}
    for r in frozen_main.primary_rows:
        run, sr = str(r["run"]), (str(r["sequence"]), str(r["replicate"]))
        if run in run_seq_rep and run_seq_rep[run] != sr:
            raise Gate1bLateMarksReduceError(f"run_maps_multiple_seq_rep:{run}")
        run_seq_rep[run] = sr
    return run_seq_rep


def reduce_gate1b(late_rows, frozen_main, *, require_production_identity=False):
    """Orchestrate the 3 pre-registered run-sets -- DERIVED from the frozen identity, NOT
    caller-supplied -- into the two-axis Gate 1b report. primary = all frozen runs; 110 = primary
    minus the 4 legacy-s1 runs; 34x3_balanced = primary minus ALL 12 runs of the 4 legacy
    sequences (FYI/IYF/KYF/KYY). Coverage is enforced, EVERY late row's (sequence, replicate) must
    equal the frozen identity for its run (a swapped label would silently regroup the ICC), and
    with require_production_identity=True the exact 114 / 38x3 / legacy-4-12 / 114-110-102 identity
    is UNCONDITIONALLY required (no fail-open on a 113-run or legacy-missing input). primary is the
    headline; the sensitivities never vote; discordance = the tuple differs from primary; drift +
    boundary are reported adjacent, never a vote."""
    run_seq_rep = _frozen_run_identity(frozen_main)
    all_runs = set(run_seq_rep)
    if all_runs != set(frozen_main.state_history_by_run):
        raise Gate1bLateMarksReduceError("primary_rows_vs_state_history_run_mismatch")
    late_runs = {str(r["run"]) for r in late_rows}
    if all_runs != late_runs:                         # frozen-main and late must fully cover
        raise Gate1bLateMarksReduceError(
            f"frozen_main_vs_late_run_coverage_mismatch:"
            f"{len(all_runs - late_runs)}_missing_{len(late_runs - all_runs)}_extra")
    # every late row's (sequence, replicate) MUST match the frozen identity for its run --
    # a swapped sequence label would silently change the ICC sequence grouping.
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
    if require_production_identity:                    # UNCONDITIONAL production lock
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
