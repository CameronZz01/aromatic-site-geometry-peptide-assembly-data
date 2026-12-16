"""Future run/frame identity and a thin adapter to the original run statistics.

No historical production gate is patched or impersonated. Names below describe
new analysis specifications, NOT permission to make trajectories or read parents.
The caller binds actual production receipts, TPR, seeds, segments and null bytes.
In particular continuation8 must additionally pass validate_parent_binding().

Sampling is exactly 500 + 1000*i ps; endpoints such as 0/600000 are not invented
observations. Physical segments and their clock offsets are independent of the
four 300 ns statistical windows. Duration is never part of independent run ID.

Statistics: original PM main-only F5/F10; later windows use the frozen joint-F5
kernel on the history ending at THAT window, never subsequent observations.
The original six-block run reducer consumes a private time-coordinate projection
only. Public identities/windows remain real; projected rows are never published
as main-window measurements. No ICC/bootstrap, changed thresholds, mass mapping,
geometry calculation, graph calculation or scientific admission is performed.
"""
from __future__ import annotations

from collections import Counter
from copy import deepcopy
import hashlib
import json
import math
from pathlib import Path, PurePosixPath
import re
import sys


SCHEMA = "first-paper-future-run-spec-v1"
FRAME_SCHEMA = "first-paper-future-frame-identity-v1"
WINDOWS = (("main", 0, 300000), ("late", 300000, 600000),
           ("post600", 600000, 900000), ("post900", 900000, 1200000))
CONTINUATION_SEQUENCES = ("GGG", "KTS", "AMF", "QYQ", "KYF", "RYF", "WDF", "WQF")
KINDS = {"original38", "new12", "tetrapeptide", "continuation8"}
AMINO_ACIDS = frozenset("ACDEFGHIKLMNPQRSTVWY")
SPEC_KEYS = frozenset({
    "schema", "cohort_id", "cohort_kind", "cohort_sequences", "replicate_labels",
    "pipeline", "model_variant", "arm", "condition", "sequence", "replicate",
    "n_molecules", "duration_ps", "run_id", "parent_run_id", "independent_run_id",
    "expected_frames", "cpu_workers", "seed_namespace", "seed_manifest_sha256", "segments",
})
SEGMENT_KEYS = frozenset({"name", "start_ps", "end_ps", "time_offset_ps", "xtc_stride_ps"})
FRAME_KEYS = frozenset({
    "schema", "cohort_id", "cohort_kind", "pipeline", "arm", "model_variant", "condition",
    "sequence", "replicate", "run_id", "independent_run_id", "logical_time_slot",
    "logical_time_ps", "analysis_window", "physical_segment", "physical_frame_index",
    "physical_time_ps",
})
HERE = Path(__file__).resolve().parent
MORPH = HERE.parents[2] / "analysis/morphology"


class FutureIdentityError(ValueError):
    pass


def require(ok, reason):
    if not ok:
        raise FutureIdentityError(reason)


def canonical(value):
    return json.dumps(value, sort_keys=True, ensure_ascii=False,
                      separators=(",", ":"), allow_nan=False).encode()


def digest(value):
    return hashlib.sha256(canonical(value)).hexdigest()


def _same(a, b):
    return canonical(a) == canonical(b)


def _sha(value):
    return type(value) is str and re.fullmatch(r"[0-9a-f]{64}", value) is not None


def _identifier(value):
    return type(value) is str and re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]{0,79}", value) is not None


def _paths():
    for directory in (MORPH / "wp2", MORPH / "scripts"):
        if str(directory) not in sys.path:
            sys.path.insert(0, str(directory))


def _metadata():
    _paths()
    import wp2_four_arm_stratified_frame_identity_v0_1 as old_identity
    return tuple(old_identity.plan.CANONICAL_SEQUENCES), {
        "M2": old_identity.M2_MODEL, "M3": old_identity.M3_MODEL}


def _kernels():
    _paths()
    import panel114_marks as PM
    import morphology_marks as MM
    import gate1b_late_marks_reduce as FROZEN
    import wp2_reducer_functions as RF
    import wp2_bundle_reducer as REDUCER
    return PM, MM, FROZEN, RF, REDUCER


def _labels(kind, pipeline, condition, supplied):
    if kind == "original38":
        labels = ["s%d" % i for i in (range(7, 13) if condition == "low" else range(13, 16))]
    elif kind == "continuation8":
        ids = range(7, 13) if condition == "low" else (
            range(1, 7) if pipeline == "M3" else (4, 5, 6, 13, 14, 15))
        labels = ["s%d" % i for i in ids]
    else:
        labels = list(supplied) if supplied is not None else ["r%d" % i for i in range(1, 7)]
        require(len(labels) == 6 and len(set(labels)) == 6 and all(_identifier(x) for x in labels),
                "new_cohort_requires_six_distinct_replicate_labels")
    if supplied is not None:
        require(type(supplied) in (list, tuple) and list(supplied) == labels,
                "replicate_labels_ne_profile")
    return labels


def _arm(kind, pipeline, condition, replicate, labels):
    require(replicate in labels, "replicate_ne_profile")
    if kind in ("original38", "continuation8"):
        number = int(replicate[1:])
        if condition == "low":
            base = pipeline + ("_B3" if number <= 9 else "_B4")
        elif pipeline == "M2":
            require(kind == "continuation8" or number >= 13, "B2prime_requires_s13_s15")
            base = "M2_B2" if number <= 6 else "M2_B2prime"
        else:
            require(kind == "continuation8", "original38_high_M3_requires_explicit_continuation")
            base = "M3_B1" if number <= 3 else "M3_B2"
        return base + ("_EXTENSION" if kind == "continuation8" else "")
    family = "NEW12" if kind == "new12" else "QUAD"
    return "%s_%s_%s_%s" % (pipeline, family, condition.upper(),
                                "A" if labels.index(replicate) < 3 else "B")


def _validate_segments(segments, duration):
    require(type(segments) is list and bool(segments), "segments_missing")
    cursor, names = 0, set()
    for segment in segments:
        require(type(segment) is dict and set(segment) == SEGMENT_KEYS, "segment_schema_ne")
        name = segment["name"]
        require(type(name) is str and name and not PurePosixPath(name).is_absolute()
                and str(PurePosixPath(name)) == name and ".." not in PurePosixPath(name).parts
                and name not in (".", "") and name not in names, "segment_name_invalid")
        names.add(name)
        require(all(type(segment[k]) is int for k in SEGMENT_KEYS - {"name"}),
                "segment_numeric_fields_not_int")
        start, end = segment["start_ps"], segment["end_ps"]
        require(start == cursor and start % 1000 == 0 and end % 1000 == 0
                and start < end <= duration, "segments_gap_overlap_or_wrong_domain")
        require(segment["xtc_stride_ps"] == 20, "physical_stride_ne_frozen_20ps")
        require(0 <= segment["time_offset_ps"] <= start
                and segment["time_offset_ps"] % 20 == 0, "segment_clock_offset_invalid")
        cursor = end
    require(cursor == duration, "segments_do_not_cover_duration")


def make_spec(*, cohort_id, cohort_kind, pipeline, condition, sequence, replicate,
              seed_namespace, seed_manifest_sha256, cohort_sequences=None,
              duration_ps=600000, segments=None, replicate_labels=None, parent_run_id=None):
    """Construct explicit identity metadata; never infer a physical production locator."""
    original, models = _metadata()
    require(_identifier(cohort_id) and cohort_kind in KINDS, "cohort_id_or_kind_invalid")
    require(pipeline in models and condition in ("low", "high"), "pipeline_or_condition_invalid")
    if cohort_sequences is None:
        require(cohort_kind == "original38", "new_or_continuation_cohort_requires_explicit_list")
        cohort_sequences = list(original)
    require(type(cohort_sequences) in (list, tuple) and bool(cohort_sequences), "cohort_list_invalid")
    sequences = list(cohort_sequences)
    length = 4 if cohort_kind == "tetrapeptide" else 3
    require(len(set(sequences)) == len(sequences)
            and all(type(s) is str and len(s) == length and set(s) <= AMINO_ACIDS for s in sequences),
            "cohort_sequences_invalid_or_duplicate")
    if cohort_kind == "original38":
        require(set(sequences) == set(original), "original38_membership_ne")
    elif cohort_kind == "new12":
        require(len(sequences) == 12 and not set(sequences) & set(original),
                "new12_membership_not_twelve_new_sequences")
    elif cohort_kind == "continuation8":
        require(set(sequences) == set(CONTINUATION_SEQUENCES), "continuation8_membership_ne")
        require(duration_ps == 1200000, "continuation8_requires_1200ns_full_history")
    else:
        require(condition == "low", "tetrapeptide_only_explicit_low_condition_in_this_study")
    require(sequence in sequences, "sequence_not_in_explicit_cohort")
    require(type(duration_ps) is int and duration_ps in (600000, 1200000), "duration_not_600_or_1200ns")
    require(type(seed_namespace) is str and bool(seed_namespace.strip()) and _sha(seed_manifest_sha256),
            "explicit_seed_identity_missing")
    labels = _labels(cohort_kind, pipeline, condition, replicate_labels)
    arm = _arm(cohort_kind, pipeline, condition, replicate, labels)
    run_id = "future/%s/%s/%s/%s/%s/%s" % (
        cohort_kind, cohort_id, arm, condition, sequence, replicate)
    if cohort_kind == "continuation8":
        require(type(parent_run_id) is str and bool(parent_run_id) and parent_run_id != run_id,
                "continuation_requires_explicit_parent_run_id")
        base_arm = arm.removesuffix("_EXTENSION")
        model = "martini21" if pipeline == "M2" else "adapted_m3"
        legacy = "runs_panel38/cg_%s_%s_path_%s" % (sequence, model, replicate)
        future_suffix = "/%s/%s/%s/%s" % (base_arm, condition, sequence, replicate)
        require(parent_run_id == legacy or
                (parent_run_id.startswith("future/original38/") and parent_run_id.endswith(future_suffix)),
                "parent_run_id_ne_declared_original_run")
    else:
        require(parent_run_id is None, "noncontinuation_parent_run_id_must_be_null")
    if segments is None:
        segments = [{"name": "md.xtc", "start_ps": 0, "end_ps": duration_ps,
                     "time_offset_ps": 0, "xtc_stride_ps": 20}]
    segments = deepcopy(segments)
    _validate_segments(segments, duration_ps)
    return {"schema": SCHEMA, "cohort_id": cohort_id, "cohort_kind": cohort_kind,
            "cohort_sequences": sequences, "replicate_labels": labels, "pipeline": pipeline,
            "model_variant": models[pipeline], "arm": arm, "condition": condition,
            "sequence": sequence, "replicate": replicate,
            "n_molecules": 600 if condition == "low" else 1200, "duration_ps": duration_ps,
            "run_id": run_id, "parent_run_id": parent_run_id,
            "independent_run_id": parent_run_id if parent_run_id is not None else run_id,
            "expected_frames": duration_ps // 1000, "cpu_workers": 1,
            "seed_namespace": seed_namespace, "seed_manifest_sha256": seed_manifest_sha256,
            "segments": segments}


def validate_spec(spec):
    require(type(spec) is dict and set(spec) == SPEC_KEYS and spec.get("schema") == SCHEMA,
            "future_spec_schema_ne")
    arguments = {key: spec[key] for key in (
        "cohort_id", "cohort_kind", "pipeline", "condition", "sequence", "replicate",
        "seed_namespace", "seed_manifest_sha256", "cohort_sequences", "duration_ps", "segments",
        "replicate_labels", "parent_run_id")}
    expected = make_spec(**arguments)
    require(_same(spec, expected), "future_spec_derived_fields_ne")
    return expected


def validate_parent_binding(spec, parent_identity):
    """Caller projects this from independently byte-bound parent receipts, never from spec itself.

    Required fields: run_id, pipeline, arm, condition, sequence, replicate,
    n_molecules, seed_namespace, seed_manifest_sha256. Extra receipt fields may
    stay present. Byte authentication remains the reader's separate responsibility.
    """
    spec = validate_spec(spec)
    require(spec["cohort_kind"] == "continuation8", "parent_binding_only_for_continuation8")
    require(type(parent_identity) is dict, "parent_identity_not_dict")
    expected = {key: spec[key] for key in ("pipeline", "condition", "sequence", "replicate",
                                         "n_molecules", "seed_namespace", "seed_manifest_sha256")}
    expected.update(run_id=spec["parent_run_id"], arm=spec["arm"].removesuffix("_EXTENSION"))
    require(set(expected) <= set(parent_identity)
            and _same({key: parent_identity[key] for key in expected}, expected),
            "parent_identity_or_seed_binding_ne")
    return {"parent_run_id": spec["parent_run_id"], "independent_run_id": spec["independent_run_id"],
            "new_independent_replicates": 0, "parent_identity_digest": digest(parent_identity),
            "byte_authentication": "READER_MUST_VERIFY_BOUND_PARENT_RECEIPT"}


def validate_batch_specs(specs):
    """Reject duplicate independent sampling and accidental new-cohort seed namespace reuse."""
    checked = [validate_spec(spec) for spec in specs]
    require(bool(checked) and len({s["run_id"] for s in checked}) == len(checked),
            "batch_duplicate_or_empty_run_ids")
    require(len({s["independent_run_id"] for s in checked}) == len(checked),
            "same_parent_is_not_another_independent_replicate")
    namespaces, cohorts = {}, {}
    for spec in checked:
        old = cohorts.setdefault((spec["cohort_kind"], spec["cohort_id"]), spec["cohort_sequences"])
        require(old == spec["cohort_sequences"], "cohort_membership_changes_within_batch")
        if spec["cohort_kind"] not in ("new12", "tetrapeptide"):
            continue
        group = (spec["cohort_id"], spec["pipeline"], spec["condition"])
        owner = namespaces.setdefault(spec["seed_namespace"], group)
        require(owner == group, "new_cohort_model_condition_seed_namespace_reused")
    return checked


def _frame_row(spec, slot):
    require(type(slot) is int and 0 <= slot < spec["expected_frames"], "logical_slot_out_of_domain")
    time = 500 + 1000 * slot
    window = WINDOWS[slot // 300][0]
    segment = next(s for s in spec["segments"] if s["start_ps"] <= time < s["end_ps"])
    row = {key: spec[key] for key in ("cohort_id", "cohort_kind", "pipeline", "arm", "model_variant",
                                     "condition", "sequence", "replicate", "run_id", "independent_run_id")}
    row.update(schema=FRAME_SCHEMA, logical_time_slot=slot, logical_time_ps=time,
               analysis_window=window, physical_segment=segment["name"],
               physical_frame_index=(time - segment["start_ps"]) // segment["xtc_stride_ps"],
               physical_time_ps=time - segment["time_offset_ps"])
    return row


def build_frame_rows(spec):
    spec = validate_spec(spec)
    return [_frame_row(spec, slot) for slot in range(spec["expected_frames"])]


def validate_frame_identity(row, spec):
    spec = validate_spec(spec)
    require(type(row) is dict and set(row) == FRAME_KEYS, "future_frame_schema_ne")
    expected = _frame_row(spec, row["logical_time_slot"])
    require(_same(row, expected), "future_frame_ne_canonical")
    return expected


def _ordered_observations(rows, spec, representations):
    expected = build_frame_rows(spec)
    rows = list(rows)
    require(len(rows) == len(expected), "observations_incomplete_grid")
    indexed = {}
    required = {"identity", "state_raw", "component_is_finite", "n_molecules", "representations"}
    for row in rows:
        require(type(row) is dict and required <= set(row)
                and set(row) <= required | {"technical_reason"}, "observation_schema_ne")
        identity = row["identity"]
        require(type(identity) is dict, "observation_identity_invalid")
        slot = identity.get("logical_time_slot")
        require(type(slot) is int and 0 <= slot < len(expected) and slot not in indexed
                and _same(identity, expected[slot]), "observation_identity_or_slot_ne")
        require(row["state_raw"] in ("D", "F", "P", "NA_technical"), "observation_state_invalid")
        n, finite = row["n_molecules"], row["component_is_finite"]
        require(type(n) is int and 0 <= n <= spec["n_molecules"] and type(finite) is bool
                and finite == (n > 0), "observation_finite_count_invalid")
        reason = row.get("technical_reason")
        if row["state_raw"] == "NA_technical":
            require(not finite and type(reason) is str and bool(reason.strip()), "explicit_NA_reason_missing")
        else:
            require(reason is None, "ordinary_state_has_technical_reason")
        values = row["representations"]
        require(type(values) is dict and set(values) == set(representations), "four_representations_required")
        for value in values.values():
            require(type(value) is dict and {"measurement_computable", "kappa2"} <= set(value)
                    and type(value["measurement_computable"]) is bool, "representation_shape_ne")
            require("computable" not in value or (type(value["computable"]) is bool
                    and value["computable"] == value["measurement_computable"]),
                    "representation_computable_flags_disagree")
            k2 = value["kappa2"]
            if value["measurement_computable"]:
                require(finite and type(k2) in (int, float) and math.isfinite(k2) and 0 <= k2 <= 1,
                        "computable_kappa2_invalid")
            else:
                require(k2 is None, "noncomputable_kappa2_must_be_null")
        indexed[slot] = deepcopy(row)
    return [indexed[i] for i in range(len(expected))]


def summarize_observations(rows, *, spec):
    """Real run-only adaptation; no old arm alias, simulated production seal or new statistic.

    Each row: identity, state_raw, component_is_finite, n_molecules (selected
    finite object), representations={original four names: {measurement_computable,
    kappa2}}, optional technical_reason. Geometry/null/source admission belongs
    to the upstream reader. Compact output retains every state and every window.
    """
    spec = validate_spec(spec)
    PM, MM, FROZEN, RF, REDUCER = _kernels()
    representations = tuple(PM.REPRESENTATION_MAP.values())
    ordered = _ordered_observations(rows, spec, representations)
    main_history = [{"frame_idx": r["identity"]["logical_time_slot"],
                     "planned_time_ps": r["identity"]["logical_time_ps"], "layer": "main", "is_qc": False,
                     "system_topology_state_raw": r["state_raw"]} for r in ordered[:300]]
    PM._validate_grid(main_history)
    main_flags = PM._persistent_f_flags(main_history)
    history = [{"planned_time_ps": r["identity"]["logical_time_ps"], "state_raw": r["state_raw"]}
               for r in ordered]
    windows, frame_support = {}, []
    for index, (window, start, end) in enumerate(WINDOWS[:spec["expected_frames"] // 300]):
        sample = ordered[index * 300:(index + 1) * 300]
        if index:
            persistent = FROZEN.joint_persistent_f_times(
                history[:index * 300], history[index * 300:(index + 1) * 300], PM.PRIMARY_DWELL_PS)
        else:
            persistent = {r["identity"]["logical_time_ps"] for r in sample
                          if main_flags[r["identity"]["logical_time_slot"]]["F5"]}
        projected, blocks = [], []
        for block in range(REDUCER.TOTAL_BLOCKS):
            block_rows = sample[block * 50:(block + 1) * 50]
            counts = Counter(r["state_raw"] for r in block_rows)
            blocks.append({"block_index": block, "real_first_ps": start + 500 + block * 50000,
                           "real_last_ps": start + 49500 + block * 50000, "planned_frames": 50,
                           "raw_state_counts": {state: counts[state] for state in ("D", "F", "P", "NA_technical")},
                           "raw_F_fraction_of_planned": counts["F"] / 50,
                           "finite_object_frames": sum(r["component_is_finite"] for r in block_rows),
                           "persistent_F5_frames": sum(r["identity"]["logical_time_ps"] in persistent for r in block_rows),
                           "eligible_F5_frames_by_representation": dict.fromkeys(representations, 0)})
        for row in sample:
            identity, state = row["identity"], row["state_raw"]
            real = identity["logical_time_ps"]
            alias = real - start
            require(REDUCER.block_index_of(alias) == (real - start - 500) // 50000,
                    "internal_block_projection_ne_real_window")
            f5 = real in persistent
            f10 = main_flags[identity["logical_time_slot"]]["F10"] if index == 0 else False
            frame_support.append({"identity": dict(identity), "state_raw": state,
                                  "component_is_finite": row["component_is_finite"],
                                  "n_molecules": row["n_molecules"], "F5": f5 if index == 0 else None,
                                  "F10": f10 if index == 0 else None, "joint_F5": f5 if index else None,
                                  "technical_reason": row.get("technical_reason")})
            for rep in representations:
                shape = row["representations"][rep]
                eligible = (row["component_is_finite"] and row["n_molecules"] >= MM.ANALYSIS_MIN_MOLECULES
                            and shape["measurement_computable"])
                gate = state == "F" and f5 and eligible
                # A private coordinate projection, exactly the strategy of wp2_late_arm;
                # never export these rows or rewrite public analysis_window/real time.
                projected.append({"layer": "main", "is_qc": False, "representation": rep,
                                  "system_topology_state_raw": state, "persistent_F_5ns": f5,
                                  "persistent_F_10ns": f10, "largest_component_is_finite": row["component_is_finite"],
                                  "measurement_analysis_eligible": eligible,
                                  "measurement_computable": shape["measurement_computable"],
                                  "relative_shape_anisotropy_kappa2": shape["kappa2"],
                                  "planned_time_ps": alias, "frame_index": alias // 20,
                                  "gate1_frame_eligible": gate})
                blocks[REDUCER.block_index_of(alias)]["eligible_F5_frames_by_representation"][rep] += int(gate)
        RF.validate_marks_rows(projected)
        RF.assert_f5_matches_gate1(projected)
        RF.assert_f10_implies_f5(projected)
        shape_output = {}
        for rep in representations:
            values = {}
            for dwell in RF.DWELLS if index == 0 else ("F5",):
                eligible_counts = [0] * REDUCER.TOTAL_BLOCKS
                for mark in projected:
                    if RF.frame_eligible(mark, dwell, rep):
                        eligible_counts[REDUCER.block_index_of(mark["planned_time_ps"])] += 1
                values[dwell if index == 0 else "joint_F5"] = {
                    "eligible_frames_by_block": eligible_counts,
                    "run_support": REDUCER.run_support_from_rows(projected, dwell, 3, rep)}
            shape_output[rep] = values
        counts = Counter(r["state_raw"] for r in sample)
        valid = len(sample) - counts["NA_technical"]
        windows[window] = {"real_window_ps": [start + 500, end - 500], "planned_frames": 300,
                           "technical_valid_frames": valid,
                           "raw_state_counts": {s: counts[s] for s in ("D", "F", "P", "NA_technical")},
                           "DFP_fraction_of_valid_frames_descriptive_only": {
                               s: counts[s] / valid if valid else None for s in "DFP"},
                           "persistence_history_end_ps": end - 500,
                           "persistence_rule": "MAIN_ONLY_F5_F10" if index == 0 else "PREFIX_JOINT_F5",
                           "later_window_borrowing": False, "F10_evaluated": index == 0,
                           "internal_reducer_time_shift_ps": start,
                           "raw_support_time_blocks": blocks, "shape": shape_output}
    modules = (PM, MM, FROZEN, RF, REDUCER, REDUCER.W)
    return {"schema": "first-paper-future-run-summary-v1", "run_spec": spec,
            "run_id": spec["run_id"], "independent_run_id": spec["independent_run_id"],
            "independent_run_count": 1, "windows_are_new_replicates": False,
            "planned_frames": len(ordered), "representation_rows": len(ordered) * len(representations),
            "windows": windows, "frames": frame_support,
            "input_canonical_order_sha256": digest(ordered),
            "source_admission": "READER_RESPONSIBILITY_NOT_PROVED_BY_IDENTITY_OR_STATISTICS",
            "statistical_thresholds": "ORIGINAL_KERNELS_REQUIRED_BLOCKS_3_OF_6",
            "implementation_sources": [{"path": str(Path(m.__file__).resolve()),
                                        "sha256": hashlib.sha256(Path(m.__file__).read_bytes()).hexdigest()}
                                       for m in (*modules, sys.modules[__name__])]}
