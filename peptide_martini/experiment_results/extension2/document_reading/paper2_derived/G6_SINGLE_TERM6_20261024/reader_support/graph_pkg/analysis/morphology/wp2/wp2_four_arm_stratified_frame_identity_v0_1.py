"""Four-arm, stratified frame identity semantics for the WP2 formal data set.

This is a non-execution contract.  It fixes the identity of the four formal arms and the
mapping between the 600 registered one-nanosecond analysis slots and their physical XTC
segments.  In particular, ``analysis_window`` is derived only from ``logical_time_slot``;
it is never inferred from a filename.  That distinction is essential because only the 110
legacy noappend runs use a different file for the late window.  The four legacy single-file
runs and all 342 new append runs use one physical file for both windows.

No trajectory is opened here, no science value is read, and this module grants no MD or
production authority.  Physical segment bytes are named by relative path, size, and SHA so a
future trajectory reader can bind these semantics to real files without changing the rules.
"""
from __future__ import annotations

import hashlib
import json
import os
import re

import wp2_m3_bundle_plan_v0_1 as plan

FRAME_IDENTITY_SCHEMA = "wp2-four-arm-stratified-frame-identity-v0.1"
RUN_RECEIPT_SCHEMA = "wp2-four-arm-stratified-frame-run-receipt-v0.1"
FOUR_ARM_RECEIPT_SCHEMA = "wp2-four-arm-stratified-frame-closure-receipt-v0.1"

M2_MODEL = "Martini-2.1"
M3_MODEL = plan.MODEL_VARIANT_ID

ARM_MODEL = {
    "M2_B1": M2_MODEL,
    "M2_B2": M2_MODEL,
    "M3_B1": M3_MODEL,
    "M3_B2": M3_MODEL,
}
ARMS = tuple(ARM_MODEL)

LEGACY_NOAPPEND = "LEGACY_NOAPPEND_TWO_SEGMENT"
LEGACY_SINGLE_FILE = "LEGACY_SINGLE_FILE"
NEW_APPEND = "NEW_APPEND_SINGLE_FILE"

ARM_LAYOUTS = {
    "M2_B1": frozenset({LEGACY_NOAPPEND, LEGACY_SINGLE_FILE}),
    "M2_B2": frozenset({NEW_APPEND}),
    "M3_B1": frozenset({NEW_APPEND}),
    "M3_B2": frozenset({NEW_APPEND}),
}
EXPECTED_LAYOUT_COUNTS = {
    LEGACY_NOAPPEND: 110,
    LEGACY_SINGLE_FILE: 4,
    NEW_APPEND: 342,
}

RUNS_PER_ARM = 114
REPLICATES_PER_SEQUENCE = 3
LOGICAL_SLOTS_PER_RUN = 600
MAIN_SLOTS = 300
LATE_SLOTS = 300
SLOT_STRIDE_PS = 1000
SLOT_OFFSET_PS = 500
XTC_STRIDE_PS = 20
BOUNDARY_SLOTS = (0, 299, 300, 599)

FRAME_ROW_KEYS = frozenset({
    "arm", "model_variant", "sequence", "replicate", "run_id",
    "logical_time_slot", "logical_time_ps", "analysis_window",
    "physical_segment", "physical_frame_index",
})
SEGMENT_KEYS = frozenset({"relpath", "size", "sha256"})


class FourArmFrameIdentityError(Exception):
    """Fail-closed refusal in the four-arm frame-identity contract."""


def _require(condition, reason):
    if not condition:
        raise FourArmFrameIdentityError(reason)


def _digest(value):
    return hashlib.sha256(json.dumps(
        value, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False,
    ).encode("utf-8")).hexdigest()


def _is_sha(value):
    return isinstance(value, str) and bool(re.fullmatch(r"[0-9a-f]{64}", value))


def _canonical_relpath(value):
    return (isinstance(value, str) and value and not os.path.isabs(value)
            and value == os.path.normpath(value) and value != "."
            and not value.startswith("../") and "/../" not in value)


def _expected_segment_names(layout):
    if layout == LEGACY_NOAPPEND:
        return ("md.xtc", "md.part0002.xtc")
    if layout in (LEGACY_SINGLE_FILE, NEW_APPEND):
        return ("md.xtc",)
    raise FourArmFrameIdentityError("trajectory_layout_invalid")


def _validate_segments(layout, segments):
    expected = _expected_segment_names(layout)
    _require(isinstance(segments, dict) and tuple(sorted(segments)) == tuple(sorted(expected)),
             "physical_segment_names_ne_layout")
    out = {}
    for name in expected:
        item = segments[name]
        _require(isinstance(item, dict) and frozenset(item) == SEGMENT_KEYS,
                 "physical_segment_keys_ne")
        _require(_canonical_relpath(item["relpath"]), "physical_segment_relpath_not_canonical")
        _require(os.path.basename(item["relpath"]) == name,
                 "physical_segment_basename_ne_segment")
        _require(type(item["size"]) is int and item["size"] > 0,
                 "physical_segment_size_invalid")
        _require(_is_sha(item["sha256"]), "physical_segment_sha_invalid")
        out[name] = {"relpath": item["relpath"], "size": item["size"],
                     "sha256": item["sha256"]}
    return out


def _analysis_window(logical_time_slot):
    _require(type(logical_time_slot) is int and 0 <= logical_time_slot < LOGICAL_SLOTS_PER_RUN,
             "logical_time_slot_out_of_domain")
    return "main" if logical_time_slot < MAIN_SLOTS else "late"


def _physical_location(layout, logical_time_slot):
    """Return ``(segment name, zero-based frame index within that segment)``.

    XTC frames occur every 20 ps and registered slots are at 0.5, 1.5, ..., 599.5 ns.
    A noappend continuation starts its local physical index at the 300 ns boundary, whereas
    both single-file layouts retain the full-run index.  This is deliberately independent of
    the logical main/late label.
    """
    _analysis_window(logical_time_slot)
    frames_per_slot = SLOT_STRIDE_PS // XTC_STRIDE_PS
    initial_offset = SLOT_OFFSET_PS // XTC_STRIDE_PS
    if layout == LEGACY_NOAPPEND and logical_time_slot >= MAIN_SLOTS:
        return "md.part0002.xtc", initial_offset + frames_per_slot * (logical_time_slot - MAIN_SLOTS)
    return "md.xtc", initial_offset + frames_per_slot * logical_time_slot


def canonical_frame_row(arm, sequence, replicate, run_id, layout, logical_time_slot):
    """Build one canonical ten-field frame identity row; accepts no physical filename proxy for a window."""
    _require(arm in ARM_MODEL, "arm_invalid")
    _require(sequence in plan.CANONICAL_SEQUENCES, "sequence_not_exact38")
    _require(isinstance(replicate, str) and replicate, "replicate_invalid")
    _require(isinstance(run_id, str) and run_id, "run_id_invalid")
    _require(layout in ARM_LAYOUTS[arm], "layout_ne_arm_policy")
    window = _analysis_window(logical_time_slot)
    segment, frame_index = _physical_location(layout, logical_time_slot)
    return {
        "arm": arm,
        "model_variant": ARM_MODEL[arm],
        "sequence": sequence,
        "replicate": replicate,
        "run_id": run_id,
        "logical_time_slot": logical_time_slot,
        "logical_time_ps": SLOT_OFFSET_PS + SLOT_STRIDE_PS * logical_time_slot,
        "analysis_window": window,
        "physical_segment": segment,
        "physical_frame_index": frame_index,
    }


def validate_frame_row(row, run_receipt):
    """Validate a materialized frame row against a run receipt and the canonical mapping."""
    validate_run_receipt(run_receipt)
    _require(isinstance(row, dict) and frozenset(row) == FRAME_ROW_KEYS, "frame_row_keys_ne")
    slot = row.get("logical_time_slot")
    expected = canonical_frame_row(
        run_receipt["arm"], run_receipt["sequence"], run_receipt["replicate"],
        run_receipt["run_id"], run_receipt["trajectory_layout"], slot,
    )
    _require(row == expected, "frame_row_ne_canonical_mapping")
    return dict(expected)


def build_run_receipt(arm, sequence, replicate, run_id, trajectory_layout, segments):
    """Bind one run's identity and physical segment bytes to all 600 canonical logical slots."""
    _require(arm in ARM_MODEL, "arm_invalid")
    _require(sequence in plan.CANONICAL_SEQUENCES, "sequence_not_exact38")
    _require(isinstance(replicate, str) and replicate, "replicate_invalid")
    _require(isinstance(run_id, str) and run_id, "run_id_invalid")
    _require(trajectory_layout in ARM_LAYOUTS[arm], "layout_ne_arm_policy")
    sealed_segments = _validate_segments(trajectory_layout, segments)
    rows = [canonical_frame_row(arm, sequence, replicate, run_id, trajectory_layout, slot)
            for slot in range(LOGICAL_SLOTS_PER_RUN)]
    receipt = {
        "schema": RUN_RECEIPT_SCHEMA,
        "status": "FOUR_ARM_RUN_FRAME_IDENTITY_PASS",
        "execution_authority": False,
        "science_values_read": False,
        "arm": arm,
        "model_variant": ARM_MODEL[arm],
        "sequence": sequence,
        "replicate": replicate,
        "run_id": run_id,
        "trajectory_layout": trajectory_layout,
        "segments": sealed_segments,
        "frame_identity_schema": FRAME_IDENTITY_SCHEMA,
        "logical_slot_grid": {
            "count": LOGICAL_SLOTS_PER_RUN,
            "offset_ps": SLOT_OFFSET_PS,
            "stride_ps": SLOT_STRIDE_PS,
            "main_slots": MAIN_SLOTS,
            "late_slots": LATE_SLOTS,
        },
        "window_source": "LOGICAL_TIME_SLOT_ONLY",
        "physical_segment_is_not_window_proxy": True,
        "frame_mapping_digest": _digest(rows),
        "boundary_witnesses": [rows[slot] for slot in BOUNDARY_SLOTS],
    }
    receipt["receipt_digest"] = _digest(receipt)
    return receipt


def validate_run_receipt(receipt):
    _require(isinstance(receipt, dict), "run_receipt_not_dict")
    required = frozenset({
        "schema", "status", "execution_authority", "science_values_read", "arm", "model_variant",
        "sequence", "replicate", "run_id", "trajectory_layout", "segments", "frame_identity_schema",
        "logical_slot_grid", "window_source", "physical_segment_is_not_window_proxy",
        "frame_mapping_digest", "boundary_witnesses", "receipt_digest",
    })
    _require(frozenset(receipt) == required, "run_receipt_keys_ne")
    supplied_digest = receipt["receipt_digest"]
    _require(_is_sha(supplied_digest)
             and _digest({k: v for k, v in receipt.items() if k != "receipt_digest"}) == supplied_digest,
             "run_receipt_digest_ne")
    expected = build_run_receipt(
        receipt["arm"], receipt["sequence"], receipt["replicate"], receipt["run_id"],
        receipt["trajectory_layout"], receipt["segments"],
    )
    _require(receipt == expected, "run_receipt_ne_canonical")
    return receipt


def build_four_arm_receipt(run_receipts):
    """Close the 456-run four-arm design and the 110/4/342 physical-layout census."""
    _require(isinstance(run_receipts, list), "run_receipts_not_list")
    validated = [validate_run_receipt(row) for row in run_receipts]
    _require(len(validated) == len(ARMS) * RUNS_PER_ARM, "four_arm_run_count_ne_456")
    _require(len({(r["arm"], r["run_id"]) for r in validated}) == len(validated),
             "four_arm_duplicate_run_id_within_arm")

    arm_summary = {}
    for arm in ARMS:
        rows = [r for r in validated if r["arm"] == arm]
        _require(len(rows) == RUNS_PER_ARM, "arm_run_count_ne_114:%s" % arm)
        per_sequence = {}
        for row in rows:
            per_sequence.setdefault(row["sequence"], []).append(row["replicate"])
        _require(set(per_sequence) == set(plan.CANONICAL_SEQUENCES),
                 "arm_sequence_coverage_ne_exact38:%s" % arm)
        _require(all(len(values) == REPLICATES_PER_SEQUENCE and len(set(values)) == REPLICATES_PER_SEQUENCE
                     for values in per_sequence.values()), "arm_replicates_ne_three_unique:%s" % arm)
        arm_summary[arm] = {
            "model_variant": ARM_MODEL[arm],
            "runs": len(rows),
            "sequences": len(per_sequence),
            "replicates_per_sequence": REPLICATES_PER_SEQUENCE,
            "frames": len(rows) * LOGICAL_SLOTS_PER_RUN,
        }

    layout_counts = {layout: sum(r["trajectory_layout"] == layout for r in validated)
                     for layout in EXPECTED_LAYOUT_COUNTS}
    _require(layout_counts == EXPECTED_LAYOUT_COUNTS, "trajectory_layout_census_ne_110_4_342")
    refs = sorted(
        ({"arm": r["arm"], "run_id": r["run_id"], "receipt_digest": r["receipt_digest"]}
         for r in validated),
        key=lambda row: (ARMS.index(row["arm"]), row["run_id"]),
    )
    receipt = {
        "schema": FOUR_ARM_RECEIPT_SCHEMA,
        "status": "FOUR_ARM_STRATIFIED_FRAME_IDENTITY_PASS",
        "execution_authority": False,
        "science_values_read": False,
        "frame_identity_schema": FRAME_IDENTITY_SCHEMA,
        "arm_order": list(ARMS),
        "arm_summary": arm_summary,
        "layout_counts": layout_counts,
        "total_runs": len(validated),
        "logical_slots_per_run": LOGICAL_SLOTS_PER_RUN,
        "total_frame_identities": len(validated) * LOGICAL_SLOTS_PER_RUN,
        "window_source": "LOGICAL_TIME_SLOT_ONLY",
        "physical_segment_is_not_window_proxy": True,
        "run_receipts": refs,
        "run_receipts_digest": _digest(refs),
    }
    receipt["receipt_digest"] = _digest(receipt)
    return receipt


def validate_four_arm_receipt(receipt, run_receipts):
    expected = build_four_arm_receipt(run_receipts)
    _require(isinstance(receipt, dict) and receipt == expected, "four_arm_receipt_ne_physical_run_receipts")
    return receipt


# Physical readback boundary for the already-existing M2-B1 arm.  This closes only
# identity/cadence/segment provenance; it never opens XTC coordinates or emits science values.
LEGACY_PROBE_SCHEMA = "wp2-m2-b1-legacy-readonly-probe-v0.1"
LEGACY_CAPTURE_SCHEMA = "wp2-m2-b1-legacy-physical-capture-v0.1"
LEGACY_REVIEW_SCHEMA = "wp2-m2-b1-legacy-physical-readback-review-v0.1"
LEGACY_READBACK_STATUS = "M2_B1_LEGACY_PHYSICAL_READBACK_PASS"
LEGACY_GMX_SHA256 = "41bd8ba63a4a3bed9e3b869751181e2c03e4660b5a0116775108c3f30d253580"
LEGACY_SINGLE_RUN_IDS = frozenset(
    "runs_panel38/cg_%s_martini21_path_s1" % sequence
    for sequence in ("FYI", "IYF", "KYF", "KYY")
)
LEGACY_INPUTREC_FIELDS = (
    "dt", "nsteps", "init-step", "simulation-part", "nstxout", "nstvout", "nstfout",
    "nstlog", "nstcalcenergy", "nstenergy", "nstxout-compressed",
)
LEGACY_INPUTREC_COMMON = {
    "dt": "0.02", "init-step": "0", "simulation-part": "1",
    "nstxout": "0", "nstvout": "0", "nstfout": "0", "nstlog": "50000",
    "nstcalcenergy": "100", "nstenergy": "5000", "nstxout-compressed": "1000",
}
LEGACY_PROBE_TOP_KEYS = frozenset({
    "schema", "scope", "execution_authority", "remote_writes", "mdrun_invocations",
    "trajectory_coordinates_read", "science_values_reported", "hostname", "boot_id", "root",
    "root_st_dev", "gmx", "runs",
})
LEGACY_RUN_PROBE_KEYS = frozenset({
    "sequence", "replicate", "run_id", "trajectory_layout", "segments", "tpr", "logs", "edr",
})


def _legacy_roster():
    return [(sequence, replicate,
             "runs_panel38/cg_%s_martini21_path_%s" % (sequence, replicate))
            for sequence in plan.CANONICAL_SEQUENCES for replicate in ("s1", "s2", "s3")]


def _validate_readback_file(item, expected_relpath, *, sha_required=True):
    keys = {"relpath", "size", "sha256"}
    if not sha_required:
        keys.add("sha256_source")
    _require(isinstance(item, dict) and set(item) == keys, "legacy_file_identity_keys_ne")
    _require(item["relpath"] == expected_relpath and _canonical_relpath(item["relpath"]),
             "legacy_file_relpath_ne_expected")
    _require(type(item["size"]) is int and item["size"] > 0, "legacy_file_size_invalid")
    if sha_required:
        _require(_is_sha(item["sha256"]), "legacy_file_sha_invalid")
    else:
        _require(item["sha256"] is None and
                 item["sha256_source"] == "SEPARATE_SHA256SUM_BYTE_STREAM_PASS",
                 "legacy_probe_xtc_sha_boundary_ne")
    return item


def _validate_readonly_transcript(item, role, target):
    _require(isinstance(item, dict) and set(item) == {
        "argv", "cwd", "returncode", "transcript_size", "transcript_sha256",
    }, "legacy_transcript_keys_ne")
    argv = item["argv"]
    _require(isinstance(argv, list) and len(argv) == 4 and os.path.basename(argv[0]) == "gmx"
             and argv[1] == role and argv[2] in ("-s", "-e") and argv[3] == target,
             "legacy_transcript_argv_ne_expected")
    _require(item["cwd"] == "/root" and item["returncode"] == 0,
             "legacy_transcript_execution_ne_readonly_pass")
    _require(type(item["transcript_size"]) is int and item["transcript_size"] > 0
             and _is_sha(item["transcript_sha256"]), "legacy_transcript_identity_invalid")


def _validate_tpr_evidence(item, root, run_id, name, expected_nsteps):
    _require(isinstance(item, dict) and set(item) == {"file", "inputrec", "gmx_dump"},
             "legacy_tpr_evidence_keys_ne")
    relpath = "%s/%s" % (run_id.removeprefix("runs_panel38/"), name)
    _validate_readback_file(item["file"], relpath)
    expected = dict(LEGACY_INPUTREC_COMMON, nsteps=str(expected_nsteps))
    _require(isinstance(item["inputrec"], dict)
             and set(item["inputrec"]) == set(LEGACY_INPUTREC_FIELDS)
             and item["inputrec"] == expected, "legacy_tpr_inputrec_ne_frozen_cadence")
    _validate_readonly_transcript(
        item["gmx_dump"], "dump", os.path.join(root, relpath),
    )


def _validate_log_evidence(item, run_id, name, *, expected_last_step, expected_last_time,
                           expected_started, expected_finished, expected_nsteps):
    _require(isinstance(item, dict) and set(item) == {
        "file", "inputrec_occurrences", "started_mdrun_count", "finished_mdrun_count",
        "first_step_time", "last_step_time",
    }, "legacy_log_evidence_keys_ne")
    relpath = "%s/%s" % (run_id.removeprefix("runs_panel38/"), name)
    _validate_readback_file(item["file"], relpath)
    fields = item["inputrec_occurrences"]
    _require(isinstance(fields, dict) and set(fields) == set(LEGACY_INPUTREC_FIELDS),
             "legacy_log_inputrec_fields_ne")
    for field, value in dict(LEGACY_INPUTREC_COMMON, nsteps=str(expected_nsteps)).items():
        _require(fields[field] == [value], "legacy_log_inputrec_ne_tpr:%s" % field)
    _require(item["started_mdrun_count"] == expected_started
             and item["finished_mdrun_count"] == expected_finished,
             "legacy_log_start_finish_census_ne")
    _require(item["last_step_time"] == {
        "step": expected_last_step, "time_ps": expected_last_time,
    }, "legacy_log_terminal_step_time_ne")
    first = item["first_step_time"]
    _require(isinstance(first, dict) and set(first) == {"step", "time_ps"}
             and type(first["step"]) is int and isinstance(first["time_ps"], str),
             "legacy_log_first_step_time_invalid")


def _validate_edr_evidence(item, gmx, root, run_id, name, *, frames, first_time, last_time):
    _require(isinstance(item, dict) and set(item) == {
        "file", "frames", "timestep_ps", "first_time_ps", "last_time_ps", "gmx_check",
    }, "legacy_edr_evidence_keys_ne")
    relpath = "%s/%s" % (run_id.removeprefix("runs_panel38/"), name)
    _validate_readback_file(item["file"], relpath)
    _require(item["frames"] == frames and item["timestep_ps"] == "100"
             and item["first_time_ps"] == first_time and item["last_time_ps"] == last_time,
             "legacy_edr_cadence_or_terminal_ne")
    _validate_readonly_transcript(item["gmx_check"], "check", os.path.join(root, relpath))
    _require(item["gmx_check"]["argv"][0] == gmx, "legacy_edr_gmx_realpath_ne_capture")


def join_legacy_probe_capture(probe, xtc_sha_rows, probe_spec):
    """Join the metadata probe to a separate transparent XTC byte-stream hash pass."""
    _require(isinstance(probe, dict) and frozenset(probe) == LEGACY_PROBE_TOP_KEYS,
             "legacy_probe_top_keys_ne")
    _require(probe["schema"] == LEGACY_PROBE_SCHEMA, "legacy_probe_schema_ne")
    _require(isinstance(probe_spec, dict) and set(probe_spec) == {"relpath", "size", "sha256"}
             and _canonical_relpath(probe_spec["relpath"])
             and type(probe_spec["size"]) is int and probe_spec["size"] > 0
             and _is_sha(probe_spec["sha256"]), "legacy_probe_spec_identity_invalid")
    _require(isinstance(xtc_sha_rows, list), "legacy_xtc_sha_rows_not_list")
    _require(all(isinstance(row, dict) and set(row) == {"relpath", "sha256"}
                 and _canonical_relpath(row["relpath"]) and _is_sha(row["sha256"])
                 for row in xtc_sha_rows), "legacy_xtc_sha_row_invalid")
    sha_by_relpath = {row["relpath"]: row["sha256"] for row in xtc_sha_rows}
    _require(len(sha_by_relpath) == len(xtc_sha_rows), "legacy_xtc_sha_duplicate_relpath")

    before = json.loads(json.dumps(probe, allow_nan=False))
    out = json.loads(json.dumps(probe, allow_nan=False))
    expected_relpaths = []
    for row in out["runs"]:
        for segment in row["segments"].values():
            _validate_readback_file(segment, segment["relpath"], sha_required=False)
            expected_relpaths.append(segment["relpath"])
            _require(segment["relpath"] in sha_by_relpath, "legacy_xtc_sha_missing")
            segment["sha256"] = sha_by_relpath[segment["relpath"]]
            segment.pop("sha256_source")
    _require(sorted(expected_relpaths) == sorted(sha_by_relpath), "legacy_xtc_sha_domain_ne_segments")
    out["schema"] = LEGACY_CAPTURE_SCHEMA
    out["probe_schema"] = LEGACY_PROBE_SCHEMA
    out["probe_output_digest_before_xtc_join"] = _digest(before)
    out["probe_spec"] = dict(probe_spec)
    ordered = sorted(xtc_sha_rows, key=lambda row: row["relpath"])
    out["xtc_sha256_pass"] = {
        "algorithm": "sha256", "implementation": "sha256sum",
        "file_count": len(ordered), "rows_digest": _digest(ordered),
    }
    return out


def validate_legacy_capture(capture):
    _require(isinstance(capture, dict), "legacy_capture_not_dict")
    extra = {"probe_schema", "probe_output_digest_before_xtc_join", "probe_spec", "xtc_sha256_pass"}
    _require(set(capture) == set(LEGACY_PROBE_TOP_KEYS) | extra, "legacy_capture_top_keys_ne")
    _require(capture["schema"] == LEGACY_CAPTURE_SCHEMA
             and capture["probe_schema"] == LEGACY_PROBE_SCHEMA,
             "legacy_capture_schema_ne")
    _require(capture["scope"] == "STRICTLY_READ_ONLY_METADATA_AND_BYTE_IDENTITY"
             and capture["execution_authority"] is False and capture["remote_writes"] == 0
             and capture["mdrun_invocations"] == 0
             and capture["trajectory_coordinates_read"] is False
             and capture["science_values_reported"] is False,
             "legacy_capture_scope_ne_readonly")
    _require(isinstance(capture["hostname"], str) and capture["hostname"]
             and isinstance(capture["boot_id"], str)
             and bool(re.fullmatch(r"[0-9a-f-]{36}", capture["boot_id"])),
             "legacy_capture_host_boot_invalid")
    root = capture["root"]
    _require(root == "<node>/runs_panel38"
             and type(capture["root_st_dev"]) is int and capture["root_st_dev"] > 0,
             "legacy_capture_root_ne")
    gmx = capture["gmx"]
    _require(isinstance(gmx, dict) and set(gmx) == {"realpath", "size", "sha256"}
             and os.path.isabs(gmx["realpath"]) and type(gmx["size"]) is int and gmx["size"] > 0
             and gmx["sha256"] == LEGACY_GMX_SHA256, "legacy_capture_gmx_identity_ne")
    _require(isinstance(capture["probe_spec"], dict)
             and set(capture["probe_spec"]) == {"relpath", "size", "sha256"}
             and _canonical_relpath(capture["probe_spec"]["relpath"])
             and type(capture["probe_spec"]["size"]) is int and capture["probe_spec"]["size"] > 0
             and _is_sha(capture["probe_spec"]["sha256"]), "legacy_probe_spec_identity_invalid")
    xtc_pass = capture["xtc_sha256_pass"]
    _require(isinstance(xtc_pass, dict) and set(xtc_pass) == {
        "algorithm", "implementation", "file_count", "rows_digest",
    } and xtc_pass["algorithm"] == "sha256" and xtc_pass["implementation"] == "sha256sum"
        and xtc_pass["file_count"] == 224 and _is_sha(xtc_pass["rows_digest"]),
        "legacy_xtc_sha_pass_ne")

    reconstructed_probe = json.loads(json.dumps(capture, allow_nan=False))
    for key in extra:
        reconstructed_probe.pop(key)
    reconstructed_probe["schema"] = LEGACY_PROBE_SCHEMA
    for row in reconstructed_probe["runs"]:
        for segment in row["segments"].values():
            segment["sha256"] = None
            segment["sha256_source"] = "SEPARATE_SHA256SUM_BYTE_STREAM_PASS"
    _require(_is_sha(capture["probe_output_digest_before_xtc_join"])
             and _digest(reconstructed_probe) == capture["probe_output_digest_before_xtc_join"],
             "legacy_probe_output_digest_ne_reconstructed_probe")

    rows = capture["runs"]
    _require(isinstance(rows, list) and len(rows) == RUNS_PER_ARM, "legacy_capture_run_count_ne_114")
    expected_roster = _legacy_roster()
    _require([(row.get("sequence"), row.get("replicate"), row.get("run_id")) for row in rows]
             == expected_roster, "legacy_capture_roster_ne_canonical")
    run_receipts, evidence_refs, layout_counts = [], [], {LEGACY_NOAPPEND: 0, LEGACY_SINGLE_FILE: 0}
    xtc_rows = []
    for row in rows:
        _require(isinstance(row, dict) and frozenset(row) == LEGACY_RUN_PROBE_KEYS,
                 "legacy_run_probe_keys_ne")
        run_id = row["run_id"]
        expected_layout = LEGACY_SINGLE_FILE if run_id in LEGACY_SINGLE_RUN_IDS else LEGACY_NOAPPEND
        _require(row["trajectory_layout"] == expected_layout, "legacy_run_layout_ne_physical_policy")
        layout_counts[expected_layout] += 1
        segment_names = _expected_segment_names(expected_layout)
        _require(set(row["segments"]) == set(segment_names), "legacy_segment_names_ne")
        segments = {}
        for name in segment_names:
            expected_relpath = "%s/%s" % (run_id.removeprefix("runs_panel38/"), name)
            segment = _validate_readback_file(row["segments"][name], expected_relpath)
            segments[name] = dict(segment)
            xtc_rows.append({"relpath": segment["relpath"], "sha256": segment["sha256"]})
        _require(set(row["tpr"]) == {"md.tpr", "md_600.tpr"}, "legacy_tpr_names_ne")
        _validate_tpr_evidence(row["tpr"]["md.tpr"], root, run_id, "md.tpr", 15000000)
        _validate_tpr_evidence(row["tpr"]["md_600.tpr"], root, run_id, "md_600.tpr", 30000000)
        for item in row["tpr"].values():
            _require(item["gmx_dump"]["argv"][0] == gmx["realpath"],
                     "legacy_tpr_gmx_realpath_ne_capture")
        if expected_layout == LEGACY_NOAPPEND:
            _require(set(row["logs"]) == {"md.log", "md.part0002.log"}
                     and set(row["edr"]) == {"md.edr", "md.part0002.edr"},
                     "legacy_split_log_edr_names_ne")
            _validate_log_evidence(row["logs"]["md.log"], run_id, "md.log",
                                   expected_last_step=15000000, expected_last_time="300000.00000",
                                   expected_started=1, expected_finished=1, expected_nsteps=15000000)
            _validate_log_evidence(row["logs"]["md.part0002.log"], run_id, "md.part0002.log",
                                   expected_last_step=30000000, expected_last_time="600000.00000",
                                   expected_started=1, expected_finished=1, expected_nsteps=30000000)
            _validate_edr_evidence(row["edr"]["md.edr"], gmx["realpath"], root, run_id, "md.edr",
                                   frames=3001, first_time="0.000", last_time="300000.000")
            _validate_edr_evidence(row["edr"]["md.part0002.edr"], gmx["realpath"], root, run_id,
                                   "md.part0002.edr", frames=3001, first_time="300000.000",
                                   last_time="600000.000")
        else:
            _require(set(row["logs"]) == {"md.log"} and set(row["edr"]) == {"md.edr"},
                     "legacy_single_log_edr_names_ne")
            _validate_log_evidence(row["logs"]["md.log"], run_id, "md.log",
                                   expected_last_step=30000000, expected_last_time="600000.00000",
                                   expected_started=2, expected_finished=1, expected_nsteps=15000000)
            _validate_edr_evidence(row["edr"]["md.edr"], gmx["realpath"], root, run_id, "md.edr",
                                   frames=6001, first_time="0.000", last_time="600000.000")
        run_receipt = build_run_receipt(
            "M2_B1", row["sequence"], row["replicate"], run_id, expected_layout, segments,
        )
        run_receipts.append(run_receipt)
        evidence_refs.append({
            "run_id": run_id,
            "run_receipt_digest": run_receipt["receipt_digest"],
            "tpr_log_edr_evidence_digest": _digest({
                "tpr": row["tpr"], "logs": row["logs"], "edr": row["edr"],
            }),
        })
    _require(layout_counts == {LEGACY_NOAPPEND: 110, LEGACY_SINGLE_FILE: 4},
             "legacy_capture_layout_census_ne_110_4")
    _require(_digest(sorted(xtc_rows, key=lambda item: item["relpath"])) == xtc_pass["rows_digest"],
             "legacy_xtc_sha_rows_digest_ne_physical_segments")
    return {"run_receipts": run_receipts, "evidence_refs": evidence_refs,
            "layout_counts": layout_counts, "xtc_rows": xtc_rows}


def build_legacy_readback_review(capture, capture_file):
    validated = validate_legacy_capture(capture)
    _require(isinstance(capture_file, dict) and set(capture_file) == {"relpath", "size", "sha256"}
             and _canonical_relpath(capture_file["relpath"])
             and type(capture_file["size"]) is int and capture_file["size"] > 0
             and _is_sha(capture_file["sha256"]), "legacy_capture_file_identity_invalid")
    review = {
        "schema": LEGACY_REVIEW_SCHEMA,
        "status": LEGACY_READBACK_STATUS,
        "execution_authority": False,
        "remote_writes": 0,
        "mdrun_invocations": 0,
        "trajectory_coordinates_read": False,
        "science_values_reported": False,
        "capture_file": dict(capture_file),
        "hostname": capture["hostname"],
        "boot_id": capture["boot_id"],
        "root": capture["root"],
        "gmx": dict(capture["gmx"]),
        "run_count": len(validated["run_receipts"]),
        "layout_counts": validated["layout_counts"],
        "physical_xtc_segment_count": len(validated["xtc_rows"]),
        "physical_xtc_total_bytes": sum(
            segment["size"] for row in capture["runs"] for segment in row["segments"].values()),
        "tpr_projection": {
            "md_tpr": {"dt_ps": "0.02", "nsteps": 15000000, "duration_ps": 300000},
            "md_600_tpr": {"dt_ps": "0.02", "nsteps": 30000000, "duration_ps": 600000},
            "xtc_stride_ps": 20, "edr_stride_ps": 100, "log_stride_ps": 1000,
        },
        "window_source": "LOGICAL_TIME_SLOT_ONLY",
        "physical_segment_is_not_window_proxy": True,
        "run_receipts": validated["run_receipts"],
        "run_evidence_refs": validated["evidence_refs"],
        "run_receipts_digest": _digest(validated["run_receipts"]),
        "run_evidence_refs_digest": _digest(validated["evidence_refs"]),
    }
    review["review_digest"] = _digest(review)
    return review


def validate_legacy_readback_review(review, capture):
    _require(isinstance(review, dict) and _is_sha(review.get("review_digest")),
             "legacy_review_digest_invalid")
    expected = build_legacy_readback_review(capture, review.get("capture_file"))
    _require(review == expected, "legacy_review_ne_capture")
    return review
