#!/usr/bin/env python3
"""Sparse aromatic keys -> single preselected-target endpoint identities.

Generic N >= 2 decoder; production CLI enforces the original N200 interface.
No trajectory reading, MD dispatch, all-bead graph, or sampling qualification.
"""
from __future__ import annotations

import os
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import numpy as np

EVENT_FIELDS = ("old", "new_total", "retained", "gained", "lost", "R", "LENS", "J")
STATIC_FIELDS = ("n1", "n2", "I_site", "U", "A", "O", "n1_only", "n2_only")
STATE_ORDER = ("none", "site1_only", "shared", "site2_only")
LAGS_PS = (1000, 10000)
WINDOWS = {"primary": (500, 299500), "late": (300500, 599500)}
SOURCE_STATUS = "SINGLE_TARGET_FIXED_TERM_READOUT_NOT_GROUP_OR_SAMPLING_ACCEPTANCE"


def need(ok, why):
    if not ok:
        raise ValueError(why)


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def save_json(path, value):
    path = Path(path)
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(value, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


def decode_target(keys, n, target_id):
    """Return site-by-partner booleans and sampled target static counts.

    Partner residue slots remain encoded in input keys. Multiple aromatic edges
    to one partner count once per target site, but each edge contributes to A.
    """
    need(isinstance(n, (int, np.integer)) and n >= 2, "bad_N")
    need(isinstance(target_id, (int, np.integer)) and 0 <= target_id < n, "bad_target_id")
    keys = np.asarray(keys)
    need(keys.ndim == 1 and np.issubdtype(keys.dtype, np.integer), "keys_integer_vector_required")
    need(np.all(keys >= 0), "negative_key")
    need(len(keys) < 2 or np.all(keys[1:] > keys[:-1]), "keys_not_sorted_unique")
    left, right = keys // (2 * n), keys % (2 * n)
    need(np.all((left >= 0) & (left < right) & (right < 2 * n)), "noncanonical_residue_key")
    need(np.all(left // 2 != right // 2), "intramolecular_key")
    neighbors = np.zeros((2, n), dtype=bool)
    incident = 0
    for source, other in ((left, right), (right, left)):
        chosen = source // 2 == target_id
        slots = source[chosen] % 2
        partners = other[chosen] // 2
        neighbors[slots, partners] = True
        incident += int(chosen.sum())
    need(not neighbors[:, target_id].any(), "self_partner")
    n1, n2 = neighbors.sum(axis=1).tolist()
    shared = int(np.logical_and(*neighbors).sum())
    union = int(np.logical_or(*neighbors).sum())
    values = np.asarray([n1, n2, shared, union, incident, shared / union if union else np.nan,
                         n1 - shared, n2 - shared], dtype=float)
    return neighbors, values


def exact_pairs(time_ps, lag_ps):
    """Pair exact timestamps; missing samples never masquerade as fixed steps."""
    time_ps = np.asarray(time_ps)
    need(time_ps.ndim == 1 and np.isfinite(time_ps).all(), "time_vector_required")
    need(np.array_equal(time_ps, np.floor(time_ps)), "integer_ps_times_required")
    need(len(time_ps) < 2 or np.all(np.diff(time_ps) > 0), "times_not_strictly_increasing")
    need(isinstance(lag_ps, (int, np.integer)) and lag_ps > 0, "positive_integer_lag_required")
    wanted = time_ps + lag_ps
    j = np.searchsorted(time_ps, wanted)
    valid = j < len(time_ps)
    valid[valid] &= time_ps[j[valid]] == wanted[valid]
    i = np.flatnonzero(valid)
    return i, j[valid]


def metric_summary(values):
    values = np.asarray(values)
    finite = np.isfinite(values)
    return {"equal_time_pair_mean": float(values[finite].mean()) if finite.any() else None,
            "defined_target_pairs": int(finite.sum()), "all_target_pairs": int(values.size),
            "defined_time_pairs": int(finite.sum()), "all_time_pairs": int(values.size)}


def endpoint_events(neighbors, time_ps, target_id, lags_ps=LAGS_PS, windows=WINDOWS):
    neighbors = np.asarray(neighbors)
    time_ps = np.asarray(time_ps)
    need(neighbors.dtype == bool and neighbors.ndim == 3 and neighbors.shape[:2] == (len(time_ps), 2), "neighbor_dimensions_or_type")
    n = neighbors.shape[2]
    need(0 <= target_id < n and not neighbors[:, :, target_id].any(), "self_partner")
    # Check the grid even if no lag has enough pairs.
    exact_pairs(time_ps, int(lags_ps[0]))
    state = np.asarray([0, 1, 3, 2], dtype=np.uint8)[neighbors[:, 0].astype(np.uint8) + 2 * neighbors[:, 1].astype(np.uint8)]
    partner_ids = np.asarray([i for i in range(n) if i != target_id], dtype=np.int64)
    arrays = {"partner_ids": partner_ids, "site_partner_presence": neighbors, "partner_states": state[:, partner_ids]}
    report = {}
    roles = {"site1": neighbors[:, 0], "site2": neighbors[:, 1], "union": neighbors.any(axis=1)}
    for lag in lags_ps:
        old_idx, new_idx = exact_pairs(time_ps, lag)
        old_t, new_t = time_ps[old_idx], time_ps[new_idx]
        tag = f"tau{lag}ps"
        arrays[tag + "__index_old"] = old_idx
        arrays[tag + "__index_new"] = new_idx
        arrays[tag + "__time_old_ps"] = old_t
        arrays[tag + "__time_new_ps"] = new_t
        code = state[old_idx][:, partner_ids] * 4 + state[new_idx][:, partner_ids]
        transitions = np.asarray([np.bincount(row, minlength=16).reshape(4, 4) for row in code], dtype=np.int64).reshape(-1, 4, 4)
        need(np.all(transitions.sum(axis=(1, 2)) == n - 1), "transition_conservation")
        arrays[tag + "__state_transitions"] = transitions
        report[tag] = {}
        for role, bits in roles.items():
            old, new = bits[old_idx], bits[new_idx]
            oldn, newn = old.sum(axis=1), new.sum(axis=1)
            retained = (old & new).sum(axis=1)
            gained, lost = (~old & new).sum(axis=1), (old & ~new).sum(axis=1)
            need(np.array_equal(oldn, retained + lost) and np.array_equal(newn, retained + gained), "event_conservation")
            den = oldn + newn
            r = np.divide(retained, oldn, out=np.full(oldn.shape, np.nan), where=oldn > 0)
            lens = np.divide(gained + lost, den, out=np.full(den.shape, np.nan), where=den > 0)
            j = np.divide(retained, den - retained, out=np.full(den.shape, np.nan), where=den - retained > 0)
            defined = den > 0
            need(np.allclose(lens[defined], (1 - j[defined]) / (1 + j[defined]), atol=1e-15, rtol=0), "LENS_J_identity")
            events = np.column_stack([oldn, newn, retained, gained, lost, r, lens, j])
            arrays[tag + "__" + role + "__events"] = events
            report[tag][role] = {}
            for window, (lo, hi) in windows.items():
                need(lo <= hi, "bad_window")
                keep = (old_t >= lo) & (new_t <= hi)
                expected = (time_ps >= lo) & (time_ps + lag <= hi)
                z = events[keep]
                entry = {"time_pairs": int(keep.sum()),
                         "missing_expected_new_endpoints": int(expected.sum() - keep.sum()),
                         "metrics": {field: metric_summary(z[:, k]) for k, field in enumerate(EVENT_FIELDS)}}
                if role == "union":
                    counts = transitions[keep].sum(axis=0)
                    entry["state_transition_counts"] = counts.tolist()
                    entry["state_transition_counts_per_target_time_pair"] = (counts / keep.sum()).tolist() if keep.any() else None
                report[tag][role][window] = entry
    return arrays, report


def consume(source, output):
    source, output = Path(source), Path(output)
    need(not output.exists(), "new_output_directory_required")
    summary_path, complete_path = source / "RUN_SUMMARY.json", source / "COMPLETE.json"
    summary, complete = json.loads(summary_path.read_text()), json.loads(complete_path.read_text())
    input_sha = {p.name: sha(p) for p in (summary_path, complete_path, source / "TARGET_FRAMES.npz")}
    need(complete["summary_sha256"] == input_sha["RUN_SUMMARY.json"], "summary_SHA_mismatch")
    need(summary["arrays_sha256"]["TARGET_FRAMES.npz"] == input_sha["TARGET_FRAMES.npz"], "array_SHA_mismatch")
    need(summary["status"] == complete["status"] == SOURCE_STATUS, "incomplete_source_status")
    row = summary["run_identity"]
    need(row["run_id"] == complete["run_id"] and row["N"] == 200 and row["target_id_0based"] == 0, "registered_preselected_target_required")
    need(summary["window_indices"] == [["primary", 0, 300], ["late", 300, 600]], "source_window_mismatch")
    with np.load(source / "TARGET_FRAMES.npz", allow_pickle=False) as data:
        n, target_id = int(data["n_peptides"]), int(data["target_id"])
        time_ps = data["time_ps"].copy()
        values, fields = data["values"], data["fields"].tolist()
        keys, offsets = data["residue_keys"], data["residue_key_offsets"]
        need(n == row["N"] and target_id == row["target_id_0based"], "array_target_identity_mismatch")
        need(np.array_equal(time_ps, np.arange(500, 600000, 1000)), "registered_time_grid_required")
        need(values.shape == (600, len(fields)) and len(set(fields)) == len(fields), "source_values_shape")
        need(offsets.ndim == 1 and np.issubdtype(offsets.dtype, np.integer) and len(offsets) == 601 and offsets[0] == 0 and offsets[-1] == len(keys) and np.all(np.diff(offsets) >= 0), "bad_sparse_offsets")
        presence, static_rows = [], []
        for k in range(len(time_ps)):
            bits, static = decode_target(keys[offsets[k]:offsets[k + 1]], n, target_id)
            presence.append(bits)
            static_rows.append(static)
        static = np.asarray(static_rows)
        ref = values[:, [fields.index(k) for k in STATIC_FIELDS]]
        need(np.array_equal(np.isfinite(static), np.isfinite(ref)), "static_coverage_regression_failed")
        need(np.array_equal(static[:, :5], ref[:, :5]) and np.array_equal(static[:, 6:], ref[:, 6:]), "static_count_regression_failed")
        error = float(np.nanmax(np.abs(static[:, 5] - ref[:, 5]))) if np.isfinite(static[:, 5]).any() else 0.0
        need(error <= 1e-12, "static_O_regression_failed")
    arrays, report = endpoint_events(np.asarray(presence), time_ps, target_id)
    static_windows = {}
    for name, (lo, hi) in WINDOWS.items():
        z = static[(time_ps >= lo) & (time_ps <= hi)]
        static_windows[name] = {field: metric_summary(z[:, j]) for j, field in enumerate(STATIC_FIELDS)}
    need(all(sha(source / name) == digest for name, digest in input_sha.items()), "source_changed_during_read")
    output.mkdir(parents=True)
    with (output / "TARGET_EVENTS.npz").open("wb") as stream:
        np.savez_compressed(stream, time_ps=time_ps, static_fields=np.asarray(STATIC_FIELDS), static_values=static,
                            event_fields=np.asarray(EVENT_FIELDS), target_id=target_id, n_peptides=n, **arrays)
    result = {"UTC": datetime.now(timezone.utc).isoformat(), "status": "COMPUTED_CANDIDATE_NOT_ROOT_ACCEPTED",
              "run_identity": row, "source_files_sha256": input_sha, "source_path_relative_to_protocol_root": str(source.relative_to(Path(__file__).parent.parent)) if source.is_relative_to(Path(__file__).parent.parent) else source.name,
              "source_provenance": {k: summary.get(k) for k in ("source_files", "contact_key_rule", "site_definition")},
              "reading_note_sha256": sha(Path(__file__).with_name("READING_NOTE.md")), "consumer_sha256": sha(__file__),
              "target_events_sha256": sha(output / "TARGET_EVENTS.npz"), "potential_partners": n - 1,
              "checked_frames": len(time_ps), "static_counts_exact": True, "static_O_max_error": error,
              "static_windows": static_windows, "window_lag_reports": report, "event_fields": list(EVENT_FIELDS),
              "state_order": list(STATE_ORDER), "lags_ps": list(LAGS_PS), "windows_ps_inclusive": WINDOWS,
              "sampling_status": "NOT_ASSESSED", "AA_CG_compatibility": "UNKNOWN", "ROOT_acceptance": False,
              "replicate_unit": "one preselected target in one independent common box; paired arms do not add independent boxes",
              "XTC_read": False, "MD_started": False, "continuous_lifetime": False}
    save_json(output / "RUN_EVENTS.json", result)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    answer = consume(args.source, args.output)
    print(json.dumps({"run_id": answer["run_identity"]["run_id"], "status": answer["status"], "checked_frames": answer["checked_frames"]}))
