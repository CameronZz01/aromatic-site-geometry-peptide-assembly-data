"""Independent local replay of M2.1 low-G4 saved partner identity products.

Consumes EXECUTION_M21/{code,source_indexes,work}; no producer import, remote
command, coordinate/contact reconstruction, or mutation of source products.
"""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
N = 32
FIELDS = ("old", "new_total", "retained", "gained", "lost", "R", "LENS", "J")
WINDOWS = {"main": (10000., 300000., True),
           "half_1": (10000., 155000., False), "half_2": (155000., 300000., True)}
SMALL = ("RUN_SUMMARY.json", "ARRAY_CHECK.json", "SOURCE_IDENTITY.json", "BIN_CONTRACT.json", "DISTRIBUTIONS.npz")


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def canonical_sha(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()).hexdigest()


def save(path, value):
    path = Path(path)
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    temporary.replace(path)


class Audit:
    def __init__(self):
        self.checks = Counter()
        self.errors = []
        self.max_error = {}

    def check(self, name, good):
        self.checks[name] += 1
        if not bool(good):
            self.errors.append(name)

    def require(self, name, good):
        self.check(name, good)
        if not bool(good):
            raise ValueError(name)

    def close(self, name, actual, expected, tolerance=1e-12):
        actual, expected = np.asarray(actual), np.asarray(expected)
        self.require(name + "_shape", actual.shape == expected.shape)
        self.check(name + "_coverage", np.array_equal(np.isfinite(actual), np.isfinite(expected)))
        finite = np.isfinite(actual) & np.isfinite(expected)
        error = float(np.max(np.abs(actual[finite] - expected[finite]))) if finite.any() else 0.
        self.max_error[name] = max(error, self.max_error.get(name, 0.))
        self.check(name, error <= tolerance)


def bitcounts(array):
    return np.fromiter((int(v).bit_count() for v in array.ravel()),
                       dtype=np.int16, count=array.size).reshape(array.shape)


def defined_summary(values):
    finite = np.isfinite(values)
    counts = finite.sum(axis=1)
    means = np.array([math.fsum(row[np.isfinite(row)]) / int(count) if count else np.nan
                      for row, count in zip(values, counts)])
    good = np.isfinite(means)
    return dict(equal_frame_mean=math.fsum(means[good]) / int(good.sum()) if good.any() else None,
                defined_target_pairs=int(finite.sum()), all_target_pairs=int(values.size),
                defined_time_pairs=int(good.sum()), all_time_pairs=len(values))


def replay_payload(arrays, reported, audit):
    """Independent integer-key and bit_count/explicit-ID replay of one run."""
    ts = arrays["time_ps"]
    masks = arrays["partner_masks"]
    t = len(ts)
    audit.require("fixed_grid", np.array_equal(ts, np.arange(10000, 300001, 100))
                  and masks.shape == (2901, N, 2) and masks.dtype == np.uint32)
    keys = arrays["residue_keys"].astype(np.int64)
    offsets = arrays["residue_key_offsets"]
    audit.require("key_offsets", len(offsets) == t+1 and offsets[0] == 0
                  and offsets[-1] == len(keys) and (np.diff(offsets) >= 0).all())
    frame = np.repeat(np.arange(t), np.diff(offsets))
    left, right = keys // 64, keys % 64
    audit.require("key_domains", ((left >= 0) & (right < 64) & (left < right)
                                  & (left//2 != right//2)).all())
    audit.check("no_duplicate_frame_keys", len(np.unique(frame*4096 + keys)) == len(keys))
    rebuilt = np.zeros_like(masks)
    np.bitwise_or.at(rebuilt, (frame, left//2, left % 2),
                     np.left_shift(np.uint32(1), (right//2).astype(np.uint32)))
    np.bitwise_or.at(rebuilt, (frame, right//2, right % 2),
                     np.left_shift(np.uint32(1), (left//2).astype(np.uint32)))
    audit.check("residue_keys_to_masks_exact", np.array_equal(rebuilt, masks))
    n1, n2 = bitcounts(masks[:, :, 0]), bitcounts(masks[:, :, 1])
    shared = bitcounts(masks[:, :, 0] & masks[:, :, 1])
    union = bitcounts(masks[:, :, 0] | masks[:, :, 1])
    incident = np.zeros((t, N), dtype=np.int16)
    np.add.at(incident, (frame, left//2), 1)
    np.add.at(incident, (frame, right//2), 1)
    o = np.divide(shared, union, out=np.full(union.shape, np.nan), where=union > 0)
    audit.close("saved_static_count_regression", np.stack((n1, n2, shared, union, incident, o), axis=-1),
                arrays["source_sites_six_fields"])
    for name, shape in (("M3_geometry", (t, N, 4)), ("chemical_geometry", (t, N, 2))):
        audit.check("geometry_shape_" + name, arrays[name].shape == shape)
    states = np.zeros((t, N, N), dtype=np.uint8)
    for partner in range(N):
        one = (masks[:, :, 0] >> np.uint32(partner)) & np.uint32(1)
        two = (masks[:, :, 1] >> np.uint32(partner)) & np.uint32(1)
        states[:, :, partner] = np.where(one, np.where(two, 2, 1), np.where(two, 3, 0))
    audit.check("no_self_partner", not states[:, np.arange(N), np.arange(N)].any())
    rows = []
    for lag in (1000, 10000):
        step = lag // 100
        tag = f"tau{lag}ps"
        old_times, new_times = ts[:-step], ts[step:]
        audit.close("pair_times_old", arrays[tag+"__time_old_ps"], old_times, 0)
        audit.close("pair_times_new", arrays[tag+"__time_new_ps"], new_times, 0)
        transition = np.zeros((len(old_times), 4, 4), dtype=np.int64)
        for target in range(N):
            for partner in range(N):
                if target != partner:
                    np.add.at(transition, (np.arange(len(old_times)), states[:-step, target, partner],
                                          states[step:, target, partner]), 1)
        audit.close("all_ID_transition_counts", transition, arrays[tag+"__state_transitions"], 0)
        role_masks = {"site1": masks[:, :, 0], "site2": masks[:, :, 1],
                      "union": masks[:, :, 0] | masks[:, :, 1]}
        for role, mask in role_masks.items():
            old, new = mask[:-step], mask[step:]
            oldn, newn = bitcounts(old), bitcounts(new)
            retained, gained, lost = bitcounts(old & new), bitcounts(new & ~old), bitcounts(old & ~new)
            audit.check("old_count_conservation", np.array_equal(oldn, retained+lost))
            audit.check("new_count_conservation", np.array_equal(newn, retained+gained))
            r = np.divide(retained, oldn, out=np.full(oldn.shape, np.nan), where=oldn > 0)
            lens = np.divide(lost+gained, oldn+newn, out=np.full(oldn.shape, np.nan), where=oldn+newn > 0)
            j = np.divide(retained, oldn+newn-retained, out=np.full(oldn.shape, np.nan),
                          where=oldn+newn-retained > 0)
            values = np.stack((oldn, newn, retained, gained, lost, r, lens, j), axis=-1)
            audit.close("all_per_target_events", values, arrays[tag+"__"+role+"__events"])
            audit.close("LENS_J_identity", lens, (1-j)/(1+j))
            for window, (lo, hi, right_inclusive) in WINDOWS.items():
                selected = (old_times >= lo) & ((new_times <= hi) if right_inclusive else (new_times < hi))
                saved = reported["window_lag_reports"][tag][role][window]
                audit.check("window_pair_count", saved["time_pairs"] == int(selected.sum()))
                replayed = {}
                for i, field in enumerate(FIELDS):
                    computed = defined_summary(values[selected, :, i])
                    reference = saved["metrics"][field]
                    for key in ("defined_target_pairs", "all_target_pairs", "defined_time_pairs", "all_time_pairs"):
                        audit.check("defined_coverage_" + key, computed[key] == reference[key])
                    if computed["equal_frame_mean"] is None:
                        audit.check("undefined_mean", reference["equal_frame_mean"] is None)
                    else:
                        audit.close("equal_defined_frame_mean", computed["equal_frame_mean"], reference["equal_frame_mean"])
                    replayed[field] = computed
                row = dict(**reported["run"], lag_ns=lag/1000, role=role, window=window,
                           time_pairs=int(selected.sum()), metric_coverage=replayed,
                           **{field: replayed[field]["equal_frame_mean"] for field in FIELDS})
                if role == "union":
                    matrix = transition[selected].sum(0)
                    audit.close("window_state_transition_counts", matrix, saved["state_transition_counts"], 0)
                    row["state_transition_counts"] = matrix.tolist()
                rows.append(row)
    return rows


def audit_execution(execution, project, partial=False):
    execution, project = Path(execution).resolve(), Path(project).resolve()
    code = execution/"code"
    manifest_path = code/"source_manifest.json"
    manifest = read(manifest_path)
    expected = [r for r in manifest["runs"] if r["batch"] == "B" and r["local_small_complete"]]
    audit = Audit()
    audit.require("fixed_B11_source_scope", len(expected) == 11 and all(r["N"] == N for r in expected))
    audit.require("accepted_kernel_pin", sha(code/"accepted_E10.py") == manifest["kernel"]["sha256"])
    rows, sources, pending = [], [], []
    for expected_row in expected:
        rid = expected_row["run_id"]
        work = execution/"work"/rid
        result_path = work/"runs"/rid/"RUN_EVENTS.json"
        if not result_path.is_file():
            pending.append(rid)
            if partial:
                continue
            raise FileNotFoundError(result_path)
        contract_path, lock_path = work/"SOURCE_CONTRACT.json", work/"INPUT_LOCK.json"
        contract, lock = read(contract_path), read(lock_path)
        audit.require("contract_SHA", sha(contract_path) == lock["contract_sha256"])
        audit.require("source_manifest_SHA", contract["source_manifest_sha256"] == sha(manifest_path))
        audit.require("adapter_SHA", sha(code/"source_adapter.py") == lock["adapter_sha256"])
        audit.require("reading_note_SHA", sha(code/"README.md") == lock["reading_note_sha256"])
        audit.require("kernel_SHA", sha(code/"accepted_E10.py") == lock["kernel_sha256"])
        audit.require("one_original_run", len(contract["runs"]) == 1)
        row = contract["runs"][0]
        audit.require("manifest_row_binding", all(row[k] == v for k, v in expected_row.items()))
        index_path = execution/"source_indexes"/(rid+".json")
        index = read(index_path)
        audit.require("source_index_SHA", sha(index_path) == lock["source_index_sha256"][rid])
        audit.require("source_identity_canonical_SHA", canonical_sha(index["source_identity"])
                      == expected_row["source_identity_canonical_sha256"])
        audit.require("source_identity_exact", row["source_identity"] == index["source_identity"])
        audit.require("source_index_complete", index["transport_complete"] and index["selected_frames"] == 29001)
        local_small = project/expected_row["local_small_directory"]
        for name, pin in expected_row["small_sha256"].items():
            audit.require("accepted_small_SHA_"+name, sha(local_small/name) == pin)
        reported = read(result_path)
        audit.require("reported_run_binding", reported["run"] == {k: row[k] for k in ("run_id", "sequence", "aa_model", "batch", "packing_id")})
        audit.require("reported_source_binding", reported["source_index_sha256"] == lock["source_index_sha256"][rid]
                      and reported["arrays_subdir"] == row["arrays_subdir"]
                      and reported["source_contract_sha256"] == lock["contract_sha256"]
                      and reported["reading_note_sha256"] == lock["reading_note_sha256"])
        audit.require("sampling_states_unchanged", reported["sampling_status"] == "NOT_ASSESSED"
                      and reported["AA_CG_compatibility"] == "UNKNOWN" and reported["XTC_read"] is False
                      and reported["MD_started"] is False and reported["ROOT_acceptance"] is False)
        payload = result_path.with_name("SAMPLED_EVENTS.npz")
        audit.require("payload_SHA", sha(payload) == reported["sampled_payload_sha256"])
        with np.load(payload, allow_pickle=False) as z:
            arrays = {k: z[k] for k in z.files}
        rows.extend(replay_payload(arrays, reported, audit))
        sources.append(dict(run_id=rid, work_directory=str(work.relative_to(execution)),
                            SOURCE_CONTRACT_sha256=sha(contract_path), INPUT_LOCK_sha256=sha(lock_path),
                            source_index_sha256=sha(index_path), RUN_EVENTS_sha256=sha(result_path),
                            SAMPLED_EVENTS_sha256=sha(payload)))
        print("audited", rid, flush=True)
    complete_ids = {r["run_id"] for r in sources}
    groups = [dict(aa_model=aa, batch="B", complete_run_count=sum(r["run_id"] in complete_ids for r in expected if r["aa_model"] == aa),
                   complete_sixrun_comparison=all(any(r["sequence"] == s and r["aa_model"] == aa and r["packing_id"] == k
                                                    and r["run_id"] in complete_ids for r in expected)
                                                  for s in ("KWW", "WKW") for k in (1, 2, 3)))
              for aa in ("AA-C", "AA-F")]
    output = dict(UTC=datetime.now(timezone.utc).isoformat(),
                  status="INDEPENDENT_G4_LOW_IDENTITY_REPLAY_PASS" if not audit.errors else "FAIL",
                  source_scope="B batch11 original complete small sources, not24 complete identity runs",
                  physical_runs=len(sources), requested_runs=11, requested_scope_complete=not pending,
                  pending_run_ids=pending, comparisons=groups,
                  checks=sum(audit.checks.values()), checks_by_category=dict(audit.checks),
                  errors=audit.errors, max_error=audit.max_error, rows=rows, source_files=sources,
                  source_manifest_sha256=sha(manifest_path), script_sha256=sha(__file__),
                  sampling_status="NOT_ASSESSED", AA_CG_compatibility="UNKNOWN", ROOT_acceptance=False,
                  raw_trajectory_read=False, new_MD=False,
                  limits=["Sampled IDs are independently replayed; source contacts are not reconstructed from atom coordinates.",
                          "Same endpoint ID does not establish uninterrupted residence; R/J/LENS are related measurements.",
                          "Frames, targets, lags and windows are not independent physical repeats."])
    save(execution/"INDEPENDENT_AUDIT.json", output)
    print(json.dumps({k: output[k] for k in ("status", "physical_runs", "requested_scope_complete", "checks", "errors")}))
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--execution", default=str(HERE/"EXECUTION_M21"))
    parser.add_argument("--project", required=True)
    parser.add_argument("--partial", action="store_true")
    args = parser.parse_args()
    result = audit_execution(args.execution, args.project, args.partial)
    if result["errors"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
