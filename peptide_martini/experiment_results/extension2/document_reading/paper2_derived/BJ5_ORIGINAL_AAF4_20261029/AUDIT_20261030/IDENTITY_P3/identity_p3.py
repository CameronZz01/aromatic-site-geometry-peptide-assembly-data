"""Local saved-key identity closure of the original bj5 G4 AA-F p3.

The accepted E10 scientific kernel is not changed. Only its source root is
mapped to a SHA-verified collector mirror. The independent replay imports the
previously accepted audit implementation, not the producing scientific kernel.
No SSH, trajectories, MD, new threshold, or ROOT acceptance is implemented.
"""
from __future__ import annotations

import os
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
BASE = HERE.parents[1]
DERIVED = BASE.parent
EVENT_ROOT = DERIVED / "PARATERA_CLUSTER_20261023/SIX_GPU_20261025"
KERNEL = EVENT_ROOT / "G4_NEIGHBOR_EVENTS_20261028/neighbor_events.py"
LOW = EVENT_ROOT / "G4_LOW_NEIGHBOR_EVENTS_20261029"
AUDITOR = LOW / "audit_m21.py"
MIRROR = BASE / "COLLECTED/original_aaf4/remote"
RID = "g4aa_candidate__KWW__AA_F__N32__p3"
RUN = MIRROR / "work" / RID
SMALL = ("RUN_SUMMARY.json", "ARRAY_CHECK.json", "SOURCE_IDENTITY.json", "BIN_CONTRACT.json", "DISTRIBUTIONS.npz")


def utc():
    return datetime.now(timezone.utc).isoformat()


def need(good, why):
    if not bool(good):
        raise ValueError(why)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(8 * 1024**2), b""):
            h.update(block)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_bytes())


def save_new(path, value):
    with Path(path).open("x") as f:
        json.dump(value, f, ensure_ascii=False, indent=2, allow_nan=False)
        f.write("\n")


def module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    value = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(value)
    return value


def prepare():
    need(not (HERE / "INPUT_LOCK.json").exists(), "Original lock must not be overwritten")
    snap_path = BASE / "COLLECTED/original_aaf4/LATEST_SNAPSHOT.json"
    snap = read(snap_path)
    status = read(BASE / "COLLECTED/LOCAL_STATUS.json")
    need(status["integrity_ok"], "Collector integrity did not pass")
    available = read(LOW / "SOURCE_AVAILABILITY.json")
    need(sha(KERNEL) == available["kernel"]["sha256"], "Accepted E10 kernel changed")
    marker = read(RUN / "AUTO_READ_COMPLETE.json")
    need(marker["run_id"] == RID and marker["technical_and_original_read_complete"], "Original science not complete")
    native_manifest = read(RUN / "SMALL_RESULT_MANIFEST.json")
    tracked = {}
    for name, pin in native_manifest["files"].items():
        path = MIRROR / "work" / name
        need(path.resolve().is_relative_to(MIRROR.resolve()), "Native manifest outside collector")
        relative = path.relative_to(MIRROR).as_posix()
        actual = {"sha256": sha(path), "bytes": path.stat().st_size}
        need(actual == {"sha256": pin["sha256"], "bytes": pin["bytes"]}, "Native manifest SHA: " + name)
        need(actual == snap["files"][relative], "Collector snapshot SHA: " + relative)
        tracked[relative] = actual
    identity = read(RUN / "SCIENCE/SMALL_RESULTS/SOURCE_IDENTITY.json")
    summary = read(RUN / "SCIENCE/SMALL_RESULTS/RUN_SUMMARY.json")
    check = read(RUN / "SCIENCE/SMALL_RESULTS/ARRAY_CHECK.json")
    index = read(RUN / "SCIENCE/arrays/READ_RESULT.json")
    need((identity["run_id"], identity["sequence"], identity["configuration"], identity["n_peptides"])
         == (RID, "KWW", "AA-F", 32), "Original identity mismatch")
    need(summary["readout_complete"] and summary["production_ns"] == 300, "Original run not complete")
    need(check["all_checks_match"] and check["checked_frames"] == 29001, "Original static checker incomplete")
    need(index["source_identity"] == identity and index["transport_complete"] and index["selected_frames"] == 29001,
         "Source index identity or extent")
    need(index["first_selected_time_ps"] == 10000 and index["last_selected_time_ps"] == 300000,
         "Fixed original interval")
    indexpath = RUN / "SCIENCE/arrays/READ_RESULT.json"
    need("work/" + RID + "/SCIENCE/arrays/READ_RESULT.json" in tracked, "Index not in native manifest")
    small = {name: sha(RUN / "SCIENCE/SMALL_RESULTS" / name) for name in SMALL}
    for chunk in index["chunks"]:
        path = RUN / "SCIENCE/arrays" / chunk["path"]
        need(path.parent == RUN / "SCIENCE/arrays", "Chunk path is not directly under arrays")
        relative = path.relative_to(MIRROR).as_posix()
        need(relative in tracked and tracked[relative]["sha256"] == chunk["sha256"], "Chunk not bound to source manifest")
    row = dict(run_id=RID, sequence="KWW", aa_model="AA-F", batch="A", packing_id=3,
               condition="LOW", N=32, remote_run_directory=str(RUN), arrays_subdir="SCIENCE/arrays",
               original_source_run_directory=identity["run_directory"], source_identity=identity, small_sha256=small)
    contract = dict(schema="BJ5_G4_LOW_P3_IDENTITY_LOCAL_CONTRACT_v1", runs=[row],
                    mapping="M3", cutoff_nm=0.60, sample_interval_ps=100,
                    windows_ps={"main": [10000, 300000], "half_1": [10000, 155000], "half_2": [155000, 300000]},
                    half_1_right_endpoint_inclusive=False, lags_ps=[1000, 10000],
                    scope="One original KWW AA-F low-N32 p3; the other five A-batch sources are not available here")
    save_new(HERE / "SOURCE_CONTRACT.json", contract)
    save_new(HERE / "INPUT_LOCK.json", dict(UTC_before_new_result=utc(), post_hoc=True,
        contract_sha256=sha(HERE / "SOURCE_CONTRACT.json"), source_index_sha256={RID: sha(indexpath)},
        reading_note_sha256=sha(LOW / "README.md"), kernel_sha256=sha(KERNEL),
        independent_auditor_sha256=sha(AUDITOR), adapter_sha256=sha(__file__),
        source_snapshot_sha256=sha(snap_path), collector_status_sha256=sha(BASE / "COLLECTED/LOCAL_STATUS.json"),
        native_small_manifest_sha256=sha(RUN / "SMALL_RESULT_MANIFEST.json"), verified_source_files=tracked,
        path_mapping="remote_run_directory is collector-local only; source_identity is byte-preserved",
        ROOT_acceptance=False, raw_trajectory_read=False, new_MD=False))
    print(json.dumps(dict(prepared=True, run_id=RID, source_files=len(tracked), identity_runs=1)))


def consume():
    lock = read(HERE / "INPUT_LOCK.json")
    need(sha(__file__) == lock["adapter_sha256"], "Adapter changed after lock")
    need(sha(KERNEL) == lock["kernel_sha256"], "Accepted kernel changed")
    need(sha(LOW / "README.md") == lock["reading_note_sha256"], "Reading note changed")
    need(sha(HERE / "SOURCE_CONTRACT.json") == lock["contract_sha256"], "Contract changed")
    need(not (HERE / "runs" / RID / "RUN_EVENTS.json").exists(), "Do not overwrite existing completion")
    kernel = module(KERNEL, "original_accepted_E10_identity")
    kernel.HERE = HERE
    kernel.one_run(read(HERE / "SOURCE_CONTRACT.json")["runs"][0], lock)
    print(json.dumps(dict(computed=True, run_id=RID, ROOT_acceptance=False)))


def audit():
    lock = read(HERE / "INPUT_LOCK.json")
    need(sha(AUDITOR) == lock["independent_auditor_sha256"], "Independent replay implementation changed")
    need(sha(HERE / "SOURCE_CONTRACT.json") == lock["contract_sha256"], "Contract changed")
    reported_path = HERE / "runs" / RID / "RUN_EVENTS.json"
    report = read(reported_path)
    payload = reported_path.with_name("SAMPLED_EVENTS.npz")
    need(sha(payload) == report["sampled_payload_sha256"], "Sampled payload changed")
    need(report["source_index_sha256"] == lock["source_index_sha256"][RID], "Reported source index mismatch")
    need(report["sampling_status"] == "NOT_ASSESSED" and report["AA_CG_compatibility"] == "UNKNOWN"
         and report["ROOT_acceptance"] is False and report["XTC_read"] is False and report["MD_started"] is False,
         "Science state changed")
    independent = module(AUDITOR, "accepted_low_identity_independent_replay")
    checker = independent.Audit()
    with np.load(payload, allow_pickle=False) as saved:
        arrays = {name: saved[name] for name in saved.files}
    rows = independent.replay_payload(arrays, report, checker)
    output = dict(UTC=utc(), status="INDEPENDENT_SAVED_KEYS_REPLAY_PASS" if not checker.errors else "FAIL",
        run_id=RID, physical_runs=1, complete_A6_identity_comparison=False,
        checked_sample_frames=report["checked_sample_frames"], checked_sample_target_frames=report["checked_sample_target_frames"],
        checks=sum(checker.checks.values()), checks_by_category=dict(checker.checks), errors=checker.errors,
        max_error=checker.max_error, rows=rows,
        INPUT_LOCK_sha256=sha(HERE / "INPUT_LOCK.json"), RUN_EVENTS_sha256=sha(reported_path),
        SAMPLED_EVENTS_sha256=sha(payload), independent_auditor_sha256=sha(AUDITOR),
        sampling_status="NOT_ASSESSED", AA_CG_compatibility="UNKNOWN", ROOT_acceptance=False,
        raw_trajectory_read=False, new_MD=False,
        limits=["Only the completed p3 has source keys locally; no six-run A comparison can be inferred.",
                "Endpoint retention allows exit and return; it is not continuous residence time.",
                "LENS and J obey an event-level identity and are not independent evidence.",
                "Frames, targets, lags and windows are not independent physical repeats."])
    need(not (HERE / "INDEPENDENT_AUDIT.json").exists(), "Existing audit must not be overwritten")
    save_new(HERE / "INDEPENDENT_AUDIT.json", output)
    print(json.dumps({key: output[key] for key in ("status", "run_id", "checks", "errors")}))
    need(not checker.errors, "Independent saved-key replay failed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("prepare", "consume", "audit"))
    args = parser.parse_args()
    {"prepare": prepare, "consume": consume, "audit": audit}[args.mode]()
