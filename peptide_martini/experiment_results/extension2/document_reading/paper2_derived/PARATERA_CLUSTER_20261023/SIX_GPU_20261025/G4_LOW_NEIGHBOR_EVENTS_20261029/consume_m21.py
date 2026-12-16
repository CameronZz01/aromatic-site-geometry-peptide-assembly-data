"""Finite, one-process consumption of the eleven existing G4-low B sources.

Uses only saved arrays and the unmodified accepted kernel through source_adapter.
No scheduler, MD, raw-trajectory reader, source mutation, or automatic retry.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
ROOT = HERE.parent


def utc():
    return datetime.now(timezone.utc).isoformat()


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def save(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(value, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def read(path):
    return json.loads(Path(path).read_text())


def selected():
    manifest = read(HERE / "source_manifest.json")
    rows = [x for x in manifest["runs"] if x["batch"] == "B" and x["local_small_complete"]]
    rows.sort(key=lambda x: (x["aa_model"] != "AA-F", x["sequence"], x["packing_id"]))
    if len(rows) != 11 or len({x["run_id"] for x in rows}) != 11:
        raise ValueError("Expected exactly the eleven previously inventoried B sources")
    return manifest, rows


def prepare():
    import source_adapter as adapter

    _, rows = selected()
    if (ROOT / "SOURCE_SNAPSHOT.json").exists():
        raise ValueError("Existing preparation is not overwritten")
    records = []
    for row in rows:
        rid = row["run_id"]
        output = ROOT / "work" / rid
        adapter.lock_one(HERE / "source_manifest.json", rid, output, HERE / "accepted_E10.py")
        index = Path(row["remote_run_directory"]) / row["arrays_subdir"] / "READ_RESULT.json"
        destination = ROOT / "source_indexes" / (rid + ".json")
        destination.parent.mkdir(parents=True, exist_ok=True)
        with destination.open("xb") as f:
            f.write(index.read_bytes())
        lock = read(output / "INPUT_LOCK.json")
        records.append(dict(run_id=rid, source_index_sha256=sha(index),
                            source_contract_sha256=lock["contract_sha256"],
                            input_lock_sha256=sha(output / "INPUT_LOCK.json")))
    quota = Path("/sys/fs/cgroup/cpu.max")
    save(ROOT / "SOURCE_SNAPSHOT.json", dict(
        UTC=utc(), host=os.uname().nodename,
        cpu_max=quota.read_text().strip() if quota.exists() else None,
        runs=records, physical_runs=11, new_MD_runs=0, XTC_read=False,
        code_sha256={p.name: sha(p) for p in HERE.iterdir() if p.is_file()},
        note="Metadata and original small-output hashes verified before new computation; original sources unmodified."))


def consume():
    import source_adapter as adapter

    snapshot = read(ROOT / "SOURCE_SNAPSHOT.json")
    _, rows = selected()
    for name, pin in snapshot["code_sha256"].items():
        if sha(HERE / name) != pin:
            raise ValueError("Staged code changed: " + name)
    with (ROOT / ".queue.lock").open("a") as handle:
        fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        state = dict(UTC_started=utc(), pid=os.getpid(), status="RUNNING",
                     requested_processes=1, nice=os.nice(0),
                     cgroup_cpu_max=snapshot["cpu_max"], completed=[], failed=[],
                     source_runs=11, new_MD_runs=0, XTC_read=False, ROOT_acceptance=False)
        if (ROOT / "STATE.json").exists():
            raise ValueError("No automatic retry or overwrite of an earlier execution")
        save(ROOT / "STATE.json", state)
        for row in rows:
            rid = row["run_id"]
            state.update(UTC=utc(), active_run=rid)
            save(ROOT / "STATE.json", state)
            try:
                adapter.consume_one(ROOT / "work" / rid, HERE / "accepted_E10.py")
                state["completed"].append(rid)
            except Exception as exc:
                state["failed"].append(dict(run_id=rid, error=repr(exc)))
                print(json.dumps(dict(UTC=utc(), run_id=rid, error=repr(exc))), flush=True)
            save(ROOT / "STATE.json", state)
        state.update(UTC=utc(), active_run=None,
                     status="COMPLETE_CANDIDATE" if not state["failed"] else "COMPLETE_WITH_ERRORS")
        save(ROOT / "STATE.json", state)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mode", choices=("prepare", "consume"))
    args = parser.parse_args()
    {"prepare": prepare, "consume": consume}[args.mode]()
