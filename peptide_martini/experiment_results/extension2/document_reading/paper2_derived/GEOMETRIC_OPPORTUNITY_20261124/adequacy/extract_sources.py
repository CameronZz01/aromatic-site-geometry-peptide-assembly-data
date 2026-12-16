#!/usr/bin/env python3
"""Invoke the unchanged extractor for the six ROOT-fixed technical sources.

One completed source per invocation, or --finalize after all six. Records only
coordinate/source integrity and original-mask replay, never mask populations.
"""
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import time

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
FIXED_SHA = "adefc8d91ce1d61a7d5423182849609d376abc37cad4989f64557b54c24372ba"


def require(ok, why):
    if not ok:
        raise RuntimeError(why)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(8 << 20), b""):
            h.update(block)
    return h.hexdigest()


def utc():
    return datetime.now(timezone.utc).isoformat()


def write_new(path, record):
    path = Path(path)
    require(not path.exists(), "record_exists_no_overwrite")
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record, ensure_ascii=False, indent=2) + "\n")


def preflight():
    fixed_path = HERE / "ROOT_EXTRACTION_FIXED.json"
    require(sha(fixed_path) == FIXED_SHA, "root_fixed_changed")
    fixed = json.loads(fixed_path.read_text())
    require(fixed["status"] == "FIXED" and fixed["fixed_by"] == "ROOT"
            and fixed["evidence_class"] == "TECHNICAL_ADEQUACY_ONLY", "root_fixed_scope")
    for path_key, hash_key in (("source_manifest", "source_manifest_sha256"),
                               ("protocol", "protocol_sha256"), ("extractor", "extractor_sha256")):
        require(sha(fixed[path_key]) == fixed[hash_key], "fixed_input_hash:" + path_key)
    manifest = json.loads(Path(fixed["source_manifest"]).read_text())
    require(fixed["planned_runs"] == len(manifest["sources"]) == 6, "six_source_scope")
    require(fixed["time_ns"] == manifest["time_ns"] == [10, 60, 110, 160, 210, 260, 310, 360, 410, 460, 510, 560], "time_grid")
    return fixed, manifest


def run_one(run_id):
    fixed, manifest = preflight()
    rows = [r for r in manifest["sources"] if r["run_id"] == run_id]
    require(len(rows) == 1, "unplanned_run_id")
    row = rows[0]
    # A new download must have a completed hash receipt. Existing earlier cache
    # is rehashed here and by the original extractor, not treated as a new download.
    if not row["already_local"]:
        receipt = json.loads((HERE / "downloads" / (run_id + ".json")).read_text())
        require(receipt["status"] == "DOWNLOADED_AND_SHA_VERIFIED"
                and receipt["sha256"] == row["xtc_sha256"], "download_not_verified")
    for path_key, hash_key in (("local_xtc", "xtc_sha256"), ("label_gro", "label_gro_sha256"),
                               ("runs_json", "runs_json_sha256"), ("source_identity", "source_identity_sha256"),
                               ("accepted_sites", "accepted_sites_sha256")):
        require(sha(row[path_key]) == row[hash_key], "source_hash:" + path_key)
    out = Path(row["planned_output"])
    require(not out.exists(), "output_exists_no_retry")
    argv = [sys.executable, "-B", fixed["extractor"], "--technical-gro", row["label_gro"],
            "--configuration", row["configuration"], "--source-run-id", run_id,
            "--xtc", row["local_xtc"], "--explicit-times-ps", *map(str, manifest["time_ps"]),
            "--runs-json", row["runs_json"], "--accepted-sites", row["accepted_sites"],
            "--identity-json", row["source_identity"], "--out", str(out)]
    before = dict(schema="geometry-adequacy-extraction-execution-v1", status="STARTED_TECHNICAL_ONLY",
                  started_utc=utc(), run_id=run_id, argv=argv, fixed_sha256=FIXED_SHA,
                  source_manifest_sha256=fixed["source_manifest_sha256"],
                  extractor_sha256=fixed["extractor_sha256"], no_native_population_statistics=True)
    write_new(HERE / "execution" / (run_id + ".before.json"), before)
    t0 = time.perf_counter()
    completed = subprocess.run(argv, capture_output=True, text=True, timeout=120)
    result = dict(before, status="PASS" if completed.returncode == 0 else "FAILED_NO_RETRY",
                  completed_utc=utc(), seconds=time.perf_counter() - t0,
                  returncode=completed.returncode, stdout=completed.stdout, stderr=completed.stderr)
    if completed.returncode == 0:
        output_manifest = out / "COORDINATE_MANIFEST.json"
        coord = json.loads(output_manifest.read_text())
        require(coord["status"] == "TECHNICAL_ONLY" and coord["source_run_id"] == run_id,
                "output_identity")
        require(coord["source"]["explicit_times_ps"] == manifest["time_ps"], "output_times")
        require(coord["checks"]["replay"]["status"] == "PASS"
                and coord["checks"]["replay"]["exact_frames"] == 12, "output_replay")
        require(sha(out / coord["arrays_file"]) == coord["arrays_sha256"], "output_array_hash")
        result.update(output_manifest=str(output_manifest), output_manifest_sha256=sha(output_manifest),
                      arrays_sha256=coord["arrays_sha256"], array_bytes=(out / coord["arrays_file"]).stat().st_size,
                      original_mask_replay_frames=12)
    write_new(HERE / "execution" / (run_id + ".json"), result)
    require(completed.returncode == 0, "extractor_failed_no_retry")
    print(json.dumps({k: result[k] for k in ("status", "run_id", "seconds", "original_mask_replay_frames",
                                            "output_manifest", "output_manifest_sha256")}), flush=True)


def finalize():
    fixed, manifest = preflight()
    entries = []
    for row in manifest["sources"]:
        record = json.loads((HERE / "execution" / (row["run_id"] + ".json")).read_text())
        require(record["status"] == "PASS" and record["fixed_sha256"] == FIXED_SHA, "incomplete_or_other_execution")
        path = Path(record["output_manifest"])
        require(sha(path) == record["output_manifest_sha256"], "output_manifest_changed")
        entries.append(dict(id=row["run_id"], path=str(path.relative_to(HERE)), sha256=sha(path),
                            config=row["configuration"], configuration=row["configuration"],
                            arm=row["arm"], run_id=row["run_id"]))
    output = dict(schema="geometry-adequacy-input-v1", evidence_class="TECHNICAL_ADEQUACY_ONLY",
                  status="SIX_SOURCES_COORDINATES_AND_ORIGINAL_MASK_REPLAY_VERIFIED",
                  created_utc=utc(), source_manifests=entries, time_ps=manifest["time_ps"],
                  source_manifest_sha256=fixed["source_manifest_sha256"], extraction_fixed_sha256=FIXED_SHA,
                  extractor_sha256=fixed["extractor_sha256"], scientific_population_outputs=False)
    write_new(HERE / "COORDINATE_SOURCES.json", output)
    print(json.dumps(dict(status=output["status"], path=str(HERE / "COORDINATE_SOURCES.json"),
                          sha256=sha(HERE / "COORDINATE_SOURCES.json"), sources=len(entries))), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--run-id")
    group.add_argument("--finalize", action="store_true")
    args = parser.parse_args()
    finalize() if args.finalize else run_one(args.run_id)
