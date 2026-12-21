"""G4 low-AA identity source inventory and narrow accepted-kernel adapter.

No SSH, scheduler, trajectory decode or MD. Inventory prints JSON; node-local
lock/consume use only already saved frame chunks, one explicitly selected run.
"""
from __future__ import annotations

import argparse
import datetime as dt
import fcntl
import hashlib
import importlib.util
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True


HERE = Path(__file__).resolve().parent
DER_REL = Path("peptide_martini/experiment_results/extension2/document_reading/paper2_derived")
A_REL = DER_REL / "G4_AA_BRIDGE_PREPARATION_20261019/EXECUTION_20261020"
B_REL = DER_REL / "M21_E1_G4_AA_B12_20261024"
KERNEL_REL = DER_REL / "PARATERA_CLUSTER_20261023/SIX_GPU_20261025/G4_NEIGHBOR_EVENTS_20261028/neighbor_events.py"
SMALL = ("RUN_SUMMARY.json", "ARRAY_CHECK.json", "SOURCE_IDENTITY.json", "BIN_CONTRACT.json", "DISTRIBUTIONS.npz")
A_NODES = {
    ("KWW", "AA-C", 1): ("m3", "Gromacs-m3"),
    ("KWW", "AA-C", 2): ("bj2n", "Gromacs-bj2"),
    ("KWW", "AA-C", 3): ("xb3n", "Gromacs-xb3n"),
    ("KWW", "AA-F", 1): ("bj1", "Gromacs-bj1"),
    ("KWW", "AA-F", 2): ("xb1n", "Gromacs-xb1n"),
    ("KWW", "AA-F", 3): ("bj2n", "Gromacs-bj2"),
    ("WKW", "AA-C", 1): ("bj1", "Gromacs-bj1"),
    ("WKW", "AA-C", 2): ("xb1n", "Gromacs-xb1n"),
    ("WKW", "AA-C", 3): ("m3", "Gromacs-m3"),
    ("WKW", "AA-F", 1): ("m3", "Gromacs-m3"),
    ("WKW", "AA-F", 2): ("bj2n", "Gromacs-bj2"),
    ("WKW", "AA-F", 3): ("xb3n", "Gromacs-xb3n"),
}


def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()


def need(condition, message):
    if not condition:
        raise ValueError(message)


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def canonical_sha(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()).hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def save_new(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x") as f:
        json.dump(value, f, ensure_ascii=False, indent=2, allow_nan=False)
        f.write("\n")


def inventory(project):
    """Create evidence from fixed local source roots, never remote snapshots."""
    project = Path(project).resolve()
    rows = []
    for batch in ("A", "B"):
        for aa in ("AA-C", "AA-F"):
            for sequence in ("KWW", "WKW"):
                for packing in (1, 2, 3):
                    if batch == "A":
                        rid = f"g4aa_candidate__{sequence}__{aa.replace('-', '_')}__N32__p{packing}"
                        node, alias = A_NODES[sequence, aa, packing]
                        root = "<node>/g4_AA_N32_12x300_20261020"
                        directory = A_REL / "COLLECTED" / node / "runs" / rid / "SCIENCE/SMALL_RESULTS"
                    else:
                        rid = f"g4aa_E1__{sequence}__{aa.replace('-', '_')}__N32__B__p{packing}"
                        node, alias = "m2.1", "Gromacs-m2.1"
                        root = "<node>/g4_E1_AA_N32_B12_20261024"
                        directory = B_REL / "COLLECTED/COLLECTED/m2.1/runs" / rid / "SCIENCE/SMALL_RESULTS"
                    available = all((project / directory / n).is_file() for n in SMALL)
                    row = dict(run_id=rid, sequence=sequence, aa_model=aa, batch=batch,
                               packing_id=packing, condition="LOW", N=32,
                               source_node=node, ssh_alias=alias,
                               remote_run_directory=root + "/runs/" + rid,
                               arrays_subdir="SCIENCE/arrays", source_index_sha256=None,
                               local_small_directory=directory.as_posix(),
                               local_identity_json=(directory / "SOURCE_IDENTITY.json").as_posix(),
                               small_sha256={}, source_identity_canonical_sha256=None,
                               local_small_complete=available,
                               identity_status="WAIT_SOURCE_INDEX" if available else "WAIT_ORIGINAL_COMPLETE_SCIENCE")
                    if available:
                        identity = read(project / directory / "SOURCE_IDENTITY.json")
                        summary = read(project / directory / "RUN_SUMMARY.json")
                        audit = read(project / directory / "ARRAY_CHECK.json")
                        need((identity["run_id"], identity["sequence"], identity["configuration"], identity["n_peptides"])
                             == (rid, sequence, aa, 32), "small_identity_mismatch:" + rid)
                        need(summary["readout_complete"] and summary["production_ns"] == 300,
                             "incomplete_science:" + rid)
                        need(audit["all_checks_match"] and audit["checked_frames"] == 29001,
                             "original_array_check:" + rid)
                        row["small_sha256"] = {n: sha(project / directory / n) for n in SMALL}
                        row["source_identity_canonical_sha256"] = canonical_sha(identity)
                        need(identity["run_directory"] == row["remote_run_directory"], "remote_root_mismatch")
                    rows.append(row)
    comparisons = []
    for batch in ("A", "B"):
        for aa in ("AA-C", "AA-F"):
            selected = [r for r in rows if (r["batch"], r["aa_model"]) == (batch, aa)]
            missing = [r["run_id"] for r in selected if not r["local_small_complete"]]
            comparisons.append(dict(batch=batch, aa_model=aa, expected_runs=6,
                                    small_complete_runs=6-len(missing), missing_runs=missing,
                                    static_comparison_complete=not missing,
                                    identity_comparison_status="WAIT_SOURCE_INDEX" if not missing else "WAIT_ORIGINAL_COMPLETE_SCIENCE"))
    return dict(schema="G4_LOW_IDENTITY_SOURCE_AVAILABILITY_v1", UTC_local_inventory=now(),
                scope="24 original low-N32 AA runs; no new MD or replacement sampling",
                status="FRAMEWORK_READY_WAIT_SOURCE_INDEX", expected_runs=24,
                locally_complete_small_runs=sum(r["local_small_complete"] for r in rows),
                local_identity_frame_chunks_found=sum(1 for base in (A_REL, B_REL)
                    for unused in (project/base/"COLLECTED").glob("**/SCIENCE/arrays/frames_*.npz")),
                raw_ID_compute_performed=False,
                source_index_rule="READ_RESULT.json must be freshly obtained from each original SCIENCE/arrays; no fabricated index SHA",
                kernel=dict(project_relative_path=KERNEL_REL.as_posix(), sha256=sha(project/KERNEL_REL),
                            reuse="unmodified from_keys/events/one_run; initialize is E10-specific and is not used"),
                analysis=dict(mapping="M3", cutoff_nm=0.60, sample_interval_ps=100,
                              lags_ps=[1000,10000], windows_ps={"main":[10000,300000],"half_1":[10000,155000],"half_2":[155000,300000]},
                              half_1_right_endpoint_inclusive=False,
                              sampling_status="NOT_ASSESSED", AA_CG_compatibility="UNKNOWN"),
                remote_probe_reported_by_parent=dict(UTC="2026-10-29T04:03Z", ssh_alias="Gromacs-m2.1",
                    result="BatchMode SSH closed by service at port <port>",
                    verified_by_this_inventory=False, interpretation="Current attempt failed; does not establish node powered off or data absent"),
                comparisons=comparisons, runs=rows)


def load_kernel(path, manifest):
    need(sha(path) == manifest["kernel"]["sha256"], "accepted_kernel_changed")
    spec = importlib.util.spec_from_file_location("accepted_e10_identity_kernel", path)
    kernel = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(kernel)
    return kernel


def lock_one(manifest_path, run_id, output, kernel_path):
    """Node-local metadata lock; no SSH and no chunk computation."""
    manifest = read(manifest_path)
    row = next(r for r in manifest["runs"] if r["run_id"] == run_id)
    need(row["local_small_complete"], "missing_original_full_science")
    root = Path(row["remote_run_directory"])
    for name, pin in row["small_sha256"].items():
        need(sha(root/"SCIENCE/SMALL_RESULTS"/name) == pin, "small_source_changed:" + name)
    indexpath = root/row["arrays_subdir"]/"READ_RESULT.json"
    index = read(indexpath)
    need(canonical_sha(index["source_identity"]) == row["source_identity_canonical_sha256"], "index_source_identity_changed")
    need(index["transport_complete"] and index["selected_frames"] == 29001, "index_incomplete")
    need(index["first_selected_time_ps"] == 10000 and index["last_selected_time_ps"] == 300000,
         "index_fixed_window")
    load_kernel(kernel_path, manifest)
    runtime_row = dict(row, source_identity=index["source_identity"])
    output = Path(output)
    note = HERE/"README.md"
    need(note.is_file(), "reading_note_missing")
    contract = dict(schema="G4_LOW_IDENTITY_RUN_CONTRACT_v1", source_manifest_sha256=sha(manifest_path),
                    runs=[runtime_row], analysis=manifest["analysis"])
    save_new(output/"SOURCE_CONTRACT.json", contract)
    lock = dict(UTC_before_new_result=now(), post_hoc=True,
                reading_note_sha256=sha(note), contract_sha256=sha(output/"SOURCE_CONTRACT.json"),
                source_index_sha256={run_id:sha(indexpath)},
                kernel_sha256=manifest["kernel"]["sha256"],
                adapter_sha256=sha(__file__), mapping="M3", cutoff_nm=0.60,
                sample_interval_ps=100, lags_ps=[1000,10000])
    save_new(output/"INPUT_LOCK.json", lock)
    print(json.dumps(dict(locked=run_id, output=str(output), new_MD=False)))


def consume_one(output, kernel_path):
    """One CPU; caller caps BLAS/OMP threads. No scheduler, reader or MD changes."""
    output = Path(output)
    lock = read(output/"INPUT_LOCK.json")
    contract = read(output/"SOURCE_CONTRACT.json")
    need(sha(output/"SOURCE_CONTRACT.json") == lock["contract_sha256"], "contract_changed")
    need(sha(__file__) == lock["adapter_sha256"], "adapter_changed")
    need(sha(HERE/"README.md") == lock["reading_note_sha256"], "reading_note_changed")
    need(sha(kernel_path) == lock["kernel_sha256"], "kernel_changed")
    spec = importlib.util.spec_from_file_location("accepted_e10_identity_kernel", kernel_path)
    kernel = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(kernel)
    kernel.HERE = output
    row = contract["runs"][0]
    need(len(contract["runs"]) == 1, "one_run_only")
    need(not (output/"runs"/row["run_id"]/"RUN_EVENTS.json").exists(), "result_already_exists_no_overwrite")
    with (output/".consumer.lock").open("a") as f:
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
        need(not (output/"runs"/row["run_id"]/"RUN_EVENTS.json").exists(), "result_already_exists_no_overwrite")
        kernel.one_run(row, lock)
    print(json.dumps(dict(computed=row["run_id"], ROOT_acceptance=False, new_MD=False)))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="mode", required=True)
    inv = sub.add_parser("inventory")
    inv.add_argument("project")
    lock = sub.add_parser("lock")
    lock.add_argument("manifest")
    lock.add_argument("run_id")
    lock.add_argument("output")
    lock.add_argument("--kernel", required=True)
    consume = sub.add_parser("consume")
    consume.add_argument("output")
    consume.add_argument("--kernel", required=True)
    args = parser.parse_args()
    if args.mode == "inventory":
        print(json.dumps(inventory(args.project), ensure_ascii=False, indent=2))
    elif args.mode == "lock":
        lock_one(args.manifest, args.run_id, args.output, args.kernel)
    else:
        consume_one(args.output, args.kernel)


if __name__ == "__main__":
    main()
