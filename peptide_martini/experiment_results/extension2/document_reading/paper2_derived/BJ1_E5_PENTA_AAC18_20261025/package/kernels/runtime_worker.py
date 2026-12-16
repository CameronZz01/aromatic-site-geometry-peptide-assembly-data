#!/usr/bin/env python3
"""One-GPU, finite G4 AA queue. Uses only the Python standard library.

The queue contains the already approved runs. Stages resume from their own
checkpoint; a failed run is retained and the remaining runs continue. Scientific
reading is a single CPU successor and can overlap the next run's MD.
"""
from __future__ import annotations

import argparse
from contextlib import contextmanager
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import time

DEFAULT_GMX = "<node-gromacs>/sw/gmxcuda-2026.0-cuda-sm120-v0_3/package/bin.AVX2_256/gmx"
STAGES = ("em", "nvt", "npt", "md")
BAD_OUTPUT = re.compile(r"\bNaN\b|\bInf\b|LINCS WARNING|constraint warning|Fatal error|Segmentation fault", re.I)
STEP_TIME = re.compile(r"^\s*Step\s+Time\s*\n\s*(\d+)\s+([-+\d.eE]+)", re.M)


def utc():
    return datetime.now(timezone.utc).isoformat().replace("+00:00", "Z")


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def read_json(path, default=None):
    path = Path(path)
    return json.loads(path.read_text()) if path.exists() else default


def atomic_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + f".{os.getpid()}.tmp")
    with tmp.open("w") as out:
        json.dump(value, out, ensure_ascii=False, indent=2, allow_nan=False)
        out.write("\n")
        out.flush()
        os.fsync(out.fileno())
    os.replace(tmp, path)


@contextmanager
def file_lock(path):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a+") as stream:
        try:
            fcntl.flock(stream.fileno(), fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError(f"already_running:{path}")
        yield stream.fileno()


def tail_text(path, limit=2 * 1024 * 1024):
    path = Path(path)
    if not path.exists():
        return ""
    with path.open("rb") as stream:
        stream.seek(max(0, path.stat().st_size - limit))
        return stream.read().decode("utf-8", errors="replace")


def mdp_values(path):
    result = {}
    for line in Path(path).read_text().splitlines():
        line = line.split(";", 1)[0].strip()
        if "=" in line:
            key, value = line.split("=", 1)
            result[key.strip().lower().replace("_", "-")] = value.strip()
    return result


def md_progress(path):
    matches = list(STEP_TIME.finditer(tail_text(path)))
    if not matches:
        return {"step": 0, "time_ps": 0.0, "ns": 0.0}
    match = matches[-1]
    step, ps = int(match[1]), float(match[2])
    if not math.isfinite(ps):
        raise RuntimeError("nonfinite_log_time")
    return {"step": step, "time_ps": ps, "ns": ps / 1000.0}


def check_gro(path, expected_atoms=None):
    lines = Path(path).read_text().splitlines()
    n = int(lines[1])
    if expected_atoms is not None and n != expected_atoms:
        raise RuntimeError(f"gro_atom_count:{n}!={expected_atoms}")
    if len(lines) != n + 3:
        raise RuntimeError("gro_line_count")
    for line in lines[2:2 + n]:
        vals = [float(line[i:i + 8]) for i in (20, 28, 36)]
        if not all(math.isfinite(v) for v in vals):
            raise RuntimeError("nonfinite_gro_coordinate")
    box = [float(x) for x in lines[-1].split()]
    if len(box) not in (3, 9) or not all(math.isfinite(v) for v in box) or min(box[:3]) <= 0:
        raise RuntimeError("invalid_gro_box")
    return n


def scan_bad_output(paths):
    for path in paths:
        path = Path(path)
        if not path.exists():
            continue
        with path.open(errors="replace") as stream:
            for line in stream:
                # GROMACS prints this valid electrostatics parameter in its
                # inputrec. No other Inf-valued record is exempted.
                if re.fullmatch(r"\s*epsilon-rf\s*=\s*inf\s*", line, re.I):
                    continue
                match = BAD_OUTPUT.search(line)
                if match:
                    raise RuntimeError(f"numerical_or_runtime_error:{path.name}:{match.group(0)}")


def verify_stage(directory, stage, mdp, expected_atoms, require_finished=True):
    directory = Path(directory)
    log = directory / f"{stage}.log"
    text = tail_text(log)
    if require_finished and "Finished mdrun" not in text:
        return False
    if not (directory / f"{stage}.gro").exists():
        return False
    scan_bad_output([log, directory / f"{stage}.mdrun.stdout", directory / f"{stage}.mdrun.stderr"])
    check_gro(directory / f"{stage}.gro", expected_atoms)
    if stage == "em":
        match = re.search(r"Maximum force\s*=\s*([-+\d.eE]+)", text)
        emtol = float(mdp_values(mdp).get("emtol", "1000"))
        if not match or not math.isfinite(float(match[1])) or float(match[1]) > emtol:
            raise RuntimeError("em_force_not_converged")
    elif md_progress(log)["step"] < int(mdp_values(mdp)["nsteps"]):
        return False
    if stage == "md" and not (directory / "md.xtc").exists():
        return False
    return True


def normalize_queue(queue):
    if queue.get("schema_version") != 1 or not queue.get("node"):
        raise ValueError("queue_schema_or_node")
    cap = queue.get("budget_gpu_seconds")
    if not isinstance(cap, (int, float)) or not math.isfinite(cap) or cap <= 0:
        raise ValueError("queue_budget")
    seen = set()
    for run in queue["runs"]:
        run.setdefault("configuration", run.get("aa_model"))
        run.setdefault("packing_replica", run.get("packing_id"))
        run.setdefault("input_dir", "inputs/" + run["run_id"])
        run.setdefault("runtime_dir", "candidate_runtime/" + run["run_id"])
        run.setdefault("expected_ns", 300)
        run.setdefault("peptide_atoms", 73 * 32)
        if run["sequence"] not in ("KWW", "WKW") or run["configuration"] not in ("AA-C", "AA-F"):
            raise ValueError("queue_outside_approved_sequences_or_models")
        if run["packing_replica"] not in (1, 2, 3) or run["expected_ns"] != 300:
            raise ValueError("queue_outside_approved_packing_or_duration")
        if run["run_id"] in seen or Path(run["run_id"]).name != run["run_id"]:
            raise ValueError("queue_duplicate_or_invalid_run_id")
        seen.add(run["run_id"])
    return queue


class Budget:
    """Persist actual command wall time, including interrupted commands."""
    def __init__(self, path, cap):
        self.path, self.cap = Path(path), float(cap)
        self.data = read_json(path, {"schema_version": 1, "spent_seconds": 0.0, "active": None})
        active = self.data.get("active")
        if active:
            # A live child inherits the node lock, so reaching here means it
            # ended. Use its last output time instead of charging downtime.
            mtimes = [Path(p).stat().st_mtime for p in active["outputs"] if Path(p).exists()]
            ended = max(mtimes, default=active["started_epoch"])
            self.data["spent_seconds"] += max(0, min(time.time(), ended) - active["started_epoch"])
            self.data["active"] = None
            self.save()

    def save(self):
        self.data["updated_utc"] = utc()
        self.data["budget_gpu_seconds"] = self.cap
        atomic_json(self.path, self.data)

    def spent(self):
        active = self.data.get("active")
        return self.data["spent_seconds"] + (max(0, time.time() - active["started_epoch"]) if active else 0)

    def may_start(self, estimate):
        return self.spent() + max(0, estimate) <= self.cap

    def start(self, command, outputs):
        if self.data.get("active"):
            raise RuntimeError("budget_command_already_active")
        self.data["active"] = {"started_epoch": time.time(), "command": command, "outputs": list(map(str, outputs))}
        self.save()

    def finish(self, rc):
        active = self.data.pop("active")
        elapsed = max(0, time.time() - active["started_epoch"])
        self.data["spent_seconds"] += elapsed
        self.data["active"] = None
        self.data["last_command"] = {**active, "elapsed_seconds": elapsed, "returncode": rc, "ended_utc": utc()}
        self.save()
        return elapsed


class Worker:
    def __init__(self, args, node_lock):
        self.args, self.node_lock = args, node_lock
        self.root = Path(args.bundle_root).resolve()
        self.work = Path(args.work_root).resolve()
        self.queue_path = Path(args.queue).resolve()
        self.queue = normalize_queue(read_json(self.queue_path))
        if args.node and args.node != self.queue["node"]:
            raise ValueError("node_queue_mismatch")
        self.work.mkdir(parents=True, exist_ok=True)
        self.env = dict(os.environ, OMP_NUM_THREADS=str(args.ntomp), OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        package = Path(args.gmx).resolve().parent.parent
        self.env["LD_LIBRARY_PATH"] = ":".join([str(package / "lib.AVX2_256"), str(package.parent / "runtime-lib"), self.env.get("LD_LIBRARY_PATH", "")])
        self.gmx_sha = sha(args.gmx)
        if self.queue.get("gmx_sha256") and self.gmx_sha != self.queue["gmx_sha256"]:
            raise RuntimeError("gmx_sha_changed")
        version = subprocess.run([args.gmx, "--version"], capture_output=True, text=True, env=self.env, check=True)
        self.version = version.stdout + version.stderr
        if "2026.0" not in self.version:
            raise RuntimeError("gromacs_version_changed")
        (self.work / "GMX_VERSION.txt").write_text(self.version)
        self.budget = Budget(self.work / "BUDGET.json", self.queue["budget_gpu_seconds"])
        self.status = {"schema_version": 1, "updated_utc": utc(), "node": self.queue["node"],
                       "budget_gpu_seconds": self.budget.cap, "worker_pid": os.getpid(), "state": "RUNNING", "runs": []}
        for run in self.queue["runs"]:
            prev = read_json(self.directory(run) / "PROGRESS.json", {})
            self.status["runs"].append({"run_id": run["run_id"], "sequence": run["sequence"],
                "aa_model": run["configuration"], "configuration": run["configuration"],
                "packing_id": run["packing_replica"], "packing_replica": run["packing_replica"],
                "stage": "queued", "state": "QUEUED", "md_completed_ns": 0.0,
                "science": {"state": "PENDING", "summary_path": None, "acceptance_path": None}, "error": None, **prev})
        self.reader = None
        self.write_status()

    def directory(self, run):
        return self.work / "runs" / run["run_id"]

    def record(self, run):
        return next(r for r in self.status["runs"] if r["run_id"] == run["run_id"])

    def write_status(self):
        self.status.update(updated_utc=utc(), budget_spent_gpu_seconds=self.budget.spent())
        atomic_json(self.work / "STATUS.json", self.status)
        for row in self.status["runs"]:
            atomic_json(self.work / "runs" / row["run_id"] / "PROGRESS.json", row)

    def relative(self, path):
        path = (self.root / path).resolve()
        if not path.is_relative_to(self.root):
            raise RuntimeError("input_outside_bundle")
        return path

    def source_manifest(self, run):
        inp, runtime = self.relative(run["input_dir"]), self.relative(run["runtime_dir"])
        paths = [inp / "ions.gro"] + [runtime / x for x in ("topol.top", "peptide.itp", "posre.itp", "index.ndx", "em.mdp", "nvt.mdp", "npt.mdp", "production.mdp")]
        pins = {str(p.relative_to(self.root)): sha(p) for p in paths}
        manifest_name = self.queue.get("bundle_manifest")
        if manifest_name:
            manifest = read_json(self.relative(manifest_name))
            files = manifest.get("files", manifest)
            if not isinstance(files, dict):
                raise RuntimeError("bundle_manifest_files_must_be_mapping")
            for rel, expected in files.items():
                if isinstance(expected, dict):
                    expected = expected["sha256"]
                if sha(self.relative(rel)) != expected:
                    raise RuntimeError("bundle_source_changed:" + rel)
            pins.update({rel: expected if isinstance(expected, str) else expected["sha256"] for rel, expected in files.items()})
        directory = self.directory(run)
        previous = read_json(directory / "SOURCE_MANIFEST.json")
        manifest = {"schema_version": 1, "run": run, "source_sha256": pins,
            "queue_sha256": sha(self.queue_path), "gmx_sha256": self.gmx_sha, "gmx_version": self.version,
            "created_utc": utc(), "node": self.queue["node"]}
        if previous:
            for key in ("run", "source_sha256", "queue_sha256", "gmx_sha256"):
                if previous[key] != manifest[key]:
                    raise RuntimeError("resume_source_changed:" + key)
        else:
            atomic_json(directory / "SOURCE_MANIFEST.json", manifest)
        for name in ("peptide.itp", "posre.itp", "index.ndx"):
            target = directory / name
            if target.exists() and sha(target) != sha(runtime / name):
                raise RuntimeError("working_input_changed:" + name)
            if not target.exists():
                shutil.copy2(runtime / name, target)
        check_gro(inp / "ions.gro", run.get("expected_atoms"))
        return inp, runtime

    def run_command(self, command, run, stage, label, run_lock):
        directory = self.directory(run)
        out_path, err_path = directory / f"{stage}.{label}.stdout", directory / f"{stage}.{label}.stderr"
        commands_path = directory / "COMMANDS.json"
        commands = read_json(commands_path, [])
        event = {"started_utc": utc(), "command": command, "stage": stage, "label": label,
                 "gmx_sha256": self.gmx_sha, "cwd": str(directory)}
        commands.append(event)
        atomic_json(commands_path, commands)
        self.budget.start(command, [out_path, err_path, directory / f"{stage}.log"])
        started = time.monotonic()
        with out_path.open("ab") as out, err_path.open("ab") as err:
            child = subprocess.Popen(command, cwd=directory, stdout=out, stderr=err, env=self.env,
                                     pass_fds=(self.node_lock, run_lock))
            event["pid"] = child.pid
            atomic_json(commands_path, commands)
            while child.poll() is None:
                row = self.record(run)
                if stage == "md":
                    progress = md_progress(directory / "md.log")
                    row["md_completed_ns"] = progress["ns"]
                    if progress["ns"] >= 2 and not (directory / "SHORT_PERFORMANCE.json").exists():
                        seconds = time.monotonic() - started
                        # On a resume this is only an engineering snapshot;
                        # do not extrapolate the already completed nanoseconds.
                        row["performance_snapshot_ns"] = progress["ns"]
                        atomic_json(directory / "SHORT_PERFORMANCE.json", {"schema_version": 1,
                            "observed_utc": utc(), "observed_ns": progress["ns"], "command_wall_seconds": seconds,
                            "continuation": "-cpi" in command,
                            "ns_per_day": None if "-cpi" in command else progress["ns"] * 86400 / seconds,
                            "measured_on_scientific_production": True, "no_frames_discarded_for_benchmark": True})
                self.poll_reader()
                self.write_status()
                time.sleep(self.args.poll_seconds)
            rc = child.wait()
        elapsed = self.budget.finish(rc)
        event.update(ended_utc=utc(), returncode=rc, elapsed_seconds=elapsed)
        atomic_json(commands_path, commands)
        self.write_status()
        if rc:
            raise RuntimeError(f"{stage}_{label}_returncode:{rc}")
        scan_bad_output([out_path, err_path])

    def stage(self, run, stage, inp, runtime, run_lock):
        directory = self.directory(run)
        mdp = runtime / ("production.mdp" if stage == "md" else stage + ".mdp")
        receipt = directory / f"{stage}.COMPLETE.json"
        if verify_stage(directory, stage, mdp, run.get("expected_atoms")):
            if not receipt.exists():
                atomic_json(receipt, {"stage": stage, "completed_utc": utc(), "recovered_after_worker_interruption": True,
                    "gro_sha256": sha(directory / f"{stage}.gro"), "tpr_sha256": sha(directory / f"{stage}.tpr")})
            return
        if receipt.exists():
            raise RuntimeError("completed_stage_changed:" + stage)
        row = self.record(run)
        row.update(stage=stage, state="RUNNING", error=None)
        self.write_status()
        tpr = directory / f"{stage}.tpr"
        if not tpr.exists():
            previous = {"em": inp / "ions.gro", "nvt": directory / "em.gro", "npt": directory / "nvt.gro", "md": directory / "npt.gro"}[stage]
            command = [self.args.gmx, "grompp", "-f", str(mdp), "-c", str(previous), "-p", str(runtime / "topol.top"),
                       "-n", str(runtime / "index.ndx"), "-o", str(tpr), "-po", str(directory / f"{stage}.effective.mdp"),
                       "-pp", str(directory / f"{stage}.effective.top")]
            if stage in ("nvt", "npt"):
                command += ["-r", str(directory / "em.gro")]
            if stage in ("npt", "md"):
                checkpoint = directory / ("nvt.cpt" if stage == "npt" else "npt.cpt")
                if not checkpoint.exists():
                    raise RuntimeError("preceding_checkpoint_missing:" + stage)
                command += ["-t", str(checkpoint)]
            self.run_command(command, run, stage, "grompp", run_lock)
        command = [self.args.gmx, "mdrun", "-s", str(tpr), "-deffnm", stage, "-ntmpi", "1", "-ntomp", str(self.args.ntomp), "-pin", "off"]
        command += ["-nb", "cpu", "-pme", "cpu"] if stage == "em" else ["-nb", "gpu", "-pme", "gpu", "-bonded", "gpu", "-update", "cpu"]
        if (directory / f"{stage}.cpt").exists():
            command += ["-cpi", str(directory / f"{stage}.cpt"), "-append"]
        self.run_command(command, run, stage, "mdrun", run_lock)
        if not verify_stage(directory, stage, mdp, run.get("expected_atoms")):
            raise RuntimeError("incomplete_stage:" + stage)
        atomic_json(receipt, {"stage": stage, "completed_utc": utc(), "tpr_sha256": sha(tpr),
            "gro_sha256": sha(directory / f"{stage}.gro"), "log_sha256": sha(directory / f"{stage}.log"),
            "final_progress": md_progress(directory / f"{stage}.log") if stage != "em" else None})

    def poll_reader(self):
        if self.reader is None:
            return
        process, run, out, err = self.reader
        rc = process.poll()
        if rc is None:
            return
        out.close()
        err.close()
        row = self.record(run)
        science = self.directory(run) / "SCIENCE"
        summary = science / "SMALL_RESULTS" / "RUN_SUMMARY.json"
        acceptance = science / "SMALL_RESULTS" / "ARRAY_CHECK.json"
        row["science"] = {"state": "COMPLETE" if rc == 0 and summary.exists() and acceptance.exists() else "FAILED",
            "returncode": rc, "summary_path": str(summary) if summary.exists() else None,
            "acceptance_path": str(acceptance) if acceptance.exists() else None}
        if row["science"]["state"] == "COMPLETE":
            row.update(stage="complete", state="COMPLETE")
        self.reader = None
        self.write_status()

    def launch_reader(self, run):
        self.poll_reader()
        if self.reader is not None:
            return False
        row = self.record(run)
        if row["state"] not in ("MD_COMPLETE", "COMPLETE") or row["science"]["state"] in ("COMPLETE", "FAILED"):
            return False
        directory = self.directory(run)
        script = Path(self.args.reader_script).resolve() if self.args.reader_script else self.root / "science_successor.py"
        command = [self.args.reader_python, str(script), "--run-dir", str(directory), "--sequence", run["sequence"],
            "--configuration", run["configuration"], "--gro", str(directory / "md.gro"), "--peptide-itp", str(directory / "peptide.itp"),
            "--xtc", str(directory / "md.xtc"), "--source-manifest", str(directory / "SOURCE_MANIFEST.json"), "--out", str(directory / "SCIENCE")]
        out = (directory / "science.stdout").open("ab")
        err = (directory / "science.stderr").open("ab")
        env = dict(self.env, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
        if self.queue.get("science_adapter"):
            env["G4AA_READER_PATH"] = str(self.relative(self.queue["science_adapter"]))
        try:
            process = subprocess.Popen(command, cwd=directory, env=env, stdout=out, stderr=err,
                                       pass_fds=(self.node_lock,))
        except OSError as exc:
            out.close()
            err.close()
            row["science"].update(state="FAILED", error=str(exc))
            self.write_status()
            return False
        row["science"].update(state="RUNNING", pid=process.pid, command=command, started_utc=utc())
        self.reader = process, run, out, err
        self.write_status()
        return True

    def dispatch_reader(self):
        self.poll_reader()
        if self.reader is None:
            for run in self.queue["runs"]:
                if self.launch_reader(run):
                    break

    def next_run_estimate(self, run):
        speeds, preparation_seconds = [], []
        for source_run in self.queue["runs"]:
            if source_run["configuration"] != run["configuration"]:
                continue
            directory = self.directory(source_run)
            measurement = read_json(directory / "SHORT_PERFORMANCE.json", {})
            speed = measurement.get("ns_per_day")
            if speed and math.isfinite(speed) and speed > 0:
                speeds.append(speed)
                commands = read_json(directory / "COMMANDS.json", [])
                preparation_seconds.append(sum(c.get("elapsed_seconds", 0) for c in commands if c["stage"] != "md"))
        if speeds:
            estimate = 300 * 86400 / min(speeds) + max(preparation_seconds, default=600)
            return estimate, "same_node_same_configuration_observed_2ns"
        return run.get("estimated_gpu_seconds", 300 * 86400 / (330 if run["configuration"] == "AA-C" else 260)), "planning_estimate"

    def execute(self):
        for run in self.queue["runs"]:
            self.dispatch_reader()
            directory = self.directory(run)
            directory.mkdir(parents=True, exist_ok=True)
            row = self.record(run)
            if (directory / "FAILED.json").exists():
                row.update(state="FAILED", error=read_json(directory / "FAILED.json").get("error"))
                continue
            if row["state"] in ("MD_COMPLETE", "COMPLETE"):
                continue
            already_started = (directory / "COMMANDS.json").exists() or any(directory.glob("*.tpr"))
            if not already_started:
                free_bytes = shutil.disk_usage(self.work).free
                row["disk_free_bytes_before_new_run"] = free_bytes
                if free_bytes < self.args.min_free_gib * 1024**3:
                    row.update(state="DISK_PAUSED", error="insufficient_free_disk_for_new_run")
                    self.write_status()
                    continue
                estimate, basis = self.next_run_estimate(run)
                row.update(estimated_gpu_seconds=estimate, estimate_basis=basis)
                if not self.budget.may_start(estimate):
                    row.update(state="BUDGET_PAUSED", error="new_run_projected_to_exceed_assigned_budget")
                    self.write_status()
                    continue
            try:
                with file_lock(directory / ".run.lock") as run_lock:
                    inp, runtime = self.source_manifest(run)
                    for stage in STAGES:
                        self.stage(run, stage, inp, runtime, run_lock)
                    row.update(stage="md", state="MD_COMPLETE", md_completed_ns=run["expected_ns"], error=None)
                    self.write_status()
            except Exception as exc:
                row.update(state="FAILED", error=str(exc))
                atomic_json(directory / "FAILED.json", {"failed_utc": utc(), "stage": row["stage"], "error": str(exc)})
                self.write_status()
            self.dispatch_reader()
        while True:
            self.dispatch_reader()
            pending = any(r["state"] == "MD_COMPLETE" and r["science"]["state"] == "PENDING" for r in self.status["runs"])
            if self.reader is None and not pending:
                break
            self.write_status()
            time.sleep(self.args.poll_seconds)
        states = {r["state"] for r in self.status["runs"]}
        self.status["state"] = "COMPLETE" if states == {"COMPLETE"} else "FINISHED_WITH_OUTSTANDING_RESULTS"
        self.write_status()
        return 0 if self.status["state"] == "COMPLETE" else 2


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bundle-root", required=True)
    parser.add_argument("--queue", required=True)
    parser.add_argument("--work-root", required=True)
    parser.add_argument("--node")
    parser.add_argument("--gmx", default=DEFAULT_GMX)
    parser.add_argument("--ntomp", type=int, default=8)
    parser.add_argument("--reader-python", default=sys.executable)
    parser.add_argument("--reader-script")
    parser.add_argument("--poll-seconds", type=float, default=15)
    parser.add_argument("--min-free-gib", type=float, default=16)
    args = parser.parse_args(argv)
    if args.ntomp < 1 or args.poll_seconds <= 0:
        parser.error("ntomp and poll-seconds must be positive")
    with file_lock(Path(args.work_root) / ".node.lock") as lock:
        return Worker(args, lock).execute()


if __name__ == "__main__":
    raise SystemExit(main())
