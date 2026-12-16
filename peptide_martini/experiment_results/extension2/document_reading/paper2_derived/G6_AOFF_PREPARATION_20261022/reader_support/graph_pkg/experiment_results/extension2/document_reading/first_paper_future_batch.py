"""One-shot, run-level execution only; scientific admission is a separate prerequisite.

Plan v1: {"schema": "future-analysis-plan-v1", "jobs": [{"program": identity,
"spec": identity, "inputs": [identity, ...], "code": [identity, ...]}]}.
An identity has exactly path (absolute), size and sha256. The JSON spec must carry
run_id, arm, pipeline, expected_frames and cpu_workers=1; other science fields are
opaque and byte-bound. Old M3_B1/B2 are prohibited. No shell or caller argv exists.

The reviewed Python program receives a future-analysis-request-v1 JSON on stdin.
Stdout is JSONL: FRAME_RESULT rows with status=TECHNICAL_FRAME_PASS and identity
{run_id, logical_time_slot, ...}, followed by exactly one FUTURE_ANALYSIS_COMPLETE
with run_id, input_digest, frames, cpu_workers=1, frame_records_sha256. The last
digest hashes canonical JSON of the frame rows sorted by logical_time_slot.
Diagnostics belong on stderr. Exit zero without this protocol is NOT success.
Python runs in isolated mode (-I): programs must explicitly add their bound code
directories to sys.path, or embed their dependency source. No ambient PYTHONPATH.

No polling, timers, MD invocation, automatic retry, scientific thresholds, null
generation or historical-result reads. Existing readers need an admitted adapter
for this protocol; this driver does not make their input/null gaps disappear.
"""
from __future__ import annotations

import argparse
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from dataclasses import dataclass
import hashlib
import json
import os
from pathlib import Path
import signal
import stat
import subprocess
import sys
import threading


PLAN_SCHEMA = "future-analysis-plan-v1"
REQUEST_SCHEMA = "future-analysis-request-v1"
DONE_SCHEMA = "future-analysis-done-v1"
THREAD_ENV = (
    "OMP_NUM_THREADS", "OMP_THREAD_LIMIT", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "BLIS_NUM_THREADS",
    "GOTO_NUM_THREADS", "NUMBA_NUM_THREADS", "FUTURE_ANALYSIS_CPU_WORKERS",
)
# Fixed bootstrap: pin before importing the reviewed program or numeric libraries.
BOOTSTRAP = (
    "import os,runpy,sys\n"
    "cpu=int(sys.argv[2])\n"
    "if cpu >= 0: os.sched_setaffinity(0,{cpu})\n"
    "sys.argv=[sys.argv[1]]\n"
    "runpy.run_path(sys.argv[0],run_name='__main__')\n"
)


class BatchError(ValueError):
    pass


def require(ok, reason):
    if not ok:
        raise BatchError(reason)


def canonical(value):
    return json.dumps(value, ensure_ascii=False, sort_keys=True,
                      separators=(",", ":"), allow_nan=False).encode("utf-8")


def digest(value):
    return hashlib.sha256(canonical(value)).hexdigest()


def _pairs(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "duplicate_json_key:" + key)
        result[key] = value
    return result


def parse_json(raw):
    def reject(value):
        raise BatchError("nonfinite_json:" + value)
    return json.loads(raw, object_pairs_hook=_pairs, parse_constant=reject)


def snapshot(path):
    info = Path(path).lstat()
    require(stat.S_ISREG(info.st_mode), "not_regular_file:" + str(path))
    return (info.st_dev, info.st_ino, info.st_size, info.st_mtime_ns, info.st_ctime_ns)


def file_identity(path):
    path = Path(path)
    require(path.is_absolute() and path == path.resolve(), "noncanonical_path:" + str(path))
    before = snapshot(path)
    checksum = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(8 << 20), b""):
            checksum.update(block)
    require(snapshot(path) == before, "file_changed_while_hashing:" + str(path))
    return {"path": str(path), "size": before[2], "sha256": checksum.hexdigest()}


def verify_identity(value):
    require(type(value) is dict and set(value) == {"path", "size", "sha256"},
            "identity_keys_invalid")
    require(type(value["path"]) is str and type(value["size"]) is int and value["size"] >= 0
            and type(value["sha256"]) is str and len(value["sha256"]) == 64
            and all(c in "0123456789abcdef" for c in value["sha256"]), "identity_invalid")
    require(file_identity(value["path"]) == value, "identity_mismatch:" + value["path"])
    return snapshot(value["path"])


def _write_exclusive(path, raw):
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "wb") as handle:
        handle.write(raw)
        handle.flush()
        os.fsync(handle.fileno())


def _fsync_directory(path):
    fd = os.open(path, os.O_RDONLY)
    try:
        os.fsync(fd)
    finally:
        os.close(fd)


@dataclass(frozen=True)
class Capacity:
    cpus: tuple[int, ...]
    total: int
    reserve: int
    available: int


def cpu_capacity(reserve_cpus):
    """Bound by affinity and all visible cgroup-v2 ancestor quotas; no process scan."""
    require(type(reserve_cpus) is int and reserve_cpus >= 0, "reserve_cpus_invalid")
    cpus = tuple(sorted(os.sched_getaffinity(0))) if hasattr(os, "sched_getaffinity") else ()
    total = len(cpus) if cpus else (os.cpu_count() or 1)
    root = Path("/sys/fs/cgroup")
    candidates = {root / "cpu.max"}
    membership = Path("/proc/self/cgroup")
    if membership.is_file():
        for line in membership.read_text().splitlines():
            if line.startswith("0::"):
                relative = line[3:].lstrip("/")
                if ".." not in Path(relative).parts:
                    node = root / relative
                    while node == root or root in node.parents:
                        candidates.add(node / "cpu.max")
                        if node == root:
                            break
                        node = node.parent
    for path in candidates:
        if not path.is_file():
            continue
        tokens = path.read_text().strip().split()
        require(len(tokens) == 2, "cgroup_cpu_max_invalid:" + str(path))
        period = int(tokens[1])
        require(period > 0, "cgroup_period_invalid")
        if tokens[0] != "max":
            quota = int(tokens[0])
            require(quota > 0, "cgroup_quota_invalid")
            total = min(total, quota // period)
    # Also honor common cgroup-v1 CPU-controller mounts when present.
    for directory in (root / "cpu", root / "cpu,cpuacct"):
        quota_path, period_path = directory / "cpu.cfs_quota_us", directory / "cpu.cfs_period_us"
        if quota_path.is_file() and period_path.is_file():
            quota, period = int(quota_path.read_text()), int(period_path.read_text())
            require(period > 0 and (quota == -1 or quota > 0), "cgroup_v1_quota_invalid")
            if quota > 0:
                total = min(total, quota // period)
    available = total - reserve_cpus
    require(available >= 1, "no_analysis_cpu_after_reservation")
    return Capacity(cpus[:available], total, reserve_cpus, available)


def _load_job(job, executor_identity):
    require(type(job) is dict and set(job) == {"program", "spec", "inputs", "code"},
            "job_keys_invalid_no_shell_or_argv")
    require(type(job["inputs"]) is list and bool(job["inputs"]) and type(job["code"]) is list,
            "job_inputs_or_code_invalid")
    require(Path(job["program"]["path"]).suffix == ".py", "program_must_be_python_source")
    identities = [job["program"], job["spec"], *job["inputs"], *job["code"]]
    bound, snapshots = {}, {}
    for value in identities:
        old = bound.get(value.get("path")) if type(value) is dict else None
        require(old is None or old == value, "conflicting_file_identities")
        recorded = verify_identity(value)
        bound[value["path"]] = value
        snapshots[value["path"]] = recorded
    raw = Path(job["spec"]["path"]).read_bytes()
    require(hashlib.sha256(raw).hexdigest() == job["spec"]["sha256"], "spec_changed_on_load")
    spec = parse_json(raw)
    required = {"run_id", "arm", "pipeline", "expected_frames", "cpu_workers"}
    require(type(spec) is dict and required <= set(spec), "spec_fields_missing")
    require(all(type(spec[k]) is str and spec[k] for k in ("run_id", "arm", "pipeline")),
            "spec_identity_invalid")
    require(spec["pipeline"] in ("M2", "M3") and spec["arm"].startswith(spec["pipeline"] + "_"),
            "spec_pipeline_arm_mismatch")
    require(spec["arm"] not in ("M3_B1", "M3_B2"), "old_M3_B1_B2_prohibited")
    require(type(spec["expected_frames"]) is int and spec["expected_frames"] > 0,
            "expected_frames_invalid")
    require(type(spec["cpu_workers"]) is int and spec["cpu_workers"] == 1,
            "per_run_cpu_workers_must_be_one")
    binding = {"job": job, "executor": executor_identity, "python": sys.version,
               "protocol": REQUEST_SCHEMA, "thread_env": dict.fromkeys(THREAD_ENV, "1")}
    request = {"schema": REQUEST_SCHEMA, "spec": spec, **job,
               "cpu_workers": 1, "input_digest": digest(binding)}
    # job.spec is the file identity; retain both without silently replacing parsed spec.
    request["spec_identity"], request["spec"] = job["spec"], spec
    return {"spec": spec, "job": job, "binding": binding, "request": request,
            "snapshots": snapshots, "key": hashlib.sha256(spec["run_id"].encode()).hexdigest()[:24]}


def load_plan(path):
    plan_path = Path(path).absolute()
    plan_identity = file_identity(plan_path)
    raw = plan_path.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == plan_identity["sha256"], "plan_changed_on_load")
    plan = parse_json(raw)
    require(type(plan) is dict and set(plan) == {"schema", "jobs"}
            and plan["schema"] == PLAN_SCHEMA and type(plan["jobs"]) is list and plan["jobs"],
            "plan_schema_invalid")
    executor_identity = file_identity(Path(__file__).resolve())
    jobs = [_load_job(job, executor_identity) for job in plan["jobs"]]
    require(len({job["spec"]["run_id"] for job in jobs}) == len(jobs), "duplicate_run_id")
    require(len({job["key"] for job in jobs}) == len(jobs), "run_directory_key_collision")
    return jobs, plan_identity


def validate_stream(path, request):
    """Check the complete technical stream, not scientific correctness of measurements."""
    frames, terminal = {}, None
    spec = request["spec"]
    expected, run_id = spec["expected_frames"], spec["run_id"]
    with Path(path).open("rb") as handle:
        for number, line in enumerate(handle, 1):
            require(line.endswith(b"\n") and bool(line.strip()), "stream_incomplete_or_blank_line")
            row = parse_json(line)
            require(type(row) is dict and terminal is None, "stream_records_after_terminal")
            event = row.get("event")
            if event == "FRAME_RESULT":
                require(row.get("status") == "TECHNICAL_FRAME_PASS", "frame_not_technical_PASS")
                identity = row.get("identity")
                require(type(identity) is dict and identity.get("run_id") == run_id,
                        "frame_run_identity_mismatch")
                slot = identity.get("logical_time_slot")
                require(type(slot) is int and 0 <= slot < expected and slot not in frames,
                        "frame_slot_invalid_or_duplicate")
                frames[slot] = row
            elif event == "FUTURE_ANALYSIS_COMPLETE":
                terminal = row
            else:
                raise BatchError("unexpected_or_STOP_event:%r:line%d" % (event, number))
    require(terminal is not None, "terminal_success_event_missing")
    required = {"event", "run_id", "input_digest", "frames", "cpu_workers", "frame_records_sha256"}
    require(set(terminal) == required and terminal["run_id"] == run_id
            and terminal["input_digest"] == request["input_digest"], "terminal_binding_mismatch")
    require(type(terminal["frames"]) is int and terminal["frames"] == expected
            and len(frames) == expected, "terminal_or_actual_frame_count_mismatch")
    require(type(terminal["cpu_workers"]) is int and terminal["cpu_workers"] == 1,
            "terminal_workers_not_one")
    frames_digest = digest([frames[slot] for slot in range(expected)])
    require(terminal["frame_records_sha256"] == frames_digest, "frame_digest_mismatch")
    return {"frames": expected, "frame_records_sha256": frames_digest,
            "technical_stream_verified": True, "scientific_admission": "NOT_DECIDED_BY_EXECUTOR"}


def _relative_artifact(directory, name):
    value = file_identity(directory / name)
    return {"name": name, "size": value["size"], "sha256": value["sha256"]}


def _check_snapshots(job):
    for path, before in job["snapshots"].items():
        require(snapshot(path) == before, "bound_input_changed:" + path)


def reusable_done(directory, job):
    require(directory.is_dir() and not directory.is_symlink(), "DONE_directory_invalid")
    receipt_path = directory / "DONE.json"
    file_identity(receipt_path)
    receipt = parse_json(receipt_path.read_bytes())
    require(type(receipt) is dict and "receipt_digest" in receipt, "DONE_receipt_invalid")
    body = {k: v for k, v in receipt.items() if k != "receipt_digest"}
    require(digest(body) == receipt["receipt_digest"], "DONE_receipt_digest_mismatch")
    require(receipt.get("schema") == DONE_SCHEMA and receipt.get("status") == "COMPLETE"
            and receipt.get("input_digest") == job["request"]["input_digest"]
            and receipt.get("run_id") == job["spec"]["run_id"]
            and type(receipt.get("returncode")) is int and receipt["returncode"] == 0
            and type(receipt.get("cpu_workers")) is int and receipt["cpu_workers"] == 1,
            "DONE_binding_mismatch_no_reuse")
    expected_names = {"stdout.jsonl", "stderr.log", "program.py", "request.json", "summary.json"}
    outputs = receipt.get("outputs")
    require(type(outputs) is list and len(outputs) == len(expected_names)
            and {r.get("name") for r in outputs} == expected_names, "DONE_outputs_invalid")
    for value in outputs:
        require(value == _relative_artifact(directory, value["name"]), "DONE_output_sha_mismatch")
    require(parse_json((directory / "request.json").read_bytes()) == job["request"],
            "DONE_request_mismatch")
    summary = validate_stream(directory / "stdout.jsonl", job["request"])
    require(summary == parse_json((directory / "summary.json").read_bytes()), "DONE_summary_mismatch")
    require(_relative_artifact(directory, "program.py")["sha256"] == job["job"]["program"]["sha256"],
            "DONE_program_mismatch")
    return {"run_id": job["spec"]["run_id"], "status": "REUSED", "directory": str(directory)}


class Children:
    """Only our own Popen handles; never inspect unrelated processes."""
    def __init__(self):
        self.lock = threading.Lock()
        self.handles = set()
        self.cancelled = False

    def add(self, handle):
        with self.lock:
            if self.cancelled:
                try:
                    os.killpg(handle.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass
                handle.wait()
                raise BatchError("batch_cancelled_before_child_registration")
            self.handles.add(handle)

    def remove(self, handle):
        with self.lock:
            self.handles.discard(handle)

    def cancel(self):
        with self.lock:
            self.cancelled = True
            for handle in self.handles:
                try:
                    os.killpg(handle.pid, signal.SIGKILL)
                except ProcessLookupError:
                    pass


def execute_run(job, root, cpu, children):
    partial, done = root / (job["key"] + ".partial"), root / (job["key"] + ".DONE")
    run_id = job["spec"]["run_id"]
    # mkdir is the directory equivalent of O_CREAT|O_EXCL; never reuse a partial.
    partial.mkdir(mode=0o700)
    try:
        require(not os.path.lexists(done), "DONE_appeared_before_start")
        _check_snapshots(job)
        program = Path(job["job"]["program"]["path"]).read_bytes()
        require(hashlib.sha256(program).hexdigest() == job["job"]["program"]["sha256"],
                "program_changed_before_copy")
        _write_exclusive(partial / "program.py", program)
        _write_exclusive(partial / "request.json", canonical(job["request"]) + b"\n")
        environment = os.environ.copy()
        environment.update(dict.fromkeys(THREAD_ENV, "1"))
        environment["PYTHONDONTWRITEBYTECODE"] = "1"
        environment["FUTURE_ANALYSIS_INPUT_DIGEST"] = job["request"]["input_digest"]
        command = [sys.executable, "-I", "-B", "-u", "-c", BOOTSTRAP,
                   str(partial / "program.py"), str(cpu)]
        with (partial / "stdout.jsonl").open("xb") as stdout, (partial / "stderr.log").open("xb") as stderr:
            child = subprocess.Popen(command, stdin=subprocess.PIPE, stdout=stdout, stderr=stderr,
                                     cwd=partial, env=environment, shell=False, start_new_session=True)
            children.add(child)
            try:
                child.communicate(canonical(job["request"]) + b"\n")
            finally:
                children.remove(child)
                stdout.flush()
                stderr.flush()
                os.fsync(stdout.fileno())
                os.fsync(stderr.fileno())
        require(child.returncode == 0, "program_exit_nonzero:%s" % child.returncode)
        summary = validate_stream(partial / "stdout.jsonl", job["request"])
        _check_snapshots(job)
        require((partial / "request.json").read_bytes() == canonical(job["request"]) + b"\n",
                "request_artifact_changed")
        require(_relative_artifact(partial, "program.py")["sha256"] == job["job"]["program"]["sha256"],
                "program_artifact_changed")
        _write_exclusive(partial / "summary.json", canonical(summary) + b"\n")
        names = ("stdout.jsonl", "stderr.log", "program.py", "request.json", "summary.json")
        receipt = {"schema": DONE_SCHEMA, "status": "COMPLETE", "run_id": run_id,
                   "input_digest": job["request"]["input_digest"], "returncode": 0,
                   "outputs": [_relative_artifact(partial, name) for name in names],
                   "cpu_workers": 1, "cpu_affinity": [cpu] if cpu >= 0 else None,
                   "scientific_admission": "NOT_DECIDED_BY_EXECUTOR"}
        receipt["receipt_digest"] = digest(receipt)
        _write_exclusive(partial / "DONE.json", canonical(receipt) + b"\n")
        _fsync_directory(partial)
        require(not os.path.lexists(done), "DONE_appeared_before_publish")
        os.rename(partial, done)
        _fsync_directory(root)
        return {"run_id": run_id, "status": "COMPLETE", "directory": str(done)}
    except Exception as exc:
        failure = {"run_id": run_id, "status": "FAILED", "reason": str(exc),
                   "exception_type": type(exc).__name__, "automatic_retry": False}
        if partial.is_dir() and not os.path.lexists(partial / "FAILED.json"):
            _write_exclusive(partial / "FAILED.json", canonical(failure) + b"\n")
            _fsync_directory(partial)
        return {**failure, "directory": str(partial)}


def run_batch(plan, output, *, workers=1, reserve_cpus):
    require(type(workers) is int and workers >= 1, "workers_invalid")
    capacity = cpu_capacity(reserve_cpus)
    require(workers <= capacity.available, "workers_exceed_reserved_cpu_capacity")
    jobs, plan_identity = load_plan(plan)
    root = Path(output).absolute()
    require(root != Path("/") and root == root.resolve(), "output_not_canonical_directory")
    root.mkdir(parents=True, exist_ok=True)
    require(root.is_dir() and not root.is_symlink(), "output_directory_invalid")
    results, pending = [], []
    # All stale/failed outputs are rejected before scheduling any new run.
    for job in jobs:
        partial, done = root / (job["key"] + ".partial"), root / (job["key"] + ".DONE")
        require(not os.path.lexists(partial), "partial_or_failed_run_no_automatic_retry:" + job["spec"]["run_id"])
        if os.path.lexists(done):
            results.append(reusable_done(done, job))
        else:
            pending.append(job)
    pool = ThreadPoolExecutor(max_workers=workers)
    children, active = Children(), {}
    available = list(capacity.cpus[:workers]) if capacity.cpus else [-1] * workers
    queue, halted, submitted = iter(pending), False, 0
    try:
        while True:
            while available and not halted:
                job = next(queue, None)
                if job is None:
                    break
                cpu = available.pop()
                active[pool.submit(execute_run, job, root, cpu, children)] = (job, cpu)
                submitted += 1
            if not active:
                break
            ready, _ = wait(active, return_when=FIRST_COMPLETED)
            for future in ready:
                job, cpu = active.pop(future)
                available.append(cpu)
                try:
                    result = future.result()
                except Exception as exc:
                    result = {"run_id": job["spec"]["run_id"], "status": "FAILED", "reason": str(exc)}
                results.append(result)
                halted = halted or result["status"] == "FAILED"
        return {"schema": "future-analysis-batch-report-v1", "plan": plan_identity,
                "status": "FAILED" if halted else "COMPLETE", "results": results,
                "planned": len(jobs), "submitted": submitted,
                "not_scheduled": len(pending) - submitted, "run_workers": workers,
                "cpu_capacity": capacity.total, "reserved_cpus": reserve_cpus,
                "automatic_retry": False, "timer": False,
                "scientific_admission": "NOT_DECIDED_BY_EXECUTOR"}
    except BaseException:
        children.cancel()
        raise
    finally:
        pool.shutdown(wait=True, cancel_futures=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--plan", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--workers", type=int, default=1, help="Concurrent runs, never per-run frame workers")
    parser.add_argument("--reserve-cpus", type=int, required=True, help="Explicit cores reserved for MD/other work")
    args = parser.parse_args(argv)
    try:
        report = run_batch(args.plan, args.output, workers=args.workers, reserve_cpus=args.reserve_cpus)
    except Exception as exc:
        print(json.dumps({"status": "REJECTED", "reason": str(exc), "type": type(exc).__name__}), file=sys.stderr)
        return 2
    print(json.dumps(report, ensure_ascii=False, sort_keys=True, allow_nan=False))
    return 0 if report["status"] == "COMPLETE" else 2


if __name__ == "__main__":
    raise SystemExit(main())
