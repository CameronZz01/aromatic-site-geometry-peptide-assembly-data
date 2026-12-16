"""Render byte-bound future-analysis plans; no MD, SSH, statistics or execution.

render_plan(spec_file, binding_file, package_root) returns one job in the exact
future_batch plan format, or raises PlanError(status='MISSING_INPUTS'|'STOP').
All PACKAGE_MANIFEST.json entries are checked; every listed .py enters job.code.
The bindings file is inputs[0]; nested identities and package data are deduplicated
by canonical absolute path. Large inputs, including XTC/TPR, are hashed in chunks.

This verifies byte availability and identity, not scientific null/TPR eligibility.
The reader remains responsible for its scientific and production admission gates.
Only --out writes a new O_EXCL plan; existing plans are never overwritten.
"""
from __future__ import annotations

from contextlib import contextmanager
import argparse
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import stat
import sys

sys.dont_write_bytecode = True
import first_paper_future_identity as ID


PLAN_SCHEMA = "future-analysis-plan-v1"
PACKAGE_SCHEMA = "future-analysis-package-v1"
MANIFEST_NAME = "PACKAGE_MANIFEST.json"
PROGRAM_NAME = "first_paper_future_reader.py"
IDENTITY_KEYS = frozenset({"path", "size", "sha256"})
HASH_CHUNK_BYTES = 8 << 20
FILE_BINDINGS = ("run_receipt", "seed_manifest", "native_itp", "adapted_itp", "ff", "tpr", "gmx", "gro")


class PlanError(ValueError):
    def __init__(self, status, reason, path=None):
        self.status, self.reason, self.path = status, reason, str(path) if path is not None else None
        super().__init__(reason + ((":" + self.path) if self.path is not None else ""))

    def report(self):
        result = {"status": self.status, "reason": self.reason, "executable_job_emitted": False}
        if self.path is not None:
            result["path"] = self.path
        return result


def require(ok, reason, path=None):
    if not ok:
        raise PlanError("STOP", reason, path)


@contextmanager
def _io(path):
    try:
        yield
    except PlanError:
        raise
    except FileNotFoundError as exc:
        raise PlanError("MISSING_INPUTS", "required_file_missing", path) from exc
    except (OSError, UnicodeError) as exc:
        raise PlanError("STOP", "input_io_error:" + type(exc).__name__, path) from exc


def _snapshot(path):
    value = Path(path).lstat()
    require(stat.S_ISREG(value.st_mode), "input_not_regular_file", path)
    return (value.st_dev, value.st_ino, value.st_size, value.st_mtime_ns, value.st_ctime_ns)


def _absolute(path):
    require(type(path) in (str, Path) or isinstance(path, Path), "path_not_string_or_Path")
    candidate = Path(path).absolute()
    require(candidate == candidate.resolve(), "path_not_canonical_or_contains_symlink", candidate)
    return candidate


def file_identity(path):
    """Streaming SHA-256; never materialize an XTC, TPR or executable in memory."""
    path = _absolute(path)
    with _io(path):
        before = _snapshot(path)
        checksum = hashlib.sha256()
        with path.open("rb") as handle:
            opened = os.fstat(handle.fileno())
            require((opened.st_dev, opened.st_ino, opened.st_size, opened.st_mtime_ns, opened.st_ctime_ns)
                    == before, "input_changed_before_open", path)
            for block in iter(lambda: handle.read(HASH_CHUNK_BYTES), b""):
                checksum.update(block)
        require(_snapshot(path) == before, "input_changed_while_hashing", path)
    return {"path": str(path), "size": before[2], "sha256": checksum.hexdigest()}


def _identity_shape(value):
    require(type(value) is dict and IDENTITY_KEYS <= set(value), "file_identity_incomplete")
    result = {key: value[key] for key in ("path", "size", "sha256")}
    require(type(result["path"]) is str and Path(result["path"]).is_absolute()
            and type(result["size"]) is int and result["size"] >= 0
            and type(result["sha256"]) is str and len(result["sha256"]) == 64
            and all(c in "0123456789abcdef" for c in result["sha256"]), "file_identity_invalid")
    return result


def verify_identity(value):
    expected = _identity_shape(value)
    require(file_identity(expected["path"]) == expected, "file_size_or_sha_mismatch", expected["path"])
    return expected


def _unique_pairs(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "duplicate_json_key:" + key)
        result[key] = value
    return result


def _read_json(identity):
    path = Path(identity["path"])
    with _io(path):
        before = _snapshot(path)
        try:
            with path.open("r", encoding="utf-8") as handle:
                value = json.load(handle, object_pairs_hook=_unique_pairs,
                                  parse_constant=lambda x: require(False, "nonfinite_json:" + x))
        except json.JSONDecodeError as exc:
            raise PlanError("STOP", "invalid_json", path) from exc
        require(_snapshot(path) == before, "json_changed_during_read", path)
    # JSON files are small metadata; verify the same file identity after parsing.
    verify_identity(identity)
    return value


def _put(index, value):
    value = _identity_shape(value)
    previous = index.get(value["path"])
    require(previous is None or previous == value, "conflicting_identity_for_path", value["path"])
    index.setdefault(value["path"], value)


def _nested_identities(value):
    if type(value) is dict:
        if IDENTITY_KEYS <= set(value):
            yield _identity_shape(value)
        elif "path" in value and ("size" in value or "sha256" in value):
            raise PlanError("STOP", "partial_nested_file_identity", value["path"])
        for child in value.values():
            yield from _nested_identities(child)
    elif type(value) is list:
        for child in value:
            yield from _nested_identities(child)


def _package(package_root):
    root = _absolute(package_root)
    manifest_identity = file_identity(root / MANIFEST_NAME)
    manifest = _read_json(manifest_identity)
    require(type(manifest) is dict and manifest.get("schema") == PACKAGE_SCHEMA
            and manifest.get("scope") == "FUTURE_ONLY_NO_MD"
            and type(manifest.get("files")) is dict and manifest["files"], "package_manifest_schema_ne")
    listed = []
    for relative, expected in sorted(manifest["files"].items()):
        require(type(relative) is str and bool(relative), "package_relative_path_invalid")
        rel = PurePosixPath(relative)
        require(not rel.is_absolute() and ".." not in rel.parts and str(rel) == relative
                and relative not in (".", MANIFEST_NAME), "package_relative_path_invalid", relative)
        require(type(expected) is dict and set(expected) == {"size", "sha256"},
                "package_file_identity_schema_ne", relative)
        listed.append(verify_identity({"path": str(root / relative), **expected}))
    code = [row for row in listed if Path(row["path"]).suffix == ".py"]
    programs = [row for row in code if Path(row["path"]).name == PROGRAM_NAME]
    identities = [row for row in code if Path(row["path"]).name == "first_paper_future_identity.py"]
    require(len(programs) == 1, "package_reader_not_exactly_one")
    require(len(identities) == 1, "package_identity_module_not_exactly_one")
    active_identity = file_identity(Path(ID.__file__).resolve())
    require(all(active_identity[key] == identities[0][key] for key in ("size", "sha256")),
            "loaded_identity_validator_differs_from_package")
    return programs[0], code, [row for row in listed if Path(row["path"]).suffix != ".py"], manifest_identity


def _binding_structure(binding, spec):
    require(type(binding) is dict and binding.get("schema") == "future-reader-bindings-v1",
            "binding_schema_ne")
    require(binding.get("run_id") == spec["run_id"], "binding_run_id_ne_spec")
    for name in FILE_BINDINGS:
        require(name in binding, "binding_required_file_missing:" + name)
        _identity_shape(binding[name])
    require(binding["seed_manifest"]["sha256"] == spec["seed_manifest_sha256"],
            "binding_seed_manifest_sha_ne_spec")
    require(type(binding.get("molecule_name")) is str and binding["molecule_name"], "binding_molecule_name_missing")
    if spec["cohort_kind"] == "continuation8":
        require("parent_identity" in binding, "continuation_parent_identity_missing")
        _identity_shape(binding["parent_identity"])
    segments = binding.get("segments")
    require(type(segments) is list and len(segments) == len(spec["segments"]), "binding_segments_missing")
    require(all(type(row) is dict and "name" in row and "file" in row for row in segments),
            "binding_segment_identity_missing")
    require(len({row["name"] for row in segments}) == len(segments)
            and {row["name"] for row in segments} == {row["name"] for row in spec["segments"]},
            "binding_segment_names_ne_spec")
    for row in segments:
        _identity_shape(row["file"])
    branches = binding.get("null_branches")
    require(type(branches) is list and bool(branches), "binding_null_branches_missing")
    for branch in branches:
        require(type(branch) is dict and {"cutoff_nm", "context", "result"} <= set(branch),
                "binding_null_context_or_result_missing")
        _identity_shape(branch["context"])
        _identity_shape(branch["result"])


def render_plan(spec_file, binding_file, package_root):
    """Read-only rendering. Any missing/mismatched bound file prevents a job return."""
    spec_identity, binding_identity = file_identity(spec_file), file_identity(binding_file)
    try:
        spec = ID.validate_spec(_read_json(spec_identity))
    except ID.FutureIdentityError as exc:
        raise PlanError("STOP", "future_spec_invalid:" + str(exc), spec_file) from exc
    binding = _read_json(binding_identity)
    _binding_structure(binding, spec)
    program, code, data, manifest = _package(package_root)
    inputs = {}
    _put(inputs, binding_identity)  # Reader contract: binding manifest is always element zero.
    _put(inputs, manifest)
    for value in data:
        _put(inputs, value)
    for value in _nested_identities(binding):
        _put(inputs, value)
    # Verify after deduplication; one physical XTC is never hashed once per reference.
    for value in inputs.values():
        verify_identity(value)
    return {"schema": PLAN_SCHEMA, "jobs": [{"program": program, "spec": spec_identity,
                                              "inputs": list(inputs.values()), "code": code}]}


def merge_plans(plans):
    """Combine rendered plans only, recheck their byte identities and reject duplicate runs."""
    jobs, specs = [], []
    for plan in plans:
        require(type(plan) is dict and set(plan) == {"schema", "jobs"}
                and plan["schema"] == PLAN_SCHEMA and type(plan["jobs"]) is list and plan["jobs"],
                "merge_plan_schema_ne")
        for job in plan["jobs"]:
            require(type(job) is dict and set(job) == {"program", "spec", "inputs", "code"}
                    and type(job["inputs"]) is list and job["inputs"] and type(job["code"]) is list
                    and job["code"], "merge_job_schema_ne")
            for value in (job["program"], job["spec"], *job["inputs"], *job["code"]):
                verify_identity(value)
            try:
                specs.append(ID.validate_spec(_read_json(job["spec"])))
            except ID.FutureIdentityError as exc:
                raise PlanError("STOP", "future_spec_invalid:" + str(exc)) from exc
            jobs.append(job)
    try:
        ID.validate_batch_specs(specs)
    except ID.FutureIdentityError as exc:
        raise PlanError("STOP", "merged_run_identity_invalid:" + str(exc)) from exc
    return {"schema": PLAN_SCHEMA, "jobs": jobs}


def write_plan(plan, output):
    """Output only after successful rendering; exact future_batch schema, O_EXCL no overwrite."""
    path = _absolute(output)
    raw = ID.canonical(plan) + b"\n"
    try:
        fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        with os.fdopen(fd, "wb") as handle:
            handle.write(raw)
            handle.flush()
            os.fsync(handle.fileno())
    except FileExistsError as exc:
        raise PlanError("STOP", "output_exists_no_overwrite", path) from exc
    except OSError as exc:
        raise PlanError("STOP", "output_write_failed:" + type(exc).__name__, path) from exc
    return file_identity(path)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spec", required=True)
    parser.add_argument("--bindings", required=True)
    parser.add_argument("--package-root", required=True)
    parser.add_argument("--out", required=True)
    args = parser.parse_args(argv)
    try:
        plan = render_plan(args.spec, args.bindings, args.package_root)
        result = write_plan(plan, args.out)
    except PlanError as exc:
        print(json.dumps(exc.report(), ensure_ascii=False, sort_keys=True), file=sys.stderr)
        return 2
    except Exception as exc:
        print(json.dumps({"status": "STOP", "reason": type(exc).__name__ + ":" + str(exc),
                          "executable_job_emitted": False}, ensure_ascii=False), file=sys.stderr)
        return 2
    print(json.dumps({"status": "PLAN_RENDERED_NOT_EXECUTED", "plan": result, "jobs": len(plan["jobs"]),
                      "scientific_admission": "READER_MUST_VALIDATE", "md_calls": 0, "ssh_calls": 0},
                     ensure_ascii=False, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
