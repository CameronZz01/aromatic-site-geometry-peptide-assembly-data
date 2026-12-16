"""Read-only physical JIT for the immutable M3 CUDA-GROMACS closure.

The activated v0.3 tree is deliberately outside conda's package-cache lifecycle.
This module proves that the exact activated bytes are still present immediately
before an execution authority is considered.  It never runs GROMACS, starts a
subprocess, accesses a network, mutates a file, creates a HOLD/AUTH, or authorizes
production.

The physical entry point has no caller-selectable root or node.  It re-hashes the
complete 787-file closure, validates the 28 declared relative symlinks and all 77
read-only directories, independently re-hashes the 13 resolved shared libraries,
and binds the four direct shell/coreutils executables used by the smoke wrapper.
``validate_stable_cuda_jit_receipt`` is the filesystem-free consumption seam for a
reviewed canonical receipt; callers that are about to claim a resource must still
run the physical entry point again rather than treating a reproducible dictionary
as proof of current bytes.
"""
from __future__ import annotations

import hashlib
import json
import os
import posixpath
import re
import stat


class StableCudaJitError(RuntimeError):
    """Fail-closed stable-CUDA physical-JIT refusal."""


JIT_SCHEMA = "wp2-m3-stable-cuda-physical-jit-v0.1"
JIT_STATUS = "M3_STABLE_CUDA_PHYSICAL_JIT_PASS_NO_EXECUTION_AUTHORITY"
STABLE_ROOT = "<node-gromacs>/sw/gmxcuda-2026.0-cuda-sm120-v0_3"
EXPECTED_M3_HOSTNAME = "<node-host>"
EXPECTED_M3_BOOT_ID = "bc8f03b4-854a-4a46-a125-13d9d9c52069"

CLOSURE_RELPATH = "control/closure_manifest.json"
RUNTIME_RELPATH = "control/runtime_resolution.json"
ACTIVATION_RELPATH = "control/ACTIVATION.json"
GMXRC_RELPATH = "bin/GMXRC"
VERSION_RELPATH = "control/gmx_version.txt"
GMX_RELPATH = "package/bin.AVX2_256/gmx"

EXPECTED_CLOSURE_SIZE = 145044
EXPECTED_CLOSURE_SHA256 = "0fe48b36b2ca39ad287c76bdf2523e4a6ea54040d9fb5e562709b9040ea1cbce"
EXPECTED_CLOSURE_DIGEST = "f4e9592b88d60ed532969e88de2c6f241ceb6efa0623b77e2da99c58b7e37fa4"
EXPECTED_RUNTIME_SIZE = 2721
EXPECTED_RUNTIME_SHA256 = "39a0761ef7088793f593e2b13e388a4707753c37cfc456e34a81e31c21d6dd48"
EXPECTED_RUNTIME_DIGEST = "b55dbb2026bdaebfbaf7fff23404f4a4dc86855578374be7c2b21e2f9eb4e45e"
EXPECTED_ACTIVATION_SIZE = 482
EXPECTED_ACTIVATION_SHA256 = "fe36aaa4301bc2f05d47f50d4dc156a1898aa969299d6100d4ddc37c65f45e40"
EXPECTED_ACTIVATION_DIGEST = "d93c8cda2335c780c15f2e05b5d7bdfa96df6e7cb68dbe2b6368add53eca653f"
EXPECTED_GMXRC_SIZE = 394
EXPECTED_GMXRC_SHA256 = "215dc78bf42b2f8cc38f2887244025715a31a9b2ec0b60c4f1633c51b753abb5"
EXPECTED_VERSION_SIZE = 2388
EXPECTED_VERSION_SHA256 = "b2dbad85bee795b7c4189459a06897609648b298fe8d789a532fdbc739b76eee"
EXPECTED_GMX_SIZE = 129600
EXPECTED_GMX_SHA256 = "41bd8ba63a4a3bed9e3b869751181e2c03e4660b5a0116775108c3f30d253580"
EXPECTED_TREE_BINDING_DIGEST = "569c40ebba3837b69fefd70da583995fd1d8131d02dd3f9464ceae1ebd58f32e"
EXPECTED_REGULAR_FILES = 787
EXPECTED_SYMLINKS = 28
EXPECTED_DIRECTORIES = 77
EXPECTED_RUNTIME_ROWS = 13

GMX_PATH = STABLE_ROOT + "/" + GMX_RELPATH
GMXRC_PATH = STABLE_ROOT + "/" + GMXRC_RELPATH
VERSION_PATH = STABLE_ROOT + "/" + VERSION_RELPATH
EXECUTION_ENV = {
    "PATH": STABLE_ROOT + "/package/bin.AVX2_256:/usr/bin:/bin",
    "LD_LIBRARY_PATH": STABLE_ROOT + "/package/lib.AVX2_256:" + STABLE_ROOT + "/runtime-lib",
    "GMXLIB": STABLE_ROOT + "/package/share/gromacs/top",
    "GMX_MAXBACKUP": "-1",
}
EXPECTED_BUILD_FIELDS = {
    "gpu_support": "CUDA",
    "mpi_library": "thread_mpi",
    "precision": "mixed",
    "simd": "AVX2_256",
}
EXPECTED_SYSTEM_EXECUTABLES = (
    {"path": "/bin/bash", "mode": 0o755, "size": 1396520,
     "sha256": "59474588a312b6b6e73e5a42a59bf71e62b55416b6c9d5e4a6e1c630c2a9ecd4"},
    {"path": "/bin/cat", "mode": 0o755, "size": 35288,
     "sha256": "210ffa7daedb3ef6e9230d391e9a10043699ba81080ebf40c6de70ed77e278ba"},
    {"path": "/bin/cp", "mode": 0o755, "size": 141832,
     "sha256": "8da5881bb59f65673bc22b3a09b0d663b19bc0e785cf986b05d41b8222449ec2"},
    {"path": "/usr/bin/sha256sum", "mode": 0o755, "size": 51624,
     "sha256": "7645c8e76d75515ccb75c9086bdcf0d4071f2985f380f249253ead7d7c6810b3"},
)

# The resolved paths in the immutable JSON are canonical regular files.  The
# exact mode is part of this JIT even though it is not part of the older runtime
# JSON.  Stable-root dependencies have no write bit; distribution-owned system
# libraries retain their captured 0644/0755 modes and are still byte-rehashed.
EXPECTED_RUNTIME_MODES = {
    "ld-linux-x86-64.so.2": 0o755,
    "libc.so.6": 0o755,
    "libcufft.so.11": 0o555,
    "libdl.so.2": 0o644,
    "libfftw3f.so.3": 0o555,
    "libgcc_s.so.1": 0o444,
    "libgomp.so.1": 0o555,
    "libgromacs.so.11": 0o555,
    "libm.so.6": 0o644,
    "libmuparser.so.2": 0o555,
    "libpthread.so.0": 0o644,
    "librt.so.1": 0o644,
    "libstdc++.so.6": 0o555,
}

_HEX64 = re.compile(r"^[0-9a-f]{64}$")
_AUTHORITY = {"gromacs": False, "hold": False, "auth": False, "production": False}
_TOP_KEYS = frozenset({
    "schema", "status", "authority", "node", "stable_root", "activation", "closure",
    "runtime", "toolchain", "tree", "receipt_digest",
})
_BINDING_KEYS = frozenset({
    "gmxrc_path", "gmxrc_sha256", "gmx_realpath", "gmx_binary_sha256", "gromacs_version",
    "gmx_version_transcript_path", "gmx_version_transcript_sha256", "gmx_version_argv",
    "gmx_version_rc",
})


def _require(condition, reason):
    if not condition:
        raise StableCudaJitError(reason)


def _canonical_bytes(value):
    try:
        return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                          allow_nan=False).encode("utf-8")
    except (TypeError, ValueError) as exc:
        raise StableCudaJitError("canonical_json_invalid:%s" % exc) from exc


def _sha(raw):
    return hashlib.sha256(bytes(raw)).hexdigest()


def _digest(value):
    return _sha(_canonical_bytes(value))


def _exact_keys(value, expected, where):
    _require(isinstance(value, dict) and frozenset(value) == frozenset(expected),
             "%s_keys_ne_exact" % where)


def _safe_relpath(value, where):
    _require(isinstance(value, str) and value and not value.startswith("/") and "\\" not in value
             and "\x00" not in value and not any(part in ("", ".", "..")
                                                   for part in value.split("/")),
             "%s_relpath_invalid" % where)
    return value


def _canonical_absolute(value, where):
    _require(isinstance(value, str) and value.startswith("/") and os.path.normpath(value) == value
             and "\x00" not in value, "%s_path_not_canonical_absolute" % where)
    return value


def _parse_canonical_json(raw, where):
    _require(type(raw) is bytes, "%s_bytes_ne_exact_bytes" % where)
    try:
        value = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise StableCudaJitError("%s_json_invalid" % where) from exc
    _require(_canonical_bytes(value) == raw, "%s_bytes_not_canonical_json" % where)
    return value


class LocalReadOnlyIO:
    """Concrete local-filesystem reader.  Every file open rejects a final symlink."""

    @staticmethod
    def read_bytes(path):
        flags = os.O_RDONLY | getattr(os, "O_CLOEXEC", 0) | getattr(os, "O_NOFOLLOW", 0)
        try:
            fd = os.open(path, flags)
        except OSError as exc:
            raise StableCudaJitError("physical_file_open_failed:%s" % path) from exc
        try:
            st = os.fstat(fd)
            _require(stat.S_ISREG(st.st_mode), "physical_file_not_regular:%s" % path)
            chunks = []
            while True:
                chunk = os.read(fd, 1024 * 1024)
                if not chunk:
                    break
                chunks.append(chunk)
            return b"".join(chunks)
        finally:
            os.close(fd)

    @staticmethod
    def file_facts(path):
        flags = os.O_RDONLY | getattr(os, "O_CLOEXEC", 0) | getattr(os, "O_NOFOLLOW", 0)
        try:
            fd = os.open(path, flags)
        except OSError as exc:
            raise StableCudaJitError("physical_file_open_failed:%s" % path) from exc
        try:
            st = os.fstat(fd)
            _require(stat.S_ISREG(st.st_mode), "physical_file_not_regular:%s" % path)
            digest = hashlib.sha256()
            total = 0
            while True:
                chunk = os.read(fd, 4 * 1024 * 1024)
                if not chunk:
                    break
                total += len(chunk)
                digest.update(chunk)
            _require(total == st.st_size, "physical_file_changed_while_reading:%s" % path)
            return {"mode": stat.S_IMODE(st.st_mode), "size": total,
                    "sha256": digest.hexdigest()}
        finally:
            os.close(fd)

    @staticmethod
    def lstat(path):
        try:
            return os.lstat(path)
        except OSError as exc:
            raise StableCudaJitError("physical_lstat_failed:%s" % path) from exc

    @staticmethod
    def readlink(path):
        try:
            return os.readlink(path)
        except OSError as exc:
            raise StableCudaJitError("physical_readlink_failed:%s" % path) from exc

    @staticmethod
    def listdir(path):
        try:
            return sorted(os.listdir(path))
        except OSError as exc:
            raise StableCudaJitError("physical_listdir_failed:%s" % path) from exc

    @staticmethod
    def realpath(path):
        return os.path.realpath(path)


def _io_capabilities(io):
    for name in ("read_bytes", "file_facts", "lstat", "readlink", "listdir", "realpath"):
        _require(callable(getattr(io, name, None)), "read_only_io_capability_missing:%s" % name)


def _validate_root_ancestors(io):
    """Reject a stable-root spelling whose final value is reached through an ancestor symlink."""
    _require(io.realpath(STABLE_ROOT) == STABLE_ROOT, "stable_root_realpath_ne_frozen")
    current = STABLE_ROOT
    ancestors = []
    while current != "/":
        ancestors.append(current)
        current = posixpath.dirname(current)
    for path in reversed(ancestors):
        st = io.lstat(path)
        _require(stat.S_ISDIR(st.st_mode) and not stat.S_ISLNK(st.st_mode),
                 "stable_root_ancestor_not_physical_directory:%s" % path)


def _artifact(raw, *, path, expected_size, expected_sha, where):
    _require(len(raw) == expected_size, "%s_size_ne_frozen" % where)
    _require(_sha(raw) == expected_sha, "%s_sha_ne_frozen" % where)
    return {"path": path, "size": len(raw), "sha256": expected_sha}


def _payload_digest(value, key, expected, where):
    _require(isinstance(value.get(key), str) and _HEX64.fullmatch(value[key]),
             "%s_payload_digest_invalid" % where)
    unsigned = dict(value)
    claimed = unsigned.pop(key)
    _require(claimed == expected and claimed == _digest(unsigned),
             "%s_payload_digest_ne_frozen" % where)
    return claimed


def _validate_closure(value):
    _exact_keys(value, ("schema", "runtime_resolution", "rows", "closure_digest"), "closure")
    _require(value["schema"] == "wp2-stable-cuda-gromacs-closure-v0.3",
             "closure_schema_ne_frozen")
    _require(value["runtime_resolution"] == "canonical-soname-realpath-size-sha256-v0.1",
             "closure_runtime_resolution_semantics_ne")
    _payload_digest(value, "closure_digest", EXPECTED_CLOSURE_DIGEST, "closure")
    rows = value["rows"]
    _require(isinstance(rows, list) and len(rows) == EXPECTED_REGULAR_FILES + EXPECTED_SYMLINKS,
             "closure_row_count_ne_815")
    relpaths = []
    files = links = 0
    for row in rows:
        _require(isinstance(row, dict), "closure_row_not_object")
        relpath = _safe_relpath(row.get("relpath"), "closure_row")
        relpaths.append(relpath)
        if row.get("kind") == "file":
            _exact_keys(row, ("kind", "relpath", "executable", "size", "sha256"),
                        "closure_file_row")
            _require(type(row["executable"]) is bool, "closure_file_executable_not_bool")
            # A conda package may legitimately carry an empty regular metadata/data file.
            # Zero bytes remain fully authenticated by the exact empty-file SHA and the
            # physical tree rehash; only negative/non-integer sizes are impossible.
            _require(type(row["size"]) is int and row["size"] >= 0,
                     "closure_file_size_invalid:%s" % relpath)
            _require(isinstance(row["sha256"], str) and _HEX64.fullmatch(row["sha256"]),
                     "closure_file_sha_invalid:%s" % relpath)
            files += 1
        elif row.get("kind") == "symlink":
            _exact_keys(row, ("kind", "relpath", "target"), "closure_symlink_row")
            target = row["target"]
            _require(isinstance(target, str) and target and not target.startswith("/")
                     and "\x00" not in target, "closure_symlink_target_not_relative:%s" % relpath)
            resolved = posixpath.normpath(posixpath.join(posixpath.dirname(relpath), target))
            _require(not resolved.startswith("../") and resolved != "..",
                     "closure_symlink_escapes_root:%s" % relpath)
            links += 1
        else:
            raise StableCudaJitError("closure_row_kind_invalid:%s" % relpath)
    # Row order is already byte-bound by the exact closure file SHA and its payload
    # digest.  The deployed manifest records a deterministic physical walk rather
    # than global lexical order, so imposing an invented sort rule is a false
    # negative.  Path uniqueness remains mandatory.
    _require(len(relpaths) == len(set(relpaths)), "closure_relpaths_not_unique")
    _require((files, links) == (EXPECTED_REGULAR_FILES, EXPECTED_SYMLINKS),
             "closure_kind_counts_ne_frozen")
    return rows


def _validate_runtime(value):
    _exact_keys(value, ("schema", "rows", "resolution_digest"), "runtime_resolution")
    _require(value["schema"] == "wp2-stable-cuda-runtime-resolution-v0.1",
             "runtime_schema_ne_frozen")
    _payload_digest(value, "resolution_digest", EXPECTED_RUNTIME_DIGEST, "runtime_resolution")
    rows = value["rows"]
    _require(isinstance(rows, list) and len(rows) == EXPECTED_RUNTIME_ROWS,
             "runtime_row_count_ne_13")
    sonames = []
    for row in rows:
        _exact_keys(row, ("soname", "resolved_path", "size", "sha256"), "runtime_row")
        _require(isinstance(row["soname"], str) and row["soname"], "runtime_soname_invalid")
        _canonical_absolute(row["resolved_path"], "runtime_resolved")
        _require("<node-conda>" not in row["resolved_path"],
                 "runtime_dependency_in_conda_cache:%s" % row["soname"])
        _require(type(row["size"]) is int and row["size"] > 0,
                 "runtime_size_invalid:%s" % row["soname"])
        _require(isinstance(row["sha256"], str) and _HEX64.fullmatch(row["sha256"]),
                 "runtime_sha_invalid:%s" % row["soname"])
        sonames.append(row["soname"])
    _require(sonames == sorted(sonames) and len(sonames) == len(set(sonames)),
             "runtime_sonames_not_sorted_unique")
    _require(set(sonames) == set(EXPECTED_RUNTIME_MODES), "runtime_soname_domain_ne_frozen")
    return rows


def _validate_activation(value):
    _exact_keys(value, ("schema", "status", "root", "regular_files", "symlinks",
                        "closure_manifest_size", "closure_manifest_sha256", "closure_digest",
                        "activation_digest"), "activation")
    _require(value["schema"] == "wp2-stable-cuda-gromacs-activation-v0.3"
             and value["status"] == "STABLE_CUDA_GROMACS_CLOSURE_PASS",
             "activation_schema_or_status_ne_frozen")
    _require(value["root"] == STABLE_ROOT, "activation_root_ne_frozen")
    _require((value["regular_files"], value["symlinks"])
             == (EXPECTED_REGULAR_FILES, EXPECTED_SYMLINKS),
             "activation_counts_ne_frozen")
    _require((value["closure_manifest_size"], value["closure_manifest_sha256"],
              value["closure_digest"])
             == (EXPECTED_CLOSURE_SIZE, EXPECTED_CLOSURE_SHA256, EXPECTED_CLOSURE_DIGEST),
             "activation_closure_binding_ne_frozen")
    return _payload_digest(value, "activation_digest", EXPECTED_ACTIVATION_DIGEST, "activation")


def _version_field(text, label):
    values = re.findall(r"(?m)^\s*%s:\s*(\S.*?)\s*$" % re.escape(label), text)
    _require(len(values) == 1, "version_field_ne_exactly_one:%s" % label.lower().replace(" ", "_"))
    return values[0]


def _toolchain_binding(version_raw):
    try:
        text = version_raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise StableCudaJitError("gmx_version_not_utf8") from exc
    fields = {
        "gpu_support": _version_field(text, "GPU support"),
        "mpi_library": _version_field(text, "MPI library"),
        "precision": _version_field(text, "Precision"),
        "simd": _version_field(text, "SIMD instructions"),
    }
    _require(fields == EXPECTED_BUILD_FIELDS, "gmx_build_fields_ne_frozen")
    version = _version_field(text, "GROMACS version")
    _require(version == "2026.0-conda_forge", "gromacs_version_ne_frozen")
    _require("Executable:   %s" % GMX_PATH in text and "\n  gmx --version\n" in text,
             "gmx_version_provenance_ne_frozen")
    binding = {
        "gmxrc_path": GMXRC_PATH,
        "gmxrc_sha256": EXPECTED_GMXRC_SHA256,
        "gmx_realpath": GMX_PATH,
        "gmx_binary_sha256": EXPECTED_GMX_SHA256,
        "gromacs_version": version,
        "gmx_version_transcript_path": VERSION_PATH,
        "gmx_version_transcript_sha256": EXPECTED_VERSION_SHA256,
        "gmx_version_argv": [GMX_PATH, "--version"],
        "gmx_version_rc": 0,
    }
    return {"binding": binding, "build_fields": fields, "execution_env": dict(EXECUTION_ENV)}


def _walk(io, root):
    directories = []
    entries = []

    def visit(path, relpath):
        st = io.lstat(path)
        _require(stat.S_ISDIR(st.st_mode) and not stat.S_ISLNK(st.st_mode),
                 "stable_directory_not_physical:%s" % relpath)
        mode = stat.S_IMODE(st.st_mode)
        _require(mode == 0o555, "stable_directory_mode_ne_0555:%s" % relpath)
        directories.append({"relpath": relpath, "mode": mode})
        for name in io.listdir(path):
            _require(isinstance(name, str) and name not in ("", ".", "..") and "/" not in name,
                     "stable_listdir_name_invalid")
            child = os.path.join(path, name)
            child_rel = name if relpath == "." else relpath + "/" + name
            child_st = io.lstat(child)
            if stat.S_ISDIR(child_st.st_mode):
                visit(child, child_rel)
            elif stat.S_ISREG(child_st.st_mode):
                entries.append({"kind": "file", "relpath": child_rel})
            elif stat.S_ISLNK(child_st.st_mode):
                entries.append({"kind": "symlink", "relpath": child_rel})
            else:
                raise StableCudaJitError("stable_tree_special_entry:%s" % child_rel)

    visit(root, ".")
    directories.sort(key=lambda row: row["relpath"])
    entries.sort(key=lambda row: row["relpath"])
    return directories, entries


def _validate_tree(io, closure_rows):
    controls = {
        CLOSURE_RELPATH: {"kind": "file", "relpath": CLOSURE_RELPATH, "executable": False,
                          "mode": 0o444, "size": EXPECTED_CLOSURE_SIZE,
                          "sha256": EXPECTED_CLOSURE_SHA256},
        ACTIVATION_RELPATH: {"kind": "file", "relpath": ACTIVATION_RELPATH, "executable": False,
                             "mode": 0o444, "size": EXPECTED_ACTIVATION_SIZE,
                             "sha256": EXPECTED_ACTIVATION_SHA256},
    }
    expected = {}
    for row in closure_rows:
        normalized = dict(row)
        if row["kind"] == "file":
            normalized["mode"] = 0o555 if row["executable"] else 0o444
        expected[row["relpath"]] = normalized
    _require(not (set(expected) & set(controls)), "closure_contains_bootstrap_control_file")
    expected.update(controls)
    directories, observed_entries = _walk(io, STABLE_ROOT)
    expected_dirs = {"."}
    for relpath in expected:
        parent = posixpath.dirname(relpath)
        while parent:
            expected_dirs.add(parent)
            parent = posixpath.dirname(parent)
    _require([row["relpath"] for row in directories] == sorted(expected_dirs)
             and len(directories) == EXPECTED_DIRECTORIES,
             "stable_directory_domain_ne_frozen")
    _require([row["relpath"] for row in observed_entries] == sorted(expected),
             "stable_tree_entry_domain_ne_manifest")
    physical_rows = []
    for relpath in sorted(expected):
        row = expected[relpath]
        path = os.path.join(STABLE_ROOT, *relpath.split("/"))
        if row["kind"] == "file":
            facts = io.file_facts(path)
            _exact_keys(facts, ("mode", "size", "sha256"), "physical_file_facts")
            _require((facts["mode"], facts["size"], facts["sha256"])
                     == (row["mode"], row["size"], row["sha256"]),
                     "stable_file_ne_manifest:%s" % relpath)
            physical_rows.append(dict(row))
        else:
            st = io.lstat(path)
            _require(stat.S_ISLNK(st.st_mode), "stable_symlink_ne_lstat:%s" % relpath)
            target = io.readlink(path)
            _require(target == row["target"], "stable_symlink_target_ne_manifest:%s" % relpath)
            physical_rows.append(dict(row))
    tree_body = {"directories": directories, "entries": physical_rows}
    tree_digest = _digest(tree_body)
    _require(tree_digest == EXPECTED_TREE_BINDING_DIGEST, "stable_tree_binding_digest_ne_frozen")
    return {
        "directories": len(directories),
        "physical_regular_files": sum(row["kind"] == "file" for row in physical_rows),
        "physical_symlinks": sum(row["kind"] == "symlink" for row in physical_rows),
        "tree_binding_digest": tree_digest,
    }


def _physical_runtime_rows(io, runtime_rows):
    out = []
    for row in runtime_rows:
        path = row["resolved_path"]
        _require(io.realpath(path) == path,
                 "runtime_resolved_path_not_physical:%s" % row["soname"])
        st = io.lstat(path)
        _require(stat.S_ISREG(st.st_mode) and not stat.S_ISLNK(st.st_mode),
                 "runtime_resolved_not_regular:%s" % row["soname"])
        facts = io.file_facts(path)
        expected_mode = EXPECTED_RUNTIME_MODES[row["soname"]]
        _require((facts["mode"], facts["size"], facts["sha256"])
                 == (expected_mode, row["size"], row["sha256"]),
                 "runtime_physical_ne_resolution:%s" % row["soname"])
        out.append(dict(row, mode=expected_mode))
    return out


def _physical_system_executables(io):
    out = []
    for expected in EXPECTED_SYSTEM_EXECUTABLES:
        path = expected["path"]
        st = io.lstat(path)
        _require(stat.S_ISREG(st.st_mode) and not stat.S_ISLNK(st.st_mode),
                 "system_executable_not_regular:%s" % path)
        facts = io.file_facts(path)
        _require(facts == {key: expected[key] for key in ("mode", "size", "sha256")},
                 "system_executable_ne_frozen:%s" % path)
        out.append(dict(expected))
    return out


def _read_identity(io, path, expected, where):
    raw = io.read_bytes(path)
    try:
        text = raw.decode("ascii")
    except UnicodeDecodeError as exc:
        raise StableCudaJitError("%s_not_ascii" % where) from exc
    _require(text == expected + "\n", "%s_ne_frozen" % where)
    return expected


def validate_stable_cuda_physical_jit(io=None):
    """Re-read and re-hash the fixed M3 stable CUDA closure; perform no execution."""
    reader = LocalReadOnlyIO() if io is None else io
    _io_capabilities(reader)
    _validate_root_ancestors(reader)
    hostname = _read_identity(reader, "/etc/hostname", EXPECTED_M3_HOSTNAME, "m3_hostname")
    boot_id = _read_identity(reader, "/proc/sys/kernel/random/boot_id", EXPECTED_M3_BOOT_ID,
                             "m3_boot_id")

    closure_path = STABLE_ROOT + "/" + CLOSURE_RELPATH
    runtime_path = STABLE_ROOT + "/" + RUNTIME_RELPATH
    activation_path = STABLE_ROOT + "/" + ACTIVATION_RELPATH
    closure_raw = reader.read_bytes(closure_path)
    runtime_raw = reader.read_bytes(runtime_path)
    activation_raw = reader.read_bytes(activation_path)
    gmxrc_raw = reader.read_bytes(GMXRC_PATH)
    version_raw = reader.read_bytes(VERSION_PATH)
    gmx_facts = reader.file_facts(GMX_PATH)

    closure_file = _artifact(closure_raw, path=closure_path, expected_size=EXPECTED_CLOSURE_SIZE,
                             expected_sha=EXPECTED_CLOSURE_SHA256, where="closure_manifest")
    runtime_file = _artifact(runtime_raw, path=runtime_path, expected_size=EXPECTED_RUNTIME_SIZE,
                             expected_sha=EXPECTED_RUNTIME_SHA256, where="runtime_resolution")
    activation_file = _artifact(activation_raw, path=activation_path,
                                expected_size=EXPECTED_ACTIVATION_SIZE,
                                expected_sha=EXPECTED_ACTIVATION_SHA256, where="activation")
    _artifact(gmxrc_raw, path=GMXRC_PATH, expected_size=EXPECTED_GMXRC_SIZE,
              expected_sha=EXPECTED_GMXRC_SHA256, where="gmxrc")
    _artifact(version_raw, path=VERSION_PATH, expected_size=EXPECTED_VERSION_SIZE,
              expected_sha=EXPECTED_VERSION_SHA256, where="gmx_version")
    _require(gmx_facts == {"mode": 0o555, "size": EXPECTED_GMX_SIZE,
                           "sha256": EXPECTED_GMX_SHA256}, "gmx_binary_ne_frozen")

    closure = _parse_canonical_json(closure_raw, "closure_manifest")
    runtime = _parse_canonical_json(runtime_raw, "runtime_resolution")
    activation = _parse_canonical_json(activation_raw, "activation")
    closure_rows = _validate_closure(closure)
    runtime_rows = _validate_runtime(runtime)
    _validate_activation(activation)
    closure_index = {row["relpath"]: row for row in closure_rows}
    for relpath, raw, expected_sha, expected_size in (
        (RUNTIME_RELPATH, runtime_raw, EXPECTED_RUNTIME_SHA256, EXPECTED_RUNTIME_SIZE),
        (GMXRC_RELPATH, gmxrc_raw, EXPECTED_GMXRC_SHA256, EXPECTED_GMXRC_SIZE),
        (VERSION_RELPATH, version_raw, EXPECTED_VERSION_SHA256, EXPECTED_VERSION_SIZE),
        (GMX_RELPATH, None, EXPECTED_GMX_SHA256, EXPECTED_GMX_SIZE),
    ):
        row = closure_index.get(relpath)
        _require(row is not None and row.get("kind") == "file"
                 and (row["size"], row["sha256"]) == (expected_size, expected_sha),
                 "closure_key_artifact_binding_ne:%s" % relpath)
        if raw is not None:
            _require((len(raw), _sha(raw)) == (expected_size, expected_sha),
                     "key_artifact_bytes_ne:%s" % relpath)

    tree = _validate_tree(reader, closure_rows)
    physical_runtime = _physical_runtime_rows(reader, runtime_rows)
    system_executables = _physical_system_executables(reader)
    toolchain = _toolchain_binding(version_raw)
    receipt = {
        "schema": JIT_SCHEMA,
        "status": JIT_STATUS,
        "authority": dict(_AUTHORITY),
        "node": {"hostname": hostname, "boot_id": boot_id},
        "stable_root": STABLE_ROOT,
        "activation": dict(activation_file, activation_digest=EXPECTED_ACTIVATION_DIGEST),
        "closure": dict(closure_file, closure_digest=EXPECTED_CLOSURE_DIGEST,
                        regular_files=EXPECTED_REGULAR_FILES, symlinks=EXPECTED_SYMLINKS),
        "runtime": dict(runtime_file, resolution_digest=EXPECTED_RUNTIME_DIGEST,
                        rows=physical_runtime, system_executables=system_executables),
        "toolchain": toolchain,
        "tree": tree,
    }
    receipt["receipt_digest"] = _digest(receipt)
    validate_stable_cuda_jit_receipt(receipt)
    return receipt


def _validate_bound_artifact(row, expected, where):
    _exact_keys(row, expected.keys(), where)
    _require(row == expected, "%s_ne_frozen" % where)


def validate_stable_cuda_jit_receipt(receipt):
    """Filesystem-free exact-key validation for a reviewed canonical JIT receipt."""
    _exact_keys(receipt, _TOP_KEYS, "jit_receipt")
    _require(receipt["schema"] == JIT_SCHEMA and receipt["status"] == JIT_STATUS,
             "jit_receipt_schema_or_status_ne")
    _require(receipt["authority"] == _AUTHORITY, "jit_receipt_authority_ne_none")
    _require(receipt["node"] == {"hostname": EXPECTED_M3_HOSTNAME, "boot_id": EXPECTED_M3_BOOT_ID},
             "jit_receipt_node_ne_frozen")
    _require(receipt["stable_root"] == STABLE_ROOT, "jit_receipt_root_ne_frozen")
    _validate_bound_artifact(receipt["activation"], {
        "path": STABLE_ROOT + "/" + ACTIVATION_RELPATH, "size": EXPECTED_ACTIVATION_SIZE,
        "sha256": EXPECTED_ACTIVATION_SHA256, "activation_digest": EXPECTED_ACTIVATION_DIGEST,
    }, "jit_activation")
    _validate_bound_artifact(receipt["closure"], {
        "path": STABLE_ROOT + "/" + CLOSURE_RELPATH, "size": EXPECTED_CLOSURE_SIZE,
        "sha256": EXPECTED_CLOSURE_SHA256, "closure_digest": EXPECTED_CLOSURE_DIGEST,
        "regular_files": EXPECTED_REGULAR_FILES, "symlinks": EXPECTED_SYMLINKS,
    }, "jit_closure")
    runtime = receipt["runtime"]
    _exact_keys(runtime, ("path", "size", "sha256", "resolution_digest", "rows",
                          "system_executables"), "jit_runtime")
    _require((runtime["path"], runtime["size"], runtime["sha256"], runtime["resolution_digest"])
             == (STABLE_ROOT + "/" + RUNTIME_RELPATH, EXPECTED_RUNTIME_SIZE,
                 EXPECTED_RUNTIME_SHA256, EXPECTED_RUNTIME_DIGEST),
             "jit_runtime_artifact_ne_frozen")
    rows = runtime["rows"]
    _require(isinstance(rows, list) and len(rows) == EXPECTED_RUNTIME_ROWS,
             "jit_runtime_rows_count_ne")
    for row in rows:
        _exact_keys(row, ("soname", "resolved_path", "size", "sha256", "mode"),
                    "jit_runtime_row")
        _require(row["soname"] in EXPECTED_RUNTIME_MODES
                 and row["mode"] == EXPECTED_RUNTIME_MODES[row["soname"]],
                 "jit_runtime_mode_ne_frozen")
        _require("<node-conda>" not in row["resolved_path"],
                 "jit_runtime_dependency_in_conda_cache")
    _require([row["soname"] for row in rows] == sorted(EXPECTED_RUNTIME_MODES),
             "jit_runtime_soname_order_ne_frozen")
    runtime_payload = {
        "schema": "wp2-stable-cuda-runtime-resolution-v0.1",
        "rows": [{key: row[key] for key in ("soname", "resolved_path", "size", "sha256")}
                 for row in rows],
    }
    _require(_digest(runtime_payload) == EXPECTED_RUNTIME_DIGEST,
             "jit_runtime_rows_digest_ne_frozen")
    _require(runtime["system_executables"] == [dict(row) for row in EXPECTED_SYSTEM_EXECUTABLES],
             "jit_system_executables_ne_frozen")
    toolchain = receipt["toolchain"]
    _exact_keys(toolchain, ("binding", "build_fields", "execution_env"), "jit_toolchain")
    _exact_keys(toolchain["binding"], _BINDING_KEYS, "jit_toolchain_binding")
    expected_binding = {
        "gmxrc_path": GMXRC_PATH, "gmxrc_sha256": EXPECTED_GMXRC_SHA256,
        "gmx_realpath": GMX_PATH, "gmx_binary_sha256": EXPECTED_GMX_SHA256,
        "gromacs_version": "2026.0-conda_forge",
        "gmx_version_transcript_path": VERSION_PATH,
        "gmx_version_transcript_sha256": EXPECTED_VERSION_SHA256,
        "gmx_version_argv": [GMX_PATH, "--version"], "gmx_version_rc": 0,
    }
    _require(toolchain["binding"] == expected_binding, "jit_toolchain_binding_ne_frozen")
    _require(toolchain["build_fields"] == EXPECTED_BUILD_FIELDS,
             "jit_toolchain_build_fields_ne_frozen")
    _require(toolchain["execution_env"] == EXECUTION_ENV
             and "<node-conda>" not in "\0".join(toolchain["execution_env"].values()),
             "jit_toolchain_execution_env_ne_stable")
    _require(receipt["tree"] == {
        "directories": EXPECTED_DIRECTORIES,
        "physical_regular_files": EXPECTED_REGULAR_FILES + 2,
        "physical_symlinks": EXPECTED_SYMLINKS,
        "tree_binding_digest": EXPECTED_TREE_BINDING_DIGEST,
    }, "jit_tree_ne_frozen")
    unsigned = dict(receipt)
    claimed = unsigned.pop("receipt_digest")
    _require(isinstance(claimed, str) and _HEX64.fullmatch(claimed)
             and claimed == _digest(unsigned), "jit_receipt_digest_ne")
    return dict(receipt)


def canonical_receipt_bytes(receipt):
    """Return authority-file bytes: canonical UTF-8 JSON plus exactly one final LF."""
    return _canonical_bytes(validate_stable_cuda_jit_receipt(receipt)) + b"\n"


def toolchain_binding_from_receipt(receipt):
    """Return the runner-compatible exact nine-key binding from a valid receipt."""
    validated = validate_stable_cuda_jit_receipt(receipt)
    return dict(validated["toolchain"]["binding"])
