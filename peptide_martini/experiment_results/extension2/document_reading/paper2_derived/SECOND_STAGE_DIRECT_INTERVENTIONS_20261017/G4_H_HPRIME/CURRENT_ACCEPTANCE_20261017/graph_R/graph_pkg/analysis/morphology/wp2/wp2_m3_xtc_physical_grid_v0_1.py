"""Strict physical XTC time-grid evidence shared by M3 smoke and production.

The public producer is path-only.  It runs exactly ``gmx check -f <xtc>`` and
independently scans every XTC/XDR frame header from the bound physical file.
GROMACS progress output is deliberately treated as a sparse progress display,
not as a complete frame list.  Complete-grid authority comes from the XTC
headers, while the fixed ``gmx check`` transcript must independently report the
same frame count, cadence, atom count, first frame, and last frame.

No trajectory coordinates are decoded, no third-party package is imported, and
this module never opens an output file.
"""
from __future__ import annotations

import hashlib
import io
import json
import math
import os
import re
import stat
import struct
import subprocess


EVIDENCE_SCHEMA = "adapted-m3-physical-xtc-grid-evidence-v0.1"
SCAN_SCHEMA = "adapted-m3-streaming-xtc-xdr-header-scan-v0.1"
CHECK_SCHEMA = "adapted-m3-gmx-check-structured-transcript-v0.1"
XTC_MAGIC = 1995
_SHA_RE = re.compile(r"^[0-9a-f]{64}$")
_NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?"
_READING_RE = re.compile(
    r"Reading\s+frame\s+(\d+)\s+time\s+(%s)" % _NUMBER)
_LAST_RE = re.compile(r"Last\s+frame\s+(\d+)\s+time\s+(%s)" % _NUMBER)
_ATOM_RE = re.compile(r"(?m)^\s*#\s*Atoms\s+(\d+)\s*$")
_SUMMARY_RE = re.compile(
    r"(?m)^\s*(Step|Time|Coords|Box)\s+(\d+)\s+(%s)\s*$" % _NUMBER)


class XtcPhysicalGridError(Exception):
    """Fail-closed refusal in physical XTC grid validation."""


def _require(condition, reason):
    if not condition:
        raise XtcPhysicalGridError(reason)


def _sha(raw):
    return hashlib.sha256(bytes(raw)).hexdigest()


def _canonical(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                      allow_nan=False).encode("utf-8")


def _is_sha(value):
    return isinstance(value, str) and _SHA_RE.fullmatch(value) is not None


def _exact_int(value, where, *, positive=False):
    _require(type(value) is int, "%s_not_int" % where)
    if positive:
        _require(value > 0, "%s_not_positive" % where)
    return value


def _finite_number(value, where, *, positive=False):
    _require(type(value) in (int, float) and math.isfinite(value), "%s_not_finite" % where)
    if positive:
        _require(value > 0, "%s_not_positive" % where)
    return float(value)


class _HashedReader:
    def __init__(self, stream, size):
        self.stream = stream
        self.size = size
        self.offset = 0
        self.hasher = hashlib.sha256()

    def read_exact(self, count, where):
        _require(type(count) is int and count >= 0, "xtc_read_count_invalid:%s" % where)
        _require(self.offset + count <= self.size, "xtc_payload_past_eof:%s" % where)
        chunks, remaining = [], count
        while remaining:
            chunk = self.stream.read(min(remaining, 1024 * 1024))
            _require(isinstance(chunk, (bytes, bytearray)) and chunk,
                     "xtc_short_read:%s" % where)
            chunks.append(bytes(chunk))
            self.hasher.update(chunk)
            self.offset += len(chunk)
            remaining -= len(chunk)
        return b"".join(chunks)

    def read_magic_or_eof(self):
        if self.offset == self.size:
            return None
        return self.read_exact(4, "magic")


def _scan_stream(stream, size, *, expected_size, expected_sha256, expected_frames,
                 expected_step_delta, expected_time_delta_ps):
    """Private pure core used by both path validation and deterministic tests."""
    _exact_int(size, "xtc_size")
    _exact_int(expected_size, "expected_xtc_size", positive=True)
    _require(size == expected_size, "xtc_size_ne_expected")
    _require(_is_sha(expected_sha256), "expected_xtc_sha256_invalid")
    _exact_int(expected_frames, "expected_frames", positive=True)
    _exact_int(expected_step_delta, "expected_step_delta", positive=True)
    cadence = _finite_number(expected_time_delta_ps, "expected_time_delta_ps", positive=True)

    reader = _HashedReader(stream, size)
    frame_index = 0
    natoms_fixed = None
    first_step = first_time = last_step = last_time = None
    grid_hasher = hashlib.sha256()
    while True:
        magic_raw = reader.read_magic_or_eof()
        if magic_raw is None:
            break
        magic = struct.unpack(">i", magic_raw)[0]
        _require(magic == XTC_MAGIC, "xtc_magic_ne_1995:%d" % frame_index)
        natoms = struct.unpack(">i", reader.read_exact(4, "natoms"))[0]
        step = struct.unpack(">i", reader.read_exact(4, "step"))[0]
        time_ps = struct.unpack(">f", reader.read_exact(4, "time"))[0]
        box = struct.unpack(">9f", reader.read_exact(36, "box"))
        _require(natoms > 0, "xtc_natoms_not_positive:%d" % frame_index)
        if natoms_fixed is None:
            natoms_fixed = natoms
        _require(natoms == natoms_fixed, "xtc_natoms_drift:%d" % frame_index)
        _require(math.isfinite(time_ps), "xtc_time_not_finite:%d" % frame_index)
        _require(all(math.isfinite(value) for value in box),
                 "xtc_box_not_finite:%d" % frame_index)
        expected_step = frame_index * expected_step_delta
        expected_time = frame_index * cadence
        _require(step == expected_step, "xtc_step_grid_ne_expected:%d:%d/%d" %
                 (frame_index, step, expected_step))
        _require(time_ps == expected_time, "xtc_time_grid_ne_expected:%d:%.9g/%.9g" %
                 (frame_index, time_ps, expected_time))

        coordinate_count = struct.unpack(">i", reader.read_exact(4, "coordinate_count"))[0]
        _require(coordinate_count == natoms,
                 "xtc_coordinate_count_ne_natoms:%d" % frame_index)
        if coordinate_count <= 9:
            coords = struct.unpack(">%df" % (3 * coordinate_count),
                                   reader.read_exact(12 * coordinate_count, "coordinates"))
            _require(all(math.isfinite(value) for value in coords),
                     "xtc_coordinate_not_finite:%d" % frame_index)
        else:
            precision = struct.unpack(">f", reader.read_exact(4, "precision"))[0]
            _require(math.isfinite(precision) and precision > 0,
                     "xtc_precision_not_finite_positive:%d" % frame_index)
            reader.read_exact(24, "minmax_ints")
            smallidx = struct.unpack(">i", reader.read_exact(4, "smallidx"))[0]
            _require(smallidx >= 0, "xtc_smallidx_negative:%d" % frame_index)
            compressed_size = struct.unpack(">i", reader.read_exact(4, "compressed_size"))[0]
            _require(compressed_size > 0, "xtc_compressed_size_not_positive:%d" % frame_index)
            padded = (compressed_size + 3) & ~3
            reader.read_exact(padded, "compressed_payload")

        if frame_index == 0:
            first_step, first_time = step, time_ps
        last_step, last_time = step, time_ps
        grid_hasher.update(struct.pack(">qii f", frame_index, natoms, step, time_ps))
        frame_index += 1

    _require(reader.offset == size, "xtc_scan_end_offset_ne_file_size")
    _require(frame_index == expected_frames,
             "xtc_frame_count_ne_expected:%d/%d" % (frame_index, expected_frames))
    observed_sha = reader.hasher.hexdigest()
    _require(observed_sha == expected_sha256, "xtc_sha256_ne_expected")
    return {"schema": SCAN_SCHEMA, "file_size": size, "file_sha256": observed_sha,
            "frames": frame_index, "natoms": natoms_fixed,
            "first_step": first_step, "last_step": last_step,
            "first_time_ps": first_time, "last_time_ps": last_time,
            "step_delta": expected_step_delta, "time_delta_ps": cadence,
            "end_offset": reader.offset, "header_grid_digest": grid_hasher.hexdigest()}


def _scan_bytes(raw, **expected):
    _require(isinstance(raw, (bytes, bytearray)), "xtc_bytes_not_bytes")
    return _scan_stream(io.BytesIO(bytes(raw)), len(raw), **expected)


def _parse_check_text(text, scan, *, expected_frames, expected_time_delta_ps):
    _require(isinstance(text, str) and text, "gmx_check_text_empty")
    normalized = text.replace("\r", "\n")
    readings = [(int(index), float(time_ps)) for index, time_ps in _READING_RE.findall(normalized)]
    _require(readings, "gmx_check_reading_rows_empty")
    _require(readings[0] == (0, 0.0), "gmx_check_first_reading_ne_zero")
    _require(all(b[0] > a[0] for a, b in zip(readings, readings[1:])),
             "gmx_check_reading_frames_not_strict_increasing")
    cadence = float(expected_time_delta_ps)
    for index, time_ps in readings:
        _require(index < expected_frames and time_ps == index * cadence,
                 "gmx_check_progress_row_ne_grid:%d" % index)
    _require(readings[-1] == (expected_frames - 1, (expected_frames - 1) * cadence),
             "gmx_check_last_reading_ne_expected")

    last_rows = [(int(index), float(time_ps)) for index, time_ps in _LAST_RE.findall(normalized)]
    _require(len(last_rows) == 1, "gmx_check_last_frame_ne_exactly_one")
    _require(last_rows[0] == readings[-1], "gmx_check_last_frame_ne_last_reading")
    atom_rows = [int(value) for value in _ATOM_RE.findall(normalized)]
    _require(atom_rows == [scan["natoms"]], "gmx_check_atom_count_ne_scan")

    summary = {}
    for role, frames, timestep in _SUMMARY_RE.findall(normalized):
        _require(role not in summary, "gmx_check_summary_duplicate:%s" % role)
        summary[role] = {"frames": int(frames), "timestep_ps": float(timestep)}
    _require(set(summary) == {"Step", "Time", "Coords", "Box"},
             "gmx_check_summary_roles_ne_exact")
    for role, row in summary.items():
        _require(row == {"frames": expected_frames, "timestep_ps": cadence},
                 "gmx_check_summary_ne_expected:%s" % role)
    return {"progress_rows": len(readings),
            "first_progress": {"frame": readings[0][0], "time_ps": readings[0][1]},
            "last_progress": {"frame": readings[-1][0], "time_ps": readings[-1][1]},
            "last_frame": {"frame": last_rows[0][0], "time_ps": last_rows[0][1]},
            "summary": summary}


def _validate_check_capture(capture, scan, *, expected_argv, expected_frames,
                            expected_time_delta_ps):
    _require(isinstance(capture, dict), "gmx_check_capture_not_map")
    argv = capture.get("argv")
    _require(argv == list(expected_argv), "gmx_check_argv_ne_expected")
    _require(type(capture.get("rc")) is int and capture["rc"] == 0, "gmx_check_rc_ne_zero")
    stdout = capture.get("raw_stdout_text", capture.get("stdout_text"))
    stderr = capture.get("raw_stderr_text", "")
    _require(isinstance(stdout, str) and isinstance(stderr, str), "gmx_check_raw_text_not_str")
    if "raw_stdout_sha256" in capture:
        _require(capture["raw_stdout_sha256"] == _sha(stdout.encode("utf-8")),
                 "gmx_check_stdout_sha_ne")
    if "raw_stderr_sha256" in capture:
        _require(capture["raw_stderr_sha256"] == _sha(stderr.encode("utf-8")),
                 "gmx_check_stderr_sha_ne")
    parsed = _parse_check_text(stdout + "\n" + stderr, scan,
                               expected_frames=expected_frames,
                               expected_time_delta_ps=expected_time_delta_ps)
    return {"schema": CHECK_SCHEMA, "argv": list(argv), "rc": 0,
            "raw_stdout_text": stdout, "raw_stdout_sha256": _sha(stdout.encode("utf-8")),
            "raw_stderr_text": stderr, "raw_stderr_sha256": _sha(stderr.encode("utf-8")),
            **parsed}


def _verify_bytes_and_capture(raw, capture, *, expected_relpath, expected_size,
                              expected_sha256, expected_frames, expected_step_delta,
                              expected_time_delta_ps, expected_argv):
    scan = _scan_bytes(raw, expected_size=expected_size, expected_sha256=expected_sha256,
                       expected_frames=expected_frames,
                       expected_step_delta=expected_step_delta,
                       expected_time_delta_ps=expected_time_delta_ps)
    check = _validate_check_capture(capture, scan, expected_argv=expected_argv,
                                    expected_frames=expected_frames,
                                    expected_time_delta_ps=expected_time_delta_ps)
    evidence = {"schema": EVIDENCE_SCHEMA,
                "artifact": {"relpath": expected_relpath, "size": expected_size,
                             "sha256": expected_sha256},
                "expected": {"frames": expected_frames,
                             "step_delta": expected_step_delta,
                             "time_delta_ps": float(expected_time_delta_ps)},
                "scan": scan, "gmx_check": check}
    evidence["evidence_digest"] = _sha(_canonical(evidence))
    return evidence


def _canonical_absolute_file(path, where):
    _require(isinstance(path, str) and path.startswith("/"), "%s_not_absolute" % where)
    _require(path == os.path.realpath(path), "%s_not_canonical" % where)
    try:
        info = os.lstat(path)
    except OSError as exc:
        raise XtcPhysicalGridError("%s_missing:%s" % (where, exc)) from exc
    _require(stat.S_ISREG(info.st_mode) and not stat.S_ISLNK(info.st_mode),
             "%s_not_regular_nonsymlink" % where)
    return info


def _scan_path(path, **expected):
    info = _canonical_absolute_file(path, "xtc_path")
    with open(path, "rb", buffering=1024 * 1024) as stream:
        return _scan_stream(stream, info.st_size, **expected)


def capture_and_verify_xtc_grid(*, xtc_path, gmx_realpath, cwd, xtc_relpath, evidence_env,
                                expected_size, expected_sha256, expected_frames,
                                expected_step_delta, expected_time_delta_ps):
    """Produce physical grid evidence using only bound paths and a fixed read-only command.

    There is intentionally no runner, transcript, stdout, or times-text parameter.
    """
    _canonical_absolute_file(xtc_path, "xtc_path")
    _canonical_absolute_file(gmx_realpath, "gmx_realpath")
    _require(os.access(gmx_realpath, os.X_OK), "gmx_realpath_not_executable")
    _require(isinstance(cwd, str) and cwd.startswith("/") and cwd == os.path.realpath(cwd)
             and os.path.isdir(cwd) and not os.path.islink(cwd), "xtc_cwd_not_canonical_directory")
    _require(isinstance(xtc_relpath, str) and xtc_relpath and not xtc_relpath.startswith("/")
             and ".." not in xtc_relpath.split("/") and "\\" not in xtc_relpath,
             "xtc_relpath_invalid")
    _require(os.path.join(cwd, xtc_relpath) == xtc_path, "xtc_path_ne_cwd_relpath")
    _require(isinstance(evidence_env, dict) and evidence_env
             and all(isinstance(k, str) and k and isinstance(v, str)
                     for k, v in evidence_env.items()), "evidence_env_invalid")
    _require(evidence_env.get("GMX_MAXBACKUP") == "-1", "evidence_env_gmx_maxbackup_ne_minus_one")
    argv = [gmx_realpath, "check", "-f", xtc_relpath]
    try:
        proc = subprocess.run(argv, cwd=cwd, env=dict(evidence_env), stdin=subprocess.DEVNULL,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
    except OSError as exc:
        raise XtcPhysicalGridError("gmx_check_launch_failed:%s" % exc) from exc
    try:
        stdout, stderr = proc.stdout.decode("utf-8"), proc.stderr.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise XtcPhysicalGridError("gmx_check_output_not_utf8") from exc
    scan = _scan_path(xtc_path, expected_size=expected_size, expected_sha256=expected_sha256,
                      expected_frames=expected_frames, expected_step_delta=expected_step_delta,
                      expected_time_delta_ps=expected_time_delta_ps)
    capture = {"argv": argv, "rc": proc.returncode,
               "raw_stdout_text": stdout, "raw_stderr_text": stderr,
               "raw_stdout_sha256": _sha(stdout.encode("utf-8")),
               "raw_stderr_sha256": _sha(stderr.encode("utf-8"))}
    check = _validate_check_capture(capture, scan, expected_argv=argv,
                                    expected_frames=expected_frames,
                                    expected_time_delta_ps=expected_time_delta_ps)
    evidence = {"schema": EVIDENCE_SCHEMA,
                "artifact": {"relpath": xtc_relpath, "size": expected_size,
                             "sha256": expected_sha256},
                "expected": {"frames": expected_frames, "step_delta": expected_step_delta,
                             "time_delta_ps": float(expected_time_delta_ps)},
                "scan": scan, "gmx_check": check}
    evidence["evidence_digest"] = _sha(_canonical(evidence))
    return evidence


def validate_persisted_xtc_grid(*, xtc_path, evidence_path):
    """Read an evidence file by path, then rehash and rescan its physical XTC."""
    _canonical_absolute_file(evidence_path, "xtc_evidence_path")
    with open(evidence_path, "rb") as stream:
        raw_evidence = stream.read()
    try:
        evidence = json.loads(raw_evidence.decode("utf-8"))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise XtcPhysicalGridError("xtc_evidence_not_utf8_json") from exc
    _require(_canonical(evidence) + b"\n" == raw_evidence,
             "xtc_evidence_not_canonical_plus_lf")
    _require(isinstance(evidence, dict) and evidence.get("schema") == EVIDENCE_SCHEMA,
             "xtc_evidence_schema_ne")
    claimed = evidence.get("evidence_digest")
    unsigned = {k: v for k, v in evidence.items() if k != "evidence_digest"}
    _require(_is_sha(claimed) and claimed == _sha(_canonical(unsigned)), "xtc_evidence_digest_ne")
    artifact, expected = evidence.get("artifact"), evidence.get("expected")
    _require(isinstance(artifact, dict) and set(artifact) == {"relpath", "size", "sha256"},
             "xtc_evidence_artifact_keys_ne")
    _require(isinstance(expected, dict)
             and set(expected) == {"frames", "step_delta", "time_delta_ps"},
             "xtc_evidence_expected_keys_ne")
    scan = _scan_path(xtc_path, expected_size=artifact["size"],
                      expected_sha256=artifact["sha256"], expected_frames=expected["frames"],
                      expected_step_delta=expected["step_delta"],
                      expected_time_delta_ps=expected["time_delta_ps"])
    _require(scan == evidence.get("scan"), "xtc_evidence_scan_ne_physical")
    check = _validate_check_capture(evidence.get("gmx_check"), scan,
                                    expected_argv=evidence["gmx_check"].get("argv", []),
                                    expected_frames=expected["frames"],
                                    expected_time_delta_ps=expected["time_delta_ps"])
    _require(check == evidence.get("gmx_check"), "xtc_evidence_check_ne_validated")
    return evidence


__all__ = ["EVIDENCE_SCHEMA", "XtcPhysicalGridError", "capture_and_verify_xtc_grid",
           "validate_persisted_xtc_grid"]
