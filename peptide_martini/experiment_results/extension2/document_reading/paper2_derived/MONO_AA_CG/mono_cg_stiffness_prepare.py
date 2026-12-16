#!/usr/bin/env python3
"""Prepare the six-sequence Martini-3 stiffness input family.

This module is deliberately narrower than a simulation builder.  It reads six
SHA-pinned k=75 mother ITPs, validates the two registered SC-BB-BB-SC rows,
and renders k=75/50/25/0 by changing only the force-constant token on those
two rows.  It does not invoke GROMACS, create TPRs, or read trajectories.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import re
from dataclasses import dataclass
from pathlib import Path


HERE = Path(__file__).resolve().parent
DERIVED = HERE.parent
PROJECT_ROOT = HERE.parents[4]
INPUT_READINESS = HERE / "INPUT_READINESS.md"
DEFAULT_OUTPUT_ROOT = HERE / "cg_stiffness_v0_1"

SC_COMMENT = "SC-BB-BB-SC"
SC_HEADER = "; SC-BB-BB-SC scFix"
ALLOWED_K = (75, 50, 25, 0)
SHA_RE = re.compile(r"^[0-9a-f]{64}$")


class StiffnessPrepareError(RuntimeError):
    """Fail-closed input preparation error."""


def require(condition: bool, reason: str) -> None:
    if not condition:
        raise StiffnessPrepareError(reason)


def sha256(raw: bytes) -> str:
    return hashlib.sha256(raw).hexdigest()


def canonical_json(value: object) -> bytes:
    return (json.dumps(value, ensure_ascii=False, sort_keys=True,
                       separators=(",", ":")) + "\n").encode("utf-8")


@dataclass(frozen=True)
class RegisteredRow:
    atoms: tuple[int, int, int, int]
    phase: str


@dataclass(frozen=True)
class MotherSpec:
    sequence: str
    path: Path
    sha256: str
    rows: tuple[RegisteredRow, RegisteredRow]
    existing_off: Path | None = None


MOTHERS: dict[str, MotherSpec] = {
    "KFF": MotherSpec(
        "KFF", DERIVED / "AZ_scfix_v3_20260930/package_v3b/itp/KFF_A.itp",
        "40f2ee83a5045431d354c2d3cf7265403fb08442aa19320da206981dee412dba",
        (RegisteredRow((2, 1, 4, 5), "9.0"), RegisteredRow((5, 4, 8, 9), "18.2")),
        DERIVED / "OFF_scfix_PREP_v2_20261003/itp/KFF_OFF.itp",
    ),
    "FKF": MotherSpec(
        "FKF", DERIVED / "AZ_scfix_v3_20260930/package_v3b/itp/FKF_A.itp",
        "c9ba3c6add5a911edf5e93456a58dde3729374e77ebc36058b4abccc0c03c844",
        (RegisteredRow((2, 1, 5, 6), "18.8"), RegisteredRow((6, 5, 8, 9), "12.0")),
        DERIVED / "OFF_scfix_PREP_v2_20261003/itp/FKF_OFF.itp",
    ),
    "FFK": MotherSpec(
        "FFK", DERIVED / "AZ_scfix_v3_20260930/package_v3b/itp/FFK_A.itp",
        "5293e882d6349c37d4cb04c46ac3958e803dfa5cda3c5bcf01fc3aca0aea80e7",
        (RegisteredRow((2, 1, 5, 6), "15.4"), RegisteredRow((6, 5, 9, 10), "21.2")),
        DERIVED / "OFF_scfix_PREP_v2_20261003/itp/FFK_OFF.itp",
    ),
    "KWW": MotherSpec(
        "KWW", DERIVED / "G4LOW_AOFF_PREP_20261004/package/itp/KWW_A.itp",
        "81836f95040b5d0ffe9b4f21ee9b061ab0c5a2f0d72b2c3155d877114c4f84c9",
        (RegisteredRow((2, 1, 4, 5), "9.2"), RegisteredRow((5, 4, 10, 11), "16.5")),
        DERIVED / "G4LOW_AOFF_PREP_20261004/package/itp/KWW_OFF.itp",
    ),
    "WKW": MotherSpec(
        "WKW", DERIVED / "G4LOW_AOFF_PREP_20261004/package/itp/WKW_A.itp",
        "f306e87cbc76274790fd566dfe14c9677d444b07c021ef8b394fa0f6010bb3d5",
        (RegisteredRow((2, 1, 7, 8), "15.7"), RegisteredRow((8, 7, 10, 11), "13.1")),
        DERIVED / "G4LOW_AOFF_PREP_20261004/package/itp/WKW_OFF.itp",
    ),
    "WWK": MotherSpec(
        "WWK", DERIVED / "WWK_topology_20261004/remote_copy/WWK/m3/PEP_0.itp",
        "3e03dfbb7872fc2f4855d105de27a58dddd864b8dc2b203a308a44950fc28aa7",
        (RegisteredRow((2, 1, 7, 8), "12.5"), RegisteredRow((8, 7, 13, 14), "18.4")),
        None,
    ),
}


@dataclass(frozen=True)
class ParsedTarget:
    line_index: int
    force_start: int
    force_end: int
    tokens: tuple[str, ...]


def _section_name(line: str) -> str | None:
    match = re.fullmatch(r"\s*\[\s*([^]]+?)\s*]\s*", line)
    return match.group(1).strip().lower() if match else None


def _target_candidate(line: str) -> tuple[list[re.Match[str]], str] | None:
    body, separator, comment = line.partition(";")
    if not separator or SC_COMMENT not in comment:
        return None
    spans = list(re.finditer(r"\S+", body))
    if not spans:
        return None
    require(comment.strip() == SC_COMMENT, "registered_row_comment_ne_exact")
    require(len(spans) == 8, "registered_row_field_count_ne_8")
    return spans, comment


def inspect_registered_rows(raw: bytes, spec: MotherSpec, expected_k: int) -> tuple[ParsedTarget, ParsedTarget]:
    require(type(expected_k) is int and expected_k in ALLOWED_K, "stiffness_k_not_allowed")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise StiffnessPrepareError("itp_not_utf8") from exc
    lines = text.splitlines(keepends=True)
    targets: list[ParsedTarget] = []
    section: str | None = None
    for index, full_line in enumerate(lines):
        content = full_line[:-2] if full_line.endswith("\r\n") else (
            full_line[:-1] if full_line.endswith("\n") else full_line)
        found_section = _section_name(content)
        if found_section is not None:
            section = found_section
            continue
        candidate = _target_candidate(content)
        if candidate is None:
            continue
        require(section == "dihedrals", "registered_row_outside_dihedrals")
        spans, _ = candidate
        tokens = tuple(match.group(0) for match in spans)
        force = spans[6]
        targets.append(ParsedTarget(index, force.start(), force.end(), tokens))

    require(len(targets) == 2, f"registered_row_count_ne_2:{len(targets)}")
    require(targets[1].line_index == targets[0].line_index + 1,
            "registered_rows_not_consecutive")
    require(targets[0].line_index > 0
            and lines[targets[0].line_index - 1].strip() == SC_HEADER,
            "registered_header_ne_exact")

    for parsed, expected in zip(targets, spec.rows):
        tokens = parsed.tokens
        require(tuple(tokens[:4]) == tuple(str(x) for x in expected.atoms),
                "registered_atoms_ne_expected")
        require(tokens[4] == "1", "registered_function_ne_1")
        require(tokens[5] == expected.phase, "registered_phase_ne_expected")
        require(tokens[6] == str(expected_k), "registered_force_constant_ne_expected")
        require(tokens[7] == "1", "registered_multiplicity_ne_1")
    return targets[0], targets[1]


def validate_inventory_binding(note_raw: bytes = INPUT_READINESS.read_bytes()) -> str:
    try:
        note = note_raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise StiffnessPrepareError("input_readiness_not_utf8") from exc
    for spec in MOTHERS.values():
        require(note.count(spec.sha256) == 1,
                f"mother_sha_not_uniquely_bound_in_input_readiness:{spec.sequence}")
    return sha256(note_raw)


def read_mother(spec: MotherSpec) -> bytes:
    require(spec.path.is_file() and not spec.path.is_symlink(),
            f"mother_not_regular:{spec.sequence}")
    raw = spec.path.read_bytes()
    require(sha256(raw) == spec.sha256, f"mother_sha_ne:{spec.sequence}")
    inspect_registered_rows(raw, spec, 75)
    return raw


def _mask_force_fields(raw: bytes, spec: MotherSpec, expected_k: int) -> bytes:
    targets = inspect_registered_rows(raw, spec, expected_k)
    lines = raw.decode("utf-8").splitlines(keepends=True)
    for target in targets:
        line = lines[target.line_index]
        lines[target.line_index] = (line[:target.force_start] + "@K@" + line[target.force_end:])
    return "".join(lines).encode("utf-8")


def assert_only_force_constant_changed(mother: bytes, rendered: bytes,
                                       spec: MotherSpec, stiffness_k: int) -> None:
    require(_mask_force_fields(mother, spec, 75)
            == _mask_force_fields(rendered, spec, stiffness_k),
            "non_force_constant_bytes_changed")
    if stiffness_k == 75:
        require(rendered == mother, "k75_not_exact_mother_copy")


def render_stiffness(mother: bytes, spec: MotherSpec, stiffness_k: int) -> bytes:
    require(type(stiffness_k) is int and stiffness_k in ALLOWED_K,
            "stiffness_k_not_allowed")
    require(sha256(mother) == spec.sha256, f"mother_sha_ne:{spec.sequence}")
    targets = inspect_registered_rows(mother, spec, 75)
    if stiffness_k == 75:
        return mother
    lines = mother.decode("utf-8").splitlines(keepends=True)
    for target in targets:
        line = lines[target.line_index]
        lines[target.line_index] = (
            line[:target.force_start] + str(stiffness_k) + line[target.force_end:]
        )
    rendered = "".join(lines).encode("utf-8")
    inspect_registered_rows(rendered, spec, stiffness_k)
    assert_only_force_constant_changed(mother, rendered, spec, stiffness_k)
    return rendered


def _whitespace_normalized(raw: bytes) -> bytes:
    return b"\n".join(b" ".join(line.split()) for line in raw.splitlines())


def compare_existing_off(spec: MotherSpec, rendered_k0: bytes) -> dict:
    if spec.existing_off is None:
        return {"sequence": spec.sequence, "status": "NO_EXISTING_OFF_REFERENCE"}
    path = spec.existing_off
    require(path.is_file() and not path.is_symlink(),
            f"existing_off_not_regular:{spec.sequence}")
    existing = path.read_bytes()
    inspect_registered_rows(existing, spec, 0)
    if existing == rendered_k0:
        mode = "BYTE_EXACT"
    else:
        require(_whitespace_normalized(existing) == _whitespace_normalized(rendered_k0),
                f"existing_off_nonwhitespace_drift:{spec.sequence}")
        mode = "WHITESPACE_ONLY_EQUIVALENT"
    try:
        displayed_path = str(path.relative_to(PROJECT_ROOT))
    except ValueError:
        displayed_path = str(path)
    return {
        "sequence": spec.sequence,
        "status": "EXISTING_OFF_SEMANTICS_RETAINED",
        "comparison": mode,
        "existing_relpath": displayed_path,
        "existing_sha256": sha256(existing),
        "rendered_sha256": sha256(rendered_k0),
        "difference_if_not_exact": "WHITESPACE_ONLY" if mode != "BYTE_EXACT" else "NONE",
    }


def _write_exclusive(path: Path, raw: bytes, mode: int = 0o444) -> None:
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL
    if hasattr(os, "O_NOFOLLOW"):
        flags |= os.O_NOFOLLOW
    descriptor = os.open(path, flags, mode)
    try:
        with os.fdopen(descriptor, "wb") as handle:
            handle.write(raw)
            handle.flush()
            os.fsync(handle.fileno())
    except Exception:
        try:
            path.unlink()
        except OSError:
            pass
        raise
    os.chmod(path, mode)


def build_package(output_root: Path = DEFAULT_OUTPUT_ROOT) -> dict:
    output_root = output_root.resolve()
    require(not output_root.exists() and not output_root.is_symlink(),
            "output_root_must_be_absent")
    require(INPUT_READINESS.is_file() and not INPUT_READINESS.is_symlink(),
            "input_readiness_not_regular")
    note_raw = INPUT_READINESS.read_bytes()
    note_sha = validate_inventory_binding(note_raw)

    rendered_by_relpath: dict[str, bytes] = {}
    artifacts: list[dict] = []
    comparisons: list[dict] = []
    mothers: list[dict] = []
    for sequence in sorted(MOTHERS):
        spec = MOTHERS[sequence]
        mother = read_mother(spec)
        mothers.append({
            "sequence": sequence,
            "source_relpath": str(spec.path.relative_to(PROJECT_ROOT)),
            "source_sha256": spec.sha256,
            "registered_rows": [
                {"atoms": list(row.atoms), "function": 1, "phase_deg": row.phase,
                 "force_constant": 75, "multiplicity": 1}
                for row in spec.rows
            ],
        })
        for stiffness_k in ALLOWED_K:
            rendered = render_stiffness(mother, spec, stiffness_k)
            relpath = f"itp/{sequence}_k{stiffness_k}.itp"
            rendered_by_relpath[relpath] = rendered
            artifacts.append({
                "sequence": sequence,
                "stiffness_k": stiffness_k,
                "relpath": relpath,
                "size": len(rendered),
                "sha256": sha256(rendered),
                "mother_sha256": spec.sha256,
                "registered_row_count": 2,
            })
        comparisons.append(compare_existing_off(spec, rendered_by_relpath[f"itp/{sequence}_k0.itp"]))

    require(len(rendered_by_relpath) == 24
            and len({x["relpath"] for x in artifacts}) == 24,
            "artifact_family_shape_invalid")
    payload = {
        "schema": "mono-cg-stiffness-input-payload-v0.1",
        "status": "CG_STIFFNESS_INPUT_BUILD_PASS_NOT_TPR_NOT_MD",
        "allowed_stiffness_k": list(ALLOWED_K),
        "artifact_count": 24,
        "mother_count": 6,
        "input_readiness_sha256": note_sha,
        "builder_sha256": sha256(Path(__file__).resolve().read_bytes()),
        "mothers": mothers,
        "artifacts": artifacts,
        "existing_off_comparisons": comparisons,
        "zero_force_policy": {
            "source_itp_requirement": "EXACTLY_TWO_EXPLICIT_SC_BB_BB_SC_ROWS_WITH_K_0",
            "effective_tpr_policy": "GROMPP_MAY_OMIT_ZERO_FORCE_TERMS",
            "future_tpr_gate": "VERIFY_SOURCE_TWO_ROWS_AND_ACCEPT_EFFECTIVE_ZERO_ROW_OMISSION_ONLY",
            "tpr_generated_in_this_build": False,
        },
        "gromacs_invoked": False,
        "simulation_run": False,
        "scientific_values_read": False,
    }
    envelope = {
        "schema": "mono-cg-stiffness-input-manifest-v0.1",
        "payload": payload,
        "payload_digest": sha256(canonical_json(payload)),
    }
    manifest_raw = canonical_json(envelope)

    output_root.mkdir(mode=0o755, parents=False, exist_ok=False)
    itp_root = output_root / "itp"
    itp_root.mkdir(mode=0o755, exist_ok=False)
    try:
        for relpath in sorted(rendered_by_relpath):
            _write_exclusive(output_root / relpath, rendered_by_relpath[relpath])
        _write_exclusive(output_root / "manifest.json", manifest_raw)
    except Exception:
        # Keep any partial tree as a visible fail-closed tombstone.  A retry may
        # not overwrite it and must use a reviewed new output root.
        raise

    return {
        "status": payload["status"],
        "output_root": str(output_root),
        "artifact_count": 24,
        "manifest_sha256": sha256(manifest_raw),
        "payload_digest": envelope["payload_digest"],
    }


def verify_sources() -> dict:
    require(INPUT_READINESS.is_file() and not INPUT_READINESS.is_symlink(),
            "input_readiness_not_regular")
    note_sha = validate_inventory_binding(INPUT_READINESS.read_bytes())
    rows = []
    for sequence in sorted(MOTHERS):
        spec = MOTHERS[sequence]
        mother = read_mother(spec)
        outputs = {str(k): sha256(render_stiffness(mother, spec, k)) for k in ALLOWED_K}
        compare_existing_off(spec, render_stiffness(mother, spec, 0))
        rows.append({"sequence": sequence, "mother_sha256": spec.sha256,
                     "rendered_sha256": outputs})
    return {
        "status": "CG_STIFFNESS_SOURCE_VERIFY_PASS_NOT_BUILD",
        "input_readiness_sha256": note_sha,
        "sequences": rows,
        "gromacs_invoked": False,
        "simulation_run": False,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Render the M3 monomer stiffness ITP family")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--verify-only", action="store_true")
    mode.add_argument("--build", action="store_true")
    parser.add_argument("--output-root", type=Path, default=DEFAULT_OUTPUT_ROOT)
    args = parser.parse_args(argv)
    result = verify_sources() if args.verify_only else build_package(args.output_root)
    print(json.dumps(result, ensure_ascii=False, sort_keys=True))
    return 0


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except StiffnessPrepareError as exc:
        print(json.dumps({"status": "STOP", "reason": str(exc)}, sort_keys=True))
        raise SystemExit(1)
