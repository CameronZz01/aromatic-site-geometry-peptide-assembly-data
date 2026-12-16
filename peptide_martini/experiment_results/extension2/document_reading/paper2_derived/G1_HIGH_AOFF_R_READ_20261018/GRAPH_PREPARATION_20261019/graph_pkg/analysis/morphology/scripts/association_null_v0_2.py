#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Sequence-matched static null for the association/D–F–P contract.

The generator deliberately invokes the installed ``gmx insert-molecules``.
This avoids re-implementing its atom-name/radius database semantics: ``-radius
0.21`` is a fallback single-atom radius/distance, while GROMACS rejects overlap
using the sum of the two atoms' radii.  The old Python null incorrectly treated
0.21 nm as a universal centre-distance exclusion and must not be reused.

This program performs no MD and never reads production outcomes.  It uses only
pre-production ``cg_mono.pdb``, the three first-frame box vectors recorded by
the rev5 support audit, the authoritative peptide ITP, and the frozen
association contract.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
from typing import Any, Mapping, Sequence

import numpy as np

import association_contract as A
import morphology_engine_v21 as E
import pairing_registry as R


SCHEMA = "association-static-null-report-v0.1"
_RUN_RE_TEMPLATE = r"^runs_panel38/cg_([A-Z]{3})_martini21_path_s([%s])$"
_REPLICATE_LABEL_RE = re.compile(r"^s([1-9])$")


def _replicates_from_contract(contract: Mapping[str, Any]) -> list[int]:
    """Read the allowed replicate set from the contract.

    The only authority is ``matched_static_null.replicate_labels`` (of the form ``["s7","s8","s9"]``).
    This module no longer has any built-in replicate literal; a missing key in the contract means fail-closed.
    """
    section = contract.get("matched_static_null")
    labels = section.get("replicate_labels") if isinstance(section, dict) else None
    if not isinstance(labels, list) or not labels:
        raise NullContractError("contract_replicate_labels_missing")
    values: list[int] = []
    for label in labels:
        if not isinstance(label, str):
            raise NullContractError(f"contract_replicate_label_not_str:{label!r}")
        match = _REPLICATE_LABEL_RE.fullmatch(label)
        if match is None:
            raise NullContractError(f"contract_replicate_label_invalid:{label}")
        values.append(int(match.group(1)))
    if len(set(values)) != len(values):
        raise NullContractError(f"contract_replicate_labels_duplicated:{labels}")
    return values


def _compile_run_re(replicates: Sequence[int]) -> "re.Pattern[str]":
    """Compile the run-id regex for the given replicate set (single-digit character class, ascending, no duplicates)."""
    digits = sorted(int(value) for value in replicates)
    if not digits or len(set(digits)) != len(digits):
        raise NullContractError(f"replicate_set_invalid:{list(replicates)}")
    if digits[0] < 1 or digits[-1] > 9:
        raise NullContractError(f"replicate_set_out_of_range:{digits}")
    return re.compile(_RUN_RE_TEMPLATE % "".join(str(value) for value in digits))


class NullContractError(RuntimeError):
    pass


def _atomic_write_new(path: Path, payload: bytes) -> None:
    path = path.resolve()
    if path.exists():
        raise NullContractError(f"refuse_overwrite:{path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    temp = path.with_name(f".{path.name}.building-{os.getpid()}")
    if temp.exists():
        raise NullContractError(f"temporary_path_exists:{temp}")
    try:
        with open(temp, "xb") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(temp, path)
    finally:
        if temp.exists():
            temp.unlink()


def _canonical_bytes(value: Any) -> bytes:
    return (
        json.dumps(
            value, ensure_ascii=False, sort_keys=True, separators=(",", ":"),
            allow_nan=False,
        )
        + "\n"
    ).encode("utf-8")


def _numeric_or_none(value: Any) -> float | None:
    """Convert to a number; if it is not a number, return None, so that the caller gives an explicit rejection rather than raising TypeError.

    The default of ``dict.get(key, default)`` does not take effect when "the key exists but the value is None", so
    ``float(row.get("dt_ps", -1))`` would crash with TypeError instead of being fail-closed.
    B3 box rows have exactly this shape when the receipt is missing (dt_ps / n_raw_frames are null), so here
    the type is checked before the value is taken (the same principle as D11 "type check before taking the value").
    """
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        return None
    return float(value)


def _load_rev5_rows(
    path: str, *, expected_n_molecules: int, expected_sequences: int,
    expected_replicates: Sequence[int]
) -> dict[str, list[dict[str, Any]]]:
    replicates = sorted(int(value) for value in expected_replicates)
    # The box loop at line 271 of the sealed original hard-codes ``ordinal % 3``; this time it is left unchanged byte for byte;
    # therefore the replicate set must have exactly 3 members, otherwise the box loop and the replicate set would silently disagree.
    if len(replicates) != 3:
        raise NullContractError(f"contract_replicate_count_ne_3:{replicates}")
    run_re = _compile_run_re(replicates)
    report = json.loads(Path(path).read_text(encoding="utf-8"))
    if (
        report.get("passed") is not True
        or report.get("n_expected") != 114
        or report.get("n_found") != 114
        or report.get("n_ok") != 114
    ):
        raise NullContractError("rev5_report_not_114_PASS")
    grouped: dict[str, list[dict[str, Any]]] = {}
    for row in report.get("rows", []):
        run = str(row.get("run", ""))
        match = run_re.fullmatch(run)
        if match is None:
            raise NullContractError(f"rev5_run_id_invalid:{run}")
        sequence, replicate = match.group(1), int(match.group(2))
        if row.get("seq") != sequence or row.get("seed") != f"s{replicate}":
            raise NullContractError(f"rev5_sequence_replicate_mismatch:{run}")
        dt_ps = _numeric_or_none(row.get("dt_ps", -1))
        if dt_ps is None or dt_ps != 20.0:
            raise NullContractError(f"rev5_dt_not_20ps:{run}")
        if row.get("n_deduplicated") != 0 or row.get("n_frames_NA_technical") != 0:
            raise NullContractError(f"rev5_time_or_NA_failure:{run}")
        ncopies = _numeric_or_none(row.get("ncopies", -1))
        if ncopies is None or int(ncopies) != int(expected_n_molecules):
            raise NullContractError(f"rev5_ncopies_mismatch:{run}")
        if (
            row.get("orthorhombic_all_frames") is not True
            or row.get("Dmol_lt_chem_bound") is not True
            or row.get("unique_image_ok") is not True
            or not all(
                (row.get("contour_support") or {}).get(key) is True
                for key in ("cond1_intramolecular", "cond2_multiimage")
            )
        ):
            raise NullContractError(f"rev5_support_domain_failure:{run}")
        box = row.get("L_axes_first")
        if (
            not isinstance(box, list)
            or len(box) != 3
            or not all(math.isfinite(float(value)) and float(value) > 0 for value in box)
        ):
            raise NullContractError(f"rev5_first_box_invalid:{run}")
        grouped.setdefault(sequence, []).append(
            {**row, "_replicate": replicate, "_box_nm": [float(x) for x in box]}
        )
    if len(grouped) != int(expected_sequences):
        raise NullContractError(f"rev5_sequence_count:{len(grouped)}")
    for sequence, rows in grouped.items():
        rows.sort(key=lambda value: value["_replicate"])
        if [row["_replicate"] for row in rows] != replicates:
            raise NullContractError(f"rev5_replicates_invalid:{sequence}")
        bpm_values = {_numeric_or_none(row.get("bpm", -1)) for row in rows}
        if None in bpm_values:
            raise NullContractError(f"rev5_bpm_not_numeric:{sequence}")
        if len({int(value) for value in bpm_values if value is not None}) != 1:
            raise NullContractError(f"rev5_bpm_differs_across_replicates:{sequence}")
    return grouped


def _read_gro_positions(path: str) -> tuple[np.ndarray, np.ndarray]:
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    if len(lines) < 3:
        raise NullContractError("null_gro_too_short")
    try:
        n_atoms = int(lines[1].strip())
    except ValueError as exc:
        raise NullContractError("null_gro_count_invalid") from exc
    if len(lines) != n_atoms + 3:
        raise NullContractError("null_gro_line_count_mismatch")
    positions = np.empty((n_atoms, 3), dtype=float)
    for index, line in enumerate(lines[2 : 2 + n_atoms]):
        if len(line) < 44:
            raise NullContractError(f"null_gro_atom_short:{index}")
        try:
            positions[index] = (
                float(line[20:28]), float(line[28:36]), float(line[36:44])
            )
        except ValueError as exc:
            raise NullContractError(f"null_gro_atom_invalid:{index}") from exc
    try:
        raw_box = [float(value) for value in lines[-1].split()]
    except ValueError as exc:
        raise NullContractError("null_gro_box_invalid") from exc
    if len(raw_box) != 3:
        raise NullContractError("null_gro_not_orthorhombic")
    box = np.asarray(raw_box, dtype=float)
    if not np.all(np.isfinite(box)) or np.any(box <= 0):
        raise NullContractError("null_gro_box_invalid")
    return positions, box


def _seed(seed_namespace: str, sequence: str, ordinal: int) -> int:
    payload = f"{seed_namespace}\0{sequence}\0{ordinal}".encode("ascii")
    value = int.from_bytes(hashlib.sha256(payload).digest()[:8], "big")
    # GROMACS accepts a signed int; zero has special random semantics.
    return 1 + value % (2**31 - 2)


def _gmx_version(gmx_bin: str) -> str:
    proc = subprocess.run(
        [gmx_bin, "--version"], text=True, stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT, check=False,
    )
    if proc.returncode != 0:
        raise NullContractError(f"gmx_version_failed:rc={proc.returncode}")
    for line in proc.stdout.splitlines():
        if "GROMACS version:" in line:
            return line.split(":", 1)[1].strip()
    raise NullContractError("gmx_version_not_found")


def _run_insert(
    *,
    gmx_bin: str,
    mono_pdb: str,
    box_nm: Sequence[float],
    n_molecules: int,
    radius_nm: float,
    seed: int,
    output_gro: str,
) -> None:
    command = [
        gmx_bin, "insert-molecules",
        "-ci", mono_pdb,
        "-nmol", str(int(n_molecules)),
        "-box", *(f"{float(value):.9f}" for value in box_nm),
        "-seed", str(int(seed)),
        "-radius", f"{float(radius_nm):.9f}",
        "-rot", "xyz",
        "-o", output_gro,
    ]
    proc = subprocess.run(
        command, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        check=False,
    )
    if proc.returncode != 0:
        tail = "\n".join(proc.stdout.splitlines()[-20:])
        raise NullContractError(
            f"gmx_insert_failed:rc={proc.returncode}:tail={tail!r}"
        )
    if not Path(output_gro).is_file():
        raise NullContractError("gmx_insert_output_missing")


def _sequence_inputs(
    sequence: str,
    rows: Sequence[Mapping[str, Any]],
    panel_root: str,
) -> dict[str, Any]:
    run_dirs = [
        Path(panel_root) / (row.get("physical_dir") or Path(str(row["run"])).name)
        for row in rows
    ]
    for directory in run_dirs:
        if not directory.is_dir():
            raise NullContractError(f"run_dir_missing:{directory}")
    mono_paths = [directory / "cg_mono.pdb" for directory in run_dirs]
    itp_paths = [directory / "PEP_A.itp" for directory in run_dirs]
    if not all(path.is_file() for path in mono_paths + itp_paths):
        raise NullContractError(f"null_input_missing:{sequence}")
    mono_hashes = [A.sha256_file(path) for path in mono_paths]
    itp_hashes = [A.sha256_file(path) for path in itp_paths]
    if len(set(mono_hashes)) != 1:
        raise NullContractError(f"replicate_cg_mono_mismatch:{sequence}")
    if len(set(itp_hashes)) != 1:
        raise NullContractError(f"replicate_itp_mismatch:{sequence}")
    parsed = R.parse_itp(itp_paths[0])
    template = parsed["template"]
    if parsed["bpm"] != int(rows[0]["bpm"]):
        raise NullContractError(f"itp_bpm_rev5_mismatch:{sequence}")
    return {
        "mono_pdb": str(mono_paths[0]),
        "mono_sha256": mono_hashes[0],
        "itp_path": str(itp_paths[0]),
        "itp_sha256": itp_hashes[0],
        "bpm": int(parsed["bpm"]),
        "types_one": [str(row["martini_type"]) for row in template],
        "residues_one": [int(row["residue_index"]) for row in template],
        "boxes_nm": [list(row["_box_nm"]) for row in rows],
    }


def _run_sequence(payload: Mapping[str, Any]) -> dict[str, Any]:
    sequence = str(payload["sequence"])
    samples = int(payload["samples"])
    n_molecules = int(payload["n_molecules"])
    bpm = int(payload["bpm"])
    types_one = list(payload["types_one"])
    residues_one = list(payload["residues_one"])
    types = types_one * n_molecules
    residues = residues_one * n_molecules
    molecule_ids = np.repeat(np.arange(n_molecules, dtype=int), bpm)
    primary_p: list[int] = []
    backup_p: list[int] = []
    primary_largest: list[int] = []
    backup_largest: list[int] = []
    seeds: list[int] = []
    box_ordinals: list[int] = []
    with tempfile.TemporaryDirectory(prefix=f"assoc-null-{sequence}-") as temp_dir:
        for ordinal in range(samples):
            seed = _seed(str(payload["seed_namespace"]), sequence, ordinal)
            box_ordinal = ordinal % 3
            box = payload["boxes_nm"][box_ordinal]
            output = os.path.join(temp_dir, "null.gro")
            _run_insert(
                gmx_bin=str(payload["gmx_bin"]),
                mono_pdb=str(payload["mono_pdb"]),
                box_nm=box,
                n_molecules=n_molecules,
                radius_nm=float(payload["radius_nm"]),
                seed=seed,
                output_gro=output,
            )
            positions, output_box = _read_gro_positions(output)
            os.unlink(output)
            if not np.allclose(
                output_box,
                np.asarray(box, dtype=float),
                rtol=0.0,
                atol=float(payload["box_roundtrip_tolerance_nm"]),
            ):
                raise NullContractError(
                    f"null_output_box_mismatch:{sequence}:{ordinal}:"
                    f"{output_box.tolist()}!={list(box)}"
                )
            if len(positions) != n_molecules * bpm:
                raise NullContractError(
                    f"null_not_fully_placed:{sequence}:{ordinal}:"
                    f"{len(positions)}/{n_molecules*bpm}"
                )
            wrapped = positions % output_box
            pc = E.from_anchor_mic(wrapped, molecule_ids, output_box)
            if not pc.is_usable():
                raise NullContractError(
                    f"null_periodic_coordinates_NA:{sequence}:{ordinal}:"
                    f"{pc.reason_code}"
                )
            primary = A.build_association_frame(
                pc, types, residues, rule=A.PRIMARY_RULE
            )
            backup = A.build_association_frame(
                pc, types, residues, rule=A.BACKUP_RULE
            )
            if primary.get("status") != "ok" or backup.get("status") != "ok":
                raise NullContractError(
                    f"null_association_frame_NA:{sequence}:{ordinal}"
                )
            primary_p.append(int(primary["P_assoc_raw"]))
            backup_p.append(int(backup["P_assoc_raw"]))
            primary_largest.append(int(primary["largest_n"]))
            backup_largest.append(int(backup["largest_n"]))
            seeds.append(seed)
            box_ordinals.append(box_ordinal)
    return {
        "sequence": sequence,
        "n_samples": samples,
        "primary_P": primary_p,
        "backup_P": backup_p,
        "primary_largest_n": primary_largest,
        "backup_largest_n": backup_largest,
        "seed_digest": A.canonical_digest(seeds),
        "box_ordinal_digest": A.canonical_digest(box_ordinals),
        "mono_sha256": payload["mono_sha256"],
        "itp_sha256": payload["itp_sha256"],
        "boxes_nm": payload["boxes_nm"],
    }


def run_null(
    *,
    contract_path: str,
    forcefield_path: str,
    rev5_report_path: str,
    panel_root: str,
    gmx_bin: str,
    output_path: str,
    nproc: int,
    smoke_samples: int | None = None,
) -> dict[str, Any]:
    contract = A.load_contract(contract_path)
    contract_digest = A.canonical_digest(contract)
    expected_ff = contract["forcefield"]["sha256"]
    actual_ff = A.sha256_file(forcefield_path)
    if actual_ff != expected_ff:
        raise NullContractError(
            f"forcefield_sha_mismatch:{actual_ff}!={expected_ff}"
        )
    params = A.parse_martini_nonbond_params(forcefield_path)
    grouped = _load_rev5_rows(
        rev5_report_path,
        expected_n_molecules=int(
            contract["matched_static_null"]["n_molecules"]
        ),
        expected_sequences=int(contract["scope"]["n_sequences"]),
        expected_replicates=_replicates_from_contract(contract),
    )
    samples = (
        int(smoke_samples)
        if smoke_samples is not None
        else int(contract["matched_static_null"]["samples_per_sequence"])
    )
    if samples <= 0:
        raise NullContractError("null_samples_nonpositive")
    mode = "SMOKE_NOT_GATE" if smoke_samples is not None else "GATE0C"
    gmx_resolved = shutil.which(gmx_bin) or (
        os.path.abspath(gmx_bin) if os.path.isfile(gmx_bin) else None
    )
    if gmx_resolved is None:
        raise NullContractError(f"gmx_not_found:{gmx_bin}")
    version = _gmx_version(gmx_resolved)
    if version != contract["matched_static_null"]["generator_version_exact"]:
        raise NullContractError(
            "gmx_version_mismatch:"
            f"{version}!={contract['matched_static_null']['generator_version_exact']}"
        )

    payloads = []
    all_types: list[str] = []
    for sequence, rows in sorted(grouped.items()):
        inputs = _sequence_inputs(sequence, rows, panel_root)
        all_types.extend(inputs["types_one"])
        payloads.append(
            {
                **inputs,
                "sequence": sequence,
                "samples": samples,
                "n_molecules": int(contract["matched_static_null"]["n_molecules"]),
                "radius_nm": float(
                    contract["matched_static_null"]["insert_radius_nm"]
                ),
                "seed_namespace": contract["matched_static_null"][
                    "null_seed_namespace"
                ],
                "box_roundtrip_tolerance_nm": float(
                    contract["matched_static_null"][
                        "box_roundtrip_tolerance_nm"
                    ]
                ),
                "gmx_bin": gmx_resolved,
            }
        )
    A.validate_type_coverage(all_types, params)

    results: dict[str, dict[str, Any]] = {}
    with ProcessPoolExecutor(max_workers=int(nproc)) as pool:
        futures = {pool.submit(_run_sequence, payload): payload["sequence"] for payload in payloads}
        for future in as_completed(futures):
            sequence = futures[future]
            results[sequence] = future.result()

    primary_counts = {
        sequence: (sum(row["primary_P"]), int(row["n_samples"]))
        for sequence, row in sorted(results.items())
    }
    backup_counts = {
        sequence: (sum(row["backup_P"]), int(row["n_samples"]))
        for sequence, row in sorted(results.items())
    }
    if mode == "GATE0C":
        selection = A.select_global_rule(
            primary_counts,
            backup_counts,
            max_upper=float(
                contract["matched_static_null"]["P_null_gate"][
                    "max_clopper_pearson_upper"
                ]
            ),
            confidence=float(
                contract["matched_static_null"]["P_null_gate"][
                    "one_sided_confidence"
                ]
            ),
        )
    else:
        selection = {
            "selected_rule": None,
            "P_assoc_enabled": None,
            "selection_reason": "smoke_does_not_select_rule",
        }

    f_nondegeneracy: dict[str, Any]
    if mode == "GATE0C":
        selected_key = (
            "primary_largest_n"
            if selection["selected_rule"] == A.PRIMARY_RULE
            else "backup_largest_n"
        )
        alpha = float(
            contract["matched_static_null"]["F_null_gate"]["alpha"]
        )
        by_sequence = {}
        for sequence, row in sorted(results.items()):
            null_largest = row[selected_key]
            minimum_p = A.geometric_exceedance_p(
                int(contract["matched_static_null"]["n_molecules"]),
                null_largest,
            )
            by_sequence[sequence] = {
                "max_null_largest_n": max(null_largest),
                "minimum_achievable_p_geom": minimum_p,
                "passed": bool(minimum_p <= alpha),
            }
        f_nondegeneracy = {
            "evaluated": True,
            "selected_rule": selection["selected_rule"],
            "all_sequences_passed": all(
                row["passed"] for row in by_sequence.values()
            ),
            "by_sequence": by_sequence,
        }
    else:
        f_nondegeneracy = {
            "evaluated": False,
            "reason": "smoke_does_not_evaluate_statistical_gate",
        }

    gate_passed = (
        len(results) == 38
        and (
            mode != "GATE0C"
            or f_nondegeneracy["all_sequences_passed"]
        )
    )
    report = {
        "schema": SCHEMA,
        "status": "PASS" if gate_passed else "FAIL",
        "mode": mode,
        "contract_digest": contract_digest,
        "contract_status": contract["status"],
        "null_seed_namespace": contract["matched_static_null"][
            "null_seed_namespace"
        ],
        "forcefield_sha256": actual_ff,
        "forcefield_nonbond_pair_count": len(params),
        "gmx_version": version,
        "gmx_executable": os.path.realpath(gmx_resolved),
        "n_sequences": len(results),
        "samples_per_sequence": samples,
        "nproc": int(nproc),
        "selection": selection,
        "F_nondegeneracy": f_nondegeneracy,
        "sequence_results": [results[key] for key in sorted(results)],
    }
    report["result_digest"] = A.canonical_digest(
        {
            key: value
            for key, value in report.items()
            if key not in {"nproc", "gmx_executable"}
        }
    )
    payload = _canonical_bytes(report)
    output = Path(output_path)
    _atomic_write_new(output, payload)
    _atomic_write_new(
        output.with_suffix(output.suffix + ".sha256"),
        f"{hashlib.sha256(payload).hexdigest()}  {output.name}\n".encode("ascii"),
    )
    reread = json.loads(output.read_text(encoding="utf-8"))
    if reread != report:
        raise NullContractError("null_report_write_read_mismatch")
    return report


def _parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser()
    parser.add_argument("--contract", required=True)
    parser.add_argument("--forcefield", required=True)
    parser.add_argument("--rev5-report", required=True)
    parser.add_argument("--panel-root", required=True)
    parser.add_argument("--gmx", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--nproc", type=int, default=8)
    parser.add_argument(
        "--smoke-samples",
        type=int,
        help="Run a non-selecting smoke. Omit for the frozen 1000/sequence gate.",
    )
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _parser().parse_args(argv)
    report = run_null(
        contract_path=args.contract,
        forcefield_path=args.forcefield,
        rev5_report_path=args.rev5_report,
        panel_root=args.panel_root,
        gmx_bin=args.gmx,
        output_path=args.output,
        nproc=args.nproc,
        smoke_samples=args.smoke_samples,
    )
    print(
        json.dumps(
            {
                "status": report["status"],
                "mode": report["mode"],
                "n_sequences": report["n_sequences"],
                "samples_per_sequence": report["samples_per_sequence"],
                "selection": report["selection"],
                "result_digest": report["result_digest"],
            },
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

# ---- Provenance note (appended by the renderer, not executed) ----------------------------------
# This file was rendered mechanically by first_paper_b3_null_render_v0_1.py from the sealed original
#   analysis/morphology/scripts/association_null.py
#   sha256 c423988a9004cb02429bd53805cf837b06979f61ca21982a3e838c7b671acfd0
# with 9 explicit edits in total; the anchor text of each edit occurs exactly once in the original.
# Not one byte of the sealed original was changed. The changes amount to three things:
#   (1) the replicate set and the number of sequences are now read from the contract;
#   (2) the run directory name now preferentially takes physical_dir from the row, falling back to the sealed run-id basename when the key is missing;
#   (3) the three numeric coercions of dt_ps / ncopies / bpm check the type first: when the key exists but the value is None,
#       the default of dict.get does not take effect, and the original would raise TypeError rather than NullContractError.
# The number of molecules (n_molecules) was already read from the contract in the original; it was not touched this time.
# Back-substitution with the identity profile proves that the bytes outside the anchors are identical to the original byte for byte.
