#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Authoritative Martini bead-type registry for pairing production.

The registry is deliberately fail-hard.  Martini types come from the ordered
``[ atoms ]`` rows in ``PEP_A.itp`` and must agree, ordinal by ordinal, with
the atom-name and textual type-name arrays embedded in the TPR.  GRO atom
names are validation data only; they are never used as a force-field type
fallback.

The panel entry point writes a self-contained directory:

    panel_registry_manifest.json
    assets/<run-tag>.registry.json

The directory is staged and renamed only after all twelve runs pass.  An
existing output is never overwritten.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
from typing import Any, Callable, Iterable, Mapping, Sequence


SCHEMA_VERSION = "pairing-registry-v1"
ASSET_SCHEMA_VERSION = "pairing-registry-asset-v1"
PANEL_SCHEMA_VERSION = "pair07A-type-registry-v1"
MOLECULE_NAME = "PEP_A"
N_COPIES = 1200
PANEL_MANIFEST_NAME = "panel_registry_manifest.json"

_HEX64_RE = re.compile(r"^[0-9a-f]{64}$")
_SECTION_RE = re.compile(r"^\s*\[\s*([^\]]+?)\s*\]\s*$")
_RUN_RE = re.compile(
    r"^(?:.*/)?cg_([A-Za-z0-9]+)_martini(?:\d+)_path_s([123])$"
)


class RegistryContractError(ValueError):
    """A production registry input violates the frozen contract."""


def _error(code: str, detail: str = "") -> RegistryContractError:
    return RegistryContractError(code + (f": {detail}" if detail else ""))


def canonical_json(value: Any) -> bytes:
    """Canonical UTF-8 JSON used by every registry digest."""
    try:
        text = json.dumps(
            value,
            sort_keys=True,
            separators=(",", ":"),
            ensure_ascii=False,
            allow_nan=False,
        )
    except (TypeError, ValueError) as exc:
        raise _error("non_canonical_json_value", str(exc)) from exc
    return text.encode("utf-8")


def canonical_digest(value: Any) -> str:
    return hashlib.sha256(canonical_json(value)).hexdigest()


def _is_hex64(value: Any) -> bool:
    return isinstance(value, str) and _HEX64_RE.fullmatch(value) is not None


def full_sha256(path: os.PathLike[str] | str, chunk_size: int = 8 << 20) -> str:
    """Full SHA-256, rejecting a file that changes while it is read."""
    p = os.fspath(path)
    try:
        before = os.stat(p)
    except OSError as exc:
        raise _error("required_file_unreadable", f"{p}: {exc}") from exc
    if not os.path.isfile(p):
        raise _error("required_path_not_regular_file", p)
    h = hashlib.sha256()
    try:
        with open(p, "rb") as handle:
            for block in iter(lambda: handle.read(chunk_size), b""):
                h.update(block)
    except OSError as exc:
        raise _error("required_file_unreadable", f"{p}: {exc}") from exc
    after = os.stat(p)
    identity_before = (
        before.st_dev,
        before.st_ino,
        before.st_size,
        before.st_mtime_ns,
    )
    identity_after = (
        after.st_dev,
        after.st_ino,
        after.st_size,
        after.st_mtime_ns,
    )
    if identity_before != identity_after:
        raise _error("file_changed_while_hashing", p)
    return h.hexdigest()


def _read_text(path: os.PathLike[str] | str) -> str:
    try:
        with open(path, "r", encoding="utf-8", errors="strict") as handle:
            return handle.read()
    except (OSError, UnicodeError) as exc:
        raise _error("text_file_unreadable", f"{path}: {exc}") from exc


def _without_semicolon_comment(line: str) -> str:
    return line.split(";", 1)[0].strip()


def _section_blocks(text: str) -> dict[str, list[list[tuple[int, str]]]]:
    """Return every section occurrence, preserving line numbers and raw rows."""
    sections: dict[str, list[list[tuple[int, str]]]] = {}
    current: list[tuple[int, str]] | None = None
    for lineno, raw in enumerate(text.splitlines(), 1):
        clean = _without_semicolon_comment(raw)
        match = _SECTION_RE.match(clean)
        if match:
            name = re.sub(r"\s+", "", match.group(1)).lower()
            current = []
            sections.setdefault(name, []).append(current)
        elif current is not None:
            current.append((lineno, clean))
    return sections


def parse_itp_text(
    text: str, molecule_name: str = MOLECULE_NAME
) -> dict[str, Any]:
    """Parse the authoritative ordered ``PEP_A.itp`` atom template."""
    sections = _section_blocks(text)
    molecule_sections = sections.get("moleculetype", [])
    atom_sections = sections.get("atoms", [])
    if len(molecule_sections) != 1:
        raise _error(
            "itp_moleculetype_section_count", f"expected=1 actual={len(molecule_sections)}"
        )
    if len(atom_sections) != 1:
        raise _error(
            "itp_atoms_section_count", f"expected=1 actual={len(atom_sections)}"
        )

    molecule_rows: list[list[str]] = []
    for lineno, row in molecule_sections[0]:
        if not row:
            continue
        if row.startswith("#"):
            raise _error("itp_preprocessor_in_moleculetype", f"line={lineno}")
        molecule_rows.append(row.split())
    if len(molecule_rows) != 1 or not molecule_rows[0]:
        raise _error("itp_moleculetype_row_count", f"actual={len(molecule_rows)}")
    if molecule_rows[0][0] != molecule_name:
        raise _error(
            "itp_molecule_name_mismatch",
            f"expected={molecule_name!r} actual={molecule_rows[0][0]!r}",
        )

    template: list[dict[str, Any]] = []
    for lineno, row in atom_sections[0]:
        if not row:
            continue
        if row.startswith("#"):
            raise _error("itp_preprocessor_in_atoms", f"line={lineno}")
        fields = row.split()
        if len(fields) < 7:
            raise _error(
                "itp_atoms_row_too_short", f"line={lineno} fields={len(fields)}"
            )
        try:
            atom_index = int(fields[0])
            residue_index = int(fields[2])
            charge_group = int(fields[5])
            charge = float(fields[6])
        except ValueError as exc:
            raise _error("itp_atoms_row_invalid_numeric", f"line={lineno}") from exc
        if atom_index != len(template) + 1:
            raise _error(
                "itp_atom_indices_not_contiguous",
                f"line={lineno} expected={len(template) + 1} actual={atom_index}",
            )
        if residue_index <= 0 or charge_group <= 0 or not math.isfinite(charge):
            raise _error("itp_atoms_row_invalid_numeric", f"line={lineno}")
        martini_type = fields[1]
        residue_name = fields[3]
        atom_name = fields[4]
        if not martini_type or not residue_name or not atom_name:
            raise _error("itp_atoms_row_empty_text", f"line={lineno}")
        template.append(
            {
                "bead_ordinal": len(template),
                "itp_atom_index": atom_index,
                "atom_name": atom_name,
                "martini_type": martini_type,
                "residue_index": residue_index,
                "residue_name": residue_name,
            }
        )
    if not template:
        raise _error("itp_atoms_empty")
    return {
        "molecule_name": molecule_name,
        "bpm": len(template),
        "template": template,
    }


def parse_itp(
    path: os.PathLike[str] | str, molecule_name: str = MOLECULE_NAME
) -> dict[str, Any]:
    return parse_itp_text(_read_text(path), molecule_name=molecule_name)


# Friendly explicit alias for callers.
parse_pep_itp = parse_itp


def parse_topology_text(
    text: str,
    molecule_name: str = MOLECULE_NAME,
    expected_ncopies: int = N_COPIES,
) -> dict[str, Any]:
    """Validate the textual include and the exact ``[ molecules ]`` row."""
    if isinstance(expected_ncopies, bool) or not isinstance(expected_ncopies, int):
        raise _error("expected_ncopies_not_integer")
    if expected_ncopies <= 0:
        raise _error("expected_ncopies_nonpositive")

    includes: list[dict[str, str]] = []
    for lineno, raw in enumerate(text.splitlines(), 1):
        clean = _without_semicolon_comment(raw)
        match = re.match(
            r'^\s*#\s*include\s*(?P<open>["<])(?P<path>[^">]+)(?P<close>[">])\s*$',
            clean,
        )
        if not match:
            continue
        opening, closing = match.group("open"), match.group("close")
        if (opening, closing) not in (('"', '"'), ("<", ">")):
            raise _error("topology_malformed_include", f"line={lineno}")
        includes.append(
            {
                "path": match.group("path").strip(),
                "delimiter": opening,
                "line": str(lineno),
            }
        )
    peptide_includes = [
        item for item in includes if os.path.basename(item["path"]) == f"{molecule_name}.itp"
    ]
    if len(peptide_includes) != 1:
        raise _error(
            "topology_peptide_include_count",
            f"expected=1 actual={len(peptide_includes)}",
        )
    if peptide_includes[0]["delimiter"] != '"':
        raise _error(
            "topology_peptide_include_not_locally_resolvable",
            peptide_includes[0]["path"],
        )

    sections = _section_blocks(text)
    molecule_sections = sections.get("molecules", [])
    if len(molecule_sections) != 1:
        raise _error(
            "topology_molecules_section_count",
            f"expected=1 actual={len(molecule_sections)}",
        )
    rows: list[dict[str, Any]] = []
    for lineno, row in molecule_sections[0]:
        if not row:
            continue
        if row.startswith("#"):
            raise _error("topology_preprocessor_in_molecules", f"line={lineno}")
        fields = row.split()
        if len(fields) != 2:
            raise _error(
                "topology_molecules_row_invalid", f"line={lineno} fields={len(fields)}"
            )
        try:
            count = int(fields[1])
        except ValueError as exc:
            raise _error("topology_molecule_count_not_integer", f"line={lineno}") from exc
        if count < 0:
            raise _error("topology_molecule_count_negative", f"line={lineno}")
        rows.append({"name": fields[0], "count": count, "line": lineno})
    peptide_rows = [row for row in rows if row["name"] == molecule_name]
    if len(peptide_rows) != 1:
        raise _error(
            "topology_peptide_molecule_row_count",
            f"expected=1 actual={len(peptide_rows)}",
        )
    if peptide_rows[0]["count"] != expected_ncopies:
        raise _error(
            "topology_peptide_count_mismatch",
            f"expected={expected_ncopies} actual={peptide_rows[0]['count']}",
        )
    if not rows or rows[0]["name"] != molecule_name:
        raise _error("topology_peptide_not_first_molecule")
    return {
        "include_path": peptide_includes[0]["path"],
        "molecule_rows": rows,
        "n_molecules": expected_ncopies,
    }


def parse_topology(
    path: os.PathLike[str] | str,
    molecule_name: str = MOLECULE_NAME,
    expected_ncopies: int = N_COPIES,
) -> dict[str, Any]:
    return parse_topology_text(
        _read_text(path),
        molecule_name=molecule_name,
        expected_ncopies=expected_ncopies,
    )


def _indexed_values(
    pairs: Iterable[tuple[int, Any]], label: str
) -> list[Any]:
    values: dict[int, Any] = {}
    for index, value in pairs:
        if index in values:
            raise _error(f"tpr_duplicate_{label}_index", str(index))
        values[index] = value
    if not values:
        raise _error(f"tpr_{label}_empty")
    expected = list(range(len(values)))
    actual = sorted(values)
    if actual != expected:
        raise _error(
            f"tpr_{label}_indices_not_contiguous",
            f"expected={expected[:5]}..{expected[-1]} actual={actual[:5]}..{actual[-1]}",
        )
    return [values[index] for index in expected]


def _moltype_blocks(text: str) -> list[tuple[int, str]]:
    lines = text.splitlines()
    starts: list[tuple[int, int, int]] = []
    pattern = re.compile(r"^(?P<indent>\s*)moltype\s*\(\s*(\d+)\s*\)\s*:\s*$")
    for index, line in enumerate(lines):
        match = pattern.match(line)
        if match:
            starts.append((index, len(match.group("indent")), int(match.group(2))))
    blocks: list[tuple[int, str]] = []
    for pos, (start, indent, moltype_index) in enumerate(starts):
        end = len(lines)
        for next_start, next_indent, _ in starts[pos + 1 :]:
            if next_indent <= indent:
                end = next_start
                break
        blocks.append((moltype_index, "\n".join(lines[start:end])))
    return blocks


def _parse_dump_molblocks(
    text: str, molecule_name: str, expected_ncopies: int
) -> dict[str, int]:
    """Read topology/molblock entries and require PEP_A to be block zero."""
    lines = text.splitlines()
    starts: list[tuple[int, int, int]] = []
    pattern = re.compile(r"^(?P<indent>\s*)molblock\s*\(\s*(\d+)\s*\)\s*:\s*$")
    for index, line in enumerate(lines):
        match = pattern.match(line)
        if match:
            starts.append((index, len(match.group("indent")), int(match.group(2))))
    peptide: list[dict[str, int]] = []
    for pos, (start, indent, block_index) in enumerate(starts):
        end = len(lines)
        for next_start, next_indent, _ in starts[pos + 1 :]:
            if next_indent <= indent:
                end = next_start
                break
        block = "\n".join(lines[start:end])
        moltype_match = re.search(
            r'^\s*moltype\s*=\s*(\d+)\s+"([^"]+)"\s*$',
            block,
            flags=re.MULTILINE,
        )
        count_match = re.search(
            r"^\s*#molecules\s*=\s*(\d+)\s*$", block, flags=re.MULTILINE
        )
        if moltype_match and moltype_match.group(2) == molecule_name:
            if count_match is None:
                raise _error("tpr_peptide_molblock_missing_count")
            peptide.append(
                {
                    "molblock_index": block_index,
                    "moltype_index": int(moltype_match.group(1)),
                    "count": int(count_match.group(1)),
                }
            )
    if len(peptide) != 1:
        raise _error(
            "tpr_peptide_molblock_count", f"expected=1 actual={len(peptide)}"
        )
    result = peptide[0]
    if result["molblock_index"] != 0:
        raise _error(
            "tpr_peptide_not_first_molblock", str(result["molblock_index"])
        )
    if result["count"] != expected_ncopies:
        raise _error(
            "tpr_peptide_count_mismatch",
            f"expected={expected_ncopies} actual={result['count']}",
        )
    return result


def parse_tpr_dump_text(
    text: str,
    molecule_name: str = MOLECULE_NAME,
    expected_ncopies: int = N_COPIES,
) -> dict[str, Any]:
    """Parse the three aligned PEP_A arrays emitted by ``gmx dump``."""
    if not isinstance(text, str) or not text.strip():
        raise _error("tpr_dump_empty")
    molblock = _parse_dump_molblocks(text, molecule_name, expected_ncopies)

    candidates: list[tuple[int, str]] = []
    for moltype_index, block in _moltype_blocks(text):
        names = re.findall(r'^\s*name\s*=\s*"([^"]+)"\s*$', block, re.MULTILINE)
        if names and names[0] == molecule_name:
            candidates.append((moltype_index, block))
    if len(candidates) != 1:
        raise _error(
            "tpr_peptide_moltype_count", f"expected=1 actual={len(candidates)}"
        )
    moltype_index, block = candidates[0]
    if moltype_index != molblock["moltype_index"]:
        raise _error(
            "tpr_molblock_moltype_index_mismatch",
            f"molblock={molblock['moltype_index']} definition={moltype_index}",
        )

    atom_headers = [
        int(value)
        for value in re.findall(r"^\s*atom\s*\(\s*(\d+)\s*\)\s*:\s*$", block, re.MULTILINE)
    ]
    type_headers = [
        int(value)
        for value in re.findall(r"^\s*type\s*\(\s*(\d+)\s*\)\s*:\s*$", block, re.MULTILINE)
    ]
    if len(atom_headers) != 2:
        raise _error(
            "tpr_atom_array_header_count", f"expected=2 actual={len(atom_headers)}"
        )
    if len(type_headers) != 1:
        raise _error(
            "tpr_type_array_header_count", f"expected=1 actual={len(type_headers)}"
        )

    numeric_pairs: list[tuple[int, tuple[int, int]]] = []
    atom_name_pairs: list[tuple[int, str]] = []
    type_name_pairs: list[tuple[int, tuple[str, str | None]]] = []
    numeric_re = re.compile(
        r"^\s*atom\[\s*(\d+)\s*\]\s*=\s*\{\s*"
        r"type\s*=\s*(-?\d+)\s*,\s*typeB\s*=\s*(-?\d+)\b"
    )
    atom_name_re = re.compile(
        r'^\s*atom\[\s*(\d+)\s*\]\s*=\s*\{\s*name\s*=\s*"([^"]+)"'
    )
    type_name_re = re.compile(
        r'^\s*type\[\s*(\d+)\s*\]\s*=\s*\{\s*name\s*=\s*"([^"]+)"'
        r'(?:\s*,\s*nameB\s*=\s*"([^"]+)")?'
    )
    for line in block.splitlines():
        numeric_match = numeric_re.match(line)
        if numeric_match:
            numeric_pairs.append(
                (
                    int(numeric_match.group(1)),
                    (int(numeric_match.group(2)), int(numeric_match.group(3))),
                )
            )
            continue
        atom_name_match = atom_name_re.match(line)
        if atom_name_match:
            atom_name_pairs.append(
                (int(atom_name_match.group(1)), atom_name_match.group(2))
            )
            continue
        type_name_match = type_name_re.match(line)
        if type_name_match:
            type_name_pairs.append(
                (
                    int(type_name_match.group(1)),
                    (type_name_match.group(2), type_name_match.group(3)),
                )
            )

    numeric_types = _indexed_values(numeric_pairs, "numeric_atom")
    atom_names = _indexed_values(atom_name_pairs, "atom_name")
    type_names_ab = _indexed_values(type_name_pairs, "type_name")
    n_atoms = len(numeric_types)
    if len(atom_names) != n_atoms or len(type_names_ab) != n_atoms:
        raise _error(
            "tpr_array_length_mismatch",
            f"numeric={n_atoms} names={len(atom_names)} types={len(type_names_ab)}",
        )
    if atom_headers != [n_atoms, n_atoms] or type_headers != [n_atoms]:
        raise _error(
            "tpr_array_header_length_mismatch",
            f"atom_headers={atom_headers} type_headers={type_headers} actual={n_atoms}",
        )
    for ordinal, (type_a, type_b) in enumerate(numeric_types):
        if type_a < 0 or type_b < 0:
            raise _error("tpr_negative_numeric_type", f"ordinal={ordinal}")
        if type_a != type_b:
            raise _error(
                "tpr_alchemical_numeric_type_not_supported",
                f"ordinal={ordinal} type={type_a} typeB={type_b}",
            )
    type_names: list[str] = []
    for ordinal, (name_a, name_b) in enumerate(type_names_ab):
        if name_b is not None and name_a != name_b:
            raise _error(
                "tpr_alchemical_textual_type_not_supported",
                f"ordinal={ordinal} name={name_a!r} nameB={name_b!r}",
            )
        type_names.append(name_a)
    template = [
        {
            "bead_ordinal": ordinal,
            "atom_name": atom_names[ordinal],
            "martini_type": type_names[ordinal],
            "numeric_type_index": numeric_types[ordinal][0],
        }
        for ordinal in range(n_atoms)
    ]
    return {
        "molecule_name": molecule_name,
        "n_molecules": molblock["count"],
        "molblock_index": molblock["molblock_index"],
        "moltype_index": moltype_index,
        "bpm": n_atoms,
        "template": template,
    }


# Common caller spelling.
parse_gmx_dump = parse_tpr_dump_text


def _canonical_name_type_template(parsed: Mapping[str, Any]) -> list[dict[str, Any]]:
    return [
        {
            "bead_ordinal": int(row["bead_ordinal"]),
            "atom_name": str(row["atom_name"]),
            "martini_type": str(row["martini_type"]),
        }
        for row in parsed["template"]
    ]


def verify_template_identity(
    itp: Mapping[str, Any],
    tpr: Mapping[str, Any],
    source_label: str = "md.tpr",
) -> list[dict[str, Any]]:
    """Require exact name/type equality at every bead ordinal."""
    left = _canonical_name_type_template(itp)
    right = _canonical_name_type_template(tpr)
    if len(left) != len(right):
        raise _error(
            "itp_tpr_bpm_mismatch",
            f"source={source_label} itp={len(left)} tpr={len(right)}",
        )
    for ordinal, (itp_row, tpr_row) in enumerate(zip(left, right)):
        if itp_row != tpr_row:
            raise _error(
                "itp_tpr_template_mismatch",
                f"source={source_label} ordinal={ordinal} "
                f"itp=({itp_row['atom_name']},{itp_row['martini_type']}) "
                f"tpr=({tpr_row['atom_name']},{tpr_row['martini_type']})",
            )
    return left


def parse_ndx_text(text: str, group_name: str = "Solute") -> list[int]:
    groups: dict[str, list[int]] = {}
    current: str | None = None
    for lineno, raw in enumerate(text.splitlines(), 1):
        row = _without_semicolon_comment(raw)
        if not row:
            continue
        header = _SECTION_RE.match(row)
        if header:
            name = header.group(1).strip()
            if name in groups:
                raise _error("ndx_duplicate_group", name)
            groups[name] = []
            current = name
            continue
        if current is None:
            raise _error("ndx_data_before_group", f"line={lineno}")
        try:
            one_based = [int(value) for value in row.split()]
        except ValueError as exc:
            raise _error("ndx_noninteger_index", f"line={lineno}") from exc
        if any(value <= 0 for value in one_based):
            raise _error("ndx_nonpositive_index", f"line={lineno}")
        groups[current].extend(value - 1 for value in one_based)
    if group_name not in groups:
        raise _error("ndx_solute_group_missing", group_name)
    return groups[group_name]


def parse_ndx(path: os.PathLike[str] | str, group_name: str = "Solute") -> list[int]:
    return parse_ndx_text(_read_text(path), group_name=group_name)


def parse_gro_text(text: str) -> dict[str, Any]:
    """Parse fixed-width GRO records without assigning force-field types."""
    lines = text.splitlines()
    if len(lines) < 3:
        raise _error("gro_too_short")
    try:
        n_atoms = int(lines[1].strip())
    except ValueError as exc:
        raise _error("gro_atom_count_not_integer") from exc
    if n_atoms <= 0:
        raise _error("gro_atom_count_nonpositive")
    if len(lines) != n_atoms + 3:
        raise _error(
            "gro_line_count_mismatch",
            f"declared={n_atoms} atom_lines={max(0, len(lines) - 3)}",
        )
    atoms: list[dict[str, Any]] = []
    for index, line in enumerate(lines[2 : 2 + n_atoms]):
        if len(line) < 44:
            raise _error("gro_atom_line_too_short", f"atom_index={index}")
        try:
            residue_number = int(line[0:5])
            atom_number = int(line[15:20])
            xyz = [float(line[20:28]), float(line[28:36]), float(line[36:44])]
        except ValueError as exc:
            raise _error("gro_atom_line_invalid", f"atom_index={index}") from exc
        if not all(math.isfinite(value) for value in xyz):
            raise _error("gro_nonfinite_coordinate", f"atom_index={index}")
        expected_serial = (index + 1) % 100000
        if atom_number != expected_serial:
            raise _error(
                "gro_atom_serial_order_mismatch",
                f"atom_index={index} expected={expected_serial} actual={atom_number}",
            )
        residue_name = line[5:10].strip()
        atom_name = line[10:15].strip()
        if not residue_name or not atom_name:
            raise _error("gro_empty_atom_or_residue_name", f"atom_index={index}")
        atoms.append(
            {
                "atom_index": index,
                "atom_serial": atom_number,
                "residue_number": residue_number,
                "residue_name": residue_name,
                "atom_name": atom_name,
            }
        )
    try:
        box = [float(value) for value in lines[-1].split()]
    except ValueError as exc:
        raise _error("gro_box_invalid") from exc
    if len(box) not in (3, 9) or not all(math.isfinite(v) and v > 0 for v in box[:3]):
        raise _error("gro_box_invalid")
    return {"n_atoms": n_atoms, "atoms": atoms}


def parse_gro(path: os.PathLike[str] | str) -> dict[str, Any]:
    return parse_gro_text(_read_text(path))


def verify_gro_ndx_order(
    gro: Mapping[str, Any],
    solute_indices: Sequence[int],
    itp: Mapping[str, Any],
    expected_ncopies: int = N_COPIES,
) -> dict[str, int]:
    """Validate all molecule blocks and the exact 0..N-1 Solute index."""
    template = list(itp["template"])
    bpm = len(template)
    expected_n_solute = expected_ncopies * bpm
    expected_indices = list(range(expected_n_solute))
    actual_indices = list(solute_indices)
    if actual_indices != expected_indices:
        mismatch = next(
            (
                i
                for i, (actual, expected) in enumerate(
                    zip(actual_indices, expected_indices)
                )
                if actual != expected
            ),
            min(len(actual_indices), len(expected_indices)),
        )
        raise _error(
            "ndx_solute_not_exact_contiguous_zero_based",
            f"length={len(actual_indices)} expected_length={expected_n_solute} "
            f"first_mismatch={mismatch}",
        )
    atoms = list(gro["atoms"])
    if len(atoms) < expected_n_solute:
        raise _error(
            "gro_too_few_atoms_for_solute",
            f"gro={len(atoms)} solute={expected_n_solute}",
        )
    expected_names = [str(row["atom_name"]) for row in template]
    expected_residues = [str(row["residue_name"]) for row in template]
    for molecule_id in range(expected_ncopies):
        start = molecule_id * bpm
        block = atoms[start : start + bpm]
        names = [str(row["atom_name"]) for row in block]
        residues = [str(row["residue_name"]) for row in block]
        if names != expected_names:
            ordinal = next(
                i for i, (actual, expected) in enumerate(zip(names, expected_names))
                if actual != expected
            )
            raise _error(
                "gro_molecule_atom_name_order_mismatch",
                f"molecule_id={molecule_id} ordinal={ordinal} "
                f"expected={expected_names[ordinal]!r} actual={names[ordinal]!r}",
            )
        if residues != expected_residues:
            ordinal = next(
                i
                for i, (actual, expected) in enumerate(
                    zip(residues, expected_residues)
                )
                if actual != expected
            )
            raise _error(
                "gro_molecule_residue_name_order_mismatch",
                f"molecule_id={molecule_id} ordinal={ordinal} "
                f"expected={expected_residues[ordinal]!r} actual={residues[ordinal]!r}",
            )
    return {
        "bpm": bpm,
        "n_molecules": expected_ncopies,
        "n_solute_beads": expected_n_solute,
    }


def _discover_dump_path(tpr_path: str) -> str | None:
    stem, _ = os.path.splitext(tpr_path)
    candidates = (
        tpr_path + ".dump",
        tpr_path + ".dump.txt",
        stem + ".dump.txt",
        stem + "_dump.txt",
    )
    existing = [path for path in candidates if os.path.isfile(path)]
    if len(existing) > 1:
        raise _error("ambiguous_pre_generated_tpr_dump", repr(existing))
    return existing[0] if existing else None


def _coerce_dump_text(value: Any, label: str) -> str:
    if isinstance(value, bytes):
        try:
            value = value.decode("utf-8", errors="strict")
        except UnicodeError as exc:
            raise _error("tpr_dump_not_utf8", label) from exc
    if not isinstance(value, str) or not value.strip():
        raise _error("tpr_dump_empty", label)
    return value


def _obtain_tpr_dump(
    tpr_path: str,
    *,
    dump_text: str | bytes | None = None,
    dump_path: os.PathLike[str] | str | None = None,
    gmx_bin: os.PathLike[str] | str | None = None,
    dump_generator: Callable[[str], str | bytes] | None = None,
) -> tuple[str, dict[str, Any]]:
    if dump_text is not None and dump_path is not None:
        raise _error("multiple_tpr_dump_sources", os.path.basename(tpr_path))
    source_kind: str
    source_name: str | None = None
    if dump_text is not None:
        text = _coerce_dump_text(dump_text, tpr_path)
        source_kind = "provided_text"
    else:
        selected_path = os.fspath(dump_path) if dump_path is not None else None
        if selected_path is None:
            selected_path = _discover_dump_path(tpr_path)
        if selected_path is not None:
            text = _read_text(selected_path)
            source_kind = "pre_generated_file"
            source_name = os.path.basename(selected_path)
        elif dump_generator is not None:
            try:
                generated = dump_generator(tpr_path)
            except Exception as exc:
                raise _error(
                    "tpr_dump_generator_failed",
                    f"{os.path.basename(tpr_path)}: {exc}",
                ) from exc
            text = _coerce_dump_text(generated, tpr_path)
            source_kind = "callable_generator"
        elif gmx_bin is not None:
            command = [os.fspath(gmx_bin), "dump", "-s", os.path.abspath(tpr_path)]
            try:
                result = subprocess.run(
                    command,
                    cwd=os.path.dirname(os.path.abspath(tpr_path)),
                    check=False,
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                    encoding="utf-8",
                    errors="strict",
                )
            except (OSError, UnicodeError) as exc:
                raise _error(
                    "gmx_dump_execution_failed",
                    f"{os.path.basename(tpr_path)}: {exc}",
                ) from exc
            if result.returncode != 0:
                tail = result.stderr.strip().splitlines()[-1:] or ["no stderr"]
                raise _error(
                    "gmx_dump_nonzero",
                    f"{os.path.basename(tpr_path)} rc={result.returncode} "
                    f"stderr_tail={tail[0]!r}",
                )
            text = _coerce_dump_text(result.stdout, tpr_path)
            source_kind = "gmx_subprocess"
            source_name = os.path.basename(os.fspath(gmx_bin))
        else:
            raise _error("tpr_dump_source_required", os.path.basename(tpr_path))
    provenance: dict[str, Any] = {
        "source_kind": source_kind,
        "dump_sha256": hashlib.sha256(text.encode("utf-8")).hexdigest(),
    }
    if source_name is not None:
        provenance["source_name"] = source_name
    return text, provenance


def _required_run_paths(run_dir: str) -> dict[str, str]:
    return {
        "PEP_A.itp": os.path.join(run_dir, "PEP_A.itp"),
        "topol.top": os.path.join(run_dir, "topol.top"),
        "md.tpr": os.path.join(run_dir, "md.tpr"),
        "md.gro": os.path.join(run_dir, "md.gro"),
        "index.ndx": os.path.join(run_dir, "index.ndx"),
    }


def _expanded_rows(
    run_id: str,
    template: Sequence[Mapping[str, Any]],
    n_molecules: int,
    topology_source_digest: str,
) -> list[dict[str, Any]]:
    bpm = len(template)
    rows: list[dict[str, Any]] = []
    for molecule_id in range(n_molecules):
        for ordinal, bead in enumerate(template):
            global_index = molecule_id * bpm + ordinal
            martini_type = str(bead["martini_type"])
            if not martini_type:
                raise _error("empty_martini_type", f"ordinal={ordinal}")
            rows.append(
                {
                    "run": run_id,
                    "bead_global_idx": global_index,
                    "molecule_id": molecule_id,
                    "bead_ordinal": ordinal,
                    "atom_index": global_index,
                    "bead_name": str(bead["atom_name"]),
                    "martini_type": martini_type,
                    "topology_source_digest": topology_source_digest,
                }
            )
    return rows


def registry_columns(
    rows_or_result: Sequence[Mapping[str, Any]] | Mapping[str, Any]
) -> dict[str, list[Any]]:
    """Return a column-oriented static table without requiring PyArrow."""
    if isinstance(rows_or_result, Mapping):
        rows = list(rows_or_result["registry_rows"])
    else:
        rows = list(rows_or_result)
    keys = (
        "run",
        "bead_global_idx",
        "molecule_id",
        "bead_ordinal",
        "atom_index",
        "bead_name",
        "martini_type",
        "topology_source_digest",
        "run_registry_digest",
    )
    return {key: [row[key] for row in rows] for key in keys}


def registry_table(
    rows_or_result: Sequence[Mapping[str, Any]] | Mapping[str, Any]
) -> Any:
    """Build a PyArrow table lazily when the production asset layer needs one."""
    try:
        import pyarrow as pa
    except ImportError as exc:
        raise _error("pyarrow_required_for_registry_table") from exc
    columns = registry_columns(rows_or_result)
    required_columns = {
        key: columns[key]
        for key in (
            "run",
            "bead_global_idx",
            "molecule_id",
            "bead_ordinal",
            "atom_index",
            "bead_name",
            "martini_type",
        )
    }
    table = pa.table(required_columns)
    digest_values = set(columns["run_registry_digest"])
    topology_values = set(columns["topology_source_digest"])
    if len(digest_values) != 1 or len(topology_values) != 1:
        raise _error("registry_table_mixed_provenance")
    metadata = {
        b"run_registry_digest": next(iter(digest_values)).encode("ascii"),
        b"topology_source_sha": next(iter(topology_values)).encode("ascii"),
    }
    return table.replace_schema_metadata(metadata)


def build_authoritative_registry(
    run_dir: os.PathLike[str] | str,
    *,
    run_id: str | None = None,
    md_dump_text: str | bytes | None = None,
    md_dump_path: os.PathLike[str] | str | None = None,
    md_600_dump_text: str | bytes | None = None,
    md_600_dump_path: os.PathLike[str] | str | None = None,
    gmx_bin: os.PathLike[str] | str | None = None,
    dump_generator: Callable[[str], str | bytes] | None = None,
    require_long_tpr: bool = False,
    expected_ncopies: int = N_COPIES,
) -> dict[str, Any]:
    """Build and fully validate one run's authoritative static registry."""
    if isinstance(expected_ncopies, bool) or not isinstance(expected_ncopies, int):
        raise _error("expected_ncopies_not_integer")
    if expected_ncopies <= 0:
        raise _error("expected_ncopies_nonpositive")
    directory = os.path.abspath(os.fspath(run_dir))
    if not os.path.isdir(directory):
        raise _error("run_dir_missing", directory)
    canonical_run = run_id if run_id is not None else os.path.basename(directory)
    if not isinstance(canonical_run, str) or not canonical_run:
        raise _error("run_id_empty")

    paths = _required_run_paths(directory)
    long_path = os.path.join(directory, "md_600.tpr")
    long_exists = os.path.isfile(long_path)
    if require_long_tpr and not long_exists:
        raise _error("required_md_600_tpr_missing", canonical_run)
    if not long_exists and (
        md_600_dump_text is not None or md_600_dump_path is not None
    ):
        raise _error("long_dump_without_md_600_tpr", canonical_run)
    for label, path in paths.items():
        if not os.path.isfile(path):
            raise _error("required_run_file_missing", f"{canonical_run}/{label}")
    if long_exists:
        paths["md_600.tpr"] = long_path

    initial_hashes = {label: full_sha256(path) for label, path in paths.items()}

    itp = parse_itp(paths["PEP_A.itp"])
    topology = parse_topology(
        paths["topol.top"], expected_ncopies=expected_ncopies
    )
    included = os.path.realpath(
        os.path.join(os.path.dirname(paths["topol.top"]), topology["include_path"])
    )
    if included != os.path.realpath(paths["PEP_A.itp"]):
        raise _error(
            "topology_include_does_not_resolve_to_bound_itp",
            topology["include_path"],
        )

    md_text, md_dump_provenance = _obtain_tpr_dump(
        paths["md.tpr"],
        dump_text=md_dump_text,
        dump_path=md_dump_path,
        gmx_bin=gmx_bin,
        dump_generator=dump_generator,
    )
    md_tpr = parse_tpr_dump_text(md_text, expected_ncopies=expected_ncopies)
    canonical_template = verify_template_identity(itp, md_tpr, "md.tpr")

    tpr_records: dict[str, Any] = {
        "md.tpr": {
            **md_dump_provenance,
            "molblock_index": md_tpr["molblock_index"],
            "moltype_index": md_tpr["moltype_index"],
            "template_digest": canonical_digest(canonical_template),
        }
    }
    if long_exists:
        long_text, long_dump_provenance = _obtain_tpr_dump(
            long_path,
            dump_text=md_600_dump_text,
            dump_path=md_600_dump_path,
            gmx_bin=gmx_bin,
            dump_generator=dump_generator,
        )
        long_tpr = parse_tpr_dump_text(
            long_text, expected_ncopies=expected_ncopies
        )
        long_template = verify_template_identity(itp, long_tpr, "md_600.tpr")
        if long_template != canonical_template:
            # Kept as a separate backstop even though both were compared to ITP.
            raise _error("md_and_md_600_registry_mismatch")
        tpr_records["md_600.tpr"] = {
            **long_dump_provenance,
            "molblock_index": long_tpr["molblock_index"],
            "moltype_index": long_tpr["moltype_index"],
            "template_digest": canonical_digest(long_template),
        }

    gro = parse_gro(paths["md.gro"])
    solute_indices = parse_ndx(paths["index.ndx"])
    dimensions = verify_gro_ndx_order(
        gro, solute_indices, itp, expected_ncopies=expected_ncopies
    )

    final_hashes = {label: full_sha256(path) for label, path in paths.items()}
    if final_hashes != initial_hashes:
        raise _error("run_inputs_changed_during_registry_build", canonical_run)
    # The key is always present, making absence of a long TPR explicit.
    bound_hashes: dict[str, str | None] = {
        "PEP_A.itp": final_hashes["PEP_A.itp"],
        "topol.top": final_hashes["topol.top"],
        "md.tpr": final_hashes["md.tpr"],
        "md_600.tpr": final_hashes.get("md_600.tpr"),
        "md.gro": final_hashes["md.gro"],
        "index.ndx": final_hashes["index.ndx"],
    }
    topology_source_digest = canonical_digest(
        {
            key: bound_hashes[key]
            for key in ("PEP_A.itp", "topol.top", "md.tpr", "md_600.tpr")
        }
    )
    base_rows = _expanded_rows(
        canonical_run,
        canonical_template,
        expected_ncopies,
        topology_source_digest,
    )
    registry_data_digest = canonical_digest(base_rows)
    manifest = {
        "schema_version": SCHEMA_VERSION,
        "run": canonical_run,
        "molecule_name": MOLECULE_NAME,
        "n_molecules": dimensions["n_molecules"],
        "beads_per_molecule": dimensions["bpm"],
        "n_solute_beads": dimensions["n_solute_beads"],
        "canonical_template": canonical_template,
        "template_digest": canonical_digest(canonical_template),
        "topology_source_digest": topology_source_digest,
        "registry_data_digest": registry_data_digest,
        "input_sha256": bound_hashes,
        "tpr_registry": tpr_records,
        "validation": {
            "itp_tpr_template_identical": True,
            "long_tpr_registry_identical": True if long_exists else None,
            "topology_include_resolved_to_bound_itp": True,
            "topology_pep_a_1200": expected_ncopies == N_COPIES,
            "gro_all_molecule_templates_identical": True,
            "ndx_exact_contiguous_zero_based": True,
            "gro_type_fallback_used": False,
        },
    }
    run_registry_digest = canonical_digest(manifest)
    rows = [
        {**row, "run_registry_digest": run_registry_digest} for row in base_rows
    ]
    return {
        "schema_version": ASSET_SCHEMA_VERSION,
        "manifest": manifest,
        "run_registry_digest": run_registry_digest,
        "registry_rows": rows,
    }


# Short import name used by orchestrators.
build_registry = build_authoritative_registry


def verify_run_registry_asset(asset: Mapping[str, Any]) -> bool:
    if asset.get("schema_version") != ASSET_SCHEMA_VERSION:
        raise _error("registry_asset_schema_mismatch")
    manifest = asset.get("manifest")
    if not isinstance(manifest, Mapping):
        raise _error("registry_asset_manifest_missing")
    expected_digest = canonical_digest(manifest)
    if asset.get("run_registry_digest") != expected_digest:
        raise _error("run_registry_digest_mismatch")
    rows = asset.get("registry_rows")
    if not isinstance(rows, list):
        raise _error("registry_rows_missing")
    n_expected = int(manifest["n_solute_beads"])
    if len(rows) != n_expected:
        raise _error(
            "registry_row_count_mismatch",
            f"expected={n_expected} actual={len(rows)}",
        )
    stripped: list[dict[str, Any]] = []
    for index, row in enumerate(rows):
        if row.get("bead_global_idx") != index or row.get(
            "run_registry_digest"
        ) != expected_digest:
            raise _error("registry_row_identity_mismatch", f"row={index}")
        stripped.append(
            {key: value for key, value in row.items() if key != "run_registry_digest"}
        )
        if not row.get("martini_type"):
            raise _error("empty_martini_type", f"row={index}")
    if canonical_digest(stripped) != manifest.get("registry_data_digest"):
        raise _error("registry_data_digest_mismatch")
    return True


def _asset_bytes(asset: Mapping[str, Any]) -> bytes:
    verify_run_registry_asset(asset)
    return canonical_json(asset) + b"\n"


def _atomic_write_new(path: str, payload: bytes) -> None:
    """Atomically publish one new file without overwriting an existing file."""
    target = os.path.abspath(path)
    parent = os.path.dirname(target)
    os.makedirs(parent, exist_ok=True)
    if os.path.lexists(target):
        raise FileExistsError(target)
    fd, temporary = tempfile.mkstemp(
        prefix=f".{os.path.basename(target)}.building.", dir=parent
    )
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(payload)
            handle.flush()
            os.fsync(handle.fileno())
        try:
            os.link(temporary, target)
        except FileExistsError:
            raise
        except OSError as exc:
            # Hard-link publication is the no-clobber primitive.  Do not
            # silently degrade to os.replace(), which could overwrite.
            raise _error("atomic_no_clobber_publish_failed", str(exc)) from exc
    finally:
        try:
            os.unlink(temporary)
        except FileNotFoundError:
            pass


def write_run_registry_asset(
    asset: Mapping[str, Any], path: os.PathLike[str] | str
) -> dict[str, Any]:
    payload = _asset_bytes(asset)
    target = os.path.abspath(os.fspath(path))
    _atomic_write_new(target, payload)
    return {
        "path": target,
        "asset_sha256": hashlib.sha256(payload).hexdigest(),
        "asset_size_bytes": len(payload),
    }


def _extract_twelve_runs(input_path: str) -> list[str]:
    try:
        loaded = json.loads(_read_text(input_path))
    except json.JSONDecodeError as exc:
        raise _error("panel_input_not_json", str(exc)) from exc
    rows: Any = None
    if isinstance(loaded, list):
        rows = loaded
    elif isinstance(loaded, dict):
        if "twelve" in loaded:
            rows = loaded["twelve"]
        elif "twelve_runs" in loaded:
            rows = loaded["twelve_runs"]
        elif (
            loaded.get("n_expected") == 114
            and loaded.get("n_ok") == 114
            and isinstance(loaded.get("rows"), list)
        ):
            # Reuse the already frozen, fail-hard result-independent selector.
            try:
                import pairing_A_plan as plan
            except ImportError as exc:
                raise _error("pairing_A_plan_import_failed", str(exc)) from exc
            try:
                rows = plan.resolve_twelve_runs(input_path)
            except Exception as exc:
                raise _error("rev5_twelve_run_resolution_failed", str(exc)) from exc
        elif isinstance(loaded.get("runs"), list):
            rows = loaded["runs"]
        elif isinstance(loaded.get("rows"), list) and len(loaded["rows"]) == 12:
            rows = loaded["rows"]
    if not isinstance(rows, list):
        raise _error("panel_input_has_no_twelve_run_list")
    runs: list[str] = []
    for index, row in enumerate(rows):
        run = row.get("run") if isinstance(row, dict) else row
        if not isinstance(run, str) or not run:
            raise _error("panel_run_id_invalid", f"row={index}")
        runs.append(run)
    _validate_twelve_run_ids(runs)
    return runs


def _validate_twelve_run_ids(runs: Sequence[str]) -> None:
    if len(runs) != 12 or len(set(runs)) != 12:
        raise _error(
            "panel_requires_twelve_unique_runs",
            f"rows={len(runs)} unique={len(set(runs))}",
        )
    by_sequence: dict[str, set[int]] = {}
    for run in runs:
        if os.path.isabs(run):
            raise _error("panel_run_must_be_relative", run)
        normalized = os.path.normpath(run)
        if normalized == ".." or normalized.startswith("../"):
            raise _error("panel_run_escapes_root", run)
        match = _RUN_RE.fullmatch(run)
        if match is None:
            raise _error("panel_run_name_invalid", run)
        by_sequence.setdefault(match.group(1), set()).add(int(match.group(2)))
    if len(by_sequence) != 4 or any(seeds != {1, 2, 3} for seeds in by_sequence.values()):
        raise _error(
            "panel_run_replicate_structure_invalid",
            repr({key: sorted(value) for key, value in by_sequence.items()}),
        )


def _safe_run_dir(root: str, run: str) -> str:
    root_real = os.path.realpath(root)
    candidate = os.path.realpath(os.path.join(root_real, run))
    try:
        common = os.path.commonpath([root_real, candidate])
    except ValueError as exc:
        raise _error("panel_run_escapes_root", run) from exc
    if common != root_real:
        raise _error("panel_run_escapes_root", run)
    return candidate


def _run_tag(run: str) -> str:
    tag = run.replace("\\", "/").replace("/", "__")
    if not re.fullmatch(r"[A-Za-z0-9_.-]+", tag):
        raise _error("panel_run_tag_unsafe", run)
    return tag


def _panel_registry_projection(
    source_manifest_sha256: str, rows: Sequence[Mapping[str, Any]]
) -> dict[str, Any]:
    return {
        "schema": PANEL_SCHEMA_VERSION,
        "source_manifest_sha256": source_manifest_sha256,
        "rows": list(rows),
    }


def build_panel_registry(
    input_path: os.PathLike[str] | str,
    root: os.PathLike[str] | str,
    out_dir: os.PathLike[str] | str,
    *,
    gmx_bin: os.PathLike[str] | str | None = None,
    dump_generator: Callable[[str], str | bytes] | None = None,
    expected_ncopies: int = N_COPIES,
) -> dict[str, Any]:
    """Build twelve run assets as one no-clobber transactional directory."""
    source_path = os.path.abspath(os.fspath(input_path))
    root_path = os.path.abspath(os.fspath(root))
    target = os.path.abspath(os.fspath(out_dir))
    if not os.path.isdir(root_path):
        raise _error("panel_root_missing", root_path)
    if os.path.lexists(target):
        raise FileExistsError(target)
    runs = _extract_twelve_runs(source_path)
    source_sha = full_sha256(source_path)

    target_parent = os.path.dirname(target)
    os.makedirs(target_parent, exist_ok=True)
    stage = tempfile.mkdtemp(
        prefix=f".{os.path.basename(target)}.building.", dir=target_parent
    )
    published = False
    try:
        assets_dir = os.path.join(stage, "assets")
        os.mkdir(assets_dir)
        panel_rows: list[dict[str, Any]] = []
        for run in sorted(runs):
            match = _RUN_RE.fullmatch(run)
            assert match is not None
            replicate = int(match.group(2))
            run_dir = _safe_run_dir(root_path, run)
            asset = build_authoritative_registry(
                run_dir,
                run_id=run,
                gmx_bin=gmx_bin,
                dump_generator=dump_generator,
                require_long_tpr=(replicate == 1),
                expected_ncopies=expected_ncopies,
            )
            # The production orchestrator consumes Parquet directly.  Reuse
            # pairing_asset's hardened constructor so both sides share the
            # exact column and metadata contract.
            try:
                import pairing_asset as pairing_asset_module
            except ImportError as exc:
                raise _error("pairing_asset_import_failed", str(exc)) from exc
            registry_rows = asset["registry_rows"]
            table = pairing_asset_module.build_registry_table(
                run,
                [row["molecule_id"] for row in registry_rows],
                bead_names=[row["bead_name"] for row in registry_rows],
                martini_types=[row["martini_type"] for row in registry_rows],
                atom_index=[row["atom_index"] for row in registry_rows],
                topology_source_sha=asset["manifest"]["topology_source_digest"],
            )
            relative = f"assets/{_run_tag(run)}.registry.parquet"
            asset_path = os.path.join(stage, *relative.split("/"))
            pairing_asset_module.pq.write_table(
                table, asset_path, compression="zstd"
            )
            asset_sha = full_sha256(asset_path)
            asset_size = os.path.getsize(asset_path)
            manifest = asset["manifest"]
            panel_rows.append(
                {
                    "run": run,
                    "run_registry_digest": asset["run_registry_digest"],
                    "registry_asset_path": relative,
                    "registry_asset_sha256": asset_sha,
                    "registry_asset_size_bytes": asset_size,
                    "n_molecules": manifest["n_molecules"],
                    "beads_per_molecule": manifest["beads_per_molecule"],
                    "n_solute_beads": manifest["n_solute_beads"],
                    "template_digest": manifest["template_digest"],
                    "topology_source_digest": manifest["topology_source_digest"],
                    "pep_a_itp_sha256": manifest["input_sha256"]["PEP_A.itp"],
                    "topol_top_sha256": manifest["input_sha256"]["topol.top"],
                    "md_tpr_sha256": manifest["input_sha256"]["md.tpr"],
                    "md_600_tpr_sha256": manifest["input_sha256"]["md_600.tpr"],
                }
            )
        if len(panel_rows) != 12:
            raise _error("panel_internal_run_count_mismatch", str(len(panel_rows)))
        projection = _panel_registry_projection(source_sha, panel_rows)
        registry_digest = canonical_digest(projection)
        panel_manifest = {
            "schema": PANEL_SCHEMA_VERSION,
            "passed": True,
            "n_runs": 12,
            "n_long_runs": sum(
                1 for row in panel_rows if row["md_600_tpr_sha256"] is not None
            ),
            "source_manifest_sha256": source_sha,
            "registry_digest": registry_digest,
            "rows": panel_rows,
        }
        manifest_payload = canonical_json(panel_manifest) + b"\n"
        _atomic_write_new(
            os.path.join(stage, PANEL_MANIFEST_NAME), manifest_payload
        )
        # Re-check the source after all runs; the top digest must bind the same
        # bytes that selected the panel.
        if full_sha256(source_path) != source_sha:
            raise _error("panel_input_changed_during_registry_build")
        if os.path.lexists(target):
            raise FileExistsError(target)
        os.rename(stage, target)
        published = True
        verify_panel_manifest(os.path.join(target, PANEL_MANIFEST_NAME))
        return panel_manifest
    finally:
        if not published:
            shutil.rmtree(stage, ignore_errors=True)


def verify_panel_manifest(path: os.PathLike[str] | str) -> bool:
    manifest_path = os.path.abspath(os.fspath(path))
    try:
        manifest = json.loads(_read_text(manifest_path))
    except json.JSONDecodeError as exc:
        raise _error("panel_manifest_not_json", str(exc)) from exc
    if (
        manifest.get("schema") != PANEL_SCHEMA_VERSION
        or manifest.get("passed") is not True
        or manifest.get("n_runs") != 12
    ):
        raise _error("panel_manifest_header_invalid")
    rows = manifest.get("rows")
    if not isinstance(rows, list) or len(rows) != 12:
        raise _error("panel_manifest_rows_invalid")
    runs = [row.get("run") for row in rows if isinstance(row, dict)]
    _validate_twelve_run_ids(runs)
    projection = _panel_registry_projection(
        manifest.get("source_manifest_sha256"), rows
    )
    if canonical_digest(projection) != manifest.get("registry_digest"):
        raise _error("panel_registry_digest_mismatch")
    base = os.path.dirname(manifest_path)
    for row in rows:
        for digest_key in (
            "run_registry_digest",
            "registry_asset_sha256",
            "template_digest",
            "topology_source_digest",
            "pep_a_itp_sha256",
            "topol_top_sha256",
            "md_tpr_sha256",
        ):
            if not _is_hex64(row.get(digest_key)):
                raise _error("panel_row_digest_invalid", f"{row.get('run')}:{digest_key}")
        long_digest = row.get("md_600_tpr_sha256")
        match = _RUN_RE.fullmatch(row["run"])
        assert match is not None
        if (int(match.group(2)) == 1) != _is_hex64(long_digest):
            raise _error("panel_long_tpr_binding_invalid", row["run"])
        relative = row.get("registry_asset_path")
        if (
            not isinstance(relative, str)
            or os.path.isabs(relative)
            or os.path.normpath(relative).startswith("..")
        ):
            raise _error("panel_asset_relpath_invalid", repr(relative))
        asset_path = os.path.realpath(os.path.join(base, relative))
        if os.path.commonpath([os.path.realpath(base), asset_path]) != os.path.realpath(base):
            raise _error("panel_asset_escapes_manifest_dir", relative)
        if full_sha256(asset_path) != row["registry_asset_sha256"]:
            raise _error("panel_asset_sha256_mismatch", row["run"])
        try:
            import pyarrow.parquet as pq
            table = pq.read_table(asset_path)
        except Exception as exc:
            raise _error("panel_registry_parquet_unreadable", row["run"]) from exc
        required_columns = {
            "run",
            "bead_global_idx",
            "molecule_id",
            "bead_ordinal",
            "atom_index",
            "bead_name",
            "martini_type",
        }
        if not required_columns.issubset(table.column_names):
            raise _error("panel_registry_parquet_columns_incomplete", row["run"])
        data = table.to_pydict()
        if not data["run"] or set(data["run"]) != {row["run"]}:
            raise _error("panel_registry_parquet_run_mismatch", row["run"])
        if any(not isinstance(value, str) or not value for value in data["martini_type"]):
            raise _error("panel_registry_parquet_type_missing", row["run"])
        metadata = table.schema.metadata or {}
        topology_sha = metadata.get(b"topology_source_sha", b"").decode(
            "ascii", errors="ignore"
        )
        if topology_sha != row["topology_source_digest"]:
            raise _error("panel_registry_parquet_topology_sha_mismatch", row["run"])
    return True


def _run_cli(args: argparse.Namespace) -> int:
    asset = build_authoritative_registry(
        args.run_dir,
        run_id=args.run_id,
        md_dump_path=args.md_dump,
        md_600_dump_path=args.md_600_dump,
        gmx_bin=args.gmx_bin,
        require_long_tpr=args.require_long,
    )
    result = write_run_registry_asset(asset, args.out)
    print(
        f"passed=True run_registry_digest={asset['run_registry_digest']} "
        f"asset_sha256={result['asset_sha256']} out={result['path']}"
    )
    return 0


def _panel_cli(args: argparse.Namespace) -> int:
    manifest = build_panel_registry(
        args.input,
        args.root,
        args.out,
        gmx_bin=args.gmx_bin,
    )
    output = os.path.join(os.path.abspath(args.out), PANEL_MANIFEST_NAME)
    print(
        f"passed=True n_runs={manifest['n_runs']} "
        f"registry_digest={manifest['registry_digest']} out={output}"
    )
    return 0


def _argument_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Build fail-hard authoritative Martini type registries"
    )
    subparsers = parser.add_subparsers(dest="command", required=True)

    run_parser = subparsers.add_parser("run", help="build one run registry asset")
    run_parser.add_argument("run_dir")
    run_parser.add_argument("--run-id")
    run_parser.add_argument("--md-dump")
    run_parser.add_argument("--md-600-dump")
    run_parser.add_argument("--gmx-bin")
    run_parser.add_argument("--require-long", action="store_true")
    run_parser.add_argument("--out", required=True)
    run_parser.set_defaults(handler=_run_cli)

    panel_parser = subparsers.add_parser(
        "panel", help="transactionally build the frozen twelve-run panel"
    )
    panel_parser.add_argument(
        "--input",
        required=True,
        help="12-run plan/manifest or the authoritative rev5 report",
    )
    panel_parser.add_argument("--root", required=True)
    panel_parser.add_argument("--gmx-bin", required=True)
    panel_parser.add_argument(
        "--out", required=True, help="new output directory (must not exist)"
    )
    panel_parser.set_defaults(handler=_panel_cli)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = _argument_parser().parse_args(argv)
    try:
        return int(args.handler(args))
    except (RegistryContractError, FileExistsError) as exc:
        print(f"passed=False error={exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
