"""Strict physical text formats shared by the adapted-M3 prep producer and verifier.

This module is deliberately pure: it performs no I/O and starts no process.  Both the packing finalizer
and the public prep runner use these exact parsers, so the receipt producer cannot silently use a looser
synthetic grammar than the post-run verifier.
"""
from __future__ import annotations

import decimal
import hashlib
import json
import math
import os
import re


class PrepPhysicalFormatError(Exception):
    """Fail-closed physical-format refusal."""


_FINITE_NUMBER = re.compile(r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?")


def _require(condition, reason):
    if not condition:
        raise PrepPhysicalFormatError(reason)


def canonical_digest(value):
    raw = json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                     allow_nan=False).encode("utf-8")
    return hashlib.sha256(raw).hexdigest()


def finite_float(token, where):
    _require(isinstance(token, str) and _FINITE_NUMBER.fullmatch(token.strip()) is not None,
             "%s_number_lexeme_invalid" % where)
    value = float(token)
    _require(math.isfinite(value), "%s_not_finite" % where)
    return value


def legal_matrix(matrix, where):
    _require(isinstance(matrix, list) and len(matrix) == 3
             and all(isinstance(row, list) and len(row) == 3 for row in matrix),
             "%s_ne_3x3" % where)
    _require(all(type(value) in (int, float) and math.isfinite(value)
                 for row in matrix for value in row), "%s_not_finite" % where)
    _require(all(matrix[i][i] > 0 for i in range(3)), "%s_diagonal_not_positive" % where)
    determinant = (
        matrix[0][0] * (matrix[1][1] * matrix[2][2] - matrix[1][2] * matrix[2][1])
        - matrix[0][1] * (matrix[1][0] * matrix[2][2] - matrix[1][2] * matrix[2][0])
        + matrix[0][2] * (matrix[1][0] * matrix[2][1] - matrix[1][1] * matrix[2][0]))
    _require(math.isfinite(determinant) and determinant > 0.0,
             "%s_determinant_not_positive" % where)
    return matrix


def parse_tpr_initial_box(dump_text):
    _require(isinstance(dump_text, str) and dump_text, "tpr_dump_not_nonempty_text")
    pattern = re.compile(r"^\s*box\[\s*([0-2])\s*\]\s*=\s*\{([^{}]+)\}\s*$")
    rows = {}
    for line in dump_text.splitlines():
        match = pattern.fullmatch(line)
        if not match:
            continue
        index = int(match.group(1))
        _require(index not in rows, "tpr_dump_box_row_duplicate:%d" % index)
        fields = [field.strip() for field in match.group(2).split(",")]
        _require(len(fields) == 3, "tpr_dump_box_columns_ne_3:%d" % index)
        rows[index] = [finite_float(field, "tpr_dump_box:%d" % index) for field in fields]
    _require(set(rows) == {0, 1, 2}, "tpr_dump_box_rows_ne_exact_0_1_2")
    return legal_matrix([rows[i] for i in range(3)], "tpr_dump_box")


def parse_gro(raw):
    _require(isinstance(raw, (bytes, bytearray)) and raw, "gro_bytes_empty")
    try:
        text = bytes(raw).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise PrepPhysicalFormatError("gro_not_strict_utf8") from exc
    _require(not text.startswith("\ufeff") and "\x00" not in text, "gro_bom_or_nul_forbidden")
    lines = text.splitlines()
    _require(len(lines) >= 3, "gro_too_short")
    try:
        n_atoms = int(lines[1].strip())
    except ValueError as exc:
        raise PrepPhysicalFormatError("gro_atom_count_invalid") from exc
    _require(n_atoms > 0 and len(lines) == n_atoms + 3, "gro_line_count_ne_atom_count_plus_3")
    identities, coordinates = [], []
    for index, line in enumerate(lines[2:2 + n_atoms]):
        _require(len(line) >= 44, "gro_atom_line_too_short:%d" % index)
        try:
            resid, atomnr = int(line[0:5]), int(line[15:20])
        except ValueError as exc:
            raise PrepPhysicalFormatError("gro_atom_identity_invalid:%d" % index) from exc
        resname, atomname = line[5:10].strip(), line[10:15].strip()
        _require(resname and atomname, "gro_atom_name_empty:%d" % index)
        coords = [finite_float(line[20 + 8 * col:28 + 8 * col],
                               "gro_coordinate:%d:%d" % (index, col)) for col in range(3)]
        identities.append([resid, resname, atomname, atomnr]); coordinates.append(coords)
    fields = lines[-1].split()
    _require(len(fields) in (3, 9), "gro_box_field_count_not_3_or_9")
    values = [finite_float(value, "gro_box:%d" % index) for index, value in enumerate(fields)]
    if len(values) == 3:
        matrix = [[values[0], 0.0, 0.0], [0.0, values[1], 0.0], [0.0, 0.0, values[2]]]
    else:
        # GRO order: v1x,v2y,v3z,v1y,v1z,v2x,v2z,v3x,v3y.
        matrix = [[values[0], values[3], values[4]],
                  [values[5], values[1], values[6]],
                  [values[7], values[8], values[2]]]
    return {"n_atoms": n_atoms, "identities": identities, "coordinates": coordinates,
            "box_matrix_nm": legal_matrix(matrix, "gro_box")}


def matrix_close(left, right, tolerance=1e-4):
    legal_matrix(left, "matrix_left"); legal_matrix(right, "matrix_right")
    _require(type(tolerance) in (int, float) and math.isfinite(tolerance) and tolerance == 1e-4,
             "box_tolerance_ne_fixed_1e_4")
    return all(abs(left[i][j] - right[i][j]) <= tolerance
               for i in range(3) for j in range(3))


# ======================================================================================================
# PREPARATION MDRUN DIAGNOSTICS
#
# The production full-system EM policy is deliberately *not* zero-warning: the already frozen Phase-B
# authority permits default-threshold non-fatal LINCS diagnostics when every emitted step PDB is archived.
# Monomer conditioning, NVT and NPT remain zero-diagnostic stages.  This pure parser is shared by the
# producer and the terminal/recovery consumer; it performs no census and trusts no caller-selected path.
# ======================================================================================================

MDRUN_DIAGNOSTIC_SCHEMA = "adapted-m3-preparation-mdrun-diagnostic-verdict-v0.1"
FULL_EM_DIAGNOSTIC_ARCHIVE_SCHEMA = "adapted-m3-preparation-full-em-diagnostic-archive-v0.1"
FULL_EM_DIAGNOSTIC_ARCHIVE_RELNAME = "full_em_measured_diagnostics.json"
FULL_EM_DIAGNOSTIC_DIR_RELNAME = "em_diagnostics"
_MDRUN_DIAGNOSTIC_POLICY = {
    "packing_monomer_mdrun": "zero",
    "em_mdrun": "permissive_archived",
    "nvt_mdrun": "zero",
    "npt_mdrun": "zero",
}
_MDRUN_NATIVE_LOG = {
    "packing_monomer_mdrun": "monomer_em.log",
    "em_mdrun": "em.log",
    "nvt_mdrun": "nvt.log",
    "npt_mdrun": "npt.log",
}
_STEP_PDB_RE = re.compile(r"^step(\d+)([bc])\.pdb$")
_CONSTRAINT_STEP_RE = re.compile(
    r"Constraint error in algorithm Lincs at step\s+(\d+)\b", re.I)
_DIAGNOSTIC_PATTERNS = (
    ("lincs_warning", re.compile(r"LINCS WARNING", re.I)),
    ("constraint_error", re.compile(r"constraint\s+error|error[^\r\n]*constraint", re.I)),
    ("rotated_bonds", re.compile(r"bonds?\s+that\s+rotated|rotated\s+bonds?", re.I)),
    ("settle_error", re.compile(r"SETTLE[^\r\n]*error", re.I)),
)


def _diagnostic_events(sources):
    rows = []
    for source, text in sources:
        _require(isinstance(source, str) and source and isinstance(text, str),
                 "mdrun_diagnostic_source_invalid")
        for line_number, line in enumerate(text.splitlines(), 1):
            for kind, pattern in _DIAGNOSTIC_PATTERNS:
                if pattern.search(line):
                    rows.append({"source": source, "line_number": line_number, "kind": kind,
                                 "line": line,
                                 "line_sha256": hashlib.sha256(line.encode("utf-8")).hexdigest()})
    return rows


def assess_mdrun_diagnostics(command_name, native_log_text, stdout_text, stderr_text, step_rows):
    """Return the exact stage-aware diagnostic verdict.

    For full EM, step PDBs are a dynamic but finite domain: every native-log constraint-error step must
    have exactly one ``b`` and one ``c`` PDB, and no PDB pair may exist without that exact log step.  A
    LINCS warning that emits no constraint-error step remains legal and is still retained in the event
    manifest.  Every other mdrun has a strict zero-diagnostic policy.
    """
    _require(command_name in _MDRUN_DIAGNOSTIC_POLICY,
             "mdrun_diagnostic_command_unknown:%r" % (command_name,))
    for value, where in ((native_log_text, "native_log"), (stdout_text, "stdout"),
                         (stderr_text, "stderr")):
        _require(isinstance(value, str), "mdrun_diagnostic_%s_not_text" % where)
    _require(isinstance(step_rows, list), "mdrun_diagnostic_step_rows_not_list")
    native_name = _MDRUN_NATIVE_LOG[command_name]
    sources = ((native_name, native_log_text), ("stdout", stdout_text), ("stderr", stderr_text))
    combined = "\n".join(text for _source, text in sources)
    lower = combined.lower()
    _require("fatal error" not in lower, "mdrun_diagnostic_fatal_present:%s" % command_name)
    _require("too many lincs warnings" not in lower,
             "mdrun_diagnostic_too_many_lincs:%s" % command_name)
    finished_count = len(re.findall(r"Finished mdrun on rank", native_log_text, re.I))
    _require(finished_count == 1,
             "mdrun_diagnostic_finished_count_ne_one:%s:%d" % (command_name, finished_count))
    events = _diagnostic_events(sources)

    parsed_rows, seen_names = [], set()
    for index, row in enumerate(step_rows):
        _require(isinstance(row, dict) and set(row) == {"relpath", "size", "sha256"},
                 "mdrun_diagnostic_step_row_keys_ne:%s:%d" % (command_name, index))
        relpath = row["relpath"]
        _require(isinstance(relpath, str)
                 and relpath.startswith(FULL_EM_DIAGNOSTIC_DIR_RELNAME + "/")
                 and relpath.count("/") == 1,
                 "mdrun_diagnostic_step_relpath_invalid:%s:%r" % (command_name, relpath))
        name = relpath.split("/", 1)[1]
        match = _STEP_PDB_RE.fullmatch(name)
        _require(match is not None, "mdrun_diagnostic_step_name_invalid:%s:%s" % (command_name, name))
        _require(name not in seen_names and type(row["size"]) is int and row["size"] > 0
                 and isinstance(row["sha256"], str)
                 and re.fullmatch(r"[0-9a-f]{64}", row["sha256"]) is not None,
                 "mdrun_diagnostic_step_row_invalid:%s:%s" % (command_name, name))
        seen_names.add(name)
        parsed_rows.append({**row, "step": int(match.group(1)), "side": match.group(2)})
    _require(step_rows == sorted(step_rows, key=lambda row: row["relpath"]),
             "mdrun_diagnostic_step_rows_not_sorted:%s" % command_name)

    constraint_steps = [int(value) for value in _CONSTRAINT_STEP_RE.findall(native_log_text)]
    pairs = {}
    for row in parsed_rows:
        pairs.setdefault(row["step"], []).append(row["side"])
    policy = _MDRUN_DIAGNOSTIC_POLICY[command_name]
    if policy == "permissive_archived":
        _require(len(constraint_steps) == len(set(constraint_steps)),
                 "full_em_constraint_log_step_duplicate")
        _require(all(sorted(sides) == ["b", "c"] for sides in pairs.values()),
                 "full_em_step_pdb_not_exact_bc_pair")
        _require(sorted(pairs) == sorted(constraint_steps),
                 "full_em_step_pdb_steps_ne_native_log:%s!=%s" %
                 (sorted(pairs), sorted(constraint_steps)))
    else:
        _require(not events and not step_rows,
                 "mdrun_zero_diagnostic_violation:%s" % command_name)
    verdict = {
        "schema": MDRUN_DIAGNOSTIC_SCHEMA,
        "command_name": command_name,
        "native_log_relpath": native_name,
        "policy": policy,
        "finished_mdrun_count": finished_count,
        "fatal_count": lower.count("fatal error"),
        "too_many_lincs_count": lower.count("too many lincs warnings"),
        "diagnostic_events": events,
        "diagnostic_events_digest": canonical_digest(events),
        "lincs_warning_count": sum(row["kind"] == "lincs_warning" for row in events),
        "constraint_error_count": sum(row["kind"] == "constraint_error" for row in events),
        "rotated_bonds_count": sum(row["kind"] == "rotated_bonds" for row in events),
        "settle_error_count": sum(row["kind"] == "settle_error" for row in events),
        "constraint_error_steps": sorted(constraint_steps),
        "step_pdb_artifacts": step_rows,
        "step_pdb_artifacts_digest": canonical_digest(step_rows),
        "step_pdb_pair_count": len(pairs),
    }
    verdict["diagnostic_digest"] = canonical_digest(verdict)
    return verdict


def build_full_em_diagnostic_archive(run_id, native_log_row, raw_streams, verdict):
    """Bind the pure full-EM verdict to the exact native log and both child-written raw streams."""
    _require(isinstance(run_id, str) and run_id and "/" not in run_id,
             "full_em_archive_run_id_invalid")
    _require(isinstance(native_log_row, dict)
             and set(native_log_row) == {"relpath", "size", "sha256"}
             and native_log_row["relpath"] == "em.log"
             and type(native_log_row["size"]) is int and native_log_row["size"] > 0
             and isinstance(native_log_row["sha256"], str)
             and re.fullmatch(r"[0-9a-f]{64}", native_log_row["sha256"]) is not None,
             "full_em_archive_native_log_row_invalid")
    _require(isinstance(raw_streams, dict) and set(raw_streams) == {"stdout", "stderr"}
             and all(isinstance(row, dict) and set(row) == {"relpath", "size", "sha256"}
                     and isinstance(row["relpath"], str) and row["relpath"]
                     and type(row["size"]) is int and row["size"] >= 0
                     and isinstance(row["sha256"], str)
                     and re.fullmatch(r"[0-9a-f]{64}", row["sha256"]) is not None
                     for row in raw_streams.values()),
             "full_em_archive_raw_streams_invalid")
    _require(isinstance(verdict, dict)
             and verdict.get("schema") == MDRUN_DIAGNOSTIC_SCHEMA
             and verdict.get("command_name") == "em_mdrun"
             and verdict.get("policy") == "permissive_archived"
             and verdict.get("diagnostic_digest") == canonical_digest(
                 {key: value for key, value in verdict.items() if key != "diagnostic_digest"}),
             "full_em_archive_verdict_invalid")
    body = {"schema": FULL_EM_DIAGNOSTIC_ARCHIVE_SCHEMA, "run_id": run_id,
            "policy": "permissive_archived", "native_log": native_log_row,
            "raw_streams": raw_streams, "verdict": verdict}
    body["archive_digest"] = canonical_digest(body)
    return body


def _parse_tpr_molblock_projection(dump_text):
    """Expand the real GROMACS-2026 molblock/moltype dump into global rows."""
    block_header = re.compile(r"^\s*molblock\s*\((\d+)\):\s*$")
    block_type = re.compile(r'^\s*moltype\s*=\s*(\d+)\s+"([^"]+)"\s*$')
    block_count = re.compile(r"^\s*#molecules\s*=\s*(\d+)\s*$")
    moltype_header = re.compile(r"^\s*moltype\s*\((\d+)\):\s*$")
    moltype_name = re.compile(r'^\s*name="([^"]+)"\s*$')
    atom_pattern = re.compile(r"^\s*atom\[\s*(\d+)\s*\]\s*=\s*\{(.*)\}\s*$")
    name_pattern = re.compile(
        r'^\s*atom\[\s*(\d+)\s*\]\s*=\s*\{\s*name\s*=\s*"([^"]+)"\s*\}\s*$')
    type_pattern = re.compile(
        r'^\s*type\[\s*(\d+)\s*\]\s*=\s*\{\s*name\s*=\s*"([^"]+)"\s*,'
        r'\s*nameB\s*=\s*"([^"]+)"\s*\}\s*$')
    position_pattern = re.compile(r"^\s*x\[\s*(\d+)\s*\]\s*=\s*\{([^{}]+)\}\s*$")
    blocks, moltypes, positions = {}, {}, {}
    current_block = current_moltype = None
    for line in dump_text.splitlines():
        match = block_header.fullmatch(line)
        if match:
            current_block = int(match.group(1))
            _require(current_block not in blocks,
                     "tpr_molblock_duplicate:%d" % current_block)
            blocks[current_block] = {}
            current_moltype = None
            continue
        match = moltype_header.fullmatch(line)
        if match:
            current_moltype = int(match.group(1))
            _require(current_moltype not in moltypes,
                     "tpr_moltype_duplicate:%d" % current_moltype)
            moltypes[current_moltype] = {
                "atoms": {}, "names": {}, "types": {}, "name": None}
            current_block = None
            continue
        if current_block is not None:
            match = block_type.fullmatch(line)
            if match:
                _require("moltype" not in blocks[current_block],
                         "tpr_molblock_type_duplicate:%d" % current_block)
                blocks[current_block]["moltype"] = int(match.group(1))
                blocks[current_block]["name"] = match.group(2)
                continue
            match = block_count.fullmatch(line)
            if match:
                _require("n_molecules" not in blocks[current_block],
                         "tpr_molblock_count_duplicate:%d" % current_block)
                blocks[current_block]["n_molecules"] = int(match.group(1))
                continue
        if current_moltype is not None:
            definition = moltypes[current_moltype]
            match = moltype_name.fullmatch(line)
            if match and definition["name"] is None:
                definition["name"] = match.group(1)
                continue
            match = name_pattern.fullmatch(line)
            if match:
                index = int(match.group(1))
                _require(index not in definition["names"],
                         "tpr_moltype_atom_name_duplicate:%d:%d" %
                         (current_moltype, index))
                definition["names"][index] = match.group(2)
                continue
            match = type_pattern.fullmatch(line)
            if match:
                index = int(match.group(1))
                _require(index not in definition["types"],
                         "tpr_moltype_atom_type_duplicate:%d:%d" %
                         (current_moltype, index))
                _require(match.group(2) == match.group(3),
                         "tpr_moltype_atom_type_a_b_ne:%d:%d" %
                         (current_moltype, index))
                definition["types"][index] = match.group(2)
                continue
            match = atom_pattern.fullmatch(line)
            if match:
                index, body = int(match.group(1)), match.group(2)
                type_rows = re.findall(
                    r"(?:^|,)\s*type\s*=\s*(-?\d+)(?:\s*,|$)", body)
                mass_rows = re.findall(r"(?:^|,)\s*m\s*=\s*([^,}]+)", body)
                charge_rows = re.findall(r"(?:^|,)\s*q\s*=\s*([^,}]+)", body)
                if type_rows or mass_rows or charge_rows:
                    _require(len(type_rows) == len(mass_rows) ==
                             len(charge_rows) == 1,
                             "tpr_moltype_atom_fields_ne_exactly_one:%d:%d" %
                             (current_moltype, index))
                    _require(index not in definition["atoms"],
                             "tpr_moltype_atom_duplicate:%d:%d" %
                             (current_moltype, index))
                    definition["atoms"][index] = {
                        "type_index": int(type_rows[0]),
                        "mass": finite_float(
                            mass_rows[0], "tpr_mass:%d:%d" %
                            (current_moltype, index)),
                        "charge": finite_float(
                            charge_rows[0], "tpr_charge:%d:%d" %
                            (current_moltype, index)),
                    }
                    continue
        match = position_pattern.fullmatch(line)
        if match:
            index = int(match.group(1))
            fields = [field.strip() for field in match.group(2).split(",")]
            _require(len(fields) == 3 and index not in positions,
                     "tpr_position_invalid_or_duplicate:%d" % index)
            positions[index] = [
                finite_float(field, "tpr_position:%d" % index)
                for field in fields]

    block_count_rows = re.findall(
        r"(?m)^\s*#molblock\s*=\s*(\d+)\s*$", dump_text)
    natom_rows = re.findall(r"(?m)^\s*natoms\s*=\s*(\d+)\s*$", dump_text)
    _require(len(block_count_rows) == 1 and blocks
             and int(block_count_rows[0]) == len(blocks)
             and set(blocks) == set(range(len(blocks))),
             "tpr_molblock_domain_ne_header")
    _require(len(natom_rows) == 1, "tpr_natoms_ne_exactly_one")
    global_atoms, global_names, global_types = [], [], []
    used_moltypes = set()
    for block_index in range(len(blocks)):
        block = blocks[block_index]
        _require(set(block) == {"moltype", "name", "n_molecules"}
                 and type(block["n_molecules"]) is int
                 and block["n_molecules"] > 0,
                 "tpr_molblock_invalid:%d" % block_index)
        moltype_index = block["moltype"]
        _require(moltype_index in moltypes,
                 "tpr_molblock_type_missing:%d" % block_index)
        definition = moltypes[moltype_index]
        atoms = definition["atoms"]
        domain = set(range(len(atoms)))
        _require(definition["name"] == block["name"]
                 and atoms and set(atoms) == domain
                 and set(definition["names"]) == domain
                 and set(definition["types"]) == domain,
                 "tpr_moltype_definition_invalid:%d" % moltype_index)
        used_moltypes.add(moltype_index)
        one_atoms = [atoms[index] for index in range(len(atoms))]
        one_names = [definition["names"][index]
                     for index in range(len(atoms))]
        one_types = [definition["types"][index]
                     for index in range(len(atoms))]
        for _copy in range(block["n_molecules"]):
            global_atoms.extend(one_atoms)
            global_names.extend(one_names)
            global_types.extend(one_types)
    _require(used_moltypes == set(moltypes),
             "tpr_unused_or_unblocked_moltype")
    size = int(natom_rows[0])
    _require(len(global_atoms) == len(global_names) == len(global_types) == size,
             "tpr_expanded_molblocks_ne_natoms")
    _require(set(positions) == set(range(size)),
             "tpr_position_domain_ne_expanded_atoms")
    type_index_map, reverse_type_index_map = {}, {}
    for index, (atom, type_name) in enumerate(zip(global_atoms, global_types)):
        type_index = atom["type_index"]
        _require(type_index >= 0, "tpr_atom_type_index_negative:%d" % index)
        if type_index in type_index_map:
            _require(type_index_map[type_index] == type_name,
                     "tpr_type_index_maps_multiple_names:%d" % type_index)
        if type_name in reverse_type_index_map:
            _require(reverse_type_index_map[type_name] == type_index,
                     "tpr_type_name_maps_multiple_indices:%s" % type_name)
        type_index_map[type_index] = type_name
        reverse_type_index_map[type_name] = type_index
    seed_rows = re.findall(r"(?m)^\s*ld-seed\s*=\s*(-?\d+)\s*$", dump_text)
    _require(len(seed_rows) == 1, "tpr_production_ld_seed_ne_exactly_one")
    return {
        "n_atoms": size, "atom_names": global_names,
        "atom_types": global_types,
        "type_indices": [atom["type_index"] for atom in global_atoms],
        "type_index_map": [
            {"type_index": index, "atom_type": type_index_map[index]}
            for index in sorted(type_index_map)],
        "charges": [atom["charge"] for atom in global_atoms],
        "masses": [atom["mass"] for atom in global_atoms],
        "coordinates": [positions[index] for index in range(size)],
        "production_ld_seed": int(seed_rows[0]),
        "box_matrix_nm": parse_tpr_initial_box(dump_text),
    }


def coordinates_equivalent_under_pbc(left, right, box_matrix,
                                     tolerance_nm=6e-4):
    """Exact-order coordinates modulo the TPR lattice and GRO precision.

    A ``.gro`` coordinate has three decimals (0.001 nm resolution), while the
    compiled TPR dump prints additional precision and wraps positions into its
    primary box.  The source GRO may instead retain an equivalent negative or
    upper-boundary image.  This compares the minimum lattice-image residual;
    it never permits an atom permutation.
    """
    _require(isinstance(left, list) and isinstance(right, list)
             and len(left) == len(right)
             and isinstance(tolerance_nm, (int, float))
             and 0 < tolerance_nm <= 1e-3,
             "coordinate_pbc_inputs_invalid")
    matrix = legal_matrix(box_matrix, "coordinate_pbc_box")
    a, b, c = matrix
    determinant = (
        a[0] * (b[1] * c[2] - b[2] * c[1])
        - a[1] * (b[0] * c[2] - b[2] * c[0])
        + a[2] * (b[0] * c[1] - b[1] * c[0]))
    _require(abs(determinant) > 1e-12, "coordinate_pbc_box_singular")
    inverse = [
        [(b[1] * c[2] - b[2] * c[1]) / determinant,
         (a[2] * c[1] - a[1] * c[2]) / determinant,
         (a[1] * b[2] - a[2] * b[1]) / determinant],
        [(b[2] * c[0] - b[0] * c[2]) / determinant,
         (a[0] * c[2] - a[2] * c[0]) / determinant,
         (a[2] * b[0] - a[0] * b[2]) / determinant],
        [(b[0] * c[1] - b[1] * c[0]) / determinant,
         (a[1] * c[0] - a[0] * c[1]) / determinant,
         (a[0] * b[1] - a[1] * b[0]) / determinant],
    ]
    for index, (lhs, rhs) in enumerate(zip(left, right)):
        _require(isinstance(lhs, list) and isinstance(rhs, list)
                 and len(lhs) == len(rhs) == 3
                 and all(math.isfinite(value) for value in lhs + rhs),
                 "coordinate_pbc_row_invalid:%d" % index)
        delta = [lhs[axis] - rhs[axis] for axis in range(3)]
        fractional = [
            sum(delta[k] * inverse[k][j] for k in range(3))
            for j in range(3)]
        image = [round(value) for value in fractional]
        residual = [
            delta[j] - sum(image[k] * matrix[k][j] for k in range(3))
            for j in range(3)]
        if any(abs(value) > tolerance_nm for value in residual):
            return False
    return True


def parse_tpr_atom_projection(dump_text):
    """Parse flat fixtures or the real GROMACS-2026 molblock topology."""
    _require(isinstance(dump_text, str) and dump_text, "tpr_dump_not_nonempty_text")
    if re.search(r"(?m)^\s*#molblock\s*=", dump_text):
        return _parse_tpr_molblock_projection(dump_text)
    atom_pattern = re.compile(r"^\s*atom\[\s*(\d+)\s*\]\s*=\s*\{(.*)\}\s*$")
    name_pattern = re.compile(
        r'^\s*atomname\[\s*(\d+)\s*\]\s*=\s*\{\s*name\s*=\s*"([^"]+)"\s*,'
        r'\s*nameB\s*=\s*"([^"]+)"\s*\}\s*$')
    type_name_pattern = re.compile(
        r'^\s*atomtype\[\s*(\d+)\s*\]\s*=\s*\{\s*name\s*=\s*"([^"]+)"\s*,'
        r'\s*nameB\s*=\s*"([^"]+)"\s*\}\s*$')
    position_pattern = re.compile(r"^\s*x\[\s*(\d+)\s*\]\s*=\s*\{([^{}]+)\}\s*$")
    atoms, names, atom_types, positions = {}, {}, {}, {}
    for line in dump_text.splitlines():
        name = name_pattern.fullmatch(line)
        if name:
            index = int(name.group(1))
            _require(index not in names, "tpr_atom_name_duplicate:%d" % index)
            _require(name.group(2) == name.group(3), "tpr_atom_name_a_b_ne:%d" % index)
            names[index] = name.group(2)
            continue
        atom_type = type_name_pattern.fullmatch(line)
        if atom_type:
            index = int(atom_type.group(1))
            _require(index not in atom_types, "tpr_atom_type_name_duplicate:%d" % index)
            _require(atom_type.group(2) == atom_type.group(3),
                     "tpr_atom_type_name_a_b_ne:%d" % index)
            atom_types[index] = atom_type.group(2)
            continue
        atom = atom_pattern.fullmatch(line)
        if atom:
            index, body = int(atom.group(1)), atom.group(2)
            type_rows = re.findall(r"(?:^|,)\s*type\s*=\s*(-?\d+)(?:\s*,|$)", body)
            mass_rows = re.findall(r"(?:^|,)\s*m\s*=\s*([^,}]+)", body)
            charge_rows = re.findall(r"(?:^|,)\s*q\s*=\s*([^,}]+)", body)
            if type_rows or mass_rows or charge_rows:
                _require(len(type_rows) == len(mass_rows) == len(charge_rows) == 1,
                         "tpr_atom_fields_ne_exactly_one:%d" % index)
                _require(index not in atoms, "tpr_atom_duplicate:%d" % index)
                atoms[index] = {"type_index": int(type_rows[0]),
                                "mass": finite_float(mass_rows[0], "tpr_mass:%d" % index),
                                "charge": finite_float(charge_rows[0], "tpr_charge:%d" % index)}
                continue
        position = position_pattern.fullmatch(line)
        if position:
            index = int(position.group(1))
            fields = [field.strip() for field in position.group(2).split(",")]
            _require(len(fields) == 3 and index not in positions,
                     "tpr_position_invalid_or_duplicate:%d" % index)
            positions[index] = [finite_float(field, "tpr_position:%d" % index) for field in fields]
    _require(atoms and set(atoms) == set(range(len(atoms))),
             "tpr_atom_indices_not_dense_zero_based")
    domain = set(atoms)
    _require(set(names) == domain, "tpr_atom_name_domain_ne_atoms")
    _require(set(atom_types) == domain, "tpr_atom_type_name_domain_ne_atoms")
    _require(set(positions) == domain, "tpr_position_domain_ne_atoms")
    type_index_map, reverse_type_index_map = {}, {}
    for index in range(len(atoms)):
        type_index, type_name = atoms[index]["type_index"], atom_types[index]
        _require(type_index >= 0, "tpr_atom_type_index_negative:%d" % index)
        if type_index in type_index_map:
            _require(type_index_map[type_index] == type_name,
                     "tpr_type_index_maps_multiple_names:%d" % type_index)
        if type_name in reverse_type_index_map:
            _require(reverse_type_index_map[type_name] == type_index,
                     "tpr_type_name_maps_multiple_indices:%s" % type_name)
        type_index_map[type_index] = type_name
        reverse_type_index_map[type_name] = type_index
    fixed_type_index_map = [{"type_index": index, "atom_type": type_index_map[index]}
                            for index in sorted(type_index_map)]
    seed_rows = re.findall(r"(?m)^\s*ld-seed\s*=\s*(-?\d+)\s*$", dump_text)
    _require(len(seed_rows) == 1, "tpr_production_ld_seed_ne_exactly_one")
    size = len(atoms)
    return {"n_atoms": size, "atom_names": [names[i] for i in range(size)],
            "atom_types": [atom_types[i] for i in range(size)],
            "type_indices": [atoms[i]["type_index"] for i in range(size)],
            "type_index_map": fixed_type_index_map,
            "charges": [atoms[i]["charge"] for i in range(size)],
            "masses": [atoms[i]["mass"] for i in range(size)],
            "coordinates": [positions[i] for i in range(size)],
            "production_ld_seed": int(seed_rows[0]),
            "box_matrix_nm": parse_tpr_initial_box(dump_text)}


# ======================================================================================================
# FROZEN 600 ns ACQUISITION + TPR OUTPUT PROJECTION  (single source of truth; the review facade in
# wp2_m3_acquisition_contract_v0_1.py re-exports these and defines nothing of its own)
#
# Trajectory content is written once and cannot be recovered afterwards, so WHAT the 600 ns runs will
# contain is decided here and then read back OUT of every compiled production TPR. A contract satisfied
# by an MDP can still be violated by the TPR that MDP compiled to.
# ======================================================================================================

ACQUISITION_SCHEMA = "adapted-m3-acquisition-contract-v0.1"
ARM_PROJECTION_SCHEMA = "adapted-m3-arm-acquisition-projection-receipt-v0.1"

FROZEN_ACQUISITION = {
    "integrator": "md",
    "dt": "0.02",
    "nsteps": 30000000,
    "init-step": 0,
    "nstxout": 0,
    "nstvout": 0,
    "nstfout": 0,
    "nstlog": 50000,
    "nstenergy": 5000,
    "nstxout-compressed": 1000,
    "compressed-x-precision": 1000,
}
_ACQ_INT_FIELDS = frozenset({"nsteps", "init-step", "nstxout", "nstvout", "nstfout", "nstlog",
                             "nstenergy", "nstxout-compressed", "compressed-x-precision"})
_ACQ_DECIMAL_FIELDS = frozenset({"dt"})

# permanently unavailable from this acquisition -- recorded so no later measurement spec can assume them
FORBIDDEN_QUANTITIES = ("velocities", "forces", "full_precision_positions",
                        "sub_20ps_correlation", "sub_100ps_energy_series")

_ACQ_FIELD_RE = re.compile(r"^\s*([A-Za-z][A-Za-z0-9_-]*)\s*=\s*(\S+)\s*$")
_ACQ_NATOMS_RE = re.compile(r"^\s*natoms\s*=\s*(\d+)\s*$", re.M)
_ACQ_EGRP_RE = re.compile(r"^\s*energygrp-flags\[\s*(\d+)\s*\]\s*:\s*(\d+)\s*$", re.M)
_ACQ_TRACKED = frozenset(FROZEN_ACQUISITION) | {"nstcalcenergy"}


def _exact_decimal(token, where):
    try:
        return decimal.Decimal(str(token))
    except (decimal.InvalidOperation, ValueError, ArithmeticError) as exc:
        raise PrepPhysicalFormatError("acquisition_not_decimal:%s:%s" % (where, token)) from exc


def _exact_int(token, where):
    try:
        return int(str(token))
    except ValueError as exc:
        raise PrepPhysicalFormatError("acquisition_not_int:%s:%s" % (where, token)) from exc


def acquisition_frames(stride_field):
    """Exact integer frame count. The stride MUST divide nsteps -- a remainder means the declared frame
    count is a rounding, and 30,001 is asserted downstream as an exact equality."""
    total = FROZEN_ACQUISITION["nsteps"]
    step = FROZEN_ACQUISITION[stride_field]
    _require(isinstance(step, int) and step > 0 and total % step == 0,
             "acquisition_stride_does_not_divide_nsteps:%s" % stride_field)
    return total // step + 1


def acquisition_interval_ps(stride_field):
    """Exact decimal arithmetic -- never a float round.  `_mps(0.0196) == _mps(0.02)` is precisely the
    silent 588 ns this avoids."""
    v = _exact_decimal(FROZEN_ACQUISITION[stride_field], stride_field) * _exact_decimal(
        FROZEN_ACQUISITION["dt"], "dt")
    _require(v == v.to_integral_value(), "acquisition_interval_not_integral_ps:%s" % stride_field)
    return int(v)


def acquisition_terminal_ps():
    v = _exact_decimal(FROZEN_ACQUISITION["nsteps"], "nsteps") * _exact_decimal(
        FROZEN_ACQUISITION["dt"], "dt")
    _require(v == v.to_integral_value(), "acquisition_terminal_not_integral_ps")
    return int(v)


def acquisition_digest():
    return canonical_digest({
        "schema": ACQUISITION_SCHEMA, "frozen": dict(FROZEN_ACQUISITION),
        "forbidden_quantities": list(FORBIDDEN_QUANTITIES),
        "terminal_ps": acquisition_terminal_ps(),
        "xtc_interval_ps": acquisition_interval_ps("nstxout-compressed"),
        "edr_interval_ps": acquisition_interval_ps("nstenergy"),
        "log_interval_ps": acquisition_interval_ps("nstlog"),
        "xtc_frames": acquisition_frames("nstxout-compressed"),
        "edr_frames": acquisition_frames("nstenergy"),
        "log_entries": acquisition_frames("nstlog")})


def parse_acquisition_fields(dump_text):
    """Tracked `gmx dump -s` fields. A REPEATED field STOPs: a concatenated or spliced transcript must
    never be silently reduced to its first occurrence."""
    out = {}
    for line in str(dump_text).splitlines():
        m = _ACQ_FIELD_RE.match(line)
        if not m or m.group(1) not in _ACQ_TRACKED:
            continue
        key, value = m.group(1), m.group(2)
        _require(key not in out, "acquisition_duplicate_dump_field:%s" % key)
        out[key] = value
    return out


def acquisition_argv_target(argv, gmx_realpath):
    """`gmx dump -s <tpr>` with EXACT arity: `-s` exactly once and followed by a target."""
    _require(isinstance(argv, list) and len(argv) == 4 and all(isinstance(a, str) for a in argv),
             "acquisition_argv_shape_invalid")
    _require(argv[0] == gmx_realpath, "acquisition_argv_gmx_ne_bound_realpath")
    _require(os.path.basename(argv[0]) == "gmx", "acquisition_argv_not_gmx")
    _require(argv[1] == "dump", "acquisition_argv_subcommand_ne_dump")
    flags = [i for i, a in enumerate(argv) if a == "-s"]
    _require(len(flags) == 1, "acquisition_argv_s_flag_ne_once:%d" % len(flags))
    i = flags[0]
    _require(i + 1 < len(argv) and argv[i + 1], "acquisition_argv_s_has_no_target")
    return argv[i + 1]


def project_acquisition(run_id, tpr_row, dump_text, argv, gmx_realpath, cwd_realpath):
    """Read the frozen acquisition back OUT of ONE compiled TPR.

    Every frozen field must be PRESENT and EXACTLY equal.  An ABSENT field STOPs and is never treated as
    the GROMACS default, because a silently regenerated MDP is exactly what would rely on that default.
    """
    _require(isinstance(run_id, str) and run_id, "acquisition_run_id_invalid")
    _require(isinstance(tpr_row, dict) and {"relpath", "size", "sha256"} <= set(tpr_row),
             "acquisition_tpr_row_keys_ne:%s" % run_id)
    _require(isinstance(gmx_realpath, str) and gmx_realpath.startswith("/"),
             "acquisition_gmx_realpath_invalid:%s" % run_id)
    _require(isinstance(cwd_realpath, str) and cwd_realpath.startswith("/"),
             "acquisition_cwd_realpath_invalid:%s" % run_id)
    target = acquisition_argv_target(argv, gmx_realpath)
    _require(target == tpr_row["relpath"], "acquisition_argv_target_ne_tpr_relpath:%s" % run_id)

    got = parse_acquisition_fields(dump_text)
    for field in sorted(FROZEN_ACQUISITION):
        want = FROZEN_ACQUISITION[field]
        _require(field in got, "acquisition_field_absent:%s:%s" % (run_id, field))
        raw = got[field]
        if field in _ACQ_INT_FIELDS:
            _require(_exact_int(raw, "%s:%s" % (run_id, field)) == want,
                     "acquisition_field_ne:%s:%s:%s!=%s" % (run_id, field, raw, want))
        elif field in _ACQ_DECIMAL_FIELDS:
            _require(_exact_decimal(raw, "%s:%s" % (run_id, field)) == _exact_decimal(want, field),
                     "acquisition_field_ne:%s:%s:%s!=%s" % (run_id, field, raw, want))
        else:
            _require(raw == want, "acquisition_field_ne:%s:%s:%s!=%s" % (run_id, field, raw, want))

    _require("nstcalcenergy" in got, "acquisition_field_absent:%s:nstcalcenergy" % run_id)
    nce = _exact_int(got["nstcalcenergy"], "%s:nstcalcenergy" % run_id)
    _require(nce > 0 and FROZEN_ACQUISITION["nstenergy"] % nce == 0,
             "acquisition_nstcalcenergy_does_not_divide_nstenergy:%s:%d" % (run_id, nce))

    text = str(dump_text)
    _require("compressed-x-grps" not in text,
             "acquisition_compressed_x_grps_present_not_full_system:%s" % run_id)
    egrps = _ACQ_EGRP_RE.findall(text)
    _require(len(egrps) == 1 and egrps[0][1] == "0",
             "acquisition_energygrp_flags_ne_single_zero:%s:%r" % (run_id, egrps))
    m = _ACQ_NATOMS_RE.search(text)
    _require(m is not None, "acquisition_tpr_natoms_absent:%s" % run_id)
    natoms = int(m.group(1))
    _require(natoms > 0, "acquisition_tpr_natoms_not_positive:%s" % run_id)

    row = {"run_id": run_id, "md_tpr_relpath": tpr_row["relpath"], "md_tpr_size": tpr_row["size"],
           "md_tpr_sha256": tpr_row["sha256"], "natoms": natoms, "nstcalcenergy": nce,
           "gmx_realpath": gmx_realpath, "cwd_realpath": cwd_realpath,
           "fields": {k: got[k] for k in sorted(FROZEN_ACQUISITION)},
           "acquisition_digest": acquisition_digest()}
    row["projection_digest"] = canonical_digest(row)
    return row


def assert_arm_acquisition_projection(half, expected_run_ids, projections, tpr_closure_rows=None):
    """The half is acquisition-qualified only when ALL of its runs projected the SAME frozen acquisition,
    each against its OWN physical TPR, in canonical order.  When the physical TPR closure rows are supplied
    the two must agree row-for-row on TPR identity -- neither may be the sole authority."""
    _require(half in ("B1", "B2"), "acquisition_half_invalid:%r" % (half,))
    _require(isinstance(expected_run_ids, list) and expected_run_ids, "acquisition_expected_roster_empty")
    _require(isinstance(projections, list) and len(projections) == len(expected_run_ids),
             "acquisition_projections_ne_roster:%s:%d" % (half, len(projections)))
    acq = acquisition_digest()
    ids, shas, rows = [], set(), []
    for p in projections:
        _require(isinstance(p, dict), "acquisition_projection_not_dict")
        _require(p.get("acquisition_digest") == acq,
                 "acquisition_projection_digest_ne:%s" % p.get("run_id"))
        recomputed = canonical_digest({k: v for k, v in p.items() if k != "projection_digest"})
        _require(recomputed == p.get("projection_digest"),
                 "acquisition_projection_row_digest_ne:%s" % p.get("run_id"))
        ids.append(p["run_id"])
        shas.add(p["md_tpr_sha256"])
        rows.append({k: p[k] for k in ("run_id", "md_tpr_relpath", "md_tpr_size", "md_tpr_sha256",
                                       "natoms", "nstcalcenergy", "projection_digest")})
    _require(len(set(ids)) == len(ids), "acquisition_projection_duplicate_run_id")
    _require(ids == list(expected_run_ids), "acquisition_projections_ne_canonical_arm_order")
    _require(len(shas) == len(ids), "acquisition_projection_tpr_sha_not_unique_per_run")

    if tpr_closure_rows is not None:
        _require(isinstance(tpr_closure_rows, list) and len(tpr_closure_rows) == len(rows),
                 "acquisition_closure_rows_ne_projections")
        for proj, clo in zip(rows, tpr_closure_rows):
            for key in ("md_tpr_relpath", "md_tpr_size", "md_tpr_sha256"):
                _require(proj[key] == clo.get(key),
                         "acquisition_projection_ne_tpr_closure:%s:%s" % (proj["run_id"], key))
            _require(proj["run_id"] == clo.get("execution_run_id"),
                     "acquisition_projection_run_id_ne_closure:%s" % proj["run_id"])

    receipt = {"schema": ARM_PROJECTION_SCHEMA, "half": half, "n_projected": len(ids),
               "acquisition_digest": acq, "rows": rows,
               "xtc_frames": acquisition_frames("nstxout-compressed"),
               "edr_frames": acquisition_frames("nstenergy"),
               "log_entries": acquisition_frames("nstlog"),
               "terminal_ps": acquisition_terminal_ps(),
               "forbidden_quantities": list(FORBIDDEN_QUANTITIES),
               "reads_scientific_value": False}
    receipt["arm_projection_digest"] = canonical_digest(receipt)
    return receipt
