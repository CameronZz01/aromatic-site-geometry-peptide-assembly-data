"""Bound native-identity input contract for the 12 captured AA contexts.

This module deliberately stops before AA preparation.  It reads only identity
columns from the captured GRO/topology files and named atom inventories from
the already captured force-field sources.  Coordinates, charges, masses and
scientific observables are outside this contract.

The contract is intentionally configuration- and residue-position-specific:
Amber NRES/CRES names are never inferred by stripping an N/C prefix, and the
CHARMM OT1/OT2 pair is kept unresolved with respect to canonical O/OXT.
"""

from __future__ import annotations

import hashlib
import json
import re
import stat
from pathlib import Path, PurePosixPath
from typing import Any


SCHEMA = "mono-aa-native-identity-v0.1"
STATUS = "NATIVE_IDENTITY_INPUT_BOUND_NOT_AA_PREP"
BASE = Path(__file__).resolve().parent.parent
CONTRACT_PATH = Path(__file__).resolve().parent / "native_identity_contract_v0_1.json"

SEQUENCES = ("KFF", "FKF", "FFK", "KWW", "WKW", "WWK")
CONFIGURATIONS = ("AA-C", "AA-F")
RESNAME = {"K": "LYS", "F": "PHE", "W": "TRP"}

# This matrix is a source-backed identity table, not a general prefix rule.
AMBER_NATIVE_RESNAME = {
    (1, "K"): "NLYS",
    (1, "F"): "NPHE",
    (1, "W"): "NTRP",
    (2, "K"): "LYS",
    (2, "F"): "PHE",
    (2, "W"): "TRP",
    (3, "K"): "CLYS",
    (3, "F"): "CPHE",
    (3, "W"): "CTRP",
}

RING_HEAVY_ATOMS = {
    "F": ("CG", "CD1", "CE1", "CZ", "CE2", "CD2"),
    "W": ("CG", "CD1", "NE1", "CE2", "CZ2", "CH2", "CZ3", "CE3", "CD2"),
}

VERIFIED = "remaining11_capture_v0_2_20261005_verified"
OLD = "default_capture_v0_1_20261005"

SOURCE_PATHS = {
    "amber_rtp_verified": f"{VERIFIED}/library/amber19sb.ff/aminoacids.rtp",
    "charmm_rtp_verified": f"{VERIFIED}/library/charmm36-feb2026.ff/aminoacids.rtp",
    "charmm_n_patch_verified": f"{VERIFIED}/library/charmm36-feb2026.ff/aminoacids.n.tdb",
    "charmm_c_patch_verified": f"{VERIFIED}/library/charmm36-feb2026.ff/aminoacids.c.tdb",
    "charmm_rtp_old": f"{OLD}/library/charmm36-feb2026.ff/aminoacids.rtp",
    "charmm_n_patch_old": f"{OLD}/library/charmm36-feb2026.ff/aminoacids.n.tdb",
    "charmm_c_patch_old": f"{OLD}/library/charmm36-feb2026.ff/aminoacids.c.tdb",
}

EXPECTED_SOURCE_SHA256 = {
    "amber_rtp_verified": "ece03322c6df812c1467bfdb67240e694230ea28ba675d86cccb8a4823e9a419",
    "charmm_rtp_verified": "bf55ed8b166650be672c6ba7c7b6151cb4e2c74eec62981b23fd8ff628616e55",
    "charmm_n_patch_verified": "c49aa12a377060408711438a90e850e98acf1167dc6096d184b50ec7c57b447c",
    "charmm_c_patch_verified": "0a36938913eef28ae6accac9054c64d6a7d0fb1e34b0007d06d47ac56ef80e1d",
    "charmm_rtp_old": "bf55ed8b166650be672c6ba7c7b6151cb4e2c74eec62981b23fd8ff628616e55",
    "charmm_n_patch_old": "c49aa12a377060408711438a90e850e98acf1167dc6096d184b50ec7c57b447c",
    "charmm_c_patch_old": "0a36938913eef28ae6accac9054c64d6a7d0fb1e34b0007d06d47ac56ef80e1d",
}


class NativeIdentityError(RuntimeError):
    """The captured identity input is not the exact bound 12-context set."""


def _sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def _canonical_json(value: Any) -> bytes:
    return json.dumps(
        value, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False
    ).encode("utf-8")


def _canonical_relpath(relpath: str) -> PurePosixPath:
    if not isinstance(relpath, str) or not relpath or "\\" in relpath or "\x00" in relpath:
        raise NativeIdentityError("relpath_not_canonical")
    path = PurePosixPath(relpath)
    if path.is_absolute() or str(path) != relpath or any(part in ("", ".", "..") for part in path.parts):
        raise NativeIdentityError("relpath_not_canonical")
    return path


def _read_bound_file(root: Path, relpath: str) -> bytes:
    pure = _canonical_relpath(relpath)
    base = root.resolve(strict=True)
    current = base
    for part in pure.parts:
        current = current / part
        try:
            info = current.lstat()
        except FileNotFoundError as exc:
            raise NativeIdentityError("bound_file_missing:" + relpath) from exc
        if stat.S_ISLNK(info.st_mode):
            raise NativeIdentityError("bound_path_symlink:" + relpath)
    resolved = current.resolve(strict=True)
    try:
        resolved.relative_to(base)
    except ValueError as exc:
        raise NativeIdentityError("bound_path_escape:" + relpath) from exc
    if not stat.S_ISREG(resolved.stat().st_mode):
        raise NativeIdentityError("bound_path_not_regular:" + relpath)
    return resolved.read_bytes()


def _capture_relpaths(configuration: str, sequence: str) -> tuple[str, str, str]:
    if configuration not in CONFIGURATIONS or sequence not in SEQUENCES:
        raise NativeIdentityError("context_not_fixed_panel")
    lifecycle = "RETAINED_OLD_AA_C_KFF" if (configuration, sequence) == ("AA-C", "KFF") else "VERIFIED_V0_2"
    root = OLD if lifecycle.startswith("RETAINED") else VERIFIED
    prefix = f"{root}/{configuration}_{sequence}_s1"
    return f"{prefix}/peptide.gro", f"{prefix}/topol.top", lifecycle


def _parse_gro_identity(data: bytes) -> list[dict[str, Any]]:
    try:
        lines = data.decode("ascii").splitlines()
    except UnicodeDecodeError as exc:
        raise NativeIdentityError("gro_not_ascii") from exc
    if len(lines) < 3:
        raise NativeIdentityError("gro_too_short")
    try:
        count = int(lines[1].strip())
    except ValueError as exc:
        raise NativeIdentityError("gro_count_invalid") from exc
    if count <= 0 or len(lines) != count + 3 or not lines[-1].strip():
        raise NativeIdentityError("gro_exact_line_count_invalid")
    rows: list[dict[str, Any]] = []
    for ordinal, line in enumerate(lines[2 : 2 + count], 1):
        if len(line) < 20:
            raise NativeIdentityError("gro_identity_row_short")
        try:
            resid = int(line[0:5])
            atom_index = int(line[15:20])
        except ValueError as exc:
            raise NativeIdentityError("gro_identity_integer_invalid") from exc
        resname, atom_name = line[5:10].strip(), line[10:15].strip()
        if not resname or not atom_name or atom_index != ordinal or resid not in (1, 2, 3):
            raise NativeIdentityError("gro_identity_invalid")
        rows.append(
            {
                "atom_index": atom_index,
                "residue_position": resid,
                "native_resname": resname,
                "native_atom_name": atom_name,
            }
        )
    for resid in (1, 2, 3):
        selected = [row for row in rows if row["residue_position"] == resid]
        if not selected or len({row["native_atom_name"] for row in selected}) != len(selected):
            raise NativeIdentityError("gro_residue_atom_identity_not_unique")
    return rows


def _parse_topology_identity(data: bytes) -> list[dict[str, Any]]:
    try:
        lines = data.decode("utf-8").splitlines()
    except UnicodeDecodeError as exc:
        raise NativeIdentityError("topology_not_utf8") from exc
    section = None
    atoms_seen = 0
    rows: list[dict[str, Any]] = []
    for raw in lines:
        code = raw.split(";", 1)[0].strip()
        match = re.fullmatch(r"\[\s*([^]]+?)\s*\]", code)
        if match:
            section = match.group(1).strip().lower()
            if section == "atoms":
                atoms_seen += 1
            continue
        if not code or code.startswith("#") or section != "atoms":
            continue
        fields = code.split()
        if len(fields) < 5:
            raise NativeIdentityError("topology_atom_row_short")
        try:
            atom_index, resid = int(fields[0]), int(fields[2])
        except ValueError as exc:
            raise NativeIdentityError("topology_identity_integer_invalid") from exc
        rows.append(
            {
                "atom_index": atom_index,
                "residue_position": resid,
                "native_resname": fields[3],
                "native_atom_name": fields[4],
            }
        )
    if atoms_seen != 1 or not rows:
        raise NativeIdentityError("topology_atoms_section_count_invalid")
    if [row["atom_index"] for row in rows] != list(range(1, len(rows) + 1)):
        raise NativeIdentityError("topology_atom_order_invalid")
    return rows


def _rtp_atom_names(data: bytes, section_name: str) -> tuple[str, ...]:
    try:
        lines = data.decode("utf-8").splitlines()
    except UnicodeDecodeError as exc:
        raise NativeIdentityError("rtp_not_utf8") from exc
    active_residue = False
    active_atoms = False
    found = 0
    atoms: list[str] = []
    for raw in lines:
        stripped = raw.strip()
        match = re.fullmatch(r"\[\s*([^]]+?)\s*\]", stripped)
        if match:
            name = match.group(1).strip()
            if raw.startswith("["):
                if active_residue:
                    break
                active_residue = name == section_name
                active_atoms = False
                if active_residue:
                    found += 1
            elif active_residue:
                active_atoms = name.lower() == "atoms"
            continue
        if active_residue and active_atoms:
            code = raw.split(";", 1)[0].strip()
            if code:
                atoms.append(code.split()[0])
    if found != 1 or not atoms or len(set(atoms)) != len(atoms):
        raise NativeIdentityError("rtp_section_invalid:" + section_name)
    return tuple(atoms)


def _validate_charmm_patch_sources(n_patch: bytes, c_patch: bytes) -> None:
    try:
        n_text, c_text = n_patch.decode("utf-8"), c_patch.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise NativeIdentityError("charmm_patch_not_utf8") from exc
    required_n = ("[ NH3+ ]", "[ delete ]", " HN", "[ add ]", "3   4   H     N      CA     C")
    required_c = ("[ COO- ]", "[ delete ]", " O", " OXT", "[ add ]", "2   8   OT    C      CA     N")
    if not all(token in n_text for token in required_n):
        raise NativeIdentityError("charmm_n_patch_semantics_missing")
    if not all(token in c_text for token in required_c):
        raise NativeIdentityError("charmm_c_patch_semantics_missing")


def _is_hydrogen(atom_name: str) -> bool:
    return atom_name.startswith("H") or (atom_name[:1].isdigit() and atom_name[1:2] == "H")


def _native_resname(configuration: str, position: int, letter: str) -> str:
    if configuration == "AA-C":
        return RESNAME[letter]
    try:
        return AMBER_NATIVE_RESNAME[(position, letter)]
    except KeyError as exc:
        raise NativeIdentityError("amber_native_resname_matrix_miss") from exc


def _source_keys(configuration: str, position: int, lifecycle: str) -> tuple[str, ...]:
    if configuration == "AA-F":
        return ("amber_rtp_verified",)
    suffix = "old" if lifecycle.startswith("RETAINED") else "verified"
    keys = [f"charmm_rtp_{suffix}"]
    if position == 1:
        keys.append(f"charmm_n_patch_{suffix}")
    elif position == 3:
        keys.append(f"charmm_c_patch_{suffix}")
    return tuple(keys)


def _expected_source_atom_set(
    configuration: str,
    position: int,
    letter: str,
    lifecycle: str,
    source_bytes: dict[str, bytes],
) -> set[str]:
    section = _native_resname(configuration, position, letter) if configuration == "AA-F" else RESNAME[letter]
    rtp_key = "amber_rtp_verified" if configuration == "AA-F" else _source_keys(configuration, position, lifecycle)[0]
    atoms = set(_rtp_atom_names(source_bytes[rtp_key], section))
    if configuration == "AA-C" and position == 1:
        if "HN" not in atoms:
            raise NativeIdentityError("charmm_base_n_hydrogen_missing")
        atoms.remove("HN")
        atoms.update(("H1", "H2", "H3"))
    if configuration == "AA-C" and position == 3:
        if "O" not in atoms:
            raise NativeIdentityError("charmm_base_c_oxygen_missing")
        atoms.remove("O")
        atoms.update(("OT1", "OT2"))
    return atoms


def _build_atom_rows(
    configuration: str,
    sequence: str,
    lifecycle: str,
    identity: list[dict[str, Any]],
) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
    rows: list[dict[str, Any]] = []
    unresolved: list[dict[str, Any]] = []
    for raw in identity:
        position = raw["residue_position"]
        letter = sequence[position - 1]
        native_name = raw["native_atom_name"]
        hydrogen = _is_hydrogen(native_name)
        if hydrogen:
            projection_status = "PRESERVED_NATIVE_HYDROGEN_OUTSIDE_HEAVY_PROJECTION"
            canonical_name = None
        elif configuration == "AA-C" and position == 3 and native_name in ("OT1", "OT2"):
            projection_status = "UNRESOLVED_SYMMETRIC_TERMINAL_OXYGEN_PAIR"
            canonical_name = None
        else:
            projection_status = "EXACT_NATIVE_NAME_PROJECTION"
            canonical_name = native_name
        rows.append(
            {
                **raw,
                "sequence_letter": letter,
                "canonical_resname": RESNAME[letter],
                "source_binding_keys": list(_source_keys(configuration, position, lifecycle)),
                "native_identity_preserved": True,
                "is_hydrogen": hydrogen,
                "projection_status": projection_status,
                "canonical_atom_name": canonical_name,
            }
        )
    if configuration == "AA-C":
        terminal = [
            row for row in rows
            if row["residue_position"] == 3 and row["native_atom_name"] in ("OT1", "OT2")
        ]
        if [row["native_atom_name"] for row in terminal] != ["OT1", "OT2"]:
            raise NativeIdentityError("charmm_terminal_oxygen_pair_invalid")
        unresolved.append(
            {
                "residue_position": 3,
                "native_names": ["OT1", "OT2"],
                "canonical_names": ["O", "OXT"],
                "status": "UNRESOLVED_NO_UNIQUE_ONE_TO_ONE_ALIAS",
                "allowed_unique_alias_count": 0,
            }
        )
    return rows, unresolved


def _validate_ring_evidence(sequence: str, rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    evidence: list[dict[str, Any]] = []
    for position, letter in enumerate(sequence, 1):
        if letter not in RING_HEAVY_ATOMS:
            continue
        residue_rows = [row for row in rows if row["residue_position"] == position]
        by_name = {row["native_atom_name"]: row for row in residue_rows}
        names = list(RING_HEAVY_ATOMS[letter])
        if len(by_name) != len(residue_rows) or any(name not in by_name for name in names):
            raise NativeIdentityError("ring_atom_identity_not_unique")
        if any(by_name[name]["canonical_atom_name"] != name for name in names):
            raise NativeIdentityError("ring_projection_not_exact_identity")
        evidence.append(
            {
                "residue_position": position,
                "canonical_resname": RESNAME[letter],
                "native_names": names,
                "projection": "UNIQUE_BY_EXACT_ATOM_NAME_NOT_ROW_ORDER",
            }
        )
    return evidence


def _build_context(
    root: Path,
    configuration: str,
    sequence: str,
    source_bytes: dict[str, bytes],
) -> dict[str, Any]:
    gro_rel, top_rel, lifecycle = _capture_relpaths(configuration, sequence)
    gro, top = _read_bound_file(root, gro_rel), _read_bound_file(root, top_rel)
    gro_identity = _parse_gro_identity(gro)
    top_identity = _parse_topology_identity(top)
    if gro_identity != top_identity:
        raise NativeIdentityError("gro_topology_identity_mismatch")
    for position, letter in enumerate(sequence, 1):
        residue_rows = [row for row in gro_identity if row["residue_position"] == position]
        expected_resname = _native_resname(configuration, position, letter)
        if {row["native_resname"] for row in residue_rows} != {expected_resname}:
            raise NativeIdentityError("native_resname_ne_explicit_matrix")
        expected_atoms = _expected_source_atom_set(
            configuration, position, letter, lifecycle, source_bytes
        )
        if {row["native_atom_name"] for row in residue_rows} != expected_atoms:
            raise NativeIdentityError("native_atom_inventory_ne_source")
    rows, unresolved = _build_atom_rows(configuration, sequence, lifecycle, gro_identity)
    ring_evidence = _validate_ring_evidence(sequence, rows)
    return {
        "context_id": f"{configuration}/{sequence}/s1",
        "configuration": configuration,
        "sequence": sequence,
        "replicate": "s1",
        "capture_lifecycle": lifecycle,
        "gro": {"relpath": gro_rel, "size": len(gro), "sha256": _sha256(gro)},
        "topology": {"relpath": top_rel, "size": len(top), "sha256": _sha256(top)},
        "atom_count": len(rows),
        "native_identity_row_format": [
            "atom_index",
            "residue_position",
            "native_resname",
            "native_atom_name",
        ],
        "native_identity_rows": [
            [
                row["atom_index"],
                row["residue_position"],
                row["native_resname"],
                row["native_atom_name"],
            ]
            for row in gro_identity
        ],
        "residue_source_bindings": [
            {
                "residue_position": position,
                "sequence_letter": sequence[position - 1],
                "canonical_resname": RESNAME[sequence[position - 1]],
                "native_resname": _native_resname(
                    configuration, position, sequence[position - 1]
                ),
                "source_binding_keys": list(
                    _source_keys(configuration, position, lifecycle)
                ),
            }
            for position in (1, 2, 3)
        ],
        "ring_identity_evidence": ring_evidence,
        "unresolved_projections": unresolved,
        "heavy_projection_complete": configuration == "AA-F",
    }


def build_expected_payload(root: Path = BASE) -> dict[str, Any]:
    source_bytes: dict[str, bytes] = {}
    source_bindings: list[dict[str, Any]] = []
    for key in sorted(SOURCE_PATHS):
        relpath = SOURCE_PATHS[key]
        data = _read_bound_file(root, relpath)
        digest = _sha256(data)
        if digest != EXPECTED_SOURCE_SHA256[key]:
            raise NativeIdentityError("source_sha256_ne_frozen:" + key)
        source_bytes[key] = data
        source_bindings.append(
            {"key": key, "relpath": relpath, "size": len(data), "sha256": digest}
        )
    _validate_charmm_patch_sources(
        source_bytes["charmm_n_patch_verified"], source_bytes["charmm_c_patch_verified"]
    )
    _validate_charmm_patch_sources(
        source_bytes["charmm_n_patch_old"], source_bytes["charmm_c_patch_old"]
    )
    contexts = [
        _build_context(root, configuration, sequence, source_bytes)
        for configuration in CONFIGURATIONS
        for sequence in SEQUENCES
    ]
    return {
        "status": STATUS,
        "scope": {
            "configurations": list(CONFIGURATIONS),
            "sequences": list(SEQUENCES),
            "replicates": ["s1"],
            "context_count": 12,
            "coordinates_read": False,
            "charges_masses_read": False,
            "aa_preparation_authorized": False,
            "simulation_authorized": False,
        },
        "projection_policy": {
            "amber_residue_identity": "EXPLICIT_CONFIGURATION_POSITION_SOURCE_MATRIX_NO_PREFIX_STRIP",
            "hydrogens": "PRESERVE_NATIVE_NAME_OUTSIDE_HEAVY_PROJECTION",
            "ring_atoms": "EXACT_NAME_UNIQUE_NO_ROW_ORDER_ALIAS",
            "charmm_terminal_oxygen_pair": "OT1_OT2_TO_O_OXT_UNRESOLVED_NO_UNIQUE_ALIAS",
        },
        "amber_native_resname_matrix": [
            {
                "residue_position": position,
                "sequence_letter": letter,
                "native_resname": AMBER_NATIVE_RESNAME[(position, letter)],
                "source_binding_key": "amber_rtp_verified",
            }
            for position in (1, 2, 3)
            for letter in ("K", "F", "W")
        ],
        "source_bindings": source_bindings,
        "contexts": contexts,
    }


def render_expected_contract_bytes(root: Path = BASE) -> bytes:
    payload = build_expected_payload(root)
    envelope = {
        "schema": SCHEMA,
        "payload": payload,
        "payload_digest": _sha256(_canonical_json(payload)),
    }
    return _canonical_json(envelope) + b"\n"


def _validate_contract_bytes(data: bytes, root: Path) -> dict[str, Any]:
    try:
        decoded = json.loads(data)
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise NativeIdentityError("contract_not_canonical_json") from exc
    if type(decoded) is not dict or set(decoded) != {"schema", "payload", "payload_digest"}:
        raise NativeIdentityError("contract_envelope_keys_invalid")
    if decoded["schema"] != SCHEMA or type(decoded["payload"]) is not dict:
        raise NativeIdentityError("contract_schema_invalid")
    if type(decoded["payload_digest"]) is not str or not re.fullmatch(
        r"[0-9a-f]{64}", decoded["payload_digest"]
    ):
        raise NativeIdentityError("contract_payload_digest_invalid")
    if data != _canonical_json(decoded) + b"\n":
        raise NativeIdentityError("contract_not_exact_canonical_bytes")
    if _sha256(_canonical_json(decoded["payload"])) != decoded["payload_digest"]:
        raise NativeIdentityError("contract_payload_digest_ne")
    expected = build_expected_payload(root)
    if decoded["payload"] != expected:
        raise NativeIdentityError("contract_payload_ne_actual_bound_inputs")
    return decoded


def validate_contract_bytes(data: bytes) -> dict[str, Any]:
    """Validate exact contract bytes against the fixed local 12-context inputs."""

    return _validate_contract_bytes(data, BASE)


def load_validated_contract() -> dict[str, Any]:
    relpath = CONTRACT_PATH.relative_to(BASE).as_posix()
    return validate_contract_bytes(_read_bound_file(BASE, relpath))


def native_identity_for(configuration: str, sequence: str) -> dict[str, Any]:
    """Return one validated context; this grants no preparation authority."""

    contract = load_validated_contract()
    matches = [
        row
        for row in contract["payload"]["contexts"]
        if row["configuration"] == configuration and row["sequence"] == sequence
    ]
    if len(matches) != 1:
        raise NativeIdentityError("context_lookup_not_unique")
    compact = matches[0]
    expected_format = [
        "atom_index",
        "residue_position",
        "native_resname",
        "native_atom_name",
    ]
    if compact["native_identity_row_format"] != expected_format:
        raise NativeIdentityError("native_identity_row_format_invalid")
    raw_rows = [
        dict(zip(expected_format, values)) for values in compact["native_identity_rows"]
    ]
    rows, unresolved = _build_atom_rows(
        configuration, sequence, compact["capture_lifecycle"], raw_rows
    )
    if unresolved != compact["unresolved_projections"]:
        raise NativeIdentityError("unresolved_projection_ne_derived")
    return {**compact, "atom_identity_rows": rows}


def heavy_projection_for(configuration: str, sequence: str) -> dict[str, Any]:
    """Expose proven heavy rows and unresolved pairs without guessing aliases."""

    context = native_identity_for(configuration, sequence)
    proven = [
        {
            "atom_index": row["atom_index"],
            "residue_position": row["residue_position"],
            "canonical_resname": row["canonical_resname"],
            "canonical_atom_name": row["canonical_atom_name"],
        }
        for row in context["atom_identity_rows"]
        if row["projection_status"] == "EXACT_NATIVE_NAME_PROJECTION"
    ]
    return {
        "schema": "mono-aa-native-heavy-projection-v0.1",
        "context_id": context["context_id"],
        "complete": context["heavy_projection_complete"],
        "proven_rows": proven,
        "unresolved_projections": context["unresolved_projections"],
        "hydrogens_preserved_in_identity_contract": True,
        "status": "INPUT_PROJECTION_ONLY_NOT_AA_PREP",
    }


def main() -> int:
    expected = render_expected_contract_bytes()
    if not CONTRACT_PATH.exists():
        raise NativeIdentityError("contract_file_missing")
    actual = CONTRACT_PATH.read_bytes()
    validate_contract_bytes(actual)
    if actual != expected:
        raise NativeIdentityError("contract_file_ne_renderer")
    result = {
        "status": STATUS,
        "contract_sha256": _sha256(actual),
        "context_count": 12,
        "aa_preparation_authorized": False,
    }
    print(json.dumps(result, sort_keys=True, separators=(",", ":")))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
