#!/usr/bin/env python3
"""Fixed heavy-atom monomer starts; preparation only, never MD or GROMACS.

The six-start table is from protocol v2 section 3. Geometry is constructed with
the inspected PeptideBuilder 1.1.0 interface, then measured from coordinates.
No AA force-field name enters coordinate construction. Protonation, solvent,
mapping and simulation input validation are deliberately subsequent steps.
"""
from __future__ import annotations

import argparse
import hashlib
import inspect
import io
import json
import math
from pathlib import Path

SEQUENCES = ("KFF", "FKF", "FFK", "KWW", "WKW", "WWK")
CONFIGURATIONS = ("AA-C", "AA-F", "M2", "M3-k0", "M3-k25", "M3-k50", "M3-k75")
SOURCE_PROTOCOL_SHA256 = "aa17afdf315c309ec3ee396dc5a9e0f5d06e17df56822f4dc1a82546ba7c2e78"
EXPECTED_LIBRARY_SHA256 = {
    "Geometry.py": "b02d94d28d22d0f94969be0d22c65972be8d8d74c15365584242828fad22d80b",
    "PeptideBuilder.py": "9c823acbc187dd1e191d37b236b3c189bb99f2e9ea310f3041dc4eb328bf3c5f",
}
ROTAMERS = {"g-": -60.0, "g+": 60.0, "t": 180.0}
# label, backbone, phi, psi, aromatic-1 chi1, aromatic-2 chi1, K chi1
START_ROWS = (
    ("s1", "beta", -120.0, 130.0, "g-", "t", "t"),
    ("s2", "beta", -120.0, 130.0, "t", "g+", "g-"),
    ("s3", "PPII", -75.0, 145.0, "g+", "g-", "t"),
    ("s4", "PPII", -75.0, 145.0, "g-", "g+", "g-"),
    ("s5", "alphaR", -65.0, -40.0, "t", "g-", "t"),
    ("s6", "alphaR", -65.0, -40.0, "g+", "t", "g-"),
)
EXPECTED_ATOMS = {
    "K": ("N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"),
    "F": ("N", "CA", "C", "O", "CB", "CG", "CD1", "CE1", "CD2", "CE2", "CZ"),
    "W": ("N", "CA", "C", "O", "CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"),
}
CHI_ATOMS = {
    "F": (("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")),
    "W": (("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")),
    "K": (("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD"),
          ("CB", "CG", "CD", "CE"), ("CG", "CD", "CE", "NZ")),
}
RESNAME = {"K": "LYS", "F": "PHE", "W": "TRP"}
ANGLE_TOLERANCE_DEG = {"unrounded": 1e-4, "pdb_roundtrip": 0.25}


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def circular_error(a: float, b: float) -> float:
    return abs((a - b + 180.0) % 360.0 - 180.0)


def start_spec(sequence: str, label: str) -> dict:
    if sequence not in SEQUENCES:
        raise ValueError("sequence_not_in_fixed_panel")
    rows = [r for r in START_ROWS if r[0] == label]
    if len(rows) != 1:
        raise ValueError("start_not_in_fixed_s1_s6")
    _, state, phi, psi, a1, a2, k1 = rows[0]
    aromatic = iter((a1, a2))
    residues = []
    for i, aa in enumerate(sequence):
        chi = ([ROTAMERS[k1], 180.0, 180.0, 180.0] if aa == "K" else
               [ROTAMERS[next(aromatic)], 90.0 if aa == "F" else
                (-90.0 if int(label[1:]) % 2 else 90.0)])
        residues.append({"resid": i + 1, "one_letter": aa,
                         "phi": None if i == 0 else phi,
                         "psi": None if i == len(sequence) - 1 else psi,
                         "omega_to_next": None if i == len(sequence) - 1 else 180.0,
                         "chi": chi})
    return {"sequence": sequence, "start": label, "backbone_state": state,
            "builder_phi": phi, "builder_psi_im1": psi, "builder_omega": 180.0,
            "residues": residues}


def environment_evidence() -> dict:
    import Bio
    import PeptideBuilder
    from PeptideBuilder import Geometry
    import importlib
    builder = importlib.import_module("PeptideBuilder.PeptideBuilder")
    if PeptideBuilder.__version__ != "1.1.0" or Bio.__version__ != "1.87":
        raise RuntimeError("inspected_builder_versions_required")
    paths = {"Geometry.py": Path(inspect.getfile(Geometry)),
             "PeptideBuilder.py": Path(inspect.getfile(builder))}
    files = {name: {"path": str(path), "sha256": sha256(path.read_bytes())}
             for name, path in paths.items()}
    if any(files[name]["sha256"] != expected for name, expected in EXPECTED_LIBRARY_SHA256.items()):
        raise RuntimeError("inspected_builder_source_sha_required")
    return {"PeptideBuilder": PeptideBuilder.__version__, "Bio": Bio.__version__,
            "library_files": files}


def build_structure(sequence: str, label: str):
    import PeptideBuilder
    from PeptideBuilder import Geometry
    spec = start_spec(sequence, label)
    # Fail closed if the inspected API is not present; no fallback defaults.
    environment_evidence()
    structure = None
    for residue in spec["residues"]:
        aa = residue["one_letter"]
        geo = Geometry.geometry(aa)
        required = {"phi", "psi_im1", "omega", "N_CA_CB_CG_diangle",
                    "CA_CB_CG_CD1_diangle", "CA_CB_CG_CD2_diangle"} if aa in "FW" else {
                        "phi", "psi_im1", "omega", "N_CA_CB_CG_diangle",
                        "CA_CB_CG_CD_diangle", "CB_CG_CD_CE_diangle", "CG_CD_CE_NZ_diangle"}
        if not required.issubset(vars(geo)):
            raise RuntimeError("builder_geometry_attribute_missing")
        geo.phi = spec["builder_phi"]
        geo.psi_im1 = spec["builder_psi_im1"]
        geo.omega = spec["builder_omega"]
        geo.inputRotamers(residue["chi"])
        if structure is None:
            structure = PeptideBuilder.initialize_res(geo)
        else:
            PeptideBuilder.add_residue(structure, geo)
    PeptideBuilder.add_terminal_OXT(structure)
    return structure


def pdb_bytes(structure) -> bytes:
    from Bio.PDB import PDBIO
    stream = io.StringIO()
    writer = PDBIO()
    writer.set_structure(structure)
    writer.save(stream, preserve_atom_numbering=False)
    return stream.getvalue().encode("ascii")


def parse_pdb(data: bytes):
    from Bio.PDB import PDBParser
    return PDBParser(QUIET=True).get_structure("fixed_start", io.StringIO(data.decode("ascii")))


def dihedral(atoms) -> float:
    from Bio.PDB.vectors import calc_dihedral
    result = math.degrees(calc_dihedral(*(a.get_vector() for a in atoms)))
    if not math.isfinite(result):
        raise ValueError("dihedral_nonfinite")
    return result


def measure_torsions(structure, sequence: str) -> list[dict]:
    residues = list(structure[0]["A"].get_residues())
    if len(residues) != len(sequence):
        raise ValueError("residue_count_mismatch")
    output = []
    for i, (r, aa) in enumerate(zip(residues, sequence)):
        phi = None if i == 0 else dihedral((residues[i - 1]["C"], r["N"], r["CA"], r["C"]))
        psi = None if i == len(residues) - 1 else dihedral((r["N"], r["CA"], r["C"], residues[i + 1]["N"]))
        omega = None if i == len(residues) - 1 else dihedral((r["CA"], r["C"], residues[i + 1]["N"], residues[i + 1]["CA"]))
        output.append({"resid": i + 1, "one_letter": aa, "phi": phi, "psi": psi,
                       "omega_to_next": omega,
                       "chi": [dihedral(tuple(r[n] for n in names)) for names in CHI_ATOMS[aa]]})
    return output


def structural_diagnostics(structure, sequence: str) -> dict:
    import numpy as np
    residues = list(structure[0]["A"].get_residues())
    if len(residues) != len(sequence):
        raise ValueError("residue_count_mismatch")
    bonds = []
    chirality = []
    indexed_atoms = {}
    for i, (r, aa) in enumerate(zip(residues, sequence)):
        expected = set(EXPECTED_ATOMS[aa]) | ({"OXT"} if i == len(sequence) - 1 else set())
        if r.resname != RESNAME[aa] or {a.name for a in r} != expected:
            raise ValueError("heavy_atom_inventory_mismatch")
        if any(a.element not in ("C", "N", "O") for a in r):
            raise ValueError("nonheavy_atom_present")
        for atom in r:
            if not np.all(np.isfinite(atom.coord)):
                raise ValueError("coordinate_nonfinite")
            indexed_atoms[(i + 1, atom.name)] = atom
        n, c, cb = (r[name].coord - r["CA"].coord for name in ("N", "C", "CB"))
        volume = float(np.dot(np.cross(n, c), cb))
        # For the actual inspected PB L-residue ordering N,C,CB this is positive.
        chirality.append({"resid": i + 1, "signed_volume_A3_N_C_CB": volume,
                          "L_gate": volume > 1.0})
        pairs = [("N", "CA", 1.46), ("CA", "C", 1.52), ("C", "O", 1.23),
                 ("CA", "CB", 1.52), ("CB", "CG", 1.52 if aa == "K" else 1.50)]
        if aa == "K":
            pairs += [("CG", "CD", 1.52), ("CD", "CE", 1.46), ("CE", "NZ", 1.33)]
        elif aa == "F":
            pairs += [("CG", "CD1", 1.39), ("CG", "CD2", 1.39), ("CD1", "CE1", 1.39),
                      ("CD2", "CE2", 1.39), ("CE1", "CZ", 1.39), ("CE2", "CZ", 1.39)]
        else:
            pairs += [("CG", "CD1", 1.37), ("CG", "CD2", 1.43), ("CD1", "NE1", 1.38),
                      ("NE1", "CE2", 1.37), ("CD2", "CE2", 1.40), ("CD2", "CE3", 1.40),
                      ("CE2", "CZ2", 1.40), ("CE3", "CZ3", 1.40),
                      ("CZ2", "CH2", 1.40), ("CZ3", "CH2", 1.40)]
        if i == len(sequence) - 1:
            pairs += [("C", "OXT", 1.23)]
        for a, b, expected_length in pairs:
            actual = float(np.linalg.norm(r[a].coord - r[b].coord))
            bonds.append({"a": [i + 1, a], "b": [i + 1, b], "distance_A": actual,
                          "builder_reference_A": expected_length,
                          "within_0_10_A": abs(actual - expected_length) <= 0.10})
        if i:
            previous = residues[i - 1]
            actual = float(np.linalg.norm(previous["C"].coord - r["N"].coord))
            bonds.append({"a": [i, "C"], "b": [i + 1, "N"], "distance_A": actual,
                          "builder_reference_A": 1.33, "within_0_10_A": abs(actual - 1.33) <= 0.10})
    # Exclude graph distances 1 and 2. Close nonbonded pairs are preparation
    # diagnostics, not a claim of an equilibrated or force-field-valid start.
    adjacency = {key: set() for key in indexed_atoms}
    for b in bonds:
        a, z = tuple(b["a"]), tuple(b["b"])
        adjacency[a].add(z)
        adjacency[z].add(a)
    keys = list(indexed_atoms)
    close = []
    minimum = None
    for j, a in enumerate(keys):
        excluded = adjacency[a] | {n for x in adjacency[a] for n in adjacency[x]}
        for b in keys[j + 1:]:
            if b in excluded:
                continue
            distance = float(np.linalg.norm(indexed_atoms[a].coord - indexed_atoms[b].coord))
            if minimum is None or distance < minimum["distance_A"]:
                minimum = {"a": list(a), "b": list(b), "distance_A": distance}
            if distance < 1.20:
                close.append({"a": list(a), "b": list(b), "distance_A": distance})
    return {"units": "angstrom", "chirality": chirality, "bond_and_ring_closure": bonds,
            "structural_integrity_pass": all(c["L_gate"] for c in chirality) and
                                         all(b["within_0_10_A"] for b in bonds),
            "nonbonded_exclusions": "bond_graph_distance_le_2",
            "nonbonded_minimum": minimum, "nonbonded_pairs_below_1_20_A": close,
            "clash_status": "NEEDS_PREPARATION_REVIEW" if close else "NO_PAIR_BELOW_1_20_A",
            "not_evidence_of_energy_minimum_or_equilibration": True}


def coordinate_report(structure, sequence: str, label: str, *, rounded: bool) -> dict:
    spec = start_spec(sequence, label)
    measured = measure_torsions(structure, sequence)
    tolerance = ANGLE_TOLERANCE_DEG["pdb_roundtrip" if rounded else "unrounded"]
    errors = []
    for target, actual in zip(spec["residues"], measured):
        for key in ("phi", "psi", "omega_to_next"):
            if target[key] is None:
                if actual[key] is not None:
                    raise ValueError("undefined_terminal_torsion_not_missing")
            else:
                errors.append({"resid": target["resid"], "angle": key,
                               "circular_error_deg": circular_error(actual[key], target[key])})
        for j, (a, b) in enumerate(zip(actual["chi"], target["chi"]), 1):
            errors.append({"resid": target["resid"], "angle": f"chi{j}",
                           "circular_error_deg": circular_error(a, b)})
    geometry = structural_diagnostics(structure, sequence)
    return {"measured_torsions_deg": measured, "target_error_deg": errors,
            "torsion_tolerance_deg": tolerance,
            "torsion_pass": all(e["circular_error_deg"] <= tolerance for e in errors),
            "geometry": geometry,
            "pass": all(e["circular_error_deg"] <= tolerance for e in errors) and
                    geometry["structural_integrity_pass"]}


def prepare_one(sequence: str, label: str) -> tuple[bytes, dict]:
    structure = build_structure(sequence, label)
    data = pdb_bytes(structure)
    report = {"sequence": sequence, "start": label, "target": start_spec(sequence, label),
              "construction_gate_scope": "atom_inventory_torsions_L_chirality_bond_ring_integrity_only",
              "heavy_atom_pdb_sha256": sha256(data),
              "same_coordinate_source_for_configurations": list(CONFIGURATIONS),
              "unrounded": coordinate_report(structure, sequence, label, rounded=False),
              "pdb_roundtrip": coordinate_report(parse_pdb(data), sequence, label, rounded=True),
              "hydrogens_protonation_box_solvent_mapping": "NOT_BUILT"}
    report["pass"] = report["unrounded"]["pass"] and report["pdb_roundtrip"]["pass"]
    report["requires_nonbonded_preparation_review"] = bool(
        report["pdb_roundtrip"]["geometry"]["nonbonded_pairs_below_1_20_A"])
    if not report["pass"]:
        raise ValueError("constructed_geometry_gate_failed:" + json.dumps(report, sort_keys=True))
    return data, report


def generate(out: Path, protocol: Path, protocol_sha: str, authorization: Path) -> dict:
    """Fresh-root-only preparation, requiring a root-reviewed explicit PREP GO."""
    if out.exists():
        raise ValueError("output_root_already_exists")
    protocol_actual = sha256(protocol.read_bytes())
    if protocol_actual != protocol_sha or protocol_actual != SOURCE_PROTOCOL_SHA256:
        raise ValueError("protocol_sha_mismatch")
    own_sha = sha256(Path(__file__).read_bytes())
    auth = json.loads(authorization.read_text(encoding="utf-8"))
    expected = {"type": "MONO_START_PREP_GO", "authorizer": "Codex",
                "generator_sha256": own_sha, "protocol_sha256": protocol_actual,
                "sequences": list(SEQUENCES), "starts": [r[0] for r in START_ROWS],
                "output_root": str(out.resolve()), "no_md": True, "no_gromacs": True}
    if any(auth.get(key) != value for key, value in expected.items()):
        raise ValueError("preparation_authorization_binding_mismatch")
    # Build and check all entries in memory before making any output directory.
    prepared = [(s, row[0], *prepare_one(s, row[0])) for s in SEQUENCES for row in START_ROWS]
    manifest = {"status": "HEAVY_ATOM_STARTS_PREPARED_NOT_SIMULATION_INPUTS",
                "protocol_sha256": protocol_actual, "generator_sha256": own_sha,
                "authorization_sha256": sha256(authorization.read_bytes()),
                "environment": environment_evidence(), "n_starts": len(prepared), "entries": []}
    out.mkdir(parents=False, exist_ok=False)
    for sequence, label, data, report in prepared:
        stem = f"{sequence}_{label}"
        pdb_path = out / f"{stem}.pdb"
        report_path = out / f"{stem}.geometry.json"
        pdb_path.write_bytes(data)
        report_data = (json.dumps(report, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8")
        report_path.write_bytes(report_data)
        manifest["entries"].append({"sequence": sequence, "start": label,
                                    "pdb": pdb_path.name, "pdb_sha256": sha256(data),
                                    "report": report_path.name, "report_sha256": sha256(report_data),
                                    "clash_status": report["pdb_roundtrip"]["geometry"]["clash_status"]})
    manifest_data = (json.dumps(manifest, indent=2, sort_keys=True, ensure_ascii=False) + "\n").encode("utf-8")
    (out / "MANIFEST.json").write_bytes(manifest_data)
    for path in out.iterdir():
        path.chmod(0o444)
    return {"status": manifest["status"], "n_starts": len(prepared),
            "manifest_sha256": sha256(manifest_data), "output_root": str(out.resolve())}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    sub.add_parser("environment", help="Read-only inspected-library evidence")
    emit = sub.add_parser("emit", help="Construct one candidate in memory; JSON to stdout, no files")
    emit.add_argument("--sequence", choices=SEQUENCES, required=True)
    emit.add_argument("--start", choices=[r[0] for r in START_ROWS], required=True)
    gen = sub.add_parser("generate", help="New-root-only 36 starts; explicit preparation GO required")
    gen.add_argument("--out", type=Path, required=True)
    gen.add_argument("--protocol", type=Path, required=True)
    gen.add_argument("--protocol-sha256", required=True)
    gen.add_argument("--authorization-json", type=Path, required=True)
    args = parser.parse_args()
    if args.command == "environment":
        result = environment_evidence()
    elif args.command == "emit":
        data, report = prepare_one(args.sequence, args.start)
        result = {"pdb": data.decode("ascii"), "report": report}
    else:
        result = generate(args.out, args.protocol, args.protocol_sha256, args.authorization_json)
    print(json.dumps(result, indent=2, sort_keys=True, ensure_ascii=False))


if __name__ == "__main__":
    main()
