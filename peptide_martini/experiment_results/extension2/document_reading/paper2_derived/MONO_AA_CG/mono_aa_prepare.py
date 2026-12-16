#!/usr/bin/env python3
"""Narrow AA preparation candidate, never a production or NVT/NPT launcher.

Default CLI only prints an input/command plan. Execution needs a separate
root-owned preparation authorization bound to the plan and this program.
Source captures, canonical starts, protocol and existing mapper are read only.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
from decimal import Decimal
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import socket
import subprocess

HERE = Path(__file__).resolve().parent
PROTOCOL = HERE.parent.parent / "paper2_single_peptide_AA_and_CG_strength_scan_preread_note_v2_2026-10-05.md"
PROTOCOL_SHA = "aa17afdf315c309ec3ee396dc5a9e0f5d06e17df56822f4dc1a82546ba7c2e78"
STARTS_SHA = "83ddcf2594356ed8880f6063d7db358ae6bb6356d0bda5794712c87c51ab19b4"
AA_SOURCE_SHA = "37ddc1eb1083c04f1b6d1611a27184f767c7c13a371773906d4e458b2a4c67a4"
TOOL_SOURCE_SHA = "1c9a0266503241a5ac33c6294b54f51fe1e949634432e8de8aff2b49918395a3"
WATER_SOURCE_SHA = "641e3043da1d80576d868d8d3c9981fdda8b44b9dc09235b64df3327a256223b"
WATER_SEED_SHA = "dcb2c65552058a5083fddc5a4bb3187b1eac6c46e3acf038643ec2ec9f147620"
NOT_YET_BOUND = "__NOT_YET_BOUND__"
# These two observed contracts deliberately remain unbound.  No preparation
# execution may occur until a separate, narrow pdb2gmx qualification records
# the real terminal menu and AMBER19SB/OPC generated ion include.
PDB2GMX_MENU_CONTRACT_SHA256 = NOT_YET_BOUND
AMBER_ION_INCLUDE_CONTRACT_SHA256 = NOT_YET_BOUND
AUTH_SCHEMA = "mono-aa-preparation-authorization-v0.2"
AUTH_ACTION = "RUN_ONE_AA_PREPARATION_THROUGH_EM_ONLY"
AUTH_STATUS = "AUTHORIZED_FOR_ONE_AA_PREPARATION_ONLY"
PREPARE_STAGES = ("pdb2gmx", "box", "solvation", "ion_tpr", "ions", "em_tpr",
                  "effective_topology", "energy_minimization")
SEQUENCES = ("KFF", "FKF", "FFK", "KWW", "WKW", "WWK")
CONFIGS = {
    "AA-C": {"ff": "charmm36-feb2026", "water": "tip3p", "ion_file": "ions.itp",
             "positive": "SOD", "negative": "CLA",
             "positive_atom_type": "SOD", "negative_atom_type": "CLA",
             "rc": "1.2", "disp": "no",
             "modifier": "Force-switch", "switch": "1.0", "c_oxygens": ["OT1", "OT2"]},
    "AA-F": {"ff": "amber19sb", "water": "opc", "ion_file": "ions_opc.itp",
             # genion requires molecule names (NA/CL), never atom types.
             "positive": "NA", "negative": "CL",
             "positive_atom_type": "Na+_opc", "negative_atom_type": "Cl-_opc",
             "rc": "1.0", "disp": "EnerPres",
             "modifier": None, "switch": None, "c_oxygens": ["O", "OXT"]},
}
RESIDUES = {"K": "LYS", "F": "PHE", "W": "TRP"}


class PrepError(RuntimeError):
    pass


def require(condition, message):
    if not condition:
        raise PrepError(message)


def sha_bytes(data):
    return hashlib.sha256(data).hexdigest()


def sha_file(path):
    return sha_bytes(Path(path).read_bytes())


def json_bytes(value):
    return (json.dumps(value, sort_keys=True, ensure_ascii=False, indent=2) + "\n").encode()


def canonical_json(value):
    try:
        return (json.dumps(value, sort_keys=True, ensure_ascii=False,
                           separators=(",", ":"), allow_nan=False) + "\n").encode()
    except (TypeError, ValueError) as exc:
        raise PrepError("canonical_json_invalid") from exc


def _no_duplicate_pairs(pairs):
    result = {}
    for key, value in pairs:
        require(key not in result, "json_duplicate_key:" + key)
        result[key] = value
    return result


def parse_canonical_json(raw):
    try:
        value = json.loads(raw.decode("utf-8"), object_pairs_hook=_no_duplicate_pairs,
                           parse_constant=lambda token: (_ for _ in ()).throw(
                               PrepError("json_nonfinite:" + token)))
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise PrepError("authorization_json_invalid") from exc
    require(isinstance(value, dict) and raw == canonical_json(value),
            "authorization_not_exact_canonical")
    return value


def exact_regular_file_set(root, expected, role):
    """Require an exact, symlink-free file tree rather than only listed hashes."""
    root = Path(root)
    require(root.is_dir() and not root.is_symlink(), role + "_root_not_directory")
    actual = set()
    for path in root.rglob("*"):
        require(not path.is_symlink(), role + "_tree_symlink:" + str(path))
        if path.is_file():
            actual.add(path.relative_to(root).as_posix())
        else:
            require(path.is_dir(), role + "_tree_special:" + str(path))
    require(actual == set(expected), role + "_file_set_ne")
    return actual


def checked_relative(root, name):
    root = Path(root)
    p = Path(name)
    require(not p.is_absolute() and ".." not in p.parts, "relative_path_escape")
    target = root / p
    cursor = root
    require(not cursor.is_symlink(), "source_symlink_component:" + name)
    for part in p.parts:
        cursor = cursor / part
        require(not cursor.is_symlink(), "source_symlink_component:" + name)
    require(target.is_file(), "source_not_regular:" + name)
    require(target.resolve().is_relative_to(root.resolve()), "source_path_escape")
    return target


def verify_sources(base=HERE, protocol=PROTOCOL):
    """Verify captured bytes, not a claim that a runtime consumed them."""
    require(sha_file(protocol) == PROTOCOL_SHA, "protocol_sha")
    starts_root = base / "starts_v0_1"
    require(sha_file(starts_root / "MANIFEST.json") == STARTS_SHA, "starts_manifest_sha")
    starts = json.loads((starts_root / "MANIFEST.json").read_text())
    require(len(starts["entries"]) == 36, "starts_count")
    require({(e["sequence"], e["start"]) for e in starts["entries"]} ==
            {(s, f"s{i}") for s in SEQUENCES for i in range(1, 7)}, "starts_identity")
    for e in starts["entries"]:
        for name, digest in ((e["pdb"], e["pdb_sha256"]), (e["report"], e["report_sha256"])):
            require(sha_file(checked_relative(starts_root, name)) == digest, "start_source_sha:" + name)
    exact_regular_file_set(starts_root,
                           {"MANIFEST.json", *(name for e in starts["entries"]
                                                for name in (e["pdb"], e["report"]))},
                           "starts")
    aa = base / "aa_source_capture_v0_1"
    require(sha_file(aa / "MANIFEST.json") == AA_SOURCE_SHA, "aa_manifest_sha")
    aa_manifest = json.loads((aa / "MANIFEST.json").read_text())
    fm = aa / aa_manifest["file_digest_manifest"]["relpath"]
    require(sha_file(fm) == aa_manifest["file_digest_manifest"]["sha256"], "aa_files_manifest_sha")
    aa_files = []
    for line in fm.read_text().splitlines():
        digest, name = line.split(None, 1)
        name = name.lstrip(" *")
        require(name not in aa_files, "aa_source_duplicate_path:" + name)
        aa_files.append(name)
        require(sha_file(checked_relative(aa, name)) == digest, "aa_source_sha:" + name)
    require(len(aa_files) == aa_manifest["file_digest_manifest"]["row_count"],
            "aa_source_row_count")
    exact_regular_file_set(aa, {"MANIFEST.json", fm.name, *aa_files}, "aa_source")
    tool_root = base / "tool_source_capture_v0_1"
    require(sha_file(tool_root / "MANIFEST.json") == TOOL_SOURCE_SHA,
            "tool_manifest_sha")
    tool = json.loads((tool_root / "MANIFEST.json").read_text())
    tool_files = []
    for e in tool["files"]:
        require(e["path"] not in tool_files, "tool_source_duplicate_path")
        tool_files.append(e["path"])
        require(sha_file(checked_relative(tool_root, e["path"])) == e["sha256"], "tool_source_sha")
    exact_regular_file_set(tool_root, {"MANIFEST.json", *tool_files}, "tool_source")
    water_root = base / "aa_water_seed_capture_v0_1"
    require(sha_file(water_root / "MANIFEST.json") == WATER_SOURCE_SHA,
            "water_manifest_sha")
    water = json.loads((water_root / "MANIFEST.json").read_text())
    require(water.get("local_path") == "spc216.gro"
            and water.get("local_sha256") == WATER_SEED_SHA
            and water.get("source_sha256_before") == WATER_SEED_SHA
            and water.get("source_sha256_after") == WATER_SEED_SHA
            and water.get("same_tool_capture_manifest_sha256") == TOOL_SOURCE_SHA
            and water.get("gmx_sha256_before") == tool.get("gmx_binary_sha256")
            and water.get("gmx_sha256_after") == tool.get("gmx_binary_sha256"),
            "water_manifest_cross_binding")
    seed = checked_relative(water_root, "spc216.gro")
    require(seed.stat().st_size == water.get("bytes") and sha_file(seed) == WATER_SEED_SHA,
            "water_seed_bytes")
    exact_regular_file_set(water_root, {"MANIFEST.json", "spc216.gro"}, "water_source")
    return {"starts": starts, "aa": aa_manifest, "tool": tool, "water": water,
            "tool_manifest_sha256": TOOL_SOURCE_SHA,
            "water_manifest_sha256": WATER_SOURCE_SHA,
            "water_seed_sha256": WATER_SEED_SHA,
            "aa_files_manifest_sha256": sha_file(fm)}


def parse_gro(text, allow_unboxed=False):
    lines = text.splitlines()
    require(len(lines) >= 3, "gro_short")
    n = int(lines[1].strip())
    require(len(lines) == n + 3, "gro_count")
    atoms = []
    for line in lines[2:2+n]:
        require(len(line) >= 44, "gro_atom_short")
        xyz = tuple(float(line[k:k+8]) for k in (20, 28, 36))
        require(all(math.isfinite(x) for x in xyz), "gro_nonfinite")
        atoms.append({"resid": int(line[:5]), "resname": line[5:10].strip(),
                      "name": line[10:15].strip(), "id": int(line[15:20]), "xyz": xyz})
    box = tuple(float(x) for x in lines[-1].split())
    require(len(box) == 3 and all(math.isfinite(x) for x in box), "cubic_gro_box_required")
    if allow_unboxed and all(x == 0 for x in box):
        return atoms, box
    require(all(x > 0 for x in box), "cubic_gro_box_required")
    require(max(box) - min(box) < 1e-7, "cubic_gro_box_required")
    return atoms, box


def render_gro(title, atoms, box):
    rows = [title, str(len(atoms))]
    for i, a in enumerate(atoms, 1):
        require(i < 100000 and a["resid"] < 100000, "gro_index_overflow")
        x, y, z = a["xyz"]
        rows.append(f'{a["resid"]:5d}{a["resname"]:<5.5s}{a["name"]:>5.5s}{i:5d}'
                    f'{x:8.3f}{y:8.3f}{z:8.3f}')
    rows.append(" ".join(f"{b:.8f}" for b in box))
    return "\n".join(rows) + "\n"


def norm(v):
    length = math.sqrt(sum(x*x for x in v))
    require(length > 1e-8, "degenerate_water_geometry")
    return tuple(x/length for x in v)


def water_geometry_from_itp(text):
    """Only the rigid, real captured TIP3P/OPC definitions are supported."""
    section = ""
    settles = []
    sites = []
    for line in text.splitlines():
        line = line.split(";", 1)[0].strip()
        if line.startswith("["):
            section = line.strip("[] ").lower()
        elif line and not line.startswith("#"):
            if section == "settles":
                settles.append(line.split())
            elif section == "virtual_sites3":
                sites.append(line.split())
    require(len(settles) == 1 and settles[0][:2] == ["1", "1"], "water_settles_unsupported")
    oh, hh = map(float, settles[0][2:4])
    require(0 < hh < 2*oh, "water_geometry_invalid")
    if sites:
        require(len(sites) == 1 and sites[0][:5] == ["4", "1", "2", "3", "1"], "opc_vsite_unsupported")
        ab = tuple(map(float, sites[0][5:7]))
    else:
        ab = None
    return oh, hh, ab


def adapt_solvent_box(source_gro, water_itp):
    """Preserve a bound three-site seed box's O positions/orientations.

    OH/HH geometry and OPC's fourth site are constructed from captured ITP,
    never copied from an unbound default spc216 or mislabeled as SPC/OPC.
    """
    atoms, box = parse_gro(source_gro)
    oh, hh, ab = water_geometry_from_itp(water_itp)
    require(len(atoms) % 3 == 0, "solvent_seed_not_three_site")
    output = []
    for i in range(0, len(atoms), 3):
        aa = atoms[i:i+3]
        require(len({a["resid"] for a in aa}) == 1 and len({a["resname"] for a in aa}) == 1,
                "water_seed_residue_ambiguous")
        require([a["name"] for a in aa] == ["OW", "HW1", "HW2"], "water_seed_names")
        o = aa[0]["xyz"]
        vecs = [tuple(a["xyz"][j]-o[j] for j in range(3)) for a in aa[1:]]
        # Whole each original O-H bond by the actual solvent seed box.
        vecs = [tuple(v[j]-round(v[j]/box[j])*box[j] for j in range(3)) for v in vecs]
        bis = norm(tuple(vecs[0][j]+vecs[1][j] for j in range(3)))
        diff = tuple(vecs[0][j]-vecs[1][j] for j in range(3))
        projection = sum(diff[j]*bis[j] for j in range(3))
        side = norm(tuple(diff[j]-projection*bis[j] for j in range(3)))
        half = hh/2
        along = math.sqrt(oh*oh-half*half)
        h1 = tuple(o[j]+along*bis[j]+half*side[j] for j in range(3))
        h2 = tuple(o[j]+along*bis[j]-half*side[j] for j in range(3))
        coords = [o, h1, h2]
        if ab is not None:
            coords.append(tuple(o[j]+ab[0]*(h1[j]-o[j])+ab[1]*(h2[j]-o[j]) for j in range(3)))
        for name, xyz in zip(("OW", "HW1", "HW2", "MW"), coords):
            output.append({"resid": i//3+1, "resname": "SOL", "name": name, "xyz": xyz})
    return render_gro("bound solvent geometry projected from captured water ITP", output, box)


def em_mdp(config, amber_modifier):
    c = CONFIGS[config]
    modifier = c["modifier"] or amber_modifier
    require(modifier in ("Potential-shift", "None") if config == "AA-F" else modifier == "Force-switch",
            "amber_modifier_binding_required")
    # EM-only engineering choices approved for candidate preparation by root.
    pairs = [("integrator", "steep"), ("nsteps", "50000"), ("emtol", "1000"), ("emstep", "0.001"),
             ("pbc", "xyz"), ("cutoff-scheme", "Verlet"), ("nstlist", "20"),
             ("verlet-buffer-tolerance", "0.005"), ("coulombtype", "PME"), ("rcoulomb", c["rc"]),
             ("vdwtype", "Cut-off"), ("vdw-modifier", modifier), ("rvdw", c["rc"]),
             ("DispCorr", c["disp"]), ("constraints", "h-bonds"), ("constraint-algorithm", "lincs"),
             ("lincs-order", "4"), ("lincs-iter", "1"), ("tcoupl", "no"), ("pcoupl", "no")]
    if c["switch"]:
        pairs.append(("rvdw-switch", c["switch"]))
    return "; candidate preparation only; no production parameters or temperature sampling\n" + "".join(
        f"{k} = {v}\n" for k, v in pairs)


def molecule_counts(text):
    result = {}
    section = ""
    for line in text.splitlines():
        line = line.split(";", 1)[0].strip()
        if line.startswith("["):
            section = line.strip("[] ").lower()
        elif line and not line.startswith("#") and section == "molecules":
            name, count = line.split()
            require(name not in result, "duplicate_molecule_count")
            result[name] = int(count)
    return result


def generated_peptide_topology(run_root):
    """Read generated non-FF include tree only; no force-field name aliases."""
    collected = []
    includes = []
    seen = set()
    def collect(path):
        require(path.resolve().is_relative_to(run_root.resolve()), "generated_include_escape")
        require(not path.is_symlink(), "generated_include_symlink")
        if path in seen:
            return
        seen.add(path)
        for line in path.read_text().splitlines():
            match = re.match(r'^\s*#include\s+"([^"]+)"', line)
            if match:
                name = match[1]
                includes.append(name)
                if ".ff/" not in name:
                    collect(run_root / name)
            else:
                collected.append(line)
    collect(run_root / "topol.top")
    counts = molecule_counts((run_root / "topol.top").read_text())
    require(len(counts) == 1 and list(counts.values()) == [1], "pdb2gmx_molecule_count")
    target = next(iter(counts))
    section = ""
    molecule = None
    atoms, bonds = [], []
    for raw in collected:
        line = raw.split(";", 1)[0].strip()
        if line.startswith("["):
            section = line.strip("[] ").lower()
        elif line and not line.startswith("#"):
            fields = line.split()
            if section == "moleculetype":
                molecule = fields[0]
            elif molecule == target and section == "atoms":
                require(len(fields) >= 8, "generated_atom_fields")
                atoms.append({"id": int(fields[0]), "type": fields[1], "resid": int(fields[2]),
                              "resname": fields[3], "name": fields[4], "charge": fields[6], "mass": fields[7]})
            elif molecule == target and section in ("bonds", "constraints"):
                bonds.append(tuple(map(int, fields[:2])))
    require(atoms and [a["id"] for a in atoms] == list(range(1, len(atoms)+1)), "generated_atom_order")
    return atoms, bonds, includes, target


def naming_receipt(sequence, config, gro, top_atoms, bonds, includes):
    atoms, _ = parse_gro(gro, allow_unboxed=True)
    require(len(atoms) == len(top_atoms), "peptide_coordinate_topology_count")
    for a, t in zip(atoms, top_atoms):
        require((a["id"], a["resid"], a["resname"], a["name"]) ==
                (t["id"], t["resid"], t["resname"], t["name"]), "coordinate_topology_name_order")
    by_res = defaultdict(list)
    for a in top_atoms:
        by_res[a["resid"]].append(a)
    require(sorted(by_res) == [1, 2, 3], "peptide_residue_count")
    for i, letter in enumerate(sequence, 1):
        require({a["resname"] for a in by_res[i]} == {RESIDUES[letter]}, "peptide_residue_names")
        require(len({a["name"] for a in by_res[i]}) == len(by_res[i]), "duplicate_generated_name")
    charge = sum(Decimal(a["charge"]) for a in top_atoms)
    require(abs(charge-Decimal(1)) <= Decimal("0.0001"), "peptide_charge_not_plus_one")
    by_id = {a["id"]: a for a in top_atoms}
    adjacent = defaultdict(set)
    for i, j in bonds:
        require(i in by_id and j in by_id, "bond_atom_unknown")
        adjacent[i].add(j); adjacent[j].add(i)
    def atom(res, name):
        matches = [a for a in by_res[res] if a["name"] == name]
        require(len(matches) == 1, "named_atom_missing:" + name)
        return matches[0]
    n = atom(1, "N")
    nh = [by_id[i]["name"] for i in adjacent[n["id"]] if Decimal(by_id[i]["mass"]) < Decimal(2)]
    require(len(nh) == 3, "n_terminal_not_three_hydrogens")
    kres = sequence.index("K")+1
    nz = atom(kres, "NZ")
    hz = sorted(by_id[i]["name"] for i in adjacent[nz["id"]] if Decimal(by_id[i]["mass"]) < Decimal(2))
    require(hz == ["HZ1", "HZ2", "HZ3"], "lys_not_protonated")
    c = atom(3, "C")
    oxygens = CONFIGS[config]["c_oxygens"]
    for name in oxygens:
        oa = atom(3, name)
        require(oa["id"] in adjacent[c["id"]], "c_terminal_oxygen_not_bonded")
        require(not any(Decimal(by_id[i]["mass"]) < Decimal(2) for i in adjacent[oa["id"]]),
                "c_terminal_protonated")
    require(f'{CONFIGS[config]["ff"]}.ff/forcefield.itp' in includes, "ff_include_wrong")
    require(f'{CONFIGS[config]["ff"]}.ff/{CONFIGS[config]["water"]}.itp' in includes, "water_include_wrong")
    return {"schema": "mono-aa-native-name-receipt-v0.1", "sequence": sequence, "configuration": config,
            "atom_count": len(atoms), "peptide_charge_e": str(charge), "n_terminal_bonded_hydrogens": sorted(nh),
            "lys_hz_names": hz, "c_terminal_oxygens": oxygens, "generated_atoms": top_atoms,
            "generated_bonds": [list(b) for b in bonds], "include_tokens": includes,
            "mapper_alias_closed": False, "mapper_requirement": "native output plus captured RTP/HDB/TDB/ARN must prove aliases; no strip-H fallback"}


def salt_counts(box, peptide_charge=1):
    volume = math.prod(box)
    n_pairs = math.floor(0.15 * 0.602214076 * volume + 0.5)
    require(n_pairs > 0 and peptide_charge == 1, "salt_setup_unsupported")
    return {"salt_pairs": n_pairs, "positive": n_pairs, "negative": n_pairs+1,
            "neutralizing_extra_negative": 1, "volume_nm3": volume,
            "requested_salt_molar": 0.15, "realized_salt_molar": n_pairs/(0.602214076*volume)}


def ion_molecule_contract(text, config):
    """Bind genion molecule names to their real monoatomic atom types."""
    section = ""
    molecule = None
    rows = defaultdict(list)
    for raw in text.splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("["):
            section = line.strip("[] ").lower()
            continue
        fields = line.split()
        if section == "moleculetype":
            require(len(fields) >= 2, "ion_moleculetype_fields")
            molecule = fields[0]
        elif section == "atoms" and molecule is not None:
            require(len(fields) >= 7, "ion_atom_fields")
            rows[molecule].append({"atom_type": fields[1], "residue": fields[3],
                                   "atom_name": fields[4], "charge": fields[6]})
    c = CONFIGS[config]
    expected = ((c["positive"], c["positive_atom_type"], Decimal(1)),
                (c["negative"], c["negative_atom_type"], Decimal(-1)))
    result = {}
    for name, atom_type, charge in expected:
        require(len(rows[name]) == 1, "ion_molecule_not_monoatomic:" + name)
        row = rows[name][0]
        require(row["atom_type"] == atom_type, "ion_atom_type_ne:" + name)
        require(row["residue"] == name and row["atom_name"] == name,
                "ion_residue_or_atom_name_ne:" + name)
        require(Decimal(row["charge"]) == charge, "ion_charge_ne:" + name)
        result[name] = row
    return {"molecules": result, "positive_molecule": c["positive"],
            "negative_molecule": c["negative"],
            "positive_atom_type": c["positive_atom_type"],
            "negative_atom_type": c["negative_atom_type"]}


def patch_ion_include(topology, config):
    c = CONFIGS[config]
    if config == "AA-F":
        # The captured AMBER19SB directory has no generic ions.itp.  Until the
        # real GROMACS-2026 pdb2gmx output is captured, neither a replacement
        # source token nor its menu-dependent output is invented here.
        require(AMBER_ION_INCLUDE_CONTRACT_SHA256 != NOT_YET_BOUND,
                "amber_ion_include_contract_not_yet_bound")
    expected = f'#include "{c["ff"]}.ff/{c["ion_file"]}"'
    includes = re.findall(r'^\s*#include\s+"([^"]*ions[^"/]*\.itp)"\s*$', topology, re.M)
    require(includes == [f'{c["ff"]}.ff/{c["ion_file"]}']
            and topology.count(expected) == 1, "ion_include_ne_bound_contract")
    return topology


def bounded_ion_warning(log):
    """One deliberately bounded net-charge warning, not maxwarn forgiveness."""
    warnings = re.findall(r"WARNING[^\n]*\n(.*?)(?=\n\s*\n|\Z)", log, re.S)
    require(len(warnings) <= 1 and all("non-zero total charge" in w for w in warnings),
            "unregistered_ion_grompp_warning")


def em_quality(log, minimized_gro, peptide_top_atoms, bonds):
    require("LINCS WARNING" not in log.upper(), "em_lincs_warning")
    match = re.search(r"Maximum force\s*=\s*([+\-\d.Ee]+)", log)
    require(match is not None, "em_fmax_missing")
    fmax = float(match[1])
    require(math.isfinite(fmax) and fmax <= 1000, "em_fmax_not_converged")
    energy = re.search(r"Potential Energy\s*=\s*([+\-\d.Ee]+)", log)
    require(energy is not None and math.isfinite(float(energy[1])), "em_energy_nonfinite_or_missing")
    aa, box = parse_gro(minimized_gro)
    n = len(peptide_top_atoms)
    require(len(aa) >= n, "em_atom_count")
    graph = defaultdict(set)
    for i, j in bonds:
        graph[i].add(j); graph[j].add(i)
    heavy = [a["id"] for a in peptide_top_atoms if Decimal(a["mass"]) > Decimal(2)]
    minimum = float("inf")
    for ii, i in enumerate(heavy):
        excluded = graph[i] | {k for j in graph[i] for k in graph[j]} | {i}
        for j in heavy[ii+1:]:
            if j in excluded:
                continue
            disp = [aa[i-1]["xyz"][k]-aa[j-1]["xyz"][k] for k in range(3)]
            disp = [disp[k]-round(disp[k]/box[k])*box[k] for k in range(3)]
            minimum = min(minimum, math.sqrt(sum(x*x for x in disp)))
    require(minimum >= 0.10-1e-12, "unresolved_peptide_heavy_overlap_below_0_10_nm")
    return {"fmax_kj_mol_nm": fmax, "potential_energy": float(energy[1]),
            "minimum_peptide_heavy_nonbonded_nm": minimum, "bond_distance_exclusion": "graph path <= 2",
            "status": "EM_PREPARATION_PASS_NOT_PHYSICAL_VALIDATION_OR_PRODUCTION_READY"}


def source_pins(sources):
    return {
        "protocol_sha256": PROTOCOL_SHA,
        "starts_manifest_sha256": STARTS_SHA,
        "aa_source_manifest_sha256": AA_SOURCE_SHA,
        "aa_files_manifest_sha256": sources["aa_files_manifest_sha256"],
        "tool_manifest_sha256": TOOL_SOURCE_SHA,
        "water_manifest_sha256": WATER_SOURCE_SHA,
        "water_seed_sha256": WATER_SEED_SHA,
        "gmx_binary_sha256": sources["tool"]["gmx_binary_sha256"],
        "pdb2gmx_menu_contract_sha256": PDB2GMX_MENU_CONTRACT_SHA256,
        "amber_ion_include_contract_sha256": AMBER_ION_INCLUDE_CONTRACT_SHA256,
    }


def require_execution_contracts_bound(config):
    require(PDB2GMX_MENU_CONTRACT_SHA256 != NOT_YET_BOUND,
            "pdb2gmx_menu_contract_not_yet_bound")
    if config == "AA-F":
        require(AMBER_ION_INCLUDE_CONTRACT_SHA256 != NOT_YET_BOUND,
                "amber_ion_include_contract_not_yet_bound")


def plan(sequence, start, config, bindings, sources, base=HERE):
    require(sequence in SEQUENCES and start in [f"s{i}" for i in range(1, 7)] and config in CONFIGS, "identity")
    require(set(bindings) == {"gmx", "solvent_seed_gro", "solvent_seed_sha256", "pdb2gmx_stdin", "genion_seed",
                              "amber_vdw_modifier", "box_length_nm"}, "execution_binding_keys")
    require(isinstance(bindings["gmx"], str) and Path(bindings["gmx"]).is_absolute(),
            "gmx_absolute_required")
    require(bindings["gmx"] == sources["tool"]["gmx_binary_path"], "gmx_path_ne_tool_manifest")
    require(type(bindings["genion_seed"]) is int
            and 0 < bindings["genion_seed"] < 2147483647, "genion_seed")
    require(bindings["box_length_nm"] == 4.5, "box_change_requires_protocol_amendment")
    require(isinstance(bindings["pdb2gmx_stdin"], str), "pdb2gmx_stdin_binding")
    require(re.fullmatch(r"(?:\d+\n)*", bindings["pdb2gmx_stdin"]) is not None, "pdb2gmx_stdin_invalid")
    solvent = Path(bindings["solvent_seed_gro"])
    require(solvent.is_absolute() and solvent.is_file() and not solvent.is_symlink(),
            "solvent_seed_missing")
    require(bindings["solvent_seed_sha256"] == WATER_SEED_SHA
            and sha_file(solvent) == WATER_SEED_SHA, "solvent_seed_sha")
    c = CONFIGS[config]
    ff = base / "aa_source_capture_v0_1/sources" / (c["ff"]+".ff")
    water = ff / (c["water"]+".itp")
    ion_contract = ion_molecule_contract((ff / c["ion_file"]).read_text(), config)
    # Validate adaptation before producing any output directory.
    adapted = adapt_solvent_box(solvent.read_text(), water.read_text())
    e = next(x for x in sources["starts"]["entries"] if (x["sequence"], x["start"]) == (sequence, start))
    gmx = bindings["gmx"]
    cmd = lambda *args: [gmx, *args]
    commands = [
        {"stage": "pdb2gmx", "argv": cmd("pdb2gmx", "-f", "canonical.pdb", "-o", "peptide.gro", "-p", "topol.top", "-i", "posre.itp", "-ff", c["ff"], "-water", c["water"], "-ter", "-ignh"), "stdin": bindings["pdb2gmx_stdin"]},
        {"stage": "box", "argv": cmd("editconf", "-f", "peptide.gro", "-o", "box.gro", "-bt", "cubic", "-box", "4.5", "4.5", "4.5", "-c")},
        {"stage": "solvation", "argv": cmd("solvate", "-cp", "box.gro", "-cs", "bound_water.gro", "-o", "solvated.gro", "-p", "topol.top")},
        {"stage": "ion_tpr", "argv": cmd("grompp", "-f", "em.mdp", "-c", "solvated.gro", "-p", "topol.top", "-o", "ions.tpr", "-pp", "ions.processed.top", "-po", "ions.mdout.mdp", "-maxwarn", "1")},
        {"stage": "ions", "argv_template": cmd("genion", "-s", "ions.tpr", "-o", "ions.gro", "-p", "topol.top", "-pname", c["positive"], "-nname", c["negative"], "-np", "<actual-box-salt-pairs>", "-nn", "<salt-pairs+1>", "-seed", str(bindings["genion_seed"])), "stdin": "SOL\n"},
        {"stage": "em_tpr", "argv": cmd("grompp", "-f", "em.mdp", "-c", "ions.gro", "-p", "topol.top", "-o", "em.tpr", "-pp", "em.processed.top", "-po", "em.mdout.mdp")},
        {"stage": "effective_topology", "argv": cmd("dump", "-s", "em.tpr")},
        {"stage": "energy_minimization", "argv": cmd("mdrun", "-s", "em.tpr", "-deffnm", "em", "-ntmpi", "1", "-ntomp", "1", "-nb", "cpu", "-pme", "cpu", "-bonded", "cpu", "-update", "cpu")},
    ]
    result = {"schema": "mono-aa-preparation-plan-v0.2",
              "status": "CANDIDATE_BLOCKED_PENDING_REAL_PDB2GMX_CONTRACTS",
              "sequence": sequence, "start": start, "configuration": config,
              "bindings": json.loads(json.dumps(bindings)),
              "protocol_sha256": PROTOCOL_SHA, "starts_manifest_sha256": STARTS_SHA,
              "canonical_pdb": e["pdb"], "canonical_pdb_sha256": e["pdb_sha256"],
              "source_capture_manifest_sha256": AA_SOURCE_SHA,
              "tool_manifest_sha256": TOOL_SOURCE_SHA,
              "water_manifest_sha256": WATER_SOURCE_SHA,
              "gmx_binary_sha256": sources["tool"]["gmx_binary_sha256"],
              "source_pins": source_pins(sources), "ion_contract": ion_contract,
              "em_mdp": em_mdp(config, bindings["amber_vdw_modifier"]),
              "adapted_solvent_sha256": sha_bytes(adapted.encode()), "commands": commands,
              "prepare_stages": [c["stage"] for c in commands],
              "max_executions_per_authorization": 1, "production_authorized": False,
              "protocol_future_temperature_k": 303, "em_temperature_sampled": False,
              "pending_evidence": ["real terminal menu contract", "real AMBER generated ion include",
                                   "real terminal chemical/naming outputs", "real generated include tree",
                                   "real TPR/dump/MDP values", "full AA naming alias closure for mapper",
                                   "whole-molecule/self-image gate", "NVT/NPT/throughput and production GO"]}
    require(tuple(result["prepare_stages"]) == PREPARE_STAGES, "prepare_stage_order_internal")
    return result


def observed_host_binding():
    boot = Path("/proc/sys/kernel/random/boot_id")
    require(boot.is_file() and not boot.is_symlink(), "host_boot_id_unavailable")
    hostname = socket.gethostname().strip()
    boot_id = boot.read_text().strip()
    require(hostname and re.fullmatch(
        r"[0-9a-fA-F]{8}-[0-9a-fA-F]{4}-[0-9a-fA-F]{4}-"
        r"[0-9a-fA-F]{4}-[0-9a-fA-F]{12}", boot_id) is not None,
            "host_binding_invalid")
    return {"hostname": hostname, "boot_id": boot_id}


def validate_output_root(output, base=HERE):
    raw = Path(output)
    require(raw.is_absolute() and not raw.is_symlink(), "output_root_not_canonical_absolute")
    require(raw.parent.is_dir() and not raw.parent.is_symlink(), "output_parent_not_regular")
    resolved = raw.resolve()
    require(str(raw) == str(resolved), "output_path_has_symlink_or_noncanonical_component")
    require(not resolved.exists(), "fresh_output_root_required")
    base = Path(base).resolve()
    require(resolved != base and not resolved.is_relative_to(base)
            and not base.is_relative_to(resolved), "output_overlaps_source_or_control_root")
    return resolved


def validate_authorization(raw, candidate, output, host_binding):
    authorization = parse_canonical_json(raw)
    expected_keys = {
        "schema", "status", "action", "authorized_by", "authorized_by_source",
        "executed_by", "created_utc", "attempt", "max_executions", "program_sha256",
        "plan_sha256", "output_root", "host_binding", "identity", "seed_binding",
        "source_pins", "allowed_stages", "claim_policy", "automatic_retry",
        "scientific_observables_authorized", "production_authorized",
    }
    require(set(authorization) == expected_keys, "authorization_keys_ne")
    require(authorization["schema"] == AUTH_SCHEMA
            and authorization["status"] == AUTH_STATUS
            and authorization["action"] == AUTH_ACTION, "authorization_schema_status_action_ne")
    for key in ("authorized_by", "authorized_by_source", "created_utc"):
        require(isinstance(authorization[key], str) and authorization[key].strip(),
                "authorization_field_empty:" + key)
    require(authorization["executed_by"] == "Codex", "authorization_executor_ne_Codex")
    require(type(authorization["attempt"]) is int and authorization["attempt"] >= 1,
            "authorization_attempt_invalid")
    require(type(authorization["max_executions"]) is int
            and authorization["max_executions"] == 1, "authorization_max_executions_ne_1")
    require(authorization["program_sha256"] == sha_file(__file__),
            "authorization_program_sha_ne")
    require(authorization["plan_sha256"] == sha_bytes(json_bytes(candidate)),
            "authorization_plan_sha_ne")
    require(authorization["output_root"] == str(output), "authorization_output_root_ne")
    require(authorization["host_binding"] == host_binding, "authorization_host_binding_ne")
    require(authorization["identity"] == {
        "sequence": candidate["sequence"], "start": candidate["start"],
        "configuration": candidate["configuration"]}, "authorization_identity_ne")
    require(authorization["seed_binding"] == {
        "role": "genion_ion_placement", "sequence": candidate["sequence"],
        "start": candidate["start"], "configuration": candidate["configuration"],
        "seed": candidate["bindings"]["genion_seed"]}, "authorization_seed_binding_ne")
    require(authorization["source_pins"] == candidate["source_pins"],
            "authorization_source_pins_ne")
    require(authorization["allowed_stages"] == list(PREPARE_STAGES),
            "authorization_stages_ne")
    require(authorization["claim_policy"] == "PERMANENT_O_EXCL_BY_AUTH_SHA"
            and authorization["automatic_retry"] is False
            and authorization["scientific_observables_authorized"] is False
            and authorization["production_authorized"] is False,
            "authorization_scope_ne_preparation_only")
    return authorization


def load_authorization(path, candidate, output, host_binding):
    path = Path(path)
    require(path.is_absolute() and path.is_file() and not path.is_symlink(),
            "authorization_not_regular_absolute")
    require(str(path) == str(path.resolve()),
            "authorization_path_has_symlink_or_noncanonical_component")
    require(path.stat().st_mode & 0o222 == 0, "authorization_not_read_only")
    raw = path.read_bytes()
    return validate_authorization(raw, candidate, output, host_binding), raw


def derive_claim_path(output, authorization_sha256):
    require(re.fullmatch(r"[0-9a-f]{64}", authorization_sha256) is not None,
            "authorization_sha_invalid")
    return output.parent / ("." + output.name + "." + authorization_sha256
                            + ".mono-aa-preparation.claim")


def write_exclusive(path, raw, mode=0o444):
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0)
    try:
        fd = os.open(path, flags, mode)
    except OSError as exc:
        raise PrepError("exclusive_write_failed:" + str(path)) from exc
    try:
        with os.fdopen(fd, "wb") as handle:
            handle.write(raw)
            handle.flush()
            os.fsync(handle.fileno())
    except Exception:
        try:
            Path(path).unlink()
        except OSError:
            pass
        raise
    os.chmod(path, mode)
    require(Path(path).read_bytes() == raw, "exclusive_write_readback_ne")
    return sha_bytes(raw)


def create_execution_claim(output, authorization_raw, authorization, candidate, host_binding):
    auth_sha = sha_bytes(authorization_raw)
    claim_path = derive_claim_path(output, auth_sha)
    require(not claim_path.exists() and not claim_path.is_symlink(),
            "authorization_already_claimed")
    claim = {
        "schema": "mono-aa-preparation-consumed-claim-v0.2",
        "authorization_sha256": auth_sha,
        "program_sha256": sha_file(__file__),
        "plan_sha256": authorization["plan_sha256"],
        "output_root": str(output), "attempt": authorization["attempt"],
        "host_binding": host_binding, "max_executions": 1,
        "status": "AUTHORIZATION_CONSUMED_BEFORE_ANY_GROMACS_OR_OUTPUT_ROOT",
    }
    raw = canonical_json(claim)
    write_exclusive(claim_path, raw)
    return claim_path, sha_bytes(raw), auth_sha


def execute_preparation(sequence, start, config, bindings, output, authorization_path):
    """One internally rendered, one-claim preparation; never accepts caller commands."""
    base = HERE
    src = verify_sources(base)
    candidate = plan(sequence, start, config, bindings, src, base)
    output = validate_output_root(output, base)
    host_binding = observed_host_binding()
    authorization, authorization_raw = load_authorization(
        authorization_path, candidate, output, host_binding)
    # No claim or output is written while the real menu/include contracts remain unbound.
    require_execution_contracts_bound(config)
    gmx = Path(candidate["bindings"]["gmx"])
    require(gmx.is_file() and not gmx.is_symlink()
            and sha_file(gmx) == candidate["gmx_binary_sha256"], "runtime_gmx_sha")
    runtime_src = verify_sources(base)
    require(source_pins(runtime_src) == candidate["source_pins"], "runtime_source_pins_ne")
    require(sha_file(candidate["bindings"]["solvent_seed_gro"]) == WATER_SEED_SHA,
            "runtime_solvent_sha")
    claim_path, claim_sha, authorization_sha = create_execution_claim(
        output, authorization_raw, authorization, candidate, host_binding)
    output.mkdir(mode=0o755, exist_ok=False)
    events = []
    try:
        lib = output / "top"
        lib.mkdir()
        ffname = CONFIGS[candidate["configuration"]]["ff"]+".ff"
        shutil.copytree(base / "aa_source_capture_v0_1/sources" / ffname, lib / ffname)
        for e in src["tool"]["files"]:
            if e["path"].startswith("top/"):
                shutil.copy2(base / "tool_source_capture_v0_1" / e["path"], lib / Path(e["path"]).name)
        shutil.copy2(base / "starts_v0_1" / candidate["canonical_pdb"], output / "canonical.pdb")
        (output / "em.mdp").write_text(candidate["em_mdp"])
        c = CONFIGS[candidate["configuration"]]
        water = adapt_solvent_box(Path(candidate["bindings"]["solvent_seed_gro"]).read_text(), (lib/ffname/(c["water"]+".itp")).read_text())
        require(sha_bytes(water.encode()) == candidate["adapted_solvent_sha256"], "runtime_solvent_adaptation_sha")
        (output / "bound_water.gro").write_text(water)
        (output / "PLAN.json").write_bytes(json_bytes(candidate))
        env = dict(os.environ, GMXLIB=str(lib), GMX_MAXBACKUP="-1")
        def run(stage, argv, stdin=None):
            require(argv[0] == str(gmx), "command_binary_changed")
            p = subprocess.run(argv, cwd=output, env=env, input=stdin, text=True, capture_output=True, timeout=3600)
            (output / (stage+".stdout")).write_text(p.stdout)
            (output / (stage+".stderr")).write_text(p.stderr)
            events.append({"stage": stage, "argv": argv, "stdin": stdin, "returncode": p.returncode})
            require(p.returncode == 0, "command_failed:"+stage)
            return p.stdout+"\n"+p.stderr
        top_atoms = bonds = None
        for entry in candidate["commands"]:
            stage = entry["stage"]
            if stage == "ions":
                _, box = parse_gro((output / "solvated.gro").read_text())
                salt = salt_counts(box)
                argv = [str(salt["positive"]) if x == "<actual-box-salt-pairs>" else
                        str(salt["negative"]) if x == "<salt-pairs+1>" else x for x in entry["argv_template"]]
                (output / "SALT_COUNTS.json").write_bytes(json_bytes(salt))
            else:
                argv = entry["argv"]
            log = run(stage, argv, entry.get("stdin"))
            if stage == "pdb2gmx":
                top_atoms, bonds, includes, receipt_target = generated_peptide_topology(output)
                receipt = naming_receipt(candidate["sequence"], candidate["configuration"],
                                         (output/"peptide.gro").read_text(), top_atoms, bonds, includes)
                receipt["pdb2gmx_stdout_sha256"] = sha_file(output/"pdb2gmx.stdout")
                receipt["pdb2gmx_stderr_sha256"] = sha_file(output/"pdb2gmx.stderr")
                receipt["peptide_gro_sha256"] = sha_file(output/"peptide.gro")
                receipt["generated_topology_files"] = {p.name: sha_file(p) for p in output.glob("*.itp")}
                receipt["topol_top_sha256_before_ion_patch"] = sha_file(output/"topol.top")
                (output/"NATIVE_NAMING_RECEIPT.json").write_bytes(json_bytes(receipt))
                top = output/"topol.top"
                top.write_text(patch_ion_include(top.read_text(), candidate["configuration"]))
            elif stage == "ion_tpr":
                bounded_ion_warning(log)
            elif stage == "ions":
                counts = molecule_counts((output/"topol.top").read_text())
                require(counts.get(c["positive"]) == salt["positive"] and counts.get(c["negative"]) == salt["negative"], "real_ion_counts")
                require(set(counts) == {receipt_target, "SOL", c["positive"], c["negative"]} and
                        counts[receipt_target] == 1 and counts["SOL"] > 0, "post_ion_molecule_inventory")
            elif stage == "effective_topology":
                (output/"em.tpr.dump").write_text(log)
            elif stage == "energy_minimization":
                quality = em_quality((output/"em.log").read_text(), (output/"em.gro").read_text(), top_atoms, bonds)
                (output/"EM_QUALITY.json").write_bytes(json_bytes(quality))
        hashes = {str(p.relative_to(output)): sha_file(p) for p in sorted(output.rglob("*")) if p.is_file()}
        receipt = {"status": "PREPARATION_COMPLETE_NOT_INPUT_READY_OR_PRODUCTION_GO", "events": events,
                   "files": hashes, "authorization_sha256": authorization_sha,
                   "claim_path": str(claim_path), "claim_sha256": claim_sha,
                   "source_pins": candidate["source_pins"], "production_authorized": False,
                   "scientific_observables_read": False, "mapper_alias_closed": False}
        write_exclusive(output/"PREPARATION_RECEIPT.json", canonical_json(receipt))
        return receipt
    except Exception as exc:
        stop = {"status": "STOP_NO_AUTOMATIC_RETRY_AUTHORIZATION_CONSUMED",
                "error": str(exc), "events": events,
                "authorization_sha256": authorization_sha,
                "claim_path": str(claim_path), "claim_sha256": claim_sha,
                "plan_sha256": authorization["plan_sha256"]}
        write_exclusive(output/"PREPARATION_STOP.json", canonical_json(stop))
        raise


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sequence", required=True, choices=SEQUENCES)
    p.add_argument("--start", required=True, choices=[f"s{i}" for i in range(1,7)])
    p.add_argument("--configuration", required=True, choices=CONFIGS)
    p.add_argument("--bindings", type=Path, required=True)
    p.add_argument("--execute-preparation", action="store_true")
    p.add_argument("--authorization", type=Path)
    p.add_argument("--output", type=Path)
    a = p.parse_args()
    sources = verify_sources()
    candidate = plan(a.sequence, a.start, a.configuration, json.loads(a.bindings.read_text()), sources)
    if not a.execute_preparation:
        print(json_bytes(candidate).decode(), end="")
        return
    require(a.authorization is not None and a.output is not None, "explicit_preparation_authorization_and_output_required")
    receipt = execute_preparation(a.sequence, a.start, a.configuration,
                                  json.loads(a.bindings.read_text()),
                                  a.output, a.authorization)
    print(json.dumps({"status": receipt["status"], "receipt_sha256": sha_file(a.output/"PREPARATION_RECEIPT.json")}))


if __name__ == "__main__":
    main()
