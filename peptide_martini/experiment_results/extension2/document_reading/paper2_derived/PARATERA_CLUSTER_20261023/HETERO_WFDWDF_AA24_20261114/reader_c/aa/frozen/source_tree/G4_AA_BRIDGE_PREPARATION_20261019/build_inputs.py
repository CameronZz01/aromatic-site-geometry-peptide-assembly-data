#!/usr/bin/env python3
"""Prepare and, optionally, build G4 AA candidate inputs; never calls mdrun.

Uses four captured, hydrogen-complete pdb2gmx monomers as fixed mother inputs.
No molecule is selected from an AA trajectory. N32 is an engineering reference,
not an approved AA production size. No production duration is assigned here.
"""
from __future__ import annotations

import argparse
from decimal import Decimal
import hashlib
import importlib.util
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess

HERE = Path(__file__).resolve().parent
DER = HERE.parent
MONO = DER / "MONO_AA_CG"
CAPTURE = MONO / "remaining11_capture_v0_2_20261005_verified"
FF = MONO / "aa_source_capture_v0_1/sources"
AVOGADRO_NM3_MOLAR = 0.602214076
TARGET_MOLAR = 0.147
N = 32
BOX_NM = (N / (TARGET_MOLAR * AVOGADRO_NM3_MOLAR)) ** (1 / 3)
SOURCE_PINS = {
    "AA-C_KWW_s1/topol.top": "a2dc6add10cb5473acdf5ca9adeb308d4a4e7d4f9fb7729829c4f9d9411b59fe",
    "AA-C_KWW_s1/peptide.gro": "2f542ecc800fb854439429577b82df4a943e1317ea96c4225511c2abe78c4aa8",
    "AA-C_WKW_s1/topol.top": "938b3a3b8bf49128b8ef7455c2a3661461103ec829ebf151192d2c8d4cc645c7",
    "AA-C_WKW_s1/peptide.gro": "181fff9668ab1db39cbd6cc433bf44ce3abf12cce329a200b2595ff35b7cd8ab",
    "AA-F_KWW_s1/topol.top": "14f2ba5a94f88cef2d093de43a96cf3d81131211f03ffa7a08396a3cf32775b4",
    "AA-F_KWW_s1/peptide.gro": "2b01298efeef4dd2e4e0574ab41cf9c271ca619b6ecfbcdeafa2d360a83ad62d",
    "AA-F_WKW_s1/topol.top": "a1ba0dcb4b158d9565e1b54d94ae19a35be3f0feb11462620945506e909c7112",
    "AA-F_WKW_s1/peptide.gro": "10c045a8363426076f660e9ff73e48e26227ceff853fca1d56eb79204761e5d6",
}
CONFIG = {
    "AA-C": {"ff": "charmm36-feb2026.ff", "water": "tip3p", "ions": "ions.itp", "positive": "SOD", "negative": "CLA"},
    "AA-F": {"ff": "amber19sb.ff", "water": "opc", "ions": "ions_opc.itp", "positive": "NA", "negative": "CL"},
}


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def require(ok, message):
    if not ok:
        raise ValueError(message)


def save(path, text):
    """Input generation is repeatable but does not overwrite different bytes."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        require(path.read_text() == text, "existing_input_differs:" + str(path))
    else:
        path.write_text(text)


def dump(path, value):
    save(path, json.dumps(value, ensure_ascii=False, sort_keys=True, indent=2) + "\n")


def legacy_module():
    spec = importlib.util.spec_from_file_location("bound_mono_aa_prepare", MONO / "mono_aa_prepare.py")
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def peptide_segment(top):
    start = re.search(r"(?m)^\[\s*moleculetype\s*\]", top)
    require(start is not None, "missing_molecule")
    end = top.index("; Include Position restraint file", start.start())
    segment = top[start.start():end].rstrip() + "\n"
    require("#include" not in segment, "unexpected_peptide_include")
    return segment


def atoms_of(segment):
    section = ""
    atoms = []
    for raw in segment.splitlines():
        line = raw.split(";", 1)[0].strip()
        if line.startswith("["):
            section = line.strip("[] ").lower()
        elif line and section == "atoms":
            atoms.append(line.split())
    return atoms


def mother_gro_atoms(text):
    # pdb2gmx mother boxes are not necessarily cubic; only identity is needed
    # before insert-molecules assigns the new, explicitly declared candidate box.
    lines = text.splitlines()
    n = int(lines[1])
    require(len(lines) == n + 3, "mother_gro_count")
    return [{"resid": int(row[:5]), "resname": row[5:10].strip(),
             "name": row[10:15].strip(), "id": int(row[15:20])}
            for row in lines[2:2+n]]


def include_closure(path, seen=None):
    seen = {} if seen is None else seen
    path = path.resolve()
    if str(path) in seen:
        return seen
    require(path.is_file(), "include_missing:" + str(path))
    seen[str(path)] = sha(path)
    for rel in re.findall(r'^\s*#include\s+"([^"]+)"', path.read_text(), re.M):
        include_closure(path.parent / rel, seen)
    return seen


def seed(identity, role):
    return int.from_bytes(hashlib.sha256(("G4-AA-bridge-input-20261019/" + identity + "/" + role).encode()).digest()[:8], "big") % 2147483646 + 1


def prepare():
    legacy = legacy_module()
    for rel, expected in SOURCE_PINS.items():
        require(sha(CAPTURE / rel) == expected, "mother_source_changed:" + rel)
    records = []
    closure = {}
    for cfg, settings in CONFIG.items():
        library = FF / settings["ff"]
        for leaf in ("forcefield.itp", settings["water"] + ".itp", settings["ions"]):
            closure.update(include_closure(library / leaf))
        for seq in ("KWW", "WKW"):
            mother = CAPTURE / f"{cfg}_{seq}_s1"
            segment = peptide_segment((mother / "topol.top").read_text())
            atoms = atoms_of(segment)
            gro = mother_gro_atoms((mother / "peptide.gro").read_text())
            require(len(atoms) == len(gro) == 73, "mother_atom_count")
            require(all((int(a[0]), int(a[2]), a[3], a[4]) == (g["id"], g["resid"], g["resname"], g["name"]) for a, g in zip(atoms, gro)), "mother_topology_coordinate_identity")
            require(sum(Decimal(a[6]) for a in atoms) == Decimal("1"), "mother_net_charge_not_plus_one")
            water = legacy.adapt_solvent_box((MONO / "aa_water_seed_capture_v0_1/spc216.gro").read_text(), (library / (settings["water"] + ".itp")).read_text())
            for replica in (1, 2, 3):
                identity = f"g4aa_candidate__{seq}__{cfg.replace('-', '_')}__N32__p{replica}"
                out = HERE / "inputs" / identity
                require(not (out / "BUILD_RECEIPT.json").exists() or (out / "COMMANDS.json").exists(), "incomplete_existing_build")
                save(out / "peptide.gro", (mother / "peptide.gro").read_text())
                save(out / "peptide.itp", segment)
                save(out / "bound_water.gro", water)
                save(out / "em.mdp", legacy.em_mdp(cfg, "Potential-shift"))
                top = (f'#include "{library / "forcefield.itp"}"\n#include "peptide.itp"\n'
                       f'#include "{library / (settings["water"] + ".itp")}"\n'
                       f'#include "{library / settings["ions"]}"\n\n[ system ]\nG4 AA input candidate only\n\n[ molecules ]\nProtein_chain_A 32\n')
                save(out / "topol.initial.top", top)
                # These are input-building commands only; no dynamics launcher.
                commands = [
                    {"stage": "packing", "argv": ["insert-molecules", "-ci", "peptide.gro", "-nmol", "32", "-box", *([f"{BOX_NM:.9f}"] * 3), "-seed", str(seed(identity, "packing")), "-try", "1000", "-rot", "xyz", "-o", "packed.gro"]},
                    {"stage": "solvation", "argv": ["solvate", "-cp", "packed.gro", "-cs", "bound_water.gro", "-o", "solvated.gro", "-p", "topol.top"]},
                    {"stage": "preion_tpr", "argv": ["grompp", "-f", "em.mdp", "-c", "solvated.gro", "-p", "topol.top", "-o", "ions.tpr", "-maxwarn", "1"]},
                    {"stage": "ions", "argv": ["genion", "-s", "ions.tpr", "-o", "ions.gro", "-p", "topol.top", "-pname", settings["positive"], "-nname", settings["negative"], "-np", "39", "-nn", "71", "-seed", str(seed(identity, "genion"))], "stdin": "SOL\n"},
                    {"stage": "final_em_tpr", "argv": ["grompp", "-f", "em.mdp", "-c", "ions.gro", "-p", "topol.top", "-o", "em.tpr", "-pp", "effective.top", "-maxwarn", "0"]},
                ]
                dump(out / "COMMANDS.json", commands)
                records.append({"candidate_id": identity, "sequence": seq, "configuration": cfg, "packing_replica": replica,
                                "packing_seed": seed(identity, "packing"), "genion_seed": seed(identity, "genion"),
                                "mother_source": str(mother), "mother_pdb_sha256": sha(mother / "input.pdb"),
                                "mother_top_sha256": sha(mother / "topol.top"), "mother_gro_sha256": sha(mother / "peptide.gro"),
                                "peptide_atoms": 73, "peptide_charge": 1, "N": 32, "Na": 39, "Cl": 71,
                                "initial_nominal_peptide_mM": 147, "initial_box_nm": BOX_NM,
                                "temperature_K_candidate": 303, "pressure_bar_candidate": 1,
                                "production_duration_ns": None, "production_authorized": False,
                                "input_directory": str(out), "commands_sha256": sha(out / "COMMANDS.json")})
    require(len(records) == 12 and len({r["packing_seed"] for r in records}) == 12, "packing_registry")
    manifest = {"schema": "G4-AA-bridge-local-input-candidate-v1", "scope": "N32 build-only reference, not a production authorization",
                "runs": records, "forcefield_include_closure": closure, "N48": {"status": "candidate_only_not_built", "N": 48, "Na": 58, "Cl": 106},
                "mothers_not_selected_from_AA_trajectory": True, "independent_packing_not_independent_mother_conformations": True,
                "production_duration_ns": None, "production_authorized": False}
    dump(HERE / "INPUT_MANIFEST.json", manifest)
    return manifest


def build_one(record, gmx):
    out = Path(record["input_directory"])
    if (out / "BUILD_RECEIPT.json").exists():
        return json.loads((out / "BUILD_RECEIPT.json").read_text())
    require(not (out / "topol.top").exists(), "partial_build_requires_inspection:" + str(out))
    shutil.copyfile(out / "topol.initial.top", out / "topol.top")
    commands = json.loads((out / "COMMANDS.json").read_text())
    env = dict(os.environ, OMP_NUM_THREADS="1", GMX_MAXBACKUP="-1")
    stage_receipts = []
    for entry in commands:
        require(entry["argv"][0] in {"insert-molecules", "solvate", "grompp", "genion"}, "forbidden_command")
        result = subprocess.run([gmx, *entry["argv"]], cwd=out, input=entry.get("stdin", ""), text=True, capture_output=True, env=env)
        (out / (entry["stage"] + ".stdout")).write_text(result.stdout)
        (out / (entry["stage"] + ".stderr")).write_text(result.stderr)
        require(result.returncode == 0, "build_stage_failed:" + record["candidate_id"] + ":" + entry["stage"])
        if entry["stage"] == "preion_tpr":
            warnings = re.findall(r"WARNING\s+\d+\s*\[[^\]]+\]:(.*?)(?=\n\s*\n|\Z)", result.stderr, re.S)
            require(len(warnings) == 1 and "net charge" in warnings[0].lower(), "unexpected_preion_warning")
        stage_receipts.append({"stage": entry["stage"], "returncode": result.returncode, "stderr_sha256": sha(out / (entry["stage"] + ".stderr"))})
    legacy = legacy_module()
    counts = legacy.molecule_counts((out / "topol.top").read_text())
    cfg = CONFIG[record["configuration"]]
    require(counts.get("Protein_chain_A") == 32 and counts.get(cfg["positive"]) == 39 and counts.get(cfg["negative"]) == 71, "built_molecule_counts")
    result = {"status": "BUILD_ONLY_COMPLETE_NOT_MINIMIZED_NOT_PRODUCTION_READY", "candidate_id": record["candidate_id"],
              "N": 32, "Na": 39, "Cl": 71, "net_formal_charge": 0, "molecule_counts": counts,
              "local_gmx": str(Path(gmx).resolve()), "local_gmx_sha256": sha(Path(gmx).resolve()),
              "native_stages": stage_receipts, "mdrun_called": False, "NPT_performed": False,
              "production_duration_ns": None, "production_authorized": False,
              "outputs": {name: sha(out / name) for name in ("packed.gro", "ions.gro", "em.tpr", "effective.top", "topol.top")}}
    dump(out / "BUILD_RECEIPT.json", result)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build-only", action="store_true", help="execute packing/solvate/genion/grompp, never mdrun")
    parser.add_argument("--candidate-id", help="build one of the prepared 12 candidates")
    parser.add_argument("--gmx", default=shutil.which("gmx") or "gmx")
    args = parser.parse_args()
    manifest = prepare()
    if not args.build_only:
        print(json.dumps({"input_candidates": len(manifest["runs"]), "production_authorized": False}))
        return
    selected = [r for r in manifest["runs"] if not args.candidate_id or r["candidate_id"] == args.candidate_id]
    require(selected, "candidate_not_found")
    for record in selected:
        print(json.dumps(build_one(record, args.gmx), ensure_ascii=False), flush=True)


if __name__ == "__main__":
    main()
