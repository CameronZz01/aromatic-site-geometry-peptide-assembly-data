#!/usr/bin/env python3
"""Local coordinate/mapping engineering positive control, not a science read.

Only the peptide coordinates in the 12 new ions.gro inputs are consumed. No AA
trajectory, O/d comparison, partner rule, production or sampling test is run.
"""
from functools import lru_cache
import importlib.util
import json
import math
from pathlib import Path
import sys

import build_inputs as build

CG = build.DER / "SMALLBOX_CG32_20261017/inputs"
ITP_PINS = {
    "M2/KWW.itp": "2dbae7d8f7d256f997b5471851617d36150da95c0346cd486f3376d4f8d6dfc8",
    "M2/WKW.itp": "d2d99db49bc2b9e07cdf52592c8a3cfd6ba903095475b32c97463a95d20a62be",
    "M3/KWW.itp": "81836f95040b5d0ffe9b4f21ee9b061ab0c5a2f0d72b2c3155d877114c4f84c9",
    "M3/WKW.itp": "f306e87cbc76274790fd566dfe14c9677d444b07c021ef8b394fa0f6010bb3d5",
}
SOURCE_PINS = {
    "readiness_v0_1_20261007/mono_native_projection_v0_1.py": "74ff5123d1edbd065b5ab5a967cf1f03bd1dc748db815d3d9e501a39dce5c23a",
    "readiness_v0_1_20261007/mono_physical_pbc_v0_1.py": "c15ef52be910f08fa058b52e0404ac16209f0533d028a04f12b6ecd26899b201",
}


def load(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def virtual_check(projected):
    rows = projected["beads"]
    for v in projected["virtual_sites"]:
        parents = [rows[i-1] for i in v["constructors"]]
        build.require(v["function"] == 2 and len(parents) == 4, "virtual_sitesn_function_not_two")
        build.require([p["name"] for p in parents] == ["SC5", "SC4", "SC2", "SC1"], "TRP_constructor_roles")
        build.require(all(p["mass"] == 36 for p in parents), "TRP_constructor_masses")
        target = rows[v["site"] - 1]
        build.require(target["name"] == "SC3" and target["mass"] == 0, "TRP_zero_mass_target")
        total = sum(p["mass"] for p in parents)
        expected = [sum(p["mass"] * p["evaluated_position_nm"][axis] for p in parents) / total for axis in range(3)]
        build.require(math.dist(target["evaluated_position_nm"], expected) < 1e-12, "TRP_function_two_coordinate")


def check():
    for rel, expected in SOURCE_PINS.items():
        build.require(build.sha(build.MONO / rel) == expected, "projection_source_changed:" + rel)
    for rel, expected in ITP_PINS.items():
        build.require(build.sha(CG / rel) == expected, "native_CG_ITP_changed:" + rel)
    projection = load("g4_bound_native_projection", build.MONO / "readiness_v0_1_20261007/mono_native_projection_v0_1.py")
    pbc = load("g4_bound_physical_pbc", build.MONO / "readiness_v0_1_20261007/mono_physical_pbc_v0_1.py")
    alias_path = build.DER / "AAF_SCIENCE_READ_20261017/TERMINAL_ALIAS_RECOVERY/terminal_resname_alias.py"
    alias = load("g4_bound_terminal_alias", alias_path)
    # Source/identity validation and source AST parsing are memoized only within
    # this fixed-input engineering process; original math/files are untouched.
    projection.bound_modules = lru_cache(maxsize=1)(projection.bound_modules)
    mapper, identity = projection.bound_modules()
    identity.native_identity_for = lru_cache(maxsize=4)(identity.native_identity_for)
    mapper.m2_rules = lru_cache(maxsize=1)(mapper.m2_rules)
    mapper.m3_rules = lru_cache(maxsize=2)(mapper.m3_rules)
    manifest = json.loads((build.HERE / "INPUT_MANIFEST.json").read_text())
    rows = []
    physical_molecules = projection_cases = translated_cases = terminal_alias_cases = 0
    source_virtuals = {}
    max_translation_residual = 0.
    for record in manifest["runs"]:
        folder = Path(record["input_directory"])
        receipt = json.loads((folder / "BUILD_RECEIPT.json").read_text())
        build.require(build.sha(folder / "ions.gro") == receipt["outputs"]["ions.gro"], "built_coordinates_changed")
        all_atoms, box = pbc.read_gro((folder / "ions.gro").read_bytes())
        expected_atoms, edges = pbc.peptide_graph((folder / "peptide.itp").read_bytes())
        build.require(len(expected_atoms) == 73, "monomer_atom_count")
        cfg, sequence = record["configuration"], record["sequence"]
        expected_identity = [(a["resid"], a["resname"], a["name"]) for a in expected_atoms]
        row_projections = 0
        for mi in range(32):
            actual = all_atoms[mi*73:(mi+1)*73]
            # insert-molecules preserves the mother's 1..3 residue numbers for
            # each copy. Molecules are identified by topology blocks, not by a
            # globally unique residue number. Also accept uniformly offset
            # native numbering after a future coordinate-format rewrite.
            residue_offset = actual[0]["resid"] - 1
            native = [{"id": i+1, "resid": a["resid"] - residue_offset, "resname": a["resname"], "name": a["name"]} for i, a in enumerate(actual)]
            build.require([(a["resid"], a["resname"], a["name"]) for a in native] == expected_identity, "multipeptide_slice_identity")
            if cfg == "AA-F":
                normalized, aliases = alias.normalize_atoms(native, sequence)
                build.require([a["resname"] for a in native] == [a["resname"] for a in actual], "native_residue_names_changed")
                build.require(all(a["name"] == b["name"] and a["id"] == b["id"] for a, b in zip(native, normalized)), "terminal_alias_changed_atom_identity")
                terminal_alias_cases += 1
            coordinates = [a["position_nm"] for a in actual]
            whole, residual = pbc.whole_molecule(coordinates, edges, box)
            # Move the first atom near a face and wrap atoms individually, so a
            # bonded molecule is intentionally split across the periodic box.
            shift = [box[0] - .04 - whole[0][0], .37*box[1], -.29*box[2]]
            wrapped = [[(point[k] + shift[k]) % box[k] for k in range(3)] for point in whole]
            restored, restored_residual = pbc.whole_molecule(wrapped, edges, box)
            translation = [restored[0][k] - whole[0][k] for k in range(3)]
            residual = max(residual, restored_residual, max(math.dist([restored[i][k] - whole[i][k] for k in range(3)], translation) for i in range(73)))
            build.require(residual < 1e-7, "whole_molecule_rigid_translation_failed")
            physical_molecules += 1
            for model in ("M2", "M3"):
                itp = (CG / model / (sequence + ".itp")).read_bytes()
                baseline = projection.project_native_frame(native, whole, itp, sequence, cfg, model)
                transformed = projection.project_native_frame(native, restored, itp, sequence, cfg, model)
                virtual_check(baseline)
                virtual_check(transformed)
                source_virtuals[model + "/" + sequence] = baseline["virtual_sites"]
                build.require(baseline["terminal_oxygen_set"] == (["OT1", "OT2"] if cfg == "AA-C" else ["O", "OXT"]), "terminal_oxygen_projection_set")
                distance = max(math.dist([b["evaluated_position_nm"][k] - a["evaluated_position_nm"][k] for k in range(3)], translation) for a, b in zip(baseline["beads"], transformed["beads"]))
                build.require(distance < 1e-7, "mapping_rigid_translation_failed")
                max_translation_residual = max(max_translation_residual, distance, residual)
                projection_cases += 1
                translated_cases += 1
                row_projections += 1
        rows.append({"candidate_id": record["candidate_id"], "peptide_slices": 32, "baseline_projection_cases": row_projections,
                     "ions_gro_sha256": receipt["outputs"]["ions.gro"], "terminal_oxygen_set": ["OT1", "OT2"] if cfg == "AA-C" else ["O", "OXT"]})
    build.require((len(rows), physical_molecules, projection_cases, translated_cases, terminal_alias_cases) == (12, 384, 768, 768, 192), "mapping_scope_count")
    return {"status": "LOCAL_MULTIPEPTIDE_MAPPING_ENGINEERING_POSITIVE_CONTROL_PASS_NOT_SCIENCE",
            "inputs_checked": 12, "physical_peptide_slices": physical_molecules, "two_mapping_projection_cases": projection_cases,
            "rigid_translation_periodic_whole_positive_controls": translated_cases, "AA_F_terminal_alias_inventory_checks": terminal_alias_cases,
            "max_coordinate_translation_residual_nm": max_translation_residual,
            "CG_ITP_sources": {str(CG / rel): expected for rel, expected in ITP_PINS.items()}, "projection_source_pins": SOURCE_PINS,
            "terminal_alias_source": str(alias_path), "terminal_alias_source_sha256": build.sha(alias_path),
            "virtual_sites_from_real_CG_ITP": source_virtuals, "virtual_sitesn_function_2": "mass-weighted center of four constructors SC5,SC4,SC2,SC1; each36amu; SC3 mass0",
            "scientific_readouts_computed": False, "partner_threshold_validated": False, "production_authorized": False,
            "O_d_assembly_comparisons": False, "AA_trajectories_read": False, "per_input": rows}


if __name__ == "__main__":
    result = check()
    build.dump(build.HERE / "MULTIPEPTIDE_MAPPING_ENGINEERING_CHECK.json", result)
    print(json.dumps({k: v for k, v in result.items() if k not in ("per_input", "CG_ITP_sources", "projection_source_pins", "virtual_sites_from_real_CG_ITP")}, ensure_ascii=False, indent=2))
