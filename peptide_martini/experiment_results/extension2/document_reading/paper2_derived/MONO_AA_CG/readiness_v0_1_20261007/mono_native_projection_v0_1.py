"""Inspectable heavy-only native-frame projection with symmetric terminal sets.

This is an explicit NEW observable definition, not a native hydrogen-containing
martinize mapping and not a force-field/topology edit. Root must adopt its
definition before scientific use. All native hydrogen identities are checked;
only the projection excludes them. CHARMM OT1/OT2 are never renamed.
"""
from __future__ import annotations

import hashlib
import importlib.util
import math
from pathlib import Path
import sys

BASE = Path(__file__).resolve().parent.parent
PINS = {
    "mono_aa_cg_mapping.py": "6e7bdcfa84c02be916caa695c9ababbad04492a62cb989c09f53eb1d9b1eda94",
    "native_identity/mono_aa_native_identity_v0_1.py": "833f1fd667ef22ac331a2093afb498306242f58f54c718ea815f0e4ae18da5bc",
    "native_identity/native_identity_contract_v0_1.json": "afbc6b2daa69937e05bf97aa73572e843f8dd60d04332da681295d4faeb70015",
}


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def bound_modules():
    for rel, expected in PINS.items():
        path = BASE / rel
        require(not path.is_symlink() and hashlib.sha256(path.read_bytes()).hexdigest() == expected,
                "frozen_source_drift:" + rel)
    loaded = []
    sys.path.insert(0, str(BASE))
    try:
        for name, rel in (("bound_heavy_mapper", "mono_aa_cg_mapping.py"),
                          ("bound_native_identity", "native_identity/mono_aa_native_identity_v0_1.py")):
            spec = importlib.util.spec_from_file_location(name, BASE / rel)
            module = importlib.util.module_from_spec(spec)
            spec.loader.exec_module(module)
            loaded.append(module)
    finally:
        sys.path.pop(0)
    loaded[0].verify_sources()
    return loaded


def project_native_frame(native_atoms, whole_coordinates_nm, itp, sequence, configuration, model):
    mapper, identity = bound_modules()
    require(model in ("M2", "M3"), "projection_model")
    context = identity.native_identity_for(configuration, sequence)
    expected = [(a["residue_position"], a["native_resname"], a["native_atom_name"])
                for a in context["atom_identity_rows"]]
    require([(a["resid"], a["resname"], a["name"]) for a in native_atoms] == expected,
            "native_full_atom_inventory_changed")
    require(len(whole_coordinates_nm) == len(expected) and
            all(len(p) == 3 and all(math.isfinite(v) for v in p) for p in whole_coordinates_nm),
            "whole_coordinates_invalid")
    topology, virtual = mapper.parse_itp(itp, sequence, model)
    rules = mapper.m2_rules() if model == "M2" else mapper.m3_rules(
        from_ff="charmm36" if configuration == "AA-C" else "amber")
    indexed = {(a["resid"], a["name"]): (i + 1, point)
               for i, (a, point) in enumerate(zip(native_atoms, whole_coordinates_nm))}
    terminal = ("OT1", "OT2") if configuration == "AA-C" else ("O", "OXT")
    beads = []
    excluded = [i + 1 for i, atom in enumerate(native_atoms) if atom["name"].startswith("H")]
    for site in topology:
        declared = {name: weight for name, weight in rules[site["resname"]][site["name"]].items()
                    if not name.startswith("H") and weight > 0}
        # Legacy source groups list alternative O/O1/O2 names; the bound full
        # inventory proves which names really exist. No absent name is aliased.
        absent = [name for name in declared if (site["resid"], name) not in indexed]
        group = {name: weight for name, weight in declared.items() if name not in absent}
        if site["resid"] == 3 and site["name"] == "BB":
            group.pop("O", None)
            group.pop("OXT", None)
            for name in terminal:
                group[name] = .5 if model == "M2" else 1.
        contributors = []
        for name, weight in group.items():
            require((site["resid"], name) in indexed, "projection_heavy_atom_missing:" + name)
            index, point = indexed[site["resid"], name]
            contributors.append({"native_atom_index": index, "native_name": name,
                                 "weight": weight, "mass": mapper.MASS[name[0]], "coordinate_nm": point})
        total = sum(row["weight"] * row["mass"] for row in contributors)
        require(total > 0, "projection_weight_zero")
        point = [sum(row["coordinate_nm"][dim] * row["weight"] * row["mass"] for row in contributors) / total
                 for dim in range(3)]
        beads.append({**site, "raw_position_nm": point, "evaluated_position_nm": list(point),
                      "native_contributors": contributors, "declared_heavy_names_absent": absent})
    for vs in virtual:
        parents = [beads[index - 1] for index in vs["constructors"]]
        beads[vs["site"] - 1]["evaluated_position_nm"] = [
            sum(parent["mass"] * parent["evaluated_position_nm"][dim] for parent in parents) /
            sum(parent["mass"] for parent in parents) for dim in range(3)]
    return {"schema": "mono-native-symmetric-heavy-projection-v0.1", "configuration": configuration,
            "sequence": sequence, "model": model, "beads": beads, "virtual_sites": virtual,
            "native_identity_context": context["context_id"], "hydrogen_identity_preserved": True,
            "excluded_hydrogen_atom_indices": excluded,
            "terminal_oxygen_set": list(terminal), "terminal_oxygen_total_mapping_mass": 16 if model == "M2" else 32,
            "terminal_aliases_created": False, "dynamics_or_topology_modified": False,
            "native_hydrogen_mapping_claimed": False, "scientific_definition_adoption_required": True,
            "definition": "heavy source groups; symmetric Cterminal oxygen set with model-specific total mass"}


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def cross(a, b):
    return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]


def torsion(points):
    p0, p1, p2, p3 = points
    b0 = [a - b for a, b in zip(p0, p1)]
    b1 = [b - a for a, b in zip(p1, p2)]
    b2 = [b - a for a, b in zip(p2, p3)]
    norm = math.sqrt(dot(b1, b1))
    require(norm > 1e-12, "torsion_middle_bond_degenerate")
    unit = [v / norm for v in b1]
    v = [a - dot(b0, unit) * b for a, b in zip(b0, unit)]
    w = [a - dot(b2, unit) * b for a, b in zip(b2, unit)]
    require(dot(v, v) > 1e-24 and dot(w, w) > 1e-24, "torsion_plane_degenerate")
    return math.degrees(math.atan2(dot(cross(unit, v), w), dot(v, w)))


def local_observables(mapping):
    beads = mapping["beads"]
    def one(resid, name):
        matches = [b["evaluated_position_nm"] for b in beads if b["resid"] == resid and b["name"] == name]
        require(len(matches) == 1, "CG_site_not_unique")
        return matches[0]
    aromatic = sorted({b["resid"] for b in beads if b["resname"] in ("PHE", "TRP")})
    centers = []
    for resid in aromatic:
        sites = [b["evaluated_position_nm"] for b in beads if b["resid"] == resid and b["name"].startswith("SC")]
        centers.append([sum(point[dim] for point in sites) / len(sites) for dim in range(3)])
    require(len(centers) == 2, "aromatic_pair_count")
    bb = [one(resid, "BB") for resid in (1, 2, 3)]
    u, v = ([a - b for a, b in zip(bb[0], bb[1])], [a - b for a, b in zip(bb[2], bb[1])])
    denominator = math.sqrt(dot(u, u) * dot(v, v))
    require(denominator > 1e-24, "BB_angle_degenerate")
    angle = math.degrees(math.acos(max(-1., min(1., dot(u, v) / denominator))))
    return {"d": math.dist(*centers), "phi_a": torsion([one(1, "SC1"), *bb[:2], one(2, "SC1")]),
            "phi_b": torsion([one(2, "SC1"), *bb[1:], one(3, "SC1")]), "theta_BBB": angle}
