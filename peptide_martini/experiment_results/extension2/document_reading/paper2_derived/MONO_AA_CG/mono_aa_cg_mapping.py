#!/usr/bin/env python3
"""Source-derived heavy-start AA→CG mapper, not an AA trajectory reader.

Actual legacy M2 groups and actual vermouth 0.15.0 groups/weights are parsed
from captured bytes. Raw mapping and topology-evaluated virtual sites are
separate outputs. AA-with-hydrogen nomenclature remains a separate hard gate.
"""
from __future__ import annotations

import argparse
import ast
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
import re

import mono_start_prepare as starts

BASE = Path(__file__).resolve().parent
SOURCE = BASE / "mapping_source_v0_1"
SOURCE_MANIFEST_SHA256 = "9c1adfbce3b84c18f23b80a5422698072cded9d42c1e4c65b3b742fa0f073001"
DERIVED = BASE.parent
MASS = {"H": 1.0, "C": 12.0, "N": 14.0, "O": 16.0}


def digest(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def verify_sources(source: Path = SOURCE) -> dict:
    raw_manifest = (source / "MANIFEST.json").read_bytes()
    if digest(raw_manifest) != SOURCE_MANIFEST_SHA256:
        raise ValueError("mapping_source_manifest_sha_mismatch")
    manifest = json.loads(raw_manifest)
    if manifest.get("n_files") != 25 or len(manifest.get("entries", [])) != 25:
        raise ValueError("mapping_source_manifest_count")
    seen = set()
    for entry in manifest["entries"]:
        relative = Path(entry["local"])
        if relative.is_absolute() or ".." in relative.parts or entry["local"] in seen:
            raise ValueError("mapping_source_path_invalid")
        path = source / relative
        if path.is_symlink() or not path.is_file() or digest(path.read_bytes()) != entry["sha256"]:
            raise ValueError("mapping_source_bytes_mismatch:" + entry["local"])
        seen.add(entry["local"])
    return manifest


def m2_rules(source: Path = SOURCE) -> dict:
    """Read three actual nsplit definitions by AST, never execute martinize."""
    text = (source / "m2/martinize_v_2_6_py3.py").read_text(encoding="utf-8")
    # The historical file contains unrelated Python-2 syntax. Parse only the
    # verbatim, unexecuted mapping class, not a rewritten/ported whole program.
    fragments = re.findall(r"(?ms)^class CoarseGrained:\n.*?(?=^def aver\()", text)
    if len(fragments) != 1:
        raise ValueError("legacy_mapping_class_fragment_count")
    tree = ast.parse(fragments[0])
    classes = [n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == "CoarseGrained"]
    if len(classes) != 1:
        raise ValueError("legacy_mapping_class_count")
    assignments = {t.id: n.value for n in classes[0].body if isinstance(n, ast.Assign)
                   for t in n.targets if isinstance(t, ast.Name)}
    bb = ast.literal_eval(assignments["bb"])
    masses = ast.literal_eval(assignments["mass"])
    if any(float(masses[element]) != value for element, value in MASS.items()):
        raise ValueError("legacy_mapping_mass_semantics_changed")
    mapping = assignments["mapping"]
    if not isinstance(mapping, ast.Dict):
        raise ValueError("legacy_mapping_not_literal_dict")
    result = {}
    for key, value in zip(mapping.keys, mapping.values):
        name = ast.literal_eval(key)
        if name not in ("LYS", "PHE", "TRP"):
            continue
        if not isinstance(value, ast.Call) or not isinstance(value.func, ast.Name) or value.func.id != "nsplit":
            raise ValueError("legacy_mapping_group_call_changed")
        groups = [bb if isinstance(arg, ast.Name) and arg.id == "bb" else ast.literal_eval(arg)
                  for arg in value.args]
        result[name] = {bead: {atom: 1.0 for atom in group.split()}
                        for bead, group in zip(("BB", "SC1", "SC2", "SC3", "SC4"), groups)}
    if set(result) != {"LYS", "PHE", "TRP"}:
        raise ValueError("legacy_mapping_panel_incomplete")
    return result


def m3_rules(source: Path = SOURCE, from_ff: str = "charmm36") -> dict:
    """Implement captured map_input._compute_weights, including repeats/!zero."""
    if from_ff not in ("charmm36", "amber"):
        raise ValueError("unknown_native_mapping_from_ff")
    root = source / "m3/vermouth/data/mappings/martini3001"
    result = {}
    for residue in ("LYS", "PHE", "TRP"):
        rows = {}
        section = None
        for raw in (root / f"{residue.lower()}.{from_ff}.map").read_text().splitlines():
            line = raw.split(";", 1)[0].strip()
            match = re.fullmatch(r"\[\s*(.*?)\s*\]", line)
            if match:
                section = match.group(1).strip().lower()
                continue
            if section != "atoms" or not line:
                continue
            fields = line.split()
            if len(fields) < 3 or not fields[0].isdigit() or fields[1] in rows:
                raise ValueError("native_mapping_atom_row_invalid")
            counts = Counter(x for x in fields[2:] if not x.startswith("!"))
            total = sum(counts.values())
            weights = {bead: count / total for bead, count in counts.items()}
            for zero in (x[1:] for x in fields[2:] if x.startswith("!")):
                if zero in weights:
                    raise ValueError("native_mapping_zero_and_nonzero")
                weights[zero] = 0.0
            rows[fields[1]] = weights
        result[residue] = {}
        for atom, beads in rows.items():
            for bead, weight in beads.items():
                result[residue].setdefault(bead, {})[atom] = weight
    general = (source / "m3/vermouth/data/force_fields/martini3001/general.ff").read_text()
    if not re.search(r'^center_weight\s+"mass"\s*$', general, re.MULTILINE):
        raise ValueError("native_mapping_center_weight_changed")
    attach = ast.parse((source / "m3/vermouth/processors/attach_mass.py").read_text())
    masses = next(ast.literal_eval(n.value) for n in attach.body if isinstance(n, ast.Assign)
                  and any(isinstance(t, ast.Name) and t.id == "ATOM_MASSES" for t in n.targets))
    if any(float(masses[element]) != value for element, value in MASS.items()):
        raise ValueError("native_mapping_mass_changed")
    # C-ter explicitly adds OXT to BB, unlike the unmodified residue map.
    mods = (root / f"modifications.{from_ff}.mapping").read_text()
    first = mods.split("[modification]", 1)[0]
    if "C-ter" not in first or not re.search(r"^OXT\s+BB\s*$", first, re.MULTILINE):
        raise ValueError("native_mapping_Cter_OXT_source_missing")
    return result


def read_heavy_pdb(data: bytes, sequence: str, *, cg: bool = False) -> list[dict]:
    if sequence not in starts.SEQUENCES:
        raise ValueError("sequence_not_fixed_panel")
    output = []
    seen = set()
    chains = set()
    serials = set()
    models = 0
    for raw in data.decode("ascii").splitlines():
        if raw.startswith("MODEL"):
            models += 1
            if models > 1:
                raise ValueError("multiple_models_not_supported")
        if not raw.startswith(("ATOM  ", "HETATM")):
            continue
        if raw.startswith("HETATM"):
            raise ValueError("noncanonical_hetatm_not_supported")
        if raw[16:17] != " " or raw[26:27] != " ":
            raise ValueError("altloc_or_insertion_code_not_supported")
        name, resid, resname = raw[12:16].strip(), int(raw[22:26]), raw[17:20].strip()
        chain, serial = raw[21:22], int(raw[6:11])
        if serial in serials or (resid, name) in seen:
            raise ValueError("duplicate_atom_identity")
        if resid not in (1, 2, 3) or resname != starts.RESNAME[sequence[resid - 1]]:
            raise ValueError("residue_identity_mismatch")
        if not cg and (name.startswith("H") or name[0].isdigit()):
            raise ValueError("AA_FULL_HYDROGEN_ALIAS_MANIFEST_REQUIRED")
        coordinates = [float(raw[k:k + 8]) for k in (30, 38, 46)]
        if not all(math.isfinite(x) for x in coordinates):
            raise ValueError("nonfinite_coordinate")
        output.append({"serial": serial, "resid": resid, "resname": resname, "name": name,
                       "chain": chain, "position_A": coordinates})
        seen.add((resid, name))
        serials.add(serial)
        chains.add(chain)
    if len(chains) != 1:
        raise ValueError("chain_count_mismatch")
    if not cg:
        for resid, aa in enumerate(sequence, 1):
            expected = set(starts.EXPECTED_ATOMS[aa]) | ({"OXT"} if resid == 3 else set())
            if {a["name"] for a in output if a["resid"] == resid} != expected:
                raise ValueError("missing_renamed_or_ambiguous_heavy_atoms")
    return output


def parse_itp(data: bytes, sequence: str, model: str) -> tuple[list[dict], list[dict]]:
    section = None
    atoms, virtual = [], []
    virtual_section_count = 0
    for raw in data.decode("utf-8").splitlines():
        line = raw.split(";", 1)[0].strip()
        match = re.fullmatch(r"\[\s*(.*?)\s*\]", line)
        if match:
            section = match.group(1).strip()
            if section.startswith("virtual_sites"):
                if section != "virtual_sitesn":
                    raise ValueError("unsupported_virtual_site_section")
                virtual_section_count += 1
            continue
        if line.startswith("#") and section in ("atoms", "virtual_sitesn"):
            raise ValueError("preprocessor_inside_mapping_identity_section")
        if not line or line.startswith("#"):
            continue
        fields = line.split()
        if section == "atoms":
            atoms.append({"index": int(fields[0]), "type": fields[1], "resid": int(fields[2]),
                          "resname": fields[3], "name": fields[4],
                          "mass": float(fields[7]) if len(fields) > 7 else None})
        elif section == "virtual_sitesn":
            virtual.append({"site": int(fields[0]), "function": int(fields[1]),
                            "constructors": [int(x) for x in fields[2:]]})
    if [a["index"] for a in atoms] != list(range(1, len(atoms) + 1)):
        raise ValueError("ITP_atom_order_invalid")
    expected_names = {"M2": {"K": ("BB", "SC1", "SC2"), "F": ("BB", "SC1", "SC2", "SC3"),
                             "W": ("BB", "SC1", "SC2", "SC3", "SC4")},
                      "M3": {"K": ("BB", "SC1", "SC2"), "F": ("BB", "SC1", "SC2", "SC3"),
                             "W": ("BB", "SC1", "SC2", "SC3", "SC4", "SC5")}}
    expected = [(i, starts.RESNAME[aa], name) for i, aa in enumerate(sequence, 1)
                for name in expected_names[model][aa]]
    if [(a["resid"], a["resname"], a["name"]) for a in atoms] != expected:
        raise ValueError("ITP_identity_ne_fixed_sequence_and_model")
    if model == "M2" and virtual:
        raise ValueError("unexpected_M2_virtual_site")
    expected_virtual = [a for a in atoms if model == "M3" and a["resname"] == "TRP" and a["name"] == "SC3"]
    if virtual_section_count != (1 if expected_virtual else 0):
        raise ValueError("virtual_site_section_count_mismatch")
    if [v["site"] for v in virtual] != [a["index"] for a in expected_virtual]:
        raise ValueError("M3_TRP_virtual_site_inventory_mismatch")
    for vs in virtual:
        site = atoms[vs["site"] - 1]
        constructors = [a["index"] for name in ("SC5", "SC4", "SC2", "SC1")
                        for a in atoms if a["resid"] == site["resid"] and a["name"] == name]
        if vs["function"] != 2 or vs["constructors"] != constructors or site["mass"] != 0.0:
            raise ValueError("M3_TRP_virtual_site_semantics_mismatch")
        if any(atoms[i - 1]["mass"] != 36.0 for i in constructors):
            raise ValueError("M3_TRP_virtual_constructor_mass_mismatch")
    return atoms, virtual


def weighted_position(contributors: list[dict]) -> list[float]:
    total = sum(x["effective_weight"] for x in contributors)
    if total <= 0:
        raise ValueError("mapping_weight_zero")
    return [sum(x["effective_weight"] * x["position_A"][dim] for x in contributors) / total
            for dim in range(3)]


def map_heavy_start(aa_pdb: bytes, itp: bytes, sequence: str, model: str, source: Path = SOURCE) -> dict:
    if model not in ("M2", "M3"):
        raise ValueError("mapping_model_unknown")
    verify_sources(source)
    aa = read_heavy_pdb(aa_pdb, sequence)
    topology, virtual = parse_itp(itp, sequence, model)
    rules = m2_rules(source) if model == "M2" else m3_rules(source)
    indexed = {(a["resid"], a["name"]): a for a in aa}
    beads = []
    for site in topology:
        group = dict(rules[site["resname"]][site["name"]])
        if model == "M3" and site["resid"] == 3 and site["name"] == "BB":
            group["OXT"] = 1.0
        contributors = []
        for name, weight in group.items():
            atom = indexed.get((site["resid"], name))
            if atom is not None and weight > 0:
                mass = MASS[name[0]]
                contributors.append({"aa_serial": atom["serial"], "atomname": name,
                                     "mapping_weight": weight, "mapping_mass": mass,
                                     "effective_weight": weight * mass,
                                     "position_A": atom["position_A"]})
        position = weighted_position(contributors)
        beads.append({**site, "raw_position_A": position, "topology_evaluated_position_A": list(position),
                      "aa_contributors": contributors,
                      "native_declared_mapping_weights": group,
                      "source_group_atoms_absent": [name for name in group if (site["resid"], name) not in indexed],
                      "source_group_zero_weight": [name for name, weight in group.items() if weight == 0]})
    virtual_receipts = []
    for vs in virtual:
        parent = [{"effective_weight": topology[i - 1]["mass"],
                   "position_A": beads[i - 1]["topology_evaluated_position_A"]} for i in vs["constructors"]]
        evaluated = weighted_position(parent)
        beads[vs["site"] - 1]["topology_evaluated_position_A"] = evaluated
        virtual_receipts.append({**vs, "rule": "function_2_constructor_center_of_mass",
                                 "constructor_masses": [x["effective_weight"] for x in parent],
                                 "raw_to_evaluated_displacement_nm": math.sqrt(sum(
                                     (x - y) ** 2 for x, y in zip(evaluated, beads[vs["site"] - 1]["raw_position_A"]))) / 10.})
    return {"schema": "mono-heavy-start-mapping-v0.1", "sequence": sequence, "model": model,
            "input_semantics": "PeptideBuilder_heavy_only_available_atoms_native_mass_renormalization",
            "source_manifest_sha256": digest((source / "MANIFEST.json").read_bytes()),
            "AA_pdb_sha256": digest(aa_pdb), "ITP_sha256": digest(itp), "position_unit": "angstrom",
            "BB_Cterminal_OXT": "excluded_by_legacy_native_group" if model == "M2" else "included_by_native_Cter_modification",
            "AA_full_hydrogen_reader_status": "NOT_CLOSED_ALIAS_AND_INVENTORY_MANIFEST_REQUIRED",
            "beads": beads, "virtual_sites": virtual_receipts}


def compare_baseline(mapping: dict, cg_pdb: bytes, tolerance_nm: float = 0.001) -> dict:
    cg = read_heavy_pdb(cg_pdb, mapping["sequence"], cg=True)
    if [(a["resid"], a["resname"], a["name"]) for a in cg] != [
            (a["resid"], a["resname"], a["name"]) for a in mapping["beads"]]:
        raise ValueError("baseline_CG_identity_mismatch")
    rows = []
    for a, b in zip(cg, mapping["beads"]):
        error = math.sqrt(sum((x - y) ** 2 for x, y in zip(a["position_A"], b["raw_position_A"]))) / 10.
        rows.append({"index": b["index"], "resid": b["resid"], "name": b["name"], "raw_error_nm": error})
    real_rows = [r for r in rows if r["index"] not in {v["site"] for v in mapping["virtual_sites"]}]
    return {"baseline_CG_sha256": digest(cg_pdb), "tolerance_nm": tolerance_nm,
            "raw_all_sites_pass": all(r["raw_error_nm"] <= tolerance_nm for r in rows),
            "real_sites_pass": all(r["raw_error_nm"] <= tolerance_nm for r in real_rows),
            "max_raw_error_nm": max(r["raw_error_nm"] for r in rows), "rows": rows,
            "SC3_topology_evaluated_vs_raw_baseline": "NOT_ASSERTED_EQUAL; actual_virtual_rule_reported_separately"}


def render_cg_pdb(mapping: dict, *, coordinate_semantics: str) -> bytes:
    """Pure serializer; caller must explicitly choose raw or virtual-evaluated."""
    if coordinate_semantics not in ("raw_initialization", "topology_evaluated"):
        raise ValueError("CG_coordinate_semantics_must_be_explicit")
    position_key = "raw_position_A" if coordinate_semantics == "raw_initialization" else "topology_evaluated_position_A"
    rows = []
    for atom in mapping["beads"]:
        x, y, z = atom[position_key]
        rows.append(f"ATOM  {atom['index']:5d} {atom['name']:<4s} {atom['resname']:3s} A{atom['resid']:4d}    "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00              ")
    last = mapping["beads"][-1]
    rows.extend((f"TER   {last['index'] + 1:5d}      {last['resname']:3s} A{last['resid']:4d}", "END"))
    return ("\n".join(rows) + "\n").encode("ascii")


def baseline_cases() -> list[dict]:
    from mono_cg_stiffness_prepare import MOTHERS
    output = []
    for sequence in starts.SEQUENCES:
        if "F" in sequence:
            aa = BASE / f"m2_baseline_source_v0_1/{sequence}/aa_{sequence}.pdb"
            m2 = BASE / f"m2_baseline_source_v0_1/{sequence}"
            m3cg = DERIVED / f"AZ_scfix_v3_20260930/package_v3b/inputs/cg_mono/{sequence}.pdb"
            m2itp = m2 / "PEP_A.itp"
        else:
            root = DERIVED / f"WWK_topology_20261004/remote_copy/{sequence}"
            aa, m2 = root / f"aa_{sequence}.pdb", root / "m2"
            m3cg = root / "m3/cg_mono.pdb"
            m2itp = m2 / "PEP_A.itp"
        for model, itp, cg in (("M2", m2itp, m2 / "cg_mono.pdb"),
                               ("M3", MOTHERS[sequence].path, m3cg)):
            if model == "M3" and digest(itp.read_bytes()) != MOTHERS[sequence].sha256:
                raise ValueError("baseline_M3_mother_ITP_sha_mismatch")
            mapping = map_heavy_start(aa.read_bytes(), itp.read_bytes(), sequence, model)
            output.append({"sequence": sequence, "model": model, "aa_path": str(aa),
                           "itp_path": str(itp), "cg_path": str(cg),
                           "mapping": mapping, "baseline_regression": compare_baseline(mapping, cg.read_bytes())})
    return output


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline-regression", action="store_true", required=True,
                        help="Read-only six-sequence × two-model source regression; no output writes")
    parser.parse_args()
    print(json.dumps(baseline_cases(), indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
