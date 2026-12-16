#!/usr/bin/env python3
"""Mixed KWW/WKW N200 reader, preserving the signed 1 ns N200 definitions.

The new element is a per-molecule topology/coordinate map. Contact, geometry,
and endpoint kernels are imported unchanged. One preselected target is the
comparison unit. Full-box d and keys are saved on the same 600-frame grid;
no dense-grid, cluster, lifetime, or sampling claim is added here.
"""
from __future__ import annotations
import os
for _name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_name] = "1"
import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
from pathlib import Path
import sys
import time
import numpy as np
from species_map import build_species_map, aromatic_positions

HERE = Path(__file__).resolve().parent
LEGACY = HERE / "science/target_read.py"
IDENTITY = HERE / "science/target_identity.py"
if not LEGACY.is_file():
    LEGACY = HERE.parent / "G4_N200_FOURCELL/target_read.py"
    IDENTITY = HERE.parent / "G4_N200_FOURCELL/PARTNER_IDENTITY_20261029/target_identity.py"
sys.dont_write_bytecode = True


def module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    result = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(result)
    return result


old = module("mixed_reference_target_read", LEGACY)
ident = module("mixed_reference_identity", IDENTITY)
FIELDS = list(old.FIELDS)
WHOLE_FIELDS = FIELDS + ["O_coverage"]
ENV_FIELDS = ["volume_nm3", "peptide_mM", "Na_mM", "Cl_mM", "added_salt_pair_mM", "counterion_Cl_mM"]
STATUS = "MIXED_SEQUENCE_FIXED_TERM_READOUT_NOT_ROOT_OR_SAMPLING_ACCEPTED"
GRID = np.arange(500, 600000, 1000, dtype=np.int64)


def need(ok, why):
    if not ok:
        raise ValueError(why)


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def save_json(path, value):
    tmp = Path(path).with_suffix(Path(path).suffix + ".tmp")
    tmp.write_text(json.dumps(value, ensure_ascii=False, sort_keys=True, indent=2, allow_nan=False) + "\n")
    tmp.replace(path)


def gro_labels(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[1])
    need(len(lines) == n + 3, "gro_atom_count")
    return [(line[5:10].strip(), line[10:15].strip()) for line in lines[2:-1]]


def top_counts(path, row):
    section, items = "", []
    for raw in Path(path).read_text().splitlines():
        line = raw.split(";", 1)[0].strip()
        if not line or line.startswith("#"):
            continue
        if line.startswith("["):
            section = line.strip("[] ").strip()
        elif section == "molecules":
            name, count = line.split()
            items.append((name, int(count)))
    need(items[:2] == [(row["target_type"], 1), (row["partner_type"], 199)], "target_first_molecule_order")
    need(len(dict(items)) == len(items), "duplicate_molecule_name")
    counts = dict(items)
    need(set(counts) == {row["target_type"], row["partner_type"], "W", "NA", "CL"}, "unregistered_species")
    need(counts["NA"] == 241 and counts["CL"] == 441 and counts["W"] > 0, "ion_water_stoichiometry")
    return counts


def runtime_top(run):
    """The runner preserves topol.top and solvates/ionizes system.top."""
    run = Path(run)
    return run/"system.top" if (run/"system.top").is_file() else run/"topol.top"


def specs_for_run(run, row):
    ts, ps = row["target_sequence"], row["partner_sequence"]
    need(ts in ("KWW", "WKW") and ps in ("KWW", "WKW"), "registered_sequences")
    for name in ("target.itp", "partners.itp"):
        require_all_a((run/name).read_text())
    target = old.topology(run / "target.itp", ts)
    partner = old.topology(run / "partners.itp", ps)
    if ts == ps:
        need(target == partner, "same_sequence_geometry_disagrees")
    return {ts: target, ps: partner}


def require_all_a(text):
    section, terms = "", []
    for raw in text.splitlines():
        line = raw.split(";", 1)[0].strip()
        if line.startswith("["):
            section = line.strip("[] ").strip()
        elif section == "dihedrals" and line and not line.startswith("#"):
            tokens = line.split()
            if len(tokens) == 8 and tokens[4] == "1":
                need("SC-BB-BB-SC" in raw, "unregistered_orientation_term")
                terms.append(float(tokens[6]))
    need(terms == [75.,75.], "all_A_orientation_terms_required")


def smoke_run(run, gro):
    """One real initial coordinate check, not a production/science result."""
    run, gro = Path(run).resolve(), Path(gro).resolve()
    row = json.loads((run/"RUN_IDENTITY.json").read_text())
    need(row["N"] == 200 and row["target_id_0based"] == 0, "registered_N200_target")
    counts = top_counts(runtime_top(run), row)
    specs = specs_for_run(run, row)
    sequences = [row["target_sequence"]]+[row["partner_sequence"]]*199
    mapping = build_species_map(sequences, specs, gro_labels(gro), trailing_atom_count=counts["W"]+682)
    xyz, box = old.read_gro(gro)
    value = mixed_frame(xyz, box, specs, mapping)
    return {"status":"ENGINEERING_INITIAL_FRAME_MAP_PASS_NOT_PRODUCTION_OR_SCIENTIFIC_RESULT",
            "run_id":row["run_id"], "checked_molecules":200, "checked_atoms":len(xyz),
            "checked_aromatic_keys":len(value["residue_keys"]), "coordinate_sha256":sha(gro),
            "scientific_result":False}


def mixed_frame(xyz, box, specs, mapping):
    """Same numerical kernels, now selecting each molecule's own ordered sites."""
    box = np.asarray(box, dtype=float)
    need(box.shape == (3,) and np.all(box > 2.2), "orthorhombic_box_required")
    xyz = np.asarray(xyz, dtype=float)
    need(np.isfinite(xyz).all(), "nonfinite_coordinates")
    n, target = len(mapping.molecules), mapping.target_id
    sites = np.asarray(aromatic_positions(xyz, mapping), dtype=float)
    _, edge_count, partners, keys = old.site_partner_sets_with_residue_keys(sites, box, n, [5, 5], .60)
    totals, replay, _, _ = old.partner_counts_from_residue_keys(n, keys.tolist())
    need(replay == partners, "partner_key_replay")
    distances = old.site_center_distances(sites, box, n, [5, 5])
    degree = np.zeros(n, dtype=int)
    for key in keys:
        a, b = divmod(int(key), 2*n)
        degree[a//2] += 1
        degree[b//2] += 1
    values = []
    for i, mol in enumerate(mapping.molecules):
        spec = specs[mol.sequence]
        x = old.whole(xyz[mol.offset:mol.offset+mol.atom_count], box, spec["edges"])
        for v, parents in spec["virtual"]:
            masses = [spec["atoms"][j]["mass"] for j in parents]
            need(all(m is not None and m > 0 for m in masses), "virtual_parent_masses")
            need(np.linalg.norm(np.average(x[parents], axis=0, weights=masses)-x[v]) < .004, "native_virtual_coordinate")
        geo = old.local_observables({"beads": [dict(a, evaluated_position_nm=p.tolist()) for a, p in zip(spec["atoms"], x)]})
        need(abs(geo["d"]-distances[i]) < 1e-10, "distance_kernel_regression")
        first, second = partners[i]
        a, b, shared, union = len(first), len(second), len(first & second), len(first | second)
        need(union == a+b-shared, "union_identity")
        values.append([geo[k] for k in FIELDS[:4]] + [a, b, shared, union, int(degree[i]),
                      shared/union if union else np.nan, a-shared, b-shared, old.random_jaccard(a, b, n-1)])
    values = np.asarray(values, dtype=float)
    covered = values[:, 7] > 0
    means = {key: float(values[:, i].mean()) for i, key in enumerate(FIELDS) if key not in ("O", "random_E_Jaccard")}
    means["O"] = float(values[covered, 9].mean()) if covered.any() else None
    means["random_E_Jaccard"] = float(values[covered, 12].mean()) if covered.any() else None
    means["O_coverage"] = float(covered.mean())
    means["actual_peptide_mM"] = n / (.602214076*np.prod(box))*1000
    bits, static = ident.decode_target(keys, n, target)
    reference = values[target, [FIELDS.index(k) for k in ident.STATIC_FIELDS]]
    need(np.array_equal(static, reference, equal_nan=True), "target_static_key_regression")
    return {"values": values, "whole_box": means, "residue_keys": keys, "presence": bits,
            "aromatic_edges": edge_count, "count_identity": totals}


def read_run(run, xtc, out):
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    run, xtc, out = Path(run).resolve(), Path(xtc).resolve(), Path(out).resolve()
    row = json.loads((run / "RUN_IDENTITY.json").read_text())
    need(row["N"] == 200 and row["target_id_0based"] == 0 and row["production_ns"] == 600, "registered_N200_target_duration")
    for name in ("target_state", "partner_state"):
        if name in row:
            need(row[name] == "A", "mixed_sequence_package_all_A_only")
    counts = top_counts(runtime_top(run), row)
    specs = specs_for_run(run, row)
    sequences = [row["target_sequence"]] + [row["partner_sequence"]]*199
    if "species" in row:
        need(row["species"] == sequences, "declared_species_order")
    label_path = run / "npt.gro" if (run / "npt.gro").is_file() else run / "system.gro"
    mapping = build_species_map(sequences, specs, gro_labels(label_path), trailing_atom_count=counts["W"]+682)
    paths = {name: run/name for name in ("RUN_IDENTITY.json", "target.itp", "partners.itp", "topol.top", "md.tpr", "md.mdp")}
    paths["runtime_topology"] = runtime_top(run)
    paths.update({"trajectory": xtc, "atom_labels": label_path, "reader": Path(__file__), "species_map": HERE/"species_map.py",
                  "reference_reader": LEGACY, "identity_kernel": IDENTITY, "frozen_math": LEGACY.parent/"package/science/frozen_math.py"})
    need(all(p.is_file() for p in paths.values()), "source_missing")
    stamps = {key: (p.stat().st_size, p.stat().st_mtime_ns) for key,p in paths.items()}
    need(not out.exists(), "new_output_directory_required")
    out.mkdir(parents=True)
    targets, all_values, times, boxes, keys, offsets, whole, presence = [], [], [], [], [], [0], [], []
    started = time.monotonic()
    with XTCFile(str(xtc), "r") as stream:
        for index in range(30001):
            try:
                fr = stream.read()
            except (EOFError, StopIteration) as error:
                raise RuntimeError("incomplete600ns_at_frame_"+str(index)) from error
            need(len(fr.x) == mapping.total_atom_count, "XTC_atom_count")
            need(abs(float(fr.time)-index*20) < .05 and int(fr.step) == index*1000, "production_20ps_step_grid")
            if index % 50 != 25:
                continue
            box = np.asarray(fr.box, dtype=float)
            need(np.max(np.abs(box-np.diag(np.diag(box)))) < 1e-7, "orthorhombic_frame")
            result = mixed_frame(fr.x, np.diag(box), specs, mapping)
            targets.append(result["values"][0]); all_values.append(result["values"])
            times.append(int(round(float(fr.time)))); boxes.append(np.diag(box)); whole.append(result["whole_box"])
            presence.append(result["presence"])
            keys.extend(result["residue_keys"].tolist()); offsets.append(len(keys))
            if len(times) % 50 == 0:
                save_json(out/"LIVE.json", {"run_id": row["run_id"], "science_frames": len(times), "total_science_frames": 600,
                                           "elapsed_seconds": time.monotonic()-started})
        try:
            stream.read()
        except (EOFError, StopIteration):
            pass
        else:
            raise RuntimeError("extra_production_frames")
    need(np.array_equal(times, GRID), "fixed600_frame_grid")
    target, all_values, boxes = np.asarray(targets), np.asarray(all_values), np.asarray(boxes)
    whole_matrix = np.asarray([[r[k] if r[k] is not None else np.nan for k in WHOLE_FIELDS] for r in whole])
    volume = boxes.prod(axis=1)
    factor = 1000/(.602214076*volume)
    environment = np.column_stack([volume, factor*200, factor*241, factor*441, factor*241, factor*200])
    arrays, event_report = ident.endpoint_events(np.asarray(presence, dtype=bool), np.asarray(times), 0)
    need(all((p.stat().st_size,p.stat().st_mtime_ns) == stamps[key] for key,p in paths.items()), "source_changed_during_read")
    sources = {key: {"name": p.name, "sha256": sha(p), "bytes": p.stat().st_size} for key,p in paths.items()}
    need(all((p.stat().st_size,p.stat().st_mtime_ns) == stamps[key] for key,p in paths.items()), "source_changed_during_hash")
    common = dict(time_ps=np.asarray(times), target_id=np.asarray(0), n_peptides=np.asarray(200))
    np.savez_compressed(out/"TARGET_FRAMES.npz", values=target, fields=np.asarray(FIELDS), box_nm=boxes,
                        residue_keys=np.asarray(keys,dtype=np.int64), residue_key_offsets=np.asarray(offsets,dtype=np.int64), **common)
    np.savez_compressed(out/"MOLECULE_FRAMES.npz", values=all_values, fields=np.asarray(FIELDS),
                        sequence=np.asarray(sequences), molecule_ids=np.arange(200), box_nm=boxes, **common)
    np.savez_compressed(out/"WHOLE_BOX_FRAMES.npz", values=whole_matrix, fields=np.asarray(WHOLE_FIELDS),
                        environment=environment, environment_fields=np.asarray(ENV_FIELDS), **common)
    static = target[:, [FIELDS.index(k) for k in ident.STATIC_FIELDS]]
    np.savez_compressed(out/"TARGET_EVENTS.npz", static_values=static, static_fields=np.asarray(ident.STATIC_FIELDS),
                        event_fields=np.asarray(ident.EVENT_FIELDS), **common, **arrays)
    windows = {}
    for name, start in (("primary",0), ("late",300)):
        windows[name] = {"target_run_mean":old.reduce_values(target[start:start+300]),
                         "target_blocks":[old.reduce_values(target[k:k+50]) for k in range(start,start+300,50)],
                         "environment_run_mean":dict(zip(ENV_FIELDS,environment[start:start+300].mean(axis=0).tolist()))}
    output = {"status":STATUS,"UTC":datetime.now(timezone.utc).isoformat(),"run_identity":row,
              "molecule_counts":counts,"source_files":sources,"arrays_sha256":{p.name:sha(p) for p in out.glob("*.npz")},
              "windows":windows,"window_indices":[["primary",0,300],["late",300,600]],
              "identity_window_lag_reports":event_report,"state_order":list(ident.STATE_ORDER),
              "lags_ps":list(ident.LAGS_PS),"windows_ps_inclusive":ident.WINDOWS,
              "site_definition":"Each molecule uses its own sequence; aromatic slots follow chain order. KWW W2/W3; WKW W1/W3.",
              "contact_key_rule":"Sorted unique low*(2*N)+high; endpoints=2*molecule+aromatic_slot; aromatic contacts, not covalent bonds.",
              "partner_d_source":"MOLECULE_FRAMES.npz holds each molecule's own d on exactly the same 1 ns sample grid.",
              "O_definition":"Mean of defined per-target/frame I_site/U, not ratio of averaged counts.",
              "geometry_note":"phi_a/b are chain-position SC-BB-BB-SC torsions, not aromatic ring-plane angles.",
              "replicate_unit":"one independent placement-design block; arm, frame and neighbour do not add replicates",
              "sampling_status":"NOT_ASSESSED","AA_CG_compatibility":"UNKNOWN","ROOT_acceptance":False,
              "continuous_lifetime":False,"dense_0p1ns_grid_computed":False}
    save_json(out/"RUN_SUMMARY.json", output)
    save_json(out/"COMPLETE.json", {"status":STATUS,"run_id":row["run_id"],"summary_sha256":sha(out/"RUN_SUMMARY.json"),
                                     "science_frames":600,"ROOT_acceptance":False,"sampling_certified":False})
    return output


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--run",type=Path,required=True); p.add_argument("--xtc",type=Path); p.add_argument("--out",type=Path)
    p.add_argument("--smoke-gro",type=Path)
    a=p.parse_args()
    if a.smoke_gro:
        need(a.xtc is None and a.out is None, "smoke_and_production_modes_separate")
        print(json.dumps(smoke_run(a.run,a.smoke_gro),ensure_ascii=False))
    else:
        need(a.xtc is not None and a.out is not None, "production_requires_xtc_and_out")
        result=read_run(a.run,a.xtc,a.out)
        print(json.dumps({"status":result["status"],"run_id":result["run_identity"]["run_id"]},ensure_ascii=False))
