"""v2 pure-array consumer and native-frame reader, not a scientific read GO.

Entry points take already bound trajectory transport. No filesystem science
reader CLI is supplied until root seals the protocol and observer definition.
"""
from __future__ import annotations
import importlib.util
import math
import re
import sys
import numpy as np
import mono_production_contract_v0_1 as contract


def load_bound(name, rel):
    contract.bound(contract.BASE / rel, contract.PINS[rel])
    sys.path.insert(0, str(contract.BASE))
    try:
        spec = importlib.util.spec_from_file_location(name, contract.BASE / rel)
        module = importlib.util.module_from_spec(spec)
        sys.modules[name] = module
        spec.loader.exec_module(module)
        return module
    finally: sys.path.pop(0)


BINS = load_bound("bound_production_bins", "mono_bin_contract.py")
SAMPLING = load_bound("bound_production_sampling", "mono_sampling_diagnostics.py")
STATS = load_bound("bound_production_statistics", "mono_distribution_statistics.py")
PBC = load_bound("bound_production_pbc", "readiness_v0_1_20261007/mono_physical_pbc_v0_1.py")
PROJECTION = load_bound("bound_production_projection", "readiness_v0_1_20261007/mono_native_projection_v0_1.py")
require = contract.require
STATE_DEFINITION = {"schema": "mono-v2-fixed-state-definitions-candidate-v0.1", "protocol_sha256": contract.PROTOCOL_SHA,
    "phi_psi": "alphaR phi[-180,0) psi(-120,50]; beta phi[-180,-90) psi>50 or<=-120; PPII phi[-90,0) samepsi; other phi>=0",
    "rotamer": "gminus[-120,0); gplus[0,120); trans elsewhere after periodic[-180,180)",
    "CG_phi": "same predefined gminus/gplus/trans three-sector operation as rotamers", "CG_d": "primary d42 bins",
    "definitions_are_operational_partitions_not_physical_state_truth": True,
    "major_population": .05, "major_visited_runs": 4, "major_entries": 10, "sustained_ns": .1}
STATE_SHA = contract.sha(contract.canonical(STATE_DEFINITION))


def state_binding(ids):
    return {"schema": SAMPLING.STATE_CONTRACT_SCHEMA, "contract_sha256": STATE_SHA,
            "state_ids": list(ids), "definition_origin": "EXTERNALLY_FROZEN_PRE_OUTPUT"}


def periodic(values):
    return (np.asarray(values, dtype=float) + 180) % 360 - 180


def rotamer(values):
    angles = periodic(values)
    return np.where((angles >= -120) & (angles < 0), 0,
                    np.where((angles >= 0) & (angles < 120), 1, 2)).astype(np.int64)


def phi_psi_region(phi, psi):
    phi, psi = periodic(phi), periodic(psi)
    require(phi.shape == psi.shape, "phi_psi_shape")
    outside = (psi > 50) | (psi <= -120)
    return np.where(phi >= 0, 3, np.where(~outside, 0,
            np.where(phi < -90, 1, 2))).astype(np.int64)


def aa_chemical(atoms, whole):
    indexed = {(a["resid"], a["name"]): p for a, p in zip(atoms, whole)}
    def one(r, name):
        require((r, name) in indexed, "chemical_atom_missing:" + str((r, name)))
        return indexed[r, name]
    def tor(refs): return PROJECTION.torsion([one(*ref) for ref in refs])
    residues = {a["resid"]: a["resname"] for a in atoms}
    aromatic = sorted(r for r in residues if residues[r] in ("PHE", "TRP"))
    require(len(aromatic) == 2, "chemical_aromatic_count")
    centers, normals, output = [], [], {}
    for i, r in enumerate(aromatic, 1):
        names = ("CG", "CD1", "CD2", "CE1", "CE2", "CZ") if residues[r] == "PHE" else ("CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2")
        points = np.asarray([one(r, name) for name in names])
        center = np.mean(points, axis=0)
        _, singular, vh = np.linalg.svd(points - center)
        require(singular[1] > 1e-12, "aromatic_plane_degenerate")
        centers.append(center); normals.append(vh[-1])
        output[f"aromatic{i}_chi1"] = tor([(r, x) for x in ("N", "CA", "CB", "CG")])
        output[f"aromatic{i}_chi2"] = tor([(r, x) for x in ("CA", "CB", "CG", "CD1")])
        output[f"aromatic{i}_resname"] = residues[r]
    output["r_cc"] = float(np.linalg.norm(centers[0] - centers[1]))
    output["theta_pp"] = math.degrees(math.acos(min(1., abs(float(np.dot(normals[0], normals[1]))))))
    lys = [r for r in residues if residues[r] == "LYS"]
    require(len(lys) == 1, "lys_count")
    for i, names in enumerate((("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD"), ("CB", "CG", "CD", "CE"), ("CG", "CD", "CE", "NZ")), 1):
        output[f"lys_chi{i}"] = tor([(lys[0], x) for x in names])
    for r in (1, 2): output[f"psi{r}"] = tor([(r, "N"), (r, "CA"), (r, "C"), (r + 1, "N")])
    for r in (2, 3): output[f"phi{r}"] = tor([(r - 1, "C"), (r, "N"), (r, "CA"), (r, "C")])
    for r in (1, 2): output[f"omega{r}"] = tor([(r, "CA"), (r, "C"), (r + 1, "N"), (r + 1, "CA")])
    output.update({"phi1": None, "psi3": None})
    return output


def read_aa_frame(native_atoms, edges, coordinates, box, cutoffs, itp, sequence, configuration, model):
    gate = PBC.image_gate(coordinates, edges, box, cutoffs)
    whole = gate["whole_coordinates_nm"]
    mapping = PROJECTION.project_native_frame(native_atoms, whole, itp, sequence, configuration, model)
    local = PROJECTION.local_observables(mapping)
    return {"local": local, "chemical": aa_chemical(native_atoms, whole), "physical_gate": gate,
            "observer_definition": mapping["schema"], "root_observer_adoption_required": True}


def cg_graph(itp, sequence, model):
    mapper, _ = PROJECTION.bound_modules()
    atoms, virtual = mapper.parse_itp(itp, sequence, model)
    section, edges = None, set()
    for raw in itp.decode().splitlines():
        code = raw.split(";", 1)[0].strip()
        match = re.fullmatch(r"\[\s*(.*?)\s*\]", code)
        if match: section = match.group(1).strip().lower(); continue
        if not code or code.startswith("#"): continue
        if section in ("bonds", "constraints"):
            f = code.split(); edges.add(tuple(sorted((int(f[0]), int(f[1])))))
    for vs in virtual:
        # Geometric edges are NOT fictitious force-field bonds.
        for parent in vs["constructors"]: edges.add(tuple(sorted((vs["site"], parent))))
    return atoms, sorted(edges), virtual


def read_cg_frame(itp, sequence, model, coordinates, box, cutoffs):
    atoms, edges, virtual = cg_graph(itp, sequence, model)
    require(len(atoms) == len(coordinates), "CG_coordinate_inventory")
    whole, _ = PBC.whole_molecule(coordinates, edges, box)
    for vs in virtual:
        parents = [atoms[i - 1] for i in vs["constructors"]]
        total = sum(a["mass"] for a in parents)
        require(total > 0, "CG_virtual_parent_mass")
        whole[vs["site"] - 1] = [sum(atoms[i - 1]["mass"] * whole[i - 1][k] for i in vs["constructors"]) / total for k in range(3)]
    gate = PBC.image_gate(whole, edges, box, cutoffs)
    mapping = {"beads": [{**a, "evaluated_position_nm": p} for a, p in zip(atoms, gate["whole_coordinates_nm"])]}
    return {"local": PROJECTION.local_observables(mapping), "physical_gate": gate,
            "virtual_rebuild": virtual, "fake_box_used": False}


def validate_group_receipts(receipts, matrix, sequence, configuration):
    require(len(receipts) == 6 and {r["start"] for r in receipts} == set(contract.STARTS), "group_six_starts")
    expected = {r["run_id"]: r for r in matrix["runs"] if r["sequence"] == sequence and r["configuration"] == configuration}
    require({r["run_id"] for r in receipts} == set(expected), "group_run_identity")
    lengths = {r["production_duration_ns"] for r in receipts}
    require(len(lengths) == 1, "group_unequal_decision_round_duration")
    duration = lengths.pop()
    for r in receipts:
        require(r["start"] == expected[r["run_id"]]["start"], "receipt_run_start_binding")
        require(r["technical_status"] == "PRODUCTION_TECHNICAL_DONE", "technical_failure_not_scientific_negative")
        require(r["protocol_sha256"] == matrix["protocol_sha256"] and r["seed_roles"] == expected[r["run_id"]]["seed_roles"], "receipt_protocol_seed_drift")
        e = expected[r["run_id"]]
        require(e["initial_ns"] <= duration <= e["maximum_ns"] and duration % e["extension_ns"] == 0, "duration_outside_fixed_rounds")
    return sorted(receipts, key=lambda r: r["start"])


def diagnose_group(local_runs, chemical_runs=None, *, pipeline, n_bootstrap=10000, seed=734920):
    require(pipeline in ("AA", "CG") and len(local_runs) == 6, "diagnostic_group")
    dt = .01 if pipeline == "AA" else .02
    local = SAMPLING.apply_fixed_discard([np.asarray([[r[k] for k in ("d", "phi_a", "phi_b", "theta_BBB")] for r in run]) for run in local_runs], pipeline=pipeline, dt_ns=dt)["runs"]
    chem = None
    if pipeline == "AA":
        require(chemical_runs is not None and len(chemical_runs) == 6, "AA_chemical_required")
        discarded = int(math.ceil(10 / dt))
        chem = [run[discarded:] for run in chemical_runs]
        require(all(len(c) == len(l) for c, l in zip(chem, local)), "chemical_local_frames_ne")
    encoded = {grid: [BINS.encode_seven_readouts(d_nm=run[:, 0], phi_a_deg=run[:, 1], phi_b_deg=run[:, 2], theta_bbb_deg=run[:, 3], grid=grid) for run in local] for grid in BINS.GRID_NAMES}
    states = {}
    if pipeline == "CG":
        for name, column in (("phi_a", 1), ("phi_b", 2)):
            states[name] = ([rotamer(run[:, column]) for run in local], state_binding(range(3)))
        states["d"] = ([np.asarray(e.rows)[:, 0] for e in encoded[BINS.PRIMARY]], state_binding(range(42)))
    else:
        states["phi2_psi2"] = ([phi_psi_region([r["phi2"] for r in run], [r["psi2"] for r in run]) for run in chem], state_binding(range(4)))
        for key in ("aromatic1_chi1", "aromatic2_chi1", "lys_chi1"):
            states[key] = ([rotamer([r[key] for r in run]) for run in chem], state_binding(range(3)))
        for i in (1, 2):
            if chem[0][0][f"aromatic{i}_resname"] == "TRP":
                key = f"aromatic{i}_chi2"
                states[key] = ([rotamer([r[key] for r in run]) for run in chem], state_binding(range(3)))
    iats = []
    for run_index, run in enumerate(local):
        rows = [SAMPLING.estimate_iat(run[:, 0], dt_ns=dt)]
        rows += [SAMPLING.estimate_periodic_angle_iat(run[:, column], dt_ns=dt) for column in (1, 2)]
        if chem is not None:
            c = chem[run_index]
            rows += [SAMPLING.estimate_iat([r["r_cc"] for r in c], dt_ns=dt)]
            keys = ["phi2", "psi2", "aromatic1_chi1", "aromatic2_chi1"]
            keys += [f"aromatic{i}_chi2" for i in (1, 2) if c[0][f"aromatic{i}_resname"] == "TRP"]
            rows += [SAMPLING.estimate_periodic_angle_iat([r[k] for r in c], dt_ns=dt) for k in keys]
        for runs, binding in states.values():
            rows += [SAMPLING.estimate_iat((runs[run_index] == state).astype(int), dt_ns=dt, series_kind="state_indicator") for state in binding["state_ids"]]
        iats.append(rows)
    lengths = [len(r) for r in local]
    plan = SAMPLING.derive_block_plan(iats, run_lengths=lengths, dt_ns=dt)
    halves = [SAMPLING.derive_block_plan([iats[i] for i in group], run_lengths=[lengths[i] for i in group], dt_ns=dt, expected_run_count=3) for group in ((0, 2, 4), (1, 3, 5))]
    s1 = [SAMPLING.assess_s1_start_memory([np.asarray(e.rows)[:, i] for e in encoded[BINS.PRIMARY]], n_bins=encoded[BINS.PRIMARY][0].n_bins[i], odd_block_plan=halves[0], even_block_plan=halves[1], n_bootstrap=n_bootstrap, seed=seed + i * 100) for i in range(7)]
    s2, s3, s4 = {}, {}, {}
    for i, (name, (runs, binding)) in enumerate(states.items()):
        s2[name] = SAMPLING.assess_s2_state_exchange(runs, state_contract=binding, dt_ns=dt)
        s3[name] = SAMPLING.assess_s3_population_drift(runs, state_contract=binding)
        s4[name] = SAMPLING.bootstrap_state_population_error(runs, state_contract=binding, block_plan=plan, n_bootstrap=n_bootstrap, seed=seed + 1000 + i * 100)
    sufficient = plan["status"] == "BLOCK_APPROX_CALIBRATED" and all(r["status"] == "PASS" for r in s1 + list(s2.values()) + list(s3.values()) + list(s4.values()))
    return {"pipeline": pipeline, "encoded": encoded, "block_plan": plan, "iat_by_run": iats,
            "S1": s1, "S2": s2, "S3": s3, "S4": s4, "sampling_valid": sufficient,
            "sampling_status": "SAMPLING_SUFFICIENT" if sufficient else "NOT_YET_SUFFICIENT",
            "state_definition_sha256": STATE_SHA, "state_definition_requires_root_seal": True}


def compare_groups(x, y, *, n_bootstrap=10000, seed=294673):
    valid = x["sampling_valid"] and y["sampling_valid"]
    if not valid:
        return {"status": "UNKNOWN", "reason": "S1_S4_OR_BLOCK_APPROX_UNCALIBRATED", "components": [{"classification": "UNKNOWN"} for _ in range(7)]}
    b = max(x["block_plan"]["b_frames"], y["block_plan"]["b_frames"])
    outputs = {}
    for grid in BINS.GRID_NAMES:
        xr, yr = x["encoded"][grid], y["encoded"][grid]
        try:
            pairs = [STATS.centered_circular_block_bootstrap_tvd([e.rows for e in xr], [e.rows for e in yr], n_bins=xr[0].n_bins, bmax=block,
                     min_blocks_per_run=5, n_bootstrap=n_bootstrap, seed=seed + offset, delta=.1, sampling_valid=True) for offset, block in enumerate((b, 2 * b))]
        except STATS.MonoDistributionStatisticsError as exc:
            return {"status": "UNKNOWN", "reason": "PAIR_BLOCK_APPROX_UNCALIBRATED:" + str(exc),
                    "components": [{"classification": "UNKNOWN"} for _ in range(7)], "b_frames": b, "two_b_frames": 2 * b}
        rows = []
        for first, second in zip(pairs[0]["components"], pairs[1]["components"]):
            radius = max(first["radius"], second["radius"])
            result = STATS.classify_probability_vectors(first["p_x"], first["p_y"], radius=radius, delta=.1, sampling_valid=True)
            rows.append({**result, "classification": result["classification"].upper(), "r95_pair_b": first["radius"], "r95_pair_2b": second["radius"],
                         "precision_status": "PRECISION_WARNING" if radius > .05 else "PRECISION_TARGET_MET",
                         "boundary_extension_candidate": result["classification"] == "borderline"})
        outputs[grid] = rows
    return {"status": "CALIBRATED_MARGINAL_COMPARISONS", "components": [{**a, "coarse_classification": b["classification"], "BIN_SENSITIVE": a["classification"] != b["classification"]} for a, b in zip(outputs[BINS.PRIMARY], outputs[BINS.SENSITIVITY])],
            "b_frames": b, "two_b_frames": 2 * b, "outer_run_resampling": False, "run_weight": 1 / 6, "joint_95_percent_claimed": False}
