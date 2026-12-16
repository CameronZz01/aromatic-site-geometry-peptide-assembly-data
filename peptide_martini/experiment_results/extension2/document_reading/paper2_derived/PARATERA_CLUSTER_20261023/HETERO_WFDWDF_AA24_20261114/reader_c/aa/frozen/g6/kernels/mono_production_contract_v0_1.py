"""Local inspectable 72-AA/180-CG contract. No launch or scientific read CLI.

This binds the original v2 rules, rather than sealing/adopting them. A new
heavy-only symmetric-terminal observer is explicit; it does not rename atoms.
"""
from __future__ import annotations
import argparse
import hashlib
import json
from pathlib import Path

BASE = Path(__file__).resolve().parent.parent
PROTOCOL = BASE.parent.parent / "paper2_single_peptide_AA_and_CG_strength_scan_preread_note_v2_2026-10-05.md"
SEQUENCES = ("KFF", "FKF", "FFK", "KWW", "WKW", "WWK")
STARTS = tuple(f"s{i}" for i in range(1, 7))
CONFIGURATIONS = ("AA-C", "AA-F", "M2", "M3-k0", "M3-k25", "M3-k50", "M3-k75")
ROLES = ("genion", "velocity", "nvt", "npt", "production")
PINS = {
    "starts_v0_1/MANIFEST.json": "83ddcf2594356ed8880f6063d7db358ae6bb6356d0bda5794712c87c51ab19b4",
    "cg_starts_v0_1/CONFIGURATION_BINDINGS.json": "f5e5b2439cd549d07f2f7ea88137c0431f8ca5d11bc65bb9d32a0e74def6ffb8",
    "mono_bin_contract.py": "3498379738871f0ffa443ae3f87f2f63a919a2ea14607172688e6af897ce978f",
    "mono_sampling_diagnostics.py": "574111bb437cd5c514b58792259e5464e153b165a3c4741e0c68d185bd9ce15e",
    "mono_distribution_statistics.py": "27cbe363f430b8eb3b656bc477eb59cbe41ff55a8212377d42e5916131d7882f",
    "readiness_v0_1_20261007/mono_native_projection_v0_1.py": "74ff5123d1edbd065b5ab5a967cf1f03bd1dc748db815d3d9e501a39dce5c23a",
    "readiness_v0_1_20261007/mono_physical_pbc_v0_1.py": "c15ef52be910f08fa058b52e0404ac16209f0533d028a04f12b6ecd26899b201",
}
PROTOCOL_SHA = "aa17afdf315c309ec3ee396dc5a9e0f5d06e17df56822f4dc1a82546ba7c2e78"


def require(ok, reason):
    if not ok: raise ValueError(reason)


def canonical(value):
    return (json.dumps(value, ensure_ascii=False, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def bound(path, digest):
    require(all(not parent.is_symlink() for parent in path.parents), "symlink_source_component:" + str(path))
    require(path.is_file() and not path.is_symlink(), "not_regular:" + str(path))
    raw = path.read_bytes()
    require(sha(raw) == digest, "binding_drift:" + str(path))
    return raw


def run_id(sequence, configuration, start):
    require(sequence in SEQUENCES and configuration in CONFIGURATIONS and start in STARTS, "run_context")
    return "mono_v2__" + sequence + "__" + configuration.replace("-", "_") + "__" + start


def seed_stream(sequence, configuration, start):
    # The four predeclared k values share random numbers ONLY in this group.
    family = "M3-paired" if configuration.startswith("M3-") else configuration
    return sequence + "/" + family + "/" + start


def seed_table():
    streams = sorted({seed_stream(s, c, t) for s in SEQUENCES for c in CONFIGURATIONS for t in STARTS})
    table, seen = {}, set()
    for stream in streams:
        table[stream] = {}
        for role in ROLES:
            raw = ("mono-v2-candidate-20261007/" + stream + "/" + role).encode()
            value = int.from_bytes(hashlib.sha256(raw).digest()[:8], "big") % 2147483646 + 1
            require(value not in seen and not 2026100700 <= value <= 2026100800, "seed_collision")
            seen.add(value)
            table[stream][role] = value
    require(len(table) == 144 and len(seen) == 720, "seed_cardinality")
    return table


def mdp(configuration, stage, seeds):
    require(configuration in CONFIGURATIONS and stage in ("nvt", "npt", "production"), "mdp_context")
    aa = configuration.startswith("AA-")
    dt = .002 if aa else .01 if stage == "nvt" else .02
    duration = (.1 if aa else .5) if stage == "nvt" else 1 if stage == "npt" else 200 if aa else 500
    restrained = stage != "production" if aa else stage == "nvt"
    rc = "1.2" if configuration == "AA-C" else "1.0" if aa else "1.1"
    values = {"integrator": "md", "dt": str(dt), "nsteps": str(round(duration * 1000 / dt)),
              "continuation": "no" if stage == "nvt" else "yes", "cutoff-scheme": "Verlet",
              "nstlist": "20", "verlet-buffer-tolerance": "0.005", "rlist": rc,
              "coulombtype": "PME" if aa else "Reaction-Field", "rcoulomb": rc, "rvdw": rc,
              "vdwtype": "Cut-off", "vdw-modifier": "Force-switch" if configuration == "AA-C" else "Potential-shift",
              "DispCorr": "EnerPres" if configuration == "AA-F" else "no",
              "constraints": "h-bonds" if aa else "none", "constraint-algorithm": "lincs",
              "lincs-iter": "1" if aa or configuration == "M2" else "2",
              "lincs-order": "4" if aa else "6" if configuration == "M2" else "8",
              "tcoupl": "v-rescale", "tc-grps": "Peptide Solvent", "tau-t": "1.0 1.0", "ref-t": "303 303",
              "pcoupl": "no" if stage == "nvt" else "c-rescale", "gen-vel": "yes" if stage == "nvt" else "no",
              "pbc": "xyz", "comm-mode": "Linear", "comm-grps": "System", "nstcomm": "100",
              "nstcalcenergy": "100", "nstenergy": "500", "nstlog": "500",
              "nstxout-compressed": str(round((10 if aa else 20) / dt)),
              "compressed-x-grps": "Peptide" if aa else "System",
              "nstxout": str(round(1000 / dt)) if aa else "0", "nstvout": "0", "nstfout": "0",
              "ld-seed": str(seeds[stage])}
    if aa: values.update({"pme-order": "4", "fourierspacing": "0.12"})
    else: values.update({"epsilon-r": "15", "epsilon-rf": "0", "coulomb-modifier": "Potential-shift"})
    if configuration == "AA-C": values["rvdw-switch"] = "1.0"
    if restrained: values.update({"define": "-DPOSRES" if aa else "-DMONO_BB_POSRES", "refcoord-scaling": "all"})
    if stage != "nvt":
        values.update({"pcoupltype": "isotropic", "tau-p": "5.0" if aa else "4.0" if stage == "npt" else "8.0",
                       "ref-p": "1.0", "compressibility": "4.5e-5" if aa else "3e-4"})
    if stage == "nvt": values.update({"gen-temp": "303", "gen-seed": str(seeds["velocity"])})
    return "".join(f"{key} = {value}\n" for key, value in values.items())


def build_contract():
    bound(PROTOCOL, PROTOCOL_SHA)
    for rel, digest in PINS.items(): bound(BASE / rel, digest)
    aa_starts = json.loads((BASE / "starts_v0_1/MANIFEST.json").read_bytes())["entries"]
    aa_index = {(row["sequence"], row["start"]): row for row in aa_starts}
    require(set(aa_index) == {(s, t) for s in SEQUENCES for t in STARTS}, "AA_start_matrix")
    cg = json.loads((BASE / "cg_starts_v0_1/CONFIGURATION_BINDINGS.json").read_bytes())["bindings"]
    cg_index = {(row["sequence"], "M2" if row["configuration"] == "M2.1" else row["configuration"], row["start"]): row for row in cg}
    require(len(cg_index) == 180, "CG_binding_matrix")
    table, runs = seed_table(), []
    for sequence in SEQUENCES:
        for configuration in CONFIGURATIONS:
            for start in STARTS:
                stream = seed_stream(sequence, configuration, start)
                if configuration.startswith("AA-"):
                    entry = aa_index[sequence, start]
                    inputs = {"heavy_pdb": {"relpath": "starts_v0_1/" + entry["pdb"], "sha256": entry["pdb_sha256"]},
                              "start_geometry": {"relpath": "starts_v0_1/" + entry["report"], "sha256": entry["report_sha256"]}}
                else:
                    entry = cg_index[sequence, configuration, start]
                    inputs = {"raw_cg_pdb": {"relpath": "cg_starts_v0_1/" + entry["pdb_relpath"], "sha256": entry["pdb_sha256"]},
                              "mapping_receipt": {"relpath": "cg_starts_v0_1/" + entry["mapping_receipt_relpath"], "sha256": entry["mapping_receipt_sha256"]},
                              "native_itp": {"relpath": str(Path(entry["itp_source_relpath"]).relative_to("paper2_derived/MONO_AA_CG")) if entry["itp_source_relpath"].startswith("paper2_derived/MONO_AA_CG/") else "../" + str(Path(entry["itp_source_relpath"]).relative_to("paper2_derived")), "sha256": entry["itp_sha256"]}}
                for item in inputs.values(): bound(BASE / item["relpath"], item["sha256"])
                aa = configuration.startswith("AA-")
                runs.append({"run_id": run_id(sequence, configuration, start), "sequence": sequence,
                             "configuration": configuration, "start": start, "seed_stream_id": stream,
                             "seed_roles": table[stream], "inputs": inputs,
                             "initial_ns": 200 if aa else 500, "extension_ns": 200 if aa else 500,
                             "maximum_ns": 600 if aa else 1500, "discard_ns": 10 if aa else 50,
                             "mdps": {stage: mdp(configuration, stage, table[stream]) for stage in ("nvt", "npt", "production")}})
    require(len({row["run_id"] for row in runs}) == 252, "run_id_collision")
    return {"schema": "mono-v2-production-contract-candidate-v0.1", "status": "LOCAL_CANDIDATE_NOT_SEALED_NOT_LAUNCHED",
            "protocol_sha256": PROTOCOL_SHA, "bound_implementation_sha256": PINS, "runs": runs,
            "seed_streams": table, "run_count": {"AA": 72, "CG": 180, "total": 252},
            "independent_stream_count": 144, "unique_role_seed_integers": 720,
            "CRN_scope": "same_sequence_same_start_four_M3_k_only_not_independent_replicates",
            "candidate_box_nm": 4.5, "candidate_added_salt_pairs": 8, "negative_counterions": 1,
            "observer": {"schema": "mono-native-symmetric-heavy-projection-v0.1",
                         "new_observable_not_legacy_native_H_mapping": True,
                         "CHARMM_terminal_names": ["OT1", "OT2"], "AMBER_terminal_names": ["O", "OXT"],
                         "terminal_oxygen_total_mapping_mass": {"M2": 16, "M3": 32},
                         "topology_or_dynamics_modified": False, "root_adoption_required": True},
            "budget_ns": {"AA_initial": 14400, "AA_maximum": 43200, "CG_initial": 90000, "CG_maximum": 270000},
            "GPU_day_hard_cap": None, "production_authorized": False,
            "blocking_gates": ["G0_protocol_seal_and_new_observer_adoption", "G1_full_forcefield_and_effective_inputs",
                               "G2_all_252_native_TPR_parameter_and_4k_effective_diff", "G3_all_252_uniform_box_physical_short_segments",
                               "G4_actual_trajectory_reader_full_fixture_integration", "G5_W_largest_1_2_3_4_calibration_and_hard_cap",
                               "G6_separate_preparation_production_extension_authorizations"]}


def summary(contract):
    return {key: contract[key] for key in ("schema", "status", "protocol_sha256", "run_count", "independent_stream_count",
                                          "unique_role_seed_integers", "budget_ns", "GPU_day_hard_cap", "blocking_gates")}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    contract = build_contract()
    print(canonical(contract if args.full else summary(contract)).decode(), end="")
