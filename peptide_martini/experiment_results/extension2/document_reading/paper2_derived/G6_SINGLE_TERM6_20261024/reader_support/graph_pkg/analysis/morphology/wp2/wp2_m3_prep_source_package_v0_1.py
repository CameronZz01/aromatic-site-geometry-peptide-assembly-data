"""Result-blind source renderer for all adapted-M3 B1/B2 preparation inputs.

The renderer reuses the smoke-proven packing protocol and equilibration semantics, expands every physical
GROMACS command into the prep ledger, and renders per-run MDP/config bytes from the already frozen 228-row
seed plan.  It performs no I/O, subprocess, GROMACS, remote action, HOLD, GO, or AUTH minting.
"""
from __future__ import annotations

from decimal import Decimal, InvalidOperation
import hashlib
import json

import wp2_m3_bundle_plan_v0_1 as plan
import wp2_m3_execution_contract_v0_1 as contract
import wp2_m3_prep_pack_v0_1 as pack
import wp2_m3_smoke_wrapper_renderer_v0_1 as smoke_assets


class PrepSourcePackageError(Exception):
    """Fail-closed prep source rendering refusal."""


SOURCE_PACKAGE_SCHEMA = "adapted-m3-preparation-source-package-v0.1"
HELPER_RELPATH = "bin/wp2_m3_prep_pack_v0_1.py"
# The helper imports this module by its bare name.  It must therefore be deployed beside the helper,
# rather than into an unsearched sibling directory.
FORMAT_RELPATH = "bin/wp2_m3_prep_physical_formats_v0_1.py"
# ``wp2_m3_prep_pack_v0_1`` imports the adapter by its bare module name.  Keep
# the executable helper and both of its project-local imports in one fixed
# sibling namespace so the deployed helper cannot depend on ambient mechanics
# ``sys.path`` state.
ADAPTER_RELPATH = "bin/wp2_m3_topology_adapter_v0_1.py"
HELPER_INTERPRETER = "<node-conda>/bin/python3"
MONOMER_EM_RELPATH = "mdp/shared/monomer_condition_em.mdp"
N_PEPTIDES = pack.N_PEPTIDES
BOX_EDGE_NM = 20.0
SALT_MOLAR = 0.15
RADIUS_NM = 0.21


def _require(condition, reason):
    if not condition:
        raise PrepSourcePackageError(reason)


def _canonical_bytes(value):
    try:
        return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                          allow_nan=False).encode("utf-8")
    except (TypeError, ValueError) as exc:
        raise PrepSourcePackageError("canonical_json_invalid:%s" % exc) from exc


def _sha(raw):
    return hashlib.sha256(bytes(raw)).hexdigest()


def _digest(value):
    return _sha(_canonical_bytes(value))


def _parse_mdp(raw):
    try:
        text = bytes(raw).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise PrepSourcePackageError("prep_mdp_not_utf8") from exc
    values = {}
    for physical in text.splitlines():
        body = physical.split(";", 1)[0].strip()
        if not body:
            continue
        _require("=" in body, "prep_mdp_line_without_equals")
        key, value = (item.strip().lower() for item in body.split("=", 1))
        _require(key and value and key not in values, "prep_mdp_duplicate_or_empty:%s" % key)
        values[key] = value
    return values


def _plan_row(sequence, replicate):
    frozen = plan.build_formal_m3_bundle_plan()
    plan.validate_m3_bundle_plan(frozen)
    rows = [row for row in frozen["seed_ledger"]["runs"]
            if row["sequence"] == sequence and row["replicate"] == replicate]
    _require(len(rows) == 1, "prep_seed_plan_identity_ne_exactly_one")
    row = rows[0]
    seeds = dict(row["packing_seeds"]); seeds.update(row["dynamics_seeds"])
    return row, seeds


def mdp_relpaths(execution_run_id):
    _require(isinstance(execution_run_id, str) and execution_run_id,
             "prep_mdp_execution_id_invalid")
    return {phase: "mdp/%s/%s.mdp" % (execution_run_id, phase)
            for phase in ("em", "nvt", "npt", "production")}


def render_mdps(sequence, replicate):
    row, seeds = _plan_row(sequence, replicate)
    execution_run_id = "%s_%s" % (sequence, replicate)
    em = smoke_assets.render_mdp("GGG", "full_em")
    nvt = smoke_assets._NVT_TEMPLATE.format(                         # exact smoke-proven semantics
        identity=execution_run_id, velocity=seeds["velocity_seed"],
        nvt_ld=seeds["nvt_ld_seed"], insert=seeds["insert_seed"],
        genion=seeds["genion_seed"], npt_ld=seeds["npt_ld_seed"],
        production_ld=seeds["production_ld_seed"]).encode("ascii")
    npt = smoke_assets._NPT_TEMPLATE.format(
        identity=execution_run_id, velocity=seeds["velocity_seed"],
        nvt_ld=seeds["nvt_ld_seed"], insert=seeds["insert_seed"],
        genion=seeds["genion_seed"], npt_ld=seeds["npt_ld_seed"],
        production_ld=seeds["production_ld_seed"]).encode("ascii")
    production = smoke_assets._PRODUCTION_TEMPLATE.format(
        identity=execution_run_id, velocity=seeds["velocity_seed"],
        nvt_ld=seeds["nvt_ld_seed"], insert=seeds["insert_seed"],
        genion=seeds["genion_seed"], npt_ld=seeds["npt_ld_seed"],
        production_ld=seeds["production_ld_seed"])
    production = production.replace(
        "; adapted-M3 technical smoke %s: exactly 10 ns, 20 ps XTC and EDR" % execution_run_id,
        "; adapted-M3 formal %s: 600 ns production input, 20 ps XTC" % execution_run_id)
    production = production.replace("nsteps                   = 500000",
                                    "nsteps                   = 30000000")
    production = production.replace("nstlog                   = 5000",
                                    "nstlog                   = 50000")
    production = production.replace("nstenergy                = 1000",
                                    "nstenergy                = 5000").encode("ascii")
    rendered = {"em": em, "nvt": nvt, "npt": npt, "production": production}
    validate_mdps(row, seeds, rendered)
    return rendered


def validate_mdps(plan_row, seeds, rendered):
    _require(isinstance(rendered, dict) and set(rendered) == {"em", "nvt", "npt", "production"},
             "prep_mdp_role_roster_ne")
    em, nvt, npt, production = (_parse_mdp(rendered[key])
                                for key in ("em", "nvt", "npt", "production"))
    _require(em == _parse_mdp(smoke_assets.render_mdp("GGG", "full_em")),
             "prep_em_ne_smoke_proven_full_em")
    _require(nvt.get("gen-seed") == str(seeds["velocity_seed"])
             and nvt.get("ld-seed") == str(seeds["nvt_ld_seed"])
             and nvt.get("define") == "-dposres", "prep_nvt_seed_or_posres_ne")
    _require(npt.get("ld-seed") == str(seeds["npt_ld_seed"])
             and npt.get("define") == "-dposres", "prep_npt_seed_or_posres_ne")
    _require(production.get("ld-seed") == str(seeds["production_ld_seed"])
             and "define" not in production, "prep_production_seed_or_posres_ne")
    try:
        dt, nsteps = Decimal(production["dt"]), int(production["nsteps"])
        xtc = int(production["nstxout-compressed"])
    except (KeyError, ValueError, InvalidOperation) as exc:
        raise PrepSourcePackageError("prep_production_time_fields_invalid") from exc
    _require(dt * nsteps == Decimal("600000") and dt * xtc == Decimal("20"),
             "prep_production_ne_600ns_20ps")
    _require(plan_row["fresh_build_required"] is True, "prep_plan_row_not_fresh_build")
    return True


def render_monomer_em():
    raw = smoke_assets.render_mdp("GGG", "monomer_em")
    _require(raw == smoke_assets.render_mdp("DWW", "monomer_em"),
             "prep_monomer_em_not_shared")
    return raw


def _row_with_relpath(row, relpath):
    _require(isinstance(row, dict) and set(row) == {"path", "size", "sha256"},
             "prep_source_file_row_keys_ne")
    return {"relpath": relpath, **row}


def build_packing_config(*, sequence, replicate, work_root, cg_mono, assets, mdp_rows,
                         topology_includes, registry_beads):
    plan_row, seeds = _plan_row(sequence, replicate)
    execution_run_id = "%s_%s" % (sequence, replicate)
    _require(plan_row["bundle_half"] in ("B1", "B2"), "prep_config_half_invalid")
    _require(isinstance(work_root, str) and work_root.endswith("/" + execution_run_id),
             "prep_config_work_root_ne_execution_id")
    _require(isinstance(assets, dict) and set(assets) == set(pack.ASSET_KEYS),
             "prep_config_asset_roster_ne")
    expected_shas = {
        "martini_ff": smoke_assets.FF_SHA256, "ions_itp": smoke_assets.IONS_SHA256,
        "solvents_itp": smoke_assets.SOLVENTS_SHA256, "water_gro": smoke_assets.WATER_SHA256,
        "radii": smoke_assets.M3_RADII_SHA256, "resolver": smoke_assets.M3_RESOLVER_SHA256,
        "coverage_receipt": smoke_assets.M3_COVERAGE_FILE_SHA256,
        "monomer_em_mdp": _sha(render_monomer_em()),
    }
    _require(all(assets[key]["sha256"] == value for key, value in expected_shas.items()),
             "prep_config_frozen_asset_sha_ne")
    _require(isinstance(mdp_rows, dict) and set(mdp_rows) == {"em", "nvt", "npt", "production"},
             "prep_config_mdp_rows_ne")
    rendered = render_mdps(sequence, replicate)
    _require(all(mdp_rows[phase]["sha256"] == _sha(rendered[phase])
                 and mdp_rows[phase]["size"] == len(rendered[phase]) for phase in rendered),
             "prep_config_mdp_rows_ne_rendered_bytes")
    _require(isinstance(registry_beads, list) and registry_beads,
             "prep_config_registry_beads_invalid")
    peptide = {"n_atoms": len(registry_beads),
               "atom_names": [bead.get("bead_name") for bead in registry_beads],
               "adapted_types": [bead.get("adapted_type") for bead in registry_beads],
               "charges": [bead.get("charge") for bead in registry_beads],
               "masses": [bead.get("model_mass") for bead in registry_beads],
               "bead_order": [bead.get("row_ordinal") for bead in registry_beads],
               "particle_roles": [bead.get("particle_role") for bead in registry_beads]}
    peptide["facts_digest"] = _digest(peptide)
    config = {"schema": pack.CONFIG_SCHEMA, "work_root": work_root,
              "execution_run_id": execution_run_id, "sequence": sequence, "replicate": replicate,
              "six_seeds": seeds, "n_peptides": N_PEPTIDES, "cg_mono": cg_mono,
              "packing_assets": assets, "topology_includes": topology_includes,
              "mdp_files": mdp_rows, "peptide_atom_facts": peptide}
    config["config_digest"] = _digest(config)
    # Pure shape validation: physical paths will be rehashed in the helper and public preclaim.
    _require(config["n_peptides"] == 1200
             and peptide["bead_order"] == list(range(1, peptide["n_atoms"] + 1)),
             "prep_config_peptide_order_ne_registry")
    try:
        pack.validate_config(config, rehash_physical=False)
    except pack.PrepPackError as exc:
        raise PrepSourcePackageError(str(exc)) from exc
    return config


def _command(name, logical, argv, env, cwd, outputs=(), *, rewrites=(), stdin_text=None,
             stdout_relpath=None):
    return {"name": name, "logical_stage": logical, "argv": list(argv), "env": dict(env),
            "cwd": cwd, "expected_outputs": sorted(outputs),
            "expected_rewrites": sorted(rewrites), "stdin_text": stdin_text,
            "stdout_relpath": stdout_relpath}


def render_subcommands(*, config, config_path, helper_path, gmx_realpath, lane, base_env):
    """Eighteen exact direct subprocess rows; no GROMACS call is hidden inside the helper."""
    _require(type(lane) is int and lane in (0, 1, 2), "prep_render_lane_invalid")
    cwd, seeds, assets = config["work_root"], config["six_seeds"], config["packing_assets"]
    mdps = config["mdp_files"]
    helper_argv = lambda mode: [helper_path, mode, "--config", config_path,
                                "--insert-seed", str(seeds["insert_seed"]),
                                "--genion-seed", str(seeds["genion_seed"])]
    base = dict(base_env)
    cpu = dict(base, CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS="1")
    gpu = dict(base, CUDA_VISIBLE_DEVICES=str(lane), OMP_NUM_THREADS=str(contract.NTOMP))
    pin = ["-pin", "on", "-pinoffset", str(lane * contract.NTOMP), "-pinstride", "1"]
    gpu_run = lambda phase: [gmx_realpath, "mdrun", "-deffnm", phase, "-s", phase + ".tpr",
                             "-nb", "gpu", "-bonded", "gpu", "-ntmpi", "1", "-ntomp",
                             str(contract.NTOMP), "-gpu_id", "0", *pin]
    # Full-system steepest-descent EM is the already exercised smoke CPU seam.  It deliberately
    # exposes no CUDA device and carries none of the GPU or lane-pinning flags used by NVT/NPT.
    cpu_em_run = [gmx_realpath, "mdrun", "-deffnm", "em", "-s", "em.tpr",
                  "-nb", "cpu", "-reprod", "-ntmpi", "1", "-ntomp", "1"]
    rows = [
        _command("packing_prepare", "packing", helper_argv("prepare"), base, cwd,
                 ("PEP_0.itp", "martini_v3.0.0.itp", "martini_v3.0.0_ions_v1.itp",
                  "martini_v3.0.0_solvents_v1.itp", "monomer.top", "raw_cg_mono.pdb",
                  "topol.top", "vdwradii.dat")),
        _command("packing_editconf", "packing",
                 [gmx_realpath, "editconf", "-f", "raw_cg_mono.pdb", "-o", "monomer_boxed.gro",
                  "-box", "20.0", "20.0", "20.0", "-c"], base, cwd, ("monomer_boxed.gro",)),
        _command("packing_monomer_grompp", "packing",
                 [gmx_realpath, "grompp", "-f", assets["monomer_em_mdp"]["path"],
                  "-c", "monomer_boxed.gro", "-r", "monomer_boxed.gro", "-p", "monomer.top",
                  "-po", "monomer_em_mdout.mdp", "-o", "monomer_em.tpr"], base, cwd,
                 ("monomer_em.tpr", "monomer_em_mdout.mdp")),
        _command("packing_monomer_mdrun", "packing",
                 [gmx_realpath, "mdrun", "-deffnm", "monomer_em", "-s", "monomer_em.tpr",
                  "-nb", "cpu", "-reprod", "-ntmpi", "1", "-ntomp", "1", *pin], cpu, cwd,
                 ("monomer_em.edr", "monomer_em.gro", "monomer_em.log", "monomer_em.trr")),
        _command("packing_insert", "packing",
                 [gmx_realpath, "insert-molecules", "-ci", "monomer_em.gro", "-nmol", "1200",
                  "-box", "20.0", "20.0", "20.0", "-seed", str(seeds["insert_seed"]),
                  "-scale", "1.0", "-radius", "0.21", "-o", "inserted.gro"], base, cwd,
                 ("inserted.gro",)),
        _command("packing_solvate", "packing",
                 [gmx_realpath, "solvate", "-cp", "inserted.gro", "-cs", assets["water_gro"]["path"],
                  "-scale", "1.0", "-radius", "0.21", "-o", "solv.gro", "-p", "topol.top"],
                 base, cwd, ("solv.gro",), rewrites=("topol.top",)),
        _command("packing_ions_grompp", "packing",
                 [gmx_realpath, "grompp", "-f", mdps["em"]["path"], "-c", "solv.gro",
                  "-p", "topol.top", "-po", "ions_mdout.mdp", "-o", "ions.tpr"], base, cwd,
                 ("ions.tpr", "ions_mdout.mdp")),
        _command("packing_genion", "packing",
                 [gmx_realpath, "genion", "-s", "ions.tpr", "-o", "ions.gro", "-p", "topol.top",
                  "-pname", "NA", "-nname", "CL", "-neutral", "-conc", "0.15", "-seed",
                  str(seeds["genion_seed"])], base, cwd, ("ions.gro",), rewrites=("topol.top",),
                 stdin_text="W\n"),
        _command("packing_select", "packing",
                 [gmx_realpath, "select", "-s", "ions.tpr", "-f", "ions.gro", "-on", "index.ndx",
                  "-select", '"Solute" not resname W NA CL; "Solvent" resname W NA CL'],
                 base, cwd, ("index.ndx",)),
        _command("packing_promote", "packing", helper_argv("promote"), base, cwd, ("system.gro",)),
        _command("packing_finalize", "packing", helper_argv("finalize"), base, cwd,
                 ("packing_receipt.json",)),
        _command("em_grompp", "em",
                 [gmx_realpath, "grompp", "-f", mdps["em"]["path"], "-c", "system.gro",
                  "-p", "topol.top", "-po", "em_mdout.mdp", "-o", "em.tpr"], base, cwd,
                 ("em.tpr", "em_mdout.mdp")),
        _command("em_mdrun", "em", cpu_em_run, cpu, cwd,
                 ("em.edr", "em.gro", "em.log", "em.trr")),
        _command("nvt_grompp", "nvt",
                 [gmx_realpath, "grompp", "-f", mdps["nvt"]["path"], "-c", "em.gro", "-r", "em.gro",
                  "-n", "index.ndx", "-p", "topol.top", "-po", "nvt_mdout.mdp", "-o", "nvt.tpr"],
                 base, cwd, ("nvt.tpr", "nvt_mdout.mdp")),
        _command("nvt_mdrun", "nvt", gpu_run("nvt"), gpu, cwd,
                 ("nvt.cpt", "nvt.edr", "nvt.gro", "nvt.log", "nvt.xtc")),
        _command("npt_grompp", "npt",
                 [gmx_realpath, "grompp", "-f", mdps["npt"]["path"], "-c", "nvt.gro", "-r", "em.gro",
                  "-t", "nvt.cpt", "-n", "index.ndx", "-p", "topol.top", "-po", "npt_mdout.mdp",
                  "-o", "npt.tpr"], base, cwd, ("npt.tpr", "npt_mdout.mdp")),
        _command("npt_mdrun", "npt", gpu_run("npt"), gpu, cwd,
                 ("npt.cpt", "npt.edr", "npt.gro", "npt.log", "npt.xtc")),
        _command("production_grompp", "production_grompp",
                 [gmx_realpath, "grompp", "-f", mdps["production"]["path"], "-c", "npt.gro",
                  "-t", "npt.cpt", "-n", "index.ndx", "-p", "topol.top",
                  "-po", "production_mdout.mdp", "-o", "md.tpr"], base, cwd,
                 ("md.tpr", "production_mdout.mdp")),
    ]
    _require(len(rows) == 18 and sum(row["argv"][1] in ("grompp", "mdrun")
                                     for row in rows if row["argv"][0] == gmx_realpath) == 10,
             "prep_subcommand_expansion_ne_exact18_with10_grompp_mdrun")
    return rows


def build_source_package(half, rendered_files, configs):
    _require(half in ("B1", "B2"), "prep_source_half_invalid")
    expected = contract.enumerate_arm(half)
    _require(isinstance(configs, dict) and list(configs) == expected,
             "prep_source_config_roster_ne_canonical114")
    _require(isinstance(rendered_files, dict) and rendered_files,
             "prep_source_rendered_files_empty")
    manifest = {relpath: {"size": len(raw), "sha256": _sha(raw)}
                for relpath, raw in sorted(rendered_files.items())}
    package = {"schema": SOURCE_PACKAGE_SCHEMA, "status": "PREP_SOURCE_RENDERED_NOT_DEPLOYED",
               "half": half, "n_runs": len(expected), "run_ids": expected,
               "files": manifest, "config_digests": {rid: configs[rid]["config_digest"] for rid in expected},
               "gromacs_execution": False, "remote_write": False, "authorization": False}
    package["source_package_digest"] = _digest(package)
    return package


def runtime_dependency_spec():
    """Non-authorizing closure hints for the later physical source JIT builder."""
    return {"direct_executables": [HELPER_INTERPRETER],
            "helper_has_subprocess": False, "helper_gromacs_calls": 0,
            "runner_direct_gromacs_subcommands": ["editconf", "grompp", "mdrun",
                                                   "insert-molecules", "solvate", "genion", "select"],
            "packing_protocol": {"n_peptides": N_PEPTIDES, "box_edge_nm": BOX_EDGE_NM,
                                 "salt_molar": SALT_MOLAR, "radius_nm": RADIUS_NM},
            "gromacs_runtime_bound_elsewhere": "stable CUDA toolchain JIT receipt"}
