"""Local-only M3 smoke manifest and non-execution HOLD mechanics.

This module is the deterministic seam between the FILLED smoke source package and
the path-only smoke runner.  It creates no file, runs no command, mints no AUTH,
and contains no retry or execution entry point.  A caller must supply the future
live final bindings; the resulting HOLD remains DENY until a separate reviewed
authorization is explicitly minted elsewhere.
"""
from __future__ import annotations

import hashlib
import json
import os
import re

import wp2_m3_execution_bundle_v0_1 as bundle_mod
import wp2_m3_execution_contract_v0_1 as contract
import wp2_m3_smoke_runner_v0_1 as runner
import wp2_m3_smoke_source_package_v0_1 as source
import wp2_m3_smoke_wrapper_renderer_v0_1 as renderer
import wp2_m3_stable_cuda_jit_v0_1 as stable_cuda


MANIFEST_HOLD_SCHEMA = "adapted-m3-smoke-manifest-hold-v0.2"
HOLD_STATUS = "M3_SMOKE_HOLD_DENY_NO_EXECUTION"
HOLD_DECISION = "DENY"
SMOKE_ROOT = "<node>/m3_smoke_v0_2"
CONSUMED_LEDGER = "<node>/m3_smoke_consumed_ledger_v0_1"
SOURCE_PACKAGE_RELPATH = "control/M3_SMOKE_SOURCE_PACKAGE_FILLED_v0.1.json"
SOURCE_JIT_RELPATH = "control/M3_SMOKE_SOURCE_PACKAGE_PHYSICAL_JIT_RECEIPT_v0.1.json"
TOOLCHAIN_JIT_RELPATH = "control/M3_STABLE_CUDA_PHYSICAL_JIT_RECEIPT_v0.1.json"
AUTHORITY_DEPLOYMENT_ROOT = "<node>/m3_smoke_authority_v0_2"
CODE_DEPLOYMENT_ROOT = "<node>/m3_smoke_mechanics_v0_2"
STABLE_CUDA_ROOT = stable_cuda.STABLE_ROOT
# This is the exact environment exposed by the independently re-hashed stable-CUDA
# physical-JIT receipt.  No conda package-cache locator is execution authority.
EXECUTION_ENV = dict(stable_cuda.EXECUTION_ENV)
MIN_REQUIRED_BYTES = runner.SMOKE_SCRATCH_BYTES_REQUIRED
_require_capacity_constants_equal = (
    runner.SMOKE_SCRATCH_BYTES_REQUIRED == runner.SMOKE_DATA_BYTES_REQUIRED
)
IDENTITIES = tuple(contract.SMOKE_SEQUENCES)
STAGE2_REFERENCE_STEMS = {
    "monomer_em": "monomer_em", "full_em": "em", "nvt": "nvt", "npt": "npt",
}
_HEX64 = re.compile(r"^[0-9a-f]{64}$")
_ROW_KEYS = frozenset({"role", "relpath", "path", "size", "sha256"})
_FINAL_BINDING_KEYS = frozenset({
    "authorized_smoke_root", "consumed_ledger_path", "scratch_path", "data_path",
    "node_binding", "capacity", "fresh_roots", "source_package_file",
    "source_jit_receipt_file", "toolchain_jit_receipt_file",
    "predecessor_failure_terminal_file",
})
_AUTHORITY_FILE_KEYS = frozenset({"path", "relpath", "size", "sha256", "payload_digest"})
_TOOLCHAIN_KEYS = frozenset({
    "gmxrc_path", "gmxrc_sha256", "gmx_realpath", "gmx_binary_sha256", "gromacs_version",
    "gmx_version_transcript_path", "gmx_version_transcript_sha256", "gmx_version_argv",
    "gmx_version_rc",
})
_CODE_FILES = {
    # Complete transitive local-module closure of the remote smoke runner,
    # source/HOLD validators and Tier-2 packager.  Order is frozen.
    "b2_execution_plan": "wp2_b2_execution_plan.py",
    "b2_reference_v1": "wp2_b2_reference_construction_contract_v0_1.py",
    "b2_reference_v2": "wp2_b2_reference_construction_contract_v0_2.py",
    "m3_bundle_plan": "wp2_m3_bundle_plan_v0_1.py",
    "deployment_gate": "wp2_m3_deployment_gate_v0_1.py",
    "itp_closure_adapter": "wp2_m3_exact38_itp_closure_adapter_v0_1.py",
    "exact38_registry": "wp2_m3_exact38_registry_v0_2.py",
    "execution_bundle": "wp2_m3_execution_bundle_v0_1.py",
    "execution_contract": "wp2_m3_execution_contract_v0_1.py",
    "finite_stage_core": "wp2_m3_finite_stage_core_v0_1.py",
    "manifest_hold": "wp2_m3_smoke_manifest_hold_v0_1.py",
    "runner": "wp2_m3_smoke_runner_v0_1.py",
    "source_package": "wp2_m3_smoke_source_package_v0_1.py",
    "renderer": "wp2_m3_smoke_wrapper_renderer_v0_1.py",
    "stable_cuda_jit": "wp2_m3_stable_cuda_jit_v0_1.py",
    "tier1_parser": "wp2_m3_tier1_parser_v0_1.py",
    "tier2": "wp2_m3_tier2_package_v0_1.py",
    "topology_adapter": "wp2_m3_topology_adapter_v0_1.py",
}


class SmokeManifestHoldError(Exception):
    """Fail-closed local manifest/HOLD refusal."""


def _require(condition, reason):
    if not condition:
        raise SmokeManifestHoldError(reason)


def _canonical_bytes(value):
    try:
        return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                          allow_nan=False).encode("utf-8")
    except (TypeError, ValueError) as exc:
        raise SmokeManifestHoldError("canonical_json_invalid:%s" % exc) from exc


def _sha(raw):
    return hashlib.sha256(bytes(raw)).hexdigest()


def _digest(value):
    return _sha(_canonical_bytes(value))


def _canonical_file_bytes(value):
    """Exact persisted JSON form: canonical UTF-8 payload plus one LF, never CRLF."""
    return _canonical_bytes(value) + b"\n"


def _exact_keys(value, expected, where):
    _require(isinstance(value, dict) and frozenset(value) == frozenset(expected),
             "%s_keys_ne" % where)


def _simple_relpath(value, where):
    _require(isinstance(value, str) and value and not value.startswith("/") and "\\" not in value
             and ".." not in value.split("/") and "//" not in value,
             "%s_relpath_invalid" % where)
    return value


def _canonical_absolute(value, where):
    _require(isinstance(value, str) and value.startswith("/") and os.path.normpath(value) == value,
             "%s_path_not_canonical_absolute" % where)
    return value


def _validate_authority_file(row, expected_root, expected_relpath, expected_payload_digest, where):
    _exact_keys(row, _AUTHORITY_FILE_KEYS, where)
    _canonical_absolute(row["path"], where)
    _require(row["relpath"] == expected_relpath, "%s_relpath_ne_frozen" % where)
    _require(row["path"] == expected_root + "/" + expected_relpath,
             "%s_path_ne_authority_root_relpath" % where)
    _require(type(row["size"]) is int and row["size"] > 0, "%s_size_invalid" % where)
    _require(isinstance(row["sha256"], str) and _HEX64.fullmatch(row["sha256"]),
             "%s_sha_invalid" % where)
    _require(row["payload_digest"] == expected_payload_digest,
             "%s_payload_digest_ne" % where)
    return dict(row)


def validate_source_jit_receipt(package, receipt):
    """Independently bind a FILLED package to its fixed physical-JIT receipt."""
    _require(source.validate_source_package_structure(package) == source.SOURCE_PACKAGE_FILLED,
             "source_package_not_filled")
    _exact_keys(receipt, ("schema", "status", "package_digest", "seed_preregistration_digest",
                          "runner_source_closure", "primary_file_count", "recursive_file_count",
                          "receipt_digest"), "source_jit_receipt")
    _require(receipt["schema"] == "adapted-m3-smoke-source-package-physical-jit-receipt-v0.1",
             "source_jit_schema_ne")
    _require(receipt["status"] == source.SOURCE_PACKAGE_PHYSICAL_JIT_PASS,
             "source_jit_status_ne_pass")
    _require(receipt["package_digest"] == package["package_digest"],
             "source_jit_package_digest_ne_filled")
    _require(receipt["seed_preregistration_digest"] == package["seed_preregistration_digest"],
             "source_jit_seed_digest_ne_filled")
    _require(type(receipt["primary_file_count"]) is int and receipt["primary_file_count"] > 0,
             "source_jit_primary_count_invalid")
    _require(receipt["recursive_file_count"] == 0,
             "source_jit_recursive_count_ne_frozen_zero")
    unsigned = dict(receipt)
    claimed = unsigned.pop("receipt_digest")
    _require(isinstance(claimed, str) and _HEX64.fullmatch(claimed)
             and claimed == _digest(unsigned), "source_jit_receipt_digest_ne")
    closure = receipt["runner_source_closure"]
    _exact_keys(closure, ("schema", "files", "closure_digest"), "runner_source_closure")
    _require(closure["schema"] == source.RUNNER_SOURCE_CLOSURE_SCHEMA,
             "runner_source_closure_schema_ne")
    rows = closure["files"]
    _require(isinstance(rows, list) and rows, "runner_source_closure_files_empty")
    relpaths = []
    for row in rows:
        _exact_keys(row, _ROW_KEYS, "runner_source_row")
        _simple_relpath(row["relpath"], "runner_source_row")
        _canonical_absolute(row["path"], "runner_source_row")
        _require(type(row["size"]) is int and row["size"] > 0,
                 "runner_source_row_size_invalid")
        _require(isinstance(row["sha256"], str) and _HEX64.fullmatch(row["sha256"]),
                 "runner_source_row_sha_invalid")
        relpaths.append(row["relpath"])
    _require(len(relpaths) == len(set(relpaths)), "runner_source_relpath_duplicate")
    _require(closure["closure_digest"] == _digest(rows), "runner_source_closure_digest_ne")
    # v0.1 deliberately registered an empty recursive closure.  Therefore the
    # FILLED package determines every runtime source row; a re-sealed JIT receipt
    # may not add an unreviewed include/other file.
    expected_closure = source.compile_runner_source_closure(package, [])
    _require(closure == expected_closure, "runner_source_closure_ne_filled_package")
    _require(sum(row["role"] == "mdp" for row in rows) == 8,
             "runner_source_global_mdp_count_ne_8")
    _require(sum(row["role"] == "wrapper" for row in rows) == 1,
             "runner_source_wrapper_count_ne_1")
    for identity in IDENTITIES:
        _require(len(source.runner_mdp_closure_for_identity(closure, identity)) == 5,
                 "runner_identity_mdp_count_ne_5:%s" % identity)
    return closure


def local_code_rows():
    """Hash local review bytes but bind their immutable remote deployment paths."""
    base = os.path.dirname(os.path.abspath(__file__))
    rows = []
    for role, filename in _CODE_FILES.items():
        local_path = os.path.join(base, filename)
        _require(os.path.isfile(local_path) and not os.path.islink(local_path),
                 "code_file_missing:%s" % role)
        with open(local_path, "rb") as handle:
            raw = handle.read()
        rows.append({"role": role, "relpath": filename,
                     "path": CODE_DEPLOYMENT_ROOT + "/" + filename,
                     "size": len(raw), "sha256": _sha(raw)})
    return rows


def _validate_code_rows(rows, *, rehash):
    _require(isinstance(rows, list) and [row.get("role") for row in rows]
             == list(_CODE_FILES),
             "hold_code_role_order_ne_frozen")
    expected = local_code_rows() if rehash else None
    for index, row in enumerate(rows):
        _exact_keys(row, _ROW_KEYS, "hold_code_row")
        _simple_relpath(row["relpath"], "hold_code_row")
        _canonical_absolute(row["path"], "hold_code_row")
        _require(type(row["size"]) is int and row["size"] > 0
                 and isinstance(row["sha256"], str) and _HEX64.fullmatch(row["sha256"]),
                 "hold_code_row_binding_invalid")
        if rehash:
            _require(row == expected[index], "hold_code_row_ne_physical:%s" % row["role"])
    return rows


def validate_toolchain_jit_receipt(receipt):
    """Consume the independently re-hashed stable-CUDA receipt without filesystem I/O."""
    try:
        validated = stable_cuda.validate_stable_cuda_jit_receipt(receipt)
    except stable_cuda.StableCudaJitError as exc:
        raise SmokeManifestHoldError("toolchain_jit_receipt_invalid:%s" % exc) from exc
    _require(validated["toolchain"]["execution_env"] == EXECUTION_ENV,
             "toolchain_jit_execution_env_ne_manifest")
    _require(validated["toolchain"]["build_fields"] == {
        "gpu_support": "CUDA", "mpi_library": "thread_mpi",
        "precision": "mixed", "simd": "AVX2_256",
    }, "toolchain_jit_build_fields_ne_runner_floor")
    return validated


def _validate_toolchain_binding(toolchain, toolchain_jit_receipt):
    jit = validate_toolchain_jit_receipt(toolchain_jit_receipt)
    _exact_keys(toolchain, _TOOLCHAIN_KEYS, "toolchain_binding")
    for key in ("gmxrc_path", "gmx_realpath", "gmx_version_transcript_path"):
        _canonical_absolute(toolchain[key], "toolchain:%s" % key)
    for key in ("gmxrc_sha256", "gmx_binary_sha256", "gmx_version_transcript_sha256"):
        _require(isinstance(toolchain[key], str) and _HEX64.fullmatch(toolchain[key]),
                 "toolchain_sha_invalid:%s" % key)
    _require(toolchain["gmx_realpath"] == renderer.GMX_REALPATH
             and toolchain["gmx_binary_sha256"] == renderer.GMX_SHA256,
             "toolchain_gmx_ne_renderer_binding")
    _require(toolchain == jit["toolchain"]["binding"],
             "toolchain_binding_ne_physical_jit")
    _require(toolchain["gmx_version_argv"] == [toolchain["gmx_realpath"], "--version"]
             and toolchain["gmx_version_rc"] == 0, "toolchain_version_provenance_ne")
    _require(isinstance(toolchain["gromacs_version"], str) and toolchain["gromacs_version"],
             "toolchain_version_empty")
    return dict(toolchain)


def _validate_final_bindings(bindings, package, receipt, toolchain_jit_receipt):
    _exact_keys(bindings, _FINAL_BINDING_KEYS, "final_bindings")
    root = _canonical_absolute(bindings["authorized_smoke_root"], "authorized_smoke_root")
    _require(root == SMOKE_ROOT, "authorized_smoke_root_ne_frozen")
    ledger = _canonical_absolute(bindings["consumed_ledger_path"], "consumed_ledger_path")
    _require(ledger == CONSUMED_LEDGER, "consumed_ledger_ne_frozen")
    for key in ("scratch_path", "data_path"):
        _canonical_absolute(bindings[key], key)
    _require(bindings["fresh_roots"] is True, "fresh_roots_ne_true")
    node = bindings["node_binding"]
    try:
        runner.gate.validate_node_binding(node)
    except Exception as exc:  # typed conversion at this local integration seam
        raise SmokeManifestHoldError("node_binding_invalid:%s" % exc) from exc
    toolchain_jit_receipt = validate_toolchain_jit_receipt(toolchain_jit_receipt)
    _require((node["hostname"], node["boot_id"])
             == (toolchain_jit_receipt["node"]["hostname"],
                 toolchain_jit_receipt["node"]["boot_id"]),
             "node_binding_ne_toolchain_jit")
    capacity = bindings["capacity"]
    _exact_keys(capacity, ("scratch_bytes_free", "data_bytes_free", "scratch_bytes_required",
                           "data_bytes_required"), "capacity")
    _require(capacity["scratch_bytes_free"] == 0 and capacity["data_bytes_free"] == 0,
             "capacity_free_must_remain_jit_zero_slots")
    _require(_require_capacity_constants_equal, "runner_capacity_constants_ne_manifest_policy")
    _require(capacity["scratch_bytes_required"] == runner.SMOKE_SCRATCH_BYTES_REQUIRED,
             "scratch_required_ne_runner_policy")
    _require(capacity["data_bytes_required"] == runner.SMOKE_DATA_BYTES_REQUIRED,
             "data_required_ne_runner_policy")
    pkg_raw = _canonical_file_bytes(package)
    jit_raw = _canonical_file_bytes(receipt)
    _validate_authority_file(bindings["source_package_file"], source.SMOKE_SOURCE_DEPLOYMENT_ROOT,
                             SOURCE_PACKAGE_RELPATH,
                             package["package_digest"], "source_package_file")
    _require((bindings["source_package_file"]["size"], bindings["source_package_file"]["sha256"])
             == (len(pkg_raw), _sha(pkg_raw)), "source_package_file_ne_canonical_payload")
    _validate_authority_file(bindings["source_jit_receipt_file"], AUTHORITY_DEPLOYMENT_ROOT,
                             SOURCE_JIT_RELPATH,
                             receipt["receipt_digest"], "source_jit_receipt_file")
    _require((bindings["source_jit_receipt_file"]["size"],
              bindings["source_jit_receipt_file"]["sha256"])
             == (len(jit_raw), _sha(jit_raw)), "source_jit_receipt_file_ne_canonical_payload")
    toolchain_jit_raw = _canonical_file_bytes(toolchain_jit_receipt)
    _validate_authority_file(bindings["toolchain_jit_receipt_file"], AUTHORITY_DEPLOYMENT_ROOT,
                             TOOLCHAIN_JIT_RELPATH,
                             toolchain_jit_receipt["receipt_digest"],
                             "toolchain_jit_receipt_file")
    _require((bindings["toolchain_jit_receipt_file"]["size"],
              bindings["toolchain_jit_receipt_file"]["sha256"])
             == (len(toolchain_jit_raw), _sha(toolchain_jit_raw)),
             "toolchain_jit_receipt_file_ne_canonical_payload")
    predecessor = bindings["predecessor_failure_terminal_file"]
    _require(isinstance(predecessor, dict)
             and isinstance(predecessor.get("payload_digest"), str)
             and _HEX64.fullmatch(predecessor["payload_digest"]),
             "predecessor_failure_terminal_digest_invalid")
    _validate_authority_file(
        predecessor, runner.PREDECESSOR_SMOKE_ROOT,
        runner.PREDECESSOR_FAILURE_TERMINAL_RELPATH,
        predecessor["payload_digest"], "predecessor_failure_terminal_file")
    return bindings


def _base_env():
    return dict(EXECUTION_ENV)


def _source_index(closure):
    return {row["relpath"]: row for row in closure["files"]}


def _stage(name, argv, env, cwd, outputs):
    return bundle_mod.build_stage(name, argv, env, cwd, sorted(outputs))


def _mdrun_argv(gmx, stem, tpr, lane, *, cpu=False):
    argv = [gmx, "mdrun", "-s", tpr, "-deffnm", stem]
    if cpu:
        argv += ["-nb", "cpu", "-reprod", "-ntmpi", "1", "-ntomp", "1"]
    else:
        argv += ["-nb", "gpu", "-bonded", "gpu", "-ntmpi", "1", "-ntomp",
                 str(contract.NTOMP), "-gpu_id", "0"]
    argv += ["-pin", "on", "-pinoffset", str(lane * contract.NTOMP), "-pinstride", "1"]
    return argv


def _packing_env(package, closure, identity, cwd):
    index = _source_index(closure)
    stage2 = package["stage2"]
    env = _base_env()
    env.update({
        "WP2_M3_SMOKE_CWD": cwd,
        "WP2_M3_CG_MONO": stage2["identity_inputs"][identity]["cg_mono"]["path"],
        "WP2_M3_NATIVE_ITP": stage2["identity_inputs"][identity]["native_itp"]["path"],
        "WP2_M3_MARTINI_FF": package["forcefield"]["martini"]["path"],
        "WP2_M3_IONS_ITP": package["forcefield"]["ions"]["path"],
        "WP2_M3_SOLVENTS_ITP": package["forcefield"]["solvents"]["path"],
        "WP2_M3_WATER_GRO": package["forcefield"]["water"]["path"],
        "WP2_M3_VDWRADII": package["radii_policy"]["raw_radii_asset"]["path"],
        "WP2_M3_RESOLVER": stage2["receipts_and_manifests"]["m3_packing_resolver"]["path"],
        "WP2_M3_COVERAGE_RECEIPT": stage2["receipts_and_manifests"][
            "packing_coverage_receipt"]["path"],
        "WP2_M3_MONOMER_EM_MDP": index[renderer.SHARED_MDP_RELPATHS["monomer_em"]]["path"],
        "WP2_M3_FULL_EM_MDP": index[renderer.SHARED_MDP_RELPATHS["full_em"]]["path"],
    })
    _require(all(key in env for key in renderer.PACKING_ENV_KEYS),
             "packing_env_missing_renderer_key")
    return env


def _build_bundle(package, closure, toolchain, bindings, identity, lane):
    index = _source_index(closure)
    mdps = source.runner_mdp_closure_for_identity(closure, identity)
    cwd = os.path.join(bindings["authorized_smoke_root"], "%s_smoke" % identity)
    gmx = toolchain["gmx_realpath"]
    wrapper_rows = [row for row in closure["files"] if row["role"] == "wrapper"]
    _require(len(wrapper_rows) == 1, "runner_wrapper_ne_exactly_one")
    wrapper = wrapper_rows[0]["path"]
    mdp_path = {relpath: index[relpath]["path"] for relpath in mdps}
    shared_em = renderer.SHARED_MDP_RELPATHS["full_em"]
    nvt = renderer.IDENTITY_MDP_RELPATHS[identity]["nvt"]
    npt = renderer.IDENTITY_MDP_RELPATHS[identity]["npt"]
    production = renderer.IDENTITY_MDP_RELPATHS[identity]["production_10ns"]
    base_env = _base_env()
    gpu_env = dict(base_env, CUDA_VISIBLE_DEVICES=str(lane), OMP_NUM_THREADS=str(contract.NTOMP))
    cpu_env = dict(base_env, CUDA_VISIBLE_DEVICES="", OMP_NUM_THREADS="1")
    stages = [
        _stage("packing", [wrapper, "--sequence", identity],
               _packing_env(package, closure, identity, cwd), cwd,
               renderer.PACKING_EXPECTED_OUTPUTS),
        _stage("em_grompp", [gmx, "grompp", "-f", mdp_path[shared_em], "-c", "packed.gro",
                             "-p", "topol.top", "-po", "em_mdout.mdp", "-o", "em.tpr"],
               base_env, cwd, ("em.tpr", "em_mdout.mdp")),
        _stage("em_mdrun", _mdrun_argv(gmx, "em", "em.tpr", lane, cpu=True),
               cpu_env, cwd, ("em.edr", "em.gro", "em.log")),
        _stage("nvt_grompp", [gmx, "grompp", "-f", mdp_path[nvt], "-c", "em.gro",
                              "-r", "em.gro", "-n", "index.ndx", "-p", "topol.top",
                              "-po", "nvt_mdout.mdp", "-o", "nvt.tpr"],
               base_env, cwd, ("nvt.tpr", "nvt_mdout.mdp")),
        _stage("nvt_mdrun", _mdrun_argv(gmx, "nvt", "nvt.tpr", lane), gpu_env, cwd,
               ("nvt.cpt", "nvt.edr", "nvt.gro", "nvt.log", "nvt.xtc")),
        _stage("npt_grompp", [gmx, "grompp", "-f", mdp_path[npt], "-c", "nvt.gro",
                              "-r", "em.gro", "-t", "nvt.cpt", "-n", "index.ndx",
                              "-p", "topol.top", "-po", "npt_mdout.mdp", "-o", "npt.tpr"],
               base_env, cwd, ("npt.tpr", "npt_mdout.mdp")),
        _stage("npt_mdrun", _mdrun_argv(gmx, "npt", "npt.tpr", lane), gpu_env, cwd,
               ("npt.cpt", "npt.edr", "npt.gro", "npt.log", "npt.xtc")),
        _stage("production_grompp", [gmx, "grompp", "-f", mdp_path[production],
                                     "-c", "npt.gro", "-t", "npt.cpt", "-n", "index.ndx",
                                     "-p", "topol.top", "-po", "production_mdout.mdp",
                                     "-o", "md.tpr"],
               base_env, cwd, ("md.tpr", "production_mdout.mdp")),
        _stage("smoke_mdrun", _mdrun_argv(gmx, "md", "md.tpr", lane), gpu_env, cwd,
               ("md.cpt", "md.edr", "md.gro", "md.log", "md.xtc")),
    ]
    return bundle_mod.build_bundle(
        kind="smoke", sequence=identity, replicate=contract.SMOKE_REPLICATE, stages=stages,
        mdp_closure=mdps,
        resource_slot={"node": bindings["node_binding"]["hostname"], "lane": lane,
                       "gpu_index": lane, "ntomp": contract.NTOMP},
        declared_capabilities=(),
    )


def _output_plan(bundles, gmx):
    return {
        bundle["run_id"]: {
            "tpr_relpath": "md.tpr", "xtc_relpath": "md.xtc", "edr_relpath": "md.edr",
            "log_relpath": "md.log", "tpr_dump_argv": [gmx, "dump", "-s", "md.tpr"],
            "xtc_check_argv": [gmx, "check", "-f", "md.xtc"], "evidence_env": _base_env(),
        }
        for bundle in bundles
    }


def _tier2_energy_plan(bundles, gmx):
    runs = {}
    for bundle in bundles:
        stages = {}
        for stage_name in runner.TIER2_REFERENCE_STAGES:
            stem = STAGE2_REFERENCE_STEMS[stage_name]
            roles = {role: "%s.%s" % (stem, role) for role in runner.TIER2_REFERENCE_ROLES}
            terms = list(runner.TIER2_FROZEN_SELECTED_TERMS[stage_name])
            xvg = "tier2_%s.xvg" % stage_name
            stages[stage_name] = {
                "artifact_relpaths": roles,
                "menu_argv": [gmx, "energy", "-f", roles["edr"], "-o", "/dev/null"],
                "menu_stdin": terms[0] + "\n0\n", "selected_terms": terms,
                "extract_argv": [gmx, "energy", "-f", roles["edr"], "-o", xvg],
                "xvg_relpath": xvg, "evidence_env": _base_env(),
            }
        runs[bundle["run_id"]] = {"stages": stages}
    plan = {"schema": runner.TIER2_ENERGY_PLAN_SCHEMA,
            "menu_parser": runner.TIER2_MENU_PARSER,
            "canonicalizer": runner.TIER2_XVG_CANONICALIZER,
            "canonical_identity": "GGG", "runs": runs}
    plan["plan_digest"] = contract.digest(plan)
    return plan


def build_manifest(package, source_jit_receipt, toolchain_jit_receipt, final_bindings):
    """Build a fully bound runner manifest payload, without persisting or executing it."""
    closure = validate_source_jit_receipt(package, source_jit_receipt)
    jit = validate_toolchain_jit_receipt(toolchain_jit_receipt)
    toolchain = _validate_toolchain_binding(
        stable_cuda.toolchain_binding_from_receipt(jit), jit)
    bindings = _validate_final_bindings(final_bindings, package, source_jit_receipt, jit)
    bundles = [_build_bundle(package, closure, toolchain, bindings, identity, lane)
               for lane, identity in enumerate(IDENTITIES)]
    output = _output_plan(bundles, toolchain["gmx_realpath"])
    energy = _tier2_energy_plan(bundles, toolchain["gmx_realpath"])
    activation = package["stage2"]["receipts_and_manifests"]["activation_receipt"]
    manifest = {
        "schema": runner.MANIFEST_SCHEMA, "bundles": bundles, "output_plan": output,
        "launch_context": {"node_binding": dict(bindings["node_binding"]),
                           "capacity": dict(bindings["capacity"]), "fresh_roots": True},
        "source_closure_digest": closure["closure_digest"],
        "source_package_binding": {
            "filled_package_digest": package["package_digest"],
            "filled_package_file_sha256": bindings["source_package_file"]["sha256"],
            "physical_jit_receipt_digest": source_jit_receipt["receipt_digest"],
            "physical_jit_receipt_file_sha256": bindings["source_jit_receipt_file"]["sha256"],
            "seed_preregistration_digest": package["seed_preregistration_digest"],
            "source_closure_digest": closure["closure_digest"],
        },
        "gmx_toolchain": toolchain,
        "toolchain_jit_binding": {
            "receipt_digest": jit["receipt_digest"],
            "receipt_file_sha256": bindings["toolchain_jit_receipt_file"]["sha256"],
            "tree_binding_digest": jit["tree"]["tree_binding_digest"],
            "runtime_resolution_digest": jit["runtime"]["resolution_digest"],
        },
        "preflight": {
            "stage2_activation_receipt_path": activation["path"],
            "stage2_activation_receipt_size": activation["size"],
            "stage2_activation_receipt_sha256": activation["sha256"],
            "stage2_attempt_id": package["stage2"]["attempt_id"],
            "source_closure": closure, "scratch_path": bindings["scratch_path"],
            "data_path": bindings["data_path"],
        },
        "tier2_energy_plan": energy,
    }
    # Runner validators are pure here except the intentional physical source rehash gate.
    runner.validate_smoke_gmx_argv(bundles, output, dict(toolchain,
        gpu_support="CUDA", mpi_library="thread_mpi", precision="mixed", simd="AVX2_256"))
    runner.validate_tier2_energy_plan(energy, bundles, toolchain["gmx_realpath"])
    runner.validate_source_package_binding(manifest["source_package_binding"],
                                           manifest["source_closure_digest"])
    runner.validate_toolchain_jit_binding(manifest["toolchain_jit_binding"], jit)
    runner.validate_static_smoke_lane_plan(bundles, bindings["node_binding"])
    return manifest


def _toolchain_jit_hold_binding(receipt, file_row):
    validated = validate_toolchain_jit_receipt(receipt)
    return {
        "receipt_digest": validated["receipt_digest"],
        "receipt_file": dict(file_row),
        "stable_root": validated["stable_root"],
        "activation_digest": validated["activation"]["activation_digest"],
        "closure_digest": validated["closure"]["closure_digest"],
        "runtime_resolution_digest": validated["runtime"]["resolution_digest"],
        "system_executables": [dict(row) for row in validated["runtime"]["system_executables"]],
        "execution_env": dict(validated["toolchain"]["execution_env"]),
    }


def build_deny_hold(package, source_jit_receipt, toolchain_jit_receipt, manifest,
                    final_bindings):
    """Build the exact canonical review HOLD.  AUTH is explicitly absent, never synthesized."""
    closure = validate_source_jit_receipt(package, source_jit_receipt)
    jit = validate_toolchain_jit_receipt(toolchain_jit_receipt)
    toolchain = _validate_toolchain_binding(stable_cuda.toolchain_binding_from_receipt(jit), jit)
    _validate_final_bindings(final_bindings, package, source_jit_receipt, jit)
    _require(manifest == build_manifest(package, source_jit_receipt, jit, final_bindings),
             "hold_manifest_ne_deterministic_builder")
    raw = _canonical_file_bytes(manifest)
    code_rows = local_code_rows()
    hold = {
        "schema": MANIFEST_HOLD_SCHEMA, "status": HOLD_STATUS, "decision": HOLD_DECISION,
        "execution_authority": {"auth_minted": False, "auth_path": None, "auth_sha256": None,
                                "gromacs_execution_allowed": False, "remote_write_allowed": False,
                                "max_execution": 1},
        "manifest": {"relpath": runner.MANIFEST_RELPATH, "size": len(raw),
                     "sha256": _sha(raw), "payload_digest": _digest(manifest)},
        "source_binding": {
            "filled_package_digest": package["package_digest"],
            "physical_jit_receipt_digest": source_jit_receipt["receipt_digest"],
            "source_closure_digest": closure["closure_digest"],
            "seed_preregistration_digest": package["seed_preregistration_digest"],
            "filled_package_file": dict(final_bindings["source_package_file"]),
            "physical_jit_receipt_file": dict(final_bindings["source_jit_receipt_file"]),
        },
        "code_closure": code_rows, "code_closure_digest": _digest(code_rows),
        "toolchain_binding": dict(toolchain),
        "toolchain_binding_digest": _digest(toolchain),
        "toolchain_physical_jit": _toolchain_jit_hold_binding(
            jit, final_bindings["toolchain_jit_receipt_file"]),
        "predecessor_binding": {
            "authorization_digest": runner.PREDECESSOR_AUTHORIZATION_DIGEST,
            "failure_terminal_file": dict(final_bindings[
                "predecessor_failure_terminal_file"]),
            "replacement_generation": 2,
        },
        "final_bindings": {key: final_bindings[key] for key in (
            "authorized_smoke_root", "consumed_ledger_path", "scratch_path", "data_path",
            "node_binding", "capacity", "fresh_roots")},
        "blockers": ["EXPLICIT_M3_SMOKE_AUTH_NOT_MINTED",
                     "PHYSICAL_FINAL_BIND_REVIEW_NOT_ACKNOWLEDGED"],
    }
    hold["hold_digest"] = _digest(hold)
    validate_deny_hold(hold, package, source_jit_receipt, jit, manifest, rehash_code=True)
    return hold


def validate_deny_hold(hold, package, source_jit_receipt, toolchain_jit_receipt, manifest,
                       *, rehash_code=True):
    _exact_keys(hold, ("schema", "status", "decision", "execution_authority", "manifest",
                       "source_binding", "code_closure", "code_closure_digest",
                       "toolchain_binding", "toolchain_binding_digest",
                       "toolchain_physical_jit", "predecessor_binding", "final_bindings", "blockers",
                       "hold_digest"), "hold")
    _require(hold["schema"] == MANIFEST_HOLD_SCHEMA and hold["status"] == HOLD_STATUS
             and hold["decision"] == HOLD_DECISION, "hold_identity_ne_deny")
    _require(hold["execution_authority"] == {
        "auth_minted": False, "auth_path": None, "auth_sha256": None,
        "gromacs_execution_allowed": False, "remote_write_allowed": False, "max_execution": 1,
    }, "hold_execution_authority_ne_denied")
    closure = validate_source_jit_receipt(package, source_jit_receipt)
    raw = _canonical_file_bytes(manifest)
    _require(hold["manifest"] == {"relpath": runner.MANIFEST_RELPATH,
                                  "size": len(raw), "sha256": _sha(raw),
                                  "payload_digest": _digest(manifest)},
             "hold_manifest_binding_ne")
    binding = hold["source_binding"]
    _exact_keys(binding, ("filled_package_digest", "physical_jit_receipt_digest",
                          "source_closure_digest", "seed_preregistration_digest",
                          "filled_package_file", "physical_jit_receipt_file"), "hold_source_binding")
    _require(binding["filled_package_digest"] == package["package_digest"]
             and binding["physical_jit_receipt_digest"] == source_jit_receipt["receipt_digest"]
             and binding["source_closure_digest"] == closure["closure_digest"]
             and binding["seed_preregistration_digest"] == package["seed_preregistration_digest"],
             "hold_source_digest_cross_binding_ne")
    _require(binding["filled_package_file"]["payload_digest"] == package["package_digest"]
             and binding["physical_jit_receipt_file"]["payload_digest"]
             == source_jit_receipt["receipt_digest"], "hold_source_file_payload_digest_ne")
    _validate_code_rows(hold["code_closure"], rehash=rehash_code)
    _require(hold["code_closure_digest"] == _digest(hold["code_closure"]),
             "hold_code_closure_digest_ne")
    jit = validate_toolchain_jit_receipt(toolchain_jit_receipt)
    _validate_toolchain_binding(hold["toolchain_binding"], jit)
    _require(hold["toolchain_binding_digest"] == _digest(hold["toolchain_binding"]),
             "hold_toolchain_digest_ne")
    _require(hold["toolchain_physical_jit"] == _toolchain_jit_hold_binding(
        jit, hold["toolchain_physical_jit"].get("receipt_file", {})),
        "hold_toolchain_jit_binding_ne")
    predecessor = hold["predecessor_binding"]
    _exact_keys(predecessor, ("authorization_digest", "failure_terminal_file",
                              "replacement_generation"), "hold_predecessor_binding")
    _require(predecessor["authorization_digest"] == runner.PREDECESSOR_AUTHORIZATION_DIGEST
             and predecessor["replacement_generation"] == 2,
             "hold_predecessor_generation_ne")
    terminal_row = predecessor["failure_terminal_file"]
    _require(isinstance(terminal_row, dict)
             and isinstance(terminal_row.get("payload_digest"), str)
             and _HEX64.fullmatch(terminal_row["payload_digest"]),
             "hold_predecessor_terminal_digest_invalid")
    _validate_authority_file(
        terminal_row, runner.PREDECESSOR_SMOKE_ROOT,
        runner.PREDECESSOR_FAILURE_TERMINAL_RELPATH,
        terminal_row["payload_digest"], "hold_predecessor_failure_terminal")
    _exact_keys(hold["final_bindings"], (
        "authorized_smoke_root", "consumed_ledger_path", "scratch_path", "data_path",
        "node_binding", "capacity", "fresh_roots"), "hold_final_bindings")
    # A re-sealed HOLD is not allowed to alter paths, node/capacity facts, stage
    # argv/env/cwd/output plans, or either authority-file row.  Reconstruct the
    # complete deterministic input and require the supplied manifest byte model.
    deterministic_bindings = dict(hold["final_bindings"])
    deterministic_bindings["source_package_file"] = dict(binding["filled_package_file"])
    deterministic_bindings["source_jit_receipt_file"] = dict(
        binding["physical_jit_receipt_file"])
    deterministic_bindings["toolchain_jit_receipt_file"] = dict(
        hold["toolchain_physical_jit"]["receipt_file"])
    deterministic_bindings["predecessor_failure_terminal_file"] = dict(terminal_row)
    expected_manifest = build_manifest(package, source_jit_receipt, jit,
                                       deterministic_bindings)
    _require(manifest == expected_manifest, "hold_manifest_ne_deterministic_builder")
    _require(hold["blockers"] == ["EXPLICIT_M3_SMOKE_AUTH_NOT_MINTED",
                                   "PHYSICAL_FINAL_BIND_REVIEW_NOT_ACKNOWLEDGED"],
             "hold_blocker_roster_ne")
    unsigned = dict(hold)
    claimed = unsigned.pop("hold_digest")
    _require(isinstance(claimed, str) and _HEX64.fullmatch(claimed)
             and claimed == _digest(unsigned), "hold_digest_ne")
    return True


def canonical_roundtrip(value):
    """Strict canonical JSON round-trip used by the local persistence layer."""
    raw = _canonical_bytes(value)
    parsed = json.loads(raw.decode("utf-8"))
    _require(_canonical_bytes(parsed) == raw, "canonical_roundtrip_ne")
    return parsed


__all__ = [
    "SmokeManifestHoldError", "build_manifest", "build_deny_hold", "validate_deny_hold",
    "validate_source_jit_receipt", "local_code_rows", "canonical_roundtrip",
]
