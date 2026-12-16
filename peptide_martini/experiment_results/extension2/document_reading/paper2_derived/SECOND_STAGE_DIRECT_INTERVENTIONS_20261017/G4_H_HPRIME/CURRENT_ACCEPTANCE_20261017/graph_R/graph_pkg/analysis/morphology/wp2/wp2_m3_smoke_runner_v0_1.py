"""WP2 adapted-M3 SMOKE RUNNER (CANDIDATE v0.1) -- P0-B Wave 1, module 1.

The 2-run technical smoke (GGG + DWW, 10 ns each) that must PASS before any preparation AUTH. It REUSES the
Wave-0 mechanics unchanged -- the execution contract, the typed bundle, the finite-stage core with its
embedded command spy, the Tier-1 parser and the deployment gate -- and adds only what is specific to smoke:

  * exactly the two contract smoke sequences, in their own identity namespace (`<SEQ>_smoke`) which is
    DISJOINT from the formal 228 -- smoke coordinates can never enter the production identity space;
  * `max_execution = 1`: an execution ledger refuses a second dispatch of the same smoke identity;
  * the M3-4 checklist: adapted type / charge / mass / ordered beads / topology includes / numerical
    stability / LINCS-fatal-Xid / ns-day / scratch-data capacity / the 20 ps output footprint;
  * a 2-run technical receipt.

It reads NO scientific value: no aggregation, no kappa2, no SASA, no H0, no per-frame F/D/P. The PUBLIC entry
fixes the real subprocess executor and exposes no injection point; `_smoke_core` is the PRIVATE test seam.
Cluster facts (topology facts, capacity, roots) are final-bind slots that FAIL CLOSED while UNBOUND.
"""
from __future__ import annotations

import os
import re
import socket
import stat
import subprocess
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import wp2_m3_execution_contract_v0_1 as contract    # noqa: E402
import wp2_m3_execution_bundle_v0_1 as bundle_mod    # noqa: E402
import wp2_m3_finite_stage_core_v0_1 as core         # noqa: E402
import wp2_m3_tier1_parser_v0_1 as tier1             # noqa: E402
import wp2_m3_deployment_gate_v0_1 as gate           # noqa: E402

SMOKE_SCHEMA = "adapted-m3-smoke-technical-receipt-v0.4"
STATUS_MECHANICS = "SMOKE_MECHANICS_TEST_ONLY"     # all the PRIVATE core may ever emit
STATUS_PASS = "M3_SMOKE_PASS"                      # only the PUBLIC coordinator may emit this
CLAIM_RELNAME = "smoke_claim.json"
MAX_EXECUTION = 1
SMOKE_NS = contract.SMOKE_NS                          # 10
SMOKE_MARK = "smoke"
_TOPOLOGY_KEYS = frozenset({"adapted_types", "charges", "masses", "mass_sources", "particle_roles",
                            "bead_order", "topology_includes"})
_CAPACITY_KEYS = frozenset({"scratch_bytes_free", "data_bytes_free", "scratch_bytes_required",
                            "data_bytes_required"})
# These are policy, not final-bind slots.  The smoke writes a 1,200-peptide 10-ns trajectory for each of
# two identities and keeps all four Tier-2 reference-stage packages.  Ten GiB per logical area is the
# reviewed conservative floor; when scratch and data share a device, that device must have the SUM free.
SMOKE_SCRATCH_BYTES_REQUIRED = 10 * 1024 ** 3
SMOKE_DATA_BYTES_REQUIRED = 10 * 1024 ** 3
CAPACITY_POLICY_SCHEMA = "adapted-m3-smoke-capacity-policy-v0.1"
POST_RUN_FOOTPRINT_SCHEMA = "adapted-m3-smoke-post-run-footprint-v0.1"
_CAPACITY_OBSERVATION_KEYS = frozenset({
    "schema", "scratch_path", "data_path", "scratch_st_dev", "data_st_dev", "same_device",
    "enforcement", "scratch_bytes_free", "data_bytes_free", "scratch_bytes_required",
    "data_bytes_required", "scratch_headroom", "data_headroom", "combined_bytes_required",
    "shared_device_bytes_free", "shared_device_headroom", "policy_satisfied",
    "capacity_observation_digest",
})
_POST_RUN_FOOTPRINT_KEYS = frozenset({
    "schema", "phase", "smoke_root", "regular_file_count", "directory_count", "bytes", "run_rows",
    "tree_layout_digest", "capacity", "footprint_digest",
})
_TOOLCHAIN_BINDING_KEYS = frozenset({
    "gmxrc_path", "gmxrc_sha256", "gmx_realpath", "gmx_binary_sha256", "gromacs_version",
    "gmx_version_transcript_path", "gmx_version_transcript_sha256", "gmx_version_argv", "gmx_version_rc",
})
_TOOLCHAIN_RECORD_KEYS = frozenset(set(_TOOLCHAIN_BINDING_KEYS) | {
    "gpu_support", "mpi_library", "precision", "simd",
})
_STAGE_SUBCOMMAND = {
    "em_grompp": "grompp", "em_mdrun": "mdrun",
    "nvt_grompp": "grompp", "nvt_mdrun": "mdrun",
    "npt_grompp": "grompp", "npt_mdrun": "mdrun",
    "production_grompp": "grompp", "smoke_mdrun": "mdrun",
}
_REQUIRED_GMX_STAGE_NAMES = frozenset(_STAGE_SUBCOMMAND)
_SHA_RE = re.compile(r"^[0-9a-f]{64}$")
SOURCE_CLOSURE_SCHEMA = "adapted-m3-smoke-source-closure-v0.1"
_SOURCE_ROW_KEYS = frozenset({"role", "relpath", "path", "size", "sha256"})
_SHARED_MDP_ROLES = ("monomer_em", "full_em")
_IDENTITY_MDP_ROLES = ("nvt", "npt", "production_10ns")
_PREFLIGHT_KEYS = frozenset({"stage2_activation_receipt_path", "stage2_activation_receipt_size",
                             "stage2_activation_receipt_sha256", "stage2_attempt_id",
                             "source_closure", "scratch_path", "data_path"})
GLOBAL_RESOURCE_EPOCH_CLAIM_PATH = "<node>/.wp2_resource_epoch.claim"


class SmokeRunnerError(Exception):
    """Fail-closed refusal in the M3 smoke runner."""


def _require(cond, err):
    if not cond:
        raise SmokeRunnerError(err)


def _delegate(fn, *a, **k):
    try:
        return fn(*a, **k)
    except (contract.ExecutionContractError, bundle_mod.ExecutionBundleError, core.FiniteStageError,
            tier1.Tier1ParserError, gate.DeploymentGateError) as exc:
        raise SmokeRunnerError(str(exc)) from exc


def _is_sha(value):
    return isinstance(value, str) and bool(_SHA_RE.fullmatch(value))


def _canonical_absolute_file(path, where, *, executable=False):
    """Require the exact physical path later placed in the manifest; PATH lookup and symlinks are forbidden."""
    _require(isinstance(path, str) and path.startswith("/") and path == os.path.realpath(path),
             "toolchain_path_not_canonical_absolute:%s" % where)
    _require(not os.path.islink(path) and os.path.isfile(path), "toolchain_file_missing:%s" % where)
    if executable:
        _require(os.access(path, os.X_OK), "toolchain_binary_not_executable")
    return path


def _single_version_field(text, label):
    values = re.findall(r"(?m)^\s*%s:\s*(\S.*?)\s*$" % re.escape(label), text)
    _require(len(values) == 1, "gmx_version_field_ne_exactly_one:%s" % label.lower().replace(" ", "_"))
    return values[0]


def validate_bound_toolchain_record(toolchain):
    """Validate the normalized record carried into the smoke receipt and Tier-2.

    This is deliberately value-agnostic about the future absolute paths, SHAs and GROMACS version: those
    values remain final-bind slots for the future smoke manifest/AUTH.  The capability floor is not a slot:
    an OpenCL/CPU, external-MPI, double-precision or non-AVX2_256 build can never pass.
    """
    _require(isinstance(toolchain, dict) and frozenset(toolchain) == _TOOLCHAIN_RECORD_KEYS,
             "toolchain_record_keys_ne")
    for key in ("gmxrc_path", "gmx_realpath", "gmx_version_transcript_path"):
        value = toolchain[key]
        _require(isinstance(value, str) and value.startswith("/") and value == os.path.normpath(value),
                 "toolchain_record_path_not_absolute_canonical:%s" % key)
        _require(value != contract.UNBOUND, "toolchain_record_path_unbound:%s" % key)
    for key in ("gmxrc_sha256", "gmx_binary_sha256", "gmx_version_transcript_sha256"):
        _require(_is_sha(toolchain[key]), "toolchain_record_sha_invalid:%s" % key)
    _require(isinstance(toolchain["gromacs_version"], str) and toolchain["gromacs_version"]
             and toolchain["gromacs_version"] != contract.UNBOUND, "gromacs_version_unbound")
    _require(toolchain["gmx_version_argv"] == [toolchain["gmx_realpath"], "--version"],
             "gmx_version_argv_ne_bound_binary")
    _require(type(toolchain["gmx_version_rc"]) is int and toolchain["gmx_version_rc"] == 0,
             "gmx_version_rc_ne_zero")
    _require(toolchain["gpu_support"] == "CUDA", "gmx_gpu_support_ne_cuda")
    _require(toolchain["mpi_library"] == "thread_mpi", "gmx_mpi_library_ne_thread_mpi")
    _require(toolchain["precision"] == "mixed", "gmx_precision_ne_mixed")
    _require(toolchain["simd"] == "AVX2_256", "gmx_simd_ne_avx2_256")
    return dict(toolchain)


def validate_cuda_toolchain_binding(binding):
    """Physically re-hash the future manifest's GMXRC, executable and frozen ``gmx --version`` transcript.

    No executable is run here.  The transcript is accepted only with exact ``[gmx_realpath, --version]``
    provenance, rc=0, a SHA-bound physical text file and all four required build fields.  This validator is
    called before the one-shot claim and before any smoke executor.
    """
    _require(isinstance(binding, dict) and frozenset(binding) == _TOOLCHAIN_BINDING_KEYS,
             "toolchain_binding_keys_ne")
    for key in ("gmxrc_sha256", "gmx_binary_sha256", "gmx_version_transcript_sha256"):
        _require(_is_sha(binding[key]), "toolchain_binding_sha_invalid:%s" % key)
    _require(isinstance(binding["gromacs_version"], str) and binding["gromacs_version"]
             and binding["gromacs_version"] != contract.UNBOUND, "gromacs_version_unbound")
    _require(binding["gmx_version_argv"] == [binding["gmx_realpath"], "--version"],
             "gmx_version_argv_ne_bound_binary")
    _require(type(binding["gmx_version_rc"]) is int and binding["gmx_version_rc"] == 0,
             "gmx_version_rc_ne_zero")

    gmxrc = _canonical_absolute_file(binding["gmxrc_path"], "gmxrc")
    binary = _canonical_absolute_file(binding["gmx_realpath"], "gmx_binary", executable=True)
    transcript_path = _canonical_absolute_file(binding["gmx_version_transcript_path"], "gmx_version_transcript")
    gmxrc_bytes = _read_bytes(gmxrc)
    binary_bytes = _read_bytes(binary)
    transcript_bytes = _read_bytes(transcript_path)
    _require(_sha(gmxrc_bytes) == binding["gmxrc_sha256"], "gmxrc_sha_ne_binding")
    _require(_sha(binary_bytes) == binding["gmx_binary_sha256"], "gmx_binary_sha_ne_binding")
    _require(_sha(transcript_bytes) == binding["gmx_version_transcript_sha256"],
             "gmx_version_transcript_sha_ne_binding")
    try:
        text = transcript_bytes.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise SmokeRunnerError("gmx_version_transcript_not_utf8") from exc
    version = _single_version_field(text, "GROMACS version")
    record = dict(binding,
                  gpu_support=_single_version_field(text, "GPU support"),
                  mpi_library=_single_version_field(text, "MPI library"),
                  precision=_single_version_field(text, "Precision"),
                  simd=_single_version_field(text, "SIMD instructions"))
    _require(version == binding["gromacs_version"], "gromacs_version_ne_binding")
    return validate_bound_toolchain_record(record)


def revalidate_cuda_toolchain_record(toolchain):
    """Re-hash a previously normalized record immediately before a later fixed evidence producer."""
    normalized = validate_bound_toolchain_record(toolchain)
    binding = {key: normalized[key] for key in _TOOLCHAIN_BINDING_KEYS}
    _require(validate_cuda_toolchain_binding(binding) == normalized, "toolchain_record_ne_physical_revalidation")
    return normalized


def smoke_run_id(sequence):
    """The REAL smoke identity from the contract (own replicate + own arm), not an outer label."""
    return _delegate(contract.smoke_identity, sequence)["run_id"]


def expected_frame_count(total_ns, dt_ps):
    """Exact integer milli-ps cadence (never float comparison): 10 ns @ 20 ps -> 501 frames."""
    _require(type(total_ns) is int and total_ns > 0, "total_ns_invalid")
    _require(type(dt_ps) in (int, float) and dt_ps > 0, "dt_ps_invalid")
    total_mps = int(round(total_ns * 1000 * 1000))
    step_mps = int(round(dt_ps * 1000))
    _require(step_mps > 0 and total_mps % step_mps == 0, "cadence_not_integral")
    return total_mps // step_mps + 1


def validate_topology_facts(sequence, facts):
    """The M3-4 topology checklist over Stage-2's effective dynamics masses and particle roles.

    An adapted atomtype default is positive.  A zero mass is valid only for an ITP-authenticated dependent
    virtual site; it must be an explicit ITP override.  Positive explicit overrides remain valid physical
    particles (the Martini-3 TRP constructors are the exact38 example).
    """
    import math
    _require(isinstance(facts, dict) and frozenset(facts) == _TOPOLOGY_KEYS, "topology_facts_keys_ne")
    for key in ("adapted_types", "charges", "masses", "mass_sources", "particle_roles", "bead_order"):
        _require(isinstance(facts[key], list) and facts[key], "topology_%s_empty" % key)
    n = len(facts["bead_order"])
    _require(all(len(facts[k]) == n for k in
                 ("adapted_types", "charges", "masses", "mass_sources", "particle_roles")),
             "topology_column_length_ne:%s" % sequence)
    _require(facts["bead_order"] == list(range(1, n + 1)), "bead_order_not_1_to_n:%s" % sequence)
    for t in facts["adapted_types"]:
        _require(isinstance(t, str) and t and t != contract.UNBOUND, "adapted_type_invalid:%s" % sequence)
    for c in facts["charges"]:
        _require(type(c) in (int, float) and math.isfinite(c), "charge_not_finite:%s" % sequence)
    for i, (m, source, role) in enumerate(zip(facts["masses"], facts["mass_sources"],
                                               facts["particle_roles"]), 1):
        _require(type(m) in (int, float) and math.isfinite(m) and m >= 0.0,
                 "model_mass_not_finite_nonnegative:%s:%d" % (sequence, i))
        _require(source in ("itp_explicit_override", "adapted_atomtype_ff_default"),
                 "mass_source_invalid:%s:%d" % (sequence, i))
        _require(role in ("physical", "virtual_site"), "particle_role_invalid:%s:%d" % (sequence, i))
        if role == "virtual_site":
            _require(float(m) == 0.0 and source == "itp_explicit_override",
                     "virtual_site_mass_policy_invalid:%s:%d" % (sequence, i))
        else:
            _require(m > 0.0, "physical_model_mass_not_positive:%s:%d" % (sequence, i))
    inc = facts["topology_includes"]
    _require(isinstance(inc, list) and inc, "topology_includes_empty:%s" % sequence)
    for rel in inc:
        _require(isinstance(rel, str) and rel and not rel.startswith("/") and ".." not in rel.split("/"),
                 "topology_include_not_root_relative:%s" % sequence)
    return {"sequence": sequence, "n_beads": n, "includes": len(inc),
            "n_virtual_sites": sum(r == "virtual_site" for r in facts["particle_roles"]),
            "n_explicit_mass_overrides": sum(s == "itp_explicit_override" for s in facts["mass_sources"]),
            "topology_facts_digest": contract.digest(facts)}


def validate_capacity(capacity):
    """Validate the fixed logical budgets; callers cannot lower or inflate the reviewed policy."""
    _require(isinstance(capacity, dict) and frozenset(capacity) == _CAPACITY_KEYS, "capacity_keys_ne")
    for k in _CAPACITY_KEYS:
        _require(type(capacity[k]) is int and capacity[k] >= 0, "capacity_not_int:%s" % k)
    _require(capacity["scratch_bytes_required"] == SMOKE_SCRATCH_BYTES_REQUIRED,
             "scratch_capacity_required_ne_fixed_policy")
    _require(capacity["data_bytes_required"] == SMOKE_DATA_BYTES_REQUIRED,
             "data_capacity_required_ne_fixed_policy")
    _require(capacity["scratch_bytes_free"] >= capacity["scratch_bytes_required"], "scratch_capacity_short")
    _require(capacity["data_bytes_free"] >= capacity["data_bytes_required"], "data_capacity_short")
    return {"scratch_headroom": capacity["scratch_bytes_free"] - capacity["scratch_bytes_required"],
            "data_headroom": capacity["data_bytes_free"] - capacity["data_bytes_required"]}


def _smoke_core(*, bundles, launch_context, runner, probe, log_reader):
    """PRIVATE core (tests inject runner/probe/log_reader). The public entry fixes the real executor."""
    for fn in (runner, probe, log_reader):
        _require(callable(fn), "seam_not_callable")
    _require(isinstance(bundles, list) and len(bundles) == len(contract.SMOKE_SEQUENCES), "smoke_bundles_ne_2")
    lc = launch_context
    _require(isinstance(lc, dict) and {"node_binding", "topology_facts", "capacity", "fresh_roots",
                                      "gmx_toolchain"} <= set(lc),
             "launch_context_keys_ne")
    _require(lc["fresh_roots"] is True, "smoke_roots_not_fresh")
    toolchain = validate_bound_toolchain_record(lc["gmx_toolchain"])
    node = _delegate(gate.validate_node_binding, lc["node_binding"])
    cap = validate_capacity(lc["capacity"])

    seen, runs = set(), []
    for bun in bundles:
        seq = bun["sequence"]
        rid = smoke_run_id(seq)
        _require(rid not in seen, "max_execution_exceeded:%s" % rid)          # max_execution = 1
        seen.add(rid)
        _require(bun["kind"] == "smoke", "bundle_kind_ne_smoke")
        _require(bun["arm"] == contract.SMOKE_ARM and bun["replicate"] == contract.SMOKE_REPLICATE,
                 "bundle_not_in_smoke_namespace:%s" % bun.get("run_id"))
        _require(bun["run_id"] == rid, "bundle_run_id_ne_smoke_identity:%s" % bun.get("run_id"))
        _delegate(bundle_mod.assert_executable, bun)
        topo = validate_topology_facts(seq, lc["topology_facts"][seq])
        run_receipt = _delegate(core.run_bundle, bun, runner, probe)          # finite stages, first rc!=0 stops
        verdict = _delegate(tier1.parse_technical, log_reader(rid), stage="smoke_mdrun")
        _delegate(tier1.require_clean, verdict)
        frames = expected_frame_count(SMOKE_NS, contract.L0_DT_PS)
        runs.append({"smoke_run_id": rid, "sequence": seq, "topology": topo,
                     "stages_executed": run_receipt["stages_executed"],
                     "run_receipt_digest": run_receipt["run_receipt_digest"],
                     "technical_verdict": verdict["verdict"], "ns_per_day": verdict["ns_per_day"],
                     "expected_frames_20ps": frames})
    _require(len(runs) == 2, "smoke_runs_ne_2")
    throughput = _delegate(tier1.measured_throughput,
                           [{"schema": tier1.PARSER_SCHEMA, "ns_per_day": r["ns_per_day"]} for r in runs])
    receipt = {"schema": SMOKE_SCHEMA, "status": STATUS_MECHANICS,      # NEVER a formal PASS
               "source_authenticated": False, "sequences": list(contract.SMOKE_SEQUENCES),
               "smoke_ns": SMOKE_NS, "max_execution": MAX_EXECUTION, "runs": runs,
               "node": node, "capacity_headroom": cap, "measured_throughput": throughput,
               "gmx_toolchain": toolchain, "gmx_toolchain_digest": contract.digest(toolchain),
               "enters_formal_228": False, "reads_scientific_value": False}
    receipt["smoke_receipt_digest"] = contract.digest(receipt)
    return receipt


_AUTH_KEYS = frozenset({"schema", "status", "action", "authorization_digest",
                        "authorized_smoke_root", "stage2_control_root", "stage2_native_root",
                        "smoke_manifest_sha256", "smoke_manifest_payload_digest",
                        "manifest_hold_sha256", "manifest_hold_digest", "consumed_ledger_path",
                        "max_executions", "authority_files",
                        "predecessor_authorization_digest",
                        "predecessor_failure_terminal_sha256",
                        "predecessor_failure_terminal_digest"})
AUTH_SCHEMA = "adapted-m3-smoke-authorization-v0.6"
AUTH_STATUS = "M3_SMOKE_AUTHORIZATION_ISSUED"
AUTH_ACTION = "EXECUTE_BOUND_GGG_DWW_10NS_TIER2_SMOKE_GENERATION_2_ONCE_AFTER_AUTH1_FAILURE"
MANIFEST_SCHEMA = "adapted-m3-smoke-manifest-v0.4"
_MANIFEST_KEYS = frozenset({"schema", "bundles", "output_plan", "launch_context",
                            "source_closure_digest", "source_package_binding",
                            "gmx_toolchain", "toolchain_jit_binding", "preflight",
                            "tier2_energy_plan"})
_SOURCE_PACKAGE_BINDING_KEYS = frozenset({"filled_package_digest",
                                          "filled_package_file_sha256",
                                          "physical_jit_receipt_digest",
                                          "physical_jit_receipt_file_sha256",
                                          "seed_preregistration_digest",
                                          "source_closure_digest"})
_TOOLCHAIN_JIT_BINDING_KEYS = frozenset({"receipt_digest", "receipt_file_sha256",
                                         "tree_binding_digest", "runtime_resolution_digest"})
_PUBLIC_LAUNCH_KEYS = frozenset({"node_binding", "capacity", "fresh_roots"})
_AUTHORITY_HANDOFF_KEYS = frozenset({"manifest_hold", "filled_source_package",
                                     "source_jit_receipt", "toolchain_jit_receipt", "user_go",
                                     "predecessor_failure_terminal"})
_AUTHORITY_HANDOFF_ROW_KEYS = frozenset({"path", "relpath", "size", "sha256", "payload_digest"})

# These are deployment locators, not caller-selectable inputs.  The source package remains in its separately
# activated source_v0_1 tree; all generation-2 reviewed control records are under authority_v0_2/control.
# The separately sealed AUTH-1 failure terminal remains at its immutable generation-1 locator.  Read-only mode
# bits are useful deployment evidence, but are not claimed to protect against another writer with the same OS
# privilege.  The authority boundary here is the explicit USER_GO record plus immutable-deployment bytes.
SOURCE_DEPLOYMENT_ROOT = "<node>/m3_smoke_source_v0_1"
AUTHORITY_DEPLOYMENT_ROOT = "<node>/m3_smoke_authority_v0_2"
CODE_DEPLOYMENT_ROOT = "<node>/m3_smoke_mechanics_v0_2"
MANIFEST_RELPATH = "control/M3_SMOKE_MANIFEST_v0.2.json"
PREDECESSOR_AUTHORIZATION_DIGEST = (
    "1355898975c5f17d9e62600740097d698c2d1db90bd77e7e7e96b92599da0933"
)
PREDECESSOR_SMOKE_ROOT = "<node>/m3_smoke_v0_1"
PREDECESSOR_FAILURE_TERMINAL_RELPATH = "smoke_auth1_failure_terminal.json"
PREDECESSOR_FAILURE_TERMINAL_PATH = (
    PREDECESSOR_SMOKE_ROOT + "/" + PREDECESSOR_FAILURE_TERMINAL_RELPATH
)
PREDECESSOR_FAILURE_SCHEMA = "adapted-m3-smoke-auth1-no-execution-failure-terminal-v0.1"
PREDECESSOR_FAILURE_STATUS = "M3_SMOKE_AUTH_1_FAILURE_SEALED_NO_EXECUTION"
PREDECESSOR_FAILURE_REASON = "parser_false_positive_epsilon_rf_inf"
PREDECESSOR_AUTHORIZATION_PATH = (
    "<node>/m3_smoke_authority_v0_1/control/M3_SMOKE_AUTHORIZATION_v0.1.json"
)
PREDECESSOR_AUTHORIZATION_SHA256 = (
    "c87f4d417a16a5feae02020f5ca0e2696b38d5029732b0c40d5a844ed08b3889"
)
PREDECESSOR_MANIFEST_PATH = (
    "<node>/m3_smoke_authority_v0_1/control/M3_SMOKE_MANIFEST_v0.1.json"
)
PREDECESSOR_MANIFEST_SHA256 = (
    "e8a3b6c2fac8b66c65dd890bb4e7b9cca98b39318737b024f2f82eb946caac21"
)
PREDECESSOR_MANIFEST_PAYLOAD_DIGEST = (
    "08d000e1e4f8e870f7f87fa1e9e64b23762bbbad8fbf48e4e1cc1a7d02bf032d"
)
PREDECESSOR_FAILURE_SEAL_USER_GO_SHA256 = (
    "80eabed7411cb2cff6ee61ff997984291326a1445bc8cfd72ad59e44fb65b4e5"
)
PREDECESSOR_FAILURE_SEAL_USER_GO_DIGEST = (
    "b81715786778682e34b04ca549aaa74bab7138e61465fe827d82e428dcaa4a5a"
)
PREDECESSOR_FAILURE_SEALER_CODE_SHA256 = (
    "747ccff26fe8f9b1128eaf65c97b32239f0e51f5c6303dff4463a7453c153e48"
)
PREDECESSOR_FAILURE_SEAL_USER_TEXT_SHA256 = (
    "2ef4187303a9fc2b24c333ae9f9d825729ce41322fc9bc1e5bbfabd6c2b3e97a"
)
CONSUMED_LEDGER_PATH = "<node>/m3_smoke_consumed_ledger_v0_1"
PREDECESSOR_CONSUMED_CLAIM_PATH = (
    CONSUMED_LEDGER_PATH + "/" + PREDECESSOR_AUTHORIZATION_DIGEST + ".consumed"
)
_AUTHORITY_HANDOFF_LOCATORS = {
    "filled_source_package": (SOURCE_DEPLOYMENT_ROOT,
                              "control/M3_SMOKE_SOURCE_PACKAGE_FILLED_v0.1.json"),
    "manifest_hold": (AUTHORITY_DEPLOYMENT_ROOT, "control/M3_SMOKE_MANIFEST_HOLD_v0.2.json"),
    "source_jit_receipt": (AUTHORITY_DEPLOYMENT_ROOT,
                           "control/M3_SMOKE_SOURCE_PACKAGE_PHYSICAL_JIT_RECEIPT_v0.1.json"),
    "toolchain_jit_receipt": (AUTHORITY_DEPLOYMENT_ROOT,
                              "control/M3_STABLE_CUDA_PHYSICAL_JIT_RECEIPT_v0.1.json"),
    "user_go": (AUTHORITY_DEPLOYMENT_ROOT, "control/M3_SMOKE_USER_GO_v0.2.json"),
    "predecessor_failure_terminal": (PREDECESSOR_SMOKE_ROOT,
                                     PREDECESSOR_FAILURE_TERMINAL_RELPATH),
}
USER_GO_SCHEMA = "adapted-m3-smoke-user-go-v0.2"
USER_GO_STATUS = "M3_SMOKE_USER_GO_ISSUED"
USER_GO_DECISION = "GO"
USER_GO_ACTION = AUTH_ACTION
_USER_GO_KEYS = frozenset({"schema", "status", "decision", "action", "scope", "bindings",
                            "go_digest"})
_USER_GO_SCOPE = {
    "sequences": list(contract.SMOKE_SEQUENCES), "smoke_ns": SMOKE_NS, "tier2_enabled": True,
    "max_execution": 1, "automatic_retry_allowed": False,
    "predecessor_generation_reexecution_allowed": True,
    "predecessor_authorization_digest": PREDECESSOR_AUTHORIZATION_DIGEST,
    "formal_production_allowed": False,
    "prep_allowed": False, "common_null_allowed": False,
}
_USER_GO_BINDING_KEYS = frozenset({"smoke_manifest", "manifest_hold", "stage2_control_root",
                                    "stage2_native_root", "authorized_smoke_root",
                                    "consumed_ledger_path", "predecessor_failure_terminal"})


def _read_bytes(path):
    _require(isinstance(path, str) and path, "path_invalid")
    _require(not os.path.islink(path) and os.path.isfile(path), "not_regular_file:%s" % path)
    with open(path, "rb") as fh:
        return fh.read()


def _sha(b):
    import hashlib
    return hashlib.sha256(bytes(b)).hexdigest()


def _read_json(path, *, exact_canonical=False):
    import json
    raw = _read_bytes(path)
    def _pairs(pairs):
        out = {}
        for key, value in pairs:
            if key in out:
                raise ValueError("duplicate_json_key:%s" % key)
            out[key] = value
        return out
    def _constant(token):
        raise ValueError("nonfinite_json_number:%s" % token)
    try:
        value = json.loads(raw.decode("utf-8"), object_pairs_hook=_pairs, parse_constant=_constant)
        if exact_canonical:
            canonical = json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                                   allow_nan=False).encode("utf-8")
            _require(raw == canonical, "json_bytes_not_exact_canonical:%s" % path)
        return value, _sha(raw)
    except SmokeRunnerError:
        raise
    except Exception as exc:                                            # noqa: BLE001
        raise SmokeRunnerError("json_unreadable:%s:%s" % (path, exc)) from exc


def _read_bound_json_file(path):
    """Read an immutable v0.4 input: canonical UTF-8 JSON plus exactly one final LF."""
    import json
    raw = _read_bytes(path)
    _require(raw.endswith(b"\n") and not raw.endswith(b"\n\n"),
             "bound_json_final_lf_ne_exactly_one:%s" % path)
    body = raw[:-1]
    _require(b"\r" not in raw and not body.startswith(b"\xef\xbb\xbf"),
             "bound_json_encoding_or_newline_invalid:%s" % path)
    def _pairs(pairs):
        out = {}
        for key, value in pairs:
            if key in out:
                raise ValueError("duplicate_json_key:%s" % key)
            out[key] = value
        return out
    def _constant(token):
        raise ValueError("nonfinite_json_number:%s" % token)
    try:
        value = json.loads(body.decode("utf-8"), object_pairs_hook=_pairs, parse_constant=_constant)
        canonical = json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                               allow_nan=False).encode("utf-8")
        _require(body == canonical, "bound_json_body_not_exact_canonical:%s" % path)
        return value, _sha(raw)
    except SmokeRunnerError:
        raise
    except Exception as exc:                                            # noqa: BLE001
        raise SmokeRunnerError("bound_json_unreadable:%s:%s" % (path, exc)) from exc


def _canonical_absolute_path(path, where, *, must_exist=True):
    _require(isinstance(path, str) and path.startswith("/") and path == os.path.normpath(path)
             and path == os.path.realpath(path), "path_not_canonical_absolute:%s" % where)
    if must_exist:
        _require(os.path.exists(path) and not os.path.islink(path), "path_missing_or_symlink:%s" % where)
    return path


def validate_physical_source_closure(source_closure, expected_digest, bundles):
    """Re-hash every wrapper/MDP/include input before the claim.

    ``mdp_closure`` used to be a caller assertion with no physical path.  Each of its relpaths must now have
    exactly one ``role=mdp`` row in this SHA-bound closure, and all closure rows are physically re-read.
    """
    _require(isinstance(source_closure, dict)
             and frozenset(source_closure) == {"schema", "files", "closure_digest"},
             "source_closure_keys_ne")
    _require(source_closure["schema"] == SOURCE_CLOSURE_SCHEMA, "source_closure_schema_ne")
    rows = source_closure["files"]
    _require(isinstance(rows, list) and rows, "source_closure_files_empty")
    seen_rel, normalized = set(), []
    for row in rows:
        _require(isinstance(row, dict) and frozenset(row) == _SOURCE_ROW_KEYS, "source_closure_row_keys_ne")
        _require(row["role"] in ("mdp", "wrapper", "include", "force_field", "packing", "other"),
                 "source_closure_role_invalid:%s" % row.get("role"))
        rel = row["relpath"]
        _require(isinstance(rel, str) and rel and not rel.startswith("/") and ".." not in rel.split("/"),
                 "source_closure_relpath_invalid:%r" % rel)
        _require(rel not in seen_rel, "source_closure_duplicate_relpath:%s" % rel)
        seen_rel.add(rel)
        path = _canonical_absolute_file(row["path"], "source_closure:%s" % rel,
                                        executable=(row["role"] == "wrapper"))
        raw = _read_bytes(path)
        _require(type(row["size"]) is int and row["size"] == len(raw),
                 "source_closure_size_ne_file:%s" % rel)
        _require(_is_sha(row["sha256"]) and row["sha256"] == _sha(raw),
                 "source_closure_sha_ne_file:%s" % rel)
        normalized.append(dict(row))
    _require(source_closure["closure_digest"] == contract.digest(normalized),
             "source_closure_digest_ne_rows")
    _require(source_closure["closure_digest"] == expected_digest, "source_closure_digest_ne_manifest")
    mdp_rows = {r["relpath"]: r["sha256"] for r in normalized if r["role"] == "mdp"}
    expected_global = {"mdp/shared/%s.mdp" % role for role in _SHARED_MDP_ROLES}
    expected_global.update("mdp/%s/%s.mdp" % (identity, role)
                           for identity in contract.SMOKE_SEQUENCES for role in _IDENTITY_MDP_ROLES)
    _require(frozenset(mdp_rows) == frozenset(expected_global), "source_closure_mdp_domain_ne_exact8")
    for bun in bundles:
        identity = bun.get("sequence")
        _require(identity in contract.SMOKE_SEQUENCES, "bundle_mdp_identity_ne_smoke")
        allowed = {"mdp/shared/%s.mdp" % role for role in _SHARED_MDP_ROLES}
        allowed.update("mdp/%s/%s.mdp" % (identity, role) for role in _IDENTITY_MDP_ROLES)
        expected_bundle = {relpath: mdp_rows[relpath] for relpath in allowed}
        _require(bun["mdp_closure"] == expected_bundle,
                 "bundle_mdp_closure_ne_physical_source:%s" % bun.get("run_id"))
    return normalized


def validate_source_package_binding(binding, source_closure_digest):
    """Carry the reviewed FILLED-package and physical-JIT identities into runner authority.

    The runner still re-hashes every runtime row independently.  These four digests close the
    otherwise missing hand-off from the source-package review/HOLD; an AUTH may no longer point
    only at a detached flattened closure while silently dropping the package/JIT identities.
    """
    _require(isinstance(binding, dict)
             and frozenset(binding) == _SOURCE_PACKAGE_BINDING_KEYS,
             "source_package_binding_keys_ne")
    for key in _SOURCE_PACKAGE_BINDING_KEYS:
        _require(_is_sha(binding[key]), "source_package_binding_digest_invalid:%s" % key)
    _require(binding["source_closure_digest"] == source_closure_digest,
             "source_package_binding_closure_digest_ne_manifest")
    return dict(binding)


def validate_toolchain_jit_binding(binding, receipt):
    _require(isinstance(binding, dict) and frozenset(binding) == _TOOLCHAIN_JIT_BINDING_KEYS,
             "toolchain_jit_binding_keys_ne")
    for key in _TOOLCHAIN_JIT_BINDING_KEYS:
        _require(_is_sha(binding[key]), "toolchain_jit_binding_digest_invalid:%s" % key)
    _require(binding == {
        "receipt_digest": receipt.get("receipt_digest"),
        "receipt_file_sha256": binding["receipt_file_sha256"],
        "tree_binding_digest": (receipt.get("tree") or {}).get("tree_binding_digest"),
        "runtime_resolution_digest": (receipt.get("runtime") or {}).get("resolution_digest"),
    }, "toolchain_jit_binding_ne_receipt")
    return dict(binding)


def _read_authority_handoff_file(row, where):
    _require(isinstance(row, dict) and frozenset(row) == _AUTHORITY_HANDOFF_ROW_KEYS,
             "authority_handoff_row_keys_ne:%s" % where)
    _simple_relpath(row.get("relpath"), "authority_handoff:%s" % where)
    path = _canonical_absolute_file(row.get("path"), "authority_handoff:%s" % where)
    _require(type(row.get("size")) is int and row["size"] > 1
             and _is_sha(row.get("sha256")) and _is_sha(row.get("payload_digest")),
             "authority_handoff_row_binding_invalid:%s" % where)
    raw = _read_bytes(path)
    _require((len(raw), _sha(raw)) == (row["size"], row["sha256"]),
             "authority_handoff_file_bytes_ne:%s" % where)
    value, actual_sha = _read_bound_json_file(path)
    _require(actual_sha == row["sha256"], "authority_handoff_file_sha_ne_loader:%s" % where)
    return value


def _validate_authority_handoff_locator(row, where):
    """Reject a byte-identical authority copy at any caller-selected locator."""
    _require(where in _AUTHORITY_HANDOFF_LOCATORS, "authority_handoff_role_unknown:%s" % where)
    root, relpath = _AUTHORITY_HANDOFF_LOCATORS[where]
    _require(row.get("relpath") == relpath, "authority_handoff_relpath_ne_fixed:%s" % where)
    _require(row.get("path") == root + "/" + relpath,
             "authority_handoff_path_ne_fixed:%s" % where)
    return True


def _validate_predecessor_failure_terminal(terminal, row):
    """Authenticate the sealed AUTH-1 failure that makes generation 2 a replacement run.

    This is intentionally more than a caller assertion.  The terminal is loaded from its
    fixed generation-1 locator, its canonical payload digest is recomputed, and the retained
    AUTH-1 consumed claim is physically re-read.  Thus a new smoke root cannot be presented as
    an ordinary retry or be used to erase the already-consumed predecessor authorization.
    """
    expected_keys = frozenset({
        "schema", "status", "reason", "authorization", "forensic_receipt",
        "failure_evidence", "consumed_claim", "resource_lease", "quiescence",
        "policy", "failure_seal_user_go", "terminal_digest",
    })
    _require(isinstance(terminal, dict) and frozenset(terminal) == expected_keys,
             "predecessor_failure_terminal_keys_ne")
    _require(terminal["schema"] == PREDECESSOR_FAILURE_SCHEMA
             and terminal["status"] == PREDECESSOR_FAILURE_STATUS
             and terminal["reason"] == PREDECESSOR_FAILURE_REASON,
             "predecessor_failure_terminal_identity_ne")
    unsigned = {key: value for key, value in terminal.items() if key != "terminal_digest"}
    _require(_is_sha(terminal["terminal_digest"])
             and terminal["terminal_digest"] == contract.digest(unsigned)
             and terminal["terminal_digest"] == row["payload_digest"],
             "predecessor_failure_terminal_digest_ne")

    authorization = terminal.get("authorization")
    _require(isinstance(authorization, dict)
             and frozenset(authorization) == {
                 "authorization_digest", "authorization_file", "manifest_file", "max_execution"},
             "predecessor_failure_authorization_keys_ne")
    _require(authorization["authorization_digest"] == PREDECESSOR_AUTHORIZATION_DIGEST
             and type(authorization["max_execution"]) is int
             and authorization["max_execution"] == 1,
             "predecessor_failure_authorization_identity_ne")
    _require(authorization["authorization_file"] == {
        "path": PREDECESSOR_AUTHORIZATION_PATH,
        "size": 2675,
        "sha256": PREDECESSOR_AUTHORIZATION_SHA256,
    }, "predecessor_failure_authorization_file_ne")
    _require(authorization["manifest_file"] == {
        "path": PREDECESSOR_MANIFEST_PATH,
        "size": 32625,
        "sha256": PREDECESSOR_MANIFEST_SHA256,
        "payload_digest": PREDECESSOR_MANIFEST_PAYLOAD_DIGEST,
    }, "predecessor_failure_manifest_file_ne")
    _require(terminal.get("failure_seal_user_go") == {
        "payload_digest": PREDECESSOR_FAILURE_SEAL_USER_GO_DIGEST,
        "sealer_code_sha256": PREDECESSOR_FAILURE_SEALER_CODE_SHA256,
        "sha256": PREDECESSOR_FAILURE_SEAL_USER_GO_SHA256,
        "size": 2633,
        "user_authorization_text_sha256": PREDECESSOR_FAILURE_SEAL_USER_TEXT_SHA256,
    }, "predecessor_failure_seal_user_go_ne_bound")

    evidence = terminal.get("failure_evidence")
    _require(isinstance(evidence, dict)
             and evidence.get("root") == PREDECESSOR_SMOKE_ROOT
             and evidence.get("dww_file_count") == 0
             and type(evidence.get("ggg_file_count")) is int
             and evidence["ggg_file_count"] > 0
             and evidence.get("successful_sealed_outputs_absent")
             == ["smoke_receipt.json", "smoke_tier2_terminal.json", "tier2_package.json"],
             "predecessor_failure_evidence_ne_consumed_partial_generation")
    policy = terminal.get("policy")
    _require(isinstance(policy, dict)
             and policy.get("retry_allowed") is False
             and policy.get("gromacs_execution_allowed") is False
             and policy.get("consumed_claim_retained") is True
             and policy.get("failure_root_retained") is True,
             "predecessor_failure_policy_ne_sealed_no_retry")

    claim = terminal.get("consumed_claim")
    expected_claim_sha = _sha(PREDECESSOR_AUTHORIZATION_DIGEST.encode("ascii"))
    _require(claim == {"path": PREDECESSOR_CONSUMED_CLAIM_PATH,
                       "size": len(PREDECESSOR_AUTHORIZATION_DIGEST),
                       "sha256": expected_claim_sha},
             "predecessor_failure_consumed_claim_binding_ne")
    claim_raw = _read_bytes(PREDECESSOR_CONSUMED_CLAIM_PATH)
    _require(claim_raw == PREDECESSOR_AUTHORIZATION_DIGEST.encode("ascii")
             and _sha(claim_raw) == expected_claim_sha,
             "predecessor_failure_consumed_claim_bytes_ne")
    _require(not os.path.lexists(GLOBAL_RESOURCE_EPOCH_CLAIM_PATH),
             "predecessor_failure_exact_lease_not_released")
    return terminal


def _validate_user_go(go, manifest, hold, auth, authority_files):
    """Validate the independent API-user GO record without introducing GO<->AUTH self-reference.

    GO binds only already-reviewed inputs and scope.  AUTH then binds the physical GO file and all four
    earlier handoff rows before computing its own digest.  GO deliberately contains neither its own file
    SHA nor an AUTH digest.
    """
    _require(isinstance(go, dict) and frozenset(go) == _USER_GO_KEYS, "user_go_keys_ne")
    _require(go["schema"] == USER_GO_SCHEMA and go["status"] == USER_GO_STATUS
             and go["decision"] == USER_GO_DECISION and go["action"] == USER_GO_ACTION,
             "user_go_identity_ne_issued_go")
    _require(go["scope"] == _USER_GO_SCOPE, "user_go_scope_ne_exact_smoke_only")
    bindings = go["bindings"]
    _require(isinstance(bindings, dict) and frozenset(bindings) == _USER_GO_BINDING_KEYS,
             "user_go_binding_keys_ne")
    import json
    manifest_raw = json.dumps(manifest, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                              allow_nan=False).encode("utf-8") + b"\n"
    expected_manifest = {
        "path": AUTHORITY_DEPLOYMENT_ROOT + "/" + MANIFEST_RELPATH,
        "relpath": MANIFEST_RELPATH,
        "size": len(manifest_raw), "sha256": _sha(manifest_raw),
        "payload_digest": contract.digest(manifest),
    }
    expected_bindings = {
        "smoke_manifest": expected_manifest,
        "manifest_hold": authority_files["manifest_hold"],
        "stage2_control_root": auth["stage2_control_root"],
        "stage2_native_root": auth["stage2_native_root"],
        "authorized_smoke_root": auth["authorized_smoke_root"],
        "consumed_ledger_path": auth["consumed_ledger_path"],
        "predecessor_failure_terminal": authority_files["predecessor_failure_terminal"],
    }
    _require(bindings == expected_bindings, "user_go_bindings_ne_reviewed_inputs")
    unsigned = {key: value for key, value in go.items() if key != "go_digest"}
    _require(_is_sha(go["go_digest"]) and go["go_digest"] == contract.digest(unsigned),
             "user_go_digest_ne_recomputed")
    _require(auth["smoke_manifest_sha256"] == expected_manifest["sha256"]
             and auth["smoke_manifest_payload_digest"] == expected_manifest["payload_digest"],
             "auth_manifest_binding_ne_user_go")
    _require(auth["manifest_hold_sha256"] == authority_files["manifest_hold"]["sha256"]
             and auth["manifest_hold_digest"] == hold.get("hold_digest"),
             "auth_hold_binding_ne_user_go")
    terminal_row = authority_files["predecessor_failure_terminal"]
    _require(auth["predecessor_authorization_digest"] == PREDECESSOR_AUTHORIZATION_DIGEST
             and auth["predecessor_failure_terminal_sha256"] == terminal_row["sha256"]
             and auth["predecessor_failure_terminal_digest"] == terminal_row["payload_digest"],
             "auth_predecessor_binding_ne_user_go")
    return go


def _validate_hold_code_closure(hold):
    rows = hold.get("code_closure")
    _require(isinstance(rows, list) and rows, "authority_hold_code_closure_empty")
    relpaths = []
    for row in rows:
        _require(isinstance(row, dict) and frozenset(row) == _SOURCE_ROW_KEYS,
                 "authority_hold_code_row_keys_ne")
        _simple_relpath(row.get("relpath"), "authority_hold_code")
        path = _canonical_absolute_file(row.get("path"), "authority_hold_code")
        raw = _read_bytes(path)
        _require(type(row.get("size")) is int and row["size"] == len(raw)
                 and _is_sha(row.get("sha256")) and row["sha256"] == _sha(raw),
                 "authority_hold_code_row_bytes_ne:%s" % row.get("role"))
        relpaths.append(row["relpath"])
    _require(len(relpaths) == len(set(relpaths)), "authority_hold_code_relpath_duplicate")
    _require(hold.get("code_closure_digest") == contract.digest(rows),
             "authority_hold_code_closure_digest_ne")
    return rows


def validate_authority_handoff(authority_files, manifest, auth):
    """Preclaim re-read of every reviewed authority artifact plus fresh physical source/CUDA JIT.

    The pre-auth HOLD remains an exact DENY record.  A later AUTH does not edit it; instead, the AUTH binds
    its physical bytes together with the FILLED source package, both JIT receipts and the execution manifest.
    """
    _require(isinstance(authority_files, dict)
             and frozenset(authority_files) == _AUTHORITY_HANDOFF_KEYS,
             "authority_handoff_file_set_ne")
    for name in sorted(_AUTHORITY_HANDOFF_KEYS):
        _validate_authority_handoff_locator(authority_files[name], name)
    values = {name: _read_authority_handoff_file(authority_files[name], name)
              for name in sorted(_AUTHORITY_HANDOFF_KEYS)}
    package = values["filled_source_package"]
    source_jit = values["source_jit_receipt"]
    stable_jit = values["toolchain_jit_receipt"]
    hold = values["manifest_hold"]
    user_go = values["user_go"]
    predecessor_failure = values["predecessor_failure_terminal"]
    _validate_predecessor_failure_terminal(
        predecessor_failure, authority_files["predecessor_failure_terminal"])

    try:
        import wp2_m3_smoke_source_package_v0_1 as source_package
        import wp2_m3_smoke_manifest_hold_v0_1 as hold_mod
        import wp2_m3_stable_cuda_jit_v0_1 as stable_cuda
        _require(source_package.validate_source_package_structure(package)
                 == source_package.SOURCE_PACKAGE_FILLED, "authority_source_package_not_filled")
        closure = hold_mod.validate_source_jit_receipt(package, source_jit)
        stable_cuda.validate_stable_cuda_jit_receipt(stable_jit)
        # A persisted receipt is not a live proof.  Both complete physical JITs are repeated immediately
        # before the one-shot claim and must reproduce the exact reviewed receipts.
        _require(source_package.verify_source_package_physical_jit(package) == source_jit,
                 "authority_source_physical_jit_ne_reviewed_receipt")
        _require(stable_cuda.validate_stable_cuda_physical_jit() == stable_jit,
                 "authority_toolchain_physical_jit_ne_reviewed_receipt")
        hold_mod.validate_deny_hold(hold, package, source_jit, stable_jit, manifest,
                                    rehash_code=True)
    except SmokeRunnerError:
        raise
    except Exception as exc:                                            # noqa: BLE001
        raise SmokeRunnerError("authority_handoff_validator_failed:%s" % exc) from exc

    for name, digest_key in (("filled_source_package", "package_digest"),
                             ("source_jit_receipt", "receipt_digest"),
                             ("toolchain_jit_receipt", "receipt_digest"),
                             ("manifest_hold", "hold_digest"),
                             ("user_go", "go_digest"),
                             ("predecessor_failure_terminal", "terminal_digest")):
        _require(authority_files[name]["payload_digest"] == values[name].get(digest_key),
                 "authority_handoff_payload_digest_ne:%s" % name)
    _require(hold.get("hold_digest") == contract.digest(
        {k: v for k, v in hold.items() if k != "hold_digest"}), "authority_hold_digest_ne")
    _require(hold.get("decision") == "DENY"
             and (hold.get("execution_authority") or {}).get("auth_minted") is False
             and (hold.get("execution_authority") or {}).get("gromacs_execution_allowed") is False,
             "authority_hold_not_exact_pre_auth_deny")
    hold_manifest = hold.get("manifest") or {}
    _require(hold_manifest.get("sha256") == auth["smoke_manifest_sha256"]
             and hold_manifest.get("payload_digest") == contract.digest(manifest),
             "authority_hold_manifest_binding_ne")
    source_binding = hold.get("source_binding") or {}
    _require(source_binding.get("filled_package_digest") == package.get("package_digest")
             and source_binding.get("physical_jit_receipt_digest") == source_jit.get("receipt_digest")
             and source_binding.get("source_closure_digest") == closure.get("closure_digest")
             and source_binding.get("seed_preregistration_digest")
             == package.get("seed_preregistration_digest"), "authority_hold_source_digest_ne")
    for hold_key, auth_key in (("filled_package_file", "filled_source_package"),
                               ("physical_jit_receipt_file", "source_jit_receipt")):
        _require(source_binding.get(hold_key) == authority_files[auth_key],
                 "authority_hold_source_file_ne_auth:%s" % hold_key)
    _require(hold.get("toolchain_binding") == manifest.get("gmx_toolchain")
             and hold.get("toolchain_binding_digest") == contract.digest(manifest.get("gmx_toolchain")),
             "authority_hold_toolchain_binding_ne_manifest")
    _require((hold.get("toolchain_physical_jit") or {}).get("receipt_file")
             == authority_files["toolchain_jit_receipt"],
             "authority_hold_toolchain_jit_file_ne_auth")
    _require(hold.get("predecessor_binding") == {
        "authorization_digest": PREDECESSOR_AUTHORIZATION_DIGEST,
        "failure_terminal_file": authority_files["predecessor_failure_terminal"],
        "replacement_generation": 2,
    }, "authority_hold_predecessor_binding_ne_auth")
    _validate_hold_code_closure(hold)

    expected_final = {"authorized_smoke_root": auth["authorized_smoke_root"],
                      "consumed_ledger_path": auth["consumed_ledger_path"],
                      "scratch_path": manifest["preflight"]["scratch_path"],
                      "data_path": manifest["preflight"]["data_path"],
                      "node_binding": manifest["launch_context"]["node_binding"],
                      "capacity": manifest["launch_context"]["capacity"],
                      "fresh_roots": manifest["launch_context"]["fresh_roots"]}
    _require(hold.get("final_bindings") == expected_final, "authority_hold_final_bindings_ne")
    manifest_source = validate_source_package_binding(
        manifest.get("source_package_binding"), manifest.get("source_closure_digest"))
    _require(manifest_source["filled_package_digest"] == package["package_digest"]
             and manifest_source["filled_package_file_sha256"]
             == authority_files["filled_source_package"]["sha256"]
             and manifest_source["physical_jit_receipt_digest"] == source_jit["receipt_digest"]
             and manifest_source["physical_jit_receipt_file_sha256"]
             == authority_files["source_jit_receipt"]["sha256"]
             and manifest_source["seed_preregistration_digest"]
             == package["seed_preregistration_digest"]
             and manifest_source["source_closure_digest"] == closure["closure_digest"],
             "authority_manifest_source_binding_ne_files")
    toolchain_binding = validate_toolchain_jit_binding(manifest.get("toolchain_jit_binding"), stable_jit)
    _require(toolchain_binding["receipt_file_sha256"]
             == authority_files["toolchain_jit_receipt"]["sha256"],
             "authority_manifest_toolchain_jit_file_sha_ne")
    try:
        expected_toolchain = stable_cuda.toolchain_binding_from_receipt(stable_jit)
    except Exception as exc:                                            # noqa: BLE001
        raise SmokeRunnerError("authority_toolchain_binding_extract_failed:%s" % exc) from exc
    _require(expected_toolchain == manifest.get("gmx_toolchain"),
             "authority_toolchain_jit_ne_manifest_toolchain")
    _require(stable_jit.get("node") == {
        "hostname": manifest["launch_context"]["node_binding"]["hostname"],
        "boot_id": manifest["launch_context"]["node_binding"]["boot_id"]},
        "authority_toolchain_jit_node_ne_manifest")
    _validate_user_go(user_go, manifest, hold, auth, authority_files)
    return {"filled_source_package_digest": package["package_digest"],
            "source_jit_receipt_digest": source_jit["receipt_digest"],
            "source_closure_digest": closure["closure_digest"],
            "toolchain_jit_receipt_digest": stable_jit["receipt_digest"],
            "manifest_hold_digest": hold["hold_digest"], "user_go_digest": user_go["go_digest"],
            "predecessor_failure_terminal_digest": predecessor_failure["terminal_digest"]}


def bind_source_closure_to_stage2(rows, auth, activation, candidate_receipt):
    """Cross-bind the smoke closure's force field row to the activated Stage-2 bytes and receipts."""
    for key in ("attempt_id", "control_root", "native_itp_root", "registry_json_sha256",
                "source_closure_digest"):
        _require(candidate_receipt.get(key) == activation.get(key),
                 "stage2_candidate_ne_activation:%s" % key)
    _require(activation.get("control_root") == auth["stage2_control_root"],
             "stage2_activation_control_root_ne_auth")
    _require(activation.get("native_itp_root") == auth["stage2_native_root"],
             "stage2_activation_native_root_ne_auth")
    expected_ff = os.path.join(auth["stage2_control_root"], "source", "martini3",
                               "martini_v3.0.0.itp")
    ff_rows = [r for r in rows if r["role"] == "force_field"]
    _require(len(ff_rows) == 1, "smoke_force_field_row_ne_exactly_one")
    _require(ff_rows[0]["path"] == expected_ff, "smoke_force_field_path_ne_stage2")
    raw = _read_bytes(expected_ff)
    _require(ff_rows[0]["size"] == len(raw) and ff_rows[0]["sha256"] == _sha(raw),
             "smoke_force_field_row_ne_stage2_bytes")
    _require(activation.get("source_root") == os.path.join(auth["stage2_control_root"], "source"),
             "stage2_source_root_ne_control_source")
    return raw


def validate_stage2_activation(preflight, auth):
    """Bind the final external activation point, not merely the placed candidate receipt."""
    _require(isinstance(preflight, dict) and frozenset(preflight) == _PREFLIGHT_KEYS,
             "smoke_preflight_keys_ne")
    path = _canonical_absolute_file(preflight["stage2_activation_receipt_path"],
                                    "stage2_activation_receipt")
    raw = _read_bytes(path)
    _require(type(preflight["stage2_activation_receipt_size"]) is int
             and len(raw) == preflight["stage2_activation_receipt_size"],
             "stage2_activation_receipt_size_ne")
    _require(_is_sha(preflight["stage2_activation_receipt_sha256"])
             and _sha(raw) == preflight["stage2_activation_receipt_sha256"],
             "stage2_activation_receipt_sha_ne")
    try:
        import json
        receipt = json.loads(raw.decode("utf-8"))
    except Exception as exc:                                           # noqa: BLE001
        raise SmokeRunnerError("stage2_activation_receipt_unreadable:%s" % exc) from exc
    _require(receipt.get("status") == "EXACT38_ASSET_BUILD_PASS" and receipt.get("e2e") == "PASS",
             "stage2_activation_not_pass")
    _require(receipt.get("attempt_id") == preflight["stage2_attempt_id"], "stage2_attempt_id_ne_preflight")
    _require(receipt.get("control_root") == auth["stage2_control_root"], "stage2_control_root_ne_activation")
    # The native root is carried by the immutable activation payload/locator.  Accept either explicit key
    # used by a later receipt revision, or prove it through the sibling path in the AUTH and marker below.
    if "native_itp_root" in receipt:
        _require(receipt["native_itp_root"] == auth["stage2_native_root"],
                 "stage2_native_root_ne_activation")
    _require(receipt.get("outer_receipt_path") == path, "stage2_activation_path_ne_receipt")
    for root in (auth["stage2_control_root"], auth["stage2_native_root"]):
        _canonical_absolute_path(root, "stage2_root")
        marker, _ = _read_json(os.path.join(root, "attempt_id.json"))
        _require(marker.get("attempt_id") == preflight["stage2_attempt_id"],
                 "stage2_root_attempt_ne_activation:%s" % root)
    return receipt


def validate_fresh_smoke_root(path):
    """The one-shot output root must be absent, canonical through its existing parent, and non-symlink."""
    _require(isinstance(path, str) and path.startswith("/") and path == os.path.normpath(path),
             "smoke_root_not_absolute_canonical")
    _require(not os.path.lexists(path), "smoke_root_not_fresh")
    parent = os.path.dirname(path)
    _require(os.path.isdir(parent) and not os.path.islink(parent) and os.path.realpath(parent) == parent,
             "smoke_root_parent_not_canonical_directory")
    _require(os.path.realpath(path) == path, "smoke_root_resolves_through_symlink")
    return True


def _read_vcpu_quota():
    try:
        text = _read_bytes("/sys/fs/cgroup/cpu.max").decode("ascii").strip().split()
        _require(len(text) == 2 and text[0] != "max", "live_vcpu_quota_unbounded")
        quota, period = int(text[0]), int(text[1])
        _require(quota > 0 and period > 0 and quota % period == 0, "live_vcpu_quota_nonintegral")
        return quota // period
    except (OSError, ValueError, UnicodeDecodeError) as exc:
        raise SmokeRunnerError("live_vcpu_quota_unreadable:%s" % exc) from exc


NVIDIA_SMI_PATH = "/usr/bin/nvidia-smi"
NVIDIA_SMI_SIZE = 1230464
NVIDIA_SMI_SHA256 = "04f6e6b794d2424067903522f856e6c9ae7fa65e087ed77d08dd5a6a27abcf33"


def _nvidia_smi_lstat():
    return os.lstat(NVIDIA_SMI_PATH)


def _validate_nvidia_smi_physical():
    """Re-hash the fixed system probe immediately before each use; PATH has no authority."""
    try:
        info = _nvidia_smi_lstat()
    except OSError as exc:
        raise SmokeRunnerError("nvidia_smi_lstat_failed:%s" % exc) from exc
    _require(stat.S_ISREG(info.st_mode) and not stat.S_ISLNK(info.st_mode),
             "nvidia_smi_not_regular_nonsymlink")
    _require(stat.S_IMODE(info.st_mode) == 0o755, "nvidia_smi_mode_ne_0755")
    _require(info.st_size == NVIDIA_SMI_SIZE, "nvidia_smi_size_ne_bound")
    _require(_sha(_read_bytes(NVIDIA_SMI_PATH)) == NVIDIA_SMI_SHA256,
             "nvidia_smi_sha_ne_bound")
    return NVIDIA_SMI_PATH


def _fixed_live_node_observer(data_path, smoke_root, opposite_epoch_claim_path):
    """Read live node/freshness/occupancy facts; this performs no GROMACS work and creates nothing.

    ``active_opposite_epoch`` is observed, never hard-coded: either the fixed global epoch claim exists or
    NVIDIA reports an already-running compute process.  A supposedly fresh node with live GPU work cannot
    consume the smoke authorization.
    """
    nvidia_smi = _validate_nvidia_smi_physical()
    proc = subprocess.run([nvidia_smi, "--query-gpu=uuid", "--format=csv,noheader"],
                          check=False, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    _require(proc.returncode == 0, "live_gpu_uuid_probe_failed:%d" % proc.returncode)
    try:
        uuids = [x.strip() for x in proc.stdout.decode("utf-8").splitlines() if x.strip()]
    except UnicodeDecodeError as exc:
        raise SmokeRunnerError("live_gpu_uuid_probe_not_utf8") from exc
    nvidia_smi = _validate_nvidia_smi_physical()
    compute = subprocess.run([nvidia_smi, "--query-compute-apps=gpu_uuid,pid,process_name",
                              "--format=csv,noheader,nounits"], check=False,
                             stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    _require(compute.returncode == 0, "live_gpu_compute_probe_failed:%d" % compute.returncode)
    try:
        compute_rows = [x.strip() for x in compute.stdout.decode("utf-8").splitlines() if x.strip()]
    except UnicodeDecodeError as exc:
        raise SmokeRunnerError("live_gpu_compute_probe_not_utf8") from exc
    return {"hostname": socket.gethostname(),
            "boot_id": _read_bytes("/proc/sys/kernel/random/boot_id").decode("ascii").strip(),
            "gpu_uuids": uuids, "vcpu_quota": _read_vcpu_quota(),
            "data_disk_st_dev": os.stat(data_path).st_dev, "system_disk_st_dev": os.stat("/").st_dev,
            "roots_fresh": not os.path.lexists(smoke_root),
            "active_opposite_epoch": bool(os.path.lexists(opposite_epoch_claim_path) or compute_rows)}


def validate_live_node_binding(expected, data_path, smoke_root, observer=None):
    _delegate(gate.validate_node_binding, expected)
    _canonical_absolute_path(data_path, "data_capacity_path")
    observed = (observer or _fixed_live_node_observer)(data_path, smoke_root,
                                                       GLOBAL_RESOURCE_EPOCH_CLAIM_PATH)
    _require(observed == expected, "live_node_binding_ne_manifest")
    _delegate(gate.validate_node_binding, observed)
    return dict(observed)


def _physical_capacity_observation(capacity, scratch_path, data_path, *, enforce):
    for path, label in ((scratch_path, "scratch"), (data_path, "data")):
        _canonical_absolute_path(path, "%s_capacity_path" % label)
    _require(isinstance(capacity, dict) and frozenset(capacity) == _CAPACITY_KEYS, "capacity_keys_ne")
    _require(capacity.get("scratch_bytes_required") == SMOKE_SCRATCH_BYTES_REQUIRED,
             "scratch_capacity_required_ne_fixed_policy")
    _require(capacity.get("data_bytes_required") == SMOKE_DATA_BYTES_REQUIRED,
             "data_capacity_required_ne_fixed_policy")
    scratch_stat = os.stat(scratch_path)
    data_stat = os.stat(data_path)
    scratch_vfs = os.statvfs(scratch_path)
    data_vfs = os.statvfs(data_path)
    scratch_free = scratch_vfs.f_bavail * scratch_vfs.f_frsize
    data_free = data_vfs.f_bavail * data_vfs.f_frsize
    observed = dict(capacity)
    observed["scratch_bytes_free"] = scratch_free
    observed["data_bytes_free"] = data_free
    # Free space is intentionally a JIT observation (it is not expected to equal an earlier capture).
    # Only the predeclared required-byte thresholds carry authority.
    individual_ok = (scratch_free >= SMOKE_SCRATCH_BYTES_REQUIRED
                     and data_free >= SMOKE_DATA_BYTES_REQUIRED)
    same_device = scratch_stat.st_dev == data_stat.st_dev
    combined_required = SMOKE_SCRATCH_BYTES_REQUIRED + SMOKE_DATA_BYTES_REQUIRED
    shared_free = min(scratch_free, data_free) if same_device else None
    combined_ok = not same_device or shared_free >= combined_required
    if enforce:
        validate_capacity(observed)
        if same_device:
            _require(shared_free >= combined_required, "shared_device_combined_capacity_short")
    summary = {
        "schema": CAPACITY_POLICY_SCHEMA,
        "scratch_path": scratch_path, "data_path": data_path,
        "scratch_st_dev": scratch_stat.st_dev, "data_st_dev": data_stat.st_dev,
        "same_device": same_device,
        "enforcement": "SHARED_DEVICE_SUM" if same_device else "DISTINCT_DEVICE_INDIVIDUAL",
        "scratch_bytes_free": scratch_free, "data_bytes_free": data_free,
        "scratch_bytes_required": SMOKE_SCRATCH_BYTES_REQUIRED,
        "data_bytes_required": SMOKE_DATA_BYTES_REQUIRED,
        "scratch_headroom": scratch_free - SMOKE_SCRATCH_BYTES_REQUIRED,
        "data_headroom": data_free - SMOKE_DATA_BYTES_REQUIRED,
        "combined_bytes_required": combined_required,
        "shared_device_bytes_free": shared_free,
        "shared_device_headroom": (shared_free - combined_required) if same_device else None,
        "policy_satisfied": individual_ok and combined_ok,
    }
    summary["capacity_observation_digest"] = contract.digest(summary)
    return observed, summary


def validate_physical_capacity(capacity, scratch_path, data_path):
    """Derive free bytes from the mounts and enforce one combined budget when they are the same device."""
    return _physical_capacity_observation(capacity, scratch_path, data_path, enforce=True)


def _metadata_tree_census(root):
    """Return a deterministic, metadata-only census; symlinks and special nodes are never tolerated."""
    _canonical_absolute_path(root, "post_run_footprint_root")
    _require(os.path.isdir(root) and not os.path.islink(root), "post_run_footprint_root_not_directory")
    files, directories = [], []
    for current, dirnames, filenames in os.walk(root, topdown=True, followlinks=False):
        dirnames.sort(); filenames.sort()
        rel_current = os.path.relpath(current, root)
        if rel_current != ".":
            directories.append(rel_current)
        for name in list(dirnames):
            path = os.path.join(current, name)
            mode = os.lstat(path).st_mode
            _require(stat.S_ISDIR(mode) and not stat.S_ISLNK(mode),
                     "post_run_footprint_non_directory:%s" % os.path.relpath(path, root))
        for name in filenames:
            path = os.path.join(current, name)
            relpath = os.path.relpath(path, root)
            info = os.lstat(path)
            _require(stat.S_ISREG(info.st_mode), "post_run_footprint_non_regular:%s" % relpath)
            files.append({"relpath": relpath, "size": info.st_size})
    return directories, files


def observe_post_run_footprint(smoke_root, bundles, scratch_path, data_path, capacity):
    """Seal the post-MD/pre-Tier-2 tree census and a fresh capacity observation into the smoke receipt."""
    _require(isinstance(bundles, list) and bundles, "post_run_footprint_bundles_invalid")
    directories, files = _metadata_tree_census(smoke_root)
    run_ids = [b.get("run_id") for b in bundles]
    _require(len(run_ids) == len(set(run_ids)) and all(isinstance(x, str) and x for x in run_ids),
             "post_run_footprint_run_ids_invalid")
    root_children = sorted(name for name in os.listdir(smoke_root))
    _require(root_children == sorted(run_ids), "post_run_footprint_root_children_ne_runs")
    run_rows = {}
    for rid in run_ids:
        prefix = rid + os.sep
        selected = [row for row in files if row["relpath"].startswith(prefix)]
        run_rows[rid] = {"regular_file_count": len(selected),
                         "bytes": sum(row["size"] for row in selected)}
    _observed, capacity_summary = _physical_capacity_observation(
        capacity, scratch_path, data_path, enforce=False)
    receipt = {
        "schema": POST_RUN_FOOTPRINT_SCHEMA,
        "phase": "AFTER_SMOKE_BEFORE_TIER2",
        "smoke_root": smoke_root,
        "regular_file_count": len(files), "directory_count": len(directories),
        "bytes": sum(row["size"] for row in files),
        "run_rows": run_rows,
        "tree_layout_digest": contract.digest({"directories": directories, "files": files}),
        "capacity": capacity_summary,
    }
    receipt["footprint_digest"] = contract.digest(receipt)
    return receipt


def load_bound_stage2_registry(stage2_control_root):
    """Read the activated registry and bind its physical bytes to Stage-2's candidate receipt.

    Stage-2 already performed the all-38 ITP/registry/public-coordinator closure.  Smoke/prep therefore do
    not repeat that build-time proof; they re-hash the immutable registry that they actually consume and
    require the digest recorded by the placed Stage-2 receipt.
    """
    _require(isinstance(stage2_control_root, str) and stage2_control_root.startswith("/"),
             "stage2_control_root_not_absolute")
    receipt, _ = _read_json(os.path.join(stage2_control_root, "outer_candidate_receipt.json"))
    expected = receipt.get("registry_json_sha256") if isinstance(receipt, dict) else None
    _require(isinstance(expected, str) and len(expected) == 64
             and all(c in "0123456789abcdef" for c in expected), "stage2_registry_sha_invalid")
    registry, actual = _read_json(os.path.join(stage2_control_root, "registry.json"))
    _require(actual == expected, "stage2_registry_sha_ne_outer_receipt")
    _require(isinstance(registry, dict) and registry, "stage2_registry_invalid")
    return registry, actual, receipt


def claim_authorization(auth):
    """The GLOBAL `max_execution = 1`: an O_EXCL claim keyed on the AUTHORIZATION DIGEST in the AUTH-declared
    permanent consumed ledger. Changing the smoke root does NOT get a second execution, because the claim is
    not stored under the root the caller picked."""
    ledger = auth["consumed_ledger_path"]
    _require(isinstance(ledger, str) and ledger.startswith("/"), "consumed_ledger_path_not_absolute")
    _require(os.path.isdir(os.path.dirname(ledger)) or os.path.isdir(ledger), "consumed_ledger_parent_missing")
    if not os.path.isdir(ledger):
        os.makedirs(ledger, 0o700, exist_ok=True)
    path = os.path.join(ledger, "%s.consumed" % auth["authorization_digest"])
    try:
        fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o444)
    except FileExistsError as exc:
        raise SmokeRunnerError("smoke_authorization_already_consumed:%s" % auth["authorization_digest"]) from exc
    expected = auth["authorization_digest"].encode("utf-8")
    try:
        offset = 0
        while offset < len(expected):
            written = os.write(fd, expected[offset:])
            _require(written > 0, "smoke_authorization_claim_short_write")
            offset += written
        os.fsync(fd)
    finally:
        os.close(fd)
    _require(_read_bytes(path) == expected, "smoke_authorization_claim_readback_ne")
    parent_fd = os.open(ledger, os.O_RDONLY)
    try:
        os.fsync(parent_fd)
    finally:
        os.close(parent_fd)
    return path


RESOURCE_LEASE_SCHEMA = "adapted-m3-global-resource-epoch-lease-v0.1"


def acquire_global_resource_lease(auth, live_node):
    """Atomically close the observe->dispatch race at the single fixed global GPU epoch locator.

    This is a one-owner lease, not a scheduler.  A failure after AUTH consumption deliberately leaves it in
    place for bounded recovery; only the public success path may release the exact lease after its terminal
    Tier-2 package has been fsync-persisted.
    """
    import json
    _require(isinstance(auth, dict) and _is_sha(auth.get("authorization_digest")),
             "resource_lease_auth_digest_invalid")
    _require(isinstance(live_node, dict), "resource_lease_live_node_invalid")
    body = {"schema": RESOURCE_LEASE_SCHEMA,
            "authorization_digest": auth["authorization_digest"],
            "hostname": live_node.get("hostname"), "boot_id": live_node.get("boot_id"),
            "owner_pid": os.getpid()}
    _require(all(isinstance(body[k], str) and body[k] for k in ("hostname", "boot_id")),
             "resource_lease_node_identity_invalid")
    raw = json.dumps(body, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                     allow_nan=False).encode("utf-8")
    path = GLOBAL_RESOURCE_EPOCH_CLAIM_PATH
    parent = os.path.dirname(path)
    _require(os.path.isdir(parent) and not os.path.islink(parent) and os.path.realpath(parent) == parent,
             "resource_lease_parent_not_canonical_directory")
    try:
        fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o444)
    except FileExistsError as exc:
        raise SmokeRunnerError("global_resource_epoch_already_claimed") from exc
    try:
        offset = 0
        while offset < len(raw):
            written = os.write(fd, raw[offset:])
            _require(written > 0, "resource_lease_short_write")
            offset += written
        os.fsync(fd)
    finally:
        os.close(fd)
    _require(_read_bytes(path) == raw, "resource_lease_readback_ne")
    return {"path": path, "body": body, "sha256": _sha(raw)}


def release_global_resource_lease(lease, authorization_digest):
    """Release only the exact lease owned by this completed AUTH; any mismatch is retained fail-closed."""
    import json
    _require(isinstance(lease, dict) and set(lease) == {"path", "body", "sha256"},
             "resource_lease_record_invalid")
    _require(lease["path"] == GLOBAL_RESOURCE_EPOCH_CLAIM_PATH,
             "resource_lease_path_ne_global_constant")
    _require(lease["body"].get("authorization_digest") == authorization_digest,
             "resource_lease_auth_ne_completion")
    expected = json.dumps(lease["body"], sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                          allow_nan=False).encode("utf-8")
    _require(_sha(expected) == lease["sha256"] and _read_bytes(lease["path"]) == expected,
             "resource_lease_bytes_ne_owner")
    os.unlink(lease["path"])
    _require(not os.path.lexists(lease["path"]), "resource_lease_release_failed")
    parent_fd = os.open(os.path.dirname(lease["path"]), os.O_RDONLY)
    try:
        os.fsync(parent_fd)
    finally:
        os.close(parent_fd)
    return True


def _claim_and_materialize_pre_dispatch(auth, live_node, bundles):
    """Take both claims, releasing only this lease if no stage could yet have dispatched."""
    lease = acquire_global_resource_lease(auth, live_node)
    try:
        claim = claim_authorization(auth)
        _materialize_smoke_work_roots(auth["authorized_smoke_root"], bundles)
    except Exception:
        # The authorization claim/root evidence is permanent even on a pre-dispatch failure: max_execution
        # remains one and there is no retry.  Only the exact global resource lease is safe to release here.
        release_global_resource_lease(lease, auth["authorization_digest"])
        raise
    return lease, claim


def assert_cwd_containment(bundles, authorized_smoke_root):
    """Every stage cwd must live under `<authorized_smoke_root>/<SEQ>_smoke/` -- a cwd pointing at a formal
    identity directory STOPs even though the run_id/arm are already in the smoke namespace."""
    root = os.path.abspath(authorized_smoke_root).rstrip("/")
    for bun in bundles:
        rid = smoke_run_id(bun["sequence"])
        allowed = "%s/%s" % (root, rid)
        for stage in bun["stages"]:
            cwd = os.path.abspath(stage["cwd"]).rstrip("/")
            _require(cwd == allowed or cwd.startswith(allowed + "/"),
                     "stage_cwd_outside_authorized_smoke_root:%s:%s" % (stage["name"], stage["cwd"]))
    return True


_PLAN_KEYS = frozenset({"tpr_relpath", "xtc_relpath", "edr_relpath", "log_relpath",
                        "tpr_dump_argv", "xtc_check_argv", "evidence_env"})
_TRANSCRIPT_KEYS = frozenset({"argv", "rc", "stdout_text", "stdout_sha256", "stderr_sha256",
                              "raw_stdout_text", "raw_stdout_sha256", "raw_stderr_text",
                              "source_relpath", "source_size", "source_sha256"})
TIER2_ENERGY_PLAN_SCHEMA = "adapted-m3-tier2-energy-evidence-plan-v0.1"
TIER2_MENU_PARSER = "gmx-energy-index-term-menu-v0.1"
TIER2_XVG_CANONICALIZER = "xvg-legend-order-plus-time-column-v0.1"
TIER2_REFERENCE_STAGES = ("monomer_em", "full_em", "nvt", "npt")
TIER2_REFERENCE_ROLES = ("edr", "tpr", "gro", "log")
TIER2_FROZEN_SELECTED_TERMS = {
    "monomer_em": ("Potential",),
    "full_em": ("Potential",),
    "nvt": ("Potential", "Temperature"),
    "npt": ("Potential", "Temperature", "Pressure"),
}
_TIER2_PLAN_KEYS = frozenset({"schema", "menu_parser", "canonicalizer", "canonical_identity",
                              "runs", "plan_digest"})
_TIER2_RUN_KEYS = frozenset({"stages"})
_TIER2_STAGE_KEYS = frozenset({"artifact_relpaths", "menu_argv", "menu_stdin", "selected_terms",
                               "extract_argv", "xvg_relpath", "evidence_env"})


def validate_output_plan(plan, gmx_realpath):
    """The manifest may only declare PRE-RUN facts: artefact relpaths (output roles) and the exact commands
    that will later produce the evidence. Any post-run digest or dump text here is a temporal violation."""
    _require(isinstance(plan, dict) and frozenset(plan) == _PLAN_KEYS, "output_plan_keys_ne")
    _require(isinstance(gmx_realpath, str) and gmx_realpath.startswith("/"), "gmx_realpath_not_absolute")
    for key in ("tpr_relpath", "xtc_relpath", "edr_relpath", "log_relpath"):
        rel = plan[key]
        _require(isinstance(rel, str) and rel and not rel.startswith("/") and ".." not in rel.split("/"),
                 "output_plan_relpath_invalid:%s" % key)
    _delegate(contract.assert_env_clean, plan["evidence_env"])
    for key, head, flag, rel_key in (("tpr_dump_argv", "dump", "-s", "tpr_relpath"),
                                     ("xtc_check_argv", "check", "-f", "xtc_relpath")):
        argv = plan[key]
        _delegate(contract.assert_argv_clean, argv)
        # ROLE-SPECIFIC: the TPR evidence must come from `gmx dump -s <tpr>` and the XTC from
        # `gmx check -f <xtc>` -- an arbitrary well-formed command is not evidence for this role.
        _require(argv == [gmx_realpath, head, flag, plan[rel_key]],
                 "output_plan_argv_not_bound_gmx_role_command:%s" % key)
    return plan


def validate_tier2_energy_plan(plan, bundles, gmx_realpath):
    """Validate the pre-frozen term-name/order rule without inventing numeric menu indices.

    No M3 EDR exists before smoke, so numeric indices cannot honestly be an AUTH input.  The manifest freezes
    only the ordered term names plus parser/canonicalizer rules.  Runtime parses the raw real menu, requires
    each selected name exactly once and in the declared order, then derives numeric stdin mechanically.
    """
    _require(isinstance(plan, dict) and frozenset(plan) == _TIER2_PLAN_KEYS,
             "tier2_energy_plan_keys_ne")
    _require(plan["schema"] == TIER2_ENERGY_PLAN_SCHEMA, "tier2_energy_plan_schema_ne")
    _require(plan["menu_parser"] == TIER2_MENU_PARSER, "tier2_menu_parser_ne")
    _require(plan["canonicalizer"] == TIER2_XVG_CANONICALIZER, "tier2_xvg_canonicalizer_ne")
    run_ids = [b.get("run_id") for b in bundles]
    _require(run_ids == [smoke_run_id(s) for s in contract.SMOKE_SEQUENCES],
             "tier2_energy_bundle_run_order_ne_smoke")
    _require(plan["canonical_identity"] == "GGG",
             "tier2_canonical_identity_ne_preregistered_GGG")
    runs = plan["runs"]
    _require(isinstance(runs, dict) and set(runs) == set(run_ids), "tier2_energy_plan_run_set_ne")
    normalized = {}
    by_id = {b["run_id"]: b for b in bundles}
    for rid in sorted(runs):
        row = runs[rid]
        _require(isinstance(row, dict) and frozenset(row) == _TIER2_RUN_KEYS,
                 "tier2_energy_plan_row_keys_ne:%s" % rid)
        stages = row["stages"]
        # JSON authority files are canonicalized with sorted mapping keys.  Mapping insertion order is
        # therefore not an authority property: validate the exact domain, then iterate the frozen tuple.
        _require(isinstance(stages, dict) and frozenset(stages) == frozenset(TIER2_REFERENCE_STAGES),
                 "tier2_reference_stage_set_ne:%s" % rid)
        bundle_stages = {s["name"]: s for s in by_id[rid]["stages"]}
        stage_outputs = {
            "monomer_em": set(bundle_stages["packing"]["expected_outputs"]),
            "full_em": set(bundle_stages["em_grompp"]["expected_outputs"])
                       | set(bundle_stages["em_mdrun"]["expected_outputs"]),
            "nvt": set(bundle_stages["nvt_grompp"]["expected_outputs"])
                   | set(bundle_stages["nvt_mdrun"]["expected_outputs"]),
            "npt": set(bundle_stages["npt_grompp"]["expected_outputs"])
                   | set(bundle_stages["npt_mdrun"]["expected_outputs"]),
        }
        all_stage_outputs = set().union(*(set(s["expected_outputs"]) for s in by_id[rid]["stages"]))
        normalized_stages, xvg_relpaths = {}, []
        for stage_name in TIER2_REFERENCE_STAGES:
            spec = stages[stage_name]
            where = "%s:%s" % (rid, stage_name)
            _require(isinstance(spec, dict) and frozenset(spec) == _TIER2_STAGE_KEYS,
                     "tier2_energy_stage_keys_ne:%s" % where)
            roles = spec["artifact_relpaths"]
            _require(isinstance(roles, dict)
                     and frozenset(roles) == frozenset(TIER2_REFERENCE_ROLES),
                     "tier2_reference_role_set_ne:%s" % where)
            for role in TIER2_REFERENCE_ROLES:
                rel = roles[role]
                _simple_relpath(rel, "tier2:%s:%s" % (where, role))
                _require(rel in stage_outputs[stage_name],
                         "tier2_reference_role_ne_stage_output:%s:%s" % (where, role))
            edr = roles["edr"]
            _delegate(contract.assert_env_clean, spec["evidence_env"])
            for key in ("menu_argv", "extract_argv"):
                argv = spec[key]
                _delegate(contract.assert_argv_clean, argv)
                _require(len(argv) >= 4 and argv[:2] == [gmx_realpath, "energy"]
                         and argv.count("-f") == 1 and argv[argv.index("-f") + 1] == edr,
                         "tier2_energy_argv_ne_bound_edr:%s:%s" % (where, key))
            _require(spec["menu_argv"] == [gmx_realpath, "energy", "-f", edr, "-o", "/dev/null"],
                     "tier2_menu_probe_argv_ne_dev_null:%s" % where)
            xvg = _simple_relpath(spec["xvg_relpath"], "tier2:%s:xvg" % where)
            _require(spec["extract_argv"].count("-o") == 1
                     and spec["extract_argv"][spec["extract_argv"].index("-o") + 1] == xvg,
                     "tier2_extract_xvg_ne_plan:%s" % where)
            xvg_relpaths.append(xvg)
            terms = spec["selected_terms"]
            _require(isinstance(terms, list) and terms, "tier2_selected_terms_unbound:%s" % where)
            _require(all(isinstance(term, str) and term and not any(c.isspace() for c in term)
                         for term in terms), "tier2_selected_term_invalid:%s" % where)
            _require(len(set(terms)) == len(terms), "tier2_selected_terms_duplicate:%s" % where)
            _require(terms == list(TIER2_FROZEN_SELECTED_TERMS[stage_name]),
                     "tier2_selected_terms_ne_frozen_roster:%s" % where)
            _require(spec["menu_stdin"] == terms[0] + "\n0\n",
                     "tier2_menu_stdin_ne_frozen_first_term:%s" % where)
            normalized_stages[stage_name] = dict(spec)
        _require(len(set(xvg_relpaths)) == len(TIER2_REFERENCE_STAGES),
                 "tier2_xvg_relpaths_not_unique:%s" % rid)
        collisions = sorted(set(xvg_relpaths) & all_stage_outputs)
        _require(not collisions, "tier2_xvg_relpath_collides_stage_output:%s:%s" %
                 (rid, ",".join(collisions)))
        normalized[rid] = {"stages": normalized_stages}
    for stage_name in TIER2_REFERENCE_STAGES:
        selected = [normalized[rid]["stages"][stage_name]["selected_terms"] for rid in sorted(normalized)]
        _require(all(terms == selected[0] for terms in selected[1:]),
                 "tier2_selected_terms_drift_between_runs:%s" % stage_name)
    expected_digest = contract.digest({"schema": plan["schema"], "menu_parser": plan["menu_parser"],
                                       "canonicalizer": plan["canonicalizer"],
                                       "canonical_identity": plan["canonical_identity"], "runs": normalized})
    _require(plan["plan_digest"] == expected_digest, "tier2_energy_plan_digest_ne")
    return plan


def validate_smoke_gmx_argv(bundles, output_plan, toolchain):
    """Bind every direct GROMACS stage and post-run producer to the physically validated executable.

    ``packing`` remains the future exact-wrapper slot and is not guessed here.  Every subsequent GROMACS
    stage is direct and must use the absolute byte-bound binary; PATH lookup (``gmx``) is refused.
    """
    tc = validate_bound_toolchain_record(toolchain)
    binary = tc["gmx_realpath"]
    _require(isinstance(bundles, list) and bundles, "smoke_bundles_empty")
    _require(isinstance(output_plan, dict), "output_plan_not_map")
    run_ids = []
    for bun in bundles:
        run_ids.append(bun.get("run_id"))
        for stage in bun.get("stages", []):
            if stage.get("name") in _REQUIRED_GMX_STAGE_NAMES:
                argv = stage.get("argv")
                _require(isinstance(argv, list) and len(argv) >= 2 and argv[0] == binary,
                         "smoke_stage_argv0_ne_bound_gmx:%s:%s" % (bun.get("run_id"), stage.get("name")))
                expected = _STAGE_SUBCOMMAND[stage["name"]]
                _require(argv[1] == expected,
                         "smoke_stage_subcommand_ne_role:%s:%s:%s" %
                         (bun.get("run_id"), stage.get("name"), expected))
    _require(set(output_plan) == set(run_ids) and len(run_ids) == len(set(run_ids)), "output_plan_run_set_ne")
    for rid in run_ids:
        validate_output_plan(output_plan[rid], binary)
    return True


def _flag_value(argv, flag, where):
    _require(argv.count(flag) == 1 and argv.index(flag) + 1 < len(argv),
             "smoke_stage_flag_ne_exactly_one:%s:%s" % (where, flag))
    value = argv[argv.index(flag) + 1]
    _require(isinstance(value, str) and value, "smoke_stage_flag_value_invalid:%s:%s" % (where, flag))
    return value


def _simple_relpath(value, where):
    _require(isinstance(value, str) and value and not value.startswith("/") and "\\" not in value
             and ".." not in value.split("/") and "//" not in value,
             "smoke_stage_path_not_simple_relative:%s:%r" % (where, value))
    return value


def _parse_mdp(raw, where):
    """Parse a physically SHA-bound MDP without silently accepting duplicate controls."""
    try:
        text = bytes(raw).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise SmokeRunnerError("smoke_mdp_not_utf8:%s" % where) from exc
    values = {}
    for line in text.splitlines():
        body = line.split(";", 1)[0].strip()
        if not body:
            continue
        _require("=" in body, "smoke_mdp_line_without_equals:%s" % where)
        key, value = (x.strip().lower() for x in body.split("=", 1))
        _require(key and value, "smoke_mdp_empty_key_or_value:%s" % where)
        _require(key not in values, "smoke_mdp_duplicate_key:%s:%s" % (where, key))
        values[key] = value
    return values


def validate_smoke_production_mdp(raw, where):
    """Pre-claim semantic floor for the exact 10-ns/20-ps technical trajectory.

    The full MDP bytes are still frozen by the source closure.  These few fields are independently parsed so
    a perfectly re-sealed but wrong-duration or wrong-cadence MDP cannot consume the one-shot AUTH.
    """
    values = _parse_mdp(raw, where)
    _require(values.get("integrator", "").lower() == "md", "smoke_mdp_integrator_ne_md")
    try:
        dt = float(values["dt"])
        nsteps = int(values["nsteps"])
        nstxtc = int(values["nstxout-compressed"])
        nstenergy = int(values["nstenergy"])
    except (KeyError, ValueError) as exc:
        raise SmokeRunnerError("smoke_mdp_time_field_invalid") from exc
    _require(dt > 0.0 and nsteps > 0 and nstxtc > 0 and nstenergy > 0,
             "smoke_mdp_time_field_not_positive")
    total_mps = int(round(dt * 1000.0)) * nsteps
    xtc_mps = int(round(dt * 1000.0)) * nstxtc
    edr_mps = int(round(dt * 1000.0)) * nstenergy
    _require(total_mps == contract.SMOKE_NS * 1000 * 1000, "smoke_mdp_total_ne_10ns")
    _require(xtc_mps == int(round(contract.L0_DT_PS * 1000.0)), "smoke_mdp_xtc_cadence_ne_20ps")
    _require(edr_mps == int(round(contract.L0_DT_PS * 1000.0)), "smoke_mdp_edr_cadence_ne_20ps")
    _require(values.get("gen-vel", "").lower() == "no", "smoke_mdp_gen_vel_ne_no")
    return {"dt_ps": dt, "nsteps": nsteps, "nstxout_compressed": nstxtc,
            "nstenergy": nstenergy, "total_ps": total_mps / 1000.0}


def validate_smoke_stage_plan(bundles, output_plan, toolchain, source_rows):
    """Close the real packing -> four grompp -> four mdrun dataflow before the claim.

    The packing implementation is not guessed: exactly one physically bound executable wrapper row must be
    the direct argv[0].  Every GROMACS stage is direct, every phase consumes the preceding phase's declared
    physical output, and the final TPR/EDR/XTC/log roles equal the post-run evidence plan.
    """
    validate_smoke_gmx_argv(bundles, output_plan, toolchain)
    wrappers = [r for r in source_rows if r["role"] == "wrapper"]
    _require(len(wrappers) == 1, "smoke_wrapper_row_ne_exactly_one")
    wrapper = wrappers[0]["path"]
    mdp_by_rel = {r["relpath"]: r for r in source_rows if r["role"] == "mdp"}
    mdp_by_path = {r["path"]: r for r in source_rows if r["role"] == "mdp"}
    _require(len(mdp_by_rel) == 8 and len(mdp_by_path) == 8, "smoke_mdp_rows_or_paths_ne_exact8")
    binary = toolchain["gmx_realpath"]
    for bun in bundles:
        rid = bun["run_id"]
        stages = {s["name"]: s for s in bun["stages"]}
        packing = stages["packing"]
        _require(packing["argv"][0] == wrapper and packing["argv"][0] not in
                 ("bash", "sh", "/bin/bash", "/bin/sh", "zsh", "env"),
                 "smoke_packing_argv0_ne_bound_wrapper:%s" % rid)
        pack_outputs = set(packing["expected_outputs"])
        _require(pack_outputs, "smoke_packing_outputs_empty:%s" % rid)
        _require("index.ndx" in pack_outputs, "smoke_packing_index_missing:%s" % rid)

        previous_outputs = pack_outputs
        topology_rel = None
        phase_tpr = {}
        used_mdps = []
        for phase in ("em", "nvt", "npt", "production"):
            gname = "%s_grompp" % phase
            gstage = stages[gname]
            argv = gstage["argv"]
            where = "%s:%s" % (rid, gname)
            _require(argv[:2] == [binary, "grompp"], "smoke_grompp_not_direct_bound_binary:%s" % where)
            _require("-maxwarn" not in argv, "smoke_grompp_maxwarn_forbidden:%s" % where)
            mdp_path = _flag_value(argv, "-f", where)
            _require(isinstance(mdp_path, str) and mdp_path.startswith("/")
                     and mdp_path == os.path.realpath(mdp_path) and mdp_path in mdp_by_path,
                     "smoke_grompp_mdp_path_ne_unique_source_row:%s" % where)
            mdp_row = mdp_by_path[mdp_path]
            expected_mdp_rel = ("mdp/shared/full_em.mdp" if phase == "em" else
                                "mdp/%s/%s.mdp" %
                                (bun["sequence"], "production_10ns" if phase == "production" else phase))
            _require(mdp_row["relpath"] == expected_mdp_rel
                     and bun["mdp_closure"].get(expected_mdp_rel) == mdp_row["sha256"],
                     "smoke_grompp_mdp_ne_bundle_physical_closure:%s:%s" % (where, expected_mdp_rel))
            used_mdps.append(expected_mdp_rel)
            coord = _simple_relpath(_flag_value(argv, "-c", where), where + ":coord")
            _require(coord in previous_outputs, "smoke_grompp_coord_ne_prior_output:%s:%s" % (where, coord))
            if phase in ("nvt", "npt", "production"):
                expected_coord = {"nvt": "em.gro", "npt": "nvt.gro", "production": "npt.gro"}[phase]
                _require(coord == expected_coord, "smoke_grompp_coord_ne_frozen_dataflow:%s" % where)
            top = _simple_relpath(_flag_value(argv, "-p", where), where + ":topology")
            if topology_rel is None:
                _require(top in pack_outputs, "smoke_topology_ne_packing_output:%s" % rid)
                topology_rel = top
            _require(top == topology_rel, "smoke_topology_changes_between_phases:%s" % where)
            out = _simple_relpath(_flag_value(argv, "-o", where), where + ":tpr")
            _require(out.endswith(".tpr") and out in gstage["expected_outputs"],
                     "smoke_grompp_tpr_ne_expected_output:%s:%s" % (where, out))
            phase_tpr[phase] = out
            if phase in ("nvt", "npt"):
                restraint = _simple_relpath(_flag_value(argv, "-r", where), where + ":restraint")
                _require(restraint == "em.gro", "smoke_grompp_restraint_ne_em_gro:%s" % where)
            elif phase == "production":
                _require("-r" not in argv, "smoke_production_restraint_not_released:%s" % where)
            if phase in ("npt", "production"):
                checkpoint = _simple_relpath(_flag_value(argv, "-t", where), where + ":checkpoint")
                expected_checkpoint = "nvt.cpt" if phase == "npt" else "npt.cpt"
                _require(checkpoint == expected_checkpoint and checkpoint in previous_outputs,
                         "smoke_grompp_checkpoint_ne_frozen_dataflow:%s" % where)
            if phase in ("nvt", "npt", "production"):
                index = _simple_relpath(_flag_value(argv, "-n", where), where + ":index")
                _require(index == "index.ndx" and index in pack_outputs,
                         "smoke_grompp_index_ne_packing_index:%s" % where)

            mname = "smoke_mdrun" if phase == "production" else "%s_mdrun" % phase
            mstage = stages[mname]
            margv = mstage["argv"]
            mwhere = "%s:%s" % (rid, mname)
            _require(margv[:2] == [binary, "mdrun"], "smoke_mdrun_not_direct_bound_binary:%s" % mwhere)
            _require(_flag_value(margv, "-s", mwhere) == out, "smoke_mdrun_tpr_ne_grompp:%s" % mwhere)
            deffnm = _simple_relpath(_flag_value(margv, "-deffnm", mwhere), mwhere + ":deffnm")
            _require("." not in os.path.basename(deffnm), "smoke_mdrun_deffnm_has_extension:%s" % mwhere)
            if phase == "em":
                required = (("-ntmpi", "1"), ("-ntomp", "1"), ("-pin", "on"),
                            ("-pinstride", "1"), ("-nb", "cpu"))
                _require(margv.count("-reprod") == 1 and "-bonded" not in margv and "-gpu_id" not in margv,
                         "smoke_em_mdrun_not_cpu_reprod_only:%s" % mwhere)
            else:
                required = (("-ntmpi", "1"), ("-ntomp", str(contract.NTOMP)), ("-pin", "on"),
                            ("-pinstride", "1"), ("-nb", "gpu"), ("-bonded", "gpu"))
                _require("-reprod" not in margv, "smoke_gpu_mdrun_has_reprod:%s" % mwhere)
            for flag, value in required:
                _require(_flag_value(margv, flag, mwhere) == value,
                         "smoke_mdrun_flag_ne_contract:%s:%s" % (mwhere, flag))
            previous_outputs = set(mstage["expected_outputs"])
            _require(any(x == deffnm + ".log" for x in previous_outputs),
                     "smoke_mdrun_log_ne_deffnm:%s" % mwhere)
            if phase != "production":
                _require(deffnm + ".gro" in previous_outputs, "smoke_mdrun_gro_missing:%s" % mwhere)
                if phase in ("nvt", "npt"):
                    _require(deffnm + ".cpt" in previous_outputs, "smoke_mdrun_cpt_missing:%s" % mwhere)

        _require(len(set(used_mdps)) == 4, "smoke_four_phase_mdps_not_distinct:%s" % rid)
        plan = output_plan[rid]
        final_outputs = set(stages["smoke_mdrun"]["expected_outputs"])
        _require(plan["tpr_relpath"] == phase_tpr["production"], "smoke_plan_tpr_ne_production_tpr:%s" % rid)
        for key in ("xtc_relpath", "edr_relpath", "log_relpath"):
            _require(plan[key] in final_outputs, "smoke_plan_role_ne_final_output:%s:%s" % (rid, key))
        production_mdp = mdp_by_rel[used_mdps[-1]]
        validate_smoke_production_mdp(_read_bytes(production_mdp["path"]), "%s:%s" % (rid, used_mdps[-1]))
    return True


def validate_static_smoke_lane_plan(bundles, node_binding):
    """The two smoke jobs occupy two distinct static lanes/GPUs on the bound node.

    Every mdrun also carries the exact thread count and deterministic pin offset.  With
    ``CUDA_VISIBLE_DEVICES`` selecting one physical GPU, GROMACS must see only local GPU 0.  This closes
    the command/resource mapping before the one-shot claim instead of inferring it from a later log.
    """
    _require(isinstance(bundles, list) and len(bundles) == 2, "smoke_lane_bundles_ne_2")
    slots = [b.get("resource_slot") for b in bundles]
    _delegate(contract.validate_lane_plan, slots)
    expected_host = node_binding.get("hostname") if isinstance(node_binding, dict) else None
    for bun, slot in zip(bundles, slots):
        _require(slot["node"] == expected_host, "smoke_slot_node_ne_binding:%s" % bun.get("run_id"))
        for stage in bun["stages"]:
            if _STAGE_SUBCOMMAND.get(stage["name"]) != "mdrun":
                continue
            env = stage["env"]
            argv = stage["argv"]
            if stage["name"] == "em_mdrun":
                for flag, value in (("-ntomp", "1"), ("-pin", "on"),
                                    ("-pinoffset", str(slot["lane"] * contract.NTOMP))):
                    _require(argv.count(flag) == 1 and argv[argv.index(flag) + 1] == value,
                             "smoke_em_mdrun_pin_ne_slot:%s:%s" % (bun["run_id"], flag))
                _require("-gpu_id" not in argv, "smoke_em_mdrun_has_gpu_id:%s" % bun["run_id"])
                continue
            _require(env.get("CUDA_VISIBLE_DEVICES") == str(slot["gpu_index"]),
                     "smoke_cuda_visible_devices_ne_slot:%s:%s" % (bun["run_id"], stage["name"]))
            for flag, value in (("-ntomp", str(contract.NTOMP)), ("-pin", "on"),
                                ("-pinoffset", str(slot["lane"] * contract.NTOMP))):
                _require(argv.count(flag) == 1 and argv[argv.index(flag) + 1] == value,
                         "smoke_mdrun_pin_ne_slot:%s:%s:%s" % (bun["run_id"], stage["name"], flag))
            _require(argv.count("-gpu_id") == 1 and argv[argv.index("-gpu_id") + 1] == "0",
                     "smoke_mdrun_gpu_id_ne_local_zero:%s:%s" % (bun["run_id"], stage["name"]))
    return True


def verify_transcript(transcript, plan_argv, artifact_path, expected_relpath):
    """POST-RUN evidence: a fixed `gmx dump`/`gmx check` transcript is only evidence when it records the
    EXACT planned argv, rc == 0, stdout/stderr digests that match, and the artefact's own size + sha256 --
    and the artefact is re-hashed here. A detached sidecar (right text, wrong artefact) STOPs."""
    _require(isinstance(transcript, dict) and frozenset(transcript) == _TRANSCRIPT_KEYS,
             "transcript_keys_ne")
    _require(transcript["argv"] == list(plan_argv), "transcript_argv_ne_plan")
    _require(type(transcript["rc"]) is int and transcript["rc"] == 0, "transcript_rc_ne_zero")
    _require(transcript["source_relpath"] == expected_relpath, "transcript_relpath_ne_plan")
    raw = _read_bytes(artifact_path)
    _require(len(raw) == transcript["source_size"], "transcript_size_ne_artifact:%s" % artifact_path)
    _require(_sha(raw) == transcript["source_sha256"], "transcript_sha_ne_artifact:%s" % artifact_path)
    text = transcript["stdout_text"]
    _require(isinstance(text, str) and text, "transcript_stdout_empty")
    _require(_sha(text.encode("utf-8")) == transcript["stdout_sha256"], "transcript_stdout_digest_ne")
    _require(isinstance(transcript["stderr_sha256"], str) and len(transcript["stderr_sha256"]) == 64,
             "transcript_stderr_digest_invalid")
    raw_stdout = transcript["raw_stdout_text"]
    raw_stderr = transcript["raw_stderr_text"]
    _require(isinstance(raw_stdout, str) and isinstance(raw_stderr, str), "transcript_raw_text_not_str")
    _require(_sha(raw_stdout.encode("utf-8")) == transcript["raw_stdout_sha256"],
             "transcript_raw_stdout_digest_ne")
    _require(_sha(raw_stderr.encode("utf-8")) == transcript["stderr_sha256"],
             "transcript_raw_stderr_digest_ne")
    return text


def recompute_10ns_from_artifacts(tpr_dump_text, xtc_times_text):
    """Recompute the 10 ns claim from the artefact-BOUND dump texts: dt x nsteps must equal 10000 ps and the
    XTC time grid must be exactly 0..10000 ps at 20 ps = 501 frames."""
    dt = nsteps = None
    for line in str(tpr_dump_text).splitlines():
        t = line.strip().replace(" ", "")
        if t.startswith("dt="):
            dt = float(t.split("=", 1)[1])
        elif t.startswith("nsteps="):
            nsteps = int(float(t.split("=", 1)[1]))
    _require(dt is not None and nsteps is not None, "tpr_dump_missing_dt_or_nsteps")
    _require(dt > 0 and nsteps > 0, "tpr_dt_or_nsteps_not_positive")
    total_mps = int(round(dt * 1000)) * nsteps
    _require(total_mps == contract.SMOKE_NS * 1000 * 1000, "tpr_total_time_ne_10ns:%d" % total_mps)
    times = [float(x) for x in str(xtc_times_text).split()]
    _require(times, "xtc_times_empty")
    step_mps = int(round(contract.L0_DT_PS * 1000))
    expected = [i * step_mps for i in range(total_mps // step_mps + 1)]
    _require([int(round(t * 1000)) for t in times] == expected, "xtc_time_grid_ne_20ps_0_to_10000")
    _require(len(times) == expected_frame_count(contract.SMOKE_NS, contract.L0_DT_PS),
             "xtc_frame_count_ne_501")
    return {"dt_ps": dt, "nsteps": nsteps, "total_ps": total_mps / 1000.0, "frames": len(times)}


def derive_topology_from_stage2(sequence, itp_bytes, ff_bytes, registry_beads, closure_digest):
    """Derive smoke facts from the activated registry, cross-bound to this ITP and the SHA-pinned FF."""
    import wp2_m3_exact38_itp_closure_adapter_v0_1 as _adapter
    import wp2_m3_exact38_registry_v0_2 as _registry
    try:
        masses = _registry.load_frozen_ff_mass_table(ff_bytes)
        _adapter.derive_itp_topology(itp_bytes, registry_beads)
    except Exception as exc:                                            # noqa: BLE001
        raise SmokeRunnerError("stage2_topology_derivation_failed:%s:%s" % (sequence, exc)) from exc
    _require(isinstance(registry_beads, list) and registry_beads, "stage2_registry_beads_empty:%s" % sequence)
    for i, bead in enumerate(registry_beads, 1):
        adapted_type = bead.get("adapted_type")
        _require(isinstance(adapted_type, str) and adapted_type in masses,
                 "adapted_type_not_in_ff:%s:%s" % (sequence, adapted_type))
        if bead.get("mass_source") == "adapted_atomtype_ff_default":
            _require(float(bead.get("model_mass")) == float(masses[adapted_type]),
                     "model_mass_ne_adapted_ff_default:%s:%d" % (sequence, i))
    _require(isinstance(closure_digest, str) and len(closure_digest) == 64, "source_closure_digest_invalid")
    facts = {"adapted_types": [b["adapted_type"] for b in registry_beads],
             "charges": [b["charge"] for b in registry_beads],
             "masses": [float(b["model_mass"]) for b in registry_beads],
             "mass_sources": [b["mass_source"] for b in registry_beads],
             "particle_roles": [b["particle_role"] for b in registry_beads],
             "bead_order": [b["row_ordinal"] for b in registry_beads],
             "topology_includes": ["martini3/martini_v3.0.0.itp"]}
    validate_topology_facts(sequence, facts)
    return facts


def _real_executor(stage):
    """Fixed no-shell, no-retry stage executor used by the path-only public entry."""
    _require(isinstance(stage, dict), "executor_stage_not_map")
    _delegate(contract.assert_argv_clean, stage.get("argv"))
    _delegate(contract.assert_env_clean, stage.get("env"))
    cwd = stage.get("cwd")
    _require(isinstance(cwd, str) and cwd.startswith("/") and cwd == os.path.realpath(cwd)
             and os.path.isdir(cwd) and not os.path.islink(cwd),
             "executor_cwd_not_canonical_directory:%s" % stage.get("name"))
    try:
        proc = subprocess.run(stage["argv"], cwd=cwd, env=dict(stage["env"]), stdin=subprocess.DEVNULL,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
    except OSError as exc:
        raise SmokeRunnerError("executor_launch_failed:%s:%s" % (stage.get("name"), exc)) from exc
    return proc.returncode


def _physical_probe(path):
    try:
        mode = os.lstat(path).st_mode
    except OSError:
        return False
    return stat.S_ISREG(mode) and not stat.S_ISLNK(mode)


def _physical_log_reader(base, plan):
    raw = _read_bytes(os.path.join(base, plan["log_relpath"]))
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise SmokeRunnerError("smoke_log_not_utf8:%s" % base) from exc


def _decode_capture(raw, where):
    try:
        return bytes(raw).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise SmokeRunnerError("evidence_transcript_not_utf8:%s" % where) from exc


def _run_evidence_command(argv, cwd, env):
    _delegate(contract.assert_argv_clean, argv)
    _delegate(contract.assert_env_clean, env)
    try:
        return subprocess.run(argv, cwd=cwd, env=dict(env), stdin=subprocess.DEVNULL,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
    except OSError as exc:
        raise SmokeRunnerError("evidence_command_launch_failed:%s" % exc) from exc


def _project_tpr_dump(raw_text):
    values = {}
    for key in ("dt", "nsteps"):
        rows = re.findall(r"(?m)^\s*%s\s*=\s*([^\s;]+)\s*$" % key, raw_text)
        _require(len(rows) == 1, "tpr_dump_%s_ne_exactly_one" % key)
        values[key] = rows[0]
    return "dt=%s\nnsteps=%s\n" % (values["dt"], values["nsteps"])


def _project_xtc_check(raw_text):
    pattern = re.compile(r"(?:Reading|Last)\s+frame\s+\d+\s+time\s+"
                         r"([-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][-+]?\d+)?)")
    times = pattern.findall(raw_text.replace("\r", "\n"))
    # ``Last frame`` normally repeats the last progress record; remove only exact adjacent duplicates.
    ordered = []
    for value in times:
        if not ordered or int(round(float(value) * 1000)) != int(round(float(ordered[-1]) * 1000)):
            ordered.append(value)
    _require(ordered, "xtc_check_no_frame_time_rows")
    return " ".join(ordered) + "\n"


def _make_transcript(argv, proc, artifact_path, relpath, projection, where):
    stdout = _decode_capture(proc.stdout, "%s:stdout" % where)
    stderr = _decode_capture(proc.stderr, "%s:stderr" % where)
    _require(type(proc.returncode) is int and proc.returncode == 0, "evidence_command_rc_ne_zero:%s" % where)
    projected = projection(stdout + "\n" + stderr)
    raw = _read_bytes(artifact_path)
    return {"argv": list(argv), "rc": proc.returncode, "stdout_text": projected,
            "stdout_sha256": _sha(projected.encode("utf-8")),
            "raw_stdout_text": stdout, "raw_stdout_sha256": _sha(stdout.encode("utf-8")),
            "raw_stderr_text": stderr, "stderr_sha256": _sha(stderr.encode("utf-8")),
            "source_relpath": relpath, "source_size": len(raw), "source_sha256": _sha(raw)}


def _fixed_transcript_producer(run_id, plan, base):
    """Run the manifest-bound dump/check commands and bind raw transcripts to physical artefacts."""
    _require(isinstance(run_id, str) and run_id, "transcript_run_id_invalid")
    _require(os.path.isdir(base) and not os.path.islink(base) and os.path.realpath(base) == base,
             "transcript_base_not_canonical_directory:%s" % run_id)
    env = plan["evidence_env"]
    dump_proc = _run_evidence_command(plan["tpr_dump_argv"], base, env)
    check_proc = _run_evidence_command(plan["xtc_check_argv"], base, env)
    return {"tpr_dump": _make_transcript(plan["tpr_dump_argv"], dump_proc,
                                          os.path.join(base, plan["tpr_relpath"]),
                                          plan["tpr_relpath"], _project_tpr_dump, "tpr_dump"),
            "xtc_check": _make_transcript(plan["xtc_check_argv"], check_proc,
                                           os.path.join(base, plan["xtc_relpath"]),
                                           plan["xtc_relpath"], _project_xtc_check, "xtc_check")}


def _validate_consumed_ledger_target(auth):
    ledger = auth["consumed_ledger_path"]
    _require(isinstance(ledger, str) and ledger.startswith("/") and ledger == os.path.normpath(ledger),
             "consumed_ledger_path_not_canonical_absolute")
    parent = os.path.dirname(ledger)
    _require(os.path.isdir(parent) and not os.path.islink(parent) and os.path.realpath(parent) == parent,
             "consumed_ledger_parent_not_canonical_directory")
    if os.path.lexists(ledger):
        _require(os.path.isdir(ledger) and not os.path.islink(ledger) and os.path.realpath(ledger) == ledger,
                 "consumed_ledger_not_canonical_directory")
    claim = os.path.join(ledger, "%s.consumed" % auth["authorization_digest"])
    _require(not os.path.lexists(claim), "smoke_authorization_already_consumed:%s" %
             auth["authorization_digest"])
    return ledger


def _validate_exact_work_roots(bundles, authorized_smoke_root):
    root = os.path.normpath(authorized_smoke_root)
    for bun in bundles:
        expected = os.path.join(root, bun["run_id"])
        for stage in bun["stages"]:
            _require(stage["cwd"] == expected,
                     "smoke_stage_cwd_ne_exact_work_root:%s:%s" % (bun["run_id"], stage["name"]))
    return True


def _materialize_smoke_work_roots(authorized_smoke_root, bundles):
    """The only public pre-dispatch filesystem mutation, performed after the one-shot claim."""
    try:
        os.mkdir(authorized_smoke_root, 0o700)
        for bun in bundles:
            os.mkdir(os.path.join(authorized_smoke_root, bun["run_id"]), 0o700)
    except OSError as exc:
        raise SmokeRunnerError("smoke_work_root_materialization_failed:%s" % exc) from exc
    return True


def _physical_artefact_row(base, relpath, root_relpath=None):
    raw = _read_bytes(os.path.join(base, relpath))
    return {"relpath": root_relpath or relpath, "size": len(raw), "sha256": _sha(raw)}


def _run_smoke_core(smoke_manifest_path, smoke_authorization_path, transcript_producer):
    """PUBLIC fixed trust boundary -- TWO PATHS ONLY. Everything else (the authorized smoke root, the Stage-2
    activation roots, the bundles, and every artefact path) is DERIVED from the authorization + manifest, so a
    caller cannot choose which facts to trust. It takes a GLOBAL O_EXCL claim keyed on the authorization
    digest (a fresh root does not buy a second execution), enforces cwd containment, derives the topology from
    the Stage-2 activation roots, and recomputes the 10 ns closure from artefact-BOUND dump receipts."""
    _require(callable(transcript_producer), "transcript_producer_not_callable")
    auth, _auth_sha = _read_bound_json_file(smoke_authorization_path)
    _require(isinstance(auth, dict) and frozenset(auth) == _AUTH_KEYS, "smoke_authorization_keys_ne")
    _require(auth["schema"] == AUTH_SCHEMA and auth["status"] == AUTH_STATUS
             and auth["action"] == AUTH_ACTION, "smoke_authorization_identity_ne")
    _require(type(auth["max_executions"]) is int and auth["max_executions"] == 1,
             "smoke_max_executions_ne_1")
    _require(isinstance(auth["authorization_digest"], str) and len(auth["authorization_digest"]) == 64,
             "smoke_authorization_digest_invalid")
    # the AUTH's own canonical digest is RECOMPUTED before the claim is taken
    recomputed = contract.digest({k: v for k, v in auth.items() if k != "authorization_digest"})
    _require(recomputed == auth["authorization_digest"], "smoke_authorization_digest_ne_recomputed")
    manifest, manifest_sha = _read_bound_json_file(smoke_manifest_path)
    _require(manifest_sha == auth["smoke_manifest_sha256"], "smoke_manifest_sha_ne_authorization")
    _require(isinstance(manifest, dict) and frozenset(manifest) == _MANIFEST_KEYS, "smoke_manifest_keys_ne")
    _require(manifest["schema"] == MANIFEST_SCHEMA, "smoke_manifest_schema_ne")
    validate_authority_handoff(auth["authority_files"], manifest, auth)
    bundles = manifest["bundles"]
    _require(isinstance(bundles, list) and len(bundles) == len(contract.SMOKE_SEQUENCES),
             "smoke_bundles_ne_2")
    _require([b.get("sequence") for b in bundles] == list(contract.SMOKE_SEQUENCES),
             "smoke_bundle_sequence_order_ne_contract")
    for bun in bundles:
        _require(bun.get("kind") == "smoke" and bun.get("run_id") == smoke_run_id(bun.get("sequence")),
                 "smoke_bundle_identity_ne_contract")
        _delegate(bundle_mod.assert_executable, bun)
    launch = manifest["launch_context"]
    _require(isinstance(launch, dict) and frozenset(launch) == _PUBLIC_LAUNCH_KEYS,
             "smoke_public_launch_context_keys_ne")
    _require(launch["fresh_roots"] is True, "smoke_roots_not_declared_fresh")
    assert_cwd_containment(bundles, auth["authorized_smoke_root"])
    _validate_exact_work_roots(bundles, auth["authorized_smoke_root"])

    # Every deterministic/JIT READ-ONLY gate precedes the irreversible one-shot claim.
    validate_fresh_smoke_root(auth["authorized_smoke_root"])
    _validate_consumed_ledger_target(auth)
    preflight = manifest["preflight"]
    activation = validate_stage2_activation(preflight, auth)
    source_rows = validate_physical_source_closure(preflight["source_closure"],
                                                   manifest["source_closure_digest"], bundles)
    validate_source_package_binding(manifest["source_package_binding"],
                                    manifest["source_closure_digest"])
    control_root = auth["stage2_control_root"]
    registry, registry_sha, stage2_receipt = load_bound_stage2_registry(control_root)
    ff_bytes = bind_source_closure_to_stage2(source_rows, auth, activation, stage2_receipt)

    # JIT CUDA identity and the complete real command/output/dataflow plan are closed before claim.
    toolchain = validate_cuda_toolchain_binding(manifest["gmx_toolchain"])
    validate_smoke_stage_plan(bundles, manifest["output_plan"], toolchain, source_rows)
    validate_tier2_energy_plan(manifest["tier2_energy_plan"], bundles,
                               toolchain["gmx_realpath"])
    validate_static_smoke_lane_plan(bundles, launch["node_binding"])
    live_node = validate_live_node_binding(launch["node_binding"], preflight["data_path"],
                                           auth["authorized_smoke_root"])
    observed_capacity, capacity_summary = validate_physical_capacity(
        launch["capacity"], preflight["scratch_path"], preflight["data_path"])

    # Stage-2 topology derivation is also deterministic and must not burn the AUTH when bytes drift.
    derived = {}
    for bun in bundles:
        seq = bun["sequence"]
        _require(seq in registry and isinstance(registry[seq], dict)
                 and set(registry[seq]) == {"beads"}, "stage2_registry_sequence_invalid:%s" % seq)
        itp = _read_bytes(os.path.join(auth["stage2_native_root"], "exact38", "%s.itp" % seq))
        derived[seq] = derive_topology_from_stage2(seq, itp, ff_bytes, registry[seq]["beads"],
                                                   manifest["source_closure_digest"])

    # The fixed O_EXCL global lease closes the live-observation race.  It spans smoke + Tier-2 and is released
    # by the public entry only after terminal package persistence; any post-claim failure leaves it for recovery.
    lease, claim = _claim_and_materialize_pre_dispatch(auth, live_node, bundles)
    lc = dict(launch, capacity=observed_capacity, topology_facts=derived, gmx_toolchain=toolchain)
    plan_by_run = manifest["output_plan"]
    root = auth["authorized_smoke_root"]
    core_receipt = _smoke_core(
        bundles=bundles, launch_context=lc, runner=_real_executor, probe=_physical_probe,
        log_reader=(lambda rid: _physical_log_reader(os.path.join(root, rid), plan_by_run[rid])))

    # POST-RUN: the fixed dump/check commands from the PLAN produce transcripts, which are bound to the
    # physical artefacts; the 10 ns / 20 ps / 501-frame closure is recomputed from those transcripts.
    toolchain = revalidate_cuda_toolchain_record(toolchain)             # before any dump/check producer
    physical, artefacts, tier2_artefacts = {}, {}, {}
    for bun in bundles:
        rid = smoke_run_id(bun["sequence"])
        plan = validate_output_plan(manifest["output_plan"][rid], toolchain["gmx_realpath"])
        base = os.path.join(auth["authorized_smoke_root"], rid)
        transcripts = transcript_producer(rid, plan, base)
        _require(isinstance(transcripts, dict) and set(transcripts) == {"tpr_dump", "xtc_check"},
                 "transcript_set_ne:%s" % rid)
        dump_text = verify_transcript(transcripts["tpr_dump"], plan["tpr_dump_argv"],
                                      os.path.join(base, plan["tpr_relpath"]), plan["tpr_relpath"])
        grid_text = verify_transcript(transcripts["xtc_check"], plan["xtc_check_argv"],
                                      os.path.join(base, plan["xtc_relpath"]), plan["xtc_relpath"])
        physical[rid] = recompute_10ns_from_artifacts(dump_text, grid_text)
        artefacts[rid] = {role: _physical_artefact_row(
                              base, plan["%s_relpath" % role],
                              os.path.join(rid, plan["%s_relpath" % role]))
                          for role in ("tpr", "xtc", "edr", "log")}
        tier2_artefacts[rid] = {}
        for stage_name in TIER2_REFERENCE_STAGES:
            roles = manifest["tier2_energy_plan"]["runs"][rid]["stages"][stage_name]["artifact_relpaths"]
            tier2_artefacts[rid][stage_name] = {
                role: _physical_artefact_row(base, rel, os.path.join(rid, rel))
                for role, rel in roles.items()}

    post_run_footprint = observe_post_run_footprint(
        root, bundles, preflight["scratch_path"], preflight["data_path"], launch["capacity"])

    receipt = dict(core_receipt, status=STATUS_PASS, source_authenticated=True,
                   claim_path=claim, physical_closure=physical, topology_source="STAGE2_ACTIVATION_ROOTS",
                   stage2_registry_json_sha256=registry_sha,
                   stage2_activation_receipt_sha256=preflight["stage2_activation_receipt_sha256"],
                   source_closure_digest=manifest["source_closure_digest"],
                   stage2_source_closure_digest=activation["source_closure_digest"],
                   physical_artefacts=artefacts,
                   tier2_stage_artefacts=tier2_artefacts,
                   tier2_energy_plan=manifest["tier2_energy_plan"],
                   pre_dispatch_capacity=capacity_summary,
                   post_run_footprint=post_run_footprint,
                   resource_lease=lease,
                   authorization_digest=auth["authorization_digest"])
    receipt["smoke_receipt_digest"] = contract.digest(
        {k: v for k, v in receipt.items() if k != "smoke_receipt_digest"})
    return receipt


def _persist_json_o_excl(path, value):
    """Persist one canonical JSON authority file, then re-read exact bytes before returning."""
    import json
    raw = json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                     allow_nan=False).encode("utf-8")
    try:
        fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o444)
    except FileExistsError as exc:
        raise SmokeRunnerError("smoke_authority_file_exists:%s" % path) from exc
    try:
        offset = 0
        while offset < len(raw):
            written = os.write(fd, raw[offset:])
            _require(written > 0, "smoke_authority_file_short_write:%s" % path)
            offset += written
        os.fsync(fd)
    finally:
        os.close(fd)
    _require(_read_bytes(path) == raw, "smoke_authority_file_readback_ne:%s" % path)
    parent_fd = os.open(os.path.dirname(path), os.O_RDONLY)
    try:
        os.fsync(parent_fd)
    finally:
        os.close(parent_fd)
    return path


def _authority_file_row(path, relpath, payload_digest):
    raw = _read_bytes(path)
    _require(_is_sha(payload_digest), "authority_payload_digest_invalid:%s" % relpath)
    return {"relpath": relpath, "size": len(raw), "sha256": _sha(raw),
            "payload_digest": payload_digest}


SMOKE_TIER2_TERMINAL_SCHEMA = "adapted-m3-smoke-tier2-terminal-v0.1"
SMOKE_TIER2_TERMINAL_STATUS = "M3_SMOKE_AND_TIER2_PASS"
SMOKE_TIER2_TERMINAL_RELNAME = "smoke_tier2_terminal.json"
_TERMINAL_KEYS = frozenset({"schema", "status", "authorization_digest", "resource_lease_sha256",
                            "smoke_receipt", "tier2_package", "terminal_digest"})
_AUTHORITY_FILE_ROW_KEYS = frozenset({"relpath", "size", "sha256", "payload_digest"})
_LEASE_BODY_KEYS = frozenset({"schema", "authorization_digest", "hostname", "boot_id", "owner_pid"})

RECOVERY_SCHEMA = "adapted-m3-smoke-tier2-recovery-state-v0.1"
RECOVERY_TIER2_NOT_STARTED = "SMOKE_COMPLETE_TIER2_NOT_STARTED"
RECOVERY_TIER2_PARTIAL = "SMOKE_COMPLETE_TIER2_PARTIAL"
RECOVERY_TIER2_OUTPUTS_UNSEALED = "SMOKE_COMPLETE_TIER2_OUTPUTS_UNSEALED"
RECOVERY_PACKAGE_PENDING_TERMINAL = "TIER2_PACKAGE_SEALED_TERMINAL_PENDING"
RECOVERY_TERMINAL_LEASE_HELD = "TERMINAL_SEALED_LEASE_HELD"
RECOVERY_FINALIZED = "TERMINAL_SEALED_LEASE_RELEASED"
LEASE_ABSENT = "ABSENT"
LEASE_EXACT_OWNER = "EXACT_OWNER"
LEASE_DIFFERENT_VALID_OWNER = "DIFFERENT_VALID_OWNER"


def _lease_bytes_from_receipt(receipt, expected_authorization_digest, *, require_live):
    """Validate the exact lease owner body embedded in a persisted smoke receipt."""
    import json
    lease = receipt.get("resource_lease")
    _require(isinstance(lease, dict) and frozenset(lease) == {"path", "body", "sha256"}
             and lease["path"] == GLOBAL_RESOURCE_EPOCH_CLAIM_PATH and _is_sha(lease["sha256"]),
             "smoke_recovery_receipt_lease_invalid")
    body = lease["body"]
    _require(isinstance(body, dict) and frozenset(body) == _LEASE_BODY_KEYS
             and body["schema"] == RESOURCE_LEASE_SCHEMA
             and body["authorization_digest"] == expected_authorization_digest
             and all(isinstance(body[k], str) and body[k] for k in ("hostname", "boot_id"))
             and type(body["owner_pid"]) is int and body["owner_pid"] > 0,
             "smoke_recovery_receipt_lease_body_invalid")
    raw = json.dumps(body, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                     allow_nan=False).encode("utf-8")
    _require(_sha(raw) == lease["sha256"], "smoke_recovery_receipt_lease_digest_ne")
    if require_live:
        _require(os.path.isfile(lease["path"]) and not os.path.islink(lease["path"])
                 and _read_bytes(lease["path"]) == raw, "smoke_recovery_live_lease_ne_receipt")
    return lease, raw


def _classify_global_lease_owner(expected_lease):
    """Classify the fixed lease against an old receipt without releasing another AUTH's lease."""
    import json
    path = GLOBAL_RESOURCE_EPOCH_CLAIM_PATH
    if not os.path.lexists(path):
        return LEASE_ABSENT
    _require(os.path.isfile(path) and not os.path.islink(path), "global_lease_not_regular_nonsymlink")
    raw = _read_bytes(path)
    expected_raw = json.dumps(expected_lease["body"], sort_keys=True, separators=(",", ":"),
                              ensure_ascii=False, allow_nan=False).encode("utf-8")
    if raw == expected_raw:
        _require(_sha(raw) == expected_lease["sha256"], "global_lease_exact_owner_sha_ne")
        return LEASE_EXACT_OWNER
    # Another valid AUTH may have acquired the global locator after this terminal was finalized.  It is
    # evidence that the old lease is gone, not drift in the old terminal.  Any malformed or same-AUTH-but-
    # different body remains a hard stop.
    try:
        body, body_sha = _read_json(path, exact_canonical=True)
    except SmokeRunnerError as exc:
        raise SmokeRunnerError("global_lease_other_owner_invalid:%s" % exc) from exc
    _require(isinstance(body, dict) and frozenset(body) == _LEASE_BODY_KEYS
             and body.get("schema") == RESOURCE_LEASE_SCHEMA
             and _is_sha(body.get("authorization_digest"))
             and body["authorization_digest"] != expected_lease["body"]["authorization_digest"]
             and all(isinstance(body.get(k), str) and body[k] for k in ("hostname", "boot_id"))
             and type(body.get("owner_pid")) is int and body["owner_pid"] > 0
             and body_sha == _sha(raw), "global_lease_other_owner_invalid")
    return LEASE_DIFFERENT_VALID_OWNER


def _validate_capacity_observation_record(row, where, *, require_satisfied=False):
    _require(isinstance(row, dict) and frozenset(row) == _CAPACITY_OBSERVATION_KEYS
             and row.get("schema") == CAPACITY_POLICY_SCHEMA,
             "%s_schema_ne" % where)
    claimed = row.get("capacity_observation_digest")
    unsigned = {k: v for k, v in row.items() if k != "capacity_observation_digest"}
    _require(_is_sha(claimed) and claimed == contract.digest(unsigned), "%s_digest_ne" % where)
    _require(row.get("scratch_bytes_required") == SMOKE_SCRATCH_BYTES_REQUIRED
             and row.get("data_bytes_required") == SMOKE_DATA_BYTES_REQUIRED,
             "%s_required_ne_fixed_policy" % where)
    for key in ("scratch_st_dev", "data_st_dev", "scratch_bytes_free", "data_bytes_free",
                "scratch_headroom", "data_headroom", "combined_bytes_required"):
        _require(type(row.get(key)) is int, "%s_integer_field_invalid:%s" % (where, key))
    _require(isinstance(row.get("scratch_path"), str) and row["scratch_path"].startswith("/")
             and isinstance(row.get("data_path"), str) and row["data_path"].startswith("/"),
             "%s_path_invalid" % where)
    same_device = row["scratch_st_dev"] == row["data_st_dev"]
    _require(type(row.get("same_device")) is bool and row["same_device"] is same_device
             and row.get("enforcement") == (
                 "SHARED_DEVICE_SUM" if same_device else "DISTINCT_DEVICE_INDIVIDUAL"),
             "%s_device_policy_ne" % where)
    _require(row["scratch_headroom"] == row["scratch_bytes_free"] - SMOKE_SCRATCH_BYTES_REQUIRED
             and row["data_headroom"] == row["data_bytes_free"] - SMOKE_DATA_BYTES_REQUIRED
             and row["combined_bytes_required"]
             == SMOKE_SCRATCH_BYTES_REQUIRED + SMOKE_DATA_BYTES_REQUIRED,
             "%s_headroom_arithmetic_ne" % where)
    individual_ok = row["scratch_headroom"] >= 0 and row["data_headroom"] >= 0
    if same_device:
        _require(type(row.get("shared_device_bytes_free")) is int
                 and row["shared_device_bytes_free"]
                 == min(row["scratch_bytes_free"], row["data_bytes_free"])
                 and type(row.get("shared_device_headroom")) is int
                 and row["shared_device_headroom"]
                 == row["shared_device_bytes_free"] - row["combined_bytes_required"],
                 "%s_shared_device_arithmetic_ne" % where)
        expected_satisfied = individual_ok and row["shared_device_headroom"] >= 0
    else:
        _require(row.get("shared_device_bytes_free") is None
                 and row.get("shared_device_headroom") is None,
                 "%s_distinct_device_shared_fields_ne_null" % where)
        expected_satisfied = individual_ok
    _require(type(row.get("policy_satisfied")) is bool
             and row["policy_satisfied"] is expected_satisfied,
             "%s_policy_satisfied_ne_arithmetic" % where)
    if require_satisfied:
        _require(row.get("policy_satisfied") is True, "%s_policy_not_satisfied" % where)
    return row


def _validate_post_run_footprint_record(row, smoke_root):
    _require(isinstance(row, dict) and frozenset(row) == _POST_RUN_FOOTPRINT_KEYS
             and row.get("schema") == POST_RUN_FOOTPRINT_SCHEMA
             and row.get("phase") == "AFTER_SMOKE_BEFORE_TIER2"
             and row.get("smoke_root") == smoke_root, "smoke_recovery_footprint_identity_ne")
    claimed = row.get("footprint_digest")
    unsigned = {k: v for k, v in row.items() if k != "footprint_digest"}
    _require(_is_sha(claimed) and claimed == contract.digest(unsigned),
             "smoke_recovery_footprint_digest_ne")
    _require(type(row.get("regular_file_count")) is int and row["regular_file_count"] > 0
             and type(row.get("directory_count")) is int and row["directory_count"] >= 2
             and type(row.get("bytes")) is int and row["bytes"] > 0,
             "smoke_recovery_footprint_counts_invalid")
    expected_runs = {smoke_run_id(sequence) for sequence in contract.SMOKE_SEQUENCES}
    run_rows = row.get("run_rows")
    _require(isinstance(run_rows, dict) and set(run_rows) == expected_runs,
             "smoke_recovery_footprint_run_set_ne")
    for rid, counts in run_rows.items():
        _require(isinstance(counts, dict) and frozenset(counts) == {"regular_file_count", "bytes"}
                 and type(counts["regular_file_count"]) is int and counts["regular_file_count"] > 0
                 and type(counts["bytes"]) is int and counts["bytes"] > 0,
                 "smoke_recovery_footprint_run_counts_invalid:%s" % rid)
    _require(sum(counts["regular_file_count"] for counts in run_rows.values())
             == row["regular_file_count"]
             and sum(counts["bytes"] for counts in run_rows.values()) == row["bytes"]
             and _is_sha(row.get("tree_layout_digest")),
             "smoke_recovery_footprint_totals_ne_runs")
    _validate_capacity_observation_record(row.get("capacity"), "smoke_recovery_post_capacity")
    return row


def _rehash_receipt_artefact_rows(receipt, smoke_root):
    """Re-hash every artifact needed for Tier-2; no transcript or physical byte can be injected."""
    domains = ((receipt.get("physical_artefacts"), {"tpr", "xtc", "edr", "log"}, "physical"),
               (receipt.get("tier2_stage_artefacts"), None, "tier2"))
    for domain, fixed_roles, label in domains:
        _require(isinstance(domain, dict) and set(domain) == {smoke_run_id(s)
                                                              for s in contract.SMOKE_SEQUENCES},
                 "smoke_recovery_%s_run_set_ne" % label)
        for rid, value in domain.items():
            stages = {"production": value} if fixed_roles is not None else value
            if fixed_roles is None:
                _require(isinstance(stages, dict)
                         and frozenset(stages) == frozenset(TIER2_REFERENCE_STAGES),
                         "smoke_recovery_tier2_stage_set_ne:%s" % rid)
            for stage_name, roles in stages.items():
                expected_roles = fixed_roles or set(TIER2_REFERENCE_ROLES)
                _require(isinstance(roles, dict) and frozenset(roles) == frozenset(expected_roles),
                         "smoke_recovery_%s_role_set_ne:%s:%s" % (label, rid, stage_name))
                for role, file_row in roles.items():
                    _require(isinstance(file_row, dict)
                             and frozenset(file_row) == {"relpath", "size", "sha256"},
                             "smoke_recovery_artefact_row_keys_ne:%s:%s:%s" %
                             (rid, stage_name, role))
                    relpath = file_row["relpath"]
                    _simple_relpath(relpath, "smoke_recovery_artefact")
                    _require(relpath.startswith(rid + os.sep),
                             "smoke_recovery_artefact_outside_run:%s" % relpath)
                    raw = _read_bytes(os.path.join(smoke_root, relpath))
                    _require(type(file_row["size"]) is int and file_row["size"] == len(raw)
                             and _is_sha(file_row["sha256"]) and file_row["sha256"] == _sha(raw),
                             "smoke_recovery_artefact_bytes_ne:%s" % relpath)
    return True


def _validate_persisted_smoke_receipt(smoke_root, auth, manifest, *, require_live_lease):
    receipt, _receipt_sha = _read_json(os.path.join(smoke_root, "smoke_receipt.json"),
                                       exact_canonical=True)
    _require(isinstance(receipt, dict) and receipt.get("schema") == SMOKE_SCHEMA
             and receipt.get("status") == STATUS_PASS and receipt.get("source_authenticated") is True,
             "smoke_recovery_receipt_not_authenticated_pass")
    digest = contract.digest({k: v for k, v in receipt.items() if k != "smoke_receipt_digest"})
    _require(receipt.get("smoke_receipt_digest") == digest, "smoke_recovery_receipt_digest_ne")
    _require(receipt.get("authorization_digest") == auth["authorization_digest"],
             "smoke_recovery_receipt_auth_ne")
    expected_claim = os.path.join(auth["consumed_ledger_path"],
                                  "%s.consumed" % auth["authorization_digest"])
    _require(receipt.get("claim_path") == expected_claim
             and _read_bytes(expected_claim) == auth["authorization_digest"].encode("utf-8"),
             "smoke_recovery_consumed_claim_ne")
    _require(receipt.get("gmx_toolchain") == validate_cuda_toolchain_binding(manifest["gmx_toolchain"]),
             "smoke_recovery_toolchain_ne_manifest")
    _require(receipt.get("source_closure_digest") == manifest["source_closure_digest"]
             and receipt.get("tier2_energy_plan") == manifest["tier2_energy_plan"],
             "smoke_recovery_manifest_binding_ne_receipt")
    _validate_capacity_observation_record(receipt.get("pre_dispatch_capacity"),
                                          "smoke_recovery_pre_capacity", require_satisfied=True)
    _validate_post_run_footprint_record(receipt.get("post_run_footprint"), smoke_root)
    _rehash_receipt_artefact_rows(receipt, smoke_root)
    _lease_bytes_from_receipt(receipt, auth["authorization_digest"], require_live=require_live_lease)
    return receipt


def validate_smoke_tier2_terminal(smoke_root, expected_authorization_digest, *, require_live_lease=False):
    """Consumer-side validation of the terminal and both physical authority files it closes.

    The global lease file is intentionally absent after a successful return.  Its exact canonical owner body
    is therefore rehashed from the receipt and cross-bound to the terminal, while the receipt and package
    themselves are read and hashed from disk under their fixed root-relative locators.
    """
    import json
    _require(isinstance(smoke_root, str) and smoke_root.startswith("/")
             and smoke_root == os.path.realpath(smoke_root) and os.path.isdir(smoke_root)
             and not os.path.islink(smoke_root), "smoke_terminal_root_not_canonical_directory")
    _require(_is_sha(expected_authorization_digest), "smoke_terminal_expected_auth_digest_invalid")
    terminal_path = os.path.join(smoke_root, SMOKE_TIER2_TERMINAL_RELNAME)
    terminal, _terminal_sha = _read_json(terminal_path, exact_canonical=True)
    _require(isinstance(terminal, dict) and frozenset(terminal) == _TERMINAL_KEYS,
             "smoke_terminal_keys_ne")
    _require(terminal["schema"] == SMOKE_TIER2_TERMINAL_SCHEMA
             and terminal["status"] == SMOKE_TIER2_TERMINAL_STATUS,
             "smoke_terminal_identity_ne")
    _require(terminal["authorization_digest"] == expected_authorization_digest,
             "smoke_terminal_auth_digest_ne_expected")
    _require(_is_sha(terminal["resource_lease_sha256"]), "smoke_terminal_lease_sha_invalid")
    recomputed = contract.digest({k: v for k, v in terminal.items() if k != "terminal_digest"})
    _require(_is_sha(terminal["terminal_digest"]) and terminal["terminal_digest"] == recomputed,
             "smoke_terminal_digest_ne_recomputed")

    payloads = {}
    for key, relname in (("smoke_receipt", "smoke_receipt.json"),
                         ("tier2_package", "tier2_package.json")):
        row = terminal[key]
        _require(isinstance(row, dict) and frozenset(row) == _AUTHORITY_FILE_ROW_KEYS,
                 "smoke_terminal_authority_row_keys_ne:%s" % key)
        _require(row["relpath"] == relname and type(row["size"]) is int and row["size"] > 0
                 and _is_sha(row["sha256"]) and _is_sha(row["payload_digest"]),
                 "smoke_terminal_authority_row_invalid:%s" % key)
        path = os.path.join(smoke_root, relname)
        raw = _read_bytes(path)
        _require(len(raw) == row["size"] and _sha(raw) == row["sha256"],
                 "smoke_terminal_authority_bytes_ne:%s" % key)
        payload, payload_sha = _read_json(path, exact_canonical=True)
        _require(payload_sha == row["sha256"], "smoke_terminal_authority_json_sha_ne:%s" % key)
        payloads[key] = payload

    receipt, package = payloads["smoke_receipt"], payloads["tier2_package"]
    _require(isinstance(receipt, dict) and receipt.get("schema") == SMOKE_SCHEMA
             and receipt.get("status") == STATUS_PASS and receipt.get("source_authenticated") is True,
             "smoke_terminal_receipt_not_authenticated_pass")
    receipt_digest = contract.digest({k: v for k, v in receipt.items() if k != "smoke_receipt_digest"})
    _require(receipt.get("smoke_receipt_digest") == receipt_digest
             == terminal["smoke_receipt"]["payload_digest"],
             "smoke_terminal_receipt_payload_digest_ne")
    _require(receipt.get("authorization_digest") == expected_authorization_digest,
             "smoke_terminal_receipt_auth_digest_ne")
    lease = receipt.get("resource_lease")
    _require(isinstance(lease, dict) and frozenset(lease) == {"path", "body", "sha256"}
             and lease["path"] == GLOBAL_RESOURCE_EPOCH_CLAIM_PATH and _is_sha(lease["sha256"]),
             "smoke_terminal_receipt_lease_invalid")
    body = lease["body"]
    _require(isinstance(body, dict) and frozenset(body) == _LEASE_BODY_KEYS
             and body["schema"] == RESOURCE_LEASE_SCHEMA
             and body["authorization_digest"] == expected_authorization_digest
             and all(isinstance(body[k], str) and body[k] for k in ("hostname", "boot_id"))
             and type(body["owner_pid"]) is int and body["owner_pid"] > 0,
             "smoke_terminal_receipt_lease_body_invalid")
    lease_raw = json.dumps(body, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                           allow_nan=False).encode("utf-8")
    _require(_sha(lease_raw) == lease["sha256"] == terminal["resource_lease_sha256"],
             "smoke_terminal_lease_digest_ne")
    live_relation = _classify_global_lease_owner(lease)
    if require_live_lease:
        _require(live_relation == LEASE_EXACT_OWNER, "smoke_terminal_live_lease_ne_exact_owner")
    else:
        _require(live_relation in (LEASE_ABSENT, LEASE_DIFFERENT_VALID_OWNER),
                 "smoke_terminal_not_finalized_exact_owner_lease_still_held")

    import wp2_m3_tier2_package_v0_1 as tier2
    try:
        tier2.assert_frozen(package)
    except tier2.Tier2PackageError as exc:
        raise SmokeRunnerError("smoke_terminal_%s" % exc) from exc
    _require(package["package_outer_digest"] == terminal["tier2_package"]["payload_digest"],
             "smoke_terminal_package_payload_digest_ne")
    _require(package["smoke_receipt_digest"] == receipt_digest,
             "smoke_terminal_package_receipt_digest_ne")
    _require(package["toolchain"] == receipt.get("gmx_toolchain")
             and package["source_closure_digest"] == receipt.get("source_closure_digest")
             and package["stage2_source_closure_digest"] == receipt.get("stage2_source_closure_digest")
             and package["artefacts"] == receipt.get("tier2_stage_artefacts")
             and package["energy_plan"] == receipt.get("tier2_energy_plan"),
             "smoke_terminal_package_ne_receipt")
    return {"terminal": terminal, "smoke_receipt": receipt, "tier2_package": package}


def _load_recovery_authority(smoke_manifest_path, smoke_authorization_path):
    """Read the original one-shot authority without repeating any fresh-root or dispatch operation."""
    auth, _auth_sha = _read_bound_json_file(smoke_authorization_path)
    _require(isinstance(auth, dict) and frozenset(auth) == _AUTH_KEYS
             and auth.get("schema") == AUTH_SCHEMA and auth.get("status") == AUTH_STATUS
             and auth.get("action") == AUTH_ACTION,
             "smoke_recovery_authorization_identity_ne")
    _require(type(auth.get("max_executions")) is int and auth.get("max_executions") == 1,
             "smoke_recovery_max_executions_ne_1")
    recomputed = contract.digest({k: v for k, v in auth.items() if k != "authorization_digest"})
    _require(auth.get("authorization_digest") == recomputed, "smoke_recovery_authorization_digest_ne")
    manifest, manifest_sha = _read_bound_json_file(smoke_manifest_path)
    _require(manifest_sha == auth["smoke_manifest_sha256"], "smoke_recovery_manifest_sha_ne_auth")
    _require(isinstance(manifest, dict) and frozenset(manifest) == _MANIFEST_KEYS
             and manifest.get("schema") == MANIFEST_SCHEMA, "smoke_recovery_manifest_identity_ne")
    validate_authority_handoff(auth["authority_files"], manifest, auth)
    root = auth["authorized_smoke_root"]
    _require(isinstance(root, str) and root.startswith("/") and root == os.path.realpath(root)
             and os.path.isdir(root) and not os.path.islink(root),
             "smoke_recovery_root_not_canonical_directory")
    return auth, manifest, root


def _validate_persisted_tier2_package(smoke_root, receipt):
    import wp2_m3_tier2_package_v0_1 as tier2
    package, _package_sha = _read_json(os.path.join(smoke_root, "tier2_package.json"),
                                       exact_canonical=True)
    try:
        tier2.assert_frozen(package)
    except tier2.Tier2PackageError as exc:
        raise SmokeRunnerError("smoke_recovery_tier2_%s" % exc) from exc
    _require(package.get("smoke_receipt_digest") == receipt["smoke_receipt_digest"]
             and package.get("toolchain") == receipt.get("gmx_toolchain")
             and package.get("source_closure_digest") == receipt.get("source_closure_digest")
             and package.get("stage2_source_closure_digest") == receipt.get("stage2_source_closure_digest")
             and package.get("artefacts") == receipt.get("tier2_stage_artefacts")
             and package.get("energy_plan") == receipt.get("tier2_energy_plan"),
             "smoke_recovery_tier2_package_ne_receipt")
    for rid, stages in package["xvg_artefacts"].items():
        for stage_name, row in stages.items():
            _require(isinstance(row, dict) and frozenset(row) == {"relpath", "size", "sha256"},
                     "smoke_recovery_xvg_row_keys_ne:%s:%s" % (rid, stage_name))
            raw = _read_bytes(os.path.join(smoke_root, row["relpath"]))
            _require(len(raw) == row["size"] and _sha(raw) == row["sha256"],
                     "smoke_recovery_xvg_bytes_ne:%s:%s" % (rid, stage_name))
    return package


def inspect_smoke_recovery_state(smoke_manifest_path, smoke_authorization_path):
    """Classify a consumed smoke without executing, retrying, deleting, or creating any byte.

    A persisted authenticated smoke receipt is the sole boundary after which MD must never be repeated.
    Tier-2 output without a sealed package is reported for bounded human handling; it is not silently
    overwritten.  Only an already sealed Tier-2 package may proceed to the no-execution terminal finalizer.
    """
    auth, manifest, root = _load_recovery_authority(smoke_manifest_path, smoke_authorization_path)
    package_path = os.path.join(root, "tier2_package.json")
    terminal_path = os.path.join(root, SMOKE_TIER2_TERMINAL_RELNAME)
    package_exists = os.path.lexists(package_path)
    terminal_exists = os.path.lexists(terminal_path)
    _require(not terminal_exists or package_exists, "smoke_recovery_terminal_without_package")
    _require(not package_exists or (os.path.isfile(package_path) and not os.path.islink(package_path)),
             "smoke_recovery_package_not_regular")
    _require(not terminal_exists or (os.path.isfile(terminal_path) and not os.path.islink(terminal_path)),
             "smoke_recovery_terminal_not_regular")
    receipt = _validate_persisted_smoke_receipt(root, auth, manifest, require_live_lease=False)
    lease_relation = _classify_global_lease_owner(receipt["resource_lease"])
    old_lease_held = lease_relation == LEASE_EXACT_OWNER

    expected_xvgs = []
    for rid in [smoke_run_id(s) for s in contract.SMOKE_SEQUENCES]:
        for stage_name in TIER2_REFERENCE_STAGES:
            expected_xvgs.append(os.path.join(
                root, rid, manifest["tier2_energy_plan"]["runs"][rid]["stages"][stage_name]["xvg_relpath"]))
    present_xvgs = []
    for path in expected_xvgs:
        if os.path.lexists(path):
            _require(os.path.isfile(path) and not os.path.islink(path),
                     "smoke_recovery_xvg_not_regular:%s" % path)
            present_xvgs.append(path)

    package = None
    if package_exists:
        package = _validate_persisted_tier2_package(root, receipt)
    if terminal_exists:
        validated = validate_smoke_tier2_terminal(
            root, auth["authorization_digest"], require_live_lease=old_lease_held)
        _require(validated["smoke_receipt"] == receipt and validated["tier2_package"] == package,
                 "smoke_recovery_terminal_payload_ne_validated_context")
        state = RECOVERY_TERMINAL_LEASE_HELD if old_lease_held else RECOVERY_FINALIZED
    elif package_exists:
        _require(old_lease_held, "smoke_recovery_package_without_exact_owner_lease")
        state = RECOVERY_PACKAGE_PENDING_TERMINAL
    elif not present_xvgs:
        _require(old_lease_held, "smoke_recovery_receipt_without_exact_owner_lease")
        state = RECOVERY_TIER2_NOT_STARTED
    elif len(present_xvgs) < len(expected_xvgs):
        _require(old_lease_held, "smoke_recovery_partial_without_exact_owner_lease")
        state = RECOVERY_TIER2_PARTIAL
    else:
        _require(old_lease_held, "smoke_recovery_unsealed_outputs_without_exact_owner_lease")
        state = RECOVERY_TIER2_OUTPUTS_UNSEALED

    out = {"schema": RECOVERY_SCHEMA, "state": state,
           "authorization_digest": auth["authorization_digest"],
           "smoke_receipt_digest": receipt["smoke_receipt_digest"],
           "tier2_package_digest": package["package_outer_digest"] if package else None,
           "expected_tier2_xvg_count": len(expected_xvgs),
           "present_tier2_xvg_count": len(present_xvgs),
           "live_lease": old_lease_held,
           "smoke_rerun_permitted": False,
           "can_finalize_without_execution": state in (
               RECOVERY_PACKAGE_PENDING_TERMINAL, RECOVERY_TERMINAL_LEASE_HELD, RECOVERY_FINALIZED)}
    out["recovery_state_digest"] = contract.digest(out)
    return out


def _persist_terminal_for_completed_package(root, auth, receipt, package):
    terminal = {"schema": SMOKE_TIER2_TERMINAL_SCHEMA,
                "status": SMOKE_TIER2_TERMINAL_STATUS,
                "authorization_digest": auth["authorization_digest"],
                "resource_lease_sha256": receipt["resource_lease"]["sha256"],
                "smoke_receipt": _authority_file_row(
                    os.path.join(root, "smoke_receipt.json"), "smoke_receipt.json",
                    receipt["smoke_receipt_digest"]),
                "tier2_package": _authority_file_row(
                    os.path.join(root, "tier2_package.json"), "tier2_package.json",
                    package["package_outer_digest"])}
    terminal["terminal_digest"] = contract.digest(terminal)
    _persist_json_o_excl(os.path.join(root, SMOKE_TIER2_TERMINAL_RELNAME), terminal)
    return terminal


def finalize_smoke_tier2_recovery(smoke_manifest_path, smoke_authorization_path):
    """Explicit no-MD/no-Tier-2-execution finalizer for an already sealed package and live lease."""
    state = inspect_smoke_recovery_state(smoke_manifest_path, smoke_authorization_path)
    _require(state["can_finalize_without_execution"],
             "smoke_recovery_requires_execution_forbidden:%s" % state["state"])
    if state["state"] == RECOVERY_FINALIZED:
        return state
    auth, manifest, root = _load_recovery_authority(smoke_manifest_path, smoke_authorization_path)
    receipt = _validate_persisted_smoke_receipt(root, auth, manifest, require_live_lease=True)
    package = _validate_persisted_tier2_package(root, receipt)
    if state["state"] == RECOVERY_PACKAGE_PENDING_TERMINAL:
        _persist_terminal_for_completed_package(root, auth, receipt, package)
    validated = validate_smoke_tier2_terminal(root, auth["authorization_digest"], require_live_lease=True)
    _require(validated["smoke_receipt"] == receipt and validated["tier2_package"] == package,
             "smoke_recovery_final_terminal_ne_context")
    release_global_resource_lease(receipt["resource_lease"], auth["authorization_digest"])
    final_state = inspect_smoke_recovery_state(smoke_manifest_path, smoke_authorization_path)
    _require(final_state["state"] == RECOVERY_FINALIZED, "smoke_recovery_final_state_ne_released")
    return final_state


def run_smoke(smoke_manifest_path, smoke_authorization_path):
    """PUBLIC smoke entry -- STRICTLY two paths. The post-run evidence producer is FIXED here
    (`_fixed_transcript_producer`); there is no parameter through which a caller can supply transcripts.
    The same one-shot execution then runs the fixed 2x4 energy-menu/XVG producer, freezes the four GGG
    stage EDR anchors, and O_EXCL-persists ``tier2_package.json`` for prep.  The injectable smoke form lives
    in the private `_run_smoke_core` for mechanics tests only."""
    receipt = _run_smoke_core(smoke_manifest_path, smoke_authorization_path,
                              _fixed_transcript_producer)
    auth, _auth_sha = _read_bound_json_file(smoke_authorization_path)
    root = auth["authorized_smoke_root"]
    # Persist the completed smoke receipt before Tier-2.  If the fixed energy producer fails, recovery has
    # exact smoke evidence and the resource lease intentionally remains held.
    _persist_json_o_excl(os.path.join(root, "smoke_receipt.json"), receipt)
    # Local import avoids an import cycle: Tier-2 imports this module to reuse the exact trust primitives.
    import wp2_m3_tier2_package_v0_1 as tier2
    package = tier2.build_package(receipt, receipt["tier2_stage_artefacts"],
                                  receipt["gmx_toolchain"], receipt["source_closure_digest"])
    package = tier2.bind_edr_anchors_from_paths(package, root)
    tier2.assert_frozen(package)
    _persist_json_o_excl(os.path.join(root, "tier2_package.json"), package)
    terminal = _persist_terminal_for_completed_package(root, auth, receipt, package)
    validated = validate_smoke_tier2_terminal(root, auth["authorization_digest"], require_live_lease=True)
    _require(validated == {"terminal": terminal, "smoke_receipt": receipt, "tier2_package": package},
             "smoke_terminal_readback_ne")
    release_global_resource_lease(receipt["resource_lease"], auth["authorization_digest"])
    return {"smoke_receipt": receipt, "tier2_package": package, "terminal": terminal}
