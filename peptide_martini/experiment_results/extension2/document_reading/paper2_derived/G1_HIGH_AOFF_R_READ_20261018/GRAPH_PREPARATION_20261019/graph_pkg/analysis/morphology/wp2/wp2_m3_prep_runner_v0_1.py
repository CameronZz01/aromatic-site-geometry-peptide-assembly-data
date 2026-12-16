"""WP2 adapted-M3 PREPARATION RUNNER (CANDIDATE v0.1) -- P0-B Wave 2A.

ONE implementation for both halves: `half="B1"` is panel38 x s1-s3 and `half="B2"` is panel38 x s4-s6, each
exactly 114 runs. It reuses the Wave-0/Wave-1 mechanics unchanged (execution contract, typed bundle,
finite-stage core with its embedded command spy, Tier-1 parser, deployment gate) and adds only what is
specific to preparation:

  * the FINITE prep stage list packing -> EM -> NVT -> NPT -> production_grompp;
  * **production mdrun is FORBIDDEN** -- the stage list may not contain it, no argv may invoke `mdrun`
    against the production TPR, and the emitted receipt asserts `production_mdrun_count == 0`;
  * per-TPR binding of identity, adapted types, charges, masses, bead order, topology includes, the MDP,
    the seed, the cg_mono lineage, the actual NPT-final box, and the TPR-initial box cross-equality;
  * a 114-row TPR/box manifest -- the receipt schema Wave 2B's null runner and Wave 3's production manifests
    will consume.

The PUBLIC entry takes ONLY a manifest path + an authorization path; the executor and the post-run evidence
producer are FIXED inside. `_run_prep_core` is the PRIVATE injectable mechanics seam. Cluster values are
final-bind slots that FAIL CLOSED while unbound. It reads no scientific value (no aggregation, no kappa2,
no SASA, no H0, no per-frame F/D/P). Import, HOLD construction, and validation run no GROMACS; only the
later explicitly authorized public supervisor can dispatch the bound preparation commands.
"""
from __future__ import annotations

import base64
import concurrent.futures
import ctypes
import errno
import hashlib
import json
import os
import stat
import subprocess
import sys
import threading

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import wp2_m3_execution_contract_v0_1 as contract    # noqa: E402
import wp2_m3_execution_bundle_v0_1 as bundle_mod    # noqa: E402
import wp2_m3_finite_stage_core_v0_1 as core         # noqa: E402
import wp2_m3_tier1_parser_v0_1 as tier1             # noqa: E402
import wp2_m3_deployment_gate_v0_1 as gate           # noqa: E402
import wp2_m3_smoke_runner_v0_1 as smoke             # noqa: E402
import wp2_m3_bundle_plan_v0_1 as plan_mod           # noqa: E402
import wp2_m3_tier2_package_v0_1 as tier2            # noqa: E402
import wp2_m3_stage2_assets_v0_1 as assets           # noqa: E402
import wp2_m3_prep_physical_formats_v0_1 as physical # noqa: E402
import wp2_m3_prep_pack_v0_1 as prep_pack             # noqa: E402
import wp2_m3_prep_source_package_v0_1 as prep_source # noqa: E402
import wp2_m3_stable_cuda_jit_v0_1 as stable_cuda     # noqa: E402

PREP_RECEIPT_SCHEMA = "adapted-m3-preparation-receipt-v0.6"
PREP_AUTH_SCHEMA = "adapted-m3-preparation-authorization-v0.2"
PREP_MANIFEST_SCHEMA = "adapted-m3-preparation-manifest-v0.3"
STATUS_MECHANICS = "PREP_MECHANICS_TEST_ONLY"          # all the PRIVATE core may emit
# the PUBLIC status is HALF-SPECIFIC: B1 reaches a terminal PASS, B2 only a PHASE pass (common-null follows)
STATUS_BY_HALF = {"B1": "M3_B1_PREP_PASS", "B2": "M3_B2_PREPARATION_PHASE_PASS"}
PACKING_SEEDS = plan_mod.PACKING_SEED_FIELDS        # ("insert_seed", "genion_seed")
DYNAMICS_SEEDS = plan_mod.DYNAMICS_SEED_FIELDS      # velocity/nvt_ld/npt_ld/production_ld
FROZEN_SEED_LEDGER_DIGEST = plan_mod.EXPECTED_SEED_LEDGER_DIGEST
PRODUCTION_MDRUN_FORBIDDEN = True

PREP_HOLD_SCHEMA = "adapted-m3-preparation-manifest-hold-v0.1"
PREP_HOLD_STATUS = "M3_PREPARATION_HOLD_DENY_NO_EXECUTION"
PREP_USER_GO_SCHEMA = "adapted-m3-preparation-user-go-v0.1"
PREP_USER_GO_STATUS = "M3_PREPARATION_USER_GO_ISSUED"
PREP_USER_GO_DECISION = "GO"
PREP_AUTH_STATUS = "M3_PREPARATION_AUTHORIZATION_ISSUED"
PREP_TERMINAL_SCHEMA = "adapted-m3-preparation-terminal-v0.1"
PREP_TERMINAL_STATUS = {"B1": "M3_B1_PREP_TERMINAL_PASS",
                        "B2": "M3_B2_PREPARATION_PHASE_TERMINAL_PASS"}
PREP_NO_EXECUTION_FAILURE_SCHEMA = "adapted-m3-preparation-no-execution-failure-v0.1"
PREP_NO_EXECUTION_FAILURE_STATUS = "M3_PREPARATION_FAILED_NO_SUBCOMMAND_DISPATCHED"
PREP_SUBCOMMAND_FAILURE_SCHEMA = "adapted-m3-preparation-subcommand-failure-v0.2"
PREP_SUBCOMMAND_FAILURE_STATUS = "M3_PREPARATION_SUBCOMMAND_FAILED"
PREP_SUBCOMMAND_FAILURE_RELNAME = "subcommand_failure.json"
PREP_SUBCOMMAND_LEDGER_SCHEMA = "adapted-m3-preparation-subcommand-ledger-v0.1"
PREP_TPR_CLOSURE_SCHEMA = "adapted-m3-preparation-physical-tpr-closure-v0.2"
PREP_RUN_COMMAND_RECEIPT_SCHEMA = "adapted-m3-preparation-run-command-receipt-v0.3"
PREP_COMMAND_RECEIPTS_SCHEMA = "adapted-m3-preparation-command-receipts-v0.2"
PREP_FULL_EM_DIAGNOSTIC_ARCHIVE_RELNAME = physical.FULL_EM_DIAGNOSTIC_ARCHIVE_RELNAME
PREP_FULL_EM_DIAGNOSTIC_DIR_RELNAME = physical.FULL_EM_DIAGNOSTIC_DIR_RELNAME
PREP_CAPACITY_SCHEMA = "adapted-m3-preparation-capacity-policy-v0.1"
B2_NPT_GRO_BOUND_SCHEMA = "adapted-m3-b2-npt-gro-operational-acceptance-ceiling-v0.1"
B2_NPT_GRO_GATE_SCHEMA = "adapted-m3-b2-npt-gro-terminal-gate-v0.1"
PREP_RUNS_PER_LANE = contract.RUNS_PER_ARM // contract.LANES_PER_NODE
PREP_MECHANICS_ROOT = "<node>/m3_prep_mechanics_v0_8"

# Preparation is deliberately a different one-shot generation for each half.  These are final-bind
# locators, not defaults a caller may override.  The local mechanics can be reviewed while Tier-2 is
# UNBOUND, but no AUTH can be minted until all exact paths and Tier-2 bytes have been supplied.
PREP_AUTHORITY_ROOT_BY_HALF = {
    "B1": "<node>/m3_b1_prep_authority_v0_6",
    "B2": "<node>/m3_b2_prep_authority_v0_1",
}
PREP_CANDIDATE_ROOT_BY_HALF = {
    "B1": "<node>/m3_b1_prep_candidate_v0_6",
    "B2": "<node>/m3_b2_prep_candidate_v0_1",
}
PREP_FINAL_ROOT_BY_HALF = {
    "B1": "<node>/m3_b1_prep_v0_6",
    "B2": "<node>/m3_b2_prep_v0_1",
}
PREP_CONSUMED_LEDGER = "<node>/m3_prep_consumed_ledger_v0_1"
PREP_RECEIPT_RELNAME = "prep_receipt.json"
PREP_COMMAND_RECEIPTS_RELNAME = "command_receipts_114.json"
PREP_TERMINAL_PATH_BY_HALF = {
    "B1": "<node>/m3_b1_prep_terminal_v0_6.json",
    "B2": "<node>/m3_b2_prep_terminal_v0_1.json",
}
PREP_NO_EXECUTION_FAILURE_PATH_BY_HALF = {
    "B1": "<node>/m3_b1_prep_no_execution_failure_v0_6.json",
    "B2": "<node>/m3_b2_prep_no_execution_failure_v0_1.json",
}
_AUTH_RELPATH_BY_HALF = {half: "control/M3_%s_PREP_AUTHORIZATION_v0.1.json" % half
                         for half in ("B1", "B2")}
_MANIFEST_RELPATH_BY_HALF = {half: "control/M3_%s_PREP_MANIFEST_v0.1.json" % half
                             for half in ("B1", "B2")}
_HOLD_RELPATH_BY_HALF = {half: "control/M3_%s_PREP_MANIFEST_HOLD_v0.1.json" % half
                         for half in ("B1", "B2")}
_USER_GO_RELPATH_BY_HALF = {half: "control/M3_%s_PREP_USER_GO_v0.1.json" % half
                            for half in ("B1", "B2")}

_LOGICAL_TO_SUBCOMMANDS = {
    "packing": ("packing_prepare", "packing_editconf", "packing_monomer_grompp",
                "packing_monomer_mdrun", "packing_insert", "packing_solvate",
                "packing_ions_grompp", "packing_genion", "packing_select", "packing_promote",
                "packing_finalize"),
    "em": ("em_grompp", "em_mdrun"),
    "nvt": ("nvt_grompp", "nvt_mdrun"),
    "npt": ("npt_grompp", "npt_mdrun"),
    "production_grompp": ("production_grompp",),
}
PREP_SUBCOMMAND_ORDER = tuple(
    name for logical in contract.PREP_STAGES for name in _LOGICAL_TO_SUBCOMMANDS[logical])
_SUBCOMMAND_ROLE = {
    "packing_prepare": "helper", "packing_editconf": "editconf",
    "packing_monomer_grompp": "grompp", "packing_monomer_mdrun": "mdrun",
    "packing_insert": "insert-molecules", "packing_solvate": "solvate",
    "packing_ions_grompp": "grompp", "packing_genion": "genion",
    "packing_select": "select", "packing_promote": "helper",
    "packing_finalize": "helper", "em_grompp": "grompp", "em_mdrun": "mdrun",
    "nvt_grompp": "grompp", "nvt_mdrun": "mdrun", "npt_grompp": "grompp",
    "npt_mdrun": "mdrun", "production_grompp": "grompp",
}
_SUBCOMMAND_KEYS = frozenset({"name", "logical_stage", "argv", "env", "cwd",
                               "expected_outputs", "expected_rewrites", "stdin_text",
                               "stdout_relpath"})
_LANE_SPEC_KEYS = frozenset({"gpu_index", "run_ids"})
_FILE_ROW_KEYS = frozenset({"path", "size", "sha256"})
_SOURCE_ROW_KEYS = frozenset({"role", "relpath", "path", "size", "sha256"})
_AUTHORITY_ROW_KEYS = frozenset({"path", "relpath", "size", "sha256", "payload_digest"})
_JIT_ROW_KEYS = frozenset({"path", "size", "sha256", "payload_digest"})
_TIER2_BINDING_KEYS = frozenset({"smoke_root", "smoke_authorization_digest",
                                 "terminal_path", "terminal_size", "terminal_sha256",
                                 "terminal_digest", "package_path", "package_size",
                                 "package_sha256", "package_outer_digest", "edr_anchors",
                                 "throughput_digest", "min_ns_per_day", "max_ns_per_day"})
_CAPACITY_KEYS = frozenset({"schema", "scratch_path", "data_path", "scratch_bytes_required",
                            "data_bytes_required"})
_PREFLIGHT_KEYS = frozenset({"source_closure", "code_closure", "toolchain",
                             "source_activation", "source_jit_receipt", "toolchain_jit_receipt",
                             "stage2_activation_receipt_path", "stage2_activation_receipt_size",
                             "stage2_activation_receipt_sha256", "stage2_activation_receipt_digest",
                             "tier2_binding", "capacity"})
_MANIFEST_KEYS = frozenset({"schema", "half", "bundles", "tpr_rows", "lane_plan",
                            "subcommand_ledger", "launch_context", "preflight", "manifest_digest"})
_AUTH_KEYS = frozenset({"schema", "status", "action", "authorization_digest", "half",
                        "authorized_prep_root", "candidate_prep_root", "terminal_path",
                        "no_execution_failure_path", "stage2_attempt_id", "stage2_control_root",
                        "stage2_native_root", "prep_manifest_sha256", "manifest_hold_path",
                        "manifest_hold_sha256", "manifest_hold_digest", "user_go_path",
                        "user_go_sha256", "user_go_digest", "consumed_ledger_path",
                        "max_executions"})

# PRE-RUN plan row: identity + roles + expected relpaths + closure digests ONLY. Boxes and artefact SHAs are
# POST-RUN facts and may not appear here.
_PLAN_ROW_KEYS = frozenset({"execution_run_id", "sequence", "replicate", "plan_run_id", "shard_dir",
                            "md_tpr_relpath", "npt_gro_relpath", "adapted_types", "charges", "masses",
                            "mass_sources", "particle_roles", "bead_order", "topology_includes",
                            "mdp_sha256", "cg_mono_sha256"})


class PrepRunnerError(Exception):
    """Fail-closed refusal in the M3 preparation runner."""


def _require(cond, err):
    if not cond:
        raise PrepRunnerError(err)


def _delegate(fn, *a, **k):
    try:
        return fn(*a, **k)
    except (contract.ExecutionContractError, bundle_mod.ExecutionBundleError, core.FiniteStageError,
            tier1.Tier1ParserError, gate.DeploymentGateError, smoke.SmokeRunnerError,
            tier2.Tier2PackageError, physical.PrepPhysicalFormatError,
            prep_pack.PrepPackError, prep_source.PrepSourcePackageError) as exc:
        raise PrepRunnerError(str(exc)) from exc


def _is_sha(v):
    return isinstance(v, str) and len(v) == 64 and all(c in "0123456789abcdef" for c in v)


def _canonical_bytes(value):
    try:
        return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                          allow_nan=False).encode("utf-8")
    except (TypeError, ValueError) as exc:
        raise PrepRunnerError("canonical_json_invalid:%s" % exc) from exc


def _sha(raw):
    return hashlib.sha256(bytes(raw)).hexdigest()


def _digest(value):
    return _sha(_canonical_bytes(value))


def _canonical_file_bytes(value, *, final_lf=True):
    return _canonical_bytes(value) + (b"\n" if final_lf else b"")


def _json_pairs(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError("duplicate_json_key:%s" % key)
        out[key] = value
    return out


def _json_constant(token):
    raise ValueError("nonfinite_json_number:%s" % token)


def _read_nofollow(path):
    _require(isinstance(path, str) and path, "read_path_invalid")
    try:
        info = os.lstat(path)
    except OSError as exc:
        raise PrepRunnerError("read_path_missing:%s:%s" % (path, exc)) from exc
    _require(stat.S_ISREG(info.st_mode) and not stat.S_ISLNK(info.st_mode),
             "read_path_not_regular:%s" % path)
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    descriptor = os.open(path, flags)
    chunks = []
    try:
        while True:
            chunk = os.read(descriptor, 1024 * 1024)
            if not chunk:
                break
            chunks.append(chunk)
    finally:
        os.close(descriptor)
    return b"".join(chunks)


def _read_json_exact(path, *, final_lf):
    raw = _read_nofollow(path)
    if final_lf:
        _require(raw.endswith(b"\n") and not raw.endswith(b"\n\n"),
                 "json_final_lf_ne_exactly_one:%s" % path)
        body = raw[:-1]
    else:
        _require(not raw.endswith(b"\n"), "json_unexpected_final_lf:%s" % path)
        body = raw
    _require(b"\r" not in raw and not body.startswith(b"\xef\xbb\xbf"),
             "json_encoding_or_newline_invalid:%s" % path)
    try:
        value = json.loads(body.decode("utf-8"), object_pairs_hook=_json_pairs,
                           parse_constant=_json_constant)
    except Exception as exc:                                            # noqa: BLE001
        raise PrepRunnerError("json_unreadable:%s:%s" % (path, exc)) from exc
    _require(body == _canonical_bytes(value), "json_body_not_exact_canonical:%s" % path)
    return value, _sha(raw), len(raw)


def _fsync_dir(path):
    descriptor = os.open(path, os.O_RDONLY | getattr(os, "O_DIRECTORY", 0))
    try:
        os.fsync(descriptor)
    finally:
        os.close(descriptor)


def _persist_bytes_o_excl(path, raw, mode=0o600):
    _require(isinstance(raw, (bytes, bytearray)), "persist_raw_not_bytes")
    parent = os.path.dirname(path)
    _require(os.path.isdir(parent) and not os.path.islink(parent)
             and os.path.realpath(parent) == parent, "persist_parent_not_canonical:%s" % parent)
    flags = os.O_WRONLY | os.O_CREAT | os.O_EXCL | getattr(os, "O_NOFOLLOW", 0)
    try:
        descriptor = os.open(path, flags, mode)
    except FileExistsError as exc:
        raise PrepRunnerError("persist_target_exists:%s" % path) from exc
    try:
        view = memoryview(bytes(raw))
        while view:
            written = os.write(descriptor, view)
            _require(written > 0, "persist_short_write:%s" % path)
            view = view[written:]
        os.fsync(descriptor)
    finally:
        os.close(descriptor)
    _require(_read_nofollow(path) == bytes(raw), "persist_readback_ne:%s" % path)
    _fsync_dir(parent)
    return {"path": path, "size": len(raw), "sha256": _sha(raw)}


def _persist_json_o_excl(path, value, *, final_lf=False, mode=0o600):
    return _persist_bytes_o_excl(path, _canonical_file_bytes(value, final_lf=final_lf), mode)


def _canonical_absolute(path, where, *, must_exist=False, directory=None):
    _require(isinstance(path, str) and path.startswith("/") and os.path.normpath(path) == path,
             "%s_path_not_canonical_absolute" % where)
    if must_exist:
        _require(os.path.realpath(path) == path and os.path.exists(path), "%s_path_missing_or_realpath_ne" % where)
        if directory is True:
            _require(os.path.isdir(path) and not os.path.islink(path), "%s_not_directory" % where)
        elif directory is False:
            _require(os.path.isfile(path) and not os.path.islink(path), "%s_not_regular" % where)
    else:
        _require(os.path.realpath(path) == path, "%s_realpath_ne" % where)
    return path


def _validate_fresh_target(path, where, *, parent_must_exist=True):
    _canonical_absolute(path, where)
    _require(not os.path.lexists(path), "%s_not_fresh" % where)
    parent = os.path.dirname(path)
    if parent_must_exist:
        _canonical_absolute(parent, where + ":parent", must_exist=True, directory=True)
    return path


def _validate_file_row(row, where):
    _require(isinstance(row, dict) and frozenset(row) == _FILE_ROW_KEYS, "%s_file_row_keys_ne" % where)
    path = _canonical_absolute(row["path"], where, must_exist=True, directory=False)
    raw = _read_nofollow(path)
    _require(type(row["size"]) is int and row["size"] > 0 and len(raw) == row["size"],
             "%s_file_size_ne" % where)
    _require(_is_sha(row["sha256"]) and _sha(raw) == row["sha256"], "%s_file_sha_ne" % where)
    return raw


def _rehash_closure(rows, where):
    _require(isinstance(rows, list) and rows and rows == sorted(rows, key=lambda r: r.get("path", "")),
             "%s_rows_not_nonempty_sorted" % where)
    paths = []
    for index, row in enumerate(rows):
        _validate_file_row(row, "%s:%d" % (where, index))
        paths.append(row["path"])
    _require(len(paths) == len(set(paths)), "%s_duplicate_path" % where)
    return _digest(rows)


def _rehash_source_closure(rows):
    _require(isinstance(rows, list) and rows and rows == sorted(rows, key=lambda r: r.get("relpath", "")),
             "prep_source_rows_not_nonempty_sorted")
    rels, paths = [], []
    for index, row in enumerate(rows):
        _require(isinstance(row, dict) and frozenset(row) == _SOURCE_ROW_KEYS,
                 "prep_source_row_keys_ne:%d" % index)
        _require(isinstance(row["role"], str) and row["role"] in
                 ("wrapper", "mdp", "include", "initial_coordinate", "cg_mono",
                  "force_field", "packing", "other"),
                 "prep_source_role_invalid:%d" % index)
        _require(isinstance(row["relpath"], str) and row["relpath"]
                 and not row["relpath"].startswith("/") and ".." not in row["relpath"].split("/")
                 and "\\" not in row["relpath"] and "//" not in row["relpath"],
                 "prep_source_relpath_invalid:%d" % index)
        _validate_file_row({key: row[key] for key in _FILE_ROW_KEYS}, "prep_source:%s" % row["relpath"])
        if row["role"] == "wrapper":
            mode = os.lstat(row["path"]).st_mode
            _require(mode & 0o111 == 0o111 and mode & 0o222 == 0,
                     "prep_source_wrapper_not_readonly_executable")
        rels.append(row["relpath"]); paths.append(row["path"])
    _require(len(rels) == len(set(rels)) and len(paths) == len(set(paths)),
             "prep_source_duplicate_relpath_or_path")
    _require(sum(row["role"] == "wrapper" for row in rows) == 1,
             "prep_source_wrapper_ne_exactly_one")
    return _digest(rows)


def prep_action(half):
    _require(half in ("B1", "B2"), "half_invalid:%r" % (half,))
    return "EXECUTE_BOUND_M3_%s_PREPARATION_ONCE_NO_PRODUCTION_MDRUN" % half


def _strict_max_execution_one(value):
    _require(type(value) is int and value == 1, "prep_max_executions_ne_strict_int_1")
    return True


def fixed_prep_locators(half):
    _require(half in ("B1", "B2"), "half_invalid:%r" % (half,))
    authority = PREP_AUTHORITY_ROOT_BY_HALF[half]
    return {
        "authority_root": authority,
        "manifest_path": os.path.join(authority, _MANIFEST_RELPATH_BY_HALF[half]),
        "hold_path": os.path.join(authority, _HOLD_RELPATH_BY_HALF[half]),
        "user_go_path": os.path.join(authority, _USER_GO_RELPATH_BY_HALF[half]),
        "authorization_path": os.path.join(authority, _AUTH_RELPATH_BY_HALF[half]),
        "candidate_root": PREP_CANDIDATE_ROOT_BY_HALF[half],
        "final_root": PREP_FINAL_ROOT_BY_HALF[half],
        "terminal_path": PREP_TERMINAL_PATH_BY_HALF[half],
        "no_execution_failure_path": PREP_NO_EXECUTION_FAILURE_PATH_BY_HALF[half],
        "consumed_ledger_path": PREP_CONSUMED_LEDGER,
    }


def build_unbound_manifest_hold(half, code_closure):
    """A reviewable DENY object.  It intentionally carries no fake Tier-2 value and can never authorize.

    The four EDR anchors, terminal identity and measured throughput are temporal outputs of the real smoke.
    Their honest local state is therefore ``UNBOUND`` until the Tier-2 terminal physically exists.
    """
    _require(isinstance(code_closure, list) and code_closure
             and code_closure == sorted(code_closure, key=lambda row: row.get("path", "")),
             "hold_code_closure_empty_or_unsorted")
    paths = []
    for row in code_closure:
        _require(isinstance(row, dict) and frozenset(row) == _FILE_ROW_KEYS,
                 "hold_code_row_keys_ne")
        _require(type(row["size"]) is int and row["size"] > 0 and _is_sha(row["sha256"]),
                 "hold_code_row_invalid")
        _require(row["path"].startswith(PREP_MECHANICS_ROOT + os.sep)
                 and os.path.basename(row["path"]).endswith(".py"),
                 "hold_code_row_path_ne_fixed_mechanics_root")
        paths.append(row["path"])
    _require(len(paths) == len(set(paths)), "hold_code_closure_duplicate_path")
    tier2_slots = {"terminal_sha256": contract.UNBOUND, "terminal_digest": contract.UNBOUND,
                   "package_sha256": contract.UNBOUND, "package_outer_digest": contract.UNBOUND,
                   "edr_anchors": {name: contract.UNBOUND for name in tier2.EDR_ANCHORS},
                   "min_ns_per_day": contract.UNBOUND, "max_ns_per_day": contract.UNBOUND,
                   "throughput_digest": contract.UNBOUND}
    hold = {"schema": PREP_HOLD_SCHEMA, "status": PREP_HOLD_STATUS, "decision": "DENY",
            "half": half, "action": prep_action(half), "fixed_locators": fixed_prep_locators(half),
            "manifest": {"path": fixed_prep_locators(half)["manifest_path"],
                         "size": contract.UNBOUND, "sha256": contract.UNBOUND,
                         "payload_digest": contract.UNBOUND},
            "code_closure": list(code_closure), "tier2_final_bind": tier2_slots,
            "unbound_slots": ["tier2_terminal", "tier2_edr_anchors", "tier2_measured_throughput_R"],
            "blocking_reasons": ["REAL_GENERATION_2_TIER2_TERMINAL_NOT_BOUND",
                                 "PREP_USER_GO_NOT_ISSUED", "PREP_AUTH_NOT_ISSUED"]}
    hold["hold_digest"] = _digest(hold)
    return hold


def _validate_authority_row(row, expected_path, where):
    _require(isinstance(row, dict) and frozenset(row) == _AUTHORITY_ROW_KEYS,
             "%s_authority_row_keys_ne" % where)
    _require(row["path"] == expected_path and row["relpath"] == os.path.relpath(
        expected_path, os.path.dirname(os.path.dirname(expected_path))), "%s_authority_locator_ne" % where)
    _require(type(row["size"]) is int and row["size"] > 0 and _is_sha(row["sha256"])
             and _is_sha(row["payload_digest"]), "%s_authority_row_invalid" % where)
    return row


def _load_and_validate_authority_chain(manifest_path, authorization_path):
    auth, auth_sha, _auth_size = _read_json_exact(authorization_path, final_lf=True)
    _require(isinstance(auth, dict) and frozenset(auth) == _AUTH_KEYS, "prep_authorization_keys_ne")
    half = auth.get("half")
    _require(half in ("B1", "B2"), "prep_authorization_half_invalid")
    locators = fixed_prep_locators(half)
    _require(authorization_path == locators["authorization_path"], "prep_authorization_path_ne_fixed")
    _require(manifest_path == locators["manifest_path"], "prep_manifest_path_ne_fixed")
    _require(auth["schema"] == PREP_AUTH_SCHEMA and auth["status"] == PREP_AUTH_STATUS
             and auth["action"] == prep_action(half), "prep_authorization_identity_ne")
    _strict_max_execution_one(auth["max_executions"])
    unsigned = {key: value for key, value in auth.items() if key != "authorization_digest"}
    _require(_is_sha(auth["authorization_digest"]) and auth["authorization_digest"] == _digest(unsigned),
             "prep_authorization_digest_ne_recomputed")
    for key in ("authorized_prep_root", "candidate_prep_root", "terminal_path",
                "no_execution_failure_path", "consumed_ledger_path"):
        expected_key = {"authorized_prep_root": "final_root", "candidate_prep_root": "candidate_root",
                        "terminal_path": "terminal_path", "no_execution_failure_path":
                        "no_execution_failure_path", "consumed_ledger_path": "consumed_ledger_path"}[key]
        _require(auth[key] == locators[expected_key], "prep_authorization_locator_ne_fixed:%s" % key)
    _require(auth["manifest_hold_path"] == locators["hold_path"]
             and auth["user_go_path"] == locators["user_go_path"],
             "prep_authority_handoff_path_ne_fixed")
    manifest, manifest_sha, manifest_size = _read_json_exact(manifest_path, final_lf=True)
    _require(manifest_sha == auth["prep_manifest_sha256"], "prep_manifest_sha_ne_authorization")
    hold, hold_sha, hold_size = _read_json_exact(auth["manifest_hold_path"], final_lf=True)
    go, go_sha, go_size = _read_json_exact(auth["user_go_path"], final_lf=True)
    _require((hold_sha, hold.get("hold_digest")) ==
             (auth["manifest_hold_sha256"], auth["manifest_hold_digest"]),
             "prep_hold_ne_authorization")
    _require((go_sha, go.get("user_go_digest")) ==
             (auth["user_go_sha256"], auth["user_go_digest"]), "prep_user_go_ne_authorization")
    expected_hold_keys = {"schema", "status", "decision", "half", "action", "fixed_locators",
                          "manifest", "code_closure", "tier2_final_bind", "unbound_slots",
                          "blocking_reasons", "hold_digest"}
    _require(isinstance(hold, dict) and frozenset(hold) == expected_hold_keys,
             "prep_hold_keys_ne")
    _require(hold["schema"] == PREP_HOLD_SCHEMA and hold["status"] == PREP_HOLD_STATUS
             and hold["decision"] == "DENY" and hold["half"] == half
             and hold["action"] == prep_action(half) and hold["fixed_locators"] == locators,
             "prep_hold_identity_ne")
    _require(hold["hold_digest"] == _digest({k: v for k, v in hold.items() if k != "hold_digest"}),
             "prep_hold_digest_ne_recomputed")
    _require(hold["unbound_slots"] == [] and hold["blocking_reasons"] == ["EXPLICIT_USER_GO_REQUIRED"],
             "prep_hold_not_fully_bound_before_go")
    manifest_row = hold["manifest"]
    _require(manifest_row == {"path": manifest_path, "size": manifest_size, "sha256": manifest_sha,
                              "payload_digest": manifest.get("manifest_digest")},
             "prep_hold_manifest_binding_ne")
    expected_go_keys = {"schema", "status", "decision", "action", "half", "scope", "bindings",
                        "user_go_digest"}
    _require(isinstance(go, dict) and frozenset(go) == expected_go_keys, "prep_user_go_keys_ne")
    _require(go["schema"] == PREP_USER_GO_SCHEMA and go["status"] == PREP_USER_GO_STATUS
             and go["decision"] == PREP_USER_GO_DECISION and go["action"] == prep_action(half)
             and go["half"] == half, "prep_user_go_identity_ne")
    scope = {"preparation": True, "half": half, "runs": contract.RUNS_PER_ARM,
             "production_grompp": True, "production_mdrun": False, "formal_600ns_production": False,
             "common_null": False, "retry": False, "max_executions": 1}
    _require(go["scope"] == scope, "prep_user_go_scope_ne_exact")
    expected_bindings = {"manifest": manifest_row,
                         "manifest_hold": {"path": auth["manifest_hold_path"],
                                           "size": hold_size, "sha256": hold_sha,
                                           "payload_digest": hold["hold_digest"]},
                         "tier2_final_bind": hold["tier2_final_bind"],
                         "final_root": auth["authorized_prep_root"],
                         "candidate_root": auth["candidate_prep_root"],
                         "terminal_path": auth["terminal_path"],
                         "consumed_ledger_path": auth["consumed_ledger_path"]}
    _require(go["bindings"] == expected_bindings, "prep_user_go_bindings_ne_reviewed_hold")
    _require(go["user_go_digest"] == _digest({k: v for k, v in go.items()
                                               if k != "user_go_digest"}),
             "prep_user_go_digest_ne_recomputed")
    _require(go_size > 0 and auth_sha == _sha(_canonical_file_bytes(auth, final_lf=True)),
             "prep_authority_file_shape_invalid")
    return auth, manifest, hold, go


def _validate_tier2_and_stage2(preflight, auth, stage2_activation):
    binding = preflight["tier2_binding"]
    _require(isinstance(binding, dict) and frozenset(binding) == _TIER2_BINDING_KEYS,
             "prep_tier2_binding_keys_ne")
    for key in ("smoke_authorization_digest", "terminal_sha256", "terminal_digest", "package_sha256",
                "package_outer_digest", "throughput_digest"):
        _require(_is_sha(binding[key]), "prep_tier2_binding_digest_invalid:%s" % key)
    root = _canonical_absolute(binding["smoke_root"], "tier2_smoke_root", must_exist=True, directory=True)
    _require(binding["terminal_path"] == os.path.join(root, smoke.SMOKE_TIER2_TERMINAL_RELNAME)
             and binding["package_path"] == os.path.join(root, "tier2_package.json"),
             "prep_tier2_locator_ne_smoke_root")
    terminal_raw = _read_nofollow(binding["terminal_path"])
    package_raw = _read_nofollow(binding["package_path"])
    _require(type(binding["terminal_size"]) is int and binding["terminal_size"] == len(terminal_raw)
             and _sha(terminal_raw) == binding["terminal_sha256"], "prep_tier2_terminal_bytes_ne")
    _require(type(binding["package_size"]) is int and binding["package_size"] == len(package_raw)
             and _sha(package_raw) == binding["package_sha256"], "prep_tier2_package_bytes_ne")
    validated = _delegate(smoke.validate_smoke_tier2_terminal, root,
                          binding["smoke_authorization_digest"])
    terminal, package = validated["terminal"], validated["tier2_package"]
    _delegate(tier2.assert_frozen, package)
    _require(terminal["terminal_digest"] == binding["terminal_digest"]
             and package["package_outer_digest"] == binding["package_outer_digest"],
             "prep_tier2_payload_digest_ne_binding")
    _require(package["edr_anchors"] == binding["edr_anchors"], "prep_tier2_anchors_ne_binding")
    throughput = package["measured_throughput"]
    _require(throughput["throughput_digest"] == binding["throughput_digest"]
             and throughput["min_ns_per_day"] == binding["min_ns_per_day"]
             and throughput["max_ns_per_day"] == binding["max_ns_per_day"],
             "prep_tier2_throughput_ne_binding")
    # Correct recast: Tier-2 carries two source identities.  Preparation must compare Stage-2 to the
    # dedicated ``stage2_source_closure_digest`` field, never to the smoke wrapper/source closure field.
    stage2_digest = stage2_activation.get("source_closure_digest")
    _require(_is_sha(stage2_digest), "prep_stage2_source_closure_digest_invalid")
    _require(package["stage2_source_closure_digest"] == stage2_digest,
             "tier2_stage2_source_closure_ne_activation")
    _require(package["source_closure_digest"] != contract.UNBOUND,
             "tier2_smoke_source_closure_unbound")
    return {"terminal": terminal, "package": package,
            "stage2_source_closure_digest": stage2_digest}


def _validate_physical_capacity(capacity):
    _require(isinstance(capacity, dict) and frozenset(capacity) == _CAPACITY_KEYS,
             "prep_capacity_keys_ne")
    _require(capacity["schema"] == PREP_CAPACITY_SCHEMA, "prep_capacity_schema_ne")
    for key in ("scratch_bytes_required", "data_bytes_required"):
        _require(type(capacity[key]) is int and capacity[key] > 0, "prep_capacity_required_not_positive_int:%s" % key)
    observed, devices = {}, {}
    for label in ("scratch", "data"):
        path = _canonical_absolute(capacity[label + "_path"], "prep_%s_path" % label,
                                   must_exist=True, directory=True)
        stats = os.statvfs(path)
        observed[label] = stats.f_bavail * stats.f_frsize
        devices[label] = os.stat(path).st_dev
        _require(observed[label] >= capacity[label + "_bytes_required"],
                 "prep_%s_capacity_short" % label)
    same = devices["scratch"] == devices["data"]
    if same:
        _require(min(observed.values()) >= capacity["scratch_bytes_required"]
                 + capacity["data_bytes_required"], "prep_shared_device_combined_capacity_short")
    result = {"schema": PREP_CAPACITY_SCHEMA, "scratch_bytes_free": observed["scratch"],
              "data_bytes_free": observed["data"], "scratch_bytes_required":
              capacity["scratch_bytes_required"], "data_bytes_required": capacity["data_bytes_required"],
              "same_device": same, "scratch_st_dev": devices["scratch"],
              "data_st_dev": devices["data"]}
    result["capacity_observation_digest"] = _digest(result)
    return result


def _tier2_hold_projection(binding):
    return {"terminal_sha256": binding["terminal_sha256"],
            "terminal_digest": binding["terminal_digest"],
            "package_sha256": binding["package_sha256"],
            "package_outer_digest": binding["package_outer_digest"],
            "edr_anchors": binding["edr_anchors"],
            "min_ns_per_day": binding["min_ns_per_day"],
            "max_ns_per_day": binding["max_ns_per_day"],
            "throughput_digest": binding["throughput_digest"]}


def _load_stage2_activation(preflight, auth):
    path = preflight["stage2_activation_receipt_path"]
    raw = _read_nofollow(path)
    _require(type(preflight["stage2_activation_receipt_size"]) is int
             and len(raw) == preflight["stage2_activation_receipt_size"]
             and _sha(raw) == preflight["stage2_activation_receipt_sha256"],
             "prep_stage2_activation_bytes_ne_preflight")
    try:
        outer = json.loads(raw.decode("utf-8"), object_pairs_hook=_json_pairs,
                           parse_constant=_json_constant)
    except Exception as exc:                                            # noqa: BLE001
        raise PrepRunnerError("prep_stage2_activation_unreadable:%s" % exc) from exc
    _require(isinstance(outer, dict), "prep_stage2_activation_not_object")
    # The activated Stage-2 v0.1 receipt predates self-digest fields: its authority is the exact,
    # canonical, O_EXCL-written file itself.  Do not require a field which the physical activation
    # schema never emitted (and do not retrofit/modify the sealed receipt).  The prep manifest binds
    # both the file SHA and this independently recomputable canonical payload digest.
    _require(raw == _canonical_bytes(outer), "prep_stage2_activation_not_canonical_bytes")
    claimed = _digest(outer)
    _require(_is_sha(preflight["stage2_activation_receipt_digest"])
             and claimed == preflight["stage2_activation_receipt_digest"],
             "prep_stage2_activation_digest_ne_preflight")
    _require(outer.get("schema") == "adapted-m3-exact38-stage2-outer-receipt-v0.1"
             and outer.get("status") == "EXACT38_ASSET_BUILD_PASS"
             and outer.get("e2e") == "PASS", "prep_stage2_activation_not_pass")
    _require(outer.get("outer_receipt_path") == path,
             "prep_stage2_activation_path_ne_receipt")
    _require(outer.get("control_root") == auth["stage2_control_root"],
             "prep_stage2_control_root_ne_activation")
    _require(outer.get("native_itp_root") == auth["stage2_native_root"],
             "prep_stage2_native_root_ne_activation")
    registry, registry_sha, candidate = _delegate(smoke.load_bound_stage2_registry,
                                                   auth["stage2_control_root"])
    _require(candidate.get("attempt_id") == auth["stage2_attempt_id"],
             "stage2_attempt_id_ne_prep_authorization")
    _require(outer.get("attempt_id") == auth["stage2_attempt_id"],
             "stage2_outer_attempt_id_ne_prep_authorization")
    for key in ("source_closure_digest", "registry_json_sha256",
                "exact38_native_itp_manifest_golden"):
        _require(outer.get(key) == candidate.get(key), "stage2_outer_ne_candidate:%s" % key)
    return registry, registry_sha, outer


def _bind_packing_configs_to_stage2(manifest, auth, activation):
    """Bind every per-run packing config to the activated exact38 cg/ITP manifests before claim."""
    native_root = _canonical_absolute(auth["stage2_native_root"], "prep_stage2_native_root",
                                      must_exist=True, directory=True)
    manifests_root = os.path.join(native_root, "manifests")
    cg_path = os.path.join(manifests_root, "cg_mono_manifest.json")
    itp_path = os.path.join(manifests_root, "native_itp_manifest.json")
    cg_manifest, cg_sha = smoke._read_json(cg_path)
    itp_manifest, itp_sha = smoke._read_json(itp_path)
    expected_domain = set(plan_mod.CANONICAL_SEQUENCES)
    _require(isinstance(cg_manifest, dict) and set(cg_manifest) == expected_domain
             and isinstance(itp_manifest, dict) and set(itp_manifest) == expected_domain,
             "prep_stage2_manifest_domain_ne_exact38")
    _require(_delegate(assets.native_itp_manifest_golden, itp_manifest)
             == activation.get("exact38_native_itp_manifest_golden"),
             "prep_stage2_native_manifest_golden_ne_activation")
    for key, value in (("cg_mono_manifest_sha256", cg_sha),
                       ("native_itp_manifest_sha256", itp_sha)):
        if key in activation:
            _require(activation[key] == value, "prep_stage2_manifest_sha_ne_activation:%s" % key)
    config_digests = {}
    for rid, commands in manifest["subcommand_ledger"]["runs"].items():
        config_path = _flag_value(commands[0]["argv"], "--config", rid + ":stage2_config")
        config = _read_json_exact(config_path, final_lf=False)[0]
        sequence = config["sequence"]
        for role, configured, expected in (
                ("cg_mono", config["cg_mono"], cg_manifest[sequence]),
                ("native_itp", config["packing_assets"]["native_itp"], itp_manifest[sequence])):
            _require(configured["size"] == expected.get("size")
                     and configured["sha256"] == expected.get("sha256")
                     and configured["path"].startswith(native_root + os.sep)
                     and os.path.basename(configured["path"]) == os.path.basename(expected.get("path", "")),
                     "prep_config_%s_ne_stage2_manifest:%s" % (role, rid))
        for role, relpath in (("resolver", "resolver/m3_packing_resolver.json"),
                              ("coverage_receipt", "resolver/packing_coverage_receipt.json")):
            _require(config["packing_assets"][role]["path"] == os.path.join(native_root, relpath),
                     "prep_config_%s_locator_ne_stage2:%s" % (role, rid))
        config_digests[rid] = config["config_digest"]
    result = {"cg_mono_manifest_sha256": cg_sha, "native_itp_manifest_sha256": itp_sha,
              "n_configs": len(config_digests), "config_digests": config_digests}
    result["stage2_packing_config_binding_digest"] = _digest(result)
    return result


def _validate_jit_payload_row(row, where, digest_key):
    _require(isinstance(row, dict) and frozenset(row) == _JIT_ROW_KEYS,
             "%s_jit_row_keys_ne" % where)
    raw = _validate_file_row({key: row[key] for key in _FILE_ROW_KEYS}, where)
    try:
        value = json.loads(raw.decode("utf-8"), object_pairs_hook=_json_pairs,
                           parse_constant=_json_constant)
    except Exception as exc:                                            # noqa: BLE001
        raise PrepRunnerError("%s_jit_json_unreadable:%s" % (where, exc)) from exc
    _require(isinstance(value, dict) and value.get(digest_key) == row["payload_digest"]
             and _is_sha(row["payload_digest"]), "%s_jit_payload_digest_ne" % where)
    return value


def _validate_physical_jit_chain(preflight, source_digest, toolchain):
    activation = _validate_jit_payload_row(preflight["source_activation"],
                                           "prep_source_activation", "activation_digest")
    source_jit = _validate_jit_payload_row(preflight["source_jit_receipt"],
                                           "prep_source_jit", "receipt_digest")
    toolchain_jit = _validate_jit_payload_row(preflight["toolchain_jit_receipt"],
                                              "prep_toolchain_jit", "receipt_digest")
    closure = source_jit.get("runner_source_closure")
    _require(isinstance(closure, dict) and closure.get("files") == preflight["source_closure"]
             and closure.get("closure_digest") == source_digest,
             "prep_source_jit_closure_ne_manifest")
    _require(activation.get("source_closure_digest") in (None, source_digest)
             and activation.get("closure_digest") in (None, source_digest),
             "prep_source_activation_closure_ne_manifest")
    binding = (toolchain_jit.get("toolchain") or {}).get("binding")
    fields = (toolchain_jit.get("toolchain") or {}).get("build_fields")
    _require(isinstance(binding, dict) and isinstance(fields, dict),
             "prep_toolchain_jit_shape_ne")
    for key in ("gmxrc_path", "gmxrc_sha256", "gmx_realpath", "gmx_binary_sha256",
                "gromacs_version", "gmx_version_transcript_path", "gmx_version_transcript_sha256",
                "gmx_version_argv", "gmx_version_rc"):
        _require(binding.get(key) == toolchain.get(key), "prep_toolchain_jit_binding_ne:%s" % key)
    for key in ("gpu_support", "mpi_library", "precision", "simd"):
        _require(fields.get(key) == toolchain.get(key), "prep_toolchain_jit_build_field_ne:%s" % key)
    return {"source_activation_digest": activation["activation_digest"],
            "source_jit_receipt_digest": source_jit["receipt_digest"],
            "toolchain_jit_receipt_digest": toolchain_jit["receipt_digest"]}


def validate_prep_manifest(manifest, auth, hold):
    _require(isinstance(manifest, dict) and frozenset(manifest) == _MANIFEST_KEYS,
             "prep_manifest_keys_ne")
    half = auth["half"]
    _require(manifest["schema"] == PREP_MANIFEST_SCHEMA and manifest["half"] == half,
             "prep_manifest_identity_ne")
    _require(_is_sha(manifest["manifest_digest"])
             and manifest["manifest_digest"] == _digest({k: v for k, v in manifest.items()
                                                          if k != "manifest_digest"}),
             "prep_manifest_digest_ne_recomputed")
    bundles = manifest["bundles"]
    expected = _delegate(contract.enumerate_arm, half)
    _require(isinstance(bundles, list) and [bun.get("run_id") for bun in bundles] == expected,
             "prep_manifest_bundle_order_ne_canonical")
    for bun in bundles:
        _require(bun.get("kind") == "prep" and bun.get("arm") == half,
                 "prep_manifest_bundle_identity_ne:%s" % bun.get("run_id"))
        _delegate(bundle_mod.assert_executable, bun)
    assert_no_production_mdrun(bundles)
    rows = manifest["tpr_rows"]
    plan_index = load_frozen_plan_index()
    _require(isinstance(rows, list) and [row.get("execution_run_id") for row in rows] == expected,
             "prep_manifest_row_order_ne_canonical")
    for row in rows:
        validate_plan_row(row, plan_index["index"])
    lane_summary = validate_static_prep_lane_plan(half, manifest["lane_plan"], bundles)
    launch = manifest["launch_context"]
    _require(isinstance(launch, dict) and frozenset(launch) == {"node_binding", "fresh_roots"}
             and launch["fresh_roots"] is True, "prep_launch_context_ne")
    _delegate(gate.validate_node_binding, launch["node_binding"])
    for bun in bundles:
        _require(bun["resource_slot"]["node"] == launch["node_binding"]["hostname"],
                 "prep_bundle_slot_node_ne_live_binding:%s" % bun["run_id"])
    preflight = manifest["preflight"]
    _require(isinstance(preflight, dict) and frozenset(preflight) == _PREFLIGHT_KEYS,
             "prep_preflight_keys_ne")
    source_digest = _rehash_source_closure(preflight["source_closure"])
    code_digest = _rehash_closure(preflight["code_closure"], "prep_code_closure")
    _require(hold["code_closure"] == preflight["code_closure"], "prep_hold_code_closure_ne_manifest")
    _require(hold["tier2_final_bind"] == _tier2_hold_projection(preflight["tier2_binding"]),
             "prep_hold_tier2_binding_ne_manifest")
    toolchain = _delegate(smoke.revalidate_cuda_toolchain_record, preflight["toolchain"])
    jit_summary = _validate_physical_jit_chain(preflight, source_digest, toolchain)
    ledger_summary = validate_prep_subcommand_ledger(
        half, manifest["subcommand_ledger"], bundles, preflight["source_closure"], toolchain,
        auth["candidate_prep_root"])
    return {"plan_index": plan_index, "source_closure_digest": source_digest,
            "code_closure_digest": code_digest, "toolchain": toolchain,
            "lane_summary": lane_summary, "ledger_summary": ledger_summary,
            "jit_summary": jit_summary}


def _preclaim_physical_gate(manifest_path, authorization_path):
    """Every deterministic, physical, JIT, live, freshness and capacity check before max1 is consumed."""
    auth, manifest, hold, go = _load_and_validate_authority_chain(manifest_path, authorization_path)
    summary = validate_prep_manifest(manifest, auth, hold)
    registry, registry_sha, activation = _load_stage2_activation(manifest["preflight"], auth)
    bind_plan_rows_to_stage2_registry(manifest["tpr_rows"], summary["plan_index"]["index"], registry)
    stage2_packing = _bind_packing_configs_to_stage2(manifest, auth, activation)
    tier2_context = _validate_tier2_and_stage2(manifest["preflight"], auth, activation)
    node_binding = manifest["launch_context"]["node_binding"]
    data_path = manifest["preflight"]["capacity"]["data_path"]
    live = _delegate(smoke.validate_live_node_binding, node_binding, data_path,
                     auth["candidate_prep_root"])
    _require(live["active_opposite_epoch"] is False, "prep_active_opposite_epoch_preclaim")
    capacity = _validate_physical_capacity(manifest["preflight"]["capacity"])
    for key, path in (("candidate_root", auth["candidate_prep_root"]),
                      ("final_root", auth["authorized_prep_root"]),
                      ("terminal", auth["terminal_path"]),
                      ("no_execution_failure", auth["no_execution_failure_path"])):
        _validate_fresh_target(path, "prep_%s" % key)
    ledger = auth["consumed_ledger_path"]
    _canonical_absolute(os.path.dirname(ledger), "prep_consumed_ledger_parent",
                        must_exist=True, directory=True)
    if os.path.lexists(ledger):
        _canonical_absolute(ledger, "prep_consumed_ledger", must_exist=True, directory=True)
    claim_path = os.path.join(ledger, "%s.consumed" % auth["authorization_digest"])
    _require(not os.path.lexists(claim_path), "prep_authorization_already_consumed")
    _require(go["bindings"]["tier2_final_bind"] == hold["tier2_final_bind"],
             "prep_go_tier2_ne_hold")
    summary.update({"auth": auth, "manifest": manifest, "hold": hold, "go": go,
                    "registry_sha": registry_sha, "activation": activation,
                    "stage2_packing": stage2_packing,
                    "tier2": tier2_context, "live_node": live, "capacity": capacity})
    return summary


def assert_no_production_mdrun(bundles):
    """Preparation may GROMPP the production TPR but must never RUN it: `production_mdrun` may not appear in
    any stage list, and no argv may invoke mdrun."""
    for bun in bundles:
        names = [s["name"] for s in bun["stages"]]
        _require("production_mdrun" not in names, "production_mdrun_stage_present:%s" % bun["run_id"])
        for stage in bun["stages"]:
            argv = stage["argv"]
            # a shell wrapper (`bash -lc "gmx mdrun ..."`) must not smuggle mdrun past a token check
            _require(not any(("mdrun" in token) for token in argv),
                     "production_mdrun_argv_present:%s:%s" % (bun["run_id"], stage["name"]))
            _require(argv[0] not in ("bash", "sh", "/bin/bash", "/bin/sh", "zsh", "env"),
                     "prep_stage_uses_shell_wrapper:%s:%s" % (bun["run_id"], stage["name"]))
    return True


def _flag_value(argv, flag, where):
    _require(isinstance(argv, list) and argv.count(flag) == 1, "%s_flag_ne_exactly_one:%s" % (where, flag))
    index = argv.index(flag)
    _require(index + 1 < len(argv), "%s_flag_value_missing:%s" % (where, flag))
    return argv[index + 1]


def _simple_relpath(value, where):
    _require(isinstance(value, str) and value and not value.startswith("/") and "\\" not in value
             and ".." not in value.split("/") and "//" not in value,
             "%s_relpath_invalid" % where)
    return value


def validate_static_prep_lane_plan(half, lane_plan, bundles):
    """The only preparation parallelism: three immutable lane rosters, 38 runs per lane, GPUs 0/1/2.

    Flattening lane keys in sorted order must reproduce the canonical half roster byte-for-byte.  This is a
    fixed partition, not a queue and not a scheduler; no worker may steal or migrate a run.
    """
    _require(isinstance(lane_plan, dict) and len(lane_plan) == contract.LANES_PER_NODE,
             "prep_lane_plan_ne_3")
    _require(isinstance(bundles, list) and len(bundles) == contract.RUNS_PER_ARM,
             "prep_lane_bundles_ne_114")
    by_id = {bun.get("run_id"): bun for bun in bundles}
    _require(len(by_id) == contract.RUNS_PER_ARM, "prep_lane_bundle_ids_not_unique")
    flat, gpus = [], []
    for lane_index, (lane_name, spec) in enumerate(sorted(lane_plan.items())):
        _require(isinstance(lane_name, str) and lane_name == "lane%d" % lane_index,
                 "prep_lane_name_ne_canonical:%s" % lane_name)
        _require(isinstance(spec, dict) and frozenset(spec) == _LANE_SPEC_KEYS,
                 "prep_lane_spec_keys_ne:%s" % lane_name)
        _require(type(spec["gpu_index"]) is int and spec["gpu_index"] == lane_index,
                 "prep_lane_gpu_ne_lane:%s" % lane_name)
        runs = spec["run_ids"]
        _require(isinstance(runs, list) and len(runs) == PREP_RUNS_PER_LANE,
                 "prep_lane_runs_ne_38:%s" % lane_name)
        for rid in runs:
            _require(rid in by_id, "prep_lane_unknown_run:%s" % rid)
            slot = by_id[rid].get("resource_slot")
            _require(isinstance(slot, dict) and slot.get("lane") == lane_index
                     and slot.get("gpu_index") == lane_index and slot.get("ntomp") == contract.NTOMP,
                     "prep_bundle_slot_ne_static_lane:%s" % rid)
        flat.extend(runs); gpus.append(spec["gpu_index"])
    expected = _delegate(contract.enumerate_arm, half)
    _require(len(set(flat)) == len(flat), "prep_lane_roster_duplicate_run_id")
    _require(flat == expected, "prep_lane_roster_ne_canonical_half")
    _require(gpus == list(range(contract.GPUS_PER_NODE)), "prep_lane_gpus_ne_0_1_2")
    return {"lanes": contract.LANES_PER_NODE, "runs_per_lane": PREP_RUNS_PER_LANE,
            "gpus": gpus, "runs": len(flat)}


def _validate_mdrun_resource(command, bundle, where, phase):
    argv, env, slot = command["argv"], command["env"], bundle["resource_slot"]
    expected_tpr = {"em": "em.tpr", "nvt": "nvt.tpr", "npt": "npt.tpr"}[phase]
    expected_deffnm = {"em": "em", "nvt": "nvt", "npt": "npt"}[phase]
    _require(_flag_value(argv, "-s", where) == expected_tpr, "%s_tpr_ne_dataflow" % where)
    _require(_flag_value(argv, "-deffnm", where) == expected_deffnm, "%s_deffnm_ne_dataflow" % where)
    if phase == "em":
        _require(env.get("CUDA_VISIBLE_DEVICES") == "", "%s_em_cuda_visible_ne_empty" % where)
        _require(env.get("OMP_NUM_THREADS") == "1", "%s_em_omp_threads_ne_one" % where)
        _require(argv == [argv[0], "mdrun", "-deffnm", "em", "-s", "em.tpr",
                          "-nb", "cpu", "-reprod", "-ntmpi", "1", "-ntomp", "1"],
                 "%s_em_mdrun_not_exact_smoke_cpu_seam" % where)
        for forbidden in ("-bonded", "-gpu_id", "-pin", "-pinoffset", "-pinstride"):
            _require(forbidden not in argv, "%s_em_mdrun_forbidden_flag:%s" % (where, forbidden))
        return True
    _require(env.get("CUDA_VISIBLE_DEVICES") == str(slot["gpu_index"]),
             "%s_cuda_visible_devices_ne_slot" % where)
    _require(env.get("OMP_NUM_THREADS") == str(contract.NTOMP), "%s_omp_threads_ne_contract" % where)
    for flag, expected in (("-ntmpi", "1"), ("-ntomp", str(contract.NTOMP)), ("-pin", "on"),
                           ("-pinoffset", str(slot["lane"] * contract.NTOMP))):
        _require(_flag_value(argv, flag, where) == expected,
                 "%s_resource_flag_ne:%s" % (where, flag))
    _require(_flag_value(argv, "-gpu_id", where) == "0", "%s_gpu_id_ne_local_zero" % where)
    _require(_flag_value(argv, "-nb", where) == "gpu"
             and _flag_value(argv, "-bonded", where) == "gpu", "%s_gpu_offload_ne" % where)
    _require("-reprod" not in argv, "%s_reprod_forbidden_on_gpu_phase" % where)
    return True


def _validate_grompp_dataflow(command, source_by_path, bundle, where, phase, prior_outputs):
    argv = command["argv"]
    _require("-maxwarn" not in argv and "--maxwarn" not in argv, "%s_maxwarn_forbidden" % where)
    mdp_path = _flag_value(argv, "-f", where)
    _require(mdp_path in source_by_path and source_by_path[mdp_path]["role"] == "mdp",
             "%s_mdp_not_physical_source" % where)
    mdp_row = source_by_path[mdp_path]
    _require(bundle["mdp_closure"].get(mdp_row["relpath"]) == mdp_row["sha256"],
             "%s_mdp_ne_bundle_closure" % where)
    coord = _simple_relpath(_flag_value(argv, "-c", where), where + ":coord")
    expected_coord = {"em": "system.gro", "nvt": "em.gro", "npt": "nvt.gro",
                      "production": "npt.gro"}[phase]
    _require(coord == expected_coord and coord in prior_outputs, "%s_coord_ne_frozen_dataflow" % where)
    top = _simple_relpath(_flag_value(argv, "-p", where), where + ":topology")
    _require(top == "topol.top", "%s_topology_ne_topol_top" % where)
    out = _simple_relpath(_flag_value(argv, "-o", where), where + ":tpr")
    expected_out = {"em": "em.tpr", "nvt": "nvt.tpr", "npt": "npt.tpr",
                    "production": "md.tpr"}[phase]
    _require(out == expected_out and out in command["expected_outputs"], "%s_tpr_output_ne" % where)
    if phase in ("nvt", "npt"):
        _require(_flag_value(argv, "-r", where) == "em.gro", "%s_restraint_ne_em_gro" % where)
    else:
        _require("-r" not in argv, "%s_restraint_forbidden" % where)
    if phase in ("npt", "production"):
        expected_cpt = "nvt.cpt" if phase == "npt" else "npt.cpt"
        _require(_flag_value(argv, "-t", where) == expected_cpt and expected_cpt in prior_outputs,
                 "%s_checkpoint_ne_dataflow" % where)
    if phase in ("nvt", "npt", "production"):
        _require(_flag_value(argv, "-n", where) == "index.ndx", "%s_index_ne_index_ndx" % where)
    return mdp_row


def validate_prep_subcommand_ledger(half, ledger, bundles, source_rows, toolchain, candidate_root):
    """Expand the five logical stages into eighteen exact direct subprocesses per run.

    Packing is not an opaque shell: all six grompp and four mdrun calls (including monomer conditioning)
    have their own argv/env/cwd/input/output ledger row.  The three
    helper calls are byte-bound, non-GROMACS filesystem/receipt operations only.
    """
    _require(isinstance(ledger, dict) and frozenset(ledger) ==
             {"schema", "half", "runs", "ledger_digest"}, "prep_subcommand_ledger_keys_ne")
    _require(ledger["schema"] == PREP_SUBCOMMAND_LEDGER_SCHEMA and ledger["half"] == half,
             "prep_subcommand_ledger_identity_ne")
    _require(ledger["ledger_digest"] == _digest({k: v for k, v in ledger.items()
                                                 if k != "ledger_digest"}),
             "prep_subcommand_ledger_digest_ne")
    expected = _delegate(contract.enumerate_arm, half)
    runs = ledger["runs"]
    _require(isinstance(runs, dict) and list(runs) == expected,
             "prep_subcommand_run_order_ne_canonical")
    by_id = {bun["run_id"]: bun for bun in bundles}
    _require(list(by_id) == expected, "prep_bundle_order_ne_canonical_for_ledger")
    source_by_path = {row["path"]: row for row in source_rows}
    wrappers = [row for row in source_rows if row["role"] == "wrapper"]
    _require(len(wrappers) == 1, "prep_wrapper_source_ne_exactly_one")
    wrapper = wrappers[0]["path"]
    gmx = _delegate(smoke.validate_bound_toolchain_record, toolchain)["gmx_realpath"]
    frozen_index = load_frozen_plan_index()["index"]
    for rid in expected:
        bun = by_id[rid]
        commands = runs[rid]
        _require(isinstance(commands, list) and [row.get("name") for row in commands]
                 == list(PREP_SUBCOMMAND_ORDER), "prep_subcommand_order_ne:%s" % rid)
        _require(len(commands) == 18, "prep_subcommand_count_ne_18:%s" % rid)
        logical_by_name = {name: logical for logical, names in _LOGICAL_TO_SUBCOMMANDS.items()
                           for name in names}
        _require(commands[0]["argv"][0] == wrapper,
                 "prep_packing_helper_ne_bound_wrapper:%s" % rid)
        config_path = _flag_value(commands[0]["argv"], "--config", rid + ":packing_config")
        config_source = source_by_path.get(config_path)
        _require(isinstance(config_source, dict) and config_source["role"] == "packing",
                 "prep_packing_config_not_physical_source:%s" % rid)
        config = _read_json_exact(config_path, final_lf=False)[0]
        _delegate(prep_pack.validate_config, config, rehash_physical=False)
        _require(config["execution_run_id"] == rid
                 and config["sequence"] == bun["sequence"]
                 and config["replicate"] == bun["replicate"]
                 and config["work_root"] == os.path.join(candidate_root, rid),
                 "prep_packing_config_run_binding_ne:%s" % rid)
        frozen = frozen_index[(bun["sequence"], bun["replicate"])]
        expected_seeds = dict(frozen["packing_seeds"]); expected_seeds.update(frozen["dynamics_seeds"])
        _require(config["six_seeds"] == expected_seeds,
                 "prep_packing_config_six_seeds_ne_frozen:%s" % rid)
        referenced = [config["cg_mono"], *config["packing_assets"].values(),
                      *config["topology_includes"], *config["mdp_files"].values()]
        for item in referenced:
            source = source_by_path.get(item["path"])
            _require(isinstance(source, dict)
                     and all(source[key] == item[key] for key in ("size", "sha256")),
                     "prep_packing_config_reference_ne_source_closure:%s:%s" %
                     (rid, item["path"]))
        expected_mdp_closure = {item["relpath"]: item["sha256"]
                                for item in config["mdp_files"].values()}
        _require(bun["mdp_closure"] == expected_mdp_closure,
                 "prep_bundle_mdp_closure_ne_config:%s" % rid)
        base_env = commands[0]["env"]
        _require(base_env == stable_cuda.EXECUTION_ENV,
                 "prep_base_env_ne_stable_cuda_execution_env:%s" % rid)
        expected_commands = _delegate(
            prep_source.render_subcommands, config=config, config_path=config_path,
            helper_path=wrapper, gmx_realpath=gmx, lane=bun["resource_slot"]["lane"],
            base_env=base_env)
        _require(commands == expected_commands, "prep_subcommand_ledger_ne_exact_renderer:%s" % rid)
        prior_outputs = set()
        for index, command in enumerate(commands):
            name = PREP_SUBCOMMAND_ORDER[index]
            where = "%s:%s" % (rid, name)
            _require(isinstance(command, dict) and frozenset(command) == _SUBCOMMAND_KEYS,
                     "prep_subcommand_keys_ne:%s" % where)
            _require(command["name"] == name and command["logical_stage"] == logical_by_name[name],
                     "prep_subcommand_logical_role_ne:%s" % where)
            _delegate(contract.assert_argv_clean, command["argv"])
            _delegate(contract.assert_env_clean, command["env"])
            expected_cwd = os.path.join(candidate_root, rid)
            _require(command["cwd"] == expected_cwd, "prep_subcommand_cwd_ne_candidate_run:%s" % where)
            outputs = command["expected_outputs"]
            _require(isinstance(outputs, list) and outputs == sorted(outputs) and outputs
                     and len(outputs) == len(set(outputs)), "prep_subcommand_outputs_invalid:%s" % where)
            rewrites = command["expected_rewrites"]
            _require(isinstance(rewrites, list) and rewrites == sorted(rewrites)
                     and len(rewrites) == len(set(rewrites)) and not set(outputs) & set(rewrites),
                     "prep_subcommand_rewrites_invalid:%s" % where)
            for rel in outputs:
                _simple_relpath(rel, where + ":output")
            for rel in rewrites:
                _simple_relpath(rel, where + ":rewrite")
            _require(command["stdin_text"] is None or isinstance(command["stdin_text"], str),
                     "prep_subcommand_stdin_ne_null_or_text:%s" % where)
            _require(command["stdout_relpath"] is None
                     or command["stdout_relpath"] in outputs,
                     "prep_subcommand_stdout_relpath_ne_declared_output:%s" % where)
            argv = command["argv"]
            _require(argv[0] not in ("bash", "sh", "/bin/bash", "/bin/sh", "zsh", "env"),
                     "prep_subcommand_shell_wrapper:%s" % where)
            role = _SUBCOMMAND_ROLE[name]
            if role == "helper":
                _require(argv[0] == wrapper, "prep_helper_argv0_ne_bound:%s" % where)
            else:
                _require(argv[:2] == [gmx, role],
                         "prep_gmx_subcommand_ne_bound_binary:%s" % where)
            if name in ("em_grompp", "nvt_grompp", "npt_grompp", "production_grompp"):
                phase = {"em_grompp": "em", "nvt_grompp": "nvt", "npt_grompp": "npt",
                         "production_grompp": "production"}[name]
                _validate_grompp_dataflow(command, source_by_path, bun, where, phase,
                                           prior_outputs)
            if name in ("em_mdrun", "nvt_mdrun", "npt_mdrun"):
                _validate_mdrun_resource(command, bun, where, name.split("_", 1)[0])
            prior_outputs.update(outputs); prior_outputs.update(rewrites)
        _require({"system.gro", "topol.top", "index.ndx", "packing_receipt.json"}
                 <= {rel for command in commands for rel in command["expected_outputs"]},
                 "prep_packing_required_outputs_missing:%s" % rid)
        _require("md.tpr" in commands[-1]["expected_outputs"], "prep_production_tpr_missing:%s" % rid)
        _require(not any("mdrun" in token for token in commands[-1]["argv"]),
                 "prep_production_mdrun_smuggled:%s" % rid)
    return {"runs": len(expected), "subcommands_per_run": 18,
            "subcommands_total": 18 * len(expected), "grompp_mdrun_per_run": 10,
            "production_mdrun_count": 0}


def load_frozen_plan_index():
    """Consume the REAL frozen bundle plan: validate it, pin the GLOBAL seed-ledger digest, and index its
    228 rows by (sequence, replicate) so each execution identity maps 1:1 to a plan identity."""
    plan = _delegate(plan_mod.build_formal_m3_bundle_plan)
    _delegate(plan_mod.validate_m3_bundle_plan, plan)
    ledger = plan["seed_ledger"]
    _require(ledger["seed_ledger_digest"] == FROZEN_SEED_LEDGER_DIGEST,
             "plan_seed_ledger_digest_ne_frozen")
    index = {}
    for row in ledger["runs"]:
        key = (row["sequence"], row["replicate"])
        _require(key not in index, "plan_duplicate_identity:%s" % (key,))
        index[key] = row
    _require(len(index) == contract.TOTAL_RUNS, "plan_rows_ne_228:%d" % len(index))
    return {"plan": plan, "index": index, "plan_digest": plan["plan_digest"],
            "seed_ledger_digest": ledger["seed_ledger_digest"]}


def validate_plan_row(row, plan_index):
    """One PRE-RUN row bridged 1:1 to the FROZEN plan. The plan identity
    (`runs_panel38/cg_<SEQ>_adapted_m3_path_sN`) and its shard dir are DISTINCT from the execution identity
    (`<SEQ>_sN`); the six seeds are taken from the plan, never from the row."""
    _require(isinstance(row, dict) and frozenset(row) == _PLAN_ROW_KEYS, "plan_row_keys_ne")
    rid = _delegate(contract.run_id, row["sequence"], row["replicate"])
    _require(row["execution_run_id"] == rid, "plan_row_execution_id_ne_identity:%s" % row["execution_run_id"])
    ref = plan_index.get((row["sequence"], row["replicate"]))
    _require(ref is not None, "plan_row_not_in_frozen_plan:%s" % rid)
    _require(row["plan_run_id"] == ref["run_id"], "plan_run_id_ne_frozen_plan:%s" % rid)
    _require(row["shard_dir"] == ref["shard_dir"], "shard_dir_ne_frozen_plan:%s" % rid)
    seeds = dict(ref["packing_seeds"]); seeds.update(ref["dynamics_seeds"])
    _require(set(seeds) == set(PACKING_SEEDS) | set(DYNAMICS_SEEDS), "plan_seed_fields_ne_frozen:%s" % rid)
    for name, value in sorted(seeds.items()):
        _require(type(value) is int and value >= plan_mod._FIRST_ALLOWED_SEED,
                 "plan_seed_invalid:%s:%s" % (rid, name))
    for key in ("mdp_sha256", "cg_mono_sha256"):
        _require(_is_sha(row[key]), "plan_row_sha_invalid:%s:%s" % (rid, key))
    for key in ("md_tpr_relpath", "npt_gro_relpath"):
        rel = row[key]
        _require(isinstance(rel, str) and rel and not rel.startswith("/") and ".." not in rel.split("/"),
                 "plan_row_relpath_invalid:%s:%s" % (rid, key))
    n = len(row["bead_order"])
    _require(n > 0 and row["bead_order"] == list(range(1, n + 1)), "plan_row_bead_order_ne_1_to_n:%s" % rid)
    for key in ("adapted_types", "charges", "masses", "mass_sources", "particle_roles"):
        _require(isinstance(row[key], list) and len(row[key]) == n, "plan_row_column_len_ne:%s:%s" % (rid, key))
    inc = row["topology_includes"]
    _require(isinstance(inc, list) and inc, "plan_row_includes_empty:%s" % rid)
    facts = {k: row[k] for k in ("adapted_types", "charges", "masses", "mass_sources", "particle_roles",
                                 "bead_order", "topology_includes")}
    topo = _delegate(smoke.validate_topology_facts, row["sequence"], facts)
    return {"execution_run_id": rid, "plan_run_id": ref["run_id"], "shard_dir": ref["shard_dir"],
            "bundle_half": ref["bundle_half"], "seeds": seeds, "n_beads": n,
            "topology_facts_digest": topo["topology_facts_digest"]}


def bind_plan_rows_to_stage2_registry(rows, plan_index, registry):
    """Bind every AUTH-declared prep row to the already-activated Stage-2 registry before any stage runs.

    Stage-2 is the authority for all-38 ITP semantics.  Preparation consumes that result; it does not repeat
    the Stage-2 topology/E2E pipeline.  Three replicate rows for one sequence therefore all compare to the
    same ordered registry bead facts.
    """
    _require(isinstance(rows, list) and len(rows) == contract.RUNS_PER_ARM,
             "prep_registry_bind_rows_ne_114:%d" % (len(rows) if isinstance(rows, list) else -1))
    _require(isinstance(registry, dict) and registry, "stage2_registry_invalid")
    bound = []
    for row in rows:
        summary = validate_plan_row(row, plan_index)
        sequence = row["sequence"]
        entry = registry.get(sequence)
        _require(isinstance(entry, dict) and set(entry) == {"beads"} and isinstance(entry["beads"], list),
                 "stage2_registry_sequence_invalid:%s" % sequence)
        beads = entry["beads"]
        _require(beads and all(isinstance(b, dict) for b in beads),
                 "stage2_registry_beads_invalid:%s" % sequence)
        expected = {"adapted_types": [b.get("adapted_type") for b in beads],
                    "charges": [b.get("charge") for b in beads],
                    "masses": [b.get("model_mass") for b in beads],
                    "mass_sources": [b.get("mass_source") for b in beads],
                    "particle_roles": [b.get("particle_role") for b in beads],
                    "bead_order": [b.get("row_ordinal") for b in beads]}
        for key, value in expected.items():
            _require(row[key] == value,
                     "prep_row_%s_ne_stage2_registry:%s" % (key, row["execution_run_id"]))
        bound.append(summary)
    return bound


def _finite_float(token, where):
    return _delegate(physical.finite_float, token, where)


def _matrix_is_legal(matrix, where):
    return _delegate(physical.legal_matrix, matrix, where)


def parse_tpr_initial_box(dump_text):
    """Strict full 3x3 TPR box from the physical ``gmx dump -s`` transcript."""
    return _delegate(physical.parse_tpr_initial_box, dump_text)


def _parse_gro(raw):
    return _delegate(physical.parse_gro, raw)


def parse_gro_box(gro_bytes):
    """Strict UTF-8 GRO box as a full 3x3 matrix; exactly 3 or 9 finite fields are legal."""
    return _parse_gro(gro_bytes)["box_matrix_nm"]


def _matrix_close(left, right, tolerance=1e-4):
    return _delegate(physical.matrix_close, left, right, tolerance)


def _parse_tpr_atom_projection(dump_text):
    return _delegate(physical.parse_tpr_atom_projection, dump_text)


_PACKING_RECEIPT_KEYS = frozenset({"schema", "status", "execution_run_id", "sequence", "replicate",
                                   "six_seeds", "cg_mono", "packing_assets", "topology_includes", "mdp_files",
                                   "adapted_itp", "system_atoms", "initial_coordinates",
                                   "packing_receipt_digest"})
_PACKING_ASSET_KEYS = frozenset({"native_itp", "martini_ff", "ions_itp", "solvents_itp",
                                 "water_gro", "radii", "resolver", "coverage_receipt",
                                 "monomer_em_mdp"})


def _include_matches_physical_source(item, source):
    """Compare physical identity, not two intentionally distinct relpath namespaces.

    ``item.relpath`` is the topology include spelling written into ``topol.top``
    (for example ``martini3/martini_v3.0.0.itp``), whereas
    ``source.relpath`` is the immutable deployment-tree locator (for example
    ``forcefield/martini_v3.0.0.itp``).  The absolute canonical path plus exact
    size/SHA is the shared physical identity.
    """
    return (isinstance(item, dict) and isinstance(source, dict)
            and source.get("role") == "include"
            and all(source.get(key) == item.get(key)
                    for key in ("path", "size", "sha256")))


def _validate_packing_receipt(value, row, plan_summary, source_rows, base):
    _require(isinstance(value, dict) and frozenset(value) == _PACKING_RECEIPT_KEYS,
             "packing_receipt_keys_ne:%s" % row["execution_run_id"])
    _require(value["schema"] == "adapted-m3-preparation-packing-receipt-v0.2"
             and value["status"] == "M3_PREP_PACKING_PASS", "packing_receipt_identity_ne")
    _require(value["packing_receipt_digest"] == _digest(
        {k: v for k, v in value.items() if k != "packing_receipt_digest"}),
        "packing_receipt_digest_ne")
    _require((value["execution_run_id"], value["sequence"], value["replicate"])
             == (row["execution_run_id"], row["sequence"], row["replicate"]),
             "packing_receipt_run_identity_ne")
    _require(value["six_seeds"] == plan_summary["seeds"], "packing_receipt_six_seeds_ne_frozen")
    cg = value["cg_mono"]
    _require(isinstance(cg, dict) and frozenset(cg) == {"path", "size", "sha256"}
             and cg["sha256"] == row["cg_mono_sha256"], "packing_receipt_cg_lineage_ne")
    source_by_path = {source["path"]: source for source in source_rows}
    _require(cg["path"] in source_by_path and source_by_path[cg["path"]]["role"] == "cg_mono"
             and source_by_path[cg["path"]]["size"] == cg["size"]
             and source_by_path[cg["path"]]["sha256"] == cg["sha256"],
             "packing_receipt_cg_ne_physical_source")
    _validate_file_row(cg, "packing_receipt_cg_physical")
    packing_assets = value["packing_assets"]
    _require(isinstance(packing_assets, dict) and frozenset(packing_assets) == _PACKING_ASSET_KEYS,
             "packing_receipt_asset_roster_ne")
    for role, item in packing_assets.items():
        _require(isinstance(item, dict) and frozenset(item) == _FILE_ROW_KEYS,
                 "packing_receipt_asset_row_keys_ne:%s" % role)
        _require(item["path"] in source_by_path
                 and all(source_by_path[item["path"]][key] == item[key]
                         for key in ("size", "sha256")),
                 "packing_receipt_asset_ne_physical_source:%s" % role)
        _validate_file_row(item, "packing_receipt_asset_physical:%s" % role)
    includes = value["topology_includes"]
    include_roles = ("martini_ff", "native_itp", "solvents_itp", "ions_itp")
    _require(isinstance(includes, list) and len(includes) == len(include_roles)
             and len({item.get("relpath") for item in includes}) == len(include_roles),
             "packing_receipt_physical_include_roster_ne_exact4")
    for item, role in zip(includes, include_roles):
        _require(isinstance(item, dict) and frozenset(item) == {"relpath", "path", "size", "sha256"},
                 "packing_receipt_include_row_keys_ne")
        _require(all(item[key] == packing_assets[role][key] for key in ("path", "size", "sha256")),
                 "packing_receipt_include_ne_asset_role:%s" % role)
        _require(item["path"] in source_by_path
                 and _include_matches_physical_source(
                     item, source_by_path[item["path"]]),
                 "packing_receipt_include_ne_physical_source:%s" % item.get("relpath"))
        _validate_file_row({key: item[key] for key in _FILE_ROW_KEYS},
                           "packing_receipt_include_physical:%s" % item["relpath"])
    adapted = value["adapted_itp"]
    adapted_keys = {
        "relpath", "size", "sha256", "native_itp_sha256", "n_changed",
        "change_receipt", "change_receipt_digest",
    }
    _require(isinstance(adapted, dict) and set(adapted) == adapted_keys
             and adapted.get("relpath") == "PEP_0.itp"
             and type(adapted.get("size")) is int and adapted["size"] > 0
             and _is_sha(adapted.get("sha256"))
             and adapted.get("native_itp_sha256") ==
             packing_assets["native_itp"]["sha256"]
             and type(adapted.get("n_changed")) is int
             and adapted["n_changed"] >= 0
             and isinstance(adapted.get("change_receipt"), list)
             and adapted.get("change_receipt_digest") ==
             _digest(adapted["change_receipt"]),
             "packing_receipt_adapted_itp_evidence_invalid")
    native_raw = _read_nofollow(packing_assets["native_itp"]["path"])
    expected_itp, expected_adaptation = _delegate(
        prep_pack.derive_adapted_itp, native_raw, row["adapted_types"])
    physical_itp = _read_nofollow(os.path.join(base, adapted["relpath"]))
    _require(physical_itp == expected_itp
             and adapted == {
                 "relpath": "PEP_0.itp", "size": len(physical_itp),
                 "sha256": _sha(physical_itp), **expected_adaptation,
             },
             "packing_receipt_adapted_itp_ne_physical_derivation")
    mdps = value["mdp_files"]
    _require(isinstance(mdps, dict) and frozenset(mdps) == {"em", "nvt", "npt", "production"},
             "packing_receipt_mdp_roles_ne")
    for phase, item in mdps.items():
        _require(isinstance(item, dict) and frozenset(item) == {"relpath", "path", "size", "sha256"},
                 "packing_receipt_mdp_row_keys_ne:%s" % phase)
        _require(item["path"] in source_by_path and source_by_path[item["path"]]["role"] == "mdp"
                 and all(source_by_path[item["path"]][key] == item[key] for key in ("relpath", "size", "sha256")),
                 "packing_receipt_mdp_ne_physical_source:%s" % phase)
        _validate_file_row({key: item[key] for key in _FILE_ROW_KEYS},
                           "packing_receipt_mdp_physical:%s" % phase)
    _require(mdps["production"]["sha256"] == row["mdp_sha256"], "packing_receipt_production_mdp_ne_row")
    expected_seed_fields = {"nvt": ("gen-seed", "velocity_seed", "ld-seed", "nvt_ld_seed"),
                            "npt": (None, None, "ld-seed", "npt_ld_seed"),
                            "production": (None, None, "ld-seed", "production_ld_seed")}
    for phase, (gen_key, gen_role, ld_key, ld_role) in expected_seed_fields.items():
        raw = _validate_file_row({key: mdps[phase][key] for key in _FILE_ROW_KEYS}, "mdp:%s" % phase)
        try:
            text = raw.decode("utf-8")
        except UnicodeDecodeError as exc:
            raise PrepRunnerError("prep_mdp_not_utf8:%s" % phase) from exc
        values = {}
        for line in text.splitlines():
            body = line.split(";", 1)[0].strip()
            if not body or "=" not in body:
                continue
            key, val = [part.strip() for part in body.split("=", 1)]
            _require(key not in values, "prep_mdp_duplicate_key:%s:%s" % (phase, key))
            values[key] = val
        _require(values.get(ld_key) == str(plan_summary["seeds"][ld_role]),
                 "prep_mdp_ld_seed_ne_frozen:%s" % phase)
        if gen_key:
            _require(values.get(gen_key) == str(plan_summary["seeds"][gen_role]),
                     "prep_mdp_gen_seed_ne_frozen:%s" % phase)
    return value


def validate_physical_tpr_closure(row, plan_summary, source_rows, evidence, toolchain, base):
    """Close one physical production TPR against all pre-registered inputs and the actual NPT GRO.

    The physical dump supplies both each atom's type index and its type name.  Their one-to-one map is
    reconstructed and sealed in this closure; masses, charges, atom order, coordinates, box and the
    production LD seed independently come from those same bound TPR bytes.
    """
    rid = row["execution_run_id"]
    _require(isinstance(evidence, dict) and frozenset(evidence) ==
             {"tpr_dump", "tpr_bytes", "npt_gro_bytes", "packing_receipt"},
             "post_run_evidence_keys_ne:%s" % rid)
    _canonical_absolute(base, "post_run_base:%s" % rid, must_exist=True, directory=True)
    gmx = toolchain["gmx_realpath"]
    tpr_rel = row["md_tpr_relpath"]
    transcript = evidence["tpr_dump"]
    _require(transcript.get("argv") == [gmx, "dump", "-s", tpr_rel],
             "post_run_tpr_dump_argv_ne:%s" % rid)
    raw_dump = smoke.verify_transcript(transcript, [gmx, "dump", "-s", tpr_rel],
                                       os.path.join(base, tpr_rel), tpr_rel)
    _require(isinstance(evidence["tpr_bytes"], (bytes, bytearray))
             and isinstance(evidence["npt_gro_bytes"], (bytes, bytearray)),
             "post_run_evidence_artifacts_not_bytes:%s" % rid)
    tpr_bytes = _read_nofollow(os.path.join(base, tpr_rel))
    _require(tpr_bytes == bytes(evidence["tpr_bytes"]), "post_run_tpr_bytes_ne_physical:%s" % rid)
    gro_rel = row["npt_gro_relpath"]
    gro_bytes = _read_nofollow(os.path.join(base, gro_rel))
    _require(gro_bytes == bytes(evidence["npt_gro_bytes"]), "post_run_gro_bytes_ne_physical:%s" % rid)
    packing = _validate_packing_receipt(
        evidence["packing_receipt"], row, plan_summary, source_rows, base)
    packing_raw = _read_nofollow(os.path.join(base, "packing_receipt.json"))
    _require(packing_raw == _canonical_file_bytes(packing, final_lf=False),
             "packing_receipt_bytes_ne_evidence:%s" % rid)
    # ACQUISITION PROJECTION -- the frozen 600 ns output control read back OUT of THIS compiled TPR,
    # reusing the SAME already-bound dump (no second GROMACS launch).
    acq = _delegate(physical.project_acquisition, rid,
                    {"relpath": tpr_rel, "size": len(tpr_bytes), "sha256": _sha(tpr_bytes)},
                    raw_dump, transcript["argv"], gmx, base)
    projection = _parse_tpr_atom_projection(raw_dump)
    _require(acq["natoms"] == projection["n_atoms"], "acquisition_natoms_ne_tpr_projection:%s" % rid)
    gro = _parse_gro(gro_bytes)
    _require(projection["n_atoms"] == gro["n_atoms"], "tpr_natoms_ne_npt_gro:%s" % rid)
    _require(projection["atom_names"] == [identity[2] for identity in gro["identities"]],
             "tpr_atom_identity_order_ne_npt_gro:%s" % rid)
    _require(projection["production_ld_seed"] == plan_summary["seeds"]["production_ld_seed"],
             "tpr_production_ld_seed_ne_frozen:%s" % rid)
    _require(_matrix_close(projection["box_matrix_nm"], gro["box_matrix_nm"]),
             "tpr_initial_box_ne_npt_final_box:%s" % rid)
    _require(_delegate(
                 physical.coordinates_equivalent_under_pbc,
                 projection["coordinates"], gro["coordinates"],
                 projection["box_matrix_nm"], 6e-4),
             "tpr_initial_coordinates_ne_npt_gro:%s" % rid)
    system = packing["system_atoms"]
    expected_system_keys = {"n_peptides", "peptide_atoms", "atom_names_digest",
                            "atom_types_digest", "charges_digest", "masses_digest", "order_digest"}
    _require(isinstance(system, dict) and frozenset(system) == expected_system_keys,
             "packing_system_atoms_keys_ne:%s" % rid)
    peptide_atoms = len(row["bead_order"])
    _require(system["n_peptides"] == 1200 and system["peptide_atoms"] == peptide_atoms,
             "packing_system_peptide_multiplicity_ne_1200xplan:%s" % rid)
    _require(projection["n_atoms"] >= 1200 * peptide_atoms,
             "tpr_natoms_lt_1200_peptides:%s" % rid)
    _require(row["bead_order"] == list(range(1, peptide_atoms + 1)),
             "tpr_atom_order_ne_preregistered_row:%s" % rid)
    peptide_names = projection["atom_names"][:peptide_atoms]
    for copy_index in range(1200):
        start, stop = copy_index * peptide_atoms, (copy_index + 1) * peptide_atoms
        _require(projection["atom_names"][start:stop] == peptide_names,
                 "tpr_atom_names_ne_preregistered_peptide:%s:%d" % (rid, copy_index))
        _require(projection["atom_types"][start:stop] == row["adapted_types"],
                 "tpr_adapted_types_ne_preregistered_peptide:%s:%d" % (rid, copy_index))
        _require(projection["charges"][start:stop] == row["charges"],
                 "tpr_charges_ne_preregistered_peptide:%s:%d" % (rid, copy_index))
        _require(projection["masses"][start:stop] == row["masses"],
                 "tpr_masses_ne_preregistered_peptide:%s:%d" % (rid, copy_index))
    peptide_facts = {"atom_names_digest": _digest(peptide_names),
                     "atom_types_digest": _digest(row["adapted_types"]),
                     "charges_digest": _digest(row["charges"]),
                     "masses_digest": _digest(row["masses"]),
                     "order_digest": _digest(list(zip(peptide_names, row["adapted_types"],
                                                        row["charges"], row["masses"])))}
    for key, value in peptide_facts.items():
        _require(_is_sha(system[key]) and system[key] == value,
                 "tpr_peptide_%s_ne_packing:%s" % (key, rid))
    full_system_facts = {"n_atoms": projection["n_atoms"],
             "atom_names_digest": _digest(projection["atom_names"]),
             "type_indices_digest": _digest(projection["type_indices"]),
             "type_index_map": projection["type_index_map"],
             "type_index_map_digest": _digest(projection["type_index_map"]),
             "atom_types_digest": _digest(projection["atom_types"]),
             "charges_digest": _digest(projection["charges"]),
             "masses_digest": _digest(projection["masses"]),
             "order_digest": _digest(list(zip(projection["atom_names"], projection["atom_types"],
                                                projection["charges"], projection["masses"]))) }
    initial = packing["initial_coordinates"]
    _require(isinstance(initial, dict) and frozenset(initial) ==
             {"relpath", "size", "sha256", "n_atoms", "identity_digest", "coordinates_digest",
              "box_matrix_digest"},
             "packing_initial_coordinates_keys_ne:%s" % rid)
    _require(initial["relpath"] == "system.gro", "packing_initial_relpath_ne_system_gro:%s" % rid)
    packing_gro_raw = _read_nofollow(os.path.join(base, initial["relpath"]))
    _require(type(initial["size"]) is int and initial["size"] == len(packing_gro_raw)
             and _is_sha(initial["sha256"]) and initial["sha256"] == _sha(packing_gro_raw),
             "packing_initial_bytes_ne_physical_system_gro:%s" % rid)
    packing_gro = _parse_gro(packing_gro_raw)
    _require(initial["n_atoms"] == packing_gro["n_atoms"]
             and initial["identity_digest"] == _digest(packing_gro["identities"])
             and initial["coordinates_digest"] == _digest(packing_gro["coordinates"])
             and initial["box_matrix_digest"] == _digest(packing_gro["box_matrix_nm"]),
             "packing_initial_coordinates_ne_physical_system_gro:%s" % rid)
    closure = {"schema": PREP_TPR_CLOSURE_SCHEMA, "execution_run_id": rid,
               "acquisition_projection": acq,
               "md_tpr_relpath": tpr_rel, "md_tpr_size": len(tpr_bytes),
               "md_tpr_sha256": _sha(tpr_bytes), "npt_gro_relpath": gro_rel,
               "npt_gro_size": len(gro_bytes), "npt_gro_sha256": _sha(gro_bytes),
               "packing_receipt_relpath": "packing_receipt.json",
               "packing_receipt_size": len(packing_raw), "packing_receipt_sha256": _sha(packing_raw),
               "packing_receipt_digest": packing["packing_receipt_digest"],
               "cg_mono_sha256": packing["cg_mono"]["sha256"],
               "packing_asset_rows": packing["packing_assets"],
               "topology_include_rows": packing["topology_includes"],
               "plan_topology_includes": row["topology_includes"],
               "mdp_rows": packing["mdp_files"], "six_seeds": packing["six_seeds"],
               "peptide_atom_facts": system, "full_system_atom_facts": full_system_facts,
               "initial_coordinates": initial,
               "plan_topology_facts_digest": plan_summary["topology_facts_digest"],
               "box_matrix_nm": gro["box_matrix_nm"], "box_tolerance_nm": 1e-4}
    closure["tpr_closure_digest"] = _digest(closure)
    return closure


def _b2_npt_gro_source_rows(b1_receipt):
    """Project complete physical B1 inputs without claiming a natural B2 bound."""
    expected = _delegate(contract.enumerate_arm, "B1")
    _require(isinstance(b1_receipt, dict)
             and b1_receipt.get("schema") == PREP_RECEIPT_SCHEMA
             and b1_receipt.get("status") == STATUS_BY_HALF["B1"]
             and b1_receipt.get("half") == "B1"
             and b1_receipt.get("source_authenticated") is True
             and b1_receipt.get("n_runs") == contract.RUNS_PER_ARM
             and b1_receipt.get("execution_run_ids") == expected
             and _is_sha(b1_receipt.get("prep_receipt_digest"))
             and b1_receipt["prep_receipt_digest"] == _digest(
                 {key: value for key, value in b1_receipt.items()
                  if key != "prep_receipt_digest"}),
             "b2_npt_gro_source_b1_receipt_invalid")
    closures = b1_receipt.get("physical_tpr_closure_114")
    _require(isinstance(closures, list) and len(closures) == len(expected)
             and [row.get("execution_run_id") for row in closures] == expected,
             "b2_npt_gro_source_closures_ne_complete_b1_114")
    rows = []
    for run_id, closure in zip(expected, closures):
        sequence, replicate = run_id.rsplit("_", 1)
        facts = closure.get("full_system_atom_facts")
        _require(isinstance(closure, dict)
                 and closure.get("tpr_closure_digest") == _digest(
                     {key: value for key, value in closure.items()
                      if key != "tpr_closure_digest"})
                 and closure.get("npt_gro_relpath") == "npt.gro"
                 and type(closure.get("npt_gro_size")) is int
                 and closure["npt_gro_size"] > 0
                 and _is_sha(closure.get("npt_gro_sha256"))
                 and isinstance(facts, dict)
                 and type(facts.get("n_atoms")) is int and facts["n_atoms"] > 0
                 and _is_sha(facts.get("order_digest")),
                 "b2_npt_gro_source_closure_invalid:%s" % run_id)
        rows.append({
            "run_id": run_id, "sequence": sequence, "replicate": replicate,
            "npt_gro_size": closure["npt_gro_size"],
            "npt_gro_sha256": closure["npt_gro_sha256"],
            "n_atoms": facts["n_atoms"],
            "atom_order_digest": facts["order_digest"],
            "tpr_closure_digest": closure["tpr_closure_digest"],
        })
    _require([row["sequence"] for row in rows] == [
        sequence for sequence in contract.SEQUENCES
        for _replicate in contract.B1_REPLICATES]
        and [row["replicate"] for row in rows] == list(contract.B1_REPLICATES)
        * len(contract.SEQUENCES),
        "b2_npt_gro_source_shape_ne_exact38_times_3")
    return rows


def derive_b2_npt_gro_operational_ceiling(b1_receipt):
    """Freeze ``max(B1 physical 114)`` as a no-margin acceptance ceiling.

    Packing seeds can alter solvent deletion, so this is explicitly not a
    physical or mathematical claim that B1 naturally bounds B2.  A B2 row
    above U is a valid fail-closed generation burn; U is never auto-raised.
    """
    rows = _b2_npt_gro_source_rows(b1_receipt)
    ceiling = max(row["npt_gro_size"] for row in rows)
    result = {
        "schema": B2_NPT_GRO_BOUND_SCHEMA,
        "source_half": "B1", "target_half": "B2",
        "source_b1_prep_receipt_digest": b1_receipt["prep_receipt_digest"],
        "source_rows": rows, "source_rows_digest": _digest(rows),
        "source_rows_count": contract.RUNS_PER_ARM,
        "target_rows_count": contract.RUNS_PER_ARM,
        "formula": "max_complete_114_b1_physical_npt_gro_size_bytes",
        "u_b2_npt_gro_bytes": ceiling,
        "admission_bytes_required": contract.RUNS_PER_ARM * ceiling,
        "scope": "B2_PREP_NPT_GRO_ONLY_NOT_PRODUCTION_228_ROW_CAPACITY",
        "bound_kind": "PREREGISTERED_OPERATIONAL_ACCEPTANCE_CEILING",
        "natural_physical_or_mathematical_upper_bound_claimed": False,
        "b1_naturally_guarantees_b2": False,
        "random_solvation_may_change_atom_count": True,
        "safety_factor_applied": False,
        "automatic_raise_permitted": False,
        "exceedance_action": "FAIL_CLOSED_BURN_GENERATION_NO_RETRY",
    }
    result["bound_digest"] = _digest(result)
    return result


def validate_b2_npt_gro_operational_ceiling(bound, b1_receipt=None):
    """Validate U, optionally reconstructing it from the physical B1 receipt."""
    required = {
        "schema", "source_half", "target_half",
        "source_b1_prep_receipt_digest", "source_rows",
        "source_rows_digest", "source_rows_count", "target_rows_count",
        "formula", "u_b2_npt_gro_bytes", "admission_bytes_required",
        "scope", "bound_kind",
        "natural_physical_or_mathematical_upper_bound_claimed",
        "b1_naturally_guarantees_b2", "random_solvation_may_change_atom_count",
        "safety_factor_applied", "automatic_raise_permitted",
        "exceedance_action", "bound_digest",
    }
    _require(isinstance(bound, dict) and set(bound) == required
             and bound["schema"] == B2_NPT_GRO_BOUND_SCHEMA
             and bound["source_half"] == "B1" and bound["target_half"] == "B2"
             and _is_sha(bound["source_b1_prep_receipt_digest"])
             and isinstance(bound["source_rows"], list)
             and len(bound["source_rows"]) == contract.RUNS_PER_ARM
             and bound["source_rows_count"] == contract.RUNS_PER_ARM
             and bound["target_rows_count"] == contract.RUNS_PER_ARM
             and bound["formula"] ==
             "max_complete_114_b1_physical_npt_gro_size_bytes"
             and bound["scope"] ==
             "B2_PREP_NPT_GRO_ONLY_NOT_PRODUCTION_228_ROW_CAPACITY"
             and bound["bound_kind"] ==
             "PREREGISTERED_OPERATIONAL_ACCEPTANCE_CEILING"
             and bound["natural_physical_or_mathematical_upper_bound_claimed"] is False
             and bound["b1_naturally_guarantees_b2"] is False
             and bound["random_solvation_may_change_atom_count"] is True
             and bound["safety_factor_applied"] is False
             and bound["automatic_raise_permitted"] is False
             and bound["exceedance_action"] ==
             "FAIL_CLOSED_BURN_GENERATION_NO_RETRY",
             "b2_npt_gro_bound_shape_or_semantics_ne")
    rows = bound["source_rows"]
    expected = _delegate(contract.enumerate_arm, "B1")
    for expected_id, row in zip(expected, rows):
        _require(isinstance(row, dict) and set(row) == {
            "run_id", "sequence", "replicate", "npt_gro_size",
            "npt_gro_sha256", "n_atoms", "atom_order_digest",
            "tpr_closure_digest"}
                 and row["run_id"] == expected_id
                 and (row["sequence"] + "_" + row["replicate"]) == expected_id
                 and type(row["npt_gro_size"]) is int and row["npt_gro_size"] > 0
                 and _is_sha(row["npt_gro_sha256"])
                 and type(row["n_atoms"]) is int and row["n_atoms"] > 0
                 and _is_sha(row["atom_order_digest"])
                 and _is_sha(row["tpr_closure_digest"]),
                 "b2_npt_gro_bound_source_row_invalid:%s" % expected_id)
    ceiling = max(row["npt_gro_size"] for row in rows)
    _require(bound["source_rows_digest"] == _digest(rows)
             and type(bound["u_b2_npt_gro_bytes"]) is int
             and bound["u_b2_npt_gro_bytes"] == ceiling
             and bound["admission_bytes_required"] ==
             contract.RUNS_PER_ARM * ceiling
             and bound["bound_digest"] == _digest(
                 {key: value for key, value in bound.items()
                  if key != "bound_digest"}),
             "b2_npt_gro_bound_derivation_ne")
    if b1_receipt is not None:
        _require(bound == derive_b2_npt_gro_operational_ceiling(b1_receipt),
                 "b2_npt_gro_bound_ne_physical_b1_reconstruction")
    return bound


def enforce_b2_npt_gro_terminal_gate(bound, b2_closures):
    """Require all 114 physical B2 NPT GROs to stay within frozen U."""
    validate_b2_npt_gro_operational_ceiling(bound)
    expected = _delegate(contract.enumerate_arm, "B2")
    _require(isinstance(b2_closures, list) and len(b2_closures) == len(expected)
             and [row.get("execution_run_id") for row in b2_closures] == expected,
             "b2_npt_gro_gate_closures_ne_complete_b2_114")
    ceiling = bound["u_b2_npt_gro_bytes"]
    checked = []
    for run_id, closure in zip(expected, b2_closures):
        _require(isinstance(closure, dict)
                 and closure.get("tpr_closure_digest") == _digest(
                     {key: value for key, value in closure.items()
                      if key != "tpr_closure_digest"})
                 and closure.get("npt_gro_relpath") == "npt.gro"
                 and type(closure.get("npt_gro_size")) is int
                 and closure["npt_gro_size"] > 0
                 and _is_sha(closure.get("npt_gro_sha256")),
                 "b2_npt_gro_gate_closure_invalid:%s" % run_id)
        _require(closure["npt_gro_size"] <= ceiling,
                 "b2_npt_gro_operational_ceiling_exceeded:%s:%d>%d" %
                 (run_id, closure["npt_gro_size"], ceiling))
        checked.append({
            "run_id": run_id, "npt_gro_size": closure["npt_gro_size"],
            "npt_gro_sha256": closure["npt_gro_sha256"],
            "tpr_closure_digest": closure["tpr_closure_digest"],
            "within_operational_ceiling": True,
        })
    result = {
        "schema": B2_NPT_GRO_GATE_SCHEMA,
        "bound_digest": bound["bound_digest"],
        "u_b2_npt_gro_bytes": ceiling,
        "checked_rows": checked, "checked_rows_digest": _digest(checked),
        "checked_rows_count": len(checked),
        "max_actual_npt_gro_bytes": max(row["npt_gro_size"] for row in checked),
        "all_114_within_operational_ceiling": True,
        "automatic_raise_performed": False,
    }
    result["gate_digest"] = _digest(result)
    return result


def build_prep_receipt(half, rows, plan_index, *, status, source_authenticated,
                       box_ledger=None, extra=None):
    """The 114-row prep receipt. PRE-RUN rows carry plan identity + roles; the actual-box ledger is only
    present once PHYSICAL post-run evidence produced it."""
    _require(half in ("B1", "B2"), "half_invalid:%r" % (half,))
    expected = _delegate(contract.enumerate_arm, half)
    _require(isinstance(rows, list) and len(rows) == contract.RUNS_PER_ARM, "prep_rows_ne_114:%d" % len(rows))
    summaries = [validate_plan_row(r, plan_index["index"]) for r in rows]
    ids = [x["execution_run_id"] for x in summaries]
    _require(ids == expected, "prep_rows_ne_canonical_arm_order")
    for x in summaries:
        _require(x["bundle_half"] == half, "plan_row_half_ne:%s" % x["execution_run_id"])
    receipt = {"schema": PREP_RECEIPT_SCHEMA, "status": status, "half": half,
               "source_authenticated": bool(source_authenticated),
               "n_runs": len(rows), "execution_run_ids": ids,
               "plan_run_ids": [x["plan_run_id"] for x in summaries],
               "shard_dirs": [x["shard_dir"] for x in summaries],
               "seeds_by_run": {x["execution_run_id"]: x["seeds"] for x in summaries},
               "frozen_seed_ledger_digest": plan_index["seed_ledger_digest"],
               "frozen_plan_digest": plan_index["plan_digest"],
               "stages": list(contract.PREP_STAGES),
               "production_mdrun_count": 0, "production_mdrun_forbidden": PRODUCTION_MDRUN_FORBIDDEN,
               "plan_rows": rows, "actual_box_manifest_114": box_ledger,
               "reads_scientific_value": False,
               "b2_npt_gro_operational_ceiling": None,
               "b2_npt_gro_terminal_gate": None}
    _require(half == "B2" or all((extra or {}).get(key) is None for key in (
        "b2_npt_gro_operational_ceiling", "b2_npt_gro_terminal_gate")),
        "b1_receipt_may_not_bind_b2_npt_gro_gate")
    receipt.update(extra or {})
    receipt["prep_receipt_digest"] = contract.digest(
        {k: v for k, v in receipt.items() if k != "prep_receipt_digest"})
    return receipt


def _run_prep_core(*, half, bundles, launch_context, rows, plan_index, runner, probe, log_reader):
    """PRIVATE mechanics core (tests inject runner/probe/log_reader). It may only emit
    `PREP_MECHANICS_TEST_ONLY` with `source_authenticated=false` -- never a formal PASS."""
    for fn in (runner, probe, log_reader):
        _require(callable(fn), "seam_not_callable")
    _require(half in ("B1", "B2"), "half_invalid:%r" % (half,))
    expected = _delegate(contract.enumerate_arm, half)
    _require(isinstance(bundles, list) and len(bundles) == contract.RUNS_PER_ARM,
             "prep_bundles_ne_114:%d" % len(bundles))
    _require([b["run_id"] for b in bundles] == expected, "prep_bundle_order_ne_canonical_arm")
    for bun in bundles:
        _require(bun["kind"] == "prep", "bundle_kind_ne_prep:%s" % bun["run_id"])
        _require(bun["arm"] == half, "bundle_arm_ne_half:%s" % bun["run_id"])
    assert_no_production_mdrun(bundles)                                   # production mdrun is FORBIDDEN
    _delegate(gate.validate_node_binding, launch_context["node_binding"])
    _require(launch_context.get("fresh_roots") is True, "prep_roots_not_fresh")

    executed = 0
    for bun in bundles:
        _delegate(core.run_bundle, bun, runner, probe)                    # finite stages, first rc!=0 stops
        verdict = _delegate(tier1.parse_technical, log_reader(bun["run_id"]), stage="production_grompp")
        _delegate(tier1.require_clean, verdict)
        executed += 1
    _require(executed == contract.RUNS_PER_ARM, "prep_executed_ne_114:%d" % executed)
    return build_prep_receipt(half, rows, plan_index, status=STATUS_MECHANICS,
                              source_authenticated=False)


def _fixed_prep_executor(stage):
    """Fixed no-shell/no-retry boundary.  The caller can supply neither a runner nor a shell string."""
    _require(isinstance(stage, dict) and frozenset(stage) == _SUBCOMMAND_KEYS,
             "prep_executor_stage_keys_ne")
    _delegate(contract.assert_argv_clean, stage["argv"])
    _delegate(contract.assert_env_clean, stage["env"])
    _require(stage["argv"][0] not in ("bash", "sh", "/bin/bash", "/bin/sh", "zsh", "env"),
             "prep_executor_shell_wrapper_forbidden:%s" % stage["name"])
    _canonical_absolute(stage["cwd"], "prep_executor_cwd", must_exist=True, directory=True)
    return _run_with_persisted_streams(stage)


class _PersistedRun:
    """A CompletedProcess-compatible result whose stdout/stderr were read back OFF DISK, plus the paths the
    child wrote them to."""

    __slots__ = ("returncode", "stdout", "stderr", "stream_files")

    def __init__(self, returncode, stdout, stderr, stream_files):
        self.returncode = returncode
        self.stdout = stdout
        self.stderr = stderr
        self.stream_files = stream_files


PREP_RAW_STREAMS_RELROOT = "_raw_streams"


def stream_relpaths(run_id, command_name):
    """Return candidate-root-relative diagnostics paths derived only from run and command identity.

    The stream files must not live in the command cwd: ``packing_prepare`` correctly requires that cwd
    to be empty before it materializes the first packing inputs.  A sibling diagnostics domain preserves
    that invariant while retaining O_EXCL/fsync/readback and an exact, immutable output census.
    """
    for value, where in ((run_id, "run_id"), (command_name, "command_name")):
        _require(isinstance(value, str) and value and "/" not in value and ".." not in value,
                 "prep_stream_%s_invalid:%r" % (where, value))
    base = PREP_RAW_STREAMS_RELROOT + "/" + run_id + "/" + command_name
    return {"stdout": base + ".stdout.txt", "stderr": base + ".stderr.txt"}


def _open_stream_file(path, name, role):
    """O_EXCL so a stream file is never silently reused, and the child gets the descriptor DIRECTLY."""
    try:
        return os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY, 0o600)
    except OSError as exc:
        raise PrepRunnerError("prep_stream_open_failed:%s:%s:%s" % (name, role, exc)) from exc


def _run_with_persisted_streams(stage):
    """The child writes stdout/stderr into O_EXCL files it holds open itself, so the diagnostic survives a
    kill of THIS controller. Capturing through a PIPE and saving afterwards loses exactly the failures that
    matter most -- an early CUDA abort, an OOM kill, a signalled mdrun.  Nothing is inferred: the bytes are
    fsynced, read back off disk, and returned."""
    name = stage["name"]
    base = stage["cwd"]
    candidate_root = os.path.dirname(base)
    run_id = os.path.basename(base)
    _require(base == os.path.join(candidate_root, run_id),
             "prep_stream_cwd_ne_candidate_run_root:%s" % base)
    rels = stream_relpaths(run_id, name)
    paths = {role: os.path.join(candidate_root, rel) for role, rel in rels.items()}
    fds = {}
    try:
        for role, path in sorted(paths.items()):
            fds[role] = _open_stream_file(path, name, role)
        kwargs = {"cwd": base, "env": dict(stage["env"]), "check": False,
                  "stdout": fds["stdout"], "stderr": fds["stderr"]}
        if stage["stdin_text"] is None:
            kwargs["stdin"] = subprocess.DEVNULL
        else:
            kwargs["input"] = stage["stdin_text"].encode("utf-8")
        try:
            proc = subprocess.run(stage["argv"], **kwargs)
        except OSError as exc:
            raise PrepRunnerError("prep_executor_launch_failed:%s:%s" % (name, exc)) from exc
        for role in sorted(fds):
            os.fsync(fds[role])
    finally:
        for fd in fds.values():
            try:
                os.close(fd)
            except OSError:
                pass
    captured, meta = {}, {}
    for role, path in sorted(paths.items()):
        _require(os.path.isfile(path) and not os.path.islink(path),
                 "prep_stream_missing_after_run:%s:%s" % (name, role))
        with open(path, "rb") as fh:
            raw = fh.read()
        captured[role] = raw
        meta[role] = {"relpath": rels[role], "size": len(raw), "sha256": smoke._sha(raw)}
    return _PersistedRun(proc.returncode, captured["stdout"], captured["stderr"], meta)


def _decode_command_bytes(raw, where):
    try:
        return bytes(raw).decode("utf-8")
    except UnicodeDecodeError as exc:
        raise PrepRunnerError("prep_command_output_not_utf8:%s" % where) from exc


def _failure_binary_row(raw):
    raw = bytes(raw)
    return {"encoding": "base64", "size": len(raw), "sha256": _sha(raw),
            "base64": base64.b64encode(raw).decode("ascii")}


def _validate_failure_binary_row(row, where):
    _require(isinstance(row, dict) and frozenset(row) ==
             frozenset({"encoding", "size", "sha256", "base64"})
             and row["encoding"] == "base64" and type(row["size"]) is int
             and row["size"] >= 0 and _is_sha(row["sha256"])
             and isinstance(row["base64"], str),
             "prep_failure_binary_row_invalid:%s" % where)
    try:
        raw = base64.b64decode(row["base64"].encode("ascii"), validate=True)
    except Exception as exc:                                            # noqa: BLE001
        raise PrepRunnerError("prep_failure_base64_invalid:%s:%s" % (where, exc)) from exc
    _require(len(raw) == row["size"] and _sha(raw) == row["sha256"],
             "prep_failure_binary_bytes_ne:%s" % where)
    return raw


def validate_subcommand_failure_evidence(path):
    body, file_sha, file_size = _read_json_exact(path, final_lf=False)
    required = frozenset({"schema", "status", "execution_run_id", "command_index",
                          "command_name", "logical_stage", "argv", "env", "cwd",
                          "returncode", "stdout", "stderr", "expected_outputs",
                          "observed_outputs", "raw_streams", "failure_digest"})
    _require(isinstance(body, dict) and frozenset(body) == required
             and body["schema"] == PREP_SUBCOMMAND_FAILURE_SCHEMA
             and body["status"] == PREP_SUBCOMMAND_FAILURE_STATUS
             and isinstance(body["execution_run_id"], str)
             and type(body["command_index"]) is int and body["command_index"] >= 0
             and isinstance(body["command_name"], str)
             and isinstance(body["logical_stage"], str)
             and isinstance(body["argv"], list) and body["argv"]
             and isinstance(body["env"], dict) and isinstance(body["cwd"], str)
             and type(body["returncode"]) is int and body["returncode"] != 0
             and isinstance(body["expected_outputs"], list)
             and isinstance(body["observed_outputs"], list),
             "prep_subcommand_failure_body_invalid")
    # the two child-written raw streams are bound here too: a failure whose diagnostic was lost is not
    # admissible evidence, and this is the only place the bytes survive a controller kill.
    streams = body["raw_streams"]
    _require(isinstance(streams, dict) and set(streams) == {"stdout", "stderr"},
             "prep_subcommand_failure_raw_streams_ne")
    derived = stream_relpaths(body["execution_run_id"], body["command_name"])
    candidate_root = os.path.dirname(body["cwd"])
    _require(body["cwd"] == os.path.join(candidate_root, body["execution_run_id"]),
             "prep_subcommand_failure_cwd_ne_run_identity")
    for role in ("stdout", "stderr"):
        row = streams[role]
        _require(isinstance(row, dict) and set(row) == {"relpath", "size", "sha256"}
                 and row["relpath"] == derived[role]
                 and type(row["size"]) is int and row["size"] >= 0
                 and isinstance(row["sha256"], str) and len(row["sha256"]) == 64,
                 "prep_subcommand_failure_raw_stream_row_invalid:%s" % role)
        raw = _read_nofollow(os.path.join(candidate_root, row["relpath"]))
        _require(len(raw) == row["size"] and _sha(raw) == row["sha256"],
                 "prep_subcommand_failure_raw_stream_bytes_ne_physical:%s" % role)
        _require(raw == base64.b64decode(body[role]["base64"]),
                 "prep_subcommand_failure_raw_stream_ne_base64_payload:%s" % role)
    _validate_failure_binary_row(body["stdout"], "stdout")
    _validate_failure_binary_row(body["stderr"], "stderr")
    _require(body["failure_digest"] == _digest(
        {key: value for key, value in body.items() if key != "failure_digest"}),
        "prep_subcommand_failure_digest_ne")
    for row in body["observed_outputs"]:
        _require(isinstance(row, dict) and frozenset(row) ==
                 frozenset({"relpath", "size", "sha256"})
                 and row["relpath"] in body["expected_outputs"]
                 and type(row["size"]) is int and row["size"] > 0 and _is_sha(row["sha256"]),
                 "prep_subcommand_failure_output_row_invalid")
        raw = _read_nofollow(os.path.join(body["cwd"], row["relpath"]))
        _require(len(raw) == row["size"] and _sha(raw) == row["sha256"],
                 "prep_subcommand_failure_output_bytes_ne:%s" % row["relpath"])
    return {"body": body, "path": path, "size": file_size, "sha256": file_sha}


def _persist_subcommand_failure(rid, index, command, returncode, stdout, stderr, raw_streams=None):
    expected = sorted(command["expected_outputs"])
    observed = []
    for relpath in expected:
        path = os.path.join(command["cwd"], relpath)
        if os.path.lexists(path):
            raw = _read_nofollow(path)
            if raw:
                observed.append({"relpath": relpath, "size": len(raw), "sha256": _sha(raw)})
    body = {"schema": PREP_SUBCOMMAND_FAILURE_SCHEMA,
            "status": PREP_SUBCOMMAND_FAILURE_STATUS,
            "execution_run_id": rid, "command_index": index,
            "command_name": command["name"], "logical_stage": command["logical_stage"],
            "argv": list(command["argv"]), "env": dict(command["env"]),
            "cwd": command["cwd"], "returncode": returncode,
            "stdout": _failure_binary_row(stdout), "stderr": _failure_binary_row(stderr),
            "expected_outputs": expected, "observed_outputs": observed,
            "raw_streams": raw_streams}
    body["failure_digest"] = _digest(body)
    path = os.path.join(command["cwd"], PREP_SUBCOMMAND_FAILURE_RELNAME)
    file_row = _persist_json_o_excl(path, body, final_lf=False, mode=0o444)
    verified = validate_subcommand_failure_evidence(path)
    _require(file_row == {key: verified[key] for key in ("path", "size", "sha256")},
             "prep_subcommand_failure_readback_row_ne")
    return body, file_row


_DIAGNOSTIC_MDRUNS = frozenset({"packing_monomer_mdrun", "em_mdrun", "nvt_mdrun", "npt_mdrun"})
_DIAGNOSTIC_NATIVE_LOG = {
    "packing_monomer_mdrun": "monomer_em.log", "em_mdrun": "em.log",
    "nvt_mdrun": "nvt.log", "npt_mdrun": "npt.log",
}


def _step_pdb_rows_in_run(base):
    """Census the exact GROMACS step-PDB namespace before sealing it into a finite archive."""
    rows = []
    for name in sorted(os.listdir(base)):
        if not (name.startswith("step") and name.endswith(".pdb")):
            continue
        path = os.path.join(base, name)
        info = os.lstat(path)
        _require(stat.S_ISREG(info.st_mode) and not stat.S_ISLNK(info.st_mode),
                 "prep_step_pdb_not_regular:%s" % name)
        raw = _read_nofollow(path)
        _require(raw, "prep_step_pdb_empty:%s" % name)
        rows.append({"relpath": PREP_FULL_EM_DIAGNOSTIC_DIR_RELNAME + "/" + name,
                     "size": len(raw), "sha256": _sha(raw)})
    return rows


def _archive_step_pdbs_no_replace(base, rows):
    if not rows:
        return
    target_root = os.path.join(base, PREP_FULL_EM_DIAGNOSTIC_DIR_RELNAME)
    try:
        os.mkdir(target_root, 0o700)
    except FileExistsError as exc:
        raise PrepRunnerError("prep_em_diagnostics_archive_preexists") from exc
    _fsync_dir(base)
    for row in rows:
        name = os.path.basename(row["relpath"])
        source, target = os.path.join(base, name), os.path.join(target_root, name)
        _require(not os.path.lexists(target), "prep_em_diagnostic_target_preexists:%s" % name)
        try:
            # Same-filesystem, no-copy and no-overwrite. If interrupted before unlink, the duplicate source
            # remains an unauthorized extra and the generation fails closed.
            os.link(source, target, follow_symlinks=False)
        except OSError as exc:
            raise PrepRunnerError("prep_em_diagnostic_archive_link_failed:%s:%s" % (name, exc)) from exc
        raw = _read_nofollow(target)
        _require(len(raw) == row["size"] and _sha(raw) == row["sha256"],
                 "prep_em_diagnostic_archive_bytes_ne:%s" % name)
        descriptor = os.open(target, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
        try:
            os.fsync(descriptor)
        finally:
            os.close(descriptor)
        _fsync_dir(target_root)
        os.unlink(source)
        _fsync_dir(base)


def _bind_mdrun_diagnostics(rid, command, record, stdout, stderr):
    """Producer-side stage-aware diagnostic gate after a successful mdrun."""
    name = command["name"]
    _require(name in _DIAGNOSTIC_MDRUNS, "prep_diagnostic_command_unknown:%s" % name)
    native_relpath = _DIAGNOSTIC_NATIVE_LOG[name]
    output_by_relpath = {row["relpath"]: row for row in record["outputs"]}
    _require(native_relpath in output_by_relpath,
             "prep_diagnostic_native_log_not_expected_output:%s" % name)
    native_raw = _read_nofollow(os.path.join(command["cwd"], native_relpath))
    native_text = _decode_command_bytes(native_raw, rid + ":" + native_relpath)
    stdout_text = _decode_command_bytes(stdout, rid + ":" + name + ":stdout")
    stderr_text = _decode_command_bytes(stderr, rid + ":" + name + ":stderr")
    step_rows = _step_pdb_rows_in_run(command["cwd"])
    verdict = _delegate(physical.assess_mdrun_diagnostics, name, native_text,
                        stdout_text, stderr_text, step_rows)
    if name != "em_mdrun":
        return {"policy": "zero", "verdict": verdict}

    _archive_step_pdbs_no_replace(command["cwd"], step_rows)
    for row in step_rows:
        raw = _read_nofollow(os.path.join(command["cwd"], row["relpath"]))
        _require(len(raw) == row["size"] and _sha(raw) == row["sha256"],
                 "prep_em_diagnostic_archived_row_ne_physical:%s" % row["relpath"])
    archive = _delegate(physical.build_full_em_diagnostic_archive, rid,
                        output_by_relpath[native_relpath], record["raw_streams"], verdict)
    archive_path = os.path.join(command["cwd"], PREP_FULL_EM_DIAGNOSTIC_ARCHIVE_RELNAME)
    file_row = _persist_json_o_excl(archive_path, archive, final_lf=False, mode=0o600)
    observed, observed_sha, observed_size = _read_json_exact(archive_path, final_lf=False)
    _require(observed == archive and observed_sha == file_row["sha256"]
             and observed_size == file_row["size"], "prep_full_em_archive_readback_ne")
    return {"policy": "permissive_archived",
            "archive": {"relpath": PREP_FULL_EM_DIAGNOSTIC_ARCHIVE_RELNAME,
                        "size": file_row["size"], "sha256": file_row["sha256"],
                        "payload_digest": archive["archive_digest"]}}


def _execute_one_run(rid, commands, stop_event, dispatch_counter, dispatch_lock):
    records = []
    for index, command in enumerate(commands):
        _require(not stop_event.is_set(), "prep_shared_stop_before_dispatch:%s:%s" % (rid, command["name"]))
        before = {}
        for relpath in command["expected_outputs"]:
            path = os.path.join(command["cwd"], relpath)
            _require(not os.path.lexists(path), "prep_expected_output_preexists:%s:%s" % (rid, relpath))
            before[relpath] = False
        rewrite_before = {}
        for relpath in command["expected_rewrites"]:
            path = os.path.join(command["cwd"], relpath)
            raw = _read_nofollow(path)
            rewrite_before[relpath] = {"relpath": relpath, "size": len(raw), "sha256": _sha(raw)}
        proc = _fixed_prep_executor(command)
        # ``subprocess.run`` returning proves that a child was actually launched.  An OSError before this
        # point remains a true no-execution failure and may use only the terminal-only recovery path.
        with dispatch_lock:
            dispatch_counter["count"] += 1
        _require(type(proc.returncode) is int, "prep_executor_rc_not_int:%s:%s" % (rid, command["name"]))
        stdout = bytes(proc.stdout); stderr = bytes(proc.stderr)
        record = {"index": index, "name": command["name"], "logical_stage": command["logical_stage"],
                  "argv": list(command["argv"]), "env": dict(command["env"]), "cwd": command["cwd"],
                  "stdin_text": command["stdin_text"], "stdout_relpath": command["stdout_relpath"],
                  "rc": proc.returncode, "stdout_size": len(stdout), "stdout_sha256": _sha(stdout),
                  "stderr_size": len(stderr), "stderr_sha256": _sha(stderr), "outputs": [],
                  "rewrites": [], "raw_streams": _bind_raw_streams(rid, command, proc, stdout, stderr)}
        records.append(record)
        if proc.returncode != 0:
            failure, failure_file = _persist_subcommand_failure(
                rid, index, command, proc.returncode, stdout, stderr,
                raw_streams=record["raw_streams"])
            raise PrepRunnerError(
                "prep_subcommand_nonzero_rc:%s:%s:%d:failure_digest=%s:failure_sha256=%s" %
                (rid, command["name"], proc.returncode, failure["failure_digest"],
                 failure_file["sha256"]))
        if command["stdout_relpath"] is not None:
            _persist_bytes_o_excl(os.path.join(command["cwd"], command["stdout_relpath"]),
                                  stdout, mode=0o600)
        for relpath in command["expected_outputs"]:
            path = os.path.join(command["cwd"], relpath)
            raw = _read_nofollow(path)
            _require(raw, "prep_expected_output_empty:%s:%s" % (rid, relpath))
            record["outputs"].append({"relpath": relpath, "size": len(raw), "sha256": _sha(raw)})
        for relpath in command["expected_rewrites"]:
            raw = _read_nofollow(os.path.join(command["cwd"], relpath))
            _require(raw, "prep_expected_rewrite_empty:%s:%s" % (rid, relpath))
            after = {"relpath": relpath, "size": len(raw), "sha256": _sha(raw)}
            _require(after["sha256"] != rewrite_before[relpath]["sha256"],
                     "prep_expected_rewrite_unchanged:%s:%s" % (rid, relpath))
            record["rewrites"].append({"before": rewrite_before[relpath], "after": after})
        if command["name"] in _DIAGNOSTIC_MDRUNS:
            record["diagnostics"] = _bind_mdrun_diagnostics(
                rid, command, record, stdout, stderr)
        if command["name"] == "production_grompp":
            text = _decode_command_bytes(stdout, rid + ":grompp:stdout") + "\n" + \
                _decode_command_bytes(stderr, rid + ":grompp:stderr")
            verdict = _delegate(tier1.parse_technical, text, stage="production_grompp")
            _delegate(tier1.require_clean, verdict)
            record["technical_verdict"] = verdict
        record["command_receipt_digest"] = _digest(record)
    receipt = {"schema": PREP_RUN_COMMAND_RECEIPT_SCHEMA, "execution_run_id": rid,
               "subcommands": len(records), "production_mdrun_count": 0, "records": records}
    receipt["run_command_receipt_digest"] = _digest(receipt)
    return receipt


def _bind_raw_streams(rid, command, proc, stdout, stderr):
    """Bind the two O_EXCL raw-stream files the CHILD wrote. Their relpaths are derived from the command
    name, their bytes are re-read off disk, and both must agree with what the executor returned -- a PIPE
    capture could not survive a kill of this controller, so this is the only durable diagnostic."""
    rels = stream_relpaths(rid, command["name"])
    meta = getattr(proc, "stream_files", None)
    _require(isinstance(meta, dict) and set(meta) == {"stdout", "stderr"},
             "prep_raw_stream_meta_missing:%s:%s" % (rid, command["name"]))
    got = {"stdout": stdout, "stderr": stderr}
    rows = {}
    for role in ("stdout", "stderr"):
        row = meta[role]
        _require(isinstance(row, dict) and set(row) == {"relpath", "size", "sha256"},
                 "prep_raw_stream_row_keys_ne:%s:%s" % (rid, role))
        _require(row["relpath"] == rels[role],
                 "prep_raw_stream_relpath_ne_derived:%s:%s:%s" % (rid, role, row["relpath"]))
        candidate_root = os.path.dirname(command["cwd"])
        _require(command["cwd"] == os.path.join(candidate_root, rid),
                 "prep_raw_stream_cwd_ne_run_identity:%s" % rid)
        raw = _read_nofollow(os.path.join(candidate_root, rels[role]))
        _require(raw == got[role], "prep_raw_stream_bytes_ne_executor:%s:%s" % (rid, role))
        _require(row["size"] == len(raw) and row["sha256"] == _sha(raw),
                 "prep_raw_stream_row_ne_physical:%s:%s" % (rid, role))
        rows[role] = {"relpath": rels[role], "size": len(raw), "sha256": _sha(raw)}
    return rows


def _run_fixed_three_lanes(half, lane_plan, ledger, dispatch_counter):
    stop_event = threading.Event()
    dispatch_lock = threading.Lock()
    receipts, receipt_lock, failures = {}, threading.Lock(), []

    def run_lane(gpu_index, run_ids):
        lane_rows = []
        try:
            for rid in run_ids:
                _require(not stop_event.is_set(), "prep_lane_observed_shared_stop:gpu%d" % gpu_index)
                row = _execute_one_run(rid, ledger["runs"][rid], stop_event,
                                       dispatch_counter, dispatch_lock)
                lane_rows.append(row)
                with receipt_lock:
                    receipts[rid] = row
            return lane_rows
        except Exception:                                               # noqa: BLE001
            stop_event.set()
            raise

    with concurrent.futures.ThreadPoolExecutor(max_workers=contract.LANES_PER_NODE) as pool:
        futures = {lane: pool.submit(run_lane, spec["gpu_index"], spec["run_ids"])
                   for lane, spec in sorted(lane_plan.items())}
        for lane, future in futures.items():
            try:
                future.result()
            except Exception as exc:                                    # noqa: BLE001
                stop_event.set(); failures.append("%s:%s" % (lane, exc))
    _require(not failures, "prep_lane_failure:%s" % ";".join(failures))
    _require(not stop_event.is_set(), "prep_shared_stop_event_set")
    expected = _delegate(contract.enumerate_arm, half)
    _require(set(receipts) == set(expected), "prep_run_command_receipts_ne_114")
    return [receipts[rid] for rid in expected]


def _fixed_post_run_producer(run_id, row, base, toolchain, evidence_env):
    """Fixed physical TPR producer: direct bound ``gmx dump`` plus no-follow TPR/GRO/lineage reads."""
    _require(run_id == row["execution_run_id"], "post_run_identity_ne")
    _canonical_absolute(base, "post_run_base", must_exist=True, directory=True)
    tpr_rel = row["md_tpr_relpath"]
    argv = [toolchain["gmx_realpath"], "dump", "-s", tpr_rel]
    _delegate(contract.assert_env_clean, evidence_env)
    try:
        proc = subprocess.run(argv, cwd=base, env=dict(evidence_env), stdin=subprocess.DEVNULL,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
    except OSError as exc:
        raise PrepRunnerError("prep_tpr_dump_launch_failed:%s:%s" % (run_id, exc)) from exc
    _require(type(proc.returncode) is int and proc.returncode == 0,
             "prep_tpr_dump_rc_ne_zero:%s:%s" % (run_id, proc.returncode))
    stdout_text = _decode_command_bytes(proc.stdout, run_id + ":dump:stdout")
    stderr_text = _decode_command_bytes(proc.stderr, run_id + ":dump:stderr")
    combined = stdout_text + ("\n" if stdout_text and stderr_text else "") + stderr_text
    tpr_bytes = _read_nofollow(os.path.join(base, tpr_rel))
    transcript = {"argv": argv, "rc": proc.returncode, "stdout_text": combined,
                  "stdout_sha256": _sha(combined.encode("utf-8")),
                  "raw_stdout_text": stdout_text, "raw_stdout_sha256": _sha(bytes(proc.stdout)),
                  "raw_stderr_text": stderr_text, "stderr_sha256": _sha(bytes(proc.stderr)),
                  "source_relpath": tpr_rel, "source_size": len(tpr_bytes),
                  "source_sha256": _sha(tpr_bytes)}
    packing, _packing_sha, _packing_size = _read_json_exact(
        os.path.join(base, "packing_receipt.json"), final_lf=False)
    return {"tpr_dump": transcript, "tpr_bytes": tpr_bytes,
            "npt_gro_bytes": _read_nofollow(os.path.join(base, row["npt_gro_relpath"])),
            "packing_receipt": packing}


def _materialize_candidate(auth, run_ids):
    os.mkdir(auth["candidate_prep_root"], 0o700)
    _fsync_dir(os.path.dirname(auth["candidate_prep_root"]))
    stream_root = os.path.join(auth["candidate_prep_root"], PREP_RAW_STREAMS_RELROOT)
    os.mkdir(stream_root, 0o700)
    for rid in run_ids:
        os.mkdir(os.path.join(auth["candidate_prep_root"], rid), 0o700)
        os.mkdir(os.path.join(stream_root, rid), 0o700)
    _fsync_dir(stream_root)
    _fsync_dir(auth["candidate_prep_root"])


def _validate_mdrun_diagnostics_physical(rid, record, candidate_root):
    """Rebuild one diagnostic verdict from immutable physical logs, streams and archived PDB bytes."""
    name = record.get("name")
    _require(name in _DIAGNOSTIC_MDRUNS, "prep_diagnostic_record_command_invalid:%s" % rid)
    diagnostics = record.get("diagnostics")
    _require(isinstance(diagnostics, dict), "prep_diagnostic_record_absent:%s:%s" % (rid, name))
    native_relpath = _DIAGNOSTIC_NATIVE_LOG[name]
    output_rows = {row.get("relpath"): row for row in record.get("outputs", [])
                   if isinstance(row, dict)}
    native_row = output_rows.get(native_relpath)
    _require(isinstance(native_row, dict) and set(native_row) == {"relpath", "size", "sha256"}
             and type(native_row["size"]) is int and native_row["size"] > 0
             and _is_sha(native_row["sha256"]),
             "prep_diagnostic_native_log_row_invalid:%s:%s" % (rid, name))
    run_root = os.path.join(candidate_root, rid)
    native_raw = _read_nofollow(os.path.join(run_root, native_relpath))
    _require(len(native_raw) == native_row["size"] and _sha(native_raw) == native_row["sha256"],
             "prep_diagnostic_native_log_bytes_ne:%s:%s" % (rid, name))
    streams = record.get("raw_streams")
    _require(isinstance(streams, dict) and set(streams) == {"stdout", "stderr"},
             "prep_diagnostic_raw_streams_invalid:%s:%s" % (rid, name))
    _require(all(isinstance(streams[role], dict)
                 and set(streams[role]) == {"relpath", "size", "sha256"}
                 and streams[role]["relpath"] == stream_relpaths(rid, name)[role]
                 and type(streams[role]["size"]) is int and streams[role]["size"] >= 0
                 and _is_sha(streams[role]["sha256"])
                 for role in ("stdout", "stderr")),
             "prep_diagnostic_raw_stream_rows_invalid:%s:%s" % (rid, name))
    stream_raw = {role: _read_nofollow(os.path.join(candidate_root, streams[role]["relpath"]))
                  for role in ("stdout", "stderr")}
    for role in ("stdout", "stderr"):
        _require(len(stream_raw[role]) == streams[role]["size"]
                 and _sha(stream_raw[role]) == streams[role]["sha256"]
                 and streams[role]["size"] == record.get(role + "_size")
                 and streams[role]["sha256"] == record.get(role + "_sha256"),
                 "prep_diagnostic_raw_stream_bytes_ne:%s:%s:%s" % (rid, name, role))
    native_text = _decode_command_bytes(native_raw, rid + ":" + native_relpath)
    stdout_text = _decode_command_bytes(stream_raw["stdout"], rid + ":" + name + ":stdout")
    stderr_text = _decode_command_bytes(stream_raw["stderr"], rid + ":" + name + ":stderr")

    if name != "em_mdrun":
        _require(set(diagnostics) == {"policy", "verdict"} and diagnostics["policy"] == "zero",
                 "prep_zero_diagnostic_record_shape_ne:%s:%s" % (rid, name))
        rebuilt = _delegate(physical.assess_mdrun_diagnostics, name, native_text,
                            stdout_text, stderr_text, [])
        _require(diagnostics["verdict"] == rebuilt,
                 "prep_zero_diagnostic_verdict_ne_physical:%s:%s" % (rid, name))
        return set(), set()

    _require(set(diagnostics) == {"policy", "archive"}
             and diagnostics["policy"] == "permissive_archived",
             "prep_full_em_diagnostic_record_shape_ne:%s" % rid)
    archive_row = diagnostics["archive"]
    _require(isinstance(archive_row, dict)
             and set(archive_row) == {"relpath", "size", "sha256", "payload_digest"}
             and archive_row["relpath"] == PREP_FULL_EM_DIAGNOSTIC_ARCHIVE_RELNAME
             and type(archive_row["size"]) is int and archive_row["size"] > 0
             and _is_sha(archive_row["sha256"]) and _is_sha(archive_row["payload_digest"]),
             "prep_full_em_archive_row_invalid:%s" % rid)
    archive_path = os.path.join(run_root, PREP_FULL_EM_DIAGNOSTIC_ARCHIVE_RELNAME)
    archive, archive_sha, archive_size = _read_json_exact(archive_path, final_lf=False)
    _require(isinstance(archive, dict), "prep_full_em_archive_not_object:%s" % rid)
    _require(archive_size == archive_row["size"] and archive_sha == archive_row["sha256"]
             and archive.get("archive_digest") == archive_row["payload_digest"],
             "prep_full_em_archive_row_ne_physical:%s" % rid)
    archived_verdict = archive.get("verdict") if isinstance(archive, dict) else None
    step_rows = archived_verdict.get("step_pdb_artifacts") if isinstance(archived_verdict, dict) else None
    _require(isinstance(step_rows, list), "prep_full_em_archive_step_rows_invalid:%s" % rid)
    for row in step_rows:
        _require(isinstance(row, dict) and set(row) == {"relpath", "size", "sha256"},
                 "prep_full_em_archive_step_row_invalid:%s" % rid)
        raw = _read_nofollow(os.path.join(run_root, row["relpath"]))
        _require(len(raw) == row["size"] and _sha(raw) == row["sha256"],
                 "prep_full_em_archive_step_bytes_ne:%s:%s" % (rid, row["relpath"]))
    rebuilt_verdict = _delegate(physical.assess_mdrun_diagnostics, name, native_text,
                                stdout_text, stderr_text, step_rows)
    rebuilt_archive = _delegate(physical.build_full_em_diagnostic_archive, rid, native_row,
                                streams, rebuilt_verdict)
    _require(archive == rebuilt_archive,
             "prep_full_em_archive_ne_physical_rebuild:%s" % rid)
    dynamic = {PREP_FULL_EM_DIAGNOSTIC_ARCHIVE_RELNAME}
    dynamic.update(row["relpath"] for row in step_rows)
    directories = ({PREP_FULL_EM_DIAGNOSTIC_DIR_RELNAME} if step_rows else set())
    return dynamic, directories


def _validate_exact_run_outputs(candidate_root, ledger, command_receipts, root_extras=()):
    expected_run_ids = list(ledger["runs"])
    _require(isinstance(command_receipts, list)
             and [row.get("execution_run_id") for row in command_receipts] == expected_run_ids,
             "prep_exact_output_command_receipts_ne_run_roster")
    receipt_by_id = {row["execution_run_id"]: row for row in command_receipts}
    root_children = sorted(os.listdir(candidate_root))
    _require(isinstance(root_extras, tuple)
             and root_children == sorted(expected_run_ids + [PREP_RAW_STREAMS_RELROOT]
                                         + list(root_extras)),
             "prep_candidate_root_children_ne_exact_run_roster")
    stream_root = os.path.join(candidate_root, PREP_RAW_STREAMS_RELROOT)
    _require(os.path.isdir(stream_root) and not os.path.islink(stream_root)
             and sorted(os.listdir(stream_root)) == sorted(expected_run_ids),
             "prep_raw_stream_root_ne_exact_run_roster")
    for rid, commands in ledger["runs"].items():
        expected = {relpath for command in commands
                    for key in ("expected_outputs", "expected_rewrites") for relpath in command[key]}
        command_receipt = receipt_by_id[rid]
        _require(isinstance(command_receipt, dict)
                 and command_receipt.get("schema") == PREP_RUN_COMMAND_RECEIPT_SCHEMA
                 and command_receipt.get("run_command_receipt_digest") == _digest(
                     {key: value for key, value in command_receipt.items()
                      if key != "run_command_receipt_digest"}),
                 "prep_exact_output_run_receipt_invalid:%s" % rid)
        _require(isinstance(command_receipt.get("records"), list)
                 and all(isinstance(record, dict) for record in command_receipt["records"]),
                 "prep_exact_output_command_records_invalid:%s" % rid)
        dynamic, dynamic_directories = set(), set()
        diagnostic_records = [record for record in command_receipt.get("records", [])
                              if record.get("name") in _DIAGNOSTIC_MDRUNS]
        _require([record.get("name") for record in diagnostic_records] == [
            "packing_monomer_mdrun", "em_mdrun", "nvt_mdrun", "npt_mdrun"],
            "prep_diagnostic_record_roster_ne:%s" % rid)
        for record in diagnostic_records:
            files, directories = _validate_mdrun_diagnostics_physical(rid, record, candidate_root)
            dynamic.update(files); dynamic_directories.update(directories)
        expected.update(dynamic)
        # The child-written streams are a separate exact domain so the run cwd remains empty for prepare.
        names = [command["name"] for command in commands]
        _require(len(set(names)) == len(names), "prep_subcommand_names_not_unique:%s" % rid)
        expected_directories = set()
        for relpath in expected:
            parent = os.path.dirname(relpath)
            while parent:
                expected_directories.add(parent)
                parent = os.path.dirname(parent)
        expected_directories.update(dynamic_directories)
        observed, observed_directories = set(), set()
        base = os.path.join(candidate_root, rid)
        _require(os.path.isdir(base) and not os.path.islink(base),
                 "prep_output_run_root_not_plain_directory:%s" % rid)
        for directory, dirnames, filenames in os.walk(base, topdown=True, followlinks=False):
            for name in dirnames:
                child = os.path.join(directory, name)
                _require(os.path.isdir(child) and not os.path.islink(child),
                         "prep_output_symlink_directory:%s:%s" % (rid, name))
                observed_directories.add(os.path.relpath(child, base))
            for name in filenames:
                path = os.path.join(directory, name)
                info = os.lstat(path)
                _require(stat.S_ISREG(info.st_mode) and not stat.S_ISLNK(info.st_mode),
                         "prep_output_not_regular:%s:%s" % (rid, name))
                observed.add(os.path.relpath(path, base))
        _require(observed == expected,
                 "prep_output_domain_ne_ledger:%s:missing=%s:extra=%s" %
                 (rid, sorted(expected - observed), sorted(observed - expected)))
        _require(observed_directories == expected_directories,
                 "prep_output_directory_domain_ne_ledger:%s:missing=%s:extra=%s" %
                 (rid, sorted(expected_directories - observed_directories),
                  sorted(observed_directories - expected_directories)))
        diagnostic_root = os.path.join(stream_root, rid)
        _require(os.path.isdir(diagnostic_root) and not os.path.islink(diagnostic_root),
                 "prep_raw_stream_run_root_not_plain_directory:%s" % rid)
        expected_stream_files = sorted(
            os.path.basename(relpath)
            for command in commands
            for relpath in stream_relpaths(rid, command["name"]).values())
        _require(sorted(os.listdir(diagnostic_root)) == expected_stream_files
                 and all(os.path.isfile(os.path.join(diagnostic_root, name))
                         and not os.path.islink(os.path.join(diagnostic_root, name))
                         for name in expected_stream_files),
                 "prep_raw_stream_output_domain_ne_ledger:%s" % rid)
    return True


def _validate_readonly_tree(root):
    for base, dirnames, filenames in os.walk(root, topdown=True, followlinks=False):
        info = os.lstat(base)
        _require(stat.S_ISDIR(info.st_mode) and not stat.S_ISLNK(info.st_mode)
                 and info.st_mode & 0o222 == 0, "prep_final_directory_not_readonly:%s" %
                 os.path.relpath(base, root))
        for name in dirnames:
            path = os.path.join(base, name)
            child = os.lstat(path)
            _require(stat.S_ISDIR(child.st_mode) and not stat.S_ISLNK(child.st_mode),
                     "prep_final_child_not_plain_directory:%s" % os.path.relpath(path, root))
        for name in filenames:
            path = os.path.join(base, name)
            child = os.lstat(path)
            _require(stat.S_ISREG(child.st_mode) and not stat.S_ISLNK(child.st_mode)
                     and child.st_mode & 0o222 == 0,
                     "prep_final_leaf_not_readonly_regular:%s" % os.path.relpath(path, root))
    return True


def _validate_success_raw_streams(rid, record, root):
    """The consumer re-reads the two child-written stream files off disk. Their digests must equal the
    record's own stdout/stderr digests -- so a receipt can neither omit the diagnostic nor describe bytes
    that are not there."""
    streams = record.get("raw_streams")
    _require(isinstance(streams, dict) and set(streams) == {"stdout", "stderr"},
             "prep_command_raw_streams_ne:%s:%s" % (rid, record.get("name")))
    derived = stream_relpaths(rid, record["name"])
    for role in ("stdout", "stderr"):
        row = streams[role]
        _require(isinstance(row, dict) and set(row) == {"relpath", "size", "sha256"}
                 and row["relpath"] == derived[role],
                 "prep_command_raw_stream_row_invalid:%s:%s" % (rid, role))
        raw = _read_nofollow(os.path.join(root, row["relpath"]))
        _require(len(raw) == row["size"] and _sha(raw) == row["sha256"],
                 "prep_command_raw_stream_bytes_ne_physical:%s:%s" % (rid, role))
        _require(row["sha256"] == record["%s_sha256" % role]
                 and row["size"] == record["%s_size" % role],
                 "prep_command_raw_stream_ne_record_digest:%s:%s" % (rid, role))
    return True


def _validate_command_receipts_physical(commands, manifest, root):
    half = manifest["half"]
    expected_ids = _delegate(contract.enumerate_arm, half)
    _require(isinstance(commands, dict) and commands.get("schema") ==
             PREP_COMMAND_RECEIPTS_SCHEMA
             and commands.get("half") == half and commands.get("n_runs") == len(expected_ids)
             and isinstance(commands.get("receipts"), list)
             and [item.get("execution_run_id") for item in commands["receipts"]] == expected_ids,
             "prep_command_receipt_body_ne_canonical114")
    _require(commands.get("command_receipts_digest") == _digest(
        {k: v for k, v in commands.items() if k != "command_receipts_digest"}),
        "prep_command_receipts_digest_ne_recomputed")
    by_id = {item["execution_run_id"]: item for item in commands["receipts"]}
    for rid in expected_ids:
        item = by_id[rid]
        expected_item_keys = {"schema", "execution_run_id", "subcommands",
                              "production_mdrun_count", "records", "run_command_receipt_digest"}
        _require(isinstance(item, dict) and set(item) == expected_item_keys
                 and item["schema"] == PREP_RUN_COMMAND_RECEIPT_SCHEMA
                 and item["subcommands"] == len(PREP_SUBCOMMAND_ORDER)
                 and item["production_mdrun_count"] == 0
                 and item["run_command_receipt_digest"] == _digest(
                     {k: v for k, v in item.items() if k != "run_command_receipt_digest"}),
                 "prep_run_command_receipt_ne:%s" % rid)
        planned = manifest["subcommand_ledger"]["runs"][rid]
        records = item["records"]
        _require(isinstance(records, list) and len(records) == len(planned),
                 "prep_command_record_count_ne_plan:%s" % rid)
        final_rows = {}
        for index, (record, command) in enumerate(zip(records, planned)):
            base_keys = {"index", "name", "logical_stage", "argv", "env", "cwd", "stdin_text",
                         "stdout_relpath", "rc", "stdout_size", "stdout_sha256", "stderr_size",
                         "stderr_sha256", "outputs", "rewrites", "raw_streams",
                         "command_receipt_digest"}
            if command["name"] == "production_grompp":
                base_keys.add("technical_verdict")
            if command["name"] in _DIAGNOSTIC_MDRUNS:
                base_keys.add("diagnostics")
            _require(isinstance(record, dict) and set(record) == base_keys
                     and (record["index"], record["name"], record["logical_stage"], record["argv"],
                          record["env"], record["cwd"], record["stdin_text"],
                          record["stdout_relpath"], record["rc"]) ==
                         (index, command["name"], command["logical_stage"], command["argv"],
                          command["env"], command["cwd"], command["stdin_text"],
                          command["stdout_relpath"], 0)
                     and type(record["stdout_size"]) is int and record["stdout_size"] >= 0
                     and type(record["stderr_size"]) is int and record["stderr_size"] >= 0
                     and _is_sha(record["stdout_sha256"]) and _is_sha(record["stderr_sha256"])
                     and _validate_success_raw_streams(rid, record, root)
                     and record["command_receipt_digest"] == _digest(
                         {k: v for k, v in record.items() if k != "command_receipt_digest"}),
                     "prep_command_record_ne_plan:%s:%d" % (rid, index))
            if command["name"] in _DIAGNOSTIC_MDRUNS:
                _validate_mdrun_diagnostics_physical(rid, record, root)
            output_rows = record["outputs"]
            _require(isinstance(output_rows, list)
                     and [row.get("relpath") for row in output_rows] == command["expected_outputs"],
                     "prep_command_output_rows_ne_plan:%s:%d" % (rid, index))
            for row in output_rows:
                _require(isinstance(row, dict) and set(row) == {"relpath", "size", "sha256"}
                         and type(row["size"]) is int and row["size"] > 0 and _is_sha(row["sha256"]),
                         "prep_command_output_row_invalid:%s:%s" % (rid, row.get("relpath")))
                final_rows[row["relpath"]] = row
            rewrite_rows = record["rewrites"]
            _require(isinstance(rewrite_rows, list) and len(rewrite_rows) == len(command["expected_rewrites"])
                     and [row.get("after", {}).get("relpath") for row in rewrite_rows]
                     == command["expected_rewrites"],
                     "prep_command_rewrite_rows_ne_plan:%s:%d" % (rid, index))
            for rewrite in rewrite_rows:
                _require(isinstance(rewrite, dict) and set(rewrite) == {"before", "after"},
                         "prep_command_rewrite_row_invalid:%s" % rid)
                for state in ("before", "after"):
                    row = rewrite[state]
                    _require(isinstance(row, dict) and set(row) == {"relpath", "size", "sha256"}
                             and type(row["size"]) is int and row["size"] > 0
                             and _is_sha(row["sha256"]),
                             "prep_command_rewrite_state_invalid:%s:%s" % (rid, state))
                _require(rewrite["before"]["sha256"] != rewrite["after"]["sha256"],
                         "prep_command_rewrite_not_changed:%s" % rid)
                final_rows[rewrite["after"]["relpath"]] = rewrite["after"]
        expected_relpaths = {relpath for command in planned
                             for key in ("expected_outputs", "expected_rewrites")
                             for relpath in command[key]}
        _require(set(final_rows) == expected_relpaths,
                 "prep_command_final_rows_ne_output_domain:%s" % rid)
        for relpath, row in final_rows.items():
            raw = _read_nofollow(os.path.join(root, rid, relpath))
            _require(len(raw) == row["size"] and _sha(raw) == row["sha256"],
                     "prep_command_final_output_bytes_ne:%s:%s" % (rid, relpath))
    return [by_id[rid]["run_command_receipt_digest"] for rid in expected_ids]


def _validate_receipt_physical_closures(receipt, half, root, command_digests):
    expected_ids = _delegate(contract.enumerate_arm, half)
    closures = receipt.get("physical_tpr_closure_114")
    boxes = receipt.get("actual_box_manifest_114")
    _require(isinstance(closures, list) and len(closures) == len(expected_ids)
             and [row.get("execution_run_id") for row in closures] == expected_ids,
             "prep_physical_tpr_closures_ne_canonical114")
    _require(isinstance(boxes, list) and len(boxes) == len(expected_ids)
             and [row.get("execution_run_id") for row in boxes] == expected_ids,
             "prep_actual_boxes_ne_canonical114")
    _require(receipt.get("run_command_receipt_digests") == command_digests,
             "prep_receipt_run_command_digests_ne_physical_commands")
    for closure in closures:
        rid = closure["execution_run_id"]
        _require(closure.get("tpr_closure_digest") == _digest(
            {k: v for k, v in closure.items() if k != "tpr_closure_digest"}),
            "prep_tpr_closure_digest_ne:%s" % rid)
        for prefix in ("md_tpr", "npt_gro", "packing_receipt"):
            relpath = closure.get(prefix + "_relpath")
            _require(isinstance(relpath, str), "prep_tpr_closure_relpath_invalid:%s:%s" % (rid, prefix))
            raw = _read_nofollow(os.path.join(root, rid, relpath))
            _require(len(raw) == closure.get(prefix + "_size")
                     and _sha(raw) == closure.get(prefix + "_sha256"),
                     "prep_tpr_closure_physical_bytes_ne:%s:%s" % (rid, prefix))

    # ACQUISITION RE-QUALIFICATION: rebuild the half receipt from the 114 nested projections and compare
    # it verbatim.  Without this the acquisition qualification could be deleted, or replaced by a
    # self-consistent forgery, and no consumer would notice.
    _require(receipt.get("acquisition_digest") == physical.acquisition_digest(),
             "prep_receipt_acquisition_digest_ne_frozen")
    projections = []
    for closure in closures:
        proj = closure.get("acquisition_projection")
        _require(isinstance(proj, dict), "prep_tpr_closure_acquisition_projection_absent:%s"
                 % closure["execution_run_id"])
        projections.append(proj)
    rebuilt = _delegate(
        physical.assert_arm_acquisition_projection, half, expected_ids, projections,
        [{"execution_run_id": c["execution_run_id"], "md_tpr_relpath": c["md_tpr_relpath"],
          "md_tpr_size": c["md_tpr_size"], "md_tpr_sha256": c["md_tpr_sha256"]} for c in closures])
    _require(rebuilt["arm_projection_digest"] == receipt.get("acquisition_arm_projection_digest"),
             "prep_receipt_acquisition_arm_digest_ne_rebuilt")
    _require(rebuilt == receipt.get("acquisition_projection_receipt"),
             "prep_receipt_acquisition_projection_receipt_ne_rebuilt")
    bound = receipt.get("b2_npt_gro_operational_ceiling")
    gate = receipt.get("b2_npt_gro_terminal_gate")
    if half == "B1":
        _require(bound is None and gate is None,
                 "b1_receipt_contains_b2_npt_gro_authority")
    else:
        validate_b2_npt_gro_operational_ceiling(bound)
        rebuilt_gate = enforce_b2_npt_gro_terminal_gate(bound, closures)
        _require(gate == rebuilt_gate,
                 "b2_npt_gro_terminal_gate_ne_physical_114_rebuild")
    return True


def _fsync_and_freeze_tree(root):
    for base, dirnames, filenames in os.walk(root, topdown=False, followlinks=False):
        for name in filenames:
            path = os.path.join(base, name)
            info = os.lstat(path)
            _require(stat.S_ISREG(info.st_mode) and not stat.S_ISLNK(info.st_mode),
                     "prep_candidate_leaf_not_regular:%s" % os.path.relpath(path, root))
            descriptor = os.open(path, os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
            try:
                os.fsync(descriptor)
            finally:
                os.close(descriptor)
            os.chmod(path, 0o444, follow_symlinks=False)
        _require(not any(os.path.islink(os.path.join(base, name)) for name in dirnames),
                 "prep_candidate_symlink_directory")
        os.chmod(base, 0o555, follow_symlinks=False)
        _fsync_dir(base)


def _rename_noreplace(source, target):
    libc = ctypes.CDLL(None, use_errno=True)
    _require(hasattr(libc, "renameat2"), "prep_renameat2_unavailable")
    result = libc.renameat2(-100, source.encode(), -100, target.encode(), ctypes.c_uint(1))
    if result != 0:
        code = ctypes.get_errno()
        if code == errno.EEXIST:
            raise PrepRunnerError("prep_final_root_exists:%s" % target)
        raise PrepRunnerError("prep_atomic_promote_failed:errno=%d" % code)
    _fsync_dir(os.path.dirname(target))


def _authority_file_row(path, relpath, payload_digest):
    raw = _read_nofollow(path)
    return {"relpath": relpath, "size": len(raw), "sha256": _sha(raw),
            "payload_digest": payload_digest}


def _persist_no_execution_failure(auth, lease, reason, candidate_present):
    body = {"schema": PREP_NO_EXECUTION_FAILURE_SCHEMA,
            "status": PREP_NO_EXECUTION_FAILURE_STATUS, "half": auth["half"],
            "authorization_digest": auth["authorization_digest"], "reason": str(reason),
            "subcommands_dispatched": 0, "candidate_present": bool(candidate_present),
            "authorization_consumed": True, "retry_permitted": False,
            "resource_lease_sha256": lease["sha256"]}
    body["failure_digest"] = _digest(body)
    _persist_json_o_excl(auth["no_execution_failure_path"], body, final_lf=False, mode=0o444)
    if candidate_present:
        _fsync_and_freeze_tree(auth["candidate_prep_root"])
    _delegate(smoke.release_global_resource_lease, lease, auth["authorization_digest"])
    return body


def _run_prep_public_core(prep_manifest_path, prep_authorization_path, post_run_producer,
                          *, retain_resource_lease_on_success=False,
                          b2_npt_gro_operational_ceiling=None):
    """Private injectable seam; the public entry fixes the producer and exposes only two authority paths."""
    _require(callable(post_run_producer), "post_run_producer_not_callable")
    context = _preclaim_physical_gate(prep_manifest_path, prep_authorization_path)
    auth, manifest = context["auth"], context["manifest"]
    if auth["half"] == "B2":
        validate_b2_npt_gro_operational_ceiling(
            b2_npt_gro_operational_ceiling)
    else:
        _require(b2_npt_gro_operational_ceiling is None,
                 "b1_prep_received_b2_npt_gro_ceiling")
    lease = _delegate(smoke.acquire_global_resource_lease, auth, context["live_node"])
    claim, candidate_present = None, False
    dispatch_counter = {"count": 0}
    try:
        claim = _delegate(smoke.claim_authorization, auth)
        _materialize_candidate(auth, _delegate(contract.enumerate_arm, auth["half"]))
        candidate_present = True
        command_receipts = _run_fixed_three_lanes(
            auth["half"], manifest["lane_plan"], manifest["subcommand_ledger"], dispatch_counter)
        _validate_exact_run_outputs(auth["candidate_prep_root"], manifest["subcommand_ledger"],
                                    command_receipts)
    except Exception as exc:                                            # noqa: BLE001
        candidate_present = (candidate_present
                             or (os.path.isdir(auth["candidate_prep_root"])
                                 and not os.path.islink(auth["candidate_prep_root"])))
        if dispatch_counter["count"] == 0 and claim is not None:
            _persist_no_execution_failure(auth, lease, exc, candidate_present)
        elif claim is None:
            _delegate(smoke.release_global_resource_lease, lease, auth["authorization_digest"])
        elif candidate_present:
            # Once a real subcommand has dispatched the AUTH is consumed and the exact lease remains held.
            # Isolate the partial bytes for forensics; there is deliberately no retry or execution recovery.
            _fsync_and_freeze_tree(auth["candidate_prep_root"])
        raise

    rows, source_rows = manifest["tpr_rows"], manifest["preflight"]["source_closure"]
    plan_index = context["plan_index"]
    evidence_env_by_run = {rid: manifest["subcommand_ledger"]["runs"][rid][-1]["env"]
                           for rid in _delegate(contract.enumerate_arm, auth["half"])}
    closures, boxes = [], []
    try:
        for row in rows:
            rid = row["execution_run_id"]
            base = os.path.join(auth["candidate_prep_root"], rid)
            evidence = post_run_producer(rid, row, base, context["toolchain"], evidence_env_by_run[rid])
            plan_summary = validate_plan_row(row, plan_index["index"])
            closure = validate_physical_tpr_closure(row, plan_summary, source_rows, evidence,
                                                    context["toolchain"], base)
            closures.append(closure)
            matrix = closure["box_matrix_nm"]
            boxes.append({"execution_run_id": rid, "plan_run_id": row["plan_run_id"],
                          "box_nm": [matrix[i][i] for i in range(3)], "box_matrix_nm": matrix,
                          "work_root_relname": rid,
                          "md_tpr_relpath": closure["md_tpr_relpath"],
                          "md_tpr_size": closure["md_tpr_size"],
                          "md_tpr_sha256": closure["md_tpr_sha256"],
                          "npt_gro_relpath": closure["npt_gro_relpath"],
                          "npt_gro_size": closure["npt_gro_size"],
                          "npt_gro_sha256": closure["npt_gro_sha256"]})
    except Exception:                                                   # noqa: BLE001
        _fsync_and_freeze_tree(auth["candidate_prep_root"])
        raise

    # B2 CAPACITY ACCEPTANCE GATE -- U came from the complete physical B1 receipt
    # before this AUTH was consumed.  It is not a natural-size theorem: a random-
    # solvation exceedance is a legal fail-closed generation burn.  The check is
    # nevertheless complete (114/114) and occurs before receipt write, freeze,
    # rename or terminal creation; U is never raised from B2 observations.
    b2_npt_gro_gate = None
    if auth["half"] == "B2":
        b2_npt_gro_gate = enforce_b2_npt_gro_terminal_gate(
            b2_npt_gro_operational_ceiling, closures)

    # ---- ACQUISITION GATE: 114/114 must project the SAME frozen acquisition BEFORE anything is written,
    # frozen, renamed or made terminal.  A generation that minted scientifically insufficient production
    # inputs must not be able to leave a receipt behind claiming otherwise.
    try:
        acquisition_receipt = _delegate(
            physical.assert_arm_acquisition_projection, auth["half"],
            _delegate(contract.enumerate_arm, auth["half"]),
            [c["acquisition_projection"] for c in closures],
            [{"execution_run_id": c["execution_run_id"], "md_tpr_relpath": c["md_tpr_relpath"],
              "md_tpr_size": c["md_tpr_size"], "md_tpr_sha256": c["md_tpr_sha256"]} for c in closures])
    except PrepRunnerError:
        _fsync_and_freeze_tree(auth["candidate_prep_root"])
        raise

    activation = context["activation"]
    native_manifest = smoke._read_json(os.path.join(auth["stage2_native_root"], "manifests",
                                                     "native_itp_manifest.json"))[0]
    golden = _delegate(assets.native_itp_manifest_golden, native_manifest)
    _require(golden == activation.get("exact38_native_itp_manifest_golden"),
             "stage2_manifest_golden_ne_activation")
    command_body = {"schema": PREP_COMMAND_RECEIPTS_SCHEMA, "half": auth["half"],
                    "n_runs": len(command_receipts), "receipts": command_receipts}
    command_body["command_receipts_digest"] = _digest(command_body)
    _persist_json_o_excl(os.path.join(auth["candidate_prep_root"], PREP_COMMAND_RECEIPTS_RELNAME),
                         command_body, final_lf=False)
    receipt = build_prep_receipt(auth["half"], rows, plan_index, status=STATUS_BY_HALF[auth["half"]],
                                 source_authenticated=True, box_ledger=boxes,
                                 extra={"acquisition_digest": physical.acquisition_digest(),
                                        "acquisition_arm_projection_digest":
                                        acquisition_receipt["arm_projection_digest"],
                                        "acquisition_projection_receipt": acquisition_receipt,
                                        "claim_path": claim, "authorization_digest": auth["authorization_digest"],
                                        "resource_lease": lease, "stage2_attempt_id": activation["attempt_id"],
                                        "stage2_registry_json_sha256": context["registry_sha"],
                                        "stage2_manifest_golden": golden,
                                        "stage2_packing_config_binding": context["stage2_packing"],
                                        "stage2_source_closure_digest":
                                        context["tier2"]["stage2_source_closure_digest"],
                                        "tier2_package_outer_digest":
                                        context["tier2"]["package"]["package_outer_digest"],
                                        "tier2_terminal_digest":
                                        context["tier2"]["terminal"]["terminal_digest"],
                                        "measured_throughput":
                                        context["tier2"]["package"]["measured_throughput"],
                                        "capacity_observation": context["capacity"],
                                        "source_closure_digest": context["source_closure_digest"],
                                        "code_closure_digest": context["code_closure_digest"],
                                        "physical_jit_chain": context["jit_summary"],
                                        "subcommand_ledger_digest":
                                        manifest["subcommand_ledger"]["ledger_digest"],
                                        "command_receipts_digest": command_body["command_receipts_digest"],
                                        "run_command_receipt_digests":
                                        [item["run_command_receipt_digest"] for item in command_receipts],
                                        "physical_tpr_closure_114": closures,
                                        "b2_npt_gro_operational_ceiling":
                                        b2_npt_gro_operational_ceiling,
                                        "b2_npt_gro_terminal_gate": b2_npt_gro_gate})
    _persist_json_o_excl(os.path.join(auth["candidate_prep_root"], PREP_RECEIPT_RELNAME),
                         receipt, final_lf=False)
    _fsync_and_freeze_tree(auth["candidate_prep_root"])
    _rename_noreplace(auth["candidate_prep_root"], auth["authorized_prep_root"])
    receipt_row = _authority_file_row(os.path.join(auth["authorized_prep_root"], PREP_RECEIPT_RELNAME),
                                      PREP_RECEIPT_RELNAME, receipt["prep_receipt_digest"])
    commands_row = _authority_file_row(
        os.path.join(auth["authorized_prep_root"], PREP_COMMAND_RECEIPTS_RELNAME),
        PREP_COMMAND_RECEIPTS_RELNAME, command_body["command_receipts_digest"])
    terminal = {"schema": PREP_TERMINAL_SCHEMA, "status": PREP_TERMINAL_STATUS[auth["half"]],
                "half": auth["half"], "authorization_digest": auth["authorization_digest"],
                "resource_lease_sha256": lease["sha256"], "prep_receipt": receipt_row,
                "command_receipts": commands_row, "production_mdrun_count": 0}
    terminal["terminal_digest"] = _digest(terminal)
    _persist_json_o_excl(auth["terminal_path"], terminal, final_lf=False, mode=0o444)
    if not retain_resource_lease_on_success:
        _delegate(smoke.release_global_resource_lease, lease, auth["authorization_digest"])
    else:
        _require(_delegate(smoke._classify_global_lease_owner, lease) ==
                 smoke.LEASE_EXACT_OWNER,
                 "prep_retained_resource_lease_ne_exact_owner")
    result = {"receipt": receipt, "terminal": terminal}
    if retain_resource_lease_on_success:
        result["resource_lease_retained"] = True
    return result


def run_prep(prep_manifest_path, prep_authorization_path):
    """PUBLIC preparation boundary: exactly two canonical authority paths and one fixed supervisor."""
    fixed_b2 = fixed_prep_locators("B2")
    _require((prep_manifest_path, prep_authorization_path) !=
             (fixed_b2["manifest_path"], fixed_b2["authorization_path"]),
             "b2_prep_requires_combined_common_null_entry")
    return _run_prep_public_core(prep_manifest_path, prep_authorization_path, _fixed_post_run_producer)


def _run_b2_prep_retaining_global_lease(
        prep_manifest_path, prep_authorization_path,
        b2_npt_gro_operational_ceiling):
    """Private fixed handoff for the single combined B2+null public boundary."""
    fixed = fixed_prep_locators("B2")
    _require(prep_manifest_path == fixed["manifest_path"]
             and prep_authorization_path == fixed["authorization_path"],
             "retained_prep_paths_ne_fixed_B2_authority")
    result = _run_prep_public_core(
        prep_manifest_path, prep_authorization_path, _fixed_post_run_producer,
        retain_resource_lease_on_success=True,
        b2_npt_gro_operational_ceiling=b2_npt_gro_operational_ceiling)
    _require(result["receipt"].get("half") == "B2"
             and result["resource_lease_retained"] is True
             and result["receipt"].get("b2_npt_gro_operational_ceiling") ==
             b2_npt_gro_operational_ceiling,
             "retained_prep_not_B2_terminal")
    return result


def validate_prep_terminal(prep_manifest_path, prep_authorization_path, *, require_live_lease=False):
    """Consumer-side terminal validation; it never dispatches a subcommand."""
    auth, manifest, _hold, _go = _load_and_validate_authority_chain(
        prep_manifest_path, prep_authorization_path)
    root = _canonical_absolute(auth["authorized_prep_root"], "prep_final_root",
                               must_exist=True, directory=True)
    terminal, terminal_sha, terminal_size = _read_json_exact(auth["terminal_path"], final_lf=False)
    expected_keys = {"schema", "status", "half", "authorization_digest", "resource_lease_sha256",
                     "prep_receipt", "command_receipts", "production_mdrun_count", "terminal_digest"}
    _require(isinstance(terminal, dict) and frozenset(terminal) == expected_keys,
             "prep_terminal_keys_ne")
    _require(terminal["schema"] == PREP_TERMINAL_SCHEMA
             and terminal["status"] == PREP_TERMINAL_STATUS[auth["half"]]
             and terminal["half"] == auth["half"]
             and terminal["authorization_digest"] == auth["authorization_digest"]
             and terminal["production_mdrun_count"] == 0,
             "prep_terminal_identity_ne")
    _require(terminal["terminal_digest"] == _digest({k: v for k, v in terminal.items()
                                                     if k != "terminal_digest"}),
             "prep_terminal_digest_ne")
    payloads = {}
    for key, relpath in (("prep_receipt", PREP_RECEIPT_RELNAME),
                         ("command_receipts", PREP_COMMAND_RECEIPTS_RELNAME)):
        row = terminal[key]
        _require(isinstance(row, dict) and frozenset(row) ==
                 {"relpath", "size", "sha256", "payload_digest"}
                 and row["relpath"] == relpath and type(row["size"]) is int and row["size"] > 0
                 and _is_sha(row["sha256"]) and _is_sha(row["payload_digest"]),
                 "prep_terminal_row_invalid:%s" % key)
        path = os.path.join(root, relpath)
        raw = _read_nofollow(path)
        _require(len(raw) == row["size"] and _sha(raw) == row["sha256"],
                 "prep_terminal_payload_bytes_ne:%s" % key)
        payloads[key] = _read_json_exact(path, final_lf=False)[0]
    receipt, commands = payloads["prep_receipt"], payloads["command_receipts"]
    _require(receipt.get("schema") == PREP_RECEIPT_SCHEMA
             and receipt.get("status") == STATUS_BY_HALF[auth["half"]]
             and receipt.get("source_authenticated") is True
             and receipt.get("authorization_digest") == auth["authorization_digest"]
             and receipt.get("n_runs") == contract.RUNS_PER_ARM
             and receipt.get("production_mdrun_count") == 0,
             "prep_terminal_receipt_identity_ne")
    _require(receipt.get("prep_receipt_digest") == _digest(
        {k: v for k, v in receipt.items() if k != "prep_receipt_digest"})
        == terminal["prep_receipt"]["payload_digest"], "prep_terminal_receipt_digest_ne")
    _require(commands.get("command_receipts_digest") == _digest(
        {k: v for k, v in commands.items() if k != "command_receipts_digest"})
        == terminal["command_receipts"]["payload_digest"], "prep_terminal_commands_digest_ne")
    _require(commands.get("n_runs") == contract.RUNS_PER_ARM
             and len(commands.get("receipts", [])) == contract.RUNS_PER_ARM,
             "prep_terminal_commands_ne_114")
    expected_ids = _delegate(contract.enumerate_arm, auth["half"])
    _require([item.get("execution_run_id") for item in commands["receipts"]] == expected_ids,
             "prep_terminal_command_receipt_order_ne")
    for item in commands["receipts"]:
        _require(item.get("subcommands") == len(PREP_SUBCOMMAND_ORDER)
                 and item.get("production_mdrun_count") == 0
                 and item.get("run_command_receipt_digest") == _digest(
                     {k: v for k, v in item.items() if k != "run_command_receipt_digest"}),
                 "prep_terminal_run_command_receipt_invalid:%s" % item.get("execution_run_id"))
    _validate_exact_run_outputs(root, manifest["subcommand_ledger"], commands["receipts"],
                                (PREP_RECEIPT_RELNAME, PREP_COMMAND_RECEIPTS_RELNAME))
    _validate_readonly_tree(root)
    physical_command_digests = _validate_command_receipts_physical(commands, manifest, root)
    _require(receipt.get("command_receipts_digest") == commands["command_receipts_digest"],
             "prep_receipt_command_body_digest_ne_terminal_payload")
    _validate_receipt_physical_closures(receipt, auth["half"], root,
                                        physical_command_digests)
    lease = receipt.get("resource_lease")
    _require(isinstance(lease, dict) and frozenset(lease) == {"path", "body", "sha256"}
             and lease["sha256"] == terminal["resource_lease_sha256"],
             "prep_terminal_lease_ne_receipt")
    relation = smoke._classify_global_lease_owner(lease)
    if require_live_lease:
        _require(relation == smoke.LEASE_EXACT_OWNER, "prep_terminal_live_lease_ne_exact_owner")
    else:
        _require(relation in (smoke.LEASE_ABSENT, smoke.LEASE_DIFFERENT_VALID_OWNER),
                 "prep_terminal_exact_owner_lease_still_held")
    _require(manifest["half"] == auth["half"] and terminal_size > 0 and _is_sha(terminal_sha),
             "prep_terminal_context_ne")
    return {"terminal": terminal, "receipt": receipt, "command_receipts": commands,
            "lease_relation": relation}


def inspect_prep_recovery_state(prep_manifest_path, prep_authorization_path):
    """Read-only classification.  Recovery is terminal-only and can never execute or retry a prep command."""
    auth, manifest, _hold, _go = _load_and_validate_authority_chain(
        prep_manifest_path, prep_authorization_path)
    terminal_exists = os.path.isfile(auth["terminal_path"]) and not os.path.islink(auth["terminal_path"])
    failure_exists = (os.path.isfile(auth["no_execution_failure_path"])
                      and not os.path.islink(auth["no_execution_failure_path"]))
    final_exists = os.path.isdir(auth["authorized_prep_root"]) and not os.path.islink(auth["authorized_prep_root"])
    candidate_exists = os.path.isdir(auth["candidate_prep_root"]) and not os.path.islink(auth["candidate_prep_root"])
    if terminal_exists:
        state = "PREP_TERMINAL_FINALIZED"
    elif failure_exists:
        state = "PREP_FAILED_NO_EXECUTION_SEALED"
    elif final_exists:
        state = "PREP_PLACED_TERMINAL_PENDING"
    elif candidate_exists:
        state = "PREP_CANDIDATE_INCOMPLETE_NO_RECOVERY_EXECUTION"
    else:
        state = "PREP_NOT_STARTED_OR_CONSUMED_WITHOUT_OUTPUT"
    result = {"schema": "adapted-m3-preparation-recovery-state-v0.1", "half": auth["half"],
              "authorization_digest": auth["authorization_digest"], "state": state,
              "terminal_exists": terminal_exists, "failure_terminal_exists": failure_exists,
              "final_root_exists": final_exists, "candidate_root_exists": candidate_exists,
              "may_execute": False, "may_retry": False,
              "may_finalize_terminal_without_execution":
              state == "PREP_PLACED_TERMINAL_PENDING" and auth["half"] == "B1"}
    result["recovery_state_digest"] = _digest(result)
    return result


def finalize_prep_terminal_recovery(prep_manifest_path, prep_authorization_path):
    """Seal a missing terminal for an already placed, complete prep tree.  Executes zero subcommands."""
    state = inspect_prep_recovery_state(prep_manifest_path, prep_authorization_path)
    _require(state["half"] != "B2",
             "b2_prep_recovery_requires_combined_common_null_adjudication")
    _require(state["may_finalize_terminal_without_execution"],
             "prep_recovery_not_terminal_only:%s" % state["state"])
    auth, manifest, _hold, _go = _load_and_validate_authority_chain(
        prep_manifest_path, prep_authorization_path)
    root = auth["authorized_prep_root"]
    receipt = _read_json_exact(os.path.join(root, PREP_RECEIPT_RELNAME), final_lf=False)[0]
    commands = _read_json_exact(os.path.join(root, PREP_COMMAND_RECEIPTS_RELNAME), final_lf=False)[0]
    _require(receipt.get("prep_receipt_digest") == _digest(
        {k: v for k, v in receipt.items() if k != "prep_receipt_digest"}),
        "prep_recovery_receipt_digest_ne")
    _require(commands.get("command_receipts_digest") == _digest(
        {k: v for k, v in commands.items() if k != "command_receipts_digest"}),
        "prep_recovery_commands_digest_ne")
    _require(receipt.get("schema") == PREP_RECEIPT_SCHEMA
             and receipt.get("status") == STATUS_BY_HALF[auth["half"]]
             and receipt.get("half") == auth["half"] and receipt.get("source_authenticated") is True
             and receipt.get("authorization_digest") == auth["authorization_digest"]
             and receipt.get("n_runs") == contract.RUNS_PER_ARM
             and receipt.get("production_mdrun_count") == 0,
             "prep_recovery_receipt_identity_ne")
    _validate_exact_run_outputs(root, manifest["subcommand_ledger"], commands["receipts"],
                                (PREP_RECEIPT_RELNAME, PREP_COMMAND_RECEIPTS_RELNAME))
    _validate_readonly_tree(root)
    command_digests = _validate_command_receipts_physical(commands, manifest, root)
    _require(receipt.get("command_receipts_digest") == commands["command_receipts_digest"],
             "prep_recovery_command_body_digest_ne_receipt")
    _validate_receipt_physical_closures(receipt, auth["half"], root, command_digests)
    lease = receipt.get("resource_lease")
    _require(smoke._classify_global_lease_owner(lease) == smoke.LEASE_EXACT_OWNER,
             "prep_recovery_lease_ne_exact_owner")
    terminal = {"schema": PREP_TERMINAL_SCHEMA, "status": PREP_TERMINAL_STATUS[auth["half"]],
                "half": auth["half"], "authorization_digest": auth["authorization_digest"],
                "resource_lease_sha256": lease["sha256"],
                "prep_receipt": _authority_file_row(os.path.join(root, PREP_RECEIPT_RELNAME),
                                                     PREP_RECEIPT_RELNAME,
                                                     receipt["prep_receipt_digest"]),
                "command_receipts": _authority_file_row(
                    os.path.join(root, PREP_COMMAND_RECEIPTS_RELNAME), PREP_COMMAND_RECEIPTS_RELNAME,
                    commands["command_receipts_digest"]), "production_mdrun_count": 0}
    terminal["terminal_digest"] = _digest(terminal)
    _persist_json_o_excl(auth["terminal_path"], terminal, final_lf=False, mode=0o444)
    _delegate(smoke.release_global_resource_lease, lease, auth["authorization_digest"])
    return validate_prep_terminal(prep_manifest_path, prep_authorization_path)
