"""Result-blind WP2/B2 execution plan and deterministic dual-root seed ledger.

This module creates metadata only.  It does not build a system, write a plan,
start GROMACS, authorize preparation/production, or read a science value.

The public formal entry has no parameters.  In particular, callers cannot
replace the frozen 38 x {s4,s5,s6} roster or either seed-domain root.  The
immutable v0.1 asset HOLD is verified byte-for-byte before a plan is returned.
"""
from __future__ import annotations

import hashlib
import json
import os
import re


class B2ExecutionPlanError(Exception):
    """Fail-closed refusal while constructing or validating the plan."""


HOLD_SCHEMA = "wp2-b2-production-asset-preproduction-hold-v0.1"
HOLD_STATUS = "PREPRODUCTION_HOLD"
HOLD_FILE_SHA256 = "ff503b245d6ca7e506b6d6d21a6b920d2d6379f1f8be49f021bf12a7bc1778b2"
HOLD_COMPLETE_PAYLOAD_DIGEST = "ea7c0910d8baa352815bc5b22ec35d14e6b865a8c29a7cc60277a92b6de36545"

CANONICAL_SEQUENCES = (
    "AMF", "DWW", "FFE", "FFK", "FKF", "FQF", "FYI", "GGG", "IYF", "KFF", "KFW", "KTS", "KWS",
    "KWT", "KWW", "KWY", "KYF", "KYW", "KYY", "LLW", "QYQ", "QYW", "RYF", "SKS", "WDF", "WFD",
    "WFE", "WKW", "WLL", "WQF", "WQW", "WTW", "WWD", "YLY", "YPY", "YQQ", "YSY", "YWK",
)
B2_REPLICATES = ("s4", "s5", "s6")
CANONICAL_ROSTER_114_B2_DIGEST = "2db9f27bf5b3880f15a36d1fc57b933fbb9a6a3c7cf2400212ecd4fa54aaac0a"

PACKING_DOMAIN = "wp2-b2-fresh-packing-seed-domain-v0.1"
DYNAMICS_DOMAIN = "wp2-b2-dynamics-seed-domain-v0.1"
PACKING_SEED_ROOT = "3aebd9f9053d0a69c349b832206125012750fc3aba45053a78ac62bd46af885a"
DYNAMICS_SEED_ROOT = "f81e696f5187ddef228a42e74244a681668846544d3d46f24c26cfb6006f04b7"

SEED_LEDGER_SCHEMA = "wp2-b2-dual-root-seed-ledger-v0.1"
EXECUTION_PLAN_SCHEMA = "wp2-b2-result-blind-execution-plan-v0.1"
EXECUTION_PLAN_STATUS = "RESULT_BLIND_PLAN_READY_NOT_AUTHORIZED"
EXPECTED_SEED_LEDGER_DIGEST = "8bb42f2a90961a1599fe6f5a302ce8c9476c2b61fab118219941b0788701e7b8"
EXPECTED_EXECUTION_PLAN_DIGEST = "7672503d26b6efb85db54a05bd690d7c47e4c0d189bde4ca7d2abb4a9d01250f"

PACKING_SEED_FIELDS = ("insert_seed", "genion_seed")
DYNAMICS_SEED_FIELDS = ("velocity_seed", "nvt_ld_seed", "npt_ld_seed", "production_ld_seed")
_LEDGER_KEYS = (
    "schema", "hold_file_sha256", "hold_complete_payload_digest", "canonical_roster_114_b2_digest",
    "packing_domain", "dynamics_domain", "packing_seed_root", "dynamics_seed_root", "runs",
    "seed_ledger_digest",
)
_RUN_KEYS = ("run", "shard_dir", "sequence", "replicate", "packing_seeds", "dynamics_seeds")
_PLAN_KEYS = (
    "schema", "status", "hold_file_sha256", "hold_complete_payload_digest",
    "canonical_roster_114_b2_digest", "n_runs", "replicates", "seed_ledger", "lifecycle",
    "execution_plan_digest",
)
_LIFECYCLE_KEYS = (
    "preparation_authorized", "production_authorized", "assets_generated", "gpu_started",
    "science_values_read", "task_eligible",
)
_HEX64 = re.compile(r"^[0-9a-f]{64}$")
_MAX_SEED_31BIT = (1 << 31) - 1
_FIRST_ALLOWED_SEED = 4

_HERE = os.path.dirname(os.path.abspath(__file__))
_DEFAULT_HOLD_PATH = os.path.abspath(
    os.path.join(_HERE, "..", "..", "..", "experiment_results", "extension2", "WP2_B2_PRODUCTION_ASSET_PREPRODUCTION_HOLD_v0.1.json")
)


def _canonical_bytes(obj) -> bytes:
    try:
        return json.dumps(
            obj, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False
        ).encode("utf-8")
    except (TypeError, ValueError) as exc:
        raise B2ExecutionPlanError(f"canonical_json_invalid:{exc}") from exc


def _canonical_digest(obj) -> str:
    return hashlib.sha256(_canonical_bytes(obj)).hexdigest()


def _file_sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _assert_exact_keys(obj, expected, *, where: str) -> None:
    if not isinstance(obj, dict):
        raise B2ExecutionPlanError(f"{where}_not_object")
    missing = sorted(set(expected) - set(obj))
    extra = sorted(set(obj) - set(expected))
    if missing or extra:
        raise B2ExecutionPlanError(f"{where}_schema_ne_exact:missing={missing}:extra={extra}")


def _run_id(sequence: str, replicate: str) -> str:
    return f"runs_panel38/cg_{sequence}_martini21_path_{replicate}"


def _shard_dir(run: str) -> str:
    return run.replace("/", "__")


def canonical_roster_114_b2() -> tuple[str, ...]:
    """The only formal B2 roster, in deterministic sequence/replicate order."""
    return tuple(_run_id(sequence, replicate) for sequence in CANONICAL_SEQUENCES for replicate in B2_REPLICATES)


def _derive_domain_root(domain: str) -> str:
    material = f"{domain}\0{HOLD_FILE_SHA256}\0{HOLD_COMPLETE_PAYLOAD_DIGEST}".encode("ascii")
    return hashlib.sha256(material).hexdigest()


def _derive_seed(domain_root: str, run: str, role: str) -> int:
    """Map frozen domain/run/role bytes to a positive signed-31-bit GROMACS seed.

    Values 1, 2 and 3 are deliberately outside the image so replicate labels
    can never silently become numerical seeds.  Collision resolution is not
    performed: a collision is a fail-closed planning error.
    """
    if not (isinstance(domain_root, str) and _HEX64.fullmatch(domain_root)):
        raise B2ExecutionPlanError("seed_domain_root_not_hex64")
    if not (isinstance(run, str) and run) or not (isinstance(role, str) and role):
        raise B2ExecutionPlanError("seed_material_invalid")
    digest = hashlib.sha256(f"{domain_root}\0{run}\0{role}".encode("utf-8")).digest()
    span = _MAX_SEED_31BIT - _FIRST_ALLOWED_SEED + 1
    return _FIRST_ALLOWED_SEED + (int.from_bytes(digest[:8], "big") % span)


def _seed_valid(value) -> bool:
    return type(value) is int and _FIRST_ALLOWED_SEED <= value <= _MAX_SEED_31BIT


def _expected_hold_roster_rows() -> list[dict]:
    return [
        {
            "run": _run_id(sequence, replicate),
            "shard_dir": _shard_dir(_run_id(sequence, replicate)),
            "sequence": sequence,
            "replicate": replicate,
            "produced_md_seed": None,
            "produced_PASS_sha256": None,
            "produced_md_xtc_sha256": None,
        }
        for sequence in CANONICAL_SEQUENCES
        for replicate in B2_REPLICATES
    ]


def _load_bound_hold(path: str) -> dict:
    """Private testable byte/payload/identity verification of immutable HOLD v0.1."""
    if not isinstance(path, str) or not os.path.isfile(path):
        raise B2ExecutionPlanError(f"bound_hold_missing:{path!r}")
    actual_sha = _file_sha256(path)
    if actual_sha != HOLD_FILE_SHA256:
        raise B2ExecutionPlanError(f"bound_hold_file_sha256_mismatch:{actual_sha}")
    try:
        with open(path, "rb") as handle:
            hold = json.load(handle)
    except (OSError, json.JSONDecodeError) as exc:
        raise B2ExecutionPlanError(f"bound_hold_unreadable:{exc}") from exc
    if hold.get("schema") != HOLD_SCHEMA or hold.get("status") != HOLD_STATUS:
        raise B2ExecutionPlanError("bound_hold_schema_or_status_mismatch")
    claimed = hold.get("complete_payload_digest")
    payload = dict(hold)
    payload.pop("complete_payload_digest", None)
    actual_payload_digest = _canonical_digest(payload)
    if claimed != HOLD_COMPLETE_PAYLOAD_DIGEST or actual_payload_digest != HOLD_COMPLETE_PAYLOAD_DIGEST:
        raise B2ExecutionPlanError("bound_hold_complete_payload_digest_mismatch")
    auth = hold.get("authorization_state")
    if auth != {
        "production_authorized": "no", "derivation_authorized": "no", "gpu_started": "no", "task_eligible": 0
    }:
        raise B2ExecutionPlanError("bound_hold_authorization_state_ne_deny")
    gate = hold.get("binding", {}).get("identity_gate_228", {})
    if gate.get("n_planned_b2_runs") != 114 or gate.get("sequences_38") != list(CANONICAL_SEQUENCES):
        raise B2ExecutionPlanError("bound_hold_sequence_or_count_ne_canonical")
    if gate.get("planned_b2_runs") != _expected_hold_roster_rows():
        raise B2ExecutionPlanError("bound_hold_planned_b2_runs_ne_canonical_pending_roster")
    return hold


def _build_seed_ledger(*, roster=None, packing_root=None, dynamics_root=None) -> dict:
    """Private constructor with mutation hooks for truth-table tests.

    The public formal entry never exposes these hooks.
    """
    roster = canonical_roster_114_b2() if roster is None else tuple(roster)
    if roster != canonical_roster_114_b2():
        raise B2ExecutionPlanError("seed_ledger_roster_hook_ne_canonical")
    packing_root = PACKING_SEED_ROOT if packing_root is None else packing_root
    dynamics_root = DYNAMICS_SEED_ROOT if dynamics_root is None else dynamics_root
    rows = []
    for sequence in CANONICAL_SEQUENCES:
        for replicate in B2_REPLICATES:
            run = _run_id(sequence, replicate)
            if run not in roster:
                continue
            rows.append({
                "run": run,
                "shard_dir": _shard_dir(run),
                "sequence": sequence,
                "replicate": replicate,
                "packing_seeds": {
                    role: _derive_seed(packing_root, run, role) for role in PACKING_SEED_FIELDS
                },
                "dynamics_seeds": {
                    role: _derive_seed(dynamics_root, run, role) for role in DYNAMICS_SEED_FIELDS
                },
            })
    ledger = {
        "schema": SEED_LEDGER_SCHEMA,
        "hold_file_sha256": HOLD_FILE_SHA256,
        "hold_complete_payload_digest": HOLD_COMPLETE_PAYLOAD_DIGEST,
        "canonical_roster_114_b2_digest": CANONICAL_ROSTER_114_B2_DIGEST,
        "packing_domain": PACKING_DOMAIN,
        "dynamics_domain": DYNAMICS_DOMAIN,
        "packing_seed_root": packing_root,
        "dynamics_seed_root": dynamics_root,
        "runs": rows,
    }
    ledger["seed_ledger_digest"] = _canonical_digest(ledger)
    validate_seed_ledger(ledger)
    return ledger


def validate_seed_ledger(ledger: dict) -> bool:
    _assert_exact_keys(ledger, _LEDGER_KEYS, where="seed_ledger")
    if ledger["schema"] != SEED_LEDGER_SCHEMA:
        raise B2ExecutionPlanError("seed_ledger_schema_id_mismatch")
    fixed = {
        "hold_file_sha256": HOLD_FILE_SHA256,
        "hold_complete_payload_digest": HOLD_COMPLETE_PAYLOAD_DIGEST,
        "canonical_roster_114_b2_digest": CANONICAL_ROSTER_114_B2_DIGEST,
        "packing_domain": PACKING_DOMAIN,
        "dynamics_domain": DYNAMICS_DOMAIN,
        "packing_seed_root": PACKING_SEED_ROOT,
        "dynamics_seed_root": DYNAMICS_SEED_ROOT,
    }
    for field, expected in fixed.items():
        if ledger[field] != expected:
            raise B2ExecutionPlanError(f"seed_ledger_{field}_mismatch")
    without_self = dict(ledger)
    claimed_digest = without_self.pop("seed_ledger_digest")
    if not (isinstance(claimed_digest, str) and _HEX64.fullmatch(claimed_digest)) \
            or claimed_digest != _canonical_digest(without_self):
        raise B2ExecutionPlanError("seed_ledger_self_digest_mismatch")
    rows = ledger["runs"]
    if not isinstance(rows, list) or len(rows) != 114:
        raise B2ExecutionPlanError("seed_ledger_run_count_ne_114")
    expected_runs = canonical_roster_114_b2()
    if tuple(row.get("run") for row in rows if isinstance(row, dict)) != expected_runs:
        raise B2ExecutionPlanError("seed_ledger_roster_or_order_ne_canonical")
    all_seeds = []
    for expected_run, row in zip(expected_runs, rows):
        _assert_exact_keys(row, _RUN_KEYS, where="seed_ledger_run")
        sequence, replicate = row["sequence"], row["replicate"]
        if expected_run != _run_id(sequence, replicate) or row["shard_dir"] != _shard_dir(expected_run):
            raise B2ExecutionPlanError(f"seed_ledger_run_identity_mismatch:{expected_run}")
        _assert_exact_keys(row["packing_seeds"], PACKING_SEED_FIELDS, where="packing_seeds")
        _assert_exact_keys(row["dynamics_seeds"], DYNAMICS_SEED_FIELDS, where="dynamics_seeds")
        for role in PACKING_SEED_FIELDS:
            seed = row["packing_seeds"][role]
            if not _seed_valid(seed):
                raise B2ExecutionPlanError(f"seed_not_positive_31bit_or_reserved:{expected_run}:{role}:{seed!r}")
            if seed != _derive_seed(PACKING_SEED_ROOT, expected_run, role):
                raise B2ExecutionPlanError(f"packing_seed_ne_derivation:{expected_run}:{role}")
            all_seeds.append(seed)
        for role in DYNAMICS_SEED_FIELDS:
            seed = row["dynamics_seeds"][role]
            if not _seed_valid(seed):
                raise B2ExecutionPlanError(f"seed_not_positive_31bit_or_reserved:{expected_run}:{role}:{seed!r}")
            if seed != _derive_seed(DYNAMICS_SEED_ROOT, expected_run, role):
                raise B2ExecutionPlanError(f"dynamics_seed_ne_derivation:{expected_run}:{role}")
            all_seeds.append(seed)
    if len(all_seeds) != len(set(all_seeds)):
        raise B2ExecutionPlanError("seed_collision_or_duplicate_global")
    if claimed_digest != EXPECTED_SEED_LEDGER_DIGEST:
        raise B2ExecutionPlanError("seed_ledger_golden_digest_mismatch")
    return True


def _build_execution_plan() -> dict:
    ledger = _build_seed_ledger()
    plan = {
        "schema": EXECUTION_PLAN_SCHEMA,
        "status": EXECUTION_PLAN_STATUS,
        "hold_file_sha256": HOLD_FILE_SHA256,
        "hold_complete_payload_digest": HOLD_COMPLETE_PAYLOAD_DIGEST,
        "canonical_roster_114_b2_digest": CANONICAL_ROSTER_114_B2_DIGEST,
        "n_runs": 114,
        "replicates": list(B2_REPLICATES),
        "seed_ledger": ledger,
        "lifecycle": {
            "preparation_authorized": False,
            "production_authorized": False,
            "assets_generated": False,
            "gpu_started": False,
            "science_values_read": False,
            "task_eligible": 0,
        },
    }
    plan["execution_plan_digest"] = _canonical_digest(plan)
    validate_execution_plan(plan)
    return plan


def validate_execution_plan(plan: dict) -> bool:
    _assert_exact_keys(plan, _PLAN_KEYS, where="execution_plan")
    if plan["schema"] != EXECUTION_PLAN_SCHEMA or plan["status"] != EXECUTION_PLAN_STATUS:
        raise B2ExecutionPlanError("execution_plan_schema_or_status_mismatch")
    if plan["hold_file_sha256"] != HOLD_FILE_SHA256 \
            or plan["hold_complete_payload_digest"] != HOLD_COMPLETE_PAYLOAD_DIGEST \
            or plan["canonical_roster_114_b2_digest"] != CANONICAL_ROSTER_114_B2_DIGEST:
        raise B2ExecutionPlanError("execution_plan_frozen_binding_mismatch")
    if type(plan["n_runs"]) is not int or plan["n_runs"] != 114 \
            or not isinstance(plan["replicates"], list) \
            or any(type(value) is not str for value in plan["replicates"]) \
            or plan["replicates"] != list(B2_REPLICATES):
        raise B2ExecutionPlanError("execution_plan_identity_summary_mismatch")
    _assert_exact_keys(plan["lifecycle"], _LIFECYCLE_KEYS, where="execution_plan_lifecycle")
    if any(type(plan["lifecycle"][field]) is not bool for field in (
        "preparation_authorized", "production_authorized", "assets_generated", "gpu_started",
        "science_values_read",
    )) or type(plan["lifecycle"]["task_eligible"]) is not int:
        raise B2ExecutionPlanError("execution_plan_lifecycle_type_mismatch")
    if plan["lifecycle"] != {
        "preparation_authorized": False,
        "production_authorized": False,
        "assets_generated": False,
        "gpu_started": False,
        "science_values_read": False,
        "task_eligible": 0,
    }:
        raise B2ExecutionPlanError("execution_plan_lifecycle_ne_deny")
    validate_seed_ledger(plan["seed_ledger"])
    without_self = dict(plan)
    claimed_digest = without_self.pop("execution_plan_digest")
    if not (isinstance(claimed_digest, str) and _HEX64.fullmatch(claimed_digest)) \
            or claimed_digest != _canonical_digest(without_self):
        raise B2ExecutionPlanError("execution_plan_self_digest_mismatch")
    if claimed_digest != EXPECTED_EXECUTION_PLAN_DIGEST:
        raise B2ExecutionPlanError("execution_plan_golden_digest_mismatch")
    return True


def build_formal_b2_execution_plan() -> dict:
    """Build the sole formal result-blind plan.  This signature intentionally accepts no input."""
    _load_bound_hold(_DEFAULT_HOLD_PATH)
    return _build_execution_plan()


# Import-time binding checks: domain labels/HOLD anchors and roster bytes cannot drift silently.
if _derive_domain_root(PACKING_DOMAIN) != PACKING_SEED_ROOT \
        or _derive_domain_root(DYNAMICS_DOMAIN) != DYNAMICS_SEED_ROOT:
    raise B2ExecutionPlanError("seed_domain_root_binding_self_check_failed")
if len(CANONICAL_SEQUENCES) != 38 or len(set(CANONICAL_SEQUENCES)) != 38 \
        or _canonical_digest(sorted(canonical_roster_114_b2())) != CANONICAL_ROSTER_114_B2_DIGEST:
    raise B2ExecutionPlanError("canonical_roster_binding_self_check_failed")
