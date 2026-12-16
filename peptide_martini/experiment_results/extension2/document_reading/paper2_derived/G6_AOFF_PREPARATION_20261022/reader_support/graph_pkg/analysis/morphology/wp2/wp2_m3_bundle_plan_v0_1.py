"""Pure-data plan for the 228-run adapted-Martini-3 WP2 bundle.

This module performs no filesystem, subprocess, network, or GROMACS action.  It
only constructs and validates a result-blind plan.  In particular, a valid plan
is not a preparation or production authorization.
"""
from __future__ import annotations

import hashlib
import json
import re


class M3BundlePlanError(Exception):
    """Fail-closed refusal while constructing or validating the M3 plan."""


PLAN_SCHEMA = "wp2-adapted-m3-bundle-plan-v0.1"
PLAN_STATUS = "PLAN_ONLY_NOT_AUTHORIZED"
SEED_LEDGER_SCHEMA = "wp2-adapted-m3-dual-root-seed-ledger-v0.1"

CANONICAL_SEQUENCES = (
    "AMF", "DWW", "FFE", "FFK", "FKF", "FQF", "FYI", "GGG", "IYF", "KFF", "KFW", "KTS", "KWS",
    "KWT", "KWW", "KWY", "KYF", "KYW", "KYY", "LLW", "QYQ", "QYW", "RYF", "SKS", "WDF", "WFD",
    "WFE", "WKW", "WLL", "WQF", "WQW", "WTW", "WWD", "YLY", "YPY", "YQQ", "YSY", "YWK",
)
REPLICATES = ("s1", "s2", "s3", "s4", "s5", "s6")
BUNDLE_HALVES = {"B1": ("s1", "s2", "s3"), "B2": ("s4", "s5", "s6")}

ARM_ID = "adapted-M3"
FORCEFIELD_ID = "Martini-3.0.0"
MODEL_VARIANT_ID = "Martini-3.0.0_Q5-to-Q4_TC5-to-SC4"
MARTINIZE_FORCEFIELD = "martini3001"
SUBSTITUTIONS = (
    {"from_native_atomtype": "Q5", "to_native_atomtype": "Q4"},
    {"from_native_atomtype": "TC5", "to_native_atomtype": "SC4"},
)

SOURCE_CONTRACT = {
    "relative_path": "peptide_martini/experiment_results/extension2/WP2_CROSS_FF_BUNDLE_SASA_TIMESERIES_DRAFT_v0.1.md",
    "size_bytes": 11943,
    "sha256": "a4580b9158b31bf9a5cb4221b6e5bf8f3d09c4e99cb0a612f6883962c8562ffb",
}

# Frozen design precedence is already available, so the plan binds both the
# adopted amendment bytes and the attestation that froze their authority.  No
# runtime file read is needed (or permitted) to build this pure-data plan.
SUPERSEDE_AMENDMENT = {
    "relative_path": "peptide_martini/experiment_results/extension2/JCIM_WP5_CROSS_FF_SUPERSEDE_AMENDMENT_v0.1.md",
    "size_bytes": 12829,
    "sha256": "8180ccd2ce8f3ba7b0f0c58a987d680553a608d67987214a5dcfa77fb992925a",
}
SUPERSEDE_FREEZE_ATTESTATION = {
    "relative_path": (
        "peptide_martini/experiment_results/extension2/"
        "JCIM_WP5_CROSS_FF_SUPERSEDE_AMENDMENT_FREEZE_ATTESTATION_v0.1.md"
    ),
    "size_bytes": 2842,
    "sha256": "b5c0f48b153e68fdf5e873a2b74bbb774f14a0ae8bfdefd3ff8879a9c0d54d8c",
}
DESIGN_AUTHORITY = {
    "supersede_amendment": SUPERSEDE_AMENDMENT,
    "freeze_attestation": SUPERSEDE_FREEZE_ATTESTATION,
}

# These are identities observed on the current execution host.  The plan binds
# their bytes/version but deliberately does not inspect the host at runtime.
FROZEN_FORCEFIELD_FILES = (
    {
        "asset_id": "martini_v3.0.0.itp",
        "canonical_path": "<node-gromacs>/ff/martini3/martini_v3.0.0.itp",
        "size_bytes": 16030960,
        "sha256": "0ecbf0ff334b2ec21dc5e3151aca42167b977bc2aed41eb2a44bd8c997754894",
    },
    {
        "asset_id": "martini_v3.0.0_solvents_v1.itp",
        "canonical_path": "<node-gromacs>/ff/martini3/martini_v3.0.0_solvents_v1.itp",
        "size_bytes": 14432,
        "sha256": "e6a78414b317c38a1a816eded4aee6082a5da1ed229a126359f0cc92314dcb4e",
    },
    {
        "asset_id": "martini_v3.0.0_ions_v1.itp",
        "canonical_path": "<node-gromacs>/ff/martini3/martini_v3.0.0_ions_v1.itp",
        "size_bytes": 7851,
        "sha256": "699aba132755b0ef13a0d7b41e6230a27777781bdc8075507413b89499c2be4f",
    },
    {
        "asset_id": "water.gro",
        "canonical_path": "<node-gromacs>/ff/martini3/water.gro",
        "size_bytes": 27643,
        "sha256": "a14626e1b935673f42391c7aa4d51a2ea70fed98a7abfc1b677940f04a005f24",
    },
)
FROZEN_MARTINIZE2 = {
    "canonical_path": "<node-conda>/bin/martinize2",
    "size_bytes": 43779,
    "sha256": "f53ddea2991ea26a7218b85584e926bbb2b1b75109ee849274041d78466272f9",
}
FROZEN_VERMOUTH = {"distribution": "vermouth", "version": "0.15.0"}

PACKING_DOMAIN = "wp2-adapted-m3-fresh-packing-seed-domain-v0.1"
DYNAMICS_DOMAIN = "wp2-adapted-m3-dynamics-seed-domain-v0.1"

# Independently minted roots, frozen as literals.  Their offline mint material
# used the distinct domain label plus the amendment, attestation and adapted-M3
# variant identities; runtime code never derives or substitutes either root.
PACKING_SEED_ROOT = "c5b1d11aab196cf931c725c5b7cf744cb998a93147b453678cc3d8e2d76bd236"
DYNAMICS_SEED_ROOT = "02dbbdd0fa33170b670636901a0a5e06f7e439ead830bda5458fc32789c26b98"
PACKING_SEED_FIELDS = ("insert_seed", "genion_seed")
DYNAMICS_SEED_FIELDS = (
    "velocity_seed", "nvt_ld_seed", "npt_ld_seed", "production_ld_seed",
)
SEED_FIELDS = PACKING_SEED_FIELDS + DYNAMICS_SEED_FIELDS
_FIRST_ALLOWED_SEED = 4
_MAX_SIGNED_31BIT = (1 << 31) - 1
_HEX64 = re.compile(r"^[0-9a-f]{64}$")

# Frozen reference to the already-minted M2.1-B2 seed ledger.  The values are
# re-derived below solely to prove cross-plan exclusion; they are never reused.
M21_B2_SEED_LEDGER_DIGEST = "8bb42f2a90961a1599fe6f5a302ce8c9476c2b61fab118219941b0788701e7b8"
M21_B2_PACKING_ROOT = "3aebd9f9053d0a69c349b832206125012750fc3aba45053a78ac62bd46af885a"
M21_B2_DYNAMICS_ROOT = "f81e696f5187ddef228a42e74244a681668846544d3d46f24c26cfb6006f04b7"
M21_B2_REPLICATES = ("s4", "s5", "s6")

FORBIDDEN_LEGACY_M3_DIRECTORIES = tuple(
    f"<node>/runs/cg_{sequence}_martini3"
    for sequence in ("GGG", "KFD", "KFF", "KYF", "KYY", "RYF")
)

EXPECTED_ROSTER_DIGEST = "0761c79e375e3b08430280f7b67b5521a016fa3b8e49de29c414c89afb4e42a8"
EXPECTED_ASSET_MANIFEST_DIGEST = "e060aca8b048bb57a3fd518c9c16c40afc75690e45d50d2210cf487bd299e938"
EXPECTED_SEED_LEDGER_DIGEST = "8a6aba773175380c6c4b77b5b9c25ece875ae868bb352c4ca2c6b849ab3cfad3"
EXPECTED_PLAN_DIGEST = "aede2c4bc15abb684ae2e7f5a908a2ab05cc219470cd9dbe79154bf3d2abb65d"

_PLAN_KEYS = (
    "schema", "status", "source_contract", "design_authority", "model_variant",
    "production_protocol", "assets",
    "n_runs", "bundle_halves", "roster_digest", "seed_ledger", "forbidden_inputs",
    "technical_smoke", "readiness", "plan_digest",
)
_MODEL_KEYS = (
    "arm_id", "forcefield_id", "model_variant_id", "martinize_forcefield", "secondary_structure",
    "termini", "substitutions", "substitution_application",
)
_PROTOCOL_KEYS = (
    "production_duration_ns", "trajectory_interval_ps", "n_peptides", "box_edge_nm", "salt_molar",
    "temperature_kelvin", "pressure_bar", "electrostatics", "initial_layout_relationship",
)
_ASSET_KEYS = ("forcefield_files", "martinize2", "vermouth", "asset_manifest_digest")
_ASSET_ROW_KEYS = ("asset_id", "canonical_path", "size_bytes", "sha256")
_MARTINIZE_KEYS = ("canonical_path", "size_bytes", "sha256")
_VERMOUTH_KEYS = ("distribution", "version")
_LEDGER_KEYS = (
    "schema", "model_variant_id", "derivation", "signed31_min", "signed31_max",
    "packing_domain", "dynamics_domain", "packing_seed_root", "dynamics_seed_root",
    "packing_seed_fields", "dynamics_seed_fields", "m21_b2_exclusion_binding", "runs",
    "seed_ledger_digest",
)
_EXCLUSION_KEYS = ("seed_ledger_digest", "n_reference_seeds", "expected_intersection_count")
_RUN_KEYS = (
    "run_id", "shard_dir", "sequence", "replicate", "bundle_half", "fresh_build_required",
    "input_policy", "packing_seeds", "dynamics_seeds",
)
_DESIGN_AUTHORITY_KEYS = ("supersede_amendment", "freeze_attestation")
_DESIGN_AUTHORITY_ROW_KEYS = ("relative_path", "size_bytes", "sha256")
_FORBIDDEN_KEYS = ("policy", "directories", "reason")
_SMOKE_KEYS = (
    "status", "n_runs", "sequences", "duration_ns", "run_ids", "bundle_eligible",
    "production_input_eligible", "seed_policy",
)
_READINESS_KEYS = (
    "adapted_topology_patch_asset_frozen", "adapted_mapping_qualification_pass",
    "preparation_hold_minted", "preparation_authorized", "production_authorized", "gpu_started",
    "task_eligible", "next_required_gate",
)


def _canonical_bytes(value) -> bytes:
    try:
        return json.dumps(
            value, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False
        ).encode("utf-8")
    except (TypeError, ValueError) as exc:
        raise M3BundlePlanError(f"canonical_json_invalid:{exc}") from exc


def _canonical_digest(value) -> str:
    return hashlib.sha256(_canonical_bytes(value)).hexdigest()


def _assert_exact_keys(value, expected, *, where: str) -> None:
    if not isinstance(value, dict):
        raise M3BundlePlanError(f"{where}_not_object")
    missing = sorted(set(expected) - set(value))
    extra = sorted(set(value) - set(expected))
    if missing or extra:
        raise M3BundlePlanError(f"{where}_schema_ne_exact:missing={missing}:extra={extra}")


def _bundle_half(replicate: str) -> str:
    if replicate in BUNDLE_HALVES["B1"]:
        return "B1"
    if replicate in BUNDLE_HALVES["B2"]:
        return "B2"
    raise M3BundlePlanError(f"unknown_replicate:{replicate!r}")


def _run_id(sequence: str, replicate: str) -> str:
    return f"runs_panel38/cg_{sequence}_adapted_m3_path_{replicate}"


def _shard_dir(run_id: str) -> str:
    return run_id.replace("/", "__")


def canonical_roster_228() -> tuple[str, ...]:
    """Return the sole formal adapted-M3 roster in fixed order."""
    return tuple(_run_id(sequence, replicate) for sequence in CANONICAL_SEQUENCES for replicate in REPLICATES)


def _signed31_from_digest_material(material: str) -> int:
    digest = hashlib.sha256(material.encode("utf-8")).digest()
    span = _MAX_SIGNED_31BIT - _FIRST_ALLOWED_SEED + 1
    return _FIRST_ALLOWED_SEED + (int.from_bytes(digest[:8], "big") % span)


def _derive_m3_seed(*, domain_root: str, run_id: str, role: str) -> int:
    if not isinstance(domain_root, str) or not _HEX64.fullmatch(domain_root):
        raise M3BundlePlanError("m3_seed_domain_root_not_hex64")
    if run_id not in canonical_roster_228() or role not in SEED_FIELDS:
        raise M3BundlePlanError("m3_seed_run_or_role_not_frozen")
    return _signed31_from_digest_material("\0".join((domain_root, run_id, role)))


def _derive_legacy_m21_seed(domain_root: str, run_id: str, role: str) -> int:
    return _signed31_from_digest_material("\0".join((domain_root, run_id, role)))


def _existing_m21_b2_seed_values() -> frozenset[int]:
    values = []
    for sequence in CANONICAL_SEQUENCES:
        for replicate in M21_B2_REPLICATES:
            run_id = f"runs_panel38/cg_{sequence}_martini21_path_{replicate}"
            for role in SEED_FIELDS[:2]:
                values.append(_derive_legacy_m21_seed(M21_B2_PACKING_ROOT, run_id, role))
            for role in SEED_FIELDS[2:]:
                values.append(_derive_legacy_m21_seed(M21_B2_DYNAMICS_ROOT, run_id, role))
    if len(values) != 684 or len(values) != len(set(values)):
        raise M3BundlePlanError("m21_b2_reference_seed_identity_invalid")
    return frozenset(values)


def _build_assets() -> dict:
    assets = {
        "forcefield_files": [dict(row) for row in FROZEN_FORCEFIELD_FILES],
        "martinize2": dict(FROZEN_MARTINIZE2),
        "vermouth": dict(FROZEN_VERMOUTH),
    }
    assets["asset_manifest_digest"] = _canonical_digest(assets)
    return assets


def _build_seed_ledger() -> dict:
    rows = []
    for sequence in CANONICAL_SEQUENCES:
        for replicate in REPLICATES:
            half = _bundle_half(replicate)
            run_id = _run_id(sequence, replicate)
            rows.append({
                "run_id": run_id,
                "shard_dir": _shard_dir(run_id),
                "sequence": sequence,
                "replicate": replicate,
                "bundle_half": half,
                "fresh_build_required": True,
                "input_policy": "FRESH_ADAPTED_M3_ONLY",
                "packing_seeds": {
                    role: _derive_m3_seed(
                        domain_root=PACKING_SEED_ROOT, run_id=run_id, role=role
                    )
                    for role in PACKING_SEED_FIELDS
                },
                "dynamics_seeds": {
                    role: _derive_m3_seed(
                        domain_root=DYNAMICS_SEED_ROOT, run_id=run_id, role=role
                    )
                    for role in DYNAMICS_SEED_FIELDS
                },
            })
    ledger = {
        "schema": SEED_LEDGER_SCHEMA,
        "model_variant_id": MODEL_VARIANT_ID,
        "derivation": "signed31(sha256(domain-root\\0run-id\\0role))",
        "signed31_min": _FIRST_ALLOWED_SEED,
        "signed31_max": _MAX_SIGNED_31BIT,
        "packing_domain": PACKING_DOMAIN,
        "dynamics_domain": DYNAMICS_DOMAIN,
        "packing_seed_root": PACKING_SEED_ROOT,
        "dynamics_seed_root": DYNAMICS_SEED_ROOT,
        "packing_seed_fields": list(PACKING_SEED_FIELDS),
        "dynamics_seed_fields": list(DYNAMICS_SEED_FIELDS),
        "m21_b2_exclusion_binding": {
            "seed_ledger_digest": M21_B2_SEED_LEDGER_DIGEST,
            "n_reference_seeds": 684,
            "expected_intersection_count": 0,
        },
        "runs": rows,
    }
    ledger["seed_ledger_digest"] = _canonical_digest(ledger)
    return ledger


def _assemble_plan() -> dict:
    plan = {
        "schema": PLAN_SCHEMA,
        "status": PLAN_STATUS,
        "source_contract": dict(SOURCE_CONTRACT),
        "design_authority": {
            key: dict(value) for key, value in DESIGN_AUTHORITY.items()
        },
        "model_variant": {
            "arm_id": ARM_ID,
            "forcefield_id": FORCEFIELD_ID,
            "model_variant_id": MODEL_VARIANT_ID,
            "martinize_forcefield": MARTINIZE_FORCEFIELD,
            "secondary_structure": "E",
            "termini": "charged",
            "substitutions": [dict(row) for row in SUBSTITUTIONS],
            "substitution_application": "exact atomtype-token rewrite in fresh peptide topology before system build",
        },
        "production_protocol": {
            "production_duration_ns": 600,
            "trajectory_interval_ps": 20,
            "n_peptides": 1200,
            "box_edge_nm": 20.0,
            "salt_molar": 0.15,
            "temperature_kelvin": 303.0,
            "pressure_bar": 1.0,
            "electrostatics": "reaction-field",
            "initial_layout_relationship": "independent fresh layout; not paired to Martini-2.1",
        },
        "assets": _build_assets(),
        "n_runs": 228,
        "bundle_halves": {half: list(replicates) for half, replicates in BUNDLE_HALVES.items()},
        "roster_digest": _canonical_digest(list(canonical_roster_228())),
        "seed_ledger": _build_seed_ledger(),
        "forbidden_inputs": {
            "policy": "FORBIDDEN_INPUT_NO_REUSE",
            "directories": list(FORBIDDEN_LEGACY_M3_DIRECTORIES),
            "reason": "legacy official-default/incomplete M3 systems are outside adapted-M3 lineage",
        },
        "technical_smoke": {
            "status": "PLANNED_NOT_EXECUTED",
            "n_runs": 2,
            "sequences": ["GGG", "DWW"],
            "duration_ns": 10,
            "run_ids": [
                "technical_smoke/adapted_m3/GGG_t01_10ns",
                "technical_smoke/adapted_m3/DWW_t01_10ns",
            ],
            "bundle_eligible": False,
            "production_input_eligible": False,
            "seed_policy": "SEPARATE_SMOKE_HOLD_REQUIRED_BEFORE_EXECUTION",
        },
        "readiness": {
            "adapted_topology_patch_asset_frozen": False,
            "adapted_mapping_qualification_pass": False,
            "preparation_hold_minted": False,
            "preparation_authorized": False,
            "production_authorized": False,
            "gpu_started": False,
            "task_eligible": 0,
            "next_required_gate": "freeze adapted topology patch/mapping bytes, then authorize 2x10ns technical smoke",
        },
    }
    plan["plan_digest"] = _canonical_digest(plan)
    return plan


def _validate_assets(assets: dict) -> None:
    _assert_exact_keys(assets, _ASSET_KEYS, where="assets")
    if not isinstance(assets["forcefield_files"], list):
        raise M3BundlePlanError("forcefield_files_not_list")
    for row in assets["forcefield_files"]:
        _assert_exact_keys(row, _ASSET_ROW_KEYS, where="forcefield_asset")
    _assert_exact_keys(assets["martinize2"], _MARTINIZE_KEYS, where="martinize2")
    _assert_exact_keys(assets["vermouth"], _VERMOUTH_KEYS, where="vermouth")
    expected_without_digest = {
        "forcefield_files": [dict(row) for row in FROZEN_FORCEFIELD_FILES],
        "martinize2": dict(FROZEN_MARTINIZE2),
        "vermouth": dict(FROZEN_VERMOUTH),
    }
    claimed = assets["asset_manifest_digest"]
    if assets != {**expected_without_digest, "asset_manifest_digest": claimed}:
        raise M3BundlePlanError("asset_identity_ne_frozen")
    if not (_HEX64.fullmatch(str(claimed)) and claimed == _canonical_digest(expected_without_digest)):
        raise M3BundlePlanError("asset_manifest_self_digest_mismatch")
    if claimed != EXPECTED_ASSET_MANIFEST_DIGEST:
        raise M3BundlePlanError("asset_manifest_golden_digest_mismatch")


def _validate_design_authority(authority: dict) -> None:
    _assert_exact_keys(authority, _DESIGN_AUTHORITY_KEYS, where="design_authority")
    for key in _DESIGN_AUTHORITY_KEYS:
        _assert_exact_keys(
            authority[key], _DESIGN_AUTHORITY_ROW_KEYS, where=f"design_authority_{key}"
        )
    expected = {key: dict(value) for key, value in DESIGN_AUTHORITY.items()}
    if authority != expected:
        raise M3BundlePlanError("design_authority_identity_mismatch")
    for key, row in authority.items():
        if type(row["size_bytes"]) is not int or row["size_bytes"] <= 0 \
                or not _HEX64.fullmatch(str(row["sha256"])):
            raise M3BundlePlanError(f"design_authority_identity_invalid:{key}")


def validate_seed_ledger(ledger: dict) -> bool:
    _assert_exact_keys(ledger, _LEDGER_KEYS, where="seed_ledger")
    if ledger["schema"] != SEED_LEDGER_SCHEMA or ledger["model_variant_id"] != MODEL_VARIANT_ID:
        raise M3BundlePlanError("seed_ledger_identity_mismatch")
    if ledger["packing_seed_root"] == ledger["dynamics_seed_root"]:
        raise M3BundlePlanError("m3_single_seed_root_forbidden")
    if ledger["packing_seed_root"] == DYNAMICS_SEED_ROOT \
            and ledger["dynamics_seed_root"] == PACKING_SEED_ROOT:
        raise M3BundlePlanError("m3_seed_roots_swapped")
    if ledger["packing_seed_root"] != PACKING_SEED_ROOT:
        raise M3BundlePlanError("m3_packing_seed_root_mismatch")
    if ledger["dynamics_seed_root"] != DYNAMICS_SEED_ROOT:
        raise M3BundlePlanError("m3_dynamics_seed_root_mismatch")
    if {PACKING_SEED_ROOT, DYNAMICS_SEED_ROOT} & {M21_B2_PACKING_ROOT, M21_B2_DYNAMICS_ROOT}:
        raise M3BundlePlanError("m3_seed_root_reuses_m21_b2_root")
    if ledger["derivation"] != "signed31(sha256(domain-root\\0run-id\\0role))" \
            or ledger["signed31_min"] != _FIRST_ALLOWED_SEED \
            or ledger["signed31_max"] != _MAX_SIGNED_31BIT \
            or ledger["packing_domain"] != PACKING_DOMAIN \
            or ledger["dynamics_domain"] != DYNAMICS_DOMAIN \
            or ledger["packing_seed_fields"] != list(PACKING_SEED_FIELDS) \
            or ledger["dynamics_seed_fields"] != list(DYNAMICS_SEED_FIELDS):
        raise M3BundlePlanError("seed_ledger_policy_mismatch")
    _assert_exact_keys(
        ledger["m21_b2_exclusion_binding"], _EXCLUSION_KEYS, where="m21_b2_exclusion_binding"
    )
    if ledger["m21_b2_exclusion_binding"] != {
        "seed_ledger_digest": M21_B2_SEED_LEDGER_DIGEST,
        "n_reference_seeds": 684,
        "expected_intersection_count": 0,
    }:
        raise M3BundlePlanError("m21_b2_exclusion_binding_mismatch")
    rows = ledger["runs"]
    if not isinstance(rows, list) or len(rows) != 228:
        raise M3BundlePlanError("seed_ledger_run_count_ne_228")
    if tuple(row.get("run_id") for row in rows if isinstance(row, dict)) != canonical_roster_228():
        raise M3BundlePlanError("seed_ledger_roster_or_order_ne_canonical")
    values = []
    for expected_run, row in zip(canonical_roster_228(), rows):
        _assert_exact_keys(row, _RUN_KEYS, where="seed_ledger_run")
        sequence, replicate, half = row["sequence"], row["replicate"], row["bundle_half"]
        if expected_run != _run_id(sequence, replicate) or half != _bundle_half(replicate) \
                or row["shard_dir"] != _shard_dir(expected_run):
            raise M3BundlePlanError(f"seed_run_identity_mismatch:{expected_run}")
        if row["fresh_build_required"] is not True \
                or row["input_policy"] != "FRESH_ADAPTED_M3_ONLY":
            raise M3BundlePlanError(f"seed_run_not_fresh_only:{expected_run}")
        _assert_exact_keys(row["packing_seeds"], PACKING_SEED_FIELDS, where="packing_seeds")
        _assert_exact_keys(row["dynamics_seeds"], DYNAMICS_SEED_FIELDS, where="dynamics_seeds")
        for role in SEED_FIELDS:
            value = (
                row["packing_seeds"][role]
                if role in PACKING_SEED_FIELDS
                else row["dynamics_seeds"][role]
            )
            if type(value) is not int or not (_FIRST_ALLOWED_SEED <= value <= _MAX_SIGNED_31BIT):
                raise M3BundlePlanError(f"seed_not_positive_signed31:{expected_run}:{role}")
            values.append(value)
    if len(values) != 1368 or len(values) != len(set(values)):
        raise M3BundlePlanError("m3_seed_collision_or_count_ne_1368")
    for row in rows:
        for role in PACKING_SEED_FIELDS:
            if row["packing_seeds"][role] != _derive_m3_seed(
                domain_root=PACKING_SEED_ROOT, run_id=row["run_id"], role=role
            ):
                raise M3BundlePlanError(f"packing_seed_ne_frozen_derivation:{row['run_id']}:{role}")
        for role in DYNAMICS_SEED_FIELDS:
            if row["dynamics_seeds"][role] != _derive_m3_seed(
                domain_root=DYNAMICS_SEED_ROOT, run_id=row["run_id"], role=role
            ):
                raise M3BundlePlanError(f"dynamics_seed_ne_frozen_derivation:{row['run_id']}:{role}")
    intersection = set(values) & _existing_m21_b2_seed_values()
    if intersection:
        raise M3BundlePlanError(f"m3_seed_intersects_m21_b2:{len(intersection)}")
    without_self = dict(ledger)
    claimed = without_self.pop("seed_ledger_digest")
    if not (_HEX64.fullmatch(str(claimed)) and claimed == _canonical_digest(without_self)):
        raise M3BundlePlanError("seed_ledger_self_digest_mismatch")
    if claimed != EXPECTED_SEED_LEDGER_DIGEST:
        raise M3BundlePlanError("seed_ledger_golden_digest_mismatch")
    return True


def validate_m3_bundle_plan(plan: dict) -> bool:
    _assert_exact_keys(plan, _PLAN_KEYS, where="plan")
    if plan["schema"] != PLAN_SCHEMA or plan["status"] != PLAN_STATUS:
        raise M3BundlePlanError("plan_schema_or_status_mismatch")
    if plan["source_contract"] != SOURCE_CONTRACT:
        raise M3BundlePlanError("source_contract_binding_mismatch")
    _validate_design_authority(plan["design_authority"])
    _assert_exact_keys(plan["model_variant"], _MODEL_KEYS, where="model_variant")
    if plan["model_variant"] != _assemble_plan()["model_variant"]:
        raise M3BundlePlanError("model_variant_ne_adapted_m3")
    _assert_exact_keys(plan["production_protocol"], _PROTOCOL_KEYS, where="production_protocol")
    if plan["production_protocol"] != _assemble_plan()["production_protocol"]:
        raise M3BundlePlanError("production_protocol_ne_frozen")
    _validate_assets(plan["assets"])
    if type(plan["n_runs"]) is not int or plan["n_runs"] != 228 \
            or plan["bundle_halves"] != {half: list(values) for half, values in BUNDLE_HALVES.items()} \
            or plan["roster_digest"] != _canonical_digest(list(canonical_roster_228())) \
            or plan["roster_digest"] != EXPECTED_ROSTER_DIGEST:
        raise M3BundlePlanError("plan_roster_summary_mismatch")
    validate_seed_ledger(plan["seed_ledger"])
    _assert_exact_keys(plan["forbidden_inputs"], _FORBIDDEN_KEYS, where="forbidden_inputs")
    if plan["forbidden_inputs"] != _assemble_plan()["forbidden_inputs"]:
        raise M3BundlePlanError("forbidden_legacy_inputs_mismatch")
    production_runs = set(canonical_roster_228())
    if any(path in production_runs for path in plan["forbidden_inputs"]["directories"]):
        raise M3BundlePlanError("forbidden_input_collides_with_production_roster")
    _assert_exact_keys(plan["technical_smoke"], _SMOKE_KEYS, where="technical_smoke")
    if plan["technical_smoke"] != _assemble_plan()["technical_smoke"]:
        raise M3BundlePlanError("technical_smoke_ne_frozen_2x10ns_plan")
    _assert_exact_keys(plan["readiness"], _READINESS_KEYS, where="readiness")
    if plan["readiness"] != _assemble_plan()["readiness"]:
        raise M3BundlePlanError("readiness_ne_fail_closed")
    without_self = dict(plan)
    claimed = without_self.pop("plan_digest")
    if not (_HEX64.fullmatch(str(claimed)) and claimed == _canonical_digest(without_self)):
        raise M3BundlePlanError("plan_self_digest_mismatch")
    if claimed != EXPECTED_PLAN_DIGEST:
        raise M3BundlePlanError("plan_golden_digest_mismatch")
    return True


def build_formal_m3_bundle_plan() -> dict:
    """Build the only formal plan; the closed signature prevents roster overrides."""
    plan = _assemble_plan()
    validate_m3_bundle_plan(plan)
    return plan


# Cheap import-time invariants.  No external asset is opened or executed here.
if len(CANONICAL_SEQUENCES) != 38 or len(set(CANONICAL_SEQUENCES)) != 38 \
        or len(canonical_roster_228()) != 228 or len(set(canonical_roster_228())) != 228:
    raise M3BundlePlanError("canonical_roster_static_invariant_failed")
if set(BUNDLE_HALVES["B1"]) & set(BUNDLE_HALVES["B2"]) \
        or tuple(BUNDLE_HALVES["B1"] + BUNDLE_HALVES["B2"]) != REPLICATES:
    raise M3BundlePlanError("bundle_half_static_invariant_failed")
