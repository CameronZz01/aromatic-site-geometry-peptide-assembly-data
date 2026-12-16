"""WP2 B2 v0.10 reference-construction contract v0.2 (complete narrow package validator) -- M2-R0.

Does NOT overwrite v0.1 (imports it). Provides the SINGLE complete v0.2 package validator
`validate_package_manifest_v0_2` and the v0.2 outer anchor `derive_manifest_anchor_v0_2`. The
validator runs the full v0.1 manifest validation of the embedded `base_manifest` AND CROSS-BINDS
every v0.2 addendum field back to that base, so a real package cannot pass while the addendum
merely *declares* values in parallel:

 1. Role seeds are RECOMPUTED from the base seed root
    (`base_manifest.payload.contract.seed_contract.root_hex`) via `build_role_seed_ledger`; the
    submitted `role_seed_ledger` must equal that recomputation OBJECT-FOR-OBJECT (and additionally
    be mutually unique + disjoint from the frozen 684 M2.1-B2 production seeds, which the contract
    extracts itself from the execution-plan ledger, digest 8bb42f2a...). An arbitrary seed that
    merely avoids the 684 no longer passes.
 2. EDR cross-bind labels are BOUND TO THE BASE MENUS, not just declared: the addendum labels must
    be the fixed set AND the base run's actual nvt/npt energy/temperature/pressure labels must equal
    that same fixed set. The addendum assembled n_atoms/order_digest must equal the SAME base run's
    values, and each identity-source record is per-run path bound (a KWW identity carrying a GGG
    path STOPs); GGG and KWW assembled identities stay distinct.
 3. The v0.2 envelope carries its own canonical payload_digest/manifest_self_digest over
    `{base_manifest, role_seed_ledger, runs_addendum}`, so the new fields enter the outer anchor.
    `derive_manifest_anchor_v0_2(manifest_bytes)` hashes exact canonical bytes and returns
    `(package_manifest_file_sha256, payload_digest)`; a mutated-but-unsealed manifest STOPs.

Pure in-memory validation: no GROMACS, no subprocess, no science read, no HOLD/AUTH.
"""
from __future__ import annotations

import hashlib
import json
from types import MappingProxyType

import wp2_b2_reference_construction_contract_v0_1 as C1
import wp2_b2_execution_plan as XP

ReferenceContractError = C1.ReferenceContractError

SCHEMA_V0_2 = "wp2-b2-v0.10-reference-package-manifest-v0.2-narrow"
SUPERSEDES = MappingProxyType({
    "base_contract": "wp2_b2_reference_construction_contract_v0_1.py",
    "superseded_v0_1_behaviours": (
        "single per-run technical seed -> five role seeds RECOMPUTED from base root, object-equal, "
        "disjoint from frozen 684",
        "no explicit EDR cross-bind label fixing -> fixed labels bound to the base run menus",
        "identity basename-only -> per-run path binding + assembled n_atoms/order_digest bound to "
        "the same base run + GGG/KWW distinct",
        "v0.1 anchor rejects the v0.2 wrapper -> v0.2 carries its own canonical payload/self digest "
        "and derive_manifest_anchor_v0_2",
    ),
    "v0_1_bytes_unchanged": True,
    "production_seed_ledger_digest": XP.EXPECTED_SEED_LEDGER_DIGEST,
})

FIXED_EDR_CROSS_BIND_LABELS = MappingProxyType({
    "nvt": MappingProxyType({"energy": "Total Energy", "temperature": "Temperature", "pressure": None}),
    "npt": MappingProxyType({"energy": "Total Energy", "temperature": "Temperature", "pressure": "Pressure"}),
})
SEED_ROLES = ("insert", "genion", "velocity", "nvt_ld", "npt_ld")
_MAX_31 = 2 ** 31 - 1
ASSEMBLED_IDENTITY_SOURCE = "ions.gro"
MONOMER_IDENTITY_SOURCE = "monomer_em.gro"
_PHASE_A_IDENTITY_KEYS = ("relpath", "size", "sha256", "n_atoms", "order_digest")


# ---------- fix 1: fixed EDR cross-bind labels ----------
def validate_edr_labels(stage, labels):
    if stage not in FIXED_EDR_CROSS_BIND_LABELS:
        raise ReferenceContractError(f"edr_labels_unknown_stage:{stage!r}")
    expected = dict(FIXED_EDR_CROSS_BIND_LABELS[stage])
    if not isinstance(labels, dict) or labels != expected:
        raise ReferenceContractError(f"edr_labels_not_fixed:{stage}")
    return dict(expected)


# ---------- fix 2: five role seeds disjoint from the FROZEN 684 (contract extracts them itself) ----------
def derive_role_seed(root_hex, run_id, role):
    C1._require_sha(root_hex, "technical_seed_root_hex")
    if run_id not in C1.RUN_IDS:
        raise ReferenceContractError(f"role_seed_unknown_run_id:{run_id!r}")
    if role not in SEED_ROLES:
        raise ReferenceContractError(f"role_seed_unknown_role:{role!r}")
    material = f"{C1.TECHNICAL_SEED_DOMAIN}\0{root_hex}\0{run_id}\0{role}".encode("ascii")
    return 1 + int.from_bytes(hashlib.sha256(material).digest()[:8], "big") % _MAX_31


def build_role_seed_ledger(root_hex):
    return {run_id: {role: derive_role_seed(root_hex, run_id, role) for role in SEED_ROLES}
            for run_id in C1.RUN_IDS}


def frozen_production_seeds():
    """Extract the 684 M2.1-B2 production seeds from the FROZEN execution-plan ledger; the ledger is
    rebuilt deterministically and its golden digest (8bb42f2a...) is enforced, so this set cannot be
    weakened by a caller-supplied subset."""
    ledger = XP._build_seed_ledger()
    XP.validate_seed_ledger(ledger)                                   # raises unless golden digest matches
    if ledger.get("seed_ledger_digest") != XP.EXPECTED_SEED_LEDGER_DIGEST:
        raise ReferenceContractError("production_seed_ledger_digest_ne")
    seeds = set()
    for row in ledger["runs"]:
        seeds.update(int(v) for v in row["packing_seeds"].values())
        seeds.update(int(v) for v in row["dynamics_seeds"].values())
    if len(seeds) != len(XP.canonical_roster_114_b2()) * (len(XP.PACKING_SEED_FIELDS) + len(XP.DYNAMICS_SEED_FIELDS)):
        raise ReferenceContractError(f"production_seed_count_ne_684:{len(seeds)}")
    return seeds


def validate_role_seed_ledger(ledger):
    """Exactly two runs x five roles; 10 strict-positive-31bit seeds, all unique, DISJOINT from the
    contract-extracted frozen 684 production seeds."""
    C1._exact_keys(ledger, C1.RUN_IDS, "role_seed_ledger")
    seen = []
    for run_id in C1.RUN_IDS:
        C1._exact_keys(ledger[run_id], SEED_ROLES, f"role_seeds:{run_id}")
        for role in SEED_ROLES:
            seed = ledger[run_id][role]
            if isinstance(seed, bool) or type(seed) is not int or not (1 <= seed <= _MAX_31):
                raise ReferenceContractError(f"role_seed_not_positive_31bit:{run_id}:{role}")
            seen.append(seed)
    if len(seen) != len(set(seen)):
        raise ReferenceContractError("role_seeds_not_all_unique")
    overlap = sorted(set(seen) & frozen_production_seeds())
    if overlap:
        raise ReferenceContractError(f"role_seed_overlaps_production:{overlap[:3]}")
    return {"n_seeds": len(seen), "disjoint_from_frozen_684": True}


# ---------- fix 3: per-run identity source binding ----------
def _validate_run_identity_record(record, *, run_id, basename, where):
    C1._exact_keys(record, _PHASE_A_IDENTITY_KEYS, where)
    C1._safe_relpath(record["relpath"], f"{where}_relpath")
    if not record["relpath"].startswith(f"runs/{run_id}/"):
        raise ReferenceContractError(f"{where}_not_under_run:{run_id}")
    if record["relpath"].split("/")[-1] != basename:
        raise ReferenceContractError(f"{where}_basename_ne:{basename}")
    C1._strict_positive_int(record["size"], f"{where}_size")
    C1._require_sha(record["sha256"], f"{where}_sha256")
    C1._strict_positive_int(record["n_atoms"], f"{where}_n_atoms")
    C1._require_sha(record["order_digest"], f"{where}_order_digest")
    return record


def validate_identity_sources(run_id, record):
    if run_id not in C1.RUN_IDS:
        raise ReferenceContractError(f"identity_unknown_run_id:{run_id!r}")
    C1._exact_keys(record, ("monomer_em", "assembled"), f"identity:{run_id}")
    _validate_run_identity_record(record["monomer_em"], run_id=run_id,
                                  basename=MONOMER_IDENTITY_SOURCE, where=f"{run_id}_monomer_identity")
    _validate_run_identity_record(record["assembled"], run_id=run_id,
                                  basename=ASSEMBLED_IDENTITY_SOURCE, where=f"{run_id}_assembled_identity")
    return record


def validate_ggg_kww_distinct(ggg_assembled, kww_assembled):
    if ggg_assembled["n_atoms"] == kww_assembled["n_atoms"]:
        raise ReferenceContractError("ggg_kww_assembled_n_atoms_equal")
    if ggg_assembled["order_digest"] == kww_assembled["order_digest"]:
        raise ReferenceContractError("ggg_kww_assembled_order_digest_equal")
    return {"distinct_n_atoms": True, "distinct_order_digest": True}


# ---------- cross-bind: addendum labels must equal the ACTUAL base-run menu labels ----------
def _bind_base_menu_labels(run_id, stage, base_menu):
    """The base run's own nvt/npt menu labels (not just the addendum's declaration) must equal the
    fixed cross-bind set. Closes the bypass where base uses `NVT-Term-00` while addendum says
    `Total Energy` and the package still passes."""
    if not isinstance(base_menu, dict):
        raise ReferenceContractError(f"base_menu_missing:{run_id}:{stage}")
    expected = dict(FIXED_EDR_CROSS_BIND_LABELS[stage])
    actual = {"energy": base_menu.get("energy_label"),
              "temperature": base_menu.get("temperature_label"),
              "pressure": base_menu.get("pressure_label")}
    if actual != expected:
        raise ReferenceContractError(f"base_menu_labels_ne_fixed:{run_id}:{stage}")
    return actual


# ---------- the SINGLE complete v0.2 validator: v0.1 full check + cross-bind + own anchor ----------
def validate_package_manifest_v0_2(manifest):
    """Validate the complete v0.2 package. Runs v0.1's full validation of the embedded
    `base_manifest`, then cross-binds every addendum field to that base (seeds recomputed from the
    base root; addendum + base menu labels both fixed; assembled identity bound to the same base
    run), and finally verifies the v0.2 envelope's own payload/self digests. No bypass path."""
    C1._exact_keys(manifest, ("manifest_self_digest", "payload", "payload_digest", "schema"),
                   "manifest_v0_2")
    if manifest["schema"] != SCHEMA_V0_2:
        raise ReferenceContractError(f"manifest_v0_2_schema_ne:{manifest['schema']!r}")
    payload = manifest["payload"]
    C1._exact_keys(payload, ("base_manifest", "role_seed_ledger", "runs_addendum"),
                   "manifest_v0_2_payload")

    base = payload["base_manifest"]
    C1.validate_package_manifest(base)                               # full v0.1 validation (real call-through)

    # --- fix 1: role seeds RECOMPUTED from the base seed root, object-for-object equal ---
    root_hex = base["payload"]["contract"]["seed_contract"]["root_hex"]
    if payload["role_seed_ledger"] != build_role_seed_ledger(root_hex):
        raise ReferenceContractError("role_seed_ledger_ne_recomputed_from_base_root")
    validate_role_seed_ledger(payload["role_seed_ledger"])          # + unique + disjoint-from-684

    # v0.1 validation guarantees run_ids == RUN_IDS in IDENTITIES order, so this lookup is safe
    base_runs = {run["run_id"]: run for run in base["payload"]["runs"]}
    base_menus = {run_id: {stg["stage"]: stg["edr_menu"] for stg in run["stages"]
                           if stg["stage"] in FIXED_EDR_CROSS_BIND_LABELS}
                  for run_id, run in base_runs.items()}

    C1._exact_keys(payload["runs_addendum"], C1.RUN_IDS, "runs_addendum")
    assembled = {}
    for run_id in C1.RUN_IDS:
        add = payload["runs_addendum"][run_id]
        C1._exact_keys(add, ("edr_labels", "phase_a_identity"), f"runs_addendum:{run_id}")
        C1._exact_keys(add["edr_labels"], ("nvt", "npt"), f"edr_labels:{run_id}")
        # --- fix 2a: addendum labels fixed AND base run's own menu labels == same fixed set ---
        for stage in ("nvt", "npt"):
            validate_edr_labels(stage, add["edr_labels"][stage])
            _bind_base_menu_labels(run_id, stage, base_menus[run_id][stage])
        # --- fix 2b/2c: per-run identity paths, then assembled bound to the SAME base run ---
        validate_identity_sources(run_id, add["phase_a_identity"])
        asm, base_run = add["phase_a_identity"]["assembled"], base_runs[run_id]
        if asm["n_atoms"] != base_run["n_atoms"]:
            raise ReferenceContractError(f"assembled_n_atoms_ne_base:{run_id}")
        if asm["order_digest"] != base_run["order_digest"]:
            raise ReferenceContractError(f"assembled_order_digest_ne_base:{run_id}")
        assembled[run_id] = asm
    validate_ggg_kww_distinct(assembled[C1.RUN_IDS[0]], assembled[C1.RUN_IDS[1]])

    # --- fix 3: v0.2 envelope's own canonical anchor over {base, seeds, addendum} ---
    C1._require_sha(manifest["payload_digest"], "manifest_v0_2_payload_digest")
    if manifest["payload_digest"] != C1.payload_digest(payload):
        raise ReferenceContractError("manifest_v0_2_payload_digest_ne")
    C1._require_sha(manifest["manifest_self_digest"], "manifest_v0_2_self_digest")
    if manifest["manifest_self_digest"] != C1.manifest_self_digest(manifest):
        raise ReferenceContractError("manifest_v0_2_self_digest_ne")
    return {"ok": True, "schema": SCHEMA_V0_2, "n_runs": len(C1.RUN_IDS),
            "payload_digest": manifest["payload_digest"]}


def derive_manifest_anchor_v0_2(manifest_bytes):
    """Validate exact canonical bytes of a v0.2 package manifest and derive its only admitted outer
    anchor. No caller-asserted SHA: the file SHA is hashed from the supplied bytes, and the v0.2
    payload digest is recomputed inside `validate_package_manifest_v0_2`."""
    if not isinstance(manifest_bytes, bytes):
        raise ReferenceContractError("manifest_v0_2_bytes_must_be_bytes")
    try:
        manifest = json.loads(
            manifest_bytes.decode("utf-8"), object_pairs_hook=C1._no_duplicate_object,
            parse_constant=lambda value: (_ for _ in ()).throw(
                ReferenceContractError(f"nonfinite_json_constant:{value}")))
    except ReferenceContractError:
        raise
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ReferenceContractError(f"manifest_v0_2_bytes_not_json:{exc}") from exc
    if C1.canonical_bytes(manifest) != manifest_bytes:
        raise ReferenceContractError("manifest_v0_2_file_not_exact_canonical_bytes")
    validated = validate_package_manifest_v0_2(manifest)
    return {
        "package_manifest_file_sha256": hashlib.sha256(manifest_bytes).hexdigest(),
        "payload_digest": validated["payload_digest"],
    }
