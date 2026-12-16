"""Result-blind preregistration for the adapted-M3 technical smoke inputs.

This module has two deliberately separate jobs:

* freeze and independently re-derive the twelve GGG/DWW technical seeds, including
  physical-source bindings for the formal M3 1368-seed ledger and the frozen M2
  684-production + 10-technical seed domains; and
* describe the single immutable source package that a later read-only capture must
  fill before ``M3_SMOKE_AUTH`` can exist.

It performs no subprocess, network, GROMACS, filesystem mutation, HOLD/AUTH, or
simulation action.  The checked-in package is intentionally UNBOUND: the unique
renderer, packing entry, their recursive closure manifest, and eight exact MDP rows do
not yet have physical bytes.  ``assert_source_package_bound`` therefore refuses it.
"""
from __future__ import annotations

from decimal import Decimal, InvalidOperation
import hashlib
import json
import os
import re
import stat

import wp2_b2_reference_construction_contract_v0_2 as m2_reference
import wp2_m3_bundle_plan_v0_1 as m3_plan


class SmokeSourcePackageError(Exception):
    """Fail-closed refusal in smoke seed/source preregistration."""


SEED_SCHEMA = "adapted-m3-smoke-seed-preregistration-v0.1"
SEED_STATUS = "M3_SMOKE_SEED_PREREGISTRATION_PASS_NO_EXECUTION_AUTHORITY"
SOURCE_PACKAGE_SCHEMA = "adapted-m3-smoke-source-package-v0.1"
SOURCE_PACKAGE_UNBOUND = "M3_SMOKE_SOURCE_PACKAGE_UNBOUND"
SOURCE_PACKAGE_FILLED = "M3_SMOKE_SOURCE_PACKAGE_BINDINGS_FILLED_PENDING_PHYSICAL_JIT"
SOURCE_PACKAGE_PHYSICAL_JIT_PASS = "M3_SMOKE_SOURCE_PACKAGE_PHYSICAL_JIT_PASS"
RECURSIVE_CLOSURE_SCHEMA = "adapted-m3-smoke-recursive-source-closure-v0.1"
RUNNER_SOURCE_CLOSURE_SCHEMA = "adapted-m3-smoke-source-closure-v0.1"

# Minted with os.urandom(32) before any M3 smoke result existed.  This is a
# technical-only root: it is never a production root and never authorizes a run.
SMOKE_SEED_ROOT_HEX = "8eeda23991994411baf2326be05b9fd0626174963023c6c912983aa080bd0bf6"
SMOKE_SEED_DOMAIN = "wp2-adapted-m3-smoke-technical-only-v0.1"
SMOKE_IDENTITIES = ("GGG", "DWW")
SMOKE_SEED_ROLES = ("insert", "genion", "velocity", "nvt_ld", "npt_ld", "production_ld")
M2_TECHNICAL_ROOT_HEX = "f91d810978383794dc07e025a530c74dcc753d63b13f664c8e8429217ee348bd"
SIGNED31_MIN = 1
SIGNED31_MAX = (1 << 31) - 1
EXPECTED_SEED_EVIDENCE_DIGEST = "d9ab2988b4ec6cf99625595171a91e5e85bf34154cfdecc087fa63abd572a3fd"

# One claim on the M3 data mount is the sole resource-epoch exclusion point.
# The live observer must inspect this path and GPU compute processes; a caller
# supplied "opposite epoch inactive" boolean is not an authority input.
M3_SMOKE_RESOURCE_EPOCH = "M3_SMOKE_EXCLUSIVE"
GLOBAL_RESOURCE_EPOCH_CLAIM_PATH = "<node>/.wp2_resource_epoch.claim"
OPPOSITE_EPOCH_OBSERVATION_POLICY = "GLOBAL_CLAIM_OR_GPU_COMPUTE_PROCESS_PHYSICAL_PROBE"

STAGE2_BASE = "<node>/m3_exact38_stage2_v0_4"
STAGE2_CONTROL_ROOT = STAGE2_BASE + "/control"
STAGE2_NATIVE_ROOT = STAGE2_BASE + "/native_itp"
STAGE2_ATTEMPT_ID = "e55a3a0ef9af992a6d57169a663fe2723b2158c4cad6b0302e219df05257836d"
SMOKE_SOURCE_DEPLOYMENT_ROOT = "<node>/m3_smoke_source_v0_1"

UNBOUND = "UNBOUND"
_HEX64 = re.compile(r"^[0-9a-f]{64}$")
_ROW_KEYS = frozenset({"role", "relpath", "path", "size", "sha256"})
_ALLOWED_ROLES = frozenset({"mdp", "wrapper", "include", "force_field", "packing", "other"})
_SHARED_MDP_ROLES = ("monomer_em", "full_em")
_DYNAMIC_MDP_ROLES = ("nvt", "npt", "production_10ns")
_MDP_SCOPES = ("shared",) + SMOKE_IDENTITIES
_STAGE2_RECEIPT_ROLES = (
    "activation_receipt", "control_receipt", "control_payload_manifest",
    "native_payload_manifest", "cg_mono_manifest", "native_itp_manifest",
    "m3_packing_resolver", "packing_coverage_receipt",
)
_STAGE2_IDENTITY_ROLES = ("cg_mono", "native_itp")
_FORCEFIELD_ROLES = ("martini", "ions", "solvents", "water")
_PROJECT_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../../.."))


def _require(condition, reason):
    if not condition:
        raise SmokeSourcePackageError(reason)


def _canonical_bytes(value):
    try:
        return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False,
                          allow_nan=False).encode("utf-8")
    except (TypeError, ValueError) as exc:
        raise SmokeSourcePackageError("canonical_json_invalid:%s" % exc) from exc


def _digest(value):
    return hashlib.sha256(_canonical_bytes(value)).hexdigest()


def _sha(raw):
    return hashlib.sha256(bytes(raw)).hexdigest()


def _exact_keys(value, expected, where):
    _require(isinstance(value, dict), "%s_not_object" % where)
    _require(frozenset(value) == frozenset(expected), "%s_keys_ne_exact" % where)


def _safe_relpath(path, where):
    _require(isinstance(path, str) and path and not path.startswith("/") and "\\" not in path,
             "%s_relpath_invalid" % where)
    _require("." not in path.split("/") and ".." not in path.split("/") and "//" not in path,
             "%s_relpath_not_canonical" % where)
    return path


def _local_reader(relpath):
    _safe_relpath(relpath, "local_source")
    path = os.path.join(_PROJECT_ROOT, relpath)
    _require(os.path.isfile(path) and not os.path.islink(path), "local_source_not_regular:%s" % relpath)
    with open(path, "rb") as handle:
        return handle.read()


def _source_row(relpath, size, sha256):
    return {"relpath": relpath, "size": size, "sha256": sha256}


M3_PRODUCTION_SEED_SOURCE = _source_row(
    "peptide_martini/analysis/morphology/wp2/wp2_m3_bundle_plan_v0_1.py",
    25861,
    "60507118744fd895205d841aae2de7c00b0d9da823216e2fbc063b4398fca4e4",
)
M2_REFERENCE_SEED_SOURCE = _source_row(
    "peptide_martini/analysis/morphology/wp2/wp2_b2_reference_construction_contract_v0_2.py",
    14484,
    "4b5ee2786025c4f5702c8987466387851a41db0f6b04e677f8b98020754bff1f",
)
M2_PRODUCTION_SEED_SOURCE = _source_row(
    "peptide_martini/analysis/morphology/wp2/wp2_b2_execution_plan.py",
    16980,
    "c6093939e06f2f81f48f227e529afd6c2cb93abc29f65dd9ea15d8399286b303",
)


def derive_smoke_seed(root_hex, identity, role):
    """C2-style domain separation mapped to strict-positive signed-31-bit."""
    _require(isinstance(root_hex, str) and _HEX64.fullmatch(root_hex), "smoke_seed_root_not_hex64")
    _require(identity in SMOKE_IDENTITIES, "smoke_seed_identity_not_frozen")
    _require(role in SMOKE_SEED_ROLES, "smoke_seed_role_not_frozen")
    material = "%s\0%s\0%s\0%s" % (SMOKE_SEED_DOMAIN, root_hex, identity, role)
    return 1 + int.from_bytes(hashlib.sha256(material.encode("ascii")).digest()[:8], "big") % SIGNED31_MAX


def _smoke_seed_rows():
    return {identity: {role: derive_smoke_seed(SMOKE_SEED_ROOT_HEX, identity, role)
                       for role in SMOKE_SEED_ROLES}
            for identity in SMOKE_IDENTITIES}


def _m3_production_seeds():
    ledger = m3_plan._build_seed_ledger()
    m3_plan.validate_seed_ledger(ledger)
    _require(ledger["seed_ledger_digest"] == m3_plan.EXPECTED_SEED_LEDGER_DIGEST,
             "m3_production_ledger_digest_ne_golden")
    values = []
    for row in ledger["runs"]:
        values.extend(row["packing_seeds"][role] for role in m3_plan.PACKING_SEED_FIELDS)
        values.extend(row["dynamics_seeds"][role] for role in m3_plan.DYNAMICS_SEED_FIELDS)
    _require(len(values) == 1368 and len(set(values)) == 1368,
             "m3_production_seed_count_or_uniqueness_ne_1368")
    return frozenset(values), ledger["seed_ledger_digest"]


def _m2_frozen_seeds():
    production = frozenset(m2_reference.frozen_production_seeds())
    _require(len(production) == 684, "m2_production_seed_count_ne_684")
    technical_ledger = m2_reference.build_role_seed_ledger(M2_TECHNICAL_ROOT_HEX)
    m2_reference.validate_role_seed_ledger(technical_ledger)
    technical = frozenset(
        technical_ledger[run_id][role]
        for run_id in m2_reference.C1.RUN_IDS
        for role in m2_reference.SEED_ROLES
    )
    _require(len(technical) == 10, "m2_technical_seed_count_ne_10")
    return production, technical, _digest(technical_ledger)


def _verify_local_source(row, reader):
    _exact_keys(row, ("relpath", "size", "sha256"), "seed_source")
    raw = reader(row["relpath"])
    _require(type(raw) is bytes, "seed_source_reader_ne_bytes:%s" % row["relpath"])
    _require(type(row["size"]) is int and row["size"] == len(raw),
             "seed_source_size_ne:%s" % row["relpath"])
    _require(_HEX64.fullmatch(str(row["sha256"])) and row["sha256"] == _sha(raw),
             "seed_source_sha_ne:%s" % row["relpath"])
    return raw


def _build_seed_preregistration(reader):
    """Build the complete result-blind seed evidence from physically located local sources."""
    for source in (M3_PRODUCTION_SEED_SOURCE, M2_REFERENCE_SEED_SOURCE, M2_PRODUCTION_SEED_SOURCE):
        _verify_local_source(source, reader)
    rows = _smoke_seed_rows()
    smoke = [rows[identity][role] for identity in SMOKE_IDENTITIES for role in SMOKE_SEED_ROLES]
    m3_values, m3_digest = _m3_production_seeds()
    m2_production, m2_technical, m2_technical_digest = _m2_frozen_seeds()
    _require(len(smoke) == 12 and len(set(smoke)) == 12, "smoke_seed_count_or_uniqueness_ne_12")
    _require(not (set(smoke) & m3_values), "smoke_seed_intersects_m3_production")
    _require(not (set(smoke) & m2_production), "smoke_seed_intersects_m2_production")
    _require(not (set(smoke) & m2_technical), "smoke_seed_intersects_m2_technical")
    _require(SMOKE_SEED_ROOT_HEX not in {m3_plan.PACKING_SEED_ROOT, m3_plan.DYNAMICS_SEED_ROOT,
                                        M2_TECHNICAL_ROOT_HEX},
             "smoke_seed_root_reuses_frozen_root")
    body = {
        "schema": SEED_SCHEMA,
        "status": SEED_STATUS,
        "authority": {"gromacs": False, "hold": False, "auth": False, "production": False},
        "root_provenance": {
            "generator": "os.urandom(32)",
            "csprng": True,
            "fixed_before_any_smoke_result": True,
            "derived_from_pipeline_artifact": False,
        },
        "domain": SMOKE_SEED_DOMAIN,
        "derivation": (
            "1 + uint64_be(SHA256(domain\\0root_hex\\0identity\\0role)[0:8]) mod (2^31-1)"
        ),
        "root_hex": SMOKE_SEED_ROOT_HEX,
        "signed31_min": SIGNED31_MIN,
        "signed31_max": SIGNED31_MAX,
        "identities": list(SMOKE_IDENTITIES),
        "roles": list(SMOKE_SEED_ROLES),
        "seeds": rows,
        "physical_sources": {
            "m3_production_1368": dict(M3_PRODUCTION_SEED_SOURCE),
            "m2_production_684": dict(M2_PRODUCTION_SEED_SOURCE),
            "m2_reference_contract": dict(M2_REFERENCE_SEED_SOURCE),
        },
        "recomputed_exclusions": {
            "m3_production_seed_count": len(m3_values),
            "m3_production_seed_ledger_digest": m3_digest,
            "m2_production_seed_count": len(m2_production),
            "m2_production_seed_ledger_digest": m2_reference.XP.EXPECTED_SEED_LEDGER_DIGEST,
            "m2_technical_seed_count": len(m2_technical),
            "m2_technical_root_hex": M2_TECHNICAL_ROOT_HEX,
            "m2_technical_seed_ledger_digest": m2_technical_digest,
            "smoke_seed_count": len(smoke),
            "smoke_unique_seed_count": len(set(smoke)),
            "intersection_with_m3_production": [],
            "intersection_with_m2_production": [],
            "intersection_with_m2_technical": [],
        },
    }
    body["evidence_digest"] = _digest(body)
    _validate_seed_preregistration(body, reader)
    return body


def _validate_seed_preregistration(evidence, reader):
    # The function is intentionally written without trusting a caller-submitted exclusion set.
    _exact_keys(evidence, ("schema", "status", "authority", "root_provenance", "domain",
                           "derivation", "root_hex",
                           "signed31_min", "signed31_max", "identities", "roles", "seeds",
                           "physical_sources", "recomputed_exclusions", "evidence_digest"),
                "seed_evidence")
    _require(evidence["schema"] == SEED_SCHEMA and evidence["status"] == SEED_STATUS,
             "seed_evidence_schema_or_status_ne")
    _require(evidence["authority"] == {"gromacs": False, "hold": False, "auth": False,
                                       "production": False}, "seed_evidence_authority_ne")
    _require(evidence["root_provenance"] == {
        "generator": "os.urandom(32)", "csprng": True, "fixed_before_any_smoke_result": True,
        "derived_from_pipeline_artifact": False,
    }, "seed_root_provenance_ne")
    _require(evidence["domain"] == SMOKE_SEED_DOMAIN and evidence["root_hex"] == SMOKE_SEED_ROOT_HEX,
             "seed_domain_or_root_ne_frozen")
    _require(evidence["derivation"] == (
        "1 + uint64_be(SHA256(domain\\0root_hex\\0identity\\0role)[0:8]) mod (2^31-1)"
    ), "seed_derivation_ne_frozen")
    _require(evidence["identities"] == list(SMOKE_IDENTITIES)
             and evidence["roles"] == list(SMOKE_SEED_ROLES), "seed_roster_ne_frozen")
    _require(evidence["signed31_min"] == SIGNED31_MIN
             and evidence["signed31_max"] == SIGNED31_MAX, "seed_signed31_range_ne")
    _require(evidence["seeds"] == _smoke_seed_rows(), "smoke_seed_rows_ne_recomputed")
    _require(SMOKE_SEED_ROOT_HEX not in {m3_plan.PACKING_SEED_ROOT, m3_plan.DYNAMICS_SEED_ROOT,
                                        M2_TECHNICAL_ROOT_HEX},
             "smoke_seed_root_reuses_frozen_root")
    _require(evidence["physical_sources"] == {
        "m3_production_1368": dict(M3_PRODUCTION_SEED_SOURCE),
        "m2_production_684": dict(M2_PRODUCTION_SEED_SOURCE),
        "m2_reference_contract": dict(M2_REFERENCE_SEED_SOURCE),
    }, "seed_physical_sources_ne_frozen")
    for source_role in ("m3_production_1368", "m2_production_684", "m2_reference_contract"):
        _verify_local_source(evidence["physical_sources"][source_role], reader)
    smoke = {evidence["seeds"][identity][role]
             for identity in SMOKE_IDENTITIES for role in SMOKE_SEED_ROLES}
    _require(len(smoke) == 12 and all(type(value) is int and SIGNED31_MIN <= value <= SIGNED31_MAX
                                     for value in smoke), "smoke_seed_range_or_uniqueness_ne")
    m3_values, m3_digest = _m3_production_seeds()
    m2_production, m2_technical, m2_technical_digest = _m2_frozen_seeds()
    expected_exclusions = {
        "m3_production_seed_count": 1368,
        "m3_production_seed_ledger_digest": m3_digest,
        "m2_production_seed_count": 684,
        "m2_production_seed_ledger_digest": m2_reference.XP.EXPECTED_SEED_LEDGER_DIGEST,
        "m2_technical_seed_count": 10,
        "m2_technical_root_hex": M2_TECHNICAL_ROOT_HEX,
        "m2_technical_seed_ledger_digest": m2_technical_digest,
        "smoke_seed_count": 12,
        "smoke_unique_seed_count": 12,
        "intersection_with_m3_production": sorted(smoke & m3_values),
        "intersection_with_m2_production": sorted(smoke & m2_production),
        "intersection_with_m2_technical": sorted(smoke & m2_technical),
    }
    _require(evidence["recomputed_exclusions"] == expected_exclusions,
             "seed_exclusion_evidence_ne_recomputed")
    _require(not any(expected_exclusions[key] for key in (
        "intersection_with_m3_production", "intersection_with_m2_production",
        "intersection_with_m2_technical")), "smoke_seed_intersection_nonzero")
    unsigned = dict(evidence)
    claim = unsigned.pop("evidence_digest")
    _require(_HEX64.fullmatch(str(claim)) and claim == _digest(unsigned)
             and claim == EXPECTED_SEED_EVIDENCE_DIGEST,
             "seed_evidence_digest_ne")
    return True


def build_seed_preregistration():
    """Public builder with the physical local-source reader fixed by this module."""
    return _build_seed_preregistration(_local_reader)


def validate_seed_preregistration(evidence):
    """Public validator with no caller-supplied physical-source reader."""
    return _validate_seed_preregistration(evidence, _local_reader)


def _row(role, relpath, path=UNBOUND, size=UNBOUND, sha256=UNBOUND):
    return {"role": role, "relpath": relpath, "path": path, "size": size, "sha256": sha256}


def _known_row(role, relpath, path, size, sha256):
    return _row(role, relpath, path, size, sha256)


STAGE2_ROWS = {
    "activation_receipt": _known_row(
        "other", "stage2/outer_receipt.json", STAGE2_BASE + "/outer_receipt.json", 3227,
        "4ea3e403c3f650c9a6cdfd47c0c6033d35ec08d565cc310fb82f560511281309"),
    "control_receipt": _known_row(
        "other", "stage2/control/outer_candidate_receipt.json",
        STAGE2_CONTROL_ROOT + "/outer_candidate_receipt.json", 3046,
        "8ee2259683d840f58ae9212a0e2ed152252ed16ed8fd25cafe6f0b693d8adf25"),
    "control_payload_manifest": _known_row(
        "other", "stage2/control/payload_manifest.json",
        STAGE2_CONTROL_ROOT + "/payload_manifest.json", 11549,
        "374cbfac3143f1a7cd059dc3712cf30c3c4dfc0aa724ddbf675e8c7d649c7b7b"),
    "native_payload_manifest": _known_row(
        "other", "stage2/native/payload_manifest.json",
        STAGE2_NATIVE_ROOT + "/payload_manifest.json", 11549,
        "374cbfac3143f1a7cd059dc3712cf30c3c4dfc0aa724ddbf675e8c7d649c7b7b"),
    "cg_mono_manifest": _known_row(
        "other", "stage2/native/manifests/cg_mono_manifest.json",
        STAGE2_NATIVE_ROOT + "/manifests/cg_mono_manifest.json", 4589,
        "074e21a107828b2930ffe790ed1e4c695dddf4e7c702b6afa5452f2f29d6feed"),
    "native_itp_manifest": _known_row(
        "other", "stage2/native/manifests/native_itp_manifest.json",
        STAGE2_NATIVE_ROOT + "/manifests/native_itp_manifest.json", 4599,
        "ca3068aeb6feed7ec5b456e563230256753a4489b82693827fadfd608c358f34"),
    "m3_packing_resolver": _known_row(
        "other", "stage2/native/resolver/m3_packing_resolver.json",
        STAGE2_NATIVE_ROOT + "/resolver/m3_packing_resolver.json", 669,
        "c2c382ab39c4c61ebfe4866b2e627c02ae5c28b1e943090a5feaf4e5005a3dec"),
    "packing_coverage_receipt": _known_row(
        "other", "stage2/native/resolver/packing_coverage_receipt.json",
        STAGE2_NATIVE_ROOT + "/resolver/packing_coverage_receipt.json", 481,
        "c4ffcc8ad9a24c2542124543957e0ae7b33410689d00ab3fba583b72eeacd048"),
}

STAGE2_IDENTITY_ROWS = {
    "GGG": {
        "cg_mono": _known_row("include", "stage2/native/cg_mono/GGG.pdb",
                              STAGE2_NATIVE_ROOT + "/cg_mono/GGG.pdb", 311,
                              "cf61d194999e74ec2b494eb97b4da1e81c3155e4b1a2c06b985d0758a0857da9"),
        "native_itp": _known_row("include", "stage2/native/exact38/GGG.itp",
                                 STAGE2_NATIVE_ROOT + "/exact38/GGG.itp", 1357,
                                 "81d525d2ac9a1ed5b1ee58db45ee3aa3adb6770010439be72a473639484a614c"),
    },
    "DWW": {
        "cg_mono": _known_row("include", "stage2/native/cg_mono/DWW.pdb",
                              STAGE2_NATIVE_ROOT + "/cg_mono/DWW.pdb", 1351,
                              "db2910454689791a1ba0e0319b983810c7649fe86fa0942ea3a32bf097d1e11d"),
        "native_itp": _known_row("include", "stage2/native/exact38/DWW.itp",
                                 STAGE2_NATIVE_ROOT + "/exact38/DWW.itp", 3034,
                                 "fca180949625d47c9d03189f1ed018dffa356a04fa144957d04fc7374827fc57"),
    },
}

# Exactly one row has role=force_field because the public smoke runner binds that
# row to the activated Stage-2 FF.  Ions/solvents are includes; water is packing.
FORCEFIELD_ROWS = {
    "martini": _known_row("force_field", "forcefield/martini_v3.0.0.itp",
                          STAGE2_CONTROL_ROOT + "/source/martini3/martini_v3.0.0.itp",
                          16030960,
                          "0ecbf0ff334b2ec21dc5e3151aca42167b977bc2aed41eb2a44bd8c997754894"),
    "ions": _known_row("include", "forcefield/martini_v3.0.0_ions_v1.itp",
                       SMOKE_SOURCE_DEPLOYMENT_ROOT + "/forcefield/martini_v3.0.0_ions_v1.itp", 7851,
                       "699aba132755b0ef13a0d7b41e6230a27777781bdc8075507413b89499c2be4f"),
    "solvents": _known_row("include", "forcefield/martini_v3.0.0_solvents_v1.itp",
                           SMOKE_SOURCE_DEPLOYMENT_ROOT + "/forcefield/martini_v3.0.0_solvents_v1.itp", 14432,
                           "e6a78414b317c38a1a816eded4aee6082a5da1ed229a126359f0cc92314dcb4e"),
    "water": _known_row("packing", "forcefield/water.gro",
                        SMOKE_SOURCE_DEPLOYMENT_ROOT + "/forcefield/water.gro", 27643,
                        "a14626e1b935673f42391c7aa4d51a2ea70fed98a7abfc1b677940f04a005f24"),
}

LOCAL_FORCEFIELD_SOURCES = {
    "martini": _source_row("peptide_martini/martini3/martini_v3.0.0.itp", 16030960,
                           "0ecbf0ff334b2ec21dc5e3151aca42167b977bc2aed41eb2a44bd8c997754894"),
    "ions": _source_row("peptide_martini/martini3/martini_v3.0.0_ions_v1.itp", 7851,
                        "699aba132755b0ef13a0d7b41e6230a27777781bdc8075507413b89499c2be4f"),
    "solvents": _source_row("peptide_martini/martini3/martini_v3.0.0_solvents_v1.itp", 14432,
                            "e6a78414b317c38a1a816eded4aee6082a5da1ed229a126359f0cc92314dcb4e"),
    "water": _source_row("peptide_martini/martini3/water.gro", 27643,
                         "a14626e1b935673f42391c7aa4d51a2ea70fed98a7abfc1b677940f04a005f24"),
}

LOCAL_RADII_SOURCE = _source_row(
    "peptide_martini/analysis/morphology/wp2/wp2_vdwradii_exact021_m3_panel38_v0_1.dat",
    1019,
    "a95960c18fbd4f00ac4c9810ef1034d84aac903027337cd021897b82286fc7f7",
)
RAW_RADII_PACKAGE_ROW = _known_row(
    "packing", "packing/wp2_vdwradii_exact021_m3_panel38_v0_1.dat",
    SMOKE_SOURCE_DEPLOYMENT_ROOT + "/packing/wp2_vdwradii_exact021_m3_panel38_v0_1.dat",
    1019,
    "a95960c18fbd4f00ac4c9810ef1034d84aac903027337cd021897b82286fc7f7",
)


def _unbound_execution_sources():
    return {
        "wrapper_renderer": _row("other", "source/wp2_m3_smoke_wrapper_renderer_v0_1.py"),
        "packing_entry": _row("wrapper", "bin/wp2_m3_smoke_pack_v0_1.sh"),
        "recursive_closure_manifest": _row("other", "control/wrapper_recursive_closure.json"),
        "mdps": {
            "shared": {role: _row("mdp", "mdp/shared/%s.mdp" % role)
                       for role in _SHARED_MDP_ROLES},
            **{identity: {role: _row("mdp", "mdp/%s/%s.mdp" % (identity, role))
                          for role in _DYNAMIC_MDP_ROLES}
               for identity in SMOKE_IDENTITIES},
        },
    }


def _seed_materialization_contract():
    """Expose all twelve seeds at the two exact byte-producing boundaries."""
    seeds = _smoke_seed_rows()
    return {
        "packing_entry_roles": ["insert", "genion"],
        "packing_entry_seeds": {
            identity: {role: seeds[identity][role] for role in ("insert", "genion")}
            for identity in SMOKE_IDENTITIES
        },
        "dynamic_mdp_seed_fields": {
            "nvt": {"gen-seed": "velocity", "ld-seed": "nvt_ld"},
            "npt": {"ld-seed": "npt_ld"},
            "production_10ns": {"ld-seed": "production_ld"},
        },
        "dynamic_mdp_seeds": {
            identity: {
                role: seeds[identity][role]
                for role in ("velocity", "nvt_ld", "npt_ld", "production_ld")
            }
            for identity in SMOKE_IDENTITIES
        },
    }


def _mdp_rows(execution_sources):
    rows = [execution_sources["mdps"]["shared"][role] for role in _SHARED_MDP_ROLES]
    for identity in SMOKE_IDENTITIES:
        rows.extend(execution_sources["mdps"][identity][role] for role in _DYNAMIC_MDP_ROLES)
    return rows


def _all_primary_rows(package):
    rows = [package["stage2"]["receipts_and_manifests"][role]
            for role in _STAGE2_RECEIPT_ROLES]
    for identity in SMOKE_IDENTITIES:
        rows.extend(package["stage2"]["identity_inputs"][identity][role]
                    for role in _STAGE2_IDENTITY_ROLES)
    rows.extend(package["forcefield"][role] for role in _FORCEFIELD_ROLES)
    rows.append(package["radii_policy"]["raw_radii_asset"])
    execution = package["execution_sources"]
    rows.extend((execution["wrapper_renderer"], execution["packing_entry"],
                 execution["recursive_closure_manifest"]))
    rows.extend(_mdp_rows(execution))
    return rows


def _row_is_bound(row):
    return (row["path"] != UNBOUND and type(row["size"]) is int and row["size"] > 0
            and isinstance(row["sha256"], str) and bool(_HEX64.fullmatch(row["sha256"])))


def _validate_row(row, where, allow_unbound=True):
    _exact_keys(row, _ROW_KEYS, where)
    _require(row["role"] in _ALLOWED_ROLES, "%s_role_invalid" % where)
    _safe_relpath(row["relpath"], where)
    if row["path"] == UNBOUND or row["size"] == UNBOUND or row["sha256"] == UNBOUND:
        _require(allow_unbound and row["path"] == row["size"] == row["sha256"] == UNBOUND,
                 "%s_partial_unbound" % where)
        return False
    _require(isinstance(row["path"], str) and row["path"].startswith("/")
             and os.path.normpath(row["path"]) == row["path"], "%s_path_not_canonical_absolute" % where)
    _require(type(row["size"]) is int and row["size"] > 0, "%s_size_invalid" % where)
    _require(isinstance(row["sha256"], str) and _HEX64.fullmatch(row["sha256"]),
             "%s_sha_invalid" % where)
    return True


def build_unbound_source_package(seed_evidence=None):
    if seed_evidence is None:
        seed_evidence = build_seed_preregistration()
    validate_seed_preregistration(seed_evidence)
    package = {
        "schema": SOURCE_PACKAGE_SCHEMA,
        "status": SOURCE_PACKAGE_UNBOUND,
        "authority": {"gromacs": False, "hold": False, "auth": False, "remote_write": False},
        "resource_exclusion": {
            "resource_epoch": M3_SMOKE_RESOURCE_EPOCH,
            "global_claim_path": GLOBAL_RESOURCE_EPOCH_CLAIM_PATH,
            "opposite_epoch_observation": OPPOSITE_EPOCH_OBSERVATION_POLICY,
        },
        "seed_preregistration_digest": seed_evidence["evidence_digest"],
        "seed_materialization": _seed_materialization_contract(),
        "source_deployment_root": SMOKE_SOURCE_DEPLOYMENT_ROOT,
        "stage2": {
            "base": STAGE2_BASE,
            "control_root": STAGE2_CONTROL_ROOT,
            "native_root": STAGE2_NATIVE_ROOT,
            "attempt_id": STAGE2_ATTEMPT_ID,
            "receipts_and_manifests": {key: dict(value) for key, value in STAGE2_ROWS.items()},
            "identity_inputs": {identity: {key: dict(value) for key, value in rows.items()}
                                for identity, rows in STAGE2_IDENTITY_ROWS.items()},
        },
        "local_forcefield_sources": {key: dict(value)
                                     for key, value in LOCAL_FORCEFIELD_SOURCES.items()},
        "forcefield": {key: dict(value) for key, value in FORCEFIELD_ROWS.items()},
        "radii_policy": {
            "raw_radii_asset": dict(RAW_RADII_PACKAGE_ROW),
            "local_raw_radii_source": dict(LOCAL_RADII_SOURCE),
            "stage2_resolver_role": "m3_packing_resolver",
            "stage2_coverage_role": "packing_coverage_receipt",
            "exact_domain_keys": 43,
            "fallback_hits": 0,
            "radius_nm_uniform": 0.21,
            "solvent_bead_included": True,
            "m2_resolver_reused": False,
        },
        "execution_sources": _unbound_execution_sources(),
        "canonical_reference_identity": "GGG",
        "tier2_reference_stages": ["monomer_em", "full_em", "nvt", "npt"],
        "production_smoke_role": "production_10ns_per_identity",
        "recursive_closure_rule": (
            "recursive_closure_manifest seals every transitive renderer/packing source dependency; "
            "primary renderer/packing/MDP/FF rows are package rows and may not be duplicated"
        ),
    }
    package["package_digest"] = _digest(package)
    validate_source_package_structure(package)
    validate_local_source_authorities(package)
    return package


def validate_source_package_structure(package):
    _exact_keys(package, ("schema", "status", "authority", "resource_exclusion",
                          "seed_preregistration_digest", "seed_materialization",
                          "stage2", "local_forcefield_sources",
                          "source_deployment_root", "forcefield",
                          "radii_policy",
                          "execution_sources", "canonical_reference_identity",
                          "tier2_reference_stages", "production_smoke_role",
                          "recursive_closure_rule", "package_digest"), "source_package")
    _require(package["schema"] == SOURCE_PACKAGE_SCHEMA, "source_package_schema_ne")
    _require(package["authority"] == {"gromacs": False, "hold": False, "auth": False,
                                      "remote_write": False}, "source_package_authority_ne")
    _require(package["resource_exclusion"] == {
        "resource_epoch": M3_SMOKE_RESOURCE_EPOCH,
        "global_claim_path": GLOBAL_RESOURCE_EPOCH_CLAIM_PATH,
        "opposite_epoch_observation": OPPOSITE_EPOCH_OBSERVATION_POLICY,
    }, "source_package_resource_exclusion_ne")
    _require(_HEX64.fullmatch(str(package["seed_preregistration_digest"]))
             and package["seed_preregistration_digest"] == EXPECTED_SEED_EVIDENCE_DIGEST,
             "source_package_seed_digest_ne_frozen")
    _require(package["seed_materialization"] == _seed_materialization_contract(),
             "source_package_seed_materialization_ne_frozen")
    _require(package["source_deployment_root"] == SMOKE_SOURCE_DEPLOYMENT_ROOT,
             "source_deployment_root_ne_frozen")
    stage2 = package["stage2"]
    _exact_keys(stage2, ("base", "control_root", "native_root", "attempt_id",
                         "receipts_and_manifests", "identity_inputs"), "stage2")
    _require(stage2["base"] == STAGE2_BASE and stage2["control_root"] == STAGE2_CONTROL_ROOT
             and stage2["native_root"] == STAGE2_NATIVE_ROOT
             and stage2["attempt_id"] == STAGE2_ATTEMPT_ID, "stage2_locator_ne_preregistered")
    _require(frozenset(stage2["receipts_and_manifests"]) == frozenset(_STAGE2_RECEIPT_ROLES),
             "stage2_receipt_roles_ne")
    _require(frozenset(stage2["identity_inputs"]) == frozenset(SMOKE_IDENTITIES),
             "stage2_identity_domain_ne")
    for identity in SMOKE_IDENTITIES:
        _require(frozenset(stage2["identity_inputs"][identity])
                 == frozenset(_STAGE2_IDENTITY_ROLES),
                 "stage2_identity_roles_ne:%s" % identity)
    for role in ("m3_packing_resolver", "packing_coverage_receipt"):
        _require(stage2["receipts_and_manifests"][role] == STAGE2_ROWS[role],
                 "stage2_m3_radii_receipt_row_ne_frozen:%s" % role)
    _require(package["forcefield"] == {key: dict(value) for key, value in FORCEFIELD_ROWS.items()},
             "forcefield_rows_ne_frozen")
    _require(package["local_forcefield_sources"] == {
        key: dict(value) for key, value in LOCAL_FORCEFIELD_SOURCES.items()
    }, "local_forcefield_sources_ne_frozen")
    _exact_keys(package["radii_policy"], ("raw_radii_asset", "local_raw_radii_source",
                                          "stage2_resolver_role", "stage2_coverage_role",
                                          "exact_domain_keys", "fallback_hits", "radius_nm_uniform",
                                          "solvent_bead_included", "m2_resolver_reused"),
                "radii_policy")
    _require(package["radii_policy"] == {
        "raw_radii_asset": dict(RAW_RADII_PACKAGE_ROW),
        "local_raw_radii_source": dict(LOCAL_RADII_SOURCE),
        "stage2_resolver_role": "m3_packing_resolver",
        "stage2_coverage_role": "packing_coverage_receipt",
        "exact_domain_keys": 43,
        "fallback_hits": 0,
        "radius_nm_uniform": 0.21,
        "solvent_bead_included": True,
        "m2_resolver_reused": False,
    }, "radii_policy_ne_frozen_m3_exact43")
    execution = package["execution_sources"]
    _exact_keys(execution, ("wrapper_renderer", "packing_entry", "recursive_closure_manifest", "mdps"),
                "execution_sources")
    _require(execution["wrapper_renderer"]["role"] == "other"
             and execution["packing_entry"]["role"] == "wrapper"
             and execution["recursive_closure_manifest"]["role"] == "other",
             "unique_renderer_or_packing_role_ne")
    _require(frozenset(execution["mdps"]) == frozenset(_MDP_SCOPES),
             "mdp_scope_roster_ne_shared_GGG_DWW")
    _require(frozenset(execution["mdps"]["shared"]) == frozenset(_SHARED_MDP_ROLES),
             "shared_mdp_roles_ne_exact_two")
    for identity in SMOKE_IDENTITIES:
        _require(frozenset(execution["mdps"][identity]) == frozenset(_DYNAMIC_MDP_ROLES),
                 "dynamic_mdp_roles_ne_exact_three:%s" % identity)
    _require(all(row["role"] == "mdp" for row in _mdp_rows(execution)), "mdp_row_role_ne")
    _require(package["canonical_reference_identity"] == "GGG", "tier2_canonical_identity_ne_GGG")
    _require(package["tier2_reference_stages"] == ["monomer_em", "full_em", "nvt", "npt"],
             "tier2_reference_stage_roster_ne")
    _require(package["production_smoke_role"] == "production_10ns_per_identity",
             "production_smoke_role_ne")
    rows = _all_primary_rows(package)
    bound_flags = [_validate_row(row, "package_row") for row in rows]
    for row in (execution["wrapper_renderer"], execution["packing_entry"],
                execution["recursive_closure_manifest"], *_mdp_rows(execution)):
        if _row_is_bound(row):
            _require(row["path"] == SMOKE_SOURCE_DEPLOYMENT_ROOT + "/" + row["relpath"],
                     "execution_source_path_ne_deployment_root:%s" % row["relpath"])
    relpaths = [row["relpath"] for row in rows]
    _require(len(relpaths) == len(set(relpaths)), "source_package_duplicate_relpath")
    expected_status = SOURCE_PACKAGE_FILLED if all(bound_flags) else SOURCE_PACKAGE_UNBOUND
    _require(package["status"] == expected_status, "source_package_status_ne_binding_state")
    unsigned = dict(package)
    claim = unsigned.pop("package_digest")
    _require(_HEX64.fullmatch(str(claim)) and claim == _digest(unsigned), "source_package_digest_ne")
    return expected_status


def _validate_local_source_authorities(package, reader):
    """Physically bind the four checked-in M3 FF assets to their cluster package rows."""
    validate_source_package_structure(package)
    _require(frozenset(package["local_forcefield_sources"]) == frozenset(_FORCEFIELD_ROLES)
             and frozenset(package["forcefield"]) == frozenset(_FORCEFIELD_ROLES),
             "local_forcefield_role_domain_ne_cluster")
    for role in _FORCEFIELD_ROLES:
        local = package["local_forcefield_sources"][role]
        _verify_local_source(local, reader)
        cluster = package["forcefield"][role]
        _require(local["size"] == cluster["size"] and local["sha256"] == cluster["sha256"],
                 "local_forcefield_ne_cluster_binding:%s" % role)
    local_radii = package["radii_policy"]["local_raw_radii_source"]
    local_radii_raw = _verify_local_source(local_radii, reader)
    _parse_raw_radii(local_radii_raw)
    cluster_radii = package["radii_policy"]["raw_radii_asset"]
    _require(local_radii["size"] == cluster_radii["size"]
             and local_radii["sha256"] == cluster_radii["sha256"],
             "local_radii_ne_cluster_binding")
    return True


def validate_local_source_authorities(package):
    """Public local-asset boundary with the byte reader fixed by this module."""
    return _validate_local_source_authorities(package, _local_reader)


def bind_execution_sources(package, *, wrapper_renderer, packing_entry, recursive_closure_manifest, mdps):
    """Fill only the preregistered source slots; rebinding or partial binding is forbidden."""
    validate_source_package_structure(package)
    _require(package["status"] == SOURCE_PACKAGE_UNBOUND, "source_package_not_unbound_template")
    _require(frozenset(mdps) == frozenset(_MDP_SCOPES),
             "bind_mdp_scope_roster_ne_shared_GGG_DWW")
    _require(frozenset(mdps["shared"]) == frozenset(_SHARED_MDP_ROLES),
             "bind_shared_mdp_roles_ne")
    for identity in SMOKE_IDENTITIES:
        _require(frozenset(mdps[identity]) == frozenset(_DYNAMIC_MDP_ROLES),
                 "bind_dynamic_mdp_roles_ne:%s" % identity)
    expected = package["execution_sources"]
    for key, row in (("wrapper_renderer", wrapper_renderer), ("packing_entry", packing_entry),
                     ("recursive_closure_manifest", recursive_closure_manifest)):
        _require(expected[key]["path"] == expected[key]["size"] == expected[key]["sha256"] == UNBOUND,
                 "bind_rebinds_primary:%s" % key)
        _validate_row(row, "bind_%s" % key, allow_unbound=False)
        _require(row["role"] == expected[key]["role"] and row["relpath"] == expected[key]["relpath"],
                 "bind_primary_identity_ne:%s" % key)
        _require(row["path"] == SMOKE_SOURCE_DEPLOYMENT_ROOT + "/" + row["relpath"],
                 "bind_primary_path_ne_deployment_root:%s" % key)
    for scope in ("shared",) + SMOKE_IDENTITIES:
        roles = _SHARED_MDP_ROLES if scope == "shared" else _DYNAMIC_MDP_ROLES
        for role in roles:
            row = mdps[scope][role]
            _validate_row(row, "bind_mdp:%s:%s" % (scope, role), allow_unbound=False)
            _require(row["role"] == "mdp"
                     and row["relpath"] == expected["mdps"][scope][role]["relpath"],
                     "bind_mdp_identity_ne:%s:%s" % (scope, role))
            _require(row["path"] == SMOKE_SOURCE_DEPLOYMENT_ROOT + "/" + row["relpath"],
                     "bind_mdp_path_ne_deployment_root:%s:%s" % (scope, role))
    out = dict(package)
    out["execution_sources"] = {
        "wrapper_renderer": dict(wrapper_renderer),
        "packing_entry": dict(packing_entry),
        "recursive_closure_manifest": dict(recursive_closure_manifest),
        "mdps": {
            "shared": {role: dict(mdps["shared"][role]) for role in _SHARED_MDP_ROLES},
            **{identity: {role: dict(mdps[identity][role]) for role in _DYNAMIC_MDP_ROLES}
               for identity in SMOKE_IDENTITIES},
        },
    }
    out["status"] = SOURCE_PACKAGE_FILLED
    out.pop("package_digest", None)
    out["package_digest"] = _digest(out)
    validate_source_package_structure(out)
    return out


def build_recursive_closure_manifest(entries):
    _require(isinstance(entries, list), "recursive_entries_not_list")
    normalized = []
    for row in entries:
        _validate_row(row, "recursive_entry", allow_unbound=False)
        _require(row["path"] == SMOKE_SOURCE_DEPLOYMENT_ROOT + "/" + row["relpath"],
                 "recursive_entry_path_ne_deployment_root")
        normalized.append(dict(row))
    _require(normalized == sorted(normalized, key=lambda row: (row["relpath"], row["role"])),
             "recursive_entries_not_sorted")
    _require(len({row["relpath"] for row in normalized}) == len(normalized),
             "recursive_entry_duplicate_relpath")
    manifest = {"schema": RECURSIVE_CLOSURE_SCHEMA, "entries": normalized}
    manifest["manifest_digest"] = _digest(manifest)
    return manifest


def validate_recursive_closure_manifest(raw, reader, observer, primary_relpaths):
    try:
        manifest = json.loads(bytes(raw).decode("utf-8"))
    except Exception as exc:  # noqa: BLE001
        raise SmokeSourcePackageError("recursive_closure_json_invalid:%s" % exc) from exc
    _exact_keys(manifest, ("schema", "entries", "manifest_digest"), "recursive_closure")
    _require(manifest["schema"] == RECURSIVE_CLOSURE_SCHEMA, "recursive_closure_schema_ne")
    entries = manifest["entries"]
    _require(isinstance(entries, list), "recursive_closure_entries_not_list")
    _require(entries == sorted(entries, key=lambda row: (row.get("relpath", ""), row.get("role", ""))),
             "recursive_closure_entries_not_sorted")
    seen = set()
    for row in entries:
        _validate_row(row, "recursive_entry", allow_unbound=False)
        _require(row["relpath"] not in primary_relpaths, "recursive_entry_duplicates_primary")
        _require(row["relpath"] not in seen, "recursive_entry_duplicate_relpath")
        seen.add(row["relpath"])
        _require(row["path"] == SMOKE_SOURCE_DEPLOYMENT_ROOT + "/" + row["relpath"],
                 "recursive_entry_path_ne_deployment_root")
        _verify_physical_row(row, reader, observer)
    unsigned = dict(manifest)
    claim = unsigned.pop("manifest_digest")
    _require(_HEX64.fullmatch(str(claim)) and claim == _digest(unsigned),
             "recursive_closure_manifest_digest_ne")
    return entries


def _authority_root_for(path):
    for root in (STAGE2_CONTROL_ROOT, STAGE2_NATIVE_ROOT,
                 SMOKE_SOURCE_DEPLOYMENT_ROOT, STAGE2_BASE):
        if path == root or path.startswith(root + "/"):
            return root
    raise SmokeSourcePackageError("physical_path_outside_authority_roots:%s" % path)


def _expected_ancestor_paths(path, root):
    parent = os.path.dirname(path)
    _require(parent == root or parent.startswith(root + "/"), "physical_parent_outside_authority_root")
    paths = []
    cursor = parent
    while True:
        paths.append(cursor)
        if cursor == root:
            break
        cursor = os.path.dirname(cursor)
    return list(reversed(paths))


def _verify_physical_observation(row, observer):
    observation = observer(row["path"])
    _exact_keys(observation, ("path", "realpath", "kind", "is_symlink", "mode", "ancestors"),
                "physical_observation")
    _require(observation["path"] == row["path"] and observation["realpath"] == row["path"]
             and observation["kind"] == "regular" and observation["is_symlink"] is False,
             "physical_file_not_canonical_regular_non_symlink:%s" % row["relpath"])
    expected_mode = "0555" if row["role"] == "wrapper" else "0444"
    _require(observation["mode"] == expected_mode,
             "physical_file_mode_ne_%s:%s" % (expected_mode, row["relpath"]))
    root = _authority_root_for(row["path"])
    expected_paths = _expected_ancestor_paths(row["path"], root)
    ancestors = observation["ancestors"]
    _require(isinstance(ancestors, list) and len(ancestors) == len(expected_paths),
             "physical_ancestor_chain_length_ne:%s" % row["relpath"])
    for expected_path, ancestor in zip(expected_paths, ancestors):
        _exact_keys(ancestor, ("path", "realpath", "kind", "is_symlink", "mode"),
                    "physical_ancestor")
        expected_directory_mode = "0755" if root == STAGE2_BASE else "0555"
        _require(ancestor == {"path": expected_path, "realpath": expected_path, "kind": "directory",
                              "is_symlink": False, "mode": expected_directory_mode},
                 "physical_ancestor_not_canonical_readonly:%s" % expected_path)


def _verify_physical_row(row, reader, observer):
    _validate_row(row, "physical_row", allow_unbound=False)
    _verify_physical_observation(row, observer)
    raw = reader(row["path"])
    _require(type(raw) is bytes, "physical_reader_ne_bytes:%s" % row["relpath"])
    _require(len(raw) == row["size"], "physical_size_ne:%s" % row["relpath"])
    _require(_sha(raw) == row["sha256"], "physical_sha_ne:%s" % row["relpath"])
    return raw


def _fixed_file_reader(path):
    _require(isinstance(path, str) and path.startswith("/"), "fixed_reader_path_invalid")
    flags = os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
    try:
        descriptor = os.open(path, flags)
    except OSError as exc:
        raise SmokeSourcePackageError("fixed_reader_open_failed:%s:%s" % (path, exc)) from exc
    try:
        info = os.fstat(descriptor)
        _require(stat.S_ISREG(info.st_mode), "fixed_reader_not_regular:%s" % path)
        chunks = []
        while True:
            chunk = os.read(descriptor, 1024 * 1024)
            if not chunk:
                break
            chunks.append(chunk)
        return b"".join(chunks)
    finally:
        os.close(descriptor)


def _fixed_physical_observer(path):
    def observed(target, kind):
        try:
            info = os.lstat(target)
        except OSError as exc:
            raise SmokeSourcePackageError("physical_lstat_failed:%s:%s" % (target, exc)) from exc
        actual_kind = "regular" if stat.S_ISREG(info.st_mode) else (
            "directory" if stat.S_ISDIR(info.st_mode) else "other")
        _require(actual_kind == kind, "physical_kind_ne:%s" % target)
        return {"path": target, "realpath": os.path.realpath(target), "kind": actual_kind,
                "is_symlink": stat.S_ISLNK(info.st_mode),
                "mode": "%04o" % stat.S_IMODE(info.st_mode)}
    root = _authority_root_for(path)
    ancestors = [observed(item, "directory") for item in _expected_ancestor_paths(path, root)]
    result = observed(path, "regular")
    result["ancestors"] = ancestors
    return result


def _parse_json(raw, where):
    try:
        value = json.loads(raw.decode("utf-8"))
    except Exception as exc:  # noqa: BLE001
        raise SmokeSourcePackageError("%s_json_invalid:%s" % (where, exc)) from exc
    _require(isinstance(value, dict), "%s_json_not_object" % where)
    return value


def _parse_mdp(raw):
    values = {}
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise SmokeSourcePackageError("mdp_not_utf8") from exc
    for physical in text.splitlines():
        line = physical.split(";", 1)[0].strip()
        if not line:
            continue
        _require("=" in line, "mdp_line_without_equals")
        key, value = (part.strip().lower() for part in line.split("=", 1))
        _require(key and value and key not in values, "mdp_duplicate_or_empty_key:%s" % key)
        values[key] = value
    return values


def _validate_production_10ns_mdp(raw):
    values = _parse_mdp(raw)
    _require("dt" in values and "nsteps" in values, "production_mdp_missing_dt_or_nsteps")
    try:
        dt = Decimal(values["dt"])
        nsteps = int(values["nsteps"])
    except (InvalidOperation, ValueError) as exc:
        raise SmokeSourcePackageError("production_mdp_time_invalid") from exc
    _require(dt > 0 and nsteps > 0 and dt * nsteps == Decimal("10000"),
             "production_mdp_duration_ne_10ns")
    cadence_key = "nstxout-compressed" if "nstxout-compressed" in values else "nstxtcout"
    _require(cadence_key in values, "production_mdp_missing_compressed_output_cadence")
    try:
        cadence = int(values[cadence_key])
    except ValueError as exc:
        raise SmokeSourcePackageError("production_mdp_cadence_invalid") from exc
    _require(cadence > 0 and dt * cadence == Decimal("20"), "production_mdp_cadence_ne_20ps")


def _mdp_int(values, key, where):
    _require(key in values, "%s_missing_%s" % (where, key))
    try:
        value = int(values[key])
    except ValueError as exc:
        raise SmokeSourcePackageError("%s_%s_not_int" % (where, key)) from exc
    _require(SIGNED31_MIN <= value <= SIGNED31_MAX, "%s_%s_not_positive_signed31" % (where, key))
    return value


def _validate_seed_bound_mdps(package, raw_by_relpath):
    """Bind the six identity-specific dynamics MDPs to the preregistered twelve-seed ledger."""
    execution = package["execution_sources"]
    for role in _SHARED_MDP_ROLES:
        _parse_mdp(raw_by_relpath[execution["mdps"]["shared"][role]["relpath"]])
    seeds = _smoke_seed_rows()
    for identity in SMOKE_IDENTITIES:
        scoped = execution["mdps"][identity]
        nvt = _parse_mdp(raw_by_relpath[scoped["nvt"]["relpath"]])
        _require(nvt.get("gen-vel") == "yes", "nvt_gen_vel_ne_yes:%s" % identity)
        _require(_mdp_int(nvt, "gen-seed", "%s_nvt" % identity) == seeds[identity]["velocity"],
                 "nvt_gen_seed_ne_identity_velocity:%s" % identity)
        _require(_mdp_int(nvt, "ld-seed", "%s_nvt" % identity) == seeds[identity]["nvt_ld"],
                 "nvt_ld_seed_ne_identity:%s" % identity)
        npt = _parse_mdp(raw_by_relpath[scoped["npt"]["relpath"]])
        _require(npt.get("gen-vel") == "no", "npt_gen_vel_ne_no:%s" % identity)
        _require(_mdp_int(npt, "ld-seed", "%s_npt" % identity) == seeds[identity]["npt_ld"],
                 "npt_ld_seed_ne_identity:%s" % identity)
        production = _parse_mdp(raw_by_relpath[scoped["production_10ns"]["relpath"]])
        _require(production.get("gen-vel") == "no", "production_gen_vel_ne_no:%s" % identity)
        _require(_mdp_int(production, "ld-seed", "%s_production" % identity)
                 == seeds[identity]["production_ld"],
                 "production_ld_seed_ne_identity:%s" % identity)
        _validate_production_10ns_mdp(
            raw_by_relpath[scoped["production_10ns"]["relpath"]])


def _parse_raw_radii(raw):
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise SmokeSourcePackageError("raw_radii_not_utf8") from exc
    values = {}
    for physical in text.splitlines():
        line = physical.split(";", 1)[0].strip()
        if not line:
            continue
        fields = line.split()
        _require(len(fields) == 3, "raw_radii_row_arity_ne_3")
        key = "%s\t%s" % (fields[0], fields[1])
        _require(key not in values, "raw_radii_duplicate_key:%s" % key)
        try:
            radius = Decimal(fields[2])
        except InvalidOperation as exc:
            raise SmokeSourcePackageError("raw_radii_value_invalid:%s" % key) from exc
        _require(radius == Decimal("0.210"), "raw_radii_value_ne_0210:%s" % key)
        values[key] = 0.21
    _require(len(values) == 43 and "W\tW" in values, "raw_radii_domain_ne_exact43_with_solvent")
    return values


def _validate_radii_closure(package, raw_by_relpath, activation):
    policy = package["radii_policy"]
    receipt_rows = package["stage2"]["receipts_and_manifests"]
    raw_radii = raw_by_relpath[policy["raw_radii_asset"]["relpath"]]
    parsed_radii = _parse_raw_radii(raw_radii)
    resolver = _parse_json(raw_by_relpath[receipt_rows[policy["stage2_resolver_role"]]["relpath"]],
                           "m3_packing_resolver")
    _require(resolver == parsed_radii, "m3_resolver_ne_raw_radii_exact43")
    coverage = _parse_json(raw_by_relpath[
        receipt_rows[policy["stage2_coverage_role"]]["relpath"]], "packing_coverage_receipt")
    unsigned = dict(coverage)
    coverage_digest = unsigned.pop("coverage_receipt_digest", None)
    _require(coverage_digest == _digest(unsigned), "packing_coverage_receipt_digest_ne")
    _require(coverage == {
        "coverage_receipt_digest": "0075685de423486c15b8528cfb8691dd82f3a1fbc557ce5e47164d12fd133a05",
        "domain_size": 43,
        "fallback_hits": 0,
        "radii_file_sha256": RAW_RADII_PACKAGE_ROW["sha256"],
        "radii_relpath": "wp2_vdwradii_exact021_m3_panel38_v0_1.dat",
        "radius_nm_uniform": 0.21,
        "resolved": 43,
        "resolver_digest": STAGE2_ROWS["m3_packing_resolver"]["sha256"],
        "schema": "adapted-m3-packing-coverage-receipt-v0.1",
        "solvent_bead_included": True,
    }, "packing_coverage_receipt_ne_exact43_fallback0")
    _require(activation.get("packing_radii_file_sha256") == RAW_RADII_PACKAGE_ROW["sha256"]
             and activation.get("m3_radii_resolver_sha256")
             == STAGE2_ROWS["m3_packing_resolver"]["sha256"]
             and activation.get("exact_coverage") == {"domain_size": 43, "fallback_hits": 0},
             "stage2_activation_radii_closure_ne")
    _require(policy["m2_resolver_reused"] is False, "m2_resolver_reuse_forbidden")


def _verify_source_package_physical_jit(package, reader, observer):
    """Re-read immutable bytes/modes and return a JIT receipt; the package itself stays PENDING."""
    _require(validate_source_package_structure(package) == SOURCE_PACKAGE_FILLED,
             "source_package_not_filled_for_physical_jit")
    rows = _all_primary_rows(package)
    raw_by_relpath = {row["relpath"]: _verify_physical_row(row, reader, observer) for row in rows}
    stage2 = package["stage2"]
    receipt_rows = stage2["receipts_and_manifests"]
    activation = _parse_json(raw_by_relpath[receipt_rows["activation_receipt"]["relpath"]],
                             "stage2_activation")
    candidate = _parse_json(raw_by_relpath[receipt_rows["control_receipt"]["relpath"]],
                            "stage2_candidate")
    _require(activation.get("schema") == "adapted-m3-exact38-stage2-outer-receipt-v0.1"
             and activation.get("status") == "EXACT38_ASSET_BUILD_PASS"
             and activation.get("e2e") == "PASS", "stage2_activation_not_pass")
    for key, expected in (("attempt_id", STAGE2_ATTEMPT_ID), ("control_root", STAGE2_CONTROL_ROOT),
                          ("native_itp_root", STAGE2_NATIVE_ROOT)):
        _require(activation.get(key) == expected and candidate.get(key) == expected,
                 "stage2_receipts_cross_binding_ne:%s" % key)
    _require(receipt_rows["control_payload_manifest"]["sha256"]
             == receipt_rows["native_payload_manifest"]["sha256"]
             == activation.get("payload_manifest_digest"), "stage2_payload_manifest_digest_ne")
    cg_manifest = _parse_json(raw_by_relpath[receipt_rows["cg_mono_manifest"]["relpath"]],
                              "cg_mono_manifest")
    itp_manifest = _parse_json(raw_by_relpath[receipt_rows["native_itp_manifest"]["relpath"]],
                               "native_itp_manifest")
    canonical_domain = frozenset(m3_plan.CANONICAL_SEQUENCES)
    _require(frozenset(cg_manifest) == canonical_domain
             and frozenset(itp_manifest) == canonical_domain,
             "stage2_exact38_manifest_domain_ne")
    for identity in SMOKE_IDENTITIES:
        for role, manifest in (("cg_mono", cg_manifest), ("native_itp", itp_manifest)):
            row = stage2["identity_inputs"][identity][role]
            expected = manifest[identity]
            _require(expected.get("size") == row["size"] and expected.get("sha256") == row["sha256"],
                     "stage2_identity_manifest_ne:%s:%s" % (identity, role))
            _require(os.path.basename(expected.get("path", "")) == os.path.basename(row["path"]),
                     "stage2_identity_manifest_path_ne:%s:%s" % (identity, role))
    _validate_radii_closure(package, raw_by_relpath, activation)
    execution = package["execution_sources"]
    closure_raw = raw_by_relpath[execution["recursive_closure_manifest"]["relpath"]]
    primary_relpaths = {row["relpath"] for row in rows}
    recursive_rows = validate_recursive_closure_manifest(
        closure_raw, reader, observer, primary_relpaths)
    _validate_seed_bound_mdps(package, raw_by_relpath)
    closure = compile_runner_source_closure(package, recursive_rows)
    receipt = {"schema": "adapted-m3-smoke-source-package-physical-jit-receipt-v0.1",
               "status": SOURCE_PACKAGE_PHYSICAL_JIT_PASS,
               "package_digest": package["package_digest"],
               "seed_preregistration_digest": package["seed_preregistration_digest"],
               "runner_source_closure": closure,
               "primary_file_count": len(rows),
               "recursive_file_count": len(recursive_rows)}
    receipt["receipt_digest"] = _digest(receipt)
    return receipt


def verify_source_package_physical_jit(package):
    """Public physical boundary: reader and lstat observer are fixed, not caller supplied."""
    return _verify_source_package_physical_jit(package, _fixed_file_reader, _fixed_physical_observer)


def assert_source_package_bound(package):
    """Compatibility spelling: returns only after the fixed physical JIT receipt passes."""
    return verify_source_package_physical_jit(package)


def compile_runner_source_closure(package, recursive_rows):
    """Flatten all runtime source inputs into the public smoke runner's closure interface.

    GGG/DWW topology inputs stay in the runner's activation/auth boundary.  The two
    Stage-2 radii authorities are also runtime packing inputs, so the closure includes
    them alongside FF/includes/water, raw radii, renderer, the unique executable packing
    entry, recursive dependencies, and eight exact MDPs.
    """
    _require(validate_source_package_structure(package) == SOURCE_PACKAGE_FILLED,
             "compile_source_package_unbound")
    _require(isinstance(recursive_rows, list), "compile_recursive_rows_not_list")
    execution = package["execution_sources"]
    rows = [package["forcefield"][role] for role in _FORCEFIELD_ROLES]
    rows.append(package["radii_policy"]["raw_radii_asset"])
    rows.extend(package["stage2"]["receipts_and_manifests"][role]
                for role in ("m3_packing_resolver", "packing_coverage_receipt"))
    rows.extend((execution["wrapper_renderer"], execution["packing_entry"],
                 execution["recursive_closure_manifest"]))
    rows.extend(_mdp_rows(execution))
    rows.extend(recursive_rows)
    normalized = [dict(row) for row in rows]
    _require(len({row["relpath"] for row in normalized}) == len(normalized),
             "runner_source_closure_duplicate_relpath")
    _require(sum(row["role"] == "force_field" for row in normalized) == 1,
             "runner_source_closure_force_field_ne_one")
    _require(sum(row["role"] == "wrapper" for row in normalized) == 1,
             "runner_source_closure_wrapper_ne_one")
    _require(sum(row["role"] == "mdp" for row in normalized) == 8,
             "runner_source_closure_mdps_ne_eight")
    return {"schema": RUNNER_SOURCE_CLOSURE_SCHEMA, "files": normalized,
            "closure_digest": _digest(normalized)}


def runner_mdp_closure_for_identity(source_closure, identity):
    """Select two shared + three identity-specific MDPs for exactly one smoke bundle."""
    _require(identity in SMOKE_IDENTITIES, "runner_mdp_identity_not_frozen")
    _exact_keys(source_closure, ("schema", "files", "closure_digest"), "runner_source_closure")
    _require(source_closure["schema"] == RUNNER_SOURCE_CLOSURE_SCHEMA
             and source_closure["closure_digest"] == _digest(source_closure["files"]),
             "runner_source_closure_digest_ne")
    allowed = {"mdp/shared/%s.mdp" % role for role in _SHARED_MDP_ROLES}
    allowed.update("mdp/%s/%s.mdp" % (identity, role) for role in _DYNAMIC_MDP_ROLES)
    indexed = {row.get("relpath"): row for row in source_closure["files"]
               if row.get("role") == "mdp" and row.get("relpath") in allowed}
    _require(len(indexed) == 5 and frozenset(indexed) == frozenset(allowed),
             "runner_identity_mdp_closure_ne_five:%s" % identity)
    ordered_relpaths = tuple("mdp/shared/%s.mdp" % role for role in _SHARED_MDP_ROLES) + tuple(
        "mdp/%s/%s.mdp" % (identity, role) for role in _DYNAMIC_MDP_ROLES)
    return {relpath: indexed[relpath]["sha256"] for relpath in ordered_relpaths}


def runner_packing_seed_bindings(package, identity):
    """Return the only two packing seeds for one identity from the frozen package contract."""
    _require(identity in SMOKE_IDENTITIES, "runner_packing_identity_not_frozen")
    validate_source_package_structure(package)
    return {role: package["seed_materialization"]["packing_entry_seeds"][identity][role]
            for role in ("insert", "genion")}


# Import-time seed invariants are pure and cheap.  Physical source rehashing is
# intentionally performed only by build/validate_seed_preregistration.
_IMPORT_SEEDS = [derive_smoke_seed(SMOKE_SEED_ROOT_HEX, identity, role)
                 for identity in SMOKE_IDENTITIES for role in SMOKE_SEED_ROLES]
if len(_IMPORT_SEEDS) != 12 or len(set(_IMPORT_SEEDS)) != 12:
    raise SmokeSourcePackageError("smoke_seed_static_collision")
