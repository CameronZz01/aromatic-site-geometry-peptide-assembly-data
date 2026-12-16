"""Pure contract validator for the WP2-B2 v0.10 reference package.

This module performs no I/O and grants no authority.  It validates the canonical
post-construction package shape that a separately HOLD/AUTH-governed, fresh GGG+KWW
technical construction may eventually emit.  In particular, it never accepts a
caller-asserted raw-asset digest as the package anchor: ``derive_manifest_anchor``
hashes canonical manifest bytes itself and returns the manifest-file SHA together
with the independently checked payload digest.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import PurePosixPath
from types import MappingProxyType

__all__ = [
    "ReferenceContractError",
    "CONTROL_STATE",
    "SCHEMA",
    "IDENTITIES",
    "STAGES",
    "FILE_ROLES",
    "EXPECTED_FIXED_SOURCE_ASSETS",
    "canonical_bytes",
    "derive_technical_seed",
    "payload_digest",
    "run_manifest_digest",
    "manifest_self_digest",
    "validate_terminal_exclusivity",
    "validate_package_manifest",
    "derive_manifest_anchor",
]


class ReferenceContractError(ValueError):
    """Fail-closed contract violation."""


SCHEMA = "wp2-b2-v0.10-reference-package-manifest-v0.1"
IDENTITIES = ("GGG", "KWW")
RUN_IDS = ("GGG_reference_v0_10", "KWW_reference_v0_10")
STAGES = ("monomer_em", "full_em", "nvt", "npt")
FILE_ROLES = ("edr", "tpr", "gro", "log", "transcript")
FILE_SUFFIX = {"edr": ".edr", "tpr": ".tpr", "gro": ".gro", "log": ".log",
               "transcript": ".txt"}
EXCLUDED_LAMBDA_TERMS = ("Lamb-Solute", "Lamb-Solvent")
# Historical v0.1-runner compatibility only.  That frozen runner predates the
# identity-specific physical census and expects the larger KWW-shaped roster.
# New construction/evidence code must use ``MENU_COUNTS_BY_IDENTITY``.
MENU_COUNTS = {"nvt": (36, 34), "npt": (43, 41)}
# Counts are bound to real Martini-2.1 EDR XDR headers.  GGG has neither of the
# two topology-dependent terms present for KWW; each full menu additionally
# contains exactly the two lambda terms removed by the reference projection.
MENU_COUNTS_BY_IDENTITY = {
    "GGG": {"nvt": (34, 32), "npt": (41, 39)},
    "KWW": {"nvt": (36, 34), "npt": (43, 41)},
}
KWW_REFERENCE_EXTRA_TERMS = ("Improper Dih.", "Constr. rmsd")

CONSTRUCTION_ROOT = "<node>/wp2_b2_reference_construction_v0.1"
STAGING_ROOT = "<node>/.wp2_b2_reference_construction_v0.1.preparing"
TECHNICAL_SEED_DOMAIN = "wp2-b2-v0.10-reference-construction-technical-only-v0.1"
PRODUCTION_SEED_DOMAIN = "wp2-b2-v0.10-production"
FRESH_ORIGIN = "GENERATED_FRESH_IN_REFERENCE_CONSTRUCTION"
FORBIDDEN_V0_9_PATH_TOKEN = "wp2_b2_preparation_v0.9"

# This describes only the state of this module/specification.  It is deliberately
# not a HOLD object and cannot become one through a public function in this module.
CONTROL_STATE = MappingProxyType({
    "hold_state": "NOT_MINTED",
    "authorization_state": "NOT_AUTHORIZED",
    "execution_allowed": False,
    "gromacs_allowed": False,
    "science_read_allowed": False,
    "production_eligible": False,
    "task_eligible": 0,
})

# Exact source bytes available at specification time.  A future construction HOLD
# must additionally bind the dynamic toolchain/closure records listed below.
EXPECTED_FIXED_SOURCE_ASSETS = (
    ("ff_main_martini_v2_1", "peptide_martini/scripts/martini_v2.1.itp", 50393,
     "b3528ace6f92ad619d7dae5c11990a88a449c3a39b75649c415c1f69821952c7"),
    ("gate_v0_6", "peptide_martini/analysis/morphology/wp2/"
     "wp2_b2_measured_domain_gate.py", 27630,
     "9f40c8d2cb6dbea9117aab89e3b99ee780f50bc050d29a75a878645baddff172"),
    ("mdp_full_em", "peptide_martini/analysis/morphology/wp2/production_templates/"
     "em_lincs6_iter1_qualification_v0.4.mdp", 1396,
     "55bbbf38cc6e5232aa6a685270cf400a883b0fa7b5d93615a89c9aa0d8c677fb"),
    ("mdp_monomer_em", "peptide_martini/analysis/morphology/wp2/production_templates/"
     "monomer_condition_em_lincs6_iter1_v0.5.mdp", 775,
     "f3d8b1388096d32052bf54064b9f86eb69a926cdc6367d272b73b24e44244a06"),
    ("mdp_npt", "peptide_martini/analysis/morphology/wp2/production_templates/"
     "npt_posres.mdp", 1298,
     "a1dc55b82fff554756996dca549e6e0dac9bd8010356a5c562010eb95dfaa36a"),
    ("mdp_nvt_template", "peptide_martini/analysis/morphology/wp2/production_templates/"
     "nvt_posres.mdp.in", 1244,
     "b038faa5a52e5ae3e229f7df9dbf0b1525a282cac3416fdae449704ee1c8a57b"),
)
DYNAMIC_SOURCE_ROLES = (
    "ff_closure_manifest",
    "gmx_binary",
    "gmx_build_info_transcript",
    "gmx_version_transcript",
    "reference_parser_snapshot",
    "reference_runner_snapshot",
)


def canonical_bytes(value):
    """Return the one admitted UTF-8 JSON representation (no trailing newline)."""
    try:
        return json.dumps(value, sort_keys=True, separators=(",", ":"),
                          ensure_ascii=False, allow_nan=False).encode("utf-8")
    except (TypeError, ValueError) as exc:
        raise ReferenceContractError(f"not_canonical_json_domain:{exc}") from exc


def _sha_bytes(value):
    return hashlib.sha256(value).hexdigest()


def _is_sha(value):
    return (isinstance(value, str) and len(value) == 64
            and all(c in "0123456789abcdef" for c in value))


def _require_sha(value, where):
    if not _is_sha(value):
        raise ReferenceContractError(f"{where}_not_lowercase_sha256:{value!r}")
    return value


def _exact_keys(value, expected, where):
    if not isinstance(value, dict):
        raise ReferenceContractError(f"{where}_not_object:{type(value).__name__}")
    got, exp = set(value), set(expected)
    if got != exp:
        raise ReferenceContractError(
            f"{where}_schema_ne:missing={sorted(exp - got)}:extra={sorted(got - exp)}")


def _strict_bool(value, where):
    if type(value) is not bool:
        raise ReferenceContractError(f"{where}_not_strict_bool:{value!r}")
    return value


def _strict_positive_int(value, where):
    if type(value) is not int or value <= 0:
        raise ReferenceContractError(f"{where}_not_positive_int:{value!r}")
    return value


def _safe_relpath(value, where):
    if not isinstance(value, str) or not value or "\\" in value or "\x00" in value:
        raise ReferenceContractError(f"{where}_invalid_relative_path:{value!r}")
    path = PurePosixPath(value)
    if path.is_absolute() or any(part in ("", ".", "..") for part in path.parts):
        raise ReferenceContractError(f"{where}_unsafe_relative_path:{value!r}")
    if FORBIDDEN_V0_9_PATH_TOKEN in value:
        raise ReferenceContractError(f"{where}_v0_9_simulation_product_forbidden:{value}")
    return value


def _validate_file_record(record, *, where, expected_role=None, generated=False):
    keys = ("role", "path", "size", "sha256") + (("origin",) if generated else ())
    _exact_keys(record, keys, where)
    role = record["role"]
    if not isinstance(role, str) or not role:
        raise ReferenceContractError(f"{where}_empty_role")
    if expected_role is not None and role != expected_role:
        raise ReferenceContractError(f"{where}_role_ne:{role}!={expected_role}")
    _safe_relpath(record["path"], f"{where}_path")
    _strict_positive_int(record["size"], f"{where}_size")
    _require_sha(record["sha256"], f"{where}_sha256")
    if generated and record["origin"] != FRESH_ORIGIN:
        raise ReferenceContractError(f"{where}_not_fresh_origin:{record['origin']!r}")
    return record


def derive_technical_seed(root_hex, run_id):
    """Domain-separated deterministic technical seed; unrelated to production seed roots."""
    _require_sha(root_hex, "technical_seed_root_hex")
    if run_id not in RUN_IDS:
        raise ReferenceContractError(f"technical_seed_unknown_run_id:{run_id!r}")
    material = (TECHNICAL_SEED_DOMAIN + "\x00" + root_hex + "\x00" + run_id).encode("ascii")
    digest = hashlib.sha256(material).digest()
    seed = 1 + int.from_bytes(digest[:8], "big") % (2**31 - 1)
    return seed, digest.hex()


def payload_digest(payload):
    return _sha_bytes(canonical_bytes(payload))


def run_manifest_digest(run):
    if not isinstance(run, dict) or "run_manifest_digest" not in run:
        raise ReferenceContractError("run_manifest_digest_field_missing")
    projected = dict(run)
    projected.pop("run_manifest_digest")
    return _sha_bytes(canonical_bytes(projected))


def manifest_self_digest(manifest):
    if not isinstance(manifest, dict) or "manifest_self_digest" not in manifest:
        raise ReferenceContractError("manifest_self_digest_field_missing")
    projected = dict(manifest)
    projected.pop("manifest_self_digest")
    return _sha_bytes(canonical_bytes(projected))


def _validate_source_bindings(records):
    if not isinstance(records, list):
        raise ReferenceContractError("source_bindings_not_list")
    expected_roles = tuple(sorted(
        [row[0] for row in EXPECTED_FIXED_SOURCE_ASSETS] + list(DYNAMIC_SOURCE_ROLES)))
    roles = tuple(record.get("role") if isinstance(record, dict) else None for record in records)
    if roles != expected_roles:
        raise ReferenceContractError(f"source_binding_roles_or_order_ne:{roles}!={expected_roles}")
    fixed = {row[0]: row for row in EXPECTED_FIXED_SOURCE_ASSETS}
    seen_paths = set()
    for i, record in enumerate(records):
        role = roles[i]
        _validate_file_record(record, where=f"source_binding[{i}]", expected_role=role)
        if record["path"] in seen_paths:
            raise ReferenceContractError(f"source_binding_duplicate_path:{record['path']}")
        seen_paths.add(record["path"])
        if role in fixed:
            _, path, size, sha = fixed[role]
            expected = {"role": role, "path": path, "size": size, "sha256": sha}
            if record != expected:
                raise ReferenceContractError(f"fixed_source_binding_ne:{role}")


def _validate_contract(contract):
    _exact_keys(contract, ("lifecycle", "resource_preflight", "reuse_policy", "seed_contract"),
                "contract")
    lifecycle = contract["lifecycle"]
    _exact_keys(lifecycle, ("construction_root", "fresh_run_required", "production_eligible",
                            "purpose", "reference_sequences", "root_must_not_exist_before_execution",
                            "staging_root", "task_eligible"), "lifecycle")
    expected_lifecycle = {
        "construction_root": CONSTRUCTION_ROOT,
        "staging_root": STAGING_ROOT,
        "root_must_not_exist_before_execution": True,
        "fresh_run_required": True,
        "purpose": "TECHNICAL_REFERENCE_ONLY",
        "reference_sequences": list(IDENTITIES),
        "production_eligible": False,
        "task_eligible": 0,
    }
    if lifecycle != expected_lifecycle:
        raise ReferenceContractError("reference_lifecycle_not_exact")

    reuse = contract["reuse_policy"]
    _exact_keys(reuse, ("input_simulation_products", "simulation_product_reuse_allowed",
                        "v0_9_products_forbidden"), "reuse_policy")
    if reuse != {"input_simulation_products": [], "simulation_product_reuse_allowed": False,
                  "v0_9_products_forbidden": True}:
        raise ReferenceContractError("reuse_policy_not_fresh_fail_closed")

    resource = contract["resource_preflight"]
    _exact_keys(resource, ("authorization_effect", "expected_gpu_count", "expected_gpu_model",
                           "expected_vcpu_quota", "must_reobserve_at_launch", "semantic"),
                "resource_preflight")
    expected_resource = {
        "semantic": "RUNTIME_OBSERVATION_ONLY",
        "must_reobserve_at_launch": True,
        "expected_vcpu_quota": 100,
        "expected_gpu_count": 4,
        "expected_gpu_model": "NVIDIA GeForce RTX 5090",
        "authorization_effect": "NONE",
    }
    if resource != expected_resource:
        raise ReferenceContractError("resource_observation_must_not_authorize_or_drift")

    seed = contract["seed_contract"]
    _exact_keys(seed, ("production_domain", "root_digest", "root_hex", "root_kind",
                       "technical_domain"), "seed_contract")
    if seed["technical_domain"] != TECHNICAL_SEED_DOMAIN:
        raise ReferenceContractError("technical_seed_domain_ne")
    if seed["production_domain"] != PRODUCTION_SEED_DOMAIN:
        raise ReferenceContractError("production_seed_domain_ne")
    if seed["technical_domain"] == seed["production_domain"]:
        raise ReferenceContractError("technical_and_production_seed_domains_equal")
    _require_sha(seed["root_hex"], "seed_root_hex")
    _require_sha(seed["root_digest"], "seed_root_digest")
    if seed["root_digest"] != _sha_bytes(bytes.fromhex(seed["root_hex"])):
        raise ReferenceContractError("seed_root_digest_ne_root_bytes")
    if seed["root_kind"] != "FRESH_REFERENCE_ONLY_NOT_PRODUCTION_ROOT":
        raise ReferenceContractError("seed_root_not_independent_technical_root")
    return seed


def _validate_menu(identity, stage, menu):
    _exact_keys(menu, ("energy_label", "excluded", "full", "pressure_label", "selected",
                       "temperature_label"), f"{stage}_menu")
    full, selected = menu["full"], menu["selected"]
    if not isinstance(full, list) or not isinstance(selected, list):
        raise ReferenceContractError(f"{stage}_menu_not_lists")
    if any(not isinstance(label, str) or not label for label in full + selected):
        raise ReferenceContractError(f"{stage}_menu_bad_label")
    if len(full) != len(set(full)) or len(selected) != len(set(selected)):
        raise ReferenceContractError(f"{stage}_menu_duplicate_label")
    n_full, n_selected = MENU_COUNTS_BY_IDENTITY[identity][stage]
    if len(full) != n_full or len(selected) != n_selected:
        raise ReferenceContractError(
            f"{stage}_menu_count_ne:{len(full)}/{len(selected)}!={n_full}/{n_selected}")
    if menu["excluded"] != list(EXCLUDED_LAMBDA_TERMS):
        raise ReferenceContractError(f"{stage}_excluded_terms_not_exact")
    if any(full.count(term) != 1 for term in EXCLUDED_LAMBDA_TERMS):
        raise ReferenceContractError(f"{stage}_excluded_terms_not_once_in_full")
    derived = [label for label in full if label not in EXCLUDED_LAMBDA_TERMS]
    if selected != derived:
        raise ReferenceContractError(f"{stage}_selected_not_full_minus_exact_lambda_pair")
    labels = [menu["energy_label"], menu["temperature_label"]]
    if stage == "npt":
        labels.append(menu["pressure_label"])
    elif menu["pressure_label"] is not None:
        raise ReferenceContractError("nvt_pressure_label_must_be_null")
    if any(label not in selected for label in labels) or len(labels) != len(set(labels)):
        raise ReferenceContractError(f"{stage}_crossbind_labels_invalid")
    return menu


def _validate_stage(identity, run_id, stage_manifest):
    _exact_keys(stage_manifest, ("edr_menu", "files", "stage"), f"{run_id}_stage")
    stage = stage_manifest["stage"]
    if stage not in STAGES:
        raise ReferenceContractError(f"{run_id}_unknown_stage:{stage!r}")
    files = stage_manifest["files"]
    if not isinstance(files, list) or len(files) != len(FILE_ROLES):
        raise ReferenceContractError(f"{run_id}_{stage}_file_count")
    if tuple(record.get("role") if isinstance(record, dict) else None for record in files) != FILE_ROLES:
        raise ReferenceContractError(f"{run_id}_{stage}_file_roles_or_order")
    expected_prefix = f"runs/{run_id}/{stage}/"
    for i, (role, record) in enumerate(zip(FILE_ROLES, files)):
        _validate_file_record(record, where=f"{run_id}_{stage}_file[{i}]",
                              expected_role=role, generated=True)
        expected_path = expected_prefix + role + FILE_SUFFIX[role]
        if record["path"] != expected_path:
            raise ReferenceContractError(
                f"{run_id}_{stage}_{role}_path_ne:{record['path']}!={expected_path}")
    if stage in MENU_COUNTS_BY_IDENTITY[identity]:
        return _validate_menu(identity, stage, stage_manifest["edr_menu"])
    if stage_manifest["edr_menu"] is not None:
        raise ReferenceContractError(f"{run_id}_{stage}_em_menu_must_be_null")
    return None


def _validate_run(run, expected_identity, seed_contract):
    _exact_keys(run, ("identity", "n_atoms", "order_digest", "production_eligible", "run_id",
                      "run_manifest_digest", "stages", "technical_role", "technical_seed",
                      "technical_seed_derivation_digest"), f"run_{expected_identity}")
    run_id = RUN_IDS[IDENTITIES.index(expected_identity)]
    if run["identity"] != expected_identity or run["run_id"] != run_id:
        raise ReferenceContractError(f"run_identity_or_id_ne:{expected_identity}")
    if run["technical_role"] != "REFERENCE_ONLY" or run["production_eligible"] is not False:
        raise ReferenceContractError(f"run_not_technical_nonproduction:{run_id}")
    _strict_positive_int(run["n_atoms"], f"{run_id}_n_atoms")
    _require_sha(run["order_digest"], f"{run_id}_order_digest")
    expected_seed, expected_derivation = derive_technical_seed(seed_contract["root_hex"], run_id)
    if run["technical_seed"] != expected_seed:
        raise ReferenceContractError(f"{run_id}_technical_seed_ne_derivation")
    if run["technical_seed_derivation_digest"] != expected_derivation:
        raise ReferenceContractError(f"{run_id}_seed_derivation_digest_ne")
    stages = run["stages"]
    if not isinstance(stages, list) or tuple(
            stage.get("stage") if isinstance(stage, dict) else None for stage in stages) != STAGES:
        raise ReferenceContractError(f"{run_id}_stage_roster_or_order_ne")
    menus = {}
    paths = set()
    for stage_manifest in stages:
        menu = _validate_stage(expected_identity, run_id, stage_manifest)
        if menu is not None:
            menus[stage_manifest["stage"]] = menu
        for record in stage_manifest["files"]:
            if record["path"] in paths:
                raise ReferenceContractError(f"{run_id}_duplicate_asset_path:{record['path']}")
            paths.add(record["path"])
    _require_sha(run["run_manifest_digest"], f"{run_id}_run_manifest_digest")
    if run["run_manifest_digest"] != run_manifest_digest(run):
        raise ReferenceContractError(f"{run_id}_run_manifest_digest_ne")
    return menus


def validate_terminal_exclusivity(terminal):
    _exact_keys(terminal, ("failure_record_present", "outcome", "pass_record_present"),
                "terminal")
    passed = _strict_bool(terminal["pass_record_present"], "pass_record_present")
    failed = _strict_bool(terminal["failure_record_present"], "failure_record_present")
    if passed == failed:
        raise ReferenceContractError("terminal_requires_exactly_one_of_pass_or_failure")
    expected = "PASS" if passed else "FAIL"
    if terminal["outcome"] != expected:
        raise ReferenceContractError(f"terminal_outcome_ne_presence:{terminal['outcome']}!={expected}")
    return expected


def validate_package_manifest(manifest):
    """Validate a decoded package manifest.  A FAIL lifecycle is never anchorable."""
    _exact_keys(manifest, ("manifest_self_digest", "payload", "payload_digest", "schema",
                           "terminal"), "manifest")
    if manifest["schema"] != SCHEMA:
        raise ReferenceContractError(f"manifest_schema_ne:{manifest['schema']!r}")
    if validate_terminal_exclusivity(manifest["terminal"]) != "PASS":
        raise ReferenceContractError("failed_lifecycle_has_no_anchorable_package")
    payload = manifest["payload"]
    _exact_keys(payload, ("contract", "runs", "source_bindings"), "payload")
    seed_contract = _validate_contract(payload["contract"])
    _validate_source_bindings(payload["source_bindings"])
    runs = payload["runs"]
    if not isinstance(runs, list) or len(runs) != 2:
        raise ReferenceContractError("package_requires_exactly_two_reference_runs")
    menus = []
    for run, identity in zip(runs, IDENTITIES):
        menus.append(_validate_run(run, identity, seed_contract))
    if runs[0]["n_atoms"] == runs[1]["n_atoms"]:
        raise ReferenceContractError("reference_identities_must_have_different_n_atoms")
    if runs[0]["order_digest"] == runs[1]["order_digest"]:
        raise ReferenceContractError("reference_identities_must_have_different_order_digest")
    if runs[0]["technical_seed"] == runs[1]["technical_seed"]:
        raise ReferenceContractError("reference_identities_must_have_different_technical_seed")
    for stage in MENU_COUNTS_BY_IDENTITY["GGG"]:
        for field in ("excluded", "energy_label", "temperature_label", "pressure_label"):
            if menus[0][stage][field] != menus[1][stage][field]:
                raise ReferenceContractError(f"reference_roster_or_labels_ne:{stage}:{field}")
        for field in ("full", "selected"):
            ggg, kww = menus[0][stage][field], menus[1][stage][field]
            if (any(ggg.count(term) != 0 for term in KWW_REFERENCE_EXTRA_TERMS)
                    or any(kww.count(term) != 1 for term in KWW_REFERENCE_EXTRA_TERMS)):
                raise ReferenceContractError(
                    f"reference_kww_extra_terms_ne_exact:{stage}:{field}")
            if [term for term in kww if term not in KWW_REFERENCE_EXTRA_TERMS] != ggg:
                raise ReferenceContractError(
                    f"reference_kww_roster_ne_ggg_plus_exact_extras:{stage}:{field}")
    _require_sha(manifest["payload_digest"], "payload_digest")
    if manifest["payload_digest"] != payload_digest(payload):
        raise ReferenceContractError("payload_digest_ne_payload")
    _require_sha(manifest["manifest_self_digest"], "manifest_self_digest")
    if manifest["manifest_self_digest"] != manifest_self_digest(manifest):
        raise ReferenceContractError("manifest_self_digest_ne_manifest")
    return {"ok": True, "payload_digest": manifest["payload_digest"]}


def _no_duplicate_object(pairs):
    result = {}
    for key, value in pairs:
        if key in result:
            raise ReferenceContractError(f"duplicate_json_key:{key}")
        result[key] = value
    return result


def derive_manifest_anchor(manifest_bytes):
    """Validate exact canonical bytes and derive the only admitted outer anchor.

    No observed/raw SHA argument exists.  The package-manifest file SHA is computed
    directly from the supplied bytes; each inner asset SHA is independently validated
    as manifest evidence, and the manifest payload digest is recomputed.
    """
    if not isinstance(manifest_bytes, bytes):
        raise ReferenceContractError("manifest_bytes_must_be_bytes")
    try:
        manifest = json.loads(
            manifest_bytes.decode("utf-8"), object_pairs_hook=_no_duplicate_object,
            parse_constant=lambda value: (_ for _ in ()).throw(
                ReferenceContractError(f"nonfinite_json_constant:{value}")))
    except ReferenceContractError:
        raise
    except (UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ReferenceContractError(f"manifest_bytes_not_json:{exc}") from exc
    if canonical_bytes(manifest) != manifest_bytes:
        raise ReferenceContractError("manifest_file_not_exact_canonical_bytes")
    validated = validate_package_manifest(manifest)
    return {
        "package_manifest_file_sha256": _sha_bytes(manifest_bytes),
        "payload_digest": validated["payload_digest"],
    }
