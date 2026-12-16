"""WP2 adapted-M3 TYPED EXECUTION BUNDLE (CANDIDATE v0.1) -- P0-B Wave 0, module 2.

One run's complete, typed, self-describing execution unit: identity (`<SEQ>_<sN>`), the FINITE ordered stage
list from the execution contract, per-stage argv/env/cwd/expected outputs, the MDP + include closure, and the
resource slot. Validation is exact-key and typed; anything the contract forbids (argv tokens, env keys,
capabilities, dual-run-per-GPU, off-contract stage order) STOPs.

**Cluster bindings are UNBOUND by construction.** The MDP/include closure and the TPR/topology artefacts carry
`final-bind slots`: an entry may declare `UNBOUND` while the bundle is being designed, and the bundle is then
stamped `CLUSTER_BINDINGS_UNBOUND` and is NOT executable. `assert_executable()` refuses any bundle that still
has an unbound slot, so the real SHAs can only be injected once the cluster assets exist. Executes nothing.
"""
from __future__ import annotations

import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import wp2_m3_execution_contract_v0_1 as contract   # noqa: E402

BUNDLE_SCHEMA = "adapted-m3-execution-bundle-v0.1"
STATE_UNBOUND = "CLUSTER_BINDINGS_UNBOUND"
STATE_BOUND = "CLUSTER_BINDINGS_BOUND"
_STAGE_KEYS = frozenset({"name", "argv", "env", "cwd", "expected_outputs"})
_BUNDLE_KEYS = frozenset({"schema", "kind", "sequence", "replicate", "run_id", "arm", "stages",
                          "mdp_closure", "resource_slot", "declared_capabilities"})


class ExecutionBundleError(Exception):
    """Fail-closed refusal in the typed execution bundle."""


def _require(cond, err):
    if not cond:
        raise ExecutionBundleError(err)


def _delegate(fn, *a, **k):
    try:
        return fn(*a, **k)
    except contract.ExecutionContractError as exc:
        raise ExecutionBundleError(str(exc)) from exc


def _is_relpath(p):
    return (isinstance(p, str) and p and not p.startswith("/") and "\\" not in p
            and ".." not in p.split("/") and "." not in p.split("/") and "//" not in p)


def build_stage(name, argv, env, cwd, expected_outputs):
    """A typed stage. argv/env are contract-clean; expected outputs are ROOT-RELATIVE, sorted and unique."""
    _require(isinstance(name, str) and name, "stage_name_invalid")
    _delegate(contract.assert_argv_clean, argv)
    _delegate(contract.assert_env_clean, env)
    _require(isinstance(cwd, str) and cwd, "stage_cwd_invalid")
    _require(isinstance(expected_outputs, list) and expected_outputs, "expected_outputs_empty")
    for rel in expected_outputs:
        _require(_is_relpath(rel), "expected_output_not_root_relative:%r" % (rel,))
    _require(expected_outputs == sorted(expected_outputs), "expected_outputs_not_sorted")
    _require(len(set(expected_outputs)) == len(expected_outputs), "expected_outputs_duplicate")
    return {"name": name, "argv": list(argv), "env": dict(env), "cwd": cwd,
            "expected_outputs": list(expected_outputs)}


def build_bundle(*, kind, sequence, replicate, stages, mdp_closure, resource_slot,
                 declared_capabilities=()):
    """Assemble + validate one run's bundle. The stage NAMES must equal the contract list for `kind`,
    in exactly that order (no insertion, no reordering, no branching)."""
    if kind == "smoke":
        _require(replicate == contract.SMOKE_REPLICATE,
                 "smoke_bundle_must_use_smoke_replicate:%r" % (replicate,))
        ident = _delegate(contract.smoke_identity, sequence)
        rid = ident["run_id"]
    else:
        _require(replicate != contract.SMOKE_REPLICATE, "formal_bundle_must_not_use_smoke_replicate")
        rid = _delegate(contract.run_id, sequence, replicate)
    expected_names = list(_delegate(contract.stages_for, kind))
    _require(isinstance(stages, list) and [s.get("name") for s in stages] == expected_names,
             "stage_order_ne_contract:%s" % kind)
    for s in stages:
        _require(isinstance(s, dict) and frozenset(s) == _STAGE_KEYS, "stage_keys_ne")
        _delegate(contract.assert_argv_clean, s["argv"])
        _delegate(contract.assert_env_clean, s["env"])
    _delegate(contract.assert_no_forbidden_capability, declared_capabilities)
    _delegate(contract.validate_resource_slot, resource_slot)
    _require(isinstance(mdp_closure, dict) and mdp_closure, "mdp_closure_empty")
    for rel, sha in sorted(mdp_closure.items()):
        _require(_is_relpath(rel), "mdp_closure_relpath_invalid:%r" % (rel,))
        _require(isinstance(sha, str) and (sha == contract.UNBOUND or
                                           (len(sha) == 64 and all(c in "0123456789abcdef" for c in sha))),
                 "mdp_closure_sha_invalid:%s" % rel)
    bundle = {"schema": BUNDLE_SCHEMA, "kind": kind, "sequence": sequence, "replicate": replicate,
              "run_id": rid, "arm": _delegate(contract.arm_of, replicate), "stages": stages,
              "mdp_closure": dict(mdp_closure), "resource_slot": dict(resource_slot),
              "declared_capabilities": sorted(declared_capabilities)}
    _require(frozenset(bundle) == _BUNDLE_KEYS, "bundle_keys_ne")
    return bundle


def unbound_slots(bundle):
    """Every final-bind slot still awaiting a real cluster value."""
    return sorted(rel for rel, sha in bundle["mdp_closure"].items() if sha == contract.UNBOUND)


def binding_state(bundle):
    return STATE_UNBOUND if unbound_slots(bundle) else STATE_BOUND


def bind_closure(bundle, resolved):
    """Inject the REAL closure SHAs into the final-bind slots. Only unbound slots may be filled, only with a
    64-hex sha, and only for a relpath the bundle already declares -- no new entries, no re-binding."""
    _require(isinstance(resolved, dict) and resolved, "resolved_empty")
    out = dict(bundle["mdp_closure"])
    for rel, sha in sorted(resolved.items()):
        _require(rel in out, "bind_unknown_relpath:%s" % rel)
        _require(out[rel] == contract.UNBOUND, "bind_rebinds_bound_slot:%s" % rel)
        _require(isinstance(sha, str) and len(sha) == 64 and all(c in "0123456789abcdef" for c in sha),
                 "bind_sha_invalid:%s" % rel)
        out[rel] = sha
    bound = dict(bundle, mdp_closure=out)
    return bound


def assert_executable(bundle):
    """A bundle may only be executed once EVERY final-bind slot carries a real cluster value."""
    missing = unbound_slots(bundle)
    _require(not missing, "bundle_not_executable_unbound_slots:%s" % ",".join(missing))
    _delegate(contract.validate_resource_slot, bundle["resource_slot"])
    return True


def bundle_receipt(bundle):
    body = {"schema": BUNDLE_SCHEMA, "run_id": bundle["run_id"], "arm": bundle["arm"], "kind": bundle["kind"],
            "stage_names": [s["name"] for s in bundle["stages"]],
            "binding_state": binding_state(bundle), "unbound_slots": unbound_slots(bundle),
            "resource_slot": bundle["resource_slot"],
            "contract_digest": contract.contract_receipt()["contract_digest"],
            "bundle_digest": contract.digest(bundle)}
    body["receipt_digest"] = contract.digest(body)
    return body
