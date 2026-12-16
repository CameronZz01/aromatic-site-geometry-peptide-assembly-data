"""WP2 adapted-M3 DEPLOYMENT GATE (CANDIDATE v0.1) -- P0-B Wave 0, module 5.

The node-binding gate every M3 execution AUTH must pass before a single command is dispatched: the node's
identity (hostname / boot_id / 3 GPU UUIDs), the 75-vCPU quota with the 3x ntomp16 = 48 lane plan, a data disk
distinct from the system disk, fresh production roots, no active opposite epoch, and the static 57/57 split
that B2 may use ONLY after M2 releases node A.

**Every cluster value is a final-bind slot.** `UNBOUND` is refused, not defaulted: an unbound node has
capacity 0 and cannot be scheduled. The gate also refuses every forbidden capability (MPS, dual-run-per-GPU,
run migration, generic scheduler, auto-retry, seed change, distributed locks). It performs no I/O and
dispatches nothing.
"""
from __future__ import annotations

import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import wp2_m3_execution_contract_v0_1 as contract   # noqa: E402

GATE_SCHEMA = "adapted-m3-deployment-gate-v0.1"
STATE_READY = "NODE_BINDING_READY"
STATE_UNBOUND = "NODE_UNBOUND_CAPACITY_ZERO"
_BINDING_KEYS = frozenset({"hostname", "boot_id", "gpu_uuids", "vcpu_quota", "data_disk_st_dev",
                           "system_disk_st_dev", "roots_fresh", "active_opposite_epoch"})


class DeploymentGateError(Exception):
    """Fail-closed refusal in the deployment gate."""


def _require(cond, err):
    if not cond:
        raise DeploymentGateError(err)


def _is_int(x):
    return type(x) is int


def _delegate(fn, *a, **k):
    try:
        return fn(*a, **k)
    except contract.ExecutionContractError as exc:
        raise DeploymentGateError(str(exc)) from exc


def node_capacity(binding):
    """Capacity in lanes. An unbound / incomplete node is capacity 0 -- never 'assume it is fine'."""
    if not isinstance(binding, dict) or frozenset(binding) != _BINDING_KEYS:
        return 0
    if binding.get("hostname") in (None, "", contract.UNBOUND):
        return 0
    if binding.get("boot_id") in (None, "", contract.UNBOUND):
        return 0
    uuids = binding.get("gpu_uuids")
    if not isinstance(uuids, list) or len(uuids) != contract.GPUS_PER_NODE:
        return 0
    if any((u in (None, "", contract.UNBOUND)) for u in uuids) or len(set(uuids)) != len(uuids):
        return 0
    return contract.LANES_PER_NODE


def validate_node_binding(binding, declared_capabilities=()):
    """A node may host runs only when every final-bind slot is real and every guard holds."""
    _require(isinstance(binding, dict) and frozenset(binding) == _BINDING_KEYS, "node_binding_keys_ne")
    _delegate(contract.assert_no_forbidden_capability, declared_capabilities)
    _require(node_capacity(binding) == contract.LANES_PER_NODE, "node_unbound_capacity_zero")
    _require(_is_int(binding["vcpu_quota"]) and binding["vcpu_quota"] == contract.VCPU_QUOTA,
             "vcpu_quota_ne_contract")
    _require(_is_int(binding["data_disk_st_dev"]) and _is_int(binding["system_disk_st_dev"]),
             "st_dev_not_int")
    _require(binding["data_disk_st_dev"] != binding["system_disk_st_dev"],
             "data_disk_same_as_system_disk")
    _require(binding["roots_fresh"] is True, "production_roots_not_fresh")
    _require(binding["active_opposite_epoch"] is False, "active_opposite_epoch_present")
    return {"hostname": binding["hostname"], "capacity_lanes": contract.LANES_PER_NODE,
            "vcpu_used": contract.VCPU_PER_NODE_USED, "vcpu_quota": contract.VCPU_QUOTA}


def validate_arm_deployment(arm, node_bindings, *, m2_released=False, declared_capabilities=()):
    """B1 = 3 lanes on ONE node (114 runs, 38/lane). B2 = the static 57/57 two-node plan, permitted ONLY
    after M2 has released node A; otherwise B2 must fall back to the single-node 3-lane manifest (which is a
    NEW manifest + capacity re-check, never a hot add or a live migration)."""
    _require(arm in ("B1", "B2"), "arm_invalid:%r" % (arm,))
    _require(isinstance(node_bindings, list) and node_bindings, "node_bindings_empty")
    _delegate(contract.assert_no_forbidden_capability, declared_capabilities)
    summaries = [validate_node_binding(b, declared_capabilities) for b in node_bindings]
    hosts = [s["hostname"] for s in summaries]
    _require(len(set(hosts)) == len(hosts), "duplicate_node_binding")
    runs = len(_delegate(contract.enumerate_arm, arm))

    if arm == "B1":
        _require(len(summaries) == 1, "b1_must_be_single_node")
        plan = {"nodes": 1, "lanes": contract.LANES_PER_NODE, "runs": runs,
                "runs_per_lane": runs // contract.LANES_PER_NODE, "split": None}
    else:
        if m2_released:
            _require(len(summaries) == 2, "b2_static_split_requires_two_nodes")
            _require(sum(contract.B2_STATIC_SPLIT) == runs, "b2_split_ne_runs")
            plan = {"nodes": 2, "lanes": 2 * contract.LANES_PER_NODE, "runs": runs,
                    "runs_per_lane": None, "split": list(contract.B2_STATIC_SPLIT)}
        else:
            _require(len(summaries) == 1, "b2_single_node_fallback_requires_one_node")
            plan = {"nodes": 1, "lanes": contract.LANES_PER_NODE, "runs": runs,
                    "runs_per_lane": runs // contract.LANES_PER_NODE, "split": None,
                    "note": "m2_not_released_new_manifest_required_no_hot_add_no_migration"}
    _require(runs // max(plan["nodes"], 1) > 0, "empty_node_allocation")
    receipt = {"schema": GATE_SCHEMA, "state": STATE_READY, "arm": arm, "plan": plan,
               "nodes": summaries, "m2_released": bool(m2_released),
               "forbidden": list(contract.FORBIDDEN_CAPABILITIES)}
    receipt["gate_digest"] = contract.digest(receipt)
    return receipt


def unbound_gate_receipt(reason="node_binding_not_yet_captured"):
    """The honest pre-binding state: capacity 0 until the on-site read-only capture supplies real values."""
    body = {"schema": GATE_SCHEMA, "state": STATE_UNBOUND, "capacity_lanes": 0, "reason": reason,
            "forbidden": list(contract.FORBIDDEN_CAPABILITIES)}
    body["gate_digest"] = contract.digest(body)
    return body
