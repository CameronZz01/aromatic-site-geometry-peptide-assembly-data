"""Run identities, preparation stages and resources of the 228 runs."""
from __future__ import annotations

import hashlib
import json
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import wp2_m3_exact38_registry_v0_2 as registry_mod

CONTRACT_SCHEMA = "adapted-m3-execution-contract-v0.1"
STATUS = "WAVE0_MECHANICS_CANDIDATE / CLUSTER_BINDINGS_UNBOUND / NO_EXECUTION"
UNBOUND = "UNBOUND"

SEQUENCES = tuple(sorted(registry_mod.CANONICAL_SEQUENCES))
REPLICATES = ("s1", "s2", "s3", "s4", "s5", "s6")
B1_REPLICATES = ("s1", "s2", "s3")
B2_REPLICATES = ("s4", "s5", "s6")
RUNS_PER_ARM = len(SEQUENCES) * len(B1_REPLICATES)
TOTAL_RUNS = len(SEQUENCES) * len(REPLICATES)

PREP_STAGES = ("packing", "em", "nvt", "npt", "production_grompp")
SMOKE_STAGES = ("packing", "em_grompp", "em_mdrun", "nvt_grompp", "nvt_mdrun",
                "npt_grompp", "npt_mdrun", "production_grompp", "smoke_mdrun")
PRODUCTION_STAGES = ("production_mdrun",)

LANES_PER_NODE = 3
GPUS_PER_NODE = 3
NTOMP = 16
VCPU_PER_NODE_USED = LANES_PER_NODE * NTOMP
VCPU_QUOTA = 75
B2_STATIC_SPLIT = (57, 57)

SMOKE_SEQUENCES = ("GGG", "DWW")
SMOKE_REPLICATE = "smoke"
SMOKE_ARM = "SMOKE"
SMOKE_NS = 10
PRODUCTION_NS = 600
L0_DT_PS = 20.0

FORBIDDEN_CAPABILITIES = ("mps", "dual_run_per_gpu", "run_migration", "generic_scheduler",
                          "auto_retry", "seed_change", "distributed_lock")
FORBIDDEN_ARGV_TOKENS = ("-multidir", "-gpu_id_shared", "--mps", "-noconfout_retry")
FORBIDDEN_ENV_KEYS = ("CUDA_MPS_PIPE_DIRECTORY", "CUDA_MPS_LOG_DIRECTORY", "GMX_ENABLE_MPS")


class ExecutionContractError(Exception):
    pass


def _require(cond, err):
    if not cond:
        raise ExecutionContractError(err)


def _is_int(x):
    return type(x) is int


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     ensure_ascii=False, allow_nan=False).encode("utf-8")).hexdigest()


def run_id(sequence, replicate):
    _require(sequence in SEQUENCES, "sequence_not_in_panel38:%r" % (sequence,))
    _require(replicate in REPLICATES, "replicate_not_in_s1_s6:%r" % (replicate,))
    return "%s_%s" % (sequence, replicate)


def arm_of(replicate):
    if replicate == SMOKE_REPLICATE:
        return SMOKE_ARM
    _require(replicate in REPLICATES, "replicate_not_in_s1_s6:%r" % (replicate,))
    return "B1" if replicate in B1_REPLICATES else "B2"


def smoke_identity(sequence):
    _require(sequence in SMOKE_SEQUENCES, "sequence_not_a_smoke_sequence:%r" % (sequence,))
    rid = "%s_%s" % (sequence, SMOKE_REPLICATE)
    formal = {run_id(s, r) for s in SEQUENCES for r in REPLICATES}
    _require(rid not in formal, "smoke_id_collides_with_formal_228:%s" % rid)
    return {"run_id": rid, "arm": SMOKE_ARM, "replicate": SMOKE_REPLICATE,
            "work_root_token": "smoke/%s" % rid}


def enumerate_arm(arm):
    _require(arm in ("B1", "B2"), "arm_invalid:%r" % (arm,))
    reps = B1_REPLICATES if arm == "B1" else B2_REPLICATES
    runs = [run_id(s, r) for s in SEQUENCES for r in reps]
    _require(len(runs) == RUNS_PER_ARM, "arm_run_count_ne_114:%d" % len(runs))
    _require(len(set(runs)) == len(runs), "arm_run_ids_not_unique")
    return runs


def stages_for(kind):
    _require(kind in ("prep", "smoke", "production"), "stage_kind_invalid:%r" % (kind,))
    return {"prep": PREP_STAGES, "smoke": SMOKE_STAGES, "production": PRODUCTION_STAGES}[kind]


def assert_no_forbidden_capability(declared):
    _require(isinstance(declared, (list, tuple, set)), "declared_capabilities_not_sequence")
    bad = sorted(set(declared) & set(FORBIDDEN_CAPABILITIES))
    _require(not bad, "forbidden_capability:%s" % ",".join(bad))


def assert_argv_clean(argv):
    _require(isinstance(argv, list) and argv and all(isinstance(a, str) and a for a in argv), "argv_invalid")
    bad = sorted({t for t in FORBIDDEN_ARGV_TOKENS if t in argv})
    _require(not bad, "forbidden_argv_token:%s" % ",".join(bad))


def assert_env_clean(env):
    _require(isinstance(env, dict) and all(isinstance(k, str) and isinstance(v, str) for k, v in env.items()),
             "env_not_str_map")
    bad = sorted(set(env) & set(FORBIDDEN_ENV_KEYS))
    _require(not bad, "forbidden_env_key:%s" % ",".join(bad))


def validate_resource_slot(slot):
    _require(isinstance(slot, dict) and set(slot) == {"node", "lane", "gpu_index", "ntomp"},
             "resource_slot_keys_ne")
    _require(isinstance(slot["node"], str) and slot["node"], "node_invalid")
    _require(slot["node"] != UNBOUND, "node_unbound")
    _require(_is_int(slot["lane"]) and 0 <= slot["lane"] < LANES_PER_NODE, "lane_out_of_range")
    _require(_is_int(slot["gpu_index"]) and 0 <= slot["gpu_index"] < GPUS_PER_NODE, "gpu_index_out_of_range")
    _require(_is_int(slot["ntomp"]) and slot["ntomp"] == NTOMP, "ntomp_ne_contract")
    return slot


def validate_lane_plan(slots):
    _require(isinstance(slots, list) and slots, "lane_plan_empty")
    for s in slots:
        validate_resource_slot(s)
    nodes = {s["node"] for s in slots}
    _require(len(nodes) == 1, "lane_plan_spans_multiple_nodes")
    lanes = [s["lane"] for s in slots]
    gpus = [s["gpu_index"] for s in slots]
    _require(len(set(lanes)) == len(lanes), "lane_reused")
    _require(len(set(gpus)) == len(gpus), "gpu_reused_dual_run_forbidden")
    _require(len(slots) <= LANES_PER_NODE, "lane_plan_exceeds_lanes")
    used = sum(s["ntomp"] for s in slots)
    _require(used <= VCPU_QUOTA, "vcpu_over_quota:%d>%d" % (used, VCPU_QUOTA))
    return {"node": next(iter(nodes)), "lanes": len(slots), "vcpu_used": used, "vcpu_quota": VCPU_QUOTA}


def per_run_pass_requirements():
    return {"all_stages_rc_zero": True, "stage_order_exact": True, "expected_outputs_present": True,
            "technical_verdict_clean": True, "production_mdrun_count_for_prep": 0,
            "no_retry_on_failure": True}


def contract_receipt():
    body = {"schema": CONTRACT_SCHEMA, "status": STATUS, "sequences": len(SEQUENCES),
            "replicates": list(REPLICATES), "runs_per_arm": RUNS_PER_ARM, "total_runs": TOTAL_RUNS,
            "prep_stages": list(PREP_STAGES), "lanes_per_node": LANES_PER_NODE,
            "gpus_per_node": GPUS_PER_NODE, "ntomp": NTOMP, "vcpu_used": VCPU_PER_NODE_USED,
            "vcpu_quota": VCPU_QUOTA, "b2_static_split": list(B2_STATIC_SPLIT),
            "forbidden": list(FORBIDDEN_CAPABILITIES), "l0_dt_ps": L0_DT_PS,
            "per_run_pass": per_run_pass_requirements()}
    body["contract_digest"] = digest(body)
    return body
