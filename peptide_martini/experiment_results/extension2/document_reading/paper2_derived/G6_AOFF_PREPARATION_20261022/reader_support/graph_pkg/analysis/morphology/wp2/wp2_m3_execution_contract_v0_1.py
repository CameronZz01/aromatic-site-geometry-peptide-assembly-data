"""WP2 adapted-M3 EXECUTION CONTRACT (CANDIDATE v0.1) -- P0-B Wave 0, module 1.

The single vocabulary every M3 execution module consumes: the run identity space (38 sequences x s1..s6 = 228),
the FINITE prep stage list, the fixed resource shape (3 lanes / 3 GPUs / ntomp 16 / 48 of 75 vCPU), the
per-run PASS requirements, and the explicitly FORBIDDEN capabilities (no generic scheduler, no dynamic
migration, no MPS, no dual-run-per-GPU, no auto-retry, no seed change, no distributed lock service).

It declares NO cluster values: hostnames, boot ids, GPU UUIDs and artefact SHAs are `final-bind slots` that
FAIL CLOSED until a real binding is supplied (`UNBOUND` is never a value that passes). It executes nothing.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import wp2_m3_exact38_registry_v0_2 as registry_mod   # noqa: E402

CONTRACT_SCHEMA = "adapted-m3-execution-contract-v0.1"
STATUS = "WAVE0_MECHANICS_CANDIDATE / CLUSTER_BINDINGS_UNBOUND / NO_EXECUTION"
UNBOUND = "UNBOUND"                       # a final-bind slot; never accepted as a real value

SEQUENCES = tuple(sorted(registry_mod.CANONICAL_SEQUENCES))          # 38
REPLICATES = ("s1", "s2", "s3", "s4", "s5", "s6")
B1_REPLICATES = ("s1", "s2", "s3")
B2_REPLICATES = ("s4", "s5", "s6")
RUNS_PER_ARM = len(SEQUENCES) * len(B1_REPLICATES)                    # 114
TOTAL_RUNS = len(SEQUENCES) * len(REPLICATES)                         # 228

# the FINITE prep stage list -- fixed order, no branching, no dynamic insertion
PREP_STAGES = ("packing", "em", "nvt", "npt", "production_grompp")
# A thermodynamic phase is not one command.  The smoke contract spells out the
# actual grompp/mdrun boundary for every phase so that a successful synthetic
# command named merely ``em``/``nvt``/``npt`` cannot stand in for a real run.
SMOKE_STAGES = ("packing", "em_grompp", "em_mdrun", "nvt_grompp", "nvt_mdrun",
                "npt_grompp", "npt_mdrun", "production_grompp", "smoke_mdrun")
PRODUCTION_STAGES = ("production_mdrun",)

# fixed resource shape (per node)
LANES_PER_NODE = 3
GPUS_PER_NODE = 3
NTOMP = 16
VCPU_PER_NODE_USED = LANES_PER_NODE * NTOMP                           # 48
VCPU_QUOTA = 75
B2_STATIC_SPLIT = (57, 57)                                            # only after M2 releases node A

SMOKE_SEQUENCES = ("GGG", "DWW")
SMOKE_REPLICATE = "smoke"          # a REAL replicate token, deliberately NOT in REPLICATES (s1..s6)
SMOKE_ARM = "SMOKE"                # a REAL arm, deliberately NOT B1/B2
SMOKE_NS = 10
PRODUCTION_NS = 600
L0_DT_PS = 20.0

FORBIDDEN_CAPABILITIES = ("mps", "dual_run_per_gpu", "run_migration", "generic_scheduler",
                          "auto_retry", "seed_change", "distributed_lock")
# argv/env tokens that would smuggle a forbidden capability in
FORBIDDEN_ARGV_TOKENS = ("-multidir", "-gpu_id_shared", "--mps", "-noconfout_retry")
FORBIDDEN_ENV_KEYS = ("CUDA_MPS_PIPE_DIRECTORY", "CUDA_MPS_LOG_DIRECTORY", "GMX_ENABLE_MPS")


class ExecutionContractError(Exception):
    """Fail-closed refusal against the M3 execution contract."""


def _require(cond, err):
    if not cond:
        raise ExecutionContractError(err)


def _is_int(x):
    return type(x) is int


def digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     ensure_ascii=False, allow_nan=False).encode("utf-8")).hexdigest()


def run_id(sequence, replicate):
    """The canonical run identity `<SEQ>_<sN>`; both parts must be in the contract's space."""
    _require(sequence in SEQUENCES, "sequence_not_in_panel38:%r" % (sequence,))
    _require(replicate in REPLICATES, "replicate_not_in_s1_s6:%r" % (replicate,))
    return "%s_%s" % (sequence, replicate)


def arm_of(replicate):
    if replicate == SMOKE_REPLICATE:
        return SMOKE_ARM
    _require(replicate in REPLICATES, "replicate_not_in_s1_s6:%r" % (replicate,))
    return "B1" if replicate in B1_REPLICATES else "B2"


def smoke_identity(sequence):
    """The REAL smoke identity: its own replicate token and arm, so the run_id, the work root and the arm are
    all outside the formal 228 -- not an outer label on a formal identity."""
    _require(sequence in SMOKE_SEQUENCES, "sequence_not_a_smoke_sequence:%r" % (sequence,))
    rid = "%s_%s" % (sequence, SMOKE_REPLICATE)
    formal = {run_id(s, r) for s in SEQUENCES for r in REPLICATES}
    _require(rid not in formal, "smoke_id_collides_with_formal_228:%s" % rid)
    return {"run_id": rid, "arm": SMOKE_ARM, "replicate": SMOKE_REPLICATE,
            "work_root_token": "smoke/%s" % rid}


def enumerate_arm(arm):
    """The exact 114-run identity list of an arm, in canonical order (no sampling, no shuffling)."""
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
    """`declared` is whatever a caller claims to enable; any forbidden capability STOPs."""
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
    """One run occupies exactly one lane on one GPU of one node; `node` is a final-bind slot."""
    _require(isinstance(slot, dict) and set(slot) == {"node", "lane", "gpu_index", "ntomp"},
             "resource_slot_keys_ne")
    _require(isinstance(slot["node"], str) and slot["node"], "node_invalid")
    _require(slot["node"] != UNBOUND, "node_unbound")                 # final-bind slot must be bound to run
    _require(_is_int(slot["lane"]) and 0 <= slot["lane"] < LANES_PER_NODE, "lane_out_of_range")
    _require(_is_int(slot["gpu_index"]) and 0 <= slot["gpu_index"] < GPUS_PER_NODE, "gpu_index_out_of_range")
    _require(_is_int(slot["ntomp"]) and slot["ntomp"] == NTOMP, "ntomp_ne_contract")
    return slot


def validate_lane_plan(slots):
    """A node's lane plan: one run per lane, one run per GPU (NO dual-run-per-GPU), within the vCPU quota."""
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
    """The frozen definition of a per-run PASS (consumed by the finite-stage core + Tier-1 parser)."""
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
