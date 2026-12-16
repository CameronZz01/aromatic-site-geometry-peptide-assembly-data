"""WP2 adapted-M3 FINITE-STAGE CORE + embedded COMMAND SPY (CANDIDATE v0.1) -- P0-B Wave 0, module 3.

The one execution mechanism the smoke / prep / production runners will share. It walks a typed bundle's
FINITE stage list in exactly the contract order and stops at the first deviation. It is deliberately NOT a
scheduler: no queue, no concurrency, no retry, no seed change, no migration, no fallback stage.

The COMMAND SPY is embedded rather than bolted on: every stage's argv/env/cwd is recorded, re-checked against
the contract's forbidden tokens **at dispatch time** (so a bundle that was clean at build time cannot be
mutated into a forbidden command before dispatch), and enters the run receipt. Nothing here runs GROMACS: the
subprocess boundary is the injected `runner(stage) -> rc` and the filesystem boundary is `probe(relpath) ->
bool`, so the whole mechanism is testable with no cluster.

Fail-closed: a non-zero rc, a missing expected output, an off-contract stage, or a forbidden command STOPs the
run immediately and NO retry is attempted (`no_retry_on_failure` is a contract requirement, not a policy).
"""
from __future__ import annotations

import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import wp2_m3_execution_contract_v0_1 as contract   # noqa: E402
import wp2_m3_execution_bundle_v0_1 as bundle_mod   # noqa: E402

CORE_SCHEMA = "adapted-m3-finite-stage-run-receipt-v0.1"
STATUS_PASS = "RUN_TECHNICAL_PASS"
STATUS_FAIL = "RUN_TECHNICAL_FAIL"


class FiniteStageError(Exception):
    """Fail-closed refusal in the finite-stage core."""


def _require(cond, err):
    if not cond:
        raise FiniteStageError(err)


def _delegate(fn, *a, **k):
    try:
        return fn(*a, **k)
    except (contract.ExecutionContractError, bundle_mod.ExecutionBundleError) as exc:
        raise FiniteStageError(str(exc)) from exc


class CommandSpy:
    """Records every dispatched command and re-validates it against the contract AT DISPATCH TIME."""

    def __init__(self):
        self.records = []

    def dispatch(self, index, stage, runner):
        _delegate(contract.assert_argv_clean, stage["argv"])       # re-checked at dispatch, not just at build
        _delegate(contract.assert_env_clean, stage["env"])
        rc = runner(stage)
        _require(type(rc) is int, "runner_rc_not_int:%s" % stage["name"])
        self.records.append({"index": index, "stage": stage["name"], "argv": list(stage["argv"]),
                             "cwd": stage["cwd"], "env_keys": sorted(stage["env"]), "rc": rc})
        return rc

    def receipt(self):
        return {"commands_observed": len(self.records),
                "stages": [r["stage"] for r in self.records],
                "records": self.records,
                "spy_digest": contract.digest(self.records)}


def run_bundle(bundle, runner, probe, spy=None):
    """Execute one bundle's finite stage list. `runner(stage) -> int rc`; `probe(relpath) -> bool` reports
    whether an expected output exists (relative to the stage cwd). Returns the run receipt on PASS; raises
    on the first deviation (never retries, never reorders, never substitutes a stage)."""
    _require(callable(runner) and callable(probe), "runner_or_probe_not_callable")
    _require(isinstance(bundle, dict) and bundle.get("schema") == bundle_mod.BUNDLE_SCHEMA, "bundle_schema_ne")
    _delegate(bundle_mod.assert_executable, bundle)                # every final-bind slot must be bound
    expected_names = list(_delegate(contract.stages_for, bundle["kind"]))
    stages = bundle["stages"]
    _require([s["name"] for s in stages] == expected_names, "stage_order_ne_contract")

    spy = spy or CommandSpy()
    for index, stage in enumerate(stages):
        _require(stage["name"] == expected_names[index], "stage_out_of_order:%d" % index)
        rc = spy.dispatch(index, stage, runner)
        if rc != 0:
            raise FiniteStageError("stage_nonzero_rc:%s:%d" % (stage["name"], rc))   # NO retry
        for rel in stage["expected_outputs"]:
            present = probe(os.path.join(stage["cwd"], rel))
            _require(present is True, "expected_output_missing:%s:%s" % (stage["name"], rel))

    receipt = {"schema": CORE_SCHEMA, "status": STATUS_PASS, "run_id": bundle["run_id"], "arm": bundle["arm"],
               "kind": bundle["kind"], "stages_executed": len(stages),
               "resource_slot": bundle["resource_slot"], "spy": spy.receipt(),
               "bundle_receipt": bundle_mod.bundle_receipt(bundle),
               "per_run_pass": contract.per_run_pass_requirements()}
    receipt["run_receipt_digest"] = contract.digest(receipt)
    return receipt


def run_arm_serially(bundles, runner, probe):
    """Walk an arm's bundles in canonical identity order. Deliberately SERIAL and order-locked: the lane plan
    is validated up front, but this core never schedules, never parallelises and never migrates a run."""
    _require(isinstance(bundles, list) and bundles, "bundles_empty")
    ids = [b["run_id"] for b in bundles]
    _require(len(set(ids)) == len(ids), "run_ids_not_unique")
    arms = {b["arm"] for b in bundles}
    _require(len(arms) == 1, "bundles_span_multiple_arms")
    arm = next(iter(arms))
    _require(ids == _delegate(contract.enumerate_arm, arm), "arm_order_ne_canonical")
    _delegate(contract.validate_lane_plan, [dict(b["resource_slot"]) for b in bundles[:contract.LANES_PER_NODE]])
    receipts = [run_bundle(b, runner, probe) for b in bundles]
    body = {"schema": "adapted-m3-arm-run-summary-v0.1", "arm": arm, "runs": len(receipts),
            "run_ids": ids, "all_pass": True,
            "run_digests": [r["run_receipt_digest"] for r in receipts]}
    body["summary_digest"] = contract.digest(body)
    return body
