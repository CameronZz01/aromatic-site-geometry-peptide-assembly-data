#!/usr/bin/env python3
"""Pure-array sampling diagnostics for the mono-peptide AA/CG protocol.

This module implements the numerical interface between a future trajectory
reader and :mod:`mono_distribution_statistics`.  It never reads a trajectory,
defines states from observed results, pools microframes across runs, or issues
an execution decision.  Six physical runs remain fixed and equally weighted.

The IAT convention is ``tau_frames = 0.5 + sum(rho[k], k>=1)``.  Its Geyer
initial-monotone estimator pairs ``P[k] = rho[2k] + rho[2k+1]`` from lag zero
and evaluates ``tau_frames = -0.5 + sum(P[k])``.  This is half the Stan
``tau_hat = -1 + 2*sum(P[k])`` convention.  It preserves legitimate
antithetic IATs below 0.5 rather than clipping them.  A constant or too-short
series is explicitly unestimable.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from collections.abc import Mapping, Sequence
from typing import Any

import numpy as np

import mono_distribution_statistics as STATS


SCHEMA = "mono-aa-cg-sampling-diagnostics-v0.1"
STATE_CONTRACT_SCHEMA = "mono-aa-cg-external-state-contract-v0.1"
EXPECTED_RUNS = 6
MIN_IAT_FRAMES = 32
MIN_BLOCKS_AT_2B = 5
S1_DELTA = 0.10
MAJOR_STATE_MIN_POPULATION = 0.05
MAJOR_STATE_MIN_RUNS = 4
MAJOR_STATE_MIN_ENTRIES = 10
MIN_SUSTAIN_NS = 0.1
S3_MAX_DRIFT = 0.05
S4_MAX_GROUP_SE = 0.02
DISCARD_NS = {"AA": 10.0, "CG": 50.0}

FIELD_CONTRACT = {
    "input_scope": "finite in-memory arrays after an external trajectory reader",
    "run_weighting": "fixed physical runs, equal weight, unequal lengths preserved",
    "iat_convention": "P[k]=rho[2k]+rho[2k+1]; tau=-0.5+sum_initial_positive_monotone_P",
    "iat_reference": "Geyer_1992_DOI_10.1214/ss/1177011137_and_Stan_ESS_manual",
    "periodic_angles": "estimate sin and cos separately; use the larger finite IAT",
    "states": "integer labels from an externally frozen pre-output state contract only",
    "bootstrap": "independent within-run circular moving blocks; no outer run resampling",
    "unclosed": [
        "trajectory reader and real-time-axis validation",
        "physical verification of the external state-contract artifact",
        "real AA/CG input integration and estimator sensitivity review",
    ],
}


class SamplingDiagnosticsError(ValueError):
    """Raised when a pure-array diagnostic input violates its contract."""


def _require(ok: bool, reason: str) -> None:
    if not ok:
        raise SamplingDiagnosticsError(reason)


def _positive_float(value: object, name: str) -> float:
    _require(not isinstance(value, (bool, np.bool_)), f"{name}_must_be_positive_finite")
    try:
        out = float(value)
    except (TypeError, ValueError) as exc:
        raise SamplingDiagnosticsError(f"{name}_must_be_positive_finite") from exc
    _require(math.isfinite(out) and out > 0.0, f"{name}_must_be_positive_finite")
    return out


def _positive_int(value: object, name: str) -> int:
    _require(type(value) is int and value > 0, f"{name}_must_be_positive_int")
    return value


def _finite_1d(values: object, name: str) -> np.ndarray:
    try:
        array = np.asarray(values, dtype=float)
    except (TypeError, ValueError) as exc:
        raise SamplingDiagnosticsError(f"{name}_not_numeric") from exc
    _require(array.ndim == 1 and array.size > 0, f"{name}_must_be_nonempty_1d")
    _require(bool(np.all(np.isfinite(array))), f"{name}_contains_nonfinite")
    return array.copy()


def _is_constant(array: np.ndarray) -> bool:
    scale = max(1.0, float(np.max(np.abs(array))))
    return float(np.max(array) - np.min(array)) <= 32.0 * np.finfo(float).eps * scale


def _unknown_iat(status: str, *, kind: str, n_frames: int, detail: str) -> dict[str, Any]:
    return {
        "schema": SCHEMA,
        "status": status,
        "series_kind": kind,
        "n_frames": n_frames,
        "tau_frames": None,
        "tau_ns": None,
        "effective_independent_samples": None,
        "detail": detail,
    }


def estimate_iat(
    values: object,
    *,
    dt_ns: object,
    series_kind: str = "continuous",
    min_frames: int = MIN_IAT_FRAMES,
) -> dict[str, Any]:
    """Estimate a scalar IAT without ever encoding failure as ``tau=0``.

    ``series_kind`` is either ``continuous`` or ``state_indicator``.  The
    latter must contain only 0/1 values and has its own constant-series status.
    """

    dt = _positive_float(dt_ns, "dt_ns")
    _require(type(min_frames) is int and min_frames >= 8, "min_frames_invalid")
    _require(series_kind in {"continuous", "state_indicator"}, "series_kind_invalid")
    array = _finite_1d(values, "values")
    if series_kind == "state_indicator":
        _require(bool(np.all((array == 0.0) | (array == 1.0))),
                 "state_indicator_not_binary")
    n_frames = int(array.size)
    if n_frames < min_frames:
        return _unknown_iat(
            "IAT_LENGTH_INSUFFICIENT", kind=series_kind, n_frames=n_frames,
            detail=f"requires_at_least_{min_frames}_frames",
        )
    if _is_constant(array):
        status = ("STATE_INDICATOR_NOT_ESTIMABLE" if series_kind == "state_indicator"
                  else "CONTINUOUS_CONSTANT_UNKNOWN")
        return _unknown_iat(status, kind=series_kind, n_frames=n_frames,
                            detail="zero_or_numerically_zero_variance")

    centered = array - float(np.mean(array, dtype=float))
    n_fft = 1 << (2 * n_frames - 1).bit_length()
    spectrum = np.fft.rfft(centered, n=n_fft)
    acov = np.fft.irfft(spectrum * np.conjugate(spectrum), n=n_fft)[:n_frames]
    acov = acov / np.arange(n_frames, 0, -1, dtype=float)
    variance = float(acov[0])
    if not math.isfinite(variance) or variance <= 0.0:
        return _unknown_iat("IAT_UNESTIMABLE", kind=series_kind, n_frames=n_frames,
                            detail="nonpositive_or_nonfinite_variance")
    rho = acov / variance
    # Geyer (1992): P[k] = rho[2k] + rho[2k+1], starting with rho[0].
    # Stan writes tau_hat = -1 + 2*sum(P); this module reports tau_hat/2.
    pair_sums: list[float] = []
    lag = 0
    while lag + 1 < n_frames:
        pair = float(rho[lag] + rho[lag + 1])
        if not math.isfinite(pair) or pair <= 0.0:
            break
        if pair_sums:
            pair = min(pair, pair_sums[-1])
        pair_sums.append(pair)
        lag += 2
    tau_frames = -0.5 + float(sum(pair_sums))
    if not math.isfinite(tau_frames) or tau_frames <= 0.0:
        return _unknown_iat("IAT_UNESTIMABLE", kind=series_kind, n_frames=n_frames,
                            detail="nonpositive_or_nonfinite_tau")
    return {
        "schema": SCHEMA,
        "status": "IAT_ESTIMATED",
        "series_kind": series_kind,
        "n_frames": n_frames,
        "tau_frames": tau_frames,
        "tau_ns": tau_frames * dt,
        "effective_independent_samples": n_frames / (2.0 * tau_frames),
        "detail": "geyer_pairs_rho_2k_plus_rho_2k1_initial_positive_monotone",
    }


def estimate_periodic_angle_iat(
    angles_degrees: object, *, dt_ns: object, min_frames: int = MIN_IAT_FRAMES
) -> dict[str, Any]:
    """Estimate periodic-angle IAT from separately diagnosed sine and cosine."""

    angles = _finite_1d(angles_degrees, "angles_degrees")
    radians = np.deg2rad(angles)
    sin_result = estimate_iat(np.sin(radians), dt_ns=dt_ns,
                              series_kind="continuous", min_frames=min_frames)
    cos_result = estimate_iat(np.cos(radians), dt_ns=dt_ns,
                              series_kind="continuous", min_frames=min_frames)
    if sin_result["status"] != "IAT_ESTIMATED" or cos_result["status"] != "IAT_ESTIMATED":
        return {
            "schema": SCHEMA,
            "status": "PERIODIC_IAT_UNESTIMABLE",
            "series_kind": "periodic_angle_degrees",
            "n_frames": int(angles.size),
            "tau_frames": None,
            "tau_ns": None,
            "effective_independent_samples": None,
            "detail": "sin_or_cos_unestimable",
            "sin": sin_result,
            "cos": cos_result,
        }
    chosen = max((sin_result, cos_result), key=lambda row: row["tau_frames"])
    return {
        "schema": SCHEMA,
        "status": "IAT_ESTIMATED",
        "series_kind": "periodic_angle_degrees",
        "n_frames": int(angles.size),
        "tau_frames": chosen["tau_frames"],
        "tau_ns": chosen["tau_ns"],
        "effective_independent_samples": min(
            sin_result["effective_independent_samples"],
            cos_result["effective_independent_samples"],
        ),
        "detail": "max_of_separately_estimated_sin_cos_iat",
        "sin": sin_result,
        "cos": cos_result,
    }


def apply_fixed_discard(
    runs: object, *, pipeline: str, dt_ns: object
) -> dict[str, Any]:
    """Apply the protocol-fixed AA/CG discard without equalizing run lengths."""

    _require(pipeline in DISCARD_NS, "pipeline_must_be_AA_or_CG")
    dt = _positive_float(dt_ns, "dt_ns")
    _require(isinstance(runs, Sequence) and not isinstance(runs, (str, bytes))
             and len(runs) == EXPECTED_RUNS, "runs_count_ne_6")
    n_discard = int(math.ceil(DISCARD_NS[pipeline] / dt))
    kept: list[np.ndarray] = []
    original_lengths: list[int] = []
    for index, values in enumerate(runs):
        array = np.asarray(values)
        _require(array.ndim >= 1 and array.shape[0] > n_discard,
                 f"run_{index + 1}_insufficient_after_fixed_discard")
        original_lengths.append(int(array.shape[0]))
        kept.append(array[n_discard:].copy())
    return {
        "schema": SCHEMA,
        "pipeline": pipeline,
        "discard_ns": DISCARD_NS[pipeline],
        "dt_ns": dt,
        "discard_frames": n_discard,
        "original_lengths": original_lengths,
        "effective_lengths": [int(run.shape[0]) for run in kept],
        "runs": tuple(kept),
        "run_weighting": "equal_after_per_run_normalization",
    }


def derive_block_plan(
    iat_results_by_run: object, *, run_lengths: object, dt_ns: object,
    expected_run_count: int = EXPECTED_RUNS,
) -> dict[str, Any]:
    """Derive a global conservative ``b`` and ``2b`` from per-run IATs."""

    dt = _positive_float(dt_ns, "dt_ns")
    n_expected = _positive_int(expected_run_count, "expected_run_count")
    _require(isinstance(iat_results_by_run, Sequence)
             and len(iat_results_by_run) == n_expected, "iat_runs_count_ne_expected")
    _require(isinstance(run_lengths, Sequence) and len(run_lengths) == n_expected,
             "run_lengths_count_ne_expected")
    lengths = [_positive_int(value, f"run_lengths[{i}]")
               for i, value in enumerate(run_lengths)]
    reasons: list[str] = []
    tau_by_run: list[float | None] = []
    state_constants: list[dict[str, int]] = []
    for run_index, raw_results in enumerate(iat_results_by_run):
        _require(isinstance(raw_results, Sequence) and not isinstance(raw_results, (str, bytes))
                 and len(raw_results) > 0, f"iat_run_{run_index + 1}_empty")
        estimable: list[float] = []
        n_state_constant = 0
        for result in raw_results:
            _require(isinstance(result, Mapping), f"iat_result_not_mapping:{run_index + 1}")
            status = result.get("status")
            if status == "IAT_ESTIMATED":
                tau = _positive_float(result.get("tau_frames"), "tau_frames")
                estimable.append(tau)
            elif status == "STATE_INDICATOR_NOT_ESTIMABLE":
                n_state_constant += 1
            else:
                reasons.append(f"run_{run_index + 1}:{status or 'UNKNOWN_STATUS'}")
        tau_by_run.append(max(estimable) if estimable else None)
        state_constants.append({"run_index": run_index + 1, "count": n_state_constant})
        if not estimable:
            reasons.append(f"run_{run_index + 1}:no_estimable_iat")

    if reasons:
        return {
            "schema": SCHEMA,
            "status": "BLOCK_APPROX_UNCALIBRATED",
            "reasons": sorted(set(reasons)),
            "tau_frames_by_run": tau_by_run,
            "state_indicator_constant_counts": state_constants,
            "b_frames": None,
            "two_b_frames": None,
            "b_ns": None,
            "two_b_ns": None,
            "run_lengths": lengths,
            "run_count": n_expected,
        }

    max_tau = max(value for value in tau_by_run if value is not None)
    b_frames = int(math.ceil(5.0 * max_tau))
    two_b_frames = 2 * b_frames
    for run_index, (length, tau) in enumerate(zip(lengths, tau_by_run, strict=True)):
        assert tau is not None
        if length < math.ceil(50.0 * tau):
            reasons.append(f"run_{run_index + 1}:effective_length_lt_50tau")
        if length // two_b_frames < MIN_BLOCKS_AT_2B:
            reasons.append(f"run_{run_index + 1}:fewer_than_5_full_2b_blocks")
    return {
        "schema": SCHEMA,
        "status": ("BLOCK_APPROX_CALIBRATED" if not reasons
                   else "BLOCK_APPROX_UNCALIBRATED"),
        "reasons": reasons,
        "tau_frames_by_run": tau_by_run,
        "max_tau_frames": max_tau,
        "max_tau_ns": max_tau * dt,
        "state_indicator_constant_counts": state_constants,
        "b_frames": b_frames,
        "two_b_frames": two_b_frames,
        "b_ns": b_frames * dt,
        "two_b_ns": two_b_frames * dt,
        "run_lengths": lengths,
        "run_count": n_expected,
        "min_full_blocks_b": min(length // b_frames for length in lengths),
        "min_full_blocks_2b": min(length // two_b_frames for length in lengths),
    }


def assess_s1_start_memory(
    encoded_runs: object,
    *,
    n_bins: int,
    odd_block_plan: Mapping[str, Any],
    even_block_plan: Mapping[str, Any],
    n_bootstrap: int,
    seed: int,
) -> dict[str, Any]:
    """Run the frozen s1/s3/s5 versus s2/s4/s6 comparison at b and 2b.

    The two three-run plans are separate inputs by construction; a six-run
    block plan cannot be reused.  Their larger calibrated block is used for
    the paired comparison so both halves satisfy their own IAT lower bound.
    """

    _require(isinstance(encoded_runs, Sequence) and len(encoded_runs) == EXPECTED_RUNS,
             "s1_runs_count_ne_6")
    plans = (odd_block_plan, even_block_plan)
    if (any(plan.get("status") != "BLOCK_APPROX_CALIBRATED" for plan in plans)
            or any(plan.get("run_count") != 3 for plan in plans)):
        return {
            "schema": SCHEMA, "gate": "S1", "status": "UNKNOWN",
            "reason": "INDEPENDENT_THREE_RUN_BLOCK_PLAN_UNCALIBRATED",
            "split": [[1, 3, 5], [2, 4, 6]],
        }
    odd_b = _positive_int(odd_block_plan.get("b_frames"), "odd_b_frames")
    even_b = _positive_int(even_block_plan.get("b_frames"), "even_b_frames")
    _require(odd_block_plan.get("two_b_frames") == 2 * odd_b, "odd_two_b_ne_2b")
    _require(even_block_plan.get("two_b_frames") == 2 * even_b, "even_two_b_ne_2b")
    b = max(odd_b, even_b)
    two_b = 2 * b
    odd = [encoded_runs[index] for index in (0, 2, 4)]
    even = [encoded_runs[index] for index in (1, 3, 5)]
    rows = []
    for offset, block in enumerate((b, two_b)):
        try:
            result = STATS.centered_circular_block_bootstrap_tvd(
                odd, even, n_bins=n_bins, bmax=block,
                min_blocks_per_run=MIN_BLOCKS_AT_2B, n_bootstrap=n_bootstrap,
                seed=seed + offset, delta=S1_DELTA, sampling_valid=True,
                expected_run_count=3,
            )
        except STATS.MonoDistributionStatisticsError as exc:
            return {
                "schema": SCHEMA, "gate": "S1", "status": "UNKNOWN",
                "reason": f"BLOCK_BOOTSTRAP_UNCALIBRATED:{exc}",
                "split": [[1, 3, 5], [2, 4, 6]],
            }
        rows.append(result["components"][0])
    radius = max(float(row["radius"]) for row in rows)
    decision = STATS.classify_probability_vectors(
        rows[0]["p_x"], rows[0]["p_y"], radius=radius,
        delta=S1_DELTA, sampling_valid=True,
    )
    status = {
        "compatible": "PASS", "incompatible": "FAIL",
        "borderline": "BORDERLINE", "unknown": "UNKNOWN",
    }[decision["classification"]]
    return {
        "schema": SCHEMA,
        "gate": "S1",
        "status": status,
        "split": [[1, 3, 5], [2, 4, 6]],
        "independent_half_block_frames": {"s1_s3_s5": odd_b, "s2_s4_s6": even_b},
        "b_frames": b,
        "two_b_frames": two_b,
        "r95_pair_b": rows[0]["radius"],
        "r95_pair_2b": rows[1]["radius"],
        "r95_pair": radius,
        "d_hat": decision["d_hat"],
        "d_low": decision["lower"],
        "d_high": decision["upper"],
        "interpretation": "fixed_start_repeat_consistency_not_AA_CG_evidence",
    }


def validate_state_contract(contract: object) -> dict[str, Any]:
    """Validate a caller-supplied binding to an externally frozen state contract.

    This pure-array module cannot verify the external file itself.  It records
    that limitation and never creates state labels by clustering observed data.
    """

    _require(isinstance(contract, Mapping), "state_contract_not_mapping")
    _require(set(contract) == {"schema", "contract_sha256", "state_ids", "definition_origin"},
             "state_contract_keys_ne")
    _require(contract["schema"] == STATE_CONTRACT_SCHEMA, "state_contract_schema_ne")
    digest = contract["contract_sha256"]
    _require(isinstance(digest, str) and len(digest) == 64
             and all(ch in "0123456789abcdef" for ch in digest), "state_contract_sha_invalid")
    _require(contract["definition_origin"] == "EXTERNALLY_FROZEN_PRE_OUTPUT",
             "state_contract_origin_ne_pre_output")
    state_ids = contract["state_ids"]
    _require(isinstance(state_ids, list) and state_ids
             and all(type(value) is int for value in state_ids), "state_ids_invalid")
    _require(state_ids == sorted(set(state_ids)), "state_ids_not_unique_sorted")
    return {
        "schema": STATE_CONTRACT_SCHEMA,
        "contract_sha256": digest,
        "state_ids": list(state_ids),
        "definition_origin": "EXTERNALLY_FROZEN_PRE_OUTPUT",
        "physical_contract_verified_here": False,
    }


def _state_runs(state_runs: object, contract: object) -> tuple[list[np.ndarray], dict[str, Any]]:
    binding = validate_state_contract(contract)
    _require(isinstance(state_runs, Sequence) and not isinstance(state_runs, (str, bytes))
             and len(state_runs) == EXPECTED_RUNS, "state_runs_count_ne_6")
    allowed = np.asarray(binding["state_ids"], dtype=np.int64)
    runs: list[np.ndarray] = []
    for index, raw in enumerate(state_runs):
        array = np.asarray(raw)
        _require(array.ndim == 1 and array.size > 0, f"state_run_{index + 1}_invalid_shape")
        _require(array.dtype.kind in "iu" and array.dtype.kind != "b",
                 f"state_run_{index + 1}_not_integer")
        array = array.astype(np.int64, copy=False)
        _require(bool(np.all(np.isin(array, allowed))),
                 f"state_run_{index + 1}_unknown_state")
        runs.append(array.copy())
    return runs, binding


def _equal_run_state_populations(runs: Sequence[np.ndarray], state_ids: Sequence[int]) -> dict[int, float]:
    return {
        state: float(np.mean([np.mean(run == state) for run in runs], dtype=float))
        for state in state_ids
    }


def assess_s2_state_exchange(
    state_runs: object, *, state_contract: object, dt_ns: object
) -> dict[str, Any]:
    """Assess frozen-state coverage and sustained direct major-state entries."""

    dt = _positive_float(dt_ns, "dt_ns")
    runs, binding = _state_runs(state_runs, state_contract)
    populations = _equal_run_state_populations(runs, binding["state_ids"])
    major = [state for state in binding["state_ids"]
             if populations[state] >= MAJOR_STATE_MIN_POPULATION]
    # n sampled frames span (n-1)*dt.  Therefore a 0.1 ns residence needs one
    # more frame than the number of required sampling intervals.
    sustain_intervals = int(math.ceil(MIN_SUSTAIN_NS / dt - 1e-12))
    sustain_frames = sustain_intervals + 1
    rows = []
    for state in major:
        visits = sum(bool(np.any(run == state)) for run in runs)
        entries = 0
        if len(major) > 1:
            other_major = set(major) - {state}
            for run in runs:
                for frame in range(1, len(run)):
                    if (run[frame] == state and run[frame - 1] in other_major
                            and frame + sustain_frames <= len(run)
                            and bool(np.all(run[frame:frame + sustain_frames] == state))):
                        entries += 1
        passed = visits >= MAJOR_STATE_MIN_RUNS and (
            len(major) == 1 or entries >= MAJOR_STATE_MIN_ENTRIES
        )
        rows.append({
            "state_id": state, "equal_run_population": populations[state],
            "visited_runs": visits, "sustained_entries_from_other_major": entries,
            "entry_requirement": ("NOT_APPLICABLE_SINGLE_MAJOR" if len(major) == 1 else 10),
            "pass": passed,
        })
    return {
        "schema": SCHEMA,
        "gate": "S2",
        "status": "PASS" if rows and all(row["pass"] for row in rows) else "FAIL",
        "state_contract_sha256": binding["contract_sha256"],
        "state_definition_verified_here": False,
        "major_states": major,
        "sustain_intervals": sustain_intervals,
        "sustain_frames": sustain_frames,
        "states": rows,
    }


def assess_s3_population_drift(
    state_runs: object, *, state_contract: object
) -> dict[str, Any]:
    """Assess four contiguous blocks using equal run weights in every block."""

    runs, binding = _state_runs(state_runs, state_contract)
    _require(all(len(run) >= 4 for run in runs), "state_run_too_short_for_four_blocks")
    full_pop = _equal_run_state_populations(runs, binding["state_ids"])
    major = [state for state in binding["state_ids"]
             if full_pop[state] >= MAJOR_STATE_MIN_POPULATION]
    blocks = [np.array_split(run, 4) for run in runs]
    rows = []
    for state in major:
        population_by_block = [
            float(np.mean([np.mean(run_blocks[index] == state) for run_blocks in blocks]))
            for index in range(4)
        ]
        endpoint = abs(population_by_block[3] - population_by_block[0])
        nondecreasing = all(a <= b for a, b in zip(population_by_block, population_by_block[1:]))
        nonincreasing = all(a >= b for a, b in zip(population_by_block, population_by_block[1:]))
        monotonic_large = (nondecreasing or nonincreasing) and (
            max(population_by_block) - min(population_by_block) > S3_MAX_DRIFT
        )
        rows.append({
            "state_id": state, "population_by_block": population_by_block,
            "block1_block4_abs_difference": endpoint,
            "monotonic_drift_gt_0_05": monotonic_large,
            "pass": endpoint <= S3_MAX_DRIFT and not monotonic_large,
        })
    return {
        "schema": SCHEMA, "gate": "S3",
        "status": "PASS" if rows and all(row["pass"] for row in rows) else "FAIL",
        "state_contract_sha256": binding["contract_sha256"], "states": rows,
    }


def _circular_indices(n_frames: int, block: int, rng: np.random.Generator) -> np.ndarray:
    n_blocks = math.ceil(n_frames / block)
    starts = rng.integers(0, n_frames, size=n_blocks)
    offsets = np.arange(block, dtype=np.int64)
    return ((starts[:, None] + offsets[None, :]) % n_frames).reshape(-1)[:n_frames]


def bootstrap_state_population_error(
    state_runs: object,
    *,
    state_contract: object,
    block_plan: Mapping[str, Any],
    n_bootstrap: int,
    seed: int,
) -> dict[str, Any]:
    """Estimate per-run and equal-run group state-population errors at b/2b."""

    runs, binding = _state_runs(state_runs, state_contract)
    _require(type(n_bootstrap) is int and n_bootstrap >= 20, "n_bootstrap_below_20")
    _require(type(seed) is int and seed >= 0, "seed_must_be_nonnegative_int")
    if block_plan.get("status") != "BLOCK_APPROX_CALIBRATED":
        return {
            "schema": SCHEMA, "gate": "S4_STATE_POPULATION_ERROR", "status": "UNKNOWN",
            "reason": "BLOCK_APPROX_UNCALIBRATED",
            "state_contract_sha256": binding["contract_sha256"],
        }
    _require(block_plan.get("run_count") == EXPECTED_RUNS,
             "state_population_block_plan_run_count_ne_6")
    b = _positive_int(block_plan.get("b_frames"), "b_frames")
    two_b = _positive_int(block_plan.get("two_b_frames"), "two_b_frames")
    _require(two_b == 2 * b, "two_b_ne_2b")
    state_ids = binding["state_ids"]
    point = _equal_run_state_populations(runs, state_ids)
    outputs = []
    for block_index, block in enumerate((b, two_b)):
        _require(min(len(run) // block for run in runs) >= MIN_BLOCKS_AT_2B,
                 f"insufficient_full_blocks:{block}")
        root_seed = np.random.SeedSequence(seed + block_index)
        rngs = [np.random.default_rng(child) for child in root_seed.spawn(EXPECTED_RUNS)]
        samples = np.empty((n_bootstrap, EXPECTED_RUNS, len(state_ids)), dtype=float)
        for replicate in range(n_bootstrap):
            for run_index, run in enumerate(runs):
                sampled = run[_circular_indices(len(run), block, rngs[run_index])]
                samples[replicate, run_index, :] = [np.mean(sampled == state) for state in state_ids]
        per_run_se = np.std(samples, axis=0, ddof=1)
        group_samples = np.mean(samples, axis=1)
        direct_group_se = np.std(group_samples, axis=0, ddof=1)
        variance_formula = np.sqrt(np.sum(per_run_se ** 2, axis=0) / (EXPECTED_RUNS ** 2))
        outputs.append({
            "block_frames": block,
            "per_run_se": {str(state): per_run_se[:, index].tolist()
                           for index, state in enumerate(state_ids)},
            "equal_run_group_se": {str(state): float(direct_group_se[index])
                                   for index, state in enumerate(state_ids)},
            "equal_run_group_se_from_independent_run_variances": {
                str(state): float(variance_formula[index]) for index, state in enumerate(state_ids)
            },
        })
    major = [state for state in state_ids if point[state] >= MAJOR_STATE_MIN_POPULATION]
    passed = all(row["equal_run_group_se"][str(state)] <= S4_MAX_GROUP_SE
                 for row in outputs for state in major)
    return {
        "schema": SCHEMA,
        "gate": "S4_STATE_POPULATION_ERROR",
        "status": "PASS" if passed else "FAIL",
        "state_contract_sha256": binding["contract_sha256"],
        "point_population_equal_run": {str(k): v for k, v in point.items()},
        "major_states": major,
        "bootstrap": outputs,
        "outer_run_resampling": False,
        "run_weighting": "equal",
    }


def _self_test() -> dict[str, Any]:
    rng = np.random.default_rng(71005)
    iid = estimate_iat(rng.normal(size=4096), dt_ns=0.01)
    constant = estimate_iat(np.ones(128), dt_ns=0.01)
    contract = {
        "schema": STATE_CONTRACT_SCHEMA,
        "contract_sha256": hashlib.sha256(b"self-test-state-contract").hexdigest(),
        "state_ids": [0, 1],
        "definition_origin": "EXTERNALLY_FROZEN_PRE_OUTPUT",
    }
    unequal = [np.zeros(100 + i * 10, dtype=np.int64) for i in range(6)]
    unequal[0][:50] = 1
    populations = _equal_run_state_populations(_state_runs(unequal, contract)[0], [0, 1])
    checks = {
        "iid_iat_positive": iid["status"] == "IAT_ESTIMATED" and iid["tau_frames"] > 0,
        "constant_not_zero": constant["status"] == "CONTINUOUS_CONSTANT_UNKNOWN"
        and constant["tau_frames"] is None,
        "unequal_lengths_equal_weight": math.isclose(populations[1], (0.5 + 0 + 0 + 0 + 0 + 0) / 6),
    }
    _require(all(checks.values()), "self_test_failed")
    return {
        "schema": SCHEMA, "self_test": "PASS", "checks": sorted(checks),
        "scientific_result": False, "trajectory_reader": False,
    }


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args(argv)
    if not args.self_test:
        parser.error("only --self-test is available; this module is not a trajectory reader")
    print(json.dumps(_self_test(), sort_keys=True, separators=(",", ":")))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
