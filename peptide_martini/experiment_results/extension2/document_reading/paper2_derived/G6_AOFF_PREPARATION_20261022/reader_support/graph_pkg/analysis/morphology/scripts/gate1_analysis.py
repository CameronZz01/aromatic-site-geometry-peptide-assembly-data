#!/usr/bin/env python3
"""Pure statistical core for the frozen morphology Gate 1 contract.

This module deliberately starts *after* measurement extraction.  It does not
read trajectories, construct association graphs, derive morphology marks, or
write the canonical evidence registry.  Its only responsibility is to turn
frozen 50 ns block summaries into explicitly scoped repeatability decisions.

Primary endpoints
-----------------
Topology
    The D/F/P occupancy composition in each 50 ns block.  P occupancy is the
    primary scalar repeatability readout, F occupancy is the aggregation
    companion, and D is retained as the compositional reference.

Morphology
    The raw kappa2 block median of the largest finite component during
    persistent-F support, followed by a median of block medians per run.
    ``arcsin(sqrt(kappa2))`` is reported only as the pre-registered scale
    sensitivity.

First passage
    Five- and ten-nanosecond dwell results are summarized as censoring-aware
    statuses.  Ordinary ICC is explicitly forbidden for this endpoint.

The ICC implementation is a one-way random-effects, absolute-agreement
single-measure estimator generalized to unequal replicate counts.  Replicates
are exchangeable independently initialized trajectories, *not* fixed raters.
Sequence bootstrap intervals resample whole sequence groups, preserving
replicate dependence within each sampled sequence.  This is not described as a
mixed-effects model.  ``statsmodels`` is optional and is not used by the
primary estimator.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
import importlib.util
import math
from numbers import Integral, Real
from typing import Any, Callable

import numpy as np


SCHEMA_VERSION = "gate1-statistical-analysis-v0.1"
BLOCK_WIDTH_NS = 50.0
MIN_ELIGIBLE_BLOCKS_PER_RUN = 3
MIN_REPLICATES_PER_SEQUENCE = 2

STRONG_ICC_MIN = 0.75
STRONG_ICC_CI_LOWER_STRICT = 0.50
PILOT_ICC_MIN = 0.50

FIRST_PASSAGE_DWELL_NS = (5.0, 10.0)
FIRST_PASSAGE_STATUSES = frozenset(
    {
        "observed",
        "left_censored",
        "right_censored",
        "not_estimable_gap",
        "not_applicable",
    }
)


class Gate1AnalysisError(ValueError):
    """Raised when an input violates the frozen statistical contract."""


@dataclass(frozen=True)
class _ICCComponents:
    icc: float
    sequence_variance: float
    within_sequence_variance: float
    ms_between: float
    ms_within: float
    effective_replicates: float


def _statsmodels_metadata() -> dict[str, Any]:
    available = importlib.util.find_spec("statsmodels") is not None
    return {
        "available": bool(available),
        "used_by_primary_estimator": False,
    }


def _replicate_model_metadata() -> dict[str, Any]:
    return {
        "replicate_interpretation": (
            "exchangeable_independently_initialized_trajectories"
        ),
        "fixed_raters": False,
        "estimator_family": "one_way_random_effects_absolute_agreement",
        "mixed_effects_model": False,
    }


def _rows(value: Iterable[Mapping[str, Any]], *, name: str) -> list[Mapping[str, Any]]:
    try:
        out = list(value)
    except TypeError as exc:
        raise Gate1AnalysisError(f"{name} must be an iterable of mappings") from exc
    if not out:
        raise Gate1AnalysisError(f"{name} must not be empty")
    if any(not isinstance(row, Mapping) for row in out):
        raise Gate1AnalysisError(f"every {name} row must be a mapping")
    return out


def _required(row: Mapping[str, Any], key: str, *, context: str) -> Any:
    if key not in row:
        raise Gate1AnalysisError(f"{context}: missing required field {key!r}")
    return row[key]


def _text(row: Mapping[str, Any], key: str, *, context: str) -> str:
    value = _required(row, key, context=context)
    if not isinstance(value, str) or not value.strip():
        raise Gate1AnalysisError(f"{context}: {key} must be a non-empty string")
    return value.strip()


def _strict_int(value: Any, *, field: str, context: str, minimum: int | None = None) -> int:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Integral):
        raise Gate1AnalysisError(f"{context}: {field} must be a strict integer")
    out = int(value)
    if minimum is not None and out < minimum:
        raise Gate1AnalysisError(f"{context}: {field} must be >= {minimum}")
    return out


def _finite_float(
    value: Any,
    *,
    field: str,
    context: str,
    lower: float | None = None,
    upper: float | None = None,
) -> float:
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, Real):
        raise Gate1AnalysisError(f"{context}: {field} must be numeric")
    out = float(value)
    if not math.isfinite(out):
        raise Gate1AnalysisError(f"{context}: {field} must be finite")
    if lower is not None and out < lower:
        raise Gate1AnalysisError(f"{context}: {field} must be >= {lower}")
    if upper is not None and out > upper:
        raise Gate1AnalysisError(f"{context}: {field} must be <= {upper}")
    return out


def _strict_bool(value: Any, *, field: str, context: str) -> bool:
    if not isinstance(value, (bool, np.bool_)):
        raise Gate1AnalysisError(f"{context}: {field} must be boolean")
    return bool(value)


def _percentile_interval(values: Sequence[float], *, alpha: float = 0.05) -> list[float] | None:
    arr = np.asarray(values, dtype=float)
    arr = arr[np.isfinite(arr)]
    if arr.size == 0:
        return None
    q = np.quantile(arr, [alpha / 2.0, 1.0 - alpha / 2.0])
    return [float(q[0]), float(q[1])]


def _icc_components(arrays: Sequence[np.ndarray]) -> _ICCComponents | None:
    """Return an unequal-n one-way absolute-agreement ICC decomposition."""

    groups = [np.asarray(arr, dtype=float) for arr in arrays]
    if len(groups) < 2 or any(arr.ndim != 1 or arr.size < 2 for arr in groups):
        return None
    if any(not np.all(np.isfinite(arr)) for arr in groups):
        return None

    sizes = np.asarray([arr.size for arr in groups], dtype=float)
    total_n = int(np.sum(sizes))
    n_groups = len(groups)
    if total_n <= n_groups:
        return None

    sums = np.asarray([float(np.sum(arr)) for arr in groups], dtype=float)
    means = sums / sizes
    grand_mean = float(np.sum(sums) / total_n)
    ss_between = float(np.sum(sizes * np.square(means - grand_mean)))
    ss_within = float(
        np.sum([np.sum(np.square(arr - mean)) for arr, mean in zip(groups, means)])
    )
    raw_scale = float(np.sum([np.sum(np.square(arr)) for arr in groups]))
    if ss_between + ss_within <= (
        16.0 * np.finfo(float).eps * max(1.0, raw_scale)
    ):
        # ICC is undefined for a numerically constant endpoint.  Do not turn
        # round-off around an identical value into an apparently precise
        # negative ICC.
        return None
    df_between = n_groups - 1
    df_within = total_n - n_groups
    if df_between <= 0 or df_within <= 0:
        return None

    ms_between = ss_between / df_between
    ms_within = ss_within / df_within
    effective_replicates = float(
        (total_n - float(np.sum(np.square(sizes))) / total_n) / df_between
    )
    if effective_replicates <= 0.0:
        return None

    denominator = ms_between + (effective_replicates - 1.0) * ms_within
    if denominator <= 0.0:
        return None
    icc = (ms_between - ms_within) / denominator
    sequence_variance = max(
        0.0, (ms_between - ms_within) / effective_replicates
    )
    return _ICCComponents(
        icc=float(icc),
        sequence_variance=float(sequence_variance),
        within_sequence_variance=float(ms_within),
        ms_between=float(ms_between),
        ms_within=float(ms_within),
        effective_replicates=effective_replicates,
    )


def _repeatability_class(
    *,
    icc: float | None,
    icc_ci: list[float] | None,
    sequence_variance_ci: list[float] | None,
) -> str:
    if icc is None or icc_ci is None or sequence_variance_ci is None:
        return "not_estimable"
    variance_excludes_zero = sequence_variance_ci[0] > 0.0
    if (
        icc >= STRONG_ICC_MIN
        and icc_ci[0] > STRONG_ICC_CI_LOWER_STRICT
        and variance_excludes_zero
    ):
        return "strong_go"
    if icc >= PILOT_ICC_MIN:
        return "pilot"
    return "no_go"


def assess_repeatability(
    groups: Mapping[str, Sequence[float]],
    *,
    n_bootstrap: int = 2000,
    random_seed: int = 20260726,
    transform: Callable[[np.ndarray], np.ndarray] | None = None,
) -> dict[str, Any]:
    """Assess sequence-level absolute agreement from run summaries.

    ``groups`` maps sequence identifiers to replicate/run summaries.  Only
    sequences already meeting the support rule should be supplied.
    """

    if isinstance(n_bootstrap, bool) or not isinstance(n_bootstrap, Integral):
        raise Gate1AnalysisError("n_bootstrap must be a strict integer")
    n_bootstrap = int(n_bootstrap)
    if n_bootstrap < 100:
        raise Gate1AnalysisError("n_bootstrap must be >= 100")
    if isinstance(random_seed, bool) or not isinstance(random_seed, Integral):
        raise Gate1AnalysisError("random_seed must be a strict integer")

    normalized: list[tuple[str, np.ndarray]] = []
    excluded: dict[str, str] = {}
    for sequence, raw_values in sorted(groups.items(), key=lambda item: str(item[0])):
        sequence_id = str(sequence)
        values = np.asarray(list(raw_values), dtype=float)
        if values.ndim != 1 or values.size < MIN_REPLICATES_PER_SEQUENCE:
            excluded[sequence_id] = "fewer_than_2_replicate_summaries"
            continue
        if not np.all(np.isfinite(values)):
            raise Gate1AnalysisError(
                f"repeatability group {sequence_id!r} contains non-finite values"
            )
        if transform is not None:
            values = np.asarray(transform(values), dtype=float)
            if values.shape != (len(raw_values),) or not np.all(np.isfinite(values)):
                raise Gate1AnalysisError(
                    f"repeatability transform failed for {sequence_id!r}"
                )
        normalized.append((sequence_id, values))

    base = _icc_components([values for _, values in normalized])
    if len(normalized) < 3 or base is None:
        return {
            "estimable": False,
            "reason": "requires_at_least_3_sequences_with_at_least_2_replicates",
            "replicate_model": _replicate_model_metadata(),
            "n_sequences": len(normalized),
            "n_run_summaries": int(sum(values.size for _, values in normalized)),
            "excluded_sequences": excluded,
            "icc_absolute_agreement": None,
            "icc_sequence_bootstrap_95ci": None,
            "sequence_variance_component": None,
            "sequence_variance_bootstrap_95ci": None,
            "classification": "not_estimable",
            "simulation_label_eligible": "no",
        }

    rng = np.random.default_rng(int(random_seed))
    arrays = [values for _, values in normalized]
    boot_icc: list[float] = []
    boot_sequence_variance: list[float] = []
    for _ in range(n_bootstrap):
        indices = rng.integers(0, len(arrays), size=len(arrays))
        sampled = [arrays[int(index)] for index in indices]
        components = _icc_components(sampled)
        if components is None:
            continue
        boot_icc.append(components.icc)
        boot_sequence_variance.append(components.sequence_variance)

    minimum_valid = max(100, int(math.ceil(0.80 * n_bootstrap)))
    if len(boot_icc) < minimum_valid:
        return {
            "estimable": False,
            "reason": "insufficient_valid_sequence_bootstrap_draws",
            "replicate_model": _replicate_model_metadata(),
            "n_sequences": len(normalized),
            "n_run_summaries": int(sum(values.size for _, values in normalized)),
            "excluded_sequences": excluded,
            "n_bootstrap_requested": n_bootstrap,
            "n_bootstrap_valid": len(boot_icc),
            "icc_absolute_agreement": base.icc,
            "icc_sequence_bootstrap_95ci": None,
            "sequence_variance_component": base.sequence_variance,
            "sequence_variance_bootstrap_95ci": None,
            "classification": "not_estimable",
            "simulation_label_eligible": "no",
        }

    icc_ci = _percentile_interval(boot_icc)
    variance_ci = _percentile_interval(boot_sequence_variance)
    classification = _repeatability_class(
        icc=base.icc,
        icc_ci=icc_ci,
        sequence_variance_ci=variance_ci,
    )
    return {
        "estimable": True,
        "reason": None,
        "estimator": "one_way_random_absolute_agreement_unbalanced",
        "replicate_model": _replicate_model_metadata(),
        "bootstrap_unit": "sequence",
        "n_sequences": len(normalized),
        "n_run_summaries": int(sum(values.size for _, values in normalized)),
        "replicate_counts": {
            sequence: int(values.size) for sequence, values in normalized
        },
        "excluded_sequences": excluded,
        "icc_absolute_agreement": base.icc,
        "icc_sequence_bootstrap_95ci": icc_ci,
        "sequence_variance_component": base.sequence_variance,
        "sequence_variance_bootstrap_95ci": variance_ci,
        "within_sequence_variance": base.within_sequence_variance,
        "ms_between": base.ms_between,
        "ms_within": base.ms_within,
        "effective_replicates": base.effective_replicates,
        "n_bootstrap_requested": n_bootstrap,
        "n_bootstrap_valid": len(boot_icc),
        "classification": classification,
        "simulation_label_eligible": (
            "yes" if classification == "strong_go" else "no"
        ),
        "thresholds": {
            "strong_icc_point_min": STRONG_ICC_MIN,
            "strong_icc_ci_lower_strictly_above": STRONG_ICC_CI_LOWER_STRICT,
            "pilot_icc_point_min": PILOT_ICC_MIN,
            "sequence_variance_ci_lower_strictly_above_zero": True,
        },
    }


def _base_identity(row: Mapping[str, Any], *, context: str) -> tuple[str, str, str, str]:
    run = _text(row, "run", context=context)
    sequence = _text(row, "sequence", context=context)
    replicate = _text(row, "replicate", context=context)
    layer = _text(row, "layer", context=context)
    return run, sequence, replicate, layer


def _normalized_time_ns(
    row: Mapping[str, Any],
    *,
    ns_field: str,
    ps_field: str,
    context: str,
    required: bool,
) -> float | None:
    """Read an ns field or its production ps counterpart without ambiguity."""

    ns_value = row.get(ns_field)
    ps_value = row.get(ps_field)
    if ns_value is None and ps_value is None:
        if required:
            raise Gate1AnalysisError(
                f"{context}: requires {ps_field!r} (production) or {ns_field!r}"
            )
        return None
    parsed_ns = (
        _finite_float(
            ns_value,
            field=ns_field,
            context=context,
            lower=0.0,
        )
        if ns_value is not None
        else None
    )
    parsed_ps_as_ns = (
        _finite_float(
            ps_value,
            field=ps_field,
            context=context,
            lower=0.0,
        )
        / 1000.0
        if ps_value is not None
        else None
    )
    if (
        parsed_ns is not None
        and parsed_ps_as_ns is not None
        and not math.isclose(parsed_ns, parsed_ps_as_ns, abs_tol=1e-9)
    ):
        raise Gate1AnalysisError(
            f"{context}: inconsistent {ns_field}/{ps_field} values"
        )
    return parsed_ns if parsed_ns is not None else parsed_ps_as_ns


def analyze_topology_occupancy(
    block_rows: Iterable[Mapping[str, Any]],
    *,
    layer: str = "main",
    expected_blocks_per_run: int = 6,
    n_bootstrap: int = 2000,
    random_seed: int = 20260726,
) -> dict[str, Any]:
    """Analyze the frozen 50 ns D/F/P occupancy composition endpoint."""

    rows = _rows(block_rows, name="topology block rows")
    expected_blocks_per_run = _strict_int(
        expected_blocks_per_run,
        field="expected_blocks_per_run",
        context="topology",
        minimum=1,
    )
    if not isinstance(layer, str) or not layer:
        raise Gate1AnalysisError("layer must be a non-empty string")

    run_blocks: dict[str, dict[int, dict[str, Any]]] = defaultdict(dict)
    run_identity: dict[str, tuple[str, str, str]] = {}
    n_other_layer = 0
    for row_number, row in enumerate(rows):
        context = f"topology row {row_number}"
        run, sequence, replicate, row_layer = _base_identity(row, context=context)
        if row_layer != layer:
            n_other_layer += 1
            continue
        identity = (sequence, replicate, row_layer)
        if run in run_identity and run_identity[run] != identity:
            raise Gate1AnalysisError(f"{context}: inconsistent identity for run {run!r}")
        run_identity[run] = identity
        block_index = _strict_int(
            _required(row, "block_index", context=context),
            field="block_index",
            context=context,
            minimum=0,
        )
        if block_index in run_blocks[run]:
            raise Gate1AnalysisError(
                f"{context}: duplicate run/layer/block key {(run, row_layer, block_index)!r}"
            )
        if "block_width_ns" in row:
            width = _finite_float(
                row["block_width_ns"],
                field="block_width_ns",
                context=context,
                lower=0.0,
            )
            if not math.isclose(width, BLOCK_WIDTH_NS, abs_tol=1e-12):
                raise Gate1AnalysisError(
                    f"{context}: block_width_ns must equal frozen 50 ns"
                )
        computable = _strict_bool(
            row.get("computable", True),
            field="computable",
            context=context,
        )
        parsed: dict[str, Any] = {
            "computable": computable,
            "reason": row.get("computability_reason"),
        }
        if computable:
            fractions = {
                state: _finite_float(
                    _required(row, f"fraction_{state}", context=context),
                    field=f"fraction_{state}",
                    context=context,
                    lower=0.0,
                    upper=1.0,
                )
                for state in ("D", "F", "P")
            }
            if not math.isclose(sum(fractions.values()), 1.0, abs_tol=1e-8):
                raise Gate1AnalysisError(
                    f"{context}: D/F/P fractions must sum to 1 within 1e-8"
                )
            parsed.update(fractions)
        run_blocks[run][block_index] = parsed

    if not run_blocks:
        raise Gate1AnalysisError(f"no topology rows found for layer {layer!r}")

    expected_indices = set(range(expected_blocks_per_run))
    replicate_runs: dict[tuple[str, str], str] = {}
    for run, (sequence, replicate, _) in sorted(run_identity.items()):
        key = (sequence, replicate)
        previous = replicate_runs.get(key)
        if previous is not None and previous != run:
            raise Gate1AnalysisError(
                f"sequence/replicate {key!r} maps to multiple runs: "
                f"{previous!r}, {run!r}"
            )
        replicate_runs[key] = run
    run_summaries: list[dict[str, Any]] = []
    measurement_reasons: Counter[str] = Counter()
    for run in sorted(run_blocks):
        blocks = run_blocks[run]
        if set(blocks) != expected_indices:
            raise Gate1AnalysisError(
                f"run {run!r}: block indices must be exactly "
                f"{sorted(expected_indices)}, got {sorted(blocks)}"
            )
        sequence, replicate, row_layer = run_identity[run]
        computable = [block for block in blocks.values() if block["computable"]]
        for block in blocks.values():
            if not block["computable"]:
                measurement_reasons[str(block.get("reason") or "unspecified")] += 1
        eligible = len(computable) == expected_blocks_per_run
        summary: dict[str, Any] = {
            "run": run,
            "sequence": sequence,
            "replicate": replicate,
            "layer": row_layer,
            "n_blocks": len(blocks),
            "n_computable_blocks": len(computable),
            "repeatability_eligible": eligible,
            "ineligibility_reason": None if eligible else "noncomputable_block",
        }
        if eligible:
            for state in ("D", "F", "P"):
                summary[f"fraction_{state}_run_mean"] = float(
                    np.mean([block[state] for block in computable])
                )
        run_summaries.append(summary)

    eligible_by_sequence: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for summary in run_summaries:
        if summary["repeatability_eligible"]:
            eligible_by_sequence[summary["sequence"]].append(summary)
    supported: dict[str, list[dict[str, Any]]] = {}
    unsupported_sequences: dict[str, str] = {}
    for sequence in sorted({identity[0] for identity in run_identity.values()}):
        values = eligible_by_sequence.get(sequence, [])
        if (
            len({value["replicate"] for value in values})
            >= MIN_REPLICATES_PER_SEQUENCE
        ):
            supported[sequence] = values
        else:
            unsupported_sequences[sequence] = (
                "fewer_than_2_repeatability_eligible_replicates"
            )
    p_groups = {
        sequence: [value["fraction_P_run_mean"] for value in values]
        for sequence, values in supported.items()
    }
    f_groups = {
        sequence: [value["fraction_F_run_mean"] for value in values]
        for sequence, values in supported.items()
    }
    p_repeatability = assess_repeatability(
        p_groups, n_bootstrap=n_bootstrap, random_seed=random_seed
    )
    f_repeatability = assess_repeatability(
        f_groups, n_bootstrap=n_bootstrap, random_seed=random_seed + 1
    )
    total_blocks = len(run_summaries) * expected_blocks_per_run
    computable_blocks = sum(
        summary["n_computable_blocks"] for summary in run_summaries
    )
    return {
        "schema": SCHEMA_VERSION,
        "endpoint": "D_F_P_occupancy_composition_by_50ns_block",
        "layer": layer,
        "block_width_ns": BLOCK_WIDTH_NS,
        "primary_scalar_readout": "P_occupancy",
        "aggregation_companion": "F_occupancy",
        "compositional_reference": "D_occupancy",
        "measurement_computability": {
            "n_runs": len(run_summaries),
            "n_blocks": total_blocks,
            "n_computable_blocks": computable_blocks,
            "block_support_fraction": computable_blocks / total_blocks,
            "noncomputable_reason_counts": dict(sorted(measurement_reasons.items())),
            "n_rows_ignored_other_layers": n_other_layer,
        },
        "repeatability_layer": {
            "minimum_replicates_per_sequence": MIN_REPLICATES_PER_SEQUENCE,
            "supported_sequences": sorted(supported),
            "unsupported_sequences": unsupported_sequences,
            "n_supported_sequences": len(supported),
            "P_occupancy_primary": p_repeatability,
            "F_occupancy_companion": f_repeatability,
        },
        "run_summaries": run_summaries,
        "simulation_label_eligible": p_repeatability[
            "simulation_label_eligible"
        ],
        "eligibility_scope": "topology_P_occupancy_primary",
        "canonical_task_eligible_untouched": True,
        "software": {
            "primary_estimator": "numpy_closed_form",
            "statsmodels": _statsmodels_metadata(),
        },
    }


def summarize_first_passage_status(
    event_rows: Iterable[Mapping[str, Any]],
) -> dict[str, Any]:
    """Summarize 5/10 ns first-passage statuses without ordinary ICC."""

    rows = _rows(event_rows, name="first-passage rows")
    seen: set[tuple[str, str, str, float]] = set()
    groups: dict[tuple[str, str, float], Counter[str]] = defaultdict(Counter)
    details: list[dict[str, Any]] = []
    for row_number, row in enumerate(rows):
        context = f"first-passage row {row_number}"
        run, sequence, replicate, layer = _base_identity(row, context=context)
        target = _text(row, "target_state", context=context)
        if target not in {"F", "P"}:
            raise Gate1AnalysisError(f"{context}: target_state must be F or P")
        dwell_ns = _normalized_time_ns(
            row,
            ns_field="dwell_ns",
            ps_field="dwell_ps",
            context=context,
            required=True,
        )
        if dwell_ns is None:  # defensive; required=True already fails above
            raise Gate1AnalysisError(f"{context}: missing dwell time")
        if dwell_ns not in FIRST_PASSAGE_DWELL_NS:
            raise Gate1AnalysisError(
                f"{context}: dwell_ns must be one of {FIRST_PASSAGE_DWELL_NS}"
            )
        status = _text(row, "event_status", context=context)
        if status not in FIRST_PASSAGE_STATUSES:
            raise Gate1AnalysisError(
                f"{context}: unsupported censoring status {status!r}"
            )
        key = (run, layer, target, dwell_ns)
        if key in seen:
            raise Gate1AnalysisError(
                f"{context}: duplicate run/target/dwell key {key!r}"
            )
        seen.add(key)
        event_time_ns = _normalized_time_ns(
            row,
            ns_field="event_time_ns",
            ps_field="onset_time_ps",
            context=context,
            required=status == "observed",
        )
        if status != "observed" and event_time_ns is not None:
            raise Gate1AnalysisError(
                f"{context}: censored/non-applicable event must not be assigned "
                "a pseudo onset/event time"
            )
        groups[(layer, target, dwell_ns)][status] += 1
        details.append(
            {
                "run": run,
                "sequence": sequence,
                "replicate": replicate,
                "layer": layer,
                "target_state": target,
                "dwell_ns": dwell_ns,
                "dwell_ps": int(round(dwell_ns * 1000.0)),
                "event_status": status,
                "event_time_ns": event_time_ns,
                "onset_time_ps": (
                    int(round(event_time_ns * 1000.0))
                    if event_time_ns is not None
                    else None
                ),
            }
        )

    summaries = []
    for (layer, target, dwell_ns), counts in sorted(groups.items()):
        total = sum(counts.values())
        summaries.append(
            {
                "layer": layer,
                "target_state": target,
                "dwell_ns": dwell_ns,
                "n_runs": total,
                "status_counts": {
                    status: int(counts.get(status, 0))
                    for status in sorted(FIRST_PASSAGE_STATUSES)
                },
                "observed_fraction_descriptive": counts.get("observed", 0) / total,
            }
        )
    return {
        "schema": SCHEMA_VERSION,
        "endpoint": "censoring_aware_first_passage_status",
        "primary_dwell_ns": 5.0,
        "sensitivity_dwell_ns": 10.0,
        "ordinary_icc_permitted": False,
        "ordinary_icc_computed": False,
        "summaries": summaries,
        "event_rows": details,
        "simulation_label_eligible": "not_assessed_secondary_status_only",
        "canonical_task_eligible_untouched": True,
    }


def _arcsin_sqrt(values: np.ndarray) -> np.ndarray:
    if np.any((values < 0.0) | (values > 1.0)):
        raise Gate1AnalysisError("kappa2 transform received value outside [0, 1]")
    return np.arcsin(np.sqrt(values))


def analyze_kappa2_marks(
    frame_rows: Iterable[Mapping[str, Any]],
    *,
    layer: str = "main",
    expected_blocks_per_run: int = 6,
    min_eligible_blocks_per_run: int = MIN_ELIGIBLE_BLOCKS_PER_RUN,
    min_replicates_per_sequence: int = MIN_REPLICATES_PER_SEQUENCE,
    n_bootstrap: int = 2000,
    random_seed: int = 20260726,
    representation_direction_consistent: bool | None = None,
) -> dict[str, Any]:
    """Analyze persistent-F largest-finite-component raw kappa2 marks.

    One input row represents the selected-component status for one sampled
    frame.  A row contributes a mark only when all of the following are true:
    persistent state F, finite component, largest finite component, and
    measurement eligible.  Unsupported and noncomputable rows are retained in
    the measurement layer and are never imputed.
    """

    rows = _rows(frame_rows, name="kappa2 mark frame rows")
    expected_blocks_per_run = _strict_int(
        expected_blocks_per_run,
        field="expected_blocks_per_run",
        context="kappa2",
        minimum=1,
    )
    min_eligible_blocks_per_run = _strict_int(
        min_eligible_blocks_per_run,
        field="min_eligible_blocks_per_run",
        context="kappa2",
        minimum=1,
    )
    min_replicates_per_sequence = _strict_int(
        min_replicates_per_sequence,
        field="min_replicates_per_sequence",
        context="kappa2",
        minimum=2,
    )
    if min_eligible_blocks_per_run > expected_blocks_per_run:
        raise Gate1AnalysisError(
            "min_eligible_blocks_per_run cannot exceed expected_blocks_per_run"
        )
    if not isinstance(layer, str) or not layer:
        raise Gate1AnalysisError("layer must be a non-empty string")
    if representation_direction_consistent is not None:
        representation_direction_consistent = _strict_bool(
            representation_direction_consistent,
            field="representation_direction_consistent",
            context="kappa2",
        )

    run_blocks: dict[str, dict[int, list[dict[str, Any]]]] = defaultdict(
        lambda: defaultdict(list)
    )
    run_identity: dict[str, tuple[str, str, str]] = {}
    frame_keys: set[tuple[str, str, int]] = set()
    n_other_layer = 0
    for row_number, row in enumerate(rows):
        context = f"kappa2 frame row {row_number}"
        run, sequence, replicate, row_layer = _base_identity(row, context=context)
        if row_layer != layer:
            n_other_layer += 1
            continue
        identity = (sequence, replicate, row_layer)
        if run in run_identity and run_identity[run] != identity:
            raise Gate1AnalysisError(f"{context}: inconsistent identity for run {run!r}")
        run_identity[run] = identity
        frame_index = _strict_int(
            _required(row, "frame_index", context=context),
            field="frame_index",
            context=context,
            minimum=0,
        )
        frame_key = (run, row_layer, frame_index)
        if frame_key in frame_keys:
            raise Gate1AnalysisError(f"{context}: duplicate frame key {frame_key!r}")
        frame_keys.add(frame_key)
        block_index = _strict_int(
            _required(row, "block_index", context=context),
            field="block_index",
            context=context,
            minimum=0,
        )
        if block_index >= expected_blocks_per_run:
            raise Gate1AnalysisError(
                f"{context}: block_index outside frozen run support"
            )
        persistent_state = _text(row, "persistent_state", context=context)
        if persistent_state not in {"D", "F", "P"}:
            raise Gate1AnalysisError(
                f"{context}: persistent_state must be D, F, or P"
            )
        finite = _strict_bool(
            _required(row, "component_is_finite", context=context),
            field="component_is_finite",
            context=context,
        )
        largest = _strict_bool(
            _required(row, "is_largest_finite_component", context=context),
            field="is_largest_finite_component",
            context=context,
        )
        measurement_eligible = _strict_bool(
            _required(row, "measurement_eligible", context=context),
            field="measurement_eligible",
            context=context,
        )
        candidate = persistent_state == "F" and finite and largest
        kappa2 = row.get("kappa2_raw")
        if candidate and measurement_eligible:
            kappa2 = _finite_float(
                kappa2,
                field="kappa2_raw",
                context=context,
                lower=0.0,
                upper=1.0,
            )
        elif kappa2 is not None:
            raise Gate1AnalysisError(
                f"{context}: unsupported/ineligible frame must not carry kappa2_raw"
            )
        run_blocks[run][block_index].append(
            {
                "frame_index": frame_index,
                "persistent_state": persistent_state,
                "candidate": candidate,
                "measurement_eligible": measurement_eligible,
                "measurement_reason": row.get("measurement_reason"),
                "kappa2_raw": kappa2,
            }
        )

    if not run_blocks:
        raise Gate1AnalysisError(f"no kappa2 rows found for layer {layer!r}")

    replicate_runs: dict[tuple[str, str], str] = {}
    for run, (sequence, replicate, _) in sorted(run_identity.items()):
        key = (sequence, replicate)
        previous = replicate_runs.get(key)
        if previous is not None and previous != run:
            raise Gate1AnalysisError(
                f"sequence/replicate {key!r} maps to multiple runs: "
                f"{previous!r}, {run!r}"
            )
        replicate_runs[key] = run

    block_summaries: list[dict[str, Any]] = []
    run_summaries: list[dict[str, Any]] = []
    measurement_reasons: Counter[str] = Counter()
    n_candidate_frames = 0
    n_eligible_frames = 0
    for run in sorted(run_blocks):
        sequence, replicate, row_layer = run_identity[run]
        blocks = run_blocks[run]
        missing = sorted(set(range(expected_blocks_per_run)) - set(blocks))
        eligible_block_values: list[float] = []
        for block_index in range(expected_blocks_per_run):
            block_rows = blocks.get(block_index, [])
            candidates = [row for row in block_rows if row["candidate"]]
            eligible = [
                row
                for row in candidates
                if row["measurement_eligible"] and row["kappa2_raw"] is not None
            ]
            n_candidate_frames += len(candidates)
            n_eligible_frames += len(eligible)
            for row in candidates:
                if not row["measurement_eligible"]:
                    measurement_reasons[
                        str(row.get("measurement_reason") or "unspecified")
                    ] += 1
            if eligible:
                value = float(np.median([row["kappa2_raw"] for row in eligible]))
                status = "eligible"
                eligible_block_values.append(value)
            elif candidates:
                value = None
                status = "measurement_ineligible"
            else:
                value = None
                status = (
                    "missing_block_rows"
                    if block_index in missing
                    else "no_persistent_F_largest_finite_support"
                )
            block_summaries.append(
                {
                    "run": run,
                    "sequence": sequence,
                    "replicate": replicate,
                    "layer": row_layer,
                    "block_index": block_index,
                    "n_frame_rows": len(block_rows),
                    "n_candidate_frames": len(candidates),
                    "n_measurement_eligible_frames": len(eligible),
                    "measurement_status": status,
                    "kappa2_raw_block_median": value,
                }
            )
        run_eligible = (
            len(eligible_block_values) >= min_eligible_blocks_per_run
        )
        run_summaries.append(
            {
                "run": run,
                "sequence": sequence,
                "replicate": replicate,
                "layer": row_layer,
                "n_expected_blocks": expected_blocks_per_run,
                "n_eligible_blocks": len(eligible_block_values),
                "repeatability_eligible": run_eligible,
                "ineligibility_reason": (
                    None
                    if run_eligible
                    else "fewer_than_3_eligible_blocks"
                ),
                "kappa2_raw_run_median": (
                    float(np.median(eligible_block_values))
                    if run_eligible
                    else None
                ),
            }
        )

    candidate_by_sequence: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for summary in run_summaries:
        if summary["repeatability_eligible"]:
            candidate_by_sequence[summary["sequence"]].append(summary)
    supported: dict[str, list[dict[str, Any]]] = {}
    unsupported_sequences: dict[str, str] = {}
    all_sequences = sorted({identity[0] for identity in run_identity.values()})
    for sequence in all_sequences:
        values = candidate_by_sequence.get(sequence, [])
        if (
            len({value["replicate"] for value in values})
            >= min_replicates_per_sequence
        ):
            supported[sequence] = values
        else:
            unsupported_sequences[sequence] = "fewer_than_2_eligible_replicates"

    raw_groups = {
        sequence: [value["kappa2_raw_run_median"] for value in values]
        for sequence, values in supported.items()
    }
    raw_repeatability = assess_repeatability(
        raw_groups,
        n_bootstrap=n_bootstrap,
        random_seed=random_seed,
    )
    transform_repeatability = assess_repeatability(
        raw_groups,
        n_bootstrap=n_bootstrap,
        random_seed=random_seed + 1,
        transform=_arcsin_sqrt,
    )
    statistical_core_eligible = (
        raw_repeatability["simulation_label_eligible"] == "yes"
    )
    if not statistical_core_eligible:
        simulation_label_eligible = "no"
    elif representation_direction_consistent is None:
        simulation_label_eligible = "pending_representation_sensitivity"
    elif representation_direction_consistent:
        simulation_label_eligible = "yes"
    else:
        simulation_label_eligible = "no"
    sequence_summaries = [
        {
            "sequence": sequence,
            "n_eligible_replicates": len(values),
            "kappa2_raw_sequence_median": float(
                np.median([value["kappa2_raw_run_median"] for value in values])
            ),
        }
        for sequence, values in sorted(supported.items())
    ]
    total_frames = sum(len(values) for blocks in run_blocks.values() for values in blocks.values())
    return {
        "schema": SCHEMA_VERSION,
        "endpoint": "persistent_F_largest_finite_component_kappa2",
        "layer": layer,
        "block_width_ns": BLOCK_WIDTH_NS,
        "block_summary": "median_of_measurement_eligible_frames",
        "run_summary": "median_of_eligible_block_medians",
        "primary_scale": "raw_kappa2",
        "pre_registered_scale_sensitivity": "arcsin_sqrt_kappa2",
        "measurement_computability": {
            "n_frame_rows": total_frames,
            "n_candidate_persistent_F_largest_finite_frames": n_candidate_frames,
            "n_measurement_eligible_frames": n_eligible_frames,
            "candidate_measurement_support_fraction": (
                n_eligible_frames / n_candidate_frames
                if n_candidate_frames
                else None
            ),
            "measurement_ineligible_reason_counts": dict(
                sorted(measurement_reasons.items())
            ),
            "n_rows_ignored_other_layers": n_other_layer,
            "structural_absence_is_not_measurement_failure": True,
        },
        "repeatability_layer": {
            "minimum_eligible_blocks_per_run": min_eligible_blocks_per_run,
            "minimum_replicates_per_sequence": min_replicates_per_sequence,
            "supported_sequences": sorted(supported),
            "unsupported_sequences": unsupported_sequences,
            "raw_scale_primary": raw_repeatability,
            "arcsin_sqrt_scale_sensitivity": transform_repeatability,
            "sensitivity_does_not_replace_primary": True,
        },
        "block_summaries": block_summaries,
        "run_summaries": run_summaries,
        "sequence_summaries": sequence_summaries,
        "representation_sensitivity_gate": {
            "comparison": (
                "mass_weighted_primary_vs_equal_bead_centroid_sequence_effect_direction"
            ),
            "direction_consistent": representation_direction_consistent,
            "status": (
                "pending"
                if representation_direction_consistent is None
                else ("pass" if representation_direction_consistent else "fail")
            ),
            "evaluated_by": "reducer_or_wrapper",
        },
        "statistical_core_label_eligible": (
            "yes" if statistical_core_eligible else "no"
        ),
        "simulation_label_eligible": simulation_label_eligible,
        "eligibility_scope": (
            "persistent_F_largest_finite_component_raw_kappa2_repeatability"
        ),
        "canonical_task_eligible_untouched": True,
        "software": {
            "primary_estimator": "numpy_closed_form",
            "statsmodels": _statsmodels_metadata(),
        },
    }


def analyze_gate1(
    *,
    topology_block_rows: Iterable[Mapping[str, Any]],
    first_passage_rows: Iterable[Mapping[str, Any]],
    kappa2_frame_rows: Iterable[Mapping[str, Any]],
    n_bootstrap: int = 2000,
    random_seed: int = 20260726,
    representation_direction_consistent: bool | None = None,
) -> dict[str, Any]:
    """Run the three frozen Gate 1 statistical summaries without file I/O."""

    topology = analyze_topology_occupancy(
        topology_block_rows,
        n_bootstrap=n_bootstrap,
        random_seed=random_seed,
    )
    first_passage = summarize_first_passage_status(first_passage_rows)
    marks = analyze_kappa2_marks(
        kappa2_frame_rows,
        n_bootstrap=n_bootstrap,
        random_seed=random_seed + 2,
        representation_direction_consistent=representation_direction_consistent,
    )
    return {
        "schema": SCHEMA_VERSION,
        "topology": topology,
        "first_passage": first_passage,
        "morphology_marks": marks,
        "simulation_label_eligible": {
            "topology": topology["simulation_label_eligible"],
            "morphology_marks": marks["simulation_label_eligible"],
        },
        "canonical_task_eligible_untouched": True,
    }


__all__ = [
    "BLOCK_WIDTH_NS",
    "Gate1AnalysisError",
    "MIN_ELIGIBLE_BLOCKS_PER_RUN",
    "MIN_REPLICATES_PER_SEQUENCE",
    "SCHEMA_VERSION",
    "analyze_gate1",
    "analyze_kappa2_marks",
    "analyze_topology_occupancy",
    "assess_repeatability",
    "summarize_first_passage_status",
]
