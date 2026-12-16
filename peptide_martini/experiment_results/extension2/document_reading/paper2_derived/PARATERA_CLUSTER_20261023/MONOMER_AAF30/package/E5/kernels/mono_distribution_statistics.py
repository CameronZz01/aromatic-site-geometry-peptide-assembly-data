#!/usr/bin/env python3
"""Distribution statistics for the planned mono-peptide AA/CG comparison.

This module deliberately starts *after* trajectory decoding and IAT/block-size
selection.  It accepts encoded bin indices or already-normalized probability
vectors.  It does not read trajectories, estimate IAT, decide whether sampling
is valid, or claim simultaneous confidence across several readouts.

The bootstrap keeps every physical run in the analysis, gives runs equal
weight even when their frame counts differ, and resamples only within each run
with circular moving blocks.  Columns of an encoded frame vector share the
same resampled indices, while the two configurations use independent random
streams.  The returned envelope is an approximate marginal Monte Carlo
envelope, not an exact confidence interval.
"""

from __future__ import annotations

import argparse
import json
import math
from collections.abc import Sequence
from typing import Any

import numpy as np


SCHEMA = "mono-aa-cg-centered-circular-block-bootstrap-v0.1"
QUANTILE = 0.95
PRECISION_RADIUS_THRESHOLD = 0.05
MIN_BOOTSTRAP_REPLICATES = 20


class MonoDistributionStatisticsError(ValueError):
    """Raised when an input violates the frozen statistical interface."""


def _strict_positive_int(value: object, name: str) -> int:
    if type(value) is not int or value <= 0:
        raise MonoDistributionStatisticsError(f"{name}_must_be_positive_int")
    return value


def _unit_interval(value: object, name: str) -> float:
    if isinstance(value, (bool, np.bool_)):
        raise MonoDistributionStatisticsError(f"{name}_must_be_finite_unit_float")
    try:
        out = float(value)
    except (TypeError, ValueError) as exc:
        raise MonoDistributionStatisticsError(
            f"{name}_must_be_finite_unit_float"
        ) from exc
    if not math.isfinite(out) or not 0.0 <= out <= 1.0:
        raise MonoDistributionStatisticsError(f"{name}_must_be_finite_unit_float")
    return out


def _finite_nonnegative(value: object, name: str) -> float:
    if isinstance(value, (bool, np.bool_)):
        raise MonoDistributionStatisticsError(f"{name}_must_be_finite_nonnegative")
    try:
        out = float(value)
    except (TypeError, ValueError) as exc:
        raise MonoDistributionStatisticsError(
            f"{name}_must_be_finite_nonnegative"
        ) from exc
    if not math.isfinite(out) or out < 0.0:
        raise MonoDistributionStatisticsError(f"{name}_must_be_finite_nonnegative")
    return out


def validate_frequency_vector(
    frequency: object,
    *,
    name: str = "frequency",
    atol: float = 1e-10,
) -> np.ndarray:
    """Validate a finite, non-negative, normalized one-dimensional vector.

    The function does not silently normalize an input.  A frequency vector is
    evidence and must already sum to one within the declared numerical
    tolerance.
    """

    if isinstance(atol, (bool, np.bool_)):
        raise MonoDistributionStatisticsError("atol_must_be_finite_nonnegative")
    try:
        tol = float(atol)
    except (TypeError, ValueError) as exc:
        raise MonoDistributionStatisticsError(
            "atol_must_be_finite_nonnegative"
        ) from exc
    if not math.isfinite(tol) or tol < 0.0:
        raise MonoDistributionStatisticsError("atol_must_be_finite_nonnegative")

    try:
        vector = np.asarray(frequency, dtype=float)
    except (TypeError, ValueError) as exc:
        raise MonoDistributionStatisticsError(f"{name}_not_numeric") from exc
    if vector.ndim != 1 or vector.size == 0:
        raise MonoDistributionStatisticsError(f"{name}_must_be_nonempty_1d")
    if not np.all(np.isfinite(vector)):
        raise MonoDistributionStatisticsError(f"{name}_contains_nonfinite")
    if np.any(vector < 0.0):
        raise MonoDistributionStatisticsError(f"{name}_contains_negative")
    total = float(np.sum(vector, dtype=float))
    if not math.isclose(total, 1.0, rel_tol=0.0, abs_tol=tol):
        raise MonoDistributionStatisticsError(f"{name}_not_normalized")
    return vector.copy()


def _normalize_n_bins(n_bins: object, n_components: int) -> tuple[int, ...]:
    if type(n_bins) is int:
        bins = (_strict_positive_int(n_bins, "n_bins"),)
    else:
        if isinstance(n_bins, (str, bytes)) or not isinstance(n_bins, Sequence):
            raise MonoDistributionStatisticsError("n_bins_shape_invalid")
        bins = tuple(
            _strict_positive_int(value, f"n_bins[{index}]")
            for index, value in enumerate(n_bins)
        )
    if len(bins) != n_components:
        raise MonoDistributionStatisticsError("n_bins_component_count_mismatch")
    return bins


def _normalize_encoded_runs(
    runs: object,
    *,
    n_bins: object,
    expected_run_count: int | None,
    name: str,
) -> tuple[list[np.ndarray], tuple[int, ...]]:
    if isinstance(runs, (str, bytes)) or not isinstance(runs, Sequence) or not runs:
        raise MonoDistributionStatisticsError(f"{name}_must_be_nonempty_sequence")
    if expected_run_count is not None:
        expected = _strict_positive_int(expected_run_count, "expected_run_count")
        if len(runs) != expected:
            raise MonoDistributionStatisticsError(f"{name}_run_count_ne_expected")

    normalized: list[np.ndarray] = []
    n_components: int | None = None
    for run_index, raw_run in enumerate(runs):
        try:
            array = np.asarray(raw_run)
        except (TypeError, ValueError) as exc:
            raise MonoDistributionStatisticsError(
                f"{name}[{run_index}]_cannot_encode"
            ) from exc
        if array.ndim == 1:
            array = array[:, np.newaxis]
        if array.ndim != 2 or array.shape[0] == 0 or array.shape[1] == 0:
            raise MonoDistributionStatisticsError(
                f"{name}[{run_index}]_must_be_nonempty_frames_by_components"
            )
        if array.dtype.kind not in "iu" or array.dtype.kind == "b":
            raise MonoDistributionStatisticsError(
                f"{name}[{run_index}]_bin_indices_must_be_integer"
            )
        if n_components is None:
            n_components = int(array.shape[1])
        elif array.shape[1] != n_components:
            raise MonoDistributionStatisticsError(f"{name}_component_count_mismatch")
        normalized.append(array.astype(np.int64, copy=False))

    assert n_components is not None
    bins = _normalize_n_bins(n_bins, n_components)
    for run_index, array in enumerate(normalized):
        for component_index, count in enumerate(bins):
            column = array[:, component_index]
            if np.any(column < 0) or np.any(column >= count):
                # Invalid frames are a hard failure.  They are never dropped.
                raise MonoDistributionStatisticsError(
                    f"{name}[{run_index}]_component[{component_index}]_invalid_bin"
                )
    return normalized, bins


def _equal_run_histograms(
    runs: Sequence[np.ndarray], n_bins: Sequence[int]
) -> list[np.ndarray]:
    histograms: list[np.ndarray] = []
    for component_index, count in enumerate(n_bins):
        per_run = []
        for run in runs:
            counts = np.bincount(
                run[:, component_index], minlength=count
            ).astype(float)
            per_run.append(counts / float(run.shape[0]))
        histograms.append(np.mean(np.stack(per_run, axis=0), axis=0))
    return histograms


def equal_run_histogram(
    encoded_runs: object,
    *,
    n_bins: int,
    expected_run_count: int | None = None,
) -> np.ndarray:
    """Return a deterministic equal-run histogram for one encoded readout.

    Every run is first normalized by its own frame count; the resulting run
    histograms are then averaged.  Therefore a longer run never receives more
    weight merely because it contains more stored microframes.
    """

    runs, bins = _normalize_encoded_runs(
        encoded_runs,
        n_bins=n_bins,
        expected_run_count=expected_run_count,
        name="encoded_runs",
    )
    if len(bins) != 1:
        raise MonoDistributionStatisticsError("equal_run_histogram_requires_1d")
    return _equal_run_histograms(runs, bins)[0]


def total_variation_distance(p: object, q: object) -> float:
    """Return ``0.5 * ||p-q||_1`` for two validated frequency vectors."""

    left = validate_frequency_vector(p, name="p")
    right = validate_frequency_vector(q, name="q")
    if left.shape != right.shape:
        raise MonoDistributionStatisticsError("frequency_shape_mismatch")
    return float(0.5 * np.sum(np.abs(left - right), dtype=float))


def classify_probability_vectors(
    p_x: object,
    p_y: object,
    *,
    radius: object,
    delta: object,
    sampling_valid: bool,
) -> dict[str, Any]:
    """Classify a TVD envelope without conflating sampling and precision.

    ``sampling_valid=False`` always yields ``unknown``.  When sampling is
    valid, compatibility is concluded only if the upper envelope is at most
    ``delta``; incompatibility is concluded only if the lower envelope is
    strictly above ``delta``.  A radius above 0.05 is reported separately and
    does not erase a strong compatible or incompatible result.
    """

    if type(sampling_valid) is not bool:
        raise MonoDistributionStatisticsError("sampling_valid_must_be_bool")
    # The triangle-bound noise statistic can exceed one even though TVD itself
    # cannot.  Keep the observed radius and clip only the resulting envelope.
    r = _finite_nonnegative(radius, "radius")
    threshold = _unit_interval(delta, "delta")
    d_hat = total_variation_distance(p_x, p_y)
    lower = max(0.0, d_hat - r)
    upper = min(1.0, d_hat + r)
    if not sampling_valid:
        classification = "unknown"
    elif upper <= threshold:
        classification = "compatible"
    elif lower > threshold:
        classification = "incompatible"
    else:
        classification = "borderline"
    return {
        "d_hat": d_hat,
        "radius": r,
        "lower": lower,
        "upper": upper,
        "delta": threshold,
        "sampling_valid": sampling_valid,
        "classification": classification,
        "precision_radius_gt_0_05": r > PRECISION_RADIUS_THRESHOLD,
    }


def _sampling_valid_vector(value: object, n_components: int) -> tuple[bool, ...]:
    if type(value) is bool:
        return (value,) * n_components
    if isinstance(value, (str, bytes)) or not isinstance(value, Sequence):
        raise MonoDistributionStatisticsError("sampling_valid_shape_invalid")
    output = tuple(value)
    if len(output) != n_components or any(type(item) is not bool for item in output):
        raise MonoDistributionStatisticsError("sampling_valid_shape_invalid")
    return output


def _circular_moving_block_sample(
    run: np.ndarray, *, bmax: int, rng: np.random.Generator
) -> np.ndarray:
    n_frames = int(run.shape[0])
    n_drawn_blocks = math.ceil(n_frames / bmax)
    starts = rng.integers(0, n_frames, size=n_drawn_blocks)
    offsets = np.arange(bmax, dtype=np.int64)
    indices = (starts[:, np.newaxis] + offsets[np.newaxis, :]) % n_frames
    return run[indices.reshape(-1)[:n_frames], :]


def centered_circular_block_bootstrap_tvd(
    config_x_runs: object,
    config_y_runs: object,
    *,
    n_bins: int | Sequence[int],
    bmax: int,
    min_blocks_per_run: int,
    n_bootstrap: int,
    seed: int,
    delta: float,
    sampling_valid: bool | Sequence[bool],
    expected_run_count: int = 6,
) -> dict[str, Any]:
    """Compare marginal distributions using a centered block bootstrap.

    Each run may be an ``(n_frames,)`` integer vector or an
    ``(n_frames, n_components)`` integer matrix.  A row is a joint frame
    vector: all columns share the same circular-block resampling indices.
    Marginal TVD envelopes are then reported component by component; no joint
    or multiplicity-adjusted confidence claim is made.

    ``bmax`` and ``min_blocks_per_run`` are caller-supplied.  The module never
    guesses an IAT or a block length.  The adequacy gate uses
    ``floor(n_frames / bmax)`` for each physical run.
    """

    block_length = _strict_positive_int(bmax, "bmax")
    minimum_blocks = _strict_positive_int(
        min_blocks_per_run, "min_blocks_per_run"
    )
    replicates = _strict_positive_int(n_bootstrap, "n_bootstrap")
    if replicates < MIN_BOOTSTRAP_REPLICATES:
        raise MonoDistributionStatisticsError("n_bootstrap_below_minimum_20")
    if type(seed) is not int or seed < 0:
        raise MonoDistributionStatisticsError("seed_must_be_nonnegative_int")
    expected = _strict_positive_int(expected_run_count, "expected_run_count")

    x_runs, bins_x = _normalize_encoded_runs(
        config_x_runs,
        n_bins=n_bins,
        expected_run_count=expected,
        name="config_x_runs",
    )
    y_runs, bins_y = _normalize_encoded_runs(
        config_y_runs,
        n_bins=n_bins,
        expected_run_count=expected,
        name="config_y_runs",
    )
    if bins_x != bins_y:
        raise MonoDistributionStatisticsError("config_n_bins_mismatch")
    bins = bins_x
    sampling = _sampling_valid_vector(sampling_valid, len(bins))
    threshold = _unit_interval(delta, "delta")

    lengths_x = [int(run.shape[0]) for run in x_runs]
    lengths_y = [int(run.shape[0]) for run in y_runs]
    full_blocks_x = [length // block_length for length in lengths_x]
    full_blocks_y = [length // block_length for length in lengths_y]
    if min(full_blocks_x + full_blocks_y) < minimum_blocks:
        raise MonoDistributionStatisticsError("insufficient_full_blocks_per_run")

    point_x = _equal_run_histograms(x_runs, bins)
    point_y = _equal_run_histograms(y_runs, bins)
    noise = np.empty((replicates, len(bins)), dtype=float)

    # Explicitly separate the configuration streams.  There is no outer run
    # resampling: each of the expected physical runs appears once per replicate.
    seed_sequence = np.random.SeedSequence(seed)
    stream_x, stream_y = seed_sequence.spawn(2)
    rng_x = np.random.default_rng(stream_x)
    rng_y = np.random.default_rng(stream_y)

    for replicate_index in range(replicates):
        sampled_x = [
            _circular_moving_block_sample(run, bmax=block_length, rng=rng_x)
            for run in x_runs
        ]
        sampled_y = [
            _circular_moving_block_sample(run, bmax=block_length, rng=rng_y)
            for run in y_runs
        ]
        bootstrap_x = _equal_run_histograms(sampled_x, bins)
        bootstrap_y = _equal_run_histograms(sampled_y, bins)
        for component_index in range(len(bins)):
            error_x = bootstrap_x[component_index] - point_x[component_index]
            error_y = bootstrap_y[component_index] - point_y[component_index]
            noise[replicate_index, component_index] = 0.5 * float(
                np.sum(np.abs(error_x - error_y), dtype=float)
            )

    components: list[dict[str, Any]] = []
    for component_index, count in enumerate(bins):
        radius = float(
            np.quantile(noise[:, component_index], QUANTILE, method="higher")
        )
        decision = classify_probability_vectors(
            point_x[component_index],
            point_y[component_index],
            radius=radius,
            delta=threshold,
            sampling_valid=sampling[component_index],
        )
        decision.update(
            {
                "component_index": component_index,
                "n_bins": count,
                "p_x": point_x[component_index].tolist(),
                "p_y": point_y[component_index].tolist(),
                "noise_q95_higher": radius,
            }
        )
        components.append(decision)

    return {
        "schema": SCHEMA,
        "method": {
            "resampling": "centered_within_run_circular_moving_block",
            "noise": "0.5*L1((pX_star-pX_hat)-(pY_star-pY_hat))",
            "envelope": "clip(D_hat_plus_or_minus_q95_noise,0,1)",
            "quantile_probability": QUANTILE,
            "quantile_method": "higher",
            "confidence_interpretation": (
                "approximate_marginal_monte_carlo_envelope_not_exact_ci"
            ),
            "outer_run_resampling": False,
            "run_weighting": "equal_physical_run_weight",
            "joint_frame_vectors_resampled_together": True,
            "configuration_streams": "independent_seedsequence_children",
            "multiplicity_adjustment": "none_no_joint_seven_readout_claim",
            "iat_estimation": "out_of_scope_bmax_caller_supplied",
        },
        "metadata": {
            "expected_run_count_per_configuration": expected,
            "run_lengths_x": lengths_x,
            "run_lengths_y": lengths_y,
            "run_weights_x": [1.0 / len(x_runs)] * len(x_runs),
            "run_weights_y": [1.0 / len(y_runs)] * len(y_runs),
            "bmax": block_length,
            "bmax_source": "caller_supplied",
            "full_blocks_per_run_x": full_blocks_x,
            "full_blocks_per_run_y": full_blocks_y,
            "min_blocks_per_run_required": minimum_blocks,
            "n_bootstrap": replicates,
            "seed": seed,
        },
        "components": components,
    }


def _self_test() -> None:
    p = validate_frequency_vector([0.25, 0.75])
    assert total_variation_distance(p, p) == 0.0
    unequal = equal_run_histogram(
        [np.zeros(100, dtype=int), np.ones(5, dtype=int)],
        n_bins=2,
        expected_run_count=2,
    )
    assert np.allclose(unequal, [0.5, 0.5])
    runs = [np.tile(np.array([0, 1], dtype=int), 20) for _ in range(3)]
    result = centered_circular_block_bootstrap_tvd(
        runs,
        runs,
        n_bins=2,
        bmax=2,
        min_blocks_per_run=5,
        n_bootstrap=39,
        seed=20261005,
        delta=0.1,
        sampling_valid=True,
        expected_run_count=3,
    )
    assert result["components"][0]["classification"] == "compatible"


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--self-test", action="store_true", help="run deterministic local checks"
    )
    args = parser.parse_args(argv)
    if not args.self_test:
        parser.error("no action selected; use --self-test")
    _self_test()
    print(
        json.dumps(
            {"schema": SCHEMA, "status": "MONO_DISTRIBUTION_STATISTICS_SELFTEST_PASS"},
            sort_keys=True,
        )
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
