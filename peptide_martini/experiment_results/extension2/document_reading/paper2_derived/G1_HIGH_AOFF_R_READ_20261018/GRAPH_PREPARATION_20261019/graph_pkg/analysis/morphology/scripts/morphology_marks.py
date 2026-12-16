#!/usr/bin/env python3
"""Pure morphology-mark primitives for one make-whole finite cluster.

The module does not reconstruct periodic coordinates or define clusters.
Callers must supply already make-whole bead coordinates and the frozen
association-cluster membership.  No hard morphology class is produced.
"""

from __future__ import annotations

import math
from typing import Iterable

import numpy as np


TRACE_TOL_NM2 = 1.0e-12
ANALYSIS_MIN_MOLECULES = 4


class MorphologyMarksError(ValueError):
    """Raised for malformed or non-finite mark inputs."""


_NUMERIC_FIELDS = (
    "lambda1_nm2",
    "lambda2_nm2",
    "lambda3_nm2",
    "rg2_nm2",
    "b_nm2",
    "c_nm2",
    "A",
    "C",
    "kappa2",
    "central_occupancy_3d",
    "central_occupancy_perp",
)


def _points_array(points_nm: object) -> np.ndarray:
    try:
        points = np.asarray(points_nm, dtype=np.float64)
    except (TypeError, ValueError) as exc:
        raise MorphologyMarksError("points_not_numeric") from exc
    if points.ndim != 2 or points.shape[1] != 3:
        raise MorphologyMarksError(
            f"points_shape_must_be_n_by_3:{points.shape!r}"
        )
    if not np.all(np.isfinite(points)):
        raise MorphologyMarksError("points_nonfinite")
    return np.ascontiguousarray(points)


def _point_weights(point_weights: object | None, n_points: int) -> np.ndarray:
    if point_weights is None:
        return np.ones(n_points, dtype=np.float64)
    try:
        weights = np.asarray(point_weights, dtype=np.float64)
    except (TypeError, ValueError) as exc:
        raise MorphologyMarksError("point_weights_not_numeric") from exc
    if weights.ndim != 1 or len(weights) != n_points:
        raise MorphologyMarksError(
            f"point_weights_shape_mismatch:{weights.shape!r}:{n_points}"
        )
    if not np.all(np.isfinite(weights)):
        raise MorphologyMarksError("point_weights_nonfinite")
    if np.any(weights <= 0.0):
        raise MorphologyMarksError("point_weights_must_be_positive")
    return np.ascontiguousarray(weights)


def _not_computable(n_points: int, reason: str) -> dict[str, object]:
    result: dict[str, object] = {
        "n_points": int(n_points),
        "computable": False,
        "reason": reason,
        "center_nm": None,
        "shape_tensor_nm2": None,
    }
    result.update({field: None for field in _NUMERIC_FIELDS})
    return result


def _weighted_quantile(
    values: np.ndarray, weights: np.ndarray, quantile: float
) -> float:
    order = np.argsort(values, kind="mergesort")
    sorted_values = values[order]
    sorted_weights = weights[order]
    cutoff = quantile * float(np.sum(sorted_weights))
    index = int(np.searchsorted(np.cumsum(sorted_weights), cutoff, side="left"))
    return float(sorted_values[min(index, len(sorted_values) - 1)])


def _central_occupancies(
    centered: np.ndarray,
    weights: np.ndarray,
    eigenvectors_desc: np.ndarray,
    trace_tol: float,
) -> tuple[float | None, float | None]:
    total_weight = float(np.sum(weights))

    radial_3d = np.linalg.norm(centered, axis=1)
    radius_3d = _weighted_quantile(radial_3d, weights, 0.98)
    occupancy_3d = (
        float(
            np.sum(weights[radial_3d <= 0.5 * radius_3d])
            / total_weight
            / (0.5**3)
        )
        if radius_3d > trace_tol**0.5
        else None
    )

    principal = centered @ eigenvectors_desc
    radial_perp = np.linalg.norm(principal[:, 1:3], axis=1)
    radius_perp = _weighted_quantile(radial_perp, weights, 0.98)
    occupancy_perp = (
        float(
            np.sum(weights[radial_perp <= 0.5 * radius_perp])
            / total_weight
            / (0.5**2)
        )
        if radius_perp > trace_tol**0.5
        else None
    )
    return occupancy_3d, occupancy_perp


def compute_shape_marks(
    points_nm: object,
    *,
    point_weights: object | None = None,
    trace_tol: float = TRACE_TOL_NM2,
) -> dict[str, object]:
    """Compute population-covariance shape marks for one point cloud.

    Eigenvalues are ordered ``lambda1 >= lambda2 >= lambda3``.  With
    ``T=sum(lambda)``, ``b=lambda1-(lambda2+lambda3)/2`` and
    ``c=lambda2-lambda3``, the relative marks are ``A=b/T``, ``C=c/T`` and
    ``kappa2=A**2 + 0.75*C**2``.

    Fewer than two points and a trace at/below ``trace_tol`` are legitimate
    non-computable geometries and return an explicit reason.  Malformed or
    non-finite inputs raise :class:`MorphologyMarksError`.
    """

    points = _points_array(points_nm)
    if not isinstance(trace_tol, (int, float)) or isinstance(trace_tol, bool):
        raise MorphologyMarksError("trace_tol_not_numeric")
    trace_tol = float(trace_tol)
    if not math.isfinite(trace_tol) or trace_tol <= 0.0:
        raise MorphologyMarksError("trace_tol_must_be_finite_positive")

    n_points = len(points)
    weights = _point_weights(point_weights, n_points)
    if n_points < 2:
        return _not_computable(n_points, "fewer_than_2_points")

    weight_sum = float(np.sum(weights))
    center = np.sum(points * weights[:, None], axis=0) / weight_sum
    centered = points - center
    tensor = np.einsum(
        "n,ni,nj->ij", weights, centered, centered, optimize=True
    ) / weight_sum
    tensor = 0.5 * (tensor + tensor.T)
    if not np.all(np.isfinite(tensor)):
        return _not_computable(n_points, "nonfinite_shape_tensor")

    eigenvalues_asc, eigenvectors_asc = np.linalg.eigh(tensor)
    if not np.all(np.isfinite(eigenvalues_asc)):
        return _not_computable(n_points, "nonfinite_eigendecomposition")
    # A covariance matrix is positive semidefinite.  Clamp only round-off-sized
    # negative eigenvalues; a materially negative value indicates a broken
    # calculation and must fail hard.
    negative_tolerance = max(trace_tol, 1.0e-12 * float(np.max(np.abs(tensor))))
    if float(np.min(eigenvalues_asc)) < -negative_tolerance:
        raise MorphologyMarksError("shape_tensor_not_positive_semidefinite")
    eigenvalues_asc = np.maximum(eigenvalues_asc, 0.0)
    eigenvalues = eigenvalues_asc[::-1]
    eigenvectors = eigenvectors_asc[:, ::-1]

    trace = float(np.sum(eigenvalues))
    if not math.isfinite(trace):
        return _not_computable(n_points, "nonfinite_trace")
    if trace <= trace_tol:
        return _not_computable(n_points, "trace_at_or_below_tolerance")

    lambda1, lambda2, lambda3 = map(float, eigenvalues)
    b = lambda1 - 0.5 * (lambda2 + lambda3)
    c = lambda2 - lambda3
    relative_a = b / trace
    relative_c = c / trace
    kappa2 = relative_a**2 + 0.75 * relative_c**2
    occupancy_3d, occupancy_perp = _central_occupancies(
        centered, weights, eigenvectors, trace_tol
    )

    result: dict[str, object] = {
        "n_points": int(n_points),
        "computable": True,
        "reason": None,
        "center_nm": center.tolist(),
        "shape_tensor_nm2": tensor.tolist(),
        "lambda1_nm2": lambda1,
        "lambda2_nm2": lambda2,
        "lambda3_nm2": lambda3,
        "rg2_nm2": trace,
        "b_nm2": float(b),
        "c_nm2": float(c),
        "A": float(relative_a),
        "C": float(relative_c),
        "kappa2": float(kappa2),
        "central_occupancy_3d": occupancy_3d,
        "central_occupancy_perp": occupancy_perp,
    }
    if not all(
        math.isfinite(float(result[field]))
        for field in (
            "lambda1_nm2",
            "lambda2_nm2",
            "lambda3_nm2",
            "rg2_nm2",
            "b_nm2",
            "c_nm2",
            "A",
            "C",
            "kappa2",
        )
    ):
        return _not_computable(n_points, "nonfinite_shape_mark")
    return result


def _molecule_ids_array(molecule_ids: object, n_points: int) -> np.ndarray:
    raw = np.asarray(molecule_ids)
    if raw.ndim != 1 or len(raw) != n_points:
        raise MorphologyMarksError(
            f"molecule_ids_shape_mismatch:{raw.shape!r}:{n_points}"
        )
    if raw.dtype.kind not in "iu" or raw.dtype.kind == "b":
        raise MorphologyMarksError("molecule_ids_must_be_integer")
    ids = np.asarray(raw, dtype=np.int64)
    if np.any(ids < 0):
        raise MorphologyMarksError("molecule_ids_must_be_nonnegative")
    return np.ascontiguousarray(ids)


def _masses_array(masses_amu: object, n_points: int) -> np.ndarray:
    try:
        masses = np.asarray(masses_amu, dtype=np.float64)
    except (TypeError, ValueError) as exc:
        raise MorphologyMarksError("masses_not_numeric") from exc
    if masses.ndim != 1 or len(masses) != n_points:
        raise MorphologyMarksError(
            f"masses_shape_mismatch:{masses.shape!r}:{n_points}"
        )
    if not np.all(np.isfinite(masses)):
        raise MorphologyMarksError("masses_nonfinite")
    if np.any(masses <= 0.0):
        raise MorphologyMarksError("masses_must_be_positive")
    return np.ascontiguousarray(masses)


def molecule_centers(
    positions_nm: object,
    molecule_ids: object,
    masses_amu: object,
) -> dict[str, object]:
    """Return one model-mass center and one equal-bead centroid per molecule."""

    positions = _points_array(positions_nm)
    if len(positions) == 0:
        raise MorphologyMarksError("empty_cluster")
    ids = _molecule_ids_array(molecule_ids, len(positions))
    masses = _masses_array(masses_amu, len(positions))
    unique_ids = np.unique(ids)

    mass_centers: list[np.ndarray] = []
    centroids: list[np.ndarray] = []
    for molecule_id in unique_ids:
        selected = ids == molecule_id
        molecule_positions = positions[selected]
        molecule_masses = masses[selected]
        mass_centers.append(
            np.sum(
                molecule_positions * molecule_masses[:, None], axis=0
            )
            / float(np.sum(molecule_masses))
        )
        centroids.append(np.mean(molecule_positions, axis=0))

    return {
        "molecule_ids": unique_ids.tolist(),
        "martini_mass_center_nm": np.asarray(
            mass_centers, dtype=np.float64
        ),
        "equal_bead_centroid_nm": np.asarray(
            centroids, dtype=np.float64
        ),
    }


def _equal_molecule_point_weights(
    molecule_ids: np.ndarray,
) -> np.ndarray:
    weights = np.empty(len(molecule_ids), dtype=np.float64)
    for molecule_id in np.unique(molecule_ids):
        selected = molecule_ids == molecule_id
        count = int(np.count_nonzero(selected))
        if count <= 0:
            raise MorphologyMarksError("empty_molecule_selection")
        weights[selected] = 1.0 / count
    return weights


def compute_cluster_marks(
    positions_nm: object,
    molecule_ids: object,
    bead_names: Iterable[str],
    masses_amu: object,
) -> dict[str, object]:
    """Compute the four frozen representations for one finite cluster.

    Each molecule contributes equal total weight to the cluster tensor.  For
    the two molecular-center representations this is one point per molecule;
    for BB-only and all-bead diagnostics, per-bead weights within each
    molecule sum to one.
    """

    positions = _points_array(positions_nm)
    if len(positions) == 0:
        raise MorphologyMarksError("empty_cluster")
    ids = _molecule_ids_array(molecule_ids, len(positions))
    masses = _masses_array(masses_amu, len(positions))
    names = list(bead_names)
    if len(names) != len(positions):
        raise MorphologyMarksError(
            f"bead_names_length_mismatch:{len(names)}:{len(positions)}"
        )
    if any(not isinstance(name, str) or not name for name in names):
        raise MorphologyMarksError("bead_names_must_be_nonempty_strings")

    centers = molecule_centers(positions, ids, masses)
    unique_ids = np.asarray(centers["molecule_ids"], dtype=np.int64)
    n_molecules = len(unique_ids)

    bb_mask = np.asarray([name == "BB" for name in names], dtype=bool)
    for molecule_id in unique_ids:
        if not np.any(bb_mask & (ids == molecule_id)):
            raise MorphologyMarksError(
                f"molecule_missing_BB:{int(molecule_id)}"
            )

    bb_ids = ids[bb_mask]
    representations = {
        "martini_mass_center": compute_shape_marks(
            centers["martini_mass_center_nm"]
        ),
        "equal_bead_centroid": compute_shape_marks(
            centers["equal_bead_centroid_nm"]
        ),
        "bb_only": compute_shape_marks(
            positions[bb_mask],
            point_weights=_equal_molecule_point_weights(bb_ids),
        ),
        "all_bead": compute_shape_marks(
            positions,
            point_weights=_equal_molecule_point_weights(ids),
        ),
    }
    return {
        "n_molecules": int(n_molecules),
        "analysis_eligible": bool(
            n_molecules >= ANALYSIS_MIN_MOLECULES
        ),
        "eligibility_reason": (
            None
            if n_molecules >= ANALYSIS_MIN_MOLECULES
            else "fewer_than_4_molecules"
        ),
        "representations": representations,
    }
