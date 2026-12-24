"""Frame eligibility and mark checks used by the reducer."""
from __future__ import annotations

import math
from statistics import median

import wp2_bundle_functions as W

MASS_WEIGHTED_REPR = "molecular_center_topology_mass_weighted"
CENTROID_REPR = "molecular_center_equal_bead_centroid"
DWELLS = ("F5", "F10")
STATES = frozenset({"D", "F", "P", "NA_technical"})
REPRESENTATIONS = frozenset({MASS_WEIGHTED_REPR, CENTROID_REPR,
                             "backbone_bead_cloud", "all_bead_cloud"})
BOOL_COLS = ("is_qc", "persistent_F_5ns", "persistent_F_10ns", "largest_component_is_finite",
             "measurement_analysis_eligible", "measurement_computable", "gate1_frame_eligible")
_KAPPA2_TOL = 1e-9


class WP2ReducerError(Exception):
    pass


def validate_marks_rows(rows):
    for r in rows:
        for c in BOOL_COLS:
            if not isinstance(r[c], bool):
                raise WP2ReducerError(f"{c}_not_bool:{r[c]!r}")
        if r["system_topology_state_raw"] not in STATES:
            raise WP2ReducerError(f"state_not_in_enum:{r['system_topology_state_raw']!r}")
        if r["representation"] not in REPRESENTATIONS:
            raise WP2ReducerError(f"representation_not_in_enum:{r['representation']!r}")
        if r["measurement_analysis_eligible"] is True:
            k2 = r["relative_shape_anisotropy_kappa2"]
            if isinstance(k2, bool) or not isinstance(k2, (int, float)) or not math.isfinite(k2) \
                    or not (-_KAPPA2_TOL <= k2 <= 1.0 + _KAPPA2_TOL):
                raise WP2ReducerError(f"mae_true_but_kappa2_not_unit_finite:{k2!r}")


def _strict_unit_summary(v):
    if v is None or isinstance(v, bool) or not isinstance(v, (int, float)) or not math.isfinite(v) \
            or not (-_KAPPA2_TOL <= v <= 1.0 + _KAPPA2_TOL):
        raise WP2ReducerError(f"summary_not_finite_unit:{v!r}")
    return float(v)


def _is_main_rep(row, representation):
    return (row["layer"] == "main" and row["is_qc"] is False
            and row["representation"] == representation)


def frame_eligible(row, dwell, representation=MASS_WEIGHTED_REPR):
    if dwell not in DWELLS:
        raise WP2ReducerError(f"dwell must be one of {DWELLS}: {dwell!r}")
    if representation not in REPRESENTATIONS:
        raise WP2ReducerError(f"representation not in frozen enum: {representation!r}")
    if not _is_main_rep(row, representation):
        return False
    persist = row["persistent_F_5ns"] if dwell == "F5" else row["persistent_F_10ns"]
    k2 = row["relative_shape_anisotropy_kappa2"]
    return bool(
        row["system_topology_state_raw"] == "F"
        and persist is True
        and row["largest_component_is_finite"] is True
        and row["measurement_analysis_eligible"] is True
        and (isinstance(k2, (int, float)) and not isinstance(k2, bool) and math.isfinite(k2))
    )


def assert_f5_matches_gate1(rows):
    for r in rows:
        if _is_main_rep(r, MASS_WEIGHTED_REPR) and frame_eligible(r, "F5") != (r["gate1_frame_eligible"] is True):
            raise WP2ReducerError(f"F5_formula_ne_gate1_frame_eligible:frame={r.get('frame_index')}")


def assert_f10_implies_f5(rows):
    for r in rows:
        if frame_eligible(r, "F10") and not frame_eligible(r, "F5"):
            raise WP2ReducerError(f"F10_not_subset_of_F5:frame={r.get('frame_index')}")


def _normalized(be: dict) -> dict:
    return {"supported": be["supported"], "endpoint": be["endpoint"],
            "n_qualified_runs": be["n_qualified_runs"], "reason": be.get("reason")}


def subbundle_endpoint(runs, expected_run_ids) -> dict:
    expected = list(expected_run_ids)
    k = len(expected)
    if k not in (1, 2, 3):
        raise WP2ReducerError(f"k must be 1|2|3: {k}")
    if len(set(expected)) != k:
        raise WP2ReducerError(f"expected_run_ids_not_distinct:{expected}")
    ids = [r["run_id"] for r in runs]
    if len(ids) != k:
        raise WP2ReducerError(f"expected {k} runs, got {len(ids)}")
    if len(set(ids)) != k:
        raise WP2ReducerError(f"duplicate_run_id:{ids}")
    if set(ids) != set(expected):
        raise WP2ReducerError(f"run_id_set_mismatch:{sorted(ids)}!={sorted(expected)}")
    for r in runs:
        if not isinstance(r["supported"], bool):
            raise WP2ReducerError("supported_not_bool")
    if k == 3:
        return _normalized(W.bundle_endpoint(runs, expected))
    qualified = [_strict_unit_summary(r["summary"]) for r in runs if r["supported"]]
    count = len(qualified)
    if not W.subbundle_supported(count, k):
        return {"supported": False, "endpoint": None, "n_qualified_runs": count,
                "reason": "fewer_than_required_qualified_runs"}
    return {"supported": True, "endpoint": median(qualified), "n_qualified_runs": count, "reason": None}
