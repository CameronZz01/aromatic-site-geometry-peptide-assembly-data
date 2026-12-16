"""WP2 bundle science-contract reference total functions (DRAFT v0.7).

Frozen kernels are imported, never reimplemented. This module adds the
bundle-layer glue + support 2x2 + Clopper-Pearson + threshold-parameterized
block reason + arcsin ordering + k-partition sensitivity + window/support
context guards + seed-bound repeatability wrappers.

v0.7 (mechanical closure, no science-design change):
 - run_support accepts m in {1..6}; total_blocks strict == 6; rejects bool/float.
 - aggregation helpers validate strict-finite-[0,1] kappa2 (reject bool) and a
   formal bundle is exactly the 3 predefined run IDs; only 2 or 3 qualified runs
   yield an endpoint; extra/dup/wrong id -> STOP.
 - k=1/2/3 partitions + integer support criterion 3*count >= 2*k + layer summary.
 - support_context digest + assert_matching_support (window/cell/ids/digest).
 - run_shape_repeatability binds the seed and passes the two per-sequence bundle
   ENDPOINTS to the frozen stat core (arcsin applied INSIDE, after medianing).
"""
from __future__ import annotations

import hashlib
import json
import math
import os
import sys
from itertools import combinations
from statistics import median

import numpy as np
from scipy.stats import beta

_HERE = os.path.dirname(os.path.abspath(__file__))
_SCRIPTS = os.path.join(os.path.dirname(_HERE), "scripts")
if _SCRIPTS not in sys.path:
    sys.path.insert(0, _SCRIPTS)
import gate1b_late_marks_reduce as FROZEN  # noqa: E402
import gate1_analysis as GA  # noqa: E402
from gate1b_late_marks_reduce import Gate1bLateMarksReduceError  # noqa: E402

# --- constants ---
PANEL_N = 38
RAW_BUNDLE_BOOTSTRAP_SEED = 2776564144      # int(sha256("WP2_BUNDLE_BOOTSTRAP_V1")[:8],16)
ARCSIN_SENSITIVITY_SEED = 2776564145        # raw + 1 (separate transform layer)
N_BOOTSTRAP = 2000
MIN_VALID_BOOTSTRAP = 1600
MIN_COMMON_SUPPORT = 3
TOTAL_BLOCKS = 6
B1_RUNS = ("s1", "s2", "s3")
B2_RUNS = ("s4", "s5", "s6")
CANONICAL_FINAL_STATES = frozenset(FROZEN.CANONICAL_TRIPLES.values())
SUPPORT_INTERVAL_METHOD = "clopper_pearson_analytic"

# frame-representation reasons that keep the D/F/P state + sustained event intact
# (computed=False, mark=None). A trace at/below tolerance lives HERE, NOT NA_technical.
VALID_MARK_NONCOMPUTABLE_REASONS = frozenset({
    "fewer_than_2_points", "nonfinite_shape_tensor", "nonfinite_eigendecomposition",
    "nonfinite_trace", "trace_at_or_below_tolerance", "nonfinite_shape_mark",
})


# ---------- strict scalar guards ----------
def _strict_int(v, name):
    if isinstance(v, bool) or not isinstance(v, int):
        raise Gate1bLateMarksReduceError(f"{name}_not_strict_int:{v!r}")
    return v


def _strict_unit_kappa2(v):
    if isinstance(v, bool) or not isinstance(v, (int, float)):
        raise Gate1bLateMarksReduceError(f"kappa2_not_numeric:{v!r}")
    x = float(v)
    if not math.isfinite(x) or not (0.0 <= x <= 1.0):
        raise Gate1bLateMarksReduceError(f"kappa2_out_of_unit_interval_or_nonfinite:{v!r}")
    return x


# ---------- Clopper-Pearson (UNCHANGED; passed exhaustive N=38 audit) ----------
def cp_u95(x: int, n: int):
    if isinstance(x, bool) or isinstance(n, bool) or not isinstance(x, int) or not isinstance(n, int):
        raise TypeError("cp_u95 requires strict integers")
    if n < 0 or x < 0 or x > n:
        raise ValueError(f"cp_u95 domain 0<=x<=n violated: x={x}, n={n}")
    if n == 0:
        return None
    if x == n:
        return 1.0
    return float(beta.ppf(0.95, x + 1, n - x))


# ---------- support 2x2 (UNCHANGED; passed exhaustive N=38 audit) ----------
def support_2x2(n11: int, n10: int, n01: int, n00: int, *, N: int = PANEL_N) -> dict:
    for v in (n11, n10, n01, n00):
        if isinstance(v, bool) or not isinstance(v, int) or v < 0:
            raise ValueError("support_2x2 requires non-negative integer counts")
    if n11 + n10 + n01 + n00 != N:
        raise ValueError(f"cells must sum to N={N}; got {n11+n10+n01+n00}")
    x, M = n10 + n01, n11 + n10 + n01
    d38, u38 = x / N, cp_u95(x, N)
    d_ever = (x / M) if M > 0 else None
    u_ever = cp_u95(x, M)
    ppa = (2 * n11 / (2 * n11 + x)) if (2 * n11 + x) > 0 else None
    npa = (2 * n00 / (2 * n00 + x)) if (2 * n00 + x) > 0 else None
    jaccard = (n11 / M) if M > 0 else None
    b1m, b2m = n11 + n10, n11 + n01
    if M == 0:
        dyn = "all_negative"
    elif n11 == N:
        dyn = "all_positive"
    elif b1m in (0, N) or b2m in (0, N):
        dyn = "one_sided_constant"
    else:
        dyn = "ok"
    return {
        "N": N, "n11": n11, "n10": n10, "n01": n01, "n00": n00,
        "x_discordant": x, "M_ever_supported": M,
        "d38_overall_flip": d38, "u95_overall": u38,
        "d_ever_supported_flip": d_ever, "u95_ever": u_ever,
        "overall_agreement": (n11 + n00) / N, "ppa": ppa, "npa": npa, "jaccard": jaccard,
        "b1_support_rate": b1m / N, "b2_support_rate": b2m / N,
        "gain_b2_only": n01, "loss_b1_only": n10, "net_gain": n01 - n10,
        "dynamic_range_status": dyn, "support_interval_method": SUPPORT_INTERVAL_METHOD,
    }


# ---------- threshold-parameterized run support (cells + m-curve) ----------
def run_support(observed_qualified_blocks: int, required_blocks: int, *, total_blocks: int = TOTAL_BLOCKS) -> dict:
    _strict_int(observed_qualified_blocks, "observed_qualified_blocks")
    _strict_int(required_blocks, "required_blocks")
    _strict_int(total_blocks, "total_blocks")
    if total_blocks != TOTAL_BLOCKS:
        raise Gate1bLateMarksReduceError(f"total_blocks_must_be_{TOTAL_BLOCKS}:{total_blocks}")
    if required_blocks not in (1, 2, 3, 4, 5, 6):          # curve uses 1..6; formal cells call 2/3/4
        raise Gate1bLateMarksReduceError(f"required_blocks_out_of_1_6:{required_blocks}")
    if not (0 <= observed_qualified_blocks <= total_blocks):
        raise Gate1bLateMarksReduceError(f"observed_out_of_range:{observed_qualified_blocks}")
    supported = observed_qualified_blocks >= required_blocks
    return {"supported": supported,
            "reason": None if supported else "fewer_than_required_eligible_blocks",
            "required_blocks": required_blocks, "observed_blocks": observed_qualified_blocks,
            "total_blocks": total_blocks}


# ---------- three-level median aggregation (guarded) ----------
def block_value(qualified_frame_kappa2):
    vals = [_strict_unit_kappa2(v) for v in qualified_frame_kappa2]
    return median(vals) if vals else None


def run_summary(qualified_block_values):
    vals = [_strict_unit_kappa2(v) for v in qualified_block_values if v is not None]
    return median(vals) if vals else None


def bundle_endpoint(runs, expected_run_ids) -> dict:
    """runs: list of {run_id, supported: bool, summary: float|None}. A formal bundle
    is EXACTLY the 3 predefined run ids; only 2 or 3 qualified runs yield an endpoint."""
    expected = tuple(expected_run_ids)
    if len(expected) != 3 or len(set(expected)) != 3:
        raise Gate1bLateMarksReduceError(f"bundle_expects_3_distinct_run_ids:{expected}")
    ids = [r["run_id"] for r in runs]
    if len(ids) != len(set(ids)):
        raise Gate1bLateMarksReduceError(f"duplicate_run_id:{ids}")
    if set(ids) != set(expected):
        raise Gate1bLateMarksReduceError(f"run_id_set_mismatch:{sorted(ids)}!={sorted(expected)}")
    qualified = []
    for r in runs:
        if not isinstance(r.get("supported"), bool):
            raise Gate1bLateMarksReduceError(f"run_supported_not_bool:{r.get('supported')!r}")
        if r["supported"]:
            qualified.append(_strict_unit_kappa2(r["summary"]))
    nq = len(qualified)
    if nq in (2, 3):
        return {"supported": True, "endpoint": median(qualified), "n_qualified_runs": nq}
    return {"supported": False, "endpoint": None, "n_qualified_runs": nq,
            "reason": "fewer_than_2_qualified_runs"}


# ---------- arcsin ordering ----------
def arcsin_endpoint(raw_bundle_endpoint_value):
    if raw_bundle_endpoint_value is None:
        return None
    return math.asin(math.sqrt(_strict_unit_kappa2(raw_bundle_endpoint_value)))


def _arcsin_vec(arr):
    return np.arcsin(np.sqrt(np.asarray(arr, dtype=float)))


def run_shape_repeatability(sequence_to_raw_endpoints: dict, *, arcsin: bool = False) -> dict:
    """Pass the two per-sequence RAW bundle endpoints to the frozen stat core. Seed and
    n_bootstrap are FIXED INTERNALLY so the implementation cannot bypass the frozen
    estimand: arcsin=False -> raw seed 2776564144; arcsin=True -> arcsin seed 2776564145
    (arcsin(sqrt(.)) applied INSIDE the kernel via transform=, i.e. AFTER medianing).
    Each sequence must supply EXACTLY two finite [0,1] B1/B2 endpoints."""
    if not isinstance(arcsin, bool):
        raise Gate1bLateMarksReduceError(f"arcsin_must_be_bool:{arcsin!r}")
    for seq, eps in sequence_to_raw_endpoints.items():
        vals = list(eps)
        if len(vals) != 2:
            raise Gate1bLateMarksReduceError(f"sequence_must_have_exactly_2_endpoints:{seq!r}:{len(vals)}")
        for e in vals:
            _strict_unit_kappa2(e)
    seed = ARCSIN_SENSITIVITY_SEED if arcsin else RAW_BUNDLE_BOOTSTRAP_SEED
    return GA.assess_repeatability(
        sequence_to_raw_endpoints, n_bootstrap=N_BOOTSTRAP, random_seed=seed,
        transform=_arcsin_vec if arcsin else None,
    )


# ---------- k-partition sensitivity ----------
def subbundle_supported(support_count: int, k: int) -> bool:
    _strict_int(support_count, "support_count")
    _strict_int(k, "k")
    if k not in (1, 2, 3):
        raise Gate1bLateMarksReduceError(f"k_out_of_1_3:{k}")
    if not (0 <= support_count <= k):
        raise Gate1bLateMarksReduceError(f"support_count_out_of_0_{k}:{support_count}")
    return 3 * support_count >= 2 * k          # k1:1; k2:2; k3:2/3


def partitions_cross_half(k: int):
    if k not in (1, 2, 3):
        raise Gate1bLateMarksReduceError(f"k_out_of_1_3:{k}")
    b1, b2 = list(combinations(B1_RUNS, k)), list(combinations(B2_RUNS, k))
    parts = [(a, b) for a in b1 for b in b2]     # 9 / 9 / 1
    assert len(parts) == {1: 9, 2: 9, 3: 1}[k]
    if len(parts) != len(set(parts)):
        raise Gate1bLateMarksReduceError("non_unique_partitions")
    return parts


def layer_summary(estimable_values, n_not_estimable: int) -> dict:
    _strict_int(n_not_estimable, "n_not_estimable")
    vals = [float(v) for v in estimable_values]
    if not vals:
        return {"median": None, "min": None, "max": None, "range": None,
                "n_estimable": 0, "n_not_estimable": n_not_estimable}
    if len(vals) == 1:
        return {"median": vals[0], "min": vals[0], "max": vals[0], "range": 0.0,
                "n_estimable": 1, "n_not_estimable": n_not_estimable}
    return {"median": median(vals), "min": min(vals), "max": max(vals), "range": max(vals) - min(vals),
            "n_estimable": len(vals), "n_not_estimable": n_not_estimable}


# ---------- window / support context guards ----------
def common_support_digest(ordered_common_sequence_ids) -> str:
    ids = list(ordered_common_sequence_ids)
    canon = json.dumps(ids, separators=(",", ":"), ensure_ascii=False)
    return hashlib.sha256(canon.encode("utf-8")).hexdigest()


def support_context(window: str, cell_id: str, ordered_common_sequence_ids) -> dict:
    if window not in ("main", "late"):
        raise Gate1bLateMarksReduceError(f"window_must_be_main_or_late:{window!r}")
    ids = list(ordered_common_sequence_ids)
    return {"window": window, "cell_id": cell_id, "ordered_common_sequence_ids": ids,
            "common_support_digest": common_support_digest(ids)}


def assert_matching_support(repeatability_ctx: dict, representation_ctx: dict) -> None:
    """A repeatability result and its representation result MUST share the same
    window/cell/ordered-ids/digest -- else main repeatability was mixed with late
    representation (or cell mismatch) -> STOP."""
    for f in ("window", "cell_id", "ordered_common_sequence_ids", "common_support_digest"):
        if repeatability_ctx.get(f) != representation_ctx.get(f):
            raise Gate1bLateMarksReduceError(f"support_context_mismatch:{f}")


# ---------- conditional-shape state via FROZEN chain (UNCHANGED) ----------
def conditional_shape(raw_scale_primary: dict, agreement: dict) -> dict:
    est, rep = FROZEN.derive_repeatability_states(raw_scale_primary)
    representation_state = FROZEN.derive_representation_state(rep, agreement)
    final = FROZEN.eight_state_final(est, rep, representation_state)
    if final not in CANONICAL_FINAL_STATES:
        raise Gate1bLateMarksReduceError(f"non_canonical_final:{final!r}")
    return {
        "raw_repeatability_class": str(raw_scale_primary["classification"]),
        "raw_estimation_state": est, "raw_repeatability_state": rep,
        "representation_state": representation_state,
        "conditional_shape_bundle_state": final,
        "conditional_shape_bundle_eligible": "yes" if final == "strong_GO" else "no",
        "support_bundle_qualification": "report_only_not_adjudicated",
        "full_hurdle_bundle_eligible": "not_adjudicated", "task_eligible": 0,
    }
