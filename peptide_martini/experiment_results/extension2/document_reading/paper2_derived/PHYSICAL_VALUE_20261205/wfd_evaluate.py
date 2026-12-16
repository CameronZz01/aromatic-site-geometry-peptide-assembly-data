"""In-memory WFD_CANDIDATE evaluation. No file, trajectory or release interface.

evaluate accepts either column arrays or an iterable of row mappings; source
identity, FAR selection, feature-before-label sealing and old-population replay
are separate upstream contracts. Fractions, differences and Brier all use
0–1 scale, not percentage points. Unestimable cells are None, never zero.
"""
from collections.abc import Mapping
from itertools import product
from math import lcm

import numpy as np
from scipy.special import expit


COLUMNS = ("run_id", "parent_run_id", "config", "batch", "packing", "window",
           "step", "time_ps", "WFD_index", "d_nm", "S", "G", "n", "k")
CONFIG = ("AA-C", "AA-F")
SPLITS = list(product(("A", "B"), ("p1", "p2", "p3")))
WINDOW = ("primary", "late")
MODELS = {"M0": (), "M1": ("S",), "MG": ("G",), "MGS": ("G", "S")}
RIDGE = 1e-4


def _check(ok, message):
    if not ok:
        raise ValueError(message)


def _d_bins(d):
    # Boundaries are the representable decimal tenths i/10; even nextafter
    # just below an edge must not enter the upper bin when d*10 rounds up.
    _check(np.all((d > 1e-8) & (d < 2**49)), "invalid d_nm or unresolvable 0.1 nm bins")
    b = np.floor(10 * d).astype(np.int64)
    b -= (d < b / 10).astype(np.int64)
    b += (d >= (b + 1) / 10).astype(np.int64)
    return b


def _prepare(rows):
    if isinstance(rows, Mapping):
        _check(set(COLUMNS) <= rows.keys(), "missing joined columns")
        cols = {k: rows[k] for k in COLUMNS}
    else:
        cols = {k: [] for k in COLUMNS}
        for row in rows:
            _check(isinstance(row, Mapping) and set(COLUMNS) <= row.keys(), "incomplete row")
            for k in COLUMNS:
                cols[k].append(row[k])
    for key, val in cols.items():
        _check(not np.ma.isMaskedArray(val), f"{key}: masked input")
        arr = np.asarray(val)
        _check(arr.shape == (12 * 2 * 290 * 24,), f"{key}: incomplete cohort or wrong row count")
        if key in COLUMNS[:6]:
            _check(arr.dtype.kind in "UO" and (arr.dtype.kind != "O" or
                   all(isinstance(v, str) for v in arr)), f"{key}: expected string")
            arr = arr.astype(str, copy=False)
        elif key in ("d_nm", "S", "G"):
            _check(arr.dtype.kind in "iuf" and np.isfinite(arr).all(), f"{key}: nonfinite or not real")
            arr = arr.astype(np.float64, copy=False)
        else:
            _check(arr.dtype.kind in "iu" and arr.min() >= 0 and
                   int(arr.max()) <= np.iinfo(np.int64).max, f"{key}: nonnegative integers required")
            arr = arr.astype(np.int64, copy=False)
        cols[key] = arr
    n, k, s, g = (cols[key] for key in ("n", "k", "S", "G"))
    _check(np.all((k <= n) & (n <= 8)), "invalid count k/n")
    _check(np.all((0 <= s) & (s <= g) & (g <= 1) & (s*128 == np.rint(s*128)) &
                  (g*128 == np.rint(g*128))), "S/G not nested shell counts")
    bins = _d_bins(cols["d_nm"])
    boxes, seen_r, seen_p = {}, set(), set()
    for cfg in CONFIG:
        for batch, packing in SPLITS:
            parent_mask = (cols["config"] == cfg) & (cols["batch"] == batch) & (cols["packing"] == packing)
            _check(parent_mask.sum() == 2*290*24, f"incomplete config/batch/packing: {(cfg,batch,packing)}")
            rid, pid = (np.unique(cols[x][parent_mask]) for x in ("run_id", "parent_run_id"))
            _check(len(rid) == len(pid) == 1 and bool(rid[0]) and bool(pid[0]) and
                   rid[0] not in seen_r and pid[0] not in seen_p, "run/parent alias or duplicate across splits")
            seen_r.add(rid[0])
            seen_p.add(pid[0])
            last_step = -1
            for window, first in zip(WINDOW, (10, 310)):
                ix = np.flatnonzero(parent_mask & (cols["window"] == window))
                _check(len(ix) == 290*24, "missing window")
                ix = ix[np.lexsort((cols["WFD_index"][ix], cols["time_ps"][ix]))]
                _check(np.array_equal(cols["time_ps"][ix], np.repeat(np.arange(first, first+290)*1000, 24))
                       and np.array_equal(cols["WFD_index"][ix], np.tile(np.arange(24), 290)),
                       "duplicate/missing WFD or invalid time grid")
                steps = cols["step"][ix].reshape(290, 24)
                _check((steps == steps[:, :1]).all() and (np.diff(steps[:, 0]) > 0).all()
                       and steps[0, 0] > last_step, "step/time binding")
                last_step = steps[-1, 0]
                boxes[cfg, batch, packing, window] = {
                    **{key: cols[key][ix] for key in ("step", "WFD_index", "d_nm", "n", "k")},
                    "b": bins[ix], "S": (s[ix]*128).astype(np.int64), "G": (g[ix]*128).astype(np.int64),
                    "run_id": str(rid[0]), "parent_run_id": str(pid[0]), "config": cfg,
                    "batch": batch, "packing": packing, "window": window,
                }
    return boxes


def _hist(v, weights):
    return np.bincount(v, weights=weights, minlength=129).astype(np.int64)


def _range(v):
    return [float(np.min(v)), float(np.max(v))] if len(v) else None


def _s_hist_quantiles(histograms):
    """Inverse ECDF with *exact* 5%/95% ties; each represented parent = one."""
    hs = [(h, int(h.sum())) for h in histograms if h.sum()]
    if not hs:
        return None
    den = lcm(*(total for _, total in hs))
    mass = sum(h.astype(object) * (den//total) for h, total in hs)
    cum = np.cumsum(mass) * 100
    return tuple(int(np.flatnonzero(cum >= pct * den * len(hs))[0]) for pct in (5, 95))


def _counts(x, mask):
    cm = mask & (x["n"] > 0)
    D = int(x["n"][mask].sum())
    return {"conformations": int(mask.sum()), "unique_WFD": int(len(np.unique(x["WFD_index"][mask]))),
            "times": int(len(np.unique(x["step"][mask]))),
            "contact_WFD": int(len(np.unique(x["WFD_index"][cm]))),
            "contact_times": int(len(np.unique(x["step"][cm]))), "D": D}


def _retained(x, intervals):
    ok = np.zeros(len(x["b"]), dtype=bool)
    for b, (lo, hi) in intervals.items():
        ok |= (x["b"] == b) & (lo <= x["S"]) & (x["S"] <= hi)
    return ok


def _support(train):
    allbins = sorted({int(b) for x in train for b in np.unique(x["b"])})
    eligible, intervals, report = [], {}, []
    for b in allbins:
        parents, q = {}, {}
        for cfg in CONFIG:
            hs, adequate = [], 0
            for x in train:
                if x["config"] != cfg:
                    continue
                mask = x["b"] == b
                part = _counts(x, mask)
                part["contact_S_range"] = _range(x["S"][mask & (x["n"] > 0)] / 128)
                parents[x["parent_run_id"]] = part
                adequate += part["contact_times"] >= 10
                hs.append(_hist(x["S"][mask], x["n"][mask]))
            q[cfg] = {"adequate_parents": adequate, "quantiles": _s_hist_quantiles(hs)}
        interval = None
        if all(q[c]["adequate_parents"] >= 4 for c in CONFIG):
            eligible.append(b)
            lo, hi = (max(q[c]["quantiles"][0] for c in CONFIG), min(q[c]["quantiles"][1] for c in CONFIG))
            if lo <= hi:
                intervals[b] = lo, hi
                interval = [lo / 128, hi / 128]
        for x in train:
            held = parents[x["parent_run_id"]]
            mask = x["b"] == b
            keep = mask & _retained(x, {b: intervals[b]}) if b in intervals else np.zeros_like(mask)
            held["kept"] = _counts(x, keep)
            held["retained_D_fraction"] = held["kept"]["D"] / held["D"] if held["D"] else None
        for data in q.values():
            if data["quantiles"] is not None:
                data["quantiles"] = [z / 128 for z in data["quantiles"]]
        report.append({"bin": b, "nm_left_closed_right_open": [b/10, (b+1)/10],
                       "d_eligible": b in eligible, "S_interval": interval, "config": q, "parents": parents})
    return eligible, intervals, report


def _standardize(train, valid, eligible, contact_weighted):
    rows = []
    for b in eligible:
        mass = float(np.mean([np.mean(x["b"] == b) for x in train]))  # five parents/config
        means = {}
        for x in valid:
            mask = x["b"] == b
            w = x["n"][mask] if contact_weighted else np.ones(mask.sum(), dtype=int)
            if w.sum():
                means[x["config"]] = float(np.average(x["S"][mask] / 128, weights=w))
        rows.append({"bin": b, "training_all_conformation_mass": mass, "mean_S": means})
    shared = [r for r in rows if len(r["mean_S"]) == 2]
    total = sum(r["training_all_conformation_mass"] for r in shared)
    for r in rows:
        r["common_weight"] = r["training_all_conformation_mass"]/total if len(r["mean_S"]) == 2 else 0.0
    avg = {c: sum(r["common_weight"]*r["mean_S"][c] for r in shared) for c in CONFIG} if shared else {}
    return {"bins": rows, "means": avg, "C_minus_F": avg["AA-C"] - avg["AA-F"] if shared else None}


def _design(x, keep, knots, features):
    d = x["d_nm"][keep]
    return np.column_stack([np.ones_like(d), d * 10] +
                           [np.maximum(0, (d - t/10)*10) for t in knots] +
                           [x[f][keep]/128 for f in features])


def _fit(X, y, w):
    # Average contact loss; row y=k/n is sufficient for Bernoulli log loss.
    # Newton with line search and fixed convergence criteria; no intercept penalty.
    mu = float(w @ y)
    if not (0 < mu < 1):
        return None
    coef = np.zeros(X.shape[1])
    coef[0] = np.log(mu/(1-mu))
    lam = np.full(len(coef), RIDGE)
    lam[0] = 0.0
    def objective(t):
        eta = X @ t
        return w @ (np.logaddexp(0., eta) - y*eta) + .5 * (lam*t) @ t
    for _ in range(100):
        p = expit(X @ coef)
        grad = X.T @ (w * (p-y)) + lam*coef
        if np.max(np.abs(grad)) <= 1e-9:
            return coef
        hess = (X.T * (w*p*(1-p))) @ X + np.diag(lam)
        try:
            delta = np.linalg.solve(hess, grad)
        except np.linalg.LinAlgError:
            return None
        prev = objective(coef)
        for j in range(35):
            scale = .5**j
            trial = coef - scale*delta
            if objective(trial) <= prev - 1e-4*scale*(grad @ delta) + 2e-15:
                coef = trial
                break
        else:
            return None
    return None


def _models(train, intervals):
    bins = sorted(intervals)
    edges = sorted({t for b in bins for t in (b, b+1)})
    knots = edges[1:-1]   # each inner boundary of the actually supported bins
    masks = [_retained(x, intervals) & (x["n"] > 0) for x in train]
    diag = {"knots_nm": [t/10 for t in knots], "S_varies_within_bin": None,
            "S_adds_design_rank_over_d_G": None, "coefficients": {}, "failures": []}
    if not all(mask.any() for mask in masks):
        diag["failures"].append("training_parent_without_supported_contacts")
        return knots, {}, diag
    n = np.concatenate([x["n"][m] for x,m in zip(train,masks)])
    k = np.concatenate([x["k"][m] for x,m in zip(train,masks)])
    w = np.concatenate([x["n"][m]/x["n"][m].sum()/len(train) for x,m in zip(train,masks)])
    s = np.concatenate([x["S"][m] for x,m in zip(train,masks)])
    b = np.concatenate([x["b"][m] for x,m in zip(train,masks)])
    diag["S_varies_within_bin"] = any(np.ptp(s[b == z]) > 0 for z in np.unique(b))
    X = np.concatenate([_design(x,m,knots,("G","S")) for x,m in zip(train,masks)])
    diag["S_adds_design_rank_over_d_G"] = bool(np.linalg.matrix_rank(X) > np.linalg.matrix_rank(X[:, :-1]))
    if not k.sum() or k.sum() == n.sum():
        diag["failures"].append("single_class")
        return knots, {}, diag
    fits = {}
    for model, features in MODELS.items():
        D = X[:, :-2] if model == "M0" else X[:, :-1] if model == "MG" else X if model == "MGS" else np.column_stack((X[:, :-2], X[:, -1]))
        coef = _fit(D, k/n, w)
        if coef is None or not np.isfinite(coef).all():
            diag["failures"].append("solver_nonconvergence:"+model)
            continue
        fits[model] = coef
        names = ["intercept", "d_over_0.10"] + [f"hinge_at_{t/10}_nm" for t in knots] + list(features)
        diag["coefficients"][model] = dict(zip(names, map(float, coef)))
    return knots, fits, diag


def _distribution(x, mask, weight):
    w = weight[mask]
    return {f: {str(i): int(v) for i,v in enumerate(_hist(x[f][mask], w)) if v} for f in ("S","G")}


def _parent(x, intervals, knots, fits, d_eligible=None):
    ok = _retained(x, intervals)
    cm = ok & (x["n"] > 0)
    n, k = x["n"], x["k"]
    D, keepD = int(n.sum()), int(n[ok].sum())
    bins = []
    reasons = {k: {"conformations": 0, "D": 0} for k in
               ("outside_training_d_support", "no_joint_S_interval", "below_S_interval", "above_S_interval")}
    d_eligible = set(intervals if d_eligible is None else d_eligible)
    for b in np.unique(x["b"]):
        m = x["b"] == b
        counts = _counts(x,m)
        kc = _counts(x,m & ok)
        intervals_here = intervals.get(int(b))
        if intervals_here is None:
            rejected = {"no_joint_S_interval" if b in d_eligible else "outside_training_d_support": m}
        else:
            low, high = intervals_here
            rejected = {"below_S_interval": m & (x["S"] < low), "above_S_interval": m & (x["S"] > high)}
        for key, rejected_mask in rejected.items():
            reasons[key]["conformations"] += int(rejected_mask.sum())
            reasons[key]["D"] += int(n[rejected_mask].sum())
        bins.append({"bin": int(b), "full": counts, "kept": kc, "training_d_eligible": bool(b in d_eligible),
                     "training_S_interval": [z/128 for z in intervals_here] if intervals_here else None,
                     "contact_S_range": _range(x["S"][m & (n>0)]/128),
                     "retained_D_fraction": kc["D"]/counts["D"] if counts["D"] else None})
    out = {key: x[key] for key in ("run_id", "parent_run_id", "config", "batch", "packing", "window")}
    ones = np.ones_like(n)
    allm = np.ones(len(n), dtype=bool)
    out.update({"opportunities": 8*len(n), "D": D, "B_count": int(k.sum()),
                "B_fraction_full": int(k.sum())/D if D else None, "kept_D": keepD,
                "retained_D_fraction": keepD/D if D else None, "rejected_by_reason": reasons,
                "D_fraction_of_opportunities": D/(8*len(n)),
                "kept_B_count": int(k[ok].sum()), "B_observed": int(k[ok].sum())/keepD if keepD else None,
                "bins": bins, "kept_contact_bins": [r["bin"] for r in bins if r["kept"]["D"]],
                "histogram_counts_by_shell_index": {
                    "all_conformations": _distribution(x, allm, ones), "all_contacts": _distribution(x, allm, n),
                    "supported_conformations": _distribution(x, ok, ones), "supported_contacts": _distribution(x, ok, n)},
                "model": {}, "M0_minus_M1": None, "MG_minus_MGS": None})
    if not keepD or len(fits) != 4:
        return out
    for model, features in MODELS.items():
        p = expit(_design(x, cm, knots, features) @ fits[model])
        # Mixed successes/failures within a molecule-time are distinct partners:
        # never use (k/n-p)^2.
        L = (k[cm] @ (1-p)**2 + (n[cm]-k[cm]) @ p**2) / keepD
        pred = float(n[cm] @ p / keepD)
        out["model"][model] = {"prediction": pred, "brier": float(L),
                               "observed_minus_prediction": out["B_observed"]-pred}
    for a,b in (("M0","M1"),("MG","MGS")):
        out[a+"_minus_"+b] = out["model"][a]["brier"]-out["model"][b]["brier"]
    return out


def _stats(values, required):
    v = [float(z) for z in values if z is not None]
    return {"n": len(v), "mean": float(np.mean(v)) if len(v) == required else None,
            "range_available": _range(v), "positive": sum(z > 0 for z in v),
            "negative": sum(z < 0 for z in v), "zero": sum(z == 0 for z in v)}


def _summarize(parents, required):
    out = {}
    for cfg in CONFIG:
        xs = [x for x in parents if x["config"] == cfg]
        out[cfg] = {key: _stats([x[key] for x in xs], required)
                    for key in ("B_fraction_full", "retained_D_fraction", "B_observed", "M0_minus_M1", "MG_minus_MGS")}
        for m in MODELS:
            out[cfg][m] = {key: _stats([x["model"].get(m,{}).get(key) for x in xs], required)
                           for key in ("prediction","brier","observed_minus_prediction")}
        hist = {}
        for pop in ("all_conformations","all_contacts","supported_conformations","supported_contacts"):
            hist[pop] = {}
            for f in ("S","G"):
                raw = [x["histogram_counts_by_shell_index"][pop][f] for x in xs]
                totals = [sum(h.values()) for h in raw]
                keys = sorted(set().union(*(h.keys() for h in raw)),key=int)
                hist[pop][f] = {"pooled_counts": {k: sum(h.get(k,0) for h in raw) for k in keys},
                    "equal_parent_probability": ({k: sum(h.get(k,0)/n for h,n in zip(raw,totals))/required
                                                   for k in keys} if len(raw) == required and all(totals) else None)}
        out[cfg]["histograms_by_shell_index"] = hist
    gap = {}
    for m in MODELS:
        vals = [out[c][m]["observed_minus_prediction"]["mean"] for c in CONFIG]
        gap[m] = vals[0]-vals[1] if None not in vals else None
    shrink = abs(gap["M0"])-abs(gap["M1"]) if None not in (gap["M0"], gap["M1"]) else None
    return {"config": out, "residual_C_minus_F": gap, "abs_R0_minus_abs_R1": shrink}


def evaluate(rows):
    """Score a *complete* adapter-validated 12-FAR-run, two-window joined cohort.

    Invalid identity/grid/geometry/counts raise ValueError. Scientific lack of
    support, a single outcome class or solver failure instead returns reported
    unavailable results. No approval, inference or physical size threshold is
    implied by the engineering diagnostics.
    """
    boxes = _prepare(rows)
    folds, parents = [], []
    for hold in SPLITS:
        train = [boxes[c,*pair,"primary"] for c in CONFIG for pair in SPLITS if pair != hold]
        elig, intervals, support = _support(train)
        knots, fits, model_diag = _models(train, intervals)
        fold = {"held_batch": hold[0], "held_packing": hold[1],
                "training_primary_parents": [x["parent_run_id"] for x in train],
                "d_eligible_bins": elig, "d_S_overlap_bins": sorted(intervals), "support": support,
                "models": model_diag, "windows": {}}
        for win in WINDOW:
            valid = [boxes[c,*hold,win] for c in CONFIG]
            result = [_parent(x, intervals, knots, fits, elig) for x in valid]
            parents.extend(result)
            fold["windows"][win] = {
                "held_parents": [x["parent_run_id"] for x in valid],
                "shared_held_contact_bins": sorted(set(result[0]["kept_contact_bins"]) & set(result[1]["kept_contact_bins"])),
                "S_fixed_d_all": _standardize(train, valid, elig, False),
                "S_fixed_d_contact": _standardize(train, valid, elig, True)}
        folds.append(fold)
    windows = {}
    for win in WINDOW:
        rows_win = [x for x in parents if x["window"] == win]
        sm = _summarize(rows_win, 6)
        sm["batch"] = {ba: _summarize([x for x in rows_win if x["batch"] == ba], 3) for ba in ("A","B")}
        for kind in ("S_fixed_d_all", "S_fixed_d_contact"):
            sm[kind+"_C_minus_F"] = _stats([f["windows"][win][kind]["C_minus_F"] for f in folds],6)
            for c in CONFIG:
                sm["config"][c][kind] = _stats([f["windows"][win][kind]["means"].get(c) for f in folds],6)
            for ba in ("A","B"):
                part = [f["windows"][win][kind] for f in folds if f["held_batch"] == ba]
                sm["batch"][ba][kind+"_C_minus_F"] = _stats([p["C_minus_F"] for p in part],3)
                for c in CONFIG:
                    sm["batch"][ba]["config"][c][kind] = _stats([p["means"].get(c) for p in part],3)
        windows[win] = sm
    # Stop criteria and direction summaries are not an automatic acceptance rule.
    primary = [x for x in parents if x["window"] == "primary"]
    full_support = all(x["retained_D_fraction"] is not None and x["retained_D_fraction"] >= .5 and
                       len(x["model"]) == 4 for x in primary) and all(
                           len(f["windows"]["primary"]["shared_held_contact_bins"]) >= 2 for f in folds)
    def positive(v):
        return None if v is None else bool(v > 0)
    conditions = {}
    for win, sm in windows.items():
        conditions[win] = {
            "S_fixed_d_all_C_gt_F": positive(sm["S_fixed_d_all_C_minus_F"]["mean"]),
            "M1_gain_mean_positive": {c: positive(sm["config"][c]["M0_minus_M1"]["mean"]) for c in CONFIG},
            "M1_at_least_four_positive": {c: sm["config"][c]["M0_minus_M1"]["positive"] >= 4
                    if sm["config"][c]["M0_minus_M1"]["n"] == 6 else None for c in CONFIG},
            "MGS_gain_mean_positive": {c: positive(sm["config"][c]["MG_minus_MGS"]["mean"]) for c in CONFIG},
            "gap_shrinks": positive(sm["abs_R0_minus_abs_R1"])}
    beta = {m: _stats([f["models"]["coefficients"].get(m,{}).get("S") for f in folds],6) for m in ("M1","MGS")}
    return {"protocol": "WFD_CANDIDATE_20261205", "folds": folds, "parents": parents, "windows": windows,
            "histogram_key_units": "shell_direction_count_divide_by_128_for_S_or_G",
            "fit_contract": {"training_window": "primary", "ridge_slope_penalty_multiplier": RIDGE/2,
                 "intercept_penalized": False, "weights": "equal_config_then_parent_then_contact",
                 "d_width_nm": .1, "S_interval": "closed_5th_to_95th_weighted_inverse_ECDF_intersection",
                 "d_bin_eligibility": "each_config_4_train_parents_with_at_least_10_distinct_contact_times",
                 "support_gate_two_bins": "shared_contact_bins_in_each_held_two_config_split",
                 "spline_knots": "all_internal_boundaries_of_jointly_supported_distance_bins"},
            "primary_support_gate": "met" if full_support else "stop_limited_support_or_unestimable",
            "fixed_d_S_variation_each_training_fold": [f["models"]["S_varies_within_bin"] for f in folds],
            "S_distinguishable_from_d_G_each_training_fold": [f["models"]["S_adds_design_rank_over_d_G"] for f in folds],
            "beta_sign_evidence": beta, "direction_diagnostics": conditions,
            "inference": "not_adjudicated",
            "unlocked": ["minimum_meaningful_heldout_gain", "coefficient_direction_aggregation",
                         "equivalence_magnitude_and_parent_uncertainty_method"],
            "limits": ["same_trajectory_late_window_not_replication", "config_labels_not_model_inputs",
                       "overlapping_training_folds_no_fold_t_test", "no_causal_or_equivalence_claim",
                       "source_replay_and_feature_seal_external", "1ns_contact_population_not_old_100ps_pool"]}
