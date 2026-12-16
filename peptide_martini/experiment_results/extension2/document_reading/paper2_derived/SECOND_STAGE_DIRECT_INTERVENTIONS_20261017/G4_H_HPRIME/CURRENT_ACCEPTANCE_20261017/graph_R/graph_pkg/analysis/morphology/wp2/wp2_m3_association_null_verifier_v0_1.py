"""WP2 adapted-M3 matched static null -- SYNTHETIC VERIFIER (CANDIDATE v0.1).

Pure-synthetic verifier for the null one-page candidate spec
(experiment_results/extension2/M3_ADAPTED_ASSOCIATION_NULL_CANDIDATE_SPEC_v0.2.md). It checks only the DETERMINISTIC and
STATISTICAL cores that can be validated without any real data:

  * seed derivation, golden-anchored (AMF/0 = 1650411872, YWK/999 = 1393654389), ordinal in 0..999;
  * the s1-s6 box map  box = s{1 + ordinal % 6};
  * the P-null one-sided 95% Clopper-Pearson gate (x=4 -> 0.00912995 PASS, x=5 -> 0.01048408 FAIL at n=1000);
  * the F-tail Monte-Carlo exceedance p_geom = (1 + #{null >= observed}) / (B + 1), ties in the upper tail;
  * the raw-state priority NA_technical > P > F > D;
  * the global primary -> backup -> NO-GO fallback, with NO-GO -> P_assoc disabled and the M3 lifecycle marks
    topology = NOT_ESTIMABLE + production STOP, while analysis continues F/marks on a DETERMINATE graph
    (analysis_graph_rule = primary/bead-disjoint);
  * an exact-key, typed candidate-receipt schema.

STATUS: SYNTHETIC_NULL_CANDIDATE_ACCEPTED / CLUSTER_ASSETS_UNBOUND / NOT_FROZEN (design accepted 2026-08-19;
cluster assets bound only after Lane A / preparation; final freeze is a separate user sign-off). Items that
change scientific release (canonical panel38 exact-38/exact-1000 enforcement; real p_geom(L=1200)<=0.01
execution) are DEFERRED to the future actual-null runner's single final evaluator, not enforced here. This
module NEVER calls gmx / martinize2 (there is no
subprocess import), reads no real trajectory, and produces no real scientific null value. The packing-radii
bytes + M3 resolver, the 38-row cg_mono manifest, and the s1-s6 actual boxes are cluster assets bound only
after Lane A / preparation. Excludes SASA / H0.
"""
from __future__ import annotations

import hashlib
import json
import math

STATUS = "SYNTHETIC_NULL_CANDIDATE_ACCEPTED / CLUSTER_ASSETS_UNBOUND / NOT_FROZEN"
SCHEMA = "adapted-m3-association-null-verifier-v0.1"
CANDIDATE_RECEIPT_SCHEMA = "adapted-m3-association-null-candidate-v0.3"

NULL_SEED_NAMESPACE = "adapted-m3-association-null-v0.2-20260819"   # fixed; date is a protocol id
SEED_DERIVATION = "sha256(namespace\\0sequence\\0ordinal)[:8] big-endian ; seed = 1 + value % (2**31 - 2)"
_SEED_MOD = 2 ** 31 - 2
GOLDEN_SEEDS = {("AMF", 0): 1650411872, ("YWK", 999): 1393654389}

SAMPLES_PER_SEQUENCE = 1000
N_SEQUENCES = 38
N_MOLECULES = 1200
N_BOXES = 6                                        # s1..s6 (master-plan M3-8)
INSERT_RADIUS_NM = 0.21
BOX_ROUNDTRIP_TOL_NM = 1e-4

P_NULL_CONF = 0.95                                 # one-sided
P_NULL_MAX_UPPER = 0.01
P_NULL_ALLOWED_X_AT_1000 = 4
F_TAIL_B = 1000
F_TAIL_ALPHA = 0.01
STATE_PRIORITY = ("NA_technical", "P", "F", "D")
PRIMARY_RULE = "bead_disjoint_matching_ge_2"
BACKUP_RULE = "residue_disjoint_matching_ge_2"
BACKUP_ACTIVATION = "global_all_38_only_if_primary_fails_pre_registered_P_null_gate"   # contract L36
F_TAIL_NONDEGENERACY = "min_achievable_p_geom_at_L_1200_le_0.01"                       # contract L73


class NullVerifierError(Exception):
    """Fail-closed refusal in the synthetic null verifier."""


def _require(cond, err):
    if not cond:
        raise NullVerifierError(err)


def _is_int(x):
    return type(x) is int                          # rejects bool (type(True) is bool)


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     ensure_ascii=False, allow_nan=False).encode("utf-8")).hexdigest()


# ---- seed derivation (exact mirror of association_null.py:_seed) --------------------------------------
def derive_seed(sequence, ordinal, namespace=NULL_SEED_NAMESPACE):
    _require(isinstance(namespace, str) and namespace, "namespace_empty")
    _require(isinstance(sequence, str) and sequence, "sequence_empty")
    _require(_is_int(ordinal) and 0 <= ordinal < SAMPLES_PER_SEQUENCE, "ordinal_out_of_range")   # 0..999
    payload = ("%s\0%s\0%d" % (namespace, sequence, ordinal)).encode("ascii")
    value = int.from_bytes(hashlib.sha256(payload).digest()[:8], "big")
    return 1 + value % _SEED_MOD


def box_index_for_ordinal(ordinal):
    """s1-s6 box map: box = s{1 + ordinal % 6}. Returns the 1-based box index (1..6)."""
    _require(_is_int(ordinal) and 0 <= ordinal < SAMPLES_PER_SEQUENCE, "ordinal_out_of_range")
    return 1 + ordinal % N_BOXES


def seed_box_grid_digest(sequences):
    """Build the 38x1000 (seed, box) grid, enforce global seed uniqueness, verify the golden anchors, and
    return a canonical digest. `sequences` = canonical panel38 order (exactly 38 unique strings)."""
    _require(isinstance(sequences, list) and len(sequences) == N_SEQUENCES, "sequences_count_ne_38")
    _require(len(set(sequences)) == N_SEQUENCES, "sequences_not_unique")
    grid, seen = [], {}
    for seq in sequences:
        row = []
        for ordinal in range(SAMPLES_PER_SEQUENCE):
            sd = derive_seed(seq, ordinal)
            _require(sd not in seen, "seed_collision:%s/%d~%s/%d" % ((seq, ordinal) + seen.get(sd, ("", -1))))
            seen[sd] = (seq, ordinal)
            row.append([sd, box_index_for_ordinal(ordinal)])
        grid.append(row)
    for (seq, ordinal), expected in GOLDEN_SEEDS.items():
        if seq in sequences:
            _require(derive_seed(seq, ordinal) == expected, "golden_seed_mismatch:%s/%d" % (seq, ordinal))
    return _digest(grid)


def assert_seeds_disjoint(sequences, other_seed_sets):
    """Verify the 38x1000 null seeds do not intersect any provided production seed set (e.g. M3-1368 /
    M2.1-B2-684). The real production sets are cluster assets; pass them at binding time."""
    _require(isinstance(other_seed_sets, dict), "other_seed_sets_not_dict")
    null_seeds = {derive_seed(s, o) for s in sequences for o in range(SAMPLES_PER_SEQUENCE)}
    for name, other in other_seed_sets.items():
        inter = null_seeds & set(other)
        _require(not inter, "seed_intersection:%s:%d" % (name, len(inter)))
    return len(null_seeds)


# ---- P-null: one-sided Clopper-Pearson upper bound ---------------------------------------------------
def _binom_cdf(x, n, p):
    """P(K <= x) for K ~ Binomial(n, p), stable via lgamma-based log-pmf."""
    if p <= 0.0:
        return 1.0
    if p >= 1.0:
        return 0.0
    lp, l1p = math.log(p), math.log1p(-p)
    total = 0.0
    for k in range(x + 1):
        logc = math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
        total += math.exp(logc + k * lp + (n - k) * l1p)
    return total


def clopper_pearson_upper(x, n, conf=P_NULL_CONF):
    """One-sided (conf) upper bound: the U solving BinomCDF(x; n, U) = 1 - conf (bisection, no interpolation)."""
    _require(_is_int(x) and _is_int(n) and n > 0 and 0 <= x <= n, "cp_bad_x_n")
    _require(isinstance(conf, float) and 0.0 < conf < 1.0, "cp_bad_conf")
    if x == n:
        return 1.0
    alpha = 1.0 - conf
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = (lo + hi) / 2.0
        if _binom_cdf(x, n, mid) > alpha:          # CDF is decreasing in p
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def p_null_gate(x_by_sequence, n=SAMPLES_PER_SEQUENCE):
    """Per-sequence P-null verdict. Each sequence PASSES iff its one-sided 95% CP upper <= 0.01
    (equivalently x <= 4 at n=1000). Returns {primary_ok, per_sequence:{seq:{x,upper,pass}}}."""
    _require(isinstance(x_by_sequence, dict) and x_by_sequence, "x_by_sequence_empty")
    per, ok = {}, True
    for seq, x in x_by_sequence.items():
        _require(isinstance(seq, str) and seq, "seq_key_bad")
        _require(_is_int(x) and 0 <= x <= n, "x_out_of_range:%s" % seq)
        upper = clopper_pearson_upper(x, n)
        passed = upper <= P_NULL_MAX_UPPER
        per[seq] = {"x": x, "upper": upper, "pass": passed}
        ok = ok and passed
    return {"primary_ok": ok, "n": n, "per_sequence": per}


# ---- F-tail: conservative Monte-Carlo exceedance -----------------------------------------------------
def f_tail_p_geom(observed_largest, null_largest, b=F_TAIL_B):
    """p_geom = (1 + #{null_largest >= observed}) / (B + 1). Ties count in the UPPER tail (>=); no
    quantile interpolation. `null_largest` must have exactly B entries."""
    _require(_is_int(observed_largest) and 0 <= observed_largest <= N_MOLECULES, "observed_largest_bad")
    _require(isinstance(null_largest, list) and len(null_largest) == b, "null_largest_len_ne_B")
    for v in null_largest:
        _require(_is_int(v) and 0 <= v <= N_MOLECULES, "null_largest_value_bad")
    count = sum(1 for v in null_largest if v >= observed_largest)      # >= : ties in upper tail
    return (1 + count) / (b + 1)


# ---- raw state (priority) ----------------------------------------------------------------------------
def raw_state(*, technical_na, p_assoc_enabled, winding_rank_gt0, p_geom, alpha=F_TAIL_ALPHA):
    """Raw instantaneous state by frozen priority NA_technical > P > F > D."""
    for flag in (technical_na, p_assoc_enabled, winding_rank_gt0):
        _require(isinstance(flag, bool), "state_flag_not_bool")
    _require(isinstance(p_geom, float) and math.isfinite(p_geom), "p_geom_not_finite")
    if technical_na:
        return "NA_technical"
    if p_assoc_enabled and winding_rank_gt0:
        return "P"
    if p_geom <= alpha:
        return "F"
    return "D"


# ---- global primary -> backup -> NO-GO fallback (with dual NO-GO semantics) ---------------------------
def select_rule(primary_all38_pass, backup_all38_pass):
    """Global rule selection (never per-sequence switching). On dual failure (NO-GO): P_assoc is disabled and
    the M3 lifecycle marks topology = NOT_ESTIMABLE + production STOP, BUT analysis may still compute F/marks --
    and that analysis is pinned to a DETERMINATE graph: analysis_graph_rule = the PRIMARY (bead-disjoint) rule.
    (Without a pinned graph, "continue F" would be undefined.)"""
    for flag in (primary_all38_pass, backup_all38_pass):
        _require(isinstance(flag, bool), "fallback_flag_not_bool")
    if primary_all38_pass:
        active, analysis_rule, p_enabled, topo, prod = PRIMARY_RULE, PRIMARY_RULE, True, "ESTIMABLE", "CONTINUE"
    elif backup_all38_pass:
        active, analysis_rule, p_enabled, topo, prod = BACKUP_RULE, BACKUP_RULE, True, "ESTIMABLE", "CONTINUE"
    else:
        active, analysis_rule, p_enabled, topo, prod = "P_assoc_NO_GO", PRIMARY_RULE, False, "NOT_ESTIMABLE", "STOP"
    return {"active_rule": active, "per_sequence_rule_switching": False,
            "P_assoc_enabled": p_enabled,                              # false only on dual failure
            "analysis_graph_rule": analysis_rule,                      # determinate graph for F/marks (primary on NO-GO)
            "analysis_continue_F_and_marks": True,                     # analysis contract, always
            "lifecycle_topology": topo, "production": prod}


# ---- exact-key, typed candidate-receipt schema -------------------------------------------------------
_UNBOUND = "CLUSTER_ASSETS_UNBOUND"
_RECEIPT_EXACT_KEYS = {
    "schema", "status", "namespace", "seed_derivation", "ordinal_range", "box_map",
    "samples_per_sequence", "n_sequences", "n_molecules", "n_boxes", "insert_radius_nm",
    "box_roundtrip_tolerance_nm", "state_priority", "t0_role", "p_null", "f_tail", "fallback",
    "cluster_assets", "exclusions",
}


def validate_candidate_receipt(receipt):
    """Exact-key, typed validation of a synthetic candidate receipt. Fail-closed; returns a digest."""
    _require(isinstance(receipt, dict), "receipt_not_dict")
    _require(set(receipt.keys()) == _RECEIPT_EXACT_KEYS, "receipt_key_set_ne")
    _require(receipt["schema"] == CANDIDATE_RECEIPT_SCHEMA, "schema_ne")
    _require(receipt["status"] == STATUS, "status_ne")
    _require(receipt["namespace"] == NULL_SEED_NAMESPACE, "namespace_ne")
    _require(receipt["seed_derivation"] == SEED_DERIVATION, "seed_derivation_ne")
    _require(receipt["ordinal_range"] == [0, SAMPLES_PER_SEQUENCE - 1], "ordinal_range_ne")
    _require(receipt["box_map"] == "box = s{1 + ordinal % 6}", "box_map_ne")
    _require(receipt["samples_per_sequence"] == SAMPLES_PER_SEQUENCE and _is_int(receipt["samples_per_sequence"]),
             "samples_per_sequence_ne")
    _require(receipt["n_sequences"] == N_SEQUENCES and _is_int(receipt["n_sequences"]), "n_sequences_ne")
    _require(receipt["n_molecules"] == N_MOLECULES and _is_int(receipt["n_molecules"]), "n_molecules_ne")
    _require(receipt["n_boxes"] == N_BOXES and _is_int(receipt["n_boxes"]), "n_boxes_ne")
    _require(receipt["insert_radius_nm"] == INSERT_RADIUS_NM, "insert_radius_ne")
    _require(receipt["box_roundtrip_tolerance_nm"] == BOX_ROUNDTRIP_TOL_NM, "box_roundtrip_ne")
    _require(receipt["state_priority"] == list(STATE_PRIORITY), "state_priority_ne")
    _require(receipt["t0_role"] == "starts_in_state_audit_only_not_null", "t0_role_ne")

    pn = receipt["p_null"]
    _require(isinstance(pn, dict) and set(pn) == {"one_sided_confidence", "max_upper", "allowed_x_at_1000"},
             "p_null_keys_ne")
    _require(pn["one_sided_confidence"] == P_NULL_CONF and pn["max_upper"] == P_NULL_MAX_UPPER
             and pn["allowed_x_at_1000"] == P_NULL_ALLOWED_X_AT_1000, "p_null_values_ne")

    ft = receipt["f_tail"]
    _require(isinstance(ft, dict) and set(ft) == {"statistic", "formula", "B", "alpha", "ties",
                                                  "quantile_interpolation", "nondegeneracy"}, "f_tail_keys_ne")
    _require(ft["statistic"] == "largest_associated_component_n_molecules"
             and ft["formula"] == "(1 + count(null_largest_n >= observed_largest_n)) / (B + 1)"
             and ft["B"] == F_TAIL_B and ft["alpha"] == F_TAIL_ALPHA
             and ft["ties"] == "count_in_upper_tail"
             and ft["quantile_interpolation"] == "forbidden"
             and ft["nondegeneracy"] == F_TAIL_NONDEGENERACY, "f_tail_values_ne")

    fb = receipt["fallback"]
    _require(isinstance(fb, dict) and set(fb) == {"primary_rule", "backup_rule", "backup_activation",
                                                  "per_sequence_rule_switching", "backup_failure"},
             "fallback_keys_ne")
    _require(fb["primary_rule"] == PRIMARY_RULE and fb["backup_rule"] == BACKUP_RULE
             and fb["backup_activation"] == BACKUP_ACTIVATION
             and fb["per_sequence_rule_switching"] is False, "fallback_values_ne")
    bfail = fb["backup_failure"]
    _require(isinstance(bfail, dict) and set(bfail) == {"analysis", "lifecycle_topology", "production"}
             and bfail["analysis"] == "continue_F_and_marks"
             and bfail["lifecycle_topology"] == "NOT_ESTIMABLE"
             and bfail["production"] == "STOP", "backup_failure_ne")

    ca = receipt["cluster_assets"]
    _require(isinstance(ca, dict) and set(ca) == {"packing_radii", "cg_mono_manifest", "actual_boxes_s1_s6"},
             "cluster_assets_keys_ne")
    for k, v in ca.items():
        _require(v == _UNBOUND, "cluster_asset_bound_in_candidate:%s" % k)   # must be UNBOUND in a candidate

    _require(receipt["exclusions"] == ["H0", "SASA", "real_scientific_value",
                                       "real_trajectory", "remote_gmx_execution"], "exclusions_ne")
    return _digest(receipt)


def candidate_receipt_template():
    """The canonical (all-cluster-assets-UNBOUND) candidate receipt this verifier accepts."""
    return {
        "schema": CANDIDATE_RECEIPT_SCHEMA, "status": STATUS, "namespace": NULL_SEED_NAMESPACE,
        "seed_derivation": SEED_DERIVATION, "ordinal_range": [0, SAMPLES_PER_SEQUENCE - 1],
        "box_map": "box = s{1 + ordinal % 6}", "samples_per_sequence": SAMPLES_PER_SEQUENCE,
        "n_sequences": N_SEQUENCES, "n_molecules": N_MOLECULES, "n_boxes": N_BOXES,
        "insert_radius_nm": INSERT_RADIUS_NM, "box_roundtrip_tolerance_nm": BOX_ROUNDTRIP_TOL_NM,
        "state_priority": list(STATE_PRIORITY), "t0_role": "starts_in_state_audit_only_not_null",
        "p_null": {"one_sided_confidence": P_NULL_CONF, "max_upper": P_NULL_MAX_UPPER,
                   "allowed_x_at_1000": P_NULL_ALLOWED_X_AT_1000},
        "f_tail": {"statistic": "largest_associated_component_n_molecules",
                   "formula": "(1 + count(null_largest_n >= observed_largest_n)) / (B + 1)",
                   "B": F_TAIL_B, "alpha": F_TAIL_ALPHA, "ties": "count_in_upper_tail",
                   "quantile_interpolation": "forbidden", "nondegeneracy": F_TAIL_NONDEGENERACY},
        "fallback": {"primary_rule": PRIMARY_RULE, "backup_rule": BACKUP_RULE,
                     "backup_activation": BACKUP_ACTIVATION,
                     "per_sequence_rule_switching": False,
                     "backup_failure": {"analysis": "continue_F_and_marks",
                                        "lifecycle_topology": "NOT_ESTIMABLE", "production": "STOP"}},
        "cluster_assets": {"packing_radii": _UNBOUND, "cg_mono_manifest": _UNBOUND,
                           "actual_boxes_s1_s6": _UNBOUND},
        "exclusions": ["H0", "SASA", "real_scientific_value", "real_trajectory", "remote_gmx_execution"],
    }
