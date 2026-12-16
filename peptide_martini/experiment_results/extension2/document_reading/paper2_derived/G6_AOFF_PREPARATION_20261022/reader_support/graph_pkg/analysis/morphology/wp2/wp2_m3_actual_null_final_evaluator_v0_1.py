"""WP2 adapted-M3 ACTUAL-NULL final evaluator (CANDIDATE v0.1) -- the single production entry that consumes
the actual-null runner's per-config outcomes (stage 7-8 common-null) and renders the null verdict. It REUSES
the accepted verifier math (`wp2_m3_association_null_verifier_v0_1`) and adds NO new statistics; it only
enforces, on REAL results, the three scientific-release gates the synthetic verifier cannot:

  * FE-1  exact panel: EXACTLY the 38 canonical panel38 keys, EXACTLY 1000 samples/sequence, ordinals 0..999,
          box_replicate == 1 + ordinal % 6, every config placed all 1200.
  * FE-3  exact 228-row box manifest: a (sequence, s1..s6) 38x6 table (NOT six global boxes); every sample's
          box is drawn from its OWN sequence's replicate row.
  * global primary -> backup -> NO-GO rule selection (per-sequence P-null Clopper-Pearson upper <= 0.01), with
          the dual-failure graph pinned to primary (via the verifier's select_rule).
  * FE-2  real nondegeneracy: for the analysis graph rule, per sequence the minimum achievable
          p_geom(L=1200) = (1 + #{null_largest >= 1200}) / (B+1) must be <= alpha -- actually computed from the
          null largest-component values, not asserted by a receipt string.

This module is the production entry (its correctness is tested with synthetic outcome fixtures); it never runs
gmx / martinize2, reads no real trajectory, and computes no per-frame F/D/P state (that is L0-deferred). It is
fail-closed: any structural / gate violation raises FinalEvaluatorError.
"""
from __future__ import annotations

import hashlib
import json
import os
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import wp2_m3_association_null_verifier_v0_1 as V   # noqa: E402
import wp2_m3_exact38_registry_v0_2 as registry_mod  # noqa: E402

STATUS = "ACTUAL_NULL_FINAL_EVALUATOR / PRODUCTION_ENTRY"
SCHEMA = "adapted-m3-actual-null-final-evaluation-v0.1"
_CANON = tuple(sorted(registry_mod.CANONICAL_SEQUENCES))     # canonical panel38 (38 keys)
_B = V.SAMPLES_PER_SEQUENCE                                  # 1000
_NBOX = V.N_BOXES                                            # 6 (s1..s6)
_NMOL = V.N_MOLECULES                                        # 1200
_ALPHA = V.F_TAIL_ALPHA                                      # 0.01
_RULE_KEY = {V.PRIMARY_RULE: "primary", V.BACKUP_RULE: "backup"}


class FinalEvaluatorError(Exception):
    """Fail-closed refusal in the actual-null final evaluator."""


def _require(cond, err):
    if not cond:
        raise FinalEvaluatorError(err)


def _is_int(x):
    return type(x) is int                                    # rejects bool


def _digest(value):
    return hashlib.sha256(json.dumps(value, sort_keys=True, separators=(",", ":"),
                                     ensure_ascii=False, allow_nan=False).encode("utf-8")).hexdigest()


def _validate_box_manifest(box_manifest):
    """FE-3: the manifest is a 38x6 (sequence, replicate 1..6) table = 228 rows; not 6 global boxes."""
    _require(isinstance(box_manifest, dict) and set(box_manifest) == set(_CANON), "FE3:manifest_keys_ne_panel38")
    rows = 0
    for seq in _CANON:
        reps = box_manifest[seq]
        _require(isinstance(reps, dict) and set(reps) == set(range(1, _NBOX + 1)), "FE3:replicates_ne_1_6:%s" % seq)
        for r in range(1, _NBOX + 1):
            box_id = reps[r]
            _require(isinstance(box_id, str) and box_id, "FE3:box_id_bad:%s:%d" % (seq, r))
            rows += 1
    _require(rows == len(_CANON) * _NBOX, "FE3:row_count_ne_228:%d" % rows)     # 38 * 6 = 228
    return rows


def _validate_and_split(null_results, box_manifest):
    """FE-1 structure + bind each sample to its own sequence's box; return per-sequence primary/backup arrays."""
    _require(isinstance(null_results, dict) and set(null_results) == set(_CANON), "FE1:sequence_set_ne_panel38")
    per = {}
    for seq in _CANON:
        samples = (null_results[seq] or {}).get("samples") if isinstance(null_results[seq], dict) else None
        _require(isinstance(samples, list) and len(samples) == _B, "FE1:samples_ne_1000:%s" % seq)
        p_x, prim_L, back_L, ords = 0, [], [], set()
        for s in samples:
            _require(isinstance(s, dict), "FE1:sample_not_dict:%s" % seq)
            o = s.get("ordinal")
            _require(_is_int(o) and 0 <= o < _B and o not in ords, "FE1:ordinal_bad:%s" % seq)
            ords.add(o)
            _require(_is_int(s.get("box_replicate")) and s["box_replicate"] == V.box_index_for_ordinal(o),
                     "FE1:box_replicate_ne_map:%s:%s" % (seq, o))
            _require(box_manifest[seq].get(s["box_replicate"]), "FE3:sample_box_not_in_manifest:%s:%s" % (seq, o))
            _require(s.get("placed") == _NMOL and _is_int(s.get("placed")), "FE1:placed_ne_1200:%s:%s" % (seq, o))
            for rk in ("primary", "backup"):
                blk = s.get(rk)
                _require(isinstance(blk, dict) and _is_int(blk.get("p_assoc")) and blk["p_assoc"] in (0, 1)
                         and _is_int(blk.get("largest_n")) and 0 <= blk["largest_n"] <= _NMOL,
                         "FE1:rule_block_bad:%s:%s:%s" % (seq, o, rk))
            p_x += s["primary"]["p_assoc"]
            prim_L.append(s["primary"]["largest_n"])
            back_L.append(s["backup"]["largest_n"])
        _require(ords == set(range(_B)), "FE1:ordinals_ne_0_999:%s" % seq)
        per[seq] = {"x_primary": p_x,
                    "x_backup": sum(s["backup"]["p_assoc"] for s in samples),
                    "largest": {"primary": prim_L, "backup": back_L}}
    return per


def _nondegeneracy(per, rule_key):
    """FE-2: per sequence, min achievable p_geom at L=1200 (= (1+#{null_largest>=1200})/(B+1)) must be <= alpha."""
    out = {}
    for seq in _CANON:
        p_geom_1200 = V.f_tail_p_geom(_NMOL, per[seq]["largest"][rule_key], _B)
        out[seq] = p_geom_1200
        _require(p_geom_1200 <= _ALPHA + 1e-12, "FE2:degenerate_nondegeneracy:%s:%r" % (seq, p_geom_1200))
    return out


def run_actual_null_final_evaluation(null_results, box_manifest):
    """Single production entry. `null_results` = {seq: {"samples": [{ordinal, box_replicate, placed,
    primary:{p_assoc,largest_n}, backup:{p_assoc,largest_n}}]*1000}} for the 38 panel38 sequences;
    `box_manifest` = {seq: {1..6: box_id}}. Returns the fail-closed null verdict receipt."""
    _validate_box_manifest(box_manifest)                                       # FE-3
    per = _validate_and_split(null_results, box_manifest)                       # FE-1

    primary_gate = V.p_null_gate({s: per[s]["x_primary"] for s in _CANON})      # P-null under primary
    backup_gate = None
    if not primary_gate["primary_ok"]:
        backup_gate = V.p_null_gate({s: per[s]["x_backup"] for s in _CANON})    # global backup
    selection = V.select_rule(primary_gate["primary_ok"], bool(backup_gate and backup_gate["primary_ok"]))

    rule_key = _RULE_KEY[selection["analysis_graph_rule"]]                      # primary on NO-GO (item 3)
    nondeg = _nondegeneracy(per, rule_key)                                      # FE-2 on the analysis graph rule

    receipt = {
        "schema": SCHEMA, "status": STATUS,
        "fe1_exact_panel": {"sequences": len(_CANON), "samples_per_sequence": _B, "ordinals": "0..999"},
        "fe3_box_manifest_rows": len(_CANON) * _NBOX,
        "p_null_primary": {s: primary_gate["per_sequence"][s] for s in _CANON},
        "p_null_backup": ({s: backup_gate["per_sequence"][s] for s in _CANON} if backup_gate else None),
        "rule_selection": selection,
        "fe2_nondegeneracy_p_geom_L1200": nondeg,
        "analysis_graph_rule": selection["analysis_graph_rule"],
        "P_assoc_enabled": selection["P_assoc_enabled"],
        "lifecycle_topology": selection["lifecycle_topology"], "production": selection["production"],
    }
    receipt["evaluation_digest"] = _digest(receipt)
    return receipt
