"""WP2 cell5 late arm (joint-F5) PURE ADAPTER -- NEW module; composes the SEALED MAIN core read-only.

Does NOT modify the attested MAIN core (wp2_bundle_reducer / wp2_reducer_functions). cell5 projects the
real late window (300500..599500 ps) onto a deterministic main-compatible internal alias so the sealed
cell_support / cell_shape consume it WITHOUT reimplementing any statistic:

    real late time t_real in [300500, 599500]
    alias           t_alias = t_real - 300000   ->  [500, 299500]   (the MAIN block-0..5 grid)
    block           (t_real - 300500)//50000  ==  block_index_of(t_alias)   (asserted frame-by-frame)

Joint (main+late) F5 persistence is computed on the FULL 0-600 ns history via the frozen
joint_persistent_f_times -- NO restart at the 300 ns boundary. Only the internal alias is
main-compatible; the real window / real time / source stay in provenance.

The pure adapter is NON-VOTING and NON-FORMAL: representation stays
`pending_formal_late_common_support_recompute` and conditional_shape_bundle_state stays None until the
formal late-input closure (real B1 late re-derivation + B2 late production + mass/centroid both
representations + 228-run identity + same-domain guard). Even a future formal strong_GO NEVER overwrites
the MAIN headline verdict. Out of scope this round: late-F10, drift, A+ diagnostics, inventory, real XTC.
"""
from __future__ import annotations

import wp2_bundle_reducer as B          # SEALED MAIN core (read-only)
import wp2_bundle_functions as W        # frozen support_context / assert_matching_support
import wp2_reducer_functions as RF      # frozen enums / validate_marks_rows
import gate1b_late_marks_reduce as FROZEN   # frozen joint_persistent_f_times

CELL5_ID = "late_jointF5_m3"
LATE_ORIGIN_PS = 300500                 # late block-0 origin (real time)
LATE_LAST_PS = 599500                   # late window end (6 x 50 ns)
ALIAS_SHIFT_PS = 300000                 # alias = real - 300000  ->  300500 maps to the MAIN 500 origin
PRIMARY_DWELL_PS = 5000                 # F5 joint dwell
_BLOCK = B.BLOCK_NS_PS                   # 50 ns, from the sealed core


class LateArmError(Exception):
    pass


# ---------- deterministic late<->main-alias time mapping ----------
def alias_time(real_ps):
    """real late time (int, in [300500, 599500]) -> main-compatible alias (real - 300000)."""
    if isinstance(real_ps, bool) or not isinstance(real_ps, int):
        raise LateArmError(f"late_time_not_int:{real_ps!r}")
    if not (LATE_ORIGIN_PS <= real_ps <= LATE_LAST_PS):
        raise LateArmError(f"late_time_out_of_window:{real_ps}")
    return real_ps - ALIAS_SHIFT_PS


def assert_block_formulas_agree(real_times):
    """The real late block (t-300500)//50000 must equal the sealed MAIN block_index_of(alias(t)) for
    EVERY frame -- guards the alias constants against any off-by-one."""
    for t in real_times:
        real_block = (int(t) - LATE_ORIGIN_PS) // _BLOCK
        if real_block != B.block_index_of(alias_time(int(t))):
            raise LateArmError(f"late_block_formula_mismatch:{t}")


# ---------- joint (main+late) F5 persistence via the frozen kernel (no 300 ns restart) ----------
def joint_persistent_f5(main_frames, late_frames):
    """Set of REAL times that are persistent-F over the JOINT main+late history at F5.
    main_frames: [{planned_time_ps (real), state_raw}] (main history, already in the frozen schema).
    late_frames: rich late frame dicts [{real_time_ps, state_raw, ...}] -- projected to the frozen
    {planned_time_ps, state_raw} schema here. Thin call to the frozen kernel (no 300 ns restart)."""
    late_hist = [{"planned_time_ps": int(f["real_time_ps"]), "state_raw": str(f["state_raw"])}
                 for f in late_frames]
    return FROZEN.joint_persistent_f_times(main_frames, late_hist, PRIMARY_DWELL_PS)


# ---------- project real late frames onto ALIASED main-compatible marks rows ----------
def _validate_late_frame(f):
    """Enforce the rich late-frame contract with REAL types BEFORE projection -- never bool()-coerce, so a
    corrupt non-bool (e.g. the string 'False') can't be normalized truthy and slip past the sealed
    validate_marks_rows real-bool guard (which the projected row is later checked against)."""
    if isinstance(f.get("real_time_ps"), bool) or not isinstance(f.get("real_time_ps"), int):
        raise LateArmError(f"late_frame_real_time_not_int:{f.get('real_time_ps')!r}")
    if not isinstance(f.get("state_raw"), str):
        raise LateArmError(f"late_frame_state_not_str:{f.get('state_raw')!r}")
    for c in ("component_is_finite", "measurement_analysis_eligible"):
        if not isinstance(f.get(c), bool):
            raise LateArmError(f"late_frame_{c}_not_bool:{f.get(c)!r}")


def project_late_run_marks(late_frames, persistent_f5_realtimes, representation=RF.MASS_WEIGHTED_REPR):
    """One run's real late frames -> aliased main-schema marks rows the sealed cell_support consumes.
    Joint persistence decides persistent_F_5ns; a row is shape-eligible only when raw-F AND joint-
    persistent AND finite AND measurement-eligible. persistent_F_10ns is fixed False (late-F10 out of
    scope). The real window/time/source are NOT baked into the aliased row (kept in cell5 provenance)."""
    rows = []
    for f in late_frames:
        _validate_late_frame(f)                       # real-type contract; no silent bool() coercion
        t_real = f["real_time_ps"]
        t_alias = alias_time(t_real)
        state = f["state_raw"]
        pf5 = t_real in persistent_f5_realtimes
        finite = f["component_is_finite"]
        mae = f["measurement_analysis_eligible"]
        k2 = f.get("kappa2")
        rows.append({
            "layer": "main",                                  # ALIASED main-compatible; real window in provenance
            "is_qc": False,
            "representation": representation,
            "system_topology_state_raw": state,
            "persistent_F_5ns": pf5,
            "persistent_F_10ns": False,                       # late-F10 explicitly out of scope this round
            "largest_component_is_finite": finite,
            "measurement_analysis_eligible": mae,
            "measurement_computable": True,
            "relative_shape_anisotropy_kappa2": (k2 if mae else 0.5),   # validate enforces finiteness when mae
            "planned_time_ps": t_alias,
            "frame_index": t_alias // 20,
            "gate1_frame_eligible": bool(state == "F" and pf5 and finite and mae),
        })
    return rows


def cell5_marks(main_frames_by_run, late_frames_by_run, roster, representation=RF.MASS_WEIGHTED_REPR):
    """Aliased late marks per roster run (joint-F5 persistence + block-formula assertion + sealed validate)."""
    marks = {}
    for seq in sorted(roster):
        for arm in ("B1", "B2"):
            for rid in roster[seq][arm]:
                if rid not in main_frames_by_run or rid not in late_frames_by_run:
                    raise LateArmError(f"missing_main_or_late_history:{rid}")
                for f in late_frames_by_run[rid]:                    # real-type contract BEFORE persistence
                    _validate_late_frame(f)
                pf5 = joint_persistent_f5(main_frames_by_run[rid], late_frames_by_run[rid])
                assert_block_formulas_agree([f["real_time_ps"] for f in late_frames_by_run[rid]])
                rows = project_late_run_marks(late_frames_by_run[rid], pf5, representation)
                RF.validate_marks_rows(rows)                  # sealed validator (real bools, frozen enums)
                marks[rid] = rows
    return marks


# ---------- cell5 build (NON-VOTING, NON-FORMAL) ----------
def build_cell5(main_frames_by_run, late_frames_by_run, roster):
    """cell5 pure adapter: sealed cell_support + cell_shape over aliased late marks -> support + (est, rep).
    Representation is DEFERRED (formal late closure pending); NON-VOTING; can NEVER overwrite the headline."""
    marks = cell5_marks(main_frames_by_run, late_frames_by_run, roster)
    support = B.cell_support(marks, roster, "F5", 3)          # sealed statistic, not reimplemented
    shape = B.cell_shape(support["_endpoints"])               # est/rep (representation-free), carries _raw
    published = {k: v for k, v in shape.items() if k != "_raw_scale_primary"}
    published["representation_state"] = "pending_formal_late_common_support_recompute"
    published["conditional_shape_bundle_state"] = None
    published["representation_agreement"] = None
    return {
        "cell_id": CELL5_ID, "votes": False,
        "support": B._public_support(support), "shape": published,
        "provenance": {
            "window": "late", "real_window_ps": [LATE_ORIGIN_PS, LATE_LAST_PS], "alias_shift_ps": ALIAS_SHIFT_PS,
            "dwell": "F5", "required_blocks": 3,
            "joint_persistence": "main+late 0-600 ns, no 300 ns restart (frozen joint_persistent_f_times)",
            "formal_status": "NOT_FORMAL_pure_adapter",
            "note": "representation deferred; formal late input closure (real B1 late re-derivation + B2 late "
                    "production + mass/centroid both reps + 228-run identity + same-domain guard) NOT done; "
                    "cell5 is non-voting and can NEVER overwrite the MAIN headline verdict",
        },
    }


# ---------- cell5 same-domain guard (window='late'), reusing the sealed primitives ----------
def assert_late_representation_covers_icc(icc_domain_S, measured_domain):
    """The (future formal) late representation must cover the late ICC domain S exactly; a measured domain
    that is a strict subset -> STOP (mirrors the MAIN guard, window='late'). Reuses the frozen
    support_context + assert_matching_support -- no new statistic."""
    icc_ctx = W.support_context("late", CELL5_ID, list(icc_domain_S))
    rep_ctx = W.support_context("late", CELL5_ID, sorted(set(map(str, measured_domain))))
    try:
        W.assert_matching_support(icc_ctx, rep_ctx)
    except W.Gate1bLateMarksReduceError as exc:
        raise LateArmError(
            f"late_representation_domain_ne_icc:measured={len(set(measured_domain))}_of_icc={len(icc_domain_S)}"
        ) from exc


# ---------- compose cell5 into a MAIN core WITHOUT touching MAIN cells or the headline ----------
def compose_late_arm(core, cell5):
    """Attach cell5 to a MAIN core. The 4 MAIN cells and the headline verdict are LEFT UNCHANGED (cell5
    is non-voting and never overwrites the headline). Returns a new core with a recomputed digest."""
    if cell5.get("votes") is not False:
        raise LateArmError("cell5_must_be_non_voting")
    if cell5.get("cell_id") != CELL5_ID:
        raise LateArmError(f"unexpected_cell5_id:{cell5.get('cell_id')!r}")
    new_core = {k: v for k, v in core.items() if k != "output_digest"}
    new_core["per_cell"] = {**core["per_cell"], CELL5_ID: cell5}
    new_core["output_digest"] = B._digest(new_core)
    return new_core
