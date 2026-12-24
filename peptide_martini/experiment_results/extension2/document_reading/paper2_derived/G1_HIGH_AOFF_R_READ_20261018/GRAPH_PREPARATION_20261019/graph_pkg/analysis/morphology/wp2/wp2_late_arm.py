"""Analysis of the late window with the main-window functions."""
from __future__ import annotations

import wp2_bundle_reducer as B
import wp2_bundle_functions as W
import wp2_reducer_functions as RF
import gate1b_late_marks_reduce as FROZEN

CELL5_ID = "late_jointF5_m3"
LATE_ORIGIN_PS = 300500
LATE_LAST_PS = 599500  # late window end (6 x 50 ns)
ALIAS_SHIFT_PS = 300000
PRIMARY_DWELL_PS = 5000
_BLOCK = B.BLOCK_NS_PS


class LateArmError(Exception):
    pass


def alias_time(real_ps):
    if isinstance(real_ps, bool) or not isinstance(real_ps, int):
        raise LateArmError(f"late_time_not_int:{real_ps!r}")
    if not (LATE_ORIGIN_PS <= real_ps <= LATE_LAST_PS):
        raise LateArmError(f"late_time_out_of_window:{real_ps}")
    return real_ps - ALIAS_SHIFT_PS


def assert_block_formulas_agree(real_times):
    for t in real_times:
        real_block = (int(t) - LATE_ORIGIN_PS) // _BLOCK
        if real_block != B.block_index_of(alias_time(int(t))):
            raise LateArmError(f"late_block_formula_mismatch:{t}")


def joint_persistent_f5(main_frames, late_frames):
    late_hist = [{"planned_time_ps": int(f["real_time_ps"]), "state_raw": str(f["state_raw"])}
                 for f in late_frames]
    return FROZEN.joint_persistent_f_times(main_frames, late_hist, PRIMARY_DWELL_PS)


def _validate_late_frame(f):
    if isinstance(f.get("real_time_ps"), bool) or not isinstance(f.get("real_time_ps"), int):
        raise LateArmError(f"late_frame_real_time_not_int:{f.get('real_time_ps')!r}")
    if not isinstance(f.get("state_raw"), str):
        raise LateArmError(f"late_frame_state_not_str:{f.get('state_raw')!r}")
    for c in ("component_is_finite", "measurement_analysis_eligible"):
        if not isinstance(f.get(c), bool):
            raise LateArmError(f"late_frame_{c}_not_bool:{f.get(c)!r}")


def project_late_run_marks(late_frames, persistent_f5_realtimes, representation=RF.MASS_WEIGHTED_REPR):
    rows = []
    for f in late_frames:
        _validate_late_frame(f)
        t_real = f["real_time_ps"]
        t_alias = alias_time(t_real)
        state = f["state_raw"]
        pf5 = t_real in persistent_f5_realtimes
        finite = f["component_is_finite"]
        mae = f["measurement_analysis_eligible"]
        k2 = f.get("kappa2")
        rows.append({
            "layer": "main",
            "is_qc": False,
            "representation": representation,
            "system_topology_state_raw": state,
            "persistent_F_5ns": pf5,
            "persistent_F_10ns": False,
            "largest_component_is_finite": finite,
            "measurement_analysis_eligible": mae,
            "measurement_computable": True,
            "relative_shape_anisotropy_kappa2": (k2 if mae else 0.5),
            "planned_time_ps": t_alias,
            "frame_index": t_alias // 20,
            "gate1_frame_eligible": bool(state == "F" and pf5 and finite and mae),
        })
    return rows


def cell5_marks(main_frames_by_run, late_frames_by_run, roster, representation=RF.MASS_WEIGHTED_REPR):
    marks = {}
    for seq in sorted(roster):
        for arm in ("B1", "B2"):
            for rid in roster[seq][arm]:
                if rid not in main_frames_by_run or rid not in late_frames_by_run:
                    raise LateArmError(f"missing_main_or_late_history:{rid}")
                for f in late_frames_by_run[rid]:
                    _validate_late_frame(f)
                pf5 = joint_persistent_f5(main_frames_by_run[rid], late_frames_by_run[rid])
                assert_block_formulas_agree([f["real_time_ps"] for f in late_frames_by_run[rid]])
                rows = project_late_run_marks(late_frames_by_run[rid], pf5, representation)
                RF.validate_marks_rows(rows)
                marks[rid] = rows
    return marks


def build_cell5(main_frames_by_run, late_frames_by_run, roster):
    marks = cell5_marks(main_frames_by_run, late_frames_by_run, roster)
    support = B.cell_support(marks, roster, "F5", 3)
    shape = B.cell_shape(support["_endpoints"])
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


def assert_late_representation_covers_icc(icc_domain_S, measured_domain):
    icc_ctx = W.support_context("late", CELL5_ID, list(icc_domain_S))
    rep_ctx = W.support_context("late", CELL5_ID, sorted(set(map(str, measured_domain))))
    try:
        W.assert_matching_support(icc_ctx, rep_ctx)
    except W.Gate1bLateMarksReduceError as exc:
        raise LateArmError(
            f"late_representation_domain_ne_icc:measured={len(set(measured_domain))}_of_icc={len(icc_domain_S)}"
        ) from exc


def compose_late_arm(core, cell5):
    if cell5.get("votes") is not False:
        raise LateArmError("cell5_must_be_non_voting")
    if cell5.get("cell_id") != CELL5_ID:
        raise LateArmError(f"unexpected_cell5_id:{cell5.get('cell_id')!r}")
    new_core = {k: v for k, v in core.items() if k != "output_digest"}
    new_core["per_cell"] = {**core["per_cell"], CELL5_ID: cell5}
    new_core["output_digest"] = B._digest(new_core)
    return new_core
