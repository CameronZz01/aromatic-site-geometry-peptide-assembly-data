"""Synthetic identity/statistic adaptation only; no production or scientific-result reads."""
from copy import deepcopy
import unittest

import first_paper_future_identity as I


NEW12 = ["EAS", "QAS", "EAF", "QAF", "EAW", "QAW", "DAS", "NAS", "DAF", "NAF", "DAW", "NAW"]


def original(**changes):
    args = dict(cohort_id="panel38", cohort_kind="original38", pipeline="M2", condition="low",
                sequence="AMF", replicate="s7", seed_namespace="c600-M2", seed_manifest_sha256="a" * 64)
    args.update(changes)
    return I.make_spec(**args)


def observations(spec, states=None):
    PM, _, _, _, _ = I._kernels()
    rows = []
    for identity in I.build_frame_rows(spec):
        slot = identity["logical_time_slot"]
        state = states[slot] if states is not None else "F"
        n = 0 if state == "NA_technical" else 6
        rows.append({"identity": identity, "state_raw": state, "component_is_finite": n > 0,
                     "n_molecules": n, "technical_reason": "synthetic_missing" if n == 0 else None,
                     "representations": {rep: {"measurement_computable": n > 0,
                                               "kappa2": .25 if n > 0 else None}
                                         for rep in PM.REPRESENTATION_MAP.values()}})
    return rows


class FutureIdentityTests(unittest.TestCase):
    def test_b3_b4_and_b2prime_exact_profiles(self):
        for pipeline in ("M2", "M3"):
            for rep in range(7, 13):
                spec = original(pipeline=pipeline, replicate="s%d" % rep)
                self.assertEqual(spec["arm"], pipeline + ("_B3" if rep <= 9 else "_B4"))
                self.assertEqual(spec["n_molecules"], 600)
                self.assertEqual(I.validate_spec(spec), spec)
        for rep in range(13, 16):
            spec = original(condition="high", replicate="s%d" % rep)
            self.assertEqual(spec["arm"], "M2_B2prime")
            self.assertEqual(spec["n_molecules"], 1200)
        for rep in ("s4", "s5", "s6"):
            with self.assertRaises(I.FutureIdentityError):
                original(condition="high", replicate=rep)
        with self.assertRaises(I.FutureIdentityError):
            original(condition="high", pipeline="M3", replicate="s13")

    def test_duration_is_not_a_new_replicate_and_main_late_identity_stable(self):
        short, long = original(), original(duration_ps=1200000)
        self.assertEqual(short["run_id"], long["run_id"])
        self.assertEqual(short["independent_run_id"], long["independent_run_id"])
        self.assertEqual(I.build_frame_rows(short), I.build_frame_rows(long)[:600])
        with self.assertRaises(I.FutureIdentityError):
            I.validate_batch_specs([short, long])

    def test_exact_slots_endpoints_and_physical_segment_not_window(self):
        segments = [dict(name="parent.xtc", start_ps=0, end_ps=600000, time_offset_ps=0, xtc_stride_ps=20),
                    dict(name="tail.xtc", start_ps=600000, end_ps=1200000, time_offset_ps=600000, xtc_stride_ps=20)]
        spec = original(duration_ps=1200000, segments=segments)
        rows = I.build_frame_rows(spec)
        self.assertEqual(len(rows), 1200)
        self.assertEqual([rows[i]["logical_time_ps"] for i in (0, 299, 300, 599, 600, 899, 900, 1199)],
                         [500, 299500, 300500, 599500, 600500, 899500, 900500, 1199500])
        self.assertNotIn(0, {r["logical_time_ps"] for r in rows})
        self.assertNotIn(600000, {r["logical_time_ps"] for r in rows})
        self.assertEqual(rows[300]["physical_segment"], "parent.xtc")
        self.assertEqual(rows[300]["analysis_window"], "late")
        self.assertEqual(rows[600]["physical_time_ps"], 500)
        self.assertEqual(rows[600]["physical_frame_index"], 25)
        self.assertEqual(rows[900]["analysis_window"], "post900")
        self.assertEqual(I.validate_frame_identity(rows[600], spec), rows[600])
        bad = deepcopy(rows[600]); bad["physical_frame_index"] = True
        with self.assertRaises(I.FutureIdentityError):
            I.validate_frame_identity(bad, spec)

    def test_segment_gaps_and_offsets_rejected(self):
        for change in ({"start_ps": 1000}, {"end_ps": 599000}, {"time_offset_ps": 500}, {"xtc_stride_ps": 10}):
            segment = dict(name="md.xtc", start_ps=0, end_ps=600000, time_offset_ps=0, xtc_stride_ps=20)
            segment.update(change)
            with self.assertRaises(I.FutureIdentityError):
                original(segments=[segment])

    def test_new12_both_conditions_and_explicit_quad_membership(self):
        for condition in ("low", "high"):
            for pipeline in ("M2", "M3"):
                for index in range(1, 7):
                    spec = original(cohort_id="chem12", cohort_kind="new12", cohort_sequences=NEW12,
                                    sequence="EAS", replicate="r%d" % index, pipeline=pipeline,
                                    condition=condition, seed_namespace="chem12-%s-%s" % (pipeline, condition))
                    self.assertIn("NEW12", spec["arm"])
                    self.assertEqual(spec["n_molecules"], 600 if condition == "low" else 1200)
        quad = original(cohort_id="quad18", cohort_kind="tetrapeptide", cohort_sequences=["EASF", "QASF"],
                        sequence="EASF", replicate="r1")
        self.assertEqual(quad["arm"], "M2_QUAD_LOW_A")
        with self.assertRaises(I.FutureIdentityError):
            original(cohort_id="quad18", cohort_kind="tetrapeptide", sequence="EASF", replicate="r1")
        with self.assertRaises(I.FutureIdentityError):
            original(cohort_id="chem12", cohort_kind="new12", cohort_sequences=NEW12[:-1], sequence="EAS", replicate="r1")

    def test_continuation8_parent_identity_and_no_new_seed(self):
        cases = [("M3", "high", "s1", "M3_B1_EXTENSION"), ("M3", "high", "s6", "M3_B2_EXTENSION"),
                 ("M2", "high", "s4", "M2_B2_EXTENSION"), ("M2", "high", "s13", "M2_B2prime_EXTENSION"),
                 ("M3", "low", "s7", "M3_B3_EXTENSION"), ("M2", "low", "s12", "M2_B4_EXTENSION")]
        for pipeline, condition, replicate, arm in cases:
            model = "martini21" if pipeline == "M2" else "adapted_m3"
            parent_id = "runs_panel38/cg_AMF_%s_path_%s" % (model, replicate)
            spec = original(cohort_id="time8", cohort_kind="continuation8", cohort_sequences=list(I.CONTINUATION_SEQUENCES),
                            pipeline=pipeline, condition=condition, replicate=replicate, duration_ps=1200000,
                            parent_run_id=parent_id)
            self.assertEqual(spec["arm"], arm)
            self.assertEqual(spec["independent_run_id"], parent_id)
            parent = {k: spec[k] for k in ("pipeline", "condition", "sequence", "replicate", "n_molecules",
                                          "seed_namespace", "seed_manifest_sha256")}
            parent.update(run_id=parent_id, arm=arm.removesuffix("_EXTENSION"))
            self.assertEqual(I.validate_parent_binding(spec, parent)["new_independent_replicates"], 0)
            parent["seed_manifest_sha256"] = "b" * 64
            with self.assertRaises(I.FutureIdentityError):
                I.validate_parent_binding(spec, parent)

    def test_derived_spec_fields_strict(self):
        for key, value in (("run_id", "runs_panel38/cg_AMF_martini21_path_s7"), ("expected_frames", 1200),
                           ("cpu_workers", True), ("arm", "M2_B1"), ("n_molecules", 1200)):
            spec = original(); spec[key] = value
            with self.assertRaises(I.FutureIdentityError):
                I.validate_spec(spec)

    def test_run_summary_uses_original_support_and_four_representations(self):
        spec = original()
        rows = observations(spec)
        result = I.summarize_observations(reversed(rows), spec=spec)
        PM, _, _, RF, REDUCER = I._kernels()
        import wp2_late_arm as LATE
        joint = LATE.joint_persistent_f5(
            [{"planned_time_ps": r["identity"]["logical_time_ps"], "state_raw": r["state_raw"]} for r in rows[:300]],
            [{"real_time_ps": r["identity"]["logical_time_ps"], "state_raw": r["state_raw"]} for r in rows[300:]])
        for rep in PM.REPRESENTATION_MAP.values():
            old_marks = LATE.project_late_run_marks([
                {"real_time_ps": r["identity"]["logical_time_ps"], "state_raw": r["state_raw"],
                 "component_is_finite": True, "measurement_analysis_eligible": True, "kappa2": .25}
                for r in rows[300:]], joint, rep)
            expected = REDUCER.run_support_from_rows(old_marks, "F5", 3, rep)
            self.assertEqual(result["windows"]["late"]["shape"][rep]["joint_F5"]["run_support"], expected)
            self.assertEqual(result["windows"]["main"]["shape"][rep]["F5"]["run_support"], expected)
        self.assertEqual(len(result["windows"]["late"]["raw_support_time_blocks"]), 6)
        self.assertEqual(result["windows"]["late"]["raw_support_time_blocks"][0]["real_first_ps"], 300500)
        self.assertEqual(result["frames"][300]["identity"]["analysis_window"], "late")
        self.assertFalse(result["windows_are_new_replicates"])

    def test_no_future_window_borrowing_and_no_boundary_restart(self):
        long = original(duration_ps=1200000)
        states = ["D"] * 1200
        for slot in range(297, 304): states[slot] = "F"
        for slot in range(597, 604): states[slot] = "F"
        rows = observations(long, states)
        result = I.summarize_observations(rows, spec=long)
        self.assertFalse(result["frames"][299]["F5"])
        self.assertTrue(result["frames"][300]["joint_F5"])
        self.assertFalse(result["frames"][599]["joint_F5"])
        self.assertTrue(result["frames"][600]["joint_F5"])
        short = original()
        short_summary = I.summarize_observations(rows[:600], spec=short)
        self.assertEqual(result["windows"]["main"], short_summary["windows"]["main"])
        self.assertEqual(result["windows"]["late"], short_summary["windows"]["late"])
        self.assertEqual(result["independent_run_count"], 1)

    def test_small_object_na_and_partial_grid_are_not_fabricated(self):
        spec = original(); rows = observations(spec)
        for row in rows:
            row["n_molecules"] = 3
        result = I.summarize_observations(rows, spec=spec)
        for value in result["windows"]["main"]["shape"].values():
            self.assertFalse(value["F5"]["run_support"]["supported"])
            self.assertIsNone(value["F5"]["run_support"]["run_summary"])
        na = observations(spec, ["NA_technical"] * 600)
        result = I.summarize_observations(na, spec=spec)
        self.assertEqual(result["windows"]["main"]["technical_valid_frames"], 0)
        self.assertIsNone(result["windows"]["main"]["DFP_fraction_of_valid_frames_descriptive_only"]["F"])
        with self.assertRaises(I.FutureIdentityError):
            I.summarize_observations(rows[:-1], spec=spec)
        rows[0]["representations"].pop(next(iter(rows[0]["representations"])))
        with self.assertRaises(I.FutureIdentityError):
            I.summarize_observations(rows, spec=spec)


if __name__ == "__main__":
    unittest.main()
