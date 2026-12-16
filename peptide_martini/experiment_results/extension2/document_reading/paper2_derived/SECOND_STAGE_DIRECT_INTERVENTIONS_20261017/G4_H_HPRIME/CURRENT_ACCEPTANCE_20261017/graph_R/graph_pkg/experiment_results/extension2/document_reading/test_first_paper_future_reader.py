"""Bounded reader-interface regression tests; synthetic data only, never MD.

Small XTC write/read tests are skipped explicitly if MDAnalysis is unavailable.
Their generated files are temporary synthetic fixtures, not production evidence.
"""
import contextlib
import copy
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np
import first_paper_future_reader as R
import first_paper_future_mass as MASS
import first_paper_future_null as NULL
import morphology_marks as MARKS
import association_contract as ASSOC
import gate1b_late_marks_extract as M2
import wp2_m3_reconstruction_gates_v0_1 as GATES
import wp2_m3_exact38_itp_closure_adapter_v0_1 as TOPOLOGY

HERE = Path(__file__).resolve().parent
SCANNER = HERE.parents[2] / "analysis/morphology/wp2/wp2_m3_xtc_physical_grid_v0_1.py"
HAS_MDA = importlib.util.find_spec("MDAnalysis") is not None


def modules():
    return dict(null=NULL, marks=MARKS, assoc=ASSOC, m2=M2, gates=GATES, topology=TOPOLOGY)


def source(text, name):
    return {"path": "/synthetic/" + name, "size": len(text.encode()),
            "sha256": hashlib.sha256(text.encode()).hexdigest(), "text": text}


def simple_registry(model="M2", n=4):
    t = "Nda" if model == "M2" else "Q5"
    native = "[ moleculetype ]\nPEP 1\n[ atoms ]\n" + "".join(
        f"{i} {t} {i} GLY BB {i} 0\n" for i in (1, 2, 3))
    native += "[ bonds ]\n1 2 1 0.35 1250\n2 3 1 0.35 1250\n"
    adapted = native if model == "M2" else MASS.ADAPTER.adapt_peptide_itp(native)["adapted_text"]
    ff = "[ atomtypes ]\nNda 72 0 A 0 0\nQ5 72 0 A 0 0\nQ4 72 0 A 0 0\n"
    registry = MASS.build_registry_from_itp(source(native, "native.itp"), source(adapted, "adapted.itp"),
        source(ff, "ff.itp"), sequence="GGG", model=model, n_molecules=n, molecule_name="PEP")
    return registry, native.encode()


def coordinates():
    centers = np.array([[1, 1, 1], [1.25, 1, 1], [1, 1.25, 1], [1, 1, 1.25]])
    return (centers[:, None, :] + np.array([[0, 0, 0], [.05, .05, 0], [0, .05, .05]])).reshape(-1, 3)


def estimable_null():
    selection = NULL.VERIFIER.select_rule(True, False)
    return {"selected_rule": selection["analysis_graph_rule"],
            "p_assoc_enabled": selection["P_assoc_enabled"],
            "status": selection["lifecycle_topology"], "null_largest_n": [1] * 1000,
            "context_digest": "a" * 64}


class RepresentationAndKernelTests(unittest.TestCase):
    def test_mass_zero_and_manual_centers(self):
        beads = [{"bead_name": "BB"}, {"bead_name": "SC1"}, {"bead_name": "SC2"}]
        translations = np.array([[0, 0, 0], [2, 0, 0], [0, 2, 0], [2, 2, 0]], float)
        frame = {"box": [20., 20., 20.], "peptides": {str(i): {
            "coords": (np.array([[0, 0, 0], [2, 0, 0], [0, 9, 0]]) + shift).tolist(),
            "image_offsets": [[0, 0, 0]] * 3} for i, shift in enumerate(translations)}}
        association = {"largest_finite_component": {"members": [str(i) for i in range(4)],
            "finite_lattice_offsets": {str(i): [0, 0, 0] for i in range(4)}}}
        calls = []
        def capture(cloud, **kwargs):
            calls.append(np.asarray(cloud).copy())
            return MARKS.compute_shape_marks(cloud, **kwargs)
        recorder = SimpleNamespace(compute_shape_marks=capture,
                                  _equal_molecule_point_weights=MARKS._equal_molecule_point_weights)
        actual = R.representations(frame, association, [[1., 3., 0.]] * 4, beads, recorder)
        np.testing.assert_allclose(calls[0], translations + [1.5, 0, 0], rtol=0, atol=1e-14)
        mass_name = "molecular_center_topology_mass_weighted"
        self.assertAlmostEqual(actual["representations"][mass_name]["kappa2"], .25, places=14)
        changed = copy.deepcopy(frame)
        changed["peptides"]["0"]["coords"][2] = [12., 16., 10.]
        result = R.representations(changed, association, [[1., 3., 0.]] * 4, beads, MARKS)
        self.assertEqual(result["representations"][mass_name], actual["representations"][mass_name])
        self.assertNotEqual(result["representations"]["all_bead_cloud"]["kappa2"],
                            actual["representations"]["all_bead_cloud"]["kappa2"])
        for peptide in changed["peptides"].values():
            peptide["image_offsets"] = [[1, 0, 0]] * 3
        shifted = copy.deepcopy(association)
        shifted["largest_finite_component"]["finite_lattice_offsets"] = {str(i): [-1, 0, 0] for i in range(4)}
        invariant = R.representations(changed, shifted, [[1., 3., 0.]] * 4, beads, MARKS)
        self.assertEqual(invariant["representations"][mass_name], actual["representations"][mass_name])
        with self.assertRaises(ValueError):
            R.representations(frame, association, [[0., 0., 0.]] * 4, beads, MARKS)

    def test_empty_component_is_not_fabricated(self):
        result = R.representations({"box": [10., 10., 10.], "peptides": {}},
            {"largest_finite_component": None}, [], [{"bead_name": "BB"}], MARKS)
        self.assertEqual(result["n_molecules"], 0)
        self.assertFalse(result["component_is_finite"])
        self.assertTrue(all(not row["measurement_computable"] for row in result["representations"].values()))

    def test_M2_default_cutoff_same_original_kernel(self):
        registry, _ = simple_registry()
        identity = {"logical_time_ps": 500}
        xyz, box, weights = coordinates(), np.eye(3) * 20, [72.] * 12
        null = estimable_null()
        original = M2.classify_late_marks_frame(500, 500, box, xyz,
            np.repeat(np.arange(4), 3), [b["adapted_type"] for b in registry["beads"]] * 4,
            [b["residue_index"] for b in registry["beads"]] * 4, ["BB"] * 12, weights, 4, 3,
            selected_rule=null["selected_rule"], p_assoc_enabled=True, null_largest_n=[1] * 1000)
        original_function = M2.A.build_association_frame
        actual = R.measure_frame(identity, xyz, box, registry, {"flat_masses_amu": weights},
                                 {.6: null}, modules())["0.60"]
        projected = {key: actual[key] for key in original}
        projected["representations"] = {name: {key: actual["representations"][name][key]
            for key in value} for name, value in original["representations"].items()}
        self.assertEqual(projected, original)
        self.assertTrue(all(actual["representations"][name]["kappa2"] == value["relative_shape_anisotropy_kappa2"]
                            for name, value in original["representations"].items()))
        self.assertEqual(actual["state_raw"], "F")
        self.assertIs(M2.A.build_association_frame, original_function)
        self.assertEqual(M2.A.PROX_CUTOFF_NM, .6)

    def test_real_null_status_contract_and_NO_GO_rejected(self):
        self.assertEqual(estimable_null()["status"], "ESTIMABLE")
        registry, _ = simple_registry()
        bad = estimable_null()
        bad.update(status="NOT_ESTIMABLE", p_assoc_enabled=False)
        with self.assertRaisesRegex(ValueError, "null_NOT_ESTIMABLE"):
            R.measure_frame({"logical_time_ps": 500}, coordinates(), np.eye(3) * 20, registry,
                {"flat_masses_amu": [72.] * 12}, {.6: bad}, modules())

    def test_M3_registry_topology_graph_and_measurement_interfaces(self):
        registry, native = simple_registry("M3")
        topology = TOPOLOGY.derive_itp_topology(native, registry["beads"])
        self.assertEqual(topology["row_ordinals"], [1, 2, 3])
        self.assertEqual(topology["virtual_sites"], [])
        xyz, box = coordinates(), np.eye(3) * 20
        frame = R.reconstruct_m3(xyz, box, registry, topology, modules())
        NULL.GENERATOR.graph._validate_frame(frame)
        association = NULL.evaluate_graph_frame(frame, registry["beads"], estimable_null()["selected_rule"], .6)
        self.assertEqual(association["largest_n"], 4)
        self.assertFalse(association["source_authenticated"])
        actual = R.measure_frame({"logical_time_ps": 500}, xyz, box, registry,
            {"molecule_masses_amu": [[72.] * 3] * 4}, {.6: estimable_null()}, modules(), topology)["0.60"]
        self.assertEqual(actual["state_raw"], "F")
        self.assertEqual(actual["n_molecules"], 4)
        damaged = copy.deepcopy(registry["beads"])
        damaged[0]["native_type"] = "Q4"
        with self.assertRaisesRegex(Exception, "itp_identity_ne_registry:native_type"):
            TOPOLOGY.derive_itp_topology(native, damaged)


class BindingTests(unittest.TestCase):
    def test_null_topology_and_current_actual_box_cross_binding(self):
        spec = {'cohort_id': 'c600', 'sequence': 'GGG', 'replicate': 's7'}
        binding = {'native_itp': {'path': '/source/itp', 'size': 10, 'sha256': 'a'*64}}
        registry = {'beads': [{'native_type': 'Q5'}]}
        receipt = {'equilibration': {'npt_end_box_nm': [20., 20., 20.]}}
        context = {'physical_files_verified': True, 'cohort': 'c600',
                   'assets': {'GGG': {'registry_beads': registry['beads'], 'itp': binding['native_itp']}},
                   'boxes': {'GGG': [{'replicate': 's7', 'box_nm': [20., 20., 20.]}]}}
        R.validate_null_binding(context, spec, binding, receipt, registry)
        wrong = copy.deepcopy(context)
        wrong['assets']['GGG']['itp']['sha256'] = 'b'*64
        with self.assertRaisesRegex(ValueError, 'null_native_topology'):
            R.validate_null_binding(wrong, spec, binding, receipt, registry)
        wrong = copy.deepcopy(context)
        wrong['boxes']['GGG'][0]['box_nm'][0] = 19.
        with self.assertRaisesRegex(ValueError, 'null_box_ne_current_run_NPT'):
            R.validate_null_binding(wrong, spec, binding, receipt, registry)

    def test_bound_file_digest_and_reference_refusal(self):
        with tempfile.TemporaryDirectory(prefix="future-reader-bind-") as temporary:
            path = Path(temporary) / "sample.bin"
            path.write_bytes(b"synthetic")
            identity = MASS.file_identity(path)
            self.assertEqual(R.read_bound(identity), b"synthetic")
            bad = dict(identity, sha256="0" * 64)
            with self.assertRaisesRegex(ValueError, "input_bytes_ne"):
                R.read_bound(bad)
            with self.assertRaisesRegex(ValueError, "binding_file_not_in_batch_inputs"):
                R.validate_input_references({"nested": [identity]}, set())
            R.validate_input_references({"nested": [identity]}, {tuple(identity[k] for k in ("path", "size", "sha256"))})

    def test_physical_receipt_mismatch_refused(self):
        spec = {"run_id": "future-run", "sequence": "GGG", "replicate": "s7", "arm": "M2_B3",
                "n_molecules": 600, "duration_ps": 600000, "pipeline": "M2"}
        binding = {"schema": "future-reader-bindings-v1", "run_id": spec["run_id"],
                   "tpr": {"sha256": "t"}, "gro": {"sha256": "g"}, "adapted_itp": {"sha256": "a"}, "native_itp": {"sha256": "a"},
                   "segments": [{"file": {"sha256": "x"}}]}
        receipt = {"status": "B3_RUN_TECHNICAL_PASS", "sequence": "GGG", "replicate": "s7", "arm": "M2_B3",
                   "pipeline": "M2", "incomplete_reasons": [],
                   "packing": {"n_molecules_actual": 600, "peptide_itp_sha256": "a"},
                   "trajectory": {"md_tpr_sha256": "t", "md_gro_sha256": "g", "md_xtc": {"sha256": "x"}, "last_ps": 600000}}
        R.validate_run_binding(spec, binding, receipt)
        for field, value in (("sequence", "AMF"), ("replicate", "s1"), ("arm", "M3_B3")):
            with self.assertRaisesRegex(ValueError, "physical_run_identity_ne"):
                R.validate_run_binding(spec, binding, {**receipt, field: value})
        wrong = copy.deepcopy(receipt)
        wrong["trajectory"]["md_tpr_sha256"] = "other"
        with self.assertRaisesRegex(ValueError, "physical_TPR_ne"):
            R.validate_run_binding(spec, binding, wrong)

    def test_execute_uses_actual_mass_context_system_natoms(self):
        # Isolate the execute/TPR-context key contract; this is not science E2E.
        registry, _ = simple_registry()
        blobs, inputs = {}, []
        def bind(name, raw):
            raw = raw if isinstance(raw, bytes) else R.canonical(raw)
            row = {"path": "/synthetic/" + name, "size": len(raw), "sha256": R.sha(raw)}
            blobs[row["path"]] = raw
            inputs.append(row)
            return row
        run_fields = {"run_id": "test", "arm": "M2_B3", "pipeline": "M2", "sequence": "GGG", "replicate": "s7"}
        seed_values = {"insert_seed": 123}
        receipt = bind("receipt", {**run_fields, "seeds": seed_values, "program": {"seed_manifest_digest": "seed-digest"}})
        seeds = bind("seeds", {"manifest_digest": "seed-digest", "rows": [{**run_fields, "seeds": seed_values}]})
        tpr, native, adapted, ff, gmx, gro = [bind(name, name.encode()) for name in ("tpr", "native", "adapted", "ff", "gmx", "gro")]
        null_context = bind("null_context", {"physical_files_verified": True, "cohort": "B3",
                                             "assets": {"GGG": {"registry_beads": registry["beads"]}}})
        null_result = bind("null_result", {})
        null_outcomes = bind("null_outcomes", [])
        binding = bind("bindings", {"run_receipt": receipt, "tpr": tpr, "native_itp": native,
            "adapted_itp": adapted, "ff": ff, "gmx": gmx, "gro": gro, "molecule_name": "PEP", "seed_manifest": seeds,
            "null_branches": [{"cutoff_nm": .6, "context": null_context, "result": null_result, "outcomes": null_outcomes}]})
        inputs.remove(binding); inputs.insert(0, binding)
        scanner = bind("wp2_m3_xtc_physical_grid_v0_1.py", b"source not executed")
        spec = {"cohort_kind": "new", "pipeline": "M2", "sequence": "GGG", "n_molecules": 4,
                "cohort_id": "B3", "run_id": "test", "seed_manifest_sha256": seeds["sha256"]}
        ns = {"identity": SimpleNamespace(validate_spec=lambda value: value),
              "mass": SimpleNamespace(build_registry_from_itp=lambda *a, **kw: registry,
                                      load_tpr_mass_context=lambda *a, **kw: {"system_natoms": 12, "context_digest": "mass"}),
              "null": SimpleNamespace(sequence_context=lambda *a, **kw: estimable_null(), evaluate_outcomes=lambda *a: {})}
        with patch.object(R, "bootstrap", return_value=ns), patch.object(R, "read_bound", side_effect=lambda row: blobs[row["path"]]), \
             patch.object(R, "validate_run_binding"), patch.object(R, "validate_null_binding"), \
             patch.object(R, "validate_gro", return_value=True) as validate_gro, \
             patch.object(R, "iter_frames", return_value=iter([({}, np.zeros((12, 3)), np.eye(3), {})])), \
             patch.object(R, "measure_frame", return_value={}), contextlib.redirect_stdout(io.StringIO()):
            R.execute({"spec": spec, "inputs": inputs, "code": [scanner], "input_digest": "test"})
        self.assertEqual(validate_gro.call_args.args[2], 12)


@unittest.skipUnless(HAS_MDA, "MDAnalysis unavailable locally: synthetic XTC write/decode tests must run in deployed analysis venv")
class SparseXTCTests(unittest.TestCase):
    def setUp(self):
        from MDAnalysis.lib.formats.libmdaxdr import XTCFile
        self.temporary = tempfile.TemporaryDirectory(prefix="future-reader-xtc-")
        self.addCleanup(self.temporary.cleanup)
        self.path = Path(self.temporary.name) / "synthetic.xtc"
        self.xyz = np.arange(36, dtype=np.float32).reshape(12, 3) / 100
        self.box = np.eye(3, dtype=np.float32) * 10
        with XTCFile(str(self.path), "w") as handle:
            for i in range(5):
                handle.write(self.xyz + i / 10, self.box, 50000 + i * 1000, 1000. + i * 20., 1000.)
        self.segment = {"name": "later", "file": MASS.file_identity(self.path), "first_step": 50000,
                        "first_time_ps": 1000., "step_stride": 1000, "frames": 5, "stride_ps": 20}
        self.scanner = SCANNER.read_text()

    def test_nonzero_origins_sparse_offsets_and_real_decode(self):
        from MDAnalysis.lib.formats.libmdaxdr import XTCFile
        captured, scan = R.scan_selected(self.segment, {1, 3}, self.scanner)
        self.assertEqual(scan["first_step"], 50000)
        self.assertEqual(scan["first_time_ps"], 1000.)
        self.assertEqual([row["frame_index"] for row in captured], [1, 3])
        self.assertGreater(captured[0]["byte_offset"], 0)
        raw = self.path.read_bytes()
        with XTCFile(str(self.path), "r") as handle:
            for row in captured:
                offset = row["byte_offset"]
                self.assertEqual(R.sha(raw[offset:offset + row["byte_length"]]), row["raw_frame_sha256"])
                handle._bytes_seek(offset)
                frame = handle.read()
                self.assertEqual(frame.step, 50000 + row["frame_index"] * 1000)
                self.assertEqual(frame.time, 1000 + row["frame_index"] * 20)
                np.testing.assert_allclose(frame.x, self.xyz + row["frame_index"] / 10, atol=.0011)

    def test_iter_frames_logical_offset_and_bad_origin_refused(self):
        spec = {"segments": [{"name": "later", "xtc_stride_ps": 20, "time_offset_ps": 200,
                              "start_ps": 1200, "end_ps": 1280}], "expected_frames": 2}
        rows = [{"physical_segment": "later", "logical_time_ps": t} for t in (1220, 1260)]
        identity = SimpleNamespace(build_frame_rows=lambda value: rows)
        frames = list(R.iter_frames(spec, {"segments": [self.segment]}, identity, self.scanner))
        self.assertEqual([row[0]["logical_time_ps"] for row in frames], [1220, 1260])
        self.assertEqual([row[3]["time_ps"] for row in frames], [1020, 1060])
        self.assertEqual([row[3]["frame_index"] for row in frames], [1, 3])
        bad = dict(self.segment, first_step=0)
        with self.assertRaises(Exception):
            R.scan_selected(bad, {1, 3}, self.scanner)
        bad = dict(self.segment, file={**self.segment["file"], "sha256": "0" * 64})
        with self.assertRaises(Exception):
            R.scan_selected(bad, {1, 3}, self.scanner)


if __name__ == "__main__":
    unittest.main(verbosity=2)
