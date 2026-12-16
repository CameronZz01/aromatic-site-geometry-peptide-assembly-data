"""Synthetic manifests and files only; never read real trajectories or execute a reader."""
from contextlib import redirect_stderr, redirect_stdout
from copy import deepcopy
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import first_paper_future_identity as ID
import first_paper_future_plan as P


class FuturePlanTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="future-plan-fixture-")
        self.root = Path(self.tmp.name).resolve()
        self.package = self.root / "package"
        self.package.mkdir()
        (self.package / "first_paper_future_reader.py").write_text("raise RuntimeError('fixture must not execute')\n")
        (self.package / "first_paper_future_identity.py").write_bytes(Path(ID.__file__).read_bytes())
        (self.package / "helper.py").write_text("SYNTHETIC = True\n")
        (self.package / "contract.json").write_text('{"synthetic":true}\n')
        files = {p.name: {k: v for k, v in P.file_identity(p).items() if k != "path"}
                 for p in sorted(self.package.iterdir())}
        self.manifest = {"schema": P.PACKAGE_SCHEMA, "scope": "FUTURE_ONLY_NO_MD", "files": files}
        self.save_manifest()
        self.asset = self.root / "synthetic_asset.json"
        self.asset.write_text('{"synthetic":true}\n')
        self.xtc = self.root / "synthetic.xtc"
        self.xtc.write_bytes(b"not a trajectory\n" * 10000)
        self.seed = self.root / "synthetic_seeds.json"
        self.seed.write_text('{"synthetic_seed_ledger":true}\n')
        self.spec_file = self.root / "spec.json"
        self.binding_file = self.root / "bindings.json"
        self.output = self.root / "plan.json"
        self.reset_spec("s7")

    def tearDown(self):
        self.tmp.cleanup()

    def save_manifest(self):
        (self.package / P.MANIFEST_NAME).write_text(json.dumps(self.manifest))

    def reset_spec(self, replicate):
        self.spec = ID.make_spec(cohort_id="panel38", cohort_kind="original38", pipeline="M2", condition="low",
                                sequence="AMF", replicate=replicate, seed_namespace="synthetic-c600",
                                seed_manifest_sha256=P.file_identity(self.seed)["sha256"])
        self.spec_file.write_text(json.dumps(self.spec))
        asset = P.file_identity(self.asset)
        self.binding = {"schema": "future-reader-bindings-v1", "run_id": self.spec["run_id"],
                        **{name: deepcopy(asset) for name in P.FILE_BINDINGS},
                        "seed_manifest": P.file_identity(self.seed), "molecule_name": "PEP_A",
                        "segments": [{"name": "md.xtc", "file": P.file_identity(self.xtc)}],
                        "null_branches": [{"cutoff_nm": .6, "context": deepcopy(asset), "result": deepcopy(asset)}]}
        self.save_binding()

    def save_binding(self):
        self.binding_file.write_text(json.dumps(self.binding))

    def render(self):
        return P.render_plan(self.spec_file, self.binding_file, self.package)

    def test_render_exact_batch_schema_and_all_code_deduplicated_inputs(self):
        plan = self.render()
        self.assertEqual(set(plan), {"schema", "jobs"})
        self.assertEqual(plan["schema"], "future-analysis-plan-v1")
        self.assertEqual(len(plan["jobs"]), 1)
        job = plan["jobs"][0]
        self.assertEqual(set(job), {"program", "spec", "inputs", "code"})
        self.assertEqual(Path(job["program"]["path"]).name, P.PROGRAM_NAME)
        self.assertEqual(job["inputs"][0], P.file_identity(self.binding_file))
        self.assertEqual({Path(r["path"]).name for r in job["code"]},
                         {"first_paper_future_reader.py", "first_paper_future_identity.py", "helper.py"})
        paths = [r["path"] for r in job["inputs"]]
        self.assertEqual(len(paths), len(set(paths)))
        self.assertEqual(paths.count(str(self.asset)), 1)
        self.assertIn(str(self.package / "contract.json"), paths)
        self.assertIn(str(self.package / P.MANIFEST_NAME), paths)
        self.assertFalse(self.output.exists())

    def test_large_inputs_never_use_read_bytes(self):
        with patch.object(Path, "read_bytes", side_effect=AssertionError("read_bytes prohibited")):
            plan = self.render()
        self.assertTrue(plan["jobs"])

    def test_missing_physical_input_emits_no_plan(self):
        self.xtc.unlink()
        with self.assertRaises(P.PlanError) as raised:
            self.render()
        self.assertEqual(raised.exception.status, "MISSING_INPUTS")
        out, err = io.StringIO(), io.StringIO()
        with redirect_stdout(out), redirect_stderr(err):
            rc = P.main(["--spec", str(self.spec_file), "--bindings", str(self.binding_file),
                         "--package-root", str(self.package), "--out", str(self.output)])
        self.assertEqual(rc, 2)
        self.assertEqual(json.loads(err.getvalue())["status"], "MISSING_INPUTS")
        self.assertFalse(self.output.exists())
        self.assertEqual(out.getvalue(), "")

    def test_tampered_physical_input_and_package_data_stop(self):
        self.xtc.write_bytes(b"X" * self.xtc.stat().st_size)
        with self.assertRaises(P.PlanError) as raised:
            self.render()
        self.assertEqual(raised.exception.status, "STOP")
        self.reset_spec("s7")
        (self.package / "contract.json").write_text("tampered")
        with self.assertRaisesRegex(P.PlanError, "sha_mismatch"):
            self.render()

    def test_conflicting_nested_references_rejected(self):
        self.binding["duplicate"] = {**P.file_identity(self.xtc), "sha256": "0" * 64}
        self.save_binding()
        with self.assertRaisesRegex(P.PlanError, "conflicting_identity"):
            self.render()

    def test_manifest_traversal_and_unlisted_program_rejected(self):
        self.manifest["files"]["../outside.py"] = {"size": 1, "sha256": "0" * 64}
        self.save_manifest()
        with self.assertRaisesRegex(P.PlanError, "relative_path_invalid"):
            self.render()
        del self.manifest["files"]["../outside.py"]
        del self.manifest["files"][P.PROGRAM_NAME]
        self.save_manifest()
        with self.assertRaisesRegex(P.PlanError, "reader_not_exactly_one"):
            self.render()

    def test_invalid_spec_or_binding_identity_rejected(self):
        self.spec["expected_frames"] = 1200
        self.spec_file.write_text(json.dumps(self.spec))
        with self.assertRaisesRegex(P.PlanError, "future_spec_invalid"):
            self.render()
        self.reset_spec("s7")
        self.binding["run_id"] = "wrong"
        self.save_binding()
        with self.assertRaisesRegex(P.PlanError, "run_id_ne_spec"):
            self.render()

    def test_exclusive_write_and_cli(self):
        stdout = io.StringIO()
        args = ["--spec", str(self.spec_file), "--bindings", str(self.binding_file),
                "--package-root", str(self.package), "--out", str(self.output)]
        with redirect_stdout(stdout):
            self.assertEqual(P.main(args), 0)
        self.assertEqual(json.loads(stdout.getvalue())["status"], "PLAN_RENDERED_NOT_EXECUTED")
        previous = self.output.read_bytes()
        with self.assertRaisesRegex(P.PlanError, "output_exists_no_overwrite"):
            P.write_plan(self.render(), self.output)
        self.assertEqual(self.output.read_bytes(), previous)

    def test_merge_rechecks_and_rejects_same_run(self):
        first = self.render()
        with self.assertRaisesRegex(P.PlanError, "duplicate"):
            P.merge_plans([first, first])
        # Preserve first job's bound spec/binding bytes while rendering another run.
        self.spec_file = self.root / "spec_s8.json"
        self.binding_file = self.root / "bindings_s8.json"
        self.reset_spec("s8")
        second = self.render()
        self.assertEqual(len(P.merge_plans([first, second])["jobs"]), 2)


if __name__ == "__main__":
    unittest.main()
