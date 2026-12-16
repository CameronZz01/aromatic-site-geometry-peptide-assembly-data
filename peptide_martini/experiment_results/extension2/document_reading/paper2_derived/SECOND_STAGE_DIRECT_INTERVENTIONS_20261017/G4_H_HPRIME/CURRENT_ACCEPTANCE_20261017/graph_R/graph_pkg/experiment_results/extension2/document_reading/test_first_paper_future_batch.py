"""Synthetic execution-layer tests only: no scientific files, SSH, MD or old M3 reads."""
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import first_paper_future_batch as B


PROGRAM = r'''
import hashlib,json,os,sys
request=json.load(sys.stdin)
spec=request['spec']
assert spec['cpu_workers']==1
for key in ('OMP_NUM_THREADS','OMP_THREAD_LIMIT','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS',
            'NUMEXPR_NUM_THREADS','VECLIB_MAXIMUM_THREADS','BLIS_NUM_THREADS',
            'GOTO_NUM_THREADS','NUMBA_NUM_THREADS','FUTURE_ANALYSIS_CPU_WORKERS'):
    assert os.environ[key]=='1',key
if hasattr(os,'sched_getaffinity'):
    assert len(os.sched_getaffinity(0))==1
mode=spec.get('fixture_mode','ok')
print('synthetic diagnostic',file=sys.stderr)
if mode=='rc':
    raise SystemExit(7)
if mode=='missing':
    raise SystemExit(0)
if mode=='stop':
    print(json.dumps({'event':'VALIDATION_STOP','reason':'fixture'}))
    raise SystemExit(0)
rows=[{'event':'FRAME_RESULT','status':'TECHNICAL_FRAME_PASS',
       'identity':{'run_id':spec['run_id'],'logical_time_slot':slot},'fixture':slot}
      for slot in range(spec['expected_frames'])]
if mode=='technical_stop':
    rows[0]['status']='TECHNICAL_FRAME_STOP'
if mode=='duplicate':
    rows[-1]['identity']['logical_time_slot']=0
for row in rows:
    print(json.dumps(row))
raw=json.dumps(rows,sort_keys=True,ensure_ascii=False,separators=(',',':'),allow_nan=False).encode()
terminal={'event':'FUTURE_ANALYSIS_COMPLETE','run_id':spec['run_id'],
          'input_digest':request['input_digest'],'frames':spec['expected_frames'],
          'cpu_workers':1,'frame_records_sha256':hashlib.sha256(raw).hexdigest()}
if mode=='wrong_count':
    terminal['frames']+=1
if mode=='wrong_digest':
    terminal['frame_records_sha256']='0'*64
print(json.dumps(terminal))
if mode=='after':
    print(json.dumps(rows[0]))
'''


class FutureBatchTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix="future-batch-fixture-")
        self.root = Path(self.tmp.name).resolve()
        self.program = self.root / "fixture.py"
        self.program.write_text(PROGRAM)
        self.data = self.root / "synthetic_input.txt"
        self.data.write_text("synthetic only\n")
        self.output = self.root / "outputs"
        self.plan = self.root / "plan.json"

    def tearDown(self):
        self.tmp.cleanup()

    def make_plan(self, modes=("ok",), **overrides):
        jobs = []
        for index, mode in enumerate(modes):
            spec = {"run_id": "future/fixture_%d" % index, "pipeline": "M3", "arm": "M3_B3",
                    "cpu_workers": 1, "expected_frames": 3, "fixture_mode": mode, **overrides}
            path = self.root / ("spec_%d.json" % index)
            path.write_text(json.dumps(spec))
            jobs.append({"program": B.file_identity(self.program), "spec": B.file_identity(path),
                         "inputs": [B.file_identity(self.data)], "code": []})
        self.plan.write_text(json.dumps({"schema": B.PLAN_SCHEMA, "jobs": jobs}))
        return jobs

    def run_plan(self, workers=1):
        return B.run_batch(self.plan, self.output, workers=workers, reserve_cpus=0)

    def test_complete_and_verified_reuse(self):
        self.make_plan()
        first = self.run_plan()
        self.assertEqual(first["status"], "COMPLETE")
        done = Path(first["results"][0]["directory"])
        self.assertTrue((done / "DONE.json").is_file())
        self.assertFalse(list(self.output.glob("*.partial")))
        self.assertIn("synthetic diagnostic", (done / "stderr.log").read_text())
        with patch.object(B.subprocess, "Popen", side_effect=AssertionError("must not rerun")):
            second = self.run_plan()
        self.assertEqual(second["submitted"], 0)
        self.assertEqual(second["results"][0]["status"], "REUSED")

    def test_rc_failure_stops_before_second_run_and_is_not_retried(self):
        self.make_plan(("rc", "ok"))
        report = self.run_plan()
        self.assertEqual(report["status"], "FAILED")
        self.assertEqual(report["submitted"], 1)
        self.assertEqual(report["not_scheduled"], 1)
        self.assertIn("program_exit_nonzero:7", report["results"][0]["reason"])
        self.assertFalse(list(self.output.glob("*.DONE")))
        with patch.object(B.subprocess, "Popen", side_effect=AssertionError("must not retry")):
            with self.assertRaisesRegex(B.BatchError, "no_automatic_retry"):
                self.run_plan()

    def test_zero_exit_is_insufficient_and_stop_or_bad_stream_fails(self):
        for mode in ("missing", "stop", "technical_stop", "duplicate", "wrong_count", "wrong_digest", "after"):
            with self.subTest(mode=mode):
                self.output = self.root / ("output_" + mode)
                self.make_plan((mode,))
                report = self.run_plan()
                self.assertEqual(report["status"], "FAILED")
                self.assertFalse(list(self.output.glob("*.DONE")))
                partial = next(self.output.glob("*.partial"))
                self.assertTrue((partial / "FAILED.json").is_file())

    def test_changed_spec_done_not_reused(self):
        self.make_plan()
        self.run_plan()
        self.make_plan(expected_frames=4)
        with self.assertRaisesRegex(B.BatchError, "DONE_binding_mismatch"):
            self.run_plan()

    def test_tampered_output_sha_not_reused(self):
        self.make_plan()
        report = self.run_plan()
        done = Path(report["results"][0]["directory"])
        (done / "stderr.log").write_text("tampered")
        with self.assertRaisesRegex(B.BatchError, "DONE_output_sha_mismatch"):
            self.run_plan()

    def test_old_m3_and_shell_and_multiple_frame_workers_rejected(self):
        for overrides, reason in (({"arm": "M3_B1"}, "old_M3"),
                                  ({"arm": "M3_B2"}, "old_M3"),
                                  ({"cpu_workers": 2}, "must_be_one")):
            with self.subTest(overrides=overrides):
                self.make_plan(**overrides)
                with self.assertRaisesRegex(B.BatchError, reason):
                    self.run_plan()
        jobs = self.make_plan()
        jobs[0]["argv"] = ["sh", "-c", "true"]
        self.plan.write_text(json.dumps({"schema": B.PLAN_SCHEMA, "jobs": jobs}))
        with self.assertRaisesRegex(B.BatchError, "no_shell_or_argv"):
            self.run_plan()

    def test_cpu_cap_and_explicit_reservation(self):
        self.make_plan()
        cap = B.Capacity((0,), 4, 3, 1)
        with patch.object(B, "cpu_capacity", return_value=cap) as probe:
            with self.assertRaisesRegex(B.BatchError, "workers_exceed"):
                B.run_batch(self.plan, self.output, workers=2, reserve_cpus=3)
            probe.assert_called_once_with(3)
        with self.assertRaisesRegex(B.BatchError, "no_analysis_cpu"):
            B.cpu_capacity((os.cpu_count() or 1) + 100000)

    def test_parallel_cap_and_first_failure_no_more_submissions(self):
        # Deterministic synchronization, not sleeps/timers; no real science subprocess.
        import threading
        self.make_plan(("ok", "ok", "ok", "ok"))
        barrier = threading.Barrier(2)
        seen, lock, live, peak = [], threading.Lock(), [0], [0]
        def fake(job, root, cpu, children):
            with lock:
                seen.append(job["spec"]["run_id"])
                live[0] += 1
                peak[0] = max(peak[0], live[0])
            barrier.wait()
            with lock:
                live[0] -= 1
            return {"run_id": job["spec"]["run_id"], "status": "FAILED", "reason": "synthetic"}
        with patch.object(B, "cpu_capacity", return_value=B.Capacity((0, 1), 4, 2, 2)), \
                patch.object(B, "execute_run", side_effect=fake):
            report = B.run_batch(self.plan, self.output, workers=2, reserve_cpus=2)
        self.assertEqual(peak[0], 2)
        self.assertEqual(len(seen), 2)
        self.assertEqual(report["submitted"], 2)
        self.assertEqual(report["not_scheduled"], 2)
        self.assertEqual(report["status"], "FAILED")

    def test_input_hash_change_and_duplicate_run_rejected(self):
        jobs = self.make_plan()
        self.data.write_text("changed")
        with self.assertRaisesRegex(B.BatchError, "identity_mismatch"):
            self.run_plan()
        jobs = self.make_plan()
        self.plan.write_text(json.dumps({"schema": B.PLAN_SCHEMA, "jobs": jobs + jobs}))
        with self.assertRaisesRegex(B.BatchError, "duplicate_run_id"):
            self.run_plan()


if __name__ == "__main__":
    unittest.main()
