#!/usr/bin/env python3
"""Independent read-only verification of the reported role-normalized results.
Does not import role_pair.py/derived_sums.py or perform new scientific analyses.
Only output: this directory's INDEPENDENT_REVIEW.json.
"""
import csv
import hashlib
import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path
import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
P = HERE.parent
BASE = P.parent
M = BASE / "THREE_NODE_NEXT_STAGE_20261025/MIXED_SEQUENCE_PREPARATION_20261108"
OLD = BASE / "LAYOUT_SUCCESSOR_20261106"
CLASSES = {"N": [0], "E1": [1, 2, 4, 8], "COL2": [3, 12], "ROW2": [5, 10],
           "SAME": [9], "CROSS": [6], "E3": [7, 11, 13, 14], "E4": [15]}
NAMES = list(CLASSES)
sha = lambda f: hashlib.sha256(Path(f).read_bytes()).hexdigest()
read = lambda f: json.loads(Path(f).read_text())
rat = lambda a, b: float(a / b) if b else None

def main():
    r = read(P / "RESULTS.json")
    lock = read(P / "LOCK.json")
    assert sha(P / "READING_NOTE.md") == lock["reading_note_sha256"] == r["reading_note_sha256"]
    assert sha(P / "role_pair.py") == r["code_sha256"]
    assert r["UTC"] > lock["locked_at_utc"]
    assert sha(M / "ANALYSIS/LAYOUT_COUNTS.npz") == lock["inputs_sha256"]["MIXED_SEQUENCE_PREPARATION_20261108/ANALYSIS/LAYOUT_COUNTS.npz"]
    assert sha(OLD / "COUNTS.npz") == lock["inputs_sha256"]["LAYOUT_SUCCESSOR_20261106/COUNTS.npz"]
    mr, oldroot = read(M / "ANALYSIS/ROOT_ACCEPTANCE.json"), read(OLD / "ROOT_ACCEPTANCE.json")
    assert mr["ROOT_scientific_acceptance"]
    assert mr["source_files_sha256"]["ANALYSIS/LAYOUT_COUNTS.npz"] == sha(M / "ANALYSIS/LAYOUT_COUNTS.npz")
    assert oldroot["status"] == "ROOT_ACCEPTED_LAYOUT_SUCCESSOR_POST_HOC_HOLDOUT"
    assert oldroot["files_sha256"]["COUNTS.npz"] == sha(OLD / "COUNTS.npz")
    assert mr["source_files_sha256"]["ANALYSIS/RESULTS.json"] == sha(M / "ANALYSIS/RESULTS.json")
    pi = []
    for mask in range(16):
        a = np.array([[bool(mask & 1), bool(mask & 2)], [bool(mask & 4), bool(mask & 8)]]).T
        pi.append(int(a[0, 0]) + 2 * int(a[0, 1]) + 4 * int(a[1, 0]) + 8 * int(a[1, 1]))
    assert pi == r["pi"]
    assert CLASSES == r["classes"]
    assert [pi[x] for x in pi] == list(range(16))
    zs = [np.load(M / "ANALYSIS/LAYOUT_COUNTS.npz", allow_pickle=False),
          np.load(OLD / "COUNTS.npz", allow_pickle=False)]
    values_checked = integers_checked = tables = old_folds = summary_rows = 0
    max_error = 0.0
    lookup = {}
    for partidx, part in enumerate(r["parts"]):
        assert len(part["runs"]) == 96
        for run in part["runs"]:
            rid, win, lag, cell = run["rid"], run["window"], run["lag_ns"], run["cell"]
            if partidx == 0:
                C = zs[0][f"{rid}|{win}|{lag}"].astype(np.int64)
            else:
                key = f"{rid}|{win}|tau{lag * 1000}ps|"
                C = zs[1][key + "T10"].astype(np.int64).sum(axis=1)
                assert np.array_equal(C, zs[1][key + "T05"].astype(np.int64).sum(axis=(1, 2)))
                old_folds += 1
            assert C.shape == (16, 16) and C.sum() == (300 - lag) * 199
            canonical = np.zeros((16, 16), np.int64)
            for i in range(16):
                for j in range(16):
                    canonical[pi[i] if cell == "Y|X" else i, pi[j] if cell == "Y|X" else j] = C[i, j]
            tt = np.array([[sum(int(canonical[i, j]) for i in CLASSES[a] for j in CLASSES[b])
                            for b in NAMES] for a in NAMES], dtype=np.int64)
            ni, maskn = tt.sum(axis=1), canonical.sum(axis=1)
            total = int(sum(ni[1:]))
            out = {f"n.{a}": int(ni[k]) for k, a in enumerate(NAMES)}
            out.update(M=total, pairs_per_time=total / (300 - lag),
                       new_contacts_per_time=int(tt[0, 1:].sum()) / (300 - lag))
            for k, a in enumerate(NAMES):
                if k:
                    out["q." + a] = rat(ni[k], total)
                for j, b in enumerate(NAMES):
                    out["T." + a + ">" + b] = int(tt[k, j])
                    out["p." + a + ">" + b] = rat(tt[k, j], ni[k])
            for mask in range(1, 16):
                out["qm." + str(mask)] = rat(maskn[mask], total)
            for j, b in enumerate(NAMES):
                if j:
                    out["g.N>" + b] = rat(tt[0, j], tt[0, 1:].sum())
            for mask in [3, 12, 5, 10]:
                out["nm." + str(mask)] = int(maskn[mask])
                for j, b in enumerate(NAMES):
                    out[f"pm.{mask}>{b}"] = rat(sum(int(canonical[mask, n]) for n in CLASSES[b]), maskn[mask])
            ei, co, ro, three = [NAMES.index(a) for a in ["E1", "COL2", "ROW2", "E3"]]
            out["s.COL2_of_E1+COL2"] = rat(ni[co], ni[ei] + ni[co])
            out["e.COL2_of_E3entries"] = rat(tt[co, three], tt[ei, three] + tt[co, three])
            out["s.ROW2_of_E1+ROW2"] = rat(ni[ro], ni[ei] + ni[ro])
            out["e.ROW2_of_COL2entries"] = rat(tt[ro, co], tt[ei, co] + tt[ro, co])
            fields = set(run) - {"cell", "block", "window", "lag_ns", "rid"}
            assert set(out) == fields
            assert sum(k.startswith("T.") for k in fields) == 64
            assert sum(k.startswith("p.") for k in fields) == 64
            for k, v in out.items():
                got = run[k]
                if v is None:
                    assert got is None
                elif isinstance(v, int):
                    assert got == v
                    integers_checked += 1
                else:
                    assert abs(got - v) < 1e-12
                    max_error = max(max_error, abs(got - v))
                values_checked += 1
            lookup[(partidx, cell, run["block"], win, lag)] = out
            tables += 1

    for idx, part in enumerate(r["parts"]):
        for rec in part["corner_summaries"]:
            vs = [lookup[(idx, rec["cell"], rec["batch"] + str(i), rec["window"], rec["lag_ns"])][rec["metric"]] for i in (1, 2, 3)]
            assert vs == rec["values"]
            mu = math.fsum(vs) / 3 if all(v is not None for v in vs) else None
            assert (mu is None and rec["mean"] is None) or abs(mu - rec["mean"]) < 1e-12
            summary_rows += 1
        for rec in part["medium_contrast"]:
            refs = [lookup[(idx, "Y|X", rec["batch"] + str(i), rec["window"], rec["lag_ns"])][rec["metric"]] for i in (1, 2, 3)]
            alts = [lookup[(idx, "X|Y", rec["batch"] + str(i), rec["window"], rec["lag_ns"])][rec["metric"]] for i in (1, 2, 3)]
            assert refs == rec["ref"] and alts == rec["alt"]
            diff = [None if a is None or b is None else a - b for a, b in zip(alts, refs)]
            assert diff == rec["paired"]
            full = all(x is not None for x in diff)
            rel = "not_estimable" if not full else "alt_above" if min(alts) > max(refs) else "alt_below" if max(alts) < min(refs) else "overlap"
            assert rel == rec["range_relation"]
            assert sum(x > 0 for x in diff if x is not None) == rec["positive"]
            assert sum(x < 0 for x in diff if x is not None) == rec["negative"]
            assert rec["n_valid"] == sum(x is not None for x in diff)
            for key, vals in [("ref_mean", refs), ("alt_mean", alts), ("mean_difference", diff)]:
                expected = math.fsum(vals) / 3 if full else None
                assert (expected is None and rec[key] is None) or abs(expected - rec[key]) < 1e-12
            summary_rows += 1

    signed = read(M / "ANALYSIS/RESULTS.json")
    raw_tables = 0
    raw_pins = {}
    for rid in r["spot_check_runs"]:
        f = M / "COLLECTED/runs" / rid / "science/TARGET_FRAMES.npz"
        raw_pins[f.relative_to(BASE).as_posix()] = sha(f)
        assert sha(f) == signed["source_files_sha256"][rid]["science/TARGET_FRAMES.npz"]
        z = np.load(f, allow_pickle=False)
        keys, offsets, times = z["residue_keys"], z["residue_key_offsets"], z["time_ps"]
        assert np.array_equal(times, np.arange(500, 600000, 1000))
        frame = np.repeat(np.arange(600), np.diff(offsets))
        a, b = np.divmod(keys, 400)
        sel = a < 2
        raw = np.zeros((600, 200), np.uint8)
        yx = "__TWKW__PKWW__" in rid
        row, col = (b[sel] % 2, a[sel]) if yx else (a[sel], b[sel] % 2)
        np.bitwise_or.at(raw, (frame[sel], b[sel] // 2), (1 << (2 * row + col)).astype(np.uint8))
        assert not raw[:, 0].any()
        L = raw[:, 1:]
        for win, (lo, hi) in {"primary": (0, 300), "late": (300, 600)}.items():
            for lag in (1, 10):
                C = np.bincount((16 * L[lo:hi-lag].astype(np.int64) + L[lo+lag:hi]).ravel(), minlength=256).reshape(16, 16)
                old = zs[0][rid + "|" + win + "|" + str(lag)]
                expected = np.zeros((16, 16), np.int64)
                for i in range(16):
                    for j in range(16):
                        expected[pi[i] if yx else i, pi[j] if yx else j] = old[i, j]
                assert np.array_equal(C, expected)
                raw_tables += 1

    parts = {part["label"]: part for part in r["parts"]}
    derived = list(csv.DictReader((P / "DERIVED_SUMS.tsv").open(), delimiter="\t"))
    derived_error = 0.0
    for rec in derived:
        part = parts[rec["part"]]
        runs = {(x["cell"], x["block"], x["window"], x["lag_ns"]): x for x in part["runs"]}
        q, win, batch = rec["quantity"], rec["window"], rec["batch"]
        def value(cell, block):
            v = runs[(cell, block, win, 1)]
            if q == "multi_edge_share":
                return 1 - v["q.E1"]
            if q == "target_view_shared_share":
                return v["q.COL2" if cell == "Y|X" else "q.ROW2"] + v["q.SAME"] + v["q.CROSS"] + v["q.E3"] + v["q.E4"]
            metric, lg = q.split("@")
            return runs[(cell, block, win, int(lg[:-2]))][metric]
        vals = {c: [value(c, batch + str(i)) for i in (1, 2, 3)] for c in ("X|X", "Y|X", "X|Y", "Y|Y")}
        for column, cell in [("XX", "X|X"), ("XY_in_X_medium", "Y|X"), ("XY_in_Y_medium", "X|Y"), ("YY", "Y|Y")]:
            delta = abs(float(rec[column]) - math.fsum(vals[cell]) / 3)
            derived_error = max(derived_error, delta)
            assert delta < 1e-12
        if rec.get("medium_diff_mean"):
            diff = [a - b for a, b in zip(vals["X|Y"], vals["Y|X"])]
            assert abs(float(rec["medium_diff_mean"]) - math.fsum(diff) / 3) < 1e-12
            assert json.loads(rec["medium_diff_blocks"]) == [round(x, 6) for x in diff]
            assert int(rec["positive"]) == sum(x > 0 for x in diff)
            assert int(rec["negative"]) == sum(x < 0 for x in diff)
            rel = "alt_above" if min(vals["X|Y"]) > max(vals["Y|X"]) else "alt_below" if max(vals["X|Y"]) < min(vals["Y|X"]) else "overlap"
            assert rec["range_relation"] == rel

    source_files = [P / n for n in ("READING_NOTE.md", "LOCK.json", "role_pair.py", "RESULTS.json", "RESULTS.md",
                                    "INTERPRETATION.md", "derived_sums.py", "DERIVED_SUMS.tsv")]
    source_files += [M / "ANALYSIS/LAYOUT_COUNTS.npz", M / "ANALYSIS/RESULTS.json", M / "ANALYSIS/ROOT_ACCEPTANCE.json",
                     OLD / "COUNTS.npz", OLD / "COUNT_INDEX.json", OLD / "ROOT_ACCEPTANCE.json"]
    report = {
        "status": "INDEPENDENT_EXISTING_RESULT_RECOMPUTATION_PASS",
        "UTC": datetime.now(timezone.utc).isoformat(),
        "ROOT_acceptance": False,
        "review_owner": "Codex <node-root>/role_swap_math_review",
        "audit_script_sha256": sha(Path(__file__)),
        "source_files_sha256_relative_to_P2": {f.relative_to(BASE).as_posix(): sha(f) for f in source_files},
        "raw_spot_source_files_sha256_relative_to_P2": raw_pins,
        "code_note_input_pins_match": True,
        "upstream_ROOT_pins_match": True,
        "declared_lock_UTC": lock["locked_at_utc"],
        "candidate_result_UTC": r["UTC"],
        "lock_timing_scope": "Candidate timestamp follows declared lock and note hash matches; not independent proof that no earlier unrecorded calculation occurred.",
        "tables_recomputed": tables,
        "old_T05_T10_folds_exact": old_folds,
        "run_metric_fields_compared": values_checked,
        "integer_metric_fields_compared": integers_checked,
        "max_run_metric_abs_error": max_error,
        "corner_and_medium_summary_rows_checked": summary_rows,
        "complete_8x8_counts_and_probabilities_checked": True,
        "raw_spot_runs": r["spot_check_runs"],
        "raw_spot_tables_rebuilt_exact": raw_tables,
        "old_raw_key_tables_rebuilt": 0,
        "derived_rows_checked": len(derived),
        "max_derived_abs_error": derived_error,
        "counting_scope": {
            "lag1_origin_records": "299 times per window; primary0.5-298.5ns, late300.5-598.5ns",
            "lag10_origin_records": "290 times per window",
            "pair_count_per_time": 199,
            "composition_weighting": "pooled contact-pair-origin opportunities, not equal-frame mean O",
            "mask_output_scope": "origin counts/composition for all masks; successor exports for masks3,12,5,10; full8x8 classes, not all256 mask probabilities exported"
        },
        "interpretation_limitations": [
            {"id": "R1", "source": "INTERPRETATION.md:11,85", "issue": "Y double contact is not the largest class among all contacting records; E1 is larger.", "required": "Qualify dominance as a major multi-edge component, not all contact layouts."},
            {"id": "R2", "source": "INTERPRETATION.md:40", "issue": "Pooled target-shared proportion and role-invariant multi-edge proportion are different estimands; neither decomposes the accepted equal-frame O.", "required": "Describe role-dependent recoding and differing summaries; do not assign causal shares or O sources from their contrast."},
            {"id": "R3", "source": "INTERPRETATION.md:100", "issue": "Background dependence is not confined to the three-edge layer; reported X-double composition and specified successors also vary.", "required": "Retain all supported background-dependent quantities with their batch/time limitations."}
        ],
        "scientific_recommendation": "Accept numerical finite-scope diagnostics after ROOT review; restrict interpretation as listed; no sampling or AA-CG promotion.",
        "sampling_status": "NOT_ASSESSED",
        "AA_CG_compatibility": "UNKNOWN",
        "formal_scripts_imported": False,
        "new_scientific_analysis": False,
        "raw_trajectory_read": False,
        "remote_access": False,
        "original_files_modified": False,
        "writes_confined_to_ROOT_REVIEW": True
    }
    output = HERE / "INDEPENDENT_REVIEW.json"
    output.write_text(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    print(json.dumps({"status": report["status"], "tables": tables, "run_metric_fields": values_checked,
                      "summary_rows": summary_rows, "raw_tables": raw_tables, "derived_rows": len(derived),
                      "max_run_error": max_error, "max_derived_error": derived_error,
                      "review_sha256": sha(output)}, ensure_ascii=False))

if __name__ == "__main__":
    main()

