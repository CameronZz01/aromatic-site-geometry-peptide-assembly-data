#!/usr/bin/env python3
"""Independent set/Counter replay; never imports the event producer kernel."""
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def check(condition, message):
    if not condition:
        raise AssertionError(message)


def close(a, b, message):
    check(np.array_equal(np.asarray(a), np.asarray(b), equal_nan=True), message)


def audit_one(source, output):
    metadata = json.loads((output / "RUN_EVENTS.json").read_text())
    for name, expected in metadata["source_files_sha256"].items():
        check(sha(source / name) == expected, "source_sha_" + name)
    check(sha(output / "TARGET_EVENTS.npz") == metadata["target_events_sha256"], "payload_sha")
    original = np.load(source / "TARGET_FRAMES.npz", allow_pickle=False)
    actual = np.load(output / "TARGET_EVENTS.npz", allow_pickle=False)
    n, target = int(original["n_peptides"]), int(original["target_id"])
    time = original["time_ps"].tolist()
    close(actual["time_ps"], time, "time")
    check(n == 200 and target == 0 and len(time) == 600, "registered_identity")
    partner_ids = [p for p in range(n) if p != target]
    close(actual["partner_ids"], partner_ids, "partner_ids")
    sets, statics = [], []
    keys, offsets = original["residue_keys"], original["residue_key_offsets"]
    for k in range(len(time)):
        first, second, incident = set(), set(), 0
        for raw in keys[offsets[k]:offsets[k + 1]]:
            a, b = divmod(int(raw), 2 * n)
            check(0 <= a < b < 2 * n and a // 2 != b // 2, "canonical_source_key")
            for left, right in ((a, b), (b, a)):
                if left // 2 == target:
                    (first if left % 2 == 0 else second).add(right // 2)
                    incident += 1
        sets.append((first, second))
        share, union = len(first & second), len(first | second)
        statics.append([len(first), len(second), share, union, incident, share / union if union else np.nan,
                        len(first - second), len(second - first)])
        for slot, partners in enumerate((first, second)):
            close(np.flatnonzero(actual["site_partner_presence"][k, slot]), sorted(partners), "presence")
        state = [2 if p in first and p in second else 1 if p in first else 3 if p in second else 0 for p in partner_ids]
        close(actual["partner_states"][k], state, "state")
    close(actual["static_values"], statics, "reconstructed_static")
    fields = original["fields"].tolist()
    close(original["values"][:, [fields.index(v) for v in actual["static_fields"].tolist()]], statics, "source_static")
    pairs_checked = 0
    by_time = {stamp: i for i, stamp in enumerate(time)}
    for lag in (1000, 10000):
        tag = f"tau{lag}ps"
        pairs = [(i, by_time[t + lag]) for i, t in enumerate(time) if t + lag in by_time]
        close(actual[tag + "__index_old"], [a for a, _ in pairs], "pair_old")
        close(actual[tag + "__index_new"], [b for _, b in pairs], "pair_new")
        close(actual[tag + "__time_old_ps"], [time[a] for a, _ in pairs], "pair_old_time")
        close(actual[tag + "__time_new_ps"], [time[b] for _, b in pairs], "pair_new_time")
        expected_events = {name: [] for name in ("site1", "site2", "union")}
        expected_transitions = []
        for a, b in pairs:
            old1, old2 = sets[a]
            new1, new2 = sets[b]
            for role, old, new in (("site1", old1, new1), ("site2", old2, new2), ("union", old1 | old2, new1 | new2)):
                oldn, newn, keep = len(old), len(new), len(old & new)
                expected_events[role].append([oldn, newn, keep, len(new - old), len(old - new), keep / oldn if oldn else np.nan,
                                              len(old ^ new) / (oldn + newn) if oldn + newn else np.nan,
                                              keep / len(old | new) if old | new else np.nan])
            count = Counter()
            for p in partner_ids:
                def classify(x, y):
                    return 2 if p in x and p in y else 1 if p in x else 3 if p in y else 0
                count[(classify(old1, old2), classify(new1, new2))] += 1
            expected_transitions.append([[count[(i, j)] for j in range(4)] for i in range(4)])
        close(actual[tag + "__state_transitions"], expected_transitions, "endpoint_state_counts")
        for role, expected in expected_events.items():
            expected = np.asarray(expected)
            close(actual[tag + "__" + role + "__events"], expected, "endpoint_events_" + role)
            for window, (lo, hi) in {"primary": (500, 299500), "late": (300500, 599500)}.items():
                selected = [i for i, (a, b) in enumerate(pairs) if time[a] >= lo and time[b] <= hi]
                report = metadata["window_lag_reports"][tag][role][window]
                check(report["time_pairs"] == len(selected), "report_pair_count")
                check(report["missing_expected_new_endpoints"] == 0, "unexpected_missing_endpoint")
                for column, name in enumerate(actual["event_fields"].tolist()):
                    values = expected[selected, column]
                    finite = np.isfinite(values)
                    metric = report["metrics"][name]
                    want = float(values[finite].mean()) if finite.any() else None
                    check(metric["equal_time_pair_mean"] == want, "report_mean")
                    check(metric["defined_target_pairs"] == metric["defined_time_pairs"] == int(finite.sum()), "report_coverage")
                    check(metric["all_target_pairs"] == metric["all_time_pairs"] == len(selected), "report_denominator")
                if role == "union":
                    expected_counts = np.asarray(expected_transitions)[selected].sum(axis=0)
                    close(report["state_transition_counts"], expected_counts, "report_transition_count")
                    close(report["state_transition_counts_per_target_time_pair"], expected_counts / len(selected), "report_transition_mean")
        pairs_checked += len(pairs)
    for window, (lo, hi) in {"primary": (500, 299500), "late": (300500, 599500)}.items():
        selected = [i for i, t in enumerate(time) if lo <= t <= hi]
        for column, name in enumerate(actual["static_fields"].tolist()):
            values = np.asarray(statics)[selected, column]
            finite = np.isfinite(values)
            metric = metadata["static_windows"][window][name]
            check(metric["equal_time_pair_mean"] == (float(values[finite].mean()) if finite.any() else None), "static_window_mean")
            check(metric["defined_time_pairs"] == int(finite.sum()), "static_window_coverage")
    original.close()
    actual.close()
    return {"run_id": metadata["run_identity"]["run_id"], "status": "PASS", "frames_checked": len(time), "endpoint_pairs_checked": pairs_checked}


if __name__ == "__main__":
    lock = json.loads((HERE / "INPUT_LOCK.json").read_text())
    for name, key in (("target_identity.py", "consumer_sha256"), ("READING_NOTE.md", "reading_note_sha256")):
        check(sha(HERE / name) == lock[key], "input_lock_" + name)
    results = []
    for relative, hashes in sorted(lock["sources"].items()):
        source = HERE.parent / relative
        for name, expected in hashes.items():
            check(sha(source / name) == expected, "locked_source_" + name)
        results.append(audit_one(source, HERE / "runs" / source.name))
    report = {"UTC": datetime.now(timezone.utc).isoformat(), "status": "PASS", "independent_algorithm": "Python sets and Counter; no producer import",
              "independent_executor": False, "auditor_sha256": sha(__file__), "runs": results,
              "scientific_group_acceptance": False, "sampling_upgrade": False}
    output = HERE / "AUDIT_REPLAY.json"
    temporary = output.with_suffix(".json.tmp")
    temporary.write_text(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n")
    temporary.replace(output)
    print(json.dumps({"status": report["status"], "runs": len(results), "frames": sum(r["frames_checked"] for r in results),
                      "endpoint_pairs": sum(r["endpoint_pairs_checked"] for r in results)}))
