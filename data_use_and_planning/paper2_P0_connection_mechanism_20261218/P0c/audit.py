"""P0c: stdlib-only algebra on frozen summaries. No simulation or pose generation."""
from collections import Counter
import csv
from hashlib import sha256
import io
import itertools
import json
from pathlib import Path
import re
import statistics
import sys

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
BASE = ROOT / "peptide_martini/experiment_results/extension2/document_reading/paper2_derived"
KW = BASE / "GEOMETRIC_REFERENCE_KW_20261203"
OLD = BASE / "GEOMETRIC_REFERENCE_M_20261129"
REL = KW / "release"
REV = KW / "post_release_review"
SI = ROOT / "data_use_and_planning/paper2_manuscript_v0.23.3/supporting_information.md"
PARENTS = ("A1", "A2", "A3", "B1", "B2", "B3")
METRICS = ("X2", "Y2", "XmY", "M", "B", "R")
SOURCES = ("samp", "ref", "samp-ref", "full", "full-samp")
CONFIGS = ("AA_C", "AA_F")
PAIRS = {"pair1": ("WFD/WDF", "near", "far", "historical_no_manuscript"),
         "pair2": ("KWW/WKW", "short", "mid", "retained_descriptive_S20")}
if not __debug__:
    raise RuntimeError("Run without -O: checks must be enabled")


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def close(a, b, tol=1e-8):
    assert abs(a-b) < tol, (a, b)


def interval(values):
    assert len(values) == 6
    avg = statistics.mean(values)
    half = statistics.stdev(values) * 2.570581835636305 / 6**0.5
    return avg, avg-half, avg+half


def tabulate(rows):
    stream = io.StringIO()
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    for row in rows:
        writer.writerow([f"{x:.8f}" if isinstance(x, float) else x for x in row])
    return stream.getvalue()


assert digest(REL/"RECEIPT.json") == "8e1848d872fcb0f180e0e246ab78bad39290cbc4282b31ccdd4b5acf5b959e3d"
receipt = json.loads((REL/"RECEIPT.json").read_bytes())
for path, key in [(KW/"PLAN_FIXED.md", "plan"), (KW/"KW_GEOM_LOCK.json", "lock"),
                  (REL/"RESULTS.json", "result"), (REL/"TABLES.txt", "table")]:
    assert digest(path) == receipt[key+"_sha256"], path
assert digest(OLD/"RESULTS.json") == "04107c66b06b912807364f94a4ccee98c7ed6c52a78585b067325b449403c504"
assert digest(REV/"RELEASE_DISPOSITION.md") == "dc0bc755f767ec29b49f022dd79112374253279714889dcba70a7ce3196f21eb"
assert digest(SI) == "03019a8cc41022d3fbb4437d1d6781f7b3d27cdd49df35b19d9645a21c60e96a"
release = json.loads((REL/"RESULTS.json").read_bytes())
audit = json.loads((REV/"AUDIT_RELEASE_RESULT.json").read_bytes())
old = json.loads((OLD/"RESULTS.json").read_bytes())
assert audit["result_sha256"] == receipt["result_sha256"] and audit["status"] == "PASS"
group = ["pair", "scope", "window", "config", "contrast"]
detail = [group + ["parent", "metric"] + [s+"_pp" for s in SOURCES]]
summary = [group + ["metric", "source", "mean_pp", "lo95", "hi95", "n_positive", "n_parents"]]
support = [["pair", "scope", "window", "config", "arm", "parent", "pool", "drawn", "kept",
            "low", "low_four_edges", "retained_bridges", "ref_bridge_weight",
            "stream_gap_XmY_pp", "stream_gap_B_pp", "stream_gap_R_pp"]]
for pair, (name, left, right, scope) in PAIRS.items():
    cells = release["arm_parent_windows"][pair]
    sums = release["summaries"][pair]
    assert len(cells) == 48
    low_by_arm, low_masks = Counter(), Counter()
    for key, v in sorted(cells.items()):
        cfg, arm, p, window = key.split("|")
        n = v["n_drawn"]
        assert n == (250 if pair == "pair1" else 2000)
        assert n-v["n_kept"] == v["low"] == len(v["low_ids"])
        assert all(min(i["valid_contact_poses_per_stream"]) < 50 for i in v["low_ids"])
        low_by_arm[f"{cfg}|{arm}|{window}"] += v["low"]
        low_masks.update(str(i["mask"]) for i in v["low_ids"])
        for src in ("samp", "ref", "full"):
            a = v[src]
            close(a["X2"]-a["Y2"], a["XmY"])
            close(a["X2"]-a["M"], a["B"]*(1-a["R"]))
        close(v["samp"]["B"] * v["n_kept"], v["real_bridges_retained"])
        close(v["ref"]["B"] * v["n_kept"], v["reference_bridge_weight"])
        gaps = []
        for q in ("XmY", "B", "R"):
            a, b = v["each_stream"]
            gap = 100*abs(a[q]-b[q])
            close(gap, v["mc_diff_pp"][q])
            assert v["mc_gate"][q] and gap <= (2 if q == "R" else 1)
            gaps.append(gap)
        support.append([name, scope, window, cfg, arm, p, v["n_contact_pool"], n, v["n_kept"],
                        v["low"], sum(i["mask"] == 15 for i in v["low_ids"]),
                        v["real_bridges_retained"], v["reference_bridge_weight"], *gaps])
    assert dict(low_by_arm) == audit[pair]["low_by_arm"] and dict(low_masks) == audit[pair]["low_masks"]
    assert sum(v["low"] > 0 for v in cells.values()) == audit[pair]["affected_cells"]
    if pair == "pair2":
        assert sum(v["n_contact_pool"] for v in cells.values()) == 3101566
    else:
        assert old["checks"]["low_support"] == sum(low_by_arm.values()) == 1

    for w, c, q in itertools.product(("primary", "shift"), CONFIGS, METRICS):
        contrast = f"{left}-{right}"
        key = f"{w}|{c}|{contrast}|{q}|"
        mixed = any(low_by_arm[f"{c}|{a}|{w}"] for a in (left, right))
        assert (sums[key+"full-ref"]["mean_ci"] is None) == mixed
        hdr = [name, scope, w, c, contrast]
        values = {s: [] for s in SOURCES}
        for p in PARENTS:
            x, y = [cells[f"{c}|{a}|{p}|{w}"] for a in (left, right)]
            delta = {s: 100*(x[s][q]-y[s][q]) for s in ("samp", "ref", "full")}
            delta["samp-ref"] = delta["samp"]-delta["ref"]
            delta["full-samp"] = delta["full"]-delta["samp"]
            for s in SOURCES:
                close(delta[s], sums[key+s]["parents_pp"][p])
                values[s].append(delta[s])
            detail.append(hdr + [p, q] + [delta[s] for s in SOURCES])
        for s, vec in values.items():
            ci = interval(vec)
            for actual, released in zip(ci, sums[key+s]["mean_ci"]):
                close(actual, released)
            if pair == "pair1" and q in ("B", "M", "R") and s != "full-samp":
                prev_key = "|".join(("main" if w == "primary" else w, c.replace("_","-"), contrast,
                                     {"M":"joint","B":"bridge","R":"R"}[q],
                                     "diff" if s=="samp-ref" else s))
                for actual, previous in zip(ci, old[prev_key]):
                    close(actual, 100*previous)
            summary.append(hdr + [q, s, *ci, sum(x>0 for x in vec), len(vec)])

# Check all six S20 table rows and the seven interval triplets in the two paragraphs.
sec = SI.read_text(encoding="utf8").split("## S20. ")[1].split("## S21. ")[0].replace("−","-")
rows = [line for line in sec.splitlines() if line.startswith("| ")][1:]
assert len(rows) == 6
s20 = release["summaries"]["pair2"]


def check_ci(line, keys):
    triplets = re.findall(r"([-+]?\d+\.\d+) \[([-+]?\d+\.\d+), ([-+]?\d+\.\d+)\]", line.replace(" points ["," ["))
    assert len(triplets) == len(keys)
    for triplet, key in zip(triplets, keys):
        assert list(map(float, triplet)) == [round(v,2) for v in s20[key]["mean_ci"]], key


for q, line in zip(("XmY","X2","Y2","B","M","R"), rows):
    check_ci(line, [f"primary|{c}|short-mid|{q}|{s}" for c in CONFIGS for s in SOURCES[:3]])
check_ci(sec.split("The three columns of each configuration")[1],
         [f"primary|F-C|short-mid|M|{s}" for s in SOURCES[:3]] +
         [f"primary|{c}|short-mid|XmY|full-samp" for c in CONFIGS] +
         [f"shift|{c}|short-mid|XmY|samp-ref" for c in CONFIGS])

files = {"parents.tsv": tabulate(detail), "summary.tsv": tabulate(summary), "support.tsv": tabulate(support)}
if len(sys.argv) == 3 and sys.argv[1] == "--emit":
    sys.stdout.write(files[sys.argv[2]])
elif len(sys.argv) == 1:
    for file, content in files.items():
        assert (OUT/file).read_text(encoding="utf8") == content, file
    print("PASS: 96 arm cells; 288 parent rows; 240 summary rows; 48 historical CIs; S20 43/43 triplets.")
else:
    raise SystemExit("python3 -B audit.py [--emit parents.tsv|summary.tsv|support.tsv]")
