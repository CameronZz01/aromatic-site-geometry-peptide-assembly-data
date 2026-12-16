"""Read CI arrays at fixed origins only (no lagged pairing); emit feasibility JSON."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
CI = HERE.parent / "CONF_INTERVENTION_WFDWDF_20261119"
READ = CI / "readout/READ_20261124"
NPZ = CI / "production/DEPLOY/POSTREAD_COLLECTED_20261124/collected"
ROOT_SHA = "7a6c9e20a1f4f985eb3a224a14048eb42c945cb42c7279c6fd0a1706d6332da2"
FULL_TIMES = np.arange(10000, 600001, 100)
ORIGIN_TIMES = np.arange(10000, 298001, 100)
TWO = (("dual", (3, 5, 10, 12)), ("joint2", (6, 9)))
STARTS = tuple((b, i) for b in "AB" for i in (1, 2, 3))
CONFIGS = ("AA-C", "AA-F")
ARMS = ("near", "far")


def require(ok, what):
    if not ok:
        raise ValueError(what)


def sha(path):
    with path.open("rb") as data:
        return hashlib.file_digest(data, "sha256").hexdigest()


def matrix(keys, offsets):
    """All molecule-pair site masks, origin frames only. Store upper triangle."""
    n = len(offsets) - 1
    t = np.repeat(np.arange(n), np.diff(offsets))
    i, j = keys // 64, keys % 64
    require(np.all((i >= 0) & (j < 64) & (i // 2 < j // 2)), "unordered/self key")
    # Keys must not be repeated at a given frame: duplicated edges could fake parity.
    key_id = t * (64 * 64) + keys
    require(np.unique(key_id).size == keys.size, "duplicate key in frame")
    masks = np.zeros((n, 32, 32), dtype=np.uint8)
    np.bitwise_or.at(masks, (t, i // 2, j // 2), (1 << (2 * (i % 2) + j % 2)).astype(np.uint8))
    return masks


def measure(masks, times):
    require(masks.shape == (len(times), 32, 32), "shape")
    adj = (masks | masks.transpose(0, 2, 1)) > 0
    h = masks[:, :24, 24:]
    all_counts = {}
    for label, codes in TWO:
        t, i, j = np.nonzero(np.isin(h, codes))
        pair = i * 8 + j
        jj = j + 24
        nbr = (adj[t, i] | adj[t, jj]).sum(axis=1) - 2
        require(np.all((0 <= nbr) & (nbr <= 30)), "external neighbour range")
        opportunities = 30 - nbr
        nonzero = opportunities > 0
        all_n = int(t.size)
        t, pair, opportunities, nbr = (x[nonzero] for x in (t, pair, opportunities, nbr))
        # Grid runs of the same layout and pair, unbroken by other classes or ineligible origins.
        order = np.lexsort((t, pair))
        ps, ts = pair[order], t[order]
        segments = np.count_nonzero((ps[1:] != ps[:-1]) | (ts[1:] != ts[:-1] + 1))
        if ps.size:
            segments += 1
        tid = (times[t] - 10000) // 50000
        deg = np.minimum(nbr // 4, 3)
        cell = 4 * tid + deg
        strata = {}
        for g in range(24):
            ix = cell == g
            strata[str(g)] = dict(pair_times=int(np.sum(ix)), opportunities=int(opportunities[ix].sum()),
                                  unique_pairs=int(np.unique(pair[ix]).size))
        all_counts[label] = dict(all_pair_times=all_n, eligible_pair_times=int(t.size),
                                 unique_pairs=int(np.unique(pair).size), layout_episodes=int(segments),
                                 opportunities=int(opportunities.sum()), strata=strata)
    a, b = (all_counts[name] for name, _ in TWO)
    common = [str(g) for g in range(24)
              if all(c["strata"][str(g)]["pair_times"] >= 10
                     and c["strata"][str(g)]["unique_pairs"] >= 3 for c in (a, b))]
    for c in (a, b):
        c["common_opportunities"] = sum(c["strata"][k]["opportunities"] for k in common)
        c["common_fraction"] = c["common_opportunities"] / c["opportunities"] if c["opportunities"] else 0
        require(sum(s["opportunities"] for s in c["strata"].values()) == c["opportunities"]
                and sum(s["pair_times"] for s in c["strata"].values()) == c["eligible_pair_times"],
                "stratum count closure")
    shared_blocks = sorted({int(k) // 4 for k in common})
    reasons = [label + ":" + item for label, c in all_counts.items()
               for item, threshold in (("eligible_pair_times", 100), ("unique_pairs", 15),
                                       ("layout_episodes", 30), ("common_fraction", 0.6))
               if c[item] < threshold]
    if len(shared_blocks) < 4:
        reasons.append("fewer than four common time blocks")
    return dict(counts=all_counts, common_strata=common, common_time_blocks=shared_blocks,
                gate_pass=not reasons, failures=reasons)


def source_runs():
    root = READ / "ROOT_SCIENTIFIC_ACCEPTANCE_20261124.json"
    per = READ / "direction/PER_RUN.json"
    require(sha(root) == ROOT_SHA, "acceptance identity")
    acc = json.loads(root.read_text())
    per_sha = sha(per)
    require(per_sha in acc["result_sha256"].values(), "PER_RUN not bound in acceptance")
    require(acc["planned_runs"] == acc["accepted_scientific_samples"] == 24 and not acc["missing_runs"],
            "acceptance must cover complete design")
    reg = json.loads(per.read_text())["runs"]
    expected = {(c, a, b, i) for c in CONFIGS for a in ARMS for b, i in STARTS}
    require(len(reg) == 24 and {(v["configuration"], v["arm"], v["batch"], v["packing"])
                               for v in reg.values()} == expected, "factorial grid")
    for cfg in CONFIGS:
        for b, i in STARTS:
            parents = [v["parent_run_id"] for v in reg.values()
                       if (v["configuration"], v["batch"], v["packing"]) == (cfg, b, i)]
            require(len(parents) == 2 and parents[0] == parents[1], "matched parent identity")
    require(len({v["parent_run_id"] for v in reg.values()}) == 12, "parent uniqueness")
    return reg, per_sha


def audit():
    frozen = json.loads((HERE / "PILOT_FREEZE.json").read_text())
    require(frozen["outcome_read_authorized"] is False, "pilot-only freeze")
    for f, digest in frozen["files"].items():
        require(sha(HERE / f) == digest, "changed frozen file " + f)
    reg, per_sha = source_runs()
    runs = {}
    for rid, info in sorted(reg.items()):
        path = NPZ / rid / "SCIENCE/SITE_FRAMES_100PS.npz"
        digest = sha(path)
        require(digest == info["sites_sha256"], rid + ": array identity")
        with np.load(path, allow_pickle=False) as z:
            require(str(z["run_id"]) == rid and list(z["species"]) == ["WFD"] * 24 + ["WDF"] * 8,
                    rid + ": sample labels")
            require(np.array_equal(z["site_residues"], [[1, 2]] * 24 + [[1, 3]] * 8)
                    and float(z["cutoff_nm"]) == 0.60, rid + ": site definition")
            times = z["time_ps"]
            require(np.array_equal(times, FULL_TIMES), rid + ": grid")
            offsets = z["residue_key_offsets"]
            packed = z["residue_keys"]
            require(offsets.shape == (len(times) + 1,) and offsets[0] == 0
                    and offsets[-1] == len(packed) and np.all(np.diff(offsets) >= 0), rid + ": ragged offsets")
            n = len(ORIGIN_TIMES)
            # Do not decode any frame outside the origins or pair an origin with a future frame.
            seeds = matrix(packed[:offsets[n]], offsets[:n+1])
        output = measure(seeds, ORIGIN_TIMES)
        runs[rid] = dict(**{k: info[k] for k in ("configuration", "arm", "batch", "packing", "parent_run_id")},
                         sites_sha256=digest, **output)
    configs = {}
    for config in CONFIGS:
        passing = []
        for b, i in STARTS:
            rows = [r for r in runs.values() if (r["configuration"], r["batch"], r["packing"]) == (config, b, i)]
            require(len(rows) == 2, "missing matched near/far arm")
            if all(r["gate_pass"] for r in rows):
                passing.append(b + str(i))
        configs[config] = dict(passing_matched_starts=passing, gate_pass=len(passing) >= 5)
    gate = "ELIGIBLE_TO_FREEZE_B" if all(c["gate_pass"] for c in configs.values()) else "STOP_INSUFFICIENT_SUPPORT"
    return dict(phase="A origin-only feasibility support; no lagged outcomes computed", gate=gate,
                origin_frames=len(ORIGIN_TIMES), acceptance_sha256=ROOT_SHA, per_run_sha256=per_sha,
                protocol_sha256=sha(HERE/"PROTOCOL.md"), config_summary=configs, runs=runs)


def selftest():
    # Template starts as dual 0–24; later the same pair uses both sites.
    t = np.arange(10000, 10500, 100)
    def edge(a, ai, b, bi):
        return 64*(2*a+ai) + 2*b+bi
    seq = [[edge(0, 0, 24, 0), edge(0, 1, 24, 0), edge(0, 0, 1, 0),
            edge(1, 0, 24, 0), edge(24, 0, 25, 0)],
           [edge(0, 0, 24, 0), edge(0, 1, 24, 0)],
           [edge(0, 0, 24, 0), edge(0, 1, 24, 1)],
           [edge(0, 0, 24, 0), edge(0, 1, 24, 0), edge(0, 1, 24, 1)],
           [edge(0, 0, 24, 0), edge(0, 0, 24, 1)]]
    m = matrix(np.concatenate(seq), np.r_[0, np.cumsum([len(a) for a in seq])])
    x = measure(m,t)
    # Extra 1–24 heterotypic edge in frame 0 is single and excluded.
    d,j = x["counts"]["dual"],x["counts"]["joint2"]
    require((d["eligible_pair_times"],d["unique_pairs"],d["layout_episodes"],d["opportunities"]) == (3,1,2,88),
            "dual/opportunity/episode test")
    require((j["eligible_pair_times"],j["unique_pairs"],j["opportunities"]) == (1,1,30),
            "joint classification; three edges excluded")
    require(not x["gate_pass"], "sparse support must not pass")
    print("PASS synthetic: two directions, disjoint vs three edges, duplicate third contact excluded, episode counting, sparse gate")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--self-test", action="store_true")
    p.add_argument("--out",type=Path)
    args=p.parse_args()
    if args.self_test:
        selftest()
    else:
        require(args.out is not None and not args.out.exists(), "new output path required")
        result=audit()
        with args.out.open("x") as f:
            json.dump(result, f, indent=2, allow_nan=False)
            f.write("\n")
        print(result["gate"], result["config_summary"])
