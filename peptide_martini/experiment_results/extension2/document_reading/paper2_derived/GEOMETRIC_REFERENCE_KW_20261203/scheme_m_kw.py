#!/usr/bin/env python3
"""Random-orientation geometric reference (scheme M) for the KWW/WKW intervention pack. Execution line, 2026-12-03.

Port of GEOMETRIC_REFERENCE_M_20261129/scheme_m.py (pair 1, WFD/WDF). Zero MD. Reads the 24 archived production
trajectories through the reader that the frozen batch readout used. Not registered, not accepted by the expert line.

  python3 -B scheme_m_kw.py selftest              synthetic checks of masks, slot order, rotations, estimators
  python3 -B scheme_m_kw.py pool                  technical qualification of the whole contact pool (no random poses):
                                                  every contacted KWW-WKW pair-time on the registered grid, frozen-reader
                                                  masks vs an independent minimum-image calculation, histograms vs the
                                                  frozen readout, mask recomputed from unwrapped molecules, hard core
  python3 -B scheme_m_kw.py timing                cost of random-pose proposals on 96 records; mask counts are discarded
  python3 -B scheme_m_kw.py smoke                 end-to-end run of `full` and `tables` with a stub in place of the random
                                                  poses (reference := observed mask); checks reference == observed; deletes
  python3 -B scheme_m_kw.py full PLAN_SHA         the single run; refuses unless PLAN_FIXED.md is present with that sha
  python3 -B scheme_m_kw.py resume PLAN_SHA       completes the missing chunks of an interrupted run (same seeds per record)
  python3 -B scheme_m_kw.py tables PLAN_SHA       aggregation into TABLES.txt / RESULTS.json

The run parameters (records per arm-window, poses per record, streams, cap, budget) are read from PLAN_FIXED.md's
machine block; nothing in this file fixes them.
"""
import hashlib
import importlib.util
import json
import math
import re
import shutil
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
D2 = HERE.parent
KWP = D2 / "KW_PRODUCTION_20261130"
RUNTIME = KWP / "readout_preparation/verified_batch_runtime"
FROZEN = KWP / "readout_preparation/READ_20261202_FROZEN_BATCH"
ADAPTER = D2 / "KW_PREFLIGHT_20261129/accept_preflight.py"
PAIR1 = D2 / "GEOMETRIC_REFERENCE_M_20261129"
PAIR1_PER_RUN = D2 / "CONF_INTERVENTION_WFDWDF_20261119/readout/READ_20261124/direction/PER_RUN.json"
PINNED = {
    ADAPTER: "7b6bf9ae9db8782a17f9f33fcb0dfa6588733a3accad2adfe40f6d6bb4a33dfc",
    D2 / "PARATERA_CLUSTER_20261023/HETERO_AA24_CG6_20261110/package/reader_aa/hetero_adapter.py":
        "75d630f7dc34f79f87b2067504a027abd0825b5f416bd68eaac33d9bb8933861",
    RUNTIME / "frame_layout_candidate.py": "1988d757887b6a511177f67dc30fc214f99d00d7e3e847d2a208fcc405dbb0cb",
    RUNTIME / "window_counts_candidate.py": "2996ea90eba7c14c509d5e09e2bd6b37eb97219283dc0c7e491563e6322e7e54",
    RUNTIME / "layout_counts_candidate.py": "81cd28448101bfe16f497a282fdc61d97158ce0be0c3fb2480b412282b6a106c",
    FROZEN / "FROZEN_BATCH_READOUT.json": "11bedb6d796b5d1197d73baafb8af5315d919d01464bceff595bb0621e426c0c",
    FROZEN / "INPUT_AUDIT.json": "d024bd191019d329d851d4f392e2e18518467346ab18bd454e51d356874c1b17",
    PAIR1_PER_RUN: "9ec834778ef241b5d919ecca9c7207dfacfa5f4ef53112a729a743795551d67c",
}
WINDOWS = (("primary", 10_000, 299_000), ("shift", 310_000, 599_000))
CUT, HARD = 0.60, 0.80
RAD = {"C": 0.170, "N": 0.155, "O": 0.152}
SLOT = np.array([0] * 5 + [1] * 5)
CLASS = {"single": (1, 2, 4, 8), "SDX": (5, 10), "SDY": (3, 12), "NB": (6, 9), "E3": (7, 11, 13, 14), "E4": (15,)}
MASKSET = {k: np.isin(np.arange(16), v) for k, v in CLASS.items()}
MASKSET["M"] = MASKSET["NB"] | MASKSET["E3"] | MASKSET["E4"]
MASKSET["B"] = MASKSET["SDX"] | MASKSET["E3"] | MASKSET["E4"]
MASKSET["BJ"] = MASKSET["E3"] | MASKSET["E4"]
MASKSET["X2"] = MASKSET["SDX"] | MASKSET["M"]
MASKSET["Y2"] = MASKSET["SDY"] | MASKSET["M"]
ARMS = {"SHORT": "short", "MID": "mid"}


def require(ok, why):
    if not ok:
        raise SystemExit("STOP: " + why)


def sha(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def check_pins():
    for path, h in PINNED.items():
        require(sha(path) == h, f"pinned input changed: {path}")


def runs():
    """24 production run ids with their XTC paths and frozen-readout keys, bound to INPUT_AUDIT."""
    audit = json.loads((FROZEN / "INPUT_AUDIT.json").read_bytes())["input_streams"]
    require(len(audit) == 24, "INPUT_AUDIT does not list 24 streams")
    out = []
    for rid in sorted(audit):
        m = re.fullmatch(r"kwci__K24W08__(AA_[CF])__(SHORT|MID)__([AB])__p([123])", rid)
        require(m is not None, f"unexpected run id {rid}")
        cfg, arm, batch, n = m.groups()
        caps = sorted((KWP / "collected").glob(f"{cfg}__{batch}__p{n}_*"))
        require(len(caps) == 1, f"{rid}: expected one collected capsule, found {len(caps)}")
        out.append(dict(rid=rid, cfg=cfg, arm=ARMS[arm], parent=f"{batch}{n}", xtc=caps[0] / ARMS[arm] / "md.xtc",
                        xtc_sha=audit[rid]["xtc_sha"], key=f"{cfg}|{batch}{n}|{ARMS[arm]}"))
    return out


def mic(d, box):
    return d - box * np.rint(d / box)


def masks(bx, by):
    """Registered layout mask: bit 2*s_X + s_Y set when any bead of X site s_X is within CUT of any bead of Y site s_Y."""
    close = np.linalg.norm(bx[..., :, None, :] - by[..., None, :, :], axis=-1) <= CUT
    m = np.zeros(close.shape[:-2], dtype=np.int64)
    for sx in (0, 1):
        for sy in (0, 1):
            m |= close[..., SLOT == sx, :][..., :, SLOT == sy].any(axis=(-1, -2)).astype(np.int64) << (2 * sx + sy)
    return m


def rotations(rng, n):
    q = rng.normal(size=(n, 4))
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    w, x, y, z = q.T
    return np.stack([np.stack([1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)], axis=1),
                     np.stack([2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)], axis=1),
                     np.stack([2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)], axis=1)], axis=1)


def mc(hx, bx, hy, by, rsum, sep, rng, target, cap, block):
    """Pair-1 scheme M proposals: X fixed (centred on its aromatic midpoint); Y rotated uniformly about its own midpoint and
    placed at a uniformly random direction at the observed midpoint separation. Counts masks of poses that pass the hard
    core; stops at `target` poses with an aromatic contact or at `cap` proposals."""
    counts = np.zeros(16, dtype=np.int64)
    valid = proposals = 0
    while proposals < cap and counts[1:].sum() < target:
        R = rotations(rng, block).astype(np.float32)
        u = rng.normal(size=(block, 3))
        u = (u / np.linalg.norm(u, axis=1, keepdims=True) * sep).astype(np.float32)
        py = np.einsum("nij,aj->nai", R, hy) + u[:, None, :]
        ok = (np.linalg.norm(hx[None, :, None, :] - py[:, None, :, :], axis=-1) / rsum[None]).min(axis=(1, 2)) >= HARD
        proposals += block
        valid += int(ok.sum())
        if ok.any():
            pb = np.einsum("nij,aj->nai", R[ok], by) + u[ok][:, None, :]
            counts += np.bincount(masks(np.broadcast_to(bx, (pb.shape[0],) + bx.shape), pb), minlength=16)
    return counts, valid, proposals


class Geometry:
    """Per-configuration constants from the frozen reader: M3 bead matrices, ring atoms, heavy atoms and radii."""

    def __init__(self, cfg):
        adapter = load_module(ADAPTER, "kw_frozen_adapter_" + cfg)
        self.reader, self.ids = adapter.reader_for(cfg)
        rd = self.reader
        require(list(rd.species) == ["KWW"] * 24 + ["WKW"] * 8 and rd.peptide_atoms == 32 * 73, "species or atom count")
        names = [a["name"] for a in rd.atoms[:rd.peptide_atoms]]
        self.P, self.rings, self.heavy, rad = {}, {}, {}, {}
        for s, first in (("KWW", 0), ("WKW", 24)):
            m = rd.context[s]["models"]["M3"]
            self.P[s] = np.asarray(m["matrix"], float)[m["select"]]
            require(self.P[s].shape == (10, 73) and list(m["counts"]) == [5, 5], f"{s}: M3 bead matrix")
            self.rings[s] = [np.asarray(r) for r in rd.context[s]["rings"]]
            require(len(self.rings[s]) == 2 and all(len(r) == 9 for r in self.rings[s]), f"{s}: two indole rings")
            mol = names[first * 73:(first + 1) * 73]
            self.heavy[s] = np.array([n[0] != "H" for n in mol])
            rad[s] = np.array([RAD.get(n[0], 0.0) for n in mol])[self.heavy[s]]
            require(len(rad[s]) == 38 and rad[s].min() > 0, f"{s}: 38 heavy atoms with radii")
        self.rsum = (rad["KWW"][:, None] + rad["WKW"][None, :]).astype(np.float32)

    def frame(self, decoder, t_ps):
        decoder.seek(t_ps // 10)
        fr = decoder.read()
        require(np.isfinite(fr.time) and abs(float(fr.time) - t_ps) < .001 and int(fr.step) == 500 * t_ps, "frame time/step")
        box = np.asarray(fr.box, dtype=float)
        require(box.shape == (3, 3) and np.allclose(box, np.diag(np.diag(box)), atol=1e-6) and np.all(np.diag(box) > 1.3),
                "box is not orthorhombic")
        xyz = np.asarray(fr.x, dtype=float)
        require(xyz.shape == (self.reader.peptide_atoms, 3) and np.isfinite(xyz).all(), "peptide-only coordinates")
        return xyz, np.diag(box)

    def pair(self, mol, x, y, box):
        """Unwrapped X and Y with Y moved to the image of X's aromatic midpoint; returns what scheme M needs."""
        X = mol[x, :1] + mic(mol[x] - mol[x, :1], box)
        Y = mol[y, :1] + mic(mol[y] - mol[y, :1], box)
        bX, bY = self.P["KWW"] @ X, self.P["WKW"] @ Y
        mX = np.mean([X[r].mean(axis=0) for r in self.rings["KWW"]], axis=0)
        mY = np.mean([Y[r].mean(axis=0) for r in self.rings["WKW"]], axis=0)
        shift = mic(mY - mX, box) - (mY - mX)
        Y, bY, mY = Y + shift, bY + shift, mY + shift
        hx, hy = X[self.heavy["KWW"]], Y[self.heavy["WKW"]]
        ratio = float((np.linalg.norm(hx[:, None, :] - hy[None, :, :], axis=-1) / self.rsum).min())
        return dict(real=int(masks(bX, bY)), sep=float(np.linalg.norm(mY - mX)), ratio=ratio,
                    hx=(hx - mX).astype(np.float32), bx=(bX - mX).astype(np.float32),
                    hy=(hy - mY).astype(np.float32), by=(bY - mY).astype(np.float32))


# ---------------------------------------------------------------------------------------------------------------- pool
def pool_worker(run):
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    sys.path.insert(0, str(RUNTIME))
    from frame_layout_candidate import masks_from_positions
    from window_counts_candidate import frame_masks
    require(sha(run["xtc"]) == run["xtc_sha"], f"{run['rid']}: XTC bytes differ from INPUT_AUDIT")
    G = Geometry(run["cfg"])
    rows, hists, mism_indep, mism_unwrap, rejected, ratio_min = [], {}, 0, 0, 0, 9.0
    with XTCFile(str(run["xtc"]), "r") as dec:
        require(len(dec) == 60001, f"{run['rid']}: XTC is not 60001 frames")
        for w, (wname, lo, hi) in enumerate(WINDOWS):
            h = np.zeros(16, dtype=np.int64)
            for t in range(lo, hi + 1, 100):
                xyz, box = G.frame(dec, t)
                _, beads, _ = G.reader.mapped_frame(xyz, box)
                sel = beads["M3"][np.arange(32)[:, None], G.ids]
                keys = np.asarray(G.reader.site_values(sel.reshape(-1, 3), box, "M3", CUT)[1], dtype=np.int64)
                fm = frame_masks(keys)[:24, 24:]
                ind = masks_from_positions(sel, box, cutoff=CUT)
                mism_indep += int((fm != ind).sum())
                h += np.bincount(fm.ravel(), minlength=16)
                mol = xyz.reshape(32, 73, 3)
                for x, yy in zip(*np.nonzero(fm)):
                    g = G.pair(mol, int(x), int(yy) + 24, box)
                    mism_unwrap += int(g["real"] != fm[x, yy])
                    rejected += int(g["ratio"] < HARD)
                    ratio_min = min(ratio_min, g["ratio"])
                    rows.append((w, t, int(x), int(yy) + 24, int(fm[x, yy]), g["real"], g["sep"], g["ratio"]))
            hists[wname] = h.tolist()
    a = np.array(rows, dtype=float)
    np.savez_compressed(HERE / "pool" / (run["rid"] + ".npz"), window=a[:, 0].astype(np.uint8), t_ps=a[:, 1].astype(np.int32),
                        x=a[:, 2].astype(np.int8), y=a[:, 3].astype(np.int8), mask=a[:, 4].astype(np.uint8),
                        real=a[:, 5].astype(np.uint8), sep=a[:, 6].astype(np.float32), ratio=a[:, 7].astype(np.float32))
    return dict(rid=run["rid"], hist=hists, contacts=int(len(rows)), mismatch_frozen_vs_independent=mism_indep,
                mismatch_registered_vs_unwrapped=mism_unwrap, real_pose_rejected=rejected, min_ratio=ratio_min)


def pool():
    check_pins()
    (HERE / "pool").mkdir(exist_ok=False)
    frozen = json.loads((FROZEN / "FROZEN_BATCH_READOUT.json").read_bytes())["integer_windows"]
    allr = runs()
    out, t0 = {}, time.time()
    with Pool(12) as p:
        for res in p.imap_unordered(pool_worker, allr):
            run = next(r for r in allr if r["rid"] == res["rid"])
            res["hist_equals_frozen"] = {w: res["hist"][w] == frozen[run["key"]][w]["0.60"]["hist"] for w, *_ in WINDOWS}
            out[res["rid"]] = res
            print(res["rid"], "contacts", res["contacts"], "hist parity", res["hist_equals_frozen"], "frozen/indep mismatches",
                  res["mismatch_frozen_vs_independent"], "registered/unwrapped mismatches", res["mismatch_registered_vs_unwrapped"],
                  "hard-core rejections", res["real_pose_rejected"], flush=True)
    summary = dict(status="POOL_QUALIFIED" if all(all(r["hist_equals_frozen"].values()) and r["mismatch_frozen_vs_independent"] == 0
                                                  for r in out.values()) else "POOL_CHECK_FAILED",
                   random_poses_generated=False, runs=out, seconds=round(time.time() - t0, 1),
                   totals=dict(contacts=sum(r["contacts"] for r in out.values()),
                               mismatch_frozen_vs_independent=sum(r["mismatch_frozen_vs_independent"] for r in out.values()),
                               mismatch_registered_vs_unwrapped=sum(r["mismatch_registered_vs_unwrapped"] for r in out.values()),
                               real_pose_rejected=sum(r["real_pose_rejected"] for r in out.values()),
                               min_ratio=min(r["min_ratio"] for r in out.values())),
                   program_sha256=sha(__file__), pinned=dict((str(k.relative_to(D2)), v) for k, v in PINNED.items()))
    (HERE / "POOL_CHECK.json").write_text(json.dumps(summary, indent=1) + "\n")
    print(summary["status"], json.dumps(summary["totals"]))


# ------------------------------------------------------------------------------------------------- sampling and runs
def ordered(rid, w, t, x, y):
    """Indices of a run-window's contact records in identity-hash order (independent of layout)."""
    keys = [hashlib.sha256(f"{rid}|{int(t[k])}|{int(x[k])}|{int(y[k])}".encode()).hexdigest() for k in range(len(t))]
    return np.argsort(np.array(keys), kind="stable")


def load_pool(rid):
    with np.load(HERE / "pool" / (rid + ".npz")) as z:
        return {k: z[k] for k in z.files}


def run_unit(job):
    """One chunk of records of one run-window. job: run, run_index, window, ranks, params, outdir, stub."""
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    run, ri, w, ranks, prm, outdir, stub = (job[k] for k in ("run", "run_index", "window", "ranks", "params", "outdir", "stub"))
    G = Geometry(run["cfg"])
    P = load_pool(run["rid"])
    sel = np.flatnonzero(P["window"] == w)
    order = sel[ordered(run["rid"], w, P["t_ps"][sel], P["x"][sel], P["y"][sel])]
    picks = [(int(r), int(order[r])) for r in ranks]
    meta, counts = [], []
    with XTCFile(str(run["xtc"]), "r") as dec:
        for rank, k in sorted(picks, key=lambda rk: int(P["t_ps"][rk[1]])):
            xyz, box = G.frame(dec, int(P["t_ps"][k]))
            g = G.pair(xyz.reshape(32, 73, 3), int(P["x"][k]), int(P["y"][k]), box)
            require(g["real"] == int(P["mask"][k]) and abs(g["sep"] - float(P["sep"][k])) < 1e-4, "record differs from pool")
            cs = []
            for s, seed in enumerate(prm["seeds"]):
                if stub:
                    c = np.zeros(16, dtype=np.int64)
                    c[g["real"]] = prm["target"]
                    valid, prop = prm["target"], prm["block"]
                else:
                    rng = np.random.default_rng([seed, ri, w, rank])
                    c, valid, prop = mc(g["hx"], g["bx"], g["hy"], g["by"], G.rsum, g["sep"], rng, prm["target"], prm["cap"], prm["block"])
                cs.append(np.concatenate([c, [valid, prop]]))
            meta.append([w, rank, int(P["t_ps"][k]), int(P["x"][k]), int(P["y"][k]), int(P["mask"][k]), g["real"], g["sep"], g["ratio"]])
            counts.append(np.array(cs))
    name = f"{run['rid']}__w{w}__r{ranks[0]:05d}.npz"
    np.savez_compressed(Path(outdir) / name, meta=np.array(meta, dtype=float), counts=np.array(counts, dtype=np.int64))
    return name, len(meta)


def jobs(params, outdir, stub, n_records):
    allr, out = runs(), []
    for ri, run in enumerate(allr):
        P = load_pool(run["rid"])
        for w in range(2):
            n = min(n_records, int((P["window"] == w).sum()))
            for a in range(0, n, params["chunk"]):
                out.append(dict(run=run, run_index=ri, window=w, ranks=list(range(a, min(a + params["chunk"], n))),
                                params=params, outdir=str(outdir), stub=stub))
    return out


def plan_params(plan_sha):
    plan = HERE / "PLAN_FIXED.md"
    require(plan.exists(), "PLAN_FIXED.md is absent: the expert line has not fixed the plan")
    require(sha(plan) == plan_sha, "plan sha differs from the one given")
    block = re.search(r"```json\n(\{.*?\})\n```", plan.read_text(encoding="utf-8"), re.S)
    require(block is not None, "plan has no machine block")
    prm = json.loads(block.group(1))
    for k in ("records_per_run_window", "target_contact_poses_per_stream", "cap_proposals_per_stream", "block",
              "seeds", "chunk", "workers", "wall_hours_cap", "pair1_saved_records", "low_support_min", "gate_points"):
        require(k in prm, f"plan machine block lacks {k}")
    return prm


def execute(prm, outdir, stub, skip_done=False):
    params = dict(target=prm["target_contact_poses_per_stream"], cap=prm["cap_proposals_per_stream"], block=prm["block"],
                  seeds=prm["seeds"], chunk=prm["chunk"])
    todo = jobs(params, outdir, stub, prm["records_per_run_window"])
    if skip_done:          # records are seeded per record, so a resumed chunk is identical to an uninterrupted one
        todo = [j for j in todo if not (Path(outdir) / f"{j['run']['rid']}__w{j['window']}__r{j['ranks'][0]:05d}.npz").exists()]
    t0, done = time.time(), 0
    with Pool(prm["workers"]) as p:
        for name, n in p.imap_unordered(run_unit, todo):
            done += n
            if time.time() - t0 > 3600 * prm["wall_hours_cap"]:
                p.terminate()
                (Path(outdir) / "ABORTED_BUDGET.json").write_text(json.dumps(dict(records_done=done, seconds=time.time() - t0)) + "\n")
                raise SystemExit("STOP: wall-time cap reached; no tables (plan rule)")
    return done, time.time() - t0


def full(plan_sha, resume=False):
    check_pins()
    prm = plan_params(plan_sha)
    require(json.loads((HERE / "POOL_CHECK.json").read_text())["status"] == "POOL_QUALIFIED", "pool not qualified")
    out = HERE / "records"
    if resume:
        require(out.exists() and not (HERE / "FULL_DONE.json").exists() and not (HERE / "TABLES.txt").exists(),
                "resume only completes an interrupted run before any table exists")
    else:
        out.mkdir(exist_ok=False)
    done, secs = execute(prm, out, stub=False, skip_done=resume)
    (HERE / "FULL_DONE.json").write_text(json.dumps(dict(records=done, seconds=round(secs, 1), plan_sha256=plan_sha,
                                                         program_sha256=sha(__file__))) + "\n")
    print("FULL DONE", done, "records in", round(secs / 3600, 2), "h")


# ------------------------------------------------------------------------------------------------------------- tables
def tint(v):
    """Paired t over the parents where the quantity is estimable; fewer than five parents -> not reported."""
    from scipy import stats
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    if len(v) < 5:
        return float("nan"), float("nan"), float("nan"), -1
    sd = v.std(ddof=1)
    half = stats.t.ppf(0.975, len(v) - 1) * sd / math.sqrt(len(v)) if sd > 0 else 0.0
    return float(v.mean()), float(v.mean() - half), float(v.mean() + half), int((v > 0).sum())


def welch(a, b):
    from scipy import stats
    a, b = np.asarray(a, float), np.asarray(b, float)
    a, b = a[np.isfinite(a)], b[np.isfinite(b)]
    if min(len(a), len(b)) < 5:
        return float("nan"), float("nan"), float("nan")
    va, vb = a.var(ddof=1) / len(a), b.var(ddof=1) / len(b)
    if va + vb == 0:
        return float(a.mean() - b.mean()), float(a.mean() - b.mean()), float(a.mean() - b.mean())
    df = (va + vb) ** 2 / (va ** 2 / (len(a) - 1) + vb ** 2 / (len(b) - 1))
    d, half = a.mean() - b.mean(), stats.t.ppf(0.975, df) * math.sqrt(va + vb)
    return float(d), float(d - half), float(d + half)


QUANT = ("XmY", "X2", "Y2", "B", "M", "R")
SOURCES = ("full", "samp", "ref", "full-ref", "samp-ref")


def contrast(S, cfg, hi, lo, p, wname, q, src):
    """Change from arm `lo` to arm `hi` for one parent, in points; 'full-ref' and 'samp-ref' subtract the reference change."""
    if src in ("full-ref", "samp-ref"):
        o = src.split("-")[0]
        return 100 * ((S[cfg, hi, p, wname][o][q] - S[cfg, lo, p, wname][o][q]) - (S[cfg, hi, p, wname]["ref"][q] - S[cfg, lo, p, wname]["ref"][q]))
    return 100 * (S[cfg, hi, p, wname][src][q] - S[cfg, lo, p, wname][src][q])


def comparison_lines(S, res, prefix, hi, lo, windows, say):
    parents = sorted({k[2] for k in S})
    for wname in windows:
        say(f"-- {prefix} window {wname}: levels, full pool / sampled observed / reference (percent) --")
        for cfg in ("AA_C", "AA_F"):
            for arm in (lo, hi):
                cells = []
                for q in QUANT:
                    v = [np.mean([S[cfg, arm, p, wname][src][q] for p in parents]) for src in ("full", "samp", "ref")]
                    cells.append(f"{q} {100 * v[0]:.1f}/{100 * v[1]:.1f}/{100 * v[2]:.1f}")
                say(f"  {cfg} {arm:5s} " + "; ".join(cells))
        say(f"-- {prefix} window {wname}: within arm, observed minus reference (points): full pool | sampled --")
        for cfg in ("AA_C", "AA_F"):
            for arm in (lo, hi):
                cells = []
                for q in QUANT:
                    two = []
                    for o in ("full", "samp"):
                        t = tint([100 * (S[cfg, arm, p, wname][o][q] - S[cfg, arm, p, wname]["ref"][q]) for p in parents])
                        res[f"{prefix}|{wname}|{cfg}|{arm}|{q}|{o}-ref"] = t
                        two.append(f"{t[0]:+.2f} [{t[1]:+.2f},{t[2]:+.2f}] {t[3]}/6")
                    cells.append(f"{q} " + " | ".join(two))
                say(f"  {cfg} {arm:5s} " + "; ".join(cells))
        say(f"-- {prefix} window {wname}: {hi} minus {lo} (points): " + " | ".join(SOURCES) + " --")
        for cfg in ("AA_C", "AA_F"):
            for q in QUANT:
                parts_ = []
                for src in SOURCES:
                    d = [contrast(S, cfg, hi, lo, p, wname, q, src) for p in parents]
                    t = tint(d)
                    res[f"{prefix}|{wname}|{cfg}|{hi}-{lo}|{q}|{src}"] = dict(mean=t[0], ci=[t[1], t[2]], positive=t[3], by_parent=d)
                    parts_.append(f"{t[0]:+.2f} [{t[1]:+.2f},{t[2]:+.2f}] {t[3]}/6")
                say(f"  {cfg} {q:4s} " + " | ".join(parts_))
        say(f"-- {prefix} window {wname}: AA-F minus AA-C of the {hi}-minus-{lo} change (Welch): " + " | ".join(SOURCES) + " --")
        for q in QUANT:
            parts_ = []
            for src in SOURCES:
                a, b = (res[f"{prefix}|{wname}|{c}|{hi}-{lo}|{q}|{src}"]["by_parent"] for c in ("AA_F", "AA_C"))
                d = welch(a, b)
                res[f"{prefix}|{wname}|config|{q}|{src}"] = d
                parts_.append(f"{d[0]:+.2f} [{d[1]:+.2f},{d[2]:+.2f}]")
            say(f"  {q:4s} " + " | ".join(parts_))


def summarize(meta_mask, counts, low_min):
    """Arm-window estimates on one set of records: sampled observed (registered masks) and reference (stream mean)."""
    n = counts[:, :, 1:16].sum(axis=2)                                    # contact poses per record and stream
    keep = (n >= low_min).all(axis=1)
    m, c = meta_mask[keep].astype(int), counts[keep][:, :, :16].astype(float)
    pr = {k: (c[:, :, MASKSET[k]].sum(axis=2) / n[keep]) for k in ("X2", "Y2", "B", "M", "BJ", "SDX", "SDY")}
    obs = {k: float(MASKSET[k][m].mean()) for k in ("X2", "Y2", "B", "M")}
    obs["XmY"] = obs["X2"] - obs["Y2"]
    nb = MASKSET["B"][m].sum()
    obs["R"] = float(MASKSET["BJ"][m].sum() / nb) if nb else float("nan")
    ref = {k: float(pr[k].mean()) for k in ("X2", "Y2", "B", "M")}
    ref["XmY"] = ref["X2"] - ref["Y2"]
    sb = pr["B"].mean(axis=1).sum()
    ref["R"] = float(pr["BJ"].mean(axis=1).sum() / sb) if sb > 0 else float("nan")
    streams = []
    for s in range(counts.shape[1]):
        streams.append(dict(XmY=float((pr["X2"][:, s] - pr["Y2"][:, s]).mean()), B=float(pr["B"][:, s].mean()),
                            R=float(pr["BJ"][:, s].sum() / pr["B"][:, s].sum()) if pr["B"][:, s].sum() > 0 else float("nan")))
    dev = {k: max([abs(a[k] - b[k]) for a, b in zip(streams, streams[1:]) if np.isfinite(a[k] - b[k])] or [0.0])
           for k in ("XmY", "B", "R")}
    return obs, ref, dict(n=int(keep.sum()), low=int((~keep).sum()), stream_dev=dev)


def full_pool(hist):
    h = np.asarray(hist, float)
    tot = h[1:].sum()
    o = {k: h[MASKSET[k]].sum() / tot for k in ("X2", "Y2", "B", "M")}
    o["XmY"] = o["X2"] - o["Y2"]
    o["R"] = h[MASKSET["BJ"]].sum() / h[MASKSET["B"]].sum() if h[MASKSET["B"]].sum() else float("nan")
    return o


def tables(plan_sha, recdir=None, stub=False):
    prm = plan_params(plan_sha) if not stub else dict(low_support_min=1, pair1_saved_records=True,
                                                      gate_points=dict(XmY=1.0, B=1.0, R=2.0))
    if not stub:
        require((HERE / "FULL_DONE.json").exists(), "the run has not completed")
    low = prm.get("low_support_min", 50)
    recdir = Path(recdir or HERE / "records")
    frozen = json.loads((FROZEN / "FROZEN_BATCH_READOUT.json").read_bytes())["integer_windows"]
    S, checks = {}, dict(mask_mismatch=0, rejected=0, low_support=0, max_stream_dev={})
    for run in runs():
        for w, (wname, *_r) in enumerate(WINDOWS):
            parts = sorted(recdir.glob(f"{run['rid']}__w{w}__r*.npz"))
            require(parts, f"no records for {run['rid']} {wname}")
            meta = np.concatenate([np.load(p)["meta"] for p in parts])
            counts = np.concatenate([np.load(p)["counts"] for p in parts])
            checks["mask_mismatch"] += int((meta[:, 5] != meta[:, 6]).sum())
            checks["rejected"] += int((meta[:, 8] < HARD).sum())
            obs, ref, info = summarize(meta[:, 5], counts, low)
            checks["low_support"] += info["low"]
            for k, v in info["stream_dev"].items():
                checks["max_stream_dev"][k] = max(checks["max_stream_dev"].get(k, 0.0), v)
            S[run["cfg"], run["arm"], run["parent"], wname] = dict(full=full_pool(frozen[run["key"]][wname]["0.60"]["hist"]),
                                                                   samp=obs, ref=ref, n=info["n"])
    if stub:
        a = np.array([v["samp"][q] for v in S.values() for q in QUANT])
        b = np.array([v["ref"][q] for v in S.values() for q in QUANT])
        require(np.array_equal(np.isnan(a), np.isnan(b)), "stub check failed: estimability differs between sides")
        worst = float(np.nanmax(np.abs(a - b)))
        require(worst < 1e-12, f"stub check failed: reference differs from observed by {worst}")
    out, res = [], dict(checks=checks)

    def say(line):
        out.append(line)
        if not stub:
            print(line)

    gate = {k: 100 * v <= prm["gate_points"][k] for k, v in checks["max_stream_dev"].items()}
    res["precision_gate_met"] = gate
    say("precision gate (largest two-stream difference within the fixed limits): " +
        ", ".join(f"{k} {'met' if v else 'NOT MET'}" for k, v in gate.items()))
    say(f"checks: registered vs recomputed mask mismatches {checks['mask_mismatch']}; real poses rejected by the hard core "
        f"{checks['rejected']}; low-support records excluded {checks['low_support']}; largest two-stream difference at "
        f"run-window level (points) " + ", ".join(f"{k} {100 * v:.2f}" for k, v in checks["max_stream_dev"].items()))
    say("\n==================== KWW/WKW; six parents equally weighted ====================")
    comparison_lines(S, res, "pair2", "short", "mid", [w for w, *_r in WINDOWS], say)
    if prm.get("pair1_saved_records"):
        say("\n==================== pair 1 (WFD/WDF), saved scheme M records, same estimators ====================")
        say(pair1_lines(low, res, stub))
    dest = recdir if stub else HERE
    (dest / "TABLES.txt").write_text("\n".join(out) + "\n")
    (dest / "RESULTS.json").write_text(json.dumps(res, indent=1) + "\n")
    if stub:
        diffs = [v for k, v in res.items() if k.endswith("|samp-ref")]
        means = [d["mean"] if isinstance(d, dict) else d[0] for d in diffs]
        require(all((not np.isfinite(x)) or abs(x) < 1e-9 for x in means), "stub check failed: a difference is not zero")
        return worst


def pair1_full(per_run, rid, wname):
    w = per_run[rid]["windows"]["main" if wname == "primary" else "main_shift300"]
    n, q = w["D"]["X>Y"], w["q"]["X>Y"]
    c = {k: round(v * n) for k, v in q.items()}
    require(sum(c.values()) == n, "pair-1 integer counts")
    m = c["SAME"] + c["CROSS"] + c["E3"] + c["E4"]
    b = c["FOCAL2"] + c["E3"] + c["E4"]
    o = dict(X2=(c["FOCAL2"] + m) / n, Y2=(c["PARTNER2"] + m) / n, B=b / n, M=m / n, R=(c["E3"] + c["E4"]) / b)
    o["XmY"] = o["X2"] - o["Y2"]
    return o


def pair1_lines(low, res, stub=False):
    """Same estimators on GEOMETRIC_REFERENCE_M_20261129/records (N = 250 per run-window, two streams). With stub=True the
    saved counts are replaced by all poses on the registered mask, so no pair-1 reference value is formed."""
    per_run = json.loads(PAIR1_PER_RUN.read_bytes())["runs"]
    lines, S = [], {}
    for p in sorted((PAIR1 / "records").glob("*.npz")):
        s = p.stem.split("__")
        z = np.load(p)
        meta, counts = z["meta"], z["counts"]
        if stub:
            counts = np.zeros_like(counts)
            counts[np.arange(len(meta)), :, meta[:, 4].astype(int)] = 400
        for w, wname in enumerate(("primary", "shift")):
            sel = meta[:, 0] == w
            obs, ref, info = summarize(meta[sel, 4], counts[sel], low)
            S[s[2], s[3].lower(), s[4] + s[5][1:], wname] = dict(full=pair1_full(per_run, p.stem, wname), samp=obs, ref=ref)
    comparison_lines(S, res, "pair1", "near", "far", ("primary", "shift"), lines.append)
    return "\n".join(lines)


# ----------------------------------------------------------------------------------------------- timing, smoke, selftest
def timing_unit(job):
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    run, w, rank, target = job
    G = Geometry(run["cfg"])
    P = load_pool(run["rid"])
    sel = np.flatnonzero(P["window"] == w)
    k = sel[ordered(run["rid"], w, P["t_ps"][sel], P["x"][sel], P["y"][sel])][rank]
    with XTCFile(str(run["xtc"]), "r") as dec:
        xyz, box = G.frame(dec, int(P["t_ps"][k]))
    g = G.pair(xyz.reshape(32, 73, 3), int(P["x"][k]), int(P["y"][k]), box)
    rng = np.random.default_rng([99, w, rank])
    t0 = time.perf_counter()
    _, _, proposals = mc(g["hx"], g["bx"], g["hy"], g["by"], G.rsum, g["sep"], rng, target, 131072, 4096)
    return time.perf_counter() - t0, proposals            # the mask counts are not returned


def timing():
    allr = runs()
    out = {}
    for target in (100, 400):
        todo = [(run, w, rank, target) for run in allr for w in (0, 1) for rank in (0, 1)]
        t0 = time.time()
        with Pool(12) as p:
            res = p.map(timing_unit, todo)
        secs = np.array([r[0] for r in res])
        props = np.array([r[1] for r in res])
        out[str(target)] = dict(record_streams=len(res), wall_seconds=round(time.time() - t0, 1),
                                seconds_per_record_stream=dict(mean=float(secs.mean()), median=float(np.median(secs)),
                                                               p90=float(np.quantile(secs, .9)), max=float(secs.max())),
                                proposals=dict(median=float(np.median(props)), p90=float(np.quantile(props, .9)),
                                               at_cap=int((props >= 131072).sum())))
        print(target, json.dumps(out[str(target)]))
    (HERE / "TIMING.json").write_text(json.dumps(dict(note="mask counts discarded; 12 worker processes on the local M3 Max",
                                                      workers=12, by_target=out, program_sha256=sha(__file__)), indent=1) + "\n")


def smoke():
    import tempfile
    require(json.loads((HERE / "POOL_CHECK.json").read_text())["status"] == "POOL_QUALIFIED", "pool not qualified")
    tmp = Path(tempfile.mkdtemp(prefix="smoke_", dir=HERE))
    try:
        prm = dict(records_per_run_window=3, target_contact_poses_per_stream=400, cap_proposals_per_stream=131072, block=4096,
                   seeds=[1, 2], chunk=2, workers=12, wall_hours_cap=0.5)
        done, secs = execute(prm, tmp, stub=True)
        victim = sorted(tmp.glob("*.npz"))[7]                      # resume: only the missing chunk is recomputed
        before = {k: v.copy() for k, v in np.load(victim).items()}
        victim.unlink()
        redone, _ = execute(prm, tmp, stub=True, skip_done=True)
        after = np.load(victim)
        require(redone == len(before["meta"]) and all(np.array_equal(before[k], after[k]) for k in before), "resume")
        worst = tables(None, recdir=tmp, stub=True)
        n_lines = len((tmp / "TABLES.txt").read_text().splitlines())
        print(f"SMOKE PASS: {done} records through full and the whole of tables (incl. pair-1 lines) with the stub; "
              f"reference equals observed (max diff {worst:.1e}); every difference is zero; {n_lines} table lines written; "
              f"resume recomputed only the deleted chunk, identically")
        (HERE / "SMOKE.json").write_text(json.dumps(dict(status="PASS", records=done, max_abs_difference=worst,
                                                         seconds=round(secs, 1), program_sha256=sha(__file__))) + "\n")
    finally:
        shutil.rmtree(tmp)


def selftest():
    # masks: slot order and bit convention (bit = 2*s_X + s_Y)
    bx = np.zeros((10, 3)); by = np.full((10, 3), 5.0)
    bx[5:] = [2.0, 0, 0]
    by[:5] = [2.3, 0, 0]                                    # Y site 0 touches X site 1 only
    require(int(masks(bx, by)) == 1 << (2 * 1 + 0), "bit for X site 1 / Y site 0")
    by[:5] = [1.0, 0, 0]                                    # Y site 0 between the two X sites: both within 0.6? no (1.0)
    require(int(masks(bx, by)) == 0, "no contact at 1.0 nm")
    bx[:5] = [0.5, 0, 0]; bx[5:] = [1.5, 0, 0]; by[:5] = [1.0, 0, 0]
    require(int(masks(bx, by)) == 5, "one Y ring touching both X rings is mask 5 (SDX)")
    # class bookkeeping
    require(sum(MASKSET[k].sum() for k in CLASS) == 15 and not any(MASKSET[k][0] for k in CLASS), "16 masks, six classes")
    require(MASKSET["B"].sum() == 7 and MASKSET["BJ"].sum() == 5 and MASKSET["M"].sum() == 7, "bridged / joint sets")
    # rotations are proper and isotropic
    rng = np.random.default_rng(3)
    R = rotations(rng, 20000)
    require(np.allclose(np.einsum("nij,nkj->nik", R, R), np.eye(3), atol=1e-9) and np.allclose(np.linalg.det(R), 1), "proper")
    v = np.einsum("nij,j->ni", R, [0.0, 0.0, 1.0])
    require(np.abs(v.mean(axis=0)).max() < 0.02 and np.abs(v.T @ v / len(v) - np.eye(3) / 3).max() < 0.02, "isotropic")
    # estimators: stub counts (all poses on the observed mask) reproduce the observed shares exactly
    rng = np.random.default_rng(5)
    m = rng.integers(1, 16, size=500)
    c = np.zeros((500, 2, 18), dtype=np.int64)
    c[np.arange(500), :, m] = 400
    obs, ref, info = summarize(m, c, 50)
    require(all(abs(obs[q] - ref[q]) < 1e-12 for q in QUANT) and info["low"] == 0, "stub estimator identity")
    require(abs(obs["XmY"] - (MASKSET["SDX"][m].mean() - MASKSET["SDY"][m].mean())) < 1e-12, "X2 - Y2 equals SDX - SDY")
    # low-support rule removes records from both sides
    c2 = c.copy(); c2[:10, 1, :16] = 0; c2[np.arange(10), 1, m[:10]] = 10
    obs2, ref2, info2 = summarize(m, c2, 50)
    require(info2["low"] == 10 and abs(obs2["X2"] - MASKSET["X2"][m[10:]].mean()) < 1e-12, "low support")
    # identity order does not depend on masks
    t = np.arange(10_000, 20_000, 100); x = np.zeros(len(t), int); y = np.full(len(t), 24)
    require(np.array_equal(ordered("r", 0, t, x, y), ordered("r", 0, t.copy(), x.copy(), y.copy())), "deterministic order")
    print("SELFTEST PASS")


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else ""
    if cmd == "selftest":
        selftest()
    elif cmd == "pool":
        pool()
    elif cmd == "timing":
        timing()
    elif cmd == "smoke":
        smoke()
    elif cmd == "full":
        full(sys.argv[2])
    elif cmd == "resume":
        full(sys.argv[2], resume=True)
    elif cmd == "tables":
        tables(sys.argv[2])
    else:
        raise SystemExit(__doc__)
