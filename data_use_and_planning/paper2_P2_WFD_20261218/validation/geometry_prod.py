"""Offline P2a production geometry only. Run with python3 -B.

    geometry_prod.py --self-test
    geometry_prod.py --arm s1_k5_N [--root DIR] [--out DIR]
    geometry_prod.py --summary [--root DIR] [--out DIR]

DIR for --root contains westc and weste. No remote, graph, outcome or water reads.
"""
import argparse
import ast
import datetime
import hashlib
import json
import os
from pathlib import Path
import struct
import sys

sys.dont_write_bytecode = True
for key in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS",
            "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"

HERE = Path(__file__).resolve().parent
P = HERE.parent
RUN = "2026.12.19_WFD_WFD-B-261219-001"
ROOT = P / "raw" / "experiments" / RUN
PINS = {
    "PROTOCOL.md": "1d07c7d08ebf99719b3ee3f1837af3c098ef5a9971887818318c86f010015977",
    "TRR_ADDENDUM.md": "d834561e58b95efb5dfad85c1385d4d6700f5ef29ef59ed19cfac068062ecf75",
    "P2A_AUX_PREREAD.md": "df5a7ca41ba3bb7255b0d82dc92131ed46fd0503ba49bbe6e56908cf506ceb79",
    "trr/manifest.json": "c57fa1178dc364cf2bc2b9c1f00f097b970fadd3b62eabbceda1a4af4c8a97e8",
    "pilot_run.py": "97b2eeae69673735ebf2d9efc3f782360a639d1cd37f4bfeb41650d769c3c960",
    "qc/geometry.py": "5c15fcc4fefb636903e96afa9b8bae639a2d6bf9afea4c7c08637a9ac74857a4",
    "qc/independent.py": "ab48e957df509f5bfc8cf0e6778d16112a391ca3d6124971c2c28ba15f5dc7fb",
}


def need(ok, why):
    if not ok:
        raise ValueError(why)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


for name, signature in PINS.items():
    need(digest(P/name) == signature, f"changed source: {name}")
sys.path.insert(0, str(P/"qc"))
import geometry as primary
import independent as replay
from geometry import np, XTCFile

SCHEMA = "P2a-production-geometry-v1"
SCRIPT_SHA = digest(Path(__file__))
ARMS = {f"s{i}_k{k}_{b}": (i,k,b) for i in range(1,7) for k in (5,25) for b in "NF"}
META = json.loads((P/"trr/manifest.json").read_text())
HOSTS, = [ast.literal_eval(n.value) for n in ast.parse((P/"pilot_run.py").read_text()).body
          if isinstance(n,ast.Assign) and isinstance(n.targets[0],ast.Name) and n.targets[0].id=="hosts"]
BANDS = {"N": (.75,.85), "F": (.90,1.)}
TIMES = tuple(range(50500, 350000, 1000))
WATER = TIMES[::10]
need(set(ARMS) == set(META) and len(TIMES) == 300 and len(WATER) == 30, "matrix/grid")
for arm, (_,k,b) in ARMS.items():
    need(META[arm]["k"] == k and META[arm]["r0"] == primary.R0_NM[b], arm)


def now():
    return datetime.datetime.now(datetime.timezone.utc).isoformat()


def directory(root, arm):
    return root / ("westc" if ARMS[arm][0] % 2 else "weste") / "trr" / arm


def check_state(arm, st):
    who = 0 if ARMS[arm][0] % 2 else 1
    need(st["state"] == "endpoint" and st["name"] == arm and st["host"] == HOSTS[who]
         and st["steps"] == 17500000 and st["md_end"] == [17500000,350000.,1,META[arm]["n"]]
         and len(st["log"]) == 8 and all(item["rc"] == 0 for item in st["log"]),
         f"{arm} endpoint identity or stage failure")
    need(len(st["xtc_sha"]) == 64 and len(st["md_tpr"]) == 64, f"{arm} missing hashes")


def grid(path, expected_sha, count, times):
    """Authenticate all headers and payload bytes; decode only fixed observation times."""
    sha = hashlib.sha256()
    offsets = {}
    targets = set(times)
    with path.open("rb", buffering=1024*1024) as f:
        for i in range(count):
            pos = f.tell()
            raw = f.read(92)
            need(len(raw) == 92, f"short XTC: {i}")
            magic, n, step, ps = struct.unpack_from(">iiif", raw)
            n2, precision = struct.unpack_from(">if", raw, 52)
            size, = struct.unpack_from(">i", raw, 88)
            box = np.frombuffer(raw, dtype=">f4", count=9, offset=16).reshape(3,3)
            primary.box_lengths(box)
            need((magic,n,step,ps,n2,precision) == (1995,7200,1000*i,20*i,7200,1000.)
                 and 0 < size <= 2**20, f"bad XTC frame {i}")
            if ps in targets:
                offsets[int(ps)] = pos
            padded = (size+3)//4*4
            payload = f.read(padded)
            need(len(payload) == padded, f"short payload {i}")
            sha.update(raw)
            sha.update(payload)
        need(not f.read(1) and tuple(offsets) == tuple(times), "EOF or observation grid")
    need(sha.hexdigest() == expected_sha, "XTC hash mismatch")
    return offsets


def decode(path, offsets):
    values = np.empty((6,len(offsets),600))
    for_check = np.empty((len(offsets),3))
    with XTCFile(str(path), "r") as xtc:
        for i, (ps, pos) in enumerate(offsets.items()):
            xtc._bytes_seek(pos)
            f = xtc.read()
            need(f.time == ps and f.step == ps*50 and f.prec == 1000 and
                 f.x.shape == (7200,3) and np.isfinite(f.x).all(), f"decoded frame at {ps} ps")
            b = primary.box_lengths(f.box)
            for_check[i] = b
            per = f.x.astype(float).reshape(600,12,3)
            d, phi = primary.geometry(per, b)
            d4, d5, angle, error = replay.measure(per, b)
            values[:,i] = d, phi, d4, d5, angle, error
    need(np.isfinite(values).all(), "nonfinite geometry")
    residual = dict(d_nm=float(np.max(abs(values[0]-values[3]))),
                    phi_deg=float(np.max(abs(values[1]-values[4]))))
    need(max(residual.values()) <= 1.e-10, "P1 W5/phi disagreement")
    return values, dict(max_abs_p1_difference=residual,
                        box_min_nm=for_check.min(axis=0).tolist(),
                        box_max_nm=for_check.max(axis=0).tolist())


def stats(values, band):
    d, phi, d4, d5, angle, error = values
    limits, r0 = BANDS[band], primary.R0_NM[band]
    result = primary.summarize(d, phi, limits, r0)
    independent = replay.summarize(d5, angle, limits, r0)
    diag = dict(mismatch=[], max_abs_report_residual=0.)
    replay.check(result, independent, "P1", diag)
    need(not diag["mismatch"], f"independent summary: {diag}")
    # W4 is the XTC reconstruction of the restrained pair. Only the P1 W5
    # estimator is used for decisions, as in the pilot. W4 rounding is descriptive.
    result["independent"] = dict(max_abs_summary_difference=diag["max_abs_report_residual"],
                                 w4_reconstructed=replay.summarize(d4, angle, limits, r0),
                                 compression=replay.discrepancy(d4,d5,error))
    return result


def arm_result(root, arm):
    begun = now()
    base = directory(root, arm)
    state, xtc = base/"state.json", base/"md.xtc"
    raw = state.read_bytes()
    st = json.loads(raw)
    check_state(arm, st)
    stamp = primary.identity(xtc)
    offsets = grid(xtc, st["xtc_sha"], 17501, TIMES)
    values, verification = decode(xtc, offsets)
    need(primary.identity(xtc) == stamp and state.read_bytes() == raw, "input changed")
    band = ARMS[arm][-1]
    main = stats(values, band)
    water = stats(values[:,::10], band)
    individual = {str(ps): primary.summarize(values[0,h:h+1], values[1,h:h+1],
                                             BANDS[band], primary.R0_NM[band])
                  for h,ps in enumerate(TIMES) if ps in WATER}
    return dict(schema=SCHEMA, run=RUN, arm=arm, script_sha256=SCRIPT_SHA,
                geometry_read_begin_utc=begun, geometry_read_end_utc=now(),
                source=dict(relative_dir=str(base.relative_to(root)), xtc_sha256=st["xtc_sha"],
                            bytes=stamp[2], md_tpr_sha256_from_state=st["md_tpr"],
                            state_sha256=hashlib.sha256(raw).hexdigest(),
                            nframes=17501, natoms=7200, decoded_ps=TIMES),
                verification=verification, primary300=main, water30=water,
                water_by_ps=individual)


def contrast(rows):
    same, between = {}, {}
    for i in range(1,7):
        for b in ("N","F"):
            low, high = (rows[f"s{i}_k{k}_{b}"] for k in (5,25))
            c = primary.compare(low, high)
            c["d_mean_k5_minus_k25_nm"] = -c["d_mean_k25_minus_k5_nm"]
            same[f"s{i}_{b}"] = c
        for k in (5,25):
            key = f"s{i}_k{k}"
            between[key] = rows[key+"_F"]["d_mean_nm"] - rows[key+"_N"]["d_mean_nm"]
    return dict(k25_vs_k5=same, d_mean_F_minus_N_nm=between)


def gates(rows, matched):
    failed = []
    for name, x in rows.items():
        h = x["harmonic"]
        for flag, passed in (("band", x["target_fraction"] >= .90),
                             ("tail", h["abs_offset_gt_0p10_nm_fraction"] <= .001),
                             ("bias_mean", h["energy_mean_kj_mol"] <= 3),
                             ("bias_p99", h["energy_p99_kj_mol"] <= 15)):
            if not passed:
                failed.append(name+" "+flag)
    for key, c in matched["k25_vs_k5"].items():
        for flag, passed in (("matched_d", abs(c["d_mean_k25_minus_k5_nm"]) <= .012),
                             ("overlap", c["d_hist_intersection"] >= .75),
                             ("phi", c["phi_tv"] >= .10)):
            if not passed:
                failed.append(key+" "+flag)
    for key, gap in matched["d_mean_F_minus_N_nm"].items():
        if gap < .12:
            failed.append(key+" separation")
    return failed


def verify_row(r, n):
    need(r["frames"] == n and r["n_peptide_frames"] == n*600, "denominator")
    for field, size in (("d_counts",300),("phi_counts",24)):
        counts = r[field]
        need(len(counts) == size and all(type(v) is int and v>=0 for v in counts)
             and sum(counts) == n*600, field)
    need(0 < r["d_mean_nm"] < 3 and 0 <= r["target_fraction"] <= 1 and
         0 <= r["phi_within_30deg_fraction"] <= 1, "invalid arm metrics")


def summary(root, out):
    records, sources = {}, {}
    for arm in ARMS:
        path = out / (arm+".json")
        raw = path.read_bytes()
        rec = json.loads(raw)
        need(rec["schema"] == SCHEMA and rec["arm"] == arm and rec["run"] == RUN
             and rec["script_sha256"] == SCRIPT_SHA, f"stale/mixed report {arm}")
        loc, source = directory(root, arm), rec["source"]
        state_bytes = (loc/"state.json").read_bytes()
        state = json.loads(state_bytes)
        check_state(arm, state)
        need(source["relative_dir"] == str(loc.relative_to(root)) and
             source["state_sha256"] == hashlib.sha256(state_bytes).hexdigest() and
             source["xtc_sha256"] == state["xtc_sha"] and
             source["md_tpr_sha256_from_state"] == state["md_tpr"] and
             source["bytes"] == (loc/"md.xtc").stat().st_size and
             source["nframes"] == 17501 and source["natoms"] == 7200 and
             source["decoded_ps"] == list(TIMES), f"{arm}: input binding")
        need(max(rec["verification"]["max_abs_p1_difference"].values()) <= 1.e-10,
             f"P1 disagreement {arm}")
        for key, n in (("primary300",300),("water30",30)):
            verify_row(rec[key], n)
            need(rec[key]["independent"]["max_abs_summary_difference"] <= 1.e-10
                 and rec[key]["harmonic"]["r0_nm"] == META[arm]["r0"], arm)
        need(set(rec["water_by_ps"]) == set(map(str,WATER)), "water snapshot grid")
        for x in rec["water_by_ps"].values():
            verify_row(x, 1)
        for field in ("d_counts","phi_counts"):
            need(np.array_equal(np.sum([v[field] for v in rec["water_by_ps"].values()],axis=0),
                                rec["water30"][field]), "water aggregate counts")
        records[arm] = rec
        sources[arm] = dict(report_sha256=hashlib.sha256(raw).hexdigest(),
                            read_begin_utc=rec["geometry_read_begin_utc"],
                            state_sha256=source["state_sha256"], xtc_sha256=state["xtc_sha"])
    need(len({v["xtc_sha256"] for v in sources.values()}) == 24, "duplicate trajectories")
    main = {a:r["primary300"] for a,r in records.items()}
    water = {a:r["water30"] for a,r in records.items()}
    paired = contrast(main)
    failures = gates(main, paired)
    return dict(schema=SCHEMA, run=RUN, sources=sources, pins=PINS, script_sha256=SCRIPT_SHA,
                generated_utc=now(), geometry_pass=not failures, failures=failures,
                scope="geometry only; nominal operations only if failed; no technical or scientific release",
                definition=dict(d="P1 W5-to-F3; W4-to-F3 cross-check descriptive only",
                                bins_nm=primary.D_EDGES.tolist(), bins_deg=primary.PHI_EDGES.tolist(),
                                closed_bands_nm=BANDS, d_quantile_probs=primary.QS,
                                phi="SC1-BB-BB-SC1; -167.7 +/-30 degrees; +180 wrapped to -180",
                                bias="per peptide-frame, 0.5 * 8000 * (d-r0)^2, kJ/mol",
                                gate="P2A_AUX_PREREAD section 3.1, 300 frames only",
                                water="same XTC geometry at 30 water sampling times; not gated; no TRR read"),
                primary300=dict(arms=main, **paired),
                water30=dict(arms=water, **contrast(water)),
                water_by_ps={str(t):contrast({a:r["water_by_ps"][str(t)] for a,r in records.items()})
                             for t in WATER})


def write(path, payload):
    raw = json.dumps(payload, ensure_ascii=False, allow_nan=False, indent=1)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("x") as f:
        f.write(raw+"\n")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    action = p.add_mutually_exclusive_group(required=True)
    action.add_argument("--arm", choices=ARMS)
    action.add_argument("--summary", action="store_true")
    action.add_argument("--self-test", action="store_true")
    p.add_argument("--root", type=Path, default=ROOT)
    p.add_argument("--out", type=Path, default=HERE/"geometry")
    args = p.parse_args()
    if args.self_test:
        self_test()
        return
    path = args.out/((args.arm or "summary")+".json")
    if path.exists():
        p.error(f"report exists: {path}")
    report = summary(args.root,args.out) if args.summary else arm_result(args.root,args.arm)
    write(path,report)
    print(path)
    if args.summary:
        print("geometry_pass",report["geometry_pass"],"failures",report["failures"])
        if not report["geometry_pass"]:
            raise SystemExit(2)


def self_test():
    import tempfile

    def rejects(fn, *args):
        try:
            fn(*args)
        except ValueError:
            return
        raise AssertionError("expected rejection")

    need(WATER == tuple(range(50500,340501,10000)) and TIMES[-1]==349500, "grid")
    need("westc" in directory(Path("."),"s3_k5_F").parts and
         "weste" in directory(Path("."),"s6_k25_N").parts, "routing")
    arm = "s1_k5_N"
    st = dict(state="endpoint",name=arm,host=HOSTS[0],steps=17500000,
              md_end=[17500000,350000,1,META[arm]["n"]], log=[dict(rc=0)]*8,
              xtc_sha="0"*64,md_tpr="1"*64)
    check_state(arm, st)
    rejects(check_state, arm, dict(st,host=HOSTS[1]))
    rejects(check_state, arm, dict(st,state="stop"))

    with tempfile.TemporaryDirectory(dir=HERE) as temp:
        path = Path(temp)/"synthetic.xtc"
        xyz = np.zeros((600,12,3))
        xyz[:,1:6,1] = .3
        box = np.array([12.,13.,14.])
        with XTCFile(str(path),"w") as tr:
            for i in range(4):
                xyz[:,6:10,0] = .8 + i*.01
                xyz[:,7:10,2] = .3 * (-1)**i
                wrapped = (xyz + [11.7,12.9,13.8]) % box
                tr.write(wrapped.reshape(7200,3).astype("f"),np.diag(box).astype("f"),i*1000,i*20.,1000.)
        targets = (0,40,60)
        offsets = grid(path,digest(path),4,targets)
        rejects(grid,path,"f"*64,4,targets)
        rejects(grid,path,digest(path),3,targets)
        v, info = decode(path,offsets)
        for j,i in enumerate((0,2,3)):
            np.testing.assert_allclose(v[0,j],np.sqrt((.8+i*.01)**2+.18),atol=2e-6)
            np.testing.assert_allclose(v[1,j],90*(-1)**i,atol=.001)
        verify_row(stats(v,"F"),3)

    rows = {}
    for k in (5,25):
        for band in "NF":
            d = np.broadcast_to([primary.R0_NM[band]+.001],(300,600))
            phi = np.broadcast_to([0. if k==5 else -167.7],(300,600))
            values = np.stack((d,phi,d+.0002,d,phi,np.full_like(d,.00025)))
            row = stats(values,band)
            verify_row(row,300)
            verify_row(stats(values[:,::10],band),30)
            for i in range(1,7):
                rows[f"s{i}_k{k}_{band}"] = row
    pairs = contrast(rows)
    need(len(rows) == 24 and len(pairs["k25_vs_k5"]) == 12 and
         len(pairs["d_mean_F_minus_N_nm"]) == 12 and not gates(rows,pairs), "passing matrix")
    # Check inclusivity at all eight thresholds, then fail each independently.
    rows[arm] = dict(rows[arm],target_fraction=.90,harmonic=dict(
        abs_offset_gt_0p10_nm_fraction=.001,energy_mean_kj_mol=3,energy_p99_kj_mol=15))
    pair = pairs["k25_vs_k5"]["s1_N"]
    pair.update(d_mean_k25_minus_k5_nm=-.012,d_hist_intersection=.75,phi_tv=.10)
    pairs["d_mean_F_minus_N_nm"]["s1_k5"] = .12
    need(not gates(rows,pairs), "inclusive gates")
    rows[arm].update(target_fraction=.89,harmonic=dict(
        abs_offset_gt_0p10_nm_fraction=.002,energy_mean_kj_mol=3.1,energy_p99_kj_mol=15.1))
    pair.update(d_mean_k25_minus_k5_nm=-.013,d_hist_intersection=.74,phi_tv=.09)
    pairs["d_mean_F_minus_N_nm"]["s1_k5"] = .119
    need(len(gates(rows,pairs)) == 8, "gate failures")
    print("PASS synthetic only: XTC/HASH/PBC, host/state, P1 replay, 300+30 grids, 24-arm gates")


if __name__ == "__main__":
    main()
