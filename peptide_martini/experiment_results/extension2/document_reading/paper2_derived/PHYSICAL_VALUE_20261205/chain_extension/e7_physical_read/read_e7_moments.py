"""Authorized single-pass E7 scalar geometry read. No access to trajectories or nodes."""
import hashlib
import io
import json
import os
import resource
import signal
import stat
import sys
from datetime import datetime, timezone
from pathlib import Path
from time import monotonic, process_time
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

OUT = Path(__file__).resolve().parent
PV = OUT.parents[1]
BASE = PV.parent
E = BASE / "M2_PENTA_SPRING0_E7_20261024"
N = BASE / "NODE_SOURCE_REVALIDATION_20261124"
DEST = OUT / "E7_MOMENTS.json"
MARK = OUT / "READ_STARTED.json"
AUTH = "c03819fe62ac41ef9c9baebe03f82dd6d1ec3179b3240a8e73f699309b81a9eb"
READER = "5ff7670c4e76ea2ec6c071206b22949e6a394dd96fb515f2ccf814a9efd17d93"
PINS = {
    OUT / "READ_AUTHORIZATION.md": AUTH,
    PV / "PHYSICAL_ANALYSIS_PLAN.md": "64c762e9005307bd55446e2864e69b437114003fe755c0f8df65da9ad8a47178",
    OUT.parent / "penta_evidence.md": "18ec5d1f343a9c531991be544f2706e8925bd22ac2e225812b64cebdb2776fff",
    E / "read_e7.py": READER,
    E / "ACCEPTANCE_20261025/ROOT_ACCEPTANCE.json": "9d5c4612a56e060238871c91ebf57b8d7b8b927fb4f1ac49f64310d5c0530021",
    N / "ROOT_ACCEPTANCE.json": "f60622d74abba2bcb83abbd69c9e4a5dca52a87a41927e060f3420626a73c794",
    N / "ARRAY_RECOVERY.json": "2e570f76950e95b211a1e49f2db2a3d7403c556ed7ab664693f4450ed255718f",
    N / "ARRAY_RECOVERY_RECHECK.json": "b1587dcd0ce7cb0e69cd3e474d421ed5e1bce12f95ae4a3584280fd8dd53d925",
}
W = {"primary": (50, 350), "companion": (0, 300)}
SEQS = ("SKWWS", "SWKWS")
ARMS = ("A", "SPRING0")
METRICS = ("B_mean_nm", "d_mean_nm", "B2_nm2", "d2_nm2", "Q_nm2")
EPS = 5e-12
def need(x, why):
    if not x:
        raise ValueError(why)
def sha(x):
    return hashlib.sha256(x).hexdigest()
def utc():
    return datetime.now(timezone.utc).isoformat()
def put(p, data):
    with p.open("x", encoding="utf-8") as f:
        json.dump(data, f, ensure_ascii=False, indent=2, allow_nan=False)
        f.write("\n")
def pin(p, expected):
    raw=p.read_bytes()
    need(sha(raw)==expected, f"SHA mismatch: {p}")
    return raw
def means(x):
    b, d = x[...,0], x[...,1]
    b2, d2 = np.square(b, dtype=np.float64), np.square(d, dtype=np.float64)
    v = {k: float(z.mean(dtype=np.float64)) for k,z in zip(METRICS,(b,d,b2,d2,d2-b2))}
    need(abs(v["Q_nm2"]-(v["d2_nm2"]-v["B2_nm2"]))<EPS, "closure")
    return v
def check_grid(t,x):
    need(np.array_equal(t, np.arange(500,350000,1000)), "time grid")
    need(x.shape==(350,600,2) and x.dtype.kind=="f" and np.isfinite(x).all() and np.all(x>=0), "B,d shape or values")
def manifests():
    pinned = {p:pin(p,h) for p,h in PINS.items()}
    er=json.loads(pinned[E/"ACCEPTANCE_20261025/ROOT_ACCEPTANCE.json"])
    nr=json.loads(pinned[N/"ROOT_ACCEPTANCE.json"])
    need(er["status"]=="ROOT_ACCEPTED_FIXED_HORIZON_SCIENTIFIC_READOUT" and nr["status"]=="ACCEPTED_DECLARED_SOURCE_INTEGRITY_AND_DERIVED_RECOVERY", "root status")
    for name in ("ARRAY_RECOVERY.json","ARRAY_RECOVERY_RECHECK.json"):
        need(nr["source_sha256"][name]==PINS[N/name], "recovery root linkage")
    ev = json.loads(pin(E/"COLLECTED/RESULTS.json",er["source_sha256"]["../COLLECTED/RESULTS.json"]))
    expect = {f"{s}_r{i}_{a}" for s in SEQS for i in (1,2,3) for a in ARMS}
    rs={r["run_id"]:r for r in ev["runs"]}
    need(len(ev["runs"])==12 and set(rs)==expect,"run identities")
    recovered = [r for r in json.loads(pinned[N/"ARRAY_RECOVERY.json"])["recovered"] if Path(r["path"]).parent.parent==N/"recovered_arrays/SPRING0_12"]
    archive = {Path(r["path"]).parent.name:r for r in recovered}
    need(len(recovered)==12 and set(archive)==expect,"recovery identities")
    info={}
    for rid,r in sorted(rs.items()):
        s,i,a=rid.split("_")
        need((r["sequence"],r["arm"],r["common_id"])==(s,a,f"{s}_{i}") and r["technical"] is True and r["science"] is True, rid+" accepted status")
        sci=E/"COLLECTED/remote/runs"/rid/"SCIENCE"
        rc=json.loads((sci/"READ_COMPLETE.json").read_bytes()); g=r["geometry"]; ident=rc["source_identity"]
        need(rc["status"]=="COMPLETE" and rc["selected_frames"]==350 and ident==r["basic_site"]["source_identity"],rid+" completion")
        need(tuple(ident[k] for k in ("run_id","sequence","arm","N","expected_ns","reader_sha256"))==(rid,s,a,600,350,READER),rid+" source identity")
        gfile="SMALL_RESULTS/GEOMETRY.json"
        need(json.loads(pin(sci/gfile,rc["output_sha256"][gfile]))==g, rid+" geometry")
        ar=archive[rid]; p=N/"recovered_arrays/SPRING0_12"/rid/"BACKBONE_DISTANCE.npz"
        need(ar["sha256"]==g["distribution_sha256"] and Path(ar["path"])==p and g["distribution_path"]==p.name,rid+" dual pin")
        need(stat.S_ISREG(p.lstat().st_mode) and p.stat().st_size==ar["bytes"],rid+" file or size")
        info[rid]=(p,ar,g)
    return info
def run():
    start,cpu=monotonic(),process_time()
    info=manifests()
    need(not DEST.exists(), "existing release")
    with MARK.open("x",encoding="utf-8") as f:
        json.dump({"utc":utc(),"authorization_sha256":AUTH,"reader_sha256":sha(Path(__file__).read_bytes())},f)
    try:
        rows={}
        for rid,(path,ar,g) in info.items():
            raw=pin(path,ar["sha256"])
            with np.load(io.BytesIO(raw),allow_pickle=False) as f:
                need(len(f.files)==3 and set(f.files)=={"B_d_nm","theta_BBB_degrees","times_ps"},rid+" archive schema")
                x,t=f["B_d_nm"],f["times_ps"]
                check_grid(t,x)
                m={}
                for name,(lo,hi) in W.items():
                    v=means(x[lo:hi])
                    h=g["windows"][name]; errors={k:abs(v[k]-h[k]) for k in METRICS[:2]}
                    need(h["n_peptide_frames"]==180000 and max(errors.values())<EPS,rid+":"+name+" reference means")
                    m[name]={"arm_means":v,"prior_abs_error_nm":errors}
                rows[rid]={"source_sha256":ar["sha256"],"bytes":ar["bytes"],"array_dtype":x.dtype.str,"windows":m}
        pairs={};summary={}
        for s in SEQS:
            pairs[s]={};summary[s]={}
            for name in W:
                dif=[]
                for i in (1,2,3):
                    p=f"{s}_r{i}"; a,z=(rows[f"{p}_{arm}"]["windows"][name]["arm_means"] for arm in ARMS)
                    diff={k:z[k]-a[k] for k in METRICS}
                    resid=diff["d2_nm2"]-diff["B2_nm2"]-diff["Q_nm2"]
                    need(abs(resid)<2*EPS, p+" diff closure")
                    dif.append(diff)
                    pairs[s].setdefault(name,{})[p]={"SPRING0_minus_A":diff,"closure_error_nm2":resid}
                summary[s][name]={k:{"mean":sum(d[k] for d in dif)/3,"min":min(d[k] for d in dif),"max":max(d[k] for d in dif),"positive":sum(d[k]>0 for d in dif),"negative":sum(d[k]<0 for d in dif)} for k in METRICS}
        out={"schema":"e7-paired-scalar-moments/v1","scope":"descriptive; 3 common parents per sequence; no inferential replication across windows/peptides/frames",
             "utc":utc(),"read_authorization_sha256":AUTH,"source_pins":{str(p.relative_to(BASE)):h for p,h in PINS.items()},
             "executor_sha256":sha(Path(__file__).read_bytes()),"windows_frame_half_open":W,"window_n_peptide_frames":180000,
             "tolerance":EPS,"runs":rows,"paired_effects":pairs,"summary":summary,"elapsed_s":monotonic()-start,"cpu_s":process_time()-cpu}
        need(len(json.dumps(out).encode())<64*1024**2, "output budget")
        put(DEST,out)
        print("saved",DEST,sha(DEST.read_bytes()))
    except Exception as exc:
        put(OUT/"READ_DIAGNOSTIC.json",{"utc":utc(),"error":str(exc),"status":"STOP_NO_RETRY"})
        raise
def self_test():
    x=np.array([[[1.,2.],[3.,1.]]]); v=means(x)
    need(v["B2_nm2"]==5 and v["d2_nm2"]==2.5 and v["Q_nm2"]==-2.5, "mean of squares arithmetic")
    for t,z in [(np.arange(350),np.zeros((350,600,2))), (np.arange(500,350000,1000),x)]:
        try: check_grid(t,z)
        except ValueError: pass
        else: raise ValueError("false accept")
    print("Synthetic arithmetic, bad clock and bad shape: PASS")
if __name__=="__main__":
    if sys.argv[1:]==["--self-test"]: self_test()
    elif sys.argv[1:]==["--verify-manifests"]:
        print(len(manifests()),"run manifests verified; no NPZ data read")
    elif sys.argv[1:]==["--read",AUTH]:
        resource.setrlimit(resource.RLIMIT_CPU,(1200,1200))
        signal.alarm(2400)
        run()
    else: raise SystemExit("supply --self-test, --verify-manifests, or --read <independent SHA>")
