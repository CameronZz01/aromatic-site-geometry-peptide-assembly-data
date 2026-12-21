"""Offline P2a technical receipt only, no mdrun or scientific readout.

python3 -B validation/thermo_prod.py --self-test
python3 -B validation/thermo_prod.py s1_k5_N
python3 -B validation/thermo_prod.py --all
python3 -B validation/thermo_prod.py --summary

--raw-root is the experiment directory containing westc/ and weste/.
Individual and summary reports are created exclusively. Never replaces an earlier
report or writes to an input tree. Missing inputs block assessment, not a quality FAIL.
"""
import argparse
import datetime as dt
import hashlib
import json
import math
import os
from pathlib import Path
import re
import statistics
import subprocess
import sys
import tempfile

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
P2 = HERE.parent
sys.path.insert(0, str(P2/"verify_input"))
import audit
import production_check as checked

EXP = "2026.12.19_WFD_WFD-B-261219-001"
RAW = P2/"raw"/"experiments"/EXP
OUTPUT = HERE/"thermo"
GMX = Path("/opt/homebrew/bin/gmx")
GRID = P2/"verify_trajectory/verify.py"
PACK = P2/"trr"
ARMS = tuple(f"s{s}_k{k}_{b}" for s in range(1,7) for k in (5,25) for b in "NF")
NODES = ("westc","weste")
GPU = ("GPU-d78bafae-3bbf-d7de-12ab-7263a6d1358e","GPU-3d0d8a4a-ad55-bd9d-528a-6c3e7b1b99f0")
PINS = {
    "trr/manifest.json": "c57fa1178dc364cf2bc2b9c1f00f097b970fadd3b62eabbceda1a4af4c8a97e8",
    "PROTOCOL.md": "1d07c7d08ebf99719b3ee3f1837af3c098ef5a9971887818318c86f010015977",
    "TRR_ADDENDUM.md": "d834561e58b95efb5dfad85c1385d4d6700f5ef29ef59ed19cfac068062ecf75",
    "verify_input/audit.py": "4b1b2e9e22773cec9f59017f8cad5a1af78a304d79386a6f8b919302ae254c9c",
    "verify_input/production_check.py": "e1f1277cdeddbfac5c925b1ac76460fe18cff0c4a961b8f097756f950a29d033",
    "verify_trajectory/verify.py": "02e0a8ad59d37361d1947b37dba644d512d79bd004bb2e4a29c80357d45cf5ff",
}
STEPS = dict(em=30000,nvt=50000,npt=50000,md=17500000)
PS = dict(nvt=500,npt=1000,md=350000)
FILES = ["state.json","checked.json","md.edr","md.xtc","md.trr"] + [
    phase+ext for phase in STEPS for ext in (".tpr",".gro",".log","_run.txt","_compile.txt")
] + [phase+".cpt" for phase in PS]
ENV = dict(os.environ, OMP_NUM_THREADS="1", LC_ALL="C", GMX_MAXBACKUP="-1",
           PATH=str(GMX.parent)+os.pathsep+os.environ.get("PATH",""))


class Hold(ValueError):
    pass


def need(ok, msg, cls=ValueError):
    if not ok:
        raise cls(str(msg))


def sha(p):
    h = hashlib.sha256()
    with p.open("rb") as f:
        for chunk in iter(lambda:f.read(1048576), b""):
            h.update(chunk)
    return h.hexdigest()


def json_read(p):
    def unique(pairs):
        out = dict(pairs)
        need(len(out)==len(pairs), f"duplicate JSON keys: {p}")
        return out
    return json.loads(p.read_text(), object_pairs_hook=unique)


def call(tmp, argv, data=None, timeout=90):
    result = subprocess.run(argv, cwd=tmp, input=data, capture_output=True, text=True,
                            env=ENV, timeout=timeout)
    need(result.returncode == 0, f"{argv[:3]}: {result.stderr[-700:]}")
    return result.stdout


def folder(root, arm):
    return root/NODES[(int(arm[1])-1)%2]/"trr"/arm


def inventory(root):
    missing = [x for x in FILES if not (root/x).is_file()]
    need(not missing, "missing archive members: "+", ".join(missing))
    result = {}
    for name in FILES:
        f = root/name
        st = f.stat()
        need(not f.is_symlink() and st.st_size>0, f"link or empty {f}")
        result[name] = (st.st_dev, st.st_ino, st.st_size, st.st_mtime_ns)
    return result


def cpt_check(text, stage, n):
    values = []
    for key in ["step","t","simulation part #","#atoms"]:
        value = re.search(r"(?m)^"+re.escape(key)+r"\s*=\s*(\S+)", text[:4000])
        need(value, stage+" CPT field "+key)
        values.append(float(value[1]))
    need(values == [STEPS[stage], PS[stage], 1, n], stage+" CPT endpoint")
    return dict(step=int(values[0]), time_ps=values[1], part=1, atoms=n)


def gro_check(path, n):
    with path.open() as f:
        f.readline()
        need(int(f.readline()) == n, path.name+" atom count")
        for i in range(n):
            line = f.readline()
            need(int(line[15:20])==i+1 and len(line.rstrip("\n"))>=44, path.name+" GRO index")
            values = [float(line[j:j+8]) for j in range(20,len(line.rstrip()),8)]
            need(len(values) in (3,6) and all(map(math.isfinite, values)), path.name+" coordinates",Hold)
        box = list(map(float,f.readline().split()))
        need(len(box)==3 and all(math.isfinite(x) and x>10 for x in box) and not f.read().strip(),
             path.name+" box or trailing records")
        return box


def reference(tmp, arm, stage):
    src = PACK/arm
    mdp = "production.mdp" if stage=="md" else stage+".mdp"
    ref = tmp/(stage+".tpr")
    cmd = [GMX,"grompp","-f",src/mdp,"-c",src/"system.gro","-p",src/"topol.top",
           "-n",src/"index.ndx","-o",ref,"-po",tmp/(stage+".mdp")]
    if stage in ("nvt","npt"):
        cmd.extend(["-r",src/"system.gro"])
    call(tmp, cmd)
    return call(tmp, [GMX, "dump","-s",ref])


def tpr_check(stage, text, baseline, entry):
    # Compare the actual TPR to a local compile constrained to frozen inputs.
    # Starting coordinates differ after EM. Dynamic Verlet buffer and auto-generated
    # EM random seed are not treated as identity fields.
    n = entry["n"]
    def field(doc, key):
        return re.search(r"(?m)^\s*"+re.escape(key)+r"\s*=\s*(\S+)",doc)[1]
    fields = ("integrator tinit init-step nsteps simulation-part nstlog nstenergy nstxout "
              "nstvout nstfout nstxout-compressed pbc cutoff-scheme nstlist coulombtype "
              "rcoulomb epsilon-r epsilon-rf vdw-type vdw-modifier rvdw lincs-order lincs-iter "
              "pull natoms").split()
    if stage=="em":
        fields += ["emtol","emstep"]
    else:
        fields += ("dt continuation ld-seed refcoord-scaling compressed-x-precision tcoupl pcoupl "
                   "constraint-algorithm").split()
        if stage in ("md","npt"):
            fields += ["pcoupltype","tau-p"]
        labels = ["ref-t:", "tau-t:"]
        if stage != "nvt":
            labels.extend(["ref-p[", "compressibility["])
        for label in labels:
            rows = lambda z: [r.strip() for r in z.splitlines()[:350] if r.strip().startswith(label)]
            need(rows(text) == rows(baseline) and rows(text), stage+" "+label)
    params = {key:field(text,key) for key in fields}
    for key in fields:
        need(params[key]==field(baseline,key),stage+" TPR "+key)
    need(int(params["nsteps"])==STEPS[stage] and int(params["natoms"])==n,stage+" nsteps/atoms")
    need(re.findall(r"#molecules\s*=\s*(\d+)",text)==["600", str(n-9846),"1323","723"],
         stage+" inventory")
    for pattern in [r'moltype\s+=\s+\d+ "([^"]+)"', r'atom\[\d+\]=\{name="([^"]+)"',
                    r'type\[\d+\]=\{name="([^"]+)"', r'residue\[\d+\]=\{name="([^"]+)"']:
        labels = re.findall(pattern,text)
        need(labels and labels==re.findall(pattern,baseline), stage+" molecular labels")
    actual, original = audit.binary(text), audit.binary(baseline)
    need(actual==original, stage+" topology, LJ, exclusions or bonded parameters")
    terms = actual[1]
    harmonic = [(ids,v) for typ,ids,v in terms if typ=="HARMONIC"]
    need(len(harmonic)==1 and harmonic[0][0]==(3,12) and
         [float(v) for v in re.findall(r"=\s*([+.\deE-]+)",harmonic[0][1])] ==
         [entry["r0"],8000]*2, "FVC distance potential")
    torsion = [(ids,float(re.search(r"cpA=\s*([^,]+)",v)[1])) for typ,ids,v in terms if typ=="PDIHS"]
    need(torsion==[((1,0,6,7),entry["k"]),((7,6,10,11),75)],"scFix")
    need([ids for typ,ids,_ in terms if typ=="VSITE3"]==[(12,7,8,9)] and
         [ids for typ,ids,_ in terms if typ=="VSITEN"]==[(3,5),(3,4),(3,2),(3,1)],"virtual centers")
    if stage=="em":
        # Bind EM to this packing, not just the same atom count.
        coord = lambda z: re.findall(r"\bx\[ *(\d+)\]=\{([^}]+)\}",z)
        start = coord(text)
        need(len(start)==n and start==coord(baseline),"EM packing mismatch")
    else:
        bare = actual[0], [r for r in terms if r[0]!="POSRES"], actual[2], actual[3]
        checked.compiled_md(text, "production" if stage=="md" else stage, n, entry["seeds"], bare)
    return params


def energy_check(table, temperatures):
    # EDR output order is not assumed: isolate temperature in a second selection.
    need(len(table)==len(temperatures)==3501,"energy record count")
    for rows, width in ((table,5),(temperatures,2)):
        for i,r in enumerate(rows):
            need(len(r)==width and abs(r[0]-100*i)<.2,"energy time grid or columns")
            need(all(map(math.isfinite,r)),"nonfinite production energy/temperature",Hold)
    temp = [r[1] for r in temperatures]
    need(any(all(row[j]==t for row,t in zip(table,temp)) for j in range(1,5)),
         "temperature does not match selected energy column")
    avg, later = statistics.mean(temp),statistics.mean(temp[51:])
    need(abs(avg-303)<=5 and abs(later-303)<=5,"mean temperature outside 303 +/-5 K",Hold)
    return dict(frames=len(temp),stride_ps=100, start_ps=0, last_ps=350000,
                selected=["Potential","Kinetic-En.","Total-Energy","Temperature"],
                all_finite=True, mean_K=avg, after_5ns_mean_K=later,
                min_K=min(temp), max_K=max(temp))


def energy(tmp, path):
    def read(label, fields):
        target = tmp/(label+".xvg")
        call(tmp,[GMX,"energy","-f",path,"-o",target,"-xvg","none"],fields+"\n0\n")
        return [list(map(float,row.split())) for row in target.read_text().splitlines() if row.strip()]
    return energy_check(read("thermo","Temperature\nPotential\nKinetic-En.\nTotal-Energy"),
                        read("temperature","Temperature"))


def manifest():
    for name, h in PINS.items():
        need(sha(P2/name)==h, "pinned source mismatch: "+name)
    data = json_read(PACK/"manifest.json")
    need(set(data)==set(ARMS), "input matrix")
    return data


def state_check(arm, st, control, n):
    i = (int(arm[1])-1)%2
    need(st["name"]==arm and st["host"]==GPU[i] and st["steps"]==STEPS["md"], "arm or host identity")
    need(st["state"]=="endpoint" and st.get("finish"), "not a completed single segment")
    need(control == dict(st, em_target10=st["em_Fmax"]<=10,
                         em_LINCS_console=control["em_LINCS_console"]), "state/checked mismatch")
    need(len(st["log"])==8, "expected four compile/run pairs")
    prev = "system"
    for j, stage in enumerate(STEPS):
        mdp = ("production" if stage=="md" else stage)+".mdp"
        comp = ["grompp","-f",mdp,"-o",stage+".tpr","-po",stage+"_out.mdp","-c",
                prev+".gro","-p","topol.top","-n","index.ndx"]
        if stage in ("nvt","npt"):
            comp += ["-r",prev+".gro"]
        if stage in ("npt","md"):
            comp += ["-t",prev+".cpt"]
        run = ["mdrun","-s",stage+".tpr","-deffnm",stage,"-ntmpi","1","-ntomp",
               "1" if stage=="em" else ("5" if i==0 else "4")]
        run += (["-nb","cpu","-reprod"] if stage=="em" else
                ["-pin","off","-nb","gpu","-bonded","gpu","-gpu_id","0","-cpt","5"])
        for rec, args in zip(st["log"][2*j:2*j+2], (comp,run)):
            need(rec["cmd"]==args and rec["rc"]==0 and rec.get("end"), f"{stage} command or return code")
        if stage in PS:
            need(st[stage+"_end"]==[STEPS[stage],PS[stage],1,n], stage+" recorded endpoint")
        prev = stage


def log_check(stage, log, console, comp, state, control):
    need("Finished mdrun" in log, stage+" missing final marker")
    need(not re.search(r"(?im)^WARNING(?:\s+\d+|\s*\[|:)",comp),stage+" compilation warning")
    need(not re.search(r"fatal error|segmentation fault|non[- ]finite|(?<![\w.])[-+]?nan(?!\w)",
                       log+"\n"+console,re.I),stage+" fatal or nonfinite",Hold)
    version = re.search(r"(?m)^ *GROMACS version:\s*(\S+)",log)
    need(version and version[1]=="2026.0-conda_forge", stage+" production version")
    result = dict(gromacs=version[1], lincs_log=log.count("LINCS WARNING"),
                  lincs_console=console.count("LINCS WARNING"),
                  compile_notes=len(re.findall(r"(?m)^NOTE ",comp)))
    if stage=="em":
        fmax = float(re.findall(r"Maximum force\s*=\s*(\S+)",log)[-1])
        need(fmax==state["em_Fmax"] and result["lincs_log"]==state["em_LINCS"]
             and result["lincs_console"]==control["em_LINCS_console"], "EM receipt")
        need(0 < fmax <= 500,"EM Fmax out of range",Hold)
        result.update(fmax_kj_mol_nm=fmax, target10=fmax<=10,
                      warnings_recorded_only=True)
    else:
        need(not result["lincs_log"] and not result["lincs_console"],stage+" LINCS warning",Hold)
        need("1 GPU selected for this run." in log, stage+" GPU selection")
        result["selected_gpus"] = 1
    return result


def trajectory(tmp, arm, work, state):
    tool = "/opt/anaconda3/bin/python3"
    payload = call(tmp,[tool,"-B",GRID,arm,work],timeout=300)
    grid = json.loads(payload)
    need(grid["arm"]==arm and grid["manifest_sha256"]==PINS["trr/manifest.json"]
         and grid["tpr_sha256"]==state["md_tpr"] and grid["xtc_sha256"]==state["xtc_sha"]
         and grid["trr_sha256"]==state["trr_sha"] and grid["xtc_frames"]==17501 and
         grid["trr_frames"]==grid["matched_frames"]==701 and grid["last_ps"]==350000,
         "grid receipt identity")
    return grid


def inspect(root, arm, entry, report):
    work = folder(root,arm)
    before = inventory(work)
    for fn,h in entry["hashes"].items():
        need(sha(PACK/arm/fn)==h, "frozen file "+fn)
        if (work/fn).exists():
            need(sha(work/fn)==h,"archived input "+fn)
    report["archived_inputs"] = sorted(f for f in entry["hashes"] if (work/f).exists())
    state, control = (json_read(work/f) for f in ("state.json","checked.json"))
    state_check(arm,state,control,entry["n"])
    report["host"] = state["host"]
    report["n_atoms"] = entry["n"]
    report["begin"], report["finish"] = state["begin"],state["finish"]
    hashes = {f:sha(work/f) for f in FILES if f not in ("md.xtc","md.trr")}
    report["sha256"], report["stages"] = hashes, {}
    with tempfile.TemporaryDirectory(prefix="p2a_thermo_") as scratch:
        tmp = Path(scratch)
        for stage in STEPS:
            report["checking"] = stage
            logs = [(work/(stage+end)).read_text(errors="replace")
                    for end in (".log","_run.txt","_compile.txt")]
            row = log_check(stage,*logs,state,control)
            report["stages"][stage] = row
            row["final_box_nm"] = gro_check(work/(stage+".gro"),entry["n"])
            need(hashes[stage+".tpr"]==state[stage+"_tpr"],stage+" TPR hash")
            baseline = reference(tmp,arm,stage)
            text = call(tmp, [GMX,"dump","-s",work/(stage+".tpr")])
            row["tpr"] = tpr_check(stage,text,baseline,entry)
            if stage in PS:
                checkpoint = call(tmp,[GMX,"dump","-cp",work/(stage+".cpt")])
                row["cpt"] = cpt_check(checkpoint,stage,entry["n"])
        report["checking"] = "energy"
        report["energy"] = energy(tmp,work/"md.edr")
        report["checking"] = "trajectory"
        grid = trajectory(tmp,arm,work,state)
        report["trajectory"] = grid
        hashes.update({"md.xtc":grid["xtc_sha256"],"md.trr":grid["trr_sha256"]})
    need(before==inventory(work),"archive changed during inspection")
    report["sizes"] = {f:s[2] for f,s in before.items()}
    report["status"] = "PASS"
    del report["checking"]


def store(path, record):
    path.parent.mkdir(exist_ok=True)
    raw = json.dumps(record,indent=2,sort_keys=True,allow_nan=False,ensure_ascii=False)+"\n"
    with tempfile.NamedTemporaryFile(dir=path.parent,mode="w",prefix=".check-") as tmp:
        tmp.write(raw)
        tmp.flush()
        os.fsync(tmp.fileno())
        os.link(tmp.name,path)  # atomic exclusive publish, no overwrite


def run(root, arm, entry):
    out = OUTPUT/(arm+".json")
    need(not out.exists(),f"report exists: {out}")
    report = dict(arm=arm, node=folder(root,arm).parents[1].name, experiment=EXP,
                  manifest_sha256=PINS["trr/manifest.json"], checker_sha256=sha(Path(__file__)),
                  pins=PINS, gmx_sha256=sha(GMX), checking="inventory", status="DISPUTED",
                  scope="Local technical checks only; no scientific or geometry acceptance",
                  utc=dt.datetime.now(dt.timezone.utc).isoformat())
    try:
        inspect(root,arm,entry,report)
    except Exception as e:
        report["status"] = "HOLD" if isinstance(e,Hold) else "DISPUTED"
        report["error"] = f"{type(e).__name__}: {e}"
    if report["status"]=="PASS" or "sha256" in report:
        store(out,report)
    print(arm,report["status"],report.get("checking",""),report.get("error",""),flush=True)
    return report["status"]=="PASS"


def summary(root, meta):
    result = {}
    for arm in ARMS:
        path = OUTPUT/(arm+".json")
        rec = json_read(path)
        need(rec["arm"]==arm and rec["checker_sha256"]==sha(Path(__file__)) and
             rec["pins"]==PINS and rec["node"]==folder(root,arm).parents[1].name,
             "stale receipt "+arm)
        data = dict(status=rec["status"],report_sha256=sha(path))
        if rec["status"]=="PASS":
            work = folder(root,arm)
            need(rec["n_atoms"]==meta[arm]["n"] and set(rec["sha256"])==set(FILES) and
                 rec["sizes"]=={f:s[2] for f,s in inventory(work).items()} and
                 all(sha(work/f)==h for f,h in rec["sha256"].items()),"archive no longer matches "+arm)
            em = rec["stages"]["em"]
            data.update(em_Fmax=em["fmax_kj_mol_nm"], em_target10=em["target10"],
                        em_LINCS_console=em["lincs_console"],em_LINCS_log=em["lincs_log"],
                        mean_K=rec["energy"]["mean_K"],xtc=rec["trajectory"]["xtc_frames"],
                        trr=rec["trajectory"]["trr_frames"],last_ps=rec["trajectory"]["last_ps"])
        else:
            data.update(error=rec.get("error"))
        result[arm] = data
    ok = all(v["status"]=="PASS" for v in result.values())
    total = dict(arms=result,experiment=EXP,manifest_sha256=PINS["trr/manifest.json"],
                 checker_sha256=sha(Path(__file__)),status="PASS" if ok else "BLOCKED",
                 scope="Local technical acceptance only, no scientific or geometry result",
                 passed=sum(r["status"]=="PASS" for r in result.values()), expected=len(ARMS))
    store(OUTPUT/"summary.json", total)
    print(total["status"],total["passed"],"/",len(ARMS))
    return ok


def self_test(meta):
    # No experimental directories read by this path.
    negative = []
    def rejects(name, fn, *args):
        try:
            fn(*args)
        except ValueError:
            negative.append(name)
        else:
            raise RuntimeError("false pass: "+name)
    with tempfile.TemporaryDirectory(prefix="p2a_thermo_synthetic_") as scratch:
        tmp = Path(scratch)
        for arm in ("s1_k5_N","s2_k25_F"):
            entry = meta[arm]
            for f,h in entry["hashes"].items():
                need(sha(PACK/arm/f)==h,"frozen input")
            with tempfile.TemporaryDirectory(dir=tmp) as dest:
                for stage in STEPS:
                    static = reference(Path(dest),arm,stage)
                    tpr_check(stage,static,static,entry)
                corrupt = static.replace("cbA= 8.00000e+03","cbA= 7.00000e+03",1)
                rejects("harmonic", tpr_check,"md",corrupt,static,entry)
                corrupt = re.sub(r"(?m)^( +nstxout += +)25000$",r"\g<1>0",static)
                rejects("nstxout",tpr_check,"md",corrupt,static,entry)
                corrupt = static.replace("(VSITE3)  12   7   8   9", "(VSITE3)  12   7   8   6")
                rejects("FVC",tpr_check,"md",corrupt,static,entry)
        n=meta[arm]["n"]
        raw = f"step = 17500000\nt = 350000\nsimulation part # = 1\n#atoms = {n}\n"
        cpt_check(raw,"md",n)
        rejects("CPT step",cpt_check,raw.replace("17500000","17500001"),"md",n)
        rejects("CPT part",cpt_check,raw.replace("# = 1","# = 2"),"md",n)
        rejects("CPT atoms",cpt_check,raw,"md",n+1)
        logs="GROMACS version: 2026.0-conda_forge\n1 GPU selected for this run.\nFinished mdrun\n"
        log_check("md",logs,"","",{}, {})
        rejects("dynamics LINCS",log_check,"md",logs,"LINCS WARNING","",{}, {})
        rejects("fatal",log_check,"npt",logs+"Fatal error","","",{}, {})
        for val in (10.1,500.0,501.0):
            values = ("em",logs+f"Maximum force = {val} on atom 4","LINCS WARNING","",
                      {"em_Fmax":val,"em_LINCS":0},{"em_LINCS_console":1})
            if val>500:
                rejects("EM Fmax",log_check,*values)
            else:
                need(not log_check(*values)["target10"],"EM target classification")
        table = [[100*i,2,3,5,303] for i in range(3501)]
        temp = [[100*i,303] for i in range(3501)]
        need(energy_check(table,temp)["mean_K"]==303,"thermal positive")
        rejects("truncated",energy_check,table[:-1],temp)
        table[2][1]=float("nan")
        rejects("nonfinite energy",energy_check,table,temp)
        table[2][1]=2
        rejects("high T",energy_check,[r[:4]+[309] for r in table],[[r[0],309] for r in temp])
        synthetic = tmp/"synthetic.json"
        store(synthetic,{"ok":True})
        need(json_read(synthetic)=={"ok":True},"receipt")
        try:
            store(synthetic,{"changed":True})
        except FileExistsError:
            negative.append("exclusive publish")
        else:
            raise RuntimeError("overwrote report")
    print(json.dumps(dict(status="STATIC_AND_SYNTHETIC_ONLY", static_tpr=8,
                          rejected=negative, production_files_read=0, mdrun=False)))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("arm",nargs="?",choices=ARMS)
    mode.add_argument("--self-test",action="store_true")
    mode.add_argument("--all",action="store_true")
    mode.add_argument("--summary",action="store_true")
    parser.add_argument("--raw-root",type=Path,default=RAW)
    args=parser.parse_args()
    meta=manifest()
    if args.self_test:
        self_test(meta)
        return True
    root=args.raw_root.resolve()
    if args.arm:
        return run(root,args.arm,meta[args.arm])
    if args.all:
        for arm in ARMS:
            if not (OUTPUT/(arm+".json")).exists():
                run(root,arm,meta[arm])
    return summary(root,meta)


if __name__=="__main__":
    sys.exit(0 if main() else 1)

