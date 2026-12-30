"""Evaluate 12 final Q4 KWW configurations with the four production parameter sets of their packing.

Usage: python3 -B engine.py [--check-only]
"""
from pathlib import Path
import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
import sys
import tempfile
from datetime import datetime, timezone

HERE = Path(__file__).resolve().parent
RUNS = HERE / "configurations"
FORCE_FIELD = HERE / "force_field"
GMX = shutil.which("gmx") or "gmx"
CELLS = [(ring, arm) for ring in ("SC4", "TC5") for arm in ("A", "H")]
WATER = {1: 52907, 2: 52840, 3: 52932}
NAMES = "BB SC1 SC2 BB SC1 SC2 SC3 SC4 SC5 BB SC1 SC2 SC3 SC4 SC5".split()
MASSES = [72, 54, 54, 72, 36, 36, 0, 36, 36, 72, 36, 36, 0, 36, 36]
CHARGES = [1, 0, 1, 0, 0, 0, 0, 0, 0, -1, 0, 0, 0, 0, 0]
FILES = ["md.gro", "md.tpr", "system.gro", "index.ndx", "topol.top", "PEP_0.itp"]
MARTINI = {"martini_v3.0.0.itp": "0ecbf0ff334b2ec21dc5e3151aca42167b977bc2aed41eb2a44bd8c997754894",
           "martini_v3.0.0_solvents_v1.itp": "e6a78414b317c38a1a816eded4aee6082a5da1ed229a126359f0cc92314dcb4e",
           "martini_v3.0.0_ions_v1.itp": "699aba132755b0ef13a0d7b41e6230a27777781bdc8075507413b89499c2be4f"}


def need(ok, msg):
    if not ok:
        raise RuntimeError(msg)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def signature(x):
    return sha(json.dumps(x, sort_keys=True).encode())


def path(r, ring, arm):
    return RUNS / (f"KWW_slo{r}_{arm}" if ring == "SC4" else f"KWW_Q4_TC5_r{r}_{arm}")


def call(wd, *args, stdin=""):
    p = subprocess.run([GMX, *args], cwd=wd, text=True, input=stdin, capture_output=True,
                       timeout=40)
    need(p.returncode == 0, f"{args}: {p.stderr[-3000:]}")
    return p.stdout, p.stderr


def inspect_gro(gro, water):
    lines = gro.read_text().splitlines()
    n = 9000 + water + 723 + 1323
    need(int(lines[1]) == n and len(lines) == n + 3, f"{gro}: one full frame required")
    head = hashlib.sha256()
    for i, line in enumerate(lines[2:-1]):
        if i < 9000:
            j = i % 15
            resid = 1 if j < 3 else 2 if j < 9 else 3
            res, atom = "LYS" if j < 3 else "TRP", NAMES[j]
        else:
            j = i - 9000
            resid = j + 4
            res = atom = "W" if j < water else "NA" if j < water + 723 else "CL"
        need(line[:20] == f"{resid:5}{res:<5}{atom:>5}{i+1:5}", f"{gro}: ID {i+1}")
        need(len(line) == 68 and all(math.isfinite(float(line[k:k+8])) for k in range(20,68,8)),
             f"{gro}: coordinate/velocity {i+1}")
        head.update(line[:20].encode())
    box = list(map(float, lines[-1].split()))
    need(len(box) == 3 and all(10 < a < 30 for a in box), f"{gro}: box")
    return head.hexdigest(), box


def lj_table(itp):
    types = set("Q4 SC3 SQ4p P2 TC4 TN6d SC4 TC5 W TQ5".split())
    table = {}
    for line in itp.read_text().splitlines():
        words = line.partition(";")[0].split()
        if len(words) == 5 and words[0] in types and words[1] in types and words[2] == "1":
            sigma, eps = map(float, words[3:])
            table[words[0], words[1]] = table[words[1], words[0]] = (sigma, eps)
    return table


def inspect_tpr(wd, d, water, ring, arm, table):
    text, err = call(wd, "dump", "-s", d / "md.tpr")
    version = re.search(r"VERSION (.*)", err).group(1)
    top = text.split("\ntopology:\n")[1].split("\nbox (")[0]
    block = text.split("inputrec:\n")[1].split("grpopts:")[0]
    raw = dict(re.findall(r"^ +([\w-]+) += (.+)$", block, re.M))
    for k, v in {"integrator":"md", "nsteps":"17500000", "dt":"0.02", "pbc":"xyz",
                 "ensemble-temperature":"303", "vdw-type":"Cut-off", "rvdw":"1.1",
                 "vdw-modifier":"Potential-shift", "coulombtype":"Reaction-Field",
                 "rcoulomb":"1.1", "epsilon-r":"15", "epsilon-rf":"inf"}.items():
        need(raw.get(k) == v, f"{d}: {k} {raw.get(k)}")
    need(int(re.search(r"#atoms += (\d+)", top)[1]) == 11046+water, f"{d}: N")
    mol = re.findall(r'moltype += \d "(\w+)"\s+#molecules += (\d+)', top)
    need(mol == [("PEP_0", "600"), ("W", str(water)), ("NA", "723"), ("CL", "1323")],
         f"{d}: assembly order")
    types = ["Q4", "SC3", "SQ4p", "P2", "TC4", "TN6d", ring, "W", "TQ5"]
    indices = [0,1,2,3,4,5,6,6,6,0,4,5,6,6,6,7,8,8]
    names = re.findall(r'atom\[\d+\]=\{name="(\w+)"', top)
    tn = re.findall(r'type\[\d+\]=\{name="(\w+)",nameB="(\w+)"', top)
    need(names == NAMES+["W","NA","CL"] and tn == [(types[i],types[i]) for i in indices],
         f"{d}: atom types")
    atoms = re.findall(r'atom\[ *\d+\]=\{type= *(\d+), typeB= *(\d+), ptype= *(\w+), m= *([^,]+), q= *([^,]+), mB= *([^,]+), qB= *([^,]+),', top)
    need(len(atoms) == 18, f"{d}: atom metadata")
    for n, (i, ib, pt, m, q, mb, qb) in enumerate(atoms):
        need(i == ib == str(indices[n]) and pt == ("VSite" if n in (6,12) else "Atom")
             and float(m) == float(mb) == (MASSES+[72,36,35.453])[n]
             and float(q) == float(qb) == (CHARGES+[0,1,-1])[n], f"{d}: mass/charge {n}")
    ex = re.findall(r'excls\[\d+\]\[num=\d+\]=\{([^}]+)\}',top)
    excl = [list(map(int,s.split(","))) for s in ex[:15]]
    sets = [{0,1},{0,3},{1,2},{3,9},set(range(3,9)),set(range(9,15))]
    need(excl == [sorted(set.union(*(s for s in sets if n in s))) for n in range(15)],
         f"{d}: exclusions")
    params = dict(re.findall(r"functype\[(\d+)\]=(.*)", top))
    for k in range(81):
        s, e = table[types[k//9], types[k%9]]
        match = re.fullmatch(r"LJ_SR, c6= *(\S+), c12= *(\S+)", params[str(k)])
        need(match and all(math.isclose(float(x),4*e*s**p,rel_tol=2e-6)
                          for x,p in zip(match.groups(),(6,12))), f"{d}: LJ {k}")
    bonded, tors = [], []
    for key, kind, ids in re.findall(r"^\s*\d+ type=(\d+) \((\w+)\) +([0-9 ]+)$",top,re.M):
        spec = params[key]
        ids = [int(i)+1 for i in ids.split()]
        need(spec.startswith(kind+","), f"{d}: {key}")
        if kind == "PDIHS":
            f = re.fullmatch(r"PDIHS, phiA= *(\S+), cpA= *(\S+), phiB= *(\S+), cpB= *(\S+), mult=1", spec)
            need(bool(f), f"{d}: dihedral function")
            need(f[1] == f[3] and f[2] == f[4], f"{d}: topology states")
            tors.append((ids,round(float(f[1]),5),float(f[2])))
        else:
            bonded.append((spec,ids))
    expected = [([2,1,4,5],9.2,75)] + ([([5,4,10,11],16.5,75)] if arm=="A" else [])
    need(tors == expected and sum(s.startswith("VSITEN,") for s,_ in bonded)==8, f"{d}: torsions or virtual sites")
    return {"version":version, "rlist_nm":raw["rlist"], "seed":raw["ld-seed"],
            "torsions_1based_deg_kJ_mol":tors, "all_81_LJ_checked":True,
            "other_bonded_sha":signature(bonded), "exclusions_sha":signature(excl)}


def check_inputs(wd):
    for f, digest in MARTINI.items():
        need(sha((FORCE_FIELD/f).read_bytes()) == digest, f"force_field/{f}")
    table = lj_table(FORCE_FIELD / "martini_v3.0.0.itp")
    inputs = {}
    for r, water in WATER.items():
        ref = None
        for ring, arm in CELLS:
            d = path(r,ring,arm)
            hashes = {f:sha((d/f).read_bytes()) for f in FILES}
            order, box = inspect_gro(d/"md.gro",water)
            tpr = inspect_tpr(wd,d,water,ring,arm,table)
            pep = (d/"PEP_0.itp").read_text()
            pep = re.sub(r"(?m)^ *([78]|9|13|14|15) (SC4|TC5) +([23] TRP)",r"\1 R \3",pep)
            pep = re.sub(r"16\.5 (75|0) 1 ;", "16.5 K 1 ;", pep)
            ident = [order, pep, tpr["seed"], tpr["other_bonded_sha"], tpr["exclusions_sha"],
                     *(hashes[f] for f in FILES[2:] if f!="PEP_0.itp")]
            if ref is None:
                ref = ident
            need(ref == ident, f"{d}: packing inputs mismatch at {[i for i,(a,b) in enumerate(zip(ref,ident)) if a!=b]}")
            inputs[d.name] = dict(directory=d.relative_to(HERE).as_posix(), sha256=hashes, full_order_sha=order,
                                 box_nm=box, atoms=11046+water, r=r, ring=ring, arm=arm, tpr=tpr)
            print("checked", d.name, flush=True)
    return inputs

def evaluate(wd,r,source,target):
    src, dst = path(r,*source), path(r,*target)
    run = Path(wd) / f"r{r}_{source[0]}{source[1]}_{target[0]}{target[1]}"
    cmd = ["mdrun","-s",dst/"md.tpr","-rerun",src/"md.gro","-nt","1","-deffnm","point"]
    run.mkdir()
    out, err = call(run,*cmd)
    log = (run/"point.log").read_text()
    need("gmx "+" ".join(map(str,cmd)) in log and "Finished mdrun" in log
         and "Using 1 MPI thread" in log and "Using 1 OpenMP thread" in log
         and "1200 VSites" in log and not list(run.glob("*.cpt")), f"{run}: rerun completion")
    enout, enerr = call(wd,"energy","-f",run/"point.edr","-o",Path(wd)/(run.name+".xvg"),"-dp",
                        stdin="Proper-Dih.\nLJ-(SR)\nCoulomb-(SR)\nPotential\n0\n")
    raw = (Path(wd)/(run.name+".xvg")).read_text()
    labels = dict(re.findall(r'^@ +s(\d+) legend "([^"]+)"',raw,re.M))
    records = [line.split() for line in raw.splitlines() if line and not line.startswith(("@","#"))]
    need(len(records)==1 and len(records[0])==5 and len(labels)==4, f"{run}: {raw[-700:]}")
    nums = {labels[str(i)]:float(v) for i,v in enumerate(records[0][1:])}
    need(all(math.isfinite(x) for x in nums.values()), f"{run}: invalid energy")
    row = dict(r=r,source_ring=source[0],source_arm=source[1],target_ring=target[0],
               target_arm=target[1],potential_kJ_mol=nums["Potential"],lj_sr_kJ_mol=nums["LJ (SR)"],
               proper_kJ_mol=nums["Proper Dih."],coul_sr_kJ_mol=nums["Coulomb (SR)"])
    warnings = sorted({ln.strip() for ln in "\n".join([out,err,log,enout,enerr]).splitlines()
                       if re.search(r"\b(warning|error:|fault|nan|fatal|caution)\b",ln,re.I)})
    notes = sorted({ln.strip() for ln in log.splitlines() if re.search(
        r"(?i)^(note|rerun |simulations has |changing rlist|update groups|the average pressure| +you might)",ln)})
    details = dict(source=src.name, target=dst.name, warnings=warnings, log_notes=notes,
                   edr_sha256=sha((run/"point.edr").read_bytes()), xvg_values=records[0], labels=labels)
    return row, details

def summarize(r,source,points):
    def value(target,name):
        return points[target][name+"_kJ_mol"]

    row = dict(r=r,source_ring=source[0],source_arm=source[1])
    ring, arm = source
    switched = ("SC4" if ring=="TC5" else "TC5", arm)
    for name in ("potential","lj_sr","proper","coul_sr"):
        def da(t):
            return value((t,"H"),name)-value((t,"A"),name)
        row[f"switch_minus_native_{name}_kJ_mol"] = value(switched,name)-value(source,name)
        row[f"mixed_{name}_kJ_mol"] = da("SC4")-da("TC5")
    row["lj_max_abs_H_minus_A_kJ_mol"] = max(abs(value((t,"H"),"lj_sr")-value((t,"A"),"lj_sr"))
                                              for t in ("SC4","TC5"))
    row["proper_max_abs_SC4_minus_TC5_kJ_mol"] = max(abs(value(("SC4",a),"proper")-value(("TC5",a),"proper"))
                                                     for a in ("A","H"))
    row["coul_range_kJ_mol"] = max(value(t,"coul_sr") for t in CELLS)-min(value(t,"coul_sr") for t in CELLS)
    return row


def tsv(name,rows):
    with (HERE/name).open("x",newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main(wd):
    start = datetime.now(timezone.utc).isoformat()
    version, banner = call(wd, "--version")
    inputs = check_inputs(wd)
    if sys.argv[1:] == ["--check-only"]:
        return
    need(len(sys.argv)==1, "expect --check-only or no argument")
    outputs = ["engine_points.tsv","engine_checks.tsv","engine_audit.json"]
    need(not any((HERE/name).exists() for name in outputs),"output already exists; use clean copy")
    rows, summary, details = [], [], []
    for r in WATER:
        for source in CELLS:
            points = {}
            for target in CELLS:
                row, detail = evaluate(wd,r,source,target)
                need(not detail["warnings"], str(detail))
                rows.append(row)
                points[target] = row
                details.append(detail)
            check = summarize(r,source,points)
            print(r,source,check,flush=True)
            need(abs(check["mixed_potential_kJ_mol"])<=2 and
                 check["lj_max_abs_H_minus_A_kJ_mol"]<=2 and
                 check["proper_max_abs_SC4_minus_TC5_kJ_mol"]<=2 and
                 check["coul_range_kJ_mol"]<=2, f"review {check}")
            summary.append(check)
    need(len(rows)==48 and len(summary)==12, "incomplete")
    for rec in inputs.values():
        for f,digest in rec["sha256"].items():
            need(sha((HERE/rec["directory"]/f).read_bytes())==digest, f"source changed: {rec['directory']}/{f}")
    tsv(outputs[0],rows)
    tsv(outputs[1],summary)
    audit = dict(start_utc=start, end_utc=datetime.now(timezone.utc).isoformat(),
                 program="gmx",version=[line for line in (version+banner).splitlines()
                                     if line.startswith(("GROMACS version:", "Precision:", "MPI library:",
                                                         "GPU support:", "SIMD instructions:"))],
                 command="gmx mdrun -s <same packing target>/md.tpr -rerun <source>/md.gro -nt 1 -deffnm point",
                 extraction="gmx energy -f point.edr -o <id>.xvg -dp; match labels by legend; one record",
                 inputs=inputs, force_field=MARTINI, all_inputs_rehashed=True,
                 source_time_ps=350000, frame_note="GRO file has no time stamp; time from completed production logs. Rerun 0 ps marks the single record.",
                 scope="Fixed-coordinate implementation check only. No minimization, integration, stability or mechanism inference.",
                 mixed="(H-A)SC4 - (H-A)TC5; kJ/mol of boxes, not per peptide",
                 switch="other ring minus source ring, holding source arm and frame fixed",
                 maximum_abs_mixed_potential_kJ_mol=max(abs(s["mixed_potential_kJ_mol"]) for s in summary),
                 protocol_sha256=sha((HERE/"PROTOCOL.md").read_bytes()), code_sha256=sha(Path(__file__).read_bytes()),
                 table_sha256={name:sha((HERE/name).read_bytes()) for name in outputs[:2]},
                 points=details)
    with (HERE/outputs[2]).open("x") as f:
        json.dump(audit,f,ensure_ascii=False,indent=2)
        f.write("\n")


if __name__=="__main__":
    with tempfile.TemporaryDirectory(prefix="q4_engine_") as work:
        main(work)
