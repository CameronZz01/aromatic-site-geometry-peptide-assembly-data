"""Check 300-frame main window from exported tables, including the old adapted frame records."""
import csv
import hashlib
import json
from pathlib import Path
from statistics import fmean

out = Path(__file__).resolve().parent
native = out.parent / "native"
prior = out.parents[2] / "paper2_P1_science_readout_20261218/results/frames.tsv"
files = {}
fields = {"O":"share","G":"lcc","U":"U","I":"I","d_nm":"d","degree":"degree","q":"q"}
frames = {}
errors = {}


def read(path):
    files[str(path.relative_to(out.parents[2]))] = hashlib.sha256(path.read_bytes()).hexdigest()
    with path.open() as f:
        yield from csv.DictReader(f,delimiter="\t")


def require(value, key):
    if not value:
        raise ValueError(key)


def insert(model, nm, name, ps, fields):
    key = (model, nm, name, ps)
    require(key not in frames,key)
    frames[key] = fields


for row in read(native/"frames.tsv"):
    insert("native", float(row["r_nm"]), row["name"], int(row["t_ps"]),
           {f:float(row[f]) for f in fields})
require(len(frames)==6300,"native")
names = {f"WFD_r{i}_{arm}" for arm in "AH" for i in (1,2,3)}
for row in read(prior):
    if row["run"] in names and float(row["t_ns"]) < 350:
        insert("adapted", .6, row["run"][4:], float(row["t_ns"])*1000,
               {f:float(row[col]) for f,col in fields.items()})
require(len(frames)==8400,"adapted")
pairs = {}
means = {}
for file, target in [("paired", pairs),("means", means)]:
    for row in read(native / (file+".tsv")):
        if (row["lo"],row["hi"]) == ("50","350"):
            key = (row["model"], float(row["r_nm"]), int(row.get("start",0)))
            require(key not in target, key)
            target[key] = row
require(len(pairs)==15 and len(means)==5, "main window")
recalc = {}
for model, nm, start in sorted(pairs):
    result = {}
    for f in fields:
        if model == "native_minus_adapted":
            diff = recalc["native",nm,start][f] - recalc["adapted",nm,start][f]
        else:
            def armavg(arm):
                return fmean(frames[model,nm,f"r{start}_{arm}",ps][f] for ps in range(50500,350000,1000))
            diff = armavg("H") - armavg("A")
        result[f] = diff
    recalc[model,nm,start] = result
summary = []
for model, nm, _ in sorted(means):
    result = {f:fmean(recalc[model,nm,i][f] for i in (1,2,3)) for f in fields}
    recalc[model,nm,0] = result
    summary.append(dict(model=model, r_nm=nm, H_minus_A=result,
                        starts=[recalc[model,nm,i] for i in (1,2,3)]))
for key,row in {**pairs, **means}.items():
    for f in fields:
        delta = abs(recalc[key][f]-float(row[f]))
        require(delta < 1e-9, (key, f, delta))
        errors[f] = max(errors.get(f,0),delta)
files[str(Path(__file__).resolve().relative_to(out.parents[2]))] = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
report = dict(scope="50.5 to 349.5 ns, frame tables, three paired starts, native_minus_adapted = difference of H-A contrasts",max_abs_error=errors,values=summary,sha256=files)
with (out/"native_directions.json").open("x") as dest:
    json.dump(report,dest,indent=2)
    dest.write("\n")
print(errors)
for item in summary:
    print(item["model"],item["r_nm"],item["H_minus_A"])
