"""Only after freezing native.tsv: compare to the main kernel at edge identity level."""
import sys
from check import (ROOT, HERE, SAMPLE_PS, CUTS, XTCFile, csv, hashlib, json,
                   np, read_graph, require)

sys.path.insert(0, str(HERE.parent / "native"))
import measure_native as main


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def compare():
    technical = ROOT / "validation/native.json"
    accepted = json.loads(technical.read_text())
    require(accepted["status"] == "passed", "validation")
    sample = HERE / "native.tsv"
    with sample.open() as f:
        samples = {(r["name"], int(r["ps"]), float(r["r_nm"])): r
                   for r in csv.DictReader(f, delimiter="\t")}
    require(len(samples) == 126 and len(accepted["grid"]) == 6, "sample")
    total_edges = total_rows = 0
    for name, sha in sorted(accepted["grid"].items()):
        path = ROOT / "validation/grid" / (name + ".xtc")
        require(digest(path) == sha, name)
        with XTCFile(str(path), "r") as src:
            for ps in SAMPLE_PS["native"]:
                src.seek(1 + (ps - 500)//1000)
                f = src.read()
                require(f.time == ps and f.step == ps*50, (name,ps))
                x = f.x[:7200].astype(float)
                box = np.diag(f.box).astype(float)
                refs = list(read_graph(x.reshape(600,12,3), box, CUTS["native"]))
                other = list(main.contacts(x, box))
                require(len(refs) == len(other) == 3, name)
                for (cut, values, links, _, _), (idx, i, u, graph) in zip(refs, other):
                    key = (name, ps, cut)
                    frozen = samples.pop(key)
                    require(all(float(frozen[k]) == v for k, v in values.items()), key)
                    require({divmod(int(z), 600) for z in idx} == links, ("edges", key))
                    target = dict(zip(main.GRAPH,graph))
                    target.update(I=i.mean(), U=u.mean(), no_arom=(u == 0).mean(),
                                  n_edges=len(idx))
                    for key2, value in values.items():
                        require(abs(value-target[key2]) <= 1e-10, (key,key2))
                    total_edges += len(idx)
                    total_rows += 1
    require(not samples, "incomplete replay")
    paths = [sample, HERE / "check.py", HERE / "compare_native_edges.py",
             HERE.parent / "native/measure_native.py", technical]
    report = dict(records=total_rows, edge_instances=total_edges, edge_sets_identical=True,
                  sha256={str(p.relative_to(ROOT)):digest(p) for p in paths})
    with (HERE / "native_edges.json").open("x") as out:
        json.dump(report, out, indent=2)
        out.write("\n")
    print(report)


if __name__ == "__main__":
    compare()
