"""Run with /opt/anaconda3/bin/python3 -B extract.py. Original 350 ns runs only.

graphs.txt: model seq start arm t N m [u v a b]... (t+0.5 ns; 0 <= u < v < N).
a,b are counts of distinct focal aromatic sites contacting aromatic sites
on the other endpoint, or -1 for unmeasured FFK/KFF. No site threshold
is used to select graph edges. P0 window 'lcc' is manuscript G, not P0 'G'.
"""
import csv
import hashlib
import json
from pathlib import Path
import sys
import tempfile

if not __debug__:
    raise RuntimeError("Do not use -O")
sys.dont_write_bytecode = True
OUT = Path(__file__).resolve().parent
BASE = OUT.parents[1]
PREV = BASE / "paper2_manuscript_v0.25.1/revision/edge_overlap"
EXT = BASE / "paper2_P0_network_organization_and_P1_plan_20261217/extension60"


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


assert digest(PREV / "overlap.py") == "653f6ad63d45d470d956cff51e10fa4eececb506ae5843e761c890432251bf05"
sys.path.insert(0, str(PREV))
import overlap as w
import numpy as np
from scipy.sparse import csr_matrix, csgraph

assert w.WORK == BASE and w.OUT == PREV
previous = w.load(PREV / "provenance.json", "72c0c62291662fe884bcb501c10630723cc4c7675aa7b6fa11308cf8e1645b67")
w.pin(PREV / "overlap.py", previous["script_sha256"])
wfd_ref = w.table(PREV / "figure1_checks_and_box.tsv", "606fe3e468f9e495b54c86a8aadc160a34a581b316d4dda44c7ec0d3726de066")
class_ref = w.table(PREV / "by_packing.tsv", "33f7c3117c070da9ade37bc0cbd2263d3dbd0a5708b3f2e26cb81ba37626a907")
accept = w.load(w.ORG / "ROOT_ACCEPTANCE_1A_1B_20261119.json", "5b10d01a8a383f6798eb87feb40c57937e775355fcec50c7cdebcbbf1e61a7e1")
key = "analysis_1b/ROOT_REVIEW/VERIFICATION.json"
records = w.load(w.ORG / key, accept["bindings"][key])["array_bindings"]
audit = w.load(w.NAT / "science/native/extraction.json", "c2569176b0abc770096dfdb13220bc64427abbf84947a846c0465bbd9ec6918d")
w.pin(w.NAT / "science/native/measure_native.py", audit["script"])
assert w.load(w.NAT / "validation/native.json", audit["technical"])["status"] == "passed"
pack = {}


def wfd(model, start, arm):
    name = f"r{start}_{arm}"
    gro = w.settings(model, name)
    assert pack.setdefault(start, gro) == gro
    frames = w.native(name, audit) if model == "native" else w.adapted(name, records)
    n = 600
    for t, box, e, sites, shared, union, g, m, overlap in frames:
        assert np.all(box == box[0]) and box.min() > 10 and np.unique(sites).size == sites.size
        ru, rv = divmod(sites, 2*n)
        i, j = ru//2, rv//2
        assert np.all((0 <= i) & (i < j) & (j < n))
        # Collapse partners' sites, keeping only distinct focal sites per ordered pair.
        index = np.unique(np.r_[2*(i*n+j) + ru%2, 2*(j*n+i) + rv%2])
        pairs, uses = np.unique(index//2, return_counts=True)
        assert np.array_equal(np.bincount(pairs//n, minlength=n), union)
        assert np.array_equal(np.bincount(pairs[uses == 2]//n, minlength=n), shared)
        u, v = divmod(e, n)
        lookup = np.zeros(n*n, np.int8)
        lookup[pairs] = uses
        a, b = lookup[e], lookup[v*n+u]
        assert np.array_equal(a > 0, b > 0) and uses.max() <= 2
        if overlap is not None:
            assert np.count_nonzero(a) == overlap
        yield t, np.column_stack((u, v, a, b)), m, g


ext = w.load(EXT / "audit.json", "37f8e3a5f945915b6e2f99031e4c7dee68eb10a2fdeb2a6fea396297e0c06941")
p0 = w.table(EXT / "windows.tsv", ext["hashes"]["windows.tsv"])
sources = w.table(EXT / "sources.tsv", ext["hashes"]["sources.tsv"])


def source(suffix):
    row, = [s for s in sources if s["source"].endswith("/"+suffix)]
    return w.pin(BASE.parent / row["source"], row["sha256"])


def controls():
    with source("local_results/readout.jsonl").open() as f:
        for line in f:
            row = json.loads(line)["result"]
            if row["arm"] == "A" and row["run"][:3] in ("FFK", "KFF"):
                assert row["N"] == 1200
                yield row["run"], (row["integer_edges"]["sha256"], row["graph_frames"])


control = dict(controls())
assert len(control) == 6


def high(run):
    if run.endswith("_A"):
        path = source(run+".graph_edges.npz")
        expected, frames = control[run]
        assert expected == w.PINS[str(path.relative_to(BASE.parent))]
        assert np.array_equal([x["logical_time_ps"] for x in frames], w.TIMES)
        with np.load(path, allow_pickle=False) as z:
            for i in range(50, 350):
                uv = z[f"g_{i}"][:, :2].astype(np.int64)
                row = frames[i]
                yield row["logical_time_ps"], np.column_stack((uv, -np.ones_like(uv))), row["crosslayer"]["E_G"], row["lcc"]
    else:
        path = source("out_H/"+run+".npz")
        md = json.loads(source("out_H/"+run+".json").read_text())
        assert md["status"] == "H_EXACT" and md["run"] == md["common_id"]+"_H" == run
        assert md["npz"]["sha256"] == w.PINS[str(path.relative_to(BASE.parent))]
        with np.load(path, allow_pickle=False) as z:
            t, g = z["time_ps"], z["lcc"]
            assert np.array_equal(t, np.r_[0, w.TIMES]) and np.array_equal(t, z["frame_index"]*20)
            ptr, u, v = z["eg_ptr"], z["eg_u"], z["eg_v"]
            assert ptr[0] == 0 and ptr[-1] == len(u) == len(v)
            assert np.array_equal(np.diff(ptr), [r["E_G"] for r in md["crosslayer_rows"]])
            for i in range(51, 351):
                idx = slice(ptr[i], ptr[i+1])
                uv = np.column_stack((u[idx], v[idx])).astype(np.int64)
                yield t[i], np.column_stack((uv, -np.ones_like(uv))), md["crosslayer_rows"][i]["E_G"], g[i]


def one(out, model, seq, start, arm):
    label = f"{model} {seq} {start} {arm}"
    if seq == "WFD":
        n = 600
        def matches(rows):
            return [r for r in rows if (r["model"], r["packing"], r["arm"]) == (model, start, arm)]
        ref, = matches(wfd_ref)
        classes = {r["focal_class"]: int(r["class_and_edge"]) for r in matches(class_ref)}
        expected = [classes[k] for k in w.CLASSES]
        frames = wfd(model, start, arm)
    else:
        n = 1200
        run = f"{seq}_saz{start}_{arm}"
        ref, = [r for r in p0 if r["run"] == run and r["grid"] == "std" and r["window"] == "main" and float(r["lag"]) == 1]
        assert int(ref["N"]) == n and model == "adapted"
        frames = high(run)
    assert int(ref["frames"]) == 300
    counts = np.zeros(3, np.int64)
    edges = largest = 0
    max_error = 0.
    for t, (ps, graph, m, g) in zip(range(50, 350), frames, strict=True):
        assert ps == t*1000+500 and graph.shape == (m, 4), (label, t)
        u, v, a, b = graph.T
        assert np.all((0 <= u) & (u < v) & (v < n)) and len(np.unique(u*n + v)) == m
        if seq == "WFD":
            counts += np.bincount(np.r_[a,b], minlength=3)
        else:
            assert np.all(graph[:, 2:] == -1)
        adj = csr_matrix((np.ones(len(graph), np.int8), (u, v)), shape=(n,n))
        _, membership = csgraph.connected_components(adj, directed=False)
        size = int(np.bincount(membership).max())
        max_error = max(max_error, abs(size/n - float(g)))
        assert max_error < 1e-7, (label, t, size/n, g)
        largest += size
        edges += len(graph)
        values = " ".join(map(str, graph.ravel().tolist()))
        out.write(f"{label} {t} {n} {len(graph)} {values}\n")
    if seq == "WFD":
        assert counts.tolist() == expected and counts.sum() == 2*edges, label
    degree, G = 2*edges/(300*n), largest/(300*n)
    ref_d, ref_g = float(ref["degree"]), float(ref["G" if seq == "WFD" else "lcc"])
    assert abs(degree-ref_d) < 1e-10 and abs(G-ref_g) < 1e-10, label
    print(label, edges, degree, G, flush=True)
    return dict(model=model, seq=seq, start=start, arm=arm, N=n, frames=300,
                edges=edges, degree=degree, G=G, ref_degree=ref_d, ref_G=ref_g,
                max_frame_G_error=max_error, **dict(zip(w.CLASSES, counts if seq=="WFD" else ["NA"]*3)))


if __name__ == "__main__":
    with tempfile.TemporaryDirectory(dir=OUT, prefix=".extract-") as tmp:
        folder = Path(tmp)
        names = ["graphs.txt", "checks.tsv", "audit.json"]
        assert not any((OUT / name).exists() for name in names)
        with (folder / names[0]).open("x", encoding="ascii") as out:
            rows = [one(out, model, seq, s, a) for model, seq in
                    (("native","WFD"), ("adapted","WFD"), ("adapted","FFK"), ("adapted","KFF"))
                    for s in "123" for a in "AH"]
        assert len(set(pack.values())) == 3
        assert all(w.PINS[k] == sha for k,sha in previous["inputs_sha256"].items()
                   if not k.endswith(("levels.tsv", "composition.tsv")))
        with (folder / names[1]).open("x") as f:
            tab = csv.DictWriter(f, fieldnames=rows[0], delimiter="\t", lineterminator="\n")
            tab.writeheader()
            tab.writerows(rows)
        report = dict(script_sha256=digest(Path(__file__)), inputs_sha256=w.PINS,
                      outputs_sha256={name:digest(folder/name) for name in names[:2]},
                      frames=7200, runs=24, edges=sum(r["edges"] for r in rows),
                      python=sys.version, numpy=np.__version__, scipy=w.scipy.__version__,
                      MDAnalysis=w.MDAnalysis.__version__)
        (folder / names[2]).write_text(json.dumps(report, indent=2, ensure_ascii=False)+"\n")
        for name in names[::-1]:
            (folder/name).rename(OUT/name)
