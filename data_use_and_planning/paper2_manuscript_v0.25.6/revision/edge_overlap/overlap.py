"""Post hoc Fig. 1. Run with /opt/anaconda3/bin/python3 -B overlap.py.
Original 350 ns trajectories, NOT the P1 continuation. A graph edge is
undirected but is counted from both ends; the two focal site counts can differ.
No matching on degree, no restriction to partners or the largest component.
"""
import csv
import hashlib
import json
import os
from pathlib import Path
import sys

for var in "OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS VECLIB_MAXIMUM_THREADS NUMEXPR_NUM_THREADS".split():
    os.environ[var] = "1"

import MDAnalysis
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
import numpy as np
import scipy
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix, csgraph

if not __debug__:
    raise ValueError("Run without -O: all checks are required")

OUT = Path(__file__).resolve().parent
WORK = OUT.parents[2]
FIG = OUT.parents[1] / "figure_source/v024"
NAT = WORK / "paper2_P0P1_WFD_20261219"
PREP = WORK / "paper2_P1_continuation_and_packing_originals_20261217/bj1"
ORG = WORK.parent / "peptide_martini/experiment_results/extension2/document_reading/paper2_derived/ORGANIZATION_INTEGRATION_20261111"
N = 600
TIMES = np.arange(500, 350000, 1000)
MAIN = TIMES[50:]
CLASSES = ("none", "one", "shared")
PINS = {}


def pin(path, expected=None):
    with path.open("rb") as src:
        h = hashlib.file_digest(src, "sha256").hexdigest()
    assert not expected or h == expected, path
    PINS[str(path.relative_to(WORK.parent))] = h
    return path


def load(path, expected):
    return json.loads(pin(path, expected).read_text())


def table(path, expected):
    with pin(path, expected).open() as src:
        return list(csv.DictReader(src, delimiter="\t"))


def settings(model, name):
    if model == "native":
        folder = NAT / "native" / name
        mdp = folder / "production.mdp"
    else:
        recipe = "AOFF12_20261022" if name[-1] == "A" else "singleterm6_20261024"
        folder = PREP / ("second_paper_G6_" + recipe) / "runs" / ("WFD_" + name)
        mdp = folder / "production_mdout.mdp"
    meta = {}
    for line in pin(mdp).read_text().splitlines():
        line = line.split(";")[0]
        if "=" in line:
            key, val = line.split("=", 1)
            meta[key.strip()] = val.split()
    assert list(map(float, meta["ref-t"])) == [303, 303]
    assert float(meta["ref-p"][0]) == 1 and meta["pcoupltype"] == ["isotropic"]
    assert meta["pcoupl"] == ["c-rescale"] and meta["tcoupl"] == ["v-rescale"]
    gro = pin(folder / "system.gro")
    assert list(map(float, gro.read_text().splitlines()[-1].split())) == [20]*3
    molecules = pin(folder / "topol.top").read_text().split("[ molecules ]")[1]
    counts = {k:int(v) for k,v in (line.split() for line in molecules.strip().splitlines())}
    assert counts == dict(PEP_0=N, W=[53672, 53747, 53622][int(name[1])-1], NA=1323, CL=723)
    return PINS[str(gro.relative_to(WORK.parent))]


def adapted(name, records):
    """Decode accepted 1 ns residue-contact and all-bead pair arrays."""
    key = "WFD_" + name
    rec, = [x for x in records[key] if "out_cache_all" in x["path"]]
    path = pin(ORG / rec["path"], rec["sha256"])
    info = load(path.with_suffix(".json"), rec["metadata_sha256"])
    assert info["site_order"] == ["TRP1","PHE2"] and info["run"] == key
    with np.load(path, allow_pickle=False) as z:
        assert np.array_equal(z["time_ps"], TIMES)
        ep, sp = z["eg_ptr"], z["sk_ptr"]
        edges = z["eg_u"].astype(np.int64)*N + z["eg_v"]
        sites = z["sk_key"].astype(np.int64)
        shared = z["n_shared"].astype(int)
        union = z["n_site0"].astype(int) + z["n_site1"] - shared
        boxes, g = z["box_nm"], z["lcc"]
    for i in range(50, 350):
        e = edges[ep[i]:ep[i+1]]
        s = sites[sp[i]:sp[i+1]]
        xl = info["crosslayer_rows"][i]
        assert s.size == info["kernel_rows"][i]["residue_pair_count"]
        # In historical crosslayer_rows, I denotes the *undirected graph*
        # intersection, not the focal shared count in manuscript Fig. 1.
        yield TIMES[i], boxes[i], e, s, shared[i], union[i], g[i], xl["E_G"], xl["I"]


def contacts(x, b):
    # WFD 12-bead order, zero-based. W=SC1..5; F=SC1..3.
    site = np.array([-1,0,0,0,0,0,-1,1,1,1,-1,-1])
    xyz = x[:N*12].astype(float) % b
    u,v = cKDTree(xyz, boxsize=b).query_pairs(.6000000001, output_type="ndarray").T
    dx = xyz[u] - xyz[v]
    dx -= b*np.rint(dx/b)
    hit = (u//12 != v//12) & ((dx*dx).sum(axis=1) <= .60**2)
    u,v = u[hit],v[hit]
    assert (u<v).all()
    pairs = u//12*N + v//12
    order = pairs.argsort()
    starts = np.r_[0, 1+np.flatnonzero(np.diff(pairs[order]))]
    # Two disjoint contacts exist iff each side has >=2 distinct incident beads:
    # otherwise all contacts share a centre on one of the two peptides.
    def multiple(a):
        a = a[order]
        return np.minimum.reduceat(a, starts) != np.maximum.reduceat(a, starts)

    edges = pairs[order][starts[multiple(u) & multiple(v)]]
    su,sv = site[u%12],site[v%12]
    mask = (su>=0) & (sv>=0)
    rs = (u//12*2+su)*(2*N) + (v//12*2+sv)
    return edges, np.unique(rs[mask])


def native(name, audit):
    """Rebuild same-frame residue keys & disjoint graph edges from accepted grid."""
    r, = [r for r in audit["rows"] if r["name"] == name]
    path = pin(NAT / "validation/grid" / (name+".xtc"), r["grid_sha"])
    with np.load(pin(NAT / "science/native" / (name+".npz"), r["sha256"]), allow_pickle=False) as z:
        assert np.array_equal(z["t_ps"], TIMES) and z["r_nm"][1] == .60
        shared, union = z["I"][:,1], z["U"][:,1]
        assert list(z["graph_keys"][[1,-1]]) == ["G", "edges"]
        graph = z["graph"][:,1]
    with XTCFile(str(path), "r") as tr:
        assert len(tr) == 352
        for j,t in enumerate(np.r_[0, TIMES, 350000]):
            f = tr.read()
            assert f.time == t and f.step == t*50 and f.x.shape == (r["natoms"],3)
            if not 51 <= j <= 350:
                continue
            b = f.box.diagonal().astype(float)
            assert np.array_equal(f.box, np.diag(b))
            e,s = contacts(f.x,b)
            i = j - 1
            yield t,b,e,s,shared[i],union[i],graph[i,1],graph[i,-1],None


def tally(t, b, e, s, shared, union, g_ref, count_ref, overlap_ref):
    assert len(e) == count_ref and (np.diff(e)>0).all() and np.unique(s).size == len(s)
    assert b.min() > 10 and np.all(b == b[0])
    u,v = divmod(e, N)
    assert np.all((0<=u) & (u<v) & (v<N))
    graph = csr_matrix((np.ones(len(e), dtype=np.int32), (u,v)), shape=(N,N))
    _, comp = csgraph.connected_components(graph, directed=False)
    g = np.bincount(comp).max()/N
    assert abs(g-g_ref) < 1e-7
    graph = graph + graph.T
    degree = np.asarray(graph.sum(axis=1)).ravel()
    wedges = degree@(degree-1)//2
    closure = ((graph@graph).multiply(graph).sum()//2)/wedges
    # Site pairs -> unique ordered (focal, partner, focal site), then
    # classify partner by number of distinct sites on this focal peptide.
    ru,rv = divmod(s, 2*N)
    i,j = ru//2, rv//2
    assert np.all((0<=i) & (i<j) & (j<N))
    code = np.unique(np.r_[(i*N+j)*2 + ru%2, (j*N+i)*2 + rv%2])
    pairs, uses = np.unique(code//2, return_counts=True)
    assert uses.max() == 2
    U = np.bincount(pairs//N, minlength=N)
    I = np.bincount(pairs[uses==2]//N, minlength=N)
    assert np.array_equal(U,union) and np.array_equal(I,shared)
    O = np.mean(I[U>0]/U[U>0])
    edge = np.r_[e,v*N+u]
    on_edge = np.isin(pairs, edge, assume_unique=True)
    total = np.bincount(uses, minlength=3)
    both = np.bincount(uses[on_edge], minlength=3)
    total[0] = N*(N-1) - len(pairs)
    both[0] = len(edge) - on_edge.sum()
    assert np.all((both>=0) & (both<=total))
    assert both.sum()==degree.sum()==2*len(e) and total.sum()==N*(N-1)
    if overlap_ref is not None:
        assert both[1:].sum() == 2*overlap_ref
    metrics = dict(I=I.mean(),U=U.mean(),O=O,noarom=np.mean(U==0),G=g,
                   degree=degree.mean(),closure=closure)
    return total, both, metrics, b[0]


def write(filename, rows):
    with (OUT / filename).open("w", encoding="utf8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    accept = load(ORG / "ROOT_ACCEPTANCE_1A_1B_20261119.json",
                  "5b10d01a8a383f6798eb87feb40c57937e775355fcec50c7cdebcbbf1e61a7e1")
    v = "analysis_1b/ROOT_REVIEW/VERIFICATION.json"
    records = load(ORG / v, accept["bindings"][v])["array_bindings"]
    audit = load(NAT / "science/native/extraction.json",
                 "c2569176b0abc770096dfdb13220bc64427abbf84947a846c0465bbd9ec6918d")
    pin(NAT / "science/native/measure_native.py", audit["script"])
    assert load(NAT / "validation/native.json", audit["technical"])["status"] == "passed"
    levels = table(FIG / "levels.tsv", "e77643212c285bdee71b78b82fa9ac429ab3a62620d1f8cd0634138f93b13853")
    diff = table(FIG / "composition.tsv", "56fdd2a8733bea16faed85d57939a4723430ffcd2d9b3e2d46c2894fbf2d848a")
    runs, checks, summary, pack = [], {}, [], {}
    ratio_keys = ["edge_given_class_pct", "class_given_edge_pct", "degree_contribution"]
    for model in ("adapted","native"):
        for start in "123":
            for arm, k in [("A",75),("H",0)]:
                name = "r"+start+"_"+arm
                digest = settings(model, name)
                assert pack.setdefault(start, digest) == digest
                ref, = [q for q in levels if q["model"] == model and q["name"] == name]
                assert int(ref["frames"]) == 300 and float(ref["r_nm"]) == .6
                source = adapted(name, records) if model=="adapted" else native(name, audit)
                out = []
                for expected, frame in zip(MAIN, source, strict=True):
                    assert frame[0] == expected
                    out.append(tally(*frame))
                t, e, scalars, sides = zip(*out)
                total, both = np.sum(t,axis=0), np.sum(e,axis=0)
                assert total.sum() == len(MAIN)*N*(N-1)
                meta = dict(model=model, packing=start, arm=arm, coefficient=k)
                means = {key:np.mean([f[key] for f in scalars]) for key in scalars[0]}
                for key in ("I","U","O","G","noarom"):
                    assert abs(means[key]-float(ref[key])) < 1e-9, (meta,key)
                assert abs(means["I"] - total[2]/(N*300)) < 1e-12
                assert abs(means["U"] - total[1:].sum()/(N*300)) < 1e-12
                assert abs(means["degree"] - both.sum()/(N*300)) < 1e-12
                volume = np.array(sides)**3
                factor = np.mean(1000/(.602214076*volume))
                checks[model, start, arm] = dict(**meta, **means, frames=len(out),
                    mean_edge_nm=np.mean(sides), mean_volume_nm3=volume.mean(),
                    mean_WFD_mM=N*factor, mean_Na_mM=1323*factor, mean_Cl_mM=723*factor)
                for j, label in enumerate(CLASSES):
                    runs.append(dict(**meta, focal_class=label, class_count=total[j],
                        class_and_edge=both[j], class_no_edge=total[j]-both[j],
                        directed_edges=both.sum(), edge_given_class_pct=100*both[j]/total[j],
                        class_given_edge_pct=100*both[j]/both.sum(),
                        degree_contribution=both[j]/(N*len(out))))
                print(model, name, "class", total, "on edge", both, flush=True)
            for key in ("I","U","O","G","noarom","degree","closure"):
                delta = checks[model,start,"H"][key] - checks[model,start,"A"][key]
                ref, = [q for q in diff if q["model"] == model and q["packing"] == start]
                assert abs(delta-float(ref[key])) < 1e-9, (model,start,key,delta,ref[key])
        for arm, k in [("A",75), ("H",0)]:
            for label in CLASSES:
                rows = [r for r in runs if (r["model"],r["arm"],r["focal_class"])==(model,arm,label)]
                assert len(rows) == 3
                row = dict(model=model, arm=arm, coefficient=k, focal_class=label)
                for key in ratio_keys:
                    values = [r[key] for r in rows]
                    row[key] = np.mean(values)
                    row[key+"_min"], row[key+"_max"] = min(values), max(values)
                summary.append(row)
                print(model, arm, label, *(round(row[k],6) for k in ratio_keys), flush=True)
    assert len(set(pack.values())) == 3 and len(runs)==36
    write("by_packing.tsv", runs)
    write("equal_packing_means.tsv", summary)
    write("figure1_checks_and_box.tsv", list(checks.values()))
    meta = dict(python=sys.version, numpy=np.__version__, scipy=scipy.__version__,
                MDAnalysis=MDAnalysis.__version__, inputs_sha256=PINS,
                script_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                frames=3600, focal_peptide_frames=3600*N,
                directed_pair_frames=3600*N*(N-1))
    (OUT/"provenance.json").write_text(json.dumps(meta,indent=2,ensure_ascii=False)+"\n")
    print("PASS: matched 3 packings, 12 runs and 3600 frames.")


if __name__ == "__main__":
    main()
