"""Contacts, clusters, ring geometry and probe paths of 600 KWW peptides (15 beads each)."""
import csv, ctypes as ct, os, sys
from pathlib import Path
from tempfile import TemporaryDirectory

for name in "OPENBLAS_NUM_THREADS OMP_NUM_THREADS MKL_NUM_THREADS VECLIB_MAXIMUM_THREADS".split():
    os.environ[name] = "1"

from MDAnalysis.lib.formats.libmdaxdr import XTCFile
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "paper2_cluster_contact_reanalysis_20261222/source/analysis"))
from cluster_contacts import one as follow_contacts

N, NB = 600, 15
SITE = np.array([-1]*4+[0]*5+[-1]+[1]*5)
TARGET = (np.arange(N)[:, None]*NB + np.flatnonzero(SITE >= 0)).ravel().astype(np.int32)
DELTA_I, DELTA_J = np.triu_indices(5, 1)


def need(ok, label):
    if not ok:
        raise ValueError(label)


def mic(delta, box):
    return delta - box * np.rint(delta / box)


def center(sites, box):
    whole = sites[:, :1] + mic(sites - sites[:, :1], box)
    pairs = whole[:, DELTA_I] - whole[:, DELTA_J]
    need((np.einsum("ijk,ijk->ij", pairs, pairs) < 1).all(), "ring diameter >= 1 nm")
    return whole.mean(axis=1)


def geometry(x, box):
    diff = center(x[:, 10:15], box) - center(x[:, 4:9], box)
    disp = mic(np.stack([diff, x[:, 12] - x[:, 6]]), box)
    distances = np.linalg.norm(disp, axis=-1)
    need((distances < 3).all() and (np.abs(disp) < box / 4).all(), "bad center distance")
    a, b, c = mic(np.diff(x[:, [4, 3, 9, 10]], axis=1), box).transpose(1, 0, 2)
    n1, n2 = np.cross(a, b), np.cross(b, c)
    for normal in (n1, n2):
        need((np.linalg.norm(normal, axis=1) > 1e-10).all(), "undefined 5-4-10-11 torsion")
    dot = np.einsum("ij,ij->i", n1, n2)
    cross = np.einsum("ij,ij->i", np.cross(n1, n2), b) / np.linalg.norm(b, axis=1)
    degrees = np.degrees(np.arctan2(cross, dot))
    return distances[0], distances[1], np.where(degrees == 180, -180., degrees)


def network(x, b):
    w = x % b
    u, v = cKDTree(w, boxsize=b).query_pairs(.6000000001, output_type="ndarray").T
    d = w[u]-w[v]
    d -= b*np.rint(d/b)
    keep = (u//NB != v//NB) & ((d*d).sum(1) <= .36)
    u, v = u[keep], v[keep]
    need(len(u) and (u < v).all(), "empty or unordered graph")
    pair = u//NB*N + v//NB
    order = pair.argsort()
    keys = pair[order]
    first = np.r_[0, np.flatnonzero(np.diff(keys))+1]

    def multi(indices):
        vals = indices[order]
        return np.maximum.reduceat(vals, first) != np.minimum.reduceat(vals, first)

    a, c = divmod(keys[first[multi(u) & multi(v)]], N)
    graph = csr_matrix((np.ones(len(a), np.int32), (a, c)), shape=(N, N))
    nc, lab = connected_components(graph, directed=False)
    sizes = np.sort(np.bincount(lab))[::-1]
    need(nc == len(sizes) and sizes.sum() == N, "component mass")
    su, sv = SITE[u % NB], SITE[v % NB]
    rr = (su >= 0) & (sv >= 0)
    code = np.unique(np.r_[2*pair[rr]+su[rr], 2*(v[rr]//NB*N+u[rr]//NB)+sv[rr]])
    mol, count = np.unique(code//2, return_counts=True)
    site = np.bincount((code//(2*N))*2+code % 2, minlength=N*2).reshape(N, 2)
    U = np.bincount(mol//N, minlength=N)
    I = np.bincount(mol[count == 2]//N, minlength=N)
    cov = U > 0
    need(np.array_equal(U+I, site.sum(1)) and (I <= site.min(1)).all()
         and U.sum() % 2 == 0 and cov.any(), "aromatic lists")
    return dict(W2=site[:, 0].mean(), W3=site[:, 1].mean(), L=site.sum()/N, I=I.mean(),
                U=U.mean(), one=(U-I).mean(), coverage=100*cov.mean(), O=100*(I[cov]/U[cov]).mean(),
                degree=2*len(a)/N, G=100*sizes[0]/N, second=100*sizes[1]/N if nc > 1 else 0.,
                components=nc, isolated=100*(sizes == 1).sum()/N,
                ge60=100*sizes[sizes >= 60].sum()/N), sizes


def contacts(x, box, cuts):
    w = x % box
    w[w >= box] = 0
    u, v = cKDTree(w, boxsize=box).query_pairs(max(cuts)+1e-10, output_type="ndarray").T
    cross = u//NB != v//NB
    u, v = u[cross], v[cross]
    need(np.all(u < v), "pair order")
    d = w[u]-w[v]
    d -= box*np.rint(d/box)
    d2 = (d*d).sum(1)
    pair = u//NB*N + v//NB
    order = pair.argsort()
    for cut in cuts:
        idx = order[d2[order] <= cut*cut]
        key, a, b = pair[idx], u[idx], v[idx]
        need(len(key), "no intermolecular contacts")
        first = np.r_[0, np.flatnonzero(np.diff(key))+1]
        # Matching size >=2 iff each side uses >=2 distinct beads.
        def multi(z):
            return np.maximum.reduceat(z, first) != np.minimum.reduceat(z, first)
        edges = np.column_stack(divmod(key[first[multi(a) & multi(b)]], N))
        graph = csr_matrix((np.ones(len(edges), np.int32), tuple(edges.T)), shape=(N, N))
        _, labels = connected_components(graph, directed=False)
        sizes = np.bincount(labels)
        sa, sb = SITE[a % NB], SITE[b % NB]
        both = (sa >= 0) & (sb >= 0)
        # Directed (focal molecule, partner molecule, focal site) keys.
        z = np.unique(np.r_[key[both]*2+sa[both], (b[both]//NB*N+a[both]//NB)*2+sb[both]])
        pairs, count = np.unique(z//2, return_counts=True)
        U = np.bincount(pairs//N, minlength=N)
        I = np.bincount(pairs[count == 2]//N, minlength=N)
        sites = np.bincount(z//(2*N)*2+z%2, minlength=N*2).reshape(N, 2)
        active = U > 0
        need(active.any() and U.sum()%2 == 0 and np.array_equal(sites.sum(1), U+I)
              and (I <= sites.min(1)).all(), "partner balance")
        stats = dict(G_count=int(sizes.max()), linked_count=int(N-(sizes == 1).sum()),
                     U_count=int(U.sum()), I_count=int(I.sum()), W2_count=int(sites[:, 0].sum()),
                     W3_count=int(sites[:, 1].sum()), covered_count=int(active.sum()),
                     O_pct=float(100*(I[active]/U[active]).mean()), edges=len(edges))
        yield cut, stats, labels, edges


def event_summary(risk,con,tog,minimum):
    risk=risk[(risk[:,4]>10)&(risk[:,1]>=minimum/N-1e-8)]
    q=tog[(con[:,3]>10)&(con[:,1]>=minimum/N-1e-8),:20]
    full=q[np.isfinite(q).all(1)]
    need(int(risk[:,3].sum())==len(q),'event inventory')
    return dict(minimum=minimum,opportunities=len(risk),contacts=len(q),
                per1000=1000*len(q)/len(risk) if len(risk) else np.nan,complete=len(full),
                kept_pct=100*float(full.mean(1).mean()) if len(full) else np.nan)


def events(tags, labels, edges):
    out, detail = [], []
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/f"KWW_slo{tags['packing']}_{tags['arm']}.npz"
        np.savez(path, time=np.arange(350)+.5, label=np.asarray(labels),
                 edge=np.concatenate(edges), offset=np.cumsum([0]+list(map(len, edges))))
        for minimum in (30, 6):
            _, risk, con, tog, _, _ = follow_contacts((str(path), str(minimum)+"p"))
            values = event_summary(risk, con, tog, minimum)
            out.append(dict(**tags, cut_nm=.60, **values))
            # Same risk, event and 20-point inventories whether 30p direct or filtered from 6p.
            r30 = (risk[:, 4] > 10) & (risk[:, 1] >= 30/N-1e-8)
            c30 = (con[:, 3] > 10) & (con[:, 1] >= 30/N-1e-8)
            filtered = (risk[r30], con[c30], tog[c30, :20])
            if minimum == 30:
                direct = filtered
            else:
                need(all(np.array_equal(a, b, equal_nan=True) for a, b in zip(direct, filtered)),
                      (tags["uid"], "30p vs 6p inventory"))
            for row, q in zip(con, tog):
                if row[3] <= 10:
                    continue
                keep = q[:20]
                detail.append(dict(**tags, cut_nm=.60, minimum=minimum, contact_ns=row[0],
                                   smaller=round(row[1]*N), larger=round(row[2]*N), apart=int(row[3]),
                                   complete=int(np.isfinite(keep).all()),
                                   **{f"S{j}": v for j, v in enumerate(keep)}))
    return out, detail


def audit_ray(x, b, target, u, r):
    hits = []
    for probe in (r[:1], r):
        v = x[None, :, :]-x[target]-probe[:, None, :]-.55*u
        v -= b*np.rint(v/b)
        v -= np.clip(v@u, 0, .5)[..., None]*u
        dist = np.linalg.norm(v, axis=-1)
        i = int(target)//NB*NB
        for low in (dist[:, i:i+NB].min(), dist.min()):
            hits.append(sum(low >= t for t in (.35, .40, .45)))
    return hits


def probes(x, b, j, tags):
    rows = []
    for key in ("WFD", "KWW"):
        u, r = library[key+"_u"][j], library[key+"_r"][j]
        out = np.empty((len(TARGET), 48, 4), np.uint8)
        arrays = (x, b, TARGET, u, r, out)
        need(all(a.flags.c_contiguous and a.flags.aligned for a in arrays), "kernel layout")
        kernel(len(x), len(TARGET), 48, NB, r.shape[1], *(a.ctypes.data for a in arrays))
        s, a, ps, pa = out.transpose(2, 0, 1)
        need(s.max() <= 3 and (s >= a).all() and (s >= ps).all() and (a >= pa).all()
             and (ps >= pa).all(), "nesting")
        if key == "WFD":
            anchors = out[:, :, :2].copy()
        else:
            need(np.array_equal(out[:, :, :2], anchors), "different bead outcomes")
        if j in (0, 15, 29):
            idx = {0: 0, 15: 2000, 29: -1}[j]
            for ray in (1, 18, 34, 47):
                need(np.array_equal(out[idx, ray], audit_ray(x, b, TARGET[idx], u[ray], r[ray])),
                     f"{tags} {key} path check")
        for col, label in ((0, "bead"), (2, key)):
            if key == "KWW" and col == 0:
                continue
            hits = np.array([np.bincount(out[:, :, c].ravel(), minlength=4)
                             for c in (col, col+1)])[:, 1:]
            for cut, (s, a) in zip((.45, .40, .35), hits[:, ::-1].cumsum(1).T):
                rows.append(dict(**tags, probe=label, cut_nm=cut, trials=len(TARGET)*48,
                                 s=int(s), a=int(a)))
    return rows


def load_probes(source, lib):
    global library, kernel
    with np.load(source, allow_pickle=False) as z:
        library = {k: np.require(z[k], dtype="d", requirements=["C", "A"]) for k in z}
    need(np.array_equal(library["WFD_u"], library["KWW_u"]), "unequal directions")
    for key, nb in (("WFD", 12), ("KWW", 15)):
        u, r = library[key+"_u"], library[key+"_r"]
        need(u.shape == (30, 48, 3) and r.shape == (30, 48, nb, 3)
             and np.allclose(np.linalg.norm(u, axis=-1), 1) and not np.any(r[:, :, 0])
             and np.linalg.norm(r, axis=-1).max()+1.5 < 5, key+" library")
    kernel = ct.CDLL(str(lib)).run
    kernel.argtypes = [ct.c_int]*5 + [ct.c_void_p]*6
    kernel.restype = None
