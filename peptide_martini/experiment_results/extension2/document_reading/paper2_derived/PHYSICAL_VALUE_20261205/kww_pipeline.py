"""Library for the pure, low-concentration KWW candidate. No CLI, scheduler or writes.

The caller owns authorization and independent input/code pins. Inputs are one fresh,
verified inventory.aa()/cg() row per box. Predictions are same-frame associations.
"""
import hashlib
import json
import re
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from kww_geometry import MODELS, PHASE_DEG, BoxScore, circular_summary, common_indices, summarize_q

SITE = ["n1", "n2", "I_site", "U", "A", "O", "random_E_Jaccard"]
CG_FIELDS = ["d", "phi_a", "phi_b", "theta_BBB", *SITE]
AA_GEOM = ["d_nm", "phi_a_deg", "phi_b_deg", "theta_BBB_deg"]
D_EDGES = np.arange(31) / 10.
DELTA_EDGES = np.arange(-180, 181, 15)
CONTRASTS = [(a, b) for a, others in (("M3-A", ("M3-OFF", "AA-C", "AA-F")),
                                        ("M3-OFF", ("AA-C", "AA-F"))) for b in others]


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def signature(model, batch, rep):
    need(model in MODELS and batch in ("A", "B") and type(rep) is int and 1 <= rep <= 3,
         "invalid registered slot")
    if model.startswith("M3"):
        return f"{model}_KWW_{batch}{rep}"
    family = "candidate" if batch == "A" else "E1"
    suffix = "" if batch == "A" else "__B"
    return f"g4aa_{family}__KWW__{model.replace('-', '_')}__N32{suffix}__p{rep}"


def _resolve(root, rel):
    path = (root / rel).resolve()
    need(not Path(rel).is_absolute() and path.is_relative_to(root), "input escapes inventory root")
    return path


def _digest(h):
    obj = hashlib.sha256()
    for chunk in iter(lambda: h.read(4 << 20), b""):
        obj.update(chunk)
    h.seek(0)
    return obj.hexdigest()


def _check_digest(actual, entry):
    expected = entry["expected_sha256"]
    need(entry["verification"] == "byte_sha256" and entry["observed_sha256"] == expected
         and actual == expected, "unverified or changed input digest")


def _check_file(h, entry):
    _check_digest(_digest(h), entry)


def _pinned_json(root, entry):
    # Parse exactly the bytes rehashed, not a second open or a second read after hashing.
    raw = _resolve(root, entry["path"]).read_bytes()
    _check_digest(hashlib.sha256(raw).hexdigest(), entry)
    return json.loads(raw)


def _matches(mapping, **expected):
    need(all(mapping.get(k) == v for k, v in expected.items()), "source metadata identity/schema mismatch")


def _array(z, name, shape, dtype):
    a = z[name]
    need(a.shape == shape and a.dtype.str == dtype, "wrong shape or dtype: " + name)
    return a


def _check_sites(s):
    # Check counts BEFORE any conversion to ints; an NaN O is meaningful only if U == 0.
    counts = s[..., :5]
    need(np.isfinite(counts).all() and (counts >= 0).all() and (counts == np.floor(counts)).all(),
         "site counts must be finite nonnegative integers")
    n1, n2, shared, union, edges, overlap = np.moveaxis(s, -1, 0)
    need((shared <= np.minimum(n1, n2)).all() and (union <= 31).all()
         and np.array_equal(union, n1+n2-shared), "site union/intersection identity")
    need(((edges >= n1+n2) & (edges <= 2*(n1+n2))).all(), "inconsistent incident edge count")
    covered = union > 0
    need(np.isnan(overlap[~covered]).all() and
         np.allclose(overlap[covered], shared[covered]/union[covered], rtol=0, atol=1e-12),
         "O coverage or ratio mismatch")


def _check_keys(z, sites, indices, n):
    masks = _array(z, "partner_masks", (n, 32, 2), "<u4")
    offsets = _array(z, "residue_key_offsets", (n+1,), "<i8")
    keys = z["residue_keys"]
    need(keys.ndim == 1 and keys.dtype.str == "<i8" and offsets[0] == 0
         and offsets[-1] == len(keys) and (np.diff(offsets) >= 0).all(), "invalid site key offsets")
    # Replay same-molecule order and the original 0.60 nm M3 edge cache independently.
    for t in indices:
        k = keys[offsets[t]:offsets[t+1]]
        l, r = np.divmod(k, 64)
        u, v = l // 2, r // 2
        need(((l >= 0) & (l < r) & (u != v)).all() and len(k) == len(np.unique(k)),
             "invalid residue keys")
        expected = np.zeros((32, 2), np.uint32)
        np.bitwise_or.at(expected, (u, l % 2), np.left_shift(np.uint32(1), v.astype(np.uint32)))
        np.bitwise_or.at(expected, (v, r % 2), np.left_shift(np.uint32(1), u.astype(np.uint32)))
        m1, m2 = expected.T
        pop = lambda a: np.unpackbits(a.copy().view(np.uint8).reshape(32, 4), axis=1).sum(1)
        counts = np.stack((pop(m1), pop(m2), pop(m1 & m2), pop(m1 | m2),
                           np.bincount(np.r_[u, v], minlength=32)), axis=-1)
        need(np.array_equal(masks[t], expected) and np.array_equal(sites[t, :, :5], counts),
             "source masks/peptide order/counts disagree with residue keys")


def _check_itp(text, model):
    section = None
    atoms, terms = {}, []
    for line in text.splitlines():
        line = line.split(";")[0].strip()
        if line.startswith("["):
            section = line.strip("[] ").strip()
        elif line and not line.startswith("#"):
            f = line.split()
            if section == "atoms":
                atoms[int(f[0])] = (int(f[2]), f[3], f[4])
            if section == "dihedrals" and tuple(map(int, f[:4])) in ((2,1,4,5), (5,4,10,11)):
                terms.append((tuple(map(int, f[:4])), int(f[4]), *map(float, f[5:])))
    names = {2:(1,"LYS","SC1"), 1:(1,"LYS","BB"), 4:(2,"TRP","BB"),
             5:(2,"TRP","SC1"), 10:(3,"TRP","BB"), 11:(3,"TRP","SC1")}
    k = 75. if model == "M3-A" else 0.
    need(all(atoms.get(i) == val for i, val in names.items()) and sorted(terms) ==
         [((2,1,4,5),1,9.2,k,1.), ((5,4,10,11),1,16.5,k,1.)], "KWW topology/term mismatch")


@dataclass(frozen=True)
class Box:
    run_id: str
    model: str
    batch: str
    packing: int
    parent: str
    sha256: str
    d: np.ndarray
    phi_a: np.ndarray
    phi_b: np.ndarray
    y: np.ndarray
    u_zero: np.ndarray


def decode_box(root, row):
    """Consume an INVENTORY ROW, not an unbound archive. Only the 290 common instants leave here."""
    root = Path(root).resolve()
    model, batch, rep = row["configuration"], row["batch"], row["replicate"]
    rid = signature(model, batch, rep)
    aa = model.startswith("AA")
    _matches(row, run_id=rid, cohort="KWW_AA" if aa else "KWW_CG")
    entries = row["inputs"]
    need(len(entries) == 3, "incomplete input registry")
    payload = entries[0]
    path = _resolve(root, payload["path"])
    need(path.parts[-2:] == (rid, "SAMPLED_EVENTS.npz" if aa else "PEPTIDE_FRAMES.npz"),
         "run/payload path mismatch")
    if aa:
        _matches(row, nominal_peptide_mM=147, measured_geometry_fields=AA_GEOM)
        need(_resolve(root, entries[1]["path"]) == path.with_name("RUN_EVENTS.json"), "run metadata path")
        events, source = [_pinned_json(root, e) for e in entries[1:]]
        _matches(events["run"], run_id=rid, sequence="KWW", batch=batch, packing_id=rep, aa_model=model)
        _matches(events, sampled_payload_sha256=payload["expected_sha256"],
                 source_index_sha256=entries[2]["expected_sha256"], sample_count_regression_exact=True)
        _matches(source["source_identity"], run_id=rid, sequence="KWW", configuration=model, n_peptides=32)
        _matches(source["fields"], geometry=AA_GEOM, site=SITE)
        need("M3" in source["mapping_models"] and .6 in source["contact_cutoffs_nm"], "missing mapped source")
        parent = rid
    else:
        _matches(row, fields=CG_FIELDS)
        technical = {_resolve(root, e["path"]):e for e in entries[1:]}
        source_path, result_path = _resolve(root, row["source_metadata"]), path.with_name("RESULT.json")
        need(len(technical) == 2 and set(technical) == {source_path, result_path},
             "CG source/result metadata path binding")
        sources, result = (_pinned_json(root, technical[p]) for p in (source_path, result_path))
        source_row, = [x for x in sources["rows"] if x["run_id"] == rid]
        build, itp = source_row["build"], source_row["itp"]
        for item in (build, itp):
            need(hashlib.sha256(item["text"].encode()).hexdigest() == item["sha256"], "source text digest")
        meta = json.loads(build["text"])
        _matches(meta, run_id=rid, model="M3", configuration=model, sequence="KWW", batch=batch, replicate=rep,
                 common_system_sha256=row["common_packed_system_sha256"])
        need(meta["physical"]["concentration_in_tolerance"] is True
             and meta["topology"]["molecule_counts"]["PEP_0"] == 32, "wrong pure box")
        _check_itp(itp["text"], model)
        parent = meta["common_system_sha256"]
        need(re.fullmatch("[a-f0-9]{64}", parent), "invalid parent digest")
        _matches(result, run_id=rid, batch=batch, replicate=rep, sequence="KWW", configuration=model,
                 fields=CG_FIELDS, NPZ_sha256=payload["expected_sha256"],
                 source_row_sha256=hashlib.sha256(json.dumps(source_row, sort_keys=True).encode()).hexdigest())

    n = 2901 if aa else 600
    with path.open("rb") as h:
        _check_file(h, payload)
        with np.load(h, allow_pickle=False) as z:
            need(len(z.files) == len(set(z.files)), "duplicate array key")
            ix = common_indices(_array(z, "time_ps", (n,), "<f8"), "AA" if aa else "CG")
            if aa:
                geom = _array(z, "M3_geometry", (n,32,4), "<f8")
                sites = _array(z, "source_sites_six_fields", (n,32,6), "<f8")
                _check_keys(z, sites, ix, n)
            else:
                need(_array(z, "fields", (11,), "<U16").tolist() == CG_FIELDS, "CG field order")
                val = _array(z, "values", (n,32,11), "<f8")
                geom, sites = val[..., :4], val[..., 4:10]
            need(np.isfinite(geom).all() and (geom[..., 0] >= 0).all() and
                 (abs(geom[..., 1:3]) <= 180).all() and
                 ((geom[..., 3] >= 0) & (geom[..., 3] <= 180)).all(), "geometry range/nonfinite")
            _check_sites(sites)
            return Box(rid, model, batch, rep, parent, payload["expected_sha256"],
                       *(geom[ix, :, k] for k in range(3)), sites[ix, :, 2] > 0, sites[ix, :, 3] == 0)


def _validate_panel(boxes):
    need(len(boxes) == 24 and len({r.sha256 for r in boxes}) == 24, "missing/reused panel payload")
    for r in boxes:
        need(signature(r.model, r.batch, r.packing) == r.run_id, "slot identity")
        need(re.fullmatch("[a-f0-9]{64}", r.sha256) and r.parent and
             (r.parent == r.run_id if r.model.startswith("AA") else re.fullmatch("[a-f0-9]{64}", r.parent)),
             "invalid source or parent identity")
        need(all(a.shape == (290, 32) for a in (r.d, r.phi_a, r.phi_b, r.y, r.u_zero)),
             "common window shape")
        need(np.isfinite(r.d).all() and (r.d >= 0).all()
             and r.y.dtype == r.u_zero.dtype == bool and not (r.y & r.u_zero).any(), "invalid common data")
    # This routine validates exact arm/batch/packing completeness and physical parent sharing.
    summarize_q([BoxScore(r.model, r.batch, r.packing, r.parent, 0.) for r in boxes])


def _mean(arr):
    return float(np.mean(arr))


def _delta(phi, angle):
    return (phi - (PHASE_DEG[angle] - 180.) + 180.) % 360. - 180.


def _diffs(arm):
    return {a+" minus "+b: arm[a]-arm[b] for a, b in CONTRASTS}


def _geometry(boxes, parents):
    by_run = {}
    for r in boxes:
        record = {"model":r.model, "batch":r.batch, "packing":r.packing, "parent":r.parent,
                  "npz_sha256":r.sha256, "n":r.d.size, "u_zero_n":int(r.u_zero.sum()),
                  "u_zero_fraction":_mean(r.u_zero), "Y_n":int(r.y.sum()), "Y_fraction":_mean(r.y)}
        for angle in PHASE_DEG:
            phi = getattr(r, angle)
            q, R = circular_summary(phi, angle)
            record[angle] = {"q":q, "R":R, "relative_counts":np.histogram(_delta(phi, angle), DELTA_EDGES)[0].tolist()}
        by_run[r.run_id] = record

    def means(angle, metric, omit=None):
        batch = {b:{m:_mean([by_run[r.run_id][angle][metric] for r in boxes
                            if (r.batch, r.model) == (b, m) and r.parent != omit]) for m in MODELS}
                 for b in "AB"}
        arm = {m:(batch["A"][m]+batch["B"][m])/2 for m in MODELS}
        return batch, arm

    out = {"boxes":by_run, "relative_edges_deg":DELTA_EDGES.tolist(), "q_unit":"fraction",
           "contrast_unit":"fraction difference (multiply by 100 for percentage points)",
           "arm_u_zero_fraction":{m:_mean([_mean(r.u_zero) for r in boxes if r.model == m]) for m in MODELS}}
    select = lambda arms: (arms["phi_b"]["M3-A"]-arms["phi_b"]["M3-OFF"]
                           -arms["phi_a"]["M3-A"]+arms["phi_a"]["M3-OFF"])
    for angle in PHASE_DEG:
        bq, aq = means(angle, "q")
        br, ar = means(angle, "R")
        drops = {p:_diffs(means(angle, "q", p)[1]) for p in parents}
        diffs = _diffs(aq)
        out[angle] = {"q":aq, "q_by_batch":bq, "R":ar, "R_by_batch":br, "contrasts":diffs,
                      "q_box_range":{m:[op(by_run[r.run_id][angle]["q"] for r in boxes if r.model == m)
                                        for op in (min,max)] for m in MODELS},
                      "contrasts_by_batch":{b:_diffs(bq[b]) for b in "AB"},
                      "leave_one_parent":drops,
                      "leave_one_parent_range":{k:[op(v[k] for v in drops.values()) for op in (min,max)]
                                                for k in diffs}}
    out["selectivity_q_b_minus_a"] = {
        "all":select({ang:out[ang]["q"] for ang in PHASE_DEG}),
        "batch":{b:select({ang:out[ang]["q_by_batch"][b] for ang in PHASE_DEG}) for b in "AB"},
        "leave_one_parent":{p:select({ang:means(ang,"q",p)[1] for ang in PHASE_DEG}) for p in parents}}
    return out


@dataclass
class _Cells:
    run_id: str
    model: str
    batch: str
    parent: str
    n: np.ndarray        # d bin × in/out; bin 30 is out-of-range
    pos: np.ndarray      # same-frame integer number with Y == 1
    times: np.ndarray    # number of distinct occupied time points, not peptide-frames


def _cells(r):
    d_bin = np.searchsorted(D_EDGES, r.d, side="right") - 1
    inside = abs(_delta(r.phi_b, "phi_b")) <= 30.
    cell = d_bin*2 + inside
    n = np.bincount(cell.ravel(), minlength=62).reshape(31, 2)
    pos = np.bincount(cell[r.y], minlength=62).reshape(31, 2)
    present = np.zeros((len(cell), 62), dtype=bool)
    present[np.arange(len(cell))[:,None], cell] = True
    return _Cells(r.run_id, r.model, r.batch, r.parent, n, pos, present.sum(0).reshape(31,2))


def _train(rows, min_times, min_train_boxes):
    eligible = {m:np.sum([(r.times[:30] >= min_times).all(axis=1) for r in rows if r.model == m],
                         axis=0) for m in MODELS}
    keep = np.logical_and.reduce([v >= min_train_boxes for v in eligible.values()])
    usable = np.flatnonzero(keep)
    def estimate(conditioned):
        groups = []
        for model in MODELS:
            fits = []
            for r in rows:
                if r.model != model:
                    continue
                count, pos = r.n[usable], r.pos[usable]
                if not conditioned:
                    count, pos = count.sum(1, keepdims=True), pos.sum(1, keepdims=True)
                fits.append(np.divide(pos, count, where=count > 0, out=np.full(count.shape,np.nan)))
            # All arm/cells on training support have observations; absent box/cells are not fitted as 0.
            groups.append(np.nanmean(fits, axis=0))
        return np.mean(groups, axis=0)
    return usable, eligible, estimate(False), estimate(True)


def _ratio(pos, n):
    return float(pos/n) if n else None


def _fold(cells, test, gates, detail):
    min_times, min_train_boxes, min_test_boxes, min_retained = gates
    train = [r for r in cells if r.batch != test]
    held = [r for r in cells if r.batch == test]
    bins, eligible, p0, p1 = _train(train, min_times, min_train_boxes)
    retained = np.zeros(31, dtype=bool)
    retained[bins] = True
    by_box = {}
    for r in held:
        n, pos = r.n[bins], r.pos[bins]
        nk, pk = int(n.sum()), int(pos.sum())
        na, pa = int(r.n.sum()), int(r.pos.sum())
        diag = {"total_n":na, "retained_n":nk, "retained_mass":nk/na,
                "Y_all_n":pa, "Y_all":pa/na, "Y_retained_n":pk, "Y_retained":_ratio(pk, nk),
                "all_out_in":r.n.sum(0).tolist(), "retained_out_in":n.sum(0).tolist(),
                "removed_by_d_bin":np.where(retained, 0, r.n.sum(1)).tolist()}
        def brier(p):
            # Exact sum of per-peptide-frame squared residuals for binary labels; same n in M0/M1.
            return _ratio(np.sum(pos*(1-p)**2+(n-pos)*p**2), nk)
        diag["Brier_M0"], diag["Brier_M1"] = brier(p0), brier(p1)
        diag["gain"] = diag["Brier_M0"]-diag["Brier_M1"] if nk else None
        by_box[r.run_id] = diag
    arms, passed = {}, True
    for model in MODELS:
        group = [by_box[r.run_id] for r in held if r.model == model]
        scored = [q for q in group if q["retained_n"]]
        nk, na = (sum(q[key] for q in group) for key in ("retained_n","total_n"))
        pk, pa = (sum(q[key] for q in group) for key in ("Y_retained_n","Y_all_n"))
        mass = nk/na
        passed_here = len(scored) >= min_test_boxes and mass >= min_retained
        passed &= passed_here
        arms[model] = {"test_gate_met":passed_here, "boxes_with_support":len(scored), "total_boxes":len(group),
                       "retained_n":nk, "total_n":na, "retained_mass":mass, "Y_all":pa/na,
                       "Y_retained":_ratio(pk,nk), "Y_all_n":pa, "Y_retained_n":pk,
                       "all_out_in":np.sum([q["all_out_in"] for q in group],axis=0).tolist(),
                       "retained_out_in":np.sum([q["retained_out_in"] for q in group],axis=0).tolist(),
                       "removed_by_d_bin":np.sum([q["removed_by_d_bin"] for q in group],axis=0).tolist(),
                       **{key:_mean([q[key] for q in scored]) if scored else None
                          for key in ("Brier_M0","Brier_M1","gain")}}
    # Fold gate applies to the four-configuration comparison. No numeric partial fold substitute.
    if not passed:
        for r in (*arms.values(), *by_box.values()):
            r.update(Brier_M0=None, Brier_M1=None, gain=None)
    metrics = {k: _mean([a[k] for a in arms.values()]) if passed else None
               for k in ("Brier_M0","Brier_M1","gain")}
    out = {"train_batch":"B" if test == "A" else "A", "test_batch":test,
           "status":"SCORABLE" if passed else "INSUFFICIENT_SUPPORT", "supported_d_bins":bins.tolist(),
           **metrics, "arm_gain":{m:a["gain"] for m,a in arms.items()}}
    if detail:
        out.update(boxes=by_box, arms=arms, eligible_training_boxes={m:x.tolist() for m,x in eligible.items()},
                   training_M0_on_supported_bins=p0[:,0].tolist(), training_M1_out_in=p1.tolist())
    return out


def _pooled(folds):
    ok = all(f["status"] == "SCORABLE" for f in folds)
    return {"both_folds_scorable":ok,
            "gain":_mean([f["gain"] for f in folds]) if ok else None,
            "arm_gain":{m:_mean([f["arm_gain"][m] for f in folds]) if ok else None for m in MODELS}}


def analyze_panel(boxes, *, min_times=10, min_train_boxes=2, min_test_boxes=2, min_retained=.5):
    """Pure computation, JSON-safe. No automatic scientific decision or invented precision line.

    Fits divide each arm's weight equally over contributing boxes within each cell.
    Fold scoring divides weight equally over arms and represented boxes; retained mass
    and prevalences are explicit peptide-frame counts. Leave-one removes a CG pair
    together and refits the support/predictors using only the remaining training boxes.
    """
    boxes = tuple(boxes)
    _validate_panel(boxes)
    need(all(type(k) is int and 1 <= k <= hi for k, hi in ((min_times,290),(min_train_boxes,3),
             (min_test_boxes,3))) and np.isfinite(min_retained) and 0 < min_retained <= 1,
         "invalid support gates")
    gates = min_times, min_train_boxes, min_test_boxes, min_retained
    parents = sorted({r.parent for r in boxes})
    geom = _geometry(boxes, parents)
    cells = [_cells(r) for r in boxes]
    folds = [_fold(cells, b, gates, True) for b in "AB"]
    drop = {}
    for parent in parents:
        sub = [r for r in cells if r.parent != parent]
        ff = [_fold(sub,b,gates,False) for b in "AB"]
        drop[parent] = {"folds":ff, **_pooled(ff)}
    return {"design":"KWW low pure N32", "model_order":list(MODELS), "frames_per_box":290,
            "time_ps":{"first":10500,"last":299500,"step":1000}, "units":{"angles":"deg","distance":"nm"},
            "geometry":geom, "partner":{"features_M0":"d_bin", "features_M1":"d_bin, phi_b_inside_well",
            "d_bin_edges_nm":D_EDGES.tolist(), "removed_bin_index_30":"d >= 3.0 nm",
            "support_gates":dict(min_times=min_times, min_train_boxes=min_train_boxes,
                                 min_test_boxes=min_test_boxes, min_retained=min_retained),
            "folds":folds, **_pooled(folds), "leave_one_parent":drop},
            "inference":"descriptive and parent-deletion sensitivity; no CI, equivalence or automatic claim"}
