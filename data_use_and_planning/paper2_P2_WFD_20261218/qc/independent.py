"""Offline P2a cross-check. No imports of the primary reader, no assembly observables.

python3 -B independent.py --self-test
python3 -B independent.py --root DIR --geometry DIR/geometry.json --out DIR
"""
import argparse
import hashlib
import json
import os
from pathlib import Path

for key in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"

import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile

ARMS = [f"p{p}_k{k}_{b}" for p in (1, 2) for k in (5, 25) for b in ("N", "F")]
REST = {"N": .80, "F": .95}
Q = [.01, .05, .25, .50, .75, .95, .99]
WINDOWS = {"(5,15]": slice(251, 751), "(15,25]": slice(751, 1251), "(5,25]": slice(251, 1251)}
EDGES = np.arange(301) / 100
PHI = np.arange(-180, 181, 15)
ATOL = 1e-10


def require(value, message):
    if not value:
        raise ValueError(message)


# Exact P1 functions archived here to keep offline replay independent of workspace layout.
# frozen_counts_source.py:75-97
def site_center_distances(xyz, box, n_molecules, site_counts):
    """Distance between the two aromatic residues' equal-weight site centres within each peptide."""
    n = int(n_molecules); s0, s1 = (int(site_counts[0]), int(site_counts[1])); total = s0 + s1
    xyz = np.asarray(xyz, dtype=float); box = np.asarray(box, dtype=float)
    require(xyz.shape == (n * total, 3), "site_coordinate_shape")
    per = xyz.reshape(n, total, 3)
    centers = np.empty((n, 2, 3), dtype=float)
    for k, (a, b) in enumerate(((0, s0), (s0, total))):
        sites = per[:, a:b, :]
        delta = sites - sites[:, :1, :]
        delta -= box * np.round(delta / box)
        unwrapped = sites[:, :1, :] + delta
        pair_delta = unwrapped[:, :, None, :] - unwrapped[:, None, :, :]
        diameter = np.linalg.norm(pair_delta, axis=-1).max(axis=(1, 2))
        require((diameter < 1.0).all(), "aromatic_site_group_diameter_ge_1nm")
        require((np.abs(pair_delta) < box / 4).all(), "aromatic_site_group_not_small_relative_to_box")
        centers[:, k, :] = unwrapped.mean(axis=1)
    displacement = centers[:, 1] - centers[:, 0]
    displacement -= box * np.round(displacement / box)
    distances = np.linalg.norm(displacement, axis=1)
    require((distances < 3.0).all(), "aromatic_center_distance_ge_3nm")
    require((np.abs(displacement) < box / 4).all(), "aromatic_center_not_small_relative_to_box")
    return distances


# org_arrays_extract.py:98-108
def dihedrals_deg(np, per, box, quads):
    out = np.empty((per.shape[0], len(quads)), dtype=np.float64)
    for q, (i, j, k, l) in enumerate(quads):
        def mic(v):
            return v - box * np.round(v / box)
        b1, b2, b3 = mic(per[:, j] - per[:, i]), mic(per[:, k] - per[:, j]), mic(per[:, l] - per[:, k])
        n1, n2 = np.cross(b1, b2), np.cross(b2, b3)
        x = np.einsum('ij,ij->i', n1, n2)
        y = np.einsum('ij,ij->i', np.cross(n1, n2), b2) / np.linalg.norm(b2, axis=1)
        out[:, q] = np.degrees(np.arctan2(y, x))
    return out


def measure(per, lengths):
    # Reconstruct F13 with W atom 4 (TRP SC3, zero-mass) as the periodic origin.
    # This is independent of the P1 five-site averaging route below.
    def relative(indices):
        delta = per[:, indices] - per[:, 3:4]
        return delta - np.floor(delta / lengths + .5) * lengths

    d4 = np.linalg.norm(relative([7, 8, 9]).mean(axis=1), axis=1)
    w4_error = np.linalg.norm(relative([1, 2, 4, 5]).mean(axis=1), axis=1)
    sites = per[:, [1, 2, 3, 4, 5, 7, 8, 9]].reshape(-1, 3)
    d5 = site_center_distances(sites, lengths, len(per), (5, 3))
    angle = dihedrals_deg(np, per, lengths, [(1, 0, 6, 7)])[:, 0]
    angle[angle == 180] = -180
    return d4, d5, angle, w4_error


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for part in iter(lambda: f.read(1024 * 1024), b""):
            h.update(part)
    return h.hexdigest()


def read(path, expected_sha, n=1251):
    stamp = path.stat()
    require(sha(path) == expected_sha, f"{path}: XTC digest does not match geometry report")
    arrays = np.empty((4, n, 600))
    sides = np.empty((n, 3))
    with XTCFile(str(path), "r") as xtc:
        for i in range(n):
            frame = xtc.read()
            require(frame.step == 1000 * i and frame.time == 20 * i and frame.prec == 1000.,
                    f"{path}: step, time or precision at frame {i}")
            require(frame.x.shape == (7200, 3) and np.isfinite(frame.x).all(), f"{path}: coordinates")
            sides[i] = frame.box.diagonal()
            require(np.array_equal(frame.box, np.diag(sides[i])) and np.isfinite(sides[i]).all()
                    and sides[i].min() > 10, f"{path}: box")
            arrays[:, i] = measure(frame.x.astype(float).reshape(600, 12, 3), sides[i])
        require(xtc._bytes_tell() == stamp.st_size, f"{path}: extra data")
    now = path.stat()
    require(stamp.st_ino == now.st_ino and stamp.st_mtime_ns == now.st_mtime_ns and
            stamp.st_size == now.st_size and np.isfinite(arrays).all(), f"{path}: changed or invalid")
    return arrays, dict(natoms=7200, frames=n, step_stride=1000, start_ps=0, end_ps=20*(n-1),
                        stride_ps=20, min_box_nm=sides.min(0).tolist(), max_box_nm=sides.max(0).tolist(),
                        sha256=expected_sha)


def count(values, edges):
    b = np.searchsorted(edges, values.ravel(), side="right") - 1
    require(b.min() >= 0 and b.max() < len(edges)-1, "value outside histogram")
    return np.bincount(b, minlength=len(edges)-1).tolist()


def summarize(d, phi, limits, rest):
    dr = d - rest
    force = -8000 * dr
    harmonic = dict(r0_nm=rest, abs_offset_gt_0p10_nm_fraction=float(
        np.mean((d < round(rest - .1, 2)) | (d > round(rest + .1, 2)))))
    for name, unit, x in (("energy", "kj_mol", -.5 * dr * force),
                          ("abs_force", "kj_mol_nm", np.abs(force)),
                          ("radial_force", "kj_mol_nm", force)):
        harmonic[f"{name}_mean_{unit}"] = float(x.mean())
        harmonic[f"{name}_p99_{unit}"] = float(np.percentile(x, 99))
    # The closed +/-30-degree interval straddles the angular seam.
    angle_in = (phi >= 162.3) | (phi <= -137.7)
    return dict(frames=d.shape[0], n_peptide_frames=d.size, d_mean_nm=float(d.mean()),
                d_quantiles_nm=np.percentile(d, np.array(Q)*100).tolist(),
                target_fraction=float(np.mean((d >= limits[0]) & (d <= limits[1]))),
                phi_within_30deg_fraction=float(angle_in.mean()),
                d_counts=count(d, EDGES), phi_counts=count(phi, PHI), harmonic=harmonic)


def contrasts(arms):
    paired, split = {}, {}
    for p in ("p1", "p2"):
        for label in ("N", "F"):
            a, b = [arms[f"{p}_k{k}_{label}"] for k in (5, 25)]
            n = a["n_peptide_frames"]
            require(n == b["n_peptide_frames"], "unmatched counts")
            def tv(field):
                return sum(abs(x-y) for x, y in zip(a[field], b[field])) / (2*n)
            paired[f"{p}_{label}"] = dict(
                d_hist_intersection=1-tv("d_counts"), phi_tv=tv("phi_counts"),
                d_mean_k25_minus_k5_nm=b["d_mean_nm"]-a["d_mean_nm"],
                phi_within_30deg_k25_minus_k5=b["phi_within_30deg_fraction"]-a["phi_within_30deg_fraction"])
        for k in (5, 25):
            key = f"{p}_k{k}"
            split[key] = arms[key+"_F"]["d_mean_nm"] - arms[key+"_N"]["d_mean_nm"]
    return dict(k25_vs_k5=paired, d_mean_F_minus_N_nm=split)


def discrepancy(d4, d5, w4_error):
    def stats(x):
        return dict(mean=float(x.mean()), p99=float(np.percentile(x, 99)), max=float(x.max()))

    return dict(d4_minus_d5_mean_nm=float((d4-d5).mean()), abs_d4_minus_d5_nm=stats(abs(d4-d5)),
                w4_vs_four_equal_mass_supports_nm=stats(w4_error))


def check(actual, expected, where, diagnostics):
    """Exact counts, absolute tolerance only for floating-point summaries."""
    if isinstance(actual, dict) and isinstance(expected, dict):
        if set(actual) != set(expected):
            diagnostics["mismatch"].append(where + ": different fields")
        for k in actual.keys() & expected.keys():
            check(actual[k], expected[k], where + "/" + k, diagnostics)
        return
    if isinstance(actual, float) or (isinstance(actual, list) and actual and isinstance(actual[0], float)):
        x, y = np.asarray(actual), np.asarray(expected, dtype=float)
        if x.shape == y.shape and np.isfinite(y).all():
            err = float(np.abs(x-y).max())
            diagnostics["max_abs_report_residual"] = max(err, diagnostics["max_abs_report_residual"])
            if err <= ATOL:
                return
    elif actual == expected:
        return
    diagnostics["mismatch"].append(where)


def compare(root, report, reader=read):
    require(report["schema"] == "P2a-WFD-geometry-v2", "wrong geometry schema")
    cfg = report["definition"]
    bands = cfg["d_closed_bands_nm"]
    require(set(report["windows_ns"]) == set(WINDOWS) and set(report["files"]) == set(ARMS),
            "expected three pilot time windows and eight arms")
    require(set(bands) == set(REST) and 0 < bands["N"][0] < bands["N"][1] <
            bands["F"][0] < bands["F"][1] < 3, "invalid target bands")
    require(cfg["n_peptides"] == 600 and cfg["beads_per_peptide"] == 12 and cfg["dt_ps"] == .02
            and cfg["quantile_probs"] == Q and cfg["phi_reference_deg"] == -167.7
            and cfg["phi_halfwidth_deg"] == 30 and cfg["d_edges_nm"] == EDGES.tolist()
            and cfg["phi_edges_deg"] == PHI.tolist() and cfg["harmonic"]["r0_nm"] == REST
            and cfg["harmonic"]["k_kj_mol_nm2"] == 8000 and
            cfg["bead_indices_1based"] == dict(W=[2,3,4,5,6], F=[8,9,10], torsion=[2,1,7,8]),
            "geometry definition does not match P2a")
    diagnostics = dict(mismatch=[], max_abs_report_residual=0., float_atol=ATOL)
    w4 = {w: dict(arms={}, compression_diagnostics={}) for w in WINDOWS}
    frozen = {w: dict(arms={}) for w in WINDOWS}
    files = {}
    for arm in ARMS:
        label = arm[-1]
        values, files[arm] = reader(root / arm / "md.xtc", report["files"][arm]["sha256"])
        check(files[arm], report["files"][arm], "files/"+arm, diagnostics)
        for win, select in WINDOWS.items():
            d4, d5, phi, error = values[:, select]
            require(d4.shape == (select.stop - select.start, 600), f"short window {arm} {win}")
            w4[win]["arms"][arm] = summarize(d4, phi, bands[label], REST[label])
            w4[win]["compression_diagnostics"][arm] = discrepancy(d4, d5, error)
            frozen[win]["arms"][arm] = summarize(d5, phi, bands[label], REST[label])
    for win in WINDOWS:
        w4[win].update(contrasts(w4[win]["arms"]))
        frozen[win].update(contrasts(frozen[win]["arms"]))
        check(frozen[win], report["windows_ns"][win], win, diagnostics)
    diagnostics["mismatch"].sort()
    return dict(schema="P2a-WFD-independent-v1", p1_replay_match=not diagnostics["mismatch"],
                p1_check=diagnostics, files=files, d_closed_bands_nm=bands, quantile_probs=Q,
                definition=dict(
                    W4="XTC atom 4 vs reconstructed F13 = mean(8,9,10) under minimum image",
                    W5="P1 equal-weight atoms 2..6 vs mean(8,9,10), torsion 2-1-7-8",
                    compression="0.001 nm; W4 vs W5 discrepancy descriptive only; no full-precision bond data",
                    harmonic="single distance term, k=8000 kJ/mol/nm^2, positive radial force increases d",
                    histograms="d: 0..3 by 0.01 nm, phi: -180..180 by 15 deg, left-closed"),
                w4_windows_ns=w4, p1_w5_windows_ns=frozen)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path)
    parser.add_argument("--geometry", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--self-test", action="store_true")
    a = parser.parse_args()
    if a.self_test:
        self_test()
        return
    if not (a.root and a.geometry and a.out):
        parser.error("supply --root, --geometry and --out")
    dest = a.out / "independent.json"
    if dest.exists():
        parser.error(f"{dest} exists")
    raw = a.geometry.read_bytes()
    result = compare(a.root, json.loads(raw))
    result["geometry_sha256"] = hashlib.sha256(raw).hexdigest()
    saved = json.dumps(result, indent=2, allow_nan=False)
    a.out.mkdir(parents=True, exist_ok=True)
    with dest.open("x") as f:
        f.write(saved + "\n")
    print(dest)
    if not result["p1_replay_match"]:
        raise SystemExit("P1 replay disagreement: inspect p1_check/mismatch")


def self_test():
    import tempfile

    with tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent) as tmp:
        xtc = Path(tmp) / "synthetic.xtc"
        box = np.diag([12., 14., 16.]).astype("f")
        x = np.zeros((600, 12, 3))
        # Before compression, W4 exactly matches the COM of its four 36-unit supports.
        # Rounding to .001 nm moves its x coordinate relative to the recorded supports.
        x[:, 1:6, 0] = [.0002, .0008, .00049, .0002, .00076]
        x[:, 1:6, 1] = .3
        x[:, 6:10, 0] = [.8, .8, .9, .7]
        with XTCFile(str(xtc), "w") as tr:
            for i, sign in enumerate([0, -1, 1]):
                x[:, 7:10, 1] = 0 if sign else .3
                x[:, 7:10, 2] = sign * .3
                wrapped = (x + [11.6, 13.9, 15.8]) % box.diagonal()
                tr.write(wrapped.reshape(7200, 3).astype("f"), box, i * 1000, i * 20., 1000.)
        (d4, d5, phi, error), _ = read(xtc, sha(xtc), n=3)
        for i, sign in enumerate([0, -1, 1]):
            np.testing.assert_allclose(d4[i], np.sqrt(.8**2 + .18*abs(sign)), atol=2e-6)
            np.testing.assert_allclose(d5[i], np.sqrt(.7996**2 + .18*abs(sign)), atol=2e-6)
            np.testing.assert_allclose(phi[i], 90 * sign, atol=.001)
        np.testing.assert_allclose(error, .0005, atol=2e-6)
        a = summarize(d4, phi, [.75, .85], .8)
        b = summarize(d5, phi, [.75, .85], .8)
        require(a["target_fraction"] == b["target_fraction"] == 1/3, "wrong target fraction")
        require(discrepancy(d4, d5, error)["abs_d4_minus_d5_nm"]["max"] > .0003, "W4 vs W5")
        c = contrasts({name: a if "_k5_" in name else b for name in ARMS})
        require(c["k25_vs_k5"]["p1_N"]["phi_tv"] == 0 and
                c["k25_vs_k5"]["p2_F"]["d_mean_k25_minus_k5_nm"] < 0, "contrast sign")
        diag = dict(mismatch=[], max_abs_report_residual=0.)
        check(a, json.loads(json.dumps(a)), "copy", diag)
        require(not diag["mismatch"], "round-trip mismatch")
        check(a, b, "different", diag)
        require("different/d_mean_nm" in diag["mismatch"], "difference not detected")
    print("PASS: compressed W4 vs W5, PBC, torsion signs, matched contrasts and mismatch detection")


if __name__ == "__main__":
    main()
