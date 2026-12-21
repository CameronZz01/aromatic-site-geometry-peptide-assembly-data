"""Local P2a WFD geometry checks. Raw XTC in nm; no topology or assembly readout.

python3 -B geometry.py --self-test
python3 -B geometry.py --root DIR --out NEW_DIR --physical-only [--near .75 .85 --far .90 1]
"""
import argparse
import hashlib
import json
import os
import struct
from pathlib import Path

for _key in ("OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_key] = "1"

import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile

N, NB = 600, 12
STRIDE_PS, NFRAMES = 20, 1251
WINDOWS = ((5, 15), (15, 25), (5, 25))
QS = (0.01, 0.05, 0.25, 0.50, 0.75, 0.95, 0.99)
REF = -167.7
R0_NM = {"N": .80, "F": .95}
K_DISTANCE = 8000.  # kJ mol^-1 nm^-2, independent of the torsion arm k=5/25
PHI_EDGES = np.arange(-180, 181, 15)
D_EDGES = np.arange(301) / 100


def require(ok, message):
    if not ok:
        raise ValueError(message)


def mic(v, box):
    return v - box * np.rint(v / box)


def ring_center(sites, box):
    # P1: reconstruct each ring from its own SC1 and take an unweighted mean.
    start = sites[:, :1]
    whole = start + mic(sites - start, box)
    i, j = np.triu_indices(sites.shape[1], 1)
    delta = whole[:, i] - whole[:, j]
    # The 1 nm diameter bound implies the P1 quarter-box bound (L > 10 nm).
    require((np.einsum("ijk,ijk->ij", delta, delta) < 1).all(), "ring diameter >= 1 nm")
    return whole.mean(axis=1)


def geometry(per, box):
    # P1 extract.py: W SC1..5 vs F SC1..3, SC1-BB-BB-SC1. Indices are zero based.
    disp = mic(ring_center(per[:, 7:10], box) - ring_center(per[:, 1:6], box), box)
    d = np.linalg.norm(disp, axis=1)
    require((d < 3).all() and (np.abs(disp) < box / 4).all(), "invalid ring-center separation")
    a = mic(per[:, 0] - per[:, 1], box)
    b = mic(per[:, 6] - per[:, 0], box)
    c = mic(per[:, 7] - per[:, 6], box)
    n1, n2 = np.cross(a, b), np.cross(b, c)
    require((np.linalg.norm(n1, axis=1) > 1e-10).all() and
            (np.linalg.norm(n2, axis=1) > 1e-10).all(), "undefined W1-F2 torsion")
    x = np.einsum("ij,ij->i", n1, n2)
    y = np.einsum("ij,ij->i", np.cross(n1, n2), b) / np.linalg.norm(b, axis=1)
    phi = np.degrees(np.arctan2(y, x))
    return d, np.where(phi == 180, -180, phi)


def box_lengths(box):
    lengths = np.diag(box)
    require(np.isfinite(box).all() and np.array_equal(box, np.diag(lengths)) and
            (lengths > 10).all(), "expected finite orthorhombic box, sides > 10 nm")
    return lengths.astype(float)


def identity(path):
    stat = path.stat()
    return stat.st_dev, stat.st_ino, stat.st_size, stat.st_mtime_ns


def check_grid(path, step_stride, nframes):
    # Check raw compressed headers and exact EOF before passing the stream to XDR.
    digest = hashlib.sha256()
    size = path.stat().st_size
    with path.open("rb") as f:
        for i in range(nframes):
            raw = f.read(92)
            require(len(raw) == 92, f"short header at frame {i}")
            magic, na, step, ps = struct.unpack_from(">iiif", raw)
            encoded_na, precision = struct.unpack_from(">if", raw, 52)
            nbytes, = struct.unpack_from(">i", raw, 88)
            if i == 0:
                natoms = na
            require(magic == 1995 and na == encoded_na == natoms and na >= N * NB and
                    0 < precision < np.inf, f"invalid XTC metadata at frame {i}")
            require(step == i * step_stride and ps == i * STRIDE_PS,
                    f"off-grid frame {i}: step={step}, ps={ps}")
            padded = (nbytes + 3) // 4 * 4
            require(0 < nbytes and f.tell() + padded <= size, f"invalid payload size at frame {i}")
            digest.update(raw)
            digest.update(f.read(padded))
        require(f.tell() == size, "extra frames or bytes after expected end")
    return natoms, digest.hexdigest()


def read_xtc(path, step_stride, nframes=NFRAMES, physical_only=False):
    before = identity(path)
    natoms, digest = check_grid(path, step_stride, nframes)
    require(not physical_only or natoms == N * NB, "expected exactly 7200 original WFD beads")
    lengths = np.empty((nframes, 3))
    d = np.empty((nframes, N))
    phi = np.empty_like(d)
    with XTCFile(str(path), "r") as xtc:
        for i in range(nframes):
            frame = xtc.read()
            require(frame.step == i * step_stride and frame.time == i * STRIDE_PS and
                    frame.x.shape == (natoms, 3) and np.isfinite(frame.x).all(),
                    f"decoded frame {i} invalid")
            try:
                lengths[i] = box_lengths(frame.box)
                per = frame.x[:N * NB].astype(float).reshape(N, NB, 3)
                d[i], phi[i] = geometry(per, lengths[i])
            except ValueError as err:
                raise ValueError(f"frame {i}: {err}") from err
    require(identity(path) == before, "XTC changed while being read")
    meta = dict(sha256=digest, natoms=natoms, frames=nframes, step_stride=step_stride,
                start_ps=0, end_ps=(nframes - 1) * STRIDE_PS, stride_ps=STRIDE_PS,
                min_box_nm=lengths.min(axis=0).tolist(), max_box_nm=lengths.max(axis=0).tolist())
    return meta, d, phi


def window(a, lo, hi):
    # Right-closed blocks: no duplicated boundary and equal sample sizes.
    return a[lo * 1000 // STRIDE_PS + 1:hi * 1000 // STRIDE_PS + 1]


def harmonic(d, r0):
    """Distance term per peptide, evaluated at XTC precision. Positive force increases d."""
    offset = d - r0
    energy = (.5 * K_DISTANCE) * np.square(offset)
    force = -K_DISTANCE * offset
    magnitude = np.abs(force)
    # Decimal thresholds avoid counting e.g. 0.70 nm as > 0.10 away from 0.80.
    outside = (d < round(r0 - .10, 12)) | (d > round(r0 + .10, 12))
    return dict(r0_nm=r0, abs_offset_gt_0p10_nm_fraction=float(outside.mean()),
                energy_mean_kj_mol=float(energy.mean()),
                energy_p99_kj_mol=float(np.quantile(energy, .99)),
                abs_force_mean_kj_mol_nm=float(magnitude.mean()),
                abs_force_p99_kj_mol_nm=float(np.quantile(magnitude, .99)),
                radial_force_mean_kj_mol_nm=float(force.mean()),
                radial_force_p99_kj_mol_nm=float(np.quantile(force, .99)))


def summarize(d, phi, band, r0):
    require(d.shape == phi.shape and d.size > 0, "invalid block shape")
    delta = (phi - REF + 180) % 360 - 180
    dh = np.histogram(d, bins=D_EDGES)[0]
    ph = np.histogram(phi, bins=PHI_EDGES)[0]
    require(dh.sum() == ph.sum() == d.size, "histogram lost samples")
    return dict(frames=len(d), n_peptide_frames=d.size,
                target_fraction=float(((band[0] <= d) & (d <= band[1])).mean()),
                d_mean_nm=float(d.mean()), d_quantiles_nm=np.quantile(d, QS).tolist(),
                phi_within_30deg_fraction=float((np.abs(delta) <= 30).mean()),
                d_counts=dh.tolist(), phi_counts=ph.tolist(), harmonic=harmonic(d, r0))


def compare(a, b):
    require(a["n_peptide_frames"] == b["n_peptide_frames"], "unbalanced sample sizes")
    n = a["n_peptide_frames"]
    overlap = np.minimum(a["d_counts"], b["d_counts"]).sum() / n
    tv = np.abs(np.subtract(a["phi_counts"], b["phi_counts"])).sum() / (2 * n)
    return dict(d_hist_intersection=float(overlap), phi_tv=float(tv),
                d_mean_k25_minus_k5_nm=b["d_mean_nm"] - a["d_mean_nm"],
                phi_within_30deg_k25_minus_k5=b["phi_within_30deg_fraction"] -
                                            a["phi_within_30deg_fraction"])


def comparisons(arms):
    by_band, by_k = {}, {}
    for p in (1, 2):
        for band in ("N", "F"):
            by_band[f"p{p}_{band}"] = compare(arms[f"p{p}_k5_{band}"], arms[f"p{p}_k25_{band}"])
        for k in (5, 25):
            key = f"p{p}_k{k}"
            by_k[key] = arms[key + "_F"]["d_mean_nm"] - arms[key + "_N"]["d_mean_nm"]
    return dict(k25_vs_k5=by_band, d_mean_F_minus_N_nm=by_k)


def run(root, bands, dt_ps, physical_only=False):
    require(0 < bands["N"][0] < bands["N"][1] < bands["F"][0] < bands["F"][1] < 3,
            "require two disjoint bands within 0..3 nm, N before F")
    require(np.isfinite(dt_ps) and dt_ps > 0, "invalid dt")
    step_stride = round(STRIDE_PS / dt_ps)
    require(step_stride > 0 and abs(step_stride * dt_ps - STRIDE_PS) < 1e-8,
            "20 ps is not an integer number of simulation steps")
    meta, blocks = {}, {}
    for p in (1, 2):
        for k in (5, 25):
            for label, limits in bands.items():
                key = f"p{p}_k{k}_{label}"
                path = root / key / "md.xtc"
                try:
                    meta[key], d, phi = read_xtc(path, step_stride, physical_only=physical_only)
                except (ValueError, OSError, EOFError) as err:
                    raise ValueError(f"{path}: {err}") from err
                for lo, hi in WINDOWS:
                    row = summarize(window(d, lo, hi), window(phi, lo, hi), limits, R0_NM[label])
                    blocks.setdefault(f"({lo},{hi}]", {"arms": {}})["arms"][key] = row
    for block in blocks.values():
        block.update(comparisons(block["arms"]))
    return dict(schema="P2a-WFD-geometry-v2", input_root=str(root.resolve()), files=meta,
                definition=dict(n_peptides=N, beads_per_peptide=NB, dt_ps=dt_ps,
                                physical_only_required=physical_only,
                                harmonic=dict(r0_nm=R0_NM, k_kj_mol_nm2=K_DISTANCE,
                                              scope="one reconstructed distance term per peptide-frame at XTC precision, not total energy or net bead force",
                                              energy_kj_mol="0.5*k*(d-r0)^2",
                                              radial_force_kj_mol_nm="-k*(d-r0); positive increases d",
                                              abs_force_kj_mol_nm="abs(radial force)"),
                                bead_indices_1based=dict(W=[2, 3, 4, 5, 6], F=[8, 9, 10],
                                                         torsion=[2, 1, 7, 8]),
                                d_closed_bands_nm=bands, quantile_probs=QS,
                                d_edges_nm=D_EDGES.tolist(), phi_edges_deg=PHI_EDGES.tolist(),
                                phi_reference_deg=REF, phi_halfwidth_deg=30,
                                histogram="left closed, right open; +180 wrapped to -180",
                                denominator="all peptide-frames within arm and window"),
                windows_ns=blocks)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root", type=Path)
    p.add_argument("--out", type=Path)
    p.add_argument("--near", type=float, nargs=2, default=[.75, .85])
    p.add_argument("--far", type=float, nargs=2, default=[.90, 1.00])
    p.add_argument("--dt-ps", type=float, default=.020)
    p.add_argument("--physical-only", action="store_true",
                   help="reject inputs other than 600 x 12 original WFD beads")
    p.add_argument("--self-test", action="store_true")
    a = p.parse_args()
    if a.self_test:
        self_test()
        return
    if a.root is None or a.out is None:
        p.error("--root and --out are required for a geometry run")
    dest = a.out / "geometry.json"
    if dest.exists():
        p.error(f"{dest} exists; choose a fresh output directory")
    report = run(a.root, dict(N=a.near, F=a.far), a.dt_ps, a.physical_only)
    payload = json.dumps(report, indent=2, allow_nan=False)
    a.out.mkdir(exist_ok=True, parents=True)
    with dest.open("x") as f:
        f.write(payload + "\n")
    print(dest)


def self_test():
    import tempfile

    def must_fail(fn, *args):
        try:
            fn(*args)
        except ValueError:
            return
        raise AssertionError(f"{fn.__name__} accepted invalid input")

    box = np.array([12., 14., 16.])
    per = np.zeros((N, NB, 3))
    phi = np.resize(np.array([REF, 179., -90., 90., 0., 36.]), N)
    per[:, 6:10, 0] = .4
    per[:, 1:6, 1] = .3
    per[:, 2:6, 0] = -.1
    per[:, 7:10, 1] = .3 * np.cos(np.radians(phi))[:, None]
    per[:, 7:10, 2] = .3 * np.sin(np.radians(phi))[:, None]
    per[:, 8:10, 0] = .5
    expected = np.sqrt((.4 + .4/5 + .2/3)**2 + .18 * (1 - np.cos(np.radians(phi))))
    per += np.random.default_rng(33).integers(-1, 2, size=per.shape) * box
    d, angles = geometry(per, box)
    np.testing.assert_allclose(d, expected, atol=1e-12)
    np.testing.assert_allclose(angles, phi, atol=1e-11)
    must_fail(geometry, np.zeros_like(per), box)
    must_fail(box_lengths, np.eye(3))
    must_fail(box_lengths, np.diag(box) + np.triu(np.ones((3, 3)), 1))

    # Simulate a short 7200 + solvent XTC, including actual compression/decompression.
    with tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent) as tmp:
        path = Path(tmp) / "mock.xtc"
        xyz = np.vstack((per.reshape(-1, 3), np.zeros((3, 3)))).astype("f")
        with XTCFile(str(path), "w") as tr:
            for i in range(3):
                tr.write(xyz, np.diag(box).astype("f"), i * 1000, i * 20., 1000.)
        meta, ds, angles = read_xtc(path, 1000, nframes=3)
        require(meta["natoms"] == 7203 and meta["end_ps"] == 40, "XTC metadata")
        np.testing.assert_allclose(ds[1], expected, atol=.001)
        np.testing.assert_allclose(angles[2], phi, atol=.2)
        must_fail(check_grid, path, 500, 3)
        must_fail(check_grid, path, 1000, 4)
        must_fail(check_grid, path, 1000, 2)
        must_fail(read_xtc, path, 1000, 3, True)

        # Physical-only group: translate across the boundary while stretching
        # from below to above each r0. All 600 peptides have the same known d.
        for label, r0 in R0_NM.items():
            motion = Path(tmp) / f"motion_{label}.xtc"
            offsets = np.array([-.125, 0., .05, .125])
            with XTCFile(str(motion), "w") as tr:
                for i, shift in enumerate(offsets):
                    moving = np.zeros_like(per)
                    moving[:, :, 0] = box[0] - .2 + i * .15
                    moving[:, 6:, 0] += r0 + shift
                    moving[:, 1:6, 1] = moving[:, 7:10, 1] = .3
                    xyz = (moving % box).reshape(-1, 3).astype("f")
                    tr.write(xyz, np.diag(box).astype("f"), i * 1000, i * 20., 1000.)
            meta, ds, angles = read_xtc(motion, 1000, len(offsets), physical_only=True)
            require(meta["natoms"] == 7200, "physical-only XTC")
            np.testing.assert_allclose(ds, np.repeat((offsets + r0)[:, None], N, axis=1), atol=2e-6)
            stats = summarize(ds, angles, [r0 - .05, r0 + .05], r0)["harmonic"]
            for key, value in (("energy_mean_kj_mol", 33.75), ("energy_p99_kj_mol", 62.5),
                               ("abs_force_mean_kj_mol_nm", 600.), ("abs_force_p99_kj_mol_nm", 1000.),
                               ("radial_force_mean_kj_mol_nm", -100.), ("radial_force_p99_kj_mol_nm", 1000.)):
                np.testing.assert_allclose(stats[key], value, atol=.02)
            endpoints = np.round([r0 - .10, r0 + .10], 2)
            require(stats["abs_offset_gt_0p10_nm_fraction"] == .5 and
                    harmonic(endpoints, r0)["abs_offset_gt_0p10_nm_fraction"] == 0,
                    "strict distance excursion threshold")

    times = np.arange(NFRAMES) * STRIDE_PS
    a, b, both = [window(times, *w) for w in WINDOWS]
    np.testing.assert_array_equal(np.r_[a, b], both)
    require(len(a) == len(b) == 500 and a[0] == 5020 and b[-1] == 25000, "time blocks")
    low = summarize(np.array([.75, .85]), np.array([179., -135.]), [.75, .85], .80)
    high = summarize(np.array([.75, .95]), np.array([179., 90.]), [.75, .85], .80)
    test = compare(low, high)
    require(low["target_fraction"] == 1 and high["target_fraction"] == .5 and
            low["phi_within_30deg_fraction"] == test["phi_tv"] ==
            test["d_hist_intersection"] == .5, "target and histogram test")
    np.testing.assert_allclose(test["d_mean_k25_minus_k5_nm"], .05)
    arms = {f"p{p}_k{k}_{label}": stats for p in (1, 2) for k in (5, 25)
            for label, stats in (("F", high), ("N", low))}
    pairs = comparisons(arms)
    np.testing.assert_allclose(list(pairs["d_mean_F_minus_N_nm"].values()), .05)
    require(all(t["d_hist_intersection"] == 1 and t["phi_tv"] == 0
                for t in pairs["k25_vs_k5"].values()), "matched pair test")
    print("PASS: synthetic PBC, 7200-bead motion, harmonic energy/force, solvent XTC, windows and contrasts")


if __name__ == "__main__":
    main()
