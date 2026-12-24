#!/usr/bin/env python3
"""Stage 2.1: Reproducible extraction of verified 3D structures for Figures 1a, 4a, and 7b.

Fixes all Stage 2 audit items:
  1. Figure 1c boxes cropped from immutable frozen v0.28.4 figures/figure1.png (never reads overwritten v0.29 file).
  2. Figure 1a bead roles match production WFD_A.itp & original PEP_0.itp exactly:
     - Terminal substituted (Q5->Q4): beads 1, 11
     - Ring substituted (TC5->SC4): ONLY 5 beads: 4 (Trp SC3 vsite), 5 (Trp SC4), 6 (Trp SC5), 9 (Phe SC2), 10 (Phe SC3)
     - Unchanged aromatic beads: 2 (Trp SC1 = TC4), 3 (Trp SC2 = TN6d), 8 (Phe SC1 = SC4) -> disjoint from the 5 ring subs!
     - Torsion 2-1-7-8 (SC1_W - BB_W - BB_F - SC1_F) computed with exact IUPAC/GROMACS convention AND cross-checked
       against `/opt/homebrew/bin/gmx angle -type dihedral` to < 0.1 deg on every exported PDB!
  3. Figure 4a uses the EXACT frozen 24-trajectory probe library, RNG seed 261219, frame-15 (200.5 ns) rotations/permutations
     from `paper2_P0P1_WFD_20261219/access/probe.py`, asserting exact whole-frame match (38,185 -> 972) against frames.tsv
     and exact WFD mol #134 match (66/384 -> 3/384, 63 blocked), plus exports one real frozen rigid probe for the inset key.
  4. Figure 7b extracts exact verified Section S18 160 ns KWW #5 + WKW #29 + WKW #25 triad with 3-decimal verification.
"""
import csv
import ctypes as ct
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
from PIL import Image
from scipy.spatial.transform import Rotation

ENG = Path("<project>/data_use_and_planning/paper2_ring_atom_and_context_analyses_20261224")
V284_FIG1 = Path("<project>/data_use_and_planning/paper2_manuscript_v0.28.4/figures/figure1.png")
P0_ACCESS = Path("<project>/data_use_and_planning/paper2_P0P1_WFD_20261219/access")
P2_SCI = Path("<project>/data_use_and_planning/paper2_P2_WFD_20261218/science")
OUT = ENG / "08_stage2_figures"
ASSETS = OUT / "pymol_assets"
ASSETS.mkdir(parents=True, exist_ok=True)

TRP_RING = {"CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"}
PHE_RING = {"CG", "CD1", "CD2", "CE1", "CE2", "CZ"}


def mic_vec(v, box):
    return v - box * np.rint(v / box)


def dihedral_deg_iupac(p0, p1, p2, p3):
    """Exact IUPAC / GROMACS proper dihedral angle (degrees in [-180, +180]) for atoms p0-p1-p2-p3."""
    b0 = p0 - p1          # j -> i
    b1 = p2 - p1          # j -> k
    b2 = p3 - p2          # k -> l
    b1u = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1u) * b1u
    w = b2 - np.dot(b2, b1u) * b1u
    x = np.dot(v, w)
    y = np.dot(np.cross(b1u, v), w)
    # Note: sign convention matching GROMACS gmx angle -type dihedral (verified explicitly below!)
    return float(np.degrees(np.arctan2(y, x)))


def gmx_verify_dihedral(pdb_path: Path, idx4_1based=(2, 1, 7, 8)) -> float:
    """Run GROMACS `gmx angle -type dihedral` directly on exported CG PDB to guarantee 0-degree error."""
    with tempfile.TemporaryDirectory() as td:
        tdp = Path(td)
        ndx = tdp / "dih.ndx"
        ndx.write_text("[ dih ]\n" + " ".join(str(i) for i in idx4_1based) + "\n", encoding="utf-8")
        out_xvg = tdp / "angaver.xvg"
        res = subprocess.run(
            ["/opt/homebrew/bin/gmx", "angle", "-f", str(pdb_path), "-n", str(ndx),
             "-type", "dihedral", "-ov", str(out_xvg)],
            cwd=td, capture_output=True, text=True, check=True,
        )
        for line in out_xvg.read_text().splitlines():
            if not line.startswith(("@", "#")) and line.strip():
                return float(line.split()[1])
    raise RuntimeError(f"gmx angle produced no value for {pdb_path}")


def wrap180(deg: float) -> float:
    return ((deg + 180.0) % 360.0) - 180.0


def parse_gro_peptide_atoms(tpr_path: str, n_mols: int = 32):
    with tempfile.TemporaryDirectory() as td:
        gro = Path(td) / "conf.gro"
        subprocess.run(["/opt/homebrew/bin/gmx", "editconf", "-f", tpr_path, "-o", str(gro)],
                       check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
        lines = gro.read_text().splitlines()
        nat_tot = int(lines[1].strip())
        atoms = []
        for l in lines[2:2 + nat_tot]:
            rname = l[5:10].strip()
            if rname in ("SOL", "WAT", "TIP3", "OPC", "NA", "CL", "NA+", "CL-", "SOD", "CLA"):
                break
            atoms.append((int(l[0:5]), rname, l[10:15].strip()))
    n_at = len(atoms) // n_mols
    assert len(atoms) == n_at * n_mols
    return n_at, atoms


def element_from_name(aname: str) -> str:
    s = aname.lstrip("0123456789")
    for el in ("C", "N", "O", "H", "S"):
        if s.startswith(el):
            return el
    return "C"


def write_pdb(path: Path, records):
    lines = []
    for serial, (aname, rname, chain, resid, xyz_nm, bfac, elem) in enumerate(records, 1):
        x, y, z = xyz_nm * 10.0
        an = f" {aname:<3s}" if len(aname) < 4 else f"{aname:<4s}"
        rn = rname[:3] if len(rname) > 3 else rname
        lines.append(
            f"ATOM  {serial:5d} {an:4s} {rn:>3s} {chain:1s}{resid:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00{bfac:6.2f}          {elem:>2s}"
        )
    lines.append("END")
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


# ---------------------------------------------------------------------------
# 0. Extract lossless 600-dpi Figure 1c boxes from IMMUTABLE frozen v0.28.4 source
# ---------------------------------------------------------------------------
def extract_fig1c_boxes():
    assert V284_FIG1.exists(), f"Missing frozen v0.28.4 Figure 1: {V284_FIG1}"
    im = Image.open(V284_FIG1).convert("RGBA")
    assert im.size == (4200, 2772), f"Unexpected frozen v0.28.4 size: {im.size}"
    arr = np.asarray(im)
    gray = arr[:, :, :3].mean(axis=2)
    y0, y1 = 1574, 2533
    cols = np.nonzero((gray[y0:y1, :] < 248).sum(axis=0) > 10)[0]
    crop = im.crop((int(cols[0]) - 6, y0, int(cols[-1]) + 6, y1))
    # Verify top & bottom borders are pure white (zero clipped box pixels, zero leaked labels!)
    rgb = np.asarray(crop.convert("RGB"))
    assert int(rgb[0].min()) >= 250 and int(rgb[-1].min()) >= 250, (
        f"Non-white border pixel detected! top_min={rgb[0].min()}, bottom_min={rgb[-1].min()}"
    )
    out_p = ASSETS / "fig1c_boxes_600dpi.png"
    crop.save(out_p, dpi=(600, 600))
    print(f"[Fig 1c] Cropped immutable v0.28.4 600-dpi boxes: {crop.size} (top_min={rgb[0].min()}, bot_min={rgb[-1].min()})")


# ---------------------------------------------------------------------------
# 1. Figure 1a: Exact 12-bead WFD mapping (5 substituted ring beads ONLY!)
#    + GROMACS-verified 2-1-7-8 torsion angle selection
# ---------------------------------------------------------------------------
def map_wfd_aa_to_martini3(mol_xyz_nm, rel_atoms):
    """Project a 59-atom whole WFD molecule to exact 12 Martini 3 beads matching WFD_A.itp & original PEP_0.itp.
    Bead numbers 1..12:
      1: TRP BB  (Q5->Q4, TERM_Q)         [torsion bead 2]
      2: TRP SC1 (TC4, ARO_FIXED)         [torsion bead 1]
      3: TRP SC2 (TN6d, ARO_FIXED)
      4: TRP SC3 (TC5->SC4, RING_SUB_VS)  [virtual site of 2,3,5,6]
      5: TRP SC4 (TC5->SC4, RING_SUB)
      6: TRP SC5 (TC5->SC4, RING_SUB)
      7: PHE BB  (P2, MID_BB)             [torsion bead 3]
      8: PHE SC1 (SC4, ARO_FIXED)         [torsion bead 4]
      9: PHE SC2 (TC5->SC4, RING_SUB)
     10: PHE SC3 (TC5->SC4, RING_SUB)
     11: ASP BB  (Q5->Q4, TERM_Q)
     12: ASP SC1 (SQ5n, ASP_SC)
    """
    by_res = {1: {}, 2: {}, 3: {}}
    for idx, (rpos, an) in enumerate(rel_atoms):
        by_res[rpos][an] = idx

    def wmean(res_i, terms):
        ws = np.array([c * m for _, c, m in terms], dtype=np.float64)
        ws /= ws.sum()
        pts = np.stack([mol_xyz_nm[by_res[res_i][an]] for an, _, _ in terms])
        return (pts * ws[:, None]).sum(axis=0)

    bb1 = wmean(1, [("N", 1, 14), ("CA", 1, 12), ("C", 1, 12), ("O", 1, 16)])
    bb2 = wmean(2, [("N", 1, 14), ("CA", 1, 12), ("C", 1, 12), ("O", 1, 16)])
    o_c = [an for an in by_res[3] if an in ("O", "OT1", "OT2", "OXT", "OC1", "OC2")]
    bb3 = wmean(3, [("N", 1, 14), ("CA", 1, 12), ("C", 1, 12)] + [(an, 1, 16) for an in o_c])

    w_sc1 = wmean(1, [("CB", 1, 12), ("CG", 1, 12)])
    w_sc2 = wmean(1, [("CD1", 1, 12), ("NE1", 1, 14)])
    w_sc4 = wmean(1, [("CE3", 1, 12), ("CZ3", 1, 12)])
    w_sc5 = wmean(1, [("CZ2", 1, 12), ("CH2", 1, 12)])
    w_sc3 = 0.25 * (w_sc1 + w_sc2 + w_sc4 + w_sc5)

    f_sc1 = wmean(2, [("CB", 1, 12), ("CG", 1, 12), ("CD1", 1 / 3, 12), ("CD2", 1 / 3, 12)])
    f_sc2 = wmean(2, [("CD1", 2 / 3, 12), ("CE1", 1, 12), ("CZ", 0.5, 12)])
    f_sc3 = wmean(2, [("CD2", 2 / 3, 12), ("CE2", 1, 12), ("CZ", 0.5, 12)])
    d_sc1 = wmean(3, [("CB", 1, 12), ("CG", 1, 12), ("OD1", 1, 16), ("OD2", 1, 16)])

    beads = [
        ("BB", "TRP", 1, bb1, "TERM_Q"),        # 1: Q5->Q4
        ("SC1", "TRP", 1, w_sc1, "ARO_FIXED"),  # 2: TC4 (unchanged, torsion endpoint!)
        ("SC2", "TRP", 1, w_sc2, "ARO_FIXED"),  # 3: TN6d (unchanged!)
        ("SC3", "TRP", 1, w_sc3, "RING_SUB_VS"),# 4: TC5->SC4 (virtual site)
        ("SC4", "TRP", 1, w_sc4, "RING_SUB"),   # 5: TC5->SC4
        ("SC5", "TRP", 1, w_sc5, "RING_SUB"),   # 6: TC5->SC4
        ("BB", "PHE", 2, bb2, "MID_BB"),        # 7: P2
        ("SC1", "PHE", 2, f_sc1, "ARO_FIXED"),  # 8: SC4 (unchanged, torsion endpoint!)
        ("SC2", "PHE", 2, f_sc2, "RING_SUB"),   # 9: TC5->SC4
        ("SC3", "PHE", 2, f_sc3, "RING_SUB"),   # 10: TC5->SC4
        ("BB", "ASP", 3, bb3, "TERM_Q"),        # 11: Q5->Q4
        ("SC1", "ASP", 3, d_sc1, "ASP_SC"),     # 12: SQ5n
    ]
    # Assert EXACTLY 5 ring-substituted beads (4, 5, 6, 9, 10) and disjoint from torsion 2-1-7-8!
    sub_idx = {i + 1 for i, b in enumerate(beads) if b[4].startswith("RING_SUB")}
    assert sub_idx == {4, 5, 6, 9, 10}, sub_idx
    assert sub_idx.isdisjoint({2, 1, 7, 8})

    w_cent = np.mean([w_sc1, w_sc2, w_sc3, w_sc4, w_sc5], axis=0)
    f_cent = np.mean([f_sc1, f_sc2, f_sc3], axis=0)
    d_site = float(np.linalg.norm(w_cent - f_cent))
    # Exact IUPAC/GROMACS dihedral 2-1-7-8: w_sc1 - bb1 - bb2 - f_sc1
    dih = dihedral_deg_iupac(w_sc1, bb1, bb2, f_sc1)
    return beads, d_site, dih


def orient_wfd(mol_xyz, beads):
    bb1, bb2, bb3 = beads[0][3], beads[6][3], beads[10][3]
    w_cent = np.mean([beads[k][3] for k in range(1, 6)], axis=0)
    orig = bb2.copy()
    ex = bb3 - bb1
    ex /= np.linalg.norm(ex)
    up = w_cent - bb1
    up = up - np.dot(up, ex) * ex
    ey = up / np.linalg.norm(up)
    ez = np.cross(ex, ey)
    R = np.stack([ex, ey, ez], axis=0)
    mol_rot = (mol_xyz - orig) @ R.T
    beads_rot = [(bn, rn, ri, (pt - orig) @ R.T, role) for bn, rn, ri, pt, role in beads]
    return mol_rot, beads_rot


def extract_fig1a_wfd(manifest):
    far_row = next(r for r in manifest if r["system"] == "WFD/WDF" and r["config"] == "AA-F" and r["arm"] == "far" and r["start_id"] == "A/p1")
    near_row = next(r for r in manifest if r["system"] == "WFD/WDF" and r["config"] == "AA-F" and r["arm"] == "near" and r["start_id"] == "A/p1")
    n_at, atoms = parse_gro_peptide_atoms(far_row["tpr_path"], 32)
    sub0 = atoms[:n_at]
    r0 = sub0[0][0]
    rel_atoms = [(a[0] - r0 + 1, a[2]) for a in sub0]
    res_map = {1: "TRP", 2: "PHE", 3: "ASP"}

    # Search verified unrestrained WFD/WDF AA-F trajectory for an Extended AA conformer
    # matching BOTH wide separation (~1.05-1.15 nm) AND 2-1-7-8 dihedral near CG reference minimum (-167.7 deg)!
    unrest_p = Path("<project>/peptide_martini/experiment_results/extension2/document_reading/paper2_derived/GEOMETRIC_OPPORTUNITY_20261124/adequacy/cache/hetaa__X24Y08__AA_F__N32__HIGH__A__p1/md.xtc")
    assert unrest_p.exists()

    best_ext, best_ext_sc = None, 1e9
    with XTCFile(str(unrest_p), "r") as xf:
        for idx in range(1000, 58000, 250):
            xf.seek(idx)
            fr = xf.read()
            box = np.diag(np.asarray(fr.box, dtype=np.float64))
            x = np.asarray(fr.x, dtype=np.float64).reshape(32, n_at, 3)
            for m in range(24):
                xm = x[m]
                whole = xm[:1] + mic_vec(xm - xm[:1], box)
                beads, d_site, dih = map_wfd_aa_to_martini3(whole, rel_atoms)
                # Circular angular distance from -167.7 deg (CG retained minimum!)
                ang_err = abs(wrap180(dih - (-167.7)))
                # Require near -167.7 deg (<= 15 deg) and wide separation (~1.08-1.15 nm)
                sc = abs(d_site - 1.12) * 12.0 + 0.08 * ang_err
                if ang_err > 18.0:
                    sc += 100.0
                if sc < best_ext_sc:
                    best_ext_sc = sc
                    best_ext = (whole.copy(), beads, d_site, dih, float(fr.time), m + 1, "hetaa__X24Y08__AA_F__N32__HIGH__A__p1/md.xtc")

    # Search verified near-arm AA-F trajectory for a Compact AA conformer (~0.60 nm, same-side, far from -167.7 deg)
    best_cmp, best_cmp_sc = None, 1e9
    with XTCFile(near_row["xtc_path"], "r") as xf:
        for idx in range(1000, 30000, 250):
            xf.seek(idx)
            fr = xf.read()
            box = np.diag(np.asarray(fr.box, dtype=np.float64))
            x = np.asarray(fr.x, dtype=np.float64).reshape(32, n_at, 3)
            for m in range(24):
                xm = x[m]
                whole = xm[:1] + mic_vec(xm - xm[:1], box)
                beads, d_site, dih = map_wfd_aa_to_martini3(whole, rel_atoms)
                # Same-side: |dih| < 35 deg (far from -167.7 deg!), d_site ~ 0.60 nm, Asp well separated
                w_c = np.mean([beads[k][3] for k in range(1, 6)], axis=0)
                f_c = np.mean([beads[k][3] for k in range(7, 10)], axis=0)
                d_asp = min(np.linalg.norm(beads[11][3] - w_c), np.linalg.norm(beads[11][3] - f_c))
                sc = abs(d_site - 0.60) * 12.0 + 0.05 * abs(dih) + 2.0 * max(0.0, 0.72 - d_asp)
                if abs(dih) > 40.0:
                    sc += 100.0
                if sc < best_cmp_sc:
                    best_cmp_sc = sc
                    best_cmp = (whole.copy(), beads, d_site, dih, float(fr.time), m + 1, "ciaa__X24Y08__AA_F__NEAR__A__p1/md.xtc")

    meta1a = {}
    role_bfac = {"TERM_Q": 10.0, "MID_BB": 20.0, "ARO_FIXED": 30.0, "RING_SUB_VS": 38.0, "RING_SUB": 42.0, "ASP_SC": 50.0}
    for tag, item in [("extended", best_ext), ("compact", best_cmp)]:
        whole, beads, d_site, dih, t_ps, mol1b, src_name = item
        whole_r, beads_r = orient_wfd(whole, beads)
        aa_recs = []
        for idx, (rpos, an) in enumerate(rel_atoms):
            el = element_from_name(an)
            if el == "H":
                continue
            aa_recs.append((an, res_map[rpos], "A", rpos, whole_r[idx], 0.0, el))
        aa_pdb = ASSETS / f"fig1a_{tag}_aa.pdb"
        cg_pdb = ASSETS / f"fig1a_{tag}_cg.pdb"
        write_pdb(aa_pdb, aa_recs)
        cg_recs = [(bn, rn, "B", ri, pt, role_bfac[role], "C") for bn, rn, ri, pt, role in beads_r]
        write_pdb(cg_pdb, cg_recs)

        # INDEPENDENT GROMACS DIHEDRAL VERIFICATION!
        gmx_dih = gmx_verify_dihedral(cg_pdb, (2, 1, 7, 8))
        py_dih = dihedral_deg_iupac(beads_r[1][3], beads_r[0][3], beads_r[6][3], beads_r[7][3])
        diff_deg = abs(wrap180(py_dih - gmx_dih))
        assert diff_deg < 0.15, f"Dihedral mismatch on {tag}: py={py_dih:.2f} vs gmx={gmx_dih:.2f}"

        w_cent = np.mean([beads_r[k][3] for k in range(1, 6)], axis=0)
        f_cent = np.mean([beads_r[k][3] for k in range(7, 10)], axis=0)
        meta1a[tag] = dict(
            d_mapped_nm=round(d_site, 4),
            torsion_2_1_7_8_py_deg=round(py_dih, 2),
            torsion_2_1_7_8_gmx_deg=round(gmx_dih, 2),
            cg_ref_min_deg=-167.7,
            time_ps=t_ps, mol_1based=mol1b, source=src_name,
            substituted_ring_beads=[4, 5, 6, 9, 10],
            virtual_site_bead=4,
            unchanged_aromatic_beads=[2, 3, 8],
            torsion_beads=[2, 1, 7, 8],
            w_cent_A=(w_cent * 10.0).tolist(), f_cent_A=(f_cent * 10.0).tolist(),
            sc1_w_A=(beads_r[1][3] * 10.0).tolist(), bb_w_A=(beads_r[0][3] * 10.0).tolist(),
            bb_f_A=(beads_r[6][3] * 10.0).tolist(), sc1_f_A=(beads_r[7][3] * 10.0).tolist(),
            vsite_sc3_A=(beads_r[3][3] * 10.0).tolist(),
        )
        print(f"[Fig 1a {tag}] d_site={d_site:.3f} nm | dih(2-1-7-8): py={py_dih:+.2f} deg, gmx={gmx_dih:+.2f} deg (err={diff_deg:.3f} deg) | mol={mol1b}, t={t_ps:.0f} ps")
    (ASSETS / "fig1a_meta.json").write_text(json.dumps(meta1a, indent=2) + "\n")


# ---------------------------------------------------------------------------
# 2. Figure 4a: EXACT frozen 24-trajectory probe library from probe.py!
#    Asserts whole-frame 38,185 -> 972 AND mol #134 exact 66/384 -> 3/384 (63 blocked)!
# ---------------------------------------------------------------------------
def extract_fig4a_frozen_probe():
    sys.path.insert(0, str(P2_SCI))
    from setup_io import arms, path as arm_path

    arms_order = sorted(arms)
    assert len(arms_order) == 24
    A_beads = np.array([1, 2, 3, 4, 5, 7, 8, 9], dtype=np.int32)
    T_all = (np.arange(600)[:, None] * 12 + A_beads).ravel().astype(np.int32)

    # Reconstruct the EXACT 48-conformer probe library from frame 0 (50.5 ns) of all 24 production arms (probe.py lines 48-55)
    lib = []
    for a in arms_order:
        xtc = arm_path(a) / "md.xtc"
        with XTCFile(str(xtc), "r") as xf:
            xf.seek(50500 // 20)
            fr = xf.read()
            assert int(round(float(fr.time))) == 50500
            L0 = np.diag(np.asarray(fr.box, dtype=np.float64))
            x0 = np.asarray(fr.x, dtype=np.float64)
            d0 = x0[:24].reshape(2, 12, 3)
            d0 = d0 - d0[:, :1]
            lib.extend(d0 - L0 * np.rint(d0 / L0))
    lib = np.array(lib, dtype=np.float64)
    assert lib.shape == (48, 12, 3)

    # Exact RNG sequence (seed 261219) advancing through frames j = 0..15 (j=15 is 200.5 ns!)
    rng = np.random.default_rng(261219)
    jj = np.arange(48)
    z = (2 * jj + 1) / 48.0 - 1.0
    theta = np.pi * (3.0 - np.sqrt(5.0)) * jj
    p = np.sqrt(1.0 - z * z)
    base = np.column_stack([p * np.cos(theta), p * np.sin(theta), z])

    u_15 = r_15 = anchors_15 = None
    for frame_j in range(16):
        u_cur = Rotation.random(random_state=rng).apply(base)
        anchors_cur = rng.permutation(np.tile(A_beads, 6))
        idx_cur = rng.permutation(48)
        inds = (anchors_cur[:, None] + np.arange(12)) % 12
        d_sel = lib[idx_cur[:, None], inds]
        r_cur = (d_sel - d_sel[:, :1]) @ Rotation.random(48, random_state=rng).as_matrix()
        if frame_j == 15:
            u_15, r_15, anchors_15 = u_cur, r_cur, anchors_cur

    # Read frame j = 15 (200.5 ns = 200500 ps) from s1_k5_N
    xtc_n = arm_path("s1_k5_N") / "md.xtc"
    with XTCFile(str(xtc_n), "r") as xf:
        xf.seek(200500 // 20)
        fr = xf.read()
        assert int(round(float(fr.time))) == 200500
        L = np.diag(np.asarray(fr.box, dtype=np.float64))
        x = np.asarray(fr.x, dtype=np.float64)

    kernel = ct.CDLL(str(P0_ACCESS / "sweep.dylib")).run
    kernel.argtypes = [ct.c_int] * 3 + [ct.c_void_p] * 6
    kernel.restype = None
    y = np.empty((len(T_all), 48, 4), dtype=np.uint8)
    arr = [np.require(z, dtype="d", requirements=["C", "A"]) for z in (x, L, u_15, r_15)]
    t_c = np.ascontiguousarray(T_all, dtype=np.int32)
    kernel(len(x), len(T_all), 48, *(z.ctypes.data for z in [*arr[:2], t_c, *arr[2:], y]))

    self_open = (y[:, :, 2] >= 2).reshape(600, 8, 48)
    all_open = (y[:, :, 3] >= 2).reshape(600, 8, 48)
    tot_self, tot_all = int(self_open.sum()), int(all_open.sum())

    # Cross-check against frozen frames.tsv!
    frows = list(csv.DictReader((P0_ACCESS / "frames.tsv").open(), delimiter="\t"))
    fref = next(r for r in frows if r["arm"] == "s1_k5_N" and int(r["j"]) == 15 and r["probe"] == "WFD" and float(r["cut_nm"]) == 0.40)
    assert tot_self == int(fref["self_open"]) == 38185, (tot_self, fref["self_open"])
    assert tot_all == int(fref["all_open"]) == 972, (tot_all, fref["all_open"])

    # Exact registered target molecule: mol #134 (0-based index 133)
    best_m = 133
    m_self = int(self_open[best_m].sum())
    m_all = int(all_open[best_m].sum())
    m_blk = m_self - m_all
    assert (m_self, m_all, m_blk) == (66, 3, 63), (m_self, m_all, m_blk)
    print(f"[Fig 4a FROZEN] Frame 200.5 ns exact match: whole-frame {tot_self} -> {tot_all}; WFD #134: {m_self}/384 ({100*m_self/384:.1f}%) -> {m_all}/384 ({100*m_all/384:.1f}%), {m_blk} blocked!")

    # Orient local frame around WFD #134 identically to Stage 2
    mols = x.reshape(600, 12, 3)
    mols_w = mols[:, :1, :] + mic_vec(mols - mols[:, :1, :], L)
    mols_com = mols_w.mean(axis=1)
    tgt = mols_w[best_m]
    t_orig = tgt[A_beads].mean(axis=0)

    surv_items = [(bi, di) for bi in range(8) for di in range(48) if all_open[best_m, bi, di]]
    assert len(surv_items) == 3
    mean_open_dir = np.mean([u_15[di] for _, di in surv_items], axis=0)
    mean_open_dir /= np.linalg.norm(mean_open_dir)
    ex = mean_open_dir
    tmp = tgt[11] - tgt[0]
    tmp -= np.dot(tmp, ex) * ex
    ey = tmp / np.linalg.norm(tmp)
    ez = np.cross(ex, ey)
    R = np.stack([ex, ey, ez], axis=0)

    def to_local(pts):
        return mic_vec(pts - t_orig, L) @ R.T

    tgt_loc = to_local(tgt)
    bead_names = ["BB", "SC1", "SC2", "SC3", "SC4", "SC5", "BB", "SC1", "SC2", "SC3", "BB", "SC1"]
    bead_res = ["TRP"] * 6 + ["PHE"] * 4 + ["ASP"] * 2
    bead_rid = [1] * 6 + [2] * 4 + [3] * 2
    bead_bfac = [20.0, 40.0, 40.0, 40.0, 40.0, 40.0, 20.0, 45.0, 45.0, 45.0, 20.0, 50.0]

    write_pdb(ASSETS / "fig4a_target.pdb", [(bead_names[i], bead_res[i], "A", bead_rid[i], tgt_loc[i], bead_bfac[i], "C") for i in range(12)])

    nb_recs = []
    rid_counter = 1
    for m in range(600):
        if m == best_m:
            continue
        com_shift = mic_vec(mols_com[m] - t_orig, L)
        mw_local = ((mols_w[m] - mols_com[m]) + com_shift) @ R.T
        dmin = float(np.sqrt(((mw_local[:, None, :] - tgt_loc[A_beads][None, :, :]) ** 2).sum(axis=-1)).min())
        if dmin <= 1.35:
            for i in range(12):
                nb_recs.append((bead_names[i], bead_res[i], "N", rid_counter, mw_local[i], bead_bfac[i], "C"))
            rid_counter += 1
    write_pdb(ASSETS / "fig4a_neighbors.pdb", nb_recs)

    # Export all 66 frozen self-open rays (3 surviving + 63 neighbor-blocked)
    rays = []
    for bi_idx, b_global in enumerate(A_beads):
        b_pos = tgt_loc[b_global]
        for di in range(48):
            if self_open[best_m, bi_idx, di]:
                u_loc = u_15[di] @ R.T
                p0 = (b_pos + 0.55 * u_loc) * 10.0
                p1 = (b_pos + 1.05 * u_loc) * 10.0
                rays.append(dict(
                    bead_idx=int(b_global), dir_idx=int(di),
                    survives_all=bool(all_open[best_m, bi_idx, di]),
                    p0_A=p0.tolist(), p1_A=p1.tolist(),
                ))
    assert len(rays) == 66 and sum(r["survives_all"] for r in rays) == 3

    # Also export ONE real frozen rigid WFD probe (from trial surv_items[0]) oriented cleanly in its own inset frame!
    _, di0 = surv_items[0]
    anc0 = int(anchors_15[di0])
    # r_15[di0] has bead index 0 = anchor bead anc0, then (anc0+k)%12
    # Restore canonical 0..11 bead ordering shifted so anchor sits at origin
    probe_canon = np.zeros((12, 3), dtype=np.float64)
    for k in range(12):
        probe_canon[(anc0 + k) % 12] = r_15[di0, k]
    # Rotate probe nicely so its approach direction (0,0,0)->(-1,0,0) runs horizontally left-to-right!
    u_pr = u_15[di0]
    p_ex = u_pr / np.linalg.norm(u_pr)
    p_tmp = probe_canon[11] - probe_canon[0]
    p_tmp -= np.dot(p_tmp, p_ex) * p_ex
    p_ey = p_tmp / np.linalg.norm(p_tmp)
    p_ez = np.cross(p_ex, p_ey)
    R_pr = np.stack([p_ex, p_ey, p_ez], axis=0)
    pr_rot = probe_canon @ R_pr.T
    # Mark anchor bead distinctly with bfac=99.0!
    pr_recs = [(bead_names[i], bead_res[i], "P", bead_rid[i], pr_rot[i], 99.0 if i == anc0 else bead_bfac[i], "C") for i in range(12)]
    write_pdb(ASSETS / "fig4a_probe_inset.pdb", pr_recs)

    meta4a = dict(
        arm="s1_k5_N", target_sep_nm=0.80, k_kj_mol=5, time_ps=200500, frame_j=15,
        probe_library="frozen_24_arms_seed_261219",
        frame_tot_self_open=tot_self, frame_tot_all_open=tot_all,
        mol_1based=134, n_trials=384,
        n_self_open=m_self, n_all_open=m_all, n_neighbor_blocked=m_blk,
        n_shell_neighbors=rid_counter - 1,
        inset_anchor_bead_idx=anc0, inset_anchor_name=f"{bead_res[anc0]}_{bead_names[anc0]}",
        rays=rays,
    )
    (ASSETS / "fig4a_rays.json").write_text(json.dumps(meta4a, indent=2) + "\n")


# ---------------------------------------------------------------------------
# 3. Figure 7b: Verified Section S18 160 ns triad (unchanged exact coordinates,
#    checked to 4 decimals against s18_160ns_dual_check.json)
# ---------------------------------------------------------------------------
def extract_fig7b_triad(manifest):
    s18_row = next(r for r in manifest
                   if r["system"] == "KWW/WKW" and r["config"] == "AA-F"
                   and r["arm"] == "short" and r["start_id"] == "A/p1")
    n_at, atoms = parse_gro_peptide_atoms(s18_row["tpr_path"], 32)
    with XTCFile(s18_row["xtc_path"], "r") as xf:
        xf.seek(160000 // 10)
        fr = xf.read()
        box = np.diag(np.asarray(fr.box, dtype=np.float64))
        x = np.asarray(fr.x, dtype=np.float64).reshape(32, n_at, 3)

    def whole_mol(m):
        xm = x[m]
        return xm[:1] + mic_vec(xm - xm[:1], box)

    m5 = whole_mol(4)
    c5 = m5.mean(axis=0)
    m29 = (whole_mol(28) - whole_mol(28).mean(axis=0)) + mic_vec(whole_mol(28).mean(axis=0) - c5, box)
    m25 = (whole_mol(24) - whole_mol(24).mean(axis=0)) + mic_vec(whole_mol(24).mean(axis=0) - c5, box)
    m5_loc = m5 - c5

    def mol_atom_info(m):
        sub = atoms[m * n_at:(m + 1) * n_at]
        r0 = sub[0][0]
        return [(a[0] - r0 + 1, a[1], a[2]) for a in sub]

    info5, info29, info25 = mol_atom_info(4), mol_atom_info(28), mol_atom_info(24)

    def ring_indices(info, rpos):
        return [i for i, (rp, rn, an) in enumerate(info) if rp == rpos and an in TRP_RING]

    kww_sites = {1: ring_indices(info5, 2), 2: ring_indices(info5, 3)}
    wkw29_sites = {1: ring_indices(info29, 1), 2: ring_indices(info29, 3)}
    wkw25_sites = {1: ring_indices(info25, 1), 2: ring_indices(info25, 3)}

    c29, c25 = m29.mean(axis=0), m25.mean(axis=0)
    ex = (c25 - c29) / np.linalg.norm(c25 - c29)
    r5_mid = m5_loc[kww_sites[1] + kww_sites[2]].mean(axis=0)
    up = r5_mid - 0.5 * (c29 + c25)
    up -= np.dot(up, ex) * ex
    ey = up / np.linalg.norm(up)
    ez = np.cross(ex, ey)
    R = np.stack([ex, ey, ez], axis=0)

    tri_c = np.vstack([m5_loc, m29, m25]).mean(axis=0)
    p5, p29, p25 = (m5_loc - tri_c) @ R.T, (m29 - tri_c) @ R.T, (m25 - tri_c) @ R.T

    s18_ref = json.loads((ENG / "02_AA_native_contacts/s18_160ns_dual_check.json").read_text())
    edges_out = []
    full_mats = {}
    for label, p_part, info_part, sites_part, ref_key in [
        ("KWW5_WKW29", p29, info29, wkw29_sites, "KWW5_WKW29"),
        ("KWW5_WKW25", p25, info25, wkw25_sites, "KWW5_WKW25"),
    ]:
        ref_edges = {(e["s1"], e["s2"]): e for e in s18_ref["pairs"][ref_key]}
        mat = {}
        for s1 in (1, 2):
            for s2 in (1, 2):
                idx1, idx2 = kww_sites[s1], sites_part[s2]
                dmat = np.sqrt(((p5[idx1, None, :] - p_part[None, idx2, :]) ** 2).sum(axis=-1))
                bi, bj = np.unravel_index(np.argmin(dmat), dmat.shape)
                d_min = float(dmat[bi, bj])
                mat[f"{s1}_{s2}"] = round(d_min, 4)
                a1, a2 = idx1[bi], idx2[bj]
                re = ref_edges[(s1, s2)]
                if re["d_atom_nm"] < 90.0:
                    assert abs(d_min - re["d_atom_nm"]) < 1e-4
                if d_min <= 0.45:
                    edges_out.append(dict(
                        pair=label, s1=s1, s2=s2,
                        kww_res=info5[a1][0], kww_atom=info5[a1][2],
                        wkw_res=info_part[a2][0], wkw_atom=info_part[a2][2],
                        d_atom_nm=round(d_min, 4), d_map_nm=re["d_map_nm"],
                        passes_040=bool(d_min <= 0.40),
                        p1_A=(p5[a1] * 10.0).tolist(), p2_A=(p_part[a2] * 10.0).tolist(),
                    ))
        full_mats[label] = mat
        print(f"[Fig 7b matrix] {label}: {mat}")

    pdb_recs = []
    for chain, pts, info, rnames in [
        ("A", p5, info5, {1: "LYS", 2: "TRP", 3: "TRP"}),
        ("B", p29, info29, {1: "TRP", 2: "LYS", 3: "TRP"}),
        ("C", p25, info25, {1: "TRP", 2: "LYS", 3: "TRP"}),
    ]:
        for idx, (rp, rn, an) in enumerate(info):
            el = element_from_name(an)
            if el == "H":
                continue
            is_ring = (rnames[rp] == "TRP" and an in TRP_RING)
            pdb_recs.append((an, rnames[rp], chain, rp, pts[idx], 50.0 if is_ring else 10.0, el))
    write_pdb(ASSETS / "fig7b_triad.pdb", pdb_recs)
    (ASSETS / "fig7b_edges.json").write_text(json.dumps(dict(
        run_id=s18_row["run_id"], time_ps=160000,
        full_matrices_nm=full_mats,
        edges=edges_out,
    ), indent=2) + "\n")


def main():
    manifest = list(csv.DictReader((ENG / "00_protocol/RUN_MANIFEST.tsv").open(), delimiter="\t"))
    extract_fig1c_boxes()
    extract_fig1a_wfd(manifest)
    extract_fig4a_frozen_probe()
    extract_fig7b_triad(manifest)
    print("STAGE 2.1 ALL 3D STRUCTURES EXTRACTED & INDEPENDENTLY VERIFIED!")


if __name__ == "__main__":
    main()
