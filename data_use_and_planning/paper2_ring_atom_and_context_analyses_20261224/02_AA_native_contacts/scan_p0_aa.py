#!/usr/bin/env python3
"""Stage 1.3: Single-pass vectorized P0-AA scanner over all 48 AA intervention trajectories.

Reads frozen 00_protocol/ files, verifies PROTOCOL.sha256 before reading coordinates,
and computes exact native heavy-atom ring contacts (0.40, 0.45, 0.50, 0.55 nm)
simultaneously with Table S2a mapped bead contacts (0.60 nm) across main (10-299 ns)
and shift (310-599 ns) windows.
"""
import csv
import hashlib
import json
import math
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
from scipy import stats as sps

ENG = Path(__file__).resolve().parents[1]
PROTO = ENG / "00_protocol"
OUT = Path(__file__).resolve().parent

CUTS_ATOM = (0.40, 0.45, 0.50, 0.55)
CUT_MAP = 0.60
CUT_LABELS = ("map_0.60", "atom_0.40", "atom_0.45", "atom_0.50", "atom_0.55")
WINS = (("main", 10000, 299000), ("shift", 310000, 599000))

CLASS_MASKS = {
    "NONE": (0,),
    "E1": (1, 2, 4, 8),
    "FOCAL2": (5, 10),
    "PARTNER2": (3, 12),
    "SAME": (9,),
    "CROSS": (6,),
    "E3": (7, 11, 13, 14),
    "E4": (15,),
}
X2_MASKS = (5, 6, 7, 9, 10, 11, 13, 14, 15)
Y2_MASKS = (3, 6, 7, 9, 11, 12, 13, 14, 15)
M_MASKS = (6, 7, 9, 11, 13, 14, 15)

# Precompute all 1,984 ordered intermolecular site pairs (p < q with mol(p) < mol(q))
_P, _Q = [], []
for _m1 in range(32):
    for _m2 in range(_m1 + 1, 32):
        for _s1 in (0, 1):
            for _s2 in (0, 1):
                _P.append(2 * _m1 + _s1)
                _Q.append(2 * _m2 + _s2)
PAIR_P = np.array(_P, dtype=np.int32)
PAIR_Q = np.array(_Q, dtype=np.int32)
PAIR_M1 = PAIR_P // 2
PAIR_M2 = PAIR_Q // 2
PAIR_S1 = PAIR_P % 2
PAIR_S2 = PAIR_Q % 2
HET_PAIR_MASK = (PAIR_M1 < 24) & (PAIR_M2 >= 24)
HET_IDX = np.nonzero(HET_PAIR_MASK)[0]
HET_FLAT = (PAIR_M1[HET_IDX] * 8 + (PAIR_M2[HET_IDX] - 24)).astype(np.int32)
HET_BIT = (1 << (2 * PAIR_S1[HET_IDX] + PAIR_S2[HET_IDX])).astype(np.uint8)


def verify_protocol():
    lines = (PROTO / "PROTOCOL.sha256").read_text(encoding="utf-8").splitlines()
    for line in lines:
        exp, fname = line.split()
        got = hashlib.sha256((PROTO / fname).read_bytes()).hexdigest()
        assert got == exp, f"Protocol hash mismatch: {fname}"


def extract_atom_tables(manifest):
    """Build exact heavy-atom and Table S2a mapped-bead index/weight tables from one verified TPR per (system, config)."""
    tables = {}
    atom_sel = list(csv.DictReader((PROTO / "ATOM_SELECTION.tsv").open(), delimiter="\t"))
    sel_lookup = {(r["system"], r["config"], r["species"], int(r["site_index"])):
                  [int(x) for x in r["atom_indices"].split(",")] for r in atom_sel}

    seen = set()
    for row in manifest:
        key = (row["system"], row["config"])
        if key in seen:
            continue
        seen.add(key)
        with tempfile.TemporaryDirectory() as td:
            gro = Path(td) / "conf.gro"
            subprocess.run(
                ["/opt/homebrew/bin/gmx", "editconf", "-f", row["tpr_path"], "-o", str(gro)],
                check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
            )
            lines = gro.read_text().splitlines()
            nat_tot = int(lines[1].strip())
            atoms = []
            for l in lines[2:2 + nat_tot]:
                rname = l[5:10].strip()
                if rname in ("SOL", "WAT", "TIP3", "OPC", "NA", "CL", "NA+", "CL-", "SOD", "CLA"):
                    break
                atoms.append((int(l[0:5]), rname, l[10:15].strip()))
        n_at = len(atoms) // 32
        assert n_at == int(row["n_atoms"]) // 32
        sp_x, sp_y = row["system"].split("/")

        # Build 64-site heavy-atom index table padded to width 9 (using sentinel -1 -> inf mask)
        # and 64-site mapped-bead construction table (max 5 beads per site, max 4 atoms per bead)
        ring_idx = np.full((64, 9), -1, dtype=np.int32)
        ring_valid = np.zeros((64, 9), dtype=bool)
        map_atom_idx = np.zeros((64, 5, 4), dtype=np.int32)
        map_atom_w = np.zeros((64, 5, 4), dtype=np.float64)
        map_is_vsite = np.zeros((64, 5), dtype=bool)  # Trp SC3 = mean of beads 0,1,3,4
        map_valid = np.zeros((64, 5), dtype=bool)

        for mol in range(32):
            sp = sp_x if mol < 24 else sp_y
            base = mol * n_at
            sub = atoms[base:base + n_at]
            r0 = sub[0][0]
            rel = [(a[0] - r0 + 1, a[2]) for a in sub]
            ring_positions = [pos for pos, ch in enumerate(sp, 1) if ch in ("W", "F")]
            for s_local, rpos in enumerate(ring_positions):
                site = 2 * mol + s_local
                rch = sp[rpos - 1]
                local_ring = sel_lookup[(row["system"], row["config"], sp, s_local + 1)]
                k = len(local_ring)
                ring_idx[site, :k] = [base + i for i in local_ring]
                ring_valid[site, :k] = True

                name_to_global = {an: base + i for i, (rp, an) in enumerate(rel) if rp == rpos}
                if rch == "W":
                    # Table S2a: C=12, N=14
                    bead_defs = [
                        (0, [("CB", 1.0, 12.0), ("CG", 1.0, 12.0)]),
                        (1, [("CD1", 1.0, 12.0), ("NE1", 1.0, 14.0)]),
                        # bead 2 = SC3 virtual site (average of 0, 1, 3, 4)
                        (3, [("CE3", 1.0, 12.0), ("CZ3", 1.0, 12.0)]),
                        (4, [("CZ2", 1.0, 12.0), ("CH2", 1.0, 12.0)]),
                    ]
                    map_valid[site, :5] = True
                    map_is_vsite[site, 2] = True
                else:
                    bead_defs = [
                        (0, [("CB", 1.0, 12.0), ("CG", 1.0, 12.0), ("CD1", 1.0 / 3.0, 12.0), ("CD2", 1.0 / 3.0, 12.0)]),
                        (1, [("CD1", 2.0 / 3.0, 12.0), ("CE1", 1.0, 12.0), ("CZ", 0.5, 12.0)]),
                        (2, [("CD2", 2.0 / 3.0, 12.0), ("CE2", 1.0, 12.0), ("CZ", 0.5, 12.0)]),
                    ]
                    map_valid[site, :3] = True
                for bslot, terms in bead_defs:
                    ws = np.array([coef * mass for _, coef, mass in terms], dtype=np.float64)
                    ws /= ws.sum()
                    for t_i, ((an, _, _), wv) in enumerate(zip(terms, ws)):
                        map_atom_idx[site, bslot, t_i] = name_to_global[an]
                        map_atom_w[site, bslot, t_i] = wv

        tables[key] = dict(
            n_at=n_at,
            ring_idx=ring_idx,
            ring_valid=ring_valid,
            ring_count=ring_valid.sum(axis=1).astype(np.float64),
            map_atom_idx=map_atom_idx,
            map_atom_w=map_atom_w,
            map_is_vsite=map_is_vsite,
            map_valid=map_valid,
            map_count=map_valid.sum(axis=1).astype(np.float64),
        )
    return tables


def mic_vec(d, L):
    return d - L * np.rint(d / L)


def site_pair_min_dist(coords_site, valid_mask, centroids, radii, L, cutoff_max):
    """Exact minimum periodic distance between all 1,984 intermolecular site pairs via lossless triangle-inequality filter.
    Returns float64 array of length 1,984 (entries > cutoff_max are set to 99.0)."""
    d_c = mic_vec(centroids[PAIR_P] - centroids[PAIR_Q], L)
    cent_dist = np.sqrt((d_c * d_c).sum(axis=1))
    cand = np.nonzero(cent_dist <= (radii[PAIR_P] + radii[PAIR_Q] + cutoff_max + 1e-6))[0]
    out = np.full(len(PAIR_P), 99.0, dtype=np.float64)
    if len(cand) == 0:
        return out
    cp = PAIR_P[cand]
    cq = PAIR_Q[cand]
    # [n_cand, K, 3]
    A = coords_site[cp]
    B = coords_site[cq]
    vA = valid_mask[cp]
    vB = valid_mask[cq]
    # Pairwise vector [n_cand, K, K, 3]
    diff = mic_vec(A[:, :, None, :] - B[:, None, :, :], L)
    d2 = (diff * diff).sum(axis=-1)
    pair_ok = vA[:, :, None] & vB[:, None, :]
    d2 = np.where(pair_ok, d2, np.inf)
    out[cand] = np.sqrt(d2.min(axis=(1, 2)))
    return out


def process_one_run(args):
    row, tbl = args
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile

    n_at = tbl["n_at"]
    ring_idx = tbl["ring_idx"]
    ring_idx_safe = np.where(ring_idx >= 0, ring_idx, 0)
    ring_valid = tbl["ring_valid"]
    ring_count = tbl["ring_count"]

    map_atom_idx = tbl["map_atom_idx"]
    map_atom_w = tbl["map_atom_w"]
    map_is_vsite = tbl["map_is_vsite"]
    map_valid = tbl["map_valid"]
    map_count = tbl["map_count"]

    # Accumulators per window and per cutoff label
    results = {}
    s18_detail = None
    is_s18_run = (
        row["system"] == "KWW/WKW"
        and row["config"] == "AA-F"
        and row["arm"] == "short"
        and row["start_id"] == "A/p1"
    )

    with XTCFile(row["xtc_path"], "r") as xf:
        assert len(xf) == 60001
        for wname, t_lo, t_hi in WINS:
            times = range(t_lo, t_hi + 1, 100)
            n_frames = 0
            # Per-cutoff accumulators
            hist16 = {cl: np.zeros(16, dtype=np.int64) for cl in CUT_LABELS}
            # H1: 5 states + sums of N1, N2, I, U, sum(I/U over U>0), count(U>0) for 24 biased molecules
            h1_states = {cl: np.zeros(5, dtype=np.int64) for cl in CUT_LABELS}  # none, one_site, disjoint, single_shared, shared_plus_other
            h1_sums = {cl: np.zeros(6, dtype=np.float64) for cl in CUT_LABELS}  # N1, N2, I, U, sum_O, n_Upos
            # Rule 1 concordance vs map_0.60
            edge_cont = {cl: np.zeros(4, dtype=np.int64) for cl in CUT_LABELS[1:]}   # both, map_only, atom_only, neither
            pair_cont = {cl: np.zeros(4, dtype=np.int64) for cl in CUT_LABELS[1:]}   # heterotypic pair (m>0): both, map_only, atom_only, neither
            conf16 = {cl: np.zeros((16, 16), dtype=np.int64) for cl in CUT_LABELS[1:]}  # [map_mask, atom_mask]

            for tps in times:
                xf.seek(tps // 10)
                fr = xf.read()
                assert abs(float(fr.time) - tps) < 1e-5
                box = np.diag(np.asarray(fr.box, dtype=np.float64))
                # Whole-peptide reconstruction (SI Section S2)
                x = np.asarray(fr.x, dtype=np.float64).reshape(32, n_at, 3)
                whole = (x[:, :1, :] + mic_vec(x - x[:, :1, :], box)).reshape(32 * n_at, 3)

                # 1. Native heavy-atom sites [64, 9, 3]
                r_coords = whole[ring_idx_safe]
                r_coords_masked = np.where(ring_valid[:, :, None], r_coords, 0.0)
                r_cent = r_coords_masked.sum(axis=1) / ring_count[:, None]
                r_rad = np.sqrt(np.where(ring_valid, ((r_coords - r_cent[:, None, :]) ** 2).sum(axis=-1), 0.0)).max(axis=1)
                d_atom = site_pair_min_dist(r_coords, ring_valid, r_cent, r_rad, box, CUTS_ATOM[-1])

                # 2. Mapped beads (Table S2a) [64, 5, 3]
                m_coords = (whole[map_atom_idx] * map_atom_w[:, :, :, None]).sum(axis=2)
                # Fill Trp SC3 virtual site (slot 2) as geometric average of slots 0, 1, 3, 4
                vsite_sites = np.nonzero(map_is_vsite[:, 2])[0]
                if len(vsite_sites):
                    m_coords[vsite_sites, 2, :] = 0.25 * (
                        m_coords[vsite_sites, 0, :]
                        + m_coords[vsite_sites, 1, :]
                        + m_coords[vsite_sites, 3, :]
                        + m_coords[vsite_sites, 4, :]
                    )
                m_coords_masked = np.where(map_valid[:, :, None], m_coords, 0.0)
                m_cent = m_coords_masked.sum(axis=1) / map_count[:, None]
                m_rad = np.sqrt(np.where(map_valid, ((m_coords - m_cent[:, None, :]) ** 2).sum(axis=-1), 0.0)).max(axis=1)
                d_map = site_pair_min_dist(m_coords, map_valid, m_cent, m_rad, box, CUT_MAP)

                # Section S18 160 ns exact dual-criterion check (KWW #5 = mol 4, WKW #29 = mol 28, WKW #25 = mol 24)
                if is_s18_run and wname == "main" and tps == 160000:
                    s18_detail = {"time_ps": 160000, "box_nm": box.tolist(), "pairs": {}}
                    for partner_1b in (29, 25):
                        m1, m2 = 4, partner_1b - 1
                        sub_idx = np.nonzero((PAIR_M1 == m1) & (PAIR_M2 == m2))[0]
                        edges = []
                        for idx in sub_idx:
                            edges.append(dict(
                                s1=int(PAIR_S1[idx]) + 1, s2=int(PAIR_S2[idx]) + 1,
                                d_map_nm=round(float(d_map[idx]), 5),
                                d_atom_nm=round(float(d_atom[idx]), 5),
                            ))
                        s18_detail["pairs"][f"KWW5_WKW{partner_1b}"] = edges

                # Build edge booleans for all 5 definitions
                edges_by_cl = {"map_0.60": d_map <= CUT_MAP}
                for c in CUTS_ATOM:
                    edges_by_cl[f"atom_{c:.2f}"] = d_atom <= c

                # Check monotonicity across the 4 atomic cutoffs
                assert np.all(edges_by_cl["atom_0.40"] <= edges_by_cl["atom_0.45"])
                assert np.all(edges_by_cl["atom_0.45"] <= edges_by_cl["atom_0.50"])
                assert np.all(edges_by_cl["atom_0.50"] <= edges_by_cl["atom_0.55"])

                het_masks = {}
                for cl in CUT_LABELS:
                    eb = edges_by_cl[cl]
                    # Heterotypic 192 pair 4-bit masks
                    hm = np.zeros(192, dtype=np.uint8)
                    he = eb[HET_IDX]
                    if he.any():
                        np.bitwise_or.at(hm, HET_FLAT[he], HET_BIT[he])
                    het_masks[cl] = hm
                    hist16[cl] += np.bincount(hm, minlength=16)

                    # H1: single-molecule states for 24 biased molecules vs ALL 31 other peptides
                    # Build [24, 32] boolean touch for site 0 and site 1 of focal mol u in 0..23
                    touch = np.zeros((24, 2, 32), dtype=bool)
                    active = np.nonzero(eb)[0]
                    if len(active):
                        m1a, m2a = PAIR_M1[active], PAIR_M2[active]
                        s1a, s2a = PAIR_S1[active], PAIR_S2[active]
                        # Contribution to focal m1a (<24) from partner m2a
                        f1 = m1a < 24
                        if f1.any():
                            touch[m1a[f1], s1a[f1], m2a[f1]] = True
                        # Contribution to focal m2a (<24) from partner m1a (homotypic pairs!)
                        f2 = m2a < 24
                        if f2.any():
                            touch[m2a[f2], s2a[f2], m1a[f2]] = True
                    A = touch[:, 0, :]
                    B = touch[:, 1, :]
                    n1 = A.sum(axis=1)
                    n2 = B.sum(axis=1)
                    inter = (A & B).sum(axis=1)
                    union = (A | B).sum(axis=1)
                    # Identity check U = N1 + N2 - I
                    assert np.array_equal(union, n1 + n2 - inter)

                    st_none = union == 0
                    st_one = (union > 0) & ((n1 == 0) | (n2 == 0))
                    st_disj = (n1 > 0) & (n2 > 0) & (inter == 0)
                    st_ss = (inter == 1) & (union == 1)
                    st_spo = (inter >= 1) & (union >= 2)
                    # Exhaustive & mutually exclusive check
                    assert int(st_none.sum() + st_one.sum() + st_disj.sum() + st_ss.sum() + st_spo.sum()) == 24
                    h1_states[cl][0] += int(st_none.sum())
                    h1_states[cl][1] += int(st_one.sum())
                    h1_states[cl][2] += int(st_disj.sum())
                    h1_states[cl][3] += int(st_ss.sum())
                    h1_states[cl][4] += int(st_spo.sum())
                    h1_sums[cl][0] += float(n1.sum())
                    h1_sums[cl][1] += float(n2.sum())
                    h1_sums[cl][2] += float(inter.sum())
                    h1_sums[cl][3] += float(union.sum())
                    upos = union > 0
                    if upos.any():
                        h1_sums[cl][4] += float((inter[upos] / union[upos]).sum())
                        h1_sums[cl][5] += float(upos.sum())

                # Rule 1 concordance (mapped 0.60 vs each atomic cutoff)
                em = edges_by_cl["map_0.60"]
                hm_map = het_masks["map_0.60"]
                hp_map = hm_map > 0
                for cl in CUT_LABELS[1:]:
                    ea = edges_by_cl[cl]
                    edge_cont[cl][0] += int((em & ea).sum())
                    edge_cont[cl][1] += int((em & ~ea).sum())
                    edge_cont[cl][2] += int((~em & ea).sum())
                    edge_cont[cl][3] += int((~em & ~ea).sum())

                    hm_a = het_masks[cl]
                    hp_a = hm_a > 0
                    pair_cont[cl][0] += int((hp_map & hp_a).sum())
                    pair_cont[cl][1] += int((hp_map & ~hp_a).sum())
                    pair_cont[cl][2] += int((~hp_map & hp_a).sum())
                    pair_cont[cl][3] += int((~hp_map & ~hp_a).sum())
                    np.add.at(conf16[cl], (hm_map, hm_a), 1)

                n_frames += 1

            assert n_frames == 2891
            results[wname] = {
                "n_frames": n_frames,
                "hist16": {cl: hist16[cl].tolist() for cl in CUT_LABELS},
                "h1_states": {cl: h1_states[cl].tolist() for cl in CUT_LABELS},
                "h1_sums": {cl: h1_sums[cl].tolist() for cl in CUT_LABELS},
                "edge_cont": {cl: edge_cont[cl].tolist() for cl in CUT_LABELS[1:]},
                "pair_cont": {cl: pair_cont[cl].tolist() for cl in CUT_LABELS[1:]},
                "conf16": {cl: conf16[cl].tolist() for cl in CUT_LABELS[1:]},
            }

    return row["run_id"], row, results, s18_detail


def paired_ci(diffs):
    x = np.asarray(diffs, dtype=np.float64)
    assert len(x) == 6
    m = float(x.mean())
    sd = float(x.std(ddof=1))
    hw = float(sps.t.ppf(0.975, 5) * sd / math.sqrt(6))
    return m, m - hw, m + hw, float(x.min()), float(x.max())


def welch_ci(a, b):
    """Two-sample Welch 95% t interval for mean(a) - mean(b) over independent 6-start arrays."""
    xa, xb = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
    va, vb = float(xa.var(ddof=1)), float(xb.var(ddof=1))
    na, nb = len(xa), len(xb)
    diff = float(xa.mean() - xb.mean())
    se2 = va / na + vb / nb
    se = math.sqrt(se2)
    df = (se2 ** 2) / (((va / na) ** 2) / (na - 1) + ((vb / nb) ** 2) / (nb - 1)) if se2 > 0 else (na + nb - 2)
    hw = float(sps.t.ppf(0.975, df) * se)
    return diff, diff - hw, diff + hw, df


def run_metrics(rec, cl):
    h = np.asarray(rec["hist16"][cl], dtype=np.int64)
    T = int(h.sum())
    assert T == 192 * 2891
    D = int(h[1:].sum())
    assert D > 0, f"Zero contacting heterotypic pairs at {cl}"
    x2_cnt = int(sum(h[i] for i in X2_MASKS))
    y2_cnt = int(sum(h[i] for i in Y2_MASKS))
    m_cnt = int(sum(h[i] for i in M_MASKS))
    f2_cnt = int(h[5] + h[10])
    p2_cnt = int(h[3] + h[12])
    e1_cnt = int(h[1] + h[2] + h[4] + h[8])

    st = np.asarray(rec["h1_states"][cl], dtype=np.int64)
    N_mol = int(st.sum())
    assert N_mol == 24 * 2891
    s = rec["h1_sums"][cl]
    n1_mean, n2_mean, i_mean, u_mean = s[0] / N_mol, s[1] / N_mol, s[2] / N_mol, s[3] / N_mol
    o_mean = (s[4] / s[5]) if s[5] > 0 else float("nan")

    return dict(
        T=T, D=D,
        h1_none_pct=100 * st[0] / N_mol,
        h1_one_site_pct=100 * st[1] / N_mol,
        h1_disjoint_pct=100 * st[2] / N_mol,
        h1_single_shared_pct=100 * st[3] / N_mol,
        h1_shared_plus_other_pct=100 * st[4] / N_mol,
        h1_both_engaged_pct=100 * (st[2] + st[3] + st[4]) / N_mol,
        N1=n1_mean, N2=n2_mean, L=n1_mean + n2_mean, I=i_mean, U=u_mean, O_pct=100 * o_mean,
        X2_cont_pct=100 * x2_cnt / D,
        Y2_cont_pct=100 * y2_cnt / D,
        X_minus_Y_cont_pp=100 * (x2_cnt - y2_cnt) / D,
        M_cont_pct=100 * m_cnt / D,
        F2_cont_pct=100 * f2_cnt / D,
        P2_cont_pct=100 * p2_cnt / D,
        E1_cont_pct=100 * e1_cnt / D,
        X2_all_pct=100 * x2_cnt / T,
        Y2_all_pct=100 * y2_cnt / T,
        M_all_pct=100 * m_cnt / T,
        SX_mol=x2_cnt / (24 * 2891),
        SY_mol=y2_cnt / (8 * 2891),
    )


def main():
    t0 = time.time()
    verify_protocol()
    manifest = list(csv.DictReader((PROTO / "RUN_MANIFEST.tsv").open(), delimiter="\t"))
    assert len(manifest) == 48
    tables = extract_atom_tables(manifest)
    print(f"Protocol verified & 4 atom tables built in {time.time() - t0:.1f}s. Scanning 48 runs...", flush=True)

    tasks = [(row, tables[(row["system"], row["config"])]) for row in manifest]
    all_raw = {}
    s18_out = None
    with ProcessPoolExecutor(max_workers=8) as ex:
        for done_i, (rid, row, res, s18) in enumerate(ex.map(process_one_run, tasks), 1):
            all_raw[rid] = dict(meta=row, windows=res)
            if s18 is not None:
                s18_out = s18
            if done_i % 8 == 0 or done_i == 48:
                print(f"  Completed {done_i}/48 runs ({time.time() - t0:.1f}s)", flush=True)

    # Save compact full raw integer counts JSON (all 48 runs, both windows, 16-state hists, 16x16 concordance)
    (OUT / "raw_counts_48runs.json").write_text(json.dumps(all_raw, indent=1) + "\n", encoding="utf-8")
    if s18_out is not None:
        (OUT / "s18_160ns_dual_check.json").write_text(json.dumps(s18_out, indent=2) + "\n", encoding="utf-8")

    # Build clean per-run TSV, paired-response TSV, summary TSV, cross-model Welch TSV, and Rule 1 concordance TSV
    per_run_rows = []
    for rid in sorted(all_raw):
        meta = all_raw[rid]["meta"]
        for wname in ("main", "shift"):
            rec = all_raw[rid]["windows"][wname]
            for cl in CUT_LABELS:
                m = run_metrics(rec, cl)
                per_run_rows.append(dict(
                    run_id=rid, system=meta["system"], config=meta["config"], arm=meta["arm"],
                    start_id=meta["start_id"], window=wname, criterion=cl, **m
                ))
    with (OUT / "per_run_metrics.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(per_run_rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(per_run_rows)

    # Index by (system, config, arm, start_id, window, criterion)
    by_key = {(r["system"], r["config"], r["arm"], r["start_id"], r["window"], r["criterion"]): r for r in per_run_rows}
    starts = ["A/p1", "A/p2", "A/p3", "B/p1", "B/p2", "B/p3"]
    arm_pairs = {"WFD/WDF": ("near", "far"), "KWW/WKW": ("short", "mid")}
    metrics_to_diff = [
        "h1_none_pct", "h1_one_site_pct", "h1_disjoint_pct", "h1_single_shared_pct",
        "h1_shared_plus_other_pct", "h1_both_engaged_pct", "N1", "N2", "L", "I", "U", "O_pct",
        "X2_cont_pct", "Y2_cont_pct", "X_minus_Y_cont_pp", "M_cont_pct",
        "F2_cont_pct", "P2_cont_pct", "E1_cont_pct",
        "X2_all_pct", "Y2_all_pct", "M_all_pct", "SX_mol", "SY_mol",
    ]

    paired_rows = []
    summary_rows = []
    welch_rows = []
    for wname in ("main", "shift"):
        for cl in CUT_LABELS:
            for sys_name, (a_hi, a_lo) in arm_pairs.items():
                by_cfg_diffs = {"AA-C": {k: [] for k in metrics_to_diff}, "AA-F": {k: [] for k in metrics_to_diff}}
                for cfg in ("AA-C", "AA-F"):
                    for st in starts:
                        r_hi = by_key[(sys_name, cfg, a_hi, st, wname, cl)]
                        r_lo = by_key[(sys_name, cfg, a_lo, st, wname, cl)]
                        prow = dict(window=wname, criterion=cl, system=sys_name, config=cfg, start_id=st)
                        for k in metrics_to_diff:
                            dval = r_hi[k] - r_lo[k]
                            prow["d_" + k] = dval
                            by_cfg_diffs[cfg][k].append(dval)
                        prow["d_SX_minus_SY_mol"] = prow["d_SX_mol"] - prow["d_SY_mol"]
                        paired_rows.append(prow)
                    # Summarize 6 paired starts
                    for k in metrics_to_diff:
                        vals = by_cfg_diffs[cfg][k]
                        m, lo, hi, mn, mx = paired_ci(vals)
                        n_pos = sum(v > 0 for v in vals)
                        n_neg = sum(v < 0 for v in vals)
                        summary_rows.append(dict(
                            window=wname, criterion=cl, system=sys_name, config=cfg, metric=k,
                            mean=m, ci95_lo=lo, ci95_hi=hi, min=mn, max=mx, n_pos=n_pos, n_neg=n_neg,
                        ))
                    # Also summarize SX_mol - SY_mol response
                    sx_sy = [a - b for a, b in zip(by_cfg_diffs[cfg]["SX_mol"], by_cfg_diffs[cfg]["SY_mol"])]
                    m, lo, hi, mn, mx = paired_ci(sx_sy)
                    summary_rows.append(dict(
                        window=wname, criterion=cl, system=sys_name, config=cfg, metric="SX_minus_SY_mol",
                        mean=m, ci95_lo=lo, ci95_hi=hi, min=mn, max=mx,
                        n_pos=sum(v > 0 for v in sx_sy), n_neg=sum(v < 0 for v in sx_sy),
                    ))
                # Between-model Welch t CI (AA-F minus AA-C) on key H1/H2/H3 metrics
                for k in ("h1_shared_plus_other_pct", "U", "X_minus_Y_cont_pp", "M_cont_pct", "M_all_pct", "Y2_all_pct"):
                    diff, lo, hi, df = welch_ci(by_cfg_diffs["AA-F"][k], by_cfg_diffs["AA-C"][k])
                    welch_rows.append(dict(
                        window=wname, criterion=cl, system=sys_name, metric=k,
                        aaf_minus_aac=diff, ci95_lo=lo, ci95_hi=hi, welch_df=df,
                    ))

    for fname, rows_out in [
        ("paired_start_diffs.tsv", paired_rows),
        ("summary_responses.tsv", summary_rows),
        ("cross_model_welch.tsv", welch_rows),
    ]:
        with (OUT / fname).open("w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows_out[0]), delimiter="\t", lineterminator="\n")
            w.writeheader()
            w.writerows(rows_out)

    # Rule 1 concordance summary TSV (by system, config, arm, window, cutoff)
    conc_rows = []
    for wname in ("main", "shift"):
        for cl in CUT_LABELS[1:]:
            for sys_name in ("WFD/WDF", "KWW/WKW"):
                for cfg in ("AA-C", "AA-F"):
                    for arm in arm_pairs[sys_name]:
                        sub_rids = [rid for rid, v in all_raw.items()
                                    if (v["meta"]["system"], v["meta"]["config"], v["meta"]["arm"]) == (sys_name, cfg, arm)]
                        assert len(sub_rids) == 6
                        ec = np.zeros(4, dtype=np.int64)
                        pc = np.zeros(4, dtype=np.int64)
                        cm = np.zeros((16, 16), dtype=np.int64)
                        for rid in sub_rids:
                            rec = all_raw[rid]["windows"][wname]
                            ec += np.asarray(rec["edge_cont"][cl], dtype=np.int64)
                            pc += np.asarray(rec["pair_cont"][cl], dtype=np.int64)
                            cm += np.asarray(rec["conf16"][cl], dtype=np.int64)
                        e_jacc = ec[0] / (ec[0] + ec[1] + ec[2])
                        p_jacc = pc[0] / (pc[0] + pc[1] + pc[2])
                        p_rec_of_map = pc[0] / (pc[0] + pc[1])
                        p_prec_of_atom = pc[0] / (pc[0] + pc[2])
                        tot_pairs = int(cm.sum())
                        exact_all = float(np.trace(cm) / tot_pairs)
                        both_sub = cm[1:, 1:]
                        exact_both = float(np.trace(both_sub) / both_sub.sum())
                        conc_rows.append(dict(
                            window=wname, criterion=cl, system=sys_name, config=cfg, arm=arm,
                            edge_both=int(ec[0]), edge_map_only=int(ec[1]), edge_atom_only=int(ec[2]), edge_jaccard=e_jacc,
                            pair_both=int(pc[0]), pair_map_only=int(pc[1]), pair_atom_only=int(pc[2]),
                            pair_jaccard=p_jacc, pair_recall_of_map=p_rec_of_map, pair_precision_of_atom=p_prec_of_atom,
                            layout_exact_all_pct=100 * exact_all, layout_exact_given_both_contact_pct=100 * exact_both,
                        ))
    with (OUT / "concordance_summary.tsv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(conc_rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(conc_rows)

    print(f"ALL DONE in {time.time() - t0:.1f}s! Outputs written to {OUT}")


if __name__ == "__main__":
    main()
