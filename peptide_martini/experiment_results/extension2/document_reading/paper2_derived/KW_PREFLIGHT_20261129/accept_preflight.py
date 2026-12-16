#!/usr/bin/env python3
"""Technical acceptance of one two-arm KWW/WKW preflight under PREFLIGHT_READ_RULE_v1_2026-11-29.md.

  accept_preflight.py selftest AA_F|AA_C        synthetic checks + Boolean-contact parity on the parent state
  accept_preflight.py accept AA_F|AA_C DIR      DIR = collected capsule (short/, mid/, PLAN.json, ...)

Reads ring distances, pull forces, energies and a Boolean "pair in contact" only. No site keys, partner
counts or layouts are formed from preflight trajectories. The Boolean kernel and the frozen adapter are
the expert line's (pilot/boolean_contact_reference.py, package/reader_aa/hetero_adapter.py), imported read-only."""
import importlib.util
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
D2 = HERE.parent
PACK = D2 / "PARATERA_CLUSTER_20261023/HETERO_AA24_CG6_20261110"
SPECIES = ["KWW"] * 24 + ["WKW"] * 8
WALLS = {"short": (0.51, 0.74), "mid": (0.86, 0.99)}
ACCEPT = {"short": (0.50, 0.75), "mid": (0.85, 1.00)}
ALL_T = np.arange(0, 50001, 10)
PARENT = {"AA_F": HERE / "parents/hetaa__K24W08__AA_F__N32__HIGH__A__p1/npt.gro",
          "AA_C": D2 / "JOINT_USE_PROSPECTIVE_PANEL/parents/hetaa__K24W08__AA_C__N32__HIGH__A__p1/npt.gro"}
RULE_SHA_FILE = HERE / "capsule_src/PREFLIGHT_READ_RULE_v1_2026-11-29.md"


def require(ok, why):
    if not ok:
        raise ValueError(why)


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    sys.dont_write_bytecode = True
    spec.loader.exec_module(mod)
    return mod


def kernel():
    return load(D2 / "JOINT_USE_PROSPECTIVE_PANEL/pilot/boolean_contact_reference.py", "root_boolean_kernel")


def reader_for(cfg):
    frozen = load(PACK / "package/reader_aa/hetero_adapter.py", "frozen_adapter_" + cfg)
    reader = frozen.MixedFrameReader(PARENT[cfg], SPECIES, cfg.replace("_", "-"), ("M3",))
    ids = np.asarray([reader.context[s]["models"]["M3"]["select"] for s in SPECIES])
    require(ids.shape == (32, 10), "ten side-chain beads per peptide")
    return reader, ids


def boolean_frame(reader, ids, K, coords, box):
    whole, beads, _ = reader.mapped_frame(coords, box)
    selected = beads["M3"][np.arange(32)[:, None], ids]
    return K.contact_boolean(selected, box), whole


def ring_distance(reader, whole, box):
    """Trp2-Trp3 ring-centre distance of the 24 KWW from unwrapped molecules (independent of the pull code)."""
    out = np.empty(24)
    rings = reader.context["KWW"]["rings"]
    for i in range(24):
        c = [np.asarray(whole[i])[np.asarray(r)].mean(axis=0) for r in rings]
        d = c[0] - c[1]
        out[i] = np.linalg.norm(d - box * np.rint(d / box))
    return out


def coverage(r, contact, arm):
    """r [T,24]; contact [T,24,8] bool. Shares against the acceptance band of the arm."""
    lo, hi = ACCEPT[arm]
    def pop(v):
        n = int(v.size)
        if n == 0:
            return dict(n=0, in_band=None, severe=None, outside_reference=None)
        return dict(n=n, in_band=float(((v >= lo) & (v < hi)).mean()), severe=float(((v < lo - 0.02) | (v > hi + 0.02)).mean()),
                    outside_reference=float(((v < 0.50) | (v >= 1.00)).mean()))
    rc = np.repeat(r[:, :, None], 8, axis=2)[contact]
    return dict(molecule_times=pop(r.ravel()), contact_pair_times=pop(rc)), rc


def selftest(cfg):
    K = kernel()
    report = dict(K.selftest())
    reader, ids = reader_for(cfg)
    coords = np.asarray([a["position_nm"] for a in reader.atoms[:reader.peptide_atoms]])
    hits, whole = boolean_frame(reader, ids, K, coords, reader.initial_box)
    selected = reader.mapped_frame(coords, reader.initial_box)[1]["M3"][np.arange(32)[:, None], ids]
    ea = reader.frozen.site_partner_sets_with_residue_keys(selected.reshape(-1, 3), reader.initial_box, 32, reader.counts["M3"], 0.60)[1]
    expected = np.asarray([[(i, j) in ea for j in range(24, 32)] for i in range(24)])
    require(np.array_equal(expected, hits), "Boolean kernel differs from the frozen oracle on the parent state")
    r0 = ring_distance(reader, whole, np.asarray(reader.initial_box))
    rng = np.random.default_rng(7)
    r = rng.uniform(0.45, 1.05, size=(11, 24))
    c = rng.random((11, 24, 8)) < 0.1
    got, rc = coverage(r, c, "short")
    brute = [r[t, i] for t in range(11) for i in range(24) for j in range(8) if c[t, i, j]]
    require(len(brute) == got["contact_pair_times"]["n"] and
            abs(np.mean([(0.50 <= d < 0.75) for d in brute]) - got["contact_pair_times"]["in_band"]) < 1e-12, "coverage arithmetic")
    report.update(configuration=cfg, parent_bits_checked=int(expected.size), parent_contacts=int(hits.sum()),
                  parent_ring_distance_nm=[float(r0.min()), float(r0.max())], coverage_arithmetic="PASS")
    print(json.dumps(report, indent=1))


def xvg(path):
    s = Path(path).read_text()
    legend = re.findall(r'(?m)^\s*@\s+s(\d+)\s+legend\s+"(\d+)"\s*$', s)
    require([(int(a), int(b)) for a, b in legend] == list(enumerate(range(1, 73))), f"{path}: pull coordinates")
    a = np.loadtxt([ln for ln in s.splitlines() if ln.strip() and not ln.startswith(("@", "#"))])
    return a


def energies(edr):
    gmx = "gmx"
    with tempfile.TemporaryDirectory(prefix="kwpre_en_") as tmp:
        out = Path(tmp) / "e.xvg"
        p = subprocess.run([gmx, "energy", "-f", str(edr), "-o", str(out)], input="Temperature\nPressure\nBox-X\nPotential\n\n",
                           text=True, capture_output=True, timeout=600)
        require(p.returncode == 0 and out.exists(), "gmx energy failed: " + p.stderr[-500:])
        rows = np.loadtxt([ln for ln in out.read_text().splitlines() if ln.strip() and not ln.startswith(("@", "#"))])
        names = re.findall(r'(?m)^@ s\d+ legend "([^"]+)"', out.read_text())
    return names, rows


def natural_bins(cfg):
    """Six-parent equal-weight joint share by 0.05 nm bin of KWW ring distance (already-read natural boxes)."""
    L = load(D2 / "DEEPER_PHENOMENON_20261127/deeper_lib.py", "deeper_lib_ro")
    runs = L.load()
    g = L.group(runs, "NAT_KW", "K24W08", cfg.replace("_", "-"), "nat")
    table = {}
    for b in range(10, 20):
        vals = []
        for r in g:
            rw = r["main"]
            sel = rw["bx"] == b
            n = rw["n"][sel].sum()
            if n >= 100:
                vals.append(rw["n"][sel & np.isin(rw["m"], L.MSL)].sum() / n)
        table[b] = float(np.mean(vals)) if len(vals) >= 4 else None
    return table


def accept(cfg, root):
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    root = Path(root)
    plan = json.loads((root / "PLAN.json").read_text())
    require(plan["configuration"] == cfg and plan["walls_nm"] == {k: list(v) for k, v in WALLS.items()} and
            plan["steps"] == 25000000, "plan")
    import hashlib
    require(hashlib.sha256((root / "PREFLIGHT_READ_RULE_v1_2026-11-29.md").read_bytes()).hexdigest() == plan["read_rule_sha256"] ==
            hashlib.sha256(RULE_SHA_FILE.read_bytes()).hexdigest(), "read rule identity")
    K = kernel()
    reader, ids = reader_for(cfg)
    nat = natural_bins(cfg)
    out = dict(configuration=cfg, parent=plan["parent"], rule_sha256=plan["read_rule_sha256"], arms={})
    hist = {}
    for arm in ("short", "mid"):
        d = root / arm
        lo, hi = WALLS[arm]
        res = dict(items={})
        end = (d / "ENDPOINT.txt").read_text().strip() if (d / "ENDPOINT.txt").exists() else "missing"
        reached = end == "step 25000000 time_ps 50000 single 1 reached_50ns yes"
        log = (d / "md.log").read_text(errors="replace") if (d / "md.log").exists() else ""
        res["endpoint"] = end
        res["items"]["1_endpoint"] = bool(reached and "Finished mdrun" in log)
        if not reached:
            res["verdict"] = "NOT_EVALUABLE"
            out["arms"][arm] = res
            continue
        x = xvg(d / "md_pullx.xvg")
        f = xvg(d / "md_pullf.xvg")
        ok_shape = x.shape == (5001, 73) and f.shape == (5001, 73) and np.array_equal(x[:, 0], ALL_T) and np.array_equal(f[:, 0], ALL_T) and np.isfinite(x).all() and np.isfinite(f).all()
        r = x[:, 1:25]
        ramp = np.maximum(0, 1 - ALL_T[:, None] / 1000.0)
        err = max(np.abs(x[:, 25:49] - r - lo * ramp).max(), np.abs(x[:, 49:73] - r + (1.40 - hi) * ramp).max())
        f0 = float(np.abs(f[0, 1:]).max())
        res["pull"] = dict(shape_ok=bool(ok_shape), max_transformation_error_nm=float(err), max_initial_force=f0,
                           max_force_after_ramp=float(np.abs(f[ALL_T > 1000, 1:]).max()))
        res["items"]["2_pull_output"] = bool(ok_shape and err <= 0.0002 and f0 <= 1e-6)
        names, e = energies(d / "md.edr")
        col = {n: i + 1 for i, n in enumerate(names)}
        t_e = e[:, 0]
        temps = {w: float(e[(t_e >= a) & (t_e <= b), col["Temperature"]].mean()) for w, (a, b) in (("10-15", (10000, 15000)), ("40-50", (40000, 50000)))}
        finite = bool(np.isfinite(e).all() and (e[:, col["Box-X"]] > 0).all())
        warn = re.findall(r"(?mi)LINCS WARNING|SETTLE ERROR|Fatal error|Segmentation fault", log + (d / "mdrun.err").read_text(errors="replace"))
        res["energy"] = dict(mean_temperature_K=temps, finite=finite, box_x_nm=[float(e[:, col["Box-X"]].min()), float(e[:, col["Box-X"]].max())],
                             mean_pressure_bar_40_50=float(e[(t_e >= 40000), col["Pressure"]].mean()), log_matches=len(warn))
        res["items"]["3_energy_and_log"] = bool(all(abs(v - 303) <= 1.5 for v in temps.values()) and finite and not warn)
        # contacts and independent ring distances on the 100 ps grid, 10-50 ns
        grid = np.arange(10000, 50001, 100)
        contact = np.zeros((len(grid), 24, 8), dtype=bool)
        r_xtc = np.empty((len(grid), 24))
        with XTCFile(str(d / "md.xtc"), "r") as fh:
            require(len(fh) == 5001, "xtc frames")
            for k, tps in enumerate(grid):
                fh.seek(int(tps // 10))
                fr = fh.read()
                require(abs(float(fr.time) - tps) < 1e-6, "xtc time")
                box = np.diag(np.asarray(fr.box, dtype=float))
                hits, whole = boolean_frame(reader, ids, K, np.asarray(fr.x, dtype=float), box)
                contact[k] = hits
                r_xtc[k] = ring_distance(reader, whole, box)
        r_grid = r[(ALL_T >= 10000) & (ALL_T % 100 == 0)]
        dev = float(np.abs(r_xtc - r_grid).max())
        res["items"]["4_independent_ring_distance"] = bool(dev <= 0.002)
        res["independent_ring_distance_max_dev_nm"] = dev
        windows = {"10-15": (0, 51), "40-50": (300, 401)}
        windows.update({f"{10 + 5 * k}-{15 + 5 * k}": (50 * k, 50 * k + (51 if k == 7 else 50)) for k in range(8)})
        res["windows"] = {}
        for w, (a, b) in windows.items():
            cov, rc = coverage(r_grid[a:b], contact[a:b], arm)
            res["windows"][w] = cov
        cov, rc = coverage(r_grid[300:401], contact[300:401], arm)
        blocks = [int(contact[300 + 10 * k:300 + 10 * k + (11 if k == 9 else 10)].sum()) for k in range(10)]
        res["contact_by_1ns_block_40_50"] = blocks
        m, c = cov["molecule_times"], cov["contact_pair_times"]
        res["items"]["5_molecule_coverage"] = bool(m["in_band"] >= 0.90 and m["severe"] <= 0.01)
        res["items"]["6_contact_coverage"] = bool(c["n"] > 0 and c["in_band"] >= 0.90 and c["severe"] <= 0.01)
        res["items"]["7_contact_support"] = bool(c["n"] >= 200 and min(blocks) >= 20)
        res["items"]["8_reference_range"] = bool(c["n"] > 0 and c["outside_reference"] <= 0.01)
        h = np.bincount(np.floor(rc / 0.05).astype(int), minlength=24)[:24]
        hist[arm] = h
        res["contact_ring_distance_histogram_0p05nm_from_0"] = h.tolist()
        res["verdict"] = "PASS" if all(res["items"].values()) else "FAIL"
        out["arms"][arm] = res
    if set(hist) == {"short", "mid"}:
        ref = {}
        for arm, h in hist.items():
            w = np.array([h[b] if nat.get(b) is not None else 0 for b in range(24)], dtype=float)
            ref[arm] = dict(value=float(sum(w[b] * nat[b] for b in range(10, 20) if nat.get(b) is not None) / w.sum()) if w.sum() else None,
                            weight_covered=float(w.sum() / h.sum()) if h.sum() else None)
        out["item9_reweighted_natural_reference"] = dict(natural_joint_share_by_bin={str(k): v for k, v in nat.items()}, arms=ref,
                                                         short_minus_mid=(ref["short"]["value"] - ref["mid"]["value"]) if None not in (ref["short"]["value"], ref["mid"]["value"]) else None)
    verdicts = [a["verdict"] for a in out["arms"].values()]
    out["verdict"] = "NOT_EVALUABLE" if "NOT_EVALUABLE" in verdicts else ("PASS" if verdicts == ["PASS", "PASS"] else "FAIL")
    print(json.dumps(out, indent=1, allow_nan=False))


if __name__ == "__main__":
    require(len(sys.argv) >= 3 and sys.argv[1] in ("selftest", "accept") and sys.argv[2] in WALLS.keys() | {"AA_F", "AA_C"}, __doc__)
    if sys.argv[1] == "selftest":
        selftest(sys.argv[2])
    else:
        accept(sys.argv[2], sys.argv[3])
