"""Aggregation propensity, AP = SASA(first production frame) / SASA(later), as used to screen short peptides.

gmx sasa on the peptide beads only. Probe radius 0.14 nm (gmx default, used in the Martini 3 short-peptide study) and
0.191 nm (a tiny bead). Bead radii follow the Martini 3 size classes: regular 0.264, small 0.230, tiny 0.191 nm.

  python aggregation_propensity.py JOBS.json WORKDIR OUT.tsv
JOBS.json: list of {system, arm, start, xtc, itp, n}. Reads trajectories; writes only to WORKDIR and OUT.tsv."""
import csv, json, re, subprocess, sys
from multiprocessing import Pool
from pathlib import Path
import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
WORK, OUT = Path(sys.argv[2]), Path(sys.argv[3])


def beads(itp):
    sec, out = None, []
    for line in open(itp, encoding="utf8", errors="replace"):
        s = line.split(";")[0].strip()
        if m := re.match(r"\[\s*(\w+)\s*\]", s):
            sec = m[1]
        elif s and sec == "atoms" and not s.startswith("#"):
            out.append(s.split()[1])
    return out


def one(job):
    d = WORK / f"{job['system']}_{job['arm']}_{job['start']}"; d.mkdir(parents=True, exist_ok=True)
    t = beads(job["itp"]); nb, n = len(t), job["n"]
    rad = [0.230 if b[0] == "S" else 0.191 if b[0] == "T" else 0.264 for b in t]
    (d / "vdwradii.dat").write_text("".join(f"???  B{i:02d}  {r}\n" for i, r in enumerate(rad)))
    (d / "p.gro").write_text(f"x\n{n * nb}\n" + "".join(f"{(m + 1) % 100000:5d}PEP    B{i:02d}{(m * nb + i + 1) % 100000:5d}{0:8.3f}{0:8.3f}{0:8.3f}\n" for m in range(n) for i in range(nb)) + "   20.0 20.0 20.0\n")
    with XTCFile(str(job["xtc"])) as x, XTCFile(str(d / "p.xtc"), "w") as y:
        for f in x:
            ns = f.time / 1000
            if ns == 0 or (50 < ns < 350 and abs(ns % 1 - 0.5) < 1e-3):
                y.write(f.x[:n * nb], f.box, f.step, f.time, 1000)
    row = dict(system=job["system"], arm=job["arm"], start=job["start"])
    for probe in (0.14, 0.191):
        r = subprocess.run(["gmx", "sasa", "-quiet", "-f", "p.xtc", "-s", "p.gro", "-surface", "all", "-probe", str(probe), "-ndots", "60", "-o", f"s{probe}.xvg", "-xvg", "none", "-tu", "ns"], cwd=d, capture_output=True, text=True)
        assert r.returncode == 0, r.stderr[-600:]
        a = np.loadtxt(d / f"s{probe}.xvg")[:, :2]; assert len(a) == 301 and a[0, 0] == 0
        row |= {f"sasa0_{probe}": a[0, 1], f"sasa_window_{probe}": a[1:, 1].mean(), f"AP_window_{probe}": a[0, 1] / a[1:, 1].mean(), f"AP_last50_{probe}": a[0, 1] / a[-50:, 1].mean()}
    (d / "p.xtc").unlink()
    return row


if __name__ == "__main__":
    with Pool(7) as pool:
        rows = pool.map(one, json.load(open(sys.argv[1])), chunksize=1)
    with OUT.open("w", newline="") as f:
        w = csv.DictWriter(f, rows[0].keys(), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(rows)
    for r in rows:
        print(r["system"], r["arm"], r["start"], *(f"{k}={v:.4f}" for k, v in r.items() if k.startswith("AP")))
