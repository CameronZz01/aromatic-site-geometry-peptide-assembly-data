"""Peptide beads on the 1 ns grid (first frame, then 0.5, 1.5, ... ns) from 20 ps trajectories. Reads the source only.

  python extract_grid.py OUTDIR RUN=md.xtc ...     writes RUN__E1_peptide_1ns_grid.xtc and RUN__E_meta.json"""
import hashlib, json, sys
from multiprocessing import Pool
from pathlib import Path
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
OUT, NPEP = Path(sys.argv[1]), 7200


def one(job):
    run, src = job; dst = OUT / f"{run}__E1_peptide_1ns_grid.xtc"; n = 0
    with XTCFile(src) as x, XTCFile(str(dst), "w") as y:
        for i in [0] + list(range(25, len(x.offsets), 50)):          # 20 ps per frame: index 25 is 0.5 ns
            x.seek(i); f = x.read(); ns = f.time / 1000
            if ns > 349.6:
                break
            assert abs(ns - i * 0.02) < 1e-6, (run, i, ns)
            y.write(f.x[:NPEP], f.box, f.step, f.time, f.prec); n += 1
    assert n == 351, (run, n)
    (OUT / f"{run}__E_meta.json").write_text(json.dumps({"source": src.split("/")[-2] + "/md.xtc", "outputs": {"E1_peptide_1ns_grid.xtc": {"sha256": hashlib.sha256(dst.read_bytes()).hexdigest()}}}))
    return run


if __name__ == "__main__":
    OUT.mkdir(parents=True, exist_ok=True)
    with Pool(4) as pool:
        for r in pool.imap_unordered(one, [a.split("=", 1) for a in sys.argv[2:]]):
            print(r, flush=True)
