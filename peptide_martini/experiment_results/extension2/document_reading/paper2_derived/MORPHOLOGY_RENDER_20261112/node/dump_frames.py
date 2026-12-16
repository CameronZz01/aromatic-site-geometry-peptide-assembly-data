#!/usr/bin/env python3
"""Dump the peptide-bead coordinates of a few frames of md.xtc for rendering. Read-only on the run folders; writes only under --out.

  python -I -B dump_frames.py --runs RUNS.txt --out OUT          RUNS.txt: one line per run, "<run id> <run directory>"

Per run: OUT/<run id>.npz (xyz in nm, float32, frames x peptide atoms x 3; box lengths; times) and OUT/<run id>.json.
No statistic is computed. Atom names come from md.gro of the run (same atom order as md.xtc); peptide atoms are the
leading atoms whose residue is not water or an ion.
"""
import argparse
import hashlib
import json
import sys
import time
from pathlib import Path

import numpy as np
from MDAnalysis.lib.formats.libmdaxdr import XTCFile

TIMES_PS = [0, 500, 1000, 1500, 2000, 2500, 5000, 5500, 10000, 10500, 20000, 20500, 50000, 50500,
            100500, 150500, 200500, 250500, 300500, 349500, 350000]
NOT_PEPTIDE = {'W', 'WF', 'SW', 'TW', 'NA', 'CL', 'ION', 'NA+', 'CL-', 'SOL', 'CA'}


def gro_atoms(path):
    with open(path) as fh:
        fh.readline()
        n = int(fh.readline())
        rows = [fh.readline() for _ in range(n)]
    return [int(r[0:5]) for r in rows], [r[5:10].strip() for r in rows], [r[10:15].strip() for r in rows]


def one(run, folder, out):
    folder = Path(folder)
    resid, resname, name = gro_atoms(folder / 'md.gro')
    pep = [i for i, r in enumerate(resname) if r not in NOT_PEPTIDE]
    assert pep == list(range(len(pep))) and len(pep) > 0, 'peptide atoms are not the leading block'
    npep = len(pep)
    xtc = folder / 'md.xtc'
    st = xtc.stat()
    xyz, box, times, steps = [], [], [], []
    with XTCFile(str(xtc), 'r') as x:
        assert x.n_atoms == len(resname), 'atom count of md.xtc differs from md.gro'
        offsets = x.offsets
        x.seek(0)
        t0 = x.read().time
        t1 = x.read().time
        dt = t1 - t0
        for t in TIMES_PS:
            i = int(round((t - t0) / dt))
            if i >= len(offsets):
                continue
            x.seek(i)
            fr = x.read()
            assert abs(fr.time - t) < 1e-3, (fr.time, t)
            b = np.asarray(fr.box, dtype=np.float64)
            assert abs(b[0, 1]) + abs(b[0, 2]) + abs(b[1, 0]) + abs(b[1, 2]) + abs(b[2, 0]) + abs(b[2, 1]) < 1e-9, 'box is not rectangular'
            xyz.append(np.asarray(fr.x[:npep], dtype=np.float32))
            box.append(np.diag(b))
            times.append(float(fr.time))
            steps.append(int(fr.step))
    path = out / (run + '.npz')
    np.savez_compressed(path, xyz_nm=np.stack(xyz), box_nm=np.asarray(box), time_ps=np.asarray(times), step=np.asarray(steps),
                        resid=np.asarray(resid[:npep], dtype=np.int32), resname=np.asarray(resname[:npep]), name=np.asarray(name[:npep]))
    meta = {'run': run, 'folder': str(folder), 'frames': len(times), 'time_ps': times, 'peptide_atoms': npep, 'all_atoms': len(resname),
            'xtc_frames': int(len(offsets)), 'xtc_dt_ps': float(dt), 'xtc_bytes': st.st_size, 'xtc_mtime_ns': st.st_mtime_ns,
            'npz_sha256': hashlib.sha256(path.read_bytes()).hexdigest(), 'contents': 'coordinates only; no statistic'}
    (out / (run + '.json')).write_text(json.dumps(meta, indent=1) + '\n')
    return meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--runs', required=True)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    done, failed = 0, []
    for line in Path(a.runs).read_text().split('\n'):
        if not line.strip():
            continue
        run, folder = line.split()
        if (out / (run + '.json')).exists():
            done += 1
            continue
        t = time.time()
        try:
            m = one(run, folder, out)
            done += 1
            print(json.dumps({'run': run, 'frames': m['frames'], 'peptide_atoms': m['peptide_atoms'], 'seconds': round(time.time() - t, 1)}), flush=True)
        except Exception as e:                      # keep going; the failure is listed
            failed.append(run)
            print(json.dumps({'run': run, 'error': repr(e)[:300]}), flush=True)
    (out / 'FINAL.json').write_text(json.dumps({'done': done, 'failed': failed}) + '\n')
    print(json.dumps({'event': 'FINAL', 'done': done, 'failed': failed}), flush=True)
    return 0 if not failed else 1


if __name__ == '__main__':
    sys.exit(main())
