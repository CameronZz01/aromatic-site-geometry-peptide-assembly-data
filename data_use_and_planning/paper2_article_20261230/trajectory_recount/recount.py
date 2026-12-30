"""Recount the KWW runs of Sections S58 and S59 from the deposited peptide trajectories and compare with the tables.

    python3 recount.py DATA [--full] [--skip-probes] [--run NAME] [--workers N]

DATA is the folder in which these archives of the coarse-grained Zenodo record were unpacked:
cg_reduced__cg_distance_and_orientation_KWW__part14_01.tar and _02.tar, cg_reduced__cg_bead_assignment_KWW__part14_01.tar,
and cg_reduced__cg_collective_term_operation__part02_01.tar and part04_01.tar (six earlier Q4/SC4 runs).
The default reads three snapshots per run; --full reads all of them. The probe paths need a C++17 compiler named c++;
differences of one or two paths per snapshot, from the rounding of the deposited boxes, are counted and accepted.
"""
import argparse, csv, hashlib, math, os, re, subprocess, sys, tempfile
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import contacts as cc
from contacts import np, need

HERE = Path(__file__).resolve().parent
TABLES = HERE.parent
RUNS = HERE.parents[2] / 'docs/RUNS.tsv'
GRID = [0, *range(500, 350000, 1000), 350000]
# Box lengths in the deposited files are rounded in the last digits of single precision.
LOOSE = dict(d_nm=1e-6, d713_nm=1e-6, c_mM=1e-4, mean_c_mM=1e-4)


def read(p):
    with p.open(encoding='utf-8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def runs():
    out = []
    for r in read(RUNS):
        group, name = r['group'], r['run_id']
        if group == 'cg_distance_and_orientation_KWW':
            key, section = name.removeprefix('KWW_'), 'S58'
        elif group == 'cg_bead_assignment_KWW' or group == 'cg_collective_term_operation' and re.fullmatch(r'KWW_slo\d_[AH]', name):
            key, section = name, 'S59'
        else:
            continue
        out.append((key, section, f"{r['path_in_archive']}/{r['main_trajectory_file']}", r['main_trajectory_sha256']))
    need(len(out) == 48, 'run list')
    return out


def same(row, values, where):
    for k, v in values.items():
        ref = float('nan') if row[k] == 'NA' else float(row[k])
        need(math.isclose(v, ref, rel_tol=0, abs_tol=LOOSE.get(k, 1e-10)) or math.isnan(v) and math.isnan(ref), (where, k, v, ref))


def init(lib):
    global frames, paths, joins, volumes, torsion, clusters
    frames = {(r['arm'], int(r['ps']), .6): r for r in read(TABLES / 'kww/frames.tsv')}
    frames |= {(r['uid'], int(r['ps']), float(r['cut_nm'])): r for r in read(TABLES / 'kww_beads/frames.tsv')}
    paths = {(r['arm'], int(r['ps']), r['probe'], float(r['cut_nm'])): r for r in read(TABLES / 'kww/paths.tsv')}
    joins = {(r['uid'], int(r['minimum'])): r for r in read(TABLES / 'kww_beads/events.tsv')}
    volumes = {r['uid']: r for r in read(TABLES / 'kww_beads/concentrations.tsv')}
    torsion = {(r['arm'], float(r['left_deg'])): int(r['count']) for r in read(TABLES / 'kww/torsion.tsv')}
    torsion |= {(r['uid'], float(r['left_deg'])): int(r['count']) for r in read(TABLES / 'kww_beads/torsion.tsv')}
    clusters = {(r['arm'], int(r['size'])): int(r['clusters']) for r in read(TABLES / 'kww/clusters.tsv')}
    if lib:
        cc.load_probes(HERE / 'frozen_probes.npz', lib)


def one(job):
    key, section, path, full, probe = job
    n = dict(frames=0, probe_rows=0, probe_rows_off_by_1_or_2=0, event_rows=0)
    labels, edges, conc = [], [], []
    angles, sizes = np.zeros(24, int), np.zeros(601, int)
    with cc.XTCFile(str(path), 'r') as f:
        need(len(f) == len(GRID) and f.n_atoms == 9000, key)
        for t in GRID:
            s = f.read()
            box = s.box.diagonal().astype(float)
            need(s.time == t and s.step == 50 * t and np.isfinite(s.x).all() and np.array_equal(s.box, np.diag(box)), (key, t))
            if t in (0, 350000) or not full and t not in (50500, 200500, 349500):
                continue
            x, main = s.x.astype(float), t >= 50500
            if main:
                d, centres, phi = cc.geometry(x.reshape(600, 15, 3), box)
                near = np.abs((phi + 163.5 + 180) % 360 - 180) <= 30
                angles += np.histogram(phi, 24, (-180, 180))[0]
            if section == 'S58':
                if not main:
                    continue
                v, s = cc.network(x, box)
                sizes += np.bincount(s, minlength=601)
                v.update(d_nm=d.mean(), d713_nm=centres.mean(), angle=100 * near.mean(), c_mM=600000 / (.602214076 * box.prod()))
                same(frames[key, t, .6], v, (key, t))
                n['frames'] += 1
                if probe and (t - 50500) % 10000 == 0:
                    for r in cc.probes(x, box, (t - 50500) // 10000, dict(arm=key, ps=t)):
                        ref = paths[key, t, r['probe'], r['cut_nm']]
                        off = max(abs(r[k] - int(ref[k])) for k in ('trials', 's', 'a'))
                        need(off <= 2, (key, t, r, ref))
                        n['probe_rows'] += 1
                        n['probe_rows_off_by_1_or_2'] += off > 0
                continue
            if main:
                conc.append(600000 / (.602214076 * box.prod()))
            for cut, v, label, edge in cc.contacts(x, box, (.6, .55, .65) if main else (.6,)):
                if cut == .6:
                    labels.append(label)
                    edges.append(edge)
                if main:
                    v.update(d_nm=d.mean(), angle_count=int(near.sum()))
                    same(frames[key, t, cut], v, (key, t, cut))
                    n['frames'] += cut == .6
    if full:
        need([torsion[key, -180. + 15 * i] for i in range(24)] == angles.tolist(), (key, 'torsion histogram'))
        need(section == 'S59' or {(key, i): int(k) for i, k in enumerate(sizes) if k} == {q: k for q, k in clusters.items() if q[0] == key},
             (key, 'cluster sizes'))
    if full and section == 'S59':
        same(volumes[key], {'mean_c_mM': np.mean(conc)}, key)
        for r in cc.events(dict(packing=int(key[-3]), arm=key[-1], uid=key), labels, edges)[0]:
            same(joins[key, r['minimum']], {k: r[k] for k in ('opportunities', 'contacts', 'complete', 'kept_pct', 'per1000')}, key)
            n['event_rows'] += 1
    return key, n


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('data', type=Path)
    ap.add_argument('--full', action='store_true')
    ap.add_argument('--skip-probes', action='store_true')
    ap.add_argument('--run')
    ap.add_argument('--workers', type=int, default=2)
    a = ap.parse_args()
    jobs = []
    for key, section, path, sha in runs():
        if a.run and a.run.removeprefix('KWW_s') not in (key, key.removeprefix('KWW_s'), key.removeprefix('s')):
            continue
        with (a.data / path).open('rb') as f:
            need(hashlib.file_digest(f, 'sha256').hexdigest() == sha, path)
        jobs.append((key, section, a.data / path, a.full, not a.skip_probes))
    need(jobs, 'no such run')
    with tempfile.TemporaryDirectory() as tmp:
        lib = None
        if not a.skip_probes and any(j[1] == 'S58' for j in jobs):
            lib = Path(tmp) / 'probe.so'
            subprocess.run([os.environ.get('CXX', 'c++'), '-O3', '-std=c++17', '-ffp-contract=off', '-fPIC',
                            '-dynamiclib' if sys.platform == 'darwin' else '-shared', str(HERE / 'sweep_multi.cpp'), '-o', str(lib)], check=True)
        total = {}
        with ProcessPoolExecutor(a.workers, initializer=init, initargs=(lib,)) as pool:
            for key, n in pool.map(one, jobs):
                print(key, *(f'{k} {v}' for k, v in n.items()), flush=True)
                total = {k: total.get(k, 0) + v for k, v in n.items()}
    print(len(jobs), 'runs agree with the tables:', *(f'{k} {v}' for k, v in total.items()))


if __name__ == '__main__':
    main()
