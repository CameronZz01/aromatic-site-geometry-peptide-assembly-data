#!/usr/bin/env python3
"""Reading of the conformational intervention in two stages (r3, 2026-11-21): geometry first, direction afterwards.

  read_intervention.py geometry  --collected DIR --contract RUNS.json --locks DIR --out DIR
  read_intervention.py direction --collected DIR --contract RUNS.json --locks DIR --gate GEOMETRY_DIR --gate-sha256 HEX --out DIR
  read_intervention.py --self-test [--replay]

--collected DIR holds one sub-folder per planned run, as the registered raw reader wrote it:
<run id>/READ_TECHNICAL.json and <run id>/SCIENCE/SITE_FRAMES_100PS.npz (with IDENTITY.json).

geometry  (design section 5; no direction or layout share of a restrained run is opened or written here)
  Opens only: time, species, the intramolecular ring-centre distance and ring-plane angle of every peptide, and the MEMBERSHIP
  of hetero contact records (a WFD and a WDF molecule in contact at a sampled time; the contact mask is reduced to "non-zero").
  Two populations, kept apart: (1) all WFD molecule-frames; (2) hetero contact records, each carrying the r_cc of its WFD.
  Every run is normalised first, then the six runs of a configuration get equal weight. Fixed 0.05-nm cells from 0.30 to
  1.50 nm with an underflow and an overflow cell, so the full probability mass is kept. Per arm, window and population:
    mean difference between the configurations <= 0.02 nm; overlap coefficient (sum of the smaller cell shares) >= 0.85;
    share more than 0.02 nm beyond the target interval <= 1 % in EVERY run (listed run by run, never averaged away).
  Arm verdict in a window: COMPARABLE (all three, both populations), NOT_COMPARABLE, PLAN_INCOMPLETE (a planned run of the
  arm is absent) or NOT_ESTIMABLE (a run has no hetero contact record in the window). The primary window carries the
  verdict used later; the two halves of the primary window and the shifted window are listed next to it and never merged.
  WDF distances, ring-plane angles and contact frequencies are reported in full and are not part of the gate.
  The gate concerns one intramolecular distance of WFD only; it is not conformational equivalence of the two boxes.

  Fixed at the end of this stage, before any direction of a restrained run is read (design section 8):
    * the number of hetero contact records of every run in every distance cell (the full registered pool, including the
      underflow and overflow cells);
    * per arm and window, the common-support cells (every one of the twelve runs of the arm has at least 200 records in the
      cell; 200 is a computability line, not 200 independent samples) and the common distance weights on them (mean of the
      twelve runs' record shares inside the common support);
    * the conditional prediction: the cell responses of the registered, already unblinded C parents (reference file, sha256
      pinned below) weighted with the cell populations of each restrained run. It takes the realised geometry of the
      restrained run as input; it is not a pre-production prediction.
  The stage writes GEOMETRY_GATE.json and GEOMETRY_FIXED.json (the sha256 of the former). The direction stage must be given
  that sha256 and checks it before it opens anything.

direction  (design sections 6 to 8; refused without the fixed geometry output of the same arrays)
  Per run and window the registered counting and reading functions are called unchanged (hetero_tables.build,
  hetero_readout.window_readings / successor / species_O of the C pack; sha256 pinned below). Half windows use the same
  primitives on a narrower time selection. The values then go to intervention_entry.py (tau, H, J; ROOT section 3).
  Distance-resolved table (report only, no label, no interval): per run and cell the records, the WDF-dual records (masks
  3, 12) and the WFD-dual records (masks 5, 10); all cells together reproduce the registered counts exactly. Three steps are
  listed side by side: all records; the common-support cells without re-weighting; the same records with the common weights.
  The conditional prediction fixed in the geometry stage is compared with the observed value on the same cells.
  Prediction contrasts retain their configuration-specific reference supports and coverage; they do not replace full-pool
  G or tau. The six parent leave-one-out residuals are a descriptive reference, not a prediction interval or a decision rule.

Locks (written by ROOT, never by this program): SCIENCE_LOCK.json {status: FROZEN, design_sha256, package_manifest_sha256} and
READER_REGISTRATION.json {status: FINAL, science_lock_sha256, design_sha256, package_manifest_sha256, contract_sha256,
reader_sha256: {read_intervention.py, intervention_entry.py, hetero_tables.py, hetero_readout.py, C_REFERENCE_CELLS.json,
read_hetaa.py, hetero_adapter.py, SOURCE_LOCK.json}}. Fields are compared. The last three are the registered raw reader of the C
pack; every array must carry them in its IDENTITY.json.
"""
import argparse
import hashlib
import importlib.util
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
D2 = HERE.parents[1]
C_PACK = D2 / 'PARATERA_CLUSTER_20261023/HETERO_WFDWDF_AA24_20261114'
REGISTERED = {'hetero_tables.py': 'e902cfbee083a5875c8e75e00c9ba19daeef30116f2bb1cae266329758e6f87c',
              'hetero_readout.py': '6d0baec223e7e7eef360d7f09cb12ac47370216e8ece692365a582674fb94505'}
RAW_READER = {'read_hetaa.py': 'bc210c8307d169829e6c821e6f0afcb0a4aee17110faed732b124c4fb70e06f9',          # the registered raw reader of the C pack,
              'hetero_adapter.py': 'ffb9f815eb019f38e21f93b292d0107a54c0ea29abad89dda8c9134c01f45213',      # which writes the arrays of the
              'SOURCE_LOCK.json': 'bcf9f1dfed8723e381c885c136cfc16eb3e44d20c1f216680ba187e030c9abee'}       # restrained runs unchanged
REFERENCE = HERE / 'reference' / 'C_REFERENCE_CELLS.json'
REFERENCE_SHA = '7f5f3d33cfe8f7ee223a946d312563f6263da0a1dfee37752c2a3e486a7fd5c7'
GATE_SCHEMA = 'ci-geometry-gate-v1'
TARGET = {'near': (None, 0.60), 'far': (0.70, 0.95)}
TOLERANCE_NM, MAX_MEAN_DIFF_NM, MIN_OVERLAP, MAX_SEVERE = 0.02, 0.02, 0.85, 0.01
EDGES = [round(0.30 + 0.05 * i, 2) for i in range(25)]                 # 24 cells of 0.05 nm; cell 0 = below 0.30, cell 25 = 1.50 and above
N_CELLS = len(EDGES) + 1
MIN_CELL_RECORDS = 200
Y_DUAL, X_DUAL = (3, 12), (5, 10)                                      # WFD focal, WDF partner: PARTNER2 and FOCAL2 of the registered classes
WINDOWS = {'main': (10000.0, 299000.0), 'main_h1': (10000.0, 154400.0), 'main_h2': (154500.0, 299000.0), 'main_shift300': (310000.0, 599000.0)}
REGISTERED_WINDOWS = ('main', 'main_shift300')
CONFIGS, ARMS, X, Y = ('AA-C', 'AA-F'), ('near', 'far'), 'WFD', 'WDF'
STARTS = tuple((b, p) for b in 'AB' for p in (1, 2, 3))


class Refused(Exception):
    pass


def req(ok, why):
    if not ok:
        raise Refused(why)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as fh:
        for block in iter(lambda: fh.read(8 * 1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def load(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def registered_modules():
    folder = C_PACK / 'downstream'
    for name, pin in REGISTERED.items():
        req((folder / name).is_file() and sha(folder / name) == pin, 'registered program differs from its pinned sha256: ' + name)
    return load(folder / 'hetero_tables.py', 'hetero_tables'), load(folder / 'hetero_readout.py', 'hetero_readout')


def load_reference(path=REFERENCE, pin=None):
    pin = REFERENCE_SHA if pin is None else pin
    req(Path(path).is_file() and sha(path) == pin, 'the reference cell table of the registered C parents is not the pinned file')
    ref = json.loads(Path(path).read_text())
    req(ref.get('schema') == 'ci-reference-cells-v1' and ref.get('edges_nm') == EDGES and ref.get('min_cell_records') == MIN_CELL_RECORDS,
        'the reference cell table was made with other cells or another record line')
    return ref


# ---------------------------------------------------------------- plan, locks, receipts

def plan(contract):
    doc = json.loads(Path(contract).read_text())
    rows = {}
    for r in doc['runs']:
        req(r['run_id'] not in rows, 'run listed twice in the contract: ' + r['run_id'])
        req(r.get('arm') == 'AA' and r.get('role') == 'production' and r.get('intervention') in ARMS and r.get('configuration') in CONFIGS
            and r.get('batch') in ('A', 'B') and r.get('packing_replica') in (1, 2, 3) and isinstance(r.get('parent_run_id'), str)
            and r.get('species') == [X] * 24 + [Y] * 8, 'contract row is not a restrained 24 WFD + 8 WDF production run: ' + r['run_id'])
        rows[r['run_id']] = r
    cells = sorted((r['configuration'], r['intervention'], r['batch'], r['packing_replica']) for r in rows.values())
    req(cells == sorted((c, a, b, p) for c in CONFIGS for a in ARMS for b in 'AB' for p in (1, 2, 3)), 'the contract does not list the 24 planned runs exactly once')
    return rows


def check_locks(locks, contract, manifest):
    req(locks is not None, '--locks is required')
    locks = Path(locks)
    science, registration = locks / 'SCIENCE_LOCK.json', locks / 'READER_REGISTRATION.json'
    for p in (science, registration):
        req(p.is_file(), 'lock missing: ' + p.name)
    lock, reg = json.loads(science.read_text()), json.loads(registration.read_text())
    design = lock.get('design_sha256')
    req(lock.get('status') == 'FROZEN' and isinstance(design, str) and len(design) == 64, 'SCIENCE_LOCK.json does not freeze a design')
    msha = sha(manifest)
    req(lock.get('package_manifest_sha256') == msha, 'SCIENCE_LOCK.json was written for another package manifest')
    req(reg.get('status') == 'FINAL' and reg.get('science_lock_sha256') == sha(science) and reg.get('design_sha256') == design
        and reg.get('package_manifest_sha256') == msha and reg.get('contract_sha256') == sha(contract),
        'READER_REGISTRATION.json is not a final registration of this design, package and contract')
    req(reg.get('reader_sha256') == current_readers(), 'READER_REGISTRATION.json does not carry the current sha256 of the reading programs and of the reference table')
    return {'SCIENCE_LOCK.json': sha(science), 'READER_REGISTRATION.json': sha(registration), 'design_sha256': design, 'package_manifest_sha256': msha}


def current_readers():
    return {'read_intervention.py': sha(__file__), 'intervention_entry.py': sha(HERE / 'intervention_entry.py'), **REGISTERED, **RAW_READER,
            'C_REFERENCE_CELLS.json': sha(REFERENCE) if REFERENCE.is_file() else None}


def receipt_ok(folder, row):
    """The array of this run is the full-length output of the raw reader for this run (same field names as the C check)."""
    rec_path, sites, ident_path = folder / 'READ_TECHNICAL.json', folder / 'SCIENCE' / 'SITE_FRAMES_100PS.npz', folder / 'SCIENCE' / 'IDENTITY.json'
    if not (rec_path.is_file() and sites.is_file() and ident_path.is_file()):
        return None, 'not read'
    rec, ident, digest = json.loads(rec_path.read_text()), json.loads(ident_path.read_text()), sha(sites)
    out = rec.get('outputs_sha256') or {}
    good = (rec.get('run_id') == row['run_id'] and rec.get('mode') == 'full' and rec.get('schema') == 'hetaa-reader-v1' and rec.get('status') == 'PASS'
            and rec.get('exit_code') == 0 and (rec.get('validate') or {}).get('window_ps') == [10000.0, 600000.0]
            and (rec.get('frames') or {}).get('sampled_frames_100ps') == 5901 and out.get('SCIENCE/SITE_FRAMES_100PS.npz') == digest
            and out.get('SCIENCE/IDENTITY.json') == sha(ident_path) and ident.get('run_id') == row['run_id'] and ident.get('species') == row['species']
            and (ident.get('arrays_sha256') or {}).get('SITE_FRAMES_100PS.npz') == digest and ident.get('role') == 'production'
            and ident.get('engineering_partial_window') is False)
    req(good, 'READ_TECHNICAL.json / IDENTITY.json do not bind the array to the full-length reading of ' + row['run_id'])
    req(ident.get('reader_sha256') == RAW_READER, 'the array of %s was not written by the registered raw reader files' % row['run_id'])
    return digest, None


# ---------------------------------------------------------------- geometry: array-level functions

def cell_index(np, r):
    """0 = below 0.30 nm, 1..24 = the 0.05-nm cells from 0.30 nm, 25 = 1.50 nm and above."""
    return np.searchsorted(np.asarray(EDGES), np.asarray(r, float), side='right')


def cell_label(b):
    return 'below 0.30' if b == 0 else '1.50 and above' if b == N_CELLS - 1 else '%.2f-%.2f' % (EDGES[b - 1], EDGES[b - 1] + 0.05)


def histogram(np, r):
    """Shares in the 26 cells. They sum to 1."""
    r = np.asarray(r, float).ravel()
    req(len(r) > 0 and np.isfinite(r).all(), 'empty or non-finite distance sample')
    return np.bincount(cell_index(np, r), minlength=N_CELLS) / len(r)


def population(np, r, arm):
    lo, hi = TARGET[arm]
    r = np.asarray(r, float).ravel()
    beyond = (r > hi + TOLERANCE_NM) | ((r < lo - TOLERANCE_NM) if lo is not None else False)
    inside = (r < hi) & ((r >= lo) if lo is not None else True)
    return dict(n=int(len(r)), mean_nm=float(r.mean()), sd_nm=float(r.std()), histogram=[float(x) for x in histogram(np, r)],
                severe_share=float(beyond.mean()), inside_share=float(inside.mean()))


def compare(np, per_config):
    """per_config[configuration] = list of six per-run population records. Run-normalised, six runs equal weight."""
    mean = {c: float(np.mean([p['mean_nm'] for p in per_config[c]])) for c in CONFIGS}
    hist = {c: np.mean([p['histogram'] for p in per_config[c]], axis=0) for c in CONFIGS}
    severe = {c: [p['severe_share'] for p in per_config[c]] for c in CONFIGS}
    diff = mean['AA-F'] - mean['AA-C']
    overlap = float(np.minimum(hist['AA-C'], hist['AA-F']).sum())
    worst = max(max(v) for v in severe.values())
    return dict(mean_nm=mean, mean_difference_nm=diff, overlap_coefficient=overlap, six_run_histogram={c: [float(x) for x in hist[c]] for c in CONFIGS},
                severe_share_by_run=severe, largest_severe_share=worst,
                criteria=dict(mean_difference=abs(diff) <= MAX_MEAN_DIFF_NM, overlap=overlap >= MIN_OVERLAP, severe_every_run=worst <= MAX_SEVERE))


def split_species(species):
    return [i for i, s in enumerate(species) if s == X], [i for i, s in enumerate(species) if s == Y]


def run_geometry(np, H, sites_path, row):
    """Everything the geometry stage takes from one array file: distances, angles and contact membership."""
    with np.load(sites_path, allow_pickle=False) as z:
        chem = np.asarray(z['chemical_geometry'], float)
    t, L3, species, _, _ = H.load_inputs(np, 'AA', sites_path, None, False)
    req(species == row['species'] and chem.shape == (len(t), 32, 2), 'array species or geometry shape differ from the contract row')
    r, ang = chem[:, :, 0], chem[:, :, 1]
    ang = np.where(ang > 90, 180 - ang, ang)
    ix, iy = split_species(species)
    contact = L3[:, ix][:, :, iy] != 0                      # membership only: frame x WFD x WDF
    arm, out = row['intervention'], {}
    for win, bounds in WINDOWS.items():
        sel = H.window_indices(np, t, bounds, 0)
        c = contact[sel]
        f, i, j = np.nonzero(c)
        rx, ry = r[sel][:, ix], r[sel][:, iy]
        block = dict(time_points=int(len(sel)), all_WFD_molecule_frames=population(np, rx, arm),
                     support=dict(hetero_contact_records=int(c.sum()), possible_pairs_times=int(c.size), contact_frequency=float(c.mean()),
                                  WFD_molecules_with_a_record=int(c.any(axis=(0, 2)).sum()), time_points_with_a_record=int(c.any(axis=(1, 2)).sum()),
                                  records_by_WFD_distance_cell=[int(v) for v in np.bincount(cell_index(np, rx[f, i]), minlength=N_CELLS)]),
                     report_only=dict(WDF_all_molecule_frames=dict(mean_nm=float(ry.mean()), histogram=[float(x) for x in histogram(np, ry)]),
                                      ring_plane_angle_mean_degree=dict(WFD=float(ang[sel][:, ix].mean()), WDF=float(ang[sel][:, iy].mean()))))
        if len(f):
            block['hetero_contact_records'] = population(np, rx[f, i], arm)
            block['report_only']['WDF_in_hetero_records'] = dict(mean_nm=float(ry[f, j].mean()), histogram=[float(x) for x in histogram(np, ry[f, j])])
        else:
            block['hetero_contact_records'] = None
        out[win] = block
    return out


def planned_by_arm(rows, arm):
    return {c: sorted((r['batch'], r['packing_replica'], rid) for rid, r in rows.items() if r['intervention'] == arm and r['configuration'] == c) for c in CONFIGS}


def arm_verdicts(np, runs, rows):
    """runs[run_id] = geometry record (absent when the run was not read). Returns arms[arm][window]."""
    arms = {}
    for arm in ARMS:
        arms[arm] = {}
        planned = planned_by_arm(rows, arm)
        missing = [rid for c in CONFIGS for _, _, rid in planned[c] if rid not in runs]
        for win in WINDOWS:
            if missing:
                arms[arm][win] = dict(verdict='PLAN_INCOMPLETE', missing_runs=missing)
                continue
            block = dict(run_order={c: [rid for _, _, rid in planned[c]] for c in CONFIGS})
            pops = {}
            for pop in ('all_WFD_molecule_frames', 'hetero_contact_records'):
                per = {c: [runs[rid]['windows'][win][pop] for _, _, rid in planned[c]] for c in CONFIGS}
                empty = [rid for c in CONFIGS for (_, _, rid), p in zip(planned[c], per[c]) if p is None]
                pops[pop] = dict(status='NOT_ESTIMABLE', runs_without_a_record=empty) if empty else compare(np, per)
            block.update(pops)
            held = {rid: runs[rid]['windows'][win]['all_WFD_molecule_frames']['severe_share'] <= MAX_SEVERE for c in CONFIGS for _, _, rid in planned[c]}
            block['target_held_every_run'] = all(held.values())
            block['runs_not_holding_target'] = sorted(rid for rid, ok in held.items() if not ok)
            if any('status' in p for p in pops.values()):
                block['verdict'] = 'NOT_ESTIMABLE'
            else:
                block['verdict'] = 'COMPARABLE' if all(all(p['criteria'].values()) for p in pops.values()) else 'NOT_COMPARABLE'
            arms[arm][win] = block
    return arms


# ---------------------------------------------------------------- distance-resolved table: what is fixed before any direction is read

def support_plan(np, cells_by_run):
    """cells_by_run[run_id] = 26 record counts of the twelve runs of one arm and window. Common-support cells and common weights."""
    ids = sorted(cells_by_run)
    n = np.array([cells_by_run[r] for r in ids], float)
    req(n.shape == (len(ids), N_CELLS), 'cell counts do not have 26 cells per run')
    keep = [b for b in range(N_CELLS) if (n[:, b] >= MIN_CELL_RECORDS).all()]
    if not keep or (n.sum(axis=1) == 0).any():
        return dict(status='NOT_ESTIMABLE', cells=keep)
    inside = n[:, keep]
    weights = (inside / inside.sum(axis=1, keepdims=True)).mean(axis=0)
    return dict(status='FIXED', cells=keep, cell_labels_nm=[cell_label(b) for b in keep], weights=[float(w) for w in weights],
                coverage={r: float(inside[k].sum() / n[k].sum()) for k, r in enumerate(ids)}, runs=len(ids))


def predict(np, cells, reference_window):
    """Conditional prediction of one run: reference cell responses weighted with this run's records in the reference-supported cells."""
    n, keep, response = np.asarray(cells, float), reference_window['supported_cells'], reference_window['response']
    total = n[keep].sum() if keep else 0.0
    if n.sum() == 0 or total == 0:
        return dict(status='NOT_ESTIMABLE')
    return dict(predicted_delta=float(sum(n[b] * response[b] for b in keep) / total), coverage=float(total / n.sum()))


def reference_leave_one_out(np, reference):
    """Yardstick for the prediction: each unrestrained parent predicted from the cell values of the OTHER five parents of its
    configuration (same cells, same formula), minus what that parent shows on those cells."""
    out = {}
    for win in REGISTERED_WINDOWS:
        out[win] = {}
        for c in CONFIGS:
            keep = reference['configurations'][c][win]['supported_cells']
            group = [(rid, v['windows'][win]) for rid, v in sorted(reference['runs'].items()) if v['configuration'] == c]
            n, y, x = (np.array([g[k] for _, g in group], float) for k in ('n', 'y_dual', 'x_dual'))
            value = (y[:, keep] - x[:, keep]) / n[:, keep]
            residual = []
            for k in range(len(group)):
                others = np.delete(value, k, axis=0).mean(axis=0)
                predicted = float((n[k, keep] * others).sum() / n[k, keep].sum())
                observed = float((y[k, keep].sum() - x[k, keep].sum()) / n[k, keep].sum())
                residual.append(observed - predicted)
            out[win][c] = dict(parents=[rid for rid, _ in group], observed_minus_predicted=[float(v) for v in residual], mean=float(np.mean(residual)),
                               min=float(min(residual)), max=float(max(residual)))
    return out


def fixed_before_direction(np, runs, rows, reference):
    """Common-support plan per arm and window, and the conditional prediction per run; from record counts only."""
    plans, prediction = {}, {}
    for arm in ARMS:
        plans[arm] = {}
        planned = planned_by_arm(rows, arm)
        ids = [rid for c in CONFIGS for _, _, rid in planned[c]]
        for win in REGISTERED_WINDOWS:
            if any(rid not in runs for rid in ids):
                plans[arm][win] = dict(status='PLAN_INCOMPLETE', missing_runs=[rid for rid in ids if rid not in runs])
            else:
                plans[arm][win] = support_plan(np, {rid: runs[rid]['windows'][win]['support']['records_by_WFD_distance_cell'] for rid in ids})
    for rid, rec in sorted(runs.items()):
        prediction[rid] = {win: predict(np, rec['windows'][win]['support']['records_by_WFD_distance_cell'], reference['configurations'][rec['configuration']][win])
                           for win in REGISTERED_WINDOWS}
    return dict(rule=('cells = the 26 fixed distance cells of the gate; common support = every one of the twelve runs of the arm has at least %d records in the cell; '
                      'weights = mean of the twelve runs\' record shares inside the common support; prediction = reference responses of the registered C parents '
                      'weighted with the records of the restrained run in the reference-supported cells' % MIN_CELL_RECORDS),
                min_cell_records=MIN_CELL_RECORDS, reference_sha256=sha(REFERENCE) if REFERENCE.is_file() else None, plan=plans, conditional_prediction=prediction,
                prediction_scope='conditional on the realised geometry of each restrained run; not a pre-production prediction; no restrained direction was read',
                unrestrained_yardstick=reference_leave_one_out(np, reference))


def geometry_stage(np, H, rows, arrays, reference):
    """arrays[run_id] = (path of SITE_FRAMES_100PS.npz, sha256); runs absent from it were not read."""
    runs = {}
    for rid, (path, digest) in sorted(arrays.items()):
        row = rows[rid]
        runs[rid] = dict(sites_sha256=digest, configuration=row['configuration'], arm=row['intervention'], parent_run_id=row['parent_run_id'],
                         batch=row['batch'], packing=row['packing_replica'], windows=run_geometry(np, H, path, row))
    return dict(schema=GATE_SCHEMA, direction_quantities_read=False, populations=['all_WFD_molecule_frames', 'hetero_contact_records'],
                rule='each run normalised, six runs of a configuration equal weight; fixed 0.05-nm cells 0.30-1.50 nm with underflow and overflow cells',
                thresholds=dict(mean_difference_nm=MAX_MEAN_DIFF_NM, overlap_coefficient=MIN_OVERLAP, severe_share=MAX_SEVERE, beyond_target_by_nm=TOLERANCE_NM),
                target_nm={a: list(TARGET[a]) for a in ARMS}, histogram_edges_nm=EDGES, windows_ps={k: list(v) for k, v in WINDOWS.items()},
                verdict_window='main', planned_runs=sorted(rows), runs=runs, arms=arm_verdicts(np, runs, rows),
                distance_resolved=fixed_before_direction(np, runs, rows, reference),
                notes=['operational comparability of one intramolecular distance of WFD, not conformational equivalence of the boxes',
                       'half windows and the shifted window are listed next to the primary window and are not merged into its verdict',
                       'a passed gate does not assign the remaining difference to intermolecular interactions',
                       'the common-support plan and the conditional prediction use record counts and the reference table only; they cannot replace the gate'])


# ---------------------------------------------------------------- direction: registered functions, unchanged

def static_table(np, H, t, L3, species, bounds):
    typ, off = H.type_matrix(np, species, 32)
    sub = L3[H.window_indices(np, t, bounds, 0)]
    static = np.zeros((4, 16), np.int64)
    for ty in range(4):
        static[ty] = np.bincount(sub[:, (typ == ty) & off].ravel(), minlength=16)
    return static, len(sub)


def cell_counts(np, H, t, L3, r, species, bounds):
    """Per distance cell of the WFD: hetero contact records, WDF-dual records, WFD-dual records (WFD focal, WDF partner)."""
    ix, iy = split_species(species)
    sel = H.window_indices(np, t, bounds, 0)
    sub = L3[sel][:, ix][:, :, iy]
    f, i, j = np.nonzero(sub != 0)
    mask, cell = sub[f, i, j], cell_index(np, r[sel][:, ix][f, i])
    count = lambda which: [int(v) for v in np.bincount(cell[which], minlength=N_CELLS)]
    return dict(n=count(slice(None)), y_dual=count(np.isin(mask, Y_DUAL)), x_dual=count(np.isin(mask, X_DUAL)))


def run_direction(np, H, R, sites_path, row):
    with np.load(sites_path, allow_pickle=False) as z:
        r_cc = np.asarray(z['chemical_geometry'], float)[:, :, 0]
    t, L3, species, geometry, rechecked = H.load_inputs(np, 'AA', sites_path, None, False)
    req(species == row['species'], 'array species differ from the contract row')
    tables, checks = H.build(np, 'AA', t, L3, species, geometry=geometry)
    cfg, out, cells = H.ARMS['AA'], {}, {}
    het = H.TYPES.index('X>Y')
    for win in REGISTERED_WINDOWS:
        static, n = static_table(np, H, t, L3, species, WINDOWS[win])
        req(np.array_equal(static, tables['static__' + win]) and n == cfg['n_t'], 'window definition differs from the registered program: ' + win)
        r = R.window_readings(H, tables['static__' + win], cfg['n_t'])
        opp = tables['opp__' + win]
        r['opportunity'] = {}
        for i, ty in enumerate(H.TYPES):
            o = dict(zip(H.OPP_FIELDS, (int(v) for v in opp[i])))
            total = o['possible_ordered_pairs'] * o['times']
            o['contact_frequency'] = o['contact_records'] / total if total else None
            r['opportunity'][ty] = o
        r['successor'] = {lag: R.successor(H, np, tables['succ__%s__%s' % (win, lag)][1]) for lag in cfg['lags']}
        r['O_by_species'] = R.species_O(np, tables['I__' + win], tables['U__' + win], species)
        out[win] = r
        c = cell_counts(np, H, t, L3, r_cc, species, WINDOWS[win])
        req(sum(c['n']) == r['D']['X>Y'] and sum(c['y_dual']) == int(static[het][list(Y_DUAL)].sum()) and sum(c['x_dual']) == int(static[het][list(X_DUAL)].sum()),
            'the distance cells do not add up to the registered counts: ' + win)
        cells[win] = c
    for win in ('main_h1', 'main_h2'):
        static, n = static_table(np, H, t, L3, species, WINDOWS[win])
        out[win] = R.window_readings(H, static, n)
    return out, dict(integer_recheck=rechecked, **checks), cells


def direction_stage(np, H, R, rows, arrays, gate):
    req(isinstance(gate, dict) and gate.get('schema') == GATE_SCHEMA and gate.get('direction_quantities_read') is False, 'the geometry output is required before the direction reading')
    req(sorted(gate['runs']) == sorted(arrays) and all(gate['runs'][rid]['sites_sha256'] == arrays[rid][1] for rid in arrays),
        'the geometry output was not made from these arrays')
    per_run, values, cells = {}, [], {}
    for rid, (path, digest) in sorted(arrays.items()):
        row = rows[rid]
        windows, checks, cells[rid] = run_direction(np, H, R, path, row)
        for win in REGISTERED_WINDOWS:
            req(cells[rid][win]['n'] == gate['runs'][rid]['windows'][win]['support']['records_by_WFD_distance_cell'], 'record counts by cell differ from the fixed geometry output: ' + rid)
        per_run[rid] = dict(sites_sha256=digest, configuration=row['configuration'], arm=row['intervention'], parent_run_id=row['parent_run_id'],
                            batch=row['batch'], packing=row['packing_replica'], checks=checks, windows=windows)
        values.append(dict(run_id=rid, parent_run_id=row['parent_run_id'], configuration=row['configuration'], arm=row['intervention'], batch=row['batch'],
                           packing=row['packing_replica'], sites_sha256=digest,
                           windows={w: dict(delta_prime=v['delta_prime'], status=v['status']) for w, v in windows.items()}))
    return per_run, dict(schema='ci-values-v1', runs=values), cells


# ---------------------------------------------------------------- distance-resolved table (report only)

def summary(np, values):
    v = np.asarray(values, float)
    return dict(values=[float(x) for x in v], mean=float(v.mean()), min=float(v.min()), max=float(v.max()))


def three_steps(np, cells, keep, weights):
    """All records; common-support cells without re-weighting; the same records with the common weights."""
    n, y, x = (np.asarray(cells[k], float) for k in ('n', 'y_dual', 'x_dual'))
    full = (y.sum() - x.sum()) / n.sum()
    on = (y[keep].sum() - x[keep].sum()) / n[keep].sum()
    weighted = float(sum(w * (y[b] - x[b]) / n[b] for b, w in zip(keep, weights)))
    return dict(all_records=float(full), common_support=float(on), common_weights=weighted, coverage=float(n[keep].sum() / n.sum()))


def distance_resolved(np, rows, cells, gate, reference, full_delta):
    """cells[run_id][window] = counts by cell; full_delta[run_id][window] = the registered-function Delta' of the run."""
    fixed = gate['distance_resolved']
    out = dict(schema='ci-distance-resolved-v1', role='report only: values, means and ranges; no label and no interval',
               rule=fixed['rule'], min_cell_records=fixed['min_cell_records'], reference_sha256=fixed['reference_sha256'], cells=[cell_label(b) for b in range(N_CELLS)],
               by_run=cells, three_steps={}, conditional_prediction={},
               notes=['re-weighting compares existing records under common distance weights; it does not make the two boxes the same conformational population and cannot replace the geometry gate',
                      'the common weights are estimated from the same twelve runs, so no interval is formed from the weighted values',
                      '%d records per cell is a computability line, not %d independent samples' % (MIN_CELL_RECORDS, MIN_CELL_RECORDS),
                      'prediction residuals and the parent leave-one-out residuals are reported side by side; the historical leave-one-out range is not a prediction interval or an equivalence or decision criterion',
                      'prediction contrasts use each configuration\'s own reference-supported records and do not replace full-pool G or tau; a residual alone does not establish that the intervention changed the within-cell relation'])
    for arm in ARMS:
        out['three_steps'][arm] = {}
        planned = planned_by_arm(rows, arm)
        for win in REGISTERED_WINDOWS:
            plan_ = fixed['plan'][arm][win]
            if plan_['status'] != 'FIXED':
                out['three_steps'][arm][win] = dict(status=plan_['status'])
                continue
            block = dict(status='REPORTED', cells=plan_['cell_labels_nm'], weights=plan_['weights'], by_run={}, configurations={})
            for c in CONFIGS:
                steps = []
                for _, _, rid in planned[c]:
                    s = three_steps(np, cells[rid][win], plan_['cells'], plan_['weights'])
                    req(abs(s['all_records'] - full_delta[rid][win]) < 1e-12 and abs(s['coverage'] - plan_['coverage'][rid]) < 1e-12,
                        'distance cells of %s do not reproduce the registered value or the fixed coverage' % rid)
                    block['by_run'][rid] = s
                    steps.append(s)
                block['configurations'][c] = {k: summary(np, [s[k] for s in steps]) for k in ('all_records', 'common_support', 'common_weights', 'coverage')}
            g = {k: block['configurations']['AA-F'][k]['mean'] - block['configurations']['AA-C'][k]['mean'] for k in ('all_records', 'common_support', 'common_weights')}
            block['configuration_difference'] = dict(**g, change_by_keeping_common_support=g['common_support'] - g['all_records'],
                                                     change_by_common_weights=g['common_weights'] - g['common_support'])
            out['three_steps'][arm][win] = block
    for win in REGISTERED_WINDOWS:
        block = dict(by_run={}, by_configuration_and_arm={}, tau_by_start={}, configuration_difference={},
                     unrestrained_parents_leave_one_out=fixed['unrestrained_yardstick'][win],
                     leave_one_out_role='descriptive historical residuals only; not a prediction interval, tolerance or decision rule',
                     reference_support_by_configuration={c: dict(cells=list(reference['configurations'][c][win]['supported_cells']),
                                                                  cell_labels_nm=[cell_label(b) for b in reference['configurations'][c][win]['supported_cells']])
                                                         for c in CONFIGS})
        for rid in sorted(cells):
            row, fixed_run = rows[rid], fixed['conditional_prediction'][rid][win]
            keep = reference['configurations'][row['configuration']][win]['supported_cells']
            again = predict(np, cells[rid][win]['n'], reference['configurations'][row['configuration']][win])
            req(again == fixed_run, 'the conditional prediction of %s is not the one fixed in the geometry stage' % rid)
            if 'status' in fixed_run:
                block['by_run'][rid] = dict(status=fixed_run['status'])
                continue
            n, y, x = (np.asarray(cells[rid][win][k], float) for k in ('n', 'y_dual', 'x_dual'))
            observed = float((y[keep].sum() - x[keep].sum()) / n[keep].sum())
            block['by_run'][rid] = dict(predicted=fixed_run['predicted_delta'], observed_on_the_same_cells=observed, observed_all_records=full_delta[rid][win],
                                        observed_minus_predicted=observed - fixed_run['predicted_delta'], coverage=fixed_run['coverage'],
                                        reference_configuration=row['configuration'], reference_support_cells=list(keep))
        for c in CONFIGS:
            block['by_configuration_and_arm'][c], by_start = {}, {}
            for arm in ARMS:
                ids = [rid for _, _, rid in planned_by_arm(rows, arm)[c]]
                got = [block['by_run'].get(rid) for rid in ids]
                if any(g is None or 'status' in g for g in got):
                    block['by_configuration_and_arm'][c][arm] = dict(status='NOT_AVAILABLE')
                    continue
                block['by_configuration_and_arm'][c][arm] = {k: summary(np, [g[k] for g in got]) for k in ('predicted', 'observed_on_the_same_cells', 'observed_minus_predicted', 'coverage')}
                by_start[arm] = {(rows[rid]['batch'], rows[rid]['packing_replica']): g for rid, g in zip(ids, got)}
            if len(by_start) == 2 and all(s in by_start[a] for a in ARMS for s in STARTS):
                block['tau_by_start'][c] = dict(start_order=['%s p%d' % s for s in STARTS],
                                                predicted=[by_start['near'][s]['predicted'] - by_start['far'][s]['predicted'] for s in STARTS],
                                                observed_on_the_same_cells=[by_start['near'][s]['observed_on_the_same_cells'] - by_start['far'][s]['observed_on_the_same_cells'] for s in STARTS],
                                                scope='near minus far on this configuration\'s reference support, not full-pool tau',
                                                reference_support=block['reference_support_by_configuration'][c],
                                                coverage_by_arm={a: [by_start[a][s]['coverage'] for s in STARTS] for a in ARMS})
        for arm in ARMS:
            pair = [block['by_configuration_and_arm'][c].get(arm, {}) for c in CONFIGS]
            if all('predicted' in p for p in pair):
                block['configuration_difference'][arm] = dict(predicted=pair[1]['predicted']['mean'] - pair[0]['predicted']['mean'],
                                                              observed_on_the_same_cells=pair[1]['observed_on_the_same_cells']['mean'] - pair[0]['observed_on_the_same_cells']['mean'],
                                                              scope='AA-F minus AA-C on their respective reference supports, not a common-support comparison or full-pool G',
                                                              reference_support_by_configuration=block['reference_support_by_configuration'],
                                                              coverage_by_configuration={c: block['by_configuration_and_arm'][c][arm]['coverage'] for c in CONFIGS})
        out['conditional_prediction'][win] = block
    return out


def resolved_markdown(d):
    f = lambda v: '—' if v is None else '%+.4f' % v
    rng = lambda s: '%s (%s to %s)' % (f(s['mean']), f(s['min']), f(s['max']))
    L = ['# Distance-resolved direction table (report only; no conclusions, no intervals)', '',
         'The record pool is the full pool of registered unlike contact records, assigned by the WFD ring-centroid distance in each record to 26 fixed bins (including the two bins below 0.30 nm and above 1.50 nm); all bins summed equal the registered count.',
         'Reweighting only applies a common set of distance weights to the same records; it does not turn the two systems into the same conformational population and cannot replace the geometry gate. %d records per bin is a computability line and does not represent %d independent samples.' % (d['min_cell_records'], d['min_cell_records']), '']
    for arm in ARMS:
        for win, block in d['three_steps'][arm].items():
            L += ['## Three steps side by side: %s arm, %s' % (arm, win), '']
            if block['status'] != 'REPORTED':
                L += ['Status: ' + block['status'], '']
                continue
            L += ['Common-support bins: ' + ', '.join(block['cells']) + ' nm.', '', '| Configuration | All records | Common-support bins only | Same records with common weights | Record coverage |', '|---|---|---|---|---|']
            for c in CONFIGS:
                s = block['configurations'][c]
                L.append('| %s | %s | %s | %s | %.4f to %.4f |' % (c, rng(s['all_records']), rng(s['common_support']), rng(s['common_weights']), s['coverage']['min'], s['coverage']['max']))
            g = block['configuration_difference']
            L += ['', 'Configuration difference (AA-F mean − AA-C mean): all records %s; common support only %s; common weights %s. Change from removing part of the records %s, change from reweighting %s.'
                  % (f(g['all_records']), f(g['common_support']), f(g['common_weights']), f(g['change_by_keeping_common_support']), f(g['change_by_common_weights'])), '']
    for win, block in d['conditional_prediction'].items():
        L += ['## Conditional prediction and observation: ' + win, '', 'Prediction = the within-bin direction of the registered C parent runs (mean of six), weighted by the within-bin record counts of the restrained run itself; it takes the post-restraint geometry as input and is fixed at the geometry stage.',
              'Each configuration uses its own reference-support bins; the prediction and observation of each run use the same bins, which does not mean that the two configurations also use the same support domain.',
              'Reference-support bins: ' + '; '.join('%s: %s nm' % (c, ', '.join(block['reference_support_by_configuration'][c]['cell_labels_nm']) or 'none') for c in CONFIGS) + '.', '',
              '| Configuration | Arm | Prediction | Observation on the same bins | Observed − predicted | Coverage |', '|---|---|---|---|---|---|']
        for c in CONFIGS:
            for arm in ARMS:
                s = block['by_configuration_and_arm'][c].get(arm, {})
                L.append('| %s | %s | not available | | | |' % (c, arm) if 'predicted' not in s else
                         '| %s | %s | %s | %s | %s | %.4f to %.4f |' % (c, arm, rng(s['predicted']), rng(s['observed_on_the_same_cells']), rng(s['observed_minus_predicted']), s['coverage']['min'], s['coverage']['max']))
        L += ['', 'Descriptive reference of leave-one-out residuals (unrestrained parent runs): within the set reference-support bins, the within-bin directions of the other five parent runs of the same configuration predict the sixth; observed − predicted is '
              + '; '.join('%s %s' % (c, rng(block['unrestrained_parents_leave_one_out'][c])) for c in CONFIGS) + '. This is the historical residual range of the six parent runs, not a prediction interval, equivalence margin or criterion; a new residual inside or outside the range is only reported alongside.']
        for c, tau in block['tau_by_start'].items():
            L += ['', '- %s near − separated (on the reference-support domain of this configuration, by start; does not replace the full-pool τ): predicted %s; observed %s. Coverage: near [%s], separated [%s].'
                  % (c, ' '.join(f(v) for v in tau['predicted']), ' '.join(f(v) for v in tau['observed_on_the_same_cells']),
                     ' / '.join('%.4f' % v for v in tau['coverage_by_arm']['near']), ' / '.join('%.4f' % v for v in tau['coverage_by_arm']['far']))]
        for arm, g in block['configuration_difference'].items():
            cov = g['coverage_by_configuration']
            L.append('- %s arm, difference of the conditional means within the reference-support domain of each configuration separately (AA-F − AA-C; does not replace the full-pool G, and is not a common-support-domain comparison): predicted %s, observed %s. Coverage: AA-C %.4f to %.4f, AA-F %.4f to %.4f.'
                     % (arm, f(g['predicted']), f(g['observed_on_the_same_cells']), cov['AA-C']['min'], cov['AA-C']['max'], cov['AA-F']['min'], cov['AA-F']['max']))
        L.append('')
    L += ['Note: this table reports prediction errors side by side; it does not automatically judge a prediction as successful, compatible or failed by the leave-one-out residual range, nor does it judge directly from the errors that the operation changed the within-bin relation. '
          'The errors may also involve the estimation precision of the old curve, the distribution within bins, support screening and time state; the geometry, orientation, environment and contact membership of WDF were also not fixed.', '']
    return '\n'.join(L)


# ---------------------------------------------------------------- command line

def collect(rows, collected):
    arrays, absent = {}, {}
    for rid, row in rows.items():
        digest, why = receipt_ok(Path(collected) / rid, row)
        if digest is None:
            absent[rid] = why
        else:
            arrays[rid] = (Path(collected) / rid / 'SCIENCE' / 'SITE_FRAMES_100PS.npz', digest)
    return arrays, absent


def write(out, name, obj):
    with (out / name).open('x') as fh:
        json.dump(obj, fh, ensure_ascii=False, indent=1, allow_nan=False)
        fh.write('\n')


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('stage', nargs='?', choices=('geometry', 'direction'))
    ap.add_argument('--collected', type=Path)
    ap.add_argument('--contract', type=Path)
    ap.add_argument('--locks', type=Path)
    ap.add_argument('--gate', type=Path, help='output folder of the geometry stage')
    ap.add_argument('--gate-sha256', help='the sha256 of GEOMETRY_GATE.json that the geometry stage fixed and printed')
    ap.add_argument('--out', type=Path)
    ap.add_argument('--self-test', action='store_true')
    ap.add_argument('--replay', action='store_true', help='with --self-test: also replay the twelve registered parent arrays')
    a = ap.parse_args(argv)
    if a.self_test:
        return 0 if self_test(a.replay) else 1
    if not (a.stage and a.collected and a.contract and a.out):
        ap.error('stage, --collected, --contract and --out are required')
    try:
        manifest = a.contract.resolve().parent.parent / 'MANIFEST.sha256'
        req(manifest.is_file() and [sha(a.contract), 'contract/RUNS.json'] in [line.split() for line in manifest.read_text().splitlines()],
            'the contract is not the contract/RUNS.json listed in its package manifest')
        locks = check_locks(a.locks, a.contract, manifest)
        reference = load_reference()
        rows = plan(a.contract)
        if a.stage == 'direction':                               # the fixed geometry output is checked before anything is opened
            req(a.gate is not None and (a.gate / 'GEOMETRY_GATE.json').is_file() and (a.gate / 'GEOMETRY_FIXED.json').is_file(),
                'the direction stage needs --gate, the output folder of the geometry stage (GEOMETRY_GATE.json and GEOMETRY_FIXED.json)')
            fixed = json.loads((a.gate / 'GEOMETRY_FIXED.json').read_text())
            now = sha(a.gate / 'GEOMETRY_GATE.json')
            req(isinstance(a.gate_sha256, str) and len(a.gate_sha256) == 64, 'the direction stage needs --gate-sha256, the digest fixed at the end of the geometry stage')
            req(fixed.get('geometry_gate_sha256') == now == a.gate_sha256, 'GEOMETRY_GATE.json is not the output fixed at the end of the geometry stage')
            gate = json.loads((a.gate / 'GEOMETRY_GATE.json').read_text())
            req(gate.get('locks') == locks and gate.get('program_sha256') == sha(__file__) and gate['distance_resolved']['reference_sha256'] == REFERENCE_SHA,
                'the geometry output was made under other locks, by another program version or with another reference table')
        arrays, absent = collect(rows, a.collected)
        H, R = registered_modules()
        import numpy as np
        if a.stage == 'geometry':
            gate = geometry_stage(np, H, rows, arrays, reference)
            gate.update(locks=locks, not_read=absent, program_sha256=sha(__file__))
            a.out.mkdir(parents=True, exist_ok=False)
            write(a.out, 'GEOMETRY_GATE.json', gate)
            digest = sha(a.out / 'GEOMETRY_GATE.json')
            write(a.out, 'GEOMETRY_FIXED.json', dict(geometry_gate_sha256=digest, UTC=datetime.now(timezone.utc).strftime('%Y-%m-%dT%H:%M:%SZ'), runs=len(arrays),
                                                    not_read=sorted(absent), program_sha256=sha(__file__), locks=locks,
                                                    note='fixed before any direction of a restrained run was read; the direction stage must be given this sha256'))
            print(json.dumps({'status': 'GEOMETRY_WRITTEN', 'runs': len(arrays), 'not_read': len(absent), 'geometry_gate_sha256': digest,
                              'verdicts': {arm: gate['arms'][arm]['main']['verdict'] for arm in ARMS}}))
            return 0
        per_run, values, cells = direction_stage(np, H, R, rows, arrays, gate)
        E = load(HERE / 'intervention_entry.py', 'intervention_entry')
        try:
            result = E.evaluate(values, gate)
        except E.Rejected as r:
            raise Refused('statistics entry: ' + str(r))
        result['inputs'] = dict(geometry_gate_sha256=now, geometry_fixed_UTC=fixed.get('UTC'), locks=locks, not_read=absent)
        resolved = distance_resolved(np, rows, cells, gate, reference, {rid: {w: per_run[rid]['windows'][w]['delta_prime'] for w in REGISTERED_WINDOWS} for rid in per_run})
        a.out.mkdir(parents=True, exist_ok=False)
        write(a.out, 'PER_RUN.json', dict(schema='ci-per-run-v1', registered_programs=REGISTERED, runs=per_run))
        write(a.out, 'VALUES.json', values)
        write(a.out, 'RESULTS.json', result)
        write(a.out, 'DISTANCE_RESOLVED.json', resolved)
        (a.out / 'RESULTS.md').write_text(E.markdown(result), encoding='utf-8')
        (a.out / 'DISTANCE_RESOLVED.md').write_text(resolved_markdown(resolved), encoding='utf-8')
        print(json.dumps({'status': 'DIRECTION_WRITTEN', 'runs': len(arrays), 'not_read': len(absent)}))
        return 0
    except Refused as r:
        print(json.dumps({'status': 'REFUSED', 'reason': str(r)}, ensure_ascii=False))
        return 3


# ---------------------------------------------------------------- reference table of the registered C parents

def reference_responses(np, per_run):
    """per_run[parent] = {'configuration', 'windows': {window: counts by cell}}. Supported cells and responses per configuration."""
    out = {}
    for c in CONFIGS:
        out[c] = {}
        for win in REGISTERED_WINDOWS:
            group = [v['windows'][win] for _, v in sorted(per_run.items()) if v['configuration'] == c]
            n, y, x = (np.array([g[k] for g in group], float) for k in ('n', 'y_dual', 'x_dual'))
            keep = [b for b in range(N_CELLS) if (n[:, b] >= MIN_CELL_RECORDS).all()]
            response = [float(np.mean((y[:, b] - x[:, b]) / n[:, b])) if b in keep else None for b in range(N_CELLS)]
            out[c][win] = dict(parents=len(group), supported_cells=keep, supported_cell_labels_nm=[cell_label(b) for b in keep], response=response,
                               record_share_in_supported_cells=[float(n[k][keep].sum() / n[k].sum()) for k in range(len(group))])
    return out


def reference_cells_of_parents(np, H, R):
    """Counts by cell of the twelve registered parents, with the identity checks against the registered reading."""
    registered = json.loads((C_PACK / 'DEPLOY/READ_C_AA/readout_AA/RESULTS.json').read_text())
    reg = {r['run_id']: r for r in registered['runs'] if r['identity']['composition'] == 'X24Y08'}
    req(len(reg) == 12, 'the registered C reading does not hold twelve X24Y08 runs')
    per_run, worst = {}, 0.0
    for rid in sorted(reg):
        path = C_PACK / 'DEPLOY/AA_POSTREAD_20261119/collected_AA' / rid / 'SCIENCE/SITE_FRAMES_100PS.npz'
        digest = sha(path)
        req(registered['inputs'][rid]['gate']['sites_sha256'] == digest, 'array of %s is not the one the registered reading was made from' % rid)
        row = dict(run_id=rid, species=[X] * 24 + [Y] * 8)
        windows, _, cells = run_direction(np, H, R, path, row)
        for win in REGISTERED_WINDOWS:
            c, w = cells[win], reg[rid]['windows'][win]
            req(sum(c['n']) == w['D']['X>Y'], 'record count of %s differs from the registered denominator' % rid)
            worst = max(worst, abs((sum(c['y_dual']) - sum(c['x_dual'])) / sum(c['n']) - w['delta_prime']))
        per_run[rid] = dict(configuration='AA-C' if '__AA_C__' in rid else 'AA-F', sites_sha256=digest,
                            windows={win: dict(cells[win], records=sum(cells[win]['n']), delta_prime=reg[rid]['windows'][win]['delta_prime']) for win in REGISTERED_WINDOWS})
    req(worst < 1e-15, 'the cells of the parents do not reproduce the registered Delta')
    return per_run, worst


# ---------------------------------------------------------------- self-test

def synthetic_rows():
    rows = {}
    for c in CONFIGS:
        for a in ARMS:
            for b in 'AB':
                for p in (1, 2, 3):
                    rid = 'ciaa__X24Y08__%s__%s__%s__p%d' % (c.replace('-', '_'), a.upper(), b, p)
                    rows[rid] = dict(run_id=rid, arm='AA', role='production', configuration=c, intervention=a, batch=b, packing_replica=p,
                                     parent_run_id='hetaa__X24Y08__%s__N32__HIGH__%s__p%d' % (c.replace('-', '_'), b, p), species=[X] * 24 + [Y] * 8)
    return rows


def self_test(replay):
    import numpy as np
    checks = []

    def ok(name, cond):
        checks.append((name, bool(cond)))

    def refused(fn, reason):
        try:
            fn()
        except Refused as r:
            return reason in str(r)
        return False

    rng = np.random.default_rng(20261120)
    # 1. cells keep the full mass, including what lies outside 0.30-1.50 nm
    h = histogram(np, [0.10, 0.29, 0.30, 0.3499, 0.60, 1.4999, 1.50, 2.0])
    ok('cells: full mass with underflow and overflow', abs(h.sum() - 1) < 1e-15 and abs(h[0] - 2 / 8) < 1e-15 and abs(h[-1] - 2 / 8) < 1e-15 and abs(h[1] - 2 / 8) < 1e-15
       and abs(h[7] - 1 / 8) < 1e-15 and abs(h[24] - 1 / 8) < 1e-15 and len(h) == N_CELLS == 26)
    ok('cell labels', cell_label(0) == 'below 0.30' and cell_label(1) == '0.30-0.35' and cell_label(24) == '1.45-1.50' and cell_label(25) == '1.50 and above')
    p = population(np, [0.50, 0.61, 0.63, 0.70], 'near')
    ok('near arm: severe share counts only more than 0.02 nm beyond 0.60', p['severe_share'] == 0.5 and p['inside_share'] == 0.25)
    p = population(np, [0.67, 0.69, 0.70, 0.94, 0.96, 0.98], 'far')
    ok('far arm: severe share on both sides', abs(p['severe_share'] - 2 / 6) < 1e-15 and abs(p['inside_share'] - 2 / 6) < 1e-15)
    # 2. each run is normalised before the six runs are averaged: unequal exposure must not weight the comparison
    def runs_with(counts, centre_small, centre_big):
        return [population(np, rng.normal(centre_big if k == 0 else centre_small, 0.01, n), 'far') for k, n in enumerate(counts)]
    same = {c: runs_with([200000, 2000, 2000, 2000, 2000, 2000], 0.80, 0.90) for c in CONFIGS}
    cmp_same = compare(np, same)
    pooled = (200000 * 0.90 + 5 * 2000 * 0.80) / 210000
    ok('equal run weight, not pooled by record count', abs(cmp_same['mean_nm']['AA-C'] - (0.90 + 5 * 0.80) / 6) < 2e-4 and abs(cmp_same['mean_nm']['AA-C'] - pooled) > 0.05)
    shifted = {'AA-C': runs_with([3000] * 6, 0.78, 0.78), 'AA-F': runs_with([3000] * 6, 0.82, 0.82)}
    c2 = compare(np, shifted)
    ok('a 0.04-nm shift fails the mean and the overlap criteria', not c2['criteria']['mean_difference'] and not c2['criteria']['overlap'] and c2['criteria']['severe_every_run'])
    one_bad = {'AA-C': runs_with([3000] * 6, 0.80, 0.80), 'AA-F': runs_with([3000] * 5, 0.80, 0.80) + [population(np, np.r_[rng.normal(0.80, 0.01, 2900), np.full(100, 1.05)], 'far')]}
    c3 = compare(np, one_bad)
    ok('one run beyond the target fails the per-run criterion although the average is small', not c3['criteria']['severe_every_run'] and np.mean(c3['severe_share_by_run']['AA-F']) < 0.01)
    # 3. verdict logic on synthetic geometry records: comparable, missing run, zero contact
    rows = synthetic_rows()

    def record(rid, centre, zero=False):
        row = rows[rid]
        pop = lambda: population(np, rng.normal(centre, 0.02, 4000), row['intervention'])
        return dict(sites_sha256='0' * 64, windows={w: dict(all_WFD_molecule_frames=pop(), hetero_contact_records=None if zero else pop()) for w in WINDOWS})
    centre = {'near': 0.50, 'far': 0.82}
    runs = {rid: record(rid, centre[r['intervention']]) for rid, r in rows.items()}
    arms = arm_verdicts(np, runs, rows)
    ok('verdict COMPARABLE when every criterion holds', all(arms[a][w]['verdict'] == 'COMPARABLE' for a in ARMS for w in WINDOWS))
    gone = sorted(rid for rid, r in rows.items() if r['intervention'] == 'far')[0]
    arms = arm_verdicts(np, {k: v for k, v in runs.items() if k != gone}, rows)
    ok('missing run gives PLAN_INCOMPLETE for its arm only', arms['far']['main']['verdict'] == 'PLAN_INCOMPLETE' and arms['far']['main']['missing_runs'] == [gone]
       and arms['near']['main']['verdict'] == 'COMPARABLE')
    arms = arm_verdicts(np, dict(runs, **{gone: record(gone, 0.82, zero=True)}), rows)
    ok('zero contact records gives NOT_ESTIMABLE', arms['far']['main']['verdict'] == 'NOT_ESTIMABLE' and arms['far']['main']['hetero_contact_records']['runs_without_a_record'] == [gone])
    off = dict(runs)
    for rid, r in rows.items():
        if r['intervention'] == 'far' and r['configuration'] == 'AA-F':
            off[rid] = record(rid, 0.86)
    arms = arm_verdicts(np, off, rows)
    ok('different in-interval position gives NOT_COMPARABLE while the target is held', arms['far']['main']['verdict'] == 'NOT_COMPARABLE' and arms['far']['main']['target_held_every_run'])
    ok('gate verdicts carry no direction field', not any(k in json.dumps(arms) for k in ('delta', 'dual', 'FOCAL2', 'PARTNER2')))
    # 4. the molecule-frame part on the collected rehearsal (pull distances, 10-15 ns, k = 50000): ROOT's preview numbers
    r2 = HERE.parent / 'ROOT_REVIEW' / 'runs'
    if r2.is_dir():
        got = {}
        for d in sorted(r2.iterdir()):
            if 'k50000' in d.name:
                a = np.array([line.split() for line in open(d / 'md_pullx.xvg') if line[0] not in '#@'], float)
                t, r = a[:, 0], a[:, 1:25]
                cfg, arm = d.name.split('__')[0].replace('_', '-'), d.name.split('__')[1].split('_')[0]
                got[(arm, cfg)] = population(np, r[(t >= 10000) & (t <= 15000)], arm)
        ok('rehearsal: 12,024 molecule-frames per case', all(v['n'] == 12024 for v in got.values()) and len(got) == 4)
        prev = {arm: compare(np, {c: [got[(arm, c)]] * 6 for c in CONFIGS}) for arm in ARMS}
        ok('rehearsal near preview equals ROOT (0.010449 nm, 0.918912)', abs(prev['near']['mean_difference_nm'] - 0.010449) < 5e-7 and abs(prev['near']['overlap_coefficient'] - 0.918912) < 5e-7)
        ok('rehearsal far preview equals ROOT (0.035745 nm, 0.809215)', abs(prev['far']['mean_difference_nm'] - 0.035745) < 5e-7 and abs(prev['far']['overlap_coefficient'] - 0.809215) < 5e-7)
        want = {('near', 'AA-C'): 0.033267, ('far', 'AA-C'): 0.016633, ('near', 'AA-F'): 0.016633, ('far', 'AA-F'): 0.033267}
        ok('rehearsal severe shares equal ROOT', all(abs(100 * got[k]['severe_share'] - v) < 5e-6 for k, v in want.items()))
    else:
        ok('rehearsal files present', False)
    # 5. distance-resolved table on hand-made counts: cells, common support, common weights, prediction
    class Fake:                                                    # the two registered primitives this function uses, on a 3-frame toy
        @staticmethod
        def window_indices(np_, t, bounds, step):
            return np_.nonzero((t >= bounds[0]) & (t <= bounds[1]))[0]
    species = [X] * 2 + [Y] * 2
    L3 = np.zeros((3, 4, 4), np.uint8)
    L3[0, 0, 2], L3[0, 1, 3], L3[1, 0, 2], L3[1, 0, 3], L3[2, 1, 2] = 5, 3, 12, 1, 10          # X-dual, Y-dual, Y-dual, one edge, X-dual
    L3[0, 0, 1] = 15                                                                          # an X-X contact: not a hetero record
    r_cc = np.array([[0.20, 0.52, 9, 9], [0.52, 0.80, 9, 9], [0.80, 1.60, 9, 9]], float)
    c = cell_counts(np, Fake, np.array([0., 1., 2.]), L3, r_cc, species, (0., 2.))
    b = lambda v: int(cell_index(np, v))
    want_n, want_y, want_x = [0] * 26, [0] * 26, [0] * 26
    for rr, kind in ((0.20, 'x'), (0.52, 'y'), (0.52, 'y'), (0.52, None), (1.60, 'x')):
        want_n[b(rr)] += 1
        if kind == 'y':
            want_y[b(rr)] += 1
        if kind == 'x':
            want_x[b(rr)] += 1
    ok('cell counts: hetero records only, WFD distance, both dual kinds, underflow and overflow kept', c == dict(n=want_n, y_dual=want_y, x_dual=want_x) and c['n'][0] == 1 and c['n'][25] == 1)
    cells = lambda n5, y5, x5: {k: [0] * 5 + list(v) + [0] * (26 - 5 - len(v)) for k, v in (('n', n5), ('y_dual', y5), ('x_dual', x5))}
    a_run = cells([1000, 1000, 150], [100, 300, 60], [300, 100, 0])               # cell responses -0.2, +0.2, +0.4; third cell thin
    b_run = cells([400, 1600, 500], [40, 480, 200], [120, 160, 0])                # the same responses in the first two cells, other distances
    plan_ = support_plan(np, {'a': a_run['n'], 'b': b_run['n']})
    ok('common support drops a cell that is thin in one run', plan_['status'] == 'FIXED' and plan_['cells'] == [5, 6] and abs(sum(plan_['weights']) - 1) < 1e-15
       and abs(plan_['weights'][0] - (0.5 + 0.2) / 2) < 1e-15 and abs(plan_['coverage']['a'] - 2000 / 2150) < 1e-15 and abs(plan_['coverage']['b'] - 2000 / 2500) < 1e-15)
    sa, sb = three_steps(np, a_run, plan_['cells'], plan_['weights']), three_steps(np, b_run, plan_['cells'], plan_['weights'])
    ok('three steps: all records, common support, common weights', abs(sa['all_records'] - (460 - 400) / 2150) < 1e-15 and abs(sa['common_support'] - 0.0) < 1e-15
       and abs(sb['common_support'] - (520 - 280) / 2000) < 1e-15 and abs(sa['common_weights'] - sb['common_weights']) < 1e-15 and abs(sa['common_weights'] - (0.35 * -0.2 + 0.65 * 0.2)) < 1e-15)
    ok('an empty cell is never read as a zero response', support_plan(np, {'a': cells([1000, 0, 0], [0] * 3, [0] * 3)['n'], 'b': b_run['n']})['cells'] == [5])
    ok('no common cell gives NOT_ESTIMABLE', support_plan(np, {'a': cells([1000, 0, 0], [0] * 3, [0] * 3)['n'], 'b': cells([0, 1000, 0], [0] * 3, [0] * 3)['n']})['status'] == 'NOT_ESTIMABLE')
    ref_win = dict(supported_cells=[5, 6], response=[None] * 5 + [-0.2, 0.2] + [None] * 19)
    pa = predict(np, a_run['n'], ref_win)
    ok('prediction: reference responses weighted with the run\'s own records', abs(pa['predicted_delta'] - 0.0) < 1e-15 and abs(pa['coverage'] - 2000 / 2150) < 1e-15
       and abs(predict(np, b_run['n'], ref_win)['predicted_delta'] - (400 * -0.2 + 1600 * 0.2) / 2000) < 1e-15)
    ok('prediction without a record in the reference cells is NOT_ESTIMABLE', predict(np, cells([0, 0, 500], [0] * 3, [0] * 3)['n'], ref_win).get('status') == 'NOT_ESTIMABLE')
    rr = reference_responses(np, {'p%d' % k: dict(configuration=cfg, windows={w: (a_run if k % 2 else b_run) for w in REGISTERED_WINDOWS}) for k in range(4) for cfg in (CONFIGS[k // 2],)})
    ok('reference responses: equal-run mean of the cell values, thin cells left out', rr['AA-C']['main']['supported_cells'] == [5, 6] and abs(rr['AA-C']['main']['response'][5] + 0.2) < 1e-15
       and rr['AA-C']['main']['response'][7] is None)
    toy = dict(runs={'%s_%d' % (c, k): dict(configuration=c, windows={w: cells([1000, 1000, 0], [100 + 100 * k, 300, 0], [300, 100, 0]) for w in REGISTERED_WINDOWS})
                     for c in CONFIGS for k in range(3)}, configurations={c: {w: dict(supported_cells=[5, 6]) for w in REGISTERED_WINDOWS} for c in CONFIGS})
    loo = reference_leave_one_out(np, toy)['main'][CONFIGS[0]]
    # cell 5 values: -0.2, -0.1, 0.0; cell 6 value 0.2 in all; equal records, so observed = mean of the two cells and predicted uses the other two parents
    ok('leave-one-out yardstick: each parent against the other parents of its configuration', all(abs(a - b) < 1e-15 for a, b in zip(loo['observed_minus_predicted'], [(-0.2 - -0.05) / 2, (-0.1 - -0.1) / 2, (0.0 - -0.15) / 2])))
    # 6. the pinned reference table and (with --replay) its re-derivation from the registered arrays
    try:
        reference = load_reference()
        ok('reference table is the pinned file', True)
    except Refused:
        reference = None
        ok('reference table is the pinned file', False)
    ok('another reference file is refused', refused(lambda: load_reference(pin='0' * 64), 'not the pinned file'))
    if replay and reference is not None:
        H, R = registered_modules()
        per_run, worst = reference_cells_of_parents(np, H, R)
        ok('replay: twelve parent arrays read, cells add up to the registered counts (largest difference of Delta %.1e)' % worst, len(per_run) == 12 and worst < 1e-15)
        ok('replay: the reference table equals its re-derivation from the arrays', reference['runs'] == json.loads(json.dumps(per_run))
           and reference['configurations'] == json.loads(json.dumps(reference_responses(np, per_run))))
        registered = json.loads((C_PACK / 'DEPLOY/READ_C_AA/readout_AA/RESULTS.json').read_text())
        reg = {r['run_id']: r for r in registered['runs'] if r['identity']['composition'] == 'X24Y08'}
        collected = C_PACK / 'DEPLOY/AA_POSTREAD_20261119/collected_AA'
        worst, records_equal, halves_ok = 0.0, True, True
        for rid in sorted(reg):
            row = dict(run_id=rid, species=[X] * 24 + [Y] * 8, intervention='near', configuration='AA-C' if '__AA_C__' in rid else 'AA-F')
            path = collected / rid / 'SCIENCE' / 'SITE_FRAMES_100PS.npz'
            windows, _, cells_ = run_direction(np, H, R, path, row)
            geo = run_geometry(np, H, path, row)
            for win in REGISTERED_WINDOWS:
                w = reg[rid]['windows'][win]
                worst = max(worst, abs(windows[win]['delta_prime'] - w['delta_prime']), abs(windows[win]['q']['X>Y']['FOCAL2'] - w['q']['X>Y']['FOCAL2']),
                            abs(windows[win]['g']['X>Y'] - w['g']['X>Y']))
                records_equal &= geo[win]['support']['hetero_contact_records'] == w['D']['X>Y'] == geo[win]['hetero_contact_records']['n']
                records_equal &= geo[win]['all_WFD_molecule_frames']['n'] == 24 * 2891 and geo[win]['support']['records_by_WFD_distance_cell'] == cells_[win]['n']
            d1, d2 = (windows[h]['D']['X>Y'] for h in ('main_h1', 'main_h2'))
            halves_ok &= d1 + d2 == windows['main']['D']['X>Y'] and geo['main_h1']['time_points'] + geo['main_h2']['time_points'] == 2891
        ok('replay: Delta, X-dual share and g equal the registered reading (largest difference %.1e)' % worst, worst < 1e-12)
        ok('replay: record membership by cell is the same in the geometry and the direction functions and equals the registered denominator', records_equal)
        ok('replay: the two half windows add up to the primary window', halves_ok)
    failed = [n for n, c in checks if not c]
    print('self-test %d of %d' % (len(checks) - len(failed), len(checks)) + ('' if not failed else '; FAILED: ' + '; '.join(failed)))
    return not failed


if __name__ == '__main__':
    sys.exit(main())
