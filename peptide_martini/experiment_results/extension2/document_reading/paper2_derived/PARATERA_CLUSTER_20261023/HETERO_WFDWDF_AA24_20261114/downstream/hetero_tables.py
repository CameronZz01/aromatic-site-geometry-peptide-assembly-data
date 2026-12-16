#!/usr/bin/env python3
"""Per-run integer tables for the hetero WFD/WDF boxes (design C; records, masks and pools as in design v2.1 section 3).

This file is hetero_tables.py of the first hetero pack (HETERO_AA24_CG6_20261110/downstream) with the pair replaced:
X = WFD (species code 0, the role KWW had), Y = WDF (code 1, the role WKW had). The counting functions are unchanged.

  new hetero run   hetero_tables.py --arm (AA|CG) --run-id RID --collected DIR --locks DIR --out DIR
  signed old data  hetero_tables.py --arm AA --run-id RID --sites SAMPLED_EVENTS600.npz --out DIR [--pseudo-species FILE.json]
  fixture          hetero_tables.py --arm CG --run-id fixture__... --sites SITE_KEYS.npz --peptides PEPTIDE_FRAMES.npz --fixture --out DIR

Input: the raw array file of a reader (AA: SCIENCE/SITE_FRAMES_100PS.npz; CG: SCIENCE/SITE_KEYS.npz with
SCIENCE/PEPTIDE_FRAMES.npz), or a signed pure-system file with the same key encoding (SAMPLED_EVENTS600.npz).
Output: DIR/TABLES.npz and DIR/TABLES.json. Counts only; the single non-integer content is the pair of sums
kept with the ring-geometry histograms of the AA arm. No proportion is formed in this program.

Record: (time point, focal peptide, partner peptide), every ordered pair of different peptides.
Mask: F1P1*1 + F1P2*2 + F2P1*4 + F2P2*8 (F focal site, P partner site, each in its own chain order).
Pair type: focal > partner, X>X, X>Y, Y>X, Y>Y (X = WFD, Y = WDF).

What an input is, is decided from its content, not from the run id typed on the command line (see gate()):
a file whose sha256 is listed in KNOWN_INPUTS.json is signed pure-system data or the engineering fixture and needs no
lock; every other file is treated as a new hetero array. A new hetero array is read only as a production run of the
package run list, with the receipt of the registered reader, under the locks of design section 7, and only when every
planned run of its arm is finished (read over its full length, or declared terminal). Rehearsal boxes are never read.
--collected DIR holds one sub-folder per planned run: <run id>/READ_TECHNICAL.json and <run id>/SCIENCE/ as the reader
wrote them, or <run id>/TERMINAL_DECLARATION.json for a run that will not be read.
"""
import argparse
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

sys.dont_write_bytecode = True
SCHEMA = 'hetero-tables-v2'
HERE = Path(__file__).resolve().parent
PACKAGES = (HERE.parent / 'package',                                             # the AA pack
            HERE.parent.parent / 'HETERO_WFDWDF_CG6_20261114' / 'package')        # the matched CG pack (a pack of its own)
ARRAY_NAMES = {'AA': 'SITE_FRAMES_100PS.npz', 'CG': 'SITE_KEYS.npz'}
NEW_KINDS = {'AA': 'hetaa', 'CG': 'hetcg'}
N = 32
TYPES = ('X>X', 'X>Y', 'Y>X', 'Y>Y')
SEQ_CODE = {'WFD': 0, 'WDF': 1}
PI = (0, 1, 4, 5, 2, 3, 6, 7, 8, 9, 12, 13, 10, 11, 14, 15)       # the same contact pattern seen from the partner's side
CLASSES = {'E1': (1, 2, 4, 8), 'FOCAL2': (5, 10), 'PARTNER2': (3, 12), 'SAME': (9,), 'CROSS': (6,), 'E3': (7, 11, 13, 14), 'E4': (15,)}
OPP_FIELDS = ('possible_ordered_pairs', 'contact_records', 'distinct_ordered_pairs_with_contact', 'times_with_contact', 'times')
DIST_EDGES_NM = [round(0.02 * i, 2) for i in range(76)]            # 75 bins of 0.02 nm, then one overflow bin
ANGLE_EDGES_DEG = [5 * i for i in range(19)]                        # 18 bins of 5 degrees
DOWNSTREAM_FILES = ('hetero_tables.py', 'hetero_readout.py', 'KNOWN_INPUTS.json')
ARMS = {
    # AA: 0.1 ns grid from 10.0 to 600.0 ns. Static pool = earlier end points of the 1 ns pairs (2891 time points per window).
    'AA': dict(first_ps=10000.0, step_ps=100.0, frames=5901, n_t=2891,
               windows={'main': dict(static=(10000.0, 299000.0), pairs=(10000.0, 300000.0)),
                        'main_shift300': dict(static=(310000.0, 599000.0), pairs=(310000.0, 600000.0))},
               lags={'tau1000ps': 10, 'tau10000ps': 100}, static_points=2891, pair_counts={'tau1000ps': 2891, 'tau10000ps': 2801}),
    # CG: 1 ns grid from 0.5 to 599.5 ns. Static pool = all 300 frames of a window (as the E9 reference).
    'CG': dict(first_ps=500.0, step_ps=1000.0, frames=600, n_t=300,
               windows={'main': dict(static=(500.0, 299500.0), pairs=(500.0, 299500.0)),
                        'late': dict(static=(300500.0, 599500.0), pairs=(300500.0, 599500.0))},
               lags={'tau1000ps': 1, 'tau10000ps': 10}, static_points=300, pair_counts={'tau1000ps': 299, 'tau10000ps': 290}),
}


class Refused(Exception):
    def __init__(self, code, why):
        super().__init__(why)
        self.code = code


def need(ok, why):
    if not bool(ok):
        raise AssertionError(why)


def sha(path):
    with open(path, 'rb') as fh:
        return hashlib.file_digest(fh, 'sha256').hexdigest()


def utc():
    return datetime.now(timezone.utc).isoformat()


def parse_run_id(run_id):
    p = run_id.split('__')
    if p[0] == 'hetaa' and len(p) == 7:
        return dict(kind='hetaa', arm='AA', composition=p[1], configuration=p[2], batch=p[5], packing=p[6])
    if p[0] == 'hetcg' and len(p) == 6:
        return dict(kind='hetcg', arm='CG', composition=p[1], configuration=p[2], batch=None, packing=p[5])
    if p[0] == 'e12aa' and len(p) == 6:
        return dict(kind='pure_aa', arm='AA', composition=p[1], configuration=p[2], batch=p[4], packing=p[5], sequence=p[1])
    return dict(kind=p[0], arm=None)


def req(ok, why, code=3):
    if not ok:
        raise Refused(code, why)


def load_json(path, what):
    try:
        value = json.loads(Path(path).read_text())
    except (OSError, ValueError):
        raise Refused(3, what + ' is missing or is not JSON') from None
    req(isinstance(value, dict), what + ' is not a JSON object')
    return value


def known_inputs():
    return json.loads((HERE / 'KNOWN_INPUTS.json').read_text())


def plan():
    """The formal run lists (contract/RUNS.json of the AA pack and of the matched CG pack), each accepted only as the file
    listed in its own package manifest. Returns (rows by run id, identity of the packs: the sha256 of the sorted manifest
    sha256 values joined by newlines)."""
    rows, manifests = {}, []
    for package in PACKAGES:
        if not package.is_dir():
            continue
        runs_json, manifest = package / 'contract/RUNS.json', package / 'MANIFEST.sha256'
        req(runs_json.is_file() and manifest.is_file(), 'a cluster package lacks contract/RUNS.json or MANIFEST.sha256: ' + package.parent.name)
        req([sha(runs_json), 'contract/RUNS.json'] in [line.split() for line in manifest.read_text().splitlines()],
            'contract/RUNS.json is not the file listed in the package manifest: ' + package.parent.name)
        for r in json.loads(runs_json.read_text())['runs']:
            req(r['run_id'] not in rows, 'a run id is listed in two packs: ' + r['run_id'])
            rows[r['run_id']] = r
        manifests.append(sha(manifest))
    req(bool(rows), 'no cluster package is next to the downstream folder')
    return rows, hashlib.sha256('\n'.join(sorted(manifests)).encode()).hexdigest()


def planned(rows, arm):
    return sorted(rid for rid, r in rows.items() if r['arm'] == arm and r['role'] == 'production')


def check_locks(locks, manifest):
    """SCIENCE_LOCK.json (written by ROOT) and the final READER_REGISTRATION.json: bound to each other by sha256, to the
    package manifest and to the current downstream files. Fields are compared, not searched for as text."""
    req(locks is not None, 'new hetero run: --locks is required')
    locks = Path(locks)
    science, registration = locks / 'SCIENCE_LOCK.json', locks / 'READER_REGISTRATION.json'
    for path in (science, registration):
        req(path.is_file(), 'lock missing: ' + path.name)
    reg, lock = load_json(registration, 'READER_REGISTRATION.json'), load_json(science, 'SCIENCE_LOCK.json')
    req(reg.get('schema') == 'hetero-reader-registration-v2' and reg.get('status') == 'FINAL',
        'READER_REGISTRATION.json is not a final registration (a candidate opens nothing)')
    for name in DOWNSTREAM_FILES:
        req(reg.get('downstream_sha256', {}).get(name) == sha(HERE / name), 'READER_REGISTRATION.json does not carry the current sha256 of ' + name)
    design = reg.get('design_sha256')
    req(isinstance(design, str) and len(design) == 64, 'READER_REGISTRATION.json names no design')
    req(reg.get('package_manifest_sha256') == manifest, 'READER_REGISTRATION.json was made for another package manifest')
    req(lock.get('status') == 'FROZEN' and lock.get('design_sha256') == design and lock.get('package_manifest_sha256') == manifest,
        'SCIENCE_LOCK.json does not freeze this design and this package (fields status = FROZEN, design_sha256, package_manifest_sha256)')
    req(reg.get('science_lock_sha256') == sha(science), 'READER_REGISTRATION.json was not finalised against this SCIENCE_LOCK.json')
    return reg, {'SCIENCE_LOCK.json': sha(science), 'READER_REGISTRATION.json': sha(registration), 'design_sha256': design,
                 'package_manifest_sha256': manifest}


def receipt_complete(rec, row):
    """Is this reader receipt the full-length reading of this planned run (field names of read_hetaa.py / read_hetcg.py)."""
    if rec.get('run_id') != row['run_id'] or rec.get('mode') != 'full':
        return False
    if row['arm'] == 'AA':
        v = rec.get('validate') or {}
        return (rec.get('schema') == 'hetaa-reader-v1' and rec.get('status') == 'PASS' and rec.get('exit_code') == 0
                and v.get('window_ps') == [ARMS['AA']['first_ps'], 1000.0 * row['expected_ns']]
                and (rec.get('frames') or {}).get('sampled_frames_100ps') == ARMS['AA']['frames'])
    return rec.get('status') == 'READ_COMPLETE_RAW_ARRAYS_ONLY' and rec.get('science_frames') == ARMS['CG']['frames'] \
        and rec.get('grid_first_ps') == ARMS['CG']['first_ps'] and rec.get('grid_last_ps') == 1000.0 * row['expected_ns'] - ARMS['CG']['first_ps']


def check_receipt(row, sites, digest, peptides, receipt, reg):
    """The array file is the output of the registered reader for this run: receipt, array sha256 and reader sha256 agree."""
    req(receipt is not None and Path(receipt).is_file(), 'new hetero run: the reader receipt READ_TECHNICAL.json is required')
    rec = load_json(receipt, 'READ_TECHNICAL.json')
    req(receipt_complete(rec, row), 'READ_TECHNICAL.json is not the full-length reading receipt of this run')
    chain = reg.get('reading_chain', {}).get(row['arm'], {}).get('files_sha256', {})
    if row['arm'] == 'AA':
        identity, out = Path(sites).parent / 'IDENTITY.json', rec.get('outputs_sha256') or {}
        req(out.get('SCIENCE/' + ARRAY_NAMES['AA']) == digest, 'the receipt does not carry the sha256 of this array file')
        req(identity.is_file() and out.get('SCIENCE/IDENTITY.json') == sha(identity), 'IDENTITY.json next to the array is missing or is not the one of the receipt')
        ident = load_json(identity, 'IDENTITY.json')
        req(ident.get('run_id') == row['run_id'] and ident.get('role') == 'production' and ident.get('engineering_partial_window') is False
            and (ident.get('arrays_sha256') or {}).get(ARRAY_NAMES['AA']) == digest and ident.get('species') == row['species'],
            'IDENTITY.json does not bind this array to this production run')
        used, main_file = ident.get('reader_sha256') or {}, 'read_hetaa.py'
    else:
        out = rec.get('output_sha256') or {}
        req(out.get(ARRAY_NAMES['CG']) == digest, 'the receipt does not carry the sha256 of this array file')
        req(peptides is not None and Path(peptides).is_file() and out.get('PEPTIDE_FRAMES.npz') == sha(peptides),
            'PEPTIDE_FRAMES.npz is missing or is not the one of the receipt')
        used, main_file = rec.get('reader_sha256') or {}, 'read_hetcg.py'
    req(main_file in used and all(chain.get(n) == d for n, d in used.items()), 'the array was not made by the registered reader files')
    return {'receipt_sha256': sha(receipt)}


def plan_state(rows, arm, collected):
    """Design section 7, step 5: nothing of an arm is read before every planned run of it is finished, that is, read over
    its full length or declared terminal (a failure that reached a preset stop condition, recorded with who decided)."""
    req(collected is not None and Path(collected).is_dir(), 'new hetero run: --collected (one sub-folder per planned run) is required')
    states = {}
    for rid in planned(rows, arm):
        rec, declared = Path(collected) / rid / 'READ_TECHNICAL.json', Path(collected) / rid / 'TERMINAL_DECLARATION.json'
        if declared.is_file():
            d = load_json(declared, 'TERMINAL_DECLARATION.json')
            req(d.get('schema') == 'hetero-terminal-declaration-v1' and d.get('run_id') == rid and bool(d.get('reason')) and bool(d.get('decided_by')),
                'TERMINAL_DECLARATION.json is incomplete: ' + rid)
            states[rid] = {'state': 'TERMINAL_NOT_READ', 'reason': d['reason'], 'decided_by': d['decided_by'], 'sha256': sha(declared)}
        elif rec.is_file() and receipt_complete(load_json(rec, 'READ_TECHNICAL.json'), rows[rid]):
            states[rid] = {'state': 'READ_COMPLETE', 'sha256': sha(rec)}
        else:
            raise Refused(3, 'the %s arm is not finished: %s is neither read over its full length nor declared terminal' % (arm, rid))
    return states


def check_cg_result_lock(locks, rows, seen):
    cg = Path(locks) / 'CG_RESULT_LOCK.json'
    req(cg.is_file(), 'lock missing: CG_RESULT_LOCK.json (the matched CG arm is read and locked before any new AA reading)')
    lock = load_json(cg, 'CG_RESULT_LOCK.json')
    req(lock.get('schema') == 'hetero-cg-result-lock-v2' and lock.get('reader_registration_sha256') == seen['READER_REGISTRATION.json']
        and lock.get('science_lock_sha256') == seen['SCIENCE_LOCK.json'] and lock.get('declaration_no_new_AA_science_seen') is True
        and isinstance(lock.get('cg_results_sha256'), dict) and bool(lock['cg_results_sha256']),
        'CG_RESULT_LOCK.json is incomplete or was made under another registration or science lock')
    accounted = sorted(list(lock.get('runs_read') or []) + [x.get('run_id') for x in lock.get('runs_terminal_not_read') or []])
    req(accounted == planned(rows, 'CG'), 'CG_RESULT_LOCK.json does not account for every planned matched CG run')
    for rel, digest in lock['cg_results_sha256'].items():
        path = (Path(locks) / rel).resolve()
        req(path.is_file() and sha(path) == digest, 'CG result file named in the lock is missing or changed: ' + rel)
    return {'CG_RESULT_LOCK.json': sha(cg)}


def new_run(run_id, digest, locks, collected, receipt_sha=None):
    """Checks common to the array of a new hetero run and to tables made from it: production row of the run list, locks,
    finished arm, the receipt filed for the run, and for the AA arm the CG result lock. Returns (row, registration, checked)."""
    rows, manifest = plan()
    row = rows.get(run_id)
    req(row is not None, 'unknown input: not a signed pure-system file, not the fixture, and the run id is not in the package run list')
    req(row['role'] == 'production', 'rehearsal boxes are engineering fixtures and are never read for science', 4)
    reg, seen = check_locks(locks, manifest)
    seen.update(kind=NEW_KINDS[row['arm']], sites_sha256=digest, plan_state=plan_state(rows, row['arm'], collected))
    mine = seen['plan_state'][run_id]
    req(mine['state'] == 'READ_COMPLETE' and receipt_sha in (None, mine['sha256']),
        'this run was declared terminal, or the receipt is not the one filed for it in the collected folder')
    seen['receipt_sha256'] = mine['sha256']
    if row['arm'] == 'AA':
        seen.update(check_cg_result_lock(locks, rows, seen))
    return row, reg, seen


def gate(run_id, sites, peptides=None, receipt=None, locks=None, collected=None, fixture=False, pseudo=False):
    """Design v2.1 section 7. Called before any array is opened; the sha256 of the input bytes is the only thing taken
    from the file. The class of an input follows from that sha256, never from the run id. Returns what was checked."""
    req(sites is not None and Path(sites).is_file(), 'input file missing')
    digest, known = sha(sites), known_inputs()
    if digest in known['signed_pure_AA']:
        req(known['signed_pure_AA'][digest] == run_id, 'this signed pure-system file belongs to another run id')
        req(not fixture, 'a signed pure-system file is not read in fixture mode')
        return {'kind': 'signed_pure_AA', 'locks': 'not required: signed pure-system file listed in KNOWN_INPUTS.json', 'sites_sha256': digest}
    if digest in known['fixtures']:
        fx = known['fixtures'][digest]
        req(fixture and not pseudo and run_id == fx['run_id'] and peptides is not None and Path(peptides).is_file()
            and sha(peptides) == fx['peptides_sha256'], 'this file is the engineering fixture: read only as such (--fixture, its own run id and peptide file)')
        return {'kind': 'fixture', 'locks': 'not required: engineering fixture listed in KNOWN_INPUTS.json', 'sites_sha256': digest}
    req(not fixture and not pseudo, 'an input that is not listed in KNOWN_INPUTS.json is a new hetero array: no pseudo labels, no fixture mode')
    row, reg, seen = new_run(run_id, digest, locks, collected)
    req(receipt is not None and Path(receipt).is_file() and sha(receipt) == seen['receipt_sha256'], 'the receipt given is not the one filed for this run in the collected folder')
    check_receipt(row, sites, digest, peptides, receipt, reg)
    return seen


def gate_tables(folder, locks=None, collected=None):
    """The same decision for a TABLES folder, before any table is opened: by the sha256 of the array the tables were made
    from. For a new hetero run the locks, the plan state and the receipt are checked again. Returns (sidecar, checked)."""
    folder = Path(folder)
    meta = load_json(folder / 'TABLES.json', 'TABLES.json')
    req(meta.get('schema') == SCHEMA and (folder / 'TABLES.npz').is_file() and meta.get('tables_sha256') == sha(folder / 'TABLES.npz'),
        'TABLES.json does not belong to TABLES.npz: ' + folder.name)
    req(meta.get('program_sha256') == sha(HERE / 'hetero_tables.py'), 'the tables were not made by the current hetero_tables.py: ' + folder.name)
    run_id, digest, known = meta.get('run_id'), (meta.get('inputs_sha256') or {}).get('sites'), known_inputs()
    if digest in known['signed_pure_AA']:
        req(known['signed_pure_AA'][digest] == run_id, 'tables of a signed pure-system file under another run id')
        return meta, {'kind': 'signed_pure_AA', 'locks': 'not required: signed pure-system file listed in KNOWN_INPUTS.json', 'sites_sha256': digest}
    if digest in known['fixtures']:
        return meta, {'kind': 'fixture', 'sites_sha256': digest}
    row, reg, seen = new_run(run_id, digest, locks, collected, (meta.get('gate') or {}).get('receipt_sha256'))
    rec = load_json(Path(collected) / run_id / 'READ_TECHNICAL.json', 'READ_TECHNICAL.json')
    filed = (rec.get('outputs_sha256') or {}).get('SCIENCE/' + ARRAY_NAMES['AA']) if row['arm'] == 'AA' else (rec.get('output_sha256') or {}).get(ARRAY_NAMES['CG'])
    req(filed == digest, 'the tables were not made from the array of the receipt filed for this run')
    return meta, seen


def pair_masks(np, keys, offsets, n_frames, n=N):
    """L3[frame, focal, partner] = contact mask of the ordered pair; the convention of the signed layout count."""
    keys, offsets = np.asarray(keys, np.int64), np.asarray(offsets, np.int64)
    need(len(offsets) == n_frames + 1 and offsets[0] == 0 and offsets[-1] == len(keys) and (np.diff(offsets) >= 0).all(), 'key_offsets')
    left, right = keys // (2 * n), keys % (2 * n)
    need(len(keys) == 0 or ((left >= 0).all() and (left < right).all()), 'key_order')
    pl, sl, pr, sr = left // 2, left % 2, right // 2, right % 2
    need((pl != pr).all(), 'intramolecular_key')
    frame = np.repeat(np.arange(n_frames), np.diff(offsets))
    L3 = np.zeros((n_frames, n, n), np.uint8)
    np.bitwise_or.at(L3, (frame, pl, pr), (1 << (2 * sl + sr)).astype(np.uint8))
    np.bitwise_or.at(L3, (frame, pr, pl), (1 << (2 * sr + sl)).astype(np.uint8))
    return L3


def type_matrix(np, species, n=N):
    need(len(species) == n and set(species) <= set(SEQ_CODE), 'species')
    code = np.array([SEQ_CODE[s] for s in species])
    return 2 * code[:, None] + code[None, :], ~np.eye(n, dtype=bool)


def window_indices(np, t, bounds, step):
    """Static frame indices and, per lag, the earlier index of every pair that lies inside the window."""
    lo, hi = bounds
    earlier = np.nonzero((t[:len(t) - step] >= lo) & (t[step:] <= hi))[0] if step else np.nonzero((t >= lo) & (t <= hi))[0]
    return earlier


def site_counts(np, L):
    """n1, n2, I, U of every focal peptide from the masks of its partners (last axis = partner)."""
    first, second = (L & 3) != 0, (L >> 2) != 0
    return first.sum(-1), second.sum(-1), (first & second).sum(-1), (L != 0).sum(-1)


def dual_geometry(np, sub, typ, off, centers, normals, box):
    """Ring-centre distance and ring-plane angle of both contact edges of every focal-double record, by pair type."""
    dist = np.zeros((4, len(DIST_EDGES_NM)), np.int64)
    angle = np.zeros((4, len(ANGLE_EDGES_DEG) - 1), np.int64)
    sums = np.zeros((4, 3), np.float64)                    # edges, sum of distances (nm), sum of angles (degree)
    for ty in range(4):
        allowed = ((typ == ty) & off)[None]
        for mask, p in ((5, 0), (10, 1)):                  # both focal sites on partner site p
            f, i, j = np.nonzero((sub == mask) & allowed)
            for s in (0, 1):
                dv = centers[f, i, s] - centers[f, j, p]
                dv -= box[f] * np.round(dv / box[f])
                d = np.sqrt((dv * dv).sum(1))
                a = np.degrees(np.arccos(np.clip(np.abs((normals[f, i, s] * normals[f, j, p]).sum(1)), 0.0, 1.0)))
                need(np.isfinite(d).all() and np.isfinite(a).all(), 'geometry_not_finite')
                dist[ty] += np.bincount(np.minimum((d / 0.02).astype(np.int64), len(DIST_EDGES_NM) - 1), minlength=len(DIST_EDGES_NM))
                angle[ty] += np.bincount(np.minimum((a / 5.0).astype(np.int64), len(ANGLE_EDGES_DEG) - 2), minlength=len(ANGLE_EDGES_DEG) - 1)
                sums[ty] += (len(d), d.sum(), a.sum())
    return dist, angle, sums


def build(np, arm, t, L3, species, fixture=False, geometry=None):
    """All tables of one run. Returns (arrays, summary of integer checks)."""
    cfg = ARMS[arm]
    n = L3.shape[1]
    typ, off = type_matrix(np, species, n)
    pi = np.array(PI)
    counts = [int(((typ == ty) & off).sum()) for ty in range(4)]
    windows = {'fixture': dict(static=(t[0], t[-1]), pairs=(t[0], t[-1]))} if fixture else cfg['windows']
    out, checks = {}, {'symmetry_tables_checked': 0, 'totals_checked': 0}
    for win, w in windows.items():
        sel = window_indices(np, t, w['static'], 0)
        need(fixture or len(sel) == cfg['static_points'], 'static_points:' + win)
        sub = L3[sel]
        static = np.zeros((4, 16), np.int64)
        opp = np.zeros((4, len(OPP_FIELDS)), np.int64)
        for ty in range(4):
            m = (typ == ty) & off
            block = sub[:, m]
            static[ty] = np.bincount(block.ravel(), minlength=16)
            hit = block != 0
            opp[ty] = (counts[ty], hit.sum(), hit.any(0).sum(), hit.any(1).sum() if counts[ty] else 0, len(sel))
            need(static[ty].sum() == len(sel) * counts[ty], 'static_total:' + win)
            checks['totals_checked'] += 1
        need(np.array_equal(static[1], static[2][pi]) and np.array_equal(static[0], static[0][pi]) and np.array_equal(static[3], static[3][pi]),
             'static_role_symmetry:' + win)
        checks['symmetry_tables_checked'] += 1
        n1, n2, shared, union = site_counts(np, sub)
        out['static__' + win], out['opp__' + win] = static, opp
        out['I__' + win], out['U__' + win] = shared.astype(np.int16), union.astype(np.int16)
        if geometry is not None:
            centers, normals, box = geometry
            out['geomDist__' + win], out['geomAngle__' + win], out['geomSum__' + win] = dual_geometry(
                np, sub, typ, off, centers[sel], normals[sel], box[sel])
            need(np.array_equal(out['geomDist__' + win].sum(1), 2 * static[:, CLASSES['FOCAL2']].sum(1)), 'geometry_edge_count:' + win)
        for lag, step in cfg['lags'].items():
            if fixture and step >= len(t):
                continue
            io = window_indices(np, t, w['pairs'], step)
            need(fixture or len(io) == cfg['pair_counts'][lag], 'pair_count:%s:%s' % (win, lag))
            old, new = L3[io], L3[io + step]
            succ = np.zeros((4, 16, 16), np.int64)
            for ty in range(4):
                m = (typ == ty) & off
                succ[ty] = np.bincount((old[:, m].astype(np.int64) * 16 + new[:, m]).ravel(), minlength=256).reshape(16, 16)
                need(succ[ty].sum() == len(io) * counts[ty], 'successor_total')
                checks['totals_checked'] += 1
            ix = np.ix_(pi, pi)
            need(np.array_equal(succ[1], succ[2][ix]) and np.array_equal(succ[0], succ[0][ix]) and np.array_equal(succ[3], succ[3][ix]),
                 'successor_role_symmetry:%s:%s' % (win, lag))
            checks['symmetry_tables_checked'] += 1
            out['succ__%s__%s' % (win, lag)] = succ
    return out, checks


def load_inputs(np, arm, sites_path, peptides_path, fixture):
    cfg = ARMS[arm]
    with np.load(sites_path, allow_pickle=False) as z:
        files = set(z.files)
        keys, offsets, t = z['residue_keys'], z['residue_key_offsets'], np.asarray(z['time_ps'], float)
        n = int(z['n_peptides']) if 'n_peptides' in files else N
        species = [str(x) for x in z['species']] if 'species' in files else None
        sites6 = z['source_sites_six_fields'] if 'source_sites_six_fields' in files else None
        geometry = tuple(np.asarray(z[k], float) for k in ('ring_centers_nm', 'ring_normals', 'box_nm')) \
            if {'ring_centers_nm', 'ring_normals', 'box_nm'} <= files else None
    need(n == N, 'n_peptides')
    if not fixture:
        need(len(t) == cfg['frames'] and np.array_equal(t, cfg['first_ps'] + cfg['step_ps'] * np.arange(cfg['frames'])), 'time_grid')
    else:
        need(len(t) >= 1 and (len(t) == 1 or np.allclose(np.diff(t), cfg['step_ps'], rtol=0, atol=1e-9)), 'fixture_time_grid')
    L3 = pair_masks(np, keys, offsets, len(t), n)
    n1, n2, shared, union = site_counts(np, L3)
    rechecked = None
    if sites6 is not None:                       # AA: the per-peptide integers saved next to the keys (signed chain)
        need(sites6.shape[:2] == (len(t), n), 'sites_shape')
        for col, mine in enumerate((n1, n2, shared, union)):
            need(np.array_equal(mine, sites6[:, :, col].astype(np.int64)), 'rebuilt_site_integers_ne_reader:%d' % col)
        rechecked = 'n1, n2, I, U equal the reader per-peptide integers on every sampled frame'
    if peptides_path is not None:                # CG: PEPTIDE_FRAMES.npz
        with np.load(peptides_path, allow_pickle=False) as p:
            fields, values = [str(x) for x in p['fields']], p['values']
            need(np.array_equal(np.asarray(p['time_ps'], float), t) and [str(x) for x in p['species']] == species, 'peptide_file_ne_key_file')
        need(values.shape[:2] == (len(t), n), 'values_shape')
        for name, mine in (('n1', n1), ('n2', n2), ('I_site', shared), ('U', union)):
            need(np.array_equal(mine, values[:, :, fields.index(name)].astype(np.int64)), 'rebuilt_site_integers_ne_reader:' + name)
        rechecked = 'n1, n2, I_site, U equal PEPTIDE_FRAMES.npz on every frame'
    return t, L3, species, geometry, rechecked


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--arm', required=True, choices=sorted(ARMS))
    ap.add_argument('--run-id', required=True)
    ap.add_argument('--sites', type=Path, help='array file; for a new hetero run it is taken from --collected')
    ap.add_argument('--peptides', type=Path)
    ap.add_argument('--out', required=True, type=Path)
    ap.add_argument('--locks', type=Path)
    ap.add_argument('--collected', type=Path, help='one sub-folder per planned run of the arm (see the module text)')
    ap.add_argument('--pseudo-species', type=Path, help='JSON list of 32 labels; signed pure-system files only')
    ap.add_argument('--fixture', action='store_true', help='the engineering fixture: one window over all frames')
    a = ap.parse_args(argv)
    receipt = None
    if a.collected is not None:                               # a new hetero run is read from the collected layout, nowhere else
        base = a.collected / a.run_id
        a.sites, receipt = base / 'SCIENCE' / ARRAY_NAMES[a.arm], base / 'READ_TECHNICAL.json'
        a.peptides = base / 'SCIENCE' / 'PEPTIDE_FRAMES.npz' if a.arm == 'CG' else None
    try:
        seen = gate(a.run_id, a.sites, a.peptides, receipt, a.locks, a.collected, a.fixture, bool(a.pseudo_species))   # before numpy, before any array
        ident = parse_run_id(a.run_id)
        new = seen['kind'] in NEW_KINDS.values()
        req(not new or seen['kind'] == NEW_KINDS[a.arm] == ident['kind'], 'arm does not match the run')
        req(seen['kind'] != 'signed_pure_AA' or (a.arm == 'AA' and ident['kind'] == 'pure_aa'), 'a signed pure-system file is read in the AA arm under its own run id')
        req(a.arm != 'CG' or a.peptides is not None, 'the CG arm needs PEPTIDE_FRAMES.npz for the integer recheck')
    except Refused as r:
        print(json.dumps({'status': 'REFUSED', 'reason': str(r)}))
        return r.code
    import numpy as np
    t, L3, species, geometry, rechecked = load_inputs(np, a.arm, a.sites, a.peptides, a.fixture)
    labels = 'reader species array'
    if a.pseudo_species:
        species, labels = json.loads(a.pseudo_species.read_text()), 'pseudo labels from ' + a.pseudo_species.name
    elif species is None:
        need(ident.get('sequence') in SEQ_CODE, 'species_unknown')
        species, labels = [ident['sequence']] * N, 'pure system: sequence from the run id'
    if new:
        row = plan()[0][a.run_id]
        with np.load(a.sites, allow_pickle=False) as z:
            need('run_id' not in z.files or str(z['run_id']) == a.run_id, 'run_id_inside_the_array_ne_run_id')
        need(species == row['species'], 'species_ne_run_list')
        need(ident['composition'] == row['composition'] == 'X%02dY%02d' % (row['n_WFD'], row['n_WDF']) and ident['batch'] == row['batch']
             and ident['packing'] == 'p%d' % row['packing_replica'], 'run_id_fields_ne_run_list')
        need(a.arm != 'AA' or ident['configuration'] == row['configuration'].replace('-', '_'), 'configuration_ne_run_list')
    arrays, checks = build(np, a.arm, t, L3, species, a.fixture, geometry)
    a.out.mkdir(parents=True, exist_ok=False)
    program = sha(__file__)
    arrays['species'] = np.asarray(species)
    # identity travels inside the table file: the readout takes it from here, not from the sidecar
    arrays.update(run_id=np.asarray(a.run_id), arm=np.asarray(a.arm), kind=np.asarray(seen['kind']), sites_sha256=np.asarray(seen['sites_sha256']),
                  species_source=np.asarray(labels), program_sha256=np.asarray(program))
    with (a.out / 'TABLES.npz').open('xb') as fh:
        np.savez_compressed(fh, **arrays)
    meta = {'schema': SCHEMA, 'UTC': utc(), 'run_id': a.run_id, 'arm': a.arm, 'identity': ident, 'fixture': a.fixture, 'species_source': labels,
            'n_WFD': sum(s == 'WFD' for s in species), 'n_WDF': sum(s == 'WDF' for s in species),
            'windows': list(ARMS[a.arm]['windows']) if not a.fixture else ['fixture'], 'lags': ARMS[a.arm]['lags'], 'n_t': ARMS[a.arm]['n_t'],
            'frames': int(len(t)), 'types': TYPES, 'classes': CLASSES, 'opp_fields': OPP_FIELDS,
            'geometry': None if geometry is None else {'records': 'focal-double (masks 5 and 10), both contact edges', 'distance_edges_nm': DIST_EDGES_NM,
                                                        'last_distance_bin': 'overflow', 'angle_edges_degree': ANGLE_EDGES_DEG,
                                                        'sum_fields': ['edges', 'sum_distance_nm', 'sum_angle_degree']},
            'integer_checks': {**checks, 'reader_integers': rechecked},
            'inputs_sha256': {'sites': seen['sites_sha256'], **({'peptides': sha(a.peptides)} if a.peptides else {}),
                              **({'pseudo_species': sha(a.pseudo_species)} if a.pseudo_species else {})},
            'program_sha256': program, 'gate': seen, 'tables_sha256': sha(a.out / 'TABLES.npz'),
            'contents': 'counts only; no proportion',
            'note': 'this sidecar is provenance; the readout takes identity from TABLES.npz and every rule from the registered program'}
    with (a.out / 'TABLES.json').open('x') as fh:
        json.dump(meta, fh, ensure_ascii=False, indent=1, allow_nan=False)
        fh.write('\n')
    print(json.dumps({'status': 'TABLES_WRITTEN', 'run_id': a.run_id, 'kind': seen['kind'], 'frames': int(len(t)), 'reader_integers': rechecked is not None}))
    return 0


if __name__ == '__main__':
    sys.exit(main())
