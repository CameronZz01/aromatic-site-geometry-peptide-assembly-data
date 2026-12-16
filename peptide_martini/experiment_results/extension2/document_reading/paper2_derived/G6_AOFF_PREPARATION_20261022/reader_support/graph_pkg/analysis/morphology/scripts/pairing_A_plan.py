#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Step ⑦A plan structure (2026-07-25) — pure functions (no mda), producing an auditable 12-run manifest / 4828-row frame table / 220-guard schedule / plan_id.

★Contract source: follow_up.md §7.1–§7.4 [frozen]. This module makes the code obey the frozen contract; never the reverse, changing the document to accommodate the code.
  The §7.2 guard key selection algorithm (policy/salt/phase/canonical_json/digest, lexicographic minimum) is implemented here verbatim.

Main layer 12 runs = {the sequences to which [all and only] the 600ns (30001-frame) s1 runs in rev5 belong} × 3 replicates; s1 additionally contributes the 300–600ns extension.
Frame grid: main 0.5…299.5ns midpoints (300/run) + ext 300.5…599.5 (300/4 s1) + QC t=0/300/[600]. In total 4800 analysis + 28 QC = 4828 rows.

fail-hard admission: resolve_twelve_runs rejects passed=False / n_ok≠114 / duplicate run / wrong frame count / support-domain failure;
              validate_A_frame_table locks 4828/unique keys/grid/overlap identity; freeze_A_plan freezes plan_id.
★replicate wording (conservative, see the user's ruling): the 12 gro files only prove [that the input files differ in byte identity], not automatically that the coordinate configurations differ
  (rev5's seed is parsed from the path, not read from the meta seed field). Proper wording = "3 replicate trajectories, input GRO files differ in byte identity, labelled s1–s3".
"""
import os
import re
import sys
import json
import hashlib
from collections import Counter

# ───────────────────────── constants (some are the §7.2 frozen contract, must not change) ─────────────────────────
DT_PS = 20.0                                   # measured dt (rev5: measured_median)
BLOCK_NS = 50.0
MAIN_MAX_NS = 300
EXT_MAX_NS = 600
GRID_EPS = 1e-6
LONG_FRAMES = 30001                            # 600ns
SHORT_FRAMES = 15001                           # 300ns

# §7.2 frozen: guard key selection policy/salt (fixed before implementation, enters plan_id)
GUARD_POLICY = 'pair07A-guard-v1'
GUARD_SALT = 'pair07A_guard_v1_20260725'

PLAN_SCHEMA = 'pair07A-plan-v1'

# ⑦.0 used integer-ns frames on these three runs; ⑦A's same-valued QC endpoints are marked overlap_070 (preregistered, not blind)
_070_SENTINELS = {'runs_panel38/cg_FYI_martini21_path_s2': (0, 300),
                  'runs_panel38/cg_IYF_martini21_path_s3': (0, 300),
                  'runs_panel38/cg_KYY_martini21_path_s1': (0, 300, 600)}

_RUN_RE = re.compile(r'runs_panel38/cg_([A-Za-z0-9]+)_martini\d+_path_s(\d+)$')


# ───────────────────────── small utilities ─────────────────────────
def _seq_seed(run):
    m = _RUN_RE.match(run)
    return (m.group(1), int(m.group(2))) if m else (None, None)


def _fi(t_ns, dt_ps=DT_PS):
    """time_ns → integer XTC frame index (0-based, dt=20ps)."""
    return int(round(t_ns * 1000.0 / dt_ps))


def frame_key(ft):
    return f"{ft['run']}#{ft['frame_idx']}"


def _canon_json(obj):
    """§7.2: UTF-8, key names in ascending order, separators (',',':'), NaN forbidden."""
    return json.dumps(obj, sort_keys=True, separators=(',', ':'),
                      ensure_ascii=False, allow_nan=False).encode('utf-8')


def _sha256_file(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


_HEX64 = re.compile(r'^[0-9a-f]{64}$')


def _is_hex64(s):
    return isinstance(s, str) and _HEX64.match(s) is not None


def _canon_row(f):
    """Frame row [canonical identity] (strict integer frame_idx / integer ps); rejects float/bool frame_idx (prevents a 25 vs 25.0 bypass)."""
    fi = f['frame_idx']
    if isinstance(fi, bool) or not isinstance(fi, int):
        raise ValueError(f"frame_idx must be strictly int (float/bool rejected): {fi!r} @ {f.get('run')}")
    tp = f['time_ns'] * 1000.0
    tpi = int(round(tp))
    if abs(tp - tpi) > 1e-3:
        raise ValueError(f"time_ns is not an integer ps: {f['time_ns']}")
    return (f['run'], fi, tpi, f['layer'], bool(f['is_qc']),
            bool(f['overlap_070']), f['seq'], f['replicate'])


def _ordinal(t_ns):
    """§7.2: phase is defined by the ordinal in this run's 1ns main-analysis sequence (0-based), not by a floating-point modulo of absolute time."""
    o = t_ns - 0.5
    oi = int(round(o))
    if abs(o - oi) > GRID_EPS:
        raise ValueError(f'analysis frame time_ns={t_ns} not on the .5ns grid, ordinal cannot be defined')
    return oi


def block_start_ns(t_ns):
    """Integer block start (0,50,100,…)."""
    return int(t_ns // BLOCK_NS) * int(BLOCK_NS)


# ───────────────────────── ① result-independent selection rule (fail-hard) ─────────────────────────
def resolve_twelve_runs(rev5_report_path):
    """★Result-independent rule: [all and only] the 600ns (30001-frame) s1 runs in rev5 → their sequences → all 3 replicates. Resolves uniquely to 12.
    fail-hard: rejects passed=False / count≠114 / duplicate run / wrong frame count / support-domain failure (self-proven by the production generator; top-level flags not trusted)."""
    with open(rev5_report_path) as f:
        d = json.load(f)

    # —— top-level report completeness (no fail-open) ——
    if d.get('passed') is not True:
        raise ValueError(f"rev5 report passed is not True: {d.get('passed')}")
    n_exp, n_found, n_ok = d.get('n_expected'), d.get('n_found'), d.get('n_ok')
    if not (n_exp == n_found == n_ok == 114):
        raise ValueError(f'rev5 counts are not all 114: expected={n_exp} found={n_found} ok={n_ok}')
    for flag in ('all_contour_conditions', 'all_dmol_lt_chem', 'all_orthorhombic', 'all_unique_image_ok'):
        if d.get(flag) is not True:
            raise ValueError(f'rev5 top-level support-domain flag {flag} is not True')
    rows = d['rows']
    if len(rows) != 114:
        raise ValueError(f'rev5 row count is not 114: {len(rows)}')
    run_names = [r.get('run') for r in rows]
    if len(set(run_names)) != len(run_names):
        dup = [k for k, v in Counter(run_names).items() if v > 1]
        raise ValueError(f'rev5 has duplicate runs: {dup[:5]}')
    if any('error' in r for r in rows):
        raise ValueError('rev5 has error rows')
    by_run = {r['run']: r for r in rows}

    # —— selection rule expansion (triggered only by 600ns s1, independent of any scientific result) ——
    long_seqs = sorted({_seq_seed(r['run'])[0] for r in rows
                        if r.get('n_raw_frames') == LONG_FRAMES and _seq_seed(r['run'])[1] == 1})
    twelve = []
    for seq in long_seqs:
        for sd in (1, 2, 3):
            run = f'runs_panel38/cg_{seq}_martini21_path_s{sd}'
            if run not in by_run:
                raise ValueError(f'selection rule expansion is missing run: {run}')
            r = by_run[run]
            _assert_row_supported(run, r, sd, seq)
            twelve.append(dict(
                run=run, seq=seq, replicate=f's{sd}', is_long=(sd == 1),
                n_frames=r['n_raw_frames'],
                gro_sha=r['small_file_hashes']['gro'],
                ndx_sha=r['small_file_hashes']['ndx'],
                meta_sha=r['small_file_hashes']['meta'],
                segment_digest=r['segment']['digest'],
                segment_size=r['segment']['size_bytes'],
                dt_ps=r['dt_ps']))
    if len(twelve) != 12:
        raise ValueError(f'rule should resolve 12 runs, actual {len(twelve)}')
    if len({t['gro_sha'] for t in twelve}) != 12:            # the 12 input GROs differ pairwise in byte identity (not "configuration", see module docstring)
        raise ValueError('12 gro byte identities not all distinct (replicate input files duplicated)')
    return twelve


def _assert_row_supported(run, r, sd, seq):
    """Single-row fail-hard: correct frame count + all support-domain checks pass + fields self-consistent."""
    seq_p, sd_p = _seq_seed(run)
    if r.get('seq') != seq_p or r.get('seed') != f's{sd_p}':
        raise ValueError(f'{run}: report seq/seed fields do not match the path parsing ({r.get("seq")}/{r.get("seed")})')
    nf = r.get('n_raw_frames')
    want = LONG_FRAMES if sd == 1 else SHORT_FRAMES
    if nf != want:
        raise ValueError(f'{run}: s{sd} frame count should be {want}, actual {nf}')
    if not (r.get('n_canonical_frames') == r.get('n_frames_valid') == nf):
        raise ValueError(f'{run}: frame count fields inconsistent raw/canon/valid')
    if r.get('n_frames_NA_technical', 1) != 0 or r.get('first_na_frame') is not None:
        raise ValueError(f'{run}: NA frames present (support-domain failure)')
    for flag in ('Dmol_lt_chem_bound', 'unique_image_ok', 'orthorhombic_all_frames'):
        if r.get(flag) is not True:
            raise ValueError(f'{run}: support domain {flag} is not True')
    cs = r.get('contour_support', {})
    if cs.get('cond1_intramolecular') is not True or cs.get('cond2_multiimage') is not True:
        raise ValueError(f'{run}: contour support-domain condition failed')
    # —— 5.0 hardening: dt / dedup / segment / full 64-hex identity fail-hard (any None/invalid rejected) ——
    dt = r.get('dt_ps')
    if not isinstance(dt, (int, float)) or isinstance(dt, bool) or abs(dt - DT_PS) > 1e-6:
        raise ValueError(f'{run}: dt_ps should be {DT_PS}, actual {dt!r}')
    if r.get('n_deduplicated', 1) != 0 or r.get('n_segments') != 1:
        raise ValueError(f'{run}: n_deduplicated/n_segments should be 0/1, '
                         f'actual {r.get("n_deduplicated")!r}/{r.get("n_segments")!r}')
    sfh = r.get('small_file_hashes', {})
    for key in ('gro', 'ndx', 'meta'):
        if not _is_hex64(sfh.get(key)):
            raise ValueError(f'{run}: small_file_hashes[{key}] is not 64-hex: {sfh.get(key)!r}')
    seg = r.get('segment', {})
    if not _is_hex64(seg.get('digest')):
        raise ValueError(f'{run}: segment.digest is not 64-hex: {seg.get("digest")!r}')
    if not (isinstance(seg.get('size_bytes'), int) and not isinstance(seg.get('size_bytes'), bool)
            and seg['size_bytes'] > 0):
        raise ValueError(f'{run}: segment.size_bytes should be a positive integer, actual {seg.get("size_bytes")!r}')
    if not (isinstance(seg.get('segment_relpath'), str) and seg['segment_relpath']):
        raise ValueError(f'{run}: segment.segment_relpath missing')
    if seg.get('integrity_level') is None:
        raise ValueError(f'{run}: segment.integrity_level missing')


# ───────────────────────── ② 4828-row frame table + validator ─────────────────────────
def generate_A_frame_table(twelve, dt_ps=DT_PS):
    """4828-row frame table: main 0.5…299.5 (midpoints) + ext 300.5…599.5 (s1 only) + QC t=0/300/[600]. Marks overlap_070 (7 frames)."""
    main_pts = [i + 0.5 for i in range(MAIN_MAX_NS)]                           # 0.5..299.5 (300)
    ext_pts = [MAIN_MAX_NS + i + 0.5 for i in range(EXT_MAX_NS - MAIN_MAX_NS)]  # 300.5..599.5 (300)
    tbl = []

    def add(r, t, layer, is_qc):
        ov = (r['run'] in _070_SENTINELS and float(t).is_integer()
              and int(t) in _070_SENTINELS[r['run']] and is_qc)
        tbl.append(dict(run=r['run'], seq=r['seq'], replicate=r['replicate'], time_ns=float(t),
                        frame_idx=_fi(t, dt_ps), layer=layer, is_qc=is_qc, overlap_070=bool(ov)))
    for r in twelve:
        for t in main_pts:
            add(r, t, 'main', False)
        if r['is_long']:
            for t in ext_pts:
                add(r, t, 'extension', False)
        for t in ([0, 300, 600] if r['is_long'] else [0, 300]):
            add(r, float(t), 'qc', True)
    return tbl


def validate_A_frame_table(tbl, twelve):
    """★5.0 hardening: item-by-item equality with the [canonical 4828 records] (locks exact layer/QC endpoints/7 overlap/seq/replicate/metadata).
    strict integer frame_idx (rejects 25 vs 25.0 bypassing deduplication); frame indices within the trajectory range. Any mismatch raises."""
    by_run = {t['run']: t for t in twelve}
    if len(tbl) != 4828:
        raise ValueError(f'frame table should have 4828 rows, actual {len(tbl)}')
    # —— structural pre-check (clear errors) ——
    lay = Counter(f['layer'] for f in tbl)
    if not (lay['main'] == 3600 and lay['extension'] == 1200 and lay['qc'] == 28):
        raise ValueError(f'layer counts wrong: {dict(lay)}')
    if sum(1 for f in tbl if not f['is_qc']) != 4800:
        raise ValueError('analysis frames are not 4800')
    per = Counter(f['run'] for f in tbl)
    for run, t in by_run.items():
        exp = 603 if t['is_long'] else 302
        if per[run] != exp:
            raise ValueError(f'{run}: should have {exp} rows, actual {per[run]}')
    # —— frame index range + strict integers (range depends on int) ——
    for f in tbl:
        if f['run'] not in by_run:
            raise ValueError(f"{f['run']}: run not in the 12-run manifest")
        fi = f['frame_idx']
        if isinstance(fi, bool) or not isinstance(fi, int):
            raise ValueError(f"{f['run']}: frame_idx must be strictly int, actual {fi!r}")
        n = by_run[f['run']]['n_frames']
        if not (0 <= fi <= n - 1):
            raise ValueError(f"{f['run']}#{fi}: frame_idx out of range (n_frames={n})")
    # —— ★core backstop: item-by-item equality with the canonical 4828 multiset (subsumes layer/overlap/QC endpoints/seq/replicate/dedup) ——
    canon_rows = sorted(_canon_row(f) for f in generate_A_frame_table(twelve))
    input_rows = sorted(_canon_row(f) for f in tbl)
    if len(set(input_rows)) != len(input_rows):
        dup = [r for r, c in Counter(input_rows).items() if c > 1]
        raise ValueError(f'frame table has duplicate canonical rows (e.g. frame_idx 25 vs 25.0): {dup[:2]}')
    if input_rows != canon_rows:
        cs, ins = set(canon_rows), set(input_rows)
        raise ValueError(f'frame table does not match the canonical 4828: extra {len(ins - cs)} missing {len(cs - ins)}; '
                         f'example extra {list(ins - cs)[:1]} example missing {list(cs - ins)[:1]}')
    return True


# ───────────────────────── ③ §7.2 guard key selection (verbatim contract) ─────────────────────────
def guard_digest(run_id, block_start, phase, frame_idx,
                 policy=GUARD_POLICY, salt=GUARD_SALT):
    """§7.2: SHA256(UTF8(canonical_json({policy,salt,run_id,block_start_ns,phase,frame_idx})))."""
    payload = {'policy': policy, 'salt': salt, 'run_id': run_id,
               'block_start_ns': int(block_start), 'phase': int(phase),
               'frame_idx': int(frame_idx)}
    return hashlib.sha256(_canon_json(payload)).hexdigest()


def _guard_schedule(tbl, policy, salt):
    """§7.2 implementation: for each (run,block,phase) select the candidate with the lexicographically smallest full 64-hex digest (ties: smaller frame_idx); +28 QC.
    Result-independent (the digest inputs are only run/block/phase/frame_idx, no scientific result of any kind). Returns the set of frame_keys of the scheduled guards."""
    qc_keys = {frame_key(f) for f in tbl if f['is_qc']}
    groups = {}                                                 # (run, block_start, phase) → [(digest, frame_idx, key)]
    for ft in tbl:
        if ft['is_qc']:
            continue
        phase = _ordinal(ft['time_ns']) % 2
        blk = block_start_ns(ft['time_ns'])
        dg = guard_digest(ft['run'], blk, phase, ft['frame_idx'], policy, salt)
        groups.setdefault((ft['run'], blk, phase), []).append((dg, ft['frame_idx'], frame_key(ft)))
    analysis_keys = set()
    for cands in groups.values():
        cands.sort(key=lambda x: (x[0], x[1]))                  # lexicographically smallest digest; ties take the smaller frame_idx
        analysis_keys.add(cands[0][2])
    # —— contract hard assertion: each (run,block) covers two complementary ordinal phases; exactly 96×2=192 analysis; 220 total ——
    blocks = {}
    for (run, blk, phase) in groups:
        blocks.setdefault((run, blk), set()).add(phase)
    bad = [k for k, v in blocks.items() if v != {0, 1}]
    if bad:
        raise ValueError(f'{len(bad)} blocks do not cover two complementary ordinal phases, e.g. {bad[:3]}')
    if len(analysis_keys) != 192:
        raise ValueError(f'analysis guard should be 192, actual {len(analysis_keys)}')
    sched = qc_keys | analysis_keys
    if len(sched) != 220:
        raise ValueError(f'guard should be 220 (192 analysis + 28 QC), actual {len(sched)}')
    return sched


def guard_schedule(tbl):
    """★Frozen entry point: uses the §7.2 fixed policy/salt. Triggering sampling on scientific results such as L1/rank/winding flips/charge is strictly forbidden."""
    return _guard_schedule(tbl, GUARD_POLICY, GUARD_SALT)


def guard_keys_digest(sched):
    """Golden digest of the 220 keys after sorting — locks the exact algorithm output (changes if any of phase/selection/salt drifts)."""
    return hashlib.sha256(_canon_json(sorted(sched))).hexdigest()


# ───────────────────────── ④ plan_id freeze (input identity/source/environment/frame table/guard keys) ─────────────────────────
# complete source closure (all modules of the computation chain); freeze rejects any None (missing means invalid)
_SRC_FILES = ('pairing_A_plan.py', 'morphology_pairing.py',
              'morphology_engine_v21.py', 'morphology_engine_v2.py',
              'morphology_verifier.py', 'box_dmol_audit.py',
              'pairing_driver.py', 'gauge_scan.py',
              'pairing_asset.py', 'pairing_registry.py')
# orchestrator/reducer: the production freeze requires them to exist (not yet written → production correctly raises, forced HOLD)
_ORCH_SRC = ('pairing_orchestrator.py', 'pairing_reducer.py')


def source_shas(files=_SRC_FILES, require=True):
    """Source closure SHA; with require=True any missing entry (None) → raise (no plan is produced with missing source)."""
    here = os.path.dirname(os.path.abspath(__file__))
    out = {}
    for fn in files:
        p = os.path.join(here, fn)
        sha = _sha256_file(p) if os.path.exists(p) else None
        if require and sha is None:
            raise ValueError(f'source closure missing (SHA=None): {fn}')
        out[fn] = sha
    return out


def _env_versions():
    """python + production computation/asset dependency versions (best-effort, heavy libraries not imported)."""
    import importlib.metadata as im
    out = {'python': sys.version.split()[0]}
    for pkg in ('numpy', 'scipy', 'MDAnalysis', 'pyarrow'):
        try:
            out[pkg] = im.version(pkg)
        except Exception:
            out[pkg] = None
    return out


def _registry_identity(registry_manifest_path, rev5_report_path, twelve):
    """Validate and bind the authoritative Martini type registry; a production plan does not accept guessed types or a free-floating manifest."""
    if not registry_manifest_path:
        raise ValueError('production freeze must provide registry_manifest_path')
    path = os.path.abspath(os.fspath(registry_manifest_path))
    try:
        import pairing_registry as registry
        registry.verify_panel_manifest(path)
    except Exception as exc:
        raise ValueError(f'authoritative registry validation failed: {exc}') from exc
    with open(path, encoding='utf-8') as f:
        doc = json.load(f)
    if (doc.get('schema') != 'pair07A-type-registry-v1'
            or doc.get('passed') is not True
            or doc.get('n_runs') != 12
            or not _is_hex64(doc.get('registry_digest'))):
        raise ValueError('registry manifest header/digest is not the production contract')
    rows = doc.get('rows')
    if not isinstance(rows, list) or len(rows) != 12:
        raise ValueError('registry manifest is not exactly 12 rows')
    expected_runs = {row['run'] for row in twelve}
    actual_runs = {row.get('run') for row in rows if isinstance(row, dict)}
    if actual_runs != expected_runs:
        raise ValueError('registry run set inconsistent with the frozen twelve')
    for row in rows:
        if (not _is_hex64(row.get('run_registry_digest'))
                or not _is_hex64(row.get('registry_asset_sha256'))
                or not isinstance(row.get('registry_asset_path'), str)
                or not row['registry_asset_path']):
            raise ValueError(f"registry row identity incomplete: {row.get('run')}")
    rev5_sha = _sha256_file(rev5_report_path)
    if doc.get('source_manifest_sha256') != rev5_sha:
        raise ValueError('registry selection source is not this rev5 report')
    return {
        'registry_schema': doc['schema'],
        'registry_digest': doc['registry_digest'],
        'registry_manifest_sha256': _sha256_file(path),
        'registry_n_runs': 12,
    }


def frame_table_digest(tbl):
    """Compact frame-table digest (matches the independently verified golden; definition unchanged)."""
    rows = [[f['run'], f['frame_idx'], round(f['time_ns'], 6), f['layer'], f['is_qc']]
            for f in sorted(tbl, key=lambda f: (f['run'], f['frame_idx']))]
    return hashlib.sha256(_canon_json(rows)).hexdigest()


def frame_table_asset(tbl):
    """Complete 4828-row execution asset (canonical identity, including layer/overlap/seq/replicate; strict integers)."""
    return [list(r) for r in sorted(_canon_row(f) for f in tbl)]


def frame_table_asset_sha(tbl):
    return hashlib.sha256(_canon_json(frame_table_asset(tbl))).hexdigest()


def freeze_A_plan(rev5_report_path, stage='pre-production',
                  registry_manifest_path=None):
    """★Freeze the ⑦A plan: resolve 12 → validate 4828 → guard → bind rev5 input identity/complete source closure/environment/complete frame-table asset → plan_id.
    stage='pre-production' (default): validate the existing source closure (reject None) + best-effort env + persist the complete frame-table asset.
    stage='production': additionally requires the authoritative registry and orchestrator/reducer to exist +
    a complete numpy/scipy/mda/pyarrow environment (raise if not ready, forced HOLD).
    Pure function (does not open XTC): input identity inherited from rev5's segment digest / small_file_hashes; per-frame ts.time checked by the driver at run time."""
    if stage not in ('pre-production', 'production'):
        raise ValueError("stage should be pre-production|production")
    twelve = resolve_twelve_runs(rev5_report_path)
    tbl = generate_A_frame_table(twelve)
    validate_A_frame_table(tbl, twelve)
    sched = guard_schedule(tbl)

    src = dict(source_shas(_SRC_FILES, require=True))
    env = _env_versions()
    registry_identity = None
    if stage == 'production':
        src.update(source_shas(_ORCH_SRC, require=True))       # orchestrator/reducer not written → raise (HOLD)
        registry_identity = _registry_identity(
            registry_manifest_path, rev5_report_path, twelve)
        missing = [
            p for p in ('numpy', 'scipy', 'MDAnalysis', 'pyarrow')
            if env.get(p) is None]
        if missing:
            raise ValueError(f'production freeze requires a complete environment, missing {missing}')
    elif registry_manifest_path is not None:
        raise ValueError('registry_manifest_path is only allowed for the production freeze')

    body = {
        'schema': PLAN_SCHEMA,
        'stage': stage,
        'guard_policy': GUARD_POLICY,
        'guard_salt': GUARD_SALT,
        'dt_ps': DT_PS,
        'block_ns': BLOCK_NS,
        'n_frames_total': len(tbl),
        'n_analysis': sum(1 for f in tbl if not f['is_qc']),
        'n_qc': sum(1 for f in tbl if f['is_qc']),
        'twelve': [dict(sorted(t.items())) for t in twelve],
        'frame_table_digest': frame_table_digest(tbl),          # golden compact (independently verified)
        'frame_table_asset_sha': frame_table_asset_sha(tbl),    # binds the complete 4828 execution asset
        'guard_keys': sorted(sched),                            # complete 220-key table enters plan_id (§7.2)
        'guard_keys_digest': guard_keys_digest(sched),
        'rev5_report_sha': _sha256_file(rev5_report_path),
        'source_shas': src,
        'env': env,
    }
    if registry_identity is not None:
        body.update(registry_identity)
    plan_id = hashlib.sha256(_canon_json(body)).hexdigest()
    plan = dict(body)
    plan['plan_id'] = plan_id
    plan['frame_table'] = frame_table_asset(tbl)                # persists the complete execution asset (bound by asset_sha)
    return plan


def verify_plan_asset(plan):
    """Source-free consumer: verify that the complete frame-table asset in the plan matches its bound SHA."""
    got = hashlib.sha256(_canon_json(plan['frame_table'])).hexdigest()
    if got != plan['frame_table_asset_sha']:
        raise ValueError('frame_table asset SHA mismatch')
    if len(plan['frame_table']) != 4828:
        raise ValueError('frame_table asset is not 4828 rows')
    return True


# ───────────────────────── CLI: freeze and write to disk ─────────────────────────
if __name__ == '__main__':
    import argparse
    ap = argparse.ArgumentParser()
    ap.add_argument('rev5_report')
    ap.add_argument('-o', '--out', default=None)
    ap.add_argument('--stage', choices=('pre-production', 'production'),
                    default='pre-production')
    ap.add_argument('--registry-manifest', default=None)
    a = ap.parse_args()
    plan = freeze_A_plan(
        a.rev5_report, a.stage,
        registry_manifest_path=a.registry_manifest)
    js = json.dumps(plan, ensure_ascii=False, indent=2, sort_keys=True)
    if a.out:
        with open(a.out, 'w') as f:
            f.write(js)
        print(f'plan_id={plan["plan_id"]}  guard_keys_digest={plan["guard_keys_digest"]}  → {a.out}')
    else:
        print(js)
