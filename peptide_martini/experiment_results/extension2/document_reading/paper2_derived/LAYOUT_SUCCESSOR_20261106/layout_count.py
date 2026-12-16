#!/usr/bin/env python3
"""Layout analysis counts (definitions in READING_NOTE_v2.md, fixed before computation). CG and AA share the layout definitions and counting code.

Per run × window × lag: T05[old layout 16, d bin 42, O bin 6, new layout 16] (primary grid) and T10[old layout 16, d bin 22, new layout 16] (sensitivity grid).
Old layout code = T1P1·1 + T1P2·2 + T2P1·4 + T2P2·8. O bin = min(4, ⌊5I/U⌋), U=0 is bin 5 (occurs only at starts without contact).
Stops at any regression mismatch; COUNTS.npz is written only after passing: the folded 4×4 per time pair equals the signed-off state_transitions; I, U restored from the layouts equal the saved values;
P_shared equals the signed-off p(shared→shared); the sum of the nine entry proportions equals the signed-off p(single-site→shared).
Reads only signed-off small files; does not read trajectories or run MD. Usage: python3 -B -I layout_count.py (output written exclusively)
"""
import csv
import hashlib
import importlib.util
import json
import multiprocessing as mp
import pathlib
import sys

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
B = HERE.parent
U = B / 'THREE_NODE_NEXT_STAGE_20261025/G4_N200_FOURCELL/BJ4_EXECUTION_20261028/UNIFORM_RESET25_20261103'
A = B / 'PARATERA_CLUSTER_20261023/G4_AA24_CONT600_20261102'
BIN_PATH = B / 'BJ5_ORIGINAL_AAF4_20261029/SOURCE/source_tree/MONO_AA_CG/mono_bin_contract.py'
PIN = dict(NOTE='c64e54d18377734691d2fd6044cdb72fe4203c258b103bfcd12d743fa381b8bb',
           ID_ROOT='1a39fa0c7b82e716342cf5c8a2aee172b7adc5facb277e9120e386ab27f3bf27',
           ID_RESULTS='ab926383821de08872b35aac302658af726b8375d810439826d2486841a7b6a1',
           CG_OPP_ROOT='8179422c53c40bfddae13c4b10b717b109fc2e6aef526571921200e342787d8a',
           ROOT22='e90640823ef6409184a921ed8f43095b52c97bba618eb67ea11b5618064d8929',
           ROOT2='97641973b708ae2fe333fc4632fedaa2411d1dc84045877774e47a0052f3e3ec',
           COMMON='858d6c26de241e898868688c274ef660b0c488858e595005549c657f4624c243',
           BIN='3498379738871f0ffa443ae3f87f2f63a919a2ea14607172688e6af897ce978f')
F13 = ['d', 'phi_a', 'phi_b', 'theta_BBB', 'n1', 'n2', 'I_site', 'U', 'A', 'O', 'n1_only', 'n2_only', 'random_E_Jaccard']
LAGS = {'tau1000ps': 1000, 'tau10000ps': 10000}
ND05, ND10, NO = 42, 22, 6
STATE = np.zeros(16, np.int64)
for v in range(16):
    r1, r2 = v & 3, v >> 2
    STATE[v] = 0 if not r1 and not r2 else 1 if not r2 else 3 if not r1 else 2
SHARED = [v for v in range(16) if STATE[v] == 2]
SINGLE = [v for v in range(16) if STATE[v] in (1, 3)]


def sha(p):
    with open(p, 'rb') as fh:
        return hashlib.file_digest(fh, 'sha256').hexdigest()


class Checks:
    n = 0


def need(ok, why):
    Checks.n += 1
    if not bool(ok):
        raise AssertionError(why)


def read(p):
    return json.loads(pathlib.Path(p).read_text())


def load_bins():
    s = importlib.util.spec_from_file_location('mono_bin_contract_pinned', BIN_PATH)
    m = importlib.util.module_from_spec(s)
    sys.modules['mono_bin_contract_pinned'] = m
    s.loader.exec_module(m)
    return m


def tally(rid, L, D05, D10, OB, to_all, tn_all, tr_all, idx_old, step, windows, npairs, lag, expected):
    """L, D05, D10, OB have the same shape (frame, record); returns T05, T10 of the two windows at this lag."""
    out = {}
    for win, (lo, hi) in windows.items():
        sel = (to_all >= lo) & (tn_all <= hi)
        P = int(sel.sum())
        need(P == npairs, f'time_pairs:{rid}:{win}:{lag}')
        io = idx_old[sel]
        old, new = L[io].astype(np.int64), L[io + step].astype(np.int64)
        d05, d10, ob = D05[io].astype(np.int64), D10[io].astype(np.int64), OB[io].astype(np.int64)
        so, sn = STATE[old], STATE[new]
        pid = np.arange(P)[:, None]
        tr = np.bincount((pid * 16 + so * 4 + sn).ravel(), minlength=P * 16).reshape(P, 4, 4)
        need(np.array_equal(tr, tr_all[sel].astype(np.int64)), f'state_transitions:{rid}:{win}:{lag}')
        T05 = np.bincount((old * (ND05 * NO * 16) + d05 * (NO * 16) + ob * 16 + new).ravel(), minlength=16 * ND05 * NO * 16).reshape(16, ND05, NO, 16)
        T10 = np.bincount((old * (ND10 * 16) + d10 * 16 + new).ravel(), minlength=16 * ND10 * 16).reshape(16, ND10, 16)
        need(T05.sum() == old.size == T10.sum(), f'record_total:{rid}')
        need(T05[:, :, 5, :][SHARED + SINGLE].sum() == 0, f'undefined_O_only_without_contact:{rid}')
        O2 = T05.sum((1, 2))
        M_C, keep = O2[SHARED].sum(), O2[SHARED][:, SHARED].sum()
        M_L, enter = O2[SINGLE].sum(), O2[SINGLE][:, SHARED].sum()
        ek, en = expected[(win, lag, 'shared->shared')], expected[(win, lag, 'single->shared')]
        need((M_C == 0 and ek is None) or abs(keep / M_C - ek) <= 1e-12, f'keep_equals_signed:{rid}:{win}:{lag}')
        need((M_L == 0 and en is None) or abs(sum(O2[SINGLE][:, m].sum() / M_L for m in SHARED) - en) <= 1e-12, f'entry_nine_sum_equals_signed:{rid}:{win}:{lag}')
        out[f'{win}|{lag}|T05'] = T05.astype(np.int32)
        out[f'{win}|{lag}|T10'] = T10.astype(np.int32)
    return out


def enc(axis, x):
    return np.array([axis.encode(v, name='d') for v in np.asarray(x, float).ravel().tolist()], np.int16).reshape(np.shape(x))


def obin(I, Un):
    I, Un = np.asarray(I, np.int64), np.asarray(Un, np.int64)
    o = np.full(I.shape, 5, np.int64)
    m = Un > 0
    o[m] = np.minimum(4, 5 * I[m] // Un[m])
    return o


def cg_run(spec):
    bins = load_bins()
    rid = spec['rid']
    with np.load(spec['frames'], allow_pickle=False) as f:
        keys, off, tp, val, fields, n = f['residue_keys'], f['residue_key_offsets'], f['time_ps'], f['values'], [str(x) for x in f['fields']], int(f['n_peptides'])
    with np.load(spec['events'], allow_pickle=False) as e:
        states, te = e['partner_states'], e['time_ps']
        lagd = {k: (e[k + '__index_old'], e[k + '__time_old_ps'], e[k + '__time_new_ps'], e[k + '__state_transitions']) for k in LAGS}
    need(fields == F13 and val.shape == (600, 13) and n == 200 and np.array_equal(tp, te) and np.array_equal(np.diff(tp), np.full(599, 1000.0)), 'schema:' + rid)
    left, right = keys // (2 * n), keys % (2 * n)
    frame = np.repeat(np.arange(600), np.diff(off))
    sel = left < 2
    L = np.zeros((600, 200), np.uint8)
    np.bitwise_or.at(L, (frame[sel], right[sel] // 2), (1 << (2 * left[sel] + right[sel] % 2)).astype(np.uint8))
    L = L[:, 1:]
    st = STATE[L]
    need(np.array_equal(st, states), 'partner_states:' + rid)
    I, Un = (st == 2).sum(1), (st != 0).sum(1)
    need(np.array_equal(I, val[:, 6].astype(np.int64)) and np.array_equal(Un, val[:, 7].astype(np.int64)), 'I_U:' + rid)
    ax05, ax10 = bins.PRIMARY_CONTRACT.d_1d, bins.SENSITIVITY_CONTRACT.d_1d
    need(ax05.n_bins == ND05 and ax10.n_bins == ND10, 'axis_bins')
    d05, d10, ob = enc(ax05, val[:, 0]), enc(ax10, val[:, 0]), obin(I, Un)
    x = bins.encode_seven_readouts(d_nm=val[:, 0].tolist(), phi_a_deg=val[:, 1].tolist(), phi_b_deg=val[:, 2].tolist(), theta_bbb_deg=val[:, 3].tolist(), grid='primary')
    need(x.columns[0] == 'd' and np.array_equal(np.array([r[0] for r in x.rows]), d05), 'frozen_bin_encoder:' + rid)
    R = L.shape[1]
    rep = lambda a: np.repeat(a[:, None], R, axis=1)
    arrays = {}
    for lag, t in LAGS.items():
        io, to, tn, tr = lagd[lag]
        need(np.array_equal(tp[io], to) and (tn - to == t).all(), 'pair_times:' + rid)
        npairs = {1000: 299, 10000: 290}[t]
        arrays.update(tally(rid, L, rep(d05), rep(d10), rep(ob), to, tn, tr, io, t // 1000, spec['windows'], npairs, lag, spec['expected']))
    return rid, arrays, Checks.n


def aa_run(spec):
    bins = load_bins()
    rid = spec['rid']
    with np.load(spec['path'], allow_pickle=False) as z:
        keys, off, tp, geo, sites = z['residue_keys'], z['residue_key_offsets'], z['time_ps'], z['M3_geometry'], z['source_sites_six_fields']
        lagd = {k: (z[k + '__time_old_ps'], z[k + '__time_new_ps'], z[k + '__state_transitions']) for k in LAGS}
    n, F = 32, 5901
    need(np.array_equal(tp, np.arange(10000., 600001., 100.)) and len(off) == F + 1, 'grid:' + rid)
    left, right = keys // (2 * n), keys % (2 * n)
    frame = np.repeat(np.arange(F), np.diff(off))
    pl, sl, pr, sr = left // 2, left % 2, right // 2, right % 2
    L3 = np.zeros((F, n, n), np.uint8)
    np.bitwise_or.at(L3, (frame, pl, pr), (1 << (2 * sl + sr)).astype(np.uint8))
    np.bitwise_or.at(L3, (frame, pr, pl), (1 << (2 * sr + sl)).astype(np.uint8))
    ti, pj = np.nonzero(~np.eye(n, dtype=bool))
    need((L3[:, np.arange(n), np.arange(n)] == 0).all(), 'no_self:' + rid)
    L = L3[:, ti, pj]
    st3 = STATE[L3]
    I, Un = (st3 == 2).sum(2), (st3 != 0).sum(2)
    need(np.array_equal(I, sites[:, :, 2].astype(np.int64)) and np.array_equal(Un, sites[:, :, 3].astype(np.int64)), 'I_U:' + rid)
    ax05, ax10 = bins.PRIMARY_CONTRACT.d_1d, bins.SENSITIVITY_CONTRACT.d_1d
    d05, d10, ob = enc(ax05, geo[:, :, 0]), enc(ax10, geo[:, :, 0]), obin(I, Un)
    arrays = {}
    for lag, t in LAGS.items():
        to, tn, tr = lagd[lag]
        need((tn - to == t).all() and (tr.sum((1, 2)) == n * (n - 1)).all(), 'pair_times:' + rid)
        io = np.rint((to - 10000.0) / 100.0).astype(np.int64)
        need(np.array_equal(tp[io], to), 'pair_index:' + rid)
        npairs = {1000: 2891, 10000: 2801}[t]
        arrays.update(tally(rid, L, d05[:, ti], d10[:, ti], ob[:, ti], to, tn, tr, io, t // 100, spec['windows'], npairs, lag, spec['expected']))
    return rid, arrays, Checks.n


def member(path):
    with open(path) as fh:
        return {(r['run_id'], r['readout']): (None if r['value'] == '' else float(r['value'])) for r in csv.DictReader(fh, delimiter='\t')}


def expected(mem, rid, wins):
    out = {}
    for win in wins:
        for lag in LAGS:
            for s in ('shared->shared', 'single->shared'):
                out[(win, lag, s)] = mem[(rid, f'{win}/{lag}/proportion/{s}')]
    return out


def worker(spec):
    Checks.n = 0
    return (aa_run if spec['layer'] == 'AA' else cg_run)(spec)


def main():
    need(sha(HERE / 'READING_NOTE_v2.md') == PIN['NOTE'], 'note_pin')
    need(sha(U / 'IDENTITY_READ_20261104/ROOT_ACCEPTANCE.json') == PIN['ID_ROOT'] and sha(U / 'IDENTITY_READ_20261104/RESULTS.json') == PIN['ID_RESULTS'], 'identity_pins')
    need(sha(BIN_PATH) == PIN['BIN'] and sha(A / 'analysis/common.py') == PIN['COMMON'], 'bin_common_pins')
    idres = read(U / 'IDENTITY_READ_20261104/RESULTS.json')
    oroot = read(U / 'IDENTITY_OPPORTUNITY_20261105/ROOT_ACCEPTANCE.json')
    need(sha(U / 'IDENTITY_OPPORTUNITY_20261105/ROOT_ACCEPTANCE.json') == PIN['CG_OPP_ROOT'] and oroot['files_sha256']['MEMBER_VALUES.tsv'] == sha(U / 'IDENTITY_OPPORTUNITY_20261105/MEMBER_VALUES.tsv'), 'cg_opportunity_pin')
    cgm = member(U / 'IDENTITY_OPPORTUNITY_20261105/MEMBER_VALUES.tsv')
    aroot = read(A / 'IDENTITY_OPPORTUNITY600_20261105/ROOT_ACCEPTANCE.json')
    need(aroot['files_sha256']['MEMBER_VALUES.tsv'] == sha(A / 'IDENTITY_OPPORTUNITY600_20261105/MEMBER_VALUES.tsv'), 'aa_opportunity_pin')
    aam = member(A / 'IDENTITY_OPPORTUNITY600_20261105/MEMBER_VALUES.tsv')
    specs, index = [], {}
    for rid, info in sorted(idres['runs'].items()):
        p = rid.split('__')
        seq, t, q, box = p[1], p[2], p[3], p[4]
        if seq == 'WKW' and (t, q) != ('TA', 'PA'):
            continue
        fr, ide = B / info['paths']['science'] / 'TARGET_FRAMES.npz', B / info['paths']['identity']
        need(sha(fr) == info['sha256']['TARGET_FRAMES.npz'] and sha(ide / 'TARGET_EVENTS.npz') == info['sha256']['TARGET_EVENTS.npz'] and sha(ide / 'RUN_EVENTS.json') == info['sha256']['RUN_EVENTS.json'], 'pin:' + rid)
        ev = read(ide / 'RUN_EVENTS.json')
        w = {k: tuple(ev['windows_ps_inclusive'][k]) for k in ('primary', 'late')}
        specs.append(dict(layer='CG', rid=rid, frames=str(fr), events=str(ide / 'TARGET_EVENTS.npz'), windows=w, expected=expected(cgm, rid, w)))
        index[rid] = dict(layer='CG', sequence=seq, config=f'CG_{seq}_{t}_{q}', batch=box[0], box=box, windows=['primary', 'late'], sha256={k: info['sha256'][k] for k in ('TARGET_FRAMES.npz', 'TARGET_EVENTS.npz')})
    for rid, src in sorted(idres['wfd_sources'].items()):
        rp = B / src['path']
        need(sha(rp) == src['RUN_EVENTS.json'], 'wfd_pin:' + rid)
        ev = read(rp)
        fr, te = rp.parents[1] / 'TARGET_FRAMES.npz', rp.parent / 'TARGET_EVENTS.npz'
        need(sha(te) == ev['target_events_sha256'] and sha(fr) == ev['source_files_sha256']['TARGET_FRAMES.npz'], 'wfd_file_pin:' + rid)
        p = rid.split('__')
        w = {k: tuple(ev['windows_ps_inclusive'][k]) for k in ('primary', 'late')}
        specs.append(dict(layer='CG', rid=rid, frames=str(fr), events=str(te), windows=w, expected=expected(cgm, rid, w)))
        index[rid] = dict(layer='CG', sequence='WFD', config=f'CG_WFD_{p[2]}_{p[3]}', batch=p[4][0], box=p[4], windows=['primary', 'late'], sha256={'TARGET_FRAMES.npz': sha(fr), 'TARGET_EVENTS.npz': sha(te)})
    sig = {}
    for d, k in (('ROOT_ACCEPTANCE22_20261105', 'ROOT22'), ('ROOT_ACCEPTANCE2_20261105', 'ROOT2')):
        need(sha(A / d / 'ROOT_ACCEPTANCE.json') == PIN[k], 'aa_root_pin')
        sig.update(read(A / d / 'ROOT_ACCEPTANCE.json')['runs'])
    need(len(sig) == 24, 'aa_24')
    s = importlib.util.spec_from_file_location('aa600_frozen_common_layout', A / 'analysis/common.py')
    common = importlib.util.module_from_spec(s)
    s.loader.exec_module(common)
    for rid, info in sorted(sig.items()):
        path = A / 'COLLECTED_SCIENCE600/runs' / rid / 'IDENTITY/SAMPLED_EVENTS600.npz'
        need(sha(path) == info['sha256']['IDENTITY/SAMPLED_EVENTS600.npz'], 'aa_pin:' + rid)
        p = rid.split('__')
        aa = {'AA_C': 'AA-C', 'AA_F': 'AA-F'}[p[2]]
        w = {}
        for k in ('main', 'main_shift300'):
            lo, hi, inc = common.WINDOWS[k]
            need(inc, 'aa_window_inclusive')
            w[k] = (lo, hi)
        specs.append(dict(layer='AA', rid=rid, path=str(path), windows=w, expected=expected(aam, rid, w)))
        index[rid] = dict(layer='AA', sequence=p[1], config=f'AA_{p[1]}_{aa}', batch=p[5], box=p[6], windows=['main', 'main_shift300'], sha256={'SAMPLED_EVENTS600.npz': info['sha256']['IDENTITY/SAMPLED_EVENTS600.npz']})
    need(len(specs) == 78, 'seventy_eight_runs')
    arrays, n_checks = {}, Checks.n
    with mp.get_context('spawn').Pool(10) as pool:
        for rid, arr, c in pool.imap_unordered(worker, specs):
            n_checks += c
            arrays.update({f'{rid}|{k}': v for k, v in arr.items()})
    need(len(arrays) == 78 * 8, 'array_count')
    with open(HERE / 'COUNTS.npz', 'xb') as fh:
        np.savez_compressed(fh, **arrays)
    out = dict(status='REGRESSIONS_PASS', note_sha256=PIN['NOTE'], code_sha256=sha(__file__), counts_sha256=sha(HERE / 'COUNTS.npz'), pinned_inputs=PIN, runs=index,
               layout_code='T1P1*1 + T1P2*2 + T2P1*4 + T2P2*8', tensors=dict(T05='old16,d42,O6,new16', T10='old16,d22,new16'), checks=n_checks, records_reported='none')
    with open(HERE / 'COUNT_INDEX.json', 'x') as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print(json.dumps(dict(status=out['status'], runs=len(index), arrays=len(arrays), checks=n_checks, counts_sha256=out['counts_sha256'])))


if __name__ == '__main__':
    main()
