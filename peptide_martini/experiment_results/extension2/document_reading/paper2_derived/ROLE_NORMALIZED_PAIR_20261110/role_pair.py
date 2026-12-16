#!/usr/bin/env python3
"""Role-normalized pair diagnostic. Definitions in READING_NOTE.md (locked before computation, LOCK.json).

Reads only the signed-off 16×16 integer layout tables (mixed four-cell LAYOUT_COUNTS.npz; the fold of the old potential-term four-cell COUNTS.npz),
plus the raw site keys of 6 preselected runs for one independent spot check. Does not read trajectories, does not run MD, does not modify any signed-off file.
Usage: python3 -I -B role_pair.py        output is written exclusively; refuses to recompute when RESULTS.json already exists.
"""
import csv
import hashlib
import json
import math
import pathlib
import sys
from datetime import datetime, timezone

import numpy as np

sys.dont_write_bytecode = True
HERE = pathlib.Path(__file__).resolve().parent
BASE = HERE.parent
MIX = BASE / 'THREE_NODE_NEXT_STAGE_20261025/MIXED_SEQUENCE_PREPARATION_20261108'
OLD = BASE / 'LAYOUT_SUCCESSOR_20261106'

PI = np.array([0, 1, 4, 5, 2, 3, 6, 7, 8, 9, 12, 13, 10, 11, 14, 15])
CLASSES = {'N': [0], 'E1': [1, 2, 4, 8], 'COL2': [3, 12], 'ROW2': [5, 10],
           'SAME': [9], 'CROSS': [6], 'E3': [7, 11, 13, 14], 'E4': [15]}
ORDER = list(CLASSES)
CONTACT = ORDER[1:]
CLASS_OF = np.zeros(16, np.int64)
for _i, _c in enumerate(ORDER):
    CLASS_OF[CLASSES[_c]] = _i
SINGLE = [1, 2, 3, 4, 8, 12]
SHARED = [5, 10, 9, 6, 14, 13, 11, 7, 15]
WINDOWS = ('primary', 'late')
LAGS = (1, 10)
NPAIRS = {1: 299, 10: 290}
BLOCKS = ('A1', 'A2', 'A3', 'B1', 'B2', 'B3')
CELLS = ('X|X', 'Y|X', 'X|Y', 'Y|Y')
SPOT = ['mixn200__TWKW__PKWW__A1', 'mixn200__TKWW__PWKW__A1', 'mixn200__TWKW__PKWW__B2',
        'mixn200__TKWW__PWKW__B2', 'mixn200__TKWW__PKWW__A3', 'mixn200__TWKW__PWKW__B1']
HEAD_Q = ['q.COL2', 'q.ROW2', 'q.E3']
HEAD_P = ['p.E1>COL2', 'p.COL2>E3', 'p.COL2>COL2']
checks = 0
maxerr = 0.0


def need(ok, why):
    global checks
    checks += 1
    if not bool(ok):
        raise AssertionError(why)


def sha(p):
    return hashlib.sha256(pathlib.Path(p).read_bytes()).hexdigest()


def ratio(a, b):
    return float(a) / float(b) if b else None


def canon(C, cell):
    """Y|X cell: the earlier and the later endpoint are both relabelled by π; the other cells are unchanged."""
    if cell != 'Y|X':
        return C.copy()
    out = np.zeros_like(C)
    out[np.ix_(PI, PI)] = C
    return out


def fold(C):
    """Fold the 16×16 mask table into the 8×8 canonical class table."""
    T = np.zeros((8, 8), np.int64)
    np.add.at(T, (CLASS_OF[:, None].repeat(16, 1), CLASS_OF[None, :].repeat(16, 0)), C)
    return T


def metrics(C, lag):
    """C is the 16×16 table in canonical orientation. Returns the scalar dict and support counts."""
    T = fold(C)
    n = T.sum(1)
    M = int(n[1:].sum())
    out = {}
    for i, c in enumerate(ORDER):
        out['n.' + c] = int(n[i])
    out['M'] = M
    out['pairs_per_time'] = M / NPAIRS[lag]
    for i, c in enumerate(ORDER):
        if i:
            out['q.' + c] = ratio(n[i], M)
    row = C.sum(1)
    for m in range(1, 16):
        out[f'qm.{m}'] = ratio(row[m], M)
    for i, c in enumerate(ORDER):
        for j, c2 in enumerate(ORDER):
            out[f'T.{c}>{c2}'] = int(T[i, j])
            out[f'p.{c}>{c2}'] = ratio(T[i, j], n[i])
    newc = int(T[0, 1:].sum())
    out['new_contacts_per_time'] = newc / NPAIRS[lag]
    for j, c2 in enumerate(ORDER):
        if j:
            out['g.N>' + c2] = ratio(T[0, j], newc)
    for m in (3, 12, 5, 10):
        for j, c2 in enumerate(ORDER):
            out[f'pm.{m}>{c2}'] = ratio(C[m][CLASS_OF == j].sum(), row[m])
        out[f'nm.{m}'] = int(row[m])
    e1, col2, row2, e3 = ORDER.index('E1'), ORDER.index('COL2'), ORDER.index('ROW2'), ORDER.index('E3')
    out['s.COL2_of_E1+COL2'] = ratio(n[col2], n[e1] + n[col2])
    out['e.COL2_of_E3entries'] = ratio(T[col2, e3], T[e1, e3] + T[col2, e3])
    out['s.ROW2_of_E1+ROW2'] = ratio(n[row2], n[e1] + n[row2])
    out['e.ROW2_of_COL2entries'] = ratio(T[row2, col2], T[e1, col2] + T[row2, col2])
    return out


def summarise(ref, alt):
    """ref and alt are each the values of three runs (same batch, aligned by block). Difference = alt − ref."""
    full = all(v is not None for v in ref + alt)
    diff = [a - r if (a is not None and r is not None) else None for r, a in zip(ref, alt)]
    valid = [d for d in diff if d is not None]
    rel = 'not_estimable'
    if full:
        rel = 'alt_above' if min(alt) > max(ref) else 'alt_below' if max(alt) < min(ref) else 'overlap'
    return dict(ref=ref, alt=alt, ref_mean=float(np.mean(ref)) if full else None, alt_mean=float(np.mean(alt)) if full else None,
                paired=diff, mean_difference=float(np.mean(valid)) if full else None,
                positive=sum(d > 0 for d in valid), negative=sum(d < 0 for d in valid), n_valid=len(valid), range_relation=rel)


def load_mixed():
    need(sha(MIX / 'ANALYSIS/LAYOUT_COUNTS.npz') == LOCK['inputs_sha256']['MIXED_SEQUENCE_PREPARATION_20261108/ANALYSIS/LAYOUT_COUNTS.npz'], 'mixed_counts_sha')
    res = json.loads((MIX / 'ANALYSIS/RESULTS.json').read_text())
    need(res['layout_counts_sha256'] == sha(MIX / 'ANALYSIS/LAYOUT_COUNTS.npz'), 'mixed_counts_pin_in_results')
    root = json.loads((MIX / 'ANALYSIS/ROOT_ACCEPTANCE.json').read_text())
    need(root['source_files_sha256']['ANALYSIS/LAYOUT_COUNTS.npz'] == sha(MIX / 'ANALYSIS/LAYOUT_COUNTS.npz'), 'mixed_counts_pin_in_root')
    need(root['ROOT_scientific_acceptance'] is True, 'mixed_root_accepted')
    z = np.load(MIX / 'ANALYSIS/LAYOUT_COUNTS.npz', allow_pickle=False)
    tables = {}
    for key in z.files:
        rid, win, lag = key.split('|')
        p = rid.split('__')
        need(p[0] == 'mixn200' and p[1][0] == 'T' and p[2][0] == 'P', 'mixed_name:' + rid)
        t, b = p[1][1:], p[2][1:]
        need({t, b} <= {'KWW', 'WKW'}, 'mixed_species:' + rid)
        cell = ('X' if t == 'KWW' else 'Y') + '|' + ('X' if b == 'KWW' else 'Y')
        C = z[key].astype(np.int64)
        need(C.shape == (16, 16) and C.sum() == NPAIRS[int(lag)] * 199, 'mixed_total:' + key)
        tables[(cell, p[3], win, int(lag))] = dict(rid=rid, C=C)
    need(len(tables) == 96, 'mixed_96_tables')
    return tables


def load_old(prefix, seq):
    need(sha(OLD / 'COUNTS.npz') == LOCK['inputs_sha256']['LAYOUT_SUCCESSOR_20261106/COUNTS.npz'], 'old_counts_sha')
    idx = json.loads((OLD / 'COUNT_INDEX.json').read_text())
    need(idx['counts_sha256'] == sha(OLD / 'COUNTS.npz'), 'old_counts_pin_in_index')
    root = json.loads((OLD / 'ROOT_ACCEPTANCE.json').read_text())
    need(root['files_sha256']['COUNTS.npz'] == sha(OLD / 'COUNTS.npz'), 'old_counts_pin_in_root')
    z = np.load(OLD / 'COUNTS.npz', allow_pickle=False)
    tables = {}
    for key in z.files:
        rid, win, tau, kind = key.split('|')
        p = rid.split('__')
        if p[0] != prefix or p[1] != seq or kind != 'T10' or len(p) != 5:
            continue
        need(p[2] in ('TA', 'TOFF') and p[3] in ('PA', 'POFF'), 'old_name:' + rid)
        lag = {'tau1000ps': 1, 'tau10000ps': 10}[tau]
        cell = ('X' if p[2] == 'TA' else 'Y') + '|' + ('X' if p[3] == 'PA' else 'Y')
        C10 = z[key].astype(np.int64).sum(1)
        C05 = z[f'{rid}|{win}|{tau}|T05'].astype(np.int64).sum((1, 2))
        need(np.array_equal(C10, C05), 'old_T05_T10_fold:' + key)
        need(C10.shape == (16, 16) and C10.sum() == NPAIRS[lag] * 199, 'old_total:' + key)
        tables[(cell, p[4], win, lag)] = dict(rid=rid, C=C10)
    need(len(tables) == 96, f'old_96_tables:{prefix}:{seq}:{len(tables)}')
    return tables


def regress_mixed(tables):
    """Regression to the signed-off values in the original orientation (READING_NOTE §8.2)."""
    global maxerr
    signed = {}
    with (MIX / 'ANALYSIS/ENDPOINT_RUN_VALUES.tsv').open() as f:
        for r in csv.DictReader(f, delimiter='\t'):
            signed[(r['run_id'], r['window'], int(r['lag_ns']), r['metric'])] = r['value']
    n = 0
    for (cell, block, win, lag), t in tables.items():
        C = t['C']
        ML, MC = int(C[SINGLE].sum()), int(C[SHARED].sum())
        entry, hold = C[SINGLE].sum(0), C[SHARED].sum(0)
        mine = {'single_opportunities': ML, 'shared_opportunities': MC,
                'single_to_shared': ratio(entry[SHARED].sum(), ML), 'entry_commonP': ratio(entry[[5, 10]].sum(), ML),
                'entry_three_edges': ratio(entry[[7, 11, 13, 14]].sum(), ML), 'shared_to_shared': ratio(hold[SHARED].sum(), MC)}
        for k, v in mine.items():
            s = signed[(t['rid'], win, lag, k)]
            if isinstance(v, int):
                need(int(s) == v, f'regress_int:{t["rid"]}:{win}:{lag}:{k}')
            else:
                need((v is None) == (s == ''), f'regress_none:{t["rid"]}:{k}')
                if v is not None:
                    e = abs(float(s) - v)
                    maxerr = max(maxerr, e)
                    need(e < 1e-12, f'regress_float:{t["rid"]}:{win}:{lag}:{k}')
            n += 1
    return n


def analyse(tables, label):
    runs = {}
    for (cell, block, win, lag), t in tables.items():
        C = t['C']
        Cc = canon(C, cell)
        need(Cc.sum() == C.sum(), 'relabel_total')
        need(np.array_equal(canon(Cc, cell), C), 'relabel_twice_restores')
        need(np.array_equal(Cc.sum(1)[PI] if cell == 'Y|X' else Cc.sum(1), C.sum(1)), 'row_marginal_permuted')
        need(np.array_equal(Cc.sum(0)[PI] if cell == 'Y|X' else Cc.sum(0), C.sum(0)), 'col_marginal_permuted')
        m = metrics(Cc, lag)
        # canonical classes match the signed-off target-view quantities
        ML, MC = int(C[SINGLE].sum()), int(C[SHARED].sum())
        if cell == 'Y|X':
            need(m['n.E1'] + m['n.ROW2'] == ML, 'canon_single_origin_YX')
            need(m['T.E1>COL2'] + m['T.ROW2>COL2'] == int(C[SINGLE][:, [5, 10]].sum()), 'canon_commonP_entry_YX')
        else:
            need(m['n.E1'] + m['n.COL2'] == ML, 'canon_single_origin_row_target')
            need(m['T.E1>E3'] + m['T.COL2>E3'] == int(C[SINGLE][:, [7, 11, 13, 14]].sum()), 'canon_three_edge_entry_row_target')
        need(m['M'] == ML + MC, 'contact_total')
        runs[(cell, block, win, lag)] = dict(rid=t['rid'], metrics=m)

    def val(cell, block, win, lag, name):
        return runs[(cell, block, win, lag)]['metrics'].get(name)

    names_q = ['pairs_per_time'] + ['q.' + c for c in CONTACT] + [f'qm.{m}' for m in range(1, 16)]
    names_p = [f'p.{a}>{b}' for a in ORDER for b in ORDER] + ['g.N>' + c for c in CONTACT] + ['new_contacts_per_time'] + \
              [f'pm.{m}>{c}' for m in (3, 12, 5, 10) for c in ORDER] + \
              ['s.COL2_of_E1+COL2', 'e.COL2_of_E3entries', 's.ROW2_of_E1+ROW2', 'e.ROW2_of_COL2entries']
    medium, corners, asym = [], [], []
    for win in WINDOWS:
        for batch in 'AB':
            blocks = [b for b in BLOCKS if b[0] == batch]
            for lag in LAGS:
                names = (names_q if lag == 1 else []) + names_p
                for name in names:
                    ref = [val('Y|X', b, win, lag, name) for b in blocks]   # X medium (after normalization)
                    alt = [val('X|Y', b, win, lag, name) for b in blocks]   # Y medium
                    medium.append(dict(window=win, batch=batch, lag_ns=lag, metric=name, headline=name in HEAD_Q + HEAD_P,
                                       **summarise(ref, alt)))
                    for cell in CELLS:
                        vv = [val(cell, b, win, lag, name) for b in blocks]
                        ok = all(v is not None for v in vv)
                        corners.append(dict(window=win, batch=batch, lag_ns=lag, metric=name, cell=cell, values=vv,
                                            mean=float(np.mean(vv)) if ok else None))
                for cell in ('X|X', 'Y|Y'):
                    for b in blocks:
                        g = lambda k: val(cell, b, win, lag, k)
                        d = lambda a, c: (g(a) - g(c)) if (g(a) is not None and g(c) is not None) else None
                        row = dict(window=win, batch=batch, block=b, lag_ns=lag, cell=cell,
                                   p_E1_to_ROW2_minus_COL2=d('p.E1>ROW2', 'p.E1>COL2'))
                        if lag == 1:
                            row.update(q_ROW2_minus_COL2=d('q.ROW2', 'q.COL2'), qm2_minus_qm4=d('qm.2', 'qm.4'),
                                       qm11_minus_qm13=d('qm.11', 'qm.13'), q_ROW2=g('q.ROW2'), q_COL2=g('q.COL2'))
                        asym.append(row)
    flat = [dict(cell=k[0], block=k[1], window=k[2], lag_ns=k[3], rid=v['rid'], **v['metrics']) for k, v in sorted(runs.items())]
    return dict(label=label, runs=flat, medium_contrast=medium, corner_summaries=corners, homotypic_role_asymmetry=asym)


def spot_check(tables):
    """Independent path: build the 2×2 contact matrix key by key, physically transpose for the Y|X cell, then encode and count; does not use the PI lookup or bitwise accumulation."""
    n = 0
    lookup = {t['rid']: k[0] for k, t in tables.items()}
    for rid in SPOT:
        cell = lookup[rid]
        block = rid.split('__')[3]
        with np.load(MIX / 'COLLECTED/runs' / rid / 'science/TARGET_FRAMES.npz', allow_pickle=False) as z:
            keys, off = z['residue_keys'], z['residue_key_offsets']
        need(len(off) == 601, 'spot_frames:' + rid)
        contact = np.zeros((600, 200, 2, 2), bool)          # [frame, molecule, target site, partner site]
        for f in range(600):
            for key in keys[off[f]:off[f + 1]].tolist():
                left, right = divmod(int(key), 400)
                if left < 2:
                    contact[f, right // 2, left, right % 2] = True
        need(not contact[:, 0].any(), 'spot_no_self:' + rid)
        mats = contact[:, 1:]                                # 199 partners
        if cell == 'Y|X':
            mats = np.swapaxes(mats, 2, 3)                   # rows become the sites of X (partner)
        mask = mats[..., 0, 0] * 1 + mats[..., 0, 1] * 2 + mats[..., 1, 0] * 4 + mats[..., 1, 1] * 8
        for win, (a, b) in {'primary': (0, 300), 'late': (300, 600)}.items():
            for lag in LAGS:
                T = np.zeros((16, 16), np.int64)
                for t0 in range(a, b - lag):
                    for o, w in zip(mask[t0].tolist(), mask[t0 + lag].tolist()):
                        T[o, w] += 1
                need(np.array_equal(T, canon(tables[(cell, block, win, lag)]['C'], cell)), f'spot_equal:{rid}:{win}:{lag}')
                n += 1
    return n


def fmt(x, nd=4):
    return 'NA' if x is None else (f'{x:+.{nd}f}' if isinstance(x, float) else str(x))


def unsigned(x, nd=4):
    return 'NA' if x is None else f'{x:.{nd}f}'


NAMES = {'q.COL2': 'composition: Y strict dual', 'q.ROW2': 'composition: X strict dual', 'q.E3': 'composition: three edges', 'p.E1>COL2': 'successor: one edge → Y strict dual',
         'p.COL2>E3': 'successor: Y strict dual → three edges', 'p.COL2>COL2': 'successor: Y strict dual → Y strict dual'}
REL = {'alt_above': 'Y medium higher, ranges separated', 'alt_below': 'Y medium lower, ranges separated', 'overlap': 'ranges overlap', 'not_estimable': 'not estimable'}


def render(part, xname, yname, sites):
    L = [f'## {part["label"]}', '', f'X = {xname}, Y = {yname}. Canonical orientation: rows = the two sites of X, columns = the two sites of Y. {sites}', '']
    cs = {(c['window'], c['batch'], c['lag_ns'], c['metric'], c['cell']): c for c in part['corner_summaries']}
    L += ['### Earlier-endpoint composition of the four pairings (row margins of the 1 ns table; batch means)', '',
          'Homotypic cells have the target as rows: row strict dual is target strict dual (the co-P of the signed-off analysis), column strict dual is partner strict dual. For unlike pairs in canonical orientation: column strict dual = Y strict dual, row strict dual = X strict dual.', '',
          '| window | batch | pairing | contacting pairs per time point | one edge | column strict dual | row strict dual | parallel | crossed | three edges | four edges |', '|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|']
    pair = {'X|X': 'X–X (X|X cell)', 'Y|X': 'X–Y, X medium (Y|X cell normalized)', 'X|Y': 'X–Y, Y medium (X|Y cell)', 'Y|Y': 'Y–Y (Y|Y cell)'}
    for win in WINDOWS:
        for batch in 'AB':
            for cell in ('X|X', 'Y|X', 'X|Y', 'Y|Y'):
                g = lambda k: cs[(win, batch, 1, k, cell)]['mean']
                L.append(f'| {win} | {batch} | {pair[cell]} | {unsigned(g("pairs_per_time"), 2)} | ' + ' | '.join(unsigned(g('q.' + c)) for c in CONTACT) + ' |')
    L += ['', '### Unlike pairs in the two media: primary read list (difference = Y medium − X medium, paired by block)', '',
          '| readout | window | lag ns | batch | X medium mean | Y medium mean | mean paired difference | per-block differences | pos/neg | ranges of the raw values in the two cells |', '|---|---|---:|---|---:|---:|---:|---|---|---|']
    for name in HEAD_Q + HEAD_P:
        for r in part['medium_contrast']:
            if r['metric'] == name:
                L.append(f'| {NAMES[name]} | {r["window"]} | {r["lag_ns"]} | {r["batch"]} | {unsigned(r["ref_mean"])} | {unsigned(r["alt_mean"])} | {fmt(r["mean_difference"])} | '
                         + ', '.join(fmt(x) for x in r['paired']) + f' | {r["positive"]}/{r["negative"]} | {REL[r["range_relation"]]} |')
    L += ['', '### Unlike pairs in the two media: other compositions and key successors (batch mean differences, Y medium − X medium)', '',
          '| readout | window | lag ns | batch A difference (pos/neg; range) | batch B difference (pos/neg; range) |', '|---|---|---:|---|---|']
    extra = ['pairs_per_time', 'q.E1', 'q.SAME', 'q.CROSS', 'q.E4', 'p.E1>ROW2', 'p.E1>E3', 'p.E1>N', 'p.COL2>N', 'p.COL2>E1', 'p.ROW2>E3', 'p.ROW2>ROW2', 'p.ROW2>N',
             'p.E3>E3', 'p.E3>COL2', 'p.E3>ROW2', 'p.E3>E4', 'p.N>E1', 'new_contacts_per_time']
    mc = {(r['window'], r['batch'], r['lag_ns'], r['metric']): r for r in part['medium_contrast']}
    for name in extra:
        for win in WINDOWS:
            for lag in LAGS:
                if (win, 'A', lag, name) not in mc:
                    continue
                cells = []
                for batch in 'AB':
                    r = mc[(win, batch, lag, name)]
                    cells.append(f'{fmt(r["mean_difference"])} ({r["positive"]}/{r["negative"]}; {REL[r["range_relation"]]})')
                L.append(f'| {name} | {win} | {lag} | {cells[0]} | {cells[1]} |')
    L += ['', '### Correspondence with the two signed-off predictions (batch means; no share decomposition)', '',
          'The two cells with the target as rows (X|X, X|Y): target single-site start = one edge ∪ column strict dual.', '',
          '| cell | window | lag ns | batch | column strict dual share of target single-site starts | share of entries into three edges whose start is column strict dual | p(one edge → three edges) | p(column strict dual → three edges) |', '|---|---|---:|---|---:|---:|---:|---:|']
    for cell in ('X|X', 'X|Y'):
        for win in WINDOWS:
            for lag in LAGS:
                for batch in 'AB':
                    g = lambda k: cs[(win, batch, lag, k, cell)]['mean']
                    L.append(f'| {cell} | {win} | {lag} | {batch} | {unsigned(g("s.COL2_of_E1+COL2"))} | {unsigned(g("e.COL2_of_E3entries"))} | {unsigned(g("p.E1>E3"))} | {unsigned(g("p.COL2>E3"))} |')
    L += ['', 'Y|X cell (after normalization the target is the columns): the target-view "single-site → co-P" = (one edge ∪ X strict dual) → Y strict dual.', '',
          '| window | lag ns | batch | X strict dual share of target single-site starts | share of entries into Y strict dual whose start is X strict dual | p(one edge → Y strict dual) | p(X strict dual → Y strict dual) |', '|---|---:|---|---:|---:|---:|---:|']
    for win in WINDOWS:
        for lag in LAGS:
            for batch in 'AB':
                g = lambda k: cs[(win, batch, lag, k, 'Y|X')]['mean']
                L.append(f'| {win} | {lag} | {batch} | {unsigned(g("s.ROW2_of_E1+ROW2"))} | {unsigned(g("e.ROW2_of_COL2entries"))} | {unsigned(g("p.E1>COL2"))} | {unsigned(g("p.ROW2>COL2"))} |')
    L += ['', '### Role-asymmetry reference of the homotypic cells (per run; target strict dual − partner strict dual, etc.)', '',
          'Role asymmetry for the same sequence, a finite sample, and molecule 0 as the target. Not counting noise, not subtracted from the unlike-pair differences, no threshold set.', '',
          '| cell | window | block | composition: row strict dual | composition: column strict dual | row strict dual − column strict dual | mask 2 − 4 | mask 11 − 13 | p(one edge → row strict dual) − p(one edge → column strict dual), 1 ns | same, 10 ns |', '|---|---|---|---:|---:|---:|---:|---:|---:|---:|']
    az = {(r['cell'], r['window'], r['block'], r['lag_ns']): r for r in part['homotypic_role_asymmetry']}
    for cell in ('X|X', 'Y|Y'):
        for win in WINDOWS:
            for b in BLOCKS:
                r1, r10 = az[(cell, win, b, 1)], az[(cell, win, b, 10)]
                L.append(f'| {cell} | {win} | {b} | {unsigned(r1["q_ROW2"])} | {unsigned(r1["q_COL2"])} | {fmt(r1["q_ROW2_minus_COL2"])} | {fmt(r1["qm2_minus_qm4"])} | {fmt(r1["qm11_minus_qm13"])} | '
                         f'{fmt(r1["p_E1_to_ROW2_minus_COL2"])} | {fmt(r10["p_E1_to_ROW2_minus_COL2"])} |')
    L += ['', '### Site breakdown of the strict duals (batch means; row-margin shares and destinations from the 1 ns table)', '',
          'Mask 3 = both sites of the column molecule contact row site 1; 12 = contact row site 2; 5 = both sites of the row molecule contact column site 1; 10 = contact column site 2.', '',
          '| pairing | window | batch | composition 3 | composition 12 | composition 5 | composition 10 | composition 7 | composition 11 | composition 13 | composition 14 | p(3 → three edges) | p(12 → three edges) | p(5 → three edges) | p(10 → three edges) |', '|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|']
    for cell in ('X|X', 'Y|X', 'X|Y', 'Y|Y'):
        for win in WINDOWS:
            for batch in 'AB':
                g = lambda k: cs[(win, batch, 1, k, cell)]['mean']
                L.append(f'| {pair[cell]} | {win} | {batch} | ' + ' | '.join(unsigned(g(f'qm.{m}')) for m in (3, 12, 5, 10, 7, 11, 13, 14)) + ' | '
                         + ' | '.join(unsigned(g(f'pm.{m}>E3')) for m in (3, 12, 5, 10)) + ' |')
    L += ['', '### Start opportunities (minimum per-run record count of each class in each cell, 1 ns / 10 ns)', '', '| cell | window | one edge | column strict dual | row strict dual | parallel | crossed | three edges | four edges |', '|---|---|---|---|---|---|---|---|---|']
    rv = {(r['cell'], r['block'], r['window'], r['lag_ns']): r for r in part['runs']}
    for cell in CELLS:
        for win in WINDOWS:
            L.append(f'| {cell} | {win} | ' + ' | '.join(f'{min(rv[(cell, b, win, 1)]["n." + c] for b in BLOCKS)} / {min(rv[(cell, b, win, 10)]["n." + c] for b in BLOCKS)}' for c in CONTACT) + ' |')
    return L + ['']


def main():
    global LOCK
    need(not (HERE / 'RESULTS.json').exists(), 'existing_result_retained_no_silent_recompute')
    LOCK = json.loads((HERE / 'LOCK.json').read_text())
    need(sha(HERE / 'READING_NOTE.md') == LOCK['reading_note_sha256'], 'reading_note_lock')
    need(np.array_equal(PI[PI], np.arange(16)), 'pi_involution')
    need(all(bin(int(m)).count('1') == bin(int(PI[m])).count('1') for m in range(16)), 'pi_keeps_edges')
    need(sorted(sum(CLASSES.values(), [])) == list(range(16)), 'classes_partition')
    need(all(sorted(PI[CLASSES[c]].tolist()) == sorted(CLASSES[c]) for c in ('N', 'E1', 'SAME', 'CROSS', 'E3', 'E4')), 'pi_keeps_symmetric_classes')
    need(sorted(PI[CLASSES['COL2']].tolist()) == sorted(CLASSES['ROW2']), 'pi_swaps_double_classes')
    rng = np.random.default_rng(20261110)
    R = rng.integers(0, 50, (16, 16))
    Rc = canon(R, 'Y|X')
    need(np.array_equal(canon(Rc, 'Y|X'), R) and not np.array_equal(Rc, R.T), 'relabel_is_not_time_transpose')
    mixed = load_mixed()
    n_reg = regress_mixed(mixed)
    n_spot = spot_check(mixed)
    parts = [analyse(mixed, 'Main analysis: mixed-sequence four-cell design (KWW/WKW, all A)')]
    for prefix, seq, label in (('g4n200', 'KWW', 'Scope check: earlier KWW term-operation four-cell design (A/OFF)'), ('wfdn200', 'WFD', 'Scope check: earlier WFD term-operation four-cell design (A/OFF)')):
        parts.append(analyse(load_old(prefix, seq), label))
    result = dict(status='COMPUTED_CANDIDATE_NOT_ROOT_ACCEPTED', UTC=datetime.now(timezone.utc).isoformat(),
                  reading_note_sha256=LOCK['reading_note_sha256'], locked_at_utc=LOCK['locked_at_utc'], code_sha256=sha(__file__),
                  inputs_sha256=LOCK['inputs_sha256'], pi=PI.tolist(), classes=CLASSES, checks=checks,
                  regression_values=n_reg, regression_max_abs_difference=maxerr, spot_check_tables=n_spot, spot_check_runs=SPOT,
                  post_hoc=True, sampling_status='NOT_ASSESSED', AA_CG_compatibility='UNKNOWN', ROOT_acceptance=False, parts=parts)
    (HERE / 'RESULTS.json').write_text(json.dumps(result, ensure_ascii=False, indent=1, allow_nan=False) + '\n')
    L = ['# Role-normalized pair diagnostic: results tables', '',
         f'Pre-read note sha {LOCK["reading_note_sha256"][:8]}, locked {LOCK["locked_at_utc"][:19]}Z. Candidate results, not accepted by ROOT. Post-hoc diagnostic, not a blind test.', '',
         f'All {checks} technical checks passed: π is an involution and preserves edge counts; relabelling preserves total counts, relabelling twice restores the table, row and column margins are permuted by π; regression to the signed-off values in the original orientation {n_reg} items, maximum floating-point difference {maxerr:.3g}; '
         f'independent-path reconstruction from {len(SPOT)} preselected runs: {n_spot} canonical tables equal integer by integer; old four-cell T05 and T10 folds agree.', '',
         'The batch mean of a difference is the average of three per-block paired differences. The range relation is between the ranges of the raw values of the three runs in each of the two cells, not a confidence interval. The multiple windows and lags are not independent replicates.', '']
    L += render(parts[0], 'KWW', 'WKW', 'KWW sites 1, 2 are W2, W3; for WKW, W1, W3.')
    L += render(parts[1], 'A-state KWW', 'OFF-state KWW', 'Sites 1, 2 are W2, W3. X and Y are two potential-term states of the same sequence.')
    L += render(parts[2], 'A-state WFD', 'OFF-state WFD', 'Site 1 is W1, site 2 is F2; class totals add the edges of the W and F site types, a bookkeeping sum only.')
    (HERE / 'RESULTS.md').write_text('\n'.join(L) + '\n')
    print(json.dumps(dict(checks=checks, regression=n_reg, maxerr=maxerr, spot_tables=n_spot, parts=[p['label'] for p in parts]), ensure_ascii=False))


if __name__ == '__main__':
    main()
