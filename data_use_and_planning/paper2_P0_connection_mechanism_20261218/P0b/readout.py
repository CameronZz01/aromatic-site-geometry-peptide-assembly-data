"""Post hoc P0b. Use 'late' first; then 'early'. Only derived .npz inputs."""
import csv
import hashlib
import json
import os
from pathlib import Path
import sys

for env in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS'):
    os.environ[env] = '1'
import numpy as np
from roles import BRIDGE, BIG, CYCLE, TRIANGLE, classify, oracle, test_roles

D = Path(__file__).resolve().parent
P1 = D.parent.parent / 'paper2_P1_science_readout_20261218' / 'cache'
N = 600
WINDOWS = {'late': [(500, 700), (350, 500)], 'early': [(50, 350)]}
SEQ = {'WFD': 'r', 'KWW': 'slo'}
GROUPS = ('shared', 'unshared')
ROLES = ('arom', 'noedge', 'edge', 'bridge', 'nonbridge', 'bridge8', 'triangle')
DEN = dict(zip(ROLES[1:], ['arom', 'arom', 'edge', 'edge', 'edge', 'edge']))
PLAN = {'PROTOCOL.md': '0daa4b2339ad45fdbfebcb9a6d7ce4181cd2732e8aea5ce99fe2d65a61b115e1',
        'EARLY.md': 'e5194e5dba469dbd8ea4a73bb8a17df68d197c9f8d0f0e591afff9131fae04af'}


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def load(path, names):
    with np.load(path, allow_pickle=False) as src:
        return [src[k] for k in names.split()]


def inputs(run, source):
    late = source == 'late'
    path = D.parent / ('cache' if late else 'early') / (run + '.npz')
    t, ptr, c, g, u, v = load(path, 't ptr code g u v')
    origin = json.loads(str(load(path, 'source')[0]))
    grid = np.arange(350) + (350.5 if late else .5)
    check(np.array_equal(t, grid) or (not late and np.array_equal(t, grid[50:])), (run, 'time'))
    check(all(a.dtype.kind in 'iu' and a.ndim == 1 for a in (ptr, c, g, u, v)), (run, 'type'))
    check(len(ptr) == len(t)+1 and ptr[0] == 0 and ptr[-1] == len(c) == len(u) == len(v) == len(g)
          and np.all(ptr[:-1] <= ptr[1:]), (run, 'offsets'))
    check(np.all((c >= 0) & (c//N < c%N)) and np.all((u == 0) == (v == 0))
          and np.all((u >= 0) & (u <= 3) & (v >= 0) & (v <= 3)), (run, 'encoding'))
    audit = dict(run=run, sha256=sha(path), upstream=origin, P1_checked_frames=0, P1_peptide_frames=0)
    p1 = None
    if late:
        ref = P1 / path.name
        check(sha(ref) == origin['p1cache'], (run, 'P1 provenance'))
        e, p, U, I, ps = load(ref, 'e ptr arom_U arom_I time_ps')
        check(np.array_equal(ps, t*1000) and U.shape == I.shape == (350, N), (run, 'P1 grid'))
        check(len(p) == 351 and p[0] == 0 and p[-1] == len(e) and np.all(p[:-1] <= p[1:]), run)
        p1 = e, p, U, I
    else:
        check(Path(origin['source']).name == path.name, (run, 'early provenance'))
    return t, ptr, (c, g, u, v), p1, audit


def frame(c, g, u, v, p1, run, h, crosscheck=False):
    check(np.all(c[:-1] < c[1:]), (run, h, 'duplicate or unsorted pair'))
    ok = (g & 2) != 0
    e = c[ok]
    tags = np.zeros(len(c), dtype='u1')
    bits = classify(N, e)
    if crosscheck:
        check(bits == oracle(N, e), (run, h, 'deletion oracle'))
    tags[ok] = bits
    check(np.isin(tags[ok], (BRIDGE, BRIDGE|BIG, CYCLE, CYCLE|TRIANGLE)).all(), (run, h, 'role'))
    arom = u > 0
    pair = np.tile(c[arom], 2)
    role = np.tile(tags[arom], 2)
    shared = np.r_[u[arom], v[arom]] == 3
    check(len(pair) == 2*arom.sum() and np.count_nonzero(role) == 2*(arom & ok).sum(), (run, h))
    if p1 is not None:
        pe, pp, U, I = p1
        check(np.array_equal(e, pe[pp[h]:pp[h+1]]), (run, h, 'edge replay'))
        src = np.r_[c[arom]//N, c[arom]%N]
        check(np.array_equal(np.bincount(src, minlength=N), U[h]), (run, h, 'arom_U'))
        check(np.array_equal(np.bincount(src[shared], minlength=N), I[h]), (run, h, 'arom_I'))
    return pair, role, shared


def summarize(run, raw, p1, t, ptr, lo, hi, audit):
    # Repeated frame-opportunities count; distinct unordered pairs are support only.
    tally = {grp: {k: [0, 0, set()] for k in ROLES} for grp in GROUPS}
    idx = np.flatnonzero((lo <= t) & (t < hi))
    check(len(idx) == hi - lo, (run, lo, hi))
    for h in idx:
        args = [a[ptr[h]:ptr[h+1]] for a in raw]
        pair, role, shared = frame(*args, p1, run, h, crosscheck=h == idx[0])
        if p1 is not None:
            audit['P1_checked_frames'] += 1
            audit['P1_peptide_frames'] += N
        for grp, group in zip(GROUPS, (shared, ~shared)):
            x, tags = pair[group], role[group]
            blocks = (x, x[tags == 0], x[tags != 0],
                      *(x[(tags & b) != 0] for b in (BRIDGE, CYCLE, BIG, TRIANGLE)))
            for key, ids in zip(ROLES, blocks):
                s = tally[grp][key]
                s[0] += len(ids)
                s[1] += int(len(ids) > 0)
                s[2].update(ids.tolist())
    out = {}
    for grp, d in tally.items():
        f = {k: a[0] for k, a in d.items()}
        check(f['arom'] == f['noedge'] + f['edge'] and f['edge'] == f['bridge'] + f['nonbridge']
              and f['bridge'] >= f['bridge8'] and f['nonbridge'] >= f['triangle'], (run, lo, grp))
        rec = dict(group=grp, frames=len(idx), **f)
        for k, den in DEN.items():
            rec[k + '_fraction'] = f[k] / f[den] if f[den] else None
        rec.update({k + '_frames': a[1] for k, a in d.items()})
        rec.update({k + '_pairs': len(a[2]) for k, a in d.items()})
        out[grp] = rec
    return out


def contrasts(data, source):
    def diff(a, b):
        return a - b if a is not None and b is not None else None

    for seq in SEQ:
        for win in WINDOWS[source]:
            for role in DEN:
                groups = list(GROUPS)
                if DEN[role] == 'edge':
                    groups.append('shared_minus_unshared')
                for group in groups:
                    triples = []
                    meta = dict(seq=seq, window='%d-%d' % win, metric=role, denominator=DEN[role], group=group)
                    for start in (1, 2, 3):
                        values = []
                        for arm in 'AH':
                            runs = data[seq, start, arm, win]
                            raw = {g: runs[g][role+'_fraction'] for g in GROUPS}
                            val = raw[group] if group in GROUPS else diff(*raw.values())
                            values.append(100 * val if val is not None else None)
                        a, h = values
                        delta = diff(h, a)
                        triples.append((a, h, delta))
                        yield dict(**meta, start=start, A=a, H=h, H_minus_A_pp=delta)
                    mean = [sum(v)/3 if None not in v else None for v in zip(*triples)]
                    yield dict(**meta, start='mean3', A=mean[0], H=mean[1], H_minus_A_pp=mean[2])


def table(path, rows):
    with path.open('x', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0].keys(), delimiter='\t', lineterminator='\n')
        writer.writeheader()
        for row in rows:
            writer.writerow({k: v if v is not None else 'NA' for k, v in row.items()})


def test_direction():
    # Triangle 0-1-2 with 0-2 a non-aromatic edge, bridge 2-3, missing 0-4.
    t, ptr = np.array([.5]), np.array([0, 5])
    raw = [np.array(a) for a in ([1, 2, 4, N+2, 2*N+3], [2, 2, 0, 2, 2],
                                  [3, 0, 1, 1, 1], [1, 0, 2, 2, 3])]
    res = summarize('toy', raw, None, t, ptr, 0, 1, {})
    check([res['shared'][k] for k in ROLES] == [2, 0, 2, 1, 1, 0, 1], 'shared')
    check([res['unshared'][k] for k in ROLES] == [6, 2, 4, 1, 3, 0, 3], 'unshared')
    raw[1][:] = 0
    res = summarize('toy', raw, None, t, ptr, 0, 1, {})
    check(res['shared']['edge_fraction'] == 0 and res['shared']['bridge_fraction'] is None, 'NA')


def main(source):
    check(source in WINDOWS, 'use late or early')
    if source == 'early':
        check((D/'late'/'checks.json').exists(), 'late first')
    hashes = {k: sha(D/k) for k in PLAN}
    check(hashes == PLAN, 'plan changed')
    test_direction()
    report = dict(source=source, plans=hashes, python=sys.version, numpy=np.__version__,
                  code={s: sha(D/s) for s in ['roles.py', 'readout.py']}, test_graphs=test_roles(),
                  oracle_frames='first selected frame in each run and window', runs=[])
    rows, data = [], {}
    for seq, prefix in SEQ.items():
        for start in (1, 2, 3):
            for arm in 'AH':
                run = f'{seq}_{prefix}{start}_{arm}'
                t, ptr, raw, p1, audit = inputs(run, source)
                for win in WINDOWS[source]:
                    res = summarize(run, raw, p1, t, ptr, *win, audit)
                    data[seq, start, arm, win] = res
                    for rec in res.values():
                        rows.append(dict(run=run, seq=seq, start=start, arm=arm, window='%d-%d' % win, **rec))
                if source == 'late':
                    check(audit['P1_checked_frames'] == 350 and audit['P1_peptide_frames'] == 350*N, run)
                report['runs'].append(audit)
                print('checked', run, source, flush=True)
    paired = list(contrasts(data, source))
    check(len(rows) == 24*len(WINDOWS[source]) and len(paired) == 128*len(WINDOWS[source]), source)
    dest = D / source
    dest.mkdir()
    table(dest / 'support.tsv', rows)
    table(dest / 'paired.tsv', paired)
    report['tables'] = {k: sha(dest / k) for k in ['support.tsv', 'paired.tsv']}
    with (dest / 'checks.json').open('x') as f:
        json.dump(report, f, ensure_ascii=False, indent=2, allow_nan=False)
        f.write('\n')


if __name__ == '__main__':
    main(sys.argv[1])
