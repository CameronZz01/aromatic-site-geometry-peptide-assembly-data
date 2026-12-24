"""Check counts, units, contrasts and paired equal-weight means by reading the tables back."""
import csv
import hashlib
import json
import math
from pathlib import Path

D = Path(__file__).resolve().parent


def read(path):
    with path.open() as f:
        return list(csv.DictReader(f, delimiter='\t'))


def close(a, b):
    return (math.isnan(a) and math.isnan(b)) or math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-12)


def check(source):
    d = D / source
    audit = json.loads((d/'checks.json').read_text())
    if len(audit['runs']) != 12:
        raise ValueError('run count')
    for base, key in ((D, 'plans'), (D, 'code'), (d, 'tables')):
        for name, expected in audit[key].items():
            if hashlib.sha256((base/name).read_bytes()).hexdigest() != expected:
                raise ValueError(name)
    counts = read(d/'support.tsv')
    paired = read(d/'paired.tsv')
    index = {}
    roles = 'noedge edge bridge nonbridge bridge8 triangle'.split()
    wins = ['50-350'] if source == 'early' else ['350-500', '500-700']
    for r in counts:
        key = r['seq'], r['window'], r['arm'], r['group'], r['start']
        n = int(r['arom'])
        e = int(r['edge'])
        if n != e+int(r['noedge']) or e != int(r['bridge'])+int(r['nonbridge']):
            raise ValueError(key)
        for metric in roles:
            k = int(r[metric])
            denom = n if metric in ('edge', 'noedge') else e
            frac = k/denom if denom else math.nan
            val = r[metric+'_fraction']
            if not close(math.nan if val == 'NA' else float(val), frac):
                raise ValueError((key, metric))
            if not (int(r[metric+'_pairs']) <= k <= denom and int(r[metric+'_frames']) <= min(k, int(r['frames']))):
                raise ValueError((key, metric))
            index[*key, metric] = 100*frac
    seen = set()
    for r in paired:
        seq, win, metric, group, start = (r[k] for k in ('seq','window','metric','group','start'))
        seen.add((seq, win, metric, group, start))
        vals = {}
        for arm in 'AH':
            per_start = []
            for i in (('1','2','3') if start == 'mean3' else (start,)):
                a, b = (index[seq, win, arm, g, i, metric] for g in ('shared','unshared'))
                per_start.append({'shared': a, 'unshared': b, 'shared_minus_unshared': a-b}[group])
            vals[arm] = sum(per_start)/len(per_start)
        vals['H_minus_A_pp'] = vals['H'] - vals['A']
        for name, val in vals.items():
            if not close(val, math.nan if r[name] == 'NA' else float(r[name])):
                raise ValueError((r, name, val))
    if not (len(index) == 144*len(wins) and len(seen) == 128*len(wins)):
        raise ValueError(source)
    print(source, len(counts), 'support rows,', len(seen), 'paired rows verified')


if __name__ == '__main__':
    check('late')
    check('early')
