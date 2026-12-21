"""Recalculate the numerical rows of Tables S66-S75 from the bundled data."""
import csv
import re
import sys
from math import isclose, sqrt, trunc
from pathlib import Path
from statistics import mean, median, stdev

ROOT = Path(__file__).resolve().parent
DATA = ROOT / 'data'
if not __debug__:
    raise RuntimeError('Run without -O so that all checks are active.')


def read(key):
    with (DATA / (key + '.tsv')).open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def select(rows, **keys):
    return [r for r in rows if all(r[k] == str(v) for k, v in keys.items())]


def one(rows, **keys):
    row, = select(rows, **keys)
    return row


def avg(rows, field):
    return mean(float(r[field]) for r in rows)


def total(rows, field):
    return sum(int(r[field] or 0) for r in rows)


def ci(values, critical=2.570581835636305):
    assert len(values) == 6
    m = mean(values)
    e = critical * stdev(values) / sqrt(6)
    return [m, m-e, m+e]


def paired(rows, key, group, first, second, field, scale=100):
    # Order by the pairing key, never by the observed measurement.
    def contrast(unit):
        a, b = [select(rows, **{key: unit, group: x}) for x in (first, second)]
        assert len(a) == len(b) > 0
        return scale * (avg(a, field) - avg(b, field))
    return [contrast(u) for u in sorted({r[key] for r in rows})]


source = Path(sys.argv[1]) if len(sys.argv) == 2 else ROOT.parent / 'si_tables_S66_S88.md'
text = source.read_text(encoding='utf-8')
tables = {}
for number, body in re.findall(r'\*\*Table S(\d+)\..*?\n\n((?:\|[^\n]*\n)+)', text):
    if not 66 <= int(number) <= 75:
        continue
    assert int(number) not in tables
    lines = body.strip().splitlines()[2:]
    tables[int(number)] = [[c.strip() for c in line.strip('|').split('|')] for line in lines]

assert list(tables) == list(range(66, 76))
seen = set()


def verify(table, index, skip, values):
    cells = tables[table][index][skip:]
    numbers = re.findall(r'[+−-]?\d+(?:\.\d+)?', ' '.join(cells).replace(',', ''))
    assert len(numbers) == len(values), (table, index, numbers, values)
    for label, v in zip(numbers, values):
        digits = len(label.partition('.')[2])
        tolerance = .5 * 10**(-digits) + 1e-10 if digits else 1e-10
        assert abs(float(label.replace('−', '-')) - v) < tolerance, (table, index, label, v)
    seen.add((table, index))


# WFD, three reused packings. Verify responses before rounding.
windows = read('assignments')
minim = read('minimization')
assert len(minim) == 6 and total(minim, 'em_warn') == 14
for index, model in enumerate(('original', 'adapted')):
    runs = select(windows, model=model, frames=300, r_nm=0.6)
    assert len(runs) == 6
    for i, arm in enumerate('AH'):
        rows = select(runs, arm=arm)
        verify(66, 2*index+i, 1, [75 if i == 0 else 0, avg(rows, 'd_nm'),
               *[100*avg(rows, f) for f in ('noarom', 'O', 'G')], avg(rows, 'I'), avg(rows, 'U')])
    values = [paired(runs, 'start', 'arm', 'H', 'A', f, 100 if f in ('O', 'G') else 1)
              for f in ('O', 'G', 'I', 'U')]
    values.insert(3, [u-i for i, u in zip(values[2], values[3])])
    for i, row in enumerate(zip(*values)):
        verify(67, 4*index+i, 1, [i+1, *row])
    verify(67, 4*index+3, 2, list(map(mean, values)))
    assert min(values[0]) > 0
    assert min(values[1]) > 0 if index == 0 else max(values[1]) < 0

for cutoff in (0.55, 0.6, 0.65):
    runs = select(windows, model='original', frames=300, r_nm=cutoff)
    for field in ('O', 'G'):
        assert min(paired(runs, 'start', 'arm', 'H', 'A', field)) > 0

sequences = read('sequences')
for i, seq in enumerate(('KWW', 'WFD', 'KFF', 'FFK')):
    rows = select(sequences, seq=seq)
    assert len(rows) == 3
    for r in rows:
        for f in ('U', 'O', 'G', 'degree', 'closure'):
            assert isclose(float(r['delta_'+f]), float(r[f+'_H'])-float(r[f+'_A']), abs_tol=1e-9)
        if i >= 2:
            bound = float(r['I_H']) - (float(r['C_A']) - float(r['U_A']))
            assert r['I_A'] == 'NA' and isclose(bound, float(r['delta_I_lower']))
            assert isclose(float(r['delta_single_upper']), float(r['delta_U'])-bound)
    if i >= 2:
        assert '≥' in tables[68][i][3] and '≤' in tables[68][i][4]
        shared, single = [trunc(1000*avg(rows, f))/1000 for f in ('delta_I_lower', 'delta_single_upper')]
    else:
        shared = avg(rows, 'delta_I')
        single = avg(rows, 'delta_U')-shared
    verify(68, i, 1, [int(rows[0]['N']), 100*avg(rows,'delta_O'), shared, single,
           avg(rows,'delta_U'), 100*avg(rows,'delta_G'), avg(rows,'delta_degree'),
           100*avg(rows,'delta_closure')])

# Four settings per new packing.
runs = read('crossed')
assert len(runs) == 24 and total(runs, 'm') == 617
assert total(read('geometry'), 'em_warn') == 54
assert all(float(r['d_hist_intersection']) >= .75 and float(r['phi_tv']) >= .10
           and abs(float(r['d_mean_k25_minus_k5_nm'])) <= .012 for r in read('distributions'))
blocks = read('blocks')
for r in runs:
    assert int(r['m']) >= 8 and int(r['onset_frames']) >= 2
    assert isclose(float(r['C']), int(r['yes'])/int(r['m']))
    for f in ('O','G','U_all','I_all'):
        assert isclose(avg(select(blocks,arm=r['arm']), f), float(r[f]))
for i, (k, band) in enumerate(((5,'N'), (5,'F'), (25,'N'), (25,'F'))):
    rows = select(runs, k=k, band=band)
    assert len(rows) == 6
    verify(69, i, 0, [k, .8 if band == 'N' else .95, avg(rows,'d_nm_300'),
           *[100*avg(rows, f) for f in ('phi30_300', 'O', 'G', 'W', 'C')]])


def differences(f):
    scale = 100 if f in ('O','G','W','C','closure','second') else 1
    a, b = [paired(select(runs, k=k), 'start', 'band', 'N', 'F', f, scale) for k in (5,25)]
    n, far = [paired(select(runs, band=x), 'start', 'k', 5, 25, f, scale) for x in 'NF']
    return {'mean_D': [(x+y)/2 for x,y in zip(a,b)], 'D5': a, 'D25': b,
            'RN': n, 'RF': far, 'interaction': [x-y for x,y in zip(a,b)]}


for row in read('contrasts'):
    values = differences(row['metric'])[row['contrast']]
    for x, f in zip(values + ci(values), ['s'+str(i) for i in range(1,7)] + ['mean','lo','hi']):
        assert isclose(x, float(row[f]), abs_tol=1e-8), (row['metric'], row['contrast'], x, row[f])
for i, key in enumerate(differences('O')):
    verify(70, i, 1, ci(differences('O')[key])+ci(differences('G')[key]))

old = read('contact_reference')
for r in old:
    r['C'] = (int(r['all_RR']) + int(r['mixed'])) / int(r['onset_groups'])
scales = {'W': abs(avg(read('water_reference'), 'pct_water')),
          'C': abs(mean(paired(old,'start','k',5,25,'C')))}
for r in read('residual'):
    f = r['metric']
    m, low, high = ci(differences(f)[r['contrast']], 3.8100047)
    limit = scales[f]/int(r['divisor'])
    assert isclose(limit, float(r['delta']))
    assert isclose(low, float(r['bonf_lo']), abs_tol=1e-6)
    assert isclose(high, float(r['bonf_hi']), abs_tol=1e-6)
    assert r['decision'] == ('large_negative' if high < -limit else 'undecided')
for i, band in enumerate('NF'):
    values = [.8 if i == 0 else .95]
    for f in ('W','C'):
        values.extend(ci(differences(f)['R'+band],3.8100047))
    for k in (5,25):
        rows = select(runs, k=k, band=band)
        values.extend([total(rows,'yes'), total(rows,'m')])
    verify(71, i, 0, values)

enc = select(read('outcomes'),scope='main')
assert [total(enc,f) for f in ('total_component_pairs','near','none','no_RR','has_RR','single')] == [10386,418,360,15,43,30]
fine = [r for r in read('encounters') if float(r['d_nm']) <= .8]
assert len(fine) == 30 and all(len(r['any_bits']) == len(r['original_bits']) == 251 for r in fine)
for i, rows in enumerate((select(fine,status='has_RR'), select(fine,status='no_RR'), fine)):
    values = [len(rows)]
    for sample in (slice(-1,None), slice(None,None,50), slice(None)):
        for key in ('any_bits','original_bits'):
            values.append(sum('0' not in r[key][sample] for r in rows))
    verify(72, i, 1, values)
br = select(read('bridges'), minimum=8, aa_current='all')
assert [total(br, f) for f in ('records','next_qualified','next_smaller_bridge','next_nonbridge','next_absent')] == [710,125,2,230,353]

# Passage is already in percent. Reuse declared frame and pose sets.
access = select(read('access'), window='all')
for r in access:
    start, k, r['band'] = r['arm'].split('_')
    r.update(start=start, k=k[1:])
    assert isclose(float(r['S'])-float(r['A']), float(r['E']))
for i, (probe, band) in enumerate((('bead','N'),('bead','F'),('WFD','N'),('WFD','F'))):
    for cut in (0.35,0.45,0.4):
        rows = select(access, probe=probe, band=band, cut_nm=cut)
        s,e,a = [paired(rows, 'start','k',5,25,f,1) for f in 'SEA']
        assert min(s)>0 and max(a)<0
    verify(73, i, 1, [.8 if band == 'N' else .95, avg(select(rows,k=25),'A'),
           avg(select(rows,k=5),'A'), mean(s), mean(e), *ci(a)])
for r in read('placement'):
    if r['metric'] in ('S','A'):
        assert int(r['neg']) == (0 if r['metric'] == 'S' else 6)

# The design is balanced: averaging within each packing gives equal weight
# to its two initializations, two source coefficients and two targets.
states = read('starts')
runs = read('branches')
assert len(states) == 24 and len(runs) == 96 and total(runs,'t0_direct') == 0
assert len(set(r['seed'] for r in runs)) == 48
flip = neg = pos = 0
for s in states:
    assert s['same_members'] == '1' and int(s['trr_n2']) >= 60 and float(s['trr_min_nm']) <= .8
    rows = select(runs, mother=s['arm'])
    assert len(rows) == 4 and all(r['ps']==s['t_ps'] and r['frames']=='1250' for r in rows)
    for v in (1,2):
        a,b = [one(rows,v=v,target=k) for k in (5,25)]
        assert a['seed'] == b['seed'] and float(a['w_ab']) < float(b['w_ab'])
    x,y = paired(rows, 'v','target',5,25,'occupancy')
    flip += x*y<0
    neg += max(x,y)<0
    pos += min(x,y)>0
assert (flip,neg,pos) == (13,9,2)
windows = read('intervals')
subsets = [runs, select(runs,source=5), select(runs,source=25),
           select(runs,band='N'), select(runs,band='F'), select(windows,window='first'),
           select(windows,window='later'), runs]
for i, rows in enumerate(subsets):
    f = 'w_ab' if i == 7 else 'occupancy'
    levels = [100*avg(select(rows,target=k),f) for k in (5,25)]
    verify(74, i, 1, levels+ci(paired(rows,'start','target',5,25,f)))
events = []
for k in (5,25):
    rows = select(runs,target=k)
    hits = select(rows,reached=1)
    follow = select(hits,complete5=1)
    events.append([[len(hits),len(rows)], [total(rows,'reached_two'),len(rows)],
                   [median(int(r['first_ps']) for r in hits)/1000],
                   [total(hits,'first_rr'),len(hits)],
                   [total(rows,'arom_frames'),total(rows,'occupied')],
                   [total(rows,'arom_frames'),total(rows,'frames')],
                   [total(follow,'end5_first'),len(follow)],
                   [total(follow,'every5_first'),len(follow)]])
for i, (a,b) in enumerate(zip(*events)):
    verify(75, i, 1, a+b)
assert len(seen) == sum(map(len,tables.values()))
print(f'{source.name}: checked {len(seen)} numerical rows in Tables S66–S75; packing-level intervals and denominators agree.')
