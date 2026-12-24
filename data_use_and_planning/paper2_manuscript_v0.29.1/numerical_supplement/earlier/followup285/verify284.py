"""Offline reviewer check of derived data for v0.28.4. Python 3.10+, stdlib only, no -O."""
from pathlib import Path
from collections import defaultdict, Counter
from statistics import mean, stdev
from math import sqrt
import csv, re, subprocess, sys
from followup_si import sections

D = Path(__file__).resolve().parent


def tab(name):
    with (D / name).open(encoding="utf-8") as f:
        yield from csv.DictReader(f, delimiter='\t')


def near(x, y):
    assert abs(float(x) - float(y)) < 1e-8, (x, y)


assert __debug__
subprocess.run([sys.executable, '-B', str(D / 'source/clock283/audit.py')], check=True)
ar = 'source/approach283/'
rows = list(tab(ar + 'origins.tsv'))
by = {r['origin'] + '_v' + r['branch'] + '_to' + r['arm']: r for r in rows}
assert len(by) == 96
frames = defaultdict(list)
nb_multi = Counter()
nb_total = Counter()
for r in tab(ar + 'frames.tsv'):
    l = frames[r['name']]
    assert int(r['ps']) == 20 * (len(l) + 1)
    ne, ix, nb = int(r['n_edges']), int(r['index']), int(r['neighborhood'])
    assert bool(ne) == bool(ix) == bool(nb)
    l.append((ix, nb))
    if ix == 3:
        arm = by[r['name']]['arm']
        nb_total[arm] += 1
        if ne > 1:
            nb_multi[arm] += 1
assert set(frames) == set(by) and all(len(f) == 1250 for f in frames.values())
assert (nb_multi['25'], nb_total['25']) == (4748, 4883)
assert (nb_multi['5'], nb_total['5']) == (5560, 5687)
for r in tab(ar + 'first.tsv'):
    key = r['mode']
    i = ['nearest', 'patch'].index(key)
    first = Counter()
    allframes = Counter()
    for name, f in frames.items():
        line = by[name]
        if line['arm'] != r['target']:
            continue
        ti = next((j for j, v in enumerate(f, 1) if v[i]), 0)
        assert int(line['first_ps'] or 0) == ti * 20
        code = f[ti - 1][i] if ti else 0
        assert line[key] == ('unlinked', 'neither', 'one', 'both')[code]
        first[code] += 1
        allframes.update(v[i] for v in f)
    assert [first[z] for z in (0, 1, 2, 3)] == [int(r[z]) for z in ['unlinked', 'neither', 'one', 'both']]
    for c, k in [(3, 'through'), (2, 'touch'), (1, 'bypass')]:
        near(allframes[c] / 600, r[k])
    near((60000 - allframes[0]) / 600, r['direct'])
waters = defaultdict(list)
for r in tab(ar + 'water_by_frame.tsv'):
    if int(r['ps']):
        waters[r['name']].append(r)
assert set(waters) == set(by)
for r in tab(ar + 'water.tsv'):
    prefix = {'nearest': 'index', 'patch': 'neighborhood', 'groups': 'group'}[r['mode']]
    x = defaultdict(list)
    for name, l in waters.items():
        assert [int(q['ps']) for q in l] == list(range(500, 25001, 500))
        x[name[:2], by[name]['arm']].append(mean(50 * (float(v[prefix + '_a']) + float(v[prefix + '_b'])) for v in l))
    assert all(len(j) == 8 for j in x.values())
    dif = [mean(x['s' + str(p), '5']) - mean(x['s' + str(p), '25']) for p in range(1, 7)]
    for k in ['5', '25']:
        near(mean(mean(l) for (_, arm), l in x.items() if arm == k), r['k' + k])
    w = stdev(dif) * 2.570581835636314 / sqrt(6)
    for k, v in zip(['delta', 'low', 'high'], [mean(dif), mean(dif) - w, mean(dif) + w]):
        near(v, r[k])

keys = {(r['column'], r['panel']): r for r in tab('qa/fig8v283/windows.tsv') if r['window'] == 'main'}
for (col, panel), r in keys.items():
    assert r['closer'] == r['one_gap' if float(r['d_gap']) < float(r['d_adj']) else 'adjacent']
    assert r['higher_sharing'] == r['one_gap' if float(r['O_gap']) > float(r['O_adj']) else 'adjacent']
    for field in ['adjacent', 'one_gap', 'peptides', 'family']:
        assert keys[col, 'a'][field] == keys[col, 'b'][field]
assert len(keys) == 68 and [sum(keys[str(i), 'a'][f] != keys[str(i), 'b'][f] for i in range(1, 35)) for f in ['closer', 'higher_sharing']] == [22, 14]

iso = list(tab('source/fig48/isomers.tsv'))
m3 = [r for r in iso if r['model'] == 'M3']
m2 = [r for r in iso if r['model'] == 'M2']
assert len(m3) == len(m2) == 34
col_map = {(r['one_three'], r['adjacent'], r['peptides']): i for i, r in enumerate(m3, 1)}
assert len(col_map) == 34
for i, (r3, r2) in enumerate(zip(m3, m2), 1):
    assert (r3['one_three'], r3['adjacent'], r3['peptides']) == (r2['one_three'], r2['adjacent'], r2['peptides'])
    assert (r3['one_three'], r3['adjacent'], r3['peptides']) == (keys[str(i), 'a']['one_gap'], keys[str(i), 'a']['adjacent'], keys[str(i), 'a']['peptides'])

si_file = D / 'supporting_information.md'
if si_file.is_file():
    si_text = si_file.read_text(encoding='utf-8')
    assert sections().strip() in si_text
    orders = []
    for tag in ('S23', 'S24'):
        body = si_text.split(f'**Table {tag}.', 1)[1].split('\n\n', 2)[1].splitlines()
        assert body[0].startswith('| Fig. 8 col. |') and len(body) == 36
        seen = []
        for row in body[2:]:
            cells = [c.strip() for c in row.strip('|').split('|')]
            cnum = int(cells[0])
            pair = re.sub(r'[†‡]', '', cells[1]).strip()
            a, b = [p.strip() for p in pair.split('−')]
            pep = cells[3].replace(',', '').strip()
            assert col_map[(a, b, pep)] == cnum
            seen.append(cnum)
        assert sorted(seen) == list(range(1, 35))
        orders.append(seen)
    assert orders[0] == orders[1]
else:
    assert sections().strip() in (D / 'S52.md').read_text(encoding='utf-8')

print("PASS: S52, 120,000 branch samples, Nearest Both multi-edge counts, 4,800 post-start water samples, six packing contrasts, Figure 8 1-34 index & sequence tracks.")
