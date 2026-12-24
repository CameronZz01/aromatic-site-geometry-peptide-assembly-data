"""S52: retrospective checks from the two small, local WFD data sets."""
import csv
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

SOURCE = Path(__file__).resolve().parent / 'source'


def read(name):
    with (SOURCE / name).open(encoding='utf-8', newline='') as stream:
        return list(csv.DictReader(stream, delimiter='\t'))


def fmt(value, digits=2, signed=False):
    x = Decimal(str(value)).quantize(Decimal(1).scaleb(-digits), rounding=ROUND_HALF_UP)
    return format(x, '+f' if signed else 'f').replace('-', '−')


def table(title, columns, rows):
    def line(values):
        assert len(values) == len(columns)
        return '| ' + ' | '.join(map(str, values)) + ' |'

    lines = [line(columns), line(['---'] + ['---:'] * (len(columns) - 1))]
    return '**Table ' + title + '\n\n' + '\n'.join(lines + [line(r) for r in rows])


def clocks():
    firsts = read('approach283/origins.tsv')
    starts = set(q['origin'] for q in firsts)
    assert len(starts)==24 and len(firsts)==96 and sum(bool(q['first_ps']) for q in firsts)==86
    assert len({q['origin'] for q in firsts if q['first_ps']})==24
    assert [len({q['origin'] for q in firsts if q[key]=='both'}) for key in ['nearest','patch']]==[9,13]
    pairs = read('clock283/pairs.tsv')
    data = {(r['nm'], r['packing']): r for r in pairs if r['clock'] == 'start'}
    keys = [(d, str(i)) for d in ('0.95', '0.80') for i in range(1, 7)]
    assert len(pairs) == 24 and sorted(data) == sorted(keys)
    rows = []
    for d, p in keys:
        r = data[d, p]
        assert (r['pct'], r['frames'], r['last_testable_ns']) == ('95', '20', '330.5')
        times = []
        for k in ('25', '5'):
            t, c = r[f'T{k}_ns'], r[f'confirm{k}_ns']
            if t:
                assert 50.5 <= float(t) <= 330.5 and float(c) == float(t) + 19
            else:
                assert not c
            times.append(t or '—')
        assert abs(float(r['G5_pct']) - float(r['G25_pct']) - float(r['dG_pp'])) < 2e-8
        rows.append([d, p, *times, fmt(r['G25_pct']), fmt(r['G5_pct']), fmt(r['dG_pp'], signed=True)])

    early, late = data['0.95', '5'], data['0.80', '6']
    assert early['neither_n'] == '116' and early['dT_ns'] == '-110.0'
    assert late['T25_ns'] and not late['T5_ns'] and float(late['dG_pp']) > 0
    variants = read('clock283/sensitivity.tsv')
    for pct, gap in [('90', -1), ('95', -110), ('99', -16)]:
        subset = [r for r in variants if (r['nm'], r['packing'], r['pct']) == ('0.95', '5', pct)]
        assert sorted(r['frames'] for r in subset) == ['10', '20', '50']
        assert all(float(r['dT_ns']) == gap for r in subset)
    assert sum(r['order5'] == 'open' for r in data.values()) == 3
    assert all(float(data['0.95', str(i)]['dG_pp']) < 0 for i in range(1, 7))
    before = fmt(early['neither_pp'], 3, True)
    rest = fmt(Decimal(early['dG_pp']) - Decimal(early['neither_pp']), 3, True)

    return [
        '### When did the largest cluster first contain nearly all peptides?',
        'A smaller mean largest-cluster fraction did not always imply a later start to the first sustained large cluster. We applied the criterion from Section S46 to the restrained WFD runs in Table S112. The same six independent packings supplied both Trp–Phe coefficients at each target separation.',
        table('S113. First sustained large cluster and mean largest-cluster fraction in restrained WFD.** Parentheses give k in kJ/mol. T (ns) marks the first of 20 consecutive snapshots, 1 ns apart, each with at least 570 of 600 peptides in the largest cluster. Confirmation came 19 ns later, making 330.5 ns the last observable start. A dash indicates right censoring: no qualifying stretch was complete by 349.5 ns. G (%) averages all 300 snapshots from 50.5 to 349.5 ns in each run, including those without a qualifying stretch. ΔG is G(5) minus G(25) before rounding.',
              ['Target (nm)', 'Pack', 'T(25)', 'T(5)', 'G(25)', 'G(5)', 'ΔG (pp)'], rows),
        f'At 0.95 nm the weaker torsion lowered mean G in all six packings. In packing 5, however, the qualifying stretch began 110 ns earlier. The 116 snapshots before either stretch contributed {before} pp to ΔG and the remaining snapshots contributed {rest} pp, each sum divided by 300. The lead was 1, 110 and 16 ns at thresholds of 90%, 95% and 99%, respectively, for each required length of 10, 20 or 50 snapshots.',
        f'In packing 6 at 0.80 nm, only the box with the stronger torsion met the criterion, yet mean G was {fmt(late["dG_pp"])} pp higher with the weaker torsion. When only one box qualified, the time difference remained unknown. In three pairs neither box qualified, so their times could not be ranked.'
    ]


def interfaces():
    first = read('approach283/first.tsv')
    water = read('approach283/water.tsv')
    links = {(r['mode'], r['target']): r for r in first}
    w = {r['mode']: r for r in water}
    assert len(first) == len(links) == 4 and len(water) == len(w) == 3
    sizes = [int(r[f]) for r in read('approach283/keys.tsv') for f in ('na', 'nb')]
    assert len(sizes) == 48 and min(sizes) == 1 and max(sizes) == 8
    rows, totals = [], {}
    for mode, label in (('nearest', 'Nearest'), ('patch', 'Patch')):
        both = linked = 0
        for k, ever, samples in [('25', 47, 25550), ('5', 39, 17028)]:
            r = links[mode, k]
            counts = [int(r[f]) for f in ('both', 'one', 'neither', 'unlinked')]
            parts = [float(r[f]) for f in ('through', 'touch', 'bypass', 'direct')]
            assert min(counts) >= 0 and sum(counts) == 48 and sum(counts[:3]) == ever
            assert abs(sum(parts[:3]) - parts[3]) < 1e-8
            assert abs(parts[3] - 100 * samples / (48 * 1250)) < 1e-8  # Table S75
            both += counts[0]
            linked += ever
            rows.append([label, k, *counts, *(fmt(x, 1) for x in parts)])
        assert linked == 86
        totals[mode] = both

    def estimate(mode):
        r = w[mode]
        assert abs(float(r['k5']) - float(r['k25']) - float(r['delta'])) < 1e-8
        assert float(r['low']) <= float(r['delta']) <= float(r['high'])
        d, lo, hi = (fmt(r[key], signed=True) for key in ('delta', 'low', 'high'))
        return f'{d} pp [{lo}, {hi}]'

    assert estimate('groups') == '−5.89 pp [−6.41, −5.38]'  # Table S74
    nb_stats = {}
    for k in ('25', '5'):
        nb_tot = nb_multi = 0
        for fr in read('approach283/frames.tsv'):
            if fr['name'].endswith('_to' + k) and int(fr['index']) == 3:
                nb_tot += 1
                if int(fr['n_edges']) > 1:
                    nb_multi += 1
        nb_stats[k] = (nb_multi, nb_tot)
    assert nb_stats == {'25': (4748, 4883), '5': (5560, 5687)}
    nb25_pct = fmt(100 * nb_stats['25'][0] / nb_stats['25'][1], 1)
    nb5_pct = fmt(100 * nb_stats['5'][0] / nb_stats['5'][1], 1)
    return [
        '### Did the initially closest peptides form the first direct link?',
        'We returned to the 24 starting configurations in Section S39. In each, we marked the two peptides carrying the closest pair of physical beads across the two groups (Nearest), using minimum-image distances in the full-precision starting coordinates. We also marked a wider patch on each side: all peptides with a bead within 1.00 nm of any bead in the opposite group (1–8 peptides per side). We kept these selections and the two original membership lists fixed across both initialisations and both branch coefficients.',
        'The compressed coordinates gave identical initial selections in all 24 cases. At each sampled time we checked all direct links between the two lists. We scored Both if any link joined two marked peptides, One if no such link existed but a link involved one marked peptide, and Neither if all links avoided the marked peptides. Each linked frame contributed to just one category.',
        table('S114. Location of direct links at first detection and over the full 25 ns in WFD.** Counts classify 48 branches per k (kJ/mol) by their first directly linked frame or by absence of a link (Never). Percentages use all 1,250 samples per branch (20 ps to 25 ns, every 20 ps), including branches that never linked. We classified each frame anew. The three linked categories sum to total direct-link occupancy (Any) before rounding. Both selections use the same branches.',
              ['Selection', 'k', 'Both', 'One', 'Neither', 'Never', 'Both (%)', 'One (%)', 'Neither (%)', 'Any (%)'], rows),
        f'Of the 86 branches in which the groups linked, {totals["nearest"]} had a direct link between the initially closest peptides in the first linked frame. Expanding the selection to the two patches raised this count to {totals["patch"]}.',
        'Each of the 24 configurations gave at least one linked branch. The first link involved the nearest pair in at least one branch for nine configurations and joined the two patches for 13. These are repeated paths from the same starting groups, not independent encounters.',
        f'Among snapshots in which the initially closest pair itself formed a direct link (Nearest Both: 4,883 snapshots at k = 25 and 5,687 at k = 5), at least one other cross-group direct link was simultaneously present in {nb25_pct}% (k = 25) and {nb5_pct}% (k = 5) of those snapshots; these proportions use only Nearest Both snapshots as their denominator, not all connected snapshots.',
        'We measured the fraction of the eight aromatic beads per peptide within 0.60 nm of water every 0.5 ns from 0.5 to 25 ns. We weighted the two sides equally and retained all branches. As in Section S39, we took paired differences (5 minus 25), averaged the two initialisations and then the four source settings within each packing.',
        f'Mean differences in water proximity [individual 95% paired t intervals over six packings] were {estimate("nearest")} for the nearest peptides, {estimate("patch")} for the patches and {estimate("groups")} for the two full groups. These averages include observations after direct links formed.'
    ]


def sections() -> str:
    heading = '## S52. Retrospective checks on cluster growth and the location of direct links in WFD'
    return '\n\n'.join([heading, *clocks(), *interfaces()]) + '\n'
