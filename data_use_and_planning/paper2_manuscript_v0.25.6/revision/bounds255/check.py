"""Recompute S68a from separate arm means. No simulation or trajectory input."""
from decimal import Decimal as D, ROUND_HALF_UP, ROUND_DOWN
from pathlib import Path
import csv
import hashlib
import sys

out = Path(__file__).resolve().parent
rev = out.parent
src = rev / 'new_si/data/sequences.tsv'
si = (rev / 'si_tables_S66_S88.md').read_text(encoding='utf-8')
with src.open(encoding='utf-8') as f:
    rows = list(csv.DictReader(f, delimiter='\t'))
seqs = ('KWW', 'WFD', 'KFF', 'FFK')
assert [(r['seq'],int(r['start'])) for r in rows] == [(s,p) for s in seqs for p in (1,2,3)]

def show(x, places=3, mark=''):
    v = x.quantize(D(1).scaleb(-places), rounding=ROUND_DOWN if mark else ROUND_HALF_UP)
    if mark:
        assert (mark=='≥' and 0<v<=x) or (mark=='≤' and x<=v<0)
    return mark + format(v,'+f').replace('-', '−')

def display(seq, vector):
    bound = seq in ('KFF','FFK')
    di, ds, dg = vector
    return [show(di,mark='≥' if bound else ''), show(ds,mark='≤' if bound else ''), show(dg,2)]

md = [
    '**Table S68a. Paired responses by packing for the adapted models in Table S68.** Each row compares removal with retention of the adjacent aromatic orientation term (50.5–349.5 ns). Partner counts include all peptides, including those without aromatic contacts. For KFF and FFK, ≥ denotes a lower bound on the gain in shared partners and ≤ an upper bound on the change in partners touching just one focal site. Δ*G* uses the all-bead graph. WFD repeats the adapted rows of Table S67.',
    '',
    '| Sequence | Packing | Δ*I* | Δ(*U*−*I*) | Δ*G* (pp) |',
    '|---|---:|---:|---:|---:|'
]
group = {s: [] for s in seqs}
audit = ['sequence\tpacking\tdenominator\tI_A_or_upper\tI_H\tU_A\tU_H\tG_A_count\tG_H_count\tbound\tchange_I_num\tchange_single_num\tchange_G_num']
resid = []
errors = []
for r in rows:
    s,p = r['seq'],r['start']
    n = int(r['N'])
    assert n == (600 if s in ('KWW','WFD') else 1200)
    assert (r['lo_ns'],r['hi_ns'],r['frames']) == ('50.5','349.5','300')
    # All means have exactly N*300 peptide–frame observations. Recover unique
    # integer numerators, rejecting values off their physical grid.
    den = n * 300
    def count(field):
        x = D(r[field])*den
        resid.append(abs(x-round(x)))
        assert resid[-1] < D('0.00001')
        return round(x)
    ua,uh,ih,ga,gh = map(count,('U_A','U_H','I_H','G_A','G_H'))
    limited = s in ('KFF','FFK')
    assert (r['I_A']=='NA') == limited
    ia = count('C_A') - ua if limited else count('I_A')
    assert 0 <= ia <= ua and 0 <= ih <= uh and 0 < ga <= den and 0 < gh <= den
    di,ds,dg = ih-ia,(uh-ih)-(ua-ia),gh-ga
    assert di+ds==uh-ua and di>0 and ds<0 and dg<0
    v = (D(di)/den, D(ds)/den, D(dg*100)/den)
    fields = ('delta_I_lower','delta_single_upper','delta_G') if limited else ('delta_I','delta_single','delta_G')
    errors.extend(abs(x-D(r[k])*scale) for x,k,scale in zip(v,fields,(1,1,100)))
    group[s].append(v)
    md.append('| ' + ' | '.join([s,p,*display(s,v)]) + ' |')
    audit.append('\t'.join(map(str,[s,p,den,ia,ih,ua,uh,ga,gh,limited,di,ds,dg])))
assert max(errors)<D('0.000000001')
s68 = si.split('**Table S68.')[1].split('\n\n')[1].splitlines()[2:]
assert len(s68)==4
for s, printed in zip(seqs,s68):
    means = tuple(sum(t)/3 for t in zip(*group[s]))
    cols = [x.strip() for x in printed.strip('|').split('|')]
    assert cols[0] == s and display(s,means)==[cols[3],cols[4],cols[6]]
text = '\n'.join(md)+'\n'
details = '\n'.join(audit)+'\n'
if sys.argv[1:] == ['--table']:
    print(text,end='')
elif sys.argv[1:] == ['--audit']:
    print(details,end='')
else:
    assert (out/'S68a.md').read_text(encoding='utf-8') == text
    assert (out/'counts.tsv').read_text(encoding='utf-8') == details
    if '--merged' in sys.argv:
        assert si.count(text.strip()) == 1
    print('source SHA256', hashlib.sha256(src.read_bytes()).hexdigest())
    print('12 paired packings; 36 changes; 12 mean cells cross-checked against S68')
    print('max integer-grid deviation:', max(resid))
    print('max difference vs frozen deltas (partner units or pp):',max(errors))
    print('PASS')
