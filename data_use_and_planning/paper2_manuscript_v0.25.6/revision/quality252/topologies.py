"""Print topology fingerprints for S24/S34; source files only, no dynamics."""
import csv
import sys
from hashlib import sha256
from pathlib import Path

base = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[3]
source = base / 'paper2_mock_review_and_literature_v0.22.2_20261207/literature/sources/scfix/sasselli_repo'
old = base / 'paper2_P1_continuation_and_packing_originals_20261217'
new = base / 'paper2_P0P1_WFD_20261219'
ff, = old.glob('bj1/*/runs/WFD_r1_A/martini_v3.0.0.itp')


def records(path, wanted):
    section = ''
    with path.open() as stream:
        for line in stream:
            row = line.split(';')[0].strip()
            if row.startswith('['):
                section = row.strip('[] ')
            elif section == wanted and row and not row.startswith('#'):
                yield row.split()


mass = {r[0]:float(r[1]) for r in records(ff,'atomtypes')}
writer = csv.writer(sys.stdout, delimiter='\t',lineterminator='\n')
writer.writerow(['set','file','sequence','terminal_BB','W_SC1','W_SC3-5','F_SC2-3','orientation_k',
                 'charge_e','WFD_mass_u','sha256'])
for label,files,n in [('ref22',source.rglob('*.itp'),35),
                      ('adapted',old.glob('bj1/*/runs/WFD_r?_[AH]/PEP_0.itp'),6),
                      ('original',new.glob('raw/experiments/*/*/native/r?_[AH]/PEP_0.itp'),6)]:
    files = sorted(files)
    assert len(files) == n
    for path in files:
        atoms = {row[0]:row for row in records(path,'atoms')}
        seq = [a[3] for a in atoms.values() if a[4]=='BB']
        termini = [a[1] for a in atoms.values() if a[4]=='BB']
        def types(res, sites):
            return ','.join(a[1] for a in atoms.values() if a[3]==res and a[4] in sites) or '-'
        w1 = types('TRP',('SC1',))
        w345 = types('TRP',('SC3','SC4','SC5'))
        f23 = types('PHE',('SC2','SC3'))
        k = []
        for d in records(path,'dihedrals'):
            if [atoms[x][4] for x in d[:4]] == ['SC1','BB','BB','SC1']:
                k.append(float(d[6]))
        charge = sum(float(a[6]) for a in atoms.values())
        name, total = path.name, 'NA'
        if label == 'ref22':
            assert not k
            if seq in (['TRP','PHE'],['PHE','TRP']) and '_opt' in name:
                assert f23=='SC4,SC4'
                assert (w1,w345)==(('SC4','SC4,SC4,SC4') if 'opt2' in name else ('TC4','TC5,TC5,TC5'))
        else:
            name = path.parent.name
            total = sum(float(a[7]) if len(a) > 7 else mass[a[1]] for a in atoms.values())
            assert k == [75 if name.endswith('_A') else 0,75]
            assert charge == -1 and w1 == 'TC4'
            assert total == (540 if label=='original' else 576)
            assert set((w345+','+f23).split(','))=={'TC5' if label=='original' else 'SC4'}
        writer.writerow([label,name,'-'.join(seq),termini[0]+','+termini[-1],w1,w345,f23,
                         ','.join(map(str,k)) or '-',charge,total,sha256(path.read_bytes()).hexdigest()])
