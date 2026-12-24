"""Extract and verify the plotted data. Args: manuscript26, wfd25-by-run TSV, event archive directory."""
import csv
import hashlib
import json
import shutil
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / 'data'
OUT.mkdir(exist_ok=True)
HASHES = {}


def trace(path, label):
    HASHES[label] = hashlib.sha256(path.read_bytes()).hexdigest()
    return path


def read(path):
    with path.open(encoding='utf-8') as f:
        return list(csv.DictReader(f, delimiter='\t'))


def save(name, rows):
    with (OUT / (name+'.tsv')).open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def partners(prev, raw):
    p = read(trace(prev/'plot23/data/figure2_packings.tsv', 'WFD box measures'))
    sites = read(trace(raw, 'WFD site counts'))
    site = {(r['model'],r['start'],r['arm']): r for r in sites
            if (r['r_nm'], r['lo'], r['hi']) == ('0.6', '50', '350')}
    assert len(site) == len(p) == 12
    for r in p:
        assert r['peptides'] == '600' and r['sequence'] == 'WFD'
        k = ('native' if r['beads']=='original' else 'adapted', r['packing'],
             {'retained':'A','removed':'H'}[r['aromatic_term']])
        s = site.pop(k)
        for a, b in zip(('one_site','sharing_pct','largest_pct','shared','site_contacts'),
                        ('one_only','O_pct','G_all_pct','I','S')):
            assert abs(float(r[a])-float(s[b])) < 1e-8
        r.update({v:s[v] for v in ('W_only','F_only','U','N_W','N_F')})
        assert abs(sum(float(r[v]) for v in ('W_only','shared','F_only'))-float(s['U'])) < 1e-10
    si = trace(prev/'supporting_information.md','SI').read_text().split('**Table S79.')[1].split('\n\n')[1]
    rows = [list(map(str.strip,l.strip('|').split('|'))) for l in si.splitlines() if l.startswith('| Main |')]
    assert len(rows)==6
    for _,bead,arm,*ref in rows:
        def means(label):
            data = [[float(r[v]) for v in ('N_W','N_F','site_contacts','shared','U','W_only','F_only')]
                    for r in p if (r['beads'],r['aromatic_term'])==(bead.lower(),label)]
            assert len(data)==3
            return np.mean(data,axis=0)
        x,y = means('retained'),means('removed')
        np.testing.assert_allclose({'75':x,'0':y,'Δ':y-x}[arm],
                                   [float(v.replace('−','-')) for v in ref],rtol=0,atol=.0005000001)
    save('partners',p)
    print('S79: 42/42 values verified; full precision retained, sites',len(sites),'->',len(p))


def meetings(prev, archive):
    selected = prev/'plot5/inputs'
    curves = read(trace(selected/'curves.tsv','Time courses'))
    pairs = read(trace(selected/'pairs.tsv','Run pairs'))
    assert (len(pairs),len(curves)) == (18,720)
    hist, audit = {}, []
    for filename, mins in [('cc5',[.05]),('cco6',[.01,.05]),('cco10',[.05]),('cc10',[.1])]:
        with np.load(trace(archive/(filename+'.npz'), filename), allow_pickle=False) as z:
            boxes, ib, c, frac, links = (z[f] for f in ('boxes','contact_box','contact','together','links'))
            for i,box in enumerate(boxes):
                bead,n,seq,arm,start = box.split('|')
                if arm not in ('unmodified','aromatic term') or seq not in ('WFD','KWW','KFF','FFK'):
                    continue
                if n != ('600' if seq in ('WFD','KWW') else '1200'):
                    continue
                if filename!='cc5' and seq!='WFD':
                    continue
                for low in mins:
                    eligible = (ib==i) & (c[:,3]>10) & (c[:,1]>=low-1e-8)
                    ix = eligible & np.isfinite(frac[:,19])
                    assert np.isfinite(frac[ix,:20]).all()
                    audit.append(dict(archive=filename,beads=bead,peptides=n,sequence=seq,change=arm,
                                      packing=start,min_size=round(int(n)*low),
                                      contacts=int(eligible.sum()),complete=int(ix.sum())))
                    hist[filename,round(int(n)*low),box] = (frac[ix,:20],links[ix,:20],c[ix])
    save('event_counts',audit)
    for bead in ('original','adapted'):
        for arm in ('unmodified','aromatic term'):
            for j in range(1,4):
                name = f'{bead}|600|WFD|{arm}|{j}'
                h6 = hist['cco6',30,name][0]
                np.testing.assert_allclose(h6,hist['cco10',30,name][0])
                if bead=='adapted':
                    np.testing.assert_allclose(h6,hist['cc5',30,name][0])
                elif arm=='unmodified':
                    assert len(h6)==0
    for r in pairs:
        assert (r['gap_ns'],r['follow_ns'],r['change']) == ('10','20','aromatic term')
        f = 'cc5' if r['size_limit']=='5%' else 'cco6'
        for arm,tag in [('unmodified','before'),('aromatic term','after')]:
            name = '|'.join((r['beads'],r['peptides'],r['sequence'],arm,r['packing']))
            n = int(r['peptides'])//20 if f=='cc5' else 6
            arr = hist[f,n,name][0]
            assert len(arr)==int(r['followed_'+tag])
            assert abs(arr.mean()-float(r['kept_'+tag])) < 1e-10
            group = [s for s in curves if s['change']==arm and all(s[k]==r[k] for k in
                     ('size_limit','beads','peptides','sequence','packing'))]
            assert [int(q['ns_after_contact']) for q in group]==list(range(20))
            np.testing.assert_allclose(arr.mean(0),[float(q['together']) for q in group],atol=1e-10,rtol=0)
    save('curves',curves)
    save('pairs',pairs)
    shots = json.loads(trace(selected/'contacts.json','Snapshot links').read_text())
    assert len(shots)==6
    for arm, label, count in [('unmodified','retained',14),('aromatic term','removed',25)]:
        sets = [hist['cc10',60,f'adapted|600|WFD|{arm}|{j}'] for j in range(1,4)]
        ns = np.concatenate([q[2][:,0] for q in sets])
        paths = np.vstack([q[1] for q in sets])
        pack = np.repeat([1,2,3],[len(q[0]) for q in sets])
        assert len(ns)==count and np.isfinite(paths).all()
        tr = np.log1p(paths)
        i = np.argmin(np.sum((tr-np.median(tr,axis=0))**2,axis=1))
        for s in shots:
            if s['condition']!=label:
                continue
            t = s['ns_after_contact']
            assert s['packing']==pack[i] and s['time_ns']==ns[i]+t
            assert s['links']==paths[i,t] and min(s['peptides'])>=60
            fn = f'contact_{label}_{t}.png'
            shutil.copyfile(trace(selected/fn,fn),OUT/fn)
    (OUT/'contacts.json').write_text(json.dumps(shots,indent=2)+'\n')
    print('36 runs, 720 lags, 18 matched pairs; ≥30 via two arrays; both snapshot selections checked.')


if __name__=='__main__':
    prev,raw,archive = map(Path,sys.argv[1:])
    partners(prev,raw)
    meetings(prev,archive)
    (OUT/'sha256.json').write_text(json.dumps(HASHES,indent=2)+'\n')
