"""Responses by sequence across the comparisons of the article."""
from pathlib import Path
import csv, statistics as st
D=Path(__file__).resolve().parent
M=D.parents[1]/'paper2_manuscript_v0.29.1'
P=M/'numerical_supplement/source'
def read(path):
    with path.open(encoding='utf-8-sig') as f:
        return list(csv.DictReader(f,delimiter='\t'))
def summarize():
    rows=[]
    def add(layer,setting,unit,x):
        assert x
        rows.append([layer,setting,unit,len(x),sum(u>0 for u in x),sum(u<0 for u in x),st.mean(x),min(x),max(x)])
    aa=read(P/'aa29/paired_start_diffs.tsv')
    for config in ['AA-C','AA-F']:
        for w in ['main','shift']:
            for crit in ['atom_0.40','atom_0.45','atom_0.50','atom_0.55','map_0.60']:
                a=[r for r in aa if (r['system'],r['config'],r['window'],r['criterion'])==('KWW/WKW',config,w,crit)]
                assert len(a)==len(set(r['start_id'] for r in a))==6
                for col in ['d_h1_shared_plus_other_pct','d_U','d_X_minus_Y_cont_pp','d_SX_minus_SY_mol']:
                    add('KWW/WKW',config+' '+w+' '+crit,col,[float(r[col]) for r in a])
    x=read(M/'source/fig25/data/pairs.tsv')
    surface=read(M/'source/surface/pairs.tsv')
    raw=read(M/'assets/data/recount_three_cutoffs.tsv')
    for seq in ('KWW','FFK','KFF','WKW','FKF','WDF'):
        op='single' if seq in ('KWW','FFK','KFF') else 'double'
        if op=='single':
            y=[r for r in x if r['size_limit']=='5%' and r['sequence']==seq and r['beads']=='adapted']
            assert len(y)==3 and {int(r['packing']) for r in y}=={1,2,3}
            add(seq,op,'post_contact_pp',[100*(float(r['kept_after'])-float(r['kept_before'])) for r in y])
        for rad in ('0.14','0.191'):
            y=[r for r in surface if (r['operation'],r['seq'],r['probe_nm'])==(op,seq,rad)]
            assert len(y)==3 and {int(r['start']) for r in y}=={1,2,3}
            for col in ('aro_self','aro_full','aro_buried','total_full','aro_share_pct'):
                add(seq,op+' '+rad,col,[float(r[col]) for r in y])
        for arm in (['H','OFF'] if op=='single' else ['OFF']):
            for cut in (.55,.60,.65):
                sel=[r for r in raw if r['seq']==seq and r['beads']=='adapted' and float(r['cutoff_nm'])==cut and r['arm'] in ('A',arm)]
                index={(r['arm'],int(r['start'])):r for r in sel}
                assert len(index)==len(sel)==6
                for col,f in [('U',1),('G',100)]:
                    add(seq,arm+' '+str(cut),col if f==1 else 'G_pp',[f*(float(index[arm,i][col])-float(index['A',i][col])) for i in (1,2,3)])
    for model in ('M2','M3'):
        for w in ['main','late']:
            for family in ('KFF','KWW'):
                y=[r for r in read(P/'aux29/chain.tsv') if r['family']==family and r['model']==model]
                assert len(y)==(16 if family=='KFF' else 8)
                add(family,model+' '+w,'U_higher_sharing_minus_other',
                    [float(r['U_'+w])*(1 if float(r['O_'+w+'_pp'])>0 else -1) for r in y])
    with (D/'scope.tsv').open('w') as f:
        t=csv.writer(f,delimiter='\t',lineterminator='\n')
        t.writerow(['system','operation','measure','n','positive','negative','mean','minimum','maximum'])
        t.writerows(rows)
if __name__=='__main__':
    summarize()
