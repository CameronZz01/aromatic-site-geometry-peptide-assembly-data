"""Retrospective H-A differences on archived small files; never read trajectories."""
import csv
import hashlib
import json
import math
import os
import statistics
from pathlib import Path

for var in 'OMP_NUM_THREADS OPENBLAS_NUM_THREADS MKL_NUM_THREADS VECLIB_MAXIMUM_THREADS'.split():
    os.environ[var]='1'
import numpy as np

D=Path(__file__).resolve().parent
Q=D.parents[2]
BASE=Q.parent/'peptide_martini/experiment_results/extension2/document_reading/paper2_derived'
P1=Q/'paper2_P1_science_readout_20261218/results'
MAN=Q/'paper2_manuscript_v0.23.3/tables'
FF=BASE/'SECOND_STAGE_DIRECT_INTERVENTIONS_20261017/FF6/SCIENCE_CLOSE_20261017'
OUT=FF/'NATIVE_SCIENCE_OUTPUT'
G1=BASE/'G1_HIGH_AOFF_R_READ_20261018'
CTRL=BASE/'ORGANIZATION_INTEGRATION_20261111/arrays_G1H/out_control'
N=1200
DEN=N*300
STUDIES=['KWW','WFD','KFF','FFK']
FIELDS={'O':'O_mean_covered_peptides','d':'distance_mean_nm','A':'residue_contact_degree_all_peptides',
        'U':'aromatic_partner_degree_all_peptides','coverage':'O_coverage_fraction'}
pins={}

def check(path,pin):
    h=hashlib.sha256(path.read_bytes()).hexdigest()
    if h!=pin:
        raise ValueError(path)
    pins[os.path.relpath(path,D)]=h

def js(path):
    return json.loads(path.read_text())

def read(path):
    with path.open() as f:
        return list(csv.DictReader(f,delimiter='\t'))

def stream(path):
    result={}
    for r in map(json.loads,path.read_text().splitlines()):
        if r['event']=='RUN_READOUT_COMPLETE':
            x=r['result']
            assert x['run'] not in result
            result[x['run']]=x
    return result

def one(rows,**key):
    found,=[r for r in rows if all(r[k]==v for k,v in key.items())]
    return found

def eq(a,b,tol=1e-9):
    assert abs(float(a)-float(b))<tol,(a,b)

def sources():
    check(FF/'ROOT_SCIENCE_ACCEPTANCE.json','064dc33f596f4775a07a2c6d1e429a2259b60be020b4a2892f2570c00021d427')
    root=js(FF/'ROOT_SCIENCE_ACCEPTANCE.json')
    assert root['status']=='ROOT_FF6_BASE_AND_H_COUNTS_SCIENTIFIC_READOUT_ACCEPTED'
    assert root['A_OFF_site_counts']=='NOT_READ_IN_THIS_SCOPE'
    hashes=root['ROOT_local_independent_arithmetic_replay']['source_sha256']
    check(FF/'READER_PACKAGE.json',root['reader_package']['sha256'])
    pkg=js(FF/'READER_PACKAGE.json')
    for k in ['ff6_science_read.py','ff6_tables.py','reuse/old_OFF_remote.py','reuse/partner_counts_helper.py']:
        check(FF/k,pkg['files'][k]['sha256'])
    check(FF/'reuse/frozen_A_readout.jsonl',hashes['A'])
    check(OUT/'readout.jsonl',hashes['H'])
    check(OUT/'tables/FF6_science_tables.json',hashes['tables'])
    check(OUT/'tables/member_pairs.tsv','133692d15a99a51976150aa33a3569cc68697c3ea2519998e7940a9cbd65d6f6')
    check(G1/'ROOT_R18_SCIENCE_ACCEPTANCE.json','0cdbc51d87edfdedf184f359193a87f4d646edf904302fc427aaec6663fa0d0f')
    old=js(G1/'ROOT_R18_SCIENCE_ACCEPTANCE.json')
    assert old['original_O_d_A_U_BS_windows_blocks_frame_digest_QC_regression']=='EXACT_ALL18'
    check(G1/'PACKAGE.json',old['source_pins']['package'])
    check(G1/'local_results/readout.jsonl',old['local_result_pins']['readout_jsonl'])
    g=js(G1/'PACKAGE.json')
    assert g['original_readout_sources']['AZ_READOUT_20261001b']['sha256']==hashes['A']
    check(G1/'old_g1_reader.py',g['files']['old_g1_reader.py']['sha256'])
    assert (G1/'old_g1_reader.py').read_bytes()==(FF/'reuse/old_OFF_remote.py').read_bytes()
    check(MAN/'network_paired.tsv','bb0c0893108e3ec18bb5230eec21d38c6970ad74859b4a3bf7a771f860dbdd2d')
    check(MAN/'network_windows.tsv','d556d8022b0f5d20d84694e01a7df77f3f13c55cc4f8ef0c3fe08bf851a82354')
    check(P1/'contrasts.tsv','539befa5bc799f12c24d989d1f6eea02da93e01f615b5fcf94ec397f3ee2b9fa')
    check(P1/'run_windows.tsv','9e25ae83e64130ccd08c2b4f7d25dd2eb2ef83a6b9f979d8b2b43e674e0099b1')

def audit_inequality():
    # Each mask represents a nonempty 2-by-2 bipartite graph of two peptides' aromatic sites.
    for mask in range(1,16):
        ends=[divmod(i,2) for i in range(4) if mask&(1<<i)]
        for side in range(2):
            assert len(ends)>=1+int(len({p[side] for p in ends})==2)

def phe_runs():
    A={k:v for k,v in stream(FF/'reuse/frozen_A_readout.jsonl').items() if v['arm']=='A'}
    H=stream(OUT/'readout.jsonl')
    R=stream(G1/'local_results/readout.jsonl')
    t=js(OUT/'tables/FF6_science_tables.json')
    pairs=read(OUT/'tables/member_pairs.tsv')
    assert (len(A),len(H),len(R))==(9,6,18)
    result={}
    for name,h in sorted(H.items()):
        seq=h['sequence']
        common=h['common_id']
        a=A[common+'_A']
        ar=R[common+'_A']
        assert common==a['common_id']==seq+'_'+h['replicate']
        assert a['site_counts']==[3,3] and a['n_molecules']==h['n_molecules']==N
        assert all(x['residue_name']=='PHE' and x['sites']==['SC1','SC2','SC3'] for x in a['aromatic_residues'])
        assert ar['exact_old_basic_regression'] and ar['base_layers']==a['layers']
        assert all(ar[k]==a[k] for k in ['frame_identity_digest','frame_result_digest','source_identity'])
        meta={'sequence':seq,'replicate':a['replicate'],'window':'primary'}
        for arm,x in [('A',a),('H',h)]:
            z=x['layers']['primary']
            assert z['start_ns']==50.5 and z['end_ns']==349.5 and z['run_mean']['n_frames']==300
            assert z['run_mean']['O_frames_with_coverage']==300
            for q,field in FIELDS.items():
                v=z['run_mean'][field]
                eq(v,statistics.fmean(b[field] for b in z['blocks']))
                item=one(t['member_pairs'],**meta,block=None,quantity=q)
                eq(v,item[arm])
                eq(v,one(pairs,**meta,block='',quantity=q)[arm])
            # C and U are all-peptide means of integer degrees; recover sums for exact arithmetic.
            for field in (FIELDS['A'],FIELDS['U']):
                v=z['run_mean'][field]*DEN
                eq(v,round(v),1e-6)
                assert round(v)%2==0
        fr=h['frame_rows']
        co=h['count_frames']
        assert len(fr)==len(co)==350
        for j,(r,c) in enumerate(zip(fr,co)):
            assert r['logical_time_ps']==c['logical_time_ps']==500+1000*j
            assert r['n_molecules']==c['n_molecules']==N and c['ordering_violation_count']==0
            I=c['site_shared_partner_count_sum']
            C=c['aromatic_residue_contact_count_sum']
            U=c['aromatic_partner_count_sum']
            assert C==2*r['residue_pair_count'] and U==2*r['molecule_pair_count']
            assert C>=U+I==c['site_partner_incidence_sum']==c['site1_partner_count_sum']+c['site2_partner_count_sum']
            eq(C/N,r[FIELDS['A']])
            eq(U/N,r[FIELDS['U']])
        for field in FIELDS.values():
            eq(statistics.fmean(r[field] for r in fr[50:]),h['layers']['primary']['run_mean'][field])
        hc=one(t['H_site_count_layers'],run=name,window='primary')['run_mean']
        total=sum(c['site_shared_partner_count_sum'] for c in co[50:])
        assert hc['valid_frames']==300 and total==hc['site_shared_partner_count_sum_over_frames']
        eq(total/DEN,hc['site_shared_partner_count_sum_all_peptide_frame_equal_mean'])
        for arm,x in [('A',a),('H',h)]:
            m=x['layers']['primary']['run_mean']
            result[x['run']]=dict(d=m[FIELDS['d']],O=m[FIELDS['O']],U=round(m[FIELDS['U']]*DEN)/DEN,
                                  C=round(m[FIELDS['A']]*DEN)/DEN,I=total/DEN if arm=='H' else None)
    return result,A

def check_control(local,A):
    # One archived A-side positive control. Do not substitute this one start for the other five.
    arm='KFF_saz1_A'
    check(CTRL/(arm+'.json'),'638a68150c3a3a7ab556a9cef8b13996ab29ae927cec5fead5e1e86b508b6614')
    meta=js(CTRL/(arm+'.json'))
    assert meta['status']=='CONTROL_EXACT' and meta['run']==arm
    assert meta['source_identity']['md.xtc']['sha256']==A[arm]['source_identity']['xtc']['sha256']
    path=CTRL/(arm+'.npz')
    check(path,meta['npz']['sha256'])
    with np.load(path) as z:
        assert np.array_equal(z['time_ps'][51:],np.arange(50500,350000,1000))
        ptr,keys=z['sk_ptr'],z['sk_key']
        C=2*np.diff(ptr[51:])/N
        n0,n1,I=[z[k][51:].astype(int) for k in ['n_site0','n_site1','n_shared']]
        U=n0+n1-I
        G=z['lcc'][51:].mean()
        assert I.shape==U.shape==(300,N)
        for j in range(300):
            e=keys[ptr[51+j]:ptr[52+j]].astype(np.int64)
            assert len(e)==len(np.unique(e))
            u,v=divmod(e,2*N)
            assert (u//2<v//2).all()
            arcs=np.unique(np.r_[u*N+v//2,v*N+u//2])
            inc=np.bincount(arcs//N,minlength=2*N)
            assert (inc[::2]==n0[j]).all() and (inc[1::2]==n1[j]).all()
            pairs,count=np.unique(arcs//(2*N)*N+arcs%N,return_counts=True)
            assert (np.bincount(pairs[count==2]//N,minlength=N)==I[j]).all()
            assert (np.bincount(np.r_[u//2,v//2],minlength=N)>=I[j]+U[j]).all()
        O=np.nanmean(np.divide(I,U,out=np.full(I.shape,np.nan),where=U>0),axis=1)
    for k,x in [('O',O),('C',C),('U',U)]:
        eq(x.mean(),local[arm][k])
    return dict(run=arm,I_A_control=float(I.mean()),G_A_control=float(G))

def merge():
    loc,A=phe_runs()
    control=check_control(loc,A)
    net=read(MAN/'network_windows.tsv')
    net_diff=read(MAN/'network_paired.tsv')
    small=read(P1/'run_windows.tsv')
    small_diff=read(P1/'contrasts.tsv')
    out=[]
    for seq in STUDIES:
        has_exact=seq in ('KWW','WFD')
        for j in ['1','2','3']:
            paired={'seq':seq,'start':j,'window':'main','lag':'1'}
            g=one(net_diff,**paired,arm='H')
            row=dict(seq=seq,start=j,N=600 if has_exact else 1200,lo_ns=50.5,hi_ns=349.5,frames=300)
            for arm in 'AH':
                v=one(net,**paired,grid='std',arm=arm)
                assert int(v['N'])==row['N'] and v['frames']=='300'
                run=v['run']
                if has_exact:
                    x=one(small,run=run,lo='50',hi='350')
                    assert x['frames']=='300' and x['arm']==arm and x['start']==j and x['seq']==seq
                    data=dict(C=None,d=float(x['d']),O=float(x['share']),I=float(x['I']),U=float(x['U']))
                    eq(x['share'],v['share'])
                    eq(x['lcc'],v['lcc'])
                else:
                    assert run==seq+'_saz'+j+'_'+arm and g['share']=='NA'
                    data=loc[run]
                    if arm=='A':
                        assert v['share']=='NA'
                    else:
                        eq(data['O'],v['share'])
                    if run==control['run']:
                        eq(v['lcc'],control['G_A_control'])
                data.update(G=float(v['lcc']),degree=float(v['degree']),closure=float(v['transitivity']))
                data['single']=None if data['I'] is None else data['U']-data['I']
                row['run_'+arm]=run
                row.update({k+'_'+arm:val for k,val in data.items()})
            for k in ('d','O','I','U','single','G','degree','closure'):
                value=row[k+'_A']
                row['delta_'+k]=None if value is None else row[k+'_H']-value
            for k,key in [('G','lcc'),('degree','degree'),('closure','transitivity')]:
                eq(row['delta_'+k],g[key])
            if has_exact:
                s=one(small_diff,seq=seq,start=j,from_k='75',to_k='0',lo='50',hi='350')
                for k,key in [('O','share'),('U','U'),('I','I'),('G','lcc'),('d','d')]:
                    eq(row['delta_'+k],s[key])
                row.update(I_A_upper=None,delta_I_lower=None,delta_single_upper=None)
            else:
                # Integer all-peptide totals; no multiplication of mean O by mean U.
                ca,ua,ih,uh=[round(row[k]*DEN) for k in ['C_A','U_A','I_H','U_H']]
                assert 0<=ca-ua<=ua
                min_di=ih-(ca-ua)
                row.update(I_A_upper=(ca-ua)/DEN,delta_I_lower=min_di/DEN,delta_single_upper=(uh-ua-min_di)/DEN)
                if row['run_A']==control['run']:
                    obs=control['I_A_control']
                    assert obs<=row['I_A_upper']
                    control.update(delta_I=ih/DEN-obs,delta_single=(uh-ua-ih)/DEN+obs)
            out.append(row)
    return out,control

def summarise(rows):
    result=[]
    for seq in STUDIES:
        a=[x for x in rows if x['seq']==seq]
        assert len(a)==3
        m=dict(seq=seq,N=a[0]['N'],starts=len(a))
        for k in ['delta_d','delta_O','delta_I','delta_U','delta_single','delta_G','delta_degree',
                  'delta_closure','delta_I_lower','delta_single_upper']:
            values=[x[k] for x in a if x[k] is not None]
            assert len(values) in (0,3)
            m[k]=statistics.fmean(values) if values else None
        for k,back,sign in [('O',None,1),('I','delta_I_lower',1),('single','delta_single_upper',-1),
                            ('G',None,-1),('U',None,-1),('closure',None,1),('d',None,-1)]:
            delta='delta_'+k
            m[k+('_up' if sign>0 else '_down')]=sum(
                sign*(x[delta] if x[delta] is not None else x[back])>0 for x in a)
        result.append(m)
    return result

def save(file,rows):
    with file.open('x') as out:
        w=csv.DictWriter(out,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader()
        for row in rows:
            w.writerow({k:('NA' if x is None else x) for k,x in row.items()})

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Checks require Python without -O')
    sources()
    audit_inequality()
    rows,ctrl=merge()
    summary=summarise(rows)
    files={'starts.tsv':rows,'means.tsv':summary,'control.tsv':[ctrl]}
    for k,v in files.items():
        save(D/k,v)
    with (D/'verification.json').open('x') as dest:
        json.dump(dict(inputs=pins,script=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),
                       outputs={k:hashlib.sha256((D/k).read_bytes()).hexdigest() for k in files},
                       H_count_frames=6*350,A_replay_windows=6,masks=15,control='one KFF_saz1_A, not all A',
                       status='historical arithmetic check only; no new MD or inference'),dest,indent=2,ensure_ascii=False)
        dest.write('\n')
    print((D/'means.tsv').read_text())
