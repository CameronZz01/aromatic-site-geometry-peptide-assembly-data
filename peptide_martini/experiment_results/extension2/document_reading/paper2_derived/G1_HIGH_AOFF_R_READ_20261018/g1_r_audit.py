#!/usr/bin/env python3
"""Independent integer-intersection replay of G1 R summaries; no graph/MD."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
import g1_r_read as reader

def endpoint_window(ku,ks,times):
    """Alternative implementation: integer intersections, not frozen searchsorted/runs."""
    n=1200;lags=(1,3,10,30,100);strata=(('1-4',1,4),('5-8',5,8),('9-12',9,12),('>=13',13,None))
    missing={'R':'no_peptide_with_initial_partner_at_any_start','C_grid':'no_peptide_with_initial_partner_at_any_start','R_shared':'no_peptide_with_initial_shared_partner_at_any_start','stratum':'no_peptide_in_this_stratum_at_any_start'}
    def acc():return [[],0,0,0]
    def add(a,num,den,sel):
        if np.any(sel):a[0].append(float(np.mean(num[sel]/den[sel])));a[1]+=int(np.count_nonzero(sel));a[2]+=int(num[sel].sum());a[3]+=int(den[sel].sum())
    def export(a,starts,reason):
        return {'main_start_equal_mean':float(np.mean(a[0])) if a[0] else None,'valid_starts':len(a[0]),'valid_peptide_starts':a[1],
                'coverage_peptide_start_fraction':a[1]/(n*starts),'companion_sum_numerator_over_sum_initial':a[2]/a[3] if a[3] else None,
                'sum_numerator':a[2],'sum_initial':a[3],'missing_reason':None if a[0] else reason}
    t0=times[0]/1000;out={'start_ns_first':t0,'start_ns_last':t0+199,'n_starts_declared':200,'lags':{}}
    for tau in lags:
        allacc={q:acc() for q in ('R','C_grid','R_shared')};blocks=[{q:acc() for q in allacc} for _ in range(4)];bins={name:acc() for name,_,_ in strata}
        for s in range(200):
            u0=ku[s];ss=ks[s];den=np.bincount(u0//n,minlength=n);sd=np.bincount(ss//n,minlength=n)
            end=np.intersect1d(u0,ku[s+tau],assume_unique=True);shared=np.intersect1d(ss,ks[s+tau],assume_unique=True)
            continuous=u0
            for step in range(s+1,s+tau+1):continuous=np.intersect1d(continuous,ku[step],assume_unique=True)
            rn=np.bincount(end//n,minlength=n);cn=np.bincount(continuous//n,minlength=n);sn=np.bincount(shared//n,minlength=n)
            reader.need(np.all(cn<=rn) and np.all(rn<=den) and np.all(sn<=sd) and (tau!=1 or np.array_equal(cn,rn)),'independent_integer_invariants')
            for target in (allacc,blocks[s//50]):
                for q,num,d,mask in [('R',rn,den,den>0),('C_grid',cn,den,den>0),('R_shared',sn,sd,sd>0)]:add(target[q],num,d,mask)
            for name,lo,hi in strata:add(bins[name],rn,den,(den>=lo)&(den<=(n if hi is None else hi)))
        bout=[]
        for i in range(6):
            span={'block_index':i,'start_ns':t0+50*i,'end_ns':t0+50*i+49}
            if i>=4:bout.append({**span,'status':'not_applicable','n_starts':0,'reason':'no start in this block'})
            else:bout.append({**span,'status':'computed','n_starts':50,**{q:export(blocks[i][q],50,missing[q]) for q in allacc}})
        out['lags'][str(tau)]={'tau_ns':tau,'n_starts_grid_intact':200,'end_ns_last':t0+199+tau,**{q:export(allacc[q],200,missing[q]) for q in allacc},
                               'R_by_initial_partner_count':{name:dict(export(bins[name],200,missing['stratum']),bin=[lo,hi]) for name,lo,hi in strata},'blocks':bout}
    return out

def audit_run(path):
    record=json.loads(Path(path).read_bytes());rid=record['run'];old=reader.baseline()[rid]
    reader.need(record['N']==1200 and record['source_identity']==old['source_identity'],'same_original_source_and_N')
    reader.regression(old,record['base_layers'],record['final_xtc_vs_GRO_qc'],record['frame_identity_digest'],record['frame_result_digest'],old['bs_mean_R_vs_site_d_max_abs_nm'])
    pin=record['retention_partner_keys'];reader.need(reader.identity(pin['path'])==pin,'partner_key_archive_bound')
    with np.load(pin['path'],allow_pickle=False) as keys:
        ku=[keys[f'u_{i}'] for i in range(350)];ks=[keys[f's_{i}'] for i in range(350)]
        reader.need(len(keys.files)==700,'all350_partner_grids')
    for u,s in zip(ku,ks):
        for v in (u,s):reader.need(v.dtype==np.int64 and np.all(v[1:]>v[:-1]) and np.all((v>=0)&(v<1200**2)) and np.all(v//1200!=v%1200),'unique_topology_keys')
        reader.need(np.array_equal(np.intersect1d(s,u,assume_unique=True),s),'shared_subset_union')
        reader.need(np.array_equal(np.sort((u%1200)*1200+u//1200),u),'symmetric_partner_union')
    times=np.arange(500,350000,1000,dtype=float)
    for w,(a,z) in {'primary':(50,350),'companion':(0,300)}.items():
        value=endpoint_window(ku[a:z],ks[a:z],times[a:z]);reader.need(value==record['partner_retention'][w],'independent_all_R_summaries:'+rid+':'+w)
    return {'run':rid,'status':'INDEPENDENT_G1_R_SOURCE_REGRESSION_AND_INTEGER_REPLAY_PASS','n_windows':2,'n_lags_per_window':5,'all_summary_fields_exact':True}

def build_tables(records):
    """Raw three-start values, equal-start descriptive means, not inference."""
    def summary(values):
        valid=[v for v in values if v is not None]
        return {'three_values':values,'valid_starts':len(valid),'mean':float(np.mean(valid)) if valid else None,'min':min(valid) if valid else None,'max':max(valid) if valid else None}
    out={'scope':'G1_high_A_OFF_R18','N':1200,'qualifed_graph_included':False,'posthoc_R_supplement':True,'windows':{}}
    for window in ('primary','companion'):
        target={}
        for lag in ('1','3','10','30','100'):
            layer={}
            for metric in ('R','C_grid','R_shared'):
                values={(s,a):[records[f'{s}_saz{i}_{a}']['partner_retention'][window]['lags'][lag][metric]['main_start_equal_mean'] for i in (1,2,3)] for s in ('KFF','FKF','FFK') for a in ('A','OFF')}
                members={f'{s}_{a}':summary(v) for (s,a),v in values.items()}
                effects={s:summary([b-a if a is not None and b is not None else None for a,b in zip(values[s,'A'],values[s,'OFF'])]) for s in ('KFF','FKF','FFK')}
                contrasts={}
                for s in ('KFF','FFK'):
                    contrasts[f'FKF_minus_{s}']={a:summary([x-y if x is not None and y is not None else None for x,y in zip(values['FKF',a],values[s,a])]) for a in ('A','OFF')}
                layer[metric]={'members':members,'OFF_minus_A_member':effects,'same_arm_permutation_contrasts':contrasts}
            target[lag]=layer
        out['windows'][window]=target
    return out

def main():
    p=argparse.ArgumentParser();p.add_argument('--output',required=True);a=p.parse_args();root=Path(a.output)
    rows=[audit_run(root/(rid+'.json')) for rid in reader.ORDER]
    value={'status':'INDEPENDENT_G1_R18_SOURCE_REGRESSION_AND_INTEGER_REPLAY_ACCEPTED','n_runs':18,'qualified_graph_included':False,'rows':rows,'readout':reader.identity(root/'readout.jsonl')}
    reader.atomic_json(root/'INDEPENDENT_ACCEPTANCE.json',value);print(json.dumps(value,sort_keys=True),flush=True)

if __name__=='__main__':main()
