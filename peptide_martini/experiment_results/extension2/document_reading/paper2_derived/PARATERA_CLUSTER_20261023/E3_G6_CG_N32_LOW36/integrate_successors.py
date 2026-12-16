#!/usr/bin/env python3
"""Bounded arithmetic successor; no new trajectory read or statistical gate."""
import argparse,hashlib,importlib.util,json,math
from pathlib import Path
HERE=Path(__file__).resolve().parent
E9=HERE.parent/'E9_G4_CG_N32_HIGH24'
spec=importlib.util.spec_from_file_location('e9_tables',E9/'integrate_results.py')
T=importlib.util.module_from_spec(spec);spec.loader.exec_module(T)

def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):return json.loads(p.read_text())
def need(x,why):
    if not x:raise ValueError(why)

def collect(scope,keys,avg):
    configs=('M2','M3-A','M3-OFF')if scope=='E3'else('M3-A','M3-OFF')
    seqs=('WDF','WFD')if scope=='E3'else('KWW','WKW')
    expected={f'{c}_{s}_{b}{i}'for c in configs for s in seqs for b in ('A','B')for i in(1,2,3)}
    root=HERE/'COLLECTED/remote'/scope
    paths={p.parent.name:p for p in(root/'science').glob('*/RESULT.json')}
    need(set(paths)==expected,'complete_'+scope+'_identities')
    transport={r['global_run_id']:r for r in read(HERE/'COLLECTED/LOCAL_STATUS.json')['transport_checks']}
    ledger=read((HERE if scope=='E3'else E9)/'package/SEED_LEDGER.json')['runs']
    ledger={r['run_id']:r for r in ledger};need(set(ledger)==expected,'ledger_identity')
    candidate=(HERE/'package/science/CANDIDATE.json')if scope=='E3'else(E9/'READER_RECOVERY_20261025/CANDIDATE.json')
    rows=[]
    for rid in sorted(expected):
        p=paths[rid];r=read(p);srcpath=root/'sources'/(rid+'.json');src=read(srcpath)
        tr=transport[scope+'::'+rid];mdpath=root/'production'/rid/'MD_PASS.json';md=read(mdpath)
        need(digest(p)==tr['RESULT_sha256'] and digest(p.parent/'PEPTIDE_FRAMES.npz')==r['NPZ_sha256']==tr['NPZ_sha256'],'transport_binding:'+rid)
        need(r['candidate_sha256']==digest(candidate),'single_reader_candidate:'+rid)
        need(r['source_row_sha256']==hashlib.sha256(json.dumps(src,sort_keys=True).encode()).hexdigest(),'source_binding:'+rid)
        need(src['scope']==scope and src['global_run_id']==scope+'::'+rid and src['condition']==('low_N32'if scope=='E3'else'high_N32'),'scope_binding:'+rid)
        need(r['run_id']==rid and all(r[k]==ledger[rid][k]for k in('configuration','sequence','batch','replicate')),'run_identity:'+rid)
        need(digest(mdpath)==src['md_pass']['sha256'],'MD_receipt:'+rid)
        need(md['native_sha256']['md.tpr']==src['tpr_sha256']==r['tpr_sha256'] and md['native_sha256']['md.xtc']==r['XTC_sha256'],'native_binding:'+rid)
        need(r['frame_count']==600 and r['peptide_frame_count']==19200 and r['no_R_or_association_graph'],'frame_scope:'+rid)
        for window,start in(('primary',0),('late',300)):
            need(r['windows'][window]['run_mean']['frames']==300,'window300')
            for field in keys.values():
                xs=[f[field]for f in r['frame_summaries'][start:start+300]if f[field]is not None]
                expected_mean=avg(xs)if xs else None;got=r['windows'][window]['run_mean'][field]
                need(got is None and expected_mean is None or got is not None and expected_mean is not None and abs(got-expected_mean)<1e-12,'window_mean:'+rid+':'+field)
        if scope=='E9'and(E9/'COLLECTED/remote/science'/rid/'RESULT.json').exists():
            regression=p.parent/'OLD11_REGRESSION.json';need(regression.exists(),'old11_regression_missing:'+rid)
            rr=read(regression);need(rr.get('status')=='PASS_ALL_SCIENTIFIC_FIELDS_AND_ARRAYS_EXACT','old11_regression_not_PASS:'+rid)
            need(rr['run_id']==rid and rr['new_RESULT_sha256']==digest(p) and rr['old_RESULT_sha256']==digest(E9/'COLLECTED/remote/science'/rid/'RESULT.json'),'old11_regression_result_binding:'+rid)
        rows.append({**r,'global_run_id':scope+'::'+rid,'RESULT_sha256':digest(p),'source_path':str(p.relative_to(HERE)),'source_sha256':digest(srcpath)})
    return rows

def e3_table(rows,avg,separation,keys):
    groups=[];configs=('M2','M3-A','M3-OFF')
    for config in configs:
        for seq in('WDF','WFD'):
            for batch in('A','B'):
                sub=sorted([r for r in rows if(r['configuration'],r['sequence'],r['batch'])==(config,seq,batch)],key=lambda r:r['replicate'])
                need([r['replicate']for r in sub]==[1,2,3],'three_replicates')
                for window in('primary','late'):
                    stats={k:T.stat([r['windows'][window]['run_mean'][f]for r in sub],avg)for k,f in keys.items()}
                    for k,n in(('Na_mM',71),('Cl_mM',39),('added_salt_pairs_mM',39)):
                        stats[k]=T.stat([x*n/32 for x in stats['concentration_mM']['values']],avg)
                    groups.append(dict(configuration=config,sequence=seq,batch=batch,window=window,stats=stats,global_run_ids=[r['global_run_id']for r in sub]))
    ix={(g['configuration'],g['sequence'],g['batch'],g['window']):g for g in groups};contrasts=[];responses=[]
    for batch in('A','B'):
        for window in('primary','late'):
            for key in keys:
                for config in configs:
                    a=ix[config,'WFD',batch,window]['stats'][key];b=ix[config,'WDF',batch,window]['stats'][key]
                    contrasts.append(dict(configuration=config,batch=batch,window=window,quantity=key,**T.difference(a,b,separation)))
                for seq in('WDF','WFD'):
                    a=ix['M3-A',seq,batch,window]['stats'][key];off=ix['M3-OFF',seq,batch,window]['stats'][key]
                    responses.append(dict(sequence=seq,batch=batch,window=window,quantity=key,**T.difference(off,a,separation),common_start_differences=[y-x if x is not None and y is not None else None for x,y in zip(a['values'],off['values'])]))
    return {'groups':groups,'C_WFD_minus_WDF':contrasts,'member_OFF_minus_A':responses}

def main():
    p=argparse.ArgumentParser();p.add_argument('--scope',choices=('E3','E9'),required=True);a=p.parse_args()
    avg,separation,keys=T.accepted_arithmetic();rows=collect(a.scope,keys,avg)
    result=e3_table(rows,avg,separation,keys)if a.scope=='E3'else T.integrate(read(T.LOW/'SCIENCE_TABLES.json')['groups'],rows,avg,separation,keys)
    result.update(status='ARITHMETIC_INTEGRATED_NOT_ROOT_SCIENTIFIC_ACCEPTANCE',scope=a.scope,n_runs=len(rows),
        reader_candidate_sha256=sorted({r['candidate_sha256']for r in rows}),
        run_sources=[{k:r[k]for k in('global_run_id','RESULT_sha256','source_path','source_sha256')}for r in rows],
        notes=['Fixed 600 ns; two independent batches of three packings; primary and late windows disjoint.',
               'Mean differences and observation envelopes are descriptive, not confidence intervals or independent cross-pair replicates.',
               'Mappings stay separate. No network/R or sampling PASS is introduced. Random partner expectation is not subtracted.'])
    if a.scope=='E9':result['notes'].append('WKW A3 A/OFF alone use disclosed paired 5 fs NVT/NPT recovery, with original packing/seeds/EM and 20 fs production.')
    out=HERE/'COLLECTED'/(a.scope+'_TABLES.json');raw=json.dumps(result,sort_keys=True,indent=2,ensure_ascii=False,allow_nan=False)+'\n'
    if out.exists():need(out.read_text()==raw,'existing_table_differs_preserve')
    else:out.write_text(raw)
    print(json.dumps({'status':result['status'],'scope':a.scope,'sha256':digest(out),'path':str(out)}))
if __name__=='__main__':main()
