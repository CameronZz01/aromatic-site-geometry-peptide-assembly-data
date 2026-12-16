#!/usr/bin/env python3
"""Independent bounded acceptance of E3/E9 received arrays, not coordinates."""
import hashlib
import importlib.util
import json
import math
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
OUT = HERE / 'COLLECTED'
ROOT = OUT / 'remote'
E9 = HERE.parent / 'E9_G4_CG_N32_HIGH24'
FIELDS = ['d','phi_a','phi_b','theta_BBB','n1','n2','I_site','U','A','O','random_E_Jaccard']
KEYS = {'O':'O_mean_covered_peptides','d':'distance_mean_nm','A':'residue_contact_degree_all_peptides','U':'aromatic_partner_degree_all_peptides','n1':'n1','n2':'n2','I_site':'I_site','random_E_Jaccard':'random_E_Jaccard','coverage':'O_coverage_fraction','concentration_mM':'concentration_frame_mM'}
checks = 0
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p): return json.loads(p.read_text())
def need(ok, why):
    global checks
    if not bool(ok): raise ValueError(why)
    checks += 1
def close(a,b,why):
    global checks
    np.testing.assert_allclose(a,b,rtol=0,atol=1e-12,equal_nan=True,err_msg=why)
    checks += int(np.size(a))
def avg(v): return math.fsum(v)/len(v)
@lru_cache(None)
def random_j(a,b):
    if a+b==0: return float('nan')
    return math.fsum(math.comb(a,k)*math.comb(31-a,b-k)*k/(a+b-k) for k in range(max(0,a+b-31),min(a,b)+1))/math.comb(31,b)
def save(p,v):
    raw=json.dumps(v,ensure_ascii=False,indent=2,sort_keys=True,allow_nan=False)+'\n'
    p.write_text(raw)
def difference(a,b):
    aa=[x for x in a];bb=[x for x in b]
    return {'difference':avg(aa)-avg(bb),'arithmetic_envelope':[min(aa)-max(bb),max(aa)-min(bb)],'descriptive_state':'POSITIVE_RANGE_SEPARATION' if min(aa)>max(bb) else 'NEGATIVE_RANGE_SEPARATION' if max(aa)<min(bb) else 'UNRESOLVED'}

def audit(scope):
    configs=['M2','M3-A','M3-OFF'] if scope=='E3' else ['M3-A','M3-OFF']
    seqs=['WDF','WFD'] if scope=='E3' else ['KWW','WKW']
    expected={f'{c}_{s}_{b}{i}' for c in configs for s in seqs for b in ['A','B'] for i in [1,2,3]}
    paths={p.parent.name:p for p in (ROOT/scope/'science').glob('*/RESULT.json')}
    missing=expected-set(paths)
    need(missing==({'M3-A_WFD_B1','M3-OFF_WFD_B1'} if scope=='E3' else set()),scope+':exact_coverage')
    transport={r['global_run_id']:r for r in read(OUT/'LOCAL_STATUS.json')['transport_checks']}
    ledger={r['run_id']:r for r in read((HERE if scope=='E3' else E9)/'package/SEED_LEDGER.json')['runs']}
    need(set(ledger)==expected,scope+':ledger')
    candidate=(HERE/'package/science/CANDIDATE.json') if scope=='E3' else E9/'READER_RECOVERY_20261025/CANDIDATE.json'
    records=[]
    for rid,p in sorted(paths.items()):
        r=read(p);s=read(ROOT/scope/'sources'/(rid+'.json'));m=ROOT/scope/'production'/rid/'MD_PASS.json';md=read(m)
        need(r['run_id']==rid and s['global_run_id']==scope+'::'+rid,rid+':identity')
        need(all(r[k]==ledger[rid][k] for k in ['configuration','sequence','batch','replicate']),rid+':ledger_identity')
        need(s['condition']==('low_N32' if scope=='E3' else 'high_N32'),rid+':condition')
        need(r['candidate_sha256']==sha(candidate),rid+':candidate')
        need(r['source_row_sha256']==hashlib.sha256(json.dumps(s,sort_keys=True).encode()).hexdigest(),rid+':source_row')
        need(sha(m)==s['md_pass']['sha256'],rid+':MD_receipt')
        need(md['native_sha256']['md.tpr']==s['tpr_sha256']==r['tpr_sha256'] and md['native_sha256']['md.xtc']==r['XTC_sha256'],rid+':native_identity')
        zpath=p.parent/'PEPTIDE_FRAMES.npz';t=transport[scope+'::'+rid]
        need(sha(zpath)==r['NPZ_sha256']==t['NPZ_sha256'] and sha(p)==t['RESULT_sha256'],rid+':transport')
        with np.load(zpath) as z: v=z['values'].copy();times=z['time_ps'].copy();fields=z['fields'].tolist()
        need(v.shape==(600,32,11) and fields==FIELDS,rid+':array_shape')
        need(np.array_equal(times,np.arange(500,600000,1000)),rid+':time_grid')
        need(np.isfinite(v[:,:,:9]).all(),rid+':finite')
        n1,n2,I,U,A=[v[:,:,i] for i in range(4,9)]
        need(np.array_equal(v[:,:,4:9],np.rint(v[:,:,4:9])),rid+':integers')
        need(((n1>=0)&(n2>=0)&(n1<=31)&(n2<=31)&(I>=0)&(I<=n1)&(I<=n2)&(U>=0)&(U<=31)&(A>=n1+n2)).all(),rid+':domains')
        close(U,n1+n2-I,rid+':union')
        cover=U>0;over=np.full_like(U,np.nan);over[cover]=I[cover]/U[cover];close(v[:,:,9],over,rid+':O_identity')
        rand=np.array([random_j(int(a),int(b)) for a,b in zip(n1.ravel(),n2.ravel())]).reshape(600,32);close(v[:,:,10],rand,rid+':random_expectation')
        frame_values={k:[] for k in KEYS}
        for i,f in enumerate(r['frame_summaries']):
            one=v[i];mask=cover[i]
            vals={'d':one[:,0].mean(),'A':one[:,8].mean(),'U':one[:,7].mean(),'n1':one[:,4].mean(),'n2':one[:,5].mean(),'I_site':one[:,6].mean(),'coverage':mask.mean(),'O':one[mask,9].mean() if mask.any() else None,'random_E_Jaccard':one[mask,10].mean() if mask.any() else None}
            for k,x in vals.items():
                if x is None: need(f[KEYS[k]] is None,rid+':undefined_'+k)
                else: close(x,f[KEYS[k]],rid+':frame_'+k)
            for k,field in KEYS.items(): frame_values[k].append(f[field])
        need(r['frame_count']==600 and r['peptide_frame_count']==19200 and r['no_R_or_association_graph'],rid+':readout_contract')
        for w,start in [('primary',0),('late',300)]:
            win=r['windows'][w];need(win['run_mean']['frames']==300 and len(win['blocks'])==6,rid+':windows')
            for k,field in KEYS.items():
                xs=[x for x in frame_values[k][start:start+300] if x is not None]
                if xs: close(avg(xs),win['run_mean'][field],rid+':window_'+k)
                else: need(win['run_mean'][field] is None,rid+':undefined_window')
                for b in range(6):
                    ys=[x for x in frame_values[k][start+b*50:start+(b+1)*50] if x is not None]
                    if ys: close(avg(ys),win['blocks'][b][field],rid+':block_'+k)
                    else: need(win['blocks'][b][field] is None,rid+':undefined_block')
            for key in FIELDS[:4]:
                hist=win['distributions'][key];got=np.histogram(v[start:start+300,:,FIELDS.index(key)].ravel(),bins=hist['edges'])[0]
                need(np.array_equal(got,hist['counts']) and got.sum()==9600,rid+':hist_'+key)
            for a,b in [('d','phi_a'),('d','phi_b'),('phi_a','phi_b')]:
                h=win['distributions'];got=np.histogram2d(v[start:start+300,:,FIELDS.index(a)].ravel(),v[start:start+300,:,FIELDS.index(b)].ravel(),bins=[h[a]['edges'],h[b]['edges']])[0]
                need(np.array_equal(got,h[a+'__'+b]['counts']) and got.sum()==9600,rid+':joint_'+a+b)
        records.append({'scope':scope,'run_id':rid,'RESULT_sha256':sha(p),'NPZ_sha256':sha(zpath),'source_row_sha256':r['source_row_sha256'],'windows':r['windows'],**{k:r[k] for k in ['configuration','sequence','batch','replicate']}})
    for seq in seqs:
        for b in ['A','B']:
            for i in [1,2,3]:
                a=ledger[f'M3-A_{seq}_{b}{i}'];off=ledger[f'M3-OFF_{seq}_{b}{i}']
                need(a['common_id']==off['common_id'] and a['seeds']==off['seeds'],scope+':common_origin')
    return records,sorted(missing)

def partial_tables(rows,missing):
    groups=[]
    for c in ['M2','M3-A','M3-OFF']:
        for s in ['WDF','WFD']:
            for b in ['A','B']:
                sub=sorted([r for r in rows if (r['configuration'],r['sequence'],r['batch'])==(c,s,b)],key=lambda r:r['replicate'])
                for w in ['primary','late']:
                    stats={k:{'values':[r['windows'][w]['run_mean'][field] for r in sub]} for k,field in KEYS.items()}
                    for z in stats.values():
                        xs=z['values'];z.update(mean=avg(xs),min=min(xs),max=max(xs))
                    groups.append({'configuration':c,'sequence':s,'batch':b,'window':w,'n_runs':len(sub),'complete_three':len(sub)==3,'run_ids':[r['run_id'] for r in sub],'stats':stats})
    ix={(g['configuration'],g['sequence'],g['batch'],g['window']):g for g in groups};contrasts=[];effects=[]
    for b in ['A','B']:
        for w in ['primary','late']:
            for q in KEYS:
                for c in ['M2','M3-A','M3-OFF']:
                    a=ix[c,'WFD',b,w];z=ix[c,'WDF',b,w]
                    if a['complete_three'] and z['complete_three']: contrasts.append({'configuration':c,'batch':b,'window':w,'quantity':q,**difference(a['stats'][q]['values'],z['stats'][q]['values'])})
                for s in ['WDF','WFD']:
                    a=ix['M3-A',s,b,w];z=ix['M3-OFF',s,b,w]
                    if a['complete_three'] and z['complete_three']: effects.append({'sequence':s,'batch':b,'window':w,'quantity':q,**difference(z['stats'][q]['values'],a['stats'][q]['values'])})
    return {'status':'ACCEPTED_34_RUN_READOUTS_NOT_COMPLETE36_COMPARISON','n_runs':34,'missing_runs':missing,'groups':groups,'C_WFD_minus_WDF_complete_three_only':contrasts,'OFF_minus_A_complete_three_only':effects,'notes':['Two incomplete WFD B groups retain n=2 descriptives only; no missing run imputed or dropped to redefine the full design.','No trajectory reread, sampling PASS, graph/R, or AA-CG compatibility inference.']}

def main():
    e3,missing=audit('E3');e9,_=audit('E9')
    spec=importlib.util.spec_from_file_location('integrate',HERE/'integrate_successors.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    av,sep,keys=mod.T.accepted_arithmetic();rr=mod.collect('E9',keys,av)
    regenerated=mod.T.integrate(read(mod.T.LOW/'SCIENCE_TABLES.json')['groups'],rr,av,sep,keys)
    accepted=read(OUT/'E9_TABLES.json')
    for key,value in regenerated.items(): need(accepted[key]==value,'E9_integrated_'+key)
    gi={(g['condition'],g['configuration'],g['sequence'],g['batch'],g['window']):g['stats'] for g in accepted['groups']}
    independent_C={}
    for r in accepted['C_WKW_minus_KWW']:
        c,m,b,w,q=[r[k] for k in ['condition','configuration','batch','window','quantity']]
        value=difference(gi[c,m,'WKW',b,w][q]['values'],gi[c,m,'KWW',b,w][q]['values'])
        for k,x in value.items():
            if isinstance(x,str): need(r[k]==x,'independent_E9_C_state')
            else: close(r[k],x,'independent_E9_C_'+k)
        independent_C[c,m,b,w,q]=value['difference']
    for r in accepted['D_high_minus_low_C']:
        m,b,w,q=[r[k] for k in ['configuration','batch','window','quantity']]
        close(r['difference'],independent_C['high',m,b,w,q]-independent_C['low',m,b,w,q],'independent_E9_D')
    for r in accepted['J_OFF_minus_A_C']:
        c,b,w,q=[r[k] for k in ['condition','batch','window','quantity']]
        close(r['difference'],independent_C[c,'M3-OFF',b,w,q]-independent_C[c,'M3-A',b,w,q],'independent_E9_J')
    for r in accepted['K_high_minus_low_J']:
        b,w,q=[r[k] for k in ['batch','window','quantity']]
        val=(independent_C['high','M3-OFF',b,w,q]-independent_C['high','M3-A',b,w,q])-(independent_C['low','M3-OFF',b,w,q]-independent_C['low','M3-A',b,w,q])
        close(r['difference'],val,'independent_E9_K')
    now=datetime.now(timezone.utc).isoformat();tables=partial_tables(e3,missing);save(OUT/'E3_PARTIAL34_TABLES.json',tables)
    report={'UTC':now,'status':'PASS_INDEPENDENT_RECEIVED58_SCIENCE_AUDIT','counts':{'E3_runs':34,'E9_runs':24,'run_windows':116,'peptide_frames':58*19200},'checks':checks,'tolerance':1e-12,'input_status_sha256':sha(OUT/'LOCAL_STATUS.json'),'script_sha256':sha(Path(__file__)),'E9_TABLES_sha256':sha(OUT/'E9_TABLES.json'),'E3_PARTIAL34_TABLES_sha256':sha(OUT/'E3_PARTIAL34_TABLES.json'),'missing_E3':missing,'runs':[{k:r[k] for k in ['scope','run_id','RESULT_sha256','NPZ_sha256','source_row_sha256']} for r in e3+e9],'scope':'Per-run source/native/transport and NPZ arithmetic, counts, random expectation, two windows, twelve blocks, seven histograms; E9 full high-low integration independently recomputed. E3 remains partial34. Original source data untouched; no coordinate reread or new sampling qualification.'}
    save(HERE/'INDEPENDENT_RECEIVED58_SCIENCE_AUDIT.json',report)
    for scope,n,folder in [('E3',34,HERE),('E9',24,E9)]:
        save(folder/'SCIENTIFIC_ACCEPTANCE_20261025.json',{'UTC':now,'status':'ACCEPTED_FULL24_HIGH_LOW_SCIENCE_COMPARISON' if scope=='E9' else 'ACCEPTED34_RUN_READOUTS_FULL36_STILL_PENDING','n_runs':n,'audit_path':str(HERE/'INDEPENDENT_RECEIVED58_SCIENCE_AUDIT.json'),'audit_sha256':sha(HERE/'INDEPENDENT_RECEIVED58_SCIENCE_AUDIT.json'),'table_path':str(OUT/('E9_TABLES.json' if scope=='E9' else 'E3_PARTIAL34_TABLES.json')),'table_sha256':sha(OUT/('E9_TABLES.json' if scope=='E9' else 'E3_PARTIAL34_TABLES.json')),'sampling_certification':False,'graph_or_R':False})
    print(json.dumps({'status':report['status'],'checks':checks,'E3':34,'E9':24,'audit_sha256':sha(HERE/'INDEPENDENT_RECEIVED58_SCIENCE_AUDIT.json')}))
if __name__=='__main__': main()
