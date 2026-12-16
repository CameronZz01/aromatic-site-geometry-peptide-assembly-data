#!/usr/bin/env python3
"""Pinned fixed old endpoint sources. Default hashes only, no endpoint values."""
import argparse,json
from pathlib import Path
from prepare_local import D, WORK, pinned_module, require
from fixed_judge_draft import base,family_rows
from main_io_draft import TABLE,TABLE_SHA
from main_readout_draft import sha
X=D/'paper2_derived'
P3=D/'second_paper_penta3_tables_20261002.py'
P3_SHA='7d5e6d401168a3da85ad2d99aecfa7d7ee59e826e27276c270534751d99af28d'
G4=D/'second_paper_pentag4_tables_20261003_final.py'
G4_SHA='1841a7355d3423c123eaeff6bdbb3c8c563e4e04f9e47dc6d60971070cb1c5bd'
GROUPS={
 'penta3':('PENTA3_READOUT_20261002',P3,P3_SHA,'6397e79a5a7bb336b89d61f244d9c6e1c1013163877e3434178d9610c00329b1'),
 'pentag4':('PENTAG4_READOUT_20261003',G4,G4_SHA,'5771dd4765ec4b9b2eaa27a6304cf1866dcad20d66ce3626621b3dba49b8e8e2'),
 'penta5x':('PENTA5X_READOUT_20261007_FULL36_FINAL',TABLE,TABLE_SHA,'31a12c7d33da9bbfd586191d8890c5d1bd19e1b897dcde0d6218f3373d180fdf'),
}
PINS={
 'PENTAG4_READOUT_20261003/readout_m2.1.jsonl':'7bf8e318e60018bcdc9b1c01dd57000310ecd0cd5dfc06c94faff3b15269886f',
 'PENTAG4_READOUT_20261003/readout_bj2.jsonl':'b08caf516de40de3005454c856368f6dcaa38f23a7b4ecde668dae1ba295acc7',
 'PENTAG4_READOUT_20261003/readout_xb1n.jsonl':'ff6886ddfa6b32caeaa91490085a1ecdea70b831706094543d7ab26695e0008a',
 'PENTAG4_READOUT_20261003/readout_xb3n.jsonl':'9df866948005c0c5a14e27741fa78235e0ebe1af78b6e491f769067392f15e48',
 'PENTA5X_READOUT_20261007_FULL36_FINAL/readout_m2.1.jsonl':'e6f57c4d5e2e9b418af4fc7f643e9a94eb62604027eda9d8909aefbd24370cad',
 'PENTA5X_READOUT_20261007_FULL36_FINAL/readout_bj2.jsonl':'43038a09d2c55fb2322197ea7a4d58e3e0a760eea335cbcc8484f4ae9c10a896',
 'PENTA5X_READOUT_20261007_FULL36_FINAL/readout_bj1.jsonl':'78e53de3188ca4cd1f0365df70328f4ecd8f8070de03d85e1781fe41c74d120d',
 'PENTA5X_READOUT_20261007_FULL36_FINAL/readout_m3.jsonl':'01107196c3ba74b1ce2d6af9a7fdef1b9ffa68cc6b6975ed1a73736dce4a70ee',
}

def audit():
    b=base(); pins=dict(b.PINS)
    # Existing HEPTA pins include all three full-precision G1 penta streams.
    for path in (b.TRI_TABLE,b.P3_RUNS,*[p for _,p in b.P3_READOUTS]): require(sha(path)==pins[path],'old_G1_or_tri_pin_ne:'+str(path))
    for rel,h in PINS.items(): require(sha(X/rel)==h,'old_endpoint_stream_pin_ne:'+rel)
    for group,(root,script,h,csha) in GROUPS.items():
        require(sha(script)==h and sha(X<node-root>/'candidate.json')==csha,'old_candidate_or_loader_pin_ne:'+group)
    return {'status':'OLD_REFERENCE_SOURCE_IDENTITIES_PINNED_NO_ENDPOINT_VALUES_READ',
            'streams':{str(k):v for k,v in pins.items() if k in [p for _,p in b.P3_READOUTS]},
            'additional_streams':PINS,'groups':{k:{'directory':str(X/r),'loader_sha256':h,'candidate_sha256':c} for k,(r,_,h,c) in GROUPS.items()},
            'direction_source':'Existing old endpoints; derivative direction is post-hoc seen inspiration, not a new blinded prediction',
            'primary_reference_never_replaced':True,'new_target_values_read':False,'old_endpoint_values_read':False}

def load_old():
    """Invoked only by a future authorized table build, never by default audit."""
    audit(); b=base(); runs,missing,holds,facts={},{},{},{}
    for group,(root,script,h,csha) in GROUPS.items():
        mod=pinned_module(script,h,'existing_'+group+'_formal_endpoint_loader')
        cand=json.loads((X<node-root>/'candidate.json').read_bytes())
        nodes=cand['programs']; paths={n:X<node-root>/('readout_'+n+'.jsonl') for n in nodes}
        note=cand['declaration']['sha256']
        if group=='penta5x': result=mod.load_readouts(paths,cand,csha,note,cand['payload']['sha256'])
        else: result=mod.load_readouts(paths,cand,csha,note)
        rr,mm,hh,ff=result
        require(not(set(rr)&set(runs)),'old_penta_sequence_duplicate_across_rounds')
        runs.update(rr); missing.update(mm); holds.update(hh); facts[group]=ff
    tri={}
    for r in b._tsv(b.TRI_TABLE):
        if r['block']!='run': continue
        key=(r['model'].upper(),r['sequence'],r['batch'],r['replicate'],r['window'])
        require(key not in tri,'old_tri_duplicate:'+str(key)); tri[key]=r
    return {'runs':runs,'missing':missing,'holds':holds,'tri':tri,'facts':facts}

def layers(old,family,model,quantity):
    b=base(); f=next(r for r in family_rows() if r['id']==family); out={}
    for role in ('main_old_layer','other_old_layer'):
        layer=f[role]; fs=f[role.replace('layer','focus')]; rs=f[role.replace('layer','reference')]
        bt=b.TRI_BATCHES if layer=='tri' else b.BATCHES
        per,miss,held={},[],set()
        for w in b.WINDOWS:
            def get(seq,batch,rep):
                if layer=='tri':
                    r=old['tri'].get((model,seq,batch,rep,w))
                    if r is None: miss.append({'run':seq+'_'+rep,'code':'NOT_READ','layer':layer,'window':w}); return None
                    cov=r.get('O_frames_with_coverage')
                    if quantity=='O' and cov is not None and float(cov)==0: miss.append({'run':seq+'_'+rep,'code':'SUPPORT_INSUFFICIENT','layer':layer,'window':w}); return None
                    return float(r[b.TRI_COL[quantity]])
                key=(model,seq,rep); v,why=b.value(old['runs'],model,seq,rep,w,quantity)
                held.update(old['holds'].get(key,[]))
                if v is None: miss.append(old['missing'].get(key) or {'run':seq+'_'+rep,'code':why or 'NOT_READ','layer':layer,'window':w})
                return v
            vals={(s,batch,rep):get(s,batch,rep) for s in (fs,rs) for batch,reps in bt.items() for rep in reps}
            if any(v is None for v in vals.values()): continue
            per[w]=b._layer(lambda s,batch,rep:vals[(s,batch,rep)],fs,rs,bt)
            for batch,reps in bt.items():
                fv,rv=[[vals[(s,batch,rep)] for rep in reps] for s in (fs,rs)]
                per[w]['batches'][batch].update(focus_values=fv,ref_values=rv,focus_range=[min(fv),max(fv)],ref_range=[min(rv),max(rv)])
            per[w]['release_hold']=sorted(held)
        out[layer]=per if not miss and len(per)==2 else {'unavailable':{'missing':miss,'release_hold':sorted(held),'status':'OLD_REFERENCE_MISSING_OR_SUPPORT_INSUFFICIENT'}}
    return out

if __name__=='__main__':
    argparse.ArgumentParser(description=__doc__).parse_args()
    print(json.dumps(audit(),ensure_ascii=False,sort_keys=True,indent=1))
