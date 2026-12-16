#!/usr/bin/env python3
"""Independent audit of frozen 1b outputs from saved edges, keys and arrays.

Does not import the original implementation; no trajectory access or new metric.
Qualified and aromatic components use scipy sparse connected_components.
Cross-component outcomes use per-pair membership checks and integer sums.
"""
import csv
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

HERE = Path(__file__).resolve().parent
BASE = HERE.parent.parent
OLD = HERE.parent / 'RESULTS_1B_20261112'
N = 600
BLOCKS = [('E0',0,50)] + [('B'+str(i),50*i,50*i+50) for i in range(1,7)]
CLASSES = {'E1':{1,2,4,8}, 'DUAL':{3,5,10,12}, 'TWO_BY_TWO':{6,9}, 'E3':{7,11,13,14}, 'E4':{15}}
CLASS_IDX = {m:i for i,values in enumerate(CLASSES.values()) for m in values}
COARSE = ['both_identical','both_partial','both_disjoint','one_site','no_site']
SIZE = [(1,1),(2,9),(10,59),(60,299),(300,600)]
SIZELABELS = ['1','2-9','10-59','60-299','ge300']
OUTCOMES = ['DIRECT_EDGE','SAME_COMPONENT','SEPARATE_CONTACT_KEPT','SEPARATE_CONTACT_LOST']
COUNTS = Counter()
WORST = Counter()

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def equal(a,b,kind):
    if isinstance(b,dict):
        assert set(a)==set(b),(kind,'keys',set(a)^set(b))
        for k in b: equal(a[k],b[k],kind)
    elif isinstance(b,(list,tuple)):
        assert len(a)==len(b),(kind,'length')
        for x,y in zip(a,b): equal(x,y,kind)
    elif b is None or isinstance(b,(str,bool,int)):
        assert a==b,(kind,a,b)
        COUNTS[kind]+=1
    else:
        assert a is not None and np.isfinite(a) and np.isfinite(b),(kind,a,b)
        err=abs(float(a)-float(b)); WORST[kind]=max(WORST[kind],err)
        assert err<=1e-12,(kind,a,b,err)
        COUNTS[kind]+=1

def array_equal(a,b,kind):
    a,b=np.asarray(a),np.asarray(b)
    assert a.shape==b.shape,(kind,a.shape,b.shape)
    if a.dtype.kind in 'iu?b' and b.dtype.kind in 'iu?b':
        assert np.array_equal(a,b),(kind,'integer mismatch')
    else:
        assert np.array_equal(np.isnan(a),np.isnan(b)),(kind,'nan mismatch')
        err=float(np.nanmax(np.abs(a-b),initial=0));WORST[kind]=max(WORST[kind],err)
        assert err<=1e-12,(kind,err)
    COUNTS[kind]+=int(a.size)

def graph_labels(u,v):
    graph=coo_matrix((np.ones(len(u),dtype=np.int8),(u,v)),shape=(N,N)).tocsr()
    _, labels=connected_components(graph,directed=False,return_labels=True)
    return labels

def frame_parts(z,k):
    a,b=map(int,z['eg_ptr'][k:k+2]);u=z['eg_u'][a:b].astype(np.int64);v=z['eg_v'][a:b].astype(np.int64)
    edges=u*N+v
    assert np.all(u<v) and len(edges)==len(np.unique(edges))
    a,b=map(int,z['sk_ptr'][k:k+2]);keys=z['sk_key'][a:b].astype(np.int64)
    assert len(keys)==len(np.unique(keys))
    low,high=keys//(2*N),keys%(2*N)
    pu,pv=low//2,high//2
    assert np.all(pu<pv)
    ids,inv=np.unique(pu*N+pv,return_inverse=True)
    masks=np.bincount(inv,weights=2**(2*(low%2)+high%2),minlength=len(ids)).astype(np.int64)
    labs=graph_labels(u,v)
    stored=z['comp_label'][k].astype(np.int64)
    mapping={}
    for a,b in zip(labs,stored):
        if int(a) in mapping: assert mapping[int(a)]==int(b)
        else: mapping[int(a)]=int(b)
    assert len(set(mapping.values()))==len(mapping)
    sizes=np.sort(np.bincount(labs))[::-1]
    c,d=map(int,z['comp_ptr'][k:k+2]);saved_sizes=z['comp_size'][c:d]
    array_equal(sizes,saved_sizes,'source_qualified_component_sizes')
    ranks=z['comp_rank'][c:d]
    equal(int(np.any(ranks>0)),int(z['P'][k]),'source_spanning_from_saved_rank')
    array_equal(ranks==0,z['comp_finite'][c:d],'source_finite_flag')
    equal(float(sizes[0]/N),float(z['lcc'][k]),'source_lcc')
    directed=np.unique(np.r_[low*N+pv,high*N+pu])
    nsite=np.bincount(directed//N,minlength=2*N)
    shared=np.bincount(np.r_[ids[(masks&3>0)&(masks&12>0)]//N, ids[(masks&5>0)&(masks&10>0)]%N],minlength=N)
    array_equal(nsite[::2],z['n_site0'][k],'source_site_counts')
    array_equal(nsite[1::2],z['n_site1'][k],'source_site_counts')
    array_equal(shared,z['n_shared'][k],'source_shared_counts')
    aro=graph_labels(ids//N,ids%N)
    arosizes=np.bincount(aro)
    COUNTS['source_frames']+=1
    return {'labs':labs,'edges':set(map(int,edges)),'pairs':dict(zip(map(int,ids),map(int,masks))),
            'sizes':sizes,'aromatic_lcc':float(arosizes.max()/N)}

def make_frames(z):
    return [frame_parts(z,k) for k in range(len(z['time_ps']))]

def pool_series(frames,lag):
    counts=np.zeros((len(frames)-lag,5,4),dtype=np.int64)
    fresh=np.zeros(len(counts),dtype=np.int64);from_pool=fresh.copy()
    for k,(a,b) in enumerate(zip(frames[:-lag],frames[lag:])):
        pool={pair:mask for pair,mask in a['pairs'].items() if a['labs'][pair//N]!=a['labs'][pair%N]}
        for pair,mask in pool.items():
            if pair in b['edges']: dest=0
            elif b['labs'][pair//N]==b['labs'][pair%N]: dest=1
            elif pair in b['pairs']: dest=2
            else:dest=3
            counts[k,CLASS_IDX[mask],dest]+=1
        new=[e for e in b['edges'] if a['labs'][e//N]!=a['labs'][e%N]]
        fresh[k]=len(new);from_pool[k]=sum(e in pool for e in new)
    return counts,fresh,from_pool

def summarize_pool(counts,fresh,origin):
    c=np.sum(counts,axis=0);total=int(c.sum());nf=len(counts);end=c.sum(axis=0);classes=c.sum(axis=1)
    return {'start_frames':nf,'pool_records':total,'pool_mean_per_frame':total/nf if nf else None,
            'outcomes':end.tolist(),'outcome_fractions':(end/total).tolist() if total else None,
            'class_records':classes.tolist(),'class_shares':(classes/total).tolist() if total else None,
            'by_class':c.tolist(),'new_cross_component_edges':int(fresh.sum()),
            'new_cross_component_edges_from_pool':int(origin.sum()),
            'from_pool_share':float(origin.sum()/fresh.sum()) if fresh.sum() else None}

def local_check(z,rows,reported,rid,window,outtables):
    n0,n1,ns=[z[k][rows].astype(np.int64) for k in ['n_site0','n_site1','n_shared']]
    nf,nn=n0.shape;both=(n0>0)&(n1>0)
    ident=both&(ns==n0)&(ns==n1);disjoint=both&(ns==0)
    classes=[ident,both&~ident&~disjoint,disjoint,(n0>0)^(n1>0),(n0==0)&(n1==0)]
    fc=[c.sum(axis=1) for c in classes];nb=both.sum(axis=1);valid=nb>0
    d=z['d_nm'][rows].astype(float);phi=z['phi_deg'][rows].astype(float)
    values={'n_site0':n0,'n_site1':n1,'n_shared':ns,'union':n0+n1-ns}
    summary={'frames':nf,'peptide_frames':nf*nn,'sum':{k:int(v.sum()) for k,v in values.items()},
             'mean':{k:float(v.mean()) for k,v in values.items()},
             'hist':{k:np.bincount(np.minimum(v,40).ravel(),minlength=41).tolist() for k,v in values.items() if k!='union'},
             'coarse_sum':{k:int(v.sum()) for k,v in zip(COARSE,fc)},
             'coarse_fraction_all_peptides':{k:float((v/nn).mean()) for k,v in zip(COARSE,fc)},
             'frames_with_both_site_peptides':int(valid.sum()),
             'coarse_fraction_among_both':{k:float((v[valid]/nb[valid]).mean()) if valid.any() else None for k,v in zip(COARSE[:3],fc[:3])},
             'd_mean_nm':float(d[np.isfinite(d)].mean()) if np.isfinite(d).any() else None}
    df=d.ravel();okd=np.isfinite(df)&(df>=0);di=np.zeros(len(df),dtype=int);di[okd]=np.floor(df[okd]*100).astype(int);inside=okd&(di<300)
    hist=np.bincount(di[inside],minlength=300)
    arrays={'d_hist':hist,'d_ge_3nm':np.int64((okd&~inside).sum()),'d_missing':np.int64((~okd).sum()),'bin_count':hist,
            'phi_hist':np.zeros((2,72),dtype=np.int64),'phi_missing':np.zeros(2,dtype=np.int64),
            'joint_d_phi':np.zeros((2,300,72),dtype=np.int64),'joint_outside':np.zeros(2,dtype=np.int64)}
    for j in range(2):
        pp=phi[:,:,j].ravel();ok=np.isfinite(pp)&(pp>=-180)&(pp<=180);ii=np.zeros(len(pp),dtype=int)
        ii[ok]=np.floor((pp[ok]+180)/5).astype(int)%72
        arrays['phi_hist'][j]=np.bincount(ii[ok],minlength=72);arrays['phi_missing'][j]=(~ok).sum()
        joint=inside&ok;arrays['joint_d_phi'][j]=np.bincount(di[joint]*72+ii[joint],minlength=300*72).reshape(300,72)
        arrays['joint_outside'][j]=(~joint).sum()
    for key,v in [('bin_sum_n0',n0),('bin_sum_n1',n1),('bin_sum_ns',ns)]:
        arrays[key]=np.bincount(di[inside],weights=v.ravel()[inside],minlength=300).astype(np.int64)
    summary.update(d_ge_3nm=int(arrays['d_ge_3nm']),d_missing=int(arrays['d_missing']),phi_missing=arrays['phi_missing'].tolist())
    equal(summary,reported,'local_summary')
    for key,a in arrays.items():
        array_equal(a,outtables[rid+'|local_'+window+'_'+key],'local_histogram_cells')
    return summary,arrays

def check_run(rid,r,oldtables):
    loaded=[];bind=[]
    for kind in ['grid','fine']:
        p=BASE/r['inputs'][kind+'_npz'];m=json.loads(p.with_suffix('.json').read_text())
        assert sha(p)==r['inputs'][kind+'_npz_sha256']==m['npz']['sha256']
        assert m['run']==rid and m['sequence']==r['sequence'] and m['common_id']==r['common_id']
        assert m['status'] in (('REGRESSION_EXACT','CACHE_EXACT') if kind=='grid' else ('OVERLAP_EXACT',))
        with np.load(p,allow_pickle=False) as z:loaded.append({k:z[k] for k in z.files})
        bind.append({'path':str(p.relative_to(BASE)),'sha256':sha(p),'metadata_sha256':sha(p.with_suffix('.json'))})
        COUNTS['input_byte_hashes']+=1
    z,fine=loaded;rows=np.flatnonzero(z['time_ps']>0)
    array_equal(z['time_ps'][rows],500+1000*np.arange(350),'grid_time')
    array_equal(fine['time_ps'],100*np.arange(501),'fine_time')
    fullframes=make_frames(z);fineframes=make_frames(fine);frames=[fullframes[i] for i in rows]
    # Check overlap directly, including pointer-delimited contents.
    fine_index={float(t):i for i,t in enumerate(fine['time_ps'])}
    for i,t in enumerate(z['time_ps']):
        if float(t) not in fine_index:continue
        j=fine_index[float(t)]
        for k in ['P','lcc','comp_label','n_site0','n_site1','n_shared','box_nm','frame_index','d_nm','phi_deg']:
            array_equal(z[k][i],fine[k][j],'overlap_values')
        for a,b in [('eg_ptr',['eg_u','eg_v']),('sk_ptr',['sk_key']),('comp_ptr',['comp_size','comp_rank','comp_finite'])]:
            l,u=map(int,z[a][i:i+2]);ll,uu=map(int,fine[a][j:j+2])
            for k in b:array_equal(z[k][l:u],fine[k][ll:uu],'overlap_delimited')
        COUNTS['overlap_frames']+=1
    init=z if z['time_ps'][0]==0 else fine
    frame=fullframes[0] if z['time_ps'][0]==0 else fineframes[0]
    sz=frame['sizes'];union=init['n_site0'][0].astype(int)+init['n_site1'][0].astype(int)-init['n_shared'][0].astype(int)
    initial={'source':'grid_array' if init is z else 'fine_array','time_ps':float(init['time_ps'][0]),'n_components':len(sz),'n_singletons':int((sz==1).sum()),'lcc':float(sz.max()/N),'fraction_with_aromatic_partner':float((union>0).mean())}
    equal(initial,r['initial_0ps'],'initial')
    q=np.array([fr['sizes'].max()/N for fr in frames]);a=np.array([fr['aromatic_lcc'] for fr in frames]);pp=z['P'][rows].astype(int)
    bins=np.array([[int(fr['sizes'][(fr['sizes']>=lo)&(fr['sizes']<=hi)].sum()) for lo,hi in SIZE] for fr in frames],dtype=int)
    second=np.array([fr['sizes'][1] if len(fr['sizes'])>1 else 0 for fr in frames])
    times=np.r_[fine['time_ps'],z['time_ps'][z['time_ps']>50000]];sp=np.r_[fine['P'],z['P'][z['time_ps']>50000]]
    idx=np.flatnonzero(sp>0)
    span={'union_grid':True,'grid_points':len(times),'first_grid_point_ns':float(times[0]/1000),'last_grid_point_ns':float(times[-1]/1000),'first_sampled_spanning_point_ns':None,'last_sampled_nonspanning_point_before_ns':None,'sampling_step_there_ns':None,'status':'NOT_SAMPLED'}
    if len(idx):
        j=idx[0];span['first_sampled_spanning_point_ns']=float(times[j]/1000)
        if j==0:span['status']='SPANNING_AT_0PS'
        else:span.update(status='SAMPLED',last_sampled_nonspanning_point_before_ns=float(times[j-1]/1000),sampling_step_there_ns=round(float((times[j]-times[j-1])/1000),6))
    full=[b for b,l,u in BLOCKS if int(pp[l:u].sum())==u-l]
    org={'lcc_block_mean':{b:float(q[l:u].mean()) for b,l,u in BLOCKS},'lcc_main_mean':float(q[50:].mean()),
         'second_largest_block_mean':{b:float(second[l:u].mean()/N) for b,l,u in BLOCKS},
         'size_bin_fraction_block_mean':{b:(bins[l:u].sum(axis=0)/(N*(u-l))).tolist() for b,l,u in BLOCKS},
         'P_frames_block':{b:int(pp[l:u].sum()) for b,l,u in BLOCKS},'P_frames_main':int(pp[50:].sum()),'P_frames_companion':int(pp[:300].sum()),
         'P_fraction_main':float(pp[50:].mean()),'P_fraction_companion':float(pp[:300].mean()),
         'first_full_block_of_seven':full[0] if full else None,'first_full_block_of_main_six':next((v for v in full if v!='E0'),None),
         'first_sampled_spanning':span,'end_state':{'P_frames_B6':int(pp[300:].sum()),'lcc_mean_B6':float(q[300:].mean())}}
    equal(org,r['organisation'],'organization_summary')
    display=[0,.5,1,2,5,10,20,30,40,50];ii=[int(t*10) for t in display]
    qa=np.array([fr['sizes'].max()/N for fr in fineframes]);aa=np.array([fr['aromatic_lcc'] for fr in fineframes])
    aro={'lcc_block_mean':{b:float(a[l:u].mean()) for b,l,u in BLOCKS},'lcc_main_mean':float(a[50:].mean()),'display':{'times_ns':display,'lcc_qualified':qa[ii].tolist(),'lcc_aromatic':aa[ii].tolist()}}
    equal(aro,r['aromatic_graph'],'aromatic_summary')
    serial={'grid_time_ps':z['time_ps'][rows],'grid_lcc_qualified':q,'grid_lcc_aromatic':a,'grid_P':pp,'grid_size_bin_molecules':bins,'grid_second_largest_molecules':second,
            'fine_time_ps':fine['time_ps'],'fine_lcc_qualified':qa,'fine_lcc_aromatic':aa,'fine_P':fine['P']}
    for key,v in serial.items():array_equal(v,oldtables[rid+'|'+key],'organization_array_values')
    pool={}
    for key,fs,lag in [('lag1ns_grid1ns',frames,1),('lag1ns_fine',fineframes,10),('lag100ps_fine',fineframes,1)]:
        ct,ne,origin=pool_series(fs,lag)
        for suffix,value in [('tables',ct),('new_edges',ne),('new_edges_from_pool',origin)]:array_equal(value,oldtables[rid+'|pool_'+key+'_'+suffix],'pool_integer_series')
        if key=='lag1ns_grid1ns':
            cells={b:summarize_pool(ct[l:min(u,len(ct))],ne[l:min(u,len(ct))],origin[l:min(u,len(ct))]) for b,l,u in BLOCKS}
            cells['MAIN']=summarize_pool(ct[50:],ne[50:],origin[50:])
        else:
            cells={'S'+str(j):summarize_pool(ct[j*100:(j+1)*100],ne[j*100:(j+1)*100],origin[j*100:(j+1)*100]) for j in range(5)}
            cells['ALL']=summarize_pool(ct,ne,origin)
        equal(cells,r['pool'][key],'pool_summaries');pool[key]=cells
    locals={};histograms={}
    for win,rs in [('MAIN',rows[50:]),('E0',rows[:50])]:
        loc,hh=local_check(z,rs,r['local'][win],rid,win,oldtables);locals[win]=loc;histograms[win]=hh
    return {'organisation':org,'aromatic_graph':aro,'pool':pool,'local':locals,'hist':histograms},bind

def scalar(r,key):
    parts=key.split('.');head=parts[0]
    if head in ['lcc_qualified','lcc_aromatic']:
        o=r['organisation' if head=='lcc_qualified' else 'aromatic_graph']
        return o['lcc_main_mean'] if parts[1]=='MAIN' else o['lcc_block_mean'][parts[1]]
    if head=='second_largest':return r['organisation']['second_largest_block_mean'][parts[1]]
    if head=='P_frames':
        o=r['organisation'];return o['P_frames_'+parts[1].lower()] if parts[1] in ['MAIN','COMPANION'] else o['P_frames_block'][parts[1]]
    if head.startswith('size_bin_'):return r['organisation']['size_bin_fraction_block_mean'][parts[1]][SIZELABELS.index(head[len('size_bin_'):])]
    if head=='pool':
        o=r['pool'][parts[1]][parts[2]];name=parts[3]
        if name=='mean_per_frame':return o['pool_mean_per_frame']
        if name=='new_edges_from_pool_share':return o['from_pool_share']
        return o['outcome_fractions'][OUTCOMES.index(name)] if o['outcome_fractions'] else None
    if head=='local':
        o=r['local'][parts[1]];name=parts[2]
        if name.startswith('mean_'):return o['mean'][name[5:]]
        if name=='d_mean_nm':return o[name]
        return o['coarse_fraction_all_peptides' if name=='fraction_all' else 'coarse_fraction_among_both'][parts[3]]
    raise ValueError(key)

def sign(a):return 1 if min(a)>0 else -1 if max(a)<0 else 0

def main():
    doc=json.loads((OLD/'RESULTS.json').read_text());reg=json.loads((HERE.parent/'REGISTRATION_RESULT_1B.json').read_text())
    lock=json.loads((BASE/'READ_NOTE_1B_LOCK.json').read_text())
    assert sha(BASE/lock['read_note_file'])==lock['read_note_sha256']==doc['read_note']['sha256']
    assert sha(HERE.parent/'org_read_1b.py')==lock['program_sha256']==doc['program_sha256']
    assert doc['lock']==lock and lock['locked_utc']<doc['computed_utc']
    for name,h in reg['files_sha256'].items():assert sha(OLD/name)==h
    expected=set()
    for seq,tag,arms in [('KWW','slo',['A','H','HPRIME','OFF']),('WKW','slo',['A','OFF']),('WFD','r',['A','H','HPRIME','OFF']),('WDF','r',['A','OFF'])]:
        for arm in arms:
            for k in [1,2,3]:expected.add(f'{seq}_{tag}{k}_{arm}')
    assert set(doc['runs'])==expected=={r['run'] for r in doc['expected_runs']}
    assert len(doc['expected_runs'])==36 and not doc['run_notes']
    assert all(r['state']=='READ' and r['fine_grid']=='READ' for r in doc['expected_runs'])
    reconstructed={};bindings={}
    with np.load(OLD/'TABLES.npz',allow_pickle=False) as tables:
        for rid,r in sorted(doc['runs'].items()):
            reconstructed[rid],bindings[rid]=check_run(rid,r,tables)
            COUNTS['runs']+=1
            print('verified',rid,flush=True)
    for c in doc['contrasts']:
        assert c['state']=='COMPLETE' and all(c['paired'])
        assert len(c['starts'])==3
        for key,d in c['deltas'].items():
            av=[scalar(reconstructed[x],key) for x in c['runs_arm']];bv=[scalar(reconstructed[x],key) for x in c['runs_A']]
            dv=[None if a is None or b is None else float(a-b) for a,b in zip(av,bv)]
            calc={'arm':av,'A':bv,'delta':dv,'same_sign':bool(sign(dv)) if all(x is not None for x in dv) else None}
            equal(calc,d,'paired_contrasts')
        cats=[]
        for block,_,_ in BLOCKS:
            qa=[reconstructed[x]['organisation']['lcc_block_mean'][block] for x in c['runs_arm']]
            qb=[reconstructed[x]['organisation']['lcc_block_mean'][block] for x in c['runs_A']]
            aa=[reconstructed[x]['aromatic_graph']['lcc_block_mean'][block] for x in c['runs_arm']]
            ab=[reconstructed[x]['aromatic_graph']['lcc_block_mean'][block] for x in c['runs_A']]
            dq=[a-b for a,b in zip(qa,qb)];da=[a-b for a,b in zip(aa,ab)];sq,sa=sign(dq),sign(da)
            nq,na=min(qa+qb)>=.95,min(aa+ab)>=.95
            cat='NEAR_UPPER_BOUND_BOTH' if nq and na else 'NEAR_UPPER_BOUND_QUALIFIED' if nq else 'NEAR_UPPER_BOUND_AROMATIC' if na else 'SAME_DIRECTION' if sq and sa and sq==sa else 'OPPOSITE_DIRECTION' if sq and sa else 'QUALIFIED_SAME_SIGN_AROMATIC_NOT_REPRODUCED' if sq else 'UNRESOLVED'
            g={'category':cat,'delta_qualified':dq,'delta_aromatic':da,'direction_qualified':sq,'direction_aromatic':sa,'near_upper_bound_qualified':nq,'near_upper_bound_aromatic':na}
            equal(g,c['graph_sensitivity']['blocks'][block],'graph_categories');cats.append(cat)
        used=[x for x in cats if not x.startswith('NEAR_UPPER_BOUND')]
        overall='ALL_BLOCKS_NEAR_UPPER_BOUND' if not used else used[0] if len(set(used))==1 else 'VARIES_BY_BLOCK'
        equal(overall,c['graph_sensitivity']['overall'],'graph_overall')
        equal([b[0] for b,cc in zip(BLOCKS,cats) if cc.startswith('NEAR_UPPER_BOUND')],c['graph_sensitivity']['blocks_near_upper_bound'],'graph_block_membership')
    for row in doc['layout_support']:
        idx=list(CLASSES).index(row['class']);cells=[reconstructed[r]['pool'][row['grid']][row['window']] for r in row['runs']]
        starts=[c['class_records'][idx] for c in cells];ok=sum(n>=1000 for n in starts)>=2
        fractions=[(np.array(c['by_class'][idx])/n).tolist() if n>=1000 else None for c,n in zip(cells,starts)] if ok else None
        equal(starts,row['start_records'],'layout_support');equal(ok,row['reportable'],'layout_support');equal(fractions,row['outcome_fractions'],'layout_support')
    for row in doc['layout_consistency']:
        rr=reconstructed[row['run']]['pool'][row['grid']]
        cells=[rr[k] for k in (['E0','MAIN'] if row['grid']=='lag1ns_grid1ns' else ['ALL'])]
        counts={c:sum(v['class_records'][i] for v in cells) for i,c in enumerate(CLASSES)}
        equal(counts,row['records'],'layout_consistency');equal(sum(counts.values()),row['pool_records'],'layout_consistency')
        equal(all(counts[c]==0 for c in ['TWO_BY_TWO','E3','E4']),row['consistent_with_definition'],'layout_consistency')
    # Same-bin long table can be checked directly from independently rebuilt histograms.
    with (OLD/'SAME_BIN.tsv').open() as f: same=list(csv.DictReader(f,delimiter='\t'))
    for r in same:
        i=int(round(float(r['d_bin_low_nm'])*100));rid=r['start']+'_'+r['arm'];a=reconstructed[rid]['hist'][r['window']];b=reconstructed[r['start']+'_A']['hist'][r['window']]
        ca,cb=int(a['bin_count'][i]),int(b['bin_count'][i]);assert min(ca,cb)>=1000
        equal(ca,int(r['peptide_frames_arm']),'same_bin_rows');equal(cb,int(r['peptide_frames_A']),'same_bin_rows')
        for key,name in [('bin_sum_n0','n_site0'),('bin_sum_n1','n_site1'),('bin_sum_ns','n_shared')]:
            ma,mb=float(a[key][i]/ca),float(b[key][i]/cb)
            for col,val in [('mean_'+name+'_arm',ma),('mean_'+name+'_A',mb),('delta_'+name,ma-mb)]:equal(val,float(r[col]),'same_bin_rows')
    for s in doc['same_bin_summary']:
        seq,arm,win=s['sequence'],s['arm'],s['window'];ids=[r for r in doc['runs'] if doc['runs'][r]['sequence']==seq and doc['runs'][r]['arm']==arm]
        aa=np.array([reconstructed[r]['hist'][win]['bin_count'] for r in ids]);bb=np.array([reconstructed[doc['runs'][r]['common_id']+'_A']['hist'][win]['bin_count'] for r in ids])
        oka=(aa>=1000).sum(axis=0)>=2;okb=(bb>=1000).sum(axis=0)>=2;count=int(((aa>=1000)&(bb>=1000)&(oka&okb)).sum())
        for k,v in [('bins_reportable_in_arm',int(oka.sum())),('bins_reportable_in_A',int(okb.sum())),('bins_reportable_in_both',int((oka&okb).sum())),('start_rows_listed',count)]:equal(v,s[k],'same_bin_summary')
    evidence={'graph_category_counts':dict(Counter(v['category'] for c in doc['contrasts'] for v in c['graph_sensitivity']['blocks'].values())),
              'early_100ps_pool_records':sum(r['pool']['lag100ps_fine']['ALL']['pool_records'] for r in reconstructed.values()),
              'early_100ps_E1':sum(r['pool']['lag100ps_fine']['ALL']['class_records'][0] for r in reconstructed.values()),
              'early_100ps_DUAL':sum(r['pool']['lag100ps_fine']['ALL']['class_records'][1] for r in reconstructed.values()),
              'maximum_early_100ps_dual_per_run':max(r['pool']['lag100ps_fine']['ALL']['class_records'][1] for r in reconstructed.values()),
              'spanning_runs':sum(r['organisation']['first_sampled_spanning']['status']!='NOT_SAMPLED' for r in reconstructed.values()),
              'first_spanning_ns':min(r['organisation']['first_sampled_spanning']['first_sampled_spanning_point_ns'] for r in reconstructed.values() if r['organisation']['first_sampled_spanning']['first_sampled_spanning_point_ns'] is not None)}
    report={'status':'PASS_INDEPENDENT_SAVED_ARRAY_AUDIT','created_utc':datetime.now(timezone.utc).isoformat(),'verifier_sha256':sha(__file__),
            'sources':{str(p.relative_to(BASE)):sha(p) for p in [OLD/'RESULTS.json',OLD/'TABLES.npz',BASE/'READ_NOTE_1B_LOCK.json',BASE/lock['read_note_file'],HERE.parent/'org_read_1b.py',HERE.parent/'REGISTRATION_RESULT_1B.json']},
            'array_bindings':bindings,'checks':dict(COUNTS),'maximum_absolute_differences':dict(WORST),'manuscript_facts':evidence,
            'scope':'Existing 36-run graph, block, opportunity, endpoint, local/histogram and contrast outputs reconstructed from saved arrays. No original implementation imported; no new scientific estimand.',
            'not_covered':['original coordinate-to-edge extraction','winding-rank derivation from original coordinates','full scientific sampling adequacy','all rendered manuscript rounding','new MD or causal mediation']}
    (HERE/'VERIFICATION.json').write_text(json.dumps(report,ensure_ascii=False,indent=2)+'\n')
    print(json.dumps({'status':report['status'],'checks':report['checks'],'worst':report['maximum_absolute_differences'],'facts':evidence},ensure_ascii=False))

if __name__=='__main__':main()
