#!/usr/bin/env python3
"""Finite free-pentapeptide reader and six-start descriptive diagnostics.

Core r2-r4 observables match the tripeptide mathematical definitions. There is
no tripeptide atom-count guard, no equilibrium certificate, and no automatic MD
extension. Native coordinates are nm from low-level XTC, not MDA Angstrom units.
"""
from __future__ import annotations
import argparse
from collections import deque
from datetime import datetime, timezone
from decimal import Decimal
import hashlib
from itertools import combinations, product
import json
import math
from pathlib import Path
import numpy as np

COLS = ('d', 'phi_a', 'phi_b', 'theta_BBB')
SEVEN = ('d','phi_a','phi_b','theta_bbb','d_phi_a','d_phi_b','phi_a_phi_b')
EXTRAS = ('orientation_1_2','orientation_2_3','orientation_3_4','orientation_4_5',
          'BBB_1_2_3','BBB_2_3_4','BBB_3_4_5','B_nm','S_nm','R_nm','B_dot_S_nm2','cos_B_S')
GRIDS = {'primary': (0.,.05,40,0.,.10,20,-180.,30.,12,0.,10.,18),
         'sensitivity': (.025,.10,20,.05,.20,10,-165.,60.,6,5.,20.,9)}
SCHEMA = 'G4-free-penta36-descriptive-v1'


def need(ok, why):
    if not ok: raise ValueError(why)


def sha(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda:f.read(8<<20),b''): h.update(block)
    return h.hexdigest()


def load(path): return json.loads(Path(path).read_text())
def utc(): return datetime.now(timezone.utc).isoformat()


def atomic(path, value):
    p=Path(path); tmp=p.with_name(p.name+'.tmp')
    tmp.write_text(json.dumps(value,ensure_ascii=False,sort_keys=True,indent=2,allow_nan=False)+'\n')
    tmp.replace(p)


def canonical(value): return json.dumps(value,sort_keys=True,separators=(',',':'),allow_nan=False).encode()


def angle(points):
    a,b,c=np.asarray(points,dtype=float);u=a-b;v=c-b;den=np.linalg.norm(u)*np.linalg.norm(v)
    need(den>1e-24,'angle_degenerate')
    return float(np.degrees(np.arccos(np.clip(np.dot(u,v)/den,-1,1))))


def torsion(points):
    p0,p1,p2,p3=np.asarray(points,dtype=float);b0=p0-p1;b1=p2-p1;b2=p3-p2
    norm=np.linalg.norm(b1);need(norm>1e-12,'torsion_middle_bond_degenerate');unit=b1/norm
    v=b0-np.dot(b0,unit)*unit;w=b2-np.dot(b2,unit)*unit
    need(np.dot(v,v)>1e-24 and np.dot(w,w)>1e-24,'torsion_plane_degenerate')
    return float(np.degrees(np.arctan2(np.dot(np.cross(unit,v),w),np.dot(v,w))))


def validate_template(template):
    atoms=template['atoms'];need([a['index']for a in atoms]==list(range(1,len(atoms)+1)),'atom_indices')
    need(sorted({a['resid']for a in atoms})==[1,2,3,4,5],'exact_five_residues')
    need([next(a['resname']for a in atoms if a['resid']==i) for i in (1,5)]==['SER','SER'],'S_flanks')
    for i in range(1,6):
        for name in ('BB','SC1'):need(sum(a['resid']==i and a['name']==name for a in atoms)==1,'unique_'+str(i)+'_'+name)
    sites=template['aromatic_sites'];need(len(sites)==2,'two_aromatic_sites')
    for site in sites:
        ids=site['ordered_ids'];needed=[a['index']for a in atoms if a['resid']==site['resid'] and a['name'].startswith('SC')]
        need(ids==needed and all(atoms[i-1]['resname']=='TRP'for i in ids),'complete_TRP_site')
    need([site['resid']for site in sites] in ([2,3],[2,4],[3,4]),'registered_aromatic_layout')
    for v in template.get('virtual',[]):
        need(v['function']==2 and atoms[v['site']-1]['mass']==0,'mass_weighted_virtual_type')
        need(sum(atoms[i-1]['mass']for i in v['constructors'])>0,'virtual_constructor_mass')
    return atoms


def whole_frame(coordinates, box, template):
    xyz=np.asarray(coordinates,dtype=float);lengths=np.asarray(box,dtype=float)
    need(xyz.shape==(len(template['atoms']),3) and np.isfinite(xyz).all(),'finite_peptide_xyz')
    need(lengths.shape==(3,) and np.isfinite(lengths).all() and np.min(lengths)>0 and np.ptp(lengths)<=1e-6,'cubic_box')
    edges=set(tuple(sorted(e))for e in template['edges'])
    edges.update(tuple(sorted((v['site'],v['constructors'][0])))for v in template.get('virtual',[]))
    adjacency=[[]for _ in xyz]
    for i,j in sorted(edges):
        need(1<=i<=len(xyz) and 1<=j<=len(xyz) and i!=j,'edge_indices')
        d=xyz[j-1]-xyz[i-1];d-=lengths*np.floor(d/lengths+.5)
        need(np.all(np.abs(np.abs(d)-lengths/2)>1e-7),'half_box_tie')
        adjacency[i-1].append((j-1,d));adjacency[j-1].append((i-1,-d))
    whole=np.full_like(xyz,np.nan);whole[0]=xyz[0];queue=deque([0]);residual=0.
    while queue:
        i=queue.popleft()
        for j,d in adjacency[i]:
            proposed=whole[i]+d
            if np.isnan(whole[j]).any():whole[j]=proposed;queue.append(j)
            else:residual=max(residual,float(np.linalg.norm(whole[j]-proposed)))
    need(np.isfinite(whole).all() and residual<=1e-7,'whole_graph_closure')
    # Reconstruct zero-mass sites from the actual ITP constructor masses.
    for v in template.get('virtual',[]):
        masses=np.array([template['atoms'][i-1]['mass']for i in v['constructors']],dtype=float)
        whole[v['site']-1]=np.average(whole[np.array(v['constructors'])-1],axis=0,weights=masses)
    return whole,residual


def image_distance(whole, box):
    shifts=np.array([s for s in product((-1,0,1),repeat=3)if s!=(0,0,0)],dtype=float)*np.asarray(box)
    delta=whole[:,None,:]-whole[None,:,:]
    return float(np.sqrt(np.min(np.sum((delta[None,:,:,:]-shifts[:,None,None,:])**2,axis=-1))))


def observables(whole, box, template):
    atoms=template['atoms'];points={(a['resid'],a['name']):whole[a['index']-1]for a in atoms}
    bb=[points[(i,'BB')]for i in range(1,6)];sc=[points[(i,'SC1')]for i in range(1,6)]
    phis=[torsion([sc[i],bb[i],bb[i+1],sc[i+1]])for i in range(4)]
    thetas=[angle(bb[i:i+3])for i in range(3)]
    sites=template['aromatic_sites'];centres=[whole[np.array(s['ordered_ids'])-1].mean(axis=0)for s in sites]
    R=centres[1]-centres[0];lengths=np.asarray(box);mic=R-lengths*np.rint(R/lengths)
    # This is a physical-box agreement check, never a fictitious giant-box bypass.
    need(np.max(np.abs(R-mic))<1e-10,'aromatic_pair_image_inconsistent_with_whole_molecule')
    d=float(np.linalg.norm(R));independent=math.dist(centres[0].tolist(),centres[1].tolist())
    need(abs(d-independent)<1e-12,'independent_distance')
    B=points[(sites[1]['resid'],'BB')]-points[(sites[0]['resid'],'BB')]
    S=(centres[1]-points[(sites[1]['resid'],'BB')])-(centres[0]-points[(sites[0]['resid'],'BB')])
    need(np.max(np.abs(R-B-S))<1e-12,'B_plus_S_identity')
    bl,sl=float(np.linalg.norm(B)),float(np.linalg.norm(S));dot=float(np.dot(B,S));cos=dot/(bl*sl) if bl*sl>1e-15 else 0.
    need(abs(d*d-(bl*bl+sl*sl+2*dot))<1e-10,'squared_BS_identity')
    return np.array([d,phis[1],phis[2],thetas[1]]),np.array(phis+thetas+[bl,sl,d,dot,cos]),np.concatenate((B,S,R)),abs(d-independent)


def linear(value, origin, width, regular):
    v=Decimal(str(float(value)));o=Decimal(str(origin));w=Decimal(str(width));upper=o+w*regular
    if v<o:return 0
    if v>upper:return regular+1
    if v==upper:return regular
    return int((v-o)//w)+1


def periodic(value, origin, width, regular):
    rel=(Decimal(str(float(value)))-Decimal(str(origin)))%(Decimal(str(width))*regular)
    if rel<0:rel+=Decimal(str(width))*regular
    return int(rel//Decimal(str(width)))


def encode(values, grid='primary'):
    values=np.asarray(values,dtype=float);need(values.ndim==2 and values.shape[1]==4 and np.isfinite(values).all(),'geometry_matrix')
    do,dw,dn,jo,jw,jn,po,pw,pn,to,tw,tn=GRIDS[grid]
    out=[]
    for d,a,b,t in values:
        di=linear(d,do,dw,dn);dj=linear(d,jo,jw,jn);ai=periodic(a,po,pw,pn);bi=periodic(b,po,pw,pn);ti=linear(t,to,tw,tn)
        out.append((di,ai,bi,ti,dj*pn+ai,dj*pn+bi,ai*pn+bi))
    return np.asarray(out,dtype=np.int64),(dn+2,pn,pn,tn+2,(jn+2)*pn,(jn+2)*pn,pn*pn)


def histograms(values,grid):
    enc,counts=encode(values,grid)
    return {name:(np.bincount(enc[:,i],minlength=counts[i])/len(enc)).tolist()for i,name in enumerate(SEVEN)}


def mean_geometry(values):
    def cm(v):return float(np.degrees(np.arctan2(np.sin(np.radians(v)).mean(),np.cos(np.radians(v)).mean())))
    return dict(d=float(values[:,0].mean()),phi_a=cm(values[:,1]),phi_b=cm(values[:,2]),theta_BBB=float(values[:,3].mean()))


def tvd(a,b):return float(np.abs(np.asarray(a)-np.asarray(b)).sum()/2)


def describe(values,extras):
    need(values.shape==(10001,4) and extras.shape==(10001,len(EXTRAS)),'full200ns_arrays')
    kept=values[2500:];kept_extra=extras[2500:]
    windows={'analysis_50_200':slice(0,7501),'half_50_125':slice(0,3750),'half_125_200':slice(3750,7501),
             'block_50_100':slice(0,2500),'block_100_150':slice(2500,5000),'block_150_200':slice(5000,7501)}
    result={'status':'FIXED_TERM_EMPIRICAL_DISTRIBUTIONS','sampling_PASS':False,'analysis_frames':7501,'analysis_ns':[50,200],
            'half_frames':[3750,3751],'block_frames':[2500,2500,2501],'shared_endpoints_in_halves_or_blocks':False,'windows':{},'drift':{}}
    for name,s in windows.items():
        ex=kept_extra[s];means={}
        for i,col in enumerate(EXTRAS):
            if col.startswith('orientation_'):
                rad=np.radians(ex[:,i]);means[col]=float(np.degrees(np.arctan2(np.sin(rad).mean(),np.cos(rad).mean())))
            else:means[col]=float(ex[:,i].mean())
        result['windows'][name]={'n_frames':len(kept[s]),'means':mean_geometry(kept[s]),'extra_means':means,
                                 'histograms':{grid:histograms(kept[s],grid)for grid in GRIDS}}
    pairs=[('half_50_125','half_125_200'),*combinations(('block_50_100','block_100_150','block_150_200'),2)]
    for a,b in pairs:
        result['drift'][a+'__'+b]={grid:{name:tvd(result['windows'][a]['histograms'][grid][name],result['windows'][b]['histograms'][grid][name])for name in SEVEN}for grid in GRIDS}
    return result


def run_read(directory, output, root=None):
    directory=Path(directory).resolve();out=Path(output).resolve();out.mkdir(parents=True,exist_ok=True)
    root=Path(root).resolve() if root else directory.parent.parent
    plan=load(root/'inputs'/'INPUT_PLAN36.json');registered=[r for r in plan['runs']if r['run_id']==directory.name]
    need(len(registered)==1,'registered_run');identity=registered[0]
    build=load(directory/'BUILD_RECEIPT.json');md=load(directory/'TECHNICAL_COMPLETE.json')
    template=build['native_template'];atoms=validate_template(template);n=len(atoms)
    need(md['run_id']==build['run_id']==identity['run_id'] and md['ns']==identity['duration_ns']==200,'MD_identity_duration')
    need(md['status']=='TECHNICAL_COMPLETE','MD_complete')
    need(template==identity['native_template'] and build['source_plan_sha256']==sha(root/'inputs'/'INPUT_PLAN36.json'),'plan_template_binding')
    names=('BUILD_RECEIPT.json','TECHNICAL_COMPLETE.json','SOURCE_MANIFEST.json','peptide.itp','md.tpr','md.gro','md.log','md.xtc')
    source={name:sha(directory/name)for name in names}
    need(build['mother_ITP_sha256']==source['peptide.itp']==identity['inputs']['mother_itp']['sha256'],'mother_ITP_binding')
    for name,pin in md.get('files',{}).items():
        if name in source:need((pin if isinstance(pin,str)else pin['sha256'])==source[name],'MD_source_SHA:'+name)
    done=out/'READ_COMPLETE.json'
    if done.exists():
        result=load(done);need(result['source_sha256']==source,'completed_source_changed')
        for name,digest in result['output_sha256'].items():need(sha(out/name)==digest,'complete_output_changed:'+name)
        return result
    cutoffs=build['effective_cutoffs_nm'];need(set(cutoffs)=={'rlist','rcoulomb','rvdw'} and all(float(x)>0 for x in cutoffs.values()),'actual_cutoffs')
    needed=max(cutoffs.values());xtc=directory/'md.xtc';stat=xtc.stat();before=(stat.st_size,stat.st_mtime_ns)
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    rows=[];extra=[];bs=[];vol=[];min_image=math.inf;max_closure=0.;max_d_error=0.;last_xyz=None;last_box=None
    with XTCFile(str(xtc),'r')as stream:
        ordinal=0
        while True:
            try:frame=stream.read()
            except(EOFError,StopIteration):break
            need(ordinal<=10000 and abs(float(frame.time)-ordinal*20)<1e-4 and int(frame.step)==ordinal*1000,'XTC_time_step_grid')
            need(len(frame.x)==build['system_natoms'],'XTC_atom_inventory')
            matrix=np.asarray(frame.box,dtype=float);need(np.max(np.abs(matrix-np.diag(np.diag(matrix))))<1e-12,'orthogonal_box')
            box=np.diag(matrix);whole,res=whole_frame(np.asarray(frame.x[:n],dtype=float),box,template)
            image=image_distance(whole,box);need(image>needed,'self_image_distance_not_above_cutoffs')
            values,ex,vectors,error=observables(whole,box,template)
            need(np.isfinite(values).all() and np.isfinite(ex).all(),'finite_geometry')
            rows.append(values);extra.append(ex);bs.append(vectors);vol.append(float(np.prod(box)))
            min_image=min(min_image,image);max_closure=max(max_closure,res);max_d_error=max(max_d_error,error)
            last_xyz=np.asarray(frame.x[:n],dtype=float);last_box=box;ordinal+=1
    need(ordinal==10001,'XTC_frames_ne10001');stat=xtc.stat();need(before==(stat.st_size,stat.st_mtime_ns),'XTC_mutated')
    lines=(directory/'md.gro').read_text().splitlines();gro=np.array([[float(line[k:k+8])for k in (20,28,36)]for line in lines[2:2+n]])
    delta=last_xyz-gro;delta-=last_box*np.rint(delta/last_box);terminal=float(np.linalg.norm(delta,axis=1).max());need(terminal<=.002,'terminal_GRO_mismatch')
    values=np.asarray(rows);extras=np.asarray(extra)
    temp=out/'geometry.npz.tmp'
    with temp.open('wb')as f:np.savez_compressed(f,time_ns=np.arange(10001)*.02,geometry=values,extra=extras,BS_vectors=np.asarray(bs),volume_nm3=np.asarray(vol))
    temp.replace(out/'geometry.npz');report=describe(values,extras);atomic(out/'READOUT.json',report)
    result={'schema':SCHEMA,'status':'COMPLETE','science_scope':'RUN_GEOMETRY_READ_COMPLETE_SAMPLING_NOT_CERTIFIED','scientific_admission':False,'run_id':build['run_id'],
            'sequence':identity['sequence'],'model':identity['model'],'start':identity['start'],'UTC':utc(),'frames':10001,'analysis_frames':7501,
            'columns':list(COLS),'extra_columns':list(EXTRAS),'BS_vector_columns':['B_x','B_y','B_z','S_x','S_y','S_z','R_x','R_y','R_z'],
            'source_sha256':source,'reader_sha256':sha(__file__),'native_template_sha256':hashlib.sha256(canonical(template)).hexdigest(),
            'physical_26_image_all_frames':{'checked_frames':10001,'minimum_nm':min_image,'effective_cutoffs_nm':cutoffs,'strict_threshold_nm':needed},
            'closure_max_nm':max_closure,'independent_d_max_difference_nm':max_d_error,'terminal_GRO_MIC_max_nm':terminal,
            'sampling_PASS':False,'AA_CG_compatibility':'NOT_ASSESSED','automatic_extension':False,
            'output_sha256':{name:sha(out/name)for name in ('geometry.npz','READOUT.json')}}
    atomic(done,result);return result


def diagnose(directories, output):
    need(len(directories)==6,'six_starts_required');rows=[]
    for directory in directories:
        d=Path(directory);j=load(d/'READ_COMPLETE.json');need(sha(d/'geometry.npz')==j['output_sha256']['geometry.npz'],'unit_geometry_SHA')
        with np.load(d/'geometry.npz',allow_pickle=False)as a:
            need(a['geometry'].shape==(10001,4) and np.array_equal(a['time_ns'],np.arange(10001)*.02),'unit_geometry_grid')
            rows.append((j,a['geometry'][2500:].copy(),sha(d/'READ_COMPLETE.json')))
    rows.sort(key=lambda q:int(str(q[0]['start']).lstrip('sr')))
    need([int(str(q[0]['start']).lstrip('sr'))for q in rows]==[1,2,3,4,5,6],'unique_six_starts')
    need(len({(q[0]['sequence'],q[0]['model'],q[0]['native_template_sha256'])for q in rows})==1,'same_sequence_model_template')
    result={'schema':SCHEMA,'status':'SIX_START_EMPIRICAL_DIAGNOSTICS','sequence':rows[0][0]['sequence'],'model':rows[0][0]['model'],
            'groups':[[1,2,3],[4,5,6]],'group_comparison':'fixed_s1_s3_vs_s4_s6_empirical_only','equal_run_weight':1/6,'sampling_PASS':False,'AA_CG_compatibility':'NOT_ASSESSED',
            'source_runs':[{'run_id':q[0]['run_id'],'READ_COMPLETE_sha256':q[2],'geometry_sha256':q[0]['output_sha256']['geometry.npz']}for q in rows],
            'run_means':[mean_geometry(q[1])for q in rows],'grids':{},'UTC':utc()}
    for grid in GRIDS:
        hs=[histograms(q[1],grid)for q in rows];columns={}
        block_hs=[[histograms(q[1][s],grid)for q in rows]for s in (slice(0,2500),slice(2500,5000),slice(5000,7501))]
        for name in SEVEN:
            array=np.asarray([h[name]for h in hs]);first=array[:3].mean(axis=0);second=array[3:].mean(axis=0)
            block_h=[np.mean([h[name]for h in block],axis=0)for block in block_hs]
            columns[name]={'n_bins':array.shape[1],'run_histograms':array.tolist(),'equal_run_histogram':array.mean(axis=0).tolist(),
                           'fixed_three_vs_three_TVD':tvd(first,second),'three_block_histograms':[h.tolist()for h in block_h],
                           'block_pair_TVD':{str(i+1)+'_'+str(j+1):tvd(block_h[i],block_h[j])for i,j in combinations(range(3),2)}}
        result['grids'][grid]=columns
    atomic(output,result);return result


def summarize_root(root):
    root=Path(root).resolve();plan=load(root/'inputs'/'INPUT_PLAN36.json');out=root/'SCIENCE';out.mkdir(exist_ok=True)
    groups={}
    for r in plan['runs']:groups.setdefault((r['sequence'],r['model']),[]).append(r)
    need(set(groups)=={(s,m)for s in ('SKWWS','SWKWS','SWWKS')for m in ('M2','M3')},'six_registered_units')
    units={}
    for (seq,model),rows in groups.items():
        target=out/(seq+'__'+model+'.json')
        units[(seq,model)]=diagnose([root/'runs'/r['run_id']/'SCIENCE'for r in rows],target)
    comparisons={}
    for model in ('M2','M3'):
        for adjacent in ('SKWWS','SWWKS'):
            left=units[('SWKWS',model)];right=units[(adjacent,model)]
            # Cross-sequence starts are not paired; d/theta differences use independent run means.
            row={'direction':'SWKWS-minus-'+adjacent,'model':model,'sequence_starts_not_paired':True,'mean_contrasts':{},'distribution_TVD':{}}
            for metric in ('d','theta_BBB'):
                a=[r[metric]for r in left['run_means']];b=[r[metric]for r in right['run_means']];diff=[x-y for x in a for y in b]
                row['mean_contrasts'][metric]={'left_run_means':a,'right_run_means':b,'difference_of_equal_run_means':float(np.mean(a)-np.mean(b)),
                                              'all_cross_run_difference_range':[min(diff),max(diff)],'range_not_confidence_interval':True}
            for grid in GRIDS:
                row['distribution_TVD'][grid]={name:tvd(left['grids'][grid][name]['equal_run_histogram'],right['grids'][grid][name]['equal_run_histogram'])for name in SEVEN}
            comparisons[model+'__SWKWS-minus-'+adjacent]=row
    result={'schema':SCHEMA,'status':'COMPLETE','scientific_admission':False,'sampling_PASS':False,'AA_CG_compatibility':'NOT_ASSESSED',
            'units':6,'runs':36,'comparisons':comparisons,'source_units':{s+'__'+m:sha(out/(s+'__'+m+'.json'))for s,m in units},'UTC':utc()}
    atomic(out/'CONTRASTS.json',result);return result


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--run-dir');parser.add_argument('--out');parser.add_argument('--diagnose',nargs=6)
    parser.add_argument('--root');parser.add_argument('--run-id');parser.add_argument('--summarize',action='store_true')
    args=parser.parse_args()
    if args.root:
        need(bool(args.run_id)!=args.summarize,'choose_run_id_or_summarize')
        d=Path(args.root)/'runs'/args.run_id if args.run_id else None
        result=summarize_root(args.root)if args.summarize else run_read(d,d/'SCIENCE',args.root)
    else:
        need(bool(args.run_dir)!=bool(args.diagnose)and args.out,'choose_run_or_six_start_diagnosis')
        result=diagnose(args.diagnose,args.out)if args.diagnose else run_read(args.run_dir,args.out)
    print(json.dumps({k:result[k]for k in ('status','sampling_PASS')}))
