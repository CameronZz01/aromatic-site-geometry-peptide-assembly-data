"""N32 CG scientific adapter; production trajectory opens only after ROOT READ GO."""
import argparse,concurrent.futures,hashlib,json,math,os,sys,time
from functools import lru_cache
from pathlib import Path
import numpy as np
from frozen_math import require,compute_sites_frame,site_center_distances,site_partner_sets_with_residue_keys,partner_counts_from_residue_keys,local_observables
HERE=Path(__file__).resolve().parent
FIELDS=['d','phi_a','phi_b','theta_BBB','n1','n2','I_site','U','A','O','random_E_Jaccard']
BINS={'d':np.linspace(0,3,31),'phi_a':np.linspace(-180,180,13),'phi_b':np.linspace(-180,180,13),'theta_BBB':np.linspace(0,180,13)}
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(p,value):
 raw=(json.dumps(value,sort_keys=True,indent=2,allow_nan=False)+'\n').encode()
 if p.exists():require(p.read_bytes()==raw,'existing_output_differs:'+str(p));return
 with p.open('xb') as f:f.write(raw)
def topology(text,sequence):
 section='';atoms=[];edges=[];virtual=[]
 for line in text.splitlines():
  line=line.split(';',1)[0].strip()
  if not line or line.startswith('#'):continue
  if line.startswith('['):section=line.strip('[] ').strip();continue
  t=line.split()
  if section=='atoms':atoms.append({'resid':int(t[2]),'resname':t[3],'name':t[4],'mass':float(t[7]) if len(t)>7 else None})
  elif section in ['bonds','constraints']:edges.append((int(t[0])-1,int(t[1])-1))
  elif section=='virtual_sitesn':
   require(t[1]=='2','unexpected_virtual_function');v=int(t[0])-1;parents=[int(x)-1 for x in t[2:]];virtual.append((v,parents));edges.extend((v,q) for q in parents)
 require(len(atoms) in [13,15],'CG_TRP_topology_size')
 require([next(a['resname'] for a in atoms if a['resid']==k) for k in [1,2,3]]==[{'K':'LYS','W':'TRP'}[x] for x in sequence],'sequence_identity')
 select=[];counts=[]
 for r in [k+1 for k,x in enumerate(sequence) if x=='W']:
  inds=[i for i,a in enumerate(atoms) if a['resid']==r and a['name'].startswith('SC')];require(len(inds) in [4,5],'TRP_site_count');select.extend(inds);counts.append(len(inds))
 return atoms,edges,virtual,select,counts
def whole(xyz,box,edges):
 xyz=np.asarray(xyz,dtype=float);out=np.empty_like(xyz);out[0]=xyz[0];seen={0};queue=[0];graph=[set() for _ in xyz]
 for i,j in edges:graph[i].add(j);graph[j].add(i)
 for i in queue:
  for j in sorted(graph[i]):
   if j not in seen:
    d=xyz[j]-xyz[i];d-=box*np.round(d/box);out[j]=out[i]+d;seen.add(j);queue.append(j)
 require(len(seen)==len(xyz),'molecular_graph_disconnected')
 return out
@lru_cache(maxsize=None)
def random_jaccard(a,b):
 require(0<=a<=31 and 0<=b<=31,'partner_pool_domain')
 if a+b==0:return None
 denominator=math.comb(31,b)
 return sum(math.comb(a,k)*math.comb(31-a,b-k)/denominator*k/(a+b-k) for k in range(max(0,a+b-31),min(a,b)+1))
def frame(xyz,box,atoms,edges,virtual,select,counts):
 n=32;bpp=len(atoms);xyz=np.asarray(xyz[:n*bpp],dtype=float).reshape(n,bpp,3);sites=xyz[:,select,:].reshape(n*sum(counts),3)
 kernel=compute_sites_frame(sites,box,n,counts);_,_,partners,keys=site_partner_sets_with_residue_keys(sites,box,n,counts)
 counts_sum,part,_,_=partner_counts_from_residue_keys(n,keys.tolist());require(part==partners,'counts_partner_reconstruction')
 A=np.zeros(n,dtype=int)
 for key in keys:
  ru,rv=divmod(int(key),2*n);A[ru//2]+=1;A[rv//2]+=1
 d=site_center_distances(sites,box,n,counts);records=[]
 for i in range(n):
  x=whole(xyz[i],box,edges)
  for v,ps in virtual:
   weights=[atoms[j]['mass'] for j in ps];require(all(w and w>0 for w in weights),'virtual_constructor_mass')
   pred=np.average(x[ps],axis=0,weights=weights);require(float(np.linalg.norm(pred-x[v]))<0.004,'native_virtual_site_coordinate_inconsistent')
  geo=local_observables({'beads':[dict(a,evaluated_position_nm=p.tolist()) for a,p in zip(atoms,x)]})
  require(abs(geo['d']-d[i])<1e-10,'geometry_d_ne_frozen_site_kernel')
  a,b=partners[i];n1,n2=len(a),len(b);shared=len(a&b);union=len(a|b);require(union==n1+n2-shared,'union_identity')
  overlap=shared/union if union else float('nan');expected=random_jaccard(n1,n2)
  records.append([geo[k] for k in FIELDS[:4]]+[n1,n2,shared,union,int(A[i]),overlap,expected if expected is not None else float('nan')])
 values=np.asarray(records);covered=values[:,7]>0
 require(kernel['O_mean_covered_peptides']==(float(np.mean(values[covered,9])) if covered.any() else None),'O_ne_frozen_kernel')
 require(kernel['aromatic_partner_degree_all_peptides']==float(np.mean(values[:,7])) and kernel['residue_contact_degree_all_peptides']==float(np.mean(values[:,8])),'A_U_ne_frozen_kernel')
 summary={**kernel,'n1':float(np.mean(values[:,4])),'n2':float(np.mean(values[:,5])),'I_site':float(np.mean(values[:,6])),'random_E_Jaccard':float(np.mean(values[covered,10])) if covered.any() else None,'concentration_frame_mM':32000/(.602214076*np.prod(box))}
 return values,summary
def summarize(rows):
 out={'frames':len(rows)}
 for key in ['O_mean_covered_peptides','distance_mean_nm','residue_contact_degree_all_peptides','aromatic_partner_degree_all_peptides','n1','n2','I_site','random_E_Jaccard','O_coverage_fraction','concentration_frame_mM']:
  a=[r[key] for r in rows if r[key] is not None];out[key]=float(np.mean(a)) if a else None
 return out
def distributions(values):
 out={}
 for key,edges in BINS.items():
  data=values[:,:,FIELDS.index(key)].reshape(-1);require(np.isfinite(data).all() and data.min()>=edges[0]-1e-10 and data.max()<=edges[-1]+1e-10,'hist_domain:'+key)
  out[key]={'edges':edges.tolist(),'counts':np.histogram(data,bins=edges)[0].tolist()}
 for a,b in [('d','phi_a'),('d','phi_b'),('phi_a','phi_b')]:out[a+'__'+b]={'counts':np.histogram2d(values[:,:,FIELDS.index(a)].reshape(-1),values[:,:,FIELDS.index(b)].reshape(-1),bins=[BINS[a],BINS[b]])[0].astype(int).tolist(),'axes':[a,b]}
 return out
def read_one(row,out):
 out.mkdir(parents=True,exist_ok=True);result=out/'RESULT.json'
 if result.exists():
  old=json.loads(result.read_text());require(old['source_row_sha256']==hashlib.sha256(json.dumps(row,sort_keys=True).encode()).hexdigest() and old['candidate_sha256']==digest(HERE/'CANDIDATE.json'),'existing_result_source_or_candidate_changed')
  require(old['NPZ_sha256']==digest(out/'PEPTIDE_FRAMES.npz'),'existing_NPZ_changed');return old
 require(not any(out.iterdir()),'partial_output_requires_audit:'+str(out))
 from MDAnalysis.lib.formats.libmdaxdr import XTCFile
 p=Path(row['production_path']);xtc=p/'md.xtc';st=xtc.stat();expected=row['xtc_stat'];require(st.st_size==expected['size'] and st.st_mtime_ns==expected['mtime_ns'],'XTC_source_changed_before')
 require(digest(p/'md.tpr')==row['tpr_sha256'],'TPR_source_changed')
 require(digest(Path(row['itp']['path']))==row['itp']['sha256'] and digest(Path(row['md_pass']['path']))==row['md_pass']['sha256'],'ITP_or_native_MD_PASS_changed')
 atoms,edges,virtual,select,counts=topology(row['itp']['text'],row['run_id'].split('_')[1]);natoms=int(row['final_gro']['text'].splitlines()[1]);allvalues=[];rows=[];times=[]
 with XTCFile(str(xtc),'r') as fh:
  for index in range(30001):
   fr=fh.read();require(fr.x.shape==(natoms,3) and abs(float(fr.time)-index*20)<.05 and int(fr.step)==index*1000,'XTC_full_grid')
   if index%50!=25:continue
   box=np.asarray(fr.box,dtype=float);require(np.max(np.abs(box-np.diag(np.diag(box))))<1e-7,'orthorhombic_box_required');lengths=np.diag(box)
   v,s=frame(fr.x,lengths,atoms,edges,virtual,select,counts);allvalues.append(v);rows.append(s);times.append(float(fr.time))
  try:fh.read();raise RuntimeError('extra_XTC_frame')
  except (EOFError,StopIteration):pass
 require(len(rows)==600 and times==[500+1000*k for k in range(600)],'science_grid600')
 values=np.asarray(allvalues);np.savez_compressed(out/'PEPTIDE_FRAMES.npz',time_ps=np.asarray(times),values=values,fields=np.asarray(FIELDS))
 windows={}
 for name,start in [('primary',0),('late',300)]:
  sub=rows[start:start+300];windows[name]={'run_mean':summarize(sub),'blocks':[summarize(sub[k*50:(k+1)*50]) for k in range(6)],'distributions':distributions(values[start:start+300])}
 after=xtc.stat();require((after.st_size,after.st_mtime_ns)==(st.st_size,st.st_mtime_ns),'XTC_changed_during_read')
 value={'status':'N32_RUN_SCIENTIFIC_READ_COMPLETE_NOT_SAMPLING_CERTIFICATION','run_id':row['run_id'],'configuration':row['run_id'].split('_')[0],'sequence':row['run_id'].split('_')[1],'batch':row['run_id'].split('_')[2][0],'replicate':int(row['run_id'][-1]),'windows':windows,'frame_summaries':rows,'tpr_sha256':row['tpr_sha256'],'XTC_sha256':digest(xtc),'source_xtc_stat':expected,'source_row_sha256':hashlib.sha256(json.dumps(row,sort_keys=True).encode()).hexdigest(),'candidate_sha256':digest(HERE/'CANDIDATE.json'),'NPZ_sha256':digest(out/'PEPTIDE_FRAMES.npz'),'fields':FIELDS,'frame_count':600,'peptide_frame_count':19200,'no_R_or_association_graph':True}
 save(result,value);return value
def main():
 a=argparse.ArgumentParser();a.add_argument('--node',choices=['xb1n','xb3n','bj2n'],required=True);a.add_argument('--out',type=Path,required=True);a.add_argument('--go',type=Path,required=True);args=a.parse_args()
 candidate=HERE/'CANDIDATE.json';go=json.loads(args.go.read_text());require(go.get('read_authorized') is True and go.get('candidate_sha256')==digest(candidate),'ROOT_READ_GO_required')
 for pin in json.loads(candidate.read_text())['files']:require(digest(HERE/pin['path'])==pin['sha256'],'candidate_drift:'+pin['path'])
 source=json.loads((HERE/f'SOURCE_{args.node}.json').read_text());require(source['completed']==12,'technical_scope_incomplete');args.out.mkdir(parents=True,exist_ok=True)
 save(args.out/'READ_START.json',{'node':args.node,'pid':os.getpid(),'candidate_sha256':digest(candidate),'ROOT_GO_sha256':digest(args.go),'time_unix':time.time()})
 with concurrent.futures.ProcessPoolExecutor(max_workers=3) as pool:results=list(pool.map(read_one,source['rows'],[args.out/r['run_id'] for r in source['rows']]))
 save(args.out/'READ_FINAL.json',{'status':'ALL12_N32_SCIENTIFIC_READ_COMPLETE_NOT_INDEPENDENT_ACCEPTANCE','node':args.node,'runs':[{'run_id':r['run_id'],'RESULT_sha256':digest(args.out/r['run_id']/'RESULT.json')} for r in results],'n_runs':12})
if __name__=='__main__':main()
