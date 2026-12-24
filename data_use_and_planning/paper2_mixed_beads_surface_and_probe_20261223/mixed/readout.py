"""WFD26 PLAN_FIXED readout. Offline. The production path needs a complete dispatch and twelve unmodified local MD files."""
import os,sys,math,itertools,statistics,csv
from pathlib import Path
from tempfile import TemporaryDirectory
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from MDAnalysis.lib.formats.libmdaxdr import XTCFile
from gate import HERE,BASE,ENG,load,sha,save,spec,jobs,names,audit,require
R2=BASE/'paper2_cluster_contact_reanalysis_20261222'/'source'
V27=BASE/'paper2_manuscript_v0.27.2'/'source'
sys.path.insert(0,str(R2/'analysis'))
import cluster_contacts as r2
from cluster_labels import links
N=600
CUTS=(.55,.6,.65)
OLD=('Q5_TC5','Q4_SC4')
NEW=('Q5_SC4','Q4_TC5')
PACK=(1,2,3)
SITES=np.array([0,1,1,1,1,1,0,2,2,2,0,0])
beads=dict(original=OLD[0],adapted=OLD[1])
changes={'unmodified':'A','aromatic term':'H'}
def read(p):
    with p.open() as f:return list(csv.DictReader(f,delimiter='\t'))
def eq(a,b):return math.isclose(a,b,rel_tol=0,abs_tol=1e-8) or (math.isnan(a) and math.isnan(b))
def exposure(uv):
    """Unique directed (focal peptide, other peptide, site), counted on both sides of an aromatic contact."""
    i,j=uv.T
    keep=(i//12!=j//12)&(SITES[i%12]>0)&(SITES[j%12]>0)
    a,b=i[keep],j[keep]
    x,y=np.r_[a,b],np.r_[b,a]
    mask=np.unique(((x//12)*N+y//12)*2+SITES[x%12]-1)
    pair,counts=np.unique(mask//2,return_counts=True)
    u=np.bincount(pair//N,minlength=N)
    shared=np.bincount(pair[counts==2]//N,minlength=N)
    ok=u>0
    return [u.sum(),shared.sum(),(mask%2==0).sum(),(mask%2==1).sum(),
            (shared[ok]/u[ok]).mean() if ok.any() else np.nan]
def quantities(G,linked,U,I,O):
    return dict(G_pct=100*G,linked_pct=100*linked,U=U,I=I,one=U-I,sites=U+I,O_pct=100*O)
def event_summary(risk,con,tog,minimum):
    # Match r2, including available (shorter) history at the start.
    risk=risk[(risk[:,4]>10)&(risk[:,1]>=minimum/N-1e-8)]
    q=tog[(con[:,3]>10)&(con[:,1]>=minimum/N-1e-8),:20]
    full=q[np.isfinite(q).all(1)]
    require(int(risk[:,3].sum())==len(q),'event inventory')
    return dict(minimum=minimum,opportunities=len(risk),contacts=len(q),
                per1000=1000*len(q)/len(risk) if len(risk) else np.nan,complete=len(full),
                kept_pct=100*float(full.mean(1).mean()) if len(full) else np.nan)
def events(lab,edges):
    rows=[]
    with TemporaryDirectory(dir=HERE) as tmp:
        # r2 uses a fixed basename grammar. Restore actual identifiers in the caller.
        f=Path(tmp)/'WFD_r1_A.npz'
        np.savez(f,time=np.arange(350)+.5,label=lab,edge=np.concatenate(edges),
                 offset=np.cumsum([0]+list(map(len,edges))))
        for m in (30,6):
            _,ris,c,tog,_,_=r2.one((str(f),str(m)+'p'))
            rows.append(event_summary(ris,c,tog,m))
    return rows
def readout(path,n,full=True):
    rows={c:[] for c in CUTS}
    labs=[];edges=[]
    with XTCFile(str(path)) as x:
        require(x.n_atoms==n and len(x)==17501,'trajectory length')
        indices=range(17501) if full else range(25,17501,50)
        for idx in indices:
            if not full:x.seek(idx)
            fr=x.read()
            box=np.diag(fr.box).astype(float)
            require(fr.step==idx*1000 and abs(fr.time-idx*20)<1e-3 and np.all(box>0)
                    and np.all(np.diag(box)==fr.box) and np.isfinite(fr.x).all(),(path,idx))
            if idx%50!=25:continue
            coords=fr.x[:7200]
            w=np.mod(coords.astype(float),box)
            w[w>=box]=0
            tree=cKDTree(w,boxsize=box)
            for cutoff in (CUTS if idx>=2525 else (.60,)):
                i,j=links(coords,box,12,N,cutoff)
                mat=coo_matrix((np.ones(len(i)),(i,j)),shape=(N,N))
                label=connected_components(mat,directed=False)[1]
                if cutoff==.60:
                    labs.append(label)
                    edges.append(np.c_[i,j])
                if idx<2525:continue
                cnt=np.bincount(label)
                uv=tree.query_pairs(cutoff,output_type='ndarray')
                rows[cutoff].append([cnt.max(),N-(cnt==1).sum(),*exposure(uv)])
    require(len(labs)==350,'event grid')
    vals={}
    for cutoff,z in rows.items():
        require(len(z)==300,'readout grid')
        G,L,U,I,W,F,O=np.asarray(z).mean(axis=0)
        require(eq(W+F,U+I),'site balance')
        vals[cutoff]=dict(**quantities(G/N,L/N,U/N,I/N,O),W=W/N,F=F/N)
    return vals,events(np.asarray(labs),edges)

def diagonals():
    values={};events0={}
    for r in read(R2/'data'/'recount_three_cutoffs.tsv'):
        if r['seq']!='WFD' or r['arm'] not in 'AH':continue
        k=beads[r['beads']],int(r['start']),r['arm'],float(r['cutoff_nm'])
        require(k not in values,k)
        values[k]=dict(**quantities(float(r['G']),1-float(r['isolated']),float(r['U']),float(r['I']),float(r['O'])),
                       W=np.nan,F=np.nan)
    require(set(values)==set(itertools.product(OLD,PACK,'AH',CUTS)),'old coverage')
    for r in read(V27/'fig25/data/partners.tsv'):
        k=beads[r['beads']],int(r['packing']),{'retained':'A','removed':'H'}[r['aromatic_term']],.60
        v=values[k]
        for a,b in zip(('G_pct','U','I','one','O_pct','sites'),('largest_pct','U','shared','one_site','sharing_pct','site_contacts')):
            require(eq(v[a],float(r[b])),(k,a))
        v.update(W=float(r['N_W']),F=float(r['N_F']))
        require(eq(v['W']+v['F'],v['sites']) and eq(100-v['linked_pct'],float(r['isolated_pct'])),k)
    archive=R2/'data/contact_events/cco6.npz'
    require(sha(archive)==load(V27/'fig25/data/sha256.json')['cco6'],'event archive hash')
    with np.load(archive) as z:
        for i,name in enumerate(z['boxes']):
            b,n,seq,term,pack=name.split('|')
            if (n,seq)!=('600','WFD') or term not in changes:continue
            for m in (30,6):
                k=beads[b],int(pack),changes[term],m
                c=z['contact_box']==i
                require(k not in events0,k)
                events0[k]=event_summary(z['risk'][z['risk_box']==i],z['contact'][c],z['together'][c],m)
    require(set(events0)==set(itertools.product(OLD,PACK,'AH',(30,6))),'old events')
    for r in read(V27/'threshold_wfd.tsv'):
        if int(r['minimum']) not in (30,6):continue
        k=beads[r['bead']],int(r['packing']),changes[r['term']],int(r['minimum'])
        e=events0[k]
        require(e['complete']==int(r['n']) and eq(e['kept_pct'],float(r['connectivity'])),k)
    return values,events0

def same(x,y,ok=True):
    if not ok:return 'LOW_SUPPORT'
    if not math.isfinite(x) or not math.isfinite(y):return 'MISSING'
    if x==0 or y==0:return 'ZERO'
    return 'MATCH' if (x>0)==(y>0) else 'OPPOSITE'
def direction(x):
    require(len(x)==3,'packing count')
    return '+' if all(i>0 for i in x) else '-' if all(i<0 for i in x) else '?'
def classify(d):
    if d[OLD[0]]!='+' or d[OLD[1]]!='-':return 'unresolved_diagonals'
    return {'-+':'ring_setting','+-':'terminal_setting','--':'either_swap','++':'both_swaps'}.get(
        ''.join(d[b] for b in NEW),'unresolved')
def assemble(vals,ev):
    cells=OLD+NEW
    require(set(vals)==set(itertools.product(cells,PACK,'AH',CUTS)) and
            set(ev)==set(itertools.product(cells,PACK,'AH',(30,6))),'complete set required')
    runs=[dict(cell=b,packing=p,arm=a,cutoff=c,**v) for (b,p,a,c),v in vals.items()]
    events0=[dict(cell=b,packing=p,arm=a,**v) for (b,p,a,m),v in ev.items()]
    pairs=[];factor=[];signs=[];contact=[];summary=[]
    for c in CUTS:
        D={}
        for b,p in itertools.product(cells,PACK):
            a,h=(vals[b,p,k,c] for k in 'AH')
            delta={k:h[k]-a[k] for k in a}
            # G and one are integer counts / 180000; do not classify roundoff as a strict sign.
            d=D[b,p]=round(delta['G_pct']*1800)/1800
            one=round(delta['one']*180000)/180000
            require(eq(one,delta['sites']-2*delta['I']),(b,p,'identity'))
            pairs.append(dict(cutoff=c,cell=b,packing=p,G75=a['G_pct'],G0=h['G_pct'],D_pp=d,
                linked75=a['linked_pct'],d_one=one,d_sites=delta['sites'],d_I=delta['I'],
                d_U=delta['U'],d_O_pp=delta['O_pct'],match_G=same(one,d)))
            if c!=.60:continue
            for m in (30,6):
                x,y=(ev[b,p,k,m] for k in 'AH')
                diff=y['kept_pct']-x['kept_pct']
                ok=min(x['complete'],y['complete'])>=5
                contact.append(dict(cell=b,packing=p,minimum=m,d_one=one,complete75=x['complete'],complete0=y['complete'],
                    kept75=x['kept_pct'],kept0=y['kept_pct'],d_kept_pp=diff,d_rate=y['per1000']-x['per1000'],
                    match_kept=same(one,diff,ok)))
        dirs={b:direction([D[b,p] for p in PACK]) for b in cells}
        signs.append(dict(cutoff=c,**dirs,pattern=classify(dirs)))
        rows=[]
        for p in PACK:
            a,h,b,k=[D[bb,p] for bb in cells]
            rows.append(dict(cutoff=c,packing=p,**{bb:D[bb,p] for bb in cells},
                             ring_Q5=b-a,ring_Q4=h-k,terminal_TC5=k-a,terminal_SC4=h-b,
                             difference=(h-k)-(b-a)))
        factor.extend(rows)
        factor.append(dict(cutoff=c,packing='mean',**{k:statistics.mean(z[k] for z in rows)
                          for k in rows[0] if k not in ('packing','cutoff')}))
    for endpoint,rows,key in [('G',[r for r in pairs if r['cutoff']==.6],'match_G')]+[
        (f'kept_{m}',[r for r in contact if r['minimum']==m],'match_kept') for m in (30,6)]:
        counts={b:[r[key] for r in rows if r['cell']==b] for b in NEW}
        require(all(len(v)==3 for v in counts.values()),'six pairs')
        all6=sum(counts.values(),[])
        summary.append(dict(endpoint=endpoint,match=all6.count('MATCH'),opposite=all6.count('OPPOSITE'),
           low_support=all6.count('LOW_SUPPORT'),zero=all6.count('ZERO'),missing=all6.count('MISSING'),
           all6=all6.count('MATCH')==6,counterexamples=','.join(b for b,v in counts.items() if v.count('OPPOSITE')==3)))
    return dict(runs=runs,events=events0,pairs=pairs,contact_pairs=contact,factor=factor,signs=signs,checks=summary)

def main():
    data=load(Path(sys.argv[1]))
    rows,ok=audit(data)
    require(ok,'dispatch4 not verified; readout blocked')
    src=HERE/'raw'/'md'
    out=HERE/'accepted'
    require(not out.exists(),'results already present')
    require(set(f.name for f in src.glob('*.xtc'))=={n+'.xtc' for n in names},'all original trajectories required')
    for n in names:
        f=src/(n+'.xtc')
        result=data['jobs'][n]['stages']['md']
        require(not f.is_symlink() and f.stat().st_size==result['outputs']['md.xtc']['B'] and
                sha(f)==result['endpoint']['files']['md.xtc'],n+' trajectory identity')
    vals,ev=diagonals()
    for n in names:
        j=jobs[n]['job'];k=j['cell'],j['r'],j['arm']
        z,evt=readout(src/(n+'.xtc'),j['n'])
        for c in CUTS:vals[(*k,c)]=z[c]
        for e in evt: ev[(*k,e['minimum'])]=e
    tables=assemble(vals,ev)
    out.mkdir()
    for name,rows in tables.items():save(out/(name+'.tsv'),rows)
    save(out/'sources.tsv',[dict(file=f.name,sha256=sha(f)) for f in (Path(sys.argv[1]),Path(__file__),
         HERE/'gate.py',R2/'analysis/cluster_contacts.py',R2/'analysis/cluster_labels.py',
         R2/'data/recount_three_cutoffs.tsv',R2/'data/contact_events/cco6.npz',V27/'fig25/data/partners.tsv',V27/'threshold_wfd.tsv')])

if __name__=='__main__':main()

