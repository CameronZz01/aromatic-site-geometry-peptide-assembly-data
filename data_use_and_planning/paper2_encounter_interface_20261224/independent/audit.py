"""Rebuild positive frames independently. Old edge lists are used only for equality tests."""
from bind import *
import bind
def ids(s):return [int(i) for i in s.split(',')]
def audit(a):
    r,z=a
    name=r['name']
    d,mask=args(r)
    prev=D/'core'/(name+'.npz')
    need(sha(prev)==r['checked']['digest'],name)
    with np.load(prev,allow_pickle=False) as old:
        offsets,edges,wd,dat=[old[k] for k in ('offset','edge','w','data')]
        need(np.array_equal(old['ps'],np.arange(1251)*20) and offsets.shape==(1252,) and offsets[0]==0 and offsets[-1]==len(edges),name)
    idx=([int(z['trr_i'])],[int(z['trr_j'])])
    hood=(ids(z['trr_A']),ids(z['trr_B']))
    members=(idx,hood,(r['a'],r['b']))
    sets=[(set(l),set(h)) for l,h in members[:2]]
    first=None
    occ=np.zeros((2,4),int)
    ab=np.empty(90000,'i4')
    nedge=0
    rows=[];waters=[]
    with XTCFile(str(d/'md.xtc'),'r') as xp, TRRFile(str(d/'md.trr'),'r') as tp:
        need(len(xp)==1251 and len(tp)==51,name)
        for f in range(1251):
            ps=f*20
            xt=xp.read();b=check(xt,7200,ps)
            n=bind.kern.raw(ptr(xt.x),ptr(b),ptr(mask),ptr(ab))
            need(0<=n<=90000 and dat[f,0]==int(n>0) and dat[f,1]==n and n==offsets[f+1]-offsets[f],(name,ps,n))
            if n:
                need(ps>0 and np.array_equal(np.sort(ab[:n]),np.sort(edges[offsets[f]:offsets[f+1]])),(name,ps,'edge'))
                pairs=sorted(divmod(c//2,600) for c in ab[:n].tolist())
                states=[max((i in left)+(j in right) for i,j in pairs)+1 for left,right in sets]
                nedge+=n
                if first is None:first=(ps,*states,','.join(f'{i}:{j}' for i,j in pairs))
            else:states=[0,0]
            if f:
                occ[0,states[0]]+=1;occ[1,states[1]]+=1
                rows.append((name,ps,n,*states))
            if f%25==0:
                tr=tp.read()
                need(tr.hasx and np.array_equal(b,check(tr,r['n'],ps)) and np.max(np.abs(physical(tr)-xt.x))<.00051,(name,ps))
                w=np.zeros(600,'i4')
                bind.kern.wet(ptr(tr.x),ptr(b),ct.c_int(len(tr.x)-9846),ptr(w))
                values=[float(w[g].mean()/8) for lr in members for g in lr]
                aa,bb=values[-2:]
                need(np.max(np.abs(wd[f//25]-np.array([aa,bb,(aa+bb)/2,w.mean()/8])))<2e-15,(name,ps,'water'))
                waters.append([name,ps,*values])
    if first is None:first=('',0,0,'')
    need(np.all(occ.sum(axis=1)==1250) and np.all(occ[:,0]==1250-dat[:,0].sum()),name)
    return ([name,*first,nedge,*occ.ravel().tolist()],rows,waters)
def emit(file,header,rows):
    with (BASE/file).open('x',newline='') as fp:
        w=csv.writer(fp,delimiter='\t',lineterminator='\n')
        w.writerow(header.split())
        w.writerows(rows)
def entry():
    records=bound()
    starts={s['name']:s for s in table(BASE/'initial.tsv')}
    for s in starts.values():
        need(all(v=='1' for k,v in s.items() if '_match_' in k) and all(float(s[t+'_max_dist_ref_nm'])==0 for t in ('trr','xtc')),s['name'])
    need(set(records)==set(starts),'roster')
    arms=[];frames=[];waters=[]
    with pool() as proc:
        for i,(arm,rows,water) in enumerate(proc.map(audit,[(r,starts[r['mother']+'_v1_to25']) for r in records.values()]),1):
            arms.append(arm);frames.extend(rows);waters.extend(water)
            if i==1 or i%12==0:print(stamp(),i,flush=True)
    need(len(frames)==120000 and len(waters)==4896,'counts')
    emit('arms.tsv','name first_ps index neighborhood first_edges edge_total index_none index_bypass index_one index_both neighborhood_none neighborhood_bypass neighborhood_one neighborhood_both',arms)
    emit('frames.tsv','name ps n_edges index neighborhood',frames)
    emit('water.tsv','name ps index_a index_b neighborhood_a neighborhood_b group_a group_b',waters)
    print('all edge labels OK',sum(a[5] for a in arms),len(waters))
if __name__=='__main__':entry()
