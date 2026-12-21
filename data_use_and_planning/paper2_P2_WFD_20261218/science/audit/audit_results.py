"""Recompute WFD P2a contrasts in percentage points independently of the report layer."""
from recount import *
from statistics import mean,stdev

def st_ts(p):
    with p.open()as f:return list(csv.DictReader(f,delimiter='\t'))

def component_contact(labels,ix,edges,minimum):
    # Original components at t, direct molecule edges at s; one outcome for each original pair.
    obs=[]
    for t,comp in enumerate(labels[:-1]):
        sizes=np.bincount(comp,minlength=600)
        eligible=np.flatnonzero(sizes>=minimum)
        codes=edges[ix[t+1]:ix[t+2]]
        a,b=comp[codes//1200],comp[(codes//2)%600]
        r=(a!=b)&(sizes[a]>=minimum)&(sizes[b]>=minimum)
        multi=defaultdict(list)
        for q,z,y in zip(a[r],b[r],codes[r]):
            multi[min(q,z),max(q,z)].append(int(y%2))
        total=len(multi)
        nfull=sum(all(v)for v in multi.values())
        nnone=sum(not any(v)for v in multi.values())
        obs.append([math.comb(len(eligible),2),total,nfull,total-nfull-nnone,nnone,int(r.sum()),int((codes[r]%2).sum())])
    tab=np.array(obs)
    opp,m,yes,mix,no,links,aromatic=map(int,tab.sum(0))
    return {'pairs':opp,'onset_frames':int((tab[:,1]>0).sum()),'onset_groups':m,'all_RR':yes,'mixed':mix,'no_RR':no,
            'largest_count':int(tab[:,1].max()),'onset_edges':links,'RR':aromatic,'C':100*(yes+mix)/m if m else None}

def one(a,check,primary_only):
    fn=D/(a+'.npz')
    with np.load(fn)as z:
        comp,num,den=z['rows'].astype(int).transpose(1,0,2)
        counts=z['counts'];e=z['edge'];ix=z['ix'];idx=z['grid']
        identity=dict(input_start=str(z['started']),water_input_start=str(z['water_at']),end=str(z['ended']),audit_sha=sha(fn))
    need(np.all((den>0).any(1)),a+' empty frame')
    O=[mean((n[d>0]/d[d>0]).tolist())for n,d in zip(num,den)]
    G=[np.bincount(j).max().item()/600 for j in comp]
    data=dict(O=100*mean(O),G=100*mean(G),edges=len(e),
              aromatic=int((e%2).sum()),**identity)
    if not primary_only:
        part=counts[:,:,masks];ar=(part>0).mean(2)
        W=ar[idx%10==0].mean()
        C8=component_contact(comp,ix,e,8);C60=component_contact(comp,ix,e,60)
        data.update(W=100*float(W),C=C8['C'],C8=C8,C60=C60)
    if check:
        core=S/'core'/(a+'.npz')
        waterfile=S/'water'/(a+'.npz')
        with np.load(core)as z:
            t,i,j,b=z['edge'].astype(int).T
            need(np.all(i<j) and np.isin(b,[0,1]).all() and np.all((t>=0)&(t<300)),a+' invalid edge')
            key=t*720000+(600*i+j)*2+b
            expected=np.repeat(np.arange(300),np.diff(ix))*720000+e
            need(np.array_equal(np.sort(key),expected),a+' edges flags')
            need(np.array_equal(z['comp'],comp),a+' members')
            for name,trial in [('O',O),('G',G)]:
                err=float(np.max(abs(z[name]-trial)))
                need(err<1e-11,a+' '+name+' '+str(err))
                data[name+'_max_error']=err
            for name,trial in [('I',num),('U',den)]:
                if name in z:
                    need(np.array_equal(z[name],trial),a+' '+name)
                    data[name+'_verified']=True
        data.update(core_sha=sha(core))
        if primary_only:return data
        with np.load(waterfile)as z:
            need(np.array_equal(z['i'],idx),a+' water frame IDs')
            need(np.array_equal(z['water_count'][:,1],counts),a+' water counts at 0.60')
            need(np.array_equal(z['w'],ar) and np.array_equal(z['n'],part.mean(2)),a+' water rates')
        data.update(core_sha=sha(core),water_sha=sha(waterfile))
    return data

def contrast(vals):
    x=mean(vals);sd=stdev(vals)
    ans=dict(start=vals,mean=x,sd=sd,leave_one_out=[mean(vals[:i]+vals[i+1:])for i in range(6)])
    for key,coef in [('ci95',2.570581835636305),('ci9875',3.8100047)]:
        dx=coef*sd/math.sqrt(6)
        ans[key]=[x-dx,x+dx]
    return ans

def compute(data):
    output={}
    w=[float(x['pct_water']) for x in st_ts(P/'surface/paired_k5_minus_k25.tsv')
       if x['nm']=='0.6' and x['scope']=='all' and x['group']=='aromatic']
    h=dict(W=abs(mean(w)),C=abs(mean([100*(11/30-1),100*(17/32-16/17),100*(11/23-1)])))
    for key in ('O','G','W','C'):
        if key not in next(iter(data.values())):continue
        obj=output[key]={}
        # full N5, F5, N25, F25 weights; all in pp.
        directions={'D5':(1,-1,0,0),'D25':(0,0,1,-1),'D':(.5,-.5,.5,-.5),'R_N':(1,0,-1,0),'R_F':(0,1,0,-1),'interaction':(1,-1,-1,1)}
        for label,weights in directions.items():
            d=[];gates={div:True for div in [4,5,3]}
            for i in range(1,7):
                z=[(weight,data[f's{i}_k{k}_{band}'])for (k,band),weight in zip(((5,'N'),(5,'F'),(25,'N'),(25,'F')),weights)if weight]
                if all(r[key] is not None for _,r in z):d.append(math.fsum(weight*r[key]for weight,r in z))
                if key=='C':
                    for div in gates:
                        gates[div]&=all(r['C8']['onset_groups']>100*div/h['C'] and r['C8']['onset_frames']>=2 for _,r in z)
            if len(d)!=6:
                obj[label]={'missing':True};continue
            info=obj[label]=contrast(d)
            if key in h and label.startswith('R'):
                lo,hi=info['ci9875']
                for div,good in gates.items():
                    k=h[key]/div
                    info['H/'+str(div)]={'delta':k,'status':('NA' if not (good and gates[4] and info['sd']>0)
                           else 'small' if lo>-k and hi<k else 'negative' if hi<-k else 'positive' if lo>k else 'unresolved')}
    return output

if __name__=='__main__':
    mode=sys.argv[1]
    need(mode in ['primary','compare_primary','derive','verify'],'mode')
    t=timestamp()
    data={a:one(a,mode in ['verify','compare_primary'],mode in ['primary','compare_primary'])for a in arms}
    result=compute(data)
    out=dict(time=t,end=timestamp(),mode=mode,units='percentage points',arm=data,contrasts=result,
             edges=sum(x['edges']for x in data.values()),aromatic=sum(x['aromatic']for x in data.values()),
             source={f:sha(D/f) for f in ('cell.cpp','cell.dylib','recount.py','audit_results.py')})
    with (D/(mode+'.json')).open('x')as f:json.dump(out,f,indent=2,allow_nan=False)
    print(mode,len(data),out['edges'],out['aromatic'])
