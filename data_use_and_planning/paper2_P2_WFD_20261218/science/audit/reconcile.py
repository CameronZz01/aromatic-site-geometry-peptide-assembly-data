"""Compare arm and inferential tables from the main line to the independent full replay."""
from audit_results import *

v=json.loads((D/'verify.json').read_text())
arms_ref=v['arm']
cv=v['contrasts']
errors=[]
def same(x,y,key):
    if x is None or x=='NA':
        need(y is None or y in ('NA',''),key+' missing')
    else:
        e=abs(float(x)-float(y))
        need(e<1e-7,key+' '+str((x,y,e)))
        errors.append(e)
def table(name):
    return st_ts(S/name)
def verify_tables():
    levels=table('water/arm.tsv')
    need(len(levels)==24 and {x['arm']for x in levels}==arms_ref.keys(),'water roster')
    for x in levels:
        same(arms_ref[x['arm']]['W']/100,x['W'],x['arm']+' W')
    counts=table('contacts.tsv')
    need(len(counts)==48 and {(x['arm'],int(x['minimum']))for x in counts}=={(a,k)for a in arms_ref for k in (8,60)},'counts roster')
    for x in counts:
        q=arms_ref[x['arm']]['C'+x['minimum']]
        same(q['onset_groups'],x['m'],'m')
        same(q['all_RR']+q['mixed'],x['yes'],'yes')
        same(q['C']/100 if q['onset_groups'] else None,x['C'],'C')
        for k in ['pairs','onset_frames','all_RR','mixed','no_RR','onset_edges','RR']:
            same(q[k],x[k],k)
        same(q['largest_count'],x['max_count'],'max_count')
        same(q['largest_count']/q['onset_groups'] if q['onset_groups'] else None,x['max_weight'],'max_weight')
        same(q['RR']/q['onset_edges'] if q['onset_edges'] else None,x['edge_RR'],'edge_RR')
    groups=table('groups.tsv')
    unique=set()
    for x in groups:
        a=x['arm']; t=int(x['frame']);left=int(x['ca']);right=int(x['cb'])
        key=(a,t,left,right)
        need(key not in unique and left<right,'dup')
        unique.add(key)
        same(t+50.5,x['t_ns'],'group time')
    for a,q in arms_ref.items():
        with np.load(D/(a+'.npz'))as z:
            labels=z['rows'][:,0]; e=z['edge'];ix=z['ix']
        eligible={m:sum((np.bincount(y)>=m).sum()>=2 for y in labels[:-1])for m in (8,60)}
        for x in counts:
            if x['arm']==a:same(eligible[int(x['minimum'])],x['frames_with_pairs'],'frames_with_pairs')
        sub=[x for x in groups if x['arm']==a]
        need(len(sub)==q['C8']['onset_groups'],'group count')
        for x in sub:
            t,l,r=map(int,(x['frame'],x['ca'],x['cb']))
            p=labels[t]; pair=e[ix[t+1]:ix[t+2]]
            same(sum(p==l),x['size_a'],'size_a')
            same(sum(p==r),x['size_b'],'size_b')
            need(min(sum(p==l),sum(p==r))>=8,'small')
            i,j,rr=pair//1200,(pair//2)%600,pair%2
            keep=((p[i]==l)&(p[j]==r))|((p[i]==r)&(p[j]==l))
            same(keep.sum(),x['n_edges'],'n_edges')
            same(rr[keep].sum(),x['n_RR'],'n_RR')
            need(x['status']==('all_RR' if rr[keep].all() else 'mixed' if rr[keep].any() else 'no_RR'),'group flag')
            need(sorted(':'.join(map(str,pair))for pair in zip(i[keep],j[keep],rr[keep]))==sorted(x['edges'].split(';')),'molecule labels')

def report_check():
    from scipy.sparse import csr_matrix
    geo=json.loads((P/'validation/geometry/summary.json').read_text())
    blocks=table('blocks.tsv')
    arm=table('arms.tsv')
    lookup={}
    count=['pairs','onset_frames','m','yes','no_RR']
    for a,q in arms_ref.items():
        with np.load(D/(a+'.npz'))as z:
            L,I,U=z['rows'].astype(int).transpose(1,0,2)
            ix=z['ix'];E=z['edge']//2
        f=[]
        for t,(labels,i,u) in enumerate(zip(L,I,U)):
            e=E[ix[t]:ix[t+1]]
            h=np.sort(np.bincount(labels,minlength=600))
            p,r=e//600,e%600
            m=csr_matrix((np.ones(len(e),int),(p,r)),shape=(600,600))
            deg=np.bincount(np.r_[p,r],minlength=600)
            wedges=(deg*(deg-1)).sum()//2
            # Directed increasing paths i<j<k count each triangle once.
            closure=(m@m).multiply(m).sum()*3/wedges
            f.append(dict(degree=2*len(e)/600,components=(h>0).sum(),isolates=(h==1).sum(),second=h[-2]/600,
                closure=closure,U_all=u.mean(),I_all=i.mean(),no_arom=(u==0).mean(),G=h[-1]/600,O=(i[u>0]/u[u>0]).mean()))
        local=[x for x in blocks if x['arm']==a]
        need(len(local)==6,'block count')
        k={}
        for metric in f[0]:
            values=np.array([z[metric]for z in f])
            k[metric]=values.mean()
            for step,j in enumerate(local):
                same(values[50*step:50*(step+1)].mean(),j[metric],a+' '+metric)
                same(50.5+step*50,j['t0'],'t0')
                same(99.5+step*50,j['t1'],'t1')
        for bnd,level in [('300','primary300'),('30','water30')]:
            u=geo[level]['arms'][a]
            k['d_nm_'+bnd]=u['d_mean_nm']
            k['phi30_'+bnd]=u['phi_within_30deg_fraction']
        k.update(W=q['W']/100,C=q['C']/100)
        c=q['C8']
        k.update(pairs=c['pairs'],onset_frames=c['onset_frames'],m=c['onset_groups'],yes=c['mixed']+c['all_RR'],no_RR=c['no_RR'])
        lookup[a]=k
        row,=[j for j in arm if j['arm']==a]
        for y,n in k.items():same(n,row[y],a+' '+y)
    for z in table('levels.tsv'):
        selected=[q for a,q in lookup.items() if a.endswith('k'+z['k']+'_'+z['band'])]
        need(len(selected)==6,'levels')
        for k in selected[0]:
            if k in count:same(sum(x[k]for x in selected),z['pool_'+k],k)
            else:same(mean(float(x[k])for x in selected),z[k],k)
    labels={'mean_D':'D','RF':'R_F','RN':'R_N'}
    for metric in ('degree','U_all','I_all','closure','second'):
        tmp={a:{'G':float(x[metric])*(100 if metric in ['closure','second']else 1)}for a,x in lookup.items()}
        cv[metric]=compute(tmp)['G']
    trials=table('contrasts.tsv')
    need(len(trials)==54,'contrast count')
    for x in trials:
        k=x['contrast'];q=cv[x['metric']][labels.get(k,k)]
        for n,v in zip(('mean','sd','lo','hi','n_pos','n_neg','support'),
                         (q['mean'],q['sd'],*q['ci95'],sum(x>0 for x in q['start']),sum(x<0 for x in q['start']),1)):
            same(v,x[n],k+' '+n)
        for i in range(6):
            same(q['start'][i],x['s'+str(i+1)],k+' seed')
            same(q['leave_one_out'][i],x['omit'+str(i+1)],k+' omit')
    rem=table('residual.tsv')
    need(len(rem)==12,'residual')
    for x in rem:
        k=x['metric'];j=x['contrast'];r=cv[k][labels[j]]
        s=r['H/'+x['divisor']]
        for n,v in zip(('mean','H','delta','bonf_lo','bonf_hi'),(r['mean'],s['delta']*int(x['divisor']),s['delta'],*r['ci9875'])):
            same(v,x[n],k+' '+n)
        if k=='C':
            same(min(c['C8']['onset_groups']for a,c in arms_ref.items()if a.endswith(j[1])),x['minimum_m'],'support')
        need(x['decision']=={'negative':'large_negative','unresolved':'undecided','small':'small','positive':'large_positive'}[s['status']],'decision')

if __name__=='__main__':
    verify_tables();report_check()
    files=['water/arm','groups','contacts','blocks','levels','arms','contrasts','residual']
    obs=dict(status='PASS',scope='numeric agreement only',n_checked=len(errors),max_error=max(errors),
             at=timestamp(),pins={p:sha(S/p) for p in [*(x+'.tsv'for x in files),'audit/reconcile.py','audit/verify.json']})
    with (D/'reconciliation.json').open('x')as f:json.dump(obs,f,indent=2)
    print(obs)
