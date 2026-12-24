"""Averages of the native-bead runs with equal frame and start weights: H - A per version, then native - adapted."""
from measure_native import *
import pandas as pd

WINDOWS=[(50,350)]+[(i,i+50) for i in range(0,350,50)]
COMMON={'q':'q','R_phi':'R','d_nm':'d','O':'share','G':'lcc','I':'I','U':'U',
        'noarom':'noarom','degree':'degree','closure':'transitivity','second':'lcc2',
        'components':'components','isolate_fraction':'isolate_fraction','d10':'d10','d25':'d25',
        'd50':'d50','d75':'d75','d90':'d90'}
EXTRA=['W','n_water','W_Trp','W_Phe','q_FD','edges']
METRICS=list(COMMON)+EXTRA

def history():
    check_inputs()
    old=pd.read_csv(OLD/'results/run_windows.tsv',sep='\t')
    frame=pd.read_csv(OLD/'results/frames.tsv',sep='\t')
    data=[]
    packages={'A':'second_paper_G6_AOFF12_20261022','H':'second_paper_G6_singleterm6_20261024'}
    for name in ARMS:
        arm=name[-1]
        log=P.parent/'paper2_P1_continuation_and_packing_originals_20261217/bj1'/packages[arm]/'runs'/('WFD_'+name)/'md.log'
        version=engine(log)
        subset=frame[(frame.run=='WFD_'+name)&(frame.i<350)].sort_values('i')
        need(np.array_equal(subset.t_ns*1000,TIMES) and (subset.N==N).all(),'historical grid')
        for lo,hi in WINDOWS:
            x,=old[(old.run=='WFD_'+name)&(old.lo==lo)&(old.hi==hi)].to_dict('records')
            need(x['frames']==hi-lo and x['k']==(75 if arm=='A' else 0),'historical windows')
            for key,col in COMMON.items():
                if col not in subset:
                    need(col in ['d10','d25','d50','d75','d90'],col)
                    continue
                need(abs(subset[col].iloc[lo:hi].mean()-x[col])<1e-8,(name,col))
            data.append(dict(name=name,start=int(name[1]),arm=arm,model='adapted',engine=version,r_nm=.60,
                             lo=lo,hi=hi,frames=hi-lo,**{key:x[col] for key,col in COMMON.items()},
                             edges=subset.edges.iloc[lo:hi].mean()))
    return pd.DataFrame(data)

def native(row):
    name=row['name']
    path=D/(name+'.npz')
    need(sha(path)==row['sha256'],name+' digest')
    with np.load(path) as z:
        need(np.array_equal(z['t_ps'],TIMES) and np.array_equal(z['r_nm'],R)
             and np.array_equal(z['graph_keys'],GRAPH),name+' grid')
        d,ang=z['d_nm'].astype(float),z['phi'].astype(float)
        I,U,graph,wc=(z[k] for k in ('I','U','graph','water_count'))
    need(d.shape==(350,N) and ang.shape==(350,N,2) and I.shape==U.shape==(350,3,N)
         and wc.shape==(350,3,N,12) and graph.shape==(350,3,len(GRAPH)),'dimensions')
    need(np.isfinite(d).all() and np.isfinite(ang).all() and np.isfinite(graph).all(),'finite')
    q=(abs((ang-[12.3-180,15.9-180]+180)%360-180)<=30).mean(axis=1)
    r_phi=abs(np.exp(1j*np.deg2rad(ang[:,:,0])).mean(axis=1))
    hist=[]
    for k,key,edges in [(d,'d_nm',np.arange(0,3.01,.05)),(ang[:,:,0],'phi_deg',np.arange(-180,181,5))]:
        vals=k[50:].ravel()
        counts=np.histogram(vals,bins=edges)[0]
        need(counts.sum()==300*N,'histogram')
        hist.extend(dict(name=name,variable=key,left=lo,right=hi,count=n,fraction=n/len(vals))
                    for lo,hi,n in zip(edges[:-1],edges[1:],counts))
    frames=[]
    windows=[]
    for h,r in enumerate(R):
        g=pd.DataFrame(graph[:,h],columns=GRAPH)
        g['name']=name
        g['r_nm']=r
        g['t_ps']=TIMES
        g['q'],g['q_FD'],g['R_phi']=q[:,0],q[:,1],r_phi
        g['I'],g['U']=I[:,h].mean(1),U[:,h].mean(1)
        g['noarom']=(U[:,h]==0).mean(1)
        g['O_den']=(U[:,h]>0).sum(1)
        g['isolate_fraction']=g.isolates/N
        g['d_nm']=d.mean(1)
        counts=wc[:,h][:,:,AR]
        g['W'],g['n_water']=(counts>0).mean((1,2)),counts.mean((1,2))
        g['W_Trp'],g['W_Phe']=(counts[:,:,:5]>0).mean((1,2)),(counts[:,:,5:]>0).mean((1,2))
        O=np.nanmean(np.divide(I[:,h],U[:,h],out=np.full((350,N),np.nan),where=U[:,h]>0),axis=1)
        need(np.allclose(g.O,O,rtol=0,atol=1e-14) and np.array_equal(g.degree,g.edges/300),'O and degree')
        frames.append(g)
        for lo,hi in WINDOWS:
            sub=g.iloc[lo:hi]
            qs=np.quantile(d[lo:hi].ravel(),[.1,.25,.50,.75,.90])
            vals={k:sub[k].mean() for k in METRICS if k in sub}
            vals.update(dict(zip(['d10','d25','d50','d75','d90'],qs)))
            windows.append(dict(name=name,start=int(name[1]),arm=name[-1],model='native',engine=row['engine'],
                                r_nm=r,lo=lo,hi=hi,frames=hi-lo,**vals))
    return pd.concat(frames,ignore_index=True),pd.DataFrame(windows),pd.DataFrame(hist)

def contrasts(w):
    index=['model','r_nm','lo','hi','start']
    grouped=w.set_index(index+['arm'])[METRICS]
    need(not grouped.index.has_duplicates and len(grouped)==192,'paired grid')
    delta=grouped.xs('H',level='arm')-grouped.xs('A',level='arm')
    cross=delta.xs(('native',.6),level=['model','r_nm'])-delta.xs(('adapted',.6),level=['model','r_nm'])
    cross=cross.reset_index().assign(r_nm=.6,model='native_minus_adapted').set_index(index)
    pairs=pd.concat([delta,cross]).sort_index().reset_index()
    need(len(pairs)==120 and pairs[list(COMMON)].notna().all().all(),'complete pairs')
    need(pairs.loc[pairs.model=='native',METRICS].notna().all().all(),'native quantities')
    key=index[:-1]
    mean=pairs.groupby(key)[METRICS].mean().reset_index()
    need(len(mean)==40 and pairs.groupby(key).size().eq(3).all(),'three starts')
    gate=[]
    for (kind,r),g in pairs[(pairs.lo==50)&(pairs.hi==350)&(pairs.model!='native_minus_adapted')].groupby(['model','r_nm']):
        gate.append(dict(model=kind,r_nm=r,n=len(g),negative_d=(g.d_nm<0).sum(),positive_O=(g.O>0).sum(),
                         negative_G=(g.G<0).sum(),joint_O_G=bool((g.O>0).all() and (g.G<0).all())))
    return pairs,mean,pd.DataFrame(gate)

def summarize():
    old=history()
    ext=json.loads((D/'extraction.json').read_text())
    need(ext['technical']==sha(TECH) and ext['script']==sha(D/'measure_native.py'),'input binding')
    need([r['name'] for r in ext['rows']]==ARMS,'six runs')
    frames,windows,hists=map(lambda arr:pd.concat(arr,ignore_index=True),zip(*(native(row) for row in ext['rows'])))
    need(len(frames)==6300 and not frames.duplicated(['name','t_ps','r_nm']).any(),'frame keys')
    windows=pd.concat([windows,old],ignore_index=True)
    pairs,mean,gate=contrasts(windows)
    levels=windows.groupby(['model','r_nm','lo','hi','arm'])[METRICS].mean().reset_index()
    files={}
    for k,tab in [('frames',frames),('windows',windows),('histograms',hists),('paired',pairs),
                  ('means',mean),('directions',gate),('levels',levels)]:
        out=D/(k+'.tsv')
        tab.to_csv(out,mode='x',sep='\t',index=False,na_rep='NA',float_format='%.14g')
        files[out.name]=sha(out)
    write_json(D/'results.json',dict(sha256=files,extraction=sha(D/'extraction.json'),pandas=pd.__version__,
                                    script=sha(Path(__file__)),finished=now()))
    print(gate.to_string(index=False))
    print(mean[(mean.lo==50)&(mean.hi==350)].round(6).to_string(index=False))
    print(pairs[(pairs.lo==50)&(pairs.hi==350)&(pairs.r_nm==.60)].round(6).to_string(index=False))

if __name__=='__main__':
    summarize()
