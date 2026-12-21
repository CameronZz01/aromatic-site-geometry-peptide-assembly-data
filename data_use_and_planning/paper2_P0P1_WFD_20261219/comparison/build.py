"""Post-read comparison of existing summaries and derived counts only."""
from pathlib import Path
from statistics import mean,stdev
import csv,os,json,hashlib,re
for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[k]='1'
import numpy as np
D=Path(__file__).resolve().parent
root=D.parents[1]
source={
  "monAA": "../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/PARATERA_CLUSTER_20261023/SIX_GPU_20261025/handoffs/AA_E2/SCIENTIFIC_INTEGRATION.md",
  "monCG": "../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/FREE_CG96_PREPARATION_20261017/SCIENCE_READ_20261017/XB3N_BJ2N_ACCEPTANCE_20261017/bj2n/SCIENCE_ACCEPTANCE_v4/RESULTS.md",
  "AA": "../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/PARATERA_CLUSTER_20261023/AA_REMAINING_20261025/E4_AB24_SCIENTIFIC_INTEGRATION_20261029/RESULTS.json",
  "CG": "../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/PARATERA_CLUSTER_20261023/E3_G6_CG_N32_LOW36/COLLECTED/E3_TABLES.json",
  "mix": "../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/IDENTITY_VALUE_CHECK_20261127/RESULTS.json",
  "tgt": "../peptide_martini/experiment_results/extension2/document_reading/paper2_derived/BJ5_ORIGINAL_AAF4_20261029/WFD_EXECUTION_20261101/NUMERICAL_RECHECK_20261101/ATOMCOUNT_RECOVERY_20261101/SCIENCE_B12_20261103/TARGET_MEMBER_RUNS.tsv",
  "pair": "paper2_manuscript_v0.23.3/tables/v0229_n200_site_use.tsv",
  "SI": "paper2_manuscript_v0.23.3/supporting_information.md",
  "p2": "paper2_P2_WFD_20261218/science/levels.tsv"
}
def f(k):return root/source[k]
def js(p):return json.loads(p.read_text())
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def tsv(p):
    with p.open() as fp:return list(csv.DictReader(fp,delimiter='\t'))
def need(ok):
    if not ok:raise ValueError('inconsistent source or denominator')
def write(name,rows):
    keys=list(dict.fromkeys(k for z in rows for k in z))
    with (D/name).open('x') as fp:
        w=csv.DictWriter(fp,fieldnames=keys,delimiter='\t',restval='NA',lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
out=[]
def row(k,scope,model,seq,arm,window,denom,nominal='NA',**values):
    out.append(dict(scope=scope,model=model,sequence=seq,setting=arm,window_ns_step_ps=window,
                    denominator=denom,nominal_mM=nominal,**values,source_path='../../'+source[k]))
# Reference monomers, *mapped* not chemical d; compare within a representation.
for seq in ['WFD','WDF']:
    for aa in ['AA-C','AA-F']:
        s=next(l for l in f('monAA').read_text().splitlines() if l.startswith('|'+aa+'/'+seq+'/M3|'))
        row('monAA','free1',aa,seq,'M3_projection','10-400/10','6 starts',mapped_d_nm=float(s.split('|')[4]))
    s=next(l for l in f('monCG').read_text().splitlines() if l.startswith('| '+seq+' | M3-k75'))
    row('monCG','free1','M3-A',seq,'k75','50-200/20','6 starts',mapped_d_nm=float(s.split('|')[3]))
# Pure 32, equal batch weights. Never pair sequence identities.
e4=js(f('AA'))['groups']
e3=js(f('CG'))['groups']
for m in ['AA-C','AA-F','M3-A','M3-OFF','M2']:
    aa=m.startswith('AA')
    for seq in ['WFD','WDF']:
        batches=[]
        for batch in ['A','B']:
            if aa:
                z=e4['__'.join([batch,m,seq])]
                stat=z['windows']['main']['M3']['0.60']
                conc=z['environment']['main']['peptides']['mean']
            else:
                stat,=[z['stats'] for z in e3 if (z['batch'],z['sequence'],z['configuration'],z['window'])==(batch,seq,m,'primary')]
                conc=stat['concentration_mM']['mean']
            def get(k):
                a=stat[k]; need(len(a['values'])==3 and abs(mean(a['values'])-a['mean'])<1e-10)
                return a['mean']
            need(abs(get('U')+get('I_site')-get('n1')-get('n2'))<1e-8)
            batches.append(dict(mapped_d_nm=get('d_all' if aa else 'd'),O_pct=100*get('O'),I=get('I_site'),U=get('U'),measured_mM=conc))
        for label,vals in zip(['A','B','AB'],batches+[{k:mean(z[k] for z in batches) for k in batches[0]}]):
            row('AA' if aa else 'CG','pure32',m,seq,label,'10-300/10' if aa else '0.5-299.5/1000','all targets I,U,d; O frame-normalized U>0',147,**vals)
# Existing AA mixed molecule-time counts: joint identity indicator is not O.
for aa in ['AA-C','AA-F']:
    z=js(f('mix'))['t2|all|main|CI|X|'+aa]
    for arm in ['far','near']:
        a=z[arm]
        need(abs(sum(a[1:4])-a[0])<1e-10)
        row('mix','mix32',aa,'WFD','24:8 '+arm,'10-299/100','24 WFD x 2891 times per start; both neighbour species',300,
            U=a[5],shared_plus_pct=a[3]*100,single_shared_pct=a[1]*100,disjoint_pct=a[2]*100)
# Targeted 200: molecule-frames (300) and contacts (299 frames) separately.
for arm,ta,pa in [('Neither','A','A'),('Target only','OFF','A'),('Neighbours only','A','OFF'),('Both','OFF','OFF')]:
    def average(k):return mean(float(v[k]) for v in group)
    group=[z for z in tsv(f('tgt')) if (z['target_state'],z['partner_state'],z['window'])==(ta,pa,'primary')]
    need(len(group)==6 and average('n_frames')==300)
    row('tgt','target200','M3','WFD','OFF: '+arm,'0.5-299.5/1000','1 target; O only U>0; other counts include zero',mapped_d_nm=average('d'),O_pct=average('O')*100,I=average('I_site'),U=average('U'))
    group=[z for z in tsv(f('pair')) if z['sequence']=='WFD' and z['terms_off_on']==arm]
    need(len(group)==6)
    row('pair','contact200','M3','WFD','OFF: '+arm,'0.5-298.5/1000','target-contact pairs, 299 time points; equal starts',M_pct=average('M')*100,X2_pct=average('X2')*100)
# P2a: recompute the AA S14-like shared+extra statistic from archived I,U arrays.
d=f('p2').parent
pins={z['arm']:z['digest'] for z in js(d/'core/checks.json')['sources']}
arms=[]; per={}
for z in tsv(d/'arms.tsv'):
    arm=z['arm']
    p=d/'core'/(arm+'.npz')
    need(sha(p)==pins[arm])
    with np.load(p) as g:
        i,u=g['I'],g['U']
        need(i.shape==u.shape==(300,600) and ((0<=i)&(i<=u)&(u<600)).all())
        need(np.array_equal(g['time_ps'],np.arange(50500,350000,1000)))
    s=((i>0)&(u>=2)).sum()
    single=((i>0)&(u==1)).sum()
    need(s+single==(i>0).sum())
    o=np.nanmean(np.divide(i,u,out=np.full(i.shape,np.nan),where=u>0),axis=1).mean()
    need(np.allclose([i.mean(),u.mean(),o],[float(z[k]) for k in ('I_all','U_all','O')],rtol=0,atol=1e-10))
    vals=dict(mapped_d_nm=float(z['d_nm_300']),O_pct=100*o,I=i.mean(),U=u.mean(),shared_plus_pct=100*s/i.size,single_shared_pct=100*single/i.size,G_pct=100*float(z['G']))
    per[int(z['start']),z['k'],z['band']]=vals
    arms.append(dict(arm=arm,shared_plus_n=s,single_shared_n=single,molecule_times=i.size,**vals,sha256=sha(p)))
need(len(per)==24)
for z in tsv(f('p2')):
    k,b=z['k'],z['band']
    vals={key:mean(per[j,k,b][key] for j in range(1,7)) for key in vals}
    need(np.allclose([vals['I'],vals['U'],vals['O_pct']],[float(z['I_all']),float(z['U_all']),100*float(z['O'])],atol=1e-10,rtol=0))
    row('p2','pure600','M3','WFD','k'+k+'_'+b,'50.5-349.5/1000','600 x 300 times; O only U>0; plus from core/*.npz',**vals)
contrasts=[]
for k in ['5','25','mean']:
    for m in vals:
        v=[mean(per[j,t,'N'][m]-per[j,t,'F'][m] for t in (['5','25'] if k=='mean' else [k])) for j in range(1,7)]
        delta=mean(v);e=2.570581835636305*stdev(v)/np.sqrt(6)
        contrasts.append(dict(k=k,metric=m,mean=delta,lo=delta-e,hi=delta+e,**dict(zip(['s'+str(j) for j in range(1,7)],v))))
# S35: keep weighting schemes and concentration x batch separate.
for s in f('SI').read_text().split('**Table S35.')[1].split('WFD met the descriptive')[0].splitlines():
    if not re.match(r'^\| W[FD]{2} \|',s): continue
    seq,cond,raw,low,c,ff=[t.strip().replace('−','-') for t in s.strip('|').split('|')]
    nom,batch=cond.split(' / ')
    row('SI','matched32','AA-F minus AA-C',seq,batch,'10-300/10','common bins, equal eligible peptide-times U>0, S35',nom,
        **dict(zip(['raw_pp','min_pp','aac_pp','aaf_pp'],[round(float(v)*100,5) for v in (raw,low,c,ff)])))
need(sum(z['scope']=='matched32' for z in out)==8)
write('evidence.tsv',out)
write('p2a_molecule_times.tsv',arms)
write('p2a_N_minus_F.tsv',contrasts)
write('sources.tsv',[dict(id=k,path='../../'+v,sha256=sha(f(k))) for k,v in source.items()])
print(len(out),'summaries',len(arms),'arms',len(contrasts),'contrasts')
