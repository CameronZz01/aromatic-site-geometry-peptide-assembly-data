"""WFD and KWW responses in the four bead assignments (Figure 2 and Section S59)."""
import csv
from pathlib import Path
from statistics import mean
D=Path(__file__).resolve().parent
S=D
W=D.parents[1]/'paper2_mixed_beads_surface_and_probe_20261223/mixed/accepted_grid'
def read(d,name):
    with (d/(name+'.tsv')).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def check(x,label):
    if not x:raise ValueError(label)
def put(name,rows):
    with (D/(name+'.tsv')).open('w') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t',lineterminator='\n')
        w.writeheader(); w.writerows(rows)
def checkeq(a,b,tag):
    check(abs(a-b)<1e-8,(tag,a,b))
def joint():
    fields=['U','I','G_pct','linked_pct','one','O_pct','L','site1','site2']
    cells=['Q5_TC5','Q4_TC5','Q5_SC4','Q4_SC4']
    output=[]; summary=[]; effects=[]
    for seq,d,cut_field in [('WFD',W,'cutoff'),('KWW',S,'cut_nm')]:
        items=read(d,'runs'); pairs=read(d,'pairs')
        rows={(x['cell'],float(x[cut_field]),int(x['packing']),x['arm']):x for x in items}
        tests={(x['cell'],float(x[cut_field]),int(x['packing'])):x for x in pairs}
        check(len(items)==len(rows)==72 and len(pairs)==len(tests)==36,seq)
        for cut in [.6,.55,.65]:
            for cell in cells:
                block=[]
                for p in (1,2,3):
                    tag=(cell,cut,p)
                    wfd=seq=='WFD'
                    def arm(mode):
                        a=rows[tag+(mode,)]
                        v={k:float(a[k]) for k in fields[:6]}
                        v.update(L=float(a['sites' if wfd else 'L']),site1=float(a['W' if wfd else 'W2']),site2=float(a['F' if wfd else 'W3']))
                        checkeq(v['U']+v['I'],v['L'],tag)
                        checkeq(v['one'],v['U']-v['I'],tag)
                        if not wfd or cut==.6:checkeq(v['site1']+v['site2'],v['L'],tag)
                        return v
                    a=arm('A');h=arm('H')
                    dx={k:h[k]-a[k] for k in fields}
                    rec=tests[tag]
                    for k,r in zip(fields[:7],(['d_U','d_I','D_pp',None,'d_one','d_O_pp','d_sites'] if wfd else
                               ['D_U','D_I','D_G_pp','D_linked_pp','D_one','D_O_pp','D_L'])):
                        if r:checkeq(dx[k],float(rec[r]),(seq,tag,k))
                    raw={k+'_'+mode:v for mode,by in [('A',a),('H',h),('delta',dx)] for k,v in by.items()}
                    if wfd and cut!=.6:
                        for key in list(raw):
                            if key.startswith('site'):raw[key]='NA'
                    output.append(dict(sequence=seq,cut_nm=cut,cell=cell,packing=p,**raw))
                    block.append(raw)
                agg={k:mean(b[k] for b in block) if block[0][k]!='NA' else 'NA' for k in block[0]}
                for k in fields:
                    vals=[b[k+'_delta'] for b in block]
                    if vals[0]=='NA':agg[k+'_signs']='NA';continue
                    agg[k+'_signs']=''.join('+' if x>0 else '-' if x<0 else '0' for x in vals)
                summary.append(dict(sequence=seq,cut_nm=cut,cell=cell,**agg))
            for field in ('G_pct','U'):
                group=[v for v in output if v['sequence']==seq and v['cut_nm']==cut]
                for feature,c0,c1 in [('ring_Q4',cells[1],cells[3]),('ring_Q5',cells[0],cells[2]),('terminal_TC5',cells[0],cells[1]),('terminal_SC4',cells[2],cells[3])]:
                    at={(v['cell'],v['packing']):v[field+'_delta'] for v in group}
                    v=[at[c1,p]-at[c0,p] for p in (1,2,3)]
                    effects.append(dict(sequence=seq,cut_nm=cut,measure=field,effect=feature,before=c0,after=c1,p1=v[0],p2=v[1],p3=v[2],average=mean(v)))
    check(len(output)==72 and len(summary)==24,'all rows')
    for r in summary:
        pick=lambda f:r[f+'_signs']
        print(r['sequence'],r['cut_nm'],r['cell'],*[pick(k) for k in ('U','G_pct','I','L','one','O_pct')],*[round(r[k+'_delta'],5) for k in ('U','G_pct','I','L','one','O_pct')])
    put('across_sequences',output)
    put('cell_summary',summary)
    put('conditional_effects',effects)
if __name__=='__main__':joint()
