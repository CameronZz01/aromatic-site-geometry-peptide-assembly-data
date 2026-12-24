"""S16, alternatives based on solvent exposure and graph size. Run from the revision root."""
from pathlib import Path
import csv,json
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from audit_panel_alignment import require_matplotlib_panel_alignment
here=Path(__file__).resolve().parent
root=here.parents[1]
def read(file):
    with (root/'assets/data'/file).open() as f: return list(csv.DictReader(f,delimiter='\t'))
rows=[r for r in read('ap_versus_largest.tsv') if r['removed'] in ('aromatic term','both terms')]
assert len(rows)==12
raw=read('aggregation_propensity.tsv')
records=[]
for r in rows:
    def arms(a):
        rr=sorted([s for s in raw if (s['sequence'],s['beads'],s['arm'])==(r['sequence'],r['beads'],a)],key=lambda s:s['start'])
        assert [i['start'] for i in rr]==['1','2','3']
        return np.array([float(s['sasa_first_0.14'])/float(s['sasa_window_0.14']) for s in rr])
    first=arms('A'); second=arms('H' if r['removed']=='aromatic term' else 'OFF')
    v=np.array([float(x) for x in r['AP_changes'].split(';')])
    w=np.array([float(x) for x in r['largest_changes'].split(';')])
    assert len(v)==len(w)==3
    np.testing.assert_allclose([first.mean(),second.mean()],[float(r['AP_before']),float(r['AP_after'])],atol=1e-6)
    np.testing.assert_allclose(second-first,v,rtol=0,atol=0.000051)
    assert abs(w.mean()-float(r['largest_after'])+float(r['largest_before']))<0.0051
    assert np.all(np.sign(w)==np.sign(w.mean())) and np.all(np.sign(v)==np.sign(v.mean()))
    assert (v.mean()*w.mean()>0)==(r['same_direction']=='True')
    records.append(r)
assert sum(r['same_direction']=='False' for r in records)==4
with (here/'display.tsv').open('w') as f:
    writer=csv.DictWriter(f,fieldnames=list(records[0]),delimiter='\t')
    writer.writeheader();writer.writerows(records)
ink='#23384C'; accent='#B24129'; rule='#C5D0D6'; grey='#596C7D'
mpl.rcParams.update({'font.family':'Arial','font.size':8.5,'svg.fonttype':'none','pdf.fonttype':42,
 'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.linewidth':.6,'axes.edgecolor':grey,
 'text.color':ink,'xtick.color':ink,'savefig.facecolor':'white','figure.facecolor':'white','svg.hashsalt':'s16'})
W,H=504,362
fig=plt.figure(figsize=(W/72,H/72))
def label(x,y,t,sz=8.4,ha='left',c=ink,bold=False):
    return fig.text(x/W,1-y/H,t,fontsize=sz,ha=ha,va='center',color=c,weight='bold' if bold else 'normal')
def ruleline(y):
    fig.add_artist(plt.Line2D([5/W,499/W],[1-y/H]*2,transform=fig.transFigure,lw=.65,color=rule,zorder=-3))
label(5,11,'Removing torsional terms',10,bold=True)
label(496,11,'Orange diamonds: opposite directions',8.5,ha='right',c=accent,bold=True)
ruleline(24)
left=(80,296); top=62; width=123; bottom=317
axs=[]
for j,(x,title,lim,ticks) in enumerate(zip(left,['Aggregation propensity','Largest cluster (%)'],[(-1,.65),(-80,80)],[[-1,-.5,0,.5],[-80,-40,0,40,80]])):
    ax=fig.add_axes([x/W,1-bottom/H,width/W,(bottom-top)/H]);axs.append(ax)
    ax.patch.set_visible(False)
    ax.set(yticks=[],xticks=ticks,xticklabels=[f'{v:g}'.replace('-','−') for v in ticks],xlim=lim,ylim=(bottom,top))
    ax.tick_params(axis='x',length=2.5,pad=3)
    ax.axvline(0,lw=.8,color='#8197A5',zorder=0)
    label(x-2,36,'ab'[j],11,bold=True);label(x+11,36,title,9.3,bold=True)
    label(x+width/2,53,'Paired change',8.2,'center',grey,True)
    label(x+width+42,53,'Retained     Off',8.2,'center',grey,True)
    ax.set_xlabel(['Change in ratio','Change (percentage points)'][j],color=ink,labelpad=5.5)
label(6,53,'Sequence',8.2,c=grey,bold=True)
ruleline(62)
for idx,(k,keys) in enumerate([('Aromatic term only',['original WFD','WFD','KWW','KFF','FFK']),('Both terms',['WFD','KWW','KFF','FFK','WDF','WKW','FKF'])]):
    y0=[74,190][idx]
    label(6,y0,k,8.8,bold=True)
    for i,key in enumerate(keys):
        seq=key.split()[-1]
        bead='original' if key.startswith('original') else 'adapted'
        q,=[r for r in records if (r['sequence'],r['beads'],r['removed'])==(seq,bead,['aromatic term','both terms'][idx])]
        y=y0+17+i*17.4
        diff=q['same_direction']=='False'; col=accent if diff else ink
        label(6,y,seq+(' (original)' if bead=='original' else ''),8.25,c=col,bold=diff)
        for a,x,f,d in zip(axs,left,['AP','largest'],[2,1]):
            t0,t1=map(float,(q[f+'_before'],q[f+'_after']))
            changes=list(map(float,q[f+'_changes'].split(';')))
            assert a.get_xlim()[0]<min(changes)<=max(changes)<a.get_xlim()[1]
            a.plot([min(changes),max(changes)],[y,y],lw=1.25,color=col,solid_capstyle='round')
            a.plot([min(changes),max(changes)],[y,y],marker='|',ms=4.2,mew=.85,linestyle='none',color=col)
            a.plot(t1-t0,y,marker='D' if diff else 'o',ms=4.7,ls='none',mew=.55,mec='white',mfc=col)
            label(x+width+34,y,f'{t0:.{d}f}',8.25,'right',col)
            label(x+width+46,y,'→',8.5,'center',col)
            label(x+width+77,y,f'{t1:.{d}f}',8.25,'right',col,bold=diff)
ruleline(178)
fig.canvas.draw()
require_matplotlib_panel_alignment(fig,axes=axs,panel_ids=['a','b'],row_groups=[['a','b']],
    require_panel_labels=False,strict=True,tolerance_pt=1.5,gutter_tolerance_pt=1.5,
    json_out=here/'s16.align.json',overlay_svg=here/'s16.align.svg')
dst=root/'figures'/'figureS_ap'
fig.savefig(dst.with_suffix('.pdf'),metadata={'CreationDate':None})
fig.savefig(dst.with_suffix('.svg'),metadata={'Date':None})
fig.savefig(dst.with_suffix('.png'),dpi=600)
plt.close(fig)
