"""Rebuild Fig 4 and S14. Sources: frozen matched WFD summaries, not digitized figures."""
from pathlib import Path
import csv,sys
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.transforms import ScaledTranslation
from audit_panel_alignment import require_matplotlib_panel_alignment
import numpy as np
from matplotlib import font_manager
font_manager.findfont("Arial",fallback_to_default=False)
B=Path(__file__).resolve().parent
D=B/'assets'/'data'
INK,UP,DOWN,FG,RULE,LIGHT="#22303C","#165E8A","#B63F27","#526475","#BFCDD5","#F1F5F8"
mpl.rcParams.update({'font.family':'Arial','font.size':8.5,'text.color':INK,'axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK,'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'26-figure4','axes.linewidth':.65})
def read(s):
    return list(csv.DictReader((D/(s+'.tsv')).open(),delimiter='\t'))
H=read('holding_directions')
A=read('directions')
def key(r):return (r['group'],r['sequence'],r['note'])
K=list(map(key,H)); assert len(K)==len(set(K))==23
rows=[{r['measure']:r for r in A if key(r)==k} for k in K]
for r,h in zip(rows,H):
    assert r['G']['direction']==h['largest']
    r['co']=dict(change=float(h['kept_after'])-float(h['kept_before']),direction=h['kept'])
assert all(rows[i]['G']['direction']==j for i,j in [(0,'up'),(15,'down')])
metrics={'linked':'Peptides with a direct link','degree':'Direct neighbours','closure':'Triangle closure','U':'All aromatic partners','O':'Sharing fraction','one':'One-site partners','G':'Largest cluster'}
for i in [0,15]:
    assert all(rows[i][m]['direction']=='up' for m in metrics if m!='G')
def fig(h):return plt.figure(figsize=(7,h/72),dpi=600)
def box(f,x,top,w,h):
    ht=f.get_figheight()*72
    return f.add_axes((x/504,1-(top+h)/ht,w/504,h/ht))
def letter(ax,c,s,dx=0):
    for tag,d,size in [(c,dx,11),(s,dx+14,9.7)]:
        ax.text(0,1,tag,transform=ax.transAxes+ScaledTranslation(d/72,7/72,ax.figure.dpi_scale_trans),weight='bold',va='baseline',fontsize=size)
def write(f,n,axes,ids,rows=(),cols=()):
    f.canvas.draw()
    require_matplotlib_panel_alignment(f,axes=axes,panel_ids=list(ids),row_groups=list(rows),column_groups=list(cols),
        require_panel_labels=True,strict=True,tolerance_pt=1.5,gutter_tolerance_pt=1.5,
        json_out=B/'qa'/f'{n}.alignment.json',overlay_svg=B/'qa'/f'{n}.alignment.svg')
    f.savefig(B/'figures'/f'{n}.pdf',format='pdf',facecolor='white')
    f.savefig(B/'figures'/f'{n}.svg',format='svg',facecolor='white')
    f.savefig(B/'figures'/f'{n}.png',format='png',dpi=600,facecolor='white')
    plt.close(f)
def word(ax,x,y,s,**kw):
    ax.text(x,y,s,ha=kw.pop('ha','left'),va='center',**kw)
def fmt(x):
    from decimal import Decimal, ROUND_HALF_UP
    return f"{Decimal(str(x)).quantize(Decimal('0.01'),rounding=ROUND_HALF_UP):+.2f}".replace('-','−')
f=fig(342)
a=box(f,5,21,494,158);b=box(f,5,206,494,125)
for x in (a,b):x.axis('off');x.set_xlim(0,494)
a.set_ylim(158,0)
letter(a,'a','Six local measures increase in both WFD comparisons')
for x,u,v in [(244,'Original beads','Term removed'),(410,'Adapted beads at 0.95 nm','Term weakened')]:
    word(a,x,5,u,ha='center',weight='bold')
    word(a,x,18,v,ha='center',color=FG)
word(a,6,18,'Change in the mean',weight='bold')
a.axhline(27,color=INK,lw=.6)
for j,(m,lbl) in enumerate(metrics.items()):
    y=37+18.1*j
    if j==6:
        a.add_patch(Rectangle((0,y-9),494,19,fc=LIGHT,ec='none'))
    if j==6:a.axhline(y-9,color=INK,lw=.65)
    elif j%2==0:a.axhline(y-9,color=RULE,lw=.5)
    word(a,6,y,lbl,weight='bold' if j==6 else 'normal',fontsize=9)
    for x,i in [(244,0),(410,15)]:
        d=float(rows[i][m]['change'])
        unit=' pp' if m in ('linked','closure','O','G') else ' per peptide'
        word(a,x+2,y,fmt(d),ha='right',color=DOWN if d<0 else UP,weight='bold',fontsize=10 if j==6 else 9.0)
        word(a,x+6,y,unit.strip(),color=FG,fontsize=8.2)
b.set_ylim(125,0)
letter(b,'b','Do local measures change in the same direction as the largest cluster?')
word(b,6,6,'15 comparisons with a consistent cluster response',weight='bold')
word(b,488,6,'8 others: packings disagree on cluster size',ha='right',color=FG)
for x,t in [(275,'Same'),(358,'Opposite'),(444,'Mixed')]:
    word(b,x,23,t,weight='bold',ha='center')
for i,(k,t) in enumerate([('one','One-site partners'),('O','Sharing fraction'),('U','All aromatic partners'),('degree','Direct neighbours'),('closure','Triangle closure'),('linked','Peptides with a direct link')]):
    dirs=[(r[k]['direction'],r['G']['direction']) for r in rows if r['G']['direction']!='mixed']
    assert len(dirs)==15
    counts=[sum(z==g for z,g in dirs),sum(z!=g and z!='mixed' for z,g in dirs),sum(z=='mixed' for z,g in dirs)]
    assert sum(counts)==15
    y=39+i*15.2
    word(b,6,y,t,fontsize=8.8)
    for j,(xc,v) in enumerate(zip([275,358,444],counts)):
        if v:b.add_patch(Rectangle((xc-33,y-5.75),66*v/15,11.5,color=['#C5DFEF','#F6D5C9','#DFE4E7'][j],ec='none'))
        word(b,xc,y,str(v),ha='center',weight='bold' if v==14 else 'normal',fontsize=9)
b.axhline(31,color=INK,lw=.65)
b.axhline(124,color=INK,lw=.65)
write(f,'figure4',[a,b],'ab',cols=[['a','b']])

# S14: show mean AND individual-sign uncertainty. Detail in the adjoining source tables.
labels=['WFD, original','WFD','KWW','KFF','FFK','WFD','WFD, 200','KWW','KWW, 200','KFF','FFK','WDF','WKW','FKF','WFD, 25 to 5','WFD, 25 to 5 at 0.95 nm','WFD','KWW','75 to 25','5 to 0','25 to 5 at 0.80 nm','0.95 to 0.80 nm at 25','0.95 to 0.80 nm at 5']
groups={0:'Aromatic term removed',5:'Both terms removed',14:'WFD: weaker term',16:'Other term removed',18:'WFD: strength or spacing'}
y=[];starts=[];pos=0
for i in range(len(K)):
    if i in groups:
        starts.append((pos+8,groups[i]));pos+=16
    y.append(pos+8);pos+=16
z=read('cluster_contacts_runs')
ref={(u['beads'],int(u['peptides']),u['sequence'],u['change'],u['packing']):float(u['kept'])*100 for u in z if (u['gap_ns'],u['follow_ns'])==('10','20') and u['size_limit']==('6 peptides' if u['beads']=='original' else '5%')}
def co(i):
    g,q,n=K[i]
    N=200 if n=='200 peptides' else 1200 if q in ('KFF','FKF','FFK') else 600
    typ='original' if i==0 else 'adapted'
    c1,c2='unmodified','aromatic term' if g=='one' else 'both terms' if g=='both' else 'other term'
    if i in (14,15,18,19,20,21,22):
        c1,c2={14:('25','5'),15:('25 at 0.95 nm','5 at 0.95 nm'),18:('unmodified','25'),19:('5','aromatic term'),20:('25 at 0.80 nm','5 at 0.80 nm'),21:('25 at 0.95 nm','25 at 0.80 nm'),22:('5 at 0.95 nm','5 at 0.80 nm')}[i]
    vv=[ref[typ,N,q,c2,p]-v for (t,size,seq,c,p),v in ref.items() if (t,size,seq,c)==(typ,N,q,c1)]
    assert len(vv)==int(H[i]['packings']) and abs(np.mean(vv)-rows[i]['co']['change'])<1e-7
    return vv
f=fig(532); axes=[]
for j,(m,title,ticks) in enumerate([('O','Sharing\n(pp)',[-30,0,30]),('one','One-site partners\n(per peptide)',[-4,0,4]),('co','Post-contact\nconnectivity (pp)',[-60,0,60]),('G','Largest cluster\n(pp)',[-60,0,60])]):
    ax=box(f,126+j*95,43,85,pos)
    axes.append(ax)
    ax.set_ylim(pos,0)
    ax.set_xticks(ticks)
    ax.tick_params(labelsize=8.2,length=3,width=.55)
    ax.set_yticks([])
    ax.set_xlim(ticks[0]*1.34,ticks[-1]*1.34)
    ax.spines[['left','right','top']].set_visible(False)
    ax.spines['bottom'].set_color(RULE)
    ax.axvline(0,color='#9CAAB4',lw=.65)
    ax.text(0,1,'abcd'[j],transform=ax.transAxes+ScaledTranslation(0,18/72,f.dpi_scale_trans),weight='bold',va='baseline',fontsize=10.3)
    ax.text(0,1,title,transform=ax.transAxes+ScaledTranslation(11/72,6/72,f.dpi_scale_trans),weight='bold',va='baseline',fontsize=8.6)
    trans=ax.get_yaxis_transform()+ScaledTranslation(-122/72,0,f.dpi_scale_trans)
    for p,title in starts:
        ax.axhspan(p-8,p+8,fc=LIGHT,zorder=1)
        if j==0:ax.text(0,p,title,transform=trans,va='center',fontsize=8.2,weight='bold')
    for i,p in enumerate(y):
        if j==0:ax.text(0,p,labels[i],transform=trans,va='center',fontsize=8.4)
        r=rows[i][m];vs=co(i) if m=='co' else [float(t) for t in r['values'].split(';')]
        assert min(vs)>ax.get_xlim()[0] and max(vs)<ax.get_xlim()[1],(i,m,vs)
        assert abs(np.mean(vs)-float(r['change']))<.001
        col={'up':UP,'down':DOWN,'mixed':FG}[r['direction']]
        ax.plot([min(vs),max(vs)],[p,p],c=col,lw=1.1,solid_capstyle='round')
        ax.plot(float(r['change']),p,'o' if r['direction']!='mixed' else 'D',ms=4,mfc=col if r['direction']!='mixed' else 'white',mec=col,mew=.85)
f.text(.01,.95,'Change by condition',size=9,weight='bold')
f.text(.01,.016,'Mean and packing range',weight='bold')
for x,k,l in [(.24,UP,'All increased'),(.416,DOWN,'All decreased'),(.61,FG,'Packings disagree')]:
    f.add_artist(mpl.lines.Line2D([x],[.021],transform=f.transFigure,ls='none',marker='D' if k==FG else 'o',ms=4,mec=k,mfc='white' if k==FG else k))
    f.text(x+.016,.016,l)
write(f,'figureS14',axes,'abcd',rows=[list('abcd')])
