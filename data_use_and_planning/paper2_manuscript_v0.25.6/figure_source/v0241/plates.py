"""Rebuild both model-comparison plates from the unmodified archived counts."""
from pathlib import Path
import csv
from statistics import fmean
from collections import defaultdict
import math

import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.transforms import ScaledTranslation
from audit_panel_alignment import require_matplotlib_panel_alignment

ROOT=Path(__file__).resolve().parent
QA=ROOT/'qa'
OUT=ROOT.parents[1]/'figures'
TABLES=ROOT.parents[1]/'tables'
INK='#1C3246'
GREY='#50647A'
LINE='#C9D4DD'
COLD='#0A6093'
HOT='#B74912'
AA=['AA-C','AA-F']
BANDS=['near','middle','far','beyond']
MODELS=AA+['M3-A','M3-OFF']
PENT=['SKWWS','SWKWS']
styles={'AA-C':(COLD,'o'),'AA-F':(HOT,'s'),'M3-A':('#52657A','D'),'M3-OFF':('#52657A','^')}
mpl.rcParams.update({
    'font.family':'sans-serif','font.sans-serif':['DejaVu Sans','Arial','Liberation Sans'],
    'font.size':8.6,'text.color':INK,'axes.labelcolor':INK,'axes.edgecolor':GREY,
    'xtick.color':INK,'ytick.color':INK,'axes.linewidth':0.6,
    'axes.spines.right':False,'axes.spines.top':False,'axes.spines.left':False,
    'pdf.fonttype':42,'svg.fonttype':'none','svg.hashsalt':'models241',
    'axes.unicode_minus':True, 'legend.frameon':False,
})
WIDTH_MM=178
W=WIDTH_MM*72/25.4
def read(file, n):
    with (TABLES/file).open(encoding='utf-8-sig') as f:
        rows=list(csv.DictReader(f,delimiter='\t'))
    assert len(rows)==n
    return rows

def data():
    p=defaultdict(dict)
    totals=defaultdict(list)
    for r in read('figure4_natural_bin_counts.tsv',48):
        s,j,b=r['config'],r['start'],r['bin']
        assert s in AA and j in {'A1','A2','A3','B1','B2','B3'} and b in BANDS
        n,m,x,y=[int(r[col]) for col in ['all_contacts','bin_contacts','strict_X_count','strict_Y_count']]
        assert min(x,y)>=0 and 0<m<=n and x+y<=m
        totals[s,j].append((n,m))
        for t,num,den in [('7a',m,n),('7b',x,m),('7c',y,m)]:
            k=(t,b,s)
            assert j not in p[k]
            p[k][j]=100*num/den
    for z in totals.values():
        assert len(z)==4 and all(n==sum(m for _,m in z) for n,_ in z)
    ids=defaultdict(set)
    for r in read('figure5_kww_common_coordinates.tsv',24):
        s,j=r['model'],r['batch']+r['packing']
        ids[s].add(r['packing_id'])
        assert s in MODELS and int(r['peptide_frames'])==9280
        for t,key in [('8a','reference_angle'),('8b','common_partner')]:
            k=(t,'KWW',s)
            x=100*int(r[key+'_count'])/9280
            assert math.isclose(x,float(r[key+'_pct']),abs_tol=1e-10) and j not in p[k] and 0<=x<=100
            p[k][j]=x
        assert int(r['common_partner_count'])+int(r['no_partner_count'])<=9280
    assert ids['M3-A']==ids['M3-OFF'] and len(set.union(*ids.values()))==18
    for r in read('figure5_spring_distances.tsv',6):
        s,j=r['sequence'],r['start']
        assert s in PENT and j in ['1','2','3']
        for key in ['B','d']:
            k=('8c',s,key)
            x=float(r[key+'_removed_nm'])-float(r[key+'_retained_nm'])
            assert math.isclose(x,float(r['delta_'+key+'_nm']),abs_tol=1e-12) and j not in p[k]
            p[k][j]=x
    assert len(p)==36
    with (ROOT/'means_and_starts.tsv').open('w',newline='') as f:
        out=csv.writer(f,delimiter='\t')
        out.writerow(['panel','group','series','unit','count','mean','min','max','start','value'])
        for k,obs in p.items():
            vals=list(obs.values())
            assert len(vals)==(3 if k[0]=='8c' else 6)
            for j,x in obs.items():
                out.writerow([*k,'nm' if k[0]=='8c' else '%',len(obs),fmean(vals),min(vals),max(vals),j,x])
    return p

def offset(ax,x,y):
    return ax.transAxes+ScaledTranslation(x/72,y/72,ax.figure.dpi_scale_trans)

def header(ax,key,title,sub):
    for label,x,y,pt,weight in [(key,0,24,11,'bold'),(title,13,24,9.1,'bold'),(sub,0,9,8.3,'normal')]:
        ax.text(0,1,label,transform=offset(ax,x,y),fontsize=pt,weight=weight,va='baseline',ha='left')

def scaffold(ax,lo,hi,xticks,lines):
    ax.set(xlim=(lo,hi),ylim=(-.54,3.54),yticks=[],xticks=xticks)
    ax.tick_params(axis='x',pad=4,length=3,width=.6,labelsize=8.4)
    for y in lines: ax.axhline(y,color=LINE,lw=.65,zorder=0)
    ax.set_facecolor('white')

def rowtext(ax,x,y,s,align='right',colour=INK,size=8.6,bold=False):
    trans=ax.get_yaxis_transform()+ScaledTranslation(x/72,0,ax.figure.dpi_scale_trans)
    ax.text(0,y,s,transform=trans,va='center',ha=align,color=colour,weight='bold' if bold else 'normal',fontsize=size)

def mark(ax,obs,y,colour,marker,unit='%',end=31):
    v=list(obs.values()); mean=fmean(v); lo,hi=min(v),max(v)
    assert ax.get_xlim()[0]<=lo<=mean<=hi<=ax.get_xlim()[1]
    if unit=='nm':
        ax.hlines(y,0,mean,color=colour,alpha=.30,lw=3.4,zorder=1)
    ax.hlines(y,lo,hi,color=colour,lw=1.35,zorder=2)
    ax.plot([lo,hi],[y,y],ls='none',marker='|',ms=6,mew=1.0,color=colour,zorder=3)
    ax.plot(mean,y,marker=marker,ms=5.5,mfc=colour,mec=colour,mew=.6,ls='none',zorder=4)
    label=(f'{mean:.2f}' if end==33 else f'{mean:.1f}') if unit=='%' else f'{mean:+.3f}'.replace('-','−')
    ax.text(1,y,label,va='center',ha='right',color=colour,weight='bold',fontsize=8.6,
            transform=ax.get_yaxis_transform()+ScaledTranslation(end/72,0,ax.figure.dpi_scale_trans))


def save(fig,key,stem):
    QA.mkdir(exist_ok=True)
    fig.canvas.draw()
    require_matplotlib_panel_alignment(fig, json_out=QA/(key+'.alignment.json'),
        overlay_svg=QA/(key+'.alignment.svg'), tolerance_pt=1.5, gutter_tolerance_pt=1.5,
        require_panel_labels=True, strict=True)
    fig.savefig(OUT/(stem+'.pdf'),metadata={'CreationDate':None})
    fig.savefig(OUT/(stem+'.svg'),metadata={'Date':None})
    fig.savefig(OUT/(stem+'.png'),dpi=600)
    fig.savefig(QA/(key+'.png'),dpi=300)
    for ax,letter in zip(fig.axes,'abc',strict=True):
        box=ax.get_tightbbox(fig.canvas.get_renderer()).transformed(fig.dpi_scale_trans.inverted())
        fig.savefig(QA/(key+letter+'.png'),dpi=300,bbox_inches=box.padded(.06))
    plt.close(fig)

def spacing(p):
    h=246
    fig,axes=plt.subplots(1,3,figsize=(W/72,h/72))
    width=(W-101-34-2*44)/3
    fig.subplots_adjust(left=101/W,right=1-34/W,top=1-42/h,bottom=28/h,wspace=44/width)
    titles=['Contacts in band','Sites: WFD 2, WDF 1','Sites: WFD 1, WDF 2']
    heads=['% of all contacts','% of contacts in band','% of contacts in band']
    for i,ax in enumerate(axes):
        header(ax,'abc'[i],titles[i],heads[i])
        if i==0:
            scaffold(ax,-4,104,[0,25,50,75,100],[.5,1.5,2.5])
            ax.text(0,1,'WFD ring',transform=offset(ax,-96,24),fontsize=9.1,weight='bold')
            ax.text(0,1,'spacing (nm)',transform=offset(ax,-96,9),fontsize=8.3)
        else: scaffold(ax,-1.6,37,[0,10,20,30],[.5,1.5,2.5])
        for j,(band,name) in enumerate(zip(BANDS,['<0.60','0.60–<0.70','0.70–<0.95','≥0.95'])):
            y=3-j
            if i==0: rowtext(ax,-96,y,name,'left',size=8.4,bold=True)
            for m,dy in zip(AA,[.197,-.197]):
                col,mkr=styles[m]
                if i==0: rowtext(ax,-8,y+dy,m,colour=col,bold=True)
                mark(ax,p['7'+'abc'[i],band,m],y+dy,col,mkr,end=27)
    save(fig,'fig7','model_spacing')

def checks(p):
    h=340
    fig=plt.figure(figsize=(W/72,h/72))
    left,right,gap=119,47,67
    g=fig.add_gridspec(2,2,left=left/W,right=1-right/W,top=1-42/h,bottom=29/h,
                       height_ratios=(1.04,1),hspace=74/((h-42-29-74)/2),
                       wspace=gap/((W-left-right-gap)/2))
    a,b,c=[fig.add_subplot(cell) for cell in (g[0,0],g[0,1],g[1,:])]
    for i,ax in enumerate([a,b]):
        header(ax,'ab'[i],['Trp–Trp torsion','Shared neighbour'][i],
               ['Within ±30° of CG minimum (%)','All peptide–frames with I ≥ 1 (%)'][i])
        scaffold(ax,-4,104,[0,25,50,75,100],[1.5])
        for y,m,name in zip([3,2,1,0],MODELS,['AA-C','AA-F','CG, both terms on','CG, both terms off']):
            colour,mkr=styles[m]
            if i==0: rowtext(ax,-8,y,name,colour=colour,bold=True)
            mark(ax,p['8'+'ab'[i],'KWW',m],y,colour,mkr,end=33)
    a.text(0,1,'KWW',transform=offset(a,-115,24),fontsize=10,weight='bold')
    a.text(0,1,'Peptide–frames',transform=offset(a,-115,9),fontsize=8.4)
    header(c,'c','Change in Trp–Trp distance (nm)','Five backbone springs removed minus retained')
    c.text(0,1,'Pentapeptides',transform=offset(c,-115,24),fontsize=9.1,weight='bold')
    c.text(0,1,'Martini 2.1',transform=offset(c,-115,9),fontsize=8.4)
    scaffold(c,-.13,.13,[-.12,-.06,0,.06,.12],[1.5])
    c.set_xticklabels(['−0.12','−0.06','0','+0.06','+0.12'])
    c.axvline(0,color='#6c7b87',lw=.95,zorder=0)
    for s,y in zip(PENT,[3,1]):
        rowtext(c,-115,y-.5,s,'left',bold=True)
        for j,(metric,label,colour,mkr) in enumerate([('B','Backbone','#586D7C','o'),('d','Aromatic','#82447C','s')]):
            rowtext(c,-8,y-j,label,colour=colour)
            mark(c,p['8c',s,metric],y-j,colour,mkr,'nm',end=41)
    save(fig,'fig8','model_checks')

if __name__=='__main__':
    p=data()
    # This revision changes the panel 8b label only; retain the existing Figure 7.
    checks(p)
