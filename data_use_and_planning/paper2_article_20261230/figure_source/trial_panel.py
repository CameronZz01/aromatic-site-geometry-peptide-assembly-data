"""Figure 3a: one probe trial, drawn on the rendered molecules."""
from pathlib import Path
import json
import numpy as np
from matplotlib.patches import Circle, Ellipse, FancyArrowPatch
from PIL import Image
from scene4a import selected, project

ROOT = Path(__file__).resolve().parent
TEAL, GREEN, BLUE, RED = '#15867C', '#087367', '#245982', '#B64021'
INK, MUTED, PALE = '#22303C', '#4B6074', '#CBD6DF'


def load_trial(meta):
    d = json.loads((ROOT/'pymol_assets/fig4a_trial.json').read_text())
    tgt, off, nb, u = [np.array(d[key]) for key in ('target','relative_probe','neighbor','axis')]
    assert d['arm'] == meta['arm'] and d['mol'] == meta['mol_1based']
    assert d['time_ps'] == meta['time_ps'] and np.isclose(u@u, 1)
    assert np.allclose(tgt[d['target_bead']],0) and np.allclose(off[d['anchor']],0)
    ray, = [z for z in meta['rays'] if (z['bead_idx'],z['dir_idx']) == (d['target_bead'],d['direction'])]
    assert not ray['survives_all'] and len(meta['rays']) == 66
    assert sum(x['survives_all'] for x in meta['rays']) == 3
    start, end = off+u*1.05,off+u*.55
    def evaluate(obstacles):
        a = obstacles[None,:,:]-off[:,None,:]
        r = np.clip(a@u,.55,1.05)
        gap = np.linalg.norm(a-r[:,:,None]*u,axis=2)
        pair = np.unravel_index(gap.argmin(),gap.shape)
        assert np.isclose(r[pair],.55)
        return pair,float(gap[pair])
    pas, ds = evaluate(tgt)
    stop, dn = evaluate(nb)
    assert np.allclose([ds,dn],[d['min_target_nm'],d['min_others_nm']])
    assert stop == (d['touch_probe'],d['touch_neighbor']) and stop[0]!=d['anchor']
    assert pas == (d['anchor'],d['target_bead']) and ds>.4>dn
    assert d['min_anchor_others_nm']>.4 and d['crossings']==1
    return selected(),pas,stop,ds,dn


def draw(fig, ftext, pt_ax, meta):
    (start,end,target,neighbor),pas,stop,ds,dn = load_trial(meta)
    ftext(4,13,'a',weight='bold',fontsize=11.)
    width, height = fig.get_size_inches()*72
    for x, label, color in [(140,'WFD probe',TEAL),(214,'Target (WFD example)',BLUE),(330,'Neighbor','#A9B3BE')]:
        fig.add_artist(Ellipse((x/width,1-10/height),6.8/width,6.8/height,transform=fig.transFigure,
                              color=color))
        ftext(x+7,13,label,fontsize=8.4)
    axes=[]
    labels=[]
    for j,col in enumerate((INK,GREEN,RED)):
        x0=4+167*j
        ax=pt_ax(fig,x0,16,162,104)
        ax.set(xlim=(0,162),ylim=(0,104))
        axes.append(ax)
        def text(x,y,s,color=INK,**kw):
            labels.append((ax,layer,ax.text(x,y,s,ha='center',va='center',color=color,weight='bold',fontsize=8.1,**kw)))
        def mark(p,r,col,z,edge='none',lw=.6):
            ax.add_patch(Circle(p[:2],r,facecolor=col,edgecolor=edge,lw=lw,zorder=z))
        def line(p,q,col,z,lw=1.0,**kw):
            ax.plot(*np.array([p[:2],q[:2]]).T,c=col,lw=lw,zorder=z,**kw)
        with Image.open(ROOT/"pymol_assets"/f"trial4a_{j}.png") as pic:
            assert pic.size==(1944,1248)
            layer=np.asarray(pic.convert("RGBA"))
        assert not np.any(layer[[0,-1],:,-1]) and not np.any(layer[:,[0,-1],-1])
        ax.imshow(layer,extent=(0,162,0,104),origin="upper",interpolation="lanczos",zorder=1)
        T=project(target)
        N=project(neighbor)
        P=project(start if j==0 else end)
        if j==0:
            p,q=P[pas[0]],T[pas[1]]
            for spot in (p,q):mark(spot,2.25,'white',9,INK,.6)
            ax.add_patch(FancyArrowPatch((p[0]+3,p[1]),(q[0]-3,q[1]),arrowstyle='-|>',lw=1.15,
                                         color=INK,mutation_scale=8,shrinkA=0,shrinkB=0,zorder=10))
            text(94,80,'1.05 → 0.55 nm',INK)
            text(61,20,'Anchor',GREEN)
            text(101,15,'Phe',BLUE)
            line([61,26],p,'#546573',8,.55)
            line([101,21],q,'#546573',8,.55)
        else:
            a,b=(P[pas[0]],T[pas[1]]) if j==1 else (P[stop[0]],N[stop[1]])
            line(a,b,'white',8,2.7)
            line(a,b,col,9,1.35)
            for spot in (a,b):mark(spot,1.95,col,10,'white',.85)
            if j==1:
                text(97,80,f'{ds:.2f} nm',GREEN)
            else:
                mid=(a+b)/2
                mark(mid,np.linalg.norm(a[:2]-b[:2])/2+5,'none',11,RED,1.05)
                text(44,19,f'{dn:.2f} nm',RED)
                line([61,22],mid+[-7,-7,0],RED,10,.75)
    fig.canvas.draw()
    for ax,layer,t in labels:
        bb=t.get_window_extent(fig.canvas.get_renderer()).transformed(ax.transData.inverted())
        x0,x1=int(12*(bb.x0-1)),int(np.ceil(12*(bb.x1+1)))
        y0,y1=int(12*(103-bb.y1)),int(np.ceil(12*(105-bb.y0)))
        assert layer[y0:y1,x0:x1,3].max()<10, t.get_text()
    return axes
