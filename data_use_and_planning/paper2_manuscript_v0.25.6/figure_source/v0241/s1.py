"""SI Figure S1: unchanged 160 ns image plate, quantitative labels from original scene metadata.
Rows: atomistic model. Columns: unrestrained, separated, near. Colours and box
coordinates from the six original molecular renders. No selection or resampling of frames.
"""
import json
from pathlib import Path
from hashlib import sha256
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from audit_panel_alignment import require_matplotlib_panel_alignment

base = Path(__file__).resolve().parent
qa = base / 'qa'
src = base.parents[3] / 'peptide_martini/experiment_results/extension2/document_reading/paper2_derived/CI_RENDER_20261125'
out = base.parents[1] / 'figures' / 'figure_S1_boxes_six_runs_160ns'
matplotlib.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Helvetica','DejaVu Sans'],
    'font.size':8,'svg.fonttype':'none','pdf.fonttype':42,'text.color':'#1C3246'})
W = 178 / 25.4
fig, axes = plt.subplots(2,3,figsize=(W,W*9.9/13.5))
fig.subplots_adjust(left=.008,right=.992,bottom=.179,top=.943,wspace=.072,hspace=.585)
log = {}
for i, ax in enumerate(axes.flat):
    arm = ('unbiased','separated','near')[i%3]
    stem = ('AAC' if i<3 else 'AAF') + '_' + arm + '_box'
    file = src / 'png' / (stem+'.png')
    meta = src / 'scenes' / (stem+'.json')
    data = json.loads(meta.read_text())
    assert data['time_ns'] == 160
    img = plt.imread(file)
    assert img.shape[:2] == (1500,1500)
    ax.imshow(img,interpolation='none')
    ax.axis('off')
    model = data['label'].split()[0]
    title = ('Unrestrained','Separated','Near')[i%3]
    ax.text(-.16,1.07,'abcdef'[i],transform=ax.transAxes,fontsize=10,fontweight='bold')
    ax.text(-.024,1.07,model+'   '+title,transform=ax.transAxes,fontsize=8.4,fontweight='bold')
    n = data['pieces_by_display_criterion']
    pieces = str(n)+(' group' if n==1 else ' groups')
    sp = ' (spans box)' if data['a_piece_spans_the_box'] else ''
    pairs = data['registered_pairs_in_contact']
    values = [f"{pieces}; largest {data['largest_piece_molecules']}/32{sp}",
              f"WFD–WFD {pairs['WFD_WFD']}    WFD–WDF {pairs['WFD_WDF']}",
              f"Mean WFD spacing  {data['WFD_ring_distance_nm']['mean']:.2f} nm"]
    for j, line in enumerate(values):
        ax.text(-.16,-.11-.09*j,line,transform=ax.transAxes,fontsize=7.45)
    log[stem] = [sha256(file.read_bytes()).hexdigest(),sha256(meta.read_bytes()).hexdigest(),values]
fig.text(.033,.052,'Display groups: heavy atoms within 0.45 nm.   Pair counts: aromatic beads within 0.60 nm.',fontsize=8)
fig.text(.033,.015,'160 ns, start A/p1.   WFD in purple and WDF in green.   Thick sticks mark aromatic rings.',fontsize=8)
fig.canvas.draw()
require_matplotlib_panel_alignment(fig,json_out=qa/'s1.alignment.json',overlay_svg=qa/'s1.alignment.svg',
      tolerance_pt=1.5,gutter_tolerance_pt=1.5,require_panel_labels=True,strict=True)
fig.savefig(out.with_suffix('.pdf'),metadata={'CreationDate':None})
fig.savefig(out.with_suffix('.svg'),metadata={'Date':None})
fig.savefig(out.with_suffix('.png'),dpi=600)
fig.savefig(qa/'S1_view.png',dpi=300)
(qa/'S1_sources.json').write_text(json.dumps(log,ensure_ascii=False,indent=2))
