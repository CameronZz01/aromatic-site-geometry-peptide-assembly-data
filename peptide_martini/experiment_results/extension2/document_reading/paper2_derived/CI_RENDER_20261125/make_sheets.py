#!/usr/bin/env python3
"""Two overview sheets of the rendered scenes. Captions are read from the scene json files; nothing is computed here."""
import json, sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.image as mpimg
OUT = Path(sys.argv[1])
arms = ['unbiased', 'separated', 'near']
fig, axes = plt.subplots(2, 3, figsize=(13.5, 9.9))
for r, conf in enumerate(('AAC', 'AAF')):
    for c, arm in enumerate(arms):
        ax = axes[r, c]; stem = '%s_%s_box' % (conf, arm)
        info = json.loads((OUT / 'scenes' / (stem + '.json')).read_text())
        ax.imshow(mpimg.imread(OUT / 'png' / (stem + '.png'))); ax.axis('off')
        reg = info['registered_pairs_in_contact']
        ax.set_title('%s · %s' % (info['label'].split()[0], {'unbiased': 'unbiased', 'separated': 'WFD rings separated', 'near': 'WFD rings near'}[arm]), fontsize=12, fontweight='bold', loc='left')
        ax.text(0.0, -0.02, '%.0f ns · %d pieces, largest %d of 32%s\nregistered pairs in contact: WFD–WFD %d, WFD–WDF %d\nmean WFD ring distance %.2f nm' % (
            info['time_ns'], info['pieces_by_display_criterion'], info['largest_piece_molecules'], ' (spans the box)' if info['a_piece_spans_the_box'] else '',
            reg['WFD_WFD'], reg['WFD_WDF'], info['WFD_ring_distance_nm']['mean']), transform=ax.transAxes, va='top', fontsize=9.5, color='#333333')
fig.suptitle('Single frames of the 32-peptide boxes (start A/p1): WFD purple, WDF green, aromatic rings drawn thick', x=0.02, ha='left', fontsize=13, fontweight='bold')
fig.text(0.02, 0.012, 'Illustration only: one frame per run, chosen as the saved time point closest to the middle of the primary window. "Pieces" use a display criterion (any heavy atoms within 0.45 nm),\n'
         'not the registered contact (mapped aromatic sites within 0.60 nm). Pieces are made whole across the periodic box; a piece that spans the box has no unique whole image.', fontsize=8.5, color='#444444')
fig.subplots_adjust(left=0.02, right=0.98, top=0.92, bottom=0.11, wspace=0.04, hspace=0.24)
fig.savefig(OUT / 'sheets' / 'boxes_six_runs_160ns.png', dpi=150); plt.close(fig)

rows = [('WFD_strict_dual', 'WFD uses two sites on one WDF site'), ('WDF_strict_dual', 'WDF uses two sites on one WFD site'), ('both_two_site', 'both use two sites')]
cols = [('AAC', 'separated'), ('AAC', 'near'), ('AAF', 'separated'), ('AAF', 'near')]
fig, axes = plt.subplots(3, 4, figsize=(14, 11.4))
for r, (cname, text) in enumerate(rows):
    for c, (conf, arm) in enumerate(cols):
        ax = axes[r, c]; ax.axis('off'); stem = '%s_%s_pair_%s' % (conf, arm, cname)
        if not (OUT / 'png' / (stem + '.png')).is_file():
            ax.text(0.5, 0.5, 'no pair of this layout\nin the chosen frame', ha='center', va='center', fontsize=10, color='#777777'); continue
        info = json.loads((OUT / 'scenes' / (stem + '.json')).read_text())
        ax.imshow(mpimg.imread(OUT / 'png' / (stem + '.png')))
        if r == 0:
            ax.set_title('%s · WFD rings %s' % (conf[:2] + '-' + conf[2], arm), fontsize=11.5, fontweight='bold')
        ax.text(0.5, -0.02, '%s\n%d site edges · WFD %d / WDF %d\nring distance: WFD %.2f nm, WDF %.2f nm' % (
            text, len(info['edges_WFDsite_WDFsite']), info['WFD_molecule'], info['WDF_molecule'], info['WFD_ring_distance_nm'], info['WDF_ring_distance_nm']),
            transform=ax.transAxes, va='top', ha='center', fontsize=8.8, color='#333333')
fig.suptitle('Pairs in contact, one per layout class and run (160 ns): WFD purple, WDF green; dashes join the ring centres of a registered site edge', x=0.02, ha='left', fontsize=12.5, fontweight='bold')
fig.text(0.02, 0.012, 'Illustration only. Each pair is the first WFD–WDF pair in index order with the layout in the chosen frame; pairs in different panels are different molecules, not a transition.\n'
         'The registered edge is defined on mapped aromatic sites within 0.60 nm; the dashes are drawn between ring centroids for readability.', fontsize=8.5, color='#444444')
fig.subplots_adjust(left=0.02, right=0.98, top=0.93, bottom=0.10, wspace=0.05, hspace=0.26)
fig.savefig(OUT / 'sheets' / 'pair_layouts_160ns.png', dpi=150); plt.close(fig)
print('sheets written')
