#!/usr/bin/env python3
"""Display figure: conditional mean of sharing O against site spacing for WFD and WDF, two atomistic configurations (147 mM, main view). Reads RESULTS.json only; no fitting."""
import json
import pathlib

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parent
INK, INK2, GRID, AXIS = '#191919', '#666666', '#e7e7e7', '#c2c2c2'
COLOR = {'AA-C': '#257de0', 'AA-F': '#f47230'}
MARK = {'AA-C': 'o', 'AA-F': 's'}

curves = json.loads((HERE / 'RESULTS.json').read_text())['part1']['curves_low_main_M3_primary_0p60']
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 9, 'axes.edgecolor': AXIS, 'axes.labelcolor': INK2,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.linewidth': 0.8})
fig, axes = plt.subplots(2, 2, figsize=(8.6, 5.4), sharex=True, gridspec_kw={'height_ratios': [3, 1.25], 'hspace': 0.10, 'wspace': 0.12})
centre = np.array([np.nan] + [0.05 * i + 0.025 for i in range(40)] + [np.nan])
for col, seq in enumerate(('WFD', 'WDF')):
    top, bottom = axes[0, col], axes[1, col]
    for aa in ('AA-C', 'AA-F'):
        c = curves[f'{seq}|{aa}']
        ok = np.array(c['bins_with_all_six_runs_ge_50'])
        ok[[0, 41]] = False
        x = centre[ok]
        mean, lo, hi = (np.array([v for v, k in zip(c[key], ok) if k], float) for key in ('O_mean', 'O_min', 'O_max'))
        top.fill_between(x, lo, hi, color=COLOR[aa], alpha=0.16, linewidth=0)
        top.plot(x, mean, color=COLOR[aa], linewidth=2, marker=MARK[aa], markersize=4.2, markeredgecolor='white', markeredgewidth=0.6)
        pop = np.array(c['population_U_positive_peptide_frames'])[1:41]
        bottom.step(centre[1:41] + 0.025, pop * 100, where='pre', color=COLOR[aa], linewidth=1.6)
    lab = {('WFD', 'AA-C'): (0.83, 0.185), ('WFD', 'AA-F'): (0.50, 0.475), ('WDF', 'AA-C'): (0.50, 0.325), ('WDF', 'AA-F'): (0.93, 0.305)}
    for aa in ('AA-C', 'AA-F'):
        top.text(*lab[(seq, aa)], aa, color=INK, fontsize=9, fontweight='bold', ha='left', va='center')
        top.plot([lab[(seq, aa)][0] - 0.045, lab[(seq, aa)][0] - 0.012], [lab[(seq, aa)][1]] * 2, color=COLOR[aa], linewidth=2.4,
                 solid_capstyle='round')
    top.set_title(seq, loc='left', color=INK, fontsize=11, fontweight='bold', pad=6)
    top.set_ylim(0, 0.6)
    top.set_xlim(0.3, 1.4)
    bottom.set_ylim(0, 32)
    for ax in (top, bottom):
        ax.grid(axis='y', color=GRID, linewidth=0.7)
        ax.set_axisbelow(True)
        for side in ('top', 'right'):
            ax.spines[side].set_visible(False)
        ax.tick_params(length=3, width=0.8)
    bottom.set_xlabel('site spacing d within the peptide (nm)')
    if col:
        top.tick_params(labelleft=False)
        bottom.tick_params(labelleft=False)
axes[0, 0].set_ylabel('sharing O')
axes[1, 0].set_ylabel('% of contacting\npeptide-frames')
fig.savefig(HERE / 'figure_O_vs_spacing_WFD_WDF.png', dpi=200, bbox_inches='tight', facecolor='white')
print('saved')
