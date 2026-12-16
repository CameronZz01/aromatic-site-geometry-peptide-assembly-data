#!/usr/bin/env python3
"""B: actual saved largest-component time courses, KWW and WFD.

Contract: two horizontal panels; A/H/OFF, three starts per arm; N=600.
Thin curves are individual saved 1-ns observations; thick curves are equal-start
means at the same times. No smoothing, trajectory decode, graph reconstruction,
confidence intervals, equilibrium inference, or terminal-category substitution.

Data: ORGANIZATION_INTEGRATION_20261111/analysis_1b/RESULTS_1B_20261112/RESULTS.json
and its ROOT-accepted per-run NPZ inputs. Only time_ps and lcc are loaded.
The original 0-ps KWW point is excluded to match the common 0.5--349.5 ns grid.
All seven stored block means are regressed before rendering.

Visual grammar adapts the CCFA small-multiple-lines recipe to Matplotlib so that
three arm styles and individual-start/mean weights can coexist on shared axes.
Outputs are only build/04_formation.svg and build/04_formation.png.
"""
import hashlib
import json
from pathlib import Path
import sys

sys.dont_write_bytecode = True

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

FIGURE_ROOT = Path(__file__).resolve().parents[1]
PROJECT = FIGURE_ROOT.parents[1]
D2 = PROJECT / 'peptide_martini/experiment_results/extension2/document_reading/paper2_derived'
ORG = D2 / 'ORGANIZATION_INTEGRATION_20261111'
RESULTS = ORG / 'analysis_1b/RESULTS_1B_20261112/RESULTS.json'
REVIEW = ORG / 'analysis_1b/ROOT_REVIEW/VERIFICATION.json'
ACCEPTANCE = ORG / 'ROOT_ACCEPTANCE_1A_1B_20261119.json'
ARMS = ('A', 'H', 'OFF')
COLOURS = {'A': '#526679', 'H': '#0072B2', 'OFF': '#D55E00'}
STYLES = {'A': '-', 'H': (0, (4.5, 2.0)), 'OFF': (0, (5.5, 1.8, 1.3, 1.8))}
LABELS = {'A': 'A: both terms retained', 'H': 'H: aromatic term off', 'OFF': 'OFF: both terms off'}


def sha(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def load_curves():
    root = read(ACCEPTANCE)
    assert root['status'] == 'ACCEPTED_SCOPED_SAVED_ARRAY_TO_RESULT'
    for path in (RESULTS, REVIEW):
        assert sha(path) == root['bindings'][str(path.relative_to(ORG))], path
    results, review = read(RESULTS), read(REVIEW)
    target_ps = np.arange(500.0, 350000.0, 1000.0)
    curves = {}
    source_pins = {}
    checked_blocks = 0
    for sequence, stem in (('KWW', 'slo'), ('WFD', 'r')):
        curves[sequence] = {}
        for arm in ARMS:
            traces = []
            for start in (1, 2, 3):
                run = f'{sequence}_{stem}{start}_{arm}'
                result = results['runs'][run]
                assert result['n'] == 600 and result['arm'] == arm
                relative = result['inputs']['grid_npz']
                path = ORG / relative
                expected = result['inputs']['grid_npz_sha256']
                bindings = [r for r in review['array_bindings'][run] if r['path'] == relative]
                assert len(bindings) == 1 and bindings[0]['sha256'] == expected
                assert sha(path) == expected, path
                assert sha(path.with_suffix('.json')) == bindings[0]['metadata_sha256']
                with np.load(path, allow_pickle=False) as archive:
                    time_ps = archive['time_ps'].astype(float, copy=True)
                    lcc = archive['lcc'].astype(float, copy=True)
                assert time_ps.ndim == lcc.ndim == 1 and time_ps.shape == lcc.shape
                keep = (time_ps >= 500) & (time_ps <= 349500)
                time_ps, lcc = time_ps[keep], lcc[keep]
                assert np.array_equal(time_ps, target_ps), run
                assert np.isfinite(lcc).all() and ((lcc >= 0) & (lcc <= 1)).all(), run
                for block, (lo, hi) in results['definitions']['blocks_ns'].items():
                    mask = (time_ps >= lo * 1000) & (time_ps <= hi * 1000)
                    assert mask.sum() == 50
                    assert abs(float(lcc[mask].mean()) - result['organisation']['lcc_block_mean'][block]) < 1e-12, (run, block)
                    checked_blocks += 1
                traces.append(lcc)
                source_pins[run] = {'path': relative, 'sha256': expected}
            curves[sequence][arm] = np.stack(traces)
    assert len(source_pins) == 18 and checked_blocks == 126
    return target_ps / 1000.0, curves, source_pins, checked_blocks


def main():
    time_ns, curves, pins, checked_blocks = load_curves()
    plt.rcParams.update({
        'svg.fonttype': 'none', 'svg.hashsalt': 'paper2-formation-fixed-20261124',
        'font.family': 'DejaVu Sans', 'font.size': 9,
        'axes.labelsize': 10, 'axes.titlesize': 11, 'axes.titleweight': 'bold',
        'axes.edgecolor': '#5A6168', 'axes.linewidth': 0.75,
        'xtick.color': '#3D454D', 'ytick.color': '#3D454D',
        'xtick.labelsize': 9, 'ytick.labelsize': 9,
        'savefig.facecolor': 'white', 'figure.facecolor': 'white',
    })
    fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.9), sharex=True, sharey=True)
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.255, top=0.775, wspace=0.13)
    fig.suptitle('Finite-time component formation', x=0.085, y=0.975,
                 ha='left', va='top', fontsize=13, fontweight='bold', color='#20282F')
    handles = [Line2D([0], [0], color=COLOURS[a], linestyle=STYLES[a], lw=2.3,
                      label=LABELS[a]) for a in ARMS]
    fig.legend(handles=handles, loc='upper left', bbox_to_anchor=(0.077, 0.91),
               ncol=3, frameon=False, fontsize=8.8, handlelength=3.2,
               columnspacing=1.8, handletextpad=0.65)
    proof_ns = 150.5
    proof_index = int(np.flatnonzero(time_ns == proof_ns).item())
    proof_counts = {'KWW': (375, 142, 198), 'WFD': (472, 203, 333)}
    for panel, (ax, sequence) in enumerate(zip(axes, ('KWW', 'WFD'))):
        ax.axvline(proof_ns,color='#566879',lw=.8,ls=':',alpha=.85,zorder=3)
        for arm, expected in zip(ARMS,proof_counts[sequence]):
            for trace in curves[sequence][arm]:
                ax.plot(time_ns, trace, color=COLOURS[arm], linestyle=STYLES[arm],
                        lw=0.78, alpha=0.37, solid_capstyle='round', zorder=2)
            ax.plot(time_ns, curves[sequence][arm].mean(axis=0),
                    color=COLOURS[arm], linestyle=STYLES[arm], lw=2.15,
                    solid_capstyle='round', zorder=4)
            value = curves[sequence][arm][1,proof_index]
            assert abs(600*value-expected)<1e-9
            ax.scatter([proof_ns],[value],s=38,facecolor='white',edgecolor=COLOURS[arm],
                       linewidth=1.25,zorder=5)
        ax.set_title(f'{chr(97 + panel)}   {sequence}', loc='left', pad=8)
        ax.set_xlim(0, 350)
        ax.set_ylim(0, 1.02)
        ax.set_xticks([0, 100, 200, 300, 350])
        ax.set_yticks([0, .25, .5, .75, 1])
        ax.set_yticklabels(['0', '0.25', '0.50', '0.75', '1.00'])
        ax.set_xlabel('Production time (ns)', labelpad=6)
        ax.grid(axis='y', color='#E1E5E8', linewidth=0.65, zorder=0)
        ax.spines[['top', 'right']].set_visible(False)
        ax.tick_params(direction='out', length=3, width=0.7)
    axes[0].set_ylabel('Largest component / 600 peptides', labelpad=8)
    fig.text(0.085, 0.105,
             'Thin lines: three individual starts per arm. Thick lines: equal-start mean. No smoothing.',
             fontsize=8.5, color='#47525C', ha='left')
    fig.text(0.085, 0.055,
             'Open circles: start 2 at 150.5 ns, matching the snapshot panel. Qualified association graph.',
             fontsize=8.5, color='#47525C', ha='left')
    build = FIGURE_ROOT / 'build'
    build.mkdir(parents=True, exist_ok=True)
    description = ('Actual accepted time_ps and lcc arrays; KWW/WFD A,H,OFF x three starts; '
                   'N=600; common 0.5–349.5 ns 1-ns grid; no smoothing. '
                   'Sources: ORGANIZATION_INTEGRATION_20261111/analysis_1b/RESULTS_1B_20261112 '
                   'and ROOT_ACCEPTANCE_1A_1B_20261119.json. '
                   '18 NPZ identities and 126 signed block means checked. '
                   'No equilibrium or contact-layout mediation claim.')
    fig.savefig(build / '04_formation.svg', metadata={'Title': 'Finite-time component formation',
                'Description': description, 'Creator': 'formation.py / Matplotlib', 'Date': '2026-11-24'})
    fig.savefig(build / '04_formation.png', dpi=240,
                metadata={'Description': description, 'Software': 'formation.py / Matplotlib'})
    plt.close(fig)
    print(json.dumps({'status': 'DRAWN_FROM_ACCEPTED_FRAME_DATA', 'runs': len(pins),
                      'frames_per_run': len(time_ns), 'source_SHA_checks': 18,
                      'metadata_SHA_checks': 18, 'signed_block_mean_checks': checked_blocks,
                      'new_trajectory_decode': False,
                      'outputs': ['build/04_formation.svg', 'build/04_formation.png']}))


if __name__ == '__main__':
    main()
