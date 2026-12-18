#!/usr/bin/env python3
"""Re-create the figure and table outputs of this repository and compare them with the released files.

    python3 reproduce.py [--out DIR] [--with-pymol]

The two data folders (data_use_and_planning/, peptide_martini/) are copied to DIR (default: ../paper2_reproduce_run),
every figure and table script listed in MANUSCRIPT_MAP.md is run there, and each released file is compared with the
file in DIR afterwards. The repository itself is not modified.

PDF and SVG files are compared after removing the creation date (PDF /CreationDate and the startxref offset that
follows from its length; SVG <dc:date>), which matplotlib writes at run time. All other files must be byte-identical.

The two PyMOL panel scripts (plate_panels.py and snapshot_panels.py) re-render the molecular panels of Figures 1 and 4.
They run only with --with-pymol and need PyMOL 3.1.8 at /Applications/PyMOL.app (plate_panels.py also accepts the
environment variable PAPER2_PYMOL). Without them, plates.py composes the figures from the released panel images.
"""
import argparse
import hashlib
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
MS = 'data_use_and_planning/paper2_manuscript_v0.23.3'
DER = 'peptide_martini/experiment_results/extension2/document_reading/paper2_derived'
# (name, script relative to the repository root, extra arguments; '{DER}' is replaced by the derived folder in DIR)
JOBS = [
    ('plate_panels', MS + '/figure_source/plate_panels.py', [], 'pymol'),
    ('snapshot_panels', MS + '/figure_source/snapshot_panels.py', [], 'pymol'),
    ('plates', MS + '/figure_source/plates.py', [], ''),
    ('figureS4', MS + '/figure_source/figureS4_chain_scope.py', [], ''),
    ('figureS7', MS + '/figure_source/figureS7_denominators.py', [], ''),
    ('mixture_figures', MS + '/figure_source/mixture_figures.py', [], ''),
    ('mixture_counts', MS + '/figure_source/mixture_counts.py', ['--archive', '{DER}'], ''),
    ('figure5_physical', MS + '/figure_source/figure5_physical.py', ['--rebind', '{DER}'], ''),
    ('network', MS + '/figure_source/network.py', [], ''),
    ('p1', MS + '/figure_source/p1.py', [], ''),
    ('interface', MS + '/figure_source/interface.py', [], ''),
    ('replay_figure1e', MS + '/tables/replay_figure1e_contact.py', [], ''),
    ('replay_mean_map', MS + '/tables/replay_mean_map.py', [], ''),
    ('metric_worked_example', MS + '/tables/metric_worked_example.py', [], ''),
    ('v0223_new_numbers', MS + '/tables/v0223_new_numbers.py', [], ''),
    ('v02210_target_response', MS + '/tables/v02210_target_response.py', [], ''),
    ('v02210_cross_check', MS + '/tables/v02210_target_response.py', ['--cross-check'], ''),
    ('v0225_term_operation', MS + '/tables/v0225_term_operation_numbers.py', [], ''),
    ('v0229_n200_site_use', MS + '/tables/v0229_n200_site_use.py', [], ''),
    ('chain_context_unified', MS + '/tables/chain_context_unified.py', [], ''),
    ('free_monomer_references', MS + '/tables/free_monomer_references.py', [], ''),
    ('figureS2_plate', 'data_use_and_planning/paper2_manuscript_v0.18/figures/S18_pair/plate.py', [], ''),
    ('figureS5', DER + '/SITE_SPACING_AND_BACKBONE_20261206/figure.py', [], ''),
    ('figureS1_sheets', DER + '/CI_RENDER_20261125/make_sheets.py', ['{DER}/CI_RENDER_20261125'], ''),
]


def norm(data, suffix):
    if suffix == '.pdf':
        data = re.sub(rb'/CreationDate \(D:[^)]*\)', b'', data)
        data = re.sub(rb'startxref\s+\d+', b'', data)
    elif suffix == '.svg':
        data = re.sub(rb'<dc:date>[^<]*</dc:date>', b'', data)
    return data


def digests(root):
    out = {}
    for d in ('data_use_and_planning', 'peptide_martini'):
        for p in sorted((root / d).rglob('*')):
            if p.is_file() and '__pycache__' not in p.parts:
                out[p.relative_to(root).as_posix()] = hashlib.sha256(p.read_bytes()).hexdigest()
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--out', default=str(HERE.parent / 'paper2_reproduce_run'))
    ap.add_argument('--with-pymol', action='store_true')
    a = ap.parse_args()
    out = Path(a.out).resolve()
    if out.exists():
        sys.exit(f'{out} exists; give a new --out directory')
    out.mkdir(parents=True)
    for d in ('data_use_and_planning', 'peptide_martini'):
        shutil.copytree(HERE / d, out / d)
    released = digests(HERE)
    env = dict(os.environ, TZ='UTC', PYTHONDONTWRITEBYTECODE='1')
    logs = out / 'logs'
    logs.mkdir()
    failed = []
    for name, script, args, need in JOBS:
        if need == 'pymol' and not a.with_pymol:
            print(f'{name:26s} skipped (needs --with-pymol)')
            continue
        s = out / script
        cmd = [sys.executable, '-B', str(s)] + [x.replace('{DER}', str(out / DER)) for x in args]
        with open(logs / f'{name}.log', 'w') as lf:
            rc = subprocess.run(cmd, cwd=s.parent, env=env, stdout=lf, stderr=subprocess.STDOUT).returncode
        print(f'{name:26s} rc={rc}')
        if rc:
            failed.append(name)
    after = digests(out)
    same = date_only = 0
    differ, missing = [], []
    for rel, h in released.items():
        if rel not in after:
            missing.append(rel)
        elif after[rel] == h:
            same += 1
        else:
            sfx = Path(rel).suffix.lower()
            if norm((HERE / rel).read_bytes(), sfx) == norm((out / rel).read_bytes(), sfx):
                date_only += 1
            else:
                differ.append(rel)
    extra = sorted(set(after) - set(released))
    report = [f'released files: {len(released)}', f'identical: {same}', f'differ only in creation date: {date_only}',
              f'differ: {len(differ)}', f'missing: {len(missing)}', f'new files written by the scripts: {len(extra)}']
    report += ['DIFFER ' + r for r in differ] + ['MISSING ' + r for r in missing] + ['NEW ' + r for r in extra]
    report += ['FAILED ' + n for n in failed]
    (out / 'REPORT.txt').write_text('\n'.join(report) + '\n')
    print('\n'.join(report[:6]))
    print(f'details: {out / "REPORT.txt"}')
    sys.exit(1 if differ or missing or failed else 0)


if __name__ == '__main__':
    main()
