#!/usr/bin/env python3
"""Re-create the figure and table outputs of this repository and compare them with the released files.

    python3 reproduce.py [--out DIR] [--with-pymol]

The two data folders (data_use_and_planning/, peptide_martini/) and third_party/ are copied to DIR (default:
../paper2_reproduce_run), every figure, table and checking script listed in MANUSCRIPT_MAP.md is run there, and each
released file is compared with the file in DIR afterwards. The repository itself is not modified.

PDF and SVG files are compared after removing what matplotlib writes at run time: the creation date (PDF
/CreationDate and the startxref offset that follows from its length; SVG <dc:date>) and the random SVG element
identifiers (p, m or image followed by ten hexadecimal digits). A PDF that still differs counts as equal if every page
has the same size, the same words at the same places and the same 200 dpi image (some font subsets depend on the
library versions); an SVG that still differs counts as equal if its numbers agree within 2e-6. All other files must be
byte-identical.

The two PyMOL panel scripts (plate_panels.py and snapshot_panels.py) re-render the molecular panels of Figure S23 and
Figure S13. They run only with --with-pymol and need PyMOL 3.1.8 at /Applications/PyMOL.app (plate_panels.py also
accepts the environment variable PAPER2_PYMOL). Without them, the figure scripts use the released panel images.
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
MS = 'data_use_and_planning/paper2_manuscript_v0.25.6'
DER = 'peptide_martini/experiment_results/extension2/document_reading/paper2_derived'
M29 = 'data_use_and_planning/paper2_manuscript_v0.29.1'
M26 = 'data_use_and_planning/paper2_manuscript_v0.26'
RING = 'data_use_and_planning/paper2_ring_atom_and_context_analyses_20261224'
AUDIT = 'third_party/nature_figure_scripts'
FOLDERS = ('data_use_and_planning', 'peptide_martini', 'third_party')
# (name, script relative to the repository root, extra arguments, requirement);
# '{DER}' is replaced by the derived folder in DIR. Scripts in MS (manuscript version 0.25.6) run with MS/figure_source
# on PYTHONPATH, all others with AUDIT. The first 17 jobs belong to manuscript version 0.29.1; the names of the other
# jobs keep the figure numbers of version 0.25.6 (MANUSCRIPT_MAP.md gives the current numbers).
JOBS = [
    ('v0291_figure1', RING + '/08_stage2_figures/build_figure1.py', [], ''),
    ('v0291_figure2', M29 + '/source/f2/render.py', [], ''),
    ('v0291_figure3', M26 + '/plot23/figures23.py', [], ''),
    ('v0291_figure4', RING + '/08_stage2_figures/build_figure4.py', [], ''),
    ('v0291_figures5_6', M29 + '/source/fig56/render.py', [], ''),
    ('v0291_figure7', RING + '/08_stage2_figures/build_figure7.py', [], ''),
    ('v0291_figures8_9', M29 + '/source/fig48/render.py', [], ''),
    ('v0291_figureS14', M26 + '/plot4.py', [], ''),
    ('v0291_figureS15', M29 + '/source/s15/render.py', [], ''),
    ('v0291_figureS16', M29 + '/source/s16/plot.py', [], ''),
    ('v0291_figureS17', M29 + '/source/s17/render.py', [], ''),
    ('v0291_figureS27', RING + '/08_stage2_figures/build_figureS27.py', [], ''),
    ('v0291_figures_S3_S9', M29 + '/checks/check_s3_s9.py', [], ''),
    ('v0291_table1', M29 + '/numerical_supplement/source/rev291/sites/recount.py', [], ''),
    ('v0291_chain_context', RING + '/03_chain_context/compile_chain_context.py', [], ''),
    ('v0291_surface_tables', M29 + '/source/surface/check_tables.py', [], ''),
    ('v0291_numerical', M29 + '/numerical_supplement/verify.py', [], ''),
    ('plate_panels', MS + '/figure_source/plate_panels.py', [], 'pymol'),
    ('snapshot_panels', MS + '/figure_source/snapshot_panels.py', [], 'pymol'),
    ('figure1', MS + '/revision/plate252/transfer252.py', [], ''),
    ('figure2', MS + '/revision/fig26_256/figure2.py', [], ''),
    ('figure3', MS + '/figure_source/network.py', [], ''),
    ('figure4_S12', MS + '/revision/fig4_256/render.py', [], ''),
    ('figure5_S13', MS + '/revision/fig5_256/split.py', [], ''),
    ('figures6_7', MS + '/revision/fig26_256/figures67.py', [], ''),
    ('figures8_9', MS + '/figure_source/v0241/plates.py', [], ''),
    ('figureS1', MS + '/figure_source/v0241/s1.py', [], ''),
    ('figureS10', MS + '/revision/wfd25/figure.py', [], ''),
    ('figureS11', MS + '/revision/si254/blocks254.py', [], ''),
    ('plates', MS + '/figure_source/plates.py', [], ''),
    ('figureS4', MS + '/figure_source/figureS4_chain_scope.py', [], ''),
    ('figureS7', MS + '/figure_source/figureS7_denominators.py', [], ''),
    ('p1', MS + '/figure_source/p1.py', [], ''),
    ('interface', MS + '/figure_source/interface.py', [], ''),
    ('mixture_figures', MS + '/figure_source/mixture_figures.py', [], ''),
    ('mixture_counts', MS + '/figure_source/mixture_counts.py', ['--archive', '{DER}'], ''),
    ('figure5_physical', MS + '/figure_source/figure5_physical.py', ['--rebind', '{DER}'], ''),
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
    ('check_S66_S75', MS + '/revision/new_si/check.py', [], ''),
    ('check_S68a', MS + '/revision/bounds255/check.py', [], ''),
    ('check_S76_S78', MS + '/revision/check_S40.py', [], ''),
    ('check_S79_S82', MS + '/revision/check_S41.py', [], ''),
    ('check_S83_S85', MS + '/revision/check_S42.py', [], ''),
    ('figureS2', 'data_use_and_planning/paper2_manuscript_v0.18/figures/S18_pair/plate.py', [], ''),
    ('figureS5', DER + '/SITE_SPACING_AND_BACKBONE_20261206/figure.py', [], ''),
    ('ci_render_sheets', DER + '/CI_RENDER_20261125/make_sheets.py', ['{DER}/CI_RENDER_20261125'], ''),
]


def norm(data, suffix):
    if suffix == '.pdf':
        data = re.sub(rb'/CreationDate \(D:[^)]*\)', b'', data)
        data = re.sub(rb'startxref\s+\d+', b'', data)
    elif suffix == '.svg':
        data = re.sub(rb'<dc:date>[^<]*</dc:date>', b'', data)
        data = re.sub(rb'\b(p|m|image)[0-9a-f]{10}\b', rb'\1', data)
    return data


def same_svg(a, b):
    number = re.compile(rb'-?\d+\.\d+(?:e-?\d+)?')
    if number.sub(b'#', a) != number.sub(b'#', b):
        return False
    return all(abs(float(x) - float(y)) <= 2e-6 for x, y in zip(number.findall(a), number.findall(b)))


def same_pdf(a, b):
    import pymupdf
    with pymupdf.open(stream=a, filetype='pdf') as x, pymupdf.open(stream=b, filetype='pdf') as y:
        return len(x) == len(y) and all(p.rect == q.rect and p.get_text('words') == q.get_text('words')
                                        and p.get_pixmap(dpi=200).samples == q.get_pixmap(dpi=200).samples
                                        for p, q in zip(x, y))


def same(a, b, suffix):
    """Equal up to run-time fields, or (PDF, SVG) equal as drawn."""
    a, b = norm(a, suffix), norm(b, suffix)
    return a == b or (suffix == '.svg' and same_svg(a, b)) or (suffix == '.pdf' and same_pdf(a, b))


def environment(root, script):
    helpers = MS + '/figure_source' if script.startswith(MS + '/') else AUDIT
    return dict(os.environ, TZ='UTC', PYTHONDONTWRITEBYTECODE='1', PYTHONPATH=str(Path(root) / helpers))


def digests(root):
    out = {}
    for d in FOLDERS:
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
    for d in FOLDERS:
        shutil.copytree(HERE / d, out / d)
    released = digests(HERE)
    logs = out / 'logs'
    logs.mkdir()
    failed = []
    for name, script, args, need in JOBS:
        if need == 'pymol' and not a.with_pymol:
            print(f'{name:26s} skipped (needs --with-pymol)')
            continue
        s = out / script
        env = environment(out, script)
        cmd = [sys.executable, '-B', str(s)] + [x.replace('{DER}', str(out / DER)) for x in args]
        with open(logs / f'{name}.log', 'w') as lf:
            rc = subprocess.run(cmd, cwd=s.parent, env=env, stdout=lf, stderr=subprocess.STDOUT).returncode
        print(f'{name:26s} rc={rc}')
        if rc:
            failed.append(name)
    after = digests(out)
    identical = run_time_only = 0
    differ, missing = [], []
    for rel, h in released.items():
        if rel not in after:
            missing.append(rel)
        elif after[rel] == h:
            identical += 1
        else:
            sfx = Path(rel).suffix.lower()
            if same((HERE / rel).read_bytes(), (out / rel).read_bytes(), sfx):
                run_time_only += 1
            else:
                differ.append(rel)
    extra = sorted(set(after) - set(released))
    report = [f'released files: {len(released)}', f'identical: {identical}',
              f'PDF or SVG with run-time differences only: {run_time_only}',
              f'differ: {len(differ)}', f'missing: {len(missing)}', f'new files written by the scripts: {len(extra)}']
    report += ['DIFFER ' + r for r in differ] + ['MISSING ' + r for r in missing] + ['NEW ' + r for r in extra]
    report += ['FAILED ' + n for n in failed]
    (out / 'REPORT.txt').write_text('\n'.join(report) + '\n')
    print('\n'.join(report[:6]))
    print(f'details: {out / "REPORT.txt"}')
    sys.exit(1 if differ or missing or failed else 0)


if __name__ == '__main__':
    main()
