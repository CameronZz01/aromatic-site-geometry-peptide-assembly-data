#!/usr/bin/env python3
"""Run the figure, table and checking scripts in a copy of the repository and compare every file with the released one.

    python3 reproduce.py [--out DIR] [--with-pymol]

PDF and SVG files count as equal if they differ only in dates, element identifiers, font subsets (same page image) or
the last digit of SVG coordinates, and tables (TSV) if their numbers agree to 1e-12. All other files must be
byte-identical. --with-pymol also re-renders the molecular panels of Figures 1a, 6b, S13 and S23 (PyMOL 3.1.8;
environment variable PAPER2_PYMOL if it is not in /Applications).
"""
import argparse
import hashlib
import math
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
ART = 'data_use_and_planning/paper2_article_20261230'
FIG = ART + '/figure_source'
RING = 'data_use_and_planning/paper2_ring_atom_and_context_analyses_20261224'
AUDIT = 'third_party/nature_figure_scripts'
PYMOL = os.environ.get('PAPER2_PYMOL') or '/Applications/PyMOL.app/Contents/MacOS/PyMOL'
FOLDERS = ('data_use_and_planning', 'peptide_martini', 'third_party')
# name, script, arguments, requirement; figure numbers are those of the article
JOBS = [
    ('figure1', FIG + '/figure1.py', [], ''),
    ('figures2_3', FIG + '/figures2_3.py', [], ''),
    ('figure4', FIG + '/figure4.py', [], ''),
    ('figure5', ART + '/n200/figure5.py', [], ''),
    ('figure6', FIG + '/figure6.py', [], ''),
    ('figures7_S29', FIG + '/figure7_S29.py', [], ''),
    ('figure8', FIG + '/figure8.py', [], ''),
    ('figure9', FIG + '/figure9.py', [], ''),
    ('figure10', FIG + '/figure10.py', [], ''),
    ('figureS28', FIG + '/figureS28.py', [], ''),
    ('figureS3', M29 + '/source/si_vectors/s3.py', [], ''),
    ('figureS9', M29 + '/source/si_vectors/s9.py', [], ''),
    ('figureS14', M29 + '/source/si_vectors/s14.py', [], ''),
    ('figureS15', M29 + '/source/s15/render.py', [], ''),
    ('figureS16', M29 + '/source/s16/plot.py', [], ''),
    ('figureS17', M29 + '/source/s17/render.py', [], ''),
    ('figureS27', M29 + '/source/si_vectors/s27.py', [], ''),
    ('other_SI_figures', M29 + '/source/si_plates/assemble.py', [], ''),
    ('KWW_distance_tables', ART + '/kww/tables.py', [], ''),
    ('KWW_bead_tables', ART + '/kww_beads/tables.py', [], ''),
    ('KWW_bead_history', ART + '/kww_beads/check_tables.py', [], ''),
    ('WFD_KWW_bead_table', ART + '/kww_beads/across_sequences.py', [], ''),
    ('common_probe', ART + '/common_probe/tables.py', [], ''),
    ('N200_joint_use', ART + '/n200/analyze.py', [], ''),
    ('N200_second_calculation', ART + '/n200/independent.py', [], ''),
    ('S55_strata', ART + '/section_S55/conditional.py', [], ''),
    ('S55_second_calculation', ART + '/section_S55/verify_effects.py', [], ''),
    ('S55_probe_scope', ART + '/section_S55/scope.py', [], ''),
    ('S56_chain_context', ART + '/section_S56/rebuild.py', [], ''),
    ('S57_obstacle_classes', ART + '/section_S57/tables.py', [], ''),
    ('table_S90b', ART + '/table_S90b/audit.py', [], ''),
    ('values_S3_S9', M29 + '/checks/check_s3_s9.py', [], ''),
    ('table1', M29 + '/numerical_supplement/source/rev291/sites/recount.py', [], ''),
    ('table_S26', M29 + '/source/table_S26/s26_ref.py', [], ''),
    ('chain_context', RING + '/03_chain_context/compile_chain_context.py', [], ''),
    ('surface_tables', M29 + '/source/surface/check_tables.py', [], ''),
    ('numerical_supplement', M29 + '/numerical_supplement/verify.py', [], ''),
    ('molecules_1a_6b', FIG + '/render_pymol_scenes.py', [], 'pymol -r'),
    ('molecules_S23', MS + '/figure_source/plate_panels.py', [], 'pymol'),
    ('snapshots_S13', MS + '/figure_source/snapshot_panels.py', [], 'pymol'),
    ('plate_S18', MS + '/revision/plate252/transfer252.py', [], ''),
    ('plate_S19', MS + '/revision/fig26_256/figure2.py', [], ''),
    ('plate_S20', MS + '/figure_source/network.py', [], ''),
    ('plates_S12_S21', MS + '/revision/fig4_256/render.py', [], ''),
    ('plates_S13_S22', MS + '/revision/fig5_256/split.py', [], ''),
    ('plates_S23_S24', MS + '/revision/fig26_256/figures67.py', [], ''),
    ('plates_S25_S26', MS + '/figure_source/v0241/plates.py', [], ''),
    ('plate_S1', MS + '/figure_source/v0241/s1.py', [], ''),
    ('plate_S10', MS + '/revision/wfd25/figure.py', [], ''),
    ('plate_S11', MS + '/revision/si254/blocks254.py', [], ''),
    ('plate_S6', MS + '/figure_source/plates.py', [], ''),
    ('plate_S4', MS + '/figure_source/figureS4_chain_scope.py', [], ''),
    ('plate_S7', MS + '/figure_source/figureS7_denominators.py', [], ''),
    ('p1', MS + '/figure_source/p1.py', [], ''),
    ('plate_S8', MS + '/figure_source/interface.py', [], ''),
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
    ('plate_S2', 'data_use_and_planning/paper2_manuscript_v0.18/figures/S18_pair/plate.py', [], ''),
    ('plate_S5', DER + '/SITE_SPACING_AND_BACKBONE_20261206/figure.py', [], ''),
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


def same_tsv(a, b):
    a, b = ([row.split('\t') for row in x.decode().splitlines()] for x in (a, b))
    if [len(r) for r in a] != [len(r) for r in b]:
        return False
    for x, y in zip(sum(a, []), sum(b, [])):
        if x != y:
            try:
                if not math.isclose(float(x), float(y), rel_tol=1e-12, abs_tol=1e-12):
                    return False
            except ValueError:
                return False
    return True


def same(a, b, suffix):
    a, b = norm(a, suffix), norm(b, suffix)
    return a == b or (suffix == '.svg' and same_svg(a, b)) or (suffix == '.pdf' and same_pdf(a, b)) or (suffix == '.tsv' and same_tsv(a, b))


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
        if need and not a.with_pymol:
            print(f'{name:26s} skipped (needs --with-pymol)')
            continue
        s = out / script
        env = environment(out, script)
        cmd = [sys.executable, '-B', str(s)] + [x.replace('{DER}', str(out / DER)) for x in args]
        if need == 'pymol -r':
            cmd = [PYMOL, '-cq', '-r', str(s)]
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
              f'run-time or last-digit differences only: {run_time_only}',
              f'differ: {len(differ)}', f'missing: {len(missing)}', f'new files written by the scripts: {len(extra)}']
    report += ['DIFFER ' + r for r in differ] + ['MISSING ' + r for r in missing] + ['NEW ' + r for r in extra]
    report += ['FAILED ' + n for n in failed]
    (out / 'REPORT.txt').write_text('\n'.join(report) + '\n')
    print('\n'.join(report[:6]))
    print(f'details: {out / "REPORT.txt"}')
    sys.exit(1 if differ or missing or failed else 0)


if __name__ == '__main__':
    main()
