"""Re-read local source records only. Print a TSV; no simulation, downloads or file writes.

Usage: python3 check.py [preparation|recipes|plans] [path to data_use_and_planning]
"""
import csv
import json
import re
import sys
from hashlib import sha256
from pathlib import Path


BASE = Path(sys.argv[2]) if len(sys.argv) > 2 else Path(__file__).resolve().parents[3]
OLD = BASE / 'paper2_P1_continuation_and_packing_originals_20261217'
MID = BASE / 'paper2_P1_node_originals_20261218'
NATIVE = BASE / 'paper2_P0P1_WFD_20261219'
CROSS = BASE / 'paper2_P2_WFD_20261218'
FF = (BASE.parent / 'peptide_martini/experiment_results/extension2/document_reading/paper2_derived'
      / 'SECOND_STAGE_DIRECT_INTERVENTIONS_20261017/FF6')
writer = csv.writer(sys.stdout, delimiter='\t', lineterminator='\n')


def read(path):
    return path.read_text(errors='replace')


def one(pattern, data):
    matches = re.findall(pattern, data, flags=re.M)
    if len(matches) != 1:
        raise ValueError((pattern, matches[:3], len(matches)))
    return matches[0]


def field(key, data):
    return one(r'^[ \t]*' + re.escape(key) + r'[ \t]*=[ \t]*(\S+)', data)


def source_dirs():
    yield 'S33-WFD', OLD.glob('bj1/*/runs/WFD_r?_[AH]'), 6
    yield 'S33-KWW', OLD.glob('*/*/runs/KWW_slo?_[AH]'), 6
    yield 'S33-intermediate', MID.glob('*/*/B/WFD_r?_k*'), 6
    yield 'S34-original', NATIVE.glob('raw/experiments/*/*/native/r?_[AH]'), 6
    yield 'S36-crossed', CROSS.glob('raw/experiments/*/*/trr/s?_k*_[NF]'), 24


def console(run, stage):
    # Old warnings were in stderr, not necessarily in GROMACS log files.
    if OLD in run.parents:
        logs = run.parents[1] / 'logs' / run.name
        if stage == 'md':
            file = run / 'production.stderr'
            if not file.exists():
                file = logs / 'production_mdrun.stderr'
        else:
            file, = logs.glob('*_' + stage + '_mdrun.stderr')
        return read(file) + read(file.with_suffix('.stdout'))
    if MID in run.parents:
        return read(run / ('console.txt' if stage == 'md' else stage + '_console.txt'))
    return read(run / (stage + '_run.txt'))


def warning_steps(log, out):
    steps = set()
    for data in (log, out):
        lines = re.findall(r'Step\s+(\d+), time [^\n]*LINCS WARNING', data)
        assert len(lines) == data.count('LINCS WARNING')
        assert not re.search(r'Fatal error|Segmentation fault|SETTLE ERROR', data, re.I)
        steps.update(map(int, lines))
    return sorted(steps)


def preparation():
    writer.writerow(['series','run','em_target','em_initial_nm','em_steps','max_force','em_warning_steps',
                     'em_n','nvt_n','npt_n','production_n','md_lincs_order','md_lincs_iter',
                     'continuation_segments','continuation_n','gro_sha256'])
    for series, paths, expected in source_dirs():
        runs = sorted(paths)
        assert len(runs) == expected
        for run in runs:
            log = read(run / 'em.log')
            out = console(run, 'em')
            assert field('integrator', log) == 'steep' and field('emtol', log) == '10'
            steps = int(one(r'Steepest Descents converged to machine precision in (\d+) steps', log))
            force = float(one(r'^Maximum force\s*=\s*(\S+)', log))
            assert 10 < force and 'Finished mdrun' in log
            if series.startswith(('S34', 'S36')):
                assert force <= 500
            warn = warning_steps(log, out)
            dyn = []
            for stage, dt, n in [('nvt', .01, 50000),('npt', .02, 50000),('md', .02, 17500000)]:
                data = read(run / (stage + '.log'))
                out = console(run, stage)
                assert float(field('dt',data)) == dt and int(field('nsteps',data)) == n
                assert re.search(rf'^\s*{n}\s+{int(n*dt)}\.0+\s*$', data, re.M), (run, stage)
                assert 'Finished mdrun' in data
                dyn.append(len(warning_steps(data, out)))
            ext = []
            if OLD in run.parents:
                pieces = sorted(MID.glob('*/*/**/' + run.name + '/md.part*.log'))
                assert len(pieces) in (1,2)
                for piece in pieces:
                    ext.append(len(warning_steps(read(piece), read(piece.parent / 'console.txt'))))
                assert re.search(r'^\s*35000000\s+700000\.0+\s*$', read(pieces[-1]), re.M)
            writer.writerow([series,run.name,10,field('emstep',log),steps,force,
                             ','.join(map(str,warn)) or '-',len(warn),*dyn,
                             field('lincs-order',data),field('lincs-iter',data),
                             len(ext),sum(ext) if ext else 'NA',sha256((run/'system.gro').read_bytes()).hexdigest()])
            assert not any(dyn + ext), run.name


def recipes():
    build = FF / 'v0_2_package'
    receipt = FF / 'BJ2N_CURRENT_ACCEPTANCE/INDEPENDENT_MD6_ACCEPTANCE.json'
    checks = {x['run_id']:x['actual_checks'] for x in json.loads(read(receipt))['actual_TPR_build_rechecks']}
    assert len(checks) == 6
    writer.writerow(['packing','peptides','box_nm','waters','Na','Cl','temperature_K','pressure_bar',
                     'nvt_ps','npt_ps','md_ps','md_dt_ps','A_H_checked','H_term_beads','gro_sha256'])
    for rid, verified in sorted(checks.items()):
        name = rid.removesuffix('_H')
        common = build / 'inputs/common' / name
        top = read(common/'topol.top')
        peptides,water,na,cl = [int(one(r'^'+key+r'\s+(\d+)\s*$',top)) for key in ('PEP_0','W','NA','CL')]
        assert (peptides,na,cl)==(1200,723,1923)
        gro = common/'system.gro'
        assert list(map(float,read(gro).splitlines()[-1].split())) == [20,20,20]
        for stage, n, dt in [('nvt',50000,.01),('npt',50000,.02),('production',17500000,.02)]:
            for file in (build / 'reference_A'/name/(stage+'_mdout.mdp'),
                         build / 'mdp'/(name+'_A')/(stage+'.mdp')):
                mdp = read(file)
                assert float(field('dt',mdp))==dt and int(field('nsteps',mdp))==n
                assert set(map(float,one(r'^ref-t\s*=\s*([^\n]+)',mdp).split()))=={303}
                if stage != 'nvt':
                    assert float(field('ref-p',mdp))==1
        for stage in ('em','md'):
            assert verified[stage]['all_other_projection_fields_exactly_equal']
            assert verified[stage]['source_parameters_frozen_parser_pass']
        writer.writerow([name,peptides,20,water,na,cl,303,1,500,1000,350000,.02,'yes',
                         ','.join(map(str,verified['md']['removed_atoms_1based'])),sha256(gro.read_bytes()).hexdigest()])


def plans():
    writer.writerow(['SI','record_name','source_date','identical_deployed_copies','sha256'])
    for sec,root,file,day,paired in [
        ('S34,S39',NATIVE,'PLAN.md',19,True),
        ('S36',CROSS,'PROTOCOL.md',18,True),
        ('S36',CROSS,'TRR_ADDENDUM.md',18,True),
        ('S36',CROSS,'scientific_value_assessment.md',18,False),
        ('S36,S37',CROSS,'P2A_AUX_PREREAD.md',19,False),
        ('S39',NATIVE,'branches/AMENDMENT.md',19,True)]:
        record = (root/file).read_bytes()
        copies = list(root.glob('raw/experiments/*/*/' + file)) if paired else []
        assert not paired or (len(copies)==2 and all(p.read_bytes()==record for p in copies))
        writer.writerow([sec,file,f'2026-12-{day}',len(copies) if paired else 'NA',sha256(record).hexdigest()])


if __name__ == '__main__':
    {'preparation':preparation, 'recipes':recipes, 'plans':plans}[sys.argv[1] if len(sys.argv)>1 else 'preparation']()
