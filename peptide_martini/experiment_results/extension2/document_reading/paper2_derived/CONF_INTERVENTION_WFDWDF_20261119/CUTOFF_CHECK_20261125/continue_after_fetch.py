"""One local consumer of an existing stage_missing.py fetch. Never logs in or fetches.

Run once with Python 3.11 and the installed MDAnalysis environment. There are no
retries. A missing input, failed baseline or failed independent check stops the run.
"""
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
import fcntl
import json
import multiprocessing as mp
import os
from pathlib import Path
import subprocess
import sys
from tempfile import NamedTemporaryFile
import time

for var in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','VECLIB_MAXIMUM_THREADS','MKL_NUM_THREADS'):
    os.environ[var] = '1'
sys.dont_write_bytecode = True
from cutoff_replay import CUTS, STARTS, groups, inventory, must, replay

HERE = Path(__file__).resolve().parent
STAGED = HERE/'staged'
STATUS = HERE/'RUN_STATUS.md'
RESULT = HERE/'cutoff_summary.json'
CHECK = HERE/'cutoff_verification.json'


def status(stage, detail):
    now = datetime.now(timezone.utc).isoformat(timespec='seconds')
    with NamedTemporaryFile('w', dir=HERE, encoding='utf-8', delete=False, suffix='.status.tmp') as f:
        f.write('# Contact cutoff re-read | local run status\n\n'
                f'Updated: {now} (UTC)  process: {os.getpid()}\n\n'
                f'**{stage}**\n\n{detail}\n\n'
                'Scope fixed to 24 existing biased trajectories, two 2,891-frame windows and three aromatic-site contact cutoffs; no new MD is produced.\n')
    Path(f.name).replace(STATUS)
    print(f'{now} {stage}', flush=True)


def wait_for_transfer():
    # The producer holds an exclusive lock through the size/SHA checks and publication.
    # Never count a partially transferred file as a verified input.
    with (STAGED/'.stage.lock').open('rb') as f:
        while True:
            try:
                fcntl.flock(f, fcntl.LOCK_SH | fcntl.LOCK_NB)
                break
            except BlockingIOError:
                count = len(list(STAGED.glob('*/md.xtc')))
                partial = 0
                for p in STAGED.glob('*/*.partial/md.xtc'):
                    try:
                        partial += p.stat().st_size
                    except FileNotFoundError:
                        pass  # the producer just promoted the verified file
                status('Retrieval in progress; scientific results not yet generated',
                       f'Accepted by size and SHA: {4+count}/24 (4 pre-existing; {count}/20 newly added in this round). '
                       f'Temporary files currently being written: {partial:,} bytes.')
                time.sleep(20)
        rows = inventory([STAGED])
        missing = [n for n,r in rows.items() if r[3] is None]
        must(not missing, f'Retrieval has stopped with {len(missing)} still not ready; no partial analysis is started')
    return rows


def report(data):
    lines=['Numerical files: [full counts and per-start comparison](cutoff_summary.json) · '
           '[independent summary check](cutoff_verification.json). Below is the within-contact share, near arm minus separated arm, in percentage points. '
           'The same window uses the same six starts; repeated windows are not treated as independent samples.','',
           '| Window | Cutoff nm | Direction difference AA-C | Direction difference AA-F | Joint layout AA-C | Joint layout AA-F | Joint response difference F−C |',
           '|---|---:|---:|---:|---:|---:|---:|']
    for window, label in [('main','original primary window'), ('main_shift300','shifted window')]:
        for c in CUTS:
            g=data['responses'][window][f'{c:.2f}']
            vals=[g['AA_C']['delta']['mean'],g['AA_F']['delta']['mean'],g['AA_C']['M']['mean'],
                  g['AA_F']['M']['mean'],g['F_minus_C_response']['M']]
            lines.append('| '+label+f' | {c:.2f} | '+' | '.join(f'{100*v:+.2f}' for v in vals)+' |')
    lines.extend(['','This table varies only with the contact threshold; it is not used to declare equilibrium, threshold equivalence or a causal background effect.'])
    return '\n'.join(lines)


def main():
    os.chdir(HERE)
    os.nice(5)
    with (HERE/'.completion.lock').open('a') as guard:
        fcntl.flock(guard,fcntl.LOCK_EX | fcntl.LOCK_NB)
        must(not RESULT.exists() and not CHECK.exists(), 'existing output: not restarting')
        try:
            rows=wait_for_transfer()
            status('Complete inputs in place; starting per-frame replay','24/24 inputs complete; each worker process first checks the trajectory and contact-array digests. Using 4 low-priority, single-threaded local worker processes.')
            runs={}
            with ProcessPoolExecutor(max_workers=4, mp_context=mp.get_context('spawn')) as pool:
                todo={pool.submit(replay,n,r,False):n for n,r in sorted(rows.items())}
                for task in as_completed(todo):
                    n=todo[task]; runs[n]=task.result()
                    status('Per-frame replay in progress; no partial results published',f'Completed for both windows the 0.60 nm per-frame key sets and the seven-class denominator/share checks: {len(runs)}/24.')
            data={'scope':'retrospective 24 biased runs, two windows, paired starts',
                  'cutoffs_nm':CUTS,'starts':STARTS,'runs':dict(sorted(runs.items())),'responses':groups(runs)}
            with NamedTemporaryFile('w', dir=HERE, delete=False, suffix='.json.tmp') as temp:
                json.dump(data,temp,allow_nan=False,indent=1)
            os.link(temp.name,RESULT)
            Path(temp.name).unlink()
            status('24/24 replay complete; independent recomputation in progress','Per-frame results and the registered baseline have been checked; the summaries at the thresholds on both sides still await checking by a second program.')
            subprocess.run([sys.executable,'-B',str(HERE/'verify_cutoff.py'),str(RESULT),'--output',str(CHECK)],check=True)
            must(CHECK.is_file(), 'no verification file')
            status('Cutoff re-read and independent summary check complete',report(data))
        except Exception as e:
            status('Run stopped; no accepted conclusion published',f'{type(e).__name__}: {e}. No automatic resubmission or alternative choice of sample.')
            raise


if __name__ == '__main__':
    main()
