"""One bounded, reproducible KW geometry run. Use seal, then start or resume with BOTH externally issued hashes.

Scientific calculation and reporting live in scheme_m_kw and kw_fixed_report. The old full/resume/tables
entrypoints cannot parse the fixed plan's dedicated fence. No status/report for an incomplete pool.
"""
from pathlib import Path
import contextlib
import fcntl
import hashlib
import json
import os
import re
import signal
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
LOCK = "KW_GEOM_LOCK.json"
STATE = "kw_attempt"
LEGACY = ("records", "FULL_DONE.json", "TABLES.txt", "RESULTS.json", "ABORTED_BUDGET.json")
EXPECTED = dict(records_per_run_window=2000, target_contact_poses_per_stream=100, cap_proposals_per_stream=131072,
                block=4096, seeds=[2026120301,2026120302], low_support_min=50, chunk=250, workers=12,
                wall_hours_cap=6, pair1_saved_records=True, gate_points=dict(XmY=1.0,B=1.0,R=2.0))

def check(ok, msg):
    if not ok:
        raise ValueError(msg)

def sha(p):
    with Path(p).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()

def jread(p):
    return json.loads(p.read_bytes())

def put(p, o):
    p.write_text(json.dumps(o, indent=1, sort_keys=True, allow_nan=False) + '\n', encoding='utf8')

def clock(start):
    # Persist absolute wall time across interruptions; monotonic detects wall-clock rollback on this boot.
    now=time.time(); mono=time.monotonic()
    check(now >= start['wall_start']-1, 'clock rollback: no resume')
    return max(now-start['wall_start'], mono-start['mono_start'])

def files_by_manifest(path, prefix):
    rows={}
    for line in path.read_text().splitlines():
        h,k=line.split(maxsplit=1)
        if k.startswith(prefix+'/') and k.endswith('.npz'):
            check('/' not in k[len(prefix)+1:] and k not in rows and re.fullmatch('[a-f0-9]{64}',h), 'bad manifest')
            rows[k]=h
    check(len(rows)==24, 'not 24 archived inputs')
    check(sorted(x.name for x in (path.parent/prefix).glob('*.npz'))==sorted(Path(x).name for x in rows), 'unexpected npz inventory')
    for k,h in rows.items():
        check(sha(path.parent/k)==h, 'manifest mismatch '+k)
    return [path.parent/k for k in rows]

def pack(core, root):
    # No coordinate decoding and no new reference values in seal mode. XTC byte hashes are checked at execution.
    core.check_pins()
    plan=root/'PLAN_FIXED.md'; code=root/'kw_geometry_guard.py'; report=root/'kw_fixed_report.py'
    prs=params(plan)
    adapter=core.D2/'PARATERA_CLUSTER_20261023/HETERO_AA24_CG6_20261110/package/reader_aa'
    paths=[code,report,root/'scheme_m_kw.py',root/'POOL_CHECK.json',root/'SHA256.txt',core.PAIR1/'SHA256.txt',
           adapter/'SOURCE_LOCK.json',core.ADAPTER.parent/'parents/hetaa__K24W08__AA_F__N32__HIGH__A__p1/npt.gro',
           core.D2/'JOINT_USE_PROSPECTIVE_PANEL/parents/hetaa__K24W08__AA_C__N32__HIGH__A__p1/npt.gro',*core.PINNED]
    for k,row in jread(adapter/'SOURCE_LOCK.json')['files'].items():
        target=adapter/k;check(sha(target)==row['sha256'], 'reader source mismatch');paths.append(target)
    paths+=files_by_manifest(root/'SHA256.txt','pool')
    if prs['pair1_saved_records']:
        paths+=files_by_manifest(core.PAIR1/'SHA256.txt','records')
    q=jread(root/'POOL_CHECK.json')
    check(q['status']=='POOL_QUALIFIED' and q['random_poses_generated'] is False and len(q['runs'])==24
          and q['totals']['contacts']==3101566 and q['totals']['mismatch_frozen_vs_independent']==0
          and q['totals']['mismatch_registered_vs_unwrapped']==0 and q['totals']['real_pose_rejected']==84, 'pool receipt')
    r=core.runs()
    return dict(schema='KW_ONE_SHOT_V1', plan_sha256=sha(plan),
                source_hashes={str(p.relative_to(core.D2)):sha(p) for p in sorted(set(paths))},
                streams={v['rid']:v['xtc_sha'] for v in r},params=prs)

def params(plan):
    s=plan.read_text(); chunks=re.findall(r'^\x60{3}kw-geometry-json\n(\{.*?\})\n\x60{3}$',s,re.S|re.M)
    check(len(chunks)==1 and not re.search(r'^\x60{3}json$',s,re.M), 'expected a single dedicated plan fence')
    prs=json.loads(chunks[0])
    check(all(prs.get(k)==v for k,v in EXPECTED.items()),'machine parameters differ from frozen budget/configuration')
    return prs

def identities(root,ph,lh):
    check(all(re.fullmatch('[0-9a-f]{64}',v) for v in (ph,lh)), 'two SHA256 values required')
    check(sha(root/'PLAN_FIXED.md')==ph and sha(root/LOCK)==lh, 'wrong external digest')
    frozen=jread(root/LOCK)
    check(frozen['schema']=='KW_ONE_SHOT_V1' and frozen['plan_sha256']==ph,'wrong plan binding')
    for n in ('kw_geometry_guard.py','scheme_m_kw.py','kw_fixed_report.py'):
        k=str((root/n).relative_to(root.parent))
        check(sha(root/n)==frozen['source_hashes'][k], 'changed executable: '+n)
    return frozen

def authorize(root,mode,ph,lh):
    check(not any((root/x).exists() for x in (*LEGACY,'release')), 'legacy, partial or released scientific output exists')
    state=root/STATE; binding=dict(plan_sha256=ph,lock_sha256=lh)
    if mode=='start':
        state.mkdir(); (state/'committed').mkdir()
        put(state/'STARTED.json',{**binding,'wall_start':time.time(),'mono_start':time.monotonic()})
    check((state/'STARTED.json').is_file() and not (state/'STOPPED.json').exists(), 'no valid resumable attempt')
    begun=jread(state/'STARTED.json')
    check(all(begun.get(k)==v for k,v in binding.items()),'resume for different lock')
    check(not (state/'REPORT_ATTEMPTED').exists(),'report already attempted; no retry')
    return state,begun

def name(job):
    return f"{job['run']['rid']}__w{job['window']}__r{job['ranks'][0]:05d}.npz"

def calc(job):
    import scheme_m_kw as core
    return core.run_unit(job)

def verify_data(p,job,prm,ids):
    import numpy as np
    with np.load(p,allow_pickle=False) as f:
        check(set(f.files)=={'meta','counts'}, 'wrong chunk archive')
        m,c=f['meta'],f['counts']
    ranks=job['ranks']; n=len(ranks)
    check(m.shape==(n,9) and c.shape==(n,len(prm['seeds']),18) and np.isfinite(m).all(),'chunk shape/NaN')
    check(np.all(m[:,0]==job['window']) and np.array_equal(np.sort(m[:,1]),ranks) and
          np.array_equal(m[:,1],m[:,1].astype(int)),'wrong rank/window')
    ordered=m[np.argsort(m[:,1])]
    check(np.array_equal(ordered[:,2:6],ids[:,0:4]) and np.array_equal(ordered[:,5],ordered[:,6]) and
          np.max(np.abs(ordered[:,7:9]-ids[:,4:6]))<1e-4, 'wrong record identity/geometry')
    check(c.dtype.kind in 'iu' and (c>=0).all() and np.array_equal(c[:,:,:16].sum(axis=2),c[:,:,16]) and
          (c[:,:,16]<=c[:,:,17]).all() and (c[:,:,17]%prm['block']==0).all() and (c[:,:,17]>0).all()
          and (c[:,:,17]<=prm['cap_proposals_per_stream']).all() and
          ((c[:,:,1:16].sum(axis=2)>=prm['target_contact_poses_per_stream'])|
           (c[:,:,17]==prm['cap_proposals_per_stream'])).all(),'invalid / incomplete pose streams')

def require_chunk(unit,job,binding):
    key=name(job); r=jread(unit/'sha.json')
    check(r==dict(binding,chunk=key,sha256=sha(unit/key)),'unbound, stale or corrupt committed chunk')

def expire(state):
    put(state/'STOPPED.json',dict(reason='wall budget expired; no tables; no resume',time=time.time()))

def worker(ph,lh,remaining):
    import numpy as np
    import scheme_m_kw as core
    import kw_fixed_report
    from multiprocessing import get_context
    state=HERE/STATE; begun=jread(state/'STARTED.json'); frozen=identities(HERE,ph,lh)
    check(pack(core,HERE)==frozen,'sealed inputs changed')
    prs=params(HERE/'PLAN_FIXED.md')
    check(remaining==21600,'wrong deadline')
    for r in core.runs():
        check(core.sha(r['xtc'])==r['xtc_sha'],'XTC differs from frozen audit: '+r['rid'])
    runroot=Path(tempfile.mkdtemp(prefix='temporary-',dir=state))
    dest=state/'committed'; bind=dict(plan_sha256=ph,lock_sha256=lh)
    internal=dict(target=prs['target_contact_poses_per_stream'],cap=prs['cap_proposals_per_stream'],
                  block=prs['block'],seeds=prs['seeds'],chunk=prs['chunk'])
    jobs=core.jobs(internal,runroot,False,prs['records_per_run_window'])
    keyed={name(j):j for j in jobs}
    check(len(keyed)==len(jobs)==384 and sum(len(j['ranks']) for j in jobs)==96000,'incomplete job inventory')
    expected={}
    for r in core.runs():
        P=core.load_pool(r['rid'])
        for w in range(2):
            ix=np.flatnonzero(P['window']==w)
            ix=ix[core.ordered(r['rid'],w,P['t_ps'][ix],P['x'][ix],P['y'][ix])[:prs['records_per_run_window']]]
            expected[r['rid'],w]=np.column_stack([P[v][ix] for v in ('t_ps','x','y','mask','sep','ratio')])
    check(all(x.name in keyed for x in dest.iterdir()), 'unexpected committed unit')
    def inspect(path,j):
        verify_data(path,j,prs,expected[j['run']['rid'], j['window']][j['ranks']])
    todo=[]
    for k,j in keyed.items():
        if (dest/k).exists():
            require_chunk(dest/k,j,bind); inspect(dest/k/k,j)
        else: todo.append(j)
    with get_context('spawn').Pool(prs['workers']) as workers:
        for k,n in workers.imap_unordered(calc,todo):
            j=keyed[k];check(n==len(j['ranks']), 'wrong worker result');inspect(runroot/k,j)
            unit=Path(tempfile.mkdtemp(prefix='commit-',dir=runroot)); (runroot/k).replace(unit/k)
            put(unit/'sha.json',dict(bind,chunk=k,sha256=sha(unit/k))); unit.rename(dest/k)
    check(set(x.name for x in dest.iterdir())==set(keyed),'missing chunks')
    flat=runroot/'records';flat.mkdir()
    for k,j in keyed.items():
        require_chunk(dest/k,j,bind);os.link(dest/k/k,flat/k)
    # Never select or release a partial report. A failed report cannot be retried after any result could be seen.
    with (state/'REPORT_ATTEMPTED').open('x') as f:f.write(ph+'\n')
    tbl,values=kw_fixed_report.generate(core,prs,flat)
    pending=runroot/'release';pending.mkdir()
    (pending/'TABLES.txt').write_text(tbl,encoding='utf8');put(pending/'RESULTS.json',values)
    put(pending/'RECEIPT.json',dict(bind,chunks=len(keyed),records=96000,
        chunks_sha256={k:jread(dest/k/'sha.json')['sha256'] for k in keyed},
        table_sha256=sha(pending/'TABLES.txt'),result_sha256=sha(pending/'RESULTS.json')))
    check(clock(begun)<remaining and not (state/'STOPPED.json').exists(),'budget expired before publish')
    # The supervisor, never a left-behind worker, publishes.
    (state/'READY').write_text(str(pending.relative_to(state))+'\n')

def supervise(mode,ph,lh):
    identities(HERE,ph,lh)
    # The invocation should fail before allocating the sole attempt if the chosen interpreter cannot do the work.
    from MDAnalysis.lib.formats.libmdaxdr import XTCFile
    import scipy.stats
    with (HERE/'.kw_geometry_writer.lock').open('a') as guard:
        fcntl.flock(guard,fcntl.LOCK_EX|fcntl.LOCK_NB)
        state,begun=authorize(HERE,mode,ph,lh)
        left=21600-clock(begun)
        if left<=0:expire(state);raise ValueError('six-hour budget exhausted')
        env=os.environ.copy();env.update({k:'1' for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS',
                                              'VECLIB_MAXIMUM_THREADS','NUMEXPR_NUM_THREADS','BLIS_NUM_THREADS')})
        env['PYTHONDONTWRITEBYTECODE']='1'
        env['KW_GEOM_GUARD_FD']=str(guard.fileno())
        proc=subprocess.Popen([sys.executable,'-B',str(Path(__file__).resolve()),'_worker',ph,lh],
                              env=env,start_new_session=True,pass_fds=(guard.fileno(),))
        try:
            while proc.poll() is None:
                if clock(begun)>=21600:
                    expire(state);raise TimeoutError('six-hour budget; no release')
                time.sleep(.25)
            if clock(begun)>=21600:expire(state);raise TimeoutError('six-hour budget; no release')
            if proc.returncode in (-signal.SIGINT,-signal.SIGTERM,-signal.SIGKILL) and not (state/'REPORT_ATTEMPTED').exists():
                raise InterruptedError('interrupted before reporting; locked resume remains possible inside original budget')
            if proc.returncode!=0:
                put(state/'STOPPED.json',dict(reason='worker failed; no table release',returncode=proc.returncode))
                raise ValueError('worker failed; no release, no retry')
            relative=Path((state/'READY').read_text().strip());pending=(state/relative).resolve()
            check(pending.is_relative_to(state.resolve()) and pending.name=='release','invalid staged receipt')
            r=jread(pending/'RECEIPT.json');check(r['plan_sha256']==ph and r['lock_sha256']==lh and
               r['table_sha256']==sha(pending/'TABLES.txt') and r['result_sha256']==sha(pending/'RESULTS.json'),'incomplete staging')
            check(clock(begun)<21600,'expired');pending.rename(HERE/'release')
            print('RELEASED',HERE/'release',flush=True)
        finally:
            # The leader can exit on a signal while its Pool children are still alive.
            with contextlib.suppress(ProcessLookupError):os.killpg(proc.pid,signal.SIGKILL)
            proc.wait()

def main():
    cmd,*args=sys.argv[1:]
    if cmd=='seal' and not args:
        import scheme_m_kw as core
        check(not any((HERE/x).exists() for x in (*LEGACY,STATE,'release',LOCK)),'not an unopened batch')
        frozen=pack(core,HERE)
        with (HERE/LOCK).open('x') as f:f.write(json.dumps(frozen,sort_keys=True,indent=1)+'\n')
        print('PLAN',frozen['plan_sha256'],'LOCK',sha(HERE/LOCK))
    elif cmd in ('start','resume') and len(args)==2:supervise(cmd,*args)
    elif cmd=='_worker' and len(args)==2:
        fd=int(os.environ.pop('KW_GEOM_GUARD_FD'));stat=os.fstat(fd);guard=(HERE/'.kw_geometry_writer.lock').stat()
        check((stat.st_dev,stat.st_ino)==(guard.st_dev,guard.st_ino),'no supervisor-held descriptor')
        begun=jread(HERE/STATE/'STARTED.json')
        def stop(*_):
            os.killpg(os.getpgrp(),signal.SIGKILL)
        left=21600-clock(begun);check(left>0,'expired')
        signal.signal(signal.SIGALRM,stop);signal.setitimer(signal.ITIMER_REAL,left)
        worker(*args,21600)
    else:raise ValueError('seal | start PLAN_SHA LOCK_SHA | resume PLAN_SHA LOCK_SHA')

if __name__=='__main__':main()
