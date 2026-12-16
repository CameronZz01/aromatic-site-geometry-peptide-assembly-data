#!/usr/bin/env python3
"""Single persistent FF6 read -> tables chain; no MD and no automatic retry."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys

HERE=Path(__file__).resolve().parent

def pin(path):
    raw=path.read_bytes();return {'path':str(path),'size':len(raw),'sha256':hashlib.sha256(raw).hexdigest()}

def main():
    p=argparse.ArgumentParser();p.add_argument('--source-plan',required=True);p.add_argument('--read-go',required=True);p.add_argument('--output',required=True);a=p.parse_args()
    out=Path(a.output);out.mkdir(parents=True,exist_ok=False)
    with (out/'readout.jsonl').open('xb') as stdout,(out/'stderr.log').open('xb') as stderr:
        result=subprocess.run([sys.executable,'-B',str(HERE/'ff6_science_read.py'),'--source-plan',a.source_plan,'--read-go',a.read_go,'--execute'],
                              stdin=subprocess.DEVNULL,stdout=stdout,stderr=stderr)
    if result.returncode:
        (out/'STOP.json').write_text(json.dumps({'status':'READ_STOP_NO_RETRY','returncode':result.returncode,'readout':pin(out/'readout.jsonl')},sort_keys=True)+'\n')
        return result.returncode
    from ff6_tables import build
    tables=build(HERE/'reuse/frozen_A_readout.jsonl',out/'readout.jsonl',HERE/'reuse/frozen_OFF_readout.jsonl',out/'tables')
    final={'status':'FF6_READ_AND_TABLES_COMPLETE_ROOT_ACCEPTANCE_PENDING','n_H_runs':tables['n_H_runs'],
           'source_plan':pin(Path(a.source_plan)),'READ_GO':pin(Path(a.read_go)),
           'readout':pin(out/'readout.jsonl'),'tables':pin(out/'tables/FF6_science_tables.json'),
           'MD_started':False,'association_R_in_scope':False,'scientific_sampling_PASS':False}
    (out/'COMPLETE.json').write_text(json.dumps(final,sort_keys=True)+'\n')
    return 0

if __name__=='__main__':raise SystemExit(main())
