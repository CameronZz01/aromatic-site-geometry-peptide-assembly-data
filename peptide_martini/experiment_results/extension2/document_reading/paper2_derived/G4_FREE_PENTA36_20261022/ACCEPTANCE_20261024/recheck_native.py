"""Read-only source-byte recheck of the completed finite36; no XDR decode."""
from pathlib import Path
import json,shlex,subprocess
HERE=Path(__file__).resolve().parent
code=r'''
from pathlib import Path
import datetime,hashlib,json,os
root=Path('<node>/g4_free_penta36_20261022');rows=[];total=0
for row in json.loads((root/'inputs/INPUT_PLAN36.json').read_bytes())['runs']:
 d=root/'runs'/row['run_id'];t=json.loads((d/'TECHNICAL_COMPLETE.json').read_bytes());checked=[]
 for name,ref in t['files'].items():
  p=d/name;assert p.is_file()and p.stat().st_size==ref['bytes'];h=hashlib.sha256()
  with p.open('rb')as f:
   for b in iter(lambda:f.read(8<<20),b''):h.update(b)
  assert h.hexdigest()==ref['sha256'],str(p);checked.append(name);total+=ref['bytes']
 rows.append({'run_id':row['run_id'],'files':checked,'passed':True})
print(json.dumps({'UTC':datetime.datetime.now(datetime.timezone.utc).isoformat(),'runs':rows,'source_bytes_hashed':total,'XDR_decoded':False,'remote_writes':False}))
'''
p=subprocess.run(['ssh','-o','BatchMode=yes','-o','ConnectTimeout=12','Gromacs-bj1','nice -n 19 <node>/envs/wp2-analysis-20260919-v1/bin/python -B -c '+shlex.quote(code)],capture_output=True,text=True,timeout=120)
assert p.returncode==0,p.stderr;data=json.loads(p.stdout)
with(HERE/'NATIVE_SOURCE_BYTE_RECHECK.json').open('x')as f:json.dump(data,f,indent=2);f.write('\n')
print(json.dumps({'runs':len(data['runs']),'files':sum(len(x['files'])for x in data['runs']),'bytes':data['source_bytes_hashed']}))
