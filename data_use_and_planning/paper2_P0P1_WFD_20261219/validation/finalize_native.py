"""Watch only local completed rsync destination names and validate once, no network writes."""
import struct, json, hashlib,time,datetime as dt,sys
from pathlib import Path
V=Path(__file__).resolve().parent
root=V.parent/'raw/experiments/2026.12.19_WFD_WFD-B-261219-004'
def utc():return dt.datetime.now(dt.timezone.utc).isoformat()
def verify(z,f):
 a=hashlib.sha256();b=hashlib.sha256()
 assert f.stat().st_size==z['full_bytes'] and not f.is_symlink()
 with f.open('rb') as g:
  for i in range(17501):
   head=g.read(92)
   assert struct.unpack('>iiif',head[:16])==(1995,z['atoms'],i*1000,i*20)
   nb=struct.unpack('>i',head[-4:])[0];assert 0<nb<4000000
   raw=head+g.read((nb+3)//4*4)
   a.update(raw)
   if i in (0,17500) or i%50==25:b.update(raw)
  assert g.read(1)==b''
 assert a.hexdigest()==z['source_xtc']==z['source'] and b.hexdigest()==z['grid']
 return dict(sha256=a.hexdigest(),grid=b.hexdigest(),bytes=f.stat().st_size,at=utc())
if __name__=='__main__':
 p=V/'native.json';r=json.loads(p.read_text())
 assert r['status']=='passed' and len(r['arms'])==6
 pending=set(r['arms']);result={}
 report=V/'full_native.json'
 assert not report.exists()
 until=time.monotonic()+(7200 if '--wait' in sys.argv else 0)
 while pending:
  for n in sorted(pending):
   v=r['arms'][n];f=root/v['host']/n/'md.xtc'
   if not f.is_file():continue
   result[n]=verify(v,f);pending.remove(n)
   print(n,'full XTC plus local grid matched',flush=True)
  if not pending:break
  if time.monotonic()>until:sys.exit('Missing full local files: '+repr(pending))
  time.sleep(12)
 with report.open('x') as g:
  json.dump(dict(at=utc(),status='passed',binding=hashlib.sha256(p.read_bytes()).hexdigest(),arms=result),g,indent=1)
 print('full archive verification passed',flush=True)
