"""E3 G6 N32 reader: M2/M3-specific aromatic sites, no large-box graph/R transfer."""
import json
from pathlib import Path
import reader_frozen as R
from pbc_adapter import install

HERE = Path(__file__).resolve().parent
R.HERE = HERE

def topology(text, sequence):
    R.require(sequence in ('WDF','WFD'), 'E3_sequence_domain')
    section = ''; atoms = []; edges = []; virtual = []
    for line in text.splitlines():
        line = line.split(';',1)[0].strip()
        if not line or line.startswith('#'): continue
        if line.startswith('['): section = line.strip('[] ').strip(); continue
        t = line.split()
        if section == 'atoms':
            R.require(int(t[0]) == len(atoms)+1, 'atom_number_order')
            atoms.append({'resid':int(t[2]),'resname':t[3],'name':t[4],'mass':float(t[7]) if len(t)>7 else None})
        elif section in ('bonds','constraints'):
            edges.append((int(t[0])-1,int(t[1])-1))
        elif section == 'virtual_sitesn':
            R.require(t[1]=='2','unexpected_virtual_function')
            v=int(t[0])-1; ps=[int(x)-1 for x in t[2:]]
            virtual.append((v,ps)); edges.extend((v,q) for q in ps)
    R.require(len(atoms) in (11,12),'G6_topology_size')
    names={'W':'TRP','D':'ASP','F':'PHE'}
    R.require([next(a['resname'] for a in atoms if a['resid']==k) for k in (1,2,3)] == [names[x] for x in sequence], 'G6_sequence_identity')
    for resid in (1,2,3):
        local=[a for a in atoms if a['resid']==resid]
        R.require(sum(a['name']=='BB' for a in local)==1 and sum(a['name']=='SC1' for a in local)==1, 'G6_BB_SC1_identity')
    select=[]; counts=[]
    for resid, code in enumerate(sequence,1):
        if code not in ('W','F'): continue
        inds=[i for i,a in enumerate(atoms) if a['resid']==resid and a['name'].startswith('SC')]
        expected=3 if code=='F' else (5 if len(atoms)==12 else 4)
        R.require([atoms[i]['name'] for i in inds]==[f'SC{k}' for k in range(1,expected+1)],'G6_aromatic_site_names')
        select.extend(inds); counts.append(len(inds))
    R.require((len(atoms)==11 and len(virtual)==0) or (len(atoms)==12 and len(virtual)==1), 'G6_mapping_virtual_domain')
    if virtual:
        v,ps=virtual[0]
        R.require(atoms[v]['resname']=='TRP' and atoms[v]['name']=='SC3' and atoms[v]['mass']==0 and len(ps)==4,'G6_TRP_virtual_identity')
        R.require(all(atoms[q]['resname']=='TRP' and atoms[q]['mass']==36 for q in ps),'G6_TRP_virtual_weights')
    return atoms,edges,virtual,select,counts

R.topology=topology
install(R)
FIELDS=R.FIELDS
BINS=R.BINS
frame=R.frame
distributions=R.distributions
summarize=R.summarize
whole=R.whole

def read_one(row,out):
    R.require(row.get('scope')=='E3' and row.get('condition')=='low_N32','E3_source_scope')
    parts=row['run_id'].split('_')
    R.require(parts[0] in ('M2','M3-A','M3-OFF') and parts[1] in ('WDF','WFD'),'E3_source_sequence_configuration')
    atoms,_,_,_,_=topology(row['itp']['text'],parts[1])
    R.require(len(atoms)==(11 if parts[0]=='M2' else 12),'E3_mapping_configuration_mismatch')
    for item in json.loads((HERE/'CANDIDATE.json').read_text())['files']:
        R.require(R.digest(HERE/item['path'])==item['sha256'],'reader_candidate_drift:'+item['path'])
    return R.read_one(row,Path(out))
