#!/usr/bin/env python3
"""G6 N32 native projection with unchanged G4 partner-set mathematical kernel.

WDF/WFD mapping weights and CG templates come from the accepted free-CG96/E2
closure. AA-F terminal residue/oxygen names are interpreted by exact position;
the native files, coordinates, atom order, charge and masses remain unchanged.
"""
from pathlib import Path
import hashlib,importlib.util,json,sys
import numpy as np
HERE=Path(__file__).resolve().parent
G4=HERE/'source_tree/G4_AA_BRIDGE_PREPARATION_20261019'
sys.path.insert(0,str(G4));sys.path.insert(0,str(HERE));sys.path.insert(0,str(HERE/'kernels'))
import aa_bridge_read as original
import g6_mono_projection as mono
import mono_physical_pbc_v0_1 as PBC

GEOMETRY_FIELDS=original.GEOMETRY_FIELDS
SITE_FIELDS=original.SITE_FIELDS
CHEMICAL_FIELDS=original.CHEMICAL_FIELDS
build=original.build
require=original.require

def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()

def normalized(atoms,sequence):
    output=[];base={'W':'TRP','D':'ASP','F':'PHE'}
    for a in atoms:
        r=a['resid'];want=base[sequence[r-1]]
        allowed={want}
        if r==1:allowed.add('N'+want)
        if r==3:allowed.add('C'+want)
        require(a['resname'] in allowed,'G6_native_terminal_residue_identity')
        name=a['name']
        # CHARMM OT1/OT2 are used by the captured mapping contract. Amber
        # O/OXT (or OC1/OC2) are the same declared C-terminal oxygen roles.
        if r==3:name={'O':'OT1','OXT':'OT2','OC1':'OT1','OC2':'OT2'}.get(name,name)
        output.append({**a,'resname':want,'name':name})
    require(len({(a['resid'],a['name']) for a in output})==len(output),'G6_unique_alias_identity')
    return output

class FrameReader:
    def __init__(self,gro,peptide_itp,sequence,configuration,n_peptides,models=('M2','M3')):
        require(sequence in ('WDF','WFD') and configuration in ('AA-C','AA-F'),'G6_bridge_scope')
        require(n_peptides==32,'G6_N32')
        self.sequence,self.configuration,self.n=sequence,configuration,n_peptides
        self.models=tuple(models);self.gro,self.itp=Path(gro),Path(peptide_itp)
        self.atoms,self.initial_box=PBC.read_gro(self.gro.read_bytes())
        expected,self.edges=PBC.peptide_graph(self.itp.read_bytes())
        self.na=len(expected);self.total_atoms=len(self.atoms);self.peptide_atoms=self.na*self.n
        require(self.total_atoms>=self.peptide_atoms,'G6_peptide_count')
        raw_expected=[(a['resid'],a['resname'],a['name']) for a in expected]
        self.native=[]
        for mi in range(self.n):
            block=self.atoms[mi*self.na:(mi+1)*self.na];offset=block[0]['resid']-1
            native=[dict(id=i+1,resid=a['resid']-offset,resname=a['resname'],name=a['name']) for i,a in enumerate(block)]
            require([(a['resid'],a['resname'],a['name']) for a in native]==raw_expected,'G6_native_block_identity')
            self.native.append(native)
        self.chemical_atoms=normalized(self.native[0],sequence)
        self.frozen=original.dependencies()[2]
        self.contexts={}
        for model in self.models:
            atoms,matrix,sources=mono.projection_matrix(self.chemical_atoms,sequence,model)
            counts=[];select=[]
            for residue in sorted({a['resid'] for a in atoms if a['resname'] in ('TRP','PHE')}):
                ids=[i for i,a in enumerate(atoms) if a['resid']==residue and a['name'].startswith('SC')]
                counts.append(len(ids));select.extend(ids)
            require(len(counts)==2,'G6_two_aromatic_sites')
            self.contexts[model]=dict(atoms=atoms,matrix=matrix,counts=counts,select=select)
        self.source_pins={**original.dependencies()[-1],str(self.gro):sha(self.gro),str(self.itp):sha(self.itp),
            **{str(HERE/n):sha(HERE/n) for n in ('g6_bridge_adapter.py','g6_mono_projection.py','MAPPING_RULES.json','CG_TEMPLATES.json')}}

    def mapped_frame(self,coordinates_nm,box_nm):
        xyz=np.asarray(coordinates_nm,dtype=float);box=np.asarray(box_nm,dtype=float)
        require(xyz.shape in ((self.total_atoms,3),(self.peptide_atoms,3)) and np.isfinite(xyz).all(),'G6_frame_layout')
        PBC.cubic_length(box.tolist());whole=[];residual=0.
        for mi in range(self.n):
            block,error=PBC.whole_molecule(xyz[mi*self.na:(mi+1)*self.na].tolist(),self.edges,box.tolist())
            whole.append(block);residual=max(residual,error)
        whole=np.asarray(whole)
        projected={m:np.einsum('ba,nac->nbc',c['matrix'],whole) for m,c in self.contexts.items()}
        return whole,projected,residual

    def frame(self,coordinates_nm,box_nm,cutoffs=(.60,)):
        whole,projected,residual=self.mapped_frame(coordinates_nm,box_nm)
        chemicals=[mono.chemical(self.chemical_atoms,molecule) for molecule in whole]
        result=dict(chemical=np.asarray([[x['r_cc'],x['theta_pp']] for x in chemicals]),mappings={},whole_max_residual_nm=residual)
        for model,ctx in self.contexts.items():
            beads=projected[model];geometry=[]
            for molecule in beads:
                obs=self.frozen.local_observables({'beads':[{**a,'evaluated_position_nm':p.tolist()} for a,p in zip(ctx['atoms'],molecule)]})
                geometry.append([obs[k] for k in ('d','phi_a','phi_b','theta_BBB')])
            geometry=np.asarray(geometry);sites=beads[:,ctx['select']].reshape(-1,3)
            d=self.frozen.site_center_distances(sites,box_nm,self.n,ctx['counts'])
            require(np.max(np.abs(geometry[:,0]-d))<1e-10,'G6_local_site_d_agreement')
            contacts={f'{cutoff:.2f}':original.site_values(sites,box_nm,self.n,ctx['counts'],cutoff) for cutoff in cutoffs}
            result['mappings'][model]=dict(geometry=geometry,contacts=contacts)
        return result
