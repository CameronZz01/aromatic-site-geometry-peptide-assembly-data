#!/usr/bin/env python3
"""Fixed new contrasts, using formal HEPTA numerical helpers; no target file read."""
import argparse
import ast
import hashlib
import json
from prepare_local import D, WORK, pinned_module, require
from main_readout_draft import READ_BEFORE, READ_BEFORE_SHA

BASE=D/'second_paper_hepta3_tables_v2_20261004_final.py'
BASE_SHA='e5afa477c5c0d36ff24f74f3eaf3b63166c86d09242a9ac5455f01e48520322e'
FAMILIES=(
 ('G1_N_KFF','tetra6','SFKF','SKFF','tri','FKF','KFF','penta','SFKFS','SKFFS',False),
 ('G1_N_FFK','tetra6','SFKF','SFFK','tri','FKF','FFK','penta','SFKFS','SFFKS',False),
 ('G1_C_KFF','tetra6','FKFS','KFFS','tri','FKF','KFF','penta','SFKFS','SKFFS',False),
 ('G1_C_FFK','tetra6','FKFS','FFKS','tri','FKF','FFK','penta','SFKFS','SFFKS',False),
 ('G4_WKW_KWW','hepta4','SSWKWSS','SSKWWSS','penta','SWKWS','SKWWS','tri','WKW','KWW',False),
 ('G4_WKW_WWK','hepta4','SSWKWSS','SSWWKSS','penta','SWKWS','SWWKS','tri','WKW','WWK',False),
 ('G4_KWW_WWK','hepta4','SSKWWSS','SSWWKSS','penta','SKWWS','SWWKS','tri','KWW','WWK',True),
 ('G6_WFD_WDF','hepta6','SSWFDSS','SSWDFSS','penta','SWFDS','SWDFS','tri','WFD','WDF',False),
)

def base():
 require(hashlib.sha256(READ_BEFORE.read_bytes()).hexdigest()==READ_BEFORE_SHA,'judge_frozen_contract_drift')
 return pinned_module(BASE,BASE_SHA,'new_contrast_formal_HEPTA_numeric_helpers')

def family_rows():
 return [dict(zip(('id','cohort','focus','reference','main_old_layer','main_old_focus','main_old_reference','other_old_layer','other_old_focus','other_old_reference','exploratory'),r)) for r in FAMILIES]

def cell(runs,missing,holds,model,family,window,quantity,old_layers):
 """Only explicit validated inputs; caller must bind production receipts first.

 old_layers maps the literal tri/penta role to the original _layer objects for
 both windows. No primary-reference fallback. This is not a file reader or GO.
 """
 b=base(); f=next(r for r in family_rows() if r['id']==family)
 require(model in b.MODELS and window in b.WINDOWS and quantity in b.QUANT,'judge_cell_axis_ne')
 b.FOCAL=f['focus']
 # The formal label's sole sequence literal becomes the selected fixed focus;
 # range comparison, aggregation, missing/coverage and release holds unchanged.
 text=BASE.read_text(); node=next(n for n in ast.parse(text).body if isinstance(n,ast.FunctionDef) and n.name=='within_zh')
 label=ast.get_source_segment(text,node); require(label.count('"SSFKFSS "')==1,'judge_label_anchor_ne')
 exec(compile(label.replace('"SSFKFSS "','FOCAL + " "'),' <fixed_focus_label>','exec'),b.__dict__)
 per={name:b.batch_cell(runs,missing,holds,model,f['reference'],window,quantity,reps) for name,reps in b.BATCHES.items()}
 pooled=b.batch_cell(runs,missing,holds,model,f['reference'],window,quantity,b.BATCHES['A']+b.BATCHES['B'])
 rename=lambda d:{('C_new' if k=='C_hepta' else k):v for k,v in d.items()}
 out={'family':f,'model':model,'window':window,'quantity':quantity,'batch_A':rename(per['A']),'batch_B':rename(per['B']),
      'within_cross_batch':b.within_cross(per['A'],per['B']),'pooled_companion':rename(pooled),'old_references':{},'unpaired':True}
 cnew=pooled.get('C_hepta'); cb=[per[x].get('C_hepta') for x in b.BATCHES]
 out['batch_scale_new']=None if None in cb else abs(cb[0]-cb[1])
 for role in ('main_old_layer','other_old_layer'):
  layer=f[role]; prior=old_layers.get(layer)
  if not prior or set(prior)!=set(b.WINDOWS):
   out['old_references'][layer]={'role':role,'status':'NOT_READ','migration':'not evaluable','C_new_minus_C_old_unpaired':None,
                               'unavailable':(prior or {}).get('unavailable')}; continue
  direction=b._direction(prior); old=prior[window]
  record={'role':role,'direction_two_batches_two_windows':direction,'old':old,'release_hold':old.get('release_hold',[]),
          'C_new_minus_C_old_unpaired':None if cnew is None else cnew-old['pooled'],'batch_scale_old':old['scale']}
  if direction is None:
   record.update(status='OLD_LAYER_NO_DIRECTION',migration='old layer has no direction')
  else:
   a,z=b.against(per['A'],direction,''),b.against(per['B'],direction,'')
   record.update(status='DIRECTION_AVAILABLE',batch_A=a,batch_B=z,migration=b.cross(a,z))
  if cnew is None: mag,rule=None,'not_computed'
  else:
   # Fixed new contract permits descriptive |Cnew|-|Cold| for nonzero same-sign
   # pooled values even when old ranges overlap. Numeric helper unchanged; its
   # comparison-availability switch is true because this old layer is present.
   mag,rule=b.magnitude(cnew,old['pooled'],True)
  record.update(abs_C_new_minus_abs_C_old=mag,magnitude_rule=rule)
  out['old_references'][layer]=record
 return out

def build():
 b=base(); families=family_rows()
 return {'schema':'second-paper-tetra-extra-hepta-fixed-judge-draft-v0.1',
         'status':'FIXED_RULES_CODE_CLOSED_LOCAL_NO_NEW_TARGET_VALUES_READ_NOT_ADOPTED',
         'contract_sha256':READ_BEFORE_SHA,'formal_numeric_helper_source_sha256':BASE_SHA,
         'formal_helpers_unchanged':['sep','mean','_layer','_direction','value','collect','batch_cell','within_cross','against','cross','magnitude'],
         'sequence_label_only_override':'within_zh sole SSFKFSS literal -> fixed FOCAL',
         'families':families,'models':list(b.MODELS),'windows':b.WINDOWS,'quantities':b.QUANT,
         'n_new_cells':len(families)*len(b.MODELS)*len(b.WINDOWS)*len(b.QUANT),
         'primary_reference_never_replaced_when_missing':True,'no_new_direction_preassigned':True,
         'side_companions':[{'contrast':'C4N-C4C','N_family':'G1_N_'+s,'C_family':'G1_C_'+s,'pooled_unpaired_only':True,'not_isolated_terminal_causal_effect':True} for s in ('KFF','FFK')],
         'science_values_read':False,'production_authorized':False,'reader_frozen':False,
         'local_closure_entries':['main_io_draft.py','old_reference_draft.py','main_tables_draft.py','main_reader_entry_draft.py'],
         'pending':['actual 600ns input identities and original trajectory dry',
                    'external exact named reader/table GO and runtime candidate adoption']}

def main():
 argparse.ArgumentParser(description=__doc__).parse_args()
 print(json.dumps(build(),ensure_ascii=False,sort_keys=True,indent=1))

if __name__=='__main__': main()
