"""Independent membership checks, source-to-feature replay, archived output comparisons.
Use after extracting original controlled archives and executing the recovered scripts.
No new field data, no model selection changes, no claim of authenticated physical phase.
"""
from pathlib import Path
from collections import Counter
import hashlib, importlib.util, json, zipfile, io, shutil
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent
sha=lambda b:hashlib.sha256(b).hexdigest()
def digest(p):return sha(Path(p).read_bytes())
def raw_features():
 spec=importlib.util.spec_from_file_location('r185',P/'R185/r185_external_source_gate.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
 raw=P/'raw'; d=m.get_data(raw/'data.csv'); h=pd.read_csv(raw/'SOURCE_FILE_CHECKSUMS.csv');lookup={r.source_filename:(int(r.source_bytes),r.source_sha256) for r in h.itertuples(index=False)}
 X=[]
 for i in range(719):
  n=f'{i:03d}.png'; b=(raw/'data'/n).read_bytes(); assert (len(b),sha(b))==lookup[n];X.append(m.feature_44(b))
 X=np.stack(X);old=np.load(P/'R186/inputs/R185_PRIVATE_EL_features_719x44.npy.bin'); assert np.array_equal(X,old);np.save(P/'fresh_R185_features.npy',X);assert digest(P/'fresh_R185_features.npy')==digest(P/'R186/inputs/R185_PRIVATE_EL_features_719x44.npy.bin')
 return {'images':len(X),'coordinates':int(X.size),'maximum_absolute_difference':0.0,'feature_sha256':digest(P/'fresh_R185_features.npy')}
def membership():
 d=pd.read_csv(P/'R186/inputs/data.csv');u=(d.module_type.astype(str)+'|'+d.module_instance.astype(str)).to_numpy(); p=d.pressure.to_numpy();e=d.excitation_class.to_numpy();typ=d.module_type.to_numpy();allids=set(range(len(d)));out={}
 for version,level,file in [('R185',False,'fresh_R185/R185_PRIVATE_targeted_test_and_placebo_rosters.json'),('R186',True,'R186/outputs/R186_PRIVATE_pressure_heldout_rosters.json')]:
  rs=json.loads((P/file).read_text());seen=set();n_test=0;nc=0
  assert len(rs)==100
  for r in rs:
   g=r['unit' if level else 'target_unit']; assert (g,r['rep']) not in seen;seen.add((g,r['rep']));t=set(r['test' if level else 'test_index']);f=set(r['full' if level else 'full_train_index']);purge=set(r['purge' if level else 'purge_train_index']);placebos=r['placebos' if level else 'placebo_train_index'];U=set(np.flatnonzero(u==g));removed=U-t
   assert t<=U and f==allids-t and purge==allids-U;assert len(t)==len(r['test' if level else 'test_index']);assert len(f)==len(r['full' if level else 'full_train_index']);assert len(purge)==len(r['purge' if level else 'purge_train_index']);assert len(placebos)==10
   if level:assert not(set(p[list(t)])&set(p[list(removed)]));assert set(p[list(t)])==set(r['test_pressures']) and len(set(p[list(t)]))==r['n_test_levels'];assert r['status']=='PASS'
   strata=lambda xs:Counter((typ[i],e[i],float(p[i])) for i in xs)
   for q in placebos:
    qset=set(q);assert len(qset)==len(q)==len(purge);assert qset<=f and not(qset&t);assert removed<=qset;deleted=f-qset;assert deleted.isdisjoint(U);assert strata(deleted)==strata(removed);nc+=1
   n_test+=len(t)
  out[version]={'scenarios':len(rs),'matched_controls':nc,'test_row_occurrences':n_test,'physical_target_modules':len({g for g,_ in seen}),'all_checks_pass':True}
 assert digest(P/'fresh_R185/R185_PRIVATE_targeted_test_and_placebo_rosters.json')==digest(P/'R186/inputs/R185_PRIVATE_targeted_test_and_placebo_rosters.json')
 for f in ['R189/inputs/ELPV','R190/inputs/ELPV','R191/r190_replay/inputs/ELPV']:
  assert digest(P/'R186/outputs/R186_PRIVATE_pressure_heldout_rosters.json')==digest(P/f/'R186_PRIVATE_pressure_heldout_rosters.json')
  assert digest(P/'R186/inputs/data.csv')==digest(P/f/'data.csv')
  assert digest(P/'R186/inputs/R185_PRIVATE_EL_features_719x44.npy.bin')==digest(P/f/'R185_PRIVATE_EL_features_719x44.npy.bin')
 return out
def nested():
 q=P/'R191';d=pd.read_csv(q/'r190_replay/R190_PRIVATE_PhasePairLedger.csv');X=np.load(q/'r190_replay/inputs/ELPV/R185_PRIVATE_EL_features_719x44.npy.bin').astype(float);DX=X[d.second.values]-X[d['first'].values];v=d.p.values;y=d.delta.values;mod=d.module.values;ref=pd.read_csv(q/'R191_NESTED_FEATURE_SELECTION.csv').set_index('heldout_module');res=[];count=0
 for held in range(10):
  scores=[]
  for j in range(44):
   z=np.c_[v,v*v,v**3,DX[:,j],DX[:,j]*v];es=[]
   for inner in range(10):
    if inner==held:continue
    tr=(mod!=held)&(mod!=inner);te=mod==inner;mu=z[tr].mean(0);std=z[tr].std(0);std[std==0]=1;A=(z[tr]-mu)/std;B=(z[te]-mu)/std;ym=y[tr].mean();w=np.linalg.solve(A.T@A+10*np.eye(A.shape[1]),A.T@(y[tr]-ym));es.append(np.abs(ym+B@w-y[te]).mean());count+=1
   scores.append(np.mean(es))
  best=int(np.argmin(scores));assert best==ref.loc[held,'chosen_feature_index'];res.append({'heldout_module':held,'chosen_feature_index':best,'independent_inner_MAE':float(scores[best]),'reference_inner_MAE':float(ref.loc[held,'inner_unit_MAE']),'difference':abs(float(scores[best]-ref.loc[held,'inner_unit_MAE']))})
 assert max(x['difference'] for x in res)<2e-9
 return {'status':'PASS','fits':count,'all_ten_train_only_choices_match':True,'max_abs_inner_MAE_difference_pp':max(x['difference'] for x in res),'selection_checks':res}
def compare_r185():
 keys=['target_unit','rep','model'];a=pd.read_csv(P/'R186/inputs/R185_PRIVATE_matched_roster_model_errors.csv').sort_values(keys).reset_index(drop=True);b=pd.read_csv(P/'fresh_R185/R185_PRIVATE_matched_roster_model_errors.csv').sort_values(keys).reset_index(drop=True);assert a[keys+['n_test']].equals(b[keys+['n_test']]); cols=['full_MAE_pp','purge_MAE_pp','placebo_MAE_pp','purge_minus_placebo_pp'];r={}
 for n in a.model.unique():
  sel=a.model==n;r[n]={'rows':int(sel.sum()),'maximum_abs_difference_pp':float(np.max(abs(a.loc[sel,cols].values-b.loc[sel,cols].values))),'archived_mean_contrast_pp':float(a.loc[sel,'purge_minus_placebo_pp'].mean()),'replay_mean_contrast_pp':float(b.loc[sel,'purge_minus_placebo_pp'].mean())}
 return {'status':'NUMERIC_DIFFERENCE_RETAINED_NOT_BYTE_PARITY','comparisons':r}
if __name__=='__main__':
 import sys
 result={'membership':membership(),'nested_selection':nested(),'r185_numeric_comparison':compare_r185()}
 if '--raw' in sys.argv:result['raw_feature_parity']=raw_features()
 (P/'independent_recovery_QA.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
