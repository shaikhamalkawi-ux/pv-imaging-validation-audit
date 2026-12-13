"""Reconstruct model input rows from exact DB and archived per-image features.
Verify original saved I4 outputs without replacing them or selecting new models.
"""
import argparse, sys, json, platform, hashlib
from pathlib import Path
import numpy as np, pandas as pd
p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--db',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--rep',required=True,choices=['full_raw','center80_raw','full_normalized']);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(a.run));import run_raw as raw;import run_stored as core
assert core.sha(a.db)==core.DB_SHA
for root in [a.run,a.run/'I2']:
 for line in (root/'SHA256SUMS.txt').read_text().splitlines():
  d,n=line.split(maxsplit=1);assert core.sha(root/n.strip().lstrip('*'))==d,n
m=pd.read_csv(a.run/'I2/RAW_TIFF_strict_124_manifest.csv');assert len(m)==124 and m.expected_sha256.nunique()==124
f=pd.read_csv(a.run/'results/image_features.csv',float_precision='round_trip');assert len(f)==372
q=pd.read_csv(a.run/'results/image_qc.csv');assert len(q)==124 and (q.status=='PASS').all();assert set(q.basename)==set(m.basename)
r=a.out/a.rep;r.mkdir(exist_ok=True)
d=raw.make_rows(a.db,a.run/'I2',m,f,a.rep,r);assert len(d)==31
ctx=core.CONTEXT;ref=[f'ref_{ch}_{k}' for ch in ['ELH','ELL'] for k in raw.KEYS];end=[f'{role}_{ch}_{k}' for role in ['end','delta'] for ch in ['ELH','ELL'] for k in raw.KEYS];core.ARMS={'N':ctx,'R':ctx+ref,'RC':ctx+ref+end}
if a.rep=='full_raw':
 for ch in ['ELH','ELL']:
  rc=[f'ref_{ch}_{k}' for k in raw.KEYS];ec=[f'{role}_{ch}_{k}' for role in ['end','delta'] for k in raw.KEYS];core.ARMS['R_'+ch]=ctx+rc;core.ARMS['RC_'+ch]=ctx+rc+ec
pr,met,ct,g=core.evaluate(d);pairs,ps,n=core.pair_audit(pr,pd.read_csv(a.run/'I2/results/candidate_pairs.csv'),d)
if a.rep=='full_raw':
 cs=[];gs=[]
 for (scheme,model),x in pr[pr.model!='Sanity'].groupby(['scheme','model']):
  gg=x.groupby(['aging_group_id','arm']).abs_error_pp.mean().unstack()
  for ch in ['ELH','ELL']:
   for first,second in [('RC_'+ch,'N'),('RC_'+ch,'R_'+ch),('R_'+ch,'N')]:
    dd=gg[first]-gg[second];om=[dd.drop(i).mean() for i in dd.index];cc=first+'-'+second
    cs.append(dict(scheme=scheme,model=model,contrast=cc,group_equal_delta_MAE_pp=dd.mean(),groups_improved=int((dd<0).sum()),groups=len(dd),omit_min_pp=min(om),omit_max_pp=max(om)))
    for i,v in dd.items():gs.append(dict(scheme=scheme,model=model,contrast=cc,aging_group_id=i,delta_MAE_pp=v))
 ct=pd.concat([ct,pd.DataFrame(cs)],ignore_index=True);g=pd.concat([g,pd.DataFrame(gs)],ignore_index=True)
arch=a.run/'results'/a.rep
# Compare using exact key columns. Saved decimals may change precision only; report every numeric difference.
comparison=[]
for name,df in [('admitted_rows',d),('predictions',pr),('metrics',met),('contrasts',ct),('group_contrasts',g),('pair_predictions',pairs),('pair_metrics',ps)]:
 old=pd.read_csv(arch/(name+'.csv'),float_precision='round_trip');assert list(old.columns)==list(df.columns),(name,old.columns,df.columns);assert len(old)==len(df),name
 aa=old.reset_index(drop=True);bb=df.reset_index(drop=True)
 # Archived evaluation loops are deterministic. Test identity fields and order explicitly.
 deltas=[];nc=0;non=0
 for k in aa.columns:
  x=aa[k];y=bb[k]
  if pd.api.types.is_numeric_dtype(x) and pd.api.types.is_numeric_dtype(y):
   xx=x.to_numpy(float);yy=y.to_numpy(float);assert np.array_equal(np.isnan(xx),np.isnan(yy)),(name,k,'nan')
   z=np.abs(xx-yy);mx=float(np.nanmax(z)) if np.isfinite(z).any() else 0.;tol=1e-9+1e-11*np.abs(xx);ok=bool(np.all((z<=tol)|np.isnan(z)));deltas.append((k,mx,ok));nc+=len(x)
  else:
   assert x.fillna('').astype(str).tolist()==y.fillna('').astype(str).tolist(),(name,k,'identity');non+=len(x)
 comparison.append(dict(file=name,rows=len(aa),numeric_coordinates=nc,text_coordinates=non,max_abs_diff=max((q[1] for q in deltas),default=0),pass_tolerance=all(q[2] for q in deltas),failed_fields=';'.join(q[0] for q in deltas if not q[2])))
 df.to_csv(r/(name+'.csv'),index=False,float_format='%.17g')
 # save per-field differences for reproducible review
 pd.DataFrame(deltas,columns=['field','max_abs_diff','pass_tolerance']).to_csv(r/(name+'_parity.csv'),index=False)
old=pd.read_csv(arch/'predictions.csv',float_precision='round_trip');delta=np.abs(old.predicted_loss_pp.to_numpy()-pr.predicted_loss_pp.to_numpy());results={'representation':a.rep,'fits':int((d.aging_group_id.nunique()+d.action_id.nunique())*len(core.ARMS)*4),'predictions':len(pr),'max_abs_prediction_delta':float(delta.max()),'predictions_within_1e_9':int((delta<=1e-9).sum()),'pair_identity_checks':n,'files_checked':comparison,'scope':'archived per-image features + exact source electrical values, not independently decoded images'}
(r/'QA.json').write_text(json.dumps(results,indent=2)+'\n');print(json.dumps(results,indent=2))
