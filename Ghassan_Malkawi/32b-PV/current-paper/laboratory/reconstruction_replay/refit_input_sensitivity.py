"""Retrospective reproducibility diagnostics, same frozen I4 algorithms and full-frame roster.
Usage: python refit_input_sensitivity.py --run <extracted original completed ZIP with I2 extracted> --db <verified SQLite> --out <new output folder>
Not a new physical experiment, fresh image replay or matched software replay.
"""
import argparse, sys, json, platform
from pathlib import Path
import numpy as np, pandas as pd
p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--db',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(a.run));import run_raw as raw;import run_stored as core
assert core.sha(a.db)==core.DB_SHA
for line in (a.run/'SHA256SUMS.txt').read_text().splitlines():
 d,n=line.split(maxsplit=1);assert core.sha(a.run/n.strip().lstrip('*'))==d,n
for line in (a.run/'I2/SHA256SUMS.txt').read_text().splitlines():
 d,n=line.split(maxsplit=1);assert core.sha(a.run/'I2'/n.strip().lstrip('*'))==d,n
m=pd.read_csv(a.run/'I2/RAW_TIFF_strict_124_manifest.csv');assert len(m)==124
rep='full_raw';out=a.run/'results'/rep
D=pd.read_csv(out/'admitted_rows.csv');A=pd.read_csv(out/'predictions.csv');assert len(D)==31
F=pd.read_csv(a.run/'results/image_features.csv',float_precision='round_trip');assert len(F)==372
ref=[f'ref_{c}_{k}' for c in ['ELH','ELL'] for k in raw.KEYS];end=[f'{r}_{c}_{k}' for r in ['end','delta'] for c in ['ELH','ELL'] for k in raw.KEYS];arms={'N':core.CONTEXT,'R':core.CONTEXT+ref,'RC':core.CONTEXT+ref+end}
recon=raw.make_rows(a.db,a.run/'I2',m,F,rep,a.out)
variants={'csv_default':D,'csv_round_trip':pd.read_csv(out/'admitted_rows.csv',float_precision='round_trip'),'db_plus_serialized_features':recon}
cols=list(dict.fromkeys(core.CONTEXT+ref+end+['loss_pp']));meta=['module_id','aging_group_id','action_id','action_name']
base=D.set_index('module_id');rows=[];diff=[];fits=0
for label,x in variants.items():
 x=x.sort_values('module_id');idx=x.set_index('module_id');assert idx.index.equals(base.index)
 assert idx[meta[1:]].equals(base[meta[1:]])
 for k in cols:
  diff.append(dict(variant=label,field=k,max_abs_diff=float(np.max(np.abs(idx[k]-base[k]))),changed_rows=int((idx[k]!=base[k]).sum())))
 for scheme,c in [('LOGO','aging_group_id'),('LOAO','action_id')]:
  for held in sorted(x[c].unique()):
   tr=x[x[c]!=held];te=x[x[c]==held];assert set(tr.aging_group_id).isdisjoint(te.aging_group_id)
   for model in ['Ridge_10','ExtraTrees']:
    for arm,features in arms.items():
     pv=core.fit_predict(tr,te,features,core.model_for(model));fits+=1
     saved=A[(A.scheme==scheme)&(A.held_key==held)&(A.model==model)&(A.arm==arm)].set_index('module_id').reindex(te.module_id)
     assert len(saved)==len(te) and not saved.predicted_loss_pp.isna().any()
     for (_,r),v,old in zip(te.iterrows(),pv,saved.predicted_loss_pp):rows.append(dict(variant=label,scheme=scheme,held_key=held,model=model,arm=arm,module_id=int(r.module_id),aging_group_id=int(r.aging_group_id),measured=r.loss_pp,archived=old,refit=v,delta=v-old))
 print(label,'fits',fits,flush=True)
P=pd.DataFrame(rows);G=P.assign(archived_ae=(P.archived-P.measured).abs(),refit_ae=(P.refit-P.measured).abs()).groupby(['variant','scheme','model','arm','aging_group_id'])[['archived_ae','refit_ae']].mean();S=G.groupby(level=[0,1,2,3]).mean().reset_index();S=S.merge(P.groupby(['variant','scheme','model','arm']).delta.agg(max_abs_delta=lambda x:x.abs().max(),within_1e10=lambda x:(x.abs()<=1e-10).sum(),n='size').reset_index(),on=['variant','scheme','model','arm']);C=[]
for (v,s,m),g in S.groupby(['variant','scheme','model']):
 q=g.set_index('arm')
 for b,c in [('N','RC'),('R','RC'),('N','R')]:
  d0=q.loc[c,'archived_ae']-q.loc[b,'archived_ae'];d1=q.loc[c,'refit_ae']-q.loc[b,'refit_ae'];C.append(dict(variant=v,scheme=s,model=m,contrast=c+'-'+b,archive_delta=d0,refit_delta=d1,direction_agrees=bool(np.sign(d0)==np.sign(d1))))
C=pd.DataFrame(C)
for name,df in [('refit_input_predictions',P),('refit_input_metrics',S),('input_precision_differences',pd.DataFrame(diff)),('contrast_direction',C)]:df.to_csv(a.out/(name+'.csv'),index=False,float_format='%.17g')
(a.out/'QA.json').write_text(json.dumps(dict(fits=fits,predictions=len(P),variants=len(variants),archived_environment=json.loads((a.run/'results/RUN_COMPLETE.json').read_text()),local_environment=dict(python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,sklearn=core.sklearn.__version__),max_abs_prediction_delta_by_variant_model={v+'|'+m:float(g.delta.abs().max()) for (v,m),g in P.groupby(['variant','model'])},contrast_directions_agree=int(C.direction_agrees.sum()),contrast_directions_total=len(C),scope='same archived roster/features and fixed algorithms; not identical original software environment or fresh raw-pixel replay'),indent=2)+'\n')
print(S.to_string(index=False));print((a.out/'QA.json').read_text())
