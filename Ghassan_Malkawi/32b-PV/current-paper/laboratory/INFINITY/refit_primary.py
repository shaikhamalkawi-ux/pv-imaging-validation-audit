"""Refit locked primary full-frame raw N/R/RC predictions from saved feature table.
Environment sensitivity, not a second image acquisition or independent dataset.
"""
from pathlib import Path
import numpy as np, pandas as pd, json
import run_stored as core
import run_raw as raw
P=Path(__file__).resolve().parent
D=pd.read_csv(P/'results/full_raw/admitted_rows.csv');A=pd.read_csv(P/'results/full_raw/predictions.csv');OUT=P/'audit';OUT.mkdir(exist_ok=True)
ref=[f'ref_{c}_{k}' for c in ['ELH','ELL'] for k in raw.KEYS];end=[f'{r}_{c}_{k}' for r in ['end','delta'] for c in ['ELH','ELL'] for k in raw.KEYS];arms={'N':core.CONTEXT,'R':core.CONTEXT+ref,'RC':core.CONTEXT+ref+end}
rows=[];summ=[];fits=0
for scheme,col in [('LOGO','aging_group_id'),('LOAO','action_id')]:
 for held in sorted(D[col].unique()):
  tr=D[D[col]!=held];te=D[D[col]==held]
  for model in ['Ridge_10','ExtraTrees']:
   for arm,num in arms.items():
    pv=core.fit_predict(tr,te,num,core.model_for(model));fits+=1
    saved=A[(A.scheme==scheme)&(A.held_key==held)&(A.model==model)&(A.arm==arm)].set_index('module_id').reindex(te.module_id)
    for (_,r),v,old in zip(te.iterrows(),pv,saved.predicted_loss_pp):rows.append(dict(scheme=scheme,held_key=held,model=model,arm=arm,module_id=r.module_id,aging_group_id=r.aging_group_id,measured=r.loss_pp,archived=old,refit=v,delta=v-old))
p=pd.DataFrame(rows)
for (s,m,a),x in p.groupby(['scheme','model','arm']):
 ae=x.assign(e1=(x.archived-x.measured).abs(),e2=(x.refit-x.measured).abs()).groupby('aging_group_id')[['e1','e2']].mean().mean();summ.append(dict(scheme=s,model=m,arm=a,archived_mae=ae.e1,local_mae=ae.e2,max_abs_prediction_delta=x.delta.abs().max(),count=len(x)))
p.to_csv(OUT/'refit_predictions.csv',index=False,float_format='%.15g');pd.DataFrame(summ).to_csv(OUT/'refit_summary.csv',index=False,float_format='%.15g');(OUT/'refit_environment.json').write_text(json.dumps({'fits':fits,'predictions':len(p),'original_sklearn':'1.6.1','refit_sklearn':core.sklearn.__version__,'refit_numpy':np.__version__,'all_prediction_deltas_le_1e_10':bool((p.delta.abs()<=1e-10).all())},indent=2)+'\n');print(pd.DataFrame(summ).to_string(index=False));print('fits',fits,'predictions',len(p),'maxdelta',p.delta.abs().max())
