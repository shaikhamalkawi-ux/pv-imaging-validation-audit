"""Independent readback of archived predictions; no new fitting or data collection."""
from pathlib import Path
import csv, math, json, sys, itertools
import numpy as np
import pandas as pd
root=Path(sys.argv[1]); r244=Path(sys.argv[2]); out=Path(sys.argv[3]);out.mkdir(parents=True,exist_ok=True)
# Same roster and fixed endpoints; evaluate both absolute and squared loss directly.
d=pd.read_csv(root/'no_reply_matched_pair_audit/results/pair_diagnostics.csv')
summary=pd.read_csv(root/'no_reply_matched_pair_audit/results/summary.csv')
records=[]; checks=0; maxerr=0
for a in d.itertuples(index=False):
    y=np.array([a.y_i,a.y_j]); n=np.array([a.N_i,a.N_j]); rc=np.array([a.RC_i,a.RC_j]); order=lambda p: np.argsort(p,kind='stable')
    def loss(p,k):return np.mean(np.abs(y-p)**k)
    vals={}
    for arm,q in [('N',n),('RC',rc)]:
        # best of two permutations; independent of center/radius equations
        for k,metric in [(1,'MAE'),(2,'MSE')]:
            cn=min(loss(q,k),loss(q[::-1],k)); own=loss(q,k)
            # Assign fixed nonimage endpoints according to q's scores. Exact ties average permutations.
            ns=np.sort(n); p=np.empty(2); p[order(q)]=ns
            fixed=(loss(p,k)+loss(p[::-1],k))/2 if q[0]==q[1] else loss(p,k)
            creg=min(loss(n,k),loss(n[::-1],k)); reg=fixed-creg
            vals[f'ordered_{metric}_{arm}']=cn;vals[f'own_assigned_{metric}_{arm}']=own;vals[f'fixed_N_{metric}_regret_{arm}']=reg
    for k,v in vals.items():
        if hasattr(a,k):
            err=abs(v-getattr(a,k));assert err<1e-9,(k,err);checks+=1;maxerr=max(maxerr,err)
    records.append(dict(representation=a.representation,model=a.model,group=a.group,module_i=a.module_i,module_j=a.module_j,**vals))
rr=pd.DataFrame(records);gr=rr.groupby(['representation','model','group']).mean(numeric_only=True).drop(columns=['module_i','module_j']).reset_index();ag=gr.groupby(['representation','model']).mean(numeric_only=True).drop(columns='group').reset_index()
for row in ag.itertuples(index=False):
    old=summary.query('representation==@row.representation and model==@row.model').iloc[0]
    for k in ag.columns[2:]:
        if k in old:
            err=abs(getattr(row,k)-old[k]);assert err<1e-9;checks+=1;maxerr=max(maxerr,err)
ag.to_csv(out/'infinity_loss_readback.csv',index=False)
# R230 retained forecasts: select first source-index row per module, score top-K within fold.
p=pd.read_csv(r244/'inputs/R230_ablation_predictions.csv').query("task=='reference_raw_W'").copy();s=pd.read_csv(r244/'inputs/R230_ablation_summary.csv').query("task=='reference_raw_W'")
res=[]; supports={}; scores=[]
for (protocol,model),a in p.groupby(['protocol','model']):
    a=a.sort_values('source_csv_0_based_row').drop_duplicates('Mod_ID'); assert len(a)==238
    support=set(zip(a.Mod_ID,a.source_csv_0_based_row,a['fold'],a.true_deficit_W));
    if protocol in supports:assert support==supports[protocol]
    supports[protocol]=support
    total=slots=0
    for fold,b in a.groupby('fold'):
        y=b.true_deficit_W.to_numpy(); est=b.estimated_deficit_W.to_numpy(); k=math.ceil(len(b)*.2)
        # fractional ties at cutoff, independent scoring
        cutoff=np.sort(est)[-k]; above=est>cutoff; tie=est==cutoff; w=above.astype(float); w[tie]=(k-above.sum())/tie.sum();assert abs(w.sum()-k)<1e-12
        regret=np.sort(y)[-k:].sum()-np.dot(w,y);total+=regret;slots+=k
        scores.append(dict(protocol=protocol,model=model,fold=fold,modules=len(y),slots=k,regret_W_slot=regret/k))
    mae=np.mean(np.abs(a.true_deficit_W-a.estimated_deficit_W));regret=total/slots
    old=s.query('protocol==@protocol and model==@model').iloc[0]
    for k,v in [('MAE_first',mae),('regret_W_per_slot',regret),('slots',slots),('modules',len(a))]:
        err=abs(v-old[k]); assert err<1e-8,(protocol,model,k,v,old[k]);checks+=1;maxerr=max(maxerr,err)
    res.append(dict(protocol=protocol,model=model,modules=len(a),slots=slots,MAE_W=mae,regret_W_slot=regret))
pd.DataFrame(res).to_csv(out/'sandia_readback.csv',index=False);pd.DataFrame(scores).to_csv(out/'sandia_batch_readback.csv',index=False)
print(json.dumps(dict(status='PASS',checks=checks,max_discrepancy=maxerr,infinity_pair_rows=len(d),infinity_group_rows=len(gr),sandia_scored_module_model_rows=len(res)*238,sandia_batches=len(scores),sandia=res,center_crop=ag.query("representation=='center80_raw' and model=='ExtraTrees'").to_dict('records')[0]),indent=2))
