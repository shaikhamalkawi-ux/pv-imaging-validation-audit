"""B1: descriptive same-roster same-pipeline comparison. No fit tuning."""
import os
os.environ.update(OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
import sys, json, hashlib, argparse, platform
from pathlib import Path
import numpy as np, pandas as pd, sklearn

def run(root,out):
    sys.path.insert(0,str(root/'inputs'))
    import run_stored as core
    out.mkdir(parents=True,exist_ok=True)
    inp=root/'inputs'; p=pd.read_csv(inp/'provider.csv').sort_values('module_id').reset_index(drop=True)
    assert len(p)==27 and p.module_id.is_unique and p.aging_group_id.nunique()==10 and p.action_id.nunique()==8
    assert p.all_four_stored_descriptors_valid.eq(1).all()
    assert np.allclose(p.loss_pp,100*(1-p.endpoint_pmpp/p.ref_pmpp),rtol=0,atol=1e-10)
    keys=['mean','sd','p10','p25','p50','p75','p90','horizontal_ad','vertical_ad','mean_block_sd','sd_block_means']
    datasets={'provider_ELH':(p,core.RFEAT,core.EFEAT+core.DFEAT,1,2)}
    cross=[]; baseline_fields=['module_id','module_name','aging_group_id','action_id','action_name','reference_measurement_id','endpoint_measurement_id','reference_iv_id','endpoint_iv_id','ref_pmpp','endpoint_pmpp','loss_pp']+core.CONTEXT
    baseline_fields=list(dict.fromkeys(baseline_fields))
    for rep in ['full_raw','full_normalized','center80_raw']:
        d=pd.read_csv(inp/(rep+'.csv')); assert len(d)==31 and d.module_id.is_unique
        assert set(p.module_id)<=set(d.module_id)
        d=d.set_index('module_id').loc[p.module_id].reset_index()
        for c in baseline_fields:
            if pd.api.types.is_numeric_dtype(p[c]): err=float(np.max(np.abs(d[c].astype(float)-p[c].astype(float))));ok=np.allclose(d[c],p[c],rtol=1e-13,atol=1e-12)
            else: err=0;ok=d[c].equals(p[c])
            assert ok,(rep,c,err)
            cross.append(dict(representation=rep,column=c,n=27,max_abs_difference=err,pass_=ok))
        for tag,chs in [('ELH',['ELH']),('dual',['ELH','ELL'])]:
            rr=[f'ref_{ch}_{k}' for ch in chs for k in keys];ee=[f'{role}_{ch}_{k}' for role in ['end','delta'] for ch in chs for k in keys]
            assert np.isfinite(d[rr+ee]).all().all()
            datasets[rep+'_'+tag]=(d,rr,ee,len(chs),2*len(chs))
    pd.DataFrame(cross).to_csv(out/'common_context_parity.csv',index=False)
    roster=pd.read_csv(inp/'candidate_pairs.csv');r=roster[roster.module_i.isin(p.module_id)&roster.module_j.isin(p.module_id)].copy();assert len(r)==24
    r.to_csv(out/'common_pairs.csv',index=False)
    # same module order and folds for each feature representation
    pred=[];fits=0; fold_rows=[]
    models=['Ridge_10','ExtraTrees','Ridge_1','Ridge_100']
    for scheme,col in [('LOGO','aging_group_id'),('LOAO','action_id')]:
        for held in sorted(p[col].unique()):
            tr=p[p[col]!=held];te=p[p[col]==held]
            assert set(tr.aging_group_id).isdisjoint(te.aging_group_id)
            fold_rows.extend(dict(scheme=scheme,held_key=int(held),module_id=int(x.module_id),role='test' if getattr(x,col)==held else 'train') for x in p.itertuples())
            for model in models:
                n=core.fit_predict(tr,te,core.CONTEXT,core.model_for(model));fits+=1
                for rep,(d,ref,end,r_count,rc_count) in datasets.items():
                    trd=d[d[col]!=held];ted=d[d[col]==held];assert list(ted.module_id)==list(te.module_id)
                    preds={'N':n,'R':core.fit_predict(trd,ted,core.CONTEXT+ref,core.model_for(model)),'RC':core.fit_predict(trd,ted,core.CONTEXT+ref+end,core.model_for(model))};fits+=2
                    for arm,arr in preds.items():
                        for z,v in zip(te.itertuples(),arr):pred.append(dict(representation=rep,scheme=scheme,held_key=int(held),model=model,arm=arm,module_id=int(z.module_id),aging_group_id=int(z.aging_group_id),action_id=int(z.action_id),measured_loss_pp=z.loss_pp,predicted_loss_pp=v,image_count={'N':0,'R':r_count,'RC':rc_count}[arm]))
            for rep in datasets:
                for z in te.itertuples():pred.append(dict(representation=rep,scheme=scheme,held_key=int(held),model='Sanity',arm='Persistence',module_id=int(z.module_id),aging_group_id=int(z.aging_group_id),action_id=int(z.action_id),measured_loss_pp=z.loss_pp,predicted_loss_pp=0.,image_count=0))
        print('complete',scheme,'fits',fits,flush=True)
    pd.DataFrame(fold_rows).to_csv(out/'fold_membership.csv',index=False)
    z=pd.DataFrame(pred);z['abs_error_pp']=(z.predicted_loss_pp-z.measured_loss_pp).abs();z['squared_error_pp2']=(z.predicted_loss_pp-z.measured_loss_pp)**2
    assert not z.duplicated(['representation','scheme','model','arm','module_id']).any() and np.isfinite(z.predicted_loss_pp).all()
    n=z[(z.model!='Sanity')&(z.arm=='N')]; assert n.groupby(['scheme','model','module_id']).predicted_loss_pp.nunique().max()==1
    metrics=[];deltas=[];pairs=[];pairmetrics=[];pairchecks=0;grows=[]
    for (rep,scheme,model,arm),a in z.groupby(['representation','scheme','model','arm']):
        assert len(a)==27; g=a.groupby('aging_group_id')[['abs_error_pp','squared_error_pp2']].mean();assert len(g)==10
        metrics.append(dict(representation=rep,scheme=scheme,model=model,arm=arm,units=len(a),groups=len(g),image_count=int(a.image_count.iloc[0]),group_equal_MAE_pp=g.abs_error_pp.mean(),group_equal_MSE_pp2=g.squared_error_pp2.mean(),unit_equal_MAE_pp=a.abs_error_pp.mean()))
    for (rep,scheme,model),a in z[z.model!='Sanity'].groupby(['representation','scheme','model']):
        g=a.groupby(['aging_group_id','arm']).abs_error_pp.mean().unstack()
        for aa,bb in [('RC','N'),('RC','R'),('R','N')]:
            dd=g[aa]-g[bb];om=[dd.drop(i).mean() for i in dd.index]
            deltas.append(dict(representation=rep,scheme=scheme,model=model,contrast=aa+'-'+bb,delta_MAE_pp=dd.mean(),improved_groups=int((dd<0).sum()),groups=len(dd),omit_min_pp=min(om),omit_max_pp=max(om)))
            for k,v in dd.items():grows.append(dict(representation=rep,scheme=scheme,model=model,contrast=aa+'-'+bb,aging_group_id=k,delta_MAE_pp=v))
    for rep in datasets:
        pa,ps,k=core.pair_audit(z[z.representation==rep],r,p);pa.insert(0,'representation',rep);ps.insert(0,'representation',rep);pairs.append(pa);pairmetrics.append(ps);pairchecks+=k
    metrics=pd.DataFrame(metrics); deltas=pd.DataFrame(deltas)
    # compare provider with all raw representations on R/RC separately, explicit image budget difference
    comparisons=[]
    for (scheme,model,arm),a in metrics[(metrics.model!='Sanity')&(metrics.arm!='N')].groupby(['scheme','model','arm']):
        base=a[a.representation=='provider_ELH'].iloc[0]; b=z[(z.scheme==scheme)&(z.model==model)&(z.arm==arm)&(z.representation=='provider_ELH')].groupby('aging_group_id').abs_error_pp.mean()
        for q in a[a.representation!='provider_ELH'].itertuples():
            g=z[(z.scheme==scheme)&(z.model==model)&(z.arm==arm)&(z.representation==q.representation)].groupby('aging_group_id').abs_error_pp.mean();dd=g-b;om=[dd.drop(i).mean() for i in dd.index]
            comparisons.append(dict(scheme=scheme,model=model,arm=arm,representation=q.representation,provider_images=base.image_count,raw_images=q.image_count,matched_image_count=bool(base.image_count==q.image_count),provider_MAE_pp=base.group_equal_MAE_pp,raw_MAE_pp=q.group_equal_MAE_pp,raw_minus_provider_MAE_pp=dd.mean(),improved_groups=int((dd<0).sum()),groups=len(dd),omit_min_pp=min(om),omit_max_pp=max(om)))
    for name,df in [('predictions',z),('metrics',metrics),('contrasts',deltas),('group_contrasts',pd.DataFrame(grows)),('pair_predictions',pd.concat(pairs,ignore_index=True)),('pair_metrics',pd.concat(pairmetrics,ignore_index=True)),('representation_comparison',pd.DataFrame(comparisons))]:core.save(df,out/(name+'.csv'))
    qa=dict(status='PASS_COMPUTATION',units=len(p),groups=p.aging_group_id.nunique(),actions=p.action_id.nunique(),representations=len(datasets),fits=fits,predictions=len(z),pairs=len(r),pair_identity_checks=pairchecks,context_checks=len(cross),numpy=np.__version__,pandas=pd.__version__,sklearn=sklearn.__version__,python=platform.python_version(),scope='retrospective common-support comparison, not full raw-pixel replay or commercial-module validation')
    (out/'QA.json').write_text(json.dumps(qa,indent=2)+'\n'); print(json.dumps(qa,indent=2))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--out',type=Path);a=a.parse_args();root=Path(__file__).resolve().parent;run(root,a.out or root/'results')
