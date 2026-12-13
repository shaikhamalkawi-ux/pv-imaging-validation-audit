"""Read-only verification of completed INFINITY raw Colab archive. No model selection.
Full image feature replay was performed in Colab; local checks rebuild electrical join
and verify aggregate results and optionally refit on stored image features.
"""
import json,hashlib,zipfile,sys
from pathlib import Path
import numpy as np,pandas as pd
import run_raw as raw
import run_stored as core
P=Path(__file__).resolve().parent; DB=Path(sys.argv[1]).resolve()
OUT=P/'audit'; OUT.mkdir(exist_ok=True)
assert core.sha(DB)==core.DB_SHA
m=pd.read_csv(P/'i2/RAW_TIFF_strict_124_manifest.csv');q=pd.read_csv(P/'results/image_qc.csv');f=pd.read_csv(P/'results/image_features.csv')
keys=['module_id','role','basename','expected_sha256']; jj=m.rename(columns={'type':'channel','aging_group_id':'group'}).merge(q,on=keys+['channel','group'],validate='one_to_one')
assert len(m)==len(q)==len(jj)==124 and (q.status=='PASS').all() and (q.expected_sha256==q.actual_sha256).all() and q.pixel_sha256.nunique()==124
assert q[['height','width','dtype','bits']].drop_duplicates().shape[0]==1
assert len(f)==372 and f.groupby(['basename','representation']).size().eq(1).all() and set(f.basename)==set(q.basename)
assert len(pd.read_csv(P/'results/cross_group_image_review.csv'))==0
assert np.isfinite(f[raw.KEYS].to_numpy()).all()
roster=pd.read_csv(P/'i2/results/candidate_pairs.csv'); results=[]; models=[]
for rep in raw.REPS:
    p=P/'results'/rep; o=OUT/rep;o.mkdir(exist_ok=True)
    # Recreate dataset from original SQLite and feature ledger, not provided admitted_rows.
    d=raw.make_rows(DB,P/'i2',m,f,rep,o)
    expected=pd.read_csv(p/'admitted_rows.csv')
    pd.testing.assert_frame_equal(d.reset_index(drop=True),expected.reset_index(drop=True),check_dtype=False,check_exact=False,rtol=1e-12,atol=1e-12)
    pred=pd.read_csv(p/'predictions.csv'); assert len(d)==31 and d.aging_group_id.nunique()==12 and d.action_id.nunique()==8
    target=d.set_index('module_id').loss_pp
    assert np.allclose(pred.measured_loss_pp,pred.module_id.map(target),rtol=1e-12,atol=1e-12)
    assert pred.groupby(['scheme','model','arm']).module_id.nunique().eq(31).all()
    assert not pred.duplicated(['scheme','model','arm','module_id']).any()
    for (scheme,held),g in pred.groupby(['scheme','held_key']):
        col='aging_group_id' if scheme=='LOGO' else 'action_id'
        te=d[d[col]==held];tr=d[d[col]!=held]
        assert set(g.module_id)==set(te.module_id) and set(tr.aging_group_id).isdisjoint(te.aging_group_id)
    e=pred.predicted_loss_pp-pred.measured_loss_pp
    assert np.allclose(e.abs(),pred.abs_error_pp,atol=1e-11) and np.allclose(e**2,pred.squared_error_pp2,atol=1e-10)
    met=[]
    for (scheme,model,arm),x in pred.groupby(['scheme','model','arm'],sort=True):
        z=x.assign(ae=(x.predicted_loss_pp-x.measured_loss_pp).abs(),se=(x.predicted_loss_pp-x.measured_loss_pp)**2);g=z.groupby('aging_group_id')[['ae','se']].mean()
        met.append(dict(scheme=scheme,model=model,arm=arm,units=len(z),groups=len(g),group_equal_MAE_pp=g.ae.mean(),unit_equal_MAE_pp=z.ae.mean(),group_equal_MSE_pp2=g.se.mean()))
    pd.testing.assert_frame_equal(pd.DataFrame(met),pd.read_csv(p/'metrics.csv'),check_dtype=False,check_exact=False,atol=1e-10,rtol=1e-12)
    cm=pd.read_csv(p/'contrasts.csv');gcm=pd.read_csv(p/'group_contrasts.csv')
    for row in cm.itertuples():
        a,b=row.contrast.split('-');t=pred[(pred.scheme==row.scheme)&(pred.model==row.model)].groupby(['aging_group_id','arm']).abs_error_pp.mean().unstack();delta=t[a]-t[b];omit=[delta.drop(i).mean() for i in delta.index]
        gg=gcm[(gcm.scheme==row.scheme)&(gcm.model==row.model)&(gcm.contrast==row.contrast)].set_index('aging_group_id').delta_MAE_pp.reindex(delta.index)
        assert np.allclose(delta,gg,atol=1e-10) and np.isclose(delta.mean(),row.group_equal_delta_MAE_pp,atol=1e-10) and np.isclose(min(omit),row.omit_min_pp,atol=1e-10) and np.isclose(max(omit),row.omit_max_pp,atol=1e-10) and (delta<0).sum()==row.groups_improved
    pa,ps,n=core.pair_audit(pred,roster,d)
    pd.testing.assert_frame_equal(pa,pd.read_csv(p/'pair_predictions.csv'),check_dtype=False,check_exact=False,atol=1e-10,rtol=1e-12)
    pd.testing.assert_frame_equal(ps,pd.read_csv(p/'pair_metrics.csv'),check_dtype=False,check_exact=False,atol=1e-10,rtol=1e-12)
    results.append(dict(representation=rep,units=len(d),predictions=len(pred),metric_rows=len(met),contrast_rows=len(cm),group_contrast_rows=len(gcm),pair_rows=len(pa),pair_identity_checks=n,group_omission_verified=True,source_join='PASS'))
    for scheme in ['LOGO','LOAO']:
        for model in ['ExtraTrees','Ridge_10']:
            a=pd.DataFrame(met);x=a[(a.scheme==scheme)&(a.model==model)].set_index('arm').group_equal_MAE_pp;v=a[(a.scheme==scheme)&(a.model=='Sanity')&(a.arm=='Persistence')].group_equal_MAE_pp.iloc[0]
            models.append(dict(representation=rep,scheme=scheme,model=model,N=x.N,R=x.R,RC=x.RC,Persistence=v,RC_minus_N=x.RC-x.N,RC_minus_R=x.RC-x.R,RC_vs_N_reduction_pct=100*(1-x.RC/x.N)))
print(json.dumps(results,indent=2));print(pd.DataFrame(models).to_string(index=False));pd.DataFrame(models).to_csv(OUT/'matched_summary.csv',index=False,float_format='%.12g');(OUT/'verification.json').write_text(json.dumps({'checks':results,'images_manifest_match':124,'distinct_decoded_hashes':124,'feature_rows':372,'db_sha':core.sha(DB),'colab_sklearn':'1.6.1','local_sklearn':core.sklearn.__version__,'full_independent_image_reextraction':False,'reaggregated_saved_predictions':True,'raw_image_bytes_available_locally_for_full_replay':False},indent=2)+'\n')
