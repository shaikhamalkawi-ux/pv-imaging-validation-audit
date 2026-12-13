"""Recheck saved Colab output; re-decode pilot and refit Polenghi from saved features.
Run against the unchanged extracted Colab ZIP. No new tuning or exclusion."""
from pathlib import Path
import argparse, sys, hashlib, json, platform
import numpy as np, pandas as pd, sklearn
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from threadpoolctl import threadpool_limits

def save(x,p): x.to_csv(p,index=False,float_format='%.16g',lineterminator='\n')
def read(p): return pd.read_csv(p,dtype={'group':str,'held':str},float_precision='round_trip')
def near(x,y):return np.allclose(x,y,rtol=1e-9,atol=1e-9)
def main(run,out,pilot):
    sys.path.insert(0,str(run/'code'));import raw_replay as rr,verify_full as vf
    out.mkdir(exist_ok=True,parents=True);r=run/'results';inp=run/'code/inputs';checks={}
    manifest=(run/'SHA256SUMS.txt').read_text().splitlines();assert len(manifest)==41
    for l in manifest:
        h,n=l.split(maxsplit=1);assert hashlib.sha256((run/n.lstrip('*')).read_bytes()).hexdigest()==h
    checks['manifest']=len(manifest);checks['verifier']=vf.verify(r,inp);m,a,ro=rr.roster(inp);pd.testing.assert_frame_equal(ro,read(r/'frozen_image_roster.csv'),check_dtype=False)
    for src,scheme in [('Mateo','LOCL'),('Polenghi','LODO')]:
        p=read(r/f'{src}_predictions.csv');q=read(r/f'{src}_pairs.csv');f=read(r/f'{src}_image_features.csv');qc=read(r/f'{src}_image_qc.csv');idx=['transform','model','group'];lookup=p[p.scheme==scheme].set_index(idx+['arm','key']).predicted
        def s(arm,key):return lookup.reindex(pd.MultiIndex.from_arrays([q[c] for c in idx]+[arm,q[key]],names=idx+['arm','key'])).to_numpy()
        n=np.repeat('N',len(q));alt=q.contrast.str.split('-').str[0];ni,nj=s(n,'key_i'),s(n,'key_j');ei,ej=s(alt,'key_i'),s(alt,'key_j');ri,rj=s(q.rule,'key_i'),s(q.rule,'key_j');assert np.isfinite(np.c_[ni,nj,ei,ej,ri,rj]).all();assert near(q.lo,np.minimum(ni,nj)) and near(q.hi,np.maximum(ni,nj));t=np.sign(q.actual_j-q.actual_i);sn=np.sign(nj-ni);se=np.sign(ej-ei);sg=np.sign(rj-ri);common=(t!=0)&(sn!=0)&(se!=0)
        assert np.array_equal(common.astype(int),q.strict_common);assert np.array_equal((sg[common]==t[common]).astype(int),q.loc[common,'strict_correct']);assert np.array_equal((sg==0).astype(int),q.score_tie)
        y1,y2,l,h=q.actual_i,q.actual_j,q.lo,q.hi;w=np.where(sg>0,1,np.where(sg<0,0,.5));ma1=(abs(y1-l)+abs(y2-h))/2;ma2=(abs(y1-h)+abs(y2-l))/2;ms1=((y1-l)**2+(y2-h)**2)/2;ms2=((y1-h)**2+(y2-l)**2)/2
        assert near(q.MAE_regret,np.maximum(0,w*ma1+(1-w)*ma2-np.minimum(ma1,ma2)));assert near(q.MSE_regret,np.maximum(0,w*ms1+(1-w)*ms2-np.minimum(ms1,ms2)))
        i=['transform','model','contrast','rule'];g=q.groupby(i+['group'])[['MAE_regret','MSE_regret']].mean().groupby(i).mean().reset_index();z=read(r/f'{src}_pair_metrics.csv').merge(g,on=i,validate='one_to_one');assert len(z)==len(g) and near(z.group_equal_MAE_regret,z.MAE_regret) and near(z.group_equal_MSE_regret,z.MSE_regret)
        c={'pair_rows_checked':len(q),'pair_metrics_rows_checked':len(z)}
        if pilot:
            pr=pd.read_csv(inp/'pilot_register.csv').set_index('filename');rows=ro[(ro.source==src)&ro.file.isin(pr.index)];qq=[];ff=[]
            for row in rows.itertuples(index=False):
                new,fr=rr.decode(pilot/row.file,row,pr);qq.append(new);ff.extend(fr)
            j=pd.DataFrame(qq).merge(qc,on='file',suffixes=('_new','_saved'),validate='one_to_one');assert (j.sha256_new==j.sha256_saved).all() and (j.decoded_luminance_sha256_new==j.decoded_luminance_sha256_saved).all();j=pd.DataFrame(ff).merge(f,on=['file','transform'],suffixes=('_new','_saved'),validate='one_to_one');err=max(float(np.max(abs(j[c+'_new']-j[c+'_saved']))) for c in rr.FEATURES);assert err<1e-12;c.update(pilot_reopened=len(rows),pilot_feature_rows=len(j),max_feature_abs_diff=err)
        checks[src]=c;print(src,c,flush=True)
    (out/'review_checks.json').write_text(json.dumps(checks,indent=2)+'\n')
    f=read(r/'Polenghi_image_features.csv');d=a[a.branch=='D'].sort_values(['group','ordinal']).copy();d['dstep']=d.ordinal-d.groupby('group').ordinal.transform('min');ref=d[d.dstep==0].set_index('group');d['target']=100*(1-d.P_alo_light/d.group.map(ref.P_alo_light));d['current']=d['A_EL [mA]'];d['input_voltage']=d['V_EL [V]'];opts={}
    for mode in rr.MODES:
        cols=[mode+'_'+c for c in rr.FEATURES];fs=f[(f['transform']=='full')&(f.modality==mode)][['key']+rr.FEATURES].rename(columns=dict(zip(rr.FEATURES,cols)));d=d.merge(fs,on='key',validate='one_to_one');ref=d[d.dstep==0].set_index('group');dc=[]
        for c in cols:
            n=c+'_delta';d[n]=d[c]-d.group.map(ref[c]);dc.append(n)
        opts[mode]=cols+dc
    d=d[d.dstep>0];tr=d[d.group=='0.1'];te=d[d.group=='0.2'];p=read(r/'Polenghi_predictions.csv');cc=[];cases=[]
    for arm,cols in [('EL',['dstep','current','input_voltage']+opts['EL']),('ALL',['dstep','current','input_voltage']+sum(opts.values(),[]))]:
        sc=StandardScaler().fit(tr[cols]);fit=Ridge(alpha=10).fit(sc.transform(tr[cols]),tr.target,sample_weight=rr.weights(tr));z=sc.transform(te[cols]);yp=fit.predict(z);i=int(np.argmax(abs(yp-te.target.to_numpy())));row=te.iloc[i];s=pd.DataFrame({'arm':arm,'key':row.key,'feature':cols,'train_min':tr[cols].min().to_numpy(),'train_max':tr[cols].max().to_numpy(),'train_scale':sc.scale_,'test_value':row[cols].to_numpy(dtype=float),'standardized':z[i],'coefficient':fit.coef_,'contribution':z[i]*fit.coef_});assert near(s.contribution.sum()+fit.intercept_,yp[i]);cc.append(s);old=p[(p['transform']=='full')&(p.model=='Ridge_10')&(p.arm==arm)&(p.key==row.key)].iloc[0];cases.append({'arm':arm,'key':row.key,'actual_pp':row.target,'saved_predicted_pp':old.predicted,'refit_predicted_pp':yp[i],'intercept':fit.intercept_,'max_fraction':row.EL_max_fraction,'max_fraction_train_max':tr.EL_max_fraction.max(),'max_fraction_train_scale':sc.scale_[cols.index('EL_max_fraction')],'max_fraction_contribution_with_delta':s[s.feature.isin(['EL_max_fraction','EL_max_fraction_delta'])].contribution.sum(),'train_current_max_mA':int(tr.current.max()),'test_current_max_mA':int(te.current.max())})
    save(pd.concat(cc),out/'polenghi_ridge_feature_contributions.csv');save(pd.DataFrame(cases),out/'polenghi_ridge_extrapolation_cases.csv')
    local=out/'local_polenghi_refit';local.mkdir(exist_ok=True)
    with threadpool_limits(limits=1):rf=rr.run_polenghi(a,f,local)
    k=['transform','scheme','model','arm','key'];z=p.merge(read(local/'Polenghi_predictions.csv'),on=k,validate='one_to_one',suffixes=('_colab','_local'));assert len(z)==len(p) and near(z.actual_colab,z.actual_local);z['absolute_prediction_delta']=abs(z.predicted_colab-z.predicted_local);save(z.groupby(k[:-1]).absolute_prediction_delta.agg(['size','max','mean']).reset_index(),out/'polenghi_refit_prediction_comparison.csv');k=['transform','scheme','model','contrast'];z=read(r/'Polenghi_contrasts.csv').merge(read(local/'Polenghi_contrasts.csv'),on=k,validate='one_to_one',suffixes=('_colab','_local'));z['same_direction']=np.sign(z.delta_group_MAE_colab)==np.sign(z.delta_group_MAE_local);save(z,out/'polenghi_refit_contrasts.csv');(out/'refit_status.json').write_text(json.dumps({'environment':dict(python=platform.python_version(),numpy=np.__version__,pandas=pd.__version__,sklearn=sklearn.__version__),'refits':rf,'scope':'refit Polenghi from saved features only; original Colab unchanged'},indent=2)+'\n');print('COMPLETE',rf,flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--run',type=Path,required=True);p.add_argument('--out',type=Path,required=True);p.add_argument('--pilot-root',type=Path);a=p.parse_args();main(a.run,a.out,a.pilot_root)
