"""INFINITY I3: locked provider-descriptor sensitivity, no raw-image model.
Uses immutable source DB, I2 manifests, reads endpoint only after eligibility constructed.
"""
import argparse, csv, hashlib, json, sqlite3
from pathlib import Path
import numpy as np
import pandas as pd
import sklearn
from sklearn.compose import ColumnTransformer
from sklearn.impute import SimpleImputer
from sklearn.preprocessing import OneHotEncoder, StandardScaler
from sklearn.pipeline import Pipeline
from sklearn.linear_model import Ridge
from sklearn.ensemble import ExtraTreesRegressor
DB_SHA='5c0b351ada58582c454810ab78cb550ecf194f43d8835209eb29c214e6bec8aa'
FIELDS=['crack_length','finger_break_area','bb_shading_area']
CONTEXT=['endpoint_cycle','nominal_action_duration_h','nominal_action_cycles','ref_pmpp','ref_isc','ref_uoc','ref_ELH_current','ref_ELH_shutter','ref_ELL_current','ref_ELL_shutter']
RFEAT=['ref_'+x for x in FIELDS]; EFEAT=['end_'+x for x in FIELDS]; DFEAT=['delta_'+x for x in FIELDS]
ARMS={'N':CONTEXT,'R':CONTEXT+RFEAT,'RC':CONTEXT+RFEAT+EFEAT+DFEAT}

def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''): h.update(b)
    return h.hexdigest()
def save(d,p): d.to_csv(p,index=False,float_format='%.15g',lineterminator='\n')
def weight(x):
    n=x.groupby('aging_group_id').module_id.transform('size').to_numpy()
    return len(x)/(x.aging_group_id.nunique()*n)
def prepare(db,i2,out):
    if sha(db)!=DB_SHA: raise ValueError('DB checksum failed')
    con=sqlite3.connect('file:'+str(Path(db).resolve())+'?mode=ro',uri=True);con.row_factory=sqlite3.Row
    assert con.execute('pragma quick_check').fetchone()[0]=='ok'
    assert not con.execute('pragma foreign_key_check').fetchall()
    m=pd.read_csv(i2/'RAW_TIFF_strict_124_manifest.csv');d=pd.read_csv(i2/'results/design_metadata.csv')
    assert len(m)==124 and m.expected_sha256.nunique()==124 and len(d)==31
    records=[];ledger=[]
    for _,row in d.iterrows():
        q=m[m.module_id==row.module_id]; assert len(q)==4
        r=row.to_dict();valid=True;reasons=[]
        for z in q.itertuples():
            a=con.execute('select * from el_electro_luminescence where id=?',(int(z.image_id),)).fetchone()
            assert a and a['measureing_instance_fk_id']==z.measurement_id and a['type']==z.type and a['raw_optimised']=='R' and a['filename']==z.filename
            assert a['current_in_mA']==z.current_in_mA and a['shutter_time_in_s']==z.shutter_time_in_s
            if a['image_processing_results_valid']!=1 or not all(np.isfinite(a[k]) for k in FIELDS):
                valid=False;reasons.append(f'{z.role}_{z.type}_descriptor_invalid')
            if z.type=='ELL' and any(a[k]!=0 for k in FIELDS):raise AssertionError('pre-outcome ELL condition changed')
            if z.role=='reference':
                r['ref_'+z.type+'_current']=a['current_in_mA'];r['ref_'+z.type+'_shutter']=a['shutter_time_in_s']
            if z.type=='ELH':
                for k in FIELDS:r[('ref_' if z.role=='reference' else 'end_')+k]=a[k]
        assert valid==bool(row.all_four_stored_descriptors_valid)
        for k in FIELDS:r['delta_'+k]=r['end_'+k]-r['ref_'+k]
        ledger.append({'module_id':row.module_id,'module_name':row.module_name,'descriptor_eligible':int(valid),'reason':';'.join(reasons) if reasons else 'PASS'})
        if valid:records.append(r)
    eligible=pd.DataFrame(records);assert len(eligible)==27
    save(pd.DataFrame(ledger),out/'descriptor_gate.csv') # pre-outcome gate
    assert eligible.aging_group_id.nunique()==10
    # Only now read measured electrical endpoint values. No outcome-directed choice.
    final=[];elgate=[]
    for r in records:
        a=con.execute('select id,measureing_instance_fk_id,type2,pmpp,isc,uoc from iv_curve_current_voltage where id=?',(int(r['reference_iv_id']),)).fetchone()
        b=con.execute('select id,measureing_instance_fk_id,type2,pmpp from iv_curve_current_voltage where id=?',(int(r['endpoint_iv_id']),)).fetchone()
        valid=bool(a and b and a['measureing_instance_fk_id']==r['reference_measurement_id'] and b['measureing_instance_fk_id']==r['endpoint_measurement_id'] and np.isfinite(a['pmpp']) and a['pmpp']>0 and np.isfinite(b['pmpp']) and b['pmpp']>=0)
        # type tags independently bound to I2 original manifest; they need not be equal across states.
        q=m[m.module_id==r['module_id']];assert a['type2']==q[q.role=='reference'].iv_type.iloc[0] and b['type2']==q[q.role=='endpoint'].iv_type.iloc[0]
        elgate.append({'module_id':r['module_id'],'pass':int(valid),'ref_iv_type':a['type2'],'endpoint_iv_type':b['type2']})
        if not valid:continue
        r.update(ref_pmpp=a['pmpp'],ref_isc=a['isc'],ref_uoc=a['uoc'],endpoint_pmpp=b['pmpp'],loss_pp=100*(1-b['pmpp']/a['pmpp']))
        final.append(r)
    save(pd.DataFrame(elgate),out/'electrical_gate.csv');con.close()
    return pd.DataFrame(final).sort_values('module_id').reset_index(drop=True)

def fit_predict(tr,te,num,model):
    # training-only numeric preparation; equal total group weight at model fit.
    trans=ColumnTransformer([('num',Pipeline([('imp',SimpleImputer(strategy='median')),('scale',StandardScaler())]),num),('cat',OneHotEncoder(handle_unknown='ignore',sparse_output=False),['action_name'])],remainder='drop')
    p=Pipeline([('x',trans),('model',model)])
    p.fit(tr,tr.loss_pp,model__sample_weight=weight(tr))
    return p.predict(te)
def model_for(k):
    if k.startswith('Ridge'):return Ridge(alpha=float(k.split('_')[1]))
    return ExtraTreesRegressor(n_estimators=128,min_samples_leaf=3,max_features=1.0,random_state=255,n_jobs=1)
def evaluate(d):
    preds=[]
    for scheme,col in [('LOGO','aging_group_id'),('LOAO','action_id')]:
        for held in sorted(d[col].unique()):
            tr=d[d[col]!=held];te=d[d[col]==held]
            assert set(tr.aging_group_id).isdisjoint(te.aging_group_id)
            for model in ['Ridge_10','ExtraTrees','Ridge_1','Ridge_100']:
                for arm,num in ARMS.items():
                    v=fit_predict(tr,te,num,model_for(model))
                    for (_,r),p in zip(te.iterrows(),v):preds.append(dict(scheme=scheme,held_key=held,model=model,arm=arm,module_id=int(r.module_id),aging_group_id=int(r.aging_group_id),action_id=int(r.action_id),measured_loss_pp=r.loss_pp,predicted_loss_pp=p))
            for arm,p in [('Persistence',0),('GroupMean',np.average(tr.loss_pp,weights=weight(tr)))]:
                for _,r in te.iterrows():preds.append(dict(scheme=scheme,held_key=held,model='Sanity',arm=arm,module_id=int(r.module_id),aging_group_id=int(r.aging_group_id),action_id=int(r.action_id),measured_loss_pp=r.loss_pp,predicted_loss_pp=p))
    p=pd.DataFrame(preds);p['abs_error_pp']=(p.predicted_loss_pp-p.measured_loss_pp).abs();p['squared_error_pp2']=(p.predicted_loss_pp-p.measured_loss_pp)**2
    assert np.isfinite(p[['abs_error_pp','squared_error_pp2']]).all().all()
    summaries=[];diffs=[];gd=[]
    for (scheme,model,arm),x in p.groupby(['scheme','model','arm'],sort=True):
        g=x.groupby('aging_group_id')[['abs_error_pp','squared_error_pp2']].mean();assert len(x)==len(d)
        summaries.append(dict(scheme=scheme,model=model,arm=arm,units=len(x),groups=len(g),group_equal_MAE_pp=g.abs_error_pp.mean(),unit_equal_MAE_pp=x.abs_error_pp.mean(),group_equal_MSE_pp2=g.squared_error_pp2.mean()))
    for (scheme,model),x in p[p.model!='Sanity'].groupby(['scheme','model']):
        g=x.groupby(['aging_group_id','arm']).abs_error_pp.mean().unstack()
        for comp,a,b in [('RC-N','RC','N'),('RC-R','RC','R'),('R-N','R','N')]:
            delta=g[a]-g[b];omit=[delta.drop(i).mean() for i in delta.index]
            diffs.append(dict(scheme=scheme,model=model,contrast=comp,group_equal_delta_MAE_pp=delta.mean(),groups_improved=int((delta<0).sum()),groups=len(delta),omit_min_pp=min(omit),omit_max_pp=max(omit)))
            for i,v in delta.items():gd.append(dict(scheme=scheme,model=model,contrast=comp,aging_group_id=i,delta_MAE_pp=v))
    return p,pd.DataFrame(summaries),pd.DataFrame(diffs),pd.DataFrame(gd)
def pair_audit(p,roster,d):
    out=[];checks=0;ties=[]
    for model in ['Ridge_10','ExtraTrees']:
        x=p[(p.scheme=='LOGO')&(p.model==model)].pivot(index='module_id',columns='arm',values='predicted_loss_pp'); y=d.set_index('module_id').loss_pp
        for r in roster.itertuples():
            i,j=r.module_i,r.module_j
            if i not in y.index or j not in y.index:continue
            a,b=sorted([x.loc[i,'N'],x.loc[j,'N']]);yi,yj=y[i],y[j]
            e=[np.mean(np.abs(np.array([yi,yj])-z)) for z in [[a,b],[b,a]]];s=[np.mean((np.array([yi,yj])-z)**2) for z in [[a,b],[b,a]]]
            overlap=max(0,min(max(yi,yj),b)-max(min(yi,yj),a));prod=abs(yj-yi)*(b-a)
            assert np.isclose(abs(e[1]-e[0]),overlap,atol=1e-10) and np.isclose(abs(s[1]-s[0]),prod,atol=1e-8);checks+=2
            for arm in ['N','RC','Random']:
                sign=0 if arm=='Random' else np.sign(x.loc[j,arm]-x.loc[i,arm]);true_sign=np.sign(yj-yi)
                w=(1 if sign>0 else 0 if sign<0 else .5)
                out.append(dict(model=model,rule=arm,aging_group_id=r.aging_group_id,module_i=i,module_j=j,measured_tie=int(true_sign==0),endpoint_tie=int(a==b),score_tie=int(sign==0),strict_correct=(int(sign==true_sign) if true_sign and sign and a!=b else np.nan),mae_regret_pp=w*e[0]+(1-w)*e[1]-min(e),mse_regret_pp2=w*s[0]+(1-w)*s[1]-min(s),fixed_endpoint_mae_pp=w*e[0]+(1-w)*e[1],oracle_mae_pp=min(e)))
    a=pd.DataFrame(out);res=[]
    for (model,rule),x in a.groupby(['model','rule']):
        g=x.groupby('aging_group_id')[['mae_regret_pp','mse_regret_pp2','fixed_endpoint_mae_pp','oracle_mae_pp']].mean().mean()
        res.append(dict(model=model,rule=rule,pairs=len(x),groups=x.aging_group_id.nunique(),strict_correct=int(x.strict_correct.sum()),strict_denominator=int(x.strict_correct.count()),measured_ties=int(x.measured_tie.sum()),endpoint_ties=int(x.endpoint_tie.sum()),score_ties=int(x.score_tie.sum()),**g.to_dict()))
    return a,pd.DataFrame(res),checks

def main():
    a=argparse.ArgumentParser();a.add_argument('--db',required=True,type=Path);a.add_argument('--i2',required=True,type=Path);a.add_argument('--out',required=True,type=Path);args=a.parse_args();o=args.out;o.mkdir(parents=True,exist_ok=True)
    d=prepare(args.db,args.i2,o);assert len(d)==27, 'unanticipated gate failure: HOLD, no model'
    p,s,c,g=evaluate(d);pa,ps,n=pair_audit(p,pd.read_csv(args.i2/'results/candidate_pairs.csv'),d)
    for name,x in [('admitted_rows',d),('predictions',p),('metrics',s),('contrasts',c),('group_contrasts',g),('pair_predictions',pa),('pair_metrics',ps)]:save(x,o/(name+'.csv'))
    q={'units':len(d),'groups':d.aging_group_id.nunique(),'actions':d.action_id.nunique(),'power_gains':int((d.loss_pp<0).sum()),'loss_min_pp':float(d.loss_pp.min()),'loss_max_pp':float(d.loss_pp.max()),'prediction_rows':len(p),'pair_rows':len(pa),'pair_identity_checks':n,'raw_image_primary_executed':False,'numpy':np.__version__,'pandas':pd.__version__,'sklearn':sklearn.__version__}
    (o/'summary.json').write_text(json.dumps(q,indent=2,sort_keys=True)+'\n');print(json.dumps(q,indent=2));print(s[(s.scheme=='LOGO')&s.model.isin(['Ridge_10','ExtraTrees','Sanity'])].to_string(index=False));print(c[(c.scheme=='LOGO')&c.model.isin(['Ridge_10','ExtraTrees'])].to_string(index=False));print(ps.to_string(index=False))
if __name__=='__main__':main()
