import os
for v in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[v]='1'
import sys,math,json,hashlib,argparse
from pathlib import Path
import numpy as np,pandas as pd,sklearn
from sklearn.preprocessing import StandardScaler,OneHotEncoder
from sklearn.compose import ColumnTransformer
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold,LeaveOneGroupOut
P=Path(__file__).resolve().parent; I=P/'inputs';sys.path.insert(0,str(I))
from R224_parent_code import batch_route,frac_low,frac_independent
M=['Nameplate_Pmp_(W)','Module_Area_(cm2)','Total_Exposure_Days','Exposure_Step'];R=['reference_ratio','reference_age_EL_days'];C=['Make','Model','Cell_Wafer_Type'];SET=[(.2,.4),(.1,.4),(.3,.4),(.2,.2),(.2,.6)];POL=['ref_metadata','risk_first','boundary'];FIX=['persistence','plain_metadata','plain_fusion','ref_only','ref_metadata','ref_fusion','risk_first','boundary','random','frozen_metadata','frozen_fusion'];N=100;TOL=1e-10

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def load():
 d=pd.read_csv(I/'sandia_metadata.csv',dtype={'Mod_ID':str,'Make':str,'Model':str}).rename(columns={'source_csv_0_based_row':'row'});a=np.load(I/'sandia_features.npz',allow_pickle=False);X=a['X'];assert X.shape==(461,264) and np.array_equal(d.row,a['source_csv_0_based_row']) and np.isfinite(X).all();d['xi']=np.arange(len(d));r=pd.read_csv(I/'source_reference_ledger.csv',dtype={'Mod_ID':str,'Make':str});cols=['row','Mod_ID','Make','nominal_W','current_raw_W','current_processed_W','reference_raw_W','Ref_IV_Date','High_EL_Date','Low_EL_Date','eligible_prior'];d=d.merge(r[cols],on=['row','Mod_ID','Make'],validate='one_to_one');assert len(d)==461 and np.allclose(d.nominal_W,d['Nameplate_Pmp_(W)'],rtol=0,atol=1e-10) and np.allclose(d.current_processed_W,d['Pmp_(W)'],rtol=0,atol=1e-10);d=d[d.eligible_prior].copy();assert len(d)==341 and d.Mod_ID.nunique()==238;dates=[pd.to_datetime(d[c],format='%m/%d/%Y') for c in ['Ref_IV_Date','High_EL_Date','Low_EL_Date','IV_Date']];assert all((dates[0]<t).all() for t in dates[1:]);d['reference_age_EL_days']=(dates[1]-dates[0]).dt.days;d['reference_ratio']=100*d.reference_raw_W/d.nominal_W
 q=pd.read_csv(I/'sandia_frozen_predictions.csv',dtype={'Mod_ID':str,'Make':str,'held':str}).rename(columns={'source_csv_0_based_row':'row','held':'outer','split':'protocol'})
 for (co,pr),v in q.groupby(['cohort','protocol'],sort=True):
  b=d.merge(v[['row','Mod_ID','Make','outer','metadata','combined']],on=['row','Mod_ID','Make'],validate='one_to_one');assert b.Mod_ID.nunique()==238 and b.groupby('Mod_ID').outer.nunique().max()==1 and len(b) in (340,341);yield co,pr,b.reset_index(drop=True),X

def fit(d,X,tr,te,target,pr,qa):
 a=d.iloc[tr];b=d.iloc[te];assert set(a.Mod_ID).isdisjoint(b.Mod_ID);qa['disjoint_fits']+=1
 if pr=='make_grouped':assert set(a.Make).isdisjoint(b.Make);qa['make_disjoint_fits']+=1
 y=100*a[target].to_numpy()/a.nominal_W.to_numpy();delta=a.reference_ratio.to_numpy()-y;B=b[['row','Mod_ID','Make','nominal_W','reference_raw_W',target]].copy();B['deficit_W']=b.reference_raw_W-b[target];B['persistence']=0.
 sc=StandardScaler().fit(X[a.xi]);Xi=sc.transform(X[a.xi]);Xj=sc.transform(X[b.xi])
 def tf(nums,cats):
  t=ColumnTransformer([('num',StandardScaler(),nums)]+([('cat',OneHotEncoder(handle_unknown='ignore',sparse_output=False),cats)] if cats else []),sparse_threshold=0);return t.fit_transform(a),t.transform(b)
 A,Z=tf(M,C);S,T=tf(R,[]);G,H=tf(M+R,C)
 for name,u,v,z,isdelta in [('plain_metadata',A,Z,y,False),('plain_fusion',np.c_[A,Xi],np.c_[Z,Xj],y,False),('ref_only',S,T,delta,True),('ref_metadata',G,H,delta,True),('ref_fusion',np.c_[G,Xi],np.c_[H,Xj],delta,True)]:
  pred=Ridge(alpha=10.).fit(u,z).predict(v);uc=u-u.mean(0);coef=np.linalg.solve(uc.T@uc+10*np.eye(uc.shape[1]),uc.T@(z-z.mean()));check=z.mean()+(v-u.mean(0))@coef;err=float(np.max(abs(check-pred)));assert err<1e-8;qa['solver_checks']+=1;qa['max_solver_diff_pp']=max(qa['max_solver_diff_pp'],err);B[name]=(pred if isdelta else b.reference_ratio.to_numpy()-pred)*b.nominal_W.to_numpy()/100
 B['frozen_metadata']=b.reference_raw_W-b.nominal_W*b.metadata/100;B['frozen_fusion']=b.reference_raw_W-b.nominal_W*b.combined/100;assert np.isfinite(B[['deficit_W']+[x for x in FIX if x not in ('risk_first','boundary','random')]]).all().all();return B

def score(d,rec,f,cap,pol,qa):
 b=d.sort_values('row',ascending=rec=='first').drop_duplicates('Mod_ID').sort_values('Mod_ID');n=len(b);k=math.ceil(f*n);limit=math.ceil(cap*n);y=b.deficit_W.to_numpy();truth=frac_low(-y,k);assert np.array_equal(truth,frac_independent(-y,k));qa['oracle_checks']+=1
 if pol in ('risk_first','boundary','random'):
  p,r=batch_route(-b.ref_metadata.to_numpy(),-b.ref_fusion.to_numpy(),limit,k,pol);p=-p;req=limit
 else:
  p=np.broadcast_to(b[pol].to_numpy(),(N,n));req=n if pol in ('plain_fusion','ref_fusion','frozen_fusion') else 0;r=np.full((N,n),req>0,bool)
 assert (r.sum(1)==req).all();qa['budget_checks']+=N
 x=-p;cut=np.partition(x,k-1,axis=1)[:,k-1,None];lo=x<cut;eq=x==cut;w=lo.astype(float)+eq*((k-lo.sum(1))/eq.sum(1))[:,None];u,inv=np.unique(x,axis=0,return_inverse=True);assert np.array_equal(w,np.array([frac_independent(t,k) for t in u])[inv]) and np.allclose(w.sum(1),k,rtol=0,atol=1e-10);qa['rank_checks']+=N
 rg=(truth@y-w@y)/k;assert np.allclose(rg,(truth-w)@y/k,rtol=0,atol=1e-9) and rg.min()>-1e-9;qa['regret_checks']+=N
 return dict(modules=n,slots=k,requests=req,inputs=req*2,regret_W=float(np.maximum(rg,0).mean()),MAE_W=float(abs(p-y).mean()),hits=float((w@truth).mean()),informative=n>k)

def guard(m):
 base=m[POL[0]];n=sum(v['informative'] for v in base);s={k:sum(v['regret_W']*v['slots'] for v in l)/sum(v['slots'] for v in l) for k,l in m.items()};eligible=[POL[0]]
 for k in POL[1:]:
  if n>=2 and s[k]<s[POL[0]]-TOL and all(not u['informative'] or v['regret_W']<=u['regret_W']+TOL for u,v in zip(base,m[k])):eligible.append(k)
 return next(k for k in POL if k in eligible and s[k]<=min(s[v] for v in eligible)+TOL),n,eligible,s

def run(out):
 out.mkdir(parents=True,exist_ok=True);qa={k:0 for k in ['disjoint_fits','make_disjoint_fits','solver_checks','max_solver_diff_pp','oracle_checks','budget_checks','rank_checks','regret_checks']};preds=[];ins=[];batches=[];sels=[]
 for co,pr,d,X in load():
  for target in ['current_raw_W','current_processed_W']:
   for outer in sorted(d.outer.unique()):
    ctx=dict(cohort=co,protocol=pr,target=target,outer=outer);tr=np.flatnonzero(d.outer!=outer);te=np.flatnonzero(d.outer==outer);a=d.iloc[tr].reset_index(drop=True);g=a.Mod_ID if pr=='module_grouped' else a.Make;cv=GroupKFold(4) if pr=='module_grouped' else LeaveOneGroupOut();inner=[(str(i),fit(a,X,u,v,target,pr,qa)) for i,(u,v) in enumerate(cv.split(a,groups=g))];j=pd.concat([v for _,v in inner]);assert j.row.is_unique and set(j.row)==set(a.row) and set(j.Mod_ID).isdisjoint(d.iloc[te].Mod_ID);o=fit(d,X,tr,te,target,pr,qa);preds.append(o.assign(**ctx))
    for rec in ['first','last']:
     for f,cap in SET:
      key=ctx|dict(record_rule=rec,inspection_fraction=f,image_ceiling=cap);m={k:[] for k in POL}
      for name,p in inner:
       for pol in POL:
        rr=score(p,rec,f,cap,pol,qa);m[pol].append(rr);ins.append(key|dict(inner=name,policy=pol)|rr)
      ch,n,elig,s=guard(m);sels.append(key|dict(selected_policy=ch,informative_inner_batches=n,eligible='|'.join(elig),inner_metadata_W=s[POL[0]],inner_risk_W=s[POL[1]],inner_boundary_W=s[POL[2]]));cache={pol:score(o,rec,f,cap,pol,qa) for pol in FIX}
      for pol,rr in cache.items():batches.append(key|dict(policy=pol,selected_policy=pol)|rr)
      batches.append(key|dict(policy='guard',selected_policy=ch)|cache[ch])
    print(co,pr,target,outer,'complete',flush=True)
 b=pd.DataFrame(batches);keys=['cohort','protocol','target','record_rule','inspection_fraction','image_ceiling','policy'];summary=[]
 for key,g in b.groupby(keys,sort=True):summary.append(dict(zip(keys,key))|dict(batches=len(g),modules=int(g.modules.sum()),slots=int(g.slots.sum()),requests=int(g.requests.sum()),inputs=int(g.inputs.sum()),regret_W=float(np.average(g.regret_W,weights=g.slots)),MAE_W=float(np.average(g.MAE_W,weights=g.modules)),hit_fraction=float(g.hits.sum()/g.slots.sum())))
 for fn,v in [('predictions.csv',pd.concat(preds)),('inner_batches.csv',pd.DataFrame(ins)),('outer_batches.csv',b),('selector_ledger.csv',pd.DataFrame(sels)),('summary.csv',pd.DataFrame(summary))]:v.to_csv(out/fn,index=False,float_format='%.16g')
 qa.update(outer_batch_policy_rows=len(b),inner_batch_policy_rows=len(ins),selectors=len(sels),summary_rows=len(summary),input_sha256={p.name:sha(p) for p in sorted(I.iterdir()) if p.is_file()},versions=[sys.version.split()[0],np.__version__,pd.__version__,sklearn.__version__]);(out/'QA.json').write_text(json.dumps(qa,indent=2)+'\n');print(json.dumps(qa,indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=P/'results');run(p.parse_args().out)
