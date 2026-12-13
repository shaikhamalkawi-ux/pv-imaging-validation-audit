#!/usr/bin/env python3
"""Independent reconstruction from documented R244 S7/S9 (not original code).
S7 ELPV seven-model roster not enumerated in surviving text: use all eight
cold/calibrated/reference candidates and report EVERY leave-one-variant subset.
No subset selection by matching historical counts. S9 is exactly specified.
"""
import argparse,hashlib,itertools,json,sys
from pathlib import Path
import numpy as np,pandas as pd
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
from sklearn.kernel_ridge import KernelRidge
from sklearn.ensemble import RandomForestRegressor
from scipy.spatial.distance import cdist
from ucf_source_replay_reference import pair as ucf_pair

EXPECTED={'R185_PRIVATE_EL_features_719x44.npy.bin':'48693eca9a4565876cce982a421b7c716381e7a89dcfb32be2100e917ff41347','R186_PRIVATE_pressure_heldout_rosters.json':'ee1a41cc3de31f1393f2bf451e95a23a8c3539c50da55f03cc9414546c1f6f54','data.csv':'69d0ad11f6a0667d85dfef622a1f3ac67a7d6da908131d09c505ca5fcaccfa90','ucf_features_and_targets.csv':'b55c9395a1f34730431da0a45eeaa6e67d70378b36bfc31acac2968c0f1208ad','ucf_R238_predictions.csv':'91a8e94c71a69fb49aa07567c3df17210624444ae474dc76e464b5eaa10acf0f','elpv_S2_S4_endpoint_metrics.csv':'f0ca31e1d1300add50c1a85a0403100e1032637c8eca0b462d7f20808e842f3d','elpv_pair_rosters.csv':'912157a10b02b525db55b748d19726aede857419eb46538c5c14ed59f486ab12'}
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def jd(p,x):p.write_text(json.dumps(x,indent=2,sort_keys=True)+'\n')
def dataset(inp):
 d=pd.read_csv(inp/'data.csv');X=np.load(inp/'R185_PRIVATE_EL_features_719x44.npy.bin').astype(float);u=(d.module_type.astype(str)+'|'+d.module_instance.astype(str)).to_numpy();p=d.pressure.to_numpy(float);y=100*(d.peak_power/d.nominal_power).to_numpy(float);nom=d.nominal_power.to_numpy(float);G=[f'T1|{g}' for g in range(10)];pairs=[]
 for (g,pr,exc),rows in d.assign(unit=u).groupby(['unit','pressure','excitation_class'],sort=False):
  if g in G and len(rows)==2:pairs.append(sorted(rows.index))
 P=np.array(pairs);a,b=P.T;g=u[a];pr=p[a];Y=y[P];T=np.c_[Y.mean(1),abs(Y[:,1]-Y[:,0])/2];zp=np.c_[pr,pr**2,pr**3,nom[a]];dx=X[b]-X[a];ze=np.c_[(X[a]+X[b])/2,abs(dx)];models={'P':zp,'EL':ze,'P+EL':np.c_[zp,ze]}
 ro=[];r0=json.loads((inp/'R186_PRIVATE_pressure_heldout_rosters.json').read_text());lookup=pd.read_csv(inp/'elpv_pair_rosters.csv').set_index(['unit','rep']);
 for r in r0:
  unit=r['unit'];test=set(r['test']);hist=set(r['full'])&set(np.flatnonzero(u==unit));te=np.array([i for i,v in enumerate(P) if g[i]==unit and set(v)<=test]);a0=sorted([i for i,v in enumerate(P) if g[i]==unit and set(v)<=hist],key=lambda i:pr[i]);an=np.array([a0[0],a0[-1]]);q=lookup.loc[(unit,r['rep'])];assert te.tolist()==json.loads(q.test_pair_indices) and an.tolist()==json.loads(q.anchor_pair_indices);assert not set(pr[te])&set(pr[an]);ro.append((unit,r['rep'],te,an))
 assert len(P)==232 and len(ro)==100 and sum(len(r[2]) for r in ro)==527
 E=dict(source='ELPVPower',groups=G,group=g,pressure=pr,Y=Y,T=T,models=models,rosters=ro,keys=[str(i) for i in range(len(P))],rules={'source_order':np.ones(len(P),bool),'negative_SD':dx[:,1]<0},alphas=[10]);
 # True means second slot receives high power. Pressure order gives high to first.
 x=pd.read_csv(inp/'ucf_features_and_targets.csv');assert len(x)==102;x=x[~((x.module=='A')&(x.step==1))&~((x.module=='C')&(x.step==18))];assert len(x)==100
 out=[E]
 for start in [0,1]:
  t=ucf_pair(x,start);assert len(t)==[49,47][start];g=t.module.to_numpy();pr=t.pressure.to_numpy(float);Y=t[['y1','y2']].to_numpy(float);T=np.stack(t.target);zp=np.stack(t.P);ze=np.stack(t.crack);ro=[]
  for unit in 'ABCD':
   idx=np.flatnonzero(g==unit);ro.append((unit,0,idx[1:-1],idx[[0,-1]]))
  out.append(dict(source=['UCF primary','UCF shifted'][start],groups=list('ABCD'),group=g,pressure=pr,Y=Y,T=T,models={'P':zp,'EL':ze,'P+EL':np.c_[zp,ze]},rosters=ro,keys=[f'{r.module}:{r.step1}:{r.step2}' for r in t.itertuples()],rules={'pressure_order':np.zeros(len(t),bool),'crack_order':t.crack2.to_numpy()<t.crack1.to_numpy()},alphas=[1,10,100]))
 return out

def predict(Z,T,tr,family,alpha):
 sc=StandardScaler().fit(Z[tr]);A=sc.transform(Z[tr]);B=sc.transform(Z);Y=T[tr];mu=Y.mean(0)
 if family=='Ridge':return Ridge(alpha=alpha).fit(A,Y).predict(B),None
 if family=='Kernel Ridge':
  pred=KernelRidge(alpha=.1,kernel='rbf',gamma=1/A.shape[1]).fit(A,Y-mu).predict(B)+mu
  K=np.exp(-cdist(A,A,'sqeuclidean')/A.shape[1]);Q=np.exp(-cdist(B,A,'sqeuclidean')/A.shape[1]);other=Q@np.linalg.solve(K+.1*np.eye(len(A)),Y-mu)+mu
  return pred,float(np.max(abs(pred-other)))
 return RandomForestRegressor(n_estimators=256,min_samples_leaf=3,max_features=1.0,criterion='squared_error',bootstrap=True,random_state=206,n_jobs=1).fit(A,Y).predict(B),None

def score(h,y):
 h=h.copy();h[:,1]=np.maximum(h[:,1],0);lo=h[:,0]-h[:,1];hi=h[:,0]+h[:,1];s=np.c_[lo,hi];v=np.sort(y,axis=1);C=abs(s-v).mean(1);W=abs(s[:,::-1]-v).mean(1);C2=((s-v)**2).mean(1);W2=((s[:,::-1]-v)**2).mean(1);D=np.maximum(0,np.minimum(hi,v[:,1])-np.maximum(lo,v[:,0]));D2=(hi-lo)*(v[:,1]-v[:,0]);assert np.max(abs(W-C-D))<1e-9 and np.max(abs(W2-C2-D2))<1e-8
 return lo,hi,C,D,C2,D2

def run(inp,out):
 out.mkdir(parents=True,exist_ok=True);assert all(sha(inp/f)==h for f,h in EXPECTED.items());ds=dataset(inp);s7=[];s9=[];fits=[];checks=[];n_outer=0
 for d in ds:
  source=d['source'];Y=d['Y'];T=d['T'];p=d['pressure'];G=d['groups'];group=d['group'];rules=d['rules'];F={}
  for unit in G:
   tr=np.flatnonzero(group!=unit)
   for name,Z in d['models'].items():
    for family in ['Ridge','Kernel Ridge','Forest']:
     for alpha in (d['alphas'] if family=='Ridge' else [10]):
      h,err=predict(Z,T,tr,family,alpha);F[unit,name,family,alpha]=h;fits.append(dict(source=source,module=unit,model=name,family=family,alpha=alpha,n_train=len(tr),max_independent_kernel_error=err));
  for unit,rep,te,an in d['rosters']:
   assert set(te).isdisjoint(an) and np.all(group[te]==unit) and np.all(group[an]==unit);n=len(te);w=1/(abs(p[te,None]-p[an][None,:])+.02);w/=w.sum(1,keepdims=True);t=np.clip((p[te]-p[an[0]])/(p[an[1]]-p[an[0]]),0,1);W={'IDW':w,'Linear':np.c_[1-t,t]};n_outer+=int(((p[te]<p[an[0]])|(p[te]>p[an[1]])).sum()) if source=='ELPVPower' else 0
   def emit(records,h,model,alpha,family=None,weights=None):
    lo,hi,C,D,C2,D2=score(h,Y[te]);actual_second_high=Y[te,1]>Y[te,0];
    for j,k in enumerate(te):
     row=dict(source=source,module=unit,rep=rep,pair=d['keys'][k],alpha=alpha,model=model,L=lo[j],H=hi[j],y1=Y[k,0],y2=Y[k,1],MAE=C[j],MSE=C2[j],D_MAE=D[j],D_MSE=D2[j],weight=1/(len(G)*(10 if source=='ELPVPower' else 1)*n));
     if family is not None:row.update(family=family,weights=weights)
     for rn,order in rules.items():
      # independent direct scoring against both observed values
      wrong=bool(order[k]!=actual_second_high[j]);pred=np.array([lo[j],hi[j]]) if order[k] else np.array([hi[j],lo[j]]);mae=float(abs(pred-Y[k]).mean());mse=float(((pred-Y[k])**2).mean());checks.append(max(abs(mae-C[j]-D[j]*wrong),abs(mse-C2[j]-D2[j]*wrong)));row[rn+'_MAE_regret']=mae-C[j];row[rn+'_MSE_regret']=mse-C2[j]
     records.append(row)
   for weight,ww in W.items():
    emit(s9,ww@T[an],'reference',10,'Reference only',weight)
    for family in ['Ridge','Kernel Ridge','Forest']:
     for name in d['models']:
      f=F[unit,name,family,10];emit(s9,f[te]+ww@(T[an]-f[an]),name,10,family,weight)
   for alpha in d['alphas']:
    for weight,ww in W.items():emit(s7,ww@T[an],f'reference_{weight}',alpha)
    for name in d['models']:
     f=F[unit,name,'Ridge',alpha];emit(s7,f[te],name+'_cold',alpha);emit(s7,f[te]+w@(T[an]-f[an]),name+'_calibrated',alpha)
  print(source,'completed',flush=True)
 a=pd.DataFrame(s9);b=pd.DataFrame(s7);f=pd.DataFrame(fits);assert len(a)==12140 and len(f[(f.alpha==10)])==162 and n_outer==66
 a.to_csv(out/'S9_predictions.csv',index=False);b.to_csv(out/'S7_candidate_predictions.csv',index=False);f.to_csv(out/'fit_audit.csv',index=False)
 # Average pairs, then rosters, then modules. All designs balanced in roster count per source.
 g=a.groupby(['source','family','weights','model','module','rep'])[['MAE','MSE']].mean().groupby(level=[0,1,2,3,4]).mean().reset_index();g.to_csv(out/'S9_module_metrics.csv',index=False);s=[]
 for (src,fam,w),m in g.groupby(['source','family','weights']):
  if fam=='Reference only':s.append(dict(source=src,family=fam,weights=w,reference=m.MAE.mean()));continue
  q=m.pivot(index='module',columns='model',values='MAE');delta=q['P+EL']-q.P;omit=(delta.sum()-delta)/(len(delta)-1);s.append(dict(source=src,family=fam,weights=w,P=q.P.mean(),EL=q.EL.mean(),P_EL=q['P+EL'].mean(),better=int((delta<0).sum()),G=len(delta),omit_min=omit.min(),omit_max=omit.max(),delta=delta.mean()))
 S=pd.DataFrame(s);S.to_csv(out/'S9_summary.csv',index=False);print(S.to_string(index=False),flush=True)
 # R238 UCF retained predictions, exact keys. ELPV prior reconstructed roster metrics.
 old=pd.read_csv(inp/'ucf_R238_predictions.csv');old=old[(old.alpha==10)&old.model.isin(['P','crack','P+crack'])].copy();old['source']=old.start.map({0:'UCF primary',1:'UCF shifted'});old['pair']=old.apply(lambda r:f'{r.module}:{r.step1}:{r.step2}',axis=1);old['model']=old.model.map({'P':'P','crack':'EL','P+crack':'P+EL'});u=a[(a.source!='ELPVPower')&(a.family=='Ridge')&(a.weights=='IDW')];m=u.merge(old,on=['source','module','pair','model'],validate='one_to_one',suffixes=('_new','_old'));assert len(m)==240;ucfdiff=float(abs(m.MAE_new-m.MAE_old).max())
 old=pd.read_csv(inp/'elpv_S2_S4_endpoint_metrics.csv');old=old[(old.alpha==10)&old.model.isin(['pressure','EL','pressure+EL'])].copy();old['model']=old.model.map({'pressure':'P','EL':'EL','pressure+EL':'P+EL'});u=a[(a.source=='ELPVPower')&(a.family=='Ridge')&(a.weights=='IDW')].groupby(['module','rep','model']).MAE.mean().reset_index();m=u.merge(old.rename(columns={'unit':'module'}),on=['module','rep','model'],validate='one_to_one');assert len(m)==300;elpvdiff=float(abs(m.MAE-m.mae).max())
 # S7 rank intervals with explicit witnesses. Check direct score of constructed predictions.
 ranks=[];witness_diff=0.;n_witness=0
 for (src,alpha),t in b.groupby(['source','alpha']):
  for an,bn in itertools.combinations(sorted(t.model.unique()),2):
   z=t[t.model==an].merge(t[t.model==bn],on=['source','module','rep','pair','alpha','weight'],validate='one_to_one',suffixes=('_a','_b'));assert abs(z.weight.sum()-1)<1e-12
   for loss in ['MAE','MSE']:
    w=z.weight.to_numpy();C1=z[loss+'_a'].to_numpy();C2=z[loss+'_b'].to_numpy();D1=z['D_'+loss+'_a'].to_numpy();D2=z['D_'+loss+'_b'].to_numpy();delta=float(w@(C1-C2));k=pd.Series(w*(D1-D2)).groupby(z.pair.to_numpy()).sum();lo=delta+k.clip(upper=0).sum();hi=delta+k.clip(lower=0).sum();sl=delta-w@D2;sh=delta+w@D1
    def raw(side,flip):
     lo=z['L_'+side].to_numpy();hi=z['H_'+side].to_numpy();truth=np.sort(z[['y1_'+side,'y2_'+side]].to_numpy(),axis=1);pred=np.c_[np.where(flip,hi,lo),np.where(flip,lo,hi)];e=pred-truth;return w@(np.abs(e).mean(1) if loss=='MAE' else (e**2).mean(1))
    for target,fa,fb in [(lo,z.pair.map(k<0).to_numpy(),z.pair.map(k<0).to_numpy()),(hi,z.pair.map(k>0).to_numpy(),z.pair.map(k>0).to_numpy()),(sl,np.zeros(len(z),bool),np.ones(len(z),bool)),(sh,np.ones(len(z),bool),np.zeros(len(z),bool))]:
     witness_diff=max(witness_diff,abs(target-(raw('a',fa)-raw('b',fb))));n_witness+=1
    ranks.append(dict(source=src,alpha=alpha,model_a=an,model_b=bn,loss=loss,delta=delta,common_min=lo,common_max=hi,separate_min=sl,separate_max=sh,common_strict=bool(lo>1e-12 or hi< -1e-12),separate_strict=bool(sl>1e-12 or sh< -1e-12)))
 r=pd.DataFrame(ranks);r.to_csv(out/'S7_intervals_all_candidates.csv',index=False);rs=[]
 for (src,loss),t in r.groupby(['source','loss']):
  rs.append(dict(source=src,loss=loss,excluded_variant='none',comparisons=len(t),common=int(t.common_strict.sum()),separate=int(t.separate_strict.sum())))
  if src=='ELPVPower':
   for exclude in sorted(b[b.source==src].model.unique()):
    h=t[(t.model_a!=exclude)&(t.model_b!=exclude)];rs.append(dict(source=src,loss=loss,excluded_variant=exclude,comparisons=len(h),common=int(h.common_strict.sum()),separate=int(h.separate_strict.sum())))
 R=pd.DataFrame(rs);R.to_csv(out/'S7_counts.csv',index=False);print(R.to_string(index=False),flush=True)
 # Descriptive ceilings for S7/S9, aggregate regret with declared weights.
 for n,t in [('S7',b),('S9',a)]:
  cols=[c for c in t if c.endswith('_regret')];d0=t.copy();d0[cols]=d0[cols].mul(d0.weight,axis=0);keys=['source','alpha','model']+(['family','weights'] if n=='S9' else []);d0['weighted_D_MAE']=d0.D_MAE*d0.weight;d0['weighted_D_MSE']=d0.D_MSE*d0.weight;d0.groupby(keys)[cols+['weighted_D_MAE','weighted_D_MSE']].sum(min_count=1).reset_index().to_csv(out/(n+'_assignment_ceilings.csv'),index=False)
 qa=dict(s9_predictions=len(a),s9_configurations=len(a.groupby(['source','family','weights','model'])),s9_primary_fits=int((f.alpha==10).sum()),s7_additional_ridge_fits=int((f.alpha!=10).sum()),max_kernel_difference_pp=float(f.max_independent_kernel_error.max()),direct_scoring_checks=len(checks),max_scoring_difference=float(max(checks)),elpv_outside_reference_span=n_outer,ucf_R238_prediction_MAE_comparisons=240,ucf_R238_max_MAE_difference_pp=ucfdiff,elpv_prior_roster_MAE_comparisons=300,elpv_max_roster_MAE_difference_pp=elpvdiff,s7_candidate_predictions=len(b),s7_candidate_intervals=len(r),s7_witnesses=n_witness,s7_max_witness_difference=float(witness_diff),historical_elpv_seven_variants_identity='HOLD: not enumerated; all 8 candidate omissions reported',input_hashes=EXPECTED);jd(out/'QA.json',qa);print(json.dumps(qa,indent=2),flush=True)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--inputs',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();run(a.inputs,a.out)
