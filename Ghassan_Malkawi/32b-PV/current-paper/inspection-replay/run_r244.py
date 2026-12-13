#!/usr/bin/env python3
import os
for name in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[name]='1'
import argparse,itertools,math,hashlib,json,sys
from pathlib import Path
import numpy as np,pandas as pd,sklearn
from sklearn.preprocessing import StandardScaler,OneHotEncoder
from sklearn.compose import ColumnTransformer
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold,LeaveOneGroupOut
import parent_loader as parent
P=Path(__file__).resolve().parent;I=P/'inputs';MODES=['metadata','low','high','pair'];TAU=[0.,.5,1.,2.,5.];EPS=[0.,.25,.5,1.,2.,5.,10.];TOL=1e-8;QA={}
def inc(k,n=1):QA[k]=QA.get(k,0)+n
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def save(rows,path):pd.DataFrame(rows).to_csv(path,index=False,float_format='%.16g')
def topk(x,k):return np.argsort(-np.asarray(x),kind='stable')[:k]
def certificate(l,u,s):
 n=len(l);k=len(s);m=np.zeros(n,bool);m[s]=True;v=np.where(m,l,u);alt=topk(v,k);w=max(0.,float(v[alt].sum()-l[s].sum())/k);margin=float(l[s].min()-u[~m].max()) if k<n else float('inf');return w,margin,alt

def minimax(l,u,k):
 # Exact min over all threshold breakpoints, not a heuristic.
 t=np.unique(np.r_[l,u]);b=np.minimum(l[None,:],t[:,None])+np.maximum(u[None,:]-t[:,None],0)
 ids=np.argsort(-b,axis=1,kind='stable')[:,:k];obj=k*t+np.maximum(u[None,:]-t[:,None],0).sum(axis=1)-np.take_along_axis(b,ids,axis=1).sum(axis=1)
 j=int(np.argmin(obj));s=np.sort(ids[j]);w,margin,alt=certificate(l,u,s);assert abs(w-max(0.,obj[j]/k))<1e-7;inc('minimax_witness_checks');return s,w,margin,alt

def check_math():
 cnt=vertex=uniform=0;pairs=list(itertools.combinations_with_replacement(range(-1,2),2))
 for n in range(1,5):
  for tup in itertools.product(pairs,repeat=n):
   l,u=np.array(tup,dtype=float).T;corners=np.array(list(itertools.product(*zip(l,u))))
   for k in range(1,n+1):
    s,w,m,a=minimax(l,u,k);best=float('inf')
    for sel in itertools.combinations(range(n),k):
     sel=np.array(sel);direct=np.max(np.sort(corners,axis=1)[:,-k:].sum(1)-corners[:,sel].sum(1))/k;ww,mm,aa=certificate(l,u,sel);assert abs(direct-ww)<TOL;best=min(best,direct);vertex+=1
     assert (mm>0)==all((x[sel].min()>np.delete(x,sel).max()) if k<n else True for x in corners)
    assert abs(best-w)<TOL;cnt+=1
    if np.allclose(u-l,u[0]-l[0]):assert abs(certificate(l,u,topk((l+u)/2,k))[0]-w)<TOL;uniform+=1
 QA.update(exhaustive_minimax_cases=cnt,vertex_enumeration_set_cases=vertex,uniform_radius_optimal_cases=uniform)

def fit(d,X,tr,te,target,protocol):
 a=d.iloc[tr];b=d.iloc[te];assert set(a.Mod_ID).isdisjoint(b.Mod_ID);inc('physical_disjoint_fit_batches')
 if protocol=='make_grouped':assert set(a.Make).isdisjoint(b.Make);inc('make_disjoint_fit_batches')
 y=100*(a.reference_raw_W-a[target]).to_numpy()/a.nominal_W.to_numpy();scale=b.nominal_W.to_numpy()/100
 def trans(nums,cats):
  t=ColumnTransformer([('num',StandardScaler(),nums)]+([('cat',OneHotEncoder(handle_unknown='ignore',sparse_output=False),cats)] if cats else []),sparse_threshold=0);return t.fit_transform(a),t.transform(b)
 g,h=trans(parent.M+parent.R,parent.C);r,s=trans(parent.R,[]);sc=StandardScaler().fit(X[a.xi]);c=sc.transform(X[a.xi]);e=sc.transform(X[b.xi]);o=b[['row','Mod_ID','Make','nominal_W']].copy();o['truth']=b.reference_raw_W-b[target]
 for name,U,V in [('reference',r,s),('metadata',g,h),('low',np.c_[g,c[:,132:]],np.c_[h,e[:,132:]]),('high',np.c_[g,c[:,:132]],np.c_[h,e[:,:132]]),('pair',np.c_[g,c],np.c_[h,e])]:
  pred=Ridge(alpha=10.).fit(U,y).predict(V);uc=U-U.mean(0);ch=y.mean()+(V-U.mean(0))@np.linalg.solve(uc.T@uc+10*np.eye(U.shape[1]),uc.T@(y-y.mean()));diff=float(np.max(abs(ch-pred)));assert diff<1e-7;inc('independent_solver_checks');QA['max_solver_difference_pp']=max(QA.get('max_solver_difference_pp',0),diff);o[name]=pred*scale
 assert np.isfinite(o[['truth','reference']+MODES]).all().all();return o

def one_record(d,rule):return d.sort_values('row',ascending=rule=='first').drop_duplicates('Mod_ID').sort_values('Mod_ID').reset_index(drop=True)
def radii(inner,rec):
 t=one_record(inner,rec);err=np.abs(t[MODES].to_numpy()-t.truth.to_numpy()[:,None]);return {'max':err.max(0),'q90':np.quantile(err,.9,axis=0,method='higher')},len(t)
class Reveal:
 # Policy uses only initial metadata and queried state predictions; truth not in interface.
 def __init__(self,pred,order):self.__pred=pred;self.order=order;self.stage=np.zeros(len(pred),int);self.p=pred[:,0].copy();self.count=0;self.events=[]
 def next_mode(self,i):return self.order if self.stage[i]==0 else 3
 def current_modes(self):return np.where(self.stage==0,0,np.where(self.stage==1,self.order,3))
 def query(self,i):
  assert self.stage[i]<2;mode=self.next_mode(i);self.p[i]=self.__pred[i,mode];self.stage[i]+=1;self.count+=1;self.events.append((i,mode));return mode

def trajectory(pred,r,k,cap,order,gate):
 vault=Reveal(pred,order);history=[]
 while True:
  rad=r[vault.current_modes()];p=vault.p.copy();l=p-rad;u=p+rad;s,w,m,a=minimax(l,u,k);history.append(dict(p=p,r=rad,s=s,w=w,margin=m,stage=vault.stage.copy(),events=tuple(vault.events)))
  if vault.count>=cap or w<=TOL:break
  witness=np.setxor1d(s,a);eligible=[i for i in witness if vault.stage[i]<2 and (not gate or r[vault.next_mode(i)]<rad[i]-TOL)]
  if not eligible:break
  i=sorted(eligible,key=lambda i:(-rad[i],i))[0];vault.query(i)
 return history

def score(h,y,k,tau):
 p,r,s,w=h['p'],h['r'],h['s'],h['w'];oracle=topk(y,k);loss=max(0.,float(y[oracle].sum()-y[s].sum())/k);covered=np.abs(y-p)<=r+TOL;decl=w<=tau+TOL
 if covered.all():assert loss<=w+TOL;inc('covered_certificate_checks')
 return dict(images=int(h['stage'].sum()),regret=loss,mae=float(np.abs(y-p).mean()),bound=w,margin=h['margin'],strict=bool(h['margin']>TOL),zero=bool(w<=TOL),declared=bool(decl),violation=bool(decl and loss>tau+TOL),bound_violation=bool(loss>w+TOL),covered=int(covered.sum()),joint=bool(covered.all()),hits=int(np.intersect1d(s,oracle).size),selected='|'.join(map(str,s)))
def make_state(pred,r,stage,order,k,alg='minimax'):
 modes=np.where(stage==0,0,np.where(stage==1,order,3));p=pred[np.arange(len(pred)),modes];rad=r[modes];l=p-rad;u=p+rad
 if alg=='minimax':s,w,m,a=minimax(l,u,k)
 else:s=topk(p,k);w,m,a=certificate(l,u,s)
 return dict(p=p,r=rad,s=s,w=w,margin=m,stage=stage,events=())
def matched(pred,r,k,count,order,policy,seed=0):
 n=len(pred);p=pred[:,0];rng=np.random.default_rng(np.random.SeedSequence([244,seed]));cut=(np.sort(p)[-k]+np.sort(p)[-k-1])/2 if k<n else p.min()
 if policy.startswith('risk'):idx=topk(p,n)
 elif policy.startswith('boundary'):idx=np.argsort(abs(p-cut),kind='stable')
 else:idx=rng.permutation(n)
 st=np.zeros(n,int)
 if policy.endswith('pair'):
  st[idx[:count//2]]=2
  if count%2:st[idx[count//2]]=1
 else:st[idx[:min(count,n)]]=1;st[idx[:max(0,count-n)]]=2
 return make_state(pred,r,st,order,k)

def run(out,primary_only=False):
 out.mkdir(parents=True,exist_ok=True);check_math();batches=[];scenarios=[];cal=[];prediction=[];routes=[];matchedrows=[];fixedrows=[];events=[];parity=[]
 a230=pd.read_csv(I/'R230_ablation_predictions.csv',dtype={'Mod_ID':str,'Make':str,'fold':str});a230=a230[a230.task=='reference_raw_W'];ref_arch=pd.read_csv(I/'R230_ablation_summary.csv')
 for co,pr,d,X in parent.load():
  if primary_only and co!='all_461':continue
  for target in (['current_raw_W'] if primary_only else ['current_raw_W','current_processed_W']):
   for outer in sorted(d.outer.unique()):
    ctx=dict(cohort=co,protocol=pr,target=target,outer=outer);tr=np.flatnonzero(d.outer!=outer);te=np.flatnonzero(d.outer==outer);a=d.iloc[tr].reset_index(drop=True);group=a.Mod_ID if pr=='module_grouped' else a.Make;cv=GroupKFold(4) if pr=='module_grouped' else LeaveOneGroupOut();inner=pd.concat([fit(a,X,u,v,target,pr) for u,v in cv.split(a,groups=group)],ignore_index=True);assert inner.row.is_unique and set(inner.row)==set(a.row) and set(inner.Mod_ID).isdisjoint(d.iloc[te].Mod_ID);o=fit(d,X,tr,te,target,pr);prediction.append(o.assign(**ctx))
    if co=='all_461' and target=='current_raw_W':
     for mode,am in [('metadata','metadata'),('low','fusion_low'),('high','fusion_high'),('pair','fusion_pair')]:
      aa=a230[(a230.protocol==pr)&(a230.fold==outer)&(a230.model==am)].set_index('source_csv_0_based_row').loc[o.row];delta=float(abs(o[mode].to_numpy()-aa.estimated_deficit_W.to_numpy()).max());assert delta<1e-7;parity.append(ctx|dict(mode=mode,rows=len(o),max_W=delta));inc('R230_prediction_parity_rows',len(o))
    for rec in (['first'] if primary_only else ['first','last']):
     b=one_record(o,rec);n=len(b);y=b.truth.to_numpy();pred=b[MODES].to_numpy();rr,ncal=radii(inner,rec);primary=co=='all_461' and target=='current_raw_W' and rec=='first';base=ctx|dict(record_rule=rec,modules=n,cal_modules=ncal)
     for radius,r in rr.items():cal.append(base|dict(radius=radius)|dict(zip(MODES,r)))
     for f in ([.2] if primary_only else [.1,.2,.3]):
      k=math.ceil(f*n);cap=min(2*n,2*math.ceil(.4*n));key=base|dict(fraction=f,slots=k,cap=cap,informative=n>k)
      if primary:
       for mode in ['reference']+MODES:
        p=b[mode].to_numpy();s=topk(p,k);oracle=topk(y,k);loss=max(0.,float(y[oracle].sum()-y[s].sum())/k);gap=float(np.sort(p)[-k]-np.sort(p)[-k-1]) if n>k else float('inf')
        for eps in EPS:
         w,m,_=certificate(p-eps,p+eps,s);covered=abs(y-p)<=eps+TOL
         if covered.all():assert loss<=w+TOL
         scenarios.append(key|dict(mode=mode,epsilon=eps,strict_radius=gap/2,bound=w,strict=m>TOL,regret=loss,covered=int(covered.sum()),joint=bool(covered.all())))
      for radius,r in rr.items():
       for mode,stage,order in [('metadata',0,1),('low',1,1),('high',1,2),('pair',2,1)]:
        for alg in ['minimax','midpoint']:
         h=make_state(pred,r,np.full(n,stage,int),order,k,alg);fixedrows.append(key|dict(radius=radius,mode=mode,selection=alg)|score(h,y,k,1.))
       for order in [1,2]:
        for gate in [False,True]:
         hist=trajectory(pred,r,k,cap,order,gate);route=key|dict(radius=radius,order=MODES[order],width_gate=gate)
         for tau in TAU:
          h=next((v for v in hist if v['w']<=tau+TOL),hist[-1]);sc=score(h,y,k,tau);reason='sufficient' if sc['declared'] else 'cap' if sc['images']==cap else 'no_eligible_witness';sc['low_images']=int(sum(m==1 or (m==3 and order==2) for _,m in h['events']));sc['high_images']=sc['images']-sc['low_images'];assert sc['images']<=cap;inc('policy_budget_checks');batches.append(route|dict(tau=tau,stop_reason=reason)|sc)
          if primary and f==.2 and tau==1.:
           for j,(ii,mode) in enumerate(h['events'],1):events.append(route|dict(step=j,row=int(b.row.iloc[ii]),module=b.Mod_ID.iloc[ii],new_mode=MODES[mode]))
           for match_tau,cnt in [(1.,sc['images']),(-1.,int(hist[-1]['stage'].sum()))]:
            for pol in ['risk_pair','boundary_pair','random_pair','risk_single','boundary_single','random_single']:
             for seed in range(100 if pol.startswith('random') else 1):
              hh=matched(pred,r,k,cnt,order,pol,seed);ss=score(hh,y,k,1.);assert ss['images']==cnt;matchedrows.append(route|dict(tau=match_tau,policy=pol,seed=seed)|ss)
         if primary and f==.2:
          for step,h in enumerate(hist):routes.append(route|dict(step=step)|score(h,y,k,1.))
         batches.append(route|dict(tau=-1.,stop_reason='trajectory_end')|score(hist[-1],y,k,1.))
    print(co,pr,target,outer,'complete',flush=True)
 for name,rows in [('batch_results',batches),('uniform_scenarios',scenarios),('calibration',cal),('outer_predictions',pd.concat(prediction)),('query_trajectories',routes),('matched_count_results',matchedrows),('fixed_results',fixedrows),('query_events',events),('parent_parity',parity)]:save(rows,out/(name+'.csv'))
 def summarize(rows,cols):
  z=pd.DataFrame(rows);metrics=['modules','slots','images','regret','mae','bound','strict','zero','declared','violation','bound_violation','covered','joint','hits','informative'];G=z.groupby(cols+['outer'],sort=True,dropna=False)[metrics].mean().reset_index();G['declared_informative']=G.declared*(G.informative>0);G['regret_W_slot']=G.regret*G.slots;G['mae_W']=G.mae*G.modules;G['bound_W_slot']=G.bound*G.slots;G['batches']=1;G['informative_batches']=(G.informative>0).astype(int);G=G.rename(columns={'strict':'strict_batches','declared':'declared_batches','violation':'violation_batches','bound_violation':'bound_violation_batches','covered':'covered_units','joint':'joint_batches','hits':'hit_fraction'});metrics=['batches','informative_batches','modules','slots','images','regret_W_slot','mae_W','bound_W_slot','strict_batches','declared_batches','declared_informative','violation_batches','bound_violation_batches','covered_units','joint_batches','hit_fraction'];res=G.groupby(cols,sort=True,dropna=False)[metrics].sum().reset_index();res['regret_W_slot']/=res.slots;res['bound_W_slot']/=res.slots;res['mae_W']/=res.modules;res['hit_fraction']/=res.slots;return res
 keys=['cohort','protocol','target','record_rule','fraction','radius'];save(summarize(batches,keys+['order','width_gate','tau']),out/'policy_summary.csv');save(summarize(fixedrows,keys+['mode','selection']),out/'fixed_summary.csv');save(summarize(matchedrows,keys+['order','width_gate','tau','policy']),out/'matched_summary.csv')
 ss=[];z=pd.DataFrame(scenarios)
 for key,g in z.groupby(['cohort','protocol','target','record_rule','fraction','mode','epsilon'],sort=True):
  ss.append(dict(zip(['cohort','protocol','target','record_rule','fraction','mode','epsilon'],key))|dict(batches=len(g),informative_batches=int(g.informative.sum()),strict_batches=int(g.strict.sum()),strict_informative=int((g.strict&g.informative).sum()),slots=int(g.slots.sum()),regret_W_slot=float(np.average(g.regret,weights=g.slots)),bound_W_slot=float(np.average(g.bound,weights=g.slots)),joint_batches=int(g.joint.sum()),covered_units=int(g.covered.sum()),modules=int(g.modules.sum())))
 save(ss,out/'uniform_summary.csv')
 fixed=pd.DataFrame(fixedrows);p=fixed[(fixed.cohort=='all_461')&(fixed.target=='current_raw_W')&(fixed.record_rule=='first')&(fixed.fraction==.2)&(fixed.radius=='max')&(fixed.selection=='midpoint')]
 for (pr,mode),g in p.groupby(['protocol','mode']):
  am={'metadata':'metadata','low':'fusion_low','high':'fusion_high','pair':'fusion_pair'}[mode];old=ref_arch[(ref_arch.task=='reference_raw_W')&(ref_arch.protocol==pr)&(ref_arch.model==am)].iloc[0];assert abs(np.average(g.mae,weights=g.modules)-old.MAE_first)<1e-7;QA[f'{pr}_{mode}_archived_regret_difference_W_slot']=float(np.average(g.regret,weights=g.slots)-old.regret_W_per_slot)
 QA.update(input_sha256={p.name:sha(p) for p in sorted(I.iterdir()) if p.is_file()},versions=dict(python=sys.version.split()[0],numpy=np.__version__,pandas=pd.__version__,sklearn=sklearn.__version__),rows={x.name:sum(1 for _ in x.open())-1 for x in sorted(out.glob('*.csv'))},primary_only=primary_only)
 (out/'QA.json').write_text(json.dumps(QA,indent=2)+'\n');print(json.dumps(QA,indent=2))
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--out',type=Path,default=P/'results');p.add_argument('--primary-only',action='store_true');a=p.parse_args();run(a.out,a.primary_only)
