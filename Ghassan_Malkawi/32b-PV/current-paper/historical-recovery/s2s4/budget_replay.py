#!/usr/bin/env python3
"""Independent reconstruction of S4's low-reference envelope and access policies.
First-view choices averaged exactly by enumerating all 2**n possibilities per roster.
Priority ties resolved by physical pair index, fixed before scoring. No outcome tuning.
"""
import argparse,json,itertools
from pathlib import Path
import numpy as np,pandas as pd
from reconstruct import fit,weights,sha

def main(inp,out):
 D=pd.read_csv(inp/'data.csv');X=np.load(inp/'R185_PRIVATE_EL_features_719x44.npy.bin').astype(float);z=-X[:,1];U=(D.module_type.astype(str)+'|'+D.module_instance.astype(str)).to_numpy();p=D.pressure.to_numpy(float);nom=D.nominal_power.to_numpy(float);y=100*(D.peak_power/D.nominal_power).to_numpy(float)
 groups=[f'T1|{g}' for g in range(10)];pairs=[]
 for (g,pr,exc),rows in D.assign(unit=U).groupby(['unit','pressure','excitation_class'],sort=False):
  if g in groups and len(rows)==2:pairs.append(sorted(rows.index))
 P=np.array(pairs,int);G=U[P[:,0]];pr=p[P[:,0]];Y=y[P];Zp=np.c_[pr,pr**2,pr**3,nom[P[:,0]]];bm=z[P].mean(1)
 ros=pd.read_csv(out/'pair_rosters.csv');A=pd.read_csv(out/'assignment_pairs.csv');Th=pd.read_csv(out/'threshold_pairs.csv');Th=Th[(Th.alpha==10)&(Th.kind=='low')];assert len(P)==232 and len(ros)==100 and len(A)==len(Th)==527
 ro=[(r.unit,r.rep,np.array(json.loads(r.test_pair_indices)),np.array(json.loads(r.anchor_pair_indices))) for r in ros.itertuples()];env={};inner_rows=[]
 for g in groups:
  er=[]
  for inner in groups:
   if inner==g:continue
   f=fit(Zp,bm,np.flatnonzero((G!=g)&(G!=inner)),10)
   for u,rep,t,a in ro:
    if u!=inner:continue
    th=f[t]+bm[a[0]]-f[a[0]];res=bm[t]-th;er.extend(res.tolist())
    for k,v in zip(t,res):inner_rows.append((g,inner,rep,k,v))
  env[g]=(min(er),max(er))
 assert len(inner_rows)==4743
 pd.DataFrame(inner_rows,columns=['outer_module','inner_module','rep','pair','signed_mean_residual']).to_csv(out/'envelope_inner_residuals.csv',index=False)
 R=[];B=[];unsafe=0;enumerated=0
 for g,rep,t,a in ro:
  x=A[(A.unit==g)&(A.rep==rep)].set_index('pair').loc[t];v=Th[(Th.unit==g)&(Th.rep==rep)].set_index('pair').loc[t];tt=v.threshold.to_numpy();lo=tt+env[g][0];hi=tt+env[g][1];zz=z[P[t]];safe=(zz<lo[:,None])|(zz>hi[:,None]);covered=(bm[t]>=lo)&(bm[t]<=hi);nz=x.rhat.to_numpy()>0;rh=x.rhat.to_numpy();mh=x.mhat.to_numpy();ytrue=Y[t];pred=np.c_[mh-rh,mh+rh];rev=pred[:,::-1];paired=(zz[:,1]>zz[:,0]);pp=np.where(paired[:,None],pred,rev);ep=abs(pp-ytrue).mean(1)
  assert np.max(abs(ep-x.el_mae.to_numpy()))<1e-10
  # First-view rank orientation as the sole test-time descriptor. Safe decisions compare to envelope.
  orient_low=np.c_[zz[:,0]<tt,zz[:,1]>tt];orient_safe=np.c_[zz[:,0]<lo,zz[:,1]>hi];unsafe+=int(np.sum(safe & (orient_safe!=paired[:,None])))
  E=np.empty_like(zz);H=np.empty_like(zz);mid=abs(mh[:,None]-ytrue).mean(1)
  for i in range(2):
   pred1=np.where(orient_low[:,i,None],pred,rev);E[:,i]=abs(pred1-ytrue).mean(1)
   ps=np.where(orient_safe[:,i,None],pred,rev);H[:,i]=abs(ps-ytrue).mean(1)
  assert np.max(abs(E.mean(1)-v.mean_mae.to_numpy()))<1e-10
  for i,k in enumerate(t):R.append(dict(unit=g,rep=rep,pair=int(k),lower=lo[i],upper=hi[i],actual_mean=bm[k],covered=bool(covered[i]),safe_first=bool(safe[i,0]),safe_second=bool(safe[i,1]),zero_radius=not nz[i]))
  n=int(nz.sum());nfull=len(t);firstcost=n+2*int(n>0);fullcost=2*n;conservativecost=firstcost+float((~safe[nz]).sum())/2
  B.append(dict(unit=g,rep=rep,method='low_reference',extra=0,accesses=firstcost,mae=E.mean()))
  B.append(dict(unit=g,rep=rep,method='full_pair',extra=0,accesses=fullcost,mae=ep.mean()))
  conservativeE=np.where(safe,H,ep[:,None]);assert np.max(abs(conservativeE-ep[:,None]))<1e-10
  B.append(dict(unit=g,rep=rep,method='query_all_ambiguous',extra=0,accesses=conservativecost,mae=conservativeE.mean()))
  # Fixed budgets: rank all positive-radius candidates by the declared priority.
  I=np.flatnonzero(nz);choices=np.array(list(itertools.product([0,1],repeat=n)),int).reshape(-1,n) if n else np.zeros((1,0),int);enumerated+=len(choices)
  for k in [1,2]:
   K=min(k,n);base_total=E[~nz].mean(1).sum();uniform=(base_total+float(E[nz].mean(1).sum())+(K/n*float((ep[nz]-E[nz].mean(1)).sum()) if n else 0))/nfull
   B.append(dict(unit=g,rep=rep,method='uniform',extra=k,accesses=firstcost+K,mae=uniform))
   for method in ['radius','envelope_radius','threshold_margin','envelope_radius_hedge']:
    costs=[]
    for ch in choices:
     ee=E[I,ch].copy();amb=~safe[I,ch];margin=abs(zz[I,ch]-tt[I]);
     if method=='radius':order=np.lexsort((t[I],-rh[I]))
     elif method=='threshold_margin':order=np.lexsort((t[I],margin))
     else:order=np.lexsort((t[I],-rh[I],-amb.astype(int)))
     if method=='envelope_radius_hedge':ee=np.where(amb,mid[I],H[I,ch])
     if method=='envelope_radius':ee=np.where(amb,ee,H[I,ch])
     ee[order[:K]]=ep[I[order[:K]]]
     costs.append((base_total+ee.sum())/nfull)
    B.append(dict(unit=g,rep=rep,method=method,extra=k,accesses=firstcost+K,mae=float(np.mean(costs))))
 e=pd.DataFrame(R);b=pd.DataFrame(B);e.to_csv(out/'envelope_outer.csv',index=False);b.to_csv(out/'access_rosters.csv',index=False);agg=b.groupby(['method','extra']).agg(accesses=('accesses','sum'),mae=('mae','mean')).reset_index();agg.to_csv(out/'access_summary.csv',index=False)
 qa={'inner_residuals':len(inner_rows),'outer_pair_appearances':len(e),'covered':int(e.covered.sum()),'safe_views':int(e.safe_first.sum()+e.safe_second.sum()),'safe_view_order_discrepancies':unsafe,'noncoverage_modules':int(e.loc[~e.covered,'unit'].nunique()),'pruned_first_view_choice_configurations':enumerated,'zero_radius':int(e.zero_radius.sum()),'unpruned_query_all_accesses':float(527+200+(1054-e.safe_first.sum()-e.safe_second.sum())/2),'envelope_fits':90,'scope':'Independent reconstruction from R238 S4; access policies retrospective; min/max residual envelope not calibrated guarantee.'}
 (out/'budget_QA.json').write_text(json.dumps(qa,indent=2)+'\n');print(json.dumps(qa,indent=2));print(agg.to_string(index=False))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--inputs',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args();main(a.inputs,a.out)
