#!/usr/bin/env python3
"""New independent reconstruction of R238 S2–S4 scoped to recovered R186 rosters.
Not recovered R192–R216 code. No tuning against historical outcomes. Use exact original
R185 float32 descriptors cast to float64 as in R190/R191. All result records private.
"""
import argparse, hashlib, itertools, json, math
from pathlib import Path
import numpy as np
import pandas as pd
from sklearn.linear_model import Ridge
from sklearn.preprocessing import StandardScaler

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def fit(X,Y,ids,alpha=10):
 s=StandardScaler().fit(X[ids]); m=Ridge(alpha=alpha).fit(s.transform(X[ids]),Y[ids]);return m.predict(s.transform(X))
def normal_fit(X,Y,ids,alpha=10):
 A=X[ids]; mu=A.mean(0); sd=A.std(0);sd[sd==0]=1.;A=(A-mu)/sd;Z=(X-mu)/sd; ym=Y[ids].mean(0);am=A.mean(0);Ac=A-am
 return (Z-am)@np.linalg.solve(Ac.T@Ac+alpha*np.eye(Ac.shape[1]),Ac.T@(Y[ids]-ym))+ym

def weights(p,a):
 w=1/(np.abs(p[:,None]-a[None,:])+.02);return w/w.sum(1,keepdims=True)

def main(inp,out):
 out.mkdir(parents=True,exist_ok=True)
 paths=[inp/'data.csv',inp/'R185_PRIVATE_EL_features_719x44.npy.bin',inp/'R186_PRIVATE_pressure_heldout_rosters.json']
 assert sha(paths[0])=='69d0ad11f6a0667d85dfef622a1f3ac67a7d6da908131d09c505ca5fcaccfa90';assert sha(paths[1])=='48693eca9a4565876cce982a421b7c716381e7a89dcfb32be2100e917ff41347';assert sha(paths[2])=='ee1a41cc3de31f1393f2bf451e95a23a8c3539c50da55f03cc9414546c1f6f54'
 D=pd.read_csv(paths[0]);X=np.load(paths[1]).astype(float);R=json.loads(paths[2].read_text());U=(D.module_type.astype(str)+'|'+D.module_instance.astype(str)).to_numpy();p=D.pressure.to_numpy(float);y=100*(D.peak_power/D.nominal_power).to_numpy(float);nom=D.nominal_power.to_numpy(float)
 assert X.shape==(719,44) and len(R)==100 and D['Unnamed: 0'].tolist()==list(range(719))
 groups=[f'T1|{g}' for g in range(10)];q=np.zeros(len(D),int);pairs=[]
 for (g,pr,exc),rows in D.assign(unit=U).groupby(['unit','pressure','excitation_class'],sort=False):
  if g not in groups:continue
  ids=sorted(rows.index)
  if len(ids)==2:q[ids[1]]=1;pairs.append(ids)
  elif len(ids)==1:q[ids[0]]=int(np.isclose(pr,0))
  else:raise AssertionError('unexpected pair size')
 P=np.array(pairs,int);a0,b0=P.T;G=U[a0];pr=p[a0];assert len(P)==232 and np.array_equal(p[a0],p[b0]) and np.array_equal(U[a0],U[b0]);assert np.array_equal(nom[a0],nom[b0])
 Y=y[P];M=Y.mean(1);RR=np.abs(Y[:,1]-Y[:,0])/2;T=np.c_[M,RR];DX=X[b0]-X[a0];xm=(X[a0]+X[b0])/2;Zp=np.c_[pr,pr**2,pr**3,nom[a0]];Ze=np.c_[xm,abs(DX)];Zc=np.c_[Zp,Ze];z=-X[:,1];bm=z[P].mean(1)
 C=np.column_stack([*((D.module_type.to_numpy()==t).astype(float) for t in ['T1','T2','T3']),*((D.excitation_class.to_numpy()==e).astype(float) for e in ['high','low']),nom]);
 def phi(q):return np.c_[C,p,p*p,p**3,q,q*p,q*p*p,q*p**3]
 phi0=phi(q);phi1=phi(1-q)
 # select source-order proxy exactly as R191 and electrical orientation exactly as S3.
 qp=q.copy(); choices=[];el_orient={};F={};endpoint={};threshold={};indep=[]
 for g in groups:
  tr=np.flatnonzero(G!=g);te=np.flatnonzero(G==g); d=DX[tr]; pos=(d>0).sum(0);neg=(d<0).sum(0);j=int(np.argmax(np.maximum(pos,neg)));sgn=1 if pos[j]>neg[j] else -1;ok=DX[te,j]*sgn>0;qp[P[te,0]]=~ok;qp[P[te,1]]=ok;choices.append((g,j,sgn,int(ok.sum()),len(te)))
  diff=Y[tr,1]-Y[tr,0];s=DX[tr]*diff[:,None];gap=abs(diff)[:,None];loss=np.sum(gap*np.where(s==0,.5,s<0),axis=0);lossn=np.sum(gap*np.where(s==0,.5,s>0),axis=0);idx=int(np.argmin(np.r_[loss,lossn]));el_orient[g]=(idx%44,1 if idx<44 else -1)
  cold=np.flatnonzero(U!=g);fpoly=fit(phi0,y,cold);scl=StandardScaler().fit(phi0[cold]);model=Ridge(alpha=10).fit(scl.transform(phi0[cold]),y[cold]);fpolyflip=model.predict(scl.transform(phi1));fel=fit(X,y,cold);F[g]={'poly':np.c_[fpoly,fpolyflip],'EL':np.c_[fel,fel]};indep.append(float(np.max(abs(fpoly-normal_fit(phi0,y,cold)))));indep.append(float(np.max(abs(fel-normal_fit(X,y,cold)))))
  for alpha in [1,10,100]:
   threshold[g,alpha]=fit(Zp,bm,tr,alpha)
   for name,Z in [('pressure',Zp),('EL',Ze),('pressure+EL',Zc)]:
    pred=fit(Z,T,tr,alpha);endpoint[g,alpha,name]=pred;indep.append(float(np.max(abs(pred-normal_fit(Z,T,tr,alpha)))))
 phase_rows=[];swap_rows=[];end_rows=[];assignment=[];threshold_rows=[];roster_rows=[];all_idx=set(range(len(D)));max_enum=0.;enum_count=0;max_invariance=0.;max_overlap=0.;max_squared=0.;test_keys=set();anchor_swap_count=0;target_swap_count=0;zero_all=0
 for ro in R:
  g=ro['unit'];rep=ro['rep'];test=set(ro['test']);history=set(ro['full']) & set(np.flatnonzero(U==g));testp=np.array([i for i,v in enumerate(P) if G[i]==g and set(v)<=test]);eligible=sorted([i for i,v in enumerate(P) if G[i]==g and set(v)<=history],key=lambda i:pr[i]);anchors=np.array([eligible[0],eligible[-1]]);a=P[anchors];t=P[testp];assert len(t)>0 and len(eligible)>=2 and len(set(p[t.ravel()])&set(p[a.ravel()]))==0 and set(ro['purge'])==all_idx-set(np.flatnonzero(U==g));assert set(t.ravel())<=test and set(a.ravel()).isdisjoint(test)
  W=weights(pr[testp],pr[anchors]);assert np.allclose(W.sum(1),1)
  test_keys.update(testp.tolist());roster_rows.append(dict(unit=g,rep=rep,test_pair_indices=json.dumps(testp.tolist()),anchor_pair_indices=json.dumps(anchors.tolist()),n_pairs=len(t)))
  target_flip=qp[t[:,0]]!=q[t[:,0]]; anchor_flip=qp[a[:,0]]!=q[a[:,0]]; target_swap_count+=int(target_flip.sum());anchor_swap_count+=int(anchor_flip[0]);assert not anchor_flip[1]
  def phase_predict(model,tf,af):
   # Each row stays associated with its image; flip only source-order proxy.
   qtest=np.tile([0,1],(len(t),1))^np.asarray(tf,int)[:,None]; qa=np.tile([0,1],(2,1))^np.asarray(af,int)[:,None]
   ff=F[g][model]; ft=ff[t,np.broadcast_to(np.asarray(tf,int)[:,None],t.shape)];fa=ff[a,np.broadcast_to(np.asarray(af,int)[:,None],a.shape)]
   res=y[a]-fa;res_by_q=np.take_along_axis(res,np.argsort(qa,axis=1),axis=1);res_cal=W@res_by_q
   return ft+np.take_along_axis(res_cal,qtest,axis=1)
  for model in ['poly','EL']:
   for tl,tf in [('source',np.zeros(len(t),bool)),('image',target_flip)]:
    for al,af in [('source',np.zeros(2,bool)),('image',anchor_flip)]:
     zhat=phase_predict(model,tf,af);phase_rows.append(dict(unit=g,rep=rep,model=model,target=tl,anchor=al,mae=np.abs(zhat-y[t]).mean(),n_pairs=len(t)))
   patterns=[]
   base=phase_predict(model,np.zeros(len(t),bool),np.zeros(2,bool))
   for bits in itertools.product([False,True],repeat=2):
    v0=phase_predict(model,np.zeros(len(t),bool),bits);v1=phase_predict(model,np.ones(len(t),bool),bits);e0=np.abs(v0-y[t]).mean(1);e1=np.abs(v1-y[t]).mean(1)
    # anchor-only mean invariant; signed gap changes by -2 weighted anchor residual gap (poly y gap includes cold phase swap).
    max_invariance=max(max_invariance,float(np.max(abs(v0.mean(1)-base.mean(1)))))
    patterns.append((sum(bits),e0,e1))
   for B in [0,1,2]:
    for K in [0,1,2,'all']:
     k=len(t) if K=='all' else min(K,len(t));vs=[];es=[]
     for b,e0,e1 in patterns:
      if b>B:continue
      d=e1-e0;vs.append((e0.sum()+np.sort(np.maximum(0,d))[-k:].sum() if k else e0.sum())/len(t))
      vals=[]
      for j in range(k+1):
       for s in itertools.combinations(range(len(t)),j):vals.append((e0.sum()+d[list(s)].sum())/len(t));enum_count+=1
      es.append(max(vals))
     v=max(vs);e=max(es);max_enum=max(max_enum,abs(v-e));swap_rows.append(dict(unit=g,rep=rep,model=model,anchor_budget=B,target_budget=K,worst_mae=v,enumerated=e))
  for alpha in [1,10,100]:
   for name in ['pressure','EL','pressure+EL']:
    cold=endpoint[g,alpha,name];h=cold[testp]+W@(T[anchors]-cold[anchors]);h[:,1]=np.maximum(h[:,1],0);lo=h[:,0]-h[:,1];hi=h[:,0]+h[:,1];yt=Y[testp];ytlo=yt.min(1);ythi=yt.max(1);mae=(abs(lo-ytlo)+abs(hi-ythi))/2
    end_rows.append(dict(unit=g,rep=rep,alpha=alpha,model=name,mae=mae.mean(),low_mae=abs(lo-ytlo).mean(),high_mae=abs(hi-ythi).mean()))
    if name!='pressure' or alpha!=10:continue
    upper_second=yt[:,1]>yt[:,0];j,sign=el_orient[g];z_order=DX[testp,j]*sign>0;assert not np.any(DX[testp,j]==0)
    sortedp=np.c_[lo,hi];rev=sortedp[:,::-1];pred=np.where(z_order[:,None],sortedp,rev);sourcep=sortedp;oracle=np.where(upper_second[:,None],sortedp,rev);wrong=np.where(upper_second[:,None],rev,sortedp);C1=abs(oracle-yt).mean(1);W1=abs(wrong-yt).mean(1);C2=((oracle-yt)**2).mean(1);W2=((wrong-yt)**2).mean(1);overlap=np.maximum(0,np.minimum(hi,ythi)-np.maximum(lo,ytlo));max_overlap=max(max_overlap,float(np.max(abs(W1-C1-overlap))));max_squared=max(max_squared,float(np.max(abs(W2-C2-4*h[:,1]*RR[testp]))));zero_all+=int(np.all(h[:,1]==0))
    for i,k in enumerate(testp):assignment.append(dict(unit=g,rep=rep,pair=int(k),first=int(t[i,0]),second=int(t[i,1]),mhat=h[i,0],rhat=h[i,1],true_m=M[k],true_r=RR[k],oracle_mae=C1[i],reverse_mae=W1[i],overlap=overlap[i],oracle_mse=C2[i],reverse_mse=W2[i],el_mae=abs(pred[i]-yt[i]).mean(),el_mse=((pred[i]-yt[i])**2).mean(),source_mae=abs(sourcep[i]-yt[i]).mean(),source_mse=((sourcep[i]-yt[i])**2).mean(),mid_mae=abs(h[i,0]-yt[i]).mean(),el_correct=bool(z_order[i]==upper_second[i]),source_correct=bool(upper_second[i])))
    for beta in [1,10,100]:
     f=threshold[g,beta];res=bm[anchors]-f[anchors];tvals={'cold':f[testp],'low':f[testp]+res[0],'high':f[testp]+res[1],'both':f[testp]+W@res,'raw_low':np.repeat(bm[anchors[0]],len(t)),'raw_high':np.repeat(bm[anchors[1]],len(t)),'raw_both':W@bm[anchors]}
     for kind,tt in tvals.items():
      # two first-view choices averaged, assign complementary endpoint. Separate tie policy (no exact ties observed for primary).
      zz=z[t];ties=zz==tt[:,None];firsthigh=zz[:,0]>tt;secondhigh=zz[:,1]>tt;vfirst=np.where(firsthigh[:,None],rev,sortedp);vsecond=np.where(secondhigh[:,None],sortedp,rev);vfirst[ties[:,0]]=h[ties[:,0],0,None];vsecond[ties[:,1]]=h[ties[:,1],0,None];e1=abs(vfirst-yt).mean(1);e2=abs(vsecond-yt).mean(1);bracket=(zz.min(1)<tt)&(tt<zz.max(1))
      for i,k in enumerate(testp):threshold_rows.append(dict(unit=g,rep=rep,pair=int(k),alpha=beta,kind=kind,threshold=tt[i],mean_mae=(e1[i]+e2[i])/2,bracketed=bool(bracket[i]),tie_count=int(ties[i].sum()),zero_radius=bool(h[i,1]==0)))
  # reference-only comparators, alpha independent
  for name,h in [('reference_IDW',W@T[anchors]),('reference_linear',np.c_[np.interp(pr[testp],pr[anchors],T[anchors,0]),np.interp(pr[testp],pr[anchors],T[anchors,1])])]:
   lo=h[:,0]-h[:,1];hi=h[:,0]+h[:,1];yt=Y[testp];end_rows.append(dict(unit=g,rep=rep,alpha=10,model=name,mae=(abs(lo-yt.min(1))+abs(hi-yt.max(1))).mean()/2,low_mae=abs(lo-yt.min(1)).mean(),high_mae=abs(hi-yt.max(1)).mean()))
 assert len(assignment)==527 and len(test_keys)==210 and len(swap_rows)==2400
 ph=pd.DataFrame(phase_rows);sw=pd.DataFrame(swap_rows);en=pd.DataFrame(end_rows);ass=pd.DataFrame(assignment);th=pd.DataFrame(threshold_rows);ros=pd.DataFrame(roster_rows)
 for name,tab in [('phase_factorial',ph),('swap_budgets',sw),('endpoint_metrics',en),('assignment_pairs',ass),('threshold_pairs',th),('pair_rosters',ros)]:tab.to_csv(out/(name+'.csv'),index=False)
 agg=ass.groupby(['unit','rep']).mean(numeric_only=True).mean();qa={'source_hashes':{p.name:sha(p) for p in paths},'modules':10,'rosters':100,'all_pairs':232,'test_pair_appearances':len(ass),'distinct_test_pairs':len(test_keys),'source_proxy_choices':choices,'electrical_order_feature_choices':el_orient,'test_proxy_swaps':target_swap_count,'low_reference_proxy_swaps':anchor_swap_count,'max_normal_equation_diff':max(indep),'normal_equation_model_checks':len(indep),'swap_cells':len(sw),'enumerated_candidates':enum_count,'max_swap_enumeration_difference':max_enum,'max_anchor_mean_invariance_difference':max_invariance,'max_overlap_identity_difference':max_overlap,'max_squared_identity_difference':max_squared,'el_correct':int(ass.el_correct.sum()),'el_wrong_positive_overlap':int((~ass.el_correct & (ass.overlap>1e-12)).sum()),'positive_overlap':int((ass.overlap>1e-12).sum()),'el_wrong_positive_squared':int((~ass.el_correct & (ass.reverse_mse-ass.oracle_mse>1e-12)).sum()),'zero_radius':int((ass.rhat==0).sum()),'zero_radius_distinct':int(ass.loc[ass.rhat==0,'pair'].nunique()),'zero_radius_rosters':zero_all,'assignment_roster_mean':{k:float(agg[k]) for k in ['oracle_mae','el_mae','source_mae','mid_mae','oracle_mse','el_mse','source_mse']}}
 (out/'QA.json').write_text(json.dumps(qa,indent=2)+'\n')
 ph.groupby(['model','target','anchor']).mae.mean().to_csv(out/'phase_summary.csv');sw.groupby(['model','anchor_budget','target_budget']).worst_mae.mean().to_csv(out/'swap_summary.csv');en.groupby(['model','alpha'])[['mae','low_mae','high_mae']].mean().to_csv(out/'endpoint_summary.csv');th.groupby(['alpha','kind','unit','rep']).mean(numeric_only=True).groupby(['alpha','kind']).mean_mae.mean().to_csv(out/'threshold_summary.csv')
 print(json.dumps(qa,indent=2));print(ph.groupby(['model','target','anchor']).mae.mean());print(sw.groupby(['model','anchor_budget','target_budget']).worst_mae.mean());print(en.groupby(['model','alpha']).mae.mean());print(th.groupby(['alpha','kind','unit','rep']).mean(numeric_only=True).groupby(['alpha','kind']).mean_mae.mean()); print('threshold counts',th[th.alpha==10].groupby('kind')[['bracketed','tie_count']].sum())

if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--inputs',type=Path,required=True);ap.add_argument('--out',type=Path,required=True);a=ap.parse_args();main(a.inputs,a.out)
