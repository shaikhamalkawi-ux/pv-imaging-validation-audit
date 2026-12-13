#!/usr/bin/env python3
"""Conditional coupled interval assignment; original project code, private parent input."""
from pathlib import Path
from itertools import product, permutations, combinations_with_replacement
from functools import lru_cache
import argparse, csv, hashlib, json, time, zipfile, io, sys
import numpy as np
import scipy
from scipy.optimize import linear_sum_assignment

PARENT_SHA='1dfdbbd21ab73298db327d531836f02cbb25fdec137f7fa84b467a4ea93af87a'
PARENT_NAME='32b_PV_R256_GATE_ELPVPower_S2_S4_Reconstruction_20261208.zip'
RADII=[0,0.05,0.1,0.25,0.5,1,2,4,8]

def loss(x,p,k):
    d=np.abs(np.asarray(x)-np.asarray(p))
    return d if k==1 else d*d

def worst(l,u,p,perm,k,independent=False):
    """Return SUM regret and adverse comparator permutation. Coupled model returns attaining y."""
    l,u,p=np.asarray(l),np.asarray(u),np.asarray(p); n=len(p); j=np.asarray(perm); x=p[j]; ix=np.arange(n)
    a=loss(l[:,None],p[None,:],k); b=loss(u[:,None],p[None,:],k)
    da=a[ix,j,None]-a; db=b[ix,j,None]-b
    if independent:
        lo=loss(np.clip(p[None,:],l[:,None],u[:,None]),p[None,:],k)
        w=np.maximum(a[ix,j],b[ix,j])[:,None]-lo
        w[ix,j]=0
    else:
        w=np.maximum(da,db)
    r,c=linear_sum_assignment(w,maximize=True)
    assert np.array_equal(r,ix)
    val=w[r,c].sum().item()
    y=np.where(da[r,c]>=db[r,c],l,u)
    return val,c,y

def zero_pairwise(l,u,p,perm,k):
    z=p[np.asarray(perm)]
    for i in range(len(z)):
        for j in range(len(z)):
            if z[i]>=z[j]: continue
            if k==2 and u[i]>l[j]: return False
            if k==1 and min(u[i],z[j])>max(l[j],z[i]): return False
    return True

@lru_cache(None)
def perms(n):
    return np.array(list(permutations(range(n))),dtype=int)
@lru_cache(None)
def bits(n):
    return np.array(list(product([0,1],repeat=n)),dtype=int)

def direct_all(l,u,p,k,interior=False):
    """Independent oracle = sorted matching, evaluate *all* assignments and scenarios."""
    n=len(p); ps=perms(n); pred=p[ps]
    y=l[None,:]+bits(n)*(u-l)[None,:]
    if interior:
        # doubled integer units: vertices and coordinate midpoints; no floating arithmetic
        y2=2*l[None,:]+np.array(list(product([0,1,2],repeat=n)))*(u-l)[None,:]
        p2=2*p
        val=loss(y2[:,None,:],p2[ps][None,:,:],k).sum(axis=2)-loss(np.sort(y2,axis=1),p2,k).sum(axis=1)[:,None]
        return val.max(axis=0),len(y2)
    val=loss(y[:,None,:],pred[None,:,:],k).sum(axis=2)-loss(np.sort(y,axis=1),p,k).sum(axis=1)[:,None]
    return val.max(axis=0),len(y)

def dump_json(p,x): p.write_text(json.dumps(x,indent=2,sort_keys=True,allow_nan=False)+'\n')
def write_csv(p,rows):
    with p.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader();w.writerows(rows)

def synthetic(out):
    rng=np.random.default_rng(20261208); count={k:0 for k in ['instances','assignment_loss_checks','vertex_assignment_loss_evaluations','interior_assignment_loss_evaluations','witness_checks','zero_criterion_checks','independent_cost_comparator_checks','independent_cost_strict','independent_cost_false_nonzero','exchange_checks','ordered_minimax_checks','partial_order_minimax_checks','midpoint_suboptimal_l1','midpoint_suboptimal_l2','order_uncertain_zero_l1_nonzero_l2']}; by=[]; examples={};
    types=list(combinations_with_replacement(range(3),2))
    def cases(n):
        if n<=3:
            for pairs in product(types,repeat=n):
                for p in combinations_with_replacement(range(3),n):
                    yield np.array([a for a,b in pairs]),np.array([b for a,b in pairs]),np.array(p)
        else:
            for _ in range(96):
                ab=np.sort(rng.integers(-8,9,size=(2,n)),axis=0)
                yield ab[0],ab[1],np.sort(rng.integers(-7,8,size=n))
    for n in [2,3,4,5]:
        before=count.copy()
        ps=perms(n); look={tuple(p):i for i,p in enumerate(ps)}
        for l,u,p in cases(n):
            count['instances']+=1
            ordered=np.lexsort((np.arange(n),u,l)); total=bool(np.all(np.diff(u[ordered])>=0)); rank=np.empty(n,int);rank[ordered]=np.arange(n)
            mid=np.empty(n,int);mid[np.lexsort((np.arange(n),l+u))]=np.arange(n)
            constraints=[(i,j) for i in range(n) for j in range(n) if rank[i]<rank[j] and l[i]<=l[j] and u[i]<=u[j]]
            respect=np.ones(len(ps),bool)
            for i,j in constraints: respect &= ps[:,i]<=ps[:,j]
            for k in [1,2]:
                d,nv=direct_all(l,u,p,k); count['vertex_assignment_loss_evaluations']+=nv*len(ps)
                assert np.all(d>=0)
                if n<=3:
                    inner,ni=direct_all(l,u,p,k,True);assert np.array_equal(inner,d*(2**k));count['interior_assignment_loss_evaluations']+=ni*len(ps)
                opt=d.min();assert np.min(d[respect])==opt;count['partial_order_minimax_checks']+=1
                if total: assert d[look[tuple(rank)]]==opt;count['ordered_minimax_checks']+=1
                midval=d[look[tuple(mid)]]
                if midval>opt:
                    count[f'midpoint_suboptimal_l{k}']+=1
                    if f'l{k}_midpoint' not in examples: examples[f'l{k}_midpoint']={'lower':l.tolist(),'upper':u.tolist(),'forecast':p.tolist(),'midpoint_assignment':mid.tolist(),'midpoint_sum_regret':int(midval),'optimal_assignment':ps[np.argmin(d)].tolist(),'optimal_sum_regret':int(opt)}
                for a,perm in enumerate(ps):
                    w,c,y=worst(l,u,p,perm,k); assert w==d[a]; count['assignment_loss_checks']+=1
                    # Witness comparator must be an oracle and yield entire max regret.
                    v=loss(y,p[perm],k).sum()-loss(np.sort(y),p,k).sum()
                    assert v==w and loss(y,p[c],k).sum()==loss(np.sort(y),p,k).sum();count['witness_checks']+=1
                    assert zero_pairwise(l,u,p,perm,k)==(w==0);count['zero_criterion_checks']+=1
                    w_ind,_,_=worst(l,u,p,perm,k,True); assert w_ind>=w;count['independent_cost_comparator_checks']+=1
                    count['independent_cost_strict']+=int(w_ind>w); count['independent_cost_false_nonzero']+=int(w==0 and w_ind>0)
                    if w==0 and w_ind>0 and 'independent_cost_false_nonzero' not in examples: examples['independent_cost_false_nonzero']={'loss':k,'lower':l.tolist(),'upper':u.tolist(),'forecast':p.tolist(),'assignment':perm.tolist(),'coupled_sum':w,'independent_sum':w_ind}
                    for i,j in constraints:
                        if perm[i]>perm[j]:
                            corrected=perm.copy();corrected[i],corrected[j]=corrected[j],corrected[i]
                            assert d[look[tuple(corrected)]]<=d[a];count['exchange_checks']+=1
                    if k==1 and w==0 and not zero_pairwise(l,u,p,perm,2):
                        count['order_uncertain_zero_l1_nonzero_l2']+=1
                        if 'zero_l1_nonzero_l2' not in examples:
                            examples['zero_l1_nonzero_l2']={'lower':l.tolist(),'upper':u.tolist(),'forecast':p.tolist(),'assignment':perm.tolist(),'l1_sum':w,'l2_sum':worst(l,u,p,perm,2)[0]}
        by.append({'n':n,**{k:count[k]-before[k] for k in count}})
    # Explicit unequal-width midpoint counterexample from proof development; not part of random counts.
    l=np.array([-10,0.2]);u=np.array([2,0.2]);p=np.array([0,1]);
    w=[worst(l,u,p,perm,1)[0]/2 for perm in [[0,1],[1,0]]];assert np.allclose(w,[0.8,0.2]);examples['nested_pair_l1_mean']={'lower':l.tolist(),'upper':u.tolist(),'forecast':p.tolist(),'midpoint_order_mean_regret':w[0],'other_mean_regret':w[1]}
    # Fixed assignment, no factorial enumeration. Verify independent direct attaining witness.
    large=[]
    for n in [10,25,50,100]:
        ab=np.sort(rng.integers(-50,101,size=(2,n)),axis=0);l,u=ab; p=np.sort(rng.integers(-50,101,size=n)); perm=rng.permutation(n)
        for k in [1,2]:
            w,c,y=worst(l,u,p,perm,k);assert loss(y,p[perm],k).sum()-loss(np.sort(y),p,k).sum()==w
            large.append({'n':n,'loss':'MAE' if k==1 else 'MSE','sum_regret':w,'mean_regret':w/n,'witness_match':True})
    write_csv(out/'synthetic_checks.csv',by);write_csv(out/'large_fixed_assignment.csv',large);dump_json(out/'counterexamples.json',examples);dump_json(out/'synthetic_QA.json',{'status':'PASS','counts':count,'large_fixed_assignment_checks':len(large),'seed':20261208})
    return count

def historical(parent,out):
    import pandas as pd
    assert hashlib.sha256(parent.read_bytes()).hexdigest()==PARENT_SHA
    with zipfile.ZipFile(parent) as z:
        assert z.testzip() is None
        d=pd.read_csv(io.BytesIO(z.read('results/assignment_pairs.csv')))
    assert len(d)==527 and d[['unit','rep']].drop_duplicates().shape[0]==100 and d[['unit','pair']].drop_duplicates().shape[0]==210 and d.unit.nunique()==10
    assert (d.true_r>=0).all() and (d.rhat>=0).all()
    summaries=[]; individual=[]; max_diff=0.; nchecks=0;prev=None
    # sorted endpoints assigned to nominal lower/higher measured observations; not a deployable test
    for radius in RADII:
        curr=[]
        for r in d.itertuples(index=False):
            m=float(r.true_m); rr=float(r.true_r); mh=float(r.mhat);rh=float(r.rhat); y=np.array([m-rr,m+rr]);p=np.array([mh-rh,mh+rh]);l=y-radius;u=y+radius
            both=bool(u[0]>l[1] and u[1]>l[0]);
            z1=max(0., min(u[0],p[1])-max(l[1],p[0])); z2=(p[1]-p[0])*max(0.,u[0]-l[1]);
            for k,f in [(1,z1),(2,z2)]:
                a,c,_=worst(l,u,p,[0,1],k);b,_,_=worst(l,u,p,[1,0],k); direct,_=direct_all(l,u,p,k);val=a/2
                err=max(abs(val-f),abs(a-direct[0])/2,abs(b-direct[1])/2);max_diff=max(max_diff,err);assert err<1e-10 and a<=b+1e-10
                assert zero_pairwise(l,u,p,[0,1],k)==(f==0);nchecks+=1
            rec={'radius_pp':radius,'unit':r.unit,'rep':int(r.rep),'pair':int(r.pair),'both_orders_possible':int(both),'positive_forecast_gap':int(p[1]>p[0]),'zero_robust_mae':int(z1==0),'zero_robust_mse':int(z2==0),'ambiguous_order_positive_pred_gap_zero_mae':int(both and p[1]>p[0] and z1==0),'worst_mae_pp':z1,'worst_mse_pp2':z2};curr.append(rec)
        q=pd.DataFrame(curr);individual+=curr
        if prev is not None:
            assert (q.worst_mae_pp.to_numpy()>=prev.worst_mae_pp.to_numpy()-1e-10).all() and (q.worst_mse_pp2.to_numpy()>=prev.worst_mse_pp2.to_numpy()-1e-10).all()
        prev=q
        g=q.groupby(['unit','rep'])[['worst_mae_pp','worst_mse_pp2']].mean()
        summaries.append({'radius_pp':radius,'appearances':len(q),'both_orders_possible':int(q.both_orders_possible.sum()),'positive_forecast_gap':int(q.positive_forecast_gap.sum()),'zero_robust_mae':int(q.zero_robust_mae.sum()),'zero_robust_mse':int(q.zero_robust_mse.sum()),'ambiguous_order_positive_pred_gap_zero_mae':int(q.ambiguous_order_positive_pred_gap_zero_mae.sum()),'mean_worst_mae_pp':float(q.worst_mae_pp.mean()),'mean_worst_mse_pp2':float(q.worst_mse_pp2.mean()),'equal_roster_worst_mae_pp':float(g.worst_mae_pp.mean()),'equal_roster_worst_mse_pp2':float(g.worst_mse_pp2.mean())})
    write_csv(out/'historical_box_sweep.csv',summaries);write_csv(out/'historical_private_appearance_audit.csv',individual)
    dump_json(out/'historical_QA.json',{'status':'PASS_CONDITIONAL_STIPULATED_BOX_ONLY','source_sha256':PARENT_SHA,'appearances':527,'distinct_pairs':210,'modules':10,'rosters':100,'radii_pp':RADII,'per_loss_corner_formula_matching_checks':nchecks,'max_difference':max_diff,'input_role':'Retrospective stipulated common-radius boxes centered on measured sorted endpoints. No real uncertainty admitted. No EL benefit or image-acquisition savings inferred.'})
    return summaries

def main():
    p=argparse.ArgumentParser();p.add_argument('--parent',type=Path,required=True);p.add_argument('--out',type=Path,required=True);args=p.parse_args();args.out.mkdir(parents=True,exist_ok=False);c=synthetic(args.out);h=historical(args.parent,args.out);dump_json(args.out/'environment.json',{'python':sys.version.split()[0],'numpy':np.__version__,'scipy':scipy.__version__,'pandas':__import__('pandas').__version__});print(json.dumps(c,indent=2));print(json.dumps(h,indent=2))
if __name__=='__main__':main()
