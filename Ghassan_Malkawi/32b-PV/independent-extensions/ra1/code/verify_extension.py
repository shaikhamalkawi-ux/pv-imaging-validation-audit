#!/usr/bin/env python3
"""Independent rational radius boundary and original synthetic oracle verification."""
from fractions import Fraction as F
from itertools import product, permutations, combinations_with_replacement
from pathlib import Path
import argparse,json,numpy as np

# None represents +infinity, not an unadmitted negative radius.
def zero_radius(c,z,k):
    vals=[]
    for i,j in product(range(len(c)),repeat=2):
        if z[i]>=z[j]: continue
        q=(c[j]-c[i])/2
        vals.append(q if k==2 else max(q,z[i]-c[i],c[j]-z[j]))
    return min(vals) if vals else None

def pair_radius(c,z,k,t):
    i,j=sorted(range(2),key=lambda q:z[q]);d=z[j]-z[i]
    if d==0 or (k==1 and t>=d):return None
    return ((t/d+c[j]-c[i])/2 if k==2 else max((t+c[j]-c[i])/2,t+z[i]-c[i],t+c[j]-z[j]))

def exact_regret(c,z,r,k):
    """Direct integer corner and permutation enumeration; integer scale for rational inputs."""
    n=len(c);p=tuple(z);worst=F(0)
    # Evaluate all permutations of the fixed prediction multiset directly, not sorted oracle.
    for b in product([-1,1],repeat=n):
        y=tuple(c[i]+b[i]*r for i in range(n))
        vals=[sum(abs(a-b)**k for a,b in zip(y,q)) for q in permutations(p)]
        v=(sum(abs(a-b)**k for a,b in zip(y,p))-min(vals))/n
        worst=max(worst,v)
    return worst

def radius_check():
    checks={'zero_boundary_checks':0,'zero_instances':0,'pair_tolerance_checks':0,'pair_tolerance_instances':0,'empty_zero_sets':0,'unbounded_zero_sets':0,'empty_tolerance_sets':0,'unbounded_tolerance_sets':0}
    for n in [2,3]:
        for c0 in product(range(3),repeat=n):
            c=tuple(map(F,c0))
            for z0 in product(range(3),repeat=n):
                z=tuple(map(F,z0))
                for k in [1,2]:
                    b=zero_radius(c,z,k);checks['zero_instances']+=1
                    checks['empty_zero_sets']+=int(b is not None and b<0);checks['unbounded_zero_sets']+=int(b is None)
                    rs={F(0),F(1,2),F(3),F(5)}
                    if b is not None:rs.update(v for v in [b-F(1,4),b,b+F(1,4)] if v>=0)
                    for r in sorted(rs):
                        assert (exact_regret(c,z,r,k)==0)==(b is None or r<=b),(c,z,k,b,r)
                        checks['zero_boundary_checks']+=1
                    if n==2:
                        for t in [F(0),F(1,4),F(1,2),F(1),F(2)]:
                            b=pair_radius(c,z,k,t);checks['pair_tolerance_instances']+=1
                            checks['empty_tolerance_sets']+=int(b is not None and b<0);checks['unbounded_tolerance_sets']+=int(b is None)
                            rs={F(0),F(1,2),F(3),F(5)}
                            if b is not None:rs.update(v for v in [b-F(1,4),b,b+F(1,4)] if v>=0)
                            for r in sorted(rs):
                                assert (exact_regret(c,z,r,k)<=t)==(b is None or r<=b),(c,z,k,t,b,r)
                                checks['pair_tolerance_checks']+=1
    return checks

def oracle_check():
    rng=np.random.default_rng(20261208);types=list(combinations_with_replacement(range(3),2));checks={'corner_oracle_checks':0,'interior_oracle_checks':0,'distinct_forecast_assignment_checks':0,'distinct_forecast_independent_cost_false_nonzero':0,'distinct_forecast_independent_cost_strict':0}
    # The original protocol's exact design. New independent full permutation min, no scipy matching used.
    for n in [2,3,4,5]:
        pp=np.array(list(permutations(range(n))))
        def cases():
            if n<=3:
                for ab in product(types,repeat=n):
                    for p in combinations_with_replacement(range(3),n):yield np.array([a for a,b in ab]),np.array([b for a,b in ab]),np.array(p)
            else:
                for _ in range(96):
                    ab=np.sort(rng.integers(-8,9,size=(2,n)),axis=0);yield ab[0],ab[1],np.sort(rng.integers(-7,8,size=n))
        for l,u,p in cases():
            for k in [1,2]:
                ds=[]
                for grid in [[0,2],([0,1,2] if n<=3 else [])]:
                    if not grid:continue
                    ys=2*l[None,:]+np.array(list(product(grid,repeat=n)))*(u-l)[None,:]
                    costs=(abs(ys[:,None,:]-2*p[pp][None,:,:])**k).sum(axis=2)
                    oracle=costs.min(axis=1)
                    assert np.array_equal(oracle,(abs(np.sort(ys,axis=1)-2*p)**k).sum(axis=1))
                    if grid==[0,2]:
                        checks['corner_oracle_checks']+=len(ys); ds=(costs-oracle[:,None]).max(axis=0)//(2**k)
                    else:checks['interior_oracle_checks']+=len(ys)
                if len(set(p))==n:
                    # Enumerate the standard independent-interval-cost adversary over comparator permutations.
                    a=abs(l[:,None]-p[None,:])**k;b=abs(u[:,None]-p[None,:])**k
                    lo=abs(np.clip(p[None,:],l[:,None],u[:,None])-p[None,:])**k;hi=np.maximum(a,b)
                    ix=np.arange(n)
                    for aidx,perm in enumerate(pp):
                        w=(hi[ix,perm][None,:]-lo[ix[None,:],pp]);w[pp==perm[None,:]]=0
                        win=w.sum(axis=1).max(); coupled=ds[aidx]
                        assert win>=coupled
                        checks['distinct_forecast_assignment_checks']+=1
                        checks['distinct_forecast_independent_cost_false_nonzero']+=int(coupled==0 and win>0)
                        checks['distinct_forecast_independent_cost_strict']+=int(win>coupled)
    return checks
if __name__=='__main__':
    pa=argparse.ArgumentParser();pa.add_argument('--out',type=Path,required=True);args=pa.parse_args();res={'status':'PASS',**radius_check(),**oracle_check()};args.out.write_text(json.dumps(res,indent=2,sort_keys=True)+'\n');print(json.dumps(res,indent=2))
