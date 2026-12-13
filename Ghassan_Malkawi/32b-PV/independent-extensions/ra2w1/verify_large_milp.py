#!/usr/bin/env python3
"""Optional larger independent MILP comparison; requires numpy and scipy."""
import json, random, pathlib
import numpy as np
from scipy import __version__ as scipy_version
from scipy.optimize import milp, Bounds, LinearConstraint
from scipy.sparse import coo_matrix
from verify_weighted import edges, dp_cover, refine, offline, online, direct_regret

def solve(z,L,U,c,loss,V):
    V=sorted(V); index={i:k for k,i in enumerate(V)}; E=[(i,j) for i,j in edges(z,L,U,loss) if i in index and j in index]
    if not E: return 0,0.
    r=np.repeat(np.arange(len(E)),2); col=np.array([index[k] for e in E for k in e]); A=coo_matrix((np.ones(len(r)),(r,col)),shape=(len(E),len(V))).tocsc()
    res=milp(np.array([c[i] for i in V],float),integrality=np.ones(len(V)),bounds=Bounds(0,1),constraints=LinearConstraint(A,1,np.inf),options={'mip_rel_gap':0.0})
    assert res.success and abs(res.fun-round(res.fun))<1e-6, res.message
    S={i for i,x in zip(V,res.x) if x>0.5}; assert all(i in S or j in S for i,j in E)
    assert sum(c[i] for i in S)==round(res.fun)
    return int(round(res.fun)),float(res.mip_gap)

def main():
    rng=random.Random(20261211); results=[]
    for n in (20,50,100):
        for trial in range(4):
            y=sorted(rng.randrange(-10,31) for _ in range(n)); z=sorted(rng.randrange(-10,31) for _ in range(n)); L=[a-rng.randrange(0,10) for a in y]; U=[a+rng.randrange(0,10) for a in y]; c=[rng.randrange(0,40) if l!=u else 0 for l,u in zip(L,U)]
            for loss in ('MAE','MSE'):
                v,C=dp_cover(z,L,U,c,loss); m,gap=solve(z,L,U,c,loss,range(n)); assert v==m
                F=set()
                for i,j in edges(z,L,U,loss):
                    from verify_weighted import conflict
                    for q,k in ((i,j),(j,i)):
                        l,u=refine(L,U,y,{q})
                        if conflict(i,j,z,l,u,loss): F.add(k)
                a,sub=offline(z,L,U,y,c,loss); b,q=online(z,L,U,y,c,loss)
                m2,gap2=solve(z,L,U,c,loss,set(range(n))-F); assert a==m2+sum(c[i] for i in F) and b<=2*a
                l,u=refine(L,U,y,q); assert not edges(z,l,u,loss)
                results.append(dict(n=n,trial=trial,loss=loss,initial_cover=v,offline=a,online=b,initial_milp_gap=gap,residual_milp_gap=gap2))
    out=dict(status='PASS_CONDITIONAL_SYNTHETIC_ONLY',scipy_version=scipy_version,seed=20261211,case_count=len(results),cover_comparisons=2*len(results),max_mip_gap=max(max(r['initial_milp_gap'],r['residual_milp_gap']) for r in results),cases=results)
    pathlib.Path(__file__).with_name('large_milp.json').write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print({k:v for k,v in out.items() if k!='cases'})
if __name__=='__main__': main()
