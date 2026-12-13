#!/usr/bin/env python3
"""Conditional fixed-incumbent, exact-zero perfect scalar verification.
No source measurements. Integer synthetic stress; Python stdlib only.
"""
import itertools as it, random, json, pathlib


def conflict(i,j,z,L,U,loss):
    if z[i]>z[j]: i,j=j,i
    if z[i]==z[j]: return False
    return U[i]>L[j] and (loss=='MSE' or (U[i]>z[i] and L[j]<z[j]))


def edges(z,L,U,loss):
    return [(i,j) for i in range(len(z)) for j in range(i+1,len(z)) if conflict(i,j,z,L,U,loss)]


def dp_cover(z,L,U,c,loss,vertices=None):
    """Complement of max-weight independent set, O(n^3) arithmetic.
    Group equal z, remember max U of upper-active retained vertices.
    """
    V=list(range(len(z))) if vertices is None else sorted(vertices)
    up=lambda i: loss=='MSE' or U[i]>z[i]
    low=lambda i: loss=='MSE' or L[i]<z[i]
    H=[float('-inf')]+sorted({U[i] for i in V if up(i)})
    states={H[0]:(0,())}
    for _,group in it.groupby(sorted(V,key=lambda i:z[i]),key=lambda i:z[i]):
        group=list(group); new={}
        for h,(val,keep) in states.items():
            allowed=[i for i in group if not low(i) or L[i]>=h]
            for k in H:
                if k<h: continue
                take=tuple(i for i in allowed if not up(i) or U[i]<=k)
                # Actual state must equal k; do not invent active maxima.
                if max([h]+[U[i] for i in take if up(i)])!=k: continue
                score=val+sum(c[i] for i in take)
                if k not in new or score>new[k][0]: new[k]=(score,keep+take)
        states=new
    best=max(states.values(),key=lambda t:t[0]); C=set(V)-set(best[1]); return sum(c[i] for i in C),C


def subset_cost(S,c): return sum(c[i] for i in S)


def brute_cover(V,E,c):
    return min(subset_cost(S,c) for k in range(len(V)+1) for S in it.combinations(V,k) if all(i in S or j in S for i,j in E))


def direct_regret(y,z,loss):
    f=(lambda a,b:abs(a-b)) if loss=='MAE' else (lambda a,b:(a-b)**2)
    return sum(f(a,b) for a,b in zip(y,z))-sum(f(a,b) for a,b in zip(sorted(y),sorted(z)))


def refine(L,U,y,Q):
    return [y[i] if i in Q else L[i] for i in range(len(y))],[y[i] if i in Q else U[i] for i in range(len(y))]


def direct_certificate(z,L,U,y,Q,loss):
    l,u=refine(L,U,y,Q)
    return all(direct_regret(v,z,loss)==0 for v in it.product(*(tuple({a,b}) for a,b in zip(l,u))))


def offline(z,L,U,y,c,loss):
    if direct_regret(y,z,loss)>0: return None
    E=edges(z,L,U,loss); F=set()
    for i,j in E:
        for q,k in [(i,j),(j,i)]:
            l,u=refine(L,U,y,{q})
            if conflict(i,j,z,l,u,loss): F.add(k)
    val,C=dp_cover(z,L,U,c,loss,set(range(len(z)))-F)
    return val+subset_cost(F,c),F|C


def online(z,L,U,y,c,loss):
    _,C=dp_cover(z,L,U,c,loss)
    l,u=refine(L,U,y,C); E=edges(z,l,u,loss); D=set()
    for i,j in E:
        if i in C and j in C: return None
        assert (i in C)!=(j in C)
        D.add(j if i in C else i)
    Q=C|D
    l,u=refine(L,U,y,Q)
    if edges(z,l,u,loss): return None
    return subset_cost(Q,c),Q


def main():
    rng=random.Random(20261210); counts={k:0 for k in ['instances','loss_cases','initial_cover_checks','subset_checks','feasible','infeasible','offline_matches','online_pass','positive_optimum','ratio_two','zero_optimum','tie_cases','zero_cost_cases','degenerate_box_cases']}; max_ratio=0; examples={}; per_loss={k:{'feasible':0,'infeasible':0,'offline_matches':0,'online_pass':0} for k in ['MAE','MSE']}
    for trial in range(1400):
        n=rng.randrange(2,9); y=[rng.randrange(-4,9) for _ in range(n)]; z=[rng.randrange(-4,9) for _ in range(n)]
        if trial%3!=0:
            for i,a in zip(sorted(range(n),key=lambda i:y[i]),sorted(z)): z[i]=a
        L=[a-rng.randrange(0,5) for a in y]; U=[a+rng.randrange(0,5) for a in y]; c=[rng.randrange(0,15) for _ in y]
        # Already-known coordinates have zero acquisition cost.
        c=[0 if L[i]==U[i] else c[i] for i in range(n)]
        counts['instances']+=1
        for loss in ['MAE','MSE']:
            counts['loss_cases']+=1; counts['tie_cases']+=len(set(z))<n; counts['zero_cost_cases']+=0 in c; counts['degenerate_box_cases']+=any(a==b for a,b in zip(L,U))
            E=edges(z,L,U,loss); cv,C=dp_cover(z,L,U,c,loss)
            assert all(i in C or j in C for i,j in E); assert cv==brute_cover(list(range(n)),E,c)
            counts['initial_cover_checks']+=1
            optimum=None
            for k in range(n+1):
                for S in it.combinations(range(n),k):
                    direct=direct_certificate(z,L,U,y,S,loss); l,u=refine(L,U,y,S)
                    assert direct==(not edges(z,l,u,loss)),(z,L,U,y,S,loss)
                    counts['subset_checks']+=1
                    if direct:
                        val=subset_cost(S,c); optimum=val if optimum is None else min(val,optimum)
            o=offline(z,L,U,y,c,loss); a=online(z,L,U,y,c,loss)
            if optimum is None:
                assert o is None and a is None; counts['infeasible']+=1; per_loss[loss]['infeasible']+=1; continue
            counts['feasible']+=1; per_loss[loss]['feasible']+=1
            assert o is not None and o[0]==optimum and direct_certificate(z,L,U,y,o[1],loss)
            counts['offline_matches']+=1; per_loss[loss]['offline_matches']+=1
            assert a is not None and a[0]<=2*optimum and direct_certificate(z,L,U,y,a[1],loss)
            counts['online_pass']+=1; per_loss[loss]['online_pass']+=1
            if optimum:
                counts['positive_optimum']+=1; max_ratio=max(max_ratio,a[0]/optimum)
                if a[0]==2*optimum:
                    counts['ratio_two']+=1
                    examples.setdefault(loss,dict(z=z,L=L,U=U,y=y,c=c,offline=optimum,online=a[0],offline_set=sorted(o[1]),online_set=sorted(a[1])))
            else: counts['zero_optimum']+=1
    out={'seed':20261210,'counts':counts,'by_loss':per_loss,'max_online_to_offline_ratio':max_ratio,'ratio_two_examples':examples,'status':'PASS_CONDITIONAL_SYNTHETIC_ONLY'}
    p=pathlib.Path(__file__).with_name('verification.json'); p.write_text(json.dumps(out,indent=2,sort_keys=True)+'\n'); print(json.dumps(out,indent=2))

if __name__=='__main__': main()
