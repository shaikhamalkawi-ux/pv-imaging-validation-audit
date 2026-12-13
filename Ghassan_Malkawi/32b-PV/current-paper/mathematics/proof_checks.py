"""Exact arithmetic audit of the manuscript's existing conditional identities; no empirical refits."""
from itertools import combinations, combinations_with_replacement, product
from fractions import Fraction as F
from random import Random
import json
from pathlib import Path
rng=Random(25616); count={}
def tick(k,cond):
    assert cond,k
    count[k]=count.get(k,0)+1

def mae(x,y): return sum(abs(a-b) for a,b in zip(x,y))/F(2)
def mse(x,y): return sum((a-b)**2 for a,b in zip(x,y))/F(2)
intervals=list(combinations_with_replacement(range(-5,6),2))
for (a,b),(c,d) in product(intervals,repeat=2):
    y=(a,b);z=(c,d);zr=z[::-1]; m=F(a+b,2);r=F(b-a,2);mh=F(c+d,2);h=F(d-c,2)
    C,W=mae(z,y),mae(zr,y); C2,W2=mse(z,y),mse(zr,y)
    tick('pair_absolute_geometry',C==max(abs(mh-m),abs(h-r)) and W-C==max(0,min(b,d)-max(a,c)) and W>=C)
    tick('pair_squared_geometry',C2==(mh-m)**2+(h-r)**2 and W2-C2==4*r*h and W2>=C2)
    tick('midpoint_squared_difference',mse((mh,mh),y)-C2==2*r*h-h*h)
    tick('zero_penalty_boundary',(W==C)==(min(b,d)<=max(a,c)))
# test ambiguity minimax against actual two possible reference vectors, including ties
for c,d in intervals:
    m=F(c+d,2);h=F(d-c,2); refs=[(c,d),(d,c)]; midpoint=(m,m)
    for u in product(range(-6,7),repeat=2):
        # For either reference action the maximum over all truths is distance; y=v is a witness.
        for v in refs: tick('reference_action_witness',mae(u,v)-mae(v,v)==mae(u,v))
        tick('midpoint_lower_bound',max(mae(u,v) for v in refs)>=h)
    tick('midpoint_attainment',max(mae(midpoint,v) for v in refs)==h and max(mae(refs[0],v) for v in refs)==2*h)
# weighted query ordering under stated independent/equal-cost/perfect-reveal assumptions
for _ in range(300):
    n=rng.randint(1,7);h=[F(rng.randrange(0,8),2) for _ in range(n)];w=[F(rng.randrange(1,9),3) for _ in range(n)];k=rng.randrange(n+1)
    for weights in ([F(1)]*n,w):
        vals=[a*b for a,b in zip(h,weights)]
        s=set(sorted(range(n),key=lambda i:(-vals[i],i))[:k]); actual=sum(vals[i] for i in range(n) if i not in s)
        want=min(sum(vals[i] for i in range(n) if i not in t) for t in map(set,combinations(range(n),k)))
        tick('query_allocation',actual==want)
# shared binary pair swaps, exact signed extrema; repeated occurrences per group
for _ in range(500):
    g=rng.randint(1,6);n=g+rng.randint(0,6);group=list(range(g))+[rng.randrange(g) for _ in range(n-g)]
    w=[F(rng.randrange(1,9),7) for _ in range(n)];ca=[rng.randrange(8) for _ in range(n)];cb=[rng.randrange(8) for _ in range(n)];da=[rng.randrange(8) for _ in range(n)];db=[rng.randrange(8) for _ in range(n)]
    delta=sum(w[i]*(ca[i]-cb[i]) for i in range(n));ks=[sum(w[i]*(da[i]-db[i]) for i in range(n) if group[i]==j) for j in range(g)]
    vals=[sum(w[i]*(ca[i]+z[group[i]]*da[i]-cb[i]-z[group[i]]*db[i]) for i in range(n)) for z in product((0,1),repeat=g)]
    lo=delta+sum(min(0,k) for k in ks);hi=delta+sum(max(0,k) for k in ks)
    tick('common_assignment_extrema',(min(vals),max(vals))==(lo,hi))
    tick('common_assignment_invariant_sign',(lo>0 or hi<0)==(all(x>0 for x in vals) or all(x<0 for x in vals)))
    # compute separate action extrema by independent group enumeration
    av=[sum(w[i]*(ca[i]+z[group[i]]*da[i]) for i in range(n)) for z in product((0,1),repeat=g)]
    bv=[sum(w[i]*(cb[i]+z[group[i]]*db[i]) for i in range(n)) for z in product((0,1),repeat=g)]
    tick('separate_assignment_extrema',(min(av)-max(bv),max(av)-min(bv))==(delta-sum(w[i]*db[i] for i in range(n)),delta+sum(w[i]*da[i] for i in range(n))))
# counterexample: interval hull crosses zero, but no attained tie.
assert set([-1,1])=={-1,1} and 0 not in {-1,1}

def topsum(v,k): return sum(sorted(v,reverse=True)[:k])
def adverse(l,u,s,k):return topsum([l[i] if i in s else u[i] for i in range(len(l))],k)-sum(l[i] for i in s)
for _ in range(100):
    n=rng.randint(1,6);l=[rng.randint(-6,6) for i in range(n)];u=[x+rng.randint(0,6) for x in l];verts=list(product(*zip(l,u)));ts=set(l+u)
    for k in range(1,n+1):
        ss=list(map(set,combinations(range(n),k))); scores=[]
        for s in ss:
            A=adverse(l,u,s,k);V=max(topsum(v,k)-sum(v[i] for i in s) for v in verts)
            tick('adverse_vertex',A==V);scores.append(A)
            if k<n:
                minl=min(l[i] for i in s);maxu=max(u[i] for i in range(n) if i not in s)
                unique=all(all(sum(v[i] for i in s)>sum(v[i] for i in t) for t in ss if t!=s) for v in verts)
                tick('strict_separation',unique==(minl>maxu));tick('weak_separation',(A==0)==(minl>=maxu))
            else:tick('all_selected',A==0)
        formula=min(k*t+sum(max(x-t,0) for x in u)-topsum([min(a,t)+max(b-t,0) for a,b in zip(l,u)],k) for t in ts)
        tick('threshold_minimax',formula==min(scores))
# radius inversion including exact equality, negative centers, ties and K=N
for _ in range(150):
    n=rng.randint(2,7);p=[F(rng.randint(-5,7)) for _ in range(n)];k=rng.randint(1,n-1);s=set(sorted(range(n),key=lambda i:(-p[i],i))[:k]);a=sorted(p[i] for i in s);c=sorted((p[i] for i in range(n) if i not in s),reverse=True);M=min(k,n-k);G=[sum(a[j]-c[j] for j in range(m)) for m in range(1,M+1)];tau=F(rng.randrange(0,8),3);limit=min((k*tau+g)/(2*m) for m,g in enumerate(G,1))
    for eps in [F(0),max(F(0),limit-F(1,100)),limit,limit+F(1,100)]:
        l=[x-eps for x in p];u=[x+eps for x in p];actual=adverse(l,u,s,k);formula=max([F(0)]+[2*m*eps-g for m,g in enumerate(G,1)])
        tick('radius_swap_formula',actual==formula)
        tick('radius_inversion',(actual<=k*tau)==(eps<=limit))
        tick('midpoint_minimax',actual==min(adverse(l,u,t,k) for t in map(set,combinations(range(n),k))))
    tick('zero_tolerance_half_gap',min(g/(2*m) for m,g in enumerate(G,1))==(min(a)-max(c))/2)
print(json.dumps({'status':'PASS','checks':count,'total_assertion_groups':sum(count.values()),'scope':'exact finite-case verification of algebra, not a proof of empirical validity; no model fits'},indent=2))
