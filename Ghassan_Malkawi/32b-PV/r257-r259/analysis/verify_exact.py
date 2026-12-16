"""Independent small-case exact arithmetic enumeration for graph and envelope checks."""
from fractions import Fraction as F
from itertools import product,combinations
from collections import Counter
import random,json
from pathlib import Path
from run_r258 import graph_components,feasible,bounds,interval
R=random.Random(258); counts=Counter()
def eq(x,y,k):
    assert x==y,(k,x,y);counts[k]+=1

def direct(y,vals,score,p):
    lo,hi=vals
    f=(abs(y[0]-lo)**p+abs(y[1]-hi)**p)/2
    g=(abs(y[0]-hi)**p+abs(y[1]-lo)**p)/2
    return f if score[0]<score[1] else g if score[0]>score[1] else (f+g)/2

def roots(edges,n,e,y,path,w):
    r={F(0),F(1)}
    for (u,v),weight in zip(edges,w):
        if not weight:continue
        ns=(n[u],n[v]) if path=='O' else interval(n[u],n[v]);es=(e[u],e[v]) if path=='O' else interval(e[u],e[v]);s=[b-a for a,b in zip(ns,es)]
        for j,k in product(range(2),range(2)):
            if s[j]:r.add((y[(u,v)[k]]-ns[j])/s[j])
        if path=='O' and s[0]!=s[1]:r.add((ns[1]-ns[0])/(s[0]-s[1]))
    return sorted(t for t in r if 0<=t<=1)

def graph_oracle(edges,ends,rule):
    # Enumerate all edge orientations independently, retaining only consistent node assignments.
    out=set()
    for flip in product((0,1),repeat=len(edges)):
        d={};ok=True
        for i,(u,v) in enumerate(edges):
            a,b=ends[i][::(-1 if flip[i] else 1)]
            if (u in d and d[u]!=a) or (v in d and d[v]!=b):ok=False;break
            if rule is not None and ((rule[u]<rule[v] and a>b) or (rule[u]>rule[v] and a<b)):ok=False;break
            d[u]=a;d[v]=b
        if ok:out.add(tuple(sorted(d.items())))
    return out

def verify_graph(edges,ends,rule):
    adj,comps=graph_components(edges)
    for nodes,ids in comps:
        actual,fail=feasible(edges,ends,adj,nodes,ids,rule)
        ref=graph_oracle([edges[i] for i in ids],[ends[i] for i in ids],rule)
        eq({tuple(sorted(a.items())) for a in actual},ref,'graph_enumerations')
        if rule is not None:
            tied=[i for i in ids if rule[edges[i][0]]==rule[edges[i][1]] and ends[i][0]!=ends[i][1]]
            # At most two global assignments on a connected component. Check equal marginals directly.
            feasible_mix=False
            for q in (F(0),F(1,2),F(1)):
                if not actual:continue
                pair=[actual[0],actual[-1]]
                if all(q*(pair[0][edges[i][0]]==ends[i][0])+(1-q)*(pair[1][edges[i][0]]==ends[i][0])==F(1,2) for i in tied):feasible_mix=True
            eq(bool(actual) and (not tied or len(actual)==2),feasible_mix,'fair_tie_marginals')

# Mandatory counterexample: exact halves.
n={'a':F(0),'b':F(1),'c':F(2)};e={'a':F(2),'b':F(0),'c':F(1)};edges=[('a','b'),('a','c')];lam=F(1,2)
p=[bounds(i,n,e,lam,'P') for i in edges];o=[bounds(i,n,e,lam,'O') for i in edges]
eq(p,[(F(0),F(3,2)),(F(1,2),F(2))],'mandatory_example');eq(o,[(F(1,2),F(1)),(F(1),F(3,2))],'mandatory_example');eq(len(graph_oracle(edges,p,None)),0,'mandatory_example');eq(len(graph_oracle(edges,o,None)),1,'mandatory_example');eq(len(graph_oracle(edges,o,e)),0,'mandatory_example')
# Independent fit-context keys are different nodes even when the physical device is identical.
edges2=[(('a','fold1'),('b','fold1')),(('a','fold2'),('c','fold2'))];eq(len(graph_components(edges2)[1]),2,'fold_identity')
patterns=[[(0,1),(0,2)],[(0,1),(1,2),(2,0)],[(0,1),(2,3)],[(0,1),(0,2),(0,3),(2,3)],[(0,1),(1,2),(2,3),(3,0)]]
for k in range(360):
    edges=patterns[k%len(patterns)];nodes=set(sum(([u,v] for u,v in edges),[]));n={v:F(R.randint(-5,5),R.randint(1,3)) for v in nodes};e={v:F(R.randint(-5,5),R.randint(1,3)) for v in nodes};y={v:F(R.randint(-5,5),R.randint(1,3)) for v in nodes};w=[F(R.randint(0,4)) for _ in edges];w=[v/sum(w) for v in w] if sum(w) else [F(1,len(w))]*len(w)
    def score(l,path,p):
        ans=F(0);formula=F(0)
        for (u,v),weight in zip(edges,w):
            a,b=interval(y[u],y[v]);lo,hi=bounds((u,v),n,e,l,path)
            truth=(y[v]>y[u])-(y[v]<y[u]);sn=(n[v]>n[u])-(n[v]<n[u]);se=(e[v]>e[u])-(e[v]<e[u]);dq=F((sn-se)*truth,2)
            d=direct((y[u],y[v]),(lo,hi),(e[u],e[v]),p)-direct((y[u],y[v]),(lo,hi),(n[u],n[v]),p)
            d2=dq*(max(F(0),min(b,hi)-max(a,lo)) if p==1 else (b-a)*(hi-lo));eq(d,d2,'direct_exact_pair');ans+=weight*d;formula+=weight*d2
        eq(ans,formula,'direct_exact_sum');return ans
    for path in ('P','O'):
        for l in (F(0),F(1,2),F(1)):
            ends=[bounds(i,n,e,l,path) for i in edges]
            for rule in (None,n,e):verify_graph(edges,ends,rule)
            if path=='O':
                for uv in edges:
                    lo,hi=bounds(uv,n,e,l,'P');a,b=bounds(uv,n,e,l,'O');eq(lo+hi,a+b,'center_identity');assert lo<=a<=b<=hi;counts['inclusion']+=1
                    u,v=uv;dn=n[u]-n[v];de=e[u]-e[v];eq((a,b)==(lo,hi),l in (0,1) or dn*de>=0,'equality_condition')
        rt=roots(edges,n,e,y,path,w)
        for power in (1,2):
            vv=[score(l,path,power) for l in rt]
            for l0,l1,v0,v1 in zip(rt[:-1],rt[1:],vv[:-1],vv[1:]):
                for t in (F(1,3),F(1,2),F(2,3)):
                    value=score((1-t)*l0+t*l1,path,power);eq(value,(1-t)*v0+t*v1,'affine_segment');assert min(vv)<=value<=max(vv);counts['exact_extrema']+=1
out={'status':'PASS','cases':360,'checks':dict(counts),'scope':'Exact rational synthetic checks, not empirical validation.'};(Path(__file__).parent/'results'/'exact_QA.json').write_text(json.dumps(out,indent=2)+'\n');print(out)
