"""Exact rational graph feasibility on the full R258 paths. No new fits."""
from fractions import Fraction as F
from collections import defaultdict
from itertools import product,combinations
from pathlib import Path
import argparse,sys,json,hashlib,random
import pandas as pd
Z=F(0); U=F(1); NAMES=['free','N','N_fair','E','E_fair','both','both_fair']
def value(f,t):return f[0]+f[1]*t
def diff(a,b):return a[0]-b[0],a[1]-b[1]
def root(a,b):
    c,d=diff(a,b)
    if d:
        t=-c/d
        if Z<=t<=U:return {t}
    return set()
def interval_for(x,edges,rule):
    low,high=Z,U
    for u,v in edges:
        if rule[u]==rule[v]:continue
        a,b=diff(x[u],x[v]) if rule[u]<rule[v] else diff(x[v],x[u])
        if b>0:high=min(high,-a/b)
        elif b<0:low=max(low,-a/b)
        elif a>0:return None
        if low>high:return None
    return low,high

def symbolic(ends,adj,nodes,seed):
    vals={nodes[0]:seed};todo=[nodes[0]]
    while todo:
        u=todo.pop();a=vals[u]
        for v,i in adj[u]:
            l,h=ends[i]
            if a==l:b=h
            elif a==h:b=l
            else:return None,root(a,l)|root(a,h)
            if v in vals:
                if vals[v]!=b:return None,root(vals[v],b)
            else:vals[v]=b;todo.append(v)
    return vals,set()

def get_affine(n,e,edges,path):
    if path=='O':
        x={v:(n[v],e[v]-n[v]) for v in n}
        return [(x[u],x[v]) for u,v in edges]
    out=[]
    for u,v in edges:
        a,b=sorted([n[u],n[v]]);c,d=sorted([e[u],e[v]])
        out.append(((a,c-a),(b,d-b)))
    return out

def analyze_component(edges,ends,adj,nodes,n,e):
    seeds=sorted(set(ends[adj[nodes[0]][0][1]]));good=[];exc=set()
    for s in seeds:
        x,r=symbolic(ends,adj,nodes,s)
        if x is not None:good.append(x)
        else:exc|=r
    knots={Z,U}|exc
    for x in good:
        for rule in (n,e):
            z=interval_for(x,edges,rule)
            if z is not None:knots.update(z)
    if len(seeds)==2:knots|=root(*seeds)
    for rule in (n,e):
        for (u,v),(a,b) in zip(edges,ends):
            if rule[u]==rule[v] and a!=b:
                knots|=root(a,b);break
    return sorted(knots),len(good),len(exc)

def state(edges,ends,adj,nodes,t,n,e):
    en=[tuple(sorted((value(a,t),value(b,t)))) for a,b in ends]
    flags=[]
    for rule in (None,n,e):
        sols,_=old.feasible(edges,en,adj,nodes,list(range(len(edges))),rule)
        flags.append(bool(sols))
        if rule is not None:
            ties=any(rule[u]==rule[v] and a!=b for (u,v),(a,b) in zip(edges,en))
            flags.append(bool(sols) and (not ties or len(sols)==2))
    return tuple(flags+[flags[1] and flags[3],flags[2] and flags[4]])

def cells(knots):
    for i,t in enumerate(knots):
        yield t,t,t,'point'
        if i+1<len(knots):
            b=knots[i+1];yield t,b,(t+b)/2,'open'
def comp_graph(edges):
    adj,cs=old.graph_components(edges);assert len(cs)==1;return adj,cs[0][0]
def lookup(st,t):return next(s for a,b,k,s in st if (k=='point' and a==t) or (k=='open' and a<t<b))
def synthetic():
    rng=random.Random(259);checks=0
    for j in range(180):
        vs=[str(i) for i in range(rng.randint(2,5))];ed=[(vs[i],vs[i+1]) for i in range(len(vs)-1)]
        for u,v in combinations(vs,2):
            if (u,v) not in ed and rng.random()<.5:ed.append((u,v))
        n={v:F(rng.randint(-3,3)) for v in vs};e={v:F(rng.randint(-3,3)) for v in vs};adj,nodes=comp_graph(ed)
        for path in ('P','O'):
            en=get_affine(n,e,ed,path);k,_,_=analyze_component(ed,en,adj,nodes,n,e)
            labels=sorted(set(a for pair in en for a in pair));full=sorted({Z,U}|set().union(*(root(a,b) for a,b in combinations(labels,2))))
            pred=[(a,b,kind,state(ed,en,adj,nodes,t,n,e)) for a,b,t,kind in cells(k)]
            for a,b,t,kind in cells(full):
                expect=lookup(pred,t);assert state(ed,en,adj,nodes,t,n,e)==expect
                ev=[tuple(sorted((value(a,t),value(b,t)))) for a,b in en];cand={u:set.intersection(*(set(ev[i]) for v,i in adj[u])) for u in nodes};solutions=[]
                for vals in product(*(sorted(cand[u]) for u in nodes)):
                    x=dict(zip(nodes,vals))
                    if all(tuple(sorted((x[u],x[v])))==vls for (u,v),vls in zip(ed,ev)):solutions.append(x)
                fl=[bool(solutions)]
                for rule in (n,e):
                    ss=[x for x in solutions if all(rule[u]==rule[v] or (rule[u]<rule[v] and x[u]<=x[v]) or (rule[u]>rule[v] and x[u]>=x[v]) for u,v in ed)]
                    tie=any(rule[u]==rule[v] and l!=h for (u,v),(l,h) in zip(ed,ev));fl += [bool(ss),bool(ss) and (not tie or len(ss)==2)]
                assert tuple(fl+[fl[1] and fl[3],fl[2] and fl[4]])==expect;checks+=7
    return checks

def main():
    global old
    ap=argparse.ArgumentParser();ap.add_argument('--parent',required=True);ap.add_argument('--out',default=str(Path(__file__).parent/'results'));args=ap.parse_args();parent=Path(args.parent).resolve();out=Path(args.out);out.mkdir(parents=True,exist_ok=True)
    sys.path.insert(0,str(parent/'analysis'));import run_r258 as old
    previous=pd.read_csv(parent/'analysis/results/graph_checks.csv',dtype={'lam':str});prev={}
    for r in previous.itertuples(index=False):prev[(r.source,r.representation,r.model,r.context,r.path,r.component,r.lam,r.rule)]=(bool(r.feasible),bool(r.fair_marginals) if pd.notna(r.fair_marginals) else False)
    sm=[];detail=[];roster=[];readbacks=0
    configs=pd.read_csv(parent/'analysis/results/summary.csv')[['source','representation','model','context']].drop_duplicates()
    for source,rep,model,ctx in configs.itertuples(index=False,name=None):
        x,ed,groups,n,e,y,*_=old.load(source,rep,model,ctx);_,comps=old.graph_components(ed);meta=dict(source=source,representation=rep,model=model,context=ctx)
        for path in ('P','O'):
            comps_states=[];whole_knots={Z,U}
            for ci,(nodes,idx) in enumerate(comps):
                edges=[ed[i] for i in idx];adj,nodes2=comp_graph(edges);assert nodes2==nodes;ends=get_affine(n,e,edges,path)
                knots,g,exc=analyze_component(edges,ends,adj,nodes,n,e);whole_knots.update(knots);states=[]
                for a,b,t,kind in cells(knots):
                    st=state(edges,ends,adj,nodes,t,n,e);states.append((a,b,kind,st));detail.append(meta|dict(path=path,component=ci,nodes=len(nodes),edges=len(edges),cell=kind,lower=str(a),upper=str(b),**dict(zip(NAMES,st))))
                for t in (Z,F(1,2),U):
                    st=lookup(states,t);k=(source,rep,model,ctx,path,ci,str(t));fr=prev[k+('free',)];nn=prev[k+('N',)];ee=prev[k+('E',)];assert st[:5]==(fr[0],*nn,*ee),(meta,path,ci,t,st,fr,nn,ee);readbacks+=5
                comps_states.append(states)
                for j,name in enumerate(NAMES):
                    measure=sum((b-a for a,b,k,s in states if k=='open' and s[j]),Z);pt=[a for a,b,k,s in states if k=='point' and s[j]];inside=any(Z<a<U for a in pt) or measure>0
                    sm.append(meta|dict(path=path,component=ci,rule=name,nodes=len(nodes),edges=len(edges),knots=len(knots),symbolic_solutions=g,exception_candidates=exc,measure=float(measure),measure_exact=str(measure),interior_feasible=inside,all_path=all(s[j] for a,b,k,s in states),isolated_only=bool(pt) and measure==0,feasible_points=len(pt)))
            for a,b,t,k in cells(sorted(whole_knots)):
                ss=[lookup(st,t) for st in comps_states];counts=[sum(not s[j] for s in ss) for j in range(len(NAMES))];roster.append(meta|dict(path=path,cell=k,lower=str(a),upper=str(b),components=len(comps),**{name+'_fail':v for name,v in zip(NAMES,counts)}))
        print(source,rep,model,ctx,flush=True)
    pd.DataFrame(detail).to_csv(out/'component_cells.csv',index=False);pd.DataFrame(sm).to_csv(out/'component_summary.csv',index=False);df=pd.DataFrame(roster);df.to_csv(out/'roster_cells.csv',index=False)
    rs=[]
    for keys,d in df.groupby(['source','representation','model','context','path'],sort=False):
        m=dict(zip(['source','representation','model','context','path'],keys))
        for name in NAMES:
            col=name+'_fail';ok=d[d[col]==0];points=[F(t) for t in ok[ok.cell=='point'].lower];measure=sum((F(b)-F(a) for a,b in ok[ok.cell=='open'][['lower','upper']].itertuples(index=False,name=None)),Z);rs.append(m|dict(rule=name,components=int(d.components.iloc[0]),measure=float(measure),measure_exact=str(measure),any_interior=bool(measure or any(Z<t<U for t in points)),all_path=bool((d[col]==0).all()),isolated_points=';'.join(str(t) for t in points) if measure==0 else '',max_failed=int(d[col].max()),min_failed=int(d[col].min())))
    pd.DataFrame(rs).to_csv(out/'roster_summary.csv',index=False)
    q=dict(status='PASS',configurations=len(configs),component_path_cases=len(sm)//7,exact_cells=len(detail),archived_point_boolean_readbacks=readbacks,synthetic_exact_brute_force_checks=synthetic(),scope='Exact rational arithmetic on archived serialized decimal forecasts; finite path realizability, not physical or statistical guarantee; no refits.',inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((parent/'analysis/inputs').glob('*'))});(out/'QA.json').write_text(json.dumps(q,indent=2)+'\n');print(q)
if __name__=='__main__':main()
