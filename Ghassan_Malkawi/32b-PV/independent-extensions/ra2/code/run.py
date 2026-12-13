#!/usr/bin/env python3
"""RA-2 exact scalar-query certificates, controlled historical source demonstration."""
import argparse, csv, io, json, hashlib, zipfile
from fractions import Fraction as F
from itertools import product, combinations_with_replacement
from pathlib import Path
from functools import lru_cache
import numpy as np
PARENT_SHA='c7bbd49e8cf458b51f74d961fb9a1e81ec3d9d9c46e94e8201d0ea3b05e4bbf0'
NESTED_SHA='1dfdbbd21ab73298db327d531836f02cbb25fdec137f7fa84b467a4ea93af87a'
RADII=list(map(F,['0','.05','.1','.25','.5','1','2','4','8']))
TAUS=list(map(F,['0','.01','.05','.1']))

def sha(b):return hashlib.sha256(b).hexdigest()
def checked_zip(b, h):
    assert sha(b)==h
    z=zipfile.ZipFile(io.BytesIO(b));assert z.testzip() is None
    for line in z.read('SHA256SUMS.txt').decode().splitlines():
        h1,n=line.split(maxsplit=1);assert sha(z.read(n.strip().lstrip('*')))==h1,(n,h1)
    return z

def phi(x,a,b,k):return min(b,max(a,x)) if k==1 else (b-a)*x
def clamp(x,l,u):return min(u,max(l,x))
def pos(x):return max(F(0),x)

def pair_formula(l,u,a,b,k):
    """Mean regret under no / one (chosen coordinate 0 or 1) / two perfect queries."""
    A=[phi(x,a,b,k) for x in l];B=[phi(x,a,b,k) for x in u]
    v0=min(pos(B[0]-A[1]),pos(B[1]-A[0]))
    ans=[v0]
    for i in (0,1):
        j=1-i;t=clamp((A[j]+B[j])/2,A[i],B[i]);ans.append(min(pos(t-A[j]),pos(B[j]-t)))
    return tuple(ans)+(F(0),)

def direct_regret(y,p,swap,k):
    def loss(x,q):return abs(x-q)**k
    v=(loss(y[0],p[0])+loss(y[1],p[1]))/2
    w=(loss(y[0],p[1])+loss(y[1],p[0]))/2
    return (w if swap else v)-min(v,w)

def direct_pair_no(l,u,p,k):
    return min(max(direct_regret(y,p,s,k) for y in product(*zip(l,u))) for s in (0,1))
def direct_pair_one(l,u,p,k,i,points):
    j=1-i
    def at(x):
        y=[None,None];y[i]=x
        rs=[]
        for s in (0,1):
            v=[]
            for q in (l[j],u[j]):y[j]=q;v.append(direct_regret(y,p,s,k))
            rs.append(max(v))
        return min(rs)
    return max(at(x) for x in points)

def pair_synthetic():
    intervals=list(combinations_with_replacement(map(F,range(-2,3)),2));ps=list(combinations_with_replacement(map(F,range(-1,3)),2))
    ct={'instances':0,'loss_cases':0,'no_query_checks':0,'one_query_checks':0,'reveal_grid_points_checked':0,'all_budget_monotone':0,'tolerance_checks':0,'strict_one_query_gain':0,'one_query_zero_without_zero_query':0,'zero_forecast_gap_checks':0}
    ex={}
    for (l1,u1),(l2,u2),p in product(intervals,intervals,ps):
        l=(l1,l2);u=(u1,u2);ct['instances']+=1
        for k in (1,2):
            f=pair_formula(l,u,*p,k);ct['loss_cases']+=1
            d0=direct_pair_no(l,u,p,k);assert f[0]==d0;ct['no_query_checks']+=1
            ds=[d0]
            for i in (0,1):
                pts=[l[i]+F(t,2) for t in range(int(2*(u[i]-l[i]))+1)]
                ds.append(direct_pair_one(l,u,p,k,i,pts));assert ds[-1]==f[i+1];ct['one_query_checks']+=1;ct['reveal_grid_points_checked']+=len(pts)
            assert min(f[1:3])<=f[0] and min(f)>=0;ct['all_budget_monotone']+=1
            vals=[f[0],min(f[1:3]),f[3]]; dvs=[ds[0],min(ds[1:]),F(0)]
            for tau in map(F,['0','0.25','0.5','1','2','4']):
                assert next(i for i,v in enumerate(vals) if v<=tau)==next(i for i,v in enumerate(dvs) if v<=tau);ct['tolerance_checks']+=1
            if p[0]==p[1]:assert max(f)==0;ct['zero_forecast_gap_checks']+=1
            if vals[1]<vals[0]:ct['strict_one_query_gain']+=1
            if vals[0]>0 and vals[1]==0:
                ct['one_query_zero_without_zero_query']+=1
                ex.setdefault(str(k),{'L':list(map(str,l)),'U':list(map(str,u)),'p':list(map(str,p)),'regrets':list(map(str,f))})
    return ct,ex

def conflict(l,u,z,k,i,j):
    if z[i]>z[j]:i,j=j,i
    if z[i]==z[j]:return False
    return (min(u[i],z[j])>max(l[j],z[i])) if k==1 else u[i]>l[j]
def edges(l,u,z,k):
    return [(i,j) for i in range(len(z)) for j in range(i+1,len(z)) if conflict(l,u,z,k,i,j)]

def offline_graph(l,u,y,z,k):
    """Actual y is permitted only for an offline certificate benchmark."""
    if edges(y,y,z,k):return None,None
    force=set();E=edges(l,u,z,k)
    for i,j in E:
        for q,other in ((i,j),(j,i)):
            ll=l.copy();uu=u.copy();ll[q]=uu[q]=y[q]
            if conflict(ll,uu,z,k,i,j):force.add(other)
    rem=[(i,j) for i,j in E if i not in force and j not in force]
    return force,rem

def online(l,u,y,z,k):
    """Only query simulator accesses hidden y; rule sees current residual intervals."""
    l=l.copy();u=u.copy();q=[]
    while (e:=edges(l,u,z,k)):
        i,j=e[0];new=[x for x in (i,j) if l[x]!=u[x]]
        if not new:return q,False,l,u
        for x in new:l[x]=u[x]=y[x];q.append(x)
    return q,True,l,u

@lru_cache(None)
def masks(n):return ((np.arange(2**n)[:,None]>>np.arange(n))&1).astype(bool)
@lru_cache(None)
def cube(n):return np.array(list(product((0,1,2),repeat=n)),dtype=np.int8)

def subset_direct(l,u,y,z,k):
    """Independently mark every query subset for which every compatible corner has zero regret."""
    n=len(z);c=cube(n);m=masks(n);v=np.stack([l,y,u]);Y=v[c,np.arange(n)]
    r=(np.abs(Y-z)**k).sum(1)-(np.abs(np.sort(Y,axis=1)-np.sort(z))**k).sum(1);assert (r>=0).all()
    # A positive corner is compatible exactly with masks selecting only coordinates where c==1.
    # Downward closure of masks: enumerate all submasks of each positive corner's queried-value mask.
    bad=np.zeros(2**n,dtype=bool);bits=1<<np.arange(n)
    for t in np.unique(((c[r>0]==1)*bits).sum(1)):
        v=int(t);s=v
        while True:
            bad[s]=True
            if s==0:break
            s=(s-1)&v
    return ~bad,len(c)

def graph_synthetic():
    rng=np.random.default_rng(20261208);ct={x:0 for x in ['instances','loss_cases','subset_checks','direct_scenario_evaluations','infeasible_cases','feasible_cases','weighted_optimum_checks','unit_optimum_checks','adaptive_certificate_checks','adaptive_ratio_checks','adaptive_equals_optimum','adaptive_ratio_two','max_adaptive_queries']}; detail=[];example=None
    for n in range(2,9):
        for r in range(72):
            y=rng.integers(-6,7,n);l=y-rng.integers(0,5,n);u=y+rng.integers(0,5,n);p=np.sort(rng.integers(-5,6,n));z=np.empty(n,dtype=int)
            if r<48:z[np.argsort(y,kind='stable')]=p
            else:z=rng.permutation(p)
            costs=rng.integers(1,6,n);ct['instances']+=1
            for k in (1,2):
                ct['loss_cases']+=1;force,rem=offline_graph(l,u,y,z,k);direct,num=subset_direct(l,u,y,z,k);ct['direct_scenario_evaluations']+=num;m=masks(n);ct['subset_checks']+=len(m)
                if force is None:assert not direct.any();ct['infeasible_cases']+=1;continue
                g=np.ones(len(m),dtype=bool)
                for i in force:g &= m[:,i]
                for i,j in rem:g &= m[:,i]|m[:,j]
                assert np.array_equal(g,direct);ct['feasible_cases']+=1
                # Singleton intervals do not need paid queries; positive weights naturally remove them.
                unit=int(m[direct].sum(1).min());weighted=int((m[direct]@costs).min());assert unit==int(m[g].sum(1).min());assert weighted==int((m[g]@costs).min());ct['unit_optimum_checks']+=1;ct['weighted_optimum_checks']+=1
                q,ok,ll,uu=online(l,u,y,z,k);mask=sum(1<<i for i in q);assert ok and direct[mask] and len(q)==len(set(q));ct['adaptive_certificate_checks']+=1
                assert unit<=len(q)<=2*unit;ct['adaptive_ratio_checks']+=1;ct['adaptive_equals_optimum']+=int(len(q)==unit);ct['adaptive_ratio_two']+=int(unit>0 and len(q)==2*unit);ct['max_adaptive_queries']=max(ct['max_adaptive_queries'],len(q))
                if unit>0 and len(q)==2*unit and example is None:example={'n':n,'loss':k,'L':l.tolist(),'U':u.tolist(),'truth':y.tolist(),'assigned':z.tolist(),'offline_min':unit,'adaptive_queries':q}
                detail.append({'n':n,'loss':k,'trial':r,'offline_min_unit':unit,'offline_weighted_cost':weighted,'adaptive_queries':len(q),'forced':len(force),'residual_edges':len(rem)})
    return ct,detail,example

def historical(parent):
    z=checked_zip(parent,PARENT_SHA);nested=checked_zip(z.read('inputs/32b_PV_R256_GATE_ELPVPower_S2_S4_Reconstruction_20261208.zip'),NESTED_SHA)
    rows=list(csv.DictReader(io.StringIO(nested.read('results/assignment_pairs.csv').decode())));assert len(rows)==527
    assert len({(r['unit'],r['first'],r['second']) for r in rows})==210 and len({r['unit'] for r in rows})==10 and len({(r['unit'],r['rep']) for r in rows})==100
    prior={F(r['radius_pp']):r for r in csv.DictReader(io.StringIO(z.read('results/run/historical_box_sweep.csv').decode()))}
    detail=[];summary=[];checks=0;parity=0
    for rad in RADII:
        for k in (1,2):
            arr=[]
            for j,row in enumerate(rows):
                c=F(row['true_m']);r=F(row['true_r']);a=F(row['mhat'])-F(row['rhat']);b=F(row['mhat'])+F(row['rhat']);l=(c-r-rad,c+r-rad);u=(c-r+rad,c+r+rad);p=(a,b);f=pair_formula(l,u,a,b,k)
                assert f[0]==direct_pair_no(l,u,p,k);checks+=1
                for i in (0,1):
                    o=1-i
                    if k==1:
                        # Independent direct-loss evaluation at physical endpoints, loss breakpoints, and half of clipped opponent span.
                        mid=(max(a,min(b,l[o]))+max(a,min(b,u[o])))/2
                        pts=sorted({l[i],u[i],clamp(a,l[i],u[i]),clamp(b,l[i],u[i]),clamp(mid,l[i],u[i])})
                    else:pts=sorted({l[i],u[i],clamp((l[o]+u[o])/2,l[i],u[i])})
                    assert f[i+1]==direct_pair_one(l,u,p,k,i,pts);checks+=1
                v1=min(f[1:3]);assert v1<=f[0];amb=(u[0]>l[1] and u[1]>l[0]);arr.append((f[0],v1,amb,b>a,f[1],f[2]));detail.append({'radius_pp':str(rad),'loss':k,'appearance_index':j,'no_query':str(f[0]),'query_first':str(f[1]),'query_second':str(f[2]),'one_query_optimum':str(v1),'ambiguous_order':int(amb),'distinct_forecasts':int(b>a)})
            zcount=sum(x[0]==0 for x in arr)
            expected=int(prior[rad]['zero_robust_mae' if k==1 else 'zero_robust_mse']);assert zcount==expected,(rad,k,zcount,expected);parity+=1
            for tau in TAUS:
                ns=[next(i for i,v in enumerate([x[0],x[1],F(0)]) if v<=tau) for x in arr]
                d=[i for i,x in enumerate(arr) if x[3]]
                summary.append({'radius_pp':float(rad),'loss':'MAE' if k==1 else 'MSE','tolerance':float(tau),'appearances':len(arr),'zero_queries':ns.count(0),'one_query':ns.count(1),'two_queries':ns.count(2),'total_hypothetical_scalar_reveals':sum(ns),'distinct_forecast_appearances':len(d),'distinct_ambiguous_zero_query':sum(arr[i][2] and ns[i]==0 for i in d),'mean_no_query_regret':float(sum(x[0] for x in arr)/len(arr)),'mean_one_query_regret':float(sum(x[1] for x in arr)/len(arr)),'strict_one_query_improvement':sum(x[1]<x[0] for x in arr)})
    return summary,detail,{'direct_pair_checks':checks,'RA1_zero_query_count_matches':parity,'appearances':527,'distinct_pairs':210,'modules':10,'dependent_rosters':100,'scope':'Stipulated measured-center boxes; ideal exact scalar queries, not actual EL or independent observations.'}

def dump(p,d):p.write_text(json.dumps(d,indent=2,sort_keys=True,allow_nan=False)+'\n')
def table(p,rows):
    with p.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main():
    ap=argparse.ArgumentParser();ap.add_argument('parent',type=Path);ap.add_argument('out',type=Path);a=ap.parse_args();a.out.mkdir(parents=True,exist_ok=False)
    b=a.parent.read_bytes();checked_zip(b,PARENT_SHA)
    s,ex=pair_synthetic();g,gd,eg=graph_synthetic();h,hd,hq=historical(b)
    dump(a.out/'pair_QA.json',s);dump(a.out/'graph_QA.json',g);dump(a.out/'historical_QA.json',hq);dump(a.out/'examples.json',{'pair':ex,'adaptive_ratio_two':eg});table(a.out/'synthetic_graph_checks.csv',gd);table(a.out/'historical_summary.csv',h);table(a.out/'historical_private_appearances.csv',hd)
    print(json.dumps({'pair':s,'graph':g,'historical':hq},indent=2));print('PASS_CONDITIONAL_QUERY_MATHEMATICS_ONLY')
if __name__=='__main__':main()
