"""Private saved-forecast replay. Floating-point analytic curves; exact-decimal graph tests.
No fits. Run python run_r258.py from any directory."""
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict,deque
from itertools import combinations,product
import hashlib,json,platform
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent; IN=ROOT/'inputs'; OUT=ROOT/'results'; OUT.mkdir(exist_ok=True)
qa=defaultdict(int); err=defaultdict(float)
def check(a,b,key,atol=2e-9,rtol=2e-10):
    aa,bb=np.asarray(a),np.asarray(b); dif=np.max(np.abs(aa-bb)) if aa.size else 0.
    err[key]=max(err[key],float(dif)); qa[key]+=int(aa.size)
    assert np.allclose(aa,bb,atol=atol,rtol=rtol),(key,dif)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def classify(lo,hi,tol=1e-10):
    if hi < -tol:return 'improves throughout'
    if lo > tol:return 'worsens throughout'
    if lo < -tol and hi > tol:return 'changes sign'
    if abs(lo)<=tol and abs(hi)<=tol:return 'zero within reporting tolerance'
    return 'includes zero / one-sided'
def interval(a,b):return (min(a,b),max(a,b))
def bounds(p,n,e,l,path):
    if path=='P':return tuple((1-l)*a+l*b for a,b in zip(interval(n[p[0]],n[p[1]]),interval(e[p[0]],e[p[1]])))
    return interval((1-l)*n[p[0]]+l*e[p[0]],(1-l)*n[p[1]]+l*e[p[1]])
def graph_components(edges):
    adj=defaultdict(list)
    for i,(u,v) in enumerate(edges):
        assert u!=v
        adj[u].append((v,i));adj[v].append((u,i))
    seen=set();out=[]
    for u in sorted(adj):
        if u in seen:continue
        nodes={u};ei=set();todo=[u];seen.add(u)
        while todo:
            x=todo.pop()
            for v,i in adj[x]:
                ei.add(i)
                if v not in seen:seen.add(v);nodes.add(v);todo.append(v)
        out.append((sorted(nodes),sorted(ei)))
    return adj,out

def feasible(edges,ends,adj,nodes,idx,rule=None):
    """Every connected component has at most two distinct complete assignments.
    rule: scores by node; strict endpoints fixed; ties free at this step.
    Return feasible assignments, first conflict witness for each rejected start."""
    start=nodes[0]; seeds=sorted(set(ends[adj[start][0][1]])); solutions=[]; fail=[]
    for z in seeds:
        vals={start:z};todo=[start];bad=None
        while todo and not bad:
            u=todo.pop()
            for v,i in adj[u]:
                lo,hi=ends[i];a=vals[u]
                if a!=lo and a!=hi:bad=(u,v,i,'node not in endpoints',str(a),str(lo),str(hi));break
                b=hi if a==lo else lo
                if rule is not None and rule[u]!=rule[v] and ((rule[u]<rule[v] and a!=lo) or (rule[u]>rule[v] and a!=hi)):
                    bad=(u,v,i,'fixed order conflict',str(a),str(lo),str(hi));break
                if v in vals:
                    if vals[v]!=b:bad=(u,v,i,'shared node conflict',str(vals[v]),str(b),'');break
                else:vals[v]=b;todo.append(v)
        if bad:fail.append(bad)
        else:
            assert set(vals)==set(nodes);solutions.append(vals)
    return solutions,fail

def consistency(edges,n,e,meta):
    adj,components=graph_components(edges);out=[];witness=[]
    for lam,path in product([F(0),F(1,2),F(1)],['P','O']):
        ends=[bounds(p,n,e,lam,path) for p in edges]
        # All values exact rationals read from serialized decimals, not inferred precision.
        for name,rule in [('free',None),('N',n),('E',e)]:
            for c,(nodes,idx) in enumerate(components):
                sols,fail=feasible(edges,ends,adj,nodes,idx,rule)
                nondeg_ties=sum(ends[i][0]!=ends[i][1] and rule is not None and rule[edges[i][0]]==rule[edges[i][1]] for i in idx)
                # two distinct solutions necessarily reverse every nondegenerate edge; 1/2 mixture works.
                fair=(bool(sols) and (nondeg_ties==0 or len(sols)==2)) if rule is not None else None
                # Direct check incident strict values for a concrete shared-node witness.
                conflict_nodes=[]
                for u in nodes:
                    val=[]
                    for v,i in adj[u]:
                        lo,hi=ends[i]
                        if rule is None:continue
                        if rule[u]!=rule[v] or lo==hi:val.append((i,lo if rule[u]<rule[v] or lo==hi else hi))
                    if len(set(a for i,a in val))>1:
                        conflict_nodes.append(u)
                        if not sols and len(witness)<1000:
                            i,a=val[0];j,b=next((j,b) for j,b in val if b!=a)
                            witness.append(meta|dict(lam=str(lam),path=path,rule=name,component=c,node=u,edge1=str(edges[i]),edge2=str(edges[j]),value1=str(a),value2=str(b),kind='strict incident values differ'))
                if not sols and not conflict_nodes and len(witness)<1000:
                    witness.append(meta|dict(lam=str(lam),path=path,rule=name,component=c,node=nodes[0],edge1='',edge2='',value1='',value2='',kind='no propagated realization: '+str(fail)))
                out.append(meta|dict(lam=str(lam),path=path,rule=name,component=c,nodes=len(nodes),edges=len(idx),realizations=len(sols),feasible=bool(sols),nondegenerate_ties=nondeg_ties,fair_marginals=fair,strict_conflict_nodes=len(conflict_nodes)))
    return out,witness

def load(source,rep,model,context):
    if source=='INFINITY':
        file=IN/f'INFINITY_{rep}_predictions.csv';d=pd.read_csv(file,dtype=str);d=d[(d.scheme=='LOGO')&(d.model==model)&d.arm.isin(['N','RC'])].copy()
        d=d.rename(columns={'module_id':'key','aging_group_id':'group','held_key':'fold','measured_loss_pp':'actual','predicted_loss_pp':'predicted'});d['current']='same_cycle_per_pair'; arms=['N','RC'];p=pd.read_csv(IN/'INFINITY_pairs.csv',dtype=str);base=pd.read_csv(IN/f'INFINITY_{rep}_pair_metrics.csv');base=base[base.model==model].set_index('rule');cols=['mae_regret_pp','mse_regret_pp2'];expected=31
    else:
        arms=['U','UE'] if context=='mask withheld' else ['N','E' if source=='Mateo' else 'EL']; d=pd.read_csv(IN/f'{source}_predictions.csv',dtype=str);d=d[(d.scheme==('LOCL' if source=='Mateo' else 'LODO'))&(d['transform']==rep)&(d.model==model)&d.arm.isin(arms)].rename(columns={'held':'fold'}).copy();expected=855 if source=='Mateo' else 76
        base=pd.read_csv(IN/f'{source}_pair_metrics.csv');base=base[(base['transform']==rep)&(base.model==model)&(base.contrast==arms[1]+'-'+arms[0])].set_index('rule');cols=['group_equal_MAE_regret','group_equal_MSE_regret']
    key=['key','group','fold','current','actual'];assert not d.duplicated(key+['arm']).any(); assert (d['group']==d['fold']).all(),(source,'fold/group mismatch')
    x=d.pivot(index=key,columns='arm',values='predicted').reset_index();assert len(x)==expected and not x.isna().any().any() and not x.key.duplicated().any()
    x=x.set_index('key',drop=False); n={k:F(v) for k,v in x[arms[0]].items()};e={k:F(v) for k,v in x[arms[1]].items()};y={k:F(v) for k,v in x.actual.items()}
    edges=[];groups=[]
    if source=='INFINITY':
        for row in p.itertuples():
            u,v=row.module_i,row.module_j; assert x.loc[u,'group']==x.loc[v,'group']==row.aging_group_id and x.loc[u,'fold']==x.loc[v,'fold'];edges.append((u,v));groups.append(row.aging_group_id)
    else:
        for _,g in x.groupby(['group','current'] if source=='Mateo' else ['group']):
            for u,v in combinations(g.index,2):
                assert x.loc[u,'fold']==x.loc[v,'fold'];edges.append((u,v));groups.append(x.loc[u,'group'])
    assert len(edges)=={'INFINITY':27,'Mateo':2655,'Polenghi':1422}[source]
    assert len(set(groups))=={'INFINITY':11,'Mateo':24,'Polenghi':2}[source]
    return x,edges,np.array(groups),n,e,y,arms,base,cols

def curve_calc(a,b,c,gidx,path):
    y=np.sort(a,axis=1);nb=np.sort(b,axis=1);ec=np.sort(c,axis=1)
    sn=np.sign(b[:,1]-b[:,0]);se=np.sign(c[:,1]-c[:,0]);dq=(sn-se)*np.sign(a[:,1]-a[:,0])/2
    v=ec-nb if path=='P' else c-b;start=nb if path=='P' else b
    # Sufficient roots including all pairs, not only dq!=0.
    roots=[0.,1.]
    def add(numer,denom):
        active=(denom!=0)&(dq!=0);z=numer[active]/denom[active];roots.extend(z[(z>0)&(z<1)])
    for i,j in product(range(2),repeat=2):add(y[:,j]-start[:,i],v[:,i])
    if path=='O':add(start[:,1]-start[:,0],v[:,0]-v[:,1])
    roots=np.unique(roots);ng=gidx.max()+1;gcounts=np.bincount(gidx);W=np.eye(ng)[gidx]/gcounts[gidx,None]
    vals=[];gvals=[];direct=[];nviol=0
    for batch in np.array_split(roots,max(1,int(np.ceil(len(roots)/64)))):
        t=batch[:,None,None];z=start[None,:,:]+t*v[None,:,:];z=np.sort(z,axis=2)
        p1=np.maximum(0,np.minimum(y[:,1],z[:,:,1])-np.maximum(y[:,0],z[:,:,0]));p2=(y[:,1]-y[:,0])*(z[:,:,1]-z[:,:,0]);p=np.stack([p1,p2],axis=2)*dq[None,:,None]
        gv=np.stack([p[:,:,k]@W for k in (0,1)],axis=2);vv=gv.mean(axis=1)
        # Direct scoring (subtract edge losses BEFORE group aggregation to avoid cancellation).
        diff=[]
        for power in (1,2):
            low=(np.abs(a[None,:,:]-z)**power).mean(axis=2);high=(np.abs(a[None,:,:]-z[:,:,::-1])**power).mean(axis=2)
            ln=(1+sn)/2*low+(1-sn)/2*high;le=(1+se)/2*low+(1-se)/2*high
            diff.append(le-ln)
        d=np.stack(diff,axis=2)
        check(d,p,'direct_edge_scores',atol=5e-8,rtol=5e-10)
        check(np.stack([d[:,:,k]@W for k in (0,1)],axis=2),gv,'direct_group_scores',atol=5e-8,rtol=5e-10)
        # Compare inclusion and equal centers, regardless of sign.
        if path=='O':
            zp=nb[None,:,:]+t*(ec-nb)[None,:,:]
            check(z.mean(axis=2),zp.mean(axis=2),'same_centers');assert np.all(z[:,:,0]>=zp[:,:,0]-1e-9) and np.all(z[:,:,1]<=zp[:,:,1]+1e-9);qa['inclusion_checks']+=z.shape[0]*z.shape[1]
        vals.append(vv);gvals.append(gv)
    return roots,np.concatenate(vals),np.concatenate(gvals)

def extrema(roots,v):
    lo,hi=float(v.min()),float(v.max());return dict(minimum=lo,maximum=hi,lambda_min=float(roots[v.argmin()]),lambda_max=float(roots[v.argmax()]),classification=classify(lo,hi))

def run():
    summary=[];curves=[];group_rows=[];omit=[];graph=[];witness=[];own_obs=[];mask_checks=[];old=pd.read_csv(IN/'R257_summary.csv');order=[]
    for source,reps,context in [('INFINITY',['full_raw','center80_raw','full_normalized'],'standard'),('Mateo',['full','center80'],'mask known'),('Polenghi',['full','center80'],'standard'),('Mateo',['full','center80'],'mask withheld')]:
      for rep,model in product(reps,['ExtraTrees','Ridge_10']):
        x,edges,groups,n,e,y,arms,base,cols=load(source,rep,model,context)
        meta=dict(source=source,representation=rep,model=model,context=context)
        glabel,gidx=np.unique(groups,return_inverse=True);ng=len(glabel);w=1/np.bincount(gidx)[gidx]/ng;check(w.sum(),1,'weight_sum');order.append(meta)
        if source=='Mateo':
            # all four arms must share exactly the observed keys/folds/target/current.
            xx,*_=load(source,rep,model,'mask known' if context=='mask withheld' else 'mask withheld')
            fields=['key','group','fold','current','actual'];assert x[fields].equals(xx[fields]);qa['mask_support_rows']+=len(x)
        a,b,c=[np.array([[float(d[u]),float(d[v])] for u,v in edges]) for d in (y,n,e)]
        # no near-duplicate forecast source value lost by decimal->double conversion
        for d,z in [(n,b),(e,c),(y,a)]: assert all(((d[u]>d[v])-(d[u]<d[v]))==int(np.sign(z[i,0]-z[i,1])) for i,(u,v) in enumerate(edges))
        # own actual point prediction losses on all archived observations (separate estimand)
        yy=x.actual.astype(float)
        for j,power in enumerate([1,2]):
            g1=((x[arms[0]].astype(float)-yy).abs()**power).groupby(x.group).mean();g2=((x[arms[1]].astype(float)-yy).abs()**power).groupby(x.group).mean()
            own_obs.append(meta|dict(loss=['MAE','MSE'][j],observations=len(x),groups=x.group.nunique(),own_N=g1.mean(),own_E=g2.mean(),delta=g2.mean()-g1.mean()))
        g,ww=consistency(edges,n,e,meta);graph.extend(g);witness.extend(ww)
        for path in ['P','O']:
            r,v,gv=curve_calc(a,b,c,gidx,path)
            for j,power in enumerate([1,2]):
                l=['MAE','MSE'][j];oN=w@((np.abs(a-b)**power).mean(axis=1));oE=w@((np.abs(a-c)**power).mean(axis=1));m=meta|dict(path=path,loss=l,pairs=len(edges),groups=ng)
                s=extrema(r,v[:,j]);row=m|s|dict(breakpoints=len(r),delta0=float(v[0,j]),delta1=float(v[-1,j]),own_N=float(oN),own_E=float(oE),own_delta=float(oE-oN));summary.append(row)
                if context!='mask withheld':
                    prev=old[(old.source==source)&(old.representation==rep)&(old.model==model)&(old.loss==l)].iloc[0]
                    for k,val in [('delta0',prev.delta_order_N),('delta1',prev.delta_order_EL),('own_N',prev.L_NN),('own_E',prev.L_EE)]:check(row[k],val,'parent_endpoint_readbacks')
                    if path=='P':
                        for k in ['minimum','maximum']:check(row[k],prev[k],'parent_extrema_readbacks')
                if path=='O':
                    # also read archived fixed-N metrics in withheld-mask context.
                    sortedb=np.sort(b,axis=1);sortedy=np.sort(a,axis=1);truth=np.sign(a[:,1]-a[:,0]);pen=np.maximum(0,np.minimum(sortedy[:,1],sortedb[:,1])-np.maximum(sortedy[:,0],sortedb[:,0])) if power==1 else np.ptp(sortedy,axis=1)*np.ptp(sortedb,axis=1)
                    for arm,zz in [(arms[0],b),(arms[1],c)]:
                        q=(1-truth*np.sign(zz[:,1]-zz[:,0]))/2
                        if arm in base.index:check(w@(q*pen),base.loc[arm,cols[j]],'original_fixed_N_metrics')
                for t,val in zip(r,v[:,j]):curves.append(m|dict(lam=t,contrast=val))
                for i,gname in enumerate(glabel):
                    group_rows.append(m|dict(group=gname,group_pairs=int(np.sum(gidx==i)),delta0=gv[0,i,j],delta1=gv[-1,i,j],own_N=float(np.mean((np.abs(a[gidx==i]-b[gidx==i])**power).mean(axis=1))),own_E=float(np.mean((np.abs(a[gidx==i]-c[gidx==i])**power).mean(axis=1))))|extrema(r,gv[:,i,j]))
                for k in range(1,min(2,ng-1)+1):
                    for drop in combinations(range(ng),k):
                        va=(gv[:,:,j].sum(axis=1)-gv[:,drop,j].sum(axis=1))/(ng-k);omit.append(m|dict(omitted=';'.join(glabel[list(drop)]),n_omitted=k,delta0=va[0],delta1=va[-1])|extrema(r,va))
        print(meta,flush=True)
    for name,rows in [('summary',summary),('curves',curves),('group_results',group_rows),('omissions',omit),('graph_checks',graph),('graph_witnesses',witness),('own_observation_losses',own_obs)]:pd.DataFrame(rows).to_csv(OUT/(name+'.csv'),index=False,float_format='%.15g')
    pd.DataFrame(graph).groupby(['source','representation','model','context','lam','path','rule']).agg(components=('component','size'),shared_components=('edges',lambda v:sum(v>1)),failed_components=('feasible',lambda v:sum(~v)),strict_conflict_nodes=('strict_conflict_nodes','sum'),nondegenerate_ties=('nondegenerate_ties','sum'),fair_marginal_failures=('fair_marginals',lambda v:sum(x==False for x in v))).reset_index().to_csv(OUT/'graph_summary.csv',index=False)
    result=dict(status='PASS',configurations=len(order),loss_path_configurations=len(summary),checks=dict(qa),maximum_absolute_differences=dict(err),scope='Finite archived forecast contrasts, analytic breakpoints in floating point; graph checks exact serialized decimals only at lambda 0,1/2,1. No refit/physical validation.',environment={'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__},inputs={p.name:sha(p) for p in sorted(IN.glob('*'))});(OUT/'QA.json').write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps(result,indent=2))
if __name__=='__main__':run()
