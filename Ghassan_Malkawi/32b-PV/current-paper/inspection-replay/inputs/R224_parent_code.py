from pathlib import Path
import numpy as np,pandas as pd, math, hashlib, json, argparse, platform
from functools import lru_cache
P=Path(__file__).resolve().parent
NSEEDS=100
FS=[.1,.2,.3]; BS=[.2,.4,.6,.8]
def frac_low(x,k):
    x=np.asarray(x); t=np.partition(x,k-1)[k-1]; w=(x<t).astype(float); eq=x==t; w[eq]=(k-w.sum())/eq.sum()
    assert abs(w.sum()-k)<1e-10 and (w>=0).all() and (w<=1).all()
    return w

def frac_independent(x,k):
    # Independent rank-block implementation, via unique sorted values and counts.
    u,inv,cnt=np.unique(x,return_inverse=True,return_counts=True); start=np.cumsum(cnt)-cnt
    return (np.clip(k-start,0,cnt)/cnt)[inv]

def get_data():
    p=pd.read_csv(P/'inputs/R220_sandia_predictions.csv',dtype={'Mod_ID':str,'Make':str}); q=pd.read_csv(P/'inputs/R221_ELPVPower_predictions.csv'); s=pd.read_csv(P/'inputs/R221_ELPVPower_omit_nominal_predictions.csv')
    a=[]
    for (cohort,split),v in p.groupby(['cohort','split']):
        w=v.rename(columns={'Mod_ID':'unit','source_csv_0_based_row':'row','target':'y','held':'batch','image':'imageonly','subgroup_gate':'known_gate','subgroup_request':'known_request','consistency_gate':'pool_gate','consistency_request':'pool_request'}).copy()
        assert len(w)==(461 if cohort=='all_461' else 460) and w.unit.nunique()==337 and w.row.is_unique
        assert w.groupby('unit').batch.nunique().max()==1 and w.groupby('unit').Make.nunique().max()==1
        assert np.max(abs(w.y-100*w.target_ratio))<1e-10
        if split=='make_grouped':assert w.groupby('batch').Make.nunique().max()==1
        a.append(('Sandia',cohort,split,2,w))
    for name,pv in [('primary',q),('omit_nominal',s)]:
        for proto,v in pv.groupby('protocol'):
            w=v.rename(columns={'module_id':'unit','row_id':'row','outer':'batch','EL':'imageonly','known_type':'known_gate','known_type_request':'known_request','pooled_consistency':'pool_gate','pooled_consistency_request':'pool_request'}).copy()
            w['batch']=w.batch.astype(str)
            assert len(w)==719 and w.unit.nunique()==137 and w.row.is_unique and w.groupby('unit').batch.nunique().max()==1
            if proto=='source_5fold':assert (w.batch.astype(int)==w.fold).all()
            if proto=='type_holdout':assert (w.batch==w.module_type).all()
            a.append(('ELPVPower',name,proto,1,w))
    assert q[['row_id','module_id','y','protocol','outer']].equals(s[['row_id','module_id','y','protocol','outer']])
    return a

def route(meta,combined,b,k,rule,rng,priority):
    n=len(meta); rank=np.sort(meta); cut=(rank[k-1]+rank[k])/2 if k<n else rank[-1]
    if rule=='boundary': key=abs(meta-cut); idx=np.lexsort((priority,key))[:b]
    elif rule=='risk_first':idx=np.lexsort((priority,meta))[:b]
    elif rule=='random':idx=rng.permutation(n)[:b]
    else:raise ValueError(rule)
    r=np.zeros(n,dtype=bool);r[idx]=True;assert r.sum()==b
    return np.where(r,combined,meta),r

@lru_cache(maxsize=None)
def seeded_orders(n):
    priorities=[]; permutations=[]
    for seed in range(NSEEDS):
        rng=np.random.default_rng(np.random.SeedSequence([224,seed]));priorities.append(rng.permutation(n));permutations.append(rng.permutation(n))
    return np.stack(priorities),np.stack(permutations)

def batch_route(meta,combined,b,k,rule):
    n=len(meta);priority,permutations=seeded_orders(n)
    if rule=='random':order=permutations
    else:
        rank=np.sort(meta);cut=(rank[k-1]+rank[k])/2 if k<n else rank[-1]
        key=abs(meta-cut) if rule=='boundary' else meta
        order=np.lexsort((priority,np.broadcast_to(key,priority.shape)),axis=1)
    rr=np.zeros((NSEEDS,n),bool);rr[np.arange(NSEEDS)[:,None],order[:,:b]]=True
    return np.where(rr,combined,meta),rr

def evaluate(y,pred,k,truth):
    w=frac_low(pred,k); ref=frac_independent(pred,k); assert np.array_equal(w,ref)
    regret=(w@y-truth@y)/k; hits=w@truth
    refreg=((100-y)@truth-(100-y)@w)/k
    assert abs(regret-refreg)<1e-10 and regret>=-1e-10 and -1e-10<=hits<=k+1e-10
    return max(0.,float(regret)),float(hits),float(abs(y-pred).sum()),w

def main(out):
    out.mkdir(parents=True,exist_ok=True); rows=[]; decisions=[]; qa={'batch_count':0,'evaluations':0,'independent_fractional_checks':0,'budget_checks':0,'regret_checks':0,'target_invariance_checks':0,'input_sha256':{p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted((P/'inputs').glob('*.csv'))}}
    for source,cohort,proto,mult,d in get_data():
      for record in ['first','last']:
        d1=d.sort_values('row',ascending=record=='first').drop_duplicates('unit').copy();assert len(d1)==d.unit.nunique()
        for batch,g in d1.groupby('batch',sort=True):
          g=g.sort_values('unit').reset_index(drop=True);n=len(g);y=g.y.to_numpy(float);m=g.metadata.to_numpy(float);c=g.combined.to_numpy(float);i=g.imageonly.to_numpy(float); assert np.isfinite(np.r_[y,m,c,i]).all()
          qa['batch_count']+=1
          for f in FS:
            k=math.ceil(f*n); truth=frac_low(y,k);assert np.array_equal(truth,frac_independent(y,k));qa['independent_fractional_checks']+=1
            fixed=[('metadata',m,np.zeros(n,bool)),('combined',c,np.ones(n,bool)),('image_only',i,np.ones(n,bool))]
            if g.known_gate.notna().all() and not ((source=='ELPVPower' and proto=='type_holdout') or (source=='Sandia' and proto=='make_grouped')):
                fixed.append(('known_group_gate',g.known_gate.to_numpy(float),g.known_request.to_numpy(bool)))
            fixed.append(('pooled_consistency',g.pool_gate.to_numpy(float),g.pool_request.to_numpy(bool)))
            for rule,pred,r in fixed:
                if rule=='known_group_gate' or rule=='pooled_consistency':assert np.allclose(pred,np.where(r,c,m),rtol=0,atol=1e-10)
                regret,hits,maesum,w=evaluate(y,pred,k,truth);qa['evaluations']+=1;qa['regret_checks']+=1;qa['independent_fractional_checks']+=1
                rows.append([source,cohort,proto,record,batch,f,k,n,rule,-1,1,r.sum(),r.sum()*mult,regret,hits,maesum])
                if record=='first' and f==.2:
                    for j in range(n):decisions.append([source,cohort,proto,batch,rule,-1,0,g.unit[j],g.row[j],y[j],m[j],c[j],int(r[j]),pred[j],w[j],truth[j]])
            # Vectorized replay of the same 100 seeded requests and tied selections.
            for budget in BS:
                b=min(n,math.ceil(budget*n))
                for rule in ['boundary','risk_first','random']:
                    pp,rr=batch_route(m,c,b,k,rule)
                    cut=np.partition(pp,k-1,axis=1)[:,k-1,None]; strict=pp<cut; tied=pp==cut
                    ww=strict.astype(float)+tied*((k-strict.sum(axis=1))/tied.sum(axis=1))[:,None]
                    # Independent rank-count expression, using sorted position blocks.
                    ordered=np.sort(pp,axis=1); lo=(ordered[:,None,:]<pp[:,:,None]).sum(axis=2); eq=(ordered[:,None,:]==pp[:,:,None]).sum(axis=2)
                    w2=np.clip(k-lo,0,eq)/eq
                    assert np.array_equal(ww,w2) and np.allclose(ww.sum(axis=1),k) and (rr.sum(axis=1)==b).all()
                    reg=(ww@y-truth@y)/k; r2=((100-y)@truth-ww@(100-y))/k
                    hits=ww@truth; mae=np.abs(pp-y).sum(axis=1)
                    assert (reg>=-1e-10).all() and np.max(abs(reg-r2))<1e-10 and (hits>=-1e-10).all() and (hits<=k+1e-10).all()
                    qa['budget_checks']+=NSEEDS;qa['evaluations']+=NSEEDS;qa['regret_checks']+=NSEEDS;qa['independent_fractional_checks']+=NSEEDS
                    rng2=np.random.default_rng(np.random.SeedSequence([224,0])); pri2=rng2.permutation(n);mutated_y=y[::-1]+12345; pred2,r2=route(m,c,b,k,rule,rng2,pri2)
                    assert np.array_equal(pp[0],pred2) and np.array_equal(rr[0],r2) and np.array_equal(ww[0],frac_low(pred2,k))
                    evaluate(mutated_y,pred2,k,frac_low(mutated_y,k));qa['target_invariance_checks']+=1
                    if record=='first' and f==.2 and budget==.4:
                        for j in range(n):decisions.append([source,cohort,proto,batch,rule,budget,0,g.unit[j],g.row[j],y[j],m[j],c[j],int(rr[0,j]),pp[0,j],ww[0,j],truth[j]])
                    rows.append([source,cohort,proto,record,batch,f,k,n,rule,budget,NSEEDS,b,b*mult,np.maximum(reg,0).mean(),hits.mean(),mae.mean()])
    bcols=['source','cohort','protocol','record_rule','batch','inspection_fraction','inspection_slots','modules','policy','nominal_image_fraction','seeds','requests','image_inputs','regret_pp_per_slot','hits','absolute_error_sum_pp'];df=pd.DataFrame(rows,columns=bcols)
    df.to_csv(out/'batch_metrics.csv',index=False,float_format='%.14g')
    pd.DataFrame(decisions,columns=['source','cohort','protocol','batch','policy','nominal_image_fraction','seed','module','source_row','true_pp','metadata_pp','combined_pp','request','final_pp','inspection_credit','oracle_credit']).to_csv(out/'decision_ledger_seed0.csv',index=False,float_format='%.14g')
    summ=[]
    keys=['source','cohort','protocol','record_rule','inspection_fraction','policy','nominal_image_fraction']
    for key,g in df.groupby(keys,sort=True):
        n=int(g.modules.sum());k=int(g.inspection_slots.sum());r=int(g.requests.sum());s=(g.regret_pp_per_slot*g.inspection_slots).sum()/k
        summ.append([*key,len(g),n,k,r,int(g.image_inputs.sum()),r/n,s,g.regret_pp_per_slot.mean(),g.hits.sum()/k,g.absolute_error_sum_pp.sum()/n])
    sf=pd.DataFrame(summ,columns=keys+['batches','modules','inspection_slots','requests','image_inputs','actual_request_fraction','slot_weighted_regret_pp','equal_batch_regret_pp','hit_fraction','module_MAE_pp']);sf.to_csv(out/'summary.csv',index=False,float_format='%.14g')
    for row in sf.itertuples(index=False):
        g=df
        for key in keys:g=g[g[key]==getattr(row,key)]
        val=np.mean(np.repeat(g.regret_pp_per_slot.to_numpy(),g.inspection_slots.to_numpy(int)));assert abs(val-row.slot_weighted_regret_pp)<1e-10
    qa['aggregate_checks']=len(sf);qa['python']=platform.python_version();qa['numpy']=np.__version__;qa['pandas']=pd.__version__
    (out/'QA.json').write_text(json.dumps(qa,indent=2)+'\n');print(json.dumps(qa,indent=2))
    print(sf[(sf.record_rule=='first')&(sf.inspection_fraction==.2)&((sf.nominal_image_fraction==.4)|(sf.nominal_image_fraction==-1))].to_string(index=False))
if __name__=='__main__':
    a=argparse.ArgumentParser();a.add_argument('--out',type=Path,default=P/'results');main(a.parse_args().out)
