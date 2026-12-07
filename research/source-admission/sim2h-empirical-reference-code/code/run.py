"""SIM2-H finite reference-code deletion. No raw data redistribution."""
import argparse, csv, hashlib, io, json, math, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
R254='e5125c9f82e6f52665e7b585304e74c764cbaacfcfb74533ea0da57348eb37d4'
R255='c93344a0be2e11ae9da11fe80c06732004cf1fbbc5915ea99bace1bb0b75a460'
KEY=['sample','measurement','side','irradiation']
LABELS=['0','I','V','FF']; TOL=1e-10

def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def verify_zip(p,expected):
    assert sha(p)==expected,(p,sha(p));z=zipfile.ZipFile(p);assert z.testzip() is None
    manifest={}
    for l in z.read('SHA256SUMS.txt').decode().splitlines():
        h,n=l.split('  ',1);assert n not in manifest;manifest[n]=h;assert hashlib.sha256(z.read(n)).hexdigest()==h,n
    assert set(manifest)==set(z.namelist())-{'SHA256SUMS.txt'}
    return z,len(manifest)

def load(r254,r255):
    z,n=verify_zip(r254,R254);w,m=verify_zip(r255,R255)
    assert hashlib.sha256(w.read('parent_R254.zip')).hexdigest()==R254
    endpoints=pd.read_csv(z.open('out_trim/endpoints.csv'),keep_default_na=False)
    prev=pd.read_csv(z.open('out_trim/condition_results.csv'),keep_default_na=False)
    prev_alt=pd.read_csv(z.open('out_trim/all_alternatives.csv'),keep_default_na=False)
    assert len(endpoints)==4680 and set(endpoints.status)=={'KEEP'}
    assert len(prev)==2480 and set(prev.status)=={'KEEP'} and len(prev_alt)==22320
    return z,endpoints,prev,prev_alt,n,m

def lab(q):
    i,v,t=q
    if t<=0:return {'0'}
    x=(i,v,t-i-v);mx=max(x)
    return {k for k,val in zip(LABELS[1:],x) if mx-val<=TOL}

def enc(s):return '|'.join(k for k in LABELS if k in s)
def decode(s):return set(s.split('|'))
def save(rows,p):pd.DataFrame(rows).to_csv(p,index=False,float_format='%.15g',lineterminator='\n')

def main(r254,r255,out):
    out.mkdir(parents=True,exist_ok=False);z,e,old,olda,n,m=load(r254,r255)
    olddict={tuple(getattr(r,k) for k in KEY+['representation','power']):r for r in old.itertuples(index=False)}
    oldalts={tuple(getattr(r,k) for k in KEY+['representation','power','ref_trace','current_trace']):r for r in olda.itertuples(index=False)}
    ed={tuple(getattr(r,k) for k in KEY+['representation','trace']):np.array([r.Isc_A,r.Voc_V,r.Pmp_W,r.Pmp_linear_W]) for r in e.itertuples(index=False)}
    assert len(ed)==4680
    keys=sorted(set(tuple(x) for x in e[KEY].itertuples(index=False,name=None) if x[1]!='ref'))
    assert len(keys)==620 and len({k[0] for k in keys})==20
    pairrows=[];tracerows=[];keyrows=[];matched_checks=0;maxq=0.
    for rep in ['I','V']:
      for power,pcol in [('sampled',2),('linear',3)]:
        for key in keys:
          sample,stage,side,code=key;base=dict(zip(KEY,key),representation=rep,power=power);parent=olddict[key+(rep,power)];base['family']=parent.family
          joint_match=set();joint_delete=set();nominal={};wrong=[];nomloss={}
          for ct in range(3):
            cur=ed[key+(rep,ct)][[0,1,pcol]];lp=[];lm=[];sm=set();sd=set()
            for rc in 'abcde':
              for rt in range(3):
                ref=ed[(sample,'ref',side,rc,rep,rt)][[0,1,pcol]]
                q=100*np.log(ref/cur);l=lab(q);loss=100*(1-cur[2]/ref[2]);ff=q[2]-q[0]-q[1];match=code==rc
                sd|=l;lp.append(loss)
                if match:
                    sm|=l;lm.append(loss);a=oldalts[key+(rep,power,rt,ct)];assert enc(l)==a.labels,(key,rep,power,rt,ct)
                    diff=max(abs(q-np.array([a.i,a.v,a.T])));maxq=max(maxq,float(diff));assert diff<1e-10;matched_checks+=1
                if rt==ct==0:nominal[rc]=l;nomloss[rc]=float(loss)
                pairrows.append(dict(base,current_trace=ct,reference_code=rc,reference_trace=rt,matched_code=match,i=q[0],v=q[1],T=q[2],f=ff,loss_pct=loss,labels=enc(l)))
            assert len(lm)==3 and len(lp)==15 and sm<=sd
            a,b=min(lm),max(lm);c,d=min(lp),max(lp);assert c<=a<=b<=d
            tracerows.append(dict(base,current_trace=ct,matched_labels=enc(sm),deleted_labels=enc(sd),matched_singleton=len(sm)==1,deleted_singleton=len(sd)==1,restored_singleton=len(sm)==1 and len(sd)>1,matched_min=a,matched_max=b,matched_midpoint=(a+b)/2,matched_radius=(b-a)/2,deleted_min=c,deleted_max=d,deleted_midpoint=(c+d)/2,deleted_radius=(d-c)/2,radius_reduction=((d-c)-(b-a))/2))
            joint_match|=sm;joint_delete|=sd
          assert enc(joint_match)==parent.all_label_set and enc(nominal[code])==parent.nominal_label and joint_match<=joint_delete
          wrong=[c for c in 'abcde' if c!=code]
          nd=sum(nominal[c]!=nominal[code] for c in wrong)
          z_to_positive=sum(nominal[code]=={'0'} and nominal[c]!={'0'} for c in wrong)
          positive_to_z=sum(nominal[code]!={'0'} and nominal[c]=={'0'} for c in wrong)
          keyrows.append(dict(base,matched_labels=enc(joint_match),deleted_labels=enc(joint_delete),matched_singleton=len(joint_match)==1,deleted_singleton=len(joint_delete)==1,restored_singleton=len(joint_match)==1 and len(joint_delete)>1,nominal_label=enc(nominal[code]),nominal_other_code_differences=nd,nominal_zero_to_positive=z_to_positive,nominal_positive_to_zero=positive_to_z,nominal_matched_loss=nomloss[code],nominal_min_other_loss=min(nomloss[c] for c in wrong),nominal_max_other_loss=max(nomloss[c] for c in wrong)))
    assert matched_checks==22320 and len(pairrows)==111600 and len(tracerows)==7440 and len(keyrows)==2480
    save(pairrows,out/'comparisons.csv');save(tracerows,out/'fixed_trace_intervals.csv');save(keyrows,out/'joint_key_results.csv')
    k=pd.DataFrame(keyrows);t=pd.DataFrame(tracerows);summ=[]
    for (rep,power),ks in k.groupby(['representation','power'],sort=True):
      ts=t[(t.representation==rep)&(t.power==power)]
      for group in ['all','sample','family','side','irradiation']:
        for val,g in ([('all',ks)] if group=='all' else ks.groupby(group,sort=True)):
          for trace in ['0','all']:
            h=ts if group=='all' else ts[ts[group]==val]
            if trace=='0':h=h[h.current_trace==0]
            summ.append(dict(representation=rep,power=power,group=group,value=val,current_trace_scope=trace,keys=len(g),cells=g['sample'].nunique(),joint_matched_singletons=int(g.matched_singleton.sum()),joint_deleted_singletons=int(g.deleted_singleton.sum()),joint_restored_singletons=int(g.restored_singleton.sum()),nominal_other_code_comparisons=4*len(g),nominal_other_code_label_differences=int(g.nominal_other_code_differences.sum()),nominal_zero_to_positive=int(g.nominal_zero_to_positive.sum()),nominal_positive_to_zero=int(g.nominal_positive_to_zero.sum()),fixed_traces=len(h),fixed_trace_matched_singletons=int(h.matched_singleton.sum()),fixed_trace_deleted_singletons=int(h.deleted_singleton.sum()),fixed_trace_restored_singletons=int(h.restored_singleton.sum()),matched_radius_median_pp=float(h.matched_radius.median()),deleted_radius_median_pp=float(h.deleted_radius.median()),radius_reduction_median_pp=float(h.radius_reduction.median()),deleted_radius_max_pp=float(h.deleted_radius.max()),matched_radius_max_pp=float(h.matched_radius.max()),strict_contraction_count=int((h.radius_reduction>1e-12).sum())))
    save(summ,out/'summary.csv')
    primary=t[(t.representation=='I')&(t.power=='sampled')&(t.current_trace==0)].copy();primary=primary.sort_values(['deleted_radius','sample','measurement','side','irradiation'],ascending=[False,True,True,True,True]);primary.head(10).to_csv(out/'largest_interval_witnesses.csv',index=False,float_format='%.15g',lineterminator='\n')
    p=k[(k.representation=='I')&(k.power=='sampled')];s=p.groupby('sample').agg(keys=('sample','size'),matched=('matched_singleton','sum'),deleted=('deleted_singleton','sum'),restored=('restored_singleton','sum'));s.to_csv(out/'sample_support.csv',lineterminator='\n');
    qa=dict(status='PASS_FINITE_REFERENCE_CODE_DELETION_ONLY',r254_manifest_entries=n,r255_manifest_entries=m,exact_nested_r254=True,condition_keys=620,physical_samples=20,configurations=4,stored_endpoint_rows=len(e),matched_alternative_parent_checks=matched_checks,max_parent_q_difference=maxq,comparison_rows=len(pairrows),fixed_trace_intervals=len(tracerows),joint_key_records=len(keyrows),mean_sample_matched_singleton_fraction=float((s.matched/s['keys']).mean()),mean_sample_deleted_singleton_fraction=float((s.deleted/s['keys']).mean()),cells_with_restored_singleton=int((s.restored>0).sum()),scope='counterfactual finite reference-record choice; not inferred physical irradiance ambiguity, uncertainty, or EL value')
    (out/'QA.json').write_text(json.dumps(qa,indent=2)+'\n');print(json.dumps(qa,indent=2));print(pd.DataFrame(summ).query("group=='all' and current_trace_scope=='0'").to_string(index=False));
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--r254',type=Path,required=True);p.add_argument('--r255',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();main(a.r254,a.r255,a.out)
