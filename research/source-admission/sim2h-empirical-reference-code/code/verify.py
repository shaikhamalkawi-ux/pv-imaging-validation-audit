"""Independent raw IV replay and finite-set arithmetic audit for SIM2-H."""
import argparse,csv,io,json,math,zipfile,hashlib
from pathlib import Path
from collections import defaultdict,Counter
import numpy as np
R254='e5125c9f82e6f52665e7b585304e74c764cbaacfcfb74533ea0da57348eb37d4'
KEY=('sample','measurement','side','irradiation','representation','power')
LABELS=('0','I','V','FF')
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def csvrows(b):return list(csv.DictReader(io.StringIO(b.decode())))
def rows(p):
    with p.open(newline='') as f:return list(csv.DictReader(f))
def close(a,b,tol=2e-9):return abs(a-b)<=tol

def scalar_zero(x,y):
    assert not any(a==b==0 for a,b in zip(x,x[1:]))
    r=[v for u,v in zip(x,y) if u==0]
    for a,b,c,d in zip(x[:-1],x[1:],y[:-1],y[1:]):
        if a<0<b or b<0<a:r.append((b*c-a*d)/(b-a))
    assert len(r)==1 and r[0]>0
    return r[0]
def segment_max(v,i):
    # scalar clipping and endpoint / stationary-point maximization
    best=0.
    for v0,v1,i0,i1 in zip(v[:-1],v[1:],i[:-1],i[1:]):
        dv=v1-v0;di=i1-i0;lo=0.;hi=1.;valid=True
        for y,dy in ((v0,dv),(i0,di)):
            if dy>0:lo=max(lo,-y/dy)
            elif dy<0:hi=min(hi,-y/dy)
            elif y<0:valid=False
        if not valid or lo>hi:continue
        ts=[lo,hi]
        if dv*di<0:
            s=-(v0*di+i0*dv)/(2*dv*di)
            if lo<s<hi:ts.append(s)
        best=max(best,*[(v0+t*dv)*(i0+t*di) for t in ts])
    return best

def label_from_ratios(ref,cur):
    # Direct ratio order of current, voltage, and independently formed FF.
    # exp(-1e-12) corresponds to the parent's 1e-10 tolerance in 100*log units.
    if ref[2]<=cur[2]:return {'0'}
    ir,vr,pr=ref;ic,vc,pc=cur
    ratios=[ir/ic,vr/vc,(pr/(ir*vr))/(pc/(ic*vc))]
    m=max(ratios);return {k for k,x in zip(LABELS[1:],ratios) if x>=m*math.exp(-1e-12)}

def enc(x):return '|'.join(k for k in LABELS if k in x)
def assert_num(a,b):assert close(a,float(b)),(a,b)
def assert_bool(a,b):assert a==(b=='True'),(a,b)

def main(parent,source,result):
    assert digest(parent)==R254
    z=zipfile.ZipFile(parent);old=csvrows(z.read('out_trim/endpoints.csv'));parts=csvrows(z.read('out/source_parts.csv'));idx=csvrows(z.read('source_evidence/IV_file_list.csv'));loc={};archives={};archive_bytes=0
    for n,p in enumerate(parts,1):
        path=source/p['part'];assert path.stat().st_size==int(p['bytes']) and digest(path)==p['sha256'];archive_bytes+=path.stat().st_size
        a=zipfile.ZipFile(path);assert a.testzip() is None;archives[n]=a
        for name in a.namelist():
            if not name.endswith('/'):
                assert name not in loc;loc[name]=n
    assert len(loc)==2015 and len(idx)==1560
    assert archives[4].read('IV_file_list.csv')==z.read('source_evidence/IV_file_list.csv')
    indexed={r['path'].removeprefix('./'):r for r in idx};assert set(indexed)=={name for name in loc if name.endswith(('_I.csv','_V.csv'))}
    groups=defaultdict(list)
    for r in old:groups[r['source_path']].append(r)
    assert set(groups)==set(indexed)
    ed={};max_endpoint=0.;max_rel_endpoint=0.
    for name,g in sorted(groups.items()):
        raw=archives[loc[name]].read(name);h=hashlib.sha256(raw).hexdigest();assert all(r['source_sha256']==h and int(r['part'])==loc[name] for r in g)
        header,*data=csv.reader(io.StringIO(raw.decode()));rep=name[-5];assert header==(['_V','I0','I1','I2'] if rep=='I' else ['_I','V0','V1','V2']);grid=[float(row[0]) for row in data];assert len(set(grid))==len(grid) and all(math.isfinite(x) for x in grid)
        assert len(g)==3 and {int(r['trace']) for r in g}=={0,1,2}
        for r in g:
            trace=int(r['trace']);valid=[];dependent=[]
            for j,row in enumerate(data):
                v=row[trace+1].strip()
                if v and math.isfinite(float(v)):valid.append(j);dependent.append(float(v))
            if rep=='I':assert len(valid)==len(grid)
            assert valid==list(range(valid[0],valid[-1]+1)) and len(valid)==int(r['n_used']) and len(grid)==int(r['n_grid'])
            x=[grid[j] for j in valid];v,i=(x,dependent) if rep=='I' else (dependent,x)
            isc=scalar_zero(v,i);voc=scalar_zero(i,v);pm=max(a*b for a,b in zip(v,i) if a>=0 and b>=0);pl=segment_max(v,i)
            vals=(isc,voc,pm,pl);stored=tuple(float(r[k]) for k in ('Isc_A','Voc_V','Pmp_W','Pmp_linear_W'))
            assert 0<pm<=isc*voc and 0<pl<=isc*voc
            max_endpoint=max(max_endpoint,*[abs(x-y) for x,y in zip(vals,stored)]);max_rel_endpoint=max(max_rel_endpoint,*[abs(x-y)/y for x,y in zip(vals,stored)])
            assert max(abs(x-y) for x,y in zip(vals,stored))<=1e-10
            key=tuple(r[k] for k in KEY[:4])+(rep,trace);assert key not in ed;ed[key]=vals
    assert len(ed)==4680
    for a in archives.values():a.close()
    comps=rows(result/'comparisons.csv');seen=set();pertrace=defaultdict(list);perkey=defaultdict(list);maxloss=0.;maxlog=0.
    for r in comps:
        key=tuple(r[k] for k in KEY);s,stage,side,code,rep,power=key;ct,rc,rt=int(r['current_trace']),r['reference_code'],int(r['reference_trace']);ident=key+(ct,rc,rt);assert ident not in seen;seen.add(ident);assert code in 'abcde' and rc in 'abcde' and ct in range(3) and rt in range(3)
        ref=ed[(s,'ref',side,rc,rep,rt)];cur=ed[(s,stage,side,code,rep,ct)];j=2 if power=='sampled' else 3
        x=(ref[0],ref[1],ref[j]);y=(cur[0],cur[1],cur[j]);lab=label_from_ratios(x,y);assert enc(lab)==r['labels'],(ident,lab,r['labels'])
        loss=100*(x[2]-y[2])/x[2];lg=[100*math.log(a/b) for a,b in zip(x,y)];ff=100*math.log((x[2]/(x[0]*x[1]))/(y[2]/(y[0]*y[1])))
        maxloss=max(maxloss,abs(loss-float(r['loss_pct'])));maxlog=max(maxlog,*[abs(a-float(r[b])) for a,b in zip(lg+[ff],['i','v','T','f'])]);assert_num(loss,r['loss_pct']);assert all(close(a,float(r[b])) for a,b in zip(lg+[ff],['i','v','T','f']))
        matched=(rc==code);assert_bool(matched,r['matched_code']);obj=(matched,loss,lab,ct,rc,rt);pertrace[key+(ct,)].append(obj);perkey[key].append(obj)
    assert len(comps)==len(seen)==111600 and len(pertrace)==7440 and len(perkey)==2480
    out=rows(result/'fixed_trace_intervals.csv');interval_checks=0;midpoint_checks=0;max_interval=0.;g_traces={}
    for r in out:
        key=tuple(r[k] for k in KEY)+(int(r['current_trace']),);a=pertrace[key];m=[x for x in a if x[0]];assert len(m)==3 and len(a)==15
        radii=[]
        for tag,data in [('matched',m),('deleted',a)]:
            lo=min(x[1] for x in data);hi=max(x[1] for x in data);mid=(lo+hi)/2;rad=(hi-lo)/2;l=set().union(*(x[2] for x in data));assert enc(l)==r[tag+'_labels'];assert_bool(len(l)==1,r[tag+'_singleton'])
            for col,num in [('min',lo),('max',hi),('midpoint',mid),('radius',rad)]:
                max_interval=max(max_interval,abs(num-float(r[tag+'_'+col])));assert_num(num,r[tag+'_'+col]);interval_checks+=1
            # independent finite minimax evaluation at the delivered midpoint.
            delivered=float(r[tag+'_midpoint']);err=max(abs(delivered-x[1]) for x in data);assert_num(err,r[tag+'_radius']);midpoint_checks+=len(data)
            radii.append(rad)
        assert radii[0]<=radii[1]+2e-9;assert_num(radii[1]-radii[0],r['radius_reduction']);assert_bool(r['matched_singleton']=='True' and r['deleted_singleton']=='False',r['restored_singleton']);g_traces[key]=r
    keydata=rows(result/'joint_key_results.csv');g_keys={}
    for r in keydata:
        key=tuple(r[k] for k in KEY);a=perkey[key];m=[x for x in a if x[0]];assert len(m)==9 and len(a)==45
        sm=set().union(*(x[2] for x in m));sd=set().union(*(x[2] for x in a));assert sm<=sd
        for tag,l in [('matched',sm),('deleted',sd)]:assert enc(l)==r[tag+'_labels'];assert_bool(len(l)==1,r[tag+'_singleton'])
        nom=[x for x in a if x[3]==x[5]==0];assert len(nom)==5;mm=next(x for x in nom if x[0]);other=[x for x in nom if not x[0]]
        assert enc(mm[2])==r['nominal_label'];assert_num(mm[1],r['nominal_matched_loss']);assert_num(min(x[1] for x in other),r['nominal_min_other_loss']);assert_num(max(x[1] for x in other),r['nominal_max_other_loss'])
        assert sum(x[2]!=mm[2] for x in other)==int(r['nominal_other_code_differences']);assert sum(mm[2]=={'0'} and x[2]!={'0'} for x in other)==int(r['nominal_zero_to_positive']);assert sum(mm[2]!={'0'} and x[2]=={'0'} for x in other)==int(r['nominal_positive_to_zero']);assert_bool(len(sm)==1 and len(sd)>1,r['restored_singleton']);g_keys[key]=r
    # Summary independently reconstructed using pure Python, not pandas groupby.
    summary_checks=0
    from statistics import median
    for r in rows(result/'summary.csv'):
        k=[x for x in g_keys.values() if (x['representation'],x['power'])==(r['representation'],r['power']) and (r['group']=='all' or x[r['group']]==r['value'])]
        t=[x for x in g_traces.values() if (x['representation'],x['power'])==(r['representation'],r['power']) and (r['group']=='all' or x[r['group']]==r['value']) and (r['current_trace_scope']=='all' or x['current_trace']=='0')]
        for a,b in [('keys',len(k)),('cells',len({x['sample'] for x in k})),('fixed_traces',len(t)),('nominal_other_code_comparisons',4*len(k))]:assert int(r[a])==b;summary_checks+=1
        for name in ['matched_singleton','deleted_singleton','restored_singleton']:
            assert int(r['joint_'+name+'s'])==sum(x[name]=='True' for x in k);assert int(r['fixed_trace_'+name+'s'])==sum(x[name]=='True' for x in t);summary_checks+=2
        for a in ['nominal_other_code_label_differences','nominal_zero_to_positive','nominal_positive_to_zero']:
            col='nominal_other_code_differences' if a.endswith('label_differences') else a;assert int(r[a])==sum(int(x[col]) for x in k);summary_checks+=1
        for a,col,fn in [('matched_radius_median_pp','matched_radius',median),('deleted_radius_median_pp','deleted_radius',median),('radius_reduction_median_pp','radius_reduction',median),('deleted_radius_max_pp','deleted_radius',max),('matched_radius_max_pp','matched_radius',max)]:assert_num(fn([float(x[col]) for x in t]),r[a]);summary_checks+=1
        assert int(r['strict_contraction_count'])==sum(float(x['radius_reduction'])>1e-12 for x in t);summary_checks+=1
    qa=dict(status='PASS_INDEPENDENT_RAW_ELECTRICAL_AND_FINITE_SET_REPLAY',source_parts=10,source_zip_bytes=archive_bytes,source_crc='PASS',source_iv_members=1560,stored_trace_endpoints=4680,endpoint_scalar_values=18720,max_absolute_endpoint_difference=max_endpoint,max_relative_endpoint_difference=max_rel_endpoint,independent_pair_checks=len(comps),max_loss_absolute_difference_pp=maxloss,max_log_absolute_difference=maxlog,interval_scalar_checks=interval_checks,midpoint_candidate_checks=midpoint_checks,max_interval_discrepancy_pp=max_interval,independent_joint_label_set_checks=2*len(keydata),summary_scalar_checks=summary_checks,scope='independent replay of existing source traces and finite deletion stress test; not independent physical evidence')
    (result/'QA_INDEPENDENT.json').write_text(json.dumps(qa,indent=2)+'\n');print(json.dumps(qa,indent=2))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--parent',type=Path,required=True);p.add_argument('--source',type=Path,required=True);p.add_argument('--result',type=Path,required=True);a=p.parse_args();main(a.parent,a.source,a.result)
