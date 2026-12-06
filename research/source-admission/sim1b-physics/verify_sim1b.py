"""Independent SIM1B returned-data audit. Run in a directory with the 3 SIM1B archives and the retained READY JSON.
Usage: python verify_sim1b.py ROOT RETURNED_PVLIB REPLAY_PVLIB CIRCUIT_FIRST CIRCUIT_SECOND OUTPUT_JSON
No optical or empirical claim. mpmath independently solves the same SDM equation."""
import sys, json, hashlib, zipfile, itertools
from pathlib import Path
import numpy as np
import pandas as pd
import mpmath as mp
root,source,replay,first,second,out=map(Path,sys.argv[1:])
ready=json.loads((root/'READY_FOR_CHATGPT_SIM1B.json').read_text()); count=0
for row in ready['uploads']:
    p=root/row['name']; b=p.read_bytes();assert len(b)==row['size'] and hashlib.sha256(b).hexdigest()==row['sha256']
    with zipfile.ZipFile(p) as z:
        assert z.testzip() is None
        manifest=json.loads(z.read('MANIFEST.json'));assert {x.filename for x in z.infolist() if not x.is_dir()}=={'MANIFEST.json'}|{x['path'] for x in manifest}
        for x in manifest:
            b=z.read(x['path']);assert len(b)==x['size'] and hashlib.sha256(b).hexdigest()==x['sha256'];count+=1
        for n in z.namelist():
            if n.endswith('.whl'):
                md=json.loads(z.read('software_source/pypi_release.json')); entry=[x for x in md['urls'] if x['filename']==Path(n).name];assert len(entry)==1 and hashlib.sha256(z.read(n)).hexdigest()==entry[0]['digests']['sha256']
mp.mp.dps=50
cases=pd.read_csv(source/'cases.csv',dtype={'label':str}); curves=pd.read_csv(source/'iv_curves.csv'); pairs=pd.read_csv(source/'matched_power_pairs.csv',dtype={'label_A':str,'label_B':str})
assert len(cases)==51 and len(curves)==25551 and len(pairs)==72
keys=['baseline','mechanism','target_loss']; assert not cases.duplicated(keys).any()
ref={};ep_errors=[];log_errors=[];residuals=[];labels={}
for a in cases.itertuples(index=False):
    IL,I0,Rs,Rsh,n=[mp.mpf(str(getattr(a,k))) for k in ('IL_A','I0_A','Rs_ohm','Rsh_ohm','a_V')]
    F=lambda I,V:IL-I0*mp.expm1((V+Rs*I)/n)-(V+Rs*I)/Rsh-I
    h=lambda I,V:I0*mp.exp((V+Rs*I)/n)/n+1/Rsh
    isc=mp.findroot(lambda I:F(I,0),mp.mpf(str(a.i_sc)));voc=mp.findroot(lambda V:F(0,V),mp.mpf(str(a.v_oc)))
    imp,vmp=mp.findroot(lambda I,V:(F(I,V), I*(1+Rs*h(I,V))-V*h(I,V)),(mp.mpf(str(a.i_mp)),mp.mpf(str(a.v_mp))))
    vals=[isc,voc,imp,vmp,imp*vmp,imp*vmp/(isc*voc)]
    ep_errors.extend(float(abs(x-mp.mpf(str(getattr(a,k))))/abs(x)) for x,k in zip(vals,('i_sc','v_oc','i_mp','v_mp','p_mp','ff')))
    if a.mechanism=='reference': ref[a.baseline]=vals
    r=ref[a.baseline]; i=100*mp.log(r[0]/isc);v=100*mp.log(r[1]/voc);T=100*mp.log(r[4]/vals[4]);f=T-i-v
    lab='0' if T<=0 else ['I','V','FF'][max(range(3),key=lambda j:[i,v,f][j])]; assert lab==a.label
    labels[(a.baseline,a.mechanism,a.target_loss)]=lab
    log_errors.extend(float(abs(x-mp.mpf(str(getattr(a,k))))) for x,k in zip((i,v,f,T),('i_log','v_log','f_log','T_log')))
    q=curves[(curves.baseline==a.baseline)&(curves.mechanism==a.mechanism)&(curves.target_loss==a.target_loss)];assert q.point.tolist()==list(range(501));V=q.V.to_numpy();I=q.I.to_numpy()
    assert np.all(np.diff(V)>0) and np.all(np.diff(I)<0)
    residual=float(IL)-float(I0)*np.expm1((V+float(Rs)*I)/float(n))-(V+float(Rs)*I)/float(Rsh)-I
    residuals.append(float(np.max(abs(residual))));assert np.max(abs(q.P.to_numpy()-V*I))<1e-9
assert max(ep_errors)<1e-8 and max(log_errors)<1e-8 and max(residuals)<1e-8
n_diff=0;by_baseline={}
for (base,loss),g in cases[cases.target_loss>0].groupby(['baseline','target_loss']):
    assert len(g)==4; by_baseline.setdefault(base,[0,0]);
    for a,b in itertools.combinations(g.itertuples(index=False),2):
        q=pairs[(pairs.baseline==base)&(pairs.target_loss==loss)&(pairs.mechanism_A==a.mechanism)&(pairs.mechanism_B==b.mechanism)];assert len(q)==1
        assert q.iloc[0].label_A==a.label and q.iloc[0].label_B==b.label
        diff=a.label!=b.label;assert bool(q.iloc[0].different_unique_labels)==diff
        n_diff+=diff;by_baseline[base][0]+=int(diff);by_baseline[base][1]+=1
assert n_diff==60
replay_qa={}
for n in ['cases.csv','matched_power_pairs.csv','iv_curves.csv']:
    a=pd.read_csv(source/n);b=pd.read_csv(replay/n);assert a.shape==b.shape and list(a)==list(b)
    numeric=a.select_dtypes(include='number').columns; assert (a.select_dtypes(exclude='number')==b.select_dtypes(exclude='number')).all().all(); err=float(np.nanmax(np.abs(a[numeric]-b[numeric])));assert err<1e-7
    replay_qa[n]={'rows':len(a),'max_absolute_numeric_difference':err,'non_numeric_exact':True}
# Two separate circuit executions of the same package and topology. No raw EL arrays.
circuit_replay={}
for n in ['daylight_endpoints.csv','dark_injection_cell_maps.csv']:
    a=pd.read_csv(first/n);b=pd.read_csv(second/n);assert a.shape==b.shape and list(a)==list(b)
    numeric=a.select_dtypes(include='number').columns
    for k in a.columns:
        if k not in numeric:assert a[k].equals(b[k])
    err=float(np.nanmax(np.abs(a[numeric]-b[numeric])));assert err<1e-6
    circuit_replay[n]={'rows':len(a),'max_absolute_numeric_difference':err}
assert json.loads((first/'cell_geometry.json').read_text())==json.loads((second/'cell_geometry.json').read_text())
a=pd.read_csv(second/'daylight_endpoints.csv',dtype={'label':str});b=pd.read_csv(second/'dark_injection_cell_maps.csv');assert len(a)==4 and len(b)==1152 and b.package_EL_Vint_field.isna().all() and not b.EL_Vint_available.any()
assert not b.duplicated(['scenario','injection_A','cell_list_index']).any()
assert b.groupby(['scenario','injection_A']).size().eq(144).all()
diffrows=[];r=a[a.scenario=='reference'].iloc[0]
for s,g in a.groupby('scenario',sort=False):
    v=g.iloc[0];loss=100*(1-v.p_mp/r.p_mp)
    for inj,h in b[b.scenario==s].groupby('injection_A'):
        h=h.sort_values('cell_list_index');ref=b[(b.scenario=='reference')&(b.injection_A==inj)].sort_values('cell_list_index');assert h.cell_list_index.tolist()==ref.cell_list_index.tolist()==list(range(144))
        delta=h.internal_V.to_numpy()-ref.internal_V.to_numpy();di=h.cell_current_A.to_numpy()-ref.cell_current_A.to_numpy();diffrows.append(dict(scenario=s,injection_A=float(inj),daylight_power_loss_pct=float(loss),label=v.label,max_abs_internal_voltage_change_V=float(np.max(np.abs(delta))),max_abs_cell_current_change_A=float(np.max(np.abs(di))),terminal_voltage_change_V=float(h.terminal_V.iloc[0]-ref.terminal_V.iloc[0])))
        if s=='one_cell_JL80pct':assert np.array_equal(delta,np.zeros(144)) and np.array_equal(di,np.zeros(144)) and h.terminal_V.iloc[0]==ref.terminal_V.iloc[0] and loss>0
result=dict(status='PASS_CONDITIONAL_SIMULATION_ONLY',sim1b_archives=3,manifest_entries=count,high_precision_endpoint_checks=len(ep_errors),max_relative_endpoint_discrepancy=max(ep_errors),log_contribution_checks=len(log_errors),max_log_contribution_discrepancy=max(log_errors),iv_points=len(curves),max_current_equation_residual_A=max(residuals),matched_pairs=len(pairs),different_label_pairs=n_diff,by_baseline=by_baseline,pvlib_same_equation_replay=replay_qa,circuit_same_engine_replay=circuit_replay,circuit_map_records=len(b),optional_EL_field_records=0,circuit_comparisons=diffrows,scope='same-equation SDM and same-engine synthetic circuit-model verification; no empirical validation, optical calibration, or independent cohort')
out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(result,indent=2))
