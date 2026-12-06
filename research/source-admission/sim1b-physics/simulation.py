"""32b PV: prospective synthetic physics gate, not a new admitted cohort.
All module parameters and changes are model assumptions, never measured faults.
"""
from pathlib import Path
import json, itertools, math
import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize_scalar
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASELINE = {'synthetic_SDM': (9.5, 1e-10, .35, 400., 1.6)}
CEC_KEYS = ('Canadian_Solar_Inc__CS5P_220M','Canadian_Solar_Inc__CS6P_220M')
TARGETS = (.01, .05, .10, .15)
MECHANISMS = ('IL_reduction','Rs_increase','Rsh_reduction','I0_increase')
NPTS=501

def write_json(path, obj):
    Path(path).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n',encoding='utf8')

def diode_current(d,p):
    IL,I0,Rs,Rsh,a=p
    return IL-I0*np.expm1(np.asarray(d)/a)-np.asarray(d)/Rsh

def endpoints(p):
    """Explicit diode voltage coordinate; solve short/open and P' = 0."""
    IL,I0,Rs,Rsh,a=map(float,p)
    assert all(np.isfinite(p)) and min(p)>0
    dmax=a*np.log1p(IL/I0)
    i=lambda d: float(diode_current(d,p))
    voc=brentq(i,0,dmax,xtol=1e-12)
    v=lambda d: d-Rs*i(d)
    dsc=brentq(v,0,voc,xtol=1e-12)
    def dp(d):
        j=i(d); dj=-I0/a*np.exp(d/a)-1/Rsh
        return (1-Rs*dj)*j+v(d)*dj
    dm=brentq(dp,dsc,voc,xtol=1e-12)
    isc=i(dsc); imp=i(dm);vmp=v(dm);pmp=imp*vmp
    ff=pmp/(isc*voc)
    assert 0<ff<1 and 0<imp<isc and 0<vmp<voc
    return dict(i_sc=isc,v_oc=voc,i_mp=imp,v_mp=vmp,p_mp=pmp,ff=ff,dsc=dsc,dmp=dm)

def implicit_check(p,ref):
    """Independent implicit terminal voltage solver, no use of diode-coordinate endpoints."""
    IL,I0,Rs,Rsh,a=p
    def F(I,V): return IL-I0*np.expm1((V+I*Rs)/a)-(V+I*Rs)/Rsh-I
    # Monotone residual. At fixed V in [0,Voc], I in [0,IL]. At Voc residual may be rounded.
    voc=brentq(lambda v:F(0,v),0,a*np.log1p(IL/I0)*1.01,xtol=1e-12)
    def current(v):
        if v>=voc:return 0.
        return brentq(lambda i:F(i,v),0,IL,xtol=1e-12)
    isc=current(0.)
    opt=minimize_scalar(lambda v:-v*current(v),bounds=(0,voc),method='bounded',options={'xatol':1e-10})
    assert opt.success
    vmp=opt.x;imp=current(vmp);pmp=vmp*imp
    ans=dict(i_sc=isc,v_oc=voc,i_mp=imp,v_mp=vmp,p_mp=pmp)
    rel={k:abs(ans[k]-ref[k])/max(abs(ref[k]),1e-12) for k in ans}
    assert max(rel.values())<2e-6,rel
    return max(rel.values())

def change(p,b,kind,x):
    IL,I0,Rs,Rsh,a=p
    if kind=='IL_reduction':IL*=1-.6*x
    elif kind=='Rs_increase':Rs+=5*b['v_oc']/b['i_sc']*x
    elif kind=='Rsh_reduction':Rsh*=math.exp(-math.log(1e4)*x)
    elif kind=='I0_increase':I0*=math.exp(math.log(1e6)*x)
    else: raise ValueError(kind)
    return (IL,I0,Rs,Rsh,a)

def contributions(ref,e):
    i=100*math.log(ref['i_sc']/e['i_sc']);v=100*math.log(ref['v_oc']/e['v_oc']);T=100*math.log(ref['p_mp']/e['p_mp']);f=100*math.log(ref['ff']/e['ff'])
    closure=abs(T-i-v-f);assert closure<1e-9
    vals=np.array([i,v,f]);k=int(np.argmax(vals));ties=sorted(vals)[-1]-sorted(vals)[-2]<=1e-9
    label='0' if T<=0 else 'tie' if ties else ('I','V','FF')[k]
    # exact R253 box-margin algebra; radius is requirement, not measured uncertainty.
    A=np.array([[1,0,0],[0,1,0],[-1,-1,1]])
    q=np.array([i,v,T])
    if label=='0':rho=max(0.,-T)
    elif label=='tie':rho=0.
    else:
        H=np.vstack(([0,0,1],[A[k]-A[j] for j in range(3) if j!=k]));rho=float(np.min((H@q)/np.sum(abs(H),axis=1)))
    return dict(i_log=i,v_log=v,f_log=f,T_log=T,label=label,equal_radius_boundary_log=rho,identity_error=closure)

def baseline_parameters(pvlib=None):
    ans=dict(BASELINE)
    if pvlib is not None:
        cec=pvlib.pvsystem.retrieve_sam('CECMod')
        for name in CEC_KEYS:
            row=cec[name]
            ans[name]=tuple(float(row[k]) for k in ('I_L_ref','I_o_ref','R_s','R_sh_ref','a_ref'))
    return ans

def run_sdm(out, pvlib=None):
    out=Path(out);out.mkdir(parents=True,exist_ok=True)
    bases=baseline_parameters(pvlib)
    rows=[];curves=[];pairs=[];qa=[];miss=[]
    def record(name,kind,loss,x,p,e,b):
        r=dict(baseline=name,mechanism=kind,target_loss=loss,severity_coordinate=x,IL_A=p[0],I0_A=p[1],Rs_ohm=p[2],Rsh_ohm=p[3],a_V=p[4],**{k:e[k] for k in ('i_sc','v_oc','i_mp','v_mp','p_mp','ff')},actual_loss=1-e['p_mp']/b['p_mp'],**contributions(b,e))
        err=implicit_check(p,e);r['implicit_solver_max_relative_error']=err
        d=np.linspace(e['dsc'],e['v_oc'],NPTS);I=diode_current(d,p);V=d-p[2]*I
        assert np.all(np.diff(V)>0) and np.all(np.diff(I)<0)
        assert abs(V[0])<1e-8 and abs(I[-1])<1e-8
        # Numerical MPP bound: the sampled maximum must not exceed continuous maximum.
        gridmax=float(np.max(V*I));assert 0<=e['p_mp']-gridmax+1e-10 and (e['p_mp']-gridmax)/e['p_mp']<1e-4
        r['sampled_mpp_relative_gap']=(e['p_mp']-gridmax)/e['p_mp']
        if pvlib is not None:
            # Different implementation, Lambert-W solver, same physical equation.
            y=pvlib.pvsystem.singlediode(*p,method='lambertw')
            rel=max(abs(float(y[k])-e[k])/max(abs(e[k]),1e-12) for k in ('i_sc','v_oc','p_mp','i_mp','v_mp'))
            assert rel<2e-5, (name,kind,loss,rel)
            r['pvlib_max_relative_error']=rel
            r['pvlib_p_mp']=float(y['p_mp'])
        rows.append(r)
        for j,(vv,ii) in enumerate(zip(V,I)):
            curves.append(dict(baseline=name,mechanism=kind,target_loss=loss,point=j,V=float(vv),I=float(ii),P=float(vv*ii)))
        return r
    for name,p in bases.items():
        b=endpoints(p); record(name,'reference',0.,0.,p,b,b)
        for loss in TARGETS:
            group=[]
            for kind in MECHANISMS:
                def g(x): return 1-endpoints(change(p,b,kind,x))['p_mp']/b['p_mp']-loss
                left,right=g(0.),g(1.)
                if left*right>0:
                    miss.append(dict(baseline=name,mechanism=kind,target_loss=loss,bracket_start=left,bracket_end=right));continue
                x=brentq(g,0,1,xtol=1e-13);q=change(p,b,kind,x);e=endpoints(q)
                assert abs(1-e['p_mp']/b['p_mp']-loss)<1e-8
                group.append(record(name,kind,loss,x,q,e,b))
            for a,c in itertools.combinations(group,2):
                pairs.append(dict(baseline=name,target_loss=loss,mechanism_A=a['mechanism'],mechanism_B=c['mechanism'],label_A=a['label'],label_B=c['label'],different_unique_labels=(a['label']!=c['label'] and 'tie' not in (a['label'],c['label'])),power_gap_W=abs(a['p_mp']-c['p_mp']),relative_gap=abs(a['p_mp']-c['p_mp'])/b['p_mp'],delta_i=a['i_log']-c['i_log'],delta_v=a['v_log']-c['v_log'],delta_f=a['f_log']-c['f_log']))
        # Report every target and mechanism, no outcome selection.
    df=pd.DataFrame(rows);cv=pd.DataFrame(curves);pair=pd.DataFrame(pairs)
    df.to_csv(out/'cases.csv',index=False);cv.to_csv(out/'iv_curves.csv',index=False);pair.to_csv(out/'matched_power_pairs.csv',index=False);write_json(out/'unattainable_targets.json',miss)
    write_json(out/'baseline_parameters.json',{k:dict(zip(('IL_A','I0_A','Rs_ohm','Rsh_ohm','a_V'),map(float,v))) for k,v in bases.items()})
    for name in bases:
        f,ax=plt.subplots(figsize=(7.4,4.6),layout='constrained')
        sub=cv[(cv.baseline==name)&((cv.target_loss==.1)|(cv.mechanism=='reference'))]
        for k,g in sub.groupby('mechanism',sort=False):ax.plot(g.V,g.I,label=k)
        ax.set(xlabel='Terminal voltage (V)',ylabel='Delivered current (A)',title=f'{name}\nMatched 10% modelled power loss');ax.legend(fontsize=8);ax.grid(alpha=.2);f.savefig(out/(name+'_IV.png'),dpi=180);plt.close(f)
        d=df[(df.baseline==name)&(df.target_loss==.1)];f,ax=plt.subplots(figsize=(7.4,4.4),layout='constrained');x=np.arange(len(d))
        for j,k in enumerate(('i_log','v_log','f_log')):ax.bar(x+(j-1)*.24,d[k],width=.24,label=k)
        ax.set_xticks(x,d.mechanism,rotation=15,ha='right');ax.set(ylabel='Signed log-change units',title=f'{name}\nElectrical contributions at 10% power loss');ax.axhline(0,color='k',lw=.7);ax.legend();f.savefig(out/(name+'_components.png'),dpi=180);plt.close(f)
    result=dict(status='PASS' if not miss else 'PASS_WITH_UNATTAINABLE_TARGETS',scope='conditional synthetic physics, not empirical validation',baselines=len(bases),planned_perturbations=len(bases)*len(TARGETS)*len(MECHANISMS),successful_perturbations=len(df)-len(bases),unattainable=len(miss),matched_pairs=len(pair),different_unique_label_pairs=int(pair.different_unique_labels.sum()),max_relative_power_gap=float(pair.relative_gap.max()),max_identity_error=float(df.identity_error.max()),max_implicit_solver_relative_error=float(df.implicit_solver_max_relative_error.max()),max_pvlib_relative_error=float(df.pvlib_max_relative_error.max()) if pvlib is not None else None,pvlib_crosscheck='PASS' if pvlib is not None else 'NOT_RUN',pvlib_version=pvlib.__version__ if pvlib is not None else None)
    write_json(out/'QA.json',result);return result

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('out');p.add_argument('--pvlib',action='store_true');a=p.parse_args()
    if a.pvlib: import pvlib
    else: pvlib=None
    print(json.dumps(run_sdm(a.out,pvlib),indent=2))
