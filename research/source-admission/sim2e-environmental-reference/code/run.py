import json,itertools,hashlib,math,sys,zipfile,io,platform
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy.optimize import brentq
from scipy.constants import value
import pvlib
ARCH=Path(sys.argv[1]);OUT=Path(sys.argv[2]);OUT.mkdir(parents=True,exist_ok=True)
EXPECTED='1f5048484b2839579d1097504a9cef671ce16dc0eb8ed9778dc125abcfd2d0a4'
WHEEL='d40aed5188b75e2ac21299af506a91ea1fac013d837caa73e20e27dd49239c5a'
assert hashlib.sha256(ARCH.read_bytes()).hexdigest()==EXPECTED
with zipfile.ZipFile(ARCH) as z:
    assert z.testzip() is None
    assert hashlib.sha256(z.read('software_source/pvlib-0.15.0-py3-none-any.whl')).hexdigest()==WHEEL
    old=pd.read_csv(io.BytesIO(z.read('results/cases.csv')),float_precision='round_trip')
assert pvlib.__version__=='0.15.0'
models=['Canadian_Solar_Inc__CS5P_220M','Canadian_Solar_Inc__CS6P_220M']
Gs=[400,550,700,850,1000];Ts=[25,35,45,55,65]
channels=['Isc','Voc','Pmax','V10','V25','V50','V70'];radii=[0,.001,.01,.05,.1,.2,.5,1.];guard=1e-7
fracs=[.1,.25,.5,.7];keys=['IL_A','I0_A','Rs_ohm','Rsh_ohm','a_V'];endkeys=['i_sc','v_oc','p_mp','i_mp','v_mp']
cec=pvlib.pvsystem.retrieve_sam('CECMod');refparams={};setpoints={};rows=[];verification=[]
def write(name,x): (OUT/name).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def save(name,x): pd.DataFrame(x).to_csv(OUT/name,index=False,float_format='%.17g',lineterminator='\n')
def independent_cec(G,T,p):
    a,il,i0,rsh,rs,alpha,adj=[p[k] for k in ('a_ref','I_L_ref','I_o_ref','R_sh_ref','R_s','alpha_sc','Adjust')]
    tr=298.15;tk=T+273.15;k=value('Boltzmann constant in eV/K');eg=1.121*(1-.0002677*(tk-tr))
    return np.array([G/1000*(il+alpha*(1-adj/100)*(tk-tr)),i0*(tk/tr)**3*math.exp(1.121/(k*tr)-eg/(k*tk)),rs,rsh*1000/G,a*tk/tr])
def independent_end(p,currents):
    il,i0,rs,rsh,a=p
    def I(d):return il-i0*math.expm1(d/a)-d/rsh
    def V(d):return d-rs*I(d)
    oc=brentq(I,0,a*math.log1p(il/i0)*1.01,xtol=1e-12)
    scd=brentq(V,0,oc,xtol=1e-12);sc=I(scd)
    def dp(d):
        i=I(d);di=-i0/a*math.exp(d/a)-1/rsh
        return (1-rs*di)*i+V(d)*di
    md=brentq(dp,scd,oc,xtol=1e-12);im=I(md);vm=V(md);pm=im*vm
    vs=[V(brentq(lambda d:I(d)-x,scd,oc,xtol=1e-12)) for x in currents]
    return np.array([sc,oc,pm,im,vm]),np.array(vs)
def label(r,q,reference=False):
    if reference:return '0',np.zeros(4)
    i,v,t=100*np.log(np.array(r[:3])/np.array(q[:3]));f=t-i-v;a=np.array([i,v,f]);diff=np.sort(a)[-1]-np.sort(a)[-2]
    c='tie' if abs(t)<=guard else '0' if t<0 else 'tie' if diff<=guard else ['I','V','FF'][np.argmax(a)]
    return c,np.array([i,v,f,t])
def params(p,g,t):return np.array(pvlib.pvsystem.calcparams_cec(g,t,**p))
for model in models:
    p={k:float(cec[model][k]) for k in ('alpha_sc','a_ref','I_L_ref','I_o_ref','R_sh_ref','R_s','Adjust')};refparams[model]=p
    b=old[(old.baseline==model)&(old.mechanism=='reference')].iloc[0];stc=params(p,1000,25);assert np.max(np.abs(stc-b[keys].astype(float).to_numpy())/stc)<1e-12
    healthy={};h_ind={}
    for g,t in itertools.product(Gs,Ts):
        z=params(p,g,t);ec=independent_cec(g,t,p);assert np.max(abs(z-ec)/z)<1e-12
        h=pvlib.pvsystem.singlediode(*z,method='lambertw');healthy[g,t]=np.array([h[k] for k in endkeys]);h_ind[g,t]=independent_end(ec,[])[0]
    currents=np.array(fracs)*min(h[0] for h in healthy.values());setpoints[model]=dict(zip(channels[3:],currents.tolist()))
    states=old[old.baseline==model].copy();assert len(states)==17
    for g,t in itertools.product(Gs,Ts):
        base=params(p,g,t);ref=healthy[g,t];stc_ref=healthy[1000,25]
        for _,s in states.iterrows():
            factor=s[keys].astype(float).to_numpy()/stc;factor[4]=1.;q=base*factor
            h=pvlib.pvsystem.singlediode(*q,method='lambertw');e=np.array([h[k] for k in endkeys]);assert e[0]>max(currents) and 0<e[3]<e[0] and 0<e[4]<e[1] and 0<e[2]/(e[0]*e[1])<1
            v=np.array(pvlib.pvsystem.v_from_i(currents,*q,method='lambertw'));assert min(v)>0
            independent,vi=independent_end(q,currents);ed=float(max(abs(e-independent)/independent));vd=float(max(abs(v-vi)/vi));residual=float(max(abs(q[0]-q[1]*np.expm1((v+currents*q[2])/q[4])-(v+currents*q[2])/q[3]-currents)))
            assert ed<2e-6 and vd<2e-6 and residual<1e-8
            if g==1000 and t==25: assert max(abs(e-s[endkeys].astype(float).to_numpy())/e)<2e-6
            st='reference' if s.mechanism=='reference' else f'{s.mechanism}_{round(s.target_loss*100):02d}'
            c,con=label(ref,e,st=='reference');naive,ncon=label(stc_ref,e,st=='reference' and g==1000 and t==25)
            ci,_=label(h_ind[g,t],independent,st=='reference');assert ci==c,(model,g,t,st,c,ci)
            rows.append(dict(model=model,G=g,T=t,state=st,mechanism=s.mechanism,STC_target_loss=s.target_loss,STC_label=str(s.label),matched_label=c,STC_reference_label=naive,matched_loss_pct=100*(1-e[2]/ref[2]),STC_reference_loss_pct=100*(1-e[2]/stc_ref[2]),**dict(zip(['i_log','v_log','f_log','T_log'],con)),**dict(zip(channels,np.r_[e[:3],v])),**dict(zip(keys,q)),FF=e[2]/(e[0]*e[1])))
            verification.append(dict(model=model,G=g,T=t,state=st,endpoint_relative_diff=ed,fixed_voltage_relative_diff=vd,current_equation_residual_A=residual,label_agrees=ci==c))
    print('computed',model,flush=True)
df=pd.DataFrame(rows);assert len(df)==850 and not df.duplicated(['model','G','T','state']).any();assert (df.matched_label!='tie').all()
save('cases.csv',rows);save('solver_QA.csv',verification);write('parameter_register.json',dict(cec=refparams,setpoints_A=setpoints,arch_sha256=EXPECTED,wheel_sha256=WHEEL,environment={'python':platform.python_version(),'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'pvlib':pvlib.__version__},comparison_guard_log=guard))
subsets=[(tuple(j for j in range(7) if mask>>j&1),mask) for mask in range(1,128)]
subsetrows=[];selection=[];bottlenecks=[];counts=[];oracle_checks=0;pair_counts=0
for model in models:
    base=df[df.model==model].copy();ref=base[(base.G==1000)&(base['T']==25)&(base.state=='reference')];z0=ref[channels].to_numpy()[0]
    for grid in ['fine','coarse']:
        a=base if grid=='fine' else base[base.G.isin([400,700,1000])&base['T'].isin([25,45,65])]
        a=a.reset_index(drop=True);Z=100*np.log(z0/a[channels].to_numpy());u,v=np.triu_indices(len(a),1);g=a.G.to_numpy();t=a['T'].to_numpy();state=a.state.to_numpy();labs=a.matched_label.to_numpy();same_env=(g[u]==g[v])&(t[u]==t[v]);diffstate=state[u]!=state[v];difflabel=labs[u]!=labs[v]
        for task,condition in itertools.product(['state','label'],['known','unknown']):
            eligible=(diffstate if task=='state' else difflabel)&(same_env if condition=='known' else np.ones(len(u),bool));U=u[eligible];V=v[eligible];gap=np.abs(Z[U]-Z[V]);pair_counts+=len(gap);assert len(gap)>0
            records=[]
            for js,mask in subsets:
                d=np.max(gap[:,js],axis=1);k=int(np.argmin(d));rad=float(d[k]/2);amb=[int(np.sum(d<=2*(e+guard))) for e in radii];rec=dict(model=model,grid=grid,task=task,condition=condition,mask=mask,channels='+'.join(channels[j] for j in js),cardinality=len(js),pairs=len(d),critical_radius=rad,bottleneck_A=f'{state[U[k]]}@{g[U[k]]}/{t[U[k]]}',bottleneck_B=f'{state[V[k]]}@{g[V[k]]}/{t[V[k]]}',**{f'amb_{e:g}':n for e,n in zip(radii,amb)})
                records.append(rec);subsetrows.append(rec)
                for e in (radii if mask==127 else [.05]):
                    ee=e+guard;za=Z[U][:,js];zb=Z[V][:,js];intersects=np.all((za-ee<=zb+ee)&(zb-ee<=za+ee),axis=1);n=int(intersects.sum());assert n==rec[f'amb_{e:g}'];oracle_checks+=len(gap)
            for family in ['all','endpoints','voltage','Pmax','Isc+Voc']:
                avail={'all':127,'endpoints':7,'voltage':120,'Pmax':4,'Isc+Voc':3}[family];r=[x for x in records if x['mask']&~avail==0];best=max(r,key=lambda x:x['critical_radius']);bottlenecks.append(dict(model=model,grid=grid,task=task,condition=condition,family=family,**{k:best[k] for k in ('channels','cardinality','critical_radius','bottleneck_A','bottleneck_B','pairs')}))
                for e in radii:
                    good=[x for x in r if x[f'amb_{e:g}']==0];m=min([x['cardinality'] for x in good],default=None);opts=[x['channels'] for x in good if x['cardinality']==m];full=next(x for x in r if x['mask']==avail);selection.append(dict(model=model,grid=grid,task=task,condition=condition,family=family,radius=e,min_cardinality=m,all_minimum_sets=';'.join(opts),ambiguous_full_family=full[f'amb_{e:g}'],pair_count=full['pairs']))
            full=records[-1];counts.append(dict(model=model,grid=grid,task=task,condition=condition,pairs=full['pairs'],critical_radius=full['critical_radius'],**{f'amb_{e:g}':full[f'amb_{e:g}'] for e in radii}))
    print('enumerated',model,flush=True)
save('all_subsets.csv',subsetrows);save('minimum_sets.csv',selection);save('family_best.csv',bottlenecks);save('full_family.csv',counts)
labels=[]
for (model,g,t),a in df.groupby(['model','G','T'],sort=True):
    labels.append(dict(model=model,G=g,T=t,states=len(a),changed_from_STC_label=int((a.matched_label!=a.STC_label).sum()),STC_reference_disagreements=int((a.matched_label!=a.STC_reference_label).sum()),reference_label=a[a.state=='reference'].STC_reference_label.iloc[0]))
save('label_transport.csv',labels)
summary=dict(status='PASS_CONDITIONAL_FINITE_CEC_TRANSPORT_ONLY',cases=len(rows),perturbed_cases=int((df.state!='reference').sum()),model_records=len(models),conditions_per_model=25,coarse_conditions=9,STC_replay_cases=34,nonempty_subsets=127,subset_evaluations=len(subsetrows),eligible_pair_comparisons_across_pools=pair_counts,box_oracle_checks=oracle_checks,max_endpoint_relative_difference=max(x['endpoint_relative_diff'] for x in verification),max_fixed_voltage_relative_difference=max(x['fixed_voltage_relative_diff'] for x in verification),max_current_equation_residual_A=max(x['current_equation_residual_A'] for x in verification),label_changes_from_STC=int((df.matched_label!=df.STC_label).sum()),naive_STC_reference_disagreements=int((df.matched_label!=df.STC_reference_label).sum()),naive_reference_healthy_mislabel=int(((df.state=='reference')&(df.STC_reference_label!='0')).sum()),scope='two CEC parameter records and frozen synthetic perturbation factors; finite grid, no actual sensor bounds or optical/empirical validation')
write('QA.json',summary);print(json.dumps(summary,indent=2))
