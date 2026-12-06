"""Conditional CEC aliases, with a bounded numerical search; not a field-validation study."""
import sys, json, hashlib, itertools, math, platform
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np, pandas as pd, scipy, pvlib
from scipy.optimize import brentq, minimize
from scipy.constants import value
ROOT=Path(__file__).resolve().parents[1]; OUT=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'results'; OUT.mkdir(parents=True,exist_ok=True)
expected={'parameter_register.json':'2393ccc33bfb6da032d56578442f81c46827e517be49d5ae8ae09ae5e5c0e348','parent_cases.csv':'1058db8cc558c84592febb50d6f6fe3bfee6ff5d6d54a0cf11a7d4b24d13a9e9','parent_full_family.csv':'ac48ef7d46183346838157d8bef6d0fe4b4e8b12ee18c4bf908a4bfcbfe095b8'}
for f,h in expected.items():assert hashlib.sha256((ROOT/'inputs'/f).read_bytes()).hexdigest()==h
reg=json.loads((ROOT/'inputs/parameter_register.json').read_text()); old=pd.read_csv(ROOT/'inputs/parent_cases.csv',float_precision='round_trip'); full=pd.read_csv(ROOT/'inputs/parent_full_family.csv',float_precision='round_trip'); assert len(old)==850 and pvlib.__version__=='0.15.0'
models=list(reg['cec']); channels=['Isc','Voc','Pmax','V10','V25','V50','V70']; keys=['IL_A','I0_A','Rs_ohm','Rsh_ohm','a_V']; guard=1e-7

def save(name,rows):pd.DataFrame(rows).to_csv(OUT/name,index=False,float_format='%.17g',lineterminator='\n')
def write(name,obj):(OUT/name).write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n')
def cec(p,g,t):
    tr=298.15;tk=t+273.15;k=value('Boltzmann constant in eV/K');eg=1.121*(1-.0002677*(tk-tr))
    return np.array([g/1000*(p['I_L_ref']+p['alpha_sc']*(1-p['Adjust']/100)*(tk-tr)),p['I_o_ref']*(tk/tr)**3*math.exp(1.121/(k*tr)-eg/(k*tk)),p['R_s'],p['R_sh_ref']*1000/g,p['a_ref']*tk/tr])
def end(p,currents):
    il,i0,rs,rsh,a=p
    def I(d):return il-i0*math.expm1(d/a)-d/rsh
    def V(d):return d-rs*I(d)
    oc=brentq(I,0,a*math.log1p(il/i0)*1.01,xtol=1e-12); scd=brentq(V,0,oc,xtol=1e-12);sc=I(scd)
    def dp(d):
        i=I(d);di=-i0/a*math.exp(d/a)-1/rsh
        return (1-rs*di)*i+V(d)*di
    md=brentq(dp,scd,oc,xtol=1e-12)
    assert max(currents)<sc
    return np.r_[sc,oc,I(md)*V(md),[V(brentq(lambda d:I(d)-x,scd,oc,xtol=1e-12)) for x in currents]]
def pv_end(q,currents):
    x=pvlib.pvsystem.singlediode(*q,method='lambertw');return np.r_[[x[k] for k in ('i_sc','v_oc','p_mp')],pvlib.pvsystem.v_from_i(currents,*q,method='lambertw')]
def contribution(ref,z):
    i,v,t=100*np.log(ref[:3]/z[:3]);f=t-i-v;c=np.array([i,v,f]);label='0' if t < -guard else 'tie' if abs(t)<=guard or np.sort(c)[-1]-np.sort(c)[-2]<=guard else ['I','V','FF'][np.argmax(c)]
    return label,[float(i),float(v),float(f),float(t)]
def state_label(state,ref,z):
    if state=='reference':
        assert max(abs(ref-z)/ref)<1e-12
        return '0',[0.,0.,0.,0.]
    return contribution(ref,z)
def gap(a,b):return abs(100*np.log(a/b))
rows=[];curves=[];search=[];qa=[];parent_checks=[];max_curve=0.;max_param=0.;max_cross=0.;exact_identity=0
for model in models:
    p=reg['cec'][model];curr=np.array(list(reg['setpoints_A'][model].values()));base=old[old.model==model].reset_index(drop=True);stc=cec(p,1000,25)
    stc_rows=base[(base.G==1000)&(base['T']==25)];factors={str(r.state):r[keys].astype(float).to_numpy()/stc for _,r in stc_rows.iterrows()}; assert len(factors)==17
    for _,r in base.iterrows():
        q=cec(p,r.G,r['T'])*factors[r.state];z=end(q,curr);err=max(abs(z-r[channels].astype(float).to_numpy())/z);assert err<2e-6
        parent_checks.append(dict(model=model,G=r.G,T=r['T'],state=r.state,max_relative_readout_difference=err))
    for g,t,kstr in itertools.product([500,750,1000],[25,45,65],['0.8','0.9','0.95']):
        k=Q(kstr);glo=Q(g)*k;glo_float=float(glo);kf=float(k)
        # Exact rational identity of the two irradiance-dependent parameters. Others depend on T only.
        il,alpha,adj,rsh=(Q(str(p[s])) for s in ['I_L_ref','alpha_sc','Adjust','R_sh_ref']);C=(il+alpha*(1-adj/100)*(t-25))/1000;D=1000*rsh
        assert k*g*C==glo*C and D/g==k*D/glo;exact_identity+=2
        hA,hB=cec(p,g,t),cec(p,glo_float,t);A=hA.copy();A[0]*=kf;B=hB.copy();B[3]*=kf
        cpA=np.array(pvlib.pvsystem.calcparams_cec(g,t,**p));cpA[0]*=kf;cpB=np.array(pvlib.pvsystem.calcparams_cec(glo_float,t,**p));cpB[3]*=kf
        par=max(float(max(abs(A-B)/A)),float(max(abs(A-cpA)/A)),float(max(abs(B-cpB)/B)));max_param=max(max_param,par);assert par<1e-12
        za,zb=end(A,curr),end(B,curr);pa,pb=pv_end(cpA,curr),pv_end(cpB,curr);cross=max(float(max(abs(za-pa)/za)),float(max(abs(zb-pb)/zb)));max_cross=max(max_cross,cross);assert cross<2e-6
        g7=gap(za,zb);la,ca=contribution(end(hA,curr),za);lb,cb=contribution(end(hB,curr),zb)
        # Evaluate the complete modeled positive-power branch on a shared voltage grid.
        volts=np.linspace(0,min(za[1],zb[1]),501);ia=np.asarray(pvlib.pvsystem.i_from_v(volts,*cpA,method='lambertw'));ib=np.asarray(pvlib.pvsystem.i_from_v(volts,*cpB,method='lambertw'));curve=float(max(abs(ia-ib)));max_curve=max(max_curve,curve);assert curve<1e-9
        pair_id=f'{model.split("__")[-1]}_{g}_{t}_{kstr}';
        for V,Ia,Ib in zip(volts,ia,ib):curves.append(dict(pair_id=pair_id,V=V,I_A=Ia,I_B=Ib))
        rows.append(dict(pair_id=pair_id,model=model,G_A=g,G_B=glo_float,T=t,k=kf,label_A=la,label_B=lb,distinct_unique_labels=la!=lb and 'tie' not in [la,lb],loss_A_pct=100*(1-za[2]/end(hA,curr)[2]),loss_B_pct=100*(1-zb[2]/end(hB,curr)[2]),**{f'A_{s}_log':v for s,v in zip('ivfT',ca)},**{f'B_{s}_log':v for s,v in zip('ivfT',cb)},**{f'A_{s}':v for s,v in zip(channels,za)},**{f'B_{s}':v for s,v in zip(channels,zb)},max_seven_channel_log_gap=float(max(g7)),curve_max_abs_current_difference_A=curve,max_parameter_relative_difference=par,max_independent_pvlib_relative_difference=cross,irradiance_radius_at_overlap_W_m2=float((Q(g)-glo)/2),irradiance_log_radius_at_overlap=50*math.log(1/kf)))
    # Select deterministic eight distinct unordered differing-label state pair seeds from parent grid.
    z=base[channels].to_numpy();u,v=np.triu_indices(len(base),1);labs=base.matched_label.to_numpy();states=base.state.to_numpy();mask=labs[u]!=labs[v];u,v=u[mask],v[mask];d=np.max(np.abs(100*np.log(z[u]/z[v])),axis=1);order=np.argsort(d,kind='stable');seen=set();seeds=[]
    for idx in order:
        a,b=int(u[idx]),int(v[idx]);key=tuple(sorted([states[a],states[b]]))
        if key not in seen:seen.add(key);seeds.append((a,b,float(d[idx])))
        if len(seeds)==8:break
    assert len(seeds)==8
    for rank,(ia,ib,seedgap) in enumerate(seeds,1):
        a,b=base.iloc[ia],base.iloc[ib];sa,sb=a.state,b.state;fa,fb=factors[sa],factors[sb]
        def xy(x):return 400+600*x[0],25+40*x[1],400+600*x[2],25+40*x[3]
        @lru_cache(maxsize=64)
        def evaluated(x):
            ga,ta,gb,tb=xy(x);return end(cec(p,ga,ta)*fa,curr),end(cec(p,gb,tb)*fb,curr)
        def signed(x):
            za,zb=evaluated(tuple(x[:4]));return 100*np.log(za/zb)
        def constraint(x):
            r=signed(x);return np.r_[x[4]-r,x[4]+r]
        x0=np.array([(a.G-400)/600,(a['T']-25)/40,(b.G-400)/600,(b['T']-25)/40]);g0=float(max(abs(signed(x0))));assert abs(g0-seedgap)<1e-5
        fit=minimize(lambda x:x[4],np.r_[x0,g0+1e-8],method='SLSQP',bounds=[(0,1)]*4+[(0,None)],constraints=[{'type':'ineq','fun':constraint}],options={'maxiter':300,'ftol':1e-12})
        xx=np.clip(fit.x[:4],0,1);g1=float(max(abs(signed(xx))));use=bool(g1<g0);x=xx if use else x0;ga,ta,gb,tb=xy(x);qa_,qb_=cec(p,ga,ta)*fa,cec(p,gb,tb)*fb;za,zb=end(qa_,curr),end(qb_,curr);la,ca=state_label(sa,end(cec(p,ga,ta),curr),za);lb,cb=state_label(sb,end(cec(p,gb,tb),curr),zb)
        if la==lb or 'tie' in (la,lb):
            x=x0;ga,ta,gb,tb=xy(x);qa_,qb_=cec(p,ga,ta)*fa,cec(p,gb,tb)*fb;za,zb=end(qa_,curr),end(qb_,curr);la,ca=state_label(sa,end(cec(p,ga,ta),curr),za);lb,cb=state_label(sb,end(cec(p,gb,tb),curr),zb);use=False
        assert la!=lb and 'tie' not in (la,lb)
        pa,pb=pv_end(qa_,curr),pv_end(qb_,curr);gp=gap(pa,pb);gi=gap(za,zb);cross=float(max(max(abs(pa-za)/za),max(abs(pb-zb)/zb)));assert cross<2e-6
        # Conservative reported achieved radius uses larger of two independently evaluated gaps, not a certified error bound.
        rad=float(max(max(gp),max(gi))/2)
        search.append(dict(model=model,seed_rank=rank,state_A=sa,state_B=sb,seed_A_G=a.G,seed_A_T=a['T'],seed_B_G=b.G,seed_B_T=b['T'],seed_grid_radius=seedgap/2,optimizer_success=bool(fit.success),optimizer_status=int(fit.status),optimizer_iterations=int(fit.nit),used_refinement=use,G_A=ga,T_A=ta,G_B=gb,T_B=tb,label_A=la,label_B=lb,achieved_radius=rad,independent_radius=float(max(gi)/2),pvlib_radius=float(max(gp)/2),max_relative_solver_difference=cross,**{f'A_{s}':v for s,v in zip(channels,za)},**{f'B_{s}':v for s,v in zip(channels,zb)},**{f'gap_{s}_log':v for s,v in zip(channels,gi)},**{f'A_{s}_log':v for s,v in zip('ivfT',ca)},**{f'B_{s}_log':v for s,v in zip('ivfT',cb)}))
    print('completed',model,flush=True)
save('exact_alias_pairs.csv',rows);save('exact_alias_curves.csv',curves);save('continuous_witnesses.csv',search);save('parent_replay.csv',parent_checks)
a=pd.DataFrame(rows);s=pd.DataFrame(search);summary=[]
for model in models:
    d=a[a.model==model];w=s[s.model==model];best=w.loc[w.achieved_radius.idxmin()];fr=float(full[(full.model==model)&(full.grid=='fine')&(full.task=='label')&(full.condition=='unknown')].iloc[0].critical_radius)
    summary.append(dict(model=model,exact_pairs=len(d),different_label_pairs=int(d.distinct_unique_labels.sum()),label_pair_counts={f'{x}/{y}':int(n) for (x,y),n in d.groupby(['label_A','label_B']).size().items()},A_loss_pct_range=[float(d.loss_A_pct.min()),float(d.loss_A_pct.max())],B_loss_pct_range=[float(d.loss_B_pct.min()),float(d.loss_B_pct.max())],finite_grid_radius=fr,best_achieved_continuous_radius=float(best.achieved_radius),reduction_pct=100*(1-float(best.achieved_radius)/fr),best_seed_rank=int(best.seed_rank),state_A=best.state_A,state_B=best.state_B,optimizer_successes=int(w.optimizer_success.sum()),refined_witnesses=int(w.used_refinement.sum())))
write('QA.json',dict(status='PASS_CONDITIONAL_MODEL_ALIAS_AND_WITNESSES_ONLY',parent_replay_records=len(parent_checks),max_parent_relative_readout_difference=max(x['max_relative_readout_difference'] for x in parent_checks),exact_pairs=len(rows),exact_rational_parameter_equalities=exact_identity,different_unique_labels=int(a.distinct_unique_labels.sum()),curve_points=len(curves),max_curve_current_difference_A=max_curve,max_parameter_relative_difference=max_param,max_alias_independent_pvlib_relative_difference=max_cross,continuous_witnesses=len(search),optimizer_successes=int(s.optimizer_success.sum()),max_continuous_independent_pvlib_relative_difference=float(s.max_relative_solver_difference.max()),models=summary,scope='CEC effective irradiance and frozen synthetic perturbation rules only; exact structural alias in model, achieved numerical witnesses not global optima; no empirical, optical or calibrated measurement conclusion',environment=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,pandas=pd.__version__,pvlib=pvlib.__version__)))
print((OUT/'QA.json').read_text())
