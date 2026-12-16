"""Retrospective endpoint-support sensitivity of assignment effects. No fits.
Uses original I4 and M3/P3 archived forecasts and frozen pair/group definitions.
All arithmetic is floating-point; analytic extrema of the piecewise affine curve.
"""
from pathlib import Path
import itertools,json,hashlib
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent; IN=ROOT/'inputs'; OUT=ROOT/'results'; OUT.mkdir(exist_ok=True)
TOL=1e-10

def close(a,b):
    assert np.allclose(a,b,atol=2e-9,rtol=2e-10), (a,b)

def build_pairs(source,rep,model):
    if source=='INFINITY':
        d=pd.read_csv(IN/f'INFINITY_{rep}_predictions.csv'); d=d[(d.scheme=='LOGO')&(d.model==model)&d.arm.isin(['N','RC'])]
        assert not d.duplicated(['module_id','arm']).any()
        p=d.pivot(index=['module_id','aging_group_id','measured_loss_pp'],columns='arm',values='predicted_loss_pp').reset_index().set_index('module_id'); pairs=pd.read_csv(IN/'INFINITY_pairs.csv')
        out=[]
        for x in pairs.itertuples():
            a,b=p.loc[x.module_i],p.loc[x.module_j]; assert a.aging_group_id==b.aging_group_id==x.aging_group_id
            out.append((x.aging_group_id,str(x.module_i),str(x.module_j),a.measured_loss_pp,b.measured_loss_pp,a.N,b.N,a.RC,b.RC))
        assert len(out)==27 and len(p)==31
        base=pd.read_csv(IN/f'INFINITY_{rep}_pair_metrics.csv'); base=base[base.model==model].set_index('rule'); arms=['N','RC']; cols=['mae_regret_pp','mse_regret_pp2']; ng=11
    else:
        aug='E' if source=='Mateo' else 'EL'; scheme='LOCL' if source=='Mateo' else 'LODO'; d=pd.read_csv(IN/f'{source}_predictions.csv'); d=d[(d.scheme==scheme)&(d['transform']==rep)&(d.model==model)&d.arm.isin(['N',aug])]
        assert not d.duplicated(['key','arm']).any()
        p=d.pivot(index=['group','current','key','actual'],columns='arm',values='predicted').reset_index(); out=[]
        for _,g in p.groupby(['group','current'] if source=='Mateo' else 'group'):
            for a,b in itertools.combinations(g.to_dict('records'),2):
                out.append((a['group'],a['key'],b['key'],a['actual'],b['actual'],a['N'],b['N'],a[aug],b[aug]))
        assert len(out)==(2655 if source=='Mateo' else 1422) and len(p)==(855 if source=='Mateo' else 76)
        base=pd.read_csv(IN/f'{source}_pair_metrics.csv'); base=base[(base['transform']==rep)&(base.model==model)&(base.contrast==aug+'-N')].set_index('rule'); arms=['N',aug];cols=['group_equal_MAE_regret','group_equal_MSE_regret']; ng=24 if source=='Mateo' else 2
    x=pd.DataFrame(out,columns=['group','key_i','key_j','y_i','y_j','n_i','n_j','e_i','e_j']); assert x.group.nunique()==ng
    return x,base,arms,cols

def calculate(x):
    a=x[['y_i','y_j']].to_numpy(); b=x[['n_i','n_j']].to_numpy(); c=x[['e_i','e_j']].to_numpy(); assert np.isfinite(np.r_[a,b,c]).all()
    y=np.sort(a,axis=1); n=np.sort(b,axis=1); e=np.sort(c,axis=1); v=e-n
    w=(1/x.groupby('group').group.transform('size')/x.group.nunique()).to_numpy(); close(w.sum(),1)
    truth=np.sign(a[:,1]-a[:,0]); sn=np.sign(b[:,1]-b[:,0]); se=np.sign(c[:,1]-c[:,0]); qn=(1-truth*sn)/2; qe=(1-truth*se)/2; dq=qe-qn
    # truth ties yield zero penalty automatically. Score ties receive half of reversal penalty.
    def penalty(z):
        return np.maximum(0,np.minimum(y[:,1],z[:,1])-np.maximum(y[:,0],z[:,0])),(y[:,1]-y[:,0])*(z[:,1]-z[:,0])
    def loss(z,sg,pow):
        left=(np.abs(a-z)**pow).mean(axis=1); right=(np.abs(a-z[:,::-1])**pow).mean(axis=1)
        return ((1+sg)/2)*left+((1-sg)/2)*right
    def curve(l):
        p1,p2=penalty(n+l*v);return np.array([w@(dq*p1),w@(dq*p2)])
    # Changes of active min/max and positive part can only occur at endpoint/truth crossings.
    active=dq!=0
    breaks=[0.,1.]
    for j,k in itertools.product(range(2),repeat=2):
        mask=active&(v[:,j]!=0); r=(y[mask,k]-n[mask,j])/v[mask,j]; breaks.extend(r[(r>0)&(r<1)])
    breaks=np.unique(breaks); vals=np.array([curve(l) for l in breaks]); d0,d1=vals[0],vals[-1]
    # Direct four-cell scoring at each end; order scores independent of chosen endpoint support.
    rows=[]; groups=[]; diagnostics=[]
    for j,power in enumerate([1,2]):
        Cn=(np.abs(y-n)**power).mean(axis=1); Ce=(np.abs(y-e)**power).mean(axis=1)
        nn=loss(n,sn,power); ne=loss(n,se,power); en=loss(e,sn,power); ee=loss(e,se,power)
        pn=penalty(n)[j]; pe=penalty(e)[j]
        close(nn-Cn,qn*pn);close(ne-Cn,qe*pn);close(en-Ce,qn*pe);close(ee-Ce,qe*pe)
        close(ee,(np.abs(a-c)**power).mean(axis=1));close(nn,(np.abs(a-b)**power).mean(axis=1))
        # Symmetric two-path allocation; interaction is the dependence on the chosen endpoints.
        Dn=w@(ne-nn); De=w@(ee-en); A=(Dn+De)/2; E=(w@(en-nn)+w@(ee-ne))/2; total=w@(ee-nn);close(total,A+E);close(Dn,d0[j]);close(De,d1[j]);close(De-Dn,w@(dq*(pe-pn)))
        lo=vals[:,j].min(); hi=vals[:,j].max(); mn=breaks[vals[:,j].argmin()];mx=breaks[vals[:,j].argmax()]
        if power==2:close(vals[:,j],d0[j]+breaks*(d1[j]-d0[j]))
        for l in np.linspace(0,1,41):
            z=n+l*v; direct=w@(loss(z,se,power)-loss(z,sn,power));exact=curve(l)[j];close(direct,exact);assert lo-2e-9*(1+abs(lo))<=direct<=hi+2e-9*(1+abs(hi))
        cls='improves throughout' if hi < -TOL else 'worsens throughout' if lo > TOL else 'changes sign' if lo < -TOL and hi > TOL else 'includes zero / one-sided'
        rows.append(dict(loss='MAE' if power==1 else 'MSE',C_N=w@Cn,C_EL=w@Ce,L_NN=w@nn,L_NE=w@ne,L_EN=w@en,L_EE=w@ee,N_regret=w@(nn-Cn),EL_on_N_regret=w@(ne-Cn),N_on_EL_regret=w@(en-Ce),EL_regret=w@(ee-Ce),delta_order_N=Dn,delta_order_EL=De,interaction=De-Dn,symmetric_order=A,symmetric_endpoint=E,own_total=total,minimum=lo,maximum=hi,lambda_min=mn,lambda_max=mx,breakpoints=len(breaks),classification=cls))
        t=pd.DataFrame({'group':x.group,'N_order_delta':ne-nn,'EL_order_delta':ee-en,'total_delta':ee-nn});
        for g,r in t.groupby('group'):
            groups.append(dict(group=g,loss=rows[-1]['loss'],pairs=len(r),**r.drop(columns='group').mean().to_dict()))
    for l,vv in zip(breaks,vals):diagnostics.append(dict(lam=l,MAE=vv[0],MSE=vv[1]))
    return rows,groups,diagnostics

def main():
    summaries=[];group_rows=[];curves=[];pairs=0;old_checks=0
    for source,reps in [('INFINITY',['full_raw','center80_raw','full_normalized']),('Mateo',['full','center80']),('Polenghi',['full','center80'])]:
        for rep,model in itertools.product(reps,['ExtraTrees','Ridge_10']):
            x,base,arms,cols=build_pairs(source,rep,model); rows,g,c=calculate(x); meta=dict(source=source,representation=rep,model=model,pairs=len(x),groups=x.group.nunique());pairs+=len(x)
            for r,col in zip(rows,cols):close(r['N_regret'],base.loc[arms[0],col]);close(r['EL_on_N_regret'],base.loc[arms[1],col]);old_checks+=2
            summaries.extend([meta|r for r in rows]);group_rows.extend([meta|r for r in g]);curves.extend([meta|r for r in c]);
    pd.DataFrame(summaries).to_csv(OUT/'summary.csv',index=False,float_format='%.15g');pd.DataFrame(group_rows).to_csv(OUT/'group_contrasts.csv',index=False,float_format='%.15g');pd.DataFrame(curves).to_csv(OUT/'breakpoint_curves.csv',index=False,float_format='%.15g')
    # Randomized algebra/endpoint envelope tests, including degenerate and tied cases.
    rng=np.random.default_rng(257)
    for k in range(500):
        a=rng.integers(-10,11,size=(7,6)).astype(float) if k%2==0 else rng.normal(size=(7,6));x=pd.DataFrame(a,columns=['y_i','y_j','n_i','n_j','e_i','e_j']);x['group']=[0,0,0,1,1,2,2];calculate(x)
    qa=dict(status='PASS',configurations=14,loss_configurations=28,dependent_pair_configuration_occurrences=pairs,old_fixed_N_readback_checks=old_checks,synthetic_identity_envelope_checks=500,grid_direct_scoring_points_per_loss=41,scope='Analytic breakpoint extrema evaluated in floating point. Retrospective endpoint homotopy; no new fits, source data, uncertainty or deployment guarantee.',inputs={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in sorted(IN.glob('*.csv'))})
    (OUT/'QA.json').write_text(json.dumps(qa,indent=2)+'\n');print(json.dumps(qa,indent=2)); print(pd.DataFrame(summaries)[['source','representation','model','loss','delta_order_N','delta_order_EL','minimum','maximum','classification','symmetric_order','symmetric_endpoint','own_total']].to_string(index=False))
if __name__=='__main__':main()
