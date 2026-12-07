"""SIM2-G: exact parameter-orbit construction and numerical sharp-loss illustration."""
import argparse,csv,hashlib,io,json,math,sys,tempfile,zipfile
from fractions import Fraction as Q
from pathlib import Path
import numpy as np
from scipy.optimize import brentq,minimize_scalar
PARENT='45e1bd8b2af7f2e5245a26675331e6ad7b324e1b91c27f378f01581aa1ecf9cb'
WHEEL='d40aed5188b75e2ac21299af506a91ea1fac013d837caa73e20e27dd49239c5a'

def sha(b): return hashlib.sha256(b).hexdigest()
def load(parent):
    assert sha(parent.read_bytes())==PARENT
    with zipfile.ZipFile(parent) as z:
        assert z.testzip() is None
        for ln in z.read('SHA256SUMS.txt').decode().splitlines():
            h,n=ln.split('  ',1);assert sha(z.read(n))==h
        reg=json.loads(z.read('inputs/parameter_register.json'),parse_float=str)
        rows=list(csv.DictReader(io.StringIO(z.read('results/exact_alias_pairs.csv').decode())))
        with zipfile.ZipFile(io.BytesIO(z.read('inputs/02_pvlib_CEC.zip'))) as q:
            wheel=q.read('software_source/pvlib-0.15.0-py3-none-any.whl');assert sha(wheel)==WHEEL
    assert len(rows)==54
    return reg,rows,wheel

def params(p,g,t):
    p={k:float(v) for k,v in p.items()};tr=298.15;tk=t+273.15;kb=1.380649e-23/1.602176634e-19
    eg=1.121*(1-.0002677*(tk-tr))
    return np.array([g/1000*(p['I_L_ref']+p['alpha_sc']*(1-p['Adjust']/100)*(tk-tr)),p['I_o_ref']*(tk/tr)**3*math.exp(1.121/(kb*tr)-eg/(kb*tk)),p['R_s'],p['R_sh_ref']*1000/g,p['a_ref']*tk/tr])

def readouts(p):
    il,i0,rs,rsh,a=p
    def residual(i,v):return il-i0*math.expm1((v+rs*i)/a)-(v+rs*i)/rsh-i
    voc=brentq(lambda v:residual(0,v),0,a*math.log1p(il/i0)*1.01,xtol=1e-12)
    def cur(v):
        if v>=voc:return 0.
        return brentq(lambda i:residual(i,v),0,il*1.01,xtol=1e-13)
    opt=minimize_scalar(lambda v:-v*cur(v),bounds=(0,voc),method='bounded',options={'xatol':1e-11})
    assert opt.success
    return np.array([cur(0.),voc,-opt.fun])

def write_csv(path,rows):
    with path.open('w',newline='',encoding='utf8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n');w.writeheader();w.writerows(rows)

def run(parent,out):
    reg,rows,wheel=load(parent);out.mkdir(parents=True,exist_ok=False)
    with tempfile.TemporaryDirectory() as td:
        with zipfile.ZipFile(io.BytesIO(wheel)) as z:z.extractall(td)
        sys.path.insert(0,td)
        import pvlib
        assert pvlib.__version__=='0.15.0'
        maxpv=maxparams=maxold=0.;rational=0;sequence=0;orbit=[];intervals=[];summ=[]
        for r in rows:
            model=r['model'];p=reg['cec'][model];hi=Q(r['G_A']);lo=Q(r['G_B']);k=lo/hi;t=float(r['T']);assert 0<lo<hi
            # uG=lo and v/G=1/hi, with both multipliers <=1.
            f=params(p,float(hi),t);f[0]*=float(k);obs=readouts(f)
            for a,field in zip(obs,['A_Isc','A_Voc','A_Pmax']):maxold=max(maxold,abs(a-float(r[field]))/a)
            def calc(g):
                nonlocal maxpv,maxparams,rational
                u=lo/g;v=g/hi;assert 0<u<=1 and 0<v<=1
                assert u*g==lo and v/g==1/hi;rational+=2
                h=params(p,float(g),t);eff=h.copy();eff[0]*=float(u);eff[3]*=float(v)
                maxparams=max(maxparams,float(np.max(np.abs(eff-f)/f)))
                z=readouts(h);m=pvlib.pvsystem.singlediode(*h,method='lambertw');pv=np.array([m[x] for x in ['i_sc','v_oc','p_mp']]);maxpv=max(maxpv,float(np.max(abs(z-pv)/z)))
                return u,v,z,100*(1-obs[2]/z[2])
            yy=[]
            for j in range(11):
                g=lo+(hi-lo)*Q(j,10);u,v,z,L=calc(g);yy.append(L)
                orbit.append(dict(pair_id=r['pair_id'],model=model,T_C=t,G_W_m2=float(g),u=float(u),v=float(v),P_observed_W=obs[2],P_healthy_W=z[2],loss_pct=L))
            assert all(b>a for a,b in zip(yy,yy[1:]));sequence+=10
            assert abs(yy[0]-float(r['loss_B_pct']))<1e-7 and abs(yy[-1]-float(r['loss_A_pct']))<1e-7
            mid=(lo+hi)/2
            for frac in [Q(1),Q(1,2),Q(1,4),Q(0)]:
                a=mid-frac*(hi-lo)/2;b=mid+frac*(hi-lo)/2
                _,_,_,L=calc(a);_,_,_,U=calc(b);radius=(U-L)/2;center=(U+L)/2
                assert L<=U and yy[0]-1e-9<=L<=U<=yy[-1]+1e-9
                assert abs(max(abs(center-L),abs(center-U))-radius)<1e-12
                intervals.append(dict(pair_id=r['pair_id'],model=model,T_C=t,G_lo_W_m2=float(a),G_hi_W_m2=float(b),width_fraction=float(frac),loss_lo_pct=L,loss_hi_pct=U,minimax_estimate_pct=center,minimax_error_pp=radius))
            # Known ratios at three hypothetical positive irradiances cannot break a shared scaling.
            # Check rational uG and v/G under the same transform c for every observation.
            u0=k;v0=Q(1);c=(1+k)/2;u1=u0/c;v1=c*v0
            assert 0<u1<=1 and 0<v1<=1
            for g in (hi,hi*Q(9,10),hi*Q(4,5)):
                g1=c*g;assert u0*g==u1*g1 and v0/g==v1/g1;sequence+=2
        assert maxold<1e-7 and maxpv<1e-7 and maxparams<1e-12
        for model in reg['cec']:
            for f in [1.,.5,.25,0.]:
                a=[x['minimax_error_pp'] for x in intervals if x['model']==model and x['width_fraction']==f];assert len(a)==27
                summ.append(dict(model=model,width_fraction=f,n=len(a),min_pp=min(a),median_pp=float(np.median(a)),max_pp=max(a)))
        write_csv(out/'orbit.csv',orbit);write_csv(out/'intervals.csv',intervals);write_csv(out/'summary.csv',summ)
        qa=dict(status='PASS_CONDITIONAL_ORBIT_ONLY',parent_archive_sha256=PARENT,parents=54,orbit_points=len(orbit),intervals=len(intervals),rational_invariant_checks=rational,strict_monotone_adjacent_checks=540,repeated_measurement_invariant_checks=324,max_relative_effective_parameter_difference=maxparams,max_relative_pvlib_endpoint_difference=maxpv,max_relative_parent_observed_endpoint_difference=maxold,environment=dict(python=sys.version.split()[0],numpy=np.__version__,pvlib=pvlib.__version__),scope='exact model parameter orbit at known temperature; no general measured-IV inverse, calibrated uncertainty, optical or empirical claim')
        (out/'QA.json').write_text(json.dumps(qa,indent=2)+'\n');print(json.dumps(qa,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('parent',type=Path);p.add_argument('out',type=Path);a=p.parse_args();run(a.parent,a.out)
