"""Independent 50-digit endpoint audit, no import of primary solver or pvlib."""
import csv,io,json,sys,zipfile,hashlib
from pathlib import Path
from functools import lru_cache
import mpmath as mp
mp.mp.dps=50;M=mp.mpf
parent,out=map(Path,sys.argv[1:]);assert hashlib.sha256(parent.read_bytes()).hexdigest()=='45e1bd8b2af7f2e5245a26675331e6ad7b324e1b91c27f378f01581aa1ecf9cb'
with zipfile.ZipFile(parent) as z:
    reg=json.loads(z.read('inputs/parameter_register.json'),parse_float=str)['cec'];pairs={r['pair_id']:r for r in csv.DictReader(io.StringIO(z.read('results/exact_alias_pairs.csv').decode()))}

def bis(f,a,b):
    fa,fb=f(a),f(b);assert fa*fb<=0
    for _ in range(120):
        m=(a+b)/2;fm=f(m)
        if fm==0:return m
        if fa*fm<=0:b=m
        else:a=m;fa=fm
    return (a+b)/2

@lru_cache(None)
def power(model,g,t,u=M(1),v=M(1)):
    p={k:M(x) for k,x in reg[model].items()};tr=M('298.15');tk=t+M('273.15');kb=M('1.380649e-23')/M('1.602176634e-19');eg=M('1.121')*(1-M('.0002677')*(tk-tr));il=u*g/1000*(p['I_L_ref']+p['alpha_sc']*(1-p['Adjust']/100)*(tk-tr));i0=p['I_o_ref']*(tk/tr)**3*mp.exp(M('1.121')/(kb*tr)-eg/(kb*tk));rs=p['R_s'];rsh=v*p['R_sh_ref']*1000/g;a=p['a_ref']*tk/tr
    def i(d):return il-i0*mp.expm1(d/a)-d/rsh
    def V(d):return d-rs*i(d)
    oc=bis(i,M(0),a*mp.log1p(il/i0)*M('1.01'));sc=bis(V,M(0),oc)
    def slope(d):
        ip=-i0/a*mp.exp(d/a)-1/rsh
        return (1-rs*ip)*i(d)+V(d)*ip
    w=bis(slope,sc,oc);return i(w)*V(w)

@lru_cache(None)
def obs(pid):
    r=pairs[pid];g=M(r['G_A']);return power(r['model'],g,M(r['T']),M(r['G_B'])/g)

max_pp=M(0);checks=0;strict=0;by={}
for r in csv.DictReader((out/'orbit.csv').open()):
    pid=r['pair_id'];p0=obs(pid);pr=power(r['model'],M(r['G_W_m2']),M(r['T_C']));L=100*(1-p0/pr);err=abs(L-M(r['loss_pct']));assert err<M('1e-9');max_pp=max(max_pp,err);checks+=1;by.setdefault(pid,[]).append(L)
for v in by.values():
    assert len(v)==11 and all(a<b for a,b in zip(v,v[1:]));strict+=10
intervals=0;max_error=M(0);nested={}
for r in csv.DictReader((out/'intervals.csv').open()):
    pid=r['pair_id'];p0=obs(pid);g=[M(r['G_lo_W_m2']),M(r['G_hi_W_m2'])];assert g[0]<=g[1];vals=[100*(1-p0/power(r['model'],x,M(r['T_C']))) for x in g];a,b=vals;rad=(b-a)/2;mid=(a+b)/2
    for x,y in zip([a,b,mid,rad],[r['loss_lo_pct'],r['loss_hi_pct'],r['minimax_estimate_pct'],r['minimax_error_pp']]):
        err=abs(x-M(y));assert err<M('1e-9');max_error=max(err,max_error)
    nested.setdefault(pid,[]).append((a,b));intervals+=1
for values in nested.values():
    assert len(values)==4 and all(a<=c<=d<=b for (a,b),(c,d) in zip(values,values[1:]));assert values[-1][0]==values[-1][1]
assert checks==594 and intervals==216 and strict==540
qa=dict(status='PASS_INDEPENDENT_50_DIGIT',orbit_loss_checks=checks,intervals=intervals,interval_endpoint_midpoint_radius_checks=4*intervals,monotonic_checks=strict,nested_interval_families=len(nested),max_orbit_loss_difference_pp=float(max_pp),max_interval_quantity_difference_pp=float(max_error),precision_digits=mp.mp.dps,scope='high precision numerical audit, not a roundoff enclosure; exact interval follows from analytic monotonicity')
(out/'QA_INDEPENDENT.json').write_text(json.dumps(qa,indent=2)+'\n');print(json.dumps(qa,indent=2))
