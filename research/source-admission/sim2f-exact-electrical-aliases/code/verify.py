"""Independent high-precision check of persisted SIM2-F witnesses (not optimization)."""
import csv,json,sys,hashlib,math
from pathlib import Path
from collections import Counter
from fractions import Fraction
import mpmath as mp
mp.mp.dps=50
ROOT=Path(__file__).resolve().parents[1];OUT=Path(sys.argv[1]) if len(sys.argv)>1 else ROOT/'results'
M=mp.mpf
reg=json.loads((ROOT/'inputs/parameter_register.json').read_text(),parse_float=str)
old=list(csv.DictReader((ROOT/'inputs/parent_cases.csv').open()))
keys=['IL_A','I0_A','Rs_ohm','Rsh_ohm','a_V'];ch=['Isc','Voc','Pmax','V10','V25','V50','V70'];maxdiff=M(0);maxgapdiff=M(0);minlabelmargin=M('inf');checks=0;labelchecks=0;boxchecks=0;proofchecks=0
# Exact SI constants as used in scipy constants; independent CEC parameter construction.
kb=M('1.380649e-23')/M('1.602176634e-19')
def params(model,g,t):
    p={k:M(v) for k,v in reg['cec'][model].items()};tr=M('298.15');tk=t+M('273.15');eg=M('1.121')*(1-M('.0002677')*(tk-tr))
    return [g/1000*(p['I_L_ref']+p['alpha_sc']*(1-p['Adjust']/100)*(tk-tr)),p['I_o_ref']*(tk/tr)**3*mp.exp(M('1.121')/(kb*tr)-eg/(kb*tk)),p['R_s'],p['R_sh_ref']*1000/g,p['a_ref']*tk/tr]
def root(f,l,h):
    fl,fh=f(l),f(h);assert fl*fh<=0
    if fl==0:return l
    if fh==0:return h
    for _ in range(135):
        m=(l+h)/2;fm=f(m)
        if fm==0:return m
        if fl*fm<=0:h=m
        else:l=m;fl=fm
    return (l+h)/2
def solve(model,p):
    il,i0,rs,rsh,a=p
    def cur(d):return il-i0*mp.expm1(d/a)-d/rsh
    def volt(d):return d-rs*cur(d)
    oc=root(cur,M(0),a*mp.log1p(il/i0)*M('1.01'));scd=root(volt,M(0),oc);sc=cur(scd)
    def deriv(d):
        i=cur(d);di=-i0/a*mp.exp(d/a)-1/rsh
        return (1-rs*di)*i+volt(d)*di
    d=root(deriv,scd,oc);im=cur(d);vm=volt(d)
    return [sc,oc,im*vm]+[volt(root(lambda d:cur(d)-M(x),scd,oc)) for x in reg['setpoints_A'][model].values()]
def classify(ref,obs,is_reference=False):
    global minlabelmargin
    if is_reference:return '0'
    i,v,t=[100*mp.log(x/y) for x,y in zip(ref[:3],obs[:3])];c=[i,v,t-i-v];rank=sorted(c);m=min(t,rank[-1]-rank[-2]);minlabelmargin=min(minlabelmargin,m)
    if t<0:return '0'
    assert m>M('1e-7')
    return ['I','V','FF'][c.index(max(c))]
factors={}
for r in old:
    if r['G']=='1000' and r['T']=='25':factors[(r['model'],r['state'])]=[M(r[k])/x for k,x in zip(keys,params(r['model'],M(1000),M(25))) ]
assert len(factors)==34
for name in ['exact_alias_pairs.csv','continuous_witnesses.csv']:
    records=list(csv.DictReader((OUT/name).open()))
    for r in records:
        model=r['model'];gA=M(r['G_A']);gB=M(r['G_B']);tA=M(r.get('T_A',r.get('T')));tB=M(r.get('T_B',r.get('T')));hA=params(model,gA,tA);hB=params(model,gB,tB)
        if name.startswith('exact'):
            # Reconstruct rational k from persisted decimal (e.g. 0.80000000000000004). The protocol values are canonical.
            k=M(str(round(float(r['k']),2)));qA=hA.copy();qB=hB.copy();qA[0]*=k;qB[3]*=k
            assert gB==k*gA and tA==tB
            assert max(abs(a-b)/a for a,b in zip(qA,qB))<M('1e-45');proofchecks+=5
            sA,sB='constructed_IL','constructed_Rsh'
        else:
            sA,sB=r['state_A'],r['state_B'];qA=[a*b for a,b in zip(hA,factors[(model,sA)])];qB=[a*b for a,b in zip(hB,factors[(model,sB)])]
        zA,zB=solve(model,qA),solve(model,qB);refA,refB=solve(model,hA),solve(model,hB)
        for tag,z,ref,s in [('A',zA,refA,sA),('B',zB,refB,sB)]:
            assert classify(ref,z,s=='reference')==r['label_'+tag];labelchecks+=1
            for x,c in zip(z,ch):
                e=abs(x-M(r[tag+'_'+c]))/x;maxdiff=max(maxdiff,e);assert e<M('1e-9');checks+=1
        d=[abs(100*mp.log(a/b)) for a,b in zip(zA,zB)];rad=max(d)/2
        if name.startswith('exact'):assert rad<M('1e-42')
        else:
            diff=abs(rad-M(r['achieved_radius']));maxgapdiff=max(maxgapdiff,diff);assert diff<M('1e-7')
            # Explicit closed-box intersection: midpoint always belongs at r = max gap/2.
            for ee in [max(M(0),rad-M('1e-7')),rad+M('1e-7'),M('.05'),M('.1')]:
                a=[100*mp.log(x) for x in zA];b=[100*mp.log(x) for x in zB];common=all(max(x-ee,y-ee)<=min(x+ee,y+ee) for x,y in zip(a,b));assert common==(ee>=rad);boxchecks+=1
r=json.loads((OUT/'QA.json').read_text());assert r['exact_pairs']==54 and r['different_unique_labels']==54 and r['continuous_witnesses']==16
qa=dict(status='PASS_HIGH_PRECISION_INDEPENDENT',decimal_digits=mp.mp.dps,readout_checks=checks,label_checks=labelchecks,full_parameter_alias_checks=proofchecks,closed_box_checks=boxchecks,max_relative_readout_difference=float(maxdiff),max_achieved_radius_discrepancy=float(maxgapdiff),minimum_positive_label_margin_log=float(minlabelmargin),scope='checks persisted witnesses only; not global search or measurement calibration')
(OUT/'QA_INDEPENDENT.json').write_text(json.dumps(qa,indent=2)+'\n');print(json.dumps(qa,indent=2))
