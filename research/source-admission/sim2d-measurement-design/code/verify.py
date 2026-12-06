"""Independent interval-intersection and direct log-gap audit of SIM2-D outputs."""
import csv,sys,json,itertools,math
from decimal import Decimal as D,localcontext
from fractions import Fraction as F
from pathlib import Path
root=Path(sys.argv[1]);read=lambda f:list(csv.DictReader((root/f).open()));C=['Isc','Voc','Pmax','V25','V50','V75','V90'];rr=read('raw_readouts.csv');zr=read('log_coordinates.csv');ss=read('all_subsets.csv');qs=read('fixed_current_QA.csv');mins=read('minimum_channels.csv');phys=read('singleton_physical_radius.csv');pairs=list(itertools.combinations(range(6),2));assert len(rr)==len(zr)==6 and len(ss)==127 and len(qs)==24
Z=[[F(r[c]) for c in C] for r in zr];T=[[F(r['tight_'+c]) for c in C] for r in zr];assert [r['pattern'] for r in rr]==[r['pattern'] for r in zr];pairlog=0
with localcontext() as ctx:
    ctx.prec=60
    for prefix,X in [('',Z),('fine_',T)]:
        for i,j in pairs:
            for k,c in enumerate(C):
                a=D(100)*(D(rr[i][prefix+c])/D(rr[j][prefix+c])).ln();b=X[j][k]-X[i][k];b=D(b.numerator)/D(b.denominator);assert abs(a-b)<=D('1.1e-30');pairlog+=1

def intersects(X,ij,js,e):
    i,j=ij
    return all(max(X[i][k]-e,X[j][k]-e)<=min(X[i][k]+e,X[j][k]+e) for k in js)

def sep(X,js,e):return not any(intersects(X,ij,js,e) for ij in pairs)
subsets={int(s['mask']):s for s in ss};assert set(subsets)==set(range(1,128));bounds=0
for s in ss:
    mask=int(s['mask']);js=[k for k in range(7) if mask&(1<<k)];assert s['channels']=='+'.join(C[k] for k in js)
    for X,key in [(Z,'critical_radius_log'),(T,'tight_fixed_readout_critical_radius_log')]:
        r=F(s[key]);assert r>0 and not sep(X,js,r);assert sep(X,js,r-F('1e-32'));assert not sep(X,js,r+F('1e-32'));bounds+=3
checks=0;family={'endpoints':set(range(3)),'fixed_voltage':set(range(3,7)),'all':set(range(7))}
for r in mins:
    cols=family[r['family']];e=F(r['radius_log']);sets=[(m,[k for k in range(7) if m&(1<<k)]) for m in range(1,128)];sets=[(m,js) for m,js in sets if set(js)<=cols]
    out=[];counts=[]
    for X in [Z,T]:
        feasible=[]
        for m,js in sets:
            a=[intersects(X,ij,js,e) for ij in pairs];checks+=len(a)
            if not any(a):feasible.append((m,js))
        counts.append(len(feasible));out.append(feasible)
    assert counts==[int(r['nominal_feasible_mask_count']),int(r['tight_feasible_mask_count'])]
    assert counts[0]==counts[1]
    k=min([len(js) for m,js in out[0]],default=0);assert r['min_channels']==(str(k) if k else 'INFEASIBLE')
    got='; '.join('+'.join(C[j] for j in js) for m,js in out[0] if len(js)==k);assert got==r['feasible_min_subsets']
    assert int(r['full_family_ambiguous_pairs'])==sum(intersects(Z,p,sorted(cols),e) for p in pairs)
for r in phys:
    c=r['channel'];x=[F(v[c]) for v in rr];g=min(abs(x[i]-x[j]) for i,j in pairs)/2;assert g==F(r['critical_absolute_radius']);assert any(max(x[i]-g,x[j]-g)<=min(x[i]+g,x[j]+g) for i,j in pairs);assert not any(max(x[i]-g+F('1e-20'),x[j]-g+F('1e-20'))<=min(x[i]+g-F('1e-20'),x[j]+g-F('1e-20')) for i,j in pairs)
maxima={k:max(float(x[k]) for x in qs) for k in ['absolute_difference_V','relative_difference','section_KCL_A','parallel_KVL_V','power_balance_W','max_cell_equation_residual_A']};assert maxima['relative_difference']<1e-8 and maxima['section_KCL_A']<1e-7 and maxima['parallel_KVL_V']<1e-7 and maxima['power_balance_W']<1e-5 and maxima['max_cell_equation_residual_A']<1e-7
# Thresholds here are numerical diagnostics, not sensor specifications.
res={'status':'PASS','direct_decimal_log_gap_checks':pairlog,'exact_stored_coordinate_boundary_checks':bounds,'independent_interval_intersection_checks':checks,'physical_singleton_checks':7,'new_fixed_current_conditions':len(qs),'paired_balance_diagnostics_max':maxima,'scope':'finite simulated catalogue; exact decision tests for rounded stored centers; not a calibrated measurement-error budget or proof of numerical enclosure'}
(root/'QA_INDEPENDENT.json').write_text(json.dumps(res,indent=2)+'\n');print(json.dumps(res,indent=2))
