"""Finite catalogue separation; no calibrated uncertainties. Uses decimal-stored readouts."""
import csv,json,math,sys,itertools
from decimal import Decimal as D,localcontext
from pathlib import Path
ROOT=Path(sys.argv[1]);C=['Isc','Voc','Pmax','V25','V50','V75','V90'];R=['0','0.0001','0.001','0.01','0.05','0.1','0.2','0.5','1'];F={'endpoints':C[:3],'fixed_voltage':C[3:],'all':C}
raw=list(csv.DictReader((ROOT/'raw_readouts.csv').open()));names=[r['pattern'] for r in raw];pairs=list(itertools.combinations(range(len(names)),2));assert len(names)==6 and len(pairs)==15
# Log coordinates rounded to 30 fractional decimal places; convert to exact rationals for all discrete tests.
from fractions import Fraction as Q
with localcontext() as ctx:
    ctx.prec=50
    vals={k:[[D(100)*(D(raw[0][p+c])/D(r[p+c])).ln() for c in C] for r in raw] for k,p in [('nominal',''),('tight','fine_')]}
    # quantization to a disclosed decimal grid, much finer than any numerical diagnostic
    vals={k:[[v.quantize(D('1e-30')) for v in r] for r in a] for k,a in vals.items()}
Z={k:[[Q(x) for x in r] for r in a] for k,a in vals.items()};X=Z['nominal'];Y=Z['tight'];d=[[abs(X[i][j]-X[k][j]) for j in range(7)] for i,k in pairs];df=[[abs(Y[i][j]-Y[k][j]) for j in range(7)] for i,k in pairs]
def ds(q):
    with localcontext() as ctx:
        ctx.prec=80
        return str(D(q.numerator)/D(q.denominator))
def write(name,rows):
    with (ROOT/name).open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
write('log_coordinates.csv',[dict(pattern=n,**{c:str(vals['nominal'][i][j]) for j,c in enumerate(C)},**{'tight_'+c:str(vals['tight'][i][j]) for j,c in enumerate(C)}) for i,n in enumerate(names)])
write('pair_gaps.csv',[dict(a=names[i],b=names[k],**{c:ds(d[q][j]) for j,c in enumerate(C)},**{'tight_'+c:ds(df[q][j]) for j,c in enumerate(C)}) for q,(i,k) in enumerate(pairs)])
subsets=[];selection={};N=0;critical={};critical_fine={}
for mask in range(1,128):
    js=[j for j in range(7) if mask>>j&1];r=min(max(a[j] for j in js) for a in d)/2;r2=min(max(a[j] for j in js) for a in df)/2;critical[mask]=r;critical_fine[mask]=r2
    bott=[f'{names[i]} | {names[k]}' for q,(i,k) in enumerate(pairs) if max(d[q][j] for j in js)==2*r]
    subsets.append(dict(mask=mask,channels='+'.join(C[j] for j in js),count=len(js),critical_radius_log=ds(r),tight_fixed_readout_critical_radius_log=ds(r2),abs_radius_change_log=ds(abs(r-r2)),bottlenecks='; '.join(bott)))
write('all_subsets.csv',subsets)
opt=[];mins=[];amb=[]
for name,cols in F.items():
    masks=[m for m in critical if all(C[j] in cols for j in range(7) if m>>j&1)]
    for count in range(1,len(cols)+1):
        mm=[m for m in masks if m.bit_count()==count];best=max(critical[m] for m in mm);w=[m for m in mm if critical[m]==best]
        opt.append(dict(family=name,cardinality=count,best_radius_log=ds(best),optimal_count=len(w),optimal_subsets='; '.join('+'.join(C[j] for j in range(7) if m>>j&1) for m in w),tight_best_radius_log=ds(max(critical_fine[m] for m in mm))))
    for e in R:
        q=Q(e);feas=[m for m in masks if critical[m]>q];c=min([m.bit_count() for m in feas],default=None);w=[m for m in feas if m.bit_count()==c]
        full=sum(1<<C.index(k) for k in cols);unresolved=[f'{names[i]} | {names[k]}' for h,(i,k) in enumerate(pairs) if max(d[h][j] for j in range(7) if full>>j&1)<=2*q]
        mins.append(dict(family=name,radius_log=e,min_channels=c if c is not None else 'INFEASIBLE',feasible_min_subsets='; '.join('+'.join(C[j] for j in range(7) if m>>j&1) for m in w),full_family_ambiguous_pairs=len(unresolved),tight_feasible_mask_count=sum(critical_fine[m]>q for m in masks),nominal_feasible_mask_count=len(feas)))
        for p in unresolved:amb.append(dict(family=name,radius_log=e,unresolved_pair=p))
write('best_by_cardinality.csv',opt);write('minimum_channels.csv',mins);write('unresolved_full_family_pairs.csv',amb)
physical=[]
for j,c in enumerate(C):
    # Absolute physical measurement radius, same units as this readout (not shared across channels).
    a=[Q(r[c]) for r in raw];g=[abs(a[i]-a[k])/2 for i,k in pairs];v=min(g);i,k=pairs[g.index(v)]
    physical.append(dict(channel=c,unit='A' if j==0 else 'W' if j==2 else 'V',critical_absolute_radius=ds(v),bottleneck_a=names[i],bottleneck_b=names[k],critical_log_radius=ds(critical[1<<j])))
write('singleton_physical_radius.csv',physical)
summary=dict(status='PASS_CONDITIONAL_CATALOGUE_ONLY',patterns=len(names),pairs=len(pairs),channels=len(C),nonempty_subsets=len(critical),sensitivity_radii=R,all_family_radius_log=ds(critical[127]),endpoint_radius_log=ds(critical[7]),fixed_voltage_radius_log=ds(critical[120]),best_singleton=max(C,key=lambda c:critical[1<<C.index(c)]),best_fixed_voltage_singleton=max(C[3:],key=lambda c:critical[1<<C.index(c)]),max_subset_critical_radius_change_from_tight_fixed_readouts=ds(max(abs(critical[m]-critical_fine[m]) for m in critical)),scope='finite synthetic scenario identity only; all five perturbed scenarios FF; no empirical uncertainties, real EL images, fault causes or general measurement sufficiency')
(ROOT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
