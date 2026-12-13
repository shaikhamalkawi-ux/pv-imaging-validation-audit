#!/usr/bin/env python3
"""Post-protocol conditional precision diagnostic; not calibrated coverage or a field threshold."""
from pathlib import Path
import itertools, math, json
import numpy as np,pandas as pd
from run_r244 import certificate,topk
P=Path(__file__).resolve().parent;O=P/'results'
def precision_limit(p,k,tau):
    # Worst loss of the top-midpoint list is max over feasible swap counts m.
    s=topk(p,k);a=np.sort(p[s]);b=np.sort(np.delete(p,s))[::-1];m=np.arange(1,min(k,len(p)-k)+1)
    if not len(m):return math.inf
    gaps=np.cumsum(a[:len(m)]-b[:len(m)])
    return float(np.min((k*tau+gaps)/(2*m)))
def swap_bound(p,k,eps):
    s=topk(p,k);a=np.sort(p[s]);b=np.sort(np.delete(p,s))[::-1];m=np.arange(1,min(k,len(p)-k)+1)
    if not len(m):return 0.
    return float(max(0,np.max(2*m*eps-np.cumsum(a[:len(m)]-b[:len(m)])))/k)
def main():
    n=0
    for N in range(2,6):
      for v in itertools.combinations_with_replacement(range(-2,3),N):
        p=np.array(v,dtype=float)
        for k in range(1,N):
          for tau in [0.,.5,1.,2.,5.]:
            e=precision_limit(p,k,tau);s=topk(p,k);assert abs(certificate(p-e,p+e,s)[0]-tau)<1e-8;assert certificate(p-e-.0001,p+e+.0001,s)[0]>tau+1e-10
            for ep in [0.,.25,.5,1.,2.,5.,10.]:assert abs(swap_bound(p,k,ep)-certificate(p-ep,p+ep,s)[0])<1e-8;n+=1
    a=pd.read_csv(O/'outer_predictions.csv',dtype={'outer':str,'Mod_ID':str});a=a.query("cohort=='all_461' and target=='current_raw_W'");cal=pd.read_csv(O/'calibration.csv',dtype={'outer':str}).query("cohort=='all_461' and target=='current_raw_W' and record_rule=='first'");rows=[]
    for (pr,outer),g in a.groupby(['protocol','outer']):
      g=g.sort_values('row').drop_duplicates('Mod_ID').sort_values('Mod_ID');N=len(g);y=g.truth.to_numpy();k=math.ceil(.2*N)
      for mode in ['metadata','low','high','pair','reference']:
        p=g[mode].to_numpy();sel=topk(p,k);maxerr=float(np.max(abs(y-p)));R=(np.sort(y)[-k:].sum()-y[sel].sum())/k
        for tau in [0.,.5,1.,2.,5.]:
          ep=precision_limit(p,k,tau);rr=cal.query('protocol==@pr and outer==@outer');mx=rr.loc[rr.radius=='max',mode].iloc[0] if mode!='reference' else np.nan;q90=rr.loc[rr.radius=='q90',mode].iloc[0] if mode!='reference' else np.nan
          rows.append(dict(protocol=pr,outer=outer,modules=N,slots=k,informative=N>k,mode=mode,tau_W_slot=tau,largest_uniform_radius_W=ep,inner_max_radius_W=mx,inner_q90_radius_W=q90,observed_outer_max_error_W=maxerr,observed_regret_W_slot=R,inner_max_compatible=bool(mx<=ep) if np.isfinite(mx) else None,inner_q90_compatible=bool(q90<=ep) if np.isfinite(q90) else None,outer_max_compatible=bool(maxerr<=ep)))
          if N>k:assert abs(swap_bound(p,k,ep)-tau)<1e-8
    z=pd.DataFrame(rows);z.to_csv(O/'precision_requirements.csv',index=False,float_format='%.16g');v=z[z.informative];q=v.groupby(['protocol','mode','tau_W_slot']).agg(batches=('outer','count'),min_required_radius_W=('largest_uniform_radius_W','min'),median_required_radius_W=('largest_uniform_radius_W','median'),max_required_radius_W=('largest_uniform_radius_W','max'),inner_max_compatible_batches=('inner_max_compatible','sum'),inner_q90_compatible_batches=('inner_q90_compatible','sum'),outer_max_compatible_batches=('outer_max_compatible','sum')).reset_index();q.to_csv(O/'precision_summary.csv',index=False,float_format='%.16g')
    (O/'QA_precision.json').write_text(json.dumps({'exhaustive_swap_bound_checks':n,'empirical_precision_rows':len(z),'scope':'post-protocol algebraic diagnostic; input requirements only, not proven measurement or prediction error bounds'},indent=2)+'\n');print(q.query("mode=='metadata'").to_string(index=False));print('checks',n)
if __name__=='__main__':main()
