"""Reconstruct the frozen make-12 failure from R244 saved forecasts and query logs, no refits.
Usage: python reconstruct_failure.py /path/to/extracted/R244/reproducibility
"""
from pathlib import Path
import sys,json
import pandas as pd,numpy as np
R=Path(__file__).resolve().parent; D=Path(sys.argv[1])/'results'; OUT=R/'inputs'; OUT.mkdir(exist_ok=True)
q="cohort=='all_461' and protocol=='make_grouped' and target=='current_raw_W' and outer=='12'"
read=lambda n:pd.read_csv(D/(n+'.csv'),dtype={'Mod_ID':str,'module':str})
p=read('outer_predictions').query(q).sort_values('row').drop_duplicates('Mod_ID').sort_values('Mod_ID').reset_index(drop=True)
cal=read('calibration').query(q+" and record_rule=='first' and radius=='max'"); assert len(cal)==1
c=cal.iloc[0]; route=q+" and record_rule=='first' and fraction==0.2 and radius=='max' and order=='low' and width_gate==False"
e=read('query_events').query(route).sort_values('step');b=read('batch_results').query(route+' and tau==1');t=read('query_trajectories').query(route+' and step<=5').sort_values('step');assert len(p)==23 and len(e)==5 and len(b)==1 and len(t)==6
b=b.iloc[0];modes=np.array(['metadata']*len(p),dtype=object); truth=p.truth.to_numpy(); k=int(b.slots);oracle=np.argsort(-truth,kind='stable')[:k]
checks=[]; rows=[]
for step in range(6):
 if step:
  ev=e.iloc[step-1]; idx=np.flatnonzero(p.row.to_numpy()==ev.row);assert len(idx)==1 and p.Mod_ID.iloc[idx[0]]==ev.module; modes[idx[0]]=ev.new_mode
 pred=np.array([p.loc[i,mode] for i,mode in enumerate(modes)]);rad=np.array([c[mode] for mode in modes]);l=pred-rad;u=pred+rad
 ref=t.iloc[step];selected=np.array([int(i) for i in str(ref.selected).split('|')]);mask=np.isin(np.arange(len(p)),selected);v=np.where(mask,l,u)
 bound=max(0.,(np.sort(v)[-k:].sum()-l[mask].sum())/k);margin=l[mask].min()-u[~mask].max();regret=(truth[oracle].sum()-truth[mask].sum())/k;covered=(abs(truth-pred)<=rad+1e-8);hits=np.intersect1d(selected,oracle).size
 for field,value in [('bound',bound),('margin',margin),('regret',regret),('mae',np.abs(truth-pred).mean()),('covered',covered.sum()),('hits',hits),('images',np.count_nonzero(modes!='metadata'))]:
  assert abs(float(ref[field])-value)<1e-8,(step,field,ref[field],value);checks.append(dict(step=step,field=field,computed=float(value),archived=float(ref[field])))
 for i in range(len(p)):
  rows.append(dict(step=step,module_id=p.Mod_ID[i],source_row=p.row[i],mode=modes[i],truth_W=truth[i],estimate_W=pred[i],radius_W=rad[i],lower_W=l[i],upper_W=u[i],selected=bool(mask[i]),oracle=bool(i in oracle),covered=bool(covered[i])))
 assert len(selected)==k
assert np.count_nonzero(~covered)==5 and hits==0 and abs(regret-3.00627668)<1e-8 and abs(bound)<1e-8 and abs(margin-7.331773837329619)<1e-8
# The final row in the archived trajectory must equal the separately saved stopping decision.
for field in ['bound','margin','regret','mae','covered','hits','images','selected']:assert str(t.iloc[-1][field])==str(b[field]) or (field!='selected' and abs(float(t.iloc[-1][field])-float(b[field]))<1e-8)
pd.DataFrame(rows).to_csv(OUT/'sandia_failure_trajectory.csv',index=False,float_format='%.17g');pd.DataFrame(checks).to_csv(OUT/'sandia_failure_readback_checks.csv',index=False,float_format='%.17g')
print(json.dumps({'states':6,'modules':23,'module_state_rows':len(rows),'archived_score_checks':len(checks),'final_misses':int((~covered).sum()),'final_hits':int(hits),'final_bound':bound,'final_regret':regret,'final_margin':margin},indent=2))
