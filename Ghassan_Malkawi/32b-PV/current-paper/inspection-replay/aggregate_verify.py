from pathlib import Path
import pandas as pd, numpy as np, json, hashlib, math
import run_r244 as r
P=Path(__file__).resolve().parent; O=P/'results'
def read(n):return pd.read_csv(O/(n+'.csv'),dtype={'outer':str,'Mod_ID':str,'module':str},low_memory=False)
def save(d,n):d.to_csv(O/(n+'.csv'),index=False,float_format='%.16g')
def summary(z,cols):
 metrics=['modules','slots','images','regret','mae','bound','strict','zero','declared','violation','bound_violation','covered','joint','hits','informative'];G=z.groupby(cols+['outer'],sort=True,dropna=False)[metrics].mean().reset_index();G['declared_informative']=G.declared*(G.informative>0);G['regret_W_slot']=G.regret*G.slots;G['mae_W']=G.mae*G.modules;G['bound_W_slot']=G.bound*G.slots;G['batches']=1;G['informative_batches']=(G.informative>0).astype(int);G=G.rename(columns={'strict':'strict_batches','declared':'declared_batches','violation':'violation_batches','bound_violation':'bound_violation_batches','covered':'covered_units','joint':'joint_batches','hits':'hit_fraction'});metrics=['batches','informative_batches','modules','slots','images','regret_W_slot','mae_W','bound_W_slot','strict_batches','declared_batches','declared_informative','violation_batches','bound_violation_batches','covered_units','joint_batches','hit_fraction'];res=G.groupby(cols,sort=True,dropna=False)[metrics].sum().reset_index();res['regret_W_slot']/=res.slots;res['bound_W_slot']/=res.slots;res['mae_W']/=res.modules;res['hit_fraction']/=res.slots;return res
b=read('batch_results');f=read('fixed_results');m=read('matched_count_results');u=read('uniform_scenarios');p=read('outer_predictions');cal=read('calibration');e=read('query_events');t=read('query_trajectories');pp=read('parent_parity')
keys=['cohort','protocol','target','record_rule','fraction','radius']
for d,c,n in [(b,keys+['order','width_gate','tau'],'policy_summary'),(f,keys+['mode','selection'],'fixed_summary'),(m,keys+['order','width_gate','tau','policy'],'matched_summary')]:save(summary(d,c),n)
# Uniform scenario summary, independently computed by weighted sums.
u['strict_info']=u.strict&u.informative;u['rg']=u.regret*u.slots;u['bd']=u.bound*u.slots;u['batches']=1
z=u.groupby(['cohort','protocol','target','record_rule','fraction','mode','epsilon'],sort=True).agg(batches=('batches','sum'),informative_batches=('informative','sum'),strict_batches=('strict','sum'),strict_informative=('strict_info','sum'),slots=('slots','sum'),regret_W_slot=('rg','sum'),bound_W_slot=('bd','sum'),joint_batches=('joint','sum'),covered_units=('covered','sum'),modules=('modules','sum')).reset_index();z.regret_W_slot/=z.slots;z.bound_W_slot/=z.slots;save(z,'uniform_summary')
# Independent row-count, unique-key, score, budget, and source parity checks.
assert len(b)==18432 and len(f)==6144 and len(m)==52224 and len(u)==1680 and len(p)==2728 and len(cal)==256 and len(pp)==64
assert not b.duplicated(keys+['outer','order','width_gate','tau']).any();assert not f.duplicated(keys+['outer','mode','selection']).any()
assert (b.images<=b.cap).all() and (b.regret>=-1e-9).all() and (b.bound>=-1e-9).all()
assert (b.loc[b.joint,'regret']<=b.loc[b.joint,'bound']+1e-8).all()
assert (f.loc[f.joint,'regret']<=f.loc[f.joint,'bound']+1e-8).all()
assert (m.loc[m.joint,'regret']<=m.loc[m.joint,'bound']+1e-8).all()
assert pp.max_W.max()<1e-7 and pp.rows.sum()==2728
# Independent scoring from retained row positions for every selected-list row; no optimization code invoked.
groups={k:g for k,g in p.groupby(['cohort','protocol','target','outer'],sort=False)}
rosters={(*k,rule):g.sort_values('row',ascending=rule=='first').drop_duplicates('Mod_ID').sort_values('Mod_ID').truth.to_numpy() for k,g in groups.items() for rule in ['first','last']}
ncheck=0;maxerr=0.
for data in (b,f,m,t):
 for row in data.itertuples(index=False):
  y=rosters[(row.cohort,row.protocol,row.target,row.outer,row.record_rule)];sel=np.array([int(i) for i in str(row.selected).split('|')]);assert len(sel)==row.slots and len(np.unique(sel))==row.slots and len(y)==row.modules and np.all(sel<len(y));rr=(np.sort(y)[-row.slots:].sum()-y[sel].sum())/row.slots;diff=abs(rr-row.regret);assert diff<1e-8;maxerr=max(maxerr,diff);ncheck+=1
# independently verify every counted query in primary tau=1 route against source row/module and image order
for key,g in e.groupby(['cohort','protocol','target','outer','record_rule','fraction','radius','order','width_gate']):
 co,pr,ta,outer,rec,frac,rad,order,gate=key;assert g.step.tolist()==list(range(1,len(g)+1));ro=groups[(co,pr,ta,outer)].sort_values('row',ascending=rec=='first').drop_duplicates('Mod_ID');assert set(zip(g.row,g.module.astype(str))).issubset(set(zip(ro.row,ro.Mod_ID)))
 for _,q in g.groupby('module'):assert q.new_mode.tolist() in ([order],[order,'pair'])
 qq=b[(b.cohort==co)&(b.protocol==pr)&(b.target==ta)&(b.outer==outer)&(b.record_rule==rec)&(b.fraction==frac)&(b.radius==rad)&(b.order==order)&(b.width_gate==gate)&(b.tau==1)];assert len(qq)==1 and qq.images.iloc[0]==len(g)
# primary no-image and full-image prediction replay against R230 summary
arch=pd.read_csv(P/'inputs/R230_ablation_summary.csv');fs=read('fixed_summary');v=fs.query("cohort=='all_461' and target=='current_raw_W' and record_rule=='first' and fraction==0.2 and radius=='max' and selection=='midpoint'");parity=[]
for row in v.itertuples(index=False):
 am={'metadata':'metadata','low':'fusion_low','high':'fusion_high','pair':'fusion_pair'}[row.mode];old=arch.query("task=='reference_raw_W' and protocol==@row.protocol and model==@am").iloc[0];assert abs(row.mae_W-old.MAE_first)<1e-7;parity.append({'protocol':row.protocol,'mode':row.mode,'MAE_difference_W':float(row.mae_W-old.MAE_first),'regret_difference_W_slot':float(row.regret_W_slot-old.regret_W_per_slot)})
# Verify exact formulas exhaustively again, without model refits.
r.check_math()
qa={'scope':'independent verification of completed ledgers and exhaustive exact-box arithmetic; not an independent physical trial','counts':{n:len(d) for n,d in [('batch_results',b),('fixed_results',f),('matched_count_results',m),('uniform_scenarios',u),('outer_predictions',p),('calibration',cal),('query_events',e),('query_trajectories',t),('parent_parity',pp)]},'physical_prediction_parity_rows':int(pp.rows.sum()),'max_prediction_difference_W':float(pp.max_W.max()),'independent_observed_regret_checks':ncheck,'max_observed_regret_difference_W_slot':maxerr,'budget_assertions':len(b),'covered_certificate_checks':int(b.joint.sum()+f.joint.sum()+m.joint.sum()),'primary_summary_parity':parity,'math':r.QA,'input_sha256':{x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in sorted((P/'inputs').glob('*')) if x.is_file()}}
(O/'QA_independent.json').write_text(json.dumps(qa,indent=2)+'\n');print(json.dumps(qa,indent=2))
