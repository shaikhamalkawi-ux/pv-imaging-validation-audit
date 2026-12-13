"""Independent serialized-output checks. No model refit or raw pixel reread."""
from pathlib import Path
import csv,json,math,statistics as st
from collections import defaultdict
R=Path(__file__).resolve().parent/'results'
def read(n):return list(csv.DictReader(open(R/(n+'.csv'),newline='')))
def close(a,b,atol=2e-10):assert math.isclose(float(a),float(b),abs_tol=atol,rel_tol=2e-12),(a,b)
def groups(rows,key):
 d=defaultdict(list)
 for r in rows:d[tuple(r[k] for k in key)].append(r)
 return d
def avg(rows,key):return st.mean(float(r[key]) for r in rows)
p=read('predictions'); m=read('metrics'); c=read('contrasts'); rc=read('representation_comparison'); pp=read('pair_predictions'); pm=read('pair_metrics'); f=read('fold_membership'); keys=['representation','scheme','model','arm'];g=groups(p,keys);by={tuple(r[k] for k in keys+['module_id']):r for r in p}; assert len(by)==len(p)==4914
for r in p:
 a=float(r['predicted_loss_pp']);b=float(r['measured_loss_pp']);close(r['abs_error_pp'],abs(a-b));close(r['squared_error_pp2'],(a-b)**2)
base=groups([r for r in p if r['arm']=='N'],['scheme','model','module_id']);assert all(len(v)==7 and len({r['predicted_loss_pp'] for r in v})==1 for v in base.values())
for r in m:
 a=g[tuple(r[k] for k in keys)];h=groups(a,['aging_group_id']);assert len(a)==27 and len(h)==10
 close(r['group_equal_MAE_pp'],st.mean(avg(v,'abs_error_pp') for v in h.values()));close(r['group_equal_MSE_pp2'],st.mean(avg(v,'squared_error_pp2') for v in h.values()));close(r['unit_equal_MAE_pp'],avg(a,'abs_error_pp'))
def per_group(rep,scheme,model,arm):return {k:avg(v,'abs_error_pp') for k,v in groups(g[(rep,scheme,model,arm)],['aging_group_id']).items()}
def delta(a,b,r,dkey):
 ds=[a[k]-b[k] for k in sorted(a)]; assert set(a)==set(b) and len(ds)==10
 close(r[dkey],st.mean(ds));om=[st.mean(ds[:i]+ds[i+1:]) for i in range(len(ds))];close(r['omit_min_pp'],min(om));close(r['omit_max_pp'],max(om));assert int(r['improved_groups'])==sum(x<0 for x in ds)
for r in c:
 a,b=r['contrast'].split('-');arg=[r[k] for k in keys[:3]];delta(per_group(*arg,a),per_group(*arg,b),r,'delta_MAE_pp')
for r in rc:
 arg=[r[k] for k in ['scheme','model','arm']];delta(per_group(r['representation'],*arg),per_group('provider_ELH',*arg),r,'raw_minus_provider_MAE_pp');assert (r['provider_images']==r['raw_images'])==(r['matched_image_count']=='True')
for r in pp:
 rep,model,i,j=(r[k] for k in ['representation','model','module_i','module_j']); n1=by[(rep,'LOGO',model,'N',i)];n2=by[(rep,'LOGO',model,'N',j)];y1,y2=float(n1['measured_loss_pp']),float(n2['measured_loss_pp']);a,b=sorted([float(n1['predicted_loss_pp']),float(n2['predicted_loss_pp'])]);loss=[(abs(y1-a)+abs(y2-b))/2,(abs(y1-b)+abs(y2-a))/2];sq=[((y1-a)**2+(y2-b)**2)/2,((y1-b)**2+(y2-a)**2)/2];rule=r['rule'];sg=0 if rule=='Random' else float(by[(rep,'LOGO',model,rule,j)]['predicted_loss_pp'])-float(by[(rep,'LOGO',model,rule,i)]['predicted_loss_pp']);w=1 if sg>0 else 0 if sg<0 else .5
 close(r['mae_regret_pp'],w*loss[0]+(1-w)*loss[1]-min(loss));close(r['mse_regret_pp2'],w*sq[0]+(1-w)*sq[1]-min(sq));close(r['fixed_endpoint_mae_pp'],w*loss[0]+(1-w)*loss[1]);close(r['oracle_mae_pp'],min(loss));close(abs(loss[1]-loss[0]),max(0,min(max(y1,y2),b)-max(min(y1,y2),a)));close(abs(sq[1]-sq[0]),abs(y2-y1)*(b-a));assert int(r['score_tie'])==int(sg==0) and int(r['endpoint_tie'])==int(a==b) and int(r['measured_tie'])==int(y1==y2)
 if sg and y1!=y2 and a!=b:assert int(float(r['strict_correct']))==int((sg>0)==(y2>y1))
 else:assert r['strict_correct']==''
pg=groups(pp,['representation','model','rule'])
for r in pm:
 a=pg[tuple(r[k] for k in ['representation','model','rule'])];h=groups(a,['aging_group_id']);assert len(a)==24 and len(h)==10
 for key in ['mae_regret_pp','mse_regret_pp2','fixed_endpoint_mae_pp','oracle_mae_pp']:close(r[key],st.mean(avg(v,key) for v in h.values()))
 assert int(r['strict_denominator'])==sum(x['strict_correct']!='' for x in a);assert int(r['strict_correct'])==sum(int(float(x['strict_correct'])) for x in a if x['strict_correct']!='')
for k,a in groups(f,['scheme','held_key']).items():assert len(a)==27 and len({r['module_id'] for r in a})==27 and {r['role'] for r in a}=={'train','test'}
qa={'status':'PASS','predictions':len(p),'metric_rows':len(m),'contrasts':len(c),'representation_contrasts':len(rc),'pair_rows':len(pp),'pair_summary_rows':len(pm),'common_N_prediction_keys':len(base),'folds':len(groups(f,['scheme','held_key'])),'scope':'serialized independent scalar reconstruction; not independent model fitting or pixel extraction'}
(R/'INDEPENDENT_QA.json').write_text(json.dumps(qa,indent=2)+'\n');print(qa)
