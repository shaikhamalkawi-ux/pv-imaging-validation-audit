#!/usr/bin/env python3
"""Independent semantic and archived-summary alignment checks for regenerated fit rosters."""
import argparse, json, hashlib, collections
from pathlib import Path
import pandas as pd
p=argparse.ArgumentParser();p.add_argument('root',type=Path);a=p.parse_args();root=a.root
D=pd.read_csv(root/'source/EL_source_eligible_rows.csv',dtype={'Mod_ID':str},keep_default_na=False).set_index('source_csv_0_based_row');universe=set(D.index);assert len(D)==461 and D.Mod_ID.nunique()==337
D['High_EL_Date']=pd.read_csv(root/'source/AnonDB.csv',keep_default_na=False).iloc[D.index.to_numpy(int)].High_EL_Date.to_numpy()
key={int(i):(str(z.Make),str(z.Model),int(z.Exposure_Step),str(z.IV_Date),str(z.High_EL_Date)) for i,z in D.iterrows()};unit=D.Mod_ID.to_dict();counts={'R53':200,'R173':1200,'O5':2170,'R181':380,'R182':416};allr={};stats={}
for ex,n in counts.items():
 rows=[json.loads(x) for x in (root/'rosters'/f'{ex}.jsonl').read_text().splitlines()];assert len(rows)==n;d={}
 for v in rows:
  h=v['roster_sha256'];assert h==hashlib.sha256(json.dumps({k:x for k,x in v.items() if k!='roster_sha256'},sort_keys=True,separators=(',',':')).encode()).hexdigest();assert v['experiment']==ex;k=(v['seed'],v['arm'],v['replicate']);assert k not in d;d[k]=v
  tr,te,de=[set(v[n]) for n in ['train_source_rows','test_source_rows','deleted_source_rows']];assert len(tr)==v['n_train']==len(v['train_source_rows']) and len(te)==v['n_test']==len(v['test_source_rows']) and len(de)==v['n_deleted']==len(v['deleted_source_rows']);assert tr|te|de==universe and not (tr&te or tr&de or te&de)
 allr[ex]=d;stats[ex]={'rosters':len(d),'membership_sha_checks':len(d)}
# Archived R53 row test membership, and all O5/R173/stage/dual test sets anchored to same row holdout.
rs=pd.read_csv(root/'historical_tables/R53/predictions.csv');k53=allr['R53'];assert len(rs)==18401
for (s,kind),g in rs.groupby(['seed','split']):
 v=k53[(int(s),kind,-1)];assert set(g.source_csv_0_based_row)==set(v['test_source_rows']) and len(g)==v['n_test'];assert v['n_deleted']==0
 if kind=='module_grouped':assert {unit[i] for i in v['train_source_rows']}.isdisjoint({unit[i] for i in v['test_source_rows']})
for ex in ['R173','O5','R181','R182']:
 for (s,arm,j),v in allr[ex].items():
  original=k53[(s,'random_row',-1)];assert v['test_source_rows']==original['test_source_rows'];full=set(original['train_source_rows']);te=set(v['test_source_rows']);purge={i for i in full if unit[i] in {unit[k] for k in te}};tr=set(v['train_source_rows']);de=set(v['deleted_source_rows']);assert tr|de==full
  if arm in ['full','FULL']:assert tr==full and not de
  elif arm in ['purged','PURGED']:assert de==purge and {unit[k] for k in tr}.isdisjoint({unit[k] for k in te})
  else:
   assert len(de)==len(purge) and de.isdisjoint(purge);assert tr&purge==purge
   depth=2 if arm=='family_count_matched' else 3 if ex=='R181' else 5 if ex=='R182' else 0
   if depth:assert collections.Counter(key[i][:depth] for i in de)==collections.Counter(key[i][:depth] for i in purge),(ex,s,arm,j)
# Join each model-fit table to recorded rosters. Exactly two model fits per membership.
spec={'R173':('R173_1200_Regime_Model_SeedMetrics.csv','regime','replicate'),'O5':('O5_FamilyMatched_All_Model_Fits_PRIVATE.csv','regime','repeat'),'R181':('stage_exact_control_fits_38seeds_PRIVATE.csv',None,'repeat'),'R182':('date_and_similarity_controls_PRIVATE.csv','arm',None)}
for ex,(fn,armcol,repcol) in spec.items():
 d=pd.read_csv(root/'historical_tables'/ex/fn);seen=collections.Counter()
 for v in d.to_dict('records'):
  k=(int(v['seed']),v[armcol] if armcol else 'exact_family_stage',int(v[repcol]) if repcol else -1);r=allr[ex][k];assert v['n_train']==r['n_train']
  if 'n_test' in v:assert v['n_test']==r['n_test']
  if 'n_removed' in v:assert v['n_removed']==r['n_deleted']
  seen[k]+=1
 assert set(seen)==set(allr[ex]) and set(seen.values())=={2};stats[ex]['fit_table_rows']=len(d)
# Both early experiments retain identical full/purged sets even with different count-only PRNGs.
for s in range(20261108,20261208):
 for A,B in [('FULL','full'),('PURGED','purged')]:
  a0=allr['R173'][(s,A,-1)];b0=allr['O5'][(s,B,0)];assert all(a0[k]==b0[k] for k in ['train_source_rows','test_source_rows','deleted_source_rows'])
q={'status':'PASS','n_roster_records':sum(counts.values()),'n_primary_model_fits':sum(counts.values())*2,'seeds':100,'source_records':461,'module_ids':337,'checks':stats,'same_test_memberships':True,'purge_exact_module_exclusion':True,'control_equal_removed_counts':True,'stratum_frequency_checks':True,'o5_membership_method':'Recomputed from unmodified selection AST; full model replay was separately executed and byte matched; fit-trace attempt timed out. Other rosters traced during original-script replays.'}
print(json.dumps(q,indent=2));(root/'QA_ROSTERS.json').write_text(json.dumps(q,indent=2)+'\n')
