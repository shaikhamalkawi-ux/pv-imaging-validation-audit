#!/usr/bin/env python3
import argparse, json, sys, hashlib
from pathlib import Path
import pandas as pd,numpy as np
p=argparse.ArgumentParser();p.add_argument('--o5',type=Path,required=True);p.add_argument('--ledger',type=Path,required=True);p.add_argument('--o6-witness',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True)
sys.path.insert(0,str(a.o5/'code'));from run_o5_sandia_family_matched import extract_frozen_model,SHA,sha
I=a.o5/'inputs_private';assert all(sha(I/n)==h for n,h in SHA.items());D=pd.read_csv(I/'EL_source_eligible_rows.csv',dtype={'Mod_ID':str},keep_default_na=False);y=D.target_ratio.to_numpy();lookup={int(x):i for i,x in enumerate(D.source_csv_0_based_row)};f=extract_frozen_model(I/'R53_RUN_ON_ACTUAL_ORIGINAL_EL_PIXELS.py')['ridge_metadata'];U=D.Mod_ID.to_numpy();r=[json.loads(s) for s in a.ledger.read_text().splitlines()];full={x['seed']:x for x in r if x['arm']=='full'};old=pd.read_csv(a.o5/'results_private/O5_FamilyMatched_All_Model_Fits_PRIVATE.csv');old=old[(old.model=='nonID_metadata') & old.exact_family_match_possible & old.regime.isin(['purged','family_count_matched'])].set_index(['seed','regime','repeat']);assert len(old)==1067
rows=[];maxerr=0.;fitcount=0
for x in r:
 k=(x['seed'],x['arm'],x['replicate'])
 if k not in old.index:continue
 tr=np.array([lookup[j] for j in x['train_source_rows']]);te=np.array([lookup[j] for j in x['test_source_rows']]);t0=np.array([lookup[j] for j in full[x['seed']]['train_source_rows']]);seen=np.isin(U[te],list(set(U[t0])&set(U[te])));q=old.loc[k];assert len(tr)==q.n_train and len(te)==q.n_test and seen.sum()==q.n_test_seen_unit
 pred=f(D.iloc[tr],y[tr],D.iloc[te]);err=100*np.abs(y[te]-pred);e=max(abs(err.mean()-q.mae_all_test_pp),abs(err[seen].mean()-q.mae_seen_unit_pp),abs(err[~seen].mean()-q.mae_unseen_unit_pp));assert e<1e-10,(k,e);maxerr=max(maxerr,e);fitcount+=1
 rows.extend((x['seed'],x['arm'],x['replicate'],int(D.source_csv_0_based_row.iloc[j]),str(U[j]),bool(s),float(v)) for j,s,v in zip(te,seen,err))
assert fitcount==1067 and len(rows)==98164
cols=['seed','regime','rep','source_csv_0_based_row','Mod_ID','is_unit_seen_in_original_training','absolute_error_pp'];M=pd.DataFrame(rows,columns=cols);M.to_csv(a.out/'metadata_row_errors_PRIVATE.csv',index=False)
E=pd.read_csv(a.o5/'results_private/O5_FamilyMatched_RowLevel_Errors_PRIVATE.csv',dtype={'Mod_ID':str});assert len(E)==len(M);idcols=cols[:-1];assert E[idcols].sort_values(idcols).reset_index(drop=True).equals(M[idcols].sort_values(idcols).reset_index(drop=True))
ratings=D[['Mod_ID','Nameplate_Pmp_(W)']].drop_duplicates('Mod_ID').rename(columns={'Nameplate_Pmp_(W)':'rated_W'});assert D.groupby('Mod_ID')['Nameplate_Pmp_(W)'].nunique().max()==1
summary=[];seedrows=[];unitsall=[];inf=[];checks={}
for name,d in [('EL_image',E),('nonID_metadata',M)]:
 keys=['seed','Mod_ID','is_unit_seen_in_original_training'];x=d.groupby(['seed','regime','rep','Mod_ID','is_unit_seen_in_original_training'],as_index=False).absolute_error_pp.mean();p=x[x.regime=='purged'][keys+['absolute_error_pp']].rename(columns={'absolute_error_pp':'purged_pp'});c=x[x.regime=='family_count_matched'].groupby(keys,as_index=False).absolute_error_pp.mean().rename(columns={'absolute_error_pp':'family_pp'});u=p.merge(c,on=keys,validate='one_to_one').merge(ratings,on='Mod_ID',validate='many_to_one');u['diff_pp']=u.purged_pp-u.family_pp;u['diff_W']=u.diff_pp*u.rated_W/100
 pivot=d.pivot(index=['seed','source_csv_0_based_row'],columns=['regime','rep'],values='absolute_error_pp');delta=pivot[('purged',0)]-pivot['family_count_matched'].mean(axis=1);mapping=d[d.regime=='purged'].set_index(['seed','source_csv_0_based_row']);alt=delta.to_frame('delta').join(mapping[['Mod_ID']]).groupby(['seed','Mod_ID']).delta.mean();ref=u.set_index(['seed','Mod_ID']).diff_pp;assert alt.index.equals(ref.sort_index().index);de=float((alt-ref).abs().max());assert de<1e-12
 if name=='EL_image':
  o=pd.read_csv(a.o6_witness,dtype={'Mod_ID':str}).set_index(['seed','Mod_ID']).sort_index();v=u.set_index(['seed','Mod_ID']).sort_index();assert len(o)==len(v)==8436 and o.index.equals(v.index);e=float(np.max(np.abs(o[['purged_pp','family_pp','diff_pp','rated_W','diff_W']].to_numpy()-v[['purged_pp','family_pp','diff_pp','rated_W','diff_W']].to_numpy())));assert e<1e-12;checks['old_O6_witness_max_difference']=e
 checks[name+'_independent_aggregation_max_difference']=de
 for seed,z in u.groupby('seed'):
  for scope,g in [('all',z),('seen',z[z.is_unit_seen_in_original_training]),('unseen',z[~z.is_unit_seen_in_original_training])]:
   assert len(g)>0;seedrows.append(dict(model=name,seed=int(seed),scope=scope,n_test_modules=len(g),contrast_pp=float(g.diff_pp.mean()),contrast_W=float(g.diff_W.mean())))
 z=u.pivot(index='seed',columns='Mod_ID',values='diff_pp');n=z.notna().sum(axis=1);summ=z.sum(axis=1);vals=[]
 for id_ in z.columns:
  q=z[id_];new=(summ-q.fillna(0))/(n-q.notna().astype(int));v=float(new.mean());vals.append(v);inf.append(dict(model=name,Mod_ID=id_,contrast_pp_omit=v))
 unitsall.append(u.assign(model=name));checks[name+'_omission_min_max']=[min(vals),max(vals)]
sr=pd.DataFrame(seedrows)
for (name,scope),g in sr.groupby(['model','scope']):summary.append(dict(model=name,scope=scope,n_seeds=len(g),mean_pp=float(g.contrast_pp.mean()),mean_W=float(g.contrast_W.mean()),positive_seeds=int((g.contrast_pp>0).sum()),negative_seeds=int((g.contrast_pp<0).sum()),zero_seeds=int((g.contrast_pp==0).sum())))
s=pd.DataFrame(summary);s.to_csv(a.out/'module_equal_summary.csv',index=False);sr.to_csv(a.out/'module_equal_seed_PRIVATE.csv',index=False);pd.concat(unitsall).to_csv(a.out/'module_equal_witness_PRIVATE.csv',index=False);pd.DataFrame(inf).to_csv(a.out/'module_equal_omission_PRIVATE.csv',index=False)
q=dict(status='PASS',metadata_fits=fitcount,metadata_error_rows=len(M),max_archived_fit_error_pp=maxerr,checks=checks,summary=summary,scope='Retrospective same 97 dependent source splits; no causal or external validation claim.');(a.out/'QA.json').write_text(json.dumps(q,indent=2)+'\n');print(json.dumps(q,indent=2))
