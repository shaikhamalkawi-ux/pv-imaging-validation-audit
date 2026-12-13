#!/usr/bin/env python3
"""Crosswalk reconstructed numeric results to specific displayed R244 results.
No comparison to missing exact historical R192–R216 output bytes is claimed.
"""
import argparse,csv,json,math,hashlib
from pathlib import Path
import pandas as pd

def main(root,results):
 main=(root/'reference/R244_main.tex').read_text();supp=(root/'reference/R244_supplement.tex').read_text()
 assert hashlib.sha256((root/'reference/R244_main.tex').read_bytes()).hexdigest()=='6d37a94ea559f40211994c144a7274859cf391666749ff05ff369e9ce1c55a4c'
 assert hashlib.sha256((root/'reference/R244_supplement.tex').read_bytes()).hexdigest()=='1aee5507076802b014004aa8e8b3d6ddf9a0fa89df547767dbbbf42ae2d4c4e2'
 qa=json.loads((results/'QA.json').read_text());bqa=json.loads((results/'budget_QA.json').read_text());a=pd.read_csv(results/'assignment_pairs.csv');th=pd.read_csv(results/'threshold_pairs.csv');en=pd.read_csv(results/'endpoint_metrics.csv')
 phase=pd.read_csv(results/'phase_summary.csv').set_index(['model','target','anchor']).mae;sw=pd.read_csv(results/'swap_summary.csv',dtype={'target_budget':str}).set_index(['model','anchor_budget','target_budget']).worst_mae;ep=pd.read_csv(results/'endpoint_summary.csv').set_index(['model','alpha']);ts=pd.read_csv(results/'threshold_summary.csv').set_index(['alpha','kind']).mean_mae;acc=pd.read_csv(results/'access_summary.csv').set_index(['method','extra']);rows=[]
 def check(section,metric,actual,expected,source=None):
  val=str(expected);digits=len(val.split('.')[1]) if '.' in val else 0
  if source is not None: assert val in source or val.replace(',','') in source.replace(',',''),(section,metric,val)
  f=float(actual);match=math.isfinite(f) and f'{f:.{digits}f}'==val.replace(',','')
  rows.append(dict(section=section,metric=metric,displayed_expected=val,recomputed=format(f,'.17g'),displayed_recomputed=f'{f:.{digits}f}',match=match))
 for (t,h),v in {('source','source'):('1.222120','1.324260'),('image','source'):('1.224451','1.323583'),('source','image'):('1.212022','1.311938'),('image','image'):('1.213409','1.308923')}.items():
  for model,e in zip(['poly','EL'],v):check('S2 factorial',f'{model}/{t}/{h}',phase[model,t,h],e,supp)
 for (b,k),v in {(0,'0'):('1.2221','1.3243'),(0,'1'):('3.4082','1.9641'),(0,'2'):('4.5479','2.2909'),(0,'all'):('5.4527','2.5428'),(1,'0'):('7.3690','2.4793'),(1,'1'):('7.5119','2.5689'),(2,'all'):('7.6457','2.6100')}.items():
  for model,e in zip(['poly','EL'],v):check('S2 swap budgets',f'{model}/{b}/{k}',sw[model,b,k],e,supp)
 for model,vals in [('pressure',['1.0493','1.0628','1.1614']),('EL',['1.5051','1.3233','1.1280']),('pressure+EL',['1.4524','1.2815','1.1052'])]:
  for alpha,e in zip([1,10,100],vals):check('Main Table 3',f'{model}/{alpha}',ep.loc[(model,alpha),'mae'],e,main)
 for model,e in [('reference_linear','1.9189'),('reference_IDW','2.0031')]:check('Main Table 3',model,ep.loc[(model,10),'mae'],e,main)
 check('Main Table 3','pressure lower endpoint MAE',ep.loc[('pressure',10),'low_mae'],'1.6075',main);check('Main Table 3','pressure upper endpoint MAE',ep.loc[('pressure',10),'high_mae'],'0.5180',main)
 em=en[en.alpha==10].groupby(['unit','model']).mae.mean().unstack();check('Main Table 3','modules favoring pressure',sum(em.pressure<em['pressure+EL']),'7')
 for k,e in [('oracle_mae','1.062758'),('source_mae','1.072905'),('el_mae','1.072905'),('mid_mae','2.724445')]:check('S3 fixed endpoints',k,qa['assignment_roster_mean'][k],e,supp)
 for k,e in [('oracle_mse','1.6243'),('source_mse','1.6316'),('el_mse','1.6316')]:check('Main/S6 RMSE',k,math.sqrt(qa['assignment_roster_mean'][k]),e,main)
 for k,e in [('all_pairs','232'),('test_pair_appearances','527'),('distinct_test_pairs','210'),('el_correct','476'),('el_wrong_positive_overlap','21'),('positive_overlap','389'),('el_wrong_positive_squared','38'),('zero_radius','64'),('zero_radius_distinct','31'),('zero_radius_rosters','2'),('test_proxy_swaps','22'),('low_reference_proxy_swaps','28'),('swap_cells','2400'),('enumerated_candidates','112032')]:check('S2–S4 counts',k,qa[k],e)
 check('S3 counts','wrong zero radius',sum(~a.el_correct&(a.rhat==0)),'13');check('S3 counts','wrong zero overlap',sum(~a.el_correct&(a.overlap<=1e-12)),'30');check('S3 counts','wrong ordering total',sum(~a.el_correct),'51');check('S3','maximum wrong-assignment penalty',a.loc[~a.el_correct,'overlap'].max(),'0.443478',supp)
 for alpha,cv,lv in [(1,'1.3453','1.0768'),(10,'1.3312','1.0811'),(100,'1.3606','1.0775')]:
  check('S4 threshold',f'cold/{alpha}',ts[alpha,'cold'],cv,supp);check('S4 threshold',f'low/{alpha}',ts[alpha,'low'],lv,supp)
 for k,e in [('high','1.1003'),('both','1.0797'),('raw_low','2.5714'),('raw_high','1.4639'),('raw_both','1.1802')]:check('S4 threshold',k,ts[10,k],e,supp)
 for k,e in [('cold','240'),('low','456'),('both','459')]:check('S4 bracket counts',k,th[(th.alpha==10)&(th.kind==k)].bracketed.sum(),e,supp)
 for k,e in [('inner_residuals','4743'),('covered','515'),('safe_views','333'),('safe_view_order_discrepancies','0'),('noncoverage_modules','1'),('unpruned_query_all_accesses','1087.5')]:check('S4 envelope',k,bqa[k],e)
 for k,v in [('uniform',['1.0791','1.0770']),('radius',['1.0811','1.0788']),('envelope_radius',['1.0784','1.0751']),('threshold_margin',['1.0749','1.0734']),('envelope_radius_hedge',['1.0827','1.0702'])]:
  for j,e in enumerate(v,1):check('S4 budget table',f'{k}/{j}',acc.loc[(k,j),'mae'],e,supp)
 for k,j,n,e in [('low_reference',0,'659','1.0811'),('threshold_margin',1,'757','1.0749'),('threshold_margin',2,'853','1.0734'),('full_pair',0,'926','1.0729'),('query_all_ambiguous',0,'956','1.0729')]:
  check('Main Table 4 access',f'{k}/{j}',acc.loc[(k,j),'accesses'],n,main);check('Main Table 4 MAE',f'{k}/{j}',acc.loc[(k,j),'mae'],e,main)
 check('Main Table 4','retrospective reduction percent',100*(1-acc.loc[('low_reference',0),'accesses']/acc.loc[('full_pair',0),'accesses']),'28.83',main)
 out=pd.DataFrame(rows);out.to_csv(results/'displayed_value_crosswalk.csv',index=False);bad=out[~out.match];status={'displayed_checks':len(out),'matches':int(out.match.sum()),'nonmatches':len(bad),'scope':'Selected displayed metrics in R244 main and S2-S4/S6; repeated displays counted separately where section-specific; not bitwise parity to absent original later-stage results.'};(results/'displayed_value_QA.json').write_text(json.dumps(status,indent=2)+'\n');print(status);print(bad.to_string(index=False));assert len(bad)==0
 assert qa['max_swap_enumeration_difference']<1e-12 and qa['max_normal_equation_diff']<1e-8 and qa['max_overlap_identity_difference']<1e-12 and qa['max_squared_identity_difference']<1e-10 and qa['max_anchor_mean_invariance_difference']<1e-12
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('--root',type=Path,required=True);ap.add_argument('--results',type=Path,required=True);a=ap.parse_args();main(a.root,a.results)
