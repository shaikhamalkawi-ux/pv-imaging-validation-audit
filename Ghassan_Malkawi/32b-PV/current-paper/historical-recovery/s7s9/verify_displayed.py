#!/usr/bin/env python3
"""Compare to exact archived LaTeX table entries. Keep unidentified S7 roster HOLD."""
import argparse,re,json
from pathlib import Path
import pandas as pd

def table(text,caption):
 x=text.split(caption,1)[1].split('\\midrule',1)[1].split('\\bottomrule',1)[0]
 return [[v.strip() for v in line.strip().removesuffix('\\\\').split('&')] for line in x.splitlines() if '&' in line]
def main(root,out):
 tex=(root/'reference/R244_supplement.tex').read_text();main=(root/'reference/R244_main.tex').read_text();s=pd.read_csv(out/'S9_summary.csv');g=pd.read_csv(out/'S9_module_metrics.csv');r=pd.read_csv(out/'S7_counts.csv');ints=pd.read_csv(out/'S7_intervals_all_candidates.csv');a7=pd.read_csv(out/'S7_assignment_ceilings.csv');a9=pd.read_csv(out/'S9_assignment_ceilings.csv');rows=[]
 def chk(section,key,expected,actual):
  exp=str(expected).strip();val=float(actual);n=len(exp.split('.')[-1]) if '.' in exp else 0;ok=format(val,f'.{n}f')==exp or (val==0 and float(exp)==0);rows.append(dict(section=section,key=key,displayed=exp,reconstructed=val,pass_display=ok))
 for source in ['ELPVPower','UCF primary','UCF shifted']:
  for row in table(tex,source+': complete calibrated magnitude and reference-only comparisons'):
   fam,w,P,E,B,better,om=row;z=s[(s.source==source)&(s.family==fam)&(s.weights==w)].iloc[0];k=f'{source}/{fam}/{w}'
   if fam=='Reference only':chk('S9',k+'/ref',P,z.reference);continue
   for name,x,y in [('P',P,z.P),('EL',E,z.EL),('P+EL',B,z.P_EL),('better',better.split('/')[0],z.better),('G',better.split('/')[1],z.G)]:chk('S9',k+'/'+name,x,y)
   l,h=om.strip('[]').split(',');chk('S9',k+'/omit_min',l,z.omit_min);chk('S9',k+'/omit_max',h,z.omit_max)
 for row in table(main,'Fixed four-reference unordered endpoint MAE'):
  src,fam,P,E,B=row;z=s[(s.source==src)&(s.family=={'Random forest':'Forest'}.get(fam,fam))&(s.weights=='IDW')].iloc[0]
  for n,x,y in [('P',P,z.P),('EL',E,z.EL),('P+EL',B,z.P_EL)]:chk('main Table 5',src+'/'+fam+'/'+n,x,y)
 for row in table(tex,'Primary UCF module-level unordered MAE'):
  unit,R,P,E,B=row;z=g[(g.source=='UCF primary')&(g.module==unit)];ref=z[(z.family=='Reference only')&(z.weights=='Linear')].MAE.iloc[0];d=z[(z.family=='Ridge')&(z.weights=='IDW')].set_index('model').MAE
  for n,x,y in [('reference',R,ref),('P',P,d.P),('EL',E,d.EL),('P+EL',B,d['P+EL'])]:chk('S9 module table',unit+'/'+n,x,y)
 for row in table(tex,'Pairwise comparisons with strict ordering invariant'):
  sl,N,C,S=row;src,loss=sl.rsplit(' ',1)
  if src=='ELPVPower':continue
  z=r[(r.source==src)&(r.loss==loss)&(r.excluded_variant=='none')].iloc[0]
  for n,x,y in [('comparisons',N,z.comparisons),('common',C,z.common),('separate',S,z.separate)]:chk('S7',sl+'/'+n,x,y)
 z=ints[(ints.source=='ELPVPower')&(ints.loss=='MAE')&(ints.model_a=='P+EL_calibrated')&(ints.model_b=='P_calibrated')].iloc[0]
 chk('S7','P minus P+EL ordered','-0.2188',-z.delta);chk('S7','P minus P+EL common lower','-0.4458',-z.common_max);chk('S7','P minus P+EL common upper','0.2492',-z.common_min)
 z=a7[(a7.source=='UCF primary')&(a7.model=='reference_Linear')&(a7.alpha==10)].iloc[0];chk('S7','UCF primary reference crack regret','0.001131',z.crack_order_MAE_regret);chk('S7','UCF primary reference pressure regret','0.000527',z.pressure_order_MAE_regret)
 z=a7[a7.source.str.startswith('UCF')];chk('S7','UCF largest average reversal penalty','0.029158',z.weighted_D_MAE.max());chk('S7','UCF maximum pressure order gain','0.002991',z.pressure_order_MAE_regret.max())
 z=a9[a9.source.str.startswith('UCF')];
 for k,v in [('pressure_order_MAE_regret','0.001398'),('crack_order_MAE_regret','0.012195'),('pressure_order_MSE_regret','0.024541'),('crack_order_MSE_regret','0.192843')]:chk('S9','UCF max '+k,v,z[k].max())
 x=pd.DataFrame(rows);x.to_csv(out/'displayed_value_crosswalk.csv',index=False);bad=x[~x.pass_display];counts=x.groupby('section').pass_display.agg(['count','sum']).to_dict('index');d={'checks':len(x),'pass':int(x.pass_display.sum()),'fail':len(bad),'by_section':counts,'historical_S7_ELPVPower_seven_model_identity':'HOLD; not a unique match; omit either reference-only candidate yields same archived counts; all eight omissions retained.'};(out/'displayed_QA.json').write_text(json.dumps(d,indent=2)+'\n');print(json.dumps(d,indent=2));print(bad.to_string(index=False));assert len(bad)==0
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--out',type=Path,required=True);a=p.parse_args();main(a.root,a.out)
