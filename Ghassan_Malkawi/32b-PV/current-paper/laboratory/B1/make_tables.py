"""Populate numerical tables in the manuscript bridge from the exact delivered ledgers."""
from pathlib import Path
import pandas as pd
p=Path(__file__).resolve().parent
m=pd.read_csv(p/'results/metrics.csv');c=pd.read_csv(p/'results/source_specific_contrasts.csv');q=pd.read_csv(p/'results/fixed_endpoint_witnesses.csv')
def one(d,**kw):
 for k,v in kw.items(): d=d[d[k]==v]
 assert len(d)==1,kw
 return d.iloc[0]
def md(headers,rows):return '| '+' | '.join(headers)+' |\n|'+'|'.join(['---']*len(headers))+'|\n'+'\n'.join('| '+' | '.join(map(str,r))+' |' for r in rows)
a=[]
for scheme in ['LOGO','LOAO']:
 for model in ['ExtraTrees','Ridge_10']:
  x=lambda rep,arm:float(one(m,representation=rep,scheme=scheme,model=model,arm=arm).group_equal_MAE_pp)
  a.append([scheme,model,*[f'{v:.6f}' for v in [x('provider_ELH','N'),x('provider_ELH','R'),x('provider_ELH','RC'),x('full_raw_ELH','R'),x('full_raw_ELH','RC'),x('full_raw_dual','RC')]]])
b=[]
for source,rep,scheme,model,base,im in [('INFINITY_I4','full_raw','LOGO','ExtraTrees','N','RC'),('INFINITY_I4','full_raw','LOAO','ExtraTrees','N','RC'),('INFINITY_I4','full_raw','LOAO','Ridge_10','N','RC'),('Mateo_M3','full','LOCL','ExtraTrees','N','E'),('Mateo_M3','full','LOCL','ExtraTrees','U','UE'),('Mateo_M3','full','LOTO','ExtraTrees','U','UE'),('Polenghi_P3','full','LODO','ExtraTrees','N','EL'),('Polenghi_P3','full','LODO','ExtraTrees','N','BW'),('Polenghi_P3','full','LODO','ExtraTrees','N','HDR'),('Polenghi_P3','full','LODO','ExtraTrees','N','ALL'),('Polenghi_P3','full','LODO','Ridge_10','N','ALL'),('Garaj_R255','I/protocol','cell','ridge_10','N','RC'),('Garaj_R255','I/protocol','cell','trees_0','N','RC'),('Garaj_R255','I/protocol','family','ridge_10','N','RC')]:
 r=one(c,source=source,representation=rep,scheme=scheme,model=model,baseline_arm=base,image_arm=im);b.append([source,scheme,model,base+' to '+im,f'{r.baseline_MAE:.6f}',f'{r.image_MAE:.6f}',r.unit])
cc=[[r.source,r.representation,r.model,f'{r.correct_baseline}/{r.strict_denominator}',f'{r.correct_image}/{r.strict_denominator}',f'{r.MAE_regret_baseline:.6f}',f'{r.MAE_regret_image:.6f}',r.unit] for r in q.itertuples()]
f=p/'MANUSCRIPT_BRIDGE.md';s=f.read_text();tables={'<!-- B1_TABLE -->':md(['Split','Model','N','Provider R','Provider RC','Raw ELH R','Raw ELH RC','Raw dual RC'],a),'<!-- SOURCE_TABLE -->':md(['Source','Split','Model','Arm contrast','Baseline MAE','Image MAE','Response unit'],b),'<!-- PAIR_TABLE -->':md(['Source','Representation','Model','Baseline correct','Image correct','Baseline MAE regret','Image MAE regret','Unit'],cc)}
# Keep template separate so clean replay is deterministic and never overwrites authored prose.
template=p/'MANUSCRIPT_BRIDGE_TEMPLATE.md'
if not template.exists():template.write_text(s)
s=template.read_text()
for k,v in tables.items():assert s.count(k)==1;s=s.replace(k,v)
f.write_text(s)
print('generated',len(a),len(b),len(cc),'table rows')
