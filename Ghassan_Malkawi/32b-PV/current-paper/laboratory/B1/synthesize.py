"""Generate a nonpooled source-specific evidence matrix from frozen published-output tables."""
from pathlib import Path
import pandas as pd
R=Path(__file__).resolve().parent; E=R/'evidence'; O=R/'results'
rows=[]
def get_one(d,**k):
    for col,v in k.items():d=d[d[col]==v]
    assert len(d)==1,k
    return d.iloc[0]
def record(source,representation,scheme,model,base,img,unit,scope,sourcefile,metric,basearm,imgarm,**extra):
    a,b=float(base[metric]),float(img[metric]);rows.append(dict(source=source,representation=representation,scheme=scheme,model=model,baseline_arm=basearm,image_arm=imgarm,baseline_MAE=a,image_MAE=b,delta_image_minus_baseline=b-a,relative_delta_percent=100*(b-a)/a if a else None,unit=unit,scope=scope,sourcefile=sourcefile,**extra))
# Full set of original INFINITY primary/sensitivity representation comparisons from I4.
d=pd.read_csv(E/'I4_metrics.csv')
for (scheme,model),g in d[d.model!='Sanity'].groupby(['scheme','model']):
    for arm,ba in [('R','N'),('RC','N'),('RC','R'),('RC_ELH','N'),('RC_ELL','N'),('RC_ELH','R_ELH'),('RC_ELL','R_ELL')]:
        if arm not in set(g.arm) or ba not in set(g.arm):continue
        record('INFINITY_I4','full_raw',scheme,model,get_one(g,arm=ba),get_one(g,arm=arm),'pp of signed reference-relative measured Pmpp loss','31 six-cell mini-modules; 12 aging groups; 8 actions','I4_metrics.csv','group_equal_MAE_pp',ba,arm,units=31,groups=12)
# B1: common support, new model runs. Retain all representations and models.
d=pd.read_csv(O/'metrics.csv')
for (rep,scheme,model),g in d[d.model!='Sanity'].groupby(['representation','scheme','model']):
    for arm,ba in [('R','N'),('RC','N'),('RC','R')]:record('INFINITY_B1',rep,scheme,model,get_one(g,arm=ba),get_one(g,arm=arm),'pp of signed reference-relative measured Pmpp loss','27 provider-valid mini-modules; 10 aging groups; 8 actions; retrospective matched-support','results/metrics.csv','group_equal_MAE_pp',ba,arm,units=27,groups=10)
# M3 raw: keep all available modalities and information states, no choice by result.
d=pd.read_csv(E/'Mateo_metrics.csv')
for (rep,scheme,model),g in d[d.model!='Median'].groupby(['transform','scheme','model']):
    for arm,ba in [('E','N'),('UE','U')]:record('Mateo_M3',rep,scheme,model,get_one(g,arm=ba),get_one(g,arm=arm),'source laboratory power units','855 linked keys; 24 recorded cell labels; physical-device ancestry unverified; LOTO has 2 technologies','Mateo_metrics.csv','group_equal_MAE',ba,arm,units=855,groups=24)
d=pd.read_csv(E/'Polenghi_metrics.csv')
for (rep,scheme,model),g in d[d.model!='Persistence'].groupby(['transform','scheme','model']):
    for arm in ['EL','BW','HDR','ALL']:record('Polenghi_P3',rep,scheme,model,get_one(g,arm='N'),get_one(g,arm=arm),'pp of signed reference-relative lamp-output loss','76 D endpoints on two devices; leave-one-device-out; N includes EL excitation and D ordinal','Polenghi_metrics.csv','group_equal_MAE','N',arm,units=76,groups=2)
# Earlier Garaj (R255), power-only missing-component task, exact published-output summaries.
d=pd.read_csv(E/'R255_summary.csv');d=d[(d.representation=='I')&(d['mask']=='P')]
for (context,scheme,model,alpha),g in d.groupby(['context','scheme','model','alpha']):
    for arm in ['R','RC']:record('Garaj_R255','I/'+context,scheme,model+'_'+str(alpha),get_one(g,arm='N'),get_one(g,arm=arm),'100 log-ratio units (missing electrical component)',('14-cell no-shared-reference subset; equal-cell aggregation' if scheme=='clean' else '20 cell IDs; equal-cell aggregation; 16 image-identity components on full roster; repeated image reuse'),'R255_summary.csv','macro_missing_mae','N',arm,units=int(get_one(g,arm=arm).n),groups=14 if scheme=='clean' else 20)
x=pd.DataFrame(rows);assert x.notna().all().all();x.to_csv(O/'source_specific_contrasts.csv',index=False,float_format='%.15g',lineterminator='\n')
# Separate metric of fixed-endpoint assignment from magnitude; do not treat rows as independent.
a=[]
for source,file,rep,model,con,arm,basearm,unit in [
 ('INFINITY_I4','I4_pair_metrics.csv',None,'ExtraTrees',None,'RC','N','pp'),
 ('INFINITY_B1','../results/pair_metrics.csv','provider_ELH','Ridge_10',None,'RC','N','pp'),
 ('INFINITY_B1','../results/pair_metrics.csv','full_raw_ELH','Ridge_10',None,'RC','N','pp'),
 ('Mateo_M3','Mateo_pair_metrics.csv','full','ExtraTrees','E-N','E','N','source laboratory power units'),
 ('Polenghi_P3','Polenghi_pair_metrics.csv','full','ExtraTrees','EL-N','EL','N','pp')]:
    d=pd.read_csv(E/file);k={'model':model}
    if rep:k['representation' if source=='INFINITY_B1' else 'transform']=rep
    if con:k['contrast']=con
    b=get_one(d,**k,rule=basearm);c=get_one(d,**k,rule=arm);den='strict_denominator' if 'strict_denominator' in d.columns else 'strict_common';mae='mae_regret_pp' if 'mae_regret_pp' in d.columns else 'group_equal_MAE_regret';mse='mse_regret_pp2' if 'mse_regret_pp2' in d.columns else 'group_equal_MSE_regret';assert b[den]==c[den]
    a.append(dict(source=source,representation=rep or 'full_raw',model=model,baseline_rule=basearm,image_rule=arm,strict_denominator=int(b[den]),correct_baseline=int(b.strict_correct),correct_image=int(c.strict_correct),MAE_regret_baseline=b[mae],MAE_regret_image=c[mae],MSE_regret_baseline=b[mse],MSE_regret_image=c[mse],unit=unit,pair_aggregation='dependent within-group pairs; equal group aggregation',sourcefile=file))
pd.DataFrame(a).to_csv(O/'fixed_endpoint_witnesses.csv',index=False,float_format='%.15g',lineterminator='\n')
print('source-specific contrasts',len(x),'fixed endpoint witnesses',len(a))
