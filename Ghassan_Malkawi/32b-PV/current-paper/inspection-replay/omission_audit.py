from pathlib import Path
import numpy as np,pandas as pd
P=Path(__file__).resolve().parent;O=P/'results'
b=pd.read_csv(O/'batch_results.csv',dtype={'outer':str},low_memory=False);f=pd.read_csv(O/'fixed_results.csv',dtype={'outer':str},low_memory=False)
cols=['cohort','protocol','target','record_rule','fraction','radius','outer','slots'];m=f.query("mode=='metadata' and selection=='minimax'")[cols+['regret']].rename(columns={'regret':'baseline_regret'});d=b.merge(m,on=cols,validate='many_to_one');d['delta']=d.regret-d.baseline_regret;d['weighted_delta']=d.delta*d.slots;rows=[]
for key,g in d.groupby(cols[:-2]+['order','width_gate','tau'],sort=True):
 w=g.slots.to_numpy();x=g.delta.to_numpy();v=w@x;W=w.sum();omit=(v-w*x)/(W-w);rows.append(dict(zip(cols[:-2]+['order','width_gate','tau'],key),batches=len(g),difference_W_slot=v/W,min_omit_W_slot=omit.min(),max_omit_W_slot=omit.max(),improved=int((x<-1e-8).sum()),worse=int((x>1e-8).sum()),tied=int((abs(x)<=1e-8).sum())))
pd.DataFrame(rows).to_csv(O/'omission_sensitivity.csv',index=False,float_format='%.16g');print('omission rows',len(rows))
