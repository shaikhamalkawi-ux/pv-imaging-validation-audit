#!/usr/bin/env python3
"""Reconstruct UCF S5 from the pinned metadata projection and verified released PNGs."""
import argparse,hashlib,json,zipfile,io,re
from pathlib import Path
import numpy as np,pandas as pd
from PIL import Image
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import Ridge
sha=lambda b:hashlib.sha256(b).hexdigest()
def filehash(p):
 with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def fnv(b):
 h=14695981039346656037
 for x in b:h=((h^x)*1099511628211)&((1<<64)-1)
 return f'{h:016x}'
ALIASES={'2617127550699':'A','321617132567500337':'B','609K3ZH1A4NA':'C','H5NE30994':'D'}
def feature(im):
 z=np.asarray(im.convert('L').resize((96,96),Image.Resampling.BILINEAR),dtype=float)/255.
 zones=z.reshape(4,24,4,24).mean(axis=(1,3)).ravel();hist=np.histogram(z,bins=np.linspace(0,1,17))[0]/z.size
 return np.r_[z.mean(),z.std(),np.quantile(z,[.1,.25,.5,.75,.9]),(z<.2).mean(),(z>.8).mean(),hist,zones,np.abs(np.diff(z,axis=0)).mean(),np.abs(np.diff(z,axis=1)).mean(),zones.std()]
def read(parts,records,out):
 meta=records/'metadata_projection.csv';assert fnv(meta.read_bytes())=='b998e119127f012e'; d=pd.read_csv(meta); assert len(d)==102
 m=pd.read_csv(records/'SOURCE_MANIFEST_SHA256.csv');m=m[m.type=='file'];assert len(m)==102
 exp={n:h for h,n in (x.split() for x in (records/'PARTS_SHA256SUMS.txt').read_text().splitlines() if x.strip())};zips={};rows=[]
 for n,h in exp.items():
  p=parts/n;assert filehash(p)==h;zips[n]=zipfile.ZipFile(p);assert zips[n].testzip() is None
 for r in m.itertuples():
  p=json.loads(r.parts_mapping)[0];b=zips[p['zip']].read(p['entry']);assert sha(b)==r.sha256 and len(b)==r.size_bytes
  name=Path(r.relative_path).name;alias=ALIASES[Path(r.relative_path).parent.name];pressure=int(re.search(r'_(\d+)pa',name,re.I).group(1))
  with Image.open(io.BytesIO(b)) as im:
   im.load();pix=sha(np.asarray(im).tobytes());f=feature(im)
  rows.append([alias,name,pressure,r.sha256,pix,*f])
 f=pd.DataFrame(rows,columns=['module','filename','pressure','sha256','pixel_sha256']+[f'el_{i:02d}' for i in range(44)]).sort_values(['module','pressure','filename']);f['step']=f.groupby('module').cumcount()+1
 assert f.sha256.nunique()==f.pixel_sha256.nunique()==102
 x=d.merge(f,on=['module','step','pressure'],validate='one_to_one');assert len(x)==102
 q=x.sort_values(['module','step'])[['module','step','pressure','filename']].to_csv(index=False,lineterminator='\n');assert fnv(q.encode())=='038fde966d60909d'
 x['y']=100*x.pmp/x.nominal;x.to_csv(out/'features_and_targets.csv',index=False);return x

def pair(rows,start):
 cols=[f'el_{i:02d}' for i in range(44)];a=[]
 for mod,t in rows.groupby('module'):
  t=t.sort_values(['pressure','step']);t=t.iloc[start:]
  for j in range(0,len(t)-1,2):
   r,s=t.iloc[j],t.iloc[j+1];p=(r.pressure+s.pressure)/10800;gap=(s.pressure-r.pressure)/5400;v=np.array([r.y,s.y]);E=r[cols].to_numpy(float);F=s[cols].to_numpy(float)
   a.append(dict(module=mod,step1=r.step,step2=s.step,pressure=p,nominal=r.nominal,p1=r.pressure,p2=s.pressure,crack1=r.crack,crack2=s.crack,sd1=E[1],sd2=F[1],y1=v[0],y2=v[1],target=[v.mean(),abs(v[0]-v[1])/2],P=[p,p**2,p**3,abs(gap),r.nominal],crack=[(r.crack+s.crack)/2,abs(r.crack-s.crack)],SD=[(E[1]+F[1])/2,abs(E[1]-F[1])],EL44=np.r_[(E+F)/2,abs(E-F)]))
 return pd.DataFrame(a)
def analyze(x,out):
 x=x[~((x.module=='A')&(x.step==1)) & ~((x.module=='C')&(x.step==18))];assert len(x)==100 and not x.duplicated(['module','pressure']).any();records=[];assign=[];folds=[]
 for start in [0,1]:
  d=pair(x,start);assert len(d)==[49,47][start]
  for m in 'ABCD':
   tr=d[d.module!=m];u=d[d.module==m];anc=u.iloc[[0,-1]];te=u.iloc[1:-1];assert len(anc)==2
   folds.append(dict(start=start,heldout=m,train_pairs=len(tr),anchors=';'.join(f'{r.step1}-{r.step2}' for r in anc.itertuples()),test_pairs=len(te),test_keys=';'.join(f'{r.step1}-{r.step2}' for r in te.itertuples())))
   yp=np.stack(tr.target);yt=np.stack(te.target);ya=np.stack(anc.target);W=1/(abs(te.pressure.to_numpy()[:,None]-anc.pressure.to_numpy()[None,:])+.02);W/=W.sum(1)[:,None]
   def design(df,ks):return np.column_stack([np.stack(df[k]) for k in ks])
   def add(alpha,name,pp):
    pp=pp.copy();pp[:,1]=np.maximum(pp[:,1],0)
    true=np.c_[yt[:,0]-yt[:,1],yt[:,0]+yt[:,1]];pred=np.c_[pp[:,0]-pp[:,1],pp[:,0]+pp[:,1]]
    for i,r in enumerate(te.itertuples()):records.append([start,m,alpha,name,r.step1,r.step2,r.y1,r.y2,pred[i,0],pred[i,1],np.mean(abs(true[i]-pred[i])),np.mean((true[i]-pred[i])**2)])
    if alpha==10 and name=='P':
     for i,r in enumerate(te.itertuples()):
      y=np.array([r.y1,r.y2]);L,H=pred[i];gap=abs(y[1]-y[0]);true_order=y[0]>y[1];oracle=np.sort(pred[i])[::-1] if true_order else np.sort(pred[i]);base=np.mean(abs(y-oracle));base2=np.mean((y-oracle)**2)
      for rule,sgn in [('oracle',true_order),('pressure',True),('crack',r.crack1<r.crack2),('negative_SD',r.sd1<r.sd2),('midpoint',None)]:
       q=([H,L] if sgn else [L,H]) if sgn is not None else [np.mean(pred[i])]*2;err=np.mean(abs(y-q));err2=np.mean((y-q)**2)
       if sgn is not None:assert abs((err-base)-(0 if sgn==true_order else max(0,min(max(y),H)-max(min(y),L))))<1e-10
       assign.append([start,m,r.step1,r.step2,rule,gap,sgn==true_order if sgn is not None else np.nan,err,err2,err-base,err2-base2])
   for alpha in [1,10,100]:
    p=te.pressure.to_numpy();q=anc.pressure.to_numpy();w=np.clip((p-q[0])/(q[1]-q[0]),0,1);add(alpha,'linear_ref',ya[0]+w[:,None]*(ya[1]-ya[0]))
    for name,ks in [('P',['P']),('SD',['SD']),('P+SD',['P','SD']),('EL44',['EL44']),('P+EL44',['P','EL44']),('crack',['crack']),('P+crack',['P','crack'])]:
     scaler=StandardScaler().fit(design(tr,ks));A=scaler.transform(design(tr,ks));B=scaler.transform(design(te,ks));C=scaler.transform(design(anc,ks));reg=Ridge(alpha=alpha).fit(A,yp);T=reg.predict(B);H=reg.predict(C)
     coef=np.linalg.solve(A.T@A+alpha*np.eye(A.shape[1]),A.T@(yp-yp.mean(axis=0)));assert np.max(abs(T-(B@coef+yp.mean(axis=0))))<1e-8
     add(alpha,name,T+W@(ya-H))
 p=pd.DataFrame(records,columns=['start','module','alpha','model','step1','step2','actual1','actual2','L','H','MAE','MSE']);p.to_csv(out/'predictions.csv',index=False);p.groupby(['start','alpha','model','module'])[['MAE','MSE']].mean().reset_index().to_csv(out/'module_metrics.csv',index=False);s=p.groupby(['start','alpha','model','module'])[['MAE','MSE']].mean().groupby(['start','alpha','model']).mean().reset_index();s.to_csv(out/'summary.csv',index=False)
 a=pd.DataFrame(assign,columns=['start','module','step1','step2','rule','gap','correct','MAE','MSE','MAE_regret','MSE_regret']);a.to_csv(out/'assignments.csv',index=False);s2=a.groupby(['start','rule','module'])[['MAE','MSE','MAE_regret','MSE_regret']].mean().groupby(['start','rule']).mean().reset_index();s2.to_csv(out/'assignment_summary.csv',index=False);pd.DataFrame(folds).to_csv(out/'folds.csv',index=False)
 print(s.to_string(index=False));print(s2.to_string(index=False));print(a.groupby(['start','rule']).correct.sum())
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--parts',type=Path,required=True);p.add_argument('--records',type=Path,required=True);p.add_argument('--out',type=Path,required=True);a=p.parse_args();a.out.mkdir(parents=True,exist_ok=True);analyze(read(a.parts,a.records,a.out),a.out)
