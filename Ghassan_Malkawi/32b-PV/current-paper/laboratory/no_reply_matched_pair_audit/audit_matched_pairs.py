"""Retrospective matched-pair diagnostic; no fitting or source exclusion."""
import argparse, csv, hashlib, io, json, zipfile
from pathlib import Path
from collections import defaultdict
from math import isclose

def mean(x): return sum(x)/len(x)
def close(x,y): return isclose(x,y,rel_tol=1e-10,abs_tol=1e-10)
def write(path,rows):
    with open(path,'w',newline='') as f:
        dw=csv.DictWriter(f,fieldnames=list(rows[0]));dw.writeheader();dw.writerows(rows)
def table(z,n):
    return list(csv.DictReader(io.StringIO(z.read(n).decode())))
def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('archive',type=Path,help='Original completed INFINITY I4 Colab ZIP')
    ap.add_argument('out',type=Path)
    a=ap.parse_args()
    assert hashlib.sha256(a.archive.read_bytes()).hexdigest()=='479dc7c866e3bb8452be990ff419b8cabf61efefa0f22d7779a8c3f0ff10afbb'
    a.out.mkdir(parents=True,exist_ok=False)
    z=zipfile.ZipFile(a.archive)
    assert z.testzip() is None
    pairs=[]; groups=[]; summaries=[]; check=0; roster0=None
    for rep in ['full_raw','center80_raw','full_normalized']:
        base='results/'+rep+'/'
        pred=table(z,base+'predictions.csv')
        pp=table(z,base+'pair_predictions.csv')
        for model in ['ExtraTrees','Ridge_10']:
            lookup={}
            for row in pred:
                if row['scheme']=='LOGO' and row['model']==model and row['arm'] in ('N','RC'):
                    key=(int(row['module_id']),row['arm'])
                    assert key not in lookup
                    lookup[key]=(float(row['measured_loss_pp']),float(row['predicted_loss_pp']),int(row['aging_group_id']))
            assert len(lookup)==62
            rules={}
            for row in pp:
                if row['model']==model and row['rule'] in ('N','RC'):
                    key=(int(row['module_i']),int(row['module_j']),row['rule'])
                    assert key not in rules
                    rules[key]=row
            roster=sorted((i,j) for i,j,rule in rules if rule=='N')
            assert len(roster)==27 and len(set(roster))==27 and len(rules)==54
            if roster0 is None: roster0=roster
            assert roster==roster0
            gp=defaultdict(list); strict_common=correctN=correctRC=0
            for i,j in roster:
                ni,nj=lookup[(i,'N')],lookup[(j,'N')]
                ri,rj=lookup[(i,'RC')],lookup[(j,'RC')]
                assert ni[0]==ri[0] and nj[0]==rj[0] and ni[2]==nj[2]==ri[2]==rj[2]
                group=ni[2]
                y=[ni[0],nj[0]]; N=[ni[1],nj[1]]; RC=[ri[1],rj[1]]
                ys=sorted(y); ns=sorted(N); rs=sorted(RC)
                def loss(a,b,p):return mean([abs(x-v)**p for x,v in zip(a,b)])
                cn=loss(ys,ns,1); cr=loss(ys,rs,1)
                c2n=loss(ys,ns,2); c2r=loss(ys,rs,2)
                D=max(0,min(ys[1],ns[1])-max(ys[0],ns[0]))
                D2=(ys[1]-ys[0])*(ns[1]-ns[0])
                assert close(loss(ys,ns[::-1],1)-cn,D)
                assert close(loss(ys,ns[::-1],2)-c2n,D2)
                rr=[]
                for rule,s in [('N',N),('RC',RC)]:
                    sign=(s[1]>s[0])-(s[1]<s[0])
                    ts=(y[1]>y[0])-(y[1]<y[0])
                    if abs(s[1]-s[0])<=1e-12: sign=0
                    if abs(y[1]-y[0])<=1e-12: ts=0
                    w=0.5 if sign==0 and ts!=0 else int(sign*ts<0)
                    # Direct expected loss of endpoint permutations, not midpoint predictions.
                    reg=mean([loss(ys,ns,1),loss(ys,ns[::-1],1)])-cn if w==.5 else loss(ys,ns[::-1] if w else ns,1)-cn
                    reg2=mean([loss(ys,ns,2),loss(ys,ns[::-1],2)])-c2n if w==.5 else loss(ys,ns[::-1] if w else ns,2)-c2n
                    old=rules[(i,j,rule)]
                    assert close(reg,D*w) and close(reg2,D2*w)
                    assert close(reg,float(old['mae_regret_pp'])) and close(reg2,float(old['mse_regret_pp2']))
                    assert close(cn,float(old['oracle_mae_pp']))
                    check+=1;rr.append((D*w,D2*w))
                eligible=abs(y[1]-y[0])>1e-12 and abs(N[1]-N[0])>1e-12 and abs(RC[1]-RC[0])>1e-12
                strict_common+=int(eligible)
                correctN+=int(eligible and (y[1]-y[0])*(N[1]-N[0])>0)
                correctRC+=int(eligible and (y[1]-y[0])*(RC[1]-RC[0])>0)
                row=dict(representation=rep,model=model,group=group,module_i=i,module_j=j,
                    y_i=y[0],y_j=y[1],N_i=N[0],N_j=N[1],RC_i=RC[0],RC_j=RC[1],
                    ordered_MAE_N=cn,ordered_MAE_RC=cr,ordered_MSE_N=c2n,ordered_MSE_RC=c2r,
                    fixed_N_MAE_regret_N=rr[0][0],fixed_N_MAE_regret_RC=rr[1][0],
                    fixed_N_MSE_regret_N=rr[0][1],fixed_N_MSE_regret_RC=rr[1][1],
                    own_assigned_MAE_N=loss(y,N,1),own_assigned_MAE_RC=loss(y,RC,1))
                pairs.append(row);gp[group].append(row)
            assert len(gp)==11
            fields=list(row)[11:]
            gr=[]
            for group,rs in sorted(gp.items()):
                gr.append(dict(representation=rep,model=model,group=group,pairs=len(rs),**{k:mean([r[k] for r in rs]) for k in fields}))
            groups+=gr
            out=dict(representation=rep,model=model,pairs=27,groups=11,strict_common=strict_common,correct_N=correctN,correct_RC=correctRC,**{k:mean([r[k] for r in gr]) for k in fields})
            for label,x,y in [('magnitude','ordered_MAE_N','ordered_MAE_RC'),('regret','fixed_N_MAE_regret_N','fixed_N_MAE_regret_RC')]:
                diffs=[r[y]-r[x] for r in gr]
                omit=[mean(diffs[:i]+diffs[i+1:]) for i in range(len(gr))]
                out['delta_'+label]=mean(diffs);out[label+'_omit_min']=min(omit);out[label+'_omit_max']=max(omit)
            summaries.append(out)
    assert len(pairs)==162 and len(groups)==66 and len(summaries)==6 and check==324
    write(a.out/'pair_diagnostics.csv',pairs);write(a.out/'group_diagnostics.csv',groups);write(a.out/'summary.csv',summaries)
    (a.out/'QA.json').write_text(json.dumps(dict(status='PASS',source_sha256=hashlib.sha256(a.archive.read_bytes()).hexdigest(),pair_configuration_rows=len(pairs),group_configuration_rows=len(groups),configurations=len(summaries),direct_regret_and_archived_ledger_checks=check,independent_pairs=False,new_fits=0,polenghi_input_used=False),indent=2)+'\n')
if __name__=='__main__': main()
