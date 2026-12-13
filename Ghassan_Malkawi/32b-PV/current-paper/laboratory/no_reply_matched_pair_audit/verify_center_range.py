"""Independent exact-rational check of ordered endpoint identities on saved rows."""
import csv,sys,json
from fractions import Fraction as F
from pathlib import Path
path=Path(sys.argv[1])
n=0;maxerr=0.
for r in csv.DictReader(open(path,newline="")):
    y=[F(r['y_i']),F(r['y_j'])]
    for arm in ('N','RC'):
        q=[F(r[f'{arm}_i']),F(r[f'{arm}_j'])]
        a=abs(sum(q)/2-sum(y)/2)
        r1=abs(y[1]-y[0])/2;r2=abs(q[1]-q[0])/2
        for field,v in [(f'ordered_MAE_{arm}',max(a,abs(r1-r2))),
                        (f'ordered_MSE_{arm}',a*a+(r1-r2)**2)]:
            err=abs(float(v)-float(r[field]))
            assert err<1e-9,(field,err)
            maxerr=max(maxerr,err);n+=1
assert n==648
print(json.dumps({"status":"PASS","checks":n,"maximum_discrepancy":maxerr},indent=2))
