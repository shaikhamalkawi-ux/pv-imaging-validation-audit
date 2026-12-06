"""Source-admission audit, not model evaluation. DOI 10.5281/zenodo.20472706.
Run: python audit_optimalpv.py '/path/Current-voltage curve data.zip' --out ./audit
Source archive is not redistributed. No environmental corrections or imputed endpoints.
"""
import argparse, csv, hashlib, io, json, re, zipfile
from collections import defaultdict
from pathlib import Path
from datetime import datetime
import numpy as np
from scipy.io import loadmat
EXPECTED='4efc849fcdc3fc7073497cce39b3c8ce9941bd26547563d32fc50c0c7b03114a'

def parse_time(v):
    s=str(v)
    try: return datetime.fromisoformat(s)
    except ValueError: return datetime.strptime(s, '%d-%b-%Y %H:%M:%S')

def write_csv(path, rows):
    if not rows: raise ValueError('Empty ledger')
    with path.open('w', newline='', encoding='utf-8') as f:
        w=csv.DictWriter(f, fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def main(archive, out):
    archive=Path(archive);out=Path(out);out.mkdir(parents=True,exist_ok=True)
    digest=hashlib.sha256(archive.read_bytes()).hexdigest()
    if digest!=EXPECTED: raise ValueError('Unexpected archive SHA-256: '+digest)
    rows=[]
    with zipfile.ZipFile(archive) as z:
        if z.testzip() is not None: raise ValueError('ZIP CRC failed')
        names=sorted(x for x in z.namelist() if x.endswith('.mat'))
        for name in names:
            a=loadmat(io.BytesIO(z.read(name)),simplify_cells=True)['data']
            m=re.match(r'(.+?)_(\d{4}-\d{2}-\d{2})_(\d+)curves(?:_(\d+)Ohm|_\d+)?\.mat$',name)
            if not m: raise ValueError('Unexpected member name '+name)
            model,date,expected,r=m.groups();n=len(a['Time']);assert n==int(expected)
            assert all(len(a[k])==n for k in ['Voltage','Current','Irradiance','Temperature'])
            for j in range(n):
                v=np.asarray(a['Voltage'][j],dtype='<f8').reshape(-1);i=np.asarray(a['Current'][j],dtype='<f8').reshape(-1)
                t=parse_time(a['Time'][j]);g=float(a['Irradiance'][j]);temp=float(a['Temperature'][j]);valid=len(v)==len(i)>1 and np.all(np.isfinite(v)) and np.all(np.isfinite(i))
                v0=bool(valid and np.min(v)<=0<=np.max(v));i0=bool(valid and np.min(i)<=0<=np.max(i))
                # Canonical numerical identity of ordered sampled voltage/current pairs; not raw-byte identity.
                h=hashlib.sha256(v.tobytes()+i.tobytes()).hexdigest() if len(v)==len(i) else ''
                rows.append(dict(file=name,source_index=j,source_model=model,filename_date=date,timestamp=t.isoformat(),date_agrees=t.date().isoformat()==date,resistance_ohm=int(r)/100 if r else 0.,n_voltage=len(v),n_current=len(i),irradiance_W_m2=g,backs_temperature_C=temp,finite_multipt=bool(valid),voltage_zero_bracket=v0,current_zero_bracket=i0,both_brackets=v0 and i0,curve_hash=h))
    groups=defaultdict(list);hashes=defaultdict(list)
    for a in rows:
        groups[(a['source_model'],a['timestamp'])].append(a)
        if a['finite_multipt']: hashes[a['curve_hash']].append(a)
    dup=[v for v in groups.values() if len(v)>1];dup_hash=[v for v in hashes.values() if len(v)>1]
    # Do not silently collapse a timestamp whose metadata or arrays disagree.
    def exact_observation(a):return tuple(a[k] for k in ('curve_hash','resistance_ohm','irradiance_W_m2','backs_temperature_C','n_voltage','n_current'))
    conflicts=[v for v in dup if len(set(exact_observation(a) for a in v))!=1]
    unique=[v[0] for v in groups.values() if len(set(exact_observation(a) for a in v))==1]
    pairs=[]
    for bracket in [False,True]:
        b=[a for a in unique if a['source_model']=='NAPS_NP190GK' and a['finite_multipt'] and (not bracket or a['both_brackets'])]
        baseline=[a for a in b if a['resistance_ohm']==0]
        ref=defaultdict(int)
        for a in baseline:ref[(a['irradiance_W_m2'],a['backs_temperature_C'])]+=1
        for R in [0.22,0.47,0.69,1.47]:
            current=[a for a in b if a['resistance_ohm']==R]
            pairs.append(dict(require_both_brackets=bracket,resistance_ohm=R,baseline_records=len(baseline),current_records=len(current),exact_recorded_environment_pairs=sum(ref[(a['irradiance_W_m2'],a['backs_temperature_C'])] for a in current)))
    summary=[]
    for name in names:
        b=[a for a in rows if a['file']==name];summary.append(dict(file=name,n=len(b),finite_multipt=sum(a['finite_multipt'] for a in b),both_brackets=sum(a['both_brackets'] for a in b),date_mismatch=sum(not a['date_agrees'] for a in b),first_timestamp=b[0]['timestamp'],last_timestamp=b[-1]['timestamp']))
    status=dict(source_doi='10.5281/zenodo.20472706',archive_sha256=digest,archive_crc='PASS',mat_files=len(names),record_appearances=len(rows),finite_multi_point_appearances=sum(a['finite_multipt'] for a in rows),both_zero_brackets_appearances=sum(a['both_brackets'] for a in rows),date_mismatch_files=sum(x['date_mismatch']>0 for x in summary),date_mismatch_records=sum(not a['date_agrees'] for a in rows),duplicate_timestamp_groups=len(dup),duplicate_timestamp_excess=sum(len(v)-1 for v in dup),conflicting_timestamp_groups=len(conflicts),duplicate_multipoint_curve_groups=len(dup_hash),duplicate_multipoint_curve_excess=sum(len(v)-1 for v in dup_hash),unique_nonconflicting_record_keys=len(unique),unique_multipoint_records=sum(a['finite_multipt'] for a in unique),unique_both_brackets=sum(a['both_brackets'] for a in unique),exact_pairs=pairs,paired_EL_available=False,admission='HOLD: no authenticated matched-state EL/IV cohort; bracket availability is necessary, not sufficient for endpoint extraction',scientific_version='R255 retained; R256 gate only')
    write_csv(out/'record_admission.csv',rows);write_csv(out/'file_summary.csv',summary);write_csv(out/'exact_environment_support.csv',pairs)
    (out/'QA.json').write_text(json.dumps(status,indent=2)+'\n');return status
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('archive');p.add_argument('--out',default='optimalpv_audit');a=p.parse_args();print(json.dumps(main(a.archive,a.out),indent=2))
