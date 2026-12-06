"""Independent read-only verification of the source-admission ledger."""
import csv, io, json, zipfile, hashlib, itertools
from collections import Counter, defaultdict
from pathlib import Path
import sys
import numpy as np
from scipy.io import loadmat
archive=Path(sys.argv[1]);results=Path(sys.argv[2]);ledger=list(csv.DictReader((results/'record_admission.csv').open()));expected={(r['file'],int(r['source_index'])):r for r in ledger};assert len(expected)==len(ledger)
obs={};seen=0;groups=defaultdict(list);numeric_id=defaultdict(list)
with zipfile.ZipFile(archive) as z:
    for filename in z.namelist():
        if not filename.endswith('.mat'):continue
        # Independent MATLAB struct access (not simplify_cells).
        s=loadmat(io.BytesIO(z.read(filename)),struct_as_record=False,squeeze_me=True)['data']
        for j,(t,g,temp) in enumerate(zip(s.Time,s.Irradiance,s.Temperature)):
            v=np.array(s.Voltage[j],ndmin=1,dtype=np.float64);i=np.array(s.Current[j],ndmin=1,dtype=np.float64);r=expected[(filename,j)];seen+=1
            assert (v.size,i.size)==(int(r['n_voltage']),int(r['n_current']))
            good=v.size==i.size and v.size>1 and all(map(np.isfinite,v)) and all(map(np.isfinite,i))
            vb=good and np.any(v<=0) and np.any(v>=0);ib=good and np.any(i<=0) and np.any(i>=0)
            assert [str(bool(x)) for x in (good,vb,ib,vb and ib)]==[r[k] for k in ('finite_multipt','voltage_zero_bracket','current_zero_bracket','both_brackets')]
            assert float(g)==float(r['irradiance_W_m2']) and float(temp)==float(r['backs_temperature_C'])
            key=(r['source_model'],str(t));groups[key].append((v,i,float(g),float(temp),float(r['resistance_ohm']),r))
            if good:numeric_id[hashlib.sha256(np.stack([v,i]).astype('<f8').tobytes()).hexdigest()].append(key)
            assert (r['date_agrees']=='True')==(r['filename_date']==r['timestamp'][:10]);obs[(filename,j)]=r
assert seen==len(ledger);copies=0;duplicate_groups=0
for group in groups.values():
    if len(group)>1:
        duplicate_groups+=1;copies+=len(group)-1
        v,i,g,t,R,_=group[0]
        for vv,ii,gg,tt,RR,_ in group[1:]:assert np.array_equal(v,vv) and np.array_equal(i,ii) and (g,t,R)==(gg,tt,RR)
assert copies==53 and duplicate_groups==53
# Exact environment support verified by independent pair enumeration, not nearest-neighbor matching.
unique=[v[0] for v in groups.values()];checks=0
for require in (False,True):
    a=[r for _,_,_,_,_,r in unique if r['source_model']=='NAPS_NP190GK' and r['finite_multipt']=='True' and (not require or r['both_brackets']=='True')]
    baseline=[r for r in a if float(r['resistance_ohm'])==0]
    for R in [.22,.47,.69,1.47]:
        current=[r for r in a if float(r['resistance_ohm'])==R]
        matches=0
        for x,y in itertools.product(baseline,current):
            checks+=1;matches+=((x['irradiance_W_m2'],x['backs_temperature_C'])==(y['irradiance_W_m2'],y['backs_temperature_C']))
        assert matches==0
qa=json.load((results/'QA.json').open());assert qa['record_appearances']==seen and qa['duplicate_timestamp_excess']==copies and qa['unique_nonconflicting_record_keys']==len(unique)
assert qa['duplicate_multipoint_curve_excess']==sum(len(g)-1 for g in numeric_id.values())
assert qa['both_zero_brackets_appearances']==sum(r['both_brackets']=='True' for r in ledger)
result={'status':'PASS','independent_mat_record_checks':seen,'duplicate_timestamp_groups_direct_array_comparison':duplicate_groups,'exact_environment_pair_comparisons':checks,'raw_source_sha256':hashlib.sha256(archive.read_bytes()).hexdigest()}
(results/'independent_QA.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2))
