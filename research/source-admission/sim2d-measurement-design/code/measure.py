"""SIM2-D fixed illuminated-current measurements; reuse exact locked circuit law only.
Usage: python code/measure.py PARENT_SIM2C_ZIP output_dir
"""
import csv,json,hashlib,zipfile,sys,copy,importlib.util,tempfile
from pathlib import Path
import numpy as np
P=Path(sys.argv[1]).resolve();OUT=Path(sys.argv[2]).resolve();OUT.mkdir(parents=True,exist_ok=True)
expected='85aa1c2a671a0302bdcf3ee3b0ef384081bc33e54cb8b0510a5d63f3200004e4'
assert hashlib.sha256(P.read_bytes()).hexdigest()==expected
with tempfile.TemporaryDirectory() as td:
    t=Path(td)
    with zipfile.ZipFile(P) as z:
        assert z.testzip() is None
        names=z.namelist();print('parent member count',len(names),flush=True)
        for n in names:
            if n.endswith(('/independent_network.py','/network_parameters.json','/spatial_photocurrent_sensitivity.csv','/QA_FINE.json','/32b_PV_R256_SIM1B_ConditionalPhysicsClosure.zip')) or n in ['code/independent_network.py','results/network_parameters.json','results/spatial_photocurrent_sensitivity.csv','results/QA_FINE.json','inputs/32b_PV_R256_SIM1B_ConditionalPhysicsClosure.zip']:
                (t/Path(n).name).write_bytes(z.read(n))
    params=t/'network_parameters.json'; archived=t/'32b_PV_R256_SIM1B_ConditionalPhysicsClosure.zip';ends=t/'spatial_photocurrent_sensitivity.csv';assert all(x.exists() for x in [params,archived,ends,t/'independent_network.py',t/'QA_FINE.json'])
    frozen=list(csv.DictReader(ends.open()));data=json.loads(params.read_text());assert len(frozen)==6 and frozen[0]['pattern']=='reference'
    sys.argv=['independent_network',str(params),str(archived),str(OUT)]
    spec=importlib.util.spec_from_file_location('frozen_network',t/'independent_network.py');module=importlib.util.module_from_spec(spec);spec.loader.exec_module(module)
    cur=[float(frozen[0]['i_sc'])*f for f in [.25,.5,.75,.90]]
    channel=['Isc','Voc','Pmax','V25','V50','V75','V90'];records=[];qa=[]
    for row in frozen:
        s=copy.deepcopy(data['scenarios']['reference']); changes=json.loads(row['changed_cells'])
        for k,f in changes.items():
            src=s['cells'][int(k)]['source'];src['IL']*=1-f;src['refIL']*=1-f;src['temp_coeff']*=1-f
        assert all(i<float(row['i_sc']) for i in cur)
        print('readouts',row['pattern'],flush=True)
        a=module.Network(s,1.,1e-11);b=module.Network(s,1.,1e-13)
        x=[float(row[k]) for k in ['i_sc','v_oc','p_mp']];y=x.copy()
        for f,i in zip([25,50,75,90],cur):
            v=a.solve(-i)[0];v2=b.solve(-i)[0];assert v>0 and v2>0
            x.append(v);y.append(v2)
            _,balance=b.map(-i)
            qa.append(dict(pattern=row['pattern'],channel=f'V{f}',current_A=i,voltage_V=v,fine_voltage_V=v2,absolute_difference_V=abs(v-v2),relative_difference=abs(v-v2)/abs(v2),**balance))
        records.append(dict(pattern=row['pattern'],**dict(zip(channel,x)),**{'fine_'+k:v for k,v in zip(channel,y)}))
    def save(path,rr):
        with path.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=list(rr[0]));w.writeheader();w.writerows(rr)
    save(OUT/'raw_readouts.csv',records);save(OUT/'fixed_current_QA.csv',qa)
    (OUT/'measurement_metadata.json').write_text(json.dumps(dict(parent_sha256=expected,channels=channel,reference_Isc_A=float(frozen[0]['i_sc']),fixed_current_A=dict(zip(channel[3:],cur)),temperature_C=25,illumination_suns=1,inherited_endpoint_fine_relative_difference=json.loads((t/'QA_FINE.json').read_text())['max_relative_endpoint_difference'],endpoint_values='inherited; fine_ columns equal inherited endpoints; actual parent convergence reported separately',scope='same frozen synthetic circuit; no physical accuracy or optical inference'),indent=2)+'\n')
