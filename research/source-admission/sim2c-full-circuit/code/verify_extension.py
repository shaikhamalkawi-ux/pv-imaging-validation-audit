"""Finer-grid and numerical integrity audit of the SIM2-C experiment.
Uses the same fixed component laws, not a second physical model. No refitting.
Usage: python verify_extension.py network_parameters.json SIM1B.zip results_dir
"""
import independent_network as m
import csv,json,math,copy,numpy as np
from pathlib import Path
O=m.OUT
old=list(csv.DictReader((O/'spatial_photocurrent_sensitivity.csv').open()))
qa=json.loads((O/'QA_RECONSTRUCTION.json').read_text());assert qa['status']=='PASS_DIRECT_EQUATION_RECONSTRUCTION'
assert len(old)==6 and old[0]['pattern']=='reference'
base=m.D['scenarios']['reference'];ref=None;rows=[];maps=[];refdark={}
for r in old:
    changes=json.loads(r['changed_cells']);spec=copy.deepcopy(base)
    assert math.isclose(sum(changes.values()),0 if not changes else .2,abs_tol=1e-14)
    for k,f in changes.items():
        for key in ['IL','refIL','temp_coeff']:spec['cells'][int(k)]['source'][key]*=1-f
    assert spec['sections']==base['sections']
    for j,(a,b) in enumerate(zip(spec['cells'],base['cells'])):
        assert {k:v for k,v in a.items() if k!='source'}=={k:v for k,v in b.items() if k!='source'}
        if str(j) not in changes:assert a==b
    n=m.Network(spec,1.,1e-13);fine=n.endpoints(grid=481)
    if ref is None:ref=fine
    z=m.label(ref,fine);assert z['label']==r['label']
    diff=max(abs(fine[k]-float(r[k]))/abs(fine[k]) for k in ['i_sc','v_oc','p_mp','ff'])
    assert diff<1e-7, (r['pattern'],diff)
    rows.append(dict(pattern=r['pattern'],fine_grid=481,max_relative_endpoint_difference=diff,loss_pct=fine['p_mp'] and z['loss_pct'],loss_diff_pp=z['loss_pct']-float(r['loss_pct']),label=z['label'],fine_local_peaks=fine['local_peak_candidates']))
    for i in [0.2,1.4,5.,10.]:
        a,b=m.Network(spec,0.,1e-13).map(i)
        v=np.array([[d['internal_V'],d['cell_current_A'],d['terminal_V']] for d in a])
        if r['pattern']=='reference':refdark[i]=v
        assert len(a)==144 and np.all(np.isfinite(v))
        d=float(np.max(np.abs(v-refdark[i])))
        assert d<1e-10 and max(b.values())<1e-7
        maps.append(dict(pattern=r['pattern'],injection_A=i,max_abs_difference=d,**b))
m.save('extension_fine_grid.csv',rows);m.save('extension_fine_dark.csv',maps)
m.jsave('QA_FINE.json',dict(status='PASS',fine_grid_points=481,patterns=len(rows),dark_conditions=len(maps),cell_records=len(maps)*144,max_relative_endpoint_difference=max(r['max_relative_endpoint_difference'] for r in rows),max_loss_difference_pp=max(abs(r['loss_diff_pp']) for r in rows),max_dark_difference=max(r['max_abs_difference'] for r in maps),scope='same equations; independent finer numerical grid and tighter root tolerance, no global optimality proof'))
print((O/'QA_FINE.json').read_text())
