"""Documented PV Circuit Model experiment. Synthetic module; not calibrated EL."""
from pathlib import Path
import sys,json,math,itertools
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import PolyCollection
from importlib.metadata import version
from PV_Circuit_Model.device_analysis import Module_
from PV_Circuit_Model.device import draw_cells
from simulation import contributions,write_json

OUT=Path(sys.argv[1]);OUT.mkdir(parents=True,exist_ok=True)
SCENARIOS=('reference','one_cell_Rs40','one_cell_JL80pct','one_cell_J01double')
CURRENTS=(1.4,10.)
rows=[];dark=[];geometries={};values={};parameters=[];identity=None
map_identity=None
mapping_checks=[]
full_parameter_checks=[]
reference_params=None
def drawing_leaves(node):
    if hasattr(node,'shape'):
        yield node
    else:
        for child in node.subgroups:
            if getattr(child,'extent',None) is not None:
                yield from drawing_leaves(child)

for s in SCENARIOS:
    # Exactly the published documentation's module construction. All scenarios start fresh.
    m=Module_(Isc=14,Voc=.72*72,FF=.8,wafer_format='M10',num_strings=3,num_cells_per_halfstring=24,half_cut=True,butterfly=True)
    assert len(m.cells)==144, f'Unexpected cell count {len(m.cells)}'
    c=m.cells[0]
    def cell_params(cell): return [float(cell.specific_Rs()),float(cell.JL()),float(cell.J01())]
    before_all=np.array([cell_params(cell) for cell in m.cells])
    if reference_params is None:reference_params=before_all.copy()
    assert np.array_equal(before_all,reference_params),'Fresh module reference parameters differ'
    before=dict(specific_Rs=float(c.specific_Rs()),JL=float(c.JL()),J01=float(c.J01()))
    if s=='one_cell_Rs40':c.set_specific_Rs(40.0)
    elif s=='one_cell_JL80pct':c.set_JL(c.JL()*.8)
    elif s=='one_cell_J01double':c.set_J01(c.J01()*2.)
    after=dict(specific_Rs=float(c.specific_Rs()),JL=float(c.JL()),J01=float(c.J01()))
    for key in before:
        assert np.isfinite(before[key]) and np.isfinite(after[key])
    expected=dict(before)
    if s=='one_cell_Rs40':expected['specific_Rs']=40.
    elif s=='one_cell_JL80pct':expected['JL']*=.8
    elif s=='one_cell_J01double':expected['J01']*=2.
    for k in before:assert np.isclose(after[k],expected[k],rtol=1e-8,atol=1e-20),(s,k,before,after,expected)
    after_all=np.array([cell_params(cell) for cell in m.cells])
    assert np.array_equal(before_all[1:],after_all[1:]),'Unexpected parameters changed outside selected cell'
    full_parameter_checks.append(dict(scenario=s,baseline_144x3_exact=True,unaffected_143x3_exact=True,changed_coordinates=np.argwhere(before_all!=after_all).tolist()))
    parameters.append(dict(scenario=s,changed_cell_list_index=0,prior=before,after=after))
    m.set_Suns(1.0)
    e=dict(i_sc=float(m.get_Isc()),v_oc=float(m.get_Voc()),p_mp=float(m.get_Pmax()))
    assert all(np.isfinite(list(e.values()))) and min(e.values())>0,(s,e)
    e['ff']=e['p_mp']/(e['i_sc']*e['v_oc']);assert 0<e['ff']<=1,(s,e)
    if s=='reference':ref=e.copy()
    rows.append(dict(scenario=s,**e,**contributions(ref,e)))
    # The package supplies internal voltage maps under forward electrical injection.
    # Preserve returned field names, NOT absolute EL radiance or camera images.
    m.set_Suns(0.0)
    for inj in CURRENTS:
        m.set_operating_point(I=inj)
        termV,termI=map(float,m.operating_point[:2]);assert np.isfinite(termV) and abs(termI-inj)<1e-5,(s,inj,termV,termI)
        shapes,names,Vints,EL_Vints,Is=draw_cells(m,display=False)
        shapes=[np.asarray(p,dtype=float) for p in shapes];n=len(shapes)
        assert n==144 and len(names)==len(Vints)==len(Is)==n
        leaves=list(drawing_leaves(m));index={id(cell):j for j,cell in enumerate(m.cells)}
        assert len(index)==len(leaves)==n and set(index)=={id(cell) for cell in leaves}
        mapping=[index[id(cell)] for cell in leaves]
        if map_identity is None:map_identity=mapping
        assert mapping==map_identity
        assert all(str(cell.name)==str(name) for cell,name in zip(leaves,names))
        assert all(float(cell.diode_branch.operating_point[0])==float(v) and float(cell.operating_point[1])==float(i) for cell,v,i in zip(leaves,Vints,Is))
        # In 0.6.0 draw_cells supplies this optional field only when aux['EL_Vint'] exists.
        present=[cell.aux is not None and 'EL_Vint' in cell.aux for cell in leaves]
        el_by_cell=[float(cell.aux['EL_Vint']) if ok else None for cell,ok in zip(leaves,present)]
        assert [v for v in el_by_cell if v is not None]==list(map(float,EL_Vints))
        assert all(v is None or np.isfinite(v) for v in el_by_cell)
        mapping_checks.append(dict(scenario=s,injection_A=inj,map_count=n,unique_cell_objects=len(index),unique_names=len(set(map(str,names))),optional_EL_Vint_count=sum(present),changed_cell_map_order=mapping.index(0),direct_V_I_agreement=True))
        geom=[a.tolist() for a in shapes];assert all(a.ndim==2 and a.shape[1]==2 and len(a)>=3 and np.all(np.isfinite(a)) for a in shapes)
        assert len({tuple(np.mean(a,axis=0)) for a in shapes})==n
        if identity is None:identity=geom
        assert geom==identity,'Geometry/order disagreement; no inferred cell correspondence'
        v=np.asarray(Vints,dtype=float);ii=np.asarray(Is,dtype=float)
        assert np.all(np.isfinite(v)) and np.all(np.isfinite(ii))
        geometries[(s,inj)]=shapes;values[(s,inj)]=v
        for k in range(n):dark.append(dict(scenario=s,injection_A=inj,map_order=k,cell_list_index=mapping[k],cell_name=str(names[k]),internal_V=float(v[k]),package_EL_Vint_field=el_by_cell[k],EL_Vint_available=present[k],cell_current_A=float(ii[k]),terminal_V=termV,terminal_I=termI))
    # No results are admitted until all scenarios complete.
write_json(OUT/'model_parameters.json',parameters)
pd.DataFrame(rows).to_csv(OUT/'daylight_endpoints.csv',index=False)
pd.DataFrame(dark).to_csv(OUT/'dark_injection_cell_maps.csv',index=False)
write_json(OUT/'cell_geometry.json',identity)
write_json(OUT/'map_identity_QA.json',mapping_checks)
write_json(OUT/'parameter_scope_QA.json',full_parameter_checks)
for inj in CURRENTS:
    fig,axs=plt.subplots(2,2,figsize=(10,7),layout='constrained')
    vmin=min(values[(s,inj)].min() for s in SCENARIOS);vmax=max(values[(s,inj)].max() for s in SCENARIOS)
    if vmin==vmax:vmin-=1e-9;vmax+=1e-9
    for ax,s in zip(axs.flat,SCENARIOS):
        pc=PolyCollection(geometries[(s,inj)],array=values[(s,inj)],cmap='viridis',edgecolors='white',linewidths=.15);pc.set_clim(vmin,vmax);ax.add_collection(pc);ax.autoscale_view();ax.set_aspect('equal');ax.axis('off');ax.set_title(s)
    fig.colorbar(pc,ax=axs.ravel().tolist(),label='Internal cell voltage (V), not image intensity');fig.suptitle(f'Synthetic dark electrical injection: {inj:g} A; shared colour scale');fig.savefig(OUT/f'dark_voltage_{inj:g}A.png',dpi=180);plt.close(fig)
qa=dict(status='PASS_SIMULATED_INTERNAL_VOLTAGE_ONLY',package_version=version('PV-Circuit-Model'),scenarios=len(rows),injection_conditions=len(SCENARIOS)*len(CURRENTS),map_records=len(dark),geometry_count=144,optional_EL_Vint_records=sum(x['optional_EL_Vint_count'] for x in mapping_checks),direct_cell_voltage_current_checks=len(dark)*2,scope='synthetic circuit-model voltage distributions; no optical calibration, no measured EL or empirical transfer; not matched to the SDM cohort')
write_json(OUT/'QA.json',qa);print(json.dumps(qa,indent=2))
