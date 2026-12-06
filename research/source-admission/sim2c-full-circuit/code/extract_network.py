"""Recover the complete frozen SIM1B circuit objects from the locked original wheel.
Usage: python extract_network.py /path/SIM1B.zip output_dir
Uses no supplied target endpoint in parameter fitting beyond the original Module_ constructor.
"""
import sys, pathlib, zipfile, io, hashlib, json, tempfile, contextlib, numpy as np
P=pathlib.Path(sys.argv[1]); OUT=pathlib.Path(sys.argv[2]);OUT.mkdir(parents=True,exist_ok=True)
def sha(b): return hashlib.sha256(b).hexdigest()
assert sha(P.read_bytes())=='a90da49a7b51f81c97dd1f3d6a2b4ab551e7ffa70a41c21274a6de25fe1ec143'
with zipfile.ZipFile(P) as z:
    lock=json.loads(z.read('source_protocol/circuit_wheel_lock.json'))
    old=json.loads(z.read('reviewed_results/circuit_results/model_parameters.json'))
    with zipfile.ZipFile(io.BytesIO(z.read('returned/03_PV_Circuit_Model.zip'))) as w:
        name,= [n for n in w.namelist() if n.endswith(lock['file'])]; raw=w.read(name)
assert sha(raw)==lock['sha256']
scenarios=('reference','one_cell_Rs40','one_cell_JL80pct','one_cell_J01double')
with tempfile.TemporaryDirectory() as tmp:
    zipfile.ZipFile(io.BytesIO(raw)).extractall(tmp);sys.path.insert(0,tmp)
    from PV_Circuit_Model.device_analysis import Module_
    from PV_Circuit_Model import utilities
    def params(o, fields): return {k:float(getattr(o,k)) for k in fields}
    def cell_record(c):
        d=c.diode_branch; assert c.connection=='series' and d.connection=='parallel'
        assert [type(x).__name__ for x in c.subgroups]==['CircuitGroup','Resistor']
        assert [type(x).__name__ for x in d.subgroups]==['CurrentSource','ForwardDiode','ForwardDiode','Intrinsic_Si_diode','ReverseDiode','Resistor']
        src,d1,d2,intr,rev,sh=d.subgroups
        return dict(area_cm2=float(c.area),temperature_C=float(c.temperature),source=params(src,['IL','refIL','refSuns','refT','T','temp_coeff']),d1=params(d1,['I0','n','VT','V_shift']),d2=params(d2,['I0','n','VT','V_shift']),intrinsic={**params(intr,['base_thickness','base_doping','ni','area','VT']),'base_type':intr.base_type,'bgn_table':intr.bandgap_narrowing_RT.tolist()},reverse=params(rev,['I0','n','VT','V_shift']),shunt_specific_conductance=float(sh.cond),series_specific_conductance=float(c.subgroups[1].cond),Rs_accessor_ohm=float(c.Rs()),shunt_accessor_ohm=float(c.shunt_res()),Rs_effective_ohm=float(1/(c.subgroups[1].cond*c.area)),shunt_effective_ohm=float(1/(sh.cond*c.area)))
    saved={}; scope=[]
    for s, o in zip(scenarios,old):
        assert s==o['scenario'];m=Module_(Isc=14,Voc=.72*72,FF=.8,wafer_format='M10',num_strings=3,num_cells_per_halfstring=24,half_cut=True,butterfly=True)
        assert len(m.cells)==144 and m.connection=='series' and len(m.subgroups)==3
        def historic(c):return dict(specific_Rs=float(c.specific_Rs()),JL=float(c.JL()),J01=float(c.J01()))
        assert historic(m.cells[0])==o['prior']; before=[cell_record(c) for c in m.cells]
        if s=='one_cell_Rs40':m.cells[0].set_specific_Rs(40.)
        if s=='one_cell_JL80pct':m.cells[0].set_JL(m.cells[0].JL()*.8)
        if s=='one_cell_J01double':m.cells[0].set_J01(m.cells[0].J01()*2.)
        assert historic(m.cells[0])==o['after'];after=[cell_record(c) for c in m.cells]
        assert before[1:]==after[1:]
        if s=='reference':ref=before
        assert before==ref
        idx={id(c):i for i,c in enumerate(m.cells)};sections=[];roster=[]
        for sec in m.subgroups:
            assert sec.connection=='parallel' and len(sec.subgroups)==3
            *branches,bypass=sec.subgroups;assert type(bypass).__name__=='ByPassDiode'; B=[]
            for b in branches:
                assert b.connection=='series' and len(b.subgroups)==25
                *cs,r=b.subgroups;assert type(r).__name__=='Resistor';ids=[idx[id(c)] for c in cs];roster+=ids
                B.append(dict(cell_indices=ids,wire_R_ohm=float(1/r.cond)))
            sections.append(dict(branches=B,bypass=params(bypass,['I0','n','VT','V_shift'])))
        assert sorted(roster)==list(range(144));saved[s]=dict(cells=after,sections=sections)
        scope.append(dict(scenario=s,all_144_reference_records_equal=True,all_143_unaffected_records_equal=True,changed_cell_fields=[k for k in after[0] if before[0][k]!=after[0][k]]))
    out=dict(source_sha256=sha(P.read_bytes()),wheel_sha256=sha(raw),q_C=float(utilities.q),current_sign='positive injected into device; negative delivered',scenarios=saved,scope_checks=scope)
    (OUT/'network_parameters.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(dict(status='PASS',cell_parameter_records=576,sections=12,halfstrings=24,unique_cell_roster_per_scenario=144,J02=ref[0]['d2']['I0'],area=ref[0]['area_cm2'],Rs_accessor=ref[0]['Rs_accessor_ohm'],Rs_effective=ref[0]['Rs_effective_ohm'],scope=scope),indent=2))
