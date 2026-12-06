"""Independent fixed-temperature circuit-equation reconstruction; no upstream solver imports.
Usage: python independent_network.py network_parameters.json SIM1B.zip output_dir
"""
import math,json,csv,sys,zipfile,io,hashlib,copy
from pathlib import Path
from functools import lru_cache
from collections import Counter
import numpy as np
from scipy.optimize import brentq,minimize_scalar
P,ARCH,OUT=map(Path,sys.argv[1:]);OUT.mkdir(exist_ok=True,parents=True)
D=json.loads(P.read_text());assert hashlib.sha256(ARCH.read_bytes()).hexdigest()==D['source_sha256']
with zipfile.ZipFile(ARCH) as z:
    prev=list(csv.DictReader(io.StringIO(z.read('reviewed_results/circuit_results/daylight_endpoints.csv').decode())))
    prevmap=list(csv.DictReader(io.StringIO(z.read('reviewed_results/circuit_results/dark_injection_cell_maps.csv').decode())))
def save(name,rows):
    with (OUT/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def jsave(name,x): (OUT/name).write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def ex(x):return math.exp(min(x,690))
class CellLaw:
    def __init__(self,p,suns,q,tol):
        self.A=p['area_cm2'];self.R=p['Rs_effective_ohm'];self.G=p['shunt_specific_conductance'];self.JL=suns*p['source']['refIL']/p['source']['refSuns'];self.q=q;self.tol=tol
        d=p['intrinsic'];self.ni=d['ni'];self.VT=d['VT'];self.N=d['base_doping'];self.thick=d['base_thickness']*d['area'];self.bx,self.by=np.array(d['bgn_table']).T
        assert p['temperature_C']==p['source']['refT']==25
        r=math.sqrt(self.N**2+4*self.ni**2);a=.5*(-self.N+r);b=.5*(self.N+r);n0,p0=(b,a) if d['base_type']=='n' else (a,b)
        self.coef=2.5e-31*(1+13*(1-math.tanh((n0/3.3e17)**.66)))*n0+8.5e-32*(1+7.5*(1-math.tanh((p0/7e17)**.63)))*p0+4.73e-15
        self.diodes=[(p[k]['I0'],p[k]['n']*p[k]['VT'],p[k]['V_shift']) for k in ['d1','d2']];r=p['reverse'];self.rev=(r['I0'],r['n']*r['VT'],r['V_shift'])
    def current(self,u):
        pn=self.ni**2*ex(u/self.VT);dn=.5*(-self.N+math.sqrt(self.N**2+4*pn));bgn=float(np.interp(dn,self.bx,self.by));nieff=self.ni*ex(bgn/(2*self.VT));intr=self.q*self.thick*(pn-nieff**2)*(self.coef+3e-29*dn**.92)
        r0,a,shift=self.rev
        return self.A*(-self.JL+self.G*u+sum(I0*(ex((u-sh)/v)-1) for I0,v,sh in self.diodes)+intr-r0*ex((-u-shift)/a))
    @lru_cache(maxsize=100000)
    def u(self,i): return brentq(lambda u:self.current(u)-i,-12.,1.5,xtol=self.tol,rtol=1e-14)
    def v(self,i):return self.u(i)+i*self.R
class Network:
    def __init__(self,s,suns,tol=1e-11):
        self.tol=tol;self.types={};self.cells=[]
        for p in s['cells']:
            key=json.dumps(p,sort_keys=True)
            if key not in self.types:self.types[key]=CellLaw(p,suns,D['q_C'],tol)
            self.cells.append(self.types[key])
        self.sec=[]
        for sec in s['sections']:
            bs=[]
            for b in sec['branches']:
                ids=b['cell_indices'];bs.append((ids,Counter(self.cells[k] for k in ids),b['wire_R_ohm']))
            self.sec.append((bs,sec['bypass']))
    def branch_v(self,b,i):return sum(count*c.v(i) for c,count in b[1].items())+b[2]*i
    def section(self,sec,i):
        b1,b2=sec[0];p=sec[1]
        def bp(v):return -p['I0']*ex((-v-p['V_shift'])/(p['VT']*p['n']))
        def split(t):
            if b1[1]==b2[1] and b1[2]==b2[2]:j=t/2
            else:j=brentq(lambda j:self.branch_v(b1,j)-self.branch_v(b2,t-j),t/2-10,t/2+10,xtol=self.tol,rtol=1e-14)
            return self.branch_v(b1,j),j,t-j
        v,j,k=split(i);z=bp(v)
        if abs(z)>self.tol:
            def f(t):return t+bp(split(t)[0])-i
            hi=i+0.01
            while f(hi)<0:hi=i+2*(hi-i);assert hi-i<50
            t=brentq(f,i,hi,xtol=self.tol,rtol=1e-14);v,j,k=split(t);z=bp(v)
        return v,j,k,z
    @lru_cache(maxsize=2000)
    def solve(self,i):
        secs=[self.section(s,i) for s in self.sec];return sum(a[0] for a in secs),secs
    def endpoints(self,grid=121):
        voc=self.solve(0.)[0];isc=brentq(lambda x:self.solve(-x)[0],0,15,xtol=self.tol,rtol=1e-14)
        xs=np.linspace(0,isc,grid);ps=np.array([x*self.solve(-float(x))[0] for x in xs]);m=[]
        for k in range(1,len(xs)-1):
            if ps[k]>=ps[k-1] and ps[k]>=ps[k+1]:
                o=minimize_scalar(lambda x:-x*self.solve(-x)[0],bounds=(xs[k-1],xs[k+1]),method='bounded',options={'xatol':1e-11});m.append((-o.fun,o.x))
        assert m;pm,im=max(m);return dict(i_sc=isc,v_oc=voc,p_mp=pm,ff=pm/(isc*voc),i_mp=im,v_mp=pm/im,local_peak_candidates=len(m))
    def map(self,i):
        vt,ss=self.solve(i);out=[];maxkcl=0;maxkvl=0;power=0
        for (bs,bp),(v,a,b,z) in zip(self.sec,ss):
            maxkcl=max(maxkcl,abs(a+b+z-i));power+=v*z
            for branch,j in zip(bs,[a,b]):
                maxkvl=max(maxkvl,abs(self.branch_v(branch,j)-v));power+=branch[2]*j*j
                for id in branch[0]:
                    c=self.cells[id];u=c.u(j);power+=c.v(j)*j;out.append(dict(cell_list_index=id,internal_V=u,cell_current_A=j,terminal_V=vt,cell_terminal_V=c.v(j),cell_law_residual_A=c.current(u)-j))
        return sorted(out,key=lambda a:a['cell_list_index']),dict(section_KCL_A=maxkcl,parallel_KVL_V=maxkvl,power_balance_W=abs(vt*i-power),max_cell_equation_residual_A=max(abs(r['cell_law_residual_A']) for r in out))
def label(r,x):
    i,v,t=[100*math.log(r[k]/x[k]) for k in ('i_sc','v_oc','p_mp')];f=t-i-v;return dict(i_log=i,v_log=v,f_log=f,T_log=t,label='0' if t<=0 else ['I','V','FF'][int(np.argmax([i,v,f]))],loss_pct=100*(1-x['p_mp']/r['p_mp']))
if __name__ == "__main__":
    end=[];maps=[];balance=[];comparison=[];convergence=[]
    for row in prev:
        s=row['scenario'];spec=D['scenarios'][s];print('historical',s,flush=True)
        n=Network(spec,1.);e=n.endpoints();fine=Network(spec,1.,1e-13).endpoints(241)
        convergence.append(dict(scenario=s,max_endpoint_relative_difference=max(abs(e[k]-fine[k])/abs(fine[k]) for k in ['i_sc','v_oc','p_mp','ff'])))
        if s=='reference':ref=e
        L=label(ref,e);end.append(dict(scenario=s,**e,**L))
        comparison.append(dict(scenario=s,**{k+'_previous':float(row[k]) for k in ['i_sc','v_oc','p_mp','ff']},**{k+'_direct':e[k] for k in ['i_sc','v_oc','p_mp','ff']},**{k+'_relative_difference':abs(e[k]-float(row[k]))/abs(float(row[k])) for k in ['i_sc','v_oc','p_mp','ff']},label_previous=row['label'],label_direct=L['label']))
        dark=Network(spec,0.)
        for a in [1.4,10.]:
            rs,qa=dark.map(a);old={int(r['cell_list_index']):r for r in prevmap if r['scenario']==s and float(r['injection_A'])==a};assert len(old)==144
            for r in rs:
                o=old[r['cell_list_index']];maps.append(dict(scenario=s,injection_A=a,**r,internal_V_previous=float(o['internal_V']),cell_current_A_previous=float(o['cell_current_A']),terminal_V_previous=float(o['terminal_V']),internal_V_diff=r['internal_V']-float(o['internal_V']),cell_current_A_diff=r['cell_current_A']-float(o['cell_current_A']),terminal_V_diff=r['terminal_V']-float(o['terminal_V'])))
            balance.append(dict(scenario=s,injection_A=a,**qa))
    save('daylight_direct.csv',end);save('historical_endpoint_comparison.csv',comparison);save('dark_map_comparison.csv',maps);save('network_balance.csv',balance);save('convergence.csv',convergence)
    # Diagnostic numerical thresholds specified before results; not measurement bounds.
    maxrel=max(r[k+'_relative_difference'] for r in comparison for k in ['i_sc','v_oc','p_mp','ff']);mdv=max(abs(r['internal_V_diff']) for r in maps);mdi=max(abs(r['cell_current_A_diff']) for r in maps);mdt=max(abs(r['terminal_V_diff']) for r in maps)
    qa=dict(status='PASS_DIRECT_EQUATION_RECONSTRUCTION' if maxrel<5e-4 and mdv<1e-4 and mdi<1e-3 and mdt<1e-2 and all(r['label_previous']==r['label_direct'] for r in comparison) else 'HOLD_COMPARISON_DISCREPANCY',endpoints=16,maps=len(maps),max_relative_endpoint_difference=maxrel,max_internal_V_difference=mdv,max_cell_current_A_difference=mdi,max_terminal_V_difference=mdt,max_convergence_relative_difference=max(r['max_endpoint_relative_difference'] for r in convergence),max_KCL_A=max(r['section_KCL_A'] for r in balance),max_KVL_V=max(r['parallel_KVL_V'] for r in balance),max_power_balance_W=max(r['power_balance_W'] for r in balance),max_cell_equation_residual_A=max(r['max_cell_equation_residual_A'] for r in balance),labels_equal=all(r['label_previous']==r['label_direct'] for r in comparison),comparison_thresholds=dict(relative_endpoint=5e-4,internal_V=1e-4,cell_current_A=1e-3,terminal_V=1e-2),scope='same locked circuit equations, independent numerical solver; not optical or empirical validation')
    jsave('QA_RECONSTRUCTION.json',qa);print(json.dumps(qa,indent=2),flush=True)
    if qa['status']!='PASS_DIRECT_EQUATION_RECONSTRUCTION':sys.exit(0)
    # Fixed patterns: same aggregate fractional JL decrement; NOT matched-power cases.
    patterns={'reference':{},'one_cell_20pct':{0:.2},'two_same_halfstring_10pct':{0:.1,1:.1},'two_opposite_halfstrings_10pct':{0:.1,24:.1},'two_distinct_sections_10pct':{0:.1,48:.1},'four_two_sections_5pct':{0:.05,24:.05,48:.05,72:.05}}
    base=D['scenarios']['reference'];ext=[];extmap=[];refdark={}
    for name,changes in patterns.items():
        print('new layout',name,flush=True);spec=copy.deepcopy(base)
        for k,f in changes.items():
            src=spec['cells'][k]['source'];src['IL']*=1-f;src['refIL']*=1-f;src['temp_coeff']*=1-f
        en=Network(spec,1.).endpoints();L=label(ref,en);ext.append(dict(pattern=name,changed_cells=json.dumps(changes,sort_keys=True),sum_fractional_JL_loss=sum(changes.values()),**en,**L))
        dark=Network(spec,0.)
        for j in [0.2,1.4,5.,10.]:
            rr,q=dark.map(j);arr=np.array([[a['internal_V'],a['cell_current_A'],a['terminal_V']] for a in rr]);
            if name=='reference':refdark[j]=arr
            diff=np.max(np.abs(arr-refdark[j]),axis=0);extmap.append(dict(pattern=name,injection_A=j,cell_records=len(rr),max_internal_V_difference=float(diff[0]),max_cell_current_A_difference=float(diff[1]),max_terminal_V_difference=float(diff[2]),**q))
    save('spatial_photocurrent_sensitivity.csv',ext);save('spatial_dark_invariance.csv',extmap)
    jsave('QA_EXTENSION.json',dict(status='PASS_CONDITIONAL_MODEL_ONLY',patterns=len(ext),nonreference_patterns=len(ext)-1,dark_conditions=len(extmap),cell_records=sum(r['cell_records'] for r in extmap),max_dark_difference=max(r[k] for r in extmap for k in ['max_internal_V_difference','max_cell_current_A_difference','max_terminal_V_difference']),daylight_loss_range_pct=[min(r['loss_pct'] for r in ext[1:]),max(r['loss_pct'] for r in ext[1:])],scope='same aggregate JL decrement redistributed in fixed synthetic circuit at fixed T; dark source multiplied by zero; no optical inference, measured uncertainty, or fault causation'))
    print((OUT/'QA_EXTENSION.json').read_text(),flush=True)
