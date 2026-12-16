"""Browser parity against the archived exact propagation algorithm on synthetic graphs.
Requires Playwright and Chromium. Set CHROMIUM_BIN if necessary."""
import os,sys,random,json,shutil,tempfile
from pathlib import Path
from fractions import Fraction as F
from playwright.sync_api import sync_playwright
ROOT=Path(__file__).resolve().parents[1]

def py_form(st,j):
    ranges=[]; a=b=None;lc=uc=False
    def flush():
        nonlocal a
        if a is not None:
            ranges.append('{'+str(a)+'}' if a==b else ('[' if lc else '(')+str(a)+', '+str(b)+(']' if uc else ')'))
            a=None
    for lo,hi,kind,s in st:
        if not s[j]:flush();continue
        if a is None:a=lo;lc=kind=='point'
        b=hi;uc=kind=='point'
    flush();return ' ∪ '.join(ranges) if ranges else '∅'

with tempfile.TemporaryDirectory() as tmp:
    T=Path(tmp)
    for sub in ('analysis','extension'):shutil.copytree(ROOT/sub,T/sub,ignore=shutil.ignore_patterns('results','inputs','__pycache__'))
    sys.path[:0]=[str(T/'analysis'),str(T/'extension')]
    import run_r258 as old
    import run_r259 as r
    r.old=old
    def expected(obj,path):
        n={v:F(p['N']) for v,p in obj['nodes'].items()};e={v:F(p['E']) for v,p in obj['nodes'].items()};ed=[tuple(i) for i in obj['pairs']];_,cs=old.graph_components(ed);sets=[];ks={F(0),F(1)}
        for vs,ix in cs:
            edges=[ed[i] for i in ix];adj,nodes=r.comp_graph(edges);lab=r.get_affine(n,e,edges,path);k,_,_=r.analyze_component(edges,lab,adj,nodes,n,e);ks.update(k)
            sets.append([(a,b,kind,r.state(edges,lab,adj,nodes,t,n,e)) for a,b,t,kind in r.cells(k)])
        st=[]
        for a,b,t,kind in r.cells(sorted(ks)):
            f=[r.lookup(x,t) for x in sets];st.append((a,b,kind,[all(x[j] for x in f) for j in range(7)]))
        return [py_form(st,j) for j in range(7)]
    rng=random.Random(20261216)
    cases=[{'nodes':{'a':{'N':'0','E':'2'},'b':{'N':'1','E':'0'},'c':{'N':'2','E':'1'}},'pairs':[['a','b'],['a','c']]}]
    for k in range(120):
        size=rng.randint(2,7);vs=list(map(str,range(size)));edges=[[vs[i],vs[i+1]] for i in range(size-1)];edges.extend([vs[i],vs[j]] for i in range(size) for j in range(i+2,size) if rng.random()<.3)
        if size>=4 and k%5==0:edges=[x for x in edges if (int(x[0])<2)==(int(x[1])<2)]
        cases.append({'nodes':{v:{'N':str(F(rng.randint(-5,5),rng.randint(1,3))),'E':str(F(rng.randint(-5,5),rng.randint(1,3)))} for v in vs},'pairs':edges})
    with sync_playwright() as p:
        options={'headless':True,'args':['--no-sandbox']};exe=os.environ.get('CHROMIUM_BIN') or shutil.which('chromium');
        if exe:options['executable_path']=exe
        b=p.chromium.launch(**options);page=b.new_page(viewport={'width':1100,'height':900});errors=[];page.on('pageerror',lambda e:errors.append(str(e)));page.set_content((ROOT/'toolkit/full_path.html').read_text());assert page.locator('#status').inner_text()=='Calculation complete.';assert page.locator('#output tr').count()==7
        for i,obj in enumerate(cases):
            z=page.evaluate('obj=>evaluate(obj)',obj)
            for path in ('P','O'):
                exp=expected(obj,path);assert z[path]==exp,(i,path,z[path],exp)
        page.locator('#input').fill('{"nodes":{},"pairs":[]}');page.locator('#run').click();assert '2–12' in page.locator('#status').inner_text();page.locator('#reset').click();assert page.locator('#status').inner_text()=='Calculation complete.';assert not errors,errors
        if os.environ.get('BROWSER_SCREENSHOT'):page.screenshot(path=os.environ['BROWSER_SCREENSHOT'],full_page=True)
        b.close();print(json.dumps({'status':'PASS','synthetic_graphs':len(cases),'exact_set_parity_checks':len(cases)*2*7,'invalid_input_and_reset':'PASS','browser':'local Chromium','scope':'Synthetic browser tests only; not a deployed Pages browser check.'},indent=2))
