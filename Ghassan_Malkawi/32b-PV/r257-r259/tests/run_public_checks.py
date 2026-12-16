"""Run the inherited synthetic tests without any controlled data."""
from pathlib import Path
import sys, subprocess, tempfile, shutil, json
import numpy as np
import pandas as pd
R=Path(__file__).resolve().parents[1]
with tempfile.TemporaryDirectory() as tmp:
    T=Path(tmp)
    for sub in ('analysis','parent_replay','extension'):
        shutil.copytree(R/sub,T/sub,ignore=shutil.ignore_patterns('__pycache__','results','inputs'))
    sys.path[:0]=[str(T/'analysis'),str(T/'parent_replay'),str(T/'extension')]
    import run_endpoint_support as r257
    import run_r258 as r258
    import run_r259 as r259
    rng=np.random.default_rng(257)
    for k in range(500):
        a=rng.integers(-10,11,size=(7,6)).astype(float) if k%2==0 else rng.normal(size=(7,6))
        x=pd.DataFrame(a,columns=['y_i','y_j','n_i','n_j','e_i','e_j']);x['group']=[0,0,0,1,1,2,2];r257.calculate(x)
    subprocess.run([sys.executable,str(T/'analysis'/'verify_exact.py')],check=True)
    r259.old=r258
    n=r259.synthetic();assert n==16940,n
    q=json.loads((T/'analysis'/'results'/'exact_QA.json').read_text())
    print(json.dumps(dict(status='PASS',R257_synthetic_cases=500,R258=q,R259_synthetic_flags=n,scope='Synthetic mathematics only; no empirical input or model refit.'),indent=2))
