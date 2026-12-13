#!/usr/bin/env python3
"""Extract original O5 selection AST, omit model fitting; regenerate deterministic
training memberships separately from the already executed complete fit replay.
No archived source is edited. The selection prefix and PRNG are original code.
"""
import argparse, ast, json, hashlib
from pathlib import Path
import numpy as np

def main():
 p=argparse.ArgumentParser();p.add_argument('script',type=Path);p.add_argument('inputs',type=Path);p.add_argument('ledger',type=Path);a=p.parse_args()
 script=a.script.resolve();tree=ast.parse(script.read_text(),filename=str(script));run=next(n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=='run')
 seedloop=next(n for n in run.body if isinstance(n,ast.For) and isinstance(n.target,ast.Name) and n.target.id=='seed')
 regime_loop=next(n for n in seedloop.body if isinstance(n,ast.For) and isinstance(n.target,ast.Tuple) and [t.id for t in n.target.elts]==['regime','draws'])
 fit_loop=next(n for n in regime_loop.body if isinstance(n,ast.For) and isinstance(n.target,ast.Tuple) and [t.id for t in n.target.elts]==['rep','ii'])
 assert isinstance(fit_loop.body[0],ast.Assign) and fit_loop.body[0].targets[0].id=='predictors'
 fit_loop.body=ast.parse('record_roster(seed,regime,rep,ii,te,tr,cohort)').body
 regime_loop.body=[fit_loop];seedloop.body=seedloop.body[:seedloop.body.index(regime_loop)+1];run.body=run.body[:run.body.index(seedloop)+1]
 entries=[];seen=set()
 def record_roster(seed,regime,rep,ii,te,tr,cohort):
  src=cohort.source_csv_0_based_row.to_numpy(int);t,e,f=map(lambda v:set(map(int,v)),(ii,te,tr));assert t<=f and not t&e and f|e==set(range(461));assert len(t)==len(ii) and len(e)==len(te)
  key=(int(seed),regime,int(rep));assert key not in seen;seen.add(key)
  obj=dict(experiment='O5',seed=int(seed),arm=regime,replicate=int(rep),n_train=len(t),n_test=len(e),n_deleted=len(f-t),train_source_rows=sorted(map(int,src[list(t)])),test_source_rows=sorted(map(int,src[list(e)])),deleted_source_rows=sorted(map(int,src[list(f-t)])))
  obj['roster_sha256']=hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':')).encode()).hexdigest();entries.append(obj)
 tree.body=[n for n in tree.body if not isinstance(n,ast.If) or n.lineno<run.lineno];ast.fix_missing_locations(tree)
 env={'__name__':'roster_selection_only','__file__':str(script),'record_roster':record_roster};exec(compile(tree,str(script),'exec'),env);env['run'](a.inputs,Path('.'))
 assert len(entries)==2170; a.ledger.parent.mkdir(parents=True,exist_ok=True);a.ledger.write_text(''.join(json.dumps(x,separators=(',',':'),sort_keys=True)+'\n' for x in entries)); print('O5_SELECTION_ONLY_ROSTER_PASS',len(entries))
if __name__=='__main__':main()
