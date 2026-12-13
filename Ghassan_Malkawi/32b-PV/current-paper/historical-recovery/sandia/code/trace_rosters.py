#!/usr/bin/env python3
"""Run an archived script without editing its bytes; trace the actual fit roster.
This is regenerated deterministic membership, not recovery of a contemporaneous roster file.
"""
import argparse,sys,runpy,json,hashlib,os
from pathlib import Path
import numpy as np

def main():
 p=argparse.ArgumentParser();p.add_argument('kind',choices=['R53','R173','O5','R181','R182']);p.add_argument('script',type=Path);p.add_argument('ledger',type=Path);p.add_argument('args',nargs=argparse.REMAINDER);a=p.parse_args();script=a.script.resolve(); expected={
 'R53':('m=mod.ridge_metadata',None), 'R173':('pred=fit(train,model)', 'image'), 'O5':('predictors={',None),'R181':('pred={',None),'R182':('pimage=frozen[',None)}
 needle,only=expected[a.kind]; lines=[i for i,x in enumerate(script.read_text().splitlines(),1) if x.strip().startswith(needle)];assert len(lines)==1,(a.kind,lines);line=lines[0]
 entries=[];seen=set(); a.ledger.parent.mkdir(parents=True,exist_ok=True)
 def localtrace(frame,event,arg):
  if event!='line' or frame.f_lineno!=line:return localtrace
  q=frame.f_locals; k=a.kind
  if only and q.get('model')!=only:return localtrace
  if k=='R53':d=q['D']; tr=q['tr']; te=q['te'];full=tr;arm=q['kind'];rep=-1
  elif k=='R173':d=q['df'];tr=q['train'];te=q['te'];full=q['tr'];arm=q['regime'];rep=q['rep']
  elif k=='O5':d=q['cohort'];tr=q['ii'];te=q['te'];full=q['tr'];arm=q['regime'];rep=q['rep']
  elif k=='R181':d=q['m'];tr=q['train'];te=q['te'];full=q['tr'];arm='exact_family_stage';rep=q['repeat']
  else:d=q['m'];tr=q['train'];te=q['te'];full=q['tr'];arm=q['arm'];rep=-1
  src=d.source_csv_0_based_row.to_numpy(int); t=set(map(int,tr)); e=set(map(int,te)); f=set(map(int,full)); assert t<=f and not t&e and f|e==set(range(461));assert len(t)==len(tr) and len(e)==len(te)
  seed=int(q['seed']);key=(k,seed,arm,int(rep));assert key not in seen;seen.add(key)
  obj=dict(experiment=k,seed=seed,arm=arm,replicate=int(rep),n_train=len(t),n_test=len(e),n_deleted=len(f-t),train_source_rows=sorted(map(int,src[list(t)])),test_source_rows=sorted(map(int,src[list(e)])),deleted_source_rows=sorted(map(int,src[list(f-t)])))
  obj['roster_sha256']=hashlib.sha256(json.dumps(obj,sort_keys=True,separators=(',',':')).encode()).hexdigest();entries.append(obj)
  return localtrace
 def globaltrace(frame,event,arg):
  if event=='call' and frame.f_code.co_filename==str(script):return localtrace
  return None
 old=sys.argv; sys.argv=[str(script)]+(a.args[1:] if a.args[:1]==['--'] else a.args);sys.path.insert(0,str(script.parent));sys.settrace(globaltrace)
 try:runpy.run_path(str(script),run_name='__main__')
 finally:sys.settrace(None);sys.argv=old
 counts={'R53':200,'R173':1200,'O5':2170,'R181':380,'R182':416};assert len(entries)==counts[a.kind],(a.kind,len(entries));a.ledger.write_text(''.join(json.dumps(x,separators=(',',':'),sort_keys=True)+'\n' for x in entries));print('ROSTER_TRACE_PASS',a.kind,len(entries),flush=True)
if __name__=='__main__':main()
