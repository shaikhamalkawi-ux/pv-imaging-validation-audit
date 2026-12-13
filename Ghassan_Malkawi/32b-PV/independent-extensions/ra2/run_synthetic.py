"""Run the original RA-2 synthetic verification without the controlled parent."""
import importlib.util, pathlib, json
p=pathlib.Path(__file__).resolve().parent
s=importlib.util.spec_from_file_location('ra2',p/'code/run.py');m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
a,_=m.pair_synthetic(); b,_,_=m.graph_synthetic()
assert a==json.loads((p/'results/run/pair_QA.json').read_text());assert b==json.loads((p/'results/run/graph_QA.json').read_text())
print('RA-2 synthetic replay PASS')
