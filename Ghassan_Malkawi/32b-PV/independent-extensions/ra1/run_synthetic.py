"""Run the original RA-1 synthetic verification without controlled source records."""
import importlib.util, pathlib, tempfile, json
p=pathlib.Path(__file__).resolve().parent
s=importlib.util.spec_from_file_location('ra1',p/'code/run.py'); m=importlib.util.module_from_spec(s);s.loader.exec_module(m)
with tempfile.TemporaryDirectory() as d:
    result=m.synthetic(pathlib.Path(d));expected=json.loads((p/'results/run/synthetic_QA.json').read_text())['counts'];assert result==expected
print('RA-1 synthetic replay PASS')
