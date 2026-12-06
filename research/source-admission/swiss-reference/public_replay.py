"""Swiss source-record sensitivity gate. Python standard library only.
Usage: python public_replay.py /path/to/Shared_data_results.zip
Source DOI 10.5281/zenodo.14524159 (CC BY 4.0). No image/measurement redistribution.
This is not a physical-identity-resolved, longitudinal or EL-utility experiment.
"""
import hashlib, io, itertools, json, sys, zipfile
from collections import Counter
from fractions import Fraction as Q
from pathlib import Path
from xml.etree import ElementTree as ET

p = Path(sys.argv[1])
assert hashlib.sha256(p.read_bytes()).hexdigest() == 'bd52d582192a642c91fb1f388e230f2d8f207d2fc5ac8f90e2c9829210205ead'
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    raw = z.read('Module degradation results/Indoor_module_degradation_results.xlsx')
assert hashlib.sha256(raw).hexdigest() == 'b2128c97d0f17611ac947d1d914bc0b62e5660cd1d2e9852cb384d59ced00437'
ns = {'s':'http://schemas.openxmlformats.org/spreadsheetml/2006/main'}
with zipfile.ZipFile(io.BytesIO(raw)) as z:
    wb = ET.fromstring(z.read('xl/workbook.xml'))
    assert wb.find('s:sheets/s:sheet', ns).get('name') == 'PM'
    strings = [''.join(t.text or '' for t in e.findall('.//s:t', ns)) for e in ET.fromstring(z.read('xl/sharedStrings.xml'))]
    cells = {}
    for c in ET.fromstring(z.read('xl/worksheets/sheet1.xml')).findall('.//s:sheetData/s:row/s:c', ns):
        v = c.find('s:v', ns)
        if v is not None and v.text is not None:
            cells[c.get('r')] = strings[int(v.text)] if c.get('t') == 's' else Q(v.text) if c.get('t','n') == 'n' else v.text
records = {}
for r in range(1,67):
    model = cells.get(f'B{r}', '')
    if not isinstance(model,str) or not model.startswith('DATASHEET ('):
        continue
    assert [cells.get(f'B{r+j}') for j in (1,2,3)] == ['Pmax','Voc','Isc']
    for n,m in zip('CDEFGH','MNOPQR'):
        ident = cells.get(f'{n}{r}')
        if ident is None:
            continue
        assert ident == cells.get(f'{m}{r}') and ident not in records
        records[ident] = (model, [cells.get(f'{n}{r+j}') for j in (3,2,1)], [cells[f'{m}{r+j}'] for j in (3,2,1)])

def classify_ratios(i,v,t):
    if t <= 1:
        return '0'
    x = {'I':i,'V':v,'FF':t/(i*v)}
    return '|'.join(k for k in x if x[k] == max(x.values()))

def classify(a,b):
    return classify_ratios(*(x/y for x,y in zip(a,b)))

refs = [v[2] for k,v in records.items() if '/C/' in k]
primary = [v for k,v in records.items() if '/A/' in k or '/B/' in k]
extra = [v for k,v in records.items() if '/F/' in k]
assert (len(records),len(refs),len(primary),len(extra)) == (32,6,12,4)
assert all(v[0] == 'DATASHEET (Siemens M55)' for v in primary+extra)
sets = [{classify(a,v[2]) for a in refs} for v in primary+extra]
nom = [classify(v[1],v[2]) for v in primary]
counts = []
for a,b in itertools.combinations(refs,2):
    stable = sum(classify(a,v[2]) == classify(b,v[2]) for v in primary+extra)
    different = sum(classify(a,v[2]) != n and classify(b,v[2]) != n for v,n in zip(primary,nom))
    geom = sum(classify_ratios(*(x*y/(z*z) for x,y,z in zip(a,b,v[2]))) != n for v,n in zip(primary,nom))
    counts.append((stable,different,geom))
result = {'PM_records':len(records),'reference_labelled_records':len(refs),'paper_reference_modules':2,'nominal_comparisons':len(primary),'measured_reference_comparisons':len(refs)*len(sets),'nominal_label_counts':dict(Counter(nom)),'stable_all':sum(len(s)==1 for s in sets),'stable_primary':sum(len(s)==1 for s in sets[:len(primary)]),'all_reference_labels_disagree_primary':sum(n not in s for n,s in zip(nom,sets)),'two_reference_subsets':len(counts),'stable_target_range':[min(c[0] for c in counts),max(c[0] for c in counts)],'all_pairs_disagree_range':[min(c[1] for c in counts),max(c[1] for c in counts)],'geometric_mean_disagree_range':[min(c[2] for c in counts),max(c[2] for c in counts)],'status':'KEEP_LIMITED workbook record sensitivity; HOLD paper/workbook identity reconciliation and matched-state EL validation'}
assert (result['stable_all'],result['stable_primary'],result['all_reference_labels_disagree_primary']) == (15,12,2)
assert result['all_pairs_disagree_range'] == result['geometric_mean_disagree_range'] == [2,2]
print(json.dumps(result,indent=2))
