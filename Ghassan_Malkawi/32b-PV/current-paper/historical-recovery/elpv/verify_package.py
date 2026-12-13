from pathlib import Path
import hashlib
p=Path(__file__).resolve().parent
expected={}
for line in (p/'SHA256SUMS.txt').read_text().splitlines():
 h,n=line.split('  ',1);expected[n]=h
actual={str(x.relative_to(p)):hashlib.sha256(x.read_bytes()).hexdigest() for x in p.rglob('*') if x.is_file() and x.name!='SHA256SUMS.txt' and '__pycache__' not in x.parts}
assert expected==actual, 'Manifest mismatch'
print('PASS',len(expected),'files')
