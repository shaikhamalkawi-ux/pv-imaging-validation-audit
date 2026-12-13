from pathlib import Path
from hashlib import sha256
p=Path(__file__).resolve().parent
rows=(p/'SHA256SUMS.txt').read_text().splitlines()
for line in rows:
    h,n=line.split('  ',1)
    assert sha256((p/n).read_bytes()).hexdigest()==h,n
print(f'{len(rows)} public payload SHA-256 checks PASS')
