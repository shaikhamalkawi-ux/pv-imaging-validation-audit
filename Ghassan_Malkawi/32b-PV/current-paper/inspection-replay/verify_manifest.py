from pathlib import Path
import hashlib
p=Path(__file__).resolve().parent
lines=(p/'SHA256SUMS.txt').read_text().splitlines()
for line in lines:
 h,n=line.split('  ',1);q=p/n;assert q.is_file() and hashlib.sha256(q.read_bytes()).hexdigest()==h,n
print(f'Manifest PASS {len(lines)}/{len(lines)}')
