#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
out="${1:-fresh_replay}"
python reconstruct.py --inputs inputs --out "$out"
python budget_replay.py --inputs inputs --out "$out"
python verify_displayed.py --root . --results "$out"
python - "$out" <<'PY'
import hashlib,sys
from pathlib import Path
r=Path('results'); f=Path(sys.argv[1]); names=sorted(p.name for p in r.iterdir() if p.is_file())
assert names==sorted(p.name for p in f.iterdir() if p.is_file())
for n in names:assert (r/n).read_bytes()==(f/n).read_bytes(),n
print('Fresh replay exact output comparisons:',len(names),'/',len(names))
PY
