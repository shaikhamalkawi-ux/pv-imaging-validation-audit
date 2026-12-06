#!/usr/bin/env bash
set -euo pipefail
A="$(realpath "$1")"; O="$(realpath -m "$2")"
ROOT="$(cd "$(dirname "$0")" && pwd)"
if [[ -e "$O" && -n "$(ls -A "$O" 2>/dev/null)" ]]; then echo 'Output directory must be empty' >&2; exit 1; fi
mkdir -p "$O"
TMP="$(mktemp -d)"; trap 'rm -rf "$TMP"' EXIT
python - "$A" "$TMP" <<'PY'
import sys,zipfile,hashlib
from pathlib import Path
p=Path(sys.argv[1]);t=Path(sys.argv[2])
assert hashlib.sha256(p.read_bytes()).hexdigest()=='1f5048484b2839579d1097504a9cef671ce16dc0eb8ed9778dc125abcfd2d0a4'
with zipfile.ZipFile(p) as z:
    assert z.testzip() is None
    b=z.read('software_source/pvlib-0.15.0-py3-none-any.whl')
assert hashlib.sha256(b).hexdigest()=='d40aed5188b75e2ac21299af506a91ea1fac013d837caa73e20e27dd49239c5a'
(t/'pvlib-0.15.0-py3-none-any.whl').write_bytes(b)
PY
python -m pip install --no-index --no-deps --target "$TMP/packages" "$TMP/pvlib-0.15.0-py3-none-any.whl"
PYTHONPATH="$TMP/packages${PYTHONPATH:+:$PYTHONPATH}" OPENBLAS_NUM_THREADS=1 python "$ROOT/code/run.py" "$A" "$O"
