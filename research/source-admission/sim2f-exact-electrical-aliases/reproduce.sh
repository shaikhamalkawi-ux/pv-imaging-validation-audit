#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "$0")" && pwd)"
archive="${1:-$root/inputs/02_pvlib_CEC.zip}"
out="${2:-$root/replay_output}"
[[ ! -e "$out" ]] || { echo 'Choose a fresh output directory'; exit 1; }
tmp="$(mktemp -d)"; trap 'rm -rf "$tmp"' EXIT
python - "$archive" "$tmp" <<'PY'
import sys,hashlib,zipfile,io
from pathlib import Path
archive=Path(sys.argv[1]);dest=Path(sys.argv[2]);assert hashlib.sha256(archive.read_bytes()).hexdigest()=='1f5048484b2839579d1097504a9cef671ce16dc0eb8ed9778dc125abcfd2d0a4'
with zipfile.ZipFile(archive) as z:
    assert z.testzip() is None
    wheel=z.read('software_source/pvlib-0.15.0-py3-none-any.whl')
assert hashlib.sha256(wheel).hexdigest()=='d40aed5188b75e2ac21299af506a91ea1fac013d837caa73e20e27dd49239c5a'
with zipfile.ZipFile(io.BytesIO(wheel)) as w:w.extractall(dest/'module')
PY
export PYTHONPATH="$tmp/module${PYTHONPATH:+:$PYTHONPATH}" OPENBLAS_NUM_THREADS=1
python "$root/code/run.py" "$out"
python "$root/code/verify.py" "$out"
