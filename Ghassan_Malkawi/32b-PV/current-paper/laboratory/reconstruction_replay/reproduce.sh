#!/usr/bin/env bash
set -euo pipefail
# Usage: bash reconstruction_replay/reproduce.sh /path/to/Infinity_wp3.db /path/to/new/output
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
DB="$(realpath "$1")"
OUT="$(realpath -m "$2")"
mkdir -p "$OUT"
WORK=$(mktemp -d)
trap 'rm -rf "$WORK"' EXIT
python - "$ROOT" "$WORK" <<'PY2'
import sys,zipfile,pathlib,hashlib,io
root=pathlib.Path(sys.argv[1]);work=pathlib.Path(sys.argv[2]);run=work/'run'
p=root/'calculation_evidence/32b_PV_R256_INFINITY_I4_RawReplayReviewed_20261211.zip'
assert hashlib.sha256(p.read_bytes()).hexdigest()=='9b1545545967f3c41be6aa15229cbedda9c526d7e2f3e4c655d6fbd0939780a7'
with zipfile.ZipFile(p) as z:b=z.read('completed_Colab_run.zip')
assert hashlib.sha256(b).hexdigest()=='479dc7c866e3bb8452be990ff419b8cabf61efefa0f22d7779a8c3f0ff10afbb'
with zipfile.ZipFile(io.BytesIO(b)) as z:z.extractall(run)
with zipfile.ZipFile(run/'I2.zip') as z:z.extractall(run/'I2')
PY2
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python "$ROOT/reconstruction_replay/refit_input_sensitivity.py" --run "$WORK/run" --db "$DB" --out "$OUT/input_path_sensitivity"
for rep in full_raw center80_raw full_normalized; do
 python "$ROOT/reconstruction_replay/replay_full_representation.py" --run "$WORK/run" --db "$DB" --out "$OUT/full_replay" --rep "$rep"
done
