#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
out="${1:-fresh_replay}"
python replay_s7_s9.py --inputs inputs --out "$out"
python verify_displayed.py --root . --out "$out"
for f in results/*; do cmp "$f" "$out/$(basename "$f")"; done
printf 'Byte-identical outputs: '; find results -maxdepth 1 -type f | wc -l
