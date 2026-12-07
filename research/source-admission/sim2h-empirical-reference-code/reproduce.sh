#!/usr/bin/env bash
set -euo pipefail
if [[ $# != 4 ]]; then echo 'Usage: bash reproduce.sh R254.zip R255.zip GARAJ_SOURCE_DIR NEW_OUTPUT_DIR'; exit 2; fi
BASE=$(cd "$(dirname "$0")" && pwd)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
python "$BASE/code/run.py" --r254 "$1" --r255 "$2" --out "$4"
python "$BASE/code/verify.py" --parent "$1" --source "$3" --result "$4"
