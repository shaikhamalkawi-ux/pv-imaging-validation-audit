#!/usr/bin/env bash
set -euo pipefail
here="$(cd "$(dirname "$0")" && pwd)"
parent="$(realpath "$1")"
out="$2"
python "$here/code/run.py" "$parent" "$out"
python "$here/code/verify.py" "$parent" "$out"
