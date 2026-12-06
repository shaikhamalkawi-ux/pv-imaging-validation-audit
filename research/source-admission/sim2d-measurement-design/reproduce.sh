#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
PARENT="${1:-inputs/32b_PV_R256_GATE_SIM2C_FullCircuit_ConditionalSpatialSensitivity.zip}"
OUT="${2:-reproduced_results}"
python code/measure.py "$PARENT" "$OUT"
python code/analyze.py "$OUT"
python code/verify.py "$OUT"
