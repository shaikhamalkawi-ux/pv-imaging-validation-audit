#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
p="${1:-inputs/32b_PV_R256_SIM1B_ConditionalPhysicsClosure.zip}"
o="${2:-replayed_results}"
mkdir -p "$o"
python code/extract_network.py "$p" "$o"
python code/independent_network.py "$o/network_parameters.json" "$p" "$o"
python code/verify_extension.py "$o/network_parameters.json" "$p" "$o"
