#!/usr/bin/env bash
# Usage: bash /path/to/this/script project_root fresh_isolated_extension
# Copy this file, the accompanying Python script and the fixed plan into EXT/scripts before running.
set -euo pipefail
ROOT=$(realpath "$1")
EXT=$(realpath "$2")
cd "$EXT"
export OPENBLAS_NUM_THREADS=2 MKL_NUM_THREADS=2 OMP_NUM_THREADS=2 PYTHONDONTWRITEBYTECODE=1
ENV_DIR=${B_CONDA_PREFIX:?supply the DRG conda environment directory}
export LD_LIBRARY_PATH="$ENV_DIR/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
mkdir -p logs
"$ENV_DIR/bin/python" -u scripts/B_DRG_property.py "$ROOT" "$EXT" prepare > logs/B_prepare_reproduction.log 2>&1
"$ENV_DIR/bin/python" -u scripts/B_DRG_property.py "$ROOT" "$EXT" run > logs/B_association_reproduction.log 2>&1
"$ENV_DIR/bin/python" -u scripts/B_validate.py "$ROOT" "$EXT" > logs/B_validation.log 2>&1
"$ENV_DIR/bin/python" -u scripts/B_document_results.py "$ROOT" "$EXT" > logs/B_input_final_check.log 2>&1
