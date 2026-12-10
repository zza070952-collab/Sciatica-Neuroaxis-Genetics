#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 MPLBACKEND=Agg
sp=@CONDA_ROOT@/envs/pops_env/bin/python
export PATH="@CONDA_ROOT@/envs/fusion_twas_r/bin:/usr/bin:/bin"
"$sp" -u full_region.py > full_region_scan.log 2>&1
@CONDA_ROOT@/envs/fusion_twas_r/bin/Rscript models.R . > full_region_models.log 2>&1
"$sp" -u external_fusion.py > full_region_fusion.log 2>&1
PYTHONPATH=ma-focus @SHARED_ENVS@/focus_0.7_bbd0628/bin/python -u focus_run.py > full_region_focus.log 2>&1
