#!/usr/bin/env bash
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 NUMBA_NUM_THREADS=1
py=@ATLAS_REFERENCE_ROOT@/06_scDRS/environment/bin/python
"$py" -u scripts/scdrs_atlas.py "${1:-GSE249746}"
