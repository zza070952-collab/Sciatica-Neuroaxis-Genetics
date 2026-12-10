#!/usr/bin/env bash
set -eu
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
g=@CONDA_ROOT@/envs/gsmap_310
export LD_LIBRARY_PATH="$g/lib"
"$g/bin/python" -u scripts/sldsc_atlas.py 22 21 20 19 18 17 16 15 14 13 12 11 10 9 8 7 6 5 4 3 2 1
"$g/bin/python" -u scripts/sldsc_atlas.py regress
