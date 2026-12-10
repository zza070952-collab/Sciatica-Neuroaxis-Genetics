#!/usr/bin/env bash
set -eu
g=@CONDA_ROOT@/envs/gsmap_310
export LD_LIBRARY_PATH="$g/lib" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
"$g/bin/python" -m venv --system-site-packages work/cellex_env
py=work/cellex_env/bin/python
"$py" -m pip install --disable-pip-version-check --timeout 30 --retries 2 'numpy==1.23.5' 'scipy==1.9.3' 'pandas==1.5.3' 'plotnine==0.10.1' 'mizani==0.8.1' 'adjustText==0.8' 'loompy==3.0.8' >logs/cellex_pip.log 2>&1
"$py" -u scripts/cellex.py
