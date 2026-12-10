#!/usr/bin/env bash
set -euo pipefail
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
c=@CONDA_ROOT@/envs/hscr_cnmf_2026/bin/cnmf
export LD_LIBRARY_PATH=@CONDA_ROOT@/envs/hscr_cnmf_2026/lib
date -u; "$c" prepare --name adult --output-dir work/cnmf -c work/counts.h5ad -k 10 15 20 25 30 -n 50 --seed 20261210 --numgenes 2000 --densify
"$c" factorize --name adult --output-dir work/cnmf --total-workers 2 --worker-index 0 > logs/cnmf_worker0.log 2>&1 & pid=$!
"$c" factorize --name adult --output-dir work/cnmf --total-workers 2 --worker-index 1 > logs/cnmf_worker1.log 2>&1 & pid2=$!
wait "$pid";wait "$pid2"
"$c" combine --name adult --output-dir work/cnmf
for k in 10 15 20 25 30;do
   "$c" consensus --name adult --output-dir work/cnmf --components "$k" --local-density-threshold 0.1 --local-neighborhood-size 0.30 >"logs/consensus_${k}.log" 2>&1 || echo "consensus failed k=$k"
done
date -u
