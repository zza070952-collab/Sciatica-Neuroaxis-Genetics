#!/usr/bin/env bash
# Run with bash from the project extension, never from the old production output directories.
set -euo pipefail
cd "$(dirname "$0")/.."
test -e ../../results/phase3_final/03_magma/gene_results.tsv
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=2
py="${A1_PYTHON:-python3}"
# Production reuses the verified source that was mirrored from NIH (server DNS could not resolve
# the publisher). This fetch is performed only if the stored public workbook is absent.
if ! test -s work/A1_Stanaway.xlsx; then
  wget --timeout=12 --tries=2 -O work/A1_Stanaway.xlsx https://pmc-oa-opendata.s3.amazonaws.com/PMC11814113.1/41467_2024_55326_MOESM3_ESM.xlsx
fi
echo '30405a8a417b794a16fc3cf2b2f30bd0414a326692c9f907698bcb97c36fa6ca  work/A1_Stanaway.xlsx' | sha256sum -c -
"$py" scripts/A1_locus.py
if ! test -s results/locus/A1_dbSNP_placements.tsv; then
  "$py" scripts/A1_dbsnp.py .
fi
"$py" scripts/A1_finalize.py
"$py" scripts/A1_source_audit.py
