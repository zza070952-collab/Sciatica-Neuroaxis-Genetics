#!/bin/bash
set -eu
P=$(realpath "${1:?project root}"); E=$(realpath "${2:?isolated extension dir}")
case "$E" in "$P"/results/JTM_TXNL1_DRG_extension_*) ;; *) echo 'Refusing non-isolated output'; exit 3;; esac
R_A2=${R_A2:-Rscript}
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2 MKL_NUM_THREADS=2
for module in susie fusion effects provenance interpret;do
  stamp=$(date -u +%Y%m%dT%H%M%SZ); log="$E/logs/A2_${module}_${stamp}.log"
  if [[ "$module" = provenance ]];then cmd=(python3 "$E/scripts/A2_provenance.py" "$P" "$E");elif [[ "$module" = interpret ]];then cmd=(python3 "$E/scripts/A2_interpret.py" "$E");else cmd=("$R_A2" "$E/scripts/A2_${module}.R" "$P" "$E");fi
  printf 'START_UTC=%s\nCOMMAND=' "$stamp" >"$log";printf '%q ' "${cmd[@]}" >>"$log";printf '\n' >>"$log"
  code=0;"${cmd[@]}" >>"$log" 2>&1 || code=$?
  printf 'END_UTC=%s\nEXIT_CODE=%s\n' "$(date -u +%FT%TZ)" "$code" >>"$log"
  printf '%s %s %s\n' "$module" "$code" "$log"; [[ $code -eq 0 ]] || exit "$code"
done
