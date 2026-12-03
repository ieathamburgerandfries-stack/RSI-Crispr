#!/usr/bin/env bash
# eSpCas9-specific hyperparameter search for FACER (see sgrna/tuning/tune_espcas9.py), start to finish, resumable.
# Re-running after an interruption continues where it stopped (stage 1 and 2 skip finished draws).
# Keeps the Mac awake (caffeinate) and logs to results/tune_esp.log.
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
LOG=results/tune_esp.log
run() { echo "=== $(date '+%F %T')  $*" | tee -a "$LOG"; caffeinate -i bash ./run_ext.sh sgrna.tuning.tune_espcas9 "$@" 2>&1 | tee -a "$LOG"; }
test -f ../../results/preds_final_espcas9_crisprhal.csv || { echo "missing ../../results/preds_final_espcas9_crisprhal.csv: run vs_crisprhal --condition hal-espcas9 first" >&2; exit 1; }
run --stage 1
run --stage 2 --confirm
run --final
echo "=== done $(date '+%F %T'): results/tune_esp_confirm.csv and results/vs_crisprhal_espcas9_retuned.csv" | tee -a "$LOG"
