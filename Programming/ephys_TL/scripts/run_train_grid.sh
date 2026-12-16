#!/bin/bash
# run_train_grid.sh - baseline scoring + the six training runs + validation scoring, one after the other.
# Run from anywhere:  bash "<...>/analysis/TL/scripts/run_train_grid.sh"
# Needs the TensorFlow env (~/miniml_env_tf). Logs go to analysis/TL/logs/. Takes roughly 1 h on an M1 CPU (see 03 timing).
set -u
cd "$(dirname "$0")/.."
PY="$HOME/miniml_env_tf/bin/python"
REF="tl_dataset/base_model_reference.npz"
export TF_CPP_MIN_LOG_LEVEL=2
mkdir -p logs results models
echo "$(date) baseline (original model) on validation" | tee -a logs/grid.log
$PY scripts/04_eval_windows.py --model base --split validation --ref $REF > logs/eval_base_validation.log 2>&1
for LR in 1e-6 1e-5 1e-4; do
  for KG in "" "--kglu"; do
    NAME="lr${LR}${KG:+_kglu}"
    echo "$(date) training $NAME" | tee -a logs/grid.log
    $PY scripts/03_train_tl.py --name "$NAME" --lr $LR $KG --ref $REF > "logs/train_${NAME}.log" 2>&1
    $PY scripts/04_eval_windows.py --model "$NAME" --split validation > "logs/eval_${NAME}_validation.log" 2>&1
    tail -n 3 "logs/eval_${NAME}_validation.log" >> logs/grid.log
  done
done
echo "$(date) finished" | tee -a logs/grid.log
