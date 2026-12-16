#!/bin/bash
# run_train_extra.sh - extends the learning-rate grid upwards (3e-4 and 1e-3), with and without K-Glu EPSC windows,
# then scores each model on the validation windows. Same settings as run_train_grid.sh. ~20-25 min on an M1 CPU.
#   bash "<...>/analysis/TL/scripts/run_train_extra.sh"
set -u
cd "$(dirname "$0")/.."
PY="$HOME/miniml_env_tf/bin/python"; REF="tl_dataset/base_model_reference.npz"
export TF_CPP_MIN_LOG_LEVEL=2
mkdir -p logs results models
for LR in 3e-4 1e-3; do
  for KG in "" "--kglu"; do
    NAME="lr${LR}${KG:+_kglu}"
    echo "$(date) training $NAME" | tee -a logs/grid.log
    $PY scripts/03_train_tl.py --name "$NAME" --lr $LR $KG --ref $REF > "logs/train_${NAME}.log" 2>&1
    $PY scripts/04_eval_windows.py --model "$NAME" --split validation > "logs/eval_${NAME}_validation.log" 2>&1
    tail -n 3 "logs/eval_${NAME}_validation.log" >> logs/grid.log
  done
done
echo "$(date) extra grid finished" | tee -a logs/grid.log
