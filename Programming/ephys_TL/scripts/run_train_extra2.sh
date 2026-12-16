#!/bin/bash
# run_train_extra2.sh - (a) lr 3e-3 with/without K-Glu, to bracket the optimum (1e-3 was best so far, at the top edge);
# (b) two extra seeds of lr 1e-3, to see how much validation numbers move from run to run (training noise).
# Same settings otherwise. ~20-25 min on an M1 CPU.   bash "<...>/analysis/TL/scripts/run_train_extra2.sh"
set -u
cd "$(dirname "$0")/.."
PY="$HOME/miniml_env_tf/bin/python"; REF="tl_dataset/base_model_reference.npz"
export TF_CPP_MIN_LOG_LEVEL=2
mkdir -p logs results models
run () {  # name lr seed [--kglu]
  NAME=$1; LR=$2; SEED=$3; KG=${4:-}
  echo "$(date) training $NAME" | tee -a logs/grid.log
  $PY scripts/03_train_tl.py --name "$NAME" --lr $LR --seed $SEED $KG --ref $REF > "logs/train_${NAME}.log" 2>&1
  $PY scripts/04_eval_windows.py --model "$NAME" --split validation > "logs/eval_${NAME}_validation.log" 2>&1
  tail -n 3 "logs/eval_${NAME}_validation.log" >> logs/grid.log
}
run lr3e-3 3e-3 1234
run lr3e-3_kglu 3e-3 1234 --kglu
run lr1e-3_seed2 1e-3 2 
run lr1e-3_seed3 1e-3 3
echo "$(date) extra2 finished" | tee -a logs/grid.log
