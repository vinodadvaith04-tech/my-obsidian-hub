#!/bin/bash
# run_round1.sh - event-level evaluation + hard-negative mining round 1 (about 1-1.5 h on an M1 CPU).
#  1. event-level detection on ALL validation audit windows: original model and lr1e-3 (current best window-level model)
#  2. mine false detections of lr1e-3 on the TRAIN audit windows (07)
#  3. retrain lr1e-3 and lr3e-4 with the mined hard negatives (03 --mined), score validation windows (04)
#  4. event-level detection for the new models, then summarise everything (06)
# Logs: analysis/TL/logs/round1_*.log   Results: results/event_level_validation*.csv
#   bash "<...>/analysis/TL/scripts/run_round1.sh"
set -u
cd "$(dirname "$0")/.."
PY="$HOME/miniml_env_tf/bin/python"; REF="tl_dataset/base_model_reference.npz"
export TF_CPP_MIN_LOG_LEVEL=2
mkdir -p logs results models
step () { echo "$(date) $1" | tee -a logs/grid.log; }
step "round1: event-level detection, original + lr1e-3 (validation)"
$PY scripts/05_eval_detection.py --model base lr1e-3 --split validation > logs/round1_05_a.log 2>&1
$PY scripts/06_summarise.py --models base lr1e-3 --split validation > logs/round1_06_a.log 2>&1
step "round1: mining false detections of lr1e-3 on train windows"
$PY scripts/07_mine_hard_negatives.py --model lr1e-3 --round 1 > logs/round1_07.log 2>&1
for LR in 1e-3 3e-4; do
  NAME="lr${LR}_mined1"
  step "round1: training $NAME"
  $PY scripts/03_train_tl.py --name "$NAME" --lr $LR --mined mined_round1 --ref $REF > "logs/train_${NAME}.log" 2>&1
  $PY scripts/04_eval_windows.py --model "$NAME" --split validation > "logs/eval_${NAME}_validation.log" 2>&1
done
step "round1: event-level detection, new models (validation)"
$PY scripts/05_eval_detection.py --model lr1e-3_mined1 lr3e-4_mined1 --split validation > logs/round1_05_b.log 2>&1
$PY scripts/06_summarise.py --models base lr1e-3 lr1e-3_mined1 lr3e-4_mined1 --split validation > logs/round1_06_b.log 2>&1
step "round1 finished"
