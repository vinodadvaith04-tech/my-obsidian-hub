#!/usr/bin/env python3
"""04_eval_windows.py - window-level scoring of a model (or the original model) on train/validation/test windows.

Reports loss, accuracy, AUC, and recall/false-positive rate at a threshold, by event type, found/missed by miniML,
rise-time bin, amplitude bin and neighbour distance. This is the classifier level only (a window is an event or not);
the event-level numbers (recall/precision vs the audit) come from 05_eval_detection.py.
The test split is refused until the configuration is frozen (00_tl_config.json "frozen": true).

RUN  ~/miniml_env_tf/bin/python scripts/04_eval_windows.py --model base --split validation
     ~/miniml_env_tf/bin/python scripts/04_eval_windows.py --model lr1e-5 --split validation --threshold 0.5
OUTPUT results/windows_<model>_<split>.csv (+ printed table); results/windows_<model>_<split>_sweep.csv
"""
import sys, argparse
from pathlib import Path
import numpy as np, pandas as pd, h5py
sys.path.insert(0, str(Path(__file__).resolve().parent))
import tl_common as C, tl_model as TM

ap = argparse.ArgumentParser()
ap.add_argument("--model", required=True, help="'base' (original published model) or a folder name under models/")
ap.add_argument("--split", default="validation", choices=["train", "validation", "test"])
ap.add_argument("--threshold", type=float, default=0.5); ap.add_argument("--base-model", default=None)
ap.add_argument("--ref", default=None); a = ap.parse_args()
root = C.find_root(); cfg = C.load_config(root)
if a.split == "test" and not cfg["frozen"]:
    sys.exit("Refusing to score the test split: set \"frozen\": true in 00_tl_config.json after all choices are made.")
import tensorflow as tf, keras
ds = root / cfg["paths"]["dataset_dir"]; res = root / cfg["paths"]["results_dir"]; res.mkdir(exist_ok=True, parents=True)
M = pd.read_csv(ds / "manifest.csv").merge(pd.read_csv(ds / "splits.csv")[["window_id", "split"]], on="window_id")
idx = M.index[M.split == a.split].to_numpy()
with h5py.File(ds / "windows.h5", "r") as h: X = h["events"][idx]
M = M.loc[idx].reset_index(drop=True); x = TM.prepare(X); y = M.label.values
if a.model == "base":
    model = TM.load_base(a.base_model or cfg["paths"]["base_model_abs"])
    if a.ref: print("base vs original max diff:", TM.verify_base(model, a.ref))
else:
    model = keras.models.load_model(root / cfg["paths"]["models_dir"] / a.model / "model.keras", compile=False)
p = model.predict(x, batch_size=512, verbose=0).ravel()
eps = 1e-7; loss = float(-np.mean(y * np.log(p + eps) + (1 - y) * np.log(1 - p + eps)))
print(f"[{a.model} | {a.split}] n={len(y)} loss={loss:.4f} acc={np.mean((p>=a.threshold)==y):.3f} AUC={TM.auc_score(y,p):.4f}")
M["p"] = p; M["hit"] = p >= a.threshold
M["rise_bin"] = pd.cut(M.rise_ms, [0, 1, 2, 4, 100], labels=["<1 ms", "1-2 ms", "2-4 ms", ">4 ms"])
M["amp_bin"] = pd.cut(M.amp_pA, [0, 10, 20, 40, 1e5], labels=["<10 pA", "10-20", "20-40", ">40 pA"])
M["nb"] = np.where(M.neighbour_ms < 40, "neighbour <40 ms", "isolated")
rows = []
def add(group, name, d):
    if len(d): rows.append(dict(group=group, level=name, n=len(d), recall=d.hit.mean(), mean_output=d.p.mean()))
pos = M[M.label == 1]
add("all events", "all", pos)
for k, d in pos.groupby("event_type"): add("event type", k, d)
for k, d in pos.groupby("found_by_miniML"): add("original miniML", "found" if k else "MISSED", d)
for k, d in pos.groupby("rise_bin", observed=True): add("rise time", k, d)
for k, d in pos.groupby("amp_bin", observed=True): add("amplitude", k, d)
for k, d in pos.groupby("nb"): add("neighbours", k, d)
for k, d in M[M.label == 0].groupby("class_type"): rows.append(dict(group="negatives (false-positive rate)", level=k, n=len(d), recall=d.hit.mean(), mean_output=d.p.mean()))
T = pd.DataFrame(rows).rename(columns={"recall": "fraction_scored_as_event"}); T.round(3).to_csv(res / f"windows_{a.model}_{a.split}.csv", index=False)
print(T.round(3).to_string(index=False))
sw = pd.DataFrame([dict(threshold=t, recall=float((p[y == 1] >= t).mean()), false_positive_rate=float((p[y == 0] >= t).mean())) for t in np.arange(0.05, 1.0, 0.05)])
sw.round(3).to_csv(res / f"windows_{a.model}_{a.split}_sweep.csv", index=False)
