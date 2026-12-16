#!/usr/bin/env python3
"""03_train_tl.py - transfer learning of miniML (official method: freeze all but the last 4 layers).

Trains on the TRAIN windows of the Cs-gluconate dataset, early-stops on the VALIDATION windows
(val_loss, patience 12, best weights restored). The test split is never loaded here.
Optionally adds K-Glu EPSC backup windows (--kglu), capped at 15 % of the training windows, never in validation/test.

RUN (from analysis/TL, with the TensorFlow env)
  ~/miniml_env_tf/bin/python scripts/03_train_tl.py --name lr1e-5 --lr 1e-5
  ~/miniml_env_tf/bin/python scripts/03_train_tl.py --name lr1e-5_kglu --lr 1e-5 --kglu
  add --max-epochs 2 for a quick timing test
OUTPUT  models/<name>/{model.keras, model.weights.h5, history.csv, train_summary.json}
"""
import sys, json, time, argparse, platform
from pathlib import Path
import numpy as np, pandas as pd, h5py
sys.path.insert(0, str(Path(__file__).resolve().parent))
import tl_common as C, tl_model as TM

ap = argparse.ArgumentParser()
ap.add_argument("--name", required=True); ap.add_argument("--lr", type=float, required=True)
ap.add_argument("--kglu", action="store_true"); ap.add_argument("--max-epochs", type=int, default=None)
ap.add_argument("--seed", type=int, default=None); ap.add_argument("--base-model", default=None)
ap.add_argument("--ref", default=None, help="reference outputs of the original model (npz)")
ap.add_argument("--mined", nargs="*", default=[], help="extra hard-negative sets from 07_mine_hard_negatives.py, e.g. mined_round1")
a = ap.parse_args()

import tensorflow as tf, keras
root = C.find_root(); cfg = C.load_config(root); tr = cfg["training"]
seed = a.seed if a.seed is not None else tr["seed"]
keras.utils.set_random_seed(seed)
ds = root / cfg["paths"]["dataset_dir"]
out = root / cfg["paths"]["models_dir"] / a.name; out.mkdir(parents=True, exist_ok=True)
base = a.base_model or cfg["paths"]["base_model_abs"]

M = pd.read_csv(ds / "manifest.csv").merge(pd.read_csv(ds / "splits.csv")[["window_id", "split"]], on="window_id")
with h5py.File(ds / "windows.h5", "r") as h: X = h["events"][:]
tri, vai = M.index[M.split == "train"].to_numpy(), M.index[M.split == "validation"].to_numpy()
xtr, ytr, xva, yva = X[tri], M.label.values[tri], X[vai], M.label.values[vai]
n_cs = len(tri); n_kg = 0
if a.kglu:
    MK = pd.read_csv(ds / "kglu" / "manifest.csv")
    with h5py.File(ds / "kglu" / "windows.h5", "r") as h: XK = h["events"][:]
    cap = int(round(0.15 / 0.85 * n_cs)); rng = np.random.default_rng(seed); pick = []
    for lab in (1, 0):   # half positives, half negatives, cells interleaved so many cells contribute
        groups = [rng.permutation(g.index.to_numpy()) for _, g in MK[MK.label == lab].groupby("cell")]
        order = [i for tup in zip(*[list(g) + [None] * (max(map(len, groups)) - len(g)) for g in groups]) for i in tup if i is not None]
        pick += order[: cap // 2]
    pick = np.array(sorted(pick)); n_kg = len(pick)
    xtr = np.concatenate([xtr, XK[pick]]); ytr = np.concatenate([ytr, MK.label.values[pick]])
    print(f"K-Glu EPSC backup: {n_kg} windows from {MK.loc[pick, 'cell'].nunique()} cells ({n_kg/(n_cs+n_kg):.1%} of training)")
n_mined = 0
for mname in a.mined:
    with h5py.File(ds / f"{mname}.h5", "r") as h: XM = h["events"][:]
    xtr = np.concatenate([xtr, XM]); ytr = np.concatenate([ytr, np.zeros(len(XM), dtype=ytr.dtype)]); n_mined += len(XM)
    print(f"mined hard negatives {mname}: {len(XM)} windows added (label 0)")
xtr, xva = TM.prepare(xtr), TM.prepare(xva)
print(f"train {len(xtr)} (Cs {n_cs} + K-Glu {n_kg}), validation {len(xva)}; positives {int(ytr.sum())}/{int(yva.sum())}")

model = TM.load_base(base, tr["dropout"])
if a.ref:
    d, ok = TM.verify_base(model, a.ref); print(f"base model vs original: max |diff| = {d:.2e} ({'OK' if ok else 'MISMATCH'})")
    assert ok, "rebuilt base model does not reproduce the original outputs"
w0 = [w.copy() for w in model.get_weights()]
trainable = TM.freeze_all_but_last4(model); TM.compile_model(model, a.lr, tr["epsilon"])
print("trainable layers:", trainable)
class Clock(keras.callbacks.Callback):
    def on_epoch_begin(self, e, logs=None): self.t = time.time()
    def on_epoch_end(self, e, logs=None): logs["sec"] = time.time() - self.t
cb = [keras.callbacks.EarlyStopping(monitor="val_loss", patience=tr["early_stopping"]["patience"], restore_best_weights=True),
      keras.callbacks.CSVLogger(str(out / "history.csv")), Clock()]
t0 = time.time()
hist = model.fit(xtr, ytr, validation_data=(xva, yva), batch_size=tr["batch_size"],
                 epochs=a.max_epochs or tr["epochs"], shuffle=True, callbacks=cb, verbose=2)
secs = time.time() - t0
ev = model.evaluate(xva, yva, verbose=0, return_dict=True)
w1 = model.get_weights()
dw = [float(np.mean(np.abs(b - a_))) for a_, b in zip(w0, w1) if b.size > 1]
rel = [float(np.mean(np.abs(b - a_)) / (np.mean(np.abs(a_)) + 1e-12)) for a_, b in zip(w0, w1) if b.size > 1]
bad = [i for i, (a_, b) in enumerate(zip(w0, w1)) if not np.array_equal(a_, b)]
model.save(out / "model.keras"); model.save_weights(out / "model.weights.h5")
best = int(np.argmin(hist.history["val_loss"])) + 1
summ = dict(name=a.name, lr=a.lr, kglu=a.kglu, n_train_cs=n_cs, n_train_kglu=n_kg, n_train_mined=n_mined, mined=a.mined, n_val=len(xva), seed=seed, epochs_run=len(hist.history["loss"]),
            best_epoch=best, val=ev, train_seconds=secs, sec_per_epoch=float(np.mean(hist.history["sec"])),
            mean_abs_weight_change=dw, mean_relative_weight_change=rel, n_weight_tensors_changed=len(bad),
            base_model=base, tensorflow=tf.__version__, keras=keras.__version__, python=platform.python_version(),
            machine=platform.machine(), config_version=cfg["version"], finished=time.strftime("%Y-%m-%d %H:%M:%S"))
json.dump(summ, open(out / "train_summary.json", "w"), indent=1)
print(json.dumps({k: summ[k] for k in ("epochs_run", "best_epoch", "val", "train_seconds", "sec_per_epoch", "mean_relative_weight_change")}, indent=1))
