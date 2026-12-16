#!/usr/bin/env python3
"""07_mine_hard_negatives.py - collect a model's own false detections on the TRAIN audit windows as extra negative training windows.

Why: the window classifier looked good on aligned windows (3-5 % false positives on event-free windows), but when the detector
scans every ~1.35 ms position the model also fires on slow baseline wiggles and event tails (seen on audit window W031). Standard
remedy = hard-negative mining: run the detector on the training windows, keep every detection that matches no audited event
(10 ms rule), cut a 40 ms window around it exactly like the positives, label it 0, and retrain.
Only TRAIN-split audit windows are used (validation/test never), and any mined window that shares raw samples with a validation or
test audit window is dropped.

RUN  ~/miniml_env_tf/bin/python scripts/07_mine_hard_negatives.py --model lr1e-3 --round 1
OUTPUT tl_dataset/mined_round<k>.h5 (events float32 N x 800), tl_dataset/mined_round<k>.csv
"""
import sys, argparse, time
from pathlib import Path
import numpy as np, pandas as pd, h5py
sys.path.insert(0, str(Path(__file__).resolve().parent))
import tl_common as C

ap = argparse.ArgumentParser()
ap.add_argument("--model", required=True); ap.add_argument("--round", type=int, default=1); ap.add_argument("--threshold", type=float, default=0.5)
ap.add_argument("--max-windows", type=int, default=4000); ap.add_argument("--split", default="train"); ap.add_argument("--abf-dir", default=None)
ap.add_argument("--miniml-core", default=None); ap.add_argument("--base-model", default=None); ap.add_argument("--max-clips", type=int, default=None)
ap.add_argument("--allow-nontrain-for-testing", action="store_true"); ap.add_argument("--tag", default="")
a = ap.parse_args()
if a.split != "train" and not a.allow_nontrain_for_testing: sys.exit("Mining is only allowed on the train split.")
root = C.find_root(); cfg = C.load_config(root); dc = cfg["detection"]
sys.path.insert(0, a.miniml_core or cfg["paths"]["miniml_core_abs"])
import tensorflow as tf, keras, pyabf
if not hasattr(np, "trapz"): np.trapz = np.trapezoid
from miniML import MiniTrace, EventDetection
import tl_model as TM

ds = root / cfg["paths"]["dataset_dir"]
split = pd.read_csv(ds / "splits.csv"); man = pd.read_csv(ds / "manifest.csv")[["window_id", "source_window"]]
units = man.merge(split, on="window_id")[["source_window", "unit", "split"]].drop_duplicates("source_window")
Aud = C.load_audit(root, cfg); W = Aud["windows"]; T = Aud["truth"]
allw = W.merge(units, left_on="window", right_on="source_window")
clips = allw[allw.split == a.split].sort_values(["file", "start_s"]).reset_index(drop=True)
if a.max_clips: clips = clips.head(a.max_clips)
fidx = C.file_index(root, cfg) if not a.abf_dir else {p.name: p for p in Path(a.abf_dir).glob("*.abf")}
clips = clips[clips.file.isin(fidx)]
held = allw[allw.split.isin(["validation", "test"])] if a.split == "train" else allw.iloc[0:0]
model = TM.load_base(a.base_model or cfg["paths"]["base_model_abs"]) if a.model == "base" else keras.models.load_model(root / cfg["paths"]["models_dir"] / a.model / "model.keras", compile=False)
ws = 600 if a.model == "base" else cfg["window"]["window_ms"] * 20
N = int(cfg["window"]["window_ms"] * 20); tol = dc["match_tolerance_s"]; pad = dc["pad_s"]
rule = cfg["onset_rule"]; rows, wins, cur = [], [], None
t0 = time.time(); dropped_overlap = 0
for k, c in enumerate(clips.itertuples(), 1):
    if cur != c.file: ab = pyabf.ABF(str(fidx[c.file])); x = ab.data[0].astype(np.float64); fs = ab.sampleRate; cur = c.file
    s0 = max(c.start_s - pad, 0.0); s1 = min(c.end_s + pad, len(x) / fs)
    trace = MiniTrace(x[int(s0 * fs):int(s1 * fs)], sampling_interval=1.0 / fs, y_unit="pA", filename=c.file)
    tw = T[T.window == c.window]
    for direction in str(c.directions_shown).split(","):
        direction = direction.strip(); pol = "down" if direction == "negative" else "up"
        det = EventDetection(data=trace, model=model, model_threshold=a.threshold, window_size=ws, batch_size=dc["batch_size"], event_direction=direction, verbose=0)
        det.detect_events(eval=True, peak_w=dc["peak_w"], rel_prom_cutoff=dc["rel_prom_cutoff"], convolve_win=20, gradient_convolve_win=40)
        if len(getattr(det, "event_locations", [])) == 0: continue
        pk = np.asarray(det.event_peak_times, float).ravel() + s0; sc = np.asarray(det.event_stats.event_scores, float).ravel()
        truth_t = tw[tw.polarity == pol].time_s.to_numpy()
        for i, t in enumerate(pk):
            if not (c.start_s <= t <= c.end_s): continue
            if len(truth_t) and np.min(np.abs(truth_t - t)) <= tol: continue          # matches an audited event = not a false positive
            o = C.refine_onset(x, fs, t, pol, rule, "miniML")
            onset = o["onset"] if (o is not None and o["amp"] > 0) else int(round(t * fs)) - int(rule["fallback_rise_ms"] * fs / 1000)
            w, st = C.make_window(x, onset, N, cfg["window"]["onset_fraction"], cfg["window"]["baseline_fraction"], pol == "up")
            if w is None: continue
            hv = held[held.file == c.file]
            if len(hv) and ((st < hv.end_s * fs + N) & (st + N > hv.start_s * fs - N)).any():   # shares raw samples with a validation/test audit window
                dropped_overlap += 1; continue
            rows.append(dict(source_window=c.window, unit=c.unit, file=c.file, direction=direction, time_s=t, score=sc[i] if i < len(sc) else np.nan,
                             start_sample=st, onset_sample=onset, holding_mV=c.holding_mV, why_chosen=c.why_chosen, model=a.model, round=a.round))
            wins.append(w)
    if k % 20 == 0: print(f"  {k}/{len(clips)} windows, {len(rows)} false detections so far, {time.time()-t0:.0f} s", flush=True)
M = pd.DataFrame(rows); X = np.stack(wins).astype(np.float32) if wins else np.zeros((0, N), np.float32)
print(f"{len(M)} false detections from {len(clips)} {a.split} audit windows ({dropped_overlap} dropped for sharing samples with held-out windows)")
if len(M) > a.max_windows:
    keep = np.sort(np.random.default_rng(cfg["split"]["seed"] + a.round).choice(len(M), a.max_windows, replace=False)); M, X = M.iloc[keep].reset_index(drop=True), X[keep]
    print(f"capped to {a.max_windows} (random)")
M.insert(0, "mined_id", [f"MN{a.round}_{i:05d}" for i in range(len(M))])
name = f"mined_round{a.round}{a.tag}"
with h5py.File(ds / f"{name}.h5", "w") as h: h.create_dataset("events", data=X, compression="gzip", compression_opts=4); h.attrs["model"] = a.model; h.attrs["threshold"] = a.threshold
M.to_csv(ds / f"{name}.csv", index=False)
print("saved", ds / f"{name}.h5", "| by stratum:", M.why_chosen.value_counts().to_dict(), "| by direction:", M.direction.value_counts().to_dict())
