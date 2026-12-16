#!/usr/bin/env python3
"""05_eval_detection.py - run the full miniML detector on the audited windows of one split and save every detection.

For each audited 3 s window of the chosen split (validation by default) the recording is cut to the window +/- pad_s (0.5 s)
of context, and miniML is run in the directions that were shown in the audit (negative, positive or both). The network is run
ONCE per clip and direction; the post-processing (threshold, Hann setting) is then repeated cheaply for every combination, so a whole
threshold x Hann sweep costs little more than one run. Detections whose peak lies inside the audited window are saved.
Scoring against the audit truth (recall, precision, by type...) is done by 06_summarise.py, which needs no TensorFlow.

RUN (TensorFlow env, from analysis/TL)
  ~/miniml_env_tf/bin/python scripts/05_eval_detection.py --model base lr1e-3 lr1e-3_seed2
  options: --split validation|test  --thresholds 0.5 0.8  --max-clips 5 (quick test)  --abf-dir <folder>  (override file lookup)
OUTPUT  results/detections_<model>_<split>.csv   (model, clip, file, direction, hann, threshold, peak_time_s, score, amplitude, ...)
The test split is refused until "frozen": true in 00_tl_config.json.
"""
import sys, argparse, time
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import tl_common as C

ap = argparse.ArgumentParser()
ap.add_argument("--model", nargs="+", required=True); ap.add_argument("--split", default="validation", choices=["train", "validation", "test"])
ap.add_argument("--thresholds", nargs="+", type=float, default=None); ap.add_argument("--max-clips", type=int, default=None)
ap.add_argument("--abf-dir", default=None); ap.add_argument("--miniml-core", default=None); ap.add_argument("--base-model", default=None)
a = ap.parse_args()
root = C.find_root(); cfg = C.load_config(root); det_cfg = cfg["detection"]
if a.split == "test" and not cfg["frozen"]:
    sys.exit("Refusing to run on the test split: set \"frozen\": true in 00_tl_config.json after all choices are made.")
sys.path.insert(0, a.miniml_core or cfg["paths"]["miniml_core_abs"])
import tensorflow as tf, keras, pyabf
if not hasattr(np, "trapz"): np.trapz = np.trapezoid
from miniML import MiniTrace, EventDetection
import tl_model as TM

ds = root / cfg["paths"]["dataset_dir"]; res = root / cfg["paths"]["results_dir"]; res.mkdir(parents=True, exist_ok=True)
split = pd.read_csv(ds / "splits.csv"); man = pd.read_csv(ds / "manifest.csv")[["window_id", "source_window"]]
units = man.merge(split, on="window_id")[["source_window", "unit", "split"]].drop_duplicates("source_window")
A = C.load_audit(root, cfg); W = A["windows"]
clips = W.merge(units, left_on="window", right_on="source_window")
clips = clips[clips.split == a.split].sort_values(["file", "start_s"]).reset_index(drop=True)
if a.max_clips: clips = clips.head(a.max_clips)
fidx = C.file_index(root, cfg) if not a.abf_dir else {p.name: p for p in Path(a.abf_dir).glob("*.abf")}
clips = clips[clips.file.isin(fidx)]
print(f"{len(clips)} audit windows in '{a.split}' ({clips.file.nunique()} recordings)")
clips[["window", "unit", "file", "start_s", "end_s", "holding_mV", "directions_shown", "why_chosen"]].to_csv(res / f"clips_{a.split}.csv", index=False)
thr_list = a.thresholds or det_cfg["thresholds"]
hanns = [(h["convolve_win"], h["gradient_convolve_win"]) for h in det_cfg["hann_options_samples"]]
P = dict(peak_w=det_cfg["peak_w"], rel_prom=det_cfg["rel_prom_cutoff"], batch=det_cfg["batch_size"])
pad = det_cfg["pad_s"]
traces = {}
def get_trace(fn):
    if fn not in traces:
        traces.clear(); ab = pyabf.ABF(str(fidx[fn])); traces[fn] = (ab.data[0].astype(np.float64), ab.sampleRate)
    return traces[fn]

def load(name):
    if name == "base":
        return TM.load_base(a.base_model or cfg["paths"]["base_model_abs"]), 600
    return keras.models.load_model(root / cfg["paths"]["models_dir"] / name / "model.keras", compile=False), cfg["window"]["window_ms"] * 20

def detections(model, ws, trace, direction, t0):
    """network once, post-processing for every (hann, threshold)"""
    raw = [None]; rows = []
    for (cw, gw) in hanns:
        for thr in thr_list:
            det = EventDetection(data=trace, model=model, model_threshold=thr, window_size=ws, batch_size=P["batch"], event_direction=direction, verbose=0)
            if raw[0] is None:
                orig = det._EventDetection__predict
                def wrap(orig=orig, det=det): orig(); raw[0] = np.array(det.prediction)
                det._EventDetection__predict = wrap
            else:
                det._EventDetection__predict = (lambda det=det: setattr(det, "prediction", tf.constant(raw[0])))
            try:
                det.detect_events(eval=True, peak_w=P["peak_w"], rel_prom_cutoff=P["rel_prom"], convolve_win=cw, gradient_convolve_win=gw)
            except Exception as e:
                rows.append(dict(hann=f"{cw}/{gw}", threshold=thr, error=repr(e)[:120])); continue
            n = len(getattr(det, "event_locations", []))
            if n == 0: continue
            es = det.event_stats; pk = np.asarray(det.event_peak_times, float).ravel()
            amp = np.asarray(es.amplitudes, float).ravel(); rt = np.asarray(es.risetimes, float).ravel() * 1000
            sc = np.asarray(es.event_scores, float).ravel()
            for i in range(min(n, len(pk), len(amp))):
                rows.append(dict(hann=f"{cw}/{gw}", threshold=thr, peak_time_s=pk[i] + t0, score=sc[i] if i < len(sc) else np.nan, amplitude=amp[i], risetime_ms=rt[i] if i < len(rt) else np.nan))
    return rows

for name in a.model:
    t0 = time.time(); model, ws = load(name); out = []
    for k, c in enumerate(clips.itertuples(), 1):
        x, fs = get_trace(c.file); s0 = max(c.start_s - pad, 0.0); s1 = min(c.end_s + pad, len(x) / fs)
        seg = x[int(s0 * fs):int(s1 * fs)]
        trace = MiniTrace(seg, sampling_interval=1.0 / fs, y_unit="pA", filename=c.file)
        for direction in str(c.directions_shown).split(","):
            for r in detections(model, ws, trace, direction.strip(), s0):
                if "peak_time_s" in r and not (c.start_s <= r["peak_time_s"] <= c.end_s): continue
                out.append(dict(model=name, clip=c.window, unit=c.unit, file=c.file, direction=direction.strip(), **r))
        if k % 10 == 0: print(f"  {name}: {k}/{len(clips)} windows, {time.time()-t0:.0f} s", flush=True)
    D = pd.DataFrame(out); D.to_csv(res / f"detections_{name}_{a.split}.csv", index=False)
    print(f"[{name}] {len(D)} detection rows in {time.time()-t0:.0f} s -> results/detections_{name}_{a.split}.csv")
    if "error" in D.columns and D.error.notna().any(): print("ERRORS:", D.error.dropna().unique()[:3])
