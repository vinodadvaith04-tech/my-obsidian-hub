#!/usr/bin/env python3
"""06_summarise.py - event-level scoring of saved detections against the audit truth (no TensorFlow needed).

Truth    every audited real event (found by either detector, or clicked by you) inside the audited windows of the split, in the
         directions shown in the audit (down = negative direction, up = positive direction).
Match    one-to-one, nearest first, within 10 ms (the audit's own rule for 'same event').
Metrics  recall = matched truth / truth; precision = matched detections / all detections; F1; for each model x Hann x threshold.
         Overall 95 % intervals come from resampling audited windows (1,000 times, fixed seed).
CAVEAT   a detection that matches nothing counts as a false positive even if it is a real event nobody noticed in the audit, so
         precision is, if anything, slightly underestimated.
RUN      python scripts/06_summarise.py --models base lr1e-3 lr1e-3_seed2 --split validation
OUTPUT   results/event_level_<split>.csv (every configuration), results/event_level_<split>_breakdown.csv (by type / rise / amplitude / neighbours)
"""
import sys, argparse
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import tl_common as C

ap = argparse.ArgumentParser()
ap.add_argument("--models", nargs="+", required=True); ap.add_argument("--split", default="validation")
ap.add_argument("--boot", type=int, default=1000); ap.add_argument("--breakdown-for", nargs="*", default=None, help="'model|hann|threshold' strings")
a = ap.parse_args()
root = C.find_root(); cfg = C.load_config(root); res = root / cfg["paths"]["results_dir"]; ds = root / cfg["paths"]["dataset_dir"]
tol = cfg["detection"]["match_tolerance_s"]
clips = pd.read_csv(res / f"clips_{a.split}.csv")
T = C.load_audit(root, cfg)["truth"]; T = T[T.window.isin(clips.window)].merge(clips[["window", "directions_shown"]], on="window")
T["direction"] = np.where(T.polarity == "down", "negative", "positive")
T = T[[d in str(s).split(",") for d, s in zip(T.direction, T.directions_shown)]].reset_index(drop=True)
man = pd.read_csv(ds / "manifest.csv"); man = man[man.label == 1][["source_window", "time_s", "rise_ms", "amp_pA", "neighbour_ms", "event_type"]]
T["tkey"] = T.time_s.round(5); man["tkey"] = man.time_s.round(5)
T = T.merge(man.rename(columns={"source_window": "window"})[["window", "tkey", "rise_ms", "amp_pA", "neighbour_ms"]].rename(columns={"amp_pA": "amp_audit"}), on=["window", "tkey"], how="left", suffixes=("", "_m"))
T["rise_bin"] = pd.cut(T.rise_ms, [0, 1, 2, 4, 100], labels=["<1 ms", "1-2 ms", "2-4 ms", ">4 ms"]).astype(str)
T["amp_bin"] = pd.cut(T.rise_ms * 0 + T.amp_audit, [0, 10, 20, 40, 1e5], labels=["<10 pA", "10-20", "20-40", ">40 pA"]).astype(str)
T["nb"] = np.where(T.neighbour_ms < 40, "neighbour <40 ms", np.where(T.neighbour_ms.notna(), "isolated", "n/a"))
T["type"] = np.where(T.polarity == "down", "EPSC-like (inward)", "IPSC-like (outward)")
print(f"{len(clips)} audited windows, {len(T)} truth events (down {int((T.polarity=='down').sum())}, up {int((T.polarity=='up').sum())})")

def match(truth_t, det_t):
    """greedy nearest one-to-one matching; returns (matched truth idx mask, matched det idx mask)"""
    mt = np.zeros(len(truth_t), bool); md = np.zeros(len(det_t), bool)
    if len(truth_t) and len(det_t):
        d = np.abs(truth_t[:, None] - det_t[None, :]); pairs = np.dstack(np.unravel_index(np.argsort(d, axis=None), d.shape))[0]
        for i, j in pairs:
            if d[i, j] > tol: break
            if not mt[i] and not md[j]: mt[i] = md[j] = True
    return mt, md

rows, per_clip, per_truth = [], [], []
for m in a.models:
    D = pd.read_csv(res / f"detections_{m}_{a.split}.csv")
    if "error" in D.columns: D = D[D.get("peak_time_s").notna()]
    for (hann, thr), Dg in D.groupby(["hann", "threshold"]):
        for c in clips.itertuples():
            for dr in str(c.directions_shown).split(","):
                dr = dr.strip(); tt = T[(T.window == c.window) & (T.direction == dr)]
                dd = Dg[(Dg.clip == c.window) & (Dg.direction == dr)].peak_time_s.to_numpy()
                mt, md = match(tt.time_s.to_numpy(), dd)
                per_clip.append((m, hann, thr, c.window, dr, len(tt), int(mt.sum()), len(dd), int(md.sum())))
                for k, (ix, hit) in enumerate(zip(tt.index, mt)): per_truth.append((m, hann, thr, ix, bool(hit)))
P = pd.DataFrame(per_clip, columns=["model", "hann", "threshold", "window", "direction", "n_truth", "tp", "n_det", "tp_det"])
rng = np.random.default_rng(cfg["split"]["seed"]); out = []
for (m, h, t), g in P.groupby(["model", "hann", "threshold"]):
    w = g.groupby("window")[["n_truth", "tp", "n_det", "tp_det"]].sum(); wv = w.to_numpy(float)
    def rp(v): return v[:, 1].sum() / max(v[:, 0].sum(), 1), v[:, 3].sum() / max(v[:, 2].sum(), 1)
    r, p = rp(wv); bs = np.array([rp(wv[rng.integers(0, len(wv), len(wv))]) for _ in range(a.boot)])
    out.append(dict(model=m, hann=h, threshold=t, truth=int(wv[:, 0].sum()), detections=int(wv[:, 2].sum()), TP=int(wv[:, 1].sum()), FN=int(wv[:, 0].sum() - wv[:, 1].sum()),
                    FP=int(wv[:, 2].sum() - wv[:, 3].sum()), recall=r, recall_lo=np.percentile(bs[:, 0], 2.5), recall_hi=np.percentile(bs[:, 0], 97.5),
                    precision=p, precision_lo=np.percentile(bs[:, 1], 2.5), precision_hi=np.percentile(bs[:, 1], 97.5), F1=2 * r * p / max(r + p, 1e-9)))
R = pd.DataFrame(out); R.round(4).to_csv(res / f"event_level_{a.split}.csv", index=False)
pd.set_option("display.width", 220); print(R.round(3).sort_values(["model", "hann", "threshold"]).to_string(index=False))
# breakdown by truth class for every configuration
Tr = pd.DataFrame(per_truth, columns=["model", "hann", "threshold", "tix", "hit"]).join(T[["type", "rise_bin", "amp_bin", "nb", "window"]], on="tix")
rows = []
for col in ["type", "rise_bin", "amp_bin", "nb"]:
    g = Tr.groupby(["model", "hann", "threshold", col]).hit.agg(["size", "mean"]).reset_index().rename(columns={col: "level", "size": "n", "mean": "recall"}); g.insert(3, "group", col); rows.append(g)
pd.concat(rows).round(4).to_csv(res / f"event_level_{a.split}_breakdown.csv", index=False)
print("saved", res / f"event_level_{a.split}.csv", "and breakdown")
