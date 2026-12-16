#!/usr/bin/env python3
"""02_split.py - random 70/15/15 split of the TL dataset by audited 3-second window.

UNIT        An audited window (all windows cut from it - events, false markers, event-free stretches - go
            together). Audited windows of one recording whose training windows share raw samples with
            another are merged into one unit, so no raw sample can be in two sets.
POOLS       Validation and test come only from units made of random-stratum audit windows (honest estimate
            of performance on ordinary recordings). Targeted ('disagreement'/'dense') units are training only.
STRATIFIED  Within the eligible pool by holding-voltage group (<= -55, -55..-25, 0..-25, >= 0 mV) and by
            whether the unit contains events; fixed seed (config split.seed).
CHECK       Raw-sample intervals of all windows (extended by the full audited window) are tested for overlap
            between sets; the script stops if any is found.
RUN         python scripts/02_split.py
OUTPUT      tl_dataset/splits.csv (window_id, unit, split), tl_dataset/split_units.csv, tl_dataset/splits.json,
            tl_dataset/split_summary.txt
"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).resolve().parent))
import tl_common as C

root = C.find_root(); cfg = C.load_config(root)
d = root / cfg["paths"]["dataset_dir"]
M = pd.read_csv(d / "manifest.csv")
A = C.load_audit(root, cfg); W = A["windows"]
Wc = W[(W.internal == cfg["data"]["internal"]) & (~W.skipped)].copy()
fs = cfg["data"]["sampling_rate_hz"]; N = int(M.n_samples.iloc[0])
sp = cfg["split"]; rng = np.random.default_rng(sp["seed"])
lines = []
def say(*a):
    s = " ".join(str(i) for i in a); print(s); lines.append(s)

# ---- interval of every audit window = audited span united with its training windows
iv = {}
for r in Wc.itertuples():
    lo, hi = int(r.start_s * fs), int(r.end_s * fs)
    m = M[M.source_window == r.window]
    if len(m): lo, hi = min(lo, int(m.start_sample.min())), max(hi, int((m.start_sample + N).max()))
    iv[r.window] = (r.file, lo, hi)
# ---- merge overlapping audit windows (same file) into units
parent = {w: w for w in iv}
def find(a):
    while parent[a] != a: parent[a] = parent[parent[a]]; a = parent[a]
    return a
for f, g in pd.DataFrame([(w, *v) for w, v in iv.items()], columns=["w", "f", "lo", "hi"]).groupby("f"):
    g = g.sort_values("lo").to_dict("records")
    for a, b in zip(g, g[1:]):
        if b["lo"] < a["hi"]: parent[find(b["w"])] = find(a["w"])
Wc["unit"] = Wc.window.map(find)
U = Wc.groupby("unit").agg(file=("file", "first"), n_audit_windows=("window", "size"), holding=("holding_mV", "first"),
                           random_only=("why_chosen", lambda s: bool((s == "random").all())), strata=("why_chosen", lambda s: "+".join(sorted(set(s))))).reset_index()
mm = M.groupby(M.source_window.map(Wc.set_index("window").unit)).agg(n_windows=("label", "size"), n_events=("label", "sum"),
        n_epsc=("event_type", lambda s: int((s == "EPSC-like (inward)").sum())), n_ipsc=("event_type", lambda s: int((s == "IPSC-like (outward)").sum())))
U = U.merge(mm, left_on="unit", right_index=True, how="left").fillna({"n_windows": 0, "n_events": 0, "n_epsc": 0, "n_ipsc": 0})
U["hgroup"] = pd.cut(U.holding, [-200, -55, -25, 5, 200], labels=["<=-55", "-55..-25", "-25..5", ">5"]).astype(str)
U["has_events"] = U.n_events > 0
say(f"{len(Wc)} audit windows -> {len(U)} units ({int((U.n_audit_windows>1).sum())} merged); eligible for val/test (random only): {int(U.random_only.sum())}")

n_units = len(U); n_val = int(round(sp["proportions"]["validation"] * n_units)); n_test = int(round(sp["proportions"]["test"] * n_units))
pool = U[U.random_only].copy(); pool["key"] = pool.hgroup + "|" + pool.has_events.astype(str)
# proportional allocation by stratum, largest-remainder, then random draws
def allocate(pool, n):
    share = pool.key.value_counts() / len(pool) * n
    k = share.astype(int); rem = n - k.sum()
    for key in (share - k).sort_values(ascending=False).index[:rem]: k[key] += 1
    return k
assign = {}
for name, n in (("test", n_test), ("validation", n_val)):
    avail = pool[~pool.unit.isin(assign)]
    k = allocate(avail, n)
    for key, cnt in k.items():
        ids = avail[avail.key == key].unit.to_numpy()
        for u in rng.choice(ids, size=min(cnt, len(ids)), replace=False): assign[u] = name
U["split"] = U.unit.map(assign).fillna("train")
U.to_csv(d / "split_units.csv", index=False)
S = M.assign(unit=M.source_window.map(Wc.set_index("window").unit)).merge(U[["unit", "split"]], on="unit")[["window_id", "unit", "split"]]
S.to_csv(d / "splits.csv", index=False)

# ---- shared-sample check
rows = [(U.set_index("unit").loc[Wc.set_index("window").loc[w, "unit"], "split"], *v) for w, v in iv.items()]
R = pd.DataFrame(rows, columns=["split", "file", "lo", "hi"]); bad = 0
for f, g in R.groupby("file"):
    g = g.sort_values("lo").to_dict("records")
    for a, b in zip(g, g[1:]):
        if b["lo"] < a["hi"] and a["split"] != b["split"]: bad += 1
say("shared raw samples between different sets (windows incl. full audited span):", bad)
assert bad == 0, "sets share raw samples"

# ---- summary
MM = M.merge(S, on="window_id")
T = MM.groupby("split").agg(audit_units=("unit", "nunique"), windows=("label", "size"), events=("label", "sum"), cells=("cell", "nunique"))
T["EPSC-like"] = MM[MM.event_type == "EPSC-like (inward)"].groupby("split").size(); T["IPSC-like"] = MM[MM.event_type == "IPSC-like (outward)"].groupby("split").size()
T["missed_by_miniML"] = MM[(MM.label == 1) & (~MM.found_by_miniML)].groupby("split").size()
T["false_markers"] = MM[MM.class_type == "hard_negative"].groupby("split").size(); T["event_free"] = MM[MM.class_type == "event_free"].groupby("split").size()
T["share_of_windows_%"] = (T.windows / T.windows.sum() * 100).round(1)
say("\n" + T.to_string())
say("\nevents with a neighbour <40 ms, by split:", MM[(MM.label == 1)].groupby("split").neighbour_flag.mean().round(3).to_dict())
say("holding groups in val/test units:\n" + U[U.split != "train"].groupby(["split", "hgroup"]).size().unstack(fill_value=0).to_string())
say("cells missing from validation:", sorted(set(MM.cell) - set(MM[MM.split == "validation"].cell)), "| from test:", sorted(set(MM.cell) - set(MM[MM.split == "test"].cell)))
json.dump({"seed": sp["seed"], "unit": sp["unit"], "units": {s: sorted(map(str, U[U.split == s].unit)) for s in ("train", "validation", "test")}}, open(d / "splits.json", "w"), indent=1)
(d / "split_summary.txt").write_text("\n".join(lines))
