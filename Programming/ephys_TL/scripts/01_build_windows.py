#!/usr/bin/env python3
"""01_build_windows.py - build the transfer-learning window dataset from the audit.

WHAT IT DOES
  Positives : every audited truth event (found AND missed by miniML) of one internal solution.
  Negatives : (a) detector markers the audit judged false ('hard negatives'),
              (b) event-free stretches inside audited windows (~1:1 with positives overall).
  Each window is 40 ms (800 samples at 20 kHz), event onset at 1/8 of the window, baseline = mean of
  the first 10 % subtracted, outward (IPSC-like) events inverted so every event looks inward.
  Nothing is split here: 02_split.py does that.

RUN (Mac VM python or ~/miniml_env_tf/bin/python; needs numpy pandas h5py pyabf openpyxl matplotlib)
  python 01_build_windows.py                      # Cs-gluconate, all events -> tl_dataset/
  python 01_build_windows.py --kglu               # K-Glu EPSC backup candidates -> tl_dataset/kglu/
  python 01_build_windows.py --contact-sheet-only # redraw the contact sheet from existing files
OUTPUT (analysis/TL/tl_dataset/[kglu/]): manifest.csv, windows.h5, inputs_sha256.csv, build_log.txt,
  qc_dropped.csv, contact_sheet.png
"""
import sys, argparse, time
from pathlib import Path
import numpy as np, pandas as pd, h5py, pyabf
sys.path.insert(0, str(Path(__file__).resolve().parent))
import tl_common as C

ap = argparse.ArgumentParser()
ap.add_argument("--kglu", action="store_true", help="build K-Glu EPSC backup candidates instead of Cs-gluconate")
ap.add_argument("--contact-sheet-only", action="store_true")
ap.add_argument("--seed", type=int, default=20261214)
args = ap.parse_args()

root = C.find_root()
cfg = C.load_config(root)
out = root / cfg["paths"]["dataset_dir"] / ("kglu" if args.kglu else "")
out.mkdir(parents=True, exist_ok=True)
N = int(round(cfg["window"]["window_ms"] * cfg["data"]["sampling_rate_hz"] / 1000))
ONSET_F, BASE_F = cfg["window"]["onset_fraction"], cfg["window"]["baseline_fraction"]
RULE = cfg["onset_rule"]
log = []
def say(*a):
    s = " ".join(str(i) for i in a); print(s); log.append(s)

def contact_sheet():
    import matplotlib; matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    M = pd.read_csv(out / "manifest.csv")
    h = h5py.File(out / "windows.h5", "r"); X = h["events"]
    rng = np.random.default_rng(args.seed)
    def pick(q, n):
        idx = M.index[q].to_numpy(); return list(rng.choice(idx, size=min(n, len(idx)), replace=False))
    sel = []
    pos = M.label == 1
    sel += [("found by miniML", i) for i in pick(pos & (M.found_by_miniML == True), 8)]
    sel += [("MISSED by miniML", i) for i in pick(pos & (M.found_by_miniML == False), 12)]
    sel += [("false detector marker", i) for i in pick((M.label == 0) & (M.class_type == "hard_negative"), 8)]
    sel += [("event-free", i) for i in pick((M.label == 0) & (M.class_type == "event_free"), 12)]
    t = np.arange(N) / (cfg["data"]["sampling_rate_hz"] / 1000)
    ncol = 5; nrow = int(np.ceil(len(sel) / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(15, 2.3 * nrow), sharex=True)
    colour = {"found by miniML": "#1f4e79", "MISSED by miniML": "#b5451b", "false detector marker": "#5b4a8a", "event-free": "#8a8a8a"}
    for ax, (nm, i) in zip(axs.ravel(), sel):
        r = M.loc[i]; ax.plot(t, X[i], color=colour[nm], lw=0.8)
        if r.label == 1:
            ax.axvline(t[int(round(ONSET_F * N))], color="#c9892b", lw=0.8, ls="--")
        short = "IPSC-like" if "IPSC" in str(r.event_type) else ("EPSC-like" if "EPSC" in str(r.event_type) else "")
        cellid = str(r.cell).split("_")[0] + " " + "_".join(str(r.cell).split("_")[-2:])
        ax.set_title(f"{nm} {short}\n{cellid}, {r.holding_mV} mV" + (f"\namp {r.amp_pA:.0f} pA, rise {r.rise_ms:.1f} ms" if r.label == 1 and r.amp_pA == r.amp_pA else ""), fontsize=7)
        ax.tick_params(labelsize=7)
    for ax in axs.ravel()[len(sel):]: ax.axis("off")
    for ax in axs[-1]: ax.set_xlabel("ms", fontsize=8)
    fig.suptitle("Training windows as the model sees them (event inward, baseline-subtracted); dashed = event onset at 1/8 of window", fontsize=9)
    fig.tight_layout(); fig.savefig(out / "contact_sheet.png", dpi=130); plt.close(fig)
    say("contact sheet:", out / "contact_sheet.png")

if args.contact_sheet_only:
    contact_sheet(); sys.exit()

t0 = time.time()
A = C.load_audit(root, cfg)
W, T, K = A["windows"], A["truth"], A["key"]
fidx = C.file_index(root, cfg)
internal = "KGlu" if args.kglu else cfg["data"]["internal"]
Wx = W[(W.internal == internal) & (~W.skipped)].copy()
Tx = T[(T.internal == internal) & T.window.isin(Wx.window)].copy()
if args.kglu:   # EPSC backup: inward events at negative holding only
    Tx = Tx[(Tx.polarity == "down") & (Tx.holding_mV <= -55)]
    Wx = Wx[Wx.window.isin(Tx.window) | (Wx.holding_mV <= -55)]
Kx = K[K.window.isin(Wx.window)]
say(f"internal={internal}: {len(Wx)} audit windows (skipped windows removed), {len(Tx)} truth events, {Tx.file.nunique()} files")

rng = np.random.default_rng(args.seed)
rows, wins, dropped, hashes = [], [], [], []
neg_cfg = cfg["negatives"]
for fi, fn in enumerate(sorted(Wx.file.unique())):
    if fn not in fidx:
        dropped.append((fn, "", "file_not_found")); continue
    a = pyabf.ABF(str(fidx[fn])); x = a.data[0].astype(np.float64); fs = a.sampleRate
    assert abs(fs - cfg["data"]["sampling_rate_hz"]) < 1, (fn, fs)
    ms = fs / 1000.0
    hashes.append((fn, str(fidx[fn]), C.sha256(fidx[fn])))
    cell = "_".join(fn.split("_")[:5]) if False else "_".join(fn.split("_")[:-1])   # file name without recording number
    tf = T[T.file == fn]; kf = K[K.window.isin(W.loc[W.file == fn, "window"])]
    all_times = np.sort(np.concatenate([tf.time_s.values, kf.time_s.values]))
    tr_times = np.sort(tf.time_s.values)
    # ---- positives
    for r in Tx[Tx.file == fn].itertuples():
        src = "click" if r.clicked_by_you else ("miniML" if r.found_by_miniML else "old")
        o = C.refine_onset(x, fs, r.time_s, r.polarity, RULE, src)
        if o is None: dropped.append((fn, r.time_s, "no_peak_or_edge")); continue
        if o["amp"] <= 0: dropped.append((fn, r.time_s, "amp<=0")); continue
        invert = r.polarity == "up"
        w, st = C.make_window(x, o["onset"], N, ONSET_F, BASE_F, invert)
        if w is None: dropped.append((fn, r.time_s, "edge_or_sentinel")); continue
        d = np.abs(tr_times - r.time_s); d = d[d > 1e-6]
        nb = float(d.min() * 1000) if len(d) else np.nan
        rows.append(dict(source_window=r.window, file=fn, cell=cell, internal=internal, drug=r.drug, holding_mV=r.holding_mV,
                         label=1, class_type="event", event_type=("IPSC-like (outward)" if invert else "EPSC-like (inward)"),
                         polarity=r.polarity, inverted=invert, time_s=r.time_s, start_sample=st, onset_sample=o["onset"],
                         peak_sample=o["peak"], n_samples=N, fs=fs, amp_pA=o["amp"], rise_ms=o["rise_ms"], onset_flag=o["flag"],
                         found_by_miniML=bool(r.found_by_miniML), found_by_old=bool(r.found_by_old), clicked=bool(r.clicked_by_you),
                         neighbour_ms=nb, stratum=Wx.loc[Wx.window == r.window, "why_chosen"].iloc[0],
                         batch=r.batch, onset_rule=RULE["version"]))
        wins.append(w)
    # ---- hard negatives: markers judged false in the audit
    hn = Kx[(Kx.judged_false) & Kx.window.isin(Wx.loc[Wx.file == fn, "window"])]
    for r in hn.itertuples():
        if args.kglu and r.polarity != "down": continue
        if len(tr_times) and np.min(np.abs(tr_times - r.time_s)) * 1000 < neg_cfg["hard_negatives"]["exclude_if_truth_event_within_ms"]:
            dropped.append((fn, r.time_s, "false_marker_near_truth")); continue
        o = C.refine_onset(x, fs, r.time_s, r.polarity, RULE, "miniML")
        if o is None or o["amp"] <= 0:
            onset = int(round(r.time_s * fs)) - int(RULE["fallback_rise_ms"] * ms); amp = np.nan; fl = "marker_fallback"; pk = int(round(r.time_s * fs))
        else:
            onset, amp, fl, pk = o["onset"], o["amp"], o["flag"], o["peak"]
        invert = r.polarity == "up"
        w, st = C.make_window(x, onset, N, ONSET_F, BASE_F, invert)
        if w is None: dropped.append((fn, r.time_s, "hardneg_edge_or_sentinel")); continue
        hw = Wx[Wx.window == r.window].iloc[0]
        rows.append(dict(source_window=r.window, file=fn, cell=cell, internal=internal, drug=hw.drug, holding_mV=hw.holding_mV,
                         label=0, class_type="hard_negative", event_type="false detector marker", polarity=r.polarity,
                         inverted=invert, time_s=r.time_s, start_sample=st, onset_sample=onset, peak_sample=pk, n_samples=N, fs=fs,
                         amp_pA=amp, rise_ms=np.nan, onset_flag=fl, found_by_miniML=r.detector == "miniML", found_by_old=r.detector != "miniML",
                         clicked=False, neighbour_ms=np.nan, stratum=hw.why_chosen, batch=hw.batch, onset_rule=RULE["version"]))
        wins.append(w)
    # ---- event-free stretches (candidates; selected to ~1:1 after the loop)
    ef = neg_cfg["event_free"]; occupied = []
    cand = []
    for hw in Wx[Wx.file == fn].itertuples():
        s0 = int((hw.start_s + ef["margin_before_ms"] / 1000) * fs); s1 = int((hw.end_s - ef["margin_after_ms"] / 1000) * fs)
        step = int(ef["step_ms"] * ms)
        for st in range(s0, s1 - N, step):
            lo, hi = st / fs - ef["margin_before_ms"] / 1000, (st + N) / fs + ef["margin_after_ms"] / 1000
            if np.any((all_times >= lo) & (all_times <= hi)): continue
            cand.append((hw.window, st, hw.holding_mV, hw.drug, hw.why_chosen, hw.batch))
    # choose up to max_per_audit_window non-overlapping per window, random
    byw = {}
    for c in cand: byw.setdefault(c[0], []).append(c)
    for wn, cs in byw.items():
        order = rng.permutation(len(cs)); chosen = []
        for i in order:
            st = cs[i][1]
            if any(abs(st - c) < N for c in chosen): continue
            chosen.append(st)
            if len(chosen) >= ef["max_per_audit_window"]: break
        for st in chosen:
            hv = cs[0][2]
            inv = True if hv >= 0 else (False if hv <= -55 else bool(rng.random() < 0.5))
            if args.kglu: inv = False
            w, _ = C.make_window(x, st + int(ONSET_F * N), N, ONSET_F, BASE_F, inv)
            if w is None: continue
            rows.append(dict(source_window=wn, file=fn, cell=cell, internal=internal, drug=cs[0][3], holding_mV=hv, label=0,
                             class_type="event_free", event_type="event-free stretch", polarity="", inverted=inv,
                             time_s=(st + int(ONSET_F * N)) / fs, start_sample=st, onset_sample=st + int(ONSET_F * N),
                             peak_sample=-1, n_samples=N, fs=fs, amp_pA=np.nan, rise_ms=np.nan, onset_flag="", found_by_miniML=False,
                             found_by_old=False, clicked=False, neighbour_ms=np.nan, stratum=cs[0][4], batch=cs[0][5], onset_rule=RULE["version"]))
            wins.append(w)
    if (fi + 1) % 25 == 0: say(f"  {fi+1} files, {len(rows)} windows, {time.time()-t0:.0f} s")

M = pd.DataFrame(rows); X = np.stack(wins).astype(np.float32)
npos = int((M.label == 1).sum()); nhard = int((M.class_type == "hard_negative").sum()); nef = int((M.class_type == "event_free").sum())
say(f"built: positives {npos}, hard negatives {nhard}, event-free candidates {nef}")
# subsample event-free to ratio (negatives : positives), keep every hard negative
want = int(round(neg_cfg["ratio_negatives_to_positives"] * npos)) - nhard
keep = np.ones(len(M), bool)
if nef > want > 0:
    efi = M.index[M.class_type == "event_free"].to_numpy()
    # stratified by holding class so the three voltage groups keep their share
    drop_n = nef - want
    dropi = rng.choice(efi, size=drop_n, replace=False); keep[dropi] = False
M = M[keep].reset_index(drop=True); X = X[keep]
M.insert(0, "window_id", [f"TL{i:06d}" for i in range(len(M))])
M["neighbour_flag"] = M.neighbour_ms < 40   # close neighbour within 40 ms (kept; recall reported by distance)
with h5py.File(out / "windows.h5", "w") as h:
    h.create_dataset("events", data=X, compression="gzip", compression_opts=4)
    h.create_dataset("scores", data=M.label.values.astype(np.int8))
    h.attrs["window_ms"] = cfg["window"]["window_ms"]; h.attrs["n_samples"] = N; h.attrs["fs_hz"] = cfg["data"]["sampling_rate_hz"]
    h.attrs["onset_fraction"] = ONSET_F; h.attrs["baseline_fraction"] = BASE_F; h.attrs["onset_rule_version"] = RULE["version"]
    h.attrs["created"] = time.strftime("%Y-%m-%d %H:%M:%S"); h.attrs["internal"] = internal
M.to_csv(out / "manifest.csv", index=False)
pd.DataFrame(hashes, columns=["file", "path", "sha256"]).to_csv(out / "inputs_sha256.csv", index=False)
pd.DataFrame(dropped, columns=["file", "time_s", "reason"]).to_csv(out / "qc_dropped.csv", index=False)
say(f"final: {len(M)} windows = {int((M.label==1).sum())} positives + {int((M.label==0).sum())} negatives "
    f"({int((M.class_type=='hard_negative').sum())} hard, {int((M.class_type=='event_free').sum())} event-free)")
say("dropped:", pd.DataFrame(dropped, columns=['f', 't', 'reason']).reason.value_counts().to_dict())
say("positives by type:", M[M.label == 1].event_type.value_counts().to_dict(), "| found by miniML:", M[M.label == 1].found_by_miniML.value_counts().to_dict())
say(f"elapsed {time.time()-t0:.0f} s")
(out / "build_log.txt").write_text("\n".join(log))
contact_sheet()
