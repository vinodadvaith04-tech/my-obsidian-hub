"""tl_common.py - shared helpers for the transfer-learning (TL) scripts.

Everything here is used by 01_build_windows.py (and later scripts).  Settings come
from analysis/TL/00_tl_config.json; nothing is hard-coded in the scripts.
Needs only: numpy, pandas, openpyxl, h5py, pyabf.
"""
import json, hashlib, re
from pathlib import Path
import numpy as np
import pandas as pd

SENTINEL = 9999.0   # recordings use values >= ~9999 as 'no data' markers


def find_root(start=None):
    """Return the 'Ephys pilot & practice' folder (the one holding analysis/ and Ephys_master.xlsx)."""
    p = Path(start or __file__).resolve()
    for q in [p] + list(p.parents):
        if (q / "analysis" / "TL" / "00_tl_config.json").exists():
            return q
    raise FileNotFoundError("Could not find analysis/TL/00_tl_config.json above " + str(p))


def load_config(root):
    return json.load(open(root / "analysis" / "TL" / "00_tl_config.json"))


def file_index(root, cfg):
    """new_name -> absolute path of the .abf, from the master workbook (path_on_mac)."""
    mf = pd.read_excel(root / cfg["data"]["master"], sheet_name="files", usecols=["new_name", "path_on_mac"]).dropna()
    out = {}
    for nm, rel in zip(mf.new_name, mf.path_on_mac):
        q = Path(rel)
        q = q if q.is_absolute() else root / q
        if q.exists():
            out[nm] = q
    return out


def sha256(path, chunk=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def parse_ids(s):
    return [] if pd.isna(s) else [i for i in re.split(r"[;, ]+", str(s).strip()) if i]


def load_audit(root, cfg):
    """Return dict of audit tables (windows with skip flag, truth events, detector markers, false markers)."""
    xl = root / cfg["data"]["audit_workbook"]
    lab = pd.read_excel(xl, sheet_name="audit_labels")
    win = pd.read_excel(xl, sheet_name="audit_windows")
    truth = pd.read_excel(xl, sheet_name="audit_truth_events")
    key = pd.read_excel(xl, sheet_name="audit_events_key")
    kw = cfg["data"]["skip_note_keyword"].lower()
    skip = set(lab.loc[lab.note.fillna("").str.lower().str.contains(kw), "window"])
    win["skipped"] = win.window.isin(skip)
    # which detector markers were judged false in the audit
    false_rows = []
    for r in lab.itertuples():
        for i in parse_ids(r.miniML_false_ids):
            false_rows.append((r.window, "M" + i.lstrip("Mm")))
        for i in parse_ids(r.old_false_ids):
            false_rows.append((r.window, "O" + i.lstrip("Oo")))
    false = pd.DataFrame(false_rows, columns=["window", "id"])
    key = key.merge(false.assign(judged_false=True), on=["window", "id"], how="left")
    key["judged_false"] = key.judged_false.fillna(False).astype(bool)
    return dict(labels=lab, windows=win, truth=truth, key=key, skipped=skip)


def orient(x, polarity):
    """Signal in which an event is a positive bump: down (inward) events -> -x; up (outward) -> +x."""
    return -x if polarity == "down" else x


def refine_onset(x, fs, t_s, polarity, rule, source):
    """Refine event timing on the raw trace around a clicked/detected time.

    Returns dict(peak, onset, amp, rise_ms, flag) in samples/pA; None if impossible.
    Rule (version 1): 5-sample moving average; peak = max of the oriented trace within
    +-peak_search_ms of the time; baseline = median 10-5 ms before the peak; onset = last sample
    going back from the peak at or below baseline + 10 % of the amplitude (<= 12 ms back).
    """
    ms = fs / 1000.0
    k = rule["smoothing_samples"]
    c = int(round(t_s * fs))
    srch = int(round(rule["peak_search_ms"][source] * ms))
    a0, b0 = max(c - srch, 0), min(c + srch, len(x) - 1)
    if b0 - a0 < 3:
        return None
    lo = max(a0 - int(30 * ms), 0)
    seg = x[lo:b0 + 1]
    e = orient(np.convolve(seg, np.ones(k) / k, mode="same"), polarity)
    ea = e[a0 - lo:]
    pk = a0 + int(np.argmax(ea))
    bl0, bl1 = pk - int(rule["baseline_ms_before_peak"][0] * ms), pk - int(rule["baseline_ms_before_peak"][1] * ms)
    if bl0 < 0 or pk + 1 >= len(x):
        return None
    ebase = orient(np.convolve(x[max(bl0 - 5, 0):pk + 6], np.ones(k) / k, mode="same"), polarity)
    off = max(bl0 - 5, 0)
    base = float(np.median(ebase[bl0 - off:bl1 - off + 1]))
    pk_val = float(ebase[pk - off])
    amp = pk_val - base
    flag = ""
    if amp <= 0:
        # event rides on the tail of an earlier event (baseline 10-5 ms before is higher than the peak):
        # use the lowest point of the smoothed trace in the 8 ms before the peak (the event's foot) instead
        f0 = max(pk - int(8 * ms), off)
        base = float(np.min(ebase[f0 - off:pk - int(0.5 * ms) - off + 1]))
        amp = pk_val - base
        flag = "foot_baseline"
        if amp <= 0:
            return dict(peak=pk, onset=pk - int(rule["fallback_rise_ms"] * ms), amp=amp, rise_ms=np.nan, flag="amp<=0")
    thr = base + 0.1 * amp
    back = int(rule["max_backsearch_ms"] * ms)
    i = pk
    found = False
    while i > pk - back and i - off > 0:
        if ebase[i - off] <= thr:
            found = True
            break
        i -= 1
    if not found:
        i = pk - int(rule["fallback_rise_ms"] * ms)
        flag = (flag + "+" if flag else "") + "onset_fallback"
    # 10-90 % rise
    thr90 = base + 0.9 * amp
    j = pk
    while j > i and ebase[j - off] > thr90:
        j -= 1
    rise_ms = (j - i) / ms if "onset_fallback" not in flag else np.nan   # 10-90 % rise time
    return dict(peak=pk, onset=i, amp=amp, rise_ms=rise_ms, flag=flag)


def make_window(x, onset, N, onset_frac, base_frac, invert):
    """Cut an N-sample window with the event onset at onset_frac*N; subtract the mean of the first
    base_frac of the window; multiply by -1 for outward (IPSC) events so every event looks inward.
    Returns (window float32, start) or (None, start) if it falls outside the trace / contains bad data."""
    start = onset - int(round(onset_frac * N))
    if start < 0 or start + N > len(x):
        return None, start
    w = x[start:start + N].astype(np.float64)
    if (not np.all(np.isfinite(w))) or np.any(np.abs(w) >= SENTINEL):
        return None, start
    w = w - w[: int(round(base_frac * N))].mean()
    if invert:
        w = -w
    return w.astype(np.float32), start
