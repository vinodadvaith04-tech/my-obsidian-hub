# Transfer learning of miniML for Cs-gluconate recordings - scripts

Master copy: `Ephys pilot & practice/analysis/TL/scripts/`. Mirror: Obsidian `Programming/ephys_TL`.
All settings live in `../00_tl_config.json`. Outputs go to `../tl_dataset/` (and later `../models/`, `../results/`).
Environment: the Mac VM python (numpy, pandas, pyabf, h5py, matplotlib, openpyxl) for 01-02;
`~/miniml_env_tf/bin/python` (TensorFlow 2.20.0, Keras 3.10.0) for 03-07.

| # | Script | Status | What it does |
|---|--------|--------|--------------|
| - | `tl_common.py` | done | Shared helpers: config, file lookup via master, audit tables, onset refinement, window cutting |
| 01 | `01_build_windows.py` | done (14 Dec) | Builds the 40 ms window dataset from the audit: positives (all audited Cs events, found and missed), hard negatives (false detector markers), event-free negatives (~1:1). `--kglu` builds the K-Glu EPSC backup set; `--contact-sheet-only` redraws the alignment sheet |
| 02 | `02_split.py` | done (14 Dec) | Random split 70/15/15 by audited 3 s window (val/test only from random-stratum windows), fixed seed, shared-sample check |
| 03 | `03_train_tl.py` | written, tested (14 Dec) | Transfer learning (last 4 layers), lr grid {1e-6,1e-5,1e-4}, with/without K-Glu EPSC; logs weight change and timing |
| 04 | `04_eval_windows.py` | written, tested (14 Dec) | Window-level loss/accuracy/AUC; threshold choice on validation |
| 05 | `05_eval_detection.py` | planned | Event-level recall/precision vs audit truth, original vs new model, both Hann settings |
| 06 | `06_summarise.py` | planned | Tables/figures by event type, rise, amplitude, neighbour distance, cell |
| 07 | `07_final_test.py` | planned | One-time scoring of the held-out test windows (refuses to run unless config `frozen` is true) |
| 08 | `08_model_card.py` | planned | Model card + settings hash |

## Run (step 01)
    cd "Ephys pilot & practice/analysis/TL"
    python scripts/01_build_windows.py          # Cs-gluconate, ~25 s
    python scripts/01_build_windows.py --kglu   # K-Glu EPSC backup set, ~15 s

## Window recipe (version 1)
40 ms = 800 samples at 20 kHz; onset at 1/8 of the window; mean of the first 10 % subtracted; outward (IPSC-like) events
multiplied by -1 so every event looks inward. Onset: 5-sample moving average, peak within +-3 ms (clicks/miniML) or +-5 ms
(old detector) of the audited time, baseline = median 10-5 ms before the peak (lowest point in the 8 ms before the peak if the
event sits on an earlier event's tail, flagged `foot_baseline`), onset = last sample at or below baseline + 10 % of amplitude.
Skipped audit windows (note "skip") are never used.

## Also
- `tl_model.py`: model code (official architecture rebuilt in Keras 3, weights read from `GC_lstm_model.h5`, last-4-layer freezing, preprocessing = resample 800 -> 600 + per-window min-max, rank AUC). `verify_base()` checks the rebuilt model against stored outputs of the original (`tl_dataset/base_model_reference.npz`, made with tf_keras): max difference 1.2e-7.
- `run_train_grid.sh`: baseline scoring + six training runs (lr 1e-6/1e-5/1e-4, with and without K-Glu EPSC) + validation scoring, logs in `logs/`.
- `run_train_extra.sh`: extends the learning-rate grid with 3e-4 and 1e-3 (with/without K-Glu), added 14 Dec because 1e-4 was best and sat at the top edge of the grid.
- `run_train_extra2.sh`: lr 3e-3 (with/without K-Glu) and seeds 2 and 3 of lr 1e-3 (run-to-run noise).
- `05_eval_detection.py` (TF): full miniML detection on the audit windows of a split (+-0.5 s context, directions as shown in the audit); network run once, thresholds x Hann settings repeated cheaply. `06_summarise.py` (pandas only): event-level recall/precision vs audit truth with window-bootstrap intervals, breakdown by type/rise/amplitude/neighbours.
- `07_mine_hard_negatives.py` (TF): a model's false detections on the TRAIN audit windows become extra negative training windows (`03_train_tl.py --mined mined_round1`). Added 14 Dec after the event-level check on 3 validation windows showed many false detections on slow baseline wiggles.
- `run_round1.sh`: event-level baseline + mining round 1 + retraining + event-level scoring of the new models (1-1.5 h).
