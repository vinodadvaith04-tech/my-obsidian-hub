"""tl_model.py - model code shared by the training and evaluation scripts (needs TensorFlow/Keras 3).

The architecture is the official miniML one (docs/training/TL_training.ipynb, build_model). Weights of the
published model GC_lstm_model.h5 are loaded by layer order. Keras 3 cannot load that old file as a full model
(unknown LSTM class), so the model is rebuilt in code and only the weights are read; verify_base() checks that
this gives the same outputs as the original model.
"""
import numpy as np
from scipy import signal


def build_model(dropout=0.5, n_points=600):
    import tensorflow as tf
    from tensorflow.keras.layers import (Input, Conv1D, BatchNormalization, LeakyReLU, AveragePooling1D,
                                         Bidirectional, LSTM, Dense, Dropout)
    m = tf.keras.models.Sequential()
    m.add(Input(shape=(n_points, 1)))
    for f, k, p in [(32, 9, 3), (48, 7, 2), (64, 5, 2), (80, 3, None)]:
        m.add(Conv1D(f, k, padding="same")); m.add(BatchNormalization()); m.add(LeakyReLU())
        if p: m.add(AveragePooling1D(pool_size=p, strides=p))
    m.add(Bidirectional(LSTM(96, dropout=dropout), merge_mode="sum"))
    m.add(Dense(128, activation=LeakyReLU()))
    m.add(Dropout(dropout))
    m.add(Dense(1, activation="sigmoid"))
    return m


def load_base(path, dropout=0.5):
    m = build_model(dropout)
    m.load_weights(path)
    return m


def freeze_all_but_last4(model):
    """Official rule: last four layers (BiLSTM, Dense, Dropout, output) trainable, everything else frozen."""
    n = len(model.layers)
    for i, layer in enumerate(model.layers):
        layer.trainable = (i >= n - 4)
    return [l.name for l in model.layers if l.trainable]


def compile_model(model, lr, epsilon=1e-8):
    import tensorflow as tf
    model.compile(optimizer=tf.keras.optimizers.Adam(learning_rate=lr, epsilon=epsilon, amsgrad=True),
                  loss=tf.keras.losses.BinaryCrossentropy(),
                  metrics=[tf.keras.metrics.BinaryAccuracy(name="acc"), tf.keras.metrics.AUC(name="auc")])
    return model


def prepare(windows, n_points=600):
    """800-sample (40 ms) windows -> 600 points (scipy.signal.resample, as at detection) -> min-max per window."""
    w = signal.resample(np.asarray(windows, dtype=np.float64), n_points, axis=1)
    mn, mx = w.min(1, keepdims=True), w.max(1, keepdims=True)
    return ((w - mn) / (mx - mn + 1e-12)).astype(np.float32)[..., None]


def auc_score(y, p):
    """Rank-based AUC (no sklearn needed)."""
    y = np.asarray(y).astype(bool); p = np.asarray(p, dtype=float)
    order = np.argsort(p); ranks = np.empty(len(p)); ranks[order] = np.arange(1, len(p) + 1)
    for v in np.unique(p[np.r_[False, np.diff(p[order]) == 0] | np.r_[np.diff(p[order]) == 0, False]]):
        ranks[p == v] = ranks[p == v].mean()
    n1, n0 = y.sum(), (~y).sum()
    return float((ranks[y].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def verify_base(model, ref_npz, tol=1e-3):
    """Compare the rebuilt base model with stored outputs of the original model (made with tf_keras, 14 Dec)."""
    r = np.load(ref_npz)
    out = model.predict(r["x"], verbose=0).ravel()
    d = float(np.max(np.abs(out - r["y"])))
    return d, d < tol
