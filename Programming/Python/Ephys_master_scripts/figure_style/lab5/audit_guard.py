"""audit_guard.py - one place that decides which audit windows may be counted.

A window is AUDITED only if you filled in at least one label column (miniML_missed / miniML_false_ids / old_missed /
old_false_ids). Windows you skipped (note 'skip') or never opened have all label columns empty: they have NO truth, so
counting their markers would turn every marker into a false positive. Every analysis must use these functions.
"""
import pandas as pd
LABEL_COLS = ['miniML_missed', 'miniML_false_ids', 'old_missed', 'old_false_ids']

def audited_windows(xlsx, verbose=True):
    L = pd.read_excel(xlsx, 'audit_labels')
    cols = [c for c in LABEL_COLS if c in L.columns]
    has = L[cols].apply(lambda s: s.notna() & (s.astype(str).str.strip() != '')).any(axis=1)
    aud = set(L.loc[has, 'window'])
    if verbose:
        skipped = sorted(set(L.window) - aud)
        print(f'audit guard: {len(aud)} audited windows, {len(skipped)} skipped/unaudited windows excluded:', skipped)
    return aud

def only_audited(df, xlsx, col='window'):
    aud = audited_windows(xlsx)
    out = df[df[col].isin(aud)].copy()
    assert out[col].isin(aud).all()
    return out
