"""Indicator features and weights reused from the split-first control."""
import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler


def inputs(rows):
    meta = pd.DataFrame(rows)
    tokens = [set(row[5:].split(',')) if row != 'HOFF|WT' else set()
              for row in meta.variant_id]
    vocabulary = sorted(set.union(*tokens))
    columns = {key: i for i, key in enumerate(vocabulary)}
    x = np.zeros((len(rows), len(columns)), dtype=np.float32)
    for i, mutations in enumerate(tokens):
        x[i, [columns[m] for m in mutations]] = 1
    depth = meta.n_mut.astype(np.float32).to_numpy()
    x = np.column_stack((x, StandardScaler().fit_transform(np.column_stack((depth, depth**2)))))
    barcodes = [pd.to_numeric(meta['hoff_n_barcodes_' + c], errors='coerce').to_numpy()
                for c in ('O2', 'N2')]
    errors = [pd.to_numeric(meta['hoff_lfcSE_last_mean_' + c], errors='coerce').to_numpy()
              for c in ('O2', 'N2')]
    counts = [np.maximum(np.where(np.isfinite(a), a, 1), 1) for a in barcodes]
    filled = [np.where(np.isfinite(a), a, np.nanmedian(a)) for a in errors]
    precision = 1 / (filled[0] ** 2 + filled[1] ** 2 + 1e-6)
    precision /= np.nanmedian(precision) + 1e-12
    w = np.log1p(np.minimum(*counts)) * precision
    w = np.where(np.isfinite(w), w, 1)
    return x, np.clip(w / (w.mean() + 1e-12), .25, 4).astype(np.float32)
