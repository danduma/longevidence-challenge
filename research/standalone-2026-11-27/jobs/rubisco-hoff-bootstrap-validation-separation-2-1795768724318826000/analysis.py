"""Run a fixed-budget, paired split-protocol control on released HOFF rows."""
import json
from pathlib import Path
from types import ModuleType
import sys
from zipfile import ZipFile

import numpy as np
import pandas as pd
from sklearn.preprocessing import StandardScaler

from archive_data import ARCHIVE, archive_data

ROOT = Path(__file__).resolve().parent
SPLIT = 'tr_b, va_b = train_test_split(boot, test_size=cfg.val_frac, random_state=rs)'


def source(filename):
    with ZipFile(ARCHIVE) as archive:
        name, = [name for name in archive.namelist() if name.endswith('/' + filename)]
        return archive.read(name).decode()


def simulator():
    code = source('active_learning_sim.py')
    assert code.count(SPLIT) == 1
    module = ModuleType('released_simulator')
    sys.modules[module.__name__] = module
    exec(compile(code.replace(SPLIT, 'tr_b, va_b = partition(boot, labeled_idx, cfg.val_frac, rs)'),
                 'active_learning_sim.py', 'exec'), module.__dict__)
    module.hash = lambda _: 0
    return module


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


def run(splitter, reps):
    sim = simulator()
    rows, truth, threshold, _ = archive_data()
    x, w = inputs(rows)
    feasible = truth[:, 1] >= threshold
    top_count = int(np.ceil(feasible.sum() * .05))
    assert top_count == 80
    cfg = sim.SimConfig(n_reps=reps, max_rounds=25, novelty_patience=26)
    learner = sim.XGBConfig(pca_dim=64, reg_lambda=10, nthread=4)
    output = {}
    for protocol in ('released', 'disjoint'):
        overlaps = []

        def partition(boot, revealed, frac, seed):
            train, val = splitter(protocol, boot, revealed, frac, seed)
            duplicates = np.isin(val, train)
            overlaps.append([len(revealed), len(val), int(duplicates.sum()),
                             len(set(val) & set(train))])
            return train, val

        sim.partition = partition
        trajectory = sim.simulate('HOFF', x, x, truth[:, 0], np.ones(len(x), dtype=bool),
                                  ['greedy'], cfg, learner, w, truth[:, 1], learner, w, threshold)
        endpoint = trajectory.groupby('rep').tail(1)
        assert len(overlaps) == reps * 50 and (endpoint.n_assayed == 1400).all()
        output[protocol] = {
            'endpoint_hits': np.rint(top_count * endpoint.recovery_top_5pct).astype(int).tolist(),
            'all_round_hits': np.rint(top_count * trajectory.recovery_top_5pct).astype(int).tolist(),
            'fit_overlap': overlaps,
        }
    assert np.array_equal(output['released']['all_round_hits'][::26],
                          output['disjoint']['all_round_hits'][::26])
    return output


def sklearn_partition(protocol, boot, revealed, frac, seed):
    from sklearn.model_selection import train_test_split
    if protocol == 'released':
        return train_test_split(boot, test_size=frac, random_state=seed)
    train, val = train_test_split(revealed, test_size=frac, random_state=seed)
    sampled = np.random.default_rng(seed).choice(train, len(train), replace=True)
    return sampled, val


if __name__ == '__main__':
    (ROOT / 'results.json').write_text(json.dumps(run(sklearn_partition, 2)) + '\n')
