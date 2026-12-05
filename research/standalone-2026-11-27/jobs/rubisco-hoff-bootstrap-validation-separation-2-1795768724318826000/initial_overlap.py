"""Audit first-round overlap under the manifest-named simulator's seed schedule."""
import argparse
import hashlib
import json

import numpy as np
from sklearn.model_selection import train_test_split

from analysis import ROOT, source
from archive_data import archive_data


def calculate(pool_size, verify=False):
    code = source('active_learning_pubready.py')
    for literal in ('base_seed = seed0 + 100000*rep', 'seed0=777', 'default="delta_direct"',
                    'base_seed + 1000*t', 'base_seed + 2000*t', 'seed_base + 10007*m',
                    '"--xgb_ens", type=int, default=5', 'mod=100000'):
        assert literal in code, literal
    digest = hashlib.md5(b'HOFF_delta_direct|xgb|greedy', usedforsecurity=False).digest()
    offset = int.from_bytes(digest[:8], 'little') % 100000
    records = []
    for rep in range(10):
        base = 777 + 100000 * rep
        initial = np.sort(np.random.default_rng(base).choice(pool_size, 200, replace=False))
        rng = np.random.default_rng(base + offset)
        for model, term in [('objective', 1000), ('constraint', 2000)]:
            for member in range(5):
                seed = base + term + 10007 * member
                if verify:
                    sampled = rng.integers(0, 200, size=200)
                    p = np.random.RandomState(seed).permutation(200)
                    val = sampled[p[:20]]
                    mask = np.bincount(sampled[p[20:]], minlength=200) > 0
                    n_copies = int(mask[val].sum())
                    n_rows = int(np.count_nonzero(mask & (np.bincount(val, minlength=200) > 0)))
                else:
                    sampled = rng.choice(initial, size=200, replace=True)
                    tr, val = train_test_split(sampled, test_size=.10, random_state=seed)
                    n_copies = int(np.isin(val, tr).sum())
                    n_rows = len(set(tr) & set(val))
                records.append([rep, model, member, n_copies, n_rows])
    return {'columns': ['rep', 'model', 'member', 'shared_validation_positions',
                        'distinct_shared_rows'], 'fits': records}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--verify', action='store_true')
    args = parser.parse_args()
    rows, _, _, _ = archive_data()
    assert len(rows) == 14331
    observed = calculate(len(rows), args.verify)
    path = ROOT / 'initial-overlap.json'
    if args.verify:
        assert observed == json.loads(path.read_text())
        assert all(r[-1] > 0 for r in observed['fits'])
    else:
        path.write_text(json.dumps(observed) + '\n')
    fits = observed['fits']
    print(f'{sum(r[-1] > 0 for r in fits)}/{len(fits)} affected fits, '
          f'{sum(r[-2] for r in fits)}/{20*len(fits)} affected validation positions')


if __name__ == '__main__':
    main()
