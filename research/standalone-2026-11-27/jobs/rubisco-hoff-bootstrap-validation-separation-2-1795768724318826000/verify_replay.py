"""Recompute both full greedy trajectories with independent positional splitting."""
import hashlib
import json
from math import ceil

import numpy as np
from numpy.random import Generator, PCG64, RandomState

from analysis import ROOT, run, source
from archive_data import ARCHIVE


def indices(protocol, bootstrap, revealed, fraction, seed):
    n = len(revealed)
    assert len(set(revealed)) == n
    assert set(bootstrap) <= set(revealed)
    n_val = ceil(n * fraction)
    permutation = RandomState(seed).permutation(n)
    if protocol == 'released':
        training = bootstrap[permutation[n_val:]]
        validation = bootstrap[permutation[:n_val]]
    else:
        eligible = revealed[permutation[n_val:]]
        draws = Generator(PCG64(seed)).integers(0, len(eligible), size=len(eligible))
        training = eligible[draws]
        validation = revealed[permutation[:n_val]]
        assert len(set(validation)) == n_val
        assert set(training).isdisjoint(validation)
    assert len(training) == n - n_val and len(validation) == n_val
    return training, validation


def main():
    assert hashlib.sha256(ARCHIVE.read_bytes()).hexdigest() == (
        '77e277116975a59edc1517fba84cd82177a6c480cbafd41123ac6d46028f83a7')
    for name in ('active_learning_sim.py', 'active_learning_pubready.py'):
        code = source(name)
        assert code.index('boot = rng.choice(labeled_idx, size=len(labeled_idx), replace=True)') < code.index(
            'tr_b, va_b = train_test_split(boot, test_size=cfg.val_frac, random_state=rs)')
    observed = run(indices, 2)
    expected = json.loads((ROOT / 'results.json').read_text())
    assert expected == observed, 'Round coverage or split overlap differs from the saved computations'
    legacy = observed['released']
    clean = observed['disjoint']
    assert all(shared == 0 and repeated == 0 for _, _, repeated, shared in clean['fit_overlap'])
    assert all(shared > 0 for _, _, _, shared in legacy['fit_overlap'])
    assert legacy['endpoint_hits'] == clean['endpoint_hits']
    assert legacy['all_round_hits'] != clean['all_round_hits']
    print({arm: result['endpoint_hits'] for arm, result in observed.items()})


if __name__ == '__main__':
    main()
