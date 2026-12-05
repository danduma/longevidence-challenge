"""Measure direct row coverage of the released random-trace geometry gate."""
import json
from pathlib import Path

import numpy as np

from archive_data import archive_data

OFFSETS = (9866, 9033)
NAMES = ('manifest', 'readme')


def analyze():
    rows, truth, threshold, traces = archive_data()
    pool = np.arange(len(rows))
    objective, constraint = truth.T
    feasible = pool[constraint >= threshold]
    ranked = feasible[np.argsort(objective[feasible])]
    top1 = ranked[-int(np.ceil(len(ranked) * .01)):]
    top5 = ranked[-int(np.ceil(len(ranked) * .05)):]

    def counts(mask):
        return {
            'pool': int(mask.sum()),
            'feasible': int(mask[feasible].sum()),
            'top_5pct': int(mask[top5].sum()),
            'top_1pct': int(mask[top1].sum()),
        }

    payload = {'denominators': counts(np.ones(len(pool), dtype=bool)), 'archives': {}}
    observed = np.zeros(len(pool), dtype=bool)
    all_queries = np.zeros(len(pool), dtype=bool)
    for name, trace, offset in zip(NAMES, traces, OFFSETS):
        random = [row for row in trace if row['dataset'] == 'HOFF' and row['strategy'] == 'random']
        all_seen = np.zeros(len(pool), dtype=bool)
        queries = np.zeros(len(pool), dtype=bool)
        for row in random:
            rep, step = int(row['rep']), int(row['round'])
            if step == 0:
                selected = np.random.default_rng(100000 + rep).choice(pool, 200, replace=False)
                rng = np.random.default_rng(100000 + rep + offset)
            else:
                batch = rng.choice(pool[~np.isin(pool, selected)], 48, replace=False)
                queries[batch] = True
                selected = np.concatenate((selected, batch))
            assert len(selected) == int(row['n_assayed'])
            assert np.isclose(objective[selected[constraint[selected] >= threshold]].max(),
                              float(row['best_so_far']), atol=1e-7, rtol=0)
            for tier, targets in ((1, top1), (5, top5)):
                assert np.isclose(np.isin(targets, selected).mean(),
                                  float(row[f'recovery_top_{tier}pct']), atol=1e-7, rtol=0)
            all_seen[selected] = True
        observed |= all_seen
        all_queries |= queries
        payload['archives'][name] = {
            'outcome_rows_checked': len(random),
            'never_assayed': counts(~all_seen),
            'never_novelty_query': counts(~queries),
        }

    payload['union'] = {
        'never_assayed': counts(~observed),
        'never_novelty_query': counts(~all_queries),
    }
    return payload


if __name__ == '__main__':
    Path(__file__).with_name('results.json').write_text(json.dumps(analyze(), indent=2) + '\n')
