"""Test the documented HOFF seed schedule and build a random-trace geometry gate."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from archive_data import archive_data

ROOT = Path(__file__).resolve().parent
OFFSETS = (9866, 9033)  # Independently verified against outcome traces by verify.py.
ATOL = 1e-4
RTOL = 1e-5


def analyze(matrix=None):
    rows, truth, threshold, traces = archive_data()
    ids = np.array([row['variant_id'] for row in rows])
    objective, constraint = truth.T
    feasible = constraint >= threshold
    ranked = np.flatnonzero(feasible)
    ranked = ranked[np.argsort(objective[ranked])]
    targets = [ranked[-int(np.ceil(len(ranked) * f)):] for f in (.01, .05)]
    mutations = [set(s[5:].split(',')) if s != 'HOFF|WT' else set() for s in ids]
    tokens = {token: index for index, token in enumerate(sorted(set.union(*mutations)))}
    indicators = [sum(1 << tokens[token] for token in row) for row in mutations]
    pool = np.arange(len(ids))
    alternate_pool = np.array([
        i for i, row in enumerate(rows)
        if all(row[k] and np.isfinite(float(row[k])) for k in ('n_mut', 'hoff_fitness_O2'))
    ])
    np.testing.assert_array_equal(alternate_pool, pool)

    def outcome(selected):
        best = float(objective[selected[feasible[selected]]].max())
        return (best, *(np.isin(t, selected).sum() / len(t) for t in targets))

    def archived_outcome(row):
        return tuple(float(row[k]) for k in ('best_so_far', 'recovery_top_1pct', 'recovery_top_5pct'))

    geometry = None
    if matrix is not None:
        from sklearn.decomposition import PCA
        from sklearn.preprocessing import StandardScaler

        with np.load(matrix, allow_pickle=False) as data:
            np.testing.assert_array_equal(data['ids'], ids)
            raw = data['emb']
        assert raw.shape == (len(ids), 1280) and np.isfinite(raw).all()
        geometry = PCA(n_components=64, random_state=0, svd_solver='randomized').fit_transform(
            StandardScaler().fit_transform(raw.astype(np.float32))
        )

    output = []
    for trace, offset in zip(traces, OFFSETS):
        random = sorted((r for r in trace if r['dataset'] == 'HOFF' and r['strategy'] == 'random'),
                        key=lambda r: (int(r['rep']), int(r['round'])))
        later_errors, raw_errors, geometry_pass, failures = [], [], 0, []
        scaled_matches = 0
        seed_matches = 0
        for row in random:
            rep, t = int(row['rep']), int(row['round'])
            expected = archived_outcome(row)
            if t == 0:
                init = np.random.default_rng(777 + 100000 * rep).choice(pool, 200, replace=False)
                seed_matches += bool(np.allclose(outcome(init), expected, atol=1e-7, rtol=0))
                selected = np.random.default_rng(100000 + rep).choice(pool, 200, replace=False)
                rng = np.random.default_rng(100000 + rep + offset)
            else:
                batch = rng.choice(pool[~np.isin(pool, selected)], 48, replace=False)
                archived = float(row['novelty_median'])
                indicator = float(np.median([
                    np.sqrt(min((indicators[i] ^ indicators[j]).bit_count() for j in selected))
                    for i in batch
                ]))
                if t == 1:
                    indicator_base = indicator
                scaled = indicator / indicator_base * float(row['baseline_novelty'])
                if t > 1:
                    later_errors.append(abs(scaled - archived))
                    scaled_matches += bool(np.isclose(scaled, archived, atol=ATOL, rtol=RTOL))
                raw_errors.append(abs(indicator - archived))
                if geometry is not None:
                    a, b = geometry[batch], geometry[np.sort(selected)]
                    d2 = (a*a).sum(1)[:, None] + (b*b).sum(1) - 2.0 * (a @ b.T)
                    novelty = float(np.median(np.sqrt(np.maximum(d2, 0).min(1))))
                    matched = bool(np.isclose(novelty, archived, atol=ATOL, rtol=RTOL))
                    geometry_pass += matched
                    if not matched:
                        failures.append([rep, t, novelty, archived])
                selected = np.concatenate([selected, batch])
            assert len(selected) == int(row['n_assayed'])
            np.testing.assert_allclose(outcome(selected), expected, atol=1e-7, rtol=0)
        output.append({
            'offset': offset,
            'outcome_rows_matched': len(random),
            'pubready_initial_rows_matched': seed_matches,
            'initial_rows': len(random) - len(raw_errors),
            'novelty_rows': len(raw_errors),
            'raw_indicator_median_absolute_error': float(np.median(raw_errors)),
            'first_round_scaled_indicator_later_matches': scaled_matches,
            'scaled_indicator_later_median_absolute_error': float(np.median(later_errors)),
            'later_novelty_rows': len(later_errors),
            'embedding_novelty_rows_matched': geometry_pass if geometry is not None else None,
            'first_embedding_mismatch': failures[0] if failures else None,
        })
    return {
        'pool_id_sha256': hashlib.sha256('\n'.join(ids).encode()).hexdigest(),
        'archives': output,
    }


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--embeddings', type=Path)
    parser.add_argument('--archive', choices=('manifest', 'readme'), default='manifest')
    args = parser.parse_args()
    result = analyze(args.embeddings)
    print(json.dumps(result, indent=2))
    if args.embeddings and result['archives'][args.archive == 'readme']['first_embedding_mismatch']:
        raise SystemExit(1)
