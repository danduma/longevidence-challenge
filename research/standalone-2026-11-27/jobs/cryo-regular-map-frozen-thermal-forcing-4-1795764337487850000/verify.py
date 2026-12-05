"""Independently reproduce matched-reference trajectories and receipt metrics."""
import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from independent import (
    check_overlap_antecedent, independent_cloud, point_operator, prepare,
    scores_from_trace, solve_fixed,
)

ROOT = Path(__file__).resolve().parent
CONFIGS = [(level, order) for level in (0, 1) for order in (3, 4)]
NAMES = ('graded', 'uniform_strict', 'uniform_released_policy')


def read(relative):
    return json.loads((ROOT / relative).read_text())


def compare(level, order, actual):
    file = f'fixed-{level}-{order}.json'
    expected = read('matched-' + file)
    original = read('archive/' + file)
    for name in NAMES:
        np.testing.assert_allclose(actual['reference_shift_k'][name],
                                   expected['reference_shift_k'][name], atol=1e-9, rtol=0)
        for key in ('times', 'all', 'interior'):
            np.testing.assert_allclose(actual['scores'][name][key],
                                       expected['scores'][name][key], atol=5e-6, rtol=0)
    for cloud in ('all', 'interior'):
        for horizon in (12, 100):
            gaps = []
            for row in (original, actual):
                grade, strict, tuned = (
                    scores_from_trace(row['scores'][name][cloud], row['scores'][name]['times'], horizon)
                    for name in NAMES
                )
                gaps.append(grade - strict)
                assert np.all(tuned < np.minimum(grade, strict))
            key = f'{cloud}_{horizon}'
            np.testing.assert_allclose(gaps, [original['gaps'][key]['paired'],
                                              expected['gaps'][key]['paired']], atol=1e-5, rtol=0)
            sign = (-1, 1) if (level, order) == (1, 3) else (1, 1)
            assert np.all(np.array(gaps) * sign > 0)
            print(file, cloud, horizon, gaps, flush=True)



def check_summary():
    record = read('results.json')
    for level, order in CONFIGS:
        stem = f'fixed-{level}-{order}'
        summary = record[stem]
        original = read(f'archive/{stem}.json')
        matched = read(f'matched-{stem}.json')
        assert summary['reference_shift_k'] == matched['reference_shift_k']
        for cloud in ('all', 'interior'):
            for horizon in (12, 100):
                key = f'{cloud}_{horizon}'
                checked = []
                for label, row in (('original', original), ('matched', matched)):
                    graded, strict, tuned = (
                        scores_from_trace(row['scores'][name][cloud], row['scores'][name]['times'], horizon)
                        for name in NAMES
                    )
                    checked.append(graded - strict)
                    np.testing.assert_allclose(graded - strict, summary[key][f'{label}_kpa'],
                                               atol=1e-9, rtol=0)
                    if label == 'matched':
                        np.testing.assert_allclose(np.minimum(graded, strict) - tuned,
                                                   summary[key]['matched_tuned_lead_kpa'],
                                                   atol=1e-9, rtol=0)
                assert max(abs(checked[1] - checked[0])) < 0.016
    predecessor = read('sources/predecessor-results.json')['runs']
    assert len(record['baseline']) == 4
    for level in (0, 1):
        for order in (12, 20):
            stem = f'baseline-{level}-{order}'
            row = read(f'archive/{stem}.json')
            source = next(x for x in predecessor if x['family'] == 'regular'
                          and x['level'] == level and x['q'] == order)
            for name in NAMES:
                for key in ('times', 'all', 'interior'):
                    np.testing.assert_allclose(row['scores'][name][key], source['scores'][name][key],
                                               atol=5e-6, rtol=0)
            for cloud in ('all', 'interior'):
                for horizon in (12, 100):
                    grade, strict, tuned = (
                        scores_from_trace(row['scores'][name][cloud], row['scores'][name]['times'], horizon)
                        for name in NAMES
                    )
                    difference = grade - strict
                    np.testing.assert_allclose(difference, record['baseline'][stem][f'{cloud}_{horizon}'],
                                               atol=1e-9, rtol=0)
                    assert np.all(difference * (1 - 2 * level) > 0)
                    assert np.all(tuned < np.minimum(grade, strict))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--summary-only', action='store_true')
    parser.add_argument('configuration', nargs='*', type=int)
    args = parser.parse_args()
    if args.summary_only or not args.configuration:
        check_summary()
    if args.summary_only:
        return
    configs = [tuple(args.configuration)] if args.configuration else CONFIGS
    assert all(config in CONFIGS for config in configs)
    for line in (ROOT / 'inputs.sha256').read_text().splitlines():
        digest, path = line.split()
        assert sha256((ROOT / path).read_bytes()).hexdigest() == digest, path
    inputs = prepare()
    check_overlap_antecedent(inputs[0], inputs[1])
    cloud = independent_cloud()
    assert len(cloud[1]) == 41472 and cloud[3].sum() == 39664
    matrix, fallback = point_operator(inputs[0], cloud[1])
    for level, order in configs:
        actual = solve_fixed(level, order, inputs, cloud, matrix, fallback, matched=True)
        compare(level, order, actual)


if __name__ == '__main__':
    main()
