"""Independently replay positional random draws and check the geometry blind spot."""
import csv
import hashlib
import io
import json
import math
from pathlib import Path
from zipfile import ZipFile

import numpy as np

ROOT = Path(__file__).resolve().parent
ZIP = ROOT / 'sources/version3.zip'
EXPECTED = '77e277116975a59edc1517fba84cd82177a6c480cbafd41123ac6d46028f83a7'
OBJ = 'hoff_delta_O2_minus_N2'
CON = 'hoff_fitness_N2'


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def verify():
    require(hashlib.sha256(ZIP.read_bytes()).hexdigest() == EXPECTED, 'archive checksum')
    with ZipFile(ZIP) as archive:
        def records(suffix):
            filename, = [n for n in archive.namelist() if n.endswith('/' + suffix)]
            return list(csv.DictReader(io.StringIO(archive.read(filename).decode())))

        inputs = records('rubisco_datasets_embed_input.csv')
        source = {r['variant_id']: r for r in records('rubisco_datasets_merged.csv')}
        order = []
        truth = []
        for row in inputs:
            identifier = row['variant_id']
            label = source[identifier]
            if label['dataset_id'] == 'HOFF' and label['has_stop'] == 'False':
                if label[OBJ] and label[CON]:
                    pair = float(label[OBJ]), float(label[CON])
                    if all(map(math.isfinite, pair)):
                        order.append(identifier)
                        truth.append(pair)
        cutoff = truth[order.index('HOFF|WT')][1] - .1
        score, constraint = np.asarray(truth, dtype=np.float32).T
        indices = set(range(len(order)))
        feasible = {i for i in indices if constraint[i] >= cutoff}
        ranked = sorted(feasible, key=lambda i: score[i], reverse=True)
        targets = [set(ranked[:math.ceil(len(ranked) * p)]) for p in [.05, .01]]
        for target in targets:
            weakest = min(score[i] for i in target)
            require(not any(score[i] == weakest for i in feasible - target), 'tied target boundary')

        def counts(group):
            return dict(zip(('pool', 'feasible', 'top_5pct', 'top_1pct'),
                            (len(group & b) for b in [indices, feasible, *targets])))

        result = {'denominators': counts(indices), 'archives': {}}
        combined_seen, combined_queries = set(), set()
        directories = {
            'manifest': ('results/results_active_learning_pubready', 10, 9866),
            'readme': ('code/AI_CHEM_code/results_active_learning_pubready_xgb', 20, 9033),
        }
        for name, (directory, reps, offset) in directories.items():
            trace = {(int(r['rep']), int(r['round'])): r
                     for r in records(directory + '/active_learning_rounds.csv')
                     if r['dataset'] == 'HOFF' and r['strategy'] == 'random'}
            require(len(trace) == reps * 26, 'archived row count')
            seen, queries = set(), set()
            for rep in range(reps):
                selected = set(np.random.default_rng(100000 + rep).choice(len(order), 200, replace=False))
                remaining = np.array(sorted(indices - selected))
                stream = np.random.default_rng(100000 + rep + offset)
                for step in range(26):
                    if step > 0:
                        positions = stream.choice(len(remaining), 48, replace=False)
                        batch = set(remaining[positions])
                        remaining = np.delete(remaining, positions)
                        queries.update(batch)
                        selected.update(batch)
                    row = trace[rep, step]
                    require(len(selected) == int(row['n_assayed']), 'archive budget')
                    require(math.isclose(max(score[i] for i in selected & feasible),
                                         float(row['best_so_far']), abs_tol=1e-7), 'archive best')
                    for tier, target in zip((5, 1), targets):
                        expected = float(row[f'recovery_top_{tier}pct'])
                        require(math.isclose(len(selected & target) / len(target), expected,
                                             abs_tol=1e-7), 'archive recovery')
                seen.update(selected)
            combined_seen.update(seen)
            combined_queries.update(queries)
            result['archives'][name] = {
                'outcome_rows_checked': len(trace),
                'never_assayed': counts(indices - seen),
                'never_novelty_query': counts(indices - queries),
            }

    unseen = indices - combined_seen
    top5 = targets[0]
    hit, other = min(unseen & top5), min(unseen & (feasible - top5))
    permutation = np.arange(len(order))
    permutation[[hit, other]] = permutation[[other, hit]]
    for row in combined_seen:
        require(permutation[row] == row, 'transposition must fix all observed geometry rows')
    require(set(permutation[sorted(top5)]) != top5, 'transposition changes hit geometry')
    result['union'] = {'never_assayed': counts(unseen),
                       'never_novelty_query': counts(indices - combined_queries)}
    require(result == json.loads((ROOT / 'results.json').read_text()), 'saved result mismatch')
    print('Verified 780 outcome rows, direct geometry coverage, and a hit/nonhit transposition.')


if __name__ == '__main__':
    verify()
