"""Independently reconstruct pools, fits, and weighted checks from source counts."""
import csv
import hashlib
import json
import math
from collections import Counter, defaultdict
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent
SOURCES = ROOT / "sources"


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def fit(predictors, targets):
    """Modified Gram-Schmidt least squares, independent of production solver."""
    basis, diagonal = [], []
    for column in zip(*predictors):
        remainder = list(column)
        coefficients = []
        for unit in basis:
            projection = math.fsum(a * b for a, b in zip(remainder, unit))
            coefficients.append(projection)
            remainder = [a - projection * b for a, b in zip(remainder, unit)]
        length = math.sqrt(math.fsum(v * v for v in remainder))
        diagonal.append([*coefficients, length])
        basis.append([v / length for v in remainder])
    weights = [math.fsum(a * b for a, b in zip(unit, targets)) for unit in basis]
    for j in reversed(range(len(weights))):
        weights[j] /= diagonal[j][j]
        for i in range(j):
            weights[i] -= diagonal[j][i] * weights[j]
    return lambda row: math.fsum(a * b for a, b in zip(row, weights))


def read_counts():
    schedule = {}
    for row in csv.DictReader((SOURCES / 'samples.csv').open()):
        if row['condition'] == 'CL_N2':
            schedule[int(row['replicate']), row['time']] = row['sample'].replace('highN', 'sample')
    samples = [[schedule[i, t] for t in ('0', '3.7', '8.6', '10.1')] for i in range(1, 8)]
    require(sorted(set(i for i, _ in schedule)) == list(range(1, 9)), 'eight channels')
    require(len(schedule) == 30 and len(set(sum(samples, []))) == 28, 'timepoint support')
    wt, mutant = {}, [defaultdict(Counter), defaultdict(Counter)]
    for row in csv.DictReader((SOURCES / 'all_counts.tsv').open(), delimiter='\t'):
        name, label = row['sgRNA'], row['Gene']
        counts = {sample: int(row[sample]) for sample in sum(samples, [])}
        if label == 'WT':
            require(name not in wt, 'duplicate WT barcode')
            wt[name] = counts
        arm = int(hashlib.sha256(name.encode()).hexdigest()[1], 16) % 2
        mutant[arm][label].update(counts)
    return samples, wt, mutant


def make_buckets(wt, seed):
    buckets = [defaultdict(Counter), defaultdict(Counter)]
    for name, reads in wt.items():
        digest = hashlib.sha256((str(seed) + ':' + name).encode()).hexdigest()
        arm = int(digest[1], 16) % 2
        key = 'WT' if int(digest[3], 16) % 4 == 0 else int(digest[5], 16)
        buckets[arm][key].update(reads)
    for sample in next(iter(wt.values())):
        require(sum(counts[sample] for arm in buckets for counts in arm.values())
                == sum(counts[sample] for counts in wt.values()), 'WT count conservation')
    return buckets


def design(buckets, samples):
    indexed = {}
    for side, bucket in enumerate(buckets):
        for channel, names in enumerate(samples):
            for key, counts in bucket.items():
                a, _, c, _ = [counts[n] for n in names]
                if key == 'WT' or min(a, c) < 25:
                    continue
                ratios = [math.log(counts[n]+.5) - math.log(bucket['WT'][n]+.5) for n in names]
                x = (ratios[1]-ratios[0]) / 3.7 * 1.5
                y = ratios[3]-ratios[2]
                depth = math.log(min(a, c))
                boundaries = (50, 100, 200)
                cell = tuple(sum(value >= edge for edge in boundaries) for value in (a, c))
                indexed[side, channel, key] = ((1, x, x*x, depth, math.log(c), x*depth), y, cell)
    return indexed


def predict(indexed, test_side, hold):
    source_side = 1-test_side
    training = [(x, y) for (s, j, _), (x, y, _) in indexed.items()
                if s == source_side and j != hold]
    x, y = zip(*training)
    model = fit(x, y)
    depth = fit([(1, v[3], v[4]) for v in x], y)
    history = defaultdict(list)
    result = defaultdict(list)
    for (s, j, key), (x, y, _) in indexed.items():
        if j != hold:
            history[s, key].append((y-model(x), y))
    for (s, j, key), (x, y, cell) in indexed.items():
        if (s, j) != (test_side, hold):
            continue
        own = history[s, key]
        other = history[source_side, key]
        if len(own) < 2 or len(other) < 2:
            continue
        er = y-model(x)
        a, own_late = map(mean, zip(*own))
        b, other_late = map(mean, zip(*other))
        result[cell].append((er, a, b, y, y-x[1], y-depth((1, x[3], x[4])),
                             er-a*.25, er-b*.25, y-own_late, y-other_late))
    return result


def independently_summarize(groups, target):
    mass = sum(target.values())

    def moment(func):
        return math.fsum(target[cell]*mean(func(row) for row in groups[cell])
                         for cell in target)/mass

    def correlation(index):
        mu, nu = moment(lambda z: z[0]), moment(lambda z: z[index])
        return moment(lambda z: (z[0]-mu)*(z[index]-nu)) / math.sqrt(
            moment(lambda z: (z[0]-mu)**2)*moment(lambda z: (z[index]-nu)**2))

    columns = {'flexible': 0, 'zero': 3, 'constant': 4, 'depth_only': 5,
               'same_quarter': 6, 'disjoint_quarter': 7, 'same_late_mean': 8, 'disjoint_late_mean': 9}
    return {'n': sum(len(groups[cell]) for cell in target), 'same_r': correlation(1),
            'disjoint_r': correlation(2),
            'rmse': {name: math.sqrt(moment(lambda z: z[i]**2)) for name, i in columns.items()}}


def check(actual, saved, label):
    if isinstance(actual, dict):
        require(actual.keys() == saved.keys(), label + ' keys')
        for key in actual:
            check(actual[key], saved[key], label + '.' + key)
    else:
        require(math.isclose(actual, saved, abs_tol=1e-9, rel_tol=1e-8),
                f'{label}: computed {actual}, saved {saved}')


def main():
    for name, digest in {
        'samples.csv': 'f813f90ef24be58ec3a170e2d133021a7f8e6e7104f78e4352cce9ac03c38b78',
        'all_counts.tsv': 'a7846baad88113a1a3220bb6dde793d330b5ff7dba146b4eb095c16f4c8c87b7',
    }.items():
        require(hashlib.sha256((SOURCES / name).read_bytes()).hexdigest() == digest, name)
    samples, wt, mutant = read_counts()
    record = json.loads((ROOT / 'results.json').read_text())
    require(record['samples'] == samples and record['wt_rows'] == len(wt) == 5990, 'sample mapping')
    require(record['pools_per_arm'] == 16 and len(record['partitions']) == 32, 'design')
    folds = [(s, i) for s in (0, 1) for i in range(7)]
    m_design = design(mutant, samples)
    m_folds = [predict(m_design, *fold) for fold in folds]
    verified = []
    for seed, saved in enumerate(record['partitions']):
        require(len(saved) == len(folds), 'fold count')
        w_design = design(make_buckets(wt, seed), samples)
        for fold, m, expected in zip(folds, m_folds, saved):
            w = predict(w_design, *fold)
            target = {cell: len(m[cell]) for cell in w.keys() & m.keys()}
            actual = {'mutant_matched_fraction': sum(target.values())/sum(map(len, m.values())),
                      'cells': len(target), 'wt': independently_summarize(w, target),
                      'mutant': independently_summarize(m, target)}
            check(actual, expected, f'partition {seed}, fold {fold}')
            verified.append(actual)
    same = mean(x['wt']['same_r'] for x in verified)
    disjoint = mean(x['wt']['disjoint_r'] for x in verified)
    require(same > .25 and abs(disjoint) < .10, 'WT recurrence contrast')
    print(f'Verified {len(verified)} paired fold records. WT mean r: {same:.4f} reused, {disjoint:.4f} disjoint.')


if __name__ == '__main__':
    main()
