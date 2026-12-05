"""Independently reconstruct the main and barcode-split forecasts from source."""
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


def make_rows(counter, sample_set, threshold):
    reference = [math.log(counter["WT", sample] + 0.5) for sample in sample_set]
    rows = {}
    variants = {v for v, s in counter if s == sample_set[0]} - {"WT"}
    for v in variants:
        raw = [counter[v, sample] for sample in sample_set]
        smallest = min(raw[0], raw[2])
        if smallest < threshold:
            continue
        a, b, c, d = [math.log(value + .5) - wt for value, wt in zip(raw, reference)]
        x = (b - a) / 3.7 * 1.5
        level = math.log(smallest)
        rows[v] = ((1, x, x*x, level, math.log(raw[2]), x*level), d - c, raw)
    return rows


def verify_predictions(folds, source, saved, split=False):
    def close(actual, expected, label):
        require(math.isclose(actual, expected, rel_tol=1e-8, abs_tol=1e-9),
                f"{label}: computed {actual}, recorded {expected}")

    for i, test in enumerate(folds):
        training = [bucket for j, bucket in enumerate(source) if j != i]
        predictors = [x for bucket in training for x, _, _ in bucket.values()]
        targets = [y for bucket in training for _, y, _ in bucket.values()]
        flexible = fit(predictors, targets)
        affine = fit([x[:2] for x in predictors], targets)
        per_variant = defaultdict(list)
        for bucket in training:
            for variant, (x, y, _) in bucket.items():
                per_variant[variant].append((y, y - flexible(x)))

        errors = defaultdict(list)
        pairs = []
        baseline = mean(targets)
        close(len(test), saved[i]["n"], "eligible")
        close(sum(min(raw[1], raw[3]) < 10 for _, _, raw in test.values()),
              saved[i]["end_under_10"], "low endpoint coverage")
        for variant, (x, y, _) in test.items():
            shared_error = y - flexible(x)
            for name, prediction in [('zero', 0), ('global_mean', baseline), ('constant', x[1]),
                                     ('affine', affine(x[:2])), ('flexible', flexible(x))]:
                errors[name].append(y - prediction)
            history = per_variant[variant]
            if len(history) < 2:
                continue
            reference, correction = map(mean, zip(*history))
            pairs.append((shared_error, correction))
            errors["matched_flexible"].append(shared_error)
            errors["matched_residual"].append(shared_error - correction)
            errors["matched_quarter_residual"].append(shared_error - correction / 4)
            errors["matched_late_mean"].append(y - reference)
            if split:
                own_history = [bucket[variant] for j, bucket in enumerate(folds)
                               if j != i and variant in bucket]
                if len(own_history) >= 2:
                    own = mean(target - flexible(features) for features, target, _ in own_history)
                    errors["paired_flexible"].append(shared_error)
                    errors["paired_same_quarter"].append(shared_error - own / 4)
                    errors["paired_disjoint_quarter"].append(shared_error - correction / 4)

        close(len(pairs), saved[i]["matched"], "matched coverage")
        close(len(errors["paired_flexible"]), saved[i]["paired"], "common split coverage")
        v, w = zip(*pairs)
        vc, wc = mean(v), mean(w)
        product = math.fsum((a - vc) * (b - wc) for a, b in pairs)
        norm = math.sqrt(sum((a - vc)**2 for a in v) * sum((b - wc)**2 for b in w))
        close(product / norm, saved[i]["residual_correlation"], "residual correlation")
        for name, values in errors.items():
            if values:
                close(math.sqrt(mean(v*v for v in values)), saved[i]["rmse"][name], name)
                close(mean(abs(v) for v in values), saved[i]["mae"][name], name + " MAE")
                ordered = sorted(map(abs, values))
                close(ordered[round(.9 * (len(ordered) - 1))],
                      saved[i]["abs_error_p90"][name], name + " 90th percentile")


def main():
    for name, expected in {
        "samples.csv": "f813f90ef24be58ec3a170e2d133021a7f8e6e7104f78e4352cce9ac03c38b78",
        "all_counts.tsv": "a7846baad88113a1a3220bb6dde793d330b5ff7dba146b4eb095c16f4c8c87b7",
        "selected.fa": "adcf2d903b5f022d7c7a5d31dafcf0be59736c973f083c432325f638a842c80a",
    }.items():
        require(hashlib.sha256((SOURCES / name).read_bytes()).hexdigest() == expected, name)
    schedule = defaultdict(dict)
    with (SOURCES / 'samples.csv').open() as handle:
        for row in csv.DictReader(handle):
            if row['condition'] == 'CL_N2':
                schedule[int(row['replicate'])][row['time']] = row['sample'].replace('highN', 'sample')
    times = ('0', '3.7', '8.6', '10.1')
    samples = [tuple(schedule[i][t] for t in times) for i in range(1, 8)]
    require(set(schedule) == set(range(1, 9)) and set(schedule[8]) == {'0', '3.7'},
            "complete versus incomplete channel assignment")
    names = sum(samples, ())
    require(len(set(names)) == 28, 'sequencing sample sharing')
    halves = [Counter(), Counter()]
    with (SOURCES / 'all_counts.tsv').open() as handle:
        for line in csv.DictReader(handle, delimiter='\t'):
            digest = hashlib.sha256(line['sgRNA'].encode()).hexdigest()
            bucket = halves[int(digest[1], 16) % 2]
            for sample in names:
                bucket[line['Gene'], sample] += int(line[sample])
    combined = Counter({key: halves[0][key] + halves[1][key] for key in halves[0].keys() | halves[1].keys()})

    record = json.loads((ROOT / 'results.json').read_text())
    require([list(row) for row in samples] == record["samples"], "sample ordering")
    primary = [make_rows(combined, group, 50) for group in samples]
    split = [[make_rows(bucket, group, 25) for group in samples] for bucket in halves]
    verify_predictions(primary, primary, record["primary"])
    for i in range(2):
        verify_predictions(split[i], split[1-i], record["split"][i], split=True)
    print("Verified seven channel holdouts and both directions of the barcode split.")


if __name__ == '__main__':
    main()
