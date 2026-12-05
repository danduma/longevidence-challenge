"""Forecast late CL_N2 enrichment from released barcode counts. Python 3.9+."""
import csv
import hashlib
import json
from collections import defaultdict
from math import log, sqrt
from pathlib import Path
from statistics import mean

ROOT = Path(__file__).resolve().parent
SOURCES = ROOT / "sources"
RATIO = 1.5 / 3.7


def load(selected=True):
    channels = defaultdict(dict)
    with (SOURCES / "samples.csv").open() as file:
        for row in csv.DictReader(file):
            if row["condition"] == "CL_N2":
                channels[int(row["replicate"])][float(row["time"])] = "sample" + row["sample"][5:]
    samples = [[name for _, name in sorted(channel.items())]
               for _, channel in sorted(channels.items()) if sorted(channel) == [0, 3.7, 8.6, 10.1]]
    assert len(samples) == 7 and len(set(sum(samples, []))) == 28
    with (SOURCES / "selected.fa").open() as file:
        ids = {line[1:].strip() for line in file if line.startswith(">")}
    groups = [defaultdict(lambda: [0] * 28) for _ in range(2)]
    with (SOURCES / "all_counts.tsv").open() as file:
        rows = csv.reader(file, delimiter="\t")
        header = next(rows)
        columns = [header.index(sample) for sample in sum(samples, [])]
        for barcode, variant, *counts in rows:
            if selected and barcode not in ids:
                continue
            side = hashlib.sha256(barcode.encode()).digest()[0] % 2
            total = groups[side][variant]
            for i, col in enumerate(columns):
                total[i] += int(counts[col - 2])
    combined = {v: [a + b for a, b in zip(groups[0][v], groups[1][v])]
                for v in set(groups[0]) | set(groups[1])}
    return samples, combined, groups


def observations(counts, depth, p):
    reference = counts["WT"]
    folds = []
    for channel in range(7):
        start = 4 * channel
        wt = reference[start:start + 4]
        folds.append({})
        for variant, totals in counts.items():
            a, b, c, d = totals[start:start + 4]
            if variant == "WT" or min(a, c) < depth:
                continue
            early = log((b + p) * (wt[0] + p) / ((a + p) * (wt[1] + p)))
            late = log((d + p) * (wt[2] + p) / ((c + p) * (wt[3] + p)))
            variance = sum(1 / (n + p) for n in (c, d, wt[2], wt[3]))
            variance += RATIO ** 2 * sum(1 / (n + p) for n in (a, b, wt[0], wt[1]))
            folds[-1][variant] = (early * RATIO, late, min(a, c), min(b, d), sqrt(variance), c)
    return folds


def features(row):
    x, _, depth, _, _, late_start = row
    return (1, x, x ** 2, log(depth), log(late_start), x * log(depth))


def regression(rows, transform):
    width = len(transform(rows[0]))
    matrix = [[0.] * (width + 1) for _ in range(width)]
    for row in rows:
        vector = transform(row)
        for i, a in enumerate(vector):
            for j, b in enumerate((*vector, row[1])):
                matrix[i][j] += a * b
    for i in range(width):
        pivot = max(range(i, width), key=lambda j: abs(matrix[j][i]))
        matrix[i], matrix[pivot] = matrix[pivot], matrix[i]
        divisor = matrix[i][i]
        matrix[i] = [a / divisor for a in matrix[i]]
        for j in range(width):
            if j != i:
                factor = matrix[j][i]
                matrix[j] = [a - factor * b for a, b in zip(matrix[j], matrix[i])]
    coefficients = [row[-1] for row in matrix]
    return lambda row: sum(a * b for a, b in zip(transform(row), coefficients))


def quantile(values, q):
    values = sorted(values)
    return values[round(q * (len(values) - 1))]


def evaluate(test, source, compare_same_side=False):
    results = []
    for hold, held in enumerate(test):
        training = [rows for i, rows in enumerate(source) if i != hold]
        train = [row for fold in training for row in fold.values()]
        shared = regression(train, lambda row: (1, row[0]))
        flexible = regression(train, features)
        residuals, late = defaultdict(list), defaultdict(list)
        for fold in training:
            for variant, row in fold.items():
                residuals[variant].append(row[1] - flexible(row))
                late[variant].append(row[1])
        same_side = defaultdict(list)
        if compare_same_side:
            for i, fold in enumerate(test):
                if i != hold:
                    for variant, row in fold.items():
                        same_side[variant].append(row[1] - flexible(row))
        average = mean(row[1] for row in train)
        errors = defaultdict(list)
        residual_pairs = []
        for variant in sorted(held):
            row = held[variant]
            x, y = row[:2]
            forecasts = {"zero": 0, "constant": x, "global_mean": average,
                         "affine": shared(row), "flexible": flexible(row)}
            for name, forecast in forecasts.items():
                errors[name].append(y - forecast)
            if len(residuals[variant]) >= 2:
                errors["matched_flexible"].append(y - flexible(row))
                correction = mean(residuals[variant])
                residual_pairs.append((y - flexible(row), correction))
                errors["matched_residual"].append(y - flexible(row) - correction)
                errors["matched_quarter_residual"].append(y - flexible(row) - .25 * correction)
                errors["matched_late_mean"].append(y - mean(late[variant]))
                if len(same_side[variant]) >= 2:
                    errors["paired_flexible"].append(y - flexible(row))
                    errors["paired_disjoint_quarter"].append(y - flexible(row) - .25 * correction)
                    errors["paired_same_quarter"].append(y - flexible(row)
                                                         - .25 * mean(same_side[variant]))
        left, right = zip(*residual_pairs)
        center_left, center_right = mean(left), mean(right)
        covariance = mean((a - center_left) * (b - center_right) for a, b in residual_pairs)
        scale = sqrt(mean((a - center_left) ** 2 for a in left)
                     * mean((b - center_right) ** 2 for b in right))
        results.append({
            "residual_correlation": covariance / scale,
            "n": len(held), "matched": len(errors["matched_residual"]),
            "paired": len(errors.get("paired_flexible", ())),
            "start_under_100": sum(row[2] < 100 for row in held.values()),
            "end_under_10": sum(row[3] < 10 for row in held.values()),
            "end_zero": sum(row[3] == 0 for row in held.values()),
            "affine_intercept": shared((0,)), "affine_slope": shared((1,)) - shared((0,)),
            "rmse": {name: sqrt(mean(e * e for e in values)) for name, values in errors.items()},
            "mae": {name: mean(map(abs, values)) for name, values in errors.items()},
            "abs_error_p90": {name: quantile(list(map(abs, values)), .9)
                              for name, values in errors.items()},
            "median_count_se_constant": quantile([row[4] for row in held.values()], .5),
        })
    return results


def run():
    samples, counts, sides = load(False)
    selected_samples, selected, _ = load()
    assert samples == selected_samples
    primary = observations(counts, 50, .5)
    halves = [observations(side, 25, .5) for side in sides]
    cohort = observations(counts, 1, .5)
    return {
        "samples": samples,
        "variants": len(counts) - 1,
        "positive_both_starts": [len(rows) for rows in cohort],
        "positive_early_start": [sum(v != "WT" and values[4*i] > 0
                                     for v, values in counts.items()) for i in range(7)],
        "primary": evaluate(primary, primary),
        "split": [evaluate(halves[i], halves[1-i], compare_same_side=True) for i in range(2)],
        "sensitivity": {
            "depth_200": evaluate(observations(counts, 200, .5), observations(counts, 200, .5)),
            "pseudocount_1": evaluate(observations(counts, 50, 1), observations(counts, 50, 1)),
            "published_barcode_filter": evaluate(observations(selected, 50, .5),
                                                 observations(selected, 50, .5)),
            "depth_10": evaluate(observations(counts, 10, .5), observations(counts, 10, .5)),
        },
    }


if __name__ == "__main__":
    (ROOT / "results.json").write_text(json.dumps(run(), indent=2, sort_keys=True) + "\n")
