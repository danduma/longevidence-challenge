"""Held-channel test of base-centered two-substitution squares."""
import csv
import json
import math
from collections import Counter
from statistics import mean, stdev

from reconstruction import ROOT, SOURCE, design, fit, n2_counts

DISCOVERY = (1, 3, 5, 7)
TEST = (2, 4, 6)


def genotype_squares():
    catalog = dict(line.split() for line in (SOURCE / "genotypes.tsv").read_text().splitlines())
    assert catalog["WT"] == "WT"
    squares = []
    for double, category in sorted(catalog.items()):
        pair = double.split(",")
        if category == "combinatorial" and len(pair) == 2:
            if all(catalog.get(single) == "combiANDsatur" for single in pair):
                assert pair[0][1:-1] != pair[1][1:-1]
                squares.append((double, *pair))
    assert len({frozenset(square[1:]) for square in squares}) == len(squares)
    return squares


def read_pooled():
    with (SOURCE / "hoff-pooled-fitness.csv").open(newline="") as stream:
        return {row["sgRNA_target"]: float(row["mean_fitness"]) for row in csv.DictReader(stream)
                if row["condition"] == "CL_N2" and row["mean_fitness"]}


def edge(scores, double, focal, background):
    return scores[focal] - scores["WT"], scores[double] - scores[background]


def one_sided(values):
    """Null mean <= 0, Student t with 2 df, conditional on shared start."""
    assert len(values) == 3
    standard_error = stdev(values) / math.sqrt(3)
    effect = mean(values)
    if not standard_error:
        return 0.0 if effect > 0 else 1.0
    t = effect / standard_error
    return 0.5 * (1 - t / math.hypot(t, math.sqrt(2)))


def holm(p_values):
    ordered = sorted(p_values)
    for index, p in enumerate(ordered):
        if p * (len(ordered) - index) > 0.05:
            return index
    return len(ordered)


def analyze():
    squares = genotype_squares()
    samples = design()
    ids, counts = n2_counts(samples)
    rows = samples["CL_N2"]
    complete = DISCOVERY + TEST
    expected = {0.0, 3.7, 8.6, 10.1}
    assert {r for r, *_ in rows} == set(complete) | {8}
    assert all({t for r, t, *_ in rows if r == rep} == expected for rep in complete)
    assert {t for r, t, *_ in rows if r == 8} == {0.0, 3.7}
    scores = {r: fit(ids, counts, rows, (r,), paired=True)[0] for r in complete}
    strict = {r: fit(ids, counts, rows, (r,), min_start=10, paired=True)[0] for r in complete}
    pooled = read_pooled()
    support = {r: {depth: Counter() for depth in (1, 10)} for r in complete}
    for column, (rep, time, _, _) in enumerate(rows):
        if rep not in support or time != 0:
            continue
        for identifier, raw in zip(ids, counts):
            variant = identifier.rsplit("|", 1)[0]
            for depth, supported in support[rep].items():
                if raw[column] >= depth:
                    supported[variant] += 1
    eligible = repeated_pooled = 0
    candidates = []
    per_focal = Counter()
    strict_eligible = 0
    untestable_candidates = 0
    for double, a, b in squares:
        keys = {"WT", a, b, double}
        if not all(keys <= scores[r].keys() for r in DISCOVERY):
            continue
        if not all(keys <= scores[r].keys() for r in TEST):
            # Count discovery calls before checking held coverage. They enter Holm at p=1.
            for focal, background in ((a, b), (b, a)):
                x, y = zip(*(edge(scores[r], double, focal, background) for r in DISCOVERY))
                untestable_candidates += mean(x) * mean(y) < 0
            continue
        eligible += 1
        depth_ok = all(keys <= strict[r].keys() for r in complete)
        strict_eligible += depth_ok
        for focal, background in ((a, b), (b, a)):
            observed = {r: edge(scores[r], double, focal, background) for r in complete}
            archive = edge(pooled, double, focal, background) if keys <= pooled.keys() else None
            if archive and math.prod(archive) < 0:
                repeated_pooled += 1
            first, second = (mean(observed[r][j] for r in DISCOVERY) for j in (0, 1))
            if first * second >= 0:
                continue
            sign = 1 if first > 0 else -1
            oriented = [[sign * observed[r][0] for r in TEST],
                        [-sign * observed[r][1] for r in TEST]]
            sign_p = max(sum(math.comb(3, k) for k in range(sum(v > 0 for v in effects), 4)) / 8
                         for effects in oriented)
            strict_consistent = depth_ok and all(
                sign * x > 0 and sign * y < 0
                for x, y in (edge(strict[r], double, focal, background) for r in complete)
            )
            minimum_barcodes = {depth: min(support[r][depth][g] for r in complete for g in keys)
                                for depth in (1, 10)}
            per_focal[focal] += 1
            candidates.append({
                "double": double, "focal": focal, "background": background,
                "discovery_means": [first, second],
                "test_means": [mean(observed[r][j] for r in TEST) for j in (0, 1)],
                "effects": {str(r): list(observed[r]) for r in complete},
                "pooled_reversal_same_orientation": bool(archive and first * archive[0] > 0
                                                         and second * archive[1] > 0),
                "test_means_reproduce": all(mean(x) > 0 for x in oriented),
                "all_discovery_channels_reproduce": all(
                    sign * observed[r][0] > 0 > sign * observed[r][1] for r in DISCOVERY),
                "all_test_channels_reproduce": all(min(x) > 0 for x in oriented),
                "all_seven_channels_reproduce": all(sign*x > 0 and sign*y < 0 for x, y in observed.values()),
                "all_seven_at_ten_starting_reads": strict_consistent,
                "minimum_barcodes_at_one_starting_read": minimum_barcodes[1],
                "minimum_barcodes_at_ten_starting_reads": minimum_barcodes[10],
                "sign_p": sign_p, "t_p": max(map(one_sided, oriented)),
            })
    tallies = {key: sum(item[key] for item in candidates) for key in (
        "test_means_reproduce", "all_discovery_channels_reproduce", "all_test_channels_reproduce", "all_seven_channels_reproduce",
        "all_seven_at_ten_starting_reads", "pooled_reversal_same_orientation")}
    return {
        "catalog_squares": len(squares), "eligible_squares": eligible,
        "eligible_directed_contrasts": 2 * eligible, "strict_eligible_squares": strict_eligible,
        "discovery_channels": list(DISCOVERY), "held_channels": list(TEST),
        "pooled_reversals_among_eligible": repeated_pooled,
        "discovery_candidates": len(candidates) + untestable_candidates,
        "untestable_discovery_candidates": untestable_candidates,
        "candidate_focal_counts": dict(per_focal),
        **tallies,
        "pooled_agreement_and_unanimous_held": sum(
            item["pooled_reversal_same_orientation"] and item["all_test_channels_reproduce"]
            for item in candidates),
        "unique_squares_all_held_channels": len({item["double"] for item in candidates
                                                 if item["all_test_channels_reproduce"]}),
        "all_held_with_two_barcodes_per_genotype_channel": sum(
            c["all_test_channels_reproduce"] and c["minimum_barcodes_at_one_starting_read"] >= 2
            for c in candidates),
        "all_seven_with_two_barcodes_per_genotype_channel": sum(
            c["all_seven_channels_reproduce"] and c["minimum_barcodes_at_one_starting_read"] >= 2
            for c in candidates),
        "all_seven_at_ten_reads_with_two_barcodes_per_genotype_channel": sum(
            c["all_seven_at_ten_starting_reads"] and c["minimum_barcodes_at_ten_starting_reads"] >= 2
            for c in candidates),
        "conditional_t_holm_confirmed": holm([c["t_p"] for c in candidates] + [1] * untestable_candidates),
        "conditional_sign_holm_confirmed": holm([c["sign_p"] for c in candidates] + [1] * untestable_candidates),
        "candidates": candidates,
    }


if __name__ == "__main__":
    print(json.dumps(analyze(), indent=2))
