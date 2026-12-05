"""Independent recomputation from original catalog, barcode counts and sample sheet."""
import csv
import json
from collections import Counter, defaultdict
from itertools import combinations
from math import exp, fsum, isclose, log, sqrt
from pathlib import Path
from statistics import median

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "sources"
TRAIN = (1, 3, 5, 7)
HELD = (2, 4, 6)


def load_channels():
    columns = defaultdict(dict)
    with (SOURCE / "samplesheet.csv").open() as stream:
        for row in csv.DictReader(stream):
            if row["condition"] == "CL_N2":
                columns[int(row["replicate"])][float(row["time"])] = row["sample"].replace("highN", "sample")
    assert set(columns) == set(range(1, 9))
    assert sorted(columns.pop(8)) == [0, 3.7]
    assert all(sorted(mapping) == [0, 3.7, 8.6, 10.1] for mapping in columns.values())
    return {rep: [mapping[time] for time in sorted(mapping)] for rep, mapping in columns.items()}


def rebuild_scores(genotypes):
    barcodes = {line[1:] for line in (SOURCE / "barcodes.fa").read_text().splitlines()
                if line.startswith(">")}
    channels = load_channels()
    rows = []
    with (SOURCE / "pacbio-counts.tsv").open() as stream:
        for row in csv.DictReader(stream, delimiter="\t"):
            if row["sgRNA"] in barcodes:
                rows.append((row["sgRNA"], row["sgRNA"].rsplit("|", 1)[0],
                             {rep: tuple(int(row[column]) for column in cols)
                              for rep, cols in channels.items()}))
    assert len(rows) == len(barcodes) == len({row[0] for row in rows})
    output, support = {}, {}
    for rep in channels:
        centered = [[] for _ in range(4)]
        for _, _, raw in rows:
            c = raw[rep]
            if all(c):
                logs = tuple(map(log, c))
                for col, value in zip(centered, logs):
                    col.append(value - fsum(logs) / 4)
        scale = tuple(exp(median(col)) for col in centered)
        by_depth = {1: defaultdict(list), 10: defaultdict(list)}
        for _, name, raw in rows:
            start, *later = raw[rep]
            if name not in genotypes or not start:
                continue
            terms = [log(value / factor + 0.5, 2) for value, factor in zip(raw[rep], scale)]
            delta = [x - terms[0] for x in terms[1:]]
            integral = fsum(x * weight for x, weight in zip(delta, (8.6, 6.4, 1.5))) / 10.1
            weakest = min(later)
            weight = sqrt((start + 0.5) * (weakest + 0.5) / (start + weakest + 1))
            by_depth[1][name].append((integral * weight, weight))
            if start >= 10:
                by_depth[10][name].append((integral * weight, weight))
        output[rep] = {
            k: {name: fsum(x for x, _ in pairs) / fsum(w for _, w in pairs)
                for name, pairs in entries.items()}
            for k, entries in by_depth.items()
        }
        support[rep] = {k: {name: len(pairs) for name, pairs in groups.items()}
                        for k, groups in by_depth.items()}
    return output, support


def main():
    reported = json.loads((ROOT / "results.json").read_text())
    catalog = dict(line.split("\t") for line in (SOURCE / "genotypes.tsv").read_text().splitlines())
    double_names = {frozenset(g.split(",")): g for g, kind in catalog.items()
                    if kind == "combinatorial" and g.count(",") == 1}
    singles = sorted(g for g, kind in catalog.items() if kind == "combiANDsatur")
    squares = [(double_names[frozenset((a, b))], a, b) for a, b in combinations(singles, 2)
               if frozenset((a, b)) in double_names]
    assert len(squares) == reported["catalog_squares"] == 149
    assert (reported["discovery_channels"], reported["held_channels"]) == (list(TRAIN), list(HELD))

    scores, support = rebuild_scores({"WT"} | {g for square in squares for g in square})
    with (SOURCE / "hoff-pooled-fitness.csv").open() as stream:
        published = {r["sgRNA_target"]: float(r["mean_fitness"]) for r in csv.DictReader(stream)
                     if r["condition"] == "CL_N2" and r["mean_fitness"]}
    expected_rows = {(row["double"], row["focal"]): row for row in reported["candidates"]}
    assert len(expected_rows) == len(reported["candidates"])
    counts, focal_counts = Counter(untestable_discovery_candidates=0), Counter()
    held_squares = set()
    t_ps, sign_ps = [], []
    reps = TRAIN + HELD

    for double, a, b in squares:
        needed = {double, a, b, "WT"}
        if any(needed.difference(scores[rep][1]) for rep in TRAIN):
            continue
        if any(needed.difference(scores[rep][1]) for rep in HELD):
            totals = {key: fsum(scores[r][1][key] for r in TRAIN) for key in needed}
            for focal, bg in ((a, b), (b, a)):
                if (totals[focal] - totals["WT"]) * (totals[double] - totals[bg]) < 0:
                    counts["discovery_candidates"] += 1
                    counts["untestable_discovery_candidates"] += 1
                    t_ps.append(1)
                    sign_ps.append(1)
            continue
        counts["eligible_squares"] += 1
        enough_depth = all(needed.issubset(scores[rep][10]) for rep in reps)
        counts["strict_eligible_squares"] += enough_depth
        for focal, bg in [(a, b), (b, a)]:
            counts["eligible_directed_contrasts"] += 1
            older = 0
            if needed.issubset(published):
                x = published[focal] - published["WT"]
                y = published[double] - published[bg]
                if x * y < 0:
                    older = 1 if x > 0 else -1
                    counts["pooled_reversals_among_eligible"] += 1

            def differences(rep, depth):
                values = scores[rep][depth]
                return values[focal] - values["WT"], values[double] - values[bg]

            paired = {rep: differences(rep, 1) for rep in reps}
            train_a, train_b = [fsum(paired[rep][j] for rep in TRAIN) / 4 for j in range(2)]
            if train_a * train_b >= 0:
                continue
            counts["discovery_candidates"] += 1
            focal_counts[focal] += 1
            expected = expected_rows.pop((double, focal))
            assert expected["background"] == bg
            s = 1 if train_a > 0 else -1
            held = tuple([mult * paired[r][j] for r in HELD]
                         for j, mult in enumerate((s, -s)))
            held_means = [fsum(side) / 3 for side in held]
            for r in reps:
                assert all(isclose(x, y, abs_tol=1e-12) for x, y in zip(
                    paired[r], expected["effects"][str(r)], strict=True))
            for key, values in (("discovery_means", [train_a, train_b]),
                                ("test_means", [s * held_means[0], -s * held_means[1]])):
                assert all(isclose(x, y, abs_tol=1e-12) for x, y in zip(values, expected[key], strict=True))

            all_held = all(x > 0 for side in held for x in side)
            if all_held:
                held_squares.add(double)
            checks = {
                "pooled_reversal_same_orientation": s == older,
                "test_means_reproduce": min(held_means) > 0,
                "all_discovery_channels_reproduce": all(
                    s * paired[r][0] > 0 > s * paired[r][1] for r in TRAIN),
                "all_test_channels_reproduce": all_held,
                "all_seven_channels_reproduce": all(s*x > 0 > s*y for x, y in paired.values()),
                "all_seven_at_ten_starting_reads": enough_depth and all(
                    s*x > 0 > s*y for x, y in (differences(rep, 10) for rep in reps)),
            }
            for key, value in checks.items():
                assert expected[key] is value
                counts[key] += value

            barcodes_at_one, barcodes_at_ten = (
                min(support[rep][depth].get(g, 0) for rep in reps for g in needed) for depth in (1, 10)
            )
            assert expected["minimum_barcodes_at_one_starting_read"] == barcodes_at_one
            assert expected["minimum_barcodes_at_ten_starting_reads"] == barcodes_at_ten
            counts["all_held_with_two_barcodes_per_genotype_channel"] += all_held and barcodes_at_one >= 2
            counts["all_seven_with_two_barcodes_per_genotype_channel"] += (
                checks["all_seven_channels_reproduce"] and barcodes_at_one >= 2)
            counts["all_seven_at_ten_reads_with_two_barcodes_per_genotype_channel"] += (
                checks["all_seven_at_ten_starting_reads"] and barcodes_at_ten >= 2)

            counts["pooled_agreement_and_unanimous_held"] += older == s and all_held
            tails = []
            for side, mu in zip(held, held_means):
                residual = fsum((x - mu)**2 for x in side)
                tails.append((1 - mu / sqrt(mu**2 + residual / 3)) / 2 if residual else float(mu <= 0))
            t_ps.append(max(tails))
            sign_ps.append(max((1, 7/8, 1/2, 1/8)[sum(x > 0 for x in side)] for side in held))
            assert isclose(t_ps[-1], expected["t_p"], abs_tol=1e-12)
            assert sign_ps[-1] == expected["sign_p"]

    assert not expected_rows
    assert dict(focal_counts) == reported["candidate_focal_counts"]
    counts["unique_squares_all_held_channels"] = len(held_squares)
    for field, ps in [("conditional_t_holm_confirmed", t_ps),
                      ("conditional_sign_holm_confirmed", sign_ps)]:
        failures = [i for i, p in enumerate(sorted(ps)) if p > 0.05 / (len(ps) - i)]
        counts[field] = min(failures, default=len(ps))
    for field, count in counts.items():
        assert reported[field] == count, field
    assert (counts["eligible_directed_contrasts"], counts["all_test_channels_reproduce"],
            counts["conditional_sign_holm_confirmed"], counts["conditional_t_holm_confirmed"]) == (244, 15, 0, 0)
    print("Independently recomputed 244 eligible contrasts, 15 held-channel sign agreements and zero Holm confirmations.")


if __name__ == "__main__":
    main()
