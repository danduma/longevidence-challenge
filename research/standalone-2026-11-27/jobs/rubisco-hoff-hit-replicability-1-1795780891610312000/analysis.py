"""Barcode-derived repeatability on the fixed archived Figure 6 candidate pool."""
import csv
import gzip
import json
import math
import statistics
import struct
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "sources"
CONDITIONS = ("CL_N2", "CL_O2")
ODD = (1, 3, 5, 7)
EVEN = (2, 4, 6, 8)


def records(path, delimiter=","):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def f32(value):
    return struct.unpack("f", struct.pack("f", value))[0]


def archived():
    columns = ("n_mut", "hoff_fitness_N2", "hoff_fitness_O2", "hoff_delta_O2_minus_N2")
    result = {}
    for row in records(SOURCE / "rubisco_datasets_merged.csv"):
        if row["dataset_id"] != "HOFF" or row["has_stop"] == "True":
            continue
        numbers = [float(row[key] or "nan") for key in columns]
        if all(map(math.isfinite, numbers)):
            key = row["variant_id"].removeprefix("HOFF|")
            assert key not in result
            result[key] = tuple(map(f32, numbers[1:]))
            assert abs(numbers[2] - numbers[1] - numbers[3]) < 1e-12
    return result


def design():
    rows = records(SOURCE / "samplesheet.csv")
    ena = {row["sample_alias"]: row for row in records(SOURCE / "ena.tsv", "\t")}
    result = {condition: [] for condition in CONDITIONS}
    for row in rows:
        condition = row["condition"]
        if condition not in CONDITIONS:
            continue
        time, replicate = float(row["time"]), int(row["replicate"])
        sample = row["sample"]
        if condition == "CL_N2":
            column = "sample" + sample.removeprefix("highN")
            time_index = (0, 3.7, 8.6, 10.1).index(time)
            alias = f"highCO2_N2_t{time_index}_r{replicate}"
        else:
            column = sample
            alias = sample
        run = ena[alias]
        assert run["sample_title"].endswith(f"time point {time:g}, replicate {replicate}") or (
            condition == "CL_N2" and time and run["sample_title"].endswith(
                f"time point {time_index} (generation {time:g}), replicate {replicate}"))
        result[condition].append((replicate, time, column, run["run_accession"]))
    return result


def n2_counts(samples):
    ids = (SOURCE / "barcodes.fa").read_text().splitlines()[::2]
    ids = [line.removeprefix(">") for line in ids]
    assert len(set(ids)) == len(ids)
    n2_rows = records(SOURCE / "pacbio-counts.tsv", "\t")
    n2 = {row["sgRNA"]: row for row in n2_rows}
    n2_columns = [row[2] for row in samples["CL_N2"]]
    assert set(ids) <= set(n2)
    return ids, [[int(n2[i][sample]) for sample in n2_columns] for i in ids]


def read_counts(samples):
    ids, n2 = n2_counts(samples)
    matrices = {"CL_N2": n2}
    o2 = []
    qc = {}
    for _, _, _, run in samples["CL_O2"]:
        with gzip.open(SOURCE / "counts" / f"{run}.tsv.gz", "rt") as stream:
            _, reads, assigned = stream.readline().split()
            values = {k: int(v) for k, v in map(str.split, stream)}
        assert set(values) <= set(ids) and sum(values.values()) == int(assigned)
        qc[run] = [int(reads), int(assigned)]
        o2.append(values)
    matrices["CL_O2"] = [[column.get(i, 0) for column in o2] for i in ids]
    return ids, matrices, qc


def fit(ids, counts, samples, replicates, min_start=1, paired=False):
    full_times = sorted({row[1] for row in samples})
    selected = [j for j, (rep, *_) in enumerate(samples) if rep in replicates]
    if paired:
        selected = [j for j in selected
                    if sum(samples[i][0] == samples[j][0] for i in selected) == len(full_times)]
    opened = [[row[j] for j in selected] for row in counts]
    ref = []
    for counts_row in opened:
        if min(counts_row) > 0:
            logs = [math.log(value) for value in counts_row]
            centre = statistics.mean(logs)
            ref.append([value - centre for value in logs])
    factors = [math.exp(statistics.median(values)) for values in zip(*ref)]
    rows = [[value / factor for value, factor in zip(row, factors)] for row in opened]
    groups = ([r for r in replicates if any(samples[j][0] == r for j in selected)]
              if paired else [None])
    timelines = [
        [[i for i, j in enumerate(selected)
          if samples[j][1] == time and (r is None or samples[j][0] == r)]
         for time in full_times]
        for r in groups
    ]
    by_variant = {}
    for identifier, original, normalized in zip(ids, opened, rows):
        aucs, weights, start = [], [], 0
        for timeline in timelines:
            zero_reads = sum(original[j] for j in timeline[0])
            start += zero_reads
            if zero_reads < min_start:
                continue
            means = [statistics.mean(normalized[j] for j in positions) for positions in timeline]
            fold = [math.log2((value + 0.5) / (means[0] + 0.5)) for value in means]
            auc = sum((b - a) * (y + z) for a, b, y, z in
                      zip(full_times, full_times[1:], fold, fold[1:])) / full_times[-1]
            # Poisson delta-method approximation of the largest log-ratio SE.
            weakest = min(sum(original[j] for j in positions) for positions in timeline[1:])
            weight = 1 / math.sqrt(1 / (zero_reads + 0.5) + 1 / (weakest + 0.5))
            aucs.append(auc)
            weights.append(weight)
        if aucs:
            variant = identifier.rsplit("|", 1)[0]
            by_variant.setdefault(variant, []).append((statistics.mean(aucs),
                                                       statistics.mean(weights), start))
    scores = {v: sum(s * w for s, w, _ in vals) / sum(w for _, w, _ in vals)
              for v, vals in by_variant.items()}
    assert scores["WT"] > statistics.median(score for v, score in scores.items() if "K214" in v)
    starts = {v: sum(d for _, _, d in vals) for v, vals in by_variant.items()}
    return scores, starts


def fit_set(ids, matrices, samples, reps, **options):
    n2, ns = fit(ids, matrices["CL_N2"], samples["CL_N2"], reps, **options)
    o2, os = fit(ids, matrices["CL_O2"], samples["CL_O2"], reps, **options)
    return {v: (n2[v], o2[v], o2[v] - n2[v]) for v in n2.keys() & o2.keys()}, ns, os


def hits(scores):
    threshold = scores["WT"][0] - 0.10
    feasible = {v for v, row in scores.items() if row[0] >= threshold}
    order = sorted(feasible, key=lambda v: (-scores[v][2], v))
    return feasible, set(order[:math.ceil(0.05 * len(feasible))])


def compare(pool, a, b):
    a, b = [{v: row for v, row in x.items() if v in pool} for x in (a, b)]
    fa, ha = hits(a)
    fb, hb = hits(b)
    common = a.keys() & b.keys()
    both_feasible = fa & fb
    expected_common = (len(ha & common) * len(hb & common)) / len(common)
    expected_feas = (len(ha & both_feasible) * len(hb & both_feasible)) / len(both_feasible)
    return {
        "coverage": [len(a), len(b), len(common)],
        "feasible": [len(fa), len(fb), len(both_feasible)],
        "hits": [len(ha), len(hb), len(ha & hb)],
        "expected_uniform_pool": len(ha) * len(hb) / len(pool),
        "expected_common_coverage": expected_common,
        "expected_given_feasibility": expected_feas,
        "expected_feasible_in_both_given_coverage": len(fa & common) * len(fb & common) / len(common),
        "a_hits_in_b": [len(ha - b.keys()), len((ha & b.keys()) - fb),
                        len((ha & fb) - hb), len(ha & hb)],
        "b_hits_in_a": [len(hb - a.keys()), len((hb & a.keys()) - fa),
                        len((hb & fa) - ha), len(ha & hb)],
        "feasibility_transitions_on_common": [len(both_feasible), len((fa & common) - fb),
                                               len((fb & common) - fa),
                                               len(common - (fa | fb))],
    }


def released_pooled():
    paired = {}
    for row in records(SOURCE / "hoff-pooled-fitness.csv"):
        if row["condition"] in CONDITIONS and row["mean_fitness"]:
            scores = paired.setdefault(row["sgRNA_target"], {})
            assert row["condition"] not in scores
            scores[row["condition"]] = float(row["mean_fitness"])
    return {v: (scores["CL_N2"], scores["CL_O2"], scores["CL_O2"] - scores["CL_N2"])
            for v, scores in paired.items() if set(scores) == set(CONDITIONS)}


def used_design(allow_partial=False):
    samples = design()
    if allow_partial:
        complete = {rep for rep in range(1, 9)
                    if all((SOURCE / "counts" / f"{run}.tsv.gz").is_file()
                           for r, _, _, run in samples["CL_O2"] if r == rep)}
        if len(complete & set(ODD)) < 2 or len(complete & set(EVEN)) < 2:
            raise ValueError("Need two or more complete CL_O2 channels in each half")
        samples["CL_O2"][:] = [row for row in samples["CL_O2"] if row[0] in complete]
    return samples


def write_calls(path, pool, a, b):
    feasible_a, hit_a = hits({v: a[v] for v in a.keys() & pool.keys()})
    feasible_b, hit_b = hits({v: b[v] for v in b.keys() & pool.keys()})
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["variant", "n2_a", "o2_a", "delta_a", "status_a",
                         "n2_b", "o2_b", "delta_b", "status_b"])
        for v in sorted(pool):
            cells = []
            for d, feasible, top in ((a, feasible_a, hit_a), (b, feasible_b, hit_b)):
                status = ("missing" if v not in d else "infeasible" if v not in feasible
                          else "hit" if v in top else "feasible")
                cells.extend([*d.get(v, ("", "", "")), status])
            writer.writerow([v, *cells])


def analyze(allow_partial=False, calls_path=None):
    pool = archived()
    samples = used_design(allow_partial)
    ids, matrices, qc = read_counts(samples)
    a, ans, aos = fit_set(ids, matrices, samples, ODD)
    b, bns, bos = fit_set(ids, matrices, samples, EVEN)
    if calls_path:
        write_calls(calls_path, pool, a, b)
    pooled, _, _ = fit_set(ids, matrices, samples, range(1, 9))
    a_deep, *_ = fit_set(ids, matrices, samples, ODD, min_start=10)
    b_deep, *_ = fit_set(ids, matrices, samples, EVEN, min_start=10)
    complete_samples = {**samples, "CL_N2": [row for row in samples["CL_N2"] if row[0] != 8]}
    complete_counts = dict(matrices)
    complete_counts["CL_N2"] = [[x for x, row in zip(counts, samples["CL_N2"]) if row[0] != 8]
                               for counts in matrices["CL_N2"]]
    a_complete, *_ = fit_set(ids, complete_counts, complete_samples, ODD)
    b_complete, *_ = fit_set(ids, complete_counts, complete_samples, EVEN)
    a_paired, *_ = fit_set(ids, matrices, samples, ODD, paired=True)
    b_paired, *_ = fit_set(ids, matrices, samples, EVEN, paired=True)
    balanced_feasible = hits(a)[0] & hits(b)[0] & pool.keys()
    ha, hb = (hits({v: scores[v] for v in scores.keys() & pool.keys()})[1] for scores in (a, b))
    by_depth = sorted(balanced_feasible,
                      key=lambda v: (min(depth[v] for depth in (ans, aos, bns, bos)), v))
    buckets = [set(by_depth[i * len(by_depth) // 10:(i + 1) * len(by_depth) // 10])
               for i in range(10)]
    depth_expected = sum(len(group & ha) * len(group & hb) / len(group)
                         for group in buckets if group)
    return {
        "candidate_pool": len(pool),
        "included_replicates": {condition: sorted({row[0] for row in rows})
                                for condition, rows in samples.items()},
        "read_qc": qc,
        "split": {
            **compare(pool, a, b),
            "expected_given_feasibility_and_depth_decile": depth_expected,
        },
        "start_minimum_10": compare(pool, a_deep, b_deep),
        "pooled_baselines_complete_only": compare(pool, a_complete, b_complete),
        "cultivation_specific_baselines_complete_only": compare(pool, a_paired, b_paired),
        "split_a_vs_archived": compare(pool, a, pool),
        "split_b_vs_archived": compare(pool, b, pool),
        "archived_hits_in_a_and_b": len(ha & hb & hits(pool)[1]),
        "pooled_fit_vs_archived": compare(pool, pooled, pool),
        "released_pooled_vs_archived": compare(pool, released_pooled(), pool),
        "split_wt_fitness": [a["WT"], b["WT"]],
        "pooled_wt_fitness": pooled["WT"],
        "shared_start_pool_diagnostic": {
            condition: statistics.correlation([math.log1p(x.get(v, 0)) for v in pool],
                                              [math.log1p(y.get(v, 0)) for v in pool])
            for condition, x, y in zip(CONDITIONS, (ans, aos), (bns, bos))
        },
    }


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--allow-partial", action="store_true",
                        help="Use complete available O2 cultivations with at least two per half")
    parser.add_argument("--calls", type=Path, help="Write the complete per-variant decision table")
    args = parser.parse_args()
    print(json.dumps(analyze(args.allow_partial, args.calls), indent=2, sort_keys=True))
