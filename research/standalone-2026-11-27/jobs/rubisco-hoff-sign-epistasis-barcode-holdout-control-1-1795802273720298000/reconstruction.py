"""N₂ subset of the hit-replicability count-to-fitness reconstruction."""
import csv
import math
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "sources"
CONDITIONS = ("CL_N2", "CL_O2")


def records(path, delimiter=","):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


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


