"""Crossed cultivation and barcode sensitivity analysis of the parent calls."""
import itertools
import json
import math
from collections import defaultdict
from functools import cache
from statistics import mean, median

from parent_analysis import DISCOVERY, TEST, analyze as parent
from reconstruction import ROOT, design, n2_counts

CHANNELS = DISCOVERY + TEST
TIMES = (0, 3.7, 8.6, 10.1)


def barcode_scores(depth):
    samples = design()
    ids, counts = n2_counts(samples)
    columns = {(r, t): i for i, (r, t, *_) in enumerate(samples["CL_N2"])}
    groups = defaultdict(dict)
    for channel in CHANNELS:
        raw = [[row[columns[channel, t]] for t in TIMES] for row in counts]
        centred = []
        for row in raw:
            if min(row):
                logs = list(map(math.log, row))
                centred.append([x - mean(logs) for x in logs])
        factors = [math.exp(median(col)) for col in zip(*centred)]
        for barcode, row in zip(ids, raw):
            if row[0] < depth:
                continue
            normalized = [x / f for x, f in zip(row, factors)]
            fold = [math.log2((x + .5) / (normalized[0] + .5)) for x in normalized]
            auc = sum((b - a) * (y + z) for a, b, y, z in
                      zip(TIMES, TIMES[1:], fold, fold[1:])) / TIMES[-1]
            weight = 1 / math.sqrt(1 / (row[0] + .5) + 1 / (min(row[1:]) + .5))
            genotype, tag = barcode.rsplit("|", 1)
            groups[genotype].setdefault(tag, {})[channel] = (auc, weight)
    return groups


def splits(tags, family):
    if family == "singleton_pair":
        for first, second in itertools.permutations(tags, 2):
            yield (first,), (second,)
    elif family == "singleton_shared":
        for tag in tags:
            yield (tag,), (tag,)
    elif family == "full_partition":
        for mask in range(1, (1 << len(tags)) - 1):
            yield tuple(t for i, t in enumerate(tags) if mask & (1 << i)), tuple(
                t for i, t in enumerate(tags) if not (mask & (1 << i)))
    else:
        for tag in tags:
            rest = tuple(t for t in tags if t != tag)
            if rest:
                yield (tag,), rest
                if len(rest) > 1:
                    yield rest, (tag,)


def analyze():
    baseline = parent()
    results = {}
    for depth in (1, 10):
        groups = barcode_scores(depth)
        # All full partitions are tractable for the non-reference genotypes.
        # Restrict WT to singleton-versus-complement, or singleton pairs.
        for mode in ("partition", "singleton_pair", "singleton_shared"):
            @cache
            def options(genotype):
                values = groups.get(genotype, {})

                @cache
                def side(tags, channels):
                    scores = []
                    for channel in channels:
                        terms = [values[tag][channel] for tag in tags if channel in values[tag]]
                        if not terms:
                            return None
                        scores.append(sum(x*w for x, w in terms) / sum(w for _, w in terms))
                    return scores

                family = "full_partition" if mode == "partition" and genotype != "WT" else mode
                answer = []
                for first, second in splits(tuple(sorted(values)), family):
                    discovery = side(first, DISCOVERY)
                    held = side(second, TEST)
                    if discovery is not None and held is not None:
                        answer.append((mean(discovery), held))
                return answer

            @cache
            def edge(upper, lower):
                covered = discovered = confirmed = 0
                for (d_up, h_up), (d_low, h_low) in itertools.product(options(upper), options(lower)):
                    covered += 1
                    if d_up <= d_low:
                        continue
                    discovered += 1
                    confirmed += all(u > l for u, l in zip(h_up, h_low))
                return covered, discovered, confirmed

            rows = []
            for c in baseline["candidates"]:
                focal, background, double = (c[k] for k in ("focal", "background", "double"))
                edges = ((focal, "WT"), (double, background))
                oriented = [pair if direction > 0 else pair[::-1]
                            for pair, direction in zip(edges, c["discovery_means"])]
                a, b = [edge(*pair) for pair in oriented]
                rows.append({
                    "focal": focal, "double": double, "background": background,
                    "shared_barcode_held_agreement": c["all_test_channels_reproduce"],
                    "pooled_reversal_same_orientation": c["pooled_reversal_same_orientation"],
                    "genotype_options": {g: len(options(g)) for g in ("WT", focal, background, double)},
                    "covered": a[0]*b[0], "discovery_preserved": a[1]*b[1],
                    "both_directions_all_held": a[2]*b[2],
                })
            results[f"{mode}_start{depth}"] = rows
    return {"discovery": DISCOVERY, "held": TEST, "rows": results}


if __name__ == "__main__":
    (ROOT / "results.json").write_text(json.dumps(analyze(), indent=2) + "\n")
