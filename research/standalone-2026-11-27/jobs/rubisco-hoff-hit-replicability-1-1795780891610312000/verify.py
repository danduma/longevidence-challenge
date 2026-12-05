"""Independently recalculate the split, benchmark and null overlaps from counts."""
import csv
import gzip
import hashlib
import json
import math
from pathlib import Path
from collections import defaultdict

import numpy as np

BASE = Path(__file__).resolve().parent
SRC = BASE / "sources"


def read(path, sep=","):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter=sep))


def inputs(allow_missing=False, included=None):
    samples = read(SRC / "samplesheet.csv")
    runs = {r["sample_alias"]: r for r in read(SRC / "ena.tsv", "\t")}
    read_totals = {r["run_accession"]: int(r["read_count"])
                   for r in read(SRC / "ena-readcount.tsv", "\t") if r["read_count"]}
    names = [line[1:] for line in (SRC / "barcodes.fa").read_text().splitlines()
             if line.startswith(">")]
    n2 = {}
    with (SRC / "pacbio-counts.tsv").open() as stream:
        header = stream.readline().strip().split("\t")[2:]
        selected = set(names)
        for line in stream:
            name, _, *counts = line.rstrip().split("\t")
            if name in selected:
                assert name not in n2
                n2[name] = [int(x) for x in counts]
    output, qc = {}, {}
    for cond in ("CL_N2", "CL_O2"):
        columns, generations, replicas, accession = [], [], [], []
        for r in samples:
            if r["condition"] != cond:
                continue
            sample = r["sample"]
            rep, generation = int(r["replicate"]), float(r["time"])
            if included is not None and rep not in included[cond]:
                continue
            if cond == "CL_N2":
                index = header.index("sample" + sample[5:])
                aliases = (0, 3.7, 8.6, 10.1)
                run = runs[f"highCO2_N2_t{aliases.index(generation)}_r{rep}"]["run_accession"]
                column = [n2[name][index] for name in names]
            else:
                run = runs[sample]["run_accession"]
                count_path = SRC / "counts" / f"{run}.tsv.gz"
                if allow_missing and not count_path.exists():
                    continue
                with gzip.open(count_path, "rt") as stream:
                    marker, total, assigned = stream.readline().split()
                    assert marker == "#reads" and 0 < int(assigned) <= int(total)
                    assert int(total) == read_totals[run]
                    counts = dict((name, int(count)) for name, count in map(str.split, stream))
                assert counts.keys() <= selected and sum(counts.values()) == int(assigned)
                qc[run] = [int(total), int(assigned)]
                column = [counts.get(name, 0) for name in names]
            columns.append(column)
            generations.append(generation)
            replicas.append(rep)
            accession.append(run)
        assert len(set(accession)) == len(accession)
        output[cond] = (np.array(columns).T, np.array(generations), np.array(replicas))
    return np.array([name.split("|")[0] for name in names]), output, qc


def estimate(names, data, group, min_start, paired):
    raw, time, replicates = data
    used = np.isin(replicates, group)
    grid = np.unique(time)
    if paired:
        group = [r for r in group if np.count_nonzero(replicates == r) == len(grid)]
        used = np.isin(replicates, group)
    raw, time, replicates = raw[:, used], time[used], replicates[used]
    complete = np.log(raw[np.all(raw > 0, axis=1)])
    size = np.exp(np.median(complete - complete.mean(axis=1, keepdims=True), axis=0))
    normalized = raw / size
    auc_weights = np.diff(grid) / grid[-1]
    observations = []
    for rep in group if paired else [None]:
        keep = np.ones(len(time), dtype=bool) if rep is None else replicates == rep
        groups = [keep & (time == point) for point in grid]
        depth = np.stack([raw[:, at].sum(axis=1) for at in groups], axis=1)
        levels = np.stack([normalized[:, at].mean(axis=1) for at in groups], axis=1)
        log = np.log2(levels + 0.5)
        log -= log[:, :1]
        area = (log[:, :-1] + log[:, 1:]) @ auc_weights
        se_inverse = (1 / (depth[:, 0] + 0.5) +
                      1 / (depth[:, 1:].min(axis=1) + 0.5)) ** -0.5
        observations.append((area, se_inverse, depth[:, 0]))
    areas, weights, starts = np.transpose(observations, (1, 0, 2))
    available = starts >= min_start
    count = available.sum(axis=0)
    area = (areas * available).sum(axis=0) / np.maximum(count, 1)
    w = (weights * available).sum(axis=0) / np.maximum(count, 1)
    variants, mapping = np.unique(names, return_inverse=True)
    numer = np.bincount(mapping, weights=area * w)
    denom = np.bincount(mapping, weights=w)
    baseline = np.bincount(mapping, weights=starts.sum(axis=0) * (count > 0))
    return {v: (n / d, int(b)) for v, n, d, b in zip(variants, numer, denom, baseline) if d}


def archived_scores():
    values = {}
    for r in read(SRC / "rubisco_datasets_merged.csv"):
        if r["dataset_id"] == "HOFF" and r["has_stop"] != "True":
            n, o, delta = [float(r[k] or "nan") for k in
                           ("hoff_fitness_N2", "hoff_fitness_O2", "hoff_delta_O2_minus_N2")]
            if all(map(math.isfinite, (n, o, delta, float(r["n_mut"] or "nan")))):
                values[r["variant_id"][5:]] = (float(np.float32(n)), float(np.float32(o)),
                                               float(np.float32(delta)))
    return values


def verify_comparison(expected, a, b, pool, depths=None):
    a, b = ({v: row for v, row in scores.items() if v in pool} for scores in (a, b))
    def labels(scores):
        feasible = {v for v, (n, _, _) in scores.items() if n - scores["WT"][0] >= -0.10}
        top = sorted(feasible, key=lambda v: (-scores[v][2], v))[:(len(feasible) + 19) // 20]
        return feasible, set(top)
    fa, ha = labels(a)
    fb, hb = labels(b)
    ab = a.keys() & b.keys()
    ff = fa & fb
    trans = defaultdict(int)
    for v in ab:
        trans[v in fa, v in fb] += 1
    def outcome(first, other, feasible, hits):
        counts = [0] * 4
        for v in first:
            counts[0 if v not in other else 1 if v not in feasible else 2 if v not in hits else 3] += 1
        return counts
    values = {
        "coverage": [len(a), len(b), len(ab)],
        "feasible": [len(fa), len(fb), len(ff)],
        "hits": [len(ha), len(hb), len(ha & hb)],
        "expected_uniform_pool": len(ha) * len(hb) / len(pool),
        "expected_common_coverage": len(ha & ab) * len(hb & ab) / len(ab),
        "expected_given_feasibility": len(ha & ff) * len(hb & ff) / len(ff),
        "expected_feasible_in_both_given_coverage": (
            sum(v in fa for v in ab) * sum(v in fb for v in ab) / len(ab)
        ),
        "a_hits_in_b": outcome(ha, b, fb, hb),
        "b_hits_in_a": outcome(hb, a, fa, ha),
        "feasibility_transitions_on_common": [trans[True, True], trans[True, False],
                                               trans[False, True], trans[False, False]],
    }
    if depths:
        ranked = sorted(ff, key=lambda v: (min(d[v] for d in depths), v))
        edges = len(ranked) * np.arange(11) // 10
        bins = [set(ranked[lo:hi]) for lo, hi in zip(edges, edges[1:]) if hi > lo]
        values["expected_given_feasibility_and_depth_decile"] = sum(
            len(g & ha) * len(g & hb) / len(g) for g in bins)
    assert values == expected, (values, expected)
    return (fa, ha), (fb, hb)


def verify():
    for line in (SRC / "inputs.sha256").read_text().splitlines():
        digest, filename = line.split("  ", 1)
        with (SRC / filename).open("rb") as stream:
            assert hashlib.file_digest(stream, "sha256").hexdigest() == digest, filename
    result = json.loads((BASE / "results.json").read_text())
    names, raw, qc = inputs()
    for condition, (_, _, reps) in raw.items():
        used = result["included_replicates"][condition]
        assert used == sorted(set(reps)) == list(range(1, 9))
        if condition == "CL_O2":
            assert sum(i % 2 for i in used) >= 2 and sum(i % 2 == 0 for i in used) >= 2
            assert all(np.count_nonzero(reps == i) == 4 for i in used)
    archive = archived_scores()
    assert result["candidate_pool"] == len(archive)
    release_threshold = json.loads((SRC / "manifest_hoff_constraint_threshold.json").read_text())
    assert release_threshold["n2_margin"] == 0.10
    assert math.isclose(archive["WT"][0] - 0.10, release_threshold["constraint_threshold"],
                        abs_tol=1e-7)
    assert result["read_qc"] == qc

    def score(group, min_start=1, paired=False):
        n, o = [estimate(names, raw[c], group, min_start, paired) for c in ("CL_N2", "CL_O2")]
        scores = {v: (n[v][0], o[v][0], o[v][0] - n[v][0]) for v in n.keys() & o.keys()}
        return scores, *({v: values[1] for v, values in d.items()} for d in (n, o))

    odd, even = np.arange(1, 9, 2), np.arange(2, 9, 2)
    assert not set(odd) & set(even)
    for _, time, groups in raw.values():
        assert set(time[np.isin(groups, odd)]) == set(time[np.isin(groups, even)])
    a, an, ao = score(odd)
    b, bn, bo = score(even)
    labels = verify_comparison(result["split"], a, b, archive, [an, ao, bn, bo])
    calls = read(BASE / "hit-calls.csv")
    assert sorted(archive) == [row["variant"] for row in calls]
    for row in calls:
        v = row["variant"]
        for fold, d, (feasible, top) in zip(("a", "b"), (a, b), labels):
            assert row[f"status_{fold}"] == ("hit" if v in top else "feasible" if v in feasible
                                              else "infeasible" if v in d else "missing")
            cells = [row[f"{c}_{fold}"] for c in ("n2", "o2", "delta")]
            if v in d:
                assert all(math.isclose(float(x), y, abs_tol=1e-11) for x, y in zip(cells, d[v]))
            else:
                assert cells == ["", "", ""]
    np.testing.assert_allclose([a["WT"], b["WT"]], result["split_wt_fitness"])
    for (c, u, v) in [("CL_N2", an, bn), ("CL_O2", ao, bo)]:
        actual = np.corrcoef([[math.log1p(d.get(i, 0)) for i in archive] for d in (u, v)])[0, 1]
        assert math.isclose(actual, result["shared_start_pool_diagnostic"][c])
    for key, kw in [("start_minimum_10", {"min_start": 10}),
                    ("cultivation_specific_baselines_complete_only", {"paired": True})]:
        verify_comparison(result[key], score(odd, **kw)[0], score(even, **kw)[0], archive)
    pooled = score(range(1, 9))[0]
    np.testing.assert_allclose(pooled["WT"], result["pooled_wt_fitness"])
    verify_comparison(result["pooled_fit_vs_archived"], pooled, archive, archive)
    _, (_, archived_hits) = verify_comparison(result["split_a_vs_archived"], a, archive, archive)
    verify_comparison(result["split_b_vs_archived"], b, archive, archive)
    assert len(labels[0][1] & labels[1][1] & archived_hits) == result["archived_hits_in_a_and_b"]

    released = defaultdict(dict)
    for row in read(SRC / "hoff-pooled-fitness.csv"):
        if row["mean_fitness"]:
            released[row["sgRNA_target"]][row["condition"]] = float(row["mean_fitness"])
    published = {v: (d["CL_N2"], d["CL_O2"], d["CL_O2"] - d["CL_N2"])
                 for v, d in released.items() if {"CL_N2", "CL_O2"} <= d.keys()}
    verify_comparison(result["released_pooled_vs_archived"], published, archive, archive)
    counts, times, reps = raw["CL_N2"]
    raw["CL_N2"] = (counts[:, reps != 8], times[reps != 8], reps[reps != 8])
    verify_comparison(result["pooled_baselines_complete_only"], score(odd)[0], score(even)[0], archive)
    print("Verified the split, feasibility transitions, conditioned nulls and pooled controls.")


if __name__ == "__main__":
    verify()
