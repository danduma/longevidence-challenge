"""Recalculate every ranking, then audit the fixed-test decision independently."""
from collections import defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from sklearn.metrics import average_precision_score

from analysis import analyze

ROOT = Path(__file__).resolve().parent
SOURCES = ROOT / "sources"


def check_hashes(manifest):
    for line in (ROOT / manifest).read_text().splitlines():
        digest, path = line.split()
        assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == digest, path


def archived_votes():
    measurements = {}
    for line in (SOURCES / "all_tested.dat").read_text().splitlines():
        if line and not line.startswith("#"):
            _, record, selected, reference, activity = line.split()
            measurements[record] = tuple(map(float, (selected, reference, activity)))
    by_generator = defaultdict(lambda: defaultdict(list))
    with (SOURCES / "design_db.csv").open() as stream:
        for row in csv.DictReader(stream):
            if row["COND"] == "T37C" and row["MODEL"] != "CHI":
                selected, reference, activity = measurements[row["SEQ_NAME"]]
                if reference >= 5:
                    family = "DCA" if row["MODEL"].startswith(("DCA T=", "DCA_T=")) else row["MODEL"]
                    by_generator[family][row["SEQ"]].append(selected >= 5 and activity >= -2.76)
    combined = set()
    for fold in by_generator.values():
        assert combined.isdisjoint(fold)
        combined.update(fold)
    assert len(combined) == 23334
    return by_generator


def metrics(votes, value, slots):
    # Accumulate one score bucket at a time, including fractional outcomes.
    buckets = defaultdict(list)
    for score, vote in zip(value, votes):
        buckets[float(score)].append(float(vote))
    seen = selected = positives = ap = 0.0
    for score in sorted(buckets, reverse=True):
        bucket = buckets[score]
        n = len(bucket)
        hits = sum(bucket)
        selected += max(0, min(n, slots - seen)) * hits / n
        seen += n
        positives += hits
        ap += hits * positives / seen
    return selected / slots, ap / positives


def equivalent(actual, expected, key="results"):
    if isinstance(expected, dict):
        assert actual.keys() == expected.keys(), key
        for name in expected:
            equivalent(actual[name], expected[name], f"{key}.{name}")
    elif isinstance(expected, (list, tuple)):
        assert actual is not None and len(actual) == len(expected), key
        for i, (a, b) in enumerate(zip(actual, expected)):
            equivalent(a, b, f"{key}[{i}]")
    elif isinstance(expected, float):
        assert actual is not None and math.isclose(actual, expected, abs_tol=1e-10, rel_tol=1e-10), key
    else:
        assert actual == expected, key


def verify():
    check_hashes("sources.sha256")
    check_hashes("prespec.sha256")
    declared = json.loads((ROOT / "results.json").read_text())
    fresh, predictions = analyze()
    equivalent(fresh, declared)
    source_votes = archived_votes()
    realized = defaultdict(int)
    capability = defaultdict(int)
    for family, samples in sorted(source_votes.items()):
        genotypes = sorted(samples)
        votes = np.array([sum(samples[s]) / len(samples[s]) for s in genotypes])
        slots = math.ceil(len(genotypes) / 10)
        fold = fresh["folds"][family]
        assert fold["test_sha256"] == hashlib.sha256("\n".join(genotypes).encode()).hexdigest()
        assert fold["n"] == len(votes) and fold["budget"] == slots
        primary = fold["scenarios"]["primary"]
        assert primary["positive_votes"] == sum(votes)
        ceiling = sum(sorted(votes, reverse=True)[:slots]) / slots
        assert math.isclose(primary["attainable"], ceiling)
        precision = {}
        for method, record in primary["rankings"].items():
            score = predictions[family][f"primary__{method}"]
            p, ap = metrics(votes, score, slots)
            assert math.isclose(record["precision"], p, abs_tol=1e-12)
            assert math.isclose(record["average_precision"], ap, abs_tol=1e-12)
            sklearn_ap = average_precision_score(
                np.repeat([0, 1], len(votes)), np.tile(score, 2),
                sample_weight=np.r_[1 - votes, votes])
            assert math.isclose(ap, sklearn_ap, abs_tol=1e-12)
            assert len(score) == len(votes) == record["coverage"]
            precision[method] = p
        references = {key: val for key, val in precision.items() if key != "augmented"}
        references["all"] = max(references.values())
        for name, p in references.items():
            capability[name] += ceiling - p >= 0.05 - 1e-12
            realized[name] += precision["augmented"] - p >= 0.05 - 1e-12
    for name, counts in fresh["majority"]["primary"].items():
        assert counts["observed"] == realized[name]
        assert counts["possible"] <= capability[name]
    with np.load(ROOT / "rankings.npz") as cache:
        assert set(cache.files) == {f"{f}__{k}" for f, data in predictions.items() for k in data}
        for family, data in predictions.items():
            for name, expected in data.items():
                np.testing.assert_allclose(cache[f"{family}__{name}"], expected, atol=1e-10, rtol=1e-10)
    # Verify the human-facing claim against the fresh decision record as well.
    from report import claim, render
    submission = json.loads((ROOT / "submission.json").read_text())
    assert submission["claim"] == claim(fresh)
    assert (ROOT / "report.md").read_text() == render(fresh)
    print("Verified archived votes, frozen test memberships, fresh rankings, precision, AP, and majority rule.")
    print("Five-point observed counts:", dict(realized))


if __name__ == "__main__":
    verify()
