"""Compute pairwise minimax errors and compare them to archived predictions."""
import csv
import itertools
import json
import math
import statistics
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "sources"


def rows(name):
    with (SRC / name).open(newline="") as handle:
        return list(csv.DictReader(handle))


def envelope(a, b, multiplier):
    x, y = (float(r["mean"]) for r in (a, b))
    dx, dy = (multiplier * float(r["spread"]) for r in (a, b))
    low = math.log10((y - dy) / (x + dx)) / 2
    high = math.log10((y + dy) / (x - dx)) / 2
    return [0.0 if low <= 0 <= high else min(abs(low), abs(high)),
            max(abs(low), abs(high))]


def compute():
    archive = {}
    errors = {}
    for endpoint in ("KC", "S"):
        errors[endpoint] = [
            abs(float(row["y_true"]) - float(row["y_pred"]))
            for row in rows(f"pred_{endpoint}.csv")
        ]
        e = errors[endpoint]
        archive[endpoint] = dict(n=len(e), rmse=math.sqrt(statistics.mean(x*x for x in e)),
                                 median_ae=statistics.median(e), mae=statistics.mean(e))
    # t with 2 df has CDF 0.5 + t / (2 sqrt(t*t + 2)).
    q = 0.975
    t = math.sqrt(2) * q / math.sqrt(1 - q*q)
    pairs = []
    for a, b in itertools.combinations(rows("panel-values.csv"), 2):
        keys = ("panel", "rbcl", "endpoint")
        if any(a[key] != b[key] for key in keys):
            continue
        assert a["spread_type"] == b["spread_type"]
        endpoint = a["endpoint"]
        x, y = (float(r["mean"]) for r in (a, b))
        bound = abs(math.log10(y / x)) / 2
        comparison = archive.get(endpoint)
        pairs.append(dict(
            panel=a["panel"], endpoint=endpoint, a=a["preparation"], b=b["preparation"],
            floor=bound, optimum=math.sqrt(x*y), error_factor=10**bound,
            spread_type=a["spread_type"], one_spread=envelope(a, b, 1),
            pairwise_95=envelope(a, b, t / math.sqrt(3))
            if a["spread_type"] == "biological_SD" else None,
            fraction_rmse=bound / comparison["rmse"] if comparison else None,
            fraction_abs_errors_below=sum(e < bound for e in errors[endpoint]) / comparison["n"]
            if comparison else None,
        ))
    return dict(archive=archive, pairs=pairs)


if __name__ == "__main__":
    (ROOT / "results.json").write_text(json.dumps(compute(), indent=2) + "\n")
