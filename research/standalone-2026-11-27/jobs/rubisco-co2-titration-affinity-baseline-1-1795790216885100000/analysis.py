"""Recreate the published comparison and evaluate one fixed endpoint score."""
import csv
import itertools
import json
import math
import statistics
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "sources"
LOW = (1, 2, 3)
HIGH = (13, 14, 15, 16, 17, 18, 37, 38, 39)
NOMINATED = {"A102Y", "V266T", "V266G", "A289C", "A289T", "A102F", "A289G"}


def read(name):
    with (SOURCE / name).open(newline="") as handle:
        return list(csv.DictReader(handle))


def number(value):
    try:
        result = float(value)
    except (ValueError, TypeError):
        return None
    return result if math.isfinite(result) else None


def ranks(values):
    return [1 + sum(y < x for y in values) + (values.count(x) - 1) / 2
            for x in values]


def rho(x, y):
    if len(set(x)) < 2 or len(set(y)) < 2:
        return None
    return statistics.correlation(ranks(x), ranks(y))


def endpoint(row, ids):
    values = [number(row.get(f"NP_11_66_{i}")) for i in ids]
    observed = [v for v in values if v is not None]
    return (statistics.mean(observed) if observed else None, len(observed))


def measurements():
    enrichment = {r["mutant"]: r for r in read("2023_09_08_Ru_enrich_fits.csv")}
    bootstrap = {r["mutant"]: r for r in read("2024_03_18_bootstrap_update_kH.csv")}
    series = defaultdict(list)
    for source in read("in_vitro_data_summary.csv"):
        if not any(source[key] for key in ("Savage Kc", "Oliver Kc", "Kc (uM CO2)")):
            continue
        variant = source["Mutation"]
        fit = number(source["Kc fit (median)"])
        qbcov = number(bootstrap.get(variant, {}).get("Km_qbcov"))
        if fit is not None and variant in bootstrap:
            assert math.isclose(fit, float(bootstrap[variant]["Km_median"]), rel_tol=1e-8)
        low, n_low = endpoint(enrichment.get(variant, {}), LOW)
        high, n_high = endpoint(enrichment.get(variant, {}), HIGH)
        if variant == "WT":
            low = high = 1.0
        contrast = None
        if low is not None and high is not None and min(low, high) > 0:
            low_activity = low * 0.0498 / (0.149 + 0.0498)
            high_activity = high * 1.245 / (0.149 + 1.245)
            contrast = high_activity / low_activity
        for name, target, minus, plus in [
            ("Savage", "Savage Kc", "Savage Kc error -", "Savage Kc error +"),
            ("Oliver", "Oliver Kc", "Oliver Kc error", "Oliver Kc error"),
            (source["citation"], "Kc (uM CO2)", "Kc (uM CO2) error", "Kc (uM CO2) error"),
        ]:
            kc = number(source[target])
            if kc is None:
                continue
            series[name].append(dict(variant=variant, kc=kc, minus=number(source[minus]),
                                     plus=number(source[plus]), fit=fit, qbcov=qbcov,
                                     contrast=contrast, low=low, high=high,
                                     n_low=n_low, n_high=n_high))
    for source in read("supplement-literature-kc.csv"):
        name = source["citation"]
        if name not in series or source["Mutation"] != "WT":
            continue
        if any(row["variant"] == "WT" for row in series[name]):
            continue
        error = number(source["Kc (uM CO2) error"])
        wt = next(row for row in series["Savage"] if row["variant"] == "WT")
        series[name].insert(0, {**wt, "kc": float(source["Kc (uM CO2)"]),
                                "minus": error, "plus": error})
    return series


def compare(rows):
    paired = [r for r in rows if r["fit"] is not None and r["contrast"] is not None]
    scores = ("fit", "contrast")
    pairs = []
    for a, b in itertools.combinations(sorted(paired, key=lambda r: r["kc"]), 2):
        if any(r[key] is None for r in (a, b) for key in ("minus", "plus")):
            status = "unknown"
        elif a["kc"] + a["plus"] < b["kc"] - b["minus"]:
            status = "resolved"
        else:
            status = "overlap"
        pairs.append({
            "variants": [a["variant"], b["variant"]], "status": status,
            **{k: ("tie" if a[k] == b[k] or a["kc"] == b["kc"] else
                   "correct" if a[k] < b[k] else "incorrect") for k in scores},
        })
    return {
        "measured": len(rows),
        "fit": sum(r["fit"] is not None for r in rows),
        "contrast": sum(r["contrast"] is not None for r in rows),
        "paired": len(paired),
        "rho": {k: rho([r["kc"] for r in paired], [r[k] for r in paired]) for k in scores},
        "counts": {status: {k: {outcome: sum(
            (status == "all" or p["status"] == status) and p[k] == outcome for p in pairs)
            for outcome in ("correct", "incorrect", "tie")} for k in scores}
            for status in ("all", "resolved", "overlap", "unknown")},
        "pairs": pairs,
    }


def run():
    series = measurements()
    figure = [r for r in series["Savage"] if r["fit"] is not None]
    panel_rho = rho([r["kc"] for r in figure], [r["fit"] for r in figure])
    perm_rhos = [rho(list(order), [r["fit"] for r in figure])
                 for order in itertools.permutations(r["kc"] for r in figure)]
    count = sum(abs(r) >= abs(panel_rho) - 1e-12 for r in perm_rhos)
    return {
        "figure": {"variants": [r["variant"] for r in figure],
                   "rho": panel_rho, "two_sided_exact_p": count / len(perm_rhos),
                   "extreme": count, "permutations": len(perm_rhos)},
        "figure_matched": compare(figure),
        "series": {name: {
            "rows": rows,
            "all": compare(rows),
            "without_documented_screen_examples": compare(
                [r for r in rows if r["variant"] not in NOMINATED]),
            "without_wt": compare([r for r in rows if r["variant"] != "WT"]),
            "qbcov_below_1": compare([r for r in rows
                                     if r["qbcov"] is not None and r["qbcov"] < 1]),
        } for name, rows in series.items()},
    }


if __name__ == "__main__":
    (ROOT / "results.json").write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n")
