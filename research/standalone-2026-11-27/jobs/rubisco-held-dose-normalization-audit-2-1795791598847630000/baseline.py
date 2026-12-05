"""Evaluate endpoint-only interpolation in the released five-dose series."""
import csv
import json
import math
from collections import Counter
from pathlib import Path
from statistics import mean, variance

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "sources/2023_09_08_Ru_enrich_fits.csv"
DOSES = (0.2, 0.3, 0.4, 1., 5.)
C = [dose * .249 for dose in DOSES]
WT = .149
GROUPS = ((1, 2, 3), (7, 8, 9), (4, 5, 6), (10, 11, 12),
          (13, 14, 15, 16, 17, 18, 37, 38, 39))


def endpoint_fit(low, high):
    if low <= 0 or high <= 0:
        return "nonpositive", None, None
    x, z = C[0], C[-1]
    # Divide by the known WT numerator before solving the two equations.
    a, b = low / (WT + x), high / (WT + z)
    if a <= b:
        return "above_linear_limit", None, None
    k = (b*z - a*x) / (a-b)
    if k < 0:
        return "below_saturation_limit", None, None
    v = a * (x+k)
    bounds = .001 <= k <= 19.999 and .001 <= v <= 19.999
    return ("interior" if bounds else "outside_source_interior"), k, v


def load():
    with DATA.open(newline="") as handle:
        for row in csv.DictReader(handle):
            if len(row["residue"]) != 1 or row["residue"] not in "ACDEFGHIKLMNPQRSTVWY" or row["WTresidue"] == row["residue"]:
                yield row["mutant"], "excluded_nonsubstitution", None
                continue
            values = [[float(row[f"NP_11_66_{i}"] or "nan") for i in group] for group in GROUPS]
            if not all(math.isfinite(x) for group in values for x in group):
                yield row["mutant"], "incomplete", None
                continue
            averages = [mean(group) for group in values]
            category, k, v = endpoint_fit(averages[0], averages[-1])
            yield row["mutant"], category, (int(row["position"]), values, averages, k, v)


def calibrated(rows, index, fold):
    """OLS of the held dose on both endpoints, trained on other positions."""
    training = [a for _, _, (pos, _, a, _, _) in rows if pos % 5 != fold]
    pairs = [(a[0], a[-1], a[index]) for a in training]
    mx, mz, my = map(mean, zip(*pairs))
    xx = zz = xz = xy = zy = 0.
    for x, z, y in pairs:
        x, z, y = x-mx, z-mz, y-my
        xx += x*x
        zz += z*z
        xz += x*z
        xy += x*y
        zy += z*y
    det = xx*zz-xz*xz
    b, d = (zz*xy-xz*zy)/det, (xx*zy-xz*xy)/det
    return my-b*mx-d*mz, b, d


def summarize(rows, use_curve):
    result = {}
    for i in (1, 2, 3):
        fits = [calibrated(rows, i, fold) for fold in range(5)]
        errors = {}
        endpoint_noise = []
        clustered_noise = []
        replicate_bias = [[], [], []]
        outside = 0
        within_minmax = 0
        for _, _, (pos, groups, a, k, v) in rows:
            lo, hi = a[0], a[-1]
            c = C[i]
            w = math.log(c/C[0])/math.log(C[-1]/C[0])
            t = (c-C[0])/(C[-1]-C[0])
            intercept, b, d = fits[pos % 5]
            predictions = {"log_linear": lo + w*(hi-lo),
                           "concentration_linear": lo + t*(hi-lo),
                           "constant_weighted": (lo+3*hi)/4,
                           "calibrated_positions": intercept + b*lo + d*hi}
            if use_curve:
                predictions["michaelis_menten"] = v * (WT+c)/(k+c)
                # Differentiate the endpoint interpolant to propagate replicate variance.
                pred = predictions["michaelis_menten"]
                dlow = (1-t)*(WT+C[0])/(WT+c)*(pred/lo)**2
                dhigh = t*(WT+C[-1])/(WT+c)*(pred/hi)**2
                endpoint_noise.append(dlow**2 * variance(groups[0])/3
                                      + dhigh**2 * variance(groups[-1])/9)
                # The nine high-dose measurements are technical repeats of three cultures.
                high_cultures = [mean(groups[-1][j::3]) for j in range(3)]
                clustered_noise.append(dlow**2 * variance(groups[0])/3
                                       + dhigh**2 * variance(high_cultures)/3)
                for j, observed in enumerate(groups[i]):
                    replicate_bias[j].append(pred-observed)
                predictions["curve_envelope_oracle"] = max(min(lo, hi), min(a[i], max(lo, hi)))
            outside += not min(lo, hi) <= a[i] <= max(lo, hi)
            if use_curve:
                within_minmax += min(groups[i]) <= predictions["michaelis_menten"] <= max(groups[i])
            for name, value in predictions.items():
                errors.setdefault(name, []).append(value-a[i])
        noise = mean(variance(entry[2][1][i]) / 3 for entry in rows)
        result[str(DOSES[i])] = {
            "n": len(rows), "outside_endpoint_range": outside,
            "curve_within_replicate_range": within_minmax if use_curve else None,
            "split_rmse": math.sqrt(4.5*noise),
            "triplicate_mean_noise_rmse": math.sqrt(noise),
            "curve_delta_total_noise_rmse": math.sqrt(noise + mean(endpoint_noise)) if use_curve else None,
            "curve_delta_clustered_rmse": math.sqrt(noise + mean(clustered_noise)) if use_curve else None,
            "curve_bias_by_held_replicate": list(map(mean, replicate_bias)) if use_curve else None,
            "models": {name: {"rmse": math.sqrt(mean(e*e for e in es)), "bias": mean(es)}
                       for name, es in errors.items()}}
    return result


def main():
    rows = list(load())
    complete = [row for row in rows if row[2] is not None]
    strata = {
        "source_interior": ([row for row in complete if row[1] == "interior"], True),
        "physical": ([row for row in complete if row[2][3] is not None], True),
        "endpoint_incompatible": ([row for row in complete if row[2][3] is None], False),
    }
    results = {"counts": dict(Counter(status for _, status, _ in rows)),
               "strata": {name: summarize(group, curve) for name, (group, curve) in strata.items()}}
    (ROOT / "results.json").write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
    with (ROOT / "endpoint-status.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(("mutant", "endpoint_status"))
        writer.writerows((label, status) for label, status, _ in rows)


if __name__ == "__main__":
    main()
