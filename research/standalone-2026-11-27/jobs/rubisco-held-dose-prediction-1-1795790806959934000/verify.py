"""Independently recompute the archived-data benchmark; use no analysis imports."""
import csv
import hashlib
import json
from collections import Counter
from math import fsum, isclose, isfinite, log, sqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "sources/2023_09_08_Ru_enrich_fits.csv"


def avg(values):
    values = tuple(values)
    return fsum(values)/len(values)


def squared_error(values):
    return sqrt(avg(v*v for v in values))


def equal(actual, expected):
    if expected is None:
        assert actual is None
    elif isinstance(expected, dict):
        assert actual.keys() == expected.keys()
        for key in expected:
            equal(actual[key], expected[key])
    elif isinstance(expected, list):
        assert len(actual) == len(expected)
        for value, reference in zip(actual, expected):
            equal(value, reference)
    else:
        assert isclose(actual, expected, rel_tol=1e-9, abs_tol=1e-12), (actual, expected)


def regression(samples):
    # Solve the normal equations with pivoted elimination.
    matrix = [[fsum(row[i]*row[j] for row in samples) for j in range(4)]
              for i in range(3)]
    for i in range(3):
        p = max(range(i, 3), key=lambda j: abs(matrix[j][i]))
        matrix[i], matrix[p] = matrix[p], matrix[i]
        matrix[i] = [v/matrix[i][i] for v in matrix[i]]
        for j in range(3):
            if j != i:
                scale = matrix[j][i]
                matrix[j] = [v-scale*w for v, w in zip(matrix[j], matrix[i])]
    return [row[-1] for row in matrix]


def main():
    assert hashlib.sha256(DATA.read_bytes()).hexdigest() == "5f5ed7cf8f20df287e10451effa3a653c4cbe547d42867f76099ffed069d3516"
    groups = ((1, 2, 3), (7, 8, 9), (4, 5, 6), (10, 11, 12),
              (13, 14, 15, 16, 17, 18, 37, 38, 39))
    doses = (.2, .3, .4, 1., 5.)
    low_c, high_c = [.249*doses[i] for i in (0, 4)]
    statuses, records = {}, []
    with DATA.open(newline="") as handle:
        for row in csv.DictReader(handle):
            label = row["mutant"]
            assert label not in statuses
            if len(row["residue"]) != 1 or row["residue"] not in "ACDEFGHIKLMNPQRSTVWY" or row["residue"] == row["WTresidue"]:
                statuses[label] = "excluded_nonsubstitution"
                continue
            y = [[float(row["NP_11_66_%d" % j] or "nan") for j in g] for g in groups]
            if not all(isfinite(v) for group in y for v in group):
                statuses[label] = "incomplete"
                continue
            m = list(map(avg, y))
            lo, hi = m[0], m[-1]
            if min(lo, hi) <= 0:
                status = "nonpositive"
            else:
                # The WT numerator divided by enrichment is a line in concentration.
                left, right = (.149+low_c)/lo, (.149+high_c)/hi
                slope = (right-left)/(high_c-low_c)
                intercept = left-low_c*slope
                if slope <= 0:
                    status = "above_linear_limit"
                elif intercept < 0:
                    status = "below_saturation_limit"
                elif .001 <= intercept/slope <= 19.999 and .001 <= 1/slope <= 19.999:
                    status = "interior"
                else:
                    status = "outside_source_interior"
            statuses[label] = status
            records.append((status, int(row["position"]) % 5, y, m))

    with (ROOT/"endpoint-status.csv").open(newline="") as handle:
        submitted = [(r["mutant"], r["endpoint_status"]) for r in csv.DictReader(handle)]
    assert submitted == list(statuses.items())
    saved = json.loads((ROOT/"results.json").read_text())
    assert saved["counts"] == dict(Counter(statuses.values()))
    physical = {"interior", "outside_source_interior"}
    subsets = {"source_interior": [r for r in records if r[0] == "interior"],
               "physical": [r for r in records if r[0] in physical],
               "endpoint_incompatible": [r for r in records if r[0] not in physical]}
    results = {}
    for name, subset in subsets.items():
        results[name] = {}
        curve = name != "endpoint_incompatible"
        for i in range(1, 4):
            dose = doses[i]
            c = .249*dose
            w = (dose-.2)/4.8
            weights = ((1-w)*(.149+low_c)/(.149+c), w*(.149+high_c)/(.149+c))
            logs = log(dose/.2, 25)
            fit = [regression([(1, m[0], m[4], m[i]) for _, f, _, m in subset if f != fold])
                   for fold in range(5)]
            all_errors = {}
            splits, delta, clustered = [], [], []
            biases = [[], [], []]
            outside = covered = 0
            for _, fold, y, m in subset:
                lo, hi, observed = m[0], m[4], m[i]
                a, b = sorted((lo, hi))
                outside += observed < a or observed > b
                singles = [v-avg(y[i][k] for k in range(3) if k != j) for j, v in enumerate(y[i])]
                splits.extend(singles)
                preds = {
                    "log_linear": (1-logs)*lo+logs*hi,
                    "concentration_linear": (1-w)*lo+w*hi,
                    "constant_weighted": .25*lo+.75*hi,
                    "calibrated_positions": fsum(x*y for x, y in zip(fit[fold], (1, lo, hi))),
                }
                if curve:
                    pred = 1/(weights[0]/lo+weights[1]/hi)
                    preds["michaelis_menten"] = pred
                    preds["curve_envelope_oracle"] = a if observed < a else b if observed > b else observed
                    covered += min(y[i]) <= pred <= max(y[i])
                    for biases_j, v in zip(biases, y[i]):
                        biases_j.append(pred-v)
                    variances = []
                    for j, weight in zip((0, 4), weights):
                        h = 1e-5*m[j]
                        other = weights[1 if j == 0 else 0]/m[4-j]
                        derivative = (1/(weight/(m[j]+h)+other)-1/(weight/(m[j]-h)+other))/(2*h)
                        var_mean = avg((v-m[j])**2 for v in y[j])/(len(y[j])-1)
                        variances.append(var_mean*derivative**2)
                    target_noise = avg(v*v for v in singles)/4.5
                    delta.append(fsum(variances)+target_noise)
                    culture_means = list(map(avg, zip(y[4][:3], y[4][3:6], y[4][6:])))
                    culture_variance = fsum((v-hi)**2 for v in culture_means)/6
                    clustered.append(target_noise+variances[0]+culture_variance*derivative**2)
                for method, p in preds.items():
                    all_errors.setdefault(method, []).append(p-observed)
            split = squared_error(splits)
            results[name][str(dose)] = {
                "n": len(subset), "outside_endpoint_range": outside,
                "curve_within_replicate_range": covered if curve else None,
                "split_rmse": split, "triplicate_mean_noise_rmse": split/sqrt(4.5),
                "curve_delta_total_noise_rmse": sqrt(avg(delta)) if curve else None,
                "curve_delta_clustered_rmse": sqrt(avg(clustered)) if curve else None,
                "curve_bias_by_held_replicate": list(map(avg, biases)) if curve else None,
                "models": {method: {"rmse": squared_error(es), "bias": avg(es)}
                           for method, es in all_errors.items()},
            }
    equal(results, saved["strata"])
    focal = results["source_interior"]
    for dose in ("0.3", "0.4"):
        row = focal[dose]
        models = row["models"]
        mm = models["michaelis_menten"]["rmse"]
        assert mm > row["split_rmse"]
        assert mm > row["curve_delta_clustered_rmse"]
        assert mm > models["calibrated_positions"]["rmse"]
        assert max(row["curve_bias_by_held_replicate"]) < 0
    assert focal["1.0"]["models"]["michaelis_menten"]["rmse"] < focal["1.0"]["split_rmse"]
    print("Verified all endpoint statuses, holdout errors, comparators and replicate noise checks.")


if __name__ == "__main__":
    main()
