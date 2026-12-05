"""Independently verify the workbook identities and endpoint estimates."""
from collections import Counter
from decimal import Decimal as D
import json
from math import isclose
from pathlib import Path
from statistics import mean, stdev

from workbook import sheet


def dec(value):
    return D(str(value))


def close(actual, expected):
    assert isclose(actual, expected, abs_tol=1e-12, rel_tol=1e-12), (actual, expected)


def main():
    record = json.loads(Path(__file__).with_name("results.json").read_text())
    _, *rows = sheet("rat-supplement.xlsx", "Fig 4 b, c, e, f , h, i")
    samples = {(r["A"], r["B"], r["D"]): r for r in rows}
    assert len(samples) == len(rows) == record["rows"] == 140
    kidneys = Counter((g, i) for g, i, t in samples)
    assert len(kidneys) == record["kidneys"] == 20 and set(kidneys.values()) == {7}
    assert set(Counter(g for g, i in kidneys).values()) == {4}
    _, *raw = sheet("rat-supplement.xlsx", "Fig 4 b, c, e, f , h, i", number=D)
    assert len(raw) == len(rows)
    raw_complement = [r["J"] - (50 - r["I"]) for r in raw]
    max_complement = max(map(abs, raw_complement))
    assert raw_complement.count(0) == record["complement_exact_rows"] == 102
    assert max_complement == D(record["max_raw_complement_residual"]) == D("3.7e-15")
    # Rebuild the venous-only endpoint using the normalized flow column and raw cells.
    max_venous_error = max(abs(r["K"] - r["H"] * (1 - r["I"] / 50)) for r in raw)
    assert abs(max_venous_error - D(record["max_raw_venous_formula_residual"])) < D("1e-25")
    assert max_venous_error < D("1e-14")
    residuals = []
    for r in rows:
        close(r["F"] * r["E"], r["C"])
        close(r["H"] * r["E"], r["G"])
        residuals.append(abs(r["K"]-r["J"]*r["H"]/50))
    assert max(residuals) == record["max_formula_residual"] < 7.4e-15
    saved = {(r["arm"], r["experiment"]): r for r in record["kidney_endpoints"]}
    assert set(saved) == set(kidneys)
    series = {}
    for g, i in kidneys:
        past = [samples[g, i, t] for t in range(1, 62, 10)]
        assert len({r["E"] for r in past}) == 1
        assert sorted(r["C"] for r in past) == [r["C"] for r in past]
        first, last = past[3:5]
        # Alternate route starts from the already mass-normalized urine column.
        collected_per_g = dec(last["F"]) - dec(first["F"])
        flow = collected_per_g / (dec(last["D"]) - dec(first["D"]))
        mg_per_ml = dec(last["J"]) / 100
        excretion = mg_per_ml * flow
        actual = [float(excretion / D(".5")), float(excretion), last["K"], float(flow)]
        names = ["clearance_nominal_50", "excretion_assuming_units_mg_min_g",
                 "published", "flow_assumed_ml_min_g"]
        for metric, value in zip(names, actual):
            close(saved[g, i][metric], value)
            series.setdefault(metric, {}).setdefault(g, []).append(value)
    for metric, groups in series.items():
        for arm, values in groups.items():
            close(mean(values), record["means"][metric][arm])
        for label, observed in record["contrasts"][metric].items():
            a, b = label.split(" minus ")
            diff = mean(groups[a]) - mean(groups[b])
            se = ((stdev(groups[a])/2)**2 + (stdev(groups[b])/2)**2)**.5
            close(observed["difference"], diff)
            close(observed["conservative_t95"][0], diff - 3.182446305284263*se)
            close(observed["conservative_t95"][1], diff + 3.182446305284263*se)
    _, *stats = sheet("rat-source.xlsx", "Fig 4c")
    assert len(stats) == 10
    published = series["published"]
    for r in stats:
        assert (r["A"], r["E"], r["F"]) == (41, 4, 4)
        close(mean(published[r["D"]])-mean(published[r["C"]]), r["H"])
    timed = {arm: mean(values) for arm, values in series["clearance_nominal_50"].items()}
    assert .47 < 1-timed["V-N"]/timed["VMP"] < .49
    assert timed["VMP"] > timed["Control"] > timed["V-N"] > timed["24 Hour"] > timed["VS55"]
    print(f"Raw concentration complement: 102/140 exact, maximum residual {max_complement}.")
    print(f"Raw venous-only formula: maximum clearance residual {max_venous_error}.")
    print("Verified 20 kidney endpoints, primary contrasts and 10 archived contrasts.")


if __name__ == "__main__":
    main()
