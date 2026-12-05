"""Audit Han et al., Nature Communications 14, 3407 (2023)."""
from collections import Counter, defaultdict
from decimal import Decimal
from itertools import combinations
import json
from math import sqrt
from pathlib import Path
from statistics import mean, variance

from workbook import sheet

DATA = "Fig 4 b, c, e, f , h, i"
ARMS = ("Control", "24 Hour", "VMP", "VS55", "V-N")
RESULT = Path(__file__).with_name("results.json")


def contrast(first, second):
    delta = mean(first) - mean(second)
    values = first + second
    extreme = 0
    for indices in combinations(range(8), 4):
        left = [v for i, v in enumerate(values) if i in indices]
        right = [v for i, v in enumerate(values) if i not in indices]
        extreme += abs(mean(left) - mean(right)) >= abs(delta) - 1e-14
    se = sqrt((variance(first) + variance(second)) / 4)
    # t(.975, 3); three is the minimum Welch df for two groups of four.
    half_width = 3.182446305284263 * se
    return {"difference": delta, "relative_difference": delta / mean(second),
            "standard_error": se, "conservative_t95": [delta-half_width, delta+half_width],
            "permutation_p_if_exchangeable": extreme/70}


def audit():
    header, *rows = sheet("rat-supplement.xlsx", DATA)
    assert [header[k] for k in "CDEHIJK"] == [
        "urine", "time.min", "wt.gm", "flow.per.gm",
        "creatinine_venous", "creatinine_urine", "creatinine_clearance"]
    _, *raw_rows = sheet("rat-supplement.xlsx", DATA, number=Decimal)
    complement_residuals = [r["I"] + r["J"] - 50 for r in raw_rows]
    venous_formula_residual = max(
        abs(r["K"] - r["H"] * (50 - r["I"]) / 50) for r in raw_rows
    )
    kidneys = defaultdict(dict)
    for r in rows:
        samples = kidneys[r["A"], r["B"]]
        assert r["D"] not in samples
        samples[r["D"]] = r
    assert Counter(arm for arm, _ in kidneys) == dict.fromkeys(ARMS, 4)
    endpoints = []
    for (arm, experiment), samples in sorted(kidneys.items()):
        assert sorted(samples) == list(range(1, 62, 10))
        assert len({r["E"] for r in samples.values()}) == 1
        assert [samples[t]["C"] for t in sorted(samples)] == sorted(r["C"] for r in samples.values())
        a, b, c = (samples[t] for t in (21, 31, 41))
        volume = c["C"]-b["C"]
        mass = c["E"]
        flow_per_g = volume/10/mass
        excretion = c["J"]*flow_per_g/100
        endpoints.append({"arm": arm, "experiment": experiment, "mass_g": mass,
                          "volume_increment_assumed_ml": volume,
                          "urine_labeled_41": c["J"], "venous_labeled_41": c["I"],
                          "published": c["K"], "flow_assumed_ml_min_g": flow_per_g,
                          "excretion_assuming_units_mg_min_g": excretion,
                          "clearance_nominal_50": excretion*100/50,
                          "clearance_common_40": excretion*100/40,
                          "clearance_common_60": excretion*100/60,
                          "clearance_31_concentration": b["J"]*flow_per_g/50,
                          "clearance_midpoint_concentration": mean([b["J"], c["J"]])*flow_per_g/50,
                          "clearance_pooled_21_to_41": (
                              (b["C"]-a["C"])*b["J"] + volume*c["J"])/20/mass/50,
                          "clearance_run_to_date_40": (c["C"]-samples[1]["C"])*c["J"]/40/mass/50})
    metrics = list(endpoints[0])[6:]
    series = {m: {g: [r[m] for r in endpoints if r["arm"] == g] for g in ARMS} for m in metrics}
    means = {m: {g: mean(v) for g,v in groups.items()} for m,groups in series.items()}
    comparisons = {m: {f"{a} minus {b}": contrast(groups[a], groups[b])
                       for a,b in combinations(reversed(ARMS), 2)} for m,groups in series.items()}
    stats = list(sheet("rat-source.xlsx", "Fig 4c"))[1:]
    assert len(stats) == 10
    for r in stats:
        assert r["A"] == 41 and r["E"] == r["F"] == 4
        assert abs(means["published"][r["D"]]-means["published"][r["C"]]-r["H"]) < 1e-12
    return {"rows": len(rows), "kidneys": len(kidneys),
            "complement_exact_rows": complement_residuals.count(0),
            "max_raw_complement_residual": str(max(map(abs, complement_residuals))),
            "max_raw_venous_formula_residual": str(venous_formula_residual),
            "max_formula_residual": max(abs(r["K"]-r["H"]*r["J"]/50) for r in rows),
            "published_tukey": [{k: r[c] for k,c in zip(
                ["first", "second", "difference_second_minus_first", "low", "high", "adjusted_p"], "CDHIJK")}
                for r in stats],
            "kidney_endpoints": endpoints, "means": means, "contrasts": comparisons,
            "effective_inlet_ratio_at_group_mean_tie": {
                f"{a}/{b}": means["clearance_nominal_50"][a]/means["clearance_nominal_50"][b]
                for a,b in combinations(reversed(ARMS), 2)}}


if __name__ == "__main__":
    RESULT.write_text(json.dumps(audit(), indent=2) + "\n")
