"""Sensitivity of Saldivar v1 Table 1 and Figure 4, using public summaries."""
import csv
import json
import math
from pathlib import Path
from statistics import mean
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parent
SOURCES = ROOT / "sources"


def rows(pmc, table):
    article = ET.parse(SOURCES / f"{pmc}.xml")
    return [
        ["".join(cell.itertext()).strip() for cell in row]
        for row in article.findall(f".//table-wrap[@id='{table}']//tbody/tr")
    ]


def evaluate():
    gas = rows("PMC13228496", "T1")
    constants = [float(row[1].split()[0]) for row in rows("PMC13228496", "T6")]
    vc, vo, kc, ko, _ = constants
    original = [float(row[3]) for row in gas]
    oxygen_rates = [float(row[4]) for row in gas]
    percentages = [float(row[1].split("%")[0]) for row in gas]
    henry_multiplier = 3.5e-7 * 101325 * 1e6 / 100
    oxygen = 150.0
    competitive_kc = kc * (1 + oxygen / ko)
    gas_co2 = [percent * henry_multiplier for percent in percentages]
    literal_carboxylation = [vc * c / (competitive_kc + c) for c in gas_co2]
    implied_co2 = [competitive_kc * x / (vc - x) for x in original]
    implied_oxygen_rates = [
        vo * oxygen / (ko * (1 + c / kc) + oxygen) for c in implied_co2
    ]
    # Printed CO2 rates have mixed precision. Use 0.05 everywhere to allow
    # rounding as coarse as the least precise displayed rate.
    half_saturation = [
        [p * (vc / (x + 0.05) - 1), p * (vc / (x - 0.05) - 1)]
        for p, x in zip(percentages, original)
    ]

    # Figure 4C tick centers x=125.5 and 309.5 at rates 0 and 10.
    # Include +/-2 pixels about the visually read column centers and
    # the corresponding printed rate in an interval for each predictor.
    centers = [134, 171, 217, 256, 290]
    support = [
        [min(x - 0.05, (pixel - 2 - 125.5) / 18.4),
         max(x + 0.05, (pixel + 2 - 125.5) / 18.4)]
        for x, pixel in zip(original, centers)
    ]

    table3 = rows("PMC13228496", "T3")
    beta, _, t, _, r2_adjusted = [float(v) for v in table3[0][1:]]
    t_lo, t_hi = t - .005, t + .005
    adj_lo, adj_hi = r2_adjusted - .0005, r2_adjusted + .0005
    possible_df = [
        df for df in range(1, 100)
        if (t_hi**2 - 1) / (t_hi**2 + df) >= adj_lo
        and (t_lo**2 - 1) / (t_lo**2 + df) <= adj_hi
    ]
    df, = possible_df
    original_r = [v / math.sqrt(v*v + df) for v in (t_lo, t_hi)]

    assays = {}
    for pmc, label in [("PMC4085280", "Cai 2014"), ("PMC10992382", "Zhang 2021")]:
        article = ET.parse(SOURCES / f"{pmc}.xml")
        row = article.findall(".//table-wrap")[0].find("./table/tbody/tr")
        numeric = ["".join(cell.itertext()).strip() for cell in row]
        columns = (2, 3) if label == "Cai 2014" else (1, 2)
        assays[label] = [float(numeric[i].split()[0]) for i in columns]
    with (SOURCES / "figure-s9-fits.csv").open() as handle:
        fits = list(csv.DictReader(handle))
    assays["Cai 2025"] = [mean(float(row[k]) for row in fits) for k in ("kcat_s-1", "KC_uM")]

    comparisons = {}
    for label, (new_vc, new_kc) in assays.items():
        table_swap = [new_vc * c / (new_kc * (1 + oxygen / ko) + c) for c in implied_co2]
        gas_swap = [new_vc * c / (new_kc * (1 + oxygen / ko) + c) for c in gas_co2]
        ratio = new_kc / kc
        a = ratio * vc
        b = 1 - ratio
        # Each secant is A V_new / [(A+B*x_i)(A+B*x_j)].
        secants = [
            a * new_vc / ((a + b * left) * (a + b * right))
            for i, first in enumerate(support) for second in support[i+1:]
            for left in first for right in second
        ]
        low, high = min(secants), max(secants)
        # Differences across replicates give a nonnegative weighted average
        # over these secants. The Kantorovich bound gives a minimum cosine.
        theta = math.acos(2 * math.sqrt(low * high) / (low + high))
        new_r_lo = math.cos(math.acos(original_r[0]) + theta)
        new_r_hi = math.cos(max(0, math.acos(original_r[1]) - theta))
        comparisons[label] = {
            "kinetics": [new_vc, new_kc],
            "table_anchored_rates": table_swap,
            "table_anchored_deltas": [new - old for new, old in zip(table_swap, original)],
            "literal_gas_rates": gas_swap,
            "secant_bounds": [low, high],
            "adjusted_r2_bounds": [1 - (1 - r*r) * (df + 1) / df for r in (new_r_lo, new_r_hi)],
            "slope_bounds": [
                (beta - .0005) * new_r_lo / (original_r[1] * high),
                (beta + .0005) * new_r_hi / (original_r[0] * low),
            ],
        }
    return {
        "gas_co2_percent": percentages,
        "assumed_o2_uM": oxygen,
        "literal_gas_baseline": literal_carboxylation,
        "table_baseline": original,
        "table_implied_co2_uM": implied_co2,
        "table_implied_oxygen_rates": implied_oxygen_rates,
        "printed_oxygen_rates": oxygen_rates,
        "common_half_saturation_intervals_percent": half_saturation,
        "predictor_intervals": support,
        "ols_residual_df_inferred": df,
        "published_oxygen_adjusted_r2": float(table3[1][-1]),
        "published_pepc_adjusted_r2": float(table3[2][-1]),
        "comparisons": comparisons,
    }


if __name__ == "__main__":
    print(json.dumps(evaluate(), indent=2))
