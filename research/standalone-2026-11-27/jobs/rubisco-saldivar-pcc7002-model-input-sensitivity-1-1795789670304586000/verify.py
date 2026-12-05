"""Independently check source transcription, model and regression bounds."""
import csv
from itertools import combinations, product
import json
import math
from pathlib import Path
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parent
SOURCES = ROOT / "sources"


def check(condition, label):
    if not condition:
        raise AssertionError(label)


def close(observed, expected):
    check(math.isclose(observed, expected, rel_tol=1e-10, abs_tol=1e-10),
          f"{observed} != {expected}")


def same(observed, expected):
    check(len(observed) == len(expected), "length mismatch")
    for a, b in zip(observed, expected):
        close(a, b)


def table(article, n):
    xml = ElementTree.parse(SOURCES / (article + ".xml"))
    wrap = xml.findall(".//table-wrap")[n-1]
    return [[("".join(c.itertext())).strip() for c in row]
            for row in wrap.findall(".//tbody/tr")]


def verify(result):
    preprint = "PMC13228496"
    old_v, ov, old_k, ok, _ = [float(row[1].split()[0]) for row in table(preprint, 6)]
    gas_rows = table(preprint, 1)
    g = [float(row[1].partition("%")[0]) for row in gas_rows]
    x = [float(row[3]) for row in gas_rows]
    oxy_printed = [float(row[4]) for row in gas_rows]
    oxygen = result["assumed_o2_uM"]
    check(oxygen == 150, "the documented conditional oxygen input changed")
    same(result["table_baseline"], x)
    same(result["gas_co2_percent"], g)
    same(result["printed_oxygen_rates"], oxy_printed)
    solubility = 101325 * .35 / 100
    common = 1 + oxygen / ok

    def occupancies(c, k):
        weights = 1, c/k, oxygen/ok
        return weights[1] / sum(weights), weights[2] / sum(weights)

    gas_co2 = [p * solubility for p in g]
    same(result["literal_gas_baseline"], [old_v * occupancies(c, old_k)[0] for c in gas_co2])
    anchored = result["table_implied_co2_uM"]
    for c, xc, oo, expected in zip(anchored, x, oxy_printed, result["table_implied_oxygen_rates"]):
        carbon, oxy = occupancies(c, old_k)
        close(old_v * carbon, xc)
        close(ov * oxy, expected)
        check(abs(expected - oo) < .005, "oxygen table rounding")
    limits = [[p * old_v / v - p for v in (rate+.05, rate-.05)] for p, rate in zip(g, x)]
    for got, expected in zip(result["common_half_saturation_intervals_percent"], limits):
        same(got, expected)
    check(max(a for a, _ in limits) > min(b for _, b in limits), "common-scale baseline failure")

    tb3 = table(preprint, 3)
    close(result["published_oxygen_adjusted_r2"], float(tb3[1][-1]))
    close(result["published_pepc_adjusted_r2"], float(tb3[2][-1]))
    slope = float(tb3[0][1])
    t = float(tb3[0][3])
    adj = float(tb3[0][5])
    df_bounds = [(u*u - 1)/v - u*u for u, v in
                 product((t-.005, t+.005), (adj-.0005, adj+.0005))]
    df = math.ceil(min(df_bounds))
    check(df == math.floor(max(df_bounds)) == result["ols_residual_df_inferred"] == 42,
          "OLS degrees of freedom")
    raw_r_min, raw_r_max = [math.sqrt(1 / (1+df/u**2)) for u in (t-.005, t+.005)]
    support = result["predictor_intervals"]
    for row, xc, pixel in zip(support, x, (134, 171, 217, 256, 290)):
        same(row, [min(xc-.05, (pixel-127.5)*10/184),
                   max(xc+.05, (pixel-123.5)*10/184)])
    check(support[-1][0] < 9 < support[-1][1] and (292-125.5)/18.4 < 9.55,
          "highest published predictor and plot column must remain distinguishable")

    with (SOURCES / "figure-s9-fits.csv").open() as handle:
        s9 = list(csv.reader(handle))[1:]
    pairs = [
        tuple(float(v.split()[0]) for v in table("PMC4085280", 1)[0][2:4]),
        tuple(float(v.split()[0]) for v in table("PMC10992382", 1)[0][1:3]),
        tuple(sum(float(row[i]) for row in s9)/3 for i in (1, 2)),
    ]
    for label, (vc, kc) in zip(("Cai 2014", "Zhang 2021", "Cai 2025"), pairs):
        item = result["comparisons"][label]
        same(item["kinetics"], [vc, kc])
        table_new = [vc * occupancies(c, kc)[0] for c in anchored]
        same(item["table_anchored_rates"], table_new)
        same(item["literal_gas_rates"], [vc * occupancies(c, kc)[0] for c in gas_co2])
        same(item["table_anchored_deltas"], [a-b for a,b in zip(table_new, x)])
        check(all(a < b for a,b in zip(table_new, table_new[1:])), "rate order")

        def changed_rate(old):
            c = old_k * common / (old_v/old - 1)
            carb, oxy = occupancies(c, kc)
            close(ov * oxy, ov * oxygen/(ok+oxygen) * (1-carb))
            return vc * carb

        slopes = [(changed_rate(b)-changed_rate(a))/(b-a)
                  for lo, hi in combinations(support, 2) for a, b in product(lo, hi)]
        m, big = min(slopes), max(slopes)
        same(item["secant_bounds"], [m, big])
        cos_theta = math.sqrt(1 - ((big-m)/(big+m))**2)
        sin_theta = (big-m)/(big+m)
        lower = raw_r_min*cos_theta - math.sqrt(1-raw_r_min**2)*sin_theta
        upper = raw_r_max*cos_theta + math.sqrt(1-raw_r_max**2)*sin_theta
        check(cos_theta > raw_r_max, "upper angle truncation")
        adjusted = [(r*r*(df+1)-1)/df for r in (lower, upper)]
        same(item["adjusted_r2_bounds"], adjusted)
        same(item["slope_bounds"], [(slope-.0005)*lower/(raw_r_max*big),
                                   (slope+.0005)*upper/(raw_r_min*m)])
        check(math.sqrt(df)*lower / math.sqrt(1-lower**2) > 4.9, "weakest naive OLS t")
        check(adjusted[0] < result["published_oxygen_adjusted_r2"] < adjusted[1],
              "published oxygenation comparator within envelope")


if __name__ == "__main__":
    verified = json.loads((ROOT / "results.json").read_text())
    verify(verified)
    print("Verified source inputs, conditional OLS bounds, and baseline discrepancies.")
