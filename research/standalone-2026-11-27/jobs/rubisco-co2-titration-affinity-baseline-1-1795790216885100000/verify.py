"""Independently check the released panel, endpoint arithmetic and pair ledger."""
import csv
from fractions import Fraction
from itertools import combinations, permutations
import json
from math import isclose
from pathlib import Path
import re
from statistics import correlation
from collections import defaultdict

root = Path(__file__).resolve().parent


def records(name):
    with (root / "sources" / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


result = json.loads((root / "results.json").read_text())
data = records("in_vitro_data_summary.csv")
boot = {r["mutant"]: r for r in records("2024_03_18_bootstrap_update_kH.csv")}
pub = {r["mutant"]: r for r in records("supplement2.csv")}
growth = {r["mutant"]: r for r in records("2023_09_08_Ru_enrich_fits.csv")}
groups = defaultdict(dict)
for row in data:
    for label, kc, lo, hi in [
        ("Savage", "Savage Kc", "Savage Kc error -", "Savage Kc error +"),
        ("Oliver", "Oliver Kc", "Oliver Kc error", "Oliver Kc error"),
        (row["citation"], "Kc (uM CO2)", "Kc (uM CO2) error", "Kc (uM CO2) error"),
    ]:
        if row[kc]:
            groups[label][row["Mutation"]] = tuple(
                float(row[c]) if row[c] else None for c in
                (kc, lo, hi, "Kc fit (median)")
            )
for row in records("supplement-literature-kc.csv"):
    study = row["citation"]
    if study in groups and row["Mutation"] == "WT" and "WT" not in groups[study]:
        error = row["Kc (uM CO2) error"]
        error = float(error) if error else None
        groups[study]["WT"] = (float(row["Kc (uM CO2)"]), error, error, 0.149)

notebook = json.loads((root / "sources/figure_3.ipynb").read_text())
code = "\n".join("".join(c["source"]) for c in notebook["cells"] if c["cell_type"] == "code")
low_cols = re.findall(r"'(NP_11_66_\d+)'", re.search(r"'0\.2percent_CO2'\s*:\s*\[(.*?)\]", code, re.S)[1])
high_cols = re.findall(r"'(NP_11_66_\d+)'", re.search(r"'5percent_CO2_20uM_IPTG'\s*:\s*\[(.*?)\]", code, re.S)[1])
assert len(low_cols) == 3 and len(high_cols) == 9


def score(name):
    if name == "WT":
        low, high, counts = Fraction(1), Fraction(1), (0, 0)
    elif name not in growth:
        return None, None, None, (0, 0)
    else:
        samples = [[Fraction(growth[name][c]) for c in cols if growth[name][c]]
                   for cols in (low_cols, high_cols)]
        counts = tuple(map(len, samples))
        low, high = (sum(values) / len(values) if values else None for values in samples)
    if low is None or high is None or low <= 0 or high <= 0:
        return low, high, None, counts
    # Rearrange the two saturation factors before forming the ratio.
    return low, high, (high / low) * 25 * Fraction(1988, 13940), counts


def close(actual, expected):
    if expected is None:
        assert actual is None
    else:
        assert isclose(actual, float(expected), rel_tol=1e-10, abs_tol=1e-12), (actual, expected)


def rank_values(values):
    ordered = sorted(values)
    return [(ordered.index(v) + len(ordered) - ordered[::-1].index(v) + 1) / 2
            for v in values]


def check_summary(rows, summary):
    eligible = {n: row for n, row in rows.items() if row[3] is not None and score(n)[2] is not None}
    assert (summary["measured"], summary["fit"], summary["contrast"], summary["paired"]) == (
        len(rows), sum(r[3] is not None for r in rows.values()),
        sum(score(n)[2] is not None for n in rows), len(eligible))
    order = sorted(eligible, key=lambda n: eligible[n][0])
    target = [eligible[n][0] for n in order]
    expected_pairs = []
    for a, b in combinations(order, 2):
        ka, _, plus, fa = rows[a]
        kb, minus, _, fb = rows[b]
        if None in rows[a][1:3] or None in rows[b][1:3]:
            status = "unknown"
        else:
            status = "resolved" if kb - ka > plus + minus else "overlap"

        def outcome(x, y):
            return "tie" if x == y or ka == kb else "correct" if x < y else "incorrect"

        expected_pairs.append(dict(variants=[a, b], status=status,
                                   fit=outcome(fa, fb), contrast=outcome(score(a)[2], score(b)[2])))
    assert summary["pairs"] == expected_pairs
    for name, values in (("fit", [eligible[n][3] for n in order]),
                         ("contrast", [score(n)[2] for n in order])):
        expected = correlation(rank_values(target), rank_values(values)) if min(
            len(set(target)), len(set(values))) >= 2 else None
        close(summary["rho"][name], expected)
        for status in ("all", "resolved", "overlap", "unknown"):
            for verdict in ("correct", "incorrect", "tie"):
                assert summary["counts"][status][name][verdict] == sum(
                    p[name] == verdict and status in ("all", p["status"]) for p in expected_pairs
                )


assert groups.keys() == result["series"].keys()
for study, rows in groups.items():
    output = result["series"][study]
    assert set(rows) == {r["variant"] for r in output["rows"]}
    for row in output["rows"]:
        n = row["variant"]
        for key, expected in zip(("kc", "minus", "plus", "fit"), rows[n]):
            close(row[key], expected)
        low, high, contrast, counts = score(n)
        for key, value in zip(("low", "high", "contrast"), (low, high, contrast)):
            close(row[key], value)
        assert (row["n_low"], row["n_high"]) == counts
        qc = float(boot[n]["Km_qbcov"]) if n in boot else None
        close(row["qbcov"], qc)
        if n in pub and row["fit"] is not None:
            assert isclose(row["fit"], float(pub[n]["Km_median"]), rel_tol=1e-8)
            for index, col in enumerate(high_cols, 1):
                close(float(pub[n][f"rep{index}"]), float(growth[n][col]))
    check_summary(rows, output["all"])
    named = {"A102Y", "V266T", "V266G", "A289C", "A289T", "A102F", "A289G"}
    check_summary({n: r for n, r in rows.items() if n not in named},
                  output["without_documented_screen_examples"])
    check_summary({n: r for n, r in rows.items() if n != "WT"}, output["without_wt"])
    check_summary({n: r for n, r in rows.items()
                   if n in boot and float(boot[n]["Km_qbcov"]) < 1}, output["qbcov_below_1"])

panel = {n: r for n, r in groups["Savage"].items() if r[3] is not None}
assert list(panel) == result["figure"]["variants"]
check_summary(panel, result["figure_matched"])
n = len(panel)
measured_order = sorted(panel, key=lambda k: panel[k][0])
fit_rank = [sorted(panel, key=lambda k: panel[k][3]).index(k) for k in measured_order]
total_squared = sum((i - j)**2 for i, j in enumerate(fit_rank))
scale = n * (n**2 - 1)
statistic = scale - 6 * total_squared
close(result["figure"]["rho"], Fraction(statistic, scale))
assert round(result["figure"]["rho"], 2) == 0.96
null = [scale - 6 * sum((i - j)**2 for i, j in enumerate(p))
        for p in permutations(range(n))]
extreme = sum(abs(v) >= abs(statistic) for v in null)
assert (extreme, len(null)) == (result["figure"]["extreme"], result["figure"]["permutations"])
close(result["figure"]["two_sided_exact_p"], Fraction(extreme, len(null)))
print("Verified Figure 3f ranks, endpoint data and all within-series pair comparisons.")
