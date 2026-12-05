"""Independently read source tables and verify every reported comparison."""
import csv
import html
import itertools
import json
import math
import re
import statistics
import xml.etree.ElementTree as ET
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SRC = ROOT / "sources"


def csv_rows(name):
    with (SRC / name).open(newline="") as handle:
        return list(csv.DictReader(handle))


def numbers(cell):
    return [float(x) for x in re.findall(r"\d+(?:\.\d+)?", cell)]


def confirm(published, subset, endpoint, field="biological_SD"):
    for name, cell in published.items():
        mean, spread, *extra = numbers(cell)
        r = subset[name, endpoint]
        assert (mean, spread, field) == (float(r["mean"]), float(r["spread"]), r["spread_type"])
        if field == "technical_SD":
            assert int(r["n"]) == extra[0]
        if field == "biological_SD":
            assert int(r["n"]) == 3


def close(a, b):
    assert math.isclose(float(a), float(b), rel_tol=1e-11, abs_tol=1e-13), (a, b)


def reference_interval(x, y, dx, dy):
    # Map two intervals into log space, then compute their separation and diameter across endpoints.
    l, h = (math.log10(z) for z in (x - dx, x + dx))
    m, n = (math.log10(z) for z in (y - dy, y + dy))
    return max(l - n, m - h, 0) / 2, max(n - l, h - m) / 2


def main():
    measured = csv_rows("panel-values.csv")
    table = ET.parse(SRC / "PMC5363358.xml").find(".//table-wrap")
    data = [["".join(cell.itertext()).strip() for cell in row] for row in table.findall(".//tr")]
    subset = {(r["preparation"], r["endpoint"]): r for r in measured if r["panel"] == "Atkinson"}
    names = ("WT", "1a3b", "1a2b", "1A_At", "1A_AtMOD", "S2_Cr")
    for idx, endpoint in ((2, "KC"), (3, "KC_air"), (5, "S")):
        confirm(dict(zip(names, data[idx][1:])), subset, endpoint,
                "technical_SD" if endpoint == "S" else "biological_SD")
    assert {r["rbcl"] for r in subset.values()} == {"Col-0"}

    page = (SRC / "chlamydomonas.html").read_text()
    tables = re.findall(r"<table\b.*?</table>", page, re.S)
    table = next(t for t in tables if "Penta/ABSO" in t and "Triple" in t)
    subset = {(r["preparation"], r["endpoint"]): r for r in measured if r["panel"] == "Chlamydomonas"}
    for tr in re.findall(r"<tr\b.*?</tr>", table, re.S):
        cells = [html.unescape(re.sub(r"<[^>]*>", "", s)).strip()
                 for s in re.findall(r"<td\b[^>]*>(.*?)</td>", tr, re.S)]
        if cells:
            name = "WT" if cells[0] == "Wild type" else cells[0]
            confirm({name: cells[1]}, subset, "S")
            confirm({name: cells[4]}, subset, "KC")
    algal_groups = {"WT": "native", "ABSO": "native", "Penta": "penta",
                    "Penta/ABSO": "penta", "Triple": "triple"}
    assert all(r["rbcl"] == algal_groups[name] for (name, _), r in subset.items())
    growth = (SRC / "cavanagh-table2.txt").read_text()
    subset = {(r["preparation"], r["endpoint"]): r for r in measured if r["panel"] == "Growth"}
    for temp, kc, s in re.findall(r"^(\d+) \| (.*) \| (.*)$", growth, re.M):
        for endpoint, cell in (("KC", kc), ("S", s)):
            confirm({temp + "C": cell}, subset, endpoint, "reported_SE")

    saved = json.loads((ROOT / "results.json").read_text())
    archive = {r["target"]: r for r in csv_rows("summary_nestedcv.csv")}
    errors = {}
    for target in ("KC", "S"):
        predictions = csv_rows(f"pred_{target}.csv")
        errors[target] = [
            abs(Decimal(r["y_true"]) - Decimal(r["y_pred"])) for r in predictions
        ]
        e = errors[target]
        rms = (sum(v*v for v in e) / len(e)).sqrt()
        assert archive[target]["log10"] == "True"
        assert saved["archive"][target]["n"] == int(archive[target]["n"]) == len(e)
        close(archive[target]["rmse"], rms)
        close(saved["archive"][target]["rmse"], rms)
        close(saved["archive"][target]["mae"], sum(e) / len(e))
        close(saved["archive"][target]["median_ae"], statistics.median(e))

    key = lambda r: (r["panel"], r["endpoint"], r["a"], r["b"])
    reported = {key(r): r for r in saved["pairs"]}
    covered = set()
    for a, b in itertools.combinations(measured, 2):
        if (a["panel"], a["rbcl"], a["endpoint"]) != (b["panel"], b["rbcl"], b["endpoint"]):
            continue
        endpoint = a["endpoint"]
        k = a["panel"], endpoint, a["preparation"], b["preparation"]
        covered.add(k)
        r = reported[k]
        x, y, dx, dy = (Decimal(v) for v in (a["mean"], b["mean"], a["spread"], b["spread"]))
        logs = x.log10(), y.log10()
        optimum = Decimal(r["optimum"]).log10()
        floor = abs(logs[0] - logs[1]) / 2
        close(r["floor"], floor)
        close(max(abs(v - optimum) for v in logs), floor)
        close(r["error_factor"], (max(x, y) / min(x, y)).sqrt())
        assert r["spread_type"] == a["spread_type"]
        args = tuple(map(float, (x, y, dx, dy)))
        for actual, expected in zip(r["one_spread"], reference_interval(*args), strict=True):
            close(actual, expected)
        if a["spread_type"] == "biological_SD":
            # Independently solve the df=2 Student tail equation by bisection.
            left, right = 0.0, 100.0
            for _ in range(60):
                mid = (left + right) / 2
                if 0.5 - mid / (2 * math.hypot(mid, math.sqrt(2))) > 0.0125:
                    left = mid
                else:
                    right = mid
            scale = right / math.sqrt(3)
            interval = reference_interval(args[0], args[1], args[2]*scale, args[3]*scale)
            for actual, expected in zip(r["pairwise_95"], interval, strict=True):
                close(actual, expected)
        else:
            assert r["pairwise_95"] is None
        if endpoint == "KC_air":
            assert r["fraction_rmse"] is None and r["fraction_abs_errors_below"] is None
        else:
            close(r["fraction_rmse"], float(floor) / saved["archive"][endpoint]["rmse"])
            close(r["fraction_abs_errors_below"], sum(v < floor for v in errors[endpoint]) / len(errors[endpoint]))

    assert covered == set(reported) and len(covered) == len(saved["pairs"]) == 55
    focal = reported["Chlamydomonas", "KC", "Penta", "Penta/ABSO"]
    rmse = saved["archive"]["KC"]["rmse"]
    assert 0 < focal["pairwise_95"][0] < focal["floor"] < rmse < focal["pairwise_95"][1]
    assert focal["floor"] == max(r["floor"] for r in reported.values())
    assert max(r["floor"] for r in reported.values() if r["endpoint"] == "S") < saved["archive"]["S"]["median_ae"]


if __name__ == "__main__":
    main()
    print("Verified 55 pair-endpoint comparisons and both Table 3 prediction exports.")
