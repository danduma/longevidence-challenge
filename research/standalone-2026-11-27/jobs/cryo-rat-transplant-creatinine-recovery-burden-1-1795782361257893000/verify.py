"""Independently extract the pinned worksheet and reproduce the result record."""
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isclose
from pathlib import Path
from xml.dom import minidom
from zipfile import ZipFile

root = Path(__file__).resolve().parent
source = root / "sources/figure7.xlsx"
expected_hash = "ec391e530ec28d6487fc06e0e07d7928e8fd561198af544b0ba48c5f4a35feea"
assert sha256(source.read_bytes()).hexdigest() == expected_hash
reported = json.loads((root / "results.json").read_text())
assert reported["workbook_sha256"] == expected_hash


def text(node, tag):
    return "".join(child.firstChild.data for child in node.getElementsByTagName(tag))


with ZipFile(source) as archive:
    shared = minidom.parseString(archive.read("xl/sharedStrings.xml"))
    strings = [text(item, "t") for item in shared.getElementsByTagName("si")]
    worksheet = minidom.parseString(archive.read("xl/worksheets/sheet10.xml"))

data = {}
for row in worksheet.getElementsByTagName("row"):
    number = row.getAttribute("r")
    cells = {cell.getAttribute("r"): cell for cell in row.getElementsByTagName("c")}
    fields = []
    for column in "ABCD":
        cell = cells[column + number]
        assert not cell.getElementsByTagName("f")
        value = text(cell, "v")
        fields.append(strings[int(value)] if cell.getAttribute("t") == "s" else value)
    if number == "1":
        assert fields == ["group", "experiment", "time.days", "creatinine"]
        continue
    group, animal, time, reading = fields
    series = data.setdefault((group, int(animal)), {})
    assert Q(time) not in series
    series[Q(time)] = Q(reading)

assert set(data) == {(group, i) for group in ("Control", "VN") for i in range(1, 6)}


def integrate(series, baseline, skip=None):
    points = [(day, series[day] - baseline) for day in range(1, 15) if day != skip]
    # Insert exact zero crossings, then apply the trapezoid rule to the clipped curve.
    for (left, a), (right, b) in zip(points, points[1:]):
        if a * b < 0:
            yield left + (right - left) * a / (a - b), Q(0)
    yield from points


def auc(series, baseline, skip=None):
    knots = sorted(integrate(series, baseline, skip))
    return sum((right - left) * (max(0, a) + max(0, b)) / 2
               for (left, a), (right, b) in zip(knots, knots[1:]))


def avg(values):
    values = list(values)
    return sum(values) / len(values)


def effect(values):
    return avg(v for (g, _), v in values.items() if g == "VN") - avg(
        v for (g, _), v in values.items() if g == "Control")


def check(actual, observed):
    assert isclose(actual, observed, rel_tol=1e-12, abs_tol=1e-12), (actual, observed)


assert len(reported["recipients"]) == len(data)
rows = {(r["group"], r["experiment"]): r for r in reported["recipients"]}
assert rows.keys() == data.keys()
metrics = {name: {} for name in ("burden", "raw_auc", "day1", "peak")}
for key, series in data.items():
    assert {day for day in series if 1 <= day <= 14} == set(range(1, 15))
    row = rows[key]
    assert (row["observations"], row["missing_days"], row["longest_interval"]) == (14, [], 1)
    check(series[-1], row["baseline"])
    metrics["burden"][key] = auc(series, series[-1])
    metrics["raw_auc"][key] = auc(series, 0)
    metrics["day1"][key] = series[1]
    metrics["peak"][key] = max(series[day] for day in range(1, 15))
    for name, values in metrics.items():
        check(values[key], row[name])

for name, values in metrics.items():
    for group in ("Control", "VN"):
        check(avg(v for (g, _), v in values.items() if g == group),
              reported["group_means"][group][name])
burdens = metrics["burden"]
check(effect(burdens), reported["difference"])
check(effect(metrics["raw_auc"]), reported["raw_auc_difference"])
omissions = {}
for key, row in rows.items():
    omissions[key] = effect({other: v for other, v in burdens.items() if other != key})
    check(omissions[key], row["difference_if_omitted"])
low, high = reported["leave_one_out_range"]
check(min(omissions.values()), low)
check(max(omissions.values()), high)
masked = reported["joint_omitted_day_differences"]
assert set(masked) == {str(day) for day in range(2, 14)}
for day, observed in masked.items():
    check(effect({key: auc(series, series[-1], int(day)) for key, series in data.items()}),
          observed)
print(f"Verified 10 recipients, 140 in-window observations, and all sensitivity results. "
      f"Difference = {float(effect(burdens)):.6f} mg·day/dL.")
