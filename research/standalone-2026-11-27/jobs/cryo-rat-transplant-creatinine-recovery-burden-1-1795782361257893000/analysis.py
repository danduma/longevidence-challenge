"""Calculate recipient-level early creatinine burden from the released workbook."""
from collections import defaultdict
import hashlib
import json
from pathlib import Path
from statistics import mean
from xml.etree import ElementTree as ET
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
WORKBOOK = ROOT / "sources/figure7.xlsx"


def observations():
    with ZipFile(WORKBOOK) as workbook:
        def read(member):
            return ET.fromstring(workbook.read("xl/" + member))

        strings = ["".join(item.itertext()) for item in read("sharedStrings.xml")]
        sheet = next(s for s in read("workbook.xml").findall(".//{*}sheet")
                     if s.get("name") == "Fig 7")
        relationship_id = next(value for key, value in sheet.attrib.items()
                               if key.endswith("}id"))
        target = next(r.get("Target") for r in read("_rels/workbook.xml.rels")
                      if r.get("Id") == relationship_id)
        rows = read(target).findall(".//{*}row")

    table = defaultdict(dict)
    for row in rows:
        cells = {}
        for cell in row:
            column = cell.get("r").rstrip("0123456789")
            value = cell.findtext("{*}v")
            if value is not None:
                cells[column] = strings[int(value)] if cell.get("t") == "s" else value
        if row.get("r") == "1":
            assert [cells[c] for c in "ABCD"] == [
                "group", "experiment", "time.days", "creatinine"]
            continue
        group, experiment, day = (cells[c] for c in "ABC")
        if "D" in cells:
            values = table[group, int(experiment)]
            day = float(day)
            assert day not in values
            values[day] = float(cells["D"])
    return table


def positive_area(points, baseline):
    area = 0.0
    for (start, first), (end, last) in zip(points, points[1:]):
        low, high = sorted((first - baseline, last - baseline))
        if low >= 0:
            area += (end - start) * (low + high) / 2
        elif high > 0:
            area += (end - start) * high**2 / (2 * (high - low))
    return area


def contrast(recipients, field="burden"):
    return mean(r[field] for r in recipients if r["group"] == "VN") - mean(
        r[field] for r in recipients if r["group"] == "Control")


def calculate(table):
    recipients = []
    omitted_day = {day: [] for day in range(2, 14)}
    for (group, experiment), series in sorted(table.items()):
        baseline = series[-1]
        points = sorted((day, value) for day, value in series.items() if 1 <= day <= 14)
        days = [day for day, value in points]
        assert days[0] == 1 and days[-1] == 14
        recipient = dict(group=group, experiment=experiment, baseline=baseline,
                         observations=len(days),
                         missing_days=sorted(set(range(1, 15)) - set(days)),
                         longest_interval=max(b-a for a, b in zip(days, days[1:])),
                         burden=positive_area(points, baseline),
                         raw_auc=positive_area(points, 0),
                         day1=series[1], peak=max(value for day, value in points))
        recipients.append(recipient)
        for day, scenarios in omitted_day.items():
            remaining = [point for point in points if point[0] != day]
            scenarios.append(dict(group=group, burden=positive_area(remaining, baseline)))

    for recipient in recipients:
        recipient["difference_if_omitted"] = contrast(
            [other for other in recipients if other is not recipient])
    groups = {
        group: {field: mean(r[field] for r in recipients if r["group"] == group)
                for field in ("burden", "raw_auc", "day1", "peak")}
        for group in ("Control", "VN")
    }
    omissions = [r["difference_if_omitted"] for r in recipients]
    return dict(workbook_sha256=hashlib.sha256(WORKBOOK.read_bytes()).hexdigest(),
                recipients=recipients, group_means=groups,
                difference=contrast(recipients),
                raw_auc_difference=contrast(recipients, "raw_auc"),
                leave_one_out_range=[min(omissions), max(omissions)],
                joint_omitted_day_differences={day: contrast(rows)
                                              for day, rows in omitted_day.items()})


if __name__ == "__main__":
    (ROOT / "results.json").write_text(json.dumps(calculate(observations()), indent=2) + "\n")
