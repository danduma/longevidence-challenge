"""Independently check the source crosswalk, released target and proposed row change."""
import csv
import json
import math
import re
from decimal import Decimal
from pathlib import Path
from xml.dom import minidom
from zipfile import ZipFile

root = Path(__file__).resolve().parent
sources = root / "sources"
reported = json.loads((root / "results.json").read_text())

with ZipFile(sources / "bi9b00237_si_002.xlsx") as book:
    shared = minidom.parseString(book.read("xl/sharedStrings.xml"))
    strings = ["".join(t.firstChild.data for t in si.getElementsByTagName("t") if t.firstChild)
               for si in shared.getElementsByTagName("si")]
    sheet = minidom.parseString(book.read("xl/worksheets/sheet1.xml"))
    assert b"absPath" not in book.read("xl/workbook.xml")

rows = {}
for row in sheet.getElementsByTagName("row"):
    cells = {}
    for cell in row.getElementsByTagName("c"):
        values = cell.getElementsByTagName("v")
        if values:
            value = values[0].firstChild.data
            column = cell.getAttribute("r").rstrip("0123456789")
            kind = cell.getAttribute("t")
            if kind == "s":
                value = strings[int(value)]
            elif kind == "b":
                value = str(value == "1")
            cells[column] = value
    rows[int(row.getAttribute("r"))] = cells

assert [rows[1][c] for c in ("B", "C", "D", "E", "K", "L", "S", "T", "X", "Z")] == [
    "species", "identifier", "primary", "mutant", "S", "S_SD", "temp_C", "pH", "note", "pmid_or_doi"
]
paper = (sources / "andrews1985-excerpt.txt").read_text()
caption = {name: (Decimal(value), Decimal(sd)) for name, value, sd in
           re.findall(r"^(.+?) \| ([\d.]+) \| ([\d.]+)$", paper, re.M)}
s1_figure = [(i, row) for i, row in rows.items()
             if row.get("Z") == "3921534" and row.get("X") == "Figure 3"]
assert len(s1_figure) == 3
# Check all three S1 entries from this figure against caption values at its precision.
names = {"Spinacia oleracea": "native spinach", "Synechococcus 6301": "native Synechococcus",
         "Rhodospirillum rubrum": "R. rubrum"}
for _, row in s1_figure:
    point, sd = caption[names[row["B"]]]
    assert abs(Decimal(row["K"]) - point) <= Decimal("0.5")
    assert Decimal(row["L"]) == sd
assert caption["reassembled Synechococcus enzyme"] == (68, 3)
assert caption["reassembled Synechococcus/spinach hybrid"] == (68, 2)

(index, target), = [(i, row) for i, row in s1_figure if row["C"].startswith("7002_S_")]
assert (target["D"], target["E"], target["F"]) == ("1", "0", "False")
assert (Decimal(target["K"]), Decimal(target["L"])) == (Decimal("67.2"), Decimal(2))
assert abs(Decimal(target["K"]) - caption["native Synechococcus"][0]) < min(
    abs(Decimal(target["K"]) - value) for name, (value, _) in caption.items()
    if name.startswith("reassembled")
)
assert reported["row"] == dict(zip(
    ["excel_row", "species", "identifier", "pmid_or_doi", "note", "S", "S_SD", "pH", "temp_C"],
    [index, *(target[c] for c in ("B", "C", "Z", "X", "K", "L", "T", "S"))]
))
historical = re.search(r"ACMM (\d+) \(Andrews and Ballment, 1983\)", paper)[1]
alias_doc = (sources / "andrews-ballment-1984-excerpt.txt").read_text()
number, alias = re.search(r"ACMN (\d+) \(formerly (RRIMP N1)\)", alias_doc).groups()
assert historical == number
assert alias in (sources / "andrews-ballment-1983-excerpt.txt").read_text()
catalogue = (sources / "aoacc-excerpt.txt").read_text()
collection, accession = re.search(r"^(ANACC) \| (CS-\d+) \| " + alias + r" \(S1\)", catalogue, re.M).groups()
assert "Queenscliff" in catalogue
assert all(word in (sources / "utex-625.html").read_text() for word in ("Waller Creek", "PCC 6301"))
assert all(word in (sources / "ccap-1400-1.html").read_text() for word in ("Magueyes Island", "PR-6", "PCC 7002"))
donor = f"Synechococcus sp. ACMM {number} / {alias} / {collection} {accession}"
old = target["B"]
prefix = "Synechococcus " + target["C"].split("_")[0]
assert reported["patch"] == {"identifier": target["C"], "species_before": old, "species_after": donor}

with (sources / "flamholz_rubisco_wt_meta.csv").open() as file:
    mapping = {r["species"]: r["uniprot_accession"] for r in csv.DictReader(file)}
assert reported["released_accessions"] == {old: mapping[old], prefix: mapping[prefix]}
assert (mapping[old], mapping[prefix]) == ("P00880", "Q44176")
with (sources / "pred_S.csv").open() as file:
    archived = {r["species"]: float(r["y_true"]) for r in csv.DictReader(file)}

for scenario, destination in [("released_species_key", old),
                              ("identifier_prefix_counterfactual", prefix),
                              ("source_resolved", donor)]:
    for name in (old, prefix, donor):
        values = sorted(Decimal(row["K"]) for i, row in rows.items()
                        if row.get("D") == "1" and row.get("E") == "0" and "K" in row
                        and (destination if i == index else row.get("B")) == name)
        n = len(values)
        midpoint = (values[(n - 1) // 2] + values[n // 2]) / 2 if n else None
        expected = {"n": n, "median": float(midpoint) if n else None}
        assert reported["scenarios"][scenario][name] == expected, (scenario, name)
        if scenario == "released_species_key" and n:
            assert math.isclose(math.log10(float(midpoint)), archived[name], abs_tol=1e-12)
assert reported["scenarios"]["source_resolved"][old] == {"n": 8, "median": 42.0}
assert reported["scenarios"]["source_resolved"][prefix] == {"n": 1, "median": 46.0}
print("Verified Figure 3 crosswalk, one-row provenance patch and affected archived targets.")
