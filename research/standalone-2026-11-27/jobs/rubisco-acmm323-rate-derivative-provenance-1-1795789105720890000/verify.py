"""Verify the result from the original workbook, table extracts, and article XML."""
import csv
import hashlib
import json
import math
import re
import statistics
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent
S = ROOT / "sources"
result = json.loads((ROOT / "results.json").read_text())


def text(element):
    return " ".join("".join(element.itertext()).split())


def source_table(file, number):
    root = ET.parse(S / f"{file}.xml")
    return next(t for t in root.findall(".//table-wrap")
                if text(t.find("label")).rstrip(".") == f"Table {number}")


def number(cell):
    return float(text(cell).split()[0])


with zipfile.ZipFile(S / "bi9b00237_si_002.xlsx") as workbook:
    shared = [text(item) for item in ET.fromstring(workbook.read("xl/sharedStrings.xml"))]
    sheet = ET.fromstring(workbook.read("xl/worksheets/sheet1.xml"))
    rows = []
    for physical in sheet.findall(".//{*}row"):
        row = {}
        for cell in physical.findall("{*}c"):
            value = cell.findtext("{*}v")
            if value is not None:
                col = re.match(r"[A-Z]+", cell.attrib["r"]).group()
                row[col] = shared[int(value)] if cell.get("t") == "s" else value
        rows.append(row)

candidate = [r for r in rows if r.get("B") == "Synechococcus 7002"
             and set(r).intersection("I G Q".split())]
primary = [r for r in candidate if (r["D"], r["E"]) == ("1", "0")]
assert len(candidate) == result["s1_species_label_candidates"] == 2
assert len(primary) == result["s1_primary_wt_candidates"] == 1
direct, = primary
assert direct["Z"] == "3921534" and "assuming all sites activated" in direct["X"]
sav, = [r for r in candidate if r["Z"] == "20142476"]
assert "from andrews 1985" in sav["X"].lower()
badger, = [r for r in rows if r.get("C") == "7002_badger"]
assert (badger["B"], badger["D"]) == ("Synechococcus 6301", "0")
assert "unknown primary source" in badger["X"]

table = [line.split("\t") for line in (S / "table-ii.tsv").read_text().splitlines()[1:]]
assert len(table) == 4
matched = [r for r in table if r[2] == "CO2" and tuple(map(float, r[3:5])) ==
           (float(direct["G"]), float(direct["H"]))]
co2, = matched
rubp, = [r for r in table if r[:2] == co2[:2] and r[2] == "RuBP"]
assert co2[:2] == ["ACMM 323", "homologous"]
assert "ACMM 323" in (S / "andrews1985-excerpt.txt").read_text()
assert "PR-6" in (S / "ccap-1400-1.html").read_text()
assert math.isclose(float(rubp[3]), float(direct["Q"]))
assert float(rubp[4]) == float(direct["R"])
mass_rate = float(co2[5])
assert (float(sav["I"]), float(sav["J"])) == (mass_rate, float(co2[6]))
assert round(mass_rate / 60 / (1 / 52), 1) == float(direct["I"])
assert math.isclose(result["table_ii_apparent_turnover_at_52kDa_all_sites_active_s-1"],
                    mass_rate / 60 / (1 / 52))
assert math.isclose(10 ** result["apparent_pKa_shift_if_concentration_scaling_only"],
                    float(sav["G"]) / float(co2[3]))

for endpoint, col in (("vC", "I"), ("KC", "G"), ("KRuBP", "Q")):
    with (S / f"pred_{endpoint}.csv").open(newline="") as handle:
        archived, = (r for r in csv.DictReader(handle) if r["species"] == direct["B"])
    assert math.isclose(10 ** float(archived["y_true"]), float(direct[col]))
    assert result["released_log10_targets"][endpoint] == float(archived["y_true"])

study_pairs = {}
for key, pmc, label, columns in (
    ("cai2014_table1", "PMC4085280", "WT", (2, 3, 5)),
    ("zhang2021_table1", "PMC10992382", "7002 Rubisco", (1, 2, None)),
):
    matching, = [r for r in source_table(pmc, 1).findall(".//tbody/tr") if text(r[0]) == label]
    study_pairs[key] = [number(matching[i]) if i is not None else None for i in columns]
    article = ET.parse(S / f"{pmc}.xml")
    assert "PCC 7002" in text(article.getroot()) or "PCC7002" in text(article.getroot())

with zipfile.ZipFile(S / "PBI-23-3382-s002.docx") as supplement:
    caption = text(ET.fromstring(supplement.read("word/document.xml")))
    assert "Rubisco was assayed in parallel" in caption
    assert hashlib.sha256(supplement.read("word/media/image9.tiff")).digest() == hashlib.sha256(
        (S / "figure-s9.tiff").read_bytes()).digest()
with (S / "figure-s9-fits.csv").open(newline="") as handle:
    panels = list(csv.reader(handle))[1:]
assert len({r[0] for r in panels}) == 3
assert all(r[0].startswith("Syn7002 ") for r in panels)
study_pairs["cai2025_figure_s9"] = [
    statistics.fmean(float(row[col]) for row in panels) for col in (1, 2)
] + [None]
assert study_pairs == result["verified_study_records"]

aliases = {r["C"]: [round(float(r[col]), 8) if col in r else None for col in ("I", "G", "Q")]
           for r in candidate}
with (S / "historical.tsv").open(newline="") as handle:
    for row in list(csv.reader(handle, delimiter="\t"))[1:]:
        assert row[-1].startswith(("Andrews and Lorimer 1985", "Savir et al. 2010"))
        pair = [float(v) if v else None for v in row[2:5]]
        assert pair[:2] == aliases[sav["C"]][:2]
        aliases[row[0]] = pair
assert aliases == result["s1_rate_and_affinity_aliases_and_other_citations"]
model_rows = source_table("PMC13228496", 6).findall(".//tbody/tr")
model_pair = [number(model_rows[i][1]) for i in (0, 2)]
assert "Cummins et al." in text(source_table("PMC13228496", 6))
assert model_pair == aliases[sav["C"]][:2] == result["model_input_pair_2026"]

raw = list(aliases.values()) + list(study_pairs.values())
assert len(raw) == result["raw_paired_records"] == 8
assert len(raw) + 1 == result["raw_paired_records_including_model_input"]
assert len(set(tuple(r[:2]) for r in raw)) == result["distinct_numeric_pairs"] == 5
assert [sum(v is not None for v in col) for col in zip(*raw)] == result["raw_endpoint_counts"]
assert [sum(v is not None for v in col) for col in zip(*study_pairs.values())] == (
    result["verified_preparation_level_endpoint_counts"]) == [3, 3, 1]
assert [sum(col in r for r in primary if r is not direct) for col in ("I", "G", "Q")] == (
    result["s1_verified_pcc7002_counts"]) == [0, 0, 0]
assert len({tuple(co2[:2]), tuple(rubp[:2])}) == (
    result["table_ii_assay_preparation_count_behind_historical_pairs"])
zhang = text(ET.parse(S / "PMC10992382.xml").getroot())
assert "molar amount of active sites determined by the 14C-labeled CABP binding" in zhang
assert result["study_records_with_explicit_cabp_turnover_normalization"] == 1
print("Verified source joins, published study-level pairs, row counts, and archived S1 targets.")
