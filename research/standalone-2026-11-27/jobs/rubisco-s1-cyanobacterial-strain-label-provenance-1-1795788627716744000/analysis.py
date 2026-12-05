"""Recompute donor pooling from the released workbook with the standard library."""
import csv
import json
import re
from pathlib import Path
from statistics import median
from xml.etree import ElementTree as ET
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "sources"
AFFECTED = "7002_S_andrews1985"
ORIGINAL = "Synechococcus 6301"
OTHER = "Synechococcus 7002"
DONOR = "Synechococcus sp. ACMM 323 / RRIMP N1 / ANACC CS-94"


def load_workbook():
    with ZipFile(SOURCE / "bi9b00237_si_002.xlsx") as archive:
        strings = ET.fromstring(archive.read("xl/sharedStrings.xml"))
        lookup = ["".join(node.itertext()) for node in strings]
        sheet = ET.fromstring(archive.read("xl/worksheets/sheet1.xml"))
    table = {}
    for row in sheet.findall(".//{*}sheetData/{*}row"):
        values = {}
        for cell in row:
            value = cell.findtext("{*}v")
            if value is not None:
                col = re.match(r"[A-Z]+", cell.attrib["r"]).group()
                values[col] = lookup[int(value)] if cell.get("t") == "s" else value
        table[int(row.attrib["r"])] = values
    headers = table.pop(1)
    return [dict({headers[k]: v for k, v in cells.items() if k in headers},
                 excel_row=row) for row, cells in table.items()]


def compute():
    rows = load_workbook()
    match, = (r for r in rows if r.get("identifier") == AFFECTED)
    with (SOURCE / "flamholz_rubisco_wt_meta.csv").open() as file:
        accessions = {r["species"]: r["uniprot_accession"] for r in csv.DictReader(file)}

    def summarize(new_species):
        groups = {name: [] for name in (ORIGINAL, OTHER, DONOR)}
        for row in rows:
            if row.get("primary") != "1" or row.get("mutant") != "0" or not row.get("S"):
                continue
            species = new_species if row["identifier"] == AFFECTED else row["species"]
            if species in groups:
                groups[species].append(float(row["S"]))
        return {name: {"n": len(values), "median": median(values) if values else None}
                for name, values in groups.items()}

    return {
        "row": {key: match[key] for key in (
            "excel_row", "species", "identifier", "pmid_or_doi", "note", "S", "S_SD", "pH", "temp_C"
        )},
        "patch": {"identifier": AFFECTED, "species_before": ORIGINAL, "species_after": DONOR},
        "released_accessions": {name: accessions[name] for name in (ORIGINAL, OTHER)},
        "scenarios": {
            "released_species_key": summarize(ORIGINAL),
            "identifier_prefix_counterfactual": summarize(OTHER),
            "source_resolved": summarize(DONOR),
        },
    }


if __name__ == "__main__":
    print(json.dumps(compute(), indent=2))
