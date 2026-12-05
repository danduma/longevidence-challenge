"""Reconstruct the published pair counts and the source-qualified endpoint counts."""
import csv
import json
import math
import statistics
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCES = ROOT / "sources"


def read_rows(name, delimiter=","):
    with (SOURCES / name).open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def published_row(pmcid, label):
    paper = ET.parse(SOURCES / f"{pmcid}.xml")
    table = next(t for t in paper.iter("table-wrap") if t.findtext("label", "").split() == ["Table", "1"])
    for row in table.findall(".//tbody/tr"):
        values = ["".join(cell.itertext()).strip() for cell in row]
        if values[0] == label:
            return [float(value.split("±")[0]) for value in values[1:]]
    raise ValueError(label)


def compute():
    s1 = read_rows("flamholz_dataset_S1.csv")
    endpoints = ("vC", "KC", "KRuBP")
    s1_candidates = [r for r in s1 if r["species"] == "Synechococcus 7002"
                     and any(r[k] for k in endpoints)]
    eligible = [r for r in s1_candidates if r["primary"] == "1" and r["mutant"] == "0"]
    historical = read_rows("historical.tsv", "\t")
    aliases = {
        r["identifier"]: [float(r[k]) if r[k] else None for k in endpoints]
        for r in s1_candidates
    }
    aliases.update({r["id"]: [float(r[k]) if r[k] else None for k in endpoints]
                    for r in historical})
    slopes = read_rows("figure-s9-fits.csv")
    cai14 = published_row("PMC4085280", "WT")
    zhang21 = published_row("PMC10992382", "7002 Rubisco")
    studies = {
        "cai2014_table1": [cai14[1], cai14[2], cai14[4]],
        "zhang2021_table1": [zhang21[0], zhang21[1], None],
        "cai2025_figure_s9": [
            statistics.mean(float(r[k]) for r in slopes) for k in ("kcat_s-1", "KC_uM")
        ] + [None],
    }
    table = read_rows("table-ii.tsv", "\t")
    homologous = {r["varied"]: r for r in table if r["preparation"] == "homologous"}
    mass_rate = float(homologous["CO2"]["V_umol_min_mg_LSU"])
    original_kc = float(homologous["CO2"]["K_uM"])
    original_krubp = float(homologous["RuBP"]["K_uM"])
    direct, savir = aliases["7002_rate_andrews1985"], aliases["7002_savir"]
    assert direct[1:] == [original_kc, original_krubp]
    assert savir[:2] == [mass_rate, aliases["tcherkez2006"][1]]
    assert all(aliases[r["id"]][:2] == savir[:2] for r in historical)
    rows = list(aliases.values()) + list(studies.values())
    model = ET.parse(SOURCES / "PMC13228496.xml")
    model_table = next(t for t in model.iter("table-wrap")
                       if "Rubisco (form IB) kinetic constants" in "".join(t.itertext()))
    model_values = [float("".join(row[1].itertext()).split()[0])
                    for row in model_table.findall(".//tbody/tr")]
    model_pair = [model_values[0], model_values[2]]
    assert model_pair == savir[:2]
    released = {}
    for endpoint in endpoints:
        target = next(r for r in read_rows(f"pred_{endpoint}.csv")
                      if r["species"] == "Synechococcus 7002")
        released[endpoint] = float(target["y_true"])
    remaining = [r for r in eligible if r["identifier"] != "7002_rate_andrews1985"]
    return {
        "endpoint_order": endpoints,
        "s1_species_label_candidates": len(s1_candidates),
        "s1_primary_wt_candidates": len(eligible),
        "s1_verified_pcc7002_counts": [sum(bool(r[k]) for r in remaining) for k in endpoints],
        "released_log10_targets": released,
        "model_input_pair_2026": model_pair,
        "raw_paired_records_including_model_input": len(rows) + 1,
        "s1_rate_and_affinity_aliases_and_other_citations": aliases,
        "table_ii_assay_preparation_count_behind_historical_pairs": 1,
        "raw_paired_records": len(rows),
        "distinct_numeric_pairs": len({tuple(row[:2]) for row in rows}),
        "raw_endpoint_counts": [sum(row[i] is not None for row in rows) for i in range(3)],
        "verified_preparation_level_endpoint_counts": [
            sum(row[i] is not None for row in studies.values()) for i in range(3)
        ],
        "verified_study_records": studies,
        "study_records_with_explicit_cabp_turnover_normalization": 1,
        "table_ii_apparent_turnover_at_52kDa_all_sites_active_s-1": mass_rate * 52 / 60,
        "apparent_pKa_shift_if_concentration_scaling_only": math.log10(savir[1] / original_kc),
    }


if __name__ == "__main__":
    (ROOT / "results.json").write_text(json.dumps(compute(), indent=2) + "\n")
