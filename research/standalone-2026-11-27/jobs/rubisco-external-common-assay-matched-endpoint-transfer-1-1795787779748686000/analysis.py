"""Score a documented external wild-type Rubisco panel using S1 labels only."""
import csv
import gzip
import json
import math
import re
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from decimal import Decimal
from itertools import combinations
from pathlib import Path
from statistics import median

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "sources"
CYANO = {
    "C. aponinum": ("Cyanobacterium aponinum PCC 10605", "CP003947.1", "AFZ52783.1", "K9Z349"),
    "G. violaceus": ("Gloeobacter violaceus PCC 7421", "BA000045.2", "BAC90097.1", "Q7NIM7"),
    "O. acuminata": ("Oscillatoria acuminata PCC 6304", "CP003607.1", "AFY80686.1", "K9TEX6"),
}
POSIDONIA = {
    "P. angustifolia": ("Posidonia angustifolia", "OP515529.1", "UZG89755.1", ""),
    "P. australis": ("Posidonia australis", "OP515531.1", "UZG89757.1", ""),
    "P. coriacea": ("Posidonia coriacea", "OP515532.1", "UZG89758.1", ""),
    "P. sinuosa": ("Posidonia sinuosa", "OP515530.1", "UZG89756.1", ""),
    "P. oceanica": ("Posidonia oceanica", "OP515528.1", "UZG89754.1", ""),
}
PANEL = CYANO | POSIDONIA
ENDS = ("S", "KC")
SETTINGS = {"ridge": (0.001, 0.01, 0.1, 1, 10, 100), "neighbor": (1, 3, 5, 10, 20)}


def read_csv(name):
    with (SOURCE / name).open(newline="") as file:
        return list(csv.DictReader(file))


def panel_data():
    paper = ET.parse(SOURCE / "cyano.xml")
    table = paper.find('.//table-wrap[@id="kiag259-T1"]')
    outcomes, errors, sequences = {}, {}, {}
    for row in table.findall(".//tbody/tr"):
        name, *cells = ["".join(cell.itertext()).strip() for cell in row]
        if name not in PANEL:
            continue
        outcomes[name], errors[name] = {}, {}
        for endpoint, cell in zip(ENDS, cells):
            value, error = cell.split("±")
            outcomes[name][endpoint] = Decimal(value.strip())
            errors[name][endpoint] = Decimal(error.split()[0])
    pattern = r"^(P\. \w+) (\d+\.\d+) ± (\d+\.\d+) \w+ (\d+\.\d+) ± (\d+\.\d+)"
    for name, specificity, s_error, kc, kc_error in re.findall(
            pattern, (SOURCE / "posidonia-table1.txt").read_text(), re.MULTILINE):
        outcomes[name] = dict(zip(ENDS, map(Decimal, (specificity, kc))))
        errors[name] = dict(zip(ENDS, map(Decimal, (s_error, kc_error))))
    for name, (strain, genome, protein, _) in PANEL.items():
        stem = SOURCE / f"{genome}.embl"
        if name in CYANO:
            with gzip.open(stem.with_suffix(stem.suffix + ".gz"), "rt") as file:
                record = file.read().split("\nSQ ", 1)[0]
        else:
            record = stem.read_text().split("\nSQ ", 1)[0]
        assert strain in record.split("\nDE ", 1)[1].splitlines()[0]
        feature, = [block for block in record.split("\nFT   CDS ")
                    if f'/protein_id="{protein}"' in block]
        translation = re.search(r'/translation="([^"]+)"', feature)[1]
        sequences[name] = "".join(line.removeprefix("FT").strip() for line in translation.splitlines())
    assert set(outcomes) == set(PANEL)
    assert set(sequences) == set(PANEL)
    return outcomes, errors, sequences


def assemble(sequences):
    eligible = {end: {row["species"] for row in read_csv(f"pred_{end}.csv")} for end in ENDS}
    keys = sorted(set.union(*eligible.values()))
    metadata = {row["species"]: row for row in read_csv("flamholz_rubisco_wt_meta.csv")}
    fasta = {}
    for record in (SOURCE / "flamholz_rubisco_wt.fasta").read_text().split(">")[1:]:
        header, *lines = record.splitlines()
        seq = "".join(lines)
        assert fasta.setdefault(header.split()[0], seq) == seq
    seqs = {key: fasta[metadata[key.strip()]["label"]] for key in keys} | sequences
    taxa = {key: tuple(key.casefold().split()[:2]) for key in keys}
    accessions = {key: metadata[key.strip()]["uniprot_accession"] for key in keys}
    for key, (strain, _, _, accession) in PANEL.items():
        taxa[key] = tuple(strain.casefold().split()[:2])
        accessions[key] = accession
    groups = {key: key for key in seqs}
    for first, second in combinations(seqs, 2):
        if (taxa[first] == taxa[second] or seqs[first] == seqs[second]
                or (accessions[first] and accessions[first] == accessions[second])):
            old, new = groups[second], groups[first]
            groups = {key: new if group == old else group for key, group in groups.items()}
    blocked = {groups[key] for key in PANEL}
    purged = [key for key in keys if groups[key] in blocked]
    observations = defaultdict(list)
    seen_taxa = defaultdict(set)
    for row in read_csv("original-S1.csv"):
        key = row["species"]
        for test_key in PANEL:
            if tuple(key.casefold().split()[:2]) == taxa[test_key]:
                seen_taxa[test_key].add(key)
        if (row["primary"], row["mutant"]) != ("1", "0"):
            continue
        if row["pmid_or_doi"].strip().lower() in ("", "none") or key in purged:
            continue
        for end in ENDS:
            if key in eligible[end] and row[end]:
                value = Decimal(row[end])
                if value.is_finite() and value > 0:
                    observations[end, key].append(value)
    targets = {end: {key: math.log10(median(observations[end, key])) for key in keys
                     if observations[end, key]} for end in ENDS}
    return seqs, keys, groups, purged, dict(seen_taxa), targets


def kernel(seqs):
    bags = [Counter(seq[i:i+3] for i in range(len(seq)-2)) for seq in seqs.values()]
    vocabulary = sorted(set.union(*(set(bag) for bag in bags)))
    matrix = np.array([[bag[token] for token in vocabulary] for bag in bags], dtype=float)
    dots = matrix @ matrix.T
    sizes = dots.diagonal()
    return dots / np.sqrt(sizes[:, None] * sizes[None, :])


def inner_splits(target, groups):
    members = defaultdict(list)
    for key in target:
        members[groups[key]].append(key)
    bins = [[] for _ in range(4)]
    for block in sorted(members.values(), key=lambda block: (-len(block), block[0])):
        min(bins, key=len).extend(block)
    for held in bins:
        yield sorted(set(target) - set(held)), sorted(held)


def predictions(gram, index, target, train, test, method):
    fit = [index[key] for key in train]
    cross = gram[np.ix_([index[key] for key in test], fit)]
    y = np.array([target[key] for key in train])
    if method == "neighbor":
        order = np.argsort(-cross, axis=1, kind="stable")
        return {k: y[order[:, :k]].mean(axis=1) for k in SETTINGS[method]}
    values, vectors = np.linalg.eigh(gram[np.ix_(fit, fit)])
    center = y.mean()
    return {a: center + (cross @ vectors) @ ((vectors.T @ (y - center)) / (values + a))
            for a in SETTINGS[method]}


def pair_points(pred, truth, left, right):
    return (1 + np.sign((pred[left] - pred[right]) * (truth[left] - truth[right]))) / 2


def tune(gram, index, target, groups, method):
    scores = defaultdict(list)
    for train, valid in inner_splits(target, groups):
        assert not {groups[k] for k in train} & {groups[k] for k in valid}
        actual = np.array([target[k] for k in valid])
        left, right = np.triu_indices(len(valid), 1)
        mask = actual[left] != actual[right]
        if mask.any():
            for value, pred in predictions(gram, index, target, train, valid, method).items():
                scores[value].append(pair_points(pred.round(10), actual, left[mask], right[mask]).mean())
    return max(SETTINGS[method], key=lambda value: np.mean(scores[value]))


def calculate():
    outcomes, errors, sequences = panel_data()
    seqs, _, groups, purged, s1_matches, targets = assemble(sequences)
    gram = kernel(seqs)
    index = {key: i for i, key in enumerate(seqs)}
    test = list(PANEL)
    result = {
        "purged_archive_keys": purged, "s1_binomial_matches": s1_matches,
        "training_n": {end: len(target) for end, target in targets.items()}, "panels": {},
    }
    fitted = {}
    for end, target in targets.items():
        fitted[end] = {}
        for method in SETTINGS:
            chosen = tune(gram, index, target, groups, method)
            pred = predictions(gram, index, target, list(target), test, method)[chosen]
            fitted[end][method] = (chosen, dict(zip(test, pred.tolist())))
    for panel_name, panel in (("cyanobacteria", CYANO), ("posidonia", POSIDONIA)):
        pairs = [(a, b) for a, b in combinations(panel, 2)
                 if all(outcomes[a][e] != outcomes[b][e] for e in ENDS)]
        same_sequence = [seqs[a] == seqs[b] for a, b in pairs]
        panel_result = {
            "enzymes": {key: {"strain": PANEL[key][0], "protein": PANEL[key][2],
                              "length": len(sequences[key]),
                              "mean": {e: float(v) for e, v in outcomes[key].items()},
                              "se": {e: float(v) for e, v in errors[key].items()}} for key in panel},
            "pairs": pairs, "identical_rbcL_pairs": [p for p, same in zip(pairs, same_sequence) if same],
            "endpoints": {},
        }
        result["panels"][panel_name] = panel_result
        for end in ENDS:
            truth = {k: float(outcomes[k][end]) for k in panel}
            item = {"constant": 0.5}
            panel_result["endpoints"][end] = item
            for method, (chosen, raw) in fitted[end].items():
                log_scores = {k: raw[k] for k in panel}
                rounded = {key: round(value, 10) for key, value in log_scores.items()}
                points = [float(pair_points(rounded, truth, a, b)) for a, b in pairs]
                distinguishable = [p for p, same in zip(points, same_sequence) if not same]
                item[method] = {
                    "setting": chosen, "log_scores": log_scores, "pair_points": points,
                    "concordance": sum(points) / len(points),
                    "distinct_rbcL_concordance": sum(distinguishable) / len(distinguishable),
                    "omit_strain": {key: float(np.mean([p for pair, p in zip(pairs, points)
                                                        if key not in pair])) for key in panel},
                }
    result["pair_weighted"] = {}
    for endpoint in ENDS:
        result["pair_weighted"][endpoint] = {"constant": 0.5}
        for method in SETTINGS:
            points = [point for panel in result["panels"].values()
                      for point in panel["endpoints"][endpoint][method]["pair_points"]]
            result["pair_weighted"][endpoint][method] = sum(points) / len(points)
    return result


if __name__ == "__main__":
    (ROOT / "results.json").write_text(json.dumps(calculate(), indent=2, allow_nan=False) + "\n")
