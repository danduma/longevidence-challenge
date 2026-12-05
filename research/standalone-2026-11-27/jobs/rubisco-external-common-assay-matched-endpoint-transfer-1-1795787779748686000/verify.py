"""Independently rebuild the panel, training folds and predictions."""
import csv
import gzip
import hashlib
import json
import math
import re
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from decimal import Decimal
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from statistics import median, mean

import numpy as np

ROOT = Path(__file__).resolve().parent
S = ROOT / "sources"
GENOMES = {
    ("C.", "aponinum"): ("CP003947.1", "Cyanobacterium aponinum PCC 10605", "AFZ52783.1", "K9Z349"),
    ("G.", "violaceus"): ("BA000045.2", "Gloeobacter violaceus PCC 7421", "BAC90097.1", "Q7NIM7"),
    ("O.", "acuminata"): ("CP003607.1", "Oscillatoria acuminata PCC 6304", "AFY80686.1", "K9TEX6"),
}
PLANTS = {
    "P. angustifolia": ("OP515529.1", "Posidonia angustifolia", "UZG89755.1", ""),
    "P. australis": ("OP515531.1", "Posidonia australis", "UZG89757.1", ""),
    "P. coriacea": ("OP515532.1", "Posidonia coriacea", "UZG89758.1", ""),
    "P. sinuosa": ("OP515530.1", "Posidonia sinuosa", "UZG89756.1", ""),
    "P. oceanica": ("OP515528.1", "Posidonia oceanica", "UZG89754.1", ""),
}
GRIDS = {"ridge": [0.001, 0.01, 0.1, 1, 10, 100], "neighbor": [1, 3, 5, 10, 20]}


def rows(name):
    with (S / name).open(newline="") as file:
        yield from csv.DictReader(file)


def external(expected):
    paper = ET.parse(S / "cyano.xml")
    records = {}
    for row in paper.findall(".//table-wrap")[0].findall(".//tbody/tr"):
        first, s, kc, *_ = ["".join(c.itertext()).strip() for c in row]
        if tuple(first.split()) in GENOMES:
            records[first] = s, kc
    for line in (S / "posidonia-table1.txt").read_text().splitlines()[1:]:
        genus, species, sv, _, se, _, kv, _, ke, *_ = line.split()
        records[f"{genus} {species}"] = f"{sv} ± {se}", f"{kv} ± {ke}"
    strains = {}
    for first, (s, kc) in records.items():
        if first in PLANTS:
            genome, strain, protein, accession = PLANTS[first]
            document = (S / f"{genome}.embl").read_text()
        else:
            genome, strain, protein, accession = GENOMES[tuple(first.split())]
            with gzip.open(S / f"{genome}.embl.gz", "rt") as file:
                document = file.read()
        assert re.search(r"^DE   " + re.escape(strain), document, flags=re.M)
        for feature in re.split(r"^FT   \S", document, flags=re.M):
            if f'protein_id="{protein}"' in feature:
                compact = "".join(line[21:] for line in feature.splitlines()[1:])
                seq, = re.findall(r'/translation="([A-Z]+)"', compact)
                break
        else:
            raise AssertionError(protein)
        observed = {}
        se = {}
        for key, cell in (("S", s), ("KC", kc)):
            a = cell.split()[0]
            observed[key], se[key] = Decimal(a), Decimal(cell.split("±")[1].split()[0])
        assert expected[first] == {"strain": strain, "protein": protein, "length": len(seq),
                                   "mean": {k: float(v) for k, v in observed.items()},
                                   "se": {k: float(v) for k, v in se.items()}}
        strains[first] = (strain, accession, seq, observed)
    assert set(strains) == set(expected) and len(strains) == 8
    return strains


def components(identities):
    links = defaultdict(set)
    for key, (taxon, accession, sequence) in identities.items():
        for field, value in enumerate((tuple(taxon.casefold().split()[:2]), accession, sequence)):
            if value:
                links[field, value].add(key)
    graph = defaultdict(set)
    for members in links.values():
        for key in members:
            graph[key].update(members)
    grouped = {}
    for key in identities:
        if key in grouped:
            continue
        pending, seen = [key], {key}
        while pending:
            for neighbor in graph[pending.pop()] - seen:
                seen.add(neighbor)
                pending.append(neighbor)
        grouped.update(dict.fromkeys(seen, min(seen)))
    return grouped


def bags(seq):
    return Counter(map("".join, zip(seq, seq[1:], seq[2:])))


def cosines(sequences):
    counts = list(map(bags, sequences))
    norms = [sum(v*v for v in c.values()) for c in counts]
    matrix = np.eye(len(counts))
    for i, j in combinations(range(len(counts)), 2):
        dot = sum(v * counts[j][k] for k, v in counts[i].items())
        matrix[i, j] = matrix[j, i] = dot / math.sqrt(norms[i] * norms[j])
    return matrix


def concordance(y, p, pairs):
    credit = []
    for i, j in pairs:
        assert y[i] != y[j]
        left, right = round(float(p[i]), 10), round(float(p[j]), 10)
        credit.append(Fraction(1, 2) if left == right else Fraction((left < right) == (y[i] < y[j])))
    return credit


def predict(method, setting, similarity, target, train, test):
    values = [target[i] for i in train]
    if method == "neighbor":
        return [mean(target[i] for i in sorted(train, key=lambda i: (-similarity[t, i], i))[:setting])
                for t in test]
    center = mean(values)
    coefs = np.linalg.solve(similarity[np.ix_(train, train)] + setting * np.eye(len(train)),
                            np.array(values) - center)
    return center + similarity[np.ix_(test, train)] @ coefs


def main():
    for line in (ROOT / "sources.sha256").read_text().splitlines():
        digest, path = line.split(maxsplit=1)
        assert hashlib.sha256((ROOT / path).read_bytes()).hexdigest() == digest, path
    expected = json.loads((ROOT / "results.json").read_text())
    strains = external({k: v for p in expected["panels"].values() for k, v in p["enzymes"].items()})
    archived = {e: {r["species"] for r in rows(f"pred_{e}.csv")} for e in ("S", "KC")}
    keys = sorted(archived["S"] | archived["KC"])
    fasta = dict((block.split()[0], "".join(block.splitlines()[1:])) for block in
                 (S / "flamholz_rubisco_wt.fasta").read_text().split(">")[1:])
    meta = {r["species"]: r for r in rows("flamholz_rubisco_wt_meta.csv")}
    identities = {}
    for key in keys:
        row = meta[key.strip()]
        identities[key] = key, row["uniprot_accession"], fasta[row["label"]]
    identities.update({k: v[:3] for k, v in strains.items()})
    grouped = components(identities)
    test = list(range(len(keys), len(identities)))
    blocked = {grouped[key] for key in strains}
    purged = [k for k in keys if grouped[k] in blocked]
    assert purged == expected["purged_archive_keys"]
    similarity = cosines([x[2] for x in identities.values()])
    names = list(strains)
    observed = {key: value[-1] for key, value in strains.items()}
    source = list(rows("original-S1.csv"))
    source_matches = {name: sorted({r["species"] for r in source if r["species"].casefold().split()[:2]
                                    == strain.casefold().split()[:2]})
                      for name, (strain, *_) in strains.items()}
    assert {k: v for k, v in source_matches.items() if v} == expected["s1_binomial_matches"]
    index = {key: i for i, key in enumerate(keys)}
    predictions = {}
    for endpoint, eligible in archived.items():
        values = defaultdict(list)
        for r in source:
            k = r["species"]
            if (k in eligible and grouped[k] not in blocked and r["primary"] == "1"
                    and r["mutant"] == "0" and r["pmid_or_doi"].strip().lower() not in {"", "none"}
                    and r[endpoint]):
                v = Decimal(r[endpoint])
                if v.is_finite() and v > 0:
                    values[index[k]].append(v)
        target = {i: math.log10(median(v)) for i, v in values.items()}
        members = defaultdict(list)
        for i in sorted(target):
            members[grouped[keys[i]]].append(i)
        folds = [set() for _ in range(4)]
        for block in sorted(members.values(), key=lambda line: (-len(line), line[0])):
            min(folds, key=len).update(block)
        assert len(target) == expected["training_n"][endpoint]
        predictions[endpoint] = {}
        for method, settings in GRIDS.items():
            tuned = {}
            for setting in settings:
                per_fold = []
                for fold in folds:
                    valid = sorted(fold)
                    actual = [target[i] for i in valid]
                    untied = [(i, j) for i, j in combinations(range(len(valid)), 2)
                              if actual[i] != actual[j]]
                    if untied:
                        p = predict(method, setting, similarity, target, sorted(set(target)-fold), valid)
                        per_fold.append(mean(concordance(actual, p, untied)))
                tuned[setting] = mean(per_fold)
            chosen = max(settings, key=tuned.get)
            final = predict(method, chosen, similarity, target, sorted(target), test)
            predictions[endpoint][method] = chosen, dict(zip(names, final))
    scores = {}
    assert set(expected["panels"]) == {"cyanobacteria", "posidonia"}
    for panel_name, panel in expected["panels"].items():
        keys = list(PLANTS) if panel_name == "posidonia" else [" ".join(k) for k in GENOMES]
        assert keys == list(panel["enzymes"])
        pairs = [(i, j) for i, j in combinations(range(len(keys)), 2)
                 if all(observed[keys[i]][e] != observed[keys[j]][e] for e in archived)]
        assert [[keys[i], keys[j]] for i, j in pairs] == panel["pairs"]
        same = [strains[keys[i]][2] == strains[keys[j]][2] for i, j in pairs]
        assert [[keys[i], keys[j]] for (i, j), flag in zip(pairs, same) if flag] == panel["identical_rbcL_pairs"]
        scores[panel_name] = {}
        for endpoint, methods in predictions.items():
            truth = [observed[key][endpoint] for key in keys]
            record = panel["endpoints"][endpoint]
            assert mean(concordance(truth, [0]*len(keys), pairs)) == record["constant"]
            scores[panel_name][endpoint] = {}
            for method, (chosen, predictions_by_key) in methods.items():
                item = record[method]
                assert chosen == item["setting"], (endpoint, method, chosen)
                final = [predictions_by_key[key] for key in keys]
                np.testing.assert_allclose(final, [item["log_scores"][key] for key in keys], rtol=0, atol=1e-10)
                evidence = concordance(truth, final, pairs)
                assert evidence == item["pair_points"]
                assert math.isclose(mean(evidence), item["concordance"], abs_tol=1e-14, rel_tol=0)
                distinct = [v for v, flag in zip(evidence, same) if not flag]
                assert math.isclose(mean(distinct), item["distinct_rbcL_concordance"], abs_tol=1e-14, rel_tol=0)
                for i, key in enumerate(keys):
                    omitted = [v for pair, v in zip(pairs, evidence) if i not in pair]
                    assert math.isclose(mean(omitted), item["omit_strain"][key], abs_tol=1e-14, rel_tol=0)
                scores[panel_name][endpoint][method] = mean(evidence)
    cyano, plant = (scores[k]["KC"] for k in ("cyanobacteria", "posidonia"))
    assert cyano["neighbor"] < cyano["ridge"] < Fraction(1, 2)
    assert plant["ridge"] < plant["neighbor"] == Fraction(1, 2)
    for endpoint in archived:
        expected_pooled = expected["pair_weighted"][endpoint]
        assert expected_pooled["constant"] == 0.5
        for method in GRIDS:
            score = (3 * scores["cyanobacteria"][endpoint][method]
                     + 10 * scores["posidonia"][endpoint][method]) / 13
            assert math.isclose(score, expected_pooled[method], abs_tol=1e-14, rel_tol=0)
    print("Verified eight assayed entries, S1 identity exclusions, grouped tuning and all 13 matched pairs.")


if __name__ == "__main__":
    main()
