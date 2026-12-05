"""Independently reconstruct the source joins and pair scores and refit by SVD."""
from collections import Counter, defaultdict
from decimal import Decimal
from hashlib import sha256
from itertools import combinations
from math import log10
from statistics import mean, median

import json
import numpy as np

from analysis import ROOT, SOURCE, ENDS, METHODS, calculate, data, read, score


def reference_panels(saved, keys, groups):
    meta = {r["species"]: r for r in read("flamholz_rubisco_wt_meta.csv")}
    seq = {s.splitlines()[0].split()[0]: "".join(s.splitlines()[1:])
           for s in (SOURCE / "flamholz_rubisco_wt.fasta").read_text().split(">")[1:]}
    identity = {}
    for key in keys:
        m = meta[key.strip()]
        identity[key] = {("taxon", tuple(key.lower().split()[:2])),
                         ("accession", m["uniprot_accession"]), ("sequence", seq[m["label"]])}
    frequencies = {e: Counter(r["species"] for r in read(f"pred_{e}.csv")) for e in ENDS}
    rows = []
    cells = defaultdict(list)
    aliases = defaultdict(set)
    for r in read("original-S1.csv"):
        if r["primary"] != "1" or r["mutant"] != "0":
            continue
        ref = r["pmid_or_doi"].lower().split("/") if r["pmid_or_doi"].lower().startswith(
            "https://doi.org/") else None
        paper = "/".join(ref[3:]) if ref else r["pmid_or_doi"].strip().lower()
        if paper in {"", "none"}:
            continue
        if r["short_ref"] == "Whitney 2001":
            paper = "11439139"
        if r["short_ref"] == "Kane 1994":
            paper = "10.1071/pp9940449"
        aliases[paper].add(r["short_ref"])
        for e in ENDS:
            if r["species"] in frequencies[e] and r[e] and Decimal(r[e]) > 0:
                v = Decimal(r[e])
                rows.append((paper, r["short_ref"], r["species"], e, v))
                cells[paper, r["species"], e].append(v)
    paired = {}
    for paper in aliases:
        test = sorted(k for k in keys if all(
            frequencies[e][k] == 1 and (paper, k, e) in cells for e in ENDS))
        values = {e: [median(cells[paper, k, e]) for k in test] for e in ENDS}
        pairs = [(i, j) for i, j in combinations(range(len(test)), 2)
                 if all(values[e][i] != values[e][j] for e in ENDS)]
        if not pairs:
            continue
        record = saved["papers"][paper]
        assert record["test"] == test
        assert record["pairs"] == len(pairs)
        assert record["short_refs"] == sorted(aliases[paper])
        blocked = set(test)
        tokens = set().union(*(identity[key] for key in blocked))
        while True:
            connected = {k for k in keys if identity[k] & tokens}
            if connected == blocked:
                break
            blocked = connected
            tokens = set().union(*(identity[key] for key in blocked))
        assert blocked == {k for k, g in zip(keys, groups)
                           if g in {groups[keys.index(s)] for s in test}}
        for e in ENDS:
            training = defaultdict(list)
            for p, alias, key, endpoint, v in rows:
                if endpoint == e and p != paper and alias not in aliases[paper] and key not in blocked:
                    training[key].append(v)
            expected = {k: log10(median(v)) for k, v in training.items()}
            assert expected == record["endpoints"][e]["train"]
        paired[paper] = (pairs, values)
    assert paired.keys() == saved["papers"].keys()
    return paired


def neighbor_reference(kernel, groups, train, test):
    """Select k from independently assembled validation sets and scalar comparisons."""
    blocks = defaultdict(list)
    for i in sorted(train):
        blocks[groups[i]].append(i)
    folds = [[] for _ in range(4)]
    for block in sorted(blocks.values(), key=lambda b: (-len(b), min(b))):
        smallest = min(range(4), key=lambda fold: (len(folds[fold]), fold))
        folds[smallest] += block

    def predict(fit, targets, k):
        return [
            mean(train[i] for i in sorted(fit, key=lambda i: (-kernel[j, i], i))[:k])
            for j in targets
        ]

    def agreement(x, y):
        return 0.5 if x == 0 else float((x > 0) == (y > 0))

    options = {}
    for k in (1, 3, 5, 10, 20):
        scores = []
        for val in folds:
            fit = set(train).difference(val)
            assert {groups[i] for i in fit}.isdisjoint(groups[j] for j in val)
            estimates = dict(zip(val, map(lambda v: round(v, 10), predict(fit, val, k))))
            pairs = [
                agreement(estimates[i] - estimates[j], train[i] - train[j])
                for i, j in combinations(val, 2) if train[i] != train[j]
            ]
            if pairs:
                scores.append(mean(pairs))
        options[k] = mean(scores)
    best = max(options, key=options.get)
    return {"settings": [best], "scores": predict(train, test, best)}


def check():
    for line in (ROOT / "sources.sha256").read_text().splitlines():
        digest, name = line.split("  ")
        assert sha256((SOURCE / name).read_bytes()).hexdigest() == digest
    saved = json.loads((ROOT / "results.json").read_text())
    inputs = data()
    pairs = reference_panels(saved, *inputs[:2])
    fitted = calculate(inputs, solver="direct")
    keys, groups, _, kernel, *_ = inputs
    key_index = {key: i for i, key in enumerate(keys)}
    independent = {}
    for p, (ij, truth) in pairs.items():
        independent[p] = {}
        for e in ENDS:
            item = saved["papers"][p]["endpoints"][e]
            independent[p][e] = {}
            train = {key_index[key]: value for key, value in item["train"].items()}
            test = [key_index[key] for key in saved["papers"][p]["test"]]
            for method in METHODS:
                model = (neighbor_reference(kernel, groups, train, test) if method == "neighbor"
                         else fitted["papers"][p]["endpoints"][e][method])
                assert model["settings"] == item[method]["settings"], (p, e, method)
                np.testing.assert_allclose(model["scores"], item[method]["scores"], rtol=0, atol=1e-9)
                pred = [round(v, 10) for v in model["scores"]]
                comparison = Counter()
                for i, j in ij:
                    d = pred[i] - pred[j]
                    comparison[0 if not d else (1 if (d > 0) == (truth[e][i] > truth[e][j]) else -1)] += 1
                c = [comparison[k] for k in (1, 0, -1)]
                assert c == item[method]["counts"]
                independent[p][e][method] = c
    assert set(saved["summary"]) == {"2", "3", "without_orr"}
    assert (len(pairs), sum(len(ij) for ij, _ in pairs.values())) == (16, 2364)
    for subset, summary in saved["summary"].items():
        assert set(summary) == set(ENDS)
        for e, methods in summary.items():
            assert set(methods) == set(METHODS)
            for method, observed in methods.items():
                counts = [r[e][method] for p, r in independent.items()
                          if (p != "27342312" if subset == "without_orr" else
                              len(saved["papers"][p]["test"]) >= int(subset))]
                macro = mean(score(c) for c in counts)
                micro = score([sum(col) for col in zip(*counts)])
                assert abs(observed["publication"] - macro) < 1e-12
                assert abs(observed["pair"] - micro) < 1e-12
                assert observed["above_half"] == sum(score(c) > .5 for c in counts)
    overall = fitted["summary"]["2"]
    assert overall["S"]["embedding"]["publication"] > overall["KC"]["embedding"]["publication"]
    assert all(overall["KC"][m]["pair"] > overall["S"][m]["pair"] for m in METHODS)
    assert overall["KC"]["trimer"]["pair"] > overall["KC"]["embedding"]["pair"]
    kc = saved["summary"]["2"]["KC"]
    without = saved["summary"]["without_orr"]["KC"]
    assert kc["neighbor"]["pair"] > kc["trimer"]["pair"] > kc["embedding"]["pair"]
    assert without["trimer"]["pair"] > without["embedding"]["pair"] > without["neighbor"]["pair"]
    flips = []
    omissions = saved["kc_scoring_omissions"]
    assert omissions.keys() == independent.keys()
    for omitted, estimates in omissions.items():
        assert estimates.keys() == set(METHODS)
        expected = {}
        for method in METHODS:
            counts = [r["KC"][method] for p, r in independent.items() if p != omitted]
            expected[method] = score([sum(column) for column in zip(*counts)])
            assert abs(expected[method] - estimates[method]) < 1e-12
        if max(expected, key=expected.get) != "neighbor":
            flips.append(omitted)
    assert flips == ["27342312"]
    print(f"Verified {len(pairs)} held-out publications and {sum(len(ij) for ij, _ in pairs.values())} jointly untied pairs.")


if __name__ == "__main__":
    check()
