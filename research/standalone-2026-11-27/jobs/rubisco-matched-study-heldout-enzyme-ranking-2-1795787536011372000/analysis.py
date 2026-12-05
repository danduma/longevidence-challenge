"""Study-held-out ordering of the two archived Table 3 endpoints."""
import csv
import json
import math
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path
from statistics import median

import numpy as np

ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "sources"
ENDS = ("S", "KC")
DIMS = (0, 8, 16, 32, 64)
ALPHAS = (0.1, 1, 10, 100)
TRIMER = (0.001, 0.01, *ALPHAS)
NEIGHBORS = (1, 3, 5, 10, 20)
METHODS = ("embedding", "trimer", "neighbor")


def read(name):
    with (SOURCE / name).open(newline="") as f:
        return list(csv.DictReader(f))


def publication(r):
    repairs = {"Whitney 2001": "11439139", "Kane 1994": "10.1071/pp9940449"}
    ref = r["pmid_or_doi"].strip().lower().removeprefix("https://doi.org/")
    return repairs.get(r["short_ref"], ref) if ref not in ("", "none") else None


def data():
    archives = {e: read(f"pred_{e}.csv") for e in ENDS}
    keys = sorted({r["species"] for a in archives.values() for r in a})
    index = {key: i for i, key in enumerate(keys)}
    metadata = {r["species"]: r for r in read("flamholz_rubisco_wt_meta.csv")}
    fasta = {}
    for record in (SOURCE / "flamholz_rubisco_wt.fasta").read_text().split(">")[1:]:
        header, *lines = record.splitlines()
        label, sequence = header.split()[0], "".join(lines)
        assert fasta.setdefault(label, sequence) == sequence
    meta = [metadata[key.strip()] for key in keys]
    seqs = [fasta[r["label"]] for r in meta]
    components = list(range(len(keys)))
    for i, key in enumerate(keys):
        for j in range(i):
            if (key.casefold().split()[:2] == keys[j].casefold().split()[:2]
                    or seqs[i] == seqs[j]
                    or meta[i]["uniprot_accession"] == meta[j]["uniprot_accession"]):
                old, new = components[i], components[j]
                components = [new if c == old else c for c in components]
    with np.load(SOURCE / "t12.npz") as f:
        x = np.stack([f[r["label"]] for r in meta]).astype(float)
    bags = [Counter(s[i:i+3] for i in range(len(s)-2)) for s in seqs]
    vocab = sorted(set().union(*bags))
    counts = np.array([[b[w] for w in vocab] for b in bags], dtype=float)
    counts /= np.linalg.norm(counts, axis=1, keepdims=True)
    kernel = counts @ counts.T

    eligible, duplicates = {}, set()
    for e, records in archives.items():
        frequency = Counter(index[r["species"]] for r in records)
        eligible[e] = set(frequency)
        duplicates.update(i for i, n in frequency.items() if n > 1)
    sources, local = defaultdict(set), defaultdict(lambda: defaultdict(list))
    rows = []
    pooled = defaultdict(list)
    for r in read("original-S1.csv"):
        if (r["primary"], r["mutant"]) != ("1", "0"):
            continue
        p = publication(r)
        if p:
            sources[p].add(r["short_ref"])
        i = index.get(r["species"])
        for e in ENDS:
            if i not in eligible[e] or not r[e]:
                continue
            v = Decimal(r[e])
            pooled[e, i].append(v)
            if p and v.is_finite() and v > 0:
                rows.append((e, i, p, r["short_ref"], v))
                local[p][e, i].append(v)
    for e, records in archives.items():
        for r in records:
            target = math.log10(median(pooled[e, index[r["species"]]]))
            assert abs(target - float(r["y_true"])) < 1e-12

    panels = {}
    for p, cells in sorted(local.items()):
        test = sorted(i for i in (eligible["S"] & eligible["KC"]) - duplicates
                      if all((e, i) in cells for e in ENDS))
        observed = np.array([[float(median(cells[e, i])) for i in test] for e in ENDS])
        left, right = np.triu_indices(len(test), 1)
        keep = np.all(observed[:, left] != observed[:, right], axis=0)
        if keep.any():
            panels[p] = (test, observed, left[keep], right[keep])
    return keys, components, x, kernel, sources, rows, panels


def labels(rows, e, p, refs, blocked, groups):
    values = defaultdict(list)
    for endpoint, i, paper, ref, v in rows:
        if endpoint == e and paper != p and ref not in refs and groups[i] not in blocked:
            values[i].append(v)
    return {i: math.log10(median(v)) for i, v in sorted(values.items())}


def inner_splits(train, groups):
    members = defaultdict(list)
    for i in train:
        members[groups[i]].append(i)
    bins = [[] for _ in range(4)]
    for block in sorted(members.values(), key=lambda v: (-len(v), v[0])):
        min(bins, key=len).extend(block)
    for validation in bins:
        yield sorted(set(train) - set(validation)), sorted(validation)


def models(x, kernel, y, train, test, method, solver="eigen"):
    """Fit every setting for a split, sharing the spectral decomposition."""
    y = np.array([y[i] for i in train])
    offset = y.mean()
    if method == "neighbor":
        similarity = kernel[np.ix_(test, train)]
        order = np.argsort(-similarity, axis=1, kind="stable")
        for k in NEIGHBORS:
            yield (k,), y[order[:, :k]].mean(axis=1)
        return

    if method == "trimer":
        gram = kernel[np.ix_(train, train)]
        cross = kernel[np.ix_(test, train)]
        if solver == "direct":
            for a in TRIMER:
                yield (a,), offset + cross @ np.linalg.solve(
                    gram + a * np.eye(len(train)), y - offset)
            return
        eigen, vec = np.linalg.eigh(gram)
        for a in TRIMER:
            yield (a,), offset + (cross @ vec) @ ((vec.T @ (y - offset)) / (eigen + a))
        return

    xtrain = x[train]
    center, scale = xtrain.mean(axis=0), xtrain.std(axis=0)
    scale[scale == 0] = 1
    z, w = (xtrain - center) / scale, (x[test] - center) / scale
    if solver == "direct":
        _, _, vt = np.linalg.svd(z, full_matrices=False)
        for d in DIMS:
            if d:
                axes = vt[:min(d, len(train)-1)].T
                a_train, a_test = z @ axes, w @ axes
            else:
                a_train, a_test = z, w
            gram = a_train @ a_train.T
            for a in ALPHAS:
                yield (d, a), offset + a_test @ (a_train.T @ np.linalg.solve(
                    gram + a * np.eye(len(train)), y - offset))
        return
    eigen, vec = np.linalg.eigh(z @ z.T)
    eigen, vec = eigen[::-1], vec[:, ::-1]
    projection = (w @ z.T) @ vec
    response = vec.T @ (y - offset)
    for d in DIMS:
        k = min(d, len(train) - 1) if d else len(train)
        for a in ALPHAS:
            yield (d, a), offset + projection[:, :k] @ (response[:k] / (eigen[:k] + a))


def counts(pred, observed, left, right):
    signs = np.sign(pred[left] - pred[right]) * np.sign(observed[left] - observed[right])
    return [int(np.count_nonzero(signs == s)) for s in (1, 0, -1)]


def tune(x, kernel, y, groups, method, solver):
    scores = defaultdict(list)
    for fit, val in inner_splits(y, groups):
        assert not {groups[i] for i in fit} & {groups[i] for i in val}
        truth = np.array([y[i] for i in val])
        left, right = np.triu_indices(len(val), 1)
        keep = truth[left] != truth[right]
        if not keep.any():
            continue
        for params, pred in models(x, kernel, y, fit, val, method, solver):
            win, tie, loss = counts(pred.round(10), truth, left[keep], right[keep])
            scores[params].append((win + tie / 2) / (win + tie + loss))
    return max(scores, key=lambda p: np.mean(scores[p]))


def score(c):
    return (c[0] + c[1] / 2) / sum(c)


def calculate(inputs=None, solver="eigen"):
    keys, groups, x, kernel, refs, rows, panels = inputs or data()
    papers = {}
    for p, (test, observed, left, right) in panels.items():
        blocked = {groups[i] for i in test}
        record = dict(test=[keys[i] for i in test], pairs=len(left),
                      short_refs=sorted(refs[p]), endpoints={})
        for j, e in enumerate(ENDS):
            y = labels(rows, e, p, refs[p], blocked, groups)
            item = {"train": {keys[i]: target for i, target in y.items()}}
            for method in METHODS:
                settings = tune(x, kernel, y, groups, method, solver)
                pred = dict(models(x, kernel, y, list(y), test, method, solver))[settings]
                item[method] = {"settings": list(settings), "scores": pred.tolist(),
                                "counts": counts(pred.round(10), observed[j], left, right)}
            record["endpoints"][e] = item
        papers[p] = record
    summaries = {}
    subsets = {
        "2": list(papers.values()),
        "3": [r for r in papers.values() if len(r["test"]) >= 3],
        "without_orr": [r for p, r in papers.items() if p != "27342312"],
    }
    for name, subset in subsets.items():
        summary = {}
        for e in ENDS:
            summary[e] = {}
            for method in METHODS:
                c = [r["endpoints"][e][method]["counts"] for r in subset]
                summary[e][method] = dict(publication=float(np.mean([score(v) for v in c])),
                                          pair=score(np.sum(c, axis=0)),
                                          above_half=sum(score(v) > .5 for v in c))
        summaries[name] = summary
    omissions = {}
    for omitted in papers:
        retained = [r["endpoints"]["KC"] for p, r in papers.items() if p != omitted]
        omissions[omitted] = {
            method: score(np.sum([r[method]["counts"] for r in retained], axis=0))
            for method in METHODS
        }
    return {"papers": papers, "summary": summaries, "kc_scoring_omissions": omissions}


if __name__ == "__main__":
    (ROOT / "results.json").write_text(json.dumps(calculate(), indent=2, allow_nan=False) + "\n")
