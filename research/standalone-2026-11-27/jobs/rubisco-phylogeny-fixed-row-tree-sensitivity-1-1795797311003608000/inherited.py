"""Nested publication/identity holdouts with label-free RbcL tree kernels."""
from collections import defaultdict
import json
import numpy as np
from Bio import Phylo
from Bio.Align import PairwiseAligner, substitution_matrices
from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

import matched as prior

ROOT, SOURCE = prior.ROOT, prior.SOURCE
ORR = "27342312"
LENGTHS = (0.1, 0.3, 1., 3.)
MIXES = (0., 0.1, 0.3, 1., 3.)
METHODS = ("tree", "tree_esm", "tree_trimer", "trimer", "neighbor")


def sequence_inputs(keys):
    meta = {r["species"]: r for r in prior.read("flamholz_rubisco_wt_meta.csv")}
    taxa = json.loads((SOURCE / "taxonomy.json").read_text())
    taxa.append(json.loads((SOURCE / "taxonomy-158162.json").read_text()))
    taxa = {r["taxonId"]: r for r in taxa}
    fasta = {}
    for block in (SOURCE / "flamholz_rubisco_wt.fasta").read_text().split(">")[1:]:
        header, *lines = block.splitlines()
        fasta[header.split()[0]] = "".join(lines)
    plants = {}
    for i, key in enumerate(keys):
        row = meta[key.strip()]
        taxon = taxa[int(row["taxon_id"])]
        if "inactiveReason" in taxon:
            taxon = taxa[taxon["inactiveReason"]["mergedTo"]]
        if any(a["taxonId"] == 3398 for a in taxon["lineage"]):
            plants[i] = fasta[row["label"]]
    return plants


def infer_tree(plants):
    unique = list(dict.fromkeys(plants.values()))
    ids = {sequence: j for j, sequence in enumerate(unique)}
    aligner = PairwiseAligner(mode="global", open_gap_score=-11, extend_gap_score=-1)
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    lower = []
    for i, sequence in enumerate(unique):
        distances = []
        for other in unique[:i]:
            alignment = next(iter(aligner.align(sequence, other)))
            counts = alignment.counts()
            distances.append(counts.mismatches / (counts.identities + counts.mismatches))
        lower.append(distances + [0.])
    tree = DistanceTreeConstructor().nj(DistanceMatrix(
        [f"tip{i}" for i in range(len(unique))], lower))
    negatives = [n for n in tree.find_clades() if n.branch_length < 0]
    for node in negatives:
        node.branch_length = 0.
    return tree, {i: ids[seq] for i, seq in plants.items()}, len(negatives)


def tree_distances(tree, tip_ids, n):
    d = np.zeros((n, n))
    tips = {int(node.name[3:]): node for node in tree.get_terminals()}
    cached = {}
    for i, a in tip_ids.items():
        for j, b in tip_ids.items():
            if i > j and a != b:
                pair = tuple(sorted((a, b)))
                if pair not in cached:
                    cached[pair] = tree.distance(tips[a], tips[b])
                d[i, j] = d[j, i] = cached[pair]
    return d


def panels_for_plants(panels, plants):
    for paper, (test, observed, left, right) in panels.items():
        retained = np.array([i in plants for i in test])
        eligible = retained[left] & retained[right]
        if eligible.any():
            remap = np.cumsum(retained) - 1
            yield paper, ([i for i in test if i in plants], observed[:, retained],
                          remap[left[eligible]], remap[right[eligible]])


def predictors(x, trimer, d, y, train, test, method):
    if method in ("trimer", "neighbor"):
        yield from prior.models(x, trimer, y, train, test, method)
        return
    tt, vt = np.ix_(train, train), np.ix_(test, train)
    distance = d[tt]
    unit = np.median(distance[distance > 0])
    response = np.array([y[i] for i in train])
    offset = response.mean()
    centered = response - offset
    if method == "tree_esm":
        center, scale = x[train].mean(axis=0), x[train].std(axis=0)
        scale[scale == 0] = 1.
        a, b = (x[train] - center) / scale, (x[test] - center) / scale
        norm = np.mean(np.sum(a * a, axis=1))
        extra, cross_extra = a @ a.T / norm, b @ a.T / norm
    else:
        extra, cross_extra = trimer[tt], trimer[vt]
    weights = (0.,) if method == "tree" else MIXES
    for length in LENGTHS:
        base = np.exp(-distance / (unit * length))
        cross = np.exp(-d[vt] / (unit * length))
        for weight in weights:
            gram = (base + weight * extra) / (1 + weight)
            hold = (cross + weight * cross_extra) / (1 + weight)
            eigen, vectors = np.linalg.eigh(gram)
            transformed = hold @ vectors
            projected = vectors.T @ centered
            for alpha in prior.TRIMER:
                yield (length, weight, alpha), offset + transformed @ (
                    projected / (eigen + alpha))


def fit(x, trimer, d, y, groups, test, method):
    scores = defaultdict(list)
    for train, val in prior.inner_splits(y, groups):
        truth = np.array([y[i] for i in val])
        left, right = np.triu_indices(len(val), 1)
        keep = truth[left] != truth[right]
        if keep.any():
            for setting, pred in predictors(x, trimer, d, y, train, val, method):
                count = prior.counts(pred.round(10), truth, left[keep], right[keep])
                scores[setting].append(prior.score(count))
    choice = max(scores, key=lambda setting: (round(float(np.mean(scores[setting])), 14),
                                               -setting[1] if method.startswith("tree") else 0))
    pred = dict(predictors(x, trimer, d, y, list(y), test, method))[choice]
    return choice, pred


def summary(papers):
    result = {}
    for name in ("all", "without_orr"):
        retained = [r for p, r in papers.items() if name == "all" or p != ORR]
        section = {"publications": len(retained), "pairs": sum(r["pairs"] for r in retained)}
        for endpoint in prior.ENDS:
            scores = {}
            for method in METHODS:
                raw = [r["endpoints"][endpoint][method]["counts"] for r in retained]
                scores[method] = {"publication": float(np.mean([prior.score(c) for c in raw])),
                                  "pair": float(prior.score(np.sum(raw, axis=0)))}
            for method in ("tree_esm", "tree_trimer"):
                gain = [r["endpoints"][endpoint][method]["concordance"] -
                        r["endpoints"][endpoint]["tree"]["concordance"] for r in retained]
                scores[method]["gain"] = {k: scores[method][k] - scores["tree"][k]
                                          for k in ("publication", "pair")}
                scores[method]["publication_directions"] = [
                    sum(int(np.sign(v) == s) for v in gain) for s in (1, 0, -1)]
            section[endpoint] = scores
        result[name] = section
    return result


def calculate(minimum_length=0):
    keys, groups, x, trimer, refs, rows, panels = prior.data()
    plants = {i: seq for i, seq in sequence_inputs(keys).items()
              if len(seq) >= minimum_length}
    tree, tips, negative = infer_tree(plants)
    d = tree_distances(tree, tips, len(keys))
    papers = {}
    for p, (test, observed, left, right) in panels_for_plants(panels, plants):
        blocked = {groups[i] for i in panels[p][0]}
        record = {"test": [keys[i] for i in test], "pairs": len(left),
                  "short_refs": sorted(refs[p]), "endpoints": {}}
        for j, endpoint in enumerate(prior.ENDS):
            y = prior.labels(rows, endpoint, p, refs[p], blocked, groups)
            y = {i: val for i, val in y.items() if i in plants}
            assert not blocked.intersection(groups[i] for i in y)
            models = {"train": {keys[i]: val for i, val in y.items()}}
            for method in METHODS:
                setting, pred = fit(x, trimer, d, y, groups, test, method)
                count = prior.counts(pred.round(10), observed[j], left, right)
                models[method] = {"settings": setting, "predictions": pred.tolist(),
                                  "counts": count, "concordance": prior.score(count)}
            models["esm_gain"] = models["tree_esm"]["concordance"] - models["tree"]["concordance"]
            record["endpoints"][endpoint] = models
        papers[p] = record
    omission = {
        omitted: {
            e: float(np.mean([r["endpoints"][e]["esm_gain"] for p, r in papers.items()
                              if p != omitted]))
            for e in prior.ENDS
        }
        for omitted in papers
    }
    result = {"tree": {"angiosperm_rows": len(plants), "unique_tips": len(set(tips.values())),
                       "negative_branches_clipped": negative,
                       "row_to_tip": {keys[i]: f"tip{tip}" for i, tip in tips.items()}},
              "papers": papers, "summary": summary(papers),
              "esm_gain_by_publication_omission": omission}
    return tree, result


if __name__ == "__main__":
    for cutoff, suffix in ((0, ""), (440, "-440")):
        tree, result = calculate(cutoff)
        Phylo.write(tree, ROOT / f"rbcl{suffix}.nwk", "newick", format_branch_length="%1.17g")
        (ROOT / f"results{suffix}.json").write_text(
            json.dumps(result, indent=2, allow_nan=False) + "\n")
