"""Check the archived results using direct solves and explicit pair enumeration."""
from collections import defaultdict
from itertools import combinations, product
import hashlib
import json
import math
from statistics import mean, median

from Bio import Phylo
import numpy as np

import analysis as a
import matched as prior


def cut_distances(tree, ids, size):
    distances = np.zeros((size, size))
    for child in tree.find_clades():
        names = {tip.name for tip in child.get_terminals()}
        left = [i for i, tip in ids.items() if f"tip{tip}" in names]
        right = sorted(ids.keys() - set(left))
        distances[np.ix_(left, right)] += child.branch_length
        distances[np.ix_(right, left)] += child.branch_length
    return distances


def pair_counts(scores, truth, pairs):
    counts = [0, 0, 0]
    scores = scores.round(10)
    for i, j in pairs:
        contrast = (scores[i] - scores[j]) * (truth[i] - truth[j])
        counts[0 if contrast > 0 else 2 if contrast < 0 else 1] += 1
    return counts


def score(c):
    return (c[0] + 0.5 * c[1]) / sum(c)


def fit_candidates(x, trimer, d, y, train, test, method):
    response = np.array([y[i] for i in train])
    offset = mean(response)
    idx, cross = np.ix_(train, train), np.ix_(test, train)
    if method == "neighbor":
        for k in prior.NEIGHBORS:
            predictions = [mean(response[sorted(range(len(train)),
                          key=lambda j: -trimer[i, train[j]])[:k]]) for i in test]
            yield (k,), np.array(predictions)
        return

    if method == "trimer":
        matrices = [((), trimer[idx], trimer[cross])]
    else:
        unit = median(v for v in d[idx].flat if v > 0)
        if method == "tree_esm":
            center = np.average(x[train], axis=0)
            spread = np.sqrt(np.average((x[train] - center) ** 2, axis=0))
            spread[spread == 0] = 1
            z = (x - center) / spread
            normalized = z / np.sqrt(np.trace(z[train] @ z[train].T) / len(train))
            extra = normalized[train] @ normalized[train].T
            extra_cross = normalized[test] @ normalized[train].T
        else:
            extra, extra_cross = trimer[idx], trimer[cross]
        weights = (0.,) if method == "tree" else a.MIXES
        matrices = []
        for length, weight in product(a.LENGTHS, weights):
            base, hold = (np.exp(-d[indices] / (unit * length)) for indices in (idx, cross))
            matrices.append(((length, weight), (base + weight * extra) / (1 + weight),
                             (hold + weight * extra_cross) / (1 + weight)))
    for setting, gram, hold in matrices:
        for alpha in prior.TRIMER:
            coefs = np.linalg.solve(gram + alpha * np.eye(len(train)), response - offset)
            yield (*setting, alpha), hold @ coefs + offset


def select(x, trimer, d, y, groups, method):
    votes = defaultdict(list)
    for train, val in prior.inner_splits(y, groups):
        assert {groups[i] for i in train}.isdisjoint(groups[i] for i in val)
        truth = [y[i] for i in val]
        pairs = [(i, j) for i, j in combinations(range(len(val)), 2) if truth[i] != truth[j]]
        if pairs:
            for setting, values in fit_candidates(x, trimer, d, y, train, val, method):
                votes[setting].append(score(pair_counts(values, truth, pairs)))
    return min(votes, key=lambda setting: (-round(mean(votes[setting]), 14),
                                           setting[1] if method.startswith("tree") else 0))


def close(actual, expected, tolerance=1e-10):
    np.testing.assert_allclose(actual, expected, rtol=0, atol=tolerance)


def verify_inputs():
    for line in (a.ROOT / "sources.sha256").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        assert hashlib.sha256((a.ROOT / name).read_bytes()).hexdigest() == digest, name


def verify(minimum_length, suffix):
    result = json.loads((a.ROOT / f"results{suffix}.json").read_text())
    keys, groups, x, trimer, refs, rows, panels = prior.data()
    plants = {i: seq for i, seq in a.sequence_inputs(keys).items()
              if len(seq) >= minimum_length}
    tree, ids, clipped = a.infer_tree(plants)
    assert result["tree"] == {"angiosperm_rows": len(plants), "unique_tips": len(set(ids.values())),
                              "negative_branches_clipped": clipped,
                              "row_to_tip": {keys[i]: f"tip{tip}" for i, tip in ids.items()}}
    d = cut_distances(tree, ids, len(keys))
    stored_tree = Phylo.read(a.ROOT / f"rbcl{suffix}.nwk", "newick")
    close(d, cut_distances(stored_tree, ids, len(keys)), 1e-13)
    counts = {}
    for p, (original, values, _, _) in panels.items():
        test = [i for i in original if i in plants]
        observed = values[:, [i in plants for i in original]]
        pairs = [(i, j) for i, j in combinations(range(len(test)), 2)
                 if all(endpoint[i] != endpoint[j] for endpoint in observed)]
        if not pairs:
            continue
        saved = result["papers"][p]
        assert saved["pairs"] == len(pairs) and saved["test"] == [keys[i] for i in test]
        assert saved["short_refs"] == sorted(refs[p])
        excluded = {groups[i] for i in original}
        counts[p] = {}
        for j, endpoint in enumerate(prior.ENDS):
            by_enzyme = defaultdict(list)
            for e, i, pub, ref, v in rows:
                if (e == endpoint and i in plants and pub != p and ref not in refs[p]
                        and groups[i] not in excluded):
                    by_enzyme[i].append(v)
            y = {i: math.log10(median(by_enzyme[i])) for i in sorted(by_enzyme)}
            assert saved["endpoints"][endpoint]["train"] == {keys[i]: v for i, v in y.items()}
            counts[p][endpoint] = {}
            for method in a.METHODS:
                setting = select(x, trimer, d, y, groups, method)
                values = dict(fit_candidates(x, trimer, d, y, list(y), test, method))[setting]
                models = saved["endpoints"][endpoint]
                archived = models[method]
                assert list(setting) == archived["settings"], (p, endpoint, method)
                close(values, archived["predictions"])
                c = pair_counts(values, observed[j], pairs)
                assert c == archived["counts"], (p, endpoint, method)
                assert score(c) == archived["concordance"]
                counts[p][endpoint][method] = c
            assert models["esm_gain"] == score(counts[p][endpoint]["tree_esm"]) - score(
                counts[p][endpoint]["tree"])
    assert counts.keys() == result["papers"].keys()
    for name, section in result["summary"].items():
        included = [p for p in counts if name == "all" or p != a.ORR]
        assert len(included) == section["publications"]
        assert sum(sum(counts[p]["S"]["tree"]) for p in included) == section["pairs"]
        for endpoint in prior.ENDS:
            metrics = {}
            for method in a.METHODS:
                components = [counts[p][endpoint][method] for p in included]
                metrics[method] = (mean(map(score, components)), score(list(map(sum, zip(*components)))))
                archive = section[endpoint][method]
                close(metrics[method], [archive["publication"], archive["pair"]])
            for method in ("tree_esm", "tree_trimer"):
                archive = section[endpoint][method]
                close(np.subtract(metrics[method], metrics["tree"]),
                      [archive["gain"][k] for k in ("publication", "pair")])
                direction = [np.sign(score(counts[p][endpoint][method]) -
                                     score(counts[p][endpoint]["tree"])) for p in included]
                assert [direction.count(k) for k in (1, 0, -1)] == archive["publication_directions"]
    omissions = result["esm_gain_by_publication_omission"]
    assert omissions.keys() == counts.keys()
    for omitted, scores in omissions.items():
        for endpoint in prior.ENDS:
            gains = [score(c[endpoint]["tree_esm"]) - score(c[endpoint]["tree"])
                     for p, c in counts.items() if p != omitted]
            close(mean(gains), scores[endpoint])
    print(f"Verified {len(counts)} publication holdouts, both endpoints, five models and both summaries.")


if __name__ == "__main__":
    verify_inputs()
    verify(0, "")
    verify(440, "-440")
