"""Check the archived results using direct solves and explicit pair enumeration."""
from collections import defaultdict
from itertools import combinations, product
from functools import lru_cache
from pathlib import Path
import re
import hashlib
import json
import math
from statistics import mean, median

from Bio import Phylo
import numpy as np

import inherited as a
import matched as prior
import analysis
from placement import AA, lg, placement, read_alignment
from prepare import inputs


def cut_distances(tree, ids, size):
    distances = np.zeros((size, size))
    for child in tree.find_clades():
        if child is tree.root:
            continue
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




def verify_alignment(sequences):
    ref = read_alignment("tree/reference.aln")
    all_tips = read_alignment("tree/combined.aln")
    common = {f"tip{i}": seq for i, seq in sequences.items()}
    assert common.keys() == all_tips.keys()
    assert {n for n, seq in common.items() if len(seq) >= 440} == ref.keys()
    assert all(s.replace("-", "") == common[n] for n, s in ref.items())
    assert all(all_tips[n] == s for n, s in ref.items())
    for name in all_tips.keys() - ref.keys():
        original = iter(common[name])
        assert all(aa in original for aa in all_tips[name].replace("-", ""))
    return ref, all_tips


def verify_placement(ref, combined, placed, diagnostics):
    backbone = Phylo.read("tree/lg.treefile", "newick")
    frequencies, q = lg()
    eigen, vectors = np.linalg.eig(q)
    inverse = np.linalg.inv(vectors)
    identity = np.eye(20)
    assert np.allclose(frequencies @ q, 0)
    assert np.allclose(q.sum(axis=1), 0)
    assert np.isclose(-frequencies @ q.diagonal(), 1)

    @lru_cache(None)
    def transition(length):
        return ((vectors * np.exp(length * eigen)) @ inverse).real

    def site_likelihood(node, records, sites):
        if node.is_terminal():
            sequence = records.get(node.name, "")
            return np.array([identity[AA.index(sequence[i])]
                             if sequence and sequence[i] in AA else np.ones(20)
                             for i in sites])
        array = np.ones((len(sites), 20))
        for child in node.clades:
            array *= site_likelihood(child, records, sites) @ transition(child.branch_length).T
        return array

    all_sites = list(range(len(next(iter(ref.values())))))
    likelihood = site_likelihood(backbone.root, ref, all_sites) @ frequencies
    iq_report = Path("tree/lg.iqtree").read_text()
    logged = float(re.search(r"Log-likelihood of the tree:\s+(-?[\d.]+)", iq_report)[1])
    close(np.log(likelihood).sum(), logged, 3e-4)
    for name, record in diagnostics.items():
        sites = [i for i, aa in enumerate(combined[name]) if aa in AA]
        records = {**ref, name: combined[name]}
        with_query = site_likelihood(placed.root, records, sites) @ frequencies
        conditional = np.log(with_query / likelihood[sites]).sum()
        close(conditional, record["conditional_log_likelihood"], 1e-7)
        assert len(sites) == record["observed_sites"]


def check_models(data, lock, tree, result):
    keys, groups, x, trimer, refs, rows, original_panels = data
    ids = {i: int(lock["row_to_tip"][key][3:]) for i, key in enumerate(keys)
           if key in lock["row_to_tip"]}
    d = cut_distances(tree, ids, len(keys))
    counts = defaultdict(dict)
    for paper, panel in lock["panels"].items():
        original, observations, _, _ = original_panels[paper]
        test = [i for i in original if i in ids]
        observed = observations[:, [i in ids for i in original]]
        pairs = [(i, j) for i, j in combinations(range(len(test)), 2)
                 if all(endpoint[i] != endpoint[j] for endpoint in observed)]
        assert panel["test"] == [keys[i] for i in test]
        assert panel["observed"] == observed.tolist()
        assert panel["pairs"] == [list(pair) for pair in pairs]
        expected = result["papers"][paper]
        assert expected["pairs"] == len(pairs)
        excluded = {groups[i] for i in original}
        for j, endpoint in enumerate(prior.ENDS):
            by_enzyme = defaultdict(list)
            for e, i, pub, ref, v in rows:
                if e == endpoint and i in ids and pub != paper and ref not in refs[paper] and groups[i] not in excluded:
                    by_enzyme[i].append(v)
            y = {i: math.log10(median(by_enzyme[i])) for i in sorted(by_enzyme)}
            assert panel["train"][endpoint] == {keys[i]: v for i, v in y.items()}
            m = expected["endpoints"][endpoint]
            metrics = {}
            for method in a.METHODS:
                setting = select(x, trimer, d, y, groups, method)
                predictions = dict(fit_candidates(x, trimer, d, y, list(y), test, method))[setting]
                assert list(setting) == m[method]["settings"], (paper, endpoint, method)
                close(predictions, m[method]["predictions"])
                c = pair_counts(predictions, observed[j], pairs)
                assert c == m[method]["counts"], (paper, endpoint, method)
                assert score(c) == m[method]["concordance"]
                metrics[method] = c
            counts[paper][endpoint] = metrics
            close(score(metrics["tree_esm"]) - score(metrics["tree"]), m["esm_gain"])
    assert counts.keys() == result["papers"].keys()
    for name, section in result["summary"].items():
        included = [p for p in counts if name == "all" or p != a.ORR]
        assert len(included) == section["publications"]
        assert sum(sum(counts[p]["S"]["tree"]) for p in included) == section["pairs"]
        for e in prior.ENDS:
            metrics = {}
            for method in a.METHODS:
                cs = [counts[p][e][method] for p in included]
                metrics[method] = (mean(map(score, cs)), score(list(map(sum, zip(*cs)))))
                m = section[e][method]
                close(metrics[method], [m["publication"], m["pair"]])
            for method in ("tree_esm", "tree_trimer"):
                m = section[e][method]
                close(np.subtract(metrics[method], metrics["tree"]),
                      [m["gain"][k] for k in ("publication", "pair")])
                directions = [np.sign(score(counts[p][e][method]) - score(counts[p][e]["tree"]))
                              for p in included]
                assert [directions.count(k) for k in (1, 0, -1)] == m["publication_directions"]
    for omitted in counts:
        for e in prior.ENDS:
            gains = [score(c[e]["tree_esm"]) - score(c[e]["tree"]) for p, c in counts.items()
                     if p != omitted]
            close(mean(gains), result["omit_one"][omitted][e])


def main():
    for line in Path("inputs.sha256").read_text().splitlines():
        digest, name = line.split(maxsplit=1)
        assert hashlib.sha256(Path(name).read_bytes()).hexdigest() == digest, name
    data, sequences, lock = inputs()
    assert lock == json.loads(Path("cohort.json").read_text())
    ref, combined = verify_alignment(sequences)
    ml, diagnostics = placement()
    saved = json.loads(Path("placements.json").read_text())
    assert diagnostics.keys() == saved.keys()
    for tip, record in diagnostics.items():
        assert record.keys() == saved[tip].keys()
        for name, value in record.items():
            if name == "edge_descendants":
                assert value == saved[tip][name]
            else:
                close(value, saved[tip][name])
    verify_placement(ref, combined, ml, diagnostics)
    all_ids = {i: i for i in sequences}
    backbone = Phylo.read("tree/lg.treefile", "newick")
    ref_ids = {i: i for i in sequences if f"tip{i}" in ref}
    close(cut_distances(backbone, ref_ids, len(sequences)),
          cut_distances(ml, ref_ids, len(sequences)))
    close(cut_distances(ml, all_ids, len(sequences)),
          cut_distances(Phylo.read("tree/placed.nwk", "newick"), all_ids, len(sequences)))
    keys = data[0]
    plants = {i: sequences[int(lock["row_to_tip"][name][3:])] for i, name in enumerate(keys)
              if name in lock["row_to_tip"]}
    nj, _, _ = a.infer_tree(plants)
    result = json.loads(Path("results.json").read_text())
    nj_splits, ml_splits = analysis.splits(nj), analysis.splits(ml)
    assert result["splits"] == {"NJ": len(nj_splits), "ML": len(ml_splits),
                                "shared": len(nj_splits & ml_splits)}
    for name, tree in (("NJ", nj), ("ML", ml)):
        check_models(data, lock, tree, result[name])
    inherited = json.loads(Path("inherited-results.json").read_text())
    assert result["NJ"]["summary"] == inherited["summary"]
    print("Verified the locked rows, fragment likelihoods, both tree kernels and all paired scores.")

if __name__ == "__main__":
    main()
