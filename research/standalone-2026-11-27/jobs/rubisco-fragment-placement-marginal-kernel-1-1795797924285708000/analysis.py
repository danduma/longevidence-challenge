"""KC benchmark with fixed grafts and two estimators of the mean tree kernel."""
from functools import cache
import json
from pathlib import Path

from Bio import Phylo
import numpy as np

import inherited as old
import matched as prior
from placement import FRACTIONS, PENDANTS, placement
from prepare import inputs

KUBIEN = "18227079"
METHODS = old.METHODS + ("patristic_neighbor",)
DRAWS = 4096
SEED = 1701


class Geometry:
    def __init__(self, tree, profiles, names):
        nodes = list(tree.find_clades())
        index = {node: i for i, node in enumerate(nodes)}
        self.tips = {node.name: index[node] for node in tree.get_terminals()}
        edges = [(index[parent], index[child], child.branch_length)
                 for parent in nodes for child in parent.clades]
        lengths = np.array([x[2] for x in edges])
        self.nodes = np.array([[tree.distance(a, b) for b in nodes] for a in nodes])
        self.weights = {}
        self.geometry = {}
        self.samples = {}
        self.winners = {}
        rng = np.random.Generator(np.random.PCG64(SEED))
        for name in names:
            if name in self.tips:
                continue
            profile = profiles[name]
            likelihood = np.asarray(profile["edge_log_likelihoods"])
            weight = np.exp(likelihood - likelihood.max())
            weight /= weight.sum()
            grid = np.asarray(profile["edge_argmax_grid"])
            positions = FRACTIONS[grid // len(PENDANTS)] * lengths
            self.weights[name] = weight
            self.geometry[name] = (np.asarray(edges, dtype=int)[:, :2],
                                   np.stack((positions, lengths - positions), axis=1),
                                   PENDANTS[grid % len(PENDANTS)])
            self.samples[name] = np.searchsorted(np.cumsum(weight), rng.random(DRAWS))
            self.winners[name] = profile["edge"]

    def distances(self, a, b):
        if a not in self.weights:
            a, b = b, a
        if a not in self.weights:
            return self.nodes[self.tips[a], self.tips[b]]
        u, off, pendant = self.geometry[a]
        if b not in self.weights:
            return (self.nodes[u, self.tips[b]] + off).min(axis=1) + pendant
        v, other_off, other_pendant = self.geometry[b]
        distance = np.minimum.reduce([
            self.nodes[u[:, i, None], v[None, :, j]]
            + off[:, i, None] + other_off[None, :, j]
            for i in range(2) for j in range(2)])
        np.fill_diagonal(distance, abs(off[:, 0] - other_off[:, 0]))
        return distance + pendant[:, None] + other_pendant[None, :]


def provider(geometry, names, row, single):
    pairs = []
    for i, a in enumerate(names):
        for j, b in enumerate(names[:i]):
            if a not in geometry.weights and b not in geometry.weights:
                continue
            if a not in geometry.weights:
                a1, b1 = b, a
            else:
                a1, b1 = a, b
            distances = geometry.distances(a1, b1)
            weights = geometry.weights[a1]
            sample = geometry.samples[a1]
            winner = geometry.winners[a1]
            if b1 in geometry.weights:
                weights = np.outer(weights, geometry.weights[b1])
                sample = (sample, geometry.samples[b1])
                winner = (winner, geometry.winners[b1])
            pairs.append((i, j, distances, weights, distances[sample]))
            np.testing.assert_allclose(distances[winner], single[i, j], atol=1e-12)

    @cache
    def kernel(mode, scale):
        result = np.exp(-single / scale)
        if mode != "single":
            for i, j, d, weights, sample in pairs:
                value = (np.sum(np.exp(-d / scale) * weights) if mode == "exact"
                         else np.exp(-sample / scale).mean())
                result[i, j] = result[j, i] = value
        return result[row[:, None], row]

    return kernel


def evaluate(mode, data, lock, single, kernel, solve):
    keys, groups, x, trimer, *_ = data
    index = {key: i for i, key in enumerate(keys)}

    def predictors(train, test, y, method):
        if method in ("trimer", "neighbor"):
            yield from prior.models(x, trimer, y, train, test, method,
                                    solver="solve" if solve else "eigen")
            return
        tt, vt = np.ix_(train, train), np.ix_(test, train)
        response = np.array([y[i] for i in train])
        if method == "patristic_neighbor":
            ordered = np.argsort(single[vt], kind="stable", axis=1)
            for k in (1, 3, 5, 10):
                yield (k,), response[ordered[:, :k]].mean(axis=1)
            return
        distance = single[tt]
        unit = np.median(distance[distance > 0])
        offset = response.mean()
        centered = response - offset
        extra, cross_extra = trimer[tt], trimer[vt]
        if method == "tree_esm":
            center, scale = x[train].mean(axis=0), x[train].std(axis=0)
            scale[scale == 0] = 1.
            a, b = (x[train] - center) / scale, (x[test] - center) / scale
            norm = np.mean(np.sum(a * a, axis=1))
            extra, cross_extra = a @ a.T / norm, b @ a.T / norm
        for length in old.LENGTHS:
            full = kernel(mode, float(unit * length))
            base, cross = full[tt], full[vt]
            for weight in ((0.,) if method == "tree" else old.MIXES):
                gram = (base + weight * extra) / (1 + weight)
                hold = (cross + weight * cross_extra) / (1 + weight)
                if not solve:
                    eigen, vectors = np.linalg.eigh(gram)
                    projected, transformed = vectors.T @ centered, hold @ vectors
                for alpha in prior.TRIMER:
                    pred = (hold @ np.linalg.solve(gram + alpha * np.eye(len(train)), centered)
                            if solve else transformed @ (projected / (eigen + alpha)))
                    yield (length, weight, alpha), offset + pred

    papers = {}
    for paper, panel in lock["panels"].items():
        test = [index[key] for key in panel["test"]]
        y = {index[key]: v for key, v in panel["train"]["KC"].items()}
        observed = np.asarray(panel["observed"][prior.ENDS.index("KC")])
        left, right = np.asarray(panel["pairs"]).T
        fits = {}
        for method in METHODS:
            scores = {}
            for train, val in prior.inner_splits(y, groups):
                truth = np.array([y[i] for i in val])
                i, j = np.triu_indices(len(val), 1)
                keep = truth[i] != truth[j]
                if keep.any():
                    for setting, pred in predictors(train, val, y, method):
                        count = prior.counts(pred.round(10), truth, i[keep], j[keep])
                        scores.setdefault(setting, []).append(prior.score(count))
            choice = max(scores, key=lambda s: (round(float(np.mean(scores[s])), 14),
                                                -s[1] if method.startswith("tree") else 0))
            pred = dict(predictors(list(y), test, y, method))[choice]
            fits[method] = {"setting": choice,
                            "counts": prior.counts(pred.round(10), observed, left, right)}
        papers[paper] = fits

    summary = {}
    for name, omit in (("all", None), ("without_kubien", KUBIEN),
                       ("without_orr", old.ORR)):
        counts = {m: [v[m]["counts"] for p, v in papers.items() if p != omit]
                  for m in METHODS}
        summary[name] = {
            m: {"publication": float(np.mean([prior.score(c) for c in counts[m]])),
                "pair": float(prior.score(np.sum(counts[m], axis=0)))}
            for m in METHODS}
    return {"summary": summary, "papers": papers}


def calculate(solve=False):
    data, _, lock = inputs()
    assert lock == json.loads(Path("cohort.json").read_text())
    assert sum(len(p["pairs"]) for p in lock["panels"].values()) == 2341
    placed, profiles = placement()
    archived = json.loads(Path("placements.json").read_text())
    for name, profile in profiles.items():
        np.testing.assert_allclose(profile["edge_log_likelihoods"],
                                   archived[name]["edge_log_likelihoods"], atol=1e-9, rtol=0)
        for key in ("edge", "fraction", "pendant"):
            assert profile[key] == archived[name][key]

    names = sorted(set(lock["row_to_tip"].values()))
    lookup = {name: i for i, name in enumerate(names)}
    row = np.array([lookup.get(lock["row_to_tip"].get(key), 0) for key in data[0]])
    ids = {i: int(name[3:]) for i, name in enumerate(names)}
    single = old.tree_distances(placed, ids, len(names))
    archived_tree = Phylo.read("tree/placed.nwk", "newick")
    np.testing.assert_allclose(single, old.tree_distances(archived_tree, ids, len(names)),
                               atol=1e-12, rtol=0)
    geometry = Geometry(Phylo.read("tree/lg.treefile", "newick"), profiles, names)
    kernel = provider(geometry, names, row, single)
    output = {mode: evaluate(mode, data, lock, single[row[:, None], row], kernel, solve)
              for mode in ("single", "sampled", "exact")}
    scales = {scale for mode, scale in kernel_scales(output, lock, data, single[row[:, None], row])}
    output["kernel_check"] = {"draws": DRAWS, "seed": SEED,
                              "max_absolute_mc_error": max(
                                  float(np.max(np.abs(kernel("sampled", s) - kernel("exact", s))))
                                  for s in scales)}
    return output


def kernel_scales(output, lock, data, single):
    index = {key: i for i, key in enumerate(data[0])}
    for mode in ("single", "sampled", "exact"):
        for paper, panel in lock["panels"].items():
            train = [index[key] for key in panel["train"]["KC"]]
            d = single[np.ix_(train, train)]
            unit = np.median(d[d > 0])
            for method in old.METHODS[:3]:
                length = output[mode]["papers"][paper][method]["setting"][0]
                yield mode, float(length * unit)


if __name__ == "__main__":
    Path("results.json").write_text(json.dumps(calculate(), indent=2) + "\n")
