"""All-edge grid likelihood placement on a fixed, homogeneous LG protein tree."""
from collections import defaultdict
from functools import lru_cache
from pathlib import Path

from Bio import Phylo, SeqIO
from Bio.Phylo.Newick import Clade
import numpy as np

AA = "ARNDCQEGHILKMFPSTWYV"
FRACTIONS = np.linspace(0, 1, 9)
PENDANTS = np.r_[1e-6, np.geomspace(1e-5, 3.0, 60)]


def lg():
    source = Path("sources/iqtree-modelprotein.cpp").read_text()
    values = np.fromstring(source.split("model LG=\n")[1].split(";")[0], sep=" ")
    exchange = np.zeros((20, 20))
    exchange[np.tril_indices(20, -1)] = values[:-20]
    pi = values[-20:] / sum(values[-20:])
    rates = (exchange + exchange.T) * pi
    np.fill_diagonal(rates, -rates.sum(axis=1))
    rates /= -pi @ rates.diagonal()
    return pi, rates


def read_alignment(name):
    return {r.id: str(r.seq).upper() for r in SeqIO.parse(name, "fasta")}


def placement():
    tree = Phylo.read("tree/lg.treefile", "newick")
    ref = read_alignment("tree/reference.aln")
    combined = read_alignment("tree/combined.aln")
    assert {tip.name for tip in tree.get_terminals()} == ref.keys()
    assert all(combined[k] == v for k, v in ref.items())
    pi, rates = lg()
    scale = np.sqrt(pi)
    eigen, orthogonal = np.linalg.eigh(scale[:, None] * rates / scale)
    width = len(next(iter(ref.values())))
    graph = defaultdict(dict)
    edges = []
    for parent in tree.find_clades():
        for child in parent.clades:
            length = child.branch_length
            assert length >= 0
            graph[parent][child] = graph[child][parent] = length
            edges.append((parent, child, length))

    @lru_cache(None)
    def transition(length):
        return np.maximum(0, ((orthogonal * np.exp(length * eigen)) @ orthogonal.T)
                          * scale / scale[:, None])

    @lru_cache(None)
    def partial(node, excluded):
        result = np.ones((width, 20))
        if node.is_terminal():
            for i, aa in enumerate(ref[node.name]):
                if aa in AA:
                    result[i] = np.eye(20)[AA.index(aa)]
        for other, length in graph[node].items():
            if other is not excluded:
                result *= partial(other, node) @ transition(length).T
                result /= result.max(axis=1, keepdims=True)
        return result

    edge_profile = np.empty((len(edges), len(FRACTIONS), width, 20))
    for e, (parent, child, length) in enumerate(edges):
        for k, f in enumerate(FRACTIONS):
            left = partial(parent, child) @ transition(f * length).T
            right = partial(child, parent) @ transition((1-f) * length).T
            weighted = left * right * pi
            edge_profile[e, k] = weighted / weighted.sum(axis=1, keepdims=True)
    pendant = np.array([transition(float(t)) for t in PENDANTS])
    diagnostics = {}
    inserts = defaultdict(list)
    for name, sequence in combined.items():
        if name in ref:
            continue
        sites = [i for i, aa in enumerate(sequence) if aa in AA]
        states = [AA.index(sequence[i]) for i in sites]
        assert sites
        q = pendant[:, :, states].transpose(2, 1, 0)
        values = np.empty((len(edges), len(FRACTIONS), len(PENDANTS)))
        for start in range(0, len(edges), 16):
            profiles = edge_profile[start:start+16, :, sites, :].transpose(2, 0, 1, 3)
            probabilities = profiles.reshape(len(sites), -1, 20) @ q
            values[start:start+16] = np.log(np.maximum(probabilities, 1e-300)).sum(
                axis=0).reshape(-1, len(FRACTIONS), len(PENDANTS))
        by_edge = values.max(axis=(1, 2))
        winner, position, length_index = np.unravel_index(values.round(10).argmax(), values.shape)
        weight = np.exp(by_edge - by_edge[winner])
        weight /= weight.sum()
        parent, child, length = edges[winner]
        inserts[winner].append((FRACTIONS[position], name, PENDANTS[length_index]))
        crown = child.get_terminals()
        # Edge-weight concentration can look low when several edges meet at
        # almost the same point. Measure spatial spread on the tree as well.
        near = FRACTIONS[position] * length
        node_distance = {}
        stack = [(parent, child, near), (child, parent, length - near)]
        while stack:
            node, back, distance = stack.pop()
            node_distance[node] = distance
            stack.extend((other, node, distance + branch)
                         for other, branch in graph[node].items() if other is not back)
        best_by_edge = values.reshape(len(edges), -1).round(10).argmax(axis=1)
        offsets = FRACTIONS[best_by_edge // len(PENDANTS)]
        radius = np.array([min(node_distance[a] + f * branch,
                               node_distance[b] + (1 - f) * branch)
                           for (a, b, branch), f in zip(edges, offsets)])
        radius[winner] = 0.
        order = np.argsort(radius)
        diagnostics[name] = {
            "observed_sites": len(sites), "edge": int(winner),
            "edge_descendants": sorted(t.name for t in crown),
            "fraction": float(FRACTIONS[position]),
            "pendant": float(PENDANTS[length_index]),
            "conditional_log_likelihood": float(by_edge[winner]),
            "best_edge_weight": float(weight[winner]),
            "weighted_mean_radius": float(weight @ radius),
            "weighted_95pct_radius": float(radius[order][np.searchsorted(
                np.cumsum(weight[order]), .95)]),
            "effective_edges": float(1 / (weight @ weight)),
            "edges_for_95pct": int(np.searchsorted(np.cumsum(np.sort(weight)[::-1]), .95) + 1),
            "edges_within_2_log_units": int(np.count_nonzero(by_edge >= by_edge[winner] - 2)),
            "edge_log_likelihoods": by_edge.tolist(),
            "edge_argmax_grid": best_by_edge.tolist(),
        }
    for edge, queries in inserts.items():
        parent, child, length = edges[edge]
        parent.clades.remove(child)
        prev = 0.
        for fraction, name, pendant_length in sorted(queries):
            node = Clade(branch_length=float((fraction - prev) * length),
                         clades=[Clade(branch_length=float(pendant_length), name=name)])
            parent.clades.append(node)
            parent = node
            prev = fraction
        child.branch_length = float((1 - prev) * length)
        parent.clades.append(child)
    return tree, diagnostics
