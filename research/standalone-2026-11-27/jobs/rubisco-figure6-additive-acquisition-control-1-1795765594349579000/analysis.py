"""Retrospective additive acquisition against the released Version 3 traces."""
import csv
import json
import math
from pathlib import Path

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

ROOT = Path(__file__).resolve().parent
SOURCES = ROOT / "sources"
ALPHAS = (1.0, 0.1, 10.0)

def read(name):
    with (SOURCES / name).open(newline="") as stream:
        return list(csv.DictReader(stream))

def load():
    rows = [
        row for row in read("rubisco_datasets_merged.csv")
        if row["dataset_id"] == "HOFF" and row["has_stop"] == "False"
        and all(math.isfinite(float(row[key] or "nan")) for key in
                ("hoff_delta_O2_minus_N2", "hoff_fitness_N2"))
    ]
    ids = [row["variant_id"] for row in rows]
    assert ids == sorted(set(ids))
    raw = np.array([[float(row[key]) for key in
                    ("hoff_delta_O2_minus_N2", "hoff_fitness_N2")] for row in rows])
    wt = np.array([row["n_mut"] == "0" for row in rows])
    limit = float(np.median(raw[wt, 1]) - 0.1)
    labels = raw.astype(np.float32)
    mutations = [key[5:].split(",") if key != "HOFF|WT" else [] for key in ids]
    assert all(len(m) == int(r["n_mut"]) for m, r in zip(mutations, rows))
    columns = {key: j + 1 for j, key in enumerate(sorted(set().union(*map(set, mutations))))}
    row_indices, column_indices = [], []
    for i, keys in enumerate(mutations):
        row_indices.extend([i] * (1 + len(keys)))
        column_indices.extend([0] + [columns[key] for key in keys])
    x = sparse.csr_matrix((np.ones(len(row_indices)), (row_indices, column_indices)),
                          shape=(len(rows), 1 + len(columns)))
    return x, labels, limit

def replay(x, labels, limit, init, alpha):
    assayed = np.zeros(x.shape[0], dtype=bool)
    assayed[init] = True
    penalty = sparse.diags([0] + [alpha] * (x.shape[1] - 1), format="csc")
    fallback = 0
    for _ in range(25):
        train = x[assayed]
        target = labels[assayed].astype(float)
        coef = spsolve((train.T @ train).tocsc() + penalty, train.T @ target)
        pool = np.flatnonzero(~assayed)
        objective, constraint = np.round(x[pool] @ coef, 8).T
        eligible = np.flatnonzero(constraint >= limit)
        if len(eligible) < 48:
            fallback += 1
            eligible = np.lexsort((pool, -constraint))[:144]
        chosen = np.lexsort((pool[eligible], -objective[eligible]))[:48]
        assayed[pool[eligible[chosen]]] = True
    assert assayed.sum() == 1400
    return np.flatnonzero(assayed), fallback

def analyze():
    x, labels, limit = load()
    feasible = np.flatnonzero(labels[:, 1] >= limit)
    top = {p: feasible[np.argsort(labels[feasible, 0])[-math.ceil(p * len(feasible)):]]
           for p in (0.01, 0.05)}
    traces = read("manifest_active_learning_rounds.csv")
    pool_size = x.shape[0]
    k = len(top[0.05])
    paired = []
    for rep in range(10):
        init = np.random.default_rng(100000 + rep).choice(pool_size, 200, replace=False)
        reps = [r for r in traces if r["dataset"] == "HOFF" and int(r["rep"]) == rep]
        starts = [r for r in reps if r["round"] == "0"]
        assert len(starts) == 5
        for row in starts:
            best = labels[init[labels[init, 1] >= limit], 0].max()
            assert float(best) == float(row["best_so_far"])
            for p, hits in top.items():
                assert np.isclose(np.isin(init, hits).sum() / len(hits),
                                  float(row[f"recovery_top_{int(100*p)}pct"]))
        row, = [r for r in reps if r["strategy"] == "greedy" and r["n_assayed"] == "1400"]
        archived_hits = float(row["recovery_top_5pct"]) * k
        assert np.isclose(archived_hits, round(archived_hits))
        random_row, = [r for r in reps if r["strategy"] == "random" and r["n_assayed"] == "1400"]
        rest = np.setdiff1d(np.arange(pool_size), init)
        random = np.random.default_rng(900000 + rep).choice(rest, 1200, replace=False)
        summary = dict(rep=rep, archived_greedy=round(archived_hits),
                       archived_random=round(float(random_row["recovery_top_5pct"])*k),
                       archived_greedy_best=float(row["best_so_far"]),
                       fresh_random=int(np.isin(np.r_[init, random], top[0.05]).sum()))
        for alpha in ALPHAS:
            indices, fallback = replay(x, labels, limit, init, alpha)
            hits = int(np.isin(indices, top[0.05]).sum())
            summary[str(alpha)] = {"hits": hits, "fallback_rounds": fallback,
                                   "best_feasible": float(labels[np.intersect1d(indices, feasible), 0].max()),
                                   "embedding_minus_additive": round(archived_hits) - hits}
        paired.append(summary)
    return dict(pool=pool_size, feasible=len(feasible), threshold=limit, top_5pct=k,
                uniform_expected_hits=1400*k/pool_size, pairs=paired)

if __name__ == "__main__":
    print(json.dumps(analyze(), indent=2))
