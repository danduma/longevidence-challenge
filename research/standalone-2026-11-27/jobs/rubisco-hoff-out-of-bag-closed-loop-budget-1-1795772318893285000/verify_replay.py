"""Independently replay the two acquisition policies with native early stopping."""
import hashlib
import json
from pathlib import Path

import numpy as np
import xgboost as xgb

from archive_data import ARCHIVE, archive_data
from indicator_inputs import inputs

ROOT = Path(__file__).resolve().parent


def replay(features, labels, weights, gate, seed, arm, hits):
    rng = np.random.default_rng(seed)
    current = set(np.random.default_rng(seed).choice(len(labels), 200, replace=False))
    universe = set(range(len(labels)))
    batch = current.copy()
    counts = []
    rounds = []
    for step in range(26):
        if step:
            seen = np.array(sorted(current))
            unseen = np.array(sorted(universe - current))
            target_pool = xgb.DMatrix(features[unseen], nthread=4)
            outputs = []
            counts = []
            for col in range(2):
                fit_seed = seed + 1000 * step * (col + 1)
                draw = seen[rng.integers(len(seen), size=len(seen))]
                perm = np.random.RandomState(fit_seed).permutation(len(seen))
                size = (len(seen) + 9) // 10
                train_ids = draw[perm[size:]]
                validation_ids = draw[perm[:size]]
                if arm == "oob":
                    available = sorted(current - set(train_ids))
                    validation_ids = np.random.default_rng([fit_seed, col, 19546367]).choice(
                        available, size=size, replace=False)
                    assert len(set(validation_ids)) == size
                    assert set(validation_ids).isdisjoint(train_ids)
                assert set(train_ids).union(validation_ids) <= current

                def matrix(indices):
                    return xgb.DMatrix(features[indices], label=labels[indices, col],
                                       weight=weights[indices], nthread=4)

                model = xgb.train(
                    dict(objective="reg:squarederror", eval_metric="rmse", eta=.03,
                         max_depth=6, min_child_weight=1, subsample=.85,
                         colsample_bytree=.85, tree_method="hist", seed=fit_seed,
                         nthread=4, **{"lambda": 10}),
                    matrix(train_ids), 2500, [(matrix(validation_ids), "validation")],
                    early_stopping_rounds=100, verbose_eval=False)
                counts.append(model.best_iteration + 1)
                outputs.append(model[:counts[-1]].predict(target_pool))
            scores, predicted_constraint = outputs
            eligible = np.where(predicted_constraint >= gate)[0]
            if eligible.size < 48:
                eligible = np.argsort(predicted_constraint)[-144:]
            high = np.argpartition(scores[eligible], len(eligible) - 48)[-48:]
            batch = set(unseen[eligible[high]])
            assert len(batch) == 48 and current.isdisjoint(batch)
            current.update(batch)
        assert len(current) == 200 + 48 * step
        rounds.append(dict(budget=len(current), batch=sorted(map(int, batch)), trees=counts,
                           hits=len(hits & current),
                           best=max(float(labels[i, 0]) for i in current if labels[i, 1] >= gate)))
    print(f"Recomputed {seed} {arm}: {rounds[-1]['hits']} hits, best {rounds[-1]['best']}", flush=True)
    return dict(seed=seed, arm=arm, rounds=rounds)


def main():
    assert hashlib.sha256(ARCHIVE.read_bytes()).hexdigest() == (
        "77e277116975a59edc1517fba84cd82177a6c480cbafd41123ac6d46028f83a7")
    rows, labels, gate, _ = archive_data()
    features, weights = inputs(rows)
    feasible = np.where(labels[:, 1] >= gate)[0]
    n_hits = (len(feasible) + 19) // 20
    order = np.argsort(labels[feasible, 0])
    assert n_hits == 80
    assert labels[feasible[order[-n_hits]], 0] > labels[feasible[order[-n_hits - 1]], 0]
    hits = set(feasible[order[-n_hits:]])
    computed = [replay(features, labels, weights, gate, seed, arm, hits)
                for seed in (100000, 100001) for arm in ("released", "oob")]
    saved = json.loads((ROOT / "results.json").read_text())
    assert computed == saved, "Some rounds differ from the independent native replay"
    prior = json.loads((ROOT / "fixed-state-reference.json").read_text())
    for rep, (released, oob) in enumerate(zip(computed[::2], computed[1::2])):
        assert released["rounds"][0] == oob["rounds"][0]
        baseline = [row["hits"] for row in released["rounds"]]
        assert baseline == prior["baseline_hit_traces"][26 * rep:26 * (rep + 1)]
        checkpoints = prior["checkpoints"][25 * rep:25 * (rep + 1)]
        assert [r["trees"] for r in released["rounds"][1:]] == [
            [fit["trees"][0] for fit in row["fits"]] for row in checkpoints]
        first = [released["rounds"][1], oob["rounds"][1]]
        assert len(set(first[0]["batch"]) & set(first[1]["batch"])) == checkpoints[0]["shared_batch"]
        assert [r["trees"] for r in first] == [
            [fit["trees"][a] for fit in checkpoints[0]["fits"]] for a in range(2)]
    print("Verified all batches, stopping rounds and both endpoint traces.")


if __name__ == "__main__":
    main()
