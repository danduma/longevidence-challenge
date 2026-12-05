"""Recompute both stopping decisions with separate native XGBoost fits."""
from collections import Counter
from hashlib import sha256
import json
from math import ceil, isclose
from pathlib import Path
from statistics import mean, median

import numpy as np
import xgboost as xgb

from archive_data import ARCHIVE, archive_data
from indicator_inputs import inputs

ROOT = Path(__file__).resolve().parent


def check():
    assert sha256(ARCHIVE.read_bytes()).hexdigest() == (
        "77e277116975a59edc1517fba84cd82177a6c480cbafd41123ac6d46028f83a7"
    )
    rows, y, threshold, _ = archive_data()
    x, weight = inputs(rows)
    ids = np.arange(len(rows))
    feasible = ids[y[:, 1] >= threshold]
    n_hits = ceil(.05 * len(feasible))
    assert n_hits == 80
    hits = set(feasible[np.argsort(y[feasible, 0])[-n_hits:]])
    differences = Counter()
    overlaps = sizes = 0
    score_shifts = [[], []]
    tree_deltas, shared, hit_deltas, trace = [], [], [], []
    checkpoints = []
    for rep in range(2):
        rep_seed = 100000 + rep
        discovered = set(np.random.default_rng(rep_seed).choice(len(ids), 200, replace=False))
        trace.append(len(hits & discovered))
        boot_rng = np.random.default_rng(rep_seed)
        for step in range(1, 26):
            fits = []
            revealed = np.array(sorted(discovered))
            unseen = np.array(sorted(set(ids) - discovered))
            dpool = xgb.DMatrix(x[unseen], nthread=4)
            all_predictions = []
            for endpoint in range(2):
                seed = rep_seed + 1000 * step * (1 + endpoint)
                counts = len(revealed)
                draw = revealed[boot_rng.integers(counts, size=counts)]
                permutation = np.random.RandomState(seed).permutation(counts)
                n_val = (counts + 9) // 10
                released, training = draw[permutation[:n_val]], draw[permutation[n_val:]]
                missing = sorted(discovered - set(training))
                independent = np.random.default_rng([seed, endpoint, 19546367])
                oob = independent.choice(missing, size=n_val, replace=False)
                assert len(set(oob)) == n_val and set(oob).isdisjoint(training)
                overlap = sum(Counter(released)[idx] for idx in set(training))
                overlaps += overlap
                sizes += n_val

                def matrix(index):
                    return xgb.DMatrix(x[index], label=y[index, endpoint],
                                       weight=weight[index], nthread=4)

                config = {"objective": "reg:squarederror", "eval_metric": "rmse",
                          "eta": .03, "max_depth": 6, "min_child_weight": 1,
                          "subsample": .85, "colsample_bytree": .85, "lambda": 10,
                          "tree_method": "hist", "seed": seed, "nthread": 4}
                dtrain = matrix(training)
                models = [xgb.train(config, dtrain, 2500, [(matrix(valid), "val")],
                                    early_stopping_rounds=100, verbose_eval=False)
                          for valid in (released, oob)]
                trees = [model.best_iteration + 1 for model in models]
                common_rounds = min(model.num_boosted_rounds() for model in models)
                assert models[0][:common_rounds].get_dump() == models[1][:common_rounds].get_dump()
                prediction = [model[:count].predict(dpool)
                              for model, count in zip(models, trees)]
                delta = (prediction[1].astype(float) - prediction[0])
                rmse = float(np.linalg.norm(delta) / np.sqrt(len(delta)))
                fits.append(dict(trees=trees, overlap=overlap, validation_size=n_val,
                                 oob_pool_size=len(missing), prediction_rmse=rmse))
                score_shifts[endpoint].append(rmse)
                tree_deltas.append(trees[1] - trees[0])
                differences[int(np.sign(tree_deltas[-1]))] += 1
                all_predictions.append(prediction)
            batches = []
            for score, constraint in zip(*all_predictions):
                eligible = np.where(constraint >= threshold)[0]
                if eligible.size < 48:
                    eligible = np.argsort(constraint)[-144:]
                indices = np.argpartition(score[eligible], len(eligible) - 48)[-48:]
                batches.append(set(unseen[eligible[indices]]))
            shared.append(len(batches[0] & batches[1]))
            local = [len(hits & batch) for batch in batches]
            checkpoints.append(dict(rep=rep, round=step, fits=fits,
                                    shared_batch=shared[-1], local_hits=local))
            hit_deltas.append(local[1] - local[0])
            discovered |= batches[0]
            trace.append(len(discovered & hits))
        print(f"Recomputed native stopping, scores and batches for start {rep}.", flush=True)

    saved = json.loads((ROOT / "results.json").read_text())
    assert len(saved["checkpoints"]) == len(checkpoints) == 50
    for recorded, computed in zip(saved["checkpoints"], checkpoints):
        assert len(recorded["fits"]) == len(computed["fits"]) == 2
        for original, recomputed in zip(recorded.pop("fits"), computed.pop("fits")):
            assert isclose(original.pop("prediction_rmse"), recomputed.pop("prediction_rmse"),
                           rel_tol=1e-7, abs_tol=1e-10)
            assert original == recomputed, (recorded["rep"], recorded["round"], original, recomputed)
        assert recorded == computed
    assert trace == saved["baseline_hit_traces"]
    prior = json.loads((ROOT / "prior-split-results.json").read_text())
    assert trace == prior["released"]["all_round_hits"]
    expected = dict(fits=len(tree_deltas), overlap_positions=overlaps,
                    validation_positions=sizes, more_trees=differences[1],
                    fewer_trees=differences[-1], median_tree_change=median(tree_deltas),
                    changed_batches=sum(size != 48 for size in shared),
                    median_shared_batch=median(shared), shared_batch_range=[min(shared), max(shared)],
                    mean_local_hit_delta=mean(hit_deltas))
    summary = saved["summary"]
    assert set(summary) == set(expected) | {"median_score_rmse"}
    assert all(summary[key] == value for key, value in expected.items())
    assert len(summary["median_score_rmse"]) == 2
    assert all(isclose(got, median(shifts), rel_tol=1e-7, abs_tol=1e-10)
               for got, shifts in zip(summary["median_score_rmse"], score_shifts))
    print("Verified all checkpoints and summary statistics.")


if __name__ == "__main__":
    check()
