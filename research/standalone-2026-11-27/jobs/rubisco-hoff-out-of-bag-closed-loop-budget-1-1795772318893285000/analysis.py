"""Replay released-style and out-of-bag stopping on their own revealed sets."""
import json
from pathlib import Path

import numpy as np
from sklearn.model_selection import train_test_split
import xgboost as xgb

from archive_data import archive_data
from indicator_inputs import inputs

ROOT = Path(__file__).resolve().parent
CAP = 2500
PATIENCE = 100
BATCH_SIZE = 48


def params(seed):
    return dict(objective="reg:squarederror", eval_metric="rmse", eta=.03,
                max_depth=6, min_child_weight=1., subsample=.85, colsample_bytree=.85,
                reg_lambda=10., tree_method="hist", seed=seed, nthread=4)


def oob_rng(seed, endpoint):
    # An independent stream leaves the released bootstrap RNG unchanged.
    return np.random.default_rng(np.random.SeedSequence([seed, endpoint, 19546367]))


class PairedStop(xgb.callback.TrainingCallback):
    def __init__(self):
        self.best = [-1, -1]
        self.loss = [float("inf"), float("inf")]
        self.finished = [False, False]

    def after_iteration(self, model, epoch, evals_log):
        for arm, name in enumerate(("released", "oob")):
            if self.finished[arm]:
                continue
            loss = evals_log[name]["rmse"][-1]
            if loss < self.loss[arm]:
                self.loss[arm] = loss
                self.best[arm] = epoch
            self.finished[arm] = epoch - self.best[arm] >= PATIENCE
        return all(self.finished)


def fit(x, y, w, pool, revealed, rng, seed, endpoint):
    boot = rng.choice(revealed, len(revealed), replace=True)
    train, val = train_test_split(boot, test_size=.10, random_state=seed)
    candidates = np.setdiff1d(revealed, train)
    oob = oob_rng(seed, endpoint).choice(candidates, len(val), replace=False)
    assert len(np.unique(oob)) == len(val) and not np.isin(oob, train).any()

    matrices = [xgb.DMatrix(x[ids], label=y[ids], weight=w[ids], nthread=4)
                for ids in (train, val, oob)]
    callback = PairedStop()
    booster = xgb.train(params(seed), matrices[0], CAP,
                        evals=list(zip(matrices[1:], ("released", "oob"))),
                        callbacks=[callback], verbose_eval=False)
    dpool = xgb.DMatrix(x[pool], nthread=4)
    predictions = [booster.predict(dpool, iteration_range=(0, best + 1))
                   for best in callback.best]
    return predictions, fit_record(callback.best, predictions, int(np.isin(val, train).sum()),
                                   len(val), len(candidates))


def fit_record(best, predictions, overlap, n_val, oob_pool):
    delta = predictions[1].astype(float) - predictions[0]
    return dict(trees=[i + 1 for i in best], overlap=overlap, validation_size=n_val,
                oob_pool_size=oob_pool, prediction_rmse=float(np.sqrt(np.mean(delta**2))))


def choose(pool, scores, feasibility, threshold):
    eligible = np.flatnonzero(feasibility >= threshold)
    if len(eligible) < BATCH_SIZE:
        eligible = np.argsort(feasibility)[-3 * BATCH_SIZE:]
    top = np.argpartition(scores[eligible], -BATCH_SIZE)[-BATCH_SIZE:]
    return pool[eligible[top]]


def main():
    rows, truth, threshold, _ = archive_data()
    x, w = inputs(rows)
    ids = np.arange(len(rows))
    feasible = ids[truth[:, 1] >= threshold]
    hits = set(feasible[np.argsort(truth[feasible, 0])[-80:]])
    result = []
    for seed in (100000, 100001):
        initial = np.random.default_rng(seed).choice(ids, 200, replace=False)
        for arm, name in enumerate(("released", "oob")):
            revealed = np.sort(initial)
            rng = np.random.default_rng(seed)
            rounds = []
            for step in range(26):
                trees = []
                batch = initial
                if step:
                    pool = np.setdiff1d(ids, revealed)
                    predictions, fits = zip(*(fit(
                        x, truth[:, i], w, pool, revealed, rng,
                        seed + (i + 1) * 1000 * step, i) for i in range(2)))
                    trees = [record["trees"][arm] for record in fits]
                    batch = choose(pool, predictions[0][arm], predictions[1][arm], threshold)
                    revealed = np.sort(np.concatenate((revealed, batch)))
                eligible = revealed[truth[revealed, 1] >= threshold]
                rounds.append(dict(budget=len(revealed), batch=sorted(map(int, batch)),
                                   trees=trees, hits=len(hits.intersection(revealed)),
                                   best=float(truth[eligible, 0].max())))
            result.append(dict(seed=seed, arm=name, rounds=rounds))
            print(seed, name, {k: v for k, v in rounds[-1].items() if k != "batch"}, flush=True)
    (ROOT / "results.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
