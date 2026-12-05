"""Compare two validation sets on a single booster path at each released-arm state."""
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


def summarize(checkpoints):
    fits = [item for row in checkpoints for item in row["fits"]]
    changes = [fit["trees"][1] - fit["trees"][0] for fit in fits]
    return dict(
        fits=len(fits),
        overlap_positions=sum(fit["overlap"] for fit in fits),
        validation_positions=sum(fit["validation_size"] for fit in fits),
        more_trees=sum(change > 0 for change in changes),
        fewer_trees=sum(change < 0 for change in changes),
        median_tree_change=float(np.median(changes)),
        median_score_rmse=[float(np.median([row["fits"][i]["prediction_rmse"]
                                            for row in checkpoints])) for i in range(2)],
        changed_batches=sum(row["shared_batch"] < BATCH_SIZE for row in checkpoints),
        median_shared_batch=float(np.median([row["shared_batch"] for row in checkpoints])),
        shared_batch_range=[min(row["shared_batch"] for row in checkpoints),
                            max(row["shared_batch"] for row in checkpoints)],
        mean_local_hit_delta=float(np.mean([row["local_hits"][1] - row["local_hits"][0]
                                             for row in checkpoints])),
    )


def main():
    rows, truth, threshold, _ = archive_data()
    x, w = inputs(rows)
    all_ids = np.arange(len(rows))
    feasible = all_ids[truth[:, 1] >= threshold]
    hits = set(feasible[np.argsort(truth[feasible, 0])[-80:]])
    checkpoints = []
    hit_traces = []
    for rep in range(2):
        seed = 100000 + rep
        revealed = np.random.default_rng(seed).choice(all_ids, 200, replace=False)
        rng = np.random.default_rng(seed)  # deterministic greedy hash offset zero
        trace = [len(hits.intersection(revealed))]
        for round_number in range(1, 26):
            revealed = np.sort(revealed)
            pool = np.setdiff1d(all_ids, revealed)
            predictions, fits = zip(*(fit(x, truth[:, i], w, pool, revealed, rng,
                                          seed + (i + 1) * 1000 * round_number, i)
                                      for i in range(2)))
            batches = [choose(pool, predictions[0][arm], predictions[1][arm], threshold)
                       for arm in range(2)]
            checkpoints.append(dict(rep=rep, round=round_number, fits=fits,
                                    shared_batch=len(set(batches[0]).intersection(batches[1])),
                                    local_hits=[len(hits.intersection(batch)) for batch in batches]))
            revealed = np.concatenate([revealed, batches[0]])
            trace.append(len(hits.intersection(revealed)))
            print(f"start {rep}, round {round_number}", flush=True)
        hit_traces.extend(trace)
    prior = json.loads((ROOT / "prior-split-results.json").read_text())["released"]
    assert hit_traces == prior["all_round_hits"]
    assert [fit["overlap"] for row in checkpoints for fit in row["fits"]] == [
        fit[2] for fit in prior["fit_overlap"]]
    result = dict(summary=summarize(checkpoints), checkpoints=checkpoints,
                  baseline_hit_traces=hit_traces)
    (ROOT / "results.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
