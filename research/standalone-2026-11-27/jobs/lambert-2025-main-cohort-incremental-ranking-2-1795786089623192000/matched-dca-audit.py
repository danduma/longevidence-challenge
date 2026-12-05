"""Exploratory matched DCA-only comparator prompted by the prior review."""
import json
from pathlib import Path
import sys

import numpy as np

from analysis import FOLDS, encode, fit, load, nearest
from verify import archived_votes, equivalent, metrics

ROOT = Path(__file__).resolve().parent


def evaluate():
    seq, groups, depth, scores, outcomes, panel, azo, _ = load()
    encoded = encode(seq)
    distances = (
        nearest(encoded, encode(panel)),
        nearest(encoded, encode([azo])),
    )
    features = np.column_stack((*distances, np.log1p(depth), scores))
    source_votes = archived_votes()
    rows = {}
    with np.load(ROOT / "rankings.npz") as frozen:
        for fold in FOLDS:
            test = np.array([fold in memberships for memberships in groups])
            genotypes = np.asarray(seq)[test]
            assert list(genotypes) == sorted(source_votes[fold])
            votes = np.array([np.mean(source_votes[fold][s]) for s in genotypes])
            np.testing.assert_array_equal(votes, outcomes[0, test])
            budget = (len(votes) + 9) // 10
            dca = fit(features[~test, :4], features[test, :4], outcomes[0, ~test])
            both = frozen[f"{fold}__primary__augmented"]
            p_dca, ap_dca = metrics(votes, dca, budget)
            p_both, ap_both = metrics(votes, both, budget)
            ceiling = np.sort(votes)[-budget:].sum() / budget
            rows[fold] = dict(budget=budget, precision_dca=p_dca,
                              precision_both=p_both, gain=p_both - p_dca,
                              average_precision_dca=ap_dca,
                              average_precision_both=ap_both,
                              headroom=float(ceiling - p_dca))
    return dict(folds=rows,
                at_least_five=sum(row["gain"] >= .05 - 1e-12 for row in rows.values()),
                tied_or_lost=sum(row["gain"] <= 1e-12 for row in rows.values()),
                ceiling_limited=sum(row["headroom"] < .05 - 1e-12 for row in rows.values()))


if __name__ == "__main__":
    path = ROOT / "matched-dca-results.json"
    result = evaluate()
    if sys.argv[1:] == ["--write"]:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        equivalent(result, json.loads(path.read_text()))
        assert result["at_least_five"] == 0 and result["tied_or_lost"] == 6
        print("Verified exploratory matched DCA-only comparison on all nine folds.")
