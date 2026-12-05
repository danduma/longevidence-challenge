"""Score both trees with the locked rows and inherited nested model grids."""
import json
from pathlib import Path

from Bio import Phylo
import numpy as np

import inherited as old
import matched as prior
from placement import placement
from prepare import inputs


def splits(tree):
    tips = {t.name for t in tree.get_terminals()}
    cuts = set()
    for edge in tree.find_clades():
        if not edge.branch_length:
            continue
        left = {t.name for t in edge.get_terminals()}
        right = tips - left
        if min(len(left), len(right)) > 1:
            cuts.add(min(tuple(sorted(left)), tuple(sorted(right))))
    return cuts


def evaluate(data, lock, distances):
    keys, groups, x, trimer, *_ = data
    index = {key: i for i, key in enumerate(keys)}
    papers = {}
    for paper, panel in lock["panels"].items():
        test = [index[key] for key in panel["test"]]
        left, right = np.asarray(panel["pairs"]).T
        record = {"pairs": len(left), "endpoints": {}}
        for observed, endpoint in zip(panel["observed"], prior.ENDS):
            truth = np.asarray(observed)
            y = {index[key]: value for key, value in panel["train"][endpoint].items()}
            fits = {}
            for method in old.METHODS:
                setting, pred = old.fit(x, trimer, distances, y, groups, test, method)
                counts = prior.counts(pred.round(10), truth, left, right)
                fits[method] = {"settings": setting, "predictions": pred.tolist(),
                                "counts": counts, "concordance": prior.score(counts)}
            fits["esm_gain"] = fits["tree_esm"]["concordance"] - fits["tree"]["concordance"]
            record["endpoints"][endpoint] = fits
        papers[paper] = record
    return {"papers": papers, "summary": old.summary(papers),
            "omit_one": {omit: {e: float(np.mean([r["endpoints"][e]["esm_gain"]
                                               for p, r in papers.items() if p != omit]))
                               for e in prior.ENDS} for omit in papers}}


def main():
    data, sequences, lock = inputs()
    assert lock == json.loads(Path("cohort.json").read_text())
    keys = data[0]
    tips = {i: int(lock["row_to_tip"][key][3:])
            for i, key in enumerate(keys) if key in lock["row_to_tip"]}
    nj, inferred, clipped = old.infer_tree({i: sequences[tip] for i, tip in tips.items()})
    assert inferred == tips
    ml, ambiguity = placement()
    Path("placements.json").write_text(json.dumps(ambiguity, indent=2) + "\n")
    Phylo.write(ml, "tree/placed.nwk", "newick", format_branch_length="%1.17g")
    nj_splits, ml_splits = splits(nj), splits(ml)
    result = {"splits": {"NJ": len(nj_splits), "ML": len(ml_splits),
                         "shared": len(nj_splits & ml_splits)}}
    for name, tree in (("NJ", nj), ("ML", ml)):
        result[name] = evaluate(data, lock, old.tree_distances(tree, tips, len(keys)))
    Path("results.json").write_text(json.dumps(result, indent=2) + "\n")

if __name__ == "__main__":
    main()
