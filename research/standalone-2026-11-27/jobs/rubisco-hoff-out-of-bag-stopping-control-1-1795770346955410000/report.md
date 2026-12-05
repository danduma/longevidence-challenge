# Out-of-bag stopping on fixed Hoffmann greedy trajectories

This is a computational receipt for the existing Hoffmann sequential-acquisition investigation. It adds zero independent investigations.

## Design

Young et al. describe bootstrap ensembles with an internal early-stopping split. Version 3 includes `active_learning_sim.py` and the manifest-named `active_learning_pubready.py`. Both draw a bootstrap and then split its positions 90:10. The prior indicator replay follows `active_learning_sim.py`. A revealed assay can therefore occur on both sides. The earlier split-first control removed that overlap while also changing which assay rows trained each model. Its two released-split controls supply the reference adaptation for this analysis. [Paper](https://www.mdpi.com/3042-6723/1/2/7) · [Release](https://doi.org/10.5281/zenodo.19546367)

We replayed the two released-split indicator runs with initial seeds 100000 and 100001, strategy hash offset zero, and a fixed 25-round horizon after 200 initial assays. The full candidate pool order, labels, weighting, indicator and depth features, and feasibility threshold came from the same cached release and prior control. At each round, we retained the released bootstrap draw and ordered training positions for the objective and feasibility models. We compared its released validation positions with a uniform draw of the same size without replacement from revealed assay IDs absent from those training positions. Each out-of-bag draw used a separate deterministic stream keyed by fit seed and endpoint. Both weighted validation losses saw the same trees. Each chose its own prefix using strict weighted RMSE improvement, 100 rounds of patience, and a 2,500-round cap. [XGBoost 3.1.2 callback](https://github.com/dmlc/xgboost/blob/v3.1.2/python-package/xgboost/callback.py)

Each model pair scored the same unrevealed pool. Greedy takes the largest objective predictions within the predicted feasibility gate, with the released top-144 feasibility fallback when fewer than 48 clear the gate. Only the released arm advanced the trajectory. Local batch hits are assayed feasible top-5% members among the proposed 48. The same as-yet unrevealed hit may appear in counterfactual batches at several checkpoints.

## Results

The matched validation swap changed the selected tree count in all 100 fits. Out-of-bag stopping selected fewer trees in 94 fits and more in six. The median paired change was −742 trees. Released validation contained 4,660 overlapping positions out of 7,800. Every out-of-bag validation position was absent from its corresponding training draw.

| Endpoint | Median selected trees, released | Median selected trees, out-of-bag | Median within-checkpoint candidate score RMSE between arms |
|---|---:|---:|---:|
| Oxygen-tolerance objective | 936.5 | 83 | 0.260 |
| N₂ feasibility | 1,050.5 | 276 | 0.300 |

The proposed batch changed at all 50 checkpoints. The two arms shared a median of 20 of 48 candidates, with a range of 3 to 41. Out-of-bag proposals had fewer feasible top-5% hits at 12 checkpoints, more at seven and the same number at 31. The mean local change was −0.14 hit per proposed batch. The released-arm replay matched every checkpoint hit count from the earlier control and reached 14 of 80 hits in each start.

The choice of stopping data materially changes the indicator greedy decisions even with the bootstrap training sequence held fixed. Treat the earlier split-first result as a comparison of whole protocols. In particular, its equal terminal hit counts leave room for a large effect on the batches proposed along the way. The fixed-state hit comparison supplies no basis for preferring out-of-bag stopping on acquisition yield.

## Prior evidence and scope

Cross Validated discussed evaluating bootstrap models on omitted observations years before this release. The four cached project issues and pull requests cover deposition, reproduction instructions, revision tooling and the paper link. The fixed-tree stopping contrast supplements the ledger's split-first receipt, archived policy comparison, feature attribution and first-batch seed-offset work. [Cross Validated answer by Ami Tavory](https://stats.stackexchange.com/a/294994) · [Project issue records](https://api.github.com/repos/jamesyoung93/Rubisco_Protein_Language_Model_Active_Learning/issues?state=all)

The contrast changes the validation sample, including the use of unique rows and their realized weights. It isolates the stopping signal from the fitted training sequence, while overlap cannot be separated from other differences between validation samples. It covers one out-of-bag draw per fit and two dependent retrospective trajectories on one library. Assay-ID separation can leave closely related variants in training. These are scores and fixed-state batch decisions from an indicator model. Historical ESM2 Figure 6 reproduction, generalization improvement and the performance of a policy that follows its own out-of-bag trajectory remain open.

## Follow-up

Let each stopping rule advance its own revealed set from the same starts and compare feasible-hit recovery and the best feasible objective at 1,400 assays. Use the cached library and the same seeded bootstrap rule in both arms. A budget-level difference that recurs across starts would justify checking more starts and the embedding model. Divergent batches with similar endpoint outcomes would support keeping the result as a protocol sensitivity.

## Reproduction

Run `python3 -B verify.py` from the receipt directory. The wrapper uses uv and pins XGBoost 3.1.2 and the numeric stack in a local Python 3.12 environment. On macOS, the XGBoost wheel needs an available OpenMP runtime. To regenerate `results.json`, run `analysis.py` with the same environment. The analysis uses a single path with independent stopping counters. The verifier reconstructs bootstrap row positions, fits each arm with the native callback, checks the common tree prefixes, and recomputes scores, batch overlap, local hit counts and the released-arm trajectory. The public archive is checksum-verified and the cached source licenses and attribution are in `sources/`.
