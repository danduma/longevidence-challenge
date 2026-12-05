# Closed-loop out-of-bag stopping at 1,400 HOFF assays

This computational receipt extends the existing HOFF sequential-acquisition investigation and adds zero independent investigations.

## Comparison

Young et al.'s Version 3 simulators bootstrap the revealed rows and split the bootstrap positions 90:10. Repeated row IDs can therefore appear on both sides. The previous fixed-state control compared two stopping decisions on shared tree paths, but advanced only the released-split arm. An assay that an alternative batch would pick could therefore also appear in a later hypothetical batch. Adding fixed-state hit counts would give an invalid estimate of adaptive recovery. [Paper](https://www.mdpi.com/3042-6723/1/2/7) · [Version 3 code and inputs](https://doi.org/10.5281/zenodo.19546367)

The strongest comparator for this intervention is the same greedy indicator model with released-style stopping. Both arms start with the same 200 rows at each of seeds 100000 and 100001 and each acquires 25 batches of 48 distinct unseen rows. One budget unit reveals both archived outcome labels for a variant. Each arm sorts its own current row IDs. The seeded bootstrap draws and split permutations are matched by position, so the training row identities can differ after the trajectories diverge. The released-style arm stops on the reserved bootstrap positions. The out-of-bag arm validates on the same number of unique revealed IDs sampled without replacement from IDs absent in the fit's training positions, with an independent validation RNG per fit. Both use weighted RMSE, patience 100, and a cap of 2,500 boosting rounds.

The greedy policy gates on predicted N₂ fitness against the WT median minus 0.1 and ranks predicted O₂-minus-N₂ fitness within that gate. When fewer than 48 clear the gate, it ranks within the 144 rows with highest predicted N₂ fitness. Outcomes use observed assay labels. A hit is one of the 80 best objectives among all rows meeting the observed N₂ floor. The two outcomes are cumulative hit recovery and maximum observed feasible objective. The bootstrap strategy offset is zero, matching the indicator reference. The ordered, complete-label non-stop HOFF subset contains 14,331 rows. The observed N₂ floor is approximately 1.292876 and 1,597 rows meet it. The library maximum feasible objective is approximately 4.037263.

## Fixed-budget results

| Initial seed | Released-style hits | Out-of-bag hits | Released-style best feasible objective | Out-of-bag best feasible objective |
|---|---:|---:|---:|---:|
| 100000 | 14 of 80 | 14 of 80 | 2.772266 | 2.772266 |
| 100001 | 14 of 80 | 13 of 80 | 2.772266 | 2.772266 |

Out-of-bag minus released-style recovery was 0 and −1 hit across the two starts. The best feasible objective was identical in both paired comparisons. The previously observed changes in proposed batches therefore translate into a small hit-count difference on this fixed-budget replay and no difference in the best feasible objective. These runs give no yield-based reason to prefer the out-of-bag rule for this model. Its row separation remains relevant to how the stopping score is interpreted.

The arms selected different batches in all 25 rounds for both starts. After excluding the 200 shared initial rows, they both acquired 888 of their 1,200 later rows in the first start and 929 in the second. Both reached their shared terminal best by 344 reveals in the first start. In the second start, the released-style arm first reached it at 440 reveals and the out-of-bag arm at 488. These are descriptive checks on the trajectories.

## Prior evidence and scope

The ledger contains the archived-policy, feature-attribution, split-first, fixed-state stopping and first-batch offset work. The fixed-state stopping study showed that changing the validation rows perturbs the next batch even on the same booster path. The split-first study changed training rows as well as validation rows. Neither measures the fixed-budget effect of this stopping rule with each arm following its own choices. The project's four public issue and pull request records address deposition, reproduction instructions, revision tooling and the paper link. The specialist Cross Validated discussion already describes scoring bootstrap models on omitted observations. The increment here is a paired trajectory measurement within one released library. [Project issue records](https://api.github.com/repos/jamesyoung93/Rubisco_Protein_Language_Model_Active_Learning/issues?state=all) · [Ami Tavory, Cross Validated](https://stats.stackexchange.com/a/294994)

The two matched starts share one finite library and supply no population-level uncertainty estimate. Changing the stopping sample changes identity overlap, multiplicities and realized weights together. The replay inherits archived assay-quality weights and the fixed WT-derived gate, so it does not establish performance if those inputs are unavailable at deployment. Row-ID separation does not imply separation by sequence family. The objective is a cellular fitness contrast from Hoffmann et al.’s data as processed by Young et al. The endpoint supplies no direct conversion to catalytic oxygen tolerance. The replay uses indicators and mutation depth with one boosted model per endpoint. It does not establish an effect on the historical ESM2 benchmark.

## Reproduction

Run `python3 -B verify.py` from this directory. The wrapper uses uv to provision a job-local Python 3.12 environment. On macOS the XGBoost wheel requires an available OpenMP runtime. Run `.verify-env/bin/python -B analysis.py` on macOS or Linux to regenerate the results. The producing run tracks two stopping counters on one tree path per fit and follows the counter for the active arm. The verifier uses native single-evaluation early stopping, reconstructs the draws from positional indices and independently advances the four trajectories. It checks the archive hash, disjointness, each batch and both cumulative endpoint traces, along with the released-arm trees and recovery and the round-one stopping and batch overlap from the previous fixed-state receipt. [XGBoost v3.1.2 callback](https://github.com/dmlc/xgboost/blob/v3.1.2/python-package/xgboost/callback.py)
