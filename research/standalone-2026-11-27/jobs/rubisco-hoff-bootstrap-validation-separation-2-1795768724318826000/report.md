# Split assay rows before bootstrapping in the Hoffmann greedy simulator

This is a computational control for the existing Hoffmann sequential-acquisition investigation. It contributes zero additional investigations. The endpoint is the number of the 80 truly feasible top-5% rows recovered after 1,400 assays in the fixed Version 3 HOFF library. The paired comparison uses the same substitution-indicator representation in both arms.

Both released XGBoost simulators sample the revealed rows with replacement and then split sampled positions into training and validation. Copies of a revealed assay can therefore appear on both sides. Every overlapping ID was already revealed at the time of fitting. The overlap affects the independence of the early-stopping signal. The paper's methods describe the bootstrap and internal early-stopping split. The public issue and PR index records packaging and reproducibility work. [Version 3 deposit](https://doi.org/10.5281/zenodo.19546367) · [Young et al., methods](https://www.mdpi.com/3042-6723/1/2/7) · [Issue and PR index](https://api.github.com/repos/jamesyoung93/Rubisco_Protein_Language_Model_Active_Learning/issues?state=all)

The manifest-named implementation's deterministic XGBoost greedy stream produces cross-split rows in **100 of 100 first-round fits** across 10 starts, two targets and five ensemble members. Of 2,000 validation positions, 1,191 (59.55%) have an assay row also used in training. The average over repeated draws is mechanically close to 59.4% because a validation draw has probability 1 − (199/200)^180 of appearing among the 180 training draws. The exact stream calculation needs no embeddings. Prior ledger work found that the seed schedule of this entry point did not reproduce the archived initial outcomes. These counts describe the specified released entry point and seeds.

The general overlap mechanism is established practice in validation design. D1X's Cross Validated question and Ami Tavory's answer discuss the relation between bootstrap training rows and out-of-bag evaluation. Carl Schmidt's DeepLearning.AI forum thread describes a separate duplicated-identity early-validation problem and proposes splitting identities first. The project-specific increment is the measured stream overlap and its downstream effect under a fixed controlled acquisition policy. [Cross Validated discussion](https://stats.stackexchange.com/questions/294985/bootstrap-model-validation) · [DeepLearning.AI discussion](https://community.deeplearning.ai/t/c3-m1-lab-1-possible-data-leakage-in-train-val-split-for-signaturetripletdataset/893232)

## Paired acquisition control

The simulator uses 14,331 HOFF assay rows in deposited input order. The target is O₂ minus N₂ fitness, and feasibility is N₂ fitness at least the wild-type median minus 0.10. The fixed initial sets use seeds 100000 and 100001. Each arm uses 25 batches of 48 with identical substitution indicators, scaled linear and quadratic mutation depths, barcode/SE weights, hard constraint gating, and XGBoost settings. Greedy fits one model for each target per round in this entry point. The explicit strategy hash offset is zero. The novelty stopping rule is disabled in both arms to hold the assay budget fixed.

The released arm splits each bootstrap into 90% training and 10% validation positions. The disjoint arm makes the same size partition from unique revealed IDs, then resamples only the training IDs to the original training length. It uses a separate PCG64 stream initialized from the model seed for that training resample. The original global bootstrap draw is consumed in both arms to preserve the simulator's stream position. Both arms choose the number of trees by early stopping. Splitting first changes the unique rows available to each fit as well as the independence and duplication of validation rows. The comparison estimates the combined protocol effect. Candidate paths can diverge after the shared start.

## Coverage results

| Start seed | Feasible hits at 1,400, released | Feasible hits at 1,400, disjoint | First budget reaching 10 hits, released | First budget reaching 10 hits, disjoint |
|---|---:|---:|---:|---:|
| 100000 | 14 | 14 | 824 | 776 |
| 100001 | 14 | 14 | 728 | 824 |

All 100 released-arm fits had overlap, covering 4,660 of 7,800 validation positions (59.74%). The disjoint arm shared zero assay IDs in all 100 fits. Both paired terminal differences were zero, with 14/80 feasible hits in every run. Hit counts differed at 27 of 50 paired post-initial checkpoints. The disjoint arm first reached 10 hits one batch earlier in one start and two batches later in the other. At 920 and 968 assays in the first start the disjoint arm was three hits behind, the largest absolute difference observed (3.75 percentage points of feasible top-set recovery).

Treat the released early-stopping validation loss as an overlapping-row diagnostic. Use the disjoint split for clean row-level early stopping in future comparisons. The two starts on one fixed library give descriptive comparisons. Equal terminal counts leave hit identity, broader seed robustness, and the historical ESM2 effect unresolved. The strongest comparator for the split question is the paired released bootstrap split with the learner and representation held fixed. The prior additive-ridge and archived policy results compare different acquisition pipelines.

## Reproduction

From the job directory, run:

```sh
python3 -B verify.py
```

The verifier uses `uv` on PATH to provision Python 3.12 and the pinned requirements inside this directory on first use. First use needs access to the runtime and wheel registries. XGBoost wheels on macOS also need an available OpenMP runtime. This job used macOS arm64. The bootstrap audit recomputes the manifest stream by positional draws and count masks. The replay refits and re-scores both greedy trajectories using independently implemented positional splitting and resampling, and checks every recorded fit overlap and round hit count against the result files. Both replays use the same checksum-pinned released acquisition and fitting engine. Exact trajectories can be sensitive to platform and numerical libraries. Allow several minutes for the CPU replay.

For regeneration, use `.verify-env/bin/python -B analysis.py` and `.verify-env/bin/python -B initial_overlap.py` after provisioning. Each fit record in `results.json` lists the number of revealed rows, validation positions, overlapping validation positions, and distinct shared assay IDs. The objective fit precedes the constraint fit within each round. Source snapshots were retained from the first attempt. The release ZIP, license files and third-party notices preserve attribution to Young et al. and the original Hoffmann screen. The cached Cross Validated records carry author attribution and CC BY-SA terms.

The first attempt's coordinator run stopped on a missing NumPy import. This attempt's single verification command provisions the required environment before either numerical check.
