# What the archived random trajectories can validate about ESM2

The ten-start manifest random trajectories leave **5,119 of 14,331 candidate rows untouched**, including **26 of the 80 feasible top-5% hits**. Using both released random tables leaves 763 candidate rows untouched, including seven top-5% hits. This bounds what a positive random-novelty check can establish before the feature swap. It is a computational validation receipt for the existing Hoffmann sequential-acquisition investigation and adds zero independent investigations. The ESM2-versus-indicator effect at 1,400 assays remains unresolved. [Young et al., Figures 5–6](https://www.mdpi.com/3042-6723/1/2/7) · [Version 3 release](https://doi.org/10.5281/zenodo.19546367)

## Direct exposure to the novelty check

The previous audit recovered random offsets 9866 and 9033. Using those offsets, the released sequence-input order and the simulator's start schedule, this analysis recreated the cumulative selected rows and checked each archived budget, feasible best score, and top-1% and top-5% recovery. All 780 rows agreed. The independent verifier uses positional draws from a shrinking array and recomputes both target sets and each coverage count.

| Random trajectories | Rows never assayed | Feasible rows never assayed | Top-5% hits never assayed | Top-5% hits never used as novelty queries |
|---|---:|---:|---:|---:|
| Manifest, 10 starts | 5,119 | 588 | 26 | 32 |
| README-linked, 20 starts | 1,909 | 193 | 13 | 20 |
| Union | 763 | 76 | 7 | 8 |

The distinction matters because initial samples are novelty references and subsequent batches are novelty queries. A row absent from all samples takes neither role. The source calculates a median of nearest-reference distances using just these two sets in each round. In both archives together, at least one top-5% hit and one feasible nonhit can exchange their rows in any already transformed geometry without changing a single random novelty calculation. The verifier constructs a transposition and checks that it fixes every assayed row in the union while changing the top-5% index assignments. This is an invariance of the scored geometry under that transposition. It makes no assumption about what a randomized PCA implementation returns if rerun on permuted input. The construction uses seed-compatible replay selections reconstructed from aggregate outcomes. Those outcome matches do not independently authenticate historical row IDs. [Version 3 release, simulator, input tables and round CSVs](https://doi.org/10.5281/zenodo.19546367)

Use random novelty agreement as a preflight check. The next check needs the manifest's greedy recovery, best score, novelty, and stopping traces for all ten starts. Selected IDs or a pinned historical matrix would give stronger provenance if available. The feature swap uses two weighted XGBoost heads in each arm with common assay weights, depth features, bootstrap RNG, row order, constraint, and novelty geometry. It measures the value of ESM2 PCA as a surrogate input conditional on shared ESM2 geometry for stopping. The ridge comparison in the ledger changes the learner and weighting. Yang et al. compare one-hot and ESM2 with other active-learning landscapes. The CBIRT commentary discusses a site-specific baseline with a density feature. The Rubisco forum thread covers food-protein use. Releases and pull requests establish the documented regeneration route without supplying a historical greedy offset. [Yang et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11739421/) · [CBIRT](https://cbirt.net/modeling-protein-fitness-using-evolutionary-and-assay-labeled-data/) · [Rapamycin.news](https://www.rapamycin.news/t/the-rise-of-rubisco-a-perfect-plant-protein/25110) · [Release issue and PR index](https://api.github.com/repos/jamesyoung93/Rubisco_Protein_Language_Model_Active_Learning/issues?state=all)

## Reproduction and remaining work

Run `bash verify.sh` with uv and Python 3.14 available. The command uses workspace-local temporary and dependency cache directories. With NumPy installed, `python3 -B analysis.py` regenerates the result and `python3 -B verify.py` checks it. The original archive and its licenses are retained under `sources/`. The verified receipt concerns one measured growth-fitness library. It includes neither biological validation nor human review.

The local worker had CPU inference available. The preceding pilot projected roughly 2.2 CPU hours for embedding alone and the standalone runner documents a 30-minute default worker timeout. This attempt made regeneration resumable. Eight CPU batches took 78.5 seconds and saved 124 rows. A second invocation reused all eight batch files byte for byte and added one batch, bringing the cache to 140 rows. The saved progress record lists each batch checksum. Each completed batch is written atomically with ordered IDs, and the resume recipe checks software and input fingerprints. A final matrix is emitted only when all 14,331 rows are finite. Completion of the full matrix and testing the greedy offset screen are pending. [Checkpoint revision](https://huggingface.co/api/models/facebook/esm2_t33_650M_UR50D/revision/08e4846e537177426273712802403f7ba8261b6c?blobs=true)

With the replay requirements available, the following starts bounded regeneration or resumes batches made under the same recipe. With an existing local copy of the pinned checkpoint, add `--model-dir MODEL_DIR`. Use a fresh resume directory when switching runtime or checkpoint location mode.

```sh
export HF_HOME="$PWD/runtime/huggingface"
export TMPDIR="$PWD/runtime"
mkdir -p "$TMPDIR"
python3 -B regenerate.py --device cpu --resume-dir batches --max-new-batches 96 --output embeddings.npz
```

After the complete matrix exists, screen candidate offsets in bounded intervals, then run each surviving offset against all ten greedy traces. The random geometry gate precedes the greedy screen, and the full greedy trace check precedes the indicator arm. A first-batch match only shortlists an offset. A failed offset sweep applies to the tested matrix and runtime.

```sh
python3 -B replay.py --embeddings embeddings.npz --screen-offsets 0 100 --output first-batch.json
python3 -B replay.py --embeddings embeddings.npz --offset OFFSET --output paired.json
```
