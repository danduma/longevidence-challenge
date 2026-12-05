# Do ESM2 gains survive a change of Rubisco tree?

On the same 2,341 enzyme pairs from eight publications, a maximum-likelihood RbcL backbone with placed fragments preserved the equal-publication ESM2 gain for KC and the loss for specificity. The KC gain increased from 0.054 to 0.108 concordance and stayed positive when Kubien 2008 was omitted from scoring. Trimer nearest neighbors still led on KC when each pair received equal weight. This is a computational validation receipt for the existing Table 3 relatedness and baselines investigation, with zero additional investigation count.

## Cohort and placement

The earlier comparison changed both the tree and row eligibility at a 440-residue cutoff. Here the full angiosperm cohort from the earlier neighbor-joining analysis is locked before model fitting. The lock has 167 released rows, 131 distinct sequence tips, eight publication holdouts, both sets of training labels, the original jointly untied test-pair indices, and a digest of the inherited ESM2 feature matrix. Publication aliases and transitive enzyme groups based on conspecific strings, exact sequence and accession remain in the exclusion rule. Holdout labels and training medians come from the same published Flamholz S1 data. The inherited vectors are ESM2-t12 final-layer residue means. Young et al. describe t33 for their published benchmark. [Version 3 release](https://doi.org/10.5281/zenodo.19546367) · [Young et al.](https://www.mdpi.com/3042-6723/1/2/7) · [Flamholz S1](https://raw.githubusercontent.com/flamholz/rubisco/e7441ec736b0a862205dcc0df025176f12f8dc7d/data/DatasetS1_SourceRubiscoKinetics.csv)

The 117 distinct released amino-acid sequences of at least 440 residues form the backbone. MAFFT 7.526 global-pair iterative alignment gives 493 columns. IQ-TREE 3.1.4 searches the backbone under the empirical LG model with uniform rates, one thread and seed 1701. Its best reported log likelihood is −5956.9421. MAFFT adds the 14 shorter sequences with the reference alignment fixed. Placement scores use only canonical residues in each aligned query. For each of 231 edges, a fixed-grid conditional likelihood search compares nine split fractions including endpoints and 61 pendant lengths from 0.000001 to 3 substitutions per site. It conditions on the observed reference residues, using the same LG rate matrix as IQ-TREE. The highest likelihood candidate after rounding to 10 decimals wins, with ties resolved by edge and grid order. Fragments are scored independently and then grafted, preserving all backbone distances. This procedure uses the fixed-tree placement principle exemplified by EPA-ng, with our own exhaustive grid. [MAFFT fragment alignment](https://mafft.cbrc.jp/alignment/software/addsequences.html) · [IQ-TREE LG code](https://github.com/iqtree/iqtree3/blob/v3.1.4/model/modelprotein.cpp) · [Barbera et al.](https://doi.org/10.1093/sysbio/syy054)

The largest edge weight is the best likelihood divided by the sum of the best likelihoods across edges. It is a relative fit diagnostic. Neighboring edges can share the same best insertion point, so the table also gives the weighted 95th percentile of backbone distance from the winning point to the best point on each edge. The two shortest queries show both diffuse weights and wide spatial spread. Capsicum annuum contributes 12 scored pairs in Hermida-Carrera 2016 and Mercurialis annua contributes 64 in Orr 2016. Each enters training in seven of eight holdouts. Barbera's discussion in the RAxML user group independently identifies short sequences as a limit on placement resolution. [RAxML user group](https://groups.google.com/g/raxml/c/UqWNTTMNCHU)

| Tip | Aligned residues | Largest edge weight | Edges for 95% of weight | 95% radius, substitutions/site |
|---|---:|---:|---:|---:|
| 4 | 421 | .091 | 11 | .0028 |
| 15 | 184 | .653 | 4 | .0211 |
| 23 | 16 | .005 | 175 | .1497 |
| 41 | 428 | .758 | 2 | .0105 |
| 68 | 422 | .256 | 4 | .0069 |
| 71 | 432 | .614 | 2 | .0044 |
| 74 | 439 | .109 | 10 | .0128 |
| 76 | 219 | .800 | 3 | .0048 |
| 79 | 54 | .009 | 108 | .1185 |
| 91 | 430 | .393 | 3 | .0022 |
| 103 | 186 | .834 | 4 | .0151 |
| 111 | 425 | .999 | 1 | .0000 |
| 115 | 430 | 1.000 | 1 | .0000 |
| 129 | 230 | 1.000 | 1 | .0000 |

## Fixed-row comparison

The original tree uses neighbor joining on jointly aligned mismatch fractions with negative branches clipped. The NJ and placed ML trees share 46 positive-length nontrivial bipartitions out of 128 and 126, respectively. Their topology and patristic distances both change. Predictors use the same exponential tree covariance, identical grid and four training-only grouped inner folds. The kernel bandwidth uses the median positive training distance as its unit. Added kernels use either a standardized linear ESM2 kernel or normalized trimer counts. Relative weight zero is available in the additive fits. Standalone trimer ridge and trimer cosine nearest neighbors run under the same eligibility and inner folds. Concordance counts predicted ties as half a win. Specificity is labeled S and the CO₂ Michaelis constant is labeled KC.

Each cell gives equal-publication / equal-pair concordance. Orr accounts for 2,012 pairs. Omissions change scoring only.

| Model | S, NJ | S, ML | KC, NJ | KC, ML |
|---|---:|---:|---:|---:|
| Tree | .546 / .408 | .511 / .388 | .590 / .607 | .553 / .630 |
| Tree + ESM2 | .486 / .383 | .457 / .401 | .645 / .617 | .661 / .639 |
| Tree + trimer | .583 / .441 | .554 / .436 | .656 / .652 | .646 / .635 |
| Trimer ridge | .604 / .460 | .604 / .460 | .643 / .651 | .643 / .651 |
| Trimer neighbors | .501 / .414 | .501 / .414 | .633 / .665 | .633 / .665 |

| ESM2 gain over tree | S, NJ | S, ML | KC, NJ | KC, ML |
|---|---:|---:|---:|---:|
| Equal-publication, all | −.060 | −.054 | +.054 | +.108 |
| Equal-publication, omit Orr | −.065 | −.062 | +.061 | +.123 |
| Equal-publication, omit Kubien | −.069 | −.062 | −.011 | +.050 |
| Equal-pair, all | −.025 | +.014 | +.009 | +.009 |

With the ML tree, KC tree + ESM2 leads the equal-publication scores (.661 vs .646 for tree + trimer) and remains positive relative to tree alone under every single-publication scoring omission. The largest publication-specific gain is still Kubien's +.512. The larger average increment accompanies a reduction in the tree-only score from .590 to .553 and an increase in the combined score from .645 to .661. Equal-pair KC favors the cheaper trimer-neighbor predictor across all publications. With Orr omitted, trimer ridge leads the KC pair average at .651, ahead of ML tree + trimer at .614 and ML tree + ESM2 at .588. Trimer ridge also leads specificity under both weightings on each tree. The practical reading depends on whether a future evaluation weights publications or pairs equally.

## Prior work and interpretation

Bouvier et al. used maximum-likelihood nucleotide RbcL trees for phylogenetic trait signal and corrections, including a tree based on nucleotides at synonymous positions. The critique and authors' reply discuss sampling, tree interpretation and assay variability. Iqbal et al. used relatedness-aware Rubisco prediction and nearest-neighbor comparisons. The release code and published Table 3 establish the original prediction benchmark. The immediate predecessor tested ESM2 and trimer additions on two length-defined cohorts and could not separate tree construction from cohort selection. This replay separates that cohort change from the choice between two tree-building protocols. [Bouvier et al.](https://doi.org/10.1093/molbev/msab079) · [Tcherkez and Farquhar](https://pubmed.ncbi.nlm.nih.gov/34749030/) · [Bouvier and Kelly](https://pubmed.ncbi.nlm.nih.gov/37392528/) · [Iqbal et al.](https://doi.org/10.1093/jxb/erac368)

This comparison applies to one retrospective angiosperm gene panel. Backbone inference and fragment placement use released sequences, including unlabeled holdout features. The comparison changes alignment, substitution scale, topology and branch lengths together. The homogeneous LG fit and the single winning graft for each fragment leave model and placement uncertainty. The likelihood weights are conditional on the specified alignment and grid. Near-identical alternatives can redistribute weight. The result gives no causal decomposition of tree effects, and the eight publications share enzymes and training information. The stronger KC result under equal-publication scoring does not establish generalization to new studies.

## Reproduction

The included reference alignment, placed-fragment alignment and IQ-TREE output allow verification with Python 3.15 and the pinned packages. Attribution for released inputs is in `sources/LICENSE`, `sources/LICENSE_DATA` and `sources/THIRD_PARTY_NOTICES.md`. IQ-TREE and EPA-ng snapshots retain their own license notices.

```sh
UV_CACHE_DIR="$PWD/.uv-cache" uv venv .venv --python 3.15
UV_CACHE_DIR="$PWD/.uv-cache" uv pip install --python .venv/bin/python -r requirements.txt
sh verify-environment.sh
```

The wrapper rebuilds the cohort, recomputes placements, independently checks conditional likelihoods by ordinary whole-tree pruning, checks preservation of backbone distances, then refits both model families with direct solves and explicitly enumerates paired outcomes. It checks results, selected settings, per-publication predictions, aggregation and study omissions. Starting from cached alignments and the inferred backbone makes the exact verifier independent of native phylogeny binaries. For a full rebuild, run `sh build-tree.sh` with MAFFT 7.526 and IQ-TREE 3.1.4 on PATH or supplied as absolute `MAFFT` and `IQTREE` executable paths, then `.venv/bin/python -B analysis.py`. The producer and verifier start from cached ESM2 features.

A second MAFFT and IQ-TREE run in a separate job-local directory produced byte-identical alignments and backbone Newick on the same platform.
