# Does ESM2 improve Rubisco ranking beyond an RbcL tree?

**The full angiosperm replay found a specificity loss and a KC gain over the tree-only fit. The KC gain was concentrated in Kubien 2008 and was smaller than the gain from adding trimer counts.** This is a retrospective prediction result for the released Table 3 benchmark and the tested kernels.

## Matched holdouts

The prior matched-study replay compared standalone ESM2 and trimer predictors across 16 publications. This analysis retains its release eligibility, publication ID normalization, and full original enzyme exclusion set for each publication. Components join conspecific names, identical accessions or exact released RbcL sequences transitively. Training excludes the test publication, its reference aliases and blocked enzyme components before recomputing each log₁₀ median label from eligible Flamholz S1 measurements. Training and test rows must map to an angiosperm lineage in the released sequence metadata and cached UniProt taxonomy (taxon 3398). The merged Panicum milioides ID was resolved before classification. The known P. dilatatum grass assay is mapped to a moss in the released FASTA and is excluded by the lineage filter. The CGA009 repair concerns a bacterium outside the subset.

Of 207 archive rows keyed by distinct species strings, 167 map to angiosperms and give 131 unique sequence tips. Eight publications have jointly measurable, jointly untied pairs after subsetting. Each method scores the same pairs and uses the same per-endpoint training rows. Concordance gives half credit to prediction ties, assessed after rounding fitted log scores to 10 decimals. Publication averages weight each scored publication equally. Pair averages give each eligible pair equal weight. Orr contributes 2,012 of 2,341 pairs (86.0%). Omitting Orr from scoring leaves the other publications' previously trained predictions in place. [Version 3 release](https://doi.org/10.5281/zenodo.19546367) · [Flamholz et al.](https://doi.org/10.1021/acs.biochem.9b00237) · [Orr et al.](https://doi.org/10.1104/pp.16.00750)

## Predictors

Neighbor joining uses amino-acid mismatch fractions over jointly aligned residues, with pairwise global BLOSUM62 alignment and gap penalties of −11 to open and −1 to extend. Exact duplicates share a tip. Eighteen negative NJ edges were clipped to zero in the full tree. The tree uses released sequences, including the sequences of held-out rows, with no kinetic measurements. Its exponential covariance is exp(−patristic distance / bandwidth). The bandwidth grid is 0.1, 0.3, 1 and 3 times the median positive training patristic distance in each fit.

The nested tree-plus-ESM2 and tree-plus-trimer models use the same tree kernel and solver. They add a kernel with relative weight 0, 0.1, 0.3, 1 or 3, then divide the sum by one plus that weight. The ESM2 kernel is linear with training-only centering and coordinate scaling, normalized to mean training diagonal 1. It uses the inherited reproduction's t12 final-layer residue means. The Young paper describes t33. The trimer kernel uses unit-normalized contiguous trimer counts with no fitted feature weights. All ridge fits center the training log response and tune the diagonal penalty over 0.001, 0.01, 0.1, 1, 10 and 100. The inherited trimer cosine nearest-neighbor control tunes k over 1, 3, 5, 10 and 20. Four training-only inner folds keep enzyme components intact. Tuning maximizes mean inner concordance across folds, breaking exact score ties in the tree models toward smaller added-kernel weight and then grid order. [Young et al.](https://www.mdpi.com/3042-6723/1/2/7) · [FAIR ESM](https://github.com/facebookresearch/esm)

## Primary comparison

Each cell gives equal-publication concordance / pair-weighted concordance.

| Model | Specificity, all | Specificity, omit Orr | KC, all | KC, omit Orr |
|---|---:|---:|---:|---:|
| Tree | .546 / .408 | .570 / .590 | .590 / .607 | .587 / .587 |
| Tree + ESM2 | .486 / .383 | .505 / .574 | .645 / .617 | .648 / .605 |
| Tree + trimer | .583 / .441 | .608 / .669 | .656 / .652 | .657 / .660 |
| Trimer ridge | .604 / .460 | .630 / .678 | .643 / .651 | .641 / .650 |
| Trimer nearest neighbors | .501 / .414 | .517 / .582 | .633 / .665 | .626 / .555 |

| Held-out publication | Joint pairs | Specificity gain, ESM2 over tree | KC gain, ESM2 over tree |
|---|---:|---:|---:|
| Jordan 1983 | 6 | −.333 | +.167 |
| Zhu 1998 | 3 | .000 | .000 |
| Kubien 2008 | 43 | .000 | +.512 |
| Galmés 2014a | 82 | .000 | .000 |
| Prins 2016 | 34 | −.147 | −.088 |
| Hermida-Carrera 2016 | 86 | .000 | −.163 |
| Orr 2016 | 2,012 | −.026 | +.008 |
| Sharwood 2016 | 75 | +.027 | .000 |

The equal-publication specificity change is −.060 across all eight and −.065 across the seven excluding Orr. KC changes by +.054 and +.061, respectively, with gains in three of eight publications, three ties and two declines. Omitting Kubien alone changes the KC gain to −.011. For KC, the additive trimer control scores higher than tree + ESM2 under both weightings with and without Orr. These model differences describe the retrospective panel. The papers share enzymes and training data, and pair comparisons share enzymes within each paper.

## Sensitivity to short released sequences

The shortest nominal angiosperm sequence has 16 residues. As an exploratory sensitivity, require at least 440 residues in both training and test, rebuild the tree and retune every model. This retains 153 rows and 117 tips. The same eight publications contribute 2,104 pairs, including 270 outside Orr. The cutoff changes the tree, training features and labels available to fit, and scored pairs together.

| Model | Specificity, all | Specificity, omit Orr | KC, all | KC, omit Orr |
|---|---:|---:|---:|---:|
| Tree | .405 / .352 | .417 / .574 | .503 / .582 | .491 / .585 |
| Tree + ESM2 | .421 / .398 | .429 / .615 | .682 / .599 | .695 / .663 |
| Tree + trimer | .499 / .437 | .512 / .667 | .663 / .585 | .675 / .611 |
| Trimer ridge | .639 / .510 | .661 / .670 | .638 / .650 | .636 / .622 |
| Trimer nearest neighbors | .577 / .435 | .600 / .581 | .647 / .691 | .638 / .554 |

With this restriction the equal-publication ESM2 gain is +.016 for specificity and +.179 for KC (+.012 and +.204 with Orr omitted). The restricted KC gain stays positive under every single-publication scoring omission. Tree + ESM2 leads the restricted KC equal-publication averages and the pair average excluding Orr. Trimer nearest neighbors leads the full restricted KC pair average. For specificity, trimer ridge leads under both weighting schemes in each cohort. For KC, the strongest method depends on sequence eligibility and the target weighting. A fixed-row comparison across alternative trees would help distinguish a tree-construction effect from a change in the training and test cohorts.

## Closest prior work and scope

Bouvier et al. estimated phylogenetic signal and corrected kinetic-trait correlations using maximum-likelihood nucleotide RbcL trees. Their causal interpretation prompted a published critique and reply about sampling, the RbcL tree and measurement variability. Bouvier et al. later related the extent of RbcL evolution to kinetic traits. Iqbal et al. compared plant RbcL Gaussian-process encodings and nearest-neighbor controls under sequence-relatedness holdouts. The ResearchGate assay discussion addresses measurement choices, including NADH-linked assays. The surviving increment is a nested, additive ESM2-versus-tree comparison on the same study-and-enzyme-held-out rows, with the analogous trimer addition and study influence checks. Its result concerns model choice under these evaluation rules. The tree is an approximate protein gene tree with potentially short or mispaired inputs, and an additive kernel can recapture relatedness that this tree fit misses. [Bouvier et al. 2021](https://doi.org/10.1093/molbev/msab079) · [Tcherkez and Farquhar](https://pubmed.ncbi.nlm.nih.gov/34749030/) · [Bouvier and Kelly](https://pubmed.ncbi.nlm.nih.gov/37392528/) · [Bouvier et al. 2024](https://pmc.ncbi.nlm.nih.gov/articles/PMC10945770/) · [Iqbal et al.](https://doi.org/10.1093/jxb/erac368) · [ResearchGate assay discussion](https://www.researchgate.net/post/Is-there-any-protocol-to-measure-activity-of-RuBisCO-without-involving-radioactivity-Non-radioactive-assay-method)

## Reproduction

The source snapshots are cached locally with hashes. The Zenodo MIT code and CC BY 4.0 original assets retain their notices. Third-party snapshots retain original attribution and terms. The embedding cache is inherited and verification starts from that cache. No checkpoint weights are included. Use Python 3.15 with job-local dependencies. For example:

```sh
UV_CACHE_DIR="$PWD/.uv-cache" uv venv .venv --python 3.15
UV_CACHE_DIR="$PWD/.uv-cache" uv pip install -r requirements.txt
sh verify-environment.sh
```

The check reconstructs the trees, computes patristic distances by summing edge cuts, retunes and refits with direct linear solves, explicitly enumerates eligible pairs and checks the stored predictions, publication gains, summaries and leave-one-publication scoring omissions. To regenerate the result files, use `.venv/bin/python -B analysis.py`.
