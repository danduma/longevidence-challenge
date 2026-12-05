# Which ranking improves top-decile review of the measured T37C libraries?

Among 23,334 exact genotypes in nine pre-existing T37C generator holdouts, the frozen-score model gained at least five percentage points at the fixed top-decile budget in 7/9 folds against matched distance and depth and 8/9 against 20-nearest labeled genotypes (median gains +6.12 and +44.33 points), and against both together in 7/9. It cleared all six references in 1/9 folds (median gain over the best reference +0.48 points). Attainable precision alone prevented a five-point gain over at least one reference in 3/9 folds. The paired majority decision across all references was indeterminate.

The unit is one exact genotype with an eligible pooled self-splicing measurement. The archive audit matched 23,487 generated T37C rows to assay counts and activity by assay ID and reconciled their exact sequences against the FASTA. Eight suffixed assay IDs in the database used the identical genotype of an unsuffixed FASTA entry. Their assay counts remained attached to the original assay ID. Genotype matching recovered deposited scores for all eight. Removing the 145 reference-ineligible rows leaves 23,342 rows for 23,334 genotypes, with 5,831.5 positive votes. There were 8,828 retained zero-selected and 4,244 retained one-to-four-selected rows, all negative, and no missing activities among eligible rows with ≥5 selected reads. The primary endpoint has one half vote. Both DCA temperatures share a fold. There are zero eligible genotypes with cross-fold membership. The 733 CHI rows contributed sequences to the distance panel only. The other 22,077 rows from alternate conditions were excluded.

## Primary fold results

Precision, prevalence and ceilings are percentages. Each comparator has full fold coverage. The last column is the score combination minus the best comparator in percentage points.

| Fold | N | Slots | Positive votes | Prevalence | Ceiling | Score combination | Base | Distance | Depth | DCA | SB | Neighbor | Gain vs best |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| BPR | 1344 | 135 | 156.0 | 11.61 | 100.00 | 78.52 | 65.93 | 69.19 | 20.74 | 82.96 | 18.52 | 29.50 | -4.44 |
| BPR-3D | 1348 | 135 | 231.0 | 17.14 | 100.00 | 94.07 | 84.44 | 90.07 | 25.93 | 91.11 | 22.22 | 46.85 | +2.96 |
| DCA | 4707 | 471 | 2110.0 | 44.83 | 100.00 | 100.00 | 86.84 | 91.36 | 53.50 | 94.69 | 56.48 | 74.63 | +5.31 |
| DCA-SB | 4190 | 419 | 1633.0 | 38.97 | 100.00 | 100.00 | 99.52 | 100.00 | 64.44 | 98.81 | 49.64 | 99.79 | +0.00 |
| RDM | 1670 | 167 | 186.5 | 11.17 | 100.00 | 85.63 | 61.08 | 87.43 | 40.12 | 89.82 | 65.27 | 14.29 | -4.19 |
| SB | 4156 | 416 | 273.0 | 6.57 | 65.62 | 63.94 | 58.17 | 63.12 | 24.04 | 63.46 | 0.00 | 36.75 | +0.48 |
| SB-3D | 1347 | 135 | 229.0 | 17.00 | 100.00 | 91.11 | 85.93 | 88.10 | 28.15 | 88.89 | 0.74 | 46.78 | +2.22 |
| VAE | 2773 | 278 | 818.0 | 29.50 | 100.00 | 98.20 | 92.09 | 93.45 | 43.53 | 90.29 | 66.91 | 67.00 | +4.75 |
| profile | 1799 | 180 | 195.0 | 10.84 | 100.00 | 94.44 | 95.56 | 94.00 | 22.22 | 95.00 | 63.33 | 28.70 | -1.11 |

For each paired contrast below, the cells give gain, ceiling headroom and the decision. Both quantities are in percentage points. C means ceiling-limited, I means indeterminate, S means supported, and B means the upper bound is below five. Pointwise and simultaneous intervals plus average precision for every comparator are in `results.json`.

| Fold | Base | Distance | Depth | DCA | SB | Neighbor |
| --- | --- | --- | --- | --- | --- | --- |
| BPR | +12.59 / 34.07 I | +9.33 / 30.81 I | +57.78 / 79.26 S | -4.44 / 17.04 I | +60.00 / 81.48 S | +49.01 / 70.50 S |
| BPR-3D | +9.63 / 15.56 I | +4.00 / 9.93 I | +68.15 / 74.07 S | +2.96 / 8.89 I | +71.85 / 77.78 S | +47.22 / 53.15 S |
| DCA | +13.16 / 13.16 I | +8.64 / 8.64 I | +46.50 / 46.50 I | +5.31 / 5.31 I | +43.52 / 43.52 I | +25.37 / 25.37 I |
| DCA-SB | +0.48 / 0.48 C | +0.00 / 0.00 C | +35.56 / 35.56 I | +1.19 / 1.19 C | +50.36 / 50.36 I | +0.21 / 0.21 C |
| RDM | +24.55 / 38.92 I | -1.80 / 12.57 I | +45.51 / 59.88 I | -4.19 / 10.18 I | +20.36 / 34.73 I | +71.34 / 85.71 I |
| SB | +5.77 / 7.45 I | +0.82 / 2.51 C | +39.90 / 41.59 S | +0.48 / 2.16 C | +63.94 / 65.62 S | +27.19 / 28.87 I |
| SB-3D | +5.19 / 14.07 I | +3.01 / 11.90 I | +62.96 / 71.85 I | +2.22 / 11.11 I | +90.37 / 99.26 S | +44.33 / 53.22 S |
| VAE | +6.12 / 7.91 I | +4.75 / 6.55 I | +54.68 / 56.47 I | +7.91 / 9.71 I | +31.29 / 33.09 I | +31.20 / 33.00 I |
| profile | -1.11 / 4.44 C | +0.44 / 6.00 I | +72.22 / 77.78 S | -0.56 / 5.00 I | +31.11 / 36.67 S | +65.74 / 71.30 S |

### Average precision

Values are percentages. Average precision integrates the complete ranking and can improve even where the fixed budget leaves little headroom.

| Fold | Score combination | Base | Distance | Depth | DCA | SB | Neighbor |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| BPR | 86.81 | 70.95 | 77.18 | 18.58 | 88.12 | 20.31 | 28.86 |
| BPR-3D | 87.29 | 80.35 | 83.96 | 27.06 | 86.73 | 22.17 | 45.88 |
| DCA | 96.07 | 78.20 | 81.61 | 48.61 | 84.80 | 56.48 | 73.75 |
| DCA-SB | 98.88 | 98.10 | 98.59 | 52.08 | 96.52 | 31.67 | 98.22 |
| RDM | 91.61 | 63.20 | 91.71 | 29.22 | 93.29 | 62.46 | 15.88 |
| SB | 93.04 | 74.39 | 87.46 | 18.95 | 92.30 | 3.41 | 34.72 |
| SB-3D | 85.06 | 76.39 | 79.58 | 25.71 | 82.45 | 9.28 | 43.58 |
| VAE | 93.25 | 85.73 | 84.84 | 43.79 | 85.31 | 50.68 | 65.48 |
| profile | 95.57 | 94.81 | 92.20 | 20.43 | 94.81 | 61.91 | 28.51 |

## Labeled-neighbor support across full test folds

Within each split, nearest distance and tied support refer to the closest labeled training distance. The neighborhood includes everyone at or inside the twentieth-neighbor distance. The last column counts queries for which the rule reaches outside five substitutions.

| Fold | Training split | Nearest distance min / median | Nearest tie count median | 20th distance median | Included median / max | Queries with <20 within five |
| --- | --- | ---: | ---: | ---: | ---: | ---: |
| BPR | primary | 2 / 42 | 2 | 44 | 38 / 120 | 1332 |
| BPR | related | 2 / 42 | 2 | 44 | 38 / 120 | 1332 |
| BPR-3D | primary | 3 / 41.5 | 1 | 44 | 36 / 96 | 1341 |
| BPR-3D | related | 3 / 42 | 1 | 44 | 36 / 103 | 1341 |
| DCA | primary | 1 / 18 | 1 | 21 | 28 / 99 | 4701 |
| DCA | related | 3 / 27 | 1 | 34 | 26 / 94 | 4707 |
| DCA-SB | primary | 1 / 27 | 1 | 33 | 24 / 100 | 4176 |
| DCA-SB | related | 5 / 34 | 1 | 45 | 23 / 87 | 4190 |
| RDM | primary | 2 / 29 | 2 | 31 | 40 / 250 | 1627 |
| RDM | related | 2 / 29 | 2 | 31 | 40 / 250 | 1627 |
| SB | primary | 3 / 69 | 1 | 72 | 33 / 161 | 4155 |
| SB | related | 4 / 69 | 1 | 72 | 33 / 161 | 4155 |
| SB-3D | primary | 3 / 41 | 1 | 43 | 35 / 97 | 1346 |
| SB-3D | related | 4 / 41 | 1 | 44 | 36 / 98 | 1346 |
| VAE | primary | 2 / 36 | 1 | 39 | 30 / 120 | 2687 |
| VAE | related | 2 / 36 | 1 | 39 | 30 / 120 | 2687 |
| profile | primary | 3 / 42 | 1 | 44 | 34 / 107 | 1799 |
| profile | related | 3 / 42 | 1 | 44 | 34 / 107 | 1799 |

## Sensitivities

Each cell gives the number of folds with a realized gain of five points or more and the median paired gain in points. The no-depth comparison uses only the matched sequence-distance reference. The related-training setting leaves the original test libraries in place. The two activity displacements are sensitivity thresholds around the archive cutoff. They leave the reference-read eligibility, selected-read minimum and review budget fixed.

| Scenario | Matched base | Neighbor | All available |
| --- | ---: | ---: | ---: |
| Fixed primary | 7/9, +6.12 | 8/9, +44.33 | 1/9, +0.48 |
| Related training excluded | 6/9, +6.67 | 8/9, +46.95 | 0/9, +0.21 |
| Matched without depth | 2/9, +1.53 | — | 2/9, +1.53 |
| Activity cutoff −3.06 | 5/9, +6.16 | 8/9, +45.20 | 1/9, +0.60 |
| Activity cutoff −2.46 | 7/9, +10.07 | 8/9, +39.47 | 2/9, +0.34 |
| Discordant vote 0 | 7/9, +6.12 | 8/9, +44.33 | 2/9, +0.48 |
| Discordant vote 1 | 7/9, +6.12 | 8/9, +44.33 | 2/9, +0.48 |

With reference depth removed, scores gained a median of 1.53 points against the matched distance reference. All seven ≥5-point gains against the primary matched baseline had their largest positive contribution in the ≥1,000-read band. This decomposition reflects which records each ranking placed within the budget.

### Depth-stratified contribution to the primary contrast

The three values per reference are additive percentage-point contributions from depth 5–99, 100–999 and ≥1000, respectively. The rankings and global review budget stay fixed. Selected precision and slot allocations within each band, with fold-specific denominators, are in `results.json`. A band with zero slots for a ranking has undefined selected precision.

| Fold | Gain vs base by depth | Gain vs neighbor by depth | Gain vs best by depth |
| --- | --- | --- | --- |
| BPR | +0.00 / -1.48 / +14.07 | +0.00 / +0.58 / +48.43 | +0.00 / -1.48 / -2.96 |
| BPR-3D | +0.00 / -0.74 / +10.37 | -0.23 / +1.29 / +46.16 | +0.00 / -0.74 / +3.70 |
| DCA | +0.00 / -2.97 / +16.14 | -0.12 / -1.71 / +27.20 | -0.21 / -2.12 / +7.64 |
| DCA-SB | +0.00 / +11.69 / -11.22 | -0.62 / -35.63 / +36.46 | -0.13 / -3.27 / +3.40 |
| RDM | +0.00 / -0.60 / +25.15 | +0.00 / +0.00 / +71.34 | +0.00 / -0.60 / -3.59 |
| SB | +0.00 / +0.00 / +5.77 | +0.00 / +1.24 / +25.95 | +0.00 / -0.48 / +0.96 |
| SB-3D | +0.00 / -1.48 / +6.67 | +0.00 / +1.46 / +42.88 | +0.00 / -1.48 / +3.70 |
| VAE | +0.00 / +0.00 / +6.12 | +0.00 / +0.00 / +31.20 | +0.00 / +0.00 / +4.75 |
| profile | +0.00 / -0.56 / -0.56 | +0.00 / -0.15 / +65.89 | +0.00 / -0.56 / -0.56 |

## Interpretation and limits

Reference depth is known for the already sequenced pre-reaction pool. It is involved in eligibility and the normalization used to define activity, and may be unavailable for a prospective sequence-only decision.

Test folds are genotype-disjoint. Clustering for paired uncertainty treats paths of ≤5-substitution links within a fold as dependent and holds trained rankings and budget weights fixed. The resulting intervals are approximate. The largest components in DCA and DCA-SB contain 1,583 of 4,707 and 1,231 of 4,190 genotypes, respectively. The Bonferroni divisor of 63 is conservative for the 54 primary contrasts. They do not model uncertainty in the assay, cross-fold training overlap or generator selection. The finite-library differences, headroom and budget are arithmetic properties of these measured records. The ranking applies to the selected T37C libraries. The assay endpoint is pooled self-splicing positivity.

The primary study compares activity across generative libraries, and Supplementary Fig. 7 gives marginal associations between deposited scores and activity. The 2022 neutral-network study compares nearest neighbors and logistic regression on a different ribozyme and split. The later feedback paper uses some of the Lambert assay evidence to refit models and tests new sequences. The fixed-test comparison asks which ranking to use on the same already measured genotype sets and budget. The pilot supplies the distance/depth comparison, and the added references alter the decision about how to interpret that gain. See [Lambert et al.](https://doi.org/10.1038/s41467-025-63151-5), [the frozen deposit](https://zenodo.org/records/16531362), [neutral-network study](https://pmc.ncbi.nlm.nih.gov/articles/PMC9385714/) and [experimental feedback](https://pmc.ncbi.nlm.nih.gov/articles/PMC12407104/).

The frozen recipe is in [prespec.md](prespec.md). Setup, licenses and download provenance are in [provenance.md](provenance.md). Run `sh verify-environment.sh` after setup.
