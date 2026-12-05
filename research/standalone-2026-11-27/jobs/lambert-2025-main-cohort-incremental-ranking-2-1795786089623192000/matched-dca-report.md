# Exploratory matched DCA-only comparison

The first review identified a feasible comparator for isolating SB’s contribution. We refit the same regularized logistic model using distance, log reference depth and the archived DCA score. The two-score arm adds only the archived SB score. Scaling and spline knots are fitted on outer training genotypes, with the same penalty and fractional training vote rule. Each test genotype, fold budget and fractional tie rule comes from the fixed main comparison.

Adding SB increased top-decile precision by at least five percentage points in 0 of nine folds and tied or lost in 6. In 4 folds the attainable precision left less than five points of headroom against the fitted DCA-only comparator. These exploratory results describe the selected measured libraries. The primary paired majority decision uses the original six references.

| Fold | Budget | DCA-only precision | Two-score precision | Gain (pp) | Headroom (pp) | DCA-only AP | Two-score AP |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| BPR | 135 | 81.48% | 78.52% | -2.96 | 18.52 | 0.8785 | 0.8681 |
| BPR-3D | 135 | 91.85% | 94.07% | +2.22 | 8.15 | 0.8756 | 0.8729 |
| DCA | 471 | 99.79% | 100.00% | +0.21 | 0.21 | 0.9507 | 0.9607 |
| DCA-SB | 419 | 100.00% | 100.00% | +0.00 | 0.00 | 0.9881 | 0.9888 |
| RDM | 167 | 89.22% | 85.63% | -3.59 | 10.78 | 0.9354 | 0.9161 |
| SB | 416 | 63.94% | 63.94% | +0.00 | 1.68 | 0.9332 | 0.9304 |
| SB-3D | 135 | 89.63% | 91.11% | +1.48 | 10.37 | 0.8353 | 0.8506 |
| VAE | 278 | 100.00% | 98.20% | -1.80 | 0.00 | 0.9405 | 0.9325 |
| profile | 180 | 95.00% | 94.44% | -0.56 | 5.00 | 0.9414 | 0.9557 |

The [primary report](report.md) gives the full comparison and dependence assumptions. The verification wrapper refits the DCA-only model and recalculates the table’s underlying metrics from archived assay votes.
