# Early enrichment predicts late counts after recalibration in the Gallionella CbbM screen

The 0–3.7-generation rate carried predictive information for the 8.6–10.1-generation interval in all seven complete continuous-light nitrogen channels. On variant–channel pairs with at least 50 reads at both interval starts, the constant-rate forecast beat no change in every channel. A common calibration using early change and starting depth reduced mean held-channel RMSE from 0.470 to 0.312 natural-log units. Variant-specific errors transferred strongly when barcodes were reused and much more weakly when barcode sets were disjoint. Use the pooled fitness label as a summary of the measured window. A forecast for a different window needs interval-specific calibration and an error estimate.

## Source and estimand

Hoffmann & Knave et al. inoculated cultivation channels from one preculture. Generation zero marks induction of native Rubisco suppression. The sample sheet identifies seven complete trajectories and an eighth ending at 3.7 generations. The assay's “WT” is the CbbM library base, which is two substitutions from native Gallionella CbbM. The published pipeline uses time-normalized AUC of log2 fold change, followed by weighting and scaling. The EDA already shows whole-window trajectories and discusses outlying barcode lineages. This forecast estimates two direct count-ratio changes and treats the original AUC as a distinct assay summary. [Paper](https://doi.org/10.1126/sciadv.aee9222) · [Pinned analysis](https://github.com/ute-hoffmann/CbbMLargeLibrary/blob/8b40abcc5ec4d9b31130bcd956f8711f765e323d/code/EDA.Rmd)

Sum barcode counts by released variant assignment in each sample. Compute the natural log of (variant reads + 0.5) / (WT reads + 0.5) at each time. Subtract the two early values and divide by 3.7 to obtain log enrichment per generation. Multiply by 1.5 for the constant-rate forecast. The target is the difference between the two late values. The intervals use four distinct sequencing samples per channel. The primary analysis includes all barcode assignments in the released count matrix because the paper's subsequent barcode list used a read-count screen across the 30 CL_N2 samples, which would allow outcome reads to influence barcode inclusion. The published barcode list is used as a retrospective sensitivity check by intersecting its IDs with the released count rows. [Count matrix](https://github.com/ute-hoffmann/CbbMLargeLibrary/blob/8b40abcc5ec4d9b31130bcd956f8711f765e323d/PacBio_code/input/all_counts.tsv) · [Sample sheet](https://github.com/ute-hoffmann/CbbMLargeLibrary/blob/8b40abcc5ec4d9b31130bcd956f8711f765e323d/input/samplesheet_1stCultiv_2ndCultiv.csv)

All fitted forecasts use six other channels. The common affine forecast regresses observed late change on the constant-rate forecast. The more flexible common forecast uses an intercept, early change, its square, log minimum starting depth, log late starting depth and the interaction of early change with log minimum starting depth. It uses depths available at the start of the forecasted interval. The same-variant mean of other channels' late changes is a strong alternative when late data exist for that variant. The residual-correction forecast adds the mean training residual for the same variant from at least two training channels. The quarter correction uses a fixed factor of 0.25 as a shrinkage sensitivity. Coverage and metrics are calculated per channel and then averaged equally across channels. No folds are selected by outcome.

## Prediction errors

| Predictor | Mean held-channel RMSE | Mean held-channel MAE |
|---|---:|---:|
| No change | 0.6013 | 0.4644 |
| Training mean late change across variants | 0.4853 | 0.3876 |
| Constant early rate | 0.4698 | 0.3533 |
| Common affine calibration | 0.3575 | 0.2555 |
| Common calibration with curvature and depth | 0.3121 | 0.2247 |

Affine calibration improved on constant rate in six channels, and the flexible calibration did so in all seven. Affine slopes were 2.26–2.35 with intercepts −0.118 to −0.079 log units at this cutoff. At 200 reads the affine fit lost to constant rate on average and only 35–62 pairs qualified per channel. The fitted slope is cohort- and model-dependent. A pseudocount of one or use of the published barcode list preserved the primary mean-RMSE ordering.

Flexible RMSE varied from 0.254 to 0.370 by channel. The fold-average 90th percentile of absolute error was 0.469 log units, corresponding to a factor of about 1.60 on the relative abundance change. This percentile is a descriptive held-out error scale for this screen. The median approximate count-only standard error of the uncalibrated forecast residual ranged from 0.139 to 0.153, using the sum of inverse pseudocount-adjusted read depths for both variant and WT at the four points with the early terms scaled by (1.5/3.7)². This metric assumes independent count sampling and does not capture biological or technical overdispersion. Channel error ranges and tail errors are reported instead of confidence intervals that would treat variant rows or overlapping folds as independent.

## Do remaining errors recur?

Across reused barcodes, held residuals correlated with same-variant training residual means at Pearson r = 0.425–0.595 across channels. In the matched cohort (9,959 variant–channel pairs), the full correction moved RMSE from 0.305 to 0.274. The stronger training-only same-variant late mean reached 0.256 and beat the flexible forecast in all seven matched folds. Forecasting the same variant in another channel is therefore easier when earlier channels already supply late-interval data for that variant.

For the split test, the parity of the first SHA-256 byte of each stable barcode ID fixes its half across channels. Each half uses its own WT barcodes and a 25-read minimum at each start. Train using one half in six channels and test the other half in the seventh, then switch directions. The split tests 2,430 and 2,428 matched pairs. Correlations remained positive in both directions across the seven folds (r = 0.040–0.303). The unshrunk correction worsened mean RMSE in both directions (0.374 to 0.399 and 0.347 to 0.390). The fixed quarter correction improved it slightly (0.374 to 0.371 and 0.347 to 0.345).

To compare on identical test rows, also require training support in the test barcode half. The 2,279 and 2,281 qualifying pairs produce the following comparison. Each correction uses the same common forecast and differs only in the barcode set supplying the residual history.

| Barcode half tested | Common forecast | Quarter correction, same barcodes | Quarter correction, disjoint barcodes |
|---|---:|---:|---:|
| Half 0 | 0.3709 | 0.3453 | 0.3679 |
| Half 1 | 0.3395 | 0.3298 | 0.3371 |

The paired disjoint correction improved RMSE in 5/7 and 4/7 channels. The same-barcode correction improved 7/7 and 6/7. The small disjoint gain is consistent with a weak recurring component. The split also lowers count precision, so the attenuation cannot be attributed entirely to barcode bias. Positive residual association can reflect shared assay effects, lineage composition or selection on measured starting abundance as well as genuine differences in growth dynamics.

## Depth and limits

At least one read was seen at generation zero in 14,790–14,896 non-WT variants per channel. Both starts had reads for 13,846–14,250 variants per channel (97,779 variant–channel pairs). The primary threshold retained 10,889 pairs, approximately 11% of those with positive counts at both starts. Of the retained pairs, 50 had fewer than 10 reads at one or both endpoints and none had a zero endpoint. At a threshold of 10 reads per start, 57,218 pairs qualified, including 18,263 with at least one endpoint below 10 and 422 with a zero endpoint. At that cutoff, the flexible forecast's mean RMSE was 0.498 and its fold-average 90th percentile absolute error was 0.781. Neither endpoint entered eligibility. Eligibility at 8.6 generations favors variants that remain measurable by then. Measurement error in the start also enters the response through its denominator.

These are seven held channels of one pooled cultivation with a shared preculture and sequencing workflow. The raw count mappings may include misassignments, and summing barcodes can weight a genotype toward its highest-count lineages. The experiment confounds elapsed time with induction, pool composition and any time-linked technical effects. The analysis evaluates forecasts of relative read enrichment within this batch. It cannot isolate changes in intrinsic growth rate, identify causal mechanisms or establish transfer to other growth conditions, batches or low-abundance variants.

## What is new here

Enrich2 already uses per-timepoint WT normalization and discusses nonlinear trajectories. DiMSum already models count error and replicate-level overdispersion. REBAR makes the strongest prior case against interpreting reproducible count residuals as growth and shows that time trends in library processing can confound inferred slopes. Specialist Enrich2 discussions checked via the issue tracker concern counts and scoring conventions. The Hoffmann repository returned no issues at retrieval. Searches of Biostars, SEQanswers and longevity forums did not surface an equivalent split-window forecast in this assay. These searches bound the novelty check. [Enrich2](https://doi.org/10.1186/s13059-017-1272-5) · [DiMSum](https://doi.org/10.1186/s13059-020-02091-3) · [REBAR](https://doi.org/10.1093/molbev/msae152) · [Enrich2 issue #77](https://github.com/FowlerLab/Enrich2/issues/77)

The coordinator's accepted Hoffmann studies use full-window scores to test hit reproducibility and genotype-by-background sign reversals. The new comparison forecasts late read change from four endpoints with no shared sequencing sample between intervals, holds out channels, tests a stronger history-based baseline and measures how much error correction carries across disjoint barcode sets on the same test rows.

## Reproduce

Run `python3 analysis.py` to regenerate `results.json` and `python3 verify.py` to independently reconstruct the main and split estimates. Both use the standard library. The verifier checks pinned input hashes, channel mapping, coverage, regression forecasts, residual correlations, RMSE, MAE and error quantiles with an independent orthogonal least-squares solver. The sensitivity outputs can be regenerated with the analysis script. Original attribution and snapshot scope are recorded in `submission.json` and `sources/ATTRIBUTION.md`.
