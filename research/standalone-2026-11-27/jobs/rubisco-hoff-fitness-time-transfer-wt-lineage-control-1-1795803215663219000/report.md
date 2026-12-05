# Interval transfer among CbbM base barcodes

This negative-control receipt belongs to the existing `rubisco-hoff-fitness-time-transfer` investigation and adds zero independent investigations. Among barcode pools assigned to the same CbbM base, the early-to-late rate difference had a depth-standardized RMS scale of **0.155 natural-log units per generation** (mean of held-fold RMS values). Flexible-model residuals recurred across channels when the barcode pool was reused (mean Pearson **r = 0.315**). Randomly paired disjoint pools had mean **r = 0.066** and essentially zero average gain from residual correction. On the same supported depth bands, mutant pools had mean **r = 0.297** with reused barcodes and **r = 0.047** with disjoint barcodes.

## Design

The pinned count file assigns 5,990 rows to WT. The authors' notebook defines this label as the library base, two substitutions from the native Gallionella CbbM sequence. Seven constant-light nitrogen channels have all four endpoints and share a preculture. The interval endpoint measures relative read enrichment. The paper reports a separate, full-window AUC-derived fitness score. [Paper](https://doi.org/10.1126/sciadv.aee9222) · [Analysis notebook](https://github.com/ute-hoffmann/CbbMLargeLibrary/blob/8b40abcc5ec4d9b31130bcd956f8711f765e323d/code/EDA.Rmd)

For each of 32 deterministic hash partitions, assign WT barcodes to two arms. Reserve roughly one quarter of each arm's rows as its WT denominator. Assign the remaining rows to 16 pools per arm. Match disjoint pools by their hash-assigned pool number. The number has no biological meaning. Sixteen pools give an expected average of roughly 62 generation-zero reads per pool over the complete channels, from approximately 2,631 starting WT reads per channel before the barcode split and reference reservation. The exploratory pool count was reduced from 32 after an eligibility check showed a median of only two paired WT test pools per fold at that setting. The original mutant comparator uses the parent's fixed barcode halves and their respective WT denominators.

For each arm and channel holdout, compute WT-relative natural-log ratios after adding 0.5 to each pooled count. Multiply the 0–3.7-generation change by 1.5/3.7 to forecast the 8.6–10.1 change under a constant rate. Each scored pool requires at least 25 reads at both starts and at least two other eligible channels of history for each arm. Fit the parent's flexible model in the opposite arm's six training channels and apply it to the held channel. Compare the same test rows throughout. The residual history comes either from the test arm's pools in other channels or from the opposite arm. The latter history uses in-sample residuals of the common model, as in the parent benchmark.

Stratify eligible test rows by both starting depths (25–49, 50–99, 100–199, 200+ reads). In each fold and partition, weight the WT rows so that their two-dimensional depth-band distribution equals the mutant distribution on their shared support. Summarize all 448 arm–channel–partition records equally. The median WT test set has eight pools (range 3–13). The shared depth bands retain an average 42.4% of the mutant pairs eligible for both histories. Held-channel starting counts enter eligibility and weighting. Held-channel endpoint counts enter scoring only.

## Forecast errors on shared depth bands

Mean held-fold RMSE, natural-log units over the late interval.

| Forecast | WT pools | Mutant pools |
|---|---:|---:|
| No WT-relative change | 0.2145 | 0.3602 |
| Constant early rate | 0.2321 | 0.3296 |
| Starting depth only | 0.2374 | 0.2998 |
| Flexible calibration | 0.2532 | 0.2963 |
| Flexible plus quarter residual, reused barcodes | 0.2289 | 0.2810 |
| Flexible plus quarter residual, disjoint barcodes | 0.2531 | 0.2976 |
| Reused-barcode late mean | 0.1944 | 0.2254 |
| Disjoint-barcode late mean | 0.2638 | 0.3431 |

Dividing the constant-rate errors by 1.5 puts the apparent rate-change scale at 0.155 per generation for WT and 0.220 for mutants. The reused-barcode late mean is the strongest tested comparator in both groups. With disjoint history, zero change is strongest for WT and flexible calibration is strongest for the supported mutant rows among the tested forecasts. Partition means of WT correlation span −0.058 to 0.677 for reused barcodes and −0.489 to 0.496 for disjoint barcodes. The 32 partitions reuse one count matrix and provide a sensitivity check on pool construction. They supply no independent replication or sampling confidence interval.

The WT label holds the assigned protein fixed while barcode lineages, cellular state, library processing and sequencing can differ. The control shows that comparable cross-channel recurrence can arise with a fixed assigned protein. Depth bands balance starting counts coarsely, while endpoint depths, barcode concentration within a pool, reference depths and biological histories can still differ. Random WT pairings lack the variant-specific shared features of the genuine mutant pairs. Consequently, the disjoint WT statistic gives a reference for random pooling and matching in this batch. It cannot bound systematic cross-barcode bias or quantify a protein-specific component. The assay's shared preculture and released assignments also limit causal and cross-batch interpretation.

## Prior work and verification

REBAR explicitly proposes genetically identical strains with different barcodes as equal-fitness controls and demonstrates that temporal barcode-processing bias can masquerade as fitness. Hoffmann's notebook already inspects barcode count heterogeneity. The specialist Enrich2 tracker discusses count inputs and the 0.5 pseudocount. Searches of Biostars and SEQanswers did not surface an equivalent control for these particular intervals. The surviving increment is the matched, quantitative within-batch control attached to the parent forecast investigation. The ledger's top-hit repeatability and sign-reversal investigations use full-window endpoints. [REBAR](https://doi.org/10.1093/molbev/msae152) · [Enrich2 issue 75](https://github.com/FowlerLab/Enrich2/issues/75) · [Enrich2 issue 77](https://github.com/FowlerLab/Enrich2/issues/77)

Run `python3 analysis.py` to regenerate the records and `python3 verify.py` to reconstruct them from pinned local inputs. The independent verifier reads the named columns, reconstructs assignments and count conservation, uses orthogonal least squares, then independently computes depth-weighted metrics and asserts agreement across all holdouts. Both scripts use the standard library.
