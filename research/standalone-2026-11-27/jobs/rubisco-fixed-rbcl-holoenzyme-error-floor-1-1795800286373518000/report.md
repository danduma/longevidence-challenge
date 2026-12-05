# Fixed-RbcL limits on Rubisco affinity and specificity prediction

The largest measured-mean floor was **0.231 log10 units** for oxygen-free CO₂ affinity in the engineered *Chlamydomonas* Penta background. A single RbcL-only prediction must miss at least one of the two measured means by a factor of **1.70** or more. That floor is 96% of the archived Table 3 affinity RMSE and exceeds 84% of its individual absolute errors. The preparation-level 95% interval spans the benchmark RMSE. The Arabidopsis affinity floor was smaller, and every specificity floor based on the published means was below the archived median absolute specificity error. [Spreitzer et al., Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC1287997/) · [Atkinson et al., Table 1](https://doi.org/10.1111/nph.14414) · [Table 3 archive](https://doi.org/10.5281/zenodo.19546367)

## Estimand and uncertainty

For endpoint means (x,y>0), the optimal single prediction is their geometric mean. Its two absolute log10 residuals are equal. The triangle inequality guarantees that any common prediction has maximum absolute residual at least half the separation in log10 space. The same optimum and value hold for RMSE when computed on just those two equally weighted means. This gives an oracle comparator with access to both labels, stronger than any trained common-output method could guarantee. The benchmark RMSE uses many different observations and provides an error scale for comparison.

The one-spread sensitivity range maps both mean ± reported spread intervals into log space and finds the minimum and maximum possible half-gap, including zero when they overlap. For biological SD with three preparations per group, an additional pointwise 95% interval uses two marginal 97.5% Student intervals (df 2) and Bonferroni coverage for the pair. This assumes independent approximately normal replicate values within each group and allows arbitrary dependence between the group means. The small sample makes those intervals wide. They cover individual pairs, with no simultaneous coverage claim for selection across pairs. Atkinson specificity has only technical SD, so its one-spread range tracks assay repeatability. Growth values use reported SE, and the one-SE ranges are sensitivity ranges.

## Atkinson Table 1

All six entries share the expected Col-0 chloroplast RbcL (ATCG00490) by the reported parental background and nuclear rbcS interventions. Individual preparation RbcL sequences were unreported. The double mutants disrupt different B-family loci alongside rbcS1A. The three transgenic classes share the 1a3b background and express native 1A, helix-modified 1A, or algal S2. Algal S2 contributes about 40% of the S2_Cr small-subunit pool and modified 1A about 70% of the 1A_AtMOD pool. The assayed extracts can contain mixed holoenzymes. Affinities were measured at 25 °C by radiometric carboxylation at 0% and 21% oxygen. Specificity was measured at 25 °C on genotype-purified enzyme with wheat-standard normalization. Each endpoint has 15 pair comparisons, which share rows.

| Endpoint | Pair with largest measured-mean floor | Floor | One-spread range | Pairwise 95% |
|---|---|---:|---:|---:|
| Oxygen-free KC | 1a2b vs 1A_AtMOD | 0.04378 | 0.00206–0.08717 | 0–0.21546 |
| KC in air | 1a3b vs 1A_AtMOD | 0.03883 | 0.01828–0.05890 | 0–0.10920 |
| Specificity | 1a3b vs S2_Cr | 0.02007 | 0.01398–0.02610 | Unavailable at preparation level |

The shared-background contrast emphasized by the authors, 1A_AtMOD versus S2_Cr, gives floors of 0.03921 for oxygen-free KC, 0.00908 for KC in air, and 0.01179 for specificity. No mean comparison for air affinity uses the benchmark KC denominator. [Atkinson et al.](https://doi.org/10.1111/nph.14414)

## Chlamydomonas Table 2

WT and ABSO share native RbcL by construct design. Penta and Penta/ABSO share the engineered pentamutant RbcL, which was confirmed in the crossed progeny by sequencing. Penta retains the native small-subunit background and Penta/ABSO carries the chimeric ABSO small subunit. The nuclear cross and replacement also change small-subunit gene context. The Triple has no matched small-subunit contrast. Table 2 uses dark-grown 25 °C cultures, purified enzyme, radiometric kinetics and 25 °C specificity measurements. The reported intrinsic KC and Ω correspond to benchmark KC and S by endpoint definition. The independent Table 3 series in the same paper lacks the Penta control and is excluded.

| Pair | Endpoint | Means | Floor | One-SD range | Pairwise 95% |
|---|---|---:|---:|---:|---:|
| WT vs ABSO | Oxygen-free KC | 39 vs 27 µM | 0.07985 | 0.03842–0.12553 | 0–0.28078 |
| Penta vs Penta/ABSO | Oxygen-free KC | 84 vs 29 µM | 0.23094 | 0.17401–0.29626 | 0.04633–0.57397 |
| WT vs ABSO | Specificity | 60 vs 61 | 0.00359 | 0–0.01077 | 0–0.02935 |
| Penta vs Penta/ABSO | Specificity | 61 vs 67 | 0.02037 | 0.01010–0.03083 | 0–0.05882 |

The strongest floor comes from an engineered background. WT versus ABSO supplies a native-RbcL check and reaches one-third of the archived affinity RMSE at the point estimate. [Spreitzer et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC1287997/)

## Growth-temperature check

The three growth conditions in Cavanagh et al. Table 2 have a common assay temperature of 25 °C. The 10 vs 30 °C growth comparison has the largest half-gaps, 0.00749 for KC (one-SE range 0–0.03008) and 0.00823 for specificity (0.00303–0.01344). The reported 26% higher KC in cold-grown plants when assayed at 35 °C implies a larger approximate half-gap of 0.050 log10 units, illustrating why assay temperature must be held fixed within each comparison. Growth temperature changed multiple plant traits including Rubisco abundance. The later reconstituted Arabidopsis study offers mechanistic corroboration for small-subunit effects, but its affinity endpoint is RuBP. [Growth temperature study](https://doi.org/10.1093/jxb/erac379) · [Holoenzyme acclimation study](https://pmc.ncbi.nlm.nih.gov/articles/PMC13099605/)

## Benchmark and implication

Version 3’s nested CV summary reproduces the paper’s rounded Spearman values (0.605 for KC and 0.753 for S). The matching prediction exports and fitting code give pooled log10 RMSEs of 0.23953 and 0.13495, respectively. The median absolute errors are 0.10673 and 0.02288. This archive uses species-level wild-type labels, aggregates them by median, and has no assay-temperature or pH restriction in these outputs. The reported floors establish a limitation on distinguishing preparations at fixed input and suggest adding a separate fixed-RbcL evaluation for a composition-aware affinity model. The two panels give no estimate of how much pooled wild-type benchmark error would disappear with composition data. The specificity point estimates give little basis for prioritizing specificity on the RMSE comparison. [Published Table 3](https://www.mdpi.com/3042-6723/1/2/7) · [Version 3 archive](https://doi.org/10.5281/zenodo.19546367)

The source experiments, review, specialist Plantae discussion of Lin et al., and benchmark caption already establish or discuss small-subunit effects. The new result is the matched-pair minimax calibration to the released prediction errors, including its endpoint and background dependence. The reassessment and ledger address other issues such as changing the RbcL input, grouped splits, and assay transfer. The release issue snapshot tracks repository and reproduction work. No exact predecessor for this pair-level calibration was found in the sources checked. [Small-subunit review](https://pmc.ncbi.nlm.nih.gov/articles/PMC9833052/) · [Plantae discussion](https://plantae.org/small-subunits-can-determine-enzyme-kinetics-of-tobacco-rubisco-expressed-in-escherichia-coli-nature-plants/)

## Reproduce

Run `python3 analysis.py` to regenerate the 55 pair-endpoint records and `python3 verify.py` to independently check them. The verifier rereads the Atkinson XML and Chlamydomonas HTML tables, checks the growth transcription against a cached excerpt, and recomputes the results from source values and the archived prediction vectors. The CSV uses `KC`, `KC_air` and `S`, all with positive units before the logs. The archive members come from Version 3, record 19546367, ZIP MD5 `621cd098a0b64908063c4a6cbfec5573`. The archive's license and third-party notices are in `sources/`. Article snapshots and excerpt transcriptions retain their original attribution.
