# Cultivation-level replication of the Hoffmann Rubisco hit list

## Population and decision rule

The analysis fixes the 14,331 measured, finite, non-stop HOFF candidates in
the Version 3 active-learning pool. The objective is the raw barcode-derived
fitness in aerobic continuous light minus fitness in anaerobic continuous
light. Within each set, feasibility requires N₂ fitness at least the set's
base-variant N₂ fitness minus 0.10. The hit list takes the highest
\(\lceil 0.05 F\rceil\) objective values among the \(F\) feasible candidates,
breaking ties by variant ID. The archive and both primary split lists have distinct objective scores on either side of their hit boundaries. The archive uses the raw fitness scale. The
normalized values in the original screen's supplement put the base variant
at one and have a different meaning for a margin of 0.10. The archived input
and rule produce 1,597 feasible candidates and 80 hits. [Young et al.](https://www.mdpi.com/3042-6723/1/2/7) · [Version 3 deposition](https://doi.org/10.5281/zenodo.19546367)

## Cultivations and read counts

Within each continuous-light condition, odd channel numbers comprise A and
even numbers comprise B. One channel is a cultivation. All available time
points in a channel belong to the same half. N₂ channel 8 stopped early and
contributes only generations 0 and 3.7. The late N₂ groups in B therefore
have three channels. The complete-channel sensitivity drops channel 8
entirely. Light-dark channels are outside the benchmark contrast.

The authors' sample sheet groups the O22 aliases as CL_O2. Their ENA titles
say oxygen-containing and then list 0% O₂. The matching aliases, generations,
replicates, paper, and sample sheet support CL_O2. The ENA N₂ aliases join
by generation and channel to the authors' highN names and the PacBio-folder
count matrix. Despite the folder name, the repository identifies that
matrix as counts from first-round Illumina reads mapped to PacBio-derived
barcode references. We restrict those counts to the selected barcode FASTA.
For O₂, we count exact unique barcode matches immediately before the expected
right flank in complete ENA FASTQs or validated NCBI SRA exports. The
published pipeline permits imperfect matches and uses a mapping-quality
threshold. This exact matcher trades assignment sensitivity for transparency.
[Screen methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13544237/) · [Screen archive](https://doi.org/10.5281/zenodo.20282746) · [ENA project](https://www.ebi.ac.uk/ena/browser/view/PRJEB79633)

## Fitness estimation and coverage

We fit median-ratio size factors to eligible positive-across-samples
barcodes separately for each condition in each split. For each barcode,
we take the mean normalized count at each generation, use a 0.5 count
offset to compute log₂ fold changes from generation zero, and integrate
by trapezoids. Scaling is by half the last generation, as in the source
code. Variant fitness averages the barcode integrals using inverse
approximate Poisson log-ratio standard error at the weakest sampled
follow-up. The original code uses DESeq2 contrasts and barcode weights
based on log-fold-change uncertainty and correlation. This estimator
preserves the source contrast, units, candidate pool and feasibility rule.
Pooled fidelity is assessed against the archived benchmark and the authors'
v0.4 pooled estimates. An exact release-pipeline rerun would be a further
check on the estimator's effects. [Original fitness code](https://github.com/ute-hoffmann/CbbMLargeLibrary/blob/8b40abcc5ec4d9b31130bcd956f8711f765e323d/WeightingStrategies_fitnessCalc/calculate_fitness_Weighted_lfcSE_Pearson_sameWeight.R)

A barcode needs at least one starting read in each condition where it
contributes. Coverage requires a variant score in both conditions. We
retain zero follow-up counts as depletion, and distinguish missing
coverage from feasibility failure and feasible rank loss. Sensitivities
require ten starting reads per barcode and use only complete channels.
Within-channel baselines provide an additional complete-channel check.
Barcode and variant counts describe measurement support. Cultivations
are the replication units.

## Random overlap and shared starting pools

For hit counts \(k_A\) and \(k_B\) sampled independently from the same
\(N\) variants, expected overlap is \(k_A k_B/N\). We also condition on
joint coverage, joint feasibility, and the joint-feasibility depth
deciles. For each conditioning set, we use the numbers of A and B hits
inside that set. The strongest comparator therefore preserves feasibility
and the observed hit frequencies within baseline-depth strata. These are
random-list expectations. Variants share pool history and can compete
during the screen, so treating them as independent biological replicates
would give misleading precision.

The original authors inoculated each condition's cultivation channels
from the same preculture. Separate generation-zero samples prevent
reusing a count column across halves, while starting abundances and
library construction history remain shared. We report baseline count
correlations and a sensitivity that compares each cultivation to its own
generation-zero sample. That sensitivity concerns the reference
calculation. An effect of shared preculture itself would require additional
independent precultures. EDA reports that generation-zero samples cluster
by original round. The gas condition and round are confounded in this
benchmark contrast. [Screen methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13544237/) · [Original EDA](https://github.com/ute-hoffmann/CbbMLargeLibrary/blob/8b40abcc5ec4d9b31130bcd956f8711f765e323d/code/EDA.Rmd)

## Closest work

The source EDA reports sample clustering, pooled barcode uncertainty
and contrasts across conditions. The source paper validates selected
variants in individual batch cultures. The active-learning release varies the
campaign seed over a fixed pooled set of labels. The ledger's additive
replay and early-stopping controls use that same set. None supplies a
whole-channel replication result for the benchmark's joint rank and
feasibility endpoint. Biostars discussions of same-clone and biological
replicates informed the interpretation of shared starts. The experimental
unit and gas-round dependence here follow the authors' methods and EDA.
[Biostars discussion](https://test.biostars.org/p/271840/) · [Young et al.](https://www.mdpi.com/3042-6723/1/2/7)
