# Cultivation and barcode holdout in the Hoffmann Rubisco nitrogen screen

**Computational control within the existing sign-epistasis investigation.** Four of the 15 contrasts that originally agreed in all three held channels could be scored across the same halves with disjoint barcode identities. Each of the four retained both directions under some partitions. Every one also had partitions that preserved the discovery directions but failed in at least one held channel. With exactly one different barcode per genotype in each half, two of the four retained both directions at least once.

## What was compared

The parent identified 97 discovery reversals among 244 eligible directed contrasts, using channels 1, 3, 5 and 7 for discovery and 2, 4 and 6 for evaluation. Fifteen reproduced both directions in all held channels when the same pool of barcode identities was allowed in both halves. We recomputed that comparator from the count matrix and kept those channels, the parent orientations and the paired time series fixed. Channel 8 ended after the first follow-up and was excluded. The published pooled result is an additional comparator that uses overlapping samples. Three of the four partition-covered shortlist entries have the same orientation in the published pooled scores. [Article](https://doi.org/10.1126/sciadv.aee9222) · [Released data v0.4](https://doi.org/10.5281/zenodo.20282746)

We retained the parent's channel-local median-ratio factors from the complete mapped barcode panel, then calculated each barcode's normalized, pseudocount-adjusted AUC and parent weight. Only the barcode weighted averages within each genotype changed. An assigned barcode contributes in a channel if its starting count meets the threshold. Each genotype must have a score in every channel of its assigned half. In the partition analysis, we enumerated all ordered, nonempty complementary subsets of observed barcodes for the three non-reference genotypes. For the reference, which has 30 contributing barcodes at the one-read threshold, we enumerated every singleton-versus-complement assignment in both orientations. A separate depth-matched sensitivity exhaustively used one barcode per genotype on each side, first requiring distinct identities and then reusing the same identity across halves. The last two families match the number of barcode identities per score, with read depth and eligible assignments still varying across families.

The two directional comparisons involve disjoint pairs of genotypes within each contrast. We enumerated each pair's cross-product and multiplied the pair tallies to obtain exact joint counts. We counted a held success only when both strict parent directions also held in the split discovery means and in every held channel. These are exact fractions of the specified assignments, with no stochastic resampling, probability model or added experimental degrees of freedom.

## Results

| Split family and minimum starting count | Covered among 97 discovery calls | Any assignment agrees among covered | Covered among 15 originally unanimous | Any assignment agrees among originally unanimous |
| --- | ---: | ---: | ---: | ---: |
| Complementary partitions, 1 read | 53 | 40 | 4 | 4 |
| Distinct singleton pairs, 1 read | 53 | 33 | 4 | 2 |
| Shared singleton, 1 read | 97 | 59 | 15 | 13 |
| Complementary partitions, 10 reads | 1 | 0 | 0 | 0 |
| Distinct singleton pairs, 10 reads | 1 | 0 | 0 | 0 |
| Shared singleton, 10 reads | 14 | 6 | 2 | 2 |

For the four covered originally unanimous contrasts, the table gives the number of assignments agreeing in all held channels divided by the number preserving both discovery directions. No discovery-preserving assignment existed for one singleton-pair contrast.

| Focal substitution | Background | Complementary partitions | Distinct singleton pairs | Shared singleton |
| --- | --- | ---: | ---: | ---: |
| K261A | H141V | 47,971 / 370,330 | 20,650 / 206,016 | 150 / 528 |
| K261A | H265A | 2,054,031 / 19,231,620 | 41,300 / 1,854,144 | 60 / 1,584 |
| K261E | S446I | 22,356 / 38,592 | 0 / 0 | 105 / 576 |
| M154E | H265K | 7,072 / 35,168 | 0 / 6,960 | 0 / 48 |

The fourth covered contrast relative to the parent's three-candidate per-channel barcode-count screen is K261E on S446I. Its double had only one contributing barcode in at least one channel, yet its two tracked identities can be assigned to opposite halves with complete coverage. This illustrates the difference between counting barcodes per channel and checking actual disjoint assignment. At ten starting reads, all 15 shortlist entries lack coverage in at least one non-reference genotype under its full complementary splits. Expanding the set of reference partitions cannot recover them at this threshold.

Use the split tallies as sensitivity annotations on the exploratory shortlist and keep confirmed binary labels withheld. Some lineages support the original direction, but the direction depends on their assignment. Holdout success varies even when a single shared barcode is substituted for the full barcode pool, and the depth-matched comparisons cannot isolate barcode-linked bias from read-count noise or differences in which identities furnish complete channel coverage. All channels were seeded from the same preculture, normalization still uses the same reference panel of identities within each channel, and the candidate directions were originally selected with all available barcodes in discovery. The crossed recalculation is a retrospective sensitivity test of these candidate scores. It supplies neither new cultivation data nor independent confirmation.

## Provenance and reproduction

Hoffmann and colleagues already discuss epistasis in the article and calculate effect ratios in the pinned EDA and Python code. Their original weighted fitness pipeline uses DESeq2 with a precision and correlation weighting scheme. We use the parent reconstruction to isolate barcode assignments against its all-barcode baseline. The authors' earlier platform paper provides additional epistasis precedent. Enrich2 documents component outlier testing at the barcode level, and the Biostars thread discusses confounding between shared clones and nominal replication in a different assay. Neither implements this fixed cultivation split on the released nitrogen-screen contrasts. The pinned notebook and empty cached GitHub issues response bound the code search. The parent already verified the cultivation-only result and proposed this control. [Author notebook](https://github.com/ute-hoffmann/CbbMLargeLibrary/blob/8b40abcc5ec4d9b31130bcd956f8711f765e323d/code/EDA.Rmd) · [Prior platform paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC12313052/) · [Enrich2 documentation](https://github.com/FowlerLab/Enrich2/blob/bb31cfd60d0128b75f7dd028ee0e5f1f90a05996/docs/gui.rst) · [Biostars discussion](https://test.biostars.org/p/271840/)

Run `python3 verify.py` from this directory. The standard-library verifier derives the parent candidates and pooled comparison from the catalog, sample sheet, counts, barcode mapping and pooled CSV. It uses an independent scoring and split implementation and asserts the complete per-contrast tallies against `results.json`. Run `python3 -B analysis.py` to regenerate the result. See `sources/ATTRIBUTION.md` for cached-input provenance.
