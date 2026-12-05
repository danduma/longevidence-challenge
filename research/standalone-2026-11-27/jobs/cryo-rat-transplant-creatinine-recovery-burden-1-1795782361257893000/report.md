# Early creatinine burden after rat kidney nanowarming

Vitrified and nanowarmed graft recipients accumulated **114.00 mg·day/dL more serum creatinine above their own preoperative baseline** from postoperative day 1 through day 14 than fresh-graft recipients. Mean burden was 117.05 versus 3.05 mg·day/dL, with five recipients in each group. The contrast is equivalent to a 13-day average difference of 8.77 mg/dL in positive baseline excess. It ranged from **108.12 to 122.48 mg·day/dL** across the ten leave-one-recipient-out comparisons.

| Graft | Experiment ID | Day −1 baseline (mg/dL) | Peak on days 1–14 (mg/dL) | Burden (mg·day/dL) | Group difference if omitted (mg·day/dL) |
|---|---:|---:|---:|---:|---:|
| Fresh | 1 | 0.8 | 1.3 | 1.81 | 113.69 |
| Fresh | 2 | 0.5 | 1.1 | 5.25 | 114.54 |
| Fresh | 3 | 0.6 | 1.2 | 3.20 | 114.03 |
| Fresh | 4 | 0.4 | 1.3 | 3.52 | 114.11 |
| Fresh | 5 | 0.6 | 1.1 | 1.49 | 113.61 |
| Nanowarmed | 1 | 0.8 | 12.6 | 120.15 | 113.22 |
| Nanowarmed | 2 | 0.7 | 12.1 | 130.70 | 110.58 |
| Nanowarmed | 3 | 0.8 | 12.6 | 140.55 | 108.12 |
| Nanowarmed | 4 | 0.6 | 12.6 | 110.75 | 115.57 |
| Nanowarmed | 5 | 0.3 | 11.1 | 83.10 | 122.48 |

The three nanowarmed recipients with the same measured peak of 12.6 mg/dL had burdens spanning 110.75–140.55 mg·day/dL. Peak and day 1 already separate the groups. The integral adds a measure of how long the elevation persisted. Using raw creatinine AUC over the same window gives a 115.11 mg·day/dL contrast (125.37 versus 10.26), close to the baseline-adjusted estimate. Across the leave-one-out comparisons, omitting nanowarmed recipient 3 reduced the contrast by 5.88 mg·day/dL, and omitting nanowarmed recipient 5 increased it by 8.49 mg·day/dL.

## Estimand and sampling

The workbook's Fig 7 sheet provides group, experiment ID, postoperative time and creatinine. Control denotes fresh grafts and VN denotes vitrified and nanowarmed grafts. The paper identifies these as the syngeneic rat recipients with both native kidneys removed at transplant. Experiment IDs repeat across arms, so the key is group plus experiment ID. Each retained rat gets equal weight. The cold-storage case failed intraoperatively and has no comparable postoperative trajectory. [Han et al., Fig. 7 and methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10256770/).

For each recipient, subtract its day −1 measurement from creatinine, join consecutive observations linearly, set the negative part of that curve to zero, and integrate from time 1 to time 14 (13 days). Split at baseline crossings within segments before taking the positive area. Day 0.5 lies outside the window. All ten recipients have an observed day −1 baseline and all 14 daily measurements in the analysis window. The 140 in-window observations make 130 one-day segments, with **zero interior day gaps**. Between-day interpolation remains an assumption even with complete daily sampling.

For a sensitivity check, remove the same interior day from all ten series, one day at a time, and bridge the resulting two-day interval linearly. The 12 contrasts span 113.30–114.68 mg·day/dL (days 12 and 11 removed, respectively). The maximum absolute change is 0.70 mg·day/dL. This stress test covers a single shared missing day on these trajectories. Longer or outcome-dependent gaps could behave differently.

## What this adds

Han et al. already described the higher early peak, slower recovery and the relevance of both peak and curve width. The supplement classified the pattern as slow graft function and described limited Sprague Dawley observations separately. The published Fig. 7 comparisons are by postoperative day. The methods identify R 4.2.1, and the release checked here provides the plotted measurements in a workbook. The article's availability statement did not point to an executable analysis repository. [Article](https://pmc.ncbi.nlm.nih.gov/articles/PMC10256770/) · [Supplement](https://rcastoragev2.blob.core.windows.net/5f696b6eff584acc68020b9df35e1df1/41467_2023_38824_MOESM1_ESM.pdf).

The earlier Fig. 4 ledger investigation concerned ex vivo perfusion and creatinine clearance. A targeted search for a published Fig. 7 recipient-level AUC comparison found the original paper as the closest precedent. The publicly accessible de Haan and Rabelink commentary preview describes the transplant milestone. Fight Aging! reports slower early creatinine clearance and its comment discusses extension to larger systems. The indexed LongeCity listing establishes circulation of the finding and leaves the thread content unconfirmed. This search supports the limited increment of an independently reproducible numeric benchmark for the released cohort, with sensitivity to individual animals. [Nephrology commentary preview](https://www.nature.com/articles/s41581-023-00750-9) · [Fight Aging!](https://www.fightaging.org/archives/2023/06/rat-kidneys-vitrified-warmed-with-magnetic-nanoparticles-then-transplanted-successfully/) · [LongeCity listing](https://www.longecity.org/forum/forum/414-news/page-373?prune_day=100&sort_by=Z-A&sort_key=views&topicfilter=all).

The benchmark lets subsequent like-for-like rat studies compare early cumulative dysfunction alongside recovery at day 30. The chosen window excludes any excess after day 14. The result describes ten study animals, with one noisy baseline measurement per rat and a piecewise-linear curve between draws. Omissions measure case influence rather than sampling uncertainty. Graft preparation was compared as a package, so the study cannot apportion the burden among its components or validate creatinine burden as a long-term outcome predictor.

## Reproduction and attribution

Run `python3 analysis.py` to regenerate `results.json`. Run `python3 verify.py` to read the pinned workbook again, independently integrate its stored observations with rational arithmetic, and compare every reported statistic. Both scripts use the Python standard library. The data are the unmodified Supplementary Data 1 workbook from Han et al. (2023), DOI 10.1038/s41467-023-38824-8. The article is © The Author(s) 2023 under CC BY 4.0. See the article and supplementary files for original notices. [Original workbook](https://rcastoragev2.blob.core.windows.net/5f696b6eff584acc68020b9df35e1df1/41467_2023_38824_MOESM4_ESM.xlsx) · [Article license](https://creativecommons.org/licenses/by/4.0/).
