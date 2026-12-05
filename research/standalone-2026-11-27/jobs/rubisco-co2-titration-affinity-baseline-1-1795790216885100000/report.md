# Does a full CO₂ titration improve Rubisco affinity ranking?

On the five Figure 3f entries for which both scores could be calculated, the published five-dose fit and a fixed 0.2%–5% endpoint ratio gave exactly the same ranking. Each had Spearman ρ = 0.90 and agreed with 9 of 10 biochemical point-estimate orders. The full fit supplied two additional Figure 3f scores, for I164T and V266G. Both had nonpositive mean growth fitness at 0.2% and both fits exceeded the authors’ usual variability cutoff. This supports using the endpoint ratio as a low-cost ranking check on this panel. It leaves open the value of the intermediate doses for coverage, calibration, or screening new variants.

## Figure 3f reproduction

The pinned notebook selects rows with both Savage Kc and Kc fit (median), plots the fit in µM (source values in mM), and uses Spearman correlation. The seven rows are WT, I164T, V266T, A102Y, V266G, A269K and A405H. Their correlation is 0.9642857, which reproduces the panel annotation of 0.96. The exact two-sided permutation calculation gives 14 of 5,040 permutations, or 0.002778. The figure prints 0.002 and the notebook calls the asymptotic SciPy Spearman test. The exact calculation reproduces the rank statistic and the approximate significance scale. The published permutation procedure or random seed behind the displayed number is unspecified in the plotted cell.

Figure 3f includes all seven fits regardless of fit variability. We used released medians and checked benchmark variants against the bootstrap table and the publisher’s Supplementary Data 2.

## Endpoint score

The score in design.md uses the endpoints of the fitted series. Average the available normalized enrichment replicates at each dose and multiply each mean by the authors’ WT saturation factor c/(c+0.149), with concentrations in mM. The gas conversion in the released bootstrap code gives 0.0498 and 1.245 mM. Divide the high-dose value by the low-dose value. Both means must be positive. The high-to-low orientation means larger values indicate larger K_C. In the authors’ model this score equals (c_H/c_L)(K_C+c_L)/(K_C+c_H). A shared maximum velocity cancels and the score increases monotonically with K_C. WT rescaling applies the same constant to every ratio and leaves ranks unchanged.

The endpoints have three and nine released replicates, respectively. All scored mutant rows here use all twelve. The comparison omits doses using the released replicate allocation. It does not equate replicate budgets or measure assay costs. WT uses the authors’ unit normalization at both doses, giving a deterministic anchor without an independent growth measurement. Its influence is checked by removing it.

The Savage series follows the notebook’s dedicated biochemical column, including its I164T value despite the separate literature citation on that row. The Oliver column is a separate assay series with some of the same constructs. Historical WT rows missing from the merged CSV come from the Supplementary Data 1 literature sheet. WT-only studies provide no mutant comparison and are omitted. Km2 and Km12 have biochemical measurements but neither growth score in this release. Neither was plotted in Figure 3f.

A pair is flagged as overlapping when its biochemical error bars touch or overlap, and as unknown when either has missing uncertainty. This descriptive rule uses reported error bars, which vary in interpretation across sources. The pair-level flags are in results.json.

## Matched results

Coverage counts are per measured biochemical row, including study-matched WT. Concordance is agreement with the measured point-estimate order.

| Biochemical series | Measured | Fit / endpoint / matched | Fit / endpoint Spearman ρ | Correct pairs, fit / endpoint | Error-separated correct, fit / endpoint |
|---|---:|---:|---:|---:|---:|
| Savage | 9 | 7 / 5 / 5 | 0.90 / 0.90 | 9 / 9 of 10 | 6 / 6 of 6 |
| Oliver | 4 | 3 / 3 / 3 | 1.00 / 1.00 | 3 / 3 of 3 | 3 / 3 of 3 |
| Mueller-Cajar et al. 2007 | 5 | 5 / 5 / 5 | 0.90 / 1.00 | 9 / 10 of 10 | 7 / 7 of 7 |
| Gutteridge et al. 1984 | 2 | 2 / 2 / 2 | 1.00 / 1.00 | 1 / 1 of 1 | 1 / 1 of 1 |
| Nakano et al. 2010 | 2 | 2 / 2 / 2 | 1.00 / 1.00 | 1 / 1 of 1 | 0 testable |
| Terzaghi et al. 1986 | 2 | 2 / 2 / 2 | 1.00 / 1.00 | 1 / 1 of 1 | 1 / 1 of 1 |
| Liggins and Gready 2009 | 6 | 6 / 5 / 5 | −0.90 / 0.70 | 1 / 8 of 10 | 0 testable |

The Mueller-Cajar difference is one pair, D117H versus D117V, with overlapping biochemical errors. In Savage, the four overlapping pairs are A102Y–V266T, WT–A405H, WT–A269K, and A405H–A269K. Both scores misorder WT–A405H on point estimates. In the Oliver series every available pair is separated. The Liggins difference is a point-estimate sensitivity only. Table 1 in the primary paper confirms that the database entries are catalytic Michaelis constants for CO₂ in µM, distinct from the activation binding constant. None of the Liggins mutants passed the full-fit variability cutoff and their reported point estimates lack error bars. The single-mutant studies depend on the WT anchor and cannot assess mutant-versus-mutant ranking.

Removing the documented screen examples A102Y, V266T and V266G (plus the other highlighted substitutions if present) leaves three jointly scored Savage entries and no error-separated pair. Both Savage correlations fall to 0.50. The Oliver series retains only scored WT. The release does not establish a score-blind sampling rule for the other Savage variants. The older literature series precede the Prywes screen and retain their evidence, including the seven error-separated Mueller-Cajar pairs in which both scores are correct. Without WT, Savage agrees on all six orders among four scored mutants, and Mueller-Cajar retains its one unresolved difference.

Applying the released quartile-based coefficient-of-variation cutoff of less than 1 retains exactly the five endpoint-scored Figure 3f entries. V266G and I164T have mean 0.2% enrichments of −0.02030 and −0.00067 and fit quartile-based coefficients of variation of 1.073 and 1.797. Their additional full-fit scores therefore come with explicit uncertainty. The common-support result does not address what either score would predict for variants the ratio cannot score.

## Prior work and verification

Prywes et al. established the growth-fit correlation against purified measurements. Their peer review discusses differences between aerobic growth estimates and biochemical affinity, protein expression, and the mismatch in effect size. The comparison here uses a mechanistically matched two-endpoint control without calibration to biochemical labels. We inspected the SavageLab notebook, bootstrap code, published data, public issue list and file history. The author correction changes affiliations. The Lin and Leister specialist spotlight discusses the original findings and reports no new data analysis. Searches of PubPeer, ResearchGate, Biostars and Biology Stack Exchange found the paper, generic Rubisco affinity discussion, or no matching comparison in indexed material. The coordinator ledger, reassessment and NEXT brief distinguish this question from velocity transfer and sequence-based affinity prediction.

Run python3 analysis.py to regenerate results.json and python3 verify.py to recalculate scores, rank statistics, exact permutations, coverage and pair flags independently. The standard-library verifier cross-checks the released 5% replicates and full-fit medians against Supplementary Data 2. Two predictions for the same variant and pairs sharing variants are dependent. This retrospective panel does not establish population-level equivalence.

Cached primary paper and figure are attributed to Prywes et al., Nature (2025), DOI 10.1038/s41586-024-08455-0, under CC BY 4.0 where indicated by the publisher. The supplementary literature CSV is an extracted four-column excerpt of Supplementary Data 1. Repository code and CSVs are attributed to SavageLab/rubiscodms at the pinned commit and retained as local research inputs. No separate license was found in the pinned repository tree. Other source material retains its original terms.
