# The Andrews–Lorimer Figure 3 donor is ACMM 323

In Flamholz et al. Data set S1 v1, worksheet `DatasetS1_SourceRubiscoKinetics`, Excel row 7 (index 5) assigns specificity 67.2 (SD 2) to `Synechococcus 6301` in the species column and uses `7002_S_andrews1985` as the identifier. The row cites Figure 3 and PMID 3921534. The preparation was the undissociated native Synechococcus ACMM 323 holoenzyme, with both subunits from the same strain. The donor is also documented as RRIMP N1 and ANACC CS-94. [S1 workbook](https://doi.org/10.1021/acs.biochem.9b00237.s002), [Andrews and Lorimer, Figure 3 and Materials](https://www.researchgate.net/publication/19239474_Catalytic_properties_of_a_hybrid_between_cyanobacterial_large_subunits_and_higher_plant_small_subunits_of_ribulose_bisphosphate_carboxylase-oxygenase).

## Which preparation supplied the datum?

Figure 3 gives the native Synechococcus control as 67 ± 2, the homologously reassembled ACMM 323 enzyme as 68 ± 3, and the ACMM 323 large subunit with spinach small subunits as 68 ± 2. The native preparation has the closest caption value and matching SD. The Figure 3 citations for spinach (105, SD 3) and *R. rubrum* (14 in S1, 14.5 in the legend, SD 0.7) provide a cross-check on the S1 sample selection. The caption supports the native estimate to its printed precision. The underlying regression inputs would be needed to recover the extra decimal independently, so the patch preserves 67.2 as transcribed in S1. [Andrews and Lorimer, Figure 3 and Results](https://www.researchgate.net/publication/19239474_Catalytic_properties_of_a_hybrid_between_cyanobacterial_large_subunits_and_higher_plant_small_subunits_of_ribulose_bisphosphate_carboxylase-oxygenase).

The 1985 Materials section names ACMM 323 and cites the 1983 preparation paper, which calls the strain RRIMP N1. Andrews and Ballment's 1984 Methods explicitly give the former name RRIMP N1 beside strain number 323 (the indexed PDF renders the acronym as ACMN). The compiled ANACC record connects RRIMP N1 (S1) to CS-94, isolated by K. Harada at Queenscliff, NSW. These accession and locality records distinguish it from PCC 6301 (Tx20/UTEX 625, Waller Creek, Texas) and PCC 7002 (PR-6/CCAP 1400/1, Magueyes Island, Puerto Rico). [1983 preparation](https://www.researchgate.net/publication/16788377_The_function_of_the_small_subunits_of_ribulose_bisphosphate_carboxylase-oxygenase), [1984 Methods](https://academic.oup.com/plphys/article-pdf/75/2/508/35619862/plphys_v75_2_508.pdf), [AOACC catalogue](https://mcc.nbrp.jp/mcc/AOACC/AOAC_Compiled_Strain_List_14Sept2011.pdf), [UTEX 625](https://utex.org/products/utex-0625), [CCAP 1400/1](https://www.ccap.ac.uk/catalogue/strain-1400-1).

## Effect on the training label

The released sequence metadata map the species keys to P00880 and Q44176 respectively. The released aggregation code groups by species, takes medians and then log-transforms. Recomputing from S1 primary, nonmutant rows reproduces both archived specificity targets: log10(42.5) and log10(46). Counts below are individual S1 rows with specificity. The middle row tests the competing interpretation of the identifier. [Version 3 archive](https://doi.org/10.5281/zenodo.19546367).

| Assignment of Figure 3 row | PCC 6301 count / median | PCC 7002 count / median | ACMM 323 count / median |
|---|---:|---:|---:|
| Released species key | 9 / 42.5 | 1 / 46.0 | 0 / — |
| Identifier prefix | 8 / 42.0 | 2 / 56.6 | 0 / — |
| Primary source | 8 / 42.0 | 1 / 46.0 | 1 / 67.2 |

Move one specificity row from the PCC 6301 pool to ACMM 323 before aggregation. This reduces the PCC 6301 median by 0.5 (1.18%) and avoids a 10.6-unit increase in PCC 7002 that would follow from taking the identifier literally. Store both released labels for traceability. The cited records establish donor provenance. A verified CS-94 large-subunit accession would be needed to pair the measurement with a feature row. No feature generation, training or model performance claim is made.

## Prior work and scope

The ledger and preceding within-study ranking job already surfaced the conflict. The previous audit of the CGA009 benchmark pairing concerned a different species. The surviving increment here is a primary-paper-to-collection crosswalk that selects a third donor, plus an archived-target-controlled estimate of the pre-pooling correction. I searched the ResearchGate Rubisco literature and public discussions and the BioStars and Protocols.io archives for the strain names. Those searches surfaced original papers and related literature but no independent exact S1 correction. I looked at the archived Young repository issue snapshot. No claim of exhaustive priority follows from those checks.

S1 also carries a separate 7002-labelled Andrews rate row. Its 185 ± 14 µM KC and 69.6 ± 8.1 µM KRuBP match the homologously reassembled ACMM 323 preparation in Table II. The S1 note links its PCC 7002 label to the Savir compilation, which explains a plausible route for inheritance of a 7002 label but supplies no culture cross-reference. The specificity calculation here excludes that row because its S cell is empty. The same-study and derivative kinetic records merit an audit that tracks preparation and duplicate ancestry together.

## Reproduce

Run `python3 -B analysis.py` to regenerate the JSON output and `python3 verify.py` to check the stored result. No external runtime packages are required. The workbook was matched to the Figshare MD5 before removing the absolute-path authoring metadata from `xl/workbook.xml`. Worksheet and shared-string XML were preserved. Figshare lists CC BY-NC 4.0 for the workbook. The accompanying LICENSE, LICENSE_DATA and THIRD_PARTY_NOTICES retain the released archive's notices. Historical text snapshots are short attributed excerpts and transcribed facts. The verifier checks against those captions and catalogue excerpts and independently parses the workbook, recomputes the pooling scenarios and tests the archived targets. Evaluating the provenance chain still involves reading the sources.
