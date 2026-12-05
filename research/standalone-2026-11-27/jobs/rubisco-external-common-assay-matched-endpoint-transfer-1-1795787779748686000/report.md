# Rubisco endpoint ordering in two independent assay panels

Trimer ridge scored 0.333 on anoxic KC across the three cyanobacterial pairs, versus 0.167 for trimer nearest neighbors. In five Posidonia species, nearest neighbors scored 0.500 by tying every pair, while ridge scored 0.300. Neither fitted method exceeded a constant-score baseline on KC in either panel. The results provide a small external check on the panel-dependent KC ordering previously found in S1 publication holdouts.

| Panel | Assayed entries | Jointly untied pairs | KC ridge | KC nearest neighbors | S ridge | S nearest neighbors |
|---|---:|---:|---:|---:|---:|---:|
| Cyanobacteria, Aguiló-Nicolau et al. 2026 | 3 | 3 | 0.333 | 0.167 | 0.667 | 1.000 |
| Posidonia, Capó-Bauçà et al. 2023, online 2022 | 5 | 10 | 0.300 | 0.500 | 0.400 | 0.600 |
| Pooled by eligible pair, descriptive | 8 | 13 | 0.308 | 0.423 | 0.462 | 0.692 |

A constant prediction yields 0.500 everywhere. On KC both models reversed the two pairs involving PCC 10605, the measured lowest-KC cyanobacterium. Ridge ordered the third pair correctly. The selected one-neighbor model assigned both strains the same score. In Posidonia the four Australian assays share an identical study-sequenced RbcL. Six measured-untied pairs therefore tie by construction in both predictors. Ridge reversed each of the four comparisons involving P. oceanica, whose measured KC is 45.0 µM versus 19.6–22.0 µM for the Australian assays. The four comparisons represent only one distinct RbcL contrast. Nearest neighbors tied that contrast too. All Posidonia specificity means shared the same significance group in the paper. Exact mean differences serve to match the pair sets and carry limited evidence for specificity ordering. Each panel's point estimates, uncertainty summaries and pair directions are in results.json. [Cyanobacterial paper](https://doi.org/10.1093/plphys/kiag259) · [Posidonia paper](https://doi.org/10.1093/plphys/kiac492)

## Assay and sequence coverage

| Source | Eligibility evidence |
|---|---|
| Aguiló-Nicolau et al. (2026), Table 1 and Supplementary Table S4 | Score the three new cyanobacterial measurements. Methods name PCC 10605, PCC 7421 and PCC 6304. Their sequenced strains match Table S4 and the corresponding ENA annotations (AFZ52783.1, BAC90097.1, AFY80686.1). The source describes native semi-purified extracts, 25 °C anoxic radiometric KC and a separate 25 °C radiometric specificity assay. Wheat is an outgroup control. |
| Aguiló-Nicolau et al. (2023), Supplementary Table 1 | Both endpoints were measured with shared protocols within the earlier two-strain comparison. The 2026 table reuses both rows. The original C. thermalis preparation is CCALA 048 / KOMAREK 1964/111. The 2026 phylogeny instead uses PCC 7203 (CP003597.1). CCALA records the assayed stock as Cuban, and independent MALDI and marker evidence flags its taxonomic assignment. No verified RbcL bridge supports scoring that pair. The original supplement and 2026 table agree on the selected KC and S means. |
| Capó-Bauçà et al. (2023), Posidonia Table 1 | Score all five native species with both endpoints measured at 25 °C. The study describes radiometric fixation under 0% O₂ for KC and a separate specificity assay on purified Rubisco. It deposited study-sequenced RbcL for each species (OP515528.1–OP515532.1), with both direct data and an alignment reported by the authors. Wheat and maize are literature comparators. |
| McDonald et al. (2026), Table 1 and Supplementary Table S4 | Covers tobacco wild type and selected derivatives, with KC reported under air. The included kinetic spreadsheet and public code describe a within-backbone experiment. |
| Capó-Bauçà et al. (2022), broader aquatic angiosperms | Paired kinetic evidence, with phylogeny sequences drawn from GenBank. The study's public sequence list describes phylogenetic references. An assay-sample crosswalk to those references remains to be established. |
| Capó-Bauçà et al. (2023), upper subtidal macroalgae | Six native preparations have paired means in Table 1. The inspected collection and kinetics methods identify field samples by species. No assay-sample RbcL crosswalk was identified in the inspected methods or data statement. |
| Goudet et al. (2020) and de Pins et al. (2025) | Goudet's kinetic table reports KC without paired specificity. The large de Pins screen supplies saturating carboxylation rates. The 2026 aquatic review compiles earlier records across assays. |

The cyanobacterial predictions use native genome translations linked to assay strains by culture collection IDs. The Posidonia study sequenced the native RbcL for its five study species. Exact holoenzyme composition was not resolved in these sources. Both panels contain shared temperature and protocols **within each endpoint**. Their plants and cyanobacteria have different extraction and assay preparations.

## Training and scope

The scoring design follows the earlier matched S1 publication holdout. The training universe was reconstructed from the two Version 3 endpoint eligibility files and S1's positive primary wild-type labels with documented sources. We checked transitive components using species labels, shared accessions and identical RbcL, then removed the components containing test sequences before taking per-enzyme medians. All eight entries were outside the mapped training identity components under these rules. The fits used 176 S and 189 KC labels. Sequence relatives remained eligible. Trimer-cosine ridge and nearest-neighbor settings were selected separately by endpoint using the same four balanced training identity folds and average fold concordance. Models and tuning never used the test labels. The 2026 cyanobacterial scoring design was written before fitting. The Posidonia extension was added after seeing the initial cyanobacterial scores and used the same rules. [S1 paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC6686151/) · [Version 3](https://doi.org/10.5281/zenodo.19546367)

Previous ledger work isolated publication and RbcL identity within S1 and found a KC leader change when Orr was omitted. Published kinetic analyses compare the measured traits and investigate their biochemical or ecological implications. The external fit and rank comparison use independent measurements and address a separate transfer question. The specialist ResearchGate discussion concerns assay choice and reproducibility. It is context for assay scrutiny. [ResearchGate](https://www.researchgate.net/post/Is-there-any-protocol-to-measure-activity-of-RuBisCO-without-involving-radioactivity-Non-radioactive-assay-method)

These descriptive scores are finite-panel observations. Pairs reuse enzymes and close relatives, and equal-pair pooling gives Posidonia most of the weight. The analyses do not isolate the effects of training assay heterogeneity, taxonomic shift, sample uncertainty, or unmodelled small subunits. The observed reversal and prediction ties make either method a weak choice for KC ordering on these panels. The sample provides no population-level ranking of the methods.

## Reproduce

From this directory, using Python 3.14 and the pinned NumPy requirement:

```sh
python3.14 -m venv .venv
.venv/bin/python -m pip --cache-dir .pip-cache install -r requirements.txt
sh verify-environment.sh
```

Regenerate results with `.venv/bin/python -B analysis.py`. The verifier parses cached tables and sequence records separately, rebuilds the identity graph by traversal, computes scalar trimer cosines, reruns neighbor tuning and direct ridge solves, and checks the per-pair, leave-one-out and pooled outputs. The Posidonia Table 1 text snapshot was extracted from the deposited PDF. Source and cache hashes bind the decisive inputs. Original publication and sequence credits follow the cited papers and ENA submissions. The inherited S1 data originate with Flamholz et al. and the ACS Figshare supplement (CC BY-NC 4.0). Archived training mappings and eligibility files come from Young et al.'s Version 3 deposit. Its licenses and third-party notices are included.
