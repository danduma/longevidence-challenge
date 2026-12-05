# Catalytic reference sensitivity after refitting the Rubisco dose endpoints

**Computational validation receipt for rubisco-held-dose-prediction.** The ledger and previous review place this work in the existing investigation. It adds no independent investigation count.

Prywes et al. score barcode-level log enrichment with read-depth-scaled pseudocounts and filters, collapse to codon variants by median, and map exact WT to one and the pooled catalytic codon-variant median to zero. The cached ENA manifest and pinned scoring code map 21 published titration columns to 21 post-selection accessions and three reused inputs. This establishes sample pairing. The raw barcode identities, WT filter decisions and selection-day effects remain unresolved in this replay. See the paper and pinned source links in submission.json.

The earlier receipt changed held-dose scores with endpoint fits frozen. The review also explored one-position omissions with endpoint refits on the remaining eligible variants. Here every nonempty subset of the six catalytic positions (63 panels) supplies one new median per released replicate. Subtract that median and divide by one minus the median, retaining the released WT anchor. Refit both endpoints from transformed replicates. Match all comparisons on the 6,154 complete non-control substitutions with interior fits in all panels and the original scale, from 6,579 in the original scale. Individual panels retain 6,313 to 6,579 eligible substitutions before intersection. The transformed medians weight released amino-acid rows and cannot reproduce the original codon-weighted estimator.

| CO₂ | Published bias | Smallest absolute bias after refitting | Panel positions | Absolute bias reduction |
|---|---:|---:|---|---:|
| 0.3% | −0.03990 | −0.03442 | 191, 329 | 13.7% |
| 0.4% | −0.05116 | −0.04520 | 191, 193, 287 | 11.6% |

The best panels are selected after seeing the held-dose errors, so the improvements are optimistic within this grid. They are sensitivity results in each panel's own score units. They cannot estimate a share of biological variation or bound WT error and catalytic drift shared across positions.

On the published scale, the endpoint curve RMSE is 0.06919 and 0.07862. Granting it a dose-specific oracle intercept and slope fitted on all evaluation labels gives RMSE 0.05650 and 0.05704. The existing same-run linear calibration from both endpoints, with positions assigned to five held-out folds, gives 0.04724 and 0.03891. A shared affine correction to the fixed curve prediction therefore leaves more error than the feasible comparison when same-run held-dose training positions are available. The oracle does not bound independently changing replicate slopes or changing the endpoint inputs. The calibration comparison does not measure dose or batch transfer.

The closest workflow precedents are WT-based normalization in Enrich2 and affine replicate correction in DiMSum. The DiMSum public issue archive was checked for directly applicable estimates. The specific next comparison is the already queued public barcode replay, with original anchors recovered and matched to released scores before any separate WT or loss-of-function estimate is interpreted. Batch validation requires independent culture or selection units and linked inputs. This analysis has no human review or biological validation.

Run `python3 -B analysis.py` to regenerate results, then `python3 verify.py` to check them. The verifier uses reciprocal interpolation and a separate regression calculation. Snapshots are locally cached original-source evidence and retain their original attribution and terms. baseline.py is inherited from the preceding held-dose analysis. No external dependencies are required.
