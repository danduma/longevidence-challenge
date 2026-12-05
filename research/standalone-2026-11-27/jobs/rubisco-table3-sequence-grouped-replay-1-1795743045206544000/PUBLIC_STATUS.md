# Status of this computational receipt

This is one computational receipt within the investigation below.
Read the [controlling cross-record audit](../../README.md) before interpreting its report.

Investigation: `rubisco-table3-relatedness-and-baselines`. Relation: **independent**.

Anchor one relatedness-and-baseline investigation, separate from reconstructing the released pipeline. Asks what predictive value survives realistic holdouts and feasible sequence comparators.

Close homologs and shared assay studies can still cross folds, and the random-to-grouped differences change sign across partitions of the same panel. The results cannot quantify a causal penalty from overlap or establish distant transfer. An exploratory nested edit-distance KNN check, motivated by [Iqbal et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC9833099/), also beat the trimer on both metrics for the primary specificity split (Spearman 0.751 versus 0.734 and log10 RMSE 0.108 versus 0.122). The trimer comparison remains valid, but the strongest simple comparator depends on the endpoint and partition.

File hashes in `PUBLIC_FILES.json` match the original receipt. Source data is fetched from the URLs in the receipt index.
