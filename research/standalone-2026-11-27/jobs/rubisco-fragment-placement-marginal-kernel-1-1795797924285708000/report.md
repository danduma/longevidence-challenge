# The KC gain survives averaging over fragment placements

On the locked angiosperm benchmark, omitting Kubien 2008 from scoring leaves a **+0.0360** equal-publication concordance gain from ESM2 over the placement-averaged tree kernel. The gain was **+0.0503** with one graft per fragment. Tree plus trimer remains the higher-scoring model under this omission. This is a validation receipt for the existing Table 3 relatedness and baselines investigation, with zero additional investigation count.

## What changed

The 167 rows, 131 sequence tips, eight publication holdouts, 2,341 jointly untied pairs, label medians and archived ESM2-t12 features are the same as in the preceding fixed-row analysis. The latter used one winning LG grid graft per fragment on a 117-tip ML backbone. Here we use all 231 edges for all 14 fragments. For each fragment, we recover the best grid attachment and pendant length on each edge and normalize the exponentiated edge log likelihoods. The code checks the recovered likelihoods and the winning placements against the predecessor's archive. Study omissions apply to scoring only.

We draw one edge per fragment per tree with a seeded PCG64 generator and reuse that graft wherever its sequence tip appears. From 4,096 joint draws we average the exponential distance kernels. Distances include the pendant branches, use the direct segment for two attachments on the same edge, and are zero between rows attached to the same tip. For the exact control, fixed-tip pairs retain their original distances, one-fragment pairs sum over that fragment's edges, and two-fragment pairs sum over the product of their edge weights. Duplicate rows retain a common placement in both calculations. The exact expectation is feasible because a kernel entry depends on at most two fragment placements.

The bandwidth grid uses the median positive single-graft distance within each training split as its common scale unit. This choice isolates the replacement of the covariance matrix. All models retune on four training-only grouped inner folds using the inherited concordance criterion. Added-kernel weights include zero, and every ranking gives half credit for ties. Trimer ridge, trimer cosine neighbors and single-graft patristic neighbors are feasible comparators. The last uses the mean training log KC of the nearest 1, 3, 5 or 10 rows, with k selected in the same inner folds.

## Results

Each cell reports equal-publication / equal-pair concordance. The same eight publications contribute 2,341 pairs in the full score. The seven after omitting Kubien contribute 2,298 pairs.

| Model | Single graft, all | Exact average, all | Single graft, omit Kubien | Exact average, omit Kubien |
|---|---:|---:|---:|---:|
| Tree | .5530 / .6296 | .5621 / .6249 | .5904 / .6360 | .6008 / .6312 |
| Tree + ESM2 | .6609 / .6386 | .6575 / .6356 | .6407 / .6356 | .6368 / .6325 |
| Tree + trimer | .6460 / .6348 | .6448 / .6382 | .6535 / .6356 | .6523 / .6390 |
| Trimer ridge | .6426 / .6510 | .6426 / .6510 | .6298 / .6495 | .6298 / .6495 |
| Trimer neighbors | .6330 / .6653 | .6330 / .6653 | .6221 / .6645 | .6221 / .6645 |
| Patristic neighbors | .5553 / .6461 | .5553 / .6461 | .5665 / .6493 | .5665 / .6493 |

The sampled and exact fits yield identical scored counts after omitting Kubien. Their largest absolute kernel difference across bandwidths chosen in the final fits is .00667. Sampling changes the tree-only Kubien counts and therefore the all-publication gain. It is +.0809 with sampling and +.0954 with exact averaging. The near agreement of the kernels does not guarantee identical tuned rankings.

Among the seven retained publications, the exact ESM2 increment is positive in three, negative in one and tied in three. A single extra correct ordering would change the six-pair publication's concordance by one sixth. The positive mean is conditional on publication weighting. With pairs weighted equally, trimer neighbors beat the exact tree plus ESM2 model by .0320 after omitting Kubien. The evidence supports retaining the positive incremental result and keeping trimer as the comparator for decisions about feature choice.

## Prior work and limits

Barbera et al. use normalized edge likelihoods as a distribution on a fixed tree. The pplacer paper uses likelihood-weighted distances to distinguish local from widespread placement uncertainty. Bettisworth et al. use likelihood-weighted topological error in short-read simulations. A specialist RAxML discussion identifies short and uninformative reads as one reason for flat likelihood profiles. These precedents cover the representation and its uncertainty. The present check propagates it into the covariance of an already locked downstream benchmark. [EPA-ng](https://doi.org/10.1093/sysbio/syy054) · [pplacer](https://pmc.ncbi.nlm.nih.gov/articles/PMC3098090/) · [Bettisworth et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC11839404/) · [RAxML discussion](https://groups.google.com/g/raxml/c/uoBiL8n01ec)

Young et al.'s paper and archived Version 3 fitting code establish the ESM2/PCA/ridge benchmark. They describe t33 in the paper. This retrospective rerun inherits t12 and different holdouts and scoring. The archived upstream issue list covers release packaging, reporting and reproduction. Iqbal et al.'s plant Rubisco work supplies relatedness-aware prediction and nearest-neighbor precedent. The assay labels are from the pinned Flamholz S1 file. [Young et al.](https://www.mdpi.com/3042-6723/1/2/7) · [Version 3](https://doi.org/10.5281/zenodo.19546367) · [Issue archive](https://api.github.com/repos/jamesyoung93/Rubisco_Protein_Language_Model_Active_Learning/issues?state=all) · [Iqbal et al.](https://doi.org/10.1093/jxb/erac368) · [Flamholz S1](https://raw.githubusercontent.com/flamholz/rubisco/e7441ec736b0a862205dcc0df025176f12f8dc7d/data/DatasetS1_SourceRubiscoKinetics.csv)

Edge weights depend on the fixed alignment, backbone, homogeneous LG model and discretized search. Each edge is represented by its best grid graft. The independent-edge draws describe a sensitivity distribution conditional on this model and provide no calibration for biological placement confidence or assay error. Backbone and alignment use unlabeled held-out sequences. Relatedness and shared training information prevent treating the publications or their pairs as independent draws. The result is about the fitted mean kernel, with no claim about how often independently retuned single trees would give a positive gain.

## Reproduction

Use Python 3.15 with the included pins. One setup using uv keeps the cache and environment in the job directory.

```sh
UV_CACHE_DIR="$PWD/.uv-cache" uv venv --python 3.15 .venv
UV_CACHE_DIR="$PWD/.uv-cache" uv pip sync requirements.txt
sh verify-environment.sh
```

Verification is offline after setup. It rebuilds the cohort and placement profiles, checks the single graft against its archived tree, computes the two averaged kernels, and repeats tuning and scoring using direct ridge solves in place of eigendecomposition. It asserts per-study counts, choices and aggregates against the recorded result and checks the claimed direction and comparator ordering. The pinned tree, alignments and cached ESM2 features are inputs. Release attribution and reuse notices are in `sources/LICENSE`, `sources/LICENSE_DATA` and `sources/THIRD_PARTY_NOTICES.md`. The IQ-TREE LG model source retains its license.
