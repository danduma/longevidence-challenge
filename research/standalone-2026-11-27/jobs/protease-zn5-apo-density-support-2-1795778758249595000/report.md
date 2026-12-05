# What the Zn5 diffraction data resolve

The apo 11CR observations favor the published **side-chain region** for Glu75, His107 and His111 over the tested displacements. At the level of a unique rotamer, the evidence is mixed for His111. At the level of individual nitrogen and oxygen positions, the paired fits do not resolve a unique donor geometry. The holo benchmark, 11CE, gives clearer local placement evidence, including with Zn retained in the omit calculation, while leaving comparable uncertainty about distal atom positions.

Chen et al. cite the 3.57 Å apo structure as evidence of preorganization in their Fig. 4 and Extended Data Fig. 4. The deposits and the existing coordinate-only check establish resemblance. The new comparison asks whether different coordinates would explain the *same measured reflections*, with matched model complexity and fixed held-out indices. The prior coordinate pilot’s 0.80 Å donor–donor change is historical context. The ledger contains no accepted contribution for this investigation. This retry supplies a coordinator-compatible verifier for the same investigation. The closest biological precedent is the ZETA_2 apo/holo comparison. The closest methodological precedent is Wankowicz et al.’s matched apo/holo re-refinement and qFit analysis of data at 2 Å or better. Pokkuluri et al. show that local crystal packing can alter near-isomorphous models. The CCP4 bulletin-board discussion about reused test sets underscores the importance of using the deposited flags when re-refining a deposited model. [Chen et al.](https://doi.org/10.1038/s41586-026-11167-2) · [ZETA_2](https://doi.org/10.1038/s41586-025-09746-w) · [Wankowicz et al.](https://elifesciences.org/articles/74114) · [Pokkuluri et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4109977/) · [CCP4 bulletin board](https://www.mail-archive.com/ccp4bb%40jiscmail.ac.uk/msg58389.html)

## Common-resolution and native-resolution checks

Both deposits have one modeled protein chain in H3. The 11CR unit cell is 107.332 × 107.332 × 89.351 Å and the 11CE cell is 108.804 × 108.804 × 89.074 Å. Author numbering is used throughout. Each density comparison uses one crystal’s measured amplitudes, the original flags and that crystal’s own phases. Apo uses test flag 1 and holo test flag 0. Native preflight preserved all exact measured Miller indices and flags, with 4,088 work and 453 test observations for apo and 5,094 work and 280 test observations for holo. The holo cutoff leaves 4,433 work and 249 test observations. Both baseline outputs express measured amplitudes and their uncertainties under a crystal-wide scale factor, which leaves F/σF unchanged. [11CR](https://www.rcsb.org/structure/11CR) · [11CE](https://www.rcsb.org/structure/11CE)

| Resolution (Å) | Apo measured / possible | Apo mean F/σF | Holo measured / possible | Holo mean F/σF |
|---|---:|---:|---:|---:|
| ≥8.00 | 405/408 | 11.53 | 417/417 | 17.99 |
| 8.00–6.00 | 557/559 | 8.17 | 571/571 | 12.30 |
| 6.00–5.00 | 697/697 | 6.68 | 714/714 | 9.72 |
| 5.00–4.30 | 936/936 | 6.31 | 973/974 | 8.70 |
| 4.30–3.90 | 899/899 | 5.08 | 904/910 | 6.24 |
| 3.90–3.57 | 1,047/1,052 | 3.45 | 1,103/1,105 | 4.61 |
| 3.57–3.41 (native extension) |  |  | 692/699 | 3.43 |

The denominator enumerates unique allowed reflections including Friedel merging. The native holo shell uses the exact last observed spacing of 3.406837 Å, reported as 3.41 Å in the deposition. F/σF is a signal measure from the available merged amplitudes. Half-set correlations cannot be independently reconstructed from these merged rows.

## Side-chain placement

The 12-cycle protocol removed all site atoms beyond CB, and also removed Zn in the main holo omit. Each crystal’s omit-refined background then received one equally parameterized side-chain model. Starts used the deposited or locally transplanted conformations in the residue’s CA–CB–N frame, distal flips, and either collective χ1 rotations or individual rotamers. Each individually remodeled residue was started with an alternative canonical χ1 of −60°, +60° or 180°, with a bounded χ2 scan ranked by sterics before density scoring. Nearest starting nonbonded heavy-atom separations for the remodeled apo residue were 2.24, 2.75 and 2.27 Å, respectively. This steric screen is approximate and covers a bounded set of starts.

The apo omit-map values at the fitted distal atoms are 3.43σ, 3.45σ and 2.17σ for the three residues. The screened displaced rotamers reduce support at the remodeled residue to 0.20σ, 1.19σ and 0.44σ, respectively. They leave positive residual at the deposited distal atom positions of 1.80σ, 2.20σ and 1.08σ, respectively. For Glu75 and His107, fixed-region residual RMS also worsens, from 1.046σ to 1.299σ and 1.279σ. The His111 displaced candidate instead improves the fixed-region RMS to 0.681σ, while the deposited-start model leaves a negative mean residual of −1.76σ at the His111 fitted distal atoms. Thus the local maps support density in the reported region and favor the reported coarse orientations most clearly for Glu75 and His107. The His111 comparisons provide mixed evidence about the exact side-chain placement. The paired global test intervals include zero for all three single-residue screened displacements.

In native holo, with Zn retained in the omit model, the corresponding mean omit support is 2.91σ, 4.23σ and 5.80σ, versus 1.70σ, 2.48σ and 2.71σ for the respective screened displacements. Positive residual at deposited positions and higher fixed-region residual RMS also favor the reported holo placement for these starts. The common-resolution holo comparison gives the same local direction. The maps are sigma-normalized on their own unit-cell grids, so these comparisons are descriptive and the sigma values are not p-values. The stronger holo result provides a detectability benchmark.

## Donor distances and refinement sensitivity

| Crystal and start | His107 NE2–His111 NE2 (Å) | Fixed-region residual RMS (σ) | Paired ΔR-free, percentage points (95% interval) |
|---|---:|---:|---:|
| Apo deposited start | 3.506 | 1.046 | Reference |
| Apo transplanted holo | 3.490 | 1.032 | +0.123 (−0.099, +0.350) |
| Apo His107 distal flip | 3.897 | 1.045 | −0.050 (−0.237, +0.139) |
| Apo collective distal flip | 3.904 | 0.983 | −0.075 (−0.311, +0.160) |
| Holo, 3.57 Å, deposited start | 2.769 | 1.182 | Reference |
| Holo, 3.57 Å, His111 distal flip | 3.615 | 1.223 | +0.113 (−0.011, +0.241) |
| Holo, native, deposited start | 2.869 | 1.069 | Reference |
| Holo, native, His111 distal flip | 3.692 | 1.172 | −0.066 (−0.231, +0.100) |

The apo His107 flip changes the fitted donor–donor distance by 0.39 Å while changing each residue’s mean omit density by less than 0.01σ and the local residual RMS by 0.001σ. The apo deposited-start donor–donor distance ranges from 3.48 to 4.17 Å over the tested restraint weights and starting backgrounds. A moderate geometry weight and the most stringent weight also favor opposite starts for the apo transplant by held-out fit. The strongest weights and some collective χ1 starts are stress tests, including starts with clashes. Rotamer comparisons use identical atom sets, cycle budgets and matched settings within each crystal.

Holo zinc occupancy, deposited as 1.00 with B = 94.93 Å², was fixed at 1.00 or 0.50 in separate fits with B factors refined. At the native limit, the deposited-start B was 120.42 Å² at occupancy 1.00 and 88.98 Å² at 0.50. The paired ΔR-free for half occupancy was +0.242 percentage points (95% interval −0.069 to +0.574). These endpoints illustrate an occupancy/B-factor trade-off. They do not estimate the zinc occupancy. Adding four deposited-distance restraints with σ = 0.12 Å shifts individual donor positions and, for the native collective distal flip, changes the paired advantage relative to the same-setting deposited start. The intervals are conditional paired bootstrap intervals from 6,000 resamples in six equal-count resolution strata. They quantify the sensitivity of R-free differences across the observed test reflections, without assigning uncertainty directly to interatomic distances or accounting for model selection.

The closest symmetry-related protein atom to any deposited donor is 12.39 Å away in apo and 12.61 Å in holo. This rules against a direct protein lattice contact to those donor atoms while leaving indirect packing effects open. Three non-site polar pairs were selected using apo distance and relative mean B agreement in both deposits, without ranking by the apo–holo distance shifts. Their apo→holo distances are 4.13→5.41, 4.15→5.32 and 4.37→3.94 Å. Their endpoint control omit-map signals span 1.02–3.99σ in apo and 1.83–4.57σ in matched holo. The control sample is descriptive. It is not a calibration that converts apo–holo coordinate shifts to sampling error.

## Computational receipt

The single native stack was Servalcat 0.4.142, Gemmi 0.7.5 and CCP4 Monomer Library commit 0af022bf6f7c401d59c7bf106e6709fc5f57c3d4. This coordinator retry reused the prior attempt’s fit archive and repeated native baseline refinements from the deposited inputs. Both native runs imported the measured observations and preserved their deposited flags. Source inspection found that the stock overall and bulk-solvent scaling still inspects the test amplitudes even with work-only model refinement and likelihood estimation. The analysis uses a version-checked adapter to mask those amplitudes specifically during scaling. As a direct check on isolation, doubling only the held-out amplitudes changed the test scores and left fitted XYZ and B factors identical at written precision in three-cycle replays of both datasets. The comparison maps were Fourier-transformed from unfilled coefficients of the measured work reflections. Focal local RMS uses one fixed union of sample points around the five main starting site models in each crystal. There is no between-crystal difference map.

The two fitted backgrounds are the omit-relaxed model and the deposited backbone and surrounding model with the side chains rebuilt identically. This sensitivity changes inherited coordinates and does not span all possible phasing or reference-model biases. The recomputed omit-map phases still depend on the surrounding model. The work/free audit does not make the deposited test set independent of any unrecorded prior model selection. Residue motion, exchange of chemically equivalent glutamate oxygens and assignment of histidine ring atoms have different implications, and the fits here do not establish individual nitrogen identities or distances at sub-ångström precision. The conclusion applies to these deposited crystals. This comparison cannot establish a causal zinc effect or solution-state populations.

## Reproduction

All paths are relative. Run the following in the job directory on the native Apple Silicon stack. The pinned archive contains the original monomer-library license. The Python package license is stored with the source snapshots. PDB and publication files retain their original attribution.

```sh
sh bootstrap.sh
sh verify-environment.sh
```

The coordinator wrapper first reruns one native baseline per crystal and checks import and flag preservation. It unpacks the archived work fits when needed and invokes the Python verifier and isolation check through the job-local environment. The verifier recomputes all reported metrics from the binary refinement evidence, checks the expected observation and free-index sets, and reruns the decisive apo and native holo comparisons from the deposited files. The fresh fits are checked for local residual RMS, omit density, donor distance and paired holdout differences. To independently regenerate every fit, run these commands after bootstrap in a directory without unpacked work fits.

```sh
.venv/bin/python -B preflight.py
.venv/bin/python -B analysis.py
.venv/bin/python -B extra_runs.py
.venv/bin/python -B singles.py
.venv/bin/python -B rotamers.py
.venv/bin/python -B zinc_omit.py
.venv/bin/python -B summarize.py > results.json
sh verify-environment.sh
```
