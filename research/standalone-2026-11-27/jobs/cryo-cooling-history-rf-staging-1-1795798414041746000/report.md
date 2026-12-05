# Does the published cooldown erase the RF staging benefit?

Yes, under the modeled cooldown. Early RF throttling lowers the peak tensile stress by 0.107–0.120 MPa with the inherited mechanical state. Carrying the cooldown state raises each schedule's absolute tensile peak by about 0.012–0.015 MPa. The increases are similar across schedules, so the staging benefit shrinks by only 0.41–0.74 kPa across the tested settings.

| Grid (mm) | Warming mechanics step (s) | Reset gap (MPa) | Inherited gap (MPa) | Change (kPa) |
|---:|---:|---:|---:|---:|
| 1.4 | 0.4759 | 0.107838 | 0.107429 | -0.409 |
| 1.4 | 0.1904 | 0.108345 | 0.107771 | -0.574 |
| 1.4 | 0.0952 | 0.108918 | 0.108184 | -0.734 |
| 1.2 | 0.1399 | 0.120616 | 0.120111 | -0.505 |
| 1.2 | 0.0699 | 0.120726 | 0.120306 | -0.420 |
| 1.4 (tighter cooldown and thermal step) | 0.0952 | 0.107826 | 0.107082 | -0.744 |

On the finest 1.4 mm replay, staged and full-power peaks rise from 1.17963 and 1.28855 MPa to 1.19346 and 1.30164 MPa. At 1.2 mm with the finest cadence they rise from 1.19674 and 1.31747 MPa to 1.21216 and 1.33246 MPa. All peaks occur in the first nine seconds. At 1.4 mm the 0.01 °C criterion gives annealing and storage holds of about 670 and 501 s. Storage principal stress extrema are +0.080 and −0.041 MPa on that grid and +0.077 and −0.044 MPa at 1.2 mm.

The reset staging gap on the 1.4 mm grid is 0.108918 MPa at the finest original cadence, identical to the accepted baseline. The spatial difference of about 0.012 MPa in the raw gap is much larger than the cooling-history correction. For the paired correction itself, the observed finest-level spatial discrepancy is 0.314 kPa, the larger of the two finest cadence discrepancies is 0.160 kPa, and the combined thermal step and hold sensitivity is 0.010 kPa. Their sum, 0.484 kPa, is a conservative comparison against the 0.420 kPa shift on the finer grid. Every case narrows the gap, but the finer-grid shift falls below that combined discrepancy. The numerical checks support retaining the ranking and allowing for higher absolute stress after a cooldown. They provide limited precision for the sub-kPa correction.


## What was compared

Peak tension is the largest major principal Cauchy stress over specimen voxel centers, including the heart, its filled chambers, and surrounding VS55. Scoring starts at RF onset and ends at the first time the coldest heart voxel reaches −35 °C. The endpoint is interpolated inside the last thermal step and evaluated mechanically. The gap is full-power peak minus staged peak, and the change in gap is inherited minus reset. A negative change means cooling history weakened the staging benefit.

The optimized spatial loading is exactly shared by the two schedules on each grid. The staged case takes the three published duty knots from the optimized rendering-cache parameters, and full power sets all three knots to one. The duty horizon remains 70 s, with the final duty held beyond it. Rewarming uses the accepted independent finite-volume replay with adiabatic exterior, the released extrapolated SAR, and one-way thermal-to-mechanical coupling. Each schedule's two mechanical branches share the exact same temperature array, storage temperature, and event. The loading and geometry arrays equal the released values on the 1.4 mm design grid. [Pinned Vitrify commit](https://github.com/Marc-Dvci/Vitrify/tree/1d498ee5c583e0112a762e60892d576ec2e27f57)

Cooling starts at a uniform −20 °C with stress-free affine contraction as the reference. With RF off, the chamber ramps at 40 °C/min to −122 °C, holds, ramps at 40 °C/min to −150 °C, and holds again. The boundary uses the reported effective coefficient of 80 W m⁻² K⁻¹ on exposed voxel faces, in series with half-cell conduction. The solid bag wall remains in the thermal grid. The rat-model paper leaves thermal equilibrium qualitative. For the replay I used the first point at which every active voxel lies within 0.01 °C of the chamber. The extra sensitivity run tightens this tolerance to 0.001 °C. The final uniformization to exactly −150 °C is a mechanical update over one thermal step. This lets both branches start from the same temperature and lets one carry the equilibrated stress, including its compatible deviatoric strain tensor. The reset branch zeros the Maxwell stress and deviatoric strain at −150 °C. Equilibrium here refers to force balance following cooldown and thermal equilibration. A long storage duration would be a separate aging calculation under the model's finite low-temperature viscosity. [Joshi and Rabin, 2023](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0290063)

The Q1 finite elements use integrated elastic stiffness, cell-centered Maxwell state, and a midpoint-viscosity exponential update. For cooldown, the solver subsamples the finite-volume trajectory by retaining a step at each protocol transition and whenever eight seconds or a maximum 0.5 °C voxel change is reached. The extra check halves those subsampling thresholds as well as the thermal step, tightens the two holds, and matches the nominal finest 1.4 mm rewarming mechanics interval. The compliant exterior filler has the published benchmark mechanics stiffness regularization, with affine thermal expansion keyed to the chamber on cooldown to be consistent with stress-free uniform contraction. This expansion is zero during rewarming in the fixed −150 °C reference. The comparison is of the hard tensile peak. The smooth objective can additionally depend on the sampling cadence and is outside this check.

## Precedent and limits

Eisenberg, Steif, and Rabin already studied how a cooldown and anneal leave residual stresses and how slower initial warming can reduce peak tension. Joshi and Rabin carried the thermal history into rat-heart rewarming and described residual compression or tension counteracting subsequent stress, depending on location. The surviving increment is the paired state intervention with the exact released duty schedule and its matched-iron full-power counterfactual on the analytic phantom. The accepted objective and endpoint receipt supplies the stress-free cross-check and remains prior work. [Eisenberg et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC4360916/) · [Joshi and Rabin](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0290063)

Gao and colleagues report a 25-minute anneal at −122 °C with probe measurements in both ventricles and on the heart surface. This replay uses the modeled equilibrium holds from Joshi and Rabin and Vitrify's voxelized bag. The experimental probe histories remain a separate validation target. The stress range in Figure 3 therefore supplies qualitative context for plausibility. It cannot independently validate the calculated stress field. The model also retains a single VS55 mechanical law, a compliant bag, extrapolated low-temperature SAR, and no fracture, ice kinetics, or biological viability. The two spatial resolutions give an observed discrepancy, with no continuum extrapolation. The released zero-margin schedule still has published spatial sensitivity of its warming-rate constraint. [Gao et al.](https://advanced.onlinelibrary.wiley.com/doi/full/10.1002/admt.202100873) · [Joshi and Rabin, Figure 3](https://doi.org/10.1371/journal.pone.0290063.g003) · [Vitrify grid check](https://github.com/Marc-Dvci/Vitrify/blob/1d498ee5c583e0112a762e60892d576ec2e27f57/results/grid_convergence.json)

Biostasis discusses uniform warming through the glass transition, and CryoNet discusses selectively increasing magnetic heating in lagging regions. These establish specialist context. A LongeCity archive returned HTTP 403 on direct inspection. The public Vitrify issues API returned an empty list on retrieval. The reviewed sources leave the paired history comparison open. [Biostasis](https://www.biostasis.com/new-warming-breakthrough-for-cryopreserved-organs/) · [CryoNet](https://www.cryonet.org/cgi-bin/dsp.cgi?msg=18925) · [Vitrify issues API](https://api.github.com/repos/Marc-Dvci/Vitrify/issues?state=all&per_page=100)

## Reproduce

Use Python 3.14 or 3.15. The test environment used Python 3.15 on arm64 macOS. The local cache contains the required released geometry, parameters and accepted stress-free reference. The test runs without network access once dependencies are installed. The coupled sweeps can take several minutes.

```sh
python3 -m venv .venv
mkdir -p .tmp
TMPDIR="$PWD/.tmp" .venv/bin/python -m pip --no-cache-dir install -r requirements.txt
sh verify-environment.sh
```

The verifier runs every cooldown and paired replay afresh, checks numerical fields against the receipt, checks reset peaks against the accepted reference wherever the same grid and cadence exist, and asserts event consistency and equilibrium. A spatially uniform manufactured cooldown gives near-zero stress, and a nonuniform synthetic test path verifies that restarting at uniform storage with both state arrays reproduces the uninterrupted continuation. The resolution record compares signed state-induced gap shifts so that spatial or time-step effects common to both initializations can cancel.
