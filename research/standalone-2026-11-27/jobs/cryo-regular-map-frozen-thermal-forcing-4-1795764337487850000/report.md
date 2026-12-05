# Matching the dilation reference on the seven-block map

This is a computational receipt for **CRYO-A**, the existing uniform-versus-graded thermomechanical investigation. The original fixed-forcing calculation changed where temperature and Maxwell histories were sampled and also used a different scalar reference for thermal dilation. This control asks whether that last change can account for the reported ordering.

The comparator is the previously checked element-average and center-history solve at overlap orders 12 and 20. The new run uses the same cached donors and phase-specific affine reconstruction at the stiffness and scoring points as the original fixed-forcing run. It changes only the scalar subtracted from temperature in the volumetric eigenstrain. At each time and displacement level it uses the order-20 baseline's volume-weighted element mean. The temperatures used for viscosity and the local Maxwell recurrence are held fixed. Within a level the replacement reference is shared by both stiffness rules. Across levels the baseline averages are computed separately, so the fixed physical temperature field is shared while its scalar dilation offset is level-specific.

The interrupted earlier attempt identified a reason to test the offset. Uniform physical dilation requires displacements affine in physical coordinates. The analytical block map curves a physical coordinate along a reference element edge where the displacement basis interpolates linearly, so the discrete solution may develop residual stress in response to a uniform eigenstrain. [Sandia element completeness criterion](https://www.sandia.gov/files/sierra/SM_Theory_5_18/main/element_basics.html).

Both fixed-forcing variants use 4 and 8 subdivisions per block direction, 3 or 4 Gauss points per axis, and the same 41,472 scoring points. The retained cloud uses 39,664 points under the predecessor's condition-number threshold of 10. The endpoint is the cached coldest-heart event at −35 °C, about 65.8 s for these schedules. The first 12 s are a secondary check. Hard score is the maximum sampled principal stress. Smooth score uses the inherited weighted spatial and temporal log-sum-exp with 20 kPa scale. Positive paired gaps favor uniform strict. The tuned uniform release-policy candidate remains a comparator in every row.

## Retained-cloud result at the endpoint

Gaps are graded minus uniform strict, in kPa. Each pair is hard / smooth.

| Level | Rule | Archived gap | Matched-reference gap |
| --- | --- | ---: | ---: |
| Coarse | Baseline overlap 12 | +8.985 / +6.429 | — |
| Coarse | Baseline overlap 20 | +8.659 / +6.221 | — |
| Fine | Baseline overlap 12 | -2.304 / -2.095 | — |
| Fine | Baseline overlap 20 | -2.294 / -2.106 | — |
| Coarse | Fixed stiffness 3 | +9.793 / +10.026 | +9.780 / +10.011 |
| Coarse | Fixed stiffness 4 | +9.826 / +9.868 | +9.813 / +9.853 |
| Fine | Fixed stiffness 3 | -2.261 / +2.024 | -2.261 / +2.023 |
| Fine | Fixed stiffness 4 | +10.335 / +7.307 | +10.335 / +7.307 |

The volume-mean reference differs from the cloud mean by at most 0.123 K coarse and 0.037 K fine. For either cloud and either horizon, the change in a paired gap is less than 0.016 kPa. The fine hard gap still increases by 12.596 kPa from stiffness order 3 to 4. The fine smooth gap stays positive at both rules. All checked signs survive the reference change. Tuned uniform scores lower than both alternatives in every matched case, with a smallest lead of 0.415 kPa. The coarse matched-reference hard peaks occur at 15.9 s for all three schedules under both stiffness rules, beyond the early window. The tested reference mismatch therefore cannot account for the hard-score sign switch or the loss of the smooth-score reversal.

## Source and scope

Vitrify's released solver stores cellwise thermal increments and history and forms the volumetric term relative to its initial temperature. The two scalar means compared here belong to the seven-block benchmark. The pinned solver and its Maxwell coefficients supply constitutive context. Joshi and Rabin's original heart study supplies precedent for using transient histories, principal stresses and a coldest-heart endpoint. Dureisseix and Bavestrello used integration-point transfer in a coupled thermoviscoelastic example. The FEniCS discussion illustrates why direct quadrature evaluation and projection can differ for a discontinuous expression. CryoNet discusses heterogeneous warming in practice. [Vitrify solver](https://github.com/Marc-Dvci/Vitrify/blob/1d498ee5c583e0112a762e60892d576ec2e27f57/tesseracts/mechanics/solver.py), [Joshi and Rabin (2023)](https://doi.org/10.1371/journal.pone.0290063), [Dureisseix and Bavestrello (2006)](https://doi.org/10.1016/j.cma.2006.02.003), [FEniCS Discourse](https://fenicsproject.discourse.group/t/projection-of-user-expression-onto-dg1/6590), [CryoNet](https://www.cryonet.org/cgi-bin/dsp.cgi?msg=18925).

The reference test covers one change between two finite representations. It leaves the jointly changed loading and stress recovery in place and gives no convergence bound for either score. The computed ranking applies to the archived benchmark only. The evidence is computational and has no biological validation.

## Reproduction

The cache, endpoint events, archived comparators and source snapshots are included. The verification launcher installs pinned NumPy and SciPy wheels into a temporary directory inside the job and runs the independent solver. Run from this directory with Python and pip available, Internet access, and a platform supported by the pinned wheels. The earlier coordinator command stopped at import because its Python lacked NumPy.

```sh
python3 -B run_verification.py
```

The verifier rebuilds the scoring cloud, samples the reconstruction with an independently implemented weighted QR fit, assembles the stiffness and history terms separately and recomputes the matched-reference trajectories. It shares the analytic geometry, donor graph and baseline overlap operator. It checks the baseline traces against the predecessor archive and reaggregates the current and prior trajectories for both clouds and horizons. The prior baseline and original fixed-forcing values are replayed from hashed archives in this verifier.
