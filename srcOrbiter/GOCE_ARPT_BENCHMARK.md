# Ar–Pt beam scattering and residence benchmarks

The Chen molecular-dynamics library specifies a monoenergetic beam on
platinum, with the incident tangent along positive x and the outward
normal along positive z. Use the 25 native conditions formed by energies
0.4, 1, 2, 5 and 10 eV and incidence angles 15°, 30°, 45°, 60° and 75°
from the normal. The documented reference uses a 300 K wall and an
argon mass of `39.948 × 1.66054e−27 kg`. Each condition has 2,500
incidents. A source trajectory returns after approaching within
15 Å of the surface and crossing back above that threshold with
positive normal velocity. The library records 50,251 returned velocity
triples and the parent incident count supplies the normalization.
[Paper](https://doi.org/10.1016/j.taml.2026.100738)
· [Native beam setup and postprocessing](https://github.com/YichongChen1997/ScatteringKernels/tree/fa7f840a22d43c932cd5bfa83d605add5d0c5880/LAMMPS_input/Beam_ArPt)
· [Archive manifest](/data/vtenishe/goce/manifest.json).

Use every original beam cell, including the four cells with no
observed return at 75° and 0.4, 1, 2 and 5 eV. Leave the outgoing
statistics blank for those cells and retain the full incident count.
An unreturned event does not provide a residence time or an eventual
exit velocity. The joint distributions and momentum and energy
moment estimates condition on the recorded returns. Their reported
standard errors use the sample standard deviation divided by the
square root of the return count. The signed wall impulse is
`m (v_in − v_out)` per return and wall kinetic-energy gain is
`E_in − E_out`. Planar positive x is along the incoming tangent,
so the wall-normal impulse from an outward reflection is negative.

## Linked AMPS comparison

Use the existing production cut-cell plate fixture. It exercises the
production wall callback and records each outgoing velocity and the
accumulated wall stress. The driver maps AMPS plate coordinates
`[normal, tangent, binormal]` to Chen coordinates
`[tangent, binormal, normal]`. The build uses the archived beam mass in
its isolated copy of the species table. The beam density in the deck
sets the arbitrary force scale of the collisionless plate. The study
compares wall impulse per impact at the common beam velocity.

The Chen coefficient extractor uses the tangential momentum definition
`alpha_t = 1 − mean(v_x,out)/v_x,in`. Its SPARTA module uses
`sqrt(1 − alpha_t)` for its mean tangential memory, which is the
tangential energy-accommodation convention. The two AMPS controls
therefore prescribe `sigma_t = 1 − sqrt(1 − alpha_t)` to follow SPARTA
and `sigma_t = alpha_t` to follow the coefficient extractor. Both
use the table's clipped normal-energy coefficient. The reported MD
moments preserve the original values. The driver checks the
coefficients reconstructed from the rounded velocities against the
published inputs after clipping and allowing their printed precision.
[Upstream coefficient extractor](https://github.com/YichongChen1997/ScatteringKernels/blob/fa7f840a22d43c932cd5bfa83d605add5d0c5880/LAMMPS_input/Beam_ArPt/extract_alpha.py)
· [Upstream SPARTA sampler](https://github.com/YichongChen1997/ScatteringKernels/blob/fa7f840a22d43c932cd5bfa83d605add5d0c5880/SPARTA_src/surf_collide_cll_md.cpp).

For each nonempty reference cell, run 25,000 AMPS impacts per control
with a deterministic, distinct seed and one MPI rank. The velocity
components and reflected kinetic-energy means are checked against
the CLL Rice and Gaussian moments at the matched thermal scale using
a six-standard-error criterion. The extra allowance for a deterministic
velocity component is `2e−9 m/s` for the coordinate rotations and
numerical accumulation. Independent impulse and energy reconstructions
check the accumulated stress and wall power. The rounding allowances
scale as `1e−10 m n_incident v_incident² cos(theta)` for stress and
`1e−10 incident_rate E_incident` for power.
The MD comparison reports the conditional same-table residuals in wall
impulse and wall energy, velocity covariance, and joint total variation
in 10° outgoing polar bins and energy-ratio bins with boundaries
0, 0.1, 0.25, 0.5, 0.75, 1, 1.5 and infinity. The preset 5 eV, 60°
anchor displays the full joint histogram. These comparisons measure
limitations of the separable kernel at the conditions used to estimate
the coefficients. The four zero-return MD bins remain in the count
audit and their conditional moments remain undefined.

The momentum convention matches the MD mean tangential velocity
by construction at each fitted beam state. The corresponding change
in tangential variance follows from the CLL relation
`alpha_t,energy = sigma_t (2 − sigma_t)`. It therefore also changes
the predicted reflected energy. At a fixed incident state the CLL
normal and tangential draws are independent, while the MD library
retains the joint velocities. Compare covariance and joint bin
probability alongside the marginal means to resolve this difference.

### Results, 19 December 2026

All 42 linked controls completed, representing 1,050,000 impacts.
The replay checked every case's wall-event and force files and found a
maximum statistical moment error of 2.952 standard errors, a maximum stress
closure residual of 4.912 × 10⁻¹¹ Pa and a maximum wall-power closure
residual of 7.079 × 10⁻⁸ W. The original plotting step encountered
an older Matplotlib tick-label API. The corrected replay retained
the verified original particle outputs and regenerated the figures.
[Build and execution record](../test_output/srcOrbiter/goce-chen-arpt-phase3-20261219/build/build-receipt.json)
· [Replay log](../test_output/srcOrbiter/goce-chen-arpt-phase3-20261219/replay.log).

| CLL control | Median absolute tangential impulse residual / incident momentum | Median absolute normal impulse residual / incident momentum | Median absolute wall energy residual / incident energy | Median joint total variation |
|---|---:|---:|---:|---:|
| SPARTA convention | 0.11034 | 0.01511 | 0.11384 | 0.77072 |
| Momentum convention | 0.000253 | 0.01608 | 0.18523 | 0.81432 |

The table aggregates the 21 nonempty MD bins for each control. The
same-table momentum convention removes most of the mean tangential
impulse residual by construction. Its median energy residual grows
from 11.38% to 18.52% of incident energy, and the binned joint
angle–energy distribution remains substantially different.
[Reference table](../test_output/srcOrbiter/goce-chen-arpt-phase3-20261219/comparison/md-reference.csv)
· [AMPS comparison](../test_output/srcOrbiter/goce-chen-arpt-phase3-20261219/comparison/cll-comparison.csv)
· [Residual figure](../test_output/srcOrbiter/goce-chen-arpt-phase3-20261219/comparison/chen-arpt-cll-residuals.pdf)
· [Joint-distribution figure](../test_output/srcOrbiter/goce-chen-arpt-phase3-20261219/comparison/chen-arpt-joint-anchor.pdf).

## Filinov low-energy reference

The driver extracts the Table 2 residence results from Part I and
the Table 2 trapped, quasi-trapped and initial sticking probabilities
from Part II directly from the pinned PDFs. The 80 K lifetimes are
lower limits. The 190 K and 300 K residence estimates retain their
printed statistical error column. The initial sticking counts
trapped plus quasi-trapped near the first bounce. Keep this observable
separate from the Chen finite-record nonreturn fraction. The linked
CLL plate has no residence-time or quasi-trapped state. An AMPS
residence comparison is pending a wall model that represents those
states and their time dependence.
[Part I](https://doi.org/10.1088/1361-6595/aac61e)
· [Part II](https://doi.org/10.1088/1361-6595/aac620).

## Reproduction

In an isolated checkout, copy `input/test/flat-plate-scattering.input`
to `input/test/chen-arpt.input` and replace `SpeciesList=H2O` with
`SpeciesList=Ar`. In that checkout change only the Ar mass to
`6.633525192e-26` kg in `input/species.input`. Set `plate_geometry`
to the absolute path of `srcOrbiter/test/flat-plate`.

```bash
./Config.pl -application=test/chen-arpt -spice-path=nospice -spice-kernels=nospice \
  -amps-test=on -openmp=off -model-data-path="$plate_geometry"
make -j4 amps LINK_SWMF_SHARED_LIB=on
```

From the source checkout use a fresh output directory and pass the
isolated executable's absolute path. Omitting `--amps` produces
the source audit and the reusable run deck. Add `--replay "$linked"`
to recheck and replot a completed run. The PDF, source data, script
and executable hashes are recorded in the output provenance.

```bash
/usr/bin/python3 -B srcOrbiter/tool/goce_chen_arpt.py "$out" \
  --filinov-source /data/vtenishe/goce/raw/gas-surface-interaction/filinov \
  --amps "$ar_amps"
```
