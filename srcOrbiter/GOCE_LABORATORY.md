# Laboratory gas–surface comparisons for GOCE

## Nitrogen molecular beams

Read all 40 N₂ rows from NASA TP-3701 Tables 5–8 and 21–24 at
1,870 and 3,180 m/s and at 0°, 25°, 50°, 75° and 85° from the
surface normal. Preserve the reported precision, NASA table numbers
and signed mean scattering angles. The four specimens are the ISS
solar array material, SiO₂-coated Kapton, bare Kapton and Z-93-coated
aluminum. The companion paper reports room-temperature samples with
no special preparation or cleaning. It describes a supersonic nozzle,
5% N₂ in H₂ at stagnation, TOF-measured beam mean speeds and a
separate reduction of the N₂ contribution from the mixture. The
reported coefficients describe N₂ after that reduction. The 5% is
not the N₂ fraction in the beam incident on the sample. No additional
carrier correction is applied to those coefficients. Retain Table 65
as an apparatus and carrier sensitivity check on the 1,870 m/s solar
array series. It shares its H₂-carrier measurements with Table 5.
[NASA TP-3701](https://ntrs.nasa.gov/citations/19980003332)
· [Cook et al. 1998, experimental methods](https://doi.org/10.1103/PhysRevE.58.492).

### Comparison rules

Let `V` be the magnitude of the flux-weighted incident mean velocity,
`N` the incident molecule rate, `m` the molecular mass, `n` the
outward normal and `t` the incident tangent. Equations 3–6 give
`f_n = −F·n / (N m V)` and `f_t = F·t / (N m V)`. Both use force
on the wall. The denominator already counts molecules that reach the
specimen. An additional factor of `cos(theta)` or `1/2` would change
the coefficients. The mean outgoing normal and tangent, divided by
`V`, follow from `f_n − cos(theta)` and `sin(theta) − f_t`.

- Specular reflection has `f_n = 2 cos(theta)` and `f_t = 0`.
  Fully diffuse reflection has `f_t = sin(theta)` at any wall
  temperature. These relations depend only on the incident flux means,
  because the specular map is linear in velocity and the diffuse
  kernel has zero mean outgoing tangent.
- A single Maxwell diffuse probability or CLL tangential momentum
  accommodation `sigma` requires the same `f_t / sin(theta)` for all
  oblique angles on a given specimen. Test the existence of a common
  value using the physical interval `[0,1]` for Maxwell and `[0,2]`
  for CLL. Report within-speed and joint-speed results. This is an
  interval compatibility test for a necessary condition.
- Fully accommodated diffuse reflection requires `V (f_n − cos(theta))`
  to be constant for a specimen at one wall temperature. This checks
  normal-pressure shape within each speed series without prescribing
  an exact surface temperature. A common positive speed within the
  intersections is sufficient only for this shape check.
- Compare the point predictions with the published engineering
  uncertainty estimate of ±10% of each nonzero coefficient, padded
  by half the last printed digit. Normal-incidence tabulated zeros
  are symmetry entries and receive zero uncertainty in the shear
  scoring convention. Intersect the implied parameter intervals to
  evaluate the model-family checks. Include 85° throughout and repeat
  the shape and count summaries through 75°, because NASA discusses
  85° alignment sensitivity. The envelope has no stated confidence
  level or covariance model. These checks do not assign a p-value.

For linked controls, replay the normal, oblique and near-grazing
kinematics in the archived one-rank N₂ production plate fixture.
Predeclare independent analytical checks of velocity and translational
second moments and event-to-force closure. For the direct Nocilla
option, take the drift speed, drift angle and effective outgoing
temperature from Tables 37–40 and 53–56 and integrate the flux-weighted
half-range drifting Maxwellian independently. This tests reproduction
of the publication's same-data fit. The drift angles below zero are
outside the range of the production parameter parser and are retained
in the numerical reference. Use 300 K as a fixture input only for the
specular, diffuse, Maxwell and CLL controls, with the model-free and
wall-temperature-independent results described above used for the
measurement comparison. This fixture input does not specify the
specimen temperature. Preserve all seeds, cases and outputs.

### NASA results

| Specimen | Diffuse shear within envelope, oblique rows | Fixed Maxwell/CLL shear at 1,870 m/s | Fixed Maxwell/CLL shear at 3,180 m/s | Fixed shear across both speeds |
|---|---:|---|---|---|
| ISS solar array | 1 / 8 | Incompatible | Incompatible | Incompatible |
| SiO₂-coated Kapton | 0 / 8 | Incompatible | Incompatible | Incompatible |
| Kapton | 0 / 8 | Compatible | Incompatible | Incompatible |
| Z-93-coated aluminum | 8 / 8 | Compatible | Compatible | Compatible |

Specular shear falls outside the published envelope at all 32 oblique
settings. The specular normal coefficient lies inside the envelope in
2 of 40 rows. All eight individual speed and specimen series admit a
common outgoing normal speed within the envelope. This normal-shape
result has limited power under the reported force uncertainty, and
agreement on normal shape does not establish diffuse shear or the
specimen temperature. Repeating the analysis through 75° changes the
1,870 m/s solar array and coated Kapton to fixed-shear compatible.
The cross-speed conclusion stays the same. At 85° the published
helium and hydrogen carrier contrast for the solar array is 10.7%
in shear and 26.6% in normal force. The absolute coefficient changes
are 0.056 and 0.090 respectively. These are differences between two
reductions, with one H₂ series repeated in Table 5. They inform the
alignment and systematic-error sensitivity. They are separate from
the normalized incident speed used in the plate calculation. The
nominal force envelope is an engineering estimate. The two reductions
share apparatus and the report gives no covariance or angle-specific
uncertainty model, so the carrier contrast remains a separate check.

A nonempty common-speed interval can require a physically implausible
diffuse wall temperature. The 3,180 m/s solar-array series requires
an outgoing normal speed of at least 872.53 m/s. Full accommodation
would require at least 1,633 K using `T = 2 m V_n² / (pi k)` for N₂,
well above the stated room-temperature conditions. This is the lower
temperature limit implied by the fully diffuse model for that shape.
The separate diffuse shear test and room-temperature description
provide additional physical constraints.

The Nocilla quadrature uses the printed `U`, `theta_u` and model `T_s`.
The reduced force coefficients inferred from its velocity moments
and those tabulated in the same report differ by at most 0.00274 in
shear and 0.00902 in normal pressure. The maximum normal difference
occurs at the 3,180 m/s solar-array normal incidence condition. Its
printed model temperature is 318 K and its printed dimensionless
speed `S` is 2.06. The independent value from the printed `U` and `T_s`
is 1.846. Three Z-93 fast-beam `S` entries also differ from the value
computed with the printed `U` and `T_s` by more than 1.5%. Preserve
all the inputs as printed. The four signed negative drift angles for
Z-93 at 3,180 m/s and oblique incidence enter the numerical quadrature.
Their production comparisons are **SKIPPED**. The material and
parameter validation of a temperature-dependent kernel is also
**SKIPPED**. The exact specimen temperatures and independently
prescribed specimen and gas parameters are unavailable. A nonlinear
kernel applied across a finite beam also needs the incident velocity
and angular distributions and grazing acceptance characteristics.

The [force figure](../test_output/srcOrbiter/goce-nasa-n2-20261221-readback/nasa-n2-force-coefficients.pdf)
shows the two measured components and the independent evaluations of
the published Nocilla model. The
[shape figure](../test_output/srcOrbiter/goce-nasa-n2-20261221-readback/nasa-n2-shape-constraints.pdf)
shows the two parameter-free shape diagnostics. The plotting scripts
also produce vector EPS and 360 dpi PNG with the same filenames.

## O–silica transverse distribution

For an incident beam with zero transverse velocity, the standard
flat-wall CLL law draws a centered transverse Gaussian with variance
`k T_w sigma_t (2 − sigma_t) / m`. The production momentum
accommodation `sigma_t` is in `[0,2]`. Diffuse re-emission reaches
the upper variance `k T_w/m`. The zero-variance component is a point
mass at zero. A fixed-probability mixture of reciprocal normalized
kernels at the same temperature and with a common frame preserves
detailed balance by linearity. For the single fixed state in Figure 8
the following bound also applies to arbitrary nonnegative mixture
weights. That pointwise statement alone does not establish reciprocity
for incident-dependent weights.

For two transverse speeds with `|x_far| > |x_near|`, each nonzero-width
component obeys

```text
p(x_far) / p(x_near) ≤ exp(−(x_far² − x_near²)/(2 sigma_wall²))
sigma_wall = sqrt(k T_w / m)
```

Multiplying through by the near density and summing proves the same
inequality for the mixture. A pure point mass makes no far-tail
contribution. In the Figure 8 readback use the closest-to-zero point
in each series as that series' denominator. A single scale factor for
either series cancels. Evaluate every readable point at `|x| ≥ 2 km/s`
whose raster interval lies above zero. Use the nearest possible
absolute tail speed, the farthest possible near speed, the lowest tail
ordinate, and the highest near ordinate. These choices maximize the
mixture bound and minimize the digitized ratio.

The documented beam is atomic O at 5 eV and 60° from the outward
normal on amorphous silica at 675 K, with transverse incident velocity
zero in the published model frame. This gives `sigma_wall = 0.5923 km/s`.
The 186 eligible blue points of the published DCLL trace and three
readable MD markers exceed the pointwise bound. The Figures 8 ordinate
is labeled PDF and the readback preserves the approximately peak-scaled
values. The source does not give a histogram grid, sample arrays, or a
separate normalization prescription. Each ratio is computed within a
series, and the blue pixel columns are correlated. The three red
markers are a raster-readable subset of the MD results. Figure 8 is a
computational comparison without laboratory detector integration.

| Readable MD transverse speed | Lower digitized ratio | Upper pointwise thermal-mixture ratio | Extra half-width needed to lose the conservative exclusion |
|---:|---:|---:|---:|
| 3.155 km/s | 0.27538 | 1.90 × 10⁻⁶ | 1.290 km/s |
| 3.514 km/s | 0.20343 | 6.98 × 10⁻⁸ | 1.454 km/s |
| 4.649 km/s | 0.02308 | 1.82 × 10⁻¹³ | 1.897 km/s |

The width column expands both raster support intervals by the same
additional half-width, then evaluates the inequality at the two closest
allowed absolute speeds. It bounds any positive normalized bin average
whose support is contained in those intervals. The sum of a bin
half-width and a bound on unrecorded transverse drift can be used the
same way by the triangle inequality. No such correction is applied to
the published markers. A point-density interpretation excludes these
same-frame mixtures. An interpretation as sufficiently narrow bin
averages gives the same conclusion. Absolute histogram validation
remains **SKIPPED** pending the underlying bin definitions and samples.
Allowing local tilted surfaces or cross-plane drift changes the class
of kernels in the proof. That wider class needs its own reciprocity and
beam checks. The separate equilibrium second-moment failure of Appar's
fixed velocity-addition formulation still applies.
[Appar and Poovathingal, Figure 8 and Table 3](https://doi.org/10.1016/j.ast.2025.111550)
· [Original readback and equilibrium check](GOCE_DCLL_BEAM.md)
· [Ratio figure](../test_output/srcOrbiter/goce-dcll-certificate-20261221-final/dcll-transverse-mixture-bound.pdf).

## 3D-RAW anisotropic finite-well check

The new standalone test calls the existing 3D-RAW sampler in a fixed
material frame. It uses the FEP and Alodine Figure 14 slope parameters
and normal accommodations, atomic O and a wall at 373.15 K. The well
depths are prescribed controls of 0 and `2 kT_w`. These shallower wells
allow complete equilibrium trajectories and test the influence of the
potential boundary. They do not reproduce the 45.0 and 32.5 kJ/mol
Figure 14 wells. Each run draws 240,000 incidents from the equilibrium
flux and records the true outgoing state of every completed history.
The RNG uses independent seeded `mt19937_64` streams for the incident
flux and wall history. The incoming/outgoing reversal follows the
specimen axes, including reversal of both tangential components.

Partition outward velocity by the two tangential signs and the median
flux normal energy `kT_w ln(2)`. The eight marginal probabilities are
exactly `1/8` at equilibrium. For the outward reversal of the incident
velocity `u=−v_in` and the outgoing velocity `v_out`, detailed balance
requires equal joint probabilities for `(u in bin i, v_out in bin j)`
and the reverse pair. Each of the 28 unordered pairs uses the standard
error of one signed per-incident indicator, with a minimum 100 paired
events. The numerical gate is six sampling standard errors plus an
absolute `2e−6` accumulation allowance. A run with unresolved paths
cannot score the pair tests. This finite partition checks joint normal
energy and azimuth under reversal. Passing it is a necessary check of
microscopic reversibility on the tested cells.

All 144 checks on 960,000 production-sampler trajectories passed with
all paths escaped. There were no sampling errors. With the finite
well the sampler averaged 6.36 and 6.38 returns at the potential
boundary per incident for the FEP and Alodine cases, respectively.
The strongest absolute residual was 2.721 standard errors over all
four cases. As a negative control, align the local principal direction
to each incident tangent and rotate the result back to the same
macroscopic frame before binning. For zero-well FEP this control
failed nine checks, including two bidirectional flow tests. The
largest deviation was 8.505 standard errors. This isolates a
velocity-dependent orientation error that a single energy comparison
can miss. The result does not identify the cause of the discrepancy
at normal incidence in Jorge Figure 14. Exact beam inputs, potential
step treatment and estimator conventions for that calculation remain
needed. A pressure or residence comparison at the production beam
conditions remains **SKIPPED**.
[Figure 14 reproduction](GOCE_RAW3D_FIGURE14.md)
· [Production sampler](../src/models/surface/SurfaceRaw3D.h)
· [Measurements and negative control](../test_output/srcOrbiter/goce-raw3d-laboratory-20261221-final).

## Scope of the other laboratory evidence

| Reference | Available comparison | Limitation |
|---|---|---|
| NASA CR-66785, 8–200 eV N₂ on Echo and Explorer materials | Complementary beam-direction momentum from the original figures | One projection does not identify normal and tangential force separately. Integrating the reported curve for a sphere does not add an independent measurement. The panel materials and energy ranges differ from TP-3701. |
| Goto O on AO-exposed BSF-30 | Digitized in-plane angular flux, incident energy spectrum and TOF traces with the vacuum flight-path response verified | Absolute scoring needs the specimen-specific wall law, actual wall temperature, joint incident speed and arrival times, detector acceptance and scale. The relative ordinate and published corrections are preserved. |
| Minton O on polished R-plane sapphire and Hocker O–alumina MD | Minton TOF readback and Hocker outcome proportions, at similar beam mean energy and nominal 70° incidence | The specimen temperatures differ, 677 K versus 300 K. The required detector-conditioned return velocity sample and matched surface preparation are unavailable. |
| Xu/Jorge O on FEP and Alodine | Figure readbacks, a fit reproduction comparison and the fixed-frame equilibrium and natural-escape analyses | The published fit used these beam data. Exact specimen azimuth, joint numerical flux/energy records and the Figure 14 long-path postprocessing remain unresolved. |
| Chen Ar–Pt | 25 native MD conditions and 50,251 recorded return triples, with the same-table CLL moment comparison on 21 nonempty cells | Unreturned histories do not supply a final velocity or a physical residence time. Four zero-return cells retain undefined conditional moments. The fit uses the same event library. |
| Filinov Ar–Pt(111) | 17 native residence estimates including two lower limits, and 36 trapped/quasi-trapped/initial sticking probabilities | The AMPS instantaneous CLL and current 3D-RAW collision count contain no clock or adsorbed state. Comparison requires explicitly evolving trapped and quasi-trapped populations at the documented gas, wall, energies and classification time. |

A 3D-RAW computational cutoff counts unsuccessful numerical escape by a
specified number of impacts. Jorge's thermal branch comes from a fit to
angular flux and energy, Chen's nonreturn is defined by the recorded MD
surface crossing, and Filinov reports distinct early-time trapped and
quasi-trapped states and later residence times. Their denominators and
event criteria must stay with their own experiments and calculation
protocols. A geometric sequence of impacts contains no physical
elapsed time without distances and in-well dynamics. The PANTERA
fixed-count re-emission transfer also fails the existing detailed
balance check. Those observations support diagnostic constraints on a
future residence model. They do not supply one to the present wall
sampler.
[NASA CR-66785](https://ntrs.nasa.gov/citations/19690017577)
· [Oxygen beam operator](GOCE_OXYGEN_BEAM.md)
· [Chen and Filinov benchmark](GOCE_ARPT_BENCHMARK.md)
· [3D-RAW cutoff study](GOCE_RAW3D_THERMALIZATION.md).

### DRIA convention A used by the GOCE benchmark

The archived GOCE comparison prescribes the convention-A coefficient
`α_E = 0.82`. The per-particle re-emission temperature satisfies
`3 k T_r / 2 = (1 − α_E) E_i + α_E 3 k T_w / 2`. An effusive
Maxwellian carries mean outgoing energy `2 k T_r`, so the conditional
mean is `0.24 E_i + 1.64 k T_w`. The law approaches a high-energy
effective accommodation of `0.76`. At wall equilibrium the incoming
flux has mean `2 k T_w`. The outgoing flux then has mean `2.12 k T_w`,
a 6% excess. Preserving the equilibrium flux is necessary for detailed
balance, so convention A at 0.82 fails that physical check. The
declared empirical DRIA law remains a GOCE drag benchmark under its
historical convention. A reciprocal, material-specific law still
requires independent parameters for the relevant species, surfaces
and conditions.
[DRIA formula and numerical verification](../studies/spacecraft_drag/notes/DRIA_DEFINITION.md)
· [Scientific review](GOCE_SCIENTIFIC_REVIEW.md).

## Linked nitrogen plate discrepancy

The linked campaign used 20,000 impacts per case, one MPI rank and
one OpenMP thread on CPU 18. The archived N₂ fixture is based on
`3c67b1c32c2699467bd9dace9f0b2b04a0b5003e` with its saved changes,
GCC 9.4.0 and Open MPI 4.0.3. Its executable SHA-256 is
`0549203f298a7eee6178892eeabbe4fa2bc80af0a0ef80e4ca65abd4b941f1f7`.
The analytical replay verifies the supplied beam inputs and that each
production wall event moves outward. It checks the three first and
three second velocity moments, event-to-stress closure (normalized by
incident momentum flux), and event-to-power closure (normalized by
incident energy flux). The 48 finished cases passed all gates for
960,000 impacts. Maximum residuals were 3.622 standard errors,
`6.155e−13` of incident momentum flux, and `3.552e−13` of incident energy
flux. The next case, Nocilla on the solar array at 3,180 m/s and 0°,
logged `repeated wall impact in a single trial` and aborted. The final
15 configured cases did not start. This gives **48 PASS, 0 FAIL,
1 ERROR, 15 SKIPPED** for configured runs plus the four source fits
with unsupported negative angles. The initial sandboxed launch failed
during MPI socket initialization and completed zero cases. The repeated
impact occurred after MPI initialization in the external-sandbox run.
[Raw linked run](../test_output/srcOrbiter/goce-nasa-n2-20261221-linked)
· [Replay and status table](../test_output/srcOrbiter/goce-nasa-n2-20261221-partial-replay).

The legacy direct Nocilla and accommodation entry points normalize
`v − (v·n)n` whenever its magnitude is positive. The tangent vanishes
at exact normal incidence, but subtracting nearly equal floating-point
vectors can leave a residual with an appreciable **directional**
normal projection after normalization. The failing AMPS run archived
the first two front-face normals as `(0.8, 0.48000000000000004, 0.36)`
and `(0.8, 0.48, 0.36)` respectively. Compiled evaluation for the first
normal produced a tangent residual of `6.8212e−13 m/s` whose normalized
dot product with the normal is `0.97333`. The second gave zero residual.
The unphysical tangent contributes to normal motion when the kernel
adds the random tangent draw. For one or more sufficiently negative
tangential draws the nominally reflected particle points into the wall.
The mover then encounters another wall intersection in the same trial.

The diagnostic extracts and compiles the complete relevant function
bodies from both the current and archived sources. The resulting
translation units and result logs were identical. Its standalone
adapter uses the archived mass literal, the documented `mt19937`
algorithm and seed 370148, and samples the faces separately. It does
not execute AMPS particle allocation, the application RNG plumbing or
the mover. The draw indices and frequencies are illustrative of the
mechanism in that adapter. The first face produced 249 inward direct
Nocilla draws in 20,000, first at draw 38 and with a minimum normal
velocity of −608.0 m/s. Full Nocilla energy and momentum accommodation
produced 2,865 inward draws. The second face produced zero in both
controls. Schamberg normalizes the same residual. For a zero cone,
zero accommodation and a valid exponent of `0.01`, the affected face
returned a speed of 4,466.685 m/s in place of its prescribed 3,180 m/s.
The other face preserved the speed. The exponent of one passed the
speed check on both faces. A positive emission cone in Schamberg
rejects inward directions, yet sampling a distorted basis can still
change the speed and directional law.
[Current-source adapter output](../test_output/srcOrbiter/goce-nasa-n2-20261221-wall-basis/wall-basis-probe.log)
· [Archived-source adapter output](../test_output/srcOrbiter/goce-nasa-n2-20261221-wall-basis-archived/wall-basis-probe.log).

The shared production helper projects the incoming velocity onto the
two stored facet tangents. It forms the magnitude with `hypot` and
builds the direction from the normalized projections. Tangential
speeds at or below `16 ε |v|` are treated as exactly zero in the
accommodation solve and the Schamberg angular mapping. Here `ε` is
binary64 machine epsilon. This threshold covers accumulated roundoff
in two three-term dot products and their stored facet frame. Nocilla
retains uniform azimuth at normal incidence, and Schamberg's beam axis
is then the outward normal. The helper uses `n × t`; reversing a
normal during cut-face orientation can reverse the handedness of the
stored frame while preserving its orthonormal tangent plane.

The updated standalone probe checks both archived normals against the
corrected bodies and reproduces the defect with the archived bodies.
The corrected direct and full-accommodation Nocilla samplers both
produce zero inward draws on each face. Schamberg at zero inclination
and cone, including exponent `0.01`, restores the prescribed outward
speed of 3,180 m/s. The linked dispatcher regression adds the two
archived face normals, a rotated frame with opposite stored handedness,
axisymmetric drift and thermal moments, and resolved near-normal,
oblique and grazing controls. The repeated-impact guard remains active
in the linked nitrogen plate. The four unsupported negative Nocilla
angles require a separate parameter-domain and physics review.
The fresh linked gas–surface unit test passed 737 checks, including
108 for the new basis regressions. Its compiled RNG configuration
also selects Mersenne Twister.
[Linked wall regression report](../test_output/srcOrbiter/goce-phase3-audit-20261221-33GI0pCA/unit_test_gas_surface_interaction/tree/run_test_unit_test_gas_surface_interaction/gas-surface-interaction.report).

The rerun uses the original seeds 370100–370163 and starts with the
previously aborting case at seed 370148. The fresh N₂ build and native
unit fixture use the Mersenne Twister selected by their compile-time
input. Local face projections in the legacy diagnostic use the same
compiled Boltzmann constant and the same N₂ molecular mass. The linked
plate applies the existing five-standard-error acceptance criterion
and records a supplementary six-standard-error result. Its checker
verifies the resolved model, parameters, gas constants and upstream
state from the solver log and checks the rotated normal and tangential
velocities in the native wall summary. It reconstructs signed and
absolute normal and tangential force vectors, total wall stress and
translational power from the event velocities and exposure. The
fixture exports final velocities in its frame, with no impact-time or
per-hit facet-identifier record. Reconstruction uses the common nominal
plate frame and resolves vector closure to the numerical tolerance.

The linked retry of `nocilla-solar-array-3180-00` passed with seed
370148, all 20,000 requested impacts and zero absorbed. The maximum
moment residual was 0.816 standard errors. The signed wall coefficient
`f_n` was 1.289206, against 1.289022 for the independent Nocilla oracle.
The normalized event-to-stress and event-to-power discrepancies were
`2.42e−15` and `2.80e−15`, respectively. The native normal/tangential
component reconstruction closed within `7.13e−15` of incident momentum
flux. This verifies the fit implementation and the event accounting at
the previously failing condition. The fit is derived from the same
NASA force observations.
[Original failing case](../test_output/srcOrbiter/goce-nasa-n2-20261221-linked/runs/nocilla-solar-array-3180-00/run.log)
· [Verified retry](../test_output/srcOrbiter/goce-nasa-n2-basis-20261221-linked/normal-incidence-recovery.json).

The original and corrected campaigns have byte-identical wall event
records, wall summaries and force-component outputs for all 28
same-seed specular, diffuse, Maxwell and CLL controls. For the 16
same-seed Nocilla controls at oblique incidence and 1,870 m/s, the
largest per-event velocity-component difference was `6.82e−13 m/s`.
[Paired file hashes](../test_output/srcOrbiter/goce-nasa-n2-basis-20261221-build/unchanged-model-comparison.json)
· [Paired oblique Nocilla velocities](../test_output/srcOrbiter/goce-nasa-n2-basis-20261221-build/oblique-nocilla-comparison.json).

The first corrected serial dispatch was terminated externally with
exit 143 after thirteen cases passed. The next case had started and
its partial output remains in the first attempt. Execution segments
use the same executable and deck hash. They recheck complete earlier
case directories, then execute only pending cases in a fresh output
directory with the original seed. Each combined result row identifies
the directory supplying its native evidence. This infrastructure
interruption is separate from the original repeated-impact failure.
Later segments reuse the signature-keyed native mesh, face normals and
cell volumes after verifying that all completed cases yielded identical
files. The plate fixture reseeds after geometry initialization.
Subsequent complete runs rebuild all wall events and force tallies and
verify the geometry digests once more.
[First corrected dispatch log](../test_output/srcOrbiter/goce-nasa-n2-basis-20261221-build/dispatch-initial.log).

All 64 configured cases passed after resumption, representing 1,280,000
impacts with the original seeds and 20,000 impacts per case. The maximum
velocity-moment discrepancy was 3.622 standard errors. Maximum fractional
discrepancies in event-to-stress, event-to-power, native force-component
reconstruction and force-component-to-stress closure were `6.154e−13`,
`3.552e−13`, `1.166e−12` and `1.057e−13`, respectively, on their incident
scales. Four additional source fit rows remain **SKIPPED** because the
production Nocilla interface requires a nonnegative drift angle. These
checks verify sampled momentum and energy against analytical controls
and the native accounting. The nitrogen specimen model qualification
described above remains **SKIPPED**.
[Final case table](../test_output/srcOrbiter/goce-nasa-n2-basis-20261221-segment-07/n2-plate-controls.csv)
· [Run summary](../test_output/srcOrbiter/goce-nasa-n2-basis-20261221-segment-07/run-verification.json)
· [Artifact hashes](../test_output/srcOrbiter/goce-nasa-n2-basis-20261221-segment-07/run-artifacts.sha256).

## Reproduction commands

The laboratory analysis revision is `8ff141cce307ef30b5262a69fabe0623887e4b23`
with the laboratory files in the working tree. All analyst outputs use
fresh directories under `test_output/srcOrbiter`. The NASA source PDF
hash is `ed621db572dda52e18906d1a64df2f3e2a5205ef464c24fd29989780bcdc7ffa`.
The Figure 8 transverse readback hash is
`e521227c4a4b43febf3ca6d5367bd6bf611b85ef588cdc4a2e93964417e82c95`.
The Appar Table 3 file hash is
`ca3959b120fa165f592d8292a48463673d530f46de00b0cb1f765addf45cd3bd`.
The Jorge coefficient archive hash is
`1c39382dad3d25eadd8e3b5e4370411975db62df410feaa69fdf7725b8379eae`.
The DCLL and NASA analyzers verify their pinned files. The RAW test uses
the Fig. 14 slope parameters recorded above as explicit controls.

```bash
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/goce_nasa_laboratory.py "$readback"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/goce_nasa_laboratory.py "$linked" \
  --amps "$n2_fixture" --cpu 18
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/goce_nasa_laboratory.py "$replay" \
  --amps "$n2_fixture" --replay "$linked" --allow-incomplete
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/goce_nasa_laboratory.py "$segment" \
  --amps "$n2_fixture" --cpu 18 --resume "$linked" --max-new-cases 8
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/goce_dcll_laboratory_certificate.py "$certificate"
/usr/bin/python3 -B srcOrbiter/tool/goce_laboratory_wall_basis.py "$archived_face_normals" "$diagnostic"
/usr/bin/python3 -B srcOrbiter/tool/goce_laboratory_wall_basis.py "$archived_face_normals" "$legacy_diagnostic" \
  --surface-source "$legacy_surface_source" --expect-legacy-defect
g++ -std=c++17 -O3 -Wall -Wextra -Werror -pedantic -Isrc/models/surface \
  srcOrbiter/test/test_goce_laboratory_raw3d.cpp -o "$raw/test-raw3d-laboratory"
"$raw/test-raw3d-laboratory" > "$raw/reciprocity.csv"
"$raw/test-raw3d-laboratory" --incident-aligned > "$raw/incident-aligned.csv"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p '*laboratory*.py' -v
```

The saved N₂ executable and its configuration, changes, source and
build logs are in the [original plate build](../test_output/srcOrbiter/goce-gsi-p1-plate-20261217-oyf6FZl1).
The partial linked replay and the incident-aligned RAW negative control
return nonzero status with the documented runtime error or failed gates.
The independent experimental readback and publication figures were
published to the [GOCE data archive](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/nasa-tp3701-n2).

The corrected N₂ executable was built from an isolated snapshot of
`8ff141cce307ef30b5262a69fabe0623887e4b23` with the basis patch applied to
its source. The fixture configuration uses the normal
`input/test/flat-plate-scattering.input` with `SpeciesList=N2_NRLMSIS` in
its standalone application copy. The compiler was GCC 9.4.0. The
application has OpenMP off and the launch uses one rank pinned to CPU
18. The generated `rnd.h` records native Mersenne Twister. Use the
absolute private fixture geometry path for `plate_geometry`.

```bash
./Config.pl -install -compiler=gfortran -mpi -openmp=off
./Config.pl -application=test/goce-plate-n2 -spice-path=nospice -spice-kernels=nospice \
  -amps-test=on -openmp=off -model-data-path="$plate_geometry"
make -j2 amps LINK_SWMF_SHARED_LIB=on
```

The N₂ executable hash is
`7f8020dc670224724a6262139989ab265b425f3a761e4f6367285704d2483833`.
The regenerated 64-case deck matches the earlier deck byte for byte,
SHA-256 `1b89c980d41a8fceab1120cdc3c027b4b53ec366af0110ce90dcb3589524a66b`.
[Corrected build and source receipts](../test_output/srcOrbiter/goce-nasa-n2-basis-20261221-build).
