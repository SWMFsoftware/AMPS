# Fixed 2:1 Maxwell operator witness

The local AMPS mesh probe exercises its regular bounded 2:1 tree construction and writes a global x-fastest finest-tile level map. The offline witness reconstructs the physical leaf cells from these labels, checks exact coverage, and applies periodic identification to that geometry for a particle-free model. Distances use the mesh probe's normalized length, with a half-unit finest tile. Periodic identification is a choice for the matrix experiment. The bounded AMPS mesh probe itself advances no fields.

Let (P) prolong independent electric corner values onto hanging corners by trilinear interpolation. At every leaf centre, the derivative in direction (d) uses the difference of the four-corner means on the two opposing planes divided by the leaf width. Write (C_P=CP) for the resulting Faraday curl. With leaf volumes (V_B), the candidate Ampère curl is (A_B=G_E^{-1}C_P^T V_B). The positive diagnostic metric (G_E) is formed by adding (V/8) at each leaf corner and reducing the weights to independent nodes with (P^T). Both vector metrics use the same weights for each field component. This choice makes the vacuum curl work cancel in the volume-weighted field energy. The arithmetic check does not determine the electric metric to use in a production AMR operator.

The weak magnetic divergence uses the negative volume-weighted transpose of the prolonged scalar gradient. Electric divergence differentiates the three prolonged components on each leaf. The witness measures (D_B C_P) and (D_E A_B) separately, in inverse squared normalized length. It matches sparse actions to independent direct plane differences and corner scatter. It checks constant and affine interpolation, then deliberately omits a hanging-node weight, omits the hanging-node transpose contribution, and duplicates a leaf owner. The unrefined periodic control must close both divergence identities to the arithmetic limit. The refined run reports its actual defects and the location of the maximum row. The existing AMPS nonuniform-mesh refusal remains a separate linked test.

Build `test/gc-center-halo-amr-norm` through the normal AMPS configuration path. Run `mpiexec -n 1 /path/to/amps --amr-mesh-only` and `mpiexec -n 4 /path/to/amps --amr-mesh-only` in distinct output directories. Then run from the source root.

```sh
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B \
  test/srcGCUniformOscillation/oracle/fo_amr_maxwell_operators.py \
  /path/to/one-rank/mesh-levels.txt /path/to/four-rank/mesh-levels.txt \
  /path/to/new/operators.json
```

The December 7 model used 448 coarse leaves, 512 fine leaves, 828 independent corners and 288 constrained corners. Its interpolation, direct-action, work and fault checks passed. The refined magnetic and electric divergence identities failed with maximum entries 0.08333 and 0.94896. The uniform controls were exactly zero. The proposed composite operator needs a compatible divergence/curl design or an independently frozen convergence budget before a linked wave test. No particle crossing, live refinement or production AMR qualification is scored by this evidence. [Local matrix and fault receipts](../../test_output/gc_pic/fo-local-closeout.trEm8O5A/amr/operators-final.json)

## Two-sided compatible reference

Scale the curl to Euclidean coordinates with the electric metric and leaf volumes. In these coordinates the divergence maps are $L_E=D_EG_E^{-1/2}$ and $L_B=D_BV_B^{-1/2}$. Write $\bar C=V_B^{1/2}C_PG_E^{-1/2}$. Compute orthonormal bases $Q_E,Q_B$ of the two row spaces with SVD, then project

\[
\bar C'=(I-Q_B^TQ_B)\,\bar C\,(I-Q_E^TQ_E).
\]

The left factor enforces $D_B C'=0$. The right factor enforces $D_E A'=0$ when Ampère uses the weighted adjoint of the same $C'$. Orthogonal projection gives the smallest Frobenius change in the energy coordinates among matrices with these constraints. It solves a dense reference problem with no restriction on the distances coupled by the matrix.

```sh
OPENBLAS_NUM_THREADS=2 /usr/bin/python3 -B \
  test/srcGCUniformOscillation/oracle/fo_amr_compatible_curl.py \
  /path/to/one-rank/mesh-levels.txt /path/to/four-rank/mesh-levels.txt \
  /path/to/new/compatible.json
```

In the fixed geometry, the original magnetic defects affected 54 face, 36 edge and eight corner nodes. The electric defects affected 240 face, 144 edge and 64 corner leaves. All rows classified as away from the interface were exact. The two-sided reference reduced the maximum magnetic and electric defects to $3.18\times10^{-15}$ and $1.68\times10^{-15}$ in inverse squared normalized length, with a work mismatch of $1.34\times10^{-14}$ in the deterministic vector control. The uniform curl changed by at most $2.78\times10^{-16}$ per entry. A magnetic-only projection left the electric defect at 0.949.

The projection changed roughly 5.69 million entries farther than two coarse cell widths from their row centres, out of 7.08 million changed entries on this mesh. Removing the distant changes restored magnetic and electric defects of 0.0659 and 0.0343. The change to the curl of the smooth transverse test fields was 0.60% and 6.42% of the continuum curl norm for the axial and oblique modes. These are diagnostic field changes. The projection supplies a compatibility reference for future local interface work. [Projection, localization and truncation results](../../test_output/gc_pic/fo-compatibility-followup.tgIsHrun/amr/result.json)

## Compact interface coefficient trial

The trial fits the curl coefficients directly within a fixed neighbourhood. It uses the same two rank-layout receipts, hanging-node prolongation, energy metrics and divergence maps as the dense reference. In each arm the magnetic row centre must lie within the given periodic Chebyshev radius of a level-jump vertex. Each changed coefficient must also connect that centre to an independent electric corner within that radius. The two arms use two and three finest tiles, or one and one and a half coarse cell widths. The fit includes every field-component pair and retains the original coefficients outside this support. It assembles the constraints globally on this frozen geometry. The resulting matrices have compact actions, while coefficient construction for arbitrary patches remains open.

For each support the fit assembles linear equations for

\[
D_B(C_P+\Delta C)=0,\qquad
D_EG_E^{-1}(C_P+\Delta C)^T V_B=0.
\]

Both the Faraday and weighted-adjoint Ampère curls must also annihilate constants and return $\hat e_d\times\hat e_j$ for the affine input $x_d\hat e_j$. Each row uses a locally unwrapped coordinate offset to represent that input on the periodic geometry. The fit uses column-equilibrated sparse least squares. The scorer reconstructs the actual sparse operators and checks the two identities, the constant and affine moments, and field work with the existing $2\times10^{-13}$ arithmetic criterion. It reports separate defects for interface face, edge and corner rows and rows away from those geometric features. Smooth analytic modes give curl-error measurements for the trial. The linked wave gate has its own propagation and reflection criteria.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /usr/bin/python3 -B \
  test/srcGCUniformOscillation/oracle/fo_amr_local_curl.py \
  /path/to/one-rank/mesh-levels.txt /path/to/four-rank/mesh-levels.txt \
  /path/to/new/compact.json
```

A completed fit writes its receipt and returns exit 1 if either candidate misses the arithmetic criterion. Use `--radius 2` or `--radius 3` to run the fits in separate processes. The uniform control has an empty change support and exercises the original uniform curl and its adjoint. At the iteration cap, the fit gives the measured residual of that candidate. An infeasibility claim requires independent certification.

Both compact trials failed. The uniform control reproduced the original matrix exactly and passed both identities, the constant and affine checks, and the weighted work check.

| Stencil | Nonzero curl entries | Magnetic / electric divergence maxima | Faraday / Ampère constant defects | Faraday / Ampère affine defects | Work defect |
|---|---:|---:|---:|---:|---:|
| Native refined witness | 46,080 | 0.08333 / 0.94896 | 0 / $5.55\times10^{-16}$ | 0 / 0.06667 | $5.55\times10^{-15}$ |
| Radius two | 186,480 | 0.01721 / 0.03739 | 0.02029 / 0.05946 | 0.09868 / 0.02892 | $4.00\times10^{-15}$ |
| Radius three | 796,200 | 0.001128 / 0.003265 | 0.000679 / 0.000540 | 0.000948 / 0.000507 | $2.66\times10^{-15}$ |

The radius-three band covers 952 of 960 leaves on this particular periodic mesh. Both candidates left divergence defects at faces, edges and corners and introduced defects on rows whose geometry is classified as away from the interface. The relative curl errors of the analytic axial and oblique fields were 3.78% and 26.75% with the native refined witness, 8.42% and 32.98% at radius two, and 8.50% and 36.04% at radius three. Both compact fits preserved the adjoint work identity and degraded the smooth consistency checks. Both trials reached the 1,600 iteration cap. The existing prolongation, energy metrics and divergence definitions were held fixed. The linked AMR wave and particle gates remain SKIPPED. [Trial card](../../test_output/gc_pic/fo-amr-local-stencil.EKe8hFSr/card.md) · [Radius two](../../test_output/gc_pic/fo-amr-local-stencil.EKe8hFSr/radius-2-final.json) · [Radius three](../../test_output/gc_pic/fo-amr-local-stencil.EKe8hFSr/radius-3-final.json)

For the original packed system $A\delta=b$, a dual vector $y$ gives a diagnostic coefficient bound. A fit meeting the maximum equation residual $\epsilon$ must have $\|\delta\|_\infty\|A^T y\|_1\ge |y^Tb|-\epsilon\|y\|_1$. Using the attained residual as $y$, the radius-two double-precision estimate was about 72.3 for $\|\delta\|_\infty$, compared with 1.125 for the largest original coefficient. For radius three it fell to 0.071, below the fitted change of 0.843. The estimates apply to these systems and dual vectors. A claim for a different metric, divergence pair or support requires its own analysis.

## Tensor-product edge and face transfer prototype

The prototype uses electric line integrals on oriented edges and magnetic
fluxes through oriented faces. The associated scalar unknowns are point
values and volume integrals. Each hexahedral leaf has quadratic nodal
polynomials in one-dimensional factors and linear integral polynomials.
For example, the x component of the edge basis has degrees `(1,2,2)`
and the x component of the face basis has degrees `(2,1,1)`. The two
integral polynomials integrate to the identity on the two half intervals
of a leaf. Taking differences of nodal values therefore gives the
coefficient of the derivative in the integral basis. This is a
tensor-product discrete de Rham complex. [Finite element exterior calculus](https://arxiv.org/abs/0906.4325)

For each degree, `P[k]` maps independent degrees of freedom to the leaf's
local degrees. A shared entity of the same size has one owner. A hanging
edge or face uses the integral of the coarse trace polynomial over the
fine edge or face. The scalar transfer uses the point value of the same
coarse tensor polynomial. The two coarse traces agree on intersections
because their shared degrees identify the same polynomial restriction.
The incidence matrices use oriented differences of these integrals.
For each degree, the code assembles the global derivative from the
representative rows and checks all leaf incidences against it.

```text
d[k] P[k] = P[k+1] D[k]
G = D[0], C = D[1], D = D[2]
C G = 0, D C = 0
```

With the exact-volume L² metrics `M1` and `M2`, the Faraday and Ampère
spatial pair is `dot B = -C E`, `dot E = inv(M1) C^T M2 B`, with
normalized light speed. The weak electric divergence is proportional to
`G^T M1`. Its product with the Ampère operator is
`G^T C^T M2 = (C G)^T M2`. The energy rate cancels between
`E^T M1 dot E` and `B^T M2 dot B` for zero external load. Both metrics
are restrictions of positive leaf Gram matrices. The global transfer
includes an identity row for every independent degree, so the resulting
metrics are positive definite. The exact rational tensor Gram is checked
independently against Gauss integration and local Cholesky factorization.
The analytic bounded Ampère cases prescribe the boundary term
`integral e dot (B cross n)`, with `n` the outward normal.

The standalone fixture uses the normalized cube `[0,2)^3` and a fixed
refined octant `[0,1)^3` at two spacings. This exposes coarse cells that
touch the interface along faces, edges and a corner. It includes a
uniform control. The analytic tests use independent integrated
constant and affine fields and an oblique smooth mode. Halving the mesh
spacing keeps the physical refined octant fixed.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /usr/bin/python3 -B \
  test/srcGCUniformOscillation/oracle/fo_amr_cochain_transfer.py \
  /path/to/fresh/cochain-result.json
```

The final prototype passed all ten checks. The three transfer
commutators, curl of gradient and magnetic divergence of curl were
exactly zero. Summing fine edge/face integrals reproduced all 30/12
base and 108/48 finer coarse interface degrees exactly. The maximum
metric-dual electric identity defect was $1.39\times10^{-15}$.
Relative field-work discrepancy was at most $3.03\times10^{-15}$.
Constant and affine curls met the original $2\times10^{-13}$ limit in
all regions, with a worst error of $5.78\times10^{-15}$. The hanging
edge coefficient fault and modified
interface curl incidence produced defects of 0.15625 and 0.25,
respectively. The first execution isolated a numerical cancellation in
the constant-field Ampère test on the finer mesh. The initial Gaussian
assembly of polynomial mass and prescribed boundary loads gave
$2.50\times10^{-13}$. The final execution evaluated the same
polynomial integrals from their rational moments with extended
precision before the double-precision solve. The tolerance and
physical fields were held fixed.

| Relative smooth curl error on the whole domain | Base | Finer | Reduction |
|---|---:|---:|---:|
| Faraday, integrated edge data | 2.660% | 0.804% | 3.31 |
| Ampère, metric-projected face data | 1.619% | 0.403% | 4.02 |
| Ampère, directly interpolated face data | 1.895% | 0.472% | 4.01 |

Both scored smooth errors are below the frozen 10% base limit and
decrease by more than two when halving the spacing. The directly
interpolated face diagnostic compares divergence against the analytic
volume integral. Its maximum integrated error falls from
$1.75\times10^{-3}$ to $1.20\times10^{-4}$ on the mixed meshes.
Independent smooth face interpolation can introduce a divergence
defect at a hanging trace. Magnetic initialization from a compatible
curl has the exact discrete identity `D C = 0`. The fine-region
Faraday error is 5.76% on the base mesh and 2.15% on the finer mesh,
above the corresponding whole-domain values.

This witness changes field storage relative to both the refined and
uniform AMPS ECSIM operators, which store vectors at corners and
centres. The metric-weighted transpose here is sparse, and application
of its inverse metric requires a separate solve. A linked variant
would need a consistent particle gather, its weighted transpose
current deposit, a charge map compatible with weak electric divergence,
and appropriate physical boundary loads. Linked AMR propagation, wave
reflection and particle crossings remain SKIPPED. [Frozen card](../../test_output/gc_pic/fo-amr-transfer.mAJKd6CQ/card.md) · [Results](../../test_output/gc_pic/fo-amr-transfer.mAJKd6CQ/result-verified.json) · [Initial cancellation receipt](../../test_output/gc_pic/fo-amr-transfer.mAJKd6CQ/result.json)

## Time-dependent vacuum packet at a fixed planar interface

The standalone time integrator uses the tensor edge and face fields above on
a slab refined isotropically by 2:1 over `10 ≤ x < 18` in a periodic
box of length 20. The incident pulse travels toward increasing x. The
coarse widths are 1/4 and 1/8, with matching uniform coarse and uniform
fine controls at each resolution. Wavelength, interface positions and
receiver planes are fixed in physical coordinates. Both timesteps, 1/40
and 1/80, run on each grid through time 15. Vacuum light speed, permittivity
and permeability are one. The 20 deterministic trajectories comprise
18,000 single-level or common two-level midpoint steps.

Each calculation retains all three-dimensional field components. Planar
translation symmetry allows one coarse repeat cell in each transverse
direction. The y-boundary degrees differ by the phase exp(i k_y h), while
z is periodic. Each fine leaf has half the coarse width in all three
directions, giving four fine faces per coarse face. The periods tile a
common physical cross section of size 5 by 1 at both angles. The solver
restricts the existing consistent mass matrices by the conjugate
transpose of these periodic identifications and checks the derivatives on
all copies. The two mixed meshes have 304 and 608 leaves per repeat cell,
respectively. Writing a star for conjugate transpose, the midpoint stage
solves

```text
(M1 + dt² C* M2 C / 4) E_mid = M1 E_n + dt C* M2 B_n / 2
B_next = B_n - dt C E_mid
E_next = 2 E_mid - E_n
```

The exact reference is a sum of 64 positive-x Fourier modes centered at
x=4 with Gaussian spectral weights and fixed carrier wavelength 1. The
normal carrier has direction (1,0,0), the oblique carrier (0.8,0.6,0).
The probe fields are E_z for transverse electric polarization (TE) and
−B_z for transverse magnetic polarization (TM). The launch superposes
both in a linear vacuum. For each mode the magnetic part of TE comes from
a primal curl and the electric part of TM from a metric-dual curl. The
complementary z components use analytical edge/face integrals. A complex
field encodes two real quadratures. The continuum mode frequencies are
computed independently of the discrete operator.

At x=7+1/32 and x=12+1/32, transverse Gauss integration extracts the
complex plane amplitudes at each timestep. With v_x=1 or 0.8, the upstream
incident window is centered at (x_up−4)/v_x with half-width 1.8/v_x. The
upstream return window is centered at (16−x_up)/v_x with half-width
2/v_x. The transmission window is centered at (x_down−4)/v_x with the
same half-width. These windows encompass the first passage at the x=10
interface. The central ray returning from x=18 reaches the downstream
probe at about 19.97/v_x. The recorded raw uniform and continuum
backgrounds quantify overlap with the initial packet.

The reflected-amplitude estimate R is the peak absolute mixed-minus-
uniform-coarse return, divided by the matched coarse incident peak. The
support estimate takes the maximum of the raw coarse return divided by
that same peak, the change in R across the grid pair, and the change
across the timestep pair. Transmission uses the complex least-squares
gain in its fixed window. Its argument gives a phase in radians without
adjusting the time origin. Every step records both endpoint equation
residuals, the magnetic flux divergence, the weak electric divergence and
closed-domain energy. The divergence scales are the largest initial
magnetic flux and electric dual flux, respectively. The energy includes
both quadratures per unit transverse area.

| Angle and polarization, dt=1/80 | Matched R at h=1/4 | Matched R at h=1/8 | Fine support estimate | Fine transmitted gain amplitude / phase vs continuum | Waveform L2 error, coarse → fine |
|---|---:|---:|---:|---:|---:|
| Normal TE | 0.43147% | 0.02065% | 0.41081% | 1.00046 / +0.01562 rad | 17.49% → 1.61% |
| Normal TM | 0.52314% | 0.09089% | 0.43226% | 0.99418 / +0.01562 rad | 17.86% → 1.73% |
| Oblique TE | 0.17357% | 0.01041% | 1.77297% | 1.00031 / +0.02892 rad | 5.84% → 2.95% |
| Oblique TM | 0.33748% | 0.06633% | 1.77979% | 0.99621 / +0.02889 rad | 6.03% → 2.98% |

**All 16 matched reflected amplitudes fell below 1%. All 16 support
estimates exceeded the frozen 0.2% limit.** At normal incidence, the
change across grids reached 0.441 percentage points. At oblique
incidence, the exact continuum incident tail contributed 1.69–1.79% of
the incident peak in the return window. The largest change in R on
halving the timestep was 0.0315 percentage points. The packet experiment
therefore leaves the 1% reflection claim unresolved.

All four finest-grid, smallest-step transmitted waveforms improved on
mesh refinement and met the frozen phase (0.15 rad) and amplitude (2%)
limits. At h=1/8 the normal TE phase was +0.09865 rad at dt=1/40 and
+0.01562 rad at dt=1/80. The oblique TE phase changed from +0.13068 to
+0.02892 rad. At h=1/4 temporal and spatial errors partially canceled
for normal incidence at the larger timestep. The fine-step comparison
keeps the two effects visible.

Across the 20 histories, the largest normalized weak electric and
magnetic divergence residuals were 2.40e−14 and 3.39e−15. Maximum
relative energy drift was 1.19e−13. Independent physical-field quadrature
reproduced the endpoint energies to 1.11e−15. The two midpoint equations
closed to 2.19e−15 in initial-cochain units. Gradient, flux, energy,
reflection-amplitude and phase fault controls passed. Independently
extracting 376 metrics from the stored time histories agreed to 1.34e−15.
The 11 local checks yielded ten PASS and one FAIL. Linked AMR wave and
particle verification remains SKIPPED. This experiment covers
coarse-to-fine planar vacuum propagation. Edge/corner illumination,
reverse incidence, plasma dispersion, particle crossings, MPI ownership,
live regridding and production ECSIM field storage each require separate
coverage. [Frozen experiment card](../../test_output/gc_pic/fo-amr-vacuum-wave.yEBAeJHH/card.md) · [Results and reproduction](../../test_output/gc_pic/fo-amr-vacuum-wave.yEBAeJHH/README.md) · [All grid/time and uniform comparisons](../../test_output/gc_pic/fo-amr-vacuum-wave.yEBAeJHH/result.json)

## Finer meshes and separated oblique reflection

The follow-up compared mixed h=1/8 and 1/16 against uniform h=1/8,
1/16 and 1/32, at dt=1/40 and 1/80 for each mesh. It retained the
original normal pulse and windows. The first of three preregistered
oblique candidates passed its independent screening. Moving the upstream
probe to x=6.03125 and increasing the Gaussian spectral-width parameter
sigma_x from 0.75 to 1 narrowed the incident spectrum. The downstream
probe stayed at x=12.03125. The oblique incident, return and transmitted
time windows were [0.28906,4.78906], [9.96094,14.96094] and
[7.53906,12.53906]. The exact return-window signal was bounded by
0.02247% of incidence. All 12 uniform grid/time/polarization backgrounds
passed the 0.1% screening limit, with a maximum of 0.09404%. A hash of
those uniform records, the analytic screen, inputs and propagation source
was saved before the first oblique mixed launch. [Frozen candidate order](../../test_output/gc_pic/fo-amr-separated-wave.JQgvmp4O/card.md) · [Pre-mixed selection](../../test_output/gc_pic/fo-amr-separated-wave.JQgvmp4O/oblique-lock.json)

The length-20 baseline and length-28 control shared the [10,18) refined
slab. A second length-28 control moved its far interface from x=18 to
x=22. The maximum return-window change between the two periods was
0.08547% at normal incidence and 0.04148% at oblique incidence. Moving
the far interface changed the return signal by at most 0.01061% over
both angles. The comparisons use the peak complex waveform difference
scaled by matched incident amplitude, with identical receiver locations
and times. The two changes enter the reflection support estimate alongside
the raw uniform background and grid/timestep changes. These empirical
bounds apply to the tested periodic lengths and slab ends.

**All 16 reflection comparisons passed the 1% amplitude and 0.2% support
limits.** Across both timesteps and spacings, the largest measured R,
support estimate and R plus support were 0.09515%, 0.10179% and 0.19268%.

| Angle/polarization, dt=1/80 | R, h=1/8 → 1/16 | Support at h=1/16 | Continuum phase at h=1/16 | Full waveform error, h=1/8 → 1/16 |
|---|---:|---:|---:|---:|
| Normal TE | 0.02065% → 0.00105% | 0.01960% | +0.02692 rad | 1.611% → 2.939% |
| Normal TM | 0.09089% → 0.00110% | 0.08979% | +0.02720 rad | 1.729% → 2.997% |
| Oblique TE | 0.00877% → 0.00040% | 0.02064% | +0.03290 rad | 2.912% → 3.370% |
| Oblique TM | 0.09515% → 0.00080% | 0.09435% | +0.03305 rad | 2.938% → 3.395% |

All four finest waveforms passed the absolute phase and amplitude checks.
All four **failed** the frozen requirement for decreasing physical
waveform error on spatial refinement at dt=1/80. An auxiliary reference
advances each continuum Fourier mode with the exact implicit-midpoint
frequency. At normal incidence its phase error alone is +0.02769 rad;
at oblique incidence it is +0.03318 rad. The coarser spatial phase error
partly cancels this temporal contribution. Relative to the time-discrete
continuum, the normal TE spatial waveform error fell from 1.503% to
0.0972% and the oblique TE error from 0.5182% to 0.0330%. The original
physical-reference verdict remains FAIL for both polarizations and angles.

Across 36 trajectories, normalized weak electric and magnetic residuals
peaked at 3.94e−14 and 5.30e−15. The largest closed-field energy drift
was 1.85e−13. Each angle passed ten of its eleven local checks. One
physical waveform criterion failed per angle. This closes the reflection
screen for the frozen standalone packets. Linked AMPS AMR propagation,
particle crossings, ownership changes and regridding remain SKIPPED.
[Reproduction, boundary controls and complete midpoint attribution](../../test_output/gc_pic/fo-amr-separated-wave.JQgvmp4O/README.md) · [All comparisons](../../test_output/gc_pic/fo-amr-separated-wave.JQgvmp4O/result.json)

## Independent timestep halving at fixed packet and mesh pair

Advance the preceding normal and oblique packets independently at
$\Delta t=1/160$ and $1/320$, on the same $h=1/8$ and $h=1/16$ mixed
geometries. Both use matched uniform $h=1/8,1/16,1/32$ controls. The
physical reference remains the continuous-time Fourier sum. A separate
diagnostic retains each mode's exact time-discrete midpoint frequency
and isolates the spatial contribution to the waveform. The fixed probes
and windows remove any post-run window selection.
[Pre-run test contract](../../test_output/gc_pic/fo-amr-timestep.6mPbxf84/card.md)

The normal campaign passed its 11 numerical and scattering checks, and
all eight reflection comparisons met both of their limits. The largest
normal reflection was 0.10570% of incidence and the largest support
estimate was 0.13536 percentage points. The transmission waveform error
decreased on grid refinement for both polarizations at each of the two
new timesteps. At $\Delta t=1/320$ the error decreased from 1.319% to
0.0983% for TE and from 1.475% to 0.3744% for TM. The archived
$\Delta t=1/80$ result retains its original FAIL verdict.

The newer oblique formal return screen was **SKIPPED** when the
coarse uniform TM background exceeded 0.1% of incidence at both
new timesteps (0.10097% and 0.10018%). The independently preregistered
oblique transmission diagnostic used the same mixed matrices and
downstream window, with two separate domain perturbations. Both
physical waveform errors increased under grid refinement at
$\Delta t=1/160$ and decreased at $\Delta t=1/320$. At the smaller
step they declined from 0.3226% to 0.1815% for TE and from 0.5418%
to 0.2943% for TM. Analysis on a common physical time grid yielded
temporal orders of 1.851–2.0003 across the eight mesh/angle/polarization
channels. The concurrent decrease of spatial and temporal errors
removes enough coarse-grid cancellation to recover the correct
physical refinement trend. Linked AMPS AMR qualification remains
SKIPPED. [Campaign results and reproduction](../../test_output/gc_pic/fo-amr-timestep.6mPbxf84/README.md) · [Independent common-time comparison](../../test_output/gc_pic/fo-amr-timestep.6mPbxf84/COMMON_TIMES.md)

## Screened candidate C oblique scattering

The two finer timesteps were completed for candidate C on the
standalone planar cochain solver. The frozen geometry uses a
32-unit period and the first interface at x=14. The six existing
uniform histories passed the 0.1% background prerequisite and
were verified against their recorded hashes. The new twelve mixed
histories include the primary geometry, a longer period, and a
shift of the far interface at fixed longer period.

All eleven frozen checks passed. The worst mixed return was
0.180723% of incidence, and the worst support estimate was
0.178899 percentage points against the 0.2-point ceiling. At
$\Delta t=1/320$ the physical transmission error decreased from
0.5190% to 0.2670% for TE and from 0.6780% to 0.3551% for TM on
halving the mixed mesh spacing. The separate $1/160$ physical
comparison retains its failed coarse-to-fine trend. The
time-discrete midpoint diagnostic shows the spatial error falling
at both timesteps. An independent scorer reproduced 64 quantities
from the raw fields within $2.67\times10^{-15}$.
[Card, results, and reproduction](../../test_output/gc_pic/fo-amr-c-scattering.GQi9KEMy/README.md)

## Fixed-interface cochain audit on the live AMPS mesh

The centre-halo test binary assembles its own cochain degrees after real
AMPS tree allocation. On the bounded [0,8)³ mesh, the uniform control has
512 width-one leaves. The fixed 2:1 case has 448 width-one and 512
half-width leaves, refining [0,4)³. Every half-unit coverage tile belongs
to one physical owner. The four-rank layout has 160 coarse/fine face tiles
joining different owners out of 192. Each real leaf contributes once to
the tensor metric before MPI reduction. The geometry and work checks
use separate edge and face fields throughout.

The affine bridge constructs electric subedge integrals through
trilinear interpolation of the same field sampled at native corners.
Opposing face fluxes recover the native four-corner-difference curl,
in the centre representation, exactly on these affine fields. This
manufactured bridge leaves general native magnetic initialization and
evolving storage to a separate verification stage.

All four linked operator cases passed. The three interface
commutators, curl of gradient and both affine crosswalk errors were
exactly zero. Maximum magnetic divergence of curl was zero. The
normalized weak electric divergence was at most $1.22\times10^{-14}$
and weighted work mismatch was at most $1.19\times10^{-16}$.
Independent sparse action and metric inversion agreed to
$5.06\times10^{-14}$ and rank layouts agreed to $4.39\times10^{-16}$.
The duplicate leaf, halved hanging constraint and dropped metric
transpose controls were detected. The original linked GC resolution
guard refused the native `--amr-probe` on both layouts. These cases
verify a spatial operator on the actual mesh. Production field
advancement, fixed-interface waves and particle crossings were outside
this operator test. [Replay, guards and test evidence](../../test_output/gc_pic/fo-amr-linked.8PTb0FjL/README.md)

## Linked vacuum midpoint advancement

The centre-halo linked driver advances the candidate edge-electric and
face-magnetic degrees on the same live AMPS meshes used for the spatial
checks. In normalized units with $c=1$ and zero current, the electric
and magnetic Gram matrices $M_E,M_B$ and incidence $C$ give

```text
M_E(E_new - E_old) = dt C^T M_B B_mid
       B_new - B_old = -dt C E_mid
```

Each midpoint field is the arithmetic mean of the two endpoint fields.
Substituting the face equation into the electric equation yields the
positive Schur matrix $M_E+(dt/2)^2 C^T M_B C$, solved by
Jacobi-preconditioned conjugate gradients. The same incidence and
metric form the discrete adjoint work, giving conservation of
$W=(E^T M_E E+B^T M_B B)/2$ in exact arithmetic. If $G$ is the
vertex-to-edge gradient and $D$ the face-to-volume divergence, then
$C G=0$ and $D C=0$. They give conservation of $G^T M_E E$
and $D B$ during vacuum advancement. The closed variational work
identity supplies the wall model for this fixture.

The code caches each Gram contribution on its real leaf owner and
sums the mass actions with MPI. This replicated verification operator
uses a separate cochain state. The initial field has $E=0$ and $B=C a$ for a smooth
localized edge potential whose support crosses the x refinement face.
The uniform and fixed mixed hierarchy each advance to $t=1/4$ at
$dt=1/32,1/64,1/128$ on one and four ranks. The sparse oracle constructs
the independent cell geometry, trace transfers and quadrature-checked
Gram matrices. It checks every archived step against a separate midpoint
advance and compares final state with high-order adaptive integration
of the same semidiscrete equations. This isolates time error on each
fixed mesh.

All 224 steps passed all frozen checks. The maximum independently
measured relative energy drift was $2.89\times10^{-15}$, and the weak
electric and magnetic divergence norms reached at most
$6.74\times10^{-15}$ and $2.29\times10^{-16}$. The largest same-midpoint
field-history difference was $1.58\times10^{-13}$. The two time halvings
reduced final error by factors of 3.9868 and 3.9967 in the uniform mesh
and 3.9214 and 3.9798 in the mixed mesh. These results qualify the
linked scratch advancement of this vacuum field. Separate linked tests
verify prescribed particle crossings with common block weights and the
candidate gather and scatter at fixed marker positions. Production
adaptive stepping and self-consistent plasma-wave scattering remain
SKIPPED. [Vacuum test card and reproduction](../../test_output/gc_pic/fo-amr-linked-vacuum.rKljD2Th/README.md) · [Particle crossings](../srcGCCenterHalo/README.md#prescribed-full-orbit-particle-crossings) · [Particle work](../srcGCCenterHalo/PARTICLE_WORK.md)
