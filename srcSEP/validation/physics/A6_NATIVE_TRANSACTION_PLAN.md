# Phase A6 plan for native particle–wave transactions

Draft for review, 2026-11-30. The user selected the smooth Stage 12 upstream
with explicitly initialized particles and FTE-Dmumu as the first mover.
The remaining decisions in §10 govern the release fixture and supported
layouts. A6 implements and qualifies one native transaction. The coupled
WAVE_EVOLUTION step 6, the full CP05 scientific gate and the four-spectrum
IV06-equivalent are follow-on qualification work under the parent roadmap.

The [implementation and closure proposal](A6_IMPLEMENTATION_CLOSURE_PROPOSAL.md)
maps the remaining packages to the native code and specifies a candidate
deck, review decisions, failure cases and qualification evidence.

## 1. Scope and entry gate

| Item | Governing contract |
|---|---|
| Scope and predecessor | [Validation roadmap](SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md), §5 and decision 7.6. Close A5 before engine-dependent A6 implementation. Record the A5 closure revision and evidence. |
| Physical model | [Finite-wave design](FINITE_WAVE_ENERGY_COLLISION_DESIGN.md), §§4, 6, 7 and 9(f). Weighted native particles, feasible constrained jumps and residual optical depths. R remains an independent reference. |
| Chronology | [A5 plan](A5_CONTINUUM_CHRONOLOGY_PLAN.md), §§2.5, 2.7 and 4. Transfer the qualified chronology and rebase rules into one native transaction. |
| Background | [Stage 12 decision D10-1](../STAGE10_BACKEND_CAPABILITY_AUDIT.md#decision-records-and-frozen-acceptance), [WKB contract](WAVE_EVOLUTION_CONTRACT_REVIEW.md) and [material staging](MATERIAL_TUBE_WKB_STAGING.md). Use the canonical smooth upstream of the prescribed SWCME1D SHOCK_ONLY material event. |
| Native evidence | [Native integration contract](../../NATIVE_INTEGRATION.md), [checkpoint state](../../physics_checkpoint.h) and [CP05](../development_requirements.json). Require separate native results for advancement, atomic rejection, migration and restart. |
| Model selection | The four-spectrum path is the production candidate. The two-wave model retains its existing Track B regression and cross-model role. Preserve its selectors and diagnostic meaning, including the retired scalar IV06 fixture. |

A6's first supported configuration is a fixed-topology material field-line
tube, FTE-Dmumu with `FullGyrotropic` and adiabatic cooling enabled, one
explicitly initialized particle species and a sealed population. Use the
approved smooth upstream on both
signed polarities in the verification matrix. Every participating point and
time must be covered by the upstream provider. The first-case deck has
source activity, particle splitting/merging, shock crossing, reflection and
cascade disabled. This scope admits internal particle migration, including a
cross-rank migration in the MPI fixture. The proposed scored deck certifies
a full window without exterior particle-cap crossings. A forced exterior
crossing remains a typed rejection and rollback control, as in A5 X1.
Physical escape, active injection, shock transmission, topology-changing
remap, Parker and FTE-MFP coupling require their own admission contracts.

Current evidence is tracked in [STATUS.md](../../STATUS.md). A5 has
reference development and an accepted sizing pilot. Its exit record is pending.
A4's remaining qualification evidence also belongs to the predecessor
chain. Once A5 closes, the first A6 milestone is native admission of the
exact Stage 12 profile in isolation. Full coupled A6 scoring starts after
that milestone and the independent fixture freeze.

## 2. Existing seams and changes required

| Existing seam | Reuse in A6 | Gap to close |
|---|---|---|
| `SW1DAdapter::CaptureUpstreamMaterial` in [swcme1d_adapter.cpp](../../adapters/swcme1d_adapter.cpp) and canonical [SWCME material core](../../../src/models/swcme/swcme_material_upstream.hpp) | Immutable event, primitive and derivative queries, canonical-radius sampling and radial map with deformation, physical upstream profile and one-sided shock queries | `Swcme1dAdiabaticOuterWindV1` is distinct from the legacy `Swcme1dShockOnlyV1` diagnostic. [Material admission](../../../src/models/sep_common/sep_material_background.h) rejects its native transport today. The neutral adapter drops deformation and the shared interval rejects deformation export. Bind the provider and generations, certify label/time arithmetic, and prepare native trajectories using the canonical radii. |
| `cFieldLine::PrepareGeometryStep`, the material interval and snapshot publication seams in [reduced_shock_geometry.cpp](../../reduced_shock_geometry.cpp) | Prepared geometry buffers, stable material labels and previous/current field slots | Existing reduced transport is prescribed-wave only. Its independent geometry publication and post-commit work are unsuitable as a combined commit. Audit prepare/commit for allocations and side effects. Keep physical topology fixed for the first A6 case. |
| `NativeStateOwner` in [polarized_wave_native_adapter.h](../../polarized_wave_native_adapter.h) and `PrepareEvolutionCandidate` in [sep_polarized_wave_state.h](../../util/sep_polarized_wave_state.h) | Canonical four arrays, validated grid/owner identity, native diagnostic staging and quiescent readiness | Extend the initialization/restore prepare seam for live evolution. Bind the exact target geometry and expected old owner. |
| `PrepareInterval`, `CaptureInitialReservoir` and `BeginExternalAccount` in [sep_polarized_wkb_transport.h](../../util/sep_polarized_wkb_transport.h) | Existing donor, fixed-band remap, magnetic/action receipts and exact accounts | The current stage rejects rotating B and contracts an integrated gradient with one fixed direction. Curved cap integrals and time-resolved rotations need independent tests before native admission. |
| `ParticleContext`, `LoadParticle`, `AdvanceAlongFieldLine`, `CommitAndAttach` in [transport_common.h](../../transport_common.h) and [FTE-Dmumu](../../focused_transport_dmumu.cpp) | Stable particle identity, field-line encoding, native mover dispatch and the focused core's frozen-background phase advance and trapezoidal displacement | The wrapper samples the departure position, uses chord focusing and reads live geometry and snapshot limits. The core queries only pitch diffusion at its predicted midpoint and silently folds overshoots from its deterministic pitch predictor and corrector. Add staged midpoint provider/metric queries, staged step limits and a strict deterministic pitch policy. Separate candidate preparation from PIC writes, relinking and deletion. The finite-wave engine owns resonant scattering on this path. |
| Standalone driver [main.cpp](../../main.cpp), host [main_lib.cpp](../../main_lib.cpp) and [physics_checkpoint.cpp](../../physics_checkpoint.cpp) | Standalone iteration, shared `amps_time_step()` entry point, physical window and checkpoint collective staging | The standalone SWCME publisher and streaming reset run before the common step. Derived wave datum writes and spectral output follow it. The host updates native caches before `PIC::TimeStep()`. Guard all of these paths at the iteration boundary. Live four-spectrum persistence needs a separately discriminated image and an explicit write-and-continue driver policy. |

## 3. A6.1 native provider and geometry admission

### 3.1 Identity and physical coverage

Bind the exact `Swcme1dAdiabaticOuterWindV1` event and native mode to the
configuration fingerprint, event realization, HCI frame and fixed-step
window. D10-1 sets 0.30–1.20 AU coverage, wind 400 km/s, reference electron
density 6 cm⁻³, reference electron/proton temperatures 120,000 K, zero
alpha fraction, and a 5 nT equatorial magnetic magnitude at the reference
radius `r_ref = 1 AU = 149597870700 m`. Use Carrington sidereal rotation
`Omega_F = 2.86533e-6 rad/s`, adiabatic `gamma=5/3` and the Stage 12
verification value `GM_sun = 1.32712440018e20 m^3/s^2` for sustaining-force
and work calculations. The particle domain, tube caps and timestep are
separate fixture inputs. [Stage 12 constants](../../../src/models/swcme/test/core/material_upstream_oracle.hpp)

Capture the actual immutable event used for all queries, including proof
that the whole space-time tube stays on its smooth upstream side. Check
the swept volume and face histories, both material half-steps, collision
midpoint, all mover query locations and wave characteristics. Use the
authoritative shock trajectory to certify separation. If the bound or
coverage cannot be established, return a typed error before staging any
births, geometry edits or clocks. A narrower physical timestep is a deck
decision before execution. Internal quadrature refinement stays within
the same declared host step. The legacy radial-query publisher and its
diagnostic fallback are separate paths.

**Coverage uses the canonical radius.** Use the material label and time
to form the Stage 12 radius `r=a+U0 tau`. Query on the ray obtained from
the bound line labels and epoch. The SWCME core provides
`Event::sample_at_radius` and `Profile::map_between_radii`. The sampler
normalizes the finite, nonzero ray and checks the event time and canonical
radius before calling the shared ray evaluator. The map checks both
canonical radii and returns the radial parcel's deformation and Jacobian.
The caller certifies that the supplied radii come from the same label over
the intended physical interval. Both APIs stage the output until the
checks pass. The native candidate must bind these queries to its event,
label/time history and geometry admission. The legacy Cartesian trajectory
API checks the norm of its rounded output.

Admit an exactly covered canonical endpoint even when its encoded
Cartesian norm rounds outside the interval. Check label/time arithmetic
at the coverage boundary with a checked or higher-precision reference
and reject an unresolved comparison. Reject true out-of-coverage radii
without clamping or extending the interval. Use Cartesian readback to
validate the geometry representation under its encoding bound.

**Scored particle window.** Freeze the cap policy and a positive safety
margin before any scored run. For the proposed sealed case, use a stable
increasing material label `a` with caps `a_L,a_R`, metric
`H(a,t)=|partial X/partial a|` and a certified positive lower envelope
`H_min(a) <= H(a,t)` over the full window. In the distance coordinate
`y(a)=integral H_min(a) da`, bound `|dy/dt_HCI| <= v_rel,max` using the
approved frame convention. Derive `v_rel,max` over all reachable encoded
particle phases, including coupled events and material evolution. Require
`v_rel,max T_M + B_path < min_i{y(a_i)-y(a_L), y(a_R)-y(a_i)}`,
where `T_M` is the total duration of the material half-steps and `B_path`
covers geometry, encoding and integration error. The fixed generator
of each collision substep holds native coordinates. Recheck the claim
against actual cut positions. If the proposed deck fails this inequality,
revise its window or initial support before scoring, or review a separate
absorbing-cap account with a crossing-time, energy and population oracle.
For the first deck use the universal bound `v_rel,max=c+U₀`.
This covers all reachable particle speeds regardless of the event count.
Any tighter certificate needs an independent proof over permitted
collision histories, for example a verified upper bound on event count
and energy gain. The initial-speed-only control uses a clearance between
the initial-speed reach and the universal reach and rejects in preflight.
The provider's 0.30–1.20 AU coverage is checked independently as the
caps move. The approximately 1.17 AU length between those equatorial
radii is an illustration. Even half that length takes only about 106,
34 and 11 minutes for freely streaming 1, 10 and 100 MeV protons.

### 3.2 Material map and independent finite-tube oracle

For a reference parcel position at radius `a` and direction `e_r`, use
the Stage 12 map and canonical SI derivatives. For elapsed HCI time
`tau`,

```text
r = a + U0 tau,   X = r e_r,   U = U0 e_r
F = e_r e_r^T + (r/a)(I - e_r e_r^T),   J = (r/a)^2
rho = rho0/J,   B = F B0/J,   dA = J F^(-T) dA0
grad U = (U0/r)(I - e_r e_r^T),   D_t U = 0
```

A narrow candidate for an independent finite-width geometry fixture is an
equatorial patch with nonzero angular extent. Label flux surfaces by
`theta` (colatitude) and `psi0 = phi + Omega_F (r - U0 tau)/U0`. Along a magnetic field
line at fixed time `dphi/dr=-Omega_F/U0`. On each material parcel
`psi0` is constant. Thus the two `psi0` sides follow material magnetic
surfaces, including the tilt of the spiral side. Bound each cell between
two radial material surfaces. Use ordered colatitudes
`theta_low < theta_high` and a positive label width `DeltaPsi0`. Set
`DeltaOmega = DeltaPsi0 (cos(theta_low)-cos(theta_high))`. The exact
finite-volume oracles for consecutive material caps are

```text
V = DeltaOmega cubic_difference(r_L,r_R)/3          [m^3]
mass = rho_ref r_ref^2 DeltaOmega (a_R - a_L)        [kg]
signed magnetic flux = Br_ref r_ref^2 DeltaOmega   [Wb]
sweep of cap along increasing r =
  DeltaOmega cubic_difference(r_cap(begin),r_cap(end))/3   [m^3]
cubic_difference(x,y) = (y-x)(y^2+xy+x^2)
```

The angular width in `phi` is constant on each radial sphere, so these
integrals follow from the spherical volume element. Use the declared
advected increment `delta_r=U0 delta_t` for a cap sweep before any
endpoint rounding. Use the reference cap separation `a_R-a_L` for
instantaneous volumes. The net integrated
side sweep is zero for this particular radial flow/label construction.
On a `psi0` side the oriented area element, up to the outward sign, is
`(r e_phi + (Omega_F/U0) r^2 sin(theta) e_r) dr dtheta`. Thus each spiral
side's signed sweep is the time integral of
`+/- Omega_F r^2 sin(theta) dr dtheta`. Compute both side integrals
directly, including their nonzero individual contributions. Check
`Delta V=sum outward sweeps`, signed magnetic flux on every cap, and the
source-free material mass before and after. At a curved cap use the actual
integrated magnetic and characteristic normal fluxes. A pointwise field
dotted with a vector area needs a separate approximation and error budget.
The finite patch supplies the geometry and face integrals. Evaluate
the particle and one-line WKB characteristic equations at the line's own
colatitude. Preserve the latitude dependence in finite-cap integrals
where it enters, including signed area-time. At the equator, variation
through `sin(theta)` starts at second order in the patch half-width.
Bound any finite-width to centerline reduction or compare explicitly
over angular refinement.

Prepare current and previous vertex positions and complete primitive slots,
material geometry, stable cell/face labels, derived tangents, cap normals
and attached-particle Cartesian caches. Reuse a shared face integral on both
sides with opposite outward signs. Audit actual encoded data and particle
coordinates against independent values. Pin original datum layouts, flux
owner and endpoint identities through commit. Keep `U_grid=U` and material
plasma convection `(U-U_grid) dot b=0`. A6.1 native admission is scoped to
the selected profile, capability set, region and run mode. It is a
prerequisite for coupled A6, which remains disabled at this point.

## 4. A6.2 rotating-field WKB and independent reference

On a radial material parcel define
`alpha=Omega_F sin(theta)/U0` and `b=B/|B|`. Then
`B_phi/B_r=-alpha r` and `b_r^2=1/(1+alpha^2 r^2)`. With the selected wind,

```text
theta_U = div U = 2 U0/r
S = b^T grad(U) b = (U0/r)(1-b_r^2)
D_t ln |B| = S-theta_U,   D_t ln rho = -theta_U
D_t ln v_A = S-theta_U/2
integral theta_U dt = 2 log1p(delta_r/r0)
integral S dt = (1/2) log1p(alpha^2 delta_r (r1+r0)/(1+alpha^2 r0^2))
```

A time cut cannot make the provider's change of `b` identically zero.
Implement resolved history or bounded subinterval quadrature for
`b^T grad(U)b` and `b dot grad(v_A)` with the appropriate parcel/ray
history. Preserve the existing fixed-direction mode and regression
baselines. The provider must supply native endpoint/cap/side histories and
their independently certified integrals. Qualify the interpolation and
quadrature jointly. Build face transports from
`(U + sigma v_A b - U_grid) dot n`. Detect and resolve changes of sign in
the physical integral when present. Supply the signed advective
magnetic/action flux and pressure-work operands separately.

A characteristic oracle has exact solutions on a smooth Stage 12 segment. Put
`A=Br_ref r_ref/sqrt(mu0 rho_ref)`, with its sign. Then
`v_A b_r=A/r` and

```text
dr_ray/dt = U0 + sigma A/r
dphi_ray/dt = -sigma (Omega_F/U0) A/r
d ln(k)/dt = -S - sigma b dot grad(v_A)
d ln(E_B,packet)/dt = -theta_U/2
```

Here `A` has units m²/s. On each ray the material label
`phi+Omega_F(r-U0 tau)/U0` is constant. At fixed `theta`,
`v_A = |A| sqrt(1+alpha^2 r^2)/r` and
`b dot grad(v_A) = b_r partial_r(v_A)` for the axisymmetric field with
`B_theta=0`. The rotating source and radial cap histories have independent
closed forms on each material parcel or each cap ray at that colatitude.
The radial derivative is pointwise and its signed projection integrated
along the parcel is dimensionless. The two cap quantities are per unit
solid angle and use the direction of increasing radius.

```text
partial_r(v_A) = -|A|/(r^2 sqrt(1+alpha^2 r^2))
integral b dot grad(v_A) dt =
  (A/U0) [(1/r1-1/r0) + alpha (atan(alpha r1)-atan(alpha r0))]
Alfven swept volume = (A/(2 U0)) delta_r (r1+r0)       [m^3 / sr]
signed area-time = sgn(Br_ref) [G(r1)-G(r0)]/U0         [m^2 s / sr]
G(r) = r sqrt(1+alpha^2 r^2)/(2 alpha^2)
       - asinh(alpha r)/(2 alpha^3)                    [m^3]
```

The `alpha=0` difference of G is the factored cubic difference divided
by three. Compute the difference at higher independent precision for
small `alpha` or short steps, and compare the production quadrature
against it. Use the declared `delta_r=U0 delta_t` before endpoint
rounding. Use `-delta_r/(r0*r1)` for the reciprocal difference and
`atan(x)` for the arctangent difference, where
`x=alpha delta_r/(1+alpha^2 r0 r1)`. If the two parcel-integral terms
cancel appreciably, use their combined equivalent
`-delta_r/[r0 r1 (1+alpha^2 r0 r1)] + alpha (atan(x)-x)`
inside the bracket. Evaluate `atan(x)-x` by a series for small x or at
higher precision. Integrate the signed area-time formula over the finite
cap's latitude range. The Alfvén swept volume per solid angle is
independent of colatitude.

Use the following independent characteristic formulas with
`q=sigma A/U0`, `delta_r=r1-r0` and
`L_sigma=log1p(delta_r/(r0+q))`. Both `r+q` factors are positive
throughout the nominal Stage 12 support, which starts at 0.30 AU
while `|q|` is about 0.076 AU.

```text
t1-t0 = (delta_r-q L_sigma)/U0
phi1-phi0 = -(Omega_F/U0) q L_sigma
ln(k1/k0) = -ln(v_A(r1)/v_A(r0))-L_sigma
ln(E_B,packet,1/E_B,packet,0) = -L_sigma
```

Evaluate `ln(v_A(r1)/v_A(r0))` as the difference of the strain integral
and `log1p(delta_r/r0)`. For a moving face with fixed radial material
label `a_face`, set `a0=r0-U0 tau0`. Then
`a_face-a0=delta_r-U0(t1-t0)=q L_sigma`. Invert using
`delta_r=(r0+q) expm1((a_face-a0)/q)` and admit a crossing only in
the forward-time, covered interval. For a k-edge, solve the logarithmic
relation for the first covered forward crossing. Split the brackets at
any k turning point `alpha^2 r^3=q` within the interval. Record
grazing contacts separately from transfers across an edge. Use higher
precision if the short-ray differences or near-turn cancellation
control the crossing time.

Use both `sigma` values and polarities and compact spectra with known
face and k-edge crossing times. Pair the WKB runs by reversing both
polarity and propagation branch. Relabel corresponding spectra and
reservoirs by the same branch permutation. The ray trajectory, k shift,
advected energy and receipts then agree within the rounded operand
bounds. A coupled particle symmetry check would also have to transform
the signed pitch and the resonance/helicity labels. Compare
piecewise-constant donor/remap increments separately from convergence
to the smooth characteristic solution. Record the action projection and
splitting errors individually. The current first-order spatial donor
stage sets the expected spatial/temporal order where it dominates.
Measure the full native order separately from the order of the split
composition with exact substeps.

Capture the two independent boundary reservoirs once from revision 1.
Their four magnetic J/m³ arrays, exact grid and initialization provenance
persist across steps and restart. Fixed-density inflow at a moving cap is
a prescribed wave source. For an isolated characteristic test use compact
initial support with zero at the reservoir capture cells. Tests with
nonzero supply use an independent characteristic reference with the same
constant incoming density at the actual time and cap of entry. For the
nominal provider, `v_A` is bounded by 107 km/s throughout the declared
coverage. Bound a continuum signal in the radial material label
`a=r-U0 tau`. Since `da/dt=sigma A/r`, its absolute label reach over
a window T is at most `T max(|A|/r)` over the covered rays. The exact
characteristic gives `a1-a0=q L_sigma`. Convert that label reach to
current arclength with the current geometry if needed. Stretching
changes the arclength between the cap and the front. Track numerical
donor-cell influence separately from the continuum reach. Require zero exterior incoming spectral
power and stage all outgoing magnetic and total-action receipts at the
crossing time. Retain the exact account limbs. Enforce the donor CFL on
the same prepared histories the flux calculation uses. A typed
`Unresolved` stops the first qualification run and discards the candidate.

## 5. A6.3–A6.5 native particle bridge, chronology and publication

### 5.1 Particle and wave state

Build a private native candidate from actual decoded PIC storage. Use each
particle's stable ID, actual represented weight, species mass/charge and
committed line coordinate. Keep plasma-frame momentum components, the
committed coordinate and geometry generation consistent with the stored
Cartesian position. Validate the encode/decode round trip independently.
In the staged geometry generation, retain a strictly increasing radial
material label `a_j` for each native vertex in line-index order. Locate
the accepted label `a` in the half-open interval `[a_j,a_(j+1))`.
An exact interior vertex belongs to the segment beginning there. The
terminal right cap has no native segment and uses the cap policy in
§3.1. With native segment index `j`, encode and decode

```text
f = (a-a_j)/(a_(j+1)-a_j)
s_native = binary64(j+f)
f_encoded = s_native-j
a_decoded = a_j + f_encoded (a_(j+1)-a_j)
X_native = (1-f_encoded) X_j + f_encoded X_(j+1)
```

Use the endpoint vertices of the staged generation. Follow the existing
native interpolation with the fraction recovered from the actual stored
coordinate. The stable material segment ID and native index travel
together through migration. Reject a rounded value that loses its
intended segment or violates the frozen label-encoding bound before
publication. The committed coordinate and matching label table supply
the next step's label. Derive the geometry error separately from the
round-trip encoding error. For an exact fraction `f`, the vector chord
interpolation error at the same label is bounded by
`f(1-f)(a_(j+1)-a_j)^2 sup|partial_aa X|/2`. The usual `kappa L^2/8`
estimate describes normal sagitta in a sufficiently short segment.
The radial label also permits tangential interpolation error through
the variation of its metric.

Include existing mover RNG and birth histories. Add finite-wave clock
anchor, residual depth, rate, absolute deadline or pause/due state,
event index, stream state and branch stop latches. Keep the A4 random
domain and mark order. Existing transport record schema 5 already carries
three other operator streams. An A6 schema change must preserve their
meaning. A restored particle keeps its history through MPI migration.

The four-spectrum owner is the authority for one cell/bin partition.
An endpoint carries the exact budget state required by A5, including
`B_hi/B_lo/e_B` when the closure rule retains it. Any binary64 diagnostic
projection is a view. At an A5 full reseed explicitly book its signed
discard and error bound. Restart cannot reconstruct an unbooked tail from
a projected double. Keep both initial reservoirs, exact spectral
accounts, provider/geometry identities and external ledgers with the
single committed generation. Keep legacy two-wave diagnostic projections
read-only on this path.

### 5.2 Material and collision order

Transfer the closed A5 order `M(Dt/2) C(Dt) M(Dt/2)`. Drive the native
FTE-Dmumu dispatch through the A6 staged coefficient and geometry adapter
described below. Preserve native coefficient and substep validation and
the fixed host window.
Select an explicit deterministic material operator for this mode. It
calls the same focused equations with `D_mumu=dD_mumu/dmu=0`, selects
`FullGyrotropic`, and consumes no scattering draws. The SDE diffusion
kick and legacy contribution queue remain on their own path. Preflight
requires `AccountAdiabaticCoolingFlag=true`. With the flag off, the
existing FTE-Dmumu wrapper passes zero divergence and strain, which
changes both the pitch and momentum equations. Exercise cooling-off as
a named rejection control and as a test-only physics mutant. In the
local plasma frame the material coefficients are

```text
v = p c^2/E,    E = sqrt(m^2 c^4 + p^2 c^2)
ds/dt = v mu + (U-U_grid) dot b
d mu/dt = (1-mu^2)/2 [-v d_s ln|B| + mu(theta_U-3 S)]
d ln(p)/dt = -[(1-mu^2) theta_U+(3 mu^2-1) S]/2
```

The formula uses arclength increasing along B. Convert both signed pitch
and displacement consistently for a native line whose label increases
against B. With material metric `H(a,t)` from §3.1 and
`epsilon=sign(b dot partial_a X)`, take
`da/dt_HCI = epsilon v_rel,HCI/H(a,t)`, where `v_rel,HCI` is the signed
streaming speed along B relative to the material grid under the reviewed
frame convention. The `ds/dt` expression above uses the model's
nonrelativistic background convention. The Stage 12 smooth wind has
zero material acceleration, as required for the focused expression.

**One coefficient epoch per material half-step.** Prepare a private
immutable view at `t_M=t_n+Dt/4` or `t_n+3Dt/4`, respectively. Every
substep within that half-step queries the same epoch and its own spatial
midpoint. This preserves the single-epoch query contract. The required
code change is a staged Stage 12 value query and material-label metric
binding at `t_M`, with the view's backend identity, coverage and
generation checked together. The adapter consumes the approved provider's
material sample, including its magnetic-gradient tensor, at the staged
physical point `X(a,t_M)`. The live native snapshot and its epoch check
stay in the existing mover path. Epoch-centering of the whole smooth
material half-step gives local `O(Dt^3)` time-freezing error even when
that half-step is subdivided.

For an accepted substep of duration `h`, predict only its label using
`a_mid = a_start + (h/2) epsilon v_rel,start/H(a_start,t_M)`.
For the proposed shared Galilean clock in a material tube,
`v_rel,start = v_start mu_start`. Evaluate the focusing, divergence,
strain and metric at `(a_mid,t_M)`. For Stage 12 use

```text
d_s ln|B| = b^T (grad B) b / |B|
          = b_r [-2/r + alpha^2 r/(1+alpha^2 r^2)]      [1/m]
b_r = sgn(Br_ref)/sqrt(1+alpha^2 r^2)
H(a,t_M) = sqrt(1+alpha^2 r(a,t_M)^2)  for radial material label a
```

This focusing coefficient is smooth across native segment vertices.
Use it in the A6 path in place of the segment's chord difference.
Reuse the core's two deterministic midpoint half-advances for pitch
and momentum with the sampled coefficients held fixed for the substep.
Give the reused core an explicit A6 strict deterministic pitch policy.
Check the raw predictors and correctors in both halves before any
folding or further use. The smooth pitch equation preserves
`[-1,1]` and leaves exact endpoints invariant. Count a finite raw
overshoot by half and stage, return a typed retryable material-substep
rejection, and discard the attempted phase and label increment. Report
invalid or nonfinite inputs separately. The existing pitch-reflection
counter records the stochastic kick's fold. The deterministic calls
pass a null counter, so that diagnostic alone cannot enforce A6.

Use staged provider coefficients, the staged line metric and the
remaining physical half-step window for streaming, focusing, cooling
and coverage limits. The rate used by the ordinary focusing limit tends
to zero near `|mu|=1`. This leaves the limiting distance to the endpoint
unchecked. When forming a prospective limit, the smooth equations
give a bound on the fractional rate of approach to an endpoint from
`v |d_s ln|B|| + |theta_U-3S|` under the selected frame convention.
Use the raw stage checks regardless of the limit. A6's staged controller
retries a rejected overshoot at half the attempted `h` on the same
midpoint view. It preserves phase, RNG state, elapsed time and all
ledger quantities until the substep succeeds. Exhaustion of the
reviewed retry or minimum-step policy rejects the whole outer
candidate with a typed material-step error. Report the retry count and
the first rejected stage. This retry is for local material integration;
the collision `Unresolved` policy still stops the qualification run.

For the shared Galilean clock, convert the core's trapezoidal relative
displacement `Delta_s` to the label increment
`epsilon Delta_s/H(a_mid,t_M)`. A higher-order frame choice uses the
consistently transformed increment from §6.1. If substep or coverage
validation revises `h`, recompute the midpoint label with the revised
duration on the same view. At each material half-step end, map the
accepted label to the endpoint mesh and rebuild its native Cartesian
view. Applying the endpoint metric to the entire displacement would
generally give first-order label transport.

For the isolated smooth material fixture with collisions and WKB
disabled, require second-order temporal convergence against an
independent integration of the exact time-dependent equations. Hold
geometry resolution fixed where its error is below the temporal test
budget and score the material label as well as pitch and momentum.
Check both single-substep and subdivided half-steps. Freeze separate time
and geometry shares and the acceptance bands before candidate scoring.
Refine the native line mesh independently with time error bounded below
the mesh share. Score encoded Cartesian position and any geometric
interpolation against the smooth provider reference. This identifies the
geometry error floor separately from temporal error. Include distinct
start-time, start-position and endpoint-metric mutants with resolved
first-order errors.

Each collision substep freezes its midpoint background and starts with
the staged four spectra from the first material half-step. The spectra
then change at accepted events. `C` spans `[t_n,t_(n+1))`. Its clock cut at `t_n` is separate
from the snapshot's midpoint epoch. Candidate `AdvanceBefore` processes
only deadlines strictly before `t_(n+1)`. Exact cut ties are due at the
following cut in the verified order. For every accepted event the engine
chooses a feasible one-bin debit/credit before the hazard is formed,
updates the actual encoded phase, re-rates affected readers on that bin
and keeps waiting residual optical depths. Update particle ownership at
material cuts. At arrival invalidate the source-prepared rates, targets
and reader lists and rebase against destination bins with the same
clock/key. The final rebase carries the exact endpoint image into the
next interval.

### 5.3 One host transaction

Select A6 at standalone iteration entry before the existing SWCME
pre-publication and streaming reset. The admitted route calls the real
`amps_time_step()` entry and dispatches the native candidate before any
host write, including the lazy caches. Stage Stage 12 publication, the
departure sampling contribution, scheduled output receipts, source/window
checks and counter/cadence changes with the candidate. Derived wave datums
join the commit. Standalone output uses the same immutable committed image.
Use typed collective failures and bypass the legacy provider profiler and
post-step wave datum writer in the admitted route. Native integration
tests enter through the full standalone iteration with an admitted
configuration, including a compiled control that invokes the old
pre-step publisher and is detected by the guard or entry-to-rejection
readback. Run that control at `niter=9` in a separate ten-step fixture with
12 s steps, so the old profile output is due within the certified 120 s
window. Check the attempted call, committed image and `sw_profile_10.dat`.
[Standalone driver](../../main.cpp:1335) · [Old output cadence](../../main.cpp:94)
· [Native entry](../../main_lib.cpp:1316)

| Order | Required action |
|---|---|
| 1. Capture | Quiesce native readers and workers. Pin the committed physical time and counters, provider/window, current and previous geometry, particle ownership and records, wave authority, reservoirs, external/source/diagnostic state and sampling cursors. Capture identical run identity on all relevant ranks. |
| 2. Prepare | Build all geometry, material, WKB, collision and migration candidates and the full native replacement buffers. Allocate incoming PIC records and thread/ownership tables privately. Precompute output/sampling edits, decoded prospective readback and signed ledger bounds. A rejected candidate cannot advance the sampling interval or next checkpoint epoch. |
| 3. Exchange and validate | Every rank participates in the same exchange/readiness sequence even when it has no particles. Transfer complete private records by stable cell and particle key with no native relinking yet. Compare collectively owned images by sign/units, identities and canonical digests. Check exactly one owner per key and complete cap/ghost/reader coverage. Recheck owner pointers, native buffers and layout tokens immediately before the readiness vote. Reduce failures in a stable order and identify the first failing component and key. |
| 4. Publish | Only after unanimous readiness, apply an allocation-free, nonthrowing commit under the closed reader window. Swap/copy the already prepared state and time/cadence once. Use a shared generation boundary so no reader observes a mixed old/new set. Reopen readers only after all affected ranks have installed the generation. A recoverable error after the first native write is a design defect. An unrecoverable MPI/process failure stops the job. The last durable checkpoint is the recovery boundary. |
| 5. Deliver output | Write only artifacts tagged with an identified completed generation. Prepare temporary files/readback before publication where needed to verify readiness. A post-commit I/O error is a typed output failure against that committed generation, never a claim of physics rollback or permission to advance and rerun it. |

Proposed deterministic layout is one authoritative scheduler per physical
cell. WKB uses one authoritative face transfer across an MPI partition.
For independent collision cells, a stable merged audit can sort by
physical time, cell label and particle key. No rank, thread or buffer
index enters an RNG field. Reader and tie order within a cell follows
A5. Same-cell concurrent mutation is disallowed. OpenMP may prepare
disjoint candidates and enter a deterministic exchange/reduction after
joining. The first MPI fixture puts two active adjacent cells on
different ranks and proves migration and wave transport rather than
merely running replicated cases.

## 6. A6.6 ledgers and A6.7 checkpoint

### 6.1 Separate numerical and physical accounts

Audit A5's staged update with actual decoded particle and wave values.
At fixed collision background use `delta E_i=u_sigma delta p_parallel_i`
with `u_sigma=sigma v_A` and `sum w_i delta E_i + 2 delta W_B=0`. For the
split update, use the A5 ledger below in J. The particle term is the sum of
represented kinetic energies in the declared local-frame bookkeeping.
All W quantities inside the factors of two are magnetic J.

```text
Delta K_particles + 2 Delta W_B + R_external + R_background
    + R_discard + R_migration = 0
R_external   = 2 (W_spatial,out - W_spatial,in + W_spectral,out)
R_background = -2 Delta W_compression + R_particle,material
R_discard    = 2 sum (B_hi + B_lo - ProjectBudget(B)) over reseeded bins
R_migration  = K_out - K_in per cell for internal migration
```

Score the displayed balance for the whole material tube. At each physical
cell, check the kinetic-energy receipts `K_out−K_in` for signed migration,
including both ranks' sides of any partition face. Pair by stable particle
ID and cut in the same frame. The matched internal receipts give
`R_migration=0` in the whole-tube balance. Retain the per-cell/rank evidence
to detect a missing, duplicated or misrouted receipt.
Derive `R_particle,material` independently from the declared material
step and frame convention. Independently decode the native encoded
transfer to detect an unrepresentable debit or phase change. Propagate
operand-based bounds for phase encoding, geometry quadrature, budget
reseed, work/remap and accumulation. Report these separately from
convergence error. Each acceptance bound has named negative controls.

Record cap and side `U P_wave` pressure work separately. Verify both the
intrinsic-energy ledger and the mechanical-flux identity, placing
pressure work once on the physical flux side and once with opposite sign
in the mechanical receipt `R_mechanical=-2 Delta W_compression-P_boundary`.
Track the prescribed Stage 12 force power
`U dot f_ext` and zero heat as separate provider quantities. Local
canonical pseudomomentum `2 W_B/u_sigma` and the prescribed-background
parallel reaction `-sum w_i delta p_parallel_i` at the adopted MHD order
are distinct diagnostics. Keep local scalar pseudomomentum scoped to
its frozen collision background and report physical momentum in the
reviewed common frame.

For any HCI accounting, pin a common control volume and frame for all
terms. As an independent particle conversion witness, the local
gyrophase-averaged boost obeys
`E_HCI = gamma_U (E_pl + (U dot b) p_parallel)`. Use decoded momenta
and the actual pre/post local fields. The transformation of the
background reaction, physical wave flux/work and particle boundary terms
must follow the same retained order. Freeze that mapping and its error
allocation for the claimed scope before scoring a common-frame closure.
Book a change of local frame in its own account.

A5 defines its collision hazard per plasma-frame second. The native step
has an HCI clock. Use one reviewed approximation order for both the
particle material rates and the collision hazard. The instantaneous
local Lorentz relation along physical particle motion can be computed
from velocity alone,

```text
g_t = dt_pl/dt_HCI = 1/[gamma_U (1 + U dot v_pl/c^2)]
```

This factor is meaningful at the frozen collision position, because it
uses the instantaneous physical phase and background. For a gyrotropic
state let `xi=(U dot b) v mu/c^2`. To first order in `|U|v/c^2` the
gyroaveraged factor is `(1-xi)/gamma_U`. The exact average of the
reciprocal depends on the measure. At fixed phase-space coordinates,
write `U dot v_pl/c^2=xi+eta cos(phi)` with
`eta=|U_perp| v sqrt(1-mu^2)/c^2`. Uniform plasma gyrophase averaging of
`g_t` gives `1/[gamma_U sqrt((1+xi)^2-eta^2)]`. The ratio of elapsed
plasma to HCI times over a plasma-time-uniform gyroperiod at fixed
kinematic parameters is `1/[gamma_U (1+xi)]`. A retained higher-order
mapping must specify the averaging measure used for its hazard and
material operator. For a local boost with `U_grid=U`, the HCI relative
velocity components parallel and perpendicular to U are
`v_pl,parallel/[gamma_U^2(1+U dot v_pl/c^2)]` and
`v_pl,perp/[gamma_U(1+U dot v_pl/c^2)]`. Use the reviewed projection
into the material line and its phase variables. A scalar clock factor
only converts time derivatives of the same quantities.

For the proposed leading-order shared Galilean clock, use both the
material and collision rates at that same order. Over the admitted
flow and phase domain, a conservative instantaneous relative bound
for replacing `g_t` by one is
`gamma_U-1+gamma_U |U| v_max/c^2`, relative to the exact factor.
Freeze a bound over the reachable deck energies and propagate it to
hazard integration and material/observable errors. Bound the velocity
addition and line projection error separately for streaming. Any
tighter gyroaveraged bound must use the selected averaging measure.
For scale, at 400 km/s `gamma_U-1` is about `8.9e-7`. The maximum
field-aligned term at 100 MeV is about `5.4e-4` at 0.3 AU and
`3.9e-4` at 1 AU. A higher-order choice requires the matching material
streaming, phase, collision-rate and frame/ledger mapping before
admission. Under either choice carry the same dimensionless residual
depth across cuts. Use moving-plasma fixtures with both signs of
streaming to detect inconsistent conversions between operators.

### 6.2 Restart a complete committed generation

Extend the collective native checkpoint as one versioned encoding, with
a pre-publication decoder/validator. Retain exact edges and the four
independent arrays, budget tails that survive the endpoint, immutable
reservoirs, all exact spectral-account limbs, geometry and flux caches,
the per-vertex material labels and native encoding version,
signed receipts, source/window and host-cadence counters, species/weight
and stable IDs, all clocks/RNG state and event indices. A binary codec
must define the representation of high-precision clock and budget fields
with lossless round trips on supported builds. Bind the build/precision,
profile, configuration, fixture and physical generations to the restart
manifest. Retain existing supported corrected-model checkpoint behavior.
A live restart needs the new state version. It cannot recover missing
helicities, clocks or accounts from legacy aggregate arrays.

Only quiescent committed steps are eligible. Fresh-process resume uses the
same prepare and collective readiness path as ordinary loading, validates
actual decoded positions, seed/state, conservation and lineage, and
publishes once. Add an explicit write-and-continue policy through the
standalone driver's checkpoint cut. The existing save-and-stop policy
remains available to its callers. Compare uninterrupted, write-and-continue
and resumed processes with identical supported ownership/layout. Verify the
writer's cut state, continued state and next random draw and require
identical canonical final state and event trace. Keep any supported output
continuation and portability rules explicit. If a
layout change is outside the approved scope, request it in a rejection
test before native state is touched.

## 7. Task order and deliverables

| Task | Implementation and decision gate |
|---|---|
| A6.0 Entry and baseline | Close A5, review A6 and freeze the software/fixture scope. Inventory the complete standalone iteration and relevant startup/resume paths, including provider pre-publication, accumulator reset, host caches, particle changes, post-step derived wave datums, output and the standalone checkpoint cut. Archive source and native predecessor reports. |
| A6.1 Stage 12 native admission | Bind the exact provider, add checked canonical-radius sampling and trajectory preparation, verify swept coverage and deformation, then pass isolated native admission with actual field-line readback. Keep coupled admission closed. |
| A6.2 Rotating WKB | Extend prepared geometry/quadrature and WKB adapter, pass independent smooth characteristic, flux/GCL and signed account checks. Include both polarities. Establish the order and error allocation before the coupled fixture runs. |
| A6.3 Native particle bridge | Factor the actual FTE-Dmumu and PIC staging seams. Bind one candidate view per material half-step. Verify staged limits, strict pitch retry, smooth focusing, midpoint metric, native label encoding, separate temporal and geometry errors, cooling-on and zero diffusion draws. Implement stable private material-cut migration and typed rejection paths. |
| A6.4 Joined chronology | Reuse the closed A5 engine and order, with candidate-only APIs at every half-step and cut. Verify trace, move/rebase, pause/refill and due transitions on the native image. Require the frozen cap-window certificate for the scored deck. A changed extraction input makes its affected full FWE22/FWE26/FWE30 replays due under the predecessor and D12 rules. |
| A6.5 Atomic host commit | Join immutable provider, geometry, particle, wave, ledgers, sampling and clock in the real host path. Plant failpoints and run the all-rank rollback and success tests. |
| A6.6 Signed accounts | Freeze and test operand-derived bounds, phase encoding, discrete/physical separation of work and receipts, and the claimed frame mapping. |
| A6.7 Live checkpoint | Implement and test exact encoding, native readiness, critical corruption and independent-process continuation for the approved scope. |
| A6.8 Evidence and exit | Approve unique test IDs and fixture freeze before scored runs. Run the agreed layouts, preserve A1–A5 and Track B regressions, measure nightly cost, run named mutants and reconcile the closure record. Document the bounded supported configuration and follow-on scientific gates. |

Tasks overlap at independent seams. Resolve the frame and clock convention
before A6.4's native rate scoring. A6.5's closure requires the A6.6 ledger
checks. The publication gate requires the linked host entry point.
Numeric acceptance criteria, assets and layout claims stay versioned and
hashed with results.

## 8. Required verification cases

The names below are provisional descriptions. Assign stable registry test
IDs after review. All new cases use controlled inputs in SI. Each case
records source/build, fixture/reference digest, seed or forced marks,
enabled physics, time window, rank/worker layout, raw observables,
thresholds and a process verdict.

| Case | Independent oracle and required checks | Negative controls / failure to detect |
|---|---|---|
| Provider and geometry | Actual native current/previous vertices match independent Stage 12 positions, vector primitives, signed flux, cap and side swept volumes, true mass, pressure/entropy and force power. Exercise both polarities, both closed radius endpoints on a frozen set of ray directions and a trajectory with an exact endpoint. Include Cartesian norms rounding outward. Check deliberately exterior canonical radii on both sides and a trajectory that really leaves coverage. | Recompute the rounded norm for coverage, clamp a truly exterior radius, mislabel the legacy Leblanc profile, publish before checking bounds, omit a side, freeze direction, reverse polarity or use an inconsistent native cache. |
| Rotating WKB | High-precision radial/azimuthal characteristic reference, exact parcel and cap integrals, physical stationary/ALE controls and spatial/time refinement. Match reservoir conditions. Compare signed face/pressure terms, on-grid energies, exact external totals and the remapped branch pair under polarity reversal. Freeze tolerances from independent refinement and short-step arithmetic checks. | Freeze `b`, use an Eulerian U flux on material faces, switch a branch sign, add inflow to the empty-reservoir fixture, reuse departed energy after its crossing, drop one pressure-work face. |
| Native FTE-Dmumu material step | Independent smooth integration, exact zero-convection limit and second-order refinement with one and multiple substeps. Require zero deterministic overshoots and folds in the smooth order fixture. In a separate forced-overshoot case require typed rejection, successful replay at smaller `h` and unchanged attempted state, RNG and receipts. Check both pitch endpoints, retry exhaustion and the actual staged provider/metric limits. | Start-time, start-position and endpoint-metric mutants produce first-order error in their corresponding witnesses. A chord-focusing mutant exposes geometry/vertex error. Silent pitch-fold and live-limit mutants fail the named guards. Exercise cooling-off rejection, omitted focusing or strain, double U advection and extra diffusion draws. |
| Native label encoding | Check actual segment ID, binary64 coordinate, decoded label and endpoint chord position against independently computed values. Include nonuniform labels, an exact internal vertex, values on both sides, the terminal cap and a fraction whose encoded index rounds across a vertex. Refine chord geometry separately against the smooth curve at the same label. | Decode into a wrong segment, construct the Cartesian cache from the unstored fraction, round onto the next segment silently or treat physical length in meters as a segment fraction. |
| Shared frame and window | Two signed pitches in the outward Stage 12 field test material increments and elapsed collision deadlines against one reviewed frame/time convention. Freeze numerical bounds below the independently predicted one-operator clock error. Independently check the cap-window inequality using the declared `c+U₀` speed bound and moving geometry. | Apply the conversion to one operator alone, use a host step ordinal increment as physical elapsed seconds, or certify a cap window using only the initial speeds. The initial-speed-only control has a clearance between the initial and universal reaches. |
| Joined collision and migration | Same named A5 replay cases under native staging plus a two-cell cross-rank material-cut witness. Compare stable marks/indices/reader keys exactly, independent numeric rates/deadlines to frozen bounds, actual energy/debits and destination clock. Exercise due/paused/refill and exact cuts. | Stale destination read, extra RNG draw, stale waiting rate, both cells debit one event, early or repeated cutoff firing. |
| All-rank atomic rejection | Hash and independently decode the full committed state before and after rank-local candidate failures. Test each state group with a nontrivial preceding staged edit. Compare physical time, decoded particles, attachments, geometry, owner, caches, RNG, wave and account bits. Next valid step from the surviving state matches a clean replay. | Fail a non-root rank after migration or after a staged collision, inject bad allocation/readback before readiness, mutate a buffer token, reject exterior cap or unsupported action request. A typed finite-wave `Unresolved` stops with no new committed generation. |
| Live persistence | Separate-process write/resume compared to uninterrupted execution, with unequal helicities, nontrivial exact account limbs and an active plus paused/due clock case. Compare native decode and final canonical bytes/trace. Exercise guard on pending state and checkpoint corruption with a valid outer checksum. | Omit budget tail, coalesce L/R bins, rebuild age from host counter, swap phase in stream key, drop reservoir origin or an account limb, load unsupported ownership. |
| Host and predecessor compatibility | Real standalone iteration and `amps_time_step()` path, owner selected once, actual test exit codes and canonical rank digests. Compare existing A1–A5 frozen science metrics and exact artifacts with a clean predecessor. Run affected qualification replays and the related RADIUSN, WKB, MTG, PNW, HOST, CP05C/F, PCLI and Track B regressions supported by the pinned build. | Harness bypasses the standalone envelope or host entry, old pre-step publisher runs in the admitted mode, a legacy writer or source runs alongside the candidate, or missing required evidence passes. |

Use typed component verdicts. An evaluated assertion outside its reviewed
allowance is FAIL. Missing hashes, active unsupported profile, unavailable
capability in a required case, malformed report or execution failure are
ERROR for A6 closure. Rejection controls require the named typed status
and unchanged committed image. Numerical mutants must fail their named
physical or convergence assertion. The native rows require linked
evidence.

## 9. Execution and closure record

Proposed development matrix is strict C++ and ASan/UBSan for source value
kernels, linked native one- and two-rank jobs, then an OpenMP comparison on
the supported native build. Pin the actual application/configuration,
compiler and fixed-step clock policy. Native reports must include a real
ownership partition with cross-rank migration.
Same-layout fresh-process restart is the recovery baseline. Compare
canonical physical fields across approved layouts with exact keys/event
order and exact state wherever guaranteed. Any floating allowance for
cross-layout values must be derived and frozen before running.

On 7 December the owner approved a five-minute incremental wall-time
allowance for A6 within the existing loaded SEP nightly limit, and weekly
placement for the full A6 qualification. Use bounded deterministic nightly
smoke selectable through the CLI or runtime configuration of the standard
SEP runner's `./amps`. Reuse that build for both MPI layouts. Verify the
applied A6 mode and executable identity. Measure the increment to the
shared build and the aggregate startup, I/O and scoring costs. Put any
A6-specific build-time configuration or separate build in weekly, along
with full corruption, convergence, performance
and scientific cases in scheduled qualification jobs with pinned manifests.
Measure setup, communication, solver, per-rank and total elapsed time with
the real native entry point. D12's A5 scheduling remains separate.
A6 proposes no runtime for an unmeasured solver and no reduction of
qualification sample counts to meet a nightly window.

A6 closes only when the record contains the approved scope and IDs, the
A5 and Stage 12 admission receipts, all fixture/reference hashes and
frozen error allocations, per-layout tests and named failing mutants,
actual MPI migration and same-layout resume evidence, predecessor
comparisons, open released-capability limits, and the measured runner
placement. Store report paths with source revision and executable,
configuration and reference digests. Update STATUS, relevant README
commands, input and checkpoint descriptions, and the requirement linkage
without promoting DEV11/CP05/Q04 to a scientific qualification result.
Four-spectrum IV06-equivalent and the full CP05 physics claim still
require their own tests following A6.

## 10. Decisions and inputs for review

| Decision | Disposition |
|---|---|
| Smooth canonical Stage 12 upstream, with explicit starting particles and no new injection or shock crossing in the first case | **User selected on 2026-11-30.** Deck review freezes the actual front schedule, time origin, tube labels and extent, spectrum/particle inputs, polarity runs, sampling and target resolution. Approve the proposed sealed cap-window certificate or review an absorbing-cap account before scoring. |
| FTE-Dmumu first | **User selected on 2026-11-30.** Admitted A6 uses full gyrotropic material equations, midpoint queries and cooling-on. Record the native coefficient and clock configuration. Qualify future Parker/FTE-MFP combinations separately. |
| Physical validity envelope | Review and freeze the first native fixture's weak-turbulence, dispersion, resonance support and MHD-order limits. Use the existing amplitude and warm-plasma studies as evidence for that review. This is a gate for admitting the chosen deck and for any production claim. |
| Frame, clock and ledger order | Approve one order for both material and collision operators. The proposed shared Galilean clock requires pre-frozen hazard, streaming and phase error bounds over the admitted domain. A higher-order choice requires the consistent rate, gyrophase, velocity and energy/work mappings in §6.1. Approve the common-frame control volume separately from the local pseudomomentum audit. |
| First supported layout and restart scope | Proposed fixed-topology standalone one/two MPI ranks with an OpenMP comparison and same-layout fresh-process restart. Decide whether to include changed-layout restart or a coupled SWMF host as part of A6. The SWMF field-line, standard BATSRUS import and provider-radius contracts govern any later such path. |
| Nightly and weekly placement | **User selected on 2026-12-07.** A6 adds at most five loaded nightly wall minutes across all nightly layouts under the existing SEP limit. Full A6 qualification runs weekly. For A5, full FWE27 runs weekly and its bounded deterministic check runs nightly. The 8 December decision defers A5 timing optimization until after physics acceptance. |

The approval record must pin the exact deck/reference revision and the
suite's accepted tolerances. A gap in physical coverage, unsupported frame
mapping, unresolved rotating-field history or unqualified predecessor
blocks the dependent gate.

Draft verification checked the Cauchy map for both polarities, the rotating
strain integral, the conserved ray label, finite-tube volume and spiral-side
sweep with 256-bit arithmetic. The reviewed fixture and reference freeze
are A6 implementation deliverables.

## 11. Review record

The review of draft SHA-256
`61c19eb8bf968e0df333e0edaf8c4e1a55ae61e799f6b97a19364816d0bc39ae`
identified missing material timing, shared frame, cooling and cap-window
rules. The corrections are in §§3.1, 5.2, 6.1 and 8. Section 4 now
specifies the independent WKB parcel and cap integrals, the matched
reservoir oracles and the WKB polarity pairing. Sections 3.1 and 3.2
pin the reference radius and gravity and distinguish the line
coefficients from finite-cap geometry.

The follow-up checked the closed forms and both gyrophase averaging
measures by 95-decimal-digit quadrature, including a one-second cap
increment and the polar limit. In a changing-metric integration witness
the midpoint order was 1.99994, with start and endpoint orders of
1.00281 and 0.99717. The nominal maximum Alfvén speed was 106.359 km/s.
These are independent draft checks. Section 8 defines the tests the
native implementation must pass.

The 2026-12-01 review identified the native departure-position sample,
the live displacement metric and the segmentwise chord focusing
coefficient. The draft now chooses one staged midpoint epoch per
material half-step, spatial midpoint samples and the smooth Stage 12
provider gradient. A development replay of the smooth 0.1 MeV, 0.8 AU,
`mu0=-0.2`, four-hour witness gave temporal orders 1.9997–2.0000 in
label, pitch and log momentum with one or four substeps per half-step.
The departure-position control gave orders 1.0055–1.0059. Independent
piecewise integration of the separate 1 MeV chord-focusing example
retained pitch errors of `3.04e-5` and `2.53e-6` at 0.01 and 0.0025 AU,
respectively. Section 8 requires independent time and geometry tests.

The four closed ray expressions agreed with 70-digit quadrature in
12 cases to within `1e-55` relative. These cases include both polarities
and branches and a short radial increment. The moving-face inversion
was checked separately. The current arclength in the two cap-reach
examples was 1.0104 and 1.0659 times the integrated relative path
length. Section 4 uses a bound on the radial material label. These
calculations are independent draft checks.

The next review confirmed hidden folds in the deterministic pitch
stages and the use of live background and geometry in the ordinary
controller. The A6 draft now specifies a strict material-step policy
and staged limits. A frozen Stage 12 calculation at 0.30 AU with a
100 MeV proton and `mu0=0.99999` gave a focusing timescale of 192.6 s.
A 1,000 s forced trial overshot at a raw midpoint and a 500 s retry
stayed within bounds. The timescale is a diagnostic, and the fixture
and retry acceptance values will be frozen before native scoring.

A direct probe of the existing Cartesian Stage 12 sampler rejected
150 of 1,000 constructed rays at the inner canonical radius and 153 of
1,000 at the outer radius. The rejections matched rounded norms
outside the interval. Section 3.1 now selects the canonical-radius
provider route for sampling and trajectories. Section 5.1 declares the
label-to-segment mapping and the distinct rounding and interpolation
checks. An independent encoding witness rounded `16+f` to 17 for the
largest binary64 `f<1`. On an equatorial spiral, halving the label
interval reduced the midpoint chord error by a factor of four within
the second-derivative bound. These are review checks for the draft.
