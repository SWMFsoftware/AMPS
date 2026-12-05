# Recovering the current carried by a drifting charge perturbation

## What the first-deposit experiment identifies

A periodic full-orbit test loads a positive and a negative species with the
same laboratory velocity, allowing their number densities to vary independently.
With constant B and E = −U × B/c, a particle streams uniformly at U. Its
contribution to the laboratory Maxwell current is its represented charge
times U times the corner CIC weight divided by cell volume. On this fixture
the shape is affine along the entire step and its value at the midpoint equals
its exact time average. The signed perturbation therefore has a nonzero
spatially resolved current even though its volume integral vanishes.

Let αₚ be the native full-orbit rotation, G the corner-to-particle electric
gather, D the volume-normalized scatter of represented charges, M the
consistent mass matrix, and S the final single-stride current smoother. With
these definitions Ĵ = D[αₚvₚ], Jshift = D[αₚ G U], and
M E = D[(qₚ Δt/(2mₚ)) αₚ G E]. The currently implemented comoving law is

    Jold(E) = S(Ĵ − Jshift) + M(E − Em),     Em = −U × Bcorner / c.

Bcorner is the arithmetic mean of the eight incident centre fields. U and Em
are fields on corners. For common drift recovered exactly by the estimator,
uniform B and E = Em, each term on the right vanishes separately. This holds
even on full support, at finite marker density and for nonzero local charge.
Changing how the empty-node velocity is interpolated cannot recover that
lost current in the homogeneous limit. The laboratory control exercises the
same production charge, deposited mass and prescribed trial field.
[Measured experiment and replay](../../../test_output/gc_pic/fo-sparse-current.nYEXqOwt/README.md)

## Opt-in current for the cold common-drift limit

The advective mode retains the resolved common-drift response of the native
particle discretization. Adding Jshift + M Em to the above law yields exactly

    Jtrial(E) = Ĵ + M E + (S − I)(Ĵ − Jshift).

For uniform U and B the particle identity
αₚ[U + qₚ Δt Em/(2mₚ)] = U follows from the same midpoint rotation used by the
deposit. The restored term in this limit is the signed corner-CIC charge
carried at U. This identity is independent of mass ratio. The two terms cancel
algebraically out of the simplified formula, so the implementation reuses
the existing explicit deposit and full implicit mass action. The
only change relative to the laboratory field current on a positive-support
row is δJ = (S−I)(Ĵ−Jshift). Keep the laboratory row on zero smoothed support.

Applications select the experimental source with the collective
`ComovingCurrent::Configure(ComovingCurrent::Mode::Advective)` API.
For varying U and B, interpolation, rotation and multiplication do not commute.
The derivation establishes the cold uniform-drift limit only. In a warm SW-1
load, restoring the advective response can also restore the noise and heating
that motivated the original modification. In a charged coupled launch the
electric perturbation and the trajectories evolve away from the manufactured
orbit.

## Verification and application qualification

1. Evaluate the unsimplified and simplified forms independently on the existing
   frozen cold records. Require laboratory and trial to pass the approved 1%
   complex-mode and first-layer limits at both charge amplitudes. Repeat the
   support, rest, neutral, zero-support and MPI controls. Inject a wrong sign
   on Jshift and require a current error at a nonzero mode. In the linked
   build inspect both NEW and LEGACY first-solve RHS rows. A neutral
   nonuniform shear forces a measurable difference between laboratory and
   advective sources even when both pass the uniform transport checks.
2. Derive the local two-push charge ledger for the actual direct-to-centre
   AMPS charge and corner current. Run two coupled pushes from the discrete
   Gauss-compatible launch. Resolve divergence, solver residual and stored
   field-rounding terms. Bound physical transport against the separately
   refined full-orbit reference. A corner-CIC prescribed-current PASS alone
   cannot qualify the centre-charge continuity equation.
3. Keep the laboratory mover and the exact deposited mass action. At
   θ = 1/2 the change in total field plus particle energy due to changing the
   Maxwell current is −Δt Σg Vg Eθ,g · δJg, up to solver/storage residuals.
   Independently check its signed value and accumulate it with physical
   particle/field energies on the same steps. Add an injected work-sign error.
4. With the same seeds, replay laboratory, original comoving and trial currents
   in the paired moving/rest 16- and 64-marker thermal screens. Require the
   existing thermal, drift and solver gates. Then evaluate a resolved shear
   and a coupled taper before considering open boundaries or a body.

Each step distinguishes success on its stated fixture from application
qualification. Promotion to a production application remains open.
[Parent work package](FULL_ORBIT_IMPROVEMENT_PROPOSAL.md#a2-test-cards-for-the-evaluator-and-three-linked-fixtures)

## Two-push result on the cold periodic mesh, 4 December 2026

The 52 laboratory and advective runs on one and four ranks satisfy the
two-push charge and signed-work identities. Both deliberate faults were
detected on both layouts. In the moving charged taper the maximum local
two-push continuity defect is 3.25×10⁻⁵ for the laboratory arm and
4.14×10⁻⁵ for the advective arm (positive modulation, four ranks, NORM
charge-density units). The change in the Gauss residual agrees with that
defect and the measured solver and storage terms. Closing this identity
quantifies a nonzero local discrepancy.

A separate comparison used the retained cold marker sheets with their
physical CIC half-width held fixed. At the moving taper edge the first-step
current differs from that converged reference by 2.85% in both arms. On
the second step the laboratory error is 6.37% and the advective error is
36.28%. The second-step complex-mode errors are 0.483% and 1.109%,
respectively. On full support the moving laboratory arm meets both
criteria on both steps, whereas the advective arm misses both on step two.

The coarse loading defines charges at marker positions. Choosing a
subcell density for a physical refinement is an additional specification.
The sheet comparison is scoped to the stated interpretation. Before a new
qualification trial, freeze that loading and compare timestep and spatial
refinement independently at fixed physical times, sheet/edge locations,
physical cloud width and observation scale. For a continuous slab, freeze
its density and refine the marker quadrature as well. Use the laboratory
arm to measure the error shared by both schemes, then evaluate the extra
advective error on the same meshes. The approved 1% and 0.2% limits still
apply. The thermal wind comparison remains pending.
[Run instructions](../../../test/srcGCUniformOscillation/README.md#full-orbit-two-push-current-gauss-and-energy-ledger) · [Measurements](../../../test_output/gc_pic/fo-coupled-ledger.6MJg2nUb/README.md)

## Qualification loading and converged observables

The qualification fixture fixes a continuous initial species density by
linearly interpolating the original laboratory-frame knot values at
x=i+1/2. A triangle is used to define the initial density in space. Its
constituent particles then accelerate in the local field. AMPS represents
this loading by equal physical quadrature intervals in x and its native
CIC shape on each mesh. This distinguishes grid refinement of one physical
plasma from decreasing the physical width of a set of rigid charged
sheets. Each timestep launches from the same integer-time positions and
drift. Both current laws see the same species weights at each resolution.

In this axially varying cold fixture let u and v be the x and y species
velocities. Until characteristics cross, the independent continuum
equations in Gaussian units with c=1 are

```text
∂t n_s + ∂x(n_s u_s) = 0
(∂t + u_s ∂x)u_s = (q_s/m_s)(Ex + v_s Bz)
(∂t + u_s ∂x)v_s = (q_s/m_s)(Ey − u_s Bz)
∂t Ex = −4π Jx                  Jx = Σ_s q_s n_s u_s
∂t Ey = −∂x Bz − 4π Jy           Jy = Σ_s q_s n_s v_s
∂t Bz = −∂x Ey
```

The discrete counterpart used for scoring is the laboratory-frame
Maxwell current, reconstructed at the native three-dimensional corners
from the rotated field buffers, returned electric increment x and signed
linear residual r=b−Ax. With θ=1/2 it satisfies
4πJ = curlₕ[(B_new+B_old)/2] − (x+r)/(θΔt) up to magnetic field storage
roundoff. The score uses the signed current averaged over each physical
quarter-time interval. It preserves the phase of the fundamental Fourier
coefficient and the worst local vector on either original edge plane.
[Refinement card](../../../test/srcGCUniformOscillation/FO_LOADING_REFINEMENT.md) · [Production runs and independent references](../../../test_output/gc_pic/fo-loading-refinement.fW9ohcFK/README.md)

With Δt=1/16 the moving taper's second-interval local current errors were

| Physical cell width | Laboratory current | Advective current |
|---|---:|---:|
| 1 | 42.736% | 129.971% |
| 1/2 | 11.158% | 31.517% |
| 1/4 | 2.712% | 7.803% |

The last two levels give observed spatial orders of 2.04 and 2.01 for
this observable at fixed timestep. On h=1/4, halving Δt changed the same
errors from 2.663% and 7.295% to 2.712% and 7.803%. The largest change
when doubling the axial quadrature was 0.151% of the relevant reference
scale. These measurements identify a grid-dependent edge error in both
arms on the tested meshes. Its size is greater with the advective source.
Both arms resolved the fundamental at the finest moving taper, and both
passed the uniform-support comparison at that resolution. The 1% local
criterion for the sparse boundary remains open.
[Per-observable verdicts](../../../test_output/gc_pic/fo-loading-refinement.fW9ohcFK/transport/summary.json) · [Refinement curves](../../../test_output/gc_pic/fo-loading-refinement.fW9ohcFK/moving-taper-refinement.png)

## Origin of the local current error

On the finest mesh (h=1/4, Δt=1/16), the moving left edge at x=15 had a second-interval laboratory longitudinal error of +2.711% of the point edge scale. Applying the corner CIC tent to the independent continuum current accounts for +1.902 percentage points. The coupled laboratory current differs from that CIC target by another +0.810 points. At x=17 the terms are −1.644 and −0.723. These spatial observations use the same continuum evolution, physical locations and time averages. The remainder includes errors from the other particle and field operations.

The advective explicit correction at x=15 adds +5.103 points in that interval. Evolving on the advective history changes the native midpoint particle current by −0.013 points, giving a measured difference of +5.090 relative to the laboratory run. At x=17 the corresponding terms are −4.631 and +0.010. At rest the x=15 terms are +34.245 and −0.082 on the smaller rest-frame reference scale. The explicit smoothing of the peculiar current is therefore the main source of the additional local error over this short test. Eight four-rank runs independently close the deposited midpoint current plus the stored explicit increment against the Maxwell current, with maximum absolute discrepancy 1.98×10⁻¹⁷ in Gaussian NORM. Both current laws still exceed the 1% physical edge limit in the second interval. [Attribution contract](../../../test/srcGCUniformOscillation/FO_EDGE_ATTRIBUTION.md) · [Measurements, numerical uncertainty and fault controls](../../../test_output/gc_pic/fo-edge-attribution.4TSDXnKx/README.md)

## Warm-wind and finer sparse-edge comparison

The paired 45° SW-1 experiment rejects the advective estimator for moving warm plasma under the existing 5% temperature and 1% drift limits. At 64 particles per species per cell the local-smoothed estimator met those limits on both seeds. All three estimators met them in the paired rest runs. At 16 particles all three missed. The comparison exercises a uniform periodic wind for 32 steps. Vacuum corners, a bounded wake, long-time evolution and a body have distinct verification requirements. The signed current-work ledger closed even in cases with severe thermal errors. [Temperature and work results](../../../test_output/gc_pic/fo-priority1.u6V0r3z8/warm-result.json)

For the cold laboratory estimator the moving-edge point error fell from 2.712% at h=1/4 to 0.582% at h=1/8 in the second interval. At rest, the errors were 19.412%, 5.432%, 1.545% and 0.381% at h=1/4, 1/8, 1/16 and 1/32 respectively on the translation-invariant tile. The h=1/32 launch uses q=32 axial quadrature markers per original length unit; the scorer includes an h=1/16 run with that same q for a grid-only comparison. Apply the point, complex-mode, quadrature and layout gates together at the chosen configuration. A tile permits local resolution studies; full-domain memory and results are reported separately. [Contract](../../../test/srcGCUniformOscillation/FO_WIND_AND_FINE_EDGE.md) · [MPI and full-box evidence](../../../test_output/gc_pic/fo-priority1.u6V0r3z8/README.md)

At h=1/32 doubling q to 64 changed the scored observables by at most 0.049%; switching to one rank changed them by at most 1.79e-10%. Halving only the timestep changed them by at most 0.046%. Both frames passed all point and complex-mode limits on the tile. The unusually small moving h=1/16 nominal error has a 0.210% particle-quadrature sensitivity, above its 0.2% limit. [Resolution and control results](../../../test_output/gc_pic/fo-priority1.u6V0r3z8/tile-result.json)

The one-rank moving h=1/8 pilot on the original 32 × 8 × 8 physical box reproduced the tile's point and mode scores in both windows. Its worst edge error was 0.581735%. The remaining full-box controls and finer full domains are packaged for a cluster. [Full-box pilot and qualification coverage](../../../test_output/gc_pic/fo-priority1.u6V0r3z8/cold-result.json)

### Onset and destination of warm-wind energy transfer

In the periodic 45° moving wind, the advective and local-smoothed currents first give measurably different bulk, velocity-spread and field energies on step 2, on both seeds and at both marker counts. Four new production replays at 64 markers separately measured the electric and magnetic field response on each of the first four steps. For moving seed 101 the magnetic energy gain at step 4 is 4.60e−5 NORM with the advective current and 3.19e−7 with local-smoothed. The advective arm crosses the 5% temperature magnitude by step 4 on both 64-marker moving seeds.

By step 32 the moving advective runs have lost 8.66–8.73% of the initial ion bulk energy. The electron velocity-spread gain is 0.01917–0.01926 NORM; the modified Maxwell source adds net work of 0.00287–0.00293. The ion parallel temperature has risen about 32% against the launch field, and about 199% against the evolving local field. Electron parallel temperature rises at least 470% with either projection. The global velocity spread can include differences in local bulk velocity. Stepwise particle, field and extra-source energy close to 4.02e−15 in these units. The data identify the step and energy channels for further investigation; a spatially resolved test at the second assembly is needed to isolate individual terms of the changed Maxwell source. [Diagnostic and reproduction](../../../test/srcGCUniformOscillation/FO_WIND_HEATING_ATTRIBUTION.md) · [Measurements, energy partitions and replay identities](../../../test_output/gc_pic/fo-wind-heating.9Q5qBv5P/README.md)

### Step-2 wind current at identical particle and field inputs

The source replay now resolves the difference at the second assembly. In the
45° moving SW-1 case, the corner charge times the smoothed corner velocity
reproduces the vector source difference with 2.83–2.85% relative RMS error
across seeds 101 and 203. Here the corner charge is the signed corner CIC
scatter of represented particles. AMPS uses a distinct centre charge for its
Gauss diagnostic. Of the source-difference power, 99.93% lies in the flow
component and 98.64–98.71% is at wavelengths of four cells or shorter along
at least one axis. In the rest controls the RMS current difference is about
11,000 times smaller. These measurements use two million markers per state
and the actual assembled second-step RHS.

For each identical incoming state the advective minus local-smoothed source
is the rotated drift current plus the mass action on the motional field.
Both terms are large; their sum is predominantly carried charge. The work
depends strongly on which solved electric midpoint is used. On the two moving
advective fields the carried term supplies 99.985–99.994% of the signed
common-field source contrast. Allowing the electric field to respond in
each actual solve largely cancels that contrast in the domain-integrated
energy change. On the two seeds the observed difference of extra source work
is +4.46e-7 and −5.71e-8 in NORM energy units. This identifies the first
source and spatial scale that distinguish the estimators. Determining how
the component scales with marker count or how it drives the accumulated
species heating requires a further controlled comparison. The cold sparse-edge
flux requirement still applies to any proposed change. [Test card](../../../test/srcGCUniformOscillation/FO_WIND_HEATING_ATTRIBUTION.md#step-2-source-on-common-particles-and-fields) · [Measurements and spectra](../../../test_output/gc_pic/fo-wind-source.4BWGREoy/README.md)

### Particle-count dependence of transported charge and warm-wind heating

At fixed density, grid and timestep, increasing from 16 to 64 to 256 markers
per species per cell approximately halved the step-2 short-wavelength
charge and current RMS at each increase. The exponents for both quantities
were 0.494–0.506, consistent with independent sampling. The moving-minus-rest
electron temperature excess at step 2 also decreased from 3.82–4.01 to
0.23–0.24 percentage points over this range. By step 32 the same excess was
still 461–463 points at 256 markers. Both 256-marker moving advective
runs failed. Their matched moving local-smoothed and advective rest runs
passed. At 16 markers even the rest controls exceeded the 5% limit through
electron cooling. The comparison identifies the particle-number dependence
of the initial source and shows why raising the count alone to 256 does
not qualify warm advective transport. The four signed cold controls passed
their prescribed first-deposit flux checks. The finite-amplitude response
and transport near a body have separate qualification requirements.
[Full matrix, energy closure and spectra](../../../test_output/gc_pic/fo-wind-count.3cSZpG44/README.md)

### Signed charge perturbation in the uniform warm wind

At 64 markers per species per cell the signed SW-1 experiment resolves the first-solve longitudinal current at wavelength 4h. In the moving launch, subtracting the local-smoothed explicit source from the advective source yielded +3.43443×10⁻⁷ in the signed Fourier coefficient, consistent with the independently deposited corner charge times U. The change in the native midpoint response was −3.40043×10⁻⁷. The longitudinal Maxwell-current difference was +3.40012×10⁻⁹, or 0.990% of the explicit-source difference. These measurements use the same particles and old magnetic field on both sides, but each estimator has its own self-consistent midpoint electric field. The signed current passed an independent longitudinal Ampère check on every step.

The moving advective run already heated the electrons by 479.83% parallel and 415.94% perpendicular to the fixed launch field with zero imposed charge modulation. Imposing ±1/4096 changed the sign-averaged terminal temperatures by −0.553 and +0.283 percentage points. In the moving local-smoothed zero control the changes were −3.44% and −3.68%. The imposed charge response itself does not remain proportional to amplitude throughout the advective run. The relative norm of the difference between the full signed charge history and twice the half-amplitude history was 69.1%, versus 0.069% for the moving local-smoothed runs. Thus the late charge response cannot be extrapolated by a single linear gain. These runs constrain the incremental response of one mode, sample and short time window. They leave the mechanism of broadband heating and the coupled sparse-edge qualification open. [Launch equations and measurements](../../../test/srcGCUniformOscillation/FO_SIGNED_WIND_RESPONSE.md) · [20-case results and time histories](../../../test_output/gc_pic/fo-wind-response.ZTTuefaB/README.md)

### Work by wavelength in the unseeded full-orbit wind

On the same 64-marker level-zero wind, the advective and local-smoothed species work first separated above the two-run accounting budget on step 2. In the moving frame the largest net work difference for both species over steps 1–8 and 1–32 was at zero wavenumber on both thermal seeds. At step 32 the cumulative advective-minus-local-smoothed electron work for seeds 101/203 was +0.01396/+0.01398 in the uniform mode, −0.000541/−0.000546 at longer nonzero wavelengths, and +0.00575/+0.00568 at wavelengths of four cells or shorter on any axis. All values are signed NORM energy integrated over the periodic box. The uniform ion contributions were −0.01396/−0.01398. The two currents gave an electron-work difference of only +1.77×10⁻¹⁰ at rest on seed 101. [Six linked trajectories and spectra](../../../test_output/gc_pic/fo-wind-spectral-work.C1WMkPfi/README.md)

The changing uniform electric field and the original motional background can be separated in the measured work. For seed 101 the evolving uniform field contributed +0.01428 to the electron work difference and the original motional background contributed −0.000314. More than 99.9% of the evolving uniform contribution came from its x component, along the wind, on both seeds. The independently advanced periodic-mean Ampère equation reproduced the measured midpoint mean to within 1.85×10⁻¹² of the guide-field magnitude over the campaign. This measures the field through which ions and electrons exchange net kinetic energy. A spatially uniform electric field accelerates every marker of a given species equally, so its direct work on velocities relative to the instantaneous species mean is zero. The conversion into the observed global velocity spread remains an open mechanism. [Mean-field replay](../../../test_output/gc_pic/fo-wind-spectral-work.C1WMkPfi/uniform-ampere.json) · [Equations and verification criteria](../../../test/srcGCUniformOscillation/FO_WIND_SPECTRAL_WORK.md)
