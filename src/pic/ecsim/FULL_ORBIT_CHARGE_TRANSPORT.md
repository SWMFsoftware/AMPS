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
