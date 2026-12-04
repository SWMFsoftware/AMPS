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
