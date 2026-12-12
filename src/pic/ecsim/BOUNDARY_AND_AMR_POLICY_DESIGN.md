# Selectable body and AMR policies for full-orbit ECSIM

AMPS keeps the existing geometry, current law, field equations, and restart
semantics as the defaults. Select each alternative at startup through the
owning input block or its typed C++ API. The selection is shared by every MPI
rank. The body geometry can change which event the mover reports, the current
discretization can change which charge continuity law is valid, and the
field boundary can change the Maxwell unknown space. Keep these decisions
explicit so a comparison can vary one method at a time. The implemented
selections are in sections 1 and 6. The other sections specify candidates
and their admission gates.

## 1. Particle geometry and disposition

The existing `material: sphere` block owns these independent selections.
`particle_geometry = trajectory` and `particle_boundary = absorb` are the
defaults. The application can call `SphereMaterial::Configure` after MPI
initialization. Applications with an existing parser use
`SphereMaterial::ParseBlock`. The underlying library entry is
`SphereParticleBoundary::Select(policy, geometry)`. The bounded scalar host
Lapenta2017 mover supports the following combinations.

| Geometry | Absorb | Reflect | Ambipolar |
|---|---|---|---|
| First-contact trajectory | Delete at analytic entry. | Mirror velocity at analytic entry and finish the remaining drift. | Use the current owner-serialized contact-cell budget and continue the reflected drift when rejected. |
| Endpoint | Delete if the endpoint's Cartesian cell centre is strictly inside the sphere. | For an interior endpoint, mirror its radial coordinate to $2R-r$, and reverse the inward normal velocity. | Pending the endpoint-cell charge budget described below. Input reports the unsupported combination. |

For trajectory reflection, with drift $x(s)=x_0+s\Delta t\,v$, find the
first admissible root of $|x(s)-C|^2=R^2$. At that point the unit normal is
$n=(x(s)-C)/R$. The new velocity is $v'=v-2(v\cdot n)n$ and the remaining
drift is $(1-s)\Delta t\,v'$. For radial endpoint reflection, use
$n=(x_1-C)/|x_1-C|$ and $x'=C+(2R-|x_1-C|)n$, and apply the velocity
reflection only for $v\cdot n<0$. At the exact centre the radial model
leaves the state unchanged because the direction is undefined. The
endpoint model supplies no contact location or substep fraction. A
surface-moment accumulator requires the trajectory model.

Publish the geometry and disposition in the run receipt. Include
nondefault selections in the native restart identity. Historical
trajectory/absorb and trajectory/ambipolar identities remain readable
under their corresponding settings. The geometry control exercises
exterior-to-exterior chords, an interior endpoint in an exterior cell,
and an oblique entry. It compares full survivor positions and velocities
on one and four ranks. [Mover and dispatch](../pic_mover_boris.cpp) ·
[Particle boundary library](sphere_particle_boundary.h) ·
[Linked scorer](../../../test/srcGCCenterHalo/check_sphere_geometry.py)

## 2. Admission budgets, charge storage, and restart

Expose a budget backend with four operations: allocate a fixed-mesh layout,
begin a sweep, evaluate and update charge admission, finish the sweep.
The default backend is the existing per-owner read/test/add operation.
Its physical keys identify the cells containing analytic contact. The
alternative backend stages local updates against the published budget and
sums increments at sweep completion. Its physical keys identify endpoint
cells. Local arrivals see previous increments in their local staging area.
Different copies can share the same starting budget. Treat any resulting
layout or order dependence as a measured property of this option.

Both use $Q_c<q$ for positive $q$ and $Q_c\ge |q|/2$ for negative $q$ and add the actual
represented charge $q$ after acceptance. Use the launch base weight and
the particle correction. Preserve sign and global admitted charge through
owner summation. Allocate all potentially reached endpoint cells, including
an interior endpoint several cells from the boundary. The current
surface-cell index cannot always store those endpoints. Freeze the
geometry, move distance, layout, and particle order of the comparison.
Test two simultaneous remote positives, unequal weights, the equality
thresholds, and a restart where the next electron depends on the saved
state. The staged option needs its own layout identity and receipt.

Keep that admission state separate from a charge source. The default
optional uniform AMPS contact store records
$b_i^{n+1}-b_i^n=q S_i(x_c)/V_i$ and publishes both levels.
The comparison tally or budget can be stored and restarted without
feeding Maxwell. A mixed-mesh field source requires a common
space for mobile charge, the charge retained by the body, and the
field residual. Specify genuine surface coordinates and charge units
before introducing that source. Restart must bind geometry, operator,
time labels, stage completion and charge representation. Use the
existing uniform paired-manifest reader as the precedent. [Uniform charge ledger](insulating_body_charge.h) ·
[Uniform restart control](../../../test/srcGCUniformOscillation/FO_BODY_CHARGE.md#correction-response-and-restart)

## 3. Field masks and near-body plasma response

Define a field-boundary policy at assembly and publication. Provide the
existing full-cell, unit-permittivity field-through-body policy by default.
The alternative line-tied policy prescribes zero electric field on the
marked body nodes and keeps the initial magnetic state in the interior.
The conducting alternative constrains tangential electric field in
the surface layer and normal magnetic field there, with a prescribed
deep-interior state. Both need to use the declared node and cell masks.
A conducting layer uses the radial normal of the physical sphere.
The field-through-body option is the common full-PIC insulating case.

Write $e=e_{\rm lift}+Q e_f$, where columns of $Q$ span the remaining
electric components. Assemble the free midpoint problem
$Q^TAQ e_f=Q^T(b-Ae_{\rm lift})$, with the physical
boundary data at the integration time level. Include the magnetic
constraint in the compatible Faraday update. Measure prescribed-row
reactions and energy work. A post-solve clamp would allow particles and
GMRES to see different fields. Check the body row operator against an
independent small direct solve, exercise a nonzero normal $E$ and
tangential $B$, and compare to the conducting-cylinder and
field-through-body fixtures. Propagate the same rules through ghost
publication and checkpoint initialization. Test closure with the sphere
surrounded by fine cells before a mixed body/interface geometry.

The response normalization is a separate policy. The default uses the
full Cartesian metric. For the grid-mask variant an exterior node with
$N_{\rm out}$ of $2^d$ adjoining cells outside the body rescales the
moment by $2^d/N_{\rm out}$. Apply the selected policy consistently
to old current and mass response, and define what happens at zero support
and in mixed-width cells. First compare uniform exterior density and the
response row sums. Next measure $\Delta t\,e_{1/2}^T j_{1/2}$ against
particle work. Row rescaling changes that identity unless the metric
or the adjoint scatter accounts for it. Record the work defect of a
literal reference variant explicitly. [Existing field metric](composite_nodal.h) ·
[Mixed surface charge qualification](MIXED_MESH_CHARGE_AND_SURFACE_FIELD_PROPOSAL.md)

## 4. Current and contact charge transfer

Use one trajectory record with old position, tentative endpoint, physical
legs, substep times, represented charge and any absorption event. The
current library must distinguish diagnostic evaluations from a current
consumed by Ampere. Default remains the existing full-step ECSIM response
$j_{1/2}=\widehat{j}+M e_{1/2}$ in integrated units, assembled before
the push. Both implicit implementations under comparison use this
time ordering.

The alternative trajectory-current method must specify its paired charge
definition and mesh incidence. In the uniform explicit reference the
nodal CIC charge averaged to cell centres is paired with a current from
the difference of particle shapes along a segment. The AMPS face-current
observer instead pairs with direct centre-CIC charge. Both can consume
the same recorded trajectories for a controlled geometric comparison.
Under absorption, close each mobile leg at the actual hit and transfer
the signed charge using the same endpoint shape. Under reflection,
deposit the incoming and outgoing legs. A prescribed endpoint-only
model must give its own deletion transfer rule. It supplies no analytic
impact fraction.

Require a local continuity check, first with recorded paths and then
with self-consistent fields. A new Ampere current changes the discrete
work. Fully couple its gather, scatter, charge and time integration
before making it an optional solver mode. The existing AMPS solver
uses implicit particle response. An explicit current option has its own
time-step limits and may enter through a separate time integrator. Compare
closed periodic paths, oblique crossings, each collected sign, and the
full coupled work ledger using frozen launch positions and weights.
[AMPS face-current observer](centre_charge_transport.h) ·
[Current-tail evidence](../../../test/srcFastWave/STATUS.md#fixed-amr-retained-charge-development-2026-12-11)

## 5. Composite rows and the AMR Gauss correction

Reuse the current composite-nodal trace $P$, curl $L=CP$, and
metric transpose $L^TV_B$ as the base library. Both composite methods
interpolate hanging nodes and scatter their contributions back to the
masters. Use the existing method selection for the field operator.
Introduce a separate trace, wall or plasma-response backend only where
a row comparison identifies a numerical difference. On a uniform mesh
compare rows and matched-gather particle responses before comparing
trajectories. On an AMR mesh test constant and affine interpolation,
symmetry in the vacuum metric, seam ownership, layout equivalence,
and resolved wave phase and reflection. Apply the same tests to a
transverse crossing and to refinement meeting a physical wall.

Keep Gauss correction selectable separately from the field operator.
The default remains the existing deck-selected AMPS correction and its
documented mesh guards. The comparison candidate processes each AMR
level from fine to coarse. It deposits the actual time-weighted mobile
charge, constructs the charge-displacement Jacobian for that deposit,
solves the correction equation on active level rows, and redistributes
markers between levels. Apply consistent selection masks to the residual,
Jacobian and mover. Include an interface proximity margin and reject
displacements into the body or outside active cells. Compare the
predicted charge change with actual re-deposition and check work,
species density, collection and all unscored interface rows. The
correction, static representation and physical surface charge coupling
have separate acceptance criteria. [Parent AMR gates](AMR_RESOLUTION_CHANGE_CLOSURE.md) ·
[Charge coupling gates](MIXED_MESH_CHARGE_AND_SURFACE_FIELD_PROPOSAL.md)

## 6. Fixed hierarchy particle sampling and owner exchange

The `amr: ecsim` library separates marker representation, MPI delivery and
marker population. Omit the block to use the build's existing weight policy,
collective weight publication when needed and no pre-splitting. The field
method continues to be selected in its own input block. A 2:1 crossing
changes the marker correction from $w_s$ to $w_d=w_s W_s/W_d$ on successful
arrival. This conserves the physical number $Ww$ represented by each migrant
and uses the **final** destination after reflection. The native owner
publication resolves a periodic image to the real block before looking up
$W_d$. The optional neighbor delivery uses the same publication and sends
the same species-weight records. Its initial request catalogue uses the
existing collective. Subsequent sweeps reuse buffers and transfer only to
peers on that catalogue. Weight interchange is independent of the field
halo and leaves the particle movement protocol in place. See the exact
syntax and restrictions in [Runtime settings](SETTINGS.md#fixed-hierarchy-amr-policies).

The optional population policy adds samples on the **coarse side** before
future crossings. For a nominal $n_s$ markers per coarse cell and a single
2:1 step, a coarse-side collar cell targets $8n_s$ markers of species $s$.
Within each dip into the policy, split at most one time per eligible
original, from highest represented weight down. Identical states need no
decomposition-dependent random draw. A dry cell stays dry. Place children
at $x_\pm=x\pm\delta e_d$ with unchanged velocity and $w_\pm=w/2$.
Use a displacement cap of $h_d/16$ and half the available distance to a
cell face or centre interpolation knot. Try axes in descending $|v_d|$.
Only the two children in their original cell enter the next field solve.
For any shape $S$ affine in this one coordinate over their common piece,
$\tfrac12[S(x_+)+S(x_-)]=S(x)$. The zero-time change preserves charge,
momentum, kinetic energy and every such local linear deposit. The tensor
of products $S_iS_j$ and the particle-specific field rotation can change.
Reassemble the full particle response after splitting. The linked control
checks that a shape product actually changes, so duplicating coincident
markers cannot pass the placement test.

This is a coarse-side **spatial** splitting policy. A separate merge
policy still needs a phase-space objective. Compare the built-in conservative
velocity resampler with a local phase-space merge on the same thermal and
two-stream control distributions before exposing the merge. Score category
counts, species charge, centre and node deposition, momentum, kinetic energy,
pressure anisotropy and wave damping. Include the zero-shear thermal control,
a low-occupancy cell and separate velocity populations sharing one cell.
A close field-energy ledger alone leaves the pressure and tail changes
unconstrained. Run sphere tests only after code can protect the complete
support of every moved marker and the impact and charge ledgers can account
for population changes. The initial production policy refuses tracked and
custom-state markers, body meshes, periodic image meshes and dual charge
relocation or splitting. It shares no external mesh-library dependency.

## 7. Live hierarchy transfer and field communication

Use the existing mesh split and sibling-coarsen callbacks as the transfer
interface. Factor the transfer into a geometry plan followed by explicit
policies for three data classes. Electric and magnetic fields transfer at
their stored time levels. Conserved cell moments restrict by volume sums
and newly refined moments reconstruct from the old hierarchy. Particles
retain position, velocity and represented number and are routed by the new
physical owner before local correction conversion. Do not interpolate
particle current history or reconstruct the mass matrix by copying its
old coefficients. Recompute the particle response on the committed mesh.

Use ordinary nodal interpolation and leaf volume restriction as a candidate
policy in a zero-time transfer fixture. For a physical composite-nodal run,
qualify the constrained transfer against the *new* mesh's invariants. For
example, with $L$ the new curl and $V_B$ the leaf volume metric, separate
target $B$ into declared harmonic content and a component in $\operatorname{range}L$.
The volume-weighted distance to that space is the stray component that a
subsequent Faraday update cannot repair. Preserve the prescribed harmonic
content and enforce these invariants before scoring accuracy of parent
averages. Transfer each electric history and apply the representable Gauss
constraints with the matching charge definition. Before changing live state,
test split, partial deletion, full removal and translation in both directions,
including a rejected transfer that leaves the old mesh usable. Qualify mesh
and particle ages, callback invalidation, restart at a change and field-only
publication separately. [Transfer contracts R1–R3](AMR_RESOLUTION_CHANGE_CLOSURE.md)

Reuse the existing composite field ownership semantics. Weight delivery
from section 6 establishes only a species-scalar publication. Distributed
field storage also needs unique independent electric owners, replica
broadcast for $P$, and transpose reduction for $P^T$ on the actual fine
trace. Verify periodic seam identifiers, owner migration, the inner-product
identity $\langle Pe,b\rangle=\langle e,P^Tb\rangle$ and zero sentinel
changes outside the field slots before selecting this backend for timing.
Full-vector replication remains the reference for verification. The D1
communication and R1 transfer alternatives have no runnable production
selector until these linked contracts exist.

## Implementation order

1. Verify the selected particle geometry and reflection by analytic
   one-push tests, plus default-path and restart regressions.
2. Implement and compare the staged endpoint-cell budget and its restart.
   Begin the independent projected field-boundary tests in parallel.
3. Measure the near-body response scaling and the AMR Gauss candidate with
   matched particle loading and field closure. Publish each option's
   numerical receipts before registering the corresponding application case.
4. Verify the trajectory current and the physical retained surface source.
   Qualify the bounded AMR sphere through the full claimed duration,
   with surface and interface force budgets and matched uniform controls.
