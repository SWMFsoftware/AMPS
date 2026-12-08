# Full-orbit specular sphere continuation

This linked numerical test uses the host Lapenta2017 mover, a stationary
registered sphere, the production particle-sphere callback and the normal
post-push MPI particle exchange. Length, velocity and time are in NORM
solver units in the body's rest frame. The verification uses an analytical
billiard trajectory and requires no external data, random sampling or
plasma/material model. A separate application policy chooses which physical
impacts receive this response.

The input is the bounded full-orbit application-screen build, four cells per
block, particle weights `SpeciesGlobalParticleWeight`, individual weight
correction enabled, host Lapenta2017, NORM units, no compile-time target.
Use the usual field-through-body 16³ domain. The fixture sets h=1, dt=32,
E=B=0, centre (8.125,7.875,4.125), radius 1.0625. Peak ray speed is below
0.067 in units where c=1. Execute separately for each species on one and
four ranks in fresh output directories.

```sh
mpiexec -n 4 ./amps --fo-gauss-relocation reflect electron
mpiexec -n 4 ./amps --fo-gauss-relocation reflect ion
```

At each of the six axis poles, generate incident normal travel −1.5 cells
and tangential travel −1.5, 0 or +1.5 cells. Prescribe a contact fraction
f=1/4, 1/2 or 1 and set the start by backing up f times the given travel
from the known pole. Only the normal component changes sign at contact. The
analytic first endpoint is the pole plus (1−f) times the reflected travel.
The second endpoint includes one further, full reflected travel. Add one
outbound surface launch and one legacy deletion. Tag each marker by a
distinct dyadic weight and compare every owner bin and state after each real
push and exchange. A second callback on the outbound continuation, a copy
on two ranks, changed signed charge or lost marker fails the card.

Also launch two genuine oblique contacts. Use orthonormal normal/tangent
pairs (3,4,0)/5 and (−4,3,0)/5, then (0,−5,12)/13 and (0,12,5)/13. Travel one
cell along each component, reversing only the normal component at f=1/4.
These detect a Cartesian component-flip masquerading as specular reflection.

Require 58 distinct launch records, 57 unique contacts, 56 reflections,
one physical deletion and one outbound launch receiving no contact. All 57
survivors must reach both predicted endpoints. At four ranks require positive
counts for remote contact blocks and reflected endpoints owned by another
rank. The contact and endpoint coordinate limits are 2e−12, velocity
2e−13 and squared-speed change 2e−14. The full vector comparison separately
checks the normal and tangential components. Final positions and velocities
are checked on physical owners even when the impact callback ran elsewhere.

The following fault controls each require a failing process and the specific
production diagnostic. A timeout, build failure or unrelated abort is ERROR.

| Mode | Fault | Expected diagnostic |
| --- | --- | --- |
| `reflect-interior` | Start inside the sphere and request reflection although the entry fraction is unavailable. | `sphere reflection: entry time unresolved for initially interior trajectory` |
| `reflect-mutation` | Return the new specular code after changing the incident velocity. | `sphere reflection: callback must leave contact, incident velocity and timestep unchanged` |
| `reflect-layer` | On four ranks disable outgoing rank-pair routing for remote reflected endpoints. | `sphere reflection: endpoint outside allocated particle exchange layer` |

The operating contract uses the new callback result
`_PARTICLE_SPECULAR_CONTINUE_ON_SPHERE_` with contact, incident velocity and
step unchanged. For a stationary wall the mover applies
v′ = v − 2[(v·n)/(n·n)]n, n = Xc−C, and traces Xc+(1−f)Δt v′ after the
already-completed Lorentz velocity update. The impulse preserves
½m|v|² and changes momentum by −2m(v·n)n/(n·n). The callback executes on the
launch rank, which may only hold a ghost of the contact centre. A policy
which serializes competing surface-charge arrivals needs an owner operation.

The complementary `reflect-kick` arm repeats both species and MPI layouts,
adding only uniform E_y=25/262144 with B=0. Use f=1/4 and 1/2. Give each
marker its prescribed incident velocity minus qEΔt/m at launch. The first
production field kick must restore exactly the incoming reference to the
reflection tolerance. The surface impulse and remaining drift receive no
extra field acceleration. The following step receives its own full kick.
Compare both endpoints, both velocities and both squared speeds with this
time-staggered solution. There are 40 rays in this arm, one legacy deletion
and one outbound launch. This fixture distinguishes a duplicated field
kick from the energy-preserving wall operation.

Run `reflect-weight` with the same zero-field geometry in a separate
`SpeciesLocalParticleWeight` build. Set the ambipolar policy before mesh
allocation and bracket each real mover sweep with its normal publication
hooks. This trajectory card supplies deterministic callback decisions,
independently of the separate cell-charge policy tests. Set each physical
owner's weight to 1, 2 or 4 according to its block indices and species,
and deliberately set the launch rank's allocated remote copies to 32.
Tag the marker by **represented** weight, initially W=(1+id/256), using
W_ind=W/W_base on its first owner. After each exchange reconstruct W from
the *destination* base and particle record. Require exact W for every marker
and positive counts of unequal-weight crossings on (i) the impact sweep
and (ii) the following, ordinary sweep. Require cross-rank unequal-weight
crossings in both categories on four ranks. This distinguishes destination
owner conversion from reading stale replicas and from converting a reflected
marker twice. Use the same geometry, kinematics and residual limits.

```sh
mpiexec -n 4 ./amps --fo-gauss-relocation reflect-weight electron
mpiexec -n 4 ./amps --fo-gauss-relocation reflect-weight ion
```

The `reflect-weight-third` companion adds a tagged ray to the same
heterogeneous-weight fixture. Run it for electrons and ions on one and
four ranks. At the sphere's outward normal `(-3/5,0,-4/5)` the launch,
contact and first reflected endpoint lie in blocks `(2,1,0)`, `(1,1,0)`
and `(1,2,0)`, respectively (zero-based, four cells per block). The
incoming displacement over a full step is `(-1,1,3/2)`. The ray strikes
at three quarters of the step and uses the remaining quarter with the
reflected displacement `(-43/25,1,27/50)`. The three species base weights
are pairwise distinct. The callback must see this tag in the prescribed
contact block. After the normal exchange, exactly one copy of the same
marker must occur on the final physical owner with individual correction
`(1+id/256)/W_final`. Choosing the contact block's base changes the
answer. The test prints the three owners and bases and the final weight
in `FO_SPHERE_WEIGHT_THIRD`.
