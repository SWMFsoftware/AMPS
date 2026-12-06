# Constrained Gauss correction — linked particle relocation

This fixed-field verification card exercises the location change after a
trial has supplied candidate endpoints. A separate test exercises the
minimum-displacement solve and the acceptance decision. The transfer must
preserve marker species, velocity, individual represented weight, linked
list consistency, and the next ECSIM density, current and mass response.

Use the full-orbit laboratory-current NORM setup with block dimensions 4³,
global timestep 1/4, uniform Bz=1/8, h=1. Use the periodic 8³ mesh first.
For bounded 16³ meshes use the corresponding periodic-off setting; select
species-local block weights with individual corrections on to exercise
unequal weights. Repeat electron and ion correction on 1 and 4 MPI ranks.
Use both pinned outer faces and the registered field-through-body sphere.
These are manufactured data in the simulation frame, with no external data.

Place a tagged marker of represented weight 2 with its moving coordinate
1/256 cell below each selected upper bin edge. Move it 1/128 cell along
one axis. Use each axis, include simultaneous block and rank crossings,
and preserve a power-of-two parallel velocity tag. The bounded fixtures
omit outer current-boundary support; the sphere fixture additionally omits
moves whose charge hats could modify protected body centres. The negative
test gives just the last rank an invalid endpoint; require all plans empty,
every original position and live list unchanged, and the expected reason.
At the sphere add a tangent, a shallow exterior-to-exterior chord and an
exterior protected marker. All three moves must be refused by the correct
stage, with zero physical hits from numerical relocation. Then place one
physical marker 1/256 beyond the north pole, with parallel velocity -1/32.
Its ordinary full-orbit push over 1/4 time unit must produce exactly one
absorption of that species at the real surface callback.

For every accepted endpoint independently evaluate the centre hats for
density and corner hats for current and the parallel response. With v along
B the rotation leaves v_z unchanged. The expected uniform probe responses are
Jhat_z = sum(q W v_z S_corner)/V and (M E)_z for unit E_z equals
sum(q² W dt S_corner/(2m V)). Check the full particle list at destination
for exact pointer-chain consistency, one copy of each velocity tag, species,
weight and coordinate. Score every physical centre and corner with absolute
bound 2e-11 in the frozen fixture units. Insufficient route coverage or
incorrect refusal, first-deposit, particle or geometry metrics fails this
card; a build, crash or missing numerical receipt gives ERROR. The linked
test emits a FO_GAUSS_RELOCATION record before the numerical checks.

In two private configured checkouts use the normal GNU/MPI host build. In the
periodic checkout configure `test/fo-application-screen-norm` and change
`BlockCells` to `4,4,4` in its selected deck. For the bounded build make the
same change and set `ParticleWeightMode=SpeciesLocalParticleWeight` and
`define _PIC_BC__PERIODIC_MODE_ _PIC_BC__PERIODIC_MODE_OFF_` in its own deck
before `make amps`. Keep individual-weight corrections enabled in both builds.
The test assigns fresh species-local weights on the bounded physical blocks.

Run from separate fresh output directories using each corresponding binary:

```sh
mpiexec -n 4 /absolute/path/to/periodic/amps --fo-gauss-relocation periodic electron
mpiexec -n 4 /absolute/path/to/bounded/amps --fo-gauss-relocation face ion
mpiexec -n 4 /absolute/path/to/bounded/amps --fo-gauss-relocation sphere electron
```

Repeat each with the other species and MPI layout. Physical collection and
transport through time require the main work package's independent gates.

## Linked bounded correction and frozen support

Use the same bounded build and both signed species selections. Run modes
`face-solve`, `sphere-solve` and `frozen`. A pair consists of a movable
charge at X and its opposite spectator at X+d. Choose d=1/128 along x in
a common open CIC piece with X only 1/256 before the upper particle-bin
edge. Since the one-axis shape is linear, on active rows the exact requested
density is the bounded derivative applied to (eta/gamma)d when both old
and new densities are identical. Use one responsive pair; its surviving
columns have rank three. Check every projected density and the nonzero first
face-layer signal, the one accepted endpoint, both signed density snapshots,
velocities, ownership, spectators and protected-marker position at 2e-11.

Include a second pair on the exterior side of the sphere (x=10.25). Its
density hat can change a protected centre at x=9.5 and an unprotected centre
at x=10.5. In the positive sphere case the pair is neutral cell by cell.
In the refusal case displace its spectator by 1/128 along y. The unprotected
rows have no remaining movable derivative there and the tangential perturbation
is volume-charge-balanced. These rows are disjoint from the reachable pair.
The exact unsupported fraction equals the Euclidean norm of this component
divided by the norm of the combined request. Require the production solver
to find both components at 2e-11, refuse before line search, and preserve
every live density and marker. These fixtures invoke the same Configure,
history rotation, CorrectSnapshot, scratch deposit and Commit as the
timestep. They use prescribed snapshots and evaluate one correction event.

The face fixture also places a tangentially perturbed neutral pair in the
outer half cell at x=1/4. Its deposited normal shape factor is exactly one
on the pinned first centre plane after bounded normalization. Its two live
snapshots must retain that tangential charge without contributing to the
requested interior displacement.

## Calibrated admission and atomicity

Use the bounded 16³ build from the preceding card with
`--fo-gauss-relocation MODE electron|ion`. The cell volume is one. The
calibration numbers below are manufactured budgets in NORM density times
the square root of volume. Application budgets require independent data.

Load a single movable marker at X=(4.75,6.75,6.75) with weight one. Give
its opposite-sign spectator a displacement d=(1/128,0,0), leave E=0,
and establish two identical history levels. In addition to the domain
register the x-index 4 layer, a half-open box [4,5)×[0,16)×[0,16).
There are eight responsive centres overall, four on that layer. Run the
following prescriptions with both marker species on one and four ranks.

| Mode | Perturbation and oracle | Required outcome |
| --- | --- | --- |
| `admit-layer` | Spectator weight one. Both regions have exactly reachable b=−(η/γ)ρ. Global/layer absolute bounds are 0.01/0.001. | Two linear and two endpoint admission receipts. Commit the analytic x displacement (η/γ)/128 on the first trial. |
| `absolute-allow` | Increase the spectator weight by 2⁻¹⁵. The residual's global/layer norms are 1.11750865e−5/8.75862843e−6, and its relative fractions 0.1652%/0.1835%. Same budgets. | Both regions admit the projected and realized charge. Check the marker against the independent minimum-norm displacement. |
| `absolute-veto` | Keep the preceding physical state and set only the layer absolute allowance to 1e−6. | Domain admits, layer refuses during linear admission. Zero trials, two unchanged marker records, unchanged old and new charge. |
| `endpoint-veto` | Take Xₓ=4.5+1/512, dₓ=−1/1024 and γ=1/16. With η=1/2, the tangent gives Δx=−1/128, crossing a CIC knot by 3/512. At scale one the real deposit differs from that tangent. All shorter prescribed trials undershoot the request by more than 5%. | Both regions admit the linear image. The domain's actual endpoint receipt refuses at each of seven lengths, including s=1, 1/2 and 1/64. All seven reasons are material budget, with successful geometry and positive predicted decrease. Preserve both marker records and both charge levels. |
| `budget-dual` | Enable the legacy runtime correction first. | Guard abort on one and four ranks with `Gauss: legacy and constrained corrections cannot run together`. |
| `budget-rank` | Give only MPI rank 1 a different layer budget. | Guard abort on four ranks with `Gauss: inconsistent regional budget or geometry`. |

For the imbalanced oracle let D be the eight trilinear hat gradients at
cell fractions (1/4,1/4,1/4). The independent three-dimensional solve
(DᵀD)δ=Dᵀb gives δ=(5730575/748683264,−125/23396352,−125/23396352).
Subtract Dδ from b before taking either regional norm. The test checks the
returned positions and residual norms at 2e−11; refusals require bitwise
unchanged coordinates and charge. Guard cases check the two initial records,
emit a pre-configuration witness, then require a nonzero process status
and the **specific** production error before any configuration-success or
admission receipt. A timeout or missing witness is an infrastructure error.
A passing control verifies the documented decision for this prescribed
state; physical transport and collection are separate gates.
