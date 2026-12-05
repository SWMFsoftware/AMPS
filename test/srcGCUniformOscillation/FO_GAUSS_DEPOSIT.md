# Full-orbit Gauss charge differential on a uniform grid

## Local test card

This numerical verification card exercises the direct-centre charge deposited by
`PIC::FieldSolver::Electromagnetic::ECSIM::ComputeNetCharge(false)`. It tests
the differential needed by a proposed correction at fixed fields, velocities
and time. Particle positions are restored after each prescribed probe. A
Poisson solve, physical integration and application qualification have their
own gates. This card uses deterministic manufactured data and requires no
observations.

Use `input/test/fo-application-screen-norm.input` on a periodic box and
`input/test/fo-gauss-bounded.input` for the bounded controls. The laboratory
frame is at rest. The mesh is 32 × 32 × 16 unit cells with Cartesian volume
one in NORM units. Use the normal full-orbit startup and linked centre density
exchange on one and four MPI ranks. With the numerical correction disabled,
run `amps --fo-gauss-deposit sheet|oblique|face|sphere electron|ion`. The
sheet and oblique cases use the periodic binary. Use the bounded binary for the
first physical centre layer at a pinned face and beside the registered absorbing
sphere. Each run contains both species at the same initial positions. Each
eligible marker has unit represented weight and the spectator has half that
weight. Select the eligible species by the sign of its physical charge.

For centre shape S, physical volume V and represented charge Q, the
independent tangent is

    grad S_i = grad of the Cartesian product of three linear centre hats
    dX = sign(Q) sum_j lambda_j grad S_j
    (G lambda)_i = sum_p Q_p grad S_i dot dX_p / V_i.

lambda has dimensions of squared length. The linked observer reads the owner
density from the production deposit at the initial and perturbed positions;
the analytical operator is assembled from physical centre coordinates.
For 3-D displacements in an open CIC piece the shape along the path is a cubic
in t. Thus the centred derivative equals the tangent plus exactly the cubic
coefficient times t². Verify that signed discrepancy componentwise against the
independently computed cubic term for t = 1, 1/2 and 1/4. The 3-D run must
resolve at least one such term. Examine every physical centre, the two
quarter-step extrapolations where applicable, charge totals, and restoration
of the original data. The analytical comparison bound per centre is
512 times double machine epsilon times max(1, maximum initial absolute density);
use that bound also for charge-total defects divided by total absolute
represented charge. Require exactly one physical owner per centre.

* Periodic sheet. Put a marker per species at x=3/4 in every transverse cell
  at offsets (3/4,3/4). The adjacent x-centres get 3/4 and 1/4 of the
  represented initial column charge. Set the local lambda difference to 1/64
  across these centres. The forward change of signed density is −1/64 and
  +1/64 at the two planes for either eligible charge sign. Verify a wrong
  species displacement reverses that change and is distinguished.
* Periodic oblique column. Around centre (15.5,15.5,7.5), place one pair in
  each octant at distances (1/4,3/16,1/8) from the centre. A single nonzero
  lambda of 1/16 at that centre exercises the complete 27-centre Gram
  column including mixed directions across block faces. All 27 responses
  must be nonzero and the four-rank run must span multiple response owners.
  A constant lambda must give zero displacement.
* Pinned face. Repeat around (1.5,15.5,7.5). Give outermost centres
  lambda=0 in both the gradient and the deposit prediction. Resolve
  the density change on the first physical plane x=1/2. All endpoints and
  stencil centres lie in the domain. This fixture probes supported
  displacements adjacent to the face.
* Sphere. Repeat around (9.5,7.5,4.5), beside the existing registered sphere
  centred at (8.125,7.875,4.125), radius 1.0625. lambda is zero inside.
  Use the full-cell Cartesian volume of the actual charge deposit; record
  first-layer exterior-centre error as well as all-centre error. The accepted
  trajectories stay outside. Check a second proposed segment with both
  endpoints outside whose interior crosses the sphere; the geometry check
  must refuse the displacement without changing the marker or counting a
  physical impact. The production absorption callback is registered and its
  counters must remain zero during this numerical diagnostic.

Numerical misses are FAIL. Build, initialization, malformed or missing output
are ERROR. Missing linked configurations are SKIPPED. Store both MPI layouts'
logs, source/deck/build hashes, per-centre arrays and per-case results, including
the separately reported first-layer and 3-D defects. The source tree retains
the executable test and this contract. Enabling a corrective displacement
in a simulation requires a later range, boundary, transport, and field-ledger
qualification.
