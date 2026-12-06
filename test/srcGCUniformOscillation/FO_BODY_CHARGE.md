# Local insulating-body charge transfer

Use the bounded full-orbit NORM deck `input/test/fo-gauss-bounded.input`, 4³
cells per block and two blocks along each axis. The standalone Cartesian frame
has h=1, dt=1/4, uniform Bz=1/8 and E=0. Run each species on one and four MPI
ranks, once with storage and once with storage omitted. Require no source,
correction, emission or reflection. Each invocation uses a new output directory.

```sh
mpiexec -n 4 /absolute/path/to/amps --fo-body-charge electron store
```

The production Lapenta mover advances one unit-weight marker parallel to the
magnetic field from 1/64 outside each pole of the registered sphere at axial
speed 1/8. A step without a marker separates the two impacts. The point of
contact is exactly the pole. Record the production plasma deposit at that
point just before deletion and after transfer. Independently evaluate each
of the eight centre hats as a product of linear distances. During the two
impacts require the old/new reservoir densities to retain the local signed
charge Q times its hat divided by full cell volume. The empty step must
rotate history without creating charge. Require exactly two physical hits
of the selected sign, and a shared contact stencil on multiple owners in the
four-rank layout.

At fixed E and old charge the operation alone contributes
`delta R_gamma=-4*pi*gamma*(delta rho_plasma+delta rho_body)`. Score gamma=0.51
and 0.5. The storage arm must cancel this jump, and the omitted-storage arm
must reproduce the signed missing charge and a resolvable nonzero jump.
The maximum absolute error bound is 256 machine epsilons times
max(1,4*pi*abs(Q)) in the fixture's NORM units. Scientific mismatches are
FAIL; a build, allocation or callback error is ERROR. There is no external
dataset or stochastic parameter. This prescribed-field test qualifies the
impact accounting only. Surface potential, field response, restart and
plasma collection each have separate tests in the parent work package.

## Correction response and restart

The `corr-*` controls supply two stationary opposite-sign half-weight markers
on the tangent line through the impact. The CIC sum of their two shapes is
exactly the negative of the unit contact charge because their x displacements
are equal and opposite inside one open CIC piece. Verify a zero request and
zero near-body displacement with the retained charge and independently with a
frozen snapshot marker carrying the same charge at contact. In the shadow
and fault arms first verify the real signed transfer, then clear its new
profile in the disposable fixture. The production configuration guard stays
active. Omit both representations and
require a resolvable incompatible request. The protected-mask control must
refuse to move nearby plasma despite its resolved full-domain missing charge.
Add a reachable request away from the body by shifting the frozen partner of
a neutral remote pair by 1/128 cell. Require actual motion of the eligible
remote partner exceeding 100 times the 2e-11 NORM snapshot tolerance; surface
markers must stay within that tolerance. Every case must record exactly one
physical hit and zero correction-induced hits.

The `restart-*` control uses 6 physical steps and a split at completed step
3, after bounded plain-ECSIM K1 is scored on the same layout. Two opposite
charges hit at steps 1 and 3, the next step is empty, then a third charge
lands on a different stencil at step 5. The driver uses the qualified bounded
field-only halo exchange. Check both persistent signed body-charge profiles,
their global integrals and cumulative hits, and R_gamma/R_half at every step.
The particle-side callback saves cumulative hits. The checkpoint binds charge
layout, material and impact fixture. A wrong-material restart must refuse
before advancing. Both serialized profiles compare exactly on initial read.
Independently evolved sums use 2e-11 in density and 4*pi*2e-11 + 512 machine
epsilons for each residual. Require a resolved old profile and resolved
old/new difference at the split. The full launcher runs seven impact and
correction cases, three closed-volume field cases, and one restart comparison
per species and layout (44 scored rows). `--accounting-only` runs the 32
impact, correction and restart rows. Each represented weight is divided
by the actual local block base before launch. In the block-local-weight
deck initialize that base on every allocated block after timestep setup.

```sh
python3 test/srcGCUniformOscillation/oracle/fo_body_charge.py \
  /path/to/bounded/amps /path/to/new-results --k1-bounded /path/to/bounded/summary.json
```

## Closed-volume Maxwell diagnostic

The `maxwell-base`, `maxwell-halfdt` and `maxwell-fine` cases keep the physical
box [0,8]³, the uncharged insulating sphere at (4.125,3.875,4.125), radius
1.0625, and the interior flux surface [2,6]³ fixed. The mesh/timestep pairs in
NORM units are (1,1/4), (1,1/8) and (1/2,1/4). Each starts with a collocated
neutral pair, represented weight 1/16384, 3/128 outside the north pole.
The incident species starts with v_z=-1/4 and its partner with v_z=+1/4.
There is no source, emission, correction, dielectric contrast or imposed E.
Run through physical time 6 on one and four ranks with each impact sign.
This is a numerical experiment with homogeneous Maxwell material coefficients.

For the free-charge reference reconstruct each live marker's fraction in
the cube from independent centre hats and its measured position. Add the
incident charge, calculated from the launch weight and species charge,
after the observed impact; the surface and its entire supported stencil lie
inside the integration volume. Retain both charge levels and compare to their
arithmetic mean at the integer E level; report the 0.51-weighted alternative
alongside it. Check each raw charge sum against production plasma-plus-body
charge, and check that t=0 encloses zero and t=6 encloses exactly one signed
launch charge at both levels to roundoff. Independently integrate the measured
normal E on the six faces by 4-corner face quadrature; summing the production
centre divergence in the cube must give the same flux to 512 machine epsilons
times the accumulated absolute terms. Report the signed flux/free-charge
discrepancy normalized to the magnitude of one represented charge at every
step. This residual is a **measurement**; its application acceptance budget
has not been supplied. A PASS for the independent accounting and quadrature
checks does not qualify the material, potential or plasma collection flux.

At the post-field-update observer (before the next particle advance/deposit)
integrate the actual laboratory current through the same surface. Evaluate
`Jhat + M E_theta` from the consumed corner rows and canonical midpoint E,
with all 27 neighbouring three-component vectors. Use the signed nodal face
areas, including half and quarter end weights. Report the running time
integral of outward current. Its sum with the independent final field flux
divided by 4π measures the closed-volume Ampère remainder. Subtracting the
independent enclosed free charge from minus the integrated current measures
the discrete current/charge continuity discrepancy. The sum of these two
signed contributions is the measured Gauss defect. Record exactly one
current sample per advanced field level.

As a separate zero-self-force estimate, take `T(z)=max(0,1−abs(z−6)/h)`.
The uniform normal motion crosses the upper z face. Its electron/ion corner
CIC weights sum to one over x and y there. The incident partner contributes
on the first consumed current only and the survivor contributes every step.
Consequently the predicted ratio of final field-inferred to actual enclosed
charge is `(v dt/h)[T(z0) + sum_n T(z0 + n v dt)]`, with v=1/4 and
z0=667/128. Its shortfalls are 111/2048, 241/4096 and zero for the base,
half-step and fine-mesh cases. The source scorer computes these exact
fractions from the geometry. The production run advances particles in the
self-consistent field and reports the measured departure from this limit.

```sh
python3 test/srcGCUniformOscillation/oracle/fo_body_charge.py \
  /path/to/bounded/amps /path/to/new-results --maxwell-only
```
