# Guiding-centre magnetic-pair operator checks

The standalone check exercises the same quadratic weights, analytic gradients,
wall fold and cell-to-corner current contribution used by the opt-in
`S2_CENTRE` ECSIM build. The reference evaluates the cardinal spline on its
extended lattice. It checks partition of unity, finite-difference derivatives,
the gather/deposit transpose, exact `31/32` quarter-cell wall weights and the
zero normal derivative at an exact wall. For the current contribution it
checks zero total current and `Σ_corner J_M·E = c M·curl E` on an anisotropic
cell using an affine electric field and an independent exact curl.

Run from the AMPS root.

```sh
c++ -std=c++17 -O2 -Wall -Wextra -Werror -Isrc/pic/gyro \
  test/srcGCMagnetizationPair/test_stencil.cpp -o /tmp/amps-gc-s2-stencil
/tmp/amps-gc-s2-stencil
```

This check exercises the local operator. Linked GCV-02 separately exercises
AMPS node storage, MPI assembly, the production field operator and the full
field/particle work identity. See [the test card](../../src/pic/gyro/PHASE2_DESIGN.md#581-test-card-gcv-02-s₂-pair-adjointness-and-divergence).
