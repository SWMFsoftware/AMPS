# Independent finite-groove force reference

The V7 reference uses the closed 60° and 90° specimens and the exact
metre coordinates from the native benchmark fixtures. Each specimen has
two inward-facing groove walls, outer faces, finite end faces and lip
faces. The geometry audit checks outward winding, edge closure, signed
volume and the correspondence of the fixture normals to the printed
coordinates. The collisionless reservoir is atomic oxygen at 293 K
with \(n=10^{14}\,\mathrm{m}^{-3}\), directed along mesh negative Z at a
speed ratio of 5. The uniform wall temperature for diffuse scattering
is 300 K. The specimen and reservoir are controlled test inputs.

## Force integration

Let \(f_V\) be the normalized three-dimensional drifting Maxwellian and
\(R\) the radius of a sphere that strictly encloses the specimen. For each
reservoir velocity \(\mathbf v\), a ray begins on an upstream disk of
radius \(R\), perpendicular to \(\mathbf v\). The line can reach any
point on the specimen from that disk. Sampling uniformly over the disk
and drawing \(\mathbf v\) from \(f_V\) assigns each trajectory the incident
flux factor \(n\pi R^2|\mathbf v|\). Rays that miss the body contribute
zero momentum.

The independent tracer uses plane crossings and barycentric coordinates
for all printed triangles. It finds the nearest inward crossing,
including those on the lip and end faces. Specular impacts reverse only
the normal velocity and retain the speed. For diffuse reflection, the
angular view-factor integral uses the Lambert cosine measure on the
outward hemisphere. Sampling its projected unit disk generates that
measure directly. The reflected speed and direction are independent
for a diffuse flux Maxwellian. Geometry and the number of bounces depend
only on direction in the absence of gas collisions. Therefore the
conditional impulse can use the effusive mean speed
\(3\sqrt{2\pi}\sqrt{k_B T_w/m}/4\) times the generated direction at each
bounce. The integration has no AMPS sampling, mesh service or particle
mover dependencies.

The total impulse is \(m(\mathbf v_{\rm in}-\mathbf v_{\rm escape})\).
The first impulse ends with the first reflected velocity. The
impulse from second and later hits is the difference
between that first reflected velocity and the final escape velocity,
times \(m\). The summed vectors must close. The ratio of later drag to
total drag uses signed impulses projected on the incident bulk velocity.
The reference requires every traced history to reach escape. A
separate vertical 90° specular ray verifies two successive hits and
reversal of the original velocity.

The oriented planar patch boundaries are invariant under reflection
across the X and Y midplanes. Those reflections preserve the gas state
and hit order. The exact expectation of each transverse component is
zero for both the total and later-hit force. The reference JSON also
retains the unsymmetrized numerical estimates.

## Reproduction

Run from the AMPS root with Python, NumPy, SciPy and a C++17 compiler.
Use freshly named output directories. Both resolutions process the same
fixture geometry with disjoint independent Sobol scrambles.

```bash
fixtures=test_output/srcOrbiter/goce-v7-round3-fixtures-ready-20261222
/usr/bin/python3 -B srcOrbiter/test/goce_v7_ray_oracle.py \
  test_output/srcOrbiter/goce-v7-reference-replay \
  "$fixtures/groove-60.json" "$fixtures/groove-90.json" \
  --power 18 --scrambles 8
/usr/bin/python3 -B srcOrbiter/test/goce_v7_ray_oracle.py \
  test_output/srcOrbiter/goce-v7-reference-refined-replay \
  "$fixtures/groove-60.json" "$fixtures/groove-90.json" \
  --power 19 --scrambles 8 --seed 1733800000
```

The refined drag standard errors are 0.0070–0.0143% of the reference
values. Independent doubling changes each drag by less than 0.0192%
and less than one combined quadrature standard error. The later-hit
drag estimates agree within 1.36 combined standard errors. Neither
resolution produced a path censored at the 32-hit limit. The force
comparison includes numerical quadrature uncertainty separately from
the variability of the native AMPS realizations.
[Refined references](../test_output/srcOrbiter/goce-v7-round3-oracle-symmetric-refined-20261222/oracle.json)
· [Resolution comparison](../test_output/srcOrbiter/goce-v7-round3-oracle-symmetric-refined-20261222/quadrature-refinement.json).
