# AMPS inlet sampler at the GOCE slab speed ratio of ten

The [SPARTA S=10 study](GOCE_COMMON_FORCE_SPEED.md) found a residual
incoming-velocity contribution of +0.01298 µN after accounting for its
sampled hit counts. This diagnostic checks whether the AMPS velocity
sampler has a departure of that scale at the same isolated oxygen
slab condition. It uses the +X reservoir face, inward drift
(−5462.950868841233, 624.337242153284, 468.252931614963) m/s,
gas at 293 K, a wall at 300 K and density 10¹⁴ m⁻³. Mass, Boltzmann
constant, CLL coefficients, flow direction and six panel normals
come from the original S=10 AMPS inputs and slab oracle.

## Native sampler and stream

For a seeded MPI run, the frozen Orbiter main calls
`rnd_seed(RankSeed(rank))` before surface and mesh setup. The rank seed
formula is `1 + ((base − 1 + rank) mod INT_MAX)`. A rank-zero run uses
the base seed directly. The archived `rnd.o` initializes a
`std::mt19937` engine and its `std::uniform_real_distribution<double>`
supplies the values from `rnd()`. The same production stream drives
the exponential waiting times, positions, inlet rejection trials and
wall draws. Two tangential components of each emitted velocity use a
Gaussian pair with the declared tangential drift. The inward normal is
flux weighted and has the native support of ten thermal units about
the drifting Maxwellian.

The [observer](test/goce_s10_amps_inlet.cpp) links the original
`pic_vel_distribution.o` and `rnd.o`, which are byte-identical to the
members of the static library linked into the archived pure-oxygen
solver. The only environment supplied by the observer is the audited
oxygen mass and a rank-zero answer to the MPI rank query in the
reseeder. The fatal-error handler aborts. A check of the first 16
uniforms against the corresponding C++ standard-library objects on
every seed verifies the initialization before reseeding for sampling.
The observer calls the native `InjectMaxwellianDistribution` with
unit statistical weight and the declared face normal. It also
evaluates the generated production `NormalFlux.h` face rate.

Both arms use 64 separate seeds, with 2,097,152 inlet velocities per
seed. One arm calls the inlet sampler consecutively. The companion
arm consumes three additional uniforms per velocity call to exercise
another schedule corresponding to one waiting-time draw and two
position draws before emission. The fixed schedule is a diagnostic.
It omits production interleaving across cells, variable emission
counts, wall interactions and simulation setup draws. The two arms
use disjoint seeds, all outside the interval used in the full native
AMPS slab campaign. All observations of the isolated sampler are
diagnostic measurements of a numerical routine.

## Estimation

The reference velocity means, second moments about the declared
bulk velocity and face rate are integrated by independent 64- and
96-point quadrature of the native truncated inlet distribution.
Each inward sampled velocity contributes its projected slab area
divided by its inward X speed to an impact-rate estimate. This ratio
converts the +X flux distribution into the panel impact flux for
that velocity. Multiplying by the production face rate gives the
panel physical hit rate. Weighting the same contribution by the
momentum delivered to the panel, using the conditional CLL
mean, gives a drag estimate. A cutoff excludes draws for which
the backward ray from any slab point could first hit another
boundary. The analytic upper bound on the resulting omitted drag is
3.82 × 10⁻⁷ µN. Linear interpolation of the conditional normal recoil
mean contributes at most 1.20 × 10⁻⁸ µN by the Gaussian-average
curvature bound. Both bounds are small relative to the shift of
interest. The count contribution is the residual impact rate
times the reference mean impulse. The remaining drag difference
is the incoming-velocity contribution at fixed counts. The recoil
input to these estimates is analytical.

Report pointwise two-sided 95% Student intervals over the independent
seed means, without pooling the arms. Emission counts and the impact
and wall contributions in the full solver require the separate native
campaign.

## Results

The runs on 24 December 2026 completed all 128 streams and
268,435,456 velocity draws. Every sample had inward normal velocity
and unit statistical weight. No sample met the observer's other-face
exclusion condition. The native +X number flux was
5.462950868841233 × 10¹⁷ m⁻² s⁻¹ and agreed with quadrature to
1.78 × 10⁻¹⁵ relative. For each draw schedule, the mean residuals
and the second moments about the bulk velocity in all three axes
had pointwise intervals spanning zero. The largest mean component
residual in magnitude was −0.049 m/s along X with consecutive draws
(95% interval −0.128 to +0.030 m/s).

| Conditional drag contribution | Consecutive calls (µN) | Three prefix uniforms (µN) |
| --- | ---: | ---: |
| Impact rate | +0.000402 [−0.001775, +0.002580] | −0.000528 [−0.002839, +0.001784] |
| Incoming velocity at fixed impact rate | +0.002327 [−0.001373, +0.006027] | +0.001138 [−0.002547, +0.004823] |
| Sum | +0.002729 [−0.002266, +0.007725] | +0.000611 [−0.004611, +0.005832] |

Both isolated estimates of the incoming contribution are compatible
with zero. Their pointwise upper limits fall below the +0.01298 µN
SPARTA incoming contribution point estimate. This checks the AMPS
velocity kernel under the two isolated schedules. A full-solver
comparison needs the actual emission event sequence, particle
transport and wall response.

[Detailed report](../test_output/srcOrbiter/goce-s10-amps-inlet-20261224/report.json)
· [Stream estimates](../test_output/srcOrbiter/goce-s10-amps-inlet-20261224/streams.csv)
· [Plan and original object hashes](../test_output/srcOrbiter/goce-s10-amps-inlet-20261224/plan.json)
· [Seed audit](../test_output/srcOrbiter/goce-s10-amps-inlet-20261224/seed-audit.json)

## Reproduction

The [driver](test/goce_s10_amps_inlet.py) uses the pinned Round 3
plan, the archived pure-oxygen AMPS compiler settings and both
unmodified native object files. Use a new output directory from the
AMPS root. The diagnostic pins five workers to logical CPUs 18–22.
Each stream writes an individual receipt. The analysis checks that
every planned stream finished before estimating uncertainties.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
out=test_output/srcOrbiter/goce-s10-amps-inlet-recheck
driver=srcOrbiter/test/goce_s10_amps_inlet.py
/usr/bin/python3 -B "$driver" prepare "$out"
/usr/bin/python3 -B "$driver" run "$out"
/usr/bin/python3 -B "$driver" analyze "$out"
/usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p 'test_goce_s10_amps_inlet.py' -v
```

The [three focused tests](../test_output/srcOrbiter/goce-s10-amps-inlet-20261224/tests.log)
passed. They check zero and large inward drift moment identities and
confirm that the interval uses the scatter of independent seeds.
