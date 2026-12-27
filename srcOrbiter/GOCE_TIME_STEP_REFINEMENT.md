# Matched time-step refinement of the S=10 GOCE benchmark

This Round 4 control uses the verified 300-facet GOCE shape, pure
atomic oxygen, 293 K inflow and 300 K CLL wall from the completed
[coarse benchmark](GOCE_COMMON_FORCE_SPEED.md#spacecraft-comparison-result).
The signed inflow and gas–surface parameters, box, realized mesh,
particle weight and physical sampling times are fixed. Both
solvers repeat the case at half the original time step with eight
fresh seeds per solver. The archived coarse cases are independent
of the fine runs.

| Control | Coarse | Fine |
| --- | ---: | ---: |
| Global time step (µs) | 4.8097610472606235 | 2.4048805236303117 |
| Statistical weight (oxygen molecules per model particle) | 152996573469.47458 | 152996573469.47458 |
| Burn moves | 2,574 | 5,148 |
| Moves per scored window | 1,000 | 2,000 |
| Scored windows per trajectory | 3 | 3 |

The physical burn is 12.380324935648845 ms and each scored window
is 4.8097610472606235 ms. The SPARTA deck uses the same private
qualified MT inlet executable and keeps `global fnum` identical.
The [AMPS fine build](GOCE_HALF_STEP_AMPS.md) uses a private relink
with the verified coarse object library. It doubles the time-step
characteristic speed and halves the reference number of injected
particles to preserve the weight. It schedules the first window
with 49 sample slots because the first slot precedes the first mover
advance. Each subsequent fine sample has twice as many slots as
its coarse counterpart.

Before launch, the [SPARTA plan](../test_output/srcOrbiter/goce-publication-r4c-sparta-half-20261224/plan.json)
registered eight new seeds and fixed the case setup and force
contrasts. The [AMPS plan](../test_output/srcOrbiter/goce-publication-r4c-amps-half-20261224/plan.json)
also fixes eight fresh seeds and retains the private build provenance.
Native readback checks realized time step, particle weight, mesh,
wall and inflow, exposure and momentum ledgers. SPARTA readback
also verifies its higher-precision force table against the recorded
block means, wall-hit totals and intact burn-to-score particle count.

Pool the three windows within each trajectory before estimating
the means and standard errors. Compare fine minus coarse in each
solver, and AMPS minus SPARTA at the fine step, with the existing
four combined-SE Cartesian and 1.96 drag screens. Report signed
pointwise 95% Welch intervals. Also give the difference between
the two refinements as a descriptive four-cohort Welch–Satterthwaite
contrast. All intervals reflect variability of seed means. This
experiment measures the effect of one time-step refinement at this
physical state.

## Reproduction

Use the archived coarse and fine native runs and a fresh destination.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
a=test_output/srcOrbiter/goce-publication-r4c-amps-half-20261224
s=test_output/srcOrbiter/goce-publication-r4c-sparta-half-20261224
/usr/bin/python3 -B srcOrbiter/test/goce_time_step_report.py "$a" "$s" \
  test_output/srcOrbiter/goce-time-step-recheck \
  --amps-sha256 9131d0855bee71292b631e4b51b2839bfaa69028ab1e141af94051a7748120db \
  --sparta-sha256 35df9a3c612789ede0f745edf56ed2a76123dd8e3584f73d9aa87ee0bf239d7a
```

## Results

All 16 fine-step trajectories completed on 24 December 2026.
The fine runs recorded 976,657 AMPS and 976,229 SPARTA scored
impacts. Coarse means below come from the qualified eight-seed
campaign. Positive drag follows the signed gas velocity.

| Solver | Coarse mean drag (µN) | Fine mean drag (µN) | Fine − coarse (µN) | Pointwise 95% interval (µN) |
| --- | ---: | ---: | ---: | ---: |
| AMPS | 155.02266 | 155.00747 | −0.01518 | [−0.60134, +0.57097] |
| SPARTA | 155.19384 | 154.95425 | −0.23959 | [−0.61172, +0.13254] |

AMPS minus SPARTA drag at the fine step is **+0.05322 µN**
(+0.0343% relative to fine SPARTA), with interval
**[−0.38670, +0.49315] µN**. The difference of the two
refinement effects is +0.22441 µN with interval
[−0.44262, +0.89143] µN. The Cartesian refinement and fine
cross-code checks all pass. At this exposure the pointwise
intervals include zero for all four force quantities in every
contrast. These intervals give the resolution of the numerical
test at the single controlled state.

The independent readback reproduced all 96 scored force windows'
contributions to 32 trajectory means, the four cohort hit totals
and all 16 signed contrasts. The full Orbiter Python suite passed
201 tests. The numerical tables reproduced byte for byte when
the comparison figure layout was regenerated.

[Full numerical results](../test_output/srcOrbiter/goce-publication-r4c-time-step-20261224/report.json)
· [Signed contrasts](../test_output/srcOrbiter/goce-publication-r4c-time-step-20261224/contrasts.csv)
· [Comparison plot](../test_output/srcOrbiter/goce-publication-r4c-time-step-20261224/time-step-contrasts.pdf)
· [Independent verification](../test_output/srcOrbiter/goce-round4-integration-20261224/time-step-independent.log).
