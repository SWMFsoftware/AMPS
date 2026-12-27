# AMPS half-step spacecraft control at S=10

The qualified [Round 3 S=10 benchmark](GOCE_COMMON_FORCE_SPEED.md)
uses the closed 300-triangle spacecraft with a collisionless
single-species oxygen reservoir and CLL reflection. Round 4 keeps the
original geometry, metre axes, mesh, gas state, wall law and physical
exposure. Eight fresh one-rank AMPS trajectories run at half the
coarse time step. A companion SPARTA campaign uses the same refined
step, physical weight and exposure.

## Matching the particle weight and exposure

AMPS's archived normal-flux path sets its one-species global step
from the minimum of the cell-based values
\(0.3\,l_\mathrm{cell}/v_\mathrm{characteristic}\).
Changing the runtime characteristic speed from 8,000 to 16,000 m/s
therefore halves the step on the existing mesh. These are numerical
speeds. The imposed bulk gas velocity and temperature are fixed.

The archived weight initializer sums each boundary block's physical
injection rate times the step and divides by a reference injection
target. With fixed density, velocity, temperature and mesh, changing
that target from 500 to 250 keeps the statistical weight at the
coarse value of approximately \(1.529965734694746\times 10^{11}\)
oxygen molecules per model particle. The two runs can have different
injection counts per move while retaining the same expected count
over the same physical exposure. Time-step effects on the numerical
injection and mover both enter this comparison.

AMPS samples before moving, so the first output slot records the
empty box. For the first window, 25 coarse slots and 49 half-step
slots correspond to 24 and 48 completed moves. For later windows,
double the coarse slot count. Below are the exact force sampling
boundaries. An unrecorded mover update inside the terminal time-step
call has no contribution to the force history.

| Quantity | Coarse | Half step |
| --- | ---: | ---: |
| Step (s) | 4.8097610472606235 × 10⁻⁶ | 2.4048805236303117 × 10⁻⁶ |
| Output slot lengths | 25, 50, 100, 200, 400, 800, 1,000, 1,000, 1,000, 1,000 | 49, 100, 200, 400, 800, 1,600, 2,000, 2,000, 2,000, 2,000 |
| Recorded burn moves | 2,574 | 5,148 |
| Recorded moves per scored window | 1,000 | 2,000 |
| Final recorded move | 5,574 | 11,148 |
| Runtime iterations threshold | 5,573 | 11,147 |

The burn lasts 12.38032493565 ms and each of the three scored
windows lasts 4.80976104726 ms at either resolution.

## Private executable and audit

The [launcher](test/goce_half_step_amps.py) reads the exact archived
compiler and link flags, and first requires the no-op relink of the
coarse executable to have its original executable hash. It then
compiles a copy of the archived generated Orbiter main translation
unit with the explicit output schedule, reference injection target,
and full-precision step and weight readback. It links that object
against the same archived AMPS static physics library and SHARE
library. Neither the original build nor any production file is
modified.

Use AMPS seeds \(2016230100+100i\) for \(i=0,\ldots,7\), one
rank and one OpenMP thread on cores 0–7. The launcher checks seed
identifiers against earlier archives before freezing the initial
inputs. For each completed run, audit the exact native volume mesh,
initialized normals, physical inflow, wall echoes, elapsed step and
particle weight, sample lengths and force ledger. The result contains
one mean per independent trajectory across three equal-exposure
windows. Component and drag use positive force on the body projected
in the signed body axes and along the prescribed gas velocity.
Dimensionless coefficients use the same 1 m² reference as Round 3.

## Reproduction

From the AMPS root, use the archived coarse build and Round 3 result.
Use a fresh output directory and free cores 0–7. Native MPI requires
local socket access.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
out=test_output/srcOrbiter/goce-publication-r4c-amps-half-20261224
driver=srcOrbiter/test/goce_half_step_amps.py
/usr/bin/python3 -B "$driver" prepare "$out"
/usr/bin/python3 -B -u "$driver" run "$out"
/usr/bin/python3 -B "$driver" report "$out" --destination "$out/readback"
```

The report contains `windows.csv` and `summary.json`. These provide
the native AMPS half-step results for the matched solver comparison.

## Execution record

The eight AMPS jobs launched at 21:36:46 CST on December 24, 2026.
The plan SHA-256 is
`9131d0855bee71292b631e4b51b2839bfaa69028ab1e141af94051a7748120db`.
The no-op link reproduced the original executable byte for byte.
The private executable SHA-256 is
`71adf4cd640b2c1d70c84075459669de532c93d2d9e850791ac5ef600cf06770`.
The first line of the version query in the sealed build receipt
captures a sandbox Open MPI socket warning. The complete version
queries separately identify GCC and GNU Fortran 9.4.0 and Open MPI
4.0.3. The detached native service has local MPI socket access.
All 58 checked archive plans had disjoint seed identifiers from the
eight new runs.
[Plan](../test_output/srcOrbiter/goce-publication-r4c-amps-half-20261224/plan.json) ·
[Launch](../test_output/srcOrbiter/goce-publication-r4c-amps-half-20261224/launch.txt) ·
[Build receipt](../test_output/srcOrbiter/goce-publication-r4c-amps-half-20261224/build/receipt.json) ·
[Compiler versions](../test_output/srcOrbiter/goce-publication-r4c-amps-half-20261224/build/toolchain.txt).

The initial native audit read all eight realized steps and weights
and verified the native outward normals, the coarse volume mesh
hash and the first schedule entries. Each run realized the same
`2.4048805236303105e-06` s step and `152996573469.4745` molecules
per model particle. Both values agree with their predictions within
`6e-16` in relative terms. A separate readback of the first four
windows in all eight jobs matched the corresponding coarse gas and
wall metadata exactly and checked the seed, rank and hit records.
Both focused setup tests passed.
[Startup checks](../test_output/srcOrbiter/goce-publication-r4c-amps-half-20261224/startup-audit.json) ·
[Initial physical-input and force-history checks](../test_output/srcOrbiter/goce-publication-r4c-amps-half-20261224/startup-physics-audit.json) ·
[Setup test log](../test_output/srcOrbiter/goce-publication-r4c-amps-half-20261224/focused-tests.log).
