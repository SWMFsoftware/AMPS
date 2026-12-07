# Periodic correction exposure pilot

Launch `--fo-gauss-pilot electron|ion on|off phase0|phase1` in a new directory
per run, with the NORM laboratory-current periodic full-orbit build and
4³ cells per block. Run 128 physical PIC steps on an 8³ mesh, h=1, dt=1/8,
theta=1/2, Bz=1/8 and E=0 at launch. The two signed species occupy the same
three-quarter-cell offsets with represented weight 1/16 each, giving exact
initial neutrality. The electron velocity is cos(2 pi (x/8+phase))/128 in
the x direction. The ion is initially stationary. The prescribed phases are
0 and 1/16 cycle. Compare paired ON/OFF cases at identical phase, rank
layout, initial particles and time levels. Using this deterministic launch
allows signed particle, velocity and field differences to be distinguished
from changed random numbers. No external dataset is used.

Every ON step executes the real correction hook after the physical push and
exchange. Use the strict 1e-10 fractional compatibility and the existing
A/B defaults, with the correction scheduled once per physical step. Record
the volume norm of the pre-event full density request and its error bound.
A real request exceeds that bound. An accepted move must also have a
positive lower bound on the actual objective decrease. Count every event
including refusals or no-ops. The development exposure criterion is exactly
128 scheduled, at least 32 genuine requests, and at least half of those
requests committed. Insufficient activity gives SKIPPED for an efficacy
claim. Missing events, nonfinite inputs and corrupted callbacks are ERROR.

The OFF arm advances the same physical time levels and maintains its charge
history for measurement. The reports contain both Gauss norms and represented
species moments each step. These measurements are development diagnostics.
Application qualification requires independently budgeted transport errors,
disjoint OFF calibration and held-out particles, spatial strata and grid and
timestep comparisons. No physical unsupported-charge ceiling is inferred from
this cold periodic fixture.

For independent spatial and temporal comparisons append two arguments,
`uniform|taper base|half-dt|half-h`. The physical box has side 8 and all
arms end at time 16. The base mesh has 8³ cells, h=1, and dt=1/8. Half-dt
uses 256 steps and schedules correction every two steps. Half-h uses 16³
cells at the base timestep. Compile the fine deck with 8³ cells per block and the coarse deck with 4³, so both keep two physical blocks per axis plus the periodic images. The driver checks the physical widths and cell count before loading. Use marker weight proportional to cell volume.
For the taper multiply the initial density by
`clamp(abs(x−4)−0.5,0,1)` for both species. It produces an empty region
and two partially populated flanks. Run the same deterministic loading with
correction off and on. Score the 128-event exposure card separately on
each trajectory. Record the signed ON/OFF change in the final residual and
species moments for each independent refinement. Unbudgeted changes remain
development measurements.

## Calibrated exposure on the 16³ taper

The strict pilot above uses its original arguments and compatibility limit.
The refined periodic taper also admits the following development-only
options with the 8³-block build. Launch each command in a fresh directory.

```sh
mpiexec -n 4 /path/to/amps --fo-gauss-pilot electron off phase0 taper half-h --write-requests
mpiexec -n 4 /path/to/amps --fo-gauss-pilot electron off phase0 taper half-h --write-requests --double-axial-quadrature
mpiexec -n 4 /path/to/amps --fo-gauss-pilot electron off phase2 taper half-h --write-requests
mpiexec -n 4 /path/to/amps --fo-gauss-pilot electron on phase2 taper half-h --calibrated "$B_domain" "$B_left" "$B_left_flank" "$B_gap" "$B_right_flank" "$B_right"
```

Repeat the two OFF calibration commands with `phase1` before setting the
budgets. Both calibration phases are disjoint from the development pair at
`phase2` (1/8 cycle). The same particle-state launch is used for both
`phase2` arms. The optional auxiliary quadrature replaces each marker by
two half-weight markers at the same velocity and transverse position and
at axial offsets ±h/8. Linear centre-CIC and corner-CIC weights preserve
the initial charge and current moments because both points are in the
original shape segments.

The OFF file `gauss-density-request.f64` contains 129 frames including launch.
Each frame contains native `double` values in x-fastest order over unique
periodic centres. The saved value is the density request
`b = eta R_gamma/(4 pi gamma)` with the advanced charge history and
`R_gamma = div(E) - 4 pi ((1-gamma) rho_old + gamma rho_new)`.
The concrete development calibration takes one tenth of the largest
volume-weighted L2 difference between the two OFF quadratures after launch,
over both phases and 128 steps. Compute one budget over the domain and one
for each half-open range of x centre indices in argument order
`[0,5), [5,7), [7,9), [9,11), [11,16)`. These arguments are absolute
density norms. The production check applies each together with the
approved 5% relative ceiling and uses the stricter bound on active rows.

Validate the budget receipt and all 128 event records. The
`FO_GAUSS_PILOT_REQUEST` norm and error distinguish real requests from
unresolved ones. A commit counts toward exposure only if the actual
objective decrease exceeds its arithmetic enclosure. Group the
`FO_GAUSS_BUDGET` linear and endpoint results by region and review the
excluded request. This deterministic calibration measures sensitivity to
particle quadrature. Physical accuracy and any statistical interpretation
require independent application-specific budgets and additional tests.

### Read-only audit of the refused tangent requests

Append `--audit-linear` to the calibrated phase2 ON command. Keep the
same six budgets. The observer records events 1, 16, 32, 48, 64, 80, 96, 112
and 128 before linear admission, geometrical clipping or relocation. The
offending request is therefore paired with the particle state that produced
it, including on a refused step.

`gauss-linear-centres.bin` uses native-endian unsigned 64-bit event numbers,
then full-request and projected-density arrays of `double` in physical
x-fastest centre order, followed by one active byte per centre. Each
`gauss-linear-markers-rN.bin` uses native-endian unsigned 64-bit event and
marker count, followed by seven `double` values per locally owned movable
marker. The values are its three positions, signed represented charge and
three unconstrained displacement components. The ownership files are
disjoint. The nonlinear check independently deposits a hypothetical capped
move at fixed fields and never makes that move in AMPS.

```sh
/usr/bin/python3 -B test/srcGCUniformOscillation/oracle/fo_gauss_linear_audit.py \
  /path/to/new/audited-on /path/to/archived/pilot-on/run.log /path/to/new/audit.json
```

The replay independently differentiates the periodic centre-CIC hats,
tests the recorded displacement image, and computes a second range projection
with LSMR. It reports the active/excluded signed requests, the component
mean, and the difference between the linear prediction and the endpoint
deposit. A centre with no selected-particle derivative cannot be supplied by
relocation. Even when every active row has support, displacement preserves
total represented charge, so a nonzero mean over a connected active support
component is outside the Jacobian range. Preserve both diagnostics rather
than interpreting a small normal residual as an attainable charge request.

### Matched charge-compatibility control

The offline control keeps the particle coordinates, charges, active mask,
and volume norm from each recorded snapshot. It first verifies that the
Jacobian columns sum to zero on each connected active component. It then
subtracts that component's mean from a **copy** of the active request to
make a manufactured zero-net-charge request on the same support. The
original request and a control with the removed mean added back retain the
archived imbalance. This procedure tests the cause of the refusals without
changing the request that AMPS used in the exposure pilot.

For every branch, an LSMR solve computes the tangent displacement in the
charge-weighted metric. A distinct centre-CIC re-deposit measures the
hypothetical endpoint response at the same 1/64-cell cap. The small C++
adapter calls the actual `GaussAdmission::Review` routine for the linear
and endpoint regional norms, with the previously frozen absolute budgets
and 5% relative limit.

```sh
c++ -std=c++17 -O2 -Isrc/pic/ecsim \
  test/srcGCUniformOscillation/oracle/fo_gauss_compatibility_gate.cpp -o /tmp/amps-gauss-policy
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B \
  test/srcGCUniformOscillation/oracle/fo_gauss_compatibility.py \
  /path/to/audited-on /path/to/frozen-budgets.json /tmp/amps-gauss-policy \
  /path/to/new/compatibility.json
```

The nine manufactured requests passed all 54 linear and 54 endpoint
regional checks. Their largest relative unresolved norm was $1.34\times10^{-13}$
and the largest signed re-deposit change was $6.89\times10^{-16}$ in
normalized charge. Adding back the removed conservation mode reproduced
all 54 original regional linear decisions. The original physical pilot
still has 15 accepted corrections in 128 requests and remains SKIPPED for
efficacy. [Compatibility control results](../../test_output/gc_pic/fo-compatibility-followup.tgIsHrun/p3/result.json)
