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

### Independent grid and particle-quadrature comparisons

The fixed-budget comparison adds $h=1/4$ to the $h=1/2$ taper and
runs Q1 and Q2 correction-off/on pairs at each spacing. The NORM box is
$[0,8)^3$, the taper and perturbation have the same physical profiles,
and the field timestep remains $1/8$ through $t=16$. Only electrons
are eligible for relocation. The displacement cap remains $h/64$ on
both meshes. Linear admission precedes that cap and can therefore expose
support limitations separately from the size of an accepted relocation.

Use the original six absolute allowances as the fixed numerical
comparison thresholds on both meshes. They were set from OFF-only Q1/Q2
differences at phases 0 and $1/16$, before those ON data were available.
The new pairs replay the development phase $1/8$ for comparability.
They do not establish a fresh held-out application result. Report the
new OFF sensitivity at each spacing separately. Do not refit the
allowances to those comparison runs. The cut coordinates are
$x=0, 2.5, 3.5, 4.5, 5.5, 8$ at both spacings. They correspond
to index cuts `[0,5,7,9,11,16]` and `[0,10,14,18,22,32]`.
This holds the physical stratification fixed. The 5% relative ceiling,
whole-event refusal and 128-event exposure criteria still apply.

Compile two copies of the normal `test/fo-application-screen-norm`
fixture with `BlockCells=8,8,8` and `BlockCells=16,16,16`,
respectively. This keeps the same two physical blocks per axis while
refining the cell spacing. Using the script for each copy preserves
the ON/OFF load, true solver receipt, logs and replay arrays.

```sh
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B \
  test/srcGCUniformOscillation/oracle/fo_gauss_support.py \
  16 /path/to/build8/amps /path/to/build8/input/test/fo-application-screen-norm.input \
  /path/to/frozen-budgets.json /path/to/new/run16
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B \
  test/srcGCUniformOscillation/oracle/fo_gauss_support.py \
  32 /path/to/build16/amps /path/to/build16/input/test/fo-application-screen-norm.input \
  /path/to/frozen-budgets.json /path/to/new/run32
```

To parallelize independent arms on one mesh, make the output directory
once and copy the frozen allowance file there as `frozen-budget.json`.
Append one of `--case off-q1`, `--case on-q1`, `--case off-q2` or
`--case on-q2` to each launch, with disjoint rank resources. Each case
claims its own subdirectory before MPI starts. After all four exit, use
`--summarize` instead of `--case` to check the build, deck and budget
hashes and match the four receipts.

The script also verifies the signed charge in each of the six recorded
regions at nine pre-admission snapshots. It differentiates the CIC
shape independently using the recorded positions and represented charges,
confirms that each active derivative column sums to zero, and computes
the mean request on each connected support component. Such a component's
mean cannot be removed by relocating markers. The spatial support of
that mode, the excluded rows and the actual linear refusal are retained
separately. All of these are deterministic development measurements.

All eight local cases on the `2102cd7` production solver completed 128
steps each. Every field solve met the inherited $10^{-6}$ tolerance.

| Mesh | Axial quadrature | Committed / resolved | Final $\lVert R_\gamma\rVert_V$, OFF → ON |
|---|---|---:|---:|
| 16³ | Q1 | 15 / 128 | 0.055328 → 0.0063304 |
| 16³ | Q2 | 20 / 128 | 0.047093 → 0.020541 |
| 32³ | Q1 | 2 / 128 | 0.092457 → 0.13037 |
| 32³ | Q2 | 10 / 128 | 0.082385 → 0.044439 |

All four efficacy results are SKIPPED because exposure required 64
resolvable commits. Changing axial quadrature left the active fraction
of the gap unchanged at each spacing. Refining the mesh reduced that
fraction from one half to one quarter. The complete-box signed request
was below $4\times10^{-16}$ in NORM charge at the captured steps, but
the signed request on the active rows reached $1.09\times10^{-3}$. This
imbalance accounts for the unsupported linear component.

The refined Q1/Q2 arms had 43/10 refusals after linear admission.
Every recorded trial endpoint for those events failed a regional
materiality gate. At step 64 of refined Q1, the cap scaled the requested
displacement to 0.66126 of its original length. The gap remainder rose
from 1.04% of the request for the uncapped tangent to 33.19% for the
first capped trial. An independent re-evaluation of the tangent at that
scale agrees with the production endpoint re-deposit. The admissible
displacement bound and the linear conservation constraint can therefore
limit different events. [Results and reproduction](../../test_output/gc_pic/fo-gauss-support.zIWiLFAo/README.md)

### Offline fit with a componentwise displacement bound

The offline follow-up rebuilt all 36 captured tangent systems against the
original request, cap and row masks. It fitted the displacement directly
inside the componentwise $h/64$ box while minimizing the excess over the
six volume-weighted regional allowances. Each candidate was scored with
the original linear and nonlinear material tests, independent centre-CIC
re-deposition and the production seven-length trial policy. The legacy
global-scaling replay reproduced all 36 archived decisions.

The box fit produced admissible directions in 25 frozen states, including
all eight archived applied events and 17 archived linear refusals. It found
none for the four archived fine-Q1 line-search refusals. Every one of the
11 states with no admissible direction had a positive support-function
separation for both the linear model and the true endpoint density. The
uncapped charge invariant independently proves impossibility in both
16³ step-16 states. For the fine-Q1 step-64 witness, the eligible gap
centres form one transverse plane. The projected response permitted by
the displacement cap is at most $2.44141\times10^{-4}$, while the minimum
response allowed by the request and its budget is $3.47140\times10^{-4}$.
The bound uses the periodic one-dimensional CIC hat along the plane normal
and retains the actual archived charge and positions of every eligible
marker. It requires no symmetry of the particle state.

These counts characterize the archived states. The linked exposure test below
advances each field/particle trajectory after every accepted displacement.
[Offline method, controls and results](../../test_output/gc_pic/fo-gauss-bounded.iYYgKhl3/README.md)

### Linked regional displacement pilot on the 16³ Q1 taper

The optional test-driver flag `--box-direction` selects the fit for each new
physical request after the production push and owner exchange. Use the
periodic `fo-application-screen-norm` deck with eight cells per block per
axis, electron relocation, the Q1 taper and phase2. Start each arm in its
own empty directory with the same executable. The budget arguments below
are the six frozen OFF-calibration values in domain and layer order.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 AMPS_SCREEN_CURRENT_ESTIMATOR=laboratory
pilot=(--fo-gauss-pilot electron)
case_args=(phase2 taper half-h)
allow=(--calibrated 0.00023626671164484467 0.00010087400063393152 6.230632921575977e-05 3.9699264400072414e-05 0.00020343314177544776 9.490537512473233e-05)
(cd off && mpiexec -n 4 --bind-to none "$exe" "${pilot[@]}" off "${case_args[@]}" --write-requests)
(cd legacy && mpiexec -n 4 --bind-to none "$exe" "${pilot[@]}" on "${case_args[@]}" "${allow[@]}" --audit-linear)
(cd box && mpiexec -n 4 --bind-to none "$exe" "${pilot[@]}" on "${case_args[@]}" "${allow[@]}" --audit-linear --box-direction)
```

Set `exe` to the absolute path to the linked binary. The mathematical
unknown is $z_{pd}=\delta x_{pd}/(h_d/64)$ for each movable electron and
coordinate. For each region $r$, the physical density norm has allowance
$T_r=\min(T_{r,\mathrm{abs}},0.05\|\sqrt V b_r\|_2)$. The accelerated
projected-gradient iteration minimizes
$\frac12\sum_r[\max(0,\|(\sqrt V b-Az)_r\|_2/(0.98T_r)-1)]^2$
with $A_{i,pd}=Q_p(\partial_d S_i)(h_d/64)/\sqrt V$ and $|z_{pd}|\le1$.
The starting point is the componentwise clipped legacy least-squares
direction. A region with zero radius produces a typed refusal. The driver
retains the best in-box iterate over at most 600 iterations. Reaching the
iteration cap does not certify that the request is unreachable.

On return, AMPS checks the displacement count, bounds and finite values,
forms the signed tangent density change from its own centre hats, then
applies the ordinary linear and true endpoint allowance tests, geometric
preflight, descent and post-commit re-deposition. Each field in
`FO_GAUSS_BOX` describes the proposal before a line-search multiplier.
`peak_fraction` is the largest $|\delta x_d|/h_d$ over unique owners,
and `peak_budget_ratio` uses the original $T_r$. The force law, field
solve, particle velocity and accepted momentum update follow the ordinary
full-orbit timestep. Relocation can still change future dynamics by changing
the next charge deposition, field and subsequent push.

| 16³ Q1 arm | Resolved requests | Committed | Final $\|R_{1/2}\|_V$ | Final $\|R_\gamma\|_V$ |
|---|---:|---:|---:|---:|
| Correction off | — | 0 | 0.0553002 | 0.0553279 |
| Legacy direction with global cap | 128 | 15 | 0.00626789 | 0.00633044 |
| Regional fit inside componentwise box | 128 | 47 | 0.00157853 | 0.00160702 |

The regional arm admitted 47 events (36.72%), 32 more than the legacy
trajectory. It missed the original 64-commit exposure requirement by 17,
so **efficacy remains SKIPPED**. All 81 refusals occurred at linear
admission after 600 optimizer iterations. Six accepted candidates also
used all 600 iterations. Across the 128 returned directions the maximum
component magnitude was $0.005285h$, below the allowed $0.015625h$.
These measurements associate the gain with the regional proposal; attributing
it specifically to the component bound would require an independent control.

An independent post-run test bounds the signed integral that can remain
under the frozen regional allowances. Relocating an electron preserves its
represented charge. When the active-row Jacobian columns sum to zero, a
nonzero integral of the requested active charge must remain in the
unresolved density. Cauchy–Schwarz bounds that integral for the domain and
each nonoverlapping layer under its respective norm budget. The signed
request exceeded the necessary bound for 80 of the 81 refused states on
this trajectory. Increasing the number of tangent iterations cannot recover
those 80 on their recorded states. The integral bound left step 99 open;
the independent endpoint replay below resolved it. The reachable exposure on a
different time evolution or a different physical loading is a separate
question. [Signed-charge check](../../test_output/gc_pic/fo-gauss-linked-box.SpDSxuvt/INDEPENDENT_DIRECTION.md)

The final regional Gauss norm was 25.39% of the legacy norm and 2.90% of
the correction-off norm. All 384 field solves met the frozen $10^{-6}$
relative tolerance. The three trajectories retain represented weight 24 per
species. The pulse is periodic and has no physical surface; these results
measure numerical exposure and Gauss residuals on this fixture. Application
transport and collection claims still require separate error budgets and
paired bounded runs. [Test contract](../../test_output/gc_pic/fo-gauss-linked-box.SpDSxuvt/TEST_CARD.md) · [Build and reproduction](../../test_output/gc_pic/fo-gauss-linked-box.SpDSxuvt/BUILD.md) · [Independent scoring](../../test_output/gc_pic/fo-gauss-linked-box.SpDSxuvt/SCORES.md)

### Separating the physical timestep from the numerical relocation

Add `--source-history` to either calibrated, `--audit-linear` enabled
16³ Q1 electron command above. The driver saves the real centre buffers
for $\nabla_h\cdot E$, $\rho_{\rm old}$ and $\rho_{\rm new}$, the full
signed density request $b$, and the current support of the movable
electrons. It takes the **PRE** frame after the physical push, particle
exchange and charge-history rotation and before testing the correction.
It takes **POST** after the scheduled correction has finished. POST frame
zero stores the initial state. Canonical lower-corner $E_x$ at each POST
time level provides a separate face-flux check across the taper.

Across consecutive steps, compare POST at $n-1$ with PRE at $n$ to
measure the field, physical charge and support changes caused by the
normal timestep. Compare PRE and POST at $n$ to isolate the direct
effect of electron relocation. An accepted correction can change the
new density and derivative support at that step. The electric field and
old charge remain fixed during the relocation. At step 99 additional
per-rank records preserve all owner particles of both species and the
candidate displacements of the eligible electrons. The archived nine-step
audit keeps its original file format.

Each enabled run saved all 128 PRE and 129 POST states. The two enabled
arms reproduced all 256 earlier correction decisions. The step-99
snapshot contained 3,584 electrons and 3,584 ions, with represented weight
24 for each species in both arms. All eligible electron positions and signed
charges matched the independent full-particle inventory on each rank.
[Capture and replay instructions](../../test_output/gc_pic/fo-gauss-attribution.3oxg5UUh/BUILD.md) · [Attribution contract](../../test_output/gc_pic/fo-gauss-attribution.3oxg5UUh/ATTRIBUTION_CARD.md) · [Particle and frame checks](../../test_output/gc_pic/fo-gauss-attribution.3oxg5UUh/check_capture.json)

### Source of the active charge imbalance and the step-99 direction

In both linked replays the eligible electrons had centre-CIC derivative
support on 3,840 of 4,096 centres throughout. The 256 excluded centres form
the single transverse plane at $x=4.25$. Both old and new net charge density
were zero at every excluded centre in every frame. The integrated electric
flux difference between $x=4.5$ and $x=4$ reproduced the entire excluded
request within $2.17\times10^{-19}$ NORM charge on the regional trajectory.
That excluded contribution balanced the active rows. At the 80 regional
refusals with an active-charge certificate, the magnitude of the active
signed request ranged from $1.42\times10^{-4}$ to $1.09\times10^{-3}$.
The sum of the magnitudes of its old- and new-charge contributions stayed
below $5.56\times10^{-16}$. The largest complete-domain signed request was
$5.55\times10^{-16}$.

The electric flux changed during the physical timesteps, while the support
mask stayed fixed through all pushes and relocations. The two enabled arms
and the fresh OFF control already had the same plane request after the
first physical push, before any correction. This identifies the field term
and the geometric origin of the active-subset imbalance on this fixture.
An event can reduce the residual norm by redistributing charge among
supported cells while retaining their signed integral.
[Source history, plot and reproduction](../../test_output/gc_pic/fo-gauss-attribution.3oxg5UUh/ATTRIBUTION_RESULTS.md)

The regional fit's remaining linear refusal occurred at step 99. On the
recorded particle state its returned direction consumed 101.878% of the
left-bulk allowance. The independent fit found a direction whose worst
regional ratio was 88.003% for both the tangent and the actual nonlinear
endpoint. It passed the frozen full-scale trial policy with maximum
component $0.00131817h$, below the $h/64$ cap. Reversing its sign failed
all six regional material checks. Among the 81 linked refusals, 80 are
therefore certified incompatible with the linear material limits and
one has a constructive feasible alternative on the recorded state. The
physical trajectory still committed 47/128, short of the 64 required
for efficacy. [Step-99 direction and controls](../../test_output/gc_pic/fo-gauss-attribution.3oxg5UUh/STEP99_RESULTS.md)

### Trace the Ampère flux across the unsupported plane

For the four-rank 16³ Q1 phase-2 taper set
`AMPS_GAUSS_AMPERE_AUDIT=1`. Use the frozen OFF arm with
`--write-requests` and the same six calibrated allowances for the regional
arm with `--audit-linear --source-history --box-direction`. The observer
records the normal E rows at x=4 and x=4.5 before and after field storage.
It reads the original assembled centre-B coefficients, the explicit
particle current and both parts of the mass response. The signed Krylov
residual uses the returned unpreconditioned increment and the assembled
matrix with its actual remote columns. The field-storage remainder uses
both stored integer-time E buffers and the same returned increment.

The standalone scorer reconstructs the centre-to-corner magnetic curl
from the unique physical B slabs and tests the normal Ampère balance on
each row, each full transverse face and the face difference. Taking the
signed flux difference gives the volume-integrated divergence on the
x=4.25 centre plane. In the regional run both deposited charge histories
there vanish throughout, so this electric flux determines the signed
request that balances the support. Extracting the separate explicit and
implicit currents distinguishes a real current term in the discretized
solve from Krylov error and rounding. [Ampère replay and outputs](../../test_output/gc_pic/fo-gauss-ampere.mAkNSSdd/README.md)

### Compare native current with transport along the actual paths

On the same four-rank correction-off taper set `AMPS_GAUSS_TAPER_PATHS=1`
alongside the Ampère option. The fixture gives its existing markers stable
launch IDs, saves both species' true position and velocity history, and
records the original time-centred current on all canonical corners.
The offline scorer evaluates the integrated direct-centre CIC charge
transfer on every observed path. It checks one-push continuity against
an independent endpoint deposit and compares the real Maxwell current
with the average transport on the two pushes adjoining each solve.
The first solve has no recorded incoming push, so the two-push
comparison uses solves 2 through 128.

The independent trajectory integration returned zero charge transfer
for each species at x=4 and x=4.5. In this realization every path stayed
outside the direct-centre transport support of both faces. The native
current at x=4.5 nevertheless transferred up to $6.87143\times10^{-5}$
Gaussian NORM charge in a solve. Integrating the native corner-CIC
shape on the same paths changed its face transfer by at most
$1.68209\times10^{-9}$, isolating the spatial shape discrepancy from
time sampling. The native continuity defect was almost entirely in
the range of the periodic electric divergence. The linked trajectory
used correction off throughout. Regional correction efficacy remains
SKIPPED at the prior exposure result.
[Numerical checks, full histories and reproduction](../../test_output/gc_pic/fo-gauss-taper-path.X0gqfyAG/README.md)

### Measure the field-only response on the same taper

Use the frozen correction-off taper with the Ampère and particle-path
options above. Select `AMPS_GAUSS_TAPER_FIELD=native` or `projected`.
Each arm starts from the same initial particle states and uses 128 ordinary
ECSIM solves. The projected arm applies a minimum-energy-norm periodic
longitudinal field increment after the completed particle push, exchange
and charge-history advance. The constraint uses
$\mathrm{div}_h E^n-2\pi(\rho_\mathrm{old}+\rho_\mathrm{new})$, the
symmetric charge average at the integer field time. The increment is
published to the owner and replica integer fields, leaving the consumed
midpoint, both B histories, both charge histories and particle state
unchanged at that instant. The test separately records the signed change
of electric energy supplied by the intervention.

The native arm repeated all 129 archived moments exactly. Independent
Fourier projection verified the applied increment to $2.30\times10^{-16}$.
The actual solver read the published old electric field on each audited
face of the unsupported plane. Over the 128-step projected trajectory
the largest post-intervention symmetric Gauss RMS was
$4.39\times10^{-16}$. The pre-intervention residual regenerated at each
step. The signed cumulative work was $+3.41143\times10^{-4}$, and the
terminal electron and ion velocity variances changed measurably relative
to the native taper. These are coherent-wave sensitivity observables.
The particle correction efficacy gate remains SKIPPED.
[Field-only results and reproduction](../../test_output/gc_pic/fo-gauss-field-projection.DUvXy90Y/README.md)

### Refine the timestep and mesh independently

With the same two observers enabled, use `half-h-dt` for 16³ and
$\Delta t=1/16$, or `quarter-h` for 32³ and $\Delta t=1/8$. Keep two
blocks per dimension in the compiled deck, so the latter requires 16
cells per block along each axis. Run `native` and `projected` at each
resolution. Both reach $t=16$ with projection scheduled at integer
multiples of 1/8, after particle exchange and charge-history advance.
The half-step arm applies the intervention every second push, and the
launch is an exact no-op. The existing 16³ `half-h` recipe gives the
comparison at $\Delta t=1/8$.

The observer retains physical Ampère faces $x=4$ and $x=4.5$ at either
resolution. The fine slab includes two layers of centre charge and four
adjacent magnetic-centre layers around its faces. Native face transfer
includes the explicit current, the old-field mass response and the
return-vector mass response. The independent endpoint reference averages
the transfers from the two successive pushes that bracket that solve.
Its first complete common observation window follows the first 1/8.

At fixed spacing the initial loading is bitwise matched to the archive.
At fixed timestep each resolution samples the continuous taper with one
Q1 site per cell and one marker per species at each occupied site. This
changes the population by a factor of eight and retains the equilibrium
species charge totals. Interpret the grid comparison as a comparison of
both the field discretization and the loading quadrature.
[Refinement card, reproduction and results](../../test_output/gc_pic/fo-gauss-refinement.INAVyFlD/README.md)

### Fit a bounded displacement around the absorbing sphere

Use the Gaussian NORM, full-orbit, laboratory-current bounded cloud deck.
The launch uses the same physical marker records for both arms. The body
retains collected charge, and the correction freezes markers whose
centre-charge support touches the protected sphere mask. The physical
mover still resolves the curved surface and actual contact point.
Select the test arm at startup in two separate working directories.

```sh
mpiexec -n 4 "$AMPS" --fo-charge-cloud sphere native "$PACKET" 128 trace
mpiexec -n 4 "$AMPS" --fo-charge-cloud sphere relocate-box "$PACKET" 128 trace "$BUDGET"
```

The reviewed test uses the padded 32³ cloud, $h=1/2$, $\Delta t=1/8$ and
the seed-101 input. The single number in the budget file is the absolute
unreachable-charge allowance from the separate correction-off seeds 203
and 307. Archive each arm under `off-101` or `on-101`, including the
launcher exit status in `exit.status`. The calibration used in this
experiment is $0.0037633234089945178$ in density times square-root volume.
The driver configures `GaussCorrection::Settings::sphereBoxDirection`. Its
default is false. Selecting `relocate` runs the earlier CGLS direction.
The bounded alternative accepts the protected-sphere pilot with its one
calibrated centre domain. Arbitrary AMR spacing and additional regional
budgets need their own implementation and tests.

At the completed physical step the request to the movable species is
$b_i=\eta R_{\gamma,i}/(4\pi\gamma)$. The physical field and both charge
histories enter $R_\gamma$. A marker of signed represented charge $Q_p$
has tangent $J_{ipd}=(Q_p/V)\partial_d S_i(x_p)$ for the production
centre-CIC weight $S_i$ and cell volume $V$. Fit
$\min_{l\leq d\leq u}\|b-Jd\|_2$ with $|d_{pd}|\leq h_d/64$.
Shrink a marker's box to its present CIC interval where moving across
a knot could newly touch an excluded centre. The score includes cells
touched by only one or two movable markers. Report their signed request
and its norm, since dropping these cells would change the fit.

The solver splits the tangent displacement from a feasible copy by
ADMM. With $w=z-u_s$, where $u_s$ is the scaled multiplier, the inner
update is $d=w+J^T(JJ^T+\beta I)^{-1}(b-Jw)$. A banded Cholesky solve
on the active centre rows uses $\beta=0.001\max_i(JJ^T)_{ii}$. The
regularization occurs only inside that update. Overrelax by 1.6 and
project onto the marker boxes. The measured residual of a feasible
iterate supplies an upper bound. A unit vector $v$ also supplies the
lower bound $v^Tb-\max_d v^TJd$. Two support functions distinguish a
proof for the full component cap from a refusal restricted to the
smaller allowed box. Every bound refers to the unregularized residual
and accounts for numerical uncertainty. A linear exclusion says what
the original tangent can achieve. The independent offline oracle can
also maximize the signed nonlinear deposit over the vertices of every
knot-split candidate box, which gives a separate certificate for the
actual centre charge.

A feasible direction must pass the production Jacobian audit, the
nonlinear endpoint deposit and geometry, the quarter-predicted-decrease
test, the full-domain bound and the post-exchange charge check. This
artificial displacement changes particle coordinates at fixed particle
velocities and fixed body charge. The scorer counts physical flight and
surface impacts using the pre-correction endpoint. An uncertified
iteration limit or corrupt input stops the run with ERROR.

Use the independent archived-state and linked scorers from the AMPS root.

```sh
python3 -B test/srcGCUniformOscillation/oracle/fo_sphere_box_direction.py \
  "$ARCHIVED_ON" "$BUDGET" "$OUT/reference.jsonl"
python3 -B test/srcGCUniformOscillation/oracle/fo_gauss_padded_pilot.py "$OUT" off
python3 -B test/srcGCUniformOscillation/oracle/fo_gauss_padded_pilot.py "$OUT" on
```

The one- and four-rank direct kernel replays admitted the first four saved
states. Independent endpoint residuals were 2.08%, 2.86%, 3.01% and
4.48% of the request. The next three saved states had full-cap linear
and nonlinear exclusion certificates. A successful earlier correction
changes the subsequent trajectory, so these seven saved events give no
estimate of the live acceptance rate. [Reference, kernel replays and linked pilot](../../test_output/gc_pic/fo-local-implementation.O7wwWk3u/p3/)

The linked seed-101 comparison completed 128 pushes per arm. All 128
requests were genuine. Events 1–6 committed and 7–128 had a full-cap
linear refusal. Admission was 6/128 overall and 6/88 through the common
pre-depletion time of 11 NORM units. Both values fall below the required
one half. **Correction efficacy remains SKIPPED.** Independent nonlinear
endpoint bounds exclude events 7 and 8 even on the new trajectory. The
remaining refusals have the original-start linear certificate. Both arms
had zero outer-wall losses and per-step Maxwell residuals below
$1.69\times10^{-13}$ against the $5\times10^{-13}$ limit. Maximum
live-versus-scratch density discrepancy at a successful commit was
$1.05\times10^{-17}$ or smaller. [Independent paired score](../../test_output/gc_pic/fo-local-implementation.O7wwWk3u/p3/paired-metrics.json)
