# Warm full-orbit wind energy attribution

This read-only diagnostic explains the existing 32-step periodic SW-1 physical screen. It uses the frozen paired experiment described in [FO_WIND_AND_FINE_EDGE.md](FO_WIND_AND_FINE_EDGE.md), including the previously reported failed arms. Its analysis contract was written after the terminal thermal verdicts were known and before computing the new stepwise partition. It adds no physical acceptance threshold.

## Inputs and procedure

Use all three laboratory, local-smoothed and advective currents at 16 and 64 markers/species/cell, seeds 101 and 203, moving and rest. Retain the original production source, binary, receipts and physical input identity. Compare at the same integer time and on the same seed, count and frame. Require identical starting field and particle fingerprints across estimators on each rank. Compare each moving run with its own rest evolution starting from the corresponding thermal draw; the two frames have different initial flow. Use the separately archived same-executable repeat of advective/moving/64/101 to describe the observed numerical spread. Two seeds give descriptive ranges only.

In Gaussian NORM units (c=1) let N=sum(w), u=sum(w v)/N and m be the species mass. Compute K_bulk=m N |u|²/2 and K_spread=m sum(w |v−u|²)/2 from independent raw second moments. Here the velocity variance is taken over the whole species in the periodic box; organized spatial variations in velocity contribute. Record all components of u and the fixed-launch-axis parallel and perpendicular temperatures. Report the recorded local-B parallel variance separately. The two projections use different directions whenever B fluctuates. Compare K_bulk+K_spread to the independently printed particle kinetic energy. Compare the change in electron kinetic energy over each push to the measured sum of w q dt E_mid·v_mid (SW1_ORBIT). The full-orbit monitor archives this particle work for electrons. Its ion counterpart is available as a kinetic-energy change.

Use the uniform initial B0 and E0=−u×B0 to initialize the electromagnetic energy. The production integer-state field energy after UpdateB and UpdateE is in APP_STATE at steps 1–32. Independently integrate the rank-owned corner E and centre B endpoint snapshots using delta F·(delta F+2F0) V/(8 pi), reporting E and B separately. Validate unique ownership. Check each step's change in species plus field energy against the solver's signed cumulative work −dt sum(V E_mid·(J_used−J_lab)); the laboratory correction is identically zero. Require a defect below 1e−10 of total initial kinetic plus electromagnetic energy as a bookkeeping check. Missing rows, inconsistent launches, failed certificates and incomplete ownership are errors. Compare the first step at which the difference of cumulative energy change across arms exceeds the greater of twice the maximum same-binary repeat difference for that channel and 1e−10 times the two runs' common initial total energy. This is an operational resolution for onset. Also report the first crossing of the existing 5% local or fixed-axis temperature limit as a diagnostic; the physical gate still scores step 32.

The existing rank snapshots contain full E and B only at 0 and 32. To separate the early electric and magnetic energy response, replay four steps at seed 101 and 64 markers with the same frozen executable, once per moving/rest and advective/local-smoothed combination. Only the duration and snapshot stride change (to four steps and one step). Require matching starting states and agreement in the recovered step-4 energy/temperature history with the longer parent run to 1e−8 of the initial total energy and 1e−6 percentage point, respectively. Preserve all four snapshots plus step zero and archive the exact changed parameters. This replay can distinguish field-energy uptake from species heating and ion deceleration. The integrated current-work record cannot by itself identify individual spatial source terms or a growing eigenmode.

## Replay

Run the following commands from the AMPS root with a Python interpreter providing NumPy. ARCHIVE points to the completed fo-priority1 campaign, and OUT is a fresh writable directory.

```bash
oracle=test/srcGCUniformOscillation/oracle/fo_wind_heating.py
python3 "$oracle" replay "$ARCHIVE" "$OUT"
python3 "$oracle" score "$ARCHIVE" "$OUT" "$OUT/attribution.json"
```

The replay uses four MPI ranks and one thread. PASS describes completed identities, provenance and replay checks. Preserve physical temperature failures from the original screen. Record observed channel differences individually; they are measurements, not criteria for promoting an estimator.

## Step-2 source on common particles and fields

Use the same periodic NORM SW-1 physical decks, 64 markers per species per cell,
seeds 101 and 203, moving and rest, and both the advective and local-smoothed
currents. Stop after two production solves on four ranks. At the second solve
save the incoming marker positions, velocities, represented weights, charges
and masses, canonical centre magnetic field, native deposited current and mass
rows, actual prepared source, actual assembled right-hand side with its
non-current part, and the electric midpoint used for work. The first step's
archived integrated energies agree across currents within numerical resolution.
That fact alone does not establish identical microscopic inputs. Evaluate both
estimators side by side on **each** captured state, before comparing trajectories.

In Gaussian code units let G and D denote corner CIC gathering and represented
charge scattering per unit volume. Recover the mass-weighted corner velocity
from the particles and apply the five production binomial passes of strides
1,2,1,2,1 to obtain U. Require positive mass on every corner, so the normalized
and ordinary filters have the same U. The particle rotation uses centre-CIC
B at the marker, while the motional field uses the mean of the eight adjacent
B centres at each corner. Compute Jshift = D[α G U], E_m = −U × B_corner/c,
P = Jlab − Jshift, and the two sources Jadv = Jlab + (S−I)P and
Jlocal = SP − M E_m. Here S is one stride-one binomial pass per axis. Check
the selected source against the real solve row by row and verify M E_m both
from deposited blocks and by particle gather, rotation and scatter.

Record ΔJ = Jadv − Jlocal = Jshift + M E_m. These terms may nearly cancel.
Also resolve ΔJ into the carried drift D[G U] and the remainder
(Jshift − D[G U]) + M E_m to distinguish transported charge from a magnetic
rotation mismatch. Score signed work −Δt h³ Σ E_mid·J for each term using
the same electric field for all terms on each state. Report the mean mode,
nonzero modes, and the largest Fourier contributions with conjugate pairs
counted once. Check Parseval against direct work and the selected source
against the production work log. Subtract rest from moving only after
computing each frame's signed work. A common-field comparison is a source
attribution and does not itself predict the other arm's self-consistent E.

Require the archived same-case startup fingerprints, the original 10⁻¹²
independent solve certificate on both steps, unique and complete grid/row
ownership, finite values, and both species' full represented populations.
Use 10⁻¹⁰ of the largest contributing absolute current or RHS terms for
arithmetic replay, and 10⁻¹⁰ of the unsigned work scale for dot products.
These are diagnostic replay bounds covering differences of summation order.
Omitting each term of ΔJ or reversing its sign must be resolvable on the
moving cases. Preserve individual checks and failed attempts. No application
temperature or flux gate changes. No observational data are used.

### Reproducing the common-state measurement

Build `test/gc-application-screen-norm` with the standard AMPS test recipe.
The diagnostic driver uses the full-orbit switch for both species and the
field-solve observer supplied by that instrumented deck. The launcher takes a
fresh directory and sets the current, particle count, counter stride, one
thread and the `AMPS_SCREEN_WIND_SOURCE=1` switch. To repeat from the AMPS root
with a Python interpreter that supplies NumPy, use

```bash
oracle=test/srcGCUniformOscillation/oracle/fo_wind_source.py
archive=test_output/gc_pic/fo-priority1.u6V0r3z8
python3 -B "$oracle" launch "$archive" "$OUT/runs" "$BINARY" "$REVISION"
OPENBLAS_NUM_THREADS=1 python3 -B "$oracle" score "$archive" "$OUT/runs" "$OUT/result.json"
```

The scorer saves all complex vector Fourier coefficients and signed work
contributions in one NumPy archive per case under `result-spectra/`. Array
order is z,y,x, with x,y,z vector components and forward normalization 1/N.
For the observed difference of work between actual solves it also evaluates
the exact product rule Δ(E·J) = Ē·ΔJ + ΔE·J̄, including the common-state
source change, any difference due to the two incoming states, and the
electric response. Here J is the increment relative to the laboratory
source; the production work sign is −Δt times the volume integral. The
field used for the direct work and the source against which a result is
compared are recorded separately for each arm.

## Particle-count comparison at fixed physical loading

Run the 45° full-orbit SW-1 moving wind and paired rest control for both
advective and local-smoothed currents, seeds 101 and 203, at 16, 64 and 256
markers **per species per cell**. Reuse the previous physical packets (32
steps, h=0.5, Δt=2.5, four MPI ranks, one thread). Use one binary with
capacity for 2.5 million local particles per rank and the same random
counter stride of 8192 at every count. Weight per marker is n₀ h³/N. Positions
and raw velocity draws are nested within a seed; per-cell moment matching
can change individual realized velocities as N changes. The archived 16-marker
cases used stride 512 and are a separate loading. Require identical initial
marker and field fingerprints across estimators at each count/frame/seed.
Use the older 64-marker results as a reproducibility check.

Capture solve 2 during each 32-step run. Use the existing particle replay,
real GMRES RHS and signed-work checks. Integrate |ΔJ(k)|² over modes with
wavelength ≤4h in at least one direction, where ΔJ is advective minus
local-smoothed at identical incoming particles and fields. Also measure
the corner CIC signed charge itself on this band (its shape differs from the
Gauss diagnostic). Report both RMS amplitudes and N times their squared RMS
for each seed, frame and current history. For independent sampling a
fourfold count increase predicts a factor two decrease in RMS; report the
measured exponents log(A_low/A_high)/log(4). This trend is diagnostic;
two seeds do not give an asymptotic noise floor or a formal confidence bound.

Measure both species' local-parallel temperature changes and fixed-axis
parallel/perpendicular changes at steps 2, 4, 8, 16 and 32 with respect to
each run's initial temperatures. Compare moving and rest at equal count
before computing a count dependence. Keep the existing terminal 5% temperature,
1% drift and 10⁻¹² independent residual gates and the signed work ledger.
The count trend does not qualify a failed physical case. Rerun the registered
one/four-rank signed-taper and shear controls on the full-orbit cold test
binary, preserving its 1% first-layer and mode limits. Separate these
first-deposit controls from coupled cold or bounded-flow qualification.
Report incomplete data or failed provenance as ERROR, preserving any
independently evaluable physical failures and complete cases. No production
current or field operator changes in this experiment.

For this count scan the warm deck needs at least 2,097,152 slots/rank at
256 markers of each species on four ranks, plus migration headroom. In a
private checkout change the test deck's RequestedParticleBufferLength to
2500000 and build normally; this setting sizes storage. Use fresh directories.

```bash
o=test/srcGCUniformOscillation/oracle
archive=test_output/gc_pic/fo-priority1.u6V0r3z8
python3 -B "$o/fo_wind_count.py" launch "$archive" "$OUT/runs" "$WIND_BINARY" "$REVISION" --jobs 4
OPENBLAS_NUM_THREADS=1 python3 -B "$o/fo_wind_count.py" score "$archive" "$OUT/runs" "$OUT/analysis" --jobs 3 \
    --previous-source test_output/gc_pic/fo-wind-source.4BWGREoy/final.json
OPENBLAS_NUM_THREADS=1 python3 -B "$o/run_application_nightly.py" "$COLD_BINARY" "$OUT/cold" --advective-only
```
