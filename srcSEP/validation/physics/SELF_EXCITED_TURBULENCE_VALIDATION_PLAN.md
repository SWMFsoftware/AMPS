# Self-excited Alfvén turbulence: validation plan for the next steps

Written 2026-11-28. This is a plan. It implements nothing and qualifies
nothing. The user accepted its decisions on 2026-11-28 (section 7): the test
IDs FWE01–FWE09 in group `FWE`, the statistical convention with Monte-Carlo
sampling on the coarsest mesh only, convergence bands derived and frozen
before the first run, the retirement of the scalar IV06 implementation as
evidence, and the `CME01` rename (done the same day, section 6.3 B0).
Tolerances and sample counts are frozen before the first run and are never
relaxed because a run fails (srcSEP/AGENTS.md, "Required work sequence").
Production preflight keeps rejecting dependent scattering and local wave
evolution throughout this plan.

The plan covers the two tracks the user selected on 2026-11-28
([STATUS.md](../../STATUS.md#self-consistent-turbulence-decisions-2026-11-28)):

- **Track A, the four-spectrum model.** Build the independent stopped
  benchmarks of the finite-wave-energy design and then the one-bin
  constrained jump kernel they are designed to test.
- **Track B, the retained two-branch model.** Audit CV10–CV12 against their
  original acceptance gates as a regression baseline, restore their routine
  run, and rewrite or retire IV06.

## 1. Position in the development roadmap

| Roadmap document | Item | What this plan contributes |
|---|---|---|
| [development_requirements.json](../development_requirements.json) | **DEV11** "Retain, stabilize and validate self-consistent Alfvén turbulence" (partial / not-assessed) | Track A builds the first verified pieces of the exchange law that DEV11's gate "resolve physical energy and exchange laws" needs; Track B supplies the retained-model regression evidence. |
| same | **CP05** "Verify native particle-wave exchange and persistent turbulence ownership" (partial / not-assessed) | Track A phases A1–A2 are the first two steps of the CP05 collision sequence (design section 9 (a), (b)). |
| same | **Q04** finite wave budgets (partially resolved 2026-11-28) | Track A implements the selected continuum-QLT treatment: feasible targets before hazards, `W=0` absorbing, typed Unresolved. |
| same | **CP04** wave-energy meaning and normalization | Track A reuses the adopted RC normalization (`2 mu0 W_B`, one-helicity `P_h`) and does not redefine it. |
| same | **CV10, CV11, CV12** (present-unassessed / not-assessed) | Track B audits them as the retained-model baseline. |
| same | **IV06** "Coupled self-generated turbulence feedback" (partial / incomplete) | Track B rewrites or retires the current scalar version; the four-spectrum IV06-equivalent comes after Track A phase A5 (section 4.3). |
| [FINITE_WAVE_ENERGY_COLLISION_DESIGN.md](FINITE_WAVE_ENERGY_COLLISION_DESIGN.md) | Sections 2–4, 8, 9 (a)–(f), 10 | Track A phases A1 = section 9 (a), A2 = section 9 (b); A3–A6 list (c)–(f). |
| [WAVE_EVOLUTION_CONTRACT_REVIEW.md](WAVE_EVOLUTION_CONTRACT_REVIEW.md) | Independent qualification sequence, step 6 "Coupled particles" | Track A is the collision half of step 6; steps 1–5 are already covered at component level by WKB01–08 and MTG01–06. |
| [TURBULENCE_MODEL.md](../../TURBULENCE_MODEL.md) | Four-spectrum contract; retained two-branch model | Both tracks. |
| [INTEGRATION_ROADMAP_STANDALON.md](../../INTEGRATION_ROADMAP_STANDALON.md) | "Prescribed read-only turbulence remains the first integration target. Local wave evolution, feedback ... require their own completed contracts" | This plan is the route to that separate wave-feedback contract. It changes nothing in stages 0–21. |
| [STATUS.md](../../STATUS.md) | Self-consistent turbulence decisions, 2026-11-28 | The "next step" named there is phase A1. |

Order of the work and its gates:

```text
A1 stopped references + normal-form harness (FWE01-FWE03)      <- next step
 |  gate: FWE01-FWE03 PASS, strict + ASan/UBSan, native two-rank callbacks
A2 one-bin constrained jump kernel, no native publication (FWE04-FWE09)
 |  gate: FWE04-FWE09 PASS; derived convergence orders met
A3 sharp two-bin interface, empty band and 90-degree gap        (design 9 (c))
A4 two branches sharing waves; weight convergence               (design 9 (d))
A5 material/WKB chronology; the section 5 continuum reference   (design 9 (e))
A6 one native transaction with atomic publication               (design 9 (f))
 |  then: WAVE_EVOLUTION step 6 qualification, CP05, the four-spectrum IV06

B0 restore the nightly run-tests step (stopped since 11-24 by the "CME" ID)
B1 record the gate-by-gate audit of CV10-CV12 and IV06 (section 6.2)
B2 make their checks able to fail where the model has the capability
B3 record the gate items the retained model cannot meet
B4 IV06: retire the scalar version or rewrite it (user decision)
B5 keep per-case metric values in the nightly archive
```

Only A1 and A2 are specified in full here; they are the next steps. A3–A6 are
listed with their entry conditions so that the design can be reviewed as a
whole, and each needs its own detailed plan and approval before it starts.

## 2. Conventions common to every new test

These follow srcSEP/AGENTS.md ("Testing interface and expectations") and the
existing component families (RC, FCT, WN):

- **Registry.** Each test is a `SEP::Testing::Descriptor`
  (`src/models/sep_common/sep_test_registry.h`) with a stable ID, group `FWE`
  ("finite wave energy"), `RuntimeClass::Routine`, `InitializationLevel::None`
  and a declared `SeedCapability`. A callback returns a `Result` with status
  PASS/FAIL/SKIP/ERROR, message, seed, configuration lines, metrics
  (`Metric{name,value,tolerance,comparison,units}`) and artifact paths. No
  `exit()` from a kernel; failures propagate through the result and the
  process status.
- **Build.** A dependency-light runner `test/run_finite_wave_energy_tests.sh`
  compiles the kernel, reference and validation sources with
  `-std=c++11 -Wall -Wextra -Wpedantic -Werror -O1 -g
  -fsanitize=address,undefined`, as `test/run_resonant_collision_tests.sh`
  does, and runs them with `ASAN_OPTIONS=detect_leaks=0`.
- **Make and orchestrator.** `make -C srcSEP test-finite-wave-energy-unit`,
  added to the `test` and `test-controlled-analytical` aggregates, and a
  `tools/sep_test_orchestrator.py` step `finite-wave-energy` with the
  `read_bracket_text` reader, so the nightly sep runner runs it.
- **Native registry.** The descriptors are also linked into `./amps`
  (`--test-group FWE`), like RC and FCT; the IDs are added to
  `test/routine_fixture_manifest.json` (`expected_ids`,
  `routine_inventory_sha256`), and `test/test_routine_wiring.py` and
  `test/test_routine_fixtures.py` must pass. Native evidence: the callbacks on
  one and two MPI ranks.
- **Units and frames.** SI throughout. Pitch `zeta` is the wave-frame cosine
  `p_parallel'/p'` of one branch; time is plasma-frame time (design section 2).
  Wave state is **magnetic** energy `W` [J] per cell, branch, helicity and bin;
  total wave energy is `2W`.
- **Randomness.** `SEP::Transport::KeyedRandomStream(campaignSeed,
  particleId, operatorId, eventIndex)` with a new operator ID constant for the
  FWE harness, one stream per sample path, its state saved and resumed, never
  restarted. Sample index is the particle ID. `TestSeed(default, purpose)`
  supplies the campaign seed, so `--seed`/`--repeat` work.
- **Statistical acceptance (proposal).** 65,536 fixed-key sample paths per
  Monte-Carlo estimate, and agreement within **six standard errors** of the
  value of the *same discrete generator*, solved deterministically. This is
  the convention of SINT22/SINT23 in
  [STANDALONE_INTEGRATION_TEST_CONTRACT.md](../STANDALONE_INTEGRATION_TEST_CONTRACT.md).
  The Monte-Carlo check isolates sampling and event-clock errors; the
  deterministic discrete value is then compared with the exact continuum
  value to measure discretization error separately. **Monte-Carlo sampling
  runs on the coarsest mesh only** (accepted 2026-11-28); the deterministic
  solve runs on every mesh. Reason: a stopped walk from the interior needs
  about `i (n - i)` jumps per path, so 65,536 paths cost about 5e7 jumps at
  the coarsest FWE01 mesh (N = 64) but 8e8 at N = 256, too slow for a routine
  sanitizer build, while the finer meshes add nothing to a sampler and clock
  check. At 65,536 paths the six-standard-error window is about ±0.010 around
  0.75 and ±0.011 around 0.293; the false-failure probability of one check is
  about 2e-9, and with fixed keys the result is the same on every run. Ensemble uncertainty,
  discretization error and closure error are reported as separate metrics
  (design section 9).
- **Convergence (proposal).** Three meshes `h, h/2, h/4`; the observed order
  `p = log(e_c/e_f)/log(h_c/h_f)` from `EstimateRefinementOrder`. The expected
  order is **derived before the first run** (tasks A1.3 and A2.6) and frozen
  with its band; the band is not chosen from the measured results.
- **Independence.** No reference value is produced by calling the RC kernel,
  the candidate kernel or any production routine. References are closed forms
  or high-precision quadrature of the closed-form coefficients.
- **Artifacts.** Each test writes its per-mesh table (state, discrete value,
  Monte-Carlo estimate, standard error, reference, error) as CSV under the
  runner's report directory and lists it in `Result::artifacts`.

## 3. Phase A1: stopped references and the normal-form harness (next step)

Design reference: section 8, table rows 1–2, and section 8.1; section 9 (a).

### 3.1 What is built

| File (new) | Content |
|---|---|
| `util/sep_finite_wave_reference.h/.cpp` | Independent references: closed-form normal-form hit probability and mean exit time; the one-bin scale function `s(zeta)`, speed density and Green-function exit time (section 3.3); two independent quadratures; accessibility classification of the stopped endpoints. No dependency on RC or FCT sources. |
| `util/sep_finite_wave_harness.h/.cpp` | A stopped one-dimensional jump-process harness: state space, moment-matched jump rates (design section 4), absorbing endpoints, exact exponential event clock with residual optical depth, keyed streams; plus a deterministic solver of the same discrete chain (tridiagonal systems in `long double`). Generic in the coefficients, so A2 reuses it with the real coefficients. |
| `util/sep_finite_wave_validation.h/.cpp` | `FiniteWaveEnergyDescriptors()`: FWE01–FWE03 (A1) and later FWE04–FWE09 (A2). |
| `test/test_finite_wave_energy.cpp` | Runs the descriptors, prints `[ID] STATUS ...` lines, writes JSON/XML reports. |
| `test/run_finite_wave_energy_tests.sh` | The strict/sanitizer runner of section 2. |

### 3.2 The normal-form problem (section 8.1)

On `0 < W < M`, stop at either endpoint, with generator

```text
L phi = q W phi'',        q > 0 [J/s],   no drift.
```

Exact results (from `L h = 0`, `L T = -1` with the endpoint values):

```text
P0(W0)     = Pr(hit 0 before M | W0) = 1 - W0/M,
T(W0)      = E[t_exit | W0]          = (W0/q) ln(M/W0).
```

Declared case: `M = 1 J`, `q = 1 J/s`, `W0 = 0.25 J`, so `P0 = 3/4` exactly
and `T = ln(4)/4 s = 0.34657359027997264...`.

**Discrete generator under test.** Uniform mesh `W_i = i h`, `h = M/N`, `W0`
on the mesh (`N` divisible by 4). The moment-matched rates of design section 4
with `b = 0`, `h_plus = h_minus = h` are

```text
q_plus(W_i) = q_minus(W_i) = D(W_i)/h^2 = q W_i / h^2,
```

with `W = 0` and `W = M` absorbing. The total rate is `2 q W_i/h^2`; the
waiting time is exponential with that rate; the mark is up or down with
probability 1/2 each, drawn only after the integrated hazard has expired
(RC `SampleJumpAtEvent` convention).

**Wrong-drift control.** The incorrect total-derivative generator of design
section 2.2 adds `+q phi'`. Its moment-matched rates with `b = q` are

```text
q_plus  = (2 q W_i + q h)/(2 h^2),   q_minus = (2 q W_i - q h)/(2 h^2),
```

valid for `W_i >= h/2`. At `W = 0` it has a positive wave drift; in the
continuum its zero boundary is not reached (`h = A ln W + B`), so its hit
probability tends to 0 under refinement instead of 3/4. A conservation check
accepts both generators; this control shows that the benchmark does not.

### 3.3 The real one-bin coefficients (section 8.2), reference only in A1

Along-B branch, `u = +v_A`, one helicity and one resonant bin whose support
contains the stopped interval. With `A0 = pi mu0 q^2/(V Delta k)` the adopted
RC normalization gives on a positive-pitch interval

```text
J d = A0 (1 - zeta^2)/zeta,
D(zeta, W) = W d(zeta),       b_fixed = W [d' + d J'/J],
s'(zeta) = 1/(J d)  ->  s(zeta) = -ln(1 - zeta^2)/(2 A0) + const,
speed density m(zeta) = 1/(D s') = J/W.
```

Stopped interval `l = 1/4`, `zeta0 = 1/2`, `r = 3/4`; the wave energy follows
the constraint `W(zeta) = W0 - a (zeta - zeta0)` with `a = w A/2 > 0`,
`A = Gamma u p'`, and `W0 = a (r - zeta0)`, so the bin empties exactly at
`zeta = r`. References:

```text
P_r = [s(zeta0) - s(l)]/[s(r) - s(l)] = ln(5/4)/ln(15/7) = 0.2927854935781266...
T(zeta0) = integral_l^r G(zeta0, y) J(y)/W(y) dy,
G(x, y) = [s(min(x,y)) - s(l)] [s(r) - s(max(x,y))] / [s(r) - s(l)],
J(y) = Gamma E(y) p'/c^2,   E(y) = Gamma (E' + u p' y).
```

`P_r` does not depend on the normalization or the weight; `T` does, so `T`
checks normalization and timing. Near `r` the factor `s(r) - s(y)` vanishes
like `(r - y)` and cancels the `1/W` of the speed density, so `T` is finite;
this must be shown numerically, not assumed (task A1.4). The bin edges
`[k_star, 8 k_star]`, `k_star = |q| B Gamma/p'`, map to `zeta` in `[1/8, 1]`,
which contains `[l, r]`. These are mathematical test coordinates, not
production parameters or physical limits (design section 8.2).

The candidate kernel that uses these coefficients is built in A2; A1 builds
and checks only the references.

### 3.4 Tasks

| Task | Work | Done when |
|---|---|---|
| A1.1 | Reference module: closed forms of 3.2; `s`, `m`, `G` and `T` of 3.3; two independent quadratures in `long double` (adaptive Gauss–Kronrod 7/15 and double-exponential tanh-sinh), each with its own error estimate. | Both quadratures agree to the tolerance of FWE03; closed-form `s` matches its quadrature. |
| A1.2 | Harness: state space, rates, absorbing endpoints, event clock with residual optical depth, keyed streams with save/restore, deterministic tridiagonal solve for hit probability and mean exit time. | Unit-level checks inside FWE01. |
| A1.3 | Derive, before running, the expected convergence order of the discrete mean exit time of 3.2 (the log singularity at `W = 0` makes it non-obvious) and record it with its band in this document. | Derivation reviewed; band frozen. |
| A1.4 | Show numerically that the endpoint `r` is accessible and `T` finite for 3.3 (integrand bounded, quadrature converges). | Recorded in FWE03 metrics. |
| A1.5 | Descriptors FWE01–FWE03, runner, make target, orchestrator step, native registry and manifest. | Strict and ASan/UBSan PASS; native two-rank callbacks PASS; `test_routine_wiring.py` PASS. |
| A1.6 | Documentation: this file (results), TURBULENCE_MODEL.md verification section, test/README.md, STATUS.md. | Updated in the same change. |

### 3.5 Test specifications

**FWE01 — normal-form stopped benchmark.**
- Purpose: the harness reproduces the exact hit probability and mean exit time
  of the stimulated normal form, with sampling and discretization errors
  measured separately.
- Reference: 3.2 closed forms (independent).
- Procedure: meshes `N = 64, 128, 256`; deterministic discrete solve on each;
  65,536 keyed paths from `W0` on the coarsest mesh `N = 64`.
- Metrics and acceptance:
  - discrete hit probability vs `3/4`: relative error ≤ `1e-12` (the discrete
    symmetric chain is a martingale in `W`, so this is exact up to roundoff);
  - Monte-Carlo hit fraction vs the discrete value: within 6 binomial
    standard errors;
  - Monte-Carlo mean exit time vs the discrete value: within 6 sample
    standard errors;
  - discrete mean exit time vs `ln(4)/4`: observed order within the band
    derived in A1.3, and error decreasing on every refinement;
  - no path leaves `[0, M]`; every path ends on an endpoint.
- Seeds: `TestSeed(default, FWE01 purpose)`; one stream per path.
- Failure modes caught: a wrong rate normalization, a missing absorbing mass at
  `W = 0`, a hidden reflection, a clock that draws marks before the hazard
  expires.

**FWE02 — wrong-drift negative control.**
- Purpose: show that FWE01's criteria reject the total-derivative generator
  of design section 2.2, which conserves energy as well as the correct one.
- Procedure: FWE01 harness with the 3.2 wrong-drift rates on the same meshes.
- PASS condition: the wrong generator **fails** FWE01's discrete hit-probability
  criterion on every mesh, its hit probability moves away from `3/4` on
  refinement, and its zero-state drift is positive; its per-jump energy ledger
  is balanced (recorded, showing that conservation alone does not decide).
- This test passes when the control is detected; if the wrong generator passes
  FWE01, FWE02 fails.

**FWE03 — independent one-bin references.**
- Purpose: the section 3.3 references are correct and independent before any
  kernel is compared with them.
- Metrics and acceptance:
  - closed-form `s(zeta)` vs quadrature of `1/(J d)` at 33 points of `[l, r]`:
    relative difference ≤ `1e-13`;
  - `P_r` from `s` vs `ln(5/4)/ln(15/7)`: ≤ `1e-14` relative;
  - `T(zeta0)` from the two quadratures: relative difference ≤ `1e-12`, each
    within its own error estimate;
  - accessibility: the integrand `G J/W` is bounded on `[l, r)` and its limit
    at `r` is finite (A1.4);
  - independence: the reference sources do not include or link RC/FCT/kernel
    code (checked by the runner's compile line, as the WN routing checks are).

### 3.6 Exit gate of A1

FWE01–FWE03 PASS in strict and ASan/UBSan builds and as native callbacks on one
and two ranks; the A1.3 derivation is recorded; STATUS.md lists the build, the
commands and the results. A1 qualifies the harness and the references only.

## 4. Phase A2: the one-bin constrained jump kernel

Design reference: sections 2, 2.1, 4 and 8.2; section 9 (b). No native
publication: the kernel returns private proposals, like RC `ProposeJump`.

### 4.1 Algorithm

State of one particle on one branch `sigma`, one helicity and one bin, with the
background, volume, field direction and `v_A` frozen for the collision-only
interval (design section 2):

```text
(zeta, W),  w = statistical weight [physical particles],
u = sigma v_A,  Gamma = (1 - u^2/c^2)^(-1/2),  E', p' fixed on the orbit,
A = Gamma u p'        [J per unit zeta per particle],
a = w A / 2           [magnetic J per unit zeta],
D(zeta, W) = W d(zeta),   b_fixed(zeta, W) = W [d'(zeta) + d(zeta) J'(zeta)/J(zeta)],
J d = pi mu0 q^2 (1 - zeta^2)/(V Delta k |zeta|)   (adopted RC normalization).
```

`d`, `d'`, `J`, `J'` are evaluated analytically from the orbit (no numerical
differentiation). The production RC functions `PrepareOrbit` and
`EvaluateResonance` supply the orbit and confirm the active bin and helicity;
the kernel does not re-derive the resonance condition.

One event:

1. **Feasible targets first.** Choose `h_minus = min(h, zeta - zeta_low)` and
   `h_plus = min(h, zeta_high - zeta)`, where `[zeta_low, zeta_high]` is the
   current physically connected support (bin edges, the finite-band gap, and
   in a stopped test the stopping points). On the draining side (the side on
   which `W` decreases: `+` for `a > 0`) also require `h <= W/|a|`; when
   `W/|a|` is the limit, the target is the **depletion node** and its `W` is
   set to exactly 0 (computed from `W`, not from `zeta + h`).
2. **Moment-matched rates** (design section 4):

   ```text
   q_plus  = (2 D + b_fixed h_minus) / [h_plus  (h_plus + h_minus)],
   q_minus = (2 D - b_fixed h_plus ) / [h_minus (h_plus + h_minus)].
   ```

   If either rate is negative, halve both step lengths and recompute, up to a
   declared limit; if the limit is reached, return the typed status
   **Unresolved** without drawing a random number or changing any state.
   This reduces a *prospective numerical step*; it never clips, suppresses or
   redraws an event that was already selected.
3. **Depletion.** If `W = 0`, both rates are zero: the state is absorbing for
   the stimulated operator (no event, clock paused).
4. **Event clock.** Total rate `Q = q_plus + q_minus`. The particle keeps its
   residual optical depth `tau`; over an elapsed interval `dt` it is reduced by
   `Q dt`; when it reaches zero the event fires, the mark is chosen with
   probabilities `q_plus/Q`, `q_minus/Q`, and a new `tau = -ln U` is drawn. The
   residual survives outer-step, snapshot and restart cuts (design section 6).
5. **Transfer.** For the chosen `Delta zeta`: particle `Delta K = w A Delta zeta`,
   `Delta p_parallel = w Gamma p' Delta zeta`, magnetic
   `Delta W = -(w A/2) Delta zeta`, so `w Delta K + 2 Delta W = 0` and
   `sum w p_parallel + 2 W/u` is constant (canonical pseudomomentum, design
   section 7). The new particle momenta come from `ToPlasmaFrame(orbit,
   zeta_new)`; the energy actually encoded in the stored momenta is evaluated
   independently and its difference from the canonical increment is reported
   as roundoff, as FCT does.
6. **Output.** A private proposal: before/after particle, `BinExchange` for the
   one bin, the residual optical depth, the stream state and a status. Nothing
   is published to a wave owner or a PIC particle.

Fixed by the adopted design and not reopened here: magnetic-only storage,
`E_wave = 2W`, four independent spectra, the real-wave QLT normalization, no
spontaneous source (a zero bin stays zero), no bridge through the 90-degree
gap, and the continuum-QLT interpretation of finite weights.

### 4.2 Tasks

| Task | Work |
|---|---|
| A2.1 | `util/sep_finite_wave_jump.h/.cpp`: the section 4.1 kernel, typed statuses (OK, Absorbing, Unresolved, InvalidInput), C++11, detailed comments with units, frame and failure behaviour. |
| A2.2 | Coefficient adapter from `Spectrum`/`Orbit` to `d, d', J, J'`, checked against the RC normalization at sample points (production path, not a copy of the formula in the test). |
| A2.3 | Deterministic discrete solver for the kernel's chain on the stopped interval (reuse of the A1 harness solver). |
| A2.4 | Descriptors FWE04–FWE09; runner, make, orchestrator and manifest updates. |
| A2.5 | Native callbacks on one and two ranks. |
| A2.6 | Derive, before running, the expected convergence orders of `P_r` and `T` for the kernel's nonuniform steps near the depletion node; freeze the bands. |
| A2.7 | Documentation as in A1.6, plus the kernel's API in TURBULENCE_MODEL.md. |

### 4.3 Test specifications

**FWE04 — per-event identities and feasibility.** Over 65,536
events from a spread of states: `|w Delta K + 2 Delta W|` ≤ declared roundoff
bound computed from the operands; canonical pseudomomentum conserved to the
same kind of bound; every accepted state has `W >= 0`; both rates are
nonnegative; the encoded-momentum energy agrees with the canonical increment
within its stated rounding bound; no event is produced from an infeasible
generator.

**FWE05 — hit probability with the real coefficients.** Section 3.3
problem; meshes `h = 1/64, 1/128, 1/256` on `[l, r]`; deterministic discrete
`P_r,h` on each, and 65,536 keyed paths on the coarsest mesh `h = 1/64`.
Acceptance: Monte-Carlo within 6 binomial standard errors of `P_r,h` on that
mesh; `P_r,h` converges to
`0.2927854935781266...` with the A2.6 order; the finest error ≤ the A2.6 bound.

**FWE06 — exit time and normalization.** Same runs; the
deterministic and Monte-Carlo mean exit times against the FWE03 quadrature
`T(zeta0)`; acceptance as FWE05 with sample standard errors. This is the test
that detects a wrong `A0`, `V`, `Delta k`, weight or time frame.

**FWE07 — wrong drift with the real coefficients.** The kernel run
with `b_total = b_fixed - a d` (design section 2.2), which adds an extra `1/W`
to the scale derivative. PASS when FWE05's criteria reject it on every mesh;
its energy ledger is balanced and recorded.

**FWE08 — depletion and typed failures.** `W = 0` gives zero rates,
no event and no random draw; a depletion target lands on `W = 0` exactly;
infeasible or unresolvable steps return Unresolved with the stream state and
all inputs unchanged; non-finite input, zero or negative weight, a pitch
outside the connected support, a zero-power gap and a helicity or bin
mismatch return explicit failures.

**FWE09 — reproducibility of the event clock.** A fixed seed gives
byte-identical paths; cutting a path at arbitrary times (outer steps, saving
and restoring the stream and residual optical depth) gives the identical path;
evaluating particles in a different order gives identical per-particle paths.

### 4.4 Exit gate of A2

FWE04–FWE09 PASS (strict, ASan/UBSan, native one and two ranks) with the A2.6
orders frozen in advance. This verifies the one-bin constrained kernel against
independent references. It does not qualify interfaces between bins, two
branches sharing waves, weight convergence, material/WKB coupling or native
publication; those are A3–A6.

## 5. Later phases of Track A (outline, each needs its own plan)

| Phase | Design section | Content | Entry condition |
|---|---|---|---|
| A3 | 4 items 2–3; 8 rows "Two nonempty bins", "Empty band and 90-degree gap"; 9 (c) | Weak transmission law at every k and helicity edge (the divergence form of a piecewise `D`); sharp two-bin reference from the original PDE; no flux through disconnected support. | A2 gate. |
| A4 | 4 item 4; 6; 8 rows "Two branches sharing waves", "Finite weight sequence"; 9 (d) | Both branches in one phase space, re-rating every particle that shares a changed bin, the exact small master-equation reference; weight convergence `sum w^2 -> 0` at fixed physical density. | A3 gate. |
| A5 | 5; 6; 9 (e) | The phase-population finite-volume system (Option B) as the independent continuum reference; chronology with material transport, WKB work and boundary supply; outer-splitting convergence. | A4 gate. |
| A6 | 7; 9 (f) | One native transaction staging particle phase, RNG and clock state, the four-spectrum owner, geometry identities and external ledgers before an atomic publication; the run-level policy after Unresolved (open decision) must be selected first. | A5 gate; Unresolved policy decided; native admission of the Stage 12 SWCME1D `SHOCK_ONLY` background. |

After A6: the coupled step 6 of the WAVE_EVOLUTION qualification sequence on
the Stage 12 profile, the CP05 native exchange gates, and an IV06-equivalent
for the four-spectrum model (early growth rate against the derived linear rate,
power localized to resolved resonant bins and helicities, two-way coupling
reducing streaming against a one-way control, total-energy gate), which needs
its own approved ID.

## 6. Track B: retained two-branch model as a regression baseline

Decision of 2026-11-28: the retained two-branch model (integrated `E+/E-` and
branch-major `E+/-(k)`, `util/sep_turbulence_core.*`) is a regression
baseline, not a production closure. Its cases are audited against their
**original** acceptance gates. Where the model lacks a capability the gate
requires, the record says so; the gate is not reworded to fit the model.

### 6.1 How the cases run today (audit of 2026-11-28)

- They are Routine validation cases (`kind: validation` in
  `test/routine_fixture_manifest.json`) executed by `test/run_tests.py --all`
  through `test/routine_fixtures.py` and `validation/run_case.py`, each in an
  isolated serial process of the linked `./amps`. The nightly sep runner runs
  that as its `run-tests` step (`tools/sep_test_orchestrator.py`). `make
  test-cv06-cv12-unit` and `make test-iv01-iv06-unit` run them only when
  `SEP_EXECUTABLE` is set; otherwise those targets print SKIP.
- They passed in the nightly once, on 2026-11-23, and have not run since:
  from 2026-11-24 the `run-tests` step stops after 0 s with "ERROR: malformed
  native descriptor row". The rejected row is the descriptor `CME` added by
  2a28f9b (2026-11-24, `component_tests.cpp:1085`): the catalog parser
  (`test/routine_fixtures.py:78`) requires a digit in every ID. That one row
  stops the whole step, so none of the 257 linked registry tests and
  validation cases ran on 11-24 to 11-26 (on 11-27 the sep runner reached its
  time limit before the step). No metric values of the 11-23 run were kept.
- The scorers receive the reference CSV and do not use it
  (`validation/cases/advanced_case_runner.py:267, 288, 309`;
  `integrated_case_runner.py:107`); CV10 and CV11 recompute the reference
  formula inline.
- The production operator exercised is small: the particle/wave exchange is a
  limited addition `max(request, -E)` to the integrated energies
  (`sep_turbulence_core.cpp:154-182, 818-829`), followed by a shape-preserving
  rescale of a spectral state (`MatchSpectrumBranchToIntegrated`, lines
  71-90). The retained model computes no resonance.

### 6.2 Gate-by-gate audit

Legend: **met** as written; **weaker** implemented with a weaker or different
criterion; **missing** not implemented; **by construction** cannot fail
because the case's own code decides the result.

| Case | Original gate item | Implementation (file:line) | Verdict |
|---|---|---|---|
| CV10 | Invariant error ≤ 1e-8 or documented order | relative to the analytic total at the final time, spectral bin 0 only (`advanced_case_runner.py:274`) | weaker (one bin of four) |
| CV10 | Profile L2 error shows expected refinement | finest-grid L2 ≤ 0.08 and an end-to-end order ≥ 0.75 pooled over scenarios and branches (`_order`, lines 70-77) | weaker (pooled, not per profile) |
| CV10 | No negative wave power | negative cells counted at the final time; production sets a negative cell energy to zero and counts it as a limiter activation (`sep_turbulence_core.cpp:290-305`), but the case does not export that counter | by construction |
| CV10 | Nonuniform (variable-speed) advection | `U = 0`, `V_A = 1 m/s` uniform (`advanced_validation_models.cpp:524-528`); the input `physics` block is not passed (`advanced_case_runner.py:130`); one reference for all scenarios although area and remap change the answer | missing |
| CV11 | Rate error ≤ 0.5 % in resolved bins | final-energy relative error ≤ 0.005; the case computes the increment `E expm1(exponent)` itself (`advanced_validation_models.cpp:689-705`) and `Advance` adds it | weaker, largely by construction |
| CV11 | Positivity preserved | count of non-positive rows; limiter makes it impossible to fail | by construction |
| CV11 | No change in zero-rate bins | inactive-bin energy ≤ 1e-14 J (the last bin receives a rounding remainder, `sep_turbulence_core.cpp:86`) | weaker |
| CV11 | Expected temporal order over three steps | order ≥ 1.8 of the case's own midpoint quadrature (`advanced_validation_models.cpp:700-702`) | by construction (not production) |
| CV11 | Correct resonant-bin mapping | the active bin is an input; the model computes no resonance | missing (capability absent) |
| CV12 | Cumulative total-energy drift ≤ 0.1 % | ≤ 1e-3 from the model's own total column | met, but the particle reservoir (1.9e-10 to 3.0e-9 J) is far below the 0.01 J moved per step, so particle energy can go negative unchecked |
| CV12 | Exchange residual within the predicted sampling uncertainty | per-step residual ≤ 1e-12 from the model's own column; no uncertainty predicted | weaker / missing |
| CV12 | Uncoupled controls constant | the controls call no operator (`advanced_validation_models.cpp:762`) | by construction |
| IV06 | Early growth agrees with the linear rate | recovers the prescribed rate `expm1(2 g <mu> dt)` (`integrated_validation_models.cpp:190`) | by construction |
| IV06 | Power localized to resolved resonant bins | `resonant_bin` written as the literal 3 (`integrated_validation_models.cpp:183`) and scored as `abs(bin - 3)` (`integrated_case_runner.py:108`) | by construction |
| IV06 | Two-way coupling reduces streaming vs one-way | two-way scatters at **fixed momentum** (`integrated_validation_models.cpp:97, 197`); one-way does not scatter at all | weaker (no frozen-wave scattering control) |
| IV06 | Total-energy gate | wave + scalar reservoir, true by construction; particle energy is not transferred | by construction |

### 6.3 Work packages

| WP | Work | Done when |
|---|---|---|
| B0 | **Restore the `run-tests` step.** Done 2026-11-28 (decision 7.5): the descriptor is `CME01`; `main.cpp`, the Table entry (`--test CME01`) and the CLI follow it, and `--test CME` (deprecated) and `--test cme-shock-evolution` map to it (`util/sep_cli.cpp`, MIGRATION_MANIFEST.md). `CME01` is Extended, so `routine_fixture_manifest.json` is unchanged. Checked in a clean configured export: all 258 catalog rows pass the parser, `run_tests.py --all` discovers and executes 258 tests (242 PASS, 1 FAIL, 15 ERROR; CV10–CV12 and IV06 PASS; the FAIL and 14 ERRORs are the same tests as on 2026-11-23; the 15th ERROR was `CME01`, run alone in an empty directory without the Python-prepared event that only its Table entry creates. Fixed the same day: `main.cpp` applies the `prepared.event`/`shock-trace` defaults only when that file exists, so the case reports its documented SKIP there, while an explicit missing `--test-input` stays an ERROR), and the three selectors run the same case (PASS, regression check PASS, identical `shock-trace`). | The nightly `run-tests` step runs all entries again; CV10–CV12 and IV06 produce results. |
| B1 | **Record the audit.** Copy table 6.2 into `development_requirements.json` (`unmet_or_unverified_gates` of CV10–CV12, IV06) with the file:line evidence; validation status stays `not-assessed`; nothing is promoted. | Recorded and reviewed. |
| B2 | **Make the checks able to fail where the model has the capability.** Each change gets a failing-before regression (AGENTS.md step 4): CV10 scores every spectral bin and compares with the independent reference CSV per scenario (with an area-weighted reference for the expanding scenario and the remap-consistent reference for the moving grid), per-profile refinement orders, and the production limiter counter exported and scored (a positivity correction is then a visible FAIL); CV11 scores the ledger column and the exact zero-rate condition and uses the reference CSV; CV12 sizes the particle reservoir so it cannot go negative, exercises the operators in the controls, and either predicts the sampling uncertainty or records that item as missing. Thresholds stay as in the original gates. | Each new check fails on a deliberately broken input and passes on the current model, or reports a real FAIL that is kept. |
| B3 | **Record what the retained model cannot meet.** CV11 resonant-bin mapping, CV11 rate from production, IV06 localization and particle energy transfer: recorded as "not met: capability absent in the retained model". Those cases continue to run as software regressions with that label; they are not validation PASSes. | Status texts updated; no gate reworded. |
| B4 | **IV06** (decision 7.4, accepted). Retire the scalar implementation as validation evidence: Routine to Extended, result labelled "retired scalar implementation, not IV06 evidence", code kept until the replacement passes; update `routine_fixture_manifest.json` and `development_requirements.json`. The IV06 requirement is met later by the four-spectrum model after A6 (section 5). | The nightly no longer reports the scalar IV06 as a Routine PASS. |
| B5 | **Keep the evidence.** The nightly keeps each case's JSON record with its metric values (today only the status survives in the archive). | Metric values visible in the nightly archive. |

B0 is independent of everything else and unblocks the routine run of all
linked tests, not only these cases.

## 7. Decisions (accepted by the user, 2026-11-28)

1. **Test IDs.** FWE01–FWE09 in a new group `FWE` ("finite wave energy"). No
   existing ID is reused; RC stays the fixed-wave kernel's group.
2. **Statistics and tolerances.** 65,536 fixed-key paths, six standard errors
   against the deterministic value of the same discrete chain (the
   SINT22/SINT23 convention), Monte-Carlo on the coarsest mesh only, and the
   deterministic tolerances of sections 3.5 and 4.3.
3. **Convergence bands.** Derived analytically (A1.3, A2.6) and frozen before
   the first run. If the logarithmic singularity at `W = 0` prevents a clean
   order, a criterion from a truncation-error bound (error decreasing on every
   refinement, finest error below the bound) is written down beforehand.
4. **IV06.** The scalar implementation is retired as validation evidence: it
   moves from Routine to Extended and its result is labelled "retired scalar
   implementation, not IV06 evidence"; the code stays until its replacement
   passes. The IV06 requirement is met by the four-spectrum model after A6,
   with the same test meaning. Not yet implemented (B4).
5. **`CME` descriptor ID.** Renamed to `CME01`; `--test CME` (deprecated) and
   `--test cme-shock-evolution` still select it. Done 2026-11-28 (B0).
6. **After a typed Unresolved result (needed before A6).** For the first
   qualification the run stops with that error. Automatic particle splitting
   is a population-control action with its own lineage and weight rules and
   would come with its own tests.
