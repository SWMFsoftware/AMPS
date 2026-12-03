# Self-excited Alfvén turbulence validation plan

Written 2026-11-28. The plan records predeclared gates and the evidence
for completed phases. The user accepted its decisions on 2026-11-28 (section 7): the test
IDs FWE01–FWE09 in group `FWE`, the statistical convention with Monte-Carlo
sampling on the coarsest mesh only, convergence bands derived and frozen
before the first run, the retirement of the scalar IV06 implementation as
evidence, and the `CME01` rename (done the same day, section 6.3 B0).
Tolerances and sample counts are frozen before the first run and are never
relaxed because a run fails (srcSEP/AGENTS.md, "Required work sequence").
Production preflight keeps rejecting dependent scattering and local wave
evolution throughout this plan.

The plan covers the two tracks selected on 2026-11-28 and the extension
to independent legacy-model validation on 2026-12-01
([STATUS.md](../../STATUS.md#self-consistent-turbulence-decisions-2026-11-28)):

- **Track A, the four-spectrum production model.** Build the independent
  stopped benchmarks of the finite-wave-energy design and then the one-bin
  constrained jump kernel they are designed to test. Complete production
  qualification through the later Track A gates.
- **Track B, the legacy two-wave model.** Validate self-excitation and particle
  feedback independently for the integrated and wave-number-resolved forms.
  Record a verdict for each form. Retain CV10–CV12 as software regressions
  and scalar IV06 as an Extended diagnostic. Compare the qualified legacy
  and four-spectrum paths over their common physical domain (§§6.4–6.5).

## 1. Position in the development roadmap

| Roadmap document | Item | What this plan contributes |
|---|---|---|
| [development_requirements.json](../development_requirements.json) | **DEV11** "Retain, stabilize and validate self-consistent Alfvén turbulence" (partial / not-assessed) | Track A qualifies the four-spectrum production model. Track B verifies both legacy representations, tests their physical predictions independently, and qualifies their use in matched comparisons. |
| same | **CP05** "Verify native particle-wave exchange and persistent turbulence ownership" (partial / not-assessed) | Track A phases A1–A2 are the first two steps of the CP05 collision sequence (design section 9 (a), (b)). |
| same | **Q04** finite wave budgets (partially resolved 2026-11-28) | Track A implements the selected continuum-QLT treatment: feasible targets before hazards, `W=0` absorbing, typed Unresolved. |
| same | **CP04** wave-energy meaning and normalization | Track A reuses the adopted RC normalization (`2 mu0 W_B`, one-helicity `P_h`) and does not redefine it. |
| same | **CV10, CV11, CV12** (present-unassessed / not-assessed) | Track B audits them as the retained-model baseline. |
| same | **IV06** "Coupled self-generated turbulence feedback" (partial / incomplete) | Track B moves the scalar fixture to diagnostic use. The four-spectrum IV06-equivalent comes after Track A phase A6 (section 5). |
| [FINITE_WAVE_ENERGY_COLLISION_DESIGN.md](FINITE_WAVE_ENERGY_COLLISION_DESIGN.md) | Sections 2–4, 8, 9 (a)–(f), 10 | Track A phases A1 = section 9 (a), A2 = section 9 (b); A3–A6 list (c)–(f). |
| [WAVE_EVOLUTION_CONTRACT_REVIEW.md](WAVE_EVOLUTION_CONTRACT_REVIEW.md) | Independent qualification sequence, step 6 "Coupled particles" | Track A is the collision half of step 6; steps 1–5 are already covered at component level by WKB01–08 and MTG01–06. |
| [TURBULENCE_MODEL.md](../../TURBULENCE_MODEL.md) | Four-spectrum contract; retained two-branch model | Both tracks. |
| [INTEGRATION_ROADMAP_STANDALON.md](../../INTEGRATION_ROADMAP_STANDALON.md) | "Prescribed read-only turbulence remains the first integration target. Local wave evolution, feedback ... require their own completed contracts" | This plan is the route to that separate wave-feedback contract. It changes nothing in stages 0–21. |
| [STATUS.md](../../STATUS.md) | Self-consistent turbulence decisions, 2026-11-28 | Records the A1, A2 and scalar-IV06 evidence. |

Order of the work and its gates:

```text
A1 stopped references + normal-form harness (FWE01-FWE03)      PASS
 |  gate: FWE01-FWE03 PASS, strict + ASan/UBSan, native two-rank callbacks
A2 one-bin constrained jump kernel, no native publication (FWE04-FWE09) PASS
 |  gate: FWE04-FWE09 PASS; derived convergence orders met
A3 sharp two-bin interface, empty band and 90-degree gap        PASS (FWE10-FWE16)
A4 two branches sharing waves; weight convergence               (design 9 (d))
A5 material/WKB chronology; the section 5 continuum reference   (design 9 (e))
A6 one native transaction with atomic publication               (design 9 (f))
 |  then: WAVE_EVOLUTION step 6 qualification, CP05, the four-spectrum IV06

B0 restore the nightly run-tests step (stopped since 11-24 by the "CME" ID)
B1 record the gate-by-gate audit of CV10-CV12 and IV06 (section 6.2)
B2 make their checks able to fail where the model has the capability
B3 record the gate items the retained cases cannot verify
B4 IV06: move the scalar fixture to Extended diagnostic use
B5 keep per-case metric values in the nightly archive
B6 freeze the legacy equations, units, domain and independent references
B7 verify two-branch wave transport and state ownership
B8 verify particle-driven growth, damping and resonance selection
B9 verify particle energy exchange and coupled feedback
B10 verify linked execution, reproducibility and restart
B11 score independent physical benchmarks for each legacy representation
B12 compare qualified models on a common case (section 6.4)
```

A1–A3 have passed their controlled gates. The separate A3 plan records the
edge fixtures, pre-run bounds, and evidence. A4–A6 each need their own detailed
plan and approval before they start. [A3 plan](A3_TWO_BIN_INTERFACE_PLAN.md)

## 2. Conventions common to every new test

Both tracks follow the registry, provenance and independent-reference
requirements in srcSEP/AGENTS.md. The FWE IDs, stopped-process variables,
sample sizes and convergence conventions below specify the early Track A
tests. Section 6.5 defines the physical and statistical contracts for new
legacy cases.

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
- **Automatic regression (user decision 2026-12-02).** Every test a stage
  executes as evidence is added to the automatic testing before that stage
  closes, in the same change that adds the test. Deterministic source
  suites, source-level compiled mutations and native matrices on one and two
  MPI ranks run every night as steps of the srcSEP runner
  (`tools/sep_test_orchestrator.py`, runner `sep` in
  `utility/nightly/runners.json`), each with a reader whose declared catalog
  or matrix size rejects a missing case. Controls that need their own native
  builds (compiled production defects, an OpenMP build for worker layouts)
  and tests longer than the nightly slot run in the weekly long routine
  (`utility/nightly/runners.long.json`, or `MakefileTest/Table` blocks with
  `Tier=long`). Sizing pilots without a frozen pass criterion stay manual
  until their criterion is frozen; they are then added like any other test.
  A stage review checks this placement. The current placement of the Track A
  and B tests is listed in [the test guide](../../test/README.md#nightly-and-weekly-placement-of-the-track-a-and-b-tests).

## 3. Phase A1: stopped references and the normal-form harness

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

Here `A0` is in kg/m, the phase Jacobian `J` in kg² m/s,
the anchored scale `s` in m/kg, and the speed density `J/W` in kg s/m.
Their product in the Green integral is in plasma-frame seconds.

The user approved the controlled RC/FCT fixture for FWE03 and FWE05–FWE07.
The reference uses the following declared SI inputs from
`sep_resonant_collision_validation.cpp` and
`sep_frozen_collision_transaction_validation.cpp`:

| Input | Value |
|---|---:|
| Proton mass | `1.67262192369e-27 kg` |
| Proton charge | `+1.602176634e-19 C` |
| Speed of light | `299792458 m/s` |
| Fixture permeability | `1.256637062e-6 H/m` |
| Mean magnetic field | `5e-9 T` |
| Along-B Alfvén speed `u` | `4e5 m/s` |
| Cell volume | `1e6 m^3` |
| Plasma-frame orbit-source speed and pitch cosine | `2e7 m/s`, `0.4` |
| Statistical weight `w` | `1e6` represented protons |

Construct the orbit from the source speed and pitch with the exact Lorentz
transformation: `p_parallel' = Gamma (p_parallel - u E/c^2)`,
`p_perp' = p_perp`. Use its `p'` and `E'` at the declared test starting
pitch `zeta0=1/2`. Set `W0=a(r-zeta0)` and use the positive-pitch proton
resonance on the along-B branch (right polarization in the RC convention).
The independent reference uses these constants and its own transformation.

Anchor the scale at `s(l)=0`. For the upper part of the Green integral, use
the stable ratio `[s(r)-s(y)]/(r-y)`, with its analytic endpoint limit
`s'(r)`. The full endpoint integrand is `P_r s'(r) J(r)/a`. Both methods
split the integration at `zeta0`, where the Green function changes form.

The candidate kernel that uses these coefficients is built in A2; A1 builds
and checks only the references.

### 3.3.1 Frozen FWE01 time-error bounds

On the uniform mesh `W_i=i h`, write `T_i` for the discrete mean exit
time. Its backward equation is
`T_(i+1)-2 T_i+T_(i-1)=-h/(q i)`, with both boundary times zero.
Summation of first differences gives the independent discrete result
`T_i=(i h/q)(H_N-H_i)`, where `H_n=sum_(k=1)^n 1/k`. At `i=N/4`,
the harmonic tail is the right-endpoint sum of `1/x` from `i` to `N`.
Its difference from the integral is half the endpoint difference
`(1/i-1/N)/2` minus the composite trapezoid error. On each unit cell
`[j-1,j]`, bound that error by the minimum and maximum of
`(1/x)''/12 = 1/(6 x^3)`. Replacing these sums with the integral gives
`(1/i^2-1/N^2)/12` with error at most `(i^-3-N^-3)/6`. Therefore the
declared SI fixture satisfies

```text
abs((T_exact - T_i)/(1 s) - [3/(8 N) - 5/(16 N^2)]) <= 21/(8 N^3).
```

The leading time error is first order. Applying the bound separately to
successive errors and rounding the order intervals outward gives these
frozen gates. No sampled or candidate solver output enters their derivation.

| Metric | Acceptance |
|---|---:|
| Order from 64 to 128 intervals | `[0.9873, 0.9937]` |
| Order from 128 to 256 intervals | `[0.9944, 0.9961]` |
| Absolute error at 256 intervals | `<= 1.461e-3 s` |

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
  - discrete mean exit time agrees with the harmonic-tail formula to
    `1e-12` relative error and satisfies both frozen order intervals, the
    finest error bound, and strict decrease on every refinement;
  - no path leaves `[0, M]`; every path ends on an endpoint.
  - a positive mark probability outside the keyed RNG grid or a positive
    cut that cannot reduce the stored residual hazard returns
    `UnresolvedCoefficient` with the clock, node, and RNG unchanged.
- Seeds: `TestSeed(default, FWE01 purpose)`; one stream per path.
- Failure modes caught: a wrong rate normalization, a missing absorbing mass at
  `W = 0`, a hidden reflection, a clock that draws marks before the hazard
  expires.

**FWE02 — wrong-drift negative control.**
- Purpose: show that FWE01's criteria reject the total-derivative generator
  of design section 2.2, which conserves energy as well as the correct one.
- Procedure: FWE01 harness with the 3.2 wrong-drift rates on the same meshes.
- PASS condition: the wrong generator **fails** FWE01's discrete hit-probability
  criterion on every mesh, and its hit probability moves away from `3/4` on
  refinement. The extrapolated interior drift at `W = 0` must recover the
  prescribed positive `q` within `1e-12` relative. Reconstruct the drift as
  `b(W_i) = h (q_plus - q_minus)` and use `b(0) = 2 b(h) - b(2h)`.
  The stopped endpoint still has zero outgoing rates. The per-jump energy
  ledger closes.
- This test passes when the control is detected; if the wrong generator passes
  FWE01, FWE02 fails.

**FWE03 — independent one-bin references.**
- Purpose: the section 3.3 references are correct and independent before any
  kernel is compared with them.
- Metrics and acceptance:
  - closed-form `s(zeta)` vs quadrature of `1/(J d)` at 33 points of `[l, r]`:
    exact zero at `l` and relative difference ≤ `1e-13` at the other points;
  - `P_r` from `s` vs `ln(5/4)/ln(15/7)`: ≤ `1e-14` relative;
  - `T(zeta0)` from the two quadratures: relative difference ≤ `1e-12`, each
    within its own error estimate;
  - each quadrature agrees to `1e-12` relative with the independent backward
    ODE result `1745.403390544173638879546124128338868024 s`. Recompute
    this result with `python3 -B srcSEP/validation/physics/recompute_fwe03_exit_time.py`
    using `mpmath`. The script solves `((J d) T')' = -J/W` via one analytic
    integral and numerical integration of the first-order equation. This
    checks the time normalization shared by the two Green quadratures;
  - accessibility: the integrand `G J/W` is bounded on `[l, r)` and its limit
    at `r` is finite (A1.4);
  - independence: the reference sources do not include or link RC/FCT/kernel
    code (checked by the runner's compile line, as the WN routing checks are).

### 3.6 Exit gate of A1

FWE01–FWE03 PASS in strict and ASan/UBSan builds and as native callbacks on one
and two ranks; the A1.3 derivation is recorded; STATUS.md lists the build, the
commands and the results. A1 qualifies the harness and the references only.

**Result.** All three cases passed each source and linked gate. FWE01
observed orders were `0.990521695534` and `0.995281537627` with a finest
time error of `0.001460075502 s`. FWE03 obtained
`P_r=0.292785493578126589` and `T=1745.403390544174 s`. The linked
one- and two-rank callbacks emitted byte-identical CSVs.
[Commands and evidence](../../STATUS.md#finite-wave-energy-verification-and-scalar-iv06-disposition)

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
   Under constant `Q` retain the optical depth and time at the start of that
   rate interval, together with its absolute event deadline. An outer cut
   advances the current time only. At a change of rate, evaluate the residual
   from the old anchor before setting the new deadline. This gives a canonical
   floating-point event time across cuts of the same rate interval.
5. **Transfer.** The represented-particle increments are
   `Delta K_rep = w A Delta zeta` and `Delta P_parallel,rep = w Gamma p' Delta zeta`.
   The magnetic increment is `Delta W = -Delta K_rep/2`, so
   `Delta K_rep + 2 Delta W = 0` and
   `Delta P_parallel,rep + 2 Delta W/u = 0` (canonical pseudomomentum,
   design section 7). The new particle momenta come from `ToPlasmaFrame(orbit,
   zeta_new)`; the energy actually encoded in the stored momenta is evaluated
   independently and its difference from the canonical increment is reported
   as roundoff, as FCT does. In the frozen one-orbit problem, retain the
   affine energy anchor `W_anchor-a(zeta-zeta_anchor)` and round each proposed
   bin to its binary64 representation. Audit the difference of the actual
   binary64 bin values and independently encoded particle momenta. Perform
   this feasibility audit before any event selection.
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

### 4.2.1 Frozen A2.6 convergence bounds for the stopped fixture

The three specified meshes place both stopping points and the initial pitch
on nodes. In exact arithmetic the last jump to depletion has length `h`
since `W=a(r-zeta)`. All interior nodes therefore use the symmetric step
lengths. On this fixture `D>0` and `abs(h b_fixed/(2 D))<1` on every
interior node, so the prospective step-halving policy is inactive. Other
depletion geometries are checked in FWE08.

Let `beta=b_fixed/D=(log(J d))'` and write `q_i+/-` for the declared
rates. The backward hit equation gives an exact discrete scale:

```text
q_i+/- = D_i/h^2 (1 +/- h beta_i/2)
s_0,h = 0,  delta s_0,h = h
delta s_i,h = delta s_(i-1),h * q_i-/q_i+
s_(i+1),h = s_i,h + delta s_i,h
P_i,h = s_i,h / s_N,h
T_i,h = sum_(j=1)^(N-1) G_h(i,j) / (q_j+ delta s_j,h)
G_h(i,j) = s_min(i,j),h (s_N,h - s_max(i,j),h)/s_N,h .
```

The time formula is the discrete Green inverse with zero endpoint times.
Expanding `log(q_i-/q_i+)=-h beta_i+O(h^3)` shows that the discrete edge
scale is proportional to `h s'(zeta_i+h/2)` with uniform relative
`O(h^2)` error after accumulation. Its cumulative scale therefore gives
second-order hit probability. The rate-scale product satisfies
`1/(q_i+ delta s_i,h) = h/(D_i s'(zeta_i)) [1+O(h^2)]` with consistent
scale normalization. The Green factor cancels the pole of `1/W` at the
depletion endpoint. The remaining interior quadrature omits half the
right-endpoint contribution, so
`T_h = T - h P_r s'(r) J(r)/(2a) + O(h^2)`. The left endpoint integrand
vanishes. Exit-time error is first order.

Evaluate these exact discrete formulas independently of the candidate code,
with the section 3.3 analytic scale and high-precision Green quadrature.
Using 70 decimal digits gives the following pre-run values and the outward
acceptance bounds. The cases must report both successive refinement orders
and decreasing error.

| Metric | Independent values for the proposed resolution sequence | Frozen acceptance |
|---|---|---|
| Hit probability order | `1.9851167354`, `1.9962970028` | both in `[1.980, 2.010]` |
| Exit-time order | `0.9847438408`, `0.9924615506` | both in `[0.980, 1.000]` |
| Finest hit-probability absolute error | `1.5694434733e-7` | `<= 1.60e-7` |
| Finest exit-time absolute error | `13.598097334 s` | `<= 13.61 s` |

The deterministic hit errors on the first two meshes are
`2.4789663902e-6` and `6.2616812537e-7`. Use `2.50e-6`, `6.40e-7`,
and `1.60e-7` as the respective absolute error bounds when checking each
mesh individually in FWE05 and rejecting the negative control in FWE07.

### 4.3 Test specifications

**FWE04 — per-event identities and feasibility.** Over 65,536 events from
a spread of states including nonunit weights, explicitly check
`|Delta K_rep + 2 Delta W|` against a declared operand-based roundoff bound.
Check canonical pseudomomentum against its own operand-based bound, and
recompute the represented increments from the actual stored momenta and bin.
A deliberately double-weighted debit must fail. The kernel's pre-draw audit
also rejects a doubled stored debit and a doubled exchange-wire debit in
separate controls on a positive bin. Every accepted state has
`W >= 0`, both rates are nonnegative, and the encoded-momentum energy agrees
with the canonical increment within its stated rounding bound. A nonzero
transfer that disappears at storage precision is Unresolved.

**FWE05 — hit probability with the real coefficients.** Section 3.3
problem; meshes `h = 1/64, 1/128, 1/256` on `[l, r]`; deterministic discrete
`P_r,h` on each, and 65,536 keyed paths on the coarsest mesh `h = 1/64`.
The A1 sampler draws those paths from A2's rate table. FWE09 verifies the
A2 event clock and restart path.
Acceptance: Monte-Carlo within 6 binomial standard errors of `P_r,h` on that
mesh; `P_r,h` converges to
`0.2927854935781266...` with the A2.6 order; the finest error ≤ the A2.6 bound.

**FWE06 — exit time and normalization.** On the same meshes, compare the
deterministic mean exit time with the FWE03 `T(zeta0)` using the A2.6 bounds.
The A1 Monte-Carlo sampler uses the A2 rate table and must agree with the
discrete exit time within six sample standard errors on the coarsest mesh.
At every interior node, compare the absolute rates in plasma time with
`q_plus/minus = (D/h^2) (1 +/- h b/(2D))` to within `128` binary64 epsilons
relative. Use `D = W (1-zeta^2) nu_RC/(2 Gamma^2 W_ref)` from the fixed-wave
RC frequency and `b/D = -2 zeta/(1-zeta^2) - 1/zeta` from the scale law.
This also detects a common time factor that leaves hit probabilities intact.

**FWE07 — wrong drift with the real coefficients.** The kernel run
with `b_total = b_fixed - a d` (design section 2.2), which adds an extra `1/W`
to the scale derivative. PASS when FWE05's criteria reject it on every mesh;
its energy ledger is balanced and recorded.

**FWE08 — depletion and typed failures.** `W = 0` gives zero rates,
no event and no random draw. A finite cut advances time without consuming
hazard or randomness for both unarmed and armed clocks. A depletion target
lands on `W = 0` exactly. On both branches, verify the first and second rate
moments at depletion offsets `h/4`, `h/2`, and `3h/4`. Infeasible or
unresolvable steps return Unresolved with the stream state and
all inputs unchanged; non-finite input, zero or negative weight, a pitch
outside the connected support, a zero-power gap and a helicity or bin
mismatch return explicit failures.

**FWE09 — reproducibility of the event clock.** A fixed seed gives
byte-identical paths; cutting a path at arbitrary times (outer steps, saving
and restoring the stream and residual optical depth) gives the identical path;
evaluating particles in a different order gives identical per-particle paths.
A violated path or checkpoint invariant returns FAIL with particle and event
context. Fixture setup and report I/O failures return ERROR.

### 4.4 Exit gate of A2

FWE04–FWE09 PASS (strict, ASan/UBSan, native one and two ranks) with the A2.6
orders frozen in advance. This verifies the one-bin constrained kernel against
independent references. A3–A6 cover interfaces between bins, shared waves,
weight convergence, material/WKB coupling, and native publication.

All six cases passed each source and linked gate. The finest
hit-probability and exit-time errors were `1.56944e-7` and `13.59810 s`,
with observed orders within the frozen A2.6 bounds. FWE04 audited all
65,536 accepted transfers and rejected the doubled debit. FWE08 passed
all 28 checks after the review additions. FWE09 reproduced 1,624 events
across 4,872 cut/restore operations. [Commands and evidence](../../STATUS.md#a1-and-a2-review-fixes)

## 5. Later phases of Track A (outline, each needs its own plan)

| Phase | Design section | Content | Entry condition |
|---|---|---|---|
| A3 | 4 items 2–3; 8 rows "Two nonempty bins", "Empty band and 90-degree gap"; 9 (c) | Weak transmission across populated k edges on both pitch signs, independent stopped references, and zero flux through disconnected support. Controlled suite FWE10–FWE16. [A3 plan](A3_TWO_BIN_INTERFACE_PLAN.md) | A2 gate. |
| A4 | 4 item 4; 6; 8 rows "Two branches sharing waves", "Finite weight sequence"; 9 (d) | Both branches in one phase space, re-rating every particle that shares a changed bin, the exact small master-equation reference; weight convergence `sum w^2 -> 0` at fixed physical density. | A3 gate. |
| A5 | 5; 6; 9 (e) | The phase-population finite-volume system (Option B) as the independent continuum reference; chronology with material transport, WKB work and boundary supply; outer-splitting convergence. | A4 gate. |
| A6 | 7; 9 (f) | One native transaction staging particle phase, RNG and clock state, the four-spectrum owner, geometry identities and external ledgers before an atomic publication. The initial qualification run stops on Unresolved per decision 7.6. [Detailed A6 draft](A6_NATIVE_TRANSACTION_PLAN.md) | A5 gate and native admission of the Stage 12 SWCME1D `SHOCK_ONLY` background. |

After A6: the coupled step 6 of the WAVE_EVOLUTION qualification sequence on
the Stage 12 profile, the CP05 native exchange gates, and an IV06-equivalent
for the four-spectrum model (early growth rate against the derived linear rate,
power localized to resolved resonant bins and helicities, two-way coupling
reducing streaming against a one-way control, total-energy gate), which needs
its own approved ID.

## 6. Track B: validation of the legacy two-wave model

The 2026-11-28 baseline covers software regression and a paired comparison.
The 2026-12-01 extension adds validation of each legacy representation in
its own right. B0–B5 retain their original meanings. B6–B11 can proceed
independently of A4–A6 using the legacy owners and managers. B12 needs
both models qualified for the quantities and domain being compared.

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
- The exchange operator exercised by these fixtures is a
  limited addition `max(request, -E)` to the integrated energies
  (`sep_turbulence_core.cpp:154-182, 818-829`), followed by a shape-preserving
  rescale of a spectral state (`MatchSpectrumBranchToIntegrated`, lines
  71-90). This operator applies an input transfer. The separate legacy
  wave-number-resolved `WaveParticleCouplingManager` in
  `turbulence_wave_number_resolved/turbulence_wave_number_resolved.cpp`
  uses per-bin streaming inputs and redistributes energy to resonant
  particles. The scalar IV06 fixture calls the input-transfer operator.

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
| CV11 | Correct resonant-bin mapping | the active bin is an input to the tested source application | missing in the tested path |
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
| B3 | **Record what the existing cases leave open.** CV11 resonant-bin mapping and rate calculation, and IV06 localization and particle kinetic-energy transfer, remain unverified by these fixtures. Maintain the cases as software regressions with their scope recorded. | Status text identifies each open original gate and the path exercised. |
| B4 | **IV06** (decision 7.4, accepted). Retire the scalar implementation as validation evidence: Routine to Extended, result labelled "retired scalar implementation, not IV06 evidence", code kept until the replacement passes; update `routine_fixture_manifest.json` and `development_requirements.json`. The IV06 requirement is met later by the four-spectrum model after A6 (section 5). | The nightly no longer reports the scalar IV06 as a Routine PASS. |
| B5 | **Keep the evidence.** The nightly keeps each case's JSON record with its metric values (today only the status survives in the archive). | Metric values visible in the nightly archive. |

B0 is independent of everything else and unblocks the routine run of all
linked tests, not only these cases.

### 6.4 Paired comparison contract

- Run the actual legacy particle-wave path for the chosen representation
  and the corresponding four-spectrum path in explicitly configured,
  isolated runs. Record the source revision, model and representation, input
  snapshots, numerical controls, and signed energy ledgers for both.
- Before comparing, establish the common domain and audit the energy and
  variance normalization, field-aligned branch signs, frames, spectral
  support, and boundary/source terms. Use matched backgrounds and initial
  particle distributions wherever both paths support them. Report differences
  in closure, limiters, and accessible resonance support with the results.
- Candidate common outputs are branch energy, growth history, particle
  streaming, and actual particle-wave energy exchange. With compatible bin
  edges and audited units, sum the new left and right helicity energies
  within each propagation branch for comparison to legacy spectral bins.
  The integrated legacy representation supports comparison of branch totals.
- User review is pending for the first legacy representation, matched test
  problem, metrics, and the interpretation of agreement. Freeze those
  choices before comparing results. The independent analytical, numerical,
  conservation, and native gates in Track A control production qualification.

The [B12 implementation plan](B12_PAIRED_MODEL_COMPARISON_PLAN.md) proposes
the stationary B11 shell, first against resolved legacy storage, then against
integrated storage. It specifies how to admit the same native background,
align the physical band, project the four magnetic arrays and distinguish a
predicted closure difference from an implementation error. Each pairing has
its own predecessor and sign-off record.

### 6.5 Independent legacy validation and exit gates

**Scope and status.** B6 closed for both legacy representations on
2026-12-02. B7 and B8 have combined-tree test evidence for their
controlled domains. The owner signed off the controlled B9 implementation
on 2026-12-02. Its coupled feedback gate remains open for both
representations. B10–B12 follow their declared dependencies.
Report integrated and wave-number-resolved
results separately. Integrated mode evolves two
cell energies and can be scored on branch totals. Spectral mode evolves
two arrays of bin energies and must also reproduce the location and size
of the transfers in individual bins. A passing CV case or a passing
four-spectrum case supplies only the evidence its fixture actually measures.

The [B6 implementation plan](B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md) specifies
the native ownership trace, SI derivation, independent reference fixtures
and separate closure decisions for the two legacy representations.
[Signed B6 closure record](B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#11-closure-decision-2026-12-02)

**Parallel implementation from B6.** Each work package has its own reference,
native fixtures, runner and representation-specific exit criteria.

| Package | Can run against B6 alone by | Output for B9 |
|---|---|---|
| [B7 transport and ownership plan](B7_LEGACY_WAVE_TRANSPORT_PLAN.md) | Turn particle coupling off. Prescribe cell-integrated wave profiles and advance the native transport owner. | Verified grid/projection, signed face fluxes, boundary overwrites and owner readback. |
| [B8 particle-driven rates plan](B8_LEGACY_PARTICLE_RATES_PLAN.md) | Turn spatial wave transport off. Seed exact physical bin energies, collect real mover intervals and execute the signed source-only stage. | Admitted distribution, dimensional branch/bin rates, exposure and requested magnetic joules. |

Start each implementation on the signed B6 tree and run its focused tests
there. Each branch can add its own build target and registry descriptors.
Keep the standalone qualification records. On integration, retain both
sets of build and registry entries and regenerate the Routine manifest
digest from the combined catalog. Rerun the B6, B7 and B8 suites on that
combined revision, using the same freshly built executable for the linked
runs. Require those results before recording either closure. Each reference
uses its own inputs and the approved B6 contract. B9 needs the passing B7
and B8 verdicts for the representation it consumes.

The [B9 implementation plan](B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md)
specifies the finite particle–wave payment, wave-frame resonant scattering
and per-bin work attribution, atomic native publication, and bounded
coupled feedback experiment. It records the combined B7 and B8 evidence,
the approved implementation scope, and the remaining feedback criteria.

The [B10 workflow and restart plan](B10_LEGACY_WORKFLOW_RESTART_PLAN.md)
specifies the committed host-step boundary, the B9 particle and wave state
to persist, and the continuous, save-and-continue and fresh-resume tests
for both legacy representations. The project owner approved the six design
decisions and the save-and-continue test on 2026-12-02. The nightly MPI
restart and weekly controls passed for integrated and resolved storage
on the fixed stationary deck. Formal closure awaits B9's powered
feedback comparison and refusal-probability bound.

The [B11 physical benchmark plan](B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md)
specifies the host-time kinetic reference, the native source, frozen-wave
and exchange-off controls, and the coupled feedback comparison. It gives
separate entry and closure criteria for integrated and resolved storage.
The plan identifies the owner decisions for the B9/B11 powered experiment
and the B7 cascade handoff. Each source, nightly and weekly test group is
registered when its evidence is added.

**B6 — Freeze the legacy physics before scoring.** Trace a native particle's
signed path and statistical weight through the mover queue, reduction, growth
calculation, particle redistribution and next-step scattering read. Record
the selected mover, source and representation, field-line orientation relative
to **B**, frame and clock, species, bin centers and edges, volume, boundaries,
rate units, and the physical meaning of the stored joules. Trace the actual
call from `amps_time_step()` through `Turbulence::PICAdapter::Advance` and
both `WaveParticleCouplingManager` implementations. Use a controlled native
run with the intended owner and the supported fixed spectral grid. Check the
normal production preflight and the guard against writing a four-spectrum
owner as separate controls. [Host advance](../../main_lib.cpp) ·
[PIC adapter](../../turbulence_production_adapter.cpp) ·
[Mover queue](../../transport_common.cpp) · [Energy definition](../../TURBULENCE_MODEL.md)

Three questions require a derivation or a documented physical decision at B6.

| Quantity | What to resolve and how to expose an error |
|---|---|
| Resonance and branch sign | Pitch-resolved streaming deposits at `k = abs(Omega)/(gamma_rel abs(v_parallel - sigma v_A))`. Spectral redistribution selects recipients using `abs(Omega)/abs(v_parallel)` and a pitch-sign filter. Construct one orbit for which both expressions land well inside the same bin and another for which they land in different bins. Freeze the intended approximation, its domain and the expected donor and recipient IDs. Exercise band edges, out-of-band particles and reversed field orientation. A disagreement inside the claimed domain fails the gate. |
| Growth-rate measure | The pitch-resolved legacy source fixes the sign of each branch irrespective of anisotropy. The integrated sum `Gamma_sigma = Delta ln k * sum_j(k_j G_sigma,j)` cancels the bin factor for unclipped deposits and carries no wave-energy weights. Derive the SI rate and branch measure from the reviewed closure. Test a wave-frame isotropic null, opposite anisotropies on the same branch, an off-resonance spectrum and separate time, volume, count-weight and bin-width effects. Compare the two representations where the reviewed closure admits a common prediction. |
| Magnetic and particle energy | The documented linear Alfvén convention makes total wave energy twice the magnetic energy. Both managers request a particle transfer of `-Delta E_stored`. Trace the initializer, native datum, particle write and any other energy account. For magnetic storage in a closed, fixed plasma parcel, require `Delta K_particles + 2 sum Delta E_B = 0` within an operand-derived bound. If a different stored quantity or a background work term is intended, document and justify it before scoring. A numerical balance using an inconsistent energy definition fails. |

These are executable-path observations. Build reference values from the
reviewed physics and independently encoded particle/field inputs. A missing
law, source normalization or domain bound keeps its gate open. [Integrated manager and deposition](../../wave_particle_coupling_kolmogorov.cpp) · [Spectral manager and redistribution](../../turbulence_wave_number_resolved/turbulence_wave_number_resolved.cpp)

**Proposed first fixture for B7–B9.** Use a straight, fixed tube with
uniform field and plasma, initialized protons, and an interior measurement
cell. Select `--turbulence-model integrated` with the self-consistent
integrated source, or `--turbulence-model wave-number-resolved` with the
self-consistent spectral source. Run these in separate processes. Isolate
local exchange from shock injection, reflection, cascade and transport
through the measurement faces. Measure the boundary work if the selected
native path enforces a reservoir. Freeze a pitch-resolved mover, both
streaming directions, nonzero wave seeds, and weak transfers for the
linear case. Fix the domain, closure, numerical inputs and acceptance
bounds at review before this proposal becomes a scoring deck.

**B7–B12 — Experiments and dependencies.**

| Package | Fixture, oracle and required evidence |
|---|---|
| **B7. Wave transport and ownership** (B6) | With zero plasma velocity, initialize unequal branch energies in a straight uniform tube. Advect compact profiles at the signed characteristic speeds against independent cell averages. Test the variable-speed/area case against its own flux reference. Check boundary fluxes, positivity, limiter counts and spatial/time refinement. Resolve the shared core's edge-based projection against the full-width centered storage grid. Score empty storage initialization, zero-branch refill and specified incoming boundaries per bin. Read native owner energies and derived densities in both representations. Verify the retained reflection and cascade operators against their isolated exchange and dissipation budgets. Cascade physics and the difference between integrated and resolved prescriptions go to B11. [B7 plan](B7_LEGACY_WAVE_TRANSPORT_PLAN.md) |
| **B8. Particle-driven rates** (B6) | Deposit known weighted particle paths through the actual queue, including opposite pitch signs, unequal weights, a segment crossing and an empty bin. Independently predict each affected segment, branch, bin and signed rate, including exact zero contributions. In the small-signal regime, compare frozen-rate energy histories to `E(t)=E(0) exp(2 Gamma t)` with `Gamma` derived independently from particles. Cover growth and damping wherever predicted by the reviewed closure. Also compare the initial measured slope before feedback modifies the distribution. A rate injected directly into the wave update can verify the integrator only. |
| **B9. Closed-cell exchange and feedback** (B7–B8) | Use a positive seeded wave field, finite particle population and a window free of external work, or measure every boundary/source term. Decode native pre/post particle kinetic energies and compute `sum_i w_i [K_i(after)-K_i(before)]` in the declared frame. Compare with independently decoded wave changes, by branch and, for spectral mode, by bin and eligible particle set. Exercise empty recipients, a capacity-limited withdrawal and a second step with zero new deposition. Check floors, rejected transfer, nonnegative energy and absence of repeated debits. Compare two-way evolution with a frozen-wave one-way control that retains scattering and with an exchange-off control. Score streaming and branch energy versus the independent prediction over the frozen window. |
| **B10. Linked workflow and persistence** (B7–B9) | Select each legacy representation through the native configuration and advance the actual host step in an isolated controlled process. Confirm that the mover reads the evolved owner on the next step, that reduction applies each contribution once, and that per-rank counters and ledgers reconcile. Compare one- and two-rank runs and supported worker layouts. Restart a fresh process at a committed step and compare against uninterrupted evolution, including spectra or branch totals, particles, stochastic state, clocks and pending contributions where applicable. Record scope separately for each tested mover and host. |
| **B11. Independent physical benchmark** (B6–B10) | For each representation freeze a benchmark applicable to its closure, for example a weak-growth streaming distribution with an independently derived linear growth rate and a resolved onset of feedback against an independent kinetic reference. Document the reference equations or external source, validity regime, inputs and uncertainties. Score early-time growth/damping, branch asymmetry, subsequent streaming and particle energy exchange with the appropriate temporal and spectral resolution. Report which observables are supported. A claim of agreement with heliospheric observations additionally requires identified data, provenance, geometry, response, uncertainty and a held-out comparison under the [external validation requirements](../EXTERNAL_VALIDATION_REQUIREMENTS.md). |
| **B12. Paired comparison** (B11 and corresponding Track A native gates) | Run the §6.4 common case with separate owners and the same physical inputs. Match branch signs, spectral support and time/space sampling. Compare the legacy spectral bins with the sum of the corresponding four-spectrum helicities after conservative bin alignment. Compare integrated branch totals with the sum over common support under the reviewed integrated closure. Record predicted differences between closures and numerical/statistical uncertainties before interpreting residuals. Report paired agreement separately from each independent B11 verdict. |

**Acceptance and closure.** Before a scored run, archive the reviewed
closure, independent reference and input hashes, named observables, units,
exact-zero rules, tolerances and seed/replica policy. Derive deterministic
bounds from quadrature, arithmetic and discretization, and statistical
bounds from the declared sampling design. Preserve the original CV10–CV12
thresholds wherever those observables are scored. Refine time and space
separately on at least three resolutions for convergence claims, and vary
particle count at fixed represented density. Test the native spectral grid
at its supported bin count. A claim of convergence in bin width needs a
separately supported sequence of physical grids.
Freeze the expected order or truncation bound and resolve reference error
below the comparison budget. Keep small deterministic and linked smoke cases
in Routine. Measure runtime before assigning convergence and ensemble cases
to the weekly/Extended suite.

Plant defects that swap branches, shift a spectral bin, count a particle
weight twice, omit the magnetic-to-total energy conversion, or replay a
consumed source after restart. Each compiled variant must fail its named
observable. Preserve command, revision, build, layout, seed, native readback,
raw time histories, per-case metrics and failing controls. Assign new test
IDs through the registry review. CV10–CV12 and retired scalar IV06 keep
their existing IDs and evidence scope. Record PASS/FAIL for evaluated
criteria, ERROR for a broken run or report, and SKIP with the missing
prerequisite for an unavailable case. Each required gate needs passing
evidence to close the corresponding representation. Record the independent
legacy verdict after B11 and the paired verdict after B12.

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
   with the same test meaning. The B4 registries and reporting are implemented.
   The linked scalar case passed through its explicit diagnostic workflow.
5. **`CME` descriptor ID.** Renamed to `CME01`; `--test CME` (deprecated) and
   `--test cme-shock-evolution` still select it. Done 2026-11-28 (B0).
6. **After a typed Unresolved result (needed before A6).** For the first
   qualification the run stops with that error. Automatic particle splitting
   is a population-control action with its own lineage and weight rules and
   would come with its own tests.

### Later user direction

7. **Maintain two self-excited models.** Qualify the four-spectrum model for
   production and maintain the legacy two-branch model for cross-model
   validation and software regression. Section 6.4 records the comparison
   work. The legacy model's maintenance continues independently of the
   scalar IV06 fixture's status. Production preflight still rejects local
   evolution and particle-wave exchange pending the native closure gate.

8. **Validate the legacy two-wave model independently (2026-12-01).**
   Apply §6.5 to both integrated and wave-number-resolved representations,
   alongside the four-spectrum production track. The legacy qualification
   is for its reviewed physical domain and cross-model use.

9. **Close B6 for both representations (2026-12-02).** The user signed
   off on the bounded physics contract, Q04 exchange oracle, independent
   reference and native evidence, and downstream handoffs and benchmark.
   Record the independent physical verdict at B11 and the matched model
   comparison at B12. [Signed B6 closure record](B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#11-closure-decision-2026-12-02)
