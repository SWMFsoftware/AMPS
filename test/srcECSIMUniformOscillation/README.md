# GCV-03a (provisional) — ECSIM `ProcessCell` charge/mass units: uniform magnetized two-species oscillation

**Status of this document:** test specification.  The acceptance criteria in section 7 were
written before the first execution of the AMPS executables and are frozen.  The ID `GCV-03a`
is provisional; it is not registered in `MakefileTest/Table` or in any `src/test` registry.

## 1. Purpose

Show, with the unmodified production ECSIM step, whether the non-AVX
`PIC::FieldSolver::Electromagnetic::ECSIM::ProcessCell` (`src/pic/pic_field_solver_ecsim.cpp`)
builds the implicit current `Ĵ = Σ q α v W / V` and the mass matrix
`M = Σ (q² Δt / 2m) α W_i W_j / V` with charge and mass in units that are consistent

* with the Lapenta2017 mover (`PIC::Mover::Lapenta2017`, `src/pic/pic_mover_boris.cpp:870-1075`),
  i.e. that the rotation `α` used for the field solve is the one used by the mover, and
* with the Gaussian ECSIM field equations (`4π`, `c`, `E_conv`, `B_conv`) solved by
  `ECSIM::TimeStep`,

in both `_PIC_FIELD_SOLVER_INPUT_UNIT_` modes (`NORM` and `SI`).  The test discriminates the
pristine source (SI mode uses raw SI `q[C]`, `m[kg]` inside `ProcessCell`) from the patched source
(`q·charge_conv`, `m·mass_conv`).

What the test does **not** cover: any term that vanishes for uniform fields (curl B, curl curl E,
spatial structure of `M`, interpolation/deposition shape errors, the divergence correction, GC
species, AVX kernels).  See section 11.

## 2. Production capability, entry points, configuration

| item | value |
|---|---|
| capability | ECSIM implicit field solve + Lapenta2017 full-orbit mover, periodic box |
| time-step entry point | `PIC::TimeStep()` → `PIC::TimeStepInternal::ExecutionTrackFieldSolverECSIM` (`src/pic/pic_time_step.cpp:519-674`) |
| field solve | `ECSIM::TimeStep` (`pic_field_solver_ecsim.cpp:6674-6787`): RHS `UpdateRhs` (`src/pic/ecsim/update_rhs.cpp`, stencils `src/pic/ecsim/get_stencil.cpp`), GMRES (`srcInterface/LinearSystemCornerNode.h:3275`, `share/Library/src/linear_solver_wrapper.f90`), `UpdateB`, `UpdateE` |
| mover | `PIC::Mover::MoveParticles` → `PIC::Mover::Lapenta2017` (E at `OffsetE_HalfTimeStep` = E^{n+θ}, B at `PrevBOffset` = B^n, `src/pic/pic_mover.cpp:553-640`) |
| deposition | `ECSIM::UpdateJMassMatrix` → non-AVX `ECSIM::ProcessCell` (`pic_field_solver_ecsim.cpp:1949-2639`) |
| compile-time config | `input/test/ecsim-uniform-oscillation-{norm,si}.input`: ECSIM, `_PIC_ECSIM_MODE_NEW_` (default), `_PIC_STENCIL_NUMBER_` 81 (default), center-based B (default), `_AVX_INSTRUCTIONS_USAGE_MODE__OFF_` (default, `src/general/global.h:24`), periodic BC, `BlockCells=4,4,4`, `GhostCells=1,1,1`, `MoverIntegratorMode=Lapenta2017`, `ForceRepeatableSimulationPath=on`, sampling off, emergency load rebalancing off. The two files differ only in `_PIC_FIELD_SOLVER_INPUT_UNIT_`. |
| run-time config | `gcv03a_params_{norm,si}.txt` (read by the driver **and** the oracle) |
| test-only settings | `PIC::CPLR::FLUID::EFieldTol`, `EFieldIter` are set by the driver from the parameter file (production defaults `src/pic/pic_fluid.cpp:48-49` untouched) |

The driver (`main.cpp`) only initializes the state (mesh, B0, E=0, particles) and reads the state
after each `PIC::TimeStep()`; it contains no force law, deposition, field update or push.

## 3. Reduction of the production step to an ODE map (verified against the code)

Per call of `PIC::TimeStep()` (ECSIM track, `pic_time_step.cpp:519-674`):

1. periodic particle/ghost-block exchange;
2. `ECSIM::TimeStep`: on the first call `UpdateJMassMatrix()` (deposit from x⁰, v⁰, B⁰) and
   `BuildMatrix()`; then RHS, matrix update, GMRES for `δE = E^{n+θ} − E^n` in Gaussian units
   (`x = E_conv δE`, `ProcessFinalSolution`), `UpdateB` (B^{n+1} = B^n − cΔt ∇×E^{n+θ}, swap of
   `CurrentBOffset`/`PrevBOffset`), `UpdateE` (E^{n+1} = (E^{n+θ} − (1−θ)E^n)/θ);
3. `MoveParticles` (Lapenta2017 with E^{n+θ}, B^n): `v̄ = α(v^n + β E^{n+θ})`, `v^{n+1} = 2v̄ − v^n`,
   `x^{n+1} = x^n + Δt v^{n+1}`, `β = qΔt/2m`;
4. particle exchange, `UpdateJMassMatrix()` with x^{n+1}, v^{n+1}, B^{n+1} for the next step.

The solved system (`get_stencil.cpp:14-214`, `UpdateMatrixElement` `pic_field_solver_ecsim.cpp:6499`) is

    [I + (θcΔt)² ∇×∇× + 4πθΔt M] δE = θcΔt ∇×B^n − (θcΔt)² ∇×∇×E^n − 4πθΔt (Ĵ + M E^n).

**Uniform state.**  Quiet start: every cell holds the same regular sub-lattice of N_l³ particles of
each species, x = x_cell + h(i + f)/N_l, all particles of a species with one velocity.  For the
tensor-product CIC shape S_g, each sub-lattice is a partition of unity: Σ_p S_g(x_p − s) = N_l³ for
every node g and every common shift s.  Hence (exact arithmetic):

* Ĵ_g = Σ_s q_s n_s α_s v_s for every node (n_s = w N_l³/h³);
* for a uniform vector u: (M u)_g = Σ_p (q²Δt/2m) α_p W_pg Σ_{g'} W_pg' u / V = Σ_s (q_s²Δt/2m_s) n_s α_s u ≡ K u
  (Σ_{g'} W_pg' = 1), uniform;
* ∇×∇×(uniform) = 0, ∇×B0 = 0, ∇×E^{n+θ} = 0 ⇒ B^{n+1} = B^n = B0.

The operator maps the 3-dimensional subspace of uniform fields into itself, the RHS lies in it,
and GMRES from x₀ = 0 builds its Krylov space inside it; the unique solution is uniform:

    (I + κθΔt K) E^{n+θ} = E^n − κθΔt Ĵ,        κ = 4π (Gaussian),  θ = 1/2.

With α = (I + β[B̃]×)⁻¹ (the Lapenta2017 Eq. D.3 matrix, solution of v̄ = w + β v̄×B̃),
`J̄ = Σ q n v̄ = Ĵ + K E^{n+θ}`, and therefore

    E^{n+1} = E^n − κΔt Σ_s q_s n_s (v_s^n + v_s^{n+1})/2,
    v_s^{n+1} = v_s^n + (q_sΔt/m_s) ( (E^n+E^{n+1})/2 + (v_s^n+v_s^{n+1})/2 × B̃ ),

the implicit-midpoint (Crank–Nicolson) map of

    NORM (Gaussian, c = 1):  dE/dt = −4π Σ_s q_s n_s v_s,   dv_s/dt = (q_s/m_s)(E + v_s×B0)
    SI:                       dE/dt = −(1/ε₀) Σ_s q_s n_s v_s, dv_s/dt = (q_s/m_s)(E + v_s×B0).

This identity holds **only** if the α (and q, m) used in `ProcessCell` equal those of the mover and
q·n·v is in the Gaussian units of the field solve; otherwise the code follows a different map.

**SI mode units.**  Stored fields are SI (E [V/m], B [T]); ECSIM converts to Gaussian cgs with
`B_conv=1e4`, `length_conv=1e2`, `E_conv=1e6/c`, `charge_conv=0.1c`, `mass_conv=1e3`,
c = `LightSpeed` [cm/s] (`pic_field_solver_ecsim.cpp:194-215`).  With q_G = 0.1c q_C,
n_G = 1e-6 n_SI, v_G = 1e2 v_SI: J_G = 1e-5 c J_SI and ΔE_SI = ΔE_G/E_conv = −4π·1e-7 c_m² Δt J̄_SI,
i.e. the SI equation with **ε₀,eff = 1/(4π·1e-7 · c_m²)**. Phase 2 WI-2 defines
`c_m = 299792458 m/s`. The independent decimal oracle declares this value and requires the
executable's printed `LightSpeed` to equal `29979245800 cm/s` exactly. The pre-WI-2 campaigns
used `c_m = 1/√(ε₀,code μ₀,code)` from the rounded constants. Trajectory and energy tolerances
are unchanged.
The patched α: (q_G Δt/2m_G) B_G/c = (q_C Δt/2 m_kg) B_T, identical to the SI mover.

**NORM mode units.**  q_no = si2no_q(q_SI), m_no = si2no_m(m_SI) of the default
`PIC::Units::InitializeAMUChargeNormalization` (`src/pic/units/units.cpp`), LightSpeed = 1,
B_conv = E_conv = length_conv = 1.  NORM is a reduced-speed-of-light system, so the oracle uses the
normalized q, m, n, B actually used (ω_pe,no ≠ SI ω_pe).

**Discrete energy.**  w = Σ_s m_s n_s|v_s|²/2 + |E|²/(2κ) is an exact invariant of the map
(Σ m n v̄·Δv = Δt J̄·E^{n+θ}, Δ(|E|²)/(2κ) = −Δt E^{n+θ}·J̄).

## 4. Independent oracle

`oracle/gcv03a_oracle.py` (run with `/usr/bin/python3 -I`, needs numpy for the float64 cross-check):

* inputs: the parameter file and the code base's **declared** constants, hard-coded with their
  source lines: `_AMU_=1.66053906660e-27` kg, `ElectronCharge=1.602176565e-19` C,
  `_ELECTRON__MASS_=0.000548579909 _AMU_`, H_PLUS mass `1.0 _AMU_`, charges −1, +1
  (`src/general/constants*.h`, `input/species.input`), ε₀,code, μ₀,code as above;
* NORM: its own implementation of the documented `picunits::build/si2no_q/si2no_m` formulas
  (`pic_units_normalization.h:13-36,74-101,341-368`) for the scales of
  `InitializeAMUChargeNormalization` (mSI = AMU, lSI = 1e-7 e²/AMU, uSI = 1e6 m/s);
* primary: X^{n+1} = (I − Δt/2 A)⁻¹(I + Δt/2 A) X^n for X = (E, v_e, v_i) ∈ ℝ⁹ in 50-digit decimal
  arithmetic; float64 cross-check in the ECSIM/Lapenta form (α, K, Ĵ, E^{n+θ}) must agree to
  ≤ 1e-12 (else ERROR);
* outputs E(t_n), v_e(t_n), v_i(t_n), w(t_n), derived parameters, the a-priori error bounds of
  section 6, and (SI) the sensitivity to replacing ε₀,eff by CODATA-2018 ε₀.

The checker (`oracle/gcv03a_check.py`) compares the code-reported q, m, w, Δt, c, normalization
factors (manifest) with the oracle's declared values; any mismatch > 1e-14 relative is an
**ERROR** (wrong declared input), never a FAIL.

## 5. Inputs, units, frame/time, stochastic controls

| | NORM | SI |
|---|---|---|
| species | ELECTRON (m = 5.48579909e-4 amu, q = −e), H_PLUS (m = 1 amu, q = +e), both mobile | same |
| box, cells | [−4, 4]³, 8³ cells (2×2×2 blocks of 4³), h = 1 | [−4e4, 4e4]³ m, h = 1e4 m |
| particles | 2³ per cell and species (4096 per species), w = n h³/8 | same |
| n_e = n_i | 6.3e-5 | 1.0e6 m⁻³ |
| B0 | (1.92e-4, 9.6e-5, 3.84e-4), ∥(1, 0.5, 2) | (8e-8, 4e-8, 1.6e-7) T |
| v_e0 | (0.012, −0.006, 0.008) (v∥/v = 0.70) | (6e6, −3e6, 4e6) m/s |
| v_i0 | (−8e-5, 1.6e-4, 4e-5) | (−4e4, 8e4, 2e4) m/s |
| Δt, steps | 1.0, 200 | 2e-5 s, 200 |
| ω_pe Δt, Ω_ce Δt, cΔt/h | 1.201, 0.802, 1.0 | 1.128, 0.645, 0.600 |
| GMRES τ (relative), max iter | 1e-13, 200 | 1e-13, 200 |

Frame: the Cartesian frame of the periodic box (fields and velocities in that frame).  Time:
t_n = nΔt, row n of `gcv03a_diag.dat` is the state after n calls of `PIC::TimeStep()` (E = E^n at
`CurrentEOffset`, v = v^n).  Deterministic: no random numbers are used (seed fixed at 100 anyway),
`ForceRepeatableSimulationPath=on`.  MPI layouts: np = 1 and np = 4, OpenMP not used.

## 6. Error budget behind the thresholds (a-priori, from τ)

GMRES stops at ‖r − A x̃‖ ≤ τ‖r‖ (`TypeStop='rel'`, x₀ = 0).  Let A_u = I + κθΔtK.  Its symmetric
part is ≥ I (xᵀαx = |αx|² ≥ 0 for α = (I + skew)⁻¹, and M is a Gram-type sum), so a solve error is
|δ_n| ≤ τ‖r_n‖ in E^{n+θ}.  It enters the state as (2δ, 2α_sβ_sδ), whose energy norm
(‖X‖²_w = w) is ≤ γ|δ|, γ = √(2/κ)·√(1 + (ω_pΔt)²/4).  The exact map is an isometry of ‖·‖_w, so
after N steps ‖err‖_w ≤ e_w = τγΣ_n‖r_n‖, giving

* uniform-mode bounds |ΔE| ≤ √(2κ) e_w, |Δv_s| ≤ √(2/(m_s n_s)) e_w, |Δw|/w ≤ (2√w e_w + e_w²)/w;
* point-wise bounds (worst case: the whole global 2-norm residual on one of the N_c = 512 corners):
  E and v bounds × √N_c; B: |ΔB|/|B0| ≤ 4√N_c (cΔt/h) τ Σ‖r_n‖ / (|B0| c_unit) (c_unit = 1 NORM,
  c_m SI, i.e. the Gaussian E/B ratio).  The energy bound needs no √N_c (volume-weighted norm).

Values computed by the oracle for the parameters above (τ = 1e-13):

| bound | NORM | SI | threshold | margin |
|---|---|---|---|---|
| point-wise E | 5.1e-10 | 4.6e-10 | 1e-8 | ≥ 19 |
| point-wise v_e | 4.9e-10 | 4.5e-10 | 1e-8 | ≥ 20 |
| point-wise v_i | 9.7e-10 | 8.9e-10 | 1e-8 | ≥ 10 |
| energy | 3.9e-11 | 3.6e-11 | 1e-9 | ≥ 25 |
| point-wise B | 2.0e-11 | 2.2e-11 | 1e-10 | ≥ 4.6 |

Floating-point round-off adds O(N u) ≈ 2e-14 (u = 1.1e-16, N = 200); the oracle's own float64
vs decimal difference is ~5e-14.  Change from the suggested numbers, made before the first run:
τ = 1e-13 instead of 1e-12 and the B threshold 1e-10 instead of 1e-12, because with τ = 1e-12 the
rigorous point-wise bounds would be 5e-9 (E, v) and 2e-10 (B), i.e. not safely below 1e-8 and
above 1e-12.  The checker recomputes the bounds and reports an **ERROR** if any bound exceeds its
threshold (criterion not supported by τ).

**ε₀ sensitivity (SI, information only).**  ε₀,eff = 8.85418780988e-12 differs from CODATA-2018
(8.8541878128e-12) by −3.3e-10 relative; an oracle with CODATA ε₀ differs in E by 2.5e-8 relative
over 200 steps.  The SI oracle therefore uses ε₀,eff implied by the code's declared constants and
conversion factors.  The test checks unit consistency, not the code's constants against CODATA.

## 7. Metrics and acceptance criteria (frozen)

Per configuration (variant × unit mode × np), with `max_n` over n = 0..200:

| ID | metric | criterion |
|---|---|---|
| A1 | ε_E = max_n (‖⟨E⟩_n − E_or,n‖ + max_c‖E_c,n − ⟨E⟩_n‖) / max_n‖E_or,n‖ (upper bound of the point-wise error over all real corners) | ≤ 1e-8 |
| A2 | ε_ve, same for the electron velocities (all particles) | ≤ 1e-8 |
| A3 | ε_vi, same for the ion velocities | ≤ 1e-8 |
| A4 | max_n max_cells ‖B_c − B0‖ / ‖B0‖ (current and previous B levels) | ≤ 1e-10 |
| A5 | max_n \|W_n − W_0\| / W_0, W_n = Σ_s m_s w_s Σ_p\|v_p\|²/2 + ⟨\|E\|²⟩ L³/(2κ) from the code state and the oracle constants | ≤ 1e-9 |
| A6 | particle count per species = 4096 at every n, 0 particles left in periodic ghost blocks, 512 real corners | exact |
| A7 | every GMRES solve (one per step, parsed from stdout) reports iError = 0 and achieved relative residual ≤ τ | all 200 |

Additional reported comparisons (not part of the per-configuration status): bit-wise identity of
`gcv03a_diag.dat` between pristine-NORM and fixed-NORM for the same np; np = 1 vs np = 4
differences; the code's own `TotalParticleEnergy + TotalWaveEnergy` drift (it contains the B0
energy and, in pristine SI, inconsistent mass units — information only).

**Expected results:** pristine NORM PASS; pristine SI FAIL (A1–A3, E essentially not coupled:
`ProcessCell` uses q[C], m[kg] with Gaussian B, v, V, so α ≈ I, Ĵ is 1/(0.1c) ≈ 3.3e-10 and M
≈ 1.1e-16 of the consistent values); fixed NORM PASS and bit-wise identical to pristine NORM;
fixed SI PASS.

## 8. Procedure

`run_gcv03a.sh all` (see the script header for variables):

1. record source revision, `git status/diff`, SHA-256 of the relevant sources and of the patch,
   compiler/MPI versions;
2. per tree (pristine, fixed) and unit mode: `rm -rf build; ./Config.pl
   -application=test/ecsim-uniform-oscillation-<mode>; make -j$JOBS amps` (the two trees build
   concurrently, one build per tree at a time), keep the log, copy `amps` and record its SHA-256;
3. run every executable with `mpirun -np 1` and `-np 4` in its own run directory;
4. run the oracle and `gcv03a_check.py` per run → `result.json`; write `summary.json`.

## 9. Status semantics

* **PASS** — the run completed and A1–A7 hold.
* **FAIL** — the run completed, inputs/manifest consistent, and at least one of A1–A7 is violated
  (non-finite science values count as violations).  The result records the first failing
  criterion, the first step where the E/v error exceeds 1e-8 and the observed magnitudes.
* **ERROR** — build failure, non-zero exit, missing/incomplete outputs, unparsable logs, GMRES
  log count ≠ number of steps, manifest/declared-input mismatch, oracle self-check failure, or an
  a-priori bound above its threshold.
* **SKIPPED** — a required dependency (python3 with numpy, mpirun, a source tree) is unavailable.

Expected failure modes: unit-inconsistent q/m in `ProcessCell` (A1–A3), broken periodic J/M
exchange or block coupling (non-uniform E → A1, A4), mover/solver field-level mismatch (A1–A3),
energy non-conservation (A5), particle loss at block/rank boundaries (A6), solver not converged (A7).

## 10. Data, predecessors, artifacts

* External data: none (no observations; no D-packages).  Data hashes: n/a.
* Predecessor gates: the build must succeed; no U/I-series gate is claimed or required.  This is a
  local/supporting verification (kernel units + production wiring for uniform fields), not a
  convergence or validation result.
* Artifacts (`test_output/gc_pic/GCV-03a/<timestamp>/`): `provenance/` (revisions, diffs, hashes,
  tool versions), `build/<variant>_<mode>.log`, `runs/<variant>_<mode>_np<N>/` (stdout, stderr,
  `gcv03a.params`, `gcv03a_code_manifest.txt`, `gcv03a_diag.dat`, `run_manifest.json`,
  `oracle.json`, `result.json`), `summary.json`.

## 11. Known limitations and gaps

* Every curl term vanishes identically for uniform fields, so this test cannot detect unit errors
  in the curl-B / curl-curl-E RHS terms or in `UpdateB`.  By reading (not exercised here): in the
  default `_PIC_ECSIM_MODE_NEW_` path the semantic RHS entries for E^n (`get_stencil.cpp` ~1343-1461,
  `add_corner_E_coeff` with `coeffSqr`, `coeff`) and for B^n (`get_stencil.cpp` ~1563-1648, `coeff4`)
  carry no `E_conv` / `B_conv` factor and `SampleRhsScalar` (`update_rhs.cpp:391-504`) returns the
  raw stored SI values, whereas `UpdateRhs_Legacy` multiplies by `E_conv` and `B_conv`
  (`pic_field_solver_ecsim.cpp:6547-6549, 6631, 6635`).  In SI mode with non-uniform fields this
  would scale the curl-curl(E^n) RHS by 1/E_conv ≈ 3.0e4 and the curl(B^n) RHS by 1e-4.  A
  non-uniform SI-vs-NORM test (e.g. a vacuum light wave) is required to confirm or refute it.
* NORM covers only the default `InitializeAMUChargeNormalization` factors.
* The AVX `ProcessCell`, GC species and the divergence correction are not exercised.

## 12. Addendum — campaign 20261128T020125Z (sections 1–11 unchanged; campaign copy SHA-256 2d0290f9be70f8f1…)

Artifacts: `test_output/gc_pic/GCV-03a/20261128T020125Z/` (`summary.json`, `runs/*/result.json`).
Sources: HEAD 5ce1335 (+ uncommitted `Makefile` change of the checkout), fixed tree = HEAD + `fix_v1.patch`
(SHA-256 f9d79e7c…).  GCC/gfortran 9.4.0, Open MPI 4.0.3, `-O3`, non-AVX.

| configuration | np 1 | np 4 | A1 (E) | expected |
|---|---|---|---|---|
| pristine NORM | PASS | PASS | 3.3e-13 / 2.3e-13 | PASS |
| fixed NORM | PASS | PASS | identical files to pristine NORM (both np) | PASS |
| pristine SI | FAIL | FAIL | NaN (mean-E error 0.86 already at n = 1) | FAIL |
| fixed SI | FAIL | FAIL | NaN (uniform mode correct to 1e-13 for n ≤ 4) | PASS (not met) |

**Correction to section 11.**  Round-off excites non-uniform modes (1e-15 relative at n = 1), so the
test is sensitive to the curl-term units after all.  In SI mode with the default
`_PIC_ECSIM_MODE_NEW_` path these modes grow by ~1.3e4 per step (first threshold crossings A1, A4 at
n = 3; overflow and particle loss at n ≈ 6), in both trees; NORM is stable (E_conv = B_conv = 1).

**Diagnostics (not GCV-03a configurations; artifacts under `diagnostics_*`):**
* Same sources, SI, production option `_PIC_ECSIM_MODE_LEGACY_` (`UpdateRhs_Legacy` applies `E_conv`,
  `B_conv`): fixed SI **PASS** (A1 1.7e-13 / 1.4e-13 for np 1 / 4), pristine SI **FAIL** without any
  instability (A1 = 1.00, A2 = 1.93, A3 = 0.114, A5 = 6.6e-6): the `ProcessCell` unit defect alone.
* NEW path, fixed SI, h = 4e4 … 5e3 m: the per-step growth (1.2e3 … 3.4e4) follows
  |1 − 2(cμ/E_conv + m)/(1 + cμ + m)| with c = (θcΔt/h)², 1/E_conv = 3.0e4 and one mode symbol
  μ = 4.3–5.1, i.e. the (θcΔt/h)²-scaled curl-curl(E^n) RHS term taken with the stored SI E^n
  instead of E_conv·E^n (`get_stencil.cpp:1385,1410,1436,1461`; also no `B_conv` on the curl-B^n
  entries `get_stencil.cpp:1579-1648`; `SampleRhsScalar` returns raw values, `update_rhs.cpp:413-421,489-495`).

## 13. Registration and final-source results (2026-11-27; sections 1–12 unchanged)

GCV-03a stays a provisional label. The nightly name below is a Makefile target, not a permanent U/I test
ID. This section supersedes only the sentence in the status line that says GCV-03a is not registered in
`MakefileTest/Table`. The acceptance criteria A1 to A7 of section 7 are unchanged.

**Registration.** The `MakefileTest/Table` entry is `Name=test/ecsim-uniform-oscillation`
(`Family=pic-field-solver`, `Time=15`). It runs in four stages:

| stage | what it does |
|---|---|
| compile | `cd share/Library/src; make LIB`. Then, for norm and then si: `run_gcv03a.sh build $PWD <mode> run_test_ecsim-uniform-oscillation/bin/amps_<mode> .../build/<mode>.log`, with `GCV03A_JOBS=$(TESTCOMPILEJOBS)` and `GCV03A_CONFIG_KEYS="-spice-path=nospice -spice-kernels=nospice"`. |
| rundir | checks that both executables exist. |
| run | `rm -rf .../runs`, then `run_gcv03a.sh run` and `run_gcv03a.sh check` for norm/si × np 1/4, into `runs/<mode>_np<N>`. |
| check | `gcv03a_nightly_check.py` writes `summary.json` and `test_ecsim-uniform-oscillation.diff`. |

* **Build keys.** `GCV03A_CONFIG_KEYS` is a new optional variable of `run_gcv03a.sh`. Its default is
  empty, so the existing procedure is unchanged. The nightly sets it so that the build stays SPICE-free
  when the machine install has set a SPICE path.
* **Result file.** The `.diff` is empty only when all four runs PASS. A FAIL, ERROR or SKIPPED run, or a
  missing `result.json`, gives a non-empty line with the failing criteria (a missing result was checked).
* **Dependency.** The oracle runs as `/usr/bin/python3 -I` and needs **numpy** (`python3-numpy`; 1.17.4
  on passion) for its float64 cross-check. Without numpy every run is SKIPPED, which gives a non-empty
  result. The nightly checker uses the standard library only.
* **MPI.** `mpirun -np 1` and `mpirun -np 4`, with `OMP_NUM_THREADS=1`.
* **Variant.** The default `_PIC_ECSIM_MODE_NEW_` RHS only. The `_PIC_ECSIM_MODE_LEGACY_` diagnostic of
  section 12 is not part of the nightly.

**Final-source run.**

* **Command.** `make test_ecsim-uniform-oscillation TESTCOMPILEJOBS=8`, in a private copy of the main tree.
* **Source.** HEAD 5ce1335 plus the uncommitted `src` changes (`git diff -- src` SHA-256 8de3fb73…). These
  include the ProcessCell unit fix (`fix_v1`), the F18 correction (`get_stencil.cpp`:
  `add_corner_E_coeff` × `E_conv`, `add_center_B_coeff` × `B_conv`) and the D1 guard. SHA-256 of the
  main production sources:
  * `pic_field_solver_ecsim.cpp`: 21a4685d…
  * `ecsim/get_stencil.cpp`: 4dd6e400…
  * `pic.h`: ebecb47a…
  * `pic_deposition_kernels.h`: 04d0ca4e…
* **Toolchain.** GCC/gfortran 9.4.0, Open MPI 4.0.3, `-O3`, non-AVX.
* **Wall time.** 4.3 min: two builds of about 2 min with `-j8`, plus 30 s of runs.
* **Evidence.** `test_output/gc_pic/GCV-03a/20261128T035343Z_final/` (`final_result.json`,
  `runs/*/result.json`, `summary.json`, logs, `executables_sha256.txt`,
  `bitwise_norm_vs_20261128T020125Z.json`, `provenance/`).

| run | status | A1 (E) | A2 (v_e) | A3 (v_i) | A4 (B) | A5 (energy) | A6 | A7 (max GMRES rel. residual, iError≠0) |
|---|---|---|---|---|---|---|---|---|
| norm np 1 | PASS | 3.31e-13 | 3.04e-13 | 2.32e-13 | 3.3e-15 | 1.45e-13 | pass | 3.3e-14, 0 |
| norm np 4 | PASS | 2.29e-13 | 1.55e-13 | 1.19e-13 | 3.5e-15 | 4.96e-14 | pass | 5.7e-14, 0 |
| si np 1 | PASS | 2.36e-13 | 2.38e-13 | 2.03e-13 | 2.2e-15 | 1.06e-13 | pass | 4.0e-14, 0 |
| si np 4 | PASS | 1.43e-13 | 1.46e-13 | 7.5e-14 | 2.8e-15 | 4.64e-14 | pass | 5.7e-15, 0 |

* **SI with the default NEW RHS now PASSes.** In campaign 20261128T020125Z it FAILed (NaN, growth of
  about 1.3e4 per step). The F18 diagnosis of section 12 is confirmed. The SI metrics are at the level of
  the LEGACY-RHS diagnostic of section 12 (A1 1.7e-13 / 1.4e-13 there).
* **NORM bit-identity.** `gcv03a_diag.dat` of norm np 1 and norm np 4 is bit-identical to both
  `fixed_norm` and `pristine_norm` of campaign 20261128T020125Z for the same np. The F18 factors are
  exactly 1 in NORM mode.
* **Nightly result file.** Empty (PASS).

Scope: this is local/supporting verification of kernel units and production wiring for uniform fields. It
is not a convergence or validation result.
