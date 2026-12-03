# GCV-11 (provisional) — ECSIM linear-solver control on production ECSIM systems

**Status of this document:** test specification. Sections 1–14 were written, and the acceptance
criteria of section 7 frozen, **before the first execution of any AMPS executable built from these
files**. They must not be changed after results are seen. Section 15 records Stage 1; section 16
receives the integration constants (names of the integrated API, message texts), which are filled in
from the integrated source **before the first Phase-1b run** and do not change any criterion. Results
go into dated addenda (section 17 onward), never into sections 1–14.

The label GCV-11 is provisional (`src/pic/gyro/PHASE1B_SOLVER_DESIGN.md` §3). It is not a U/I
roadmap ID and is not registered in `MakefileTest/Table` or in any `src/test` registry.

## 1. Purpose

Phase 1b adds four AMPS-side features to the ECSIM field solve (`PHASE1B_SOLVER_DESIGN.md` §2):
a read-only true residual ρ = ‖b − Ax‖₂/‖b‖₂ after every solve (`ECSIM::LinearSolverReport`),
restarts by iterative refinement (`MaxRestarts`), a block-Jacobi right preconditioner
(`BlockJacobiMass`, diagnostic `BlockJacobiFull`) and a residual policy (`Report`, `Warn`,
`Error`), all controlled by `ECSIM::LinearSolverSettings`, all opt-in. GCV-11 checks, on the linear
systems that the production ECSIM step actually assembles:

| item | design row (§3) | what is checked here | kind |
|---|---|---|---|
| (i) | reported ρ equals an independent recomputation to 1e-12 relative | ρ_rep vs ρ recomputed in long double by the adapter's own loop over the stored rows, stored RHS and stored solution, within max(1e-12 ρ, a-priori rounding bound); the stored solution is the one the solve applied (unpack consistency) | production wiring, kernel (residual) correctness |
| (ii) | with restarts, ρ ≤ Tol or classified, never silent | per solve: classification ⇔ ρ vs Tol, restart accounting, the policy's visible behaviour (nothing printed / one warning per unconverged step / termination) | production wiring |
| (iii) | preconditioned x equals unpreconditioned x within the Tol–κ bound | the applied field increment ΔE = E^{n+θ} − E^n of the first solve, BlockJacobiMass vs None, against a rigorous bound from the two true residuals and an independent upper bound of κ, at np 1 and np 4 | solver correctness, MPI wiring |
| (iv) | defaults give bit-identical x to the current code | default configuration, Phase-1b build vs a build of the pre-Phase-1b main tree: identical solutions, fields, particles, adapter outputs and normalized stdout | regression (production wiring) |
| info | — | GMRES iterations and calls with/without preconditioner, GMRES estimate vs true residual (F9/F22), conditioning estimates | reported, not gated |

It does **not** test: GMRES convergence rates or the effectiveness of a preconditioner (reported
only), the SWMF share library itself, non-periodic boundaries, AMR, AVX/CUDA/OpenMP matvec
variants, the Poisson (div E) solver, any physics accuracy (GCV-03a/05/06 do that), or any
observation.

## 2. Production capability, entry points, configuration

| item | value |
|---|---|
| capability | ECSIM implicit field solve (θ = ½) with the Phase-1b solver controls, periodic box, full-orbit (Lapenta2017) and Phase-1 implicit guiding-centre (GC) electrons, full-orbit ions |
| time step | `PIC::TimeStep()` → `PIC::TimeStepInternal::ExecutionTrackFieldSolverECSIM` (`src/pic/pic_time_step.cpp`) |
| field solve | `ECSIM::TimeStep` (`src/pic/pic_field_solver_ecsim.cpp`): first call `UpdateJMassMatrix()` + `BuildMatrix()`; every call `Solver->UpdateRhs(UpdateRhs)`, `Solver->UpdateMatrixNonZeroCoefficients(UpdateMatrixElement)`, `Solver->Solve(SetInitialGuess, ProcessFinalSolution, Tol, nMaxIter, PackBlockData_E, UnpackBlockData_E)` (`srcInterface/LinearSystemCornerNode.h`, GMRES of `share/Library/src/linear_solver_wrapper.f90`), `UpdateB`, `UpdateE` |
| Phase-1b controls | `ECSIM::LinearSolverSettings` (Tol, MaxIterPerCall, MaxRestarts, Preconditioner, ResidualPolicy) and `ECSIM::LinearSolverReport` (last solve, run maxima) of the integrated tree; the names used by the test are confined to `gcv11_solver_api.h` and mapped in section 16 |
| pre-Phase-1b controls | `PIC::CPLR::FLUID::EFieldTol`, `EFieldIter` (`src/pic/pic_fluid.cpp`), set by the driver in every configuration, as in every existing ECSIM test driver |
| GC deposit / push | non-AVX `ECSIM::ProcessCell` GC branch, `PIC::GYROKINETIC::Mover_ECSIM_Implicit` via the ECSIM mover dispatch (as GCV-05/06; unchanged by Phase 1b) |
| compile-time config | `input/test/ecsim-solver-control-{norm,si}.input`: the production configuration of `input/test/gc-whistler-{norm,si}.input` (GCV-06): ECSIM, `_PIC_ECSIM_MODE_NEW_`, stencil 81, centre B, AVX off, periodic BC, `BlockCells=4,4,16`, `GhostCells=1,1,1`, Lapenta2017, GC macros on, sampling and load rebalancing off, MPI only. The two files differ only in `_PIC_FIELD_SOLVER_INPUT_UNIT_`. |
| build | `run_gcv11.sh build <tree> <norm|si> <BASELINE|PHASE1B> …`: writes `gcv11_build_mode.h` (one `#define`, selects the adapter branch of `gcv11_solver_api.h`; never committed), `./Config.pl -application=test/ecsim-solver-control-<mode> -spice-path=nospice -spice-kernels=nospice; make -j8 amps` |
| run-time config | `gcv11.params` = declared base file `params/gcv11_<unit>_<case>.params` + configuration block (section 5.3), composed by `tools/gcv11_tool.py compose` |
| switches set by the driver | `SetGuidingCenterSpecies(e, model==GC)`, `Implicit::PolarizationEnabled`, `ECSIM::AllowExperimentalGuidingCenterCoupling=true` (GC runs, D1 opt-in), `EFieldTol/EFieldIter`; for an *explicit* configuration only, the five `LinearSolverSettings` fields, once, before the first step |

The driver (`main.cpp`) contains no force law, deposit, field update, push, matrix assembly or
solver. Besides initialization it calls only `PIC::TimeStep()` and
`PIC::BC::ExternalBoundary::UpdateData()` (after each step, as all periodic ECSIM drivers do). Its
analysis is read-only and uses its own arithmetic (section 3).

## 3. The stored linear system and the thin adapter

The ECSIM unknown is the Gaussian x = E_conv (E^{n+θ} − E^n) at the real corners (3 components;
`src/pic/ecsim/README.md` §1), A = I + (θcΔt)² ∇_h×∇_h× + 4πθΔt M, b = row RHS. After every
`PIC::TimeStep()` the system of that step's solve is still stored (nothing between `Solve()` and
the next `UpdateRhs()`/`UpdateMatrixNonZeroCoefficients()` modifies it; `src/pic/pic_field_solver_ecsim.cpp`
`ECSIM::TimeStep`). The adapter reads, on every rank, for every local row of `ECSIM::Solver->MatrixRowTable`:

* the row: `row->node`, `row->i,j,k`, `row->iVar`, `row->CornerNode`, `row->Rhs` (b);
* each stored entry: `Elements[e].node`, `Elements[e].CornerNodeID`, `ElementDataTable[e].iVar`,
  `ElementDataTable[e].MatrixElementValue`;
* the stored final solution x (`SolverAPI::StoredSolution`; pre-Phase-1b: `SubdomainPartialUnknownsVector`
  at `3·CornerNode->LinearSolverUnknownVectorIndex + iVar`, the index `ProcessFinalSolution` is called with);
* the fields: E^n (`CurrentEOffset`, snapshot before the step), E^{n+θ} (`OffsetE_HalfTimeStep`),
  E^{n+1} (`CurrentEOffset` after the step), centre B (`CurrentBOffset`), and the particles.

**Independence.** The adapter maps every entry to a global periodic corner index from the geometry of
the entry's block (`node->xmin + (i,j,k)·h`, wrapped; (i,j,k) decoded from `CornerNodeID` by a table
built with `getCornerNodeLocalNumber`). It does not use the production `MultiplyVector`, its
exchange buffers, the `Thread/UnknownVectorIndex` indexing or the compact matvec view. Each stored
entry is multiplied with the globally gathered x in `long double` (x86-64 80-bit, u_LD = 2⁻⁶⁴) in the
adapter's own loop, and the partial sums of all ranks are added in rank order (no MPI reduction of
long double). The mapping is verified on every solve (ERROR otherwise): every column is one of the 27
periodic neighbours of the row's corner, no (row, column) pair repeats, every global row appears once
over all ranks, and every entry that refers to a local unknown has the same global corner under the
production indexing (`ElementDataTable[e].UnknownVectorIndex` of the local rows).

## 4. Independent references

| criterion | reference | type (AGENTS.md oracle hierarchy) |
|---|---|---|
| (i) | ρ recomputed in long double from the stored float64 data; a-priori float64 rounding bound (section 6.1) | independently implemented numerical reference + rounding analysis |
| (i-u) | the unpack formula E^{n+θ} = x/E_conv + E^n of `ProcessFinalSolution` with its rounding bound (section 6.4) | identity |
| (ii) | ρ vs Tol from (i); the declared settings; the stdout step blocks and the exit status | invariant (decision consistency) |
| (iii) | ‖x_P − x_N‖ ≤ ‖A⁻¹‖(‖r_P‖ + ‖r_N‖) with σ_min(A) ≥ 1 (sym(A) ≥ I, structural; refutation test by Lanczos) and the rigorous U = √(‖A‖₁‖A‖∞) ≥ ‖A‖₂ computed from the stored entries (section 6.3) | closed-form inequality + independent numerical bound |
| (iv) | the same executable sources built from the pre-Phase-1b main tree | reviewed regression baseline (the design's hard constraint is bit identity, so the baseline is the oracle by definition) |
| τ | a-priori conditioning estimate κ_formula from the declared inputs (GCV-05 §18.1 rule, independent code in `tools/gcv11_tool.py`) | a-priori bound |

## 5. Inputs, units, frame/time, stochastic controls

### 5.1 Cases (declared base files `params/gcv11_<unit>_<case>.params`, `params/SHA256SUMS`)

All cases: box 8 × 8 × 32 cubic cells (2 × 2 × 2 real blocks of 4 × 4 × 16 cells), triply periodic,
6144 unknowns, ELECTRON (q = −e, m = 5.48579909e-4 amu) and H_PLUS (q = +e, m = 1 amu) from
`input/species.input`, n_e = n_i.

| case | fixture | source (verbatim keys) | electrons | ω_peΔt | \|Ω_e\|Δt | cΔt/h | κ_formula | τ (N, P, F) |
|---|---|---|---|---|---|---|---|---|
| a | mode (k ∥ B0 ∥ z, kh = π/16, eigenmode ε = 2e-5) | GCV-06 `make-case <unit>_fo_r10_k0.3_w0.1_polon_eig_a2e-05` | full orbit | 1.0 | 0.1 | 1.528 | 8.25 | 1.0e-12 |
| b | uniform (oblique B0, E = 0) | GCV-05 `gcv05_params_<unit>_c4.txt` (box extended in z) | GC, pol on | 100.4 / 101.5 | 100.1 / 102.3 | 1 / 1.079 | 2525 / 2584 | 5.7e-11 / 5.8e-11 |
| c | mode (as a) | GCV-06 `make-case <unit>_gc_r100_k0.3_w1_polon_eig_a2e-05` | GC, pol on | 100 | 1 | 152.8 | 8.12e4 | 1.9e-9 |

(NORM / SI where they differ.) Case a is the well-conditioned full-orbit case with a k ≠ 0 RHS;
case b is the GC-ECSIM C4 stiff uniform case of GCV-05 (stalls of the unpreconditioned GMRES at
1e-14 … 4e-13, GCV-05 §18.4); case c is the k ≠ 0 stiff transverse case of GCV-06 (r100, the
200-iteration cap fails, GCV-06 §13.2). Particles: a, c 1 × 1 × 2 per cell and species (8192);
b 2 × 2 × 2 (32768). The base files are generated by `tools/gcv11_tool.py make-params` from
committed sources; their SHA-256 are in `params/SHA256SUMS` and checked by every campaign.

### 5.2 Units, frame, time, determinism

Units of the build (NORM normalized with c = 1; SI m, s, T, V/m; the linear system is Gaussian).
Frame: Cartesian frame of the box. Time: record n of `gcv11_solver.dat` is the solve of step n
(transition n−1 → n), read after the n-th `PIC::TimeStep()`. Deterministic: no random numbers
(`rnd_seed(100)` anyway), `ForceRepeatableSimulationPath=on`, deterministic Lanczos/power start
vectors. MPI layouts np 1 and np 4; `OMP_NUM_THREADS=1`; `GFORTRAN_UNBUFFERED_PRECONNECTED=y`
(the GMRES log lines are written when produced, so they fall into the right step block of stdout;
no numerical effect). External data: none.

### 5.3 Configurations (configuration block appended by `compose`)

| config | Phase-1b settings | Tol | MaxIterPerCall | MaxRestarts | Preconditioner | Policy | steps | np |
|---|---|---|---|---|---|---|---|---|
| D | **default: none touched** (only `EFieldTol/EFieldIter`) | a 1e-13, b 1e-14, c 1e-13 | 200 | (default) | (default) | (default) | 20 | 1, 4 |
| T | explicit | 1e-12 | 1 | 0 | None | Report | 5 | 1 |
| Rt | explicit | a 1e-13, b 1e-14, c 1e-13 | a 5, b 200, c 200 | a 30, b 5, c 5 | None | Warn | 20 | 1 |
| N | explicit | τ (5.1) | a 200, b 200, c 1000 | 5 | None | Warn | 20 | 1, 4 |
| P | explicit | τ | as N | 5 | BlockJacobiMass | Warn | 20 | 1, 4 |
| F | explicit | τ | as N | 5 | BlockJacobiFull | Warn | 20 | 1 |
| X | explicit | 1e-20 (unattainable) | 200 | 1 | None | Error | 1 | 1 |

In an explicit configuration the driver sets `EFieldTol = Tol` and `EFieldIter = MaxIterPerCall` as
well, so both control paths carry the same values. D uses the pre-Phase-1b controls of GCV-06 (a, c)
and GCV-05 v1 (b). The conditioning, power and Lanczos analysis runs at steps 1 and n_steps; binary
dumps (x, b, E^n, E^{n+θ}, E^{n+1}, B in global order) are written at the same steps.

### 5.4 Run matrix

Phase-1b build: 2 units × 3 cases × (D1, D4, T1, Rt1, N1, N4, P1, P4, F1, X1) = 60 runs. Baseline
(pre-Phase-1b) build: D1 and D4 for every unit and case (12 runs, criterion iv) and N1 of case a per
unit (2 SKIPPED controls: an explicit configuration must refuse to run without the API).
Comparisons: (iii) N vs P at np 1 and np 4 (12, gated), N vs F at np 1 (6, information), (iv) baseline
D vs Phase-1b D at np 1 and np 4 (12, gated).

## 6. Error budgets (a priori)

### 6.1 Rounding bound of an independent evaluation of ρ (criterion i)

For the stored float64 A, b, x let r = b − Ax exactly. Any float64 evaluation r̂ (any summation
order, with or without FMA) satisfies per row with at most m stored entries (Higham, *Accuracy and
Stability of Numerical Algorithms*, 2nd ed., §3.5) |r̂_i − r_i| ≤ γ_{m+1}(|b_i| + (|A||x|)_i),
γ_k = ku/(1 − ku), u = 2⁻⁵³. A 2-norm over N entries (any order, including an MPI reduction tree)
is evaluated as ‖v‖₂(1 + η), |η| ≤ γ_N/2 + u. Hence a float64 ρ̂ = ‖r̂‖/‖b‖ obeys

    |ρ̂ − ρ| ≤ γ_{m+1} R + (γ_N + 3u) ρ + O(u²),     R = ‖ |b| + |A||x| ‖₂ / ‖b‖₂ .

Declared: **B_rep = 1.01·[γ_{m+2} R + (γ_{N+2} + 4u) ρ_ld]**, with m the largest stored row length
(81), N = 6144 and R computed in long double by the adapter; the long-double reference has the
same bound with u_LD = 2⁻⁶⁴, **B_ld** (≈ 5e-4 B_rep). Criterion (i): |ρ_rep − ρ_ld| ≤
max(1e-12 ρ_ld, B_rep + B_ld).

Consequences, stated before any run:

* γ_N ≈ 6.8e-13 for N = 6144, so 1e-12 relative is the strictest relative agreement that two
  correct, independent float64 evaluations of ρ are guaranteed to reach; it is used unchanged.
* At small ρ the term γ_{m+2} R dominates (R ≈ 1–10 in case a, larger where |A||x| ≫ |Ax|, e.g.
  case c with the curl-curl term ≈ 7e4 on the highest modes): two correct evaluations of a converged
  residual may differ by ≈ 1e-14 … 1e-12 absolute, far more than 1e-12 ρ. No correct implementation
  can meet 1e-12 relative there; the rounding branch applies. The per-solve record states which
  branch was binding.
* To test the design precision, configuration T (one GMRES iteration per solve) produces
  ρ = O(0.1–1), where 1e-12 ρ ≥ B_rep is expected in case a (R ≈ 3: B_rep ≈ 3e-14 + 6.9e-13 ρ).
  **Coverage rule:** in each unit mode at least one Phase-1b solve must have the 1e-12-relative
  branch binding, otherwise (i) is ERROR (not decidable at the design precision) for that unit.

### 6.2 Conditioning estimate and tolerance τ

As GCV-05 §18.1: sym(A) ≥ I (curl-curl ≥ 0; the symmetric part of every per-marker mass block,
(q²Δt/2m)α for full orbit and q·A_GC = (q²Δt/2m)bbᵀ + (m/(|B|²θΔt))(I − bb) + skew for GC, is ≥ 0),
so σ_min(A) ≥ 1 and cond(A) ≤ ‖A‖. With ‖(θcΔt)²∇×∇×‖ ≤ 3(cΔt/h)² (θ = ½, one-cell differences)
and ‖4πθΔt M‖ ≤ Σ_s ‖κθΔt K_s‖₂ (CIC Gram matrices, row sums normalized into the 3 × 3 per-species
response K_s at |B0|):

    κ_formula = 1 + 3 (cΔt/h)² + Σ_s ‖κθΔt K_s‖₂ ,     τ = max(1e-12, C κ_formula ε),  C = 100,  ε = 2⁻⁵²,

rounded up to two significant digits (table 5.1; `tools/gcv11_tool.py kappa`, `verify-tau`; the
values for case b reproduce GCV-05 §18.1, 2525.16 and 2583.82, with independent code). C = 100
(GCV-05 used 10 and observed stalls at 11–19 εκ_est in its case C2) leaves a factor ≥ 5 above the
observed attainable floors. τ is used for N, P, F only; D, Rt and T use the declared values of 5.3.

### 6.3 Bound of criterion (iii)

For two vectors x_N, x_P with true residuals r_N, r_P of the same (A, b) and σ_min(A) ≥ 1:
‖x_P − x_N‖ ≤ ‖r_P‖ + ‖r_N‖ and ‖x_N‖ ≥ (‖b‖ − ‖r_N‖)/‖A‖, hence

    ‖x_P − x_N‖/‖x_N‖ ≤ U (ρ_P + ρ_N)/(1 − ρ_N)   (≤ 2 U τ/(1 − τ) if both ρ ≤ τ),

with **U = √(‖A‖₁‖A‖∞)(1 + 1e-10) ≥ ‖A‖₂** (Hölder) computed from the stored entries by the adapter
(the κ bound, since σ_min ≥ 1). The gate compares the *applied* fields ΔE = E^{n+θ} − E^n (field
storage), not the stored x, so that a solution stored but not applied (or applied without P⁻¹) is
caught. With the unpack bound of 6.4 and ρ̃ = ρ_ld + B_ld:

    δ_E = ‖ΔE_P − ΔE_N‖₂/‖ΔE_N‖₂ ≤ B_iii = 1.01·[U(ρ̃_P + ρ̃_N)/(1 − ρ̃_N) + 6u(‖x_P‖/‖x_N‖ + 1 + 2s)] / [1 − 6u(1 + s)] + 1e-15,
    s = E_conv‖E^n‖/‖x_N‖.

Premise σ_min ≥ 1: structural (6.2); **refutation test**: the smallest Ritz value θ_min of 150
Lanczos steps (full reorthogonalization) on sym(A); since θ_min ≥ λ_min(sym A), θ_min < 1 − 1e-8
proves the premise false (ERROR, not decidable). Expected envelopes 2Uτ: a ≈ 2e-11, b ≈ 3e-7,
c ≈ 3e-4 (U ≈ κ_formula up to the factor U/‖A‖₂ ≥ 1, reported).

### 6.4 Unpack consistency (criterion i-u)

`ProcessFinalSolution` stores E^{n+θ}_c = fl(fl(x_c/E_conv) + E^n_c). The adapter forms
y_c = fl(E_conv·fl(E^{n+θ}_c − E^n_c)). Standard rounding analysis gives
|y_c − x_c| ≤ γ₄|x_c| + u(1 + γ₂)(|x_c|(1 + u) + E_conv|E^n_c|) < 5.1u(|x_c| + E_conv|E^n_c|).
Declared: **|y_c − x_c| ≤ 6u(|x_c| + E_conv|E^n_c|) + 1e-300** for every component of every solve.
(If the integrated `Solve()` unpacks differently, the formula is re-derived in section 16 before the
first Phase-1b run.)

## 7. Metrics and acceptance criteria (frozen)

Per solve n of a run (record n), Phase-1b build:

| ID | metric | criterion | status if violated |
|---|---|---|---|
| i_rho | \|ρ_rep − ρ_ld\| | ≤ max(1e-12 ρ_ld, B_rep + B_ld) (6.1); ρ_rep finite; report present | FAIL |
| i_u | \|E_conv(E^{n+θ}_c − E^n_c) − x_c\| per component | ≤ 6u(\|x_c\| + E_conv\|E^n_c\|) + 1e-300 (6.4) | FAIL |
| ii_classification | reported `Converged` | = [ρ_rep ≤ Tol] exactly, and = [ρ_ld ≤ Tol] whenever \|ρ_ld − Tol\| > B_rep + B_ld (Tol = read-back setting) | FAIL |
| ii_restart_accounting | reported GMRES calls n_c | not converged ⇒ n_c = 1 + MaxRestarts; converged ⇒ 1 ≤ n_c ≤ 1 + MaxRestarts | FAIL |
| ii_policy | warning lines (section 16 text) in the stdout block of step n | Report: none anywhere in stdout; Warn: exactly 1 if not converged, 0 if converged | FAIL |
| ii_error_policy (X) | run outcome | non-zero exit, step 1 begun and not ended, no record, the production error text (section 16) in stdout/stderr/`PT/amps_error.log` | FAIL; ERROR if ρ_ld ≤ 1e-20 was reached (not decidable) or step 1 not reached |

Per comparison:

| ID | metric | criterion | status |
|---|---|---|---|
| iii (N vs P, np 1 and np 4, every case and unit) | δ_E of the first solve | premises: identical hashes of the stored A, b, E^n at solve 1 (else FAIL: the preconditioned path changed the stored system); θ_min ≥ 1 − 1e-8 (else ERROR); ρ_ld,N ≤ τ (else ERROR: reference not converged); B_iii < 1e-2 (else ERROR); then ρ_ld,P ≤ τ (else FAIL) and **δ_E ≤ B_iii** (else FAIL) | PASS / FAIL / ERROR |
| iv (baseline D vs Phase-1b D, same np) | everything the run produces | **exact equality** of: per-step hashes of A, b, x, E^n, E^{n+θ}, E^{n+1}, B and the sorted particle state; every common field of the solve records (all adapter numbers); the dump files; the manifest except the API-mode and read-back lines; the normalized stdout (two separately ordered sequences: GMRES log lines and all other lines; normalization: wall-clock stamps `AMPS: (…)`, timing blocks, memory-usage lines, `file=…`/`line=…` of diagnostic messages, the tree paths) | PASS / FAIL |

Run integrity (all builds; ERROR if violated): exit 0 and all records present (except X); manifest
consistent with the declared inputs (unit mode, configuration, EFieldTol/EFieldIter, non-AVX,
stencil 81, read-back of the explicit settings = declared; for D, read-back unchanged by the run);
column mapping checks of section 3; particle count, no particle in ghost blocks, all values finite;
‖b‖ > 0.

**Reported, no status effect:** binding branch of (i) per solve; GMRES calls and iterations per solve
for every configuration (N vs P vs F); the GMRES estimate printed by the share library vs ρ_ld
(F9/F22); U, ‖A‖₁, ‖A‖∞, power estimate of σ_max, Lanczos extremes of sym(A); κ_formula; 2Uτ;
δ_x (stored x) next to δ_E; N vs F comparison; trajectories after step 1 (not compared: the systems
differ after the first solve).

**Verdicts.** Run status = worst of its criteria (ERROR > FAIL > PASS). Criterion verdict = worst
over all runs/comparisons where it is gated. GCV-11 PASS ⇔ i_rho, i_u, ii_*, iii, iv and the
coverage rule of 6.1 are PASS in both unit modes. The baseline runs serve (iv) only; the two SKIPPED
controls must be SKIPPED (else ERROR of the campaign).

## 8. Procedure

`run_gcv11.sh all` with `GCV11_TREE_P1B=<copy of the integrated tree>`, `GCV11_TREE_BASE=<copy of the
pre-Phase-1b main tree>`:

1. provenance: HEAD/status, SHA-256 of the solver-relevant sources and of all test files in both
   trees; the test files must be byte-identical in both trees; diffs of `LinearSystemCornerNode.h`,
   `pic_field_solver_ecsim.cpp`, `pic.h` between the trees; compiler/MPI/python versions;
2. test-definition checks: `verify-tau`, `params/SHA256SUMS`, the checker self-test
   (`tools/gcv11_tool.py selftest`, synthetic run directories; not evidence about AMPS) — any
   failure stops the campaign (ERROR);
3. builds NORM and SI of both trees (`-j8`), executables copied and hashed;
4. composition of the run parameters, the runs of 5.4 (np-1 runs up to 4 concurrently,
   `--bind-to none`; np-4 runs one at a time), each in a new directory, checked (`result.json`);
5. comparisons (iii), (iii-F information), (iv); `summary.json`.

## 9. Status semantics

* **PASS** — the criterion was evaluated and met.
* **FAIL** — the run completed (or, for X, behaved as recorded), its premises held, and a criterion of
  section 7 is violated. The result records the first failing solve/step and quantity.
* **ERROR** — build failure, unexpected non-zero exit or incomplete output, manifest/declared-input
  mismatch, adapter premise violated (column mapping, row coverage), checker failure, missing
  integration constant (section 16), or a criterion that is not decidable (6.1 coverage, 6.3 premises).
* **SKIPPED** — a required capability is absent: the Phase-1b API in the build (explicit
  configurations on the baseline), python3 with numpy, mpirun.

A PASS verifies the Phase-1b solver control on these production systems; it is not a convergence,
physics or validation result, and it does not qualify GCV-05/06 v3 by itself.

## 10. Data, predecessors, artifacts

* External data: none; no `moon_validation_data` package. Data hashes: n/a. Declared inputs:
  `params/SHA256SUMS`.
* Predecessor gates: none formal. Supporting: GCV-03a, GCV-05 and GCV-06 campaigns (fixtures and the
  F9/F22 findings), the Phase-1b regression gate (separate, lead).
* Artifacts: `test_output/gc_pic/GCV-11/<UTC>/` — `campaign.log`, `provenance/`, `build/`, `bin/`,
  `params/`, `runs/<build>_<unit>_<case>_<config>_np<N>/` (stdout.log, stderr.log, exit_code,
  run_manifest.json, gcv11.params, gcv11_manifest.txt, gcv11_solver.dat, dumps, result.json),
  `compare_iii/`, `compare_iii_information/`, `compare_iv/`, `summary.json`. Prior results are never
  overwritten.

## 11. Expected results and failure modes

Expected for a correct Phase-1b implementation: **(iv) PASS** (hard constraint of the design);
**(i) PASS** with the 1e-12 branch binding in the T runs of case a and the rounding branch elsewhere;
**(ii) PASS** — D (Report): b and c may contain unconverged solves (stalls/200 cap), classified and
silent; T: every solve unconverged and classified; Rt: case a converges through restarts (5
iterations per call), cases b (1e-14) and c (1e-13) are expected to leave solves unconverged after
all restarts, each with one warning; N/P/F expected to converge; X stops in step 1;
**(iii) PASS** for a and b; for c the reference N with 1000 iterations per call and 5 restarts is
expected to converge (GCV-06 §13.2: 500–880 matvecs at 1e-13), else ERROR. Iteration counts:
BlockJacobiMass is expected to reduce them in case b (mass-dominated) and not in case c
(curl-curl-dominated; `proposal_checks/roadmap_checks/preconditioner_spectrum.out.txt`).

Failure modes the criteria detect: the reported ρ is the GMRES (Arnoldi) estimate or the residual of
the preconditioned variable (i_rho); rank-local instead of MPI-global norms (i_rho at np 4); a
solution stored but not unpacked, or y unpacked instead of P⁻¹y (i_u, iii); P⁻¹ built from ghost or
non-owner blocks under MPI (iii at np 4); a preconditioner that alters the stored matrix (iii
premise → FAIL); a restart loop that stops early or does not count (ii_restart_accounting); a
converged flag taken from GMRES instead of the true residual (ii_classification); a silent
unconverged solve under Warn, a print under Report, no termination under Error (ii_policy,
ii_error_policy); any change of the default path — x, fields, particles, stdout (iv).

## 12. Known limitations and gaps

* (i) at converged residuals is limited by float64 rounding to the bound of 6.1; the design precision
  1e-12 is exercised only where ρ is large (T). No test can do better with independent arithmetic.
* (iii) compares only the first solve (the only one with identical systems in both runs).
* σ_min ≥ 1 rests on the structural argument; the Lanczos test can refute but not prove it.
* The Lanczos/power analysis uses the adapter's own float64 matvec (information and refutation only).
* Bit identity (iv) is established for these three systems, np 1 and 4, this compiler and flags;
  the 24 nightly ECSIM tests are the separate regression gate.
* Not covered: non-periodic boundaries ('virtual' rows), AMR, AVX/CUDA/OpenMP matvec variants,
  the Poisson solver, ResidualPolicy Error with restarts that succeed late (only the unattainable
  case is tested), `BlockJacobiFull` correctness beyond information.
* Proposed future coverage (not assigned an ID): an energy-norm stopping criterion (GCV-05 §18.4).

## 13. Running

```
# full campaign (Stage 2)
GCV11_TREE_P1B=<copy of integrated tree> GCV11_TREE_BASE=<copy of pre-Phase-1b tree> test/srcECSIMSolverControl/run_gcv11.sh all
# single pieces
run_gcv11.sh build <tree> norm PHASE1B /path/amps_norm build_norm.log
tools/gcv11_tool.py compose --base params/gcv11_norm_a.params --case a --config N --out run.params
run_gcv11.sh run /path/amps_norm run.params 1 <new rundir> <tree>
run_gcv11.sh check <rundir>
tools/gcv11_tool.py compare-iii --ref <N rundir> --pre <P rundir> --out iii.json
tools/gcv11_tool.py compare-iv --baseline <base D rundir> --phase1b <p1b D rundir> --out iv.json
```

## 14. Files

| file | role |
|---|---|
| `main.cpp` | driver and read-only adapter (fixtures, records, hashes, dumps, conditioning) |
| `gcv11_solver_api.h` | the only place naming the Phase-1b API; BASELINE / PHASE1B / SHIM (compile check) branches |
| `main_lib.cpp`, `ECSIMSolverControl.dfn`, `makefile` | link stubs, model header, build glue |
| `params/gcv11_<unit>_<case>.params`, `params/SHA256SUMS` | declared base inputs |
| `tools/gcv11_tool.py` | make-params, kappa/verify-tau, compose, matrix, check, compare-iii, compare-iv, summary, selftest |
| `run_gcv11.sh` | build, run, check, campaign |
| `../../input/test/ecsim-solver-control-{norm,si}.input` | compile-time configuration |

## 15. Stage-1 record (2026-11-28, private tree; not a GCV-11 result)

To be completed below this line during Stage 1 (compilation against the pre-Phase-1b tree).

**Freeze.** Sections 1–14 and the acceptance criteria were frozen at 2026-11-28T09:09:11Z, before any AMPS run of
this test. SHA-256 of README sections 1–14 (the text before the heading of section 15): `bf63a20c26c13b1998520e999af61ad515af4871dc3144eccd0c0106c9768490`.
SHA-256 of all test files at the freeze: `FREEZE_SHA256SUMS` (this directory).

**Stage 1 (private copy of the pre-Phase-1b main tree, HEAD 5ce1335 + the staged/working changes of
the main tree at 2026-11-28T08:5xZ; GCC 9.4.0, Open MPI 4.0.3, `-O3 -std=c++17`, non-AVX).**

* Builds: NORM and SI, BASELINE mode (`input/test/ecsim-solver-control-{norm,si}.input`): compiled
  and linked without errors. The PHASE1B code path of `gcv11_solver_api.h` was compile-checked with the
  SHIM declarations (`-D_GCV11_SOLVER_API_=_GCV11_SOLVER_API_SHIM_`, `main.cpp` only): no errors. The
  SHIM executable is never built or run by `run_gcv11.sh all`.
* Checker self-test (`tools/gcv11_tool.py selftest`, synthetic run directories): 12/12 cases as
  expected (not evidence about AMPS).
* `verify-tau`: the frozen τ table equals the rule for all six base files; κ_formula of case b
  reproduces GCV-05 §18.1 (2525.16 NORM, 2583.82 SI).
* **Adapter shakedown (information only, not a GCV-11 result; BASELINE NORM executable, configuration D
  shortened to 2 steps, in a scratch directory):** cases a, b, c at np 1 and a at np 4, a repeat of
  a np 1, and the SKIPPED control (N, case a). All exit 0; column-mapping checks clean
  (`struct_bad_rows` 0; at np 1 all 497664 entries of each solve cross-checked against the production
  indexing); unpack consistency within 0.98–1.07 u of the 6u bound; the repeat is bit-identical
  (hashes and dumps); the SKIPPED control was SKIPPED. Lanczos minimum of sym(A): 1.0001 (a), 1.12 (b),
  2.70 (c), i.e. consistent with sym(A) ≥ I. U / power σ_max: 4.68 / 3.41 (a), 3130 / 2522 (b),
  45764 / 26460 (c). R = ‖|b|+|A||x|‖/‖b‖ = 2.0–4.3, B_rep = 1.9–4.0e-14. GMRES (share library)
  estimate vs ρ_ld: a 8.271e-14 / 8.265e-14, b 3.00e-14 / 2.90e-14 (iError 2, 200 matvecs: the
  stall of GCV-05 v1 at τ = 1e-14), c 5.35e-14 / 5.36e-14 (12 matvecs).
* SI shakedown (same procedure, BASELINE SI executable, cases a, b, c at np 1): all checks clean;
  unpack consistency within 0.99–2.29 u (E_conv = 3.3356e-5); Lanczos minima 1.0001, 1.12, 2.70;
  U as NORM to 2e-2 (b: 3202). Case b step 1: ρ_ld = 9.71e-15 < 1e-14 while the share-library GMRES
  ended with iError 2 and estimate 1.08e-14 — the estimate and the true residual can fall on opposite
  sides of Tol (F9/F22).
* **Analysis note on the coverage rule of 6.1 (made before any T run; no criterion or configuration
  changed).** The expectation stated in 6.1 that the T run of case a makes the 1e-12-relative branch
  binding is probably wrong: after one GMRES iteration ρ = ‖b − αAb‖/‖b‖, and for the k ∥ B0 eigenmode
  RHS of case a the transverse block of A is nearly a multiple of the identity (gyrotropic part ≈ β
  times the mass term), so ρ ≈ \|sin arg λ\| ≈ 0.01; in case b the RHS is dominated by the electron
  current along b, which is nearly an eigenvector of A_u, so ρ ≈ 0.01 as well. With R ≈ 3 the relative
  branch needs ρ ≳ 0.1. In case c the E×B (skew) term is half of the polarization term, so ρ ≈ 0.44
  and B_rep ≈ 3.4e-13 < 1e-12 ρ ≈ 4.4e-13 (margin ≈ 1.3): the T run of case c is now the expected
  source of the binding solves. If no solve binds in a unit mode, (i) is ERROR for that unit by the
  frozen rule.

## 16. Integration constants (filled in from the integrated source before the first Phase-1b run)

Filled at 2026-11-28, before any Phase-1b run, from the integrated tree `scratchpad/trees/p1b` (HEAD 5ce1335 +
the Phase-1b patch; the 11 hashes of `scratchpad/phase1b_source_hashes.txt` verified OK; the production
directories `src`, `srcInterface`, `share/Library/src`, `input` of the main tree are identical to it). No
criterion, threshold, configuration or case was changed.

| constant | value | source |
|---|---|---|
| namespace / settings object / field names | `PIC::FieldSolver::Electromagnetic::ECSIM::LinearSolverSettings` (`cLinearSolverSettings`): `Tol` (≤ 0, default −1: `EFieldTol`), `MaxIterPerCall` (≤ 0, default −1: `(int)EFieldIter`), `MaxRestarts` (0), `Preconditioner` (`LinearSolverPreconditioner::{None,BlockJacobiMass,BlockJacobiFull}`), `ResidualPolicy` (`LinearSolverResidualPolicy::{Report,Warn,Error}`) | `src/pic/pic.h` (sha256 5a4d4e7c…), `src/pic/ecsim/README.md` §5.2 |
| report object / field names | `ECSIM::LinearSolverReport` (`cLinearSolverReport`): ρ_rep = `RelativeResidual`; Converged ⇔ `Status == LinearSolverStatus::Converged`; GMRES calls = `nGmresCalls`; iterations = `nGmresIterations`; information: `Tol` (effective), `RelativeResidualFirstCall`, `nCallsAtIterationCap`, `PreconditionerMinRcond`, `MaxRelativeResidual` | `src/pic/pic.h`, `src/pic/pic_field_solver_ecsim.cpp` `SolveFieldLinearSystem` (sha256 ceca0112…) |
| storage of the final solution x (StoredSolution) | unchanged: `Solver->SubdomainPartialUnknownsVector[3·CornerNode->LinearSolverUnknownVectorIndex + iVar]`; `SolveControlled` applies P⁻¹ to the GMRES result in place (`sol ← P⁻¹ y`) and adds every refinement step to `Sol_I` before the unpack; b = `SubdomainPartialRHS` = `row->Rhs` | `srcInterface/LinearSystemCornerNode.h` `SolveControlled` (sha256 8bdd16df…) |
| unpack formula (6.4 applicability) | unchanged: one `fUnpackSolution = ProcessFinalSolution` call per corner after all GMRES calls, `E^{n+θ} = x/E_conv + E^n`; the 6u bound of 6.4 applies as derived | same |
| WARN_REGEX and stream | `WARNING: ECSIM linear solve \d+: (NotConverged\|NonFinite), true relative residual` — `printf("$PREFIX: WARNING: %s\n", msg)` on rank 0, **stdout**, once per solve with Status ≠ Converged under `Warn` | `SolveFieldLinearSystem` |
| ERROR_REGEX | `ECSIM linear solve \d+: (NotConverged\|NonFinite), true relative residual` — `exit(__LINE__,__FILE__,msg)` on every rank under `Error` | `SolveFieldLinearSystem` |
| Tol / MaxIterPerCall defaults; DEFAULT_TOL_SOURCE | `EffectiveTol()` = `Tol` if > 0 else `EFieldTol`; `EffectiveMaxIterPerCall()` = `MaxIterPerCall` if > 0 else `(int)EFieldIter`; setting `EFieldTol/EFieldIter` keeps the settings at their defaults (nothing printed). **DEFAULT_TOL_SOURCE = "EFieldTol"** (configuration D) | `pic_field_solver_ecsim.cpp`, ecsim README §5.2 |
| restart semantics (for ii_restart_accounting) | while ρ > Tol and restarts remain: one GMRES call with tol_inner = Tol‖b‖/‖r‖ clamped to [DBL_EPSILON, 1); a non-finite ρ is not refined. A solve ending with ρ > Tol (finite) therefore made exactly 1 + MaxRestarts calls, as criterion ii_restart_accounting requires | `SolveControlled` |

Changes to the test files at integration (adapter only; criteria and configurations unchanged):

* `gcv11_solver_api.h`: PHASE1B branch mapped to the names above; the Stage-1 SHIM branch (compile check)
  **removed** at the lead's instruction, so the "SHIM" mentions in sections 2 and 14 no longer apply.
* `main.cpp`: the SHIM guard removed; the solve record gained the information fields `rep_status`, `rep_tol`,
  `rep_rho_first`, `rep_ncap`, `rep_min_rcond` (not used by any criterion; excluded from (iv) like all
  `rep_*` fields).
* `tools/gcv11_tool.py`: `WARN_REGEX`, `ERROR_REGEX`, `DEFAULT_TOL_SOURCE` set as above.
* `run_gcv11.sh`: the SHIM build option removed.

The test files used by the campaign are hashed in its `provenance/` directory.

## 17. Addendum — campaign 20261128T094305Z (sections 1–16 unchanged)

Artifacts: `test_output/gc_pic/GCV-11/20261128T094305Z/` (`summary.json`, `runs/*/result.json`, `compare_iii/`,
`compare_iii_information/`, `compare_iv/`, `provenance/`, `build/`, `bin/`, `params/`, `campaign.log`; information:
`supplementary/`, `diagnostics_np4_stdout/`). Trees: Phase-1b = copy of `scratchpad/trees/p1b` (11 hashes of
`phase1b_source_hashes.txt` OK; production directories identical to the main tree); baseline = the Stage-1 copy of
the pre-Phase-1b main tree (its `LinearSystemCornerNode.h`, `pic_field_solver_ecsim.cpp`, `pic.h` equal IMPL-S's
originals and the git index). Test files byte-identical in both trees. GCC 9.4.0, Open MPI 4.0.3, `-O3`, non-AVX.
Executables (SHA-256 prefix): `amps_norm_p1b` 66d6bfa5…, `amps_si_p1b` 7e015c52…, `amps_norm_base` c75d56a5…,
`amps_si_base` 13d1467c…. Test-definition checks (verify-tau, params SHA256SUMS, checker self-test) passed.

**Status (frozen criteria): runs 72 PASS, 2 SKIPPED (the two controls, as required); (iii) 12/12 PASS;
(iv) 7 PASS, 5 FAIL. Criterion verdicts: i_rho, i_u, ii_classification, ii_restart_accounting, ii_policy,
ii_error_policy, run integrity, iii, i_coverage, SKIPPED controls — PASS; iv — FAIL. GCV-11 verdict: FAIL.**

* **(i)** 990 Phase-1b solves (all configurations except X): max |ρ_rep − ρ_ld| / threshold = 0.034. The 1e-12-relative
  branch was binding in the 5 T solves of case c in each unit mode (coverage PASS, NORM 5, SI 5), with
  |ρ_rep − ρ_ld|/ρ ≤ 3.4e-14. As predicted in §15, case a and b T solves (ρ = 9.75e-3 and ≈ 1e-2) fell under the
  rounding branch (observed relative agreement ≤ 9e-14 there). Near the residual floor (b, ρ ≈ 1e-14) the double
  ρ_rep differs from ρ_ld by up to 55 % of ρ, always inside B_rep (as anticipated in 6.1 and by IMPL-S).
  **(i-u)** every component within 2.3u (bound 6u).
* **(ii)** classification consistent in every solve; restart accounting exact; Report runs silent (D: 17/20 NORM-b,
  16/20 SI-b, 10/20 SI-c solves NotConverged at np 1, none printed); Warn runs printed nothing because every Rt/N/P/F
  solve converged; X stopped in step 1 with the production message in all 6 runs (e.g. ρ = 4.8e-16 after 2 calls,
  400 iterations, Tol 1e-20). The §11 expectation that Rt leaves b and c unconverged was wrong: iterative refinement
  reached 1e-14 (b) and 1e-13 (c) in 1–3 calls. The Warn print for an unconverged solve is therefore not exercised by
  the frozen matrix; `supplementary/` (information only: T settings with policy Warn, case a, NORM and SI) shows
  exactly one `WARNING: ECSIM linear solve …` line per unconverged solve (5/5), checker PASS.
* **(iii)** δ_E (BlockJacobiMass vs None, first solve) ≤ 2.4e-13 (a, b) and 2.0e-10 (c) against bounds 2.0e-12–1.1e-9
  (a, b) and 3.5e-5 (c); np 1 and np 4 alike; θ_min(sym A) = 1.00014 (a), 1.12 (b), 2.70 (c). Information (N vs F):
  all within their bounds.
* **(iv)** np 1: all 6 PASS (20 steps of x, b, A, E, B, particle hashes, records, dumps, manifest and normalized
  stdout bit-identical). np 4: norm c PASS; norm a, norm b, si a, si b, si c **FAIL** on the frozen ordered-stdout
  rule only. First failing quantity: the position of rank-interleaved mesh-initialization lines (e.g. `AMPS: max level
  at boundary 2:2` vs `Highest Boundary Resolution1:…`). In each FAIL this is the single difference: GMRES line
  sequence, line multiset, all state hashes, records and dumps are identical
  (`diagnostics_np4_stdout/iv_np4_fail_analysis.txt`). Two repeat np-4 runs of each executable
  (`diagnostics_np4_stdout/result.txt`) show 4 different orders in 6 runs of the same inputs, with identical state
  hashes. Diagnosis: test-infrastructure defect of criterion (iv) at np > 1 (non-deterministic interleaving of
  multi-rank stdout), not a change by Phase 1b. The FAIL stands under the frozen criterion. Proposal (not applied;
  needs approval): at np > 1 compare stdout as a multiset, or rank-0 lines only.
* **Iterations (information, 20 steps, np 1, N / P / F):** NORM a 192/199/198, b 251/60/60, c 127/219/200;
  SI a 186/198/196, b 257/60/60, c 114/216/200. BlockJacobiMass cuts the mass-dominated case b by 4.2×, does not
  help a, and costs 1.7–1.9× in the curl-curl-dominated case c (as predicted in §11).

## 18. Addendum — criterion (iv) v2 rule for np > 1 (declared 2026-11-28T18:04:39Z, before any v2 run)

**Decision.** User decision of 2026-11-28, relayed by the lead: a v2 rule for criterion (iv) at np > 1 is approved.
Sections 1–17 and the v1 results of campaign 20261128T094305Z (iv: 7 PASS, 5 FAIL; GCV-11 v1 verdict FAIL) stay on
record unchanged. No other criterion changes.

**(iv) v2, np > 1** (baseline D vs Phase-1b D, same np, same executables, same parameter files):

1. **Unchanged from v1 (byte identity):** every per-step hash of A, b, x, E^n, E^{n+θ}, E^{n+1}, B and the sorted
   particle state; every common field of the solve records (all `rep_*` fields excluded, as in v1); the dump files;
   the manifest except the API-mode and read-back lines.
2. **stdout, all ranks:** the **multiset** of normalized lines (v1 normalization of §7, applied to the line text
   after the rank tag is removed) is identical.
3. **stdout, rank 0:** the **exact ordered sequence** of normalized rank-0 lines is identical (one sequence; GMRES
   log lines and other lines are not separated).
4. **Identification of rank-0 lines.** AMPS has no per-rank prefix: every rank prints the same lines with the same
   `AMPS:` prefix (e.g. `AMPS: max level at boundary 2:2` once per rank). Ranks are therefore identified by the
   launcher. The D np-4 runs are repeated with Open MPI's `mpirun --tag-output` (otherwise identical: same
   executables, parameter files, `--bind-to none`, `OMP_NUM_THREADS=1`, `GFORTRAN_UNBUFFERED_PRECONNECTED=y`),
   which prefixes every forwarded stdout line with `[<job>,<rank>]<stdout>:`. A line belongs to rank r if it
   matches `^\[\d+,r\]<stdout>:`. Every non-empty stdout line must carry such a tag (otherwise ERROR: rank
   attribution not possible). The tag changes no computation. The v1 np-4 logs have no tags, so rank 0 cannot be
   identified in them; v2 is evaluated on the new runs only.
5. Status: PASS if 1–3 hold; FAIL otherwise (first failing item recorded); ERROR for incomplete runs, a run
   status ERROR, a build-mode mismatch, an untagged line or differing parameter files.

**np 1:** unchanged (v1 rule of §7; the v1 np-1 results, 6/6 PASS, are used as they stand).

**v2 verdict of (iv)** = worst of the v1 np-1 comparisons and the v2 np-4 comparisons. **GCV-11 v2 verdict** = worst of
the v1 verdicts of all other criteria (campaign 20261128T094305Z `summary.json`) and the v2 verdict of (iv).

**Procedure.** `run_gcv11.sh iv-v2` with `GCV11_V1_CAMPAIGN=<v1 artifact folder>`, a new artifact folder
`test_output/gc_pic/GCV-11/<UTC>/`: runs `base_<unit>_<case>_D_np4` and `p1b_<unit>_<case>_D_np4` with the v1
executables (`bin/`, SHA-256 verified against the v1 build logs) and v1 parameter files; per-run check (unchanged
checker; the step markers are read after removing the rank tag); `tools/gcv11_tool.py compare-iv-v2`;
`summary_v2.json`.

## 19. Addendum — (iv) v2 re-check 20261128T181309Z (sections 1–18 unchanged)

Artifacts: `test_output/gc_pic/GCV-11/20261128T181309Z/` (`summary_v2.json`, `compare_iv_v2/`, `runs/`, `provenance/`,
`iv_v2.log`). Executables: those of campaign 20261128T094305Z (`bin/`; SHA-256 equal to the v1 build logs:
c75d56a5…, 66d6bfa5…, 13d1467c…, 7e015c52…); parameter files: the v1 `params/*_D.params`. A first attempt,
`20261128T180550Z/`, hung in the test script (a bare `wait` also waited for the `tee` of its own log) after one pair of
runs and is marked `ABORTED.txt`; it is not evaluated. The fix (explicit PIDs) is in `run_gcv11.sh`.

* **(iv) v2, np 4: 6/6 PASS** (NORM and SI, cases a, b, c). Each comparison: 20 steps of state hashes, records, dumps
  and manifest byte-identical; every stdout line tagged (0 untagged); line multisets equal (730–1173 lines); rank-0
  sequences equal (712–1155 lines). The tagged runs reproduce the v1 np-4 solve records and final dumps byte for byte
  (12/12; `provenance/v2_vs_v1_records_identical.txt`), i.e. `--tag-output` changed no computation.
* **Verdicts.** (iv) v1: FAIL (campaign 20261128T094305Z, on record). (iv) v2 = v1 np 1 (6/6 PASS) + v2 np 4 (6/6 PASS):
  **PASS**. GCV-11 v1 verdict: FAIL. **GCV-11 v2 verdict: PASS** (all other criteria PASS in campaign
  20261128T094305Z).

## 20. Phase 3 development matrix replay

The development adapter records A, the vacuum contribution A_vac, b and the
returned x for the assembled Gaussian field equation A x = b. It uses the
existing GCV-11 geometry map and validates each column against the production
solver's local index or MPI halo send slot. One file per rank and selected
`dump_steps` preserves all three components and the binary64 values at
round-trip decimal precision. The current contract covers compact, uniform
periodic systems with `corrCoeff=0`.

Start from a private, configured AMPS source copy whose Makefile paths refer to
that copy. Run from the original AMPS root and set `phase3_tree` and
`phase3_out` to absolute paths for the private copy and new artifact directory.

```sh
tool_dir=test/srcECSIMSolverControl/tools
runner=test/srcECSIMSolverControl/run_gcv11.sh
mkdir -p "$phase3_out"
/usr/bin/python3 -I "$tool_dir/enable_phase3_matrix_dump.py" "$phase3_tree"
"$runner" build "$phase3_tree" norm PHASE1B "$phase3_out/amps" "$phase3_out/build.log"
/usr/bin/python3 -I "$tool_dir/gcv11_tool.py" compose \
  --base test/srcECSIMSolverControl/params/gcv11_norm_c.params \
  --case c --config D --out "$phase3_out/c.params"
GCV11_MPIRUN_OPTS="--bind-to none --tag-output" "$runner" run \
  "$phase3_out/amps" "$phase3_out/c.params" 4 "$phase3_out/c-np4" "$phase3_tree"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -I "$tool_dir/phase3_matrix_replay.py" \
  "$phase3_out/c-np4" --step 1 --exact-residual
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 "$tool_dir/test_phase3_matrix_replay.py" -v
```

The replay uses right-preconditioned GMRES with modified Gram–Schmidt, Givens
rotations, the recorded Krylov limit and the linked solver's iterative-refinement
policy. It measures original-system residuals and counts the verification
matvecs in addition to Krylov work. It reports its own NumPy arithmetic counts
alongside the linked report. Each FFT inverse acts on the vacuum stencil or
the translation average of the full assembled stencil. The replay applies the
original A for all Krylov and residual operations and reports the maximum
relative row-sum defect of the averaged model. Use `--exact-residual` to check
the linked solution's tolerance using exact dyadic products and outward
binary64 bounds. NumPy and the serial replay are small-system development tools.
Formal GCV-11 v3 and GCV-25 additionally require their linked production gates.

### 20.1 Compensated stopping and the periodic field-update witness

The optional native certifier evaluates all terms of the original row
`r_i = b_i − Σ_j A_ij x_j` together using Dot2. The compensated remainder
and an outward-bounded absolute row sum give each signed component an
absolute enclosure. A scaled, outward-rounded norm pass bounds
`||r||₂/||b||₂`. The native code uses FMA for the exact product remainder.
Build with strict arithmetic and implicit contraction disabled. The
development backend checks rounding mode and gradual underflow and has a
documented exponent range for its row operands.

```sh
c++ -std=c++17 -O3 -fPIC -shared -fno-fast-math -ffp-contract=off \
  "$tool_dir/phase3_residual_certificate.cpp" -o "$phase3_out/certifier.so"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -I -B "$tool_dir/phase3_matrix_replay.py" \
  "$phase3_out/c-np4" --step 1 --certificate-library "$phase3_out/certifier.so" \
  --exact-residual --field-update-witness
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B "$tool_dir/test_phase3_residual_certificate.py" -v
```

With the library enabled the replay takes the returned solver unknown
directly from the dump. Candidate replay accepts a solve only if the
upper bound meets the requested tolerance. A definite miss uses the
remaining recorded refinement calls. An overlap or unsupported arithmetic
has its own status. Use the independent rational oracle to score these
controls. The production refinement of an uncertain certificate is still
P3-WI-1 work.

The optional field-update witness reads the original `x`, stored old and
new fields, spacing and conversion. It forms the two signed numerical
Gauss sources at the periodic centres using rational arithmetic and
propagates the component error through the four-corner face divergence.
This measures the solver and field-storage terms. The full GCV-14 charge,
current and event ledger needs additional production records.
