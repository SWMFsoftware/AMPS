# Phase 3 completion proposal

This proposal orders the remaining implementation and qualification work in
the [Phase 3 design](PHASE3_DESIGN.md). The starting evidence is the
[development campaign on `d9f55e4`](STATUS.md#phase-3-development). Recheck the
source and evidence inventory at kickoff. The November 30 decisions D18 and
D38–D41 and the [release criteria](PHASES_2_5_ROADMAP.md#14-criteria-for-removing-the-d1-guard)
govern the work.

The execution order is in §§1–5. Section 6 gives the recommended technical
choices, their evidence and the conditions that would change them.

## 1. Start with the common source and two parallel work packages

**Next action.** Create a gate-by-gate Phase 2 closure ledger against a named
source and configuration matrix. In parallel, use the existing Phase 3
read-only adapter to collect the missing periodic solver evidence and prepare
the GCV-11 v3 contract. Once Phase 2 qualifies, implement P3-WI-1 first. Its
certified solution and signed residual are needed for both GCV-25 and the
Gauss ledger. Capture the two branches of work under separate build and
test manifests.

1. **Pin the baseline.** Record AMPS and dependency revisions, local production
   diffs, configuration, compiler and MPI versions, fixture and checker hashes,
   and the field-solver reference revision. Run the current field-solver Table
   entries with the existing comparisons and record the applicable bytewise
   baseline. Reuse earlier evidence only where the source, fixture, checker,
   layout and scope are established. Preserve every failed or incomplete run.
2. **Close Phase 2 on that source.** Track GCV-02, GCV-10, SLAB-EQ and GCV-12,
   GCV-17, GCV-19, GCV-22 and GCV-24 for bounded multi-rank, with D28 in place.
   Prioritize the coupled GCV-10 energy channels and slab startup, the GCV-17
   witness for general lag, the missing GCV-19 coverage on the release source,
   and GCV-22(b) cross-layout accuracy. A planar witness with first-order
   cancellation supports its measured scope. A same-layout repeat establishes
   reproducibility. Run the corresponding missing accuracy cases in the frozen
   configuration. Give each gate a source hash, predecessor, owner, disposition
   and artifact link. Rebuild and requalify affected entries if a fix changes
   the candidate source. [Phase 2 status](STATUS.md)
3. **Finish the authorized early Phase 3 work.** Predeclare a sample of GCV-06
   startup and evolved solves, including the v3 budget-exhausted classes and
   the polarization-OFF weak-ion-signal class. Dump their actual rows and RHS.
   Add the GCV-11 density hole and a bounded GCV-19 system, with its constraint
   rows kept explicit. Within each class, compare the applicable candidates
   and baselines on the same original system A x = b, iteration cap,
   tolerance and initial guess. Extend the offline exact residual and Poisson controls, the
   GCV-06 v4 A/B diagnostics and floor model, and the GCV-07/09 independent
   oracles. Continue the G-3a derivations against the actual discrete operators.
   [Pre-closure scope](PHASE3_DESIGN.md#22-what-may-start-before-phase-2-closes)

The first review package should contain the closure ledger, the GCV-11 v3
freeze proposal, and replay records that show where the periodic candidate
helps or runs out of its declared work budget. The six strict tolerance misses
in the existing 32-solve replay should be named witnesses. Keep their original
settings and outputs. An exact residual already above tolerance is a solve
miss. An enclosure overlapping tolerance calls for more precise evaluation
before deciding whether the solve missed.

## 2. Implement solver certification and the signed residual capture

**P3-WI-1, GCV-11 v3.** Start on the plan's default CPU backend. Extend the
post-solve evaluation of r = b − A x̂ using the returned solver unknown
x̂, in the units of b, after undoing right preconditioning. Start with
compensated row evaluation (Dot2). Produce outward bounds for the row errors,
global residual and RHS norms, and their quotient. Require the upper bound
to be at most the requested tolerance to certify convergence. Use the
declared restart policy after a definite miss and higher-precision evaluation
for overlap. Keep a typed uncertified result when the interval still
straddles the threshold. Test the zero-RHS branch by a separate check on the
represented inputs. Qualify any extra backend against the same contract
before claiming coverage for it.

- Record tolerance, both residual endpoints, status, Krylov applications,
  verification applications and restart history over the actual operator.
  Capture the owned, signed residual components and a componentwise error
  bound from the E solve before its workspace is reused. Use the same row
  indexing and owner exchanges for the optional read-only capture.
- Put the centre-node Poisson solve through the same reporting contract.
  Use an independently manufactured compatible RHS on the production rows
  with a declared gauge in the periodic control. Check incompatible charge
  before projection and score residuals on the solved projected system.
  Keep the production correction gated while the Poisson control runs.
- Freeze the original v2 checks, v3 unit/rank matrix, E-field scan, density
  hole and Poisson cases. Compare against the existing dyadic-arithmetic
  oracle on small dumps. Include cancellation, narrow intervals above
  and below tolerance, resolvable and persistent overlap, exact zero and
  zero RHS with a nonzero residual. Use a manufactured stored-field
  reconstruction fault to catch certification of the wrong unknown.
  Replay the six tolerance witnesses as explicit report-only controls
  and test strict policy independently.

**Exit.** Linked E and Poisson controls pass fresh GCV-11 v3 on the
qualification source. Records agree with the reported status and reference
enclosures. The default-path regression passes. The signed component data
are available for GCV-14 M. [Solver contract](PHASE3_DESIGN.md#3-p3-wi-1-solver-control-roadmap-3b)

## 3. Run the Gauss and periodic solver branches in parallel

### 3.1 Measure the Gauss defect, then select and test the correction

**P3-WI-2, GCV-14 M.** Use the production timestep with position correction
off. Capture three committed half-step charge states with per-species
transport, birth/loss and relocation ledgers. Reconstruct the current used by
the intervening solve, including the correct boundary columns and the
magnetization channel. Use the algebraic increment x̂ to reconstruct that
solve's current. Pass the signed residual through the same discrete
divergence and book −divₕ r/θ once. Also book the field-storage update defect
as a signed term in Gaussian units,

```text
δE_store = E_conv (E_storeⁿ⁺¹ − E_storeⁿ) − x̂/θ
S_E = +divₕ δE_store
```

where E_conv is the recorded field conversion. Evaluate the defect from
the actual stored endpoints and the original x̂ with an exact or enclosed
arithmetic diagnostic. It includes rounding of both field-update assignments.
For bounded fixtures isolate arithmetic at the update sites and book the
field-callback and constraint-row contributions independently. If current
is reconstructed with the rounded midpoint instead, account independently
for its difference from the solve's algebraic current. Qualify the periodic identity
with `corrCoeff=0`, declared and verified `theta`, and constant time step. Score the
two-push identity alongside the existing one-push diagnostic. Prove owner
ordering with an event that crosses a rank face and check a nontrivial
startup and restart history.

Run the manufactured sign, time indexing, unit-conversion and event
fault controls first in SI, NORM-1 and NORM-2. Use the proposed 10⁻¹²
relative bound for well-scaled nonzero controls and derive absolute error
budgets for exact or near-cancellation zeros. Run the periodic GCV-05 C1–C3
and GCV-10 thermal cases for at least 2,000 steps with the declared layouts.
Publish the signed increment closure, both Gauss residuals, their spectra
and the cumulative contribution from each source. Keep a manufactured
resolvably nonzero divₕ r control. Use case c or a whistler as the linked
solver-term witness and use case a as a separate storage-dominant witness.
Require the controls to detect omission or sign reversal of the respective
term by more than their enclosure uncertainty. An independently accounted
sizeable residual informs G-3a even when the numerical ledger closes.

**G-3a, then P3-WI-3 and GCV-14 C.** Bring the measured drift and candidate
gain, boundary and transport data to the existing D39/D40 review. Compare
the proposed ion displacement with the GC comparator on paired runs. Verify
the solved potential's pin and the first-layer gradient before using the
pinned layer in a relocation. Test the spatial assignment of the actual
limited strengths, axial and oblique gain, mode transfer and finite-duration
forced accumulation. Exercise density floors, clipping, body contact,
invalid endpoints, remote ownership and refusal. Compare ion density,
transport and temperature against the paired uncorrected run. Score charge,
weights, identity preservation, deposit/push consistency and W_GL.

**Exit.** M closes its signed ledger to its frozen independent error
budget, and C meets the independently justified residual and transport
ceilings on independent loadings. Confirm D39/D40 from those measurements.
If a candidate misses, return the operator and evidence to G-3a. Keep the
standalone correction experimental for that scope. [Gauss contract](PHASE3_DESIGN.md#46-derivation-gate-g-3a-before-coding-p3-wi-3-reviewed-by-the-user)

### 3.2 Qualify the periodic preconditioner first

**P3-WI-4/5, G-3c and GCV-25.** Evaluate C3 first using the actual quiet-start
mass stencil, including off-diagonal response and any repeated sub-lattice
structure. The previous 2–4 replay applications establish a reason to test it
on evolved cases. Freeze the representative matrices and RHS before ranking
the candidates. Verify translational defect, Fourier action and the
longitudinal, constant and Nyquist modes against original assembled rows.
Measure setup, communication, memory and all operator applications, including
residual verification and any inner work. Present the G-3c choice before
production integration. A gathered FFT can serve as a small-grid reference.
Scope production claims to the implementation and measured layouts.
Confirm candidate counts against a compensated original-system certificate.
If the first point accepted by the old stopping check fails certification,
continue with the declared restart rules and report the certified work or
the work-limit miss. Count and time the certifier explicitly.

The candidate reached compensated tolerance on all 36 additional whistler
matrix dumps from steps 1, 20 and 40. The development run includes both the
historically difficult w100 case and the polarization-OFF E-only control.
Retain these matrices for selection and extend to the declared later
states and density-hole case before fixing the periodic work budget.
[Development evidence](STATUS.md#compensated-residuals-and-evolved-whistler-matrices)

Integrate the selected method as a fixed linear right preconditioner over
each solve. Certify the original-system residual and use the independent
solution/error bound where the baseline exhausts its budget. Recheck GCV-05
on the candidate source and solver configuration required by GCV-06 v4.

**Exit.** Periodic GCV-25 passes the declared per-case whistler tolerances
and work budgets at one and four ranks. Pursue the separate bounded G-3c/GCV-25
package on actual wake/body and density-hole matrices. D38 sets its target
at **100 operator applications per solve** for the bounded class. Keep its
result separate in the release class record. [Preconditioner qualification](PHASE3_DESIGN.md#57-test-card-gcv-25-new-label-proposed-here--preconditioner-qualification)

## 4. Finish the linked physics cards

| Card | Start condition | Implementation and acceptance checkpoint |
|---|---|---|
| **GCV-06 v4** | Same-source Phase 2, GCV-11 v3, periodic GCV-25 and GCV-05. Resolve the Gauss switch before calibration. | Complete v4 A/B, calibrate C on the gated source, derive the per-observable F5 numerator and a positive amplitude lower bound, and freeze the D/E window and case membership. The 10⁻⁶ F5 threshold and the factor-ten support rule apply to each observable under D18(a). Run F under all applicable existing v3 criteria. Keep calibration and acceptance realizations disjoint. Return an empty or uncertifiable amplitude window to the documented review before scoring. |
| **GCV-07** | GCV-06 v4, GCV-05 and a feasible linked solver pilot at the intended settings. | Build the perpendicular cold fixture with a Gauss-consistent initial state and documented linear-mode projection. Verify the mass ratio, light speed, marker load and grid. At both Sₑ values, pilot the 64-cell candidate with compensated residual certification. Freeze τ only after the pilot and the solver contribution to the frequency budget bound it from both sides. Keep the 2% electrostatic comparison and 0.2% support budget for ON. Size OFF against its own coupled discrete electromagnetic oracle and check the declared ON/OFF separation. |
| **GCV-09** | GCV-05 and an independently checked time/space-discrete kinetic oracle. | Solve for frequency and damping with the actual Maxwellian loading, parallel shapes and discrete time response. Use the kinetic and Boltzmann-electron controls. Establish fit precision and power at Tₑ/Tᵢ = 1, 5 and 10 before freezing the range. Retain the roadmap max(5%, 3σ) comparison with the reviewed precision prerequisite. |
| **GCV-08** | GCV-10 and GCV-14 M for correction OFF. Also require GCV-14 C for ON. | Run at least 10,000 steps at Δx/λ_De ∈ {1, 10, 100}. Check GCV-10 energy closure and separately test physical bounds on species heating and secular rates. Freeze the energy and uncertainty budgets before scoring. Include the approved ON runs when the correction is part of the released class. |

The freeze proposal for each card should specify fixture and class, parameter
range, exact inputs, units, seeds and layouts, oracle, metrics, acceptance
and its independent support budget, typed negative controls and artifact
requirements. Reuse the current thresholds. Derive the open physical
heating ceilings, correction transport ceilings, periodic Krylov work and
backend coverage from the declared applications, operators and development
measurements. Review these before the relevant freeze. D41 keeps GCV-13 B
deferred.

## 5. Close the phase with reproducible evidence

1. For every production work package retain the current field-solver Table
   comparisons, required bitwise baselines, already-passing GCV cards, and
   the `src/test` suites. Include both `#DIVE` coupler tests when editing
   their path. Separate an application or infrastructure issue from a
   numerical failure and retain the outputs of both.
2. On the proposed release source, repeat the applicable package and
   predecessor tests using the frozen checkers. Store inputs, executable
   and configuration hashes, exact commands, manifests, stdout/stderr,
   raw diagnostics and machine-readable scores. Use separate PASS, FAIL,
   ERROR and SKIPPED outcomes. Report any unsupported scope beside the
   measured class. Development pilots, analytic checks and offline replay
   have their own recorded results.
3. Record the class-specific verdicts in `STATUS.md` and the relevant
   READMEs. The Phase 3 closeout packet includes GCV-11 v3, GCV-14 M/C,
   periodic GCV-25, GCV-06 v4 and GCV-07/08/09, plus the bounded GCV-25
   disposition under D38's separate deadline. Review the D1 release record
   separately against roadmap §1.4. The user authorizes any guard removal
   for the qualified classes.

**Schedule basis.** The existing design estimated 21–38 agent-days for
Phase 3 before the current development work. Its effort table listed a
further 25–30 hours of whistler compute. Treat these as initial
estimates. Update the work and compute estimates after the Phase 2 ledger
and the GCV-11, G-3a and G-3c reviews expose the actual dependencies and
case budgets.

## 6. Recommended choices and the evidence required

### 6.1 Qualify by configuration class on a common source

**Recommend a fresh release-candidate ledger and two concurrent tracks.**
Start the closure audit from the documented `d9f55e4` baseline after
checking the actual production tree and local build configuration. Record
periodic and bounded multi-rank evidence separately where the mesh, field
exchanges or boundary rows differ. If a gate fails on the candidate, preserve
its first failing record, isolate the failing path, and rebuild and requalify
the affected scope after the fix. For example, a periodic field exchange
change can invalidate a same-layout repeat and a cross-layout accuracy
comparison even if the mover source is untouched.

This sequence addresses the strongest remaining scientific uncertainty.
The Phase 2 record describes cases demonstrated on earlier snapshots,
repeatability measurements, and limited-scope controls. The Phase 3 field
and particle diagnostics draw conclusions from the combined deposit, solve,
push and exchange. They need these paths acting together on the candidate
source. In parallel, the read-only matrix campaign and independent oracles
can improve the GCV-11 and G-3c test contracts without waiting for formal
Phase 2 closure. [Phase 2 and development evidence](STATUS.md)

### 6.2 Use a two-stage residual certificate and retain signed components

**Recommend Dot2 as the first stage.** The ordinary bound proportional to
γₙ(Σ|Aᵢⱼ x̂ⱼ| + |bᵢ|) yielded a relative allowance of at least 1.8×10⁻¹⁴
on the stored solves, above case b's requested 10⁻¹⁴ even for a vanishing
computed residual. It certified 15 of 32 solves, identified three definite
misses and left 14 ambiguous. The eight case-b solves comprised three
definite misses and five ambiguous results. The five include all three
case-b solves that met τ in the exact-arithmetic check. Use the returned
solver unknown x̂, in the units of b, after undoing right
preconditioning. For a row with m matrix terms, evaluate all n = m + 1
terms of (bᵢ, −Aᵢⱼ) · (1, x̂ⱼ) in the compensated accumulator. Keep bᵢ
in the dot product so its cancellation is covered by the same bound.

Under the theorem's arithmetic conditions the compensated value dᵢ
satisfies |dᵢ − rᵢ| ≤ u|rᵢ| + γₙ² Bᵢ, where u is unit roundoff,
γₙ = nu/(1−nu), and Bᵢ is an outward upper bound on
Σ|Aᵢⱼ||x̂ⱼ| + |bᵢ|. Set gᵢ = γₙ² Bᵢ. Bound |rᵢ| by
max(0, (|dᵢ|−gᵢ)/(1+u)) and (|dᵢ|+gᵢ)/(1−u) with outward rounding
throughout. Enclose both norms with safe scaling and bounded MPI sums.
Use the relative interval [Lᵣ/Uᵦ, Uᵣ/Lᵦ] when the RHS lower norm bound
Lᵦ is positive. Retain a separate exact-zero RHS branch and a
higher-precision path for overlaps or inputs outside the first-stage
proof. Compare with an independent dyadic reference on small systems.
[Ogita, Rump and Oishi, Algorithm 5.3 and Proposition 5.5](https://doi.org/10.1137/030601818)

Compile the isolated compensated kernel with strict round-to-nearest
operations and reassociation disabled. Disable fast-math and implicit
contraction for the split-product implementation. An explicit
`std::fma(a,b,-p)`, with p rounded separately as a×b, is an alternative
for the product error term under its proved conditions. TwoSum and the
accumulation still require the specified evaluation order. Prove the
arithmetic envelope for scaling and subnormals, or dispatch to the
higher-precision path. Record wall time, exchanges and fallback counts
before making a production cost claim.

Six of 32 sampled linked solves had exact residuals above the requested
tolerance. Five were case b with τ = 10⁻¹⁴, with the worst at 6.66×10⁻¹⁴.
One was SI case c at 1.107×10⁻¹³ with τ = 10⁻¹³. The existing solver recorded
these under report-only policy. The compensated offline check resolves all
32 classifications against the dyadic oracle, with 26 within tolerance,
six definite misses and zero overlaps. Greater evaluation precision resolves a
classification when the interval overlaps τ. A definite miss calls for
the declared restart policy, a selected preconditioner, or a typed failure
if the approved work is exhausted. Preserve the six inputs and original
solutions to test classification, then test recovery and the exhausted
budget on separate runs. [Sampled results](STATUS.md#phase-3-development)

Keep the componentwise signed residual and enclosure separate from the
global norm. Store x̂ directly. Reconstructing it from rounded Eⁿ⁺θ and Eⁿ
raised the relative residual by 11.2% in the largest observed case,
SI case a at one rank, step 20. A separate GCV-07 model put the
reconstructed residual near 6×10⁻¹¹ in its most sensitive 64-cell example.
Evaluate the returned x̂ for certification. The Gauss ledger
needs its discrete divergence and the separate storage-update term. A wave error
budget needs a bound on the inverse of the original operator and propagation
through the affected observable. A small relative residual alone bounds
neither quantity. Start with the default CPU backend whose evaluation order
can be audited and retain the explicit backend coverage review already
called for by O3-5. [Certification and inverse-bound contract](PHASE3_DESIGN.md#32-certifying-the-residual-of-the-original-assembled-system)

### 6.3 Start G-3c with the full periodic reference stencil

**Recommend C3 as the first periodic prototype.** The reference inverse
retains the compact curl-curl operator and the off-diagonal particle mass
response. For the 32 captured systems it reached each requested tolerance
in 2–4 applications of the original operator, including residual
verification. On eight whistler startup systems, the counts were 4 for the
reference, 18–32 for no preconditioner, 20–33 for the mass block and 208–312
for the vacuum inverse. A compensated recheck of the terminal C3 vectors
confirmed certification at all 32 archived stopping points. The 2–4 counts
describe the archived replay and exclude the added compensated recheck.
Include that work in future cost comparisons. These are offline application
counts on particular RHS vectors. Linked
time and memory depend on the transform, rebuild and communication costs.
[Development replay provenance](STATUS.md#phase-3-development)

Extend the comparison to evolved states with the same stored A, b and
solver work limits for each method. Test the approximate reference directly
on the weakly damped and Nyquist components as well as on the wave RHS.
Record the row-sum defect by step and look for changes correlated with
particle motion and mass response. Prototype a frozen reference per solve
using the actual species and offsets. If one-cell averaging loses decisive
couplings, evaluate a repeated supercell only where the dumped rows show
that symmetry. Compare setup and application cost with the baselines after
the residual and forward-error checks. Select the cheapest supported method
that meets every declared periodic tolerance and work budget. This makes
G-3c a decision based on original-system behavior and total cost.

**Recommend a separate bounded candidate study after the periodic prototype
is established.** Use actual bounded rows, density contrasts and wake/body
geometries. Test candidate smoothing and coarse corrections on the additional
curl-kernel modes before an integrated solve. Verify that the proposed
preconditioner is linear and fixed within a GMRES solve using additivity and
scaling controls. Reassess a candidate if the 100-application target or
forward-error bound fails on any declared bounded case. Keep a measured
bounded-class disposition even when the periodic method is ready.
[D38 route and kernel analysis](PHASE3_DESIGN.md#5-p3-wi-4-and-p3-wi-5-preconditioning-at-true-c-roadmap-3c)

### 6.4 Let the measured Gauss defect determine the correction

The storage term has to be separated before GCV-14 M attributes the
residual. Recomputing it from stored endpoints and the recorded field
conversion on the 32 development dumps gave a storage-to-solver divergence
norm ratio of about 19–29 in case a. The ratio was at most 7.5×10⁻⁵ in
case b, 2.4×10⁻⁵ in case c and 4.0×10⁻⁴ in the whistler startup cases.
That comparison motivates distinct linked witnesses for the storage and
solver terms. A norm ratio diagnoses their scale. The closure test uses
their signed cellwise values and propagates their individual enclosures.

**Recommend the provisional ion-only, consistent pinned-potential candidate
as the first G-3a comparison.** Ion relocation leaves the guiding-centre
coordinates and their lagged fields at the states used by the push. It moves
the numerical charge adjustment into the ion density, so a smoother Gauss
residual can conceal a biased ion profile. Use paired seeds with correction
off, ion relocation, and the declared GC relocation comparator. Measure
ion-density change, accumulated displacement, transport and temperature
alongside the before/after Gauss measures and W_GL. Retain the solved
Dirichlet values for the standalone candidate when taking derivatives.
The first active layer should show a measurable change under the
mixed-fill negative control. [D39 and D40](PHASE3_DESIGN.md#45-p3-wi-3-the-correction)

Use the seven-point Poisson operator as the comparison baseline. For the
documented checkerboard lattice the amplification of a constant per-step
source just before correction rises from 17.78 to 22.86 when uniform
effective strength falls from 0.9 to 0.7. On a noisy loading, the spatial
assignment of those strengths also changes the response. Freeze C only
after comparing observed gains, off-mode transfer and forced accumulation
against independently justified residual and transport ceilings. If the
seven-point candidate misses those ceilings, evaluate the operator derived
from the actual gather and charge-deposit Jacobian. If correction-OFF
already satisfies the physical ceilings across the declared run length,
bring that paired evidence to G-3a to decide whether to release the
correction for the class. [Limiter and G-3a contract](PHASE3_DESIGN.md#46-derivation-gate-g-3a-before-coding-p3-wi-3-reviewed-by-the-user)

### 6.5 Establish whether each physics fixture can resolve its criterion

- **GCV-06 v4.** Start the floor study with the historical high-step
  whistler and weak-ion polarization-OFF cases. Propagate certified field
  solve errors through the coupled update to each F5 observable and bound
  its normalization from below. A small plane-averaged ion signal makes
  the relative ratio sensitive even when absolute error is comparable to
  the polarization-ON case. Use the fixed per-observable criterion and the
  existing amplitude-window procedure. If verified gain and nonlinear
  constraints leave no feasible amplitude, return the case to the
  documented review before scoring. [Whistler floor model](GCV06_V4_PLAN.md#6-work-package-b--a-priori-floor-model)
- **GCV-07.** Keep the reviewed 1836 comparator and use a test-local mass
  for the first fixture design, subject to mass readback and the freeze.
  The stock mass would consume about 0.359% of frequency error by itself.
  Evaluate 64 cells per wavelength first for the illustrative quiet start.
  Its calculated deterministic shifts of 0.0767% and 0.0714% in magnitude
  leave roughly 0.123 and 0.129 percentage points, respectively, for the
  rest of the 0.2% support budget. Refining from 16 to 64 at fixed physics
  and time step increases θcΔt/h fourfold. Qualify work and achieved
  residual on the actual coupled mode before choosing the final mesh. At
  64 cells the review model gives an ordinary binary64 enclosure allowance
  near 5×10⁻⁹ and a relative residual around 10⁻¹¹ for a perturbed returned
  vector. These describe different quantities. Use compensated certification
  and test attainable residuals near and above the modeled scale in the
  pre-freeze pilot. Derive the largest admissible τ from its propagated
  effect on the wave observables. Freeze a τ with measured feasibility
  margin that fits this physics budget. If the two ranges do not overlap,
  return the fixture, solver or precision choice for review.
  If solver cost blocks that point, qualify the periodic method for the
  fixture or propose a different mesh/time-step pair with a new budget
  and pilot. [Lower-hybrid budget and pilot](PHASE3_DESIGN.md#71-test-card-gcv-07-roadmap-label--lower-hybrid-oscillation)
- **GCV-07 polarization-OFF control.** Use its own electromagnetic root,
  discrete time map and shape factors, then check the approved ON/OFF
  separation. At the ON wavenumber kc/ω_pe = 40, the cold OFF continuum
  frequencies sit 0.311% and 21.55% below their respective electrostatic
  limits for Sₑ = 10 and 10³. With the illustrative offsets, 64 cells and
  ω_EM,OFF Δt = 0.05, the additional spatial and midpoint shift relative to
  the OFF electromagnetic root is about −0.129% and −0.076%, respectively.
  Those modeled shifts belong in the OFF oracle. The test target is the
  coupled electromagnetic response.

  A separate near-electrostatic OFF control with a finite-c allowance of
  0.02% would require roughly kc/ω_pe = 160 or 1,600 at the two Sₑ values.
  At 64 cells and the same OFF phase step, the resulting θcΔt/h is about
  1,746 or 17,461. In the high-density example, covering the same physical
  duration as the ON fixture at the same phase step would take about 32
  times as many time steps. The spatial and time-discrete errors still
  need their own budget. The electromagnetic OFF control is the proposed
  qualification case because it tests removal of polarization without
  requiring that extra scale separation. [Cold perpendicular oracle](proposal_checks/phase3_checks/gcv07_cold_oracle.py)
- **GCV-09.** Develop estimator and oracle controls first at Tₑ/Tᵢ = 10,
  where the continuum check gives a substantial damping separation from
  the Boltzmann response. At Tₑ/Tᵢ = 1 the mode drops by a factor e in about
  0.37 periods at kλ_De = 0.1. Calibrate noise and fit bias using independent
  signals before attempting that case. Derive the production discrete
  susceptibility so numerical damping can be identified separately.
  Apply the reviewed precision requirement to every declared gate member.
  [Ion-acoustic test card](PHASE3_DESIGN.md#72-test-card-gcv-09-roadmap-label--ion-acoustic-wave-with-electron-landau-damping)
- **GCV-08.** Establish energy closure in short paired controls before
  committing the long campaign. Freeze species-resolved thermal drift and
  secular-rate ceilings from the intended physics and run duration. Bulk
  energy, parallel and perpendicular thermal changes, the recorded W_GL
  correction-energy channel and the unexplained energy ledger should all be available. A small
  total-energy closure error can coexist with substantial transfer into
  thermal channels. [Thermal noise test card](PHASE3_DESIGN.md#73-test-card-gcv-08-roadmap-label--thermal-noise-and-finite-grid-heating)

### 6.6 Put the open decisions in one review packet

| Review | Recommended starting point | Evidence required to settle it |
|---|---|---|
| GCV-11 v3 freeze | Default CPU first, exact oracle for small systems, certified production E and Poisson records | Enclosure controls, six historical misses and required backend scope |
| G-3a | Provisional ion-only relocation and consistent pinned layer | GCV-14 M, first-layer control, actual limited gains, paired transport and independent ceilings |
| G-3c and GCV-25 | C3 first in periodic boxes, separate bounded route | Evolved original systems, physical mode action, certified solutions and measured work including setup and communication |
| Wave and heating freezes | Existing criteria, declared physical fixture, separate calibration and scoring | Positive signal floors, justified numeric and statistical budgets, and held-out cases or seeds where applicable |
| Release review | Class-by-class evidence and the existing D1 decision | Same-source predecessor and Phase 3 results, required regressions and each unresolved class limitation |

List the proposed fixture, numeric bound, support analysis and fault
controls together at each review. The evidence above supports development
choices now. Later freezes depend on the measured cases and the declared
physical requirements. In each implementation, document the solved
equations, units and time levels, numerical algorithm, ownership at MPI
boundaries and typed exit paths beside the code that uses them.
