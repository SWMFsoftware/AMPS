# Phase A4 plan: both branches and many particles sharing finite wave bins

Written 2026-11-29. **A4 closed on 2026-12-04.** All seven A4 cases passed in all four required layouts. The [A4 closure record](../../../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/CLOSURE.md) records builds, comparisons and mutation detectors.
The user accepted decisions D1–D7 (section 9) on 2026-11-29. Implementation
starts only on an explicit request and after the A3 exit gate. The acceptance
values of section 7 are frozen by task A4.8 before the engine runs that use
them, in two parts: A4.8a for the routine tests FWE17–FWE21 and FWE23, and
A4.8b for FWE22 (section 6). Section 11 records the thirteen revisions and
the chronology of the A4.8a review and A4.8b freeze. Decisions D1–D7 are
unchanged apart from the D4 amendment in section 9. This plan expands row A4 of
[SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md](SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md)
section 5, which requires each later Track A phase to have its own detailed
plan and approval before work starts. Implementation can start only after the
A3 exit gate
([A3_TWO_BIN_INTERFACE_PLAN.md](A3_TWO_BIN_INTERFACE_PLAN.md) section 8).

| Item | Reference |
|---|---|
| Entry condition | A3 gate: FWE10–FWE16 PASS (strict, ASan/UBSan, native one and two ranks), FWE01–FWE09 byte-identical, every A3.9 planted defect detected |
| Design sections | [FINITE_WAVE_ENERGY_COLLISION_DESIGN.md](FINITE_WAVE_ENERGY_COLLISION_DESIGN.md) section 2.1 (other-branch orbit change), section 3 (finite weights), section 4 item 4, section 6 (event time and shared bins), section 7 (energy and momentum), section 8 rows "Two branches sharing waves" and "Finite weight sequence", section 9 (d), section 10 decision 2 |
| Roadmap | [development_requirements.json](../development_requirements.json) DEV11 and CP05 (partial / not-assessed, unchanged by this plan), Q04 (finite wave budgets) |
| Planning computations | [a4_shared_waves_reference.py](a4_shared_waves_reference.py), written from this document only. It does not include or call any srcSEP code. All numerical values in section 5 come from it. The twelfth revision's remainder-rule values (section 7, FWE22) come from [a4_w1_remainder_rule.py](a4_w1_remainder_rule.py). It reads the archived A4.8 attempt-1 receipt [a4_w1_rejected_calibration.json](a4_w1_rejected_calibration.json) and also calls no srcSEP code. |

Notation follows the A2 and A3 plans:
- Plasma-frame momenta are `(p_par, p_perp)`, with total energy `E` and
  kinetic energy `K`.
- Branch `sigma` takes the values `+1` (along B) and `-1` (against B), with
  wave speed `u_sigma = sigma v_A` and `Gamma = (1 - v_A^2/c^2)^(-1/2)`, the
  same for both branches.
- `E'_sigma`, `p'_sigma` and `zeta_sigma` are a particle's wave-frame energy,
  momentum magnitude and pitch for branch `sigma`.
- `W_(sigma,h,k)` is the magnetic energy [J] of branch `sigma`, helicity `h`
  and k bin `k`.
- Particle `i` has statistical weight `w_i` [physical particles], and
  `a_(i,sigma) = w_i Gamma u_sigma p'_(i,sigma)/2` [J per unit pitch], which is
  signed through `u_sigma`.

## 1. Scope

A3 qualified one particle on one branch. A4 adds the two remaining couplings
of the closure:

1. **Both branches on one particle.** A particle scatters on both
   propagation branches in one common plasma-frame phase space. Each event
   moves it along one branch's elastic orbit, which changes its orbit for the
   other branch. That orbit must be rebuilt from the new phase point (design
   section 2.1).
2. **Many particles sharing bins.** All particles of a frozen cell share the
   four spectra. Every event changes one bin, so every particle whose rates
   read that bin must be re-rated from the accepted wave state (design
   section 6).
3. **An exact multi-particle event clock.** Per-particle residual optical
   depths re-anchored at rate changes, as user decision 2 of 2026-11-28
   selected (design section 10).
4. **Exact references.** Small master equations: an exactly solvable lattice
   system and exact event trees.
5. **Weight convergence.** At fixed represented density, with
   `sum_i w_i^2 -> 0`, the finite-weight fluctuations must vanish at the rate
   the linear-noise approximation predicts, and the mean must converge to the
   mean-field (Kurtz) limit of the same discrete generator.
6. Seven tests, FWE17–FWE23 (decision D1).

Two physical consequences become testable for the first time:
- **Energy diffusion.** One branch already changes the plasma-frame energy,
  but only along its orbit: `Delta E = u_sigma Delta p_par`. Its `(p_par, E)`
  diffusion matrix has rank one, and `E` stays within the orbit's range. With
  both branches active the matrix has full rank, so energy diffuses
  independently of `p_par` (second-order Fermi acceleration; section 3.2).
- **Crossing a branch's 90-degree gap.** A particle can cross branch
  `sigma`'s gap by moving on branch `-sigma`. Branch `sigma` is then inactive
  while the particle is in its gap, and afterwards resonates with the other
  helicity. A3 showed that one branch alone never crosses its gap.

**Not in A4:**
- material/WKB chronology, outer splitting and the continuum
  phase-population reference of design section 5 (A5);
- two-branch weight convergence against a continuum reference (A5, decision
  D3);
- native publication (A6);
- the `abs(zeta) = 1` boundary (A3 decision D4);
- any spontaneous or thermal wave source.

The engine stays private: it stages a cell-local result and publishes nothing.

## 2. State, invariants and the joint generator

### 2.1 Common phase space and the two orbits

A particle is stored by its plasma-frame momenta. Its orbit for branch `sigma`
follows from the exact Lorentz map (design section 2):

```text
E'_sigma     = Gamma (E - u_sigma p_par)
p'_par,sigma = Gamma (p_par - u_sigma E/c^2),   p'_sigma = hypot(p'_par,sigma, p_perp)
zeta_sigma   = p'_par,sigma / p'_sigma                                           (2.1)
```

A step of branch `sigma` (the A3 kernel on that orbit) preserves `E'_sigma`
and `p'_sigma`. Along the orbit, `p_par` and `E` are **affine** in
`zeta_sigma`:

```text
p_par = Gamma (p'_sigma zeta_sigma + u_sigma E'_sigma/c^2),
E     = Gamma (E'_sigma + u_sigma p'_sigma zeta_sigma),
Delta p_par = Gamma p'_sigma Delta zeta_sigma,      Delta E = u_sigma Delta p_par.     (2.2)
```

With `C_sigma = E - u_sigma p_par = E'_sigma/Gamma`, a step on branch `sigma`
leaves `C_sigma` unchanged and changes the other branch's invariant by

```text
Delta C_(-sigma) = Delta E - u_(-sigma) Delta p_par = (u_sigma - u_(-sigma)) Delta p_par
                 = 2 u_sigma Delta p_par.                                       (2.3)
```

So every event changes the other branch's orbit (`E'`, `p'`, `k*`, `J`, the
canonical edges and the per-bin `A0`-weighted coefficients).

### 2.2 Spectra, bins and branch activity

**Resonance scale.** As in A3 (A3 plan section 2.2), each branch's orbit
defines `k*_sigma = |q| B Gamma_sigma/p'_sigma` (RC `ResonanceScale`). That is
the resonant wavenumber at `|zeta_sigma| = 1`, so
`k_res = k*_sigma/|zeta_sigma|`. Every fixture's k edges are stated in these
units, on the source's orbits.

The four arrays `W_(sigma,h,k)` share the k edges. For branch `sigma`, the A3
`PrepareSupport` maps them to that orbit's pitch line. The helicity follows
the sign of `zeta_sigma` and the charge. At a given phase point, branch
`sigma` is:

- **active** if `zeta_sigma` lies in a populated connected component of that
  branch (A3 sections 2.2 and 4.1). Its rates are then the A3 rates.
- **inactive** if `zeta_sigma` lies in a zero-power interval of that branch:
  its 90-degree gap, an empty band, or outside its pitch support. Its rates
  are then zero, and this is **not** an error.
- **stopped** if an event of that branch has landed on the branch's
  validation-only stop (below). Its rates are zero, and it reads no bins.

A3's InvalidInput for a declared start in a zero-power interval stays the
right answer for single-branch preparation. The A4 particle record instead
asks for the branch activity and receives a typed **Inactive** result
(decision D7). A particle with both branches inactive has zero total rate;
its clock is paused.

**Validation-only stops in the two-branch record.** A stop is a branch-local
state, not a particle state.
- **Declaration.** A stop is declared per particle and branch as a value
  `zeta_stop` of that branch's pitch. It is a truncation end exactly as in A3:
  a step toward it that is closer than `h` lands on it.
- **Latch.** Only an event of that branch that lands on `zeta_stop` stops the
  branch. The stopped status is a latch in the particle record:
  - It survives every later rebuild of that branch's orbit. The orbit is still
    rebuilt after the other branch's events (2.4), so the record and the
    canonical-pseudomomentum ledger stay exact, but the stopped branch keeps
    zero rate and reads no bins.
  - It survives cuts and restarts (4.7), and nothing clears it within a run.
- **Crossing by a rebuild.** While the branch is not stopped, a rebuild that
  would carry its pitch onto or across `zeta_stop` is **InvalidInput**: a
  declared stop must be reached by its own branch's event. The event is
  rejected under 4.6, and the stop is never crossed silently.
  If the rebuilt pitch is still strictly inside the declared stop but its
  connected resonant component now reflects before reaching that stop, the
  current stencil reflects at the component boundary. The declaration
  remains in the particle record and is checked at the next rebuild.
- **Branch stop and particle absorption.**
  - A stopped branch contributes zero to `Q_i`, has no marks, and leaves the
    dependency sets of its bins (4.1).
  - The particle is **Absorbing** only when every branch it has is stopped.
    G1 and W1 particles have one branch, so a stop absorbs them, as in A2.
  - A particle with one stopped branch and a live other branch is a live
    particle. F-edge's particle A after its event is the test case (5.5,
    committing variant).

**Branch states.** One table governs preparation (4.2), the dependency index
(4.1), orbit rebuilds (2.4) and restarts (4.7):

| Property | Active | Inactive | Stopped |
|---|---|---|---|
| Preparation (4.2) | A3 `PrepareMultiBinStep` | bypassed: zero rates, no A3 call | bypassed: zero rates, no A3 call |
| Bins read | its target bin, or both one-sided bins at an edge | none | none |
| Contribution to `Q_i` and the marks | its A3 rates | zero | zero |
| Member of dependency sets (4.1) | of every bin it reads | no | no |
| After a rebuild of its orbit (2.4) | re-evaluated on the new orbit | re-evaluated on the new orbit | stays stopped (latch) |
| After a cut or restart (4.7) | restored | restored | restored, latch included |
| Possible changes within a run | to inactive (a rebuild, or its bin depleted), or to stopped (its own event lands on its stop) | to active, only through a rebuild after its own particle's other-branch event | none |

An inactive branch needs no re-rating by other particles. Its gap and pitch
support depend only on its own particle's state. An empty band never refills,
because no step enters it (A3's reflecting rule), and a depleted bin is
empty from then on.

### 2.3 Transfer and the two exact cell invariants

An event of particle `i` on branch `sigma` debits one bin `beta` of that
branch:

```text
Delta K_i = u_sigma Delta p_par,i,        Delta W_(sigma,beta) = -w_i Delta K_i / 2.    (2.4)
```

Summed over the cell, two quantities are conserved exactly, pathwise:

```text
energy:                     sum_i w_i K_i + 2 sum_(sigma,beta) W_(sigma,beta)                = const,
canonical pseudomomentum:   sum_i w_i p_par,i + sum_(sigma,beta) 2 W_(sigma,beta)/u_sigma   = const.   (2.5)
```

Because `u_+ = -u_- = v_A`, the two **branch totals**
`W_sigma = sum_(h,k) W_(sigma,h,k)` are functions of the particle totals
alone. With `Delta K_tot = sum_i w_i Delta K_i` and
`Delta P_tot = sum_i w_i Delta p_par,i`, counted from the start:

```text
W_+ = W_+^0 - (Delta K_tot + v_A Delta P_tot)/4,
W_- = W_-^0 - (Delta K_tot - v_A Delta P_tot)/4.                                     (2.6)
```

- Equation 2.6 holds for any number of particles, bins and events. It is an
  exact cell audit: the stored branch totals must satisfy it within the
  operand bounds of all events.
- Within one branch, the split among its bins depends on the history, not on
  the current state. The per-bin anchors of A3 section 2.3 therefore remain
  necessary.
- The prescribed-background receipt at the adopted MHD order,
  `Delta P_background = -sum_i w_i Delta p_par,i b` (design section 7), is
  recorded separately. It is never added to the canonical audit.

### 2.4 Orbit rebuild and anchor rebasing

After an event of particle `i` on branch `sigma`:

1. **Branch `sigma`** keeps its orbit (`E'_sigma` and `p'_sigma` are
   unchanged). Its A3 context and per-bin anchors update as in A3.
2. **Branch `-sigma`** is rebuilt from the particle's **new stored momenta**:
   RC `PrepareOrbit`, then A3 `PrepareSupport` with the declared start
   `zeta_(-sigma)` of the new orbit, which may be active or inactive.
   - The anchors of every `-sigma` bin are rebased to
     `(zeta_(-sigma), B_(-sigma,beta))`, using the bin's **two-term budget**
     `B` of section 2.5 and never the rounded binary64 `W`. This is exact,
     because a `sigma` event does not change any `-sigma` budget.
   - The rebuilt orbit must satisfy 2.3 within operand roundoff. It is rebuilt
     from rounded momenta, so its canonical edges may differ by ULPs from an
     exact-arithmetic orbit. That is acceptable, because the orbit is new and
     is then pinned until the next `sigma` event.
3. **Other particles** do not change their orbits. Only their rates may change
   (section 4.5).

### 2.5 Shared-bin arithmetic and exact exhaustion

Each bin's energy is shared by every particle that reads it, and each reader
keeps a private affine anchor for it along its own orbit. Binary64 storage
alone cannot reproduce exact exhaustion.
- **The failure (first review).** A review probe drove the A3 kernel through a
  reachable G1 sequence: particle A plus seven times, A minus, A plus, B plus.
  The integer reference gives exact depletion there. B's anchor had been
  rebased from the rounded binary64 energy, so B's last draining step left
  `9.40e-27 J` (`4.5e-17` of one quantum) at `zeta = 0.53125`, and both
  particles' next preparations returned Unresolved. Under the transactional
  rule of 4.6, that would reject a depletion event that is exact in the model.
- **A tolerance does not fix it (second review).** Treating every residual
  inside an uncertainty band as zero would silently absorb genuine positive
  residuals. Evaluating at a nominal target past the depletion root would also
  accept an overlong jump with a negative residual. Neither may happen.

The rule is therefore:

1. **Precise shared budget.** Each bin keeps its budget `B` as an
   unevaluated sum of two long doubles, `B = B_hi + B_lo`, with about 128
   significand bits.
   - **Why long double alone is not enough.** A3 computes the constraint `a` in
     long double: `a - binary64(a) = -3.0e-25 J` for the G1 fixture. So
     `a h n` needs about `64 + log2(n)` significand bits. A single long-double
     budget already rounds the first G1 drain by `-1.26e-29 J` (third review's
     probe).
   - **Updates.** Each event subtracts its transfer `a_i Delta zeta_i` using
     error-free transformations: an fma-based exact product and an exact
     two-term sum, followed by renormalisation. The bin also keeps `e_B` [J],
     the sum of the rounding errors actually committed, and an exactly
     representable update adds zero.
   - **Readers.** The published binary64 `W` is the rounding of `B`. Every
     reader is rebased from the same pair `(B_hi, B_lo)`: the firing particle,
     the re-rated particles, and the branch rebuilt after an orbit change
     (2.4). The A3 anchor therefore holds a two-term energy (task A4.1).
   - **Arithmetic contract.** One contract covers every update and every
     comparison:
     - A product `abs(a) Delta` is formed exactly as `p_hi + p_lo` by an
       fma-based error-free product. It is exact for long-double operands
       away from underflow, which the bin and orbit checks guarantee.
     - Sums use the error-free two-sum. An update `B - p` is formed exactly as
       a four-term expansion and then renormalised to two non-overlapping
       terms.
     - When renormalisation discards a tail, the tail's magnitude is added to
       `e_B`, so `e_B` is an **outward** bound on the difference between the
       stored pair and the exact budget. Nothing is discarded silently.
     - A comparison forms `R = B - abs(a) d` the same way, as an exact
       four-term expansion. Its sign is decided on that expansion; if the
       expansion had to be truncated, the truncated tail is added to `e_B` for
       that comparison.
     - In the G1 fixtures no tail is ever discarded, so `e_B = 0` and every
       ordering is decided exactly.
2. **Root ordering by the energy residual, before any division.** For a
   draining candidate at distance `d` (the nominal step, or the distance to
   an edge or stop), the firing particle forms
   `R = B - abs(a_i) d` exactly, with the same error-free transformations. A
   rounded `B/abs(a_i)` can equal `d` while a genuine positive residual
   remains, so the ordering is never decided on the quotient.

   | Residual | Outcome |
   |---|---|
   | `R < -e_B` | The root lies inside the step: depletion target at the root, under the A3 contract. Its pitch is placed by the division only after the ordering is decided, under the root-interval rule below. |
   | `R > e_B` | The root lies beyond: nominal target, and a genuine positive residual is stored |
   | `R = 0` exactly, with `e_B = 0` | Exact exhaustion at the target: `W = 0` exactly, re-anchored with zero uncertainty |
   | otherwise: `abs(R) <= e_B` with `e_B > 0` | The ordering is ambiguous at the budget's precision: Unresolved before commit (4.6) |

   No residual is ever set to zero by a tolerance.
   - **"No step past the root" refers to the unrounded physical step.** When
     the root lies inside the step, the nominal or edge target is never
     accepted.
   - **The stored pitch may round to either side.** A depletion target's
     stored pitch is a rounding of the root, and it may lie before or past
     the exact root, as A3's depletion contract allows (A3 plan section 2.3).
   - The difference is carried in the magnetic ledger's depletion-roundoff
     term.

   **Root interval.** A certain ordering does not make the stored root pitch
   certain. With `e_B > 0` the true budget lies anywhere in
   `[B - e_B, B + e_B]`, so the root distance lies in
   `[(B - e_B)/abs(a_i), (B + e_B)/abs(a_i)]`. The two ends are evaluated with
   outward rounding.
   - **Commit** only if both ends give the same stored binary64 pitch and the
     same destination: the same bin, the same edge or stop classification and
     the same Absorbing status. The particle then lands on that common pitch,
     and `W = 0` exactly.
   - **Ledger.** The worst-case energy discrepancy over the interval, the
     largest value of `abs(abs(a_i) (stored step) - B_true)` for `B_true` in
     `[B - e_B, B + e_B]`, is the magnetic ledger's **depletion-roundoff
     term**. It replaces A2's `exactDepletionError`, which is the same
     quantity at `e_B = 0`. It covers a stored pitch on either side of every
     possible root. Since every root must round to the same binary64
     `zeta_stored`, this allowance cannot exceed
     `abs(a_i)/2 * max(zeta_stored - zeta_prev, zeta_next - zeta_stored)` [J],
     where the two neighbours are adjacent binary64 pitches. The event
     audit also enforces that cap before accepting a zero budget.
   - **Halving.** Each positivity retry recomputes the root ordering for
     its own geometric proposal. At `zeta = -0.99`, `h = 1/32`, and
     `B = abs(a_i) * 0.03`, FWE18 checks that the rejected draining trial
     cannot mark its accepted half-step as depletion. The half-step leaves
     `B' = B - abs(a_i) h/2 > 0`.
   - **Otherwise** the preparation returns Unresolved, and the event is
     rolled back (4.6).
   - With `e_B = 0` the interval is a point, and the rule reduces to the A3
     contract (item 4).
   - **Example.** It is constructed for FWE18.
     - Take `zeta = 0.5`, a step `+h` with `h = 1/32`,
       `abs(a) = 6.652924801991912e-9 J`, `B = abs(a) (1/64 + 2^-54)` and
       `e_B = abs(a) 2^-60 = 5.8e-27 J`.
     - Then `R = -1.04e-10 J` is far below `-e_B`, so every possible root
       lies strictly inside the step.
     - Yet the root interval contains the binary64 midpoint
       `0.515625 + 2^-54`. Its ends round to `0.515625` and to the next
       double, so the preparation is Unresolved.
     - With `B = abs(a) (1/64 + 2^-56)`, both ends round down to
       `0.515625`, before the exact root. That case commits, with a
       depletion-roundoff term of `9.81e-26 J`.
     - **Mirrored companion.** With `B = abs(a) (1/64 - 2^-56)`, both ends
       round up to `0.515625`, past the exact root. That case also commits,
       with the same `9.81e-26 J` term. The eleventh review's live-kernel
       probe confirmed that A3 stores such a root at `0.515625` and depletes
       the bin.
     - The planning script's `run_root_interval` reproduces all three
       cases.
3. **G1 is exact.** Every G1 transfer is `+-a h`, with `a` a long double and
   `h = 2^-5`. With `abs(n) <= 2^11`, `a h n` fits the two-term budget
   exactly, so `e_B = 0` throughout and the review sequence reaches `R = 0`,
   and `B = 0`, exactly at the lattice node.
4. **Reduction to A3.** For a single reader with an exact anchor, `B` is the A3
   anchor value and `e_B = 0`, so the rule is exactly the A3 three-case
   contract (A3 plan section 2.3). A3's root `2^-56` beyond an edge stays a
   genuine residual.
5. **Regressions in FWE18:**
   - **Exact zero.** The review sequence, replayed with forced marks, reaches
     `W = 0` exactly with no Unresolved.
   - **Genuine positive residual inside the old binary64 band.** A constructed
     budget `B = a h + rho`, with `rho = 1e-26 J`. That is below half an ULP of
     the binary64 value (`1.3e-26 J`) but far above the long-double
     resolution (about `2e-29 J`). The draining step of length `h` must store
     a positive residual, not zero. The typed outcome of the next preparation
     is frozen by A4.8.
   - **Ambiguous ordering.** A constructed budget with `e_B > 0` whose root
     interval contains the target returns Unresolved before commit, with
     nothing changed.
   - **Integer budget.** Along every G1 Monte Carlo path, at every event,
     `B = W0 - a h n_net` exactly and `e_B = 0`, evaluated in the two-term
     representation.
   - **Quotient trap.** A constructed budget for which the rounded
     `B/abs(a)` equals `d` while `R > 0` must keep the positive residual. A
     test that compares the quotient would wrongly report exact exhaustion.
   - **Root-pitch ambiguity.** The root-interval example above, with `R <
     -e_B` but its ends rounding to adjacent pitches, returns Unresolved. The
     4.6 rollback table is then bitwise unchanged.
   - **Root interval in one rounding cell, on both sides.** The companion and
     the mirrored companion each commit at `0.515625` with `W = 0`. In one
     the stored pitch lies before the exact root, in the other past it. Each
     records the interval's worst-case discrepancy as its depletion-roundoff
     term.
   - **Halving.** The halving case of the root rule above: `zeta = -0.99`, `h = 1/32`,
     `B = abs(a) * 0.03`. The full step reaches the root and fails edge
     positivity. The accepted half-step must keep `B' = B - abs(a) h/2 > 0`
     with no depletion flag and a zero depletion-roundoff term. A forged
     depletion of that residual must be rejected by the cap above.

### 2.6 Joint generator

Let `x` be the cell state: every particle's momenta and every bin. For each
particle `i` and branch `sigma`, the A3 kernel supplies the targets and rates
`q_(i,sigma)^+-` at `x`, with zero rates for an inactive branch. The cell
generator is

```text
L F(x) = sum_i sum_sigma sum_(+-) q_(i,sigma)^+-(x) [ F(T_(i,sigma,+-) x) - F(x) ],
Q_i(x) = sum_sigma (q_(i,sigma)^+ + q_(i,sigma)^-),                                    (2.7)
```

where `T` applies the staged event: particle `i` moves along orbit `sigma` and
one bin changes by 2.4. For each particle, its continuum limit is
`L_i = sum_sigma L_(i,sigma)`, the A3 single-branch operators with shared,
time-dependent `W`.

## 3. Mathematics

### 3.1 Exactness of per-particle clocks with re-rating

Give each particle an independent sequence of `Exp(1)` thresholds. Particle
`i` fires when its integrated hazard `Lambda_i(t) = integral Q_i(x(s)) ds`,
counted since its last event, reaches the current threshold. Between cell
events every `Q_i` is constant. The next event is therefore particle
`argmin_i (t_now + tau_i/Q_i)`, where `tau_i` is its residual optical depth.
This is the random time-change representation of the CTMC with generator 2.7
(Ethier and Kurtz, *Markov Processes*, chapter 6, section 4). It is exact
provided that:

1. **Marks are drawn at expiry.** The branch and direction come from
   `q_(i,sigma)^+-/Q_i` at the firing instant. Choosing them when the
   threshold is drawn (control K2) is wrong once another particle changes the
   rates in between.
2. **Re-rating subtracts the integrated old hazard.** At a rate change,
   `tau_i <- tau_i - Q_i,old (t - t_anchor)` is evaluated from the anchor, and
   the new deadline is `t + tau_i/Q_i,new`. This is the A2 anchored clock.
   Keeping the old deadline (control K1) is wrong.
3. **An unchanged rate keeps its deadline.** A particle whose `Q_i` did not
   change keeps its anchor and deadline bitwise, so cut and restart stay
   reproducible.
4. **A zero rate pauses the clock** and keeps the residual.
5. **Ties and zero residuals (finite-precision contract).** In exact
   arithmetic ties have probability zero, so none of these rules changes the
   law. They make the floating-point engine deterministic and restartable.
   - **Due by stored deadline.** After an event at time `t`, a particle whose
     **stored** deadline is `<= t` is **due**, whatever residual its anchor
     recomputes. A tie can leave a positive recomputed residual: the second
     review's probe found equal stored deadlines `1.142857142857142857127`
     with a residual of `1.08e-19`, and re-anchoring reproduced the same
     timestamp. A test on the recomputed residual would miss that tie.
   - **Due by resolution.** A re-anchored deadline `t + tau_res/Q_new` that
     does not exceed `t` at the clock's precision also makes the particle due
     at `t`.
   - **Positive rate.** Due particles with positive re-rated rates fire at `t`,
     in key order, before any later deadline. Each uses its current rates for
     the mark, and draws its next depth only after it fires.
   - **Zero rate.** A due particle whose re-rated rate is zero stays due and
     **paused**. It fires at the first later event time at which its rate
     becomes positive; under the stimulated law that cannot happen after its
     bins have emptied.
   - **Clock state.** The A2 clock requires a positive residual and a strictly
     future deadline, so the A4 clock adds this explicit due state: armed,
     residual zero, deadline `t`, and a paused flag.
   - **Cutoff:** a due event, or an event whose deadline equals the cutoff,
     fires before the cut returns, as in A2. A due-paused particle does not
     fire.
   - **Restart:** the due and paused states and their key order persist across
     cuts, so a restart at `t` reproduces the uninterrupted sequence.

Redrawing a fresh threshold at every rate change would also be exact in law,
by memorylessness. It would break the persisted-residual contract and the
replay of a fixed realization, so it is not used.

### 3.2 Common-chart moment identities

Equation 2.2 makes `p_par` and `E` affine along each orbit. The plasma-frame
jump moments are therefore **exact** transforms of each branch's signed pitch
moments, `M1_sigma = sum_(+-) q Delta zeta` and
`M2_sigma = sum_(+-) q (Delta zeta)^2`:

```text
sum q Delta p_par         = sum_sigma Gamma p'_sigma M1_sigma
sum q (Delta p_par)^2     = sum_sigma Gamma^2 p'_sigma^2 M2_sigma
sum q Delta E             = sum_sigma u_sigma Gamma p'_sigma M1_sigma
sum q (Delta E)^2         = sum_sigma u_sigma^2 Gamma^2 p'_sigma^2 M2_sigma
sum q Delta p_par Delta E = sum_sigma u_sigma Gamma^2 p'_sigma^2 M2_sigma                (3.1)
```

The pitch moments depend on the **stencil type**, and FWE17 computes them
independently for each:

| Stencil | `M1` | `M2` |
|---|---|---|
| Interior (A2 moment matching, any `h_-`, `h_+`) | `b` | `2 D` |
| Transmission edge (A3 rule 4.1) | `[2 (D_+ - D_-) + b_+ h_- + b_- h_+]/(h_+ + h_-)` | `[(2 D_+ + b_+ h_-) h_+ + (2 D_- - b_- h_+) h_-]/(h_+ + h_-)` |
| Reflecting node (A3 rule 4.3) | `+-2 D_in/h_in`, with the sign of the inward direction | `2 D_in` |
| Inactive branch | 0 | 0 |
| Stopped branch | 0 | 0 |

At an edge the first moment is not `b`. For example, with `D_- = 1.3`,
`D_+ = 0.4`, `h_- = 0.02`, `h_+ = 0.007` and `beta = -2.7`, `M1 = -68.38`
while `b_+ = -1.08`. The scheme matches `b` and `2D` only on smooth stencils.

The `(p_par, E)` diffusion matrix of 3.1 is a sum of rank-one terms,
`Gamma^2 p'_sigma^2 M2_sigma (1, u_sigma)(1, u_sigma)^T`.
- **One active branch** already gives plasma-frame energy variance, but with
  rank one: `Delta E = u_sigma Delta p_par`, and `E` stays within that orbit's
  range.
- **Both branches active:** the determinant
  `M2_+ M2_- Gamma^4 p'_+^2 p'_-^2 (u_+ - u_-)^2` is positive, so the matrix
  has full rank and energy diffuses independently of `p_par`. At interior
  stencils, `sum_sigma u_sigma^2 Gamma^2 p'_sigma^2 D_sigma` is the
  second-order Fermi coefficient.
- A4 verifies the identities. Validation of the resulting acceleration against
  a continuum solution belongs to A5.

### 3.3 Exact small-system references

**G1: shared bin on a lattice.** One branch, one bin, the aligned A3 lattice
and `N` particles.
- With one bin, the clamp identity of A3 extends to many particles:
  `W = W0 - sum_i a_i (zeta_i - zeta_i,0)`. The joint state is the tuple of
  node indices, and `W` follows from it.
- The state space is finite, because individual stops absorb a particle and
  `W = 0` absorbs every particle.
- The generator is assembled independently from the closed-form rates, and
  `P(t) = P(0) exp(Q t)` is evaluated by Krylov `expm` action, with a dense
  `expm` cross-check.

**G2 and G3: event trees with both branches.**
- Moves on the two branches do not commute, so their reachable phase points
  do not form a small lattice. The exact reference is therefore the **event
  tree**: every sequence of up to `n` events.
- Each node's state is computed independently with exact Lorentz maps and
  orbit rebuilds. The tree generator, with an overflow bucket for paths of
  more than `n` events, gives exact node probabilities at time `t`.
- G2 has one particle with both branches; G3 has two particles sharing both
  branches' bins.

**Statistical comparison.** The engine's Monte Carlo uses 65,536 keyed paths
and is compared with the exact law at fixed times on:
- the event-count distribution;
- the physical-state classes (depth and every particle's `p_par`), with six
  binomial standard errors per class whose expected count is at least 25, and
  the rest pooled;
- named observables: depletion probability, stop probabilities and the mean
  bin energy.

Deterministically, the engine's prepared rates must equal the independently
assembled generator entries at every visited state or node.

### 3.4 Weight convergence (mean-field and linear noise)

Hold the represented weight `w_tot = sum_i w_i` fixed and use `N` equal
weights `w = w_tot/N`, so that `sum_i w_i^2 = w_tot^2/N -> 0`. On the G1
lattice with one shared bin, write:
- `rho_j` for the fraction of represented weight at node `j`;
- `omega = W/(a_tot h)`, with `a_tot = w_tot Gamma u p'/2`;
- `q_j^+-(omega) = a_tot h omega kappa_j^+-`, where `kappa_j^+-` is the A2
  rate per unit `W` at node `j` (stimulated law; interior nodes only, since
  stops are absorbing).

Every event moves `1/N` of the weight by one node and changes `omega` by
`-+1/N`. The process is density dependent in Kurtz's sense. As `N -> infinity`:

```text
mean field:   d rho_j/dt = sum_k (rho_k q_(k->j) - rho_j q_(j->k)),
              d omega/dt = - sum_j rho_j (q_j^+ - q_j^-)      (the plus step drains),       (3.2)
linear noise: Var(omega_N) ~ Sigma_ww(t)/N,   dSigma/dt = A Sigma + Sigma A^T + B,
              B = sum_j sum_(+-) rho_j q_j^+- v_(j+-) v_(j+-)^T,   v_(j+-) = e_(j+-1) - e_j -+ e_omega.   (3.3)
```

- `A` is the Jacobian of the mean-field drift. `Sigma(0) = 0`, because all
  particles start at one node.
- The mean differs from 3.2 by `O(1/N)`.
- A finite-`N` realization can deplete the bin (sampling extinction) while the
  mean field stays positive. Its probability must fall with `N`, and design
  section 3 requires it to be reported separately from physical damping.
- Increasing `W0`, choosing a seed, or refining only the time step is not a
  substitute for this sequence.

## 4. Algorithm: the cell event engine

### 4.1 Data

- **Cell context.** The frozen background, the four stored spectra (binary64
  magnetic energies), the RC k edges and the control mode. The background
  epoch, volume, field direction and `v_A` are fixed for the collision-only
  interval (design section 2).
- **Particle record.** For each particle:
  - stable key, weight and stored plasma-frame momenta (binary64);
  - for each branch: the pinned orbit, the A3 support context, per-bin
    anchors, the declared stop if any, and either the prepared step
    (targets, rates, staged transfers), Inactive, or the stopped latch;
  - total rate `Q_i`, the A2 anchored clock, the keyed RNG stream state and
    the per-particle event index.
- **Dependency index.** For each bin, the particles whose prepared steps read
  it: the bin of a target, or a one-sided coefficient at an edge state. A
  stopped branch reads no bin, so its particle is not in the dependency sets
  of that branch's bins.

### 4.2 Preparation of one particle

For each branch, by the branch-state table of 2.2:
- **Inactive or stopped:** preparation is bypassed. The branch's rates and
  marks are exactly zero, no A3 routine is called, and it reads no bin.
- **Active:** call the A3 multi-bin preparation on that branch's context and
  state, with anchors rebased on the two-term budgets of section 2.5.

A3, committed in `41abac0`, provides this as `MultiBinContext`,
`MultiBinState`, `PrepareMultiBinStep` and `AdvanceMultiBin` in
`util/sep_finite_wave_jump.h`. `PrepareFiniteWaveStep` is the A2 one-bin entry
point.

`Q_i` is the sum of the branch rates. A typed Unresolved or InvalidInput from
either branch stops the engine (parent plan decision 7.6), and the
transactional rule of 4.6 applies.

### 4.3 Next event

Only **eligible** clocks take part in the selection. A clock is eligible when
it is armed with a positive rate, including a due clock whose re-rated rate is
positive.
- Due-paused clocks (3.1, item 5) and unarmed or zero-rate clocks are
  excluded.
- A due-paused particle keeps the smallest stored deadline indefinitely. If it
  were selected, it would block every later event in the cell.

The next particle is the eligible one with the smallest deadline, with ties
broken by the smallest key. If no clock is eligible, or the smallest eligible
deadline lies beyond the requested cutoff, every clock's `now` advances to the
cutoff with all anchors unchanged, and the engine returns.

### 4.4 Firing

Before any draw, the preparation checks the **combined four-mark
distribution** against the keyed RNG grid.
- The grid is `U = k 2^-53`, for `1 <= k <= 2^53 - 1`.
- With the fixed order of D6, the cumulative boundaries are
  `0 = C_0 <= C_1 <= ... <= C_4 = 1`, and outcome `m` is chosen when
  `C_(m-1) <= U < C_m`.
- Every outcome with a positive rate must own at least one grid point in its
  interval. Otherwise the preparation is Unresolved, with the transactional
  rule of 4.6.
- The marks of an inactive or stopped branch are exactly zero. They own no
  grid point and need none, so they never make a preparation Unresolved.
- The per-branch `JumpMarkIsRepresentable` checks are not enough. A branch
  whose total rate is below about `2^-53` of the other branch's has
  unreachable marks even when its own plus/minus split passes.

At particle `i`'s deadline:
1. Draw one uniform from its stream.
2. Choose `(sigma, direction)` by the cumulative current fractions
   `q/Q_i`, in the fixed order `(+, -)`, `(+, +)`, `(-, -)`, `(-, +)`
   (decision D6).
3. Apply the staged target of that branch and direction: the particle's
   momenta, one bin, and that bin's anchor.
4. Record the ledgers and increment the event index.

### 4.5 Re-rating from the accepted state

Within the same event:
1. **The firing particle.**
   - Rebuild its other branch (section 2.4).
   - Re-prepare both branches.
   - **Absorbing particle** (every branch stopped, 2.2): the clock is
     unscheduled with zero depth, as in A2, and nothing is drawn.
   - **Live particle:** draw a fresh depth from its stream. A branch-local stop
     does not unschedule the particle; the stopped branch only contributes
     zero to `Q_i`.
     - If the new `Q_i > 0`, the clock is armed at `t + tau/Q_i`. F-edge's
       particle A is the case: its plus branch stops, and its minus branch
       gives `Q_A = 0.976 1/s`.
     - If the new `Q_i = 0`, because every live branch is inactive or reads an
       empty bin, the fresh depth is paused (3.1, item 4). A later re-rating
       that gives a positive rate re-anchors it.
     - This differs from A2, which left a zero-rate firing particle
       unscheduled. Drawing at the firing keeps the law exact, because the
       `Exp(1)` threshold is independent of the future. It also means
       re-rating never draws, and no live particle is left without a depth.
       No A4 test requires A2's stream positions.
2. **Every other particle in the dependency set of the changed bin.**
   - Re-prepare only the changed branch. Its other branch reads different
     arrays.
   - If its stored deadline is at or before the event time, it is due
     (section 3.1, item 5), whatever residual it recomputes.
   - Otherwise, if the new `Q_j` differs, re-anchor from the old anchor and set
     the new deadline (3.1).
   - If it is equal bitwise, keep the clock bitwise.
   - If `Q_j` becomes zero, pause the clock with its residual.
3. **The dependency index** is updated, and re-rating runs in key order.
   Re-rating consumes no randomness.

### 4.6 Transactional event

An event and all of its re-ratings are staged on a private copy of the cell
(decision D5).
- **Commit.** If every preparation succeeds, the staged state replaces the
  cell state in one step.
- **Rollback.** If any preparation returns a typed failure, **Unresolved** or
  **InvalidInput**, the event is rejected and nothing staged is published.
  The rollback is atomic, and the engine then stops with that typed status.
  It restores:

  | State | Restored to its value before the event |
  |---|---|
  | Particles | momenta, both orbits, branch statuses and stop latches, anchors, prepared steps |
  | Bins | binary64 energies, two-term budgets `(B_hi, B_lo)` and their error bounds `e_B` |
  | Dependency index | every bin's reader set |
  | Clocks | anchors, residuals, deadlines, and the armed, paused and due states |
  | Streams | every RNG stream state and every per-particle event index |
  | Ledgers | every per-event and per-cell ledger entry |

- **Diagnostic.** The typed result names the **failure source**: the particle
  key, branch and stage of the first failing preparation, in the order of
  4.5 (the firing particle first, then the re-rated particles in key order).
  Examples:
  - Unresolved: a weak mark at an edge (A3 FWE15), an erased transfer, or a
    depletion root whose interval spans two stored pitches (2.5);
  - InvalidInput: a rebuild that would carry an unstopped branch across its
    declared stop (2.2).

A non-transactional engine (control K6) would publish a half-updated cell.

### 4.7 Cuts, restart and determinism

- The engine state persists across outer cuts and restarts: every record,
  clock, stream and bin, including each branch's declared stop and stopped
  latch. A cut only advances `now`.
- Each particle's stream is keyed by the campaign seed, the particle key, a new
  A4 operator ID and the per-particle event index. Order of arrival, thread
  and MPI rank never enter, and control K5 tests this.

### 4.8 Ledgers

The engine records:
- per event: the A2/A3 particle and magnetic audits of the one changed bin;
- per cell: the energy and canonical-pseudomomentum identities (equation 2.5),
  the branch-total identity (equation 2.6) and the background receipt;
- each within operand bounds accumulated over the events.

### 4.9 Complexity

An event re-prepares every particle sharing the changed bin, which is `O(N)`
for one shared bin. A weight-convergence ensemble therefore costs `O(N^2)`
events times re-ratings per unit time. That cost bounds the routine sizes in
section 5 (decision D4). For production (A6), a cell-wide total-hazard clock
is the design's alternative (design section 6). It would be a different
persisted schema and needs its own decision.

### 4.10 Forced replay and negative-control modes

**Forced replay (validation-study only).** A forced event names a particle and
either a mark or "drawn". It fires at the current engine time, and time does
not advance.
- The named particle's threshold is consumed as at a natural firing. A forced
  mark draws no uniform; a drawn mark takes it from the particle's stream.
- Preparation, staging, re-rating, the transaction of 4.6, the ledgers and
  the fresh-depth rule of 4.5 are the production path. Other clocks re-rate
  as usual, with no elapsed time.
- It is used by the forced sequences of FWE17 (F-gap), FWE18 (the review
  sequence) and FWE21 (F-edge's committing variant).

**Negative-control modes.** These are validation-study only, as the FWE07 and
A3 controls are:

| Control | Defect |
|---|---|
| K1 | Stale shared-bin rates: a particle keeps the total rate and deadline of its last own event, or of `t = 0` before its first event. It is never re-rated after another particle changes a bin. |
| K2 | Premature mark: branch and direction are chosen when the threshold is drawn |
| K3 | Single-branch clock: the hazard uses only the branch of the particle's previous event |
| K4 | Stale other-branch orbit: the other branch's rates are evaluated on the orbit from before the event. Its targets and transfers are still staged on the rebuilt orbit, so the ledger closes and only the rates are wrong. |
| K5 | Order-dependent RNG: streams keyed by processing order instead of particle key |
| K6 | Non-transactional failure: a re-rating failure leaves a partially updated cell |
| K7 | Branch stop taken as absorption: a branch-local stop unschedules the whole particle, as A2's destination rule did for a one-branch particle |

## 5. Fixtures and pre-run values

All fixtures use the A2 orbit source:
- proton, plasma-frame speed `2e7 m/s` at pitch 0.4;
- `B = 5e-9 T`, `v_A = 4e5 m/s`, `V = 1e6 m^3`;
- `w = 1e6` per particle unless stated.

For this source, `zeta_+ = 0.3829994268` and `zeta_- = 0.4165980969`. Both
are right-handed resonances for a proton.

### 5.1 G1: particles sharing one bin

- **Configuration.** Branch along B, the A2 bin `[k*, 8k*]`, lattice
  `h = 1/32` on `[1/4, 3/4]` (17 nodes), individual stops at both ends, and
  every particle starting at `1/2`. With `N = 2`, `W0 = 8 a h = a/4`, so every
  event changes `W` by one eighth of `W0`. `W = 2.079039e-10 J` per quantum.
- **Size.** 253 reachable joint states; the initial total rate is
  `0.1101626 1/s`.
- **Accuracy.** Krylov and dense `expm` agree to `1.1e-15`.

| `t` | `P(depleted)` | `P(particle 1 at r)` | `P(particle 1 at l)` | `E[W]/(a h)` |
|---|---|---|---|---|
| `181.550 s` (`20/Q0`) | 0.002700 | 0.000346 | 0.092153 | 9.182452 |
| `726.199 s` (`80/Q0`) | 0.110881 | 0.044720 | 0.397287 | 11.440249 |

**Control K1 (stale shared-bin rates).** This is solved exactly as a 6,577-state
augmented chain whose state records each particle's last-seen energy. It
raises the depletion probability to 0.005852 and 0.127985, which is 15.5 and
13.9 binomial standard errors at 65,536 paths. Stale rates keep a particle's
hazard too high after the other particle has drained the bin.

**Three particles** (`W0 = 12 a h`; 4,549 reachable states; initial total rate
`0.2478659 1/s`). Every event re-rates two others.

| `t` | `P(depleted)` | `P(particle 1 at r)` | `E[W]/(a h)` |
|---|---|---|---|
| `80.689 s` | 0.000009 | 0.000094 | 13.167628 |
| `322.755 s` | 0.011369 | 0.029946 | 16.192919 |

### 5.2 G2 and G3: event trees with both branches

- **Configuration.** One k bin per branch, `[min(k*)/2, 16 max(k*)]`, so that
  both orbits stay inside one bin for every tree path. Each branch's bin
  starts with 8 of its own quanta `abs(a_sigma) h`, and `h = 1/32`.
- **G2.** One particle, depth 6 (5,461 nodes), `t = 2/Lambda_0 = 28.6486 s`
  with `Lambda_0 = 6.981134e-2 1/s`.
  - `P(k events)` for `k = 0..6` and `>6`: 0.135335, 0.269824, 0.266759,
    0.177258, 0.090508, 0.038484, 0.014419 and 0.007413.
  - The first event is on the + branch with probability 0.528987.
  - Over every node, the energy and canonical-pseudomomentum identities close
    to `3.8e-26` and `2.2e-29` of one event's transfer (exact arithmetic, 30
    digits).
- **K3 (single-branch clock).** The event-count law becomes 0.347158,
  0.376858, 0.188944, ...; the largest deviation is 158.5 standard errors, so
  it is detected statistically.
- **K4 (stale other-branch orbit).** The depth law moves by at most 2.5
  standard errors, and the state law by a TV distance of 0.0285 (largest
  single-state deviation 4.5 SE). Its ledger closes to `3.8e-26` of one event's
  transfer, the same as the correct engine. Its rates are wrong by about `h` in pitch, which the tree
  statistics barely see. K4 is therefore detected **deterministically** by the
  FWE17 rate identity after every other-branch event, not by FWE19's
  statistics.
- **G3.** Two particles sharing both bins, depth 4 (4,681 nodes),
  `t = 14.3243 s` with `Lambda_0 = 0.1396227 1/s`. `P(k events)` for
  `k = 0..4` and `>4`: 0.135335, 0.270014, 0.268633, 0.179024, 0.090589 and
  0.056404.
  - **K1 is invisible over so few events** (TV distance 0.0112; largest
    single-state deviation 1.7 SE), so G1 carries K1. These are the values
    after the review correction, in which a waiting particle keeps its `t = 0`
    rate until its first event.
  - **K2 (premature mark) is also invisible** (TV distance 0.0061; largest
    single-state deviation 1.7 SE). One event changes a branch's energy by an
    eighth, which moves the branch fractions by only a few percent before the
    mark is used.
  - K1, K2 and K4 are therefore detected **deterministically**, by
    constructed clock and mark scenarios (FWE20) and by the rate identity
    after every re-rating (FWE17, FWE18). G1 also detects K1 statistically,
    and G3 remains the law-level check of the full two-particle, two-branch
    engine.

### 5.3 F-gap: crossing the plus branch's 90-degree gap

- **Why G2 cannot be used.** With G2's cutoff `k_hi = 16 max(k*)`, at the plus
  branch's 90-degree point (`zeta_+ = 0`, reached along the source's plus
  orbit) the minus branch sits at `zeta_- = 0.04028164493`. That is inside its
  own gap (half-width `0.0624`), so both branches would be inactive.
- **Spectral edges.** One k bin per branch and helicity,
  `[min(k*)/2, 64 max(k*)]`. All four arrays are populated with 8 quanta
  each. The gap half-widths are `0.015625` (plus) and `0.0156123` (minus).
- **States and targets.** These are planning values; A4.8 freezes them from the
  stored canonical doubles.
  - **At `zeta_+ = 0`:** the plus branch is Inactive, and the minus branch is
    active (`zeta_- = 0.0402816449264`).
  - **The minus branch's stencil there is unequal.** A full step of `-h`
    (`h = 1/32`) would reach `zeta_- = 0.0090316449`, inside the minus
    branch's **own** gap. The A3 kernel therefore truncates it at that gap's
    reflecting edge, `zeta_- = 0.0156123182057`, so `h_- = 0.0246693267207`
    and `h_+ = 1/32`.
  - **Rates there.** The minus bin holds 8 quanta (`W_- = 1.664582233e-9 J`),
    giving `D = 4.898463145e-5 1/s`, `b = -1.220006181e-3 1/s` and
    `beta = -24.90589692`. The rates are `q_+ = 0.03884025695 1/s` and
    `q_- = 0.09865547765 1/s`; the symmetric formula would give a `q_-` 1.416
    times too small. Both numerators are positive (`2 + beta h_- = 1.38559`,
    `2 - beta h_+ = 2.77831`).
  - **The minus target** lands on the minus branch's reflecting edge. The
    plus pitch rebuilds to `-0.0246649156469`, outside the plus gap
    (`0.0156095`), so the plus branch is active and left-handed. The minus
    branch is now at a reflecting edge state (A3 rule 4.3).
  - **The plus target** (`zeta_- = 0.0715316449`) rebuilds the plus pitch to
    `0.0313150038`: active and right-handed.
  - The second review's probe reproduced the truncated landing, the rebuilt
    plus pitch and the plus target to all printed digits.
- **Forced trajectory through both helicities.** Two forced minus events,
  replayed with forced marks:

  | State | `zeta_+` | Plus branch | `zeta_-` |
  |---|---|---|---|
  | `S0` (plus target above) | `0.0313150037974` | right-handed | `0.0715316449264` |
  | `S1` after a full `-h` minus step | `3.0e-32` | inactive | `0.0402816449264` |
  | `S2` after the minus step truncated at its gap edge | `-0.0246649156469` | left-handed | `0.0156123182057` |

  Every step closes its ledgers, and the plus branch's activity and helicity
  must follow the table. In binary64 the return to `zeta_+ = 0` is not exact;
  A4.8 freezes the stored values.
- **FWE17** checks the activity, the helicity, the rates and the ledgers at
  these states and on the two crossing events.

### 5.4 W1: weight convergence

- **Configuration.** The G1 lattice and bin, with represented weight
  `w_tot = 1e6` held fixed and `N` equal weights `w = 1e6/N`. All particles
  start at `1/2`, and `W0 = a_tot/8` (`omega = 4`), so the mean field grows
  `W`: the drift `b < 0` moves particles toward lower `zeta`, where the
  energy goes to the waves. The times are `t_k = 5, 20, 80` in units of the
  initial single-particle mean holding time.

Mean field (3.2) and linear noise (3.3), integrated with `rtol = 1e-10`:

| `t` | mean-field `omega` | `N Var(omega)` (linear noise) | stopped weight fraction |
|---|---|---|---|
| `181.55 s` | 4.28025267 | 5.867880 | 0.006897 |
| `726.20 s` | 5.18294270 | 28.228221 | 0.242766 |
| `2904.80 s` | 6.96079373 | 58.448486 | 0.872956 |

A direct simulation of the same `N`-particle chain, independent of srcSEP
and with 300 replicas per `N`, gives:

| `N` | mean − mean field at `t1`, `t2`, `t3` (SE) | `N Var/Sigma_ww` at `t1`, `t2`, `t3` | depleted by `t3` |
|---|---|---|---|
| 8 | +0.0735 (0.0460), +0.0737 (0.1043), −0.1079 (0.1573) | 0.867, 0.925, 1.016 | 2/300 |
| 32 | +0.0104 (0.0253), +0.0875 (0.0575), +0.1619 (0.0816) | 1.050, 1.126, 1.094 | 0/300 |
| 128 | −0.0125 (0.0124), −0.0010 (0.0257), −0.0048 (0.0398) | 1.005, 0.900, 1.042 | 0/300 |

- With 300 replicas, a variance carries about 8% relative standard error.
  The ratios are therefore consistent with 1, and the means with the mean
  field.
- The linear-noise coefficient grows with time as the distribution spreads
  over the lattice. The mean field never depletes, but two of 300 replicas
  with `N = 8` do.

**Exact finite-`N` law at `N = 8`.** The master equation on 718,988 reachable
occupation states (section 7, FWE22) gives:

| `t` | exact `E[omega]` (mean field) | exact `N Var(omega)` (linear noise) | exact `P(depleted)` |
|---|---|---|---|
| `181.55 s` | 4.28262488 (4.28025267) | 5.917353 (5.867880) | `9.0e-17` |
| `726.20 s` | 5.15794428 (5.18294270) | 26.941086 (28.228221) | `3.16e-7` |
| `2904.80 s` | 6.78928384 (6.96079373) | 57.849561 (58.448486) | `2.118115e-3` |

The survivor moments and the atom's shifts (FWE22) at `N = 8`, with the
exact fourth central moment `mu_4` of the full law:

| `t` | `mu_4` | survivor mean `mu_s` | survivor variance `v_s` | atom shift of the mean | atom shift of `N Var` |
|---|---|---|---|---|---|
| `181.55 s` | 1.823828 | 4.28262488 | 0.739669 | `-3.9e-16` | `1.3e-14` |
| `726.20 s` | 32.444885 | 5.15794591 | 3.367628 | `-1.63e-6` | `5.87e-5` |
| `2904.80 s` | 128.248686 | 6.80369485 | 7.148496 | `-1.441e-2` | `0.6616` |

**Cost.** A useful gate needs about 1,024 replicas (4.4% variance error;
six-SE band ±27%). One event re-prepares every particle sharing the bin
(4.9).
- **Measured events to `t3`.** A counts-based W1 simulator gives 408 events
  per replica at `N = 8`, 1,705 at `N = 32` and 6,900 at `N = 128` (planning
  benchmark, below). An earlier estimate, `1.6e6` re-preparations per replica
  at `N = 128`, assumed about twice as many events.
- **Engine cost per FWE22 run.** At `N = 128` that is `8.8e5` re-preparations
  per replica and `9.0e8` for 1,024 replicas. At `N = 32` it is `5.6e7`. The
  depletion test at `N = 8` (section 7) needs 32,768 replicas, or `1.1e8`.
- **Time.** At an assumed one microsecond per re-preparation, until A4 is
  profiled, `N = 128` takes about 15 minutes in a strict build, and
  `N = 8` and `N = 32` about 2 and 1 minutes. Sanitizer builds take several
  times longer. This sets decision D4. The engine cost recurs on every FWE22
  run.

**Planning benchmark (2026-11-29).** A Gillespie counts-based simulator of the
W1 chain was timed on this host (Intel i9-10980XE, 18 cores, GCC 9.4 `-O2`,
xoshiro256** RNG).
- It needs 47 ns per event on one thread, and 3.1 ns per event of wall time
  on 16 OpenMP threads.
- Its mean `omega(t3)` at `N = 8` is `6.78504` from 200,000 replicas,
  against the exact `6.78928` (0.7 SE).
- The benchmark source is a planning artefact and is not in the repository.
  A4.5's reference simulator is timed again before A4.8.

### 5.5 F-edge: a populated transmission edge

- **Spectral edges.** The k edges are `{min(k*)/2, 4 k*_+, 64 max(k*)}`, so the
  plus branch has two bins sharing an edge at `zeta_+ = 1/4` on the source's
  plus orbit. The four arrays share these edges, so the minus branch also has
  two bins, with its edge at `zeta_- = 0.2473208232` on B's minus orbit.
- **Shared minus bins.** In units of B's minus quantum `a_-(B) h`, the minus bin
  above the edge holds 8 quanta and the one below holds 2. Each particle reads
  these bins through its own minus orbit and its own canonical edges.
- **Transmission state (FWE17).** Particle B is moved along its plus orbit to
  the plus edge.
  - The upper plus bin holds 8 quanta and the lower 2, giving
    `D_+ = 1.341746804e-4 1/s`, `D_- = 1.961149611e-6 1/s` and
    `beta = -4.533333333`.
  - The edge rates are `q_+ = 0.127662736 1/s` and `q_- = 0.00215046592 1/s`.
  - The moments are `M1 = 0.003922258438`, against `b_+ = -0.0006082585513`,
    and `M2 = 1.26770705e-4`, with the plasma-frame `sum q Delta p_par =
    1.304724522e-22`.
- **Weak mark after another particle's debit (FWE23).**
  - **Why A must not land on the edge.** In the first version of this fixture,
    A drained onto the edge itself, which is B's pitch on the same plus orbit.
    A then hit the weak mark during its own re-preparation, which comes first,
    so the intended failure on B was never reached (fourth review's probe:
    both A and B returned the weak-mark Unresolved).
  - **Revised fixture.** Particle A sits on the same plus orbit, two steps
    below the edge (`zeta_+ = 0.1875`), with a validation-only plus-branch
    stop one step below the edge (`zeta_+ = 0.21875`). The lower plus bin
    holds `a h + rho`, with `rho = 1e-26 J`.
  - A's draining step lands on its stop and leaves exactly the genuine
    residual `rho`, which the two-term budget of section 2.5 resolves.
  - **A's minus branch.**
    - Before its event, A's minus pitch `0.22593145` lies in the lower minus
      bin, `0.704 h` below its minus edge.
    - A's plus event rebuilds its minus orbit (2.4). The new minus pitch,
      `0.2566054144`, lies in the **upper** minus bin, `0.287 h` above the
      edge of the new orbit. A's minus reader therefore changes bins, and its
      downward step is truncated at the edge.
    - With the actual steps `h_+ = h` and `h_- = 0.287 h` (the A3 rule of
      A3 plan 4.3), A's minus rates are `0.203335 1/s` and `0.772251 1/s`.
  - After its event, A's plus branch is stopped (Absorbing), so only its minus
    branch is re-prepared. Both marks are resolvable, so A's re-preparation
    succeeds.
  - Particle B's minus pitch, `0.287204032`, lies in the upper minus bin,
    `1.28 h` above its edge, so B's minus steps are both `h`.
  - After A's event, B's lower-side plus mark has rate `5.17e-20 1/s` out of a
    total of `0.3618 1/s`: probability `1.43e-19`. That is below `2^-53`, so
    B's re-rating returns Unresolved, and B's key is the failure source.

- **Committing variant (FWE21).** The same geometry, but the lower plus bin
  holds 2 quanta, so A's step onto its stop leaves one quantum and every
  preparation succeeds. Particle A is the only particle with a declared stop.
  The frozen forced sequence (4.10) is:

  | Event | Forced | Outcome |
  |---|---|---|
  | E1 | A, mark `(+, +)` | A lands on its stop at `zeta_+ = 0.21875`, and the lower plus bin drops to 1 quantum. A's plus branch latches stopped. A's marks become `0, 0, 0.772251, 0.203335 1/s`, so `Q_A = 0.9755856 1/s`. B is re-rated: its lower-side plus mark is `0.00107523 1/s`, the smallest mark probability is `0.00296`, and `Q_B = 0.3628325 1/s`. |
  | E2 | A, mark drawn from its stream | A's plus intervals are empty, so the mark is a minus mark. For `(-, +)`, A moves to `zeta_- = 0.2878554144` and its rebuilt plus pitch, `0.2506186279`, lies past both its stop and the plus edge, while the latch holds. For `(-, -)`, the step is truncated at the minus edge (`0.287 h`) to `zeta_- = 0.2476263403`, and the rebuilt plus pitch is `0.2096082348`. The resulting `Q_A` is `0.262943` or `0.1266828 1/s`, respectively. |
  | E3 | B, mark `(+, -)` | B steps to `zeta_+ = 0.21875`, and the lower plus bin returns to 2 quanta. A reads no plus bin, so it is not re-rated. |

  Every positive mark at every step has probability at least `0.0019`, far
  above `2^-53`. The tiny-residual state above stays reserved for FWE23.

These are planning values; A4.8 freezes them from the stored canonical
doubles.

### 5.6 F-ulp: a re-rating with a bitwise-equal total rate

**Why the first version was invalid.** It used a debit below half an ULP of
the bin. A3's magnetic audit (`AuditOneBinMagneticTransfer` in
`util/sep_finite_wave_jump.cpp`) requires the stored binary64 energies to
change with the debit's sign, so that event is the "erased transfer"
Unresolved case of 4.6. It never commits, and no particle is re-rated (eighth
review's kernel probe).

**Revised fixture.** The debit is visible, an individual rate of the
neighbour changes, and its total is exactly equal in the clock's long-double
representation. Use the fixed mark-order sum `((q0 + q1) + q2) + q3`.
- **Spectrum.** With `k = k*_+` of the source's plus orbit (2.2), the k edges
  are `{k, 1.96 k, 8 k}`. Each particle's resonance is `k_res = k*/|zeta|` on
  its own orbit, quoted below in units of `k`.
- **Bins.**
  - The plus bin `[1.96 k, 8 k]` holds `W_p = 2^-10 W0`, where `W0` is G1's
    `8 a h = 1.6632312e-9 J`. The other plus bin is empty.
  - The minus bin `[k, 1.96 k]` holds `2^14 W_p`. The other minus bin is
    empty.
- **Particle C** (weight `2^-10 w`, so `W_p` is 8 of its quanta) sits at
  `zeta_+ = 0.5` (`k_res = 2 k`).
  - It reads the plus bin, with steps `0.327 h` up (to the canonical edge)
    and `h` down.
  - Its minus pitch reads the populated minus bin (`k_res = 1.851 k`).
  - `Q_C = 6.063860864 1/s`, and its weakest mark has probability
    `7.88e-6`, so all four marks are reachable.
- **Particle A** (weight `2^-56 w`) sits at `zeta_+ = 0.375` (`k_res =
  2.667 k`) in the same plus bin.
  - Its minus pitch lies in the empty minus bin before and after its step
    (`k_res = 2.408 k` and `2.239 k`), so its minus branch is inactive and A
    reads only the plus bin.
  - A's `(+, +)` step debits `2.885e-27 J`, which is `2^-49` of `W_p`: visible
    in binary64, so the magnetic audit passes.
- **Effect on C.** C's plus marks change by `3.3e-19 1/s`, which is visible in
  their stored rates. At the supported 64-bit long-double significand,
  one ULP of `Q_C` is `4.34e-19 1/s`. Equality depends on the represented
  operands and the sum order, so FWE21 verifies both before checking the
  clock.

The planning script (`run_fulp`) reproduces the review's live-kernel probe
(`Q_C`, the weakest mark probability, and A's and C's minus resonances) to
the printed digits. A4.8 freezes the represented fixture inputs. FWE21 verifies
that A's event commits, that C's plus marks change, and that `Q_C` is bitwise
equal.

## 6. Tasks

A4.8 has two parts:
- A4.8a freezes the routine values and gates FWE17–FWE21 and FWE23.
- A4.8b freezes the W1 values and gates FWE22 only.

Neither part uses the other's data. Elsewhere in this plan, "A4.8" means the
part that owns the value. The split (R41) lets the routine engine tests run
while the W1 reference is revised.

| Task | Work | Done when |
|---|---|---|
| A4.1 | Two-branch particle record: orbits, branch activity with the typed Inactive result, orbit rebuild and anchor rebasing (sections 2.2 and 2.4); two-term shared budgets with error-free updates, every reader rebased from the same budget (a two-term A3 anchor), the energy-residual ordering rule, the root-interval placement rule with its ledger bound, and Unresolved on either ambiguity (section 2.5) | Unit checks inside FWE17 and FWE18 |
| A4.2 | Cell context and dependency index (4.1) | FWE17, FWE18 |
| A4.3 | Event engine: selection, firing, re-rating, the due state of 3.1, the combined four-mark check, transactional events, cuts and restart (4.3–4.7) | FWE18, FWE19, FWE21, FWE23 |
| A4.4 | Ledgers: identities of equations 2.5 and 2.6, background receipt, operand bounds (4.8) | FWE17 |
| A4.5 | Reference module linking no RC or kernel code: G1 generator with Krylov and dense `expm` in long double, and its integer budget; G2 and G3 tree builders with independent Lorentz maps; per-stencil pitch moments; mean-field and linear-noise integrators (equations 3.2 and 3.3); the counts-based W1 reference ensemble; the exact master equations at `N = 4` to `8` (718,988 states at `N = 8`) by Krylov or uniformised `expm`, with survivor moments; the cumulant equations through fourth order; the supermartingale depletion bound (FWE22). Frozen values come from a committed mpmath/scipy script. | FWE17, FWE18, FWE19, FWE22 |
| A4.6 | Comparison utilities: class pooling for six standard errors, deterministic rate identities. An **A4 mode of `test/compare_fwe_predecessors.py`**. Today the script compares FWE01–FWE09 only, and its coverage check is a union over layouts. **Two membership tables**, both frozen: the **baseline** table is A3's and is fixed. Source builds, strict C++11 and ASan/UBSan, each have two reports with exact memberships, `{FWE01, FWE02, FWE03, FWE10}` and `{FWE04–FWE09, FWE11–FWE16}` (A3's `strict`/`jump-strict` and `sanitized`/`jump-sanitized` layouts). Native MPI layouts, one and two ranks, each have one report with all 16 IDs. The **candidate** table is A4's: A4.9 declares and freezes, next to the runner, every routine report's full membership with FWE17–FWE21 and FWE23 placed. Native reports hold FWE01–FWE21 and FWE23. The Extended FWE22 reports are checked by their own reader and hold no predecessor. **Comparison**, for each layout: (1) validate the baseline report against the baseline table and the candidate report against the candidate table, with every listed ID PASS and an extra, missing or duplicated ID or a missing report rejected; (2) compare the FWE01–FWE16 subset of the candidate with the same layout's baseline, in seeds, metric lexemes, per-rank metrics and CSV bytes. The A1/A2 mode stays unchanged, so A3's recorded command keeps its meaning. **Baseline:** A3's closure evidence sits under `/tmp` and was produced on the pre-commit worktree. The A4 baseline is therefore regenerated from a clean `41abac0` checkout in all four modes. It is archived durably with SHA-256s and build identities before any A4 source change is measured. | FWE18, FWE19. The A4 mode accepts a valid A4 candidate (all routine IDs, predecessors matching), and it rejects each negative self-test: the same candidate with one predecessor removed; an altered FWE16 metric (the seventh review's probe); one altered FWE10 CSV byte; FWE13 missing from `jump-strict`; FWE10 placed in the wrong source report; FWE12 missing from the two-rank native report; an A4 ID missing from its declared candidate report; and a missing report |
| A4.7 | Control modes K1–K7 (4.10) | FWE20, FWE21, FWE23 |
| A4.8a | **Routine freeze.** Derive and freeze every acceptance value of FWE17–FWE21 and FWE23, with the committed derivation script `freeze_a4_shared_waves.py`, before the first engine run of those tests. This includes the G1 lattice law and the G2/G3 event trees; the F-gap targets, rates and forced trajectory; the F-edge values, including FWE17's `M1`, `M2` and `Sigma q Delta p_par`; the section 2.5 regression outcomes, including the halving case; fixture F-ulp's represented inputs and the FWE20 full-mark keys; and F-edge's committing variant and the FWE21 forced sequence. Every value comes from the script: none is hard-coded in a callback. The record is hashed, and each routine callback recomputes that hash and returns ERROR on a missing or stale record. A4.8a uses no W1 quantity, and the W1 state does not gate it. | Values recorded here and reviewed; the record's hash checked by FWE17–FWE21 and FWE23 |
| A4.8b | **W1 freeze (FWE22).** Derive and freeze, with `freeze_a4_w1.py`, before the first FWE22 engine sample: the exact `N = 8` law (moments through fourth order and `p_8`); the expansion through its computed next terms; the per-time remainder constants `C_m(t_k)` and `C_v(t_k)` from the exact laws at `N = 4` to `8`, with the model validation of section 7 (local order, hold-out, term ordering); the depletion bound `theta*` with its atom allowances; the one-third margin check at `N = 32` and `N = 128`; the preflight's pilot and frozen `R_pre`, its twelve distribution-free simultaneous bounds and its record; and FWE22's reference ensembles (seeds, `R_ref`, summary statistics) with the depletion test's critical counts and smallest detectable defects. A rejected A4.8b blocks FWE22 only. Attempt 1 was rejected before any target-size ensemble was drawn. Attempt 2 qualified its independent reference for engine scoring. Sections 7 and 11 record both attempts and the provenance of attempt 2. | Values recorded here and reviewed; FWE22's staleness hash |
| A4.9 | Descriptors FWE17–FWE23 (D1), runner, make target, routine orchestrator step `finite-wave-energy` whose reader requires FWE01–FWE21 and FWE23 (missing or SKIP is ERROR), manifest (238 + 6 = 244 routine IDs, with FWE22 Extended under D4), and the separate Extended make target and orchestrator step `finite-wave-energy-extended` whose reader requires FWE22 (section 7), native callbacks on one and two ranks. **The candidate membership table** of A4.6: each routine report's full expected ID set, for both source builds and both native layouts, frozen next to the runner and read by the comparator. | Strict, ASan/UBSan and native PASS; the comparator's A4 mode passes on the routine reports |
| A4.10 | Planted-bug probe: K1–K7 as code mutations; a missing rebase of the other branch's anchors; the plus/minus order of the mark; `Delta C_(-sigma)` with the wrong sign; double-counted re-rating of the firing particle; a deadline reset for unchanged rates. Then documentation, as A3.10. | Every mutant FAILs at least one test with no ERROR; recorded in STATUS.md and in the closure record of section 8. Scored after A4.8a: no declared detector needs FWE22 |

## 7. Test specifications

Group, registry, statistics, artifacts and seeds follow parent plan section 2.
The IDs FWE17–FWE23 in group `FWE` are accepted under D1. FWE22 is
Extended under D4; the other six are Routine.

**FWE17 — two-branch orbit, activity and ledger identities** (deterministic).
- **Ensemble:** 65,536 single events with both branches active, from states
  on both branches and both pitch signs, with weights x1 and x2. It includes:
  - events whose other branch moves into or out of its 90-degree gap;
  - constructed states inside one branch's gap, where that branch is Inactive,
    has zero rate and returns no error;
  - states on either side of it, which resonate with the correct helicity.
- **Acceptance:**
  - 2.3 holds after every event within operand bounds;
  - the rebuilt orbit equals an independent Lorentz evaluation of the stored
    momenta;
  - the rates of the rebuilt branch equal the A3 rates evaluated
    independently on the new orbit, to 128 eps. This is the deterministic
    detector of K4;
  - the anchors are rebased exactly;
  - at every prepared state, the plasma-frame moments 3.1 equal the transforms
    of the independently computed pitch moments of that state's stencil type
    (interior, transmission edge, reflecting node, inactive) to 64 unit
    roundoffs;
  - the F-gap states and crossing events of 5.3, including its forced
    trajectory through both helicities, have the stated activity, helicity,
    rates and closed ledgers;
  - at the F-edge transmission state of 5.5, the edge rates and the
    transmission-stencil moments `M1` and `M2` equal their independent values;
    there `M1 = 0.003922258438` while `b_+ = -0.0006082585513`;
  - equations 2.5 and 2.6 hold per event and over sequences of up to 64 events within
    the accumulated operand bounds;
  - the background receipt is recorded and is not part of the canonical audit.

**FWE18 — shared-bin lattice master equation (G1).**
- **Procedure:**
  - `N = 2` and `N = 3`, with 65,536 engine paths each;
  - the exact law at the two times of 5.1;
  - the engine's prepared rates against the generator entries at every visited
    state (128 eps);
  - the eight regressions of section 2.5, item 5:
    - exact zero;
    - a genuine positive residual inside the old binary64 band;
    - an ambiguous ordering returning Unresolved before commit;
    - the integer budget along every Monte Carlo path;
    - the quotient trap: a rounded `B/abs(a)` equal to `d` while `R > 0`,
      which must keep the positive residual;
    - root-pitch ambiguity: a certain ordering whose root interval spans two
      stored pitches, returning Unresolved with a full rollback;
    - two root intervals inside one rounding cell, one stored before and one
      past the exact root, each committing with the interval's worst-case
      discrepancy as the depletion-roundoff term;
    - a stiff near-alignment target whose draining trial fails positivity.
      The accepted half-step retains its positive residual, and the ledger
      rejects a forged depletion.
- **Acceptance:**
  - every pooled state class within six binomial standard errors;
  - depletion and stop probabilities and the mean `W` within six standard
    errors;
  - the rate identity at every visited state;
  - all eight regressions of section 2.5 with their exact outcomes.
- **Failure modes caught:** a spurious positive residual or Unresolved at an
  exact exhaustion, K1, a wrong combined clock, a lost or duplicated
  re-rating, and depletion that does not stop every particle.

**FWE19 — two-branch event trees (G2, G3).**
- **Procedure:** 65,536 engine paths each, against the exact tree law at the
  times of 5.2, with the event-count distribution and the pooled state classes;
  plus the rate identity at every visited node.
- **Acceptance:** six standard errors per pooled class, and the rate identity.
- **Failure modes caught:** K3 (G2: 158.5 SE), a missing branch in the clock,
  a wrong orbit rebuild that changes the law, and gross scheduling errors.
  K2 and K4 are below six SE here (section 5.2) and are caught by FWE20 and
  FWE17.

**FWE20 — scheduling negative controls.**
- **Statistical detection:** K1 on G1 (about 14–15 SE) and K3 on G2
  (158.5 SE), each rejected by the FWE18 or FWE19 criteria.
- **Re-rating identity (K1, deterministic).** Particles A and B share a bin,
  and B's clock is armed. Constructed deadlines make A fire first. After A's
  event, B's residual must equal `tau_B - Q_B,old (t_A - t_anchor)`, and its
  deadline `t_A + tau_res/Q_B,new`. `Q_B,new` is recomputed independently from
  the A3 rates at the new energy.
- **Mark-at-expiry identity (K2, deterministic).** The test searches the keyed
  stream for a particle key whose next uniform lies strictly between B's
  cumulative branch fraction before A's event and after it. That search is a
  deterministic fixture construction. The correct engine then chooses one
  branch, and K2 the other.
- **Full-mark identity (deterministic).** This detects a within-branch
  direction swap, which a branch-level check cannot see.
  - The state is B in F-edge's committing variant before E1 (5.5). Its marks
    are `(+, -) 0.00215047`, `(+, +) 0.127663`, `(-, -) 0.12456` and
    `(-, +) 0.109535 1/s`, with `Q_B = 0.3639078 1/s`.
  - As for K2, two keys are found by searching the keyed stream, a
    deterministic fixture construction:
    - one whose uniform lies in `[0, 0.0059094)`, where the D6 order selects
      `(+, -)` and a swapped plus pair selects `(+, +)`;
    - one whose uniform lies in `[0.356720, 0.657715)`, where the D6 order
      selects `(-, -)` and a swapped minus pair selects `(-, +)`.
  - The test asserts the full `(branch, direction)` of each draw.
  - These are planning boundaries; A4.8 freezes them from the canonical
    doubles.
- **Orbit-rebuild identity (K4, deterministic).** This is FWE17's rate identity
  after every other-branch event.
- Every control's ledger closes and is recorded: conservation alone does not
  decide.
- If any control passes the criteria meant to reject it, FWE20 fails.

**FWE21 — multi-particle clock reproducibility.** These cases use 64 particles
sharing both bins, over a few thousand events:
- byte-identical replay;
- arbitrary outer cuts with save and restore of every record, clock and
  stream;
- particle input order permuted (per-particle paths identical);
- the finite-precision contract of 3.1, item 5:
  - constructed equal deadlines, in which the tied particle's re-rated rate is
    positive in one case and zero in another;
  - a rounding-induced non-positive residual;
  - a cutoff at exactly the tied time;
  - save and restore at the tied time;
  - a tie in which the stored deadlines are equal but the recomputed residual
    is positive (the second review's case);
  - a due-paused particle followed by another particle's later firing: the
    paused particle is never selected, and the other particle fires at its own
    deadline.

  In each case, due particles with positive rates fire in key order at the
  tied time, due particles with zero rates stay paused, and the path equals
  the uninterrupted one byte for byte;
- **branch-local stops (2.2)**, on F-edge's committing variant (5.5), whose
  events commit. The forced sequence E1–E3 is replayed (4.10), and the test
  asserts:
  - **after E1:** A's plus branch is latched stopped with zero marks. A has
    drawn **exactly one** fresh depth, and its clock is armed with
    `Q_A = 0.9755856 1/s`. A is absent from both plus bins' dependency sets.
    B's re-rated rates equal their frozen values, and the event committed;
  - **after E2:** A's drawn mark is a minus mark, because the plus intervals
    of its combined distribution are empty. The state equals the frozen
    outcome for that mark. The rebuilt plus orbit leaves the plus branch
    stopped, including in the `(-, +)` case, where the pitch passes the
    stop. A has again drawn exactly one fresh depth;
  - **after E3:** the lower plus bin's change does not re-rate A. A's anchor,
    residual and deadline are bitwise unchanged, and A is not in E3's
    re-rated set;
  - **continuation:** from E3 the engine runs on its own clocks for a frozen
    horizon. Every later event of A is a minus event. Cuts with save and
    restore at every event boundary, and a restart after E1 and after E2,
    reproduce the uninterrupted path byte for byte;
- **unchanged rate under an actual re-rating** (3.1, item 3), on fixture F-ulp
  (5.6):
  - **Separated firing time.** C's clock is anchored at `t = 0`. A cut first
    advances `now` to half the smallest stored deadline, with every anchor
    unchanged, and A's forced `(+, +)` event (4.10) fires at that time. A
    reset at the anchor time itself would be invisible, so the test requires
    the event time to differ from C's anchor time.
  - **Preconditions**, each an ERROR if unmet: A's event commits; C is in its
    re-rated set; C's plus marks changed; and the re-prepared `Q_C` is
    bitwise equal to the old one;
  - **Assertion:** C's anchor time, residual and deadline are bitwise
    unchanged;
  - a deadline reset re-anchors C at the event time, so it changes C's anchor
    time and fails this case, although replay and restart stay
    byte-identical;
- **absorption:** a G1 particle reaching a stop is Absorbing. Its clock is
  unscheduled with zero depth, and no depth is drawn after its mark;
- control K5, which must fail the permutation check;
- control K7, which must fail the branch-stop sequence at E1: A is
  unscheduled, draws no depth and never fires again.

Violations are FAIL, and setup failures are ERROR.

**FWE22 — weight convergence (W1).**
- **Procedure:** `N = 8, 32, 128` at the three times of 5.4. The engine runs
  `R_e = 32,768` replicas at `N = 8`, a size set by the depletion test below,
  and `R = 1024` at `N = 32` and `N = 128`. The represented weight, `W0` and
  the time grid are identical for all `N`.
- **Finite-`N` references.** W1 has a discrete finite-`N` law with two
  absorbing endpoint atoms. Depletion is at `omega = 0`. The configuration
  with every particle at the lower stop is at `omega = 12` (section 5.4).
  The exact survivor law conditions on `omega > 0` and includes the upper
  atom. These discrete replica values do not follow a Gaussian or chi-square
  distribution.
  - **`N = 8`: the exact law.** There is one shared bin and 8 particles on
    17 nodes, and the bin energy follows from the occupation vector. The
    master equation therefore has a finite state space: 718,988 reachable
    states.
    - The reference module (A4.5) evaluates it by Krylov or uniformised `expm`
      action, and the planning script does so with scipy. Total probability is
      conserved to `3e-14` at `t3`.
    - The exact moments through fourth order and the exact depletion
      probability are frozen by A4.8 (section 5.4).
  - **`N = 32` and `N = 128`: a predeclared independent ensemble.** The state
    space is far too large for the exact law there.
    - The reference is a counts-based direct simulation of the same discrete
      chain in the test sources, linking no engine, kernel or RC code, with
      `R_ref = 65,536` replicas per `N`.
    - The simulator is first checked against the exact law at `N = 8`, with
      65,536 replicas and the same z-tests as the engine. That validates it
      before it is used at the larger sizes.
  - Seeds, `R_ref` and summary statistics are frozen by A4.8 before the first
    engine run.
- **Acceptance** (frozen by A4.8). Every criterion carries the uncertainty of
  every sample it uses, and none requires a monotone sample statistic. The
  planning sample's mean error at `t2` rises from 0.0737 at `N = 8` to 0.0875
  at `N = 32`, within noise. The engine tests have no fitted parameters; they
  show that the engine reproduces the finite-`N` law.
  - **Engine at `N = 8`, against the exact law.**
    - **Mean and variance:** z-tests at `6 SE` at each `t_k`. The SE of the
      mean uses the exact variance. The SE of the sample variance uses the
      exact fourth central moment, `Var(s^2) = (mu_4 - sigma^4 (R-3)/(R-1))/R`,
      which includes the depletion atom.
    - **Depletion: exact one-sample binomial test.**
      - The exact depletion probability at `t3` is `p_8 = 2.118115e-3`. It
        agrees with a 20,000-replica estimate of `0.00205 +- 0.00032`.
      - With `R_e = 32,768`, the test at `1e-9` per tail rejects counts `<= 25`
        or `>= 126` (expected 69.4).
      - It detects, with power at least 0.999, an engine depletion rate
        `<= 0.18 p_8` or `>= 2.36 p_8`. The exact 0.999-power boundaries
        computed by inverting the two-tail rejection probability are about
        `0.187805763 p_8` and `2.355083292 p_8`. Zero depletions have
        probability `6.7e-31` under a correct engine. The calculation uses
        the exact `p_8` and has no reference-count variability.
    - **Superseded two-sample design.** It compared 32,768 engine replicas
      with 262,144 reference replicas.
      - Its first sizing used a binomial approximation and overstated it. The
        exact conditional (hypergeometric) test, given the expected reference
        count of 537, rejects engine counts `<= 22` or `>= 127`.
      - Including reference-count variability, its power is only `0.9879` at
        `0.19 p_8` and `0.9716` at `2.25 p_8`. That was the fourth review's
        recalculation, reproduced by the planning script.
  - **Engine at `N = 32` and `N = 128`, against the reference ensemble.**
    - **Mean and variance.** Each comparison uses
      `6 sqrt(SE_e^2 + SE_ref^2)` at each `t_k`. Compute the variance SE
      from each sample's fourth central moment. `A_j` applies only to the
      reference-versus-expansion comparisons below.
    - **Depletion:** too rare to test at these sizes. It is reported with
      95% Clopper–Pearson bounds from both samples. The engine CSV contains
      the engine counts and intervals. Attempt 2's frozen scoring-reference
      histograms contain zero depleted replicas out of 65,536 at each size
      and time, giving `[0, 5.6286249337e-5]` at all six checkpoints.
  - **Convergence: predeclared bounds with a derived allowance.**
    - **The drift is quadratic.** The jump rates are bilinear in the
      occupation and `omega`. The mean equation `dm/dt = F(m) + (1/2) H : K2`
      is therefore exact, and the cumulant hierarchy closes order by order in
      `1/N`, with `K_n = O(N^(1-n))`. Up to the stated orders:
      - the mean through `O(1/N^2)` needs `K2` through `O(1/N^2)` and `K3` at
        its leading order;
      - `N Var` through `O(1/N)` needs the same equations;
      - the **next omitted terms**, `O(1/N^3)` for the mean and `O(1/N^2)` for
        `N Var`, need `K3` through `O(1/N^3)` and `K4` at its leading order.
        At that order all of these equations close on lower ones.
    - **A4.8 freezes these equations**, the cumulant equations through the
      fourth order with their `1/N` expansion, and integrates them from
      equations 3.2 and 3.3 alone, never from samples.
    - **Prediction.** The mean through `O(1/N^3)` and `N Var` through
      `O(1/N^2)`, that is, through the computed next terms:
      `m_pred = omega_MF + c_k/N + e_k/N^2 + g_k/N^3` and
      `v_pred = Sigma_ww + d_k/N + f_k/N^2`.
    - **The expansion describes the surviving paths.** The depletion atom is
      non-perturbative and absent from every order. If depletion has
      probability `p`, and the surviving paths have mean `mu_s` and variance
      `v_s`, the atom shifts
      - the mean by `-p mu_s`, and
      - the tested scaled variance by `N p [(1 - p) mu_s^2 - v_s]`.

      The fourth review's bound, `p omega_MF` and `p omega_MF^2`, ignored the
      survival moments and the factor `N`. At `N = 8` and `t3` the exact law
      gives a variance shift of `0.662`, against `0.103` from that bound
      (section 5.4).
    - **Atom bound, from the chain's structure and support.** No sample is
      used.
      - **Depletion probability.** Every W1 jump rate is
        `c_j * quantum * omega * k_j`, with `omega >= 0`. Choose `theta` with
        `exp(theta) <= km_j/kp_j` at every interior node `j`. Then the
        generator applied to `V = exp(theta S)` is non-positive for every
        `omega`, where `S` is the summed displacement and depletion is
        `S = 4N`. `V(X(t))` is therefore a supermartingale, and optional
        stopping gives `p_N(t) <= exp(-4 N theta*)` at every `t`, with
        `theta* = min_j ln(km_j/kp_j) = 0.10426`.
      - **Values.** The bound is `3.6e-2` at `N = 8`, above the exact `p_8`;
        `1.6e-6` at `N = 32`; and `6.6e-24` at `N = 128`.
      - **Support.** `omega` lies in `[0, omega_max]` with `omega_max = 12`,
        because the lattice's lower stop is 8 nodes below the start. So
        `0 <= mu_s <= 12` and `0 <= v_s <= 36`, and
        `abs((1 - p) mu_s^2 - v_s) <= omega_max^2`.
      - **Allowances.** For the mean, `p_bar omega_max`: `1.9e-5` at `N = 32`
        and `7.9e-23` at `N = 128`. For `N Var`, `N p_bar omega_max^2`:
        `7.4e-3` at `N = 32` and `1.2e-19` at `N = 128`.
      - **Rejected alternative.** A bound through independent walkers, by
        `sup S <= sum sup d_i` and a Chernoff bound, is vacuous here (bound 1
        at every size). Each walker's expected maximum displacement, 4.12,
        exceeds the depletion threshold of 4.
    - **Remainder beyond the computed terms.** An asymptotic expansion has no
      general bound on its remainder by its next term. A4.8b therefore
      declares a remainder model and validates it on exact laws.
      - **Model,** separately at each `t_k`: for `N >= 8`,
        `abs(R_m(N, t_k)) <= C_m(t_k) N^-4` and
        `abs(R_v(N, t_k)) <= C_v(t_k) N^-3`.
      - **Calibration from exact laws.** The master equation of 5.4 is solved
        exactly at `N = 4, 5, 6, 7, 8`.
        - `R(N)` is the exact survivor moment minus the prediction.
        - `C_m(t_k)` and `C_v(t_k)` are twice the largest `N^4 abs(R_m)` and
          `N^3 abs(R_v)` over these sizes, at that `t_k`.
        - There is one constant per time, not one over the three times. The
          remainder at each time is a different function of `N`. A single
          constant set by `t3`, where the expansion converges slowest, gave a
          `t1` allowance above its margin (R40).
        - These sizes are used only for calibration; they are not scored.
      - **Model validation.** Each check must pass at every `t_k`, for both
        moments, with `p = 4` for the mean and `p = 3` for `N Var`.
        - **Local order.** The local exponent
          `p_eff(N) = -ln(abs(R(N+1))/abs(R(N))) / ln((N+1)/N)` must be at
          least `p - 1/2` at `N = 6 -> 7` and `7 -> 8`. This is the midpoint
          between the declared order and the order `p - 1` that an error in
          the last computed term would leave. An error in the `1/N`
          coefficient would give about 1.
        - **Hold-out.** Constants calibrated on `N = 4` to `7` alone must bound
          the exact `N = 8` remainder: `N^p abs(R(8)) <= C^(4..7)(t_k)`.
        - **Term ordering.** At `N = 32` and `N = 128`, each computed term is
          strictly smaller in magnitude than the one before it.
        - These checks test the model inside the calibration range only. The
          preflight below establishes the bound at the target sizes.
      - **Removed check (R39).** The first rule required `N^p abs(R)` to be
        non-increasing over `N = 6, 7, 8`. For a correct model with
        `R = a N^-p + b N^-(p+1)`, `N^p abs(R) = abs(a + b/N)` rises whenever
        `b` and `a` have opposite signs. Attempt 1 failed that check on the
        sign alone.
      - **Attempt-1 values** (`a4_w1_remainder_rule.py`, from the receipt).
        These are evidence for the revision only; A4.8b recomputes and
        freezes them in a new attempt.
        - Local order at `7 -> 8`: from 2.844 (`t2`, `N Var`) to 5.805
          (`t3`, mean).
        - Hold-out ratios `N^p abs(R(8)) / C^(4..7)`: from 0.161 to 0.509.
        - Per-time constants at `t1, t2, t3`: `C_m = 0.00321107, 2.15102,
          174.315` and `C_v = 0.0640963, 28.7525, 933.238`. The `t3` values
          equal the former global constants.
        - With these constants every model allowance is below its planning
          `SE_ref`. The tightest margin is still `N Var` at `N = 32`, `t1`:
          `0.00738` against `0.0324`, a ratio of 0.23. With the former global
          constant it was `0.0359`, a ratio of 1.11, which failed.
    - **Reference-versus-expansion allowance.** For each of the twelve
      comparisons `j` (two sizes, three times, the mean and `N Var`):
      - `A_j = A_model,j + delta_j`, with the model allowance
        `A_model,m = C_m(t_k) N^-4 + p_bar omega_max` or
        `A_model,v = C_v(t_k) N^-3 + N p_bar omega_max^2`;
      - `delta_j = SE_ref,j`, a predeclared verification margin. The model
        allowance alone, near `1e-5`, could not be verified by any feasible
        ensemble.
    - **Target-size preflight (A4.8b, before any FWE22 engine sample).** This
      is the independent evidence that the allowance the check scores against holds
      at `N = 32` and `N = 128`.
      - **Order.** `delta_j = SE_ref,j` is the standard error of the scoring
        reference ensemble, so that ensemble is generated before the
        preflight. The steps are:
        1. The per-time `C_m(t_k)`, `C_v(t_k)` and the atom bound, which use
           no target-size data, are frozen and hashed.
        2. The scoring reference ensemble (65,536 replicas per `N`, seeds
           declared in advance) is generated. Its summary statistics are
           frozen and hashed, which fixes every `SE_ref,j`, `delta_j` and
           `A_j`, and the margin check is evaluated. Its discrepancies from
           the prediction are not computed until step 4 has passed.
        3. The pilot is drawn, with disjoint seeds, and `R_pre` is frozen.
        4. The preflight ensemble is drawn and evaluated.
        5. Only then is the scoring convergence criterion evaluated on the
           frozen reference.
      - **Pilot (sizing only).** A pilot of `2^20` replicas per `N`, with seeds
        disjoint from every other ensemble and engine stream.
        - It estimates the variance, the fourth central moment and the
          depletion rate at each checkpoint.
        - The sizing rule below uses it to freeze `R_pre`. The archive keeps
          its stream keys and histogram hashes. Its observations contribute
          only to sizing.
      - **Evidence.** A precision ensemble from the counts-based simulator.
        - Its seeds are disjoint from the pilot, the scoring reference and
          every engine stream.
        - `R_pre` is frozen from the pilot before the ensemble is drawn, and it
          is never changed after its results are seen.
        - The planning moments give `R_pre = 256 R_ref = 16,777,216` at
          `N = 32` and `512 R_ref = 33,554,432` at `N = 128`.
        - **Cost.** About `2.9e10` simulator events at `N = 32` and `2.3e11` at
          `N = 128`, from the measured events per replica (5.4).
          - In the planning benchmark that is about 22 minutes and 3 hours on
            one thread, or about 1.5 and 12 minutes on 16 threads.
          - A reference simulator with the keyed AMPS streams and full moment
            accumulation may be two to three times slower: realistically
            under an hour on 16 threads, or up to about 10 hours on one.
          - The pilot (`2^20` replicas per `N`) and the scoring reference
            (65,536 per `N`) add under a minute on 16 threads. The exact laws
            at `N = 4` to `8` add about ten minutes.
        - **Why it runs once.** The preflight never touches the engine. It
          tests the W1 chain, through the counts-based simulator, against the
          frozen expansion and allowance. All of these are fixed by A4.8, so
          repeating it would only repeat the same test of unchanged inputs.
          - The FWE22 runs then compare the engine with the frozen reference
            statistics, and that engine cost recurs (5.4).
        - The preflight is redone when one of its scientific inputs changes: the
            W1 fixture (rates, lattice, `W0`, times), the expansion or
            allowance derivation, the counts-based simulator, or its seeds.
            It is also redone as a new attempt after a failure, under the
            error budget below.
          - **Staleness check.** A4.8 hashes these inputs into the frozen
            record. Every FWE22 run recomputes the hash from the current
            sources and reference assets and returns ERROR on a mismatch.
            Restoring the frozen bytes restores eligibility if a change was
            purely editorial. Changes to the scientific inputs require the
            new-attempt procedure below.
        - It is never reused for scoring.
      - **Record**, at each `N` and `t_k`:
        - the predicted survivor mean and `N`-scaled variance;
        - the preflight's discrepancies from them, `D_hat_j`;
        - the atom allowance, the remainder allowance and `A_j`;
        - each bound width `w_j` and upper bound `U_j` below, and the margin
          of `A_j` against one third of the scoring tolerance.
      - **Coverage for the actual estimators.** No normal approximation enters
        a preflight bound. The unconditional histograms on `[0, 12]` include
        both endpoint atoms, so the bound includes their contributions to
        the mean and variance. `p_bar` bounds the depletion atom at `omega = 0`
        alone. `U_j = abs(D_hat_j) + w_j`, where `w_j` is a
        distribution-free, two-sided bound built on `omega`'s almost-sure
        support `[0, 12]`. Every bound is the empirical Bernstein inequality
        of Maurer and Pontil (2009, Theorem 4): for i.i.d. `Z_i` in `[0, b]`,
        with probability at least `1 - delta`,
        `E Z - mean(Z) <= sqrt(2 V_n L/R) + 7 b L/(3(R - 1))`, where
        `L = ln(2/delta)` and `V_n` is the unbiased sample variance of the
        `Z_i`. Each side is applied separately.
        - **Tail allocation.** Each of the six checkpoints `(N, t_k)` carries
          two events:
          - the mean event `E_m`, a two-sided bound on `E omega`;
          - the squared-deviation event `E_v`, a two-sided bound on
            `E (omega - mu)^2`.
          Each of the twelve events gets `alpha_k/12`, that is
          `delta = alpha_k/24` per side, so `L = ln(48/alpha_k)`. All twelve
          comparison bounds hold together on the intersection of the twelve
          events, with probability at least `1 - alpha_k`. The mean bound and
          the variance bound at one checkpoint share that checkpoint's `E_m`.
        - **Mean.** `Z_i = omega_i`, with `b = 12`:
          `w_m = sqrt(2 s^2 L/R) + 7 * 12 L/(3(R - 1))`.
        - **`N Var`.**
          - **Normalisation.** The compared statistic is `N s^2`, with the
            unbiased sample variance `s^2 = sum (omega_i - omega_bar)^2/(R - 1)`.
            The target is `N sigma^2`, with `sigma^2 = E (omega - mu)^2`.
          - **Decomposition.** With `m2(c) = sum (omega_i - c)^2/R`,
            `m2(mu) = m2(omega_bar) + (omega_bar - mu)^2` exactly, and
            `m2(omega_bar) = (R - 1) s^2/R`.
          - **Bernstein step.** Apply the inequality to
            `Z_i = (omega_i - mu)^2`, which lies in `[0, b(mu)]` with
            `b(c) = max(c, 12 - c)^2`. This bounds
            `abs(sigma^2 - m2(mu))` by
            `sqrt(2 V_Z(mu) L/R) + 7 b(mu) L/(3(R - 1))`, where `V_Z(c)` is
            the unbiased sample variance of `(omega_i - c)^2`.
          - **The unknown mean.** On `E_m`, `mu` lies in
            `[omega_bar - w_m, omega_bar + w_m]`. `V_Z(c)` is convex in `c`:
            it is a quadratic with leading coefficient `4 s^2 >= 0`, because
            `(omega_i - c)^2 = omega_i^2 - 2 c omega_i + c^2`. `b(c)` is convex
            too. So both are bounded by their larger value at the two
            endpoints, and the gate evaluates them there.
          - **Mean substitution and normalisation.** On `E_m`,
            `(omega_bar - mu)^2 <= w_m^2`, and `m2(omega_bar)` differs from
            `s^2` by `s^2/R`.
          - **Result.** `w_v = N [sqrt(2 V_Z,max L/R) + 7 b_max L/(3(R - 1)) +
            w_m^2 + s^2/R]`, which holds on `E_m` and `E_v`.
        - **Sizing approximation.** For sizing only, the planning script
          approximates `V_Z` by `mu_4 - sigma^4`. That uses planning or pilot
          moments, never the endpoint maximum, which only the gate evaluates.
        - The replicas are independent and identically distributed because
          their keyed seeds are distinct. That is the only assumption.
      - **Acceptance.** For every `j`, `U_j <= A_j`. Every `A_j` is at most
        `2 SE_ref,j`, one third of the `6 SE_ref,j` statistical part of
        the reference-versus-expansion tolerance. Thus `A_model,j <= SE_ref,j`.
      - **Sizing rule**, applied to the pilot's moments. For each `N`, `R_pre`
        is the smallest `2^m R_ref` with `w_j + 4 SE_pre,j <= delta_j` at every
        checkpoint of that `N`.
        - With the planning moments (linear-noise variance, Gaussian fourth
          moment) this gives 256 at `N = 32` and 512 at `N = 128`.
        - A planning moment check (below) measured kurtosis 2.89 to 3.08 and
          linear-noise variances within 0.3%. It gives the same sizes at
          `alpha = 1e-9` and at `alpha_1 = 5e-10`.
        - The binding case is `N Var` at `N = 128` and `t1`, where Bernstein's
          range term dominates.
        - A normal approximation would have given 128 everywhere. That figure
          was the seventh revision's, now superseded.
      - **Error budget and repeated attempts.**
        - Attempt `k` (`k = 1, 2, ...`) is run at `alpha_k = 2^-k * 1e-9`, so
          all attempts together spend at most `1e-9`. The sizes above hold at
          `alpha_1 = 5e-10` and at `alpha_2 = 2.5e-10`.
        - Attempt 1 (2026-11-29) was rejected at the remainder calibration,
          before any pilot, reference or preflight ensemble was drawn. Its
          receipt is kept as `a4_w1_rejected_calibration.json` (section 11).
        - Attempt 2 used seeds disjoint from every attempt-1 stream,
          including the `N = 8` diagnostic count-oracle stream recorded with
          the attempt-1 evidence, and passed the independent reference gate
          at `alpha_2`.
        - A failed attempt's record is kept. A new attempt needs a new pilot,
          new disjoint seeds and a newly frozen `R_pre`. No ensemble is ever
          enlarged after inspection.
      - **What a pass establishes.**
        - With independent replicas, `abs(D_true,j) <= A_j` holds for every
          `j` simultaneously, at the attempt's level.
        - The scoring check's false-FAIL probability is then at most
          `12 P(abs(Z) > 6) = 2.4e-8`. That figure uses normal tails for the
          scoring reference.
      - **Status of the quoted probabilities.** The correct-model failure
        probabilities and the scoring false-FAIL rate are sizing estimates,
        from planning moments and normal tails. Only the preflight's coverage
        is established, by the inequalities above.
      - **It also resolves the finite-`N` correction.** At `t3` the measured
        `1/N` mean correction is `0.041` at `N = 32` and `0.010` at
        `N = 128` (moment check below). The scoring reference's six-SE
        tolerance, `0.032` and `0.016`, cannot resolve it at `N = 128`; the
        preflight's, `0.0020` and `0.0007`, can.
      - **Planning moment check (2026-11-29).** This is not the A4.8 pilot: it
        uses the scratch simulator of 5.4 with its own RNG and seeds.
        - **Sample.** `2^20` replicas at each of `N = 8, 32, 128`.
        - **Validation at `N = 8`, against the exact law:**
          - the mean within 0.2 SE at `t2` and `t3`, and 2.3 SE at `t1`;
          - `N Var`, `mu_4` and the survivor moments within their
            uncertainties;
          - 2,275 depletions, against `2,221 +- 47` expected.
        - **The `1/N` structure.** At `t3`, `N (E[omega] - omega_MF)` is
          `-1.372` (`N = 8`, exact), `-1.311 +- 0.042` (`N = 32`) and
          `-1.257 +- 0.084` (`N = 128`).
          - A two-point fit through `N = 8` and `32` gives `c = -1.29` and
            `e = -0.66`. It predicts `-1.295` at `N = 128`, within 0.5 SE.
          - At `t2` the same quantity is `-0.200`, `-0.193` and `-0.165`.
          - The expansion approaches its limit smoothly. The coefficients
            that score FWE22 are still derived by A4.8 from equations 3.2 and
            3.3 alone, never fitted to these samples.
    - **Reference-versus-expansion criterion.** At each `t_k`, the frozen
      reference must satisfy `abs(m_ref - m_pred) <= 6 SE_ref,m + A_m` and
      `abs(N s_ref^2 - v_pred) <= 6 SE_ref,v + A_v`. Each tolerance equals
      `7 SE_ref,j + A_model,j` because `A_j = A_model,j + SE_ref,j`.
    - **Both `N = 32` and `N = 128` are required.**
      - If the model validation or the preflight fails at either size,
        A4.8b does not freeze, and FWE22 alone is blocked. The mechanism is
        analysed: the chain, the mean-field equations or the remainder model. The plan is then
        revised, for example by carrying the expansion one order further.
      - Neither size is ever dropped, and no allowance is widened after the
        preflight or a run.
    - **`N = 8` is tested against its exact law**, not the expansion. There,
      the expansion would need a large allowance: the exact mean sits
      `0.1715` below the mean field at `t3`, and the atom accounts for only
      `0.0144` of that.
    - A failure is a FAIL. It is never repaired by refitting the bounds.
- **Execution path (Extended).**
  - FWE22 is a `RuntimeClass::Extended` descriptor, outside the routine
    manifest and the routine nightly run.
  - Select the source path with `make -C srcSEP test-finite-wave-energy-extended`
    or the orchestrator's long step with `--only finite-wave-energy-extended`.
    That step requires FWE22 in both source reports. The source wrapper
    scores strict first and only starts the ASan/UBSan score after it passes.
  - A source-only qualification job with explicitly reserved CPU slots may
    set `SRCSEP_FWE22_SOURCE_WORKERS` to 2, 4, 8 or 16. The default is 1.
    Each worker advances complete independent cell replicas, seeded by global
    replica ID. It writes each of the three observations of
    `omega = W/(a_tot h)` at that ID. All moments are reduced in the original
    serial order. Each accelerated binary first compares every checkpoint
    from an uneven partition with a serial replay at all three particle
    counts. The full strict result must also reproduce the archived serial
    CSV byte for byte before the sanitizer score starts. Reserve time for
    compilation and both replays in the job limit. Native MPI layouts retain
    their ordinary per-rank serial ensemble.
    On Passion, the eight-worker strict and sanitizer callbacks took 679.1 s
    and 1,852.1 s on 4 December 2026. Including compilation and replay, the
    source job took 2,828.1 s. Both CSVs reproduced the pinned serial digest
    `1bba5dd58ab68dd681fd19b06d198b490c8dae58fa50d90e3e10f2404fd1d8a3`.
    [Source comparisons](../../../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/source-comparison.log)
  - Select the native path with `./amps --test FWE22` on one and two ranks.
    All four scores use the frozen attempt-2 reference and the same keyed
    engine seeds. Record each output and compare the science metrics across
    all builds and rank layouts. A FAIL stops the closure campaign pending
    diagnosis. Use the same inputs and criteria in the diagnosis.
    On 4 December 2026, the MPI-only native replay took 4,305.15 s on one
    rank and 4,827.85 s on two ranks. Both ranks in the latter replay ran
    the full ensemble. The four layouts reproduced the archived serial CSV
    byte for byte, with a maximum standardized error of 1.4554801481822535.
    The recorded native executable was built from `270ba92c` and the
    archived A4 overlay. The evidence table identifies the matching
    source inputs in `b80ad71` and the later rejected-reference wrapper
    change. [Four-layout comparison](../../../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/all-layouts.log)
    · [Section 8 evidence record](../../../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/CLOSURE.md)
  - Extended selection is explicit and required for A4 closure (section 8).

**FWE23 — engine typed failures and transactional events.**
- **Weak mark after another particle's debit (F-edge, section 5.5).**
  - Particle A's draining step lands on its plus stop and leaves the lower plus
    bin with a genuine `rho = 1e-26 J`.
  - A's own re-preparation succeeds (minus branch only, in the upper minus bin
    after the orbit rebuild).
  - Particle B sits at the edge, and its re-rated lower-side mark has
    probability `1.43e-19`, below the RNG grid step `2^-53`. B's re-rating is
    Unresolved.
  - The test asserts:
    - the typed result names **B's key** as the failure source;
    - **full rollback**: every row of the 4.6 rollback table is bitwise as
      before A's attempted event. That includes A's plus branch status (the
      stop latch is not set), every budget's `e_B`, the dependency index and
      the ledgers;
    - the engine stops.
- A combined four-mark distribution in which each branch passes its own
  plus/minus check, but one positive outcome owns no RNG grid point (4.4),
  returns Unresolved before any draw, with nothing changed.
- **InvalidInput rollback.** A constructed rebuild that would carry an
  unstopped branch across its declared stop returns InvalidInput. The typed
  result names that particle's key and branch, and every row of the 4.6
  rollback table is bitwise unchanged.
- Both branches inactive pauses a particle with its residual kept.
- A shared bin drained to `W = 0` pauses every particle that reads only that
  bin.
- Control K6 must fail.

## 8. Exit gate of A4

The gate requires:
- FWE17–FWE21 and FWE23 PASS in strict and ASan/UBSan builds and as native
  callbacks on one and two ranks, through the routine path;
- FWE22 PASS through its Extended path (section 7): the strict and ASan/UBSan
  source builds, and native one and two ranks;
- FWE01–FWE16 unchanged, byte-identical;
- every A4.10 mutant detected;
- documentation updated;
- no requirement status promoted.

**Closure record.** A4 closes only on an evidence record, kept with STATUS.md.
Each item names its file, hash or report path:

| Item | Evidence required |
|---|---|
| D4 | The user's confirmation of 2026-11-29: 32,768 engine replicas at `N = 8` (section 9, D4 amendment) |
| Review decisions | The user's approval of R39–R41 and of the review and freeze chronology recorded in section 9 |
| Frozen references | For A4.8a and A4.8b separately: the derivation script's revision, every frozen header or table with its SHA-256, and for A4.8b the attempt number, the reference and preflight ensembles' seeds and the summary-statistic hashes. Include the rejected attempt receipt, the independent archive check, and the provenance limits recorded in section 11. |
| FWE22 preflight | The record of section 7 at `N = 32` and `N = 128`, with its acceptance outcome |
| Builds and runs | For each required run (strict, ASan/UBSan, native one rank, native two ranks, and FWE22's Extended path): the source revision, compiler and build identity, MPI layout, seed, and the report path |
| Verdicts | All seven A4 verdicts, FWE17–FWE23, PASS in every required run, with matching FWE22 science metrics across strict, ASan/UBSan and both native layouts |
| Predecessors | FWE01–FWE16 byte-identical to the durable `41abac0` baseline: in both reports of each source build, with their exact memberships, and in each native MPI report. Checked by the A4 mode of `compare_fwe_predecessors.py` (task A4.6), with that mode's negative self-tests passing. |
| Mutations | For each mutant below, the test ID and the specific assertion or guard that detected it, with no ERROR |

**Mutations and their declared detectors.** A4.10 records the actual
detecting assertion. A mutant detected only by a different test than declared
is still detected, and the record says so.

| Mutant | Declared detector |
|---|---|
| K1 stale shared-bin rates | FWE20 re-rating identity; FWE18 law (about 14–15 SE) |
| K2 premature mark | FWE20 mark-at-expiry identity |
| K3 single-branch clock | FWE20 through the FWE19 criteria (158.5 SE on G2) |
| K4 stale other-branch orbit | FWE20 orbit-rebuild identity (FWE17 rate identity) |
| K5 order-dependent RNG | FWE21 permutation check |
| K6 non-transactional failure | FWE23 rollback table |
| K7 branch stop taken as absorption | FWE21 branch-stop sequence at E1 |
| Missing rebase of the other branch's anchors | FWE17 rate and ledger identities after an other-branch event |
| Plus/minus order of the mark swapped | FWE20 full-mark identity: the full `(branch, direction)` of a draw in a swap-sensitive interval |
| `Delta C_(-sigma)` with the wrong sign | FWE17 canonical-pseudomomentum ledger (equation 2.5) |
| Double-counted re-rating of the firing particle | FWE20 re-rating identity |
| Deadline reset for an unchanged rate | FWE21 unchanged-rate case on F-ulp: after a committed debit that changes C's plus marks but leaves `Q_C` bitwise equal, at an event time that differs from C's anchor time, C's anchor and deadline are unchanged. |

The gate verifies the two-branch, multi-particle constrained jump process and
its clock against exact references, and its weight convergence against the
mean field of the same discrete generator. It does not qualify:
- the continuum limit of two-branch transport (A5);
- material chronology (A5);
- native publication (A6).

## 9. Decisions (accepted by the user, 2026-11-29)

The user accepted the recommendations D1–D7 on 2026-11-29. This record is
dated and is not rewritten later. A later change of direction is added as a
new dated entry.

| # | Decision | Accepted choice | Not chosen |
|---|---|---|---|
| D1 | Test IDs | FWE17–FWE23 in group `FWE`, as specified in section 7, one failure class each | Fewer tests with merged scope |
| D2 | Engine clock | Per-particle residual clocks with full re-rating, as user decision 2 of 2026-11-28 selected (sections 3.1 and 4). A cell-wide total-hazard clock is revisited for A6 performance only, as a separate persisted schema. | A cell-wide total-hazard clock in A4 |
| D3 | Two-branch weight convergence | In A5, against the continuum phase-population reference. A4 has no independent continuum reference for two branches, and extrapolation would compare the engine with itself. A4's weight convergence is the single-branch W1 against the mean field of the same discrete generator. | In A4 by extrapolation only |
| D4 | FWE22 runtime class | Extended (long tier), with `N = 8, 32, 128` and 1,024 replicas each (cost estimate in section 5.4). The routine suite keeps the exact shared-bin and tree checks (FWE18, FWE19), and the routine manifest grows by six IDs, to 244. | Routine with `N <= 32` and a band too loose to be useful |
| D5 | Failure policy within an event | Reject the whole event transactionally (section 4.6): an Unresolved preparation of any particle leaves every particle, bin, clock and stream unchanged, and the engine stops, so a stopped run never holds a half-updated cell | Accept the firing and stop |
| D6 | Mark order | `(+, -)`, `(+, +)`, `(-, -)`, `(-, +)` as (branch, direction), fixed (section 4.4). It must not change once frozen. | Any other order |
| D7 | Inactive branch | A typed Inactive result with zero rate and no error (section 2.2). A branch in its gap is a normal physical state for a two-branch particle. A3's InvalidInput stays for single-branch preparation from a zero-power declared start. | InvalidInput, as in A3 |

**Review note (2026-11-29).** The corrections of section 11 implement these
decisions in more detail and change none of them. For D4, FWE22 now has an
explicit Extended execution path, and it remains required for A4 closure.

**Review note on D4 (third and fourth reviews).** The depletion test raised
the `N = 8` engine ensemble from 1,024 to 32,768 replicas, while `N = 32` and
`N = 128` keep 1,024. The added cost is about `2e8` re-preparations (5.4),
which is small next to the `N = 128` run. FWE22 stays Extended, so D4's
runtime class is unchanged. The replica count in D4's text is superseded only
at `N = 8`, and that change needs your confirmation.

**D4 amendment (confirmed by the user, 2026-11-29).** FWE22 uses 32,768
engine replicas at `N = 8` and 1,024 at `N = 32` and `N = 128`. FWE22 stays
Extended, and D4's runtime class and its other terms are unchanged.

**A4 closure decisions (accepted by the user, 2026-11-29).** The user
accepted R39–R41 in section 11: the three remainder-model checks, the
per-time remainder constants, and separate routine and W1 freezes. The user
also accepted the A4.8a retrospective review and the A4.8b attempt-2 evidence
with the documented milestone-hash gap. The thirteenth revision records what
was checked and when. Attempt 2 remains the W1 reference for closure, with its
frozen inputs, seeds and acceptance bounds preserved.

## 10. Risks and open items

- **Cost.** `O(N^2)` per unit time for one shared bin (4.9) limits routine
  ensembles, and production needs the A6 decision on the clock schema.
- **More Unresolved results with more particles.** Every re-rating is a new
  chance of an A3 weak mark or an erased transfer, and under the transactional
  rule the run stops. A4 must report how often this happens in its fixtures.
- **Ambiguous orderings.** With non-dyadic transfers, for example at
  truncated edge steps, `e_B` grows by about a long-double ULP per inexact
  event. A draining step whose root lies within `delta` of its target then
  returns Unresolved (section 2.5), which stops the first qualification run.
  A4 must report how often this happens; the G1 fixtures are exact by
  construction.
- **Rounding drift of rebuilt orbits.** Each rebuild from rounded momenta adds
  ULP-level changes to `C_(-sigma)`. FWE17 bounds the per-event change; long
  runs (A5) must monitor the cumulative drift against equation 2.5.
- **Depth-limited trees.** G2 and G3 are exact up to the overflow bucket, whose
  probability is part of the compared law. Times are chosen so that it stays
  small (0.007 and 0.056).
- **Edge interplay.** Two-branch moves cross A3 edges of the other branch at
  arbitrary pitches. A3's unequal-step edge rule covers this, but A4 fixtures
  stay inside one bin per branch apart from the gap-crossing states of FWE17.
  Multi-bin two-branch fixtures belong to A5.

## 11. Review of 2026-11-29

An independent review checked the plan before the A4.8 freeze. It confirmed:
- the Lorentz maps, the orbit-change identity 2.3, the energy and canonical
  pseudomomentum ledgers, and the continuous-time hazard equations;
- the G1–G3 planning results, reproduced;
- the W1 mean-field and linear-noise values, checked independently.

It raised five points. Each was verified before this revision, and all five
were confirmed.

| # | Point | Verification | Change |
|---|---|---|---|
| R1 | Shared-bin arithmetic must preserve exact exhaustion | The review probe (`/tmp/sep-a4-review.ZvQRod/g1-tree-probe.log`) found a reachable G1 sequence whose integer budget is exactly zero, while the stored energy left `9.40e-27 J`, and both particles' next preparations were Unresolved. The A3 working-tree API is `PrepareMultiBinStep`. | Bin and anchor uncertainties and the exhaustion rule (2.5), reducing exactly to A3 for exact anchors; the regression and the per-path integer-budget check in FWE18; the A3 API named in 4.2 |
| R2 | The common-chart moments were wrong at edges and reflecting nodes, and the physics claim needed the full-rank statement | At an A3 edge, `M1 = [2 (D_+ - D_-) + b_+ h_- + b_- h_+]/(h_+ + h_-)`, which is far from `b` (`-68.38` against `-1.08` in a test case). At a reflecting node, `M1 = +-2 D/h`. One branch gives a rank-one `(p_par, E)` diffusion. | Moments by stencil type (3.2, FWE17); the rank statement in sections 1 and 3.2 |
| R3 | The finite-precision clock and mark contract was incomplete | The A2 `ValidClock` requires a positive residual for an armed clock, and the A2 advance requires a strictly future deadline, so a tied particle re-rated at its own deadline had no defined state. The per-branch mark checks cannot see an unreachable outcome in the combined four-mark distribution. | The due state, with positive and zero new rates, cutoff and restart (3.1); the combined four-mark grid check (4.4); new FWE21 and FWE23 cases |
| R4 | The control references were inconsistent, and the gap-crossing fixture was missing | The planning script's K1 tree re-rated a waiting particle before its first firing (stale rate initialised to `None`, falling back to the current rate). Its K4 tree moved on the current orbit but debited from the stale orbit. After the correction, K4's ledger closes (`3.8e-26`) and its law is unchanged (TV 0.0285); G3 K1 is TV 0.0112 (1.7 SE). With G2's cutoff, the minus branch is inactive at the plus branch's 90-degree point (`zeta_- = 0.0403` against a half-width of `0.0624`). | Script corrected; K1 and K4 defined precisely (4.10); values updated (5.2); fixture F-gap with explicit edges (5.3, FWE17) |
| R5 | FWE22 needed uncertainty-aware criteria and an explicit Extended path | The planning sample's mean error at `t2` rises from 0.0737 (`N = 8`) to 0.0875 (`N = 32`) within noise, so a "decreasing" criterion would fail on noise alone. | Six-SE mean bound with a frozen `B_k/N`; chi-square variance band `[0.7572, 1.2884]` with `beta_k/N`; depletion against the reference `p_N`; the Extended make target, orchestrator step and native path; the exit gate updated (sections 7 and 8) |

The probe evidence is in a temporary location (`/tmp/sep-a4-review.ZvQRod/`)
and is not durable. A4.8 re-derives every value that it freezes.

### Second review (2026-11-29)

The second review confirmed the stencil-specific moment equations and the
combined four-mark RNG check, and reproduced the corrected K1 and K4 reference
results. It raised four points. Each was verified, and all four were
confirmed.

| # | Point | Verification | Change |
|---|---|---|---|
| R6 | An uncertainty bound cannot establish exact depletion | The first revision set `W = 0` whenever `R <= e_a + epsilon_eval`. That absorbs genuine positive residuals in the band, and at a nominal target past the root it accepts a negative residual. A long-double budget makes G1 exact: `a h n` fits the 64-bit mantissa, so the review sequence reaches `B = 0` exactly. | Precise shared budget with error-free updates, a root-ordering table, and Unresolved before commit when the ordering is ambiguous (2.5). FWE18 cases for exact zero, a genuine residual inside the old band, and the ambiguous ordering. |
| R7 | A rounded tie can leave a positive recomputed residual | Probe (`/tmp/sep-a4-revised-review.1WFXl2/check.log`): equal stored deadlines `1.142857142857142857127`, residual `1.08e-19`, and the re-anchored deadline unchanged. The `tau_res <= 0` test misses it. FWE21 also said every due particle fires. | Due by stored deadline and by clock resolution; positive-rate due particles fire in key order and zero-rate ones stay paused (3.1); FWE21 corrected |
| R8 | The negative F-gap target needs A3's edge truncation | Recomputed independently: a full `-h` minus step would enter the minus branch's own gap, so the target truncates at `zeta_- = 0.0156123182057`, where the plus pitch rebuilds to `-0.0246649156469` (left-handed, active). This matches the probe to every printed digit. The first revision's `-0.0312` came from an untruncated step. | F-gap targets, the unequal minus-branch stencil and its rates (5.3) |
| R9 | FWE22 needs a finite-`N` statistical reference, and A4.9's reader was wrong | W1 has an atom at depletion, so the chi-square band is invalid. The printed band `[0.7572, 1.2884]` is `1e-9` per tail, not two-sided. Zero depletions do not establish `p_N = 0`. A4.9's routine reader required FWE22. | A predeclared independent counts-based reference ensemble (`R_ref = 65,536`); two-sample mean and variance tests with fourth-moment standard errors; a two-sample binomial depletion test with Clopper–Pearson bounds (FWE22). Routine reader FWE01–FWE21 and FWE23; FWE22 through its own Extended reader (A4.9). |

The probe evidence is in a temporary location
(`/tmp/sep-a4-revised-review.1WFXl2/`) and is not durable.

### Third review (2026-11-29)

The third review confirmed A4's entry gate, the corrected F-gap targets and
rates, and FWE22's separate Extended route. It raised four points. Each was
verified, and all four were confirmed.

| # | Point | Verification | Change |
|---|---|---|---|
| R10 | Shared-bin precision | Review probe (`/tmp/sep-a3-review-implementation.XsTICr/a4-g1-precision.log`): A3's `a` is long double (`a - binary64(a) = -3.0e-25 J`), so a single long-double budget rounds the first G1 drain by `-1.26e-29 J`. The plan wrongly assumed a binary64 `a`. Deciding on the quotient `B/abs(a)` can hide a genuine positive residual. | Two-term budget with error-free updates; every reader rebased from it; ordering by the exact energy residual `R = B - abs(a) d` before any division; a quotient-trap regression (2.5, FWE18) |
| R11 | Paused clocks could block selection | Section 4.3 selected the smallest stored deadline, which a due-paused particle keeps indefinitely. | Selection restricted to eligible positive-rate clocks (4.3); an FWE21 case with a paused particle followed by another particle's later firing |
| R12 | FWE22's convergence bounds were self-confirming, and its depletion test was too weak | Fitting `B_k` and `beta_k` to the reference and then checking the reference against them is circular. A 20,000-replica planning estimate gives `p_8 = 0.00205`, so 1,024 or 4,096 engine replicas expect 2.1 or 8.4 depletions, and zero is not rejected at `1e-9`. | Engine-against-reference tests with no fitted parameters. Convergence bounds from the next order of the system-size expansion, computed from 3.2 and 3.3 alone. A depletion test at `N = 8` with 32,768 engine and 262,144 reference replicas: it rejects `<= 25` or `>= 119`, detects `<= 0.19 p` or `>= 2.25 p` with power 0.999, and rejects zero outright (FWE22). |
| R13 | Interface fixtures were missing | No A4 fixture had a populated transmission stencil or a multi-bin weak mark, because every fixture used one bin per branch. | Fixture F-edge (5.5), with the transmission-stencil values and the weak mark after another particle's debit (probability `1.43e-19`); a forced F-gap trajectory through both helicities (5.3); FWE17 and FWE23 now use them |

The probe evidence is in a temporary location and is not durable. The planning
values come from `a4_shared_waves_reference.py` (`run_fedge`,
`run_fgap_forced`, `run_w1_depletion`).

### Fourth review (2026-11-29)

The fourth review raised four points before the A4.8 freeze. Each was verified,
and all four were confirmed.

| # | Point | Verification | Change |
|---|---|---|---|
| R14 | FWE23 failed on the firing particle first | Review probe (`/tmp/sep-a4-closure-review.otlcDs/fedge.log`): A landed on B's pitch on the same plus orbit, so A's re-preparation, which runs first, already hit the weak mark. | A drains onto a validation-only plus stop one step below the edge, and its re-preparation (minus branch only, rates 0.203 and 0.772 1/s, after its rebuilt minus orbit moves it into the upper minus bin) succeeds. B then fails with probability `1.43e-19`. FWE23 asserts B's key as the failure source and full bitwise rollback (4.6, 5.5, FWE23). |
| R15 | The depletion sizing was not exact | The planning code used a binomial approximation. The exact conditional test is hypergeometric: given the reference count 537, it rejects `<= 22` or `>= 127`, and its unconditional power is `0.9879` and `0.9716` at the declared factors. The review's recalculation was reproduced exactly. | Replaced by an exact one-sample binomial test against the **exact** `N = 8` law (master equation on 718,988 states, `p_8 = 2.118115e-3`): it rejects `<= 25` or `>= 126` and detects `<= 0.18 p` or `>= 2.36 p` with power 0.999, with no reference variability (FWE22) |
| R16 | The two-term budget needed one arithmetic contract | Section 2.4 still rebased the rebuilt branch from the rounded `W`. FWE18 listed four regressions while section 2.5 had five. | One arithmetic contract (error-free products and sums, renormalisation with discarded tails added outward to `e_B`, comparisons on exact expansions); section 2.4 rebases from `B`; FWE18 lists all five regressions, including the quotient trap |
| R17 | The convergence allowance needed a derivation | A third-cumulant closure gives the `1/N` variance correction but not the next omitted term. At `N = 8` the exact mean sits `0.17` below the mean field at `t3`, mostly not from the depletion atom. | The quadratic drift makes the mean equation exact. The cumulant equations through fourth order are frozen; the allowance is twice the computed next term plus a depletion-atom bound, justified per `N` in advance. `N = 8` is excluded from the expansion check and tested against its exact law instead (FWE22, 5.4). |

Verifying these points exposed three further defects, also corrected:
- **F-edge minus bins.** The fixture never declared the minus bins' energies,
  and the first redesign gave A its own minus quantum. The shared minus bins
  are now declared (8 and 2 of B's minus quanta). A's rebuilt minus orbit puts
  it `0.287 h` above its minus edge, so its rates use the truncated step
  (5.5).
- **FWE22 replica counts.** The procedure still said 1,024 engine replicas at
  every `N`, contradicting the depletion test's 32,768 at `N = 8`. The
  procedure now states both, with the cost (5.4) and a review note on D4
  (section 9).
- **Probability conservation.** The exact master equation conserves total
  probability to `3e-14` at `t3`, not the `1e-15` first written.

The probe evidence is in a temporary location and is not durable. The planning
values come from `a4_shared_waves_reference.py` (`run_fedge`,
`w1_exact_master_equation`, `size_one_sample_test`, `size_depletion_test`).

### Fifth review (2026-11-29)

The fifth review confirmed the fourth-review corrections. Its probe reproduced
three results:
- the F-edge outcome: A's plus branch stops, A's minus branch re-prepares, and
  waiting particle B hits the weak-mark guard;
- the 718,988-state exact W1 law, with `p_8 = 0.002118115`;
- the one-sample thresholds (`<= 25`, `>= 126`) and their stated power.

It raised two technical points before the A4.8 freeze. Both were verified and
confirmed.

| # | Point | Verification | Change |
|---|---|---|---|
| R18 | A branch stop was not distinguished from a particle stop | Section 4.5 drew no depth when "its destination is Absorbing", a rule carried over from one-branch A2. In F-edge, A's plus branch stops while its minus branch keeps `Q_A = 0.976 1/s`, so the rule could leave a live particle unscheduled. Stops were never defined for a two-branch record. | A branch-local stopped status (2.2): a latch with zero rate and no marks, out of the dependency sets, surviving orbit rebuilds and restarts. A rebuild across an unreached stop is InvalidInput. A particle is Absorbing only when every branch is stopped. A live firing particle always draws a fresh depth, armed if `Q_i > 0` and paused if `Q_i = 0` (4.5). Branch-stop cases in FWE21, and control K7. |
| R19 | The convergence allowance was wrong and underived | The atom shifts the mean by `-p mu_s` and `N Var` by `N p [(1 - p) mu_s^2 - v_s]`. The previous bound omitted the survival moments and the factor `N`: at `N = 8` and `t3` the exact shift of `N Var` is `0.662`, against `0.103` from that bound. Excluding an `N` in advance could shrink the gate, and "twice the next term" was asserted without justification. | The prediction now runs through the computed next terms. The atom bound comes from a supermartingale, `p_N <= exp(-4 N theta*)` with `theta* = 0.10426`, and from the support `[0, 12]`, with no samples. The remainder model is calibrated on exact laws at `N = 4` to `8` and validated there. Both `N = 32` and `N = 128` are required, and A4.8 does not freeze if the one-third power check fails (FWE22, 5.4). |

The review also noted that the `N = 8` engine ensemble of 32,768 replicas still
awaits confirmation under D4 (section 9). That decision is the user's and is
unchanged here.

The probe evidence (`/tmp/sep-a4-recheck.CbPzAz/`) is in a temporary location
and is not durable. The new planning values come from
`a4_shared_waves_reference.py` (`w1_exact_master_equation` with survivor
moments, `w1_depletion_bound`).

### Sixth review (2026-11-29)

Two review reports arrived together. They overlap on three points, and the
second adds a fourth. All were verified and confirmed.

| # | Point | Verification | Change |
|---|---|---|---|
| R20 | FWE21 needed a fixture whose event commits | FWE21's stop cases used F-edge's tiny-residual state. There, B's re-rating is Unresolved and A's whole event rolls back, so A's latch, fresh depth and minus event never persist. The planning script confirms the review's one-quantum probe: every preparation succeeds, and the smallest mark probability is `0.0019`. | F-edge's committing variant (5.5) with the frozen forced sequence E1–E3. FWE21 asserts the latch, exactly one fresh depth, a minus-only next event, no re-rating of A after E3, byte-identical cuts and restarts, and K7's failure. The tiny-residual state stays in FWE23. Forced replay is defined (4.10). |
| R21 | Stop and rollback rules were inconsistent across sections | Section 4.2 bypassed preparation only for inactive branches, and 4.6 rolled back only on Unresolved, though FWE21 expected InvalidInput for a stop crossing. Section 4.2 still said "long-double budgets" and called A3 uncommitted. | A branch-state table for active, inactive and stopped branches (2.2). Section 4.2 bypasses both inactive and stopped branches and names A3's commit. Section 4.6 rolls back atomically on Unresolved or InvalidInput, with a table of everything restored (budgets with `e_B`, dependency index, clocks, streams, event indices, ledgers), and names the failing key, branch and stage. The stop-crossing case moved to FWE23. |
| R22 | The remainder model was validated only inside its calibration range | The trend check over `N = 6, 7, 8` used the same sizes that set `C_m` and `C_v`. The planning script also shows that the scoring reference cannot resolve the `1/N` mean correction at `N = 128` (tolerance `0.016` against `0.011`). | A target-size preflight at A4.8: the constants are frozen first, then an independent precision ensemble with 4,194,304 replicas per size is drawn. Its record is kept at each checkpoint, and its acceptance covers consistency, resolution (`6 SE_pre <= 0.75 SE_ref`) and the one-third margin. A failure blocks the freeze and is never answered by widening or dropping a size (FWE22). |
| R23 | The exit gate needed an evidence checklist | The gate listed requirements, but no record of the evidence that meets them. | A closure record (section 8): the D4 decision, frozen-reference revisions and hashes, the preflight record, build identity and report path for every required run, all seven verdicts, predecessor byte identity, and a declared detector for each of the twelve mutants |

Both reports note that D4's change to 32,768 engine replicas at `N = 8` still
awaits the user's confirmation. It is now the first item of the closure
record.

The probe evidence (`/tmp/sep-a4-stops-review.bt0HkJ/`) is in a temporary
location and is not durable. The new planning values come from
`a4_shared_waves_reference.py` (`run_fedge_commit`,
`w1_preflight_resolution`).

### Seventh review (2026-11-29)

The seventh review checked the plan at the checksum it last reviewed and
raised three points. All were verified and confirmed.

| # | Point | Verification | Change |
|---|---|---|---|
| R24 | The FWE22 preflight did not verify the allowance it scores against | The rule `abs(D_hat) <= 6 SE_pre + A` accepts a true discrepancy up to `A + 12 SE_pre`. The model allowance alone, near `1e-5`, cannot be bounded by any feasible ensemble. | Scoring allowance `A_j = A_model,j + delta_j`, with a predeclared margin `delta_j = SE_ref,j`. The preflight requires twelve simultaneous upper bounds (`z_s = 6.4945`, `1e-9` total) to lie inside `A_j`. It is sized at `R_pre = 128 R_ref`, where a correct model fails with probability at most `1.7e-5` (planning script). A pass bounds the scoring check's false-FAIL probability by `2.4e-8`. |
| R25 | The predecessor comparator stopped at FWE09 | `compare_fwe_predecessors.py` sets `PREDECESSORS` to FWE01–FWE09, and its coverage check is a union over layouts. The review's probe showed it accepting a report with an altered FWE16 metric. | An A4 mode (task A4.6) over FWE01–FWE16: exact required-layout set, per-layout presence and PASS, and seeds, metric lexemes, per-rank metrics and CSV bytes compared. Four negative self-tests must be rejected. The A1/A2 mode is unchanged. The closure record names this mode. |
| R26 | Two declared mutation detectors could not detect their mutants | The FWE20 mark identity is decided at branch level, so a swap within a branch is invisible to it. At FWE21's E3, A is not re-rated, and a deterministic deadline reset replays and restarts byte-identically. | An FWE20 full-mark identity: two searched keys in swap-sensitive intervals, asserting the full `(branch, direction)`. A new fixture, F-ulp (5.6): a featherweight particle whose transfer is `2^-73` of the bin, so a neighbour is genuinely re-rated with a bitwise-equal `Q`. FWE21 asserts that the neighbour's anchor and deadline are unchanged. |

The review again notes that D4's change to 32,768 engine replicas at `N = 8`
awaits the user's confirmation.

The probe evidence (`/tmp/sep-a4-sixth-review.jv3yeS/`) is in a temporary
location and is not durable. The new sizing comes from
`a4_shared_waves_reference.py` (`w1_preflight_resolution`).

### Eighth review (2026-11-29)

The eighth review confirmed the FWE20 full-mark identity. It raised three
points. All were verified and confirmed.

| # | Point | Verification | Change |
|---|---|---|---|
| R27 | The F-ulp fixture could not re-rate C | A3's magnetic audit (`AuditOneBinMagneticTransfer`) requires the stored binary64 energies to change with the debit's sign. A sub-ULP debit is the "erased transfer" Unresolved case that 4.6 already listed. The review's live-kernel probe returned that Unresolved. | A two-bin F-ulp (5.6): a visible debit of `2^-49` of the plus bin. C's total rate is dominated by a minus bin `2^14` times larger, so its plus marks change while `Q_C` stays bitwise equal. The planning script reproduces the review's kernel values (`Q_C = 6.063860864 1/s`, weakest mark `7.88e-6`). FWE21 now fires A at a time different from C's anchor time, so a deadline reset is visible. |
| R28 | Predecessor coverage was not defined per build and layout | The archived A3 reports split each source build into `{FWE01, FWE02, FWE03, FWE10}` and `{FWE04–FWE09, FWE11–FWE16}`, while each native report holds all 16. The evidence is under `/tmp` and came from the pre-commit worktree. | The A4 comparator mode requires both source reports with their exact memberships in each build, and all 16 tests in each native MPI report. It rejects extra, missing, misplaced or duplicated IDs. The baseline is regenerated from a clean `41abac0` and archived durably. Two further negative self-tests were added. |
| R29 | The FWE22 coverage claims rested on normal tails | The bounds `abs(D_hat) + z_s SE` assume normal estimators out at 6.5 sigma, which the central limit theorem does not guarantee. The sample size could also be enlarged after inspection. | Distribution-free bounds on the almost-sure support `[0, 12]`: empirical Bernstein for the mean, and Bernstein on the squared deviations for `N Var`. `R_pre` is frozen from a disjoint pilot and never enlarged after inspection. Repeated attempts spend `2^-k * 1e-9`. The planning sizes become 256 and 512 times `R_ref`, against 128 under the normal approximation. The quoted probabilities are now labelled sizing estimates. |

The review again notes that D4's change to 32,768 engine replicas at `N = 8`
awaits the user's confirmation.

The probe evidence (`/tmp/sep-a4-seventh-review.ubtU6e/`) is in a temporary
location and is not durable. The new planning values come from
`a4_shared_waves_reference.py` (`run_fulp`, `w1_preflight_coverage`).

### Ninth review (2026-11-29)

The ninth review confirmed the revised F-ulp fixture and the description of
the archived A3 reports. It raised two points. Both were verified and
confirmed.

| # | Point | Verification | Change |
|---|---|---|---|
| R30 | The finite-sample variance bound was underspecified | The plan named "a Bernstein bound on the squared deviations" but did not say how their variance is obtained without the true mean, how the error budget is split, or which variance normalisation is scaled by `N`. The planning script used Gaussian fourth moments. The review's convexity argument checks out: the sample variance of `(omega_i - c)^2` is a quadratic in `c` with leading coefficient `4 s^2 >= 0`. | The full construction in FWE22's preflight. Empirical Bernstein (Maurer and Pontil, Theorem 4) on `(omega_i - mu)^2`, with the variance and range taken at the larger endpoint of the mean's confidence interval. An explicit allocation: twelve events, each at `alpha_k/12`, two-sided, so `L = ln(48/alpha_k)`, with the mean event shared at each checkpoint. The mean-substitution term `w_m^2` and the `s^2/R` normalisation term are included. The statistic is the unbiased `s^2`, scaled by `N`. The sizing script now uses the same formula (sizes unchanged: 256 and 512 times `R_ref`), with its fourth-moment approximation labelled as sizing only. |
| R31 | The comparator would reject valid A4 reports | A4.6 required exact A3 membership and rejected extra IDs, while A4.9's routine reports also carry FWE17–FWE21 and FWE23. | Two frozen membership tables: A3's baseline table, and an A4 candidate table that A4.9 declares next to the runner. Each report is validated against its own full table, then its FWE01–FWE16 subset is compared with the baseline. Two self-tests are added: a valid A4 candidate passes, and the same candidate with one predecessor removed fails. An A4 ID missing from its declared report is also rejected. |

### Tenth review (2026-11-29)

The tenth review confirmed both ninth-review corrections. It checked the
variance algebra in exact rational arithmetic, and the archived A3 report
memberships. It raised one numerical rule and one ordering clarification.
Both were verified and confirmed.

| # | Point | Verification | Change |
|---|---|---|---|
| R32 | A certain depletion ordering can leave the stored root pitch ambiguous | Section 2.5 placed the root by division once `R < -e_B`, but with `e_B > 0` the root distance is only known to `+-e_B/abs(a)`. In the planning example, `B = abs(a) (1/64 + 2^-54)` and `e_B = abs(a) 2^-60` give `R = -1.04e-10 J`, far below `-e_B`, yet the root interval's ends round to the adjacent doubles `0.515625` and `0.5156250000000001`. | A root-interval rule (2.5). The event commits only if both ends give the same stored pitch and destination, and the ledger bound gains the worst-case energy discrepancy. Otherwise it is Unresolved with a full rollback. FWE18 gains two regressions, the ambiguous case and a companion inside one rounding cell, for seven in all. 4.6 and A4.1 cite the rule. |
| R33 | The FWE22 freeze order contradicted `delta_j = SE_ref,j` | `delta_j` is the scoring reference's standard error, so it could not be frozen "before any target-size evidence". | An explicit five-step order: model allowance, then the scoring reference frozen (which fixes `delta_j`), then the pilot, then the preflight, then the scoring criterion. The reference's discrepancies are not computed before the preflight passes. |

### Eleventh review (2026-11-29)

The eleventh review found the tenth revision ready to implement. It
reproduced both FWE18 planning cases in exact arithmetic, including the
`9.81e-26 J` bound, and confirmed the FWE22 freeze order. It asked for one
clarification, which was verified and confirmed.

| # | Point | Verification | Change |
|---|---|---|---|
| R34 | "No step past the root" must mean the unrounded physical step | A3's depletion contract (A3 plan section 2.3) targets the rounded root. The stored pitch may lie on either side of the exact root, and the difference is covered by A2's `exactDepletionError` in the magnetic bound. The review's live-kernel probe (`/tmp/sep-a4-tenth-review.S2d3bF/`, not durable) stored a root at `0.515624999999999986` as `0.515625`, with `W = 0`. Read literally, A4's sentence would have forbidden that. | The sentence now refers to the unrounded step, and the stored pitch may round to either side. The interval's worst-case discrepancy is the depletion-roundoff term, replacing `exactDepletionError` (its `e_B = 0` case). FWE18 adds the mirrored companion, `B = abs(a) (1/64 - 2^-56)`, which rounds up past the root and commits with the same `9.81e-26 J` term. The planning script reproduces it. |

### Twelfth revision (2026-11-29): first implementation round

The first implementation round produced the A4 engine and tests, an A4.8
attempt-1 rejection of W1, and a code review of 2026-11-29 with its fixes.
During the fixes the implementer edited this plan in four places (R35–R38).
Each edit was checked against the code and recomputed here. The user then
asked for the W1 rule and the A4.8 structure to be revised (R39–R41). No
FWE22 engine ensemble had been drawn. The W1 changes were based on the
independent calibration and planning calculations.

| # | Point | Verification | Change |
|---|---|---|---|
| R35 | A rebuild can move a declared stop outside the rebuilt component (implementer's edit, 2.2) | The review found that the A3 rule returned InvalidInput when a stop fell outside a rebuilt component, though the particle was still inside the stop and nothing was crossed. The outcome depended on history. The shared-mode kernel now drops such a stop from that stencil, so the particle reflects at the component edge, and the particle record keeps the declaration. The A3 path keeps its InvalidInput rule; FWE01–FWE16 are byte-identical to the `41abac0` baseline. FWE18's halving fixture checks all three cases: a stop outside the component, a reachable stop that still cuts, and a start past its stop that returns InvalidInput. | Kept as written in 2.2 |
| R36 | The depletion-roundoff term had no upper bound (implementer's edit, 2.5) | The review reproduced a kernel defect: a depletion flag left over from a rejected trial survived edge-positivity halving. The bin was zeroed while still holding 49% of its energy, and the discarded energy passed every audit as "roundoff". When every root rounds to the same stored pitch, the root lies within half a binary64 gap of it, so the term is at most `abs(a)/2` times the larger adjacent gap. The audit now enforces that cap. For the FWE18 companions at `0.515625` the cap is `abs(a) 2^-54 = 3.7e-25 J`, above their `9.81e-26 J` term. | Kept as written in 2.5 |
| R37 | Halving needed a regression (implementer's edit, 2.5) | Fixture values: `zeta = -0.99`, `h = 1/32`, `B = 0.03 abs(a)`. The full step contains the root and fails positivity; the half step does not. The kept residual is `0.014375 abs(a) = 9.56358e-11 J` with the plan's `abs(a) = 6.6529e-9 J`. The fixed kernel and the standalone `--shared-target` check reproduce it in strict and sanitized builds. | Added to the regression list of 2.5, item 5. FWE18 now lists eight regressions |
| R38 | F-ulp's equal total was argued in binary64, but the clock sums in long double (implementer's edit, 5.6) | With a 64-bit significand, one ULP of `Q_C` in `[4, 8)` is `2^-61 = 4.34e-19 1/s`, larger than C's mark change of `3.3e-19`. Equality then depends on the represented operands and the summation order. FWE21 now checks both before the clock assertion. | Kept as written in 5.6 |
| R39 | The FWE22 calibration-range check was a sign test (A4.8 attempt 1) | Attempt 1 failed the non-increasing check at `t1` (mean: 0.00154118, 0.00157737, 0.00160554) and at `t2` (`N Var`: 13.0376, 13.2089, 13.4870). A two-term fit `a + b/N` through `N = 6` and `8` reproduces the `t1` mean value at `N = 7` to `6e-7`, with `b/a < 0`. For a correct model, `N^p abs(R) = abs(a + b/N)` rises whenever `b` and `a` have opposite signs. A correct model therefore fails the check whenever its next coefficient has the opposite sign, whatever `N` is. The expansion through its computed next terms also agreed, within 2 SE at all twelve target points, with an independent planning simulation (`2^20` replicas, its own code and RNG). That simulation is not used by any gate. | Replaced by three validations that test the model's claims: local order at least `p - 1/2`, a hold-out bound at `N = 8` from `N = 4` to `7`, and strict term ordering at the target sizes. On attempt 1's data all three pass; see the values in FWE22. The target-size preflight, unchanged, remains the evidence for the bound at `N = 32` and `128`. |
| R40 | One remainder constant over three times made the `t1` allowance fail its margin | The global `C_v = 933.238` comes from `t3` at `N = 6` and was applied at `t1`. At `N = 32`, `t1` it gives `A_model,v = 0.0359` against the planning `SE_ref = 0.0324`. Per-time constants give `0.00738` there; at `t3` they are unchanged. | `C_m(t_k)` and `C_v(t_k)` are calibrated per time. This tightens every `t1` and `t2` allowance and leaves `t3` unchanged. |
| R41 | One A4.8 freeze blocked the routine tests on the W1 reference | FWE17–FWE21 and FWE23 share no input with W1. Their engine runs cannot inform the W1 freeze, whose reference is independent and whose FWE22 sample is drawn only after A4.8b. The single freeze nevertheless gave all six routine cases a prerequisite ERROR before any engine event. | A4.8 is split into A4.8a (routine values, gating FWE17–FWE21 and FWE23) and A4.8b (W1, gating FWE22 only). A4.8a must include the values the review found missing (F-edge `M1`, `M2` and `Sigma q Delta p_par`, the F-ulp inputs, the section 2.5 outcomes and the FWE20 keys, all from the script), with a hashed record checked by each routine callback. The W1 attempt-1 receipt is kept, and the next W1 attempt is attempt 2, at `alpha_2 = 2.5e-10`. Its sizes stay at 256 and 512 times `R_ref`. |

### Thirteenth revision (2026-11-29): closure evidence and W1 scoring

- **R42 — W1 comparisons.** The frozen scoring reference is compared with
  the expansion at `6 SE_ref,j + A_j`. The engine is compared with the
  exact law at `6 SE` for `N = 8` and with the independent finite-`N`
  reference at `6 sqrt(SE_e^2 + SE_ref^2)` for `N = 32, 128`. The latter
  comparisons use no model allowance. The one-third preflight margin uses
  `6 SE_ref,j`, the statistical part of the first tolerance. Section 7
  describes the implemented criteria.
- **R43 — W1 endpoint atoms and depletion reporting.** The target-size
  preflight tests unconditional moments on `[0, 12]`. Its upper-atom
  counts at `t1`, `t2`, `t3` were `(0, 0, 98)` of 16,777,216 replicas per
  checkpoint for `N = 32` and `(0, 0, 0)` of 33,554,432 for `N = 128`.
  The lower-atom reference intervals and the exact `N = 8` power
  boundaries in section 7 were recomputed from the archived histograms and
  exact law. The conservative declared power targets stay at `0.18 p_8`
  and `2.36 p_8`.
- **R44 — A4.8a review chronology.** The independent routine derivation
  had been frozen for its tests, but the detailed review of its values
  came after the initial routine engine runs. The retrospective review
  found the derived values consistent with the plan. It checked the
  current frozen record and header by regenerating both from
  `freeze_a4_shared_waves.py` and comparing bytes. Their respective
  SHA-256 values are
  `08ea123d2b5ad7e6264f3e4578ea539f406ad2c9c87a5840322f1c7ec687e394`
  and `1ca018f001e182f092bd266af599534da90f33e650820b61c52ec1106c2bcb39`.
  Section 9 records acceptance of that chronology for this closure.
- **R45 — A4.8b attempt-2 provenance.** Calibration, scoring reference and
  sizing were written in that order, followed by preflight and final
  scoring. The archived stage-2 records already carry the raw histogram
  hashes. The final digest covers the calibration, scoring summary,
  raw histograms and other declared assets. Separate contemporaneous
  milestone digests for the step-1 calibration and step-2 scoring summary
  are unavailable. The execution log, file timestamps and derivation code
  establish the recorded ordering. They do not provide the missing
  milestone digests. Section 9 records acceptance of this limit.
- **R46 — Extended path.** FWE22 requires explicit selection. Its source
  wrapper runs strict before ASan/UBSan and stops on failure. Native
  scoring uses the same reference and engine stream keys. All four
  layouts remain required for closure and their science metrics are
  compared.

The W1 archive passed `freeze_a4_w1.py --verify-qualified` for attempt 2.
That check recomputes the input digest, checks the final PASS flags and
rebuilds the frozen header text in memory. The independent
[archive replay](../../../test_output/srcSEP/a4-closure.hh4rf2/w1-review/reference-archive-check.json)
also recomputed all twelve mean and scaled-variance preflight bounds,
allowances and margins, and the reference-versus-expansion residuals and
tolerances in `result.json` using the archived integer histograms. The
largest `U_j/A_j` values were `0.56560` for `N = 32` and `0.76766` for
`N = 128`. Both checks cover the independent reference. FWE22 engine
verdicts require the runs in section 8.

| Attempt or asset | SHA-256 and provenance |
|---|---|
| Attempt-1 rejection receipt | `3ac4f87b7865e61bca28bb6b5a2cd28e70214d7da85da10a6c56472f1b9dde10` |
| Attempt-2 input digest | `c5c6219a686809ab68dfd7b9db4b2fe1d8a779147bb5e5bc440c5aae79b17778`, reproduced by `--verify-qualified` |
| Attempt-2 frozen header | `3c25f1454ecb09cf03f44c025306e7783728fc33191e0e9c4e9f2a6444d11c5c`, byte-identical to the header in the W1 archive |
| Attempt-2 `counts.so` | `cc62d4f8850e7d6f86c25168b1b44786acb8c569f0716118806496fd563ae773`, measured from the binary used by attempt 2 and matching the attempt-1 build record. The attempt-2 input digest covers its source and outputs. |
| Attempt-2 `cumulants.so` | `4a89dda02297543f030c004210eaff25da28bc7d0829f8984d0ab966ee8ece1a`, measured from the binary and recorded in hashed `expansion.json` |
| Attempt-2 `result.json` | `91d1007c5036d49a1188666aec73ffeec87f54364316776164e514b0722d2d03`, measured during the independent archive replay |
