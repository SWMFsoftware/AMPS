# Phase A4 plan: both branches and many particles sharing finite wave bins

Written 2026-11-29. **Status: plan accepted; implementation not started.**
The user accepted decisions D1–D7 (section 9) on 2026-11-29. Implementation
starts only on an explicit request and after the A3 exit gate. The acceptance
values of section 7 are frozen by task A4.8 before the first engine run.
Revised twice on 2026-11-29 after independent reviews. All five points of the
first review and all four of the second were confirmed (section 11).
Decisions D1–D7 are unchanged. It expands row A4 of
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
| Planning computations | [a4_shared_waves_reference.py](a4_shared_waves_reference.py), written from this document only. It does not include or call any srcSEP code. All numerical values in section 5 come from it. |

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

The four arrays `W_(sigma,h,k)` share the k edges. For branch `sigma`, the A3
`PrepareSupport` maps them to that orbit's pitch line. The helicity follows
the sign of `zeta_sigma` and the charge. At a given phase point, branch
`sigma` is:

- **active** if `zeta_sigma` lies in a populated connected component of that
  branch (A3 sections 2.2 and 4.1). Its rates are then the A3 rates.
- **inactive** if `zeta_sigma` lies in a zero-power interval of that branch:
  its 90-degree gap, an empty band, or outside its pitch support. Its rates
  are then zero, and this is **not** an error.

A3's InvalidInput for a declared start in a zero-power interval stays the
right answer for single-branch preparation. The A4 particle record instead
asks for the branch activity and receives a typed **Inactive** result
(decision D7). A particle with both branches inactive has zero total rate;
its clock is paused.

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
     `(zeta_(-sigma), W_(-sigma,beta))`. This is exact, because a `sigma`
     event does not change any `-sigma` bin.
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

1. **Precise shared budget.** Each bin keeps its budget `B` in long double.
   - Each event subtracts its transfer `a_i Delta zeta_i`, computed with
     error-free transformations (an fma-based exact product and an exact sum).
   - The bin also keeps `e_B` [J], the sum of the rounding errors actually
     committed. An exactly representable update adds zero.
   - The published binary64 `W` is the rounding of `B`. Readers' anchors are
     rebased to `(their pitch, B)`, with `B` and not the rounded `W`.
2. **Root ordering.** For a draining candidate, the firing particle compares
   the root distance `r = B/abs(a_i)` (long double) with the candidate
   distance `d`: the nominal step, or the distance to the edge or stop. The
   root uncertainty is `delta = e_B/abs(a_i)`, plus the division's rounding.

   | Ordering | Outcome |
   |---|---|
   | `r < d - delta` | The root lies inside the step: depletion target at the root (the A3 contract) |
   | `r > d + delta` | The root lies beyond: nominal target, and a genuine positive residual is stored |
   | `r = d` exactly, with `e_B = 0` | Exact exhaustion at the target: `W = 0` exactly, re-anchored with zero uncertainty |
   | otherwise: `abs(r - d) <= delta` with `e_B > 0` | The ordering is ambiguous at the budget's precision: Unresolved before commit (4.6) |

   No residual is ever set to zero by a tolerance, and no step past the root is
   accepted.
3. **G1 is exact.** In the G1 fixtures every transfer is `+-a h`, with `a` a
   binary64 value and `h = 2^-5`. `a h n` fits the 64-bit long-double
   mantissa for `abs(n) <= 2^11`, so `B` stays exact (`e_B = 0`), and the
   review sequence reaches `B = 0` exactly at the lattice node.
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
     `B = W0 - a h n_net` exactly and `e_B = 0`.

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
    anchors, and either the prepared step (targets, rates, staged transfers)
    or Inactive;
  - total rate `Q_i`, the A2 anchored clock, the keyed RNG stream state and
    the per-particle event index.
- **Dependency index.** For each bin, the particles whose prepared steps read
  it: the bin of a target, or a one-sided coefficient at an edge state.

### 4.2 Preparation of one particle

For each branch:
- If the branch is inactive, its rates are zero.
- Otherwise, call the A3 multi-bin preparation on that branch's context and
  state, with anchors rebased on the shared long-double budgets of section 2.5.

The A3 implementation in the working tree (uncommitted, under independent
verification) provides this as `MultiBinContext`, `MultiBinState`,
`PrepareMultiBinStep` and `AdvanceMultiBin` in `util/sep_finite_wave_jump.h`.
`PrepareFiniteWaveStep` is the A2 one-bin entry point. The names are confirmed
when A3 is committed.

`Q_i` is the sum of the branch rates. A typed Unresolved from either branch
stops the engine (parent plan decision 7.6), and the transactional rule of 4.6
applies.

### 4.3 Next event

The next particle is the one with the smallest deadline, with ties broken by
the smallest key. If that deadline lies beyond the requested cutoff, every
clock's `now` advances to the cutoff with all anchors unchanged, and the engine
returns.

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
   - Draw a new depth, unless its destination is Absorbing or `Q_i = 0`, in
     which case the clock is unscheduled with zero depth, as in A2.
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
(decision D5):
- If every preparation succeeds, the cell state, clocks and streams are
  replaced together.
- If any preparation returns Unresolved, the event is rejected. Every particle,
  bin, clock and stream is left as it was before the event, and the engine
  stops with that typed status. Examples are a weak mark at an edge (A3
  FWE15) and an erased transfer.

A non-transactional engine (control K6) would publish a half-updated cell.

### 4.7 Cuts, restart and determinism

- The engine state persists across outer cuts and restarts: every record,
  clock, stream and bin. A cut only advances `now`.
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

### 4.10 Negative-control modes

These are validation-study only, as the FWE07 and A3 controls are:

| Control | Defect |
|---|---|
| K1 | Stale shared-bin rates: a particle keeps the total rate and deadline of its last own event, or of `t = 0` before its first event. It is never re-rated after another particle changes a bin. |
| K2 | Premature mark: branch and direction are chosen when the threshold is drawn |
| K3 | Single-branch clock: the hazard uses only the branch of the particle's previous event |
| K4 | Stale other-branch orbit: the other branch's rates are evaluated on the orbit from before the event. Its targets and transfers are still staged on the rebuilt orbit, so the ledger closes and only the rates are wrong. |
| K5 | Order-dependent RNG: streams keyed by processing order instead of particle key |
| K6 | Non-transactional failure: a re-rating failure leaves a partially updated cell |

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

**Cost.** A useful gate needs about 1,024 replicas (4.4% variance error;
six-SE band ±27%). One event re-prepares every particle sharing the bin
(4.9), so `N = 128` costs about `1.6e6` re-preparations per replica, about
`1.6e9` for 1,024 replicas. At one microsecond each, that is half an hour in a
strict build and longer with sanitizers. This sets decision D4.

## 6. Tasks

| Task | Work | Done when |
|---|---|---|
| A4.1 | Two-branch particle record: orbits, branch activity with the typed Inactive result, orbit rebuild and anchor rebasing (sections 2.2 and 2.4); shared long-double budgets with error-free updates, the root-ordering rule and Unresolved on ambiguity (section 2.5) | Unit checks inside FWE17 and FWE18 |
| A4.2 | Cell context and dependency index (4.1) | FWE17, FWE18 |
| A4.3 | Event engine: selection, firing, re-rating, the due state of 3.1, the combined four-mark check, transactional events, cuts and restart (4.3–4.7) | FWE18, FWE19, FWE21, FWE23 |
| A4.4 | Ledgers: identities of equations 2.5 and 2.6, background receipt, operand bounds (4.8) | FWE17 |
| A4.5 | Reference module linking no RC or kernel code: G1 generator with Krylov and dense `expm` in long double, and its integer budget; G2 and G3 tree builders with independent Lorentz maps; per-stencil pitch moments; mean-field and linear-noise integrators (equations 3.2 and 3.3); the counts-based W1 reference ensemble. Frozen values come from a committed mpmath/scipy script. | FWE17, FWE18, FWE19, FWE22 |
| A4.6 | Comparison utilities: class pooling for six standard errors, deterministic rate identities | FWE18, FWE19 |
| A4.7 | Control modes K1–K6 (4.10) | FWE20, FWE21, FWE23 |
| A4.8 | Derive and freeze the acceptance values of section 7 with a committed derivation script, before the first engine run. This includes the FWE15/F-gap targets and rates, the section 2.5 regression outcomes, and FWE22's reference ensemble (seeds, `R_ref`, summary statistics) with `B_k` and `beta_k`. | Values recorded here and reviewed |
| A4.9 | Descriptors FWE17–FWE23 (D1), runner, make target, routine orchestrator step `finite-wave-energy` whose reader requires FWE01–FWE21 and FWE23 (missing or SKIP is ERROR), manifest (238 + 6 = 244 routine IDs, with FWE22 Extended under D4), and the separate Extended make target and orchestrator step `finite-wave-energy-extended` whose reader requires FWE22 (section 7), native callbacks on one and two ranks | Strict, ASan/UBSan and native PASS |
| A4.10 | Planted-bug probe: K1–K6 as code mutations; a missing rebase of the other branch's anchors; the plus/minus order of the mark; `Delta C_(-sigma)` with the wrong sign; double-counted re-rating of the firing particle; a deadline reset for unchanged rates. Then documentation, as A3.10. | Every mutant FAILs at least one test with no ERROR; recorded in STATUS.md |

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
  - the F-gap states and crossing events of 5.3 have the stated activity,
    helicity, rates and closed ledgers;
  - equations 2.5 and 2.6 hold per event and over sequences of up to 64 events within
    the accumulated operand bounds;
  - the background receipt is recorded and is not part of the canonical audit.

**FWE18 — shared-bin lattice master equation (G1).**
- **Procedure:**
  - `N = 2` and `N = 3`, with 65,536 engine paths each;
  - the exact law at the two times of 5.1;
  - the engine's prepared rates against the generator entries at every visited
    state (128 eps);
  - the four regressions of section 2.5, item 5: exact zero, a genuine
    positive residual inside the old binary64 band, an ambiguous ordering
    returning Unresolved before commit, and the integer budget along every
    Monte Carlo path.
- **Acceptance:**
  - every pooled state class within six binomial standard errors;
  - depletion and stop probabilities and the mean `W` within six standard
    errors;
  - the rate identity at every visited state;
  - the four regressions of section 2.5 with their exact outcomes.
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
  - save and restore at the tied time.

  - a tie in which the stored deadlines are equal but the recomputed residual
    is positive (the second review's case).

  In each case, due particles with positive rates fire in key order at the
  tied time, due particles with zero rates stay paused, and the path equals
  the uninterrupted one byte for byte;
- control K5, which must fail the permutation check.

Violations are FAIL, and setup failures are ERROR.

**FWE22 — weight convergence (W1).**
- **Procedure:** `N = 8, 32, 128` with `R = 1024` engine replicas each, at the
  three times of 5.4. The represented weight, `W0` and the time grid are
  identical for all `N`.
- **Finite-`N` statistical reference.** W1 has a discrete finite-`N` law with
  an atom at depletion, so neither a Gaussian nor a chi-square model of the
  replica values is valid.
  - The reference is a **predeclared independent ensemble** of the same
    discrete chain: a counts-based direct simulation in the test sources (no
    engine, kernel or RC code), with `R_ref = 65,536` replicas per `N`.
  - Its seeds, `R_ref` and summary statistics are frozen by A4.8 before the
    first engine run.
- **Acceptance** (frozen by A4.8). Every criterion carries the uncertainty of
  both samples, and none requires a monotone sample statistic. The planning
  sample's mean error at `t2` rises from 0.0737 at `N = 8` to 0.0875 at
  `N = 32`, within noise.
  - **Mean:** the engine mean agrees with the reference mean within
    `6 sqrt(SE_e^2 + SE_ref^2)` at each `N` and `t_k`. The reference mean agrees
    with the mean field within `6 SE_ref + B_k/N`, with `B_k` frozen from the
    reference ensemble.
  - **Variance:** the engine sample variance agrees with the reference
    variance within six standard errors. Each standard error comes from the
    respective fourth central moment:
    `Var(s^2) ~ (mu_4 - sigma^4 (R-3)/(R-1))/R`, which covers the depletion
    atom and every other non-Gaussian feature. The reference's
    `N Var/Sigma_ww` must approach 1, within its own uncertainty plus a frozen
    `beta_k/N`.
  - **Depletion:** the engine count `k_e` out of `R` and the reference count
    `k_ref` out of `R_ref` pass a two-sample binomial test at `1e-9` per tail.
    Zero observed depletions never establish `p_N = 0`; they enter as counts
    with their Clopper–Pearson bounds. The ordering of `p_N` across `N` is
    claimed only if the reference's Clopper–Pearson intervals separate at
    `1e-9`; otherwise it is reported as unresolved.
- **Execution path (Extended).**
  - FWE22 is a `RuntimeClass::Extended` descriptor, outside the routine
    manifest and the routine nightly run.
  - It runs through `make -C srcSEP test-finite-wave-energy-extended` (strict
    and ASan/UBSan source builds), through the orchestrator's long-tier step
    `finite-wave-energy-extended`, whose reader requires FWE22, and natively
    through `./amps --test FWE22` on one and two ranks.
  - It stays required for A4 closure (section 8).

**FWE23 — engine typed failures and transactional events.**
- An Unresolved re-rating of a non-firing particle (an A3 weak mark at an
  edge) rejects the whole event: every particle, bin, clock and stream is
  unchanged and the engine stops.
- A combined four-mark distribution in which each branch passes its own
  plus/minus check, but one positive outcome owns no RNG grid point (4.4),
  returns Unresolved before any draw, with nothing changed.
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
