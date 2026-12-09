# Phase A5 plan: the phase-population continuum reference and the outer chronology

Written 2026-11-29. **Status: all twelve decisions of section 9 accepted
by the user on 2026-11-30. The user requested implementation and testing
on 2026-11-30. The A4 exit gate closed on 2026-12-04. A5 engine development has begun.** The [A4 closure record](../../../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/CLOSURE.md) satisfies D9. A5.11 separately requires a clean-revision predecessor replay. Section 9 was revised the same day after a
first maintainer review and again after seven independent reviews
(section 12), the fourth
with a second pass, and the fifth to seventh on 2026-11-30. An eighth review on
2026-11-30 changed sections 3.3, 4.1, 5.0, 5.8, 5.9, 6, 7 and 11 and the
script's SX1, not section 9; the user confirmed its L1-X placement the
same day. A ninth review, also on 2026-11-30, changed sections 2.7, 4.4,
5.0, 5.8, 5.9, 6, 7, 8 and 11 and the script's SX1, SL1X and S9, not
section 9; the user confirmed its agreement bound and its per-cap method
the same day. The closure corrections after review 9 are recorded at the
end of section 12. The user accepted the A5.7 pilot sizing of FWE26 and
FWE30 on 2026-11-30 (section 12, user decisions). The user first accepted the 20% minimum
detectable effect of FWE26 (part of D10) and D12 with option (a), in which
the ASan/UBSan layout runs the full ensemble split across processes. The
user then accepted D1–D12 as recommended, including the readings of
ambiguities 11, 12 and 15 that D4 depends on. On 2026-11-30 the user also
confirmed the review 5 revisions to D6 and D12. On 2026-12-04 the user
confirmed the review 7 clarifications to D3 and D12. A5.9 freezes each
fixture before its first nominal engine score. The W1/E1 and S1 receipts
are now versioned in [a5_reference](a5_reference/README.md). FWE26 and FWE30 cannot be accepted
before the reference-simulator pilot of decision D9 has run.

This plan expands row A5 of
[SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md](SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md)
section 5. That roadmap requires each later Track A phase to have its own
detailed plan and the user's approval before work starts. It follows the
structure of [A4_SHARED_WAVES_PLAN.md](A4_SHARED_WAVES_PLAN.md).

| Item | Reference |
|---|---|
| Entry condition | A4 gate ([A4 plan](A4_SHARED_WAVES_PLAN.md) section 8): FWE17–FWE21 and FWE23 PASS (strict, ASan/UBSan, native one and two ranks), FWE22 PASS through its Extended path, FWE01–FWE16 byte-identical, every A4.10 mutant detected, closure record complete. **Met on 2026-12-04**; section 10.1 lists what A5 needs from that gate. |
| Design sections | [FINITE_WAVE_ENERGY_COLLISION_DESIGN.md](FINITE_WAVE_ENERGY_COLLISION_DESIGN.md) section 5 (independent conservative continuum discretization), section 6 (event time and outer operators), section 9 (e) and axes 3–5, section 10 decisions 1–2; also section 3 (weight limit) and section 7 (ledgers) |
| Roadmap | Parent plan section 5, row A5; A4 decision D3 (two-branch weight convergence moved to A5, where it is tested as agreement with the declared finite process and consistency with R at the measured resolution, not as convergence to the continuum; section 3.3); [development_requirements.json](../development_requirements.json) DEV11, CP05 and Q04 (unchanged by this plan); [WAVE_EVOLUTION_CONTRACT_REVIEW.md](WAVE_EVOLUTION_CONTRACT_REVIEW.md) qualification step 6, "Coupled particles", controlled part only |
| Contracts used | [MATERIAL_TUBE_WKB_STAGING.md](MATERIAL_TUBE_WKB_STAGING.md) (WKB work, reservoirs, external accounts, the proposed outer transaction), [MATERIAL_KINEMATIC_CORE.md](MATERIAL_KINEMATIC_CORE.md) (Cauchy/Nanson map, cell GCL), [WAVE_EVOLUTION_CONTRACT_REVIEW.md](WAVE_EVOLUTION_CONTRACT_REVIEW.md) (selected first-case boundaries, pressure-work convention) |
| Contracts not used | [SWMF_FIELD_LINE_CONTRACT_AUDIT.md](SWMF_FIELD_LINE_CONTRACT_AUDIT.md), [STANDARD_BATSRUS_WAVE_ADAPTER.md](STANDARD_BATSRUS_WAVE_ADAPTER.md) and [PROVIDER_RADIUS_CONTRACT.md](PROVIDER_RADIUS_CONTRACT.md). A5 uses only controlled analytic backgrounds with locally initialized magnetic energies. No imported wave state, total-to-magnetic factor or provider radius enters. Those contracts bind A6 and later work. |
| Planning computations | [a5_continuum_chronology_reference.py](a5_continuum_chronology_reference.py), written from this document and the design document only. It does not import, include, call or parse any srcSEP code, frozen header or test output. Every pre-run value in sections 3, 5, 7, 8 and 10 comes from its run of 2026-11-29 (section 5.0), or is a bound rounded outward from such a value, unless the text says it cannot yet be derived. |

Notation follows the A2–A4 plans:
- Plasma-frame momenta are `(p_par, p_perp)`, with total energy `E` and
  kinetic energy `K`. Time is plasma-frame time [s]; energies are SI [J].
- Branch `sigma = +1` propagates along B and `-1` against it, with
  `u_sigma = sigma v_A` and `Gamma = (1 - v_A^2/c^2)^(-1/2)`.
- `zeta_sigma` is the wave-frame pitch of branch `sigma`; on one orbit
  `J = Gamma E p'/c^2` [kg^2 m/s] and `J d = A0 (1 - zeta^2)/|zeta|` with
  `A0 = pi mu0 q^2/(V Delta k)` [kg/m] for the bin of width `Delta k`.
- `W_(sigma,h,k)` or `W_b` is **magnetic** energy [J] of one bin; total wave
  energy is `2W`.
- `C_sigma = E - u_sigma p_par = E'_sigma/Gamma` [J] is the invariant of
  branch `sigma` (A4 equation 2.3).
- `h` is the jump kernel's pitch step, `delta` the reference mesh step, `Dt`
  the outer step, `N` the number of macroparticles at fixed represented
  weight `w_tot`, so `sum_i w_i^2 = w_tot^2/N`.
- **R** denotes the phase-population finite-volume reference of design
  section 5 (Option B). The **lattice mean field** is the `N -> infinity`
  limit of the jump generator at fixed `h` (A4 equation 3.2).
- **Engine** is the A4 cell event engine
  ([sep_finite_wave_a4_engine.h](../../util/sep_finite_wave_a4_engine.h)).
  **Driver** is the A5 outer chronology driver of section 4.

## 1. Scope

A4 qualifies, once its gate closes, the two-branch, many-particle constrained
jump process on a **frozen** cell: fixed background, fixed volume, no
transport, no boundary. Its weight convergence is single-branch and is
measured against the mean field of the same discrete generator. A5 adds the
two things that design section 9 (e) and A4 decision D3 leave:

1. **An independent continuum reference** (design section 5). Build R, the
   conservative phase-population finite-volume system, as a reference only
   (design decision 1 of 2026-11-28: it is not a production representation).
   - One branch: nodes on one elastic orbit (section 2.1).
   - Two branches: a tensor mesh in the common chart `(C+, C-)`, in which
     each branch moves along one coordinate (section 2.2).
   - Mean-field coupling of every bin through the per-face energy identity.
2. **The jump generator against the continuum.**
   - One branch, the continuum limit: the lattice mean field built from production kernel rates
     converges to R's continuum at the derived order (deterministic).
   - Two branches (statistical; A4 decision D3): the engine's finite-`N`
     cell agrees with an independent simulation of the same finite process
     at equal `N` and `h`. That simulator's `1/N` extrapolation is
     consistent with R's continuum at the measured resolution (3.3). At
     fixed `h`, shrinking the weights converges to the lattice mean field
     at `h`, which keeps a pitch-discretization error against the continuum
     (estimated by `A_h`, 3.3). A5 does not claim that the engine converges
     to the continuum on two branches.
3. **A declared outer chronology** (design section 6). Within one outer
   step the driver composes:
   - the material operator: background and geometry advance, and every
     particle's plasma-frame momenta follow the deterministic
     focused-transport map;
   - the WKB operator: spectral compression work, k-shift with external
     spectral accounts, spatial donor-cell transport with fixed-reservoir
     boundary supply;
   - the collision operator: the engine on the background frozen at the
     step midpoint, with every particle re-rated from the new background and
     every residual optical depth kept.
4. **Outer-splitting convergence**, `Dt -> 0` at fixed `h` and weights, with
   derived orders: deterministic where an exact reference exists, and exact
   laws and orders of the full chronology on one- and two-particle trees.
   At scale, an Extended statistical test checks the law of the material
   chronology at fixed `Dt`; a statistical order study there is infeasible
   (section 5.7).
5. **The outer ledger** of design section 7 across all operators.
6. Eight tests, provisionally FWE24–FWE31 (decision D1).

**Not in A5:**
- native publication, the native outer transaction, MPI-decomposed cells,
  checkpoint of the driver into native restart files (A6);
- the Stage 12 SWCME1D `SHOCK_ONLY` background (A6 entry condition);
- particle source injection at boundaries. MATERIAL_TUBE_WKB_STAGING.md
  requires a separate guiding-centre matching contract for it;
- reflection, cascade and shocks, which are OFF in the selected first case;
- frame-acceleration terms `b . DU/Dt`. The production focused-transport
  coefficients omit them
  ([sep_focused_transport_core.cpp](../../util/sep_focused_transport_core.cpp):59–91).
  Every A5 fixture has zero plasma acceleration on its field line: P and S
  by construction, and X because its extension rate decays as
  `a0/(1 + a0 t)`, which makes `b . DU/Dt = 0` on the whole axis
  (section 2.6). The constant-rate extension of the draft had
  `b . DU/Dt = a^2 x` and was replaced;
- a rotating field direction (the WKB stage's fixed-direction restriction,
  [sep_polarized_wkb_transport.cpp](../../util/sep_polarized_wkb_transport.cpp):358–363);
- convergence of the WKB k-remap (design axis 7, WKB03). A5 uses a k shift
  only in a ledger test;
- the `|zeta| = 1` boundary (A3 decision D4);
- automatic particle splitting after Unresolved (parent decision 7.6: the
  run stops);
- a continuum reference **under material transport in phase space**
  (section 10.3: no exact conservative remap exists for both orbit
  families);
- physical-domain limits and any spontaneous or thermal wave source.

The driver stays private, like the engine. It stages a candidate state and
publishes nothing to a native owner.

## 2. State, invariants and the continuum system

### 2.1 One branch: R on one orbit

Fix one orbit (`E'`, `p'`) of branch `sigma`. Choose nodes
`zeta_0 < zeta_1 < ... < zeta_M` of one pitch sign. They **must** include
every mapped k edge, both ends of every zero-power interval, the 90-degree
gap edge and every validation-only stop. Each **face** `(i, i+1)` then lies
in the closed pitch interval of exactly one bin `b(i)`, which is the
elementary face of design section 5. Define:

```text
m_i     = integral over [zeta_(i-1/2), zeta_(i+1/2)] of J dzeta            [kg^2 m/s]
kappa_i = [integral_(zeta_i)^(zeta_(i+1)) dzeta/(J d_b(i))]^(-1)
        = 2 A0_b(i) / |ln[(1 - zeta_i^2)/(1 - zeta_(i+1)^2)]|               [kg/m]
F_i     = W_b(i) kappa_i (n_i/m_i - n_(i+1)/m_(i+1))                       [1/s]
dn_i/dt = F_(i-1) - F_i
dW_b/dt = -(1/2) sum_(i in b) (E_(i+1) - E_i) F_i                          (2.1)
```

- `n_i` is the represented-particle population of node `i`; `zeta_(i+-1/2)`
  are face midpoints. `J` is affine in `zeta`, so the midpoint rule gives
  `m_i` exactly. `J d` has the closed form above, so `kappa_i` is exact.
- `E_i` is the plasma-frame energy of node `i`, which is affine in `zeta`:
  `E_(i+1) - E_i = Gamma u p' (zeta_(i+1) - zeta_i)`. Node values are used on
  purpose. In two dimensions, cell averages weighted by the measure `E` would
  move each cell's centroid off its strip-centre orbit, and identity I3
  would then hold only approximately (section 2.2).
- **Absorbing stop:** a stop node collects the flux into it and its
  population takes no further part (`n/m = 0` in the active field).
- **Reflecting end:** a zero-power interval has no face.
- R links no RC, kernel or engine code. In particular it does not use RC
  `BuildGenerator` or `ProbabilityDerivative`
  ([sep_resonant_collision.h](../../util/sep_resonant_collision.h):139–146),
  which discretize the same fixed-spectrum operator in production and would
  not be independent.

### 2.2 Two branches: R in the common chart `(C+, C-)`

A branch-`sigma` event keeps `C_sigma` (A4 equation 2.3). So in the chart

```text
C+ = E - v_A p_par,   C- = E + v_A p_par,
E  = (C+ + C-)/2,     p_par = (C- - C+)/(2 v_A),
p_perp^2 = E^2/c^2 - m^2 c^2 - p_par^2                                     (2.2)
```

the plus branch moves along `C-` at fixed `C+` and the minus branch along
`C+` at fixed `C-`. The phase measure follows from
`d^3p = 2 pi p_perp dp_perp dp_par = 2 pi (E/c^2) dE dp_par` and the Jacobian
`2 v_A` of `(E, p_par) -> (C+, C-)`:

```text
d^3p = (pi E/(v_A c^2)) dC+ dC-.                                           (2.3)
```

Along a plus orbit `dC-/dzeta_+ = 2 v_A Gamma p'_+`, so
`(pi E/(v_A c^2)) (dC-/dzeta_+) = 2 pi J_+`. The two-dimensional flux per unit
`C+` is therefore `2 pi J D_zetazeta d_zeta f`, the one-branch flux of design
section 2 times the gyrophase factor.

R on a tensor mesh with steps `DC+` and `DC-`:
- **Nodes** `(C+_a, C-_b)`; dual cells are rectangles. Because `E` is affine,
  `m_ab = (pi E_ab/(v_A c^2)) DC+ DC-` is exact for every full cell.
- **Plus faces** join `(a, b)` and `(a, b+1)`. Both nodes lie on the plus orbit
  `C+ = C+_a`, so `kappa` is the exact one-branch resistance between their
  plus pitches, and the face conductance is `2 pi DC+ kappa`. The minus faces
  are the same along `C+`.
- **Transfers.** Node values of `E` and `p_par` are affine in `(a, b)`. A plus
  face transfers exactly `DE = DC-/2 = v_A Dp_par`, a minus face
  `DE = DC+/2 = -v_A Dp_par`. The per-face energy and canonical-pseudomomentum
  identities therefore hold exactly in the semidiscrete system.
- **Supports.** A face is active only if both nodes lie in the populated pitch
  interval of the same bin of its branch, on the strip-centre orbit. Nodes
  outside the accessible region `p_perp^2 > 0` carry nothing.
- **One bin per branch.** A bin edge of one branch is a curve in the chart,
  not a mesh line. A face whose two nodes lie in different bins of its branch
  is therefore inactive, and a populated k edge would act as a reflecting
  wall instead of transmitting. R represents two-branch transport only
  within one bin per branch. No two-branch fixture **that is compared with
  R** may populate two bins of one branch (decision D3, section 10.3).
  One-branch transmission across a populated edge is verified on the orbit
  mesh of 2.1 (FWE25). The restriction comes from this mesh, so it does not
  bind a fixture that is never compared with R: L1-X populates four bins
  per branch and is checked against its own crossing integrals (5.8). Its
  forced collision events are chosen inside one bin, so it tests no
  particle transmission across a populated interface.
- **Walls are not mesh lines.** A branch's zero-power boundary is the curve
  `zeta_sigma(C+, C-) = k*_sigma/k_edge`. Switching faces off moves the
  reflecting wall to a face of the mesh, an `O(delta)` displacement, so the
  wall contributes a first-order error proportional to the mass near it. In
  the rejected wall-touching variant (section 5.4), where `2.6e-4` of the
  mass reached nodes outside a support, the effect was below the interior
  second-order error at the printed precision: the coarse-pair orders were
  irregular (`3.13`, `2.14`) but not first order. The rule rests on the
  displacement argument, not on an observed order. Every two-branch fixture
  keeps the population away from all walls, with a declared bound on the
  wall mass (decision D3).

### 2.3 Invariants of R

For every mesh and every `t`, in exact arithmetic:

| # | Invariant | Reason |
|---|---|---|
| I1 | `sum_i n_i` constant (absorbed mass included) | flux form |
| I2 | `sum_i E_i n_i + 2 sum_b W_b` constant | equation 2.1 per face |
| I3 | `sum_i p_par,i n_i + sum_(sigma,b) 2 W_(sigma,b)/u_sigma` constant | face transfers lie on one orbit: `DE = u_sigma Dp_par` |
| I4 | `n_i >= 0`, `W_b >= 0` forward invariant; `W_b = 0` invariant | `dW_b/dt = W_b g(n)` with bounded `g`; outflow of a node is proportional to its population |
| I5 | for frozen `W`, `n_i proportional to m_i` is stationary in each connected component without an absorbing stop (reflecting components) | `F_i = 0` there; next to an absorbing stop `n/m = 0` drains the component |
| I6 | for frozen `W`, the discrete scale at nodes is the continuum scale | the discrete scale increments are the exact resistances `1/(W_b kappa_i)` |

I6 includes populated k edges: flux continuity at an edge node is exactly A3's
transmission law, continuity of `J D dP/dzeta`. In two dimensions I1–I5 hold;
I6 holds along each strip-centre orbit.

### 2.4 Engine state across an outer cut

The A4 particle record (A4 plan section 4.1) keeps its meaning. An outer cut
at time `t_c` changes, for each cell:

| Item | At the cut |
|---|---|
| Background (`V`, `B`, `v_A`, epoch, identity, the four arrays) | replaced by the outer stage's candidate (section 4.3), together with a declared validity interval. The epoch labels the background realization, not the engine clock: the collision background of step `n` has epoch `t^(n+1/2)` and validity `[t^n, t^(n+1)]` while the engine time is `t^n` (section 4.4) |
| Particle plasma-frame momenta | replaced by the material map; they remain the authoritative phase |
| Both orbits of every particle | rebuilt from the new momenta and the new `v_A` (RC `PrepareOrbit`). This replaces the pinned firing-branch orbit of A4, which an event re-prepares without a rebuild (A4 plan section 2.4; [sep_finite_wave_a4_engine.cpp](../../util/sep_finite_wave_a4_engine.cpp):93, 452) |
| Branch activity | re-evaluated; a stopped latch persists; a material map that carries an unstopped pitch onto or across its declared stop is InvalidInput, as for an A4 rebuild |
| Two-term budgets `(B_hi, B_lo, e_B)` | reseeded from the outer stage's binary64 bin energies: `B_hi = W`, `B_lo = 0`, `e_B = 0`. The replaced budget's tail `B_hi + B_lo - ProjectBudget(B)` is booked as the discard receipt `R_disc` at this reseed, and its `e_B` enters the test bound here (section 2.7). Projecting a budget into a snapshot is a read and books nothing |
| Rates | every particle re-prepared on both branches |
| Clocks | re-anchored at `t_c` by the A2 rule: `tau <- tau_anchor - Q_old (t_c - t_anchor)`, deadline `t_c + tau/Q_new`. Due and paused states persist. A bitwise-equal `Q` keeps its clock (A4 rule 3.1 item 3; `RerateClock`, engine cpp:275–294) |
| A4 cell ledger | read and recorded by the driver at the end of each collision substep, then re-baselined to zero by `Rebase`, so that the A4 identities 2.5 and 2.6 are evaluated over one substep at its own `u` |
| Streams and event indices | unchanged; the material and WKB operators draw nothing. A stream is keyed by `(cell.seed, particle key, OperatorId, event index)` (engine cpp:255), so every cell of a driver run carries the one campaign seed (section 4.5) |
| No-op cut | if nothing changed in any bit, `Rebase` keeps every item above except the background labels (section 4.3) |

### 2.5 The declared chronology

One outer step from `t^n` to `t^(n+1) = t^n + Dt` (decision D4):

```text
1. M(Dt/2):  material and WKB half step to t^(n+1/2), staged on a copy
2. Rebase:   the engine adopts the t^(n+1/2) background, spectra and momenta (2.4)
3. C(Dt):    engine events on [t^n, t^(n+1)) with the t^(n+1/2) background
4. M(Dt/2):  material and WKB half step to t^(n+1)
5. Commit:   the whole step, or roll back the whole step (decision D8)
```

- The material operators are instantaneous in collision time: the engine
  clock runs from `t^n` to `t^(n+1)` only in step 3.
- Events are owned by the half-open interval `[t^n, t^(n+1))` throughout
  this plan. The collision background is *valid* on the closed interval
  `[t^n, t^(n+1)]` for bookkeeping, which does not authorize an event at the
  right endpoint (4.3).
- Steps 1 and 4 of consecutive outer steps are not fused, so the state at
  every `t^n` exists and a restart there reproduces the uninterrupted path.
- Within `M`, the order is: particle map; geometry and background; then
  exactly **one** WKB call, declared per fixture (section 2.6).
  - P (G4, P1, L1-P) calls `PrepareSpectralWork` alone: compression of a
    homogeneous cell, with no spatial transport. That call returns bins and
    a ledger only, so the driver forms the snapshot itself (4.4).
  - S (S1, L1-S, X1), L1-X and L1-PI call `PrepareInterval` alone. It runs
    the donor-cell spatial transport with boundary supply first, then calls
    `PrepareSpectralWork` on the advected bins
    ([sep_polarized_wkb_transport.cpp](../../util/sep_polarized_wkb_transport.cpp):450).
    L1-X needs this path because the external account's exact limbs are
    updated only inside `PrepareInterval` (the private `AccountIncrement`,
    cpp:131–142).
  - `M` never calls both entry points: `PrepareInterval` already applies the
    spectral work, so a second call would compress twice.
  - The particle map and the WKB call act on different variables. Both read
    the geometry of the same interval.

### 2.6 Controlled backgrounds and their exact maps

All three are prescribed kinematic flows. They satisfy ideal induction and
mass continuity exactly, which is what the WKB preflight checks
(`PrepareInterval`, cpp:375–392). They are not claimed to solve the
momentum equation: MATERIAL_TUBE_WKB_STAGING.md states that such affine maps
may need prescribed background forces. They are mathematical test
coordinates, not production parameters.

| Background | Flow, B | Background evolution | WKB | Particle map (exact) |
|---|---|---|---|---|
| **P (perpendicular expansion)** | `U = H (0, y, z)`, B along x | `B ~ e^(-2Ht)`, `rho ~ e^(-2Ht)`, `V ~ e^(2Ht)`, `v_A ~ e^(-Ht)` | `theta = 2H`, `S = 0`: no k shift; every bin `W ~ e^(-Ht)`; action conserved | `p_par` fixed, `p_perp ~ e^(-Ht)` |
| **X (decelerating incompressible extension)** | `U = a(t) (x, -y, 0)`, `a(t) = a0/(1 + a0 t)`, B along x | `B, v_A ~ (1 + a0 t)`, `rho`, `V` fixed | `theta = 0`, integrated strain `ln(1 + a0 t)`: `k ~ 1/(1 + a0 t)`, packet energy fixed, power leaves the lower k edge | `p_par ~ 1/(1 + a0 t)`, `p_perp ~ (1 + a0 t)^(1/2)` |
| **S (static leaky cell)** | `U = 0`, B fixed | none | Alfvénic transport through both caps: per bin `dW/dt = lambda (W_res - W)`, `lambda = v_A/L` | identity (particles fixed in the cell) |

- The particle maps follow from the production coefficients
  `dmu/dt = (1 - mu^2)/2 [-v d ln|B|/ds + mu (div U - 3 bb:grad U)]` and
  `d ln p/dt = -(1/2)[(1 - mu^2) div U + (3 mu^2 - 1) bb:grad U]`
  ([sep_focused_transport_core.cpp](../../util/sep_focused_transport_core.cpp):59–91).
  For P, `d ln p/dt = -H (1 - mu^2)` and `dmu/dt = H mu (1 - mu^2)`, so
  `p_par` is fixed and `p_perp ~ e^(-Ht)`. These are the two adiabatic
  invariants `p_perp^2/B` and `p_par L_parallel`. For X,
  `d ln p/dt = -(1/2)(3 mu^2 - 1) a` and `dmu/dt = -(3/2) a mu (1 - mu^2)`,
  so `d ln p_par/dt = -a` and `d ln p_perp/dt = a/2`, the same invariants.
- `DU/Dt = H^2 (0, y, z)` vanishes on the axis, where the field line of P
  lies. For X, `da/dt = -a^2` gives
  `DU/Dt = dU/dt + (U . grad) U = (0, 2 a^2 y, 0)`, which also vanishes on
  the axis, so `b . DU/Dt = 0` along the whole field line. A constant `a`
  would give `b . DU/Dt = a^2 x`, a parallel acceleration that the
  production coefficients omit.
- **One WKB call per fixture** (section 2.5):

  | Fixture | WKB call of `M` | `U P_w` term computed |
  |---|---|---|
  | P (G4, P1, L1-P) | `PrepareSpectralWork` alone | no: its mechanical receipt equals its compression receipt (cpp:256) |
  | S (S1, L1-S, X1) | `PrepareInterval` (spectral stage with `theta = 0`, no shift) | yes, but zero: `U = 0` |
  | X (L1-X, one-cell material tube) | `PrepareInterval` (k shift in its spectral stage) | yes: cap terms use the reservoir density on incoming characteristics, so cap and lateral terms need not cancel |
  | L1-PI (P on a one-cell material tube) | `PrepareInterval` | yes, nonzero through the lateral term (cpp:484–488) |
- **Fixture S is not a physical solution.** Freezing the particles in a
  zero-dimensional cell isolates the collision/boundary chronology. The
  reservoir is captured from revision 1
  ([sep_polarized_wkb_transport.cpp](../../util/sep_polarized_wkb_transport.cpp):147),
  so in a one-cell tube `W_res` equals the initial `W` (section 5.5).

### 2.7 The outer ledger

Per outer step, with every term in J and receipts positive for energy
received by that account (design section 7):

```text
DE_particles + 2 DW_B + DE_external + DE_background + DE_discard + DE_migration = 0,
DE_external   = 2 (DW_spatial,out - DW_spatial,in + DW_spectral,out),
DE_background = R_compression + R_particle,
R_compression = -2 DW_work            (WKB totalBackgroundCompressionReceiptJ),
R_particle    = -DE_particles,material,
DE_discard    = 2 sum R_disc,  R_disc = B_hi + B_lo - ProjectBudget(B)   (signed; per budget
                                       replaced by a full-path reseed, magnetic J),
DE_migration  = E_out - E_in           (X1 only; particle J).              (2.4)
```

- Every term is in total energy, J. `DW_B` is the change of the stored
  magnetic energies, the engine's budgets included; the external and
  discard accounts are magnetic J, so the total-wave factor 2 is explicit.
  A reseed lowers the stored energy by `R_disc`, which `DE_discard` books.
  `R_disc` has either sign, because `ProjectBudget` rounds to nearest.
- **Bounds carry the same factor.** A roundoff bound on a magnetic quantity
  enters the bound of 2.4 doubled, as `2 DW_B` does: `2 B_WKB`, `2 e_B` and
  twice the accumulation bound of `R_disc` (3.6).
- The boundary pressure-work flux `U P_w` enters the WKB
  `totalBackgroundMechanicalReceiptJ`, **not** this energy identity. Adding
  both would double-count (WAVE_EVOLUTION_CONTRACT_REVIEW.md). It is recorded
  separately. It is nonzero only through `PrepareInterval`'s cap and lateral
  terms (cpp:484–488, 497). L1-PI makes it nonzero by construction, and L1-X
  computes it too (2.6); S has `U = 0`, and P never computes it. FWE29
  item 5 scores L1-X's lower-cap, upper-cap and side-wall terms separately,
  because in its first half step they sum to zero.
- **Reading a projected budget is not discarding its tail.** After `C(Dt)`
  the driver writes each two-term budget into a snapshot as its correctly
  rounded binary64 value `W = ProjectBudget(B)`
  ([sep_finite_wave_jump.cpp](../../util/sep_finite_wave_jump.cpp):275–300).
  That is a **read**: the engine keeps `(B_hi, B_lo, e_B)`, so no stored
  energy changes and nothing is booked. The tail is lost only when the full
  path of `Rebase` (4.3) **reseeds** the budget from an outer stage's output.
  The stage consumed `W` and not `B_hi + B_lo`, so at that reseed the driver
  books the **discard receipt** `R_disc = B_hi + B_lo - W` [magnetic J] of
  every replaced budget, as `DE_discard = 2 R_disc` in 2.4. Here `W = ProjectBudget(B)` of the replaced
  budget, which is exactly the bin value its outer stage read: `S_b` is that
  projection, and `S_n` holds it after either path of the previous `Rebase`
  (4.4). The receipt is evaluated exactly per bin (TwoSum) and accumulated
  in long double. The
  reseed also drops the budget's uncertainty `e_B`, which enters the test
  bound of 3.6 at that cut, and the driver checks `|R_disc| <= ulp(W)/2`
  per bin (correct rounding of `ProjectBudget`). The no-op path keeps the
  budgets and books exactly `0 J`. Booking the tail at the read instead
  would put `R_disc` into the ledger on a no-op cut while the engine still
  holds the energy. A full-path reseed replaces a budget whose tail is
  already zero (`B_lo = 0` after an earlier reseed) at no cost.
- **Migration** (X1 only). With receipts positive for energy received by an
  account, the migration account of a cell receives the energy its
  particles carry out and gives the energy that enters. Each cell's identity
  therefore gains `DE_migration = E_out - E_in` [J] (2.4), where `E_out` and
  `E_in` are the summed `w E` of the particles that left and entered it. The
  cell's `DE_particles` already contains `E_in - E_out`, so the two cancel
  in each cell. The two terms are the same binary64 values in the two
  cells, so they also cancel exactly in the sum over cells. With the
  reversed sign each cell's residual would be `2 (E_in - E_out)` while the
  two-cell sum still closed, so only the per-cell identity detects it
  (FWE31 item 7).
- **Per-cell wave receipts in a multi-cell tube** (X1 only). The stage's
  public ledger is one total per tube: its spatial terms come from the two
  exterior caps alone (cpp:491–498). A cell-by-cell identity needs each
  face. With `F` the signed magnetic energy [J] carried through a face
  along `+s` in a half step, summed over components and bins, a cell's
  `DE_external` is `2 (F_right - F_left)` plus its spectral escape. The
  stored flux of a shared face enters the two adjacent cells with opposite
  signs, and each exterior cap enters once.
  - The driver obtains the cap fluxes from `EvaluateBoundaryFlux`. It
    reproduces the stored interior flux from the declared face data and the
    upstream binary64 density with the stage's own expression (cpp:406–414),
    since the stage does not publish it.
  - That reproduction is itself checked. In fixture S the spectral stage
    copies each bin exactly, so every output bin must equal
    `old - outgoing + incoming` from the reproduced fluxes, bitwise. The
    sum of the cell receipts must also equal the stage's tube ledger.
  - A narrow diagnostic that publishes the face fluxes would be a
    production change. It is not planned in A5.
- Collision substeps keep the A4 ledgers: equation 2.5 of the A4 plan per
  substep at that substep's `u`, and the branch-total identity 2.6.
- **Momentum.** The canonical audit is exact only within a collision substep,
  because `u` changes between substeps. The material map's change of `p_par`
  and the collision background receipt `-sum w Dp_par b` are recorded
  separately. A5 claims no momentum closure across material operators.

## 3. Mathematics

### 3.1 Properties of R on one branch

- **Exact scale (I6).** The backward hit equation on R is
  `sum_k W_b kappa_ik (P_k - P_i) = 0`. Its discrete scale increments are the
  exact resistances, so on **any** mesh with nodes at `l`, `zeta0` and `r` the
  hit probability equals `ln(5/4)/ln(15/7)` to roundoff. The planning run
  found `<= 8.9e-16` on uniform meshes of 8, 16, 32, 64, 128 and 512 faces,
  and `<= 2.2e-16` on three random nonuniform meshes (section 5.1).
- **Fixed-`W` exit time.** With `W = a/4` held fixed on `[1/4, 3/4]`, R's mean
  exit time from `1/2` converges with order 2: `1.990942`, `1.997732`,
  `1.999433` and `1.999858` from `h = 1/32` to `1/512`, to the independent
  `T = 1104.282919482516 s` (mpmath Green quadrature). The A2 constrained
  exit time (`1745.4 s`, first order) is a different problem: one particle
  drains its own bin to a depletion endpoint.
- **Consistency.** With exact `m_i` and `kappa_i`, the interior truncation
  error of 2.1 is `O(h^2)` on uniform meshes. Absorbing nodes and nodes on
  edges keep second order, because the flux, not a derivative, is
  discretized (section 5.2).
- **The lattice mean field is an FV of the same form.** A nearest-neighbour
  chain satisfies detailed balance with its own measure `pi`:
  `q+_i pi_i = q-_(i+1) pi_(i+1)`. Its face flux
  `q+_i n_i - q-_(i+1) n_(i+1)` is `(q+_i pi_i)(n_i/pi_i - n_(i+1)/pi_(i+1))`,
  of form 2.1 with `pi` in place of `m` and `q+_i pi_i/W` in place of
  `kappa_i`. With the moment-matched rates, `pi_(i+1)/pi_i` and
  `m_(i+1)/m_i` agree to `O(h^2)`. R and the lattice mean field are therefore
  two different conservative discretizations of one continuum. R is not
  derived from the kernel, and the comparison is not self-referential.

### 3.2 Two branches: second-order Fermi diffusion

The continuum generator is `L phi = sum_sigma (1/rho_m) d_(C_sigma')(rho_m
D_sigma d_(C_sigma') phi)`. Here `C_sigma'` is the coordinate that branch
`sigma` moves (`C-` for plus, `C+` for minus), `rho_m = pi E/(v_A c^2)` and
`D_sigma = (2 v_A Gamma p'_sigma)^2 W_sigma d_sigma`. Integration by parts
against a population density `rho` gives the independent rates

```text
d<phi>/dt = - sum_sigma integral rho_m D_sigma d_(C_sigma')(rho/rho_m) d_(C_sigma') phi dC+ dC-,
d_C(E) = 1/2,  d_C(E^2) = E.                                               (3.1)
```

- The planning script evaluates 3.1 for the initial Gaussian of fixture F2 by
  trapezoid quadrature on a fine grid, without R.
- R's `d<E>/dt` and `d Var(E)/dt` at `t = 0` converge to these values with
  order 2 (section 5.4). This checks the measure, the conductances and the
  time normalization of the two-dimensional R independently.
- Each branch alone contributes a rank-one `(p_par, E)` diffusion (A4
  section 3.2). The two contributions add in 3.1, so the energy variance
  grows, while one branch alone keeps `E` within its orbit's range. The
  printed single-branch rates in section 5.4 show the split.

### 3.3 The jump generator against the continuum

For an observable `X` of the cell at fixed `t`, the engine's mean at pitch
step `h` and `N` equal weights decomposes as

```text
E_N,h[X] - X_cont = (E_N,h[X] - X_MF(h)) + (X_MF(h) - X_cont),             (3.2)
```

where `X_MF(h)` is the lattice mean field and `X_cont` the continuum.

- **The lattice term** is `O(h^2)` at interior stencils. With
  `q+- = D/h^2 (1 +- h beta/2)`, the discrete generator applied to a smooth
  `phi` is
  `L_h phi = b phi' + D phi'' + h^2 (b phi'''/6 + D phi''''/12) + O(h^4)`.
  The planning run confirms order 2 for one branch (sections 5.2 and 5.3).
  With nodes at A3 edges, the one-sided rates keep second order there too:
  observed `1.98`–`2.01` for both bin energies at `t2` and `t3` and the
  stopped fraction at `t3`. The stopped fraction at `t2` is pre-asymptotic,
  `2.312` and `2.091` on the two coarse pairs and `2.024` on the finest.
- **The finite-`N` term** is `O(1/N)`, with an atom at depletion when a bin
  can empty (A4 section 3.4). One branch: A4's W1 tests it against the same
  generator's mean field. Two branches: there is no finite reference for
  `X_MF(h)`, because after a minus event the plus pitch leaves any lattice.
- **Two-branch criterion (decision D10).** The engine is scored against an
  independent simulation of the same finite process, not against the
  continuum. The continuum enters only through a separate qualification of
  that simulator. Both comparisons set one Monte Carlo ensemble against
  another, not against a deterministic value of the same chain. That is a
  departure from parent decision 7.2, which D11 states.
  - **Engine criterion (FWE26).** The A5.7 particle-level reference
    simulator runs the F2 cell at the same `h`, `N`, weights, initial law,
    edge rules and horizon as the engine, with its own Lorentz maps,
    closed-form rates and disjoint seeds. At `N1 = 64` and `N2 = 256`, and at
    `T` and `2T`, the engine and the simulator must agree within six
    combined standard errors in the means of `W+/W+0`, `W-/W-0` and
    `Delta Var(E)`, and in `N Var(W+)`. Both share the same lattice term and
    the same finite-`N` term, so neither a lattice allowance nor a remainder
    bound enters.
  - **Power.** The replica counts follow from a declared minimum detectable
    effect (MDE). An engine–simulator difference of one MDE must exceed the
    six-SE threshold with probability `0.99`, that is
    `MDE >= (6 + 2.326) SE_comb`. The MDE is 20% of the mean-field
    change at `2T` for the means and 20% relative for `N Var(W+)`
    (decision D10, accepted by the user on 2026-11-30). Section 5.4 gives the planning sizes; the
    A5.7 pilot replaces them before acceptance (decision D9).
  - **How the MDE is applied.**
    - Each scored mean takes 20% of **its own** evolving-bin mean-field
      change at `2T` (R, 5.4) as an absolute effect, required at both `T`
      and `2T`. That holds for `Delta Var(E)` too, whose scale is R's
      evolving-bin value and not a Monte Carlo mean.
    - `N Var(W+)` takes 20% relative to the simulator's own value at each
      time. Under exchangeability
      `N Var(mean X) = Var(X_i) + (N - 1) Cov(X_i, X_j)`, so an `O(1/N)` pair
      covariance from the shared bins enters at leading order. The
      linear-limit planning value can therefore be off at order one, and
      only the shared-bin pilot gives this variance and its fourth moment.
    - The replica count at each `N` is the ceiling of the largest
      requirement over every scored observable and both times.
    - **Sizing margin.** The freeze sizes from the pilot's variance at its
      upper one-sided 99% limit. The margin reduces the risk that a correct
      engine reaches the under-power ERROR because the pilot estimated a
      variance low. It does not remove that risk: the limit is approximate
      (below), and the scored ensembles' own variances can still exceed it
      by chance. The achieved-power check (FWE26 item 3) stays, and the run
      records the achieved `MDE/SE_comb` of every check.
    - **Pilot method, frozen before any pilot sample.** At each size and
      time the simulator pilot draws 8,192 replicas in 32 batches of 256,
      with keyed seeds disjoint from every scored ensemble. Each quantity
      that sets a count is estimated once per batch. For a batch of
      `n = 256` replica values `y_1 ... y_n` of one observable, with batch
      mean `ybar`, `m_2 = (1/n) sum_i (y_i - ybar)^2` and
      `m_4 = (1/n) sum_i (y_i - ybar)^4`:
      - the replica variance of each scored mean is the unbiased
        `s^2 = n m_2/(n - 1)`;
      - for `N Var(W+)`, with `y_i = W+/W+0` of replica `i`, the quantity
        `kappa - 1` (`kappa = mu_4/sigma^4`), which sets the relative
        standard error, is estimated as `G_2 + 2`. Here `g_2 = m_4/m_2^2 - 3`
        is the plug-in excess kurtosis and
        `G_2 = (n - 1)/((n - 2)(n - 3)) ((n + 1) g_2 + 6)` its standard
        sample-size adjustment;
      - **finite-sample correction.** For a normal parent `g_2` has mean
        `-6/(n + 1) = -2.33e-2` at `n = 256`, 1.2% of `kappa - 1 = 2`, and
        `G_2` has mean exactly zero. For other parents both are ratios of
        moment estimates, with a bias of order `1/n` that the adjustment
        does not remove. The batch limit below does not cover such a bias.

      The upper limit is the mean of the 32 batch estimates plus
      `t_(0.99, 31) = 2.453` batch standard errors, a batch standard error
      being the sample standard deviation of the 32 estimates (divisor 31)
      over `sqrt(32)`. The batch method does not need the sampling
      distribution of a single estimate, which matters for `kappa - 1`; it
      needs only the approximate normality of the 32 batch means (below).
      The method, the estimators, the sample count and the seeds are
      recorded in the pilot report before the first draw, and none of them
      is changed after the pilot's values are seen.
    - These limits rest on the approximate normality of 32 batch means.
      They are a sizing rule, not a coverage claim. The accepted 20% MDE
      and the six-SE thresholds are unchanged.
    - The power and tail figures are Gaussian design estimates. No
      finite-sample coverage is claimed for them.
  - `Delta<E>` is a diagnostic only. Its per-particle signal-to-noise ratio
    is `0.0047` at `T` (S7). Energy conservation (A4 identity 2.6) also makes
    `w_tot Delta<E> = -2 (DW+ + DW-)` in every replica, so it adds nothing
    to the bin checks.
  - **Reference qualification (A5.9, before any FWE26 engine sample).** On
    the simulator alone, at `N = 16, 64, 256, 1024` and `h = 1/256`, and at
    `h = 1/128` as a consistency check. **Depletion is reachable:** a bin
    holds `16 N` quanta of one particle, and 16 draining moves of every
    particle stay inside the supports (S7). Depletion is therefore part of
    the finite process, and the simulator implements A4's depletion rule.
    Its probability is small: emptying a bin is `8.7` standard deviations of
    `W+/W+0` at `N = 16` by `2T`, a normal tail of `1.4e-18` per replica
    (S7). That is a planning estimate, not a bound. The simulator records
    depletions, and a depletion in any qualification ensemble voids the
    analytic `1/N` expansion below, so the qualification is then not
    passed. With `m_N = X + c1/N + c2/N^2 + c3/N^3 + ...`:
    - the second-order Richardson extrapolant
      `X_2 = (64 m_1024 - 20 m_256 + m_64)/45` removes `c1` and `c2` and
      leaves `c3/16,777,216` (S7). It must agree with R's continuum within
      six standard errors plus `A_h`;
    - **remainder check (a consistency check, not a bound).** The same
      extrapolant from `N = 16, 64, 256`,
      `X_2' = (64 m_256 - 20 m_64 + m_16)/45`, leaves `c3/262,144`. Their
      difference `X_2' - X_2 = 3.755e-6 c3` is `63.0` times the `c3` error of
      `X_2` and combines four independent ensembles. It must vanish within
      six standard errors, or the qualification is not passed. A failure
      shows a remainder or a size-dependent simulator defect at the measured
      resolution;
    - **a passing remainder check bounds no remainder.** The check cancels a
      combination of the higher terms, not each term. With
      `c4 = -12.047 c3`, `X_2' - X_2` is exactly zero for every `c3`, while
      `X_2` keeps the error `4.488e-8 c3`, which grows without limit in
      `c3` (S7). Yet that `c4` term is only `0.753` of the `c3` term at
      `N = 16`, so it meets the assumption that the series is asymptotic
      there. The draft's inference, a `c3` error of `X_2` below
      `(|X_2' - X_2| + 6 SE)/63`, is therefore withdrawn (independent
      review 3);
    - **the remainder check is a held-out-`N` test.** S7 shows
      `X_2' - X_2 = (1/45)(m_16 - P(16))`, where `P` is the quadratic in
      `1/N` through `N = 64, 256, 1024`. A bias common to all sizes cancels
      in it by design; only the comparison with R can catch such a bias;
    - **second pitch step.** The qualification is repeated at `h = 1/128`.
      `X_2` at `h = 1/128` and `h = 1/256` must agree within six standard
      errors of their difference, which detects an `h`-dependent simulator
      defect. The lattice term is below resolution at both: six SE of `X_2`
      at `R_q = 1e5` exceed `A_h` by a factor `129` at `h = 1/256` and `32`
      at `h = 1/128` (`A_h(1/128) = 1.41e-5`, S7). The qualification's
      verdict therefore does not depend on the one-branch basis of `A_h`
      unless that basis is off by more than a factor of about 30;
    - the draft's check, the first-order extrapolant `(4 m_256 - m_64)/3`
      against `X_2'`, is dropped. Their difference is
      `-6.10e-5 c2 - 5.0e-6 c3` (S7), so it tests whether `c2` is resolved,
      not the `c3` remainder;
    - **what the qualification establishes.** A passed qualification shows
      that the simulator's extrapolated means agree with R's continuum, and
      that the held-out size and the second pitch step are consistent with
      them, **at the measured resolution**: six standard errors of `X_2`
      plus `A_h`. For `W+/W+0` that is `1.94%` of the `2T` signal at
      `R_q = 1e5` (5.4). Each of the six targets (`W+/W+0`, `W-/W-0` and
      `Delta Var(E)` at `T` and `2T`) has its own resolution and its own
      `A_h`, and that figure cannot be assigned to the others; A5.9 records
      all six. It gives
      no quantified bound on the Richardson remainder, so a simulator defect
      whose effect on `X_2` is smaller than that resolution, or is offset by
      a remainder, is not excluded. FWE26 needs nothing more, because it
      scores the engine against the simulator at equal `N` and `h`, where no
      remainder enters. A quantified remainder bound would need independent
      evidence, for example an independent `c1` from a second-order
      system-size expansion of the S5b system, which needs the full node
      covariance. It is not planned, and A5 claims no such bound;
    - `A_h` is the lattice allowance: R's error at `delta = h` times a factor
      frozen by A5.9 from the one-branch lattice/R ratios of 5.2 (largest
      planning value `4.953`). Planning: `A_h = 1.44e-6` at `T` and
      `3.53e-6` at `2T` for `W+/W+0` (S7), below 1% of the six-SE tolerance
      of `X_2` at the planned ensembles (5.4). It is an estimate with that
      stated basis, not a bound. It enters only here, never the engine
      criterion;
    - a failed qualification is a finding about the model or this plan, not
      an engine FAIL. FWE26 is then not frozen and the plan is revised.
  - **Why not a direct engine-versus-continuum test.** It would need a bound
    on the `1/(N1 N2)` remainder, which cannot be derived (section 10.2). The
    draft's scaling check also compared `N (m_N - X_cont)` at `N1` and
    `4 N1`. At fixed `h`, `m_N - X_cont` contains the `N`-independent lattice
    error `eps_h`, so the two scaled values differ by `3 N1 eps_h` for a
    correct engine (section 12, item 3).
  - A4's calibrated remainder model is not reused. Its non-increasing trend
    rule failed in A4 and has been replaced there (section 10.1).
  - The engine's own `1/N` extrapolant against R is recorded as a
    diagnostic only.

### 3.4 Outer splitting: error orders

Write the full generator as `L = L_C(t) + L_M(t)`, collision plus the
deterministic outer operators.
- **Exact substeps.** With the exact collision law on the midpoint
  background and exact material and WKB maps, Strang splitting has local
  error `O(Dt^3)` in the law for smooth observables, from the nested
  commutators `[L_M, [L_M, L_C]]` and `[L_C, [L_C, L_M]]`. The global order
  is 2. Lie splitting has order 1 through `[L_C, L_M] Dt/2`.
- **Midpoint freezing.** Freezing the collision background at `t^n` instead
  of `t^(n+1/2)` adds `O(Dt)` globally (control K10).
- **Residual optical depths** add no splitting error. Persisting or redrawing
  the residual at a cut is exact in law by memorylessness. It is persisted
  for replay and restart (parent plan section 2).
- **The production donor-cell WKB stage is first order.**
  `PrepareInterval` advances the spatial transport over the whole interval
  from the initial densities
  ([sep_polarized_wkb_transport.cpp](../../util/sep_polarized_wkb_transport.cpp):403–442):
  for one cell, `W + lambda Dt (W_res - W)`, a forward Euler step of the
  exact relaxation `W_res + (W - W_res) e^(-lambda Dt)`. Its local error is
  `(lambda Dt)^2 (W - W_res)/2`, so **any chronology using it is first order
  in `Dt`, Strang included.** The planning run confirms it (section 5.5).
  The CFL rule `lambda Dt <= 1` is enforced by the stage (lines 427–429).
- **The spectral work stage is exact** for P (`theta = 2 H Dt`, `S = 0`) and
  for X with a frozen common profile
  ([sep_polarized_wkb_transport.h](../../util/sep_polarized_wkb_transport.h):164–169).
- **Expected orders by fixture:**

  | Fixture | Collision | Material and WKB | Lie | Strang |
  |---|---|---|---|---|
  | S, exact relaxation (validation map) | exact | exact | 1 | 2 |
  | S, production donor-cell | exact | first order | 1 | 1 |
  | P, homogeneous cell | exact | exact (spectral stage and closed-form particle map) | 1 | 2 |
  | P with the production mover's core step at zero scattering (D7) | exact | 2: one core call per half step, local error `O(tau^3)` (planning order `3.00`, S9), confirmed by FWE29 item 2 | 1 | 2 |

- **Stopping times.** Absorbing stops make some observables non-smooth in the
  state. The stopped fraction in fixture S still shows clean orders with
  exact substeps, and pre-asymptotic orders (`0.75` to `0.98`) with the
  donor-cell stage (section 5.5).

### 3.5 Exact law of the chronology (G4)

Between two cuts the background is frozen, so the reachable states of a few
particles form an event tree, as in A4's G2. At a cut, the exact material map
is applied to every node's state.
- A node is a mark sequence together with the outer step of every event:
  states reached by the same marks in different steps differ.
- With `K` outer steps and depth `n`, the number of states is
  `sum_(k<=n) 4^k C(K+k-1, k)` for one particle. This is finite and small for
  `K <= 4` and `n = 6`.
- The forest of trees of each substep is evaluated by one sparse
  `expm_multiply`. Paths with more than `n` events go to an overflow class.
- This is the exact law of the **split** chronology. It verifies the driver's
  cut handling (re-rating, orbit rebuild, budget reseeding, compression and
  the material map), not the splitting order. The unsplit law (a
  piecewise-deterministic process whose post-event states depend on the event
  time) has no finite tree.
- **Two particles (G4-2).** Each node has 8 children (two particles, two
  branches, two directions), so the state count is
  `sum_(k<=n) 8^k C(K+k-1, k)`. Depth 4 is affordable for `K <= 4` and
  depth 3 for `K <= 16`. G4-2 adds what one particle cannot show: an event
  of one particle re-rates the other within a substep and at every cut.

### 3.6 Ledger algebra

Equation 2.4 closes exactly in real arithmetic for each operator:
- collision: `DE_particles,coll + 2 DW_coll = 0` (A4);
- material: `DE_particles,material + R_particle = 0` by definition of the
  receipt;
- WKB: the stage's own identity, `DW_B,WKB = DW_work + DW_spatial,in -
  DW_spatial,out - DW_spectral,out`;
- reseed: the stored energy drops by `R_disc` at every full-path reseed, and
  `DE_discard = 2 R_disc` books it; reading a projection books nothing
  (2.7).

The stage also records `energyRoundoffResidualJ`. That value is the
residual of the stage's **own** ledger
([sep_polarized_wkb_transport.cpp](../../util/sep_polarized_wkb_transport.cpp):257
for `PrepareSpectralWork`, :506–507 for `PrepareInterval`). It cannot widen
the test bound, or a WKB bookkeeping error would widen its own tolerance.
Instead the driver evaluates an **independent operand-roundoff bound**
`B_WKB` [magnetic J] for each WKB call. The bound follows the arithmetic the two
functions actually perform, which differs between them. Let
`u_64 = 2^-53` and `u_ld = 2^-64` be the unit roundoffs, and
`g_m(u) = m u/(1 - m u)` the bound of a recursive `m + 1`-term sum, with
every sum taken over the absolute values of its addends. Bins are
nonnegative energies, so these are bin sums. `B_WKB` is in magnetic J, like
the WKB ledger, and is the sum over the four components of the following
terms:
- **post-ray bin stores.** `PrepareSpectralWork` accumulates each new bin
  in long double and stores it in binary64 (cpp:240–242). Each store
  contributes `u_64 |W'_j|` to the identity of the recorded fields. When
  `theta != 0` the work term is defined from the unrounded sums (cpp:245),
  so the long-double ray accumulation is absorbed into the work, a
  convergence question rather than a ledger term. When `theta = 0` it is
  not (next item);
- **the ray map's own conservation error when `theta = 0`.** The stage then
  records the work as exactly `0 J` (cpp:245). The identity of the recorded
  fields therefore contains `finalSum + escapedB[0] + escapedB[1] - initial`,
  which vanishes only for the exact map. Fixture X makes this term live:
  L1-X has `theta = 0` and a k shift. S has no shift, so its map copies
  every bin exactly (fraction 1, factor 1).
  - Each piece of an old bin carried to a new bin takes about five
    long-double roundings: the two differences, the division, the product
    and the addition into the new bin (cpp:212–223). The pieces of one old
    bin sum to at most its energy, so these give `5 u_ld sum_old W_old`.
  - Each escaped piece takes eight long-double roundings and two libm calls
    (cpp:124–129, 232–235). The roundings are the width difference and the
    division for the density, the difference and the division inside
    `log1p`, the division by `span` in `Exprel`, and three products; the
    calls are `log1p` and `expm1`. With `theta = 0` the power factor is
    exactly one. The eight roundings contribute `8 u_ld` relative to the
    piece. Each libm result `r` adds the absolute error `a_lib ulp(r)`,
    carried through the remaining factors of the piece. `a_lib` is an
    allowance in ulps of the result, and `ulp(r)/|r|` lies between `u_ld`
    and `2 u_ld`, so the bound uses the actual `ulp(r)` and not a relative
    multiple of `u_ld`.
  - The bound assumes the x87 80-bit long double (64-bit significand). The
    driver records `LDBL_MANT_DIG` and reports ERROR for any other format.
  - `a_lib` is not claimed for libm in general. The freeze script computes
    256-bit enclosures from the canonical inputs for every distinct escaped
    interval and overlap of L1-X, including the shared rounded preimage
    endpoints and the accumulation into each bin, and compares them with
    the actual long-double results. A5.5 declares `a_lib` from those
    measured errors, and the bound is claimed only for those inputs
    (A5.9);
- **the compression-work term** (`theta != 0`). `PrepareSpectralWork` forms
  the work as `finalSum + escapedB[0] + escapedB[1] - initial` in long double
  (cpp:245), three roundings: `g_3(u_ld) (|finalSum| + |escapedB[0]| + |escapedB[1]| +
  |initial|)`. Its binary64 field rounding counts under "binary64 ledger
  fields", and `PrepareInterval`'s line total of the work under "binary64
  accumulation" below. The receipt `-2 DW_work` (cpp:255, 504) is exact;
- **advected bin stores** (`PrepareInterval` only). Each advected bin is
  `retained + incoming`, with `retained = old - outgoing` and both flux sums
  formed in long double, then stored in binary64 (cpp:431–440). It
  contributes `u_64 |A_j| + 3 u_ld (|W_j| + |O_j| + |I_j|)`. This store lies
  between the spatial terms and the ray's input: the total ledger's
  `magneticBeforeJ` is the sum of the old bins (cpp:475), so no recorded
  term contains this rounding;
- **long-double sums.** `Sum` of the input, of the advected input and of the
  stored output bins, the unrounded `finalSum` and the escape integrals
  (cpp:55, 235, 242): `g_(n-1)(u_ld)` times each sum's absolute addends;
- **binary64 ledger fields.** One rounding of each recorded energy field
  (cpp:254; and the `static_cast<double>` of each cell's `Sum`, cpp:475):
  `u_64` times its magnitude;
- **binary64 accumulation** (`PrepareInterval` only). The line totals are
  `+=` sums of doubles over cells and over the two boundaries' bins
  (cpp:475–481, 495–497): `g_(m-1)(u_64)` times the absolute addends of each
  total, with `m` its number of addends;
- **the residual's own evaluation.** `PrepareSpectralWork` evaluates it in
  long double from the unrounded values and rounds once (cpp:257):
  `4 u_ld sum|values| + u_64 |r|`. `PrepareInterval` evaluates seven binary64
  fields with six binary64 operations (cpp:506–507): `g_6(u_64) sum|terms|`;
- **the driver's re-evaluation** of the identity in long double over the
  recorded fields: `g_6(u_ld) sum_k |T_k|`.

The stored face fluxes (cpp:414 and `EvaluateBoundaryFlux`, cpp:178) add no
term. Each stored value is consumed identically by both neighbours and by
the spatial totals, so it defines the flux exactly. Every operand above is
public or bounded from public values. The driver has the input bins and the
candidate's output bins. It obtains the stored boundary fluxes by calling
`EvaluateBoundaryFlux` on the same inputs, and bounds an interior face flux
by `|q| rho_up (1 + 2 u_64)` from the declared face data and the input bins.
For the advected bins it uses `|A_j| <= W_j + I_j`. The bound is a few
binary64 roundings of the bins a call touches, so K13's `5.127e-2` stays
far outside it (section 8). The driver then checks:
- its own recomputation of the WKB identity from the stage's recorded terms
  closes within `B_WKB`;
- the recorded `energyRoundoffResidualJ` lies within `B_WKB` (FWE29
  item 10). The recorded residual contains the stores, so an incomplete
  bound shows up here as a false FAIL, not as a missed defect.

The driver evaluates the left side of identity 2.4 as one signed
long-double sum of `m` binary64 or long-double operands: the particle and
migration terms, `2 DW_B` per bin, the external and discard terms and the
receipts. That final accumulation has its own bound,
`g_(m-1)(u_ld) sum |operands|`, with `m` and the absolute sum recorded per
step. It is separate from every component's `B_WKB`.

The test bound of identity 2.4 for each outer step is in total J. It is the
sum of:
- the bound of the final signed sum above;
- the A4 operand bounds of all collision events, as A4 states them for its
  identity 2.5, which already carries the factor 2;
- `2 B_WKB` of every WKB call;
- `2 e_B` of every budget discarded at a full-path reseed, and twice the
  long-double accumulation bound of `sum R_disc` (2.7);
- the roundoff of the material map's encoded momenta, and of the summed
  `w E` of migrated particles (X1), in particle J, evaluated independently
  as in A2.

## 4. Algorithm: the outer chronology driver

### 4.1 Data

- **Driver state.** The cell list; the current immutable
  `Turbulence::Polarized::Snapshot` (one per tube, with volume, field, mass
  density and `v_A` per cell); each cell's engine `Cell`, all with the one
  campaign seed; the immutable initial reservoirs
  (`CaptureInitialReservoir`,
  [sep_polarized_wkb_transport.h](../../util/sep_polarized_wkb_transport.h):31)
  and the external spectral account (`BeginExternalAccount`, line 109); the
  outer step index; the ledgers of section 2.7.
- **Snapshot chain.** Every change of the wave state is a new snapshot from
  `PrepareEvolutionCandidate`
  ([sep_polarized_wave_state.h](../../util/sep_polarized_wave_state.h):115).
  The WKB stage makes its own (cpp:517). The collision substep's result is
  written into one by the driver (4.4). A snapshot epoch is a
  material-operator epoch, the time of its background realization.
- **Background provider.** A controlled analytic interval for P, X or S that
  supplies, for `[t, t + tau]`, the endpoint B, rho and U, the integrated
  velocity-gradient tensor, the cap areas and normals, swept volumes, mass
  transports, and the affine deformation for `PrepareAffineInterval`
  ([sep_material_tube_kinematics.h](../../util/sep_material_tube_kinematics.h):118).
  It is never trusted from a flag. Which call enforces which check depends
  on the fixture, because the spectral-only path never reaches
  `PrepareInterval`:

  | Background | Reference geometry and map | Time quadrature | Checks, and the call that enforces each |
  |---|---|---|---|
  | **P**, spectral-only (G4, P1, L1-P) | one cell of `V = 1e6 m^3` with two caps normal to B and one lateral surface; `F(t) = diag(1, e^(Ht), e^(Ht))`, no translation | 4-point Gauss–Legendre on each half step | `PrepareAffineInterval`: closed reference surfaces, cofactor identity, the instantaneous and the integrated GCL against the endpoint Jacobian. **Driver, directly** (the `PrepareInterval` preflight does not run here): `V_f/V_i = e^(2 H tau)`, `rho_f V_f = rho_i V_i`, the cap flux `B A` unchanged, `theta = 2 H tau`, and `v_A` from the endpoint `B` and `rho`. Then one `PrepareSpectralWork` call |
  | **P** on a tube (L1-PI) | the same cell as a one-cell material tube, `L = 2e8 m` | the same | `PrepareAffineInterval` as above; `PrepareInterval`'s preflight: ideal induction and continuity, the discrete GCL and source-free mass flux (cpp:375–392) |
  | **X** (L1-X) | one cell, `L0 = 2e8 m`, caps at reference `x = L0` and `2 L0` from the flow origin, no translation (5.8, placement); `F(t) = diag(1 + a0 t, 1/(1 + a0 t), 1)` | the same | `PrepareAffineInterval`; `PrepareInterval`'s preflight. The driver also checks the closed forms `V_f = V_i`, `B_f/B_i = (1 + a0 t_f)/(1 + a0 t_i)` and the integrated strain |
  | **S** (S1, L1-S, X1) | one or two fixed cells; `F = I` | one node with the full weight | `PrepareAffineInterval` with a zero budget (roundoff-only closure); `PrepareInterval`'s preflight |

  - `PrepareAffineInterval` needs more than endpoint values
    ([sep_material_tube_kinematics.cpp](../../util/sep_material_tube_kinematics.cpp):270–340):
    capability `GlobalAffine`, ordered quadrature nodes with positive
    weights that sum to the interval, a **declared** quadrature budget with
    its provenance, and a reference cell with true volume and mass, closed
    surfaces and declared cap fluxes.
  - The provider declares the budget as the Gauss remainder bound of the
    closed-form integrand plus 16 ulp, computed by A5.9. It is a numerical
    allowance, not a physical cutoff.
  - A fixture keeps exactly one WKB update per half step in every case
    (2.5).

### 4.2 Operators and their production entry points

| Operator | Entry point | Status |
|---|---|---|
| Geometry and background | `PrepareAffineInterval` (`sep_material_tube_kinematics.h`:118); background endpoint values from the provider | existing, prepare-only |
| WKB spectral work | `PrepareSpectralWork` (`sep_polarized_wkb_transport.h`:167) | existing, prepare-only; exact for P; called directly only for P (G4, P1, L1-P), and inside `PrepareInterval` for every other fixture (2.5) |
| WKB spatial transport and boundary supply | `PrepareInterval` (`sep_polarized_wkb_transport.h`:178): donor-cell transport with `EvaluateBoundaryFlux` (line 64), then `PrepareSpectralWork` on the advected bins (cpp:450) | existing, prepare-only; donor-cell, first order; the only WKB call of `M` for S (S1, L1-S, X1), X (L1-X) and L1-PI (2.5, 2.6); its spectral stage applies X's k shift |
| Collision snapshot | `PrepareEvolutionCandidate` (`sep_polarized_wave_state.h`:115) with the projected engine bins (4.4) | existing |
| Particle material map | the A5.4 adapter (decision D7). It calls the **core step** `AdvanceFocusedTransportDmumu` (`sep_focused_transport_core.h`:123) directly. A zero provider in test code returns `D_mumu = dD_mumu/dmu = 0` with a nonempty provenance and turbulence-state identity, as the step requires (`sep_focused_transport_core.cpp`:206–211). Then no normal is drawn (:223), no Milstein term applies (:230), and the step is two explicit-midpoint half steps (:194, :246). **Step rule:** one core call per material half step, `dt = Dt/2`, on a frozen `FocusedTransportBackground` evaluated at the call's midpoint (P: `div U = 2H`, `bb:grad U = 0`; X: `div U = 0`, `bb:grad U = a(t_mid)`; S: all zero; always `d ln B/ds = 0` and no advection). The adapter sets `equationMode = FullGyrotropic` explicitly, because the struct defaults to `ReducedFieldAligned1D` (`sep_focused_transport_core.h`:41, 57–58) | existing core step; the adapter and its provider are new test code |
| Collision | the new half-open engine call `AdvanceBefore` (4.3) and the existing `Force` (`sep_finite_wave_a4_engine.h`:145) | `AdvanceBefore` proposed; `Force` existing (A4, gate passed). A4's closed `Advance` (:144) stays for A4 cells and is never called by the driver |
| Rebase across a cut | **new** engine function `Rebase` (section 4.3) | proposed |
| Particle migration (if D6) | **new** `MigrateParticle` between two cells' engines | proposed |

- **What the adapter does not exercise.** It bypasses the native mover
  (`focused_transport_dmumu.cpp`): its substep controller with streaming,
  focusing, diffusion, cooling and snapshot limits (:60–125), its PIC
  background adapter (`EvaluateLocalBackground`), and the
  `AccountAdiabaticCoolingFlag` gating of the cooling terms (:102, :133–140).
  The adapter always passes the cooling terms. Those paths remain covered
  only by the native mover's own tests.
- **No production provider gives the zero coefficient.** The draft cited
  `coefficient_providers.cpp`:294. That line is a comment in the
  isotropic-from-mfp closure (code at :308–313). The closure returns a
  `CP::PitchAngleResult` and is not a `PitchAngleDiffusionProvider`, so the
  adapter supplies its own zero provider in test code.
- No new randomness is introduced. Collision streams keep A4's operator ID
  (`sep_finite_wave_a4_engine.h`:149). A driver run with identity outer
  operators takes the no-op `Rebase` path (4.3) and reproduces an A4 run with
  the same cut schedule byte for byte (FWE31 item 5).

### 4.3 Rebase

```text
Outcome Rebase(Cell* cell, const RC::Spectrum& background,
               long double validFromS, long double validUntilS,
               const std::vector<ParticleUpdate>& mapped, long double cutTimeS,
               RebaseReceipt* receipt);
```

The receipt contains `closedSubstep` and the per-bin magnetic discard and
prior error bound from step 2. A full rebase sets `reseeded`; an exact
no-op returns the closed ledger with empty discard arrays. A refusal
leaves the caller's receipt and the engine cell unchanged. Particle
updates carry the stable key and the two plasma-frame momenta in kg m/s.
[Engine declarations](../../util/sep_finite_wave_a4_engine.h)

0. **Validate first, on both paths.** The cut time is the engine's `now`;
   `validFromS <= now < validUntilS`, or `now = validFromS = validUntilS` for
   the step-end image. The background must be admissible, not only
   numerically valid: `RC::ValidateDomain` passes with authority
   `ValidationStudy` and a nonempty provenance. `ValidateSpectrum` alone
   checks neither (`sep_resonant_collision.cpp`:111–134), and A4's
   `Initialize` requires the authority (engine cpp:543). The spectrum has the
   same k edges and four-array shape as before. Every mapped key is present
   exactly once and every mapped momentum is finite and physical; these are
   checked before any comparison with the stored state; every active clock (armed, positive rate) has a finite
   deadline not before `now`, the rule `Advance` applies (engine
   cpp:633–637). A paused clock has no finite deadline unless it is due.
   A failure returns InvalidInput with the cell unchanged, whichever path
   would follow.
1. **No-op path.** It is taken only if all of the following hold:
   - the background's k edges, four arrays, volume, field, `v_A` and
     permeability are bitwise equal to the stored ones;
   - no particle arrived or left since the cell's last preparation: no
     particle carries the unprepared mark that `MigrateParticle` sets on an
     arrival, and the cell's departure count since its last `Rebase` is
     zero (4.5);
   - every mapped momentum is bitwise equal to the stored momentum;
   - every bin equals `ProjectBudget` of the stored budget.

   `Rebase` then only replaces the epoch, identity, generation and validity
   labels, and performs steps 5 and 6. No other metadata may change on this
   path: a different authority, domain or provenance is not a no-op. It
   fails step 0 if inadmissible and takes the full path otherwise. Budgets with their tails, orbits (including
   a pinned firing orbit), prepared rates and clocks stay untouched. The test
   is exact: one differing bit, or one changed key, takes the full path.
   Without this path, reseeding drops `B_lo` and `e_B`
   ([sep_finite_wave_jump.cpp](../../util/sep_finite_wave_jump.cpp):275–300,
   831), rebuilt orbits differ in the last bits from A4's pinned firing
   orbit, and `RerateClock` re-anchors on any last-bit rate change
   (engine cpp:275–294).
2. Stage on a private copy: replace the background and the four arrays,
   reseed every budget (2.4), and replace each particle's momenta. Return
   to the driver, per replaced budget, the discard receipt
   `R_disc = B_hi + B_lo - ProjectBudget(B)` and the dropped `e_B` (2.7).
3. Rebuild both orbits of every particle (RC `PrepareOrbit`). Apply the
   branch-state table of A4 section 2.2: a stopped latch persists, and a
   pitch carried onto or across an unstopped declared stop is InvalidInput.
4. Re-prepare both branches of every particle (A4 section 4.2), rebuild the
   dependency index and re-anchor every clock at `cutTimeS` (2.4), in key
   order. An arrived particle has no prepared rates, targets or reader
   entries in this cell (4.5). Those are prepared from scratch, as for every
   particle. Its kept clock is re-anchored by the same A2 rule from its
   residual at the cut, with no new draw.
5. Copy the cell's A4 ledger into `closedSubstep` and reset it to zero, so
   that the next collision substep starts its identities from the
   post-`Rebase` state.
6. Commit only if every preparation succeeds. Otherwise return the first
   failing key, branch and stage, with the cell bitwise unchanged (the A4
   rollback table). On the no-op path this step commits only the labels
   and the ledger hand-over of step 5.

- **Half-open collision substep.** A4's `Advance` fires the earliest
  armed deadline when `deadline <= cutoffS` (engine cpp:643), so an event
  due exactly at a cut fires before the cut. A5 assigns that event to the
  substep that starts at the cut (4.4), so the collision substep is the
  half-open interval `[t^n, t^(n+1))`. A5.3 adds
  `Outcome AdvanceBefore(Cell* cell, long double cutoffS)`. It fires the
  earliest armed deadline only if that deadline is strictly below
  `cutoffS`, and otherwise sets `nowS = cutoffS` (engine cpp:646). Ties keep
  A4's rule: among equal smallest deadlines the first key in key order
  fires (strict `<` in the key-ordered scan, engine cpp:638). `Advance`
  itself is unchanged, so A4's closed-interval behaviour and FWE01–FWE23
  stay byte-identical. The driver calls only `AdvanceBefore`.
- **An event left at the cut is marked due by `AdvanceBefore` itself.** When
  it stops at `cutoffS`, `AdvanceBefore` applies `RerateClock`'s due rule
  (`SetDeadline(clock, cutoffS, 0, rate)`, engine cpp:233–247, 279) to every
  active clock whose deadline equals `cutoffS`, in key order, and then sets
  `nowS = cutoffS`. Without this, a clock left active with deadline equal to
  `nowS` and its due flag false would keep that state through a no-op final
  `Rebase` (step 1 leaves clocks untouched) but become due on the full path
  (`RerateClock`, engine cpp:279). The step-end image would then depend on
  the path. With it, the restart image holds such a clock due with deadline
  `t^(n+1)` on both paths. The normalization changes no event time, order
  or draw: a due clock and an active clock with deadline `nowS` both fire
  first at `nowS`, in key order. FWE31 item 9 checks the due state after
  both paths. The two rules
  differ only when a deadline equals a cut time exactly. That happens for
  constructed clocks, for due clocks re-armed at a cut and in a restart,
  and has probability near zero for drawn clocks.
- **Step-end image guard.** A cell whose validity interval is the single
  instant `now` is a step-end image (4.4). On it `AdvanceBefore`, `Advance`
  and `Force` return InvalidInput and publish no event, whether scheduled or
  forced. A cell that was never rebased has no validity interval and keeps
  A4's behaviour, so A4's own tests are unaffected.
- `Advance` and `AdvanceBefore` refuse a cutoff beyond `validUntilS`
  (InvalidInput). A4's `Initialize` sets `nowS = spectrum.epochS` (engine
  cpp:552). `Rebase`
  instead keeps `nowS = cutTimeS` and stores the epoch as a label, because
  the collision background of step `n` is evaluated at `t^(n+1/2)` but used
  from `t^n` (2.4). This meets the srcSEP/AGENTS.md rule that each step
  consumes one immutable background snapshot with a declared epoch,
  identity, generation, validity interval and fingerprint.

### 4.4 One outer step

```text
OuterStep(state, Dt):                  state = (snapshot S_n at epoch t^n, engines, account, ledgers)
  copy <- state                                                    private
  S_a  <- M(copy, S_n, Dt/2)            particle map, geometry, the fixture's one WKB call (2.5);
                                        S_a has epoch t^(n+1/2); the account is bound to S_a by
                                        PrepareInterval (cpp:517-519) or, after PrepareSpectralWork
                                        alone, by the driver (PrepareEvolutionCandidate, then rebind)
  Rebase(engine, CollisionView(S_a), valid [t^n, t^(n+1)], momenta, cut t^n, &L_prev)
                                        a full path books R_disc of every budget it reseeds (2.7)
  loop: AdvanceBefore(engine, t^(n+1))  half-open: fires deadlines < t^(n+1) only (4.3);
                                        engine time reaches t^(n+1)
  bins    <- ProjectBudget(every budget)  a read: the engine keeps (B_hi, B_lo, e_B); nothing booked
  momenta <- engine momenta
  S_b  <- PrepareEvolutionCandidate(S_a, cells with bins, epoch t^(n+1/2), S_a's background identity,
                                    provenance "A5 collision substep n")
  account.lastSnapshotIdentity <- S_b.identity                     rebind; values unchanged
  S_c  <- M(copy, S_b, Dt/2)            epoch t^(n+1); account bound to S_c
  Rebase(engine, CollisionView(S_c), valid [t^(n+1), t^(n+1)], momenta, cut t^(n+1), &L_n)
                                        a full path books R_disc of every budget it reseeds (2.7)
  check identity 2.4 with L_n within the bound of 3.6
  state <- (S_c, engines, account, ledgers)  (commit)  or  return the typed failure (state unchanged)
```

- **Bins after the collision.** The engine's bins live in its two-term
  budgets. `PrepareInterval` requires
  `externalBefore.lastSnapshotIdentity == before.identity` (cpp:276), and
  `PrepareSpectralWork` reads binary64 bins. So the post-collision bins
  become a new snapshot `S_b` before the second half step.
- **Account rebinding.** The collision books no spectral escape, so the
  account's values are unchanged. Only its binding moves to `S_b`, as the
  WKB validation does (`sep_polarized_wkb_validation.cpp`:225). The driver
  rebinds only if the account was bound to `S_a`, so the chain
  `S_n -> S_a -> S_b -> S_c` has no gap.
- **The `PrepareSpectralWork` path (P).** The driver forms `S_a` and `S_c`
  with `PrepareEvolutionCandidate` from the stage's bins and the provider's
  `V`, `B`, `rho` and `v_A`, and rebinds the account. P has no k shift, so
  the driver requires the stage's spectral outgoing terms to be exactly
  `0 J`; otherwise the step is an Error, since this path cannot book escape.
- **Epochs.** `S_b` keeps the epoch `t^(n+1/2)` of `S_a`: the WKB stage
  requires `target.epochS - before.epochS = Dt/2` (cpp:274–276), and `S_b`
  carries the same background realization. Snapshot epochs are
  material-operator epochs. The engine clock is the collision clock. The two
  coincide at every `t^n`.
- The second `Rebase` makes the engine's stored background, momenta and
  budgets equal the outer state at `t^(n+1)`, which is the restart image.
  The restart image is the engine state, not `S_c` alone: it holds the
  two-term budgets (whose tails a no-op path keeps, 2.7), the clocks with
  their due states and the streams. Its validity interval is the single
  instant `t^(n+1)`, and the driver calls no advance on it. Without a guard,
  A4's closed `Advance` or a `Force` would fire a due clock at `t^(n+1)` on
  the wrong background. The step-end image guard of 4.3 therefore refuses
  every scheduled or forced event there.
- **Two kinds of saved state.** The *committed image* at an outer boundary
  is the state above. A *suspended collision substep* is a transaction in
  progress, and its image must hold everything needed both to finish the
  step and to roll it back:
  - the immutable midpoint snapshot `S_a` and the engine cells as they are,
    with clocks, two-term budgets, streams and reader indices (or an exact
    rule to rebuild them);
  - for X1 item 7, an ordered validation trace of successful calls with
    `Outcome.jumped == true`. Immediately after each firing, before the next
    advance, copy the firing key, its consumed event index (stored post-event
    index minus one), mark, time [s], affected component/bin and the
    cell's post-event projected bin energies [magnetic J]. Record the waiting keys from
    `Outcome.reratedKeys` and copy each reader's four stored mark rates and
    total rate [1/s] directly from the candidate cell. Capture the firing
    particle's rates and newly armed clock separately. The firing key is
    excluded from the engine's waiting-reader list. Read rates from
    `ParticleState`; `Outcome` carries only the keys of the re-rated readers
    ([engine types](../../util/sep_finite_wave_a4_engine.h):80).
    The successful no-jump call that reaches 6 s completes the trace with
    the residual depth of each clock evaluated at that time. It contributes
    no event row. Retain the diagnostic with the suspended image through the
    outer-cap rejection and expose it to the test separately from committed
    state. A resumed substep appends after its saved prefix exactly once.
    Other ensembles need no per-event history allocation for this check;
  - the transaction phase and the target cutoff `t^(n+1)`;
  - the receipts accumulated so far, the A4 ledger of the open substep and
    the external account's exact limbs;
  - the pre-step state `(S_n, engines, account, ledgers)` that a failure
    restores.

  This is private driver replay inside A5. It is not a native checkpoint
  (A6).
- **Events due at a cut.** An event due at a cut time `t_c` belongs to the
  collision substep that **starts** at `t_c` and uses that substep's
  background. The half-open `AdvanceBefore` (4.3) makes this hold for an
  active deadline equal to `t^(n+1)`: substep `n` stops before it, and the
  final `Rebase` keeps it due. Several keys due at one cut fire in key
  order. A clock re-armed due at the first `Rebase` of step `n` fires at
  `t^n` as one of the first events of substep `n`, in key order. A clock
  re-armed due at the final `Rebase` of step `n` stays due in the restart
  image, is re-rated again (due, deadline `t^(n+1)`) by the first `Rebase`
  of step `n+1`, and fires at `t^(n+1)` as one of the first events of
  substep `n+1`. No event fires inside `M` or at the step-end image.
  Ambiguity 11 (10.5) is resolved this way. FWE31 item 9 tests the boundary
  rule with an active deadline at the cut, two co-due keys and a restart
  between the cut and the firing.
- A typed failure in any operator rejects the whole outer step and stops
  the run (decision D8, parent decision 7.6).

### 4.5 Particle migration (only if decision D6 includes it)

- **Streaming map.** A particle's field-line coordinate `s` advances in `M`
  relative to the material grid (`U - v_grid = 0` on a material tube,
  MATERIAL_TUBE_WKB_STAGING.md). X1 uses fixture S (`U = 0`, uniform fixed
  B), where the zero-scattering focused-transport map is pure streaming:
  momenta unchanged, `Delta s = v mu tau`. The A5.4 adapter supplies it: the
  core step's trapezoidal displacement
  (`sep_focused_transport_core.cpp`:257) is exact when `p` and `mu` are
  constant. This replaces fixture S's identity map for X1 only.
- **Shared cap.** If `s` crosses the shared cap, the particle leaves its
  cell's engine and enters the neighbour's. It keeps its key, momenta, clock
  (anchor, residual, deadline, due and paused), stream state, event index
  and stop latches. Everything prepared against the source cell's bins is
  **invalidated explicitly**: its prepared rates and marks, staged targets,
  read-bin lists and cached orbits are cleared, and it is removed from the
  source cell's reader index and dependency sets. `MigrateParticle` then
  increments the source cell's departure count and sets the unprepared
  mark on the arrival. The particle joins the destination cell's index and
  sets at the next `Rebase`, and is re-rated there by the A2 rule. Both
  cells' next `Rebase` take the full path, the source's because of the
  departure and the destination's because of the mark (4.3 step 1).
  An arrival can carry unchanged momenta into a destination whose spectrum
  is bitwise unchanged since the destination's last preparation. Without
  the key-set condition the no-op path would then keep rates prepared on the
  source cell's bins. FWE31 item 7 tests that case. The
  residual optical depth is evaluated at the cut with the source cell's
  rate, `tau = tau_anchor - Q_source (t_c - t_anchor)`. The destination
  `Rebase` sets the deadline `t_c + tau/Q_dest` from the destination bins.
- **Two instants, two sets of assertions.**
  - *At the migration*, before any preparation is invalidated: the key,
    stream state, event index, stop latches and residual optical depth are
    preserved. For a future clock the residual is evaluated with A4's fused
    operation and the old rate (`ResidualDepth`, engine cpp:275–294).
  - *After the destination `Rebase`*: the clock is no longer "unchanged".
    With a changed positive rate the deadline is `t_c + tau/Q_dest`. A due
    clock has zero residual and stays due. A zero destination rate pauses
    the clock with its residual. A bitwise-equal total rate keeps the
    stored anchor.
- **Outer caps.** A5 has no particle boundary (section 1). A map that would
  carry a particle through an outer cap makes the outer step InvalidInput.
  X1 is sized so that none does, and the driver checks it.
- **Streams.** `ArmNext` keys a stream by `cell.seed` (engine cpp:255). A
  migrated particle keeps its stream only if both cells carry the same seed.
  The driver therefore requires one campaign seed for every cell
  (InvalidInput otherwise). With one seed, a stream is identified by the
  particle key alone. Keys must therefore be unique across all cells of a
  driver run, not only within a cell as A4's `Initialize` checks (engine
  cpp:604). Otherwise two particles in different cells would draw the same
  stream, and a migration could bring a duplicate key into a cell. The
  driver checks global uniqueness at initialization (InvalidInput
  otherwise).
- **Distinct cells.** Rates are linear in the bin energy. X1's destination
  cell therefore starts with bins `1.25` times the source cell's, so that
  re-rating changes the rates of a migrated particle. With identical cells
  K16 would be undetectable. The donor step then changes both cells' bins,
  so the expected rates are evaluated on the post-WKB destination bins at
  the actual cut: a stale source rate is `19.74%` below the correct one for
  M (5.9).
- **Ledger.** The per-cell migration receipts `E_out - E_in` of 2.7 move
  energy between cells and change no total.
- Migrations are processed in key order. The validation driver calls
  `TransferMappedParticles` with one old and new along-line coordinate per
  resident key. One call stages all crossers. An exterior escape or a
  source that would become empty rejects the entire map. A
  `MigrationReceipt` identifies the key and both cells and stores one
  binary64 `w E`. Its `CellAccountJ` method assigns the two ledger signs.
  The driver commits coordinates together with the containing outer step.
  [Transfer interface](../../util/sep_finite_wave_a5_migration.h)

### 4.6 Negative-control modes (validation-study only)

| Control | Defect |
|---|---|
| K8 | Stale rates across a cut: a particle keeps its prepared rates and deadline from before the cut until its own next event. Its targets are prepared on the current orbit, so the ledger closes and only the rates are wrong. |
| K9 | Clock redraw at a cut: a fresh `Exp(1)` depth is drawn at every cut. Exact in law, but it breaks replay and the persisted-residual contract. |
| K10 | Collision background frozen at `t^n` instead of `t^(n+1/2)`. It is the hybrid of the planning script (section 5.6): `B`, `V` and `v_A` at `t^n`, with the momenta and bins after `M(Dt/2)`, at `t^(n+1/2)`. The driver's K10 must be this hybrid |
| K11 | Budgets not reseeded: the engine keeps its pre-cut two-term budgets after the WKB stage changed the bins |
| K12 | Reservoir recaptured from the current interior at every step. The production `CaptureInitialReservoir` refuses an evolved snapshot (cpp:147), which would be an ERROR, not the FAIL a mutant needs. The mutant therefore captures from a copy of the current snapshot relabelled as revision 1, so the call succeeds and the defect reaches FWE29 item 4 |
| K13 | Compression work counted twice: the compression receipt and the `U P_w` boundary flux both enter identity 2.4. Detectable only where `U P_w != 0`, that is on L1-PI (2.6) |
| K14 | Lie order (C then M) reported as the declared Strang chronology |
| K15 | Orbit not rebuilt after a change of `v_A` (stale `u` in the orbit) |
| K16 | Migration without re-rating in the destination cell (only if D6); visible because X1's cells hold different bins (4.5) |

## 5. Fixtures and pre-run values

### 5.0 Planning run

Command, from the AMPS root:

```sh
/usr/bin/python3 -B srcSEP/validation/physics/a5_continuum_chronology_reference.py
```

Runs of 2026-11-29 on the planning host (Intel i9-10980XE; Python 3.8.10,
numpy 1.24.4, scipy 1.10.1, mpmath 1.3.0; BLAS threads 4, pinned and
printed since independent review 3):
- after independent review 1, the complete run: exit status 0, wall time
  17 min 22 s, peak memory 1.28 GB, script SHA-256
  `d16c9da114378d95d7bebb57179d411d0267c51899465eb1e9eaafff3113ae32`;
- after independent review 2, which added lines to S5I, S7 and S9 only, the
  changed sections with their inputs, `... S2 S4 S5I S7 S9` (S7 runs S5):
  exit status 0, wall time 2 min 47 s, peak memory 0.52 GB, script SHA-256
  `0178a9e821186085ad6da56d5b859e97ea8da6bbb3d4470c02fe37df78f92b84`, the
  script after review 2. The lines both runs print agree apart from timings,
  except that S5I's four wall lines now also print the chart-edge mass; S5I,
  S7 and S9 gain new lines;
- after independent review 3, the complete run with the threads pinned at 4:
  exit status 0, wall time 24 min 19 s on a host loaded by the nightly,
  script SHA-256
  `2b0103b56ce616bf87d1c269d42189569fff4c188e99c81a5f08f1d250b586e8`. It
  adds S6D (G4-D) and S7's counterexample line, and S7 no longer prints the
  implied remainder bound. Every other printed value equals the earlier
  4-thread values, S6 included, which shows that the G4 tree code's new
  zero-rate skip and class key change nothing for G4;
- after independent review 4, which changed only S6D's labels (the
  emptied-bin probabilities are joint with `n <= 6`, with the unconditional
  interval), `... S6D`: exit status 0, wall time 22 s, script SHA-256
  `1e7f6ffa9dbc1cb9c0db7964aa92189852c71b25b4a2cffca5f1a4e9556abd05`. Its
  values equal those of the complete run;
- after independent review 5, the complete run: exit status 0, wall time
  17 min 52 s, script SHA-256
  `37509c132b164201562915ad41d6508b4dbb240029376180711f4b2817dd975b`. It
  adds SX1, the truncated moments of S6 and S6P, the evolving-bin
  `Delta Var(E)` of S5b and the all-observable sizing of S7. Apart from
  those lines, the relabelled conditional means and the two splitting
  distances that now include the overflow class, every printed value
  equals the review-3 run;
- then the sections changed afterwards with their inputs, `... S2 S5 S7
  SX1`: exit status 0, wall time 1 min 49 s, script SHA-256
  `d231ace12a1f7bb7c87478d22904022d7e3b2df8408da29c467f23a9bb4e4d92`. It
  adds the `A_h` of `Delta Var(E)` to S7 and two deadlines to SX1. The
  values both runs print agree;
- after independent review 6, the changed sections, `... S6 S6P S6D SX1`:
  exit status 0, wall time 27 min 52 s on a host loaded by the nightly
  (17 min 43 s of CPU time), script SHA-256
  `56baec4f77a5eab859435a75ecafc170bfadb0b993665b3d880b09b2179bdaec`. SX1
  now gives the per-cell wave receipts in joules and the
  residuals of an omitted and a reversed shared-face receipt; S6D adds the
  depletion-limit check; the class-tail sums of S6, S6P and S6D are
  relabelled as Bonferroni upper bounds. Every other printed value of these
  four sections equals the review-5 run. The sections not rerun (S0–S5W,
  S7–S9) are unchanged in the script since that run;
- after independent review 7, `... S2 S5 S6D SX1 S7 S8`: exit status 0,
  wall time 9 min 27 s, script SHA-256
  `29c64ebfd1cedd8c1c2c72e3168005b07e0070c285e19c7d51311dda89c294cc`. The
  planning generator now maps to the open interval with
  an exactly representable value, and its endpoint checks run after S0.
  S7 and S8, the two sections that draw from it, were regenerated: every
  line they print equals the previous run, so no planning figure moved.
  SX1 adds the candidate third step and the clock expiry times, and S6D's
  limit comparisons are assertions. The sections not rerun (S1, S3, S4,
  S5I, S5W, S6, S6P, S9) draw nothing from the generator and are
  unchanged;
- after independent review 8 (2026-11-30), which changed SX1 only,
  `... SX1`: exit status 0, wall time 0.4 s, script SHA-256
  `28c3cb52bdad4205e75a9952b50f270841cfd0d6f0ed95a6f8b32b8d3ec59d50`. The
  three remaining-depth lines are now labelled as
  computed with the pre-collision rates. New lines give, for each of the
  four marks of RB's first event, B's changed bins, the re-rated rate of M
  and M2, their depths at `6 s` if nothing else fires, and RB's re-armed
  rate. Every other line equals the review-7 run. No other section
  changed;
- after independent review 9 (2026-11-30), `... SX1 SL1X S9`: exit status
  0, wall time 0.65 s, script SHA-256
  `710a48446443b7e2998a334027cf1c987415ed97258b1d61d67c376655d1e66e`.
  The changes in that revision were:
  - SX1 lists RB's four marks in the engine's order with their uniform
    intervals, names the uniform that selects the first mark, and labels
    the candidate-step positions as streaming predictions. Its numbers
    equal the review-8 run;
  - SL1X is new: L1-X's placement, the signed sweeps of all eight half
    steps and the first-half-step pressure work per face;
  - S9 runs fixture X over F2's horizon, as 5.8 declares, instead of the G4
    horizon. Only its `a0` line changes, from `7.728212e-3` to
    `1.644550e-2 1/s`. Every relative error it prints depends on `a0 tau`
    only and is unchanged to the last printed digit, which a run of the
    review-8 script confirms;
- after the closure corrections, `... SX1 SL1X S9` ran twice and reproduced
  every numerical line with script SHA-256
  `2a04afed5d7baf8417769f419231fe777d594c44ed5d4e78b4003d260a4ac691`.
  SX1 adds the effective-seed-64 two-event example; SL1X advances the
  forced ledger trajectory through all eight half steps. The independent
  256-bit first-debit calculation gives `2.69067980777991e-11 J`. These
  bounded planning calculations precede the reviewed A5.9 freeze;
- the 15th digit of the printed total masses of S5 and S5W varies from run
  to run even at four threads. No plan value depends on it;
- sections S0 (constants), S1 (R1), S2 (W1-continuum), S3 (E1-continuum
  and control C1), S4 (S1 splitting), S5 and S5b (F2), S5I (R numerics for
  FWE24), S5W (the rejected wall-touching variant), S6 (G4, the depth-4
  splitting trees and the exact class tails), S6P (G4-2), S6D (G4-D), SX1
  (the X1 migration fixture), SL1X (L1-X sweeps and pressure work), S7
  (FWE26 power),
  S8 (the FWE30 pilot) and S9 (mutant magnitudes). A single section runs
  with its name as argument, for example `... S6`. S7 runs S5 first; its
  `A_h` line needs S2, and S9's K12 line needs S4, in the same call;
- the draft's run (SHA-256 `5bf294a9...e9a`, 8 min 36 s) printed the same
  S0–S6 values; only the 15th digit of three printed total masses differs,
  a thread-dependent roundoff of `expm_multiply`;
- **thread dependence.** An 8-thread run changes the last digits of some S5
  and S5I values: for example a DOP853 minimum `-1.56e-19` instead of
  `-3.23e-19`, a wall shift `-4.52e-8` instead of `-4.53e-8`, and the 11th
  digit of S5's continuum values. The plan quotes the 4-thread values, and
  A5.9 pins its own thread count. The script now sets the count instead of
  defaulting it.

The printed output is a planning record, not a frozen reference. It is not
committed; A5.9 regenerates every value it freezes.

All fixtures use the A2 orbit source: proton, plasma-frame speed `2e7 m/s`
at pitch 0.4, `B = 5e-9 T`, `v_A = 4e5 m/s`, `V = 1e6 m^3`, fixture
permeability `1.256637062e-6 H/m`, and `w = 1e6` represented protons per
macroparticle unless stated. The independent script reproduces published
values without reading their sources:
- `zeta_+ = 0.3829994268`, `zeta_- = 0.4165980969` (A4 section 5);
- `a = 6.652924801992e-9 J` (A4 section 2.5);
- the G1 initial total rate `0.1101626 1/s` and the W1 times `181.550`,
  `726.199` and `2904.796 s` (A4 sections 5.1 and 5.4);
- the A4 W1 lattice mean field at `h = 1/32` to all eight printed digits
  (section 5.2).

### 5.1 R1: one branch, frozen bin (FWE24)

The A2 stopped problem on `[1/4, 3/4]`, start `1/2`, bin `[k*, 8k*]`,
`A0 = 6.0115149588e-43 kg/m`.

| Check | Mesh | Planning value |
|---|---|---|
| Hit probability at the node `1/2` | uniform, 8, 16, 32, 64, 128 and 512 faces | error `<= 8.9e-16` against `0.2927854935781266` |
| Same | three random nonuniform meshes (seed `20261129`) | error `<= 2.2e-16` |
| Fixed-`W` exit time, `W = a/4 = 1.6632312005e-9 J` | exact (Green quadrature, 40 digits) | `T = 1104.282919482516 s` |
| R's exit-time error | `h = 1/32, 1/64, 1/128, 1/256, 1/512` | `1.073407e-1`, `2.700419e-2`, `6.761672e-3`, `1.691083e-3`, `4.228124e-4 s` |
| Observed orders | successive pairs | `1.990942`, `1.997732`, `1.999433`, `1.999858` |

### 5.2 W1-continuum: one branch, one shared bin (FWE25)

The A4 W1 configuration (A4 plan section 5.4) in the mean-field limit:
branch along B, bin `[k*, 8k*]`, absorbing stops at `1/4` and `3/4`, all
weight starting at `1/2`, `W0 = a/8`. The physical times `t1, t2, t3 =
181.550, 726.199, 2904.796 s` are held fixed for every mesh. `omega` is
`32 W/a`, A4's unit at `h = 1/32`.
- The lattice mean field uses the moment-matched rates of A2.
- R uses section 2.1 on the same nodes.
- The continuum value is R's Richardson extrapolation from `h = 1/512` and
  `1/1024`. The largest change between the last two W1 extrapolants is
  about `2.22e-9` (stopped fraction at `t2`), so the continuum
  is known well below every lattice error used.
- The lattice at `h = 1/32` reproduces A4's mean field: `omega = 4.28025267`,
  `5.18294270`, `6.96079373`; stopped fraction `0.006897`, `0.242766`,
  `0.872956`.

| Quantity | Continuum (R) | Lattice error at `h = 1/32, 1/64, 1/128, 1/256` | Lattice orders |
|---|---|---|---|
| `omega(t1)` | `4.2805592958` | `-3.066e-4`, `-7.621e-5`, `-1.903e-5`, `-4.757e-6` | `2.00850`, `2.00143`, `2.00030` |
| `omega(t2)` | `5.1870508463` | `-4.108e-3`, `-1.031e-3`, `-2.580e-4`, `-6.451e-5` | `1.99458`, `1.99857`, `1.99964` |
| `omega(t3)` | `6.9644957515` | `-3.702e-3`, `-9.286e-4`, `-2.324e-4`, `-5.810e-5` | `1.99515`, `1.99879`, `1.99970` |
| stopped `(t1)` | `0.0053638167` | `+1.533e-3`, `+3.888e-4`, `+9.755e-5`, `+2.441e-5` | `1.97933`, `1.99488`, `1.99875` |
| stopped `(t2)` | `0.2415080881` | `+1.258e-3`, `+3.217e-4`, `+8.086e-5`, `+2.024e-5` | `1.96690`, `1.99210`, `1.99806` |
| stopped `(t3)` | `0.8737589828` | `-8.026e-4`, `-2.018e-4`, `-5.052e-5`, `-1.264e-5` | `1.99170`, `1.99792`, `1.99948` |

R itself converges with orders `1.97`–`2.07` from `h = 1/32` to `1/512` on
the same quantities (its last pair is 2 by construction of the
extrapolation and is not evidence). At `h = 1/32` the ratio of the lattice error to R's error is `4.953`, `1.276` and `1.229` for `omega(t1, t2, t3)`, and `0.974`, `0.767` and `1.361` for the stopped fraction. Neither discretization is uniformly more accurate. The total-mass defect
of all solves is `<= 6.1e-12`.

### 5.3 E1-continuum: two shared bins with a populated edge (FWE25)

k edges `{k*, 1.6 k*, 8 k*}` on the A2 orbit put an edge at pitch `5/8`. The
lower-pitch interval `[1/4, 5/8]` resonates with `[1.6k*, 8k*]`
(`Delta k = 6.4 k*`, initial `omega = 4`). The upper-pitch interval
`[5/8, 3/4]` resonates with `[k*, 1.6k*]` (`Delta k = 0.6 k*`, initial
`omega = 2`). The edge is a node on every mesh. The lattice uses A3's
one-sided rates there; R has faces on either side, each inside one bin.

| Quantity | Continuum (R) | Lattice error at `h = 1/32 ... 1/256` | Lattice orders |
|---|---|---|---|
| lower-pitch bin `omega(t2)` | `5.4440212822` | `-6.297e-3`, `-1.585e-3`, `-3.971e-4`, `-9.931e-5` | `1.98984`, `1.99747`, `1.99937` |
| upper-pitch bin `omega(t2)` | `1.3157197118` | `+3.967e-3`, `+1.005e-3`, `+2.522e-4`, `+6.310e-5` | `1.98036`, `1.99521`, `1.99881` |
| lower-pitch bin `omega(t3)` | `7.2765416117` | `-4.060e-3`, `-1.017e-3`, `-2.543e-4`, `-6.357e-5` | `1.99758`, `1.99939`, `1.99985` |
| upper-pitch bin `omega(t3)` | `0.5912454441` | `+1.069e-3`, `+2.655e-4`, `+6.626e-5`, `+1.656e-5` | `2.00933`, `2.00236`, `2.00059` |
| stopped `(t2)` | `0.3864135271` | `+6.029e-5`, `+1.214e-5`, `+2.848e-6`, `+7.004e-7` | `2.31240`, `2.09146`, `2.02379` |
| stopped `(t3)` | `0.9362518503` | `-4.045e-4`, `-1.018e-4`, `-2.550e-5`, `-6.376e-6` | `1.99032`, `1.99758`, `1.99940` |

The narrow upper-pitch bin loses most of its energy, from `omega = 2` to
`0.59` by `t3`. The lower one gains. The edge therefore carries a strong
coefficient jump, and the order is unaffected.

**Negative control C1** (A3 plan section 3.4: the arithmetic mean of `D_-`
and `D_+` at the edge node, with the bin partition unchanged). Its
lower-pitch bin `omega` misses the continuum by `+3.6326e-1`, `+3.4887e-1`,
`+3.4032e-1` and `+3.3571e-1` at `t2`, and by `+9.8155e-1`, `+9.8032e-1`,
`+9.7913e-1` and `+9.7838e-1` at `t3`, for `h = 1/32 ... 1/256`. The error
does not decrease: C1 converges to a different skew diffusion. Its finest error is `3.381e3` times the correct lattice's finest error at `t2` and `1.539e4` times at `t3`.

### 5.4 F2: two branches in the `(C+, C-)` chart (FWE24, FWE26)

- **Spectrum.** One right-handed bin per branch,
  `k in [2.833216e-8, 4.816467e-7] 1/m`, that is `[max k*/0.85, 20 max k*]`:
  top pitch `<= 0.85` and gap edge near `0.05` on the source orbits. Each bin
  holds 8 of its own branch's A2 quanta `|a_sigma| h` with `h = 1/32`.
- **Initial population: one declared law.** The chart Gaussian with
  standard deviation `0.02` source-orbit pitch units along each axis,
  centred on the source, **conditioned on the common support** of both
  branches inside the physical chart (`p_perp^2 > 0`).
  - R sets the population of every node outside that support to zero and
    normalizes the rest. This is a discrete mass: the removed Gaussian
    weight is `4.42e-32`, `5.68e-32` and `7.19e-32` of the total on the
    three meshes (S5), not `1e-60` as the draft's sampler comment said.
  - The engine fixture and the A5.7 simulator sample the same law: they draw
    the Gaussian and redraw a point outside the support with the next keyed
    draw. Such a redraw has probability of order `6e-32` per particle, so no
    planned ensemble contains one, and a run that meets one records it.
  - The difference between the discrete mesh mass and the continuous
    probability is of the same order, about `1e-31`, and is `27` orders
    below any scored tolerance. It is stated here so that both
    implementations follow one definition.
- **Horizon.** `T = 0.02^2/(2 D_+) = 13.4628 s`, with
  `D_+ = 1.485573e-5 1/s` at the source.
- **Mesh.** Half-width `0.24` pitch units. Steps
  `delta = 0.006, 0.003, 0.0015` (81^2, 161^2 and 321^2 nodes).
- **Wall and edge mass.** The chart-edge mass at `T` is `<= 4.0e-11` and the
  mass outside a support `<= 2.4e-10`. At `2T`, with both bins evolving,
  the mass outside a support is `3.25e-7` (`delta = 0.006`) and `3.17e-7`
  (`0.003`). The nearest unsupported node lies `0.235` pitch units from the
  source, along a chart diagonal.
- **Chart edge and domain at `2T`** (S5I). The chart-edge mass is
  `8.02e-8` (`delta = 0.006`) and `3.60e-8` (`0.003`) at `2T`, against
  `<= 4.2e-11` at `T`. Enlarging the half-width from `0.24` to `0.30` at
  `delta = 0.006` changes `W+/W+0` by `+2.61e-8` and `W-/W-0` by `-3.71e-9`
  at `2T`, and by `<= 1.3e-11` at `T`. This truncation error does not shrink
  with `delta`; it is `0.7%` of `A_h(2T)`.
- **Wall effect at `2T`** (S5I). Moving every support boundary inward by
  one mesh step changes `W+/W+0(2T)` by `-4.53e-8` at `delta = 0.006` and
  `-1.96e-8` at `0.003`, and `W-/W-0(2T)` by `+3.84e-9` and `+1.47e-9`. At
  `T` the changes are `<= 5.8e-11`. The effect scales like `delta`, the first
  order of section 2.2. Richardson extrapolation of order 2 leaves a third
  of a first-order term from the `(0.003, 0.0015)` pair, about `7e-9`. That
  is `0.2%` of `A_h(2T)` (3.3) and far below the qualification's resolution,
  so the `2T` horizon is kept and FWE24 item 7 bounds the wall at `2T`.
- **Why this horizon.** The earlier choice, standard deviation `0.03`,
  diffusion length `0.04` and half-width `0.30` (script section S5W), puts
  `2.6e-4` of the mass outside a support and `<= 3.9e-6` on the chart edge
  by `T = 53.8513 s`. Its coarse-pair orders were irregular: `3.1292` for
  `Delta<E>(T)` and `2.1426` for `Delta Var(E)(T)`, while the initial rates
  kept order `2.0002` and `2.0001`. That fixture is rejected because its
  wall and edge mass cannot be bounded below the tolerances of FWE24
  item 7. An apparent order of `1.03` in the first planning run came from
  the moment roundoff of finding P4, not from the wall.

**Frozen spectrum.** The independent quadrature of equation 3.1 gives
`d<E>/dt = -8.7250134668e-20 J/s` and
`d Var(E)/dt = 1.0157736908e-32 J^2/s` at `t = 0`.

| Quantity | Reference | R relative error at `delta = 0.006, 0.003, 0.0015` | Orders |
|---|---|---|---|
| `d<E>/dt` at 0 | quadrature 3.1 | `+1.160e-4`, `+2.899e-5`, `+7.247e-6` | `2.0001`, `2.0000` |
| `d Var(E)/dt` at 0 | quadrature 3.1 | `+5.583e-5`, `+1.396e-5`, `+3.489e-6` | `2.0001`, `2.0000` |
| `Delta<E>(T)` | R, Richardson: `-1.2064746057e-18 J` | `+1.438e-4`, `+3.595e-5`, `+8.988e-6` | `2.0003` |
| `Delta Var(E)(T)` | R, Richardson: `1.3750477431e-31 J^2` | `+5.880e-5`, `+1.470e-5`, `+3.675e-6` | `2.0001` |

- The branches contribute `5.293986e-33` (plus) and `4.863893e-33 J^2/s`
  (minus) to the initial variance rate at `delta = 0.003`.
- The chart's cell measure agrees with a direct 40-digit integration of
  `d^3p` to `3.65e-14` relative.

**Both bins evolving (mean field, `w_tot = 4e6`).**

| Quantity | Continuum (R, Richardson) | R error at `delta = 0.006, 0.003, 0.0015` | Order |
|---|---|---|---|
| `W+/W+0 (T)` | `1.011590496582` | `+6.854e-7`, `+1.714e-7`, `+4.286e-8` | `1.9995` |
| `W-/W-0 (T)` | `0.990135747293` | `-4.568e-7`, `-1.142e-7`, `-2.855e-8` | `2.0001` |
| `W+/W+0 (2T)` | `1.023599080709` | `+1.683e-6`, `+4.215e-7`, `+1.054e-7` | `1.9975` |
| `W-/W-0 (2T)` | `0.980184644343` | `-1.060e-6`, `-2.657e-7`, `-6.641e-8` | `1.9964` |
| `Delta Var(E) (T)` | `1.3759501519e-31 J^2` | `+8.106e-36`, `+2.026e-36`, `+5.066e-37 J^2` | `2.0001` |
| `Delta Var(E) (2T)` | `2.7698265921e-31 J^2` | `+1.741e-35`, `+4.357e-36`, `+1.089e-36 J^2` | `1.9989` |

- **These six values are FWE26's continuum targets.** `Delta Var(E)` is the
  change of the mass-normalized variance of the particle energy, computed
  about the source energy, from its initial value `1.4393860727e-31 J^2`.
  The draft's reference exported only the two bin ratios, and its
  `Delta Var(E)` value belonged to the frozen-spectrum case, a different
  evolution. The frozen-bin Monte Carlo means at `N = 64` are
  `1.3701e-31` and `2.7587e-31 J^2`, `0.4%` below these.
- **Lattice allowances** `A_h` at `h = 1/256` (R's error at `delta = h`
  times `4.953`, 3.3): `1.44e-6` and `3.53e-6` for `W+/W+0`, `9.59e-7` and
  `2.23e-6` for `W-/W-0`, and `1.70e-35` and `3.66e-35 J^2` (`1.24e-4` and
  `1.32e-4` relative) for `Delta Var(E)`, at `T` and `2T`.
- Wall and domain sensitivities are given below for the two bin ratios. A5.9
  repeats them for `Delta Var(E)` before the freeze.

- The semidiscrete energy identity I2 closes to `<= 1.3e-18 J` of a particle
  energy change of `1.15e-11 J`, and the canonical identity I3 to
  `<= 1.1e-24 kg m/s`. Both are at the integrator's tolerance
  (`rtol = 1e-11`).
- **I4 (S5I).** On all three meshes every off-diagonal entry is `>= 0`,
  every diagonal `<= 0`, and the largest absolute column sum is `<= 1.1e-16`
  of the largest diagonal. Uniformization at frozen `W` (`Lambda T = 141.7` and
  `593.8`, 315 and 917 terms at `delta = 0.006` and `0.003`) gives a minimum
  population of exactly `0` and agrees with `expm_multiply` to `3.8e-16`.
  The explicit integrators are not positive: with `rtol = 1e-11`,
  `atol = 1e-22`, DOP853 reaches `-1.09e-18` (both bins evolving) and
  `-3.23e-19` (minus bin at `0 J`) at `delta = 0.003`, and RK45 `-8.8e-21`,
  far beyond `atol`. A bin started at exactly `0 J` stays exactly `0 J`.
- **Engine sizing for FWE26.** About `1.5`, `24.8` and `99.1` events per
  particle by `2T` at `h = 1/32`, `1/128` and `1/256` (source-rate
  estimate); the Monte Carlo of S7 gives `100.85` at `h = 1/256`. The pitch
  step must therefore be `h = 1/256`; at `h = 1/32` the step exceeds the
  diffusion length. At `h = 1/256`, each bin holds `16 N` transfer quanta of
  one particle: `256`, `1024` and `4096` at `N = 16`, `64` and `256`.
  Emptying a bin is `8.7` standard deviations of `W+/W+0` at `N = 16` by
  `2T`, a normal tail of `1.4e-18` per replica (`6.2` and `3.5e-10` at
  `N = 8`). These are normal-tail estimates, not bounds. **Depletion is
  reachable:** 16 draining moves of every particle take the plus pitch from
  `0.3830` to `0.4455` and the minus pitch from `0.4166` to `0.3541`, inside
  the supports `[0.0500, 0.8500]` and `[0.0492, 0.8365]` (S7).
- **Edges.** S7 flagged 3 targets at a support edge among about `5.3e7`
  branch preparations. Edge contacts are rare but reachable, so the
  simulator implements the engine's A3 edge rules.

**FWE26 power (S7).** Frozen-bin Monte Carlo of the F2 one-particle law at
`h = 1/256`, `262,144` featherweight paths, seed `20261129`. For `N`
particles of weight `w_tot/N`, `W - W0 = -(w_tot/(2N)) sum_i DeltaE_i`, so
the per-replica statistics follow from one-particle ones. Shared-bin
correlations change them at `O(1/N)`; the A5.7 pilot measures them.

| Quantity | `T` | `2T` |
|---|---|---|
| `Var(DeltaE+)` per particle | `7.20e-32 J^2` | `1.455e-31 J^2` |
| per-replica sd of `W+/W+0` | `0.3227/sqrt(N)` | `0.4587/sqrt(N)` |
| mean-field signal `W+/W+0 - 1` (R) | `0.011590` | `0.023599` |
| `Delta<E>` per-particle SNR | `0.0047` | `0.0077` |
| `Delta Var(E)` at `N = 64`: mean, per-replica sd | `1.370e-31`, `4.34e-32 J^2` | `2.759e-31`, `7.13e-32 J^2` |
| replica kurtosis of `W+/W+0` (`N = 64`) | `3.14` | `2.99` |

- **The review's figures, reproduced.** With 1,024 replicas per ensemble,
  six combined SE of `W+/W+0` are `0.93` (`N = 64`) and `0.47` (`N = 256`)
  of the signal at `T`, and `0.64` and `0.33` at `2T`. For `N Var(W+)` they
  are `38.8%`. Six combined SE equal to 10% of the `T` signal need
  `8.9e4` (`N = 64`) and `2.3e4` (`N = 256`) replicas per ensemble, `10.2 h`
  and `41.6 h` of engine time at one microsecond per re-preparation.
- **Sizing** (decision D10). Simulator ensembles 16 times the engine's,
  detection probability `0.99` at the six-SE threshold. Each mean takes 20%
  of its own evolving-bin change at `2T` as an absolute effect at both
  times, and `N Var(W+)` takes 20% relative at both times (3.3). The count
  is the ceiling of the largest requirement over all eight checks at each
  size; the binding check is named in brackets. The draft sized from `2T`
  only, which gave `3.68e3` at `N = 256`.

  | MDE | `R_eng` at `N = 64` | `R_eng` at `N = 256` | engine time (1 µs units) | strict wall at the measured A4 cost |
  |---|---|---|---|---|
  | 10% | 56,487 (`W-/W-0`, `2T`) | 15,508 (`N Var(W+)`, `T`) | `35.0 h` | `149`–`224 h` |
  | 20% (accepted 2026-11-30) | 14,122 (`W-/W-0`, `2T`) | 3,877 (`N Var(W+)`, `T`) | `8.7 h` | `37`–`56 h` |
  | 25% | 9,038 (`W-/W-0`, `2T`) | 2,482 (`N Var(W+)`, `T`) | `5.6 h` | `24`–`36 h` |

- **Measured cost replaces the 1 µs assumption.** "Engine time" counts
  re-preparations at A4's assumed one microsecond each. A4's strict FWE22
  took `4,559 s` (A4 closure record, `source-extended.log`) against the
  `1.07e9` re-preparations its plan counted at `N` per event (A4 plan 5.4,
  about 18 min at 1 µs). That is `4.27 µs` per counted unit. An uncommitted
  timing probe of the W1 fixture (2026-11-29, a host loaded by the nightly)
  that counted the actual re-preparations, about `7.1e8` to `7.6e8` because
  stopped W1 particles drop out, gives `6.0`–`6.4 µs` each. In F2 and P1
  every particle reads its branch's one bin, so every event re-prepares all
  `N`. The wall column therefore multiplies by `4.3`–`6.4`. Two-branch
  re-preparation has not been timed; a cost-only engine probe after A4
  closes measures it (D12).

- **Reference qualification.** With `R_q` replicas per size and the
  one-particle sd `sd_1 = 0.4587` at `2T`, the SE of `X_2` is
  `0.0525 sd_1/sqrt(R_q)` and that of the remainder check
  `0.1379 sd_1/sqrt(R_q)`. At `R_q = 1e5`, six SE of `X_2` are `4.57e-4`,
  `1.94%` of the `2T` signal. That is the resolution at which a passed
  qualification shows agreement. A passing remainder check is a consistency
  check and bounds no remainder (3.3). The simulator needs about `3.8 h` at an
  assumed one microsecond per event, which the pilot measures, and about
  `1.0 h` more for the repeat at `h = 1/128` (a quarter of the events).
- **Achieved power at the 20% sizes** (`MDE/SE_comb`, at least `8.326` by
  construction):

  | Check | `N = 64`, 14,122 replicas | `N = 256`, 3,877 replicas |
  |---|---|---|
  | `W+/W+0` at `T`, `2T` | `13.37`, `9.50` | `13.86`, `9.63` |
  | `W-/W-0` at `T`, `2T` | `11.87`, `8.33` | `12.31`, `8.55` |
  | `Delta Var(E)` at `T`, `2T` | `147.24`, `89.53` | `158.11`, `92.64` |
  | `N Var(W+)` at `T`, `2T` | `15.77`, `16.33` | `8.33`, `8.93` |

  `Delta Var(E)` is far over-powered: it is not the binding check at
  either size.
- **`A_h`.** R's error at `delta = h = 1/256` is `2.91e-7` (`T`) and
  `7.13e-7` (`2T`) for `W+/W+0`, and `1.94e-7` and `4.49e-7` for `W-/W-0`.
  Times the factor `4.953`, `A_h = 1.44e-6` and `3.53e-6` for `W+/W+0`. The
  values for all six targets are listed above.
- **Not computed here:** the finite-`N` variances with shared bins, the `1/N`
  bias coefficients `c1`, `c2`, `c3`, and the simulator's cost per event.
  The A5.7 pilot measures them before FWE26 is accepted (decision D9).

### 5.5 S1: boundary supply and outer splitting (FWE28)

Fixture S with one cell and the W1 lattice mean field at `h = 1/32`:
`L = 2e8 m`, so `lambda = v_A/L = 2e-3 1/s` per bin.
- **Start.** The split interval starts from the unsplit state at
  `t1 = 181.550 s` (`omega = 4.2350577048`, stopped `0.0068011147`), so that
  the bin differs from the captured reservoir `W_res = W0`.
- **Why not from `t = 0`.** At `t = 0` the bin equals the reservoir, so the
  first boundary half step is an identity. The Strang particle sequence is
  then `C (B C)^(M-1)`, the same as Lie's, and the particle observables
  cannot distinguish the two schemes. An earlier version of the planning
  script, which started at `t = 0`, showed identical stopped-fraction errors
  for both; the final script does not reproduce that version.
- **Interval and reference.** `T = 726.199 s`, so `lambda T = 1.4524`. The
  unsplit reference after `T` (Radau, `rtol = 1e-12`) is
  `omega = 4.608605265320`, stopped `0.307582673287`.

| Scheme | `omega` errors at `M = 8, 16, 32, 64, 128` steps | Orders | Stopped-fraction orders |
|---|---|---|---|
| Strang, exact relaxation | `-1.4264e-4`, `-3.5744e-5`, `-8.9412e-6`, `-2.2356e-6`, `-5.5893e-7` | `1.9966`, `1.9992`, `1.9998`, `1.9999` | `2.0001`, `2.0000`, `2.0000`, `2.0000` |
| Lie (C then B), exact relaxation | `-4.7343e-2`, `-2.4177e-2`, `-1.2217e-2`, `-6.1411e-3`, `-3.0787e-3` | `0.9695`, `0.9847`, `0.9924`, `0.9962` | `1.1755`, `1.0964`, `1.0507`, `1.0261` |
| Strang, production donor-cell | `-2.0771e-2`, `-1.0137e-2`, `-5.0098e-3`, `-2.4907e-3`, `-1.2419e-3` | `1.0350`, `1.0168`, `1.0082`, `1.0041` | `0.7545`, `0.8938`, `0.9502`, `0.9759` |
| Lie, production donor-cell | `-9.1753e-2`, `-4.5168e-2`, `-2.2416e-2`, `-1.1167e-2`, `-5.5736e-3` | `1.0225`, `1.0108`, `1.0053`, `1.0026` | `0.7119`, `0.8796`, `0.9444`, `0.9732` |

- The stopped-fraction errors of the Strang exact scheme are `2.0585e-4`,
  `5.1461e-5`, `1.2865e-5`, `3.2163e-6` and `8.0406e-7`.
- The largest donor fraction is `lambda Dt = 0.1815` at `M = 8`, inside the
  stage's CFL limit.

### 5.6 G4: exact law of the chronology (FWE27, FWE28; G4-D for A5.7)

- **Configuration.** One A2 source particle with both branches. A4 G2 bins
  `[1.185010e-8, 3.853173e-7] 1/m`, 8 quanta per branch, `h = 1/32`,
  `Lambda0 = 6.9811344e-2 1/s`, horizon `T = 2/Lambda0 = 28.6486 s`.
- **Background.** Background P with `H = 0.2/T = 6.981134e-3 1/s`, so
  `B`, `V`, `v_A` and every bin change by `e^(-0.4)`, `e^(0.4)`, `e^(-0.2)`
  and `e^(-0.2)` over the horizon.
- **Exact law.** The Strang chronology with `K` outer steps, depth 6. Every
  target stays inside its bin and needs no depletion truncation: the script
  checks this at every node.

| `K` | `P(n events)`, `n = 0 ... 6` | overflow |
|---|---|---|
| 1 | 0.239105, 0.340758, 0.242330, 0.116421, 0.043155, 0.013363, 0.003655 | 0.001213 |
| 2 | 0.234522, 0.338702, 0.243957, 0.118771, 0.044685, 0.014080, 0.003932 | 0.001352 |
| 4 | 0.233378, 0.338181, 0.244350, 0.119355, 0.045073, 0.014266, 0.004006 | 0.001391 |

- **The scored energy statistic is the truncated moment** of
  `Y = W 1(n <= 6)`, to which an overflow path contributes zero (FWE27
  item 2). Values are in units of the compression-only bin `W0 e^(-0.2)`.
  The standard error is for 65,536 paths, from the tree's exact `E[Y^2]`.
  The conditional mean `E[W | n <= 6]`, which the draft's table reported, is
  a diagnostic only.

  | `K` | `E[Y+]` (scored) | SE | `E[Y-]` (scored) | SE | conditional `W+`, `W-` (diagnostic) |
  |---|---|---|---|---|---|
  | 1 | 1.003282423 | `4.166e-4` | 0.994760748 | `3.934e-4` | 1.004501338, 0.995969310 |
  | 2 | 1.003232144 | `4.249e-4` | 0.994536074 | `4.012e-4` | 1.004590580, 0.995882735 |
  | 4 | 1.003215726 | `4.270e-4` | 0.994476013 | `4.032e-4` | 1.004612671, 0.995860788 |

- **The two differ measurably.** At `K = 2` the conditional mean exceeds the
  truncated moment by `1.358e-3`, which is `3.2` SE. A reference frozen
  from the conditional table would have built that bias into the gate. At
  depth 6 a wrong denominator in the engine estimator would also be only a
  `3.2` SE effect, below the six-SE threshold. FWE27 therefore adds a
  deterministic denominator check on constructed contributions (item 2).
  G4 at depth 2 shows the size of the error on a real law: the overflow is
  `0.182819`, the truncated `E[Y+]` is `0.816059804` (SE `1.537e-3`), and
  dividing by the retained count gives `0.998628164`, `119` SE away (S6).

- Total probability is 1 to 12 printed digits in every case. The mean
  particle energy over non-overflow paths, relative to the material-only
  path, is `-3.16e-17`, `-3.21e-17` and `-3.21e-17 J`.
- **K8 (stale rates across a cut)** moves the law by a TV distance of
  `0.05836` at `K = 2` and `0.05280` at `K = 4`. Its largest class deviation
  is `30.53` and `23.61` binomial standard errors at 65,536 paths. Unlike
  A4's K4, it is visible statistically: each cut changes the volume, the
  field, the Alfvén speed and both bins together, so every rate changes at
  once and a stale rate persists until the particle's own next event.
- **The splitting effect itself** is small: the law at `K = 1` differs from
  `K = 2` and `K = 4` by TV distances of `0.006639` and `0.008304`, with
  the overflow class included (the draft omitted it here, though not for
  K8). The ratio `0.80` is that of an order-2 sequence (`(1 - 1/4)/(1 - 1/16)`), not
  of order 1 (`0.667`). The statistical test therefore checks the chronology
  wiring at a given `K`, while the order is checked deterministically below.
- **Exact false-FAIL rates of the class checks.** For each class with
  expected count `>= 25` at 65,536 paths, the exact binomial probability of
  a six-SE deviation, with the other classes and the overflow pooled into
  one class: 25 checks per `K`; the largest per-class rate is `6.11e-8` (expected count 40) at `K = 2` and `4.28e-8` (expected count 50) at `K = 4`, and their sums, Bonferroni upper bounds on the family-wise rate, are `2.93e-7` and `2.64e-7` (S6). A class exactly at the threshold count 25 would have `1.50e-7`, as the review stated. The normal-tail value `1.97e-9` per check
  understates small classes.
- **K10 is a hybrid** (script scheme `start`): `M(Dt/2)` is applied to the
  momenta and bins, then the collision rates use `B`, `V` and `v_A` at
  `t^n`. The driver's K10 control must be the same hybrid (4.6).

**Splitting order of the whole chronology (depth 4, deterministic).**
Depth-4 trees (overflow above four events) with `K = 1, 2, 4, 8, 16`. Each
row gives the exact values and the orders of successive differences.

| Scheme | Functional | Values at `K = 1, 2, 4, 8, 16` | Successive-difference orders |
|---|---|---|---|
| Strang (declared) | `P(no event)` | 0.2391049528, 0.2345217168, 0.2333782917, 0.2330925886, 0.2330211725 | `2.0030`, `2.0008`, `2.0002` |
| Strang (declared) | `E[W+ 1(n <= 4)]/W+0` | 0.8062787702, 0.8053018140, 0.8050424517, 0.8049765979, 0.8049600700 | `1.9133`, `1.9776`, `1.9944` |
| Lie (K14) | `P(no event)` | 0.1353352832, 0.1798870104, 0.2053957412, 0.2189404193, 0.2259057084 | `0.8045`, `0.9133`, `0.9595` |
| Lie (K14) | `E[W+ 1(n <= 4)]/W+0` | 0.7707052000, 0.7914677200, 0.7990184716, 0.8021745761, 0.8036098244 | `1.4593`, `1.2585`, `1.1368` |
| Start-frozen (K10) | `P(no event)` | 0.1740155769, 0.2012611182, 0.2165578888, 0.2246341617, 0.2287798632 | `0.8328`, `0.9215`, `0.9621` |
| Start-frozen (K10) | `E[W+ 1(n <= 4)]/W+0` | 0.7898535888, 0.7980893862, 0.8017059822, 0.8033774329, 0.8041778992 | `1.1873`, `1.1135`, `1.0622` |

- `P(no event)` is the product of `exp(-Q Dt)` along the material-only path.
  Strang samples `Q` at step midpoints (the midpoint rule, order 2); Lie and
  the start-frozen scheme sample at step starts (order 1). Lie at `K = 1` is
  `e^(-2)`, the frozen-rate value.
- The energy functional includes every event path up to depth 4, with
  re-rating, orbit rebuilds and compression at every cut. Its Strang orders
  approach 2, and the two controls approach 1 from above.
- The orders are pre-asymptotic at `K <= 4`. FWE28's band uses the
  `K = 4, 8, 16` pair: Strang in `[1.97, 2.01]` for both functionals, which
  both controls miss on the same pair (`0.9595`–`1.1368`).

**G4-2: two particles sharing both bins (S6P).** The exact small-`N`
alternative to a statistical order study at scale (section 10.3).
- **Configuration.** G4's bins and background, with a second full A2
  particle (weight `1e6`) of the same speed at plasma-frame pitch `0.5`.
  Each event changes one magnetic bin, the firing branch's. The firing
  particle rebuilds both of its branch preparations, and the other particle
  is re-rated because it reads that bin. The tree updates only the fired
  bin after an event, and every rate at every cut. `Lambda_pair = 0.1196412 1/s`, horizon `2/Lambda_pair = 16.7167 s`,
  `H = 0.2/horizon = 1.196412e-2 1/s`. No target needs a depletion or edge
  truncation; the script checks every node.
- **Exact law, depth 4.**

  | `K` | `P(n events)`, `n = 0 ... 4` | overflow |
  |---|---|---|
  | 1 | 0.241794, 0.342473, 0.242513, 0.115270, 0.041663 | 0.016287 |
  | 2 | 0.236990, 0.340380, 0.244367, 0.117791, 0.043209 | 0.017263 |
  | 4 | 0.235792, 0.339845, 0.244819, 0.118423, 0.043602 | 0.017518 |

  Total probability is 1 to 12 printed digits.
- **Scored truncated moments** of `Y = W 1(n <= 4)`, in units of
  `W0 e^(-0.2)`, with the standard error at 65,536 paths (S6P). The overflow
  is `1.6`–`1.8%` here, so the conditional mean would be that much higher.

  | `K` | `E[Y+]` | SE | `E[Y-]` | SE |
  |---|---|---|---|---|
  | 1 | 0.987171709 | `6.245e-4` | 0.979860545 | `6.097e-4` |
  | 2 | 0.986191859 | `6.392e-4` | 0.978809680 | `6.241e-4` |
  | 4 | 0.985934071 | `6.430e-4` | 0.978535547 | `6.278e-4` |

- **Controls at 65,536 paths** (largest class deviation): K8 `31.19` and
  `24.13` SE, K10 `20.09` and `10.18` SE, K14 `33.77` and `17.33` SE at
  `K = 2` and `4`. With 16 class checks per `K`, the Bonferroni upper
  bound on the family-wise false-FAIL rate is `5.47e-8` (`K = 2`) and
  `5.17e-8` (`K = 4`).
- **Splitting orders, depth 3** (`K = 1, 2, 4, 8, 16`):

  | Scheme | Functional | Successive-difference orders |
  |---|---|---|
  | Strang | `P(no event)` | `2.0035`, `2.0009`, `2.0002` |
  | Strang | `E[W+ 1(n <= 3)]/W+0` | `1.9534`, `1.9881`, `1.9970` |
  | Lie (K14) | `P(no event)` | `0.8006`, `0.9117`, `0.9588` |
  | Lie (K14) | `E[W+ 1(n <= 3)]/W+0` | `1.3118`, `1.1790`, `1.0954` |
  | Start-frozen (K10) | `P(no event)` | `0.8289`, `0.9197`, `0.9612` |
  | Start-frozen (K10) | `E[W+ 1(n <= 3)]/W+0` | `1.1072`, `1.0691`, `1.0385` |

  On the `K = 4, 8, 16` pair Strang lies in `[1.97, 2.01]` for both
  functionals, and both controls miss it (`0.9588`–`1.0954`).

**G4-D: exact law through depletion (S6D).** The exact fixture of the
A5.7 simulator's depletion fallback (A5.7; independent review 3, point 4).
G4 and G4-2 avoid that regime by construction.
- **Why the simulator needs it.** The simulator scales cached rates per
  unit bin energy, which is exact only while each target's geometry is
  fixed. When a draining move would overdraw its bin, A4 places the
  target at the depletion root, a distance `W/|a| < h`
  (`ChooseSharedTarget`, jump cpp:446–545; design section 4). The rates are
  then moment-matched to the actual distances (`MatchMoments(hMinus,
  hPlus, ...)`, jump cpp:1652–1662):
  `q_+ = (2D + b h_-)/(h_+ (h_- + h_+))` and
  `q_- = (2D - b h_+)/(h_- (h_- + h_+))`, with `D` and `b` linear in `W`.
  The draining distance is itself `W/|a|`, so the draining rate does not
  vanish as `W -> 0+`. With the opposite distance fixed at `h` it tends to
  `d |a| (2/h + beta)` for an upward drain and `d |a| (2/h - beta)` for a
  downward drain. The draft quoted `2 d |a|/h`, which drops the drift term
  `beta` (independent review 6). At the G4-D source the limits are
  `4.3630921e-3 1/s` on the plus branch (upward drain, `beta = -3.50865`,
  `5.48%` below `2 d |a|/h`) and `4.3291629e-3 1/s` on the minus branch
  (downward drain, `beta = -3.40856`, `5.33%` above). The evaluator, which
  uses the full equations, reproduces both to `1.0e-6` relative at a
  draining distance of `1e-6 h`, and gives exactly `0` at `W = 0` (S6D).
  Near depletion the rates are not linear in `W`, and a cached rate is
  wrong there.
- **Configuration.** G4's particle, bins and background, but each branch
  bin holds `1.5` of its own A2 quanta `|a| h`, `h = 1/32`, depth 6. The
  second net draining move of a branch is root-limited and empties its bin.
  The emptied bin then holds exactly `0 J`, and that branch has no further
  event (design section 4: "at `W = 0`, use the specified absorbing
  state"). `Lambda0 = 1.3089627e-2 1/s`, horizon
  `2/Lambda0 = 152.7927 s`, `H = 0.2/horizon = 1.308963e-3 1/s`. Classes
  are `(n, n+)` for `n <= 6`, together with which bins are empty at the
  horizon, and the overflow class `n > 6`.
- **Exact law** (S6D). Total probability is 1 to 12 printed digits. The
  tree resolves only paths with at most six events, so the emptied-bin
  probabilities are joint with `n <= 6`. The unconditional probability lies
  between that value and that value plus the overflow mass.

  | `K` | `P(plus bin emptied, n <= 6)` | `P(minus bin emptied, n <= 6)` | overflow | unconditional: plus, minus | root-limited rate preparations in the tree |
  |---|---|---|---|---|---|
  | 2 | 0.031395 | 0.038086 | 0.004433 | `[0.031395, 0.035828]`, `[0.038086, 0.042519]` | 9,408 |
  | 4 | 0.031622 | 0.038355 | 0.004589 | `[0.031622, 0.036211]`, `[0.038355, 0.042944]` | 130,782 |

- **Checks at 65,536 paths.** The class test uses these joint classes and
  the overflow class, not the unconditional probabilities. 37 class checks
  per `K` with expected count `>= 25`, the rest pooled with the overflow. The exact six-SE false-FAIL rate is at most
  `7.53e-8` per class, and their sums, Bonferroni upper bounds on the
  family-wise rate, are `4.53e-7` (`K = 2`) and `4.48e-7` (`K = 4`).
- **Negative control: the cached-rate mutant.** It places the target at
  the root but keeps rates prepared on the full geometry `h_- = h_+ = h`.
  This is the O(log N) path without its fallback. It roughly halves the
  joint depletion probabilities (`0.016038` and `0.019752` at `K = 2`,
  `0.015917` and `0.019636` at `K = 4`, each with `n <= 6`), at a TV distance of `0.03640` and `0.03715`.
  Its largest class deviation is `16.2` and `16.5` binomial SE, in the class
  `(2, 2)` with the plus bin emptied.

### 5.7 P1: material chronology at scale (FWE30)

- **Configuration.** Fixture F2's spectrum and initial Gaussian, background P
  with `H T = 0.2` (`T = 13.4628 s`), `N = 64` equal weights
  (`w_tot = 4e6`), `h = 1/256`, and Strang. The engine run uses the A5.4
  adapter as its material map. The simulator implements the same declared
  step rule (4.2) in its own code.
- **Observables.** `W+/W+0(T)` and `W-/W-0(T)`. The mean particle energy is
  a diagnostic only (below).
- **Pilot in the linear limit (S8).** Featherweight paths, bins changed only
  by the exact compression factor, `2^20` paths per scheme, seed
  `20261130`. Common random numbers: the clock depth and mark uniform of
  event `j` of particle `i` are keyed by `(i, j)` for every `K`. Shared-bin
  coupling at `N = 64` can only add path divergence, so these paired
  variances are optimistic.

  | Difference | `W+/W+0` (SE) | `W-/W-0` (SE) | paired sd per path, `W+` | CRN variance ratio, `W+` and `W-` |
  |---|---|---|---|---|
  | `D_2 = X_2 - X_4` | `-2.41e-5` (`1.6e-5`) | `+3.06e-5` (`1.6e-5`) | `1.64e-2` | `3.11e-3`, `3.26e-3` |
  | `D_4 = X_4 - X_8` | `-3.04e-5` (`9.7e-6`) | `+1.47e-5` (`9.6e-6`) | `9.94e-3` | `1.13e-3`, `1.23e-3` |
  | `D_8 = X_8 - X_16` | `-4.22e-6` (`6.4e-6`) | `+7.58e-6` (`6.3e-6`) | `6.54e-3` | `4.88e-4`, `5.25e-4` |

  The unpaired sd per path is `0.208` (`W+`) and `0.197` (`W-`); about
  `36.3`–`36.5` events per particle by `T` for every `K`.

- **The draft's order criterion is infeasible.** CRN reduces the paired
  variance by `3e-3` to `5e-4`, yet with `2^20` paths no difference is
  resolved at six SE: the largest is `D_4` of `W+/W+0` at 3.1 SE, and `D_2`
  is below 2 SE. Resolution is defined as excluding order 1 at six SE when
  the order is 2, that is `SE(p) <= 1/6` for `p = log2(D_K/D_2K)`. S8's
  model takes the optimistic `|D_2| + 3 SE`, an exact order 2 and the
  measured paired sd, so its counts are lower estimates. Even so, the
  coarsest pair `(D_2, D_4)` needs `2.25e7` paths (`3.52e5` replicas of
  `N = 64`, about `44 h` of engine time for `W-/W-0`, `52 h` for `W+/W+0`),
  and `(D_4, D_8)` needs `1.52e8` paths (`2.37e6` replicas, `293 h`).
- **Fixed-`K` law instead.** At `K = 2`, the start-frozen background (K10)
  moves `W+/W+0(T)` by `+9.13e-4` and `W-/W-0(T)` by `-8.14e-4` (SE
  `7e-5`), and Lie (K14) by `+1.42e-3` and `-1.25e-3`. The per-replica sd at
  `N = 64` is `2.60e-2` and `2.47e-2`. K10's effect equals ten combined SE
  (simulator ensembles 16 times the engine's) at `8.63e4` (`W+`) and
  `9.74e4` (`W-`) engine replicas, `3.6 h` and `4.0 h`.
- **Mean particle energy.** It is dominated by the initial energy spread:
  K10 moves it by `-1.59e-18 J` against a per-replica sd of `3.52e-16 J`, so
  ten combined SE would need `5.2e6` replicas (`215 h`). It is recorded, not
  scored.
- **Not computed here.** The finite-`N` paired variances and effects with
  shared bins, which the A5.7 pilot measures before FWE30 is accepted
  (decision D9).

### 5.8 L1: WKB ledger fixtures (FWE29)

**L1-P and L1-PI collision schedule (owner decision, 2026-12-04).**
For each four-step trajectory force exactly one plus-branch mark with
increasing wave-frame pitch (`PlusPlus`) at the beginning of the first
collision substep, after its first material half-step. Suppress all natural
marks over the trajectory. Score both the material-only update before that
mark and the second material half-step on the projected post-collision wave
budget. Record the mark and its count so a missed or duplicate debit fails.

- **L1-P (compression).** Fixture G4's state and background over `K = 4`
  steps. `M` calls `PrepareSpectralWork` alone (2.5), with
  `theta = 2 H Dt/2` per half step, no strain and no `v_A` gradient.
  - Every bin must get the exact factor `e^(-H Dt/2)`. The compression
    mutant `e^(-theta)` changes every bin by `2.469e-2` relative at `K = 4`
    (S9), against a tolerance of a few binary64 roundings.
  - Identity 2.4 must close with `R_compression = -2 DW_work`.
  - The driver forms the snapshots and rebinds the account (4.4). The
    stage's spectral outgoing terms must be exactly `0 J`.
- **L1-PI (pressure work).** Fixture P on a one-cell material tube of length
  `L = 2e8 m` through `PrepareInterval`, with the G4 background over
  `K = 4` steps. The lateral walls move with `U`. The caps lie at fixed `x`,
  where `U . n = 0`, and exchange Alfvénic flux with the captured
  reservoirs.
  - The lateral `U P_w` work per half step is
    `sum_c (W_c/V) DeltaV_lateral = (e^(2 H tau) - 1) sum W`, `5.127e-2` of
    the stored magnetic energy at `K = 4` (S9). K13 adds it to identity 2.4.
  - Identity 2.4 must close with the compression receipt alone, and the
    mechanical receipt must equal the compression receipt minus
    `pressureWorkBoundaryOutJ` (cpp:505).
- **L1-X (k shift and strain).** Background X on F2's spectrum, split into
  four k bins so that power crosses the lower edge. The escape receipts
  depend on every choice below, so each is fixed here:
  - *Bins:* F2's range `[2.833216e-8, 4.816467e-7] 1/m` in four bins of
    equal logarithmic width, edges `k_lo r^j` with `r = 17^(1/4)`.
  - *Initial energy:* each branch's F2 bin energy (`W+0 = 1.663231200e-9 J`,
    `W-0 = 1.690048467e-9 J`) is divided **equally among the four bins**, a
    quarter each, in that branch's resonant helicity array. The other two
    arrays are zero. A different allocation gives different, equally
    correct, escape receipts.
  - *Tube:* one material cell of length `L0 = 2e8 m` along B at `t = 0` and
    volume `V = 1e6 m^3`. Under X its length is `L0 (1 + a0 t)` at fixed
    volume. The reservoirs are the revision-1 values of the cell.
  - *Placement (review 8; confirmed by the user on 2026-11-30).*
    The flow `U = a(t) (x, -y, 0)` has its origin at `x = 0`, so the tube's
    length and volume do not fix its cap velocities or swept volumes. Two
    placements with the same `L0` and `V` have the same particle map and
    spectral stage (`div U = 0` and `bb:grad U = a(t)` everywhere) and the
    same Alfvénic cap fluxes. Their cap sweeps differ, and so does the
    boundary pressure work, which `EvaluateBoundaryFlux` takes from each
    cap's plasma swept volume
    ([sep_polarized_wkb_transport.cpp](../../util/sep_polarized_wkb_transport.cpp):180).
    L1-X therefore declares:
    - *Reference cell at `t = 0`, no translation:* `x` in
      `[X_lo, X_lo + L0]` with `X_lo = L0`, so the caps lie at `2e8` and
      `4e8 m` from the flow origin. The cross-section is a square of side
      `s0 = sqrt(V/L0) = 7.0710678e-2 m` centred on the axis `y = z = 0`,
      with area `A0 = V/L0 = 5e-3 m^2`. The material map is `x(t) = F(t) X`
      with the `F(t)` of 4.1, so a material point keeps `U_x = a0 X`: the
      caps move at `3.2891e6` and `6.5782e6 m/s`. Only the Alfvénic
      characteristic crosses them, because the caps move with the plasma.
    - *Reference faces* for `PrepareAffineInterval`, oriented outward, with
      the first moments `M_ij = integral x_i n_j dA` that `ReferenceValid`
      checks
      ([sep_material_tube_kinematics.cpp](../../util/sep_material_tube_kinematics.cpp):180–206):
      - lower cap: area `-A0 e_x`, `M = -X_lo A0 e_x e_x`, magnetic flux
        `-B0 A0`;
      - upper cap: area `+A0 e_x`, `M = +(X_lo + L0) A0 e_x e_x`, flux
        `+B0 A0`;
      - the four side walls as one lateral face: area `0`,
        `M = V (e_y e_y + e_z e_z)`, flux `0`.

      The moments sum to `V I` for any `X_lo`. Only the caps' `xx` moments
      carry the placement, and `SurfaceVolumeRate` (cpp:221) turns them
      into cap sweeps.
    - *Signed cap sweeps* of an interval `[t_1, t_2]`, with
      `Delta eps = ln((1 + a0 t_2)/(1 + a0 t_1))`. A cap at reference
      coordinate `X` has area `A0/(1 + a0 t)` and velocity `a0 X`, so its
      swept volume along `+x` is `A0 X Delta eps`, the same for plasma and
      grid. That is the `FaceInterval` convention, whose cap normals point
      along increasing field-line label
      ([sep_polarized_wkb_transport.h](../../util/sep_polarized_wkb_transport.h):38).
      Outward from the cell the sweeps are `-V Delta eps` at the lower cap
      and `+2 V Delta eps` at the upper cap. The lateral grid sweep is
      `-V Delta eps`, so the three sum to zero at fixed volume. The Alfvén
      swept volume `A0 v_A0 (t_2 - t_1)` and the signed area-time
      `A0 Delta eps/a0` do not depend on the placement. A5.9's independent
      calculation uses these sweeps, with the donor density of each array,
      bin and face, for the boundary pressure work of every half step,
      which FWE29 item 5 scores face by face.
    - *Planning values (SL1X).* With `a0 tau = (e^0.2 - 1)/8` per half step,
      the first half step has `Delta eps = 2.729930467e-2`. The outward
      sweeps are then `-2.729930e4 m^3` (lower cap), `+5.459861e4 m^3`
      (upper cap) and `-2.729930e4 m^3` (side walls). The interior still
      equals the reservoir, so the pressure terms are `-9.154220e-11`,
      `+1.830844e-10` and `-9.154220e-11 J`, and they sum to zero. The
      sweeps and pressure terms depend on `a0 tau` only, not on `T`.
      Later half steps use the already shifted bins and the single forced
      transfer specified below. SL1X computes all eight planning rows per
      populated branch. A5.9 derives the formal binary64 inputs and bounds.
    - *Why this placement.* Both caps move, at different speeds and with
      outward sweeps of opposite sign, so each cap's sweep enters the
      pressure work with its own value. With the lower cap at `x = 0` that
      cap's sweep is zero, and an error in it would be invisible. With the
      tube centred on `x = 0` the two outward sweeps are equal, so
      exchanging them would be invisible. Either alternative is still a
      valid controlled fixture once it is declared.
  - *Time:* `T = 13.4628 s` (F2's horizon) with `ln(1 + a0 T) = 0.2`, that
    is `a0 = (e^0.2 - 1)/T = 1.64455e-2 1/s`, in `K = 4` outer steps. The integrated strain
    of a half step is `ln((1 + a0 t_2)/(1 + a0 t_1))` for its own interval,
    so the eight half steps are not equal.
  - *Scope:* L1-X is a ledger fixture and is never compared with R, so
    D3's one-bin rule does not bind it (2.2). Its forced collision stays
    inside one bin of the plus branch. It verifies the WKB spectral
    transport, the particle strain terms and the energy accounting against
    its own crossing integrals, and nothing about particle transmission
    across a populated bin interface.
  - *Operators:* `M` calls `PrepareInterval` on this tube, the only path
    that updates the account's exact limbs (2.5). The particle map goes
    through the A5.4 adapter; L1-X is the only fixture that exercises the
    mover's `bb:grad U` terms.
  - **Replay inputs for the four-step ledger run.** One proton macroparticle,
    key 1, weight `1e6`, with the parent SI source momenta (plasma-frame
    speed `2e7 m/s`, pitch cosine `0.4`), both branches enabled, no
    validation-only interior pitch stops, and maximum pitch step `h = 1/256`.
    Use the one-cell material map of 2.6; only X1 tests migration. Force
    exactly one mark, `PlusPlus` (plus branch, positive pitch step), at
    collision-clock time 0, immediately after the first midpoint rebase,
    on the background at `tau = T/8`. In every collision substep, after
    this force if present and before advancing, use the existing
    validation-only clock constructor to set the sole active clock's depth
    to `2 Q Dt`, anchored at the substep start with its actual rate `Q > 0`.
    Its deadline is two outer steps beyond the anchor; with one reader and
    fixed bins between collision events, the half-open advance has no
    natural firing in this substep. Verify the positive rate, the forced
    event count of one, and a natural event count of zero over the run.
    This clock construction applies only to this forced ledger fixture.
  - **Independent replay.** For each material half step first obtain the
    donor bins `(1-f)W + f W_res`, with `f = v_A0 tau/L0`, and integrate
    their piecewise-constant density on the shifted bin preimages
    (2.5). Advance the particle with two explicit-midpoint updates of
    duration `tau/2` in `(ln p, mu)`, using the strain at the material
    half step's midpoint (4.2). At the force, recompute the wave-frame
    orbit and require both `k*/zeta` and `k*/(zeta+h)` strictly inside the
    same bin. The positive magnetic debit is `w Gamma v_A p' h/2`;
    the inverse Lorentz map at `zeta+h` gives the next particle state.
    Planning gives bin 1 (zero based) and `2.690679808e-11 J`.
    Carry the bins and the discrete particle state into the next half step.
    The exact adiabatic map remains the independent reference for FWE29
    item 2's separate single-call accuracy study at each refinement.
    A5.9 records the initial inputs, force, all eight pre/post stage bin
    vectors, escape increments and per-face pressure terms. Check that
    every donor update and debit remains positive in the populated bins.
  - The external account must equal the crossing integrals.
  - Identity 2.4 must close with `DE_external` from the account.
  - The bins re-seed the engine's budgets.
- **L1-S (boundary supply).** One-cell `PrepareInterval` with the reservoirs
  of `CaptureInitialReservoir`, on S1's cell (`L = 2e8 m`, 5.5). It has
  **two starting images**, because its assertions need different states:
  - *Image N (reservoir state).* The bin equals its captured reservoir
    `W_res = W0`, and the engine budget is `(W_res, B_lo)` with a nonzero
    `B_lo` below half an ulp. The first cut is then a no-op `Rebase` that
    must keep the low limb. Used by FWE29 item 3 (no-op branch), at the
    first cut of the run.
  - *Image E (evolved state).* S1's start state at `t1 = 181.550 s`
    (`omega = 4.2350577048`), where the bin differs from the reservoir, so
    every boundary half step changes it and every cut is a full reseed. The
    reservoir is still the one captured at revision 1. Used by FWE29
    items 1 and 3 (full-reseed branch) and item 4, at every cut of the four
    outer steps.
  - On image E, incoming and outgoing magnetic energy must satisfy identity
    2.4.
  - The reservoir identity string must be unchanged at every step and after
    a restart, on both images. K12 is scored on image E: recapturing from
    that evolved state changes the reservoir by `+5.876e-2` relative and the
    incoming supply of one half step by `+5.33e-3` of `W0`. That second
    figure is an S9 illustration for S1's interval `T = 726.199 s` in
    `M = 8` outer steps. FWE29 runs four outer steps, so A5.9 freezes the
    supply error for FWE29's own interval and half step.
    On image N a recapture would return the same values, so K12 would be
    invisible there.
- **Who computes the frozen values.** The freeze script
  `freeze_a5_continuum_chronology.py` (task A5.9), written in Python from
  the closed forms of this plan: the background evolution of 2.6, the exact
  compression factor, the crossing integrals of the shifted piecewise-
  constant reconstruction, the donor-cell boundary fluxes of a one-cell tube
  and the declared discrete particle map for the forced trajectory. It uses
  the closed-form particle maps for the separate mover error study. It links no driver, WKB, engine or
  mover code.
- SL1X supplies planning values for the L1-X replay. The reviewed A5.9
  tables and operand bounds for L1-X, L1-S and L1-PI remain freeze deliverables.

### 5.9 X1: two-cell migration (FWE31, only if D6 includes it)

X1 has two parts: an end-to-end run through the production two-cell donor
step, and a focused test on fixed cell images. Planning values are from
script section SX1, in units of cell A's initial bin where noted. A5.9
freezes the binary64 values.

**End-to-end run.**
- **Geometry and times.** Two equal fixture-S cells in one tube, A on
  `[0, L)` and B on `[L, 2L)`, with `L = 4.0e7 m` and `V = 1e6 m^3` each,
  `U = 0`, `B = 5e-9 T`, `v_A = 4e5 m/s`. Outer step `Dt = 2 s`, two outer
  steps, from `t = 0` to `4 s`. The donor fraction of a half step is
  `f = v_A (Dt/2)/L = 0.01`.
- **Spectra and reservoirs.** G4's one bin per branch. Cell A starts with
  `W+ = 1.663231200e-9 J` and `W- = 1.690048467e-9 J` (8 quanta), and cell B
  with `1.25` times each. The lower and upper reservoirs are the revision-1
  values of A and B.
- **The destination does not stay at `1.25`.** Plus-branch bins travel
  towards `+s` and minus-branch bins towards `-s`, so each half step moves
  the fraction `f` of a bin across each face:

  | After | A: `W+`, `W-` | B: `W+`, `W-` |
  |---|---|---|
  | `t = 0` | 1.000000000, 1.000000000 | 1.250000000, 1.250000000 |
  | step 1, first half step | 1.000000000, 1.002500000 | 1.247500000, 1.250000000 |
  | step 1, second half step | 1.000000000, 1.004975000 | 1.245025000, 1.250000000 |
  | step 2, first half step | 1.000000000, 1.007425250 | 1.242574750, 1.250000000 |
  | step 2, second half step | 1.000000000, 1.009850998 | 1.240149002, 1.250000000 |

- **Particles** (weight `1e6`, speed `2e7 m/s`, one campaign seed, keys
  unique across both cells). Positions `s/L` at the ends of the four half
  steps:

  | Particle | Key | Pitch | Start | Positions | Role |
  |---|---|---|---|---|---|
  | M | 1 | 0.4 | 0.70 | 0.90, 1.10, 1.30, 1.50 | crosses the shared cap in the second half step of step 1 |
  | M2 | 4 | 0.4 | 0.90 | 1.10, 1.30, 1.50, 1.70 | crosses in the first half step of step 1 |
  | RA | 2 | 0.2 | 0.20 | 0.30, 0.40, 0.50, 0.60 | stays in A |
  | RB | 3 | 0.2 | 1.20 | 1.30, 1.40, 1.50, 1.60 | stays in B |

  Each cell always keeps a resident. A4's `Initialize` requires a populated
  cell (engine cpp:543), and A5 defines no empty cell: a migration that
  would empty one makes the outer step InvalidInput.
- **Clocks.** Every clock is constructed (`SetFixtureClock`) with anchor
  depth `tau0 = 1` at `t = 0`. No event fires before `4 s`, so through the
  two published steps the momenta are exactly the streaming ones and the
  geometry above is frozen. The first clock to expire is RB's: its rates in
  the three collision substeps are `0.200645104`, `0.200209805` and
  `0.199783169 1/s`, so it fires at `4.992527 s`, inside the third step.
  That first-event time is a verified result, because no event precedes it
  and every rate up to it is the closed-form rate on the step's bins (SX1).
  - **After RB's event the pre-collision rates no longer hold.** The event
    moves one quantum between RB and a bin of cell B. The engine then
    re-rates B's other readers, M and M2, and re-arms RB from a new keyed
    optical depth. SX1 prints remaining depths at `6 s` of `0.512610` (M)
    and `0.478053` (M2), but it obtains them by holding the
    **pre-collision rates** through `6 s`, so they are not the engine's
    values.
  - For the four possible marks of RB's first event, the rate of M and M2
    changes from `0.08681170` to between `0.08217682` and
    `0.09144658 1/s` (`-5.34%` to `+5.34%`). If nothing else fired, their
    depths at `6 s` would lie in `[0.507940, 0.517279]` (M) and
    `[0.473383, 0.482722]` (M2).
  - RB's re-armed rate is `0.160731`–`0.253911 1/s`, so a second RB event
    before `6 s` is possible: 0.150–0.226 for a unit exponential depth. It
    would re-rate M and M2 again (SX1).
  - RA's remaining depth, `0.032636`, is unaffected, because RA reads
    cell A's bins and RB's event does not change them.
  - **Mark intervals, in the engine's order.** `DrawMark` gives each mark
    the half-open interval of cumulative rate fractions that holds the
    uniform, in the order of A4 decision D6: `(+, -h)`, `(+, +h)`,
    `(-, -h)`, `(-, +h)` as (branch, wave-frame pitch step)
    (`sep_finite_wave_a4_engine.h`:20, engine cpp:189–202). For RB's first
    event the planning intervals are `[0, 0.2991)`, `[0.2991, 0.5476)`,
    `[0.5476, 0.7915)` and `[0.7915, 1)` (SX1). The review-8 listing put
    `+h` before `-h` within each branch. Sampled in that order, a uniform of
    `0.20` would select `(+, +h)`, where the engine selects `(+, -h)`, with
    a different bin energy and deadline.
  - **Stream position.** A particle's stream is keyed by
    `(seed, key, OperatorId, event index)` (engine cpp:254–271).
    `Initialize` arms every clock at event index 0 and so consumes the
    first uniform of that stream (cpp:616). `SetFixtureClock` replaces the
    clock but keeps the saved stream state (cpp:663–679). RB's first mark is
    therefore the **second** uniform at event index 0, as A4's
    `FirstGridMark` reads it
    ([sep_finite_wave_a4_validation.cpp](../../util/sep_finite_wave_a4_validation.cpp):1476–1482).
    The event raises the index to 1 (cpp:450), and RB's next optical depth
    is the first uniform there.
  - **Frozen record, canonical seed.** For `TestSeed(default, FWE31)`, A5.9
    computes the candidate substep's sequence independently, from RB's
    first event through `6 s`. For each event it applies the keyed mark,
    updates the bin, re-rates every reader of that bin and re-arms the
    fired clock from its keyed draw. The pre-collision depths above are not
    used. With the sequence it freezes:
    - the campaign seed;
    - each particle's key, initial event index (0) and stream position (one
      uniform consumed);
    - for each event, in order: the key, the event index, the uniform used,
      the four mark intervals in engine order, the selected mark, the event
      time [s], affected bin identity and projected energies [magnetic J],
      waiting-reader keys in engine order, each reader's four mark rates
      and total [1/s], and the firing particle's corresponding rates and
      new optical depth. Compare these to the observed rows of 4.4;
    - every remaining depth at `6 s`.
  - **Margins.** If a uniform lies within the agreement bound of FWE31
    item 7 of a mark-interval boundary, or a deadline lies within it of
    another deadline or of `6 s`, the freeze stops and the fixture is
    revised. The discrete outcome would otherwise depend on roundoff.
    FWE31 item 7 compares the candidate with this record (third step,
    below).
- **Expected values at the two migration cuts.** Rates are linear in the
  bin energies here: the cells have equal volume, field and k grid, a
  streaming particle keeps its pitch, and no target is depletion-limited.
  At `W` the migrant's total rate is `6.9811344e-2 1/s` (plus branch
  `3.6929298e-2`, minus branch `3.2882045e-2`).

  | Quantity | M (cut `t^1 = 2 s`, final `Rebase` of step 1) | M2 (cut `t^0 = 0`, first `Rebase` of step 1) |
  |---|---|---|
  | `Q_source` | `6.989354870e-2 1/s`, prepared in A on its bins after the first half step | `6.981134359e-2 1/s`, A at `t = 0` |
  | `Q_dest`, on B's post-WKB bins at the cut | `8.708045623e-2 1/s` | `8.717185624e-2 1/s` |
  | residual at the cut | `tau0 - Q_source Dt = 0.860212903` | `tau0 = 1` (zero elapsed) |
  | new deadline `t_c + tau/Q_dest` | `11.878369 s` | `11.471592 s` |
  | deadline with the stale source rate | `14.307472 s` | `14.324320 s` |
  | K16 error `(Q_source - Q_dest)/Q_dest` | `-19.74%` | `-19.92%` |

  The K16 error is stated relative to the correct destination rate. It is
  not the nominal `25%` bin ratio, nor exactly `-20%`, because the donor
  step has already changed both cells' bins.
- **Face fluxes and the per-cell ledger** (2.7). In the first half step the
  signed magnetic fluxes along `+s`, each in units of **its own branch's**
  initial bin (plus bin; minus bin), are `+0.0100; -0.0100` at the lower
  cap, `+0.0100; -0.0125` at the shared face and `+0.0125; -0.0125` at the
  upper cap. The two branches are normalized by different energies
  (`W+0 = 1.663231200e-9 J`, `W-0 = 1.690048467e-9 J`), so the fluxes are
  converted to joules before they are added, and the total-wave factor 2 is
  applied once:

  | First-half-step wave receipt `2 (F_right - F_left)` | Value |
  |---|---|
  | Cell A, `-0.005 W-0` | `-8.4502423e-12 J` |
  | Cell B, `+0.005 W+0` | `+8.3161560e-12 J` |
  | Both cells, equal to the net exterior-cap receipt | `-1.3408633e-13 J` |

  The shared face cancels exactly between the two cells. The exterior caps
  do **not** cancel: their net receipt is nonzero. The draft added the two
  dimensionless numbers and reported a total of zero, which was wrong
  (independent review 6).
- **A wrong shared-face receipt.** The stored shared-face flux is
  `+1.6632312e-11 J` (plus bin) and `-2.1125606e-11 J` (minus bin). If one
  cell **omits** its receipt, that cell's residual changes by `2 |F|`:
  `3.3264624e-11 J` and `4.2251212e-11 J`. If one cell **reverses** it, the
  change is `4 |F|`: `6.6529248e-11 J` and `8.4502423e-11 J`. Planted in one
  cell only, either error also appears in the sum of the two cell
  residuals. A tube ledger computed separately from the stage's totals
  still closes, so it cannot detect it.
- **After the migration: a fork.** The published trajectory above stays
  event-free through `4 s`. Its committed image at `4 s` is a step-end
  image, on which `Force` is refused (4.3). The post-migration checks
  therefore run on a **fork** saved at `t^1 = 2 s`, after M's migration:
  - *Main copy:* stays event-free through `4 s` and supplies the positions
    and the deadlines. Its third step is the rollback test above, in which a
    collision does occur.
  - *Fork:* enters the collision substep of step 2, `[2 s, 4 s)`, and forces
    one event of M with an **explicit mark**. That verifies the target and
    the debit against cell B's bins. An explicit mark bypasses the
    mark-selection draw (`Fire` draws only for `Mark::Drawn`, engine
    cpp:414–421), so it says nothing about the random stream.
  - *Stream continuity* is checked separately on the fork: the raw keyed
    uniform of M's stream at its current event index, and the optical depth
    drawn by `ArmNext` after the forced event, equal those of a control run
    without migration at the same key and event index.
- **Third step: rollback after a staged collision.** The third outer step
  is not event-free. In its collision substep `[4 s, 6 s)` RB (key 3) fires
  at `4.992527 s`. The event changes a bin of cell B, so the engine
  re-rates B's other readers, M and M2. Only afterwards, in the second
  material half step, does M2 pass the outer cap at `s = 2 L`, which makes
  the step InvalidInput. SX1's final position, `s = 2.1 L`, is the
  streaming prediction at M2's pitch `0.4`. It holds unless M2 fires in
  the substep, which only the keyed sequence decides. The rollback
  therefore has to undo a real collision:
  - the first event's key (3) and time (`4.992527 s`) are frozen from the
    closed-form rates. Its mark is the engine's keyed draw for that key and
    event index, which the test reads from the keyed stream directly, as
    A4's FWE20 key search does;
  - from that event to `6 s`, A5.9 freezes the sequence it computes
    independently (*Clocks*, above). It applies each keyed mark, updates
    the bin, re-rates the bin's readers M, M2 and RB, re-arms the fired
    clock from its keyed draw, and records the per-event fields specified
    above and a separate vector of remaining depths at `6 s`. The
    pre-collision depths of SX1 are not used. The freeze also confirms,
    from the frozen sequence, that M2 still passes the outer cap in the
    second half step. If it does not, A5.9 stops and the fixture is
    revised;
  - the test compares the candidate's events with the frozen record under
    FWE31 item 7's agreement rules, and verifies that the candidate then
    reached the outer-cap rejection, so the rejection is not an earlier
    failure. It reads the candidate's events from the suspended image saved
    at the end of the collision substep (4.4);
  - after the rollback both cells equal their committed `4 s` images
    bitwise: the two-term wave budgets, every particle's momenta and
    position, the clocks, the event indices and stream states, the reader
    indices, the external account and the outer ledger.

  The draft described this step as event-free, which was wrong
  (independent review 7).

**Focused test on fixed cell images.** The unchanged-destination case
cannot be produced by the donor step, which always changes the destination.
It is therefore a separate test of `MigrateParticle` and `Rebase` alone, on
two valid cell images A and B with B's bins `1.25` times A's and no outer
operator:
- move one particle from A to B, then call `Rebase` on both cells with
  their own stored backgrounds and unchanged momenta, so every compared bit
  is equal;
- both cells must take the full path (arrival mark, departure count), and
  both reader indices must be rebuilt: the key is absent from A's and
  present in B's;
- the arrived particle's rates must equal the closed-form rates on B's
  bins, `1.25` times its source rates. The assertion is on the actual
  destination rates, because a cleared cache could also leave zero rates.

## 6. Tasks

Start conditions (decision D9):
- **After the user accepts this plan**, and while A4 is still open, only the
  reference-only work may start: A5.1 (R), A5.7 (trees, closed-form rates,
  simulator) and the simulator pilot. They link no engine code.
- **After the A4 exit gate closes**, every other task. A4 closure is
  mandatory for all engine-dependent work.
- Three kinds of frozen evidence are kept apart: the pilot report (A5.7),
  the routine reference freeze (A5.9) and the qualification receipt of each
  Extended test (section 7). The first scored engine run of any fixture
  requires the reviewed hash of that fixture's frozen reference.

| Task | Work | Done when |
|---|---|---|
| A5.1 | **Reference module R** in test sources (`util/sep_finite_wave_a5_reference.h/.cpp`), linking no RC, kernel, engine, WKB or mover code. It provides the one-branch and two-branch FV of sections 2.1–2.2 with exact measures and resistances, an explicit embedded Runge–Kutta integrator in long double with error control, the invariants I1–I6, the quadrature 3.1, the direct `d^3p` cell integral and the Richardson estimates. | FWE24 |
| A5.2 | **Lattice mean-field assembler** from production rates. At every node, call A3 `PrepareSupport` and `PrepareMultiBinStep` ([sep_finite_wave_jump.h](../../util/sep_finite_wave_jump.h):246, 274) for a featherweight particle at two bin energies. Check linearity in `W`, extract the rates per unit energy at interior and edge nodes, and integrate the multi-bin extension of A4 equation 3.2 with the A5.1 integrator. | FWE25 |
| A5.3 | **Engine `Rebase`** (section 4.3) in `sep_finite_wave_a4_engine.h/.cpp`: the exact no-op path, the validity interval, budget reseeding, clock re-anchoring, latch persistence, InvalidInput on a stop crossing, the A4-ledger hand-over and re-baseline, the discard receipts of reseeded budgets (2.7), and bitwise rollback. The half-open `AdvanceBefore` (4.3), which the driver calls instead of `Advance`. `Advance` is unchanged, and both refuse a cutoff beyond the validity interval. FWE01–FWE23 must stay byte-identical. | Unit checks in FWE27 and FWE31; FWE01–FWE23 comparator |
| A5.4 | **Material-map adapter** (decision D7), test code. It calls the core step `AdvanceFocusedTransportDmumu` directly, once per material half step, with a zero provider of its own and a `FocusedTransportBackground` frozen at the call midpoint, with `equationMode = FullGyrotropic` set explicitly (4.2). It converts between `(p, mu)` and `(p_par, p_perp)`, returns the displacement for X1, and checks that no random number is consumed. No production function is added. The native mover's controller, background adapter and cooling flag are not exercised (4.2). If FWE29's map identities show the zero-scattering path is inadequate, a production change is proposed separately, with its own analysis. | FWE29 map identities |
| A5.5 | **Driver** (`util/sep_finite_wave_a5_chronology.h/.cpp`): analytic interval providers for P, X and S; adapters to `PrepareSpectralWork`, `PrepareInterval`, `CaptureInitialReservoir`, `BeginExternalAccount`, `PrepareEvolutionCandidate` and `PrepareAffineInterval`; one declared WKB call per fixture (2.5); the snapshot chain, budget projection (a read) and account rebinding of 4.4; the outer step with its transaction and the half-open collision substep; the ledger 2.4 with the discard receipts and migration receipts `E_out - E_in` of 2.7 and the bounds of 3.6, including `B_WKB` evaluated per operation from public operands, with the declared libm allowance `a_lib` for the `theta = 0` escape term; global particle-key uniqueness across cells (4.5). | FWE27–FWE31 |
| A5.6 | **Migration** (section 4.5), only if D6 includes it: `MigrateParticle` with explicit invalidation of the source-prepared rates, targets, read-bin lists and reader entries, the arrival mark and the departure count that force both cells' full `Rebase` path | FWE31 |
| A5.7 | **Independent chronology references** in test sources, linking no engine, kernel, RC, WKB or mover code: the G4, G4-2 and G4-D tree builders with their own Lorentz maps (sections 3.5, 5.6); a closed-form rate evaluator (A2 moment-matched rates, A3 one-sided edge rules), the reference of FWE27 item 3 and FWE31 item 7; and a particle-level reference simulator of the split chronology for F2 and P1. The simulator implements the A3 edge rules, A4's depletion rule (depletion is reachable, 3.3) and the declared step rule of A5.4, and keeps per-particle rates per unit bin energy so that an event costs `O(log N)`, which makes ensembles 16 times the engine's affordable. **Checked fallback:** a cached rate is valid only while its target geometry is fixed, and A4 shortens a draining target to the depletion root when the move would overdraw the bin (5.6, G4-D). Each bin therefore keeps the largest draining-move cost `max abs(a) h` of its readers in a heap (`O(log N)` per update). While the bin's energy is not above that cost with a relative margin of `2^-40`, every reader's rates come from the closed-form evaluator on the actual geometry, the A3 root rule included, and not from the cache. The simulator counts these fallback preparations and records them with every ensemble. It is the scoring reference of FWE26 and FWE30 and the source of their pilots. It is first validated against the exact G4, G4-2 and G4-D laws: 65,536 keyed paths each, six binomial SE per class (5.6). **Material-map modes are explicit:** on the tree fixtures G4, G4-2 and G4-D the simulator uses the closed-form material map, as the trees and FWE27's driver do; on P1 it uses the declared midpoint step rule of A5.4. On G4-D its fallback count must be nonzero, and with the fallback disabled (the cached-rate mutant) it must fail G4-D's class checks (planning `16.2` and `16.5` SE). A deterministic check accompanies it: approaching depletion from positive energy, at a draining distance of `1e-6 h`, the closed-form evaluator and the simulator reproduce the limits `d abs(a) (2/h + beta)` (upward drain) and `d abs(a) (2/h - beta)` (downward drain) within `2e-6` relative on each branch, and at exactly zero bin energy every rate of that branch is exactly `0` (5.6). For F2 it is also qualified against R (section 3.3). **The pilot runs before FWE26 and FWE30 are accepted** (decision D9). | FWE26–FWE28, FWE30; pilot report |
| A5.8 | Control modes K8–K16 (section 4.6) | FWE27–FWE31 |
| A5.9 | **Freeze**, with a committed derivation script (`freeze_a5_continuum_chronology.py`), before the first engine run. It fixes every section 5 value from the stored canonical doubles; a manifest of every scored statistic, with the unrounded tree sums `E[Y]` and `E[Y^2]` of FWE27's truncated moments in one stated normalization (J and J^2); FWE26's reference qualification (section 3.3): the simulator ensembles at `N = 16, 64, 256, 1024` and `h = 1/256` and `1/128`, with their agreement with R, the held-out-`N` remainder check (a consistency check, not a bound) and the `h` consistency check, and `A_h` with its stated basis; the simulator's validation on G4, G4-2 and G4-D, with its fallback count and the cached-rate mutant's failure on G4-D. A failed qualification blocks FWE26 and returns the plan for revision; the FWE26 and FWE30 replica counts from the accepted MDEs and the pilot's variances, with disjoint seeds; the FWE29 and FWE31 fixture values, computed independently in Python (5.8, 5.9), including L1-X's eight material half-steps with the prescribed discrete particle update and forced transfer, the spectral shifts, cap sweeps and pressure work per face with the donor density of each array, bin and face (FWE29 item 5), and X1's candidate-step event sequence with the post-event reader observations of 4.4, applying each keyed mark in the engine's order and re-rating the readers after every event, recorded with the campaign seed, the stream positions and the mark intervals, checked against a 256-bit recomputation and against the margins of 5.9; the libm allowance `a_lib` of 3.6, confirmed against a 256-bit evaluation of L1-X's escaped pieces; and the agreement tolerances between R's two implementations, from their own step-halving errors. The frozen tables carry SHA-256s, and the FWE26 and FWE30 runs check them for staleness, as A4.8 does. | Values recorded here and reviewed |
| A5.10 | Descriptors FWE24–FWE31 (decision D1), runner, `make` targets (routine and Extended), orchestrator steps, manifest (250 Routine IDs including bounded G4 coverage), and native callbacks on one and two ranks; replica sharding by global replica ID for the FWE26 and FWE30 qualification layouts, with declared partitions, coverage checks and a fixed-order merge (D12 option (a)); a nightly selection that verifies exact Routine membership within the FWE group and preserves the existing non-FWE membership, and a per-rank result digest compared bit for bit (section 7, D12) | Strict, ASan/UBSan and native PASS, with the required catalog and evidence checks |
| A5.11 | **Predecessor comparator**, an A5 mode of `test/compare_fwe_predecessors.py`. FWE01–FWE23 must be byte-identical to a durable baseline regenerated from the clean A4-closure revision, with frozen baseline and candidate membership tables and the negative self-tests of A4.6 extended to the A4 IDs. | Comparator self-tests pass |
| A5.12 | **Mutation probe**: K8–K16 as code mutations, plus the reference and driver mutants of section 8. Then documentation: this plan, TURBULENCE_MODEL.md, test/README.md, STATUS.md. | The named assertion of every mutant's declared detector FAILs, with no ERROR (section 8) |

A5.5 implements the event observer of 4.4 for the X1 diagnostic.
A5.7 derives the independent reader keys, rates and clock residuals.
A5.9 freezes the discrete L1-X replay and canonical X1 sequence before
the respective scored runs. FWE31 exercises the observer on a multi-event
path as well: pass effective seed 64 directly to the fixture as a bounded
companion case under item 7. This is a fixture input; an explicit CLI
campaign seed is transformed by `TestSeed`. Require two ordered RB rows
and a separate terminal-depth record. The runner-selected seed retains
its own independent comparison.

## 7. Test specifications

Group, registry, seeds, statistics and artifacts follow parent plan section 2.
The IDs are provisional (decision D1). Every acceptance value below is
derived before any engine run. A5.9 freezes the numbers. None is tuned on a
result.

Common semantics, unless a test states otherwise:
- **PASS:** every assertion holds.
- **FAIL:** a physics, identity or statistical assertion is violated, or a
  negative control passes the criterion meant to reject it.
- **ERROR:** fixture setup, frozen-table staleness, an allocation or I/O
  failure, a reference quadrature or integrator that misses its own error
  target, or an unmet precondition.
- **SKIP:** never in the routine tier, where a SKIP is an ERROR for the
  reader. An Extended test invoked without its declared frozen reference
  directory reports **ERROR**, as A4's FWE22 does
  (`sep_finite_wave_a4_validation.cpp`, `W1AssetError`). The nightly omits
  the full FWE26, FWE27 and FWE30 qualification cases under the execution
  contract below.
- **Inputs:** no external data. All inputs are the declared SI fixture
  constants.
- **Frame and time:** every test works in the plasma frame of its cell, with
  wave-frame pitches per branch and plasma-frame time in seconds. Outer
  steps are cut at plasma-frame times `t^n`.
- **Statistical confidence:** each six-standard-error check has a false-FAIL
  probability near `2e-9` under normal tails (parent plan section 2).
  Binomial class checks use the exact binomial tail of each class instead
  (S6, S6P), which is larger for small classes. Each statistical test lists
  its number of checks. The sum of the per-check tails is a Bonferroni
  upper bound on the family-wise rate, not the rate itself. Seeds are fixed
  keys, so a run repeats exactly.
- **Power:** a statistical test that compares two ensembles declares a
  minimum detectable effect per observable and sizes its ensembles so that
  an effect of that size fails the six-SE check with probability `>= 0.99`
  (decision D10).

**Execution contract for the nightly gate and qualification jobs (D12).**
The owner approved the FWE27 placement amendment on 7 December 2026.
Full FWE27 took 22.37 minutes for the measured sequential one- and two-rank
layouts with controls, above A5's then-current 15-minute allowance for all
nightly additions. Move the full FWE27 acceptance matrix and its full-run controls
to the weekly long routine. Preserve the FWE27 ID and science criteria.
This amends the FWE27 placement in the historical D1 and D12 decisions.
[Measurement](../../STATUS.md#two-track-model-qualification-4-december-2026)

**8 December 2026 owner decision.** Remove the 15-minute incremental
wall-clock allowance and the loaded-night timing comparison from A5
qualification. Defer execution-time measurement and optimization as
follow-up work after acceptance of the A5 physics. Keep the approved
nightly and weekly test placement, exact catalog and required layouts,
full replica counts, frozen criteria and build provenance. The existing
runner cutoffs still govern scheduled execution. Qualification requires
completed evidence at the original power.

- **Nightly gate.** Run FWE24, FWE25, FWE28, FWE29 and FWE31 in every
  srcSEP nightly layout. Freeze and register a bounded deterministic
  G4/G4-2 check through the normal FWE27 chronology. Keep independent
  rate and shared-bin re-rate readbacks and named denominator and
  stale-reader controls. Verify bounded coverage in the required native
  layouts. Give it a distinct result key and exact expected membership.
  The full FWE27 ID remains the weekly statistical verdict. The bounded
  F2 and P1 regressions run inside them as deterministic items, with no
  statistical verdict and no new ID:
  - FWE31 replays F2 with 64 particles (items 1–6);
  - FWE29 item 1 also closes identity 2.4 per step on P1 with 64 particles
    over `K = 2` steps;
  - FWE31 item 1 also replays P1 byte for byte.

  A bounded statistical verdict at reduced power would be ERROR under D11,
  so none is added.
- **Execution-time follow-up.** After A5 physics acceptance, compare
  loaded nightly runs with matching configurations and resources. Record
  aggregate and per-step costs for the scheduled source and linked
  coverage, including FWE24 on its actual reference meshes and the
  bounded G4 check. Use the measurements to identify optimization work.
  Apply the configured `sep` runner cutoff when scheduling tests.
- **Nightly selection.** The nightly excludes FWE26, full FWE27 and FWE30
  after the approved catalog and runner update. Its
  existing membership is otherwise preserved: `run_tests.py --all`
  deliberately runs the other Extended cases too, for example the legacy
  IV06 linked callback (run_tests.py:1021–1023;
  component_tests.cpp:1211–1214). Replacing `--all` by `--routine` would drop that coverage. The A4
  commit `88df521` added `--exclude ID`, which refuses a Routine ID, and the
  nightly `run-tests` step passes `--exclude FWE22`. A5.10 excludes
  FWE26, FWE27 and FWE30 and adds a membership check. Change the full
  FWE27 registry tier to Extended in the same change. Register the
  bounded G4/G4-2 evidence separately and move any full FWE27 source
  sweeps and controls out of nightly. Require both sides of the placement
  to report their declared keys:
  - within the FWE group, the executed IDs are exactly the Routine FWE IDs
    of the catalog;
  - outside it, the executed IDs equal the discovered IDs, as in the
    nightly before A5.
- **Native layouts, replicated.** As in A4, every rank runs the identical
  keyed case (component_tests.cpp:1086–1088). Today the wrapper gathers
  each rank's evidence and keeps the most severe status (:1439–1444).
  A5.10 adds a per-rank result digest (verdict, metrics and the
  per-replica summary hash), compared bit for bit across ranks; a mismatch
  is FAIL. This covers the one- and two-rank layouts of the exit gate and
  any eight-rank layout the nightly runs.
- **Sharded qualification layouts (D12 option (a), accepted 2026-11-30).**
  Every qualification layout splits its ensemble by global replica ID into
  a partition declared before the run. Seeds are keyed by the global
  replica ID, not by the rank (`ReplicaSeed`), so a split changes no draw.
  - The source layouts (strict, ASan/UBSan) and the native one-rank layout
    run as concurrent single-process jobs over disjoint replica ranges,
    since MPI cannot divide a one-process run. The native two-rank layout
    runs two-rank jobs whose ranks split their range.
  - A coverage check requires every global ID exactly once, and results
    merge in fixed replica order.
  - A bounded ensemble must give bit-for-bit identical merged results, with
    the same coverage, for one, two and eight shards. The full layouts must
    agree with each other bit for bit, as A4 requires of FWE22.

  The nightly keeps the replicated execution of the previous bullet.
- **Qualification jobs.** FWE26 and FWE30 run at their approved power in
  scheduled jobs, never nightly, with one frozen build per job, in the
  layouts of section 8. A job is due:
  - after any change to **that job's qualification input manifest** (next
    bullet). The same digest decides whether a stored result is still
    valid. The draft named five source groups and pointed to A5.11, which
    is the predecessor comparator and not a source list; a change to the
    WKB transport or to the scoring code would then have left an old result
    looking current;
  - before A5 closes;
  - before a release.

  A scheduler self-test changes only a WKB input, and separately only a
  scoring input, and requires the affected job to become due and its stored
  result to become stale.

  Re-scoring the same seeds every night adds no statistical evidence.
- **Full FWE27.** Register the full G4/G4-2 statistical and deterministic
  control matrix in the weekly long routine. Require all approved source
  and native layouts, full ensemble sizes, exact case keys and frozen
  references. Bind every result to the build and source manifest.
- **Scheduler.** The existing scheduler for such jobs is the weekly long
  routine (`runners.long.json`, `MakefileTest/Table` blocks with
  `Tier=long`). On passion it starts Saturday 10:00 with a 32-h window, one
  run lane and at most 16 ranks per test. A4 runs FWE22 there (blocks
  `SEP--A4-FWE22--*`, about 8 h for four layouts). FWE30 fits one window in
  a strict or native layout (`17`–`26 h`) but not under ASan/UBSan. FWE26
  takes `37`–`56 h` per strict layout and fits no window unsharded. With
  the split of D12 option (a), the four layouts of both tests take about
  `20`–`30 h` (cost below), most of one window. At the pilot sizes the
  user accepted on 2026-11-30 they take about `22`–`33 h`, which can
  exceed one window. The user accepted that a qualification attempt then
  spans two windows under the rules below. The window is shared with
  the other long tests. Schedule against the available allocation and
  resume unfinished shards under the rules below.
- **Qualification input manifest.** Every qualification job carries a
  versioned manifest with the digests of: the collision engine and kernel;
  the physics it depends on (WKB transport, the focused-transport core,
  the material geometry and the keyed RNG); the simulator and the scoring
  and merge sources; the frozen fixture tables; and the build options of
  its layout. Every shard verifies the manifest before drawing.
- **Merge rules.** Automated merge tests must reject a missing shard, a
  duplicate shard, a shard with a stale manifest and a shard of another
  attempt. An infrastructure interruption may replay the same replica IDs
  within the attempt. A scored science failure is preserved for
  investigation and is never replayed away. The error-spending rule and
  the quantity it covers are fixed before any new independent attempt.
- **A job spread over several nights or long-routine windows** is one
  attempt only if:
  - the full replica range and its partition are frozen before the first
    shard;
  - every shard checks the executable and frozen-reference hashes;
  - no interim statistic is computed or inspected;
  - a failed shard is rerun with the same keys within the same attempt;
  - results merge in fixed replica order;
  - a new attempt uses disjoint seeds with error spending (D11).
- **Cost.** At A4's measured `4.3`–`6.4 µs` per re-preparation (5.4), one
  strict layout of FWE26 and FWE30 together takes `54`–`82 h`. ASan/UBSan
  is about three times that, and each native layout about 0.9 times it.
  The replicated four-layout gate therefore needs about `315`–`475 h`
  (10.4). D12 option (a) splits every layout 16 ways on passion, the long
  routine's limit of 16 ranks per test. That takes about `3.4`–`5.1 h`
  strict, `10`–`15 h` under ASan/UBSan and `3.1`–`4.6 h` for each native
  layout, or `20`–`30 h` for the four layouts of both tests. A cost-only
  F2 engine probe after A4 closes (disjoint seed, no observables recorded)
  measures two-branch re-preparation. It sets the execution budget, never
  the sample sizes (D9).

**FWE24 — the continuum reference R** (deterministic, routine).
- **Purpose:** R is correct and independent before anything is compared with
  it.
- **Production capability:** none; this is a reference. The runner's compile
  line proves that it links no RC, kernel, engine, WKB or mover source, as
  FWE03 does.
- **Configuration:** fixtures R1 (5.1) and F2 (5.4), with the F2 checks of
  S5I at `T` and `2T`.
- **Independent oracle:**
  - the closed-form hit probability;
  - the 40-digit Green-function exit time;
  - quadrature 3.1;
  - the direct `d^3p` integral;
  - the Python implementation of R in the planning and freeze scripts, a
    second independent implementation.
- **Units, frame and time:** SI; pitches are wave-frame per branch; times are
  plasma-frame seconds.
- **Controls:** deterministic, no randomness.
- **Procedure and acceptance:**
  1. Hit probability at `1/2` on the meshes of 5.1: relative error
     `<= 1e-13`, a roundoff allowance (planning `<= 3.1e-15` in binary64).
     The module evaluates each resistance with `log1p` in long double. A
     midpoint or arithmetic-mean conductance in place of the exact
     resistance leaves an `O(h^2)` error at the node instead of roundoff:
     `4.29e-4` and `4.11e-4` on 8 faces, `1.07e-7` and `9.75e-8` on 512
     faces (S9). A5.12 confirms this with the planted mutant of section 8.
  2. Fixed-`W` exit times on the five meshes of 5.1. Each must reproduce the
     frozen value to the A5.9 tolerance; successive orders must lie in
     `[1.985, 2.005]`, and the finest error must be `<= 4.23e-4 s`. These are
     the outward-rounded planning values.
  3. I5: a population proportional to the **independently evaluated**
     measure `integral J dzeta` (from the freeze script, not the module's
     `m`) on a two-bin mesh with reflecting ends has `|dn/dt| <= 16 eps_64`
     times its outflow
     scale (planning `0` exactly; the mutant measure `h` gives `2.18e-6`,
     S9).
  4. I1–I3 per face on 4,096 random states: residual within operand bounds.
     I4 is tested on the semidiscrete system, not on an explicit trajectory:
     - **operator structure** on every F2 mesh: every off-diagonal entry
       `>= 0` exactly, every diagonal `<= 0`, the **absolute value** of
       every column sum `<= 16 eps_64` of the largest diagonal (planning
       `<= 1.1e-16`; a one-sided bound would admit an artificial loss, and a
       planted sink of `1e-12` of a diagonal must fail this check), and
       `dW_b/dt` evaluated as `W_b` times a bounded factor;
     - **positive trajectory:** uniformization at frozen `W` to `T` on the
       two coarse F2 meshes gives no negative population (planning minimum
       exactly `0`) and agrees with the module's integrator within the
       A5.9 tolerance (planning `3.8e-16` against `expm_multiply`);
     - **zero bin:** from a state with one bin at exactly `0 J`, that bin
       stays exactly `0 J` over `2T` in the evolving integration;
     - the evolving integration's negative excursions are recorded, not
       scored. They are integrator error, already bounded by the
       integrator's own error target and the step-halving comparison:
       planning `-1.09e-18` (DOP853) at `delta = 0.003`, beyond `atol`
       (S5I).
  5. The chart measure against the direct integral: `<= 1e-12` relative
     (planning `3.65e-14`).
  6. The initial F2 rates against 3.1: successive orders in `[1.98, 2.02]`,
     and finest relative errors `<= 7.4e-6` for `d<E>/dt` and `<= 3.6e-6` for
     `d Var(E)/dt`.
  7. Wall: at `T`, the F2 chart-edge mass `<= 1e-10` and the mass outside a
     support `<= 1e-9`. At `2T`, with both bins evolving, the mass outside a
     support `<= 1e-6` (planning `3.25e-7`), and moving every support
     boundary inward by one mesh step changes `W+/W+0` and `W-/W-0` by
     `<= 1e-7` at `delta = 0.006` (planning `4.53e-8`, `3.84e-9`). That bound
     is below `0.03 A_h(2T)` and keeps the wall's share of the continuum
     value used by FWE26's qualification under about `2e-8` (5.4).
     **Domain** at `T` and `2T`: the chart-edge mass at `2T` is `<= 2e-7`
     (planning `8.02e-8`), and enlarging the half-width to `0.30` changes
     `W+/W+0` and `W-/W-0` by `<= 1e-7` at both times (planning `2.61e-8` at
     `2T`), the same `0.03 A_h(2T)` rationale.
- **Expected failure modes:**
  - the factor `1/2` of the magnetic debit omitted, so total instead of
    magnetic energy is debited (breaks I2 and I3);
  - an arithmetic-mean or midpoint conductance in place of the exact
    resistance (breaks item 1);
  - `h` in place of `h J` in the measure (breaks I5);
  - a missing factor `E` or `2 pi` in two dimensions (breaks items 5 and 6);
  - a wrong branch direction in the chart.
- **Predecessors:** none of its own, but it runs in the FWE runner, so
  FWE01–FWE23 must stay byte-identical.
- **Artifacts:** a CSV per mesh: `delta`, the quantity, R's value, the
  reference and the error.

**FWE25 — continuum limit of the one-branch shared-bin generator**
(deterministic, routine).
- **Purpose:** the jump generator's mean field, built from **production kernel
  rates**, converges to R's continuum at the derived order, both in a single
  bin and across a populated edge.
- **Production capability and entry points:** A3 `PrepareSupport` and
  `PrepareMultiBinStep`, through task A5.2.
- **Configuration:** W1-continuum (5.2) and E1-continuum (5.3), with
  `h = 1/32 ... 1/256`.
- **Independent oracle:** R's frozen continuum values, and the frozen
  closed-form lattice values from the planning and freeze scripts.
- **Units:** `omega` dimensionless; times in plasma-frame seconds.
- **Controls:** deterministic.
- **Procedure:** extract the rates per unit energy at every node from the
  kernel; integrate the lattice mean field; compare with the frozen values.
- **Acceptance:**
  1. Kernel rates per unit energy against the closed forms, within 128
     binary64 epsilons relative, at every node: the A2 FWE06 convention.
     Linearity in `W` holds to the same bound.
  2. Each mesh's observables reproduce the frozen lattice values to the A5.9
     tolerance.
  3. For each observable of tables 5.2 and 5.3, the absolute error against
     the frozen continuum is within that mesh's frozen error, rounded outward
     at the third significant digit (for example `<= 4.76e-6` for
     `omega(t1)` at `h = 1/256`). Each successive order lies within `0.01`
     of its planning value.
  4. **Negative control C1** (A3 arithmetic-mean edge): its lattice must miss
     the E1 continuum by more than 10 times the finest bound at `h = 1/256`,
     and its error must not decrease at order 2. The planning values are in
     section 5.3.
- **Expected failure modes:** a wrong edge rule, a wrong bin partition at an
  edge, a time factor in the rates (visible in `omega(t)`), an extra drift,
  a non-linear dependence on `W`.
- **Predecessors:** A3 gate (FWE10–FWE16); FWE01–FWE23 byte-identical.
- **Artifacts:** a CSV per `h`: node, rates per unit energy (kernel and
  closed form), observables at each `t_k`, and errors.

**FWE26 — two-branch finite-process agreement and consistency with the
continuum** (statistical, Extended).
- **Purpose:** A4 decision D3. The engine's finite-`N` cell, with both
  branches sharing both bins, has the law of the declared finite process at
  each `N`. It is checked against an independent simulation of that process
  at equal `N` and `h`. Separately, the simulator's `1/N` extrapolation at
  fixed `h` is consistent with R's two-branch continuum at the measured
  resolution (section 3.3). At fixed `h`, reducing the weights leaves the
  pitch-discretization error of the lattice. FWE26 therefore shows neither
  convergence to the continuum nor a bound on its remainder.
- **Production capability and entry points:** engine `Initialize` and
  `Advance` on a frozen background. No driver is needed.
- **Configuration:** fixture F2 (5.4): `h = 1/256`, `w_tot = 4e6`,
  `N1 = 64` and `N2 = 256` equal weights, horizon `2T`. Initial pitches are
  drawn from the F2 Gaussian with a keyed stream per replica.
- **Independent oracle:** the A5.7 reference simulator's frozen ensembles at
  the same `N` and `h` (scoring), qualified against R's frozen continuum
  by A5.9: the six evolving-bin targets `W+/W+0`, `W-/W-0` and
  `Delta Var(E)` at `T` and `2T`, each with its mesh errors and lattice
  allowance (5.4). This
  compares one Monte Carlo ensemble with another, a departure from parent
  decision 7.2 (decision D11).
- **Units:** energies in J, `Delta Var(E)` in J^2, ratios dimensionless,
  plasma-frame seconds.
- **Controls:** `TestSeed(default, FWE26)`. Replica `r` uses particle keys
  `r N + i` and A4's operator ID. The engine replica counts `R1` and `R2`
  follow from the accepted MDE (decision D10) and the pilot's variances;
  the simulator ensembles are 16 times larger, with disjoint seeds.
- **Observables:** the replica means of `W+/W+0` and `W-/W-0`; the change of
  the replica's sample variance of particle energies, `Delta Var(E)`; and
  `N Var(W+)` across replicas. All at `T` and `2T`. `Delta<E>` is recorded
  as a diagnostic only (3.3).
- **Acceptance:**
  1. **Law at each size.** At `N1` and `N2`, at `T` and `2T`, each engine
     mean agrees with the simulator's frozen mean within six combined
     standard errors (12 checks).
  2. **Fluctuations.** At `N1` and `N2`, at `T` and `2T`, the engine's
     `N Var(W+)` agrees with the simulator's within six combined standard
     errors, each from its own sample's fourth central moment (4 checks).
  3. **Power, recorded.** The run reports the achieved six-SE half-width of
     every check against its MDE. If a half-width exceeds `MDE/(1 + 2.326/6)`
     because the measured variance exceeds the frozen pilot value, the test
     is ERROR (under-powered), never PASS.
  4. **Reference qualified.** The A5.9 qualification of section 3.3 is
     recorded as passed, with its hash. Without it the test is ERROR, not
     PASS or FAIL.
  5. **Depletion is reported, not judged alone.** It is reachable (3.3) and
     belongs to the finite process, which the simulator also implements, so
     its effect enters the scored means and variances. The engine's and the
     simulator's depletion counts are recorded. Emptying a bin is `17.5`
     standard deviations of `W+/W+0` at `N1` by `2T` (S7), so the planning
     expectation is none; a depletion in either ensemble makes the run
     ERROR (planning assumption broken) and returns FWE26 for review,
     instead of an automatic FAIL. The depleting replica was simulated
     correctly: every draw and moment of the run is preserved, the replica
     is never replaced, and the run is never repeated until a
     zero-depletion sample appears. A repeat is a new attempt under D11.
- **Statistics:** 16 checks, a family-wise false-FAIL rate of about
  `3.2e-8` under normal tails. The accepted MDE (2026-11-30) is 20% of the mean-field
  change at `2T` for the means and 20% relative for `N Var(W+)`
  (planning `R1 = 14,122`, `R2 = 3,877`, 5.4). The A5.7 pilot sizes
  `R1 = 14,043` and `R2 = 3,928` were accepted by the user on 2026-11-30
  (section 12, user decisions).
- **Expected failure modes:** a wrong two-branch coupling of shared bins, a
  wrong orbit rebuild under many events, finite-`N` bias that differs from
  the declared process, and energy-diffusion (second-order Fermi) errors.
  FWE26 detects only defects whose effect reaches the MDE. Stale shared
  rates, a small effect when F2's bins change by about 2%, remain the job of
  A4's FWE18 and FWE20.
- **Predecessors:** A4 gate (FWE17–FWE23, including FWE22); FWE24 PASS in
  the same build; the A5.7 simulator validated on the exact G4, G4-2 and
  G4-D laws, G4-D with its depletion fallback (A5.7), and qualified against
  R (A5.9).
- **Artifacts:** per-replica summaries, the frozen-reference hash, the
  achieved half-widths, and the pilot record.
- **Cost (estimate, to be measured):** every event re-prepares every reader
  of the changed bin, which in F2 is all `N` particles, plus an `O(N)` cell
  copy, reader re-index and deadline scan (engine cpp:399, 496, 631–642). A
  replica therefore needs about `N^2 x 101` re-preparations (S7: `100.85`
  events per particle by `2T`). That is `8.7 h` in 1 µs units at the
  sizes of the accepted 20% MDE (5.4), `35.0 h` at a 10% MDE. At A4's measured cost of
  `4.3`–`6.4 µs` per re-preparation (5.4) a strict layout takes `37`–`56 h`
  (`38`–`57 h` at the accepted pilot sizes).
  The qualification's simulator ensembles take about `3.8 h` at an assumed
  one microsecond per event, which the A5.7 pilot measures. Hence Extended
  (decision D1), and the execution contract of section 7 (D12).

**FWE27 — exact law of the chronology** (statistical, routine).
- **Purpose:** the driver applies the declared chronology exactly: material
  map, compression, budget reseeding, orbit rebuild, re-rating at every cut,
  and persisted residuals, for one particle and for two particles sharing
  both bins.
- **Production capability and entry points:** driver `OuterStep`; engine
  `Rebase` and `AdvanceBefore`, the half-open call the driver makes for
  every collision substep (4.3); `PrepareSpectralWork` for the compression.
  The driver runs with the closed-form particle map, so that the tree laws
  are exact; FWE29 checks the A5.4 adapter against the same map. FWE27's
  drawn deadlines meet a cut with probability near zero, so it cannot tell
  the half-open rule from A4's closed `Advance`. FWE31 item 9, with
  constructed deadlines at the cuts, is the direct check of endpoint
  ownership.
- **Configuration:** fixtures G4 and G4-2 (5.6), each with `K = 2` and
  `K = 4`.
- **Independent oracle:** the exact G4 and G4-2 tree laws, and the A5.7
  closed-form rate evaluator for item 3.
- **Units:** J for energies; the law is over classes of event count and
  number of plus events.
- **Controls:** 65,536 keyed paths per fixture and `K`, with
  `TestSeed(default, FWE27)`. Six binomial standard errors per class with
  expected count `>= 25`; the rest, with the overflow, is pooled. A5.9
  freezes the class list, and hence the number of checks, from the exact
  law.
- **Statistics:** 90 scored checks, listed in a manifest frozen by A5.9:
  82 pooled joint-class checks (G4 has 25 per `K`, smallest expected count
  40; G4-2 has 16) and 8 truncated-moment checks (two per fixture and `K`).
  The event-count marginals are sums of scored classes and are displayed
  as diagnostics, not scored. The denominator check of item 2 is
  deterministic and adds no statistical check. Each class tail is an exact
  binomial probability. Their sums, `2.93e-7` and `2.64e-7` (G4, `K = 2`
  and `4`) and `5.47e-8` and `5.17e-8` (G4-2), are **Bonferroni upper
  bounds** on the family-wise false-FAIL rate, because the classes share
  replicas. The eight moment checks add `1.6e-8`, which is a **normal
  approximation**, not an exact tail. Together about `6.8e-7` per run
  (S6, S6P).
- **Procedure and acceptance:**
  1. The pooled `(n, n+)` classes of the manifest, each within six
     binomial standard errors. The event-count marginals are reported.
  2. **Truncated moments.** The scored statistic is `Y = W 1(n <= d)`
     (`d = 6` for G4, `4` for G4-2), for `W+` and for `W-`: a path with more
     than `d` events contributes `0`. The engine estimator sums `Y` over
     **every** replica and divides by the full replica count, never by the
     number of retained paths. It must lie within six standard errors of
     the exact `E[Y]`, with the standard error from the exact `E[Y^2]`;
     both come directly from the tree (5.6). The conditional mean
     `E[W | n <= d]` is recorded as a diagnostic only.

     **Denominator check (deterministic, not one of the 90 scored
     checks).** The estimator code is run on a constructed set of eight
     replica contributions, three of them flagged as overflow, and must
     return their sum divided by eight exactly. Dividing by the five
     retained replicas is off by the factor `8/5` and must fail. The size of
     the same error on a real law is shown by G4 at depth 2 (5.6): `119` SE.
  3. **Rate identity at every cut:** each re-rated rate equals the A5.7
     closed-form rate (A2 moment-matched rates, A3 one-sided rules at edges)
     on the mapped momenta, the new background and the reseeded bins, to 128
     binary64 epsilons relative (the A2 FWE06 convention). The parent plan's
     independence rule (section 2) forbids preparing this reference with the
     production A3 kernel. This is the deterministic detector of K8 and K15:
     at the cuts of G4 with `K = 4`, K8 changes the total rate by `1.54e-1`
     and K15 by `1.43e-4` relative (S9).
  4. **Compression identity:** every bin after `M(Dt/2)` equals the exact
     `e^(-H Dt/2)` factor within `PrepareSpectralWork`'s rounding. The
     mutant `e^(-theta)` misses it by `4.88e-2` (`K = 2`) and `2.47e-2`
     (`K = 4`) relative (S9).
  5. **Controls:** K8, K10 and K14 must fail item 1.
     - G4: K8's planning deviation is `30.5` SE at `K = 2` and `23.6` SE at
       `K = 4`. For K10 and K14 the `n = 0` class alone deviates by
       `20.1` and `33.0` SE at `K = 2`, and `10.2` and `16.9` SE at `K = 4` (S6).
     - G4-2: K8 `31.2` and `24.1` SE, K10 `20.1` and `10.2` SE, K14 `33.8`
       and `17.3` SE at `K = 2` and `4` (S6P).
- **Expected failure modes:** a missing re-rating at a cut, a non-firing
  particle not re-rated after another particle's event or at a cut (G4-2), a
  collision background not at the midpoint, a stale `v_A` in an orbit, a
  missing compression, budgets not reseeded.
- **Predecessors:** A4 gate; FWE24.
- **Artifacts:** a class-table CSV per `K` with exact, observed and SE
  columns.

**FWE28 — outer-splitting convergence** (deterministic, routine).
- **Purpose:** the declared chronology converges at the derived order:
  order 2 with exact substeps, order 1 with the production donor-cell stage.
  Lie and the start-frozen collision background are rejected by their
  order.
- **Production capability and entry points:**
  - the A5.2 kernel rates for the collision mean field;
  - `PrepareInterval` on a one-cell tube for the donor-cell boundary
    substep;
  - G4 references for the full chronology (decision D4).
- **Configuration:** fixture S1 (5.5), the depth-4 G4 trees and the
  depth-3 G4-2 trees (5.6).
- **Independent oracle:**
  - S1: the unsplit Radau reference and the exact relaxation map;
  - G4: the successive-difference ratio of exact tree functionals. This is a
    reference-level check of the chronology design; FWE27 checks the
    driver's wiring.
- **Units:** `omega` and probabilities dimensionless; time in plasma-frame
  seconds.
- **Controls:** deterministic.
- **Procedure and acceptance:**
  1. S1 Strang with the exact map: every `omega` and stopped-fraction order
     in `[1.99, 2.01]`, and the finest errors `<= 5.6e-7` (`omega`) and
     `<= 8.1e-7` (stopped).
  2. S1 Strang with the production donor-cell map: `omega` orders in
     `[1.00, 1.04]`, stopped-fraction orders in `[0.75, 0.98]`, and the
     finest `omega` error `<= 1.25e-3`.
  3. S1 Lie with the exact map, as control K14: `omega` orders in
     `[0.96, 1.00]`, which fails the Strang band.
  4. Donor-cell CFL: every `lambda Dt <= 1`, as reported by the stage.
  5. The G4 depth-4 orders of section 5.6 on the `K = 4, 8, 16` pair: both
     Strang functionals in `[1.97, 2.01]`. Lie (K14) and start-frozen (K10)
     must fall outside that band on the same pair (planning `0.96`–`1.14`).
  6. The G4-2 depth-3 orders of section 5.6 on the same pair: both Strang
     functionals in `[1.97, 2.01]` (planning `2.0002` and `1.9970`), and K14
     and K10 outside it (planning `0.9588`–`1.0954`). This is the order of
     the declared chronology with shared bins, which FWE30 cannot resolve
     statistically (5.7).
- **Expected failure modes:** a first-order substep in a "second-order"
  chronology, a collision background frozen at the wrong time, and a
  boundary substep that uses the evolved interior as its reservoir (K12),
  which changes the limit.
- **Predecessors:** FWE25 in the same build; WKB01–WKB08 PASS
  (`srcSEP/test/run_polarized_wkb_tests.sh`).
- **Artifacts:** a CSV of errors by `M` and by scheme.

The S1 reference is stored with a second integration in the collision exposure
`s = ∫ω dt`. Diagonalizing the fixed single-bin generator gives
`p(s) = exp(Qs)p(0)` including both absorbing stops. The scalar exposure and
magnetic equations are `ds/dt = ω` and
`dω/dt = −32 d⟨ζ⟩/dt + (v_A/L)(4−ω)` when boundary transport is active.
The largest difference from the direct physical-time integration is
`8.18e−14` across the 20 refinement rows. The native S1 calculation assembles
the rates with the A3 kernel, advances the population and waves together, and
calls `PrepareInterval` on each donor stage with the captured time-zero
reservoir. The source runner checks W1/E1/C1 and WKB01–WKB08 on its own binary
before scoring S1. The same FWE28 callback runs on every native rank.
[S1 integration](derive_a5_s1_history.py) · [Independent exposure-clock review](review_a5_s1.py) ·
[Source runner](../../test/run_a5_split_tests.sh)

The one- and two-particle trees freeze the no-event probability and the
unconditional truncated wave moment at `K=4,8,16`. For these two functionals
the independently recomputed Strang orders are `2.00019, 1.99436` (G4) and
`2.00023, 1.99701` (G4-2). The Lie and frozen-start orders range from
`0.95881` to `1.13685`. FWE28 recomputes the successive-difference ratios
from the stored functionals. The source and native reports include the
per-scheme S1 observations, signed errors and the twelve tree orders.
[Tree derivation](derive_a5_split_order.py) · [Frozen functionals](a5_reference/g4-orders.json)

**FWE29 — outer ledgers with WKB work, boundary supply and spectral escape**
(deterministic, routine).
- **Purpose:** identity 2.4 closes per outer step, across every operator,
  with no double counting, and the driver's data flow (4.4) is exact.
- **Production capability and entry points:** driver; `PrepareSpectralWork`,
  `PrepareInterval`, `EvaluateBoundaryFlux`, `CaptureInitialReservoir`,
  `BeginExternalAccount`, `PrepareEvolutionCandidate` and
  `PrepareAffineInterval`; the production core step
  `AdvanceFocusedTransportDmumu` through the A5.4 adapter (D7); engine
  `Rebase`.
- **Configuration:** fixtures L1-P, L1-PI, L1-X and L1-S (5.8), with four
  outer steps each; for item 1 also P1 with 64 particles over `K = 2` steps,
  a bounded deterministic regression of the nightly gate (section 7).
- **Independent oracle:** values computed by the freeze script from closed
  forms (5.8):
  - the closed-form background evolution of 2.6;
  - the exact compression factor;
  - the discrete particle replay of 5.8 for L1-X's forced collision, and
    the closed-form particle maps for the mover error study;
  - the crossing integrals evaluated independently from the shifted
    piecewise-constant reconstruction;
  - the donor-cell boundary fluxes of a one-cell tube;
  - the reservoir identity string from the initial capture.
- **Units:** J for energy; kg m/s for momentum ledgers.
- **Controls:** deterministic. Collision events are forced (A4 section 4.10).
- **Acceptance:**
  1. Identity 2.4 per step within the summed bounds of section 3.6.
  2. The A5.4 adapter (one core call per half step, zero provider) against
     the closed-form map on L1-P, consuming no random number. The relative
     errors of `p_par` and `p_perp` reproduce the frozen values to the A5.9
     tolerance (planning `1.58e-7` and `1.22e-7` at `K = 4`), and the
     per-call error order over `K = 4, 8, 16, 32` lies within `0.01` of its
     planning values `3.010`, `3.005`, `3.003` (S9). The adapter with the
     velocity-gradient sign inverted misses by `5.127e-2` per half step, and
     one left in the struct's default `ReducedFieldAligned1D` mode moves
     `p_par` by `1.653e-2` per half step where the exact map keeps it fixed.
     The same check runs on L1-X, the strain path, with `bb:grad U` frozen at
     the call midpoint: planning `p_par` and `p_perp` errors `2.47e-6` and
     `3.30e-7` at `K = 4`, `p_par` orders `2.985`, `2.993`, `2.996` over
     `K = 4 ... 32`; the strain sign inverted misses `p_par` by `5.611e-2`
     and the default reduced mode by `2.768e-2` (S9).
     The linked and standalone scorers retain the reviewed first-half errors
     and the three reviewed local orders. For the additional per-component
     comparisons at every resolution, evaluate the same discrete midpoint
     equations with 60- and 80-decimal-digit arithmetic. At `K = 16` the
     historical binary64 reference accumulated the small changes into
     `ln(p) ≈ −45`, rounding the parallel relative error to
     `3.92287673456e−8`. An independent 90-digit evaluation gives
     `3.92287751307e−8`. The component comparison retains its original
     64-unit-roundoff allowance on normalized momentum.
  3. After each cut the check depends on the `Rebase` path, which the
     driver records:
     - **full reseed:** the engine's stored bins equal the WKB stage's
       output bitwise, with `B_lo = e_B = 0`. The discard receipt booked
       equals, exactly, the tails `B_hi + B_lo - ProjectBudget(B)` of the
       replaced budgets, recomputed from the saved pre-cut budgets;
     - **no-op:** the budgets are bitwise unchanged, a nonzero `B_lo` and
       `e_B` included, and the booked receipt is exactly `0 J`. The first
       half step of L1-S is such a cut: the bin still equals its reservoir,
       so the boundary stage returns it unchanged. To make this a real
       test, L1-S starts from a constructed budget `(W_res, B_lo)` with a
       nonzero `B_lo` below half an ulp of `W_res`. Its projection is
       `W_res`, so the cut is still a no-op, and a path that zeroes the
       limb fails.

     The post-collision projection books nothing on either path (2.7). K11 must fail: its stale budgets differ by `2.469e-2` relative
     on L1-P at `K = 4` (S9).
  4. The reservoir identity is unchanged at every step and after a restart.
     K12, implemented as in 4.6, must fail: on L1-S its reservoir differs by
     `+5.876e-2` relative (S9).
  5. **Pressure work.** The `U P_w` flux appears only in the mechanical
     receipt: `totalBackgroundMechanicalReceiptJ` equals the compression
     receipt minus `pressureWorkBoundaryOutJ` (cpp:505), and identity 2.4
     closes with the compression receipt alone.
     - *L1-PI.* K13 must fail: it adds `5.127e-2` of the stored magnetic
       energy per half step at `K = 4` (S9).
     - *L1-X, face by face, at every half step and for each polarization
       array.* A5.9's independent values use the declared outward sweeps
       (5.8) and the frozen donor magnetic density of each array, bin and
       face: the captured reservoir on an incoming characteristic, the
       interior bin on an outgoing one, and the cell's interior density on
       the side walls
       ([sep_polarized_wkb_transport.cpp](../../util/sep_polarized_wkb_transport.cpp):171–180,
       484–488). The stage's ledger holds only the side-wall term and the
       all-face total (`lateralPressureWorkOutJ` and
       `pressureWorkBoundaryOutJ`,
       [sep_polarized_wkb_transport.h](../../util/sep_polarized_wkb_transport.h):137–138).
       The checks are therefore, in order:
       - the side walls: `lateralPressureWorkOutJ`;
       - each cap: the `outwardPressureWorkJ` that `EvaluateBoundaryFlux`
         returns when called with the inputs the stage passes for that cap
         (its captured reservoir, the end cell's interior densities and the
         cap's `FaceInterval`, cpp:399–401);
       - the stage's cap sum, `pressureWorkBoundaryOutJ -
         lateralPressureWorkOutJ`, against the independent lower-cap plus
         upper-cap value;
       - the total `pressureWorkBoundaryOutJ` and the mechanical receipt,
         which here is `-pressureWorkBoundaryOutJ`, because `theta = 0`
         books zero compression work (cpp:245).

       Each agrees within the stage's rounding, a bound A5.9 freezes from
       the operands. The faces are scored separately because in the first
       half step, where the interior equals the reservoir, the three terms
       are `-9.154220e-11`, `+1.830844e-10` and `-9.154220e-11 J` and sum to
       zero (SL1X). A check of the total alone would miss a lost face offset
       by an error on another.
     - *Controls that must fail* (section 8). The lower cap's pressure term
       reversed inside `EvaluateBoundaryFlux` fails the lower-cap assertion
       (`+1.830844e-10 J` in the first half step). The upper cap's term
       omitted from the stage's accumulation fails the cap-sum assertion
       (`-1.830844e-10 J`) while both per-cap assertions pass, which places
       the defect in the stage (SL1X).
  6. The collision substep's background **values** `B`, `V` and `v_A`
     equal the closed-form values at `t^n + Dt/2` to rounding, and its epoch
     label equals `t^n + Dt/2`. K10 must fail: its values differ by
     `5.127e-2`, `4.877e-2` and `2.532e-2` relative at `K = 4` (S9). A label
     check alone would be trivial.
  7. The external account's exact limbs equal the sum of the accepted
     increments, as WKB08 requires (L1-X).
  8. Momentum ledgers are recorded, with no closure claimed across material
     steps.
  9. **Compression factor** on L1-P: every bin after each half step equals
     `e^(-H Dt/2)` times its value before, within the stage's rounding. The
     mutant `e^(-theta)` must fail: `2.469e-2` relative at `K = 4` (S9).
     Identity 2.4 cannot detect it, because the stage computes its work from
     the bins it produced (cpp:245).
  10. **WKB residual within an independent bound:** for every WKB call the
      recorded `energyRoundoffResidualJ` lies within `B_WKB` (3.6), and the
      driver's own recomputation of the WKB identity closes within `B_WKB`.
      L1-X exercises the `theta = 0` term, where the stage records zero work
      and its remap and escape arithmetic stay in the identity.
  11. **Snapshot chain:** after each collision substep the account's
      `lastSnapshotIdentity` equals the identity of `S_b`, its values are
      bitwise unchanged, `S_b`'s operation ledger links `S_a` to `S_b`, and
      the second WKB call accepts the chain (cpp:276). On L1-P the stage's
      spectral outgoing terms are exactly `0 J`.
  12. **A4 ledger per substep:** the ledger handed over by `Rebase`
      satisfies A4 identities 2.5 and 2.6 at the substep's `u`, and the
      re-baselined ledger is exactly zero.
  13. **One WKB call, in production order:** on L1-PI and L1-X, where
      spatial transport and compression or k shift are both nonzero, the
      bins after each half step equal the freeze script's composition
      "donor-cell transport, then spectral work" within the stage's rounding.
      Spectral work before transport misses by `1.77e-4 W0` on L1-PI at
      `K = 4`, and calling both entry points compresses twice, `2.469e-2`
      relative (S9).
- **Expected failure modes:** stale budgets, a recaptured reservoir,
  double-counted pressure work, a cap's or the side walls' pressure work
  lost, reversed or taken from the wrong face, a wrong compression factor, a missing factor
  2 between magnetic and total wave energy, spectral escape not booked, wrong
  background values or epochs, a broken snapshot chain, a WKB residual
  outside its independent bound.
- **Predecessors:** FWE27; WKB01–WKB08; MTG01–MTG06.
- **Artifacts:** a per-step ledger CSV with every term and its bound.

**FWE30 — material chronology at scale** (statistical, Extended).
- **Purpose:** with many particles sharing bins under fixture P, the engine
  and driver have the law of the declared split chronology at fixed `K`.
  The draft's purpose, convergence in `Dt` at order 2 measured at scale, is
  infeasible (5.7): even the optimistic linear-limit estimate needs at least
  `44 h` of engine time for the coarsest pair of differences and `293 h` for
  the next. The order of the declared chronology is
  verified deterministically instead, on exact trees with one and two
  particles (FWE28 items 5 and 6).
- **Production capability and entry points:** driver, engine, the A5.4
  adapter (D7), `PrepareSpectralWork`.
- **Configuration:** fixture P1 (5.7) at `K = 2`, `N = 64`.
- **Independent oracle:** the A5.7 simulator's frozen ensemble at the same
  `N`, `h`, `K`, initial law and declared step rule, validated on the exact
  G4, G4-2 and G4-D laws (A5.7). This compares one Monte Carlo ensemble with another
  (decision D11).
- **Controls:** `TestSeed(default, FWE30)`, disjoint simulator seeds,
  simulator ensembles 16 times the engine's. **Sizing basis:** the engine
  replica count makes K10's pilot effect at `K = 2` at least ten combined SE
  for both observables (planning `9.74e4` replicas, 5.7; the pilot's
  `130,442`, bound by `W-/W-0`, accepted by the user on 2026-11-30). An effect of that
  size then passes the check with probability below `3.2e-5`. The pilot's
  K10 effect is itself an estimate, and its **sign is predicted**: K10
  raises `W+/W+0(T)` and lowers `W-/W-0(T)` (planning `+9.13e-4` and
  `-8.14e-4`, 5.7). The pilot rule is frozen before the pilot, by the batch
  method of 3.3 (8,192 paired replicas in 32 batches):
  - the paired difference is `K10 - correct`, with common random numbers;
  - the expected signs are `s+ = +1` and `s- = -1`;
  - for each branch, `L = s x mean(difference) - 2.453 SE` over the 32
    batch estimates;
  - both `L+` and `L-` must be positive. Otherwise the pilot has not
    established the proposed power; FWE30 is not accepted and returns for
    review, and the threshold is not changed;
  - each branch is sized from its own `L`, and the same frozen `L` is used
    in the achieved-power check below.

  A rule on the magnitude alone, `abs(mean) - 2.453 SE`, would accept a
  large effect of the wrong sign, and with no effect at all either tail
  could clear it, about 2% of the time (independent review 7).
- **Acceptance:**
  1. **Law at fixed `K`.** The engine means of `W+/W+0(T)` and
     `W-/W-0(T)` agree with the simulator's within six combined SE
     (2 checks).
  2. **Power, recorded.** For each branch the achieved combined SE is at
     most a tenth of that branch's frozen lower limit, `SE_comb <= L/10`.
     Otherwise the test is ERROR (under-powered), never PASS. The scoring
     threshold of item 1 stays six combined SE.
  3. The mean particle energy is recorded, not scored (5.7).
- **Statistics:** 2 checks, a family-wise false-FAIL rate of about `4e-9`.
  The controls K10 and K14 are detected by FWE27 (exact laws of G4 and G4-2)
  and need no engine runs here.
- **Expected failure modes:** re-rating missed at scale, a material map or
  compression applied at the wrong time, orbit-rebuild errors over many
  cuts, adapter errors at scale.
- **Predecessors:** FWE27–FWE29; A4 gate; the accepted A5.7 pilot.
- **Artifacts:** per-replica summaries, the achieved SE, and the pilot
  record.
- **Cost (estimate, to be measured):** about `4.0 h` in 1 µs units (5.7),
  `17`–`26 h` per strict layout at A4's measured `4.3`–`6.4 µs` (5.4), and
  `23`–`35 h` at the accepted pilot size. It never runs in the nightly
  (D12).

**FWE31 — chronology reproducibility, transactions and migration**
(deterministic, routine).
- **Purpose:** the outer chronology is replayable, restartable and atomic.
- **Production capability and entry points:** driver, engine `Rebase`, and
  migration (if D6).
- **Configuration:** G4 with `K = 4`, F2 with 64 particles over a few outer
  steps, P1 with 64 particles over `K = 2` steps (item 1, a bounded
  regression of the nightly gate, section 7), the X1 forced migration (if
  D6), an identity-operator run, and fixture S with constructed deadlines at
  the cuts (item 9).
- **Oracle:** byte identity with uninterrupted runs and with an A4 run of the
  same cut schedule; the A4 rollback table; the A5.7 closed-form rates for
  re-rating checks (the parent plan's independence rule, section 2, forbids
  production A3 rates as the reference); for X1's third step, the A5.9
  record at the canonical seed and the A5.7 run-time sequence at any seed
  (item 7).
- **Controls:** deterministic, with fixed keys. The keys for the K9
  detection are found by searching the keyed stream, as in A4's FWE20. A
  non-default `--seed` is handled as item 7 states.
- **Acceptance:**
  1. **Replay:** a fixed seed gives byte-identical paths and ledgers.
  2. **Cuts:** a save and restore reproduces the uninterrupted path byte
     for byte, for both kinds of saved state (4.4):
     - the committed image at every outer boundary;
     - a suspended collision substep, restored into a fresh driver that
       then completes the step;
     - the same suspended image, restored and then given a forced typed
       failure in the second material half step. The driver must return the
       original pre-step image bitwise.
  3. **Persisted residual:** across a cut, each particle's residual equals
     `tau_anchor - Q_old (t_c - t_anchor)` exactly as defined, and its next
     event time is reproduced. K9 (redraw) must fail.
  4. **Permutation:** reversing the particle input order gives identical
     per-particle paths.
  5. **Identity operators:** a driver run whose material and WKB operators
     are identities takes the no-op `Rebase` path at every cut (4.3). Its
     event times, marks, particle states, budgets, clocks and streams equal,
     byte for byte, those of an A4 engine run that calls `Advance` with the
     same cut times. The A4 run's ledger is cumulative while the driver's is
     handed over per substep (4.3 step 5), so the ledgers are compared as
     sums within the A4 operand bound, not bitwise. Every no-op cut books a
     discard receipt of exactly `0 J` while the budgets keep their tails
     (2.7). The driver's half-open `AdvanceBefore` and A4's closed
     `Advance` agree here because no deadline of this run equals a cut
     time, which the run checks and reports as ERROR otherwise (4.3); item 9
     covers that case. A second run changes one
     mapped momentum by one ulp at one cut: it must take the full path
     (reseed, rebuild, re-rate), which shows that the no-op test is exact and
     not tolerance-based.
  6. **Transaction:** a constructed weak mark at a `Rebase` re-rating
     returns Unresolved and names the key. A material map that carries a
     pitch across a declared stop returns InvalidInput. A background with a
     numerically unchanged spectrum but a different authority, or with an
     empty provenance, returns InvalidInput on what would otherwise be the
     no-op path (4.3 step 0). In both cases the
     whole outer step is rolled back bitwise (every row of A4's table, plus
     the background, the WKB candidate, the external account and the outer
     ledger), and the run stops.
  7. **Migration (if D6), fixture X1 (5.9).** The end-to-end run uses the
     frozen geometry, fluxes and cut times of 5.9:
     - **At the migration** of M and of M2, before any preparation is
       invalidated: the key, stream state, event index, stop latches and
       residual optical depth equal their frozen values. M's residual is
       `tau0 - Q_source Dt` (nonzero elapsed time), M2's is `tau0`.
     - **After the destination `Rebase`:** each rate equals the A5.7
       closed-form rate on the **post-WKB destination bins at the cut**, to
       128 binary64 epsilons, and the deadline equals `t_c + tau/Q_dest`,
       checked independently of the residual. Planning: `11.878369 s` for M
       against `14.307472 s` with a stale source rate.
     - **Destination debit, on a fork** saved at `t^1` (5.9): inside the
       collision substep of step 2, one event of M forced with an explicit
       mark debits cell B's bin and reaches the frozen target. The main
       copy stays event-free through `4 s` and supplies the deadlines.
     - **Stream continuity, on the same fork:** M's raw keyed uniform at
       its current event index, and the optical depth drawn after the
       forced event, equal those of a control run without migration at the
       same key and event index. A forced mark alone does not test the
       stream, because it bypasses the mark-selection draw.
     - **Per-cell energy ledger:** each cell's identity 2.4 closes on its
       own, with its migration receipt `E_out - E_in` and its face receipt
       `2 (F_right - F_left)` in joules (2.7). In the first half step the
       frozen receipts are `-8.4502423e-12 J` (A) and `+8.3161560e-12 J`
       (B). The stored shared-face flux enters the two cells with opposite
       signs and cancels exactly in their sum. That sum equals the net
       exterior-cap receipt, `-1.3408633e-13 J`, and agrees with the stage's
       tube ledger.
     - **Controls that must fail:** K16 (no re-rating) leaves M's total
       rate `19.74%` below the destination rate; a reversed migration
       receipt leaves each cell's residual at `2 (E_in - E_out)`, which the
       two-cell sum cannot detect. A shared-face receipt **omitted** in one
       cell changes that cell's residual by `2 |F|` (`3.3264624e-11 J`
       plus bin, `4.2251212e-11 J` minus bin); one **reversed** in one cell
       changes it by `4 |F|` (`6.6529248e-11 J`, `8.4502423e-11 J`). The
       other cell still closes. The sum of the two cell residuals changes by
       the same amount, so it detects these too; a tube ledger computed
       separately from the stage's totals does not.
     - **Rollback after a staged collision:** in the third outer step the
       candidate stages the event sequence of the collision substep, which
       starts with RB (key 3) at `4.992527 s` with its keyed mark, with M
       and M2 re-rated after every event. The candidate's events are read
       from the suspended image at the end of the substep (4.4) and
       compared with the independent sequence:
       - **exact:** the number and order of events, firing keys, consumed
         event indices, marks, affected bin/component and waiting-reader
         key lists;
       - **within `1e-12` relative:** each event time, the bins after each
         event, the four mark rates and totals read from the candidate
         after each firing (4.4), the newly armed depth, and each clock's
         residual at `6 s`. For an exact zero reference require zero.
         The independent values are binary64 closed forms. FWE27 item 3
         holds each re-rated rate to 128 binary64 epsilons (`2.8e-14`), and
         the substep has few events, so their accumulated roundoff is about
         `1e-13`. A5.9 confirms that its binary64 sequence agrees with a
         256-bit recomputation within a tenth of the bound. The direct
         detector of stale rates is the stored reader rate immediately
         after the event: RB's first mark changes the total rate of M and
         M2 by 4.716% to 5.339% in magnitude. Later transfers can partially
         cancel in a clock's integrated hazard. For effective campaign
         seed 64, RB fires at `4.992526962` and `5.320020353 s`; its second
         mark restores M's original rate. M's correct terminal depth is
         `0.511091662` versus `0.512610` with the pre-collision rate,
         a difference of about 0.297% (SX1). Use the applicable seed's
         reference depth with the same agreement tolerance.

       The candidate then reaches the outer-cap rejection when M2 passes
       `s = 2 L`. The step returns InvalidInput, and both cells equal their
       committed `4 s` images bitwise: wave budgets, particle states,
       clocks, event indices and streams, reader indices, account and
       ledger (5.9). This comparison is of the engine with its own images,
       so it stays bitwise. A rollback that restores the particles but not
       the debited bin, or not RB's event index, must fail.
     - **Which independent sequence, at which seed.** `--seed` and
       `--repeat` change the campaign seed through `TestSeed` (parent plan
       section 2), and the A5.9 record (5.9) belongs to the canonical
       seed `TestSeed(default, FWE31)` only.
       - At every seed FWE31 also computes the X1 sequence at run time, with
         the A5.7 closed-form evaluator fed the production keyed uniforms
         by the rules of 5.9 (engine mark order, stream position). It scores
         the engine against that sequence by the rules above.
       - At the canonical seed the run-time sequence must also agree with
         the frozen record by the same rules. That checks the run-time
         evaluator against A5.9.
       - At any other seed the fixture's preconditions are checked on the
         run-time sequence first: RB's first event inside the third
         collision substep (it does not depend on the seed, because the
         clocks are constructed), M2 past the outer cap at the end of the
         candidate step, and the margins of 5.9. If one fails, this check is
         ERROR (precondition not met at that seed), never PASS or FAIL, and
         the rest of FWE31 runs normally. A4's FWE20 handles seeds the same
         way: it keeps its frozen keys at the default seed and searches the
         keyed stream at any other
         ([sep_finite_wave_a4_validation.cpp](../../util/sep_finite_wave_a4_validation.cpp):1484–1497).
     - **Keys:** a driver initialized with one key in both cells returns
       InvalidInput (4.5).
     - **Unchanged destination, on fixed cell images** (5.9): after
       `MigrateParticle`, both cells take the full `Rebase` path, both
       reader indices are rebuilt, and the arrived particle's rates equal
       the closed-form rates on B's bins. A no-op test that ignores the
       arrival mark must fail this assertion.
  8. **Refill of an empty bin.** In A4 an emptied bin never refills, so a
     paused reader stays paused. Here a fixture-S bin at `0 J` is refilled by
     the boundary stage, and every paused reader is re-armed from its kept
     residual at the next `Rebase`. Both rebases are tested (4.4):
     - (a) the step starts from a restored A4 state with the bin at `0 J`
       and a due-paused reader (A4 section 3.1, item 5); the first half step
       refills it, and the reader fires at `t^n` as one of the first events
       of substep `n`, in key order;
     - (b) forced events drain the bin within substep `n`; the second half
       step refills it; the final `Rebase` re-arms the reader due at
       `t^(n+1)`; it fires at `t^(n+1)` as one of the first events of
       substep `n+1`. A save and restore between the re-arming and the
       firing reproduces the path.
     In both cases the path equals the uninterrupted one byte for byte.
  9. **Half-open boundary at a cut (4.3, 4.4).** Fixture S, three outer
     steps, with constructed clocks (`SetFixtureClock`, validation-study
     only):
     - (a) one active, non-due clock whose deadline equals `t^(n+1)`
       exactly. It does not fire in substep `n`, the final `Rebase` of step
       `n` keeps it due with deadline `t^(n+1)`, and it fires at `t^(n+1)`
       as the first event of substep `n+1`, with the rates and background of
       substep `n+1`. A driver that advances with A4's closed `Advance`
       fires it in substep `n`, on substep `n`'s background, and must fail;
     - (b) two keys with equal active deadlines at `t^(n+1)` and a third,
       smaller key due at the first `Rebase` of step `n+1`. All three fire
       at `t^(n+1)` in key order, and none fires in substep `n`;
     - (c) cases (a) and (b) repeated with a save and restore of the
       step-end image at `t^(n+1)`, between the cut and the firing. The
       restored run equals the uninterrupted one byte for byte, including
       the due states, the two-term budgets and the stream positions;
     - (d) case (a) in the identity-operator configuration of item 5, where
       the final `Rebase` takes the no-op path. After `AdvanceBefore` the
       clock is due with deadline `t^(n+1)` and anchor depth `0` (4.3), and
       the no-op path keeps it so. Its due flag, deadline and anchor depth
       then equal those of case (a) after the full path; the rates differ,
       because the bins do. An `AdvanceBefore` without the due
       normalization leaves the flag false here and must fail;
     - (e) equality at the cut for a clock that is not active: a paused
       clock (zero rate) with a kept residual stays paused and not due, and
       a due-paused clock stays due-paused; neither fires;
     - (f) a `Force` and an `Advance` attempted on the step-end image
       return InvalidInput and publish no event (the guard of 4.3).
- **Expected failure modes:** a clock reset at a cut, order-dependent
  processing, a partial commit, lost residuals on migration, rates kept from
  the source cell after a migration, a key shared by two cells, an event due
  at a cut fired in the wrong substep, a reversed migration receipt.
- **Predecessors:** FWE27; A4 FWE21 and FWE23.
- **Artifacts:** the replay diff log and rollback snapshots.
- **Semantics:** violations are FAIL; setup failures are ERROR.

## 8. Exit gate of A5

The plan approval and the 2026-12-04 D3/D12 confirmations are recorded in
section 9. Complete the A4 gate before engine-dependent A5 work.
Qualify the independent references and pilots in section 6 and review
the A5.9 hashes before scoring the corresponding fixtures. Run the
required layouts and full-power Extended qualification jobs under D12.
Close only after reconciling all required reports, predecessor comparisons and named mutation
assertions in the closure record below. A stopped run leaves its row open.

The gate requires:
- FWE24, FWE25, FWE28, FWE29 and FWE31 PASS in strict and ASan/UBSan
  builds and as native callbacks on one and two ranks, through the routine
  path;
- full FWE27 PASS in the same four layouts through its weekly path, with
  the bounded G4 check passing in the nightly path;
- FWE26 and FWE30 PASS through their Extended paths (strict and ASan/UBSan
  source builds, native one and two ranks), in scheduled qualification jobs
  (section 7). Under D12 option (a), accepted on 2026-11-30, every layout
  scores the full ensemble, split by global replica ID across processes or
  ranks and merged in fixed replica order;
- FWE01–FWE23 unchanged, byte-identical;
- every A5.12 mutant detected;
- documentation updated;
- no requirement status promoted.

**Closure record.** A5 closes only on an evidence record kept with STATUS.md.
Each item names its file, hash or report path:

| Item | Evidence required |
|---|---|
| Decisions | Dated acceptance of this plan revision, including the L1-X schedule in 5.8, and the D1–D12 decision record with the D3/D12 clarifications resolved |
| Execution | For each qualification job (D12): the input manifest, the declared replica partition, the coverage check, the merge log and the one-, two- and eight-shard identity result on the bounded ensemble |
| A4 gate | The A4 closure record and its revision |
| Frozen references | The A5.9 script revision, every frozen header or table with its SHA-256, and the pilot and reference-simulator seeds |
| FWE29 forced ledger | Hash of the 5.8 discrete replay input and oracle tables; evidence of one forced mark, zero natural firings, eight half-step comparisons, both face controls and the separate exact-map accuracy check |
| FWE31 candidate rollback | Canonical independent sequence, 256-bit agreement check, ordered observed trace with immediate reader rates and a terminal depth vector, outer-cap failure source and before/after rollback comparison; record the effective seed and report paths |
| Builds and runs | For each required run: source revision, compiler and build identity, MPI layout, seed and report path |
| Verdicts | FWE24–FWE31 PASS in every required run |
| Predecessors | FWE01–FWE23 byte-identical to the durable A4-closure baseline, checked by the A5 comparator mode with its negative self-tests |
| Mutations | For each mutant below, the FAIL of its declared detector's named assertion, with no ERROR; any other assertion that also fired, recorded separately |

**Mutants and their declared detectors.** One rule holds here and in A5.12:
a mutant is closed only when the **named assertion of its declared detector
FAILs**. That is the evidence for a claim about that oracle. Detection by
another assertion is recorded separately and does not close the mutant. If
another assertion or a guard fires first and the named one cannot be
reached, the declared detector is revised in this table, with review,
before closure.

| Mutant | Declared detector (test, item, fixture) | Planning magnitude (script section) |
|---|---|---|
| K8 stale rates across a cut | FWE27 item 1 (G4, G4-2) and item 3 (closed-form rate identity) | law: `30.5`/`23.6` SE (G4), `31.2`/`24.1` SE (G4-2) at `K = 2`/`4`; total rate `1.54e-1` relative at a G4 cut, `K = 4` (S6, S6P, S9) |
| K9 clock redraw at a cut | FWE31 item 3 (G4 `K = 4`, searched keys) | a redrawn depth differs from the persisted residual with probability 1; the keys are found by search, as in A4's FWE20 |
| K10 collision background at the step start (the hybrid of 4.6) | FWE27 item 1 (G4, G4-2); FWE29 item 6, a value check (L1-P) | law: `20.1`/`10.2` SE (G4 `n = 0` class), `20.1`/`10.2` SE (G4-2); values `B`, `V`, `v_A` off by `5.127e-2`, `4.877e-2`, `2.532e-2` at `K = 4` (S6, S6P, S9) |
| K11 budgets not reseeded | FWE29 item 3 (L1-P) | stored bins off by `2.469e-2` relative at `K = 4` (S9) |
| K12 reservoir recaptured each step (relabelled copy, 4.6) | FWE29 item 4 (L1-S, image E) | identity string differs; reservoir `+5.876e-2`. The half-step supply error `+5.33e-3` of `W0` is an S9 illustration at `M = 8`; A5.9 freezes the value for FWE29's four-step interval |
| K13 pressure work counted twice | FWE29 items 1 and 5 (L1-PI only) | `5.127e-2` of the stored magnetic energy per half step at `K = 4`, against a bound of a few binary64 roundings (S9). Zero on S, P and X1, where it is not computed or `U = 0` |
| Lower cap's pressure-work term reversed in `EvaluateBoundaryFlux` | FWE29 item 5 (L1-X), lower-cap assertion | `+1.830844e-10 J` on that face in the first half step (SL1X) |
| Upper cap's pressure-work term omitted from `PrepareInterval`'s accumulation | FWE29 item 5 (L1-X), cap-sum assertion | the cap sum changes by `-1.830844e-10 J` in the first half step, while the per-cap assertions pass (SL1X) |
| K14 Lie reported as Strang | FWE27 item 1 (G4, G4-2); FWE28 items 3, 5, 6 | law: `33.0`/`16.9` SE (G4 `n = 0` class), `33.8`/`17.3` SE (G4-2); orders `0.96`–`1.14` against `[1.97, 2.01]` (S4, S6, S6P) |
| K15 orbit not rebuilt after a change of `v_A` | FWE27 item 3 (G4) | total rate `1.43e-4` relative at the first cut, `K = 4`, against 128 eps (S9) |
| K16 migration without re-rating (if D6) | FWE31 item 7 (X1), rates after the destination `Rebase` | total rate `19.74%` (M) and `19.92%` (M2) below the destination rate; deadline `14.307472 s` instead of `11.878369 s` for M (SX1) |
| Shared-face wave receipt omitted in one cell (if D6) | FWE31 item 7 (X1), per-cell energy ledger | that cell's residual changes by `2 abs(F)`: `3.3264624e-11 J` (plus bin) and `4.2251212e-11 J` (minus bin) in the first half step; the other cell closes (SX1) |
| Shared-face wave receipt reversed in one cell (if D6) | FWE31 item 7 (X1), per-cell energy ledger | that cell's residual changes by `4 abs(F)`: `6.6529248e-11 J` and `8.4502423e-11 J`; the other cell closes (SX1) |
| R: midpoint or arithmetic-mean conductance in place of the exact resistance | FWE24 item 1 (R1) | hit probability off by `4.29e-4`/`4.11e-4` on 8 faces against `1e-13` (S9) |
| R: measure `h` in place of `h J` | FWE24 item 3 (I5, E1 two-bin mesh) | `2.18e-6` of the outflow scale against `16 eps = 3.6e-15` (S9) |
| R: chart measure without the factor `E` | FWE24 item 5 (F2 cell) | off by the factor `1/E = 6.637e9 1/J` against `1e-12` relative (S9) |
| R: magnetic debit without the factor `1/2` | FWE24 item 4 (I2, I3; F2) | I2 residual equals the particle energy change, `1.15e-11 J`, against `<= 1.3e-18 J` (S5b) |
| R: a planted sink of `1e-12` of a diagonal in the two-branch generator | FWE24 item 4, absolute column-sum check | `1e-12` against the bound `16 eps_64 = 3.6e-15` of the largest diagonal; a one-sided bound would pass it |
| FWE27 energy estimator divided by the retained-path count | FWE27 item 2, deterministic denominator check (eight constructed contributions, three overflow) | the result is `8/5` of the exact value. On a real law, G4 at depth 2, the same error gives `0.998628164` instead of `0.816059804`, `119` SE (S6) |
| A3 kernel edge rate replaced by A3's C1 | FWE25 items 1 and 3 (E1) | finest error `3.381e3` and `1.539e4` times the correct lattice's (S3) |
| WKB compression factor `e^(-theta)` in place of `e^(-theta/2)` | FWE27 item 4 (G4); FWE29 item 9 (L1-P). Not identity 2.4: the stage computes its work from its own bins (cpp:245) | every bin off by `4.88e-2` (`K = 2`) and `2.47e-2` (`K = 4`) relative (S9) |
| `Rebase` without re-anchoring the clocks | FWE31 item 3 (G4 `K = 4`) | the kept depth exceeds the residual by `Q Dt = 0.500` of an `Exp(1)` depth for a particle with no event in a substep (S9) |
| `Rebase` that commits partially on failure | FWE31 item 6 (constructed weak mark, stop crossing) | bitwise difference of any rollback row; deterministic |
| `Rebase` no-op test with a tolerance instead of bitwise equality | FWE31 item 5 (one-ulp momentum change) | the full path must run for a one-ulp change; deterministic |
| Driver advancing each collision substep with A4's closed `Advance` instead of `AdvanceBefore` | FWE31 item 9 (a), (b) (fixture S, constructed deadlines) | the event due at `t^(n+1)` fires in substep `n` on substep `n`'s background; deterministic |
| `AdvanceBefore` without the due normalization at the cut | FWE31 item 9 (d) (identity operators, no-op final `Rebase`) | the step-end clock is active with deadline `nowS` and due flag false, unlike the full path; deterministic |
| Driver without the cross-cell particle-key check (if D6) | FWE31 item 7, keys across cells (X1) | a key present in both cells is accepted instead of InvalidInput; the two particles then draw the same stream; deterministic |
| `Rebase` no-op test that ignores the arrival mark and the departure count | FWE31 item 7, arrival into an unchanged destination (X1) | the arrived particle keeps rates prepared on the source bins, `20%` below the destination rates (bins `1.25` times the source's on the fixed images, 5.9) |
| Discard receipt booked at the projection (a read) instead of at the reseed | FWE31 item 5 (identity operators); FWE29 item 3 | a no-op cut books the tails `B_hi + B_lo - W` while the engine keeps them, so the booked receipt is not exactly `0 J`; deterministic |
| Migration receipt with the reversed sign `E_in - E_out` (if D6) | FWE31 item 7 (X1), per-cell identity | each cell's residual is twice its net migrated energy while the two-cell sum still closes (2.7) |
| A5.7 simulator's cached rates without the depletion fallback | A5.7 validation on G4-D (pilot report, a predecessor of FWE26 and FWE30) | largest class deviation `16.2` and `16.5` binomial SE at `K = 2` and `4`; joint depletion probabilities (`n <= 6`) roughly halved (S6D) |
| A5.4 adapter with the velocity-gradient sign inverted | FWE29 item 2 (L1-P) | `p_perp` off by `5.127e-2` per half step at `K = 4`, against a step error of `1.22e-7` (S9) |
| A5.4 adapter with the strain sign inverted | FWE29 item 2 (L1-X) | `p_par` off by `5.611e-2` per half step at `K = 4`, against a step error of `2.47e-6` (S9) |
| A5.4 adapter left in the default `ReducedFieldAligned1D` mode | FWE29 item 2 (L1-P, L1-X) | `p_par` off by `1.653e-2` (L1-P) and `2.768e-2` (L1-X) per half step at `K = 4` (S9) |
| `M` calls both WKB entry points | FWE29 items 9 and 13 (L1-P, L1-PI) | bins compressed twice, `2.469e-2` relative at `K = 4` (S9) |
| WKB spectral work before spatial transport | FWE29 item 13 (L1-PI) | `1.77e-4 W0` per half step at `K = 4` (S9) |

The draft's mutant "material helper with a sign error in the strain term"
is replaced by the adapter mutant above: decision D7 adds no helper.
K12 needs the relabelled copy of 4.6, because the production
`CaptureInitialReservoir` returns an Error for an evolved snapshot
(cpp:147), which would be an ERROR. K10's FWE29 detector is a value check;
an epoch-label check alone would detect only a mislabelled background.

The gate verifies, at controlled level:
- the continuum limit of the constrained jump approximation on one branch;
- on two branches, agreement of the engine with the declared finite process
  at equal `N` and `h`, and consistency of that process's `1/N`
  extrapolation with R's continuum at the measured resolution, with no
  convergence or remainder claim;
- the outer chronology with material, WKB and boundary operators.

It does not qualify:
- native publication or the native outer transaction (A6);
- the Stage 12 background or any provider-compatible native material
  geometry;
- a continuum reference under phase-space material transport (section 10.3);
- spatially resolved coupled transport with particle streaming convergence;
- any physical domain limit.

## 9. Decisions (accepted by the user on 2026-11-30)

Revised 2026-11-29 after a first maintainer review and again after
independent reviews 1 to 4 (section 12). Review 1 changed D1, D3, D4, D6,
D7, D9, D10 and D11; review 2 changed D4, D5, D6, D7 and D10; review 3
changed D4, D6 and D10; review 4 changed D1, D4, D6, D10 and D11 and added
D12, and its second pass (2026-11-30) changed D6 and D12. D2 and D8 are as
drafted.

**All twelve decisions were accepted by the user on 2026-11-30**: first the
20% MDE of D10 and D12 with option (a), then every decision as recommended.
D4's acceptance includes the readings of ambiguities 11, 12 and 15
(section 10.5), which extend the A4 contract. The third column therefore
states the accepted decision, and the fourth the alternatives not chosen.

**After the acceptance, independent review 5 corrected two accepted
entries.** On 2026-11-30 the user confirmed the revised X1 migration
fixture in D6 and the scope of the nightly membership check in D12. The review also
proposed an amendment to D10, which is **not applied**: score every valid
trajectory, depletions included, and report depletion counts with intervals
instead of returning ERROR. D10 stands as accepted, with the handling of a
depleting replica now spelled out (FWE26 item 5).

**On 2026-12-04 the user confirmed both clarifications from independent review 7.** D3's one-bin rule is scoped to fixtures compared with
R, which authorizes L1-X. D12's trigger for a qualification job is the job's
input manifest, not the A5.11 comparator. Both are marked in their rows.

| # | Decision | Accepted decision | Alternatives not chosen |
|---|---|---|---|
| D1 | Test IDs | Provisional FWE24–FWE31 in group `FWE`, one failure class each, as section 7 specifies. FWE26 and FWE30 are Extended; the other six are Routine (manifest `244 -> 250`). The six Routine tests are A5's part of the nightly gate; FWE26 and FWE30 run only in scheduled qualification jobs (D12). D6 and D10 were settled on 2026-11-30; the IDs become permanent when the user accepts this plan. Independent review 1 changed FWE30's content from a `Dt`-order study, which is infeasible (5.7), to the law at fixed `K`; the ID was never used, so it keeps its number with the new name. None is reused. | Fewer tests with merged scope; IDs in a new group |
| D2 | Discretization of R | Vertex-centred: nodes on every mapped edge, gap edge and stop; faces inside one bin; exact dual measures and exact resistances; node-valued affine energy and momentum (sections 2.1 and 3.1) | Cell-centred with faces straddling an edge, which needs an interface rule (series conductance and split debit) not derived in design section 5; reuse of RC `BuildGenerator`, which is production code and not independent; a spectral method, which has no positivity or exact identities |
| D3 | Two-branch representation | The `(C+, C-)` tensor chart with the exact measure 2.3, with **one bin per branch**. A face across a bin edge is inactive, so a populated k edge would reflect in two dimensions. No two-branch fixture **that is compared with R** may populate two bins of one branch, and two-branch transport across a k edge is declared not continuum-verified in A5 (2.2, 10.3). *Scope confirmed by the user on 2026-12-04 after review 7.* The restriction is a property of R's two-dimensional mesh and binds only comparisons with R (F2 in FWE24 and FWE26). L1-X, which populates four bins per branch, is a ledger fixture of FWE29 that is never compared with R. It is authorized to verify WKB spectral transport, the particle strain terms and the energy accounting against its own independent crossing integrals. It makes no claim about two-branch particle transmission across a populated bin interface, which stays outside A5's continuum claim. Walls are kept away by fixture design, with declared bounds on the wall mass and on the wall's effect at `T` and `2T` (FWE24 item 7; planning `3.25e-7` and `4.53e-8` at `2T`, 5.4). | A `(p_par, p_perp)` mesh, where branch moves are diagonal and the exact per-face identities are lost; an edge-aligned or cut-cell mesh now (complex; deferred, section 10.3); a horizon of `T` only, which costs a factor `sqrt(2)` in FWE26's resolution (5.4) |
| D4 | Chronology | Strang `M(Dt/2) C(Dt) M(Dt/2)`, the collision background frozen at the step midpoint, residual optical depths persisted, every particle re-rated after each non-collision operator, half steps not fused (section 2.5), and one declared WKB call per fixture (2.5). Each collision substep is the half-open interval `[t^n, t^(n+1))`: the driver advances with a new engine call `AdvanceBefore`, which leaves an active deadline equal to `t^(n+1)` to substep `n+1` and marks it due, so the step-end image is the same on both `Rebase` paths; A4's closed `Advance` stays unchanged (4.3; ambiguity 15). Snapshot epochs are material-operator epochs: the collision background of step `n` carries epoch `t^(n+1/2)` and validity `[t^n, t^(n+1)]` while the engine clock runs from `t^n` (4.3, 4.4). Accepted on 2026-11-30 **together with ambiguities 11, 12 and 15** of section 10.5. Under ambiguity 11, a due-paused clock whose re-rated rate is positive fires at the cut, in key order, as one of the first events of the collision substep that starts there (4.4). That is an A5 extension of the A4 contract, accepted explicitly. Strang stays the declared chronology even though production is first order through the donor-cell WKB stage: a higher-order WKB stage would then give order 2 with no chronology change. | Lie, first order even with exact substeps; event-time coupling with continuously varying hazards (exact, but it needs hazard integration along a moving background and a different clock contract); fused half steps, which leave no state at `t^n`; an engine clock tied to the snapshot epoch, which would put the collision substep at the wrong time |
| D5 | Controlled backgrounds | P (perpendicular expansion), X (decelerating incompressible extension, `a(t) = a0/(1 + a0 t)`, ledger and mover-strain fixture) and S (static leaky cell) of section 2.6. All three have zero plasma acceleration on their field lines. Revised after independent review 2: the draft's constant-rate X had `b . DU/Dt = a^2 x` | The isotropic expansion of WAVE_EVOLUTION step 1, which shifts k and remaps on every step and mixes axis 7 into the splitting study; the Stage 12 profile, which belongs to A6 |
| D6 | Particle migration between cells | Include the deterministic two-cell wiring test X1 in FWE31. Migration changes which bins a particle reads and re-rates its clock, which is the chronology risk A5 exists to test. X1 streams particles with the A5.4 adapter's displacement in fixture S, starts the destination cell with bins `1.25` times the source's so that K16 is visible (the donor step then changes them, and rates are scored on the post-WKB destination bins at the cut, 5.9), requires one campaign seed for every cell (the stream is keyed by `cell.seed`) and therefore particle keys unique across all cells, keeps the residual optical depth taken at the cut with the source rate and sets the deadline from the destination rate, adds per-cell migration receipts `E_out - E_in` and per-cell face receipts `2 (F_right - F_left)` to identity 2.4 (2.7), tests the unchanged-destination case separately on fixed cell images, defines no empty cell, invalidates a migrated particle's rates, targets and reader entries prepared on the source bins, keeps its clock without a new draw, and forces both cells' full `Rebase` path through the arrival mark and the departure count (4.3, 4.5), and makes an outer-cap crossing InvalidInput (4.5, 5.9). `MigrateParticle` stays private to the validation code; its production placement is A6's decision. *The user confirmed the revised fixture on 2026-11-30 (5.9, FWE31 item 7).* | Defer to A6, where the native transaction would then meet migration for the first time; per-cell seeds with a stream hand-over, which would add a second stream rule |
| D7 | Particle material operator | The **existing core step** `AdvanceFocusedTransportDmumu`, called directly by a test-code adapter (A5.4) with its own zero provider and a background frozen at the call midpoint, one call per material half step, with `FullGyrotropic` set explicitly (section 4.2). The mover is tested on P (`div U`) and X (`bb:grad U`). It draws no random number, applies no Milstein term and reduces to two explicit-midpoint half steps. A5 exercises the production core step but **not** the native mover around it: the substep controller with its streaming, focusing, diffusion, cooling and snapshot limits, its background adapter and the `AccountAdiabaticCoolingFlag` gating stay outside A5 (4.2). No production provider supplies the zero coefficient; the draft's citation of `coefficient_providers.cpp`:294 was a comment in a closure that is not a provider. FWE29 tests the step against the closed-form maps. If that shows the path is inadequate, a production change is proposed separately with its own analysis. | Driving the native mover itself, which needs a particle context, a segment and a local background (A6, with the native transaction); a new helper `AdvanceFocusedDeterministic`, which the validation driver alone would call: untested code labelled production; closed-form maps only, which leave production unexercised |
| D8 | Transaction granularity | One outer step is one transaction over every operator and cell. A typed failure rolls back the whole step and stops the run (parent decision 7.6). | Per-operator commits, which could leave a stopped run in a state that no chronology defines |
| D9 | Start of work | Strict for every engine-dependent task: those start only after the A4 exit gate closes and this plan is accepted. **FWE26 and FWE30 are accepted only after the A5.7 pilot.** The user may accept the rest of the plan first. That acceptance authorizes A5.1, A5.7 (trees, closed-form rates, simulator) and the pilot as a dated exception while A4 is open; they link no engine code, so engine output cannot bias them. The pilot report gives the finite-`N` variances with shared bins, the simulator's cost per event and the qualification's feasibility (3.3); FWE26's MDE is fixed at 20% (accepted 2026-11-30), so the pilot's variances set its replica counts; FWE30's sizing is accepted with those numbers. A5.9 freezes reference values only after that. | Accepting FWE26 and FWE30 on the linear-limit planning values (5.4, 5.7), which ignore shared-bin correlations; starting engine-dependent tasks before A4 closes |
| D10 | Two-branch weight criterion | **Accepted 2026-11-30: the 20% MDE first, the rest of D10 the same day.** Score the engine against the independent A5.7 simulator at the **same** `N`, `h`, weights, initial law, edge rules and horizon (`N1 = 64`, `N2 = 256`), in the means of `W+/W+0`, `W-/W-0` and `Delta Var(E)` and in `N Var(W+)`, at `T` and `2T`, within six combined standard errors (16 checks). `Delta<E>` is a diagnostic only. Size the ensembles by a minimum detectable effect: 20% of the `2T` mean-field change for the means and 20% relative for `N Var(W+)`, detected with probability `0.99`, simulator ensembles 16 times the engine's (`8.7 h` in 1 µs units, `37`–`56 h` per strict layout at A4's measured cost, 5.4; re-sized after review 5 over every scored observable and both times). Qualify the simulator, not the engine, against R's continuum: second-order Richardson in `1/N` from `N = 64, 256, 1024`, a held-out-`N` remainder check against the same extrapolant from `N = 16, 64, 256` (a consistency check that bounds no remainder, so agreement is claimed only at the measured resolution), a repeat at `h = 1/128`, and the lattice allowance `A_h` (section 3.3). Depletion is reachable and part of the finite process: the simulator implements it, with a checked fallback from its cached rates to closed-form rates on the actual geometry near depletion, validated on the exact G4-D law (A5.7, 5.6); counts are recorded, and a depletion makes FWE26 ERROR and voids a qualification ensemble, never an automatic FAIL. The engine's own extrapolant is a diagnostic only. No calibrated remainder model and no remainder bound. FWE26 claims finite-process agreement at equal `N` and `h` and consistency with R at the measured resolution, not convergence to the continuum: at fixed `h` the lattice's pitch-discretization error remains (1, 3.3). | An MDE of 10% (`149`–`224 h` per strict layout at the measured cost) or 25% (`24`–`36 h`), not chosen on 2026-11-30; the draft's first/second-order agreement check, which tests `c2`, not the `c3` remainder; a fourth size `N = 8`, which breaks the geometric sequence and brings depletion to `6.2` standard deviations; engine Richardson against R with a `1/(N1 N2)` remainder bound, which cannot be derived; a remainder bound inferred from the held-out check, which a `c4` term can cancel (review 3); an A4-style calibrated remainder model |
| D11 | Statistical conventions | 65,536 keyed paths and six standard errors for exact-law tests (parent decision 7.2), with the exact binomial tail per class and the family-wise false-FAIL rate stated per test. FWE26 and FWE30 compare an engine ensemble with a simulator ensemble, not with a deterministic value of the same chain. That departs from parent decision 7.2, because no deterministic value exists for the two-branch finite-`N` process or for the many-particle material chronology (3.3, 10.3). Every such comparison declares a minimum detectable effect with detection probability `0.99`, records its achieved standard errors, and reports ERROR when under-powered. Extended ensembles are sized by pilots of the independent reference simulator, never of the engine, and are never enlarged after inspection. From A4: distribution-free bounds wherever coverage is claimed; error spending over repeated attempts; disjoint seeds for every attempt and ensemble; a staleness hash on every frozen reference, checked by every run. A qualification job spread over several nights, or sharded, is one attempt only under the rules of section 7 (D12). | Sizing from engine pilots; a Monte Carlo test against the deterministic value of a surrogate such as the linear limit, which is not the same chain |
| D12 | Execution contract and cost | **Accepted by the user on 2026-11-30, with option (a).** The nightly gate is the six Routine tests (FWE24, FWE25, FWE27, FWE28, FWE29, FWE31) in every layout the srcSEP nightly runs, with bounded deterministic F2 and P1 regressions inside FWE29 and FWE31, the nightly's existing membership preserved except that FWE26 and FWE30 are excluded next to FWE22 (`run_tests.py --all --exclude ...`), with an exact membership check inside the FWE group (*the user confirmed this scope on 2026-11-30 after review 5*), and originally at most 15 min added to the `sep` runner's time. **Amended by the owner on 2026-12-08:** A5 qualification excludes that incremental time budget and its timing comparison. Execution-time optimization follows A5 physics acceptance (section 7). The 2026-12-07 placement moves full FWE27 to weekly and adds the bounded G4 check to nightly. In the nightly, native layouts stay replicated, and A5.10 adds a per-rank result digest compared bit for bit. FWE26 and FWE30 run at their approved power only in scheduled qualification jobs: on a change of the job's qualification input manifest, which also decides whether a stored result is still valid (*corrected after review 7: the draft named the A5.11 comparator, which is not a source list; user confirmed 2026-12-04*), before A5 closes and before a release, with one frozen build per job and the multi-night rules of section 7. They run in the weekly long routine, as A4's FWE22 does; FWE26 needs sharding or several windows, since one strict layout exceeds the 32-h window. After A4 closes, add replica sharding by global replica ID for the qualification layouts: single-process jobs over disjoint replica ranges for the source layouts and the native one-rank layout, and two-rank jobs whose ranks split their range for the native two-rank layout, with coverage checks, a fixed-order merge and bit-for-bit agreement for one, two and eight shards (section 7). Run a cost-only F2 engine probe to set the execution budget. **Sanitizer layout of FWE26 and FWE30: option (a), accepted 2026-11-30.** The ASan/UBSan layout scores the full ensemble at the approved power, split by global replica ID across processes: about `10`–`15 h` per job at 16 processes, against `163`–`245 h` replicated. Section 8 records the required scientific and reproducibility gates. | Full scoring every night (6–10 h per layout even sharded on 8 ranks; repeated seeds add no evidence); bounded nightly statistical verdicts at reduced power (ERROR under D11); replacing the one- and two-rank native layouts by an eight-rank one; the replicated four-layout gate as is (`315`–`475 h`, 10.4); option (b), a declared sanitizer replica subset compared bit for bit with the strict layout, not chosen on 2026-11-30 |

## 10. Risks and open items

### 10.1 What A5 needs from the A4 gate

At the first A5 review, the A4 gate was open. Per STATUS.md ("Phase A4 shared-cell implementation")
and the A4 closure record (`test_output/srcSEP/a4-closure.hh4rf2/CLOSURE.md`),
on 2026-11-29:
- The user approved the twelfth-revision W1 rule and the separate A4.8a and
  A4.8b freezes, and accepted W1 attempt 2.
- The final frozen source snapshot passed all 44 routine source executions
  and all 22 native routine cases on one and two ranks. The native catalog
  matches the 244-row manifest, FWE01–FWE16 match their predecessor reports
  byte for byte, and all 12 planted mutations were detected. FWE20 audited
  4,222,091 committed control events (largest ledger residual-to-bound ratio
  `0.105`).
- **Strict FWE22 passed** in `4,559 s`, with largest mean and scaled-variance
  errors of `1.134` and `1.455` SE and 74 depletions in 32,768 replicas at
  `N = 8`, inside the exact interval 26–125.
- The ASan/UBSan replay was stopped at the user's request after about 63
  minutes, with no physics verdict; the Extended orchestrator records an
  ERROR for the missing sanitizer report. Neither native FWE22 layout has
  run.

On 2026-12-04 the Extended sequence passed in all four layouts. The scientific CSV matched byte for byte across layouts, including both native ranks. The [A4 closure record](../../../test_output/srcSEP/track-a-fwe22-20261204.ahvAA8/CLOSURE.md) supersedes the November status above.

A5 assumes no unverified A4 behaviour. It needs, from a closed A4 gate:

| A4 behaviour A5 relies on | Where A5 uses it | A4 evidence required |
|---|---|---|
| Re-rating of every reader of a changed bin, with anchored clocks | FWE26, FWE27, FWE30 | FWE18, FWE20 |
| Two-branch orbit rebuild and branch activity | FWE26, FWE27 | FWE17, FWE19 |
| Two-term shared budgets and depletion ordering | all engine tests | FWE18 |
| Transactional rollback | FWE31 | FWE23 |
| Cuts, restarts and the due state | FWE31 | FWE21 |
| Weight convergence on one branch | the FWE26 approach | FWE22, under a revised and accepted A4.8 rule |

Further risks inherited from A4:
- **The shared-budget kernel bug.** A review found a stale depletion flag
  across edge-positivity halvings. It can zero a bin that still holds
  energy, at `|zeta| > ~0.985` for `h = 1/32` (A4 R36 reports a bin zeroed
  with 49% of its energy). The review places it in the shared-budget target
  selection (`ChooseSharedTarget`,
  [sep_finite_wave_jump.cpp](../../util/sep_finite_wave_jump.cpp):446)
  under the edge-positivity halving loop (lines 1640–1682). This plan has
  not re-examined that code or the recorded fix. The fix and its FWE18
  regression pass in the A4 routine evidence above. A5's fixtures stay at
  `|zeta| <= 0.85`, but that does not exclude the defect class, so a closed
  A4 gate remains the A5 entry requirement.
- **The routine manifest and the A4.10 mutants.** The closure record
  reports a native catalog matching the 244-row manifest and all 12 planted
  mutations detected. A5.11 builds on that record once A4 closes.
- **The W1 calibration lesson.** A remainder model calibrated on small exact
  laws failed its trend rule, which A4 R39 shows rejects correct models whose
  next coefficient has the opposite sign. A5 adopts no calibrated remainder
  model (D10). FWE26 scores the engine against an independent simulation of
  the same finite process, so it needs no remainder bound.

### 10.2 Values that cannot be derived now

- **The `1/(N1 N2)` remainder of the two-branch process** has no finite
  reference and cannot be bounded with the present tools. The revised D10
  no longer needs it: the engine criterion compares equal `N` and `h`. The
  reference qualification eliminates `1/N` and `1/N^2` by Richardson over
  `N = 64, 256, 1024` and tests the `c3` term with the fourth size `N = 16`
  (3.3). It still assumes that the `1/N` series is asymptotic from
  `N = 16`, and that no depletion occurs in the qualification ensembles.
  The coefficients `c1`, `c2`, `c3` themselves are not derived. The pitch
  step `h` is varied only once (`1/128`), as a consistency check: the
  lattice term is below resolution at both steps, so no `h` extrapolation is
  attempted.
- **`A_h` for two branches** is an estimate (section 3.3), not a bound
  (planning `1.44e-6` at `T` and `3.53e-6` at `2T` for `W+/W+0`). It enters
  only the reference qualification.
- **FWE26 and FWE30 sizes.** S7 and S8 size them provisionally in the linear
  limit. The finite-`N` variances with shared bins, the simulator's cost per
  event and the qualification's feasibility need the A5.7 pilot, which runs
  before FWE26 and FWE30 are accepted (D9).
- **FWE29 and FWE31 fixture values** are frozen by A5.9 with the freeze
  script, from closed forms and the A5.7 closed-form rates (5.8, 5.9).

### 10.3 Limits of the continuum reference

- **No continuum reference under material transport in phase space.** The
  material map moves particles across orbits. No mesh aligns with both
  orbit families and the map, so a conservative remap introduces its own
  diffusion. Many-particle material chronology is therefore checked by exact
  small laws (FWE27), deterministic orders on one- and two-particle trees
  (FWE28) and the law at fixed `K` at scale (FWE30), not against a
  continuum.
- **Walls in two dimensions are first order** in R by the displacement
  argument of section 2.2. Fixtures keep the population away from them, so
  wall interaction with two branches is not continuum-verified in A5. The
  wall's effect on F2 is bounded at `T` and `2T` (FWE24 item 7).
- **No statistical `Dt`-order at scale.** The S8 pilot resolves no paired
  difference at six SE with `2^20` paths, even with common random numbers
  and without shared-bin coupling (5.7). The order of the declared
  chronology is verified on exact trees with one and two particles (FWE28
  items 5 and 6). At `N = 64`, FWE30 checks only the law at fixed `K`.
- **Populated k edges in two dimensions are not represented** (2.2, one bin
  per branch). Two-branch transport across a k edge is therefore not
  continuum-verified in A5. A5 verifies that transmission on one branch only
  (FWE25). Covering it in two dimensions would need an edge-aligned or
  cut-cell mesh, which is deferred.

### 10.4 Numerical and physical risks

- **The production WKB spatial stage is first order** (section 3.4). Any
  production chronology with spatial transport converges at order 1, so
  production accuracy needs small `Dt` or a higher-order WKB stage, which is
  not in scope.
- **More Unresolved results with outer cuts.** Every `Rebase` re-rates every
  particle, so each cut is a new chance of a weak mark or an erased transfer.
  Under D8 the run stops. A5 must report the frequency.
- **Budget reseeding discards `B_lo` and `e_B`.** The driver books the tail
  as the discard receipt `R_disc` at the full-path reseed that drops it, and
  adds `e_B` to the bound there. Writing the post-collision snapshot is a
  read and books nothing (2.7).
  Exactness of shared depletion holds only within a collision substep. Compression alone scales a bin, so an
  empty bin stays empty. A k shift or spatial transport can refill an empty
  bin from its neighbours or a reservoir. That is outer-operator physics,
  booked in the WKB ledger, not a collision source, and the collision clock
  of every reader resumes from its paused residual.
- **Rebuilt-orbit drift.** Each cut rebuilds both orbits from rounded
  momenta. The canonical audit is per substep, so the drift is monitored but
  not bounded across steps.
- **Frame acceleration** is excluded by fixture choice, exactly for every
  fixture (2.6). A curved or accelerating
  background would need terms that the production coefficients do not
  contain.
- **The zero-dimensional S fixture** with frozen particles is a verification
  device, not a physical solution.
- **Cost.** FWE26 and FWE30 inherit A4's `O(N^2)` re-rating cost per unit
  time, at a measured `4.3`–`6.4 µs` per re-preparation (5.4). With the
  replicated harness, the four layouts of the exit gate (strict, ASan/UBSan,
  native one and two ranks) need roughly `315`–`475 h` for both tests at the
  accepted 20% MDE. The sanitizer layout alone takes about `163`–`245 h`,
  and MPI cannot shorten it. D12 option (a), accepted on 2026-11-30, splits
  every layout by global replica ID. At 16 processes the four layouts then
  take about `20`–`30 h` (section 7).

### 10.5 Ambiguities in the governing documents

| # | Point | Reading adopted here |
|---|---|---|
| 1 | Design section 5 defines only faces "entirely inside one resonant bin" | Nodes on every edge, so every face qualifies (D2) |
| 2 | "A common physical representation for both branches" is not specified | The `(C+, C-)` chart (D3) |
| 3 | The roadmap does not define "material transport" | The particle map plus background and geometry evolution; particle migration offered separately (D6) |
| 4 | "Boundary supply" | Wave reservoirs on incoming characteristics (MATERIAL_TUBE_WKB_STAGING.md). Particle injection is excluded for lack of a matching contract |
| 5 | Design section 6 requires residuals to survive outer cuts, but no rule is given for rate changes caused by a non-collision operator | The A2 and A4 re-anchor rule at the cut (2.4) |
| 6 | The parent roadmap asks for "outer-splitting convergence" without an order | Derived orders: 2 with exact substeps, 1 with the production donor-cell stage |
| 7 | Design section 7 lists one background receipt, while the WKB ledger has two (compression, and mechanical including `U P_w`) | Identity 2.4 uses the compression receipt; `U P_w` is recorded separately (WAVE_EVOLUTION_CONTRACT_REVIEW.md) |
| 8 | The A4 engine lives in `SEP::Validation::FiniteWaveEnergy::A4`, although design decision 1 calls the jump approximation the production algorithm | The driver joins the same namespace; production placement is A6's decision |
| 9 | A4 defines InvalidInput for a rebuild crossing a stop, not for a material map | The same rule for material maps (2.4) |
| 10 | Captured reservoirs equal the initial interior in a one-cell tube | Splitting fixtures start from an evolved state (5.5) |
| 11 | A4 lets a due-paused clock fire "at the first later event time" at which its rate becomes positive, and assumes an empty bin never refills. An outer stage can refill a bin at a cut, which is not an event | The cut counts as that time: a due-paused clock with a positive re-rated rate fires at `t_c` in key order, as one of the first events of the collision substep that starts at `t_c`, on that substep's background (4.4; FWE31 item 8 tests both rebases). This is an A5 extension of the A4 contract, accepted with D4 on 2026-11-30. The half-open `AdvanceBefore` (ambiguity 15) is what defers an active deadline equal to the cut |
| 12 | A4's `Initialize` sets the engine time to the spectrum epoch (engine cpp:552), and srcSEP/AGENTS.md asks each step to consume one snapshot with a declared epoch and validity interval. Strang uses a background evaluated at `t^(n+1/2)` from `t^n` | Snapshot epochs are material-operator epochs. The collision background carries epoch `t^(n+1/2)` and validity `[t^n, t^(n+1)]`; `Rebase` keeps the engine time and `Advance` refuses cutoffs beyond the validity interval (4.3, 4.4). Accepted with D4 on 2026-11-30 |
| 13 | `CaptureInitialReservoir` accepts only revision 1 (cpp:147), so control K12 cannot call it on an evolved state without an Error | K12 recaptures from a copy relabelled as revision 1; the production rule itself is unchanged (4.6) |
| 14 | Parent decision 7.2 scores Monte Carlo against the deterministic value of the same chain | FWE26 and FWE30 compare two ensembles, because no such value exists for them (D11) |
| 15 | A4's `Advance` fires an event whose deadline equals the cutoff (`deadline <= cutoffS`, engine cpp:643), so its time cut is closed on the right. A5 assigns such an event to the next collision substep | A new engine call `AdvanceBefore` with a half-open cut, which marks a clock due when its deadline equals the cut, so that the restart image does not depend on the `Rebase` path; A4's `Advance` and FWE01–FWE23 are unchanged (4.3; FWE31 item 9). Accepted with D4 on 2026-11-30 |

## 11. Planning-run findings

The planning run of 2026-11-29 changed the draft in these places:

| # | Finding | Consequence |
|---|---|---|
| P1 | The independent lattice mean field reproduces A4's W1 mean field at `h = 1/32` to eight digits, and R reproduces the A2 hit probability exactly on every mesh | The script's orbit, coefficient and rate code is consistent with A2–A4 without reading their sources |
| P2 | R and the lattice converge with order 2 to the same continuum on one bin and across a populated edge | FWE25 compares the production generator with an independent continuum |
| P3 | A two-branch fixture whose population reached the gap wall gave irregular coarse-pair orders (`3.13`, `2.14`) and could not meet a wall-mass bound | The F2 fixture and the wall-mass bound (2.2, 5.4); the wall rule rests on the displacement argument |
| P4 | Raw second moments of `E` lost `Var(E)` to the `1e-14` mass roundoff of the matrix exponential, which produced a spurious order `1.03` for `Delta Var(E)` in the first run | Moments about the source energy, normalised by mass (script S5); the spurious order is not cited as wall evidence |
| P5 | Starting the splitting fixture at `t = 0`, where the bin equals the captured reservoir, made Lie and Strang identical in particle observables | S1 starts from the evolved state at `t1` (5.5) |
| P6 | The production donor-cell boundary stage gives order 1 under Strang | Derived orders and FWE28 bands (3.4) |
| P7 | K8 is visible statistically in G4 (`30.5` SE), unlike A4's K4 | FWE27 carries K8 both statistically and deterministically |
| P8 | At `h = 1/32` the F2 diffusion length is shorter than one pitch step (`1.5` events per particle) | FWE26 uses `h = 1/256` (99 events per particle) |

The sections added for independent review 1 (S5I, S6P, S7, S8, S9) found:

| # | Finding | Consequence |
|---|---|---|
| P9 | The F2 operator is exactly positive in structure and uniformization keeps every population `>= 0`, but DOP853 and RK45 trajectories reach `-1.09e-18` and `-8.8e-21`, far beyond `atol = 1e-22` (S5I) | FWE24 item 4 tests I4 on the operator and on a uniformized trajectory (5.4) |
| P10 | At `2T` the mass outside a support is `3.25e-7`, and a one-step wall shift changes `W+/W+0` by `4.53e-8`, first order in `delta` (S5I) | FWE24 item 7 bounds the wall at `2T`; the horizon is kept (5.4) |
| P11 | The frozen-bin Monte Carlo reproduces the review's power figures. `Delta<E>` has a per-particle SNR of `0.0047`; `Delta Var(E)` is well resolved (per-replica SNR about 3 at `N = 64`) (S7) | FWE26 scores `Delta Var(E)`, drops `Delta<E>` to a diagnostic, and sizes by an MDE (3.3, 5.4) |
| P12 | Common random numbers cut the paired variance of P1 by `3e-3` to `5e-4`, but no `Dt`-difference is resolved at six SE with `2^20` paths; K10's effect at `K = 2` is resolved at 13 SE (S8) | FWE30 checks the law at fixed `K`, sized on K10's effect (5.7) |
| P13 | Exact two-particle trees are affordable at depth 4 (laws) and depth 3 (orders), and show Strang order 2 and the controls at order 1 with shared bins (S6P) | G4-2 in FWE27 and FWE28 item 6 |
| P14 | Exact binomial tails of the FWE27 classes are up to 31 times the normal-tail value (S6) | Exact tails per class and a stated family-wise rate (D11) |
| P15 | 3 F2 targets reached a support edge among about `5.3e7` branch preparations (S7) | The simulator implements the A3 edge rules (A5.7) |

Independent review 2 added three findings:

| # | Finding | Consequence |
|---|---|---|
| P16 | At `2T` the chart-edge mass is `8.02e-8` and a wider chart moves `W+/W+0` by `2.61e-8`, a truncation error that does not shrink with `delta` (S5I) | FWE24 item 7 bounds the domain at `T` and `2T` |
| P17 | The decelerating extension has zero parallel acceleration and closed-form maps; the declared step on it errs by `2.47e-6` at `K = 4` with order `3.0`, and the default reduced mode misses by `2.768e-2` (S9) | X replaces the constant-rate extension and tests the mover's strain terms (2.6, FWE29 item 2) |
| P18 | Depletion is reachable in F2: 16 draining moves per particle stay inside the supports (S7) | Depletion becomes part of the finite-process oracle (3.3, FWE26 item 5) |

Independent review 3 added two findings:

| # | Finding | Consequence |
|---|---|---|
| P19 | With bins of `1.5` quanta, draining targets are root-limited at 9,408 (`K = 2`) and 130,782 (`K = 4`) rate preparations of the exact tree, and a bin empties with a joint probability (`n <= 6`) of `0.031`–`0.038`. Rates prepared on the full geometry roughly halve that probability, `16.2`–`16.5` binomial SE at 65,536 paths (S6D) | The simulator's checked fallback and its validation on G4-D (A5.7, 5.6) |
| P20 | A term `c4 = -12.047 c3`, `0.753` of the `c3` term at `N = 16`, cancels the held-out remainder check exactly while `X_2` keeps the error `4.488e-8 c3` (S7) | The check is a consistency check; A5 claims agreement at the measured resolution and no remainder bound (3.3, 5.4, D10) |

Independent reviews 5 to 7 added eight findings:

| # | Finding | Consequence |
|---|---|---|
| P21 | In X1 the two-cell donor step changes the destination: its plus bin is `1.245025` of the source bin at the migration cut, not `1.25`, and a stale source rate is `19.74%` below the correct one (SX1) | X1 is specified with frozen geometry and scored on the post-WKB destination bins; the unchanged-destination case moves to fixed cell images (5.9, FWE31 item 7) |
| P22 | The G4 table reported the conditional mean `E[W given n <= 6]`, `1.004590580` at `K = 2`, while FWE27 scores the truncated moment, `1.003232144`: a `3.2` SE difference. At depth 2 the wrong denominator is `119` SE (S6) | Truncated first and second moments frozen from the tree, and a depth-2 denominator check (5.6, FWE27 item 2) |
| P23 | The evolving-bin `Delta Var(E)` is `1.3760e-31` and `2.7698e-31 J^2` at `T` and `2T`, converging at order 2. Sizing over all eight checks and both times raises the `N = 256` count from `3.68e3` to 3,877, bound by `N Var(W+)` at `T` (S5b, S7) | Six continuum targets with allowances, integer counts and achieved powers (5.4, FWE26) |
| P24 | The conditioning of the initial law on the common support removes `4.4e-32` to `7.2e-32` of the Gaussian weight on the three meshes, not `1e-60` (S5) | One declared initial law for R, the engine fixture and the simulator (5.4) |
| P25 | X1's first-half-step wave receipts are `-8.4502423e-12 J` (cell A) and `+8.3161560e-12 J` (cell B). Their sum, `-1.3408633e-13 J`, is the net exterior-cap receipt and is not zero. The earlier script added fluxes normalized by two different bin energies (SX1) | Receipts frozen in joules; separate residuals for an omitted (`2 abs(F)`) and a reversed (`4 abs(F)`) shared-face receipt (5.9, FWE31 item 7) |
| P26 | The draining rate tends to `d abs(a) (2/h + beta)` or `d abs(a) (2/h - beta)` as the bin empties, `5.48%` below and `5.33%` above `2 d abs(a)/h` at the G4-D source; the evaluator agrees to `1.0e-6` at a draining distance `1e-6 h` (S6D) | The stated limit corrected, and a deterministic limit check added to A5.7 (5.6) |
| P27 | In X1 the resident RB fires at `4.992527 s`, inside the third step and before M2 reaches the outer cap. RA does not fire before `6 s`. M and M2 do not fire before `6 s` at the pre-collision rates, nor after RB's first event for any of its four marks (re-rated `0.08217682`–`0.09144658 1/s`); later events depend on the keyed draws (SX1, corrected after review 8) | The third step is a rollback after a staged collision, compared with the committed `4 s` images; from RB's first event on, A5.9 freezes the sequence by applying each keyed mark (5.9, FWE31 item 7) |
| P28 | The planning generator's 53-bit mapping returned exactly `1.0` for the key `(0x712b8ed5f99b32e6, 0, 1, 1)`, a zero optical depth. With the 52-bit open-interval mapping every printed line of S7 and S8 is unchanged | Generator fixed, with endpoint checks on every run (5.0). The production generator already enforces the open interval |
| P29 | The engine orders the marks `(+, -h)`, `(+, +h)`, `(-, -h)`, `(-, +h)` (A4 D6); the review-8 SX1 listing put `+h` first in each branch. RB's planning intervals are `[0, 0.2991)`, `[0.2991, 0.5476)`, `[0.5476, 0.7915)`, `[0.7915, 1)`, and its first mark uses the second uniform at event index 0 (SX1) | Engine-order intervals, stream positions and the campaign seed are frozen with X1's sequence, and other seeds are scored against a run-time sequence (5.9, FWE31 item 7) |
| P30 | In L1-X's first half step the outward sweeps are `-2.729930e4`, `+5.459861e4` and `-2.729930e4 m^3`, and the pressure terms `-9.154220e-11`, `+1.830844e-10` and `-9.154220e-11 J`, which sum to zero. S9 had run fixture X over the G4 horizon, with the same relative errors (SL1X, S9) | FWE29 item 5 scores each face on L1-X, with two controls (section 8) |

## 12. Revision record

### First maintainer review (2026-11-29)

The draft was checked against the design documents and the production code
it cites. The changes below were made at the user's request. None of them is
a user acceptance of a decision.

| # | Point | Verification | Change |
|---|---|---|---|
| 1 | Two-branch populated k edges are not represented (D3) | Under the face rule of 2.2, a face whose nodes lie in different bins of one branch is inactive. A bin edge is a curve in the chart, so a populated edge would reflect. Fixture F2 has one bin per branch (5.4), so no planned result is affected, but the limit was not stated. | 2.2 states the one-bin-per-branch rule, 10.3 declares the gap, and D3 forbids fixtures with two populated bins in one branch |
| 2 | A new production helper for the particle map was not needed (D7) | `AdvanceFocusedTransportDmumu` is the native mover's core step (`focused_transport_dmumu.cpp`:146). With a zero coefficient it draws no random number (`sep_focused_transport_core.cpp`:223), skips the Milstein term (:230) and applies two explicit-midpoint half steps (:194, :246). *Corrected by independent review 1, item 8:* the zero coefficient cited at `coefficient_providers.cpp`:294 is a comment in the isotropic-from-mfp closure, which is not a `PitchAngleDiffusionProvider`, and A5 exercises only the core step, not the native mover's substep controller, background adapter or cooling-flag gating. | D7, 3.4, 4.2, A5.4, FWE29 and FWE30 use the existing core step through a test-code adapter with its own zero provider; no production function is added |
| 3 | FWE26's criterion could not be frozen, and its scaling check was biased (D10) | The draft required a `1/(N1 N2)` remainder bound that 10.2 states cannot be derived. Its scaling check compared `N (m_N - X_cont)` at `N1` and `4 N1`, but at fixed `h`, `m_N - X_cont = eps_h + c/N + ...`. The scaled values therefore differ by `3 N1 eps_h` for a correct engine. FWE30 already scores the engine against the A5.7 simulator's frozen statistics. | FWE26 scores the engine against the A5.7 simulator at equal `N` and `h`. The simulator is qualified against R by second-order Richardson in `1/N` over `N = 16, 64, 256`, with a first/second-order agreement check and `A_h` (3.3). A5.7, A5.9, 10.1 and 10.2 follow. |
| 4 | Decisions D1, D4, D6, D9 and D11 needed conditions | See section 9 | Rewritten as recommendations with their conditions |

### Independent review 1 (2026-11-29)

An independent reviewer reran the planning script (exit 0) and reproduced
the spot-checked values. The maintainer verified findings 2, 3 and 6
directly. Each finding was then checked against the code and, where it
involves numbers, recomputed by the script before use. None of the changes
is a user acceptance of a decision.

| # | Point | Verification | Change |
|---|---|---|---|
| 1 | FWE26 had no stated power or number of checks | S7 reproduces the review's estimates: `Var(DeltaE+)(T) = 7.20e-32 J^2`, `100.85` events per particle by `2T`, sd `0.3227/sqrt(N)`; six combined SE at 1,024 replicas `0.93`/`0.47` (`T`) and `0.64`/`0.33` (`2T`); `38.8%` for `N Var(W+)`; 10% resolution `8.9e4` and `2.3e4` replicas, `10.2 h` and `41.6 h`; `Delta<E>` SNR `0.0047`; `A_h = 1.44e-6` | FWE26 declares an MDE (recommended 20%, detection probability `0.99`), sizes the engine and simulator ensembles from it, scores `Delta Var(E)` instead of `Delta<E>`, states 16 checks and reports ERROR when under-powered (3.3, 5.4, FWE26, D10). The pilot runs before acceptance (D9) |
| 2 | 3.6 widened the ledger bound by the WKB stage's own residual | Confirmed: `energyRoundoffResidualJ` is that stage's ledger residual (cpp:257, :506–507) | An independent operand-roundoff bound `B_WKB`; the recorded residual and the driver's recomputed identity must both lie within it (3.6, FWE29 item 10) |
| 3 | The order inside `M` was wrong, and both WKB entry points compress | Confirmed: `PrepareInterval` calls `PrepareSpectralWork` after its donor-cell advection (cpp:450) | One declared WKB call per fixture, with the order corrected (2.5, 2.6, 4.2). P uses `PrepareSpectralWork` alone, with the driver forming the snapshot; L1-X also needs `PrepareInterval`, the only path that updates the account's exact limbs (cpp:131–142) |
| 4 | FWE31 item 5 conflicted with `Rebase` | Confirmed: reseeding drops `B_lo` and `e_B` (jump cpp:275–300, 831); a rebuilt orbit differs from A4's pinned firing orbit (engine cpp:93, 452); `RerateClock` re-anchors on any changed rate (cpp:275–294) | An exact no-op `Rebase` path (4.3); FWE31 item 5 compares with an A4 run of the same cut schedule and checks that a one-ulp change takes the full path |
| 5 | I4 "no negative population" fails for DOP853 | Reproduced: DOP853 `-1.09e-18`, `-3.23e-19` (zero bin), RK45 `-8.8e-21` at `delta = 0.003`; operator structure exact; uniformization nonnegative (S5I) | FWE24 item 4 tests the operator structure, a uniformized trajectory and the zero bin; integrator negatives are recorded, not scored |
| 6 | The first/second-order extrapolant check does not test the `O(N^-3)` remainder | Confirmed by S7's exact algebra: `(4 m_256 - m_64)/3 - X_2' = -6.10e-5 c2 - 5.0e-6 c3`, while `X_2'` errs by `c3/262,144` | Fourth size `N = 1024`; `X_2` from `64, 256, 1024`; a remainder check against `X_2'` (`3.755e-6 c3`, 63 times `X_2`'s error); the asymptotic-series assumption is stated (3.3, D10). `N = 8` was rejected: it breaks the geometric sequence and brings depletion to `6.2` sd |
| 7 | Mutant detectors were wrong or unnamed | Confirmed: `U P_w` is zero in S and not computed by `PrepareSpectralWork` (cpp:256); nonzero only via cpp:484–488; `e^(-theta)` cannot fail identity 2.4 (work from the bins, cpp:245); no material helper exists; `CaptureInitialReservoir` refuses an evolved snapshot (cpp:147); FWE29 item 6 was a label check | New fixture L1-PI for K13; FWE29 item 9 for the compression factor; adapter mutant replaces the helper mutant; K12 via a relabelled copy; FWE29 item 6 checks values. Section 8 names each detector, fixture and planning magnitude (S9) |
| 8 | D7 overstated coverage | Confirmed: only the core step runs; the native controller (`focused_transport_dmumu.cpp`:60–125), its background adapter and the cooling-flag gating (:102, :133–140) do not; `coefficient_providers.cpp`:294 is a comment in a closure that is not a provider (code :308–313) | 4.2, D7, A5.4 and first-review row 2 corrected; the adapter has its own zero provider and a declared step rule (one call per half step; planning error order `3.00`, S9) |
| 9 | Driver data flow underspecified | Confirmed: bins were not copied back; `PrepareInterval` needs `lastSnapshotIdentity == before.identity` (cpp:276); the background epoch is `t^(n+1/2)` while A4 sets `nowS = epochS` (engine cpp:552); the A4 ledger was not re-baselined | 4.4 specifies the snapshot chain, budget projection with `R_proj` (*superseded by review 3, point 2:* a projection is a read, and the discard receipt `R_disc` is booked at the reseed), account rebinding, epochs and validity intervals; `Rebase` hands over and re-baselines the A4 ledger (2.4, 2.7, 4.3; FWE29 items 11 and 12; ambiguity 12) |
| 10 | The wall bound held only at `T` | Confirmed: `3.25e-7` outside a support at `2T`; a one-step wall shift moves `W+/W+0(2T)` by `4.53e-8` (S5I) | FWE24 item 7 also bounds mass and wall effect at `2T`; the `2T` horizon is kept because it gives FWE26 a factor `sqrt(2)` in resolution (5.4) |
| 11 | FWE30 was probably infeasible | Confirmed by the S8 linear-limit CRN pilot: variance reduction `3e-3` to `5e-4`, yet no difference is resolved at six SE with `2^20` paths; excluding order 1 at six SE needs at least `44 h` (coarsest pair) and `293 h` (next pair) of engine time, as optimistic lower estimates | FWE30 becomes the law at fixed `K = 2`, sized so K10's effect is ten combined SE (`9.74e4` replicas, `4.0 h`); the order is verified on exact G4 and G4-2 trees (S6P; FWE27, FWE28 item 6; 10.3) |
| 12 | FWE27 item 3 and FWE31 item 7 used production A3 rates as references | Confirmed against the parent plan's independence rule (section 2) | Both use the A5.7 closed-form rates (A5.7) |
| 13 | X1 was underspecified | Confirmed: S's map is the identity; no outer-cap rule; no migration term; `ArmNext` keys by `cell.seed` (engine cpp:255); identical cells hide K16 | X1 streams with the adapter's displacement, has an outer-cap InvalidInput rule, per-cell migration terms, one campaign seed and destination bins `1.25` times the source's (2.7, 4.5, 5.9, D6) |
| 14 | Minor points | Checked each: exact class tails (S6: largest `6.11e-8`, family-wise `2.93e-7` at `K = 2`; a class at count 25: `1.50e-7`, as stated); X's `b . DU/Dt = a^2 x`; the staging contract's prescribed forces; the K10 hybrid; citations `h`:144–145 and :149; the E1 orders `2.312`, `2.091`; the omitted 256-face mesh; the run time; the ensemble-versus-ensemble departure from 7.2 | Exact tails per class (FWE27, D11); X used only at its centroid (superseded by review 2, point 5, which revised X) and the flows called kinematic (1, 2.6); K10 declared as the hybrid (4.6, 5.6); the freeze script named as the source of FWE29/FWE31 values (5.8); citations, orders, mesh list and run time corrected (3.1, 3.3, 4.2, 5.0, 5.1); D11 states the departure |

### Independent review 2 (2026-11-29)

A second independent review of the **original** draft. Each point was
located by content, checked against the current text, the code and the
review's probe files (`identity.log`, `planning-probes.log`,
`wall-probe.log`, `normal-tails.log`), and recomputed by the planning
script where it involves numbers. The probes' conclusions were not taken on
trust. None of the changes is a user acceptance of a decision.

| # | Point | Verification | Change |
|---|---|---|---|
| 1 | WKB order; calling both entry points compresses twice; test with both effects nonzero; pass post-collision bins and their snapshot identity | Confirmed: `PrepareInterval` advects (cpp:421–448) and then calls `PrepareSpectralWork` (:450) | Already covered: one WKB call per fixture (2.5, 2.6; review 1 item 3) and the snapshot chain `S_a -> S_b -> S_c` (4.4; review 1 item 9). New: FWE29 item 13 checks the production order on L1-PI and L1-X, where transport and compression or k shift are both nonzero; the reversed order misses by `1.77e-4 W0`, a double call by `2.469e-2` (S9) |
| 2 | Identity cuts must keep exact budgets and pinned charts; projection uncertainty in the ledger; WKB bound independent of the stage's residual | `identity.log` shows nonzero tails `B_lo` at four of five cuts, which a reseed would drop. Its five cuts show no pitch change, so the two-ULP claim is not in the supplied log; it is plausible, since rebuilt orbits come from rounded momenta (A4 plan 2.4). No engine was run here | Already covered: the exact no-op `Rebase` path (4.3; review 1 item 4), `R_proj` with bound `ulp(W)/2 + e_B` (2.7), and `B_WKB` (3.6; review 1 item 2). *Superseded by reviews 3 and 4:* `R_disc` at the reseed, `B_WKB` rebuilt from the actual arithmetic, and magnetic bounds doubled (2.7, 3.6) |
| 3 | The qualification must separate weight, pitch-step and mesh errors; common bias; one-branch ratio; several `h`; held-out `N`; wall and domain at every scored time | Partly covered by review 1 (four sizes, wall at `2T`). S7: the remainder check equals `(1/45)(m_16 - P(16))`, a held-out-`N` test; a common bias cancels in it and is caught only by the R comparison; six SE of `X_2` exceed `A_h` by `129` (`h = 1/256`) and `32` (`1/128`). `wall-probe.log` (`3.1e-7` outside a support at `2T`) agrees with S5I's `3.17e-7`. S5I adds chart-edge mass `8.02e-8` and a domain effect `2.61e-8` at `2T` | The qualification repeats at `h = 1/128` (about `1.0 h` more) with an `h` consistency check; 3.3 states the held-out and common-bias roles and the insensitivity to `A_h`; FWE24 item 7 bounds the domain at `T` and `2T` (5.4). R's own mesh error is separated by its Richardson value; its finest-mesh error at `2T` is `1.05e-7` (S5b), far below the qualification's resolution |
| 4 | F2 depletion is reachable | Confirmed: 16 draining moves per particle take the plus pitch from `0.3830` to `0.4455` and the minus pitch from `0.4166` to `0.3541`, inside the supports (S7). Review 1's revision had kept an automatic FAIL on the strength of a normal-tail estimate | Depletion is part of the finite process: the simulator implements it, FWE26 item 5 records counts and reports ERROR instead of FAIL, and a depletion voids a qualification ensemble (3.3, 5.4, D10). The normal tails are called estimates, not bounds |
| 5 | X violates the acceleration restriction; select `FullGyrotropic` | Confirmed: constant-`a` X has `b . DU/Dt = a^2 x`; the struct defaults to `ReducedFieldAligned1D` (`sep_focused_transport_core.h`:57–58). Review 1 had limited X to its centroid; the mover was then tested only on P, without the strain terms | X is now the decelerating extension `a = a0/(1 + a0 t)`, with `b . DU/Dt = 0` on the axis and rederived maps (1, 2.6, D5). The adapter sets `FullGyrotropic` and freezes the background at the call midpoint (4.2, A5.4, D7). FWE29 item 2 adds the strain path on L1-X; new mutants for the strain sign and the default mode (section 8, S9) |
| 6 | Exact event order at cuts; migration residual and deadline; X1 witness | Confirmed: the draft named no owner for events due at a cut, and the final `Rebase` (validity a single instant) cannot fire them | Events due at a cut belong to the collision substep that starts there (4.4, ambiguity 11, D4). FWE31 item 8 tests reactivation at both rebases with a restart between. Migration takes the residual at the cut with the source rate and the deadline from the destination rate (4.5, FWE31 item 7, D6). The unequal-rate witness is already covered: destination bins `1.25` times the source's (4.5; review 1 item 13) |
| 7 | Exact binomial limits for FWE27 | Reproduced: worst class `6.11e-8` at `K = 2` (the review's `6.109e-8`, class `(6, 5)`, expected `39.9`) and `4.28e-8` at `K = 4` (S6) | Already covered: FWE27 statistics and D11 (review 1 item 14) |
| 8 | FWE30 needs a resolution requirement for small paired differences | Checked against 5.7 | Already covered: resolution `SE(p) <= 1/6` is defined and shown infeasible, and FWE30 checks the law at fixed `K` (5.7, FWE30; review 1 item 11) |
| 9 | I5 holds only on reflecting components | Confirmed: an absorbing stop sets `n/m = 0` and drains the component next to it | I5 (2.3) and FWE24 item 3 restricted to reflecting components |

### Independent review 3 (2026-11-29)

A third independent review, of the plan as revised after review 2. It
confirmed the one-branch resistance, the two-branch phase measure, the face
conservation identities and the first-order accuracy of the donor-cell WKB
step. Each of its four points was checked against the code, and recomputed
by the planning script where it involves numbers. All four were confirmed.
None of the changes is a user acceptance of a decision.

| # | Point | Verification | Change |
|---|---|---|---|
| 1 | Define a half-open collision advance. A5 gives an event due at the right edge to the next substep, but A4's `Advance` fires it at equality. Preserve A4 and test an active deadline at the cut, two co-due keys and restart | Confirmed: `Advance` fires when `deadline <= cutoffS` (engine cpp:643), and the driver looped `Advance(t^(n+1))`. An active deadline at `t^(n+1)` therefore fired in substep `n` on that substep's background, contrary to 4.4. Drawn deadlines hit a cut with probability near zero, so the exact laws are unaffected; constructed clocks, due clocks and restarts are not | A5.3 adds the half-open `AdvanceBefore`; A4's `Advance` and FWE01–FWE23 are unchanged (4.3, 4.4, A5.3, D4, ambiguity 15). FWE31 item 9 tests an active deadline at the cut, two co-due keys and a restart between, and a closed-`Advance` driver mutant must fail it (section 8). The restart image is the engine state, including the two-term budgets (4.4) |
| 2 | Correct the energy ledgers: the migration receipt is `E_out - E_in`; distinguish reading a projected budget from discarding its low term; `B_WKB` must include the binary64 advection stores, accumulation and residual arithmetic | Confirmed. (a) With receipts positive for energy received, the migration receipt is `E_out - E_in`. The drafted `E_in - E_out` gave each cell a residual `2 (E_in - E_out)` that cancelled in the sum. (b) The post-collision projection was booked as `R_proj`, but the no-op `Rebase` keeps the tails, so a no-op cut booked energy the engine still held. (c) `PrepareInterval` stores each advected bin in binary64 (cpp:439) outside every recorded term, sums its totals with binary64 `+=` (cpp:475–481, 495–497) and evaluates its residual in binary64 (cpp:506–507). The drafted bound assumed one rounding of a long-double sum per term | (a) 2.7, 4.5, FWE31 item 7, D6, and a reversed-sign mutant. (b) A projection is a read. The discard receipt `R_disc` is booked at each full-path reseed and `e_B` enters the bound there; a no-op cut books exactly `0 J` (2.4, 2.7, 3.6, 4.3, 4.4, 10.4, FWE29 item 3, FWE31 item 5, a mutant). (c) `B_WKB` lists each store, sum and residual operation of the two functions with its unit roundoff and is evaluated from public operands (3.6) |
| 3 | Keep FWE26's conclusions within what is measured. A fourth-order term passes all four size checks, meets the stated assumption and shifts the extrapolated limit | Confirmed: `c4 = -12.047 c3` makes the held-out difference exactly zero, is `0.753` of the `c3` term at `N = 16`, and leaves `X_2` the error `4.488e-8 c3` for every `c3` (S7). The four-size Richardson coefficients are correct | The held-out check is a consistency check. The inferred bound `(abs(X_2' - X_2) + 6 SE)/63` and its `1.9e-5` figure are withdrawn. A passed qualification shows agreement at the measured resolution (`1.94%` of the `2T` signal), and A5 claims no remainder bound (3.3, 5.4, A5.9, D10). FWE26 itself is unaffected: it scores the engine against the simulator at equal `N` and `h` |
| 4 | Specify the simulator's depletion path. Scaling cached rates by bin energy is valid only at fixed target geometry, and A4 shortens targets near depletion. Give a checked fallback and an exact small depletion fixture; the G4 trees avoid that regime | Confirmed: `ChooseSharedTarget` places a draining target at the root when the move would overdraw the bin (jump cpp:446–545), and the rates are moment-matched to the actual distances (cpp:1652–1662). The draining rate then tends to `2 d abs(a)/h` instead of zero. G4 and G4-2 stop on any depletion truncation by construction | A5.7's checked fallback: a per-bin heap of reader move costs, and closed-form rates on the actual geometry near depletion, counted per ensemble. G4-D, an exact law with `1.5` quanta per bin, validates the simulator, and the cached-rate mutant fails it at `16.2` and `16.5` SE (5.6, S6D, A5.7, A5.9, FWE26 and FWE30 predecessors, section 8, D10) |

### Independent review 4 (2026-11-29)

A fourth independent review, of the plan as revised after review 3. It
found the half-open collision interval, the migration receipt sign and the
limited Richardson claim correct, and G4-D a concrete test of the
simulator's depletion-limited rates. Each point was checked against the
plan, the code and the planning script. A parallel read of the harness and
of A4's closure evidence supplied the measured costs of point 4. All points
were confirmed. None of the changes is a user acceptance of a decision.

| # | Point | Verification | Change |
|---|---|---|---|
| 1 | Two conflicts in the no-op `Rebase`. `AdvanceBefore` can leave an active deadline equal to `nowS` with its due flag false, which a no-op final `Rebase` keeps, while FWE31 item 9 requires a due restart state. Migration must invalidate cached rates and reader membership. Validate inputs before either path | Confirmed. The no-op path leaves clocks untouched, while the full path's `RerateClock` marks such a clock due (engine cpp:279). The no-op test compared only the background, the momenta and the bins, so an arrival with unchanged momenta into an unchanged destination could keep rates prepared on the source bins. Validation came after the no-op test | `AdvanceBefore` marks a clock due when its deadline equals the cut (4.3, ambiguity 15, D4), and FWE31 item 9 (d) checks the due state after a no-op final `Rebase`. Validation is now step 0 on both paths. The no-op test requires an unchanged key set, and migration clears the particle's source-cell rates, targets, read-bin lists and reader entries (4.3, 4.5, D6). FWE31 item 7 tests an arrival into an unchanged destination. Two new mutants (section 8) |
| 2 | Carry magnetic errors into the total-energy bound with the factor 2, `e_B` too; write the signed discard receipt into the equation; include the rounding of the compression-work computation | Confirmed. Identity 2.4 is in total J with `2 DW_B`, but 3.6 added `B_WKB` and `e_B`, both magnetic J, undoubled. The discard was described only in words. The work `finalSum + escapedB[0] + escapedB[1] - initial` (cpp:245) has three long-double roundings that `B_WKB` omitted | 2.4 gains `DE_discard = 2 sum R_disc` (signed) and `DE_migration = E_out - E_in`. The bound takes `2 B_WKB`, `2 e_B` and twice the `R_disc` accumulation, and `B_WKB` states its unit and adds the work-term rounding (2.7, 3.6). The binary64 store and accumulation terms stay |
| 3 | Correct the G4-D probability labels; narrow the FWE26 claim throughout | Confirmed. S6D summed emptied-bin probabilities over the resolved paths only, so they are `P(emptied, n <= 6)`; with the overflow the unconditional value lies in `[0.031395, 0.035828]` for the plus bin at `K = 2`. FWE26's purpose and the scope claimed convergence to R's continuum, although at fixed `h` the weight limit keeps the lattice's pitch-discretization error | Joint labels and unconditional intervals in 5.6, 11 and S6D's output; the class test uses the joint classes and the overflow class. FWE26 is renamed "two-branch finite-process agreement and consistency with the continuum". Section 1, FWE26, section 8 and D10 claim finite-process agreement at equal `N` and `h` and consistency with R at the measured resolution, with no convergence claim |
| 4 | Write the nightly contract into the plan: the six Routine cases and bounded F2/P1 regressions as the nightly gate, full ensembles in scheduled qualification jobs, and one-, two- and eight-rank agreement if replicas are sharded | Confirmed: D1 made FWE26 and FWE30 Extended, but no nightly budget or execution contract existed. The harness read found three things. Every rank runs the full keyed case and ranks are not compared (component_tests.cpp:1086–1088, 1436–1446). A4's `run_tests.py --all` keeps every Extended ID (run_tests.py:1021–1023). A4's strict FWE22 took `4,559 s`, `4.27 µs` per counted re-preparation against the assumed 1 µs | The execution contract of section 7 and D12 cover: the nightly gate (six Routine tests, bounded deterministic F2 and P1 items in FWE29 and FWE31, a Routine-only selection, at most 15 min added); replicated native layouts with a per-rank digest; sharding rules with one-, two- and eight-rank agreement; scheduled qualification jobs with multi-night rules; the measured cost (5.4, FWE26, FWE30, 10.4); and the user's choice of the sanitizer layout's scope. A5.10, section 8, D1 and D11 follow |
| 5 | Before freezing: refresh 10.1 from STATUS.md, record the current script digest and the S6D run in 5.0, and reconcile L1-X's WKB entry point in 4.2 | Confirmed. 10.1 still described A4 before its closure campaign. 5.0 named the review-2 digest. 4.2 called `PrepareSpectralWork` the only WKB call for X, while 2.5 and 2.6 give L1-X `PrepareInterval` | 10.1 restated from STATUS.md and the A4 closure record. 5.0 records the review-3 complete run and the review-4 S6D run with their digests. 4.2 corrected. A missing reference directory is now ERROR, as in A4 (section 7) |

### Independent review 4, second pass (2026-11-30)

Review 4 was submitted again. Its line numbers refer to the plan before the
first pass, and every point it raises is applied there (table above). The
second pass re-read each revised section against the code and found the
following gaps, which the review did not raise. None of the changes is a
user acceptance of a decision.

| # | Gap | Verification | Change |
|---|---|---|---|
| 1 | `B_WKB` assumed the ray map's arithmetic is absorbed into the work. That holds only for `theta != 0` | `PrepareSpectralWork` records the work as exactly `0 J` when `theta = 0` (cpp:245). Its remap products (cpp:212–223) and escape integrals (`log1p`, `expm1`; cpp:124–129) then stay in the identity. L1-X has `theta = 0` and a k shift, so FWE29 item 10 could false-FAIL there | A `theta = 0` term in `B_WKB`: `5 u_ld sum_old W_old` for the remap pieces, and `(8 + 2 a_lib) u_ld` relative per escaped piece, with the libm allowance `a_lib` declared by A5.5 and confirmed by A5.9 (3.6, FWE29 item 10). The unit of `B_WKB` is stated as magnetic J throughout |
| 2 | `Rebase` step 0 required a finite deadline for every armed clock | A paused clock that is not due has no finite deadline. `Advance` checks only active clocks (engine cpp:633–637) | Step 0 checks active clocks (armed, positive rate); the due normalization of `AdvanceBefore` also names active clocks (4.3) |
| 3 | Step 4 said an arrived particle is "prepared from scratch", which reads as a new clock | §4.5 keeps the clock and its residual | Rates, targets and reader entries are prepared from scratch; the kept clock is re-anchored from its residual with no new draw (4.3, D6) |
| 4 | The no-op test compared "the stored key set", which nothing records | A cell keeps no record of the keys it last prepared | `MigrateParticle` sets an arrival mark and increments the source cell's departure count; either forces that cell's full path (4.3, 4.5, A5.6, D6) |
| 5 | Keys must be unique across cells | With one campaign seed, a stream is keyed by the particle key alone (engine cpp:255). A4 checks uniqueness only within a cell (engine cpp:604) | The driver checks global key uniqueness at initialization; FWE31 item 7 tests it, with a mutant in section 8 (4.5, A5.5, D6) |
| 6 | FWE31 item 9 (d) compared the whole clock state with case (a) | The two runs have different bins, so their rates differ | Only the due flag, deadline and anchor depth are compared |
| 7 | The execution contract predated the A4 commit prepared on 2026-11-30 | That commit adds `run_tests.py --all --exclude ID` (refusing Routine IDs), excludes FWE22 from the nightly, raises the `sep` runner's limit (to 180 min, then to 210 min in a follow-up) and runs FWE22 in the weekly long routine | The nightly selection uses `--exclude FWE26 --exclude FWE30`. The budget states the runner's expected time and limit. Qualification jobs use the long routine, whose 32-h window fits FWE30 strict or native but not FWE26 (section 7, D12) |
| 8 | The scope heading, the §3.3 heading and the roadmap row still read as a two-branch continuum limit | Point 3 asked for the narrowed claim throughout | Section 1 item 2 and section 3.3 are titled "the jump generator against the continuum", and the roadmap row states how A5 tests A4 decision D3 |

### User decisions (2026-11-30)

| Decision | Accepted | Consequences recorded in the plan |
|---|---|---|
| D10, minimum detectable effect of FWE26 | 20% of the `2T` mean-field change for the means, 20% relative for `N Var(W+)`, detected with probability `0.99` | 3.3, 5.4, FWE26 and D9: the pilot's variances now set the replica counts for this fixed MDE (planning `R1 = 1.41e4`, `R2 = 3.68e3`, `36`–`54 h` per unsharded strict layout). The rest of D10 was accepted later the same day |
| D12, execution contract, with option (a) | The nightly contract and the scheduled qualification jobs of section 7; the ASan/UBSan layout of FWE26 and FWE30 scores the full ensemble at the approved power, split by global replica ID | Section 7 (sharded qualification layouts, scheduler, cost), section 8 (gate unchanged; every layout sharded and merged in fixed order), A5.10 (sharding), 10.4. About `19`–`29 h` for the four layouts of both tests at 16 processes |
| D1–D12, all as recommended | Every decision of section 9, including D4 with the readings of ambiguities 11, 12 and 15 (10.5) | The design choices are fixed. The test IDs FWE24–FWE31 stay provisional until the plan itself is accepted (D1). FWE26 and FWE30 are accepted only after the A5.7 pilot, and engine-dependent tasks start only after the A4 gate closes (D9) |
| L1-X placement (review 8, below) | Reference caps at `2e8` and `4e8 m` from the flow origin (`X_lo = L0`), no translation | 5.8, 4.1 and A5.9: the face areas, first moments, cap fluxes and signed cap sweeps that A5.9's independent calculation uses |
| FWE31 agreement bound (review 9, below) | `1e-12` relative for X1's independently computed event times, bins, rates and remaining depths; exact keys, event indices, marks and order; bitwise rollback images | FWE31 item 7 and 5.9 (freeze margins); A5.9 confirms the bound against a 256-bit recomputation |
| L1-X per-cap pressure work (review 9, below) | Each cap scored through `EvaluateBoundaryFlux` on the stage's inputs, plus the stage's cap sum; no per-cap fields added to the production WKB ledger | FWE29 item 5 and its two controls (section 8) |
| A5.7 pilot sizing (decision D9) | Engine replicas `R1 = 14,043` (FWE26, `N = 64`, bound by `W-/W-0` at `2T`), `R2 = 3,928` (FWE26, `N = 256`, bound by `N Var(W+)` at `T`) and `130,442` (FWE30, bound by `W-/W-0`), with simulator ensembles 16 times larger. Source: the pilot report `test_output/srcSEP/a5-reference-development-final/pilot-summary.json`, SHA-256 `3fd100552ec9cdd432be67738c411ba1cdc25ccc3bb01b3df8bb6ee7894c0c45`, whose design record (`design.json`, SHA-256 `b2d4463686f87ee7c395e00d13d2fb900772569010ec53712321d1ea4e7f0045`) was written before any draw; an independent rerun reproduced every pilot output byte for byte. FWE26 and FWE30 stay out of the nightly (D12) and run only in the weekly long routine, split 16 ways; a qualification attempt may span two long-routine windows under the multi-night rules of section 7 | Replaces the planning sizes of 5.4 and 5.7 in FWE26 and FWE30. Section 7: about `22`–`33 h` for the four layouts of both tests at 16 processes, at A4's measured preparation cost, until the cost-only engine probe measures it. A5.9 freezes these counts; the accepted 20% MDE and the six-SE thresholds are unchanged |
| D6 and D12, as corrected by review 5 (below) | The revised X1 migration fixture (D6) and the nightly membership check scoped to the FWE group, with the nightly's other membership preserved (D12) | 5.9, FWE31 item 7 and section 7. The review's proposed amendment to D10 was not adopted, and D10 stands as first accepted |

### Independent review 5 (2026-11-30)

A fifth independent review, of plan `abbce1b0511d` against source revision
`88df521`, with its detail in the reviewer's file
`/tmp/srcsep-a5-correctness-review.OFI01T/REVIEW.md` (not part of the
repository). It found the continuum equations, the factor of two, the
half-open chronology and the nightly/qualification split sound. Every point
below was checked against the code and the planning script, and recomputed
where it involves numbers. All were confirmed. The decisions D1–D12 had been
accepted before this review; changes that touch them are marked.

| # | Point | Verification | Change |
|---|---|---|---|
| 1 | X1 must be constructible and its per-cell ledger independent | Confirmed. The two-cell donor step changes the destination: `1.25 W + f (W - 1.25 W)` (cpp:403–440). The stage's ledger is one total per tube (cpp:491–498). "Clock unchanged" contradicted the new deadline. A4's `Initialize` needs a populated cell (engine cpp:543) | X1 is specified with frozen geometry, spectra, particles, clocks and cut times, and its values are computed (5.9, SX1). Rates are scored on the post-WKB destination bins. Each cell's ledger takes the signed shared-face flux with the factor 2 (2.7). Migration-time and post-`Rebase` assertions are separate (4.5). The unchanged-destination case is a focused test on fixed cell images. New controls: a stale destination rate and a one-cell shared-face receipt (FWE31 item 7, section 8). **User confirmed the D6 correction on 2026-11-30.** |
| 2 | FWE27 needs one definition of its scored energy statistic | Confirmed. The script divided the tree sum by the retained mass for its table (`1.004590580` at `K = 2`), while item 2 scores the truncated moment (`1.003232144`). The splitting distance omitted the overflow class. The G4-2 text said one event changes both bins | The truncated `E[Y]` and `E[Y^2]` are frozen from the tree, and the estimator divides by the full replica count (5.6, FWE27 item 2, A5.9). A depth-2 denominator check fails a retained-count denominator at `119` SE. 90 checks are listed as 82 class and 8 moment checks, with the tail sums called Bonferroni bounds and the marginals diagnostics. TV distances `0.006639` and `0.008304`. G4-2 prose corrected. Material-map modes explicit (A5.7) |
| 3 | FWE26 lacks an evolving-bin target for `Delta Var(E)`; sizing; initial law | Confirmed. S5b exported only the bin ratios; S7 sized `Delta Var(E)` from a frozen-bin Monte Carlo mean and from `2T` only. The mesh removes `5.68e-32` of the Gaussian weight at `delta = 0.003`, as the review computed | Six continuum targets with mesh errors and `A_h` (5.4, S5b). Sizing over all eight checks and both times, integer counts 14,122 and 3,877, a declared sizing margin and achieved powers (3.3, 5.4, S7). One initial law, conditioned on the common support (5.4). The pair-covariance caveat for `N Var(W+)` (3.3). FWE24's column-sum check is absolute, with a planted sink (FWE24 item 4). The handling of a depleting replica is spelled out; the review's proposed D10 amendment is not applied (section 9) |
| 4 | Rebase input, event ownership and the restart image | Confirmed. `ValidateSpectrum` checks neither authority nor provenance (`sep_resonant_collision.cpp`:111–134). Section 2.5 and the entry-point table still used the closed interval and `Advance`. A restore inside a substep was promised without a defined image | `Rebase` requires `ValidationStudy` and provenance on both paths (4.3 step 0, FWE31 item 6). Half-open ownership throughout (2.5, 4.2). A step-end image guard for scheduled and forced firing (4.3, FWE31 item 9 e–f). The suspended-substep image and its restore-then-fail test (4.4, FWE31 item 2) |
| 5 | Nightly and closure contracts | Confirmed. The nightly's `--all` deliberately runs other Extended cases such as IV06 (component_tests.cpp:1211–1214), so "Routine-only" and "no Extended ID ran" were wrong. Section 6 contradicted D9's exception. Section 8 omitted D12. A5.12 and section 8 gave different mutation rules | Membership check scoped to the FWE group, other membership preserved (section 7; **user confirmed the D12 wording on 2026-11-30**). Measured aggregate cost with FWE27's controls. Qualification input manifest and merge rules. Section 6 start conditions follow D9. D12 execution records in the closure table. One mutation rule: the named assertion must FAIL (section 8, A5.12) |
| 6 | Floating-point bound and wording | Confirmed. `a_lib` was called an ulp allowance but applied as a multiple of `u_ld`. The final signed sum had no stated bound. FWE29 item 3 asserted a zero low limb on every path | `a_lib ulp(r)` per libm result, 256-bit enclosures for L1-X's inputs only, the long-double format recorded, and a separate bound for the final signed sum (3.6). FWE29 item 3 depends on the path, and L1-S starts with a nonzero low limb (5.8) |

### Independent review 6 (2026-11-30)

A sixth independent review, of the plan after review 5. It kept the revised
FWE26 targets, the FWE27 truncated statistic and the D12 split of nightly
and qualification runs. Every point was checked against the script and the
code and recomputed. All were confirmed. No decision of section 9 changes.

| # | Point | Verification | Change |
|---|---|---|---|
| 1 | X1's first-half-step energy ledger has the wrong expected total | Confirmed. The script added plus- and minus-branch fluxes after normalizing each by its own bin energy, and reported a sum of zero. In joules the receipts are `-8.4502423e-12 J` (A), `+8.3161560e-12 J` (B) and `-1.3408633e-13 J` for both, the net exterior-cap receipt. An omitted receipt changes a residual by `2 abs(F)` and a reversed one by `4 abs(F)`; planted in one cell, the two-cell sum detects it as well | SX1 converts to joules before summing and prints all three values and both error sizes. 5.9, FWE31 item 7 and the mutant table give omission and reversal separate expected residuals, and no longer say the sum cannot detect them |
| 2 | The G4-D depletion-rate limit drops the drift term | Confirmed. With the draining distance `W/abs(a)` and the opposite distance `h`, the limit is `d abs(a) (2/h + beta)` for an upward drain and `d abs(a) (2/h - beta)` for a downward one. The plan and a script comment had `2 d abs(a)/h`. The evaluator itself uses the full equations and was right | 5.6 and the script comment corrected, with the two source values (`-5.48%`, `+5.33%`). S6D checks the limit from positive energy on each branch and the zero rate at zero energy; A5.7 requires the same of the evaluator and the simulator |
| 3 | FWE31's post-migration event needs an explicit time and draw | Confirmed. The published X1 run is event-free to `4 s`, whose committed image refuses `Force` (4.3). `Fire` draws a mark only for `Mark::Drawn` (engine cpp:414–421), so a forced mark does not test the stream | The run forks at `t^1`. The main copy keeps the published positions, deadlines and outer-cap rollback. The fork forces one event of M with an explicit mark inside the collision substep of step 2 to check the destination debit, and compares the raw keyed uniform and the next optical-depth draw with an unmigrated control (5.9, FWE31 item 7) |
| 4 | FWE29 fixtures | Confirmed. L1-S started at its reservoir for the no-op check, but its K12 figure comes from the evolved S1 state. L1-X did not say how the energy is divided among its four bins, nor give its tube and time interval | L1-S has two starting images, with the cut each assertion uses. L1-X fixes its bin edges, an equal quarter of each branch's energy per bin, its tube and `a0 = 1.64455e-2 1/s` over `K = 4` steps (5.8) |
| 5 | FWE27 check count | Confirmed: a statistical depth-2 denominator check would have been a 91st scored check | The denominator check is deterministic, on eight constructed contributions, and the count stays 90. Class-tail sums are called Bonferroni upper bounds throughout, and the moment-tail figure a normal approximation (5.6, FWE27, script labels) |
| 6 | FWE26 and FWE30 pilot rules | Confirmed: the 99% limits had no estimator or pilot size, and K10's two effects have opposite signs | A batch method frozen before any pilot sample: 8,192 replicas in 32 batches, upper limits for the variances and for `kappa - 1`, and for FWE30 a lower limit on the magnitude of each branch's effect, with no acceptance if it reaches zero (3.3, FWE30) |
| 7 | A5.10 still said "a Routine-only nightly selection" | Confirmed | Replaced by exact Routine membership within the FWE group, with the existing non-FWE membership preserved (A5.10) |

### Independent review 7 (2026-11-30)

A seventh independent review, of plan `bd160a139914`. It reproduced X1's
first-half-step receipts. Every point was checked against the code and the
script and recomputed. All were confirmed. Two points clarify accepted
decisions (D3, D12), both confirmed by the user on 2026-12-04.

| # | Point | Verification | Change |
|---|---|---|---|
| 1 | FWE31 expects an event-free rollback step, but a particle fires in it | Confirmed. RB's substep rates are `0.200645104`, `0.200209805` and `0.199783169 1/s`, so its constructed clock expires at `4.992527 s`, before M2 reaches the outer cap in the last material half step (SX1). The published trajectory through `4 s` is correct | The third step is specified as a rollback after a staged collision: the event's key and mark are frozen, the candidate must reach the outer-cap rejection, and both cells must equal their committed `4 s` images, with budgets, particles, clocks, event indices and streams (5.9, FWE31 item 7) |
| 2 | D3 and FWE29 prescribe incompatible bin configurations | Confirmed. D3 forbade any two-branch fixture with two populated bins of one branch, while L1-X populates four. The reason for D3 lies in R's mesh | D3's rule is scoped to fixtures compared with R. L1-X is authorized as a ledger fixture with forced events inside one bin, and claims nothing about transmission across a populated interface (2.2, 5.8, D3; **user confirmed 2026-12-04**) |
| 3 | FWE30's pilot formula can qualify an effect of the wrong sign | Confirmed. `abs(mean) - 2.453 SE` accepts a large reversal, and with no effect either tail can clear it. The plan predicts `+9.13e-4` for `W+/W+0` and `-8.14e-4` for `W-/W-0` | The paired difference is `K10 - correct` with `s+ = +1`, `s- = -1` and `L = s x mean - 2.453 SE`. Both `L` must be positive, each branch is sized from its `L`, and the power check is `SE_comb <= L/10`. The six-SE threshold is unchanged (FWE30) |
| 4 | Specify the geometry checks that actually execute | Confirmed. Section 4.1 assigned induction, continuity and the GCL to `PrepareInterval`, which G4, P1 and L1-P never call. `PrepareAffineInterval` also needs quadrature nodes, positive weights, a declared budget and provenance (kinematics cpp:270–340) | A table for P, X and S with the reference geometry, the quadrature, the endpoint checks and the call that enforces each. For spectral-only P the driver checks the endpoint identities directly (4.1) |
| 5 | The planning generator can return exactly `1.0` | Confirmed with the review's key: the 53-bit value `2^53 - 1/2` is not representable and rounds to `2^53`, giving `-log(U) = 0`. The production generator rejects a zero mantissa and cannot return `1` (`sep_transport_common.cpp`:415–424) | The planner uses `(k + 1/2) 2^-52` from the top 52 bits, checks both endpoints and the offending key on every run, and S7 and S8 were regenerated with no change in any printed line (5.0) |
| 6 | Use the qualification manifest to trigger qualification jobs | Confirmed. The trigger named five source groups and A5.11, the predecessor comparator, while the manifest also covers WKB, geometry, focused transport, RNG, scoring, merge code, fixtures and build options | The job's manifest digest decides both when a job is due and whether a stored result is valid, with a scheduler self-test for a WKB-only and a scoring-only change (section 7, D12; **user confirmed 2026-12-04**) |
| 7 | K12's half-step supply error uses `M = 8`; S6D's comparisons only print | Confirmed. FWE29 runs four outer steps. S6D exited successfully whatever it printed | The `M = 8` figure is marked as an S9 illustration, and A5.9 freezes FWE29's own value (5.8, section 8). S6D asserts `2e-6` relative at a draining distance `1e-6 h` and exactly zero rates at `W = 0` |

### Independent review 8 (2026-11-30)

An eighth independent review, of plan `92263ccd7e1b` (SHA-256 prefix of the
file reviewed) against source revision `c9403c0`. It reproduced RB's first
event at `4.992527 s` and the remaining depth `0.512610`. Every point was
checked against the code and the script, and recomputed where it involves
numbers. All four were confirmed. No decision of section 9 changes. One
change, the L1-X placement, is a fixture choice; the user confirmed it on
2026-11-30.

| # | Point | Verification | Change |
|---|---|---|---|
| 1 | X1's clock calculation stops being valid after RB's collision | Confirmed. SX1 held every rate through `6 s` and modelled no event, so M's and M2's depths at `6 s` used the pre-collision rate `0.08681170 1/s`. For RB's four possible first marks the re-rated rate is `0.08217682`–`0.09144658 1/s`, as the review found, and the depths at `6 s` become `0.507940`–`0.517279` (M) and `0.473383`–`0.482722` (M2) if nothing else fires. RB's re-armed rate, `0.160731`–`0.253911 1/s`, allows a second event. RA reads cell A and is unaffected. The first-event time is exact | The first-event time is kept as a verified result. The M and M2 depths are labelled pre-collision values, and the four-mark values are added (5.9, SX1, P27). A5.9 applies each keyed mark, updates the bin, re-rates its readers and freezes the sequence through `6 s`. FWE31 item 7 scores the candidate against that sequence, then the outer-cap rejection and the bitwise rollback to the `4 s` images (5.9, A5.9, FWE31 item 7) |
| 2 | FWE27 names the wrong collision entry point | Confirmed. FWE27 listed `Advance`, while 4.2, 4.3 and D4 have the driver call only the half-open `AdvanceBefore` | FWE27 lists `Rebase` and `AdvanceBefore`. It notes that its drawn deadlines cannot distinguish the two rules, and that FWE31 item 9's constructed deadlines are the direct check of endpoint ownership |
| 3 | L1-X needs explicit cap positions | Confirmed. With `U_x = a(t) x`, a material cap at reference `X` sweeps `A0 X Delta eps` per interval. `EvaluateBoundaryFlux` takes the pressure work from each cap's plasma swept volume (`sep_polarized_wkb_transport.cpp`:180), and `ReferenceValid` and `SurfaceVolumeRate` take the cap positions from the faces' first moments (`sep_material_tube_kinematics.cpp`:180–206, 221). The particle map, the spectral stage and the Alfvénic cap fluxes do not depend on the placement | L1-X declares its reference cell relative to the flow origin, with no translation. It also gives the outward face areas, the first moments, the cap magnetic fluxes, and the signed cap and lateral sweeps that A5.9's independent calculation uses (5.8, 4.1, A5.9). Recommended placement: `X_lo = L0`, which puts both caps in motion with unequal outward sweeps of opposite sign (`-V Delta eps`, `+2 V Delta eps`). **Confirmed by the user on 2026-11-30**; the lower cap at `x = 0` and a centred tube were the alternatives |
| 4 | FWE26 overstates what its pilot guarantees | Confirmed. 3.3 said that a correct engine "does not reach the under-power ERROR merely because a pilot variance was estimated low", while the same section calls the 32-batch Student-t limit approximate. The batch estimator of `kappa - 1` was not stated | The upper limit is described as a sizing margin that reduces the risk of under-power, not one that prevents it. Each batch's estimators are stated: `s^2 = n m_2/(n - 1)` for the variances, and `kappa - 1 = G_2 + 2` with the sample-size-adjusted excess kurtosis `G_2`. The finite-sample correction is stated: `G_2` has mean zero for a normal parent, where the plug-in value is biased by `-6/(n + 1)`. For other parents a bias of order `1/n` remains and is not covered. The achieved-power check and the accepted 20% MDE are unchanged (3.3) |

### Independent review 9 (2026-11-30)

A ninth independent review, of plan `57b8ebf442e5` (SHA-256 prefix) against
source revision `b70fabc`, whose srcSEP tree equals `c9403c0`. It
reproduced RB's first event, the four re-rated rates, the conditional
depths and the second-event probabilities of SX1. It also reproduced
L1-X's first-half-step sweeps and pressure terms, and kept the review-8
changes to FWE26 and FWE27. Both points were checked against the code and
recomputed, and both were confirmed. No decision of section 9 changes.
The user confirmed on 2026-11-30 the two choices the changes made: the
`1e-12` relative agreement bound of FWE31 item 7, and scoring L1-X's caps
through `EvaluateBoundaryFlux` instead of adding per-cap fields to the
production WKB ledger.

| # | Point | Verification | Change |
|---|---|---|---|
| 1 | Make the FWE31 event sequence reproducible across seeds | Confirmed. `TestSeed` makes `--seed` and `--repeat` change the campaign seed (parent plan section 2). `DrawMark` orders the marks `(+, -h)`, `(+, +h)`, `(-, -h)`, `(-, +h)` (engine h:20, cpp:189–202), while SX1 listed `+h` first, so a uniform of `0.20` maps to different marks. `Initialize` consumes the first uniform when it arms a clock (cpp:616), and `SetFixtureClock` keeps that stream position (cpp:663–679), so RB's first mark is the second uniform at event index 0. A5 gave no agreement rule for independently computed values, defined no way to read the candidate's events, and stated M2's `2.1 L` as a fact | 5.9 states the engine mark order, the stream position and a frozen record (campaign seed, stream positions, per-event uniform, intervals, mark, time, bins, rates, depths), with margins that stop the freeze near a boundary. FWE31 item 7 requires exact keys, event indices, marks and order, and `1e-12` relative for times, bins, rates and depths, confirmed at 256 bits by A5.9; the engine's rollback images stay bitwise. At other seeds the engine is scored against an A5.7 run-time sequence, with ERROR if the fixture's preconditions fail. The suspended image keeps each `AdvanceBefore` outcome (4.4). SX1 lists the marks in engine order and labels M2's `2.1 L` a streaming prediction |
| 2 | Make FWE29 score the L1-X pressure work that A5.9 computes | Confirmed. FWE29 item 5 named only L1-PI. In L1-X's first half step the three face terms are `-9.154220e-11`, `+1.830844e-10` and `-9.154220e-11 J` and sum to zero (SL1X), so a total-only check misses a compensated error. The stage's ledger exposes only the side-wall term and the all-face total (`sep_polarized_wkb_transport.h`:137–138) | FWE29 item 5 scores L1-X's side walls from the ledger, each cap through `EvaluateBoundaryFlux` on the stage's inputs, the stage's cap sum, and then the total and the mechanical receipt, at every half step with the frozen donor density of each array, bin and face. Two controls in section 8: a lower-cap term reversed (lower-cap assertion fails) and an upper-cap term omitted from the stage's sum (cap-sum assertion fails). New script section SL1X; S9's fixture X now uses F2's horizon, with unchanged errors (5.0, 2.7, 5.8, A5.9) |

### Closure corrections after review 9 (2026-11-30)

- FWE31 item 7 now reads the actual rates and post-event budgets while
  each candidate update is still visible. Effective seed 64 exercises two
  opposite RB marks. Its terminal depth difference is smaller than the
  single-event estimate and both immediate rate changes remain observable.
- FWE29 item 5 follows the four-step forced ledger trajectory specified
  in 5.8. One interior plus-branch transfer couples particle strain to
  the subsequent donor, spectral and pressure-work calculations. SL1X
  checks positivity, the event bin and conservation of the remap plus
  escape for each branch on every half step.
- Section 8 identifies the two fixture reports required at closure. The
  previously accepted relative comparison tolerance, power criteria and
  required execution layouts continue to apply. The 8 December decision
  supersedes the nightly budget as an A5 qualification criterion.

### Independent reference development (2026-11-30)

- A5.1 implements the signed one-orbit mesh and the two-branch tensor
  finite-volume reference. The standalone checks cover R1 and F2 with
  exact scale, exit-time convergence, the initial continuum quadrature,
  face ledgers, uniformization, and chart wall and domain perturbations.
- A5.7 uses the sum of the rates as the cell event hazard. Conditional
  selection by branch, reader and direction recovers the marked generator.
  The reader tree tracks the sum of rates per joule and maximum draining
  cost, with the declared direct evaluation near depletion. The tree
  checks and shared-bin pilot used disjoint keys.
- The pilot results and feasibility estimates for D9 are recorded in
  [STATUS.md](../../STATUS.md). The user accepted the pilot sizing on
  2026-11-30 (user decisions, above). The A5.9 comparisons, driver-level
  checks and formal FWE verdicts remain open.

### Development replay of W1, E1 and X1 (2026-12-04)

The R reference evolves W1 and E1 from one occupied pitch node and absorbing
stops at both ends. Its one- and two-bin magnetic energies and stopped
fractions at the three W1 physical times agree with an independent Radau
integration on all six meshes from 16 through 512 faces (90 comparisons,
largest scaled difference `5.90e-12`). On the finest three meshes the
observed orders across those quantities range from 1.9987 to 2.0011.
The independent stopped-orbit
check recomputes the 40-digit Green integral and solves the discrete
backward equation for the exit time on all seven R1 meshes. The F2 and P1 reference samplers
accept explicit particle counts, pitch spacings and replica keys for the
grids of §3.3. Bounded sharded replays check that the rows depend only on
the physical inputs, seed and global replica ID.

For X1 the [256-bit replay](../../test/compare_a5_x1_sequence.py) checks
the canonical SI input values first and independently computes the marked
sequence through 6 s on the same encoded deck. Development seeds 0–7
exercise all four first marks and seed 64 reproduces the two-event example.
The full-width effective seed `2^63 + 64` exercises a distinct one-event
path although its low 32 bits equal 64.
The narrow-clock control changes key 3's terminal residual at seed 2 by
`1.32e-13` relative, above the `1e-13` reference allowance. Keeping guard
digits in the sum and optical-depth integration brings the discrepancy to
`7.23e-14`. The reviewed canonical freeze, native event comparison and
rollback remain separate gates.

### A5.2 development after A4 closure (2026-12-04)

The [lattice assembler](../../util/sep_finite_wave_a5_lattice.cpp) obtains
both directional rates from A3 support and step preparations at each
pitch node. It probes each populated bin separately and checks common
doubling before integrating the resulting directed population fluxes
and magnetic-bin work with A5.1's RK5(4) stepper. Separate development
decks use `h=1/16,1/512`, three cuts at 7, 91 and 307 s, lower-pitch
energy `3a/16` and, in the two-bin deck, upper-pitch energy `a/12`.
The C1 arm applies the actual A3 arithmetic-mean switch to these
preparations. The [runner](../../test/run_a5_lattice_development.sh)
checks the separate signed rate, its physical payment bin and the
integrated stop and wave histories. Scored W1/E1 membership and the
reviewed receipt remain governed by A5.9 and FWE25.

### A5.9 FWE27 independent statistical candidate (2026-12-04)

The [canonical SI deck](a5_g4_fixture.json), [tree derivation](derive_a5_g4_reference.py)
and [candidate receipt](a5_g4_statistics_candidate.json) enumerate the
82 scored classes and eight absolute truncated magnetic moments. The
four A5.7 ensembles each had 65,536 independent paths and met all 90
criteria. The largest observed absolute standardized discrepancy was
2.277. The exact binomial upper bounds plus the normal approximation to
the eight moment tails sum to `6.79825e-7` per complete suite. The
candidate pins its producer and SI inputs and rederives identically with
its recorded numerical environment.

The pre-score review on 2026-12-04 accepted the four original tree laws
and the [serialized manifest](a5_reference/FWE27.limits), SHA-256
`9ab6444e6fc2c42efb47765850ff203d35fff69fc6e1ea2dfadd13b1f85a5a12`.
An independent calculation integrated the no-collision hazard along each
uncollided material orbit. It recovered every tree's no-event probability
and resolved the expected K8, K10 and K14 deviations in that class. The
review checked the rare-class membership, inclusive count limits, the
tails by a 55-digit binomial recurrence, and both energy moments and their
units at every cut. The [review record](a5_reference/fwe27-tree-review.json)
retains those values. A second reviewer verified the six parent hashes and
the mechanical serialization before the native chronology was scored.
Independent A5.7 paths fed through the C++ scorer gave the same 90
verdicts in strict and ASan/UBSan builds, with a maximum standardized
difference of `4.15e-13` versus the Python scorer. Formal FWE27 also
requires the production chronology, its controls, and its layout scores.

### FWE25 canonical fixture review and linked evidence (2026-12-04)

The [versioned W1/E1 receipt and technical review](a5_reference/README.md)
preceded the first nominal production-kernel score. W1, E1 and the C1
arithmetic-mean control met all signed rate, directed coefficient, history
and order criteria in strict and ASan/UBSan source builds and on each rank
of the one- and two-rank AMPS runs. The linked receipts retain 4,880 rates,
2,360 ODE coefficients and 72 history coordinates per rank. Forcing A3 to
apply C1 on the nominal interface produced 70 numerical failures. FWE25
and FWE28 are routine catalog entries. The clean A5.11 campaign and all
other A5 exit rows remain separately required.

### FWE24 independent reference and native registry (2026-12-04)

Before the first nominal run, two time integrators independently refined
the F2 trajectories and the reviewer checked the stopped-orbit Green
solution, the seven discrete exit times and the two F2 initial moment
derivatives. The 108 frozen quantities and their 17 parent hashes are
specified in [the FWE24 limits](a5_reference/FWE24.limits). The separate
[technical review](a5_reference/fwe24-independent-review.json) records
the numerical differences. The 256-face exit-time error is
`4.22812292848e-4 s` against the `4.23e-4 s` cap. At 321² cells, the
two evolving wave-energy ratios at `2T` are `1.02359918617` and
`0.980184577887`, with probability `3.20233e-7` outside the resonant
support against the `1e-6` limit.

FWE24 passed the standalone strict and ASan/UBSan builds and the linked
one- and two-rank MPI runs. Both standalone builds and all three native
rank instances produced byte-identical results in the seven R1 mesh tables,
three F2 mesh tables and invariant table. WKB01–WKB08, FWE25 and FWE28
also passed on both layouts of that executable and reproduced their
previous metric values and scientific CSVs. The runtime catalog now
contains 247 routine entries. The [source and MPI replay
instructions](../../test/README.md#fwe24-continuum-reference-in-the-linked-registry)
and [reference and mutation instructions](a5_reference/README.md) cover
this deterministic reference. Track A qualification still requires the
remaining section 8 rows.

### FWE27 exact chronology and native registry (2026-12-04)

The [signed class map and magnetic moments](a5_reference/FWE27.limits)
were independently checked before nominal scoring. For each of G4 and
G4-2, the driver exercised 65,536 keyed paths at each of two and four
outer steps. The 82 binomial checks and eight truncated magnetic moments
passed in strict C++11, ASan/UBSan, and the one- and two-rank native MPI
layouts. The largest class and moment deviations were 2.2030 and 0.7628 standard errors,
respectively, against the six-standard-error limit. All 9,437,184 marked
rate comparisons met the 128-epsilon relative criterion and all 6,291,456
component compression comparisons met their operand-based allowances.
The one- and two-rank runs used the same-build FWE24 predecessor. K8,
K10 and K14 each failed a count class in all four preparations. K15
failed the independent cut-rate identity, and doubled compression failed
the magnetic-work identity. The 22 nominal and control CSVs matched
byte for byte, including every ordered replica fingerprint, across the
two standalone builds and the three native rank outputs. The complete
standalone job took approximately 829 seconds from compilation to
scientific replay. The full FWE27 callback took 671 seconds on one and on
two MPI ranks. The §7 before-and-after timing of the complete nightly
against A4 remains open. The
[replay instructions](../../test/README.md#fwe27-exact-law-of-the-coupled-chronology)
cover the five nominal scientific CSVs, the 17 control CSVs and the
exact-layout check. The [qualification receipt](../../../test_output/srcSEP/a5-fwe27-native-20261205/final/qualification.json)
identifies the final executable, input hashes, time per layout and
the cross-layout checks.
