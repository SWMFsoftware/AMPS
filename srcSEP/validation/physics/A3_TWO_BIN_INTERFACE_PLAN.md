# Phase A3 plan: sharp bin interfaces, empty bands and the 90-degree gap

Written 2026-11-29. **Status: controlled A3 exit gate passed.** The user accepted
decisions D1–D7 (section 9) on 2026-11-29 and authorized implementation.
Task A3.7 freezes the acceptance values of section 5.4 before the first A3
kernel run. This plan expands row A3 of
[SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md](SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md)
section 5, which requires each later Track A phase to have its own detailed
plan and approval before work starts.

Revised three times on 2026-11-29 after independent reviews of this plan.
All five points of the first review, the four corrections of the second and
the two points of the third were confirmed. Section 11 records them, their verification and the resulting
changes. Decisions D1–D7 are unchanged.

| Item | Reference |
|---|---|
| Entry condition | A2 gate: FWE04–FWE09 PASS (strict, ASan/UBSan, native one and two ranks), including the review fixes of commit `095c2e2` |
| Design sections | [FINITE_WAVE_ENERGY_COLLISION_DESIGN.md](FINITE_WAVE_ENERGY_COLLISION_DESIGN.md) section 4 items 2–3, section 8 rows "Two nonempty bins" and "Empty band and 90-degree gap", section 9 (c) |
| Roadmap | [development_requirements.json](../development_requirements.json) DEV11 and CP05 (partial / not-assessed, unchanged by this plan), Q04 (finite wave budgets) |
| Planning computations | [a3_two_bin_interface_reference.py](a3_two_bin_interface_reference.py), written from this document only. It does not include or call any srcSEP code. All numerical values in sections 3 and 5 come from it, except the RC and ULP probe results listed in section 11. |

Notation follows the parent plan: `zeta` is the wave-frame pitch cosine of one
branch, time is plasma-frame time, `W` is **magnetic** energy [J] of one cell,
branch, helicity and k bin, `a = w Gamma u p'/2`, `J d = A0 f`,
`f = (1-zeta^2)/|zeta|`, `A0 = pi mu0 q^2/(V Delta k)`. In this document
`-` and `+` denote the lower- and upper-pitch side of an edge. They never mean
the left- and right-handed helicities, which keep their RC names.

## 1. Scope

A3 extends the A2 one-bin kernel to one particle, on one branch and one
helicity, moving through a **connected run of populated k bins**. The helicity
fixes the sign of the pitch: for a positive charge, right-handed waves resonate
at `zeta > 0` and left-handed waves at `zeta < 0`, on either branch (RC
`EvaluateResonance`, `MapResonancePitchInterval`). A3 covers both signs.
Fixtures at both signs are needed, because testing both propagation branches at
positive pitch never exercises negative pitch. It delivers:

1. a derived **transmission law** at every shared k edge (section 3);
2. a kernel rule at an edge that is consistent with that law to the same
   order as the A2 interior scheme, including unequal steps (section 4);
3. the exact **per-bin partition** of every transfer: each step debits only
   the bin whose closed pitch interval contains it (section 2.3);
4. **no flux through disconnected support**: an empty bin, the finite-band
   ends and the 90-degree gap are reflecting boundaries of the connected run,
   never crossed (section 3.6);
5. independent references, a deterministic discrete solver, negative controls
   and seven tests FWE10–FWE16 (sections 5–7).

**Helicity edges are not transmission edges.** A helicity change requires
`zeta` to pass through 0. There `k_res = k*/|zeta|` exceeds every finite top
edge `k_max`, so the 90-degree gap `|zeta| < zeta_g = k*/k_max` always has
positive width and zero power (RC `EvaluateResonance`). The left- and
right-handed bins of one branch are therefore never connected by resonant
collisions in the adopted finite-band model. "Every mapped k/helicity edge" of
design section 4 item 2 reduces to transmission between k bins of one helicity
and reflection at the gap.

**Not in A3:** two branches or several particles sharing bins and weight
convergence (A4), material/WKB chronology and the continuum reference of
design section 5 (A5), native publication (A6), the pitch boundary
`|zeta| = 1`, a Feller entrance boundary while `W > 0` there (section 3.7,
decision D4), and any wave source into an empty bin (not part of
the adopted stimulated law). The kernel still returns private proposals only.

## 2. State, support and the exact per-bin partition

### 2.1 Coefficients in each bin

The orbit is the A2 orbit (parent plan section 4.1): `Gamma`, `E'`, `p'`,
`J(zeta) = Gamma^2 p'(E' + u p' zeta)/c^2`, `A = Gamma u p'`, `a = w A/2`.
Bin `i` has width `Delta k_i` and magnetic energy `W_i`, and on its pitch
interval

```text
A0_i     = pi mu0 q^2 / (V Delta k_i)                        [kg/m]
d_i      = A0_i f / J,         J d_i = A0_i f                 (2.1)
D_i      = W_i d_i,            b_i = W_i A0_i f'/J            (fixed-W derivative, A2)
f'       = -sgn(zeta) (1+zeta^2)/zeta^2
beta     = b_i/D_i = f'/f = -(1+zeta^2)/(zeta (1-zeta^2))     (either sign of zeta)
```

`beta` is negative for `zeta > 0` and positive for `zeta < 0`. It is the same
in every bin, because `A0_i` is constant within a bin. At an
edge, `D` jumps by the ratio of the two magnetic spectral densities
`W_i/Delta k_i`, while `J`, `f` and `beta` are continuous.

### 2.2 Pitch support and edge classification

The positive k edges `k_0 < ... < k_N` map to `|zeta_j| = k*/k_j`, with
`k* = |q| B Gamma/p'` (RC `ResonanceScale`). The charge and helicity give
the sign as in section 1. Higher k means smaller `|zeta|` on both signs.

- **Canonical edge value.** RC `MapResonancePitchInterval` computes both
  bins that share an edge with the identical binary64 expression `scale/k_j`.
  The kernel takes this double as the authoritative edge, and preparation
  fails with InvalidInput if the two mapped intervals do not share it
  exactly.
- **Bin membership** is decided by comparing pitch with the canonical edges.
  A state strictly between two edges belongs to that bin. A state equal to an
  edge is an **edge state** and belongs to neither interior. The kernel never
  calls `EvaluateResonance` at an edge. Its `upper_bound` rule assigns a bin
  from the rounded `scale/|zeta|` and cannot supply both one-sided limits.

A bin whose whole k range resonates only beyond `|zeta| = 1` (upper k edge
at or below `k*`) has no pitch support. It is excluded from the pitch line and
is not an error. A bin that straddles `k*` is clipped at `|zeta| = 1`, and its
outer end is the entrance boundary of section 3.7.

The **connected component** of a particle is the maximal run of consecutive
bins of its branch and helicity, containing the declared start pitch
(section 4.1), in which every bin has
`W_i > 0` at preparation. Its two ends and every interior edge are classified
as follows:

| Boundary | Condition | Behaviour (section) |
|---|---|---|
| Transmission edge | Both one-sided `D(e) > 0` | Edge rule (4.3) |
| Reflecting edge | One side has zero power: an empty bin, a finite-band end `k_0 > k*` or `k_N`, the 90-degree gap, or a neighbor depleted to `W = 0` exactly at `e` | Reflecting rule (4.4); the zero side gets no target |
| Entrance boundary | `abs(zeta) = 1` inside the support (`k_0 <= k*`) with `W(+-1) > 0`; `D -> 0` continuously | Section 3.7, decision D4 |
| Stop | Declared stopping point in a test | Absorbing, as in A2 |

An edge state at which both sides have zero power is Absorbing (clock paused),
as `W = 0` is in A2.

### 2.3 State, anchors and depletion

A step from `x` to `y` that stays in one closed bin changes that bin by
`-a (y - x)` and no other bin. Take `c_i(x) = min(max(x, zeta_lo,i), zeta_hi,i)`.
The signed length of the segment `[x, y]` inside bin `i` is
`c_i(y) - c_i(x)`. These lengths telescope along any path. With one affine
anchor `(zeta_a,i, W_a,i)` per bin,

```text
W_i(zeta) = W_a,i - a [c_i(zeta) - c_i(zeta_a,i)]        for every bin i     (2.2)
```

holds exactly for every path. Equation 2.2 has four consequences:

1. Along one orbit all bin energies are functions of `zeta` alone. The
   multi-bin problem is a one-dimensional diffusion in `zeta`, like A2.
2. While the particle is in bin `i`, every other bin is constant. The kernel
   copies such bins **bitwise** and restages only the bin of the step.
3. `sum_i 2 W_i + w K(zeta)` is conserved pathwise, as in A2.
4. The energies at a shared edge, `W_-(e)` and `W_+(e)`, are constants of the
   orbit until one of them is drained there.

The state is `(zeta, {W_i}, {(zeta_a,i, W_a,i)})`: the pitch, the stored
binary64 energy of every bin of the component, and one anchor per bin. Each
stored `W_i` must equal the binary64 rounding of 2.2 from its own anchor. This
is the A2 affine-anchor check applied bin by bin. One anchor per bin is needed
so that a drained bin can be re-anchored exactly at zero without changing the
representation of any other bin.

**Depletion contract.** On the draining side of bin `i`, take:
- `zeta_d`, the **unrounded** depletion root, evaluated in long double from
  the bin's own anchor: `zeta + W_i/a`, or the anchor pitch when
  `W_a,i = 0`, as in A2;
- `e`, the canonical edge double at the bin's draining end.

The case is decided by comparing `zeta_d` with `e` **before** any rounding.
This is the comparison the A2 `ChooseTarget` already makes
(`toRoot <= distance` with unrounded operands):

| Case | Condition | Target and storage | Destination |
|---|---|---|---|
| Interior depletion | `zeta_d` strictly before `e`, and `zeta_d` rounds to a double other than `e` | A2 depletion node: target pitch is the rounded root; `W_i` stored as exactly `0` and re-anchored at that pitch | Absorbing: the particle's own bin is empty at its position (section 4.2) |
| Depletion at the edge | `zeta_d` before or exactly at `e`, and `zeta_d` rounds to `e` | Target pitch `e`; `W_i` stored as exactly `0` and re-anchored at `(e, 0)`; all other bins copied bitwise | Edge state with the drained side at zero power: reflecting (section 4.4) if the other side is populated, so the particle continues and the next waiting depth is drawn; Absorbing if both sides are empty |
| No depletion | `zeta_d` strictly beyond `e`, **even if it rounds to `e`** | Target pitch `e`; `W_i` stored as the binary64 rounding of its exact positive affine value at `e`. If that value underflows to zero, the result is Unresolved, as A2 does for an underflowing positive bin. | Ordinary edge state; `W_i(e) > 0`, so this side keeps a positive one-sided `D` |

In the depletion-at-edge case the stored zero differs from the exact affine
value by at most `|a| |zeta_d - e|`, which is at most `|a|` times half an ULP
of `e`. That difference is covered by the A2 `exactDepletionError` term of the
magnetic roundoff bound. The anchor check of the drained bin then uses its new
anchor `(e, 0)`, so a later state never compares the stored zero with the old
affine line.

FWE15 tests the three cases at roots constructed from exact anchors:
- one ULP of `e` inside the edge (interior depletion);
- inside by less than half an ULP of `e`, and exactly at `e` (both depletion
  at the edge);
- beyond by less than half an ULP of `e`, and by one ULP (both no depletion).

A drained bin stays empty. From the edge, the only step into it is in its
filling direction, and the stimulated rate of that step is proportional to its
zero energy (section 3.6).

### 2.4 Generator

In the interior of bin `i`, the reduced backward generator is the A2 one,

```text
L_i u = D_i u'' + b_i u' = (W_i(zeta)/J) (J d_i u')'                                (2.3)
```

and in joint coordinates it is `W_i d_i V_i^2 + b_i V_i` with
`V_i = d/dzeta - a d/dW_i` (design section 2.1). Equation 2.3 does not
determine the behaviour at an edge, which section 3 derives.

## 3. Transmission law

### 3.1 Why the interior law is not enough

In Feller form, `L_i = d/dM d/dS` with scale density `S' = c_i/(J d_i)` and
speed density `M' = J/(c_i W_i)`. This holds for **any** constant `c_i` per
bin. At an edge, `P` is continuous and `dP/dS` is continuous. Different ratios
`c_+/c_-` give different, equally valid skew diffusions. The ratio is
therefore physical information that A3 must derive rather than choose.

### 3.2 The adopted law

```text
Backward:  P continuous at e,   D_-(e) P'(e-) = D_+(e) P'(e+),
           D_+-(e) = W_+-(e) A0_+- f(e)/J(e)  (current bin energies)              (3.1)
Forward:   f continuous at e  and the current  J W d f' + W' J d f  continuous    (3.2)
```

Here `f` in 3.2 is the particle density with respect to `J dzeta`, as in design
section 2.2. Equations 3.1 and 3.2 are adjoint: the interface terms of
`integral rho L u` vanish for all admissible `u` exactly when 3.2 holds. In
words, the particle distribution has no jump at an edge, and the probability
flux is continuous. This is the fixed-wave QLT flux law
`J D partial F` continuous, with the bin energies frozen at their current
values. RC `BuildGenerator` implements the same law at fixed W: it places every
mapped k edge on its mesh and integrates the exact resistance
`|zeta|/((pi/2) q^2 P_h (1-zeta^2))` across it.

### 3.3 Derivation by regularizing the edge

Replace the sharp edge by a smooth partition `chi_-^eps + chi_+^eps = 1` of
width `2 eps`. Apply the adopted A2 interior law (fixed-W derivative at the
current W) throughout, with the exact partition `dW_i = -a chi_i dzeta`:

```text
Y   = sum_i W_i A0_i chi_i f,      D = Y/J,
b/D = d/dzeta|_W log(J D) = Y'/Y + g,      g = a sum_i A0_i chi_i^2 f / Y,
S'(zeta) = exp(-Phi(zeta)) / Y(zeta),     Phi(zeta) = integral_e^zeta g.           (3.3)
```

- `g` is bounded, so `Phi` is continuous as `eps -> 0`.
- Outside the transition region, `g = a/W_i`, so `exp(-Phi)` is proportional
  to `W_i` and `S'` is `1/(A0_i f)` times a constant per side. As `eps -> 0`
  that constant tends to `1/W_i(e)`, so `S' -> 1/(A0_i W_i(e) f)`.
- `1/Y` therefore jumps by `D_-(e)/D_+(e)`, which is 3.1.

This derivation uses only the adopted interior law, so 3.1 is a consequence of
the closure, not an extra modeling choice. The total-derivative drift
`b_total = b - a d` of FWE07 gives the same limit, because its extra term is
bounded and integrates to `O(eps)`. The interface law therefore does not depend
on the FWE07 control, which remains an interior test.

The planning script evaluates 3.3 with a C2 smoothstep for fixture F1
(section 5.1). It compares the regularized hit probability `P_eps(e)` with law
3.1 (`P_B`) and with the W-free law of 3.4 (`P_A`):

| `eps` | `P_eps(e)` | `abs(P_eps - P_B)` | `abs(P_eps - P_A)` |
|---|---|---|---|
| 1/64 | 0.89460828885897 | 0.01395 | 0.1816 |
| 1/256 | 0.90507210399456 | 0.003486 | 0.1921 |
| 1/1024 | 0.90768684162989 | 0.0008717 | 0.1947 |

The distance to law 3.1 falls by a factor of 4 for each factor of 4 in `eps`
(first order). The distance to the W-free law stays near 0.19.

### 3.4 Rejected alternatives (negative controls of FWE13)

| Control | Rule | Why it is wrong |
|---|---|---|
| C1 arithmetic mean | `D_-` and `D_+` replaced by their mean at the edge | Smooths the jump; wrong skewness and holding time |
| C3 RC edge assignment | Edge state treated as interior to the bin RC assigns (`upper_bound`, the higher-k bin), A2 formula | "A smooth derivative that ignores the jump" (design section 4) |
| C4 W-free law | Continuity of `J d P'` instead of `J D P'` | Makes `f W` continuous instead of `f`, so the distribution jumps by `W_+(e)/W_-(e)` |
| C5 sticky edge | Both edge rates halved | Edge trapping; hit probabilities unchanged |
| C6 departure-bin debit | A step from the edge into one bin debits the other | Wrong bin partition (design section 4 item 3) |

### 3.5 Closed-form references

With 3.1, the scale and speed are piecewise closed form:

```text
S'(zeta) = 1/(g_i f(zeta)) on bin i,   g_i/g_(i-1) = A0_i W_i(e_i)/(A0_(i-1) W_(i-1)(e_i)),
S(zeta)  = sum_i [sigma(c_i(zeta)) - sigma(zeta_lo,i)]/g_i,
           c_i(zeta) = min(max(zeta, zeta_lo,i), zeta_hi,i),   sigma(zeta) = -sgn(zeta) log(1-zeta^2)/2,
M'(zeta) = g_i J(zeta) / (A0_i W_i(zeta)),                                         (3.4)
P(zeta0) = S(zeta0)/S(r),                               (stops at l, r; S(l) = 0)
T(zeta0) = integral_l^r G(zeta0, y) M'(y) dy,
G(x, y)  = S(min(x,y)) [S(r) - S(max(x,y))] / S(r).
```

The sum runs over the pieces of the stopped interval `[l, r]`: the first piece
starts at `l`, the last ends at `r`, and interior pieces are bins. Because of
the clamp `c_i`, a piece above `zeta` contributes zero and a piece below it
contributes its full width. Only the traversed portion of each bin enters,
which gives `S(l) = 0`. Summing `sigma(min(zeta, zeta_hi,i)) - sigma(zeta_lo,i)`
over every bin instead would add a negative term for each bin above `zeta`.
The planning script implements the clamped form.

`sigma` is the primitive of `1/f = |zeta|/(1-zeta^2)` and carries `sgn(zeta)`.
Every connected interval lies on one side of the 90-degree gap, so `sgn` is
constant on it. Without the sign, `sigma` would decrease on negative pitch:
on `[-1/2, -1/4]` the unsigned form gives `-0.1115718`, whereas the
sign-aware form and direct quadrature of `1/f` both give `+0.1115718`. RC's
resistance already applies this sign (`IntegratedResistance`).

When `r` is a depletion point, `M'` has a `1/(r-y)` pole and `G` vanishes
linearly there. The integrand of `T` is then bounded, the endpoint is
accessible, and `T` is finite, as in A1.4.

**Continuity check.** If `D` is continuous at the edge
(`A0_- W_-(e) = A0_+ W_+(e)`), all `g_i` are equal. The two-bin `P` then equals
the A2 one-bin value. In fixture F1 with `W_-(e) = 6 W_+(e)`, the script
returns `P = 0.29278549357812658884`, FWE03's `P_r` to all 20 printed digits.

### 3.6 Zero-power boundaries

- If one side of an edge has `D = 0`, flux continuity forces
  `J D_in P' = 0` on the populated side. The edge is reflecting (Neumann).
- Because the adopted law has no spontaneous source, an empty bin stays empty
  and no probability or energy enters it.
- The 90-degree gap, finite-band ends and empty bins are therefore all the
  same case.

With a reflecting boundary at `g` and an absorbing stop at `r`:

```text
P(stop) = 1,     T(zeta0) = integral_g^r M'(y) [S(r) - S(max(y, zeta0))] dy.         (3.5)
```

With the absorbing stop at the lower end `l` and the reflecting boundary at the
upper end `g`:

```text
P(stop) = 1,     T(zeta0) = integral_l^g M'(y) [S(min(y, zeta0)) - S(l)] dy.         (3.5')
```

### 3.7 Pitch boundary `|zeta| = 1`

At `|zeta| = 1`, `f` and hence `D` vanish linearly, and `S` diverges
logarithmically.
- **Not attainable from the interior.** In Feller's notation,
  `Sigma = integral (S(1) - S) dM` is infinite.
- **Entrance boundary while `W(+-1) > 0`.** The speed density `M'` then stays
  finite, so `N = integral (M(1) - M) dS` is finite. A particle that starts
  exactly at `|zeta| = 1`, an exactly field-aligned particle, leaves it
  immediately.
- **Natural boundary if `W(+-1) = 0`.** `M'` then has a `1/(1 - |zeta|)` pole,
  and `N` diverges.

The A2 kernel truncates a target onto `|zeta| = 1`, where the state then has
zero rates. That would be an artificial absorbing state, which is wrong for an
entrance boundary, and particles could accumulate in it. A3 does not need this
boundary for its fixtures.

Under decision D4 (a), a target exactly at `|zeta| = 1` returns Unresolved in
A3. The boundary's treatment, including the entrance behaviour of a particle
that starts there, is derived in a separate approved step before A5.

## 4. Algorithm

### 4.1 Preparation (`PrepareSupport`)

Inputs: spectrum, branch, helicity, the **orbit source** particle, the
**declared start state**, and options (maximum step `h`, weight,
`maximumHalvings`, optional stops, validation-only control mode).

- The orbit source defines the orbit only: `E'`, `p'` and hence `k*`, `J` and
  `a`. Its own wave-frame pitch plays no further role and may lie anywhere,
  including in a zero-power interval.
- The declared start state supplies `zeta_start`, the bin energies and their
  anchors.
- In F4, for example, the A2 orbit source maps to `zeta = 0.38300`, inside the
  empty band, while the declared start is `zeta_start = 5/8`, in the populated
  component.

Steps:

1. `PrepareOrbit` from the orbit source, then `MapResonancePitchInterval`
   for every bin of the helicity. Each bin is classified as one of:
   - **Supported:** it has a mapped pitch interval.
   - **Outside pitch support:** RC reports OutOfDomain, and the bin's upper k
     edge satisfies `scale/k_hi >= 1` with RC's resonance scale
     `|q| B Gamma/p'` (binary64, as in `ResonanceScale`). The bin is excluded
     from the pitch line and is not an error.
   - **Collapsed:** RC reports OutOfDomain but `scale/k_hi < 1`, so the pitch
     interval vanishes at binary64 resolution. The result is Unresolved.
   - **Other mapping failure:** the RC status is returned as InvalidInput or
     Unresolved. A malformed spectrum is already rejected by RC
     `ValidateSpectrum`.

   Consecutive **supported** bins must share their canonical edge double
   exactly; otherwise the result is InvalidInput. A supported bin with
   `W = 0` is valid: it is an empty, zero-power bin (step 3).
2. Locate the bin of `zeta_start`, or its edge state, by pitch comparison.
   The component is selected from `zeta_start` and not from the orbit source.
   A declared start inside a zero-power interval is InvalidInput.
3. Extend the run up and down while the next bin shares the edge and has
   `W > 0`. Classify both ends and every interior edge (section 2.2).
4. For each **populated bin of the component**, call `EvaluateResonance` at
   the representable midpoint of its interior. It must return an active
   resonance with the expected bin and helicity, as A2 does with one witness.
   Compute `A0_i` from the stored edges. An empty neighbouring bin is not
   witnessed as active. If it is checked, `EvaluateResonance` returns status
   OK with `active = false` and the reason "zero energy in the resonant
   helicity/bin", which classifies it as a zero-power boundary.
5. Store the orbit, bins, edges, edge classes, `a`, `A0_i`, stops and the
   control mode. The context is immutable. Every later staging and audit uses
   this **pinned** orbit.

### 4.2 State check

- Verify 2.2 for every bin of the component against its own anchor (binary64
  equality, as A2).
- Return **Absorbing** if:
  - the particle's own bin has `W = 0` at its interior position (depletion);
  - it is at a stop;
  - or it is at an edge where both sides have zero power.
- A side drained at an edge does not make the state Absorbing while the other
  side is populated (section 2.3).
- Return **InvalidInput** for a state outside the component.

### 4.3 Targets and rates

**Interior state `x` in bin `i`.** The A2 `ChooseTarget` is used unchanged,
with the bin's own canonical edges and the stops as the truncation ends, and
the depletion root of `W_i`. A target never lies beyond an edge, so **no step
crosses an edge**: a step toward an edge closer than `h` lands exactly on it.
The rates are the A2 moment-matched formula with that bin's `D_i` and `b_i`,
including unequal steps.

**Edge state `e`** between bins `-` and `+`:

- The `-` target is chosen in bin `-`, truncated at its lower edge, at a stop
  or at the depletion root of `W_-`. The `+` target is chosen in bin `+` the
  same way. A target that is also its bin's depletion root follows the
  depletion contract of section 2.3.
- The rates always use the **actual** distances `h_-` and `h_+`. These are
  unequal when a stop, a depletion root or the next edge lies closer than `h`.
  In fixture F5 this happens at both edges on every mesh.
- The step lengths are `h_-` and `h_+`. With the one-sided coefficients
  `D_+-(e) = W_+-(e) A0_+- f(e)/J(e)` and `b_+- = beta(e) D_+-`, the rates are

```text
q_+ = (2 D_+ + b_+ h_-) / [h_+ (h_+ + h_-)],
q_- = (2 D_- - b_- h_+) / [h_- (h_+ + h_-)].                                       (4.1)
```

**Derivation.** Require the edge-node equation to annihilate the expansion of
every solution of 3.1 to the same order as the interior scheme. Substitute
`P'(e-) = (D_+/D_-) P'(e+)`, `P'' = -beta P'` and
`T'' = -(1 + b T')/D` on each side:

```text
q_+ h_+ (1 - beta h_+/2) / D_+ = q_- h_- (1 + beta h_-/2) / D_-     (hit probability)
q_+ h_+^2 / D_+ + q_- h_-^2 / D_- = 2                                (exit time)      (4.2)
```

Because `beta` is the same on both sides, the solution of 4.2 is exactly 4.1.

Properties:

1. If `D_- = D_+`, 4.1 is the A2 interior formula. A one-bin context is
   therefore unchanged.
2. For piecewise-constant coefficients, 4.1 is exact for the skew diffusion
   3.1 started at `e`. The probability of reaching `e + h_+` before
   `e - h_-` is `(h_-/D_-)/(h_-/D_- + h_+/D_+)`. The mean time to reach
   either is `h_- h_+ (h_- + h_+)/[2 (h_+ D_- + h_- D_+)]`. The script checks
   both identities for three coefficient and step sets; the differences are
   below `1e-40`, the roundoff of its 40-digit arithmetic.
3. The local residual is `O(h)` relative to the leading terms, which gives a
   global `O(h^2)` hit-probability error. The exit time keeps exactly the A2
   first-order depletion-endpoint term (section 5.2).

**Positivity.** Both numerators must be nonnegative:
`2 + beta h_- >= 0` and `2 - beta h_+ >= 0`. Otherwise both step lengths are
halved prospectively, up to `maximumHalvings`, and the result is Unresolved
with no draw, as A2 does. Which condition can bind depends on the pitch sign:
- for `zeta > 0`, `beta < 0`, so only `2 + beta h_- >= 0` can bind;
- for `zeta < 0`, `beta > 0`, so only `2 - beta h_+ >= 0` can bind.

At `zeta = +-1/2`, `2/abs(beta) = 0.6`, which is far larger than any proposed
`h`. The same applies to the interior A2 numerators.

**Mark resolution.** `JumpMarkIsRepresentable` is applied unchanged.

### 4.4 Reflecting rule

A side with zero power at the edge gets no target, so its step length and rate
are zero. Setting `h_- = 0` (or `h_+ = 0`) in 4.1 gives

```text
q_in = 2 D_in / h_in^2,    q_out = 0.                                             (4.3)
```

Equation 4.3 is the Neumann half-cell rule. It is consistent to `O(h)`, and the
global exit-time error again keeps only the depletion term (fixtures F3 and
F4). No target or rate ever points into a zero-power interval.

### 4.5 Staging and audits

- The A2 `StageTarget` and `AuditOneBinMagneticTransfer` are applied to the
  one bin of the step, with `Delta K_rep = w A Delta zeta`,
  `Delta W_bin = -Delta K_rep/2` and one `BinExchange` carrying that bin's
  index and helicity.
- All other bins are copied bitwise.
- **Partition audit** (in the tests, independent of the kernel's
  classification code): with the pinned orbit and the canonical edge doubles,
  the closed step interval must lie in one closed bin, and the `BinExchange`
  bin and helicity must be that bin's. RC's own partition on the **pinned**
  orbit must return one piece with the same bin. That partition is
  `ProposeJump` on a `BuildGenerator` built for the same orbit with **2 base
  cells**, whose `SplitPoints` use the same canonical doubles.
  - With 2 base cells the RC mesh points are `{-1, 0, 1}` plus the mapped k
    edges, so RC's cells are the physical bins. Every single-bin step, and
    every step ending on an edge, then joins the same or a neighbouring cell,
    which `ProposeJump` requires.
  - A finer mesh would make the result depend on `h`: in the second review's
    probe, the same valid jump from the edge by `h = 1/64` passed with 2, 64
    and 128 base cells, and failed with 256 ("collision proposal must join the
    same or neighboring pitch cells").
- **Encoded momenta**, checked separately: the before and after particles
  equal `ToPlasmaFrame(pinned orbit, zeta)` bitwise. The encoded energy and
  parallel momentum must agree with the canonical increments within the FWE04
  operand bounds.
- RC `ValidateProposal` is **not** an acceptance oracle for a step that starts
  or ends on an edge.
  - It rebuilds the orbit from the proposal's rounded momenta
    (`PrepareOrbit`), which can move a canonical edge by one ULP and re-split
    a correct single-bin step.
  - A review probe reproduced this on the against-B branch: RC rejected three
    single-bin proposals generated by its own `ProposeJump` (section 11).

### 4.6 Clock and failures

The event clock is the A2 clock: anchored optical depth, re-anchored only at a
rate change, paused while Absorbing. Its terminal test changes:
- A2 ends a path when the event's bin reaches zero (`magneticEnergyJ == 0`)
  or at a stop.
- A3 ends a path only when the **destination state is Absorbing** under
  section 4.2.
- A depletion-at-edge event whose other side is populated therefore draws the
  next waiting depth and continues from the reflecting edge.

| Status | A3 cases |
|---|---|
| Absorbing | Depletion inside the particle's bin; a stop; an edge with zero power on both sides |
| Unresolved | Halving limit at an interior or edge state; a supported bin whose pitch interval collapses at binary64 resolution; a positive edge value of a non-depleted bin that underflows (section 2.3); mark outside RNG resolution; a transfer erased at storage precision, such as the erased one-ULP states of FWE15; a target at `abs(zeta) = 1` under D4 (a) |
| InvalidInput | Canonical-edge mismatch between consecutive supported bins; a malformed spectrum; stored `W_i` inconsistent with 2.2; state outside the component; control mode outside a validation-study domain |

### 4.7 Negative-control modes

C1, C3, C4, C5 and C6 of section 3.4 are explicit options of the kernel. Like
the FWE07 `wrongDriftControl`, they are accepted only under
`DomainAuthority::ValidationStudy`.

### 4.8 A2 compatibility

A1 and A2 must not change. A one-bin context must reproduce FWE04–FWE09
byte-identically (CSVs and metrics). Under decision D7 (a), A3 refactors the
A2 internals into shared helpers as a separate first task (A3.1), with this
regression as its gate.

## 5. Fixtures and pre-run values

All fixtures use the A2 orbit:
- proton, `B = 5e-9 T`, `u = 4e5 m/s` (along-B), `V = 1e6 m^3`;
- source speed `2e7 m/s` at plasma-frame pitch 0.4;
- `w = 1e6`.

The planning script gives `p' = 3.326459440043777e-20 kg m/s`,
`k* = 2.408233271755084e-8 m^-1` and `a = 6.652924801991912e-9 J`. The edge
values below are exact rationals in the script. A3.7 recomputes every
reference from the **stored canonical doubles** before freezing.

| Fixture | Bins (pitch, k) | Stops and start | Energies | Purpose |
|---|---|---|---|---|
| F1 aligned two-bin | `[1/8,1/2]` = `[2k*,8k*]` (`Delta k = 6k*`); `[1/2,1]` = `[k*,2k*]` (`Delta k = k*`) | `l = 1/4`, `r = 3/4` (depletion of the upper bin), `zeta0 = e = 1/2` | `W_+(zeta) = a(3/4 - zeta)`; `W_-(e) = W_+(e)/4` | Edge rule convergence, controls, Monte Carlo |
| F2 two edges | as F1 plus a second edge `e2 = 3/8 - 1/192`, not on any mesh | as F1 | middle bin `W(1/2) = a/16`, hence `W(e2) = 37a/192`; lower bin `W(e2) = 4 W_mid(e2)` | Unequal stencils next to an edge; two-lattice state space |
| F3 reflecting gap | `[1/8,1] = [k*,8k*]` (the A2 bin); populated left-handed bins as witnesses | reflecting at `zeta_g = 1/8`, stop at depletion `3/4`, `zeta0 = 1/4` | `W(zeta) = a(3/4 - zeta)` | Reflecting rule at the 90-degree gap; no helicity crossing |
| F5 narrow middle bin | `[1/4, e3]` = `[k*/e3, 8k*]`; `[e3, 1/2]` = `[2k*, k*/e3]` (`Delta k = 2k*/191`), narrower than every planned step; `[1/2, 3/4]` as F1; `e3 = 1/2 - 1/384` | as F1 | upper `W(zeta) = a(3/4 - zeta)`; middle `W(1/2) = a/1536`; lower `W(e3) = a/4`; `D` jumps 4.02 at `1/2` and 7.45 at `e3` | Unequal steps **at** both transmission edges on every mesh; a bin narrower than `h` |
| F6 mirrored transmission | left-handed bins at negative pitch: `[-3/4, -1/2]` in `[k*, 2k*]` (`Delta k = k*`); `[-1/2, -1/4]` in `[2k*, 8k*]` (`Delta k = 6k*`); along-B | `l = -3/4`, `r = -1/4` (depletion of the upper bin: `a > 0` drains upward), `zeta0 = e = -1/2` | upper `W(zeta) = a(-1/4 - zeta)`; lower `W(-1/2) = a`; `D_-(e)/D_+(e) = 24` | Edge rule, scale and `beta` at negative pitch |
| F7 mirrored reflection | `[-1, -1/2]` in `[k*, 2k*]` populated; `[-1/2, -1/4]` in `[2k*, 4k*]` empty | absorbing stop `l = -3/4`, reflecting at `-1/2`, `zeta0 = -5/8` | `W(zeta) = a/16 - a(zeta + 1/2)`, positive everywhere | Reflecting rule 4.3 with the inward side below, at negative pitch |
| F4 empty band | k edges `{k*, 2k*, 4k*, 8k*}`; middle bin `[1/4,1/2]` empty; `[1/8,1/4]` and `[1/2,1]` populated | particle in `[1/2,1]`: reflecting at 1/2, stop at 3/4, `zeta0 = 5/8` | `W_+(zeta) = a(3/4 - zeta)` | Empty band never entered; far bin bitwise constant |

In F1, `D_+(e)/D_-(e) = 24` and `W_+(e)/W_-(e) = 4`. The second ratio makes
the W-free control C4 distinguishable. The survey that selected these values,
all at `zeta0 = e`, is:

| `W_-(e)/W_+(e)` | `D_+/D_-` | `P` law 3.1 | `P` W-free law | `T` [s] |
|---|---|---|---|---|
| 1/4 (adopted) | 24 | 0.908558515766 | 0.712972676494 | 719.8718659 |
| 1 | 6 | 0.712972676494 | 0.712972676494 | 607.1851012 |
| 4 | 1.5 | 0.383095794698 | 0.712972676494 | 338.8809098 |
| 6 | 1 | 0.292785493578 (= FWE03 `P_r`) | 0.712972676494 | 260.4183597 |
| 24 | 0.25 | 0.0937920975829 | 0.712972676494 | 84.17155552 |

With equal bin energies (ratio 1), the W-free law coincides with 3.1, so that
choice could not test C4.

**F6 mirrors F1's hit probabilities.** The scale factors exchange left and
right. Along-B still drains toward the upper stop in each fixture.
- Its hit probability of the upper stop is exactly `1 - P(F1)`:
  `0.0914414842344661822666 = 1 - 0.9085585157655338177334`.
- The normalized left and right jump probabilities mirror F1's node by
  node, so `P_h(F6) = 1 - P_h(F1)` on each mesh. Changes to the drift sign
  or interface rule can break this identity. FWE10's signed scale quadrature
  detects a common sign reversal of the scale primitive.
- Its exit time is not mirrored, because `J` and the energy orbits are not
  symmetric in `zeta`.

Both F2 edge nodes have symmetric steps on all three meshes, because each bin
next to them is wider than `h`. F2 therefore exercises unequal steps only at
nodes next to an edge. F5 supplies unequal steps at the edges themselves. Its
middle bin is narrower than every planned step, so the edge rule 4.1 always
runs with one step of `1/384`. Narrow pitch bins are also realistic: with
log-spaced k bins, the pitch width of a bin shrinks toward the 90-degree gap.

### 5.1 References

| Fixture | Hit probability | Mean exit time [s] |
|---|---|---|
| F1 | `P(1/2) = 0.9085585157655338177334027` | `T(1/2) = 719.871865928138305608` |
| F2 | `P(1/2) = 0.6071728592348979` | `T(1/2) = 491.75054567321` |
| F3 | 1 | `T(1/4) = 9046.134528030241508999` |
| F4 | 1 | `T(5/8) = 602.8912407917884542848` |
| F5 | `P(1/2) = 0.9244254729062184` (W-free law: `0.7094124211`) | `T(1/2) = 655.76722295873` |
| F6 | `P(-1/2) = 0.0914414842344661822666` (`= 1 - P(F1)`; W-free law: `0.2870273235`) | `T(-1/2) = 160.63807270035734393` |
| F7 | 1 | `T(-5/8) = 461.0165935334552810845` |

For F1, the closed form satisfies flux identity 3.1 to `1.65e-41` relative at
40 digits. One binomial standard error at the frozen FWE11 count of 16,384
paths is `0.002252`, so six standard errors are `0.0135`.

### 5.2 Discrete chain of the edge rule (deterministic, every mesh)

**F1.** The edge is a node on all three meshes, and every interior node uses
symmetric steps:

| `1/h` | `P_h` | `abs(P_h - P)` | `T_h` [s] | `T - T_h` [s] |
|---|---|---|---|---|
| 64 | 0.9085595103985961 | 9.9463306e-7 | 696.6131866233 | 23.258679 |
| 128 | 0.9085587670036926 | 2.5123816e-7 | 707.99831642582 | 11.87355 |
| 256 | 0.9085585787365831 | 6.2971049e-8 | 713.87375757515 | 5.9981084 |

- The hit-probability orders are `1.9851088` and `1.996295`. They match A2
  (`1.9851167`, `1.9962970`), because the interior dominates.
- The exit-time orders are `0.9700179` and `0.98517179`.
- `(T - T_h)/h` divided by the A2 depletion coefficient
  `P s'(r) J(r)/(2a) = 1551.2243 s` is `0.9596`, `0.9798` and `0.9899`. The
  ratio tends to 1, so the edge contributes only at `O(h^2)`.

**F2.** The state space is the union of the lattices anchored at both edges:
42, 82 and 163 states.

| `1/h` | `abs(P_h - P)` | `T - T_h` [s] |
|---|---|---|
| 64 | 2.8499e-6 | 15.568 |
| 128 | 5.2272e-7 | 7.9425 |
| 256 | 1.2112e-7 | 4.0107 |

- The hit-probability orders are `2.4468` and `2.1096`. They are irregular
  because the offset of `e2` from the lattice changes with `h` (1/3, 2/3,
  1/3 of a step).
- The exit-time orders are `0.9709` and `0.9857`.
- F2 therefore uses the decision-3 criterion: error decreasing on every
  refinement and the finest error below a bound.

**F3 (reflecting rule 4.3).**

| `1/h` | `T - T_h` [s] |
|---|---|
| 64 | 186.15125 |
| 128 | 93.22618 |
| 256 | 46.64956 |

The orders are `0.99766828` and `0.99887169`. The ratios to the depletion
coefficient `11951.42626 s` are `0.99684`, `0.99845` and `0.99924`.

**F4 (reflecting rule at an empty band).**

| `1/h` | `T - T_h` [s] |
|---|---|
| 64 | 26.553494 |
| 128 | 13.308017 |
| 256 | 6.6617129 |

The orders are `0.99660607` and `0.99833054`.

**F5 (unequal steps at both edges).** The state space has 34, 66 and 130
states. The last column is the planted defect A3.9 "swap `h_+-` at the edge".

| `1/h` | `abs(P_h - P)` | `T - T_h` [s] | swapped edge steps: `abs(P_h - P)` |
|---|---|---|---|
| 64 | 1.3459e-6 | 23.771 | 4.8267e-3 |
| 128 | 3.1659e-7 | 11.335 | 1.1606e-3 |
| 256 | 6.6876e-8 | 5.1430 | 1.8374e-4 |

- The orders are irregular: `2.0878` and `2.2431` for the hit probability,
  `1.0684` and `1.1401` for the exit time. F5 therefore uses the decision-3
  criterion, as F2 does.
- The swapped rule is 2,700 to 3,700 times worse than the correct one on each
  mesh.
- At `h = 1/64` its error (0.0048) is below six binomial standard errors
  (`6 x 0.001032 = 0.0062`). The Monte Carlo alone would therefore not detect
  it; the per-mesh bounds and the rate identity do.

**F6 (mirrored transmission).**

| `1/h` | `abs(P_h - P)` | `T - T_h` [s] |
|---|---|---|
| 64 | 9.9463306e-7 | 2.2442242 |
| 128 | 2.5123816e-7 | 1.12995 |
| 256 | 6.2971049e-8 | 0.56702753 |

- The hit-probability errors equal F1's, as the mirror identity requires
  (orders `1.9851088` and `1.996295`).
- The exit-time orders are `0.98995789` and `0.9947682`.
- The controls behave as on F1. C1 and C3 are off by 0.615771 and C4 by
  0.195583 in `P`. C5 keeps `P` exact but has exit-time errors of 5.37702 s
  and 1.33797 s at `h = 1/64` and `1/256`.
- C3 takes the higher-`k` coefficient, on the upper-pitch side here.
  At `h = 1/64`, its hit probability is `0.7072120275` and its exit time
  is `773.0983223 s`. Copying the opposite coefficient gives the same hit
  probability and a different holding time, `716.6106838 s`.

**F7 (mirrored reflection).**

| `1/h` | `T - T_h` [s] |
|---|---|
| 64 | -0.66697953 |
| 128 | -0.1686246 |
| 256 | -0.042276849 |

The orders are `1.9838274` and `1.9958753`. With no depletion pole, the exit
time converges at second order. This shows directly that the reflecting rule
4.3 is globally `O(h^2)`.

### 5.3 Negative controls on F1

Errors at `h = 1/64` and `h = 1/256`:

| Control | `abs(P_h - P)` | `abs(T_h - T)` [s] | Detected by |
|---|---|---|---|
| C1 arithmetic mean | 0.615771 / 0.615773 | 221.349 / 298.775 | FWE11 hit criteria |
| C3 RC edge assignment | 0.615771 / 0.615773 | 438.28 / 352.999 | FWE11 hit criteria |
| C4 W-free law | 0.195583 / 0.195586 | 65.9185 / 93.6764 | FWE11 hit criteria |
| C5 sticky edge | 9.94633e-7 / 6.2971e-8 (same as the correct rule) | 7.22898 / 1.62255 | FWE12 rate identity and signed window only |
| C6 departure-bin debit | n/a (not a function of `zeta`) | n/a | FWE14 partition audit |

**Lesson from C5.** C5 leaves hit probabilities exact and makes the exit-time
error **smaller**, because its extra holding time partly cancels the negative
depletion error. A one-sided "error <= bound" gate, like the A2 exit-time gate,
would accept it. FWE12 therefore uses two additional checks:

- an absolute identity of every rate, including edge and reflecting nodes,
  against an independent formula built from RC frequencies;
- a signed two-sided window around the independently derived discretization
  error `T_ref - T_ref,h` (section 5.4).

This is the A2 review finding F3 (a time factor that hit probabilities cannot
see), applied to the edge.

### 5.4 Acceptance (structure accepted under D5; values frozen by A3.7)

The values below enclose the planning predictions outward, as A2.6 did. A3.7
re-derives them with a committed 70-digit derivation script from the stored
canonical doubles, freezes them in this section, and does so before the first
kernel run. No value may be changed afterwards because a run fails.

| Metric | Acceptance (planning values; A3.7 freezes) |
|---|---|
| F1 hit probability, per mesh | `abs(P_h - P)` at most `1.00e-6`, `2.55e-7`, `6.40e-8` |
| F1 hit-probability orders | both in `[1.980, 2.010]` |
| F1 exit-time orders | both in `[0.965, 0.990]` |
| F1 signed exit-time error | On each mesh, `abs((T_ref - T_h) - (T_ref - T_ref,h)) <= 0.005 abs(T_ref - T_ref,h)`. For a positive centre this is `T_ref - T_h` within `[0.995, 1.005] x (T_ref - T_ref,h)`. The window is centred on the independently derived discretization error, not on the discrete time itself. `T_ref,h` is the derivation script's discrete exit time for the same chain. At `h = 1/64` the centre is `T_ref - T_ref,h = 23.258679 s` (`T_ref,h = 696.613187 s`), so the window is `[23.142386, 23.374972] s`. |
| F2 | both errors decrease on every refinement; finest `abs(P_h - P) <= 1.25e-7` and `T - T_h <= 4.03 s`; signed window as F1 |
| F3 | exit-time orders in `[0.990, 1.005]`; finest `T - T_h <= 46.70 s`; signed window as F1 |
| F4 | exit-time orders in `[0.990, 1.005]`; finest `T - T_h <= 6.67 s`; signed window as F1; `P(stop) = 1` exactly; the two lower bins bitwise unchanged |
| F5 | both errors decrease on every refinement; per-mesh `abs(P_h - P)` at most `1.36e-6`, `3.20e-7`, `6.75e-8`; finest `T - T_h <= 5.15 s`; signed window as F1 |
| F6 | per-mesh hit bounds and orders as F1; mirror identity `abs(P_h(F6) + P_h(F1) - 1) <= 1e-12` at mirrored nodes on each mesh; exit-time orders in `[0.985, 1.000]`; finest `T - T_h <= 0.568 s`; signed window as F1 |
| F7 | exit-time orders in `[1.980, 2.010]`; finest `abs(T - T_h) <= 0.0424 s`; signed window as F1 (negative centre); `P(stop) = 1` exactly; the empty bin bitwise unchanged |
| Discrete identity, all fixtures and meshes | kernel-rate chain against the test-side chain built from closed-form rates **with the actual target distances of each state**, `<= 1e-10` relative for both `P_h` and `T_h` |
| Rate identity, every interior, edge and reflecting node | the moment-matched formula with the **actual** `h_-` and `h_+` of each state (4.1 at edges, 4.3 at reflecting nodes), `<= 128` binary64 eps relative (as the A2 FWE06 rate check) |
| RC fixed-wave identity (F1; F2 with scale-factor energies) | `<= 1e-12` relative at every interior RC cell (FWE11) |
| Monte Carlo (F1, `h = 1/64`, kernel event loop, D3) | 16,384 paths per callback in every build. Hit fraction and mean exit time within 6 standard errors of the discrete values. |

**Pre-run D3 choice.** Use the 16,384-path fallback for both FWE11 and FWE12.
The sanitized A2 FWE04 audit took `0.70 s` for 65,536 pairs of preparation
and event calls. Scaling that cost to 17 million events per callback gives
about 180 seconds for both callbacks before A3's multi-bin staging and
ownership overhead. The smaller ensemble bounds routine runtime while
retaining D3's six-standard-error criterion. This choice precedes every A3
kernel run and applies identically in strict, sanitizer, and native builds.

**A3.7 freeze.** The first A3 kernel execution used the binary64 geometry,
70-digit backward ODE and discrete solves, and independently audited one-ULP
outcomes in `srcSEP/util/sep_finite_wave_a3_frozen.h`. The SHA-256 of these
inputs is `b7ed00ad143a3dac42e59d58c68b2734c86040c67b655b2deacb46cae2e3db2a`.
`/usr/bin/python3 -B srcSEP/validation/physics/freeze_a3_two_bin_reference.py`
reproduces the header byte for byte. The frozen predictions meet every
planning bound in the table. The signed time errors include a negative
centre for F7. The one-ULP expected results in branch and side order are
along-B below `Ok`, along-B above `Unresolved`, against-B below and above
`Unresolved`. The exit windows and rate tolerances remain as declared.

## 6. Tasks

| Task | Work | Done when |
|---|---|---|
| A3.1 | Per D7 (a): move the A2 kernel's coefficient, target, staging and clock helpers into shared internal functions, with no behaviour change. | FWE01–FWE09 CSVs and metrics byte-identical to the A2 gate |
| A3.2 | `PrepareSupport` from the orbit source and the declared start: bins outside pitch support excluded, collapsed bins Unresolved, empty bins as zero-power boundaries, witness only for populated component bins. Component and edge classification; per-bin anchors; the three-case depletion contract on the unrounded root; `CheckState` (2.2, 2.3, 4.1, 4.2). | Unit checks inside FWE14 and FWE15 |
| A3.3 | Targets with actual distances, edge rule 4.1, reflecting rule 4.3, halving, mark check, terminal test on the destination state, control modes C1–C6 (4.3, 4.4, 4.6, 4.7) | Rate identity of FWE12 at 128 eps |
| A3.4 | Per-bin staging and audits. Test-side partition audit on the pinned orbit and canonical edges, RC partition on the pinned orbit, and a separate encoded-momentum check (4.5). | FWE14 |
| A3.5 | Reference module, A1-style, linking no RC or kernel code: piecewise scale and speed 3.4 with the sign-aware `sigma`; Gauss–Kronrod 7/15 and tanh–sinh `T` split at stops, edges and `zeta0`; reflecting forms 3.5 and 3.5'; regularized check 3.3. Independent backward-ODE values computed with mpmath in a committed script, as `recompute_fwe03_exit_time.py`. | FWE10 |
| A3.6 | Deterministic solvers: tridiagonal (F1, F3, F4, F6, F7) and a general sparse solve over the reachable state set, enumerated from the start state (F2, F5); test-side closed-form rates with the actual target distances. | Discrete identity of section 5.4 |
| A3.7 | Derive and freeze section 5.4 with a committed derivation script, before the first kernel run. This includes the RC-identity tolerance, the signed windows centred on `T_ref - T_ref,h`, the depletion-root cases of section 2.3, and the explicit expected outcome of every FWE15 one-ULP state. Each one-ULP outcome is derived with the full staging audit (encoded particle energy and parallel momentum, magnetic transfer, operand bounds) applied to **both** positive-rate targets of the prepared state. | Values recorded here and reviewed |
| A3.8 | Descriptors FWE10–FWE16 (D1). Runner: reference build without RC, as A1, and kernel build, as A2. Make target; orchestrator step reading FWE01–FWE16; `routine_fixture_manifest.json` (231 + 7 = 238 routine IDs); native callbacks on one and two ranks. | Strict, ASan/UBSan and native PASS |
| A3.9 | Planted-bug probe (D6), predeclared: swap `h_+-` at the edge (detectable through F5); swap `D_+-`; drop the `beta` term at the edge; let a step cross an edge; debit the departure bin; take `W(e)` from the wrong bin; scale edge rates by `Gamma`; reflecting rule with a stale `h_out`; recompute the canonical edge per bin; draw at an absorbing edge; use the positive-pitch sign of `f'` (or `beta`) at negative pitch (detectable through F6 and F7). | Every mutant FAILs at least one test with no ERROR; recorded in STATUS.md |
| A3.10 | Documentation: results in this file, the parent plan, TURBULENCE_MODEL.md, test/README.md, STATUS.md, development_requirements.json (no status promotion). | Updated in the same change |

## 7. Test specifications

Group, registry, statistics, artifacts and seeds follow parent plan section 2.
The IDs FWE10–FWE16 in group `FWE` are accepted under D1.

**FWE10 — two-bin and reflecting references** (reference build, no RC or
kernel link).
- Purpose: the section 3 references are correct, and law 3.1 is the limit of
  the adopted interior law, before any kernel is compared with them.
- Metrics and acceptance:
  - closed-form `S` against quadrature of `1/(g_i f)` at 33 points per bin,
    at both pitch signs (F1 and F6): `<= 1e-13` relative;
  - mirror identity of the references: `abs(P(F6) + P(F1) - 1) <= 1e-14`;
  - flux identity 3.1 at every shared edge of F1, F2 and F5: `<= 1e-13`
    relative;
  - continuity check: with `D` continuous at the edge, the two-bin `P` equals
    FWE03's `0.2927854935781265888...` within `1e-14`;
  - `T` from the two quadratures for F1–F7: `<= 1e-12` relative difference,
    each within its own error estimate, and each `<= 1e-12` from the frozen
    backward-ODE value;
  - regularized limit 3.3 at `eps = 1/64, 1/256, 1/1024`: `abs(P_eps - P_B)`
    decreasing, observed order in `[0.9, 1.1]`, and at the finest `eps`
    smaller than `abs(P_eps - P_A)/100`;
  - accessibility at the depletion stop and finiteness of 3.5.
- Failure modes caught: a wrong interface law in the reference itself, a
  wrong scale constant, a bin width or `W(e)` taken from the wrong bin, and a
  shared normalization error (through the ODE value).

**FWE11 — hit probability across edges** (kernel).
- Procedure:
  - F1, F2, F5 and F6 on `h = 1/64, 1/128, 1/256`, with the deterministic
    chain built from kernel rates, and the F6/F1 mirror identity at mirrored
    nodes;
  - 16,384 kernel-driven paths on F1 at `h = 1/64` from `zeta0 = e`;
  - **RC fixed-wave identity**, on F1, and on F2 with scale-factor energies:
    - Build RC `BuildGenerator` for the fixture's k edges, with each bin's
      energy frozen at `W_i^f = g_i/A0_i` (equation 3.4). For F1 this is
      `W_i(e)`. For F2 it is one value per bin taken from the scale factors,
      because the middle bin's energy differs at its two edges (`a/16` and
      `37a/192`), so freezing at an edge energy cannot keep both interface
      ratios.
    - Use 256, 512 and 1024 cells. These are multiples of 8, so `l = 1/4` and
      `r = 3/4` are cell faces.
    - Impose the stops as absorbing cells: the cell immediately below `l` and
      the cell immediately above `r`. Solve the hit probability of the upper
      absorbing cell from every interior cell with RC's left and right rates.
      For adjacent increments `d_j = P_j - P_(j-1)`, the stopped equation
      gives `d_(j+1) = (q_left,j / q_right,j) d_j`. Normalize the increments
      to sum to 1 and compare their cumulative sums to the scale law.
    - It must equal the law-3.1 closed form evaluated at the RC cell centres,
      with the stops at the centres of the two absorbing cells.
    - This is an identity, not a convergence test. A nearest-neighbour chain's
      hit probability depends only on its summed resistances, and RC
      integrates the exact resistance between centres.
    - A review probe gave `<= 3.6e-15` relative on all three meshes for F1, and
      0.22 for equal frozen energies (the W-free law).
- Acceptance: section 5.4 hit-probability rows, the RC identity at
  `<= 1e-12`, the discrete identity, and Monte Carlo within 6 SE.
- Failure modes caught: the controls C1, C3 and C4, a wrong skewness, a
  wrong `W(e)` or `A0` at the edge, an edge treated as reflecting, and lost
  transmission.

**FWE12 — exit time and edge normalization** (kernel).
- Procedure: F1–F7 on the three meshes; Monte Carlo mean exit time on F1.
- Acceptance:
  - the exit-time rows of 5.4, including the signed windows;
  - rate identity at every node, always with that state's **actual** `h_-`
    and `h_+`:
    - interior nodes against `q_+ = (2D + b h_-)/[h_+ (h_+ + h_-)]` and
      `q_- = (2D - b h_+)/[h_- (h_+ + h_-)]`;
    - edge nodes against 4.1;
    - reflecting nodes against 4.3;
    - in each case `D` is built from the RC frequency at an interior witness
      of each bin and the closed-form `f/J`, and `b = beta D`;
    - a symmetric oracle would reject correct rates. At F2, `zeta = 3/8`,
      `h = 1/64`, the minus step is `1/192`, and the correct minus rate is 4.5
      times the symmetric prediction;
  - discrete identity;
  - Monte Carlo within 6 SE.
- Failure modes caught: a sticky edge (C5), a time factor at the edge, a
  wrong half-cell at a reflecting edge, a wrong speed measure, and swapped
  step lengths at an edge (F5).

**FWE13 — interface negative controls.** C1, C3, C4, C5 and C6 run on F1,
and C1, C3, C4 and C5 also on F6 (negative pitch).
- The rate controls must fail their gates in 5.3 on every mesh. For C5, the
  test also records that the hit criteria accept it, which documents why
  FWE12 needs its two-sided checks. C6 must be rejected atomically by the
  staging guard on every mesh. FWE14 supplies the separate direct check of
  the partition audit. Each control's energy ledger is recorded.
- If any control passes the criteria meant to reject it, FWE13 fails.

**FWE14 — per-bin partition and transfer identities.**
- Ensemble: 65,536 single events. The states are exactly at edges, or at
  distances `h/3`, `h/16`, `2^-20` and `2^-30` from an edge on either side.
  - The A3.7 freeze script independently checks representability for both
    targets of each stencil, including signed particle momentum, kinetic
    energy, and magnetic debit in the encoded states. The one-ULP states
    belong to FWE15, with their own expected outcomes.
  - The edge states include unequal stencils: the F5 edges, and edges next to
    a depletion root.
  - Both branches are used (`a > 0` and `a < 0` mirror the depletion side),
    each with its own canonical edges, together with weights x1 and x2 and
    both directions of the `D` jump.
- Acceptance:
  - every target lies in one closed bin, by the partition audit of 4.5 on the
    pinned orbit and canonical edges, and RC's partition on the pinned orbit
    returns the same single bin;
  - only that bin changes, and every other bin is bitwise equal;
  - `BinExchange` bin and helicity are correct;
  - the encoded momenta equal `ToPlasmaFrame` of the pinned orbit, and
    represented energy and canonical pseudomomentum close per bin within the
    FWE04 operand bounds;
  - at edge events, identities 4.2 with the actual `h_-` and `h_+` hold to
    `64` unit roundoffs;
  - the kernel rejects the doubled debit and rejects the C6 wrong-bin
    proposal atomically. FWE14 also calls the independent partition audit
    on a successful edge event, then on copies with a wrong exchange label
    or stored-bin debit. The redirected debit preserves the total change
    within the event's existing magnetic roundoff bound.

**FWE15 — disconnected support and typed failures.**
- F3, F4, and F7, deterministic and with 4,096 kernel paths each:
  - every path ends at the stop;
  - every reachable transient node in the candidate rate graph can reach its
    sole absorbing stop, which establishes `P(stop) = 1`. The numerical
    backward solution is compared with 1 to a tolerance of `1e-12`;
  - no state enters a zero-power interval or the gap. F3 and F4 stay at
    positive pitch and F7 stays at negative pitch;
  - populated left-handed bins (F3) and the far bin (F4) are bitwise
    unchanged after every event.
- **Depletion contract** (section 2.3). Roots are constructed from exact
  anchors on both branches:

  | Root position | Expected outcome |
  |---|---|
  | One ULP of `e` inside the edge | Interior depletion; Absorbing |
  | Inside by less than half an ULP | Depletion at the edge |
  | Exactly at `e` | Depletion at the edge |
  | Beyond by less than half an ULP (rounds to `e`) | No depletion; positive `W_i(e)` stored; the landing is Ok, and the next preparation is Unresolved (weak mark, below) |
  | Beyond by one ULP | No depletion; positive `W_i(e)` stored |

  - For a depletion at the edge, the drained bin is stored as exactly 0 and
    re-anchored at `(e, 0)`, and the anchor check of every bin passes.
  - With the other side populated, the particle continues from the
    reflecting edge, and a new waiting depth is drawn. With both sides
    empty, the state is Absorbing with no draw.
- **Weak mark after a valid landing.** Take the no-depletion landing above on
  the F1 edge: the root is `2^-56` beyond `e`, and the lower bin arrives with
  `W_-(e) = a 2^-56 > 0`.
  - The landing event itself is Ok and passes every audit.
  - At the edge, `D_-/D_+ = 4 x 2^-56/6`, and rule 4.1 with `h = 1/64` gives a
    minus-mark probability of `9.7466e-18`. That is below the keyed RNG grid
    step `2^-53 = 1.11e-16`.
  - The next preparation must return Unresolved through
    `JumpMarkIsRepresentable`, with state, clock and RNG unchanged.
  - This failure exists only at edges: in a bin interior both rates scale with
    the same `W`, but at an edge they use different bins' energies.
- **Preparation from the declared start.** In F4 the orbit source lies in the
  empty band (`zeta = 0.38300`), and the context is still built for the
  declared start `5/8`. A declared start inside a zero-power interval is
  InvalidInput.
- **Support classification:**
  - A spectrum with an extra low-k bin whose upper edge is at or below `k*`
    prepares a valid component: the bin is excluded, with no error.
  - An empty bin next to the component is a reflecting boundary, and its RC
    check reports `active = false` with the zero-energy reason.
  - A supported bin whose pitch interval collapses at binary64 resolution is
    Unresolved.
- **One-ULP states.** These are the states one ULP below and above the F1 edge
  on both branches, each with its own canonical edge.
  - The expected outcome belongs to the **prepared state**, not only to the
    step onto the edge. It comes from a test-side re-implementation of the
    full staging audit, applied to both positive-rate targets:
    - the encoded particle energy and parallel-momentum changes, computed from
      the stored `ToPlasmaFrame` momenta, must have the canonical sign;
    - the magnetic transfer audit must pass;
    - every operand bound must hold.
  - The expected result is Ok only if both targets pass. Otherwise it is
    Unresolved, with state, clock and RNG unchanged.
  - A3.7 freezes the four outcomes. The second review's probe, which checked
    the parallel-momentum, kinetic-energy and magnetic signs of the step onto
    the edge, gives:

    | Branch | From below | From above |
    |---|---|---|
    | along-B | all three signs canonical (candidate Ok) | parallel momentum canonical, encoded kinetic energy wrong sign: Unresolved |
    | against-B | parallel momentum and kinetic energy erased: Unresolved | parallel momentum canonical, encoded kinetic energy wrong sign: Unresolved |

  - The first revision of this plan listed three of these states as
    "visible". That came from a parallel-momentum check only and is
    superseded.
- Typed failures from section 4.6 leave state, clock and RNG unchanged:
  - a collapsed supported bin (Unresolved);
  - stored `W_i` inconsistent with 2.2 for its own anchor;
  - the erased one-ULP states above;
  - a target at `|zeta| = 1` under D4 (a);
  - halving limit at an edge state.
- At the stiff interface `e = 15/16`, the plus rate numerator
  `D_plus(2 + beta h_minus)` is negative for the initial step `1/4` and
  its first halving. With zero or one halving allowed, preparation and
  advance return `Unresolved` atomically. With two halvings, the target
  pitches are `7/8` and `63/64`. Both rates match equation 4.1 at the
  actual unequal distances using the existing `128 eps` rate bound.
- The canonical-edge mismatch guard is tested by the A3.9 mutation that
  displaces one mapped edge. FWE14 must report the corresponding kernel
  diagnostic.

**FWE16 — event clock across edges.** The FWE09 procedure applied to F1 and F5
paths with many edge visits, including unequal edge stencils, and to F3 and
F7 paths with reflections:
- byte-identical replay;
- cut and restore at arbitrary times;
- particle reordering.

Path or checkpoint invariant violations are FAIL, and setup failures are
ERROR.

## 8. Exit gate of A3

The gate requires:
- FWE10–FWE16 PASS in strict and ASan/UBSan builds and as native callbacks on
  one and two ranks;
- FWE01–FWE09 unchanged, byte-identical;
- every A3.9 mutant detected;
- documentation updated;
- no requirement status promoted.

The gate verifies the one-particle constrained kernel across k edges and
zero-power boundaries against independent references. It does not qualify
shared bins among particles or branches, weight convergence, material/WKB
coupling, native publication or the `|zeta| = 1` boundary.

The original A3 campaign passed FWE01–FWE16 in strict C++11, ASan/UBSan, and
native one- and two-rank runs. A1/A2 seeds, metrics, and CSV bytes match the
clean `095c2e2` baseline in those same modes. All 11 original A3.9 defects
produced `FAIL` with no `ERROR`, and the unmutated checks passed. The 17
native evidence tables agree byte for byte across MPI ranks and layouts.
The routine catalog contains 238 IDs. The review follow-up records the
additional halving mutation and test coverage.
[Original campaign](../../STATUS.md#a3-signed-sharp-interfaces) ·
[Review follow-up](../../STATUS.md#a3-review-follow-up)

## 9. Decisions (accepted by the user, 2026-11-29)

The user accepted the recommendations D1–D7 on 2026-11-29. This record is
dated and is not rewritten later. A later change of direction is added as a
new dated entry.

| # | Decision | Accepted choice | Not chosen |
|---|---|---|---|
| D1 | Test IDs | FWE10–FWE16 in group `FWE`, as specified in section 7. Each test has one failure class, as FWE01–FWE09 do. | Fewer tests with merged scope |
| D2 | F1 energies | `W_-(e) = W_+(e)/4` (`D` jump 24). It gives the largest margins for C1, C3 and C4 (section 5). | Ratio 4 (jump 1.5) |
| D3 | Monte Carlo driver | The A3 kernel event loop at 65,536 paths: about `1.7e7` events for F1, as many jumps as A2's FWE05 harness sampling, each running the full kernel with staging and audits. If the sanitizer build is too slow, 16,384 paths (6 SE = 0.0135, still well below C4's 0.196). A3.7 fixes the path count before the first run, on runtime grounds only, never after a statistical result. | The A1 harness on the kernel's rate table |
| D4 | `abs(zeta) = 1` natural boundary | (a): in A3, a target exactly at `abs(zeta) = 1` returns Unresolved, and its treatment is derived in a separate approved step before A5. It is a degenerate-diffusion boundary, not an interface, and needs its own analysis. Field-aligned SEPs make it necessary before production. | (b): an adaptive outward step rule and a natural-boundary fixture in A3 |
| D5 | Exit-time acceptance | Signed two-sided windows plus the rate and discrete identities, in addition to A2-style bands (sections 5.3 and 5.4, control C5) | Bands only |
| D6 | Planted-bug probe | Exit-gate evidence (task A3.9, section 8) | Review-only evidence |
| D7 | Code layout | (a): refactor the A2 internals into shared helpers as task A3.1, gated by byte-identical FWE01–FWE09 results (section 4.8) | (b): a separate A3 module that duplicates them |

**Review note (2026-11-29).** The independent review of this plan (section 11)
showed that `|zeta| = 1` is a Feller entrance boundary while `W > 0` there, not
a natural boundary as the wording of D4 says (section 3.7). Decision D4 itself
is unchanged: returning Unresolved remains the A3 scope decision.

## 10. Risks and open items

- **Particle-dependent edge positions.** `k* = |q| B Gamma/p'`, so the same k
  edge maps to a different pitch for each orbit. Contexts stay per orbit, as
  in A2.
- **Weak marks at edges.** At an edge where one side's one-sided `D` is below
  about `2^-53` of the other side's, the weaker mark is not representable, and
  the state is Unresolved (FWE15). A no-depletion landing with a tiny
  remaining energy produces exactly this. Like the erased one-ULP transfers
  below, it stops the first qualification run under decision 7.6, and A4 and
  A6 must measure how often it occurs. Any remedy changes the event law at
  the edge and needs its own decision.
- **States within an ulp of an edge** return Unresolved when their transfer
  is erased. Their frequency in production is unknown. Under decision 7.6 of
  the parent plan the first qualification run stops on them, which A6 must
  quantify.
- **A4 changes the energies at an edge** between visits, because other
  particles also exchange with the same bins. Rule 4.1 uses the current
  values, consistent with the freezing argument of 3.3. A4 must test this
  explicitly.
- **F2's second edge and F5's narrow bin** are not binary64 numbers. A3.7
  references use the stored canonical doubles.
- **RC `ValidateProposal` at edges.** Rebuilding the orbit from rounded
  momenta can move a canonical edge by one ULP and reject a correct
  single-bin proposal (section 11, R2). A3 does not use it as an oracle there.
  Making it robust at edges is a separate RC change, needed before a native
  transaction relies on it (A6).
- **FWE10 cost.** The regularized check uses nested quadrature. The planning
  script needs about 9 minutes in mpmath. The long-double C++ version must
  stay within the routine budget, or the check moves to an Extended
  descriptor (to be decided at A3.8 if needed).

## 11. Review of 2026-11-29

An independent review raised five points. Each was checked against the code,
the planning script and probes before this plan was changed, and all five were
confirmed.

| # | Review point | Verification | Change |
|---|---|---|---|
| R1 | The FWE12 interior rate oracle was symmetric, so it rejects correct rates on unequal stencils. Both F2 edge nodes have symmetric steps, so swapping `h_-` and `h_+` at an edge went undetected. | At F2, `zeta = 3/8`, `h = 1/64`: `h_- = 1/192` and `h_+ = 1/64`. The correct minus rate is 4.5 times the symmetric prediction, and the plus rate 1.53 times. Both F2 edge nodes have `h_- = h_+ = h` on all three meshes. | The oracle uses the actual distances (4.3, 5.4, FWE12). New fixture F5 has unequal steps at both edges; with it, the swap is 2,700–3,700 times worse than the correct rule (5.2). |
| R2 | RC `ValidateProposal` can reject a correct single-bin transfer, and the one-ULP states need explicit outcomes. | `ValidateProposal` rebuilds the orbit with `PrepareOrbit` from the proposal's rounded momenta (`sep_resonant_collision.cpp`, `ValidateProposal`). On the against-B branch, the review probe found the edge `0x1.f7e02eaade40cp-2` remapped to `0x1.f7e02eaade40bp-2`, and 3 of 8 single-bin proposals from RC's own `ProposeJump` were rejected. A second probe found 1-ULP steps onto the edge visible from both sides on along-B, but erased from below on against-B; 2 ULPs and more were visible in every case. | Partition audit on the pinned orbit and canonical edges, with a separate encoded-momentum check (4.5, FWE14). One-ULP states moved to FWE15 with explicit outcomes. |
| R3 | Preparation and depletion need a state contract. | In F4, the A2 orbit source maps to `zeta = 0.38300` (in the empty band) while the declared start is `5/8`. A2 ends a path when the event's bin reaches zero (`AdvanceOneBin`, `stopped = ... magneticEnergyJ == 0`). | `PrepareSupport` takes the orbit source and the declared start (4.1). Per-bin anchors and the depletion-at-edge contract (2.3). The terminal test is on the destination state (4.6). |
| R4 | The RC fixed-wave comparison needs a precise fixture and stop treatment. | In F2, the middle bin has `W = a/16` at `1/2` and `37a/192` at `e2`. A probe on F1 with absorbing cells matched law 3.1 at RC cell centres to `<= 3.6e-15` on 256, 512 and 1024 cells; equal frozen energies (the W-free law) differed by 0.22. | The FWE11 RC check is now an identity, with `W_i^f = g_i/A0_i` and absorbing cells, at `<= 1e-12`. |
| R5 | `abs(zeta) = 1` is a Feller entrance boundary for positive limiting wave energy. | `Sigma` is infinite because the scale diverges logarithmically; `N` is finite because the speed density stays finite. The boundary becomes natural if `W(+-1) = 0`. | Sections 1, 2.2 and 3.7, and the review note in section 9. D4 is unchanged. |

Probe evidence is in temporary locations and is not durable:
- The review probe and its logs: `/tmp/sep-a3-plan-audit.OhMi67/` (`edge.cpp`,
  `edge.log`, `stencils.log`, `reference.log`).
- This revision's RC-identity and ULP probes: `rc_identity.cpp` and
  `ulp_steps.cpp` in the session scratchpad.
- The F5 values are reproduced by the planning script.

A3.7 re-derives every value that it freezes.

### Second review (2026-11-29)

The second review found the first revision's main changes reproduced. It
reproduced the F5 convergence and the detection of swapped edge steps, and
found the F2 RC identity at `1.04e-15`, `2.09e-15` and `3.87e-15` on 256, 512
and 1024 cells. It then asked for four corrections before the A3.7 freeze.
Each was checked against the code, the plan text and the review's probe output
(`/tmp/sep-a3-revision-audit.7sy63U/`, temporary), and all four were
confirmed.

| # | Correction | Verification | Change |
|---|---|---|---|
| R6 | Depletion at an edge was ambiguous | A root beyond the edge by `2^-56` rounds to the edge double while the exact `W(e)` is still positive. A root inside by the same amount also rounds to the edge, and the first-revision wording then gave both "absorbing interior node" and "continue from the edge". The A2 code compares the unrounded root (`toRoot <= distance`). | Three-case table on the unrounded root, with storage and roundoff treatment (2.3); five root positions tested in FWE15 |
| R7 | The one-ULP and partition oracles were incomplete | Along-B from above and against-B from above: canonical parallel-momentum sign, but wrong encoded kinetic-energy sign; against-B from below: both erased. A2 stages both positive-rate targets before any draw. `ProposeJump` passed with 2, 64 and 128 base cells, and failed with 256 for a step of `1/64`. | Full staging audit on both targets defines the expected outcome; the probe table replaces the first revision's parallel-momentum-only result (FWE15, A3.7). RC partition pinned to 2 base cells (4.5). |
| R8 | Bins outside pitch support were treated as malformed | RC returns OutOfDomain for a valid low-k bin below `k*`, while other bins of the same spectrum support the particle. For an empty bin, `EvaluateResonance` returns status OK with `active = false`. | Support classification and populated-only witness in `PrepareSupport` (2.2, 4.1); new FWE15 cases |
| R9 | Two acceptance formulas were wrong as written | Summing equation 3.4 over every bin gives `S(l) = -0.0046` (normalized) instead of 0; the planning script clamps. The signed window read as a multiple of `T_h = 696.613187 s` instead of the error `23.258679 s` at `h = 1/64`. | Clamped scale with `c_i` (3.5); window centred on `T_ref - T_ref,h` (5.3, 5.4, A3.7) |

### Third review (2026-11-29)

The third review confirmed that the four corrections of the second review are
in place, and that A3.1 does not depend on the open points. It asked for two
items before the A3.7 freeze. Both were verified and adopted.

| # | Point | Verification | Change |
|---|---|---|---|
| R10 | Negative pitch is not covered: the written scale primitive is wrong for `zeta < 0`, and the fixtures transport only at positive pitch | `sigma = -log(1-zeta^2)/2` decreases on `[-1/2, -1/4]` (`-0.1115718`), whereas `1/f > 0` there. The sign-aware form matches quadrature (`+0.1115718`), and RC's `IntegratedResistance` applies the sign. For a positive charge, left-handed waves resonate at `zeta < 0` on either branch (RC `EvaluateResonance`), so both branches at positive pitch do not exercise this case. The positivity remark of 4.3 also held only for `zeta > 0`. | Sign-aware `sigma` (3.5) and `f'`/`beta` for both signs (2.1). Positivity for both signs (4.3). Mirrored transmission F6, with the identity `P(F6) = 1 - P(F1)`, and mirrored reflection F7 with form 3.5' (sections 5, 7). New planted defect A3.9. |
| R11 | After a valid landing with tiny positive energy, the next jump is numerically unresolved | F1 edge, root `2^-56` beyond `e`: `D_-/D_+ = 4 x 2^-56/6`, giving a minus-mark probability of `9.7466e-18` by rule 4.1. That is below the RNG grid step `2^-53`, so `JumpMarkIsRepresentable` (`sep_finite_wave_harness.cpp`) rejects it. | FWE15 case with explicit outcomes (landing Ok, next preparation Unresolved, state, clock and RNG unchanged); depletion table updated; risk entry in section 10 |
