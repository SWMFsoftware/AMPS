# Design A: an axisymmetric CME-shock calculation from 1.05 R☉ with the AMPS MHD library

**External review document · Draft 5.1 · 20 December 2026**

**Status: the owner accepted the recommendations of §11 on 20 December 2026 (DECISIONS item 24). Nothing in it is implemented, and no implementation is authorized yet.**
- Design A follows stage B. Stage B needs the owner's go-ahead after the stage A report (DECISIONS item 20).
- Draft 5.1 makes three changes to draft 5.0 and no other. It records the owner's decisions in §11. It adds a lower base, at 1.012 R☉, to the base-height sensitivity test V14; the default base stays at 1.05 R☉. It adds one note to §7, on the ledger denominator.
- Draft 5.0, `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v5.md` (SHA-256 `3496e61b5b171cdaeb150dcb450bbd983be5111c9ca0806d2c67590ca103c4dc`), is kept unchanged. No external review of draft 5.0 or 5.1 has been received.
- Draft 5.0 answers the fourth technical review `DESIGN_A_CORONAL_SHOCK_REVIEW_v4.md` (SHA-256 `2d921a12c992e0c7b6a2899711686801181c35b6ad699698f0a7e840958b9a8a`). The point-by-point answer is in `DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v4.md`.
- The reviewed texts are kept unchanged:
  - draft 4.0, `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v4.md` (SHA-256 `967a9a5ed8c3926448705089848fd076517ed3684b5be0c9453a701bbd1f1f33`);
  - draft 3.0, `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v3.md` (SHA-256 `042a0398ddc19bf48f2a73af1eac1526d8c8b4c9b03edfd98d70514ce853d064`);
  - draft 2.0, `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v2.md` (SHA-256 `ef378fbd12b91602e75d9c36f6baabcd6c5a7cc989fd73b1b44c734873973ea1`);
  - draft 1.0, `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md` (SHA-256 `2723b4d39d2d21fdef2705b40eb6ac84d063cc161ce1ad75ee4ec4fc36e511cd`).
- The earlier reviews and answers are `DESIGN_A_CORONAL_SHOCK_REVIEW_v1.md` to `_v3.md`, and `DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v1.md` to `_v3.md`.
- It changes neither the stage A gates (DECISIONS item 21) nor the terms of part 2 (item 20).
- It does not change the parent proposal `AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md` (draft 3.1, SHA-256 `f61e8633e5ffbb66e20f2da64e1d6a9f64e8b03b567ba9b81d270d715e19b88b`).

**Decisions taken, and what is still asked of reviewers.** The owner decided questions DA-01 to DA-13 on the implementer's recommendations (§11). One of them is provisional: the base law of §4.4 (DA-02) is new in draft 5.0, no review has seen it, and a reviewer's judgement of it is still sought. Design A is a two-dimensional axisymmetric (2.5D) calculation of CME-driven shock formation and propagation:
- from a coronal base at 1.05 R☉ to an outer boundary at 30 R☉;
- over the whole sphere;
- symmetric about the CME axis;
- writing an offline shock record at 10–20 R☉ for a later, separately decided continuation.

Section 11 lists the questions (DA-01 to DA-13), with the recommendations of all four reviews and the owner's decisions.

**Who asked for it.** The owner asked on 19 December 2026 for this design, with the base at 1.05 R☉, to be written for external review. The owner also stated two standing requirements:
- the library must stay general-purpose;
- its immediate application is CME-driven shock formation and dynamics in the solar corona.

## What changed from draft 5.0

| Change | Where |
|---|---|
| The owner's decisions of 20 December 2026 are recorded (DECISIONS item 24). They accept the implementer's recommendations on DA-01 to DA-13 | Header, §11 |
| V14 gains a lower base at 1.012 R☉, the mesh face 12 cells below the default. 1.05 R☉ stays the default base. V14 stays DIAGNOSTIC | §2.4, §4.4, V14, §10, §12 |
| A note at the ledger denominator D. The stage A convention that D follows was corrected after the first stage A run (DECISIONS item 25) | §7 |

Nothing else is changed: no limit, no test other than V14, no phase and no other section.

## What changed from draft 4.0

The changes of drafts 2.0 to 4.0 are listed in those drafts and in the first three responses.

| Fourth-review finding | Change in draft 5.0 | Sections |
|---|---|---|
| 1. Gravity could be counted twice; the parent's correction term was dropped | With gravity the stored energy is the parent's combined energy (fluid plus potential). It is updated once, by a face flux that carries the potential. The gravitational work is no longer applied; it is an independent check. One potential moment serves initialization, recovery, restart and the audit. Two ledgers are kept and must agree: an effective one, whose equilibrium term is zero, and a raw one, which carries the parent's correction term. The correction's decay is measured on the net quiet operator | §3, §5 (N11), §7, V2b, V2g |
| 2. The audit had nothing face-resolved to compare; the tag identity was wrong | The audit compares two streams entry by entry (accepted step, stage, face, quantity): the transfer applied to each boundary cell, and one rebuilt upstream from the stage input. Mismatches are summed before any cancellation. Tags are audited as the donor fraction of the effective flux times that flux; a one-face test with a sign reversal and unequal fractions is added | §5 (N11), §7, V2e, V3c |
| 3. The priority list of targets amplified small disturbances at small tilt, jumped at transitions and could accept an unsolvable reversed state | The list is replaced by one law: the reservoir Riemann trace, corrected by the smallest change of the incoming waves that makes both tangential electric components zero. It needs no choice of targets, is continuous through every transition and has a bounded response. Solvability is tested by a conditioning limit and by the exact residual. Deep flow reversal is an expected refusal. The reservoir must satisfy the full vector conducting equality. **This changes how the base answers compressive waves:** it absorbs them, where draft 4.0's fixed pressure reflected them | §4.4, §4.6, V3c, V3d, DA-02 |
| 4. A reference estimate was treated as a guarantee | A guaranteed order decision needs ε_ref ≤ 0.05 d_min, not 0.1 d_min. Each reference is declared certified or estimated before launch. An estimate needs an independent check of common bias and is labelled in the result. Decisions compare interval endpoints directly. Unresolved is recorded under the existing status words, as SKIP with a reason | §7, V2c, V3b, V5b, V8a, risk 11 |
| 5. The angular width of a patch had no estimator | Each edge of a patch is bracketed between the last admissible sample and the adjacent resolved inadmissible one. The onset is bracketed by the earliest possible and the first certain crossing of the width. Interpolation is allowed only for a continuous, resolved margin with a checked error estimate. The shifted mesh keeps both polar faces | §4.8, V9d, V12b |
| 6. The cross-term residual can vanish identically, and one reversed transfer hides in a sum | Stencils with an algebraic identity are checked cell by cell against a rounding bound, and their transfer is compared with one calculated independently. The order test is kept only where the leading error is shown to be nonzero before launch. The reversed transfer is tested in its own cell and step | §5 (N3), V5d |
| Editorial | Draft 4.0's change table cited a row V2g that did not exist; V3b was meant. V2g is now a new row, for the energy variable and the two ledgers. "Before any 2-D output" is now stated by phase | §4.8, §7, V12a |

## How to use this document

| Reader | Start here | What to judge |
|---|---|---|
| Physics reviewer | §§1–4, 10 | Whether the symmetry, the ambient corona, the base, the drivers and the shock-admission rule can answer questions about shock formation and propagation |
| Numerical reviewer | §§5–7 | Whether the extensions are sound, ordered correctly and testable against independent references |
| Coronal-model reviewer | §§4, 6 | The base boundary at 1.05 R☉ compared with the threaded and chromospheric bases of AWSoM |
| SEP reviewer | §§2, 4.7, 4.8, 10 | Whether the offline shock record and a later continuation can serve the particle calculation |
| Integration lead | §§8–9, 11 | Cost, order of work, predecessors and the decisions needed |

## 1. Summary

Design A studies **how a specified disturbance steepens into a shock in a prescribed axisymmetric corona, and how that shock propagates to 10–20 R☉**. It extends the spherical-meridian solver of stage A in six ways:
1. a perfectly conducting coronal base at 1.05 R☉ with boundary data set per flow regime;
2. gravity and a prescribed heating function, as in the verification wind of v3 §8;
3. exact ambient coronae defined by frozen input files;
4. controlled eruption drivers that are symmetric about the CME axis, added to a separately stored quiet state;
5. a classifier that admits a front as a fast shock only by the full jump and ordering conditions;
6. numerical devices for robustness, and later, after measurement, for cost.

Every numerical addition is a library capability usable by any application; every solar input lives in an optional problem pack. Design A is a **controlled laboratory**, not an event model.
- It answers whether, when and where a regular fast shock forms for a given driver and corona, and how its height, speed, compression and θ_Bn evolve.
- "No regular fast shock on the interval" and "onset unresolved" are legitimate results, reported as such.
- It writes an offline shock record at the hand-off radius. Feeding that record to the SEP model in `src/models/sep_corona_swcme` is a separate decision (§4.7).
- Event-specific 3-D calculations from magnetograms, and flares, are outside it (§10).

The work is in phases DP0–DP8 (§9). After the stage A report and the owner's decisions (DP0):
1. a minimal generic quiet-state interface (N11) inside stage B work, before stage B first uses equilibrium subtraction (DP1a), then the rest of stage B (DP1b);
2. the robustness devices (DP2);
3. the boundary regimes and the frozen ambients AM0 and AM1 (DP3);
4. the classifier and its fixtures (DP4a), then the thermal pulse and the inflow driver with the localized formation test (DP4b).

The measured cost of the quiet reference then decides any efficiency work (DP5). Background-field splitting proceeds independently (DP6). A strong-field ambient needs a separate equilibrium study, and the magnetic driver needs a matched static solution first.

## 2. Why this design

### 2.1 Two strategies for SEP shocks

| Strategy | MHD domain | Parker estimate at the outer edge of the MHD | Serial hours, 1024 θ cells, quiet Sun / active-region proxy (§8) |
|---|---|---|---|
| Case 1: MHD to 1 AU | 1–215 R☉ | 47° | 64–67 / 581 in one domain; 13–16 / 92–93 with separate inner and outer domains |
| Case 1: MHD to 2 AU | 1–430 R☉ | 65° | 143–146 / 1315; 16–19 / 95–97 with two domains |
| **Case 2: MHD to the hand-off radius, then a separate continuation** | 1–10 or 1–20 R☉ | 3.3° or 5.9° | 2.1–3.3 / 10.4 (10 R☉); 4.4–6.0 / 28.6 (20 R☉) |

- All rows start at 1.0 R☉, and in case 2 the domain ends at the hand-off radius, so the strategies are compared alike. Design A's own domain, 1.05–30 R☉, is costed in §8.
- The hours use the solver's own time-step rule. Each range spans the assumptions about transverse speeds behind the shock (§8). Draft 1.0 used a scalar rule and gave values 1.3–2× lower.

The deciding argument is geometric, not cost:
- The symmetry axis of design A is the CME axis (v3 §2). The Sun rotates about a different axis, so the Parker spiral cannot be represented.
- The Parker estimate tan ψ = Ωr/u gives 47° at 1 AU. θ_Bn on the observer's field line would be wrong by up to that much. Case 1 therefore needs a 3-D model.
- At the hand-off radii the same estimate gives 3.3° (10 R☉) and 5.9° (20 R☉).
  - These are **endpoint estimates, not a domain-wide bound**. Near the base the wind is slow and the field corotates, and the formula does not apply: it would give 48° at 1.05 R☉.
  - A domain-wide bound on the omitted azimuthal field needs a rotating comparison. In a stationary aligned ideal wind, B_φ/B_r = (v_φ − Ω R_cyl)/v_r. That comparison is the rotating-wind item of v3 B3 (item 2) and is not in design A.
- **The continuation.** `sep_corona_swcme` holds a Parker ambient with rotation, a Rankine–Hugoniot jump solver and data-driven shock histories.
  - Its shock is a Sun-centred sphere or a fixed-width self-similar cap, advanced by a scalar radius history R(t).
  - It represents no sheath, contact or downstream volume (`shock_front/README.md`, `provider.h`).
  - A design A surface r_s(θ, t) can therefore enter it only through a declared, lossy fit or through a new reader (§4.7).

### 2.2 One general solver, not a specialized SEP solver

The cost model of §8 compares devices that reduce the work of an explicit, CFL-limited scheme:
- **Part-steady updating** (only changing cells are advanced): 3.9–6.1×.
- **Radial multirate stepping** (each radial band takes its own step, in powers of two): 2.6–3.5× (draft 1.0 model).
- **The two together:** about 6–9× with the solver's time-step rule.
- **Shock-following refinement**, at four times finer resolution at the shock: 41–63× (draft 1.0 planning model).
- **A moving window around the shock, with a piston boundary standing in for the driver:** 25–74× at 20 R☉ (same model).

These gains are modelled from **assumed** active masks: the disturbed cells are taken to lie within 70° of the axis and inside 1.1 r_s. They are not demonstrated. Part-steady updating and multirate stepping are therefore scheduled only after the cost of the quiet reference has been measured (DP5).

All of these except the window are general devices.
- The window saves nothing while the shock forms, because the window must then include the base. It also replaces the self-consistent driver with a prescribed one.
- Removing generality from the code itself, for example fixing the equation set or the mesh at compile time, would gain an amount we have not measured. We expect tens of percent at most.
- A second solver would need its own qualification and maintenance.

Design A therefore extends the general library.

### 2.3 Whole sphere, not a cone

The domain is the whole meridian, 0 ≤ θ ≤ π, with the axis boundary at both ends. A cone with an open lateral edge has three problems:
- it cuts closed loops and the CME's lateral expansion;
- the shock flank expands well beyond the CME's angular width, and the flank is often the part connected to the observer;
- an open edge there reflects errors back into the sheath.

In the model of §8, part-steady updating makes the whole sphere cheaper than a cone of 60° half-angle without it. The cone holds a third of the θ cells, and part-steady updating saves 3.9–6.1×. The saving is modelled; even without it, the whole sphere costs at most three times the cone.

The AWSoM configurations of BATS-R-US (van der Holst et al. 2014) make the same choice (§6). They use a whole-sphere domain with refinement cones along the CME path and toward Earth, not cone-shaped domains.

### 2.4 Base radius

The owner chose 1.05 R☉, the radius of the threaded AWSoM-R configuration (§6).

| Base | Region | What a base there needs | Status in design A |
|---|---|---|---|
| 1.0 R☉ | Photosphere and chromosphere; transition region about 2000–3000 km up | Heat conduction, radiative loss, heating, a broadened transition region, radial cells of about 100–300 km | Not proposed |
| 1.01 R☉ | Low corona, about 7000 km up | Same as 1.05 R☉; base values less certain | Not proposed as the base. A base at 1.012 R☉ is a sensitivity variant (V14) |
| **1.05 R☉** | Low corona | Prescribed base values (level 0) or field-line threads to the chromosphere (level 1, deferred) | **Proposed** |

- **Observed formation heights.** Metric type II bursts in 32 events of cycle 24 began with the CME leading edge at about 1.2–2 R☉ (Gopalswamy et al. 2013). These are observational proxies used here to plan resolution. Design A does not require a simulated onset inside that range: formation outside it, or none, is a result.
- **Scale height.** At 1.05 R☉ the gravitational scale height at 1–2 MK is about 0.08–0.16 R☉ (mean molecular weight 0.6).
- **Resolution.** The logarithmic mesh resolves it with about 25–50 cells at 1024 θ cells (Δr = 3.2 × 10⁻³ R☉ at the base), so no stretched radial mesh is needed.
- **Why 1.05 R☉ stays the default** (owner's decision of 20 December 2026). A base at 1.012 R☉ would cost almost nothing: 12 more radial cells on 1093 and a time step 1% shorter. The planning wind there is nearly the same as at 1.05 R☉ (§4.4). It is not preferred for three reasons.
  - The transition region is still below it, so the question of how the base answers returning waves (DA-02) remains.
  - Between the transition region and about 1.05 R☉ the real temperature is still rising steeply under heat conduction, which the model does not have. The manufactured wind is at 2.0 MK there.
  - The observed formation heights already lie above 1.05 R☉.
  - V14 measures what the choice changes.

## 3. Scope, authority and exclusions

- **What design A implements.** v3 Appendix B3 lists four coronal items. Item 1 (equilibrium) is within the parent's offline exception; items 2–4 each require an additional decision.
  - Design A takes item 1's static control (§4.3, AM0).
  - It implements item 3 ("lower corona") in a controlled, non-event form, with no magnetogram projection.
  - Of item 4 ("physical thermodynamics and drive"; Lionello et al. 2009) it takes only a prescribed heating function. Conduction, radiative loss and a heating law stay deferred.
  - Item 2 (rotating wind) is not included.
- **Exclusions stay in force unless the owner decides otherwise** (DECISIONS item 20, term 6):
  - serial execution only;
  - no AMPS linkage;
  - no SEP reader or particles;
  - no event use;
  - non-rotating ambient only.
- **The offline shock record (§4.7) is written by the library.** Reading it from `sep_corona_swcme` is an AMPS-side consumer and needs its own decision (DA-11).
- **What stage A provides, and what it does not.** Stage A is EXPERIMENTAL: its gates await approval, and no 2-D result has been scored.
  - *It provides:* the mesh, the conserved state, the HLLD face solver with flagged HLL fallback, UCT constrained transport (Mignone & Del Zanna 2021), SSP-RK2 with atomic rejection, the conservation ledger, the in-memory snapshot restart and the separately tested archive library.
  - *It does not provide* (DECISIONS items 21–22): gravity, heating, equilibrium subtraction as a qualified mode, shock and contact tracking, archive writing from the solver, or the restart record as an archive payload.
  - *`subtract_equilibrium`* exists in the code but has two problems. Design A cannot use it as it stands (N11).
    - It stores the operator of the initial state (MANUAL §11.2), so any perturbation present in the initial data would be held fixed.
    - It subtracts cell by cell. The quiet state's discrete mass rate is removed from mass but not from tagged mass, so the fraction of a uniformly tagged parcel changes wherever that rate is not zero (§5, N11).
    - Its restore path already rebuilds the stored operator from the run's identity rather than from the checkpoint. N11 keeps that property.
    - N11 replaces the cellwise subtraction by one subtraction at the faces. The two are never combined, because together they would remove the quiet mass rate twice (§5, N11).
  - *Energy variable.* Stage A has no gravity. Its stored energy is gas, kinetic and magnetic, and its recovery subtracts no potential term (`MeridianSolver`, `Recover`). With gravity, stage B and design A store the parent's combined energy, which includes the potential (§5, N11).
- **Relation to stage B.** Design A reuses two stage B deliverables: the gravity and heating callbacks with the verification wind (v3 §8), and the shock, contact and sheath tracker (v3 §13).
  - **The quiet-state interface comes first.** v3 §8 requires one background run that preserves "the steady profile by equilibrium subtraction" while a small pressure pulse moves. The stage A interface cannot do that.
    - A minimal generic N11 is therefore proposed inside stage B work, before its first use of subtraction (DP1a, §9).
    - It implements a parent requirement. It changes none of stage B's physics, domain or gates.
    - It needs the owner's decision together with the stage B go-ahead (DA-10).
  - If stage B's tagged cap runs use subtraction, the shared mass and tag flux of N11 applies to them as well. DP1a then includes the small shared-flux check of V2e: uniform fractions in the quiet nonuniform wind, one corrected face, a restart, and the doubled-correction fault. The one-face donor test of V2e is included whether or not the first cap carries tags.
  - Stage B evidence counts only for interfaces its gates actually exercised. Phase DP1b lists them (§9).
  - If stage B needs N4 or N5, that is recorded before any output. The features default to off, and the affected predecessor tests are rerun (DA-10).
  - Stage B's own domain (2.5–50 R☉, hemisphere, superfast driven inflow) is not changed by this document.
- **Gates.** Every limit in §7 is proposed. As in item 20, term 4: the implementer lists the gates; the owner or a second reviewer approves each phase's gates before that phase's first solver output; the implementer does not approve them. The rows of DP1a are approved with the stage B gates.

## 4. Physical model

### 4.1 Geometry, symmetry and frame

- **Frame.** Sun-centred, inertial and non-rotating. The polar axis of the solver is the CME axis. A stored orthonormal triad maps solver components to heliocentric inertial coordinates (v3 §2).
- **Domain.** r ∈ [1.05, 30] R☉ and θ ∈ [0, π], with axis boundaries at θ = 0 and θ = π. The radial faces are logarithmic and the θ faces uniform, giving square cells (Δr = rΔθ).
- **Resolution ladder.** 512, 1024 and 2048 θ cells (546, 1093 and 2185 radial cells). Shifted angular meshes, which keep both polar faces (§4.8), and shifted archive cadences are added for the formation test (V12b).
- **Everything is independent of φ about the CME axis.** This includes the ambient corona, which therefore cannot contain streamers or active-region geometry that is not symmetric about that axis.
- **The solar inputs form an optional pack.** A build without it repeats the generic tests (v3 B4).

### 4.2 Equations

Ideal single-fluid MHD in SI units, as in stage A, plus:
- the gravity of a point mass, GM☉ = 1.3271244 × 10²⁰ m³ s⁻², as in v3 §8;
- a prescribed volumetric source Q(r), fixed in time, as in v3 §8;
- the passive material tags of stage A.

The adiabatic index is γ = 5/3. No conduction, radiation, viscosity or resistivity is included beyond the scheme's numerical dissipation.

### 4.3 Ambient corona

**Every ambient is an input file frozen before any output.**
- The file holds:
  - units and composition (mass per electron, mean molecular weight);
  - the signed magnetic flux and polarity;
  - the density coefficients, Ṁ, the anchor radius R_a and pressure p_a, and GM☉;
  - the quadrature method and its tolerance;
  - the boundary rules.
- Its release record publishes:
  - the extrema of p, T, Q and β;
  - every critical crossing (sonic, Alfvén, fast);
  - both boundary margins (§§4.4–4.5);
  - the continuum momentum, induction and energy residuals of the reference.
- Each ambient is admitted separately against these quantities.

**AM0: static control** (v3 B3 item 1, base moved to 1.05 R☉).
- Isothermal hydrostatic atmosphere: v = 0, ρ = ρ_b exp[GM(1/r − 1/r_b)/c_T²], p = c_T²ρ.
- Radial potential field B_r = B_b (r_b/r)².
- No heating.
- Both radial boundaries take analytic equilibrium states (§4.4). The outflow requirement of §4.5 does not apply.

**AM1: manufactured steady wind with a radial field.** This is the reference ambient. It extends the exact verification wind of v3 §8 to a subsonic base:
- Choose a smooth density ρ(r) > 0, for example a sum of inverse powers of r normalized to coronal values at the base and to 1 AU values, and a mass-loss rate Ṁ.
- Then set

$$
v_r=\frac{\dot M}{4\pi r^2\rho},\qquad B_r=B_b\left(\frac{r_b}{r}\right)^2,\qquad
p(r)=p_a+\int_r^{R_a}\left(\rho v_r\frac{dv_r}{ds}+\frac{\rho GM_\odot}{s^2}\right)ds,
$$

$$
Q(r)=\frac{1}{\gamma-1}\left[v_r\frac{dp}{dr}+\frac{\gamma p}{r^2}\frac{d(r^2v_r)}{dr}\right].
$$

- **The pressure is anchored at a fixed physical radius R_a**, with p_a = p(R_a); both are in the input file.
  - The same formula holds for r > R_a, where the integral changes sign. No value depends on where the domain ends, so moving the outer boundary or the base changes nothing in the common region.
  - Draft 2.0 tied the integral to the outer boundary (p_out at R_out). Resetting the same outer temperature at a new outer radius would then have changed the whole interior. In the example below, keeping T = 1.5 MK at a new end at 60 R☉ would lower the pressure by 7.4% at 10 R☉ and 42% at 20 R☉. It would also multiply Q by 0.46 and 0.27 there, because a pressure offset Δp changes Q by γΔp ∇·v/(γ − 1).
- **Exact steady state.** Transverse components vanish, and a radial field exerts no force. The state is therefore an exact steady solution with source Q(r). It passes smoothly through its sonic and Alfvén points. Q(r) may take either sign: it is a manufactured source, not a heating model.
- **The density law and Ṁ, not p_a alone, set the temperature profile.**
  - Example: the Leblanc density with 400 km/s at 1 AU and T = 1.5 MK at R_a = 30 R☉ gives T = 1.94 MK at 1.05 R☉, 2.10 MK at 5 R☉ and 0.92 MK at 15 R☉.
  - Continued to 60 R☉ with the same anchor, the example reaches T = 5.22 MK at 60 R☉. The wind there (398.7 km/s) is still radially superfast: the radial fast speed is the sound speed, 345.9 km/s. This temperature follows from matching the manufactured profile; it is not a proposed coronal value. If an extension made the atmosphere inadmissible, another extension would be chosen before any output.
  - No choice of p_a keeps this example within 1–2 MK. It would need T(30 R☉) ≤ −5.2 MK to bring 5 R☉ down to 2 MK, but ≥ 1.85 MK to keep 15 R☉ at or above 1 MK.
  - "About 1–2 MK" is therefore descriptive, not a constraint. If a hard range is wanted, the density law or Ṁ is changed analytically before the file is frozen.
- **Single polarity.** B_r has one sign on the whole sphere, so the field has net flux through every sphere (a monopole). It is divergence-free in the shell. It is a manufactured shell test, not a full-Sun ambient; v3 §8 likewise requires balanced polarities and supported current sheets for a full Sun.
- **Admission.** An AM1 input is admitted if:
  - the pressure is positive in the whole domain, including any extension;
  - the base flow is sub-slow;
  - every critical crossing lies inside the domain;
  - the outer margin of §4.5 is resolved and positive.
- **The Alfvén-speed profile.** The pair (B_b, ρ(r)) sets it, and with it where and how the shock forms. The laboratory varies it deliberately.

**AM2: balanced, closed or strong-field ambients (deferred; each needs its own equilibrium study and decision).**
- **Three cases:**
  - a split monopole about the CME axis with a supported current sheet in the solver's equatorial plane;
  - a closed-field dome made by an axial dipole buried below the base;
  - active-region field strengths.
- **A strong field cannot simply be a stronger radial field.**
  - A radial r⁻² field matching the 19.3 G of the active-region proxy at the base has v_A ≈ 2470 km/s at 30 R☉, against a 395 km/s wind. There is no superfast exit.
  - The proxy's 20 G (r/R☉)⁻³ term, taken as a purely radial field, is not solenoidal: ∇·B = −20 (r/R☉)⁻⁴ G per R☉. §8 uses it only to size the cost.
- **What a strong-field ambient needs:**
  - angular field components from a flux function;
  - a compatible steady flow, including induction (a radial wind across an imposed dipole generally changes the field);
  - its own residual gate.
- Background-field splitting (N3) is necessary for it, not sufficient.

### 4.4 Boundary data by flow regime

**The rule at each Runge–Kutta stage.**
- From the boundary state, form the seven characteristic speeds normal to the face and separate the incoming subspace from the outgoing one.
- Take the outgoing amplitudes from the interior and the incoming ones from the declared data.
- Handle coincident speeds with subspace tests that tolerate degeneracy. Examples: a parallel field, where the fast and Alfvén speeds coincide, or a = v_A.
- A ghost-cell convention alone does not establish the flux the boundary actually delivers; the tests measure that flux (V3). The framework is the standard MHD characteristic boundary analysis (for example Tarr et al. 2023).

**Counting.** With outward flow u at the base, the number of characteristics entering the domain rises by one each time u passes a normal slow, Alfvén or fast speed. When the flow slows or reverses, the count falls in the reverse order.
- **Distinct speeds:** 4 → 5 → 6 → 7. Four waves enter at first: entropy and the three forward waves. The backward slow, Alfvén and fast waves then follow in turn.
- **Radial field with v_A > a** (AM1, and DR1 at its start): the Alfvén and fast speeds coincide, giving 4 → 5 → 7.
- **Radial field with a > v_A:** the slow and Alfvén speeds coincide, giving 4 → 6 → 7.
- **Tilted base field**, which the floating tangential field allows during a drive: all four steps occur.
  - Example: a = 185 km/s and v_A = 506 km/s at 30° to the normal give slow, Alfvén and fast speeds of 157.3, 438.2 and 515.3 km/s.
  - At u = 480 km/s six characteristics enter.
- **Purely tangential field at rest:** five modes are neutral (entropy, both slow and both Alfvén).

At equality the neutral modes are recorded separately.

**Compatibility with a conducting base.** A reservoir projection and a perfectly conducting base can ask for different incoming amplitudes.
- **Linear example.** Take a transverse perturbation b = δB_t/√(μ₀ρ) at a sub-Alfvénic base with B_n > 0.
  - The wave w_out = δv_t + b travels toward the base; w_in = δv_t − b travels into the grid.
  - Zero tangential electric field gives δv_t = M_A b, so w_in/w_out = (M_A − 1)/(M_A + 1). At the quiet base (M_A = 0.0037) this is −0.99256.
  - Data from an undisturbed reservoir (w_in = 0) would instead reflect nothing and leave a tangential electric field.
  - Overriding the edge voltage would still hold the radial flux fixed, so a flux test (V3a) cannot tell the two apart. V3c can.
- **The base stays perfectly conducting** for AM0, AM1 and DR1.
- **Draft 4.0's rule is withdrawn.** It imposed the two conducting conditions and then took reservoir targets from a priority list: density, pressure, normal velocity, then the tangential field. The fourth review found three faults in it.
  - *Small tilt.* With six incoming modes (u = 250, a = 300 and v_A = 200 km/s) the list takes the normal velocity as soon as the field is tilted. A change d of the interior normal velocity then moves the face tangential field by −26 d at a tilt of 1° and by −260 d at 0.1°, without bound as the tilt vanishes.
  - *Transitions.* When a mode enters, the list adds a target and solves the other amplitudes again. In the review's sonic example the mass-flux response jumps from 0 to η, however close the speeds on the two sides.
  - *Solvability.* A count of ranks cannot tell whether the conducting conditions can be met. In a reversed flow at u = −250 km/s only the forward acoustic mode enters, and it carries no tangential field.
  - No frozen list repairs this. Which set is well conditioned depends on which of a and v_A is larger. For a > v_A the two tangential fields are sound and the normal velocity is not; for v_A > a the reverse holds (evidence of the fourth response).

**The base law (new in draft 5.0): the reservoir Riemann trace, corrected to a conducting wall.**
- **Variables.** At a linearization state the law uses perturbation variables in which the normal flux matrix A is symmetric: an entropy combination, the three velocity components, the two tangential field components in Alfvén-speed units, and δp/(ρa).
  - Their Euclidean norm is the linear wave-energy norm, and the eigenvectors of A are orthonormal in it.
- **Step 1: the reservoir Riemann trace.** Each characteristic takes its amplitude from the reservoir if it enters the grid, and from the interior if it leaves:

$$
\mathbf x_R=\mathbf x_{\rm int}+\Theta\,(\mathbf x_{\rm res}-\mathbf x_{\rm int}),\qquad \Theta=\theta(A).
$$

  - θ(λ) is 0 for a leaving mode and 1 for an entering one. It rises linearly across a frozen zero-speed band, 0 ≤ λ ≤ δ.
  - Θ is a matrix function of A. No individual eigenvector is selected, so coincident speeds need no special case.
- **Step 2: the conducting wall.** The two conducting conditions are the two tangential-field rows of the linearized flux: Pᵀ A x_f = 0, where P selects those two rows. They are met by the smallest change, in the energy norm, of the incoming amplitudes:

$$
\mathbf x_f=\mathbf x_R-\Theta A P\,\bigl(P^{\mathsf T}A\,\Theta\,A P\bigr)^{-1}P^{\mathsf T}A\,\mathbf x_R .
$$

- **Step 3: the nonlinear closure.** The linearization state is the face state itself, found by iteration from the previous stage's face state. The split is then the one of the face's own characteristic speeds.
  - During the iteration the residual of the linearization state is added to Pᵀ A x_R.
  - The returned state must satisfy the exact conditions v_n **B**_t − B_n **v**_t = 0 within a stated rounding bound, in a frozen maximum number of passes.
- **One face state.** One physical face state supplies the flux, both tangential electric-field components and the induction update.
  - The two components are E_φ, the edge voltage of constrained transport, and E_θ, which drives B_φ through the toroidal induction flux. A loop voltage alone constrains only E_φ.
- **What the law gives.** These are results of linear analysis and of four finite-amplitude examples, not of a solver run (evidence of the fourth response).
  - *Bounded response.* In the six-mode example the same interior change d moves the face tangential field by −0.012 d at 1° and by −0.0012 d at 0.1°, and not at all at exact alignment, for both field polarities. Over a scan of a/v_A from 0.2 to 5, tilts up to 60° and 0 < u < 2.5 c_f, the response to interior data is at most 1.41 and to reservoir data at most 1.00.
  - *Continuity.* Across every slow, Alfvén and fast transition, with deliberately incompatible reservoir and interior data, the one-sided fluxes differ in proportion to the distance from the transition: by at most 0.02 c_f per unit amplitude at a relative distance of 1%, and by a ten-thousandth of that at 10⁻⁶. With the band the face state is continuous as well. In the review's sonic example the mass-flux response is 0.995 η and 1.000 η on the two sides at 1%.
  - *Known limits.* At the quiet base a transverse wave is reflected with (M_A − 1)/(M_A + 1) = −0.99256, as in the linear example above. When all seven modes enter, the face state is the reservoir state.
  - *Count.* The reservoir supplies every incoming amplitude, and the correction changes two combinations of them. The number of independent reservoir conditions is therefore the number of incoming modes less two, as the counting rule requires.
  - *Finite amplitude.* In four examples, from a weak drive to a superfast reservoir and a tilted field, the iteration of step 3 converged in 3 to 27 passes with the exact residual at rounding level.
- **What changes physically.** Draft 4.0 held the base density and pressure fixed while the base was sub-slow, as AWSoM's ghost cells do. A compressive wave reaching the base along the radial field was then reflected with coefficient −1.
  - Under the new law it is absorbed: the reflected amplitude is zero.
  - Neither rule represents the transition region, which lies below the base and would return most of a compressive wave after a delay.
  - A fixed pressure cannot be kept through the sonic transition without the jump that the review found.
  - This is a modelling choice for the reviewers (DA-02). V3c measures the coefficients actually delivered.
- **Solvability.** The conducting conditions can be met only by incoming waves that carry tangential field.
  - The conditioning number is s = √λ_min(Pᵀ A Θ A P)/c_f. It is recorded at every face and stage and must exceed a limit frozen with the DP3 gates (proposed: 0.05).
  - Examples: 0.71 at the quiet base; 0.94 to 1.07 in the six-mode example, from a tilt of 30° to exact alignment; at least 0.073 over the scan above. The smallest value occurs at a tilt of 60° with a much larger than v_A and the flow almost at rest.
  - The exact residual of step 3 is a second, separate test. Rank and conditioning alone do not show that a solution exists.
- **Flow reversal.**
  - *Shallow reversal is supported.* While the forward Alfvén wave still enters, the law applies: s = 0.24 at u = −100 km/s with a = 300 and v_A = 200 km/s.
  - *Deep reversal is refused.* At u = −250 km/s the only incoming mode carries no tangential field, s = 0, and the conducting rows have no solution. The step is rejected. This is an expected refusal, tested in V3d.
- **Frozen failure behaviour.** Each of the following rejects the step; nothing is silently replaced:
  - the conditioning number below its limit, for example as B_n → 0 with the flow at rest, or in deep reversal;
  - the exact conducting residual above its bound, or no convergence in the frozen number of passes;
  - a jump between the reservoir and the interior larger than a frozen limit, beyond which the linearized trace is no longer a controlled approximation of the reservoir Riemann problem;
  - missing reservoir data.
- **Setup check.** The reservoir state must itself satisfy the conducting condition as a full vector equality, v_n **B**_t = B_n **v**_t in both components.
  - A tangential velocity that is only parallel to the field can have the wrong magnitude; draft 4.0 asked only for parallel vectors.
  - A record that violates the equality is refused at setup, not during a step.
- **Transitions are not halved away.** Each stage applies the law to its own boundary state.
  - A change of the incoming count between the stages of one step is accepted. It is logged with both stages' counts and the weights of any mode inside the band.
  - Draft 4.0 argued that a mode crossing zero speed changes the flux continuously, because its own contribution vanishes. That holds for the law above. It did not hold for the priority list, which solved the other amplitudes again.
  - Logging certifies nothing. V3d measures the one-sided fluxes on both sides of every transition.
- **Other drives.** A drive by a different electric field (DR4) needs its own declared energy and magnetic-flux history.

| Regime | Declared data |
|---|---|
| AM0, and the static dipole control of V5a | Analytic equilibrium ghost states at both radial boundaries, hydrostatic face balance and zero tangential electric field. Perturbations leave through a declared rule. Zero-speed (entropy) modes are handled explicitly. No outflow requirement |
| AM1 base, 0 < u < c_slow | The base law, with the analytic quiet state at the base face as the reservoir. With a quiet interior it returns the quiet state exactly: the trace equals the reservoir and the correction is zero. Four modes enter; the conducting conditions take two combinations of them and the reservoir the other two. A copied ghost value must not become an extra imposed value. Conditioning is tested at an exactly parallel field |
| DR1 ramp and decay | The base law, with one reservoir state per face as a function of time: density, pressure, normal velocity and tangential field, the tangential velocity following from the conducting equality (zero for a radial drive). The same law applies in every regime, from the sub-slow start (four modes) to a superfast reservoir (seven modes, the face equal to the reservoir) and back. While any wave still leaves through the base, the face velocity and the mass, momentum and energy fluxes are outcomes (§4.6). Declared: the tag of the inflow, the zero-speed band, the conditioning limit, the jump limit, the iteration limit and the refusal of deep reversal. Draft 4.0's targets by regime are withdrawn |
| Outer boundary of AM1 | All characteristics outgoing, with a resolved positive margin at every face and stage (§4.5) |

**Electric field and flux.**
- **Base.** For AM0, AM1 and DR1 both tangential electric components on the base are zero: E_φ on the base edges and E_θ in the toroidal induction flux. The base is line-tied and perfectly conducting.
  - Each base face's radial flux changes only through E_φ on its two edges, so it stays exactly fixed.
  - No toroidal flux crosses the base.
- **Emergence (DR4, deferred).** A prescribed voltage must be consistent with Faraday's law.
- **AWSoM comparison.** AWSoM's ghost-cell rules (`ModUserAwsom.f90`) copy the field-aligned velocity, reflect the other components, set the radial perturbation field to zero and let the tangential field float. Design A keeps the line-tied radial field and the floating tangential field. It differs in the compressive response: the base takes the reservoir's density and pressure only through the incoming characteristics, so it absorbs compressive waves where a fixed base pressure reflects them (above).

**Base-height sensitivity (V14).**
- **Three bases,** all faces of the same logarithmic mesh (1024 θ cells, 1093 radial cells from 1.05 to 30 R☉):
  - *lower:* 1.01206 R☉, 12 cells below the default and 8,388 km above the photosphere (1105 radial cells, +1.1%);
  - *default:* 1.05 R☉;
  - *upper:* 1.10281 R☉, 16 cells above the default (1077 radial cells).
- **Mesh.** The base moves to another existing face of the logarithmic mesh, by adding or removing cells at the bottom, so every other face is unchanged.
- **Ambient.** The anchored ambient (§4.3) is unchanged in the common region; V2f checks this before any driven run.
- **DR2** deposits its pressure at the same physical coordinates, above the highest base tested.
- **DR1** keeps its cap angles, time law, clock and tag. Its reservoir state is declared as dimensionless perturbations about each base's own local ambient (the density and pressure ratios, and the velocity in units of the local sound speed, as functions of time), so each base receives its own incoming data.
  - Draft 3.0 fixed the mass, momentum and energy fluxes per steradian. While the face is sub-slow that is three conditions where the reservoir has two independent ones.
  - The quiet fluxes per unit mass flux also differ between bases. At 1.05 R☉: wind 1.890 km/s, plasma momentum 14,146 km/s (total, including the magnetic pressure, −53,630 km/s), energy including gravity −114,849 km²/s². One 16-cell step higher, at 1.10281 R☉: 2.285 km/s, 11,187 (−50,253) km/s and −109,085 km²/s² (evidence of the third response). Twelve cells lower, at 1.01206 R☉: 1.638 km/s, 16,883 (−56,070) km/s and −119,342 km²/s².
- **The lower base** (planning numbers; evidence in `design-a-base-height-20261220`).
  - *Quiet state:* 2.01 MK, sound speed 214.7 km/s, Alfvén speed 488.9 km/s, wind 1.64 km/s, β = 0.23. At 1.05 R☉ these are 1.94 MK, 211.1, 506.1 and 1.89 km/s, and 0.21.
  - *Regime:* the flow is slower than every wave (u/a = 0.008), as at the default base. Four characteristics enter, and the same base law and tests apply. The transverse reflection coefficient is −0.99332, against −0.99256.
  - *Admission:* on the twelve added cells the pressure is positive, the flow stays sub-slow and there is no critical point. V2f still checks the common region before any driven run.
  - *Resolution and step:* 48 cells per pressure scale height at both bases. The fastest crossing of a base cell takes 4.04 s, against 4.09 s.
  - *What it is not:* the added shell holds the same manufactured wind, continued inward. It is hotter than the real atmosphere at that height, and it is not a model of the low corona.
  - *Why it is still informative:* the base stands in for the layers below it. Sound takes about 150 s from 1.05 R☉ down to a transition region at 2,500 km, and about 27 s from the lower base, through the manufactured wind; the real times are longer. V14 shows how much the driven result depends on that distance.
- **What is measured.** Total and excess mass, radial momentum and energy, at the base and through a common radius above the highest base tested, as functions of time. If an injection is to be matched, one compatible quantity (for example the excess mass through the common radius) is chosen and frozen beforehand; the others are reported as outcomes.
- **Status.** V14 stays DIAGNOSTIC. Because the injection radius moves, the DR1 comparison is a model sensitivity, not an equivalence. DR2 is the cleaner control.

**Level 1, threads (deferred).** Each base cell is joined by a 1-D field-line thread to the chromosphere. The thread carries heat conduction, radiative cooling and heating, and supplies the base pressure and temperature, as in AWSoM-R (Sokolov et al. 2021; §6). In 2.5D this is only one thread per base cell, about 1024. It requires the thermodynamics of v3 B3 item 4 and is proposed separately (DA-02).

### 4.5 Outer boundary at 30 R☉

- **Superfast outflow.** Every characteristic leaves the domain.
- **The admission test uses the normal fast speed** from the full directional eigenvalue of the evolving state. For a radial field this is max(a, v_A).
  - In the quiet ambient of §8 the margin is only +7 km/s at 20 R☉ (wind 387.5 against 380.5 km/s) and +139 km/s at 30 R☉.
  - Draft 1.0 wrongly concluded that a boundary at 20 R☉ would be sub-fast: it compared the wind with the maximum fast speed over directions, 423 km/s.
  - 30 R☉ is kept, for margin and to keep the hand-off away from the boundary.
- **Every face and stage.** The margin is checked there, and the worst location and time are kept.
- **If inflow persists,** the supported interval ends there: halving the time step cannot repair a sub-fast exterior.
- **Extension runs.** A run with a larger outer domain tests the boundary's influence (v3 §8).
  - The extension appends radial faces at the same logarithmic ratio q. Every original face is kept bit for bit, and the outer radius becomes r_b q^N.
  - The ambient is the same anchored input file (§4.3).
  - Before any driven run, the quiet states of the two domains are compared on the common cells (V2f).
  - Their accepted time sequences are matched, or the difference is reported separately.
- **The active-region case has no demonstrated superfast exit** (§4.3, AM2).
- **The hand-off radius** (≤ 20 R☉) is a separate, interior choice.

### 4.6 Eruption drivers

Every driver is symmetric about the CME axis.
- **Quiet state first.** Every driver is applied to a quiet state that is stored separately from the initial state (N11).
- **Frozen record.** Before any output, each driver's record is frozen: energy or flux history, support and width, time law, end time, tag, output cadence and the named rays of §4.8.

| ID | Driver | Purpose | Notes |
|---|---|---|---|
| DR2 (first) | Thermal over-pressure δp added to the quiet state at t = 0 as a smooth, resolved bump in (r, θ). A θ-independent shell version is used for V8b | Simplest blast-type driver | No magnetic driver. There is no material edge; the tracer marks none. The injected energy ∫δp dV/(γ−1) is recorded |
| DR1 | Finite inflow of tagged material through the base over a cap of half-angle 25–45°, with the smooth time envelope of v3 §9.4. A θ-independent version is used for V8a | Continuity with stage B; separates a prescribed ejection from the emergent shock | Its ramp starts from the sub-slow base and passes through the characteristic changes of §4.4 under one continuous law. It is specified as the history of one reservoir state (density, pressure and normal velocity; the tangential field is zero for the radial drive), not as a prescribed face velocity: while a wave still leaves through the base, the face speed and mass flux are outcomes. Planning estimates from the exact gas-dynamic Riemann problem: a reservoir at rest at the ambient temperature gives a face speed of about 45 km/s at twice the ambient pressure, 70 km/s at three times and 144 km/s at ten times, and never more than three quarters of its sound speed (158 km/s). The reservoir therefore carries the parent's velocity law. With that law the reservoir is superfast, and the face equals the reservoir, once the envelope exceeds 0.29 (404 km/s). Boundary work is recorded separately from the initial perturbation |
| DR3 | Force-free spheromak (Rosenbluth & Bussac 1979) on the CME axis | Magnetic driver with internal field and a sheath | Specified as **total** fields inside and outside, plus the perturbation the solver adds. A matched static solution in a uniform exterior field is verified first (V8c). The velocity pulse comes after, as a separate row (V8d); its energy is recorded as a driven experiment |
| DR4 | Emergence of DR3's field through the base by a prescribed voltage | Driver that adds flux through the boundary | Deferred; the voltage must satisfy Faraday's law |

**Why the DR3 specification must be total.** Superposing an internally force-free sphere on a background can introduce a force J_rope × B_ambient and a stress at the interface. A correct field at isolated interior points cannot establish force balance across the boundary.

**The local spheromak routine.** `EEE_ModMc18.f90` (with image dipoles after Lin 2006 and a uniform-field subtraction after Borovikov et al. 2018) serves only as a diagnostic of interior point values. Read in isolation, three of its properties matter:
- its interior field has zero normal component on the sphere, while its exterior dipole has −b·r̂ there;
- adding a uniform field on both sides leaves that jump in place;
- its centre branch divides by the distance from the centre when called exactly there.

These remarks concern reuse of the point routine, not BATS-R-US runs.

Two drivers are not usable:
- **Gibson–Low 1998.** As implemented in `EEE_ModGL98.f90`, the field at the centre of the configuration, and so the spheromak axis, is horizontal: perpendicular to the direction from the positive to the negative spot. The configuration is therefore not symmetric about the radial axis. A radially oriented variant would need its equilibrium checked first.
- **Titov–Démoulin 1999.** It is not axisymmetric about the radial axis and is excluded.

### 4.7 Offline shock record and continuation

1. **Primary product.**
   - The axial crossing of 20 R☉ is primary. The 10 R☉ crossing, from the same trajectory, is a sensitivity case. Other named rays are frozen in advance.
   - If the axis fails the admission of §4.8, the axial product is marked unavailable and valid flank results are kept. A more favourable ray is never substituted.
   - The crossing is reported as a bracket, and interpolation is only within one continuously identified track.
2. **Contents.** The schema is versioned, and every quantity carries its SI unit.
   - Run-level fields:
     - the schema version;
     - physical clock and epoch;
     - the inertial triad, its handedness and the angle convention;
     - source, configuration and input-file hashes.
   - For each output cut and each sample on the surface:
     - the actual cut time, not the nominal one;
     - the angular or parametric coordinate, and the surface position (r_s, θ) in the solver frame;
     - the outward normal and the normal speed;
     - the signed field;
     - both reconstructed states and the jump residuals;
     - the branch classification of §4.8 and the state labels;
     - the track identifier and its lineage through splits and merges;
     - uncertainties;
     - a coverage mask and, where a sample is missing, the reason for its absence.
   - For a radial graph r = r_s(θ, t) the normal speed is V_n = (∂_t r_s)/√(1 + (∂_θ r_s / r_s)²). On a flank, radial and normal speeds differ.
   - Missing, split and merged patches are kept. A legitimate missing patch is data, not file corruption.
3. **Consumer.** Either a separate shape-preserving reader, decided later, or an explicitly lossy fit to the provider's sphere or cap with a data-driven radius history.
   - The fit declares:
     - its objective and angular weights;
     - the mapping into the Parker ambient and the field polarity;
     - the admissible jumps;
     - the wind and drag law, for example Vršnak et al. (2013), with parameter bounds;
     - the treatment of an unidentifiable drag coefficient.
   - Missing sectors are never bridged by artificial connections.
4. **Two separate tests.**
   - **V13a, the record.** An independent offline reader checks the writer.
     - Its format checks can run on synthetic records before any physics qualification. The physical support of an actual record's content is marked separately, track by track.
     - A valid rotated triad must round-trip, with the physical vectors transformed accordingly.
     - Non-orthogonal or left-handed triads, inconsistent metadata, invalid units and any forbidden interpolation are refused.
     - A legitimate missing patch is preserved.
   - **V13b, the continuation.** It runs only on eligible tracks, those with an admitted fast branch over the fit interval.
     - A fit through 10 R☉ may not exist on the axis (the 10 R☉ example of §4.8). It is then unavailable, not replaced.
     - The fit, its reliability budget and a stop radius beyond 20 R☉ are frozen before fitting.
     - No later sample may enter a centred speed estimate or smoothing at the fit endpoint. Changing the withheld cuts must leave the fitted parameters and the predictions unchanged.
     - The prediction for 10–20 R☉, and beyond on a run that continues far enough, is compared with the withheld MHD history, with an outer-domain check.
     - "Connection" is a test on prescribed synthetic rays or field lines inside this domain, with a stated angular and timing error. No Earth connection is established here.
     - Jumps in the field and plasma states at the switch are reported.
   - The extraction tolerances of V9 alone cannot certify an extrapolation.

The first deliverable is the offline record and its independent audit (V13a). It is releasable on its own: an unavailable or failed continuation leaves the audited record usable within its measured support. SEP ingestion, particle transport and event attribution stay behind their own decisions.

### 4.8 When and where a fast shock forms

**Radial tests cannot decide the branch.** With radial flow and B_r ∝ r⁻², the magnetic force vanishes and induction preserves the field. A θ-independent driver therefore gives the same gas-dynamic trajectory for any field strength. V8a and V8b check radial dynamics only.

**Admission as a fast shock** follows v3 §13 in the local normal frame, with u_i = V_s − v_i·n. Every one of these must hold:
- u₁ > c_f1 and c_f2 > u₂ > \|v_An,2\|;
- 1 < ρ₂/ρ₁ < 4 and a positive entropy jump;
- the full moving-frame jump [F_n − V_s U] = 0, including transverse momentum and induction;
- continuity of B_n;
- both independent side fits of v3 §13.

Each inequality must hold with a resolved positive margin, with speed and side-fit uncertainties carried through its sign. Equality, switch-on limits and unresolved states are separate outcomes.

**Admission by speed or radius alone is wrong.** Take a parallel gas-dynamic jump at V_s = 1500 km/s in the quiet costing state of §8 (1.5 MK, γ = 5/3; speeds in km/s):

| Radius | u₁ | c_f1 | M_A1² | ρ₂/ρ₁ | u₂ | \|v_An,2\| | c_f2 | Result |
|---|---:|---:|---:|---:|---:|---:|---:|---|
| 10 R☉ | 1151.6 | 721.6 | 2.55 | 3.71 | 310.3 | 374.5 | 666.6 | Superfast inflow, but u₂ < \|v_An,2\|: not a fast shock |
| 20 R☉ | 1112.5 | 380.5 | 8.55 | 3.69 | 301.3 | 198.0 | 645.5 | All orderings hold |

On this branch the condition is M_A1² > ρ₂/ρ₁.

**Where a parallel jump can be fast.** For γ = 5/3 the gas-dynamic compression is X = 4u₁²/(u₁² + 3a²). The condition M_A1² > X, together with u₁ > a, gives V_s > v_r + √max(a², 4v_A² − 3a²).
- In the anchored AM1 ambient (§4.3) the threshold is about 1,096, 1,369, 1,758, 2,275 and 2,433 km/s at 1.2, 1.5, 2, 3 and 5 R☉, then 1,762 km/s at 10 R☉ and 1,104 km/s at 20 R☉.
- A front at a constant 1500 km/s is therefore on the fast branch only below 1.66 R☉ and above 12.80 R☉ (evidence of the third response).
- The positive control (V12a) is built from these thresholds, not from a speed alone.

**On the axis.**
- A regular axisymmetric field has no transverse component on the axis. An exactly axial solution therefore cannot carry the finite transverse field of a switch-on shock at that point.
- In the switch-on regime the nose may hold intermediate or other non-fast jumps. Such jumps have been found ahead of CMEs in two-dimensional MHD simulations (Steinolfson & Hundhausen 1990), and in field-aligned flow around a conducting sphere (De Sterck & Poedts 2000).
- Off-axis patches can differ, and the first angular cell averages over a cap.
- Such fronts are reported by branch and never relabelled as fast shocks.

**Positions recorded separately:**
- the pressure front;
- the material edge (DR1 only; DR2 has none);
- the admitted fast-shock patch.

A contact is never inferred from a pressure maximum.

**What is timed.** A genuine fast patch can exist before it is wide enough to qualify: three cells of the 512-cell mesh span 1.055°, or 19.2 Mm at 1.5 R☉. Three onset quantities are therefore reported separately:
1. the first resolved fast branch on each named ray, including the axis;
2. the first persistent patch of the prescribed width. This is the primary definition and stays fixed: at least three cells of the 512-cell mesh, with the same angular width on every refinement;
3. the axial limit, from regular even fits to shrinking caps about the axis. It is never inferred from the first cell alone.

Narrower, short-lived or poorly fitted candidates are kept and marked as such. First anywhere, first on the axis and first on each named ray are reported separately.

**Coverage and absence.**
- Missing coverage, an ambiguous branch or an unresolved earlier candidate cannot establish that no shock was present.
- For first anywhere, an unexamined sector leaves only an upper bound.
- If a track has no admissible point at the previous cut, no height is made up from speed times cadence.
- If the first usable output already holds a shock, only an upper bound on the onset time is reported.
- Missing side fits leave onset unresolved.
- A resolved absence through the end of the run is a result.

**Brackets and their width (DA-13).**
- **The bracket** runs from the last accepted step at which a qualifying patch was certainly absent to the first at which it was certainly present and then persisted for 20 s. "Certainly" refers to the two bounds on the angular width (below). Its time, height and angular support are recorded, each expanded by its uncertainty.
- **On a flank,** height comes from the measured radial track, and the jump conditions use the normal speed.
- **One bracket per variant.** A bracket is formed for each mesh, angular phase, time step, output cadence and domain. The brackets must be compatible for the same track and angular region.
- **Width limits.** Both limits apply to the outer envelope, from the earliest lower bound to the latest upper bound: at most 60 s and at most 0.05 R☉ (34.8 Mm). An intersection alone could hide a large spread.
- **Where the limits come from.** They are proposed engineering budgets, not results of any observation of shock formation (DA-13).
  - 60 s is a fifth of the five-minute SEP timing bin proposed in `srcSEP/validation/physics/BASTILLE_CORONAL_ONSET_PROPOSAL.md`. A later SEP study must still carry the front uncertainty through particle release and transport.
  - 0.05 R☉ is a third of the 0.15 R☉ gap between the base and the lowest planning height, 1.2 R☉.
  - Above 580 km/s the radial limit is the tighter one; at 1500 km/s it allows 23 s.
- **Bracket endpoints are localized to accepted steps.** In every variant the admission test of this section is evaluated after each accepted step, during the formation window, on the named rays and on the angular support of each candidate found by a pressure-jump detector. A bracket then spans the accepted step in which the first qualifying patch appeared.
  - In the cost model of §8, with the front near 1.5 R☉, an accepted step is 0.31–0.52 s at 512 θ cells, 0.16–0.26 s at 1024 and 0.08–0.13 s at 2048.
  - Two step-localized variants of an exact calculation differ by at most two steps: at most 1.03 s at 512 cells, which is 1,549 km at 1500 km/s and 2,581 km at 2500 km/s, against 34,785 km.
  - The per-step cost of this evaluation is measured in the DP4a pilot (V11).
- **Draft 3.0's cadence could reject an exact onset.** With archive cuts alone, an exact onset at 7.3 s gives [0, 10] for cuts every 10 s, [5, 15] for cuts shifted by 5 s, and [5, 10] and [2.5, 7.5] for the 5 s repeat and its shift.
  - The envelope is 15 s: 22,500 km at 1500 km/s and 37,500 km at 2500 km/s.
  - Even with zero error, cuts every 10 s and 5 s admit no front faster than 2,319 km/s; cuts every 5 s and 2.5 s, none faster than 4,638 km/s.
- **The archive cadence is an independent variation.** Full tracking cuts with jump fits are written every 10 s and every 5 s, each also shifted by half its interval. Each is a separate variant with its own step-localized bracket.
  - The cadence is set from the pre-run 1-D reference speed (V12a) so that the radial limit holds at that speed, and it is frozen before DP4.
  - The solver lands exactly on each cut time and records it. A change of cadence therefore also changes the step sequence; that is part of the compared variation.
- **No phase is selected.** Every variant's bracket enters the envelope. The best phase is never chosen, and brackets are never intersected.
- **Persistence** stays 20 s of physical time, evaluated from the step diagnostics and confirmed at the archive cuts.
- **Feasibility.** On the 512-cell mesh 0.05 R☉ is about 5 radial cells at 1.5 R☉. If numerical dissipation on the coarse mesh delays detection beyond the envelope, onset is reported as unresolved at the declared widths and the row fails. A slowly growing patch can exceed the envelope on the coarse mesh through its angular bracket alone (below), with the same consequence. No limit is relaxed afterwards.

**How the angular width of a patch is measured.** Draft 4.0 fixed the qualifying width but not how a width is measured. One estimator it allowed counts the cells whose centres qualify and sums their full widths.
- **That estimator fails.** Take a patch whose full width grows at 0.005°/s and whose centre lies an eighth of a coarse cell from a cell centre. Its true onset, at a width of three coarse cells, is at 210.9 s.
  - Counting centres reports 158.2 s on the 512-cell mesh, and 193.4 s on a mesh displaced by half a cell.
  - The two differ by 35.2 s. At 1500 km/s that is 52,734 km, against the limit of 34,785 km, with no error in the front position (review 4; evidence of the fourth response).
- **Samples and margins.** Each angular sample of a tracked front carries the margin that controls its admission: the smallest margin of the admission inequalities of this section, each less its uncertainty. A sample is admissible, inadmissible or unresolved (masked).
- **Each edge is bracketed.** An edge of a patch lies between the last admissible sample and the adjacent resolved inadmissible sample.
  - The width therefore has a lower bound, the distance between the outermost admissible samples, and an upper bound, the distance between the two adjacent inadmissible samples.
- **Two crossing times.** The earliest possible onset is when the upper bound first reaches the qualifying width. The first certain onset is when the lower bound does. Persistence and the outer envelope are then applied as before.
  - In the example every such bracket contains the true time, on 512, 1024 and 2048 cells and for both mesh phases.
  - Without interpolation a bracket is two cells divided by the growth rate wide: 141 s, 70 s and 35 s on the three meshes at 0.005°/s, and 7.0 s, 3.5 s and 1.8 s at 0.1°/s.
  - On 512 cells such a bracket fits within 60 s only for a patch that grows faster than 0.012°/s.
- **Interpolation is restricted.** An edge may be interpolated only where the margin is continuous and resolved on a single tracked patch, and only with an error estimate that has been checked. The estimate then widens the edge on both sides. Gaps are not bridged, and separate branches are not combined.
  - With a model margin that is quadratic in angle, linear interpolation with a three-point error estimate narrows the brackets of the example to at most 20 s on 512 cells, 4.4 s on 1024 and 1.5 s on 2048. They still contain the true time.
  - That estimate is exact for the model margin. A real margin needs its estimate checked in V9d.
- **A masked edge censors.** If the samples beside an edge are masked, the upper bound extends to the next resolved inadmissible sample. The earliest possible onset then moves earlier (in the example, from 123 s to 18 s with three masked samples) and only the first certain onset is established.
  - A missing earlier interval can likewise enlarge or censor a bracket, even when every accepted step was sampled.
- **The shifted angular mesh keeps both polar faces.** It is a uniform mesh with n + k cells. Its cell centres at angle θ are displaced by the fractional part of kθ/180° of a cell.
  - k is the smallest value that displaces the centres at the frozen named angle by between a quarter and three quarters of a cell: k = 3 at 15°, k = 2 at 25–35° and k = 1 at 45–60°.
  - Within a few degrees of the axis no small k does this (k = 45 at 1°). There the pole fixes the mesh phase, and the refinement levels supply the variation.
  - The displacement realized at each scored patch is recorded.
- The limits of 60 s, 0.05 R☉ and 20 s are unchanged.

**Controls.**
- The formation test (V12b) needs an independently controlled positive case (V12a). A scientific run with complete evidence of no fast shock is informative, but it cannot qualify the extraction of an onset.
- The positive case and the DR2 parameters are chosen from the 1-D reference and frozen before the first 2-D pilot output of DP4a. Earlier stage A and DP3 output has its own gates. The positive case lies above the parallel fast-branch threshold with resolved margin over its scoring interval. Its archived reference holds the margins, the angular support and a measured pre-onset track. Censored heights and breaks in eligibility are recorded.
- DR2 has no material contact. Contact radius, sheath thickness and contact-bounded sheath inventory are therefore not applicable to it, and a separate resolved DR1 case supplies them.

**Propagation** is then scored with the v3 §16 limits (V12c).

## 5. Numerical extensions

What stage A provides, and what it does not, is stated in §3. "Size" is relative effort: S small, M medium, L large.

| ID | Addition | Source | Why design A needs it | Size |
|---|---|---|---|---|
| N1 | Point-mass gravity with well-balanced equilibrium subtraction against the quiet state | v3 §8 (stage B); static control of v3 B3 item 1 | AM0/AM1 at 1.05 R☉; an undisturbed quiet state stays exactly steady | S (reused once qualified in stage B) |
| N2 | Prescribed source Q(r) | v3 §8 (stage B) | AM1 | S (reused) |
| N3 | Background-field splitting B = B₀ + B₁ for a time-independent, curl-free B₀; energy variable E₁ = p/(γ−1) + ρv²/2 + B₁²/2μ₀ (energy statement below) | Tanaka (1994); Powell et al. (1999); BATS-R-US `ModB0` | At the base, β ≈ 0.16 for the quiet ambient but ≈ 1.7 × 10⁻³ for the active-region proxy; there, pressure recovered from total energy loses about three digits. Necessary for AM2 strong-field ambients, not sufficient | L |
| N4 | Shock-flagged hybrid fluxes with a frozen flag (below) | Mignone et al. (2012), Appendix B | Robustness at strong low-β shocks; HLL also suppresses the carbuncle at the CME nose, which lies along a radial grid line | M |
| N5 | Local first-order flux correction with edge voltages (FOFC; algorithm below) | Lemaster & Stone (2009); AthenaK (Stone et al. 2024) | Replaces global step rejection for isolated cells | M |
| N6 | Pressure equation away from shocks | BATS-R-US `ModConservative` | Off. It needs a separately reviewed switch, an accumulated energy-error budget and tests through the switch | — |
| N7 | Part-steady updating (optional; specification below) | BATS-R-US `ModPartSteady` | Modelled 3.9–6.1× (§8), not demonstrated. Exact with N1 and N11 | S–M |
| N8 | Radial multirate stepping | Idea from BATS-R-US `ModLocalTimeStep`; Balsara (2001) for electric-field correction under subcycling | **Deferred** until the measured serial cost justifies it (DP5) | L |
| N9 | Boundary data by flow regime (§§4.4–4.5) | v3 §8, B3 item 3; Tarr et al. (2023); AWSoM boundary rules | Design A domain | M |
| N10 | Offline shock record writer (§4.7) | Stage B tracker | Case 2 | M |
| N11 | Quiet state separate from the initial state; one shared face mass flux for continuity and tags (specification below) | v3 §8 two-run pulse test; v3 §9.4 | Without it, subtraction holds an initial perturbation still and changes tagged fractions (§3) | M; minimal generic version in DP1a |
| N12 | Formation and branch classifier (§4.8) | v3 §13 tracker and fast-shock admission | Decides whether a front is a fast shock, and when it formed | M |

**N3: energy.** Take a static B₀ with ∇·B₀ = 0 and ∇×B₀ = 0, with ℰ = −v × (B₀ + B₁), Φ = −GM☉/r and the full ideal-MHD energy flux F_E. Then the conservative form is

$$
\partial_t(E_1+\rho\Phi)+\nabla\cdot
\left(\mathbf F_E+\rho\Phi\mathbf v-
\frac{\mathcal E\times\mathbf B_0}{\mu_0}\right)=Q .
$$

- **Derivation.** Subtract ∂_t(B₀·B₁)/μ₀ from the full energy equation, using Faraday's law and B₀·∇×ℰ = ∇·(ℰ × B₀) for a curl-free B₀. The background self-energy is constant.
- **Gravity.** The stored energy is the combined E₁ + ρΦ. The potential enters once, through the face mass flux (N11).
- **Momentum.** The momentum flux and the spherical stresses subtract the static background stress by the same convention.
- **Each face.** The implementation record states how one face B₀, one normal total flux, the Riemann flux in its frame and the edge electric field combine.
- **Discrete audit and bound.** Continuum cancellation does not ensure discrete cancellation. A discrete cancellation that is exact cannot show an order.
  - For a static curl-free B₀, Faraday's law gives ∂_t(B₀·B₁)/μ₀ = −∇·(ℰ × B₀)/μ₀. Three quantities are formed for cell i over accepted step n:
    - ΔC_i^n, the change of the cell integral of B₀·B₁/μ₀ implied by the magnetic update, from the solver's own cell-centred B₁ and a declared cell moment of B₀ (by default a frozen quadrature: four-point Gauss–Legendre in each direction, its error shown by doubling);
    - H_i^n, the outward transfer of (ℰ × B₀)/μ₀ rebuilt from the constrained-transport edge voltages and a declared face moment of B₀, with the accepted Runge–Kutta weights;
    - A_i^n, the same transfer as the energy update actually applied it.
  - **Identity stencils.** Where ΔC + H vanishes algebraically it is an exact identity, and no order is computed.
    - It does on a slab with uniform B₀, for arbitrary edge voltages in two dimensions, when a face's transfer is the mean of its two edge voltages. A test with random voltages left 3 × 10⁻¹⁶ of the largest transfer.
    - It does on a shell with radial B₀ if the face moment is the cell's own mean of r⁻², and not otherwise. The trapezoid and midpoint moments leave η = 2.4 × 10⁻⁴ and 1.2 × 10⁻⁵ at 256 θ cells, falling with order 2.0 (evidence of the fourth response).
    - The check is local: |ΔC_i^n + H_i^n| within a rounding bound formed from that cell's own operands, in every cell and step.
    - The transfer H is also compared with one calculated independently from the analytic wave. Identical wrong voltages on both sides cancel in the identity.
  - **Truncation stencils.** The ratio η = Σ|r|/Σ|H| ≤ 10⁻³ at 1024 θ cells, falling with order ≥ 1.8, is kept only for a residual whose leading error is shown to be nonzero before launch. That is r = A − H where the applied transfer is not built from the edge voltages, or r = ΔC + H where the two moments of B₀ are not compatible.
    - The pre-run record names the configuration. Proposed: a smooth fast wave oblique to the mesh on the slab, and a θ-dependent fast pulse on the dipole B₀ of V5a.
    - It derives the leading term, predicts its size, and states how the applied energy flux is compared with the edge voltage.
    - The denominator must exceed 10⁶ times the rounding bound of the residual sum (operand magnitudes times the unit roundoff).
    - If the implementation makes both residuals vanish algebraically, the truncation part is not applicable. That choice is recorded before any DP6 output.
  - The implementation record derives the discrete forms of ΔC, H and A, and classifies each test stencil as identity or truncation, before any DP6 output.
  - **Earlier drafts.** Draft 3.0 wrote the residual as a difference. Draft 4.0 corrected the sign but scored a compressive wave on a slab, where the residual is an identity: with a transfer of 4 per strip the ratio is zero at 512, 1024 and 2048 cells, and no slope exists.
  - **Zero exchange.** In a shear Alfvén wave along a uniform B₀, both B₀·B₁ and the divergence of ℰ × B₀ vanish, so H = 0 and the ratio is undefined. That case is an absolute check: Σ|r| within a stated rounding bound.
  - **Fault control.** One shared face transfer reversed in one cell's H, at one step, must be detected in that cell and step.
    - In a sum it is not. Over N cells, rows and steps it changes η by 1.9 × 10⁻⁶, 4.8 × 10⁻⁷ and 1.2 × 10⁻⁷ at N = 512, 1024 and 2048, far below 10⁻³.
    - Locally the residual equals the cell's whole operand.
  - **Wave speed and amplitude.** V5b stays a separate requirement, for the same reason as the independent transfer.
  - The signed global residual Σ r is reported as a diagnostic.
  - At the V5c jump the residual is reported (DIAGNOSTIC).

**N3: contract changes.**
- The face solver receives B₀ at the face.
- Wave speeds use the full field.
- Fluxes carry the B₀–B₁ cross terms.
- Edge voltages use −v × (B₀ + B₁).

The registered face solvers (the owner's requirement that the Riemann solver is not hard-wired) keep their interface. The split field is supplied through the face state.

**N4: the flag.** The definition is that of Mignone et al. (2012), Appendix B, Eq. B1; any departure is stated.
- **Pressure jump.** Use the thermal pressure. Sum |p_{i+1} − p_{i−1}| / min(p_{i+1}, p_{i−1}) over the two mesh directions. A zone is flagged when the sum is strictly above 5 **and** ∇·v < 0, with ∇·v computed with the spherical metric.
- **Poles.** Across the axis ρ, p, v_r and B_r are even, and v_θ, B_θ, v_φ and B_φ are odd (regularity). The θ term of the pressure sum in the first cell therefore uses the mirrored neighbour, and ∇·v uses the regular axis limit.
- **Radial boundaries.** The flag uses the ghost states that N9 produces at that stage. Before N9 exists (DP2), N4 and N5 are tested with fixed slab or prescribed boundary states, and the boundary-adjacent cases are repeated with N9 in DP3.
- **Faces.** A face's treatment is set by the union of the flags of the cells that touch it. Flagged faces use HLL; neighbouring cells use minmod slopes.
- **Uniqueness.** There is one flux per face, shared by both cells, and one constrained-transport voltage per edge, shared by all its faces.

**N5: the algorithm, at each stage.**
1. Form the tentative solution.
2. Flag inadmissible cells: non-positive density, or non-positive thermal pressure computed with the corrected field.
3. Recompute each affected face once with a first-order diffusive flux. Rebuild the dependent edge voltages, then rebuild the candidate from the unmodified stage input.
4. Recheck the impacted neighbours, the tags, the ledger and the magnetic flux.
5. Enlarge the corrected set monotonically, up to a frozen limit.
6. If it still fails, reject the whole step atomically and retry under the existing halving limit.

Nothing is floored, and no partial update is committed. Corrected cells are counted and reported.

**N7: part-steady updating.**
- **Active set.** Seed it with:
  - the changed cells;
  - the boundary and source inputs at both stage times;
  - any changing magnetic faces.

  Then expand it over the full reconstruction, face, edge, limiter and correction dependencies.
- **Time step.** The global CFL bound includes skipped cells.
- **Fault control.** A completely quiet grid with a changing base is a mandatory control.
- **Optional.** It is qualified against the full update.

**N8: specification, when proposed.**
- stage-time interpolation;
- replacement of the coarse integrated flux by the fine one;
- edge-voltage synchronization and divergence preservation;
- global rollback;
- restart at synchronization points.

The single-rate path stays available for all qualification.

**N11: the quiet reference.** This specification was in the first response; it is normative here. A minimal generic version is phase DP1a (§9).
- **Interface.** The problem supplies a quiet state with its own source and boundary callbacks: cell integrals, face magnetic fluxes and the toroidal flux.
  - The reference operator K_q is evaluated from it once, with those callbacks. It includes the magnetic face rates and the edge voltages.
  - The initial state is U₀ = U_q + δU in conserved variables, with a divergence-free δB on the faces.
- **Restart.** K_q is rebuilt from the quiet identity, never from the checkpoint's disturbed state.
  - The stage A restore already rebuilds its stored operator from the run's identity at the start time (`MeridianSolver::Restore`).
  - The restart identity includes the quiet state, the driver, heating, gravity with its potential moment, the stored-energy convention and the boundary definitions.
- **Ledgers.** Two are kept, an effective one and a raw one (below). Each keeps separate terms for the initial perturbation, boundary work and sources, and books each part of an update exactly once.
- **One subtraction, at the faces.** The rate of every conserved quantity is formed from face and edge differences: the live numerical flux minus its quiet counterpart, plus a reference flux for mass and tags only. This replaces the cellwise subtraction of a stored rate that the stage A `Combine` performs. The two are never added together.
- **Mass and tags.** Continuity and passive transport share one effective face mass flux, F_eff = F_num − F_num,q + F_ref: the numerical flux, minus its quiet counterpart, plus a reference flux.
  - **F_ref** is a reference face mass flux with zero discrete divergence in every cell, supplied by the problem.
    - For AM1 it is the exact steady face integral: Ṁ ΔΩ/4π on radial faces and zero on conical faces.
    - For AM0 it is zero.
  - **Mass is updated from the divergence of F_eff only.**
    - Because F_ref has zero divergence, this equals one cellwise subtraction of the quiet mass rate. Adding that cellwise subtraction as well would remove the quiet rate twice.
    - Example: raw face fluxes 5 and 4.8 (net 0.2), quiet 3.1 and 3.0 (net 0.1), reference 3 and 3. The correct effective net is 0.1; a second subtraction gives 0.
  - **Tag flux.** On every face, each tag's flux is the upwind fraction, chosen by the sign of F_eff, times F_eff. This includes boundary faces and faces changed by N4 or N5.
  - **No tag subtraction.** Tags are never subtracted.
  - **Parcel accounting.** The total injected parcel and the excess over the ambient remain separate quantities (v3 §9.4).
  - **No F_ref, no tags.** A problem that supplies no F_ref cannot run tags with subtraction: the run is refused.
- **Momentum, energy and field.**
  - The face flux is F_num − F_num,q and the edge voltage ℰ − ℰ_q, so the magnetic update stays a discrete curl and keeps the divergence.
  - Geometric sources use S(U) − S(U_q), with S(U_q) stored.
  - The prescribed heating Q(r) of N2 is the same in both states and cancels exactly. A heating law that depends on the state would need its own difference term.
- **Energy variable and gravity.**
  - **The stored energy is the parent's combined energy,** ℰ = E + ρΦ: gas, kinetic, magnetic and potential (v3 §§4–5; A2 items 3 and 5). Stage A has no gravity; its stored energy is E, and its recovery subtracts no potential term.
  - **One potential moment.** Φ_i is the exact volume mean of −GM☉/r over the cell, and Φ_f the exact area mean over the face.
    - The same two numbers serve initialization, recovery (E_i = ℰ_i − M_i Φ_i), the face flux and restart.
    - The audit recomputes them from their closed forms.
  - **Unsubtracted run.** Each face adds Φ_f times the numerical mass flux to the fluid and magnetic energy flux F_E, once, with the physical heating (A2 item 5). No gravitational work source is applied.
  - **Subtracted run.** The outward face flux is F_E − F_E,q + Φ_f (F_num − F_num,q), integrated once. F_E excludes potential energy.
  - **The work is a check, not an update.** W_i(F) = −Σ_f F_f (Φ_f − Φ_i), with F_f the outward integrated flux of face f of cell i.
    - Because Φ_i ΔM_i + W_i(F) is minus the sum of Φ_f F_f over the cell's faces, the recovered E_i must change by −Σ_f (F_E − F_E,q) + W_i(F_eff) − W_i(F_ref), within a stated rounding bound.
    - In a 40-cell column with time-varying fluxes the two forms agreed to 3 × 10⁻¹⁵ (evidence of the fourth response).
  - **Draft 4.0 applied the work as a source and did not name the stored energy.** Read with the parent's combined variable, that counts gravity twice.
    - Example (review 4): mass rates of 5 and 4.8 kg/s, quiet rates of 3.1 and 3, reference rates of 3 and 3, and potentials of −6, −5 and −4 J/kg at the left face, the cell and the right face, for one second.
    - The faces carry −4.2 J of potential energy: −0.5 J is Φ_i ΔM_i and −3.7 J is the work. Applying the work as well gives −7.9 J.
  - The momentum source uses ρ − ρ_q with the cell's potential gradient.
  - **The convention is recorded.** Which energy is stored, and the potential moment, are written in the archive schema and in the restart identity.
- **The quiet counterpart uses the live face's stencil.** Where the face solver falls back from HLLD to HLL, N4 selects HLL or minmod slopes, or N5 a first-order flux, the quiet counterpart of that face (and its edge voltages) is recomputed on the quiet state with the same options at that stage. The stored counterpart serves only faces with the default stencil.
  - A stored second-order counterpart against a first-order live face leaves a quiet-state rate at that face.
  - In a 1-D toy with one forced first-order face, the quiet state drifted by 1.9 × 10⁻² in 500 steps with the stored counterpart. With the matched counterpart it stayed exact (4 × 10⁻¹⁵) (evidence of the third response).
- **Two ledgers.**
  - **The effective ledger** books what was applied.
    - Its boundary term uses the effective boundary fluxes: F_eff for mass; the donor fraction times F_eff for tags; F_num − F_num,q for the other quantities, the energy flux including Φ_f (F_num − F_num,q).
    - Its source term uses the applied source differences.
    - Its equilibrium term is zero for every quantity. A nonzero value is an error.
  - **The raw ledger** keeps the parent's separate term (v3 A2 item 5: "Store the reference correction as its own ledger term").
    - Its boundary and source terms are those of the unsubtracted operator.
    - Its correction term is the signed difference between the applied update and the unsubtracted operator, formed with the same stencil and sources.
  - **They must agree.** Both recover the same inventory at every accepted step, within the rounding bound of D.
    - In the column both closed within 10⁻¹⁶ of D, with a correction term of 7.6 × 10⁻⁴ of D. Without that term the raw ledger was open by the same amount.
  - **Decay under refinement.** The correction is measured on the net quiet operator, cell by cell, on the smooth quiet states of AM0 and AM1 (V2b).
    - It is not measured on a face flux. The quiet wind's face fluxes do not vanish with the mesh.
    - In a hydrostatic shell the net operator fell with order 2.0 from 64 to 1024 cells, while the mean face momentum flux stayed at 1.35.
  - **A flux identity for mass only.** B_eff = B_raw − B_q + B_ref is checked for mass, and with B_ref = 0 for momentum, energy and magnetic flux. It does not hold for tags (next).
  - The parent's inventory closure, its independent quadrature of the smooth boundary input and its duplicate-gravity control (v3 §11) are kept.
- **Tags are audited as the donor fraction of the effective flux, times that flux.**
  - The raw tag rate, upwinded by the sign of the numerical flux, is not a term of any identity. The quiet state is untagged, so "raw minus quiet plus reference" would leave the raw rate as it is.
  - Example (review 4): mass rates of 0.2 (numerical), 1.3 (quiet) and 1.0 kg/s (reference) give F_eff = −0.1 kg/s. With fractions of 0.25 on the left and 0.75 on the right, the tag rate must be −0.075 kg/s. The raw donor rule gives +0.05 kg/s.
  - A uniform fraction cannot detect a wrong donor: with 0.4 on both sides, the wrong donor with the right flux still gives −0.04 kg/s.
  - The one-face test therefore uses a sign reversal between cells of unequal fractions (V2e). It is part of DP1a even if the first cap runs without tags.
- **Fault controls.**
  - Applying the mass correction twice, at the faces and cell by cell, must be rejected.
    - In the toy it moved the quiet state by 8.4 × 10⁻³ in 500 steps, against 4 × 10⁻¹⁵ for one correction.
    - The quiet-state checks (V2a, V2e) detect it cell by cell. The ledger detects it wherever the quiet boundary fluxes do not balance.
  - Applying the gravitational work in addition to the face potential flux must be rejected. This is the parent's duplicate-gravity control; the work check detects it cell by cell (V2g).
- **Why.** Cellwise subtraction removes the quiet state's discrete mass rate from mass but not from tagged mass, since the quiet state is untagged.
  - A uniform fraction then changes wherever that rate is not zero. With M = 1, ΔM = 10⁻³ and ΔM_q = 10⁻⁸ the fraction becomes C′ = 1.00000000999, and the opposite sign dilutes the parcel.
  - The current code does exactly this: the tag flux is the upwind fraction times the face mass flux, and `Combine` subtracts both rates cell by cell (`src/meridian_solver.cpp`).
  - In a 1-D spherical upwind toy (evidence of the second response), a uniform fraction of 1 drifted by 2.4% after 2000 steps under cellwise subtraction and stayed exact with the shared flux.
  - That toy used an untagged, exactly steady quiet state as its reference. The stage A `subtract_equilibrium` instead stores the operator of the supplied initial state, so with a disturbed initial state it would also hold the perturbation fixed (§3).
  - The toy shows the mechanism only. It cannot predict the drift in design A.

**Not proposed:**
- *Boris correction.* With a 2000 km/s cap it saves 2.5× for the active-region proxy and nothing for the quiet ambient. It changes the wave speeds wherever v_A exceeds the cap: in that ambient, everywhere below 7.5 R☉, where the shock forms.
- *Low-dissipation HLLD* (Minoshima & Miyoshi 2021). Its gain is at low Mach number, not in our regime.
- *Shock-following refinement with constrained transport* (prolongation as in Tóth & Roe 2002). It is the largest single saving at high resolution, but its implementation risk is high; it needs a separate decision.

## 6. What the locally installed codes provide

Three codes were examined:
- **Athena++** (Stone et al. 2020), commit `5756e631`, installed in `/data/vtenishe/codes/athena` and verified by five of its own regression tests (`/data/vtenishe/codes/README.md`);
- **BATS-R-US / SWMF**, source copy at `/data/vtenishe/Moon-SWMF/SWMF`, commit `d061eb2` of July 2026;
- **PLUTO**, through its method papers only; the archive has not been installed.

| Need in design A | BATS-R-US / SWMF (Apache-2.0) | Athena++ (BSD-3) | PLUTO (papers) | Proposed use |
|---|---|---|---|---|
| Base at 1.05 R☉ | `PARAM.in.test.SC`: 3-D domain from 1.05 R☉, threads (`ModFieldLineThread.f90`, `ModThreadedLC.f90`, `#THREADEDBC`), boundary rules in `ModUserAwsom.f90` | — | — | Design reference for N9 and level 1 |
| Background field | `ModB0`, optional current-carrying B₀ beyond the source surface (`#CURLB0`), magnetogram harmonics | none | not in the method papers | Re-implement N3 from Tanaka (1994) and Powell et al. (1999) |
| Low-β robustness | `ModConservative` | no FOFC in Athena++ (it is in Athena C and AthenaK) | shock flagging, 2012 paper App. B | N4 from the PLUTO paper; N5 from the FOFC papers; N6 stays off |
| Cost | `ModPartSteady`, `ModLocalTimeStep`; constrained transport is "not implemented for AMR grids anymore" | refinement with constrained transport, but one global step | refinement with subcycling, but with GLM cleaning instead of constrained transport | N7 after measurement; N8 and refinement deferred |
| Thermodynamics (deferred) | `ModHeatConduction` (field-aligned, semi-implicit), `ModRadiativeCooling` with tables, AWSoM heating (`ModTurbulence`, `ModWaves`, `ModCoronalHeating`), transition-region table | anisotropic conduction with a user coefficient; RKL1/RKL2 super time stepping (Meyer et al. 2014) | super time stepping (Mignone et al. 2007) | For level 1 and B3 item 4 later |
| Eruptions | EEE library (`util/EMPIRICAL/srcEE`): `Mc18` spheromak, `GL98`, `TD99`, shear flow, arch, CMS | — | — | DR3 from Rosenbluth & Bussac (1979) with matched total fields; `EEE_ModMc18` interior point values as a diagnostic only (§4.6) |
| Grid | `spherical_genr` stretched radial grids (`grid_awsom.dat` steps ≈ 300 km at the base) | user mesh generator; `polar_wedge` axis in 2-D | — | The logarithmic mesh suffices at 1.05 R☉ |
| Shock output | `ModPlotShock` (threshold on ∇·u Δx) | — | — | N12 is the authority |
| Independent cross-check | AWSoM-R thread solution: plausibility of base and Alfvén-speed profiles (diagnostic) | the same idealized 2-D problem without B₀ splitting (V10) | — | §7 |

**Rules for using these codes:**
- **Re-implement from publications.** Code is not copied into the library. Apache-2.0 and BSD-3 would permit copying with notices; PLUTO's licence is unconfirmed. Copying would also end a code's value as an independent check of that part.
- **External codes are level-4 oracles** in the order of AMPS `AGENTS.md`. They cross-check and never replace closed forms or the independent references in `reference/`, which still include nothing from the library.
- **Comparison rows and tolerances are frozen before AMPS output exists.** An external code is refined until its own change is below 1% before it judges anything (item 20, terms 2 and 4).

## 7. Verification plan (all limits PROPOSED)

**Status words.** These follow the project rules: PASS, FAIL, ERROR, SKIP and DIAGNOSTIC stay distinct.

**Scoring conventions.** They are frozen phase by phase. Each phase's references, expected rows, failure controls and uncertainties are frozen before that phase's first output and archived with the source tree.
- **Production ledger.** The stage A convention is kept. Within one accepted step, the boundary and source rates of the Runge–Kutta stages are combined with their weights, and the step's net increment is booked once (`MeridianSolver::StepOnce`). With B_n, S_n and K_n the boundary, source and equilibrium increments of accepted step n, the residual and its scale are

$$
R=I_f-I_0-\sum_n B_n-\sum_n S_n-\sum_n K_n,\qquad
D=|I_f|+|I_0|+\sum_n\left(|B_n|+|S_n|+|K_n|\right).
$$

  - Draft 3.0 said that the sum runs over every stage, and that the stage A ledger already computes its scale that way. Both statements were wrong. The stage A ledger adds the absolute value of each accepted step's net increment (`CompensatedSum::AbsoluteScale`), so stage contributions of +1 and −1 within one step add 0 to D, not 2.
  - **Note of 20 December 2026 (draft 5.1): this D is to be replaced.** The first run of the stage A solver tests showed that it collapses to rounding level when the operands of a line cancel, for example the polar momentum of a state that is symmetric about the equator. Three rows failed on it, with residuals between 10⁻¹⁹ and 10⁻¹⁵ of the unsigned operands.
    - The stage A scale is now the sum of the absolute operands: every cell's integral at the start and at the end, and the unsigned flux through every boundary face, the unsigned source of every cell and the unsigned subtracted rate of every cell, for every accepted step with its Runge–Kutta weights (DECISIONS item 25).
    - Design A follows the stage A convention, so its D becomes that sum when N11 is specified for implementation. The corrected D is never smaller than the one above.
    - The formula above is kept as the text the reviews saw. The ε of each row that uses D is to be confirmed with the corrected D in that phase's pre-run record.
  - A row requires |R| ≤ εD with its own ε, and exact zero when every operand of D vanishes.
  - Draft 2.0's scale, the initial total, would have demanded exact zero for the momentum of AM0 or for a tracer that starts at zero.
  - The constrained-transport normalization of v3 §11 stays separate.
  - The effective and the raw ledger of N11 each use this form with their own terms. K is zero in the effective ledger.
- **Independent boundary audit.** A separate audit, written independently of the ledger code, compares two streams entry by entry. An entry is one quantity through one boundary face at one stage of one accepted step.
  - *Applied:* the transfer actually added to the boundary cell from that face, taken where the cell update consumes it.
  - *Expected:* the same transfer rebuilt upstream, from the stage input and the declared boundary data, by a separate boundary solve and flux evaluation. The faces are enumerated from the mesh, not from the flux array.
  - **Mismatch before cancellation.** X = Σ |applied − expected| over all entries of a quantity, and T = Σ |expected|, with the stage weights of the accepted step. A row requires X ≤ 10⁻¹² T for each quantity.
  - **Signed aggregate, separately.** For each accepted step the sum of the expected entries is compared with the ledger's boundary increment. The accumulated absolute difference must be within 10⁻¹² T.
  - **Streaming.** No history is stored. A trial step's contributions are held in provisional accumulators and added only when the step is accepted; a rejected trial is discarded. The largest discrepancies are kept with their step, stage, face and quantity.
  - **Why entry by entry.** Totals lose the information. Two arrays of two stages by two faces, (5, 2; 3, 4) and (6, 1; 2, 5), have the same stage totals (7, 7), the same face totals (8, 6) and the same unsigned throughput (14). Entry by entry they differ by 4.
    - Draft 4.0 asked for a comparison "face by face with the production boundary term". That term is one net number per quantity and stage, combined per accepted step (`MeridianSolver`, the boundary sums and `StepOnce`), so there was nothing to compare face by face.
    - The audit needs its own taps. They are added in DP1a and do not change the update.
  - **Why upstream.** Summing again the array that fed both the update and the ledger cannot see a contribution that is missing from both. In a toy with one face omitted, that sum saw nothing and the rebuilt stream saw 9% of T.
  - The parent's independent physical quadrature of the smooth boundary input (v3 §11, within 0.1%) is kept as a separate check.
  - A restart continues both accumulations bit for bit. Both are checked after a forced rejection and after a restart.
- **Which denominator.** Ledger closure (V1a, the global balances of V2e and V2g, V4c) uses D. Entry-by-entry rows (V3c, the boundary part of V2e, the audit faults) use T. Each row names its denominator in its frozen expected values.
- **Oracle classes** (table below). Each row names its class.
  - *Exact identity:* bit for bit, or within a stated absolute rounding bound. No order is computed; exactness is checked independently.
  - *Analytic or high precision:* a certified reference with ε_ref ≤ 10⁻³ of the limit L.
  - *Numerically refined:* certified or estimated, as declared, and sized by the criterion (below).
  - *Self-convergence:* limits on differences between mesh levels, or between candidates, with no external reference.
  - *Withheld data:* the comparison is with part of the same run that the fit did not see.
- **What counts as a reference error.** ε_ref is the allowance for the reference's error in the row's own norm and units, established before launch. Each reference is declared, before launch, as one of two kinds.
  - *Certified:* a proven bound, from an analytic remainder, an interval computation or an a posteriori bound with a proof.
  - *Estimated:* from refinement. Proposed: 3 times the difference between the two finest reference levels, after the reference's own order has been shown on three levels. This is an estimate, and it is never called a bound.
    - Self-convergence cannot see a common bias. Reference levels of 0.216, 0.204 and 0.201 L, converging to 0.2 L when the true value is zero, show exact second order and give an allowance of 0.009 L. A candidate at 1.1 L then scores 0.908 L and appears to pass. Any bias gives the same order and the same allowance.
    - An estimated reference therefore also needs an independent check of common bias, declared before launch: the reference code verified against an exact solution of the same equations in the same geometry, or agreement within the allowance with a second method that differs in its discretization.
    - A row scored against an estimated reference says so in its result. Its PASS means agreement within an estimated allowance.
  - **Which rows may use an estimate:** V2b, V2c (iii), V3b, V5b (shell), V5c (smooth driven case), V8a, V8b and V12a. Every other row with an external reference needs a certified one.
- **Magnitude criteria.** With d the measured difference: PASS if d + ε_ref ≤ L; FAIL if d − ε_ref > L; otherwise unresolved. A magnitude-only criterion needs ε_ref ≤ 0.1 L. Example: d = 0.95 L with ε_ref = 0.1 L is unresolved, not a failure.
- **Order criteria.** An order p ≥ p₀ between a coarse and a fine level, with discrepancies d_c and d_f and allowances ε_c and ε_f, is decided on the interval endpoints, without logarithms or division:
  - PASS if d_c − ε_c ≥ 2^p₀ (d_f + ε_f), with d_f + ε_f > 0;
  - FAIL if d_c + ε_c < 2^p₀ max(d_f − ε_f, 0);
  - otherwise unresolved. If every operand is zero, the row is an identity or unresolved, never a measured slope.
  - Where the logarithms exist, this is the pair of bounds of draft 4.0, p_lo = log₂[(d_c − ε_c)/(d_f + ε_f)] and p_hi = log₂[(d_c + ε_c)/(d_f − ε_f)]. The two forms agreed in 20,000 random cases.
  - Draft 3.0's 100-times rule stays withdrawn.
- **Sizing references.** Each order or convergence row states, before launch, the smallest fine-level discrepancy d_min at which its criterion must be decidable.
  - **A guaranteed order decision needs ε_ref ≤ 0.05 d_min.** Each measured discrepancy can be displaced by ε_ref, and its interval then takes ε_ref again. For a true second-order pair the condition is (4d − 2ε)/(d + 2ε) ≥ 2^1.8, which is ε ≤ 0.0578 d.
  - **Draft 4.0 asked for 0.1 d_min and said that this decides the order. It does not.** With true errors of 4d and d and one shared reference in error by 0.1 d, the lower bound on the order is 1.737. With candidate errors of opposite sign it is 1.663. Draft 4.0's factor of 0.1155 holds only for a measured pair with d_c = 4 d_f.
  - Rows that claim a guaranteed decision use 0.05 d_min: V2c (iii), V3b and V5b. With the default d_min = 0.1 L that is ε_ref ≤ 5 × 10⁻³ L.
  - **Separation** of two levels with equal allowances is decided when the measured gap exceeds 2 ε_ref. It is certain to be decided only when the true gap exceeds 4 ε_ref.
  - A planning target that guarantees no decision is named as such (V8a).
  - A more accurate candidate may leave a criterion unresolved. The reference is then refined, by a rule declared before launch, and the row is run and decided again. No limit is changed.
- **Convergence without an order.** "Converging" means separated intervals between successive levels, d_f + ε_f < d_c − ε_c.
- **Example.** Discrepancies of 1.6, 0.8 and 0.4 L at 512, 1024 and 2048 cells, with ε_ref = 0.1 L: the magnitude at 1024 passes (0.9 ≤ 1). For the fine pair, d_c + ε_c = 0.9 is below 2^1.8 × 0.3 = 1.04, so an order criterion of 1.8 fails. These errors halve, which is first order.
- **Unresolved, missing and not evaluated.** No new status word is introduced; the vocabulary of `result_row.hpp` stands.
  - An unresolved criterion is recorded as SKIP with the reason "unresolved: reference allowance too large". It is never a PASS, and it blocks its dependents like any other row that did not pass.
  - A missing required reference is SKIP.
  - A measured failure of an explicit resolution requirement stays FAIL. The onset envelope of V12b is one.
  - A row whose required behaviour did not occur (for example, a forced correction that did not execute) is not evaluated and cannot pass.
- **Common time.** Comparisons on different meshes use one common physical time.
- **Other values.** Anything not stated here (a seed, an amplitude, a time) is frozen with the expected rows.

| Oracle class | Rows |
|---|---|
| Exact identity | V1a, V2a, V2e (uniform fractions, quiet state, donor rule, ledger and audit), V2f (initial states on common cells), V2g (energy forms, ledgers, potential moments), V3a, V3d (conducting residual, refusals), V4a, V4c (positivity, ledger closure and flux balance), V5c (equality across representations), V5d (identity stencils and the zero-exchange check), V6, V13a (round trip) |
| Analytic or high precision | V1b, V2d, V3c, V3d (independent linear solve of the base law), V4b, V4d (extended-precision mixed stencil), V5a, V5b (slab), V5c (Riemann cases), V5d (independent transfer; truncation stencils, whose reference is zero), V8c, V9a–d |
| Numerically refined | V2b, V2c (comparison with the 1-D code), V3b, V5b (shell), V5c (smooth driven case), V8a, V8b, V12a |
| Self-convergence | V2c (each candidate, and the difference between the two runs), V5c (oblique case: difference between representations), V8d, V12b, V12c |
| Withheld data | V13b |
| DIAGNOSTIC, no vote | V4c (whether a correction was needed), V10, V11, V14, `EEE_ModMc18` values in V8c |

Mesh ladders use 512, 1024 and 2048 θ cells unless stated.

| ID | Test | Independent oracle | Metric and proposed limit | Predecessor |
|---|---|---|---|---|
| V1a | AM0 with subtraction against the quiet state, 10⁴ steps | Exact hydrostatic profile | max \|v\|/c_s ≤ 10⁻¹²; ledger residual ≤ 10⁻¹² of D | N1, N11 |
| V1b | AM0 without subtraction, to the same physical end time on every mesh | Same | max \|v\|/c_s falls with order ≥ 1.8 | N1 |
| V2a | AM1 quiet state with subtraction, 10⁴ steps | Exactness: an unchanged quiet state has zero update | State unchanged bit for bit; no order is computed | N1, N2, N9, N11 |
| V2b | AM1 without subtraction, relaxed to a common physical time; the net quiet operator on AM0 and AM1 | Reference code in `reference/` evaluating p(r) and Q(r) by adaptive quadrature from the anchor. An estimated reference unless its bound is proven: a tolerance-halving difference with the safety factor, and a check of common bias | L1 relative error of ρ, v_r, p ≤ 2 × 10⁻³ at 1024, order ≥ 1.8; radial mass flux varies by ≤ 10⁻³; outer margin positive at every face and stage. The correction of the raw ledger, measured cell by cell as the net operator of the exact quiet state (L1, relative to the gravity term), falls with order ≥ 1.8 | N1, N2, N9 |
| V2c | The parent's two-run pulse test (v3 §8): one small resolved θ-independent pressure pulse on AM1, with and without subtraction | Three separate parts: each candidate's self-convergence; the difference between the two runs; the independent 1-D radial code | (i) Each run converges (separated intervals over 512, 1024 and 2048). (ii) The difference between the two runs falls with order ≥ 1.8, decided on the endpoints with ε = 0, since both are candidates. (iii) Each run converges to the 1-D pulse (separated intervals); the 1-D reference is sized to d_min = 10⁻⁴ of the pulse amplitude (L1), with ε_ref ≤ 0.05 d_min | N11 |
| V2d | Pulse launch | Injected energy ∫δp dV/(γ−1); the initial momentum change −∇δp in the smooth interior | Injected energy within 10⁻¹² relative; initial momentum rate converging with order ≥ 1.8; outward propagation; a restart mid-pulse reproduces the run bit for bit and rebuilds the reference from the quiet identity. Fault control: storing the perturbed state as the reference is detected | N11 |
| V2e | Shared mass and tag flux with subtraction: constant fractions 0, 0.4 and 1 in the quiet nonuniform AM1 wind with one forced corrected face; then through a driven region with matching inflow, and a restart; a nonuniform tagged parcel; one face on which F_eff reverses sign between cells with fractions 0.25 and 0.75 | Exact preservation under the shared flux; the donor rule; the independent boundary audit | The quiet state and the uniform fractions unchanged within a stated rounding bound, including at the corrected face; global mass and tag balance \|R\| ≤ 10⁻¹² of D; the applied boundary transfers equal to the rebuilt ones entry by entry, X ≤ 10⁻¹² of T, and their signed step sums equal to the ledger; the one-face tag rate equal to the donor fraction of F_eff times F_eff (−0.075 kg/s in the example of N11); the equilibrium term of the effective ledger zero; the nonuniform parcel moves (a frozen tracer fails). Fault controls, each detected: the quiet mass rate subtracted from mass alone; the mass correction applied twice; a stored second-order counterpart at a first-order face; the donor chosen by the sign of the numerical flux; equal and opposite errors on two faces and on two stages; a face omitted from both the update and the ledger | N11, N9 |
| V2f | Domain equivalence of the quiet state, for an outer extension by appended faces and for a base-height change | Exactness on the common cells | Initial cell averages, face magnetic fluxes, p, Q, gravity and source histories identical on the common cells, bit for bit or within the frozen quadrature tolerance; then V2a on each domain. Run before any driven run in the changed domain | N11, N9 |
| V2g | Energy variable and the two ledgers: AM0 and AM1 with gravity, with and without subtraction; a driven case; a restart | The identities of N11: the combined-energy form against the work form; the effective against the raw ledger; closed-form potential moments | The cell and face potential moments equal to their closed forms within a rounding bound, and identical in initialization, recovery and after a restart; the change of the recovered fluid energy equal to the work form in every cell and step within a stated rounding bound; the effective and the raw ledger recover the same inventory, each \|R\| ≤ 10⁻¹² of D, with the raw correction term reported; the stored-energy convention present in the archive and in the restart identity; the independent quadrature of the smooth boundary input within 0.1% (v3 §11). Fault controls, each detected: the gravitational work applied in addition to the face potential flux; a cell potential that differs between recovery and the flux; the correction term dropped from the raw ledger | N1, N11 |
| V3a | Line-tied base | Faraday: zero base voltage | Radial flux of every base face unchanged bit for bit | N9 |
| V3b | θ-independent pressure pulse reaching the base | Independent 1-D spherical radial code. An estimated reference: its own three-level convergence with the declared safety factor, and a check of common bias | L1 difference, normalized by the pulse amplitude, ≤ 10⁻³ at 1024; order ≥ 1.8, decided on the endpoints. Reference sized to d_min = 10⁻⁴ with ε_ref ≤ 0.05 d_min = 5 × 10⁻⁶ | N9 |
| V3c | Weak acoustic, entropy and transverse perturbations at each boundary kind, with both field polarities | Independent linear characteristic analysis of the declared rule | Reflected and transmitted amplitudes within 10⁻² (absolute) of the analytic coefficients at 1024, converging. At the conducting base these are (M_A − 1)/(M_A + 1) for a transverse wave, under the characteristic convention matching each polarity, and zero for a compressive wave along a radial field. Two faults are detected: a reservoir-only base (incoming transverse amplitude from the reservoir) and a fixed-pressure base (compressive coefficient −1). At the sub-slow base, incident waves are separated from entropy advected in at the inflow. The applied face transfers of mass, tags, energy and magnetic flux equal the independently rebuilt ones entry by entry, X ≤ 10⁻¹² of T | N9 |
| V3d | The base law through changes of regime, with both field polarities. Ramps through 4 → 5 → 7 (radial field, v_A > a), 4 → 6 → 7 (a > v_A) and 4 → 5 → 6 → 7 (tilted field) and back. The six-mode case (u = 250, a = 300, v_A = 200 km/s) with an outgoing perturbation from the interior, at tilts from 30° down to 0.001° and at exact alignment. The distance to each transition halved repeatedly from both sides, with a deliberately incompatible drive. A change of count between the stages of one step. A shallow reversal (u = −100 km/s) and a deep one (u = −250 km/s). A tangential field at rest. A reservoir record that violates the conducting equality in magnitude only. Missing reservoir data. A finite-amplitude drive | Counts from the eigenvalues; an independent linear solve of the law; closed-form limits; fault expectation | Every transition counted and logged at both stages. Conditioning above its limit in every supported case. Six-mode case: the face response equal to the independent solve, bounded and continuous through alignment, for both polarities. Transitions: the difference of the one-sided fluxes halves with the distance, and the face state is continuous across the band. Both tangential electric components vanish at every face and stage within a stated rounding bound, exactly and not only in the linearization. The shallow reversal runs. The deep reversal, the tangential field at rest and missing data reject the step; the non-conducting record is refused at setup. Fault controls, each detected: draft 4.0's target list in the six-mode case at 0.1° (response −260); a fixed-target transition (a finite flux jump); a rank count used alone in the deep reversal | N9 |
| V4a | Shock flagging in smooth flow | Stage A smooth-wave rows | Runs without a flag are bit for bit identical to the scheme without N4 | N4 |
| V4b | Grid-aligned strong shock: normal fast Mach number 5 at β = 10⁻² (v_A/a = 10.95), θ_Bn = 45° and 90°, exact downstream branch, a reproducible odd–even seed of 10⁻⁶ in density | Exact jump; symmetry | Two separate limits, neither growing between two fixed times: the alternating density mode, after subtracting the physical motion, ≤ 10⁻³ of the density jump (density units); the transverse velocity residual ≤ 10⁻³ of the shock speed (velocity units; the check of draft 1.0 restored) | N4 |
| V4c | Low-β blast (β = 10⁻³ and 10⁻⁴) to a fixed physical end time | Positivity; ledger | No non-positive state accepted; ledger residual ≤ 10⁻¹² of D; flux imbalance ≤ 10⁻¹³ after every step. Whether N5 was needed is reported (DIAGNOSTIC), not required | N5 |
| V4d | Forced recovery path: forced corrections across a pole-adjacent stencil and, at the second stage, on a face sharing an edge with an uncorrected face; a forced failure of the second stage | An independent mixed-stencil update in extended precision from the same stage input: only the flagged faces take first-order fluxes, the edge voltages they share are rebuilt, all unaffected second-order face and edge contributions are kept, and the same Runge–Kutta weights are applied | The forced path must execute; otherwise the row is not evaluated. Corrected states equal the independent update to ≤ 10⁻¹³ relative; every face touching the shared edge uses one voltage; the forced failure rolls back time, state, registers and counters | N5 |
| V5a | Dipole B₀ from a flux function, static atmosphere, B₁ = 0 | Exact equilibrium; discrete divergence | max \|v\|/v_A ≤ 10⁻¹² over 10⁴ steps; flux imbalance ≤ 10⁻¹³; the static force residual without subtraction is reported and falls with order ≥ 1.8. Fault control: a mismatched field at one edge is detected | N3 |
| V5b | Linear Alfvén and fast waves on a uniform B₀ (slab) and on a radial B₀ (shell) | Slab: analytic dispersion. Shell: an independently integrated linear radial problem with the same boundaries; an estimated reference with its check of common bias | Phase and amplitude error falls with order ≥ 1.8, decided on the endpoints. Shell reference sized to d_min = 10⁻⁴ in relative amplitude and 10⁻⁴ rad in phase at 2048, with ε_ref ≤ 0.05 d_min | N3 |
| V5c | Uniform field with a parallel gas-dynamic Riemann problem, the field placed in B₀, in B₁ or split; an oblique case with the jump only in B₁ and a common constant field moved between representations; a smooth driven case | Exact Riemann solution for the jumps; a separate smooth reference for the driven case | Each representation's L1 error against the exact solution falls on every refinement. Equality of the uniform-field representations is an exact identity: their difference stays within a stated rounding bound, and no convergence is claimed for it. Oblique case: the L1 difference between representations, normalized by the jump, ≤ 10⁻³ at 1024 and falling. Smooth driven case: error normalized by its imposed amplitude, ≤ 10⁻³ at 1024 and falling. The initial-jump limitation (item 20, term 5) is recorded | N3 |
| V5d | Discrete cross-term audit of N3: the change ΔC, the transfer H rebuilt from the edge voltages and the applied transfer A, per cell and step | Faraday's law; the discrete identities derived before output; a transfer calculated independently from the analytic wave | Identity stencils (slab with uniform B₀; shell with radial B₀ and the compatible moment): \|ΔC + H\| within a local rounding bound in every cell and step, with no order computed; H equal to the independently calculated transfer, converging with order ≥ 1.8. Truncation stencils, on the configuration named before launch with a predicted nonzero leading error: η = Σ\|r\|/Σ\|H\| ≤ 10⁻³ at 1024, falling with order ≥ 1.8, with the minimum exchange of N3. Shear Alfvén wave: Σ\|r\| within a stated rounding bound (absolute). The signed global residual reported. Fault control: one reversed face transfer detected in its own cell and step. At the V5c jump reported (DIAGNOSTIC). Classification and configuration frozen before any DP6 output | N3, V5b |
| V6 | Part-steady on and off for a driven AM1 run; the quiet grid with a changing base | Exactness argument of N7 | Canonical physical arrays, the accepted time sequence and conservation totals are identical bit for bit. Whole-archive digests differ by design, because the manifest records the configuration. The fault control is caught | N7 |
| V7 | Multirate on and off | — | Deferred with N8. When proposed: smooth order and conservation gates; a smooth wave and a driven shock crossing band edges in both directions; changed band placement; a forced failure in a fine substep; shock-position, jump and onset stability | N8 |
| V8a | DR1 with θ-independent inflow | Independent 1-D spherical radial code. An estimated reference, established before launch, with its check of common bias | Pressure-front, material-edge and admitted-shock radius histories, each within 0.5% at 1024 (magnitude) and converging (separated intervals). Planning target for the reference: ε_ref about 52 km at 1.5 R☉. The target guarantees no decision: separation is decided when the measured gap between levels exceeds 104 km, and is certain only if the true gap exceeds 209 km | N9, N11, DR1 |
| V8b | DR2 as a θ-independent shell | Same 1-D code | Pressure-front and admitted-shock histories, as V8a; there is no material edge | N11, DR2 |
| V8c | DR3 static matched spheromak in a uniform exterior field, without image terms, gravity or expansion. Static only | Closed form with matched normal field, pressure and magnetic traction; the total-field coefficients frozen in the DR3 record; any surface current modelled explicitly | Cell-mean field error ≤ 10⁻³ at 1024; the volume force residual away from any sheet falls with order ≥ 1.8; surface traction and net force within tolerances frozen in the DR3 record before any V8c output; centre and pole limits checked; `EEE_ModMc18` interior values are DIAGNOSTIC | N3, DR3 |
| V8d | Launched DR3: the velocity pulse on the matched static state | Self-convergence; recorded injected energy | Reported separately from V8c. Injected energy recorded; propagation limits as in V12c | V8c |
| V9a | Oblique Cartesian MHD jump | Exact Rankine–Hugoniot jump (`reference/`) | Compression within 2%, θ_Bn within 1°, normal speed within 1% at 1024; independent jump roots agree to 10⁻⁸ relative (v3 §13) | N12 |
| V9b | A curved axisymmetric synthetic surface with analytic normals and independently constructed local jumps, labelled as an extraction test | Analytic | Same limits as V9a | N12 |
| V9c | Classification controls. Positive: the 20 R☉ parallel state of §4.8. Negative: a smooth compressive wave, the 10 R☉ parallel state, an equality case, a contact and an unresolved double front | Analytic classification | Every control is classified as declared. Admitting the 10 R☉ state, or rejecting the 20 R☉ state, fails the row | N12 |
| V9d | Synthetic onset fixtures: a known growing patch on a curved analytic surface, a brief sub-width patch, two competing flanks, an early masked interval and a shock present at the first cut; a front translated at 1500 and 2500 km/s with an exact onset at varied phases relative to the cuts (for example 7.3 s); an off-axis patch growing at 0.005°/s and at 0.1°/s whose centre lies an eighth of a coarse cell from a cell centre, on the original and the shifted mesh, also with a masked edge and with a continuous margin | Analytic onset; the sampling arithmetic of §4.8 | The three onset quantities, the coverage rules and the envelope of §4.8 return the declared answers: the correct bracket, the sub-width patch marked, the flanks kept apart, and only an upper bound where masked or present at the first cut. Translated front: with step localization the envelope is within the DA-13 widths at every phase; with archive cuts alone it equals the predicted sampling envelope. Growing patch: the bracket from the earliest possible to the first certain onset contains the analytic onset on every mesh and phase; with the continuous margin the interpolated edges stay within their checked error estimate; the masked edge leaves only the first certain onset. Fault control: counting cell centres is detected (35 s between the two phases). No phase is selected | N12 |
| V10 | Athena++ on the same idealized problem (AM1 quiet ambient, DR2, no B₀ splitting); inputs and comparison times frozen before DP4b | External, level 4 | Shock radius on the axis at four times, and compression ratio at the nose, within 2%. DIAGNOSTIC unless reviewers make it a vote (DA-09) | V2, V8b |
| V11 | The 200-step timing pilot of a driven AM1 case at 1024, then separate launch, propagation and output segments | — | Measured throughput, time step, peak resident memory through a write and a restart, active fraction, failed attempts, time per accepted physical second, and bytes per front cut and per full cut. The projected campaign time is reported before any campaign | V2 |
| V12a | Positive onset control: a θ-independent DR2 shell (the V8b configuration), chosen from the 1-D reference and frozen before the first 2-D pilot output of DP4a, so that the front exceeds the parallel fast-branch threshold of §4.8 with resolved margin over its scoring interval | Independent 1-D radial code with the same admission rule; archived margins, angular support and a measured pre-onset track | The onset bracket is compatible with the 1-D bracket, and the envelope is within the DA-13 widths. Censored heights and breaks in eligibility recorded | V8b, V9a, V9c, V9d |
| V12b | Localized formation: a localized DR2 pulse and a localized DR1 cap with frozen records; a shifted angular mesh that keeps both polar faces (n + k cells, §4.8), a halved time step, archive cadences of 10 s and 5 s each with a half-interval shift (brackets localized to accepted steps in every variant), an extended outer domain | §4.8 admission; self-convergence | The three onset quantities of §4.8 reported, with the angular width measured by bracketed edges; brackets compatible for the same track and region; outer envelope ≤ 60 s and ≤ 0.05 R☉ (DA-13); no variant selected and no brackets intersected | V12a, V8a, V9b, V2f |
| V12c | Propagation in the runs of V12b | Self-convergence | The last two levels agree within 1% in front radius, 2% in normal speed and compression, and 2° in obliquity. For DR1 only, also 1% in contact radius, 3% in each contact-bounded sheath inventory and 5% in sheath thickness once both surfaces resolve (v3 §16). For DR2 the contact quantities are not applicable | V12b |
| V13a | Offline record writer | An independent offline reader | Exact round trip. Present: schema version, actual cut times, coordinates, surface positions, lineage, units, frame, labels, uncertainties, masks and reasons for absence. A valid rotated triad round-trips with transformed vectors. Refused: non-orthogonal or left-handed triads, inconsistent metadata, invalid units, forbidden interpolation. A legitimate missing patch is preserved | N10, V9b |
| V13b | Continuation on eligible tracks | The withheld MHD history | Fit, reliability budget and a stop radius beyond 20 R☉ frozen before fitting. No later sample enters endpoint estimates, and changing the withheld cuts leaves the fit unchanged. The prediction of radius, speed, normal, compression, Mach number and synthetic-ray connection over 10–20 R☉ (and beyond) is within the budget. Unavailable on a track without an admitted branch | V13a, V12c |
| V14 | Base-height sensitivity (§4.4): bases at 1.012, 1.05 (default) and 1.103 R☉, all faces of one mesh | DIAGNOSTIC: a model sensitivity, not an equivalence | V2f on each base first. DR2 deposited at fixed physical coordinates above the highest base (the primary control); DR1 with its reservoir state as dimensionless perturbations about each local ambient. Total and excess mass, momentum and energy at the base and through a common radius, and onset and propagation differences, reported | V2f, V12b |

## 8. Resolution, cost and resources

The figures come from an order-of-magnitude model, not a measurement of the AMPS solver.
- **Throughput.** The model uses the serial throughput of Athena++ measured on this machine: 1.11 × 10⁶ cell-updates per second, for 2-D spherical MHD with HLLD and constrained transport, `vl2` stepping and piecewise-linear reconstruction (`/data/vtenishe/codes/README.md`). The AMPS solver's own throughput is measured by V11.
- **Assumptions:**
  - Leblanc et al. (1998) density;
  - temperature 1.5 MK;
  - radial field 2.2 G (r/R☉)⁻², plus 20 G (r/R☉)⁻³ for the active-region proxy, which is a cost proxy only (§4.3);
  - wind of 400 km/s at 1 AU;
  - CFL 0.35;
  - shock at a constant 1500 km/s from 1.1 R☉;
  - disturbed shell within 60° of the axis.
- **Time step (corrected).** The solver takes Δt = CFL · min 2V / Σ_f A_f α_f, which on a square cell is CFL · Δ/(α_r + α_θ): the two directions add.
  - Draft 1.0 used CFL · Δ/s with one scalar speed. At the quiet base this overestimates the step by about 1.9× (α_r ≈ 508, α_θ ≈ 539, s ≈ 541 km/s).
  - In the disturbed shell the transverse speed is unknown. The low end of each range takes the ambient wave speed for it; the high end takes 2500 km/s.
- **The model is pessimistic near the base.** The Leblanc density is low there, so the Alfvén speed and the cost are overestimated.
- **Files.**
  - Draft 1.0's model and outputs are in `test_output/axisymmetric_mhd/design-a-20261219/`, unchanged.
  - The corrected sizing and the independent checks of the first review are in `test_output/axisymmetric_mhd/design-a-review-response-20261219/` (`design_a_cost_v2.py`, `independent_checks.py`, their `.out` files and `SHA256SUMS`).
  - The checks of the second review and the output estimates below are in `test_output/axisymmetric_mhd/design-a-review-v2-response-20261219/` (`independent_checks_v2.py`, its `.out` file and `SHA256SUMS`).
  - The checks of the third review are in `test_output/axisymmetric_mhd/design-a-review-v3-response-20261219/` (`independent_checks_v3.py`, its `.out` file and `SHA256SUMS`).
  - The checks of the fourth review are in `test_output/axisymmetric_mhd/design-a-review-v4-response-20261219/` (`independent_checks_v4.py`, its `.out` file and `SHA256SUMS`).

**Design A domain** (1.05–30 R☉, run until the shock reaches the hand-off radius; solver time-step rule):

| θ cells | Cells | Serial hours, hand-off 10 R☉, quiet / active proxy | Serial hours, hand-off 20 R☉, quiet / active proxy | With part-steady and multirate (20 R☉, modelled) |
|---|---|---|---|---|
| 512 | 2.8 × 10⁵ | 0.38–0.59 / 1.8 | 0.60–0.83 / 3.8 | 0.11–0.13 / 0.46 |
| 1024 | 1.1 × 10⁶ | 3.1–4.7 / 14 | 4.8–6.7 / 31 | 0.86–1.05 / 3.7 |
| 2048 | 4.5 × 10⁶ | 24–38 / 115 | 39–53 / 245 | 6.9–8.4 / 29–30 |

These are 1.3–2.0 times the draft 1.0 values for the quiet ambient and 2.0 times for the active proxy. The active-proxy column sizes cost only: that ambient is not admissible (§4.3).

**Interpreting the hours.**
- One full-length run of each driver at 1024 and at 2048 θ cells takes 87–120 serial hours under these assumptions, before any other variant. This is a four-run scenario, not a measured duration.
- Not every sensitivity run needs to reach 20 R☉. A claim that ends at onset uses a shorter formation-only run. The full matrix and its output are sized after V11.
- The cost script bounds the radial speed in quiet cells by u + √(a² + v_A²), whatever the direction of the field: 541 km/s at the base, against the directional 508 km/s. Its base step is therefore about 3% shorter than the solver's rule would give (1080 against 1047 km/s in the denominator), so the hours are slightly pessimistic.

**Output (planning estimates; V11 measures the actual sizes).**
- **Front cuts.** A front moving at 1500 km/s from 1.1 to 20 R☉ takes 8766 s, which at one cut every 10 s gives 877 cuts.
  - Assuming 48 values per angular sample, a reduced front cut is 0.38 MiB at 1024 θ cells and 0.75 MiB at 2048.
  - That is 0.3–0.7 GiB per run.
- **Full-state cuts** (8 primitives and one tag) are 77 MiB at 1024 θ cells and 307 MiB at 2048. At one every 60 s that is 11 and 44 GiB per run.
- **A restart checkpoint is not a full-state cut.** It also holds the staggered face fields, the toroidal flux, the ledger words and the counters. V11 measures a front record, a full-state cut and a checkpoint from actual files.
- **Where output goes.** Output goes to `/data`, not to the nearly full root file system.

**Memory.** The current solver allocates at least 109 doubles per cell, 872 bytes, before tags. Each tag adds 11 doubles.

| Allocation | Doubles per cell |
|---|---:|
| Primitives and two slopes | 24 |
| Face fluxes, toroidal induction and signal speeds | 14 |
| Face data for edge voltages | 20 |
| Three rate sets | 27 |
| Three solutions | 24 |

This gives 0.23, 0.91 and 3.63 GiB at 512, 1024 and 2048 θ cells (0.25, 1.00 and 4.00 GiB with one tag).
- The v3 §17 planning allowance of 512 bytes per cell is below this.
- Geometry, masks, ghost padding, output and restart buffers come on top.
- V11 measures peak resident memory through a write and a restart.
- The machine has 251 GiB, so serial runs fit.

## 9. Order of work

**Each phase freezes its own pre-run record** before its first output, archived with the source tree: references, expected rows, failure controls and uncertainties (§7). Draft 2.0 froze one record before DP4, which was too late for the controls of DP2 and DP3.

| Phase | Work | Release evidence | Predecessor |
|---|---|---|---|
| DP0 | Stage A scored and reported, with any limitations. Owner decisions on design A and, with the stage B go-ahead, on the shared quiet-state interface (DA-10) | Decision record; frozen scope, expected rows, source and reference identities | — |
| DP1a | Inside stage B work, before its first use of subtraction: the minimal generic N11 (quiet reference with its callbacks, magnetic faces and edge voltages; restart from the quiet identity; subtraction at the faces only; the combined energy variable with one potential moment; the effective and the raw ledger; the shared mass and tag flux; the taps of the boundary audit). Its pre-run contract fixes the stored energy and the audit definitions before any output | On the stage B wind: the quiet equilibrium preserved; a small pulse launched; a deliberately wrong reference rejected; a restart rebuilds the reference from the quiet identity; the energy and ledger identities of V2g, with the duplicate-gravity fault; the one-face donor test of V2e, with or without a tagged cap. If stage B's tagged cap uses subtraction, also the small shared-flux check of V2e: uniform fractions, one corrected face, a restart and the doubled-correction fault | DP0 |
| DP1b | The rest of stage B, its gates unchanged; then an inventory of exactly which gravity, heating, subtraction, archive, restart and tracking interfaces its gates exercised | Stage B gates; interface inventory | DP1a |
| DP2 | Robustness N4 and N5, with independent controls, on fixed slab or prescribed boundaries (N9 comes in DP3) | V4a–d; the generic N11 regression repeated, including quiet counterparts at corrected faces | DP1b |
| DP3 | AM0 and AM1 input files frozen; the base law of N9 with its frozen band, conditioning limit, jump limit and iteration limit; independent references (AM1 quadrature, 1-D radial code, linear boundary analysis), each declared certified or estimated | V1, V2a–g (V2d on AM1), V3a–d; the boundary-adjacent N4/N5 cases repeated with N9 | DP2 |
| DP4a | N12; Cartesian, curved-surface and onset fixtures, including the angular-support fixtures; the archive cadence set from the 1-D reference speed and frozen; the positive control and the DR2 shape and amplitude frozen; then the 200-step timing pilot of a driven AM1 case (DR2 initial data, not scored) before any campaign | V9a–d; V11 pilot | DP3 |
| DP4b | DR2, DR1, radial controls, the positive onset control, localized comparison; the quiet reference measured | V8b, V8a, V12a–c, full V11 measurements; V14 (DIAGNOSTIC). V8c is not a predecessor | DP4a |
| DP5 | Efficiency by measurement: N7 if the measured cost justifies it; N8 only after a separate justification | V6 (V7) | DP4b |
| DP6 | N3, which may proceed after DP3 independently of DP4 and DP5, with the stencils of V5d classified as identity or truncation before any output; then DR3, static and then launched | V5a–d, V8c, then V8d | DP3 (N3); DP4b (DR3 launch) |
| DP7 | Offline record writer N10, after tracking is verified; the continuation separately | V13a; then V13b | V9b (DP4a) for V13a; V12c (DP4b) for V13b |
| DP8 | Cross-code comparison with Athena++ | V10 | Inputs frozen before DP4b output |

Every modified mode is carried through the restart and ledger checks. A build without the solar pack repeats the generic tests.

**Deferred, each needing its own decision:**
- level 1 threads with conduction, radiative loss and a heating law (with super time stepping or a semi-implicit step);
- the AM2 ambients: balanced, closed-field and strong-field;
- refinement with constrained transport;
- N8 multirate stepping;
- rotation;
- parallel execution;
- event use;
- any SEP reader of the offline record.

**Release only the supported result.** A run can show propagation, show no regular fast shock on a stated interval, or leave onset unresolved; each is reported as such. An unresolved shock or an unavailable continuation cannot support SEP injection. An evaluated gate outside tolerance remains a failure.

## 10. Risks and limitations

1. **Symmetry.** The ambient and the driver must be symmetric about the CME axis.
   - There is no Parker spiral. At the hand-off radii the endpoint estimate of the omitted angle is 3.3° and 5.9°, but no domain-wide bound is established.
   - There are no streamers, and no active-region geometry that is not symmetric about that axis.
   - Event attribution is withheld, as in v3 §2.
2. **The branch at the nose.** On the axis a switch-on shock is impossible, and intermediate or other non-fast jumps may form there in the switch-on regime. The axial product may then be unavailable while the flanks are usable (§4.8).
3. **Single-polarity open ambient first.** Balanced, closed-field and strong-field ambients each need an equilibrium study (AM2). Until then active-region conditions are not represented.
4. **Prescribed base at 1.05 R☉.**
   - There is no response from the transition region or chromosphere.
   - Line-tying in coronal plasma is an approximation.
   - The base absorbs compressive waves (draft 5.0). Draft 4.0's fixed pressure reflected them with coefficient −1, and the transition region below the base would return most of a wave after a delay. The three are not compared here.
   - Base density and temperature are uncertain.
   - Sensitivity to basal reflection (V3c) and to base height (V14, with bases below and above the default) is tested (DA-02).
   - Formation heights depend on the Alfvén-speed profile, so results are parameter studies, not single runs.
5. **Flares are outside design A.** The standard flare geometry, a current sheet above the polarity inversion line, is not symmetric about the radial axis. Flare energy release needs 3-D, resistivity, conduction and radiation. AWSoM-R already provides 3-D event calculations with threads at 1.05 R☉, magnetogram fields and EEE flux ropes.
6. **N3 is the largest implementation risk.** It requires energy consistency with constrained transport in curvilinear coordinates and a change of the face-solver data.
7. **Equilibrium subtraction.** The existing interface cannot be used with a perturbation, or with tags, until N11 exists. N11 is therefore proposed at the start of stage B work (DP1a), subject to the owner's decision (§3, DA-10). It subtracts once, at the faces; the cellwise path is not combined with it. With gravity the stored energy is the parent's combined variable, so gravity also enters once.
8. **Cost and output figures are modelled,** now with the solver's time-step rule. V11 measures the real throughput, step, memory and output size before any campaign.
9. **The continuation is lossy** and loses interactions beyond R_h. Its error is measured only within the MHD domain (V13b). It may be unavailable on the axis.
10. **The onset widths may be out of reach on the coarsest mesh.** Then onset is unresolved at the declared widths and V12b fails; no limit is relaxed afterwards.
11. **A reference can cost more than the run it judges, and may still not decide it.** The 1-D reference of V8 has a planning target of about 52 km at 1.5 R☉. That target promises no decision: whether convergence can be decided depends on the measured gap between levels (it must exceed 104 km). A guaranteed order decision needs ε_ref ≤ 0.05 d_min. An estimated reference can carry a bias that its own convergence cannot show.
12. **The base law is new in draft 5.0.** Its properties are shown by linear analysis and four finite-amplitude examples, not by a solver run. The nonlinear iteration, the band and the limits are untested until DP3; V3c and V3d decide. It also changes the compressive response of the base (risk 4).
13. **Slowly growing patches.** Without interpolation the angular bracket alone exceeds 60 s on the coarse mesh for a patch that grows more slowly than 0.012°/s. Such an onset is unresolved at the declared widths on that mesh, and V12b fails.

## 11. Decisions for external reviewers

The four reviewer columns summarize `DESIGN_A_CORONAL_SHOCK_REVIEW_v1.md` to `_v4.md`. None is an approval; the second review notes that the first column should not be read as approval of new limits. The fourth review retains the architecture and the phase order. It asks that the stage B energy and audit definitions be settled before DP1a is frozen, and the base law before DP3. The owner column records the decisions of 20 December 2026 (DECISIONS item 24). The owner's message read: "yes; add 1.012 base sensetivety to V14; keep 1.05 as the detault target base; i accept your recommendations and agree with item 21". The decisions authorize no implementation now, and they are not the stage B go-ahead.

| # | Question | Implementer's recommendation (drafts 5.0 and 5.1) | Review v1 | Review v2 | Review v3 | Review v4 | Owner decision |
|---|---|---|---|---|---|---|---|
| DA-01 | Is symmetry about the CME axis acceptable for the intended questions on shock formation and propagation? | Yes, for controlled studies, with the axial limitation and the off-axis branch tests of §4.8; no Earth-connection claim | Conditional yes, on those terms | Retain, subject to the corrections of review v2 | Retain, applying findings 3–4 | Retain the controlled axisymmetric domain | Accepted, 20 Dec 2026 |
| DA-02 | Base at 1.05 R☉ with prescribed values (level 0) first, threads (level 1) later? | Yes; a conducting base with the reservoir Riemann trace corrected to line-tying (§4.4). It absorbs compressive waves, where draft 4.0 fixed the pressure; reviewers are asked to judge that change. Basal reflection measured in V3c; base height in V14 after V2f, with bases at 1.012, 1.05 and 1.103 R☉; formation outside 1.2–2 R☉ allowed, unsupported times censored | Yes for level 0, on those terms | Retain; name a row for the base-height check | Retain, applying findings 3–4 | Accept the reservoir concept; revise transitions and conditioning before DR1 qualification | Accepted provisionally, 20 Dec 2026: the base law is adopted subject to a reviewer's opinion and to V3c and V3d; the fallback is the fourth review's minimum remedy. 1.05 R☉ stays the default base; V14 gains a base at 1.012 R☉ |
| DA-03 | Whole sphere rather than a cone? | Whole sphere, both poles tested; N7 optional and qualified against the full update | Yes, on those terms | Retain | Retain, applying findings 3–4 | Retain, both poles | Accepted, 20 Dec 2026 |
| DA-04 | Ambient: AM0, then a fully specified quiet AM1; strong-field ambients after a separate equilibrium study (AM2)? | Yes, with the AM1 pressure anchored at a fixed radius | Conditional yes: AM0, then quiet AM1; a separate strong-field equilibrium; AM2 deferred | Retain; require the matched extension; the input files are planned deliverables | Retain, applying findings 3–4 | Retain AM0, then the anchored AM1; keep AM2 separate | Accepted, 20 Dec 2026 |
| DA-05 | Drivers: DR2 (thermal pulse) after N11, then DR1 after N9; DR3 after N3 and V8c; GL98 and TD99 not used? | Yes; DR1 specified as the history of one reservoir state that carries the parent's velocity law; DR3 launch is a separate row (V8d) | Yes with that sequencing | Retain | Retain, applying findings 3–4 | Accept the DR2-first sequence; keep V14 diagnostic | Accepted, 20 Dec 2026 |
| DA-06 | Offline record at 20 R☉ (primary) and 10 R☉ (sensitivity); continuation tested on withheld in-domain data first? | Yes. The record (V13a) is releasable on its own; the continuation (V13b) is separate and may be unavailable | Conditional, on those terms | Release only the offline record under this scope | Retain | Keep the independent offline export | Accepted, 20 Dec 2026 |
| DA-07 | Outer boundary at 30 R☉, each wind admitted separately, margin checked at every face and stage, with an extension run; static controls with their own boundary? | Yes; the extension appends faces and keeps the anchored ambient (V2f) | Conditional, on those terms | Retain | Retain, applying findings 3–4 | Retain the matched extension | Accepted, 20 Dec 2026 |
| DA-08 | Order of numerics: N11 first (DP1a); N4/N5; measure the quiet reference; N3 independent of N7/N8 and required before strong-field use; N8 deferred until justified? | Yes, as in §9: N11 in DP1a with subtraction at the faces only, the combined energy variable, two ledgers and the entry-by-entry audit; N4/N5 on fixed boundaries in DP2, the boundary-adjacent cases repeated with N9 in DP3 | Revise the order as stated | Retain, with the repaired dependency table | DP1a, after the stage A report and the owner's decision; settle the flux and ledger contract first; DP2 on fixed or prescribed boundaries | Keep the generic N11 work in DP1a, subject to the stage A report and the stage B decision; put findings 1–2 into the pre-run contract; keep the later mixed-stencil and restart checks | Accepted, 20 Dec 2026 |
| DA-09 | Are the oracles and proposed limits of §7 adequate? Should V10 vote? | Rows revised again: one stored energy and two ledgers (V2g); an entry-by-entry boundary audit; references declared certified or estimated, and 0.05 d_min for a guaranteed order; decisions on interval endpoints; identity and truncation stencils separated in V5d; V10 DIAGNOSTIC, its inputs and times fixed before DP4b | Revise tests; keep V10 diagnostic | Revise the rows; keep V10 diagnostic | Classify the V4c checks and V5c; V4d oracle a mixed stencil; V10 diagnostic | Keep V10 diagnostic; resolve the uncertainty rules and the identity cases (findings 4 and 6) | Accepted, 20 Dec 2026: the §7 limits are the design's limits; values left to a phase's pre-run record are frozen there. V10 stays DIAGNOSTIC |
| DA-10 | Design A as a separate phase after stage B? | Yes. The minimal generic N11 is the one shared prerequisite moved into stage B work, before its first use of subtraction and only after the owner's go-ahead; stage B's gates unchanged; V2g and the one-face donor test in DP1a, and a small shared-flux check if stage B's tagged cap uses subtraction. If stage B needs N4/N5, record it before output, default them off, rerun affected predecessor tests | Separate phase, on those terms | Move only the shared prerequisite into the separately authorized stage B work | DP1a, with a small shared-flux check if stage B's tagged cap uses subtraction | As DA-08 | Accepted, 20 Dec 2026. It takes effect only with the stage B go-ahead, after the stage A report |
| DA-11 | Offline record first; any SEP reader a separate AMPS-side decision with its own contract and verification? | Yes | Yes, separate decision, after R5 | Release only the offline record under this scope | Retain | Keep the synthetic-only continuation | Accepted, 20 Dec 2026 |
| DA-12 | Keep the exclusions of item 20, term 6 (serial, non-rotating, no AMPS linkage, no SEP reader or particles, no event use)? | Yes | Yes | Retain | Retain | Keep the current exclusions; no event, SEP or production claim | Accepted, 20 Dec 2026 |
| DA-13 | Maximum width of the onset envelope (§4.8) and the science resolution it serves | At most 60 s and 0.05 R☉ for the outer envelope; 20 s persistence; bracket endpoints localized to accepted steps in every variant; the angular width by bracketed edges, with interpolation only under the stated conditions; the shifted mesh with both polar faces fixed; archive cuts every 10 s and 5 s, each with a half-interval shift, as an independent variation; cadence, positive control and driver frozen before the DP4a pilot | Asked for a predeclared width in seconds and metres; no value given | 60 s and 0.05 R☉ (34.8 Mm) as proposed engineering budgets; 10 s and 5 s cuts; 20 s persistence | Retain the widths and persistence; resolve sampling with V9d before V12; freeze the driver shape and amplitude before the DP4a pilot | Retain the physical limits and the accepted-step clock; add the angular-support fixture before the pilot | Accepted, 20 Dec 2026: 60 s, 0.05 R☉ and 20 s are kept; no limit is relaxed for a slowly widening patch |

## 12. References

- Balsara, D. S. (2001). Divergence-free adaptive mesh refinement for magnetohydrodynamics. *J. Comput. Phys.* 174, 614.
- Borovikov, D., et al. (2018), cited in `EEE_ModMc18.f90` for the uniform-field subtraction of the spheromak model.
- De Sterck, H., & Poedts, S. (2000). Intermediate shocks in three-dimensional magnetohydrodynamic bow-shock flows with multiple interacting shock fronts. *Phys. Rev. Lett.* 84, 5524.
- Gibson, S. E., & Low, B. C. (1998). A time-dependent three-dimensional magnetohydrodynamic model of the coronal mass ejection. *ApJ* 493, 460.
- Gopalswamy, N., et al. (2013). Height of shock formation in the solar corona inferred from observations of type II radio bursts and coronal mass ejections. *Adv. Space Res.* 51, 1981; arXiv:1301.0893.
- Lemaster, M. N., & Stone, J. M. (2009). Dissipation and heating in supersonic hydrodynamic and MHD turbulence. *ApJ* 691, 1092 (first-order flux correction).
- Leblanc, Y., Dulk, G. A., & Bougeret, J.-L. (1998). Tracing the electron density from the corona to 1 AU. *Solar Physics* 183, 165.
- Lin, J. (2006), cited in `EEE_ModMc18.f90` for the image dipoles of the spheromak model.
- Lionello, R., Linker, J. A., & Mikić, Z. (2009). Multispectral emission of the Sun during the first whole Sun month. *ApJ* 690, 902 (v3 reference [10]).
- Meyer, C. D., Balsara, D. S., & Aslam, T. D. (2014). A stabilized Runge–Kutta–Legendre method for explicit super-time-stepping of parabolic and mixed equations. *J. Comput. Phys.* 257, 594.
- Mignone, A., et al. (2007). PLUTO: a numerical code for computational astrophysics. *ApJS* 170, 228.
- Mignone, A., et al. (2012). The PLUTO code for adaptive mesh computations in astrophysical fluid dynamics. *ApJS* 198, 7 (Appendix B: shock flagging); arXiv:1110.0740.
- Mignone, A., & Del Zanna, L. (2021). Systematic construction of upwind constrained transport schemes for MHD. *J. Comput. Phys.* 424, 109748 (v3 reference [4]).
- Minoshima, T., & Miyoshi, T. (2021). A low-dissipation HLLD approximate Riemann solver for a very wide range of Mach numbers. *J. Comput. Phys.* 446, 110639.
- Powell, K. G., Roe, P. L., Linde, T. J., Gombosi, T. I., & De Zeeuw, D. L. (1999). A solution-adaptive upwind scheme for ideal magnetohydrodynamics. *J. Comput. Phys.* 154, 284.
- Rosenbluth, M. N., & Bussac, M. N. (1979). MHD stability of spheromak. *Nuclear Fusion* 19, 489.
- Sokolov, I. V., et al. (2021). Threaded field-line model for the low solar corona powered by the Alfvén wave turbulence. *ApJ* 908, 172.
- Steinolfson, R. S., & Hundhausen, A. J. (1990). MHD intermediate shocks in coronal mass ejections. *J. Geophys. Res.* 95, 6389.
- Stone, J. M., Tomida, K., White, C. J., & Felker, K. G. (2020). The Athena++ adaptive mesh refinement framework. *ApJS* 249, 4 (v3 reference [6]).
- Stone, J. M., et al. (2024). AthenaK: a performance-portable version of the Athena++ AMR framework. arXiv:2409.16053.
- Tanaka, T. (1994). Finite volume TVD scheme on an unstructured grid system for three-dimensional MHD simulation of inhomogeneous systems including strong background potential fields. *J. Comput. Phys.* 111, 381.
- Tarr, L. A., et al. (2023). Simulating the photospheric to coronal plasma using magnetohydrodynamic characteristics I: data-driven boundary conditions. arXiv:2311.02281.
- Tóth, G., & Roe, P. L. (2002). Divergence- and curl-preserving prolongation and restriction formulas. *J. Comput. Phys.* 180, 736.
- van der Holst, B., et al. (2014). Alfvén Wave Solar Model (AWSoM): coronal heating. *ApJ* 782, 81.
- Vršnak, B., et al. (2013). Propagation of interplanetary coronal mass ejections: the drag-based model. *Solar Physics* 285, 295.

**Evidence for this document:**
- `test_output/axisymmetric_mhd/design-a-20261219/`: draft 1.0's cost model and its outputs, unchanged.
- `test_output/axisymmetric_mhd/design-a-review-response-20261219/`: the corrected sizing and the independent checks of the first review.
- `test_output/axisymmetric_mhd/design-a-review-v2-response-20261219/`: the independent checks of the second review, the tag toy and the output estimates.
- `test_output/axisymmetric_mhd/design-a-review-v3-response-20261219/`: the independent checks of the third review: the face-subtraction toy, order bounds, boundary ranks, base-height fluxes, sampling envelopes and fast-branch thresholds.
- `test_output/axisymmetric_mhd/design-a-review-v4-response-20261219/`: the independent checks of the fourth review: the energy forms and the two ledgers, the audit example, the base law and the target lists it replaces, reference budgets, the angular-width estimators and the induction identities.
- `test_output/axisymmetric_mhd/design-a-base-height-20261220/`: planning numbers for the three bases of V14 (draft 5.1).
- `/data/vtenishe/codes/README.md`: Athena++ installation, verification and throughput.
- `/data/vtenishe/Moon-SWMF/SWMF`: the BATS-R-US source and parameter files cited in §§4–6.
