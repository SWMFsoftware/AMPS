# Design A: an axisymmetric CME-shock calculation from 1.05 R☉ with the AMPS MHD library

**External review document · Draft 2.0 · 19 December 2026**

**Status: PROPOSED. Not approved. Nothing in it is implemented.**
- Draft 2.0 answers the technical review `DESIGN_A_CORONAL_SHOCK_REVIEW_v1.md` (SHA-256 `9c1a6071cc98704738065f42c96864aba93c0ad5c76ba7c17ca2ed07b018e357`). The point-by-point answer is in `DESIGN_A_CORONAL_SHOCK_REVIEW_RESPONSE_v1.md`.
- Draft 1.0, `DESIGN_A_CORONAL_SHOCK_PROPOSAL_v1.md` (SHA-256 `2723b4d39d2d21fdef2705b40eb6ac84d063cc161ce1ad75ee4ec4fc36e511cd`), is kept unchanged as the reviewed text.
- It changes neither the stage A gates (DECISIONS item 21) nor the terms of part 2 (item 20).
- It does not change the parent proposal `AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md` (draft 3.1, SHA-256 `f61e8633e5ffbb66e20f2da64e1d6a9f64e8b03b567ba9b81d270d715e19b88b`).

**Decision requested.** Recommend whether the owner should authorize design A, after the stage A report, as the next extension of the general library. Design A is a two-dimensional axisymmetric (2.5D) calculation of CME-driven shock formation and propagation:
- from a coronal base at 1.05 R☉ to an outer boundary at 30 R☉;
- over the whole sphere;
- symmetric about the CME axis;
- writing an offline shock record at 10–20 R☉ for a later, separately decided continuation.

Section 11 lists the questions for reviewers (DA-01 to DA-13), now with the first reviewer's recommendations.

**Who asked for it.** The owner asked on 19 December 2026 for this design, with the base at 1.05 R☉, to be written for external review. The owner also stated two standing requirements:
- the library must stay general-purpose;
- its immediate application is CME-driven shock formation and dynamics in the solar corona.

## What changed from draft 1.0

| Review finding | Change in draft 2.0 | Sections |
|---|---|---|
| R1. A tracked compression may not be a fast shock | A front is admitted as a fast shock only by the full jump and ordering conditions with resolved margins. Formation is an onset bracket from a localized test. Intermediate, sub-fast and unresolved fronts are reported as such | §4.8, N12, V9, V12 |
| R2. Equilibrium subtraction can hold the eruption still | The quiet reference state is separate from the initial state. The parent's two-run pulse test is restored, with a launch test | §3, §4.6, N11, V2 |
| R3. Boundary data differ by flow regime | Face data by characteristic projection at both stages, per regime | §4.4, §4.5, N9, V3 |
| R4. Physical inputs not fixed; strong field not solenoidal; outer-boundary statement wrong | Ambients frozen as input files. A strong-field ambient needs its own equilibrium. The outer-boundary margin is corrected. The spiral statement is restricted to the hand-off radii | §2.1, §4.3, §4.5 |
| R5. The SEP interface cannot hold an evolving surface | An offline shock record first; any SEP consumer later; a withheld-continuation test | §2.1, §4.7, N10, V13 |
| R6. Shock flag and fallback underspecified | N4 definition frozen; N5 algorithm specified; V4 stated in fast Mach numbers | §5, V4 |
| R7. Split-field energy not closed | The conservative energy equation is stated; V5 revised | §5, V5 |
| R8. Spheromak force balance not defined | Total-field specification; a matched static spheromak before any launch | §4.6, V8c |
| R9. Memory and time optimistic | Both corrected. N7 optional, N8 deferred until measured cost justifies it | §5, §8, V6, V11 |
| Also | The stage A carry-over statement corrected against DECISIONS items 21 and 22 | §3, §5 |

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
1. a coronal base at 1.05 R☉ with boundary data set per flow regime;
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

The work is in phases DP0–DP8 (§9). After the stage A report and stage B (DP0–DP1):
1. the robustness devices and the quiet-state separation (DP2);
2. the boundary regimes and the frozen ambients AM0 and AM1 (DP3);
3. the thermal pulse, then the inflow driver, with the localized formation test (DP4).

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
| 1.01 R☉ | Low corona, about 7000 km up | Same as 1.05 R☉; base values less certain | Not proposed |
| **1.05 R☉** | Low corona | Prescribed base values (level 0) or field-line threads to the chromosphere (level 1, deferred) | **Proposed** |

- **Observed formation heights.** Metric type II bursts in 32 events of cycle 24 began with the CME leading edge at about 1.2–2 R☉ (Gopalswamy et al. 2013). These are observational proxies used here to plan resolution. Design A does not require a simulated onset inside that range: formation outside it, or none, is a result.
- **Scale height.** At 1.05 R☉ the gravitational scale height at 1–2 MK is about 0.08–0.16 R☉ (mean molecular weight 0.6).
- **Resolution.** The logarithmic mesh resolves it with about 25–50 cells at 1024 θ cells (Δr = 3.2 × 10⁻³ R☉ at the base), so no stretched radial mesh is needed.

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
  - *`subtract_equilibrium`* exists in the code but stores the operator of the initial state (MANUAL §11.2). Any perturbation present in the initial data would therefore be held fixed. Design A cannot use it as it stands (N11).
- **Relation to stage B.** Design A reuses two stage B deliverables: the gravity and heating callbacks with the verification wind (v3 §8), and the shock, contact and sheath tracker (v3 §13).
  - Stage B evidence counts only for interfaces its gates actually exercised. Phase DP1 lists them (§9).
  - If stage B needs N4 or N5, that is recorded before any output. The features default to off, and the affected predecessor tests are rerun (DA-10).
  - Stage B's own domain (2.5–50 R☉, hemisphere, superfast driven inflow) is not changed by this document.
- **Gates.** Every limit in §7 is proposed. As in item 20, term 4: the implementer lists the gates; the owner or a second reviewer approves them before any solver output of design A is produced; the implementer does not approve them.

## 4. Physical model

### 4.1 Geometry, symmetry and frame

- **Frame.** Sun-centred, inertial and non-rotating. The polar axis of the solver is the CME axis. A stored orthonormal triad maps solver components to heliocentric inertial coordinates (v3 §2).
- **Domain.** r ∈ [1.05, 30] R☉ and θ ∈ [0, π], with axis boundaries at θ = 0 and θ = π. The radial faces are logarithmic and the θ faces uniform, giving square cells (Δr = rΔθ).
- **Resolution ladder.** 512, 1024 and 2048 θ cells (546, 1093 and 2185 radial cells). Shifted angular meshes or sampling phases are added for the formation test (V12).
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
  - the density coefficients, Ṁ, p_out and GM☉;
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
p(r)=p_\mathrm{out}+\int_r^{R_\mathrm{out}}\left(\rho v_r\frac{dv_r}{ds}+\frac{\rho GM_\odot}{s^2}\right)ds,
$$

$$
Q(r)=\frac{1}{\gamma-1}\left[v_r\frac{dp}{dr}+\frac{\gamma p}{r^2}\frac{d(r^2v_r)}{dr}\right].
$$

- **Exact steady state.** Transverse components vanish, and a radial field exerts no force. The state is therefore an exact steady solution with source Q(r). It passes smoothly through its sonic and Alfvén points. Q(r) may take either sign: it is a manufactured source, not a heating model.
- **The density law and Ṁ, not p_out alone, set the temperature profile.**
  - Example: the Leblanc density with 400 km/s at 1 AU and T = 1.5 MK at 30 R☉ gives T = 1.94 MK at 1.05 R☉, 2.10 MK at 5 R☉ and 0.92 MK at 15 R☉.
  - No choice of p_out keeps this example within 1–2 MK. It would need T(30 R☉) ≤ −5.2 MK to bring 5 R☉ down to 2 MK, but ≥ 1.85 MK to keep 15 R☉ at or above 1 MK.
  - "About 1–2 MK" is therefore descriptive, not a constraint. If a hard range is wanted, the density law or Ṁ is changed analytically before the file is frozen.
- **Single polarity.** B_r has one sign on the whole sphere, so the field has net flux through every sphere (a monopole). It is divergence-free in the shell. It is a manufactured shell test, not a full-Sun ambient; v3 §8 likewise requires balanced polarities and supported current sheets for a full Sun.
- **Admission.** An AM1 input is admitted if:
  - the pressure is positive everywhere;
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

**Counting.** Take a radial field with v_A > a and outward flow u at the base. The number of characteristics entering the domain is:
- 4 for 0 < u < a (entropy, forward slow, forward Alfvén and forward fast);
- 5 for a < u < v_A;
- 7 for u > v_A.

At equality the neutral modes are recorded separately.

| Regime | Declared data |
|---|---|
| AM0, and the static dipole control of V5a | Analytic equilibrium ghost states at both radial boundaries, hydrostatic face balance and zero tangential electric field. Perturbations leave through a declared rule. Zero-speed (entropy) modes are handled explicitly. No outflow requirement |
| AM1 base, 0 < u < c_slow | Four constraints: density, pressure and the two velocity components perpendicular to the field. The field-aligned velocity follows from the outgoing compatibility relations. A copied ghost value must not become a fifth imposed value. Rank and conditioning are tested at an exactly parallel field |
| DR1 ramp and decay | A reservoir state projected on the incoming modes at both stages; outgoing amplitudes from the interior. Declared: the tag of the inflow, the zero-speed tolerance, and the behaviour at the 4 → 5 → 7 transitions, at degeneracies and at flow reversal. If the boundary solve has no solution, the step is rejected |
| Outer boundary of AM1 | All characteristics outgoing, with a resolved positive margin at every face and stage (§4.5) |

**Electric field and flux.**
- **Base.** For AM0 and AM1 the tangential voltage on the base edges is zero: the base is line-tied and perfectly conducting. Each base face's radial flux changes only through the voltages on its two edges, so it stays exactly fixed.
- **Emergence (DR4, deferred).** A prescribed voltage must be consistent with Faraday's law.
- **AWSoM comparison.** AWSoM's ghost-cell rules (`ModUserAwsom.f90`) copy the field-aligned velocity, reflect the other components, set the radial perturbation field to zero and let the tangential field float. Design A imposes the same four quantities, but through the characteristic projection rather than a ghost copy.

**Level 1, threads (deferred).** Each base cell is joined by a 1-D field-line thread to the chromosphere. The thread carries heat conduction, radiative cooling and heating, and supplies the base pressure and temperature, as in AWSoM-R (Sokolov et al. 2021; §6). In 2.5D this is only one thread per base cell, about 1024. It requires the thermodynamics of v3 B3 item 4 and is proposed separately (DA-02).

### 4.5 Outer boundary at 30 R☉

- **Superfast outflow.** Every characteristic leaves the domain.
- **The admission test uses the normal fast speed** from the full directional eigenvalue of the evolving state. For a radial field this is max(a, v_A).
  - In the quiet ambient of §8 the margin is only +7 km/s at 20 R☉ (wind 387.5 against 380.5 km/s) and +139 km/s at 30 R☉.
  - Draft 1.0 wrongly concluded that a boundary at 20 R☉ would be sub-fast: it compared the wind with the maximum fast speed over directions, 423 km/s.
  - 30 R☉ is kept, for margin and to keep the hand-off away from the boundary.
- **Every face and stage.** The margin is checked there, and the worst location and time are kept.
- **If inflow persists,** the supported interval ends there: halving the time step cannot repair a sub-fast exterior. A run with a larger domain tests the boundary's influence (v3 §8).
- **The active-region case has no demonstrated superfast exit** (§4.3, AM2).
- **The hand-off radius** (≤ 20 R☉) is a separate, interior choice.

### 4.6 Eruption drivers

Every driver is symmetric about the CME axis.
- **Quiet state first.** Every driver is applied to a quiet state that is stored separately from the initial state (N11).
- **Frozen record.** Before any output, each driver's record is frozen: energy or flux history, support and width, time law, end time, tag, output cadence and the named rays of §4.8.

| ID | Driver | Purpose | Notes |
|---|---|---|---|
| DR2 (first) | Thermal over-pressure δp added to the quiet state at t = 0 as a smooth, resolved bump in (r, θ). A θ-independent shell version is used for V8b | Simplest blast-type driver | No magnetic driver. There is no material edge; the tracer marks none. The injected energy ∫δp dV/(γ−1) is recorded |
| DR1 | Finite inflow of tagged material through the base over a cap of half-angle 25–45°, with the smooth time envelope of v3 §9.4. A θ-independent version is used for V8a | Continuity with stage B; separates a prescribed ejection from the emergent shock | Its ramp starts from the sub-slow base and passes through the characteristic changes of §4.4. Boundary work is recorded separately from the initial perturbation |
| DR3 | Force-free spheromak (Rosenbluth & Bussac 1979) on the CME axis | Magnetic driver with internal field and a sheath | Specified as **total** fields inside and outside, plus the perturbation the solver adds. A matched static solution in a uniform exterior field is verified first (V8c); the velocity pulse comes after, and its energy is recorded as a driven experiment |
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
2. **Contents.**
   - Run-level fields:
     - physical clock and epoch;
     - SI units;
     - the inertial triad and angle convention;
     - source and configuration hashes.
   - For each output cut:
     - the outward normal and the normal speed;
     - the signed field;
     - both reconstructed states and the jump residuals;
     - the branch classification of §4.8;
     - event or track identifiers;
     - masks and uncertainties.
   - For a radial graph r = r_s(θ, t) the normal speed is V_n = (∂_t r_s)/√(1 + (∂_θ r_s / r_s)²). On a flank, radial and normal speeds differ.
   - Missing, split and merged patches are kept.
3. **Consumer.** Either a separate shape-preserving reader, decided later, or an explicitly lossy fit to the provider's sphere or cap with a data-driven radius history.
   - The fit declares:
     - its objective and angular weights;
     - the mapping into the Parker ambient and the field polarity;
     - the admissible jumps;
     - the wind and drag law, for example Vršnak et al. (2013), with parameter bounds;
     - the treatment of an unidentifiable drag coefficient.
   - Missing sectors are never bridged by artificial connections.
4. **Withheld-continuation test (V13).**
   - Fit only through 10 R☉, predict 10–20 R☉, and compare with the withheld MHD history.
   - Repeat beyond 20 R☉ on a run that continues far enough, with an outer-domain check.
   - A continuation-error budget is frozen before fitting. Jumps in the field and plasma states at the switch are reported.
   - The extraction tolerances of V9 alone cannot certify this extrapolation.

The first deliverable is the offline record and an independent audit of it. SEP ingestion, particle transport and event attribution stay behind their own decisions.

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

**Onset.**
- **The bracket** runs from the last resolved absence to the first qualifying patch that persists for a fixed physical duration (two nominal output intervals) and is unchanged when the output cadence halves. Its time, height and angular support are recorded.
- **A qualifying patch** covers at least three cells of the coarsest scoring mesh, with that angular width held fixed on refinement.
- **Where:** first anywhere, first on the axis and first on each named ray are reported separately.
- **Limits of the report:**
  - If the first usable output already holds a shock, only an upper bound on the onset time is reported.
  - Missing side fits leave onset unresolved.
  - A resolved absence through the end of the run is a result.
- **Convergence.** Brackets must be nested or mutually compatible under changes of mesh, angular phase, time step, output cadence and outer domain. The maximum bracket width is declared in advance in seconds and metres (DA-13).
- **Propagation** is then scored with the v3 §16 limits (V12).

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
| N11 | Quiet state separate from the initial state | v3 §8 two-run pulse test | Without it, subtraction holds an initial perturbation still (§3) | M |
| N12 | Formation and branch classifier (§4.8) | v3 §13 tracker and fast-shock admission | Decides whether a front is a fast shock, and when it formed | M |

**N3: energy.** Take a static B₀ with ∇·B₀ = 0 and ∇×B₀ = 0, with ℰ = −v × (B₀ + B₁), Φ = −GM☉/r and the full ideal-MHD energy flux F_E. Then the conservative form is

$$
\partial_t(E_1+\rho\Phi)+\nabla\cdot
\left(\mathbf F_E+\rho\Phi\mathbf v-
\frac{\mathcal E\times\mathbf B_0}{\mu_0}\right)=Q .
$$

- **Derivation.** Subtract ∂_t(B₀·B₁)/μ₀ from the full energy equation, using Faraday's law and B₀·∇×ℰ = ∇·(ℰ × B₀) for a curl-free B₀. The background self-energy is constant.
- **Gravity.** If gravitational work is kept as a source, it uses the same mass flux as the continuity equation, so this balance is recovered.
- **Momentum.** The momentum flux and the spherical stresses subtract the static background stress by the same convention.
- **Each face.** The implementation record states how one face B₀, one normal total flux, the Riemann flux in its frame and the edge electric field combine.
- **Discrete audit.** The discrete cross-term residual is audited: continuum cancellation does not ensure discrete cancellation.

**N3: contract changes.**
- The face solver receives B₀ at the face.
- Wave speeds use the full field.
- Fluxes carry the B₀–B₁ cross terms.
- Edge voltages use −v × (B₀ + B₁).

The registered face solvers (the owner's requirement that the Riemann solver is not hard-wired) keep their interface. The split field is supplied through the face state.

**N4: the flag.** The definition is that of Mignone et al. (2012), Appendix B, Eq. B1; any departure is stated.
- **Pressure jump.** Use the thermal pressure. Sum |p_{i+1} − p_{i−1}| / min(p_{i+1}, p_{i−1}) over the two mesh directions. A zone is flagged when the sum is strictly above 5 **and** ∇·v < 0, with ∇·v computed with the spherical metric.
- **Poles and boundaries.** Their parities are stated.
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

**Scoring conventions,** frozen with the expected rows before any output:
- A reference is built and checked before the solver it judges. Each reference records its own error in physical units, and that error must be at most 10⁻³ of the limit it serves.
- A row whose claim is exactness compares bit for bit, or against a stated absolute bound.
- A convergence order is computed only when every error in the ladder exceeds 100 times the reference's own error.
- The ledger scale is the initial domain total of each conserved quantity.
- Comparisons on different meshes use one common physical time.
- Any value not stated here (a seed, an amplitude, a time) is frozen with the expected rows.
- A row whose required behaviour did not occur (for example, no correction was exercised) is not evaluated. It cannot pass.

Mesh ladders use 512, 1024 and 2048 θ cells unless stated.

| ID | Test | Independent oracle | Metric and proposed limit | Predecessor |
|---|---|---|---|---|
| V1a | AM0 with subtraction against the quiet state, 10⁴ steps | Exact hydrostatic profile | max \|v\|/c_s ≤ 10⁻¹²; ledger residual ≤ 10⁻¹² of scale | N1, N11 |
| V1b | AM0 without subtraction, to the same physical end time on every mesh | Same | max \|v\|/c_s falls with order ≥ 1.8 | N1 |
| V2a | AM1 quiet state with subtraction, 10⁴ steps | Exactness: an unchanged quiet state has zero update | State unchanged bit for bit; no order is computed | N1, N2, N9, N11 |
| V2b | AM1 without subtraction, relaxed to a common physical time | Reference code in `reference/` evaluating p(r) and Q(r) by adaptive quadrature | L1 relative error of ρ, v_r, p ≤ 2 × 10⁻³ at 1024, order ≥ 1.8; radial mass flux varies by ≤ 10⁻³; outer margin positive at every face and stage | N1, N2, N9 |
| V2c | The parent's two-run pulse test (v3 §8): one small resolved pressure pulse on AM1 with and without subtraction | The two runs and the independent 1-D radial code | Pulse histories agree, their difference falling with order ≥ 1.8; both converge to the 1-D solution | N11 |
| V2d | Pulse launch | Injected energy ∫δp dV/(γ−1); the initial momentum change −∇δp in the smooth interior | Injected energy within 10⁻¹² relative; initial momentum rate converging with order ≥ 1.8; outward propagation; a restart mid-pulse reproduces the run bit for bit. Fault control: storing the perturbed state as the reference is detected | N11 |
| V3a | Line-tied base | Faraday: zero base voltage | Radial flux of every base face unchanged bit for bit | N9 |
| V3b | θ-independent pressure pulse reaching the base | Independent 1-D spherical radial code | L1 difference ≤ 10⁻³ at 1024, order ≥ 1.8 | N9 |
| V3c | Weak acoustic, entropy and torsional perturbations at each boundary kind | Independent linear characteristic analysis of the declared rule | Reflected and transmitted amplitudes within 10⁻² (absolute) of the analytic coefficients at 1024, converging. The boundary's face mass, tag, energy and magnetic-flux histories equal the ledger to ≤ 10⁻¹² of scale | N9 |
| V3d | A ramp through the 4 → 5 → 7 transitions, a resolved and an unresolved flow reversal, a tangential field, and a fault with missing incoming data | Characteristic counts; fault expectation | Every transition counted and logged; nothing enters without data; the fault rejects the step | N9 |
| V4a | Shock flagging in smooth flow | Stage A smooth-wave rows | Runs without a flag are bit for bit identical to the scheme without N4 | N4 |
| V4b | Grid-aligned strong shock: normal fast Mach number 5 at β = 10⁻² (v_A/a = 10.95), θ_Bn = 45° and 90°, exact downstream branch, a reproducible odd–even seed of 10⁻⁶ in density | Exact jump; symmetry | The alternating-mode amplitude, after subtracting the physical transverse motion, is ≤ 10⁻³ of the density jump and does not grow between two fixed times | N4 |
| V4c | Low-β blast (β = 10⁻³ and 10⁻⁴) to a fixed physical end time, with N5 exercised. Forced corrections across a pole-adjacent stencil and a shared edge. A forced failure of the second stage | Positivity; ledger; an independent first-order update | No non-positive state accepted; ledger residual ≤ 10⁻¹²; flux imbalance ≤ 10⁻¹³ after every step; at least one correction occurs; forced corrections equal the independent update to ≤ 10⁻¹³; the forced failure rolls back time, state, registers and counters | N5 |
| V5a | Dipole B₀ from a flux function, static atmosphere, B₁ = 0 | Exact equilibrium; discrete divergence | max \|v\|/v_A ≤ 10⁻¹² over 10⁴ steps; flux imbalance ≤ 10⁻¹³; the static force residual without subtraction is reported and falls with order ≥ 1.8. Fault control: a mismatched field at one edge is detected | N3 |
| V5b | Linear Alfvén and fast waves on a uniform B₀ (slab) and on a radial B₀ (shell) | Slab: analytic dispersion. Shell: an independently integrated linear radial problem with the same boundaries, its error bounded separately | Phase and amplitude error falls with order ≥ 1.8 | N3 |
| V5c | Uniform field with a parallel gas-dynamic Riemann problem, the field placed in B₀, in B₁ or split; an oblique case with the jump only in B₁ and a common constant field moved between representations; a smooth driven case | Exact Riemann solution | Each representation's L1 error falls on every refinement. The L1 difference between representations, normalized by the jump, is ≤ 10⁻³ at 1024 and falls. The initial-jump limitation (item 20, term 5) is recorded | N3 |
| V6 | Part-steady on and off for a driven AM1 run; the quiet grid with a changing base | Exactness argument of N7 | Canonical physical arrays, the accepted time sequence and conservation totals are identical bit for bit. Whole-archive digests differ by design, because the manifest records the configuration. The fault control is caught | N7 |
| V7 | Multirate on and off | — | Deferred with N8. When proposed: smooth order and conservation gates; a smooth wave and a driven shock crossing band edges in both directions; changed band placement; a forced failure in a fine substep; shock-position, jump and onset stability | N8 |
| V8a | DR1 with θ-independent inflow | Independent 1-D spherical radial code | Pressure-front, material-edge and admitted-shock radius histories, each within 0.5% at 1024 and converging | N9, N11, DR1 |
| V8b | DR2 as a θ-independent shell | Same 1-D code | Pressure-front and admitted-shock histories, as V8a; there is no material edge | N11, DR2 |
| V8c | DR3 static matched spheromak in a uniform exterior field, without image terms, gravity or expansion | Closed form with matched normal field, pressure and magnetic traction; any surface current modelled explicitly | Cell-mean field error ≤ 10⁻³ at 1024; the volume force residual away from any sheet falls with order ≥ 1.8; surface traction and net force are checked separately, as are the centre and pole limits; `EEE_ModMc18` interior values are DIAGNOSTIC | N3, DR3 |
| V9a | Oblique Cartesian MHD jump | Exact Rankine–Hugoniot jump (`reference/`) | Compression within 2%, θ_Bn within 1°, normal speed within 1% at 1024; independent jump roots agree to 10⁻⁸ relative (v3 §13) | N12 |
| V9b | A curved axisymmetric synthetic surface with analytic normals and independently constructed local jumps, labelled as an extraction test | Analytic | Same limits as V9a | N12 |
| V9c | Negative controls: a smooth compressive wave, the two parallel states of §4.8, an equality case, a contact and an unresolved double front | Analytic classification | Every control is classified as declared. Admitting the 10 R☉ state as a fast shock fails the row | N12 |
| V10 | Athena++ on the same idealized problem (AM1 quiet ambient, DR2, no B₀ splitting); inputs and comparison times frozen before DP4 | External, level 4 | Shock radius on the axis at four times, and compression ratio at the nose, within 2%. DIAGNOSTIC unless reviewers make it a vote (DA-09) | V2, V8b |
| V11 | The 200-step timing pilot of a driven AM1 case at 1024, then separate launch, propagation and output segments | — | Measured throughput, time step, peak resident memory through a write and a restart, active fraction, failed attempts, time per accepted physical second and bytes per cut. The projected campaign time is reported before any campaign | V2 |
| V12 | Localized formation: a localized DR1 cap and a localized DR2 pulse with frozen records, a shifted angular mesh or sampling phase, halved time step and cadence, an extended outer domain | §4.8 admission | Onset brackets nested or compatible under every change, with widths within DA-13. Propagation: the last two levels agree within 1% in front and contact radii, 2% in normal speed and compression, 2° in obliquity, 3% in each integrated sheath inventory and 5% in sheath thickness once both surfaces resolve (v3 §16). The V8 and V9 limits are retained | N12, V8, V9 |
| V13 | Offline shock record and continuation | An independent reader; the withheld MHD history | The round trip is exact. Rotated axes, corrupted units and missing tracks are refused or flagged. The withheld 10–20 R☉ prediction of radius, speed, normal, compression, Mach number and connection is within the continuation-error budget frozen before fitting | N10, V12 |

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
- **Files.** Draft 1.0's model and outputs are in `test_output/axisymmetric_mhd/design-a-20261219/`, unchanged. The corrected sizing and the independent checks of the review are in `test_output/axisymmetric_mhd/design-a-review-response-20261219/` (`design_a_cost_v2.py`, `independent_checks.py`, their `.out` files and `SHA256SUMS`).

**Design A domain** (1.05–30 R☉, run until the shock reaches the hand-off radius; solver time-step rule):

| θ cells | Cells | Serial hours, hand-off 10 R☉, quiet / active proxy | Serial hours, hand-off 20 R☉, quiet / active proxy | With part-steady and multirate (20 R☉, modelled) |
|---|---|---|---|---|
| 512 | 2.8 × 10⁵ | 0.38–0.59 / 1.8 | 0.60–0.83 / 3.8 | 0.11–0.13 / 0.46 |
| 1024 | 1.1 × 10⁶ | 3.1–4.7 / 14 | 4.8–6.7 / 31 | 0.86–1.05 / 3.7 |
| 2048 | 4.5 × 10⁶ | 24–38 / 115 | 39–53 / 245 | 6.9–8.4 / 29–30 |

These are 1.3–2.0 times the draft 1.0 values for the quiet ambient and 2.0 times for the active proxy. The active-proxy column sizes cost only: that ambient is not admissible (§4.3).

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

| Phase | Work | Release evidence | Predecessor |
|---|---|---|---|
| DP0 | Stage A scored and reported, with any limitations; external review of draft 2.0; owner decision on design A | Decision record | — |
| DP1 | Stage B after the owner's go-ahead; then an inventory of exactly which gravity, heating, equilibrium-subtraction, archive, restart and tracking interfaces its gates exercised | Stage B gates; interface inventory | DP0 |
| DP2 | Robustness N4, N5; quiet-state separation N11 | V4, V1, V2d | DP1 |
| DP3 | Boundary regimes N9; independent references (AM1 quadrature, 1-D radial code, linear boundary analysis); AM0 and AM1 input files frozen | V1–V3 | DP2 |
| DP4 | A pre-run record is frozen and archived with the source tree before any DP4 output: drivers, references, expected rows, failure controls, uncertainties and the DA-13 widths. Then DR2, DR1 and N12; the quiet reference is measured | V8a, V8b, V9a, V9c, V11, V12 | DP3 |
| DP5 | Efficiency by measurement: N7 if the measured cost justifies it; N8 only after a separate justification | V6 (V7) | DP4 |
| DP6 | N3, which may proceed after DP3 independently of DP5; then DR3, static and then launched | V5, V8c | DP3 (N3); DP4 (DR3 launch) |
| DP7 | Offline record N10. The geometry is tested on manufactured surfaces early; the withheld continuation follows | V9b, V13 | V9b early; V13 after DP4 |
| DP8 | Cross-code comparison with Athena++ | V10 | Inputs frozen before DP4 output |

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
   - Base density and temperature are uncertain.
   - Sensitivity to basal reflection and to base height is tested (DA-02).
   - Formation heights depend on the Alfvén-speed profile, so results are parameter studies, not single runs.
5. **Flares are outside design A.** The standard flare geometry, a current sheet above the polarity inversion line, is not symmetric about the radial axis. Flare energy release needs 3-D, resistivity, conduction and radiation. AWSoM-R already provides 3-D event calculations with threads at 1.05 R☉, magnetogram fields and EEE flux ropes.
6. **N3 is the largest implementation risk.** It requires energy consistency with constrained transport in curvilinear coordinates and a change of the face-solver data.
7. **The existing equilibrium-subtraction interface** cannot be used with a perturbation until N11 exists. This also affects stage B's pulse test (§3).
8. **Cost figures are modelled,** now with the solver's time-step rule. V11 measures the real throughput, step and memory before any campaign.
9. **The continuation is lossy** and loses interactions beyond R_h. Its error is measured only within the MHD domain (V13).

## 11. Decisions for external reviewers

The reviewer column summarizes `DESIGN_A_CORONAL_SHOCK_REVIEW_v1.md`. The owner column is untouched.

| # | Question | Implementer's recommendation (draft 2.0) | Reviewer recommendation (review v1) | Owner decision |
|---|---|---|---|---|
| DA-01 | Is symmetry about the CME axis acceptable for the intended questions on shock formation and propagation? | Yes, for controlled studies, with the axial limitation and the off-axis branch tests of §4.8; no Earth-connection claim | Conditional yes, on those terms | |
| DA-02 | Base at 1.05 R☉ with prescribed values (level 0) first, threads (level 1) later? | Yes; test sensitivity to basal reflection and base height; formation outside 1.2–2 R☉ allowed, unsupported times censored | Yes for level 0, on those terms | |
| DA-03 | Whole sphere rather than a cone? | Whole sphere, both poles tested; N7 optional and qualified against the full update | Yes, on those terms | |
| DA-04 | Ambient: AM0, then a fully specified quiet AM1; strong-field ambients after a separate equilibrium study (AM2)? | Yes | Conditional yes: AM0, then quiet AM1; a separate strong-field equilibrium; AM2 deferred | |
| DA-05 | Drivers: DR2 (thermal pulse) after N11, then DR1 after N9; DR3 after N3 and V8c; GL98 and TD99 not used? | Yes | Yes with that sequencing | |
| DA-06 | Offline record at 20 R☉ (primary) and 10 R☉ (sensitivity); continuation tested on withheld in-domain data first? | Yes | Conditional, on those terms | |
| DA-07 | Outer boundary at 30 R☉, each wind admitted separately, margin checked at every face and stage, with an extension run; static controls with their own boundary? | Yes | Conditional, on those terms | |
| DA-08 | Order of numerics: N4/N5 first; measure the quiet reference; N3 independent of N7/N8 and required before strong-field use; N8 deferred until justified? | Yes | Revise the order as stated | |
| DA-09 | Are the oracles and proposed limits of §7 adequate? Should V10 vote? | V10 DIAGNOSTIC, its inputs and times fixed before DP4 | Revise tests (now done in §7); keep V10 diagnostic | |
| DA-10 | Design A as a separate phase after stage B? | Yes. If stage B needs N4/N5, record it before output, default them off, rerun affected predecessor tests | Separate phase, on those terms | |
| DA-11 | Offline record first; any SEP reader a separate AMPS-side decision with its own contract and verification? | Yes | Yes, separate decision, after R5 | |
| DA-12 | Keep the exclusions of item 20, term 6 (serial, non-rotating, no AMPS linkage, no SEP reader or particles, no event use)? | Yes | Yes | |
| DA-13 | Maximum onset-bracket width (§4.8) and the science resolution it serves | ≤ 60 s at the finest scoring mesh (about 0.13 R☉ of travel at 1500 km/s), to be confirmed against the timing need of the SEP study | Asked for a predeclared width in seconds and metres; no value given | |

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
- `test_output/axisymmetric_mhd/design-a-review-response-20261219/`: the corrected sizing and the independent checks of the review.
- `/data/vtenishe/codes/README.md`: Athena++ installation, verification and throughput.
- `/data/vtenishe/Moon-SWMF/SWMF`: the BATS-R-US source and parameter files cited in §§4–6.
