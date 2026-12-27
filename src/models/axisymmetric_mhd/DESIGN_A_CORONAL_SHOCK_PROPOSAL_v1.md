# Design A: an axisymmetric CME-shock calculation from 1.05 R☉ with the AMPS MHD library

**External review document · Draft 1.0 · 19 December 2026**

**Status: PROPOSED. Not approved. Nothing in it is implemented.**
- It changes neither the stage A gates (DECISIONS item 21) nor the terms of part 2 (item 20).
- It does not change the parent proposal `AXISYMMETRIC_MHD_IMPLEMENTATION_PROPOSAL_v3.md` (draft 3.1, SHA-256 `f61e8633e5ffbb66e20f2da64e1d6a9f64e8b03b567ba9b81d270d715e19b88b`).

**Decision requested.** Recommend whether the owner should authorize design A, after the stage A report, as the next extension of the general library. Design A is a two-dimensional axisymmetric (2.5D) calculation of CME-driven shock formation and propagation:
- from a coronal base at 1.05 R☉ to an outer boundary at 30 R☉;
- over the whole sphere;
- symmetric about the CME axis;
- handing the shock over at 10–20 R☉ to a ballistic (kinematic) continuation for SEP transport.

Section 11 lists the questions for reviewers, with a field for each recommendation.

**Who asked for it.** The owner asked on 19 December 2026 for this design, with the base at 1.05 R☉, to be written for external review. The owner also stated two standing requirements:
- the library must stay general-purpose;
- its immediate application is CME-driven shock formation and dynamics in the solar corona.

## How to use this document

| Reader | Start here | What to judge |
|---|---|---|
| Physics reviewer | §§1–4, 10 | Whether the symmetry, the ambient corona, the base and the drivers can answer questions about shock formation and propagation |
| Numerical reviewer | §§5–7 | Whether the proposed extensions are sound, ordered correctly and testable against independent references |
| Coronal-model reviewer | §§4, 6 | The base boundary at 1.05 R☉ compared with the threaded and chromospheric bases of AWSoM |
| SEP reviewer | §§2, 4.7, 10 | Whether a hand-off at 10–20 R☉ followed by ballistic continuation serves the particle calculation |
| Integration lead | §§8–9, 11 | Cost, order of work, predecessors and the decisions needed |

## 1. Summary

Design A extends the spherical-meridian solver of stage A in five ways:
1. a line-tied coronal base at 1.05 R☉;
2. gravity and a prescribed heating function, as in the verification wind of v3 §8;
3. an exact ambient corona;
4. controlled eruption drivers that are symmetric about the CME axis;
5. numerical devices for robustness and cost.

Every numerical addition is a library capability usable by any application; every solar input lives in a problem pack. Design A is a **controlled laboratory**, not an event model.
- It answers questions such as: how the shock-formation height, compression ratio and θ_Bn depend on the ambient Alfvén-speed profile and on the driver.
- It hands the shock to the existing kinematic shock model of AMPS (`src/models/sep_corona_swcme`) at a chosen radius.
- Event-specific 3-D calculations from magnetograms, and flares, are outside it (§10).

The work is in phases DP0–DP8 (§9). After the stage A report and the reused stage B work (DP0–DP1), three phases give a usable quiet-Sun laboratory:
1. robustness at strong low-β shocks (DP2);
2. the base and outer boundaries and the exact ambient (DP3);
3. two simple drivers (DP4).

The efficiency devices (DP5) come next. Background-field splitting, needed for active-region field strengths, and a magnetic driver follow (DP6).

## 2. Why this design

### 2.1 Two strategies for SEP shocks

| Strategy | MHD domain | Parker spiral angle at the outer edge of the MHD | Serial hours, 1024 θ cells, quiet Sun / active region (§8) |
|---|---|---|---|
| Case 1: MHD to 1 AU | 1–215 R☉ | 47° | 34 / 291 in one domain; 8 / 46 with separate inner and outer domains |
| Case 1: MHD to 2 AU | 1–430 R☉ | 65° | 73 / 657; 10 / 49 with two domains |
| **Case 2: MHD to the hand-off radius, then ballistic** | 1–10 or 1–20 R☉ | 3.3° or 5.9° | 1.6 / 5.2 (10 R☉); 3.0 / 14.3 (20 R☉) |

All rows of this table start at 1.0 R☉, and in case 2 the domain ends at the hand-off radius, so the three strategies are compared alike. Design A's own domain, 1.05–30 R☉, is costed in §8.

The deciding argument is geometric, not cost:
- The symmetry axis of design A is the CME axis (v3 §2). The Sun rotates about a different axis, so the Parker spiral cannot be represented.
- The spiral angle tan ψ = Ωr/u reaches 47° at 1 AU. θ_Bn on the observer's field line would be wrong by up to that much. Case 1 therefore needs a 3-D model.
- Up to 20 R☉ the omitted angle is at most about 6°. Case 2 keeps the MHD where the symmetry is a good approximation.
- AMPS already holds the continuation in `sep_corona_swcme`: a Parker ambient, a spherical shock query with a Rankine–Hugoniot solver, and observation-driven shock replay.

### 2.2 One general solver, not a specialized SEP solver

The cost model of §8 compares devices that reduce the work of an explicit, CFL-limited scheme:
- **Part-steady updating** (only changing cells are advanced): 3.9–6.1×.
- **Radial multirate stepping** (each radial band takes its own step, in powers of two): 2.6–3.5×.
- **The two together:** 6.2–8.7×.
- **Shock-following refinement**, at four times finer resolution at the shock: 41–63×.
- **A moving window around the shock, with a piston boundary standing in for the driver:** 25–74× at 20 R☉.

All of these except the window are general devices. The window saves nothing while the shock forms, because the window must then include the base. It also replaces the self-consistent driver with a prescribed one. Removing generality from the code itself (for example, fixing the equation set or the mesh at compile time) would gain an amount we have not measured; we expect tens of percent at most, which is small beside the devices above. A second solver would need its own qualification and maintenance. Design A therefore extends the general library.

### 2.3 Whole sphere, not a cone

The domain is the whole meridian, 0 ≤ θ ≤ π, with the axis boundary at both ends. A cone with an open lateral edge has three problems:
- it cuts closed loops and the CME's lateral expansion;
- the shock flank expands well beyond the CME's angular width, and the flank is often the part connected to the observer;
- an open edge there reflects errors back into the sheath.

With part-steady updating the whole sphere costs less than a cone of 60° half-angle without it. The cone holds a third of the θ cells; part-steady updating saves 3.9–6.1× in the model of §8.

The AWSoM configurations of BATS-R-US (van der Holst et al. 2014) make the same choice (§6). They use a whole-sphere domain with refinement cones along the CME path and toward Earth, not cone-shaped domains.

### 2.4 Base radius

The owner chose 1.05 R☉, the radius of the threaded AWSoM-R configuration (§6).

| Base | Region | What a base there needs | Status in design A |
|---|---|---|---|
| 1.0 R☉ | Photosphere and chromosphere; transition region within about 2000–3000 km | Heat conduction, radiative loss, heating, a broadened transition region, radial cells of about 100–300 km | Not proposed |
| 1.01 R☉ | Low corona, about 7000 km up | Same as 1.05 R☉; base values less certain | Not proposed |
| **1.05 R☉** | Low corona | Prescribed base values (level 0) or field-line threads to the chromosphere (level 1, deferred) | **Proposed** |

The base sits below the shock-formation heights usually inferred, about 1.2–2 R☉; reviewers are asked to confirm the range for the intended events (DA-02). At 1.05 R☉ the gravitational scale height at 1–2 MK is about 0.08–0.16 R☉ (mean molecular weight 0.6). The logarithmic mesh resolves it with about 25–50 cells at 1024 θ cells (Δr = 3.2 × 10⁻³ R☉ at the base), so no stretched radial mesh is needed.

## 3. Scope, authority and exclusions

- **What design A implements.** v3 Appendix B3 lists four coronal items. Item 1 (equilibrium) is within the parent's offline exception; items 2–4 each require an additional decision.
  - Design A takes item 1's static control (§4.3, AM0).
  - It implements item 3 ("lower corona") in a controlled, non-event form: no magnetogram projection.
  - Of item 4 ("physical thermodynamics and drive"; Lionello et al. 2009) it takes only a prescribed heating function. Conduction, radiative loss and a heating law stay deferred.
  - Item 2 (rotating wind) is not included.
- **Exclusions stay in force unless the owner decides otherwise** (DECISIONS item 20, term 6):
  - serial execution only;
  - no AMPS linkage;
  - no SEP reader or particles;
  - no event use;
  - non-rotating ambient only.
- **The hand-off file (§4.7) is written by the library.** Reading it from `sep_corona_swcme` is an AMPS-side consumer and needs its own decision (DA-11).
- **Relation to stage B.** Design A reuses two stage B deliverables: the gravity and heating callbacks with the verification wind (v3 §8) and the shock, contact and sheath tracker (v3 §13). It is proposed as the stage after B.
  - Merging parts of it into stage B, for example the robustness devices of §5, is a reviewer question (DA-10).
  - Stage B's own domain (2.5–50 R☉, hemisphere, superfast driven inflow) is not changed by this document.
- **Gates.** Every limit in §7 is proposed. As in item 20, term 4: the implementer lists the gates; the owner or a second reviewer approves them before any solver output of design A is produced; the implementer does not approve them.

## 4. Physical model

### 4.1 Geometry, symmetry and frame

- **Frame.** Sun-centred, inertial and non-rotating. The polar axis of the solver is the CME axis, and a stored orthonormal triad maps solver components to heliocentric inertial coordinates (v3 §2).
- **Domain.** r ∈ [1.05, 30] R☉ and θ ∈ [0, π], axis boundaries at θ = 0 and θ = π. The radial faces are logarithmic and the θ faces uniform, giving square cells (Δr = rΔθ).
- **Resolution ladder.** 512, 1024 and 2048 θ cells (546, 1093 and 2185 radial cells).
- **Everything is independent of φ about the CME axis.** This includes the ambient corona, which therefore cannot contain streamers or active-region geometry that is not symmetric about that axis.

### 4.2 Equations

Ideal single-fluid MHD in SI units, as in stage A, plus:
- the gravity of a point mass, GM☉ = 1.3271244 × 10²⁰ m³ s⁻², as in v3 §8;
- a prescribed volumetric heating Q(r), held fixed in time, as in v3 §8;
- the passive material tags of stage A.

The adiabatic index is γ = 5/3. No conduction, radiation, viscosity or resistivity is included beyond the scheme's numerical dissipation.

### 4.3 Ambient corona

**AM0: static control** (v3 B3 item 1, base moved to 1.05 R☉).
- Isothermal hydrostatic atmosphere: v = 0, ρ = ρ_b exp[GM(1/r − 1/r_b)/c_T²], p = c_T²ρ.
- Radial potential field B_r = B_b (r_b/r)².
- No heating.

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

- Transverse components vanish, and a radial field exerts no force. The state is therefore an exact steady solution with source Q(r), passing smoothly through its sonic and Alfvén points. Q(r) may take either sign; it is a manufactured source, not a heating model.
- p_out is chosen so that p > 0 everywhere and the temperature is about 1–2 MK.
- The pair (B_b, ρ(r)) sets the Alfvén-speed profile, which controls where and how the shock forms. The laboratory varies it deliberately.
- The ambient field is open everywhere, like a coronal hole.

**AM2: closed-field dome (deferred).** A radial open field plus a dipole buried on the axis gives a fan-spine dome around the CME axis.
- It has no closed-form steady state with a wind.
- It needs numerical relaxation and its own residual gate.
- It is proposed as a later pack (DA-04).

### 4.4 Inner boundary at 1.05 R☉ (level 0, prescribed)

At the base the wind is sub-slow.
- **Characteristics.** In the frame of the face, with the outward domain normal −r̂, four of the seven characteristics enter: entropy, slow, Alfvén and fast. The normal flux is constrained by Faraday's law.
- **What the boundary imposes:** density and pressure from the ambient solution at r_b, and zero velocity perpendicular to the field at the face.
- **What floats:** the velocity component along the field is taken from the interior.
- **Edge voltage.** The tangential voltage on the base edges is zero (a line-tied, perfectly conducting base). Each base face's radial flux changes only through the voltages on its two edges, so it stays exactly fixed unless a driver prescribes a voltage.
- **Same rule as AWSoM.** This matches the rule of the AWSoM boundary in `ModUserAwsom.f90`: field-aligned velocity copied, other components reflected, radial perturbation field zero, tangential field floating.
- **Characteristic count each step.** The boundary counts characteristics at every step from the face state. A step in which a characteristic enters without data is rejected, as in v3 §8.

**Level 1, threads (deferred).** Each base cell is joined by a 1-D field-line thread to the chromosphere. The thread carries heat conduction, radiative cooling and heating, and supplies the base pressure and temperature, as in AWSoM-R (Sokolov et al. 2021; §6). In 2.5D this is only one thread per base cell, about 1024. It requires the thermodynamics of v3 B3 item 4 and is proposed separately (DA-02).

### 4.5 Outer boundary at 30 R☉

- The outer boundary uses superfast outflow: every characteristic leaves, and values are extrapolated from the interior.
- 30 R☉ is beyond the fast-mode point of the reference ambients. At 20 R☉ the quiet ambient of §8 has a wind speed of 387 km/s against a fast-mode speed of about 420 km/s, so a boundary at 20 R☉ would admit incoming characteristics.
- The condition u_r > c_f at every outer face is checked every step. A violation rejects the interval, as in v3 §8.
- The hand-off radius (≤ 20 R☉) is a separate, interior choice.

### 4.6 Eruption drivers

Every driver must be symmetric about the CME axis.

| ID | Driver | Purpose | Notes |
|---|---|---|---|
| DR1 | Finite inflow of tagged material through the base over a cap of half-angle 25–45°, with the smooth time profile of v3 §9.4 | Continuity with stage B; separates a prescribed ejection from the emergent shock | Supplies data for every characteristic that enters; the tracer marks the injected parcel |
| DR2 | Thermal over-pressure in the low corona: a resolved, smooth bump in (r, θ) | Simplest blast-type driver; a θ-independent shell version has an independent 1-D reference | No magnetic driver; shock strength set by the energy deposited |
| DR3 | Force-free spheromak (Rosenbluth & Bussac 1979), axis along the CME axis, superposed with a self-similar speed | Magnetic driver with an internal field and a sheath behind the shock | The local `EEE_ModMc18.f90` takes the spheromak axis from the ambient field at its centre, so in AM1 it is symmetric about the CME axis. It also uses image dipoles (Lin 2006) and subtracts a uniform field (Borovikov et al. 2018) |
| DR4 | Emergence of DR3's field through the base by a prescribed voltage | Driver that adds flux through the boundary | Deferred; analogous to `EEE_get_state_bc`, which imposes the rope's density, pressure and radial field and lets the tangential field float |

Two drivers are not usable:
- **Gibson–Low 1998.** As implemented in `EEE_ModGL98.f90` the field at the centre of the configuration, and so the spheromak axis, is horizontal: perpendicular to the direction from the positive to the negative spot. The configuration is therefore not symmetric about the radial axis. A radially oriented variant would need its equilibrium checked first.
- **Titov–Démoulin 1999.** It is not axisymmetric about the radial axis and is excluded.

### 4.7 Hand-off to the ballistic continuation

At the hand-off time t_h the library writes one record. t_h is when the tracked shock first reaches R_h ∈ {10, 20} R☉ on the axis, or at a chosen angle. The record contains, for every θ where the stage B tracker (v3 §13) identifies the shock:
- the shock surface r_s(θ), its normal and its normal speed;
- the upstream and downstream states;
- the compression ratio and θ_Bn;
- the history r_s(θ, t) for t < t_h, for fitting the deceleration;
- the triad and the units.

The continuation beyond R_h uses decelerating kinematics, for example the drag-based model (Vršnak et al. 2013), fitted to that history. It runs in the Parker ambient of `sep_corona_swcme`, which includes rotation. The continuation loses the shock's interactions with structure beyond R_h. For the particles of highest energy, release heights of a few solar radii are commonly inferred (for example Reames 2009), inside the MHD domain.

## 5. Numerical extensions

What carries over from stage A: the mesh, the conserved state, the HLLD face solver with HLL fallback, UCT constrained transport (Mignone & Del Zanna 2021), SSP-RK2 with atomic rejection, equilibrium subtraction, the conservation ledger, the restart and the archive. The additions are listed below; their sources are in §6. "Size" is relative effort: S small, M medium, L large.

| ID | Addition | Source | Why design A needs it | Size |
|---|---|---|---|---|
| N1 | Point-mass gravity with well-balanced equilibrium subtraction | v3 §8 (stage B); static control of v3 B3 item 1 | AM0/AM1 at 1.05 R☉; the stored operator makes an undisturbed ambient exactly steady | S (reused) |
| N2 | Prescribed heating Q(r) | v3 §8 (stage B) | AM1 | S (reused) |
| N3 | Background-field splitting B = B₀ + B₁ for a time-independent, curl-free B₀; energy variable E₁ = p/(γ−1) + ρv²/2 + B₁²/2μ₀ | Tanaka (1994); Powell et al. (1999); BATS-R-US `ModB0` | At the base, β ≈ 0.17 for the quiet ambient but ≈ 2 × 10⁻³ for the active-region ambient of §8; there, pressure recovered from total energy loses about three digits | L |
| N4 | Shock-flagged hybrid fluxes: zones with a normalized pressure jump above a threshold (default 5) **and** ∇·v < 0 use HLL; their neighbours use minmod slopes | Mignone et al. (2012), Appendix B | Robustness at strong low-β shocks; HLL also suppresses the carbuncle at the CME nose, which lies along a radial grid line | M |
| N5 | Local first-order fallback (FOFC): if a cell would become non-positive, the fluxes of its faces and the voltages of its edges are recomputed at first order with a diffusive solver, and the step continues | Lemaster & Stone (2009); AthenaK (Stone et al. 2024) | Replaces global step rejection for isolated cells; the edge voltages keep the magnetic update consistent | M |
| N6 | Optional pressure equation away from shocks, selected by criteria; the ledger records the energy not conserved | BATS-R-US `ModConservative` | Only if N3–N5 prove insufficient | S–M |
| N7 | Part-steady updating: a cell is advanced only if some cell of its stencil, over both Runge–Kutta stages, differs from the stored ambient (bitwise comparison) | BATS-R-US `ModPartSteady` | 3.9–6.1× (§8). Exact with N1: an undisturbed cell's update is identically zero, so the result is bit for bit the same | S |
| N8 | Radial multirate: bands advance with steps Δt_min·2^k, with flux and voltage registers at band edges | Idea from BATS-R-US `ModLocalTimeStep`; no surveyed code combines it with constrained transport | 2.6–3.5× (§8) | L |
| N9 | Boundary kinds: line-tied coronal base (§4.4) and superfast outflow with a check (§4.5) | v3 §8, B3 item 3; AWSoM boundary rules | Design A domain | M |
| N10 | Hand-off writer (§4.7) | Stage B tracker | Case 2 | M |

**Not proposed:**
- *Boris correction.* With a 2000 km/s cap it saves 2.5× for the active-region ambient and nothing for the quiet one. It changes the wave speeds wherever v_A exceeds the cap: in that ambient, everywhere below 7.5 R☉, where the shock forms.
- *Low-dissipation HLLD* (Minoshima & Miyoshi 2021). Its gain is at low Mach number, not in our regime.
- *Shock-following refinement with constrained transport* (prolongation as in Tóth & Roe 2002). It is the largest single saving at high resolution, but its implementation risk is high; it needs a separate decision.

**Contract changes that N3 forces:**
- the face solver receives B₀ at the face;
- wave speeds use the full field;
- fluxes carry the B₀–B₁ cross terms;
- edge voltages use −v × (B₀ + B₁).

The registered face solvers (the owner's requirement that the Riemann solver is not hard-wired) keep their interface. The split field is supplied through the face state.

## 6. What the locally installed codes provide

Three codes were examined:
- **Athena++** (Stone et al. 2020), commit `5756e631`, installed in `/data/vtenishe/codes/athena` and verified by five of its own regression tests (`/data/vtenishe/codes/README.md`);
- **BATS-R-US / SWMF**, source copy at `/data/vtenishe/Moon-SWMF/SWMF`, commit `d061eb2` of July 2026;
- **PLUTO**, through its method papers only; the archive has not been installed.

| Need in design A | BATS-R-US / SWMF (Apache-2.0) | Athena++ (BSD-3) | PLUTO (papers) | Proposed use |
|---|---|---|---|---|
| Base at 1.05 R☉ | `PARAM.in.test.SC`: 3-D domain from 1.05 R☉, threads (`ModFieldLineThread.f90`, `ModThreadedLC.f90`, `#THREADEDBC`), boundary rules in `ModUserAwsom.f90` | — | — | Design reference for N9 and level 1 |
| Background field | `ModB0`, optional current-carrying B₀ beyond the source surface (`#CURLB0`), magnetogram harmonics | none | not in the method papers | Re-implement N3 from Tanaka (1994) and Powell et al. (1999) |
| Low-β robustness | `ModConservative` | no FOFC in Athena++ (it is in Athena C and AthenaK) | shock flagging, 2012 paper App. B | N4 from the PLUTO paper; N5 from the FOFC papers; N6 from BATS-R-US |
| Cost | `ModPartSteady`, `ModLocalTimeStep`; constrained transport is "not implemented for AMR grids anymore" | refinement with constrained transport, but one global step | refinement with subcycling, but with GLM cleaning instead of constrained transport | N7, N8; refinement deferred |
| Thermodynamics (deferred) | `ModHeatConduction` (field-aligned, semi-implicit), `ModRadiativeCooling` with tables, AWSoM heating (`ModTurbulence`, `ModWaves`, `ModCoronalHeating`), transition-region table | anisotropic conduction with a user coefficient; RKL1/RKL2 super time stepping (Meyer et al. 2014) | super time stepping (Mignone et al. 2007) | For level 1 and B3 item 4 later |
| Eruptions | EEE library (`util/EMPIRICAL/srcEE`): `Mc18` spheromak, `GL98`, `TD99`, shear flow, arch, CMS | — | — | DR3 implemented from Rosenbluth & Bussac (1979); `EEE_ModMc18` evaluated as a black box for point values |
| Grid | `spherical_genr` stretched radial grids (`grid_awsom.dat` steps ≈ 300 km at the base) | user mesh generator; `polar_wedge` axis in 2-D | — | The logarithmic mesh suffices at 1.05 R☉ |
| Shock output | `ModPlotShock` (threshold on ∇·u Δx) | — | — | The stage B tracker remains the authority |
| Independent cross-check | AWSoM-R thread solution: plausibility of base and Alfvén-speed profiles (diagnostic) | the same idealized 2-D problem without B₀ splitting (V10) | — | §7 |

**Rules for using these codes:**
- **Re-implement from publications.** Code is not copied into the library. Apache-2.0 and BSD-3 would permit copying with notices; PLUTO's licence is unconfirmed. Copying would also end a code's value as an independent check of that part.
- **External codes are level-4 oracles** in the order of AMPS `AGENTS.md`. They cross-check and never replace closed forms or the independent references in `reference/`, which still include nothing from the library.
- **Comparison rows and tolerances are frozen before AMPS output exists.** An external code is refined until its own change is below 1% before it judges anything (item 20, terms 2 and 4).

## 7. Verification plan (all limits PROPOSED)

Status words follow the project rules: PASS, FAIL, ERROR, SKIP and DIAGNOSTIC stay distinct. A reference is built and checked before the solver it judges. Mesh ladders use 512, 1024 and 2048 θ cells unless stated.

| ID | Test | Independent oracle | Metric and proposed limit | Predecessor |
|---|---|---|---|---|
| V1a | AM0 static atmosphere with equilibrium subtraction, 10⁴ steps | Exact hydrostatic profile | max \|v\|/c_s ≤ 10⁻¹²; ledger residual ≤ 10⁻¹² of scale | N1 |
| V1b | AM0 without subtraction | Same | max \|v\|/c_s falls with order ≥ 1.8 | N1 |
| V2 | AM1 relaxed to a steady state | Reference code in `reference/` evaluating p(r) and Q(r) by adaptive quadrature to 10⁻¹³ | L1 relative error of ρ, v_r, p ≤ 2 × 10⁻³ at 1024, order ≥ 1.8; radial mass flux varies by ≤ 10⁻³; outer faces superfast at every step | N1, N2, N9 |
| V3a | Line-tied base | Faraday: zero base voltage | Radial flux through every base face unchanged to ≤ 10⁻¹⁴ relative | N9 |
| V3b | θ-independent pressure pulse reaching the base | Independent 1-D spherical radial code | L1 difference ≤ 10⁻³ at 1024, order ≥ 1.8 | N9 |
| V4a | Shock flagging in smooth flow | Stage A smooth-wave rows | Unflagged runs bit for bit identical to the stage A scheme | N4 |
| V4b | Grid-aligned strong shock (Mach 10, β = 10⁻²) | Exact jump; symmetry | Transverse velocity perturbation ≤ 10⁻³ of the shock speed, no odd–even pattern | N4 |
| V4c | Low-β blast (β = 10⁻³ and 10⁻⁴) | Positivity; ledger | No non-positive state accepted; ledger residual ≤ 10⁻¹²; flux imbalance ≤ 10⁻¹³ after every step; corrected cells reported | N5 |
| V5a | Dipole B₀ with a static atmosphere and B₁ = 0 | Exact equilibrium | max \|v\|/v_A ≤ 10⁻¹² over 10⁴ steps | N3 |
| V5b | Linear Alfvén and fast waves on uniform B₀ (slab) and on radial B₀ (shell) | Analytic dispersion | Phase and amplitude error falls with order ≥ 1.8 | N3 |
| V5c | One Riemann problem with the field entirely in B₀, entirely in B₁, and split | Exact Riemann solution | Each converges to the exact solution; the three differ only at truncation level | N3 |
| V6 | Part-steady on and off for a driven AM1 run | Exactness argument of N7 | Archive digests identical bit for bit | N7 |
| V7 | Multirate on and off | Global-step solution; conservation | Ledger residual ≤ 10⁻¹²; flux imbalance ≤ 10⁻¹³; difference from the global-step solution falls with order ≥ 1.8 in smooth tests | N8 |
| V8a | DR1 with θ-independent inflow | Independent 1-D spherical radial code | Shock radius history within 0.5% at 1024, converging | N9, DR1 |
| V8b | DR2 as a θ-independent shell | Same 1-D code | Same | DR2 |
| V8c | DR3 force-free spheromak in a uniform field, no gravity | Closed form (Rosenbluth & Bussac); `EEE_ModMc18` point values as DIAGNOSTIC | Cell-mean field error ≤ 10⁻³ at 1024; residual Lorentz force falls with order ≥ 1.8 | DR3 |
| V9 | Oblique MHD shock crossing the spherical mesh | Exact Rankine–Hugoniot jump (`reference/`) | Compression ratio within 2%, θ_Bn within 1°, normal speed within 1% at 1024 | Stage B tracker, N10 |
| V10 | Athena++ on the same idealized problem (AM1 quiet ambient, DR2, no B₀ splitting) | External, level 4 | Shock radius on the axis at four times and compression ratio at the nose within 2%. DIAGNOSTIC unless reviewers make it a vote (DA-09) | V2, V8b |
| V11 | 200-step timing pilot of the driven AM1 case at 1024, including output | — | Measured throughput; projected campaign time reported before any campaign | V2 |

## 8. Resolution, cost and resources

The figures come from an order-of-magnitude model, not a measurement of the AMPS solver.
- **Throughput.** It uses the serial throughput of Athena++ measured on this machine: 1.11 × 10⁶ cell-updates per second, 2-D spherical MHD with HLLD and constrained transport, `vl2` stepping, piecewise-linear reconstruction (`/data/vtenishe/codes/README.md`). The AMPS solver's own throughput is measured by V11.
- **Assumptions:**
  - Leblanc et al. (1998) density;
  - temperature 1.5 MK;
  - radial field 2.2 G (r/R☉)⁻², plus 20 G (r/R☉)⁻³ for the active-region ambient;
  - wind of 400 km/s at 1 AU;
  - CFL 0.35;
  - shock at a constant 1500 km/s from 1.1 R☉;
  - disturbed shell within 60° of the axis.
- **The model is pessimistic near the base.** The Leblanc density is low there, so the Alfvén speed and the cost are overestimated.
- **Files.** The model and its outputs are in `test_output/axisymmetric_mhd/design-a-20261219/`: `cost_model.py`, `design_a_cost.py` and their `.out` files, with `SHA256SUMS`.

**Design A domain** (1.05–30 R☉, run until the shock reaches the hand-off radius):

| θ cells | Cells | Ambient | Serial hours, hand-off 10 R☉ | Serial hours, hand-off 20 R☉ | With part-steady and multirate (20 R☉) |
|---|---|---|---|---|---|
| 512 | 2.8 × 10⁵ | quiet / active region | 0.29 / 0.90 | 0.42 / 1.9 | 0.07 / 0.24 |
| 1024 | 1.1 × 10⁶ | quiet / active region | 2.4 / 7.2 | 3.3 / 15 | 0.53 / 1.9 |
| 2048 | 4.5 × 10⁶ | quiet / active region | 19 / 58 | 27 / 122 | 4.3 / 15 |

**Memory.** At the v3 §17 planning allowance of 512 bytes per cell, 2048 θ cells need about 2.1 GiB, which is serial-feasible. Output volume follows v3 §17 and is sized by V11.

## 9. Order of work

| Phase | Work | Release evidence | Predecessor |
|---|---|---|---|
| DP0 | Stage A scored and reported; external review of this document; owner decision on design A | Decision record | — |
| DP1 | Stage B deliverables reused here: gravity and heating callbacks, verification wind, tracker | Stage B gates | DP0 and the owner's go-ahead for stage B |
| DP2 | Robustness N4, N5 | V4 | DP1 |
| DP3 | Independent references for AM1 and the 1-D radial driver code; boundary kinds N9; ambients AM0 and AM1 | V1–V3 | DP2 |
| DP4 | Drivers DR1, DR2; first quiet-Sun studies of shock formation (controlled, no event) | V8a, V8b, V11 | DP3 |
| DP5 | Efficiency N7, N8 | V6, V7 | DP4 |
| DP6 | Background-field splitting N3; active-region ambients; driver DR3 | V5, V8c | DP5 |
| DP7 | Hand-off writer N10 (reading by `sep_corona_swcme` is a separate decision) | V9 | DP4 |
| DP8 | Cross-code comparison with Athena++ | V10 | rows frozen before DP4 output |

**Deferred, each needing its own decision:**
- level 1 threads with conduction, radiative loss and a heating law (with super time stepping or a semi-implicit step);
- the closed-field dome AM2;
- refinement with constrained transport;
- rotation;
- parallel execution;
- event use.

## 10. Risks and limitations

1. **Symmetry.** The ambient and the driver must be symmetric about the CME axis.
   - No Parker spiral; at most about 6° omitted up to 20 R☉.
   - No streamers or active-region geometry that is not symmetric about that axis.
   - Event attribution is withheld, as in v3 §2.
2. **Open-field ambient first.** A CME from a closed-field region is represented only after AM2.
3. **Prescribed base at 1.05 R☉.**
   - No response from the transition region or chromosphere.
   - Line-tying in coronal plasma is an approximation.
   - Base density and temperature are uncertain.
   - Formation heights depend on the Alfvén-speed profile, so results are parameter studies, not single runs.
4. **Flares are outside design A.** The standard flare geometry, a current sheet above the polarity inversion line, is not symmetric about the radial axis. Flare energy release needs 3-D, resistivity, conduction and radiation. AWSoM-R already provides 3-D event calculations with threads at 1.05 R☉, magnetogram fields and EEE flux ropes.
5. **N3 is the largest implementation risk.** Energy consistency with constrained transport in curvilinear coordinates, and a change of the face-solver data.
6. **N8 has no precedent** among the surveyed codes in combination with constrained transport.
7. **Cost figures are modelled.** V11 measures the real throughput before any campaign.
8. **The hand-off loses interactions beyond R_h.** The deceleration model is a choice (DA-06).

## 11. Decisions for external reviewers

| # | Question | Implementer's recommendation | Reviewer recommendation | Owner decision |
|---|---|---|---|---|
| DA-01 | Is symmetry about the CME axis acceptable for the intended questions on shock formation and propagation? | Yes, for controlled studies; not for event attribution | | |
| DA-02 | Base at 1.05 R☉ with prescribed values (level 0) first, threads (level 1) later? Is 1.2–2 R☉ the right range of formation heights to keep above the base? | Yes | | |
| DA-03 | Whole sphere rather than a cone? | Whole sphere, with N7 | | |
| DA-04 | Ambient: AM1 (open, exact) first; AM2 (closed dome) later? | Yes | | |
| DA-05 | Drivers: DR1 and DR2 first, DR3 after N3; GL98 and TD99 not used? | Yes | | |
| DA-06 | Hand-off radius 10 or 20 R☉, and drag-based deceleration beyond? | 20 R☉ default, 10 R☉ as a sensitivity case | | |
| DA-07 | Outer boundary at 30 R☉ with a superfast check every step? | Yes | | |
| DA-08 | Order of numerics: robustness (N4, N5), then efficiency (N7, N8), then B₀ splitting (N3)? | Yes; N3 before any active-region ambient | | |
| DA-09 | Are the oracles and proposed limits of §7 adequate? Should V10 vote? | V10 DIAGNOSTIC | | |
| DA-10 | A stage after stage B, or merge N4/N5 into stage B? | A stage after B; N4/N5 may move into B if the cap campaign needs them | | |
| DA-11 | Hand-off file read by `sep_corona_swcme`: authorize later, as a separate AMPS-side decision? | Yes, separately | | |
| DA-12 | Keep the exclusions of item 20, term 6 (serial, no linkage, no event use, non-rotating)? | Yes | | |

## 12. References

- Borovikov, D., et al. (2018), cited in `EEE_ModMc18.f90` for the uniform-field subtraction of the spheromak model.
- Gibson, S. E., & Low, B. C. (1998). A time-dependent three-dimensional magnetohydrodynamic model of the coronal mass ejection. *ApJ* 493, 460.
- Lemaster, M. N., & Stone, J. M. (2009). Dissipation and heating in supersonic hydrodynamic and MHD turbulence. *ApJ* 691, 1092 (first-order flux correction).
- Leblanc, Y., Dulk, G. A., & Bougeret, J.-L. (1998). Tracing the electron density from the corona to 1 AU. *Solar Physics* 183, 165.
- Lin, J. (2006), cited in `EEE_ModMc18.f90` for the image dipoles of the spheromak model.
- Lionello, R., Linker, J. A., & Mikić, Z. (2009). Multispectral emission of the Sun during the first whole Sun month. *ApJ* 690, 902 (v3 reference [10]).
- Meyer, C. D., Balsara, D. S., & Aslam, T. D. (2014). A stabilized Runge–Kutta–Legendre method for explicit super-time-stepping of parabolic and mixed equations. *J. Comput. Phys.* 257, 594.
- Mignone, A., et al. (2007). PLUTO: a numerical code for computational astrophysics. *ApJS* 170, 228.
- Mignone, A., et al. (2012). The PLUTO code for adaptive mesh computations in astrophysical fluid dynamics. *ApJS* 198, 7 (Appendix B: shock flagging).
- Mignone, A., & Del Zanna, L. (2021). Systematic construction of upwind constrained transport schemes for MHD. *J. Comput. Phys.* 424, 109748 (v3 reference [4]).
- Minoshima, T., & Miyoshi, T. (2021). A low-dissipation HLLD approximate Riemann solver for a very wide range of Mach numbers. *J. Comput. Phys.* 446, 110639.
- Powell, K. G., Roe, P. L., Linde, T. J., Gombosi, T. I., & De Zeeuw, D. L. (1999). A solution-adaptive upwind scheme for ideal magnetohydrodynamics. *J. Comput. Phys.* 154, 284.
- Reames, D. V. (2009). Solar release times of energetic particles in ground-level events. *ApJ* 693, 812.
- Rosenbluth, M. N., & Bussac, M. N. (1979). MHD stability of spheromak. *Nuclear Fusion* 19, 489.
- Sokolov, I. V., et al. (2021). Threaded field-line model for the low solar corona powered by the Alfvén wave turbulence. *ApJ* 908, 172.
- Stone, J. M., Tomida, K., White, C. J., & Felker, K. G. (2020). The Athena++ adaptive mesh refinement framework. *ApJS* 249, 4 (v3 reference [6]).
- Stone, J. M., et al. (2024). AthenaK: a performance-portable version of the Athena++ AMR framework. arXiv:2409.16053.
- Tanaka, T. (1994). Finite volume TVD scheme on an unstructured grid system for three-dimensional MHD simulation of inhomogeneous systems including strong background potential fields. *J. Comput. Phys.* 111, 381.
- Tóth, G., & Roe, P. L. (2002). Divergence- and curl-preserving prolongation and restriction formulas. *J. Comput. Phys.* 180, 736.
- van der Holst, B., et al. (2014). Alfvén Wave Solar Model (AWSoM): coronal heating. *ApJ* 782, 81.
- Vršnak, B., et al. (2013). Propagation of interplanetary coronal mass ejections: the drag-based model. *Solar Physics* 285, 295.

**Evidence for this document:**
- `test_output/axisymmetric_mhd/design-a-20261219/`: the cost model and its outputs.
- `/data/vtenishe/codes/README.md`: Athena++ installation, verification and throughput.
- `/data/vtenishe/Moon-SWMF/SWMF`: the BATS-R-US source and parameter files cited in §§4–6.
