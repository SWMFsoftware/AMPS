# Decision support for §9 of `GC_ELECTRON_IMPLICIT_PIC_PROPOSAL.md`
## GC validity thresholds, target-regime violations, reduced c, ∇|B| interpolation, B*∥ / ∂b/∂t

| Item | Value |
|---|---|
| Date | 2026-11-27 |
| Nature | Literature research and stand-alone calculations only. No production code changed, nothing built, no AMPS run. |
| New files | `decision_scales.py` (SHA-256 `0d2e14b8…4625`), `decision_scales.out.txt` (`1fb42cd1…87c1`), this file. Run: `/usr/bin/python3 -I decision_scales.py` (Python 3.8.10, NumPy 1.24.4; deterministic, seed 12345, ~35 s) |
| Evidence status | All numbers in Parts A–C of the script are **ILLUSTRATIVE**: literature point values `[Lxx]`, nominal values reused from `plasma_scales.py` `[NOM]`, or values **assumed for illustration** `[ASM]`. None is validation data or campaign forcing. Part D is an ODE-level property check of equation forms, not a test of production code. |
| Verification labels | "verified (FT)" = full text read; "verified (ABS)" = abstract/bibliographic record read; "secondary" = value read in a citing paper; "unverified" = not confirmed. Part of the reading was delegated to two sub-agents, who extracted PDFs/HTML themselves; I spot-checked the CHIMP threshold quote and the ARTEMIS abstract. |

---

## 0. Decisions requested (summary)

| # | Decision | Options | Recommendation (justification in §1–5) |
|---|---|---|---|
| D1 | Local GC criterion | (i) separate ε_ρ = ρ/L_B and ε_κ = ρ\|κ\|; (ii) Pfefferlé general criterion ε_g = ρ⊥‖(∇B)P‖/B | (ii) as the switch/flag quantity, (i) recorded as diagnostics |
| D2 | Threshold for D1 | 1e-2 (CHIMP; Øyre 2025), 0.073 (Pfefferlé 2015), 0.1 (PLUTO warning; Ricketson & Chacón Γ) | Freeze 0.1 as "valid" bound; run 1e-2 as a declared sensitivity variant, frozen before any run |
| D3 | Grid criterion ρ_e/Δx | Bacchini f_ρ = 0.4 or 1 | 0.4. Moon plasma sheet (0.53) fails at the nominal Δx |
| D4 | Current-sheet adiabaticity κ_e | 3 (Delcourt 2017), 2.5 (Muñoz & Büchner 2018) | κ_e ≥ 3, evaluated per marker energy |
| D5 | E-field ordering | E⊥/B < c (hard, Bacchini/PLUTO); ε_E = v_E/(Ω_e L_E), ε_E∥ = \|E∥\|/(v_t B) (no published number) | E⊥/B < c_sim is a hard ERROR; ε_E, ε_E∥ ≤ 0.1, declared as a choice by analogy with D2 |
| D6 | B_min / nulls | separate B_min; or implied by ε_g | No separate physics B_min; B = 0 or non-finite is a typed terminal event |
| D7 | Action on violation | flag; delete with accounting; stop; switch to full orbit; abort | Now: flag plus manifest, delete-with-accounting only for B = 0 or non-finite. Science in flagged regions is NOT VALID. A GC↔full-orbit hand-off (Phase 5) is required for magnetotail current sheets |
| D8 | ω/Ω_e at grid scale | coarsen Δx; symmetric filter; accept and flag | Decide before campaign design. At the nominal Δx, grid whistlers reach ω/Ω_e = 0.69–0.80 |
| D9 | ν_en at Enceladus | ignore; collision operator in (v∥, μ) | A collision operator is required: ν_en·Δt = 0.3–1.35 at INMS densities |
| D10 | c_sim | true c; c/3; c/10; c_sim = u_SI | True c for all three targets; reduced c only as a declared GCV-13 variant. Decouple c_sim from u_SI in NORM mode |
| D11 | ∇\|B\| interpolation | (a) exact trilinear gradient; (b) quadratic B/M pair; (c) nodal ∇\|B\|; (d) path discrete gradient | (b) if ghost width/AMR permit, else (a); (d) as Phase 4; reject (c) |
| D12 | GC equation form | Littlejohn (B*∥); B*∥→B; Northrop as coded/proposed | Littlejohn form with B*∥ (or at minimum add the parallel curvature-coupling term). The current/proposed Northrop form does not conserve energy at equation level (§5) |
| D13 | ∂b/∂t in E* | keep; drop | Keep (time-centred from the Faraday update). Not negligible at Enceladus (v_A/v_te ≈ 0.34) |

---

## 1. GC validity thresholds and action on violation

### 1.1 Published thresholds and actions

| Source | Exact parameter (as defined there) | Threshold | Action | Status |
|---|---|---|---|---|
| Büchner & Zelenyi 1989, JGR 94(A9), 11821–11842 | "κ² = R_min/ρ_max between the minimum radius of curvature of the magnetic field and the maximum Larmor radius in it for a particle of given energy" | κ ≫ 1 adiabatic; κ ≅ 1 strongly chaotic; κ < 1 quasi-adiabatic (cucumber/ring orbits). No numeric cut-offs in the abstract | theory | verified (ABS, Crossref) |
| Delcourt, Malova & Zelenyi 2017, Ann. Geophys. 35, 11–23 | κ = (R_C/ρ_L)^1/2 | ">3 adiabatic and the guiding center approximation … valid"; 1–3 may be chaotic | theory/test particles | verified (FT, sub-agent) |
| Muñoz & Büchner 2018, ApJ 864, 92 | κ = min √(R_B/ρ_e,eff), thermal electron ρ | κ > 2.5 "fully magnetized"; 1 ≲ κ ≲ 2.5 chaotic; κ < 1 meandering | diagnostic | verified (FT, sub-agent) |
| Bacchini et al. 2020, ApJS 251, 10 (arXiv:2007.14401) | ρ̃_C = mcΓ/(\|q\|B) vs cell size Δℓ; E/B as proxy for v_E (c = 1) | GCA if ρ̃_C/Δx < f_ρ **and** E/B < f_E; f_ρ = 0.4 (SR tests) or 1 (GR), f_E = 1 | switch both ways every step; GC→FO with x ≈ R and stored gyro-direction | verified (FT, sub-agent) |
| Sorathia et al. 2021, Front. Astron. Space Sci. 8, 761875 (CHIMP) | ε = gyroradius / field length-scale (formula in Sorathia et al. 2018 Eq. 3, not read) | 10⁻² both directions | GC→Lorentz with random gyrophase; back to GC with approximate GC position (Snicker et al. 2010); electrons/positrons only | verified (FT; quote spot-checked) |
| Pfefferlé, Graves & Cooper 2015, PPCF 57, 054017 | \|(ρ⊥·∇)B\|/B = √λ_max ρ⊥/B, λ_max = largest eigenvalue of PᵀDᵀDP, D = ∇B, P = I − bb (gradient, curvature, shear, parallel current) | "arbitrary threshold choice of 7.3%" | switch both ways, first-order GC↔particle map; μ varied 20% during full-orbit portions | verified (FT, sub-agent) |
| Mignone, Haudemand & Puzzoni 2023, CPC 285, 108625 (PLUTO) | B = 0; E⊥ ≥ B; R_L/L_B | delete if B = 0 or E⊥ ≥ B; warn if R_L/L_B > 0.1; \|dX/dt\| capped at 0.999c | delete / warn | verified (FT, sub-agent) |
| Øyre, Gudiksen & Fletcher 2025, arXiv:2509.25447 | r_L/L_B, L_B = B/\|∇B\| | 10⁻² (10⁻³, 10⁻¹ also run) | particle stopped; results "depended strongly" on tolerance; authors conclude a GC/full-orbit switch is necessary near nulls | verified (FT preprint, sub-agent); journal unverified |
| Ricketson & Chacón 2020, JCP 418, 109639 | δ⊥ = ρ‖(∇B)⊥‖/B, δ∥, δ_E; τ_res = min(L⊥/v_E, L∥/v∥, L_E/v_E) | Γ = 0.1 ("resolving 10% variations in B"); Δμ/μ per step ≤ 0.15 | no switch: adaptive Δt, step rejected and shrunk | verified (arXiv FT, sub-agent) |
| Birn, Runov & Hesse 2014, JGR 119, 3604 | adiabaticity parameter √(R_c/ρ) (after BZ89) | **no number given** | switch GC↔FO | verified (FT); threshold NOT FOUND |
| Ripperda et al. 2017a, 2017b (MNRAS), 2018 (ApJS 235, 21) | gyroradius vs cell size; E⊥ < B | **no number** | monitor only | verified (qualitative) |
| Li et al. 2026, arXiv:2607.09046 (FIDES); Meng, Narechania & Sonnendrücker 2026, arXiv:2605.23573 | ω/Ω_ce ≪ 1, k⊥ρ_e ≪ 1 (both); ω ≪ ω_LH, kλ_De ≪ 1 (quasi-neutral model) | **no number** | none | verified (FT, sub-agent) |
| Lin, Wang, Lin & Chen 2005, PPCF 47(4), 657–669 (GeFi) | "wave frequencies lower than the electron gyrofrequency"; finite ρ_e kept | **no number in abstract** | — | verified (ABS) |

Ordering statements (no runtime thresholds):
- Large-flow ordering E⊥/(v⊥B) ~ O(1) with E∥/(v⊥B) ~ O(ε) (citing Northrop 1963 and Littlejohn 1981). Source: Joseph, arXiv:2011.08945. Secondary; Northrop not read.
- Standard ordering E = E⊥ + εE∥b. Source: Brizard 2024, arXiv:2406.05932 (verified).
- The GC Jacobian B*∥ becomes singular at \|v∥\| = L_τΩ, L_τ = \|b·∇×b\|⁻¹. Source: Tronko & Brizard 2015, arXiv:1511.01005 (verified; journal reference unverified).
- Cary & Brizard 2009 (RMP 81, 693–738; bibliographic record verified): full text **not read**, so the drift-ordering versus MHD-ordering statement is unverified.

**Not found in the literature searched:** any published numeric threshold for E∥, for v_E/(Ω L_E), for ω/Ω_e, for k⊥ρ_e, for B*∥/B, for B_min, or for ν_en/Ω_e in a GC or hybrid code.

### 1.2 Grid- and step-level consequences at the nominal regimes (script Part B, [NOM])

| Regime | ρ_e/Δx | k_max ρ_e (k_max = π/Δx) | k_max d_e | ω_wh(k_max)/Ω_e | Ω_eΔt | (π/Δt)/Ω_e | u/v_te | Δx for ω_wh(k_max)/Ω_e ≤ 0.1 |
|---|---|---|---|---|---|---|---|---|
| Moon SW (Δx = 5 km) | 0.33 | 1.04 | 1.49 | 0.69 | 3.0 | 1.04 | 0.28 | 22 km |
| Moon PS (20 km) | 0.53 | 1.68 | 1.52 | 0.70 | 1.9 | 1.67 | 0.011 | 91 km |
| Enceladus (1 km) | 0.010 | 0.033 | 2.0 | 0.80 | 96 | 0.033 | 0.044 | 6 km |

Interpretation:
- At the Moon the grid supports perturbations with k⊥ρ_e ≈ 1–1.7, beyond first-order GC.
- At all three targets the grid supports cold whistlers at ω ≈ 0.7–0.8 Ω_e. Those modes are outside the GC model. With θ = ½ they are neither damped nor correct (cf. proposal §4.3, which shows the GC whistler departs from full orbit at k·d_e ≳ 1).
- Ω_eΔt is not a validity parameter of an implicit GC scheme. The relevant point is that the time step resolves frequencies up to π/Δt ≈ Ω_e at the Moon, which the GC model cannot represent.

### 1.3 Options for the action on violation
- **A. Flag only** (cells, steps and marker fractions written to the manifest). Dynamics are unchanged, so invalid physics is retained but labelled. AGENTS.md semantics: the region's result is NOT VALID; a declared criterion that is exceeded is FAIL.
- **B. Delete with accounting** (PLUTO). This removes charge, current and energy precisely in the regions of interest: wake boundary, sheet centre, anomaly boundary. Øyre et al. found strong sensitivity of the results to this choice. Acceptable only as the terminal action for B = 0 or non-finite fields.
- **C. Hand-off to full-orbit electrons** (Bacchini, CHIMP, Pfefferlé, Birn). This is the only physically correct option. In ECSIM at Ω_eΔt ≫ 1 it needs an AP mover (Ricketson & Chacón 2020) or sub-cycling. Implementation choices:
  - Gyrophase on GC→FO: random (CHIMP, Birn) or stored (Bacchini).
  - FO→GC map: first order (Pfefferlé, Snicker 2010).
  - μ is not conserved across the excursion (20% in Pfefferlé).
  - A switch hysteresis is not used in CHIMP; none was found elsewhere.
- **D. Abort or ERROR** when a declared marker fraction is exceeded. This prevents a silent production run.

### 1.4 Recommendation (to be frozen by the user before any run)

1. **Monitored parameters:** compute per marker, and per cell with thermal ρ_e, from the same interpolated fields the mover uses.
   - ε_g (Pfefferlé).
   - ε_ρ, ε_κ.
   - κ_e. Evaluate it where R_c is at a local minimum, using the marker's speed.
   - ρ_e/Δx.
   - E⊥/(c_sim B).
   - ε_E = v_E/(Ω_e L_E) and ε_E∥ = \|E∥\|/(v_t B). Note that ε_E∥ equals (qE∥/m)/(Ω v), the parallel velocity change per gyro-radian.
   - ε_τ = \|m v∥ b·∇×b/(qB)\|, i.e. 1 − B*∥/B.
   - The fraction of markers violating any of the above.
   - ν_en/Ω_e and ν_enΔt where neutrals are present.
2. **Thresholds:**

   | Parameter | Threshold | Basis |
   |---|---|---|
   | ε_g | 0.1 | published 0.1 (PLUTO, Ricketson & Chacón Γ). Run 10⁻² (CHIMP) as a pre-declared sensitivity variant |
   | ρ_e/Δx | 0.4 | Bacchini f_ρ |
   | κ_e | 3 | Delcourt 2017 |
   | E⊥/(c_sim B) | < 1 | hard |
   | ε_E, ε_E∥, ε_τ | 0.1 | **user choice by analogy; no published value** |

3. **Actions:**
   - Until Phase 5 exists, use A + D: flag, and ERROR above a declared marker fraction.
   - Use B only for B = 0 or non-finite fields, as a typed per-marker event with charge and energy accounting.
   - Phase 5 (C) is a prerequisite for any science claim inside magnetotail thin current sheets (§2c).
4. **B_min:** Do not introduce a separate physical B_min. Near a null B ≈ B′r, so ε_ρ = mv/(qB′r²). The invalid radius r* = √(mv/(qB′ε*)) follows from ε* and the local gradient, so a fixed B_min would be either redundant or inconsistent with ε*.

**Unknowns:**
- The exact CHIMP ε formula (Sorathia 2018 Eq. 3) and the Birn 2004 threshold (both paywalled).
- No published basis exists for ε_E, ε_E∥ or ε_τ thresholds, or for intermediate "degraded" levels.

---

## 2. Where the thresholds are violated in the target applications (script Part A)

Published inputs actually read are listed per case with their key. Everything marked [ASM] is a parametric assumption.

| Case | Inputs (source) | ρ_e | Gradient/curvature scale | Key numbers | Violated? |
|---|---|---|---|---|---|
| (a) Lunar wake boundary/rarefaction | wake potential ≈ −300 V [L10 ABS]; \|E\| ≈ 2×10⁻⁴ V/m at 6.5 R_L [L11 ABS]; B = 5 nT, T_e = 12 eV [NOM], 24 eV [ASM] | 1.65–2.34 km | **NOT FOUND**; scanned L = 5, 100, 430, 1737 km [ASM] | ε_ρ = 0.33 / 0.017 / 0.0038 / 0.00095 (12 eV); \|E\|/(v_te B) ≤ 0.028 | ε_ρ > 10⁻² for L < 165 km (230 km at 24 eV); > 0.1 for L < 16.5 km. E-ordering satisfied. Grid-level limits of §1.2 dominate |
| (b) Crustal anomalies, strong-field core | 718 nT surface max, Crisium antipode [L05 ABS]; Reiner Gamma "several hundred nT" [L07]; T_e = 13 eV [L07 input] | 12 m (718 nT), 29 m (300 nT) | source depth **NOT FOUND**; L_B = d/3 with d = 5–25 km [ASM]; cross-study 8.3 km (718 nT vs 40 nT at 24 km [L06]; illustrative only) | ε_ρ = 1.4×10⁻³–1.7×10⁻² | valid at 0.1; marginal at 10⁻² for d ≲ 5 km |
| (b) Anomaly boundary / mini-magnetosphere | 16 nT at 25 km, standoff 45 nT [L08]; size 100 to several hundred km [L19]; barrier ≈ d_e = 1–2 km [L09 theory]; E_x > 40 mV/m layer 8.2 km, peak 141 mV/m [L07 **PIC model**] | 190–540 m | 1.5 km [L09]; 8.2 km [L07] | ε_ρ = 0.13–0.36 (1.5 km), 0.023–0.065 (8.2 km); at 45 nT with 141 mV/m: v_E/v_te = 2.1, ε_E = 0.048, eEρ_e/T_e = 2.1 | violated at 0.1 for skin-depth barriers; valid at 0.1 but not 10⁻² for 8 km layers; strongly large-flow-ordered (v_E > v_te) |
| (c) Magnetotail thin current sheet, ~60 R_E | L ≈ 1000 km, B_lobe ≈ 10 nT, B0 = 60–90% B_lobe, \|Bn\| ≲ 1 nT, \|Bn\|/B0 < 0.1 for 60% [L01 FT]; T_e 60→320 eV [L01], 59/247 eV [L03]; B0 = 7.5 nT [ASM midpoint]; Harris + Bn [ASM] | at sheet centre ρ_max = mv/(eBn) | R_c,min = L·Bn/B0 = 40–200 km | κ_e = 0.25–3.4 over Bn = 0.3–1.5 nT, E = T_e and 10T_e [ASM]; κ_e ≥ 3 needs Bn ≥ 1.3–3.6 nT; flank sheets L = 3000–12000 km [L02], Bn = 1.5 nT: κ_e = 3.9–7.7 | **violated** at typical thin sheets (κ_e ≈ 0.3–2.3, the chaotic and meandering regimes). Electrons carry the current in 65% of thin sheets (Kamaletdinov et al. 2024b, JGR 129 e2024JA032755, ABS). Valid only in thick flank sheets |
| (d) Enceladus plume, field | B0 = 325 nT, δB ≤ 30 nT (E5), T_ec 1.35–2.3 eV, hot 100 eV (0.5%) [L12 FT]; obstacle ≥ 6 R_Enc [L13 ABS] | 10.4 m (2 eV), 73 m (100 eV) | L_B = (B0/δB)·L_drape, L_drape = 252–1512 km [ASM] | ε_ρ = 6×10⁻⁷–3×10⁻⁵ | not violated |
| (d) Enceladus plume, collisions and dust | n_H2O ≤ ~10⁹ cm⁻³ [L14 ABS], max 3×10¹⁴ m⁻³ at 66–90 km [L15 FT]; σ(e–H2O) at 1, 2 eV: elastic integral 119.3, 63.1 Å²; effective momentum transfer 17.8, 9.11 Å² [L17 FT]; n_e = 300, n_i = 3×10⁴ cm⁻³, T_e = 2 eV [L16 FT] | 10.4 m | mean free path 0.84–37 km (vs Δx = 1 km) | ν_en/Ω_e = 4.5×10⁻⁴–1.4×10⁻²; ν_int·Δt = 0.30–1.35; demagnetization (ν = Ω_e) needs n_n = 7×10¹⁶–7×10¹⁷ m⁻³ (70–700× the INMS maximum) | magnetization not violated at measured densities (near-vent densities unknown). μ conservation **is** violated on Δt and grid scales (collision operator needed). n_e/n_i < 0.01: the electron budget is dust-controlled, a capability gap |
| (e) Dayside photoelectron sheath | T_ph ≈ 2.2 eV [L18 secondary]; sunlit potential +5–10 V (expected) [L04 FT]; n_ph **NOT FOUND**, scanned 10⁷–10⁹ m⁻³ [ASM] | 707 m (5 nT), 4.9 m (718 nT) | λ_D = 0.35–3.5 m | ρ_e/λ_D = 200–2000 (5 nT), 1.4–14 (718 nT); λ_D/Δx ~ 10⁻⁴ | **violated** everywhere (L_E ~ λ_D ≪ ρ_e) and sub-grid. Needs a declared boundary/sheath model, not GC |

Further notes on the cases:
- **Plasma-sheet surface charging.** Halekas et al. 2011 (JGR 116, A07103, FT) report lunar surface potentials of −180 to −450 V at T_e ≈ 400 eV in the plasma sheet. Any lunar surface electron boundary condition in the plasma sheet needs this physics, which is outside GC.
- **Wake.** Neither the wake magnetic enhancement nor the boundary gradient scale was found in accessible full texts:
  - Halekas 2005 and Halekas 2011 PSS were not accessible.
  - Poppe et al. 2014 (GRL 41, 3766, ABS) reports diamagnetic fields "exceeding twice the ambient" only for β > 10.
  - This must be resolved from the D06 ARTEMIS package or the papers' full texts before freezing a wake criterion.
- **Crustal anomalies.** L_B near the surface is not constrained by the sources read. Deca et al. 2018 states that the SVM map overestimates spatial scales by about 2.5×.

**Unknowns:**
- Wake boundary scale, wake B enhancement, and wake T_e.
- Anomaly source depths and near-surface L_B.
- Photoelectron density.
- Near-vent H2O densities.
- Itikawa & Mason 2005 table values. The Song et al. 2021 values were used instead; that they match the 2005 recommendation is inferred, not checked.
- Electron energy distribution tails (the 10T_e tail is [ASM]).

---

## 3. Reduced speed of light (c_sim)

### 3.1 Which scales change (derivation, checked against the AMPS normalization)

In NORM mode `LightSpeed = 1` (`pic_field_solver_ecsim.cpp:194–195`). `units/pic_units_normalization.h` defines the following, so the code is Maxwell–Vlasov with **c → c_sim = u_SI and μ0, m, B physical**:
- B0 = √ρ0·U0 (Gaussian; the physical v_A is preserved);
- E scaled by 1e6/U0 instead of 1e6/c;
- J by 1e-5·U0;
- q_no = q_SI·B0T0/m0, which makes Ω physical.

Equivalently, ε0,eff = ε0(c/c_sim)², with every charge reduced by c_sim/c in Gaussian terms. This agrees with the FLEKS documentation: "the code charge of a particle is c′/c times its true charge".

| Invariant | Changed (f = c/c_sim) |
|---|---|
| Ω_s, ρ_s, d_s = c/ω_ps, v_A, v_ts, β, m_i/m_e | ω_ps,sim = ω_ps/f |
| | λ_D,sim = λ_D·f |
| | S_s,sim = S_s/f² |
| | λ_D,sim/d_e = v_te/c_sim |
| | λ_D,sim/ρ_e = v_Ae/c_sim |
| | ω_pe,sim/Ω_e = c_sim/v_Ae (v_Ae = B/√(μ0 n m_e) = Ω_e d_e) |
| | (ε0,eff E²)/(B²/μ0) = (E/B)²/c_sim² = (u/c_sim)² for E = −u×B |

Script Part C0 replicates the header formulas. The result is ω_pe,code/(ω_pe T0) = u_SI/c exactly, with Ω_e and d_e unchanged, for u_SI = 4×10⁵, 3×10⁶ and c. **d_e is invariant; λ_D, ω_pe and S_e are not.**

### 3.2 Literature statements
- **FLEKS documentation**, "Algorithm" page (https://henry2004y.github.io/flekspy/algorithm.html; documentation, not peer reviewed; read).
  - "The velocity unit is therefore the simulated speed of light"; "a reduced speed of light is not a separate parameter".
  - "c′ should exceed every physical speed by a comfortable margin, typically a factor of 10 or more". This explicitly includes flow, Alfvén, ion thermal, electron Alfvén ("keeping quasi-neutrality") and electron thermal ("keeping λ_D ≪ d_e") speeds, and the fastest whistler phase speed.
  - "Particles faster than c′ indicate that c′ is too small."
  - Electrostatic quantities (λ_D, ω_p, net charge, E energy) "should not be compared with observations without rescaling".
  - The FLEKS paper itself (Chen, Tóth et al., Comput. Phys. Commun. 287, 108714, 2023) is verified through the NSF-PAR record only; its full text was not read.
- **Shou et al. 2021 (MHD-AEPIC)**, arXiv:2108.05425v1: normalized units with c = 1, a bulk speed of 0.01 and a maximum Alfvén speed of 0.02, i.e. c/u = 100 and c/v_A = 50 in that test. No general criterion is stated.
- **Chen et al. 2017** (arXiv:1704.03803) and **Markidis et al.** (arXiv:2012.06669) state no c value or criterion in the sections read.
- **Tóth et al. 2017** (JGR, doi:10.1002/2017JA024189) and **Daldorff et al. 2014** (JCP; volume not confirmed): full text not accessible. The c statements are **NOT FOUND**.
- **Ji & Hopkins 2022** (MNRAS, doi:10.1093/mnras/stac2523): reduced c for cosmic-ray MHD-PIC only. Not applicable to kinetic electrons.

### 3.3 Quantitative consequences (script Part C; [NOM] inputs, tail = 10T_e [ASM])

| Case | c_sim | v_te/c_sim | v_tail/c_sim | v_Ae/c_sim | v_A/c_sim | ω_pe,sim/Ω_e | S_e,sim | λ_D,sim (/Δx) | c_simΔt/Δx |
|---|---|---|---|---|---|---|---|---|---|
| Moon SW | u_SI = 400 km/s | **3.6** | 16 | **5.2** | 0.12 | **0.19** | 0.037 | 8.6 km (1.7) | 0.28 |
| | c/30 | 0.15 | 0.65 | 0.21 | 0.005 | 4.8 | 23 | 345 m | 6.9 |
| | c/10 | 0.049 | 0.22 | 0.070 | 0.002 | 14 | 206 | 115 m | 21 |
| | c | 0.005 | 0.022 | 0.007 | — | 143 | 2.1×10⁴ | 11.5 m | 206 |
| Moon PS | u_SI = 100 km/s | 94 | 419 | 85 | **2.0** (S_i,sim = 0.25) | 0.012 | 1.4×10⁻⁴ | 910 km | 0.011 |
| | c/10 | 0.31 | 1.4 | 0.29 | — | 3.5 | 12 | 3.0 km | 3.2 |
| | c/3 | 0.094 | 0.42 | 0.085 | — | 12 | 137 | 910 m | 11 |
| | c | 0.031 | 0.14 | 0.029 | — | 35 | 1.2×10³ | 303 m | 32 |
| Enceladus | u_SI = 26 km/s | 23 | 102 | 1400 | **7.7** (S_i,sim = 0.017) | 7×10⁻⁴ | 5×10⁻⁷ | 14.5 km | 0.044 |
| | c/10 | 0.020 | 0.089 | **1.2** | 0.007 | **0.83** | 0.68 | 12.6 m | 51 |
| | c/3 | 0.006 | 0.027 | 0.36 | 0.002 | 2.8 | 7.6 | 3.8 m | 168 |
| | c | 0.002 | 0.009 | 0.12 | — | 8.3 | 68 | 1.3 m | 505 |

The header's "typical heliosphere" example (u_SI ~ 5×10⁴ m/s) would make c_sim ≈ v_A in the solar wind (48.8 km/s).

### 3.4 What goes wrong when v_te∥ ~ c_sim (or v_Ae, v_A, u ~ c_sim)
1. **λ_D,sim/d_e = v_te/c_sim ≥ 1.** Physically λ_D/d_e = v_te/c ≪ 1 always.
   - Charge separation is enforced only over λ_D,sim (8.6 km > Δx in the SW at c_sim = u).
   - This smears ambipolar structure at the wake boundary and anomaly layers: [L07] reports an 8.2 km E layer, the same size as λ_D,sim.
   - The ratio ρ_e/λ_D,sim = c_sim/v_Ae becomes < 1.
2. **ω_pe,sim/Ω_e = c_sim/v_Ae < 1.** The electron plasma becomes "underdense" and S_e,sim < 1.
   - Vacuum displacement current then replaces the electron polarization response that the proposal adds (§5.1).
   - This alters the lower-hybrid physics (ω_LH² = Ω_eΩ_i/(1 + Ω_e²/ω_pe²)) and the whistler dispersion.
   - This happens at Enceladus already at c/10.
3. **Superluminal electrons.** Non-relativistic GC markers with v∥ > c_sim can satisfy the Cherenkov condition ω = k∥v∥ with transverse branches whose phase speed is ≤ c_sim. Physically these are inaccessible at v ≪ c, so the result is non-physical emission and drag. The magnetic interaction of electron currents also becomes O(v²/c_sim²) ~ 1 instead of ≪ 1. These are mechanisms only; they were not quantified here and need GCV-13.
4. **E×B at c_sim.** With u ~ c_sim:
   - E⊥/B ~ c_sim, the GCA singularity condition used by Bacchini and PLUTO;
   - the convective E carries field energy (u/c_sim)² × B²/μ0, i.e. equal to the magnetic energy at c_sim = u;
   - the displacement current ε0,eff ∂E/∂t corrects Ampère's law at O(u²/c_sim², v_A²/c_sim²);
   - the Galilean particle dynamics are coupled to Lorentz-invariant fields.
5. **Whistlers at grid scale** have v_ph = 0.97 Mm/s (SW), 3.9 Mm/s (PS) and 14.5 Mm/s (Enceladus). Enceladus therefore needs c_sim ≥ 1.5×10⁸ m/s for a 10× margin.

### 3.5 Recommendation
- **Moon SW.** Apply the FLEKS-documentation 10× rule to max(v_Ae, v_tail): c_sim ≥ 6.5×10⁷ m/s ≈ c/4.6. That would reduce (c_simΔt/Δx)² only from 206² to ~45². Use true c as the baseline; c/3 and c/10 are allowed only as GCV-13 variants.
- **Moon PS.** v_tail/c = 0.14 already, so use true c. Relativistic corrections are ≈ 1% at 5 keV and should be declared.
- **Enceladus.** Use true c: S_e = 68 and ω_pe/Ω_e = 8.3 physically, and grid whistlers reach 0.05c.
- **AMPS NORM mode.** Make c_sim a named parameter independent of u_SI, or require u_SI = c (or SI mode). Record c_sim in the manifest, and ERROR when any marker speed or E⊥/B exceeds c_sim.

**Unknowns:**
- The quantitative c_sim error in AMPS observables (GCV-13).
- Published MHD-EPIC/FLEKS c values for comparable regimes (not found in accessible text).

---

## 4. ∇|B| interpolation and magnetization consistency

### 4.1 Morozov, Kurshakov & Timofeev 2026, arXiv:2610.01429 (full HTML read; submitted to JCP)
- **Model.**
  - Electrons: drift-kinetic, with B* = B + (m v∥/q)∇×b; E×B kept, assumed v_E ≪ v_te.
  - **Polarization neglected.** Only the gyrocentre and magnetization currents are in Maxwell's equations.
  - No separate ∂b/∂t term appears in the equations read.
  - μ is constant.
- **Discretization.**
  - Standard Yee grid.
  - Fully implicit Crank–Nicolson.
  - Outer Anderson-accelerated fixed point on (E, B)^{n+½}, tolerance 10⁻¹⁰; inner per-particle Picard, tolerance 10⁻¹². PETSc code `xpic`.
- **Kernels.**
  - J deposit and E interpolation: Esirkepov-type with S₁ along the motion (charge-conserving).
  - Density and B: quadratic S₂.
  - Magnetization deposited as M_g = −Σ μ_p (b_p/|b_p|²)(S₂^{n+1} + S₂^n)/2 (Eq. 41).
- **Consistency rule (Eq. 49).** V_p·(∇B)_p = [b_p/|b_p|²]·Σ_g B_g^{n+½}(S₂^{n+1} − S₂^n)/τ, stated as "a rule for interpolating the gradient of the magnetic field modulus onto a particle". It is implemented with segment splitting at nodes (Eqs. 55–62).
  - This is a **trajectory (discrete-gradient) definition of ∇B**: its projection on the mid-step velocity equals the time-differenced S₂-interpolated field along the actual displacement. Energy conservation follows from it (Eqs. 42–48).
- **Results.**
  - Relative energy change ≤ 1.7×10⁻¹² (uniform Maxwellian) and 4.6×10⁻¹¹ (field expulsion, with absorbed energy counted).
  - Continuity residual ~10⁻¹⁴.
  - Diamagnetic profile within 3% of pressure balance.
  - Ion-acoustic frequency 3% above theory.
- **Limitations stated.** Polarization dropped. No explicit ρ_e/L threshold in the text read. Convergence of the Anderson iteration "is not strictly proven".

### 4.2 Meng, Kormann, Poulsen & Sonnendrücker 2025, arXiv:2504.02047 (full HTML read; Varenna–Lausanne special issue)
- **Model.**
  - A geometric PIC built from a discrete action on dual grids (mimetic FD; Hodge operators second order, analogous to Yee).
  - Gauge-free drift-kinetic electrons: the ZLR limit of the Burby–Brizard model, with B*∥ retained.
  - Coupled to fully kinetic ions.
- **Linearizations.**
  - Polarization linearized: P = m n E⊥/|B_ext|².
  - Magnetization: M = −b_ext ∫ μ f B*∥.
  - B∥,tot = |B_ext| + b_ext·B^S, with **static b_ext** (no ∂b/∂t).
- **Kernels.** The same spline S is used for the M deposit and the field evaluation; the adjoint relation is implied by the action but not spelled out in the part read. Degree-2 particle splines in the tests.
- **Time integration.** Explicit 5-stage LSRK4. Energy conservation is semi-discrete only.
- **Tests.** Slab geometry, uniform B, **μ = 0** (magnetization off). There is **no numerical evidence** on the ∇B–M consistency.
- **Future work stated.** "The missing terms related to a non constant background magnetic field" and quasi-neutrality.

### 4.3 Consequences for the proposal's §6.5 options
- **Variational structure.**
  - If the particle Lagrangian contains μ|B_h(X)| with B_h(X) = Σ W_c(X)B_c:
    - its variation with respect to B_c gives the magnetization deposit −μ b_h W_c(X);
    - its variation with respect to X gives the mirror force −μ∇|B_h|(X).
  - Option (a) and option (b) are both this structure, with different W. Option (c), a nodal ∇|B|, is not, and has no discrete energy identity. That is consistent with 2610.01429's requirement of self-consistent interpolation.
- **Correction to proposal §6.5(b).** 2610.01429 uses S₂ for the B/M pair while J/E use S₁. The B/M kernel can therefore be chosen independently of the J/E kernel that sets the ECSIM mass-matrix pattern.
  - A quadratic B/M pair then widens only the M deposit and its ghost exchange (2 layers). It does **not** enlarge the 27-neighbour mass matrix.
  - AMR coarse/fine interfaces remain to be designed.
- **Option (d)**, the trajectory discrete gradient of 2610.01429:
  - exact energy at nonlinear tolerance;
  - requires the nonlinear particle–field iteration of the proposal's Phase 4;
  - is incompatible with the single-linearization semi-implicit step of §6.2.

**Recommendation:**
- Phase 2: implement (b) with the S₂ B/M pair at centres, if the AMR ghost width allows. Otherwise use (a). With (a), ∇|B| is discontinuous at cell faces, so check bounce-orbit accuracy in GCV-04.
- Keep (d) for Phase 4.
- Decide between (a) and (b) with GCV-04 and GCV-10, as the proposal states.
- **Unknown:** no published comparison of (a) versus (b) orbit accuracy was found.

---

## 5. May B*∥ and ∂b/∂t be dropped?

### 5.1 Ordering
- **Equations.** Brizard & Tronci 2016 (PoP 23, 062107; arXiv:1602.05030, read in part) use:
  - Λ_gc = (e/c)A*·Ẋ − (p∥²/2m + eΦ*), with A* = A + (cp∥/e)b and Φ* = Φ + μB/e;
  - B* = ∇×A*, B*∥ = b·B*, and **E* = E − (μ/e)∇B − (p∥/e)∂b/∂t**;
  - Ẋ = (p∥/m)B*/B*∥ + cE*×b/B*∥ and ṗ∥ = eE*·B*/B*∥;
  - the Liouville relation ∂_a(B*∥ ż^a) = −∂B*∥/∂t;
  - energy, momentum and angular-momentum laws derived by Noether's method.
- **B*∥ correction.** B*∥/B − 1 = (m v∥/qB) b·∇×b = (v∥/Ω)(μ0J∥/B), using the exact identity b·∇×b = μ0J∥/B for magnetostatic J. So it is O(ρ∥/L_J), and it is singular at ρ∥/L_J = −1 (Tronko & Brizard 2015).
  - Upper bound at lunar-distance sheets, if J ≈ 3 nA/m² (L01: "a few nA/m²") were fully field-aligned with B = 7.5 nT: L_J ≈ 2000 km, giving a correction of 0.009–0.02 for 60–320 eV electrons with ρ∥ at Bn = 1 nT [ASM].
- **∂b/∂t term (my derivation, not taken from a source).**
  - Its drift (m v∥/qB) b×∂b/∂t compared with v_E is ~ k ρ∥: formally the same O(ε) as the retained drifts.
  - Compared with the curvature drift it is ~ ω/(k∥v∥) ~ v_phase/v_te.
  - For Alfvénic dynamics, v_A/v_te = 0.034 (SW), 0.021 (PS) and **0.34 (Enceladus)**. For grid whistlers it is 0.67 (SW).
  - It is therefore not uniformly negligible for the targets.

### 5.2 What is lost (script Part D: static field, ε ≈ 0.1, v_E/v ≲ 1, 64 markers, t = 400/Ω0, RK4 at two Δt)

| Form | Energy: median / max of max_t\|ΔH\|/K0 | Δt-dependence | Liouville residual (median / max) | Meaning |
|---|---|---|---|---|
| A: Littlejohn / Cary–Brizard (B*∥) | 2×10⁻¹⁴ / 6×10⁻¹³ | RK4 only | 4×10⁻¹² / 7×10⁻¹⁰ (J = B*∥) | exact energy and phase-space conservation |
| B: B*∥ → \|B\| in both denominators | 3×10⁻¹⁴ / 8×10⁻¹⁴ | RK4 only | 4×10⁻¹² / 7×10⁻¹⁰ (J = \|B\|) | the same orbits traversed at rate B*∥/B. Energy and a Liouville theorem (measure \|B\|) hold, but the GC parallel speed is v∥B*∥/B, so current and density moments are wrong at O(ε) |
| C: Northrop form as in `gyro_mover.cpp` `EvaluateRhsFromFields` and proposal §6.2/§6.7 (m v̇∥ = q b·E*) | **3.8×10⁻² / 0.20** | none (equation-level) | **3×10⁻² / 1.9** | energy **not** conserved; Liouville violated at O(ε) |
| D: C + v∥κ·(E*×b)/B in v̇∥ | 3×10⁻¹⁴ / 3×10⁻¹³ | RK4 only | 3×10⁻² / 0.86 | energy restored; Liouville still violated |

- **Why form C fails.** The field does work qv_c·E on the curvature-drift current, while the GC energy changes by μv_c·∇B. The residual is −qv_c·E*, and it must appear in m v∥ v̇∥. In form A this happens through B*·E*/B*∥; in form D through the added term.
- **Finding for the proposal.**
  - The v̄∥ update of §6.2 and §6.7 omits this term, as does the current mover. The energy statement of §6.9 ("GC parallel exchange is exact") therefore does not extend to the curvature-drift work.
  - The resulting error is O(ε·v_E/v_t) and is independent of Δt. It is not the O(Δt²) position-nonlinearity error of §6.9.
  - The added term is linear in E^{n+θ}, so it can enter A_p.
  - The time-centring of v_c and of this term needed for an exact discrete identity was **not derived** here.
- **Dropping ∂b/∂t.** E* is then no longer −∇Φ* − ∂A*/∂t, so ∇×E* = −∂B*/∂t fails. That identity underlies the Liouville relation above and the Noether energy law. Part D does not test time-dependent fields.

### 5.3 Recommendation
- Use form A (B*∥ retained, Littlejohn / Cary–Brizard) in production. Monitor ε_τ = 1 − B*∥/B (§1.4), and treat B*∥ ≤ 0 as a typed invalid event.
- If B*∥ is dropped, use form B (never C), so that energy is retained, and declare the O(ε) moment error.
- Retain −(m v∥/q)∂b/∂t, evaluated time-centred from b^n and b^{n+1}, which the Faraday update provides. Dropping it requires a declared ω/(k∥v_te) ≪ 1 argument, which fails at Enceladus.
- Proposed additions to the provisional cards (no new IDs):
  - GCV-04/GCV-10: the static A/B/C/D comparison above against the production mover, plus a time-dependent b case.
  - GCV-15: a B*∥ → 0 case.

---

## 6. References (beyond those already listed in the proposal §12)

| Reference | Status |
|---|---|
| Büchner, J., Zelenyi, L. M., JGR 94(A9), 11821–11842 (1989), doi:10.1029/JA094iA09p11821 | verified (ABS) |
| Delcourt, D. C., Malova, H. V., Zelenyi, L. M., Ann. Geophys. 35, 11–23 (2017) | verified (FT, sub-agent) |
| Muñoz, P. A., Büchner, J., ApJ 864, 92 (2018), arXiv:1705.01066 | verified (FT, sub-agent) |
| Bacchini, F., Ripperda, B., Philippov, A. A., Parfrey, K., ApJS 251, 10 (2020), arXiv:2007.14401 | verified (FT, sub-agent) |
| Sorathia, K. A. et al., Front. Astron. Space Sci. 8, 761875 (2021) | verified (FT; quote spot-checked) |
| Pfefferlé, D., Graves, J. P., Cooper, W. A., PPCF 57, 054017 (2015), arXiv:1412.5464 | verified (FT, sub-agent) |
| Mignone, A., Haudemand, H., Puzzoni, E., CPC 285, 108625 (2023), arXiv:2212.08064 | verified (FT, sub-agent) |
| Øyre et al., arXiv:2509.25447 (2025) | verified preprint (FT, sub-agent); journal unverified |
| Ricketson, L. F., Chacón, L., JCP 418, 109639 (2020), arXiv:1904.09478 | verified (arXiv FT, sub-agent) |
| Birn, J., Runov, A., Hesse, M., JGR 119, 3604–3616 (2014) | verified (FT); Birn et al. 2004 threshold NOT FOUND |
| Ripperda, B. et al., ApJS 235, 21 (2018); MNRAS 2017a (doi:10.1093/mnras/stx379), 2017b (471, 3465) | verified (qualitative, sub-agent) |
| Lin, Y., Wang, X., Lin, Z., Chen, L., PPCF 47(4), 657–669 (2005) | verified (ABS); resolves the proposal's "author list differs" |
| Li, Z., Chen, Y., Chen, H., Ye, L., Gao, Z., Chen, W., arXiv:2607.09046 (2026) | verified (ABS by me, FT by sub-agent) |
| Meng, G., Narechania, ?, Sonnendrücker, E., arXiv:2605.23573 (2026) | verified (FT, sub-agent); initials of the second author not confirmed |
| Morozov, O. P., Kurshakov, V. A., Timofeev, I. V., arXiv:2610.01429 (2026) | verified (FT, read) |
| Meng, G., Kormann, K., Poulsen, E., Sonnendrücker, E., arXiv:2504.02047 (2025) | verified (FT, read); proposal §12 authorship now confirmed |
| Brizard, A. J., Tronci, C., Phys. Plasmas 23, 062107 (2016); preprint arXiv:1602.05030 has a different title | verified (preprint partially read) |
| Cary, J. R., Brizard, A. J., Rev. Mod. Phys. 81, 693–738 (2009) | bibliographic record verified; full text **not read** |
| Tronko, N., Brizard, A. J., arXiv:1511.01005 (2015) | verified preprint; journal unverified |
| Brizard, A. J., arXiv:2406.05932 (2024) | verified (sub-agent) |
| Joseph, I., arXiv:2011.08945 | verified preprint (secondary for Northrop orderings) |
| Northrop, T. G., *The Adiabatic Motion of Charged Particles* (1963) | **not read** |
| FLEKS docs, https://henry2004y.github.io/flekspy/algorithm.html | read (documentation) |
| Chen, Y., Tóth, G. et al., CPC 287, 108714 (2023) (FLEKS) | verified (NSF-PAR record); FT not read |
| Shou, Y. et al., arXiv:2108.05425 (JCP 446, 110656, 2021) | read v1 |
| Daldorff, L. K. S. et al., JCP (2014) | partially verified (volume not confirmed) |
| Tóth, G. et al., JGR 122 (2017), doi:10.1002/2017JA024189 | verified (record); c statement NOT FOUND |
| Item-2 sources [L01]–[L20] | listed with status in `decision_scales.py` (`REFS`) and §2 |
| Song, M.-Y. et al., J. Phys. Chem. Ref. Data 50, 023103 (2021) | verified (FT); Itikawa & Mason 2005 table **not read** |
| Kamaletdinov, S. R. et al., JGR 129, e2024JA032755 (2024) | verified (ABS) |
| Poppe, A. R. et al., GRL 41, 3766 (2014) | verified (ABS) |

## 7. Could not verify or not found (consolidated)
- **Thresholds.**
  - The CHIMP ε formula (Sorathia 2018 Eq. 3).
  - The Birn 2004 switching value.
  - Any published threshold for E∥, v_E/(ΩL_E), ω/Ω_e, k⊥ρ_e, B*∥/B, B_min or ν_en/Ω_e.
  - The numeric κ cut-offs in Büchner & Zelenyi's own text (abstract read only).
- **Primary texts not read.**
  - Cary & Brizard 2009 ordering statements.
  - Northrop 1963.
- **Reduced c.** The c_sim values and criteria in Daldorff 2014, Tóth 2016/2017, and the FLEKS paper full text.
- **Item 2 inputs.**
  - Wake B enhancement, boundary gradient scale and T_e.
  - Crustal source depths.
  - Photoelectron density and λ_D.
  - Near-vent H2O densities.
  - Itikawa & Mason 2005 table values.
