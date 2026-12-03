# Application screen for the ECSIM streaming instability: solar-wind interaction with moons and planets, and the solar corona

**Version 2.** The user concurred with the application-screen plan and designated this machine for development and a cluster for heavy testing. Section 12.1 defines the handoff. This plan supersedes the v1 draft. All application runs below are proposed. The calculators give design values. Prior linked measurements refer to the archived slab fixtures only. [Review of the preceding revision](../../../test_output/gc_pic/application-screen-proposal.20261202/REVIEW_v2.md) · [Slab results](../../../test_output/gc_pic/phase2-slab-mechanism-tests.20261202T1815Z/results.md)

## 0. Summary

Start with a periodic, co-drifting solar wind at 45° to the magnetic field and a matched rest control. Check the scorer on a resolved stable wave and on the archived growing and detuned slab modes. Change the timestep and the mesh spacing independently. This tests whether a signal follows a physical wavelength, a particle streaming alias or the near-Nyquist curl response. The stable-wave calibration uses the plasma rest frame. The 14 prospective pilot executions span 83.56–110.60 core-hours across three GMRES cost scenarios. Start development and short production-path checks on this machine. Transfer the paired pilot, fine-mesh runs and full-duration campaigns to the cluster after measuring both meshes there (§12).

The reported operating envelope consists of individual configurations with evidence over the intended duration. Extend first to wake beams, a gyrotropic pickup population and thermal coronal plasma. The beam-resolution benchmark and the driven boundaries each require a separate feasibility decision. Prototype a compatible curl only if the measured mode follows the stencil degeneracy under refinement. If growth persists at the same physical wavelength, test the coupled particle response and parallel loading first.

## 1. Purpose, scope and status semantics

Use the production ECSIM step, GC electrons and full-orbit ions. Score amplification, heating and drift over a proposed periodic horizon of 100 main-ion inverse gyrofrequencies. For bounded tests use the relevant particle and wave travel times (§9). The application literature motivates the population choices. All results here concern numerical verification. The cases have provisional AS identifiers.

| Run status | Required evidence |
|---|---|
| PASS | All applicable frozen criteria for the declared scope and duration met with sufficient sensitivity. |
| FAIL | An applicable frozen limit is demonstrably exceeded and the cause required by that criterion is established. |
| INCONCLUSIVE | Duration, precision, branch identification, physical reference or statistical power is insufficient for a verdict on an executed case. |
| ERROR | Setup, loader, solver certification, required control or scorer failed its validity check. |
| SKIPPED | A required capability or predecessor is unavailable. |

Assign physical, numerical, mixed or unresolved labels to individual modal signals. Record diagnostic outcomes separately from formal roadmap gates. The proposed thresholds and new reference or boundary contracts require a freeze before scored executions. Use separate planning/control and scoring data. Changes motivated by scored output require a new prospective packet and independent confirmation.

## 2. Physics applications and why narrow streams matter (with references)

### 2.1 Moon and other airless bodies in the solar wind

- **Body frame and wake.** In the body frame the solar-wind protons are a fast, comparatively cold beam: u ≈ 400 km/s, about 14.5 v_ti at 1 AU (§2.5; Wilson et al. 2018 give the 1-AU temperature statistics). The Moon absorbs the incident plasma and leaves a cavity downstream.
- **Wake refilling.** WIND first observed the lunar wake in detail. It saw a density depletion extending past the optical shadow and **two cold ion beams refilling the cavity** (Ogilvie et al. 1996).
- **Refilling models.** The refilling is modelled as plasma expansion into a vacuum, with electrostatic shocks and electromagnetic instabilities (Birch & Chapman 2001, PIC; Holmström & Eliasson 2012; arXiv:2505.12497).
- **Reflected protons.** About 0.1–1% of solar-wind protons are scattered back from the lunar surface (Saito et al. 2008, Kaguya MAP-PACE). Magnetic anomalies reflect more.
- **Pickup ions.** Lunar pickup ions are observed out to about 20,000 km and are correlated with sputtering (Halekas et al. 2012, ARTEMIS).

These populations give distinct tests of drift, velocity spread and gyrophase. Barnes & Chacón studied aliasing in electrostatic energy-conserving PIC. The magnetized GC/FO system here needs its own stability measurements.

### 2.2 Solar wind upstream of Mercury, Venus and Mars

SW-3 and SW-5 represent pickup and reflected ion distributions. Mercury has an intrinsic planetary magnetic field. The periodic cases address numerics of its upstream plasma. A global Mercury interaction requires the intrinsic field and its magnetospheric boundaries. Venus and Mars provide induced-magnetosphere applications. [MESSENGER field measurements](https://pubmed.ncbi.nlm.nih.gov/21960627/)

### 2.3 Magnetospheric moons (Enceladus, Europa)

**Enceladus.**

- Cassini found a dynamic atmosphere through magnetic-field draping (Dougherty et al. 2006) and a south-polar water-vapour plume (Hansen et al. 2006, UVIS; escape rates quoted at about 150–200 kg/s).
- Corotating plasma overtakes the moon at ≈ 26.4 km/s. Tokar et al. (2006) inferred a pickup loading of about 100 kg/s from the flow interaction. Section 9.4 distinguishes this from net creation of plasma mass.
- Hybrid simulations reproduce Cassini MAG data with an absorbing body, a depletion wake, a pickup tail and an Alfvén-wing system (Kriegel et al. 2009). Charged dust modifies the wings (Kriegel et al. 2011).

**Europa.** Plasma conditions vary strongly between hot/tenuous and cold/dense states (Bagenal et al. 2015).

**Why these regimes matter here.** The flows are sub-Alfvénic (M_A ≈ 0.1–0.5) with cold heavy pickup ions (narrow rings). AMPS already contains Enceladus, Europa and Moon applications (`srcEnceladus`, `srcEuropa`, `srcMoon`). `srcEnceladus` includes H₂O⁺/OH⁺/O⁺/H⁺, electrons and dust species and a plume model, which can supply inputs after the production coupling and source budgets in §9 have been demonstrated.

### 2.4 Solar corona

- **Thermal background.** The coronal and inner-heliosphere plasma is multi-scale and kinetic. Non-Maxwellian features (beams, strahl, anisotropies) drive microinstabilities (Verscharen, Klein & Maruca 2019). Report thermal drift ratios for both the physical and simulated masses. Determine stability for the actual electromagnetic discretization.
- **Beams.** Flare-accelerated electron beams produce type III radio bursts through beam–plasma (Langmuir) instability (review: Reid & Ratcliffe 2014). Fully kinetic PIC has demonstrated fundamental and harmonic plasma emission from relaxing beams (Thurgood & Tsiklauri 2015).
- **Why this regime matters here.** GC electron beams streaming along B are the slab's own mechanism.
- **Physical instabilities must be separated.** Beam cases also contain true instabilities (bump-on-tail, whistler heat-flux, ion–ion), so the screen must separate them (§10.5).

### 2.5 Physical regimes (indicative typical values; `regimes.out`)

| Case | ω_pe/Ω_e | u/v_ti | u/v_te | v_te/c | M_A | β | d_i (km) | ρ_e (km) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Moon, solar wind 1 AU (5 cm⁻³, 5 nT, T_e 12 eV, T_i 8 eV, 400 km/s) | 143 | 14.5 | 0.28 | 0.0048 | 8.2 | 1.6 | 102 | 1.65 |
| Lunar wake, 400 km/s body-frame bulk, n = 0.05 / 0.5 cm⁻³ | 14.3 / 45.2 | 14.5 | 0.275 | 0.0048 | 0.82 / 2.59 | 0.016 / 0.16 | 1020 / 322 | 1.65 |
| Mercury 0.39 AU / Venus 0.72 AU / Mars 1.52 AU | 68 / 111 / 151 | 10.6 / 12.9 / 18.3 | 0.25–0.30 | ≈0.005 | 3.9 / 6.4 / 8.7 | 0.5–1.3 | 36 / 66 / 161 | 0.3–2.5 |
| Enceladus (70 cm⁻³, 325 nT, W⁺ A = 17, T_i 30 eV, T_e 2 eV, 26 km/s) | 8.3 | 2.0 | 0.04 | 0.002 | 0.13 | 0.009 | 112 | 0.010 |
| Europa (100 cm⁻³, 450 nT, A = 20, T_i 100 eV, T_e 20 eV, 100 km/s) | 7.1 | 4.6 | 0.05 | 0.006 | 0.46 | 0.024 | 102 | 0.024 |
| Corona 2 R_s (3×10⁶ cm⁻³, 0.7 G, 1.5 MK, 120 km/s) | 7.9 | 1.1 | 0.03 | 0.016 | 0.14 | 0.064 | 0.13 | 4×10⁻⁴ |
| Active-region corona (10⁹ cm⁻³, 50 G, 1.5 MK) | 2.0 | 0.09 | 0.002 | 0.016 | 0.003 | 0.004 | 0.007 | 5×10⁻⁶ |

---

## 3. The numerical method under test (AMPS ECSIM, as implemented)

### 3.1 Grid and discrete curl

- **Staggering:** E at cell corners g, B at cell centres c, uniform spacing h_j.
- **Curl operators:** C_E (corner E → centre curl) and C_B (centre B → corner curl), with C_B = C_Eᵀ in the volume inner product. Both use the face-averaged (2×2) difference (`ecsim/get_stencil.cpp`; `_PIC_STENCIL_NUMBER_` = 81).
- **Fourier symbol:** removing the stagger phase, the curl acts as i**d**× with

$$ d_j(\mathbf k)=\frac{2}{h_j}\sin\frac{k_jh_j}{2}\prod_{l\ne j}\cos\frac{k_lh_l}{2}. $$

  A single Nyquist component can leave the derivative along that same axis large. Record the full discrete vector, wave polarization and projection along the streaming population for every claimed blind mode. This symbol applies to the periodic compact operator at corrCoeff = 0.

### 3.2 Field update (θ-scheme, Lapenta 2017)

$$ \mathbf B^{n+1}=\mathbf B^n-c\Delta t\,C_E\mathbf E^{n+\theta}, $$
$$ \mathbf E^{n+\theta}-\mathbf E^n=\theta c\Delta t\,C_B\mathbf B^n-(\theta c\Delta t)^2C_BC_E\mathbf E^{n+\theta}-4\pi\theta\Delta t\,\mathbf J^{n+\theta},\qquad \mathbf J^{n+\theta}=\hat{\mathbf J}+M\mathbf E^{n+\theta}. $$

Linear system, solved by GMRES with the `BlockJacobiMass` preconditioner (tolerance 10⁻¹²):

$$ \big[I+(\theta c\Delta t)^2C_BC_E+4\pi\theta\Delta t\,M\big]\mathbf E^{n+\theta}=\mathbf E^n+\theta c\Delta t\,C_B\mathbf B^n-4\pi\theta\Delta t\,\hat{\mathbf J},\qquad \mathbf E^{n+1}=\frac{\mathbf E^{n+\theta}-(1-\theta)\mathbf E^n}{\theta}. $$

Set θ = 1/2. Record the operator, corrCoeff = 0, Gauss correction OFF for the baseline, polarization ON, direction-history mode, unit basis, particle mover and preconditioner in the manifest. Certify the true residual of the returned solver unknown against the declared tolerance at every scored step. Distinguish this algebraic residual from the discrete Gauss residual. The slab cost of 19–25 matvecs at cΔt/h ≈ 2.25 is a pilot timing reference. [Production solver and Gauss contracts](PHASE3_DESIGN.md)

### 3.3 Particle advance

**Full-orbit ions** (Lapenta2017 mover). With β_p = q_pΔt B^n(x_p^{n+1/2})/(2m_pc) and [β]_× v ≡ β × v:

$$ \alpha_p=\frac{I-[\boldsymbol\beta_p]_\times+\boldsymbol\beta_p\boldsymbol\beta_p^{T}}{1+\beta_p^2},\qquad \bar{\mathbf v}_p=\alpha_p\Big(\mathbf v_p^n+\frac{q_p\Delta t}{2m_p}\mathbf E^{n+\theta}(\mathbf x_p^{n+1/2})\Big), $$
$$ \mathbf v_p^{n+1}=2\bar{\mathbf v}_p-\mathbf v_p^n,\qquad \mathbf x_p^{n+3/2}=\mathbf x_p^{n+1/2}+\Delta t\,\mathbf v_p^{n+1}. $$

**GC electrons** (`gyro/gc_implicit_response.h`, `gyro/gyro_mover.cpp`).
In mover units (SI form, or NORM with c = 1), set $\mathbf b=\mathbf B/|B|$, $\mathbf B^*=\mathbf B+(m v_\parallel^n/q)\nabla\times\mathbf b$, $B^*_\parallel=\mathbf b\cdot\mathbf B^*$ and $\mathbf H=\mathbf B^*/B^*_\parallel$. For the lagged option, $\dot{\mathbf b}=(I-\mathbf b\mathbf b^T)(\mathbf b^n-\mathbf b^{n-1})/\Delta t$ at the deposition position. Set this term to zero in the lag-OFF comparison. At the field solve stage use

$$
\mathbf E^*=\mathbf E^{n+\theta}-(\mu/q)\nabla|B|-(m v_\parallel^n/q)\dot{\mathbf b},\qquad
\bar v_\parallel=v_\parallel^n+\frac{q\Delta t}{2m}\mathbf H\cdot\mathbf E^*,
$$

$$
\bar{\mathbf V}=\bar v_\parallel\mathbf H+
\frac{\mathbf E^*\times\mathbf b}{B^*_\parallel}+
\frac{m(I-\mathbf b\mathbf b^T)(\mathbf E^{n+\theta}-\mathbf E^n)}
     {q|B|^2\theta\Delta t}.
$$

The last term is present with polarization ON. Deposition and push use the same affine response at $X^{n+1/2}$ for velocity current. The parallel update gives $v_\parallel^{n+1}=2\bar v_\parallel-v_\parallel^n$. R1 predicts a transport point from the old-position response, gathers the fields again and advances the position with the transport velocity there. Include the S₂ centre magnetization and the active moving-magnetization terms for the selected configuration. Record hard kernel failures and soft ordering flags separately. [Response equations](gc_implicit_response.h) · [Transport and field levels](gyro_mover.cpp)

### 3.4 Current and mass matrix (CIC shapes W_g)

$$ \hat{\mathbf J}_g=\frac1V\sum_p q_pw_pW_g(\mathbf x_p^{n+1/2})\,\hat{\mathbf v}_p,\qquad M_{gg'}=\frac1V\sum_p q_pw_pW_g(\mathbf x_p)W_{g'}(\mathbf x_p)\,R_p, $$

with:

- FO: v̂ = α v, R = (qΔt/2m)α;
- GC: v̂ = V̂, the field-independent velocity vector in §3.3, R = A. Add the magnetization current to obtain the full Ĵ.

M couples 27 corners per corner; accumulating it costs ≈ 4.5 µs per particle-step.

### 3.5 Energy identity

For periodic full-orbit ECSIM at θ = 1/2 the midpoint field work cancels the matching particle work up to solve and arithmetic errors. In the GC system the GCV-10 ledger also contains magnetic, transport and polarization remainders. Even an exact prescribed mirror field gives a signed physical-energy remainder under R1. Record the discrete ledger residual and the change in physical energy as separate quantities. For bounded runs include particle flux, surface work, Poynting flux, source power and absorber work. Streaming can transfer drift energy into waves and thermal motion while closing the total ledger. [GCV-10 mirror derivation](PHASE2_DERIVATIONS.md)

### 3.6 Reduced units

For one singly charged ion, $d_i=v_A/|\Omega_i|$, $\omega_{pe}/|\Omega_e|=(c_{\rm sim}/v_A)\sqrt{m_e/m_i}$, $d_e=c_{\rm sim}/\omega_{pe}$, $\lambda_{De}=v_{te}/\omega_{pe}$ and $\rho_e=v_{te}/|\Omega_e|$. Use $v_{ts}=\sqrt{T_s/m_s}$ throughout with temperature in energy units.

For mixtures use $v_A=B/\sqrt{\mu_0\sum_i n_i m_i}$, $n_e=\sum_i Z_i n_i$, and $\omega_{ps}^2=\mu_0 c_{\rm sim}^2 n_s q_s^2/m_s$ in the equivalent reduced-speed SI system. Quote all ion cyclotron frequencies individually. For the grid comparison keep the reference length $d_{i0}=\sqrt{m_{\rm main}/(\mu_0 n_e e^2)}$ fixed when a singly charged minor population replaces some main ions. The tabulated Ω_i uses the main ion. Use AMPS NORM with the declared speed basis for reduced-c experiments. Verify the realized charge, mass, fields, normalization and frequency ratios from the initialized executable. SI field storage uses $\mathbf E_0=-\mathbf u\times\mathbf B_0$ in V/m. [AMPS unit conventions](../ecsim/README.md)

---

## 4. Instability mechanism and predictive model

### 4.1 Aliasing of a drifting population

A population drifting at u_s samples a grid Fourier mode k through its shape:

$$ \mathbf E(\mathbf x_p(t))=\hat{\mathbf E}\sum_{\mathbf p\in\mathbb Z^3}\hat S(\mathbf k_{\mathbf p})\,e^{i\mathbf k_{\mathbf p}\cdot\mathbf x_{0}}\,e^{i(\mathbf k_{\mathbf p}\cdot\mathbf u_s-\omega)t},\qquad \mathbf k_{\mathbf p}=\mathbf k+2\pi\Big(\frac{p_x}{h_x},\frac{p_y}{h_y},\frac{p_z}{h_z}\Big),\qquad \hat S=\prod_j{\rm sinc}^2\frac{k_{\mathbf p,j}h_j}{2}\ \text{(CIC)}. $$

The deposit has the same structure. The response therefore has Doppler resonances at ω = k_p·u_s for every alias p, with weight Ŝ²(k_p) times the static-site factors.

### 4.2 Semi-discrete dispersion (screening form)

$$ \Big[\tilde\omega^2\Big(I+\sum_s\sum_{\mathbf p}\hat S_s^2(\mathbf k_{\mathbf p})\,\chi_s(\omega-\mathbf k_{\mathbf p}\cdot\mathbf u_s,\mathbf k_{\mathbf p})\Big)-c_{\rm sim}^2\big(|\mathbf d|^2I-\mathbf d\mathbf d^{T}\big)\Big]\hat{\mathbf E}=0,\qquad \tilde\omega=\frac{2}{\Delta t}\tan\frac{\omega\Delta t}{2}. $$

Use the displayed relation as a candidate-mode predictor. A Doppler-shifted cold susceptibility omits parts of a drifting electromagnetic response, including the perturbed magnetic force and density current. The linked response also depends on time staggering, the consistent mass matrix, full-orbit gyromotion, the GC magnetic gather and time aliases. The field uses the actual discrete curl vector. For the archived cold parallel-stream slab, the reduced predictor uses

$$ (\omega^2-\omega_c^2)(1-\chi\cos^2\alpha)=\omega^2\chi\sin^2\alpha,\qquad \cos\alpha=d_z/|\mathbf d|,\qquad \omega_c=\tfrac{2}{\Delta t}\arctan\tfrac{c|\mathbf d|\Delta t}{2}. $$

### 4.3 Resonance predictor calibrated on the slab

For field branch j (frequency ω_j(k), polarization ê_j), population s and alias p:

$$ \Delta=\min_{\ell\in\mathbb Z}|\omega_j-\mathbf k_{\mathbf p}\cdot\mathbf u_s-2\pi\ell/\Delta t|,\qquad \delta=\Big(\tfrac12\,|\omega_j|\,\omega_{ps}^2\,W_{s,\mathbf p}\,|\hat{\mathbf e}_j\cdot\hat{\mathbf u}_{s,\rm eff}|^2\Big)^{1/3},\qquad \text{resonant if }\Delta/\delta\le2,\quad \gamma_{\rm res}=\tfrac{\sqrt3}{2}\delta. $$

- û_eff = b for GC electrons (only E∥ couples to the parallel streaming).
- For ions the longitudinal streaming projection is an initial cold high-frequency hypothesis. Test the full electromagnetic ion response before using this width for classification.
- W is the product of the alias weights and the static-site factors.

**Slab calibration.** Use the archived signed-amplitude, detuning, cold-null, frequency and long-duration profile tests with their individual frozen observables and bounds. H1 measured ω = 0.5622 in its archived units. H2 grew by 477 at the final sample while H3 ended at 0.993. H6 compares unseeded cold and streaming modal amplitudes. M1 compares coarse full-horizon profile drift. The refined frequency agreed within about 1% and measured growth differed from the prediction by up to about 35% in the reported comparisons. The coarse paired growth prediction was about three times too high. The refuted off-resonance branch supplies no reference rate. [Predeclared tests](../../../test_output/gc_pic/phase2-slab-mechanism-tests.20261202T1815Z/PLAN.md) · [Measured results](../../../test_output/gc_pic/phase2-slab-mechanism-tests.20261202T1815Z/results.md) · [Model accuracy](../../../test_output/gc_pic/phase2-slab-mechanism-tests.20261202T1815Z/analysis/RECOMMENDATION.md)

### 4.4 Extension for this screen (task P1)

1. Re-score H1–H6 and M1 using the original individual contracts. Preserve the coarse bias and the measured limits on growth in null cases.
2. Enumerate the actual Fourier lattice and signed polarizations. Start with spatial aliases in [−3,3]³, check convergence of the alias sum and wrap frequency differences over temporal aliases. Include the particle time levels and cyclotron harmonics where applicable.
3. For warm loads use the declared distribution and check velocity-quadrature convergence against a kinetic reference. Demonstrate that discrete velocity classes do not introduce new unstable roots.
4. Validate the extension on a resolved drifting full-orbit ion branch and on a branch retained by GC electrons. Compare frequency, polarization, damping/growth and refinement at the same physical wavevector against an independent reference. Freeze per-branch error budgets before these tests. An unsupported predictor can nominate modes for investigation. It cannot certify an application case.

Write the predictions, branch applicability, modes, uncertainties and scoring windows to a hashed, read-only manifest before the scored runs. Monitor unseeded sectors beyond the selected modes.

### 4.5 Growth budget

With T_app = 100 Ω_i⁻¹ the critical growth is

$$ \gamma_{\rm crit}=\frac{\ln 10}{T_{\rm app}}=0.023\,\Omega_i. $$

In bounded flows the convective form applies (§9.6).

---

## 5. Physical (true) instabilities: linear-theory references (task P3)

Implement an independent NumPy reference for the supported branches. Match the loaded distributions, species masses, light speed and frame. Compute the plasma dispersion function with the Landau continuation, Z(ζ) = i√π w(ζ). Check the Weideman approximation in the complex sector of every growing or damped root using independent function values and dispersion residuals.

**Unit tests:**

- Z(0) = i√π;
- Z′ = −2(1 + ζZ);
- sector-appropriate large-|ζ| asymptotics with the Landau term in the lower half-plane;
- Taylor series for |ζ| < 2;
- cold limits.

**Electrostatic, propagation parallel to B** (beam–plasma, ion–ion):

$$ 1+\sum_s\frac{1}{k^2\lambda_{Ds}^2}\Big[1+\zeta_s Z(\zeta_s)\Big]=0,\qquad \zeta_s=\frac{\omega-ku_s}{\sqrt2\,k\,v_{ts}},\quad v_{ts}=\sqrt{T_s/m_s}. $$

**Electromagnetic, parallel, drifting bi-Maxwellians** (gyrotropic drifting bi-Maxwellians, Gary 1993):

$$ \omega^2-k^2c_{\rm sim}^2+\sum_s\omega_{ps}^2\Big[\zeta_s^0Z(\zeta_s^\pm)+\Big(\frac{T_{\perp s}}{T_{\parallel s}}-1\Big)\big(1+\zeta_s^\pm Z(\zeta_s^\pm)\big)\Big]=0, $$
$$ \zeta_s^0=\frac{\omega-ku_s}{kv_{\parallel s}},\qquad \zeta_s^\pm=\frac{\omega-ku_s\pm\Omega_s}{kv_{\parallel s}},\qquad v_{\parallel s}=\sqrt{2T_{\parallel s}/m_s}. $$

In the cold limit this reduces to the R/L dispersion, which is a unit test.

**Cold weak-beam check:** γ_max ≈ (√3/2)(n_b/2n)^{1/3} ω_pe.

Check the full-kinetic root against the dynamics retained by the GC model. Electron cyclotron-resonant heat-flux growth requires particular care. A gyrotropic ring needs its own distribution derivative or an independently verified kinetic solver. A newborn phase-bunched cloud needs a time-dependent reference. For oblique modes without an applicable reference, retain the unresolved classification. [General gyrotropic dispersion solver](https://arxiv.org/abs/1803.04697)

---

## 6. Default parameters (`defaults.py` → `defaults.out`)

Size the periodic baseline at $m_{e,\rm sim}=m_p/100$ and 32×32×16 cells. Start with 16 markers per cell per main species and eight per minor population. Assign each its declared represented number fraction. Use $h=0.5d_{i0}$ for planetary cases and $0.2d_{i0}$ for coronal cases. The timestep for a new moving baseline is $\min(0.25h/v_{\rm stream,max},\,0.1/|\Omega_i|)$, with the largest body-frame magnitude of a prescribed population bulk or beam mean. Record separate thermal and ring-speed crossing distributions, including the tails. Rest, timestep and mesh controls inherit the parent settings as specified in §8.

For singly charged mixtures let $\bar m_i=\sum_i n_i m_i/n_e$. Start at $c_{\rm sim}=\max(20v_A,20|\mathbf U|,10v_{te},3v_{b,\rm grid},2\sqrt{\bar m_i/m_e}\,v_A)$, where $v_{b,\rm grid}$ is the largest declared beam mean speed on the grid. This floor enforces $\omega_{pe}/|\Omega_e|\ge2$. For CO-3 use the fastest body-frame beam at a given beam–core separation across its fraction scan to choose one $c_{\rm sim}$ and one timestep. Use each population's **actual** velocity for its Courant number and alias prediction. Check mass and light-speed sensitivity for each claimed branch and observable.

| Baseline (density in cm⁻³) | $c_{\rm sim}/v_A$ | $\omega_{pe}/\lvert\Omega_e\rvert$ | $\rho_e/h$ | $\lvert\Omega_i\rvert\,\Delta t$ | Steps through $T_{\rm app}$ |
|---|---:|---:|---:|---:|---:|
| SW-1 moving / matched rest | 164.04 | 16.40 | 0.1390 | 0.01524 | 6,562 |
| SW-2 moving / matched control, n = 0.05 | 20.00 | 2.00 | 0.01390 | 0.10000 | 1,000 |
| SW-2 moving / matched control, n = 0.5 | 51.87 | 5.1875 | 0.04396 | 0.046754 | 2,139 |
| SW-3 with 1% Na⁺ / O⁺ replacing protons | 181.19 / 175.92 | 16.40 | 0.1390 | 0.01524 | 6,562 |
| SW-4, 45°, strahl–core separation $3v_{te}$ | 164.04 | 16.40 | 0.1390 | 0.0047604 | 21,007 |
| SW-6 Enceladus / Europa | 82.46 / 89.44 | 2 / 2 | 0.000792 / 0.001994 | 0.1 | 1,000 |
| CO-1 moving / matched rest | 20 | 2 | 0.06305 | 0.1 | 1,000 |
| CO-3 coarse, separation 6.3 / 12.6 $v_{te}$, each at both fractions | 24.22 / 48.02 | 2.422 / 4.802 | 0.06305 | 0.0061942 / 0.0031234 | 16,145 / 32,017 |
| CO-5, proton beam–core separation $5v_{ti}$ | 20 | 2 | 0.06305 | 0.065222 | 1,534 |

The calculator output lists every case, λ_De/h, h/d_e, body-frame beam speed, thermal and bulk crossings, integer duration and the thermal timestep divisor for §8.3. Its per-2,000-step cost column is labeled at 25 iterations for comparison. The pilot uses the scenarios in §12. [All sizing rows](proposal_checks/application_screen/defaults.out) · [Calculator](proposal_checks/application_screen/defaults.py)

**Application similarity.** SW-1 has $u/v_{te}=1.18$ at the inflated mass and 0.275 at the physical mass. At fixed electron density a 1% Na⁺ replacement increases the ion mass density by 22%. The two heavy-moon rows use their stated single effective water-group or heavy-ion masses for both core and pickup. Matching their physical $\omega_{pe}/|\Omega_e|$ of 8.26 and 7.13 at the simulation masses would require $c_{\rm sim}/v_A$ of about 341 and 319. Use those values as comparison points. Measure true solver residuals and timings at the large Courant numbers before budgeting. For physical interpretation report $k_\perp\rho_e$, magnetic variation along the orbit, $B^*_\parallel/|B|$, and plasma-frame and resonant-particle frequencies relative to $|\Omega_e|$, including disturbed regions and predictor points. A small thermal radius in cell units alone gives no ordering certificate.

**CO-3 has two distinct tests.** For separation $D=v_{b\parallel}-v_{c\parallel}$, the nominal core-frame cold resonance gives $k_{\rm res}h\simeq\omega_{pe}h/D$. With the common numerical settings for each fraction pair this is 6.10 for $D=6.3v_{te}$ and 6.05 for $D=12.6v_{te}$, about 1.03–1.04 cells per wavelength. Use the warm root for the actual loaded core density and drifts when scoring. Both nominal modes exceed the parallel Nyquist limit π. Both coarse rows are alias stress tests. The body-frame beam speed is 0.0235–0.0237 or 0.0466–0.0471 times physical c over the respective fraction pairs. For the fastest beam in each pair $v_{b,\rm grid}=c_{\rm sim}/3$. A cold midpoint oscillator at $\omega_{pe}\Delta t=1.5$ has frequency $2\arctan(0.75)/\Delta t\simeq0.858\omega_{pe}$.

For the separate resolved longitudinal benchmark, solve §5 at the declared return drift, density fraction and thermal widths. Enumerate $k_\parallel=2\pi m/L_\parallel$ and choose a box containing an unstable mode and its neighboring bins. Starting at fixed physics with eightfold finer parallel spacing gives about 8.2–8.3 cells per nominal resonant wavelength. Compare an additional spatial refinement and an independent timestep halving at fixed physical box, mode and observation time. Reduce the step for the initial resolved case until the midpoint dispersion error fits its declared reference budget. Check frequency, growth, polarization, particle-count sensitivity and GC model coverage. Freeze these criteria and the cost separately. The scope is electrostatic beam growth along a uniform field. A type III emission prediction would additionally require electromagnetic emission physics.

---

## 7. Initial conditions (periodic stages)

### 7.1 Equilibrium and matched frames

Use $\mathbf u=u\hat x$ and $\hat b=(\cos\theta_{uB},0,\sin\theta_{uB})$ for the solar-wind angle scan. Use the stated field-aligned axis for the coronal beams. Initialize $\mathbf E_0=-\mathbf u\times\mathbf B_0$ in SI storage or $-\mathbf u\times\mathbf B_0/c$ in Gaussian solver units. Verify that both particle paths recover the same perpendicular bulk electric drift in a uniform field after averaging the full-orbit gyromotion.

Require $\sum_s q_s n_s=0$ and $\sum_s q_s n_s\mathbf V_s=0$ for each neutral, current-free initial condition. For an electron core and a beam of electron number fraction $f$, let $\mathbf U=\sum_i Z_i n_i\mathbf V_i/n_e$ be the ion charge-weighted mean. Prescribe the beam–core separation $D\hat b$ and solve the two constraints together:

$$
\mathbf V_c=\mathbf U-fD\hat b,\qquad
\mathbf V_b=\mathbf U+(1-f)D\hat b.
$$

Their weighted electron mean equals $\mathbf U$ in all three components and their parallel separation is exactly $D$. For CO-5 the prescribed proton core is the 120 km/s outflow. Load its 1% proton beam at $\mathbf V_b=\mathbf V_{i,c}+5v_{ti}\hat b$ and use $\mathbf V_e=\mathbf V_{i,c}+0.01(5v_{ti})\hat b$ for current compensation. The pickup birth case has a separate transient-current target.

Use an identical direction-history switch for both frames. For every frame comparison copy the moving case's mass, $c_{\rm sim}$, field orientation, grid, timestep, initial thermal draws, seed convention and physical horizon into the rest run. Remove the common drift and its motional field. Match staggered sampling locations/times and transform perturbation phase and field components to the comparison frame. Finite-c Maxwell and the GC approximation admit a frame-dependent reference discrepancy. Derive it for the stated observable or measure it in a better-resolved pair. Without that bound, use the drift/rest difference as diagnostic evidence only.

### 7.2 Loader algorithms (test fixture, production particle objects)

**Positions** (random): stratified by cell, ppc per cell, uniform within the cell, with fixed RNG seeds.

**Full-orbit ions:**

- v = u_s + v∥ b̂ + v⊥(cos φ ê₁ + sin φ ê₂);
- v∥ ~ N(0, T∥/m) (Box–Muller);
- v⊥ = √(−2 (T⊥/m) ln U) (Rayleigh);
- φ ~ U(0, 2π).

**GC electrons:**

- X uniform;
- v∥ = u_e∥ + N(0, T_e∥/m_e);
- μ = m_e v⊥²/(2B), with v⊥ drawn from the Rayleigh distribution of T_e⊥;
- E×B and the other drifts come from the mover.

**Beam velocities for loaders, dispersion and sizing.** Define the kinetic distribution by the following species means. Evaluate the physical dispersion in its declared frame and the alias phases $\mathbf k_{\mathbf p}\cdot\mathbf V_s$ in the grid frame. Use the largest body-frame mean magnitude for timestep sizing (with the CO-3 fraction-pair convention in §6).

- **SW-2.** The primary Moon-frame test has $\mathbf U=400\,\mathrm{km/s}\,\hat x$, $\hat b=\hat z$, proton means $\mathbf U\pm100\,\mathrm{km/s}\,\hat b$ and electron mean $\mathbf U$. Each grid beam speed is 412.31 km/s. Initialize the motional E for $\mathbf U$. For the **matched plasma-frame control** subtract $\mathbf U$ from every population, set the background E to zero, retain both counterstreams and inherit the numerical settings at that density. The 400 km/s and 90° geometry prescribe a screening fixture; a local wake application supplies its measured or modeled flow and angle.
- **SW-4 and CO-3.** Apply §7.1 with $D=3v_{te}$ and $f=0.05$ for the strahl, or $D=6.3,12.6\,v_{te}$ and $f=0.001,0.01$ for the field-aligned coronal beam. At 45° the SW-4 grid beam speed is 1,280.56 km/s. Adding all $3v_{te}$ to the ion mean before compensating the core would generate a beam–core separation of $3/0.95=3.158\,v_{te}$. Use the exact target separation at every field angle.
- **SW-5.** Specify the incident and reflected ion velocities in the Mars/body frame. Reverse the incident parallel component and keep its transverse drift, $\mathbf V_r=\mathbf U-2(\mathbf U\cdot\hat b)\hat b$. Hence the beam–incident separation is $-2(\mathbf U\cdot\hat b)\hat b$, the speed magnitude is 400 km/s, and the electrons follow the ion charge-weighted mean. Freeze a field angle with a nonzero incident parallel component before running this idealized reflection case.
- **CO-4 and CO-5.** For CO-4 the two symmetric electron offsets are relative to the stationary thermal core. For CO-5 the added proton beam speed is 675.71 km/s on the grid with the stated outflow. Electron compensation leaves the prescribed proton separation intact.

Use the declared widths (electron beam $T_{\rm core}/10$ for the periodic matrix, ion beam $T_i$). Save all population fractions and reconstruct the loaded weighted velocities. Check **both** beam–core separations and total current before scoring. Retain the signed vector components in the run manifest.

**Pickup equilibrium.** In the frame moving with the main ions, use a uniform gyrophase, a ring of radius $|u_\perp|$ in velocity space and parallel offset $-u_\parallel$ for the idealized pickup of stationary neutrals. Add the declared isotropic neutral spread (test input $T_n=0.1$ eV) and transform back to the body frame. Compensate the parallel current. Check all three components of the net weighted current. For a separate birth transient, initialize at the neutral velocity in the body frame with the same spread. At zero neutral mean a singly charged fraction $f$ replacing a co-drifting ion fraction gives $\mathbf J_\perp(0)=-ef n_e\mathbf u_\perp$. Compare the ensuing gyromotion, currents and energy transfer with a resolved transient reference.

**Moment matching.** Match represented number, mean and pressure tensor independently for each population. Preserve the declared ring radius distribution, gyrophase distribution, thermal widths and counterstreams. Verify these quantities from the loaded markers and record the residual local charge/current noise after deposition. Use random and scrambled low-discrepancy positions/velocity quantiles at the same physical loading. Reuse random draws across the signs of a seed and use independent realizations to assess variability.

### 7.3 Signed seeds

Use real signed perturbations of nominal amplitude $\varepsilon=10^{-6}$ relative to a fixed, nonzero reference field. For a transverse seed project the polarization onto the null space of the **implemented discrete divergence** at that bin. For a longitudinal seed initialize the compatible charge, current and fields. Prepare particle positions at half time, velocities at integer time and magnetic history consistent with the selected branch. Check initial discrete Gauss and magnetic-divergence residuals against their separate shot-noise and arithmetic budgets. For a mode with degenerate symbol, declare the polarization and initialization explicitly. Each linear-response set uses zero, $+\varepsilon,-\varepsilon,+\varepsilon/2,-\varepsilon/2$ with common marker draws.

### 7.4 Stage-A startup and control checks

- Verify the field levels, normalization and motional field in the selected units. Require the field error at roundoff and the analytic electric drift accurate to $10^{-12}$ in units of the declared nonzero reference speed.
- For each species measure represented charge, mean velocity and pressure. Check its integrated current against $q_s n_s\mathbf u_s$ and then the vector sum against the equilibrium or transient target. Distinguish exact weighted moment matching from locally noisy CIC current. Audit the first assembled midpoint current using the response at the actual half-position. In a birth case compare midpoint current with its **midpoint** prediction, separately from the initial current.
- Verify the returned field-solve unknown against the declared residual tolerance, and measure Gauss's law each step. A transverse wave must preserve the declared initial constraint budget. A matched pair must recover the same thermal pressure tensor to its loading tolerance.
- Before the scored matrix, recover an independently predicted stable low-frequency wave, re-score the archived growing H2 and detuned H3 controls, and reproduce their respective archived outcomes. If the scorer cannot distinguish them, stop before assigning application verdicts.

---

## 8. Periodic test matrix (stages B and C)

### 8.1 Solar wind, moons and planets

| ID | Population and role | Required comparisons |
|---|---|---|
| AS-SW-1 / SW-1z | Neutral co-drifting solar wind and matched rest | Start at 45° with the §12 pilot. Extend to 90° and 0°, quiet/random and increased particles per cell. Match a rest control at each scored setting. |
| AS-SW-2 / SW-2z | Moon-frame flow at 400 km/s perpendicular to B carrying two equal-density proton beams at ±100 km/s relative to the bulk | At each density run the convecting primary and its matched zero-convection control, retaining both streams. Compare the loaded-distribution root at the actual parallel modes and refine the timestep. |
| AS-SW-3 | SW-1 at 45° with 1% Na⁺ or O⁺ replacing protons | Score each gyrotropic ring equilibrium separately. Schedule the birth transient only with its own reference. |
| AS-SW-4 | SW-1 at 45° with 5% electron strahl at a separation of 3 v_te from the compensated electron core | Timestep pair, retained-branch check and full-kinetic comparison where cyclotron physics matters. |
| AS-SW-5 | Mars-like wind including 10% reflected protons with body-frame parallel reversal and common transverse drift (§7.2) | Specify field angle and compensated electron current before freeze. Use the declared field-aligned reversal and compare timestep levels. |
| AS-SW-6 | Heavy-ion core at each moon with 1% of the same effective ion mass in a pickup population | Gyrotropic ring and separate birth option. Compare reduced light speeds at fixed grid, mass and step. Pair Europa’s thermal stress point with a same-grid half-step run (§8.3). |

### 8.2 Corona

| ID | Population and role | Required comparisons |
|---|---|---|
| AS-CO-1 / CO-1z | Thermal e/p at 1.5 MK, 120 km/s along B, and matched rest | Run the thermal case first with the timestep and frame controls. |
| AS-CO-2 | Active-region thermal plasma at 10 km/s along B | Timestep pair, local GC ordering and light-speed sensitivity. |
| AS-CO-3 | Field-aligned beam–core separations of 6.3 and 12.6 $v_{te}$, fractions $10^{-3}$ and $10^{-2}$, with return current | Coarse alias stress matrix and a separately sized resolved longitudinal benchmark (§6). Give each its own verdict. |
| AS-CO-4 | Two imposed electron streams at ±3 $v_{te}$, each 5%, plus thermal core and ions | Timestep pair. These populations must be explicitly initialized in the periodic case. |
| AS-CO-5 | Thermal plasma including a 1% proton beam at a separation of $5v_{ti}$ from the outflowing proton core | Compensate the electron current, compare with a resolved ion-beam reference and run the same-grid thermal timestep pair. |

### 8.3 Run lengths and refinement

Let $N_{\rm app}=\lceil100/(|\Omega_i|\Delta t)\rceil$. Record integer steps, actual elapsed $|\Omega_i|t$ and times used for comparisons. Use the same physical horizon across step sizes; if the last discrete times differ, use a predeclared common sampling window. The 2,000-step base pilot covers 30.5% of SW-1 and 6.2% of fast CO-3. A short growth-rate fit gives a bound only for a resolved linear signal over its preregistered window. Determine the seeded duration from power at $\gamma_{\rm crit}=\ln(10)/T_{\rm app}$, including observable noise and fit conditioning.

**Thermal timestep pairs.** Keep the baseline streaming/ion step as a stress point whenever $C_{3e}=3v_{te,\parallel}\Delta t/h>1$ for the core. Evaluate each electron population's parallel thermal width and record the distribution of **actual** particle displacements including drift and the GC predictor. Three standard deviations is a resolution diagnostic. The Maxwellian tail extends beyond it. On the same mesh and in the same frame, halve the timestep and double the steps for the same elapsed time. Repeat halving if needed to reach $C_{3e}\le1$. Use the pair to assess mode growth, heating and drift within the frozen uncertainties. Require further refinement if the pair is inconclusive.

| Point | Baseline $C_{3e}$ | Companion $C_{3e}$ | Steps at equal observation time (base → half step) |
|---|---:|---:|---|
| CO-1 and CO-1z | 1.891 | 0.946 | 1,000 → 2,000 per frame |
| CO-5 | 1.234 | 0.617 | 1,534 → 3,068 |
| SW-6 Europa | 1.197 | 0.598 | 1,000 → 2,000 |
| SW-1 fine mesh, moving and rest | 1.271 | 0.636 | 2,000 → 4,000 **on the fine mesh** per frame at pilot duration |

The revised SW-2 high-density row has $C_{3e}=0.617$ in both frames because the Moon-frame beam speed sets the matched step. The lower-density pair has $C_{3e}=0.417$. Retain its planned timestep comparison for wake dynamics. The Stage A fixed-step fine-grid result is diagnostic until its separate thermal companion is completed. Price those two fine-grid half-step runs in the follow-up manifest (§12). The coarse-grid half-step pair cannot supply that evidence.

For the first spatial pair hold physical box, physical wavevector, loading distribution, particles per cell, mass, light speed and **timestep** fixed. Halve h in every direction and double cell counts. For the time pair halve only Δt and double steps. Track both fixed physical bins and new modes near the finer grid's Nyquist limit. Run independent particle-count and mass/light-speed sensitivity controls before extending a claim to an application. Every configuration advertised as safe needs confirmation for its full duration, with independent loads and bounded numerical and model uncertainties. Short prefixes remain diagnostics for heating and drift.

---

## 9. Boundary conditions and bounded configurations (stage E)

### 9.1 Boundary-condition catalogue

**Fields:**

| Kind | Definition |
|---|---|
| Periodic | — |
| Prescribed field | Declare the incoming physical characteristics, imposed tangential E and the compatible magnetic evolution. For motional E use the unit convention in §7.1. Audit the actual implicit matrix rows at the boundary. |
| Neumann / zero-gradient | Declare the derivative and face components, and test reflection on the actual row. |
| Line-tied base | Prescribe tangential E = 0 and compatible fixed normal B. Specify the surface/reservoir current closure separately. |
| Candidate absorbing layer | Derive a compatible field update and its energy, charge and magnetic-divergence ledger. Proposed for a later boundary work package. |

With a spatial damping factor $a(\mathbf x)$, a solenoidal perturbation can acquire divergence $\nabla a\cdot\delta\mathbf B$ under pointwise damping. Editing E also changes discrete Gauss and can disconnect the stored fields from midpoint particle work. Before accepting a layer, derive the **discrete** update and enforce magnetic solenoidality and a consistent charge/current response. Record both divergence defects, incoming/outgoing characteristic fluxes and removed energy. Test an exactly preserved uniform background, wave packets across frequency and angle, and physical layer-width and mesh refinements. Hold the damping profile in physical units fixed through time refinement. Measure the reflected energy fraction after separating the steady field. Freeze its allowed contribution from the observable's error budget before the bounded run.

**Particles.** The GC inlet API uses an outward normal $\hat n$. Inflow means $\mathbf V\cdot\hat n<0$. For an isotropic full-orbit reservoir define the inward mean $u_n=-\mathbf u\cdot\hat n$, $v_t=\sqrt{T/m}$ and $s=u_n/(\sqrt{2}v_t)$. The positive inward number flux is

$$
\Gamma=n\left[\frac{v_t}{\sqrt{2\pi}}e^{-s^2}+\frac{u_n}{2}(1+\operatorname{erf}s)\right].
$$

Realize a declared count law of mean $\Gamma A\Delta t/w$ and sample the inward normal speed from its flux-weighted distribution. Use the full velocity characteristic over the random entry age, including tangential displacement, routing and body intersections. GC events use the joint D33 crossing law, represented weight and owner endpoint validation for their approved scope. Tally removed and injected charge, mass, momentum and energy.

**Interior and surface.** A plasma-free vacuum Maxwell interior supports wave propagation. Magnetic diffusion would require a specified material conductivity and a different medium response. For an idealized empty absorbing obstacle, specify the settling of surface charge or its return current and maintain the discrete Gauss/flux ledger through absorption and re-emission. Exclude unresolved sheath, material diffusion and induction claims from this fixture.

### 9.2 AMPS capability and prerequisites

| Capability | Production contract and required work |
|---|---|
| GC inflow | StaticMatchingFields requires matching, static fields throughout the mesh. HomogeneousFdB0 checks all six Dirichlet face masks, zero boundary E and the configured boundary B. GCV-18 has supporting runs and remains open. |
| Driven or mixed faces | Nonzero motional E at a coupled inlet, line tying with mixed periodic/open sides, and a driven coronal beam exceed those contracts. Derive and implement the reservoir current, polarization flux, field-history and implicit-boundary rows, then test them independently. The full-orbit solar-wind boundary example supplies a useful comparison. |
| Surface, plume and reservoirs | GCV-23 still needs coupled accounting. Source data alone do not implement conservative ion birth, charge exchange, ambipolar reservoir closure or a surface material response. |
| Absorbing layer | New production capability. Requires the §9.1 wave, divergence, work and reflection controls, including a multi-rank boundary exchange check. |

Stage E is deferred. Preserve the existing typed guards. A supported all-six-face homogeneous FD/B0 control can test the available coupling within its own scope. To schedule any worked application below, require a separately reviewed production implementation for its boundary class and source terms, the applicable GCV-18/GCV-23/D23-b gates, and a measured reflection/current budget. Report SKIPPED while a prerequisite is missing. [Production inlet guards](../ecsim/gc_inlet.cpp) · [Roadmap](PHASES_2_5_ROADMAP.md)

### 9.3 Worked example: the Moon (AS-B-1)

**Scale.** The real Moon has R_M = 1,737 km = 17 d_i. At R = 4 d_i the scaled obstacle tests ion-scale absorption and wake development. Its ratio of radius to ion and Debye scales differs from the real Moon. Quantitative refilling and Debye-scale shock claims need independent scale and resolution comparisons. [Kinetic wake study](https://arxiv.org/abs/2505.12497)

**Domain and grid.**

- x ∈ [−8, +24] d_i along the flow; y, z ∈ [−12, +12] d_i.
- h = 0.5 d_i, giving 64 × 48 × 48 cells; default parameters of SW-1.

**IMF cases:**

- θ_uB = 90°: B along z, so the wake refills along ±z with counter-streaming beams.
- θ_uB = 45°: Parker spiral.

**Faces:**

| Face | Particles | Fields |
|---|---|---|
| x_min (upstream) | flux-weighted solar-wind injection (FO protons, GC electrons) | Dirichlet E = E₀, B = B₀ |
| x_max (downstream) | outflow | sponge layer of 4 d_i relaxing to (E₀, B₀); Neumann as the alternative variant |
| y, z (lateral) | open-undisturbed: outflow removal plus flux-weighted injection of the undisturbed thermal flux | Dirichlet E₀, B₀ (12 d_i = 3R from the body) |
| Lunar surface r = R | absorbing; variant with f_r = 1% scattered protons (half the incident energy, cosine-law directions) | vacuum Maxwell interior and a declared surface-charge closure (§9.1) |

**Initial condition.**

- Uniform solar wind (E₀, B₀, moment-matched loads) everywhere outside the body; no particles inside.
- R/u ≈ 0.49 Ω_i⁻¹ is the advection time over one scaled radius. Measure refilling and the time to stationarity from the evolving wake.

**Diagnostics:**

- wake density and velocity-distribution slices;
- local absolute perturbation amplitudes and spectral fractions with the surface discontinuity, prescribed fields and absorber masked (§10.1);
- local heating maps;
- wave-packet amplification along the measured characteristics and growth at fixed probes;
- comparison with the AS-SW-1 and AS-SW-2 predictions.

**Duration.** A 2,000-step pilot spans 30.48 Ω_i⁻¹ and 2,000 × 0.25/64 = 7.81 full x-domain flow transits. Freeze the observation window after allowing for wake formation and packet travel.

### 9.4 Worked example: Enceladus (AS-B-2)

**Parameters:**

- B₀ = 325 nT, southward (−z);
- the calculator adopts a rounded corotation speed of 26.0 km/s along +x from the approximately 26.4 km/s application value;
- n = 70 cm⁻³ W⁺ (A = 17), T_i = 30 eV, T_e = 2 eV;
- d_i = 112 km, R_E = 252 km = 2.25 d_i (real scale).

The flow is sub-Alfvénic (M_A ≈ 0.13), so Alfvén wings extend along ±z, tilted by arctan M_A ≈ 7°.

**Domain and grid.**

- x ∈ [−8, +24] d_i, y ∈ [−8, +8] d_i, z ∈ [−24, +24] d_i;
- h = 0.5 d_i, giving 64 × 32 × 96 cells;
- SW-6 gives Ω_iΔt = 0.1. At 26.0 km/s the 1,000-step pilot covers only 0.395 full x-domain flow transits. Set separate durations for post-ramp pickup, wing travel and downstream replenishment.

**Faces:**

| Face | Particles | Fields |
|---|---|---|
| x_min | inflow of the corotating plasma | prescribed B₀ and motional E₀ in the storage units of §7.1 |
| x_max | outflow | sponge |
| ±y | open-undisturbed | Dirichlet E₀, B₀ |
| ±z (along B) | outflow (thermalized removal) and undisturbed re-injection | **sponge layers of 6 d_i** relaxing to (E₀, B₀), as a candidate width, subject to the perturbation reflection budget and steady-wing separation in §9.1 |
| Surface | absorbing, with surface charge ledger | declared vacuum-interior model (§9.1) |

**Plume and reaction accounting.** Supply a provenance-checked neutral density and velocity distribution from the plume model, or label a conical plume as an idealized source fixture. Record neutral throughput separately from plasma production. Hansen et al. motivate a neutral source scale; Tokar et al.'s inferred pickup loading is context for momentum transfer. Neither determines all local reaction rates.

| Reaction | Rate per volume | Event and independent ledger |
|---|---|---|
| Photoionization | $n_n\nu_{\rm ph}$ | Remove a neutral, produce its ion and one electron. Specify the photon energy budget and the product velocity distribution. |
| Electron-impact ionization | $n_n n_e\langle\sigma_{\rm ei}v_{\rm rel}\rangle$ | One incoming electron, two outgoing electrons and a new ion per singly ionized neutral. Book net +1 free electron, ionization threshold, incident energy and product energies. |
| Single charge exchange | $n_n n_i\langle\sigma_{\rm cx}v_{\rm rel}\rangle$ | Consume an incident ion and neutral, produce a slow pickup ion and a fast neutral. Net free-electron production is zero. Book the species-specific momentum and energy transfer including escaping neutrals. |

Before running, declare cross sections, species/products, relative-velocity averaging, electron birth energy and GC validity at creation. Test each channel in isolation with unequal marker weights. Tally particle and external-reservoir charge, mass, momentum and energy. For a prescribed neutral bath account for consumed and exported neutrals. Compare plume OFF and ON with the declared ramp $S(t)=S_0\min(1,t/\tau_r)$, initially $\tau_r=10/|\Omega_i|$. Charged dust is outside this case. [Cassini plasma measurements](https://laro.lanl.gov/esploro/outputs/journalArticle/The-Interaction-of-the-Atmosphere-of/9916363521703761)

**Initial condition.** Uniform corotating plasma (E₀, B₀) outside the body; no particles inside; plume source ramped.

**Diagnostics:**

- current from the assembled plasma response, magnetic curl, displacement current and field draping, with the steady wing separated from traveling perturbations;
- pickup-ion ring distributions;
- η_HP maps in the pickup region (a narrow ring is a risk population);
- wing reflection coefficient;
- heating of the incoming flow before it reaches the body.

### 9.5 Worked examples: corona (AS-B-3, AS-B-4)

**AS-B-3, open flux tube.**

- *Domain:* x along B, x ∈ [0, 51.2] d_i (256 cells at h = 0.2 d_i); y, z periodic (16 × 16 cells); CO-1 defaults.
- *Base x = 0:*
  - thermal reservoir at (n_base, T = 1.5 MK), with flux-weighted injection of protons and GC electrons and absorption of returning particles;
  - line-tied fields: E_t = 0 (homogeneous Dirichlet), normal B fixed;
  - variant with a beam pulse: injected electron-beam flux F_b(t) = F₀ exp[−((t − t₀)/τ)²] with prescribed beam–core separation D = 6.3 v_te and parallel width D/10. Derive the body-frame beam mean and peak density fraction from the flux-weighted reservoir and its return-current closure. This is a boundary beam stress case. A physical longitudinal benchmark also requires the resolved CO-3 contract.
- *Top x = L:* outflow, with a 4 d_i sponge relaxing to (0, B₀).
- *Initial condition:* uniform plasma at (n, T) with zero drift, or the 120 km/s outflow variant.
- *Duration.* Set the step from the maximum body-frame beam speed over the pulse, including outflow and compensation. As a sizing comparison only, the 120 km/s outflow and the two periodic CO-3 fractions at separation 6.3 v_te give about 4.00–4.04 cells per thermal CO-1 step, or 63–64 steps per tube transit. On their common beam-specific step the fastest mean crosses in 1,024 steps. Recompute this for the actual pulse before launch. One transit cannot close a heating or emission criterion.
- *Reservoir closure.* Equal densities and temperatures at a field-aligned boundary at rest give $\Gamma_e/\Gamma_i=\sqrt{m_i/m_e}=10$ for the proposed masses. Derive the ambipolar potential/current balance for a floating reservoir or prescribe and measure a physical external return circuit, including pulse current and energy. Measure net current on each face and the change in domain charge. Line tying fixes tangential E and is insufficient to specify that circuit.

**AS-B-4, closed loop.** Use a straight tube with a line-tied thermal reservoir at each end, subject to the same current closure. Identical thermal reservoirs supply the two incoming halves of a thermal distribution. To study the distinct peaks at ±3 $v_{te}$ in AS-CO-4, prescribe separate beam populations and their closure at the footpoints. Gravity stratification and loop curvature require different case definitions.

### 9.6 Convective criterion for bounded flows

Determine the packet group velocity in the body frame from the validated dispersion branch and verify it with packet arrival times. In the low-frequency, uniform Alfvén limit, the two characteristics are $\mathbf u\pm v_A\hat b$. For a convected packet with a verified escape path $\mathcal C$, predict the amplitude gain from

$$
\ln A_{\rm conv}=\int_{\mathcal C}\gamma(\mathbf x,\mathbf k)\,\frac{ds}{|\mathbf v_g(\mathbf x,\mathbf k)|}.
$$

Compare with the measured gain from local incident and outgoing perturbation amplitudes. Correct for independently measured geometrical spreading or passive transport when relevant. Measure reflection and fixed-point growth separately. In a standing, reflected or absolutely growing mode, use a fixed-probe time history and a declared observation horizon. Leave an unsupported extrapolation inconclusive.

---

## 10. Diagnostics and analysis algorithms

### 10.1 Field spectra and bands

Subtract the prescribed background before Fourier analysis. Save full periodic spectra every 32–64 steps and stride-one complex amplitudes, polarization, currents and field levels for preregistered modes. Near Nyquist means $\max_j |k_jh_j|\ge0.8\pi$. Report the projected curl ratio $|\mathbf d\cdot\hat u|/|\mathbf k\cdot\hat u|$ only for a denominator distinguishable from zero at the declared directional accuracy and a defined streaming direction. Tag values ≤0.2 with their polarization. A stationary population can still be monitored with the unprojected short-wave spectrum. The resolved-band candidate is $|\mathbf k|h\le\pi/2$ for the isotropic mesh; demonstrate convergence for each physical branch.

For $S=\bigotimes_j(1/4,1/2,1/4)$, report $\eta_{\rm HP}=\|(I-S)\delta E\|^2/\|\delta E\|^2$ only above a measured noise floor. A single growing Fourier mode can maintain a constant fraction. Score the absolute amplitude $\|(I-S)\delta E\|/E_{\rm ref}$ (volume RMS), individual modal amplitudes and the analogous magnetic quantities against fixed, nonzero external scales common to each comparison. In SI one possible electric scale is $v_{A,\rm ref}B_0$, including in the rest control. Freeze the scales and masks. For a bounded geometry use local probes/windowed perturbation spectra, with the steady obstacle, layer, and incoming/outgoing wave contributions identified separately.

### 10.2 Seeded modal response

For signed seed magnitude $a$ and the common zero baseline, form

$$
Q_{\rm odd}(a)=\frac{Q(+a)-Q(-a)}{2a},\qquad
Q_{\rm even}(a)=\frac{Q(+a)+Q(-a)-2Q(0)}{2a}.
$$

Compare the window norms of the even and odd parts (proposed ratio ≤ $10^{-3}$ above the noise floor). Compare $Q_{\rm odd}(\varepsilon)$ and $Q_{\rm odd}(\varepsilon/2)$ as a separate amplitude-linearity check. A cubic response survives sign reversal. Freeze its allowed discrepancy, signal floor and linear fit window using independent controls, before scoring application runs.

For a stride-one fit $a_{n+1}=c_1 a_n+c_2 a_{n-1}$, solve $z^2-c_1 z-c_2=0$ at each selected complex Fourier bin. For a real-valued trace of one damped or growing oscillation the conjugate poles describe a single mode. Score that pair once. Independent directional branch fits require stride-one complex Fourier amplitudes with a consistent signed wavevector. Avoid double counting the conjugate bins at ±k. With convention $a_n\propto e^{(\gamma-i\omega)n\Delta t}$, $\gamma=\ln|z|/\Delta t$ and $\omega=-\arg z/\Delta t$ modulo $2\pi/\Delta t$. A drifting complex Fourier bin can contain branches of unequal frequency or damping. Check model order, fit residual, sensitivity to the window and resolution of nearby poles. Fit a single pole only with evidence for that model. Estimate confidence intervals over independent load realizations and account for time correlation. Never fit the saturated trace to obtain a linear rate.

### 10.3 Moments and physical trends

Use deposited physical weights, including the block base weight and individual correction. Measure species and population density, vector bulk velocity and thermal pressure in the declared local frame. In temperature energy units use $T_\parallel=m\langle(v_\parallel-u_\parallel)^2\rangle_w$. For FO use $T_\perp=(m/2)\langle|\mathbf v_\perp-\mathbf u_\perp|^2\rangle_w$ and for GC intrinsic perpendicular temperature use $\langle\mu |\mathbf B(X)|\rangle_w$ with the local gathered field per marker. Keep the polarization drift-energy ledger separate. Predeclare spatial bins and sampling times so velocity shear, reversible adiabatic compression and pickup gyromotion have identifiable contributions. Compare endpoint/window moment changes with the resolved physical reference over the same time.

### 10.4 Energy, charge and solver diagnostics

Record GCV-10 signed terms and physical energy (§3.5), per-species currents, discrete Gauss residual, magnetic divergence, independent returned-solve residual and iterations. For bounded starts also record boundary/source/surface budgets. Exceeding a solver or constraint validity bound invalidates the run for a streaming verdict. Freeze the charge and energy error budgets for the selected configuration before scoring.

### 10.5 Numerical and physical modes

| Evidence | Measurement |
|---|---|
| D1, wavenumber | Near-Nyquist or weak projected response, with polarization, full curl symbol and noise floor. |
| D2, frequency | Wrapped distance to a nonzero spatial alias with resolved, non-negligible coupling, compared with the calibrated branch width from §4. |
| D3, refinement | Compare frequency and rate at the same physical wavevector on a fixed box. Also track the dominant newly available grid mode. Vary timestep independently. Proposed physical convergence bound is 20%, with an absolute uncertainty bound for near-zero rates. |
| D4, theory | Compare real frequency, polarization and growth with a supported root for the loaded distribution and model. Proposed growth agreement is ±30% for a resolvably nonzero growth rate. |
| D5, loading | Compare random, quiet and increased particle counts over independent loads. A factor-of-two rate change triggers investigation of sampling or discrete stream populations. |

Classify a numerical candidate using D1, D2 and corroborating refinement or loading evidence after excluding a resolved physical explanation within the uncertainties. For a physical label require an applicable D4 reference and D3 convergence. Use mixed or unresolved when signatures overlap, and inspect other modes in the same run. A missing physical root in an incomplete reference cannot establish numerical growth.

---

## 11. Acceptance criteria (proposed for freeze)

| Observable | Contract |
|---|---|
| Numerical amplitude | For each resolved numerical branch require $\gamma\le\ln(10)/T_{\rm app}$. Use the preregistered windows, absolute perturbation scales and simultaneous uncertainty bounds. In a bounded convective test apply the gain limit of 10 to the supported path integral and observed amplitude gain of §9.6. |
| Spurious temperature change | Require the magnitude of the difference between the measured temperature change and its reference at the same physical time to be ≤5% of the initial population temperature. For a stationary equilibrium the expected change is zero, with quantified frame/model and sampling uncertainty. For a relaxing beam or pickup transient, require an independent, converged time-dependent moment reference. Linear growth alone predicts no unique nonlinear heating history. |
| Spurious drift change | Apply the existing 1% proposal to the norm of the drift-change error relative to the initial nonzero bulk speed in its declared frame. For a zero-drift population propose the absolute bound $0.01v_{ts,0}$ in the chosen thermal convention. Freeze the velocity scale before the run, including an external scale for a cold population. |
| Validity and coverage | Require the startup, solver, charge, energy, linearity and model-ordering controls. Full-duration temperature and drift verdicts require the full horizon. Short windows may demonstrate numerical growth when the fit and its origin are resolved. |

Propose simultaneous 95% confidence across all preregistered modes, populations and scored metrics in a case. Before application scoring, calibrate intervals with independent noise realizations and injected stable/growing control signals. Declare the family size, multiplicity correction, seed count, power at the limit, propagation of reference bias and separate error allowances for each stage. For example, use Bonferroni-adjusted bounds when per-observable intervals have demonstrated coverage. If the upper error/rate bound does not exceed the limit, that observable passes. A lower bound above the limit with a supported numerical origin fails. A straddling interval, unresolved physical contribution or undetectable mode yields INCONCLUSIVE. The absence of a fitted mode needs a calibrated detection bound. Freeze any additional tolerances and the statistic before examining the scored traces.

Publish results only for tested combinations of species distributions, field angle, $h$, $\Delta t$, particle count, mass ratio, $c_{\rm sim}$, boundaries and duration. Record the evidence for each observable. Keep formal roadmap status independent of screening outcomes.

---

## 12. Stages, execution manifest and cost

| Stage | Deliverable and decision |
|---|---|
| 0 | Develop the periodic loader, scorer and independent references locally. Re-score H1–H6/M1. Prepare a resolved full-orbit ion branch and a retained GC branch for predictor verification. Document the production configuration, uncertainty and error budgets. Hash the pilot inputs for transfer. |
| A | Run the two short base-grid smokes locally. Replay a base-grid smoke on the cluster and time the 32-step fine-grid smoke there. Use the archived H2/H3 controls and the cluster rest-frame stable-wave set to check the scorer. Reprice and run the cluster moving/rest comparisons. |
| B | Extend periodic solar wind to the angles, quiet/load-count comparisons, speed/mass comparisons, wake and gyrotropic pickup cases of §8.1. Add the separately supported birth tests. Freeze predictions, full execution manifest and run budget before scoring. |
| C | Run thermal corona, then optional stream stress cases. Price and approve the independent resolved CO-3 benchmark after the dispersion, lattice, time accuracy and solver feasibility checks. |
| D | Confirm each candidate operating point over the required horizon with independent load seeds. Diagnose flagged points with the fixed-box grid and independent step pairs. |
| E | Separate future boundary work package under §9.2. Use supported homogeneous controls while individual driven cases await capability and qualification. |
| F | Issue the per-configuration results, unresolved items and the evidence for a stencil, particle-response or loading investigation. |

**First pilot.** The physical box is $16\times16\times8\,d_{i0}$ on both meshes. Hold 32 total markers per cell. At 45°, “rest” retains the field orientation relative to the mesh. Calibrate the stable wave **first in the matched rest plasma**, with B along the x axis, zero drift, mode index (1,0,0), and the moving baseline's numerical scales. Select a low-frequency transverse branch and predict its damping, frequency, polarization and staggered seed state independently. At this wavelength $kv_A/|\Omega_i|=2\pi/16=0.393$ is the Alfvén frequency scale. A moving, field-aligned SW-1 run has $ku/|\Omega_i|\simeq3.22$ and electron streaming of $1.18v_{te}$ relative to the grid. Schedule that version later as a separate test with a body-frame, Doppler-corrected branch prediction and a bound on finite-c/frame differences. Confirm sensitivity in the rest-frame window before scoring the moving runs.

| Pilot executions | Mesh | Steps per run | Cost at 50/50 | Cost at 50/100 | Cost at 100/200 |
|---|---|---:|---:|---:|---:|
| 3 timing smokes, base moving/rest and fine moving | both | 32 | 0.49 | 0.55 | 0.68 |
| 5 stable-wave controls, rest frame, zero and both signs at two magnitudes | base | 2,000 | 15.38 | 15.38 | 17.66 |
| 2 unseeded comparisons, moving and rest | base | 2,000 | 6.15 | 6.15 | 7.06 |
| 2 half-step comparisons, moving and rest | base | 4,000 | 12.31 | 12.31 | 14.13 |
| 2 fixed-step grid comparisons, moving and rest | fine | 2,000 | 49.22 | 56.51 | 71.07 |
| **14 executions, total core-hours from unrounded rows** | | | **83.56** | **90.90** | **110.60** |

Generate the estimate from the repository root.

```sh
/usr/bin/python3 -I -B src/pic/gyro/proposal_checks/application_screen/defaults.py --pilot-manifest
```

Scenario labels give **base/fine** GMRES iterations per step. The nominal grids are 32×32×16 and 64×64×32. The model is $N_{\rm steps}(9\times10^{-6}N_p+10^{-6}N_gN_{\rm iter})/3600$ core-hours, with one periodic node per cell. The prior 19–25 matvecs were measured at $c\Delta t/h\simeq2.25$. The present values are 5 on the base grid, 10 on the fine grid, and 2.5 at the base half step. The three totals are sensitivity scenarios.

Before fixing the budget measure per-step iterations, achieved true residual, wall time, memory and diagnostic I/O on **both meshes** at the intended layouts. Record matvecs and GMRES iterations separately if their accounting differs. Reprice or extend the smokes when counts are still changing. The timing smokes and the extra cluster replay of the base-grid smoke expose this cost before the long traces. The original 14-run estimate omits that replay and any further layout or timing smokes. At fixed step the smokes cover $|\Omega_i|t=0.488$ and all other pilot runs cover $|\Omega_i|t=30.48$.

The two fine-mesh thermal companion runs in §8.3 are a separate, required follow-up for a thermal comparison. Together they add about 98.45 / 113.01 / 142.14 core-hours under the same three mesh-based scenarios. Their $c\Delta t/h=5$ allows the measured iteration cost to differ from the fine-grid stress point. Include both runs when budgeting a verdict based on that pair. The initial 14-run price excludes these companions, build, extra realizations and subsequent qualification. Budget later stages per signed execution, frame, refinement, physical horizon and layout using the observed scaling.

### 12.1 Local development and cluster execution

| Site | Work |
|---|---|
| Development machine | Implement the thin test adapter, loaders, scorer and reference calculations. Re-score the archived slab controls. Build with the normal AMPS configuration and exercise the short base-grid moving/rest smoke pair, including the first-solve, field-history and diagnostic output checks. Use short local reproductions to diagnose failed cluster runs. |
| Cluster preflight | Rebuild the same source and replay the 32-step base moving smoke. Run the 32-step fine moving smoke and target-layout timing checks. Compare the local and cluster startup observables, certified residuals, constraint balances and diagnostic coverage against the declared tolerances. |
| Cluster campaign | Run the five stable-wave calibration executions first, then the six moving/rest pilot executions at the three grid and timestep settings. Run the two fine-grid thermal companions, full reference runs, multi-seed confirmations, resolved coronal beam benchmarks and any bounded production cases that meet §9.2 on the cluster. |
| Development machine after the runs | Verify the returned archive, re-run the frozen scorer on the returned observables, and record the verdict, source revision and evidence locations in [gyro status](STATUS.md). |

The computing-site split keeps the 14 planned pilot executions and adds one cluster replay for build and environment comparison. Additional timesteps, seeds and layouts each get their own manifest rows and estimate. Use one cluster build per unit mode for a scientific comparison. Keep matched seed amplitudes and moving/rest pairs on the same executable, MPI layout and thread count within each numerical configuration. Treat changes in layout between grids as a recorded variable and check layout sensitivity on a short replay if required by the comparison. Check local-to-cluster agreement with the declared numerical budgets because compiler and reduction order can change roundoff.

#### Preparing the cluster input

1. Freeze a reviewed source revision in an isolated checkout. Package that revision with the build commands, configuration inputs, complete case and seed manifest, predictions, reference inputs, analysis code and SHA-256 list. Include any required archived slab artifacts explicitly. Record the source commit, test inputs and package hash. Use the same frozen inputs for matching runs at both sites.
2. At cluster setup record the site, scheduler account and partition, compiler and MPI modules, launcher, scratch and durable storage locations, allocation and walltime limits. Resolve those details using the target cluster when selected. If the site uses Slurm, map each manifest row to an array task where resources match. Use separate submissions for different rank, memory or time classes. Keep the launcher and resource settings in the site configuration.
3. Verify package hashes at the destination. Configure and build AMPS in an isolated cluster build directory using the cluster compiler and matching MPI. Record build logs, effective flags and configuration, executable SHA-256, and dependency versions. Run each case in its own scratch directory keyed by campaign, case and attempt so retries preserve prior outputs.

#### Scaling, budget and failure recovery

1. Use the base and fine timings to choose ranks per run and concurrency. Measure initialization and steady step time, true residuals and GMRES activity, peak per-node memory, and output bytes per step at the intended diagnostic cadence. Preserve the stride-one modal traces and the frozen sampling windows. Choose a layout from the measured scaling and memory requirements. Parallelize across independent seeds before increasing the ranks of a single run.
2. Calculate each job's requested walltime from startup time, measured step time times the planned steps, and observed final output and staging time. Calculate charged core-hours from allocated cores and running walltime using site accounting. Track queue time separately. Before submitting the long jobs, record the measured campaign estimate, scratch and archive requirements, and the available allocation beside the scenario totals above.
3. Use an uninterrupted run when it fits the walltime. Split a long run only after a restart comparison on the same executable and layout shows that the checkpoint restores the fields at all required time levels, particle and RNG state, step index and diagnostic accumulators. Compare the continued trace against an uninterrupted control. Preserve failed, timed-out and preempted attempts with their scheduler receipts. Retry infrastructure failures on the same frozen inputs in a fresh attempt directory.

#### Returning results

Archive the frozen inputs and build identity together with job IDs, scheduler accounting, stdout/stderr, per-case results, modal and moment traces, true residual records, and any snapshots or checkpoints required to reproduce the score. Verify transferred SHA-256 sums before rescoring on the development machine. Keep the compact, scored archive under `test_output/gc_pic/<campaign-id>/` and record a durable location and checksums for retained large files.

The [sizing calculators and pilot manifest](proposal_checks/application_screen/) accompany this plan. From the repository root, run `sha256sum -c src/pic/gyro/proposal_checks/application_screen/ARCHIVE_SHA256SUMS` to verify the cited local review and slab artifacts after restoring their campaign directories.

---

## 13. Software deliverables and reproducibility

Use a thin adapter beside `test/srcGCUniformOscillation` to load production objects and observe the production solve/push/deposit. Preserve the production stencil and guards for the first periodic experiments. Implement the predictive model, independent linear/reference solvers, case catalogue, immutable predictions, campaign runner and scorer in the test framework. Keep production boundary changes in the separately reviewed work package (§9).

Per run, save stdout/stderr, source and executable identities, compiler, MPI layout, physical and reduced parameters, units, complete species inventory, RNG and loading recipe, actual field history, timestep, grid/box, prediction hash, fit windows, raw modal and moment traces, solver certification, runtime and result. Maintain a campaign manifest including errors, skipped runs, and inconclusive outcomes. The per-execution pilot table is a design estimate. [Sizing inputs](proposal_checks/application_screen/defaults.py) · [Pilot execution rows](proposal_checks/application_screen/pilot-manifest.csv)

## 14. Limits on interpretation

The screen covers physical observables only within the simulated scale ordering, distribution, numerical resolution and time horizon of each case. A coarse coronal beam signal can be classed as an alias with sufficient evidence, but its absence cannot certify physical beam relaxation. A local slab resonance or a failed isolated case cannot establish that every application needs a new field stencil. Compare the coupling and resolved physical wave response of any proposed change against the production baseline.

## 15. Decisions for execution

1. The application-screen plan and local-development/cluster-testing split are agreed. Select the cluster and allocation, freeze the remaining pilot budget using the measured smokes, and record the 100 $|\Omega_i|^{-1}$ periodic qualification horizon and per-observable limits in the scoring manifest.
2. After the pilot, review the branch-specific references, uncertainty/power calibration, full-duration run counts and measured budget for B–D before freezing the corresponding criteria.
3. Review the resolved coronal beam benchmark and each driven-boundary production contract separately. Start a compatible-curl prototype only when the comparison in §§0 and 8.3 supports that mechanism.

---

## 16. References

**Numerical methods:**

- Lapenta, G. (2017). Exactly energy conserving semi-implicit particle in cell formulation. *J. Comput. Phys.* 334, 349–366. arXiv:1602.06326.
- Chen, Y., & Tóth, G. (2019). Gauss's law satisfying energy-conserving semi-implicit particle-in-cell method. arXiv:1808.05745 (journal citation *J. Comput. Phys.* 386, 632–652 from a secondary source; check before publication).
- Barnes, D. C., & Chacón, L. (2021). Finite spatial-grid effects in energy-conserving particle-in-cell algorithms. *Comput. Phys. Commun.*; arXiv:1910.10833; OSTI 1659174.
- Adams, Werner & Cary (2025). Grid instability growth rates for explicit, electrostatic momentum- and energy-conserving particle-in-cell algorithms. arXiv:2503.13697.
- Langdon, A. B. (1970). Effects of the spatial grid in simulation plasmas. *J. Comput. Phys.* 6, 247–267.
- Godfrey, B. B. (1974). Numerical Cherenkov instabilities in electromagnetic particle codes. *J. Comput. Phys.* 15, 504–521.
- Birdsall, C. K., & Langdon, A. B. (1991). *Plasma Physics via Computer Simulation.* IOP.
- Weideman, J. A. C. (1994). Computation of the complex error function. *SIAM J. Numer. Anal.* 31, 1497–1518.

**Plasma theory:**

- Gary, S. P. (1993). *Theory of Space Plasma Microinstabilities.* Cambridge University Press.
- Stix, T. H. (1992). *Waves in Plasmas.* AIP.

**Solar wind, Moon and planets:**

- Wilson, L. B. III, et al. (2018). The statistical properties of solar wind temperature parameters near 1 au. *ApJS* 236, 41. doi:10.3847/1538-4365/aab71c (erratum 2023).
- Ogilvie, K. W., et al. (1996). Observations of the lunar plasma wake from the WIND spacecraft on December 27, 1994. *Geophys. Res. Lett.* 23, 1255–1258. doi:10.1029/96GL01069.
- Birch, P. C., & Chapman, S. C. (2001). Detailed structure and dynamics in particle-in-cell simulations of the lunar wake. *Phys. Plasmas* 8(10).
- Holmström, M., & Eliasson, B. (2012). Modeling the lunar plasma wake. arXiv:1301.0198.
- Plasma refilling of the lunar wake: plasma-vacuum interactions, electrostatic shocks, and electromagnetic instabilities (2025). arXiv:2505.12497.
- Saito, Y., et al. (2008). Solar wind proton reflection at the lunar surface: Low energy ion measurement by MAP-PACE onboard SELENE (KAGUYA). *Geophys. Res. Lett.* 35. doi:10.1029/2008GL036077.
- Halekas, J. S., et al. (2012). Lunar pickup ions observed by ARTEMIS: Spatial and temporal distribution and constraints on species and source locations. *J. Geophys. Res.* 117, E06006. doi:10.1029/2012JE004107.

**Enceladus and Europa:**

- Dougherty, M. K., et al. (2006). Identification of a dynamic atmosphere at Enceladus with the Cassini magnetometer. *Science* 311 (pages to be checked).
- Hansen, C. J., et al. (2006). Enceladus' water vapor plume. *Science* 311, 1422–1425.
- Tokar, R. L., et al. (2006). The interaction of the atmosphere of Enceladus with Saturn's plasma. *Science* 311 (pages to be checked).
- Kriegel, H., et al. (2009). The plasma interaction of Enceladus: 3D hybrid simulations and comparison with Cassini MAG data. *Planet. Space Sci.* 57, 2113–2122.
- Kriegel, H., et al. (2011). Influence of negatively charged plume grains on the structure of Enceladus' Alfvén wings: hybrid simulations versus Cassini MAG data (journal details to be checked).
- Bagenal, F., et al. (2015). Plasma conditions at Europa's orbit. *Icarus* 261, 1–13. doi:10.1016/j.icarus.2015.07.036.

**Corona and inner heliosphere:**

- Verscharen, D., Klein, K. G., & Maruca, B. A. (2019). The multi-scale nature of the solar wind. *Living Rev. Sol. Phys.* 16, 5. doi:10.1007/s41116-019-0021-0.
- Reid, H. A. S., & Ratcliffe, H. (2014). A review of solar type III radio bursts. *Res. Astron. Astrophys.* 14(7), 773–804. doi:10.1088/1674-4527/14/7/003.
- Thurgood, J. O., & Tsiklauri, D. (2015). Self-consistent particle-in-cell simulations of fundamental and harmonic plasma radio emission mechanisms. *A&A*; arXiv:1509.07004.

**Internal:**

- `src/pic/gyro/PHASE2_DESIGN.md` §9.4 (GC inlet sampler);
- `src/pic/gyro/PHASES_2_5_ROADMAP.md` §1.4 (qualified boundary classes);
- `test/srcConstFieldBC`;
- `src/pic/ecsim/gc_inlet.cpp`;
- `srcEnceladus`, `srcMoon`, `srcEuropa`;
- [Slab mechanism test results](../../../test_output/gc_pic/phase2-slab-mechanism-tests.20261202T1815Z/results.md).
