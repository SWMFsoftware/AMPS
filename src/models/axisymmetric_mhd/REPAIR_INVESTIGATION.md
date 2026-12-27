# §10 repair investigation — start-up entropy wave of the planar shock

*Opened 18 December 2026 at the owner's request ("investigate the §10 repair before part 2"). Everything here is **DIAGNOSTIC**: no row, no receipt and no vote. The candidate `hlld2`, the frozen §10 benchmark and every gate are unchanged. The work is limited to diagnosis, repair candidates and retesting (proposal §10 disposition, item 2). Adopting a repair needs a versioned owner decision and a fresh qualification run (item 4).*

*Update of 18 December 2026: the owner decided to develop the correction of §4.D as an opt-in method (DECISIONS item 17). §4.E records the library version and §5–§6 the outcome. The default candidate `hlld2` and every gate remain unchanged.*

- **Outputs:** `test_output/axisymmetric_mhd/repair-investigation-20261218/` (`identity.txt`, `source-files.sha256`, `bin/`, `stage1/`, `probe/`, …). Each run directory holds `run.txt` (configuration), `summary.tsv` (one row per output time), `startup.tsv` (per-step trace for the first 2 s) and `profile_final.tsv`.
- **Tool:** `amhd-startup-study` (`tests/startup_study.cpp`). It drives the production column and face solvers through the public API and scores with the production §10 metric (`Analysis::ScoreStep`). Its local metric reproduces the formal matrix values exactly: hll1 0.0397, hlld1 0.0454, hll2 0.0778, hlld2 0.0814.

## 1. Question and hypothesis

`hlld2` fails the frozen local gate (< 0.015 at 6,400 cells) with 0.0814 for PMHD01 and 0.0326 for PMHD02. The defect is a density deficit carried on the downstream material trajectory (STATUS.md, §10 diagnosis).

**Hypothesis: a conservation identity.**

- A discrete shock that forms from the exact step must build its own numerical profile.
- Relative to the exact step, that profile holds an excess $P$ of every conserved quantity.
- Conservation is exact, and the boundary fluxes are exact while no wave reaches a boundary. The rest of the domain must therefore hold $-P$.
- For a Lax fast shock, $P$ decomposes uniquely into:
  - a shift of the shock position along the jump $J=U_L-U_R$;
  - the six characteristic families that leave the shock downstream (fast−, Alfvén−, slow−, entropy, slow+, Alfvén+). Fast+ enters the shock from downstream.
- Hence the **emitted entropy content equals −β_entropy**, the entropy component of the discrete profile's excess. It is a property of the scheme's shock profile, set during start-up, and does not change afterwards.

If this holds, three things follow:

1. The content scales with Δx, because the profile is a few cells wide.
2. The scored peak is the content divided by the width that the scheme's numerical diffusion gives the wave.
3. Starting from the scheme's own discrete profile instead of the step removes the emission.

**Method of measurement.**

- **Error.** $e_j$ is the numerical cell integral minus the exact cut-cell integral of the translated step.
- **Regions.** The shock window is $|x_c-x_s|\le 12$ cells; the downstream region lies behind it.
- **Family projection.** Characteristic contents are computed with the linear map from a conserved perturbation at the downstream state to the seven amplitudes of `analysis/characteristics.hpp`. The map is built by central differences of that production projection; the units are amplitude × Mm.
- **Profile decomposition.** $MP=\delta x_s\,MJ+\sum_{k\le5}\beta_k e_k$, where row 6 (fast+) fixes the shift.

## 2. Stage 1 results (PMHD01 unless stated; t = 180 s)

### 2.1 Resolution, `hlld2`

| Cells | Emitted entropy content (amp·Mm) | Profile β_entropy | Peak amplitude | Width (cells) | Local metric |
|---:|---:|---:|---:|---:|---:|
| 1,600 | −0.9861 | +0.9864 | −0.0812 | 9.7 | 0.1237 |
| 3,200 | −0.4932 | +0.4935 | −0.0666 | 11.8 | 0.1011 |
| 6,400 | −0.2467 | +0.2467 | −0.0536 | 14.7 | 0.0814 |
| 12,800 | −0.1233 | +0.1234 | −0.0427 | 18.5 | 0.0649 |

- **Identity.** The emitted content equals −β_entropy to 0.1% at every level, and β is constant in time after start-up (0.98637, 0.98660, 0.98697, 0.98636 at 45, 90, 135, 180 s on 1,600 cells).
- **Content.** It halves exactly with Δx: ratios 2.000, 1.999 and 2.001.
- **Peak.** It falls only as about Δx^0.3 (ratios 1.22, 1.24, 1.26), because the MC-limited scheme spreads a contact by about Δx^{2/3}t^{1/3}. This matches the observed local order of about 0.3. At this rate refinement alone would need roughly 10⁶ cells; the gate is frozen at 6,400 cells.
- **Gap.** To pass at 6,400 cells with the `hlld2` width, the content must fall below about 0.046 amp·Mm. That is **5.4×** less than now.

### 2.2 Face solver, order and Courant number (6,400 cells)

| Scheme | Emitted entropy content | Peak | Width (cells) | Local metric |
|---|---:|---:|---:|---:|
| hll1 | −0.6406 | −0.0262 | 78.3 | 0.0397 |
| hlld1 | −0.6435 | −0.0299 | 68.8 | 0.0454 |
| rusanov1 | −0.6441 | −0.0191 | 107.7 | 0.0288 |
| hll2 | −0.2402 | −0.0513 | 15.0 | 0.0778 |
| hlld2 | −0.2467 | −0.0536 | 14.7 | 0.0814 |
| rusanov2 | −0.2369 | −0.0493 | 15.4 | 0.0749 |
| hlld2, CFL 0.1 / 0.2 / 0.35 / 0.45 | −0.2419 / −0.2429 / −0.2467 / −0.2507 | | ≈ 14.7 | 0.0803 / 0.0807 / 0.0814 / 0.0825 |
| hlld1, CFL 0.2 / 0.35 / 0.5 / 0.9 | −0.7439 / −0.6435 / −0.5432 / −0.2771 | | 72 → 57 | 0.0504 / 0.0454 / 0.0401 / 0.0236 |

`rusanov` (local Lax–Friedrichs) is registered by the study tool only, through the solver interface.

- **Solver.** The emitted content is **independent of the face solver**: HLL, HLLD and Rusanov agree within 0.5% at first order and within 4% at second order. The flux's dissipation only changes how widely the wave is spread afterwards.
- **Courant number.** It hardly matters at second order. At first order (forward Euler) the content falls as the Courant number rises, but even at CFL 0.9 the first-order local metric is 0.0236.
- **Order.** Second order emits 2.6× less than first order, but diffuses about 5× less, so its peak is twice as high.
- **Conclusion.** No choice of solver, order or Courant number in the present family passes.

### 2.3 Start-up timing (6,400 cells)

- **Trace at 6,400 cells.** The content behind the shock core ($x_c<x_s-3\,\Delta x$) is −0.0068, −0.094 and −0.264 amp·Mm at 0.5, 1 and 2 s, then settles at −0.2466.
- **Emission scales with cells, not seconds.** It lasts for the shock's first few to about 13 cells of travel relative to the downstream gas (1,082 km/s; Δx = 312.5 km at 6,400 cells). The time therefore scales with Δx: about 1 s at 12,800 cells, 2 s at 6,400, 5 s at 3,200 and 15 s at 1,600.
- **Lag in the trace.** The trace registers content only once it is 3 cells behind the core, about 0.9 s at 6,400 cells, so it lags the moment of creation.

### 2.4 Mechanism test: start from the scheme's own profile (changes the initial data; **not a repair**)

The scheme was run from the step to 5 s. The discrete shock profile (±12 cells) was then cut out and pasted onto the step at the initial position, shifted by an integer number of cells (residual offset −0.40 cell). The run then went to 180 s.

| Scheme | Emitted entropy content | Local metric |
|---|---:|---:|
| hlld2 from the step | −0.2467 | 0.0814 |
| hlld2 from its own profile | **+0.0138** (18× smaller) | 0.0111 |
| hll1 from the step | −0.6406 | 0.0397 |
| hll1 from its own profile | −0.1756 (3.6× smaller) | 0.0109 |

The profile excess β is unchanged (+0.2467 and +0.640), as expected for a scheme constant. The emission disappears when the profile already exists at t = 0. The defect is therefore the **reshaping of the exact step into the scheme's discrete shock profile**. This initialization is not a compliant repair:

- it alters the frozen initial data;
- it hides the profile's excess inside the exclusion band;
- it would not carry over to shocks that form in production.

### 2.5 PMHD02 (B_n = 0)

The characteristic basis is irregular, so the Alfvén, slow and entropy families coincide and no family split is reported. The downstream density-deficit peak is −0.0322, −0.0258 and −0.0207 d at 1,600, 3,200 and 6,400 cells. It is the same Δx^0.3 behaviour; the local metric is v₂ₓ times this deficit.

## 3. What a compliant repair must change

The identity removes every lever except one:

- **Not the face solver:** content is solver-independent (§2.2).
- **Not the Courant number or the integrator:** second order is insensitive (§2.2).
- **Not refinement:** the gate is frozen at 6,400 cells, and the peak falls only as Δx^0.3 (§2.1).
- **Not more diffusion:** even the widest first-order spreading (Rusanov, 108 cells) leaves 0.0288. Diffusing the entropy wave enough would also smear every contact, including the CME sheath boundary of part 2.
- **The lever:** the **discrete shock profile itself**. Its excess must have (almost) no entropy component. That holds when the shock-layer states lie close to the straight segment between the two end states, because then the excess is parallel to $J$ and is absorbed as a position shift. The narrower and straighter the profile, the smaller the emission.

Candidate repairs are assessed against that requirement in §4.

## 4. Candidates

### 4.A Segment-preserving THINC reconstruction with BVD selection: **rejected** (feasibility probe)

The probe was implemented in a scratch copy of `planar_column.cpp` only. The probe source is kept at `repair-investigation-20261218/bin-probe/planar_column.probe.cpp`. It is enabled by `AMHD_PROBE_THINC_BETA`; with the variable unset the code path is the library's.

- **Mixture cells.** A cell whose conserved state lies between its neighbours (fraction 0 < C < 1, off-segment residual ≤ 10% of the jump in §10-scaled units) gets a tanh profile of steepness β along the segment between the neighbours. The profile has the cell's exact average, and the residual is carried as a constant.
- **Selection.** Each cell takes the profile only where it lowers the total boundary variation of its two faces relative to MC (BVD).

| Run (6,400 cells unless stated) | Emitted entropy content | Width (cells) | Peak | Local metric | L1 |
|---|---:|---:|---:|---:|---:|
| PMHD01, probe off (control) | −0.2467 | 14.7 | −0.0536 | 0.0814 | 1.79 × 10⁻³ |
| PMHD01, β = 1.6 | −0.1828 | 7.6 | −0.0774 | 0.1174 | 1.31 × 10⁻³ |
| PMHD01, β = 2.5 | −0.1180 | 6.5 | −0.0580 | 0.0880 | 0.90 × 10⁻³ |
| PMHD01, β = 1.6, 3,200 cells | −0.3654 | 7.1 | −0.0821 | 0.1245 | 2.97 × 10⁻³ |
| PMHD02, β = 1.6 / 2.5 (control 0.0326) | | | −0.0295 / −0.0232 (density) | 0.0464 / 0.0365 | 0.58 / 0.40 × 10⁻³ |
| PMHD03 contact, β = 1.6 / off | | | | 3 × 10⁻¹⁶ / 3 × 10⁻¹⁶ | 1.6 × 10⁻⁴ / 1.0 × 10⁻³ |

- **What it achieves.** Sharpening narrows the shock profile and cuts the emitted content by up to 2.1×. It also halves the L1 error, and improves the contact case's L1 6×.
- **Why it fails.** It sharpens the emitted entropy wave as well, because that wave is itself a contact. The width falls from 14.7 to 6.5–7.6 cells, the peak does not fall, and the local metric gets **worse**.
- **Structural tension.** The local gate penalizes a scheme for resolving contacts well: whatever start-up content remains is kept sharp. A sharpening repair would have to cut the content by about **12×** at the sharpened width.

### 4.B Noh artificial heat flux at compressive faces: **rejected** (insufficient)

The heat flux is implemented in `amhd-startup-study` as a face-solver wrapper, `noh-hlld`, added through the solver registry without touching the library:

$$H = -\bar\rho\,(c_1 a + c_2|\Delta u|)\,\Delta e \quad\text{at compressive faces } (\Delta u<0).$$

It is added to the energy flux. It is conservative, Galilean invariant, mirror-symmetric and zero for equal states.

| 6,400 cells | PMHD01 emitted content | PMHD01 peak | PMHD01 local | PMHD02 local | PMHD01 L1 |
|---|---:|---:|---:|---:|---:|
| `hlld2` (control) | −0.2467 | −0.0536 | 0.0814 | 0.0326 | 1.79 × 10⁻³ |
| c1 = 0.1, c2 = 1 | −0.2363 | −0.0515 | 0.0782 | 0.0310 | 1.74 × 10⁻³ |
| c1 = 0.3, c2 = 0 | −0.2380 | −0.0512 | 0.0777 | 0.0308 | 1.75 × 10⁻³ |
| c1 = 0.3, c2 = 1 | −0.2314 | −0.0500 | 0.0759 | 0.0299 | 1.72 × 10⁻³ |
| c1 = 1, c2 = 1 | −0.2184 | −0.0459 | 0.0696 | 0.0275 | 1.67 × 10⁻³ |

- **Too weak.** The heat flux does what Noh designed it for: it lowers the start-up overheating, cutting the content by up to 11%. That is far from the 5.4× (PMHD01) and 2.2× (PMHD02) needed.
- **Stability cap.** The coefficient cannot be raised much. The added diffusivity c1·a·Δx has the explicit stability bound c1·a·Δt/Δx ≤ ½. At the column's Courant number of 0.35 this already caps c1 at about 1.4.
- **Cost of scaling up.** A larger coefficient would need a smaller time step and would smear every shock and contact more. §2.2 shows that more diffusion cannot pass in any case.

### 4.C Hugoniot-consistent shock-layer flux (Zaide & Roe type): **not attempted as published; see 4.D for the variant tested**

- **Idea.** Fluxes that place the intermediate shock-layer states on the Hugoniot locus (Zaide & Roe, AIAA 2011-3685 and later work) target exactly the mechanism of §3. They are reported to remove start-up errors and the anomalies of slowly moving shocks in one-dimensional gas dynamics.
- **Status for MHD.** No MHD form exists in the literature known to this investigation. Deriving and qualifying one is research, not a repair.
- **Fit with the current code.** Such a flux would plug into the face-solver interface without changing the column. The registry design was introduced on 18 December 2026 for exactly this kind of extension.
- **Limit of the evidence.** HLL, HLLD and Rusanov give the same content (§2.2). That rules out changes to the *amount* of dissipation; it does not rule out a flux designed to place shock-layer states on the Hugoniot.

### 4.D Jump-condition-consistent flux correction in captured shock layers: **works on the target; not yet a finished repair** (feasibility probe; the library version is §4.E)

*Added later on 18 December 2026, after the owner asked again for the cause and the fix. Scratch-copy code only; the library is unchanged. Evidence: `repair-investigation-20261218/rh_flux_probe/`.*

**Sharpened cause.** Inside a captured shock the cells hold mixtures $U(\theta)=U_a+\theta\,(U_b-U_a)$ of the two end states. The exact time-averaged flux through any face that a discontinuity obeying the jump conditions crosses lies on the line $F_a+g\,(F_b-F_a)$. The flux of a mixed state does not: $F(U(\theta))\neq F_a+\theta\,(F_b-F_a)$, because the flux is nonlinear. This off-line part pushes the layer states off the segment and feeds the entropy wave.

- **Why the content is solver-independent (§2.2).** HLL and Rusanov fluxes are linear combinations of $F_L$, $F_R$ and $U_R-U_L$, so for exact shock states they lie on the line. The defect comes only from $F$ of the mixed states, which is the same for every solver.

**Correction.** In each stage, after the ordinary face fluxes are computed:

1. **Find a layer.** Start from a strongly compressive face (velocity drop > 5% of the fast speed). Extend it while the face jump exceeds 1% of the largest face jump. Refuse layers longer than 16 faces.
2. **Take end states** two cells beyond the layer on each side, and form $J=U_b-U_a$, $\Delta F=F_b-F_a$ and the speed $s=\Delta F\cdot J/|J|^2$.
3. **Check the jump conditions:** residual $|\Delta F-sJ|/(c\,|J|)$, with $c$ the largest signal speed of the two end states.
4. **Identify the shock type.** Only fast shocks are treated, by the Lax condition. Take $\ell$, the left eigenvector of the one family that runs into the shock from downstream, at the downstream end state.
5. **Replace** each layer face flux $F$ by $F+\sigma\,[\,F_a+g\,\Delta F-F\,]$, with $g=\ell\cdot(F-F_a)/(\ell\cdot\Delta F)$.
6. **Weight $\sigma$ is continuous**, never a switch:
   - 1 when the residual is ≤ 10⁻³, falling logarithmically to 0 at 10⁻²;
   - falling to 0 as the layer length approaches 16 faces;
   - rising from 0 to 1 as the compression goes from 5% to 10% of the fast speed.

**Properties.**
- Each face still has one flux, so the scheme stays conservative.
- With equal states or no compressive face nothing changes: the contact case PMHD03 is bit-for-bit identical.
- At $\sigma=1$ every layer update is parallel to $\Delta F$, so the layer cannot shed an entropy wave.

**Three versions were needed; the failures are instructive.**

| Version | Change | PASS / FAIL (of 45 voting rows) | What failed |
|---|---|---|---|
| Baseline `hlld2` | — | 43 / 2 | PMHD01 and PMHD02 deep local (0.0814, 0.0326) |
| 1 | Project on $J$, hard switch | 40 / 5 | 3 convergence-ratio rows, smooth-piston local (0.033) |
| 2 | Flux chord $\Delta F$, hard switch | 41 / 4 | 2 bounded convergence-ratio rows, smooth-piston local (0.264) |
| 3 | Chord, padded end states, continuous weight | 43 / 2 | 2 bounded convergence-ratio rows |

- **Plain projection on $J$** leaves a growing tail behind the shock. Measuring with $\ell$ makes the downstream end compressive.
- **Anchoring at an impure end state** makes the corrected flux jump at the far end of the layer; the emission is then proportional to the tail cut-off. The chord form is continuous at both ends.
- **A hard switch is fatal.** The corrected and uncorrected schemes hold different shock profiles. Every on/off change releases the difference, an entropy pulse the size of the original defect. In the smooth piston the switch flickered thousands of times. With the continuous weight, $\sigma$ rises from 0 to 1 between 46 and 67 s as the shock forms, then stays at 1 with residual about 10⁻⁴.

**Version 3 against the baseline (6,400 cells unless stated; gates unchanged).**

| Row | Baseline `hlld2` | Version 3 | Gate |
|---|---:|---:|---|
| PMHD01 deep local | 0.0814 FAIL | **0.00017** PASS | < 0.015 |
| PMHD02 deep local | 0.0326 FAIL | **0.000072** PASS | < 0.015 |
| PMHD01 / PMHD02 deep L1 | 1.79 / 0.90 × 10⁻³ | 0.43 / 0.42 × 10⁻³ | < 0.025 |
| PMHD01, PMHD02 deep convergence ratios | PASS | PASS (0.63, 0.28) | each < 0.95 |
| PMHD03 contact, all rows | PASS | identical | |
| Sudden piston speed, B_n = 0 / 0.1 B* | 7.6 × 10⁻⁵ | 1.3 / 1.5 × 10⁻⁵ | ≤ 1% |
| Sudden piston wall heating (no vote) | 0.0955 | 0.0953 / 0.0874 | DIAGNOSTIC |
| Smooth piston local | 0.00808 PASS | 0.00810 PASS | < 0.015 |
| Smooth piston speed | 8.0 × 10⁻⁵ | 2.0 × 10⁻⁵ | ≤ 1% |
| Conservation, every case | ≤ 3.1 × 10⁻¹⁵ | ≤ 3.1 × 10⁻¹⁵ (largest: the contact, identical) | ≤ 3 × 10⁻¹² |
| **PMHD01 bounded convergence ratios** (400/800/1600) | 0.642, 0.445 PASS | **1.028, 0.350 FAIL** | each < 0.95 |
| **PMHD02 bounded convergence ratios** | 0.702, 0.410 PASS | **1.041, 0.347 FAIL** | each < 0.95 |

**The two new failures.** They are real misses of a frozen gate and are not explained away here.

- The corrected L1 is smaller than the baseline at every level: 0.0068 / 0.0070 / 0.0024 against 0.0286 / 0.0184 / 0.0082.
- The corrected shock is only a few cells wide, so its L1 depends strongly on where the shock sits inside a cell at the scoring time. Over ten output times between 150 and 180 s it ranges over 0.0068–0.0198 at 400 cells and 0.0034–0.0099 at 800 cells.
- At 180 s the 400-cell run happens to be at its minimum, which gives the ratio 1.03. The baseline has the same modulation (0.027–0.039 at 400 cells) on a larger base.
- Evaluated at each of those ten times (PMHD01, `rh_flux_probe/eval/phase/`), both ratios are below 0.95 at five times (150, 160, 170, 173, 179 s) and one ratio exceeds it at the other five (155, 165, 176, 178, 180 s). The extremes halve exactly per refinement (maximum 0.0198 / 0.0099 / 0.0050, minimum 0.0068 / 0.0034 / 0.0017), so the envelope converges at first order.
- The corrected L1 behaves as C(phase)·Δx with C_max/C_min ≈ 2.9. A single-time ratio stays below 0.95 at every phase only if C_max/C_min < 1.9. That is the design target for a library version; the ten-time table is a diagnostic and never replaces the frozen row.
- §10 forbids selecting a phase, so the rows stand as FAIL for this candidate.

**Known defects of the probe (must be fixed by construction in a library version).** With the correction on:
- `column.galilean_column` fails (0.027 against 10⁻¹¹): the residual, the layer rule and the weight use frame-dependent norms.
- `column.mirror_symmetry` fails marginally (1.05 × 10⁻¹¹ against 10⁻¹¹): the compression sensor uses the left cell's fast speed.
- Only fast shocks are treated; slow and intermediate shocks are left to the base scheme.
- The parameters (5% / 10% strength, 1% tail cut-off, 16 faces, 10⁻³ / 10⁻² residual, 2 pad cells) were chosen from reasoning and a coarse scan, not optimized; no sensitivity study exists.
- No dedicated negative test exists yet.
- The solver-contract test passes with the correction on (32/32).

### 4.E Library version: the opt-in `shock-layer` correction — **repairs the target rows; two bounded convergence-ratio rows fail**

*Added on 18 December 2026 after the owner's decision to develop the correction (DECISIONS items 17 and 18). The numbers in this section are development runs of the library code. They are not formal receipts; the formal rows are in STATUS.md. Evidence: `repair-investigation-20261218/shock_layer_library/`.*

**What was built.** The correction of §4.D is now a named plug-in of the library (`flux_correction.hpp`, MANUAL §4.3.6). It is off by default, and the default path is unchanged. Compared with the probe:

- every norm is taken in the frame of the layer, so the correction is Galilean invariant (9 × 10⁻¹⁵) and mirror symmetric (1.4 × 10⁻¹⁴);
- left-running shocks are treated;
- the shock speed is the least-squares solution of ΔF = sΔU; a single-component estimate made the residual noisy;
- it has 18 unit rows, including nine refusal cases and four bitwise-inactivity runs.

**Three layer rules were needed.** The first two repaired the target rows and failed on the smooth piston, for different reasons.

| Rule | Layer | Weight gate | PMHD01 / PMHD02 deep local | Smooth piston local | Verdict |
|---|---|---|---:|---:|---|
| 1 | Run of faces above 1% of the largest jump, cap 16 faces | Jump conditions, run length | 0.00032 / 0.00012 | 0.0082, but only in a narrow parameter island | Discarded |
| 2 | Peak ± 2 faces | Jump conditions, effective width | 0.00065 / 0.00023 | **0.0250 FAIL** | Discarded |
| 3 (adopted) | Peak ± 2 faces | Jump conditions, **compactness** | 0.00065 / 0.00023 | 0.00808 (bitwise the base scheme) | Adopted |

**Rule 1: a hidden on/off switch.** One-at-a-time changes around its best setting (residual window 0.01 to 0.1):

| Parameter | Values tried | Smooth piston local (gate < 0.015) |
|---|---|---|
| Residual window, lower / upper | 0.001 / 0.01; 0.003 / 0.03; 0.001 / 0.1 | 0.0249, 0.0407, 0.0318: all FAIL |
| | 0.005 / 0.05; 0.007 / 0.07; **0.01 / 0.1** | 0.0081, 0.0098, 0.0082 |
| | 0.014 / 0.14; 0.02 / 0.2 | 0.0222 FAIL, 0.0129 |
| Tail threshold | 0.005, **0.01**, 0.02, 0.03, 0.05 | 0.150 FAIL, 0.0082, 0.0377 FAIL, 0.0481 FAIL, 0.0424 FAIL |
| Length cap (faces) | 12, **16**, 20, 24, 32 | 0.0081, 0.0082, 0.0330 FAIL, 0.0483 FAIL, 0.0366 FAIL |
| Length taper (faces) | 2, **4**, 8 | 0.0211 FAIL, 0.0082, 0.0081 |
| End cells beyond the layer | 1, **2**, 3 | 0.106 FAIL, 0.0082, 0.0093 |
| Seed threshold; minimum grid speed | 0.03, 0.08; 0.001, 0.05 | unchanged (0.0082) |

The deep local rows passed in every one of these runs (at most 0.0015). The smooth piston did not vary smoothly, which the owner's conditions exclude. Traces of the weight show why:

- Between 44 and 56 s the run of faces above the tail threshold is 14 to 45 faces long, because it includes the smooth compression still arriving behind the young shock. The layer is rejected whenever the run exceeds the cap and fully corrected otherwise. Summed over the stages, the weight changed by about 50 in total, the equivalent of fifty full switches.
- The base scheme's shock on the piston grid carries an oscillation train of about 1% of the jump. A residual window inside that level made the weight follow the shock's sub-cell position.
- A larger tail threshold or cap let the correction act earlier, on layers 8 to 15 faces long whose end states are far apart in a non-uniform flow.

**Rule 2: a smooth weight is not enough.** With a fixed stencil and a continuous width measure the weight rose once, from 0 at 36 s to 1 at 48 s, and never moved again. The smooth piston still failed, at 0.0250 (0.0308 with a seven-face stencil), in fluid that crossed the shock while it formed. The jump-condition residual cannot see a smooth wave next to a shock, because states along a weak simple wave satisfy the jump conditions to third order. The correction was therefore applied where its premise, two uniform states, did not hold.

**Rule 3 (adopted): compactness.** $X$ is the jump outside the five-face stencil divided by the jump inside it (MANUAL §4.3.6, step 3). Measured values:

| Shock | Mesh (cells) | $X$ |
|---|---|---|
| PMHD01 and PMHD02, corrected, all times including the start | 400, 6,400 | ≤ 0.0152 |
| PMHD01 and PMHD02, base scheme, after the start-up wave has left | 6,400 | ≤ 0.021 |
| PMHD01 and PMHD02, base scheme, while the start-up wave is near the shock | 400, 6,400 | up to 0.096 |
| Smooth piston, base scheme, developed shock (60 to 180 s) | 1,600, 6,400 | 0.133 to 0.172 |
| Smooth piston, compression steepening into a shock (28 to 60 s) | 1,600, 6,400 | 1.7 falling to 0.14–0.20 |

The weight is 1 for $X\le0.03$ and 0 for $X\ge0.07$. Consequences:

- A shock that is compact from the start, as in the frozen step cases, is corrected at full weight throughout.
- The smooth piston's shock is never compact: it forms inside a compression, and afterwards carries the base scheme's oscillation train. The correction never engages, and the run is bit for bit the base scheme's (unit row `correction.inactive_formed_shock`).
- The sudden piston's shock is born at the wall, where a layer has no downstream end cell. The correction declines there (a line-end rule). By the time the shock has room it has the base profile.

**Why not convert a developed shock.** The corrected and uncorrected schemes hold different discrete shock profiles. Any change of the weight releases the difference, and for a developed shock that difference is of the size of the defect being repaired. Rule 3 therefore restricts the correction to shocks that never had the base profile.

**Results with the adopted rule and frozen parameters** (gates unchanged). The formal job `amhd-review.YrvHQs0S` reproduces every number of this table as a row, for both methods.

| Row | Base `hlld2` | `hlld2+shock-layer` | Gate |
|---|---:|---:|---|
| PMHD01 deep local | 0.0814 FAIL | **0.00065** | < 0.015 |
| PMHD02 deep local | 0.0326 FAIL | **0.00023** | < 0.015 |
| PMHD01 / PMHD02 deep L1 | 1.79 / 0.90 × 10⁻³ | 0.44 / 0.42 × 10⁻³ | < 0.025 |
| PMHD01 / PMHD02 deep convergence ratios | 0.494, 0.443 / 0.497, 0.421 | 0.627, 0.282 / 0.629, 0.276 | each < 0.95 |
| PMHD01 / PMHD02 shock position error (cells) | 0.32 / 0.34 | 0.094 / 0.096 | ≤ 4 |
| **PMHD01 bounded convergence ratios** | 0.642, 0.445 | **1.026, 0.353 FAIL** | each < 0.95 |
| **PMHD02 bounded convergence ratios** | 0.702, 0.410 | **1.039, 0.348 FAIL** | each < 0.95 |
| Smooth piston: local, speed, work | 0.00808, 7.96 × 10⁻⁵, 5.27 × 10⁻⁵ | identical | < 0.015, ≤ 1%, ≤ 1% |
| Sudden piston speed error | 7.5796063 × 10⁻⁵ | 7.5796052 × 10⁻⁵ | ≤ 1% |
| Sudden piston wall heating (no vote) | 0.095502 | 0.095503 | DIAGNOSTIC |

**Sensitivity of the adopted rule** (one parameter at a time; frozen values in bold).

| Parameter | Values tried | PMHD01 / PMHD02 deep local (gate < 0.015) | Smooth piston local (gate < 0.015) | Sudden piston: speed error × 10⁵ (gate ≤ 1%); wall heating (no vote) |
|---|---|---|---|---|
| Compactness, full weight below | 0.02, **0.03**, 0.05 | 0.00065 / 0.00023 | 0.00808 | 7.580; 0.0955 |
| Compactness, zero weight above | 0.05, **0.07** | unchanged | 0.00808 | 7.580; 0.0955 |
| | 0.10 | unchanged | 0.00808 | 7.579; 0.0957 |
| | 0.15 | unchanged | 0.00811 (partial engagement) | 7.451; 0.0964 |
| | 0.30 | unchanged | 0.00801 | 0.707; 0.0950 (the shock is converted) |
| Stencil half-width (faces) | 1 | **0.092 / 0.035 FAIL** | 0.00808 | 7.580; 0.0955 |
| | **2** | 0.00065 / 0.00023 | 0.00808 | 7.580; 0.0955 |
| | 3 | 0.00010 / 0.00004 | 0.00808 | 7.579; 0.0961 |
| End cells beyond the layer | 1, **2**, 3 | 0.00116 / 0.00042, 0.00065 / 0.00023, 0.00057 / 0.00021 | 0.00808 | 7.580; 0.0957, 0.0955, 0.0955 |
| Neighbourhood (faces) | 8, **16**, 24 | unchanged | 0.00808 | 7.580; 0.0956, 0.0955, 0.0955 |
| Residual window | 0.003 / 0.03, **0.01 / 0.1**, 0.03 / 0.3 | unchanged | 0.00808 | 7.580; 0.0955 |
| Seed threshold; minimum grid speed | 0.03, **0.05**, 0.08; 0.001, **0.01**, 0.05 | unchanged | 0.00808 | 7.580; 0.0955 |

- **How the columns were run.**
  - The sudden-piston column was run with the final rule. Every voting row of every run passes.
  - The shock and smooth-piston columns were run before the line-end rule was added. That rule can only turn a correction next to a line end into a refusal. The frozen shocks stay far from both ends.
  - Reruns with the final rule reproduce every digit: the frozen values (all columns), and the smooth piston at 0.15 and 0.30, the only variants in which the correction engages there.
- The results vary smoothly. The one hard limit is the stencil: it must cover the corrected profile, which is three to four faces wide.
- Moving either end of the compactness window by about 40% changes nothing in the shock rows or the smooth piston, and the sudden-piston speed error by at most one unit in its fourth digit. With the upper end at 0.15 or more, the pistons' shocks begin to be converted; in these two problems that was harmless.
- These parameters were chosen with the frozen rows in view. The table is the evidence that they are not finely tuned; it is not an independent test.

**The two bounded convergence-ratio rows.** They fail as frozen, as in §4.D, and for the same reason: the corrected shock is three to four faces wide, so its L1 error depends on where the shock sits inside a cell at the scoring time.

- At 180 s the release rows give L1 = 0.00684 / 0.00702 / 0.00248 at 400 / 800 / 1,600 cells for PMHD01, so the first ratio is 1.026. The corrected L1 is smaller than the base scheme's at every level (0.0286 / 0.0184 / 0.0082).
- Evaluated at ten times with the study tool (`amhd-startup-study`, adopted rule, PMHD01; diagnostic only):

  | t (s) | L1 at 400 / 800 / 1,600 cells | Ratios | Frozen gate at this time |
  |---:|---|---|---|
  | 150 | 0.0199 / 0.0100 / 0.0050 | 0.502, 0.501 | met |
  | 155 | 0.0068 / 0.0070 / 0.0025 | 1.026, 0.354 | missed |
  | 160 | 0.0140 / 0.0049 / 0.0031 | 0.350, 0.635 | met |
  | 165 | 0.0123 / 0.0034 / 0.0035 | 0.279, 1.030 | missed |
  | 170 | 0.0097 / 0.0062 / 0.0017 | 0.635, 0.281 | met |
  | 173 | 0.0182 / 0.0083 / 0.0034 | 0.457, 0.413 | met |
  | 176 | 0.0078 / 0.0093 / 0.0043 | 1.185, 0.467 | missed |
  | 178 | 0.0073 / 0.0081 / 0.0033 | 1.108, 0.404 | missed |
  | 179 | 0.0174 / 0.0076 / 0.0028 | 0.435, 0.376 | met |
  | 180 | 0.0069 / 0.0070 / 0.0025 | 1.024, 0.350 | missed |

- PMHD02 behaves the same way: met at the same five times, missed at the same five.
- The largest and smallest L1 over the ten times halve exactly per refinement (0.0199 / 0.0100 / 0.0050 and 0.0068 / 0.0034 / 0.0017), so the envelope converges at first order. Their ratio is 2.9 at every level.
- A single-time ratio stays below 0.95 at every sub-cell position only if that ratio is below 1.9. No version of the sharp correction came near it.
- §10 forbids selecting a phase. The two rows stand as FAIL for this candidate, and the table above never replaces them.

**A first-order flux inside the layer (tried, removed).** Taking the layer coordinate $g$ from a monotone first-order flux of the cell averages gives a profile that translates almost rigidly. Under rule 1 with a 32-face cap:

| Quantity | Sharp (stage flux) | First-order flux |
|---|---:|---:|
| L1 at 400 cells over ten times, largest / smallest | 2.9 | 1.34 |
| Ratio gate met at | 5 of 10 times | 10 of 10 times |
| L1 at 400 / 800 / 1,600 cells, 180 s | 0.0068 / 0.0070 / 0.0024 | 0.0486 / 0.0294 / 0.0133 |
| PMHD01 deep local | 0.00032 | 0.00066 |
| Smooth piston local | 0.0366 FAIL (this cap) | **0.240 FAIL** |

It passes the ratio at every phase by spreading the shock over more than 16 faces (at the 1% level), which makes the L1 error three to seven times larger. It failed the smooth piston under rule 1, and so wide a profile contradicts the compact-layer premise of rule 3. It was removed from the library; its source is kept with the evidence.

**Stop conditions of DECISIONS item 17.**

| Condition | Outcome |
|---|---|
| Galilean invariance and mirror symmetry at 10⁻¹¹ with the correction active | Met: 9 × 10⁻¹⁵ and 1.4 × 10⁻¹⁴ |
| Bitwise inactive on a contact, uniform flow, a resolved smooth compression | Met; also on a shock formed from a smooth compression |
| Parameters fixed before the formal run | Met (DECISIONS item 18) |
| Frozen convergence-ratio rows pass at every sub-cell position | **Not met.** Goes to technical review; the gate is unchanged |

## 5. Conclusion

1. **What needed repair.** Two release rows of the default candidate: `hlld2.PMHD01.deep.local` (0.0814) and `hlld2.PMHD02.deep.local` (0.0326), gate < 0.015 at 6,400 cells.
2. **Cause (established).** The flux of the mixed states inside a captured shock does not satisfy the jump conditions (§4.D). The start-up from a step leaves the resulting excess behind as an entropy wave (§1–§2). It is the same for every face solver.
3. **Repairs that do not work:** other solvers, more diffusion, other Courant numbers, sharpening reconstruction and Noh's heat flux (§2, §4.A, §4.B). Initializing from the discrete profile is not allowed.
4. **Repair that removes the defect:** the opt-in `shock-layer` flux correction (§4.E). With it the two rows are 0.00065 and 0.00023. The deep L1 error is two to four times smaller and the shock position error three times smaller. The contact, the refusal case and both pistons are unchanged.
5. **It is not a compliant finished repair.** The corrected candidate fails two other frozen rows, the PMHD01 and PMHD02 bounded convergence ratios (1.026 and 1.039 against < 0.95). No candidate passes every mandatory row.
6. **Limits of the correction** (MANUAL §4.3.6):
   - fast shocks only;
   - only shocks that are compact from the start; it does not engage on a shock formed from a smooth compression or born at a wall;
   - verified on isolated plane shocks only.
7. **Disposition.** `hlld2` keeps its §10 FAIL, and `hlld2+shock-layer` has its own FAIL rows. No gate, band, initial condition or benchmark was changed. Under §10 item 4 and DECISIONS item 17 the open defect returns to technical review.

## 6. Questions for technical review

*Outcome, 18 December 2026: the owner decided these questions in DECISIONS item 19. The qualified scope is smoothly driven shocks; `hlld2` goes forward with the step-start rows on record as a limitation; the correction stays experimental; the convergence-ratio gate is unchanged. The questions are kept as they were put. The decision is implemented and was run as the formal job `amhd-review.wem0CIe6` (STATUS.md).*

1. **The bounded convergence-ratio rows.** The frozen gate compares L1 at one time on three meshes. For a shock three to four faces wide that ratio depends on the shock's sub-cell position: the corrected candidate meets it at five of ten times and misses it at five (§4.E). Its L1 is smaller than the base scheme's at every mesh and its envelope converges at first order. Whether a single-time ratio is the intended measure for a sharp shock is a question for review. This investigation does not propose a gate.
2. **Which candidate goes forward.** `hlld2` fails the two deep local rows. `hlld2+shock-layer` passes them and fails the two bounded ratio rows. The stop rule holds for both until review rules.
3. **Scope of the correction.** It deliberately leaves shocks formed from smooth flow, and shocks born at a wall, to the base scheme. Review should confirm that this scope is acceptable for the problems of part 2.
4. **A wider corrected shock.** A first-order flux inside the layer passes the ratio at every sub-cell position, at the cost of an L1 error three to seven times larger (§4.E). It is not compatible with the adopted layer rule as it stands, and was not pursued.

**Scope reminder for part 2.** Without the correction, the defect affects only shocks started from a discontinuity; the smooth piston passes at 0.0081 (§9.3).

## 7. Provenance and reproduction

- **Library code** (all non-Markdown files of `src/axisymmetric_mhd`): SHA-256 of the per-file list `068e57b5…` (`identity.txt`, `source-files.sha256`).
- **Source revision:** `1dfd438` plus the untracked library. Compiler: g++ 9.4.0, `-O3 … -fno-fast-math -ffp-contract=off`.
- **Executables:**
  - `bin/amhd-startup-study` (stage 1): SHA-256 `e0f7e230…`.
  - `bin/amhd-startup-study.v2` (stage 2; adds L1, the midpoint offset and PMHD03, same physics path): SHA-256 `463690a9…`.
  - `bin-probe/amhd-startup-study`: the THINC probe build of a scratch copy; its modified column source is `bin-probe/planar_column.probe.cpp`.
- **Flux-correction probe (§4.D):** `rh_flux_probe/` holds the modified column source, the probe executables with SHA-256 hashes, the evaluation script, the logs and rows of all three versions, the smooth-piston activation trace and the phase study. Its rows are probe output, not formal receipts.
- **Scripts:** `stage1.sh`, `probe.sh`, `stage2_noh.sh`. Each writes a fresh directory and refuses to overwrite. All 36 runs exited 0 (stage 1: 20, probe: 8, Noh scan: 8).
- **Bit identity of the default path:** 155/155 rerun formal rows identical after the solver refactor; all 219 rows of the first formal job identical in the second, which includes the correction as an opt-in (STATUS.md).
- **Library version of the correction (§4.E):** `shock_layer_library/` holds the study scripts, the logs and rows of every parameter study (rules 1 and 3), the weight traces, the ten-time ratio study, the source of the two discarded versions (thresholded run; first-order option) and the SHA-256 hashes of the study executables; its `README.txt` describes each directory. The frozen-default development run gives rows identical to the formal `hlld2+shock-layer` rows, 35 of 35. Its rows are development output, not formal receipts.
