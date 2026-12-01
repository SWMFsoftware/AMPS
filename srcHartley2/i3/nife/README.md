# i3_nife: the 3I/ATLAS Ni and Fe model (MAVEN/IUVS case 2)

Added 2026-11-30 at the user's request. `i3_nife` is a separate AMPS application built from the I3 code: same
executable source (`srcHartley2`), its own build input `input/i3_nife.conf` and runtime deck
`input/i3_nife.in`. The I3 model (`input/i3.conf`, `input/i3.in`, the campaign decks and the nightly test
`i3`) is unchanged; see "Effect on I3" below.

It simulates the Fe and Ni atoms of 3I/ATLAS in MAVEN/IUVS case 2 (2025-10-03, r_h = 1.66 AU,
ṙ = −36.2 km/s) and compares their brightness with the IUVS Ni (227.0–237.0 nm) and Fe (245.0–255.5 nm)
profiles of 2025-10-03 07:25. The physics follows the Ni/Fe proposal of 2026-11-27
(`validation_runs/i3_ni_fe_proposal_20261127/PROPOSAL_Ni_Fe_I3.docx`, outside git).

## 1. Model

| Part | Choice | Source |
|---|---|---|
| Species | H2O, CO, FECO5 (Fe(CO)5), NICO4 (Ni(CO)4), FE, NI | user specification |
| Background gas | H2O only, 175 K uniform surface source, no photochemistry; collisions and Gombosi (1986) rotational cooling as in I3 | user specification |
| Q(H2O) | 3.775e28 s^-1 | I3 campaign `qfit_20261123`, case 2 (fitted to the IUVS OH); user decision |
| Q(Fe(CO)5), Q(Ni(CO)4) | carbonyl-sublimation fit of Hutsemékers et al. (2026b) at 1.66 AU, 2.85e24 and 3.62e24 s^-1, rescaled by v_AMPS / (0.85 r_h^-1/2 km/s) (proposal eq. 4); the rescaling is applied to a run made with the published rates (linear trace scaling, section 3) | proposal Table 3; user decisions |
| Carbonyl injection | 175 K, uniform | proposal Table 2 |
| Chemistry | FECO5 → FE + 5 CO, NICO4 → NI + 4 CO, FE → removed, NI → removed | user specification |
| Photolysis rate | k(1 AU) = 1/(340 s) for both carbonyls (2I/Borisov Ni-parent lifetime, Guzik & Drahus 2021), × (1 AU/r_h)^2, no solar-activity scaling | proposal Tables 6–7 |
| Excess energy | 1.05 eV (Fe(CO)5), 1.16 eV (Ni(CO)4): reproduces the rms recoil of the sequential CO loss with the AMPS K-body generator | proposal Tables 5, 7 |
| Photoionization | Fe 3.790e-6, Ni 8.657e-7 s^-1 at 1 AU (Leiden cross sections × FISM2 of the case-2 interval), × (1 AU/r_h)^2 | proposal Table 6 |
| CO | product of the photolysis only; collides; no CO photochemistry | user decision |
| Collisions | every pair explicit (`reference/nife_collisions.csv`): H2O–H2O, H2O–CO, CO–CO as in I3; every pair with a metal species a hard sphere with d_ij = (d_i + d_j)/2, d(H2O) = 2.605 Å, d(CO) = 3.65 Å (CHEMKIN), d(Fe(CO)5) = 6.0 Å, d(Fe) = 4.3 Å (Lennard-Jones σ estimated by Rumminger et al. 1999, Combust. Flame 116:207, Table 2), Ni(CO)4 and Ni set equal by analogy (no published value) | user decision after a literature search (no measured value exists for any of the four species) |
| Internal energy | only H2O rotates (LB, Z_rot = 5), as I3 | I3 |
| Domain | nucleus 2.5 km to 3e5 km, 2000 geometric cells from the surface mean free path | user specification; I3 numerics |
| Brightness | per particle, optically thin, Swings effect per particle; four core models (below) | proposal section 5 |
| Radiation pressure | not included (1-D); the spherical model holds to ~0.9–1.2e5 km in every direction and ~1.2–1.5e5 km azimuthally in case 2 (proposal section 4.5) | — |
| Product carriers | `simulation.daughter_carrier_initialization = REACTION_ANCESTORS`: Fe, Ni and CO start with the carrier W/dt of their own parents | see below |

Masses (`input/species.input`): Fe 55.845, Ni 58.6934 amu (standard atomic weights); Fe(CO)5 195.845 and
Ni(CO)4 170.6934 amu, the sums of their products with the nominal CO mass (28) of the comet chemistry, so
the reactions conserve the compiled masses exactly (0.03% from the molecular weights).

### Product carriers of trace parents

In I3 every species without its own source starts with the largest carrier rate W/dt of all direct sources
(H2O or CO). For i3_nife that is H2O, 1e4 times the carbonyl carriers: a photolysis event then creates an
Fe carrier with probability ~Q(Fe(CO)5)/Q(H2O) ≈ 1e-4 (unbiased, CometChemistry converts by the W/dt ratio),
and the regular weight adaptation never lowers the carrier of a block that holds no particle. The first
short runs (2026-11-30) confirmed it: ~80,000 Fe(CO)5 photolyses gave 3–7 Fe carriers in 10,000 iterations.
The runtime key `simulation.daughter_carrier_initialization = REACTION_ANCESTORS` (new, optional) starts
each such species with the largest W/dt of the direct sources it descends from through positive-rate
reactions; Fe, Ni and CO then get one carrier per event. Without the key the old rule
(`MAXIMUM_DIRECT_SOURCE`) applies, so I3 is unchanged. The run log prints the initial carriers
(`radial initial carrier W/dt`).

### g-factors

Core models of `src/models/resonance_fluorescence` (README there), tabulated at r_h = 1.66 AU and valid only
there (the window g-factors depart from r_h^-2 scaling by up to 9% between 1 and 1.66 AU):

| Record | Model | g at ṙ = −36.2 km/s (s^-1) |
|---|---|---|
| `NI_227` | `NI_I_227_237NM_IUVS_1P66AU`: Ni I photons in 227.0–237.0 nm | 3.583e-3 |
| `FE_227` | `FE_I_227_237NM_IUVS_1P66AU`: Fe I photons in 227.0–237.0 nm | 3.037e-4 |
| `FE_245` | `FE_I_245_2555NM_IUVS_1P66AU`: Fe I photons in 245.0–255.5 nm | 7.516e-3 |
| `NI_245` | `NI_I_245_2555NM_IUVS_1P66AU`: Ni I photons in 245.0–255.5 nm | 1.928e-5 |

Multilevel equilibrium of all NIST ASD Fe I / Ni I lines, solar spectrum with resolved Fraunhofer cores,
window edges convolved with the 1.2-nm IUVS line spread. Air instead of vacuum wavelengths changes these by
≤ 0.8%; a sharp window (no line spread) by ≤ 0.4%, except `NI_245` (+3.1%: its Ni I 255.41-nm line sits on the
window edge). How the tables were computed: [../README.md](../README.md), section "Ni and Fe atoms: the model
`i3_nife` in detail".

Optical depth: each record flags line-centre τ > 0.1 of its strongest ground-level line (Ni I 232.07 nm,
f = 0.68; Fe I 248.40 nm, f = 0.54; Doppler b = 1 km/s) using the total column; it is a diagnostic and is
never applied.

## 2. Comparison with MAVEN/IUVS

- **Observations.** `reference/iuvs_case2_ni_fe_profiles_digitized.csv`, digitized from the figure supplied by
  the user (`tools/digitize_iuvs_profiles.py`; source PNG SHA-256 `1b22329a…7889878`, not stored in git).
  The calibration comes from the tick marks (fit residual < 0.5 px): 27,842 km per spatial element; the
  comet at element 13.00. σ = (upper − lower 2σ line)/4. Ni element 31 and Fe element 23 lie outside the
  plotted frame and are missing. Elements 10–16 carry open circles in the figure; their meaning is not
  stated, and they are flagged (`circled`), not used differently. Fe element 20 (−0.0151 kR) has no lower
  2σ line in the figure, hence no σ; it is plotted but not in χ².
- **Window brightness.** The IUVS radiance is all emission in the window (user decision): Ni window =
  Ni I + Fe I photons in 227.0–237.0 nm; Fe window = Fe I + Ni I photons in 245.0–255.5 nm.
- **Footprint.** Each element is a 27,842 × 27,842 km square (user decision); the model is averaged over it.
- **Symmetry.** Negative distances are folded onto positive ones (user specification).
- **Outer coma.** The model column stops at 3e5 km. A collisionless continuation (n ∝ exp(−r/(u τ))/r^2,
  fitted at 0.5–0.95 R, AMPS effective g at 0.5–0.9 R) adds the atoms beyond it; both the continued and the
  truncated result are shown (user decision).

- **Inside-domain brightness between the AMPS impact parameters.** AMPS tabulates the brightness on a
  200-point logarithmic grid that ends at 0.943 R and R. Near R the inside chord is 2 sqrt(R^2 − ρ^2), so the
  tool interpolates B / sqrt(1 − (ρ/R)^2) and restores the chord factor (a plain log-log interpolation was up
  to 100% low at 0.95–1.0 R and 6–7% low in the pixel at 2.8e5 km; test 8 of `tests/test_nife_postprocess.py`).
- **Figures.** Every comparison is drawn twice: linear axes (`P`) and log-log axes (`P` with `_loglog` before
  the extension; user request 2026-11-30). `compare` also draws the normalized residuals (IUVS − model)/σ of
  every pixel against linear and log distance (`P_residuals`, `P_residuals_logx`); they show the pixels with
  IUVS values ≤ 0 that the log-log figure cannot. Curves of the comparison figure: the model pixel mean with the
  continuation beyond 3e5 km, and without it (AMPS domain only, drawn for the pixels centred inside 3e5 km).
  Each panel states the shares of the two atoms in the modelled window radiance at the centre pixel: Ni window
  Ni I 94.1%, Fe I 5.9% (25 Fe I lines fall in 227–237 nm, among them the ground-term lines at 227.67 and
  229.89 nm); Fe window Fe I 99.65%, Ni I 0.35% (Ni I 247.76 nm and two weaker lines). The per-atom values are
  in the table (`model_pixel_named_atom_kR`). On the log-log axes each pixel sits at its area-mean distance from
  the comet ⟨ρ⟩ (centre pixel 0.383 × 27,842 = 10,650 km; column `pixel_mean_rho_km` of the table); IUVS
  values ≤ 0 or below the axis floor cannot be drawn and their number is printed in the panel.

- **Optical depth.** The model is optically thin. `compare` reports, per window, the largest impact parameter
  where the line-centre τ of the named atom's strongest line exceeds 0.1 and the share of the centre-pixel model
  radiance from inside it (`optical_depth` in the JSON; test 9). That share is an upper limit (no
  self-absorption).

`tools/nife_postprocess.py compare RUN --out K --eq4-scale --plot P --csv C --json J` makes the figures and the
table (`--sources` names another source table, e.g. for an interim output; `--note` prints a banner).
`tools/nife_postprocess.py overlay --table LABEL=CSV ... --reference LABEL=CSV --plot P` draws the model of up to
three `compare` tables over the IUVS profiles, with their difference from the reference table in %
(`P`, `P_loglog`).

## 3. Workflow

```sh
# inputs (reference tables -> build input and deck)
python3 srcHartley2/i3/nife/tools/make_collision_table.py
python3 srcHartley2/i3/nife/prepare_i3_nife.py            # refuses until the eq. 4 rates are in the source table
python3 srcHartley2/i3/nife/prepare_i3_nife.py --provisional-published-q --out-dir DIR   # for the speed run

# build (a scratch tree; never master's build/)
./Config.pl -install -compiler=gfortran,gcc_mpicc
./Config.pl -application=i3_nife -spice-path=nospice -spice-kernels=nospice -amps-test=off
rm -rf -- build && make -j32 EXTRACOMPILEROPTIONS=-O3

# 1. full-length run with the published carbonyl Q (provisional deck; stops on the convergence test)
mpiexec -n 128 ./amps -i i3_nife.in -case 2
# 2. outflow speed of Fe and Ni at 1e3-1e4 km of the converged output K -> Q_AMPS (eq. 4) into the source table
python3 srcHartley2/i3/nife/tools/nife_postprocess.py speed RUN --out K --update-sources
python3 srcHartley2/i3/nife/prepare_i3_nife.py            # input/i3_nife.{conf,in} with Q_AMPS
# 3. comparison, the same run scaled to Q_AMPS
python3 srcHartley2/i3/nife/tools/nife_postprocess.py compare RUN --out K --eq4-scale --plot P --csv C --json J
```

One run instead of two (user decision 2026-11-30): Fe(CO)5, Ni(CO)4 and their products are trace species
(source rates 7.5e-5 and 9.6e-5 of Q(H2O), product CO 7.7e-4; metal–metal collisions ~1e-4 as frequent as
metal–H2O). They do not change the H2O flow, and every metal density, column and brightness is proportional
to its parent's source rate. `compare --eq4-scale` therefore multiplies the Fe photons by
Q_AMPS(FECO5)/Q_run(FECO5) and the Ni photons by Q_AMPS(NICO4)/Q_run(NICO4) (inside the domain, the
continuation and the optical depth). The deck `input/i3_nife.in` with Q_AMPS is the reproducible statement of
the model; it was not itself run. It differs from the deck of the run only in the two carbonyl rates and in
`mesh.surface_resolution_m` (0.573096 instead of 0.573250 m, −0.027%: the carbonyls are part of the surface
mixture mean free path). Short runs with the metal collision diameters ×0.7 and ×1.3 give the sensitivity of
v_AMPS.

The application name is `i3_nife`, not `i3.NiFe`: `Config.pl` lower-cases the name, and for the application
`i3` it copies `input/i3.*` into the tree root, which would also pick up `i3.NiFe.*` files.

## 4. Case-2 result (2026-12-01)

Outputs in `validation_runs/i3_nife_20261130/final_out6/` (outside git):

- `nife_iuvs_comparison_case2{,_loglog}.png`: model vs IUVS;
- `nife_iuvs_comparison_case2_residuals{,_logx}.png`: (IUVS − model)/σ;
- `nife_iuvs_comparison_case2_diameters{,_loglog}.png`: the diameter runs (`overlay`);
- `nife_iuvs_comparison_case2_all.pdf`: the six figures;
- the table (`.csv`), the summary (`.json`), `speed_out6.json`, `budget_out6.json`;
- the diameter runs in `final_out6/sensitivity/`.

**Run.** `validation_runs/i3_nife_20261130/pubq_nominal` (published carbonyl rates, 128 ranks, sampling windows
of 10,000 iterations, seed 104731). Converged after 70,000 iterations, 9.5 h: the largest relative L1 change of
any species' radial profile was 0.016, 0.0062, 0.0029 in windows 5–7 (tolerance 0.05). Output 6 (iterations
60,000–70,000) is used.

| Check (output 6) | Fe | Ni |
|---|---|---|
| parent: (photolysis + outflow)/Q | 0.9995 | 1.0001 |
| atom: (outflow + ionization)/production | 1.004 | 1.000 |
| atoms ionized inside 3e5 km | 38% | 10% |
| v_AMPS, mean radial speed at 1e3–1e4 km | 818.6 m/s | 834.3 m/s |
| eq. 4 factor v_AMPS / 659.73 m/s | 1.2407 | 1.2645 |
| Q_AMPS (source table, `input/i3_nife.in`) | 3.536e24 s^-1 | 4.580e24 s^-1 |

H2O flux/Q(H2O) = 0.999 at 1e3 and 1e4 km. The H2O-only background expands at 741 m/s at 1e3–1e4 km; the I3
case-2 coma (with CO and CO2) expands at ~600 m/s.

**Collision diameters.** The short runs (64 ranks, stopped at 40,000 iterations; their last 5,000-iteration window
passed the convergence test once) give v_AMPS(Fe) = 819.7 (nominal), 825.4 (×0.7), 813.6 m/s (×1.3), and v_AMPS(Ni)
= 834.5, 843.2, 826.1 m/s: ±0.7% (Fe) and ±1.0% (Ni). The modelled pixel radiances change by ≤ 0.15% at the
centre, ≤ 1.4% inside 3e5 km and ≤ 1.9% beyond it (Fe, ×1.3). Eq. 4 makes the inner-coma column ∝ Q_AMPS/v_AMPS = Q_pub/v_pub, independent of the AMPS
speed, so the comparison does not depend on the diameters. The nominal short run reproduces the full run to 0.13%
in v_AMPS and 0.2% in the centre pixels.

**Comparison** (pixel means, kR; model with the outer-coma continuation, eq. 4 rates):

| Window | −27,800 km obs / model | centre obs / model | +27,900 km obs / model | χ² per point |
|---|---|---|---|---|
| Ni 227.0–237.0 nm | 0.0320 / 0.0187 | 0.0654 / 0.0640 | 0.0468 / 0.0186 | 3.27 (31 pixels) |
| Fe 245.0–255.5 nm | 0.0339 / 0.0258 | 0.0649 / 0.0933 | 0.0313 / 0.0256 | 4.00 (30 pixels) |

σ-weighted mean observed/model by distance:

| Window | first neighbours | 4e4–1e5 km | 1e5–3e5 km | ≥ 3e5 km |
|---|---|---|---|---|
| Ni | 1.96 | 1.54 | 2.28 (0.0054 ± 0.0009 vs 0.0024 kR) | 2.4 (0.0023 ± 0.0010 vs 0.0010) |
| Fe | 1.25 | 0.59 | 0.34 (0.0009 ± 0.0012 vs 0.0025 kR) | obs −0.0012 ± 0.0010 vs 0.0007 |

- Both observed profiles are flatter at the centre than the model: first-neighbour/centre ratio 0.60 (Ni) and
  0.50 (Fe) observed, 0.29 and 0.28 modelled. The modelled atoms are released close to the nucleus
  (photolysis scale length ≈ 0.74 km/s, the H2O flow, × 340 s × r_h² ≈ 700 km), so the model's inner
  profile is ~1/ρ.
- The sum of the three inner pixels is 1.42 × the model for Ni and 0.90 × for Fe.
- Beyond 4e4 km the observed Ni lies 1.5–2.4 × above the model and the observed Fe below it.
- The continuation beyond 3e5 km adds 1.2% (Ni) and 0.6% (Fe) at the centre. Fe I gives 6% of the Ni-window
  centre radiance; Ni I gives 0.35% of the Fe window.

**Optical depth** (diagnostic): the line-centre τ exceeds 0.1 out to ρ = 3,064 km (Ni I 232.07 nm; τ_max = 2.2)
and 2,031 km (Fe I 248.40 nm; τ_max = 1.5) at b = 1 km/s; 18% (Ni) and 12% (Fe) of the modelled centre-pixel
radiance comes from there and is an upper limit.

**Limitations.**

- Radiation pressure is not included (1-D).
- Thin emission; see the optical depth above.
- The footprint is a square pixel; the IUVS spatial response and pointing during the exposure are not included.
- Ni element 31 and Fe element 23 are outside the figure; Fe element 20 has no σ.
- The meaning of the circles around elements 10–16 is not stated.
- `input/i3_nife.in` was not itself run (section 3).
- g-factors are valid at 1.66 AU only.

## 5. Effect on I3

Code changes shared with I3 (all additive):

- `srcHartley2/CometRuntimeInput.cpp`:
  - the direct sources are every compiled species with a `source.<SP>.*` block (was the fixed list H2O, CO,
    CO2);
  - the OH and H emission records are optional;
  - the Lyman-α flux is required only with the H model.
- `srcHartley2/RadialSimulation.{h,cpp}`: the optional daughter-carrier initialization (default unchanged)
  and one log line with the initial carriers.
- `srcHartley2/CometBrightness.{h,cpp}`: the four Fe/Ni models.
- `src/models/resonance_fluorescence`: the four models, `Status::HeliocentricDistanceNotTabulated`,
  `ModelMetadata::fixedHeliocentricDistance`, tests.
- `input/species.input`: Fe, Ni, FeCO5, NiCO4.

Receipt (2026-11-30, `validation_runs/i3_nife_20261130/`): an I3 test-mode build of the unmodified HEAD
(`84f0f78`) and one of the modified tree gave byte-identical outputs for all 28 tables of input/i3-test.in
case 1 (STATE_RESOLVED and SA1982_VH) and input/i3.in case 5 (H, OH and O brightness included), 4 ranks;
`--validate-runtime-input` passes for all six cases and both OH-loss variants. The I3 unit tests pass
(brightness, chemistry variants, `prepare_i3_cases.py`, resonance-fluorescence `make test`).

## 6. Files

| Path | Content |
|---|---|
| `prepare_i3_nife.py` | writes `input/i3_nife.conf` and `input/i3_nife.in` |
| `reference/nife_reactions.csv` | reactions, 1-AU rates, excess energies, sources |
| `reference/nife_case2_sources.csv` | Q(H2O), published and AMPS carbonyl rates, injection temperatures |
| `reference/nife_collisions.csv` | the 21 collision laws (from `tools/make_collision_table.py`) |
| `reference/iuvs_case2_ni_fe_profiles_digitized.csv` | the IUVS profiles |
| `tools/digitize_iuvs_profiles.py` | digitizer |
| `tools/nife_postprocess.py` | outflow speed (eq. 4), budget, continuation, pixel average, optical-depth diagnostic, comparison |
| `tests/` | generator and post-processing tests |
