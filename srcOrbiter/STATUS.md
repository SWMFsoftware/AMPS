# srcOrbiter development status

## Single-impact plate scattering

This benchmark verifies the gas–surface boundary used by `srcOrbiter`. A monoenergetic beam hits the center of a tilted triangulated plate. The force-free cut-surface mover finds the impact, calls `SurfaceBoundaryCondition`, and advances the surviving tracer into the gas. The benchmark records the outgoing velocity and production momentum accumulator, then removes the tracer before processing the next impact.

The fixture uses H₂O at 3 km/s, a wall at 300 K, and an incident number density of \(1.5\times10^{21}\,\mathrm{m^{-3}}\). The flat-plate input uses the scattering coefficients and temperatures of the sphere-drag benchmark. The density sets the momentum-flux scale. The central aperture is 1 m² on a closed, 2 m × 2 m × 0.1 m slab. Incidence is measured from the inward normal. The nine models run at 0°, 45°, 75°, and the near-grazing 85°, with one million impacts per case by default. At 85° the normal component of the beam is 261 m/s, 0.50 wall thermal speeds, and the impact flux is 8.7% of the flux at normal incidence. Gas collisions are disabled. Each nightly case uses four MPI ranks with one thread per rank. The case manifest records the base Mersenne Twister seed.

### Independent reference

All velocities are evaluated in the wall frame. The normal points into the gas. The tangential axis points along the tangential component of the oblique incident beam, and the transverse axis completes a right-handed frame. Let \(a={\sqrt{2k_\mathrm{B}T_w/m}}\), with \(T_w\) the wall temperature. The analyzer compares the following distributions in units of \(a\).

| Model | Reference |
| --- | --- |
| Adsorption | Every incident particle is removed. Its full momentum goes to the wall. |
| Specular | The normal component reverses and the tangential vector is conserved. |
| Diffuse | Rayleigh normal speed and independent zero-mean Gaussian tangent components. The outgoing normal direction cosine has CDF \(F(\mu)=\mu^2\). |
| Maxwell | A specular atom plus a diffuse branch. The analyzer checks the branch fraction and the conditional diffuse distribution. |
| CLL and quasi-specular CLL | Rice normal speed and Gaussian tangent components with the configured accommodation coefficients. |
| Direct Nocilla | A flux-weighted drifting half-range Maxwellian integrated in the normal direction. For normal incidence, averaging the tilted drift over a uniform azimuth gives the two tangential marginals. |
| Nocilla–Hurlbut–Sherman | The same half-range distribution, using parameters obtained by independently solving the prescribed momentum and energy moment constraints. |
| Schamberg | A fixed re-emission speed and a cosine-weighted cone per unit solid angle, conditioned on the gas-facing hemisphere. |

Theory gives wall stress as \(J m (\mathbf v_i-\langle\mathbf v_r\rangle)\), with incident flux \(J=n_\infty U\cos\theta\) and outgoing velocity set to zero for absorbed particles. Pressure is minus the normal component of stress. Shear is its tangential component. The analyzer independently reconstructs the same stress event by event and compares it to the production accumulator. It also checks particle counts, outward reflection, velocity moments, energy, and marginal CDFs at seven fixed theory quantiles for each continuous component. The stochastic criteria use five standard errors and a \(10^{-10}\) absolute numerical allowance in the units of each check. Flux and stress include the binary64 sequential summation bound \(\gamma_N\sum_i|x_i|\), where \(\gamma_N=Nu/(1-Nu)\) and \(u=2^{-53}\). The stress plots show 95% Monte Carlo intervals, which are often smaller than the markers.

### Reproduce

Run from an AMPS checkout installed with MPI, with NumPy, SciPy, and Matplotlib available. The nightly target builds the benchmark, runs the 36 cases, and checks them (see the routine nightly test below).

```sh
make test_flat-plate-scattering
```

The results are in `run_test_flat-plate-scattering`. The tested setup writes little-endian binary64 triples in m/s to `wall-events.f64`, ordered normal, tangential, transverse. All three values are NaN for an absorbed impact. `wall-summary.json` records wall stress, physical constants, the beam velocity, and hit-plane and flux diagnostics. `checks.csv` records each observed value, reference, standard error, and result. `force_comparison.csv` and `curve_data.csv` supply the figure data. In `curve_data.csv`, `velocity_density` rows give the probability density per unit of \(v/\sqrt{2k_BT_w/m}\), averaged over a bin 0.05 wide centred on `x`. `velocity_point_mass` rows give the location and probability of specular reflection, and `angle_cdf` rows give the cumulative distribution of the outgoing cosine. The analyzer writes three figures as 300 dpi PNG and vector EPS. `outgoing_velocity_density` shows the normal and tangential velocity densities at 45° incidence, with the AMPS histograms shaded under the theory lines and specular point masses as arrows. `wall_pressure_and_shear` shows the wall stress at the four angles, and `outgoing_angular_cdf` the outgoing-angle distributions.

### Campaign results

In the original single-rank paper campaign, all 27 cases and all 936 checks passed. The production mover processed 27 million impacts with one front-face hit per trial. The three adsorption cases removed all incident particles, and the remaining cases returned every particle to the gas. The largest hit-plane error was \(2.92\times10^{-16}\) m. The largest standardized statistical discrepancy was 3.38 standard errors for the Schamberg tangential CDF at its 90th percentile and 45° incidence. Across the matrix, the maximum absolute difference from theory was 0.298 Pa for pressure and 0.304 Pa for shear. These results verify the sampled boundary laws and wall momentum accounting for the prescribed beam.

The build used AMPS base revision `2e3968d4efe7ba9474aa933644abcecb2d0e5653` with the working-tree demonstrator, GCC 9.4.0, and Open MPI 4.0.3. The original MPI launch was blocked from opening local sockets by the sandbox. The run succeeded with local sockets enabled. Two deterministic stress checks initially exceeded a fixed roundoff allowance. Applying the binary64 summation bound to the Cartesian accumulator accounted for that discrepancy with the original samples. The scattering kernels were unchanged.

The campaign is under `test_output/srcOrbiter/plate-scattering-paper`. [Build manifest](../test_output/srcOrbiter/plate-scattering-paper/build.json) · [Case manifests](../test_output/srcOrbiter/plate-scattering-paper/cases.json) · [Verification](../test_output/srcOrbiter/plate-scattering-paper/verification.json) · [Checks](../test_output/srcOrbiter/plate-scattering-paper/checks.csv) · [Force comparison](../test_output/srcOrbiter/plate-scattering-paper/force_comparison.csv)

| Figure | PNG | Vector EPS |
| --- | --- | --- |
| Normal and tangential outgoing velocity CDFs at 45° | [PNG](../test_output/srcOrbiter/plate-scattering-paper/figures/outgoing_velocity_cdf.png) | [EPS](../test_output/srcOrbiter/plate-scattering-paper/figures/outgoing_velocity_cdf.eps) |
| Normal pressure and tangential shear at all three angles | [PNG](../test_output/srcOrbiter/plate-scattering-paper/figures/wall_pressure_and_shear.png) | [EPS](../test_output/srcOrbiter/plate-scattering-paper/figures/wall_pressure_and_shear.eps) |
| Outgoing angular CDFs for diffuse and Schamberg scattering | [PNG](../test_output/srcOrbiter/plate-scattering-paper/figures/outgoing_angular_cdf.png) | [EPS](../test_output/srcOrbiter/plate-scattering-paper/figures/outgoing_angular_cdf.eps) |


### Routine nightly test

The `flat-plate-scattering` entry in `MakefileTest/Table` runs in the `mesh-geometry` family on passion. One build uses [flat-plate-scattering.input](../input/test/flat-plate-scattering.input) and the 12-triangle [CEA plate](test/flat-plate/plate.mail). All 36 model and incidence combinations have explicit case names in [flat-plate-scattering.in](../input/test/flat-plate-scattering.in). The runtime reader installs `run.wall_angle_deg`, `run.wall_seed`, and `run.wall_samples` before the benchmark configures the beam. For example, `amps -i flat-plate-scattering.in -case maxwell-75` selects all settings for the 75° Maxwell case.

Each aperture point belongs to the MPI rank owning its launch block. The ranks share one million impacts per case. Rank \(r\) uses seed \(1+((s-1+r)\bmod\,\mathrm{INT\_MAX})\) for base seed \(s\). The wall force and flux are summed across ranks. Rank zero gathers event records in rank order and writes the combined files. The analytical reference is independent of this partition.

Run the full test and then inspect the standard nightly difference file.

```sh
make test_flat-plate-scattering
wc -c test_flat-plate-scattering.diff
```

Rundir moves the executable and copies the runtime input into `run_test_flat-plate-scattering`. It then creates one directory for each of the 36 case names listed in `Outs`. Run starts each case from its own directory, one case at a time.

```sh
cd run_test_flat-plate-scattering/maxwell-75
mpiexec -n 4 ../amps -i ../flat-plate-scattering.in -case maxwell-75
```

`TESTMPIRUN4` replaces `mpiexec -n 4`. Each case writes its output to `amps.log` and its exit status to `run.status`. A failed case does not stop the others. Run prints its status and the end of its log. The production drag sampling also writes a 116 MB projection map, `PT/plots/OrbiterProjectionArea.dat`, for each case. The benchmark does not use it, so Run removes it after each case. `FLATPLATEPYTHON` selects the Python interpreter with NumPy, SciPy, and Matplotlib. The Check section calls [plot_plate_scattering.py](tool/plot_plate_scattering.py). It checks the measured communicator size, per-rank impact counts, successful MPI exit, global sample count, base seed, and incidence for every case. A successful check generates all three PNG and EPS pairs under `run_test_flat-plate-scattering/figures` and leaves an empty nightly difference file. A failure produces a nonempty difference file and a nonzero check status.

The [frozen reference solutions](test/flat-plate/reference.csv) use the configured H₂O mass of 18 atomic mass units and the AMPS Boltzmann constant. The CSV gives the three wall stresses in Pa, first and second moments of velocity in wall thermal units, and seven component quantiles for each continuous distribution. Maxwell quantiles describe the diffuse branch, and a separate column gives its probability. Blank quantiles denote adsorption or a specular point mass. Generate the reference independently of AMPS output with the command below. Nightly Check reads the checked-in reference and compares the sampled statistics to it with the same statistical and roundoff criteria used for the live theory.

```sh
/usr/bin/python3 srcOrbiter/test/plate_scattering_reference.py input/test/flat-plate-scattering.in /tmp/flat-plate-reference.csv
cmp /tmp/flat-plate-reference.csv srcOrbiter/test/flat-plate/reference.csv
```


The single-rank control run with the new multi-case input reproduced all 27 original particle-event files byte for byte. It passed 936 live-theory and accounting checks plus 687 checks against frozen references. The reference CSV also regenerated byte for byte. Removing the rank exit statuses made the generated Check target fail with a nonempty difference file. A deliberate 1 Pa perturbation of the specular normal-incidence reference triggered the pressure check. [Single-rank control](../test_output/srcOrbiter/nightly-flat-plate-20261207/verification.json)

On 2026-12-07 the generated compile, rundir, run, and Check targets passed on passion with four MPI ranks per case. The verification run used `TESTCOMPILEJOBS=12` and `FLATPLATEJOBS=3` with the earlier Python launcher in an isolated checkout. All 27 cases and 1,623 checks passed, and the nightly difference file was empty. Every rank contributed in every case. The 27 million impacts included 3 million adsorptions. The largest differences from the theoretical pressure and shear were 0.1233 Pa and 0.1469 Pa, respectively. The largest standardized discrepancy was 2.68 standard errors for the quasi-specular CLL outgoing normal CDF at 75° incidence. The reference CSV SHA-256 was `b7f107857ce2758e8b6072d00a7170fd90921c6202da532f97731d676e6ada1b`. [Four-rank verification](../test_output/srcOrbiter/nightly-flat-plate-20261207-4r/verification.json) · [Build log](../test_output/srcOrbiter/nightly-flat-plate-20261207-4r/build.log) · [PNG and EPS figures](../test_output/srcOrbiter/nightly-flat-plate-20261207-4r/figures)

An independent cross-check recomputed every value in the reference CSV without the theory module. It used closed-form diffuse, specular, and Maxwell moments and quantiles, and direct quadrature of Lord's CLL normal kernel. For Nocilla it used the Cook and Hoffbauer closed forms for the moments and flux CDF. For Nocilla–Hurlbut–Sherman it solved for the drift independently and checked the three accommodation constraints. For Schamberg it used the beam-shape function for the untruncated beams at 0° and 45° and drew 10⁷ directions for each case. All 716 checks passed. The largest deterministic difference was \(8.4\times10^{-9}\) in cumulative probability, at the quasi-specular CLL normal quantiles. Stresses agreed to \(6\times10^{-15}\) relative, and the largest Monte Carlo discrepancy was 2.19 standard errors. [Cross-check](../test_output/srcOrbiter/nightly-flat-plate-20261207-direct/reference-crosscheck/summary.json)

Later on 2026-12-07 the Run section was changed to launch each case directly from its directory. The Python launcher `srcOrbiter/test/run_plate_scattering.py` was removed. Its case catalogue, `read_cases()`, which requires exactly the 27 cases in the runtime input, moved to `plate_scattering_reference.py`. The paper-campaign runner `studies/spacecraft_drag/plate_scattering/run.py` was also removed; the nightly target reproduces the benchmark. `make test_flat-plate-scattering TESTCOMPILEJOBS=12` passed in 7 minutes in an isolated snapshot of the working tree on passion, using the default `mpiexec -n 4`. All 27 cases exited with status 0, all 1,623 checks passed, and the nightly difference file was empty. Every event file and run summary was byte-identical to the four-rank verification above. Without the projection maps the run directory used 642 MB.

Negative controls on copies of the results confirmed that the Check fails for a nonzero exit status, a missing case, a 1% scaling of the diffuse tangential velocities at 45°, and a 1 Pa change in one frozen reference pressure. The 1% velocity error failed 14 checks, by up to 12.8 standard errors. These controls exposed an analyzer defect. When a failed check carried a NumPy boolean, `verification.json` could not be written, so the analyzer reported a serialization error instead of the failed checks. The analyzer now stores plain Python values. No check value or outcome changed. Repeated analyses of identical events can differ by up to \(1.5\times10^{-12}\) relative in the azimuth-harmonic means. NumPy's vectorized trigonometric functions are not bitwise reproducible on this machine, so compare check outcomes rather than `checks.csv` bytes. With one case's exit status set to 1, the generated Check target exited with status 2 and wrote a 271-byte difference file. [Run manifest](../test_output/srcOrbiter/nightly-flat-plate-20261207-direct/run_manifest.json) · [Verification](../test_output/srcOrbiter/nightly-flat-plate-20261207-direct/verification.json) · [Negative controls](../test_output/srcOrbiter/nightly-flat-plate-20261207-direct/negative-controls/negative_controls.log) · [PNG and EPS figures](../test_output/srcOrbiter/nightly-flat-plate-20261207-direct/figures)

Later on 2026-12-07 the velocity figure was changed from cumulative distributions to probability densities. Both components shared one horizontal axis, which the tangential component needs below zero, so the cumulative plot suggested negative normal velocities. The normal density is zero for negative values, as the `non_outgoing` checks require. The checks did not change. The [re-check](../test_output/srcOrbiter/nightly-flat-plate-20261207-direct/recheck-density-figure/README.txt) of the four-rank results above passed all 1,623 checks with the same values. In the 1,452 density bins with at least 20 expected particles, the largest difference between the AMPS histogram and the theory was 3.88 binomial standard errors. [Density figure PNG](../test_output/srcOrbiter/nightly-flat-plate-20261207-direct/recheck-density-figure/figures/outgoing_velocity_density.png) · [EPS](../test_output/srcOrbiter/nightly-flat-plate-20261207-direct/recheck-density-figure/figures/outgoing_velocity_density.eps)

Later on 2026-12-07 nine near-grazing cases, one per model at 85° incidence, were added. Each copies its model's 75° case with the angle set to 85° and the seed raised by 10, so every seed is \(1729+100\,i_\mathrm{model}+\theta\). The regenerated reference keeps the 27 earlier rows byte for byte. The independent cross-check passed all 953 checks for the 36 cases, including 237 on the new rows, where the largest deterministic difference was \(2.7\times10^{-11}\) and the largest Monte Carlo discrepancy 1.90 standard errors. `make test_flat-plate-scattering TESTCOMPILEJOBS=12` passed on passion in 5 min 52 s. All 36 cases exited with status 0, all 2,162 checks passed, and the nightly difference file was empty. The 27 earlier cases reproduced their event files and run summaries byte for byte. At 85° the largest standardized discrepancy was 3.28 standard errors, for the Nocilla–Hurlbut–Sherman mean tangential velocity against the frozen reference, and the largest differences from theory were 0.0125 Pa in pressure and 0.0527 Pa in shear. [Verification](../test_output/srcOrbiter/nightly-flat-plate-20261207-grazing/run/verification.json) · [Cross-check](../test_output/srcOrbiter/nightly-flat-plate-20261207-grazing/reference-crosscheck/summary.json) · [PNG and EPS figures](../test_output/srcOrbiter/nightly-flat-plate-20261207-grazing/run/figures)

## Run seed, per-species force sums and force record (WP1 changes 1a–1c)

These are the `srcOrbiter` interface changes accepted as decision D7 (`studies/spacecraft_drag/CAMPAIGN_PLAN.md`, WP1). They change no physics. Without the new key the outputs are those of the archived nightly references byte for byte.

- **1a, run seed (`run.seed`):** an optional key of the runtime input's `run` block (`OrbiterRuntimeInput.h`).
  - **Seeding:** MPI process \(r\) restarts its generator with \(1+((s-1+r)\bmod \mathrm{INT\_MAX})\) before the mesh is read or built.
  - **Recording:** `drag-coefficient-test.dat` gets `seed=` and the rule.
  - **Refused (input error, before the mesh):**
    - outside \([1,2^{31}-1]\);
    - in the plate-scattering build, whose seed is `run.wall_seed`;
    - in the hybrid MPI+OpenMP mode, where `rnd_seed()` would give an OpenMP thread of one process the stream of thread 0 of another.
  - **Default behaviour, unchanged:** without the key, every MPI process keeps the generator's built-in state, the same `mt19937(42)` stream on every process. The archived references were made that way. Study runs always set `run.seed`.
- **1b, per-species sums:** `SurfaceBoundaryCondition()` adds every hit both to the existing totals and to the sums of its species.
  - **Fields:** \(\sum dp_i\), \(\sum|dp_i|\), \(\sum dp_idp_j\), \(\sum (dp\cdot\hat U)^2\) and the hit rate, plus a 64-bit hit count.
  - **Reduction:** `PrintOutputFile()` reduces them over the threads and processes.
  - **Mixtures:** the drag-coefficient test now accepts any number of species. The nightly sphere check still requires one.
- **1c, force record:** at every output, process 0 writes `PT/plots/force.json` (the last sample, written atomically) and appends a line to `PT/plots/force-history.jsonl` (`ForceRecord.h`).
  - **Contents (SI, mesh axes, force on the body):**
    - the sample, seed, runtime input and case;
    - the wall model and wall temperature;
    - the inflow and the projected area;
    - per species and in total: hits, hit rate, momentum-rate sum and \(\sum|dp|\), force, covariance, standard deviations and drag;
    - in total also \(C_D\) and \(\sigma_{C_D}\).
  - **The standard deviations are compound-Poisson estimates.** They are exact when no molecule hits the body twice. For a concave body (GRACE-FO), replicate runs with different seeds give the model-free value.
  - **Nightly check:** `srcOrbiter/test/sphere_drag_check.py` checks the record against both text outputs, and the species sums against the total within the binary64 bound \(2\gamma_N\sum|x|\).

### Results (2026-12-07, base revision `f91eab0` plus the working-tree changes)

`make test_Sphere-drag-coefficient MPIRUN="mpirun -np 8" TESTCOMPILEJOBS=24` built and ran in 3 min 9 s.
- **Regression: byte-identical.** All 37 compared outputs match the archived references byte for byte: `test_Orbiter_Drag_Coefficient.dat`, `test_Orbiter.dat`, `drag-coefficient-test.dat` and the surface data of all nine cases, plus the diffuse volume data.
- **Check: PASS on the second attempt.** The first attempt of the Check step was an `ERROR` (infrastructure): the first `python3` on `PATH` was an unrelated virtual environment without NumPy. Rerun with `/usr/bin` first on `PATH`:
  - all nine drag coefficients pass within 4σ;
  - all nine force records agree with the text outputs;
  - the nightly difference file is empty.

The seed check (`studies/spacecraft_drag/verification/wp1_seed_check.py`, criteria fixed before the runs) **passed 20 of 20 criteria**. It used the same executable, the diffuse and specular cases, seeds 11, 12 and 13, and a repeat of seed 11.
- **Invalid seeds:** 0, 1.5, 2147483648 and −3 stop with the rule message before the projected area is computed.
- **Recording:** the seed is in both outputs, and absent without the key.
- **Repeatability:** the repeat is byte-identical in all four output files.
- **Distinct samples:** every run of a case has a different \(C_D\).
- **Consistency:** the three seeds and the unseeded nightly run agree within 2.75σ pairwise.
  - **Diffuse:** \(\chi^2=8.7\) for 3 degrees of freedom; \(C_D\) = 2.2485, 2.2411, 2.2331 and 2.2819 (nightly).
  - **Specular:** \(\chi^2=6.6\); \(C_D\) = 2.0482, 2.0660, 2.0492 and 2.0902.
  - **Limit:** 16.3, the 0.999 quantile.
- **Physics:** the nightly physics and force-record check passes for every seeded run.

[Seed check](../test_output/srcOrbiter/wp1-interfaces-20261207/seed-check/result.json) · [Byte-identity list](../test_output/srcOrbiter/wp1-interfaces-20261207/sphere-nightly/byte-identity.txt)

`make test_flat-plate-scattering TESTCOMPILEJOBS=24` rebuilt the plate test with the changes and ran it in 12 min 19 s. It **passed: 36 cases, 2162 checks, 0 failed**, and the nightly difference file is empty. All 72 wall-event and summary files (`wall-events.f64`, `wall-summary.json`) are byte-identical to those of the run before the changes. Only the executable's hash differs, as expected. [Plate byte identity](../test_output/srcOrbiter/wp1-interfaces-20261207/plate-nightly/byte-identity-vs-previous-run.txt)

The two-species check (`studies/spacecraft_drag/verification/wp1_species_sum_check.py`, criteria S1–S6 fixed before the runs) **passed 11 of 11 criteria**. It used the build `studies/spacecraft_drag/amps_input/wp1-two-species-sphere.conf` (N₂ and O, NRL masses) on 8 processes, with cases `diffuse` (no seed) and `diffuse-seed7`.
- **Force record:** the nightly force-record check passes. The species sums of hits are exact; the momentum, hit-rate and \((dp\cdot\hat U)^2\) sums are within 1 % of the binary64 bound.
- **Species:** about 33 000 hits each. The masses are bit-equal to NRL's expressions.
- **Drag:** the species drags add up to the total drag that `PrintOutputFile()` computes from its own accumulator: N₂ 1084.40 N + O 652.23 N = 1736.63 N, a difference of 2.7×10⁻¹² N against a bound of 2.6×10⁻⁸ N.
- **History:** `force-history.jsonl` has outputs 0, 1 and 2, and its last line equals `force.json`.
- **Seed:** the seed is recorded. \(C_D\) is 2.2269 without a seed and 2.2353 with seed 7, \(z=0.67\).

[Two-species check](../test_output/srcOrbiter/wp1-interfaces-20261207/two-species/check/result.json)

The first build of that file stopped with an `ERROR`: `'_H_ENA_V1_SPEC_' was not declared in this scope`. `ampsConfig.pl` defines a `_<NAME>_SPEC_` macro only for components of the included species file, and core sources (`src/models/charge_exchange`) use species that are not in the study. The study species file listed only NRL's seven species, so **every study build with it would have failed the same way**.
- **Fix:** `nrlmsis_species.py` now also copies, verbatim, the other 67 components of `input/species.input` and records that file's SHA-256.
- **Check:** its `check` now also requires every shared component exactly once, with its own mass token. It passed: 74 of 74 components present, and NRL's seven masses still bit-identical in Fortran, C++ and Python. A negative control without `H_ENA_V2` failed, as intended.
- **Earlier check result:** the first run of the extended check reported `FAIL` because of a defect in the check, now fixed: the coverage loop read the keys of the parse result instead of the component names. Its output is kept with a note.

[Species check](../test_output/srcOrbiter/nrlmsis21-gracefo-c-20261207/species/nrlmsis-species-check-20261207-v3/result.json)

**Commits:** the change is split into three patches, `1a-run-seed.patch`, `1b-per-species-sums.patch` and `1c-force-record.patch`. Applied in that order to `f91eab0`, they reproduce the working tree exactly. They are in `test_output/srcOrbiter/wp1-interfaces-20261207/`.

**Build tree after these runs:** `./amps` and `build/` are now the two-species build. The nightly tests configure and rebuild themselves, so they are unaffected.

## DRIA gas-surface interaction model (D1, WP1 change 1e)

**Implemented and verified on 2026-12-07: unit test, plate (V3) and sphere (V4) all PASS; the existing nightly cases are unchanged.** The law, its oracles and the verification plan are in the [definition note](../studies/spacecraft_drag/notes/DRIA_DEFINITION.md). The user chose the storm study's energy convention (convention A) and accepted D8's primary \(\alpha_E\) = 0.85 for all species.

The model `dria` (`_SURFACE__GAS_SURFACE_INTERACTION_MODEL__DRIA_` = 8 in `SurfaceDefinitions.dfn`) re-emits every impacting molecule diffusely from a Maxwellian at \(T_r=(1-\alpha_E)\,m|\mathbf v|^2/(3k_B)+\alpha_E T_w\), with \(\mathbf v\) the molecule's velocity in the wall frame. The re-emission is the existing diffuse kernel at \(T_r\), so \(\alpha_E\) = 1 is the model `diffuse` bit for bit, and \(\alpha_E\) = 0 needs no wall temperature. The code is `Surface::DRIA` in [Surface_particle_interaction.cpp](../src/models/surface/Surface_particle_interaction.cpp), with the dispatch, name, parameter checks and runtime input in `Surface.h`, `Surface.cpp` and `Surface_runtime_input.cpp`. The runtime key is `energy_accommodation`, per species, in `physics: gas_surface_interaction` ([INPUT_FILE.md](../src/INPUT_FILE.md)). An unset, NaN or out-of-range \(\alpha_E\) stops the run with a message naming the species. Report \((4\alpha_E-1)/3\) next to \(\alpha_E\): it is the energy accommodation the law actually realises when \(E_i\gg k_BT_w\) (0.80 at 0.85).

**Unit test.** `make test_unit_test_gas_surface_interaction TESTCOMPILEJOBS=24` passed: all 536 checks of the report, 228 of them for DRIA, and an empty difference file.
- **Moments:** three species × \(\alpha_E\) = 0, 0.5, 0.85, 1 × two incident speeds, against the closed-form beam ratio \(\sqrt{2k_BT_r/m}/|\mathbf v|=\sqrt{\tfrac23[1+\alpha_E(3k_BT_w/(m v^2)-1)]}\) (agreement to the last printed digit) and the diffuse moments at \(T_r\) (5 standard errors).
- **Identity:** \(\alpha_E\) = 1 re-emits the same 100,000 velocities as `diffuse` from the same random-number state, bitwise.
- **Inputs:** \(\alpha_E\) = 0 works without a wall temperature; 1.5, −0.1 and NaN are rejected; a valid runtime block installs; blocks without the wall temperature, without `energy_accommodation`, out of range or with another model's key are rejected with nothing installed.
- **Unset coefficient:** the new Run step `amps unset-dria` stops with "alpha_E of species H2O is not set", which the Check requires.
- **First attempt incomplete:** `Makefile.test` had been generated before the Table edit, so the first run compiled the new checks (all PASS) but neither ran nor checked `unset-dria`. `Makefile.test` was regenerated with `table_parser`, as `Config.pl -install` does; the only differences were the Table edits. The full rerun is the result. [Report](../test_output/srcOrbiter/dria-20261207/unit-test/gas-surface-interaction.report) · [Build and run log](../test_output/srcOrbiter/dria-20261207/unit-test/make.log) · [Attempt 1 and why it does not count](../test_output/srcOrbiter/dria-20261207/unit-test/attempt1-stale-Makefile.test/README.txt)

**Nightly plate test (V3).** Four cases `dria-00/45/75/85` were added to [flat-plate-scattering.in](../input/test/flat-plate-scattering.in), with \(\alpha_E\) = 0.85 and seeds \(1729+100\cdot9+\theta\) = 2629, 2674, 2704 and 2714. The theory kernel (`plate_scattering_theory.py`) is the diffuse kernel scaled by \(\sqrt{T_r/T_w}=\sqrt{(1-\alpha_E)\tfrac23|\mathbf v/a|^2+\alpha_E}\). The regenerated [reference](test/flat-plate/reference.csv) (SHA-256 `3a52687b…7daed5`) keeps the header and the 36 earlier rows byte for byte and adds four rows. The analyzer checks DRIA like every model, including the diffuse outgoing-cosine law, but does not draw it: a tenth panel would change the paper's 3 × 3 figures (`FIGURE_MODELS` in `plot_plate_scattering.py`). `make test_flat-plate-scattering TESTCOMPILEJOBS=24` passed in 9 min 9 s:
- all 40 cases exited with status 0, all 2,462 checks passed, and the difference file was empty;
- the 300 DRIA checks passed; the largest standardized discrepancy was 2.66 standard errors (outgoing normal velocity, 10 % quantile, 45°), and the largest differences from theory were 0.111 Pa in pressure (291.464 against 291.575 Pa at 45°, 2.36 standard errors) and 0.066 Pa in shear;
- the event files and run summaries of the 36 earlier cases (72 files) are byte-identical to the previous run; only the executable differs.
[Verification](../test_output/srcOrbiter/dria-20261207/plate-nightly/verification.json) · [Byte identity](../test_output/srcOrbiter/dria-20261207/plate-nightly/byte-identity-vs-previous-run.txt) · [Make log](../test_output/srcOrbiter/dria-20261207/plate-nightly/make.log)

**Nightly sphere test, unchanged cases.** `make test_Sphere-drag-coefficient TESTCOMPILEJOBS=24 MPIRUN="mpirun -np 8"` passed in 4 min 34 s with all 12 difference files empty; the nine drag coefficients are within 0.13–2.51 σ of the reference (limit 4). Of the 281 files in the nine case directories, 263 are byte-identical to the previous run; the other 18 are each case's `amps.log` and `PT/thread=0.log`, which print wall-clock times. The DRIA cases were added to the nightly test later the same day, at the user's request (next section). [Check report](../test_output/srcOrbiter/dria-20261207/sphere-nightly/sphere-drag-check.report) · [Byte identity](../test_output/srcOrbiter/dria-20261207/sphere-nightly/byte-identity.txt)

**Sphere (V4): PASS, 9 of 9 criteria.** The nightly sphere (8748 faces, H₂O at 3 km/s, 293 K, \(T_w\) = 300 K, speed ratio 5.77) with `dria` at \(\alpha_E\) = 0, 0.5, 0.85 and 1, seeds 4001–4004, run with the nightly executable on 8 ranks ([input](../studies/spacecraft_drag/verification/v4/sphere-dria.in)). `iterations = 800` makes the checked sample 800 iterations long, eight times the nightly one (about 266,000 hits per case). The criteria were fixed before the runs in [v4_sphere_dria_check.py](../studies/spacecraft_drag/verification/v4/v4_sphere_dria_check.py):
- **A, runs:** all four exited with status 0 and wrote their records.
- **B, drag coefficient:** the unchanged nightly checker, against its independent quadrature of the per-particle law over the incident Maxwellian (converged to \(10^{-14}\)): all four within 4σ, and \(\sigma\) below 2 % of \(C_D\).
- **C, every force component** (the plan's V4 row), against the exact panel sum over the faces of the convex mesh: all twelve within 4σ (largest 1.49σ). The panel sum reproduces the checker's drag to \(2\times10^{-15}\).

| \(\alpha_E\) | AMPS \(C_D\) | σ | Per-particle reference | Deviation | Closed form (\(T_r\) from \(U\)) | Deviation from it |
|---|---|---|---|---|---|---|
| 0 | 3.04129 | 0.00631 | 3.04901 | −1.22σ | 3.02025 | +3.33σ |
| 0.5 | 2.78126 | 0.00563 | 2.77372 | +1.34σ | 2.75362 | +4.91σ |
| 0.85 | 2.48272 | 0.00493 | 2.48637 | −0.74σ | 2.47594 | +1.37σ |
| 1 | 2.26469 | 0.00443 | 2.26387 | +0.18σ | 2.26387 | +0.18σ |

The per-particle law exceeds the Moe/Sentman closed form by 0.95, 0.73, 0.42 and 0 % of \(C_D\) here. The runs resolve this at \(\alpha_E\) ≤ 0.5, where the closed form is off by 3.3σ and 4.9σ; at 0.85 the 0.42 % is 1.4σ of one run, so this check does not by itself distinguish the two forms there. The closed-form comparison is reported, not a criterion. [Result](../test_output/srcOrbiter/dria-20261207/v4-sphere/check/result.json) · [Checker report](../test_output/srcOrbiter/dria-20261207/v4-sphere/check/sphere-drag-check.report) · [Run manifest](../test_output/srcOrbiter/dria-20261207/v4-sphere/check/run_manifest.json)

The source of all DRIA runs is `f91eab0` plus the uncommitted working tree, whose patch is kept with the V4 runs ([working-tree.patch](../test_output/srcOrbiter/dria-20261207/v4-sphere/runs/working-tree.patch)); nothing is committed.

## Nightly tests added on 2026-12-07 (DRIA, run seed, two species)

At the user's request the checks of this day that had been run only by hand became nightly tests in `MakefileTest/Table`:
- **`Sphere-drag-coefficient`, extended** ([input](../input/test/sphere-drag-coefficient.in); `Time` 12 → 16):
  - **DRIA cases** `dria-000`, `dria-085`, `dria-100` (\(\alpha_E\) = 0, 0.85, 1): the physics check of every case (4σ against the checker's quadrature of the per-particle law) and regression against new references.
  - **DRIA identity (Check part 5):** `dria-100` must reproduce the case `diffuse` exactly. Neither sets a seed, and \(\alpha_E\) = 1 draws the same random numbers, so `test_Orbiter_Drag_Coefficient.dat`, `test_Orbiter.dat` and the surface data are byte-identical, and `drag-coefficient-test.dat` differs only in its case, model and parameter lines. Checked by hand first: an unseeded \(\alpha_E\) = 1 run gave the diffuse hits, \(C_D\) and σ to the last digit.
  - **Run seed (Check part 4):** the case `diffuse-seed11` (`run.seed = 11`) runs twice, the second time in `diffuse-seed11-repeat` with the same `-case`. The two runs must be byte-identical in six files (the three drag outputs, the surface data, `force.json`, `force-history.jsonl`), `force.json` must name run seed 11, and its \(C_D\) must differ from the unseeded case's. It has no regression references; the physics check covers it.
- **`Sphere-drag-two-species`, new** (`Time` 6): the sphere build with N₂ and O ([conf](../input/test/sphere-drag-two-species.conf), [input](../input/test/sphere-drag-two-species.in)), cases `diffuse` and `diffuse-seed7`, checked by the new [species_sum_check.py](test/species_sum_check.py). That is the nightly form of the WP1 study check, with its criteria S1–S6; species, densities and seeds are read from the input, and masses from the species file. The species file is [input/test/nrlmsis-species.input](../input/test/nrlmsis-species.input), a byte-identical copy (SHA-256 `11b02ae1…5f03e`) of the file `studies/spacecraft_drag/amps_input/nrlmsis_species.py` generates, included by a path relative to the AMPS root. A negative control with the AMPS default species file (masses written with `_AMU_`) fails S3, as it must.
- **New references** (SWMF_data, uncommitted, for the user to commit): `PT/AMPS/data/output/test_DragCoefficient/Sphere/dria-000`, `dria-085`, `dria-100`, four files each (`.ref_np8`, the surface data gzipped), made from run 1 after its physics check had passed (+1.35, +1.43 and +1.43σ). Hashes: [sha256.txt](../test_output/srcOrbiter/nightly-additions-20261207/dria-references/sha256.txt). The nine existing references were not changed: the existing cases still reproduce them exactly.

**Results.** `make test_Sphere-drag-coefficient TESTCOMPILEJOBS=24 MPIRUN="mpirun -np 8"` and `make test_Sphere-drag-two-species` (same options):

| Run | Result |
|---|---|
| Sphere, run 1 (no DRIA references yet) | **ERROR of the new Check, kept:** physics PASS for all 13 cases; DRIA identity empty; DRIA regression "reference missing" (expected); the seed check reported the run seed as missing because its grep required `"run_seed": 11,` while `force.json` is compact JSON (`"run_seed":11,`). The record did name seed 11, and the repeat was byte-identical. Pattern changed to `'"run_seed": *11,'` (checked to match the record and reject seed 12). [README](../test_output/srcOrbiter/nightly-additions-20261207/sphere-run1-no-dria-references/README.txt) |
| Sphere, run 2 (from scratch, with the references) | **PASS:** all 18 difference files empty, 4 min 39 s. [Check report](../test_output/srcOrbiter/nightly-additions-20261207/sphere-run2/sphere-drag-check.report) |
| Two species, run 1 | **PASS:** 13 of 13 criteria, empty difference file, 2 min 1 s. The results equal the WP1 study run exactly (hits 33,944 and 33,205; the two \(C_D\) 0.67 combined σ apart). [Report](../test_output/srcOrbiter/nightly-additions-20261207/two-species-run1/species-sum-check.report) |
| Negative controls on the sphere Check | One changed byte in the repeat's `force-history.jsonl` is reported by the seed check; a 10⁻⁹ change of `dria-100`'s \(C_D\) is reported by the identity check and by the regression. With the files restored the Check is empty again. [Logs](../test_output/srcOrbiter/nightly-additions-20261207/negative-controls/) |

`Makefile.test` was regenerated from the Table with `table_parser` (as `Config.pl -install` does); its differences from the previous file are the Table edits only.

## GRACE-FO pilot: first AMPS runs on the GRACE-FO mesh (2026-12-07, development)

The pilot of `CAMPAIGN_PLAN.md` section 7, run at the user's request. Design and results: [pilot README](../studies/spacecraft_drag/pilot/README.md). **Development runs: they pass no gate and are not scored against flight data.**

**Setup:**
- **Build:** [gracefo-pilot.conf](../studies/spacecraft_drag/pilot/gracefo-pilot.conf) is the two-species nightly configuration with the seven NRLMSIS species and the handbook mesh (unscaled, panel ids kept). Executable SHA-256 `37baed19…a07a`.
- **Conditions:** [pilot_conditions.py](../studies/spacecraft_drag/pilot/pilot_conditions.py) picks two epochs of GRACE-FO C by rules fixed before any AMPS output: the median-ρ₇ epoch of the quiet calibration arc (2024-05-10 05:18:39 UTC) and the ρ₇ maximum of the common interval (2024-05-11 09:14:53 UTC).
  - Storm-mode NRLMSIS 2.1 densities and temperature.
  - GNV1B Earth-fixed speed, 7.608 and 7.641 km/s, for a corotating atmosphere.
  - DRIA with \(\alpha_E\) = 0.85 and a 300 K wall.
- **Flow direction:** F1 is not done, so each epoch runs with the flow along −X and along +X. The mesh surface is mirror-symmetric in x, so the two are replicates.
- **Runs:** 8 MPI ranks, seeds 1001–1004, 1575 iterations, with the result taken from the last 800 iterations.

**Check** ([pilot_check.py](../studies/spacecraft_drag/pilot/pilot_check.py), criteria fixed before the production runs finished): **18 PASS, 0 FAIL, 0 SKIPPED.**
- **P1:** the run and the force record (the nightly checker's S1–S6 seed part).
- **P2:** AMPS read the same 204 nodes and 404 triangles as the mesh check's independent reader.
- **P3:** AMPS's projected area is 0.947269 m², +0.110 % above the exact silhouette (0.946226 m²) and inside the derived pixel bound of 0.0092 m².
- **P4:** steady state, the last two samples within 2.6σ.
- **P5:** the mirror replicates agree within 1.3σ in every force component.

| Case | \(C_D\) (AMPS) | \(C_D\) (panel sum, same area) | AMPS − panel |
|---|---|---|---|
| quiet-front | 3.9071 ± 0.0069 | 3.9282 | −0.54 % (−3.1σ) |
| quiet-rear | 3.9079 ± 0.0069 | 3.9282 | −0.52 % (−2.9σ) |
| storm-front | 4.0011 ± 0.0067 | 4.0235 | −0.56 % (−3.3σ) |
| storm-rear | 4.0135 ± 0.0068 | 4.0235 | −0.25 % (−1.5σ) |

**AMPS is 0.46 ± 0.09 % below the panel sum on the same mesh** (weighted mean, 5.4σ; the four runs agree, χ² = 2.2 for 3 degrees of freedom).
- **Panel sum:** no shadowing and no multiple reflections, with the checker's per-particle DRIA kernel. It is reported, not a criterion.
- **Cause not established:** the non-convex shape (V10: the side arrays shield the inner faces and body sides from part of the thermal flux), or an AMPS bias at the 0.5 % level. No flat-faced convex body has been compared with its panel sum at this precision; the sphere tests reach σ ≈ 0.6 %. V2, the slab against the exact panel sum at the same precision, separates the two.

**Cost:** 1,880–1,980 hits per core-second.
- **Conditions of the measurement:** a shared machine at load 14–21 on 36 cores, `DebuggerMode=on`, and about 70 s per run to build the mesh.
- **Per table entry:** σ = 0.1 % for one species needs about 1.05–1.12×10⁶ hits, about 0.15–0.16 core-hours.
- **Whole table:** the plan's 1,100 DRIA entries need about 165–180 core-hours. This assumes single-species runs have the mixture's hit rate, which is not measured.

**Errors on the way, kept:**
- the first smoke run named the species `He`/`Ar`, while the executable's symbols are `HE`/`AR`;
- the first check run stopped writing `result.json` on a numpy boolean;
- the first form of the mirror test compared triangles instead of the surface (reflection flips the side-quad diagonals), and its first geometric form missed the area scale of the 2-D projection on slanted planes. Both were fixed before any production result was read, and two broken meshes now serve as built-in negative controls.

**Checker fix:** `srcOrbiter/test/species_sum_check.py`'s `species_masses()` matched names case-sensitively, so `HE`/`AR` found no mass. It now matches as `ampsConfig.pl` does (upper case) and keys the result by the names asked for. The nightly two-species check still passes on its existing runs, and the negative control (`input/species.input`) still fails S3.

**Figures (2026-12-08):** [plot_pilot.py](../studies/spacecraft_drag/pilot/plot_pilot.py) draws six figures of the checked runs:
- the projected-area map against the exact silhouette;
- ρ/ρ∞ around the body (up to 5.7 at the ram cap, below 10⁻² in the wake);
- the C_D history;
- AMPS against the panel sum, in total and per species;
- the drag traction on the unrolled side surface;
- where the difference lies.

Three checks guard the reading of the AMPS files. All passed:
- **C1:** the force rebuilt from the surface-data file equals the force record within 6×10⁻⁸;
- **C2:** the area of the projection map equals the recorded area within 3×10⁻⁶;
- **C3:** the face-by-face panel sum equals the check's within 2×10⁻¹⁵.

Since C1 is exact, the AMPS − panel difference splits exactly among the nodes. In all four runs about half of it lies on the **nadir plate**, the face in the 56 mm trough between the lower-corner rails: −0.18 to −0.28 % of the drag. The ram cap shows −0.18 to +0.08 %, and every other face is within ±0.05 %. The light species (H, He) show the largest deficit. This fits shielding in the trough, which the panel sum ignores, but does not exclude an AMPS bias on faces parallel to the flow; V2 still separates the two.

Trap found while drawing, kept on record: the mesh surface is mirror-symmetric, but its triangulation is not. AMPS's node values of a run and of its mirror run therefore average different faces, and must not be subtracted node by node. That gives up to 1 % of the drag at the cap rims, which is an artifact. The figures compare each run with the panel sum in its own triangulation. [Figures README](../test_output/srcOrbiter/gracefo-pilot-20261207/figures/README.md)

**Flow figures (2026-12-08):** [plot_flow.py](../studies/spacecraft_drag/pilot/plot_flow.py) draws the volume output of the four runs (`pic.<SPECIES>.s=k.out=5.dat`). It shows:
- the density and the mass-averaged velocity in the planes Z = 0 and Y = 0;
- every species along the axis;
- every species in the plane Y = 0.

Two reading checks passed:
- **R1, species identity and units:** n_s/n_s,∞ on the upstream edge, beside the body, is 1.12–1.18;
- **R2, velocity sign:** the velocity there points along the stream.

What the figures show:
- **Upstream face:** the gas piles up to 5.6–5.75 ρ∞, and the along-flow velocity falls nearly to zero at the face.
- **Wake:** it refills in the order of the speed ratio. 1.56 m behind the body, H is at 0.68–0.74 n∞ and Ar at 0.004–0.009.
- **Noise:** from two independent samples, 1.6–2.2 % per node for every species, and 2.7–3.3 % in the wake. Each species has a similar number of model particles.

Limits for later runs:
- **Re-emitted gas cut off:** the domain ends 1.56 m ahead of the upstream face, and gas re-emitted there still leaves through that boundary. That doesn't affect the drag without collisions; a larger domain would matter if collisions were on.
- **Trough not resolved:** the 56 mm nadir trough is less than two bricks deep, so the volume output cannot show the shielding suggested by the surface split.
- **Temperature not drawn:** where the incoming and re-emitted streams cross, the temperature columns give the velocity spread of two beams, not a gas temperature.

[Flow figures README](../test_output/srcOrbiter/gracefo-pilot-20261207/flow-figures/README.md)

**VisIt script (2026-12-08):** [visit_slices.py](../studies/spacecraft_drag/visit/visit_slices.py) draws X/Y/Z cuts of the AMPS volume output in VisIt 3.3.3. The colour is the log number density of one species, or of all species summed with `conn_cmfe`, and the body is drawn in a 3-D view you can rotate. It runs in the GUI, or without a window to write PNG files.
- **Tested without a window** on the pilot runs. The all-species sum matches numpy to 7 digits.
- **Not tested:** the GUI steps, because this session has no display.
- **Reader:** VisIt needs the Tecplot reader named for `.dat` files.
- **Colour range:** set from n∞ in `force.json`, not from the data, because one cut cell on the port slanted array reads up to 34.5 n∞ with no particles (quiet-front, O).

[Instructions](../studies/spacecraft_drag/visit/README.md) · [Examples](../test_output/srcOrbiter/gracefo-pilot-20261207/visit-examples/README.md)

[Results](../test_output/srcOrbiter/gracefo-pilot-20261207/README.md) · [Check report](../test_output/srcOrbiter/gracefo-pilot-20261207/check/report.txt)

**Build tree:** `./amps` and `build/` are now the pilot build. The nightly tests configure and rebuild themselves.

## GRACE-FO drag study: inputs prepared for the AMPS runs

The study plan is [CAMPAIGN_PLAN.md](../studies/spacecraft_drag/CAMPAIGN_PLAN.md). The first GRACE-FO drag computations in AMPS are the development runs of the pilot (2026-12-07, next section); nothing has been scored against flight data. Several things had to come first:
- the GRACE-FO surface mesh, now built (below), with two decisions open; AMPS reads it (pilot, P2);
- the WP1 interface changes, done and verified (section above);
- a DRIA implementation, after its definition note (decision D1). The energy convention is decided: the storm study's convention A, \(\tfrac32kT_r=(1-\alpha_E)\tfrac12m|\mathbf v_i|^2+\alpha_E\tfrac32kT_w\) per particle (user, 2026-12-07).

This section covers the inputs those runs will use. The user accepted decisions N1–N11 on 2026-12-07. None of the results below validates AMPS.

On 2026-12-07 the user also accepted the campaign decisions D1–D8. Three of them change what `srcOrbiter` will gain:
- **D1:** a per-particle DRIA law (Moe/Sentman energy rule, cosine re-emission) in `src/models/surface`, implemented after a definition note.
- **D7:** a run seed, per-species force accumulators and a JSON force record (1a–1c). Default outputs stay byte-identical.
- **D4:** a GRACE-FO mesh built from the JPL Level-1 handbook. No Airbus CAD will be available.

At the first stage every atmosphere run is our own (D5), so GITM is run here, with no outside requests. TIE-GCM is `SKIPPED` at the first stage (user, 2026-12-07). The published TIE-GCM file enters only the reproduction of the storm study (F6), not any claim.

### Atmosphere along the track (NRLMSIS 2.1): READY

`studies/spacecraft_drag/flight/nrlmsis_track.py` evaluates NRL's NRLMSIS 2.1 source, built in double precision in `/data/vtenishe/nrlmsis`. It runs at all 864,000 GNV1B epochs of GRACE-FO C (1 Hz, 7–16 May 2024), in storm mode (the baseline) and daily mode. The drivers come from the GFZ index file.

The checks passed:
- GPS-to-UTC conversion by two independent routes;
- WGS84 geodesy, against an independent iteration;
- the exact echo of every input;
- the identity \(\rho=\sum_s m_s n_s\), with NRL's masses.

Decision N3 added an independent check of the driver mapping:
- **Oracle:** pymsis `get_f107_ap` (its index code only), fed with CelesTrak's `SW-All.csv`, archived and hashed.
- **Result:** at every epoch, f107 and the seven ap elements are identical, and f107a agrees within CelesTrak's 0.05 sfu rounding.

With that check, the plan's READY rule for the atmosphere is met. [Campaign README](../test_output/srcOrbiter/nrlmsis21-gracefo-c-20261207/README.md) · [Driver check](../test_output/srcOrbiter/nrlmsis21-gracefo-c-20261207/atmosphere/driver-check-20261207/result.json)

Decision N4 examined the daily F10.7 value. GFZ publishes it with no flare flag.
- **Source:** the value is DRAO's 20 UT measurement on every day used, and DRAO's table has no flag column, so no value is corrected.
- **Spread:** the same day's 17 and 23 UT measurements differ from the 20 UT value by up to 19%.
- **Effect:** using the previous day's 17 or 23 UT measurement instead would change \(\rho\) by up to 24% (median 2.8%). This is a sizing number for the driver term of the uncertainty budget. [F10.7 check](../test_output/srcOrbiter/nrlmsis21-gracefo-c-20261207/atmosphere/f107-flare-check-20261207/result.json)

### Species masses in study builds

`srcOrbiter` takes molecular masses from the build, not from the run:
- **Build step:** `ampsConfig.pl` copies each `mass=` expression of the species block included by the compile-time input into `PIC::MolecularData::MolMass[]` (`build/pic/pic_mol.cpp`).
- **Parsing:** the expression is upper-cased and cut at the first blank.
- **Run time:** the runtime `.in` file cannot change a mass.

The mass enters three places:
- the free-stream injection;
- the wall re-emission speeds;
- the momentum and energy rates of `SurfaceBoundaryCondition`, and the mass density that normalizes \(C_D\).

Decision N7 gives study builds NRLMSIS's masses, so the inflow matches NRLMSIS \(\rho\) exactly. `studies/spacecraft_drag/amps_input/nrlmsis_species.py` generates [nrlmsis-species.input](../studies/spacecraft_drag/amps_input/nrlmsis-species.input) from NRL's `msis_constants.F90`, read from the hash-verified tarball. Its check passed for N2, O2, O, He, H, Ar and N:
- the file regenerates byte for byte;
- AMPS's parsing keeps every expression whole;
- three bit patterns are identical: NRL's `specmass` (gfortran, `-DDBLE`), the expression compiled with AMPS's C++ rule (`mpicxx -O3 -std=c++17`), and Python binary64.

A negative control with one blank inside an expression failed, as intended. [Species check](../test_output/srcOrbiter/nrlmsis21-gracefo-c-20261207/species/nrlmsis-species-check-20261207/result.json)

**The first build with the file failed (2026-12-07).**
- **Cause:** it listed only NRL's seven species, so `ampsConfig.pl` left undefined the `_<NAME>_SPEC_` macros that core sources use, e.g. `_H_ENA_V1_SPEC_`.
- **Fix:** the generator now also copies, verbatim, the other 67 components of `input/species.input`.
- **Re-check:** the extended check passed. [Species check v3](../test_output/srcOrbiter/nrlmsis21-gracefo-c-20261207/species/nrlmsis-species-check-20261207-v3/result.json)
- Details are in the WP1 section above.

How a study build uses the file:
- its compile-time input replaces `#include species.input` with `#include <absolute path>/nrlmsis-species.input`;
- the generated `build/` directory must then be removed, because make tracks only the top-level input file.

The shared `input/species.input` and the nightly tests are unchanged. The flat-plate reference assumes 18 u for H₂O.

### Winds

The baseline atmosphere corotates with the Earth. Decision N8 measured the observed crosswind first, from ESA TOLEOS WND1ACC (TU Delft, GRACE-FO C, 7–15 May, 10 s):
- **Coverage:** 77,760 samples, all flagged nominal and all matched exactly to GNV1B epochs.
- **Crosswind speed:** median 67 m/s, 99th percentile 669 m/s, maximum 1,078 m/s.
- **Flow direction:** turned by a median 0.50° and at most 8.1°.
- **Dynamic pressure:** changed by up to 2.0%.
- **Frame:** a test on low-latitude samples shows the winds are relative to the corotating atmosphere.
- **Caveat:** TOLEOS winds pass through TU Delft's own aerodynamic model, so they size the effect and are not an independent truth.

On storm days the effect is far above the 0.1% table precision, so the HWM14 sensitivity is warranted. [Crosswind size](../test_output/srcOrbiter/nrlmsis21-gracefo-c-20261207/winds/toleos-crosswind-size-20261207/result.json)

HWM14 was acquired from NRL's public directory, which CCMC links as the model's repository. It contains the Drob et al. (2015) supplement: code, data files and NRL's reference test outputs. It is installed in `/data/vtenishe/hwm14` (version HWM14.123114, gfortran 9.4.0 with NRL's default-flag route). Its check program reproduces NRL's `Check/gfortran.txt` byte for byte: 740 wind values, all coordinates and all header numbers. [HWM14 README](/data/vtenishe/hwm14/README.md)

The install found three points the wind sensitivity must respect:
- **Call order:** call only `hwm14`. A direct `dwm07` call at a new latitude makes the next `hwm14` call return the previous latitude's quiet winds, because the two share a latitude cache.
- **Altitude:** the distribution does not state which altitude it expects, so this stays open.
- **Missing data:** a missing data file ends the program with exit status 0.

### GRACE-FO mesh from the JPL handbook (WP4, D4): built; check FAIL against Table 5

`studies/spacecraft_drag/geometry/gracefo_handbook.bdf` (and `.mail`) is a closed, outward-oriented mesh of 404 triangles.
- **Frame and units:** SF = SRF axes, in metres, so the SCA1B quaternions apply directly.
- **Panels:** the CTRIA3 property ids are the Table 5 panel ids. To keep them in AMPS, omit `faceat=`; `SurfaceMeshScalingFactor=1.0`.
- **Source:** built from the labelled dimensions of the handbook's Figures 2–3.

The check (`check_gracefo_mesh.py`) gives **20 PASS, 3 FAIL, 1 SKIPPED**.
- **Passes:**
  - topology;
  - format, with both readers giving the same mesh;
  - all normals;
  - front/rear (−0.94 %), inner faces and zenith.
- **Fails:**
  - the outer solar arrays: −6.86 %, both sides;
  - the nadir face: −4.85 %.
- **Skipped:** the boom, which the handbook does not dimension.

The failures come from the handbook, not the mesh: Table 5 does not close (\(\sum A n_z=+0.141\) m², checked independently).
- **Outer arrays:** Table 5's width is 1.0106 m, but the drawn 50° array is 0.9412 m wide.
- **Nadir:** Table 5 gives the full footprint. The mesh's projected area along \(z\) matches it within 0.016 %.

No criterion was changed. Two decisions are with the user (`CAMPAIGN_PLAN.md`, D4 update): the step-2 criterion and the boom. AMPS reads the mesh as the independent reader does (pilot, below). [Mesh check](../test_output/srcOrbiter/gracefo-mesh-20261207/result.json)

### Gas-surface interaction sources (D1, D8)

Eleven open papers and documents are archived (`acquire.py --window gsi-literature`) under `/data/vtenishe/grace/raw/documentation/gas-surface-interaction`:
- Mehta et al. 2023;
- March et al. 2021 and March's thesis;
- Siemes et al. 2023;
- Goodman's NASA CR-933;
- the TOLEOS documents;
- others.

Findings:
- **TU Delft's \(\alpha_E\) is convention A.** March et al. 2021 set \(T_{k,r}=T_{k,i}(1-\alpha_E)+\alpha_ET_w\) with \(T_{k,i}=mv^2/(3k_B)\). Their 0.82–0.93 values, and TOLEOS's 0.85 for GRACE-FO, are convention-A values. The storm study also uses A.
- **The Langmuir constants are confirmed only second-hand.** 1.44×10⁶ (DRIA) and 2.89×10⁶ (CLL) come from Mehta et al. 2023, which cites Walker et al. 2014.
- **Primary papers not read:** Sentman, Moe & Moe, Sutton, Walker, Pilinski and Goodman–Wachman are paywalled.
- **TU Delft aerodynamic tables not archived:** the GRACE-FO table was made from Airbus CAD, but thermosphere.tudelft.nl timed out on every attempt.
  - **Recheck, 16:40 on 2026-12-07:** all three hostnames of the TOLEOS pages (thermosphere.tudelft.nl at 131.180.122.209; euclid.lr.tudelft.nl and orbits.tudelft.nl at 131.180.122.135) time out from passion over HTTPS, HTTP and FTP, while repository.tudelft.nl answers in 2 s. The data server is down or not reachable from this network.
  - **No mirror found:** a search found no copy on Zenodo, 4TU.ResearchData or elsewhere; the TOLEOS pages point only to the TU Delft FTP server (anonymous FTP; GRACE and GRACE-FO tables in `version_02`). A download from another network is the open option; the files then go to `/data/vtenishe/grace/raw/aerodynamics-tudelft/`.
  - **No substitute for the DSMC tables as a criterion.** The GOCE benchmark (WP3) stays SKIPPED until its table is archived.
- **The TU Graz GROOPS panel model is an independent GRACE-FO geometry** (`/data/vtenishe/grace/raw/aerodynamics-geometry/gracefo1_satelliteModel.xml`, schema 20200123): 18 panels, total area 16.47 m², mass 601.6 kg. It is not a copy of handbook Table 5 (9 panels): the panel areas summed per normal direction differ (front 0.939 against 0.955 m², each outer array 2.994 against 3.155 m², nadir +z 5.143 against 6.071 m², each inner array 0.449 against 0.228 m²; zenith 2.170 against 2.167 m²), it has two panels at normals (0, ±0.643, 0.766) that Table 5 lacks, and it closes to \(\sum A\mathbf n\) = (0, 0, +0.002) m² where Table 5 leaves +0.141 m². Its source is not documented in the file, so it can be a labelled second geometry for panel sums, not a reference.
  - GROOPS's own drag model (`miscAccelerationsAtmosphericDrag.h`) is the Sentman/Moe closed form in convention A with \(\alpha\) = 0.9, \(T_w\) = 273 K and \(M\) = 15.5 g/mol fixed in the code, and no shadowing; it is not our D8 setup, so a panel sum on this geometry is to be computed by the study's own code.

### Orbit, calibration and driver data (D3, D5)

Archived 2026-12-07 with SHA-256 manifests (study README, "Orbit, calibration and GITM inputs"):
- the GROOPS release and its data files (including the CERES climatologies);
- GFZ AOD1B RL07;
- TU Graz GRACE-FO C products for 6–17 May 2024;
- OMNI HRO, Kyoto Dst/SYM/AE, and FISM2.

**GROOPS 2025-11-15 is built and smoke-tested: 9 PASS, 1 SKIPPED** (GROOPS ships no self-test).
- **Location and build:** `/data/vtenishe/groops/build/groops/groops`, SHA-256 `161dfd11…0dfe`; gcc/gfortran 9.4.0, Release.
- **ERFA:** GROOPS does not bundle it, so it was built from the pyerfa 2.0.1.5 sdist. That sdist is now archived through `acquire.py --window groops`, with PyPI's SHA-256.

| Check | Comparison | Criterion | Result |
|---|---|---|---|
| Earth rotation | 20C04 EOP vs pyerfa IAU 2006/2000A with the IERS 2010 sub-daily models | < 1e-9 rad | ≤ 1.4e-11 rad |
| EOP components | the same reference | — | ≤ 2e-20 rad; UT1−UTC 9.6e-12 s |
| Sun and Moon, same DE432 kernel | GROOPS's time convention | < 1 m | 5.8 mm and 0.19 mm |
| Sun and Moon, strict TDB | DE432 / DE440 | < 1 km | 41.5 m / 221 m |

Things to know about this build:
- **Time argument:** GROOPS uses TT where JPL's ephemeris argument is TDB. The effect is negligible for drag.
- **Precession-nutation:** not independently tested, because both sides call the same ERFA.
- **Not tested yet:** force models, orbit fitting and the GRACE-FO converters.
- **Leap seconds:** hard-coded up to 2017-01-01, which is correct for 2024.

The first run had one FAIL, in the agent's own reference code (Fortran single-precision literals), before any GROOPS comparison was evaluated. It is preserved; the criterion was not changed. [GROOPS README](/data/vtenishe/groops/README.md) · [Result](/data/vtenishe/groops/verification/20261207/result.json)

### Second atmosphere (GITM)

The installed GITM `main` fails its own reference test, because the Electrodynamics library has changed since the references were made. Decision N11 runs the `develop` branch's own test suite in a separate tree (`/data/vtenishe/gitm/diagnostics/develop-EDlatest`).

The suite took three attempts:
1. **ERROR:** all 13 model runs completed, but the comparison script could not run, because the system Python lacks NumPy. That is a test-infrastructure ERROR, not a FAIL.
2. **ERROR:** with a NumPy-capable interpreter, 12 of 13 tests passed. The restart test could not find the restart files that test 000 writes, because each test was launched separately.
3. **PASS:** the whole suite in one invocation passed all 13 tests against `develop`'s references: GITM `develop` `2f70c33` with Electrodynamics `3edb662`.

This is a regression check of the build, not a validation of GITM. `develop` still initializes `UseMsis21` to false, so the study's GITM runs must set `#MSIS21 T` explicitly. No GITM product is used until the D5 run design is decided. [GITM README](/data/vtenishe/gitm/README.md)

**Driver audit (2026-12-07): recommendations made, decisions open.** The OMNI HRO and Kyoto AE files, GITM's IMF and AE readers and its high-latitude models were audited without running GITM (`/data/vtenishe/gitm/diagnostics/drivers-20261207/`, reproduced by `scripts/run_all.sh`). The recommendations, with their evidence, are in the [plan, D5](../studies/spacecraft_drag/CAMPAIGN_PLAN.md):
- **OMNI version:** the Level-3 "modified" product. The standard product lacks both IMF and plasma for 562 of the 600 minutes from 9 May 22:00 to 10 May 08:00 UT, the modified product for 19 (recounted independently from the archived files).
- **Gaps:** IMF and plasma filled linearly and separately by a committed converter, with a per-minute flag file; GITM's reader would otherwise drop valid IMF in every plasma-only gap. GITM's ±40 nT IMF clip changes the main-phase coupling more than any gap rule and is kept and declared.
- **High-latitude forcing:** `fta` with `weimer05`, and hemispheric power from Kyoto AE (`#SME_INDICES`, `doUseAeForHp`). No observed hemispheric power exists for May 2024, and GITM converts HP into the Ap of its MSIS lower boundary.
