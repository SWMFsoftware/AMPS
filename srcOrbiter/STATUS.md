# srcOrbiter development status

The [Orbiter manual](MANUAL.md) covers build configuration, runtime cases,
geometry, gas and wall boundary conditions, material assignment, force and
projected-area calculations, diagnostics and flight comparisons. On 22 December
2026 I checked the documented commands against the archived linked GOCE build.
The four-rank preflight found four case–wall selections with 16 distinct
rank seeds. The three-rank material example loaded 150 faces per material
and completed with `Cd = 2.806755858`. The force-reading example independently
reproduced `drag_N` and `Cd` from native material-control and epoch-042 records.
The facet plotting command regenerated both map and incidence figure pairs
and their CSV tables from existing facet output.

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
- **`Sphere-drag-two-species`, new** (`Time` 6): the sphere build with N₂ and O ([conf](../input/test/sphere-drag-two-species.conf), [input](../input/test/sphere-drag-two-species.in)), cases `diffuse` and `diffuse-seed7`, checked by the new [species_sum_check.py](test/species_sum_check.py). That is the nightly form of the WP1 study check, with its criteria S1–S6; species, densities and seeds are read from the input, and masses from the species file. The original nightly run used `input/test/nrlmsis-species.input`, a byte-identical copy (SHA-256 `11b02ae1…5f03e`) of the file `studies/spacecraft_drag/amps_input/nrlmsis_species.py` generates, included by a path relative to the AMPS root. A negative control with the AMPS default species file (masses written with `_AMU_`) fails S3, as it must.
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

## GRACE-FO C 50-epoch development comparison

The 7–15 May 2024 NRLMSIS 2.1 storm-mode track is used for 50 epochs, selected before calculating the modeled forces. One epoch per equal-duration UTC bin is chosen by proximity to the bin center after screening the native quality flags and a 60 s interval around recorded firings. SCA1B and the GNV1B/GNI1B orbit products establish the inflow and the signed along-track axis. The transformed inertial and Earth-fixed states differ by at most 0.04243 m and 0.08219 mm/s. The AMPS configuration uses the seven NRLMSIS species, a corotating atmosphere, the handbook surfaces, and DRIA at 300 K with energy accommodation 0.85. The interpolated TU Graz mass is used at each epoch.

The comparison uses the archived ACT1B non-gravitational acceleration. Radiation and thermal forces and residual accelerometer bias are present in that series. This is the NRLMSIS-only development comparison ahead of the separate flight-scoring steps. [Campaign inputs and reproduction details](../test_output/srcOrbiter/gracefo-c-50-20261214/README.md) · [Selected epochs](../test_output/srcOrbiter/gracefo-c-50-20261214/conditions.json) · [Independent panel comparison](../test_output/srcOrbiter/gracefo-c-50-20261214/panel-comparison.pdf)

All 50 four-rank AMPS runs completed with exit status zero. The final 800-iteration samples contain 503,343–2,116,182 surface impacts per epoch. The largest change between the 400- and 800-iteration force samples was 2.73 combined hit-based standard errors. The largest absolute difference between AMPS and the independent panel calculation was 0.74% in along-track aerodynamic acceleration. The median AMPS-minus-ACT1B difference was −0.387 µm/s². All 50 epochs matched nominal TOLEOS density records exactly in UTC, and the median ratio of the seven-species NRLMSIS density to the TOLEOS retrieval was 1.48. [Acceleration plot](../test_output/srcOrbiter/gracefo-c-50-20261214/comparison.pdf) · [Density plot](../test_output/srcOrbiter/gracefo-c-50-20261214/density-comparison.pdf) · [Comparison table](../test_output/srcOrbiter/gracefo-c-50-20261214/comparison.csv) · [Numerical checks](../test_output/srcOrbiter/gracefo-c-50-20261214/comparison-summary.json)

## Proposed flight validation with Mars Odyssey aerobraking

**2026-12-14 · Data feasibility checked · AMPS flight validation pending**

Use GRACE-FO C for the paper's comparison of calculations. Use NASA's **2001 Mars Odyssey** aerobraking passes to test predictions against flight accelerometry. The two comparisons answer different questions.

* **GRACE-FO C.** Retain the 50 common epochs and compare the signed acceleration and drag area from AMPS and the independent DRIA panel calculation with matched geometry, gas, wall and attitude. The largest along-track acceleration difference was 0.74%. The panel calculation omits shadowing and repeat impacts. The ACT1B overlay is context only. Neither the raw ACT1B residual nor the agreement between calculations establishes flight accuracy.
* **Odyssey.** Test how well AMPS predicts the large acceleration along the spacecraft's +Y axis near periapsis, where the flight velocity points approximately along −Y. Compare the same body component, including any contribution from lift. A separate projection onto the gas-relative flight direction requires all three corrected components. Gravity dominates the orbital motion. The relevant question is whether aerodynamics dominates the **non-gravitational acceleration measured on the comparison axis**.

### Evidence from the archive

NASA's [Odyssey PDS bundle](https://atmos.nmsu.edu/PDS/data/PDS4/odya_bundle/) contains both the [three-axis records](https://pds.nasa.gov/ds-view/pds/viewProfile.jsp?dsid=ODY-M-ACCEL-2-ACCELDATA-V2.0) and a separate [profile series](https://atmos.nmsu.edu/PDS/data/PDS4/odya_bundle/Data/PROFILE_DATA/PROF/). The [processing report](https://atmos.nmsu.edu/PDS/data/PDS4/odya_bundle/Document/REPORT.PDF), §§2.3–2.7, places typical periapsis drag near 0.02 m/s² and the thruster contribution in Y near 0.0002 m/s². This roughly 100-fold separation motivates the test. An individual firing still needs its own bound.

I checked the profiles for three published examples. P076 is a processing example in the report. P170 and P183 appear in the [NASA aerodynamic study](https://ntrs.nasa.gov/api/citations/20030010282/downloads/20030010282.pdf), Figs. 10–11. These three passes are reserved for development. All values below are at the archive's minimum height above the Martian areoid. The accelerations are **flight estimates**, with the archive's one-sigma uncertainty.

| Pass | Periapsis UTC | Altitude (km) | Relative speed (km/s) | +Y aerodynamic acceleration (mm/s²) |
| --- | --- | ---: | ---: | ---: |
| [P076](https://atmos.nmsu.edu/PDS/data/PDS4/odya_bundle/Data/PROFILE_DATA/PROF/ACCPROFP076.TAB) | 2001-12-05 04:57:05.681 | 102.96 | 4.519 | 21.182 ± 0.317 |
| [P170](https://atmos.nmsu.edu/PDS/data/PDS4/odya_bundle/Data/PROFILE_DATA/PROF/ACCPROFP170.TAB) | 2001-12-25 19:51:19.128 | 101.00 | 4.106 | 16.830 ± 0.246 |
| [P183](https://atmos.nmsu.edu/PDS/data/PDS4/odya_bundle/Data/PROFILE_DATA/PROF/ACCPROFP183.TAB) | 2001-12-27 14:12:53.102 | 104.72 | 4.047 | 14.509 ± 0.324 |

* **Primary observation.** Use the unsmoothed `AY1AS3` in the `M01_SPACECRAFT` frame and `SAY1` in m/s². Preserve `AY1AS1` (measured) and `AY1AS2` (after step 2). The processing report describes bias correction, a selection threshold and residual rotation, gravity-gradient and thruster effects. The estimate precedes the aerodynamic inversion for density. The uncertainties include a threshold construction and cannot be treated as independent Gaussian samples.
* **Coverage.** In the central ±60 s, each pass has 121 records. All 363 timestamps agree with the UTC differences from periapsis, all step-3 values match step 2 and exceed their positive reported uncertainties. The smallest ratio of acceleration to reported uncertainty is 22.33. This measures signal strength. It cannot by itself establish the systematic error or the fraction due to drag.
* **Separate three-axis checks.** The other stream, `ACCEL.TAB`, has 2,201 matching `RATEQUAT.TAB` timestamps across the three passes. Its own labels specify a rotational correction and resampling. Do not apply these corrections twice or transfer the profile bias to that stream. Twenty paired tags contain `:60.000` between `:59.000` and the next minute's `:01.000`. The overview uses the bracketed one-second position solely for display, retains the native strings and flags those rows. The profile comparison uses only its own UTC tags. The streams have different epochs and processing. Do not divide a raw transverse acceleration by a profile acceleration.
* **Metadata checks.** The profile offset column is numeric seconds (PDS3 F14.5), despite an XML date type. The profile radius and altitude use kilometres. The ancillary labels mark matching numerical values as metres and the XML gives a one-byte offset inconsistent with its file length. Use the profile heights and recheck them with SPICE. Resolve ancillary layout against the original PDS3 labels before using the per-pass masses. The generic raw catalogue mentions MRO in its frame description. Verify raw axes and quaternion sense against Odyssey attitude kernels. No ancillary distances, density or force coefficients were used in the plots.

[Periapsis observations, PDF](../test_output/srcOrbiter/odyssey-feasibility-20261214/odyssey-periapsis.pdf) · [PNG](../test_output/srcOrbiter/odyssey-feasibility-20261214/odyssey-periapsis.png) · [EPS](../test_output/srcOrbiter/odyssey-feasibility-20261214/odyssey-periapsis.eps) · [Profile table](../test_output/srcOrbiter/odyssey-feasibility-20261214/periapsis.csv) · [Full passes and thruster counters](../test_output/srcOrbiter/odyssey-feasibility-20261214/odyssey-accelerometry.pdf) · [Original time tags](../test_output/srcOrbiter/odyssey-feasibility-20261214/accelerometry.csv) · [Sources, SHA-256 and checks](../test_output/srcOrbiter/odyssey-feasibility-20261214/audit.json)

Reproduce from the 46 locally archived data and documentation files with the [audit script](../studies/spacecraft_drag/flight/odyssey_feasibility.py). Checkout base was `2e0c7662aae0f1432d8313ad58b56385e638b3af`. No production code or reference solutions changed.

```sh
/usr/bin/python3 -I studies/spacecraft_drag/flight/odyssey_feasibility.py test_output/srcOrbiter/odyssey-feasibility-20261214
```

### Proposed experiment and decision rules

1. **Qualify the observation first.** Reconstruct time, attitude, solar-array orientation and state using [NAIF Odyssey kernels](https://naif.jpl.nasa.gov/pub/naif/pds/data/ody-m-spice-6-v1.0/odsp_1000/aareadme.htm), including the [aerobraking orbit](https://naif.jpl.nasa.gov/pub/naif/M01/kernels/spk/) and [spacecraft and array attitudes](https://naif.jpl.nasa.gov/pub/naif/M01/kernels/ck/). Check the sign of the archived `VRELX/Y/Z` against the reconstructed spacecraft velocity relative to corotating Mars. Negate that vector for the gas inflow and add winds in the same frame exactly once. Resolve the time support of the accelerometer exposure, including the sampling changes after passes 136 and 268. Average the modeled force over that support. Keep missing intervals missing.
2. **Test drag dominance without AMPS.** Before looking at residuals, document bounds on residual bias, rotation about the centre of mass, gravity gradients, direct and reflected sunlight, infrared radiation, thermal recoil and thruster effects including plume interaction. Treat a change in cumulative thruster times as an interval of possible activity. Counter records alone do not locate individual pulses. Reject intervals with unbounded contamination. Where timing prevents pointwise separation, bound the integrated impulse for the whole window, including events that straddle its edges. Avoid double counting terms already in `SAY1`. A proposed conservative rule is to require the sum of upper bounds on contaminating contributions to be at most 10% of a positive lower bound on the aerodynamic signal at the same time scale. For example, subtract the contamination bound and remaining measurement allowance from the magnitude of the measured component to obtain that lower bound. The proposed 10% threshold is a study design choice. A qualifying integral alone supports only an integrated result.
3. **Establish independent inputs.** Obtain dimensioned bus, array and appendage geometry in the aerobraking configuration, material and temperature information, and a dated mass with uncertainty. Verify the mesh against dimensions, normals, incidence and projected areas. The reference area 11.03 m² in the report defines a coefficient convention. It does not specify the geometry. Evaluate a documented [Mars Climate Database](https://www-mars.lmd.jussieu.fr/mars/info_web/user_manual_6.1.pdf) scenario for the actual season, dust and solar forcing after auditing its dependence on Odyssey data. Carry density, species, temperature and winds with uncertainties, including unresolved structure. Verify species mass closure. No Odyssey density, fitted density scale or `CY1` from the scored pass may drive the calculation.
4. **Qualify the simulation.** Use the production force-free cut-surface mover and wall momentum accumulator. Before adopting collisionless flow, compute mixture mean free paths relative to bus, array and gap scales and compare against collisional DSMC at representative conditions. At these altitudes require evidence for the CO₂-mixture collision and internal-energy models, gas–surface parameters and wall temperatures. Demonstrate convergence with domain, mesh, time step, particles and independent seeds, including the smaller transverse components. Use the three pilot passes to test the pipeline. Hold wall and flow prescriptions fixed across comparison methods.
5. **Freeze the flight comparison.** Before inspecting additional residuals, register the remaining eligible passes, quality rules, sampling windows, material parameters, required precision and uncertainty model. Use whole passes for hold-out and resampling. Run the same observed states through AMPS and an independent panel model, retaining the same atmosphere. Compare signed `F_y/m` to `AY1AS3` and integrate their difference over identical complete windows. Call the latter a body-axis integral. For physical along-track Δv, rotate and project the full vector at each epoch before integrating. Report coverage, signed bias, RMSE and integrated error with pass-level confidence intervals, shared systematic uncertainties and Monte Carlo precision. Test improvement with paired pass differences. Freeze a scientifically justified equivalence margin before scoring. A wide uncertainty interval spanning zero is inconclusive.
6. **Separate aerodynamic physics from density.** On independently qualified three-axis records compare the measured force direction with AMPS, or compare corrected `a_x/a_y` and `a_z/a_y` with `F_x/F_y` and `F_z/F_y`, propagating denominator covariance. The common dynamic-pressure factor cancels. Collisions can still make coefficient ratios depend on density, and winds and transverse thruster impulses can dominate these small components. Require separate transverse uncertainty checks. Absolute acceleration tests the combined atmosphere and AMPS prediction. Identifying absolute drag area from flight requires an independent constraint on dynamic pressure and the wind direction.

### Complementary measurements

* **Earth flight option.** Use GOCE after [propellant depletion on 21 October 2013](https://www.esa.int/Applications/Observing_the_Earth/FutureEO/GOCE/Reentry_into_atmosphere). Start the audit on 22–31 October, extending into November only for demonstrably unsaturated records. Use calibrated DFACS common-mode accelerations, star trackers, thrust status and GPS. Check against [GPS-based estimates](https://doi.org/10.1016/j.asr.2016.07.013), accounting for shared calibration data. The [ESA manual, §2.4](https://earth.esa.int/eogateway/documents/20142/37627/GOCE-thermospheric-dataset-user-manual.pdf) explains saturation and the separate DFACS calibration. A GOCE mesh is local. Exact [Level 1 file coverage](https://goce-ds.eo.esa.int/oads/access/collection/GOCE_Level_1/tree) and calibration remain unverified. [ESA requires registration for downloads](https://goce-ds.eo.esa.int/oads/access/). The published density retrieval alone cannot establish absolute drag.
* **Laboratory check of surface scattering.** [NASA CR-66785](https://ntrs.nasa.gov/citations/19690017577) reports nitrogen beam momentum transfer on Echo I, Echo II and Explorer XIX surfaces. Match documented energies, incidences, surface orientation and conditions in the production plate test. Compare the measured beam-direction momentum ratio in Figs. 4–7 with AMPS mean wall impulse along the incident beam divided by incident molecular momentum, minus one in the report's convention. Preserve measurement and digitization uncertainty. The paper's sphere coefficients come from integrating these measurements. Count the underlying beam data once. This tests scattering on those surfaces independently of any orbit density model.

**Decision.** Odyssey is the first flight candidate because the acceleration, uncertainty, relative velocity and auxiliary records are accessible. Flight scoring remains pending geometry, atmosphere, instrument and numerical qualification. None of the three development passes counts as a held-out result.

## Odyssey atmosphere access, configuration and observables

**2026-12-14.** I tested public access to the atmosphere and reconstructed the spacecraft orientation at the 363 native profile epochs in the three pilot windows. These checks establish data access and frame consistency. No Odyssey AMPS forces were computed.

### Atmosphere

The [MCD 6.2 web interface](https://www-mars.lmd.jussieu.fr/mcd_python/) accepts individual scientific queries without registration. The [provider's access page](https://www-mars.lmd.jussieu.fr/mars/access) directs intensive work to the free [full database registration](https://www-mars.lmd.jussieu.fr/MCD_pro/mcd_pro.html). It requires the researcher's details and acceptance of usage terms. Scientific publications must credit MCD and the team asks to be informed of use. No registration, agreement or external message was submitted.

Two public queries used P076 at periapsis, Mars Year 25, solar longitude 284.79785°, local true solar time 17.28694 h, 79.03731° N, 87.02373° E, radius 3,481,891.18 m from the Mars centre (`zkey=1`, high-resolution option on). The profile radius is in km and was checked against the orbit. The [state query](../test_output/srcOrbiter/odyssey-access-20261214/p076-mcd.html) returned 2.8336435 × 10⁻⁸ kg/m³, 139.04523 K, eastward wind +225.96484 m/s and northward wind −22.021 m/s. The [composition query](../test_output/srcOrbiter/odyssey-access-20261214/p076-mcd-species.html) returned volume fractions for CO₂, N₂, O and Ar. These four species are an access check only. Obtain the remaining species and vertical wind and verify mass closure before injection. The MCD interpolates averaged model fields. Even a year-specific scenario leaves short-scale variability unresolved. An atmosphere uncertainty budget and audit of any Odyssey data use in the model are still required.

### Configuration and frame check

The [NASA arrival document](https://science.nasa.gov/wp-content/uploads/2024/03/44749_odysseyarrival1.pdf) gives the 2.2 × 1.7 × 2.6 m main structure envelope and 5.7 m array span. The [JPL operations description](https://descanso.jpl.nasa.gov/DPSummary/odyssey_telecom.pdf) identifies the aerobraking array and high-gain antenna positions as stowed. Distinguish the array's aerobraking pointing from the panels folded together for launch. The gamma spectrometer boom deployed later. The [public NASA visualization](https://science.nasa.gov/3d-resources/mars-odyssey/) was [downloaded](../test_output/srcOrbiter/odyssey-access-20261214/Mars-Odyssey.glb). Its extended boom and grouping of surfaces by texture limit its use. The [aerodynamics paper, Fig. 1](https://ntrs.nasa.gov/api/citations/20030010282/downloads/20030010282.pdf) shows the Lockheed Martin computational geometry. I have not found a public copy of that triangular mesh. Seek the flight-configuration mesh or dimensioned drawings from the aerobraking team if the reconstructed shape cannot be independently qualified. Model bus shielding, gaps, array angles, surface properties and uncertainties. The 11.03 m² reference area is specific to the PDS reduction.

I used the [NAIF reconstructed orbit](https://naif.jpl.nasa.gov/pub/naif/M01/kernels/spk/), [spacecraft and solar array gimbal telemetry](https://naif.jpl.nasa.gov/pub/naif/M01/kernels/ck/) and [Odyssey frames](https://naif.jpl.nasa.gov/pub/naif/M01/kernels/fk/m01_v28.tf). CSPICE N0067 evaluated the geometric state of −53 relative to Mars 499 in IAU_MARS. The Mars satellite ephemeris supplies the offset of 499 from barycentre 4. Rotating the resulting velocity into M01_SPACECRAFT reproduces the three PDS spacecraft-relative-to-corotation components to 0.00504 m/s in vector norm. Maximum radial difference was 0.0050 m. These differences reflect numerical reproduction of a shared source. They do not establish absolute navigation accuracy.

The gimbal-dependent frame named M01_SA_DEPLOYED gives the array's SPICE +Z axis (0, +0.99985765, −0.01687253) in spacecraft coordinates throughout these windows, 0.96677° from +Y. The fixed M01_SA_STOWED frame specifies nominal +Y. Retain the distinction between reported gimbal orientation and physical panel shape, alignment and deflection. The co-rotating relative velocity is 2.01°–5.57° from −Y. The incoming gas points approximately along +Y. The MCD winds must be added separately in the correct frame.

**AMPS import.** The downloaded Odyssey file is binary glTF 2.0 (`.glb`) and uses Draco mesh compression. The [`srcOrbiter` reader](main.cpp#L463) accepts long-format NASTRAN (`.bdf`, `GRID*` and `CTRIA3`) and the CEA triangle format (`.mail`). The Odyssey visualization needs conversion. Use NASTRAN if separate face attributes are needed for the bus and solar array. Conversion alone leaves the extended boom and the other differences from the aerobraking configuration unresolved.

**Conversion tested.** [DracoPy 2.1.0](https://pypi.org/project/DracoPy/2.1.0/) decoded the triangular primitives. The [conversion script](../studies/spacecraft_drag/geometry/draco_glb_to_amps_bdf.py) applies the glTF scene transforms and calls the existing AMPS-format writer. The [converted BDF](../test_output/srcOrbiter/odyssey-glb-conversion-20261214/Mars-Odyssey-visualization.bdf) has 7,783 vertices, 8,642 triangles and 11 surface IDs. These IDs follow the source node and primitive grouping. [The conversion report](../test_output/srcOrbiter/odyssey-glb-conversion-20261214/Mars-Odyssey-visualization.json) maps them and records hashes. The [linked AMPS reader check](../test_output/srcOrbiter/odyssey-glb-conversion-20261214/reader-check.json) matched every coordinate, triangle winding and surface ID. It exercised `CutCell::ReadNastranSurfaceMeshLongFormat` from the GRACE-FO study build.

The surface has 1,685 boundary edges and 447 nonmanifold edges even after treating exactly coincident positions as shared for that diagnostic. The BDF preserves the original topology and scene frame. Geometry repair, registration to the spacecraft frame and the aerobraking configuration are required before a drag simulation.

The hash-verified wheel is unpacked locally in the conversion directory. From the AMPS root, choose a fresh output path for each conversion.

```sh
PYTHONPATH=test_output/srcOrbiter/odyssey-glb-conversion-20261214/decoder \
  studies/spacecraft_drag/.venv/bin/python studies/spacecraft_drag/geometry/draco_glb_to_amps_bdf.py \
  test_output/srcOrbiter/odyssey-access-20261214/Mars-Odyssey.glb /tmp/odyssey-visualization.bdf
```

### Comparison quantities

Use the native, unaveraged, bias-corrected and screened PDS +Y estimate `AY1AS3` with `SAY1` as the primary observable. Compare it to the signed AMPS body component divided by dated mass. The [ancillary PDS3 labels](https://atmos.nmsu.edu/PDS/data/PDS4/odya_bundle/Data/ANC/ACCANCP076.LBL) specify `SCT_MASS_ANC` in kilograms starting at byte 130 for 13 bytes. All three records match by orbit and periapsis UTC. The PDS3 field and whitespace parsing agree. The processing report §2.7 quotes 3 kg absolute mass uncertainty. This resolves the pilot mass extraction independently of the ancillary XML offset issue.

| Pass | Mass (kg) | Estimated +Y force at periapsis (N) | Angle from −Y at periapsis, corotation only |
| --- | ---: | ---: | ---: |
| P076 | 455.5 | 9.65 | 3.68° |
| P170 | 454.9 | 7.66 | 2.91° |
| P183 | 454.4 | 6.59 | 2.15° |

These forces are mass times the same accelerometer estimate. Treat them as alternate units of the same evidence. Additional quantities include the timing and magnitude of the axial peak and the body-axis acceleration integral over matched intervals. Corrected three-axis data could support force direction and ratios, and a projected along-track velocity change. Bias, timing and thruster screening still control that use. PDS `CY1` is an axial coefficient from the aerodynamic database. `RHO1` is a density retrieval. Neither is an independent measurement of drag coefficient or free-stream density.

[Access audit, checksums and numerical results](../test_output/srcOrbiter/odyssey-access-20261214/results.json) · [Geometry and MCD query URLs](../test_output/srcOrbiter/odyssey-access-20261214/source_urls.json) · [CSPICE check](../test_output/srcOrbiter/odyssey-access-20261214/verify-attitude.c) · [Audit script](../test_output/srcOrbiter/odyssey-access-20261214/audit.py)

Reproduce the geometry check from the archived files with the local toolkit.

```sh
cd test_output/srcOrbiter/odyssey-access-20261214
cc -O2 -std=c11 -I"$HOME/SPICE/cspice/include" verify-attitude.c "$HOME/SPICE/cspice/lib/cspice.a" -lm -o verify-attitude
/usr/bin/python3 -I audit.py
```

## Odyssey visualization repair and flight alignment status

**2026-12-14.** The user selected verified repairs and deferred the engineering flight mesh. The visualization repair makes no coordinate changes and preserves the source property IDs. It merges 2,753 exactly coincident vertices and removes 110 exact triangle duplicates with matching winding and surface ID. It identifies 12 closed components with two incident faces per edge and consistent outward winding, reversing 44 triangles. Open components retain their original winding. No gaps were filled.

| Check | Converted visualization | Repaired visualization |
| --- | ---: | ---: |
| Coordinate records | 7,783 | 5,030 |
| Triangles | 8,642 | 8,532 |
| Surface IDs | 11 | 11 |
| Edges used by one triangle, with equal positions merged | 1,685 | 1,685 |
| Edges used by more than two triangles, with equal positions merged | 447 | 433 |
| Two-face edges with the same traversal direction | 75 | 31 |

The linked AMPS reader reproduced all 5,030 coordinates and all 8,532 triangles with exact connectivity, winding and surface IDs. This qualifies the serialized file for import. The open edges and nonmanifold edges leave the assembled visualization unsuitable for a cut-cell flight calculation. The source asset also contains its mapping configuration, including extended appendages.

The 1,685 edges with one incident face form 138 closed boundary loops and 11 open chains. These are openings in the digital surface. A physical opening through a panel remains compatible with a closed solid mesh when its interior walls are included. AMPS uses ray-crossing parity for inside/outside classification, which is ambiguous at gaps in the digital surface. The visualization can be used for import checks and geometric measurements of the depicted configuration. [Boundary audit](../test_output/srcOrbiter/odyssey-mesh-repair-20261214/boundary-audit.json) · [AMPS inside/outside check](../src/meshAMR/meshAMRcutcell.cpp#L1671)

[Repaired visualization BDF](../test_output/srcOrbiter/odyssey-mesh-repair-20261214/Mars-Odyssey-repaired-visualization.bdf) · [Mesh audit](../test_output/srcOrbiter/odyssey-mesh-repair-20261214/Mars-Odyssey-repaired-visualization.json) · [AMPS reader check](../test_output/srcOrbiter/odyssey-mesh-repair-20261214/reader-check.json) · [Repair script](../studies/spacecraft_drag/geometry/repair_odyssey_visualization.py)

**Flight rotations.** At all 363 native profile epochs the spacecraft and array frame definitions supply proper rotations. The component-local to M01_SPACECRAFT matrices are in row-major order in the [rotation table](../test_output/srcOrbiter/odyssey-mesh-repair-20261214/cspice-rotations.csv). CSPICE returned the solar array's telemetry-based +Z direction (0, 0.99985765, −0.01687253) throughout these three windows, 0.96677° from the nominal stowed axis. The nominal stowed high-gain antenna boresight is +X. The file includes the nominal stowed GRS head rotation. The earlier description of the array +Z as the solar-cell-side normal was reversed. The [accelerometer paper](https://ntrs.nasa.gov/api/citations/20030002226/downloads/20030002226.pdf) and the [thermal analysis](https://www.cs.odu.edu/~mln/ltrs-pdfs/NASA-aiaa-2002-4536.pdf) identify the cell side as facing away from the incident flow and the insulated face as exposed during the drag pass. That operational evidence controls surface assignments. The component-to-body rotations provide no hinge translations and do not register GLB vertices to the flight vehicle.

**Flight surface pending.** The [JPL aerobraking configuration](https://descanso.jpl.nasa.gov/DPSummary/odyssey_telecom.pdf) shows the body and stowed appendages. The [JPL scale model](https://mars.nasa.gov/files/mep/odyssey_instruction_paper_model.pdf) identifies mounting sides and gives assembly drawings. The drawings are useful for identifying features. Flight-ready closure and placement still require the dimensioned engineering mesh or drawings for the missing surfaces and stowed hinge locations. No flight mesh was assembled from the visualization or the paper parts.

Reproduce the repair from the AMPS root using a fresh output path. [Alignment checks, source URLs and file hashes](../test_output/srcOrbiter/odyssey-mesh-repair-20261214/alignment-check.json) · [SPICE rotation extractor](../test_output/srcOrbiter/odyssey-mesh-repair-20261214/stowed-rotations.c)

```sh
PYTHONDONTWRITEBYTECODE=1 /usr/bin/python3 studies/spacecraft_drag/geometry/repair_odyssey_visualization.py \
  test_output/srcOrbiter/odyssey-glb-conversion-20261214/Mars-Odyssey-visualization.bdf \
  /tmp/odyssey-repaired-visualization.bdf
```

## Alternative geometry and measurement cases

**2026-12-14.** The search identified a closed GOCE model with indexed flight products and a separate laboratory benchmark with measured sphere drag. The search did not qualify a replacement Odyssey aerobraking mesh. [Source hashes, exact product IDs and geometry checks](../test_output/srcOrbiter/drag-validation-alternatives-20261214/audit.json)

| Candidate | Verified availability | Scope and outstanding requirements |
| --- | --- | --- |
| GOCE during unpowered descent | The local Monteiro GOCE NASTRAN mesh contains 152 vertices and 300 triangles. Every edge has two incident faces with opposite winding. Two earlier linked AMPS NASTRAN runs completed. ESA lists EGG gradiometer, GPS and star-tracker files for the same arc on 24 October 2013, 12:13:10–13:42:10 UTC. The DFACS channel 1 archive covers this date. | First candidate for spacecraft flight validation. ESA EO Sign In is required for the measurement downloads. Audit common-mode calibration, thrust status and body-frame registration. Select an arc before seeing AMPS residuals and bound the non-aerodynamic forces. Independently prescribe density and composition for an absolute force comparison. |
| Bailey–Hiatt free-flight spheres, AEDC-TR-70-291 | The report was downloaded and Table II was inspected. It gives measured drag coefficients with free-stream Mach and Reynolds numbers for spheres moving through dry air. For example, printed page 80 includes Mach 5.023, Reynolds number 19.0 and measured C_D 1.686. | Laboratory validation of the DSMC drag calculation using a known shape. Use the experimental diameter in the Reynolds number convention. Section 4.6 treats the wall-to-free-stream temperature ratio as approximately one based on estimated heating. Carry the documented scatter at low Reynolds number and qualify the gas–surface and transport parameters before scoring. |
| CHAMP in September 2010 | GFZ's public day-247 ZIP was downloaded and verified. The native file covers 4 September 2010, 00:00:00–20:07:22 in GPS time, with 7,988 time-tag records and calibration fields. | The sample includes attitude and correction channels. A closed aerodynamic surface and calibrated drag reduction remain to be acquired and checked. TOLEOS identifies a public geometry archive. The Delft endpoint could not be retrieved from this environment. |
| Odyssey alternate NASA GLB and public STL | Archived both. The second NASA GLB leaves the extended boom assembly at the same transforms as the model already inspected. The STL contains 8,642 triangles, 1,959 boundary edges and 108 nonmanifold edges after merging exactly coincident positions. | The alternate assets still represent the visualization geometry. The published aerodynamic paper shows the actual aerobraking mesh but supplies a figure in place of its coordinates. Odyssey flight geometry remains pending. |

ESA's [reentry dataset](https://earth.esa.int/eogateway/missions/goce/goce-re-entry-dataset) lists EGG data as unsaturated through 30 October. The first acquisition window to screen is 22–30 October. ESA also lists calibrated-observation inputs from the wider-range DFACS channel and GPS later in the decay. Dates on the catalogue are product coverage. Sample quality and usable drag coverage still need verification. The three catalogue files beginning at 12:13:10 were selected to check inventory overlap. They do not define a scoring arc. [ESA archive access](https://goce-ds.eo.esa.int/oads/access/) · [24 October EGG product](https://goce-ds.eo.esa.int/oads/access/collection/GOCE_Level_1/productinfo/GO_CONS_EGG_NOM_1b_20131024T121310_20131024T134210_0001.TGZ) · [Previous AMPS mesh runs](../test_output/srcOrbiter/20261206-goce-formats/result.json)

The laboratory comparison can use the existing AMPS sphere setup after adding the experimental dry-air composition, a collision model with verified viscosity and the wall conditions. Table II is a direct measurement reference for a body in rarefied flow. [Archived laboratory report, Table II](../test_output/srcOrbiter/drag-validation-alternatives-20261214/aedc-tr-70-291-sphere.pdf) · [Published paper](https://doi.org/10.2514/3.50387)

[GFZ CHAMP samples](https://isdc-data.gfz.de/champ/OG/Level2/ACC/2010/) · [Delft TOLEOS geometry description](https://thermosphere.tudelft.nl/page1.html) · [Second NASA Odyssey GLB description](https://science.nasa.gov/resource/mars-odyssey-orbiter-3d-model/) · [Public Odyssey STL repository](https://github.com/va3c/nasa-samples) · [Odyssey aerobraking mesh figure](https://ntrs.nasa.gov/api/citations/20030010282/downloads/20030010282.pdf)


## GOCE unpowered-descent flight preflight

**2026-12-14.** Drag dominated the non-gravitational acceleration after fuel depletion on 21 October 2013. A reentry study reports drag acceleration increasing from about 10 µm/s² on 21 October to over 300 µm/s² after noon on 10 November. ESA reports drag reaching 80 mN on 7 November at a mean altitude of 181 km. ESA lists nominal gradiometer (EGG) data as unsaturated through 30 October. The wider-range DFACS channel covers part of the later descent. [Visser and van den IJssel](https://doi.org/10.1016/j.asr.2016.07.013) · [ESA reentry archive and instrument limits](https://earth.esa.int/eogateway/missions/goce/goce-re-entry-dataset)

Screen 28–30 October 2013 first. Geul et al. report an ESA-sourced mass of 1002.152 kg as of 28 October and constant mass properties after that date. The catalogue lists matching EGG, star-tracker and GPS files for 28 October, 12:33:28–14:02:19 UTC, and a daily precise science orbit that overlaps this sample. The sample verifies catalogue overlap. The scoring arc remains open until thrust status, attitude, calibration and sample quality are checked. [Geul et al., Table 4.1](https://pure.tudelft.nl/ws/portalfiles/portal/157501798/Geul_2023_On_the_Uncertainty_of_Space_Debris_Predictions.pdf#page=73) · [ESA October gradiometer quality report](https://ftp-qras.earth.esa.int/goce/egg/monthly/2013/goce--egg--monthly--20131001.pdf)

ESA lists the descent records from 21 October 2013. The official Level 2 precise science orbit ends on 5 November at 23:59 UTC, DFACS accelerometry ends on 10 November at 14:39 UTC, and Level 1 GPS and star-tracker records end on 10 November at 17:15 UTC. ESA lists EGG saturation across the orbit by 7 November. [ESA reentry product coverage](https://earth.esa.int/eogateway/missions/goce/goce-re-entry-dataset)

The October catalogue lists 50 matching granules per Level 1 product type (`EGG_NOM_1B`, `STR_VC2_1B` and `SST_NOM_1B`) overlapping 28–30 October UTC. Include the boundary granules beginning 27 October at 23:13:43 and 30 October at 23:45:18 UTC. Four `SST_PSO_2_` archives overlap the same window because the last starts at 23:59:44 UTC on 30 October. [October gradiometer](https://goce-ds.eo.esa.int/oads/access/collection/GOCE_Level_1/tree?p0=EGG_NOM_1B&p1=2013&p2=10&p=0) · [October attitude](https://goce-ds.eo.esa.int/oads/access/collection/GOCE_Level_1/tree?p0=STR_VC2_1B&p1=2013&p2=10&p=0) · [October GPS](https://goce-ds.eo.esa.int/oads/access/collection/GOCE_Level_1/tree?p0=SST_NOM_1B&p1=2013&p2=10&p=0) · [October precise science orbit](https://goce-ds.eo.esa.int/oads/access/collection/GOCE_Level_2/tree?p0=SST_PSO_2_&p1=2013&p2=10&p=0)

| Requirement | Result |
| --- | --- |
| Flight telemetry and precise orbit | ESA EO Sign In gated all five anonymous sample downloads, including EGG, DFACS, star-tracker, GPS and Level 2 precise orbit. The catalogue lists daily orbit products across the screening window. Sample coverage and quality were not evaluated. |
| Public downloads | Six public files passed SHA-256 verification in `/data/vtenishe/goce/raw`. They include the GFZ indices and format, the ESA October instrument report, the Geul et al. mass reference, and the last two ESA Swarm CDF samples for GOCE density and crosswind. Both public collections end on 20 October. Both downloaded CDFs have 8,640 UTC epochs at 10 s cadence. The ESA GOCE+ handbook also documents separate DFACS and GPS-only density and wind retrievals for the descent. |
| Atmospheric drivers | GFZ provides observed F10.7 and definitive geomagnetic indices. All 160 three-hour NRLMSIS 2.1 driver bins passed independent recomputation for 22 October–10 November. Required source records cover 12 September–20 December. The inputs include previous-day F10.7, the centered 81-day mean and full ap history. |
| Along-track atmospheric state | NRLMSIS 2.1 is installed for estimating neutral temperature, species densities and total mass density along the precise orbit. The flight atmosphere has no qualified independent local measurement of the full neutral state. Using a GOCE drag-derived density to drive AMPS against the same acceleration would reuse the flight signal and the retrieval's aerodynamic model. The [21 December review](#goce-convergence-laboratory-and-observation-studies-21-december-2026) corrects the earlier description of GOCE density data in MSIS parameter estimation. |
| AMPS flight comparison | Downloaded and inspected the 28 October pilot archives. The full screening window still requires additional archives. The primary observable is corrected common-mode acceleration projected along track. Check thrust, attitude, saturation, the rotational acceleration correction and other non-gravitational forces. Register the existing NASTRAN mesh in the flight frame. The lower-altitude November points also need a flow-regime and attitude check. No AMPS flight run was scored. |

### Downloaded pilot archives

The five `.TGZ` files supplied in `/home/vtenishe/Downloads` passed gzip integrity, archive member and GOCE header checks. Four match the 28 October catalogue arc at 12:33:28–14:02:19 UTC. The EGG file contains 5,331 `EGG_CCD_1i` calibrated common-mode records at about 1 s cadence and 5,331 `EGG_IAQ_1i` gradiometer attitude records with the same endpoint timestamps and cadence range. The VC2 star-tracker file contains 10,662 attitude records at about 0.5 s cadence. The nominal GPS file contains 5,331 observation epochs and 5,331 PVT records. The precise science orbit contains 8,640 reduced-dynamic position and velocity records at a continuous 10 s cadence over the day, with 533 epochs inside the EGG clock span. The kinematic solution contains 73,539 position records, with 4,367 inside that span and gaps. The fifth archive is a separate attitude file for 31 October 23:24:38 through 1 November 00:53:19 UTC. These checks establish the inputs for one pilot arc. The flight acceleration reduction and comparison are pending. [Download inspection with hashes and native time ranges](../test_output/srcOrbiter/goce-flight-preflight-20261214/downloaded-flight-audit.json) · [Level 1b handbook](https://www-igm.univ-mlv.fr/~riazano/publications/GOCE-GSEG-EOPG-TN-06-0137_L1b_Product_Handbook_issue-2-0_draft03.pdf)

The native records bracket 13:00:00 UTC on 28 October 2013. GPS time was UTC + 16 s. EGG common-mode acceleration, angular acceleration and attitude bracket the target at 12:59:59.469 and 13:00:00.469 UTC. VC2 star-tracker records bracket it at 12:59:59.969 and 13:00:00.469 with native `Val_Flag` equal to 1. The reduced-dynamic position and velocity records are at 12:59:54 and 13:00:04. The kinematic positions and nominal GPS measurements bracket within one second. The GFZ 12:00–15:00 UTC driver bin covers the target. Telemetry coverage is sufficient to build one pilot comparison. Before scoring, document the remaining accelerometer bias and apply the applicable force corrections, register the mesh with the flight frame, and evaluate the independent thermospheric model at the target. The local neutral state will come from the atmosphere model, with its associated uncertainty. [Exact timestamp audit](../test_output/srcOrbiter/goce-flight-preflight-20261214/goce-20131028t1300z-coverage.json) · [ESA reentry calibration report, §2.1](https://nebula.esa.int/sites/default/files/neb_study/1279/C4000115173ExS.pdf#page=10)

[Acquisition audit with exact products and hashes](../test_output/srcOrbiter/goce-flight-preflight-20261214/audit.json) · [Verified atmosphere drivers](../test_output/srcOrbiter/goce-flight-preflight-20261214/nrlmsis21-drivers-3h.csv) · [GFZ indices](https://kp.gfz.de/en/data) · [ESA public density and crosswind release](https://earth.esa.int/eogateway/news/new-goce-density-and-crosswind-data-now-available-on-swarm-dissemination-server) · [GOCE+ handbook, §2.4](https://earth.esa.int/eogateway/documents/20142/37627/GOCE-thermospheric-dataset-user-manual.pdf) · [NRLMSIS 2.0 calibration data](https://doi.org/10.1029/2020EA001321)

```bash
python3 -B studies/spacecraft_drag/acquire.py --window goce-flight-public
studies/spacecraft_drag/.venv/bin/python -B studies/spacecraft_drag/flight/goce_atmosphere_drivers.py \
  --output goce-nrlmsis21-drivers-3h.csv
```

## GOCE flight simulation at 28 October 2013, 13:00 UTC

**2026-12-15.** The snapshot uses the ESA SST_PRD_2 position and velocity, native SST_PRM_2 Earth rotation and EGG_GIM/IAQ. The native GIM rows act as inertial-to-GRF on column vectors in this acquisition-mode file. The initial inverse interpretation rotated the flight direction more than 35° away from +X. The recorded interpretation gives 1.137° from +X and 0.314° from nadir to +Z, consistent with the published angles. On 77 simultaneous VC2/GIM epochs from one camera, its apparent mounting variation is at most 0.167° with the recorded interpretation, versus 10.34° with the inverse. The native Earth rotation also agrees with IERS/ERFA to 1.70×10⁻⁹ in Frobenius norm. [GOCE attitude study, Figure 4](https://dgnl7.esoc.esa.int/attachments/32834519/1/76742_Gini_Precise-Orbit-Determination-of-the-GOCE-re-entry-phase.pdf#page=3) · [Camera cross-check](../test_output/srcOrbiter/goce-20131028t1300z-20261214/attitude-independent-check.json)

At the reconstructed altitude of 229.544 km, installed NRLMSIS 2.1 with GFZ drivers gives 922.890 K and a neutral mass density of 9.44342×10⁻¹¹ kg/m³. The co-rotating baseline (zero wind in the rotating frame) gives 7,830.098 m/s relative flow. The AMPS mesh import agrees with the 152-node, 300-facet NASTRAN geometry within 0.442 µm. The documented Monteiro settings are 400 K and DRIA accommodation 0.82. The seven-species build uses the force-free cut-surface mover and four MPI ranks. [Conditions and input hashes](../test_output/srcOrbiter/goce-20131028t1300z-20261214/conditions.json) · [Mesh and rarefaction checks](../test_output/srcOrbiter/goce-20131028t1300z-20261214/mesh-flow-audit.json) · [Model geometry and wall settings](https://amostech.com/TechnicalPapers/2025/Atmospherics_Space-Weather/Monteiro.pdf)

The observational quantity is interpolated EGG Level 1b common-mode acceleration projected onto the instantaneous inertial velocity direction. It includes residual accelerometer biases and non-drag accelerations. Replacing the X estimate from pair 1–4 with the other sensitive X estimate from pair 3–6 changes the projected measurement by about 0.545 µm/s². The observation report retains both without imposing a calibration offset. A flight-validation score requires the epoch-specific accelerometer and non-drag corrections, as well as a characterization of the atmospheric forcing uncertainty. [Calibration and sensitive axes](https://doi.org/10.1007/s00190-015-0850-0) · [PREGO calibration study](https://nebula.esa.int/sites/default/files/neb_study/1279/C4000115173ExS.pdf#page=10)

All four AMPS runs completed on four MPI ranks. The 1,000-iteration final samples differ by at most 0.904% from the preceding 800-iteration samples. The along-track DRIA deceleration is 11.324 ± 0.055 µm/s² (mean and standard deviation of three seeds). The diffuse case gives 10.136 µm/s². The two Level 1b estimates are 10.843 and 11.387 µm/s². The primary comparison residual is +0.482 µm/s² (+4.44%) in deceleration magnitude. The force records, input receipts, sampling history and force sums passed their checks. This was a single-epoch pilot. A formal validation score is pending the flight and atmosphere corrections discussed above. [Plot](../test_output/srcOrbiter/goce-20131028t1300z-20261214/comparison.pdf) · [Comparison table](../test_output/srcOrbiter/goce-20131028t1300z-20261214/comparison.csv) · [Report and reproduction](../test_output/srcOrbiter/goce-20131028t1300z-20261214/README.md)

### Acquisition for the 28–30 October interval

The 104 core ESA archives are now verified in `/data/vtenishe/goce/raw/esa-flight-20131028-30`. The set contains 50 nominal gradiometer files, 50 VC2 star-tracker files and four Level 2 precise orbit files. The catalogue also has 50 RINEX, 50 VC3 and 50 nominal GPS files for the same UTC window. The acquisition list preserves the original download links and native validity times. Exclude the 13:00 pilot epoch from hold-out scoring and screen late 30 October for documented saturation. [File-by-file download list](../test_output/srcOrbiter/goce-interval-acquisition-20261215/goce-flight-archive-list.csv) · [Data references and current access](../test_output/srcOrbiter/goce-interval-acquisition-20261215/README.md)

The ESA telemetry dictionary and catalogue identified `CAT20229` and `IHT13011` as thrust-demand channels, with coverage ending on 21 October before the scoring window. ESA documents propellant exhaustion that day. Request the separately distributed descent mode/propulsion record for a telemetry-based screen. Request a machine-readable signed along-track acceleration reduction with dated common-mode biases and non-drag terms from the reentry data producers. Published summaries were located. A dated downloadable calibration series for these three days remains unverified. GFZ and NRLMSIS 2.1 are ready. HASDM is a second mass-density estimate available through NASA CCMC, and its assimilation provenance needs checking. The matched SPARTA tables remain outstanding. [ESA telemetry](https://goce-ds.eo.esa.int/oads/access/collection/GOCE_Telemetry) · [PREGO calibration report](https://nebula.esa.int/sites/default/files/neb_study/1279/C4000115173ExS.pdf#page=10) · [NASA HASDM](https://ccmc.gsfc.nasa.gov/models/HASDM~2/) · [TU Delft archive](https://orbits.tudelft.nl/)

**Batch acquisition and move, 2026-12-15.** The October URL export matched all 50 in-window gradiometer products. Direct anonymous requests for each core product type redirected to ESA sign-in. The signed-in Chrome batch retrieved 101 missing granules, checked native file names and gzip integrity, and built `goce-2013-10-28-to-30.tar`. All 104 original granules and the bundle were moved from `~/Downloads` to the data directory above after SHA-256 checks against the bundled manifest. The destination inventory verified 104 of 104 archives. The bundle SHA-256 is `48b2f47a2c2dfe958501819fd62f81599d9d5ae1e25fe98f1787882b8ce8b706`. The dated calibration series remains a separate acquisition item. [Downloader](tool/download_goce_archives.py) · [Commands and archive list](../test_output/srcOrbiter/goce-interval-acquisition-20261215/README.md#batch-download-and-local-tar-bundle) · [ESA GOCE sign-in](https://goce-ds.eo.esa.int/oads/access/)

The native ESA mass-property file is now archived and agrees with the pilot mass of 1002.152 kg. The source lists the same mass and center of mass at the weekly records on 28 October and 4 November. ESA lists special-access `AUX_NOM_1b` coverage across the interval, and a public filename search on 28 October returned no products. The re-entry data request should include both the corrected acceleration or its calibration terms and the dated propulsion/operating-mode records. [Local mass-property file and acquisition references](../test_output/srcOrbiter/goce-interval-acquisition-20261215/README.md#acceleration-reference-and-environment) · [ESA special-product table](https://earth.esa.int/eogateway/missions/goce/goce-re-entry-dataset#available-data) · [ESA TellUS](https://esatellus.service-now.com/csp/csp?id=esa_simple_request)

**Archive18.zip review.** The supplied archive contains the Visser and van den IJssel re-entry paper and T. Visser's dissertation. Both PDFs were checked for embedded data files. The paper provides published science-mode and DFACS common-mode biases on 28 and 29 October, a relative DFACS scale for its comparison, and GPS-derived daily GRF acceleration statistics on all three days. The science-mode GRF-X bias is −661 nm/s² on both days. The dated bias fit ends on 29 October. The epoch-level acceleration reduction, non-drag corrections and housekeeping log remain outstanding. The supplied dissertation names the engine housekeeping fields `MAGNET_CURRENT_8` and `THRUST_DEMAND_8` in Table 2.2. [Archive audit and daily statistics](../test_output/srcOrbiter/goce-interval-acquisition-20261215/README.md#review-of-the-supplied-archive18zip) · [Re-entry paper, §4.1 and Tables 3, 11 and 12](https://doi.org/10.1016/j.asr.2016.07.013)

**Native comparison epochs, 28–29 October.** Each UTC day has 86,400 distinct `EGG_CCD_1i` epochs and 8,640 native ten-second `SST_PRD_2` epochs. There are zero duplicate CCD records and zero within-day intervals longer than 1.01 s. All 172,800 CCD epochs match both native EGG attitude records and are covered by consecutive PSO position and Earth-rotation records at their native cadence. These are coverage counts. Instrument quality screening and the per-epoch drag reduction still determine the number of epochs available for scoring. [Count results](../test_output/srcOrbiter/goce-interval-acquisition-20261215/epoch-count-20131028-29.json) · [Audit script](../test_output/srcOrbiter/goce-interval-acquisition-20261215/count_comparison_epochs.py)

**100-epoch AMPS comparison, 28–29 October.** Uniform 1,728-second bin midpoints span 28 October 00:14:24 to 29 October 23:45:36 UTC. All 100 native data and atmosphere inputs passed preflight. The shared preparation code regenerated the original pilot AMPS input byte-for-byte. A separate six-rank pilot replay gave 11.368 µm/s² of along-track deceleration and a 0.837% change between the final two force samples. The campaign runs one DRIA case per epoch with six MPI ranks and independent seeds. The comparison uses the two Level 1b X-pair estimates and retains the observational correction caveat above. [Campaign inputs and reproduction](../test_output/srcOrbiter/goce-100-epochs-20261215/README.md) · [Six-rank replay](../test_output/srcOrbiter/goce-100-epochs-20261215/replay/replay-metrics.json)

**Campaign complete.** All 100 six-rank cases exited successfully and passed the force-output audit. The 1,000-iteration final force samples differed from the 800-iteration samples by 0.451% median and 1.596% maximum in along-track magnitude. Median within-run Monte Carlo standard error is 0.053 µm/s². Mean modeled deceleration is 13.506 µm/s². The AMPS minus EGG mean difference and RMSE are −0.461 and 1.430 µm/s² against X pair 1–4, and −0.978 and 1.655 µm/s² against X pair 3–6. The comparison retains native Level 1b instrument bias and non-drag terms. [Per-epoch results](../test_output/srcOrbiter/goce-100-epochs-20261215/comparison.csv) · [Summary statistics](../test_output/srcOrbiter/goce-100-epochs-20261215/summary.csv) · [Time series](../test_output/srcOrbiter/goce-100-epochs-20261215/comparison-time.pdf) · [Agreement and density dependence](../test_output/srcOrbiter/goce-100-epochs-20261215/comparison-agreement.pdf)

The relative-error figure shows 100 × (AMPS − EGG) / EGG at each epoch for both sensitive X pairs. Both series are available in the per-epoch CSV. [Relative error figure](../test_output/srcOrbiter/goce-100-epochs-20261215/comparison-relative-error.pdf) · [Per-epoch CSV](../test_output/srcOrbiter/goce-100-epochs-20261215/comparison.csv)

The combined GOCE runtime deck uses `-case epoch-NNN` to select an epoch. The 100 cases carry their original upstream velocity, neutral temperature, species densities, time-step reference speed and seed. All cases share the DRIA wall settings and iteration limit. The AMPS parser matched every resolved case to its original deck, and a short six-rank run verified the inflow, wall settings and seed for `epoch-042`. [Combined runtime input](../input/goce-flight/flight.in) · [UTC epoch table](../input/goce-flight/epochs.csv)

### Shared NRLMSIS species table

**2026-12-15.** GOCE and the two-species sphere nightly test now select the `_NRLMSIS` entries in the shared species table. The seven masses are binary64-identical to their values in both former private catalogs. The nominal entries used by other applications retain their original values. Across all 100 GOCE cases, the runtime deck changes only the species labels. [Shared species data](../input/species.input) · [GOCE build input](../input/goce-flight.conf) · [Sphere test input](../input/test/sphere-drag-two-species.conf)

The two nightly cases each exited successfully on eight MPI ranks. All 13 checks passed, including exact agreement between the reported masses and the shared table. The local default Python lacks NumPy. The check passed with the system Python first on `PATH` using `PATH=/usr/bin:/bin:$PATH OPENBLAS_NUM_THREADS=1 make test_Sphere-drag-two-species_check`. [Nightly report](../test_output/srcOrbiter/shared-nrlmsis-species-gvq6se4d/nightly/run_test_Sphere-drag-two-species/species-sum-check.report)

A fresh GOCE build from `f2e39ac` with the staged inputs used GNU 9.4.0, Open MPI 4.0.3 and OpenMP disabled. The command `OMP_NUM_THREADS=1 mpiexec -n 6 --bind-to none ../amps -i ../input/goce-flight/flight.in -case epoch-042` completed with seed `2013102842` and a 1,000-iteration final sample. The replay matched the archived inflow, DRIA settings and sample schedule. Along-track deceleration was 15.918 µm/s² versus 15.876 µm/s² in the archived run, a shift of 0.0414 µm/s² (0.261%). The estimated force-sampler standard error projected along-track was 0.060 µm/s² in each run. [Replay audit](../test_output/srcOrbiter/shared-nrlmsis-species-gvq6se4d/goce/epoch-042/catalog-replay-audit.json) · [Build log](../test_output/srcOrbiter/shared-nrlmsis-species-gvq6se4d/goce/build-goce.log)

### GOCE epoch-042 nightly regression

The mesh-geometry nightly suite on `passion` runs the 28 October 2013 19:55:12 UTC case on eight MPI ranks (four in a local default run) with OpenMP disabled. Run it from a configured AMPS tree with `make test_GOCE-flight-epoch-042`. The run directory carries a copy of the flight deck, plus the NASTRAN mesh in the case subdirectory. AMPS loads the mesh there after the nightly runner moves the directory out of its compile lane. `MPIRUN` selects the launcher; there are references for four and eight ranks. [Nightly entry](../MakefileTest/Table) · [Flight input](../input/goce-flight/flight.in)

`make` reads the generated `Makefile.test`. After a Table edit, regenerate the test makefiles with `table_parser`, as `Config.pl -install` does. Use `make -s test_manifest | rg GOCE-flight-epoch-042` to confirm the configured checkout lists the target.

**2026-12-16.** The Table entry now follows the layout of the other drag tests and uses no Python. The case runs with `${MPIRUN}`, which may be `mpirun -np 4` (the local default) or `mpirun -np 8` (the passion nightly). The Check compares four outputs with `DiffNum.pl` (default tolerances: relative 1e-12, absolute 1e-30), as the other AMPS tests do: `drag-coefficient-test.dat`, `test_Orbiter_Drag_Coefficient.dat`, `test_Orbiter.dat` and the final-sample surface data `amps.cut-cell.surface-data.out=6.dat`. The references are `output/test_GOCE/<file>.ref_np<N>` for N = 4 and 8, with the surface data gzipped; N is the number of `PT/thread=*.log` files of the run. They are the output of 2026-12-16 runs of the uncommitted tree on top of `d78338a` (GNU 9.4.0, Open MPI 4.0.3, OpenMP off). At each rank count a second rundir and run wrote byte-identical files. A run on another number of ranks finds no reference and fails. Cd is 3.341894788 ± 0.012543712 on 4 ranks and 3.334541381 ± 0.012518908 on 8 ranks (0.41 combined standard errors apart). The 8-rank Cd agrees with the 100-epoch campaign run at revision `2e0c7662aae0` (3.314331458 ± 0.012481957, 6 ranks) within 1.14 combined standard errors, the 4-rank Cd within 1.56. The removed `srcOrbiter/test/goce_epoch_check.py` also checked the species masses and force sums; the Sphere-drag-two-species test covers those. [Nightly entry](../MakefileTest/Table) · [References](../output/test_GOCE)

The compile target uses AMPS's `LINK_SWMF_SHARED_LIB=on` option so the MPI Fortran linker resolves the SWMF solver dependencies. GNU 9.4.0 and Open MPI 4.0.3 built executable SHA-256 `b6803198068523fa65853aba1d8eb0f54ea7eef02a77b8d30eca71408f3b4797` using `make test_GOCE-flight-epoch-042_compile TESTCOMPILEJOBS=12`. The nightly configuration check passed, the nightly plan selected the test, and all 28 Table and makefile-runner unit tests passed. [Build log](../test_output/srcOrbiter/goce-epoch-042-nightly-lane-annOI1qC/final-build.log)

**2026-12-15.** The nightly runner moved the Fortran-linked executable and case inputs to a separate workspace. The generated run and check targets exited successfully. All 12 checks passed, the result file was empty, and the nightly result collector classified the test as PASS. Relative-flow drag was 15.929084 mN against 15.884888 mN in the archived run. The 0.04420 mN difference met the 0.3387 mN regression limit. [Check log](../test_output/srcOrbiter/goce-nightly-fortran-run-rsEupzoA/run_test_GOCE-flight-epoch-042/check.log) · [Force record](../test_output/srcOrbiter/goce-nightly-fortran-run-rsEupzoA/run_test_GOCE-flight-epoch-042/epoch-042/PT/plots/force.json)

**2026-12-18.** The overnight GNU runner on `passion` built AMPS
`129238f` and completed the eight-rank solver run. Its `Check` step
failed because the runner had fetched SWMF_data `8adf192` at 20:01 CST
on 17 December. That revision lacks `PT/AMPS/data/output/test_GOCE/`.
The reference commit `dec9a4f` was pushed at 20:41 CST and adds four
reference files at each supported rank count. The collector reported
“output not produced” for the first missing reference path. The
solver produced all four calculated files, with 289,478 surface hits
and Cd 3.334541381 in the final 1,000-iteration sample.

All four archived outputs match the committed eight-rank references
byte for byte after decompressing the surface reference. An isolated
replay of the nightly `Check` target reproduced the missing-reference
failure against the older data. It wrote an empty difference file
when given the `dec9a4f` references. The overnight result and its
checkouts were preserved. The nightly bootstrap refreshes its
SWMF_data checkout at the start of each run.
[Bootstrap log](../test_output/srcOrbiter/goce-epoch-042-nightly-audit-20261218-pRBcTUto/nightly-bootstrap.log)
· [Archived result](../test_output/srcOrbiter/goce-epoch-042-nightly-audit-20261218-pRBcTUto/nightly-original.json)
· [Replayed check](../test_output/srcOrbiter/goce-epoch-042-nightly-audit-20261218-pRBcTUto/present-refs/check.log).

A full local run of `cf3546d` with `MPIRUN="mpirun -np 8"` passed at
14:38 CST using the `dec9a4f` references and the same `flight.in` and
`goce.bdf` bytes. The replay used the GCC 9.4 and Open MPI 4.0.3 build
from the attribute regression below, with OpenMP disabled. All four
checked files and all seven native force and component samples were
byte-identical to the overnight outputs. The final relative-flow drag
was 15.981749886 mN. [Local check](../test_output/srcOrbiter/goce-epoch-042-nightly-audit-20261218-pRBcTUto/current/check.log)
· [Exact file comparison](../test_output/srcOrbiter/goce-epoch-042-nightly-audit-20261218-pRBcTUto/current/exact-comparison.log).

### GOCE 50-epoch comparison

**2026-12-16.** The 28–29 October 2013 comparison uses the midpoints of 50 equal 3,456-second UTC bins, from 28 October 00:28:48 to 29 October 23:31:12 UTC. The ESA measurements, orbit, attitude, and NRLMSIS 2.1 inflow were evaluated at the new times. All 50 cases matched their per-epoch inputs after mapping to the shared NRLMSIS species names. All 33 contributing EGG granules had zero product-error, gap and processing flags. The single deck selects cases `epoch50-001` through `epoch50-050` with `-case`. Rank seeds are distinct across all 300 rank initializations and from the original campaign. [Combined input](../input/goce-flight/flight-50.in) · [Epoch table](../input/goce-flight/epochs-50.csv) · [Preflight results](../test_output/srcOrbiter/goce-50-epochs-20261216/input-preflight.json) · [Input audit](../test_output/srcOrbiter/goce-50-epochs-20261216/input-audit.json)

The run uses the verified GOCE nightly executable with the existing force-free mover, 400 K DRIA wall and 0.82 energy accommodation. Each case uses six MPI ranks with OpenMP disabled and takes its final force from 1,000 sampling iterations. The comparison uses the same two EGG Level 1b estimates. The plotting code uses the UTC timestamps directly and evaluates the midpoint integral with the campaign's bin width. It reproduces the 100-epoch summary with that campaign's 1,728-second bins. [Run manifest](../test_output/srcOrbiter/goce-50-epochs-20261216/run-manifest.json)

**Campaign complete.** All 50 six-rank cases exited successfully and passed the force-output audit. The median and maximum absolute changes in along-track deceleration from the preceding 800-iteration sample were 0.500% and 1.667%. The median estimated along-track sampling error was 0.0525 µm/s². Mean modeled deceleration was 13.592 µm/s². AMPS minus EGG mean differences and RMSE were −0.350 and 1.646 µm/s² for X pair 1–4, and −0.864 and 1.797 µm/s² for X pair 3–6. The observation series retains Level 1b instrument bias and non-drag acceleration. [Per-epoch results](../test_output/srcOrbiter/goce-50-epochs-20261216/comparison.csv) · [Summary table](../test_output/srcOrbiter/goce-50-epochs-20261216/summary.csv) · [Time series](../test_output/srcOrbiter/goce-50-epochs-20261216/comparison-time.pdf) · [Relative error](../test_output/srcOrbiter/goce-50-epochs-20261216/comparison-relative-error.pdf) · [Agreement and density dependence](../test_output/srcOrbiter/goce-50-epochs-20261216/comparison-agreement.pdf)

### GOCE 50-case two-orbit input

**2026-12-16.** Native ESA reduced-dynamic positions and Earth-rotation records define the interval from 28 October 21:02:20.192835 UTC to 29 October 00:00:00 UTC. The start matches the end's inertial argument of latitude, measured from the northbound equator crossing, two revolutions earlier. The elapsed time is 10,659.807165 s. The separate deck contains 50 uniform epochs including both endpoints, about 217.547085 s apart, with cases `two-orbits-001` through `two-orbits-050`. Each epoch uses newly evaluated NRLMSIS inflow and the same GOCE geometry and DRIA settings. [Separate input](../input/goce-flight/flight-two-orbits-50.in) · [Orbit and source receipt](../test_output/srcOrbiter/goce-two-orbits-50-20261216/orbit-grid.json) · [Epoch table](../test_output/srcOrbiter/goce-two-orbits-50-20261216/epochs.csv)

All 50 case inputs matched their orbit, atmosphere and observation receipts. The two endpoint cases passed six-rank startup and produced their first 25-iteration force samples in shortened verification runs. The production deck retains the full sampling schedule. The original two-day 50-case input and epoch table regenerated byte for byte after the shared preparation changes. [Preparation script](../studies/spacecraft_drag/flight/goce_two_orbits.py) · [Input preflight](../test_output/srcOrbiter/goce-two-orbits-50-20261216/input-preflight.json)

The full campaign uses the verified GOCE nightly executable, six MPI ranks per case, and three concurrent cases. The common `flight.in` selects each of the 50 cases. For this endpoint-inclusive grid, the velocity-difference diagnostic uses trapezoidal integration with the actual UTC intervals. [Campaign and reproduction](../test_output/srcOrbiter/goce-two-orbits-50-20261216/README.md) · [Run manifest](../test_output/srcOrbiter/goce-two-orbits-50-20261216/run-manifest.json)

**Campaign complete.** All 50 cases exited successfully and passed the input, sampling and force checks. The initial launcher received SIGTERM after 24 verified cases. The resumed run retained those 24 results, archived the three interrupted attempts and assigned unfinished cases to the next available worker. The median and maximum absolute changes from the preceding 800-iteration sample were 0.480% and 1.295%. The median estimated sampling error was 0.0522 µm/s². Mean modeled along-track deceleration was 13.177 µm/s². The AMPS minus EGG mean difference and RMSE were −0.450 and 1.644 µm/s² for X pair 1–4, and −0.970 and 1.837 µm/s² for X pair 3–6. The EGG Level 1b series retains instrument bias and non-drag acceleration. [Run audit](../test_output/srcOrbiter/goce-two-orbits-50-20261216/run-audit.json) · [Per-epoch values](../test_output/srcOrbiter/goce-two-orbits-50-20261216/comparison.csv) · [Summary table](../test_output/srcOrbiter/goce-two-orbits-50-20261216/summary.csv) · [Time series](../test_output/srcOrbiter/goce-two-orbits-50-20261216/comparison-time.pdf) · [Relative error](../test_output/srcOrbiter/goce-two-orbits-50-20261216/comparison-relative-error.pdf) · [Agreement plot](../test_output/srcOrbiter/goce-two-orbits-50-20261216/comparison-agreement.pdf)

### GOCE scattering model comparison proposal

**Review disposition, 2026-12-16.** Start with DRIA, diffuse, Maxwell and CLL on the existing build. Use four schema 1 decks, a 20-job pilot and a precision decision before extending to the 50 epochs. D1 includes a separate diagnostic for momentum transfer. D2 adds partial CLL. A later single deck keeps `-case` for the epoch and adds `-wall`. The pilot and the new kernels are pending. [Revised plan](#implementation-and-comparison-plan-for-goce-surface-scattering) · [Measurement and budget](#run-matrix-and-budget) · [Review bundle](../test_output/srcOrbiter/goce-gsi-review-20261216-WffjOICR/GOCE-surface-review.zip).

**File availability.** This status log records Orbiter development. [LOG.md](LOG.md) describes the original GOCE run and its data sources. Links into `studies/spacecraft_drag/` and `test_output/` refer to local workspace material. The review bundle includes the plan, example inputs, layout checks and the archive audit script. Recomputing the archive statistics requires the original local runs.

**2026-12-16, source review at `4238650`.** No new flight runs. I projected each species' final `force_N` from the [two-orbit campaign](../test_output/srcOrbiter/goce-two-orbits-50-20261216/) onto `-along_grf` and divided by `mass_kg` from the corresponding `conditions.json`. At all 50 epochs the sum reproduced the [tabulated deceleration](../test_output/srcOrbiter/goce-two-orbits-50-20261216/comparison.csv) within 10⁻⁸ µm/s². The ratios of the species means to the total mean were 58.95% for O and 38.10% for N₂. Their bulk kinetic energies in the wall frame, ½mU², were 5.07–5.11 and 8.87–8.94 eV respectively. Individual impacts also sample the thermal velocity distribution.

**First comparison with existing [AMPS kernels](../src/models/surface/Surface_particle_interaction.cpp).** Repeat the [50 epochs](../input/goce-flight/flight-two-orbits-50.in) with the same atmosphere, geometry, attitude, 400 K wall, six ranks and sampling schedule. Include fully diffuse reflection and two controls that agree with DRIA in mean translational energy loss in the high-energy limit. These controls are choices for a sensitivity test and have no GOCE material calibration.

| Runtime model | Proposed inputs | Conditional mean outgoing translational energy for incident energy E |
|---|---|---|
| `dria` (existing baseline) | Convention A, α_E = 0.82, high-energy accommodation (4α_E − 1)/3 = 0.76 | 0.24 E + 1.64 k_B T_w |
| `diffuse` | Full thermal accommodation | 2 k_B T_w |
| `maxwell` | Diffuse probability 0.76 | 0.24 E + 1.52 k_B T_w |
| `cll` | Normal energy α_n = 0.76, tangential momentum σ_t = 1 − √0.24 ≈ 0.510102 | 0.24 E + 1.52 k_B T_w |

The CLL control sets tangential energy accommodation σ_t(2 − σ_t) equal to α_n and chooses the branch with forward mean tangential velocity. Maxwell and CLL thus match each other's mean outgoing energy at every incident velocity. DRIA uses a flux Maxwellian with mean energy 2 k_B T_r, giving a finite difference of 0.12 k_B T_w (0.00414 eV at 400 K) from both controls. The angular and speed distributions still differ.

**What the contrasts measure.** No D1 contrast isolates an angular effect. For fixed incident tangential velocity \(\mathbf v_{i,t}\), the Maxwell mean outgoing tangential velocity is \(0.24\mathbf v_{i,t}\). Forward CLL gives \(\sqrt{0.24}\mathbf v_{i,t}\). DRIA and fully diffuse reflection both have zero mean outgoing tangent in the wall frame. Thus even the mean-energy-matched Maxwell and CLL controls differ in shear and can differ in normal impulse. DRIA and diffuse differ in outgoing energy and normal recoil with the same cosine direction law. Subsequent hits can change the incident population. Report the joint changes and the component forces. A momentum-matched experiment would require a separately specified incidence, gas and temperature domain.

Verify normal pressure, shear, energy and outgoing angles with O and N₂ beams at normal, oblique and grazing incidence before interpreting the spacecraft forces.

**Extensions for the surface library.**

* [Lord's partially diffuse CLL](https://sparta.github.io/doc/surf_collide.html) separates the angular spread from the energy law. Compare at fixed energy settings against SPARTA `cll partial` on a plate, including the cosine angular limit.
* [SESAM and Walker](https://doi.org/10.1016/j.asr.2022.05.064) describe oxygen coverage. SESAM mixes accommodation coefficients. Walker mixes the drag coefficients for clean and covered surfaces. Keep these procedures separate and document the transfer uncertainty from NRLMSISE-00 to NRLMSIS 2.1.
* [3D-RAW](https://doi.org/10.1021/acs.jpcc.5c01627) models roughness and trapping for O on FEP and Alodine-coated aluminum. [Diffuse-CLL](https://doi.org/10.1016/j.ast.2025.111550) has O–silica data. [VGET](https://doi.org/10.1007/s12567-025-00658-z) treats incidence-dependent impulsive scattering and thermal desorption, but the published Ar surrogate needs separate N₂ evidence. All 300 triangles in [goce.bdf](../input/goce-flight/goce.bdf) have property ID 1. Material-specific flight predictions need an independent coating map and applicable gas–material parameters.

The [input generator](../studies/spacecraft_drag/flight/goce_interval.py), [force audit](../studies/spacecraft_drag/flight/goce_snapshot_compare.py) and [plots](../studies/spacecraft_drag/flight/plot_goce_interval.py) currently assume DRIA for the interval. Extend them to record and check each model and its parameters. Report paired changes in drag area and along-track deceleration with independent seed replicates, and separate residuals against each EGG pair. The pair means differ by 0.520 µm/s². Resolve bias, non-drag accelerations and atmospheric uncertainty before attributing residuals to a surface law.

## Implementation and comparison plan for GOCE surface scattering

**Proposal of 2026-12-16, AMPS `4238650283882c961e3404f7bd83584f87d96ed7`.** The question for the paper is how much the predicted along-track acceleration changes when the reflected direction, speed distribution or surface coverage changes at fixed inflow and spacecraft state. A second question is whether independent data resolve any of those changes. The first can be answered with the current GOCE inputs. The second needs additional measurements and uncertainty estimates. The executable, reference solutions and archived flight runs are unchanged.

**Recommended first delivery, D1.** Leave the existing solver and input grammar in place. Generate one schema 1 deck per wall law for each selected replicate. Use the same 50 `two-orbits-NNN` cases as the archived DRIA run. The examples for [dria](../test_output/srcOrbiter/goce-gsi-review-20261216-WffjOICR/flight-dria.in), [diffuse](../test_output/srcOrbiter/goce-gsi-review-20261216-WffjOICR/flight-diffuse.in), [maxwell](../test_output/srcOrbiter/goce-gsi-review-20261216-WffjOICR/flight-maxwell.in), [cll](../test_output/srcOrbiter/goce-gsi-review-20261216-WffjOICR/flight-cll.in) cover one replicate. In a separate, empty run directory per selection, use the recorded executable and an absolute deck directory, with `goce.bdf` present in the working directory. A CLL example follows.

```bash
mpiexec -n 6 "$amps" -i "$decks/flight-cll.in" -case two-orbits-042
```

* **D1a, total forces.** Pass the law and coefficients from [goce_two_orbits.py](../studies/spacecraft_drag/flight/goce_two_orbits.py) through [goce_interval.py](../studies/spacecraft_drag/flight/goce_interval.py) to [wall_block](../studies/spacecraft_drag/flight/goce_snapshot.py). The combined writer currently fixes DRIA. Replace the entire common physics block. Allocate distinct rank seeds across all jobs. Keep a per-law, per-replicate root with `flight.in`, `epochs.csv`, conditions, build receipt and isolated case directories. The same epoch names can be reused safely across roots.
* **Audit before comparing.** [evaluate](../studies/spacecraft_drag/flight/goce_snapshot_compare.py) currently assigns DRIA to every case except one literally named `diffuse`. Pass the wall identifier and its full expected parameter set explicitly from the run manifest to the runner, audit and plots. Verify the input hash and all species names, models, temperature, coefficients at the echo precision in `drag-coefficient-test.dat`, and the corresponding fields in `force.json`. The JSON contains the model names and wall temperature but omits individual accommodation coefficients. Test swapped decks, stray coefficients and wrong case names.
* **D1b, mechanism.** Add the minimal diagnostic described below alongside D1a. The first total-force comparison can proceed with the existing executable. Exact component results require an instrumented build. Match the baseline with the same inputs and seeds, verify total and species forces, sample windows, hit counts and unchanged random draws, then produce matched component results. Count such replays separately. If this build qualifies before the full grid, use it consistently for all four laws after the unchanged-build pilot and recheck pilot cases. Avoid counting identical seeded replays as independent runs.

[Model implementation](#1-model-implementation) · [Input and CLI](#2-input-and-cli) · [Parameter acquisition](#3-parameter-acquisition) · [Comparison study](#4-comparison-study) · [Deliveries](#5-deliveries-and-review)

### 1. Model implementation

#### Production path and scope

The [GOCE build](../input/goce-flight.conf) injects seven neutral species, disables gas–gas collisions and uses `ForceFreeCutSurface`. This is a collisionless particle calculation of spacecraft drag. It can test wall laws used in DSMC. A comparison here cannot establish their validity in a collisional hypersonic shock layer.

1. Preserve the mover and the [wall callback](main.cpp) `SurfaceBoundaryCondition → DragCoefficientTest::ParticleSurfaceInteractionProcessor_TEST → Surface::ParticleInteractionProcessor`. The surface library samples the outgoing particle in the wall frame. The callback alone accumulates body momentum rate \(m w(\mathbf v_i-\mathbf v_r)/\Delta t\), using the local time step and corrected statistical weight. Keep all subsequent resolved intersections.

   **D1b force split.** In `main.cpp`, immediately after computing the per-hit body force contribution \(\mathbf q=mw(\mathbf v_i-\mathbf v_r)/\Delta t\), accumulate \(\mathbf q_n=(\mathbf q\cdot\mathbf n)\mathbf n\) and \(\mathbf q_t=\mathbf q-\mathbf q_n\) per species and thread. Reduce in `Orbiter.cpp`, normalize by the same sample length and reset with the existing sums. Write per-species and total vectors in N to a separate `PT/plots/force-components.jsonl` keyed by output number. Check vector closure against `force-history.jsonl` within a summation bound based on absolute contributions, and project both components on the flight direction. Verify zero tangential impulse for specular reflection on a plate and the expected mean shear for the four controls. A single global normal cannot recover the split. The 152 nodal values in the archived surface output interpolate data from 300 faces.

   **Energy convention.** For each impact `main.cpp` adds \(mw(|\mathbf v_r|^2-|\mathbf v_i|^2)/(2\Delta t A_f)\) to the gas species' `EnergyTransferRate` on the hit triangle of area \(A_f\). [SurfaceDataOrbiter.cpp](SurfaceDataOrbiter.cpp) interpolates these rates to nodes and divides by `PIC::LastSampleLength`. The resulting `EnergyTransferRate[s=…]` columns in `PT/plots/amps.cut-cell.surface-data.out=<n>.dat` are in W/m². Positive values mean the gas gains translational kinetic energy. For these stationary, nonreacting walls its negative is the wall gain from this channel. For integral power sum the per-hit rates before division by area and interpolation, then normalize by sample length and write gas power in W with the D1b vectors.

2. Extend [SurfaceDefinitions.dfn](../src/models/surface/SurfaceDefinitions.dfn), [Surface.h](../src/models/surface/Surface.h), [Surface.cpp](../src/models/surface/Surface.cpp), the [scattering kernels](../src/models/surface/Surface_particle_interaction.cpp) and [runtime input](../src/models/surface/Surface_runtime_input.cpp). Preserve codes 0–8, aliases and species defaults for legacy builds. Centralize model names, valid keys, units, ranges, wall-temperature dependencies, parameter validation and output formatting. Use separate source files for complex kernels. Keep atmospheric inputs in Orbiter and pass resolved physical quantities to the library.
3. Define \(\mathbf n\) outward into the gas, \(v_{i,n}<0\), \(v_{r,n}>0\), \(\theta_i=\arccos(-\hat{\mathbf v}_i\cdot\mathbf n)\). Use m/s, kg, K, Pa, J per particle and radians internally. Convert labeled degrees and energy units once. Handle normal incidence without assigning a preferred azimuth to an isotropic surface. Test grazing incidence and rotation of the tangent basis. Reject nonfinite values, invalid sampling probabilities and out-of-domain coefficients. Count attempted draws, failed draws, internal bounces, trapping and any inconsistent moment solutions. A numerical guard that terminates a sampler must produce a failed run with its inputs preserved.
4. Keep single-impact scattering, equilibrium surface coverage and spacecraft-level force mixing as separate operations. The proposed immediate re-emission models conserve particle number. The existing `adsorption` case removes a particle permanently. True residence times, reactions such as O + O → O₂ and erosion would require a surface inventory, species and energy budgets, delayed sources and a consistent surface history across epochs. Exclude them from the independent steady snapshots.

#### Missing models and independent checks

| Order and proposed name | Production algorithm and required inputs | Decisive verification |
|---|---|---|
| 1. `cll_partial` | Sample the speed using CLL with equal normal and tangential **energy** accommodation \(a\). For the forward CLL branch use AMPS \(\sigma_t=1-\sqrt{1-a}\). Resample direction with Lord's angular law at eccentricity \(e\), retaining speed. Require `translational_energy_accommodation` in [0,1] and `eccentricity` in [0,1). | Integrate the normalized angular kernel independently at each incidence. Check angular marginals, azimuth, conditional speed moments, equilibrium flux and reciprocity against the primary formula. At \(e=0\), \(F(\cos\theta_r)=\cos^2\theta_r\). At \(a=1,e=0\) recover the thermal diffuse distribution. At fixed \(a\) the speed distribution must be independent of \(e\). |
| 2. `sesam_dria` | At each epoch compute the oxygen speed ratio, pressure and sticking factor using the selected SESAM formulation. Compute coverage once, then \(\alpha_{\mathrm{eff},s}=(1-\theta)\alpha_{\mathrm{clean},s}+\theta\alpha_{\mathrm{covered},s}\). Convert to the documented accommodation convention and call the corresponding verified diffuse kernel. | An independent high-precision implementation reproduces published reference states, clean and saturated limits, and all seven resolved values. Test unit conversion and stable limiting forms of exponentials. Reject a missing convention or incompatible atmosphere. |
| 3. `walker` analysis | Run complete clean and oxygen-covered cases at the same state. Form \(C_D A=(1-\theta)(C_D A)_{\rm clean}+\theta(C_D A)_{\rm covered}\) with a common reference convention. Preserve both estimates, weights and propagated uncertainty. Use separate DRIA and CLL parameterizations. | Verify limiting weights, mass fractions and the two weighted results independently. Drawing a new surface state at every hit can change multiple-reflection paths. Treat such a model as a separate hypothesis. |
| 4. `vget` | Use incident angle in degrees for the measured thermal branch probability. For thermal desorption sample the documented thermal flux. For the impulsive branch use the specular direction and the soft-sphere energy loss at deflection \(180^\circ-2\theta_i\). | Test branch frequencies, projected impulse, conditional speed, nonnegative energy and the two-body momentum and energy equations independently of the published reduced expression. Reproduce the source beam cases first. |
| 5. `impulsive_td` | Mix a fitted impulsive angular and speed distribution with a thermal-desorption channel. Store the probability function, peak angle, polar and azimuthal widths or powers, speed law, energy loss and gas–material domain. Specify any internal energy partition separately. | Integrate the joint flux with its solid-angle Jacobian, recover both pure branches and compare time-of-flight spectra and out-of-plane flux at reserved beam angles. Compare the individual component laws with SPARTA where definitions coincide. |
| 6. `dcll` | Implement the published diffuse–CLL velocity sampling and scaling for O on amorphous silica. Acquire the complete algorithm, fitted coefficients, their dependence on incidence and incident energy, and applicability domain before fixing its keys. | Reproduce the authors' angular flux and energy results at documented settings. A random choice between ordinary diffuse and CLL has a different definition and would need its own name and tests. |
| 7. `raw3d` | Sample the illuminated distribution of microscopic surface normals, apply the local interaction, potential-well and escape rules, including shadowing, trapping and further microscopic impacts. Preserve the orientation convention for anisotropy. | Check normalization, smooth-surface limit, rotation, escape and trapping fractions, angular flux and energy transfer. Check internal bounce convergence. Transfer only the net incident-to-final impulse to the macroscopic triangle. |

For Lord, compare with [the 1995 paper](https://scixplorer.org/abs/1995PhFl....7.1159L/abstract), [SPARTA documentation](https://sparta.github.io/doc/surf_collide.html) and [its CPU sampler](https://github.com/sparta/sparta/blob/master/src/surf_collide_cll.cpp). Pin a source revision and compiler for the external run. The inspected CPU sampler requires equal energy coefficients for `partial` and excludes \(e=1\). SPARTA's `acc_t` corresponds to \(\sigma_t(2-\sigma_t)\) in AMPS on the forward branch. Check angular normalization and detailed balance separately before claiming equivalence. A cosine direction at incomplete accommodation does not imply the same speed distribution as AMPS DRIA.

### 2. Input and CLI

#### What changes

[Schema 1](../src/INPUT_FILE.md#11-named-case-overlays) already supports model selection in the [plate deck](../input/test/flat-plate-scattering.in) and epoch selection in the [flight deck](../input/goce-flight/flight-two-orbits-50.in). The current [generic reader](../src/general/input/amps_input.h) resolves one direct set of named cases, merges matching subblocks recursively and rejects nested cases. The surface parser selects one law for all species and reads separate coefficients for each. Changing only `model` on top of common DRIA parameters would leave stale keys. The proposal gives each law a complete, isolated parameter block.

**Deferred single-file interface, D3.** Keep the existing `-case` selector for the named case in both schemas. In the GOCE flight decks this remains the epoch. Use `-wall` or `--surface-model` for a named wall configuration. This retains the existing case-overlay mechanism and the meaning of every existing flight command. The plate deck continues to give its cases its own names. The proposed schema 2 commands below require a future build.

```bash
"$amps" -i "$deck" --list-cases
"$amps" -i "$deck" --list-walls
mpiexec -n 6 "$amps" -i "$deck" --check-all
mpiexec -n 6 "$amps" -i "$deck" -case two-orbits-042 -wall cll --check-input
mpiexec -n 6 "$amps" -i "$deck" -case two-orbits-042 -wall cll
```

Only the wall argument changes when selecting `dria`, `diffuse`, `maxwell`, `cll`, `partial-cosine`, `partial-lobe` or the optional `specular` diagnostic. Two wall names may use the same kernel. Retain the current input and case aliases. Reject a wall option on schema 1 with an explicit diagnostic such as `-wall requires schema 2. Select a schema 1 wall deck with -i.` Reject a missing wall on a multi-wall deck. The launcher handles replicate numbering and seed allocation. The minimal interface needs neither `-epoch` nor `-replicate`. `epoch-042` from the 100-point flight deck differs from `two-orbits-042`.

[Future one-file example](../test_output/srcOrbiter/goce-gsi-review-20261216-WffjOICR/flight-gsi.example.in) · [Source of all 50 cases](../input/goce-flight/flight-two-orbits-50.in). This abbreviated example shows a single selection. The complete example has seven named wall settings with explicit coefficients where required.

```text
#begin application: orbiter
  schema = 2
  #begin run
    iterations = 1575
    required_mpi_ranks = 6
  #end run
  #begin wall: cll
    seed_offset = 900
    #begin physics: gas_surface_interaction
      model = cll
      wall_temperature_k = 400.0
      #begin species: O_NRLMSIS
        normal_energy_accommodation = 0.76
        tangential_momentum_accommodation = 0.5101020514433644
      #end species
      ! Six more explicit species blocks in the complete file.
    #end physics
  #end wall
  #begin case: two-orbits-001
    #begin upstream
      velocity_m_s = -7813.862601882066, -229.5953266785922, 1.312513834766244
      temperature_k = 1016.495266506999
      ! Seven number-density blocks in the complete file.
    #end upstream
    #begin time_step
      characteristic_speed_m_s = 11000
    #end time_step
    #begin run
      seed = 2013103400
    #end run
  #end case
#end application
```

#### Parameter keys for schema 2

Preserve all [existing species keys](../src/models/surface/Surface_runtime_input.cpp). For example, `maxwell` uses `accommodation` for the diffuse probability, `dria` uses `energy_accommodation` in convention A, and `cll` uses `normal_energy_accommodation` plus `tangential_momentum_accommodation`. A coefficient with a similar name in another law has no implicit conversion. Proposed additions follow.

| Scope | New settings and checks |
|---|---|
| `cll_partial` | One `translational_energy_accommodation` and one `eccentricity` per species. Reject a separate tangential momentum input in this mode. |
| `sesam_dria` | Store `formulation`, `oxygen_species`, `transition_temperature_k`, `adsorption_energy_ev`, `initial_langmuir_pa_inv` and `final_langmuir_pa_inv` in a common `coverage` block within the selected physics block. Bind clean and covered values to each gas and material. Read the current oxygen density, relative speed and gas temperature from the selected epoch. Write the computed pressure, sticking factor, coverage and effective coefficients to the receipt. |
| Walker | The deck supplies named clean and covered wall cases. The analysis manifest references both names, oxygen species, coverage law and its `langmuir_pa_inv`. Resolve both cases at identical epochs. Keep the derived result out of the per-impact model list. |
| `vget` | Require `thermal_fraction_intercept`, `thermal_fraction_slope_per_deg`, `mass_ratio`, `internal_energy_fraction` and the validity interval. Check the full angular domain for valid probabilities, radicands and outgoing energy. |
| `impulsive_td` and `dcll` | Identify an exact published parameterization by version. Store numerical coefficients or tables in named subblocks in the same file with units and validity bounds. For an impulsive lobe specify the polar peak, angular powers, speed spread, thermal fraction and the chosen speed law. Freeze each exact key set after auditing its equations. Reject arbitrary coefficient lists, undocumented interpolation and extrapolation. |
| `raw3d` | Bind `roughness_a`, `roughness_b`, `normal_energy_accommodation` and `well_depth_kj_mol` to a specific material and gas. Include an orientation reference where the selected formulation requires it. |

#### Resolution and validation contract

1. In [main.cpp](main.cpp) and [OrbiterRuntimeInput](OrbiterRuntimeInput.cpp) retain the current no-input, plate and schema 1 paths. For schema 2 partition direct `case` and `wall` children into two temporary containers. In the wall container alone map `wall` to `case`, preserving source locations. Apply `AMPS::Input::ResolveCase` independently to both. Leave the shared grammar unchanged.
2. Keep schema, iteration count and required rank count common. The selected wall supplies a seed offset and one complete gas–surface physics block. The case supplies inflow, characteristic speed and base seed. Join only disjoint fields. Reject nested selectors, stale parameters, duplicate or unknown names or keys, missing required selectors and cross-axis overrides. A fixed-inflow deck can use common flow and `-wall` alone.
3. Retain the existing canonical-input MPI agreement check and species validation. Verify both selections and the final seed collectively. Report file, line, wall, case, species and offending key when available. Reject inconsistent configurations across ranks before injection. Preserve existing output contracts and add a separate receipt with resolved parameters, units, hashes and seed map. Full transactional installation, provisioning external tables and stronger digest checks can be reviewed independently when needed.
4. `--list-cases` and `--list-walls` report valid names. `--check-input` prints one resolved configuration. `--check-all` checks the Cartesian product and seed uniqueness without running the mover. Test missing, repeated and incompatible options. These are later convenience features. The D1 launcher checks its own manifest without them.
5. For **this campaign**, reject any requested rank count other than six before dispatch, check actual communicator size with a six-process launcher preflight, use the same launch configuration for the jobs and reject outputs with any other size or more than one thread per rank. Schema 2 also checks `required_mpi_ranks` against the running communicator before injection. Keep existing independent nightly rank settings. A different flight grid or layout requires a new seed manifest.
6. The review examples use base seed `2013103400 + 6*(epoch_index-1)` and offsets increasing by 300 per wall. Schema 1 stores the resulting run seed directly. Schema 2 adds the wall offset in checked 64-bit arithmetic. Enumerate the existing per-rank rule across the entire manifest, reject overflow or collisions and reserve fresh disjoint ranges for every further replicate. DRIA replicate 1 preserves the archived sequence.
7. **Subsequent material extensions.** Only when required, support mutually exclusive `model = per_species` with an explicit law and coefficients for every compiled gas. Bind material groups to independently verified original element IDs, geometry hash and orientations. Reject missing, duplicate or incompatible assignments before injection. Do not require these capabilities for uniform-wall controls.

**Layout checks completed.** The [review generator](../test_output/srcOrbiter/goce-gsi-review-20261216-WffjOICR/prepare_review.py) accepts six ranks and rejects other counts. The [standalone C++ check](../test_output/srcOrbiter/goce-gsi-review-20261216-WffjOICR/check_layout.cpp) used the unmodified generic header on four schema 1 decks and the proposed seven-wall example. All 200 current-schema selections matched their future counterparts. The original DRIA deck is byte-identical. All 350 future combinations preserved the inflow and time step, with 2,100 distinct rank seeds for one illustrative replicate. Both selector axes rejected missing and unknown names. [Layout results](../test_output/srcOrbiter/goce-gsi-review-20261216-WffjOICR/layout.log) · [Grammar results](../test_output/srcOrbiter/goce-gsi-review-20261216-WffjOICR/grammar.log). The standalone checks cover parsing and seed arithmetic. No linked flight execution, new wall kernel or production CLI is implied.

### 3. Parameter acquisition

#### What to collect and how to qualify it

Maintain one row per gas × surface state × model × parameter set. Use the current seven species O, N₂, O₂, N, He, Ar and H, identified by the exact `*_NRLMSIS` symbols in [species.input](../input/species.input). The [baseline force breakdown and energy ranges](../test_output/srcOrbiter/goce-gsi-review-20261216-WffjOICR/planning.json) put O and N₂ first. Acquire the speed and angle distribution of actual **hits**, including returning molecules, before deciding whether beam data cover the simulation. An orbital bulk energy alone cannot determine coverage.

| Model family | Required parameter evidence and intended use |
|---|---|
| Specular, diffuse, adsorption | No fitted scattering coefficient. Diffuse needs wall temperature. Specular is a limiting control. Keep perfect sticking in the plate accounting tests only. |
| DRIA | Preserve the [Monteiro GOCE prescription](https://amostech.com/TechnicalPapers/2025/Atmospherics_Space-Weather/Monteiro.pdf) of 400 K and 0.82 in convention A, equivalent to 0.76 in the high-energy limit. Record the energy convention with each dataset. Treat a measured wall temperature series as a separate experiment. |
| Maxwell | Acquire diffuse probability from resolved specular and thermal flux fractions or fit to independent beam momentum data with the instrument angular response. The 0.76 control matches the high-energy mean loss under the stated kernel. It is a design choice. |
| CLL and quasi-specular CLL | Obtain normal energy and tangential momentum transfer independently from joint velocity data. Retain the sign of mean outgoing tangential velocity. Standard AMPS permits \(0\le\sigma_t\le2\), quasi-specular permits \(0\le\sigma_t\le1\). Both use the same sampler. Count a repeated coefficient set once. |
| Partial CLL | Estimate \(a\) from the energy distribution and \(e\) from polar and azimuthal flux. The proposed \(a=0.76\), \(e=0\) and \(0.5\) are controlled tests. The latter eccentricity is an [example in SPARTA](https://sparta.github.io/doc/surf_collide.html), without a GOCE material attribution. |
| Nocilla and Nocilla–Hurlbut–Sherman | Fit `drift_speed_m_s`, `drift_angle_deg`, `temperature_k` to outgoing flux, or provide normal and tangential momentum plus energy accommodation in the [Cook–Hoffbauer convention](https://ntrs.nasa.gov/citations/19980003332). Check moment feasibility over the full impact domain. Record cold-limit events and exclude physically inconsistent solutions from flight claims. |
| Schamberg | Acquire `nu`, `beam_half_angle_deg` and `energy_accommodation` from the angle dependence of the reflected beam axis, its width and speed. Include the hemisphere truncation in the fit. Do not transfer H₂O unit-test parameters to GOCE. |
| SESAM and Walker | Obtain the original [Pilinski](https://doi.org/10.2514/1.A32348) and [Walker](https://doi.org/10.2514/1.A32677) definitions and numerical examples. Compare [Mehta et al., §§2.1 and 2.4](https://doi.org/10.1016/j.asr.2022.05.064) with the [authors' RSM software](https://github.com/AndrewCWalker/rsm_tool_suite). Verify pressure, units, clean-surface mass, shape factor, covered endpoint and coefficient convention before preparing cases. |
| VGET | [Endo et al., Eqs. 2–7](https://doi.org/10.1007/s12567-025-00658-z) give \(\gamma=0.3195-0.0026\,\theta_i\) with angle in degrees, mass ratio 0.44 and internal energy fraction 0.20. Reproduce the **Ar/Astro Quartz** study within its beam domain. Seek direct N₂ evidence before using it as a flight law. |
| Impulsive and thermal desorption | Acquire angular flux, time-of-flight, incident spread, instrument response, target temperature, roughness and pre-exposure. Fit branch fractions and conditional distributions jointly. [Oxygen beam study](https://doi.org/10.1007/s12567-025-00628-5) and [SPARTA component definitions](https://sparta.github.io/doc/surf_collide.html) give starting points. |
| Diffuse–CLL | Obtain the complete [Appar and Poovathingal algorithm, §5](https://doi.org/10.1016/j.ast.2025.111550), coefficient tables and original O–silica calibration conditions. The accessible summary establishes the approach but does not supply a verified parameter file. |
| 3D-RAW | [Jorge et al., §5 and Fig. 14](https://doi.org/10.1021/acs.jpcc.5c01627) give fixed fitted \((A,B,\alpha_n,W)\) for O on FEP \((0.65,0.6,0.78,45)\) and Alodine-coated aluminum \((1.15,1.2,0.82,32.5)\), with \(W\) in kJ/mol. Convert to J per particle using \(1000W/N_A\). These are material benchmarks. Their fitting data cannot serve as independent validation data. |

**Correction on oxygen coverage.** Both formulations use a Langmuir fraction \(Kp/(1+Kp)\). In the cited Mehta implementation, Walker uses \(p=n_O k_B T_n\), whereas SESAM uses a speed-dependent pressure and sticking factor in Eqs. 18–21. Check the speed ratio is dimensionless and verify the primary equations, gas mass units and exponential limits before coding. Use NRLMSISE-00 to reproduce published coefficients calibrated with it. Label transfer to the seven-species NRLMSIS 2.1 run as sensitivity. Resolve the treatment of Ar, which is outside the six-species formulation. Keep separate the DRIA energy law used to fit a coefficient and the AMPS per-impact law.

**Specific obstacle for Walker CLL.** The [Mehta paper, pp. 5446 and 5450](https://pure.tudelft.nl/ws/portalfiles/portal/172534820/1_s2.0_S0273117722004458_main.pdf) represents GOCE by an assumed uniform GaAs surface mass of approximately 145 atomic mass units. A literal check of Eqs. 5 and 10 with \(K_s=3\), \(\mu=m_s/145\) for masses in atomic units, gives \(\alpha_n=6\mu/(1+\mu)^2-1\) of approximately −0.463 for O and −0.186 for N₂. These fall outside the CLL domain. Verify the original code's mass convention and any documented treatment of this regime. Keep that variant pending until resolved. Do not clip the values or reuse the DRIA coefficient.

#### Acquisition and calibration workflow

1. Index existing files in `/data/vtenishe/goce/raw/documentation/` and `/data/vtenishe/grace/raw/documentation/gas-surface-interaction/`. Archive new original files under `/data/vtenishe/goce/raw/gas-surface-interaction/<source>/` and derived records under `/data/vtenishe/goce/processed/gas-surface-interaction/<version>/`. Record URL, publication/version, table or figure, raw checksum, license, date, conversion script and output checksum. Prefer numerical supplements. Preserve fit and digitization covariance for plots that are the only source.
2. For N₂ start with [NASA CR-66785](https://ntrs.nasa.gov/citations/19690017577) for momentum transfer at satellite speeds and [NASA TP-3701](https://ntrs.nasa.gov/citations/19980003332) for separate momentum components at plume speeds. Reproduce each experiment at its own conditions. For O prioritize approximately 5 eV beams with measured polar and azimuthal flux and outgoing speeds. Seek the original uncertainties and sample preparation records. A single beam-direction force does not identify a full scattering distribution.
3. Seek GOCE coating specifications, solar cell cover material, exposed blankets, optical reflectors, roughness and temperatures from ESA design records and the CAD provider. The [ESA description](https://www.esa.int/articles/about-us/directorates/earth-observation-programmes/futureeo/goce/satellite) establishes protective treatments. A single BDF property cannot determine exposed materials. Verify every original face ID, orientation, assigned area and coverage fraction independently of the flight residuals.
4. Create `parameter-ledger.csv` and machine-readable records for the fit, uncertainty, parameter units, model revision, surface state, coverage in energy/angle/temperature, permissible interpolation, held-out group and provenance. Classify each entry as analytical control, literature reproduction, independently calibrated, or unavailable. Expose missing pairs in `coverage.csv`. Unsupported combinations remain unavailable for material-specific scoring. One-species substitution experiments may keep the documented baseline on every other gas if identified explicitly as hybrid sensitivity runs.
5. Freeze calibration and evaluation by independent beam campaign, specimen or complete incidence group **before** fitting. Convolve the forward distributions with detector acceptance and time-of-flight response. Use reported uncertainties and covariance, enforce physical constraints, examine identifiability and test on reserved groups. Preserve fits with poor agreement. Retain parameter correlations for uncertainty propagation. Do not tune against GOCE residuals or infer missing errors. Publish the approved values directly in the single runtime input, with source IDs and digests in its manifest.

### 4. Comparison study

#### Verification before flight interpretation

* **Build and regression for code changes.** For D1a verify the existing binary against its build receipt. For instrumented or extended builds use the [existing build procedure](LOG.md) with `goce-flight`, OpenMP disabled and `-model-data-path=.`. Save the revision and working-tree patch, compiler, MPI, configuration, build log and binary hash. Preserve the existing `MakefileTest/Table` targets. Run `make -C src/general/input test`, `make test_unit_test_gas_surface_interaction`, `make test_flat-plate-scattering`, `make test_Sphere-drag-coefficient`, `make test_Sphere-drag-two-species` and `make test_GOCE-flight-epoch-042` with each target's established rank count and references. Inspect exit codes and difference files. When D3 is available, add a small [Table](../MakefileTest/Table) nightly following `GOCE-flight-epoch-042`. Run `amps` directly under MPI in isolated directories for two walls at two epochs. In `Check` use `DiffNum.pl` with reviewed numeric `.ref_np<N>` files selected by the observed MPI rank count. Propagate missing files, execution failures and numerical differences into the test result. Use shell exit and diagnostic checks for expected rejections. No Python in `Check`. Keep the full flight study separate.
* **D3 parser and CLI tests.** Compare every resolved DRIA state with schema 1, including seed and numerical precision. Test both option orders, aliases, fixed flow, schema 1 with a wall flag, a wrong campaign rank count, empty and repeated selectors, stale keys, invalid units, wrong species, nonfinite and missing values, illegal combinations, out-of-domain tables, mixed ranks, mismatched hashes and seed collision. Reject before injection. Add per-species and table tests when those features are introduced. Use the [gas–surface unit test](../test/srcGasSurfaceInteractionTest/main.cpp) for library checks. Confirm a changed coefficient and a swapped epoch are detected by the output audit.
* **Plate experiments.** Preserve the 40 original H₂O cases. [PlateScatteringTest](PlateScatteringTest.cpp) currently requires a single species and the [reference generator](test/plate_scattering_reference.py) fixes the H₂O mass. Add separate O and N₂ single-species builds using shared masses and independent references. Run 0°, 45°, 75° and 85° with \(10^6\) impacts per condition over four ranks for unrestricted controls. Test measured incidence, energy and surface temperature for each beam benchmark within its domain. Check particle accounting, angular and velocity distributions, joint angle–energy bins, pressure, shear and energy. Retain the five-standard-error, \(10^{-10}\) and summation bounds for existing checks. Predeclare new bins, quadrature errors and a simultaneous uncertainty criterion before sampling.
* **Finite-temperature and geometric checks.** Follow [the study V2–V9 criteria](../studies/spacecraft_drag/CAMPAIGN_PLAN.md#wp2-analytical-verification-and-numerical-convergence--figure-1-table-1). Use a drifting Maxwellian on a convex slab, the triangulated sphere, density-weighted species sums with fixed coverage, and a two-plate groove for repeat hits. Retain the sphere's 4σ and relative σ below 2% checks. Compare against independent integrations or demonstrably matched SPARTA cases. Keep TU Delft table verification pending while the matching tables and metadata are absent. Benchmark agreement measures numerical consistency.
* **Convergence.** Extend the existing \(N,4N,16N\) and eight-seed study to representative GOCE conditions chosen from inputs alone. Preserve the planned slope −0.50 ± 0.05 and 95% seed-scatter test. Vary time step, resolution, injection boundaries and domain offsets independently. Require force changes within the existing 2σ criterion or an explained projected-area convergence. Check that no reflected-particle population is being lost. Separate geometry discretization, time stepping, start-up transients and Monte Carlo uncertainty. Record within-run estimates and replicate scatter, since repeated hits from one particle are correlated.

#### Run matrix and budget

Use the 50 endpoint-inclusive states from 2013-10-28 21:02:20.192835 through 2013-10-29 00:00:00 UTC and the flight attitude at each state. Keep the 300-facet mesh, mass 1002.152 kg, co-rotating NRLMSIS 2.1 atmosphere, GFZ drivers, seven gas densities and 400 K wall common across the comparisons. Track the inertial flight direction separately from the relative flow. No density scaling. Verify the mass, mesh and atmosphere digests for every run. Start from [the original build and run receipts](../test_output/srcOrbiter/goce-two-orbits-50-20261216/README.md), which identify the retained executable from `d78338a`. The archived executable's SHA-256 matches its receipt. Use that same build for all four pilot controls. Keep prior results intact. A change of executable requires matching DRIA and cross-build checks.

**Pilot and sampling decision.** At indices 001, 013, 025, 038 and 050 run each of the four controls once. Preserve all 20 jobs and reuse qualified ones if the final design and build are unchanged. Check the requested 1,575 iterations and complete sample windows 25, 50, 100, 200, 400, 800 and 1,000. Examine stability, run cost, per-law uncertainty and the order of magnitude of model differences. The five epochs are different physical states. Their scatter cannot estimate seed variance at fixed inflow.

* **Numerical contrast.** Match models by epoch, use distinct random seeds and retain the unscaled force difference. For flight direction \(\hat t\) and recorded force covariance \(C_F\), the estimated deceleration variance is \(\hat t^\mathsf{T} C_F \hat t / m_{\rm sc}^2\) in squared SI units. For independent seeds the difference of two means has variance \(s_A^2/R_A+s_B^2/R_B\). Shared seeds alone imply no known variance reduction. If correlated draws are ever used, measure and include the cross covariance. The kernels can consume different numbers of draws.
* **What one run resolves.** The archived median relative uncertainty is 0.38454% along track and 0.38464% for \(C_D\) under the independent-hit formula. With comparable means and equal independent errors, a single-epoch difference has a standard error near 0.544% of the common scale. A pointwise normal 95% half-width is about 1.066%. This example does not establish power for a 1% change. In particular, repeated impacts can correlate contributions. Validate the error model using the independent-seed convergence runs or add repeated pilot seeds at prespecified states. One run per law and state cannot validate seed scatter.
* **Decision rule.** Specify the quantity of interest (individual epoch or weighted two-orbit mean), minimum relevant effect, allowable numerical half-width \(h\) in the same units and simultaneous confidence requirement before production. For equal replicate counts, an initial estimate is \(R=\max(1,\lceil z^2(s_A^2+s_B^2)/h^2\rceil)\) using the appropriate critical value and qualified variance estimates. For an arc mean, propagate the chosen time weights and cross-epoch covariance before sizing. Use conservative variance estimates for small samples. Confirm the exposure with independent draws. Report unresolved differences where the budget is inadequate. Do not select the sample size by the sign of a residual or by repeated significance testing.
* **Flight comparison.** Keep the campaign's 0.2% statistical precision goal separate. If \(1/\sqrt R\) scaling holds, the archived median predicts 0.222% after three runs. Check longer samples or further replicates against the goal and report actual uncertainty by epoch. Freeze the design before independent scoring.

**Budget.** The [archived run log](../test_output/srcOrbiter/goce-two-orbits-50-20261216/run.log) gives a mean of 556.932 s per six-rank job, median 510.75 s. The rows below are scenarios at original sample length. They exclude startup beyond the measured times, new diagnostics, extra seed checks, failed runs and rebuilds. A complete grid contains the pilot selections. Add pilot or diagnostic replays only where needed. Each further 50-epoch set costs about 46.4 rank-hours at the archived rate.

| Scope | Jobs | Rank-hours | Ideal hours on 18 ranks | All case files, GiB | Omit maps, GiB | Omit maps and share one identical volume mesh, GiB |
|---|---:|---:|---:|---:|---:|---:|
| Four controls × 5 epochs | 20 | 18.6 | 1.0 | 2.4 | 0.2 | 0.1 |
| D1 four controls × 50 × 1 | 200 | 185.6 | 10.3 | 23.7 | 2.1 | 0.9 |
| D2 including two partial CLL settings × 50 × 1 | 300 | 278.5 | 15.5 | 35.6 | 3.2 | 1.4 |
| Optional specular as seventh setting × 50 × 1 | 350 | 324.9 | 18.0 | 41.5 | 3.7 | 1.6 |
| Sensitivity budget only, four settings × 50 × 3 | 600 | 556.9 | 30.9 | 71.2 | 6.3 | 2.7 |
| Sensitivity budget only, seven settings × 50 × 3 | 1,050 | 974.6 | 54.1 | 124.6 | 11.1 | 4.7 |

**Storage policy for new runs.** The [archive audit](../test_output/srcOrbiter/goce-gsi-review-20261216-WffjOICR/audit.py) counts regular files inside all 50 successful case directories. On average 127.413 MB per case includes 116.099 MB of `OrbiterProjectionArea.dat`. Omitting that map leaves 11.313 MB. All 50 `VolumeMesh.dat` files had the same SHA-256 and size of 6.496 MB. Keep `projected_area_m2`, the flow direction in the mesh frame, projection configuration and map digest. After a successful audit, discard the new transient map as in `flat-plate-scattering` unless needed as a reference. A retained map must match the geometry, flow direction, projection grid and build. Share volume files only after byte identity is verified and store an unambiguous reference. Allow peak space for active jobs and retain failed attempts. The archived runs are unchanged.

**Execution.** Adapt the [runner](../studies/spacecraft_drag/flight/run_goce_interval.py) and [plotter](../studies/spacecraft_drag/flight/plot_goce_interval.py) for explicit wall and replicate manifests. Use `test_output/srcOrbiter/<campaign>/<wall>/rep-<n>/` as each existing combined-deck root. Assert exactly six ranks before dispatch, require one thread per rank, verify disjoint seeds and reject mismatched outputs. Resume only if the executable, source data, deck, mesh, masses, resolved settings, sample history and seed match the audited receipts. Archive failed attempts. Plan a reproducible driver under `srcOrbiter/tool/` without requiring a new parser for this campaign.

#### Observation operator and analysis

1. Rebuild and hash the [same UTC and data manifest](../test_output/srcOrbiter/goce-two-orbits-50-20261216/epochs.csv) from [ESA source products](../test_output/srcOrbiter/goce-interval-acquisition-20261215/README.md) in `/data/vtenishe/goce/raw/esa-flight-20131028-30/`. Verify GPS–UTC conversion, GRF orientation, inertial velocity, flags, saturation and time bracketing. Record both contributing native samples and their weights for the existing subsecond interpolation. Preserve raw and aligned values. Never bridge a missing or flagged sample. Freeze a common availability mask independent of model results.
2. Let \(\hat{\mathbf t}\) be the instantaneous inertial flight direction expressed in the mesh frame and \(\mathbf U\) the gas velocity relative to the spacecraft. Report positive deceleration \(d=-\mathbf F\cdot\hat{\mathbf t}/m_{\rm sc}\) in µm/s² after SI conversion. Separately report \(C_D A=2(\mathbf F\cdot\hat{\mathbf U})/(\rho |\mathbf U|^2)\) in m² using the injected species mass density. This is the model's drag area. EGG does not independently measure \(C_D\). Keep signed acceleration in the data table.
3. Compare EGG CCD X pairs 1–4 and 3–6 separately using the same projections as the original analysis. They share the spacecraft state and are correlated. Keep the raw comparison descriptive. Obtain dated bias, scale and alignment with their pair and frame definitions, residual rotation and lever-arm terms, thrust and mode history, direct solar pressure, Earth albedo, infrared and thermal recoil. Check which terms ESA has already applied. Apply corrections at native epochs with documented signs and uncertainties, or forward-model those forces into the observable exactly once. The [published daily GRF bias](https://doi.org/10.1016/j.asr.2016.07.013) cannot automatically be subtracted from both individual pair estimates. Request the missing reduction and operating records through [ESA](https://earth.esa.int/eogateway/missions/goce/goce-re-entry-dataset) when authorized.
4. For each model and pair form \(r=d_{\rm model}-d_{\rm obs}\). Report bias, MAE, RMSE, correlation, signed relative error \(100r/d_{\rm obs}\), peak and timing, count and exclusions. Mark undefined or uncertainty-dominated denominators and show absolute residuals there. Integrate the signed acceleration difference \(-r\) by trapezoids over actual adjacent UTC intervals, converting µm/s² to m/s². Report partial coverage explicitly. Use the same epochs for each paired contrast. A missing simulation is an execution issue, never an observational exclusion.
5. In D1 compare Maxwell with CLL at equal conditional mean energy, explicitly reporting differences in normal and tangential momentum transfer. In D2 compare partial CLL settings at fixed speed law. Compare all cases to DRIA. Use the D1b normal and tangential projections and species contributions. Investigate incidence bands and repeat hits when those diagnostics are available. Contrast an oxygen-coverage model with its own fixed-coverage control at a preregistered reference state. For partial-species substitutions vary one gas at a time. Report uncorrected and corrected results in separate tables.
6. Propagate seed scatter, atmospheric density and composition, neutral temperature, winds, wall temperature, geometry, mass, calibration, non-drag forces and gas–surface parameter covariance. Use matched perturbations across models. Include the installed HWM14 wind calculation as a separate sensitivity after verifying frame and time conventions. Do not feed a GOCE drag-derived density back into the same acceleration comparison. Record any overlap in atmosphere model training. Use independent blocks of whole orbits for uncertainty on a longer arc. Two orbits give only descriptive trends.
7. The 28–29 October results have already been inspected. Use them for development and robustness checks. For independent evaluation preregister a separate, previously unexamined, calibration-supported arc before examining residuals. Screen 30 October for calibration availability and saturation before considering it. If necessary acquire another documented, unpowered interval. Predetermine the primary observable, pair, correction version, masks, uncertainty budget, model contrasts and minimum scientifically relevant improvement. Compare paired RMSE differences with simultaneous 95% intervals accounting for multiple comparisons. Claim improvement only if the interval clears the predeclared margin and the result is robust to the uncertainty analysis. Otherwise report that the data do not resolve the difference. No independent validation claim while the reduction or independent arc is missing.

#### Paper products

* `runs.csv`, `resolved-inputs.jsonl`, `parameter-ledger.csv`, `coverage.csv`, `comparison.csv`, `summary.csv`, `paired-differences.csv` and an audit report. Key rows by model, parameter revision, epoch, replicate, atmosphere and observation version. Include units, flags, propagated uncertainties and failure reasons.
* Figures of beam distributions and energy transfer, pressure and shear versus incidence, species and repeated-hit contributions, drag area and deceleration versus UTC, absolute and relative residuals against each pair, paired differences against DRIA with uncertainty and cumulative signed velocity error. Preserve numerical plot data and export matching 300 dpi PNG and vector EPS, plus PDF for review.
* One documented command to regenerate the tables and figures from audited results. Test it against the archived 50- and 100-epoch tables with the original grids and conventions. Keep campaign outputs in `test_output/` and raw data outside AMPS.

### 5. Deliveries and review

| Delivery | Completion evidence |
|---|---|
| D1. Four existing controls | A 20-job pilot, precision decision and comparison over 50 fixed epochs using schema 1. D1a reports total forces. D1b supplies independently checked normal and tangential forces and energy accounting with a minimal diagnostic build. |
| D2. Partial CLL | Verify the new kernel independently on plates before adding two angular settings to the same schema 1 workflow. Specular remains an optional diagnostic. |
| D3. One-file input and CLI | Document `-case` and `-wall` in [INPUT_FILE.md](../src/INPUT_FILE.md), check legacy and new selections, and add the small direct Table regression. This interface is independent of D2. |
| D4. Material models and physical inputs | Acquire gas–material evidence in parallel with D1. Record gaps, qualify additional kernels against independent beam data and freeze the parameter manifest. |
| D5. Flight interpretation | Publish convergence, descriptive contrasts and uncertainty first. Require calibrated acceleration, correction records and a preregistered independent interval for observational validation. |

Before production sizing the paper needs a specified model contrast and precision requirement. Before independent scoring it needs an applicable corrected acceleration product, a separate qualified interval and a scientifically meaningful improvement margin. None of these is inferred from the inspected GOCE residuals.

**Reproduce the design checks only** from the AMPS root using the local review files. The archive audit also requires the original 50 jobs and their executable. No flight simulations run in this check.

```bash
d=test_output/srcOrbiter/goce-gsi-review-20261216-WffjOICR
python3 -B "$d/audit.py"
python3 -B "$d/prepare_review.py" --ranks 6
for n in 4 7; do
  if python3 -B "$d/prepare_review.py" --ranks "$n"; then exit 1; fi
done
g++ -std=c++17 -Wall -Wextra -Wpedantic -Werror -I src/general/input "$d/check_layout.cpp" -o "$d/check_layout"
"$d/check_layout" input/goce-flight/flight-two-orbits-50.in "$d"
g++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror -I src/general/input src/general/input/test_amps_input.cpp -o "$d/test_amps_input"
"$d/test_amps_input"
```

## GOCE M1 pilot readiness

**2026-12-17, base revision `4238650283882c961e3404f7bd83584f87d96ed7`.** M1 prepares the four existing wall laws for the 20-job pilot. The flight inputs reuse the audited native ESA and NRLMSIS conditions for the 50 two-orbit epochs from 28 October 2013 21:02:20.192835 UTC through 29 October 00:00:00 UTC. Keep the 400 K wall, mesh, orbit states, gas composition and characteristic speed fixed. DRIA uses the archived convention-A coefficient of 0.82. The Maxwell and CLL parameters are sensitivity controls as defined above.

| Stream | Implementation |
|---|---|
| A. Campaign | [goce_wall_campaign.py](../studies/spacecraft_drag/flight/goce_wall_campaign.py) writes one schema 1 deck for each wall and replicate using the existing combined-deck writer. Use `-case` for the epoch. The launcher checks input digests, uses independent six-rank seed sets, verifies the MPI communicator and re-audits completed runs before reusing them. Each audited run keeps the projected area scalar and the projection-map hash. It removes the transient map after the audit. |
| B. Physics | [Surface callback](main.cpp) projects each impact's momentum contribution onto the hit triangle normal and tangent plane. The additional [force record](ForceRecord.cpp) writes per-species vectors in N and the net translational power in W to `PT/plots/force-components.jsonl` for each sampling window. [O and N₂ plate controls](test/goce_plate_controls.py) exercise the production callback with monoenergetic incidence at 0°, 45°, 75° and 85°. |
| C. Audit and plots | [Force audit](../studies/spacecraft_drag/flight/goce_snapshot_compare.py) takes the wall specification from the manifest, verifies installed species coefficients against the native echo, checks each force sample and reads the new component file when present. [Campaign plotter](../studies/spacecraft_drag/flight/plot_goce_wall_campaign.py) compares audited results against DRIA and the two EGG Level 1b estimates. |

The campaign's preparations and native force checks are separate from obtaining independent observational validation. EGG Level 1b still requires documented bias and other non-drag corrections before scoring on a new interval.

### Reproduce the M1 preparation and launch the pilot

The preparation command reads the frozen orbit grid, contemporaneous conditions and executable receipt from the existing archive. Its Python environment includes the orbit preparation dependencies. The run and plot commands use the system Python and its NumPy and Matplotlib. Use a fresh directory for another preparation.

```bash
arc=test_output/srcOrbiter/goce-two-orbits-50-20261216
campaign=test_output/srcOrbiter/goce-gsi-m1-pilot
study=studies/spacecraft_drag/flight
OPENBLAS_NUM_THREADS=1 studies/spacecraft_drag/.venv/bin/python -B \
  "$study/goce_wall_campaign.py" prepare "$campaign" --source "$arc"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B "$study/goce_wall_campaign.py" check "$campaign"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /usr/bin/python3 -B \
  "$study/goce_wall_campaign.py" run "$campaign" --pilot --jobs 3
```

Each wall and replicate contains `flight.in`, `wall.json`, `epochs.csv` and matching condition receipts. Supply `--build /path/to/build.json` during preparation to use another verified GOCE executable. Select `--wall cll --case two-orbits-050 --jobs 1` on the run command for one check. The launcher uses Open MPI and Linux CPU affinity as in the original campaign.

For descriptive tables and figures, use a new output directory. The plotter rechecks native AMPS files. Pending epochs remain visible in the coverage table.

```bash
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B "$study/plot_goce_wall_campaign.py" \
  "$campaign" "$campaign/comparison"
```

### Physical data availability at M1

| Input | Available | Further work |
|---|---|---|
| Flight state and atmosphere | Audited 50-epoch orbit, attitude and seven-species inflows in the [two-orbit campaign](../test_output/srcOrbiter/goce-two-orbits-50-20261216/README.md). | Preserve these inputs across the four models. |
| Geometry and wall properties | GOCE BDF and mission design and gas–surface literature are present locally. The four uniform controls use the archived 400 K prescription and the stated sensitivity coefficients. | Qualify a facet-to-material map and gas-specific laboratory parameter sets before material-specific predictions. |
| Accelerometry | Both X pair estimates are available from the native EGG assembly for this arc. The validation report, ATBD, user manual and October EGG operations report are present under `/data/vtenishe/goce/raw/documentation/`. | Establish the applicable pair-specific corrections and qualify a separate evaluation interval before observational scoring. |

The archived study scripts and generated outputs referenced here are local workspace files.

### Verification receipts

* The preparation for [goce-gsi-m1-20261217](../test_output/srcOrbiter/goce-gsi-m1-20261217/) produced 200 model–epoch selections and 1,200 distinct rank seeds. A second-replicate exercise produced 400 selections and 2,400 distinct seeds without changing replicate 1. The [layout check](../test_output/srcOrbiter/goce-gsi-m1-20261217/deck-layout.log) confirmed all 200 resolved configurations and the byte-identical DRIA baseline. The [negative preflight](../test_output/srcOrbiter/goce-gsi-m1-20261217/preflight-negatives.log) rejected four ranks, seven ranks and a swapped deck.
* The diagnostic GOCE build replayed `two-orbits-042` at six ranks with a shortened iteration cap. It reproduced the archived total and species forces, hit counts and force covariance exactly for the 25-, 50- and 100-iteration windows. The largest absolute normal-plus-tangential closure residual was `2.6021e-18 N`. The gas and wall translational powers had opposite signs. [Build log](../test_output/srcOrbiter/goce-gsi-m1-physics-20261217-Q13Qq2GX/goce-build.log) · [Native component record](../test_output/srcOrbiter/goce-gsi-m1-physics-20261217-Q13Qq2GX/goce-smoke/PT/plots/force-components.jsonl).
* The audit suite passed five tests, including all four wall echoes and rejection of invalid runtime receipts. It rechecked 200 archived six-rank force results and four legacy snapshots, preserving the archived six-rank along-track results within `1e-8 µm/s²`. [Tests](../test_output/srcOrbiter/goce-gsi-m1-audit-20261217-rlPtE1IW/unit-test.log) · [Archive replay](../test_output/srcOrbiter/goce-gsi-m1-audit-20261217-rlPtE1IW/replay.log).
* The [flight build receipt](../test_output/srcOrbiter/goce-gsi-m1-20261217/build.json) identifies the reference executable as `d78338a522ab1606bdc749c19f1bcff8ee773875`, GCC 9.4.0 and Open MPI 4.0.3. The [campaign manifest](../test_output/srcOrbiter/goce-gsi-m1-20261217/campaign.json) contains the mesh, shared species table and per-model input hashes.
* The CLL run at `two-orbits-050` completed on six ranks in 306.0 s using the archived executable. The audit passed all seven windows. Its final 1,000-iteration sample had 287,563 hits. A second launch re-audited the same native results without changing `amps.log`. The projection map digest remains in the metrics and the large transient file was removed. [Run](../test_output/srcOrbiter/goce-gsi-m1-20261217/smoke-cll.log) · [Restart check](../test_output/srcOrbiter/goce-gsi-m1-20261217/resume-cll.log) · [Metrics](../test_output/srcOrbiter/goce-gsi-m1-20261217/cll/rep-1/two-orbits-050/two-orbits-050/metrics.json).
* The [fresh-output plots](../test_output/srcOrbiter/goce-gsi-m1-20261217/smoke-comparison/) show the single CLL result and preserve pending model epochs. A [separate plot verification](../test_output/srcOrbiter/goce-gsi-m1-audit-20261217-rlPtE1IW/paired-plot/) uses the fresh run and two archived DRIA epochs to check the paired-difference table at the common epoch. These are pipeline checks with partial coverage. The 20-job pilot belongs to M2.

### Reproduce the O and N₂ plate checks

Generate the fixtures with the shared species table. Build the two single-species applications in isolated AMPS build trees to keep each compile-time species setup independent.

```bash
/usr/bin/python3 -B srcOrbiter/test/goce_plate_controls.py prepare "$plate_decks"
```

Copy `goce-plate-o.input` and `goce-plate-n2.input` into `input/test/` in their respective trees. In those trees use `application=test/goce-plate-o` and `application=test/goce-plate-n2`, respectively. Set `plate_geometry` to the absolute path of `srcOrbiter/test/flat-plate`.

```bash
./Config.pl -application="$application" -spice-path=nospice -spice-kernels=nospice \
  -amps-test=on -openmp=off -model-data-path="$plate_geometry"
make -j4 amps LINK_SWMF_SHARED_LIB=on
```

Run AMPS from a separate directory for every case using the appropriate binary and input. The result directories below match the verifier's layout. The 32 controls cover four wall laws and four incidence angles for each gas. The default exposure is one million simulated hits per case.

```bash
for model in dria diffuse maxwell cll; do
  for angle in 00 45 75 85; do
    case_name=$model-$angle
    job=$plate_results/$species/$case_name
    mkdir -p "$job"
    (cd "$job" && mpiexec -n 4 "$plate_amps" -i "$plate_deck" -case "$case_name" > amps.log 2>&1)
    result=$?
    printf '%s\n' "$result" > "$job/run.status"
    if [ "$result" -ne 0 ]; then exit "$result"; fi
  done
done
```

Run that loop with `species=O_NRLMSIS` and the O binary and deck, then with `species=N2_NRLMSIS` and the N₂ binary and deck. The verifier reads the recorded velocities, wall summary and component record.

```bash
/usr/bin/python3 -B srcOrbiter/test/goce_plate_controls.py check \
  "$plate_decks" "$plate_results" "$plate_report"
```

**M1 result.** The plate build and verification completed for all 32 cases on four MPI ranks with one million hits per case. All 1,784 analytical and accounting checks passed. A copied O case with its normal force sign reversed failed the independent accounting check. The [plate report](../test_output/srcOrbiter/goce-gsi-m1-physics-20261217-Q13Qq2GX/plate-checks.csv) records every metric. [Verification log](../test_output/srcOrbiter/goce-gsi-m1-physics-20261217-Q13Qq2GX/plate-verification.log) · [Input and executable hashes](../test_output/srcOrbiter/goce-gsi-m1-physics-20261217-Q13Qq2GX/inputs-and-builds.sha256) · [Source hashes](../test_output/srcOrbiter/goce-gsi-m1-physics-20261217-Q13Qq2GX/source-files.sha256).

The largest standardized plate residual was 3.186 standard errors, within the five-standard-error criterion. The full legacy H₂O nightly rerun remains pending.

## GOCE M2 production-readiness pilot

**2026-12-17, base revision `4238650283882c961e3404f7bd83584f87d96ed7`.** The pilot comprises DRIA, diffuse, Maxwell and CLL at the five prespecified epochs `two-orbits-001`, `013`, `025`, `038` and `050`. Each case runs once on six MPI ranks with one thread per rank, its assigned independent seed, a 1,575-iteration request and the complete 1,000-iteration final sampling window. The controls reuse the M1 state receipts and 400 K wall throughout.

The pilot uses the M1 instrumented executable for every wall law. This supplies the normal and tangential force and translational power histories during the pilot. Its SHA-256 is recorded in the [build receipt](../test_output/srcOrbiter/goce-gsi-m2-20261217/build.json). The installed binary, generated sources and working-tree source hashes passed verification before use. The final audit requires the separate component file for this executable and the DRIA replay uses the archived DRIA seed convention for comparison.

The launch configuration reserves cores 0–11 for two concurrent six-rank jobs and leaves cores 12–17 for the isolated legacy regression work. Seed and physics settings do not depend on launch order. The [campaign manifest](../test_output/srcOrbiter/goce-gsi-m2-20261217/campaign.json) freezes all grids, deck, mesh, species and condition hashes. The full matrix is 200 selections. Only the designated 20 pilot selections are dispatched here.

```bash
campaign=test_output/srcOrbiter/goce-gsi-m2-20261217
study=studies/spacecraft_drag/flight
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset --cpu-list 0-11 \
  /usr/bin/python3 -B "$study/goce_wall_campaign.py" run "$campaign" --pilot --jobs 2
```

### How the pilot informs sampling

Evaluate the matched contrasts at each fixed state with the same geometry, inflow and attitude. Keep the signed acceleration difference, normal and tangential contributions, last-window uncertainty and the 800-to-1,000-iteration window change. Project the force covariance onto the flight direction and combine independent-run estimates for the contrasts. These are conditional independent-hit precision estimates. Repeated hits or flow transients can invalidate independent-hit scaling. The spread across the five states also includes real differences in environment and attitude.

Use the pilot to identify contrasts large relative to numerical uncertainty and to estimate cost. A final replicate count needs an explicit precision target for the intended contrast, with seed scatter checked at fixed states. The 0.2% goal is distinct and applies to the planned flight comparison. The original EGG observations remain descriptive here and do not set any wall model parameters.

The independent verification stream reruns the legacy H₂O regression in an isolated build. The analysis stream re-audits native outputs and produces tables and figures with conditional uncertainty. Keep analytical verification, numerical precision and independent flight validation as separate claims.

### Fixed-state seed check

The midpoint of the prespecified pilot selection, `two-orbits-025`, is fixed for an additional seed check before the four-law contrast results are available. The [separate campaign](../test_output/srcOrbiter/goce-gsi-m2-seeds-20261217/campaign.json) reserves replicate sets from the same allocator and uses the identical build and physical settings. Select replicate 2 only for the first four repeat jobs. Replicate 3 is reserved in the input ledger. Within a law, the repeat and original sample provide limited evidence of seed scatter at one physical state. This check neither measures convergence with sample length nor qualifies the other epochs by itself.

```bash
seeds=test_output/srcOrbiter/goce-gsi-m2-seeds-20261217
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 taskset --cpu-list 12-17 \
  /usr/bin/python3 -B "$study/goce_wall_campaign.py" run "$seeds" \
  --jobs 1 --replicate 2 --case two-orbits-025
```

### Reproduce M2 postprocessing

The pilot auditor reopens native AMPS records, checks all seven windows, compares the DRIA replay to archived native records with the same seeds and reports the four prespecified matched contrasts at each pilot state. The repeat audit checks the common executable and conditions and the disjoint six-rank seeds. Its empirical seed spread is descriptive at this one state.

```bash
arc=test_output/srcOrbiter/goce-two-orbits-50-20261216
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B "$study/analyze_goce_wall_pilot.py" \
  "$campaign" "$campaign/analysis" --archive "$arc" --seed-campaign "$seeds"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B "$study/plot_goce_wall_campaign.py" \
  "$campaign" "$campaign/comparison"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B "$study/goce_pilot_timing.py" \
  "$campaign" "$campaign/pilot.log" "$campaign/pilot-timing.csv"
```

Use a new output path for each analysis. The timing CSV checks each wall's five complete, audited selections before associating the recorded elapsed seconds with that wall. Use `--worker-log "$campaign/cll-worker-resumed.log"` for any CLL results supplied by the additional lane.

### Verified checkpoints

* [DRIA cross-build audit](../test_output/srcOrbiter/goce-gsi-m2-20261217/dria-audits/pilot-cross-build-dria.csv). The five runs match all 35 archived native records exactly except for the runtime input path. The median independent-hit relative standard deviation was 0.376%, and the maximum absolute change from the 800- to the 1,000-iteration window was 1.095%.
* [Component-receipt check](../test_output/srcOrbiter/goce-gsi-m2-20261217/component-required-check.log). Removing the component record from an isolated audit fixture causes instrumented output verification to reject the fixture. It passes with the native component record present.
* [H₂O legacy regression](../test_output/srcOrbiter/goce-gsi-m2-regression-20261217-GVAY77Ba/h2o-run-and-check.log). All 40 cases and 2,462 reference comparisons passed. The 80 legacy summaries and event arrays matched the original archive byte for byte. The additional 560 normal-force, tangential-force and power checks passed. The [gas–surface kernel test](../test_output/srcOrbiter/goce-gsi-m2-regression-20261217-GVAY77Ba/kernel-run-and-check.log) passed 536 checks and three expected rejections. The [generic grammar tests](../test_output/srcOrbiter/goce-gsi-m2-regression-20261217-GVAY77Ba/grammar.log) passed 7/7.
* [Legacy four-rank GOCE Table check](../test_output/srcOrbiter/goce-gsi-m2-regression-20261217-GVAY77Ba/goce-run-and-check.log). All four frozen reference comparisons passed. All seven native force-history windows matched the archived four-rank run exactly. The largest force-component closure residual was `8.674e-17 N`. The repeat lane started on the released cores after this check. [Regression commands and receipt inventory](../test_output/srcOrbiter/goce-gsi-m2-regression-20261217-GVAY77Ba/README.md).

### Parallel CLL completion

All four fixed-state repeat jobs exited successfully. After the release of cores 12–17, a parallel worker starts pilot replicate 1 for CLL epochs 038 and 050 in the repeat campaign's prepared layout. The same replicate-1 deck, rank seeds, mesh, flight states and instrumented executable are verified before a result is published to the primary campaign. [Worker log](../test_output/srcOrbiter/goce-gsi-m2-20261217/cll-worker.log) · [Publication script](../test_output/srcOrbiter/goce-gsi-m2-20261217/adopt_cll_pilot.py).

The source job and its command are retained. Both native histories are re-audited in a staged copy against the primary input path. Publication refuses to overwrite an occupied primary case directory, and the primary launcher re-audits the published case when it reaches that selection. The timing table records the source log for each pilot job. Elapsed times reflect concurrent workloads on the shared host.

The separate CLL worker was interrupted by SIGTERM during its first epoch-038 attempt. The retry kept the incomplete output in an `attempt-*` directory and reran the identical deck and seed on the same six cores. The analysis counts only the successful realization and its audited sampling windows. [Interrupted launch log](../test_output/srcOrbiter/goce-gsi-m2-20261217/cll-worker.log) · [Retry script](../test_output/srcOrbiter/goce-gsi-m2-20261217/resume-cll-worker.sh) · [Retry log](../test_output/srcOrbiter/goce-gsi-m2-20261217/cll-worker-resumed.log).

Both parallel CLL jobs completed and were published to the primary campaign. The two native histories are byte-identical to their copies in the worker campaign. A separate check against the same-seed M1 CLL smoke run found exact agreement in all seven native force histories after removing the input path. [Worker verification](../test_output/srcOrbiter/goce-gsi-m2-20261217/cll-worker-verification.log) · [Epoch 038 receipt](../test_output/srcOrbiter/goce-gsi-m2-20261217/cll/rep-1/two-orbits-038/two-orbits-038/pilot-adoption.json) · [Epoch 050 receipt](../test_output/srcOrbiter/goce-gsi-m2-20261217/cll/rep-1/two-orbits-050/two-orbits-050/pilot-adoption.json).

### M2 result

**Completed 2026-12-17 at 02:25 CST.** All 20 primary pilot cases and four fixed-state repeats passed. The primary audit covered 140 sampling windows and reproduced all 35 archived same-seed DRIA records. The recovered CLL worker contributed two audited primary cases and one preserved incomplete attempt. The 20 successful primary jobs used 21.16 rank-hours. The four repeats used 4.87 rank-hours. These timings include shared-host contention and do not measure intrinsic kernel cost.

| Model minus reference | Along-track deceleration difference, µm/s² | Range relative to reference | Largest conditional 95% family half-width, µm/s² |
|---|---:|---:|---:|
| Diffuse minus DRIA | −1.130 to −0.803 | −10.50% to −8.96% | 0.181 |
| Maxwell minus DRIA | −1.383 to −1.025 | −13.02% to −11.84% | 0.186 |
| CLL minus DRIA | −1.800 to −1.402 | −17.44% to −15.18% | 0.183 |
| CLL minus Maxwell | −0.417 to −0.338 | −5.14% to −3.78% | 0.177 |

All 20 matched differences exceed their conditional 95% simultaneous uncertainty bands. These bands use Bonferroni adjustment for the 20 prespecified contrasts and assume independent hits within each run. For CLL relative to Maxwell, the normal and tangential changes in along-track body force oppose each other at every epoch. The tangential change is larger in magnitude and determines the sign of the net contrast. The measured control effects are numerically resolvable at the five pilot states under the recorded precision model.

| Wall law | Median single-run independent-hit relative SD | Largest absolute late-window change | Seed SD at epoch 025, µm/s² | RMS hit-based SD at epoch 025, µm/s² |
|---|---:|---:|---:|---:|
| DRIA | 0.376% | 1.095% | 0.01181 | 0.03217 |
| Diffuse | 0.368% | 0.617% | 0.02276 | 0.02825 |
| Maxwell | 0.407% | 0.430% | 0.00100 | 0.03033 |
| CLL | 0.405% | 0.815% | 0.01519 | 0.02883 |

Each seed SD uses two independent runs at one state, with one degree of freedom. Keep the conditional uncertainty estimates for planning pending more fixed-state evidence. None of the 20 single runs meets the existing 0.2% flight precision goal. For example, under inverse-square-root scaling of independent repeats at the original exposure, a 1% simultaneous half-width would take three repeats per law for each comparison against DRIA and four for CLL versus Maxwell at the five pilot states. A 2% half-width takes one in those same scenarios. These are sizing examples. The production replicate count remains open until the study specifies its required half-width and checks the error model at fixed states.

The M2 numerical pilot and regression checks are complete. The 50-epoch production comparison and precision qualification remain subsequent work. EGG figures for these pilot states are descriptive and retain the instrument and non-drag corrections identified above.

[Summary](../test_output/srcOrbiter/goce-gsi-m2-20261217/analysis/pilot-summary.json) · [Numerical contrast figure](../test_output/srcOrbiter/goce-gsi-m2-20261217/analysis/pilot-numerical-contrasts.pdf) · [Conditional sizing table](../test_output/srcOrbiter/goce-gsi-m2-20261217/analysis/pilot-conditional-sizing.csv) · [Timing table](../test_output/srcOrbiter/goce-gsi-m2-20261217/pilot-timing.csv) · [EGG comparison figure](../test_output/srcOrbiter/goce-gsi-m2-20261217/comparison/wall-comparison-time.pdf) · [Relative error figure](../test_output/srcOrbiter/goce-gsi-m2-20261217/comparison/wall-comparison-relative-error.pdf).

## GOCE M3 four-wall, 50-epoch campaign

**Started 2026-12-17 at 02:32 CST, base revision `4238650283882c961e3404f7bd83584f87d96ed7`.** This first full-grid run uses one realization of DRIA, diffuse, Maxwell and CLL per epoch. It measures wall-law sensitivity at the 50 frozen flight states over the two orbits ending at 29 October 2013 00:00 UTC. Each job uses six MPI ranks, one thread per rank, the M2 instrumented binary and the M2 sample schedule with a final 1,000-iteration window. The native force-component record is mandatory. The existing 0.2% flight-comparison precision target remains separate.

The [M3 manifest](../test_output/srcOrbiter/goce-gsi-m3-20261217/campaign.json) and [build receipt](../test_output/srcOrbiter/goce-gsi-m3-20261217/build.json) are byte-identical to M2. The 20 pilot cases were audited in their original directories and again after copying to M3. The copy preserves both native force histories and the original seeds. Those results count once in the 200-case grid. The [reuse receipt](../test_output/srcOrbiter/goce-gsi-m3-20261217/m2-reuse.json) records both paths and input, binary and native-history digests. The M2 directories remain available for independent reproduction.

The [batch launcher](../test_output/srcOrbiter/goce-gsi-m3-20261217/run-m3.sh) runs the remaining 180 jobs on three disjoint six-rank worker groups. It stays active after the tool session closes, re-audits existing completed outputs on restart and publishes the report only after all 200 native audits pass. [Live phase](../test_output/srcOrbiter/goce-gsi-m3-20261217/campaign-phase) · [Launch log](../test_output/srcOrbiter/goce-gsi-m3-20261217/campaign.log). The achieved M2 times imply approximately 190 rank-hours for 180 further jobs, or about 10.6 hours at sustained 18-rank occupancy. Shared-host load and per-epoch variation can change the elapsed time.

### M3 report and checks

The [report script](../studies/spacecraft_drag/flight/analyze_goce_wall_m3.py) computes four matched contrasts at each UTC epoch, the 800-to-1,000-iteration changes, arc means with trapezoidal weights, and conditional numerical uncertainty under the independent-hit approximation. It uses a 200-contrast family for the pointwise deceleration intervals and a separate four-contrast family for the integrated arc statistics. It keeps the correlated EGG X estimates separate and reports relative error against each. The EGG comparison remains descriptive while instrument bias and other non-drag acceleration are unresolved. Integrals of acceleration along the fixed sampled path have units of velocity and are distinct from an orbit propagation calculation.

The report tested successfully against the native M2 outputs in partial mode. Strict mode rejected 20/200 coverage and left the destination vacant. The full report is published under `comparison/` after the M3 batch audits all 200 cases. For an independent partial snapshot use a new output path.

```bash
p=test_output/srcOrbiter/goce-gsi-m3-20261217
study=studies/spacecraft_drag/flight
cat "$p/campaign-phase"
find "$p" -name metrics.json -type f | wc -l
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B \
  "$study/analyze_goce_wall_m3.py" "$p" "$p/partial-report-$(date -u +%Y%m%dT%H%M%SZ)" --allow-incomplete
```

**Launch checkpoint, 2026-12-17 at 02:46 CST.** The first three new DRIA cases, epochs 002–004, passed. All 21 native force windows matched the archived same-seed DRIA windows exactly apart from the runtime input path. The new component records passed and the transient maps were removed after recording their digests. Including the 20 re-audited M2 cases, this brings M3 to 23 of 200 audited cases. The batch continues on three six-rank groups and will publish the full report at `test_output/srcOrbiter/goce-gsi-m3-20261217/comparison/` once it completes. The first new group required about 13–14 minutes on the shared host.

### M3 result

**Completed 2026-12-17 at 11:11 CST.** All 200 cases passed across 50 epochs and four wall laws, including 180 new six-rank runs and 20 reused M2 cases. There were zero failed or pending runs. The 180 new runs logged 152.81 rank-hours. The final checks confirmed 1,400 paired force and component windows, 350 exact same-seed DRIA archive matches apart from the runtime input path, and a matching analysis-source hash.

| Wall law | Time-weighted mean deceleration, µm/s² | Mean drag area, m² | EGG X 1–4 RMSE, µm/s² | EGG X 3–6 RMSE, µm/s² |
|---|---:|---:|---:|---:|
| DRIA | 13.268 | 3.871 | 1.658 | 1.846 |
| Diffuse | 11.953 | 3.489 | 2.461 | 2.840 |
| Maxwell | 11.685 | 3.408 | 2.650 | 3.051 |
| CLL | 11.206 | 3.266 | 3.042 | 3.469 |

All 200 pointwise model contrasts excluded zero under the conditional simultaneous bands. On the two-orbit arc, CLL predicted 0.479 µm/s² less mean deceleration than Maxwell. The conditional simultaneous half-width for this arc contrast was 0.025 µm/s².

DRIA had the smallest descriptive RMSE against both EGG X pairs. Instrument bias and non-drag acceleration remain in the Level 1b comparison. Median single-run sampling estimates across the four laws were 0.375–0.413%, and all 200 exceeded the existing 0.2% flight-comparison precision goal.

[Summary](../test_output/srcOrbiter/goce-gsi-m3-20261217/comparison/m3-summary.json) · [Arc models](../test_output/srcOrbiter/goce-gsi-m3-20261217/comparison/m3-arc-models.csv) · [Arc contrasts](../test_output/srcOrbiter/goce-gsi-m3-20261217/comparison/m3-arc-contrasts.csv) · [Numerical contrasts](../test_output/srcOrbiter/goce-gsi-m3-20261217/comparison/m3-numerical-contrasts.pdf) · [EGG time series](../test_output/srcOrbiter/goce-gsi-m3-20261217/comparison/wall-comparison-time.pdf) · [Relative errors](../test_output/srcOrbiter/goce-gsi-m3-20261217/comparison/wall-comparison-relative-error.pdf).

### GOCE advanced wall models and data availability

**17 December 2026, revision `3c67b1c`.** The [delivery plan](#5-deliveries-and-review) places Lord partial CLL in D2 and material physics in D4. This source audit leaves the M3 inputs, AMPS kernels and comparison unchanged. Ten original files under `/data/vtenishe/goce/raw/gas-surface-interaction/` passed length and SHA-256 checks against `/data/vtenishe/goce/manifest.json`. Local [source inventory](../test_output/srcOrbiter/goce-gsi-sources-20261217/source-list.json) and [audit script](../test_output/srcOrbiter/goce-gsi-sources-20261217/audit_sources.py) are workspace artifacts. Run the latter from the AMPS root with DuckDB 1.1.3.

**Oxygen coverage.** The [Walker reference code](https://github.com/AndrewCWalker/rsm_tool_suite/blob/c3f49d51c66431af6371daf3633db5c84b34af90/RSM_Cd/src/RSM.c#L119-L215) resolves the negative-coefficient question for that implementation. It takes the mole-fraction-weighted mass of six species, divides by the surface particle mass to obtain μ, sets the clean CLL normal coefficient to max(0, 4.8μ/(1+μ)² − 1), and mixes two complete drag coefficients. It uses unit tangential momentum accommodation and unit covered normal accommodation. Keep this prescription separate from the earlier species-specific calculation using the [Mehta formulation](https://doi.org/10.1016/j.asr.2022.05.064). The code omits Ar. The material mass and transfer to NRLMSIS 2.1 remain unresolved for seven-species flight use.

For the Langmuir branch alone, the [50 existing upstream states](../input/goce-flight/flight-two-orbits-50.in) give O partial pressures of 1.9323×10⁻⁵ to 4.0514×10⁻⁵ Pa using the reference code's rounded Boltzmann constant of 1.38×10⁻²³ J/K. With K = 2.89×10⁶ Pa⁻¹ the dimensionless model weight Kp/(1+Kp) ranges from 0.98241 to 0.99153. This diagnostic does not measure surface coverage. SESAM has its own pressure and sticking model and mixes accommodation coefficients.

**Beam evidence.** [Xu et al.](https://doi.org/10.1007/s12567-025-00628-5) measured O scattering at about 4.7 eV on MgF₂-coated cover glass, FEP, Alodine-treated aluminium and FR4. The local supplement contains plots. The authors offer numerical data on request. Seek angle-resolved flux, time-of-flight spectra, response and uncertainties before fitting impulsive and thermal branches. [Jorge et al.](https://doi.org/10.1021/acs.jpcc.5c01627) provide 3D-RAW fits for two of these surfaces. Reserve separate experiments for independent validation. [Endo et al.](https://doi.org/10.1007/s12567-025-00658-z) support VGET tests for Ar on Astro Quartz. [NASA CR-66785](https://ntrs.nasa.gov/citations/19690017577) provides N₂ momentum transfer at 8–200 eV on Echo I, Echo II and Explorer XIX samples. It leaves the joint velocity distributions on GOCE coatings unresolved. The complete [diffuse–CLL](https://doi.org/10.1016/j.ast.2025.111550) O–silica sampling and scaling parameters remain unverified.

**Flight mapping.** All 300 BDF triangles have property ID 1. [Hładczuk et al., §§2.2 and 4, Tables 1–3](https://doi.org/10.1016/j.asr.2025.09.043) provide panel geometry, a coverglass layer, optical properties and rear thermistor locations. Optical reflectivity cannot supply gas accommodation. Resolve exposed coatings, facet assignments, thermal gradients and sensor identity first. In particular check the inconsistent wing pairings in Figs. 1 and 8 and the sign discrepancy for THT10005 in the ESA dictionary.

The [ESA catalogue](https://goce-ds.eo.esa.int/oads/access/collection/GOCE_Telemetry/searchbyfilename?s=*THT100*) lists [12 relevant archives](/data/vtenishe/goce/processed/spacecraft-materials/telemetry/esa-panel-urls.txt) for THT10000–THT10005 and THT10014–THT10019 (°C) through 10 November 2013. Downloads prompt for sign-in. Coverage and quality during the two orbits remain unverified. The [third-party mirror](https://huggingface.co/datasets/patrickfleith/GOCE-satellite-telemtry) index also extends into November, but its checked THT10000 file contains 4,337,091 rows ending at the native timestamp 2013-10-20 23:59:31.141. It supplies zero samples for 28–29 October. The other 11 mirror files were not tested. No sensor temperature was substituted for the prescribed 400 K.

### P1–P5 implementation start and P7 source recovery

**17 December 2026, base revision `3c67b1c`.** Three independent streams took partial CLL, oxygen coverage and 3D-RAW. The main stream developed VGET, acquired nitrogen evidence and located the diffuse–CLL coefficients. No advanced model was fitted to GOCE accelerometry.

| Package | Implementation and verification | Required evidence for the next stage |
|---|---|---|
| P1. Partial CLL | [Numerical verification complete](#p1-independent-flat-plate-comparison). The reciprocal `cll_partial_folded` law and the conditioned SPARTA control have separate schema 1 options. | Use the folded interpretation for reciprocal sensitivity studies. The source provides no gas–material calibration for GOCE. |
| P2. Walker and SESAM | [Reference calculator](tool/oxygen_coverage.py) implements the original Pilinski sphere-pressure and sticking integrals, the pinned six-species Walker RSM branch, and the per-species Mehta Walker variants. Five [test groups](test/test_oxygen_coverage.py) pass, including independent velocity quadrature. The [compiled Walker reference](../test_output/srcOrbiter/goce-gsi-p2-20261217/rsm-oracle.log) reproduces the clean coefficient and both isotherms to roundoff using a stub at the drag-emulator boundary. | Confirm the pressure equation before reproducing Mehta SESAM. The primary Pilinski expression contains a minus sign in the numerator of the error-function term where Mehta Eq. 18 has a plus. The reference calculator requires explicit six-species NRLMSISE-00 inputs. Resolve Ar, atmosphere and exposed surface properties before a GOCE material case. |
| P3. 3D-RAW | [Standalone sampler](../src/models/surface/SurfaceRaw3D.h) models anisotropic Gaussian slopes, visible local normals, recollisions and a square well in a specified material frame. [Tests](test/test_raw3d.cpp) passed projected-flux quadrature, rotation, well energy and thermal equilibrium checks. The deep-well test at a cap of 4,096 microscopic collisions left 653/10,000 FEP and 1,050/10,000 Alodine-coated Al histories unresolved. [Test evidence](../test_output/srcOrbiter/goce-gsi-p3-20261217/standalone.log) · [Deep-well diagnostic](../test_output/srcOrbiter/goce-gsi-p3-20261217/deep-well-diagnostic.log). | Request Jorge's termination and thermal desorption procedure, the reference per-angle outputs and specimen orientation. An unresolved history produces an explicit error status. No 3D-RAW AMPS wall option is exposed. |
| P4. VGET | [Production sampler](../src/models/surface/SurfaceVGET.h) uses the plus root of the two-body momentum/energy equations for specular direction and a thermal flux distribution for desorption. The [standalone test](test/test_vget.cpp) passed 400,000 Ar–Astro Quartz collisions at Table 1 beam speeds and angles. It compared Eq. 6, recoil balance, thermal branch frequencies and flux moments at 371 K, the midpoint of the quoted 368–374 K sample range. The production option requires explicit fit and incidence bounds and rejects collisions outside those bounds. | Request calibrated spectra and condition-by-condition sample temperatures for laboratory comparison. Keep the published Ar fit assigned to Astro Quartz. Separate N₂ parameters remain unavailable. [Endo et al.](https://doi.org/10.1007/s12567-025-00658-z) |
| P5. Beam data | Archived [Cook and Hoffbauer, NASA TP-3701](https://ntrs.nasa.gov/citations/19980003332) as `raw/gas-surface-interaction/nasa/19980003332.pdf`, SHA-256 `ed621db572dda52e18906d1a64df2f3e2a5205ef464c24fd29989780bcdc7ffa`. Tables 5–8 and 21–24 report reduced force components for 1,870 and 3,180 m/s N₂ on solar array material, SiO₂-coated Kapton, Kapton and Z93-coated Al. The derived Nocilla distributions are model fits to those measurements. The older NASA CR-66785 reaches 8–200 eV and uses Echo/Explorer specimens. | Request Xu and Minton's numerical O spectra and flux tables, including angle, sample history and detector response. Seek direct N₂ angle-resolved velocity data near 9 eV on the relevant exposed coatings. The NASA studies supply complementary momentum-transfer benchmarks. Their conditions leave the GOCE scattering parameters unresolved. |

**Linked P1/P4 test.** The GCC 9.4/Open MPI build ran `mpiexec -n 1 <isolated-build>/amps` in two separate test directories. Both [reports](../test_output/srcOrbiter/goce-gsi-p1-p4-linked-20261217/check/gas-surface-interaction.report) are byte-identical and report 617 checks passed and zero failed, including the legacy kernels and both new production dispatch and input paths. The three legacy fatal-input checks also returned the expected errors. The SPARTA angular quadrature gives an equilibrium-incidence output mean squared normal cosine of 0.517982 at eccentricity 0.5, compared with the cosine-law equilibrium mean 0.5. AMPS sampled 0.517473. The VGET branch sample gave 0.24054 thermal desorption probability at 30°, compared with Eq. 7's 0.2415. The [build log](../test_output/srcOrbiter/goce-gsi-p1-p4-linked-20261217/linked-build-complete.log) and executable SHA-256 `9fd89e436fe3f8ae554637e6335e22bdc9af7992679595c30834d57abf6c0c87` identify the tested binary.

**Walker corrections.** [Mehta et al. Table 2](https://doi.org/10.1016/j.asr.2022.05.064) explicitly applies the lower bound of zero to the per-species clean CLL normal accommodation using its own coefficient. This supersedes the earlier instruction to leave negative values untreated when reproducing that prescription. The [Walker RSM implementation](https://github.com/AndrewCWalker/rsm_tool_suite/blob/c3f49d51c66431af6371daf3633db5c84b34af90/RSM_Cd/src/RSM.c#L160-L213) uses mixture mass and a different coefficient. At the bundled RSM input, its clean CLL normal accommodation is 0.1217709046, Freundlich coverage is 1 and Langmuir coverage is 0.9977257324.

**P7. Diffuse–CLL.** The [author-uploaded Appar and Poovathingal manuscript](https://www.researchgate.net/publication/399065709_Gas-Surface_Interaction_Model_for_Very_Low_Earth_Orbit_VLEO_Systems) exposes §5, Tables 2–3 and Appendix 8.1. Table 3 specifies one calibration point for 5 eV atomic O at 60° from the normal on amorphous SiO₂ at 675 K. Its dimensionless energy accommodations are `alpha_n=0.87` and `alpha_t=0.72` (the latter is energy, corresponding to the forward tangential momentum coefficient `1-sqrt(1-alpha_t)`). Diffuse and CLL scale pairs `(d_i,s_i)` are `(4.0,8.0)` normal, `(9.57,2.9)` tangent in the incidence plane and `(3.9,3.9)` transverse. The method adds scaled velocity contributions from both laws on each collision.

Resolve two implementation discrepancies with the authors or published pseudocode. The inspected Table 2 uses an absolute cosine in the diffuse normal term, which is absent as rendered in Eq. 33a. In the transverse direction Table 2 shows the same phase for both contributions, whereas Eq. 33a uses distinct phases. For the Table 3 fit, with both radii independently drawn, the shared phase adds a covariance term to the transverse variance. Writing the dimensionless contributions as A r₁ cos(φ₁) and B r₂ cos(φ₂), the extra term is πAB/4. This makes the transverse RMS 2.12 km/s with shared phase and 1.75 km/s with independent phases, a 21.1% difference. The authors report roughly 18% of their reproduced particles with outgoing energy above the incident energy in this beam case. Score that tail and report separate component histograms, joint angular/energy flux, first impulse moments and reciprocity before selecting a production formulation. Any change in sampling or treatment of the tail needs its own verification.

Rechecked Table 3 against the author-uploaded manuscript and transcribed the eight dimensionless coefficients and their single calibration condition into the [GOCE data archive](/data/vtenishe/goce/processed/gas-surface-interaction/coefficients/dcll-table-3.csv). The authors' original coefficient file and numerical fitting data remain outstanding.

Obtain the final paper via the [publisher](https://doi.org/10.1016/j.ast.2025.111550), [UC3M record](https://researchportal.uc3m.es/display/act579750) or corresponding author [Ahilan Appar](https://aero.uc3m.es/people/ahilan-appar/). Ask for the reference sampler with expected random-draw conventions and numerical data for Figs. 8–9, then the post-impact velocity samples or histograms and fitted coefficient tables across incident energy, angle and wall temperature. Request silica surface preparation, angular conventions, the instrumental response and fit uncertainty. The [related SciTech paper](https://doi.org/10.2514/6.2026-2267) provides complementary O–silica molecular-dynamics conditions. GOCE use requires confirmed gas/surface pairs and independent measurements or qualified molecular dynamics over the encountered domain, including N₂. The one Table 3 fit cannot cover that domain.

### Permanent GOCE surface input archive

The reusable input records now live under `/data/vtenishe/goce`. Use these permanent paths when preparing future cases.

- The [gas–surface interaction archive](/data/vtenishe/goce/processed/gas-surface-interaction/README.md) contains the literature coefficients, benchmark inputs and four native M3 decks with their epoch tables, mesh, AMPS configuration and species list. The deck cases, wall temperature and parameters were checked against M3. The configuration and species list match the original build snapshots.
- The [spacecraft materials archive](/data/vtenishe/goce/processed/spacecraft-materials/README.md) contains the source-linked material inventory, the published wing material stack, panel thermal and optical tables and the ESA telemetry product index. The page image of Table 1 was used to distinguish conductivity values from their superscript source notes. The Table 2 panel normals retain their published rounding and frame.
- Original source documents are indexed from their existing raw directories. The verified Mehta paper was copied from the GRACE raw archive and recorded in the [GOCE raw manifest](/data/vtenishe/goce/manifest.json). A readback check verified the lengths and SHA-256 digests of all 27 processed records and their listed raw sources. [Gas–surface manifest](/data/vtenishe/goce/processed/gas-surface-interaction/manifest.json) · [Materials manifest](/data/vtenishe/goce/processed/spacecraft-materials/manifest.json)

The property archive describes published thermal models and documented material roles. The as-flown coating identities, facet assignments and exposed surface temperatures for the comparison arc remain unresolved.

### P1 independent flat-plate comparison

**Protocol, 17 December 2026, before sampling.** Compare `cll_partial_sparta` with the unmodified [SPARTA CPU collision routine](https://github.com/sparta/sparta/blob/d45cd118e48c77190e32be8163a63e692d91a3e0/src/surf_collide_cll.cpp) and independent quadrature. Use the M1 plate with O and N₂, 7,840 m/s, 400 K, equal translational energy accommodation 0.76 and eccentricity 0 or 0.5 at 0°, 45°, 75° and 85° from the normal. Use one million impacts per case per program and four ranks for AMPS. Match mass and kT across codes, record the different Boltzmann constants, and exclude internal energy. These are numerical controls without an assigned spacecraft coating.

Use four equal bins in squared outgoing normal cosine, four azimuth quadrants starting at the incident tangent, and four equal-probability bins in squared speed from the noncentral chi-square distribution with four degrees of freedom. Check the 64 joint cells, marginal distributions, velocity means, momentum transfer and mean translational energy. Compare each solver to theory and compare the two independent samples using the sum of their estimator variances. Require five standard errors plus the existing dimensionless floor of 10⁻¹⁰ and explicit floating-point accumulation bounds. For fewer than 5,000 stochastic checks the two-sided normal Bonferroni bound at five standard errors is below 0.003. Require angular integrals at doubled quadrature order to agree within 10⁻¹¹. Verify hit counts, outward velocities, force and power accounting independently.

For isotropic equilibrium incidence check the outgoing squared normal cosine against 1/2 separately from agreement with SPARTA. Test normalized forward and reverse angular densities under velocity reversal. A failed physical test prevents attribution to a reciprocal law. [Lord (1995)](https://doi.org/10.1063/1.868557) describes equilibrium preservation in the abstract. Full equations are needed to establish whether his sampler and the CPU code agree.

**Folded branch protocol, before sampling.** The supplied paper gives Eqs. 7–9 on pp. 1159–1160. The user approved a separate `cll_partial_folded` law with the explicit inverse map cos²θ = |cos ψ|. Keep the SPARTA control. Repeat the 16 plate cases with disjoint seeds against the sum of the two hemispherical images, using the same counts, bins, convergence test and statistical criteria. Also check the angular moments at 60° and eccentricity 0.75 through three successive collisions using a sample of ten million trajectories as in Figs. 1–2. Hold speed fixed to isolate direction. For the folded kernel the Legendre mode of degree l decays at each step by the normalized integral of P_l(c)/(1−ec) over [−1,1]. Check the tangential dipole, axial quadrupole and axial fourth mode within five standard errors, and check equilibrium flux and reciprocity separately. The figures lack numerical tables and exact detector aperture. Use their shapes as a qualitative cross-check.

#### P1 results and interpretation

**17 December 2026, base revision `3c67b1c` plus working-tree changes.** P1 implementation and numerical verification are complete for the folded law. This supersedes the earlier P1 primary-source gap. The two models have separate names, parameter tables, runtime input, output identifiers and dispatch. See [the input example](../src/INPUT_FILE.md), [the sampler](../src/models/surface/Surface_particle_interaction.cpp) and [the linked tests](../test/srcGasSurfaceInteractionTest/main.cpp). The existing schema 1 `-case` selector remains unchanged.

The supplied `~/Archive20.zip` passed its ZIP integrity test. The [archived publisher PDF](/data/vtenishe/goce/raw/gas-surface-interaction/lord/1159_1_online.pdf) is R. G. Lord, “Some further extensions of the Cercignani–Lampis gas–surface interaction model,” *Physics of Fluids* **7**(5), 1159–1161 (1995), [DOI 10.1063/1.868557](https://doi.org/10.1063/1.868557). Its SHA-256 is `17a31303c44f73801677d8eced0f750b13a6dbb1b17df7b3d463eade4206c74f`. Section II supplies the unit-sphere construction, the cosine-to-hemisphere map and the angular experiment. The paper does not specify the inverse for a negative mapped normal or give the detector solid angle and raw counts. It supplies no GOCE coating coefficients.

Write μ = cos²θ and keep the physical azimuth. The equilibrium incidence measure is uniform in μ and azimuth. For two mapped directions i and r and c = i·r, Eq. 8 normalized on the sphere gives f(c) = e/[4π atanh(e)(1−ec)], with the uniform limit at e = 0. Let R reverse the mapped normal only. The user-approved `cll_partial_folded` inverse keeps the tangents and uses the absolute mapped normal. Its density f(i·r) + f(i·Rr) integrates to one over the hemisphere and is symmetric because R is symmetric. Reversing both physical tangents also leaves the dot products unchanged. The equal-accommodation speed law is the radius of a four-dimensional Gaussian update with the wall Maxwellian flux as its stationary speed law. Speed and direction are sampled independently at fixed incidence. Internal modes are outside this experiment.

The [SPARTA CPU model](https://github.com/sparta/sparta/blob/d45cd118e48c77190e32be8163a63e692d91a3e0/src/surf_collide_cll.cpp) conditions on the upper hemisphere. For e = 0.5 its normal-incidence normalization integral is 1.26186 times its grazing limit. The [equilibrium diagnostic](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/partial-cll/sparta-equilibrium.json) gives mean outgoing μ of 0.517801 ± 0.000288 (one standard error) against quadrature 0.517982 and equilibrium 0.5. At e = 0 it gives 0.499841 ± 0.000289. Retain `cll_partial_sparta` for code comparison. For a reciprocal sensitivity study use `cll_partial_folded`. The fold is an explicit interpretation consistent with the published curve shapes. Equivalence to Lord's unpublished implementation remains unconfirmed.

| Test | Result |
|---|---|
| [Linked gas–surface test](../test_output/srcOrbiter/goce-gsi-p1-plate-20261217-oyf6FZl1/folded/unit-run/gas-surface-interaction.report) | 641/641 checks passed on one rank. All 617 earlier check lines were unchanged. Three unset-input cases each exited with status 1 and the expected diagnostic. The generic input suite passed 7/7. |
| Folded equilibrium incident flux, e = 0.5, a = 0.76 | One million samples gave mean μ = 0.4999477 and mean E/(kT) = 2.001477, against 0.5 and 2. The joint energy, polar and tangential sign reversal test gave χ² = 127.226 for 120 degrees of freedom, below 197.46. |
| Lord Figs. 1–2 angular conditions | Ten million histories at 60° incidence and e = 0.75 with a = 0 to hold speed fixed. All 30 million collisions preserved speed and gave outward particles. All nine angular moments after one, two and three reflections agreed with the Legendre calculation within 0.96 standard errors. The operational test checks moments, independent of the aperture in the published figures. |
| [Folded plate](../test_output/srcOrbiter/goce-gsi-p1-plate-20261217-oyf6FZl1/folded/plate-checks.csv) | 16 cases, 16 million AMPS hits, 1,648/1,648 checks passed. Largest standardized deviation 4.47. |
| [SPARTA control plate](../test_output/srcOrbiter/goce-gsi-p1-plate-20261217-oyf6FZl1/plate-checks.csv) | 16 cases, 16 million hits per solver, 4,208/4,208 numerical checks passed. Largest standardized deviation 4.43. The separate physical equilibrium test fails for the conditioned model at e = 0.5. |
| [Combined-build regression](../test_output/srcOrbiter/goce-gsi-p1-plate-20261217-oyf6FZl1/replay/comparison.csv) | Repeated all 16 conditioned cases on the build containing both laws. All 48 velocity, summary and component files matched byte for byte. The M1 generator also reproduced its four original decks byte for byte. |

A launcher interruption left one N₂ run without a recorded exit. The incomplete directory was preserved as `interrupted-n2-cosine-85` and excluded. The remaining five cases ran to completion. The two plate families contain 3,888 and 1,328 stochastic checks respectively. The joint nominal two-sided normal Bonferroni bound at 5σ is approximately 0.00299. The linked and equilibrium diagnostics are separate. No flight residuals entered these tests. The full sphere and flight nightlies were not rerun in this P1 experiment. D2 orbital sensitivity runs remain separate work.

[Comparison figure (PDF)](../test_output/srcOrbiter/goce-gsi-p1-plate-20261217-oyf6FZl1/figure/partial-cll.pdf) · [PNG](../test_output/srcOrbiter/goce-gsi-p1-plate-20261217-oyf6FZl1/figure/partial-cll.png) · [EPS](../test_output/srcOrbiter/goce-gsi-p1-plate-20261217-oyf6FZl1/figure/partial-cll.eps) · [Angular densities](../test_output/srcOrbiter/goce-gsi-p1-plate-20261217-oyf6FZl1/figure/angular-density.csv) · [Linked moments](../test_output/srcOrbiter/goce-gsi-p1-plate-20261217-oyf6FZl1/figure/linked-moments.csv). Panels A–B are analytical densities per physical steradian. Panel C uses the actual AMPS report. The published counts were not digitized.

#### P1 inputs and reproduction

Permanent copies are under [the benchmark directory](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/partial-cll/). It contains the [paper parameters](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/partial-cll/lord-1995.json), the two sets of `.input` and `.in` decks and the [external reference](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/partial-cll/sparta-cpu.csv). The [processed manifest](/data/vtenishe/goce/processed/gas-surface-interaction/manifest.json) and [raw manifest](/data/vtenishe/goce/manifest.json) record the provenance. All 31 processed GSI records and their referenced raw digests were checked. The [SPARTA archive](/data/vtenishe/goce/raw/gas-surface-interaction/sparta/sparta-d45cd118e48c77190e32be8163a63e692d91a3e0.tar.gz) has SHA-256 `08c2af312bc415cd9cf66e988b873843b778e32ae684de7fb8a8ec7e61133253`. Preserve the SPARTA GPL license and publisher PDF access restrictions.

GCC 9.4.0 and Open MPI 4.0.3 built the isolated AMPS executables with OpenMP off and the Mersenne Twister. The final SHA-256 values are `7fb6c6d02abe284e889b852f7ebb18c7ab76b925cce02eaa26834e013e54ada4` (O), `ce4a95fb314b710a362e12a514a23b80112949ea9e1216d96fd60b57d4f5ae21` (N₂), `3cf15bc8b2d6d249567927cf6c0e65e3e47850c1decc28746506443c9154b4c7` (linked test). [Build logs and run records](../test_output/srcOrbiter/goce-gsi-p1-plate-20261217-oyf6FZl1/folded/). The [external driver](test/sparta_partial_plate.cpp) calls the original serial SPARTA CPU collision routine for every impact. The AMPS constant 1.3806503×10⁻²³ J/K differs from SPARTA's 1.380649×10⁻²³ J/K. The reference sets 400.0003766344669 K in SPARTA to match the exact kT at AMPS 400 K using identical molecular masses.

From the configured AMPS root, use a fresh result directory. The [plate driver](test/partial_cll_plate.py) assigns explicit AMPS seed blocks starting at 221000 and 241000. Species and wall settings have distinct offsets, followed by ten times the incidence in degrees and the MPI rank. SPARTA uses the separate serial Knuth generator. The driver checks the command exit, particle accounting, configuration and native force records.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
p=$(mktemp -d "$PWD/test_output/srcOrbiter/partial-cll-XXXXXXXX")
driver=srcOrbiter/test/partial_cll_plate.py
bench=/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/partial-cll
rev=d45cd118e48c77190e32be8163a63e692d91a3e0
tar -xf "/data/vtenishe/goce/raw/gas-surface-interaction/sparta/sparta-$rev.tar.gz" -C "$p"
spa="$p/sparta-$rev/src"
make -C "$spa" mpi-stubs
make -C "$spa" -j 10 mode=lib serial
g++ -O3 -std=c++11 -I"$spa" -I"$spa/STUBS" srcOrbiter/test/sparta_partial_plate.cpp \
  "$spa/libsparta_serial.a" "$spa/STUBS/libmpi_stubs.a" -o "$p/sparta-plate"
/usr/bin/python3 -B "$driver" prepare "$p"
/usr/bin/python3 -B "$driver" prepare "$p/folded" --folded
/usr/bin/python3 -B "$driver" sparta "$p"
```

Build the two single-species applications as in [the M1 instructions](#reproduce-the-o-and-n₂-plate-checks), with the generated `.input` files from `$p/decks` in the respective `input/test/` folders. Use `$p/o-tree` and `$p/n2-tree` as the configured build roots. Build `test/gas-surface-interaction` in a third tree `$p/unit-tree` with model data path `.`. Use the same binaries for both plate families. Each invocation writes to fresh case directories.

```bash
ln -s "$p/o-tree" "$p/n2-tree" "$p/folded/"
/usr/bin/python3 -B "$driver" amps "$p"
/usr/bin/python3 -B "$driver" check "$p"
/usr/bin/python3 -B "$driver" amps "$p/folded" --folded
/usr/bin/python3 -B "$driver" check "$p/folded" --folded
mkdir "$p/unit-run"
(cd "$p/unit-run" && mpiexec -n 1 "$p/unit-tree/amps" > linked-test.log 2>&1)
/usr/bin/python3 -B srcOrbiter/tool/plot_partial_cll.py \
  "$p/unit-run/gas-surface-interaction.report" "$bench/lord-1995.json" "$p/figure"
```

### D2 GOCE two-orbit folded partial CLL comparison

**17 December 2026, solver revision `129238f93466c4ebe4b05e8d2a85a682d6a8fecb`.**
D2 adds two prescribed angular-scattering settings to the four completed M3
controls. Both use `cll_partial_folded`, translational energy accommodation
0.76 for all seven neutral gases, and a 400 K wall. Eccentricities 0 and 0.5
share the same speed law and different angular scattering. The coefficients
are numerical controls without a GOCE coating assignment.

The two schema 1 decks
[`flight-two-orbits-50-folded-e0.in`](../input/goce-flight/flight-two-orbits-50-folded-e0.in)
and [`flight-two-orbits-50-folded-e05.in`](../input/goce-flight/flight-two-orbits-50-folded-e05.in)
retain the original 50 UTC epochs, attitude and inflow, geometry,
and sampling schedule. Their common wall blocks and seeds are the only
changes relative to the archived DRIA deck. Seed bases advance in
groups of six from 2014000000. Together the runs use 600 distinct rank
seeds, disjoint from the retained M2 and M3 schedules. The 50 states
span 2013-10-28 21:02:20.192835 through 2013-10-29 00:00:00 UTC.

The campaign starts after the gas–surface unit, flat-plate, both sphere,
and GOCE epoch-042 regressions and a six-rank replay of M3 DRIA
`two-orbits-025`. The replay checks the final force record and seven
windows each of force and force components against the native M3 files,
excluding only the runtime input path. The flight build uses GCC 9.4.0,
Open MPI 4.0.3, OpenMP off and `-model-data-path=.`.
[Build receipt](../test_output/srcOrbiter/goce-gsi-d2-20261217-DxeUAnz5/build.json)
· [Campaign logs and status](../test_output/srcOrbiter/goce-gsi-d2-20261217-DxeUAnz5/).

From the repository root run the D2 driver with the audited M3 archive
available. Set `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1` and
`MPLBACKEND=Agg`. The first invocation expects a fresh campaign directory.
The receipt identifies the reproducible input decks and the flight
executable. Each run uses six ranks and the launcher allows three
simultaneous cases on separate physical cores.

```bash
d2=test_output/srcOrbiter/goce-gsi-d2-20261217-DxeUAnz5
driver=studies/spacecraft_drag/flight/goce_partial_cll_campaign.py
/usr/bin/python3 -B "$driver" "$d2/campaign" prepare "$d2/build.json"
/usr/bin/python3 -B "$driver" "$d2/campaign" replay
/usr/bin/python3 -B "$driver" "$d2/campaign" run --jobs 3
/usr/bin/python3 -B "$driver" "$d2/campaign" report "$d2/comparison"
```

The report requires a native audit of all 300 runs. It uses the same
time-weighted arc statistics and Level 1b EGG projections as M3.
The relative errors compare each of the two X pairs separately.
Three numerical contrasts cover each folded law versus DRIA and
eccentricity 0.5 versus 0. Their deceleration bands use the
independent-hit approximation and a separate simultaneous correction
for the 150 epoch contrasts and the three arc contrasts. EGG residuals
retain instrument bias and non-drag acceleration. The existing arc
continues to serve as a development comparison.

The rebuilt linked unit test passed 641/641 checks and the generic parser
passed 7/7. The 200-case M3 report was regenerated and all six comparison
and summary files matched the originals byte for byte. The six-rank DRIA
replay completed in 457.6 seconds and matched all 15 native force records.
The first MPI session was interrupted during the GOCE nightly. The
interrupted run is retained separately. All 40 flat-plate cases had
completed with status 0 before the interruption. The resumed Table check
produced an empty difference file.

At 14:55 CST both eight-rank sphere regressions and the four-rank GOCE
epoch-042 nightly passed with empty difference files. The sphere check
retry used the system Python after the default environment reported a
missing NumPy dependency. The detached campaign then started all three
six-rank workers on disjoint physical cores. The two additional settings
use the frozen M3 grid with the new folded-law deck parameters
described above. The launcher records solver exits, audits native
sampling windows, and publishes the report only after all 100 new
cases pass. See [the live phase record](../test_output/srcOrbiter/goce-gsi-d2-20261217-DxeUAnz5/phase).

#### D2 results

**Completed 17 December 2026 at 20:31 CST.** All 100 new cases passed on
six MPI ranks, with 700 force sampling windows. The campaign used 96.94
rank-hours over 5 hours 36 minutes of elapsed time. Median job runtimes
were 11.01 minutes for eccentricity 0 and 10.54 minutes for eccentricity
0.5. The report reaudited the 200 M3 runs from native files and confirmed
300 matched model–epoch rows, 150 planned numerical contrasts and 2,100
species component rows. A separate readback reproduced the six arc means,
both EGG residual series and their time-weighted RMSEs, and confirmed
normal and tangential force closure across the seven species per run.

At fixed speed accommodation and 400 K, increasing eccentricity from 0
to 0.5 reduced mean along-track deceleration by 0.40467 µm/s² (3.03%).
The conditional 95% simultaneous half-width for this difference is
0.02527 µm/s². The drag area difference is −0.11843 m². The signed mean
along-track force changed by +0.44710 mN from local tangential transfer
and −0.04156 mN from local normal transfer. The point estimates show
lower deceleration at all 50 epochs, and the simultaneous bands exclude
zero at 48. These estimates use independent seeds and the
independent-hit uncertainty model. The median relative per-run standard
deviations for the two folded controls are 0.384% and 0.386%. Each run
exceeded the 0.2% flight-comparison precision goal.

| Wall law | Time-weighted mean deceleration, µm/s² | Mean drag area, m² | EGG X 1–4 RMSE, µm/s² | EGG X 3–6 RMSE, µm/s² |
|---|---:|---:|---:|---:|
| DRIA | 13.268 | 3.871 | 1.658 | 1.846 |
| Diffuse | 11.953 | 3.489 | 2.461 | 2.840 |
| Maxwell | 11.685 | 3.408 | 2.650 | 3.051 |
| CLL | 11.206 | 3.266 | 3.042 | 3.469 |
| Folded partial CLL, eccentricity 0 | 13.377 | 3.902 | 1.630 | 1.790 |
| Folded partial CLL, eccentricity 0.5 | 12.972 | 3.783 | 1.781 | 2.034 |

The zero-eccentricity case has the smallest descriptive RMSE against each
EGG X pair on the inspected arc. Its RMSE is 1.69% and 3.03% below DRIA,
respectively. EGG accelerometry retains instrument bias and non-drag
terms. The folded-law coefficients are prescribed sensitivity settings.
Independent flight evaluation still requires a corrected observable and
a separate preregistered arc.

[Deceleration and drag area](../test_output/srcOrbiter/goce-gsi-d2-20261217-DxeUAnz5/comparison/wall-comparison-time.pdf)
· [Relative errors](../test_output/srcOrbiter/goce-gsi-d2-20261217-DxeUAnz5/comparison/wall-comparison-relative-error.pdf)
· [Angular and force contrast](../test_output/srcOrbiter/goce-gsi-d2-20261217-DxeUAnz5/comparison/folded-angular-contrast.pdf)
· [Arc models](../test_output/srcOrbiter/goce-gsi-d2-20261217-DxeUAnz5/comparison/arc-models.csv)
· [EGG residual statistics](../test_output/srcOrbiter/goce-gsi-d2-20261217-DxeUAnz5/comparison/arc-egg-residuals.csv)
· [Arc contrasts](../test_output/srcOrbiter/goce-gsi-d2-20261217-DxeUAnz5/comparison/arc-contrasts.csv)
· [Species forces](../test_output/srcOrbiter/goce-gsi-d2-20261217-DxeUAnz5/comparison/species-force-components.csv).

### Unified input, oxygen coverage and drag-area decomposition

Work began on 17 December 2026 from AMPS revision `0796175`. The three
streams use the archived D2/M3 inputs and force records.

#### D3 named epochs and wall settings

The [combined input](../input/goce-flight/flight-two-orbits-50-six-walls.in)
contains the 50 original epochs and six complete wall settings. Select the
epoch with `-case` and the wall with `-wall` or `--surface-model`. The
combined deck requires six ranks. Its wall offsets of 0, 300, 600, 900,
896600 and 896900 preserve the 1,800 original rank seeds across the
300 combinations. These are replay seeds. Independent repeats require a
separate seed allocation.

```bash
deck=input/goce-flight/flight-two-orbits-50-six-walls.in
mpiexec -n 6 ./amps -i "$deck" --check-all
mpiexec -n 6 ./amps -i "$deck" -case two-orbits-025 -wall folded-e05 --check-input
```

The linked six-rank preflight on the clean generated build checked all
300 selections and all 1,800 rank seeds. A comparison of 18 linked receipts confirmed
agreement with schema 1 for all six walls at the first, middle and final
epochs. It compared inflow, time-step reference speed, iteration limit,
wall settings and final seeds. AMPS retains source copies in its
generated build tree. The clean build was needed to include the last
structural input checks.
[Preflight log](../test_output/srcOrbiter/goce-gsi-d3-sLdEn3ZM/full-deck-final/full-deck-check-all.log)
· [Receipt comparison and binary hash](../test_output/srcOrbiter/goce-gsi-d3-sLdEn3ZM/full-deck-final/full-deck-receipts.json).

The clean `goce-flight` build used GCC 9.4, Open MPI 4.0.3, OpenMP
off and `-model-data-path=.`. All seven generic input tests and all
24 linked CLI and MPI checks passed. The linked checks include fixed
inflow, nested or conflicting settings, invalid seed ranges, wrong
rank counts and disagreement between ranks.
[Build receipt](../test_output/srcOrbiter/goce-gsi-d3-sLdEn3ZM/d3-final-build.json)
· [Linked input test summary](../test_output/srcOrbiter/goce-gsi-d3-sLdEn3ZM/final-preflight/summary.log).

The four-rank `GOCE-wall-selection` Table test passed its generated
Rundir, Run and Check targets on the clean build. The two epochs and
two walls matched their schema 1 force references with an empty
difference file. The nightly uses the first force window for its
regression. [Table run log](../test_output/srcOrbiter/goce-gsi-d3-sLdEn3ZM/table-run.log).

A six-rank replay of `two-orbits-025` with `folded-e05` on the
earlier linked D3 build reproduced the archived schema 1 final force
and all seven force and force-component windows exactly after removing
the path, wall label and digest from the runtime provenance. That build
exercised the same selector, seed arithmetic and solver path. The fresh
build checks also cover the final parser validation logic.
[Replay result](../test_output/srcOrbiter/goce-gsi-d3-sLdEn3ZM/full-flight-replay/replay.json).

#### P2 atomic-oxygen coverage

The [coverage driver](tool/goce_oxygen_coverage.py) compares five
published formulation and isotherm combinations at the same 50 GOCE
states with NRLMSISE-00 and the archived NRLMSIS 2.1 inputs. Six local
verification groups passed. A second build reproduced the 500 table
rows and native atmosphere file byte for byte. The NRLMSISE-00 source
has SHA-256 `cce0420e90781c256bc6705c4cc8056b054812d6308adccb7081bf09af0d44cb`.
[NRL source](/data/vtenishe/nrlmsis/raw/NRLMSISE-00.FOR)
· [Manifest](../test_output/srcOrbiter/goce-gsi-p2-coverage/report/manifest.json)
· [Coverage table](../test_output/srcOrbiter/goce-gsi-p2-coverage/report/oxygen-coverage.csv).

Atomic-oxygen number density from NRLMSIS 2.1 was 12.32–15.17% lower
on this arc. Feeding the 2.1 states into the Pilinski pressure and
coverage calculation reduced the model's covered fraction by
0.070–0.156 percentage points. The primary Pilinski pressure expression
agrees with direct velocity quadrature. Mehta Eq. 18 prints the opposite
sign in the highest inverse-speed term and Eq. 19 places inverse thermal
speed in the denominator of the speed ratio. Page inspection confirms
that the Mehta sticking integral agrees with the Pilinski form at the
same transition temperature. The diagnostic applies the verified
Pilinski pressure expression and does not infer a GOCE force. The
as-flown coating and surface mass, an Ar scattering prescription, and
the relation of the published bulk-temperature DRIA formulation to the
AMPS per-impact law remain open.
[Pilinski et al.](https://doi.org/10.2514/1.A32348)
· [Mehta et al., p. 5451](https://pure.tudelft.nl/ws/portalfiles/portal/172534820/1_s2.0_S0273117722004458_main.pdf#page=10).

#### Effective drag area

The [decomposition tool](tool/goce_drag_area_decomposition.py) checked
`C_D A_proj = F_drag/(ρ|U|²/2)` in 300 model–epoch records, all
2,100 species contributions and 600 product differences. For the 50
flow directions the AMPS raster area exceeded the planar union of the
300 projected BDF triangles by 0.306–0.639%. The projected-area bias affects the
reported coefficient. The force-based effective drag area uses dynamic
pressure and is independent of the reference area.

Between `two-orbits-022` and `two-orbits-028`, the relative flow moves
from 0.085° to 3.174° off the negative mesh x axis. The AMPS projected
area increases from 0.83448 to 1.41098 m², while DRIA's drag coefficient
decreases from 4.49843 to 2.88916. The exact two-point product split
gives +2.12949 m² from the projected-area term and −1.80677 m² from the
coefficient term, for a net +0.32271 m². Because both inputs change with
the orbital state, these arithmetic terms do not isolate physical causes.
[Six-wall time series](../test_output/srcOrbiter/goce-drag-area-decomposition-20261217/drag-area-vs-time.pdf)
· [DRIA and species decomposition](../test_output/srcOrbiter/goce-drag-area-decomposition-20261217/dria-arithmetic-decomposition.pdf)
· [Methods and reproduction](../test_output/srcOrbiter/goce-drag-area-decomposition-20261217/README.md).

The controlled DRIA pilot uses `two-orbits-022` as the baseline and
substitutes the direction, speed, mixture and temperature of
`two-orbits-028` singly and jointly. The mesh, mass density, wall and
time-step reference speed are fixed. Scaling all number densities for the
high-projected-area mixture by 1.08957044 preserves its mass fractions
and matches the baseline mass density. These substitutions are solver
sensitivity cases. The archive comparison uses the native orbital states.
The six pilot cases use independent six-rank seed blocks in
`2014100000–2014100035` and the archived D2 executable. The joint result
can be compared with the sum of the four single-factor effects using
the covariance implied by their shared baseline.
[Pilot driver](tool/goce_drag_inflow_pilot.py)
· [Pilot conditions](../test_output/srcOrbiter/goce-drag-inflow-pilot-20261217-J4NV7gl7/run/pilot.json)
· [Execution log](../test_output/srcOrbiter/goce-drag-inflow-pilot-20261217-J4NV7gl7/launch.log).

All six pilot runs passed their native-output audits at 23:46 CST on
17 December. The response is the force projection along the relative
flow divided by dynamic pressure. Relative to the independently seeded
baseline of 3.77999 m², the pilot gave the following differences. The
reported standard deviations are conditional on independent impacts
within each run and independent seeds between runs.

| Input substitution | Drag-area change, m² | Estimated standard deviation, m² |
|---|---:|---:|
| Relative-flow direction | +0.32141 | 0.02147 |
| Relative speed | −0.01351 | 0.02077 |
| Neutral composition | −0.00065 | 0.02071 |
| Gas temperature | +0.06075 | 0.02089 |
| All four together | +0.36214 | 0.02150 |

The relative-flow direction gives the largest measured response in
this local DRIA pilot. The direction substitution changes both the
silhouette and the distribution of incident angles across the mesh.
The temperature substitution increases the gas temperature from
930.27 to 997.96 K. A collisionless reweighting of the seven archived
species forces predicts a mixture contribution of −0.00212 m² for
these endpoints, consistent with the pilot's sampling variation.
The joint change minus the sum of the four separate changes is
−0.00586 ± 0.05552 m² (one estimated standard deviation with the
shared baseline included). Single-run uncertainties limit inference
about small effects and interactions. The result is conditional on
the selected pair of states, mesh and DRIA settings.
[Pilot results](../test_output/srcOrbiter/goce-drag-inflow-pilot-20261217-J4NV7gl7/run/inflow-pilot.csv)
· [Joint contrast](../test_output/srcOrbiter/goce-drag-inflow-pilot-20261217-J4NV7gl7/run/inflow-pilot-interaction.json).

#### Preliminary composition and sampling estimates, 18 December 2026

Using the existing pilot baseline `two-orbits-022`, hold the mesh-frame
velocity, gas temperature, total mass density and wall fixed. For each
of the six wall settings, reweight the archived species responses over
the 50 modeled mixtures. In collisionless flow with fixed wall properties
the expected force of species i is proportional to its incident density.
Thus for mixture j the drag area is the sum over species of
`mass_fraction(j,i) × drag_area_per_mass_fraction_m2(022,i)`.
The native-state reconstruction using each epoch's own response agreed
with all 300 archived drag areas within 1e-12 m².

For DRIA the 50 reweighted estimates span 3.72098–3.79533 m², a range
of 1.98% of the reference value. The change from mixture 022 to 028
alone is −0.00212 m². The full range depends on the choice of reference
state. The 50 estimates share the same seven sampled responses, so their
sampling errors are correlated. This calculation applies to the six
prescribed controls. A coverage-dependent wall would need its response
recomputed as the oxygen state changes.
[Species data](../test_output/srcOrbiter/goce-drag-area-decomposition-20261217/species-drag-area.csv).

Across the 300 archived cases the median of
`100 × along_hit_sigma_um_s2 / abs(deceleration_um_s2)` is 0.3946%.
If independent-run precision scales as the inverse square root of
exposure, rounding up the squared ratio to the 0.2% target gives four
total exposures at 168 points and five at 132. These are estimates for
planning the fixed-state convergence tests. Verify the scaling with
independent seeds and particle counts before sizing the full campaign.
[Run-level estimates](../test_output/srcOrbiter/goce-gsi-d2-20261217-DxeUAnz5/comparison/wall-comparison.csv).

### Stage 1 convergence, oxygen coverage and composition

Stage 1 began on 18 December 2026 from revision `0796175` and the
verified D3 working tree. Its three streams use the existing GOCE
archives and keep their new run directories separate from the archived
comparisons.

#### N1 particle-number and seed convergence

The first timing pilot uses DRIA at the prespecified midpoint
`two-orbits-025`. There are two independent seeds at each of
`ReferenceInjectionParticleNumber=500` and `1000`, with six MPI ranks,
one thread per rank and the normal final window of 1,000 iterations.
The seed blocks occupy 2014200000–2014200023. The two levels hold the
inflow, wall, geometry, time step and sampling schedule fixed. They
change the statistical particle weight through the reference injection
setting. Use measured counts and weights to verify that refinement.
Two seeds per level can check runtime and identify gross scaling
problems. They give limited evidence for the seed variance. The four
other prespecified epochs remain for the expanded convergence design.
[Pilot manifest](../test_output/srcOrbiter/goce-stage1-n1-9IMfCTD4/pilot.json).

The 500-level and 1000-level queues began at 00:56:51 and 01:03:48
CST, respectively. Each queue runs its two cases sequentially on six
dedicated cores. The new build's generated sources match the 500-level
build with the single change in the reference injection count.
[Reproduction and status](../test_output/srcOrbiter/goce-stage1-n1-9IMfCTD4/README.md)
· [Run results](../test_output/srcOrbiter/goce-stage1-n1-9IMfCTD4/results.json).

The startup check confirmed half the statistical weight for all seven
species at the higher reference count, to the precision of the logs.
The first populated 100-iteration window contains 11,549 and 22,849
impacts at the two levels. This transient sample checks whether the
configured refinement took effect. The convergence comparison uses the
final windows.
[Startup check](../test_output/srcOrbiter/goce-stage1-n1-9IMfCTD4/startup.json).

**Pilot complete at 02:04:29 CST on 18 December 2026.** All four
final 1,000-iteration force samples passed the native-output audit.
The table gives the mean of two independent seeds at each level.
The sampling uncertainties use the independent-impact estimate
in each force record and independent seeds between runs.

| Reference injection count | Mean final impacts | Mean deceleration, µm/s² | Estimated uncertainty per run | Estimated uncertainty of the two-run mean |
|---|---:|---:|---:|---:|
| 500 | 292,861 | 8.60847 | 0.374% | 0.264% |
| 1,000 | 586,819 | 8.62167 | 0.264% | 0.187% |

The refined level gives 2.004 times as many impacts and 29.3% lower
estimated per-run uncertainty. Its mean deceleration is higher by
0.01320 ± 0.02789 µm/s², with a one-standard-deviation uncertainty
under the impact model. Sample standard deviations across the two
seeds are 0.00140 and 0.01351 µm/s² at the two levels. Two seeds at
one state provide only one degree of freedom per estimate. The
0.187% figure is conditional precision for the refined two-run mean
at this state. The broader convergence study remains open.
[Final audited results](../test_output/srcOrbiter/goce-stage1-n1-9IMfCTD4/results.json).

#### P2 clean and oxygen-covered CLL endpoints

The [Walker driver](tool/walker_endpoints.py) generates paired schema 2
wall selections from a documented NRLMSISE-00 reference state and
substrate mass. It supports the Walker RSM common-coefficient rule and the
Mehta species-specific CLL rule. It checks each endpoint's native force
and input echo before applying the calculated oxygen coverage as a
weight on the complete-body scalar drag. SESAM and the Walker DRIA
branch remain reference calculations pending qualification of their
bulk-temperature formulations against an AMPS kernel.

The public pure-O RSM example, backed by the pinned compiled reference,
gives a clean CLL normal accommodation of 0.1217709045527 and a Langmuir
weight of 0.9977257324279. The native integration test applies those
endpoints to the GOCE mesh with a prescribed 300 K wall and flow along
the negative mesh x axis. Each endpoint uses three ranks. Both initial
25-iteration samples contain zero impacts and were rejected by the
drag audit. The four archived D3 nightly reference runs also sampled
this startup window. They verify selector and startup behavior. Their
force references cannot detect a change in nonzero drag. The separate
D3 six-rank replay includes all populated force windows.

The P2 retry requests 175 iterations, which selects the subsequent
200-iteration force window. This is an implementation check with
numerical control inputs. GOCE material assignments and a
seven-species scattering prescription remain open.
[Retry deck](../test_output/srcOrbiter/goce-stage1-p2-oxygen-build-V1C0wXqL/endpoint-smoke-200/walker.in)
· [Pinned C calculation](../test_output/srcOrbiter/goce-gsi-p2-20261217/rsm-oracle.log).

Both retry endpoints passed on 18 December at 01:08:52 CST. With
6,120 clean and 5,972 covered impacts, the scalar drag areas were
4.67009 and 3.23959 m². The Walker interpolation gives 3.24284 m²
and 0.02423097 N. Independent Decimal arithmetic reproduced the
interpolation from the native force records. All five endpoint
verification groups and the six preceding coverage groups passed.
[Native mixture result](../test_output/srcOrbiter/goce-stage1-p2-oxygen-build-V1C0wXqL/endpoint-smoke-200/mixed-drag.json)
· [Independent readback](../test_output/srcOrbiter/goce-p2-stage1-20261218/native-verification.json).

#### F1 atmospheric composition sensitivity

The [composition driver](tool/goce_composition_sensitivity.py) uses
the six collisionless wall settings and varies the modeled mass
fractions over all 50 epochs. It holds velocity, temperature, geometry,
total density and wall settings at each reference epoch. Independent
readback reproduced all 15,000 contrasts, 300 native drag areas and
2,100 fixed-reference species contributions.

At reference epoch 022 the six wall settings give a 1.388–2.266%
peak-to-peak spread from composition alone. The DRIA result is 1.981%
at that state. Its peak-to-peak spread ranges from 1.485% to 2.205%
with different reference states. At reference 022, the DRIA difference
between its minimum and maximum mixture is +0.07435 m². The oxygen
contribution is +0.66469 m² and the nitrogen molecule contribution is
−0.55884 m². The other five gases account for the remainder.

For the DRIA 022-to-028 mixture contrast, the archive reweighting gives
−0.00212 ± 0.00035 m² and the independent pilot gives
−0.00065 ± 0.02071 m². These are one-standard-deviation estimates
conditional on independent impacts. The composition estimates share
the per-species responses at each reference epoch. The spread across
reference states includes their sampling scatter as well as the
physical differences in reference flow.
[Figure](../test_output/srcOrbiter/goce-composition-f1-20261218/composition-sensitivity.pdf)
· [Reproduction and results](../test_output/srcOrbiter/goce-composition-f1-20261218/README.md).

### Phase 2 projected area, facet materials and controlled inflow

Work began on 18 December 2026 at base revision `54624a1`.
The [Phase 2 design](GOCE_PHASE2.md) describes the shared input,
implementation and linked verification. The 50-epoch baseline decks
retain their original raster and wall settings.

The opt-in pixel-center raster was checked at six resolutions for
all 50 GOCE headings against the independent GEOS triangle union.
The corrected 2,000-pixel grid misses the 0.1% maximum-error criterion
for the tested headings at 0.11201%. The 4,000-pixel corrected default
gives 0.06084% maximum error and 0.01761% RMS error. The legacy grid
overestimates area by 0.30637–0.63857%. The analytical and partitioned
raster tests passed. The comparison table reproduced with the
sanitized raster build.
[Projection design](GOCE_PROJECTED_AREA.md)
· [Resolution study](../test_output/srcOrbiter/goce-phase2-projection-HPUefaxr/convergence-qualified/summary.json).

The initial material interface used one NASTRAN BDF and explicit assignments
by original CTRIA3 element ID and SHA-256. The native attribute implementation
below supersedes that interface. Each material has one law, a wall
temperature and the required species coefficients. The software controls
use DRIA and CLL settings and leave the actual GOCE coating assignments
open. Uniform and material walls share the production scattering kernels
and force accounting.
[Material interface](MATERIAL_BOUNDARIES.md)
· [Linked build and controls](../test_output/srcOrbiter/goce-phase2-linked-20261218-DrASr2zt/).

The initial linked suite passed six positive controls and six
pre-injection rejections at 10:52 CST. The uniform and homogeneous
material paths reproduced the D3 force and component histories.
Renumbering the mixed-wall mesh left all native force samples
unchanged. The corrected raster altered the reference area from
1.13652456 to 1.13172349 m² at epoch 001 with identical force history.
The clean build also verifies the material startup report against the
native force receipt. Before the final display-only adjustment, the
linked compatibility probe verified all 300 old schema 2 selections
and matched representative schema 1 and schema 2 receipts to D3.
[Linked details and archived results](GOCE_PHASE2.md#linked-results).

The controlled inflow campaign launched at 10:37 CST. Two archived
DRIA baseline states, 013 and 038, are used for the two chronological
halves. Direction, relative speed and temperature substitutions are
selected by the largest respective inflow difference within each half.
Each reference uses three separate substitutions and one joint
substitution. Eight six-rank jobs keep the reference density, composition,
wall, mesh, numerical time step and final sampling window fixed.
[Inflow design](GOCE_CONTROLLED_INFLOW.md)
· [Campaign receipt](../test_output/srcOrbiter/goce-f2-controlled-inflow-20261218-C4JVlkWL/run/design.json)
· [Execution log](../test_output/srcOrbiter/goce-f2-controlled-inflow-20261218-C4JVlkWL/launch.log).

All eight inflow runs completed and passed the native force audit at
11:00 CST. Independent readback reproduced the effective drag area,
signed along-track acceleration and sampling uncertainty. The
perturbations use the archived collisionless DRIA solver. The uncertainty
below is one standard deviation conditional on independent impacts and
independent seeds between cases.

| Inflow substitution | Change in effective drag area at reference 013, m² | Change in effective drag area at reference 038, m² |
|---|---:|---:|
| Direction | −0.17337 ± 0.02157 | −0.14437 ± 0.02200 |
| Speed | −0.01482 ± 0.02193 | +0.01234 ± 0.02235 |
| Gas temperature | +0.08930 ± 0.02212 | +0.10711 ± 0.02255 |
| All three | −0.07051 ± 0.02178 | −0.06179 ± 0.02216 |

Direction gives the largest resolved single-input response at both
prescribed reference states. The speed and interaction effects are
within the conditional sampling uncertainty. The interaction
uncertainty includes reuse of the baseline in the single-factor
contrasts. These estimates apply to the two tested references and
prescribed wall settings.
[Comparison table](../test_output/srcOrbiter/goce-f2-controlled-inflow-20261218-C4JVlkWL/run/comparison.csv)
· [Contrast figure](../test_output/srcOrbiter/goce-f2-controlled-inflow-20261218-C4JVlkWL/run/controlled-inflow-contrast.pdf).

### Phase 2 investigation of native triangle attributes, 18 December 2026

The original NASTRAN reader in `54624a1` already stores the CTRIA3 property
ID (PID) in `cTriangleFace::attribute` when `faceat=-1`, the GOCE default.
A file-wide override replaces these tags. Orbiter already uses this field
for [temperature selection](main.cpp#L74) and [surface injection](ParticleInjection.cpp#L68).
The input, raw and processed GOCE copies have the same SHA-256
`9642fca85aee39f7c5b10aed8c24892b26950e1999a3d5a6bbb2713129bdf277`.
Their 300 distinct element IDs (EIDs) all share PID 1. The Phase 2 reader
overload exposes the EIDs so an input can subdivide a single property group.
The original reader discards the EID.

**Isolated experiment.** Built the Phase 2 Orbiter sources with the original
mesh library from `54624a1` and an experimental `attribute_ids` selector.
Only the experimental copy used this syntax. The contact callback looked up
the material by `face->attribute` without a per-face index or any change to
the tag. The mixed fixtures translated the existing DRIA and CLL EID lists
into two groups of 150 triangles each in derived BDF copies. Only the PID
column changed relative to each corresponding Phase 2 fixture. The sparse
EID case also exchanged the two PID values and their material assignments.
These tags serve only as software controls. Flight coating assignments remain
unknown.

At 13:16 CST all three runs matched their respective Phase 2 references
for `two-orbits-001`, three MPI ranks, one thread per rank, seed 2014500000.
The 25, 50, 100 and 200 iteration records agreed exactly after excluding
the input and mesh digests. Force component files were byte-identical.
Surface data agreed apart from the intentional `faceat` column changes.

| Control | Final impacts | Final drag (N) |
|---|---:|---:|
| Original PID 1, homogeneous DRIA | 52,147 | 0.00779820061126441 |
| PIDs 17 and 83, DRIA and CLL | 51,700 | 0.00702862132973404 |
| Sparse EIDs, exchanged PIDs and assignments | 51,700 | 0.00702862132973404 |

The prototype rejected all five invalid setups before producing forces.
These covered the original single-tag mesh with the two-group input, a
duplicate assignment, an unmapped tag, an absent tag and a stale mesh digest.
[Local verification record](../test_output/srcOrbiter/goce-attribute-audit-20261218-OW8WmIhQ/verification.json)
and [experimental diff](../test_output/srcOrbiter/goce-attribute-audit-20261218-OW8WmIhQ/experiment.diff).

**Recommendation.** Use native attributes for group-based wall settings and
keep the physics in Orbiter. For a mesh that lacks the required groups,
generate a separately hashed, tagged copy from an explicit reviewed map,
preserving the original BDF and checking any existing injection groups.
This permits removal of the mesh changes if the input contract moves to
groups. Retaining direct `facet_ids` selection on an unchanged single-PID
BDF still requires a source of EIDs. The investigation left production
code and input syntax unchanged.

### Native attribute implementation and regression, 18 December 2026

Implemented the accepted design against `54624a1`. Both shared
`meshAMRcutcell` files match that revision byte for byte. Orbiter uses
the ordinary NASTRAN reader and a sparse read-only table keyed by the
actual contact's `attribute`. It no longer needs an EID-returning overload
or a per-face array indexed by `Temp_ID`. A schema 2 material names its
positive property groups with `attribute_ids`. The old experimental
`facet_ids` spelling is rejected to prevent an accidental change of meaning.
Startup checks the file-wide override, digest, group coverage and presence
of configured ejection tags. The force receipt includes each material's IDs
and the actual triangle count. [Input and implementation](MATERIAL_BOUNDARIES.md).

The [offline tagging tool](tool/tag_nastran_materials.py) takes an exact
source digest and a complete EID-to-PID CSV. It creates a separate BDF
and reports source, map and output digests. Protected source groups retain
their exact triangle membership. The [numerical control map](../input/test/goce-material-control.csv)
and [three-rank input](../input/test/goce-material-control.in) reproduce
the tested DRIA and CLL example. The derived BDF has SHA-256
`e926b3ca23e2f9a4e7d737d89e466d9995fb175cb8a33c447ef4953e66059fc5`.
The original GOCE file is unchanged. These groups have no as-flown
material interpretation.

The isolated `goce-flight` build used GCC 9.4, Open MPI 4.0.3, the AMPS
test option, OpenMP off, no SPICE and the case directory as the data path.
Executable SHA-256 was `997953cfcc02ef7d573234da39cd2f2743ef0cf8c87610ca0595a764db209515`.
At 14:03 CST the three-rank suite passed seven positive controls and nine
expected rejections. Assigning both PIDs to DRIA gave 52,147 hits and
0.00779820061126441 N, identical to uniform DRIA. The two mixed cases gave
51,700 hits and 0.00702862132973404 N each. All five cases with previous
Phase 2 counterparts reproduced their four physical force samples and
byte-identical component histories. Surface fields agreed except for
the intentional group labels. The six-rank preflight checked 300 selections
and 1,800 rank seeds. Both representative resolved inputs matched D3.
The shared grammar passed 7/7 tests and Orbiter Python passed 18/18.

[Reproduction commands](GOCE_PHASE2.md#linked-controls)
· [Local linked results](../test_output/srcOrbiter/goce-attribute-binding-20261218-9I8sI1jO/cases/verification.json)
· [Archived comparison](../test_output/srcOrbiter/goce-attribute-binding-20261218-9I8sI1jO/archive-check.json)
· [Tagged example](../test_output/srcOrbiter/goce-attribute-binding-20261218-9I8sI1jO/cases/mixed/goce.bdf).

### Phase 3 facet diagnostics, advanced scattering and neutral winds

Started on 18 December 2026 from `cf3546d`. The three streams can be
verified independently before any flight comparison.

| Stream | Implementation and verification scope |
|---|---|
| Facet diagnostics | Use the native facet and species at each wall hit. Check signed force, normal and tangential transfer, energy and counts against the existing native sums. Compare identical runs with the diagnostics enabled and omitted. |
| Advanced scattering | Check the documented 3D-RAW square-well and recollision behavior with explicit unresolved histories. Reproduce the published diffuse–CLL beam formulation and test the interpretation of ambiguous terms and the equilibrium limit. |
| Neutral winds | Reuse the archived GOCE states and reproducible NRL HWM14 build. Verify UTC and Earth-fixed to mesh-frame transforms. Measure sensitivity at the two established reference epochs with an explicit altitude convention. |

**Facet diagnostics.** The opt-in `run.facet_forces` setting captures
the native contact force and gas translational power on each triangle for
each incident species. The output uses the original geometry and
material IDs and the same force sampling windows as the body history.
The 300-face GOCE test passed four three-rank linked runs and two
expected input rejections. The enabled DRIA and numerical DRIA/CLL
material controls recorded 52,147 and 51,700 final-window contacts.
The maximum Cartesian component closure errors across the four windows
were 1.31 × 10⁻¹⁷ N and 1.13 × 10⁻¹⁷ N, respectively. The two omitted
controls reproduced the Phase 2 physical force histories. Their enabled
counterparts reproduced the same histories with the diagnostic input
digest reflected in the metadata.
[Implementation, outputs and reproduction](FACET_FORCES.md)
· [Linked verification](../test_output/srcOrbiter/goce-phase3-facets-D5W4Q3Il/runs/verification.json).

An OpenMP build with three MPI ranks and two threads per rank passed
the same facet geometry and accounting checks over four windows. Its
final sample recorded 51,693 contacts, and the maximum force component
closure error was 3.04 × 10⁻¹⁸ N.
[Hybrid verification](../test_output/srcOrbiter/goce-phase3-facets-D5W4Q3Il/hybrid/run/verification.json).

The uniform DRIA case gives a signed drag sum of 7.7982 mN. The
0–30° nominal incidence bin accounts for 54.6% and its contribution
is predominantly normal force. The 60–120° bins are predominantly
tangential. The angles use the bulk upstream velocity and each facet's
outward normal. They describe the geometry in that flow, with first
and later contacts combined.
[Uniform map](../test_output/srcOrbiter/goce-phase3-review-20261218-7ZQXaDne/uniform-dria/facet-drag-map.png)
· [Uniform incidence chart](../test_output/srcOrbiter/goce-phase3-review-20261218-7ZQXaDne/uniform-dria/facet-drag-incidence.png)
· [Mixed map](../test_output/srcOrbiter/goce-phase3-review-20261218-7ZQXaDne/mixed-dria-cll/facet-drag-map.png)
· [Mixed incidence chart](../test_output/srcOrbiter/goce-phase3-review-20261218-7ZQXaDne/mixed-dria-cll/facet-drag-incidence.png).

**Advanced scattering.** At full normal accommodation the smooth 3D-RAW
square well reproduced the geometric escape law and the conditional
outer normal-energy moment in a 200,000-incident test. The optimized and
UBSan builds passed. For the published O-beam fits, all six 10,000-event
budget audits had zero invalid or sampling-failure histories. Between
22 and 945 histories per case remained unresolved at 65,536 collisions.
These fractions measure censoring at a computational budget. Laboratory
comparison requires the original long-history treatment, specimen
orientation and numerical reference outputs. Parodi's dissertation
documents a diffuse re-emission closure after a prescribed number of
trapping returns for the Liang precursor. The public PANTERA code
check below identifies its numerical threshold.

The diffuse–CLL audit ran 500,000 draws per formulation and passed 32
comparisons with independent Rice and Gaussian moments and numerical
quadrature. The manuscript identifies Table 2 as the beam algorithm.
Its high-energy fraction was 20.985% ± 0.058 percentage points
compared with approximately 18% in the manuscript. Following the signed
normal term in Eq. 33a gave 23.001% inward draws. Applying the
beam-fit coefficients at wall equilibrium gave 28.533–30.576 times the
equilibrium tangential energy, depending on phase convention. The
beam transcriptions remain offline.
[Models, sources and reproduction](GOCE_PHASE3_SCATTERING.md).

The user-supplied `~/Archive21.zip` passed integrity checks. It contains
Jorge's journal article and the manuscript and journal versions of Appar
and Poovathingal. The version of record retains the diffuse–CLL
disagreement between Table 2 and the appendix, where the equation is
renumbered (A.21a). Jorge's version confirms how Figure 14 estimates the
trapped fraction from angular flux. The 3D-RAW numerical termination
rule remains open. The diffuse–CLL data availability statement offers
the data on request.
[Archive cross-check](GOCE_PHASE3_SCATTERING.md#published-version-check-from-archive21).

`~/Archive22.zip` passed integrity checks and contains Parodi's 2025
dissertation. It led to the public PANTERA kernel, which switches to
fully diffuse re-emission at the wall temperature when the sum of
microscopic upward and downward collisions exceeds 20. It checks
after the inner upward-collision loop. The repository history shows
the same threshold in the initial August 2024 kernel. The current
wall callback constructs axes from each incident velocity, and the
required lookup tables were absent from the public branches and tags
checked. The use of this closure for Jorge's published FEP and Alodine
results remains unresolved.
[Thesis and source audit](GOCE_PHASE3_SCATTERING.md#archive22-and-the-public-pantera-implementation).

**Wind frame audit.** An independent check reconstructed the archived
Earth-fixed positions from WGS84 geodetic coordinates and constructed the
local north and east basis from the ellipsoid gradient. Across the 100
height/epoch combinations, reconstructed mesh-frame relative flow agreed
within 1.861 × 10⁻¹² m/s. The ellipsoidal and EGM96-geopotential variants
changed the wind vector by a median of 6.452 m/s and up to 13.288 m/s.
The native NRL altitude datum remains unspecified. These are atmospheric
input sensitivities calculated before the AMPS runs.
[Independent readback](../test_output/srcOrbiter/goce-phase3-review-20261218-7ZQXaDne/wind-frame-audit.json).

**Wind force sensitivity.** HWM14 reproduced all 740 NRL reference
values. Both six-rank GOCE runs completed. Each used the archived M3
DRIA executable and changed the bulk wind at fixed density, composition,
temperature, and mesh. The solver runs used the declared WGS84
ellipsoidal height. The second height convention was evaluated for the
wind track. The table gives HWM14 minus corotation in the final
1,000-iteration samples.

| Two-orbit case | Wind-case contacts | Drag area change, m² | Along-track deceleration change, µm/s² |
|---|---:|---:|---:|
| `two-orbits-013` | 286,826 | −0.06362 ± 0.02181 | −0.08735 ± 0.06337 |
| `two-orbits-038` | 286,507 | −0.09132 ± 0.02214 | −0.21022 ± 0.06259 |

The uncertainties are one standard deviation conditional on independent
impacts and independent seeds. They exclude HWM14 and other input
uncertainties. An independent projection of native forces and covariance
reproduced each contrast within 1.7 × 10⁻¹⁵ in the reported units. These
are two model sensitivity controls at previously established epochs.
[Wind inputs and commands](GOCE_HWM14_WINDS.md)
· [Matched force results](../test_output/srcOrbiter/goce-hwm14-phase3-20261218-XnROQuuu/run/comparison.csv)
· [Independent force readback](../test_output/srcOrbiter/goce-phase3-review-20261218-7ZQXaDne/wind-force-audit.json).

Orbiter's Python suite passed all 22 tests and the shared input grammar
passed all seven. The independent projection raster checks passed.

#### Phase 3 follow-up, 18 December 2026

Three streams started from `cf3546d` with the facet and wind diagnostics
in the worktree. The roughness stream tests the PANTERA collision-count
closure with AMPS's specimen-fixed 3D-RAW frame. The diffuse–CLL stream
compares the four existing beam interpretations with the plotted
curves from the journal version of Figure 8. The wind stream runs the
EGM96/USSA76 height branch at the two established DRIA anchors.

The shared input grammar passed 7/7 tests and the initial Orbiter
Python suite passed 22/22. The isolated regression tree records the
executable inputs and solver build under the same GOCE configuration
used by the nightly test.
[Initial checks and build](../test_output/srcOrbiter/goce-phase3-followup-20261218-yJyH6ziz/).

**3D-RAW.** The experimental sampler tests the PANTERA rule at the end
of an upward collision sequence, using AMPS's specimen-fixed frame.
Optimized and UBSan unit tests passed. At the cutoff of 20, the smooth
wall at $W/k_BT_w=4$ and normal accommodation 0.15 returned mean outgoing
normal energy $1.1288\pm0.0024\,k_BT_w$ and a low-to-high minus
high-to-low transition probability of $0.02918\pm0.00070$. A wall in
equilibrium requires 1 and 0, respectively. Independent quadrature of
the in-well trajectory predicted 1.12281 and 0.029082. The explicit
chain passed the equilibrium gate. Thirty-two beam jobs totaling
320,000 histories completed with zero sampling errors. At cutoff 20,
diffuse replacement occurred for 0.20–6.15% of FEP and 11.55–16.17% of
Alodine histories across the published fits and two prescribed azimuths.
The cutoff remains an offline sensitivity option. A validated benchmark
comparison still requires the original treatment, specimen orientations
and numerical angular and energy data.
[Rule, tests and beam plots](GOCE_RAW3D_THERMALIZATION.md)
· [Independent quadrature](../test_output/srcOrbiter/goce-phase3-followup-20261218-yJyH6ziz/smooth-well-audit.json).

**Diffuse–CLL.** Figure 8's peak-normalized normal and transverse
marginals favor a folded normal component with independent transverse
phases. The raster error intervals distinguish these choices from
the other audited forms. Four million draws per interpretation passed
the independent normal-distribution bin checks for the applicable
tangential marginals. In the closest interpretation 19.968% of particles
exceed the incident energy, with Monte Carlo standard error of 0.020
percentage points. The article reports about 18%, and the displayed
blue energy curve ends at a positive ordinate. The fixed beam
coefficients yield 28.53 times the required equilibrium tangential
energy. Qualification remains open pending the original implementation,
numerical distributions and a physically consistent full-range law.
[Figure and reproducible comparison](GOCE_DCLL_BEAM.md).

**HWM14.** Both EGM96/USSA76 GOCE cases passed the native force checks
on six ranks with separate seed blocks. The contrasts are geopotential
minus the indicated comparison, with conditional one-standard-deviation
uncertainties.

| Epoch | Deceleration vs corotation, µm/s² | Deceleration vs WGS84, µm/s² | Drag area vs WGS84, m² |
|---|---:|---:|---:|
| 013 | −0.09405 ± 0.06336 | −0.00669 ± 0.06323 | +0.00016 ± 0.02168 |
| 038 | −0.20925 ± 0.06254 | +0.00097 ± 0.06216 | +0.00193 ± 0.02194 |

The direct height contrasts are within 0.11 conditional standard
deviations of zero. An independent readback summed species momentum
rates and covariances and confirmed the contrasts to within $10^{-12}$
in the reported units. The audit found 36 distinct seeds across the six
matched runs. The native HWM14 altitude convention remains unresolved.
[Results and comparison plot](GOCE_HWM14_WINDS.md)
· [Independent force readback](../test_output/srcOrbiter/goce-phase3-followup-20261218-yJyH6ziz/wind-contrast-audit.json).

**Integrated regression.** The eight-rank `GOCE-flight-epoch-042`
run passed the Table check with an empty difference file. All four
checked outputs were byte-identical to the eight-rank references. The
final sample had 289,478 contacts and $C_D=3.3345413808$. The final
Orbiter Python suite passed all 22 tests. The initial and refreshed
GOCE executables have identical SHA-256 digests. The refreshed facet
suite passed all four three-rank solver controls and both expected
input rejections. Sixteen comparison files reproduced the archived
facet geometry, facet forces and native outputs byte for byte. The
projection fixtures and standalone 3D-RAW unit suite passed.
[Nightly comparison](../test_output/srcOrbiter/goce-phase3-followup-20261218-yJyH6ziz/nightly/exact-comparison.json)
· [Facet replay](../test_output/srcOrbiter/goce-phase3-followup-20261218-yJyH6ziz/facets/phase3-comparison.json)
· [Final build and regression logs](../test_output/srcOrbiter/goce-phase3-followup-20261218-yJyH6ziz/).

#### Oxygen-beam figure digitization, 18 December 2026

`Archive23.zip` contains the Xu et al. paper coauthored by Timothy
Minton. The PDF matches the archived copy byte for byte. The
digitization covers FEP and Alodine-coated aluminum at the published mean
incident O energy of 451.9 kJ/mol. Xu's Figures 5, 6, 8, and 9 supply
279 readable angular-flux, thermal-fraction, and energy-transfer markers.
Jorge's Figures 13 and 14, from the journal PDF in `Archive21.zip`,
supply 147 experimental markers, 20 beam-derived integral estimates,
and 196 model markers or curve vertices. Figure 14 covers five
incidences per material for both energy accommodation and trapping
probability. A second extraction reproduced every CSV, figure, and
manifest byte for byte. An independent check against the page rendering
confirmed all eight 60° Figure 14 endpoints within 0.007.

The CSVs preserve source coordinates, graphical readback bounds, and
recoverable published uncertainty bars. Xu's Figure 7 is a perspective
plot and remains outside the numerical readback. Jorge's Figure 13
polar panels retain tilt labels where printed and omit azimuth. The
beam results informed the published 3D-RAW fits and can be used for
model reproduction. Independent validation still requires independent
measurements. Exact 3D-RAW reproduction also requires the original
termination rule and detector geometry for each observation.

[Data and reproduction instructions](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/oxygen-beam-xu-jorge/README.md)
· [Readback plot](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/oxygen-beam-xu-jorge/beam-readback.png)
· [Provenance and checksums](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/oxygen-beam-xu-jorge/manifest.json)
· [Digitization script](tool/digitize_goce_beam.py).

#### Phase 3 closure review, 18 December 2026

The facet diagnostics and HWM14 integration passed their technical
checks on revision `eefd960`. Both advanced wall laws remain
experimental. The table records the evidence evaluated and the
requirements still open for each stream.

| Stream | Result | Remaining requirement |
|---|---|---|
| Facet force diagnostics | Verified. The eight-rank nightly run matched all four references byte for byte. Enabling facets preserved all seven physical force records. The facet-to-body closure error was at most 5.20 × 10⁻¹⁷ N. | Complete for the current scope. |
| HWM14 coupling | Verified for the two declared GOCE height conventions. The native adapter reproduced 400 published reference components within 0.0005001 m/s. The replay audited all six archived force runs and rejected a deliberately altered inflow. | An authoritative native HWM14 altitude datum is needed to identify a canonical height branch. The existing force result covers two controlled epochs. |
| Anisotropic 3D-RAW | The explicit collision-chain tests passed. A Figure 14 comparison used 260,000 histories across 26 cases. For FEP at 30°–60° incidence and the sampled 45° and 90° azimuths, the published energy accommodation exceeded the finite-budget upper bound by 0.0130–0.1567. The sampled 0° azimuth left the reference feasible. | Obtain the original specimen principal-axis directions, the authors’ treatment of unresolved trajectories, and the numerical angular and energy distributions with detector geometry. |
| Diffuse–CLL | The numerical tests passed. The folded-normal, independent-phase variant puts 19.9881–20.0054% of outcomes above incident energy. The plotted curve is truncated. All four audited fixed-coefficient variants failed the stationary equilibrium energy check. | Obtain the Figure 8 sampler and full numerical distribution and verify a reciprocal wall law over the intended energies, incidences and temperatures. |

The linked facet regression passed five three-rank solver cases and
two expected input rejections. In the stationary specular control the
largest tangential force component was 6.78 × 10⁻²¹ N and the largest
absolute translational energy residual was 1.17 × 10⁻¹⁵ of the
reference scale. The full-flight run reused the previous GCC 9.4.0
and Open MPI 4.0.3 executable after matching its source digests.
The eight-rank run used epoch 042 with seed 2013102842. Its final
window recorded 289,478 contacts and C_D = 3.3345413808.
All 24 Orbiter Python tests passed.
[Facet methods and commands](FACET_FORCES.md)
· [Linked and offline QA](../test_output/srcOrbiter/goce-phase3-closure-bpZvaQQw/).

The Xu supplement in the GOCE archive contains plotted TOF and
translational-energy examples and relative angular fluxes. Its
DOCX contains images with no tabulated records. The paper offers
numerical data on request. The digitized measurements were used in
Jorge’s fit and qualify as reference evidence for reproducing the
publication. Independent laboratory validation still needs a
separate dataset. The reports retain published thermal-desorption
estimates separately from 3D-RAW numerical censoring.
[3D-RAW comparison](GOCE_RAW3D_FIGURE14.md)
· [3D-RAW figure](../test_output/srcOrbiter/goce-phase3-closure-bpZvaQQw/3d-raw-final/figure14-energy-comparison.png)
· [Diffuse–CLL verification](GOCE_DCLL_BEAM.md)
· [Wind integration](GOCE_HWM14_WINDS.md)
· [Wind figure](../test_output/srcOrbiter/goce-phase3-closure-bpZvaQQw/hwm14-final/height-contrasts.png)
· [Xu et al. data availability](https://pmc.ncbi.nlm.nih.gov/articles/PMC13144222/).

#### Phase 3 reference requests, 18 December 2026

The Jorge and Appar journal papers are in `~/Archive21.zip`, Parodi's
dissertation is in `~/Archive22.zip`, and Xu's paper is in
`~/Archive23.zip`. The Jorge and Xu supplements and NRL's HWM14 release
have also been checked. The requests below are drafts. No messages
have been sent.

**Pedro D. C. Jorge, 3D-RAW.** [Article and correspondence](https://pubs.acs.org/doi/10.1021/acs.jpcc.5c01627)
· [VUB dissertation record](https://researchportal.vub.be/en/publications/gas-and-plasma-surface-interactions-in-hyperthermal-rarefied-flow/).
The 2025 dissertation covers anisotropic scattering. VUB lists an
embargo until 11 December 2027. The contents of the relevant chapter
could not be checked.

> We are reproducing the FEP and Alodine-coated aluminum comparisons
> in Figures 13 and 14 with AMPS. Could you share the scattering routine
> or pseudocode for long trajectories in the well? Specifically, did you
> follow every particle until escape, or use a termination or re-emission
> rule? How were the A and B axes oriented relative to the incident
> plane at each specimen tilt? Could you share the numerical model
> outputs, detector coordinates, and the method for separating the
> thermal and impulsive contributions used for Eq. 12? A relevant
> thesis excerpt would also help if available.

**Ahilan Appar, diffuse–CLL.** [Journal paper](https://doi.org/10.1016/j.ast.2025.111550)
· [UC3M contact](https://aero.uc3m.es/people/ahilan-appar/).

> Could you share the sampler or pseudocode and the underlying MD
> and DCLL velocity triples or full histograms for Figure 8
> (5 eV O, 60° from the normal, silica at 675 K)? We would like to
> resolve the normal sign, reuse of random phases and drift scaling
> in Table 2 and Eq. (A.21a). How was the fraction with Ef/Ei above
> one computed, including events beyond the plot range? Are there
> other incident conditions with fitted coefficients or guidance
> on the range of validity of Table 3?

**Timothy K. Minton and Chenbiao Xu, molecular beam measurements.**
[Xu et al., data availability](https://doi.org/10.1007/s12567-025-00628-5)
· [CU Boulder contact](https://www.colorado.edu/aerospace/timothy-k-minton).

> Could you share the FEP and Alodine-coated aluminum measurements
> underlying Figures 5–9, especially the out-of-plane points in Figure 7?
> We need the incident, sample tilt and detector angles in a common
> frame, angular flux, translational energy, thermal fractions,
> uncertainty estimates, detector acceptance and normalization.
> If available, the incident energy distribution and corresponding
> time-of-flight spectra would help us reproduce the measurement.

**Douglas P. Drob and John T. Emmert, HWM14.** [NRL release contacts](https://map.nrl.navy.mil/map/pub/nrl/HWM/HWM14/HWM14_ess224-sup-0002-supinfo/README.txt)
· [Model paper](https://doi.org/10.1002/2014EA000089).

> For native HWM14.123114, what vertical coordinate and reference
> surface should we use for ALT in km at GOCE altitudes around
> 215–240 km? For example, is it geometric height above the WGS84
> ellipsoid or the geoid, geopotential height, or another convention?
> How were the GOCE heights prepared for the model fit?

The original [Liang, Li and Ye washboard formulation](https://doi.org/10.1016/j.jcp.2017.08.061)
is the first additional library request. Related methods include
[Fan and Manson on iterative desorption](https://doi.org/10.1063/1.3073831),
[Park and Jun on reciprocal velocity-dependent scattering](https://doi.org/10.1063/5.0276122)
and [Anton et al. on multiple reflections](https://doi.org/10.1063/5.0345730).
These methods can support independent implementation checks. They
do not establish which algorithms produced the two benchmark figures.

#### Archive24 and complete normal-incidence trajectories, 19 December 2026

`~/Archive24.zip` passed all CRC checks. Its SHA-256 is
`f6981bd39a6203dfb5ed3421e5ec7957367f344f748b85be469fede2ca491d97`.
All four papers were copied unchanged to the `liang`, `park`, `anton`
and `fan` subdirectories of
[/data/vtenishe/goce/raw/gas-surface-interaction](/data/vtenishe/goce/raw/gas-surface-interaction/).
The [GOCE manifest](/data/vtenishe/goce/manifest.json) includes their
DOIs, original filenames, source archive and verified file hashes.
Jorge's dissertation and the original samplers remain unavailable.

Liang et al. Sec. 4.2 specifies explicit returns until escape for the
parent model. The AMPS sampler already follows this prescription.
Fan and Manson Eqs. 1–2 confirm the energy-conserving potential step
used in AMPS. The new two-impact test detects the inconsistent factor
in Liang Figure 9. All five Figure 8 equilibrium cases passed with one
million incidents each. GCC 9.4.0 optimized and UBSan builds agreed.
The explicit chain passed the separate reciprocity check. The optional
PANTERA transfer again failed the physical checks. All 24 Orbiter
Python tests passed. The surface header changes only documentation.
[Methods and sources](GOCE_PHASE3_SCATTERING.md#archive24-and-the-original-collision-rule)
· [Test evidence](../test_output/srcOrbiter/goce-phase3-liang-20261219-ltJ8urlM/).

The two new normal-incidence cases remove the unknown beam azimuth
from the energy comparison. All 8,192 trajectories escaped naturally
after 1,378,593,248 microscopic collisions in total. AMPS exceeded
the Figure 14 model markers by 0.02108 for FEP and 0.01765 for
Alodine-coated aluminum. The respective AMPS standard errors are
0.00193 and 0.00191. One interrupted Alodine batch produced empty
outputs and was repeated with its original seeds. Six negative checks
confirmed the analysis rejects incomplete or invalid records.
A full replay reproduced all 64 trajectory and count files byte for
byte. [Independent readback](../test_output/srcOrbiter/goce-phase3-liang-20261219-ltJ8urlM/cross-check.log)
confirmed the counts and reproduced both means and standard errors
within $10^{-14}$.
[Normal-incidence results and commands](GOCE_RAW3D_FIGURE14.md#normal-incidence-with-natural-escape)
· [Driver](tool/check_raw3d_normal.py).

Phase 3 remains open. The next 3D-RAW request to Jorge should include
the exact normal-incidence inputs, the potential step, the handling of
long trajectories and the energy averaging used for Figure 14.
For the oblique cases the specimen directions are also needed. None
of the four papers resolves the Appar Figure 8 sampler or the HWM14
altitude datum. No model coefficients were changed.

#### Archive25 and the Kapton H follow-up, 19 December 2026

The archive passed its CRC check. It contains the 2026 Jorge et al.
Kapton H article and supplement. Both PDFs were copied byte for byte
to the GOCE archive under `raw/gas-surface-interaction/jorge/`.
The [GOCE manifest](/data/vtenishe/goce/manifest.json) records the
source archive and each document's SHA-256.

Section 3.2 confirms that the later Fortran washboard calculation
follows collisions to escape and computes statistics from the exit
velocities. This supports natural escape as the model rule. It leaves
the exact inputs and postprocessing for the 2025 FEP and Alodine
Figure 14 comparison unresolved. The supplement provides separate
Kapton H reference plots. Figure S15 gives a Gaussian control with
finite tangential accommodation. Figure S17 and Table 3 give a gamma
roughness case for 5.4 eV O at 60° on sample II. The paper describes
the sample temperature as ambient. The exact model wall temperature
and Fortran source remain unavailable. The PDF review leaves the
Diffuse–CLL and HWM14 requests open.
[Source audit and Kapton reference inputs](GOCE_PHASE3_SCATTERING.md#archive25-and-the-kapton-h-benchmarks).

#### Alternative Phase 3 benchmarks, 19 December 2026

**Chen et al. 2026, argon on platinum.** The reference SPARTA
package includes a molecular-dynamics event library, return-fraction
tables, wall models and solver inputs. The downloaded library contains
50,251 finite, outward velocity triples at 0.4, 1, 2, 5 and 10 eV and
15°, 30°, 45°, 60° and 75° incidence. At 5 eV and 60°, 2,444 of
2,500 incident histories returned. The independent file check
confirmed that the 56 unreturned histories account for the tabulated
fraction of 0.0224. This is a numerical reference for joint outgoing
velocities, momentum and the accounting of unreturned trajectories.
The coefficient and trapping tables pad the measured grid at its
edges. Use the original 25 conditions for direct benchmark checks.
[Paper](https://doi.org/10.1016/j.taml.2026.100738)
· [SPARTA inputs and data format](https://github.com/YichongChen1997/ScatteringKernels/tree/main/SPARTA_input)
· [Archived event library](/data/vtenishe/goce/raw/gas-surface-interaction/chen2026/dvsm_events.txt).

**Chen, Gibelli and Borg 2024, rough metal surfaces.** The Edinburgh
archive supplies LAMMPS inputs, rough-surface geometries and
postprocessing for He–Au and Ar–Pt. The downloaded ZIP passed its CRC
check. It supports regenerating angular and velocity distributions and
checking the response to roughness in a model with a molecular-dynamics
reference.
[Paper](https://doi.org/10.1103/PhysRevE.109.065308)
· [Dataset](https://doi.org/10.7488/ds/7747).

**Additional atomic-oxygen references.** Goto et al. report 5 eV
atomic-O time-of-flight and angular distributions for oxygen-exposed
BSF-30 at 30°, 45°, 60° and 70° incidence. Figures S7 and S8 provide
time-of-flight traces. The specimen is a silica-passivated polymer
measured at room temperature. Appar et al. already used this
experimental source. Their open AIAA follow-up supplies amorphous
silica molecular dynamics at normal and near-grazing incidence.
Hocker et al. provide O–alumina simulation figures and link a DaRUS
trajectory record for Figures 1 and 2. That record returned a sign-in
page during this search. Its coverage of the full reflected
population remains unverified. Brunsvold's earlier FEP work documents
4.5–6.3 eV atomic oxygen and reactive products. It supplies context on
the FEP surface chemistry under those beam conditions.
[Goto paper](https://doi.org/10.1021/acsapm.5c02500)
· [Appar follow-up](https://doi.org/10.2514/6.2026-2267)
· [Hocker paper](https://doi.org/10.1007/s12567-025-00656-1)
· [DaRUS trajectory record](https://darus.uni-stuttgart.de/dataset.xhtml?persistentId=doi:10.18419/DARUS-5247)
· [Brunsvold thesis, chapter 4](https://scholarworks.montana.edu/items/c24b457d-6ab1-4f2a-8fdd-f2cbf888f786).

**Wind observations.** ESA's `TDC_GOC_2_` baseline `_0200`
includes GOCE density and crosswind during the deorbit phase from
22 October to 10 November 2013. The user manual distinguishes DFACS
accelerometry and GPS-only releases. These are derived products with
their own calibration and aerodynamic model. They can support a wind
comparison on the AMPS flight arc after checking the quality flags
and projection. The native HWM14 altitude reference still requires
confirmation.
[ESA collection](https://goce-ds.eo.esa.int/oads/access/collection/GOCE_Thermosphere_Data)
· [User manual](/data/vtenishe/goce/raw/documentation/GOCE-thermospheric-dataset-user-manual.pdf).

The four retrieved Chen files are recorded in the
[GOCE manifest](/data/vtenishe/goce/manifest.json). The alternative
benchmarks test different gas and surface conditions. Jorge's Figure
14 and Appar's Figure 8 source data requests remain open.

#### Archive26 and oxygen scattering benchmarks, 19 December 2026

`~/Archive26.zip` passed all CRC checks. Its SHA-256 is
`0eedbe4ae8606685a1a818bf32e72b317c4e6467f7b2756bef3a654a6d33b5c4`.
It contains the Goto and Hocker journal PDFs. Both were archived
unchanged and their provenance and hashes were added to the
[GOCE manifest](/data/vtenishe/goce/manifest.json).

**Goto et al.** Section 2.4 reports 5.0 eV mean incident energy and
0.73 eV FWHM for O scattering from the AO-exposed BSF-30 sample B-3.
The specimen was at room temperature without active control. Figure 7
shows the measured relative in-plane flux at 30°, 45°, 60° and 70°
from the normal, with the impulsive and thermal components separately
shown. Figure 8 shows the fractional energy transfer as a function of
deflection angle. These are observables for the BSF-30 experiment. The
exact wall temperature and the joint velocity distribution needed for
Appar's amorphous-silica simulation are still separate requests. The
time-of-flight plots S7 and S8 are in the separate supplement. ACS
returned HTTP 403 for the supplement PDF during this review.
[Archived paper](/data/vtenishe/goce/raw/gas-surface-interaction/goto/ap5c02500.pdf)
· [Supplement DOI](https://doi.org/10.1021/acsapm.5c02500.s001).

**Hocker et al.** The classical molecular-dynamics cases use atomic
oxygen at 7,953 m/s (about 5.24 eV), incidence angles of 20°, 45° and
70°, and slabs equilibrated at 300 K. Section 2.3.1 gives the potential
energy and normal velocity criteria for assigning reflected or adsorbed
status. Table 1 reports 30 angle and surface combinations across
crystalline and amorphous alumina. The specular ratio is conditional
on reflection. It is separate from the three mutually exclusive
outcomes, adsorbed, reflected and unclear. The sums of those three
outcomes in 29 rows are within 0.02 percentage points of 100. For the
clean crystalline (01̅12) surface at 20° the printed values are 5.63%,
93.98% and 0.48%, which sum to 100.09%. The values were confirmed
against the rendered PDF and retained as published. The DaRUS
trajectory request returned HTTP 401 for an anonymous visitor.
[Archived paper](/data/vtenishe/goce/raw/gas-surface-interaction/hocker/s12567-025-00656-1.pdf)
· [Trajectory record](https://darus.uni-stuttgart.de/dataset.xhtml?persistentId=doi:10.18419/DARUS-5247).

Both studies add comparison cases with stated materials and limits.
The upload supplies no original inputs for Jorge Figure 14, no
reference sampler for Appar Figure 8 and no HWM14 altitude metadata.
Phase 3 remains open.

#### Supporting data for alternative Phase 3 benchmarks, 19 December 2026

**Atomic oxygen on silica-passivated BSF-30.** The publisher's Figshare
archive supplied the previously unavailable Goto supplement. Figure S7
shows representative scattered O atom time-of-flight traces from
AO-exposed BSF-30 sample B-3 at room temperature. The panels cover
incidence angles of 30°, 45°, 60° and 70° and detector angles of 30°, 55°
and 75°. Figure S8 shows the O₂ signal for atomic O incidence. Figure S9
gives normalized total scattered O-atom flux. The measured traces and
relative flux can support a BSF-30 comparison under its published
beam and detector geometry. Appar's Figure 8 reproduction still
requires the 675 K amorphous-silica reference output or sampler.
[Archived supplement](/data/vtenishe/goce/raw/gas-surface-interaction/goto/ap5c02500_si_001.pdf)
· [Publisher download](https://ndownloader.figshare.com/files/58433024).

**Atomic oxygen on sapphire.** Minton, Schwartzentruber and Xu, *ACS
Applied Materials & Interfaces* **13**, 51673–51684 (2021). Supporting
Figure S5 describes the beam and detector. Figure S6 gives O-atom
time-of-flight traces on R-plane sapphire at a mean incident energy
of 506 kJ/mol (about 5.24 eV) and 70° incidence. Hocker et al. cite
this experiment for their incident speed of 7,953 m/s and include a
70° R-plane calculation. A quantitative comparison must account for
the experiment's incident energy spread, detector response and sample
condition. Figures S7 and S8 cover POSS-Novastrat and CORIN specimens
at 498 kJ/mol. Each substrate and coating state defines its own case.
[Paper](https://doi.org/10.1021/acsami.1c14196)
· [Archived supplement](/data/vtenishe/goce/raw/gas-surface-interaction/minton/am1c14196_si_001.pdf).

**Atomic and molecular oxygen on silica.** Murray et al., *Journal of
Physical Chemistry C* **121**, 7903–7922 (2017), report angular and
velocity-resolved scattering from SiO₂, gold and graphite with beams
near 5,500 m/s. This speed corresponds to about 2.5 eV for atomic O.
Murray's 2018 Montana State dissertation contains the study. The
repository lists the PDF, but the download failed from this machine.
The full text is needed to verify the silica specimen, temperature,
geometry and available curves before specifying a benchmark.
[Paper](https://doi.org/10.1021/acs.jpcc.7b00456)
· [Dissertation record](https://scholarworks.montana.edu/items/a8fc5385-1c7f-4acb-b1bd-f729c1b9c2d1).

**Trapping and escape on Pt(111).** Filinov, Bonitz and Loffhagen,
*Plasma Sources Science and Technology* **27**, 064003 and 064002
(2018), provide Ar–Pt(111) reference calculations. Part I distinguishes
trapped, quasi-trapped and escaped atoms and gives residence times in
Table 2. Part II includes energy distributions, initial sticking
probabilities and comparisons with experiments. These cases cover
incident energies in the meV range and provide a separate test of
trapping and desorption. Jorge's Figure 14 comparison still requires
the original FEP and Alodine trajectory inputs and termination rule.
[Part I PDF](/data/vtenishe/goce/raw/gas-surface-interaction/filinov/filinov2018-i-arxiv.pdf)
· [Part II PDF](/data/vtenishe/goce/raw/gas-surface-interaction/filinov/filinov2018-ii-arxiv.pdf).

The four retrieved PDFs were verified and recorded in the
[GOCE manifest](/data/vtenishe/goce/manifest.json). The two ACS files
match their publisher checksums. No benchmark results have been
evaluated with these references yet.

#### Phase 3 beam, argon–platinum and wind runs, 19 December 2026

Three workstreams started from checkout revision `eefd960d695a`. The
oxygen beam stream uses the Goto measurements directly and treats
the sapphire experiment as a separate beam condition. In the Goto
supplement, the Figure S8 caption and panel labels disagree about the
incident species. Section 2.4 describes a mixed oxygen beam. Figure S7
is the atomic O time-of-flight reference used here. The Minton
manuscript specifies an oxygen-pre-exposed, polished R-plane sapphire
specimen held at 677 K. Hocker's R-plane trajectories start from slabs
equilibrated at 300 K. The 70° incidence and comparable beam energies
therefore establish only part of a common test condition.
[Goto paper](/data/vtenishe/goce/raw/gas-surface-interaction/goto/ap5c02500.pdf)
· [Minton manuscript, Section 2.4](https://doi.org/10.26434/chemrxiv-2021-x41bm-v2)
· [Hocker paper](/data/vtenishe/goce/raw/gas-surface-interaction/hocker/s12567-025-00656-1.pdf).

The existing 3D-RAW stand-alone test passed with strict C++17 warnings
enabled. Two diffuse–CLL energy-tail verifier tests passed. The
8192-bin rerun reproduced the archived deterministic audit exactly.
All four beam-sampler interpretations failed the necessary equilibrium
energy check. The normal second-moment ratios were 7.1368–10.756 and
the summed tangential ratios were 28.5325–30.5760, with target ratio
one for both. The beam fit remains an offline benchmark while a
reciprocal wall formulation and complete reference data are pending.
[3D-RAW test](../test_output/srcOrbiter/goce-phase3-verification-btyvJK6C/raw3d.log)
· [Diffuse–CLL tests](../test_output/srcOrbiter/goce-phase3-verification-btyvJK6C/dcll-tests.log)
· [Deterministic audit](../test_output/srcOrbiter/goce-phase3-verification-btyvJK6C/dcll-energy.json).

The 50-epoch HWM14 run launched with three six-rank worker groups.
It uses the archived M3 DRIA executable and takes 50 corotation
baselines and four wind runs from the verified archive. The remaining
96 cases cover both height conventions. An independent deck audit
verified the common model and sampling controls, 576 distinct random
seeds, and the correct UTC and archived mass, density, composition and
attitude for each case. It reproduced every relative-velocity component
from the Earth-fixed wind to within 1.82 × 10⁻¹² m/s. Printing the same
upstream temperature from the conditions record changed at most
4.55 × 10⁻¹³ K in 12 decks. The native height convention is still
undocumented. The first launch probe hit an MPI socket restriction.
The external-sandbox launch passed preflight and entered the solver.
[Run manifest](../test_output/srcOrbiter/goce-hwm14-arc-20261219-GkyLcwsY/run/run-manifest.json)
· [Independent input audit](../test_output/srcOrbiter/goce-phase3-verification-btyvJK6C/wind-inputs.json).

The oxygen-beam workstream published 12 Goto atomic-O time-of-flight
panels, 44 readable angular-flux markers, the incident beam spectrum,
and three Minton sapphire panels. The data preserve the publication's
relative ordinate and visible raster bounds. The ideal flight-time
controls peak at 44.45 µs for Goto's 30° specular ray and 290.66 µs for
diffuse O from sapphire at 677 K. Three mapping, conservation and
input-rejection tests passed. Quantitative scoring remains skipped.
The necessary pulse timing and detector acceptance data are incomplete.
The sapphire experiment used a 677 K specimen, and the Hocker
trajectories used 300 K slabs. The analytical control curves stay on
their own scale.
[Methods and replay](GOCE_OXYGEN_BEAM.md)
· [Permanent figure and table archive](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/oxygen-beam-goto-minton).

The Chen audit reconciled 62,500 incidents and 50,251 returns across
all 25 source conditions. Four conditions recorded zero returns and
retain undefined outgoing statistics. A separate cut-cell plate build
used Chen's Ar mass and ran both CLL parameter conventions at the 21
nonempty conditions. All 42 production cases, totaling 1,050,000
impacts, passed the analytical moment and wall accounting checks. The
maximum moment discrepancy was 2.952 standard errors. The corrected
plotting replay accounted for every stored velocity and recovered the
published comparison after adapting to the installed Matplotlib API.
The median absolute tangential impulse residual changed from 11.03%
to 0.0253% of incident momentum when applying the momentum definition
used to derive Chen's coefficients. The median wall energy residual
increased from 11.38% to 18.52% of incident energy. The outgoing
angle–energy distributions still differ substantially. Both controls
use the calibration conditions, with no hold-out score.
[Methods and commands](GOCE_ARPT_BENCHMARK.md)
· [Comparison table](../test_output/srcOrbiter/goce-chen-arpt-phase3-20261219/comparison/cll-comparison.csv)
· [Joint distribution comparison](../test_output/srcOrbiter/goce-chen-arpt-phase3-20261219/comparison/chen-arpt-joint-anchor.pdf)
· [Permanent Chen reference table](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/chen2026-ar-pt/md-reference.csv).

The Filinov extraction preserved 17 residence estimates including
two lower limits, and 36 initial population probabilities. The AMPS
residence comparison remains skipped pending a wall model that tracks
finite residence and quasi-trapping.
[Residence estimates](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/filinov2018-ar-pt/filinov-residence.csv)
· [Initial populations](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/filinov2018-ar-pt/filinov-initial-sticking.csv).

The full HWM14 comparison completed at 06:18 CST, with all 96 new
six-rank runs passing and zero failed cases. The comparison covers all
50 epochs from 28 October 2013 21:02:20.192835 UTC to 29 October
00:00:00 UTC. The time-weighted change in along-track deceleration
relative to corotation is −0.13768 ± 0.01060 µm/s² using WGS84 height
and −0.13232 ± 0.01060 µm/s² using geopotential height. The direct
height contrast is +0.00537 ± 0.01056 µm/s². The errors are conditional
Monte Carlo standard deviations. The full report and independent
projection audit passed. The audit reproduced 150 force rows,
150 contrasts and all six time averages. Replaying the report with
explicit 30-minute UTC plot ticks left all numeric CSVs byte-identical.
All 28 Orbiter Python tests passed in the final checkout. The native
HWM14 height datum and the Jorge and Appar reproduction requirements
remain open.
[Wind method and replay](GOCE_HWM14_WINDS.md#two-orbit-force-extension)
· [Time series](../test_output/srcOrbiter/goce-hwm14-arc-20261219-GkyLcwsY/comparison-final/force-timeseries.pdf)
· [Height contrasts](../test_output/srcOrbiter/goce-hwm14-arc-20261219-GkyLcwsY/comparison-final/height-contrasts.pdf)
· [Time averages](../test_output/srcOrbiter/goce-hwm14-arc-20261219-GkyLcwsY/comparison-final/time-average.csv)
· [Independent audit](../test_output/srcOrbiter/goce-hwm14-arc-20261219-GkyLcwsY/comparison-final/independent-audit.json)
· [Orbiter tests](../test_output/srcOrbiter/goce-phase3-verification-btyvJK6C/orbiter-final-tests.log).

#### GOCE convergence, laboratory and observation studies, 21 December 2026

Work started at checkout `8ff141cce307ef30b5262a69fabe0623887e4b23`.
The three streams share the [original comparison plan](#implementation-and-comparison-plan-for-goce-surface-scattering).
The 28–29 October two-orbit arc is development data. The review of
30 October is restricted to coverage, instrument quality and calibration
availability. The model parameters, flight scoring rules and nightly
reference solutions are unchanged.

The DRIA sampling design uses the original 400 K wall and seven species
at the five prespecified epochs 001, 013, 025, 038 and 050. The three
reference injection settings 31.25, 125 and 500 anchor the 1, 4 and 16
exposure ratios at the existing production setting of 500. The reference
setting divides the expected physical injection to set the particle
weight in [pic_weight_time.cpp](../src/pic/pic_weight_time.cpp).
It is a real number. Actual injection and contact counts are integers.
Eight disjoint six-rank seed blocks per state and level give 120 planned
records. Use the same full 1,000-iteration final sample for every run.
The earlier two samples at 1,000 reference particles provide a separate
midpoint check. The slope target remains −0.50 ± 0.05 and the seed
scatter check retains its 95% criterion. The per-run statistical
precision target for a flight comparison remains 0.2%.

The laboratory stream compares measured momentum transfer with
scattering controls under each experiment's documented conditions.
The observation stream separates the two EGG X pairs, preserves
missing corrections and screens the candidate independent data without
using model residuals. The scientific review and any corrections will
be recorded with the results below.

**Atmospheric data lineage.** [Emmert et al., Section 3.1, p. 11](https://doi.org/10.1029/2020EA001321)
list the GOCE accelerometer densities among evaluation data excluded
from parameter estimation for NRLMSIS 2.0. The [NRLMSIS 2.1 release
notes](/data/vtenishe/nrlmsis/src/readme.txt) retain those temperatures
and the densities of all seven gases injected here. The new NO
parameter fit uses separate data. This corrects the earlier statement
that GOCE density was used to calibrate MSIS. It does not establish
the accuracy of the local atmosphere on the two-orbit arc.

**Build and launch checks.** The two additional builds used the archived
D3 source and library. Across 742 generated source files the sole
executable change in each build was the reference particle number.
Six generated headers also had new configuration dates in comments.
The sandbox blocked the first MPI socket probe before any solver
started. The retry used three groups of six physical cores with one
thread per rank. The original first 48 proposed rank seeds overlapped
the previous controlled inflow campaign. Before launching any affected
job, the eight epoch-001 runs at 31.25 were reassigned to seeds
2015000000–2015000047. Both plans are retained.
[Build receipts and comparison](../test_output/srcOrbiter/goce-convergence-builds-20261221-tYhMbpTm/)
· [Run plan](../test_output/srcOrbiter/goce-convergence-20261221/plan.json)
· [Superseded allocation](../test_output/srcOrbiter/goce-convergence-20261221/pre-F2-seed-amendment/).

**Reusable inputs.** The [NASA TP-3701 N₂ readback](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/nasa-tp3701-n2/)
contains the force data, separately identified fits, plots and checksums.
All 13 listed files passed the checksum check after transfer.
The [mission documentation directory](/data/vtenishe/goce/raw/documentation/)
now also holds the mass history, telemetry packet dictionary, ESA product
catalogue, acquisition notes, Visser dissertation and 2016 paper from
Archive18. All six copies were compared byte for byte with their sources.
The [ESA Level 1 and orbit products](/data/vtenishe/goce/raw/esa-flight-20131028-30/)
remain in the original archive.

**Plate failure before review.** The [first linked nitrogen run](../test_output/srcOrbiter/goce-nasa-n2-20261221-linked/runs/nocilla-solar-array-3180-00/run.log)
at 3,180 m/s on the solar-array specimen, normal incidence, Nocilla
direct mode, seed 370148, stopped on a second impact in one trial.
One front triangle has normal (0.8, 0.48000000000000004, 0.36).
In the C++ dot-product order, subtracting the projected normal velocity
leaves a spurious tangent of length 6.82 × 10⁻¹³ m/s. After normalization
its dot product with the normal is 0.97333. An initial Python calculation
using compensated summation gave 2.27 × 10⁻¹³ m/s and 0.48. The C++
values apply to this kernel. The second front triangle produces an
exact zero and takes the normal-incidence branch. The
[isolated diagnostic](../test_output/srcOrbiter/goce-nasa-n2-20261221-wall-basis-archived/wall-basis-probe.log)
reproduced inward velocities in both Nocilla modes and a speed error
in a Schamberg zero-width beam. Its random stream differs from the
linked solver. The failed linked output and both triangle normals
are retained for the regression.

**Review amendment before the new runs.** Distinct integer seeds were
insufficient to establish independent streams for the archived D3
executable. Its default generator updates the state by multiplication
by 48828125 modulo 2³¹. For example, the state starting at 2014300340
reaches 2014300372 after 92,666 updates. These are the initial states
of different ranks in two epoch-025 runs at 125. Another pair at 500
is 2014300426 and 2014300402, separated by 1,108,603 updates. Exact
per-rank draw counts were not logged. These examples establish a risk
of sequence reuse. They do not quantify the covariance of the
deceleration estimates. The original campaign is retained for
diagnostics only, including its apparent statistical precision.

Use the normal `Rnd=MersenneTwister` setting in isolated D3 builds
for the statistical repeat. The [new plan](../test_output/srcOrbiter/goce-convergence-mt-20261221/plan.json)
was frozen before launch with SHA-256
`5a3d04e660770d72892b58ea98dfe99978eaa4021f8fbaf768550660ebfbd4e9`.
All 120 jobs are new. The 720 rank seeds 2015200000–2015200719 are
distinct from the earlier plan. Retain the five epochs, exposures,
sample windows and acceptance rules. Compare the two campaigns
separately. No pilot sample enters the repeat. The NASA plate build
already selected Mersenne Twister. The global AMPS generator choice
and all nightly references remain unchanged.

**Boundary-rate correction.** The [independent scientific review](GOCE_SCIENTIFIC_REVIEW.md)
also identified a total-speed switch that suppresses transverse thermal
injection and an eligibility check that kept only the last species.
At epoch 025 the two Z-face nitrogen rates per unit density were
8.76 and 0 m/s, versus 224.81 and 216.05 m/s from the incoming
Maxwellian first moment. This discrepancy concerns the gas entering
the domain. A drag difference must be measured with the particle mover.
Treat all earlier GOCE force grids, wind comparisons and uncertainty
estimates from that implementation as historical diagnostics.

The corrected repeat selects `define AMPS_ORBITER_NORMAL_FLUX _PIC_MODE_ON_`
under `#General` along with Mersenne Twister. The opt-in
[Orbiter boundary code](BoundaryInjection.cpp) uses the
[same incoming flux](NormalFlux.h) for block selection, particle
weight and Poisson rate. The integral respects the ±10 thermal-unit
support of the native normal sampler. The option leaves the generic PIC
implementation and historical regression configurations unchanged.
The [rate and velocity audit](../test_output/srcOrbiter/goce-normal-flux-20261221/linked-final/receipt.json)
compared 131 face fluxes and seven integrated species rates with
independent quadrature. Maximum relative differences were 6.66 × 10⁻¹⁵
and 3.77 × 10⁻¹⁵ respectively. Sixteen sampler moments differed from
their predictions by at most 3.15 estimated standard errors.
The corrected N500 binary was checked against 743 generated sources
and launched at 16:18 CST with six MPI ranks. A
[five-state control](../test_output/srcOrbiter/goce-convergence-mt-legacy-flux-20261221/plan.json)
retains the old boundary flux with Mersenne Twister for a separate
comparison. The first diagnostic run of the older mover audit stopped
on SIGTERM before any final estimate. Preserve that partial record.
The numerical controls for interpretation use the corrected build.

**Sampling clock.** The solver writes a sample before injection and
motion in each time step. The 25 initial sampling slots contain 24
completed moves and the native output still divides by 25. The final
1,000 slots, numbered 1,576–2,575, cover moves 1,575–2,574. The
corresponding physical burn-in is 1,574 time steps. The half-time-step
control has 3,574 steps of burn-in and 2,000 moves in its two final
windows. The analysis labels these intervals explicitly and leaves
native values intact.

**Scattering frame.** The [corrected kernels](../src/models/surface/Surface_particle_interaction.cpp)
resolve the incident velocity along the two orthonormal face tangents.
A residual within 16 binary64 machine epsilons of the incident speed
is treated as numerically unresolved, with zero tangential speed and
the existing normal-incidence azimuth rule. The final outward normal
determines the handedness of the frame. The linked regression covers
both original front normals, a rotated frame, resolved near-normal
incidence, oblique and grazing beams. The [unit test](../test/srcGasSurfaceInteractionTest/main.cpp)
passed 737 checks and its three expected parameter-error runs.
All 40 cases of the four-rank plate suite passed, with 40 million
impacts and 2,462 checks. The input grammar passed its seven checks.
[Regression receipts](../test_output/srcOrbiter/goce-phase3-audit-20261221-33GI0pCA/)
· [Independent review and method recheck](GOCE_SCIENTIFIC_REVIEW.md).

**Laboratory results.** The [64-case N₂ rerun](../test_output/srcOrbiter/goce-nasa-n2-basis-20261221-segment-07/run-verification.json)
passed with 1,280,000 impacts and the original seeds 370100–370163.
Seed 370148 completed 20,000 outward events. Its largest moment
discrepancy was 0.816 standard errors. The maximum over all configured
cases was 3.622 against a limit of 5. All 84 event, summary and force
files of the 28 unaffected controls matched their original bytes.
An external termination after the first 13 successes was recovered
in separate segments. The [case table](../test_output/srcOrbiter/goce-nasa-n2-basis-20261221-segment-07/n2-plate-controls.csv)
resolves each complete run, and all 344 listed artifacts were checked
against their digests. Four additional published fits have unsupported
negative angles and remain excluded. Agreement with published fits
checks their reconstruction. Those fits share the force measurements.
[Laboratory design and limits](GOCE_LABORATORY.md)
· [Scattering archive](/data/vtenishe/goce/processed/gas-surface-interaction/benchmarks/nasa-tp3701-n2/).

**Other wall laws.** All 144 fixed-axis 3D-RAW checks passed at the
tested well depths, and the incident-aligned negative control failed
nine. The published normal-incidence discrepancies remain unresolved.
The diffuse–CLL transverse bound excludes a common-frame, centered
mixture under the stated point-density interpretation. The detector
and MD bin widths are missing. A computational cutoff gives no
measured residence time. DRIA convention A at 0.82 gives an effective
high-energy accommodation of 0.76 and an equilibrium flux energy of
2.12 kT instead of 2 kT. This 6% excess precludes an equilibrium
claim. The study retains the empirical wall law at the original setting.

**Flight data.** The [observation replay](GOCE_OBSERVATIONS.md)
reproduced the historical projections for the 100-epoch and 50-epoch
grids. The 300 contributing native records all had adjacent VC2
support with validity word 1. The six wall-law comparisons remain
descriptive. For the 30 October 2013 candidate, the audit used
metadata only. Of 86,400 CCD timestamps, five lack VC2 coverage
and one has a supporting validity word other than 1. Dated residual
calibration, clipping semantics, operating and propulsion records,
signed non-drag accelerations and joint uncertainties remain open.
No observation or residual was scored on the candidate day.

**Regression results.** The [six-suite audit](../test_output/srcOrbiter/goce-phase3-audit-20261221-33GI0pCA/regression-results.csv)
verified the generated Table targets, binary digests and all 22
difference files. The gas–surface unit suite ran on one rank.
The plate and GOCE wall-selection suites used four ranks, and both
spheres and GOCE epoch 042 used eight. The initial two sphere checks
stopped because the default Python lacked NumPy. Running the same
Check targets against the same native files with `/usr/bin/python3`
and NumPy 1.24.4 passed. The initial errors and the rechecks are
archived separately. Epoch 042 reproduced `C_D = 3.334541381`.
All four wall selections passed with 16 distinct rank seeds.
The references exercise the original inflow configuration. The
corrected flight experiment has its own external-flux and Monte Carlo
tests. The working tree also passed 65 Python tests at this checkpoint.

#### GOCE phase 3 results after scientific review, 22 December 2026

The three implementation and review steps have run. **Numerical
qualification remains open. Independent flight validation is skipped.**
The [study report](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/GOCE_REPORT.md)
preserves individual failures, measured acceleration pairs and
uncertainty definitions. The [reading copy](../test_output/srcOrbiter/goce-phase3-delivery-20261222/GOCE-Phase-3.pdf)
contains the main results and 12 figures. The
[report archive](../test_output/srcOrbiter/goce-phase3-delivery-20261222/GOCE-Phase-3.zip)
includes the original CSV, PNG, EPS and PDF files.
[Scientific review](GOCE_SCIENTIFIC_REVIEW.md) · [Report generation](GOCE_PHASE3_REPORT.md)
· [Test dispositions](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/status.csv).

**Execution and scope.** The working checkout was based on
`8ff141cce307ef30b5262a69fabe0623887e4b23`. The flight experiment
reused the archived D3 source at
`079617526077489cacb81b1ac7ac6034b56f854c` with the documented
boundary overlay and generator configuration. The original 120-run
matrix finished and is retained as a diagnostic. A separate 120-run
matrix used corrected flux and Mersenne Twister, plus five legacy-flux
Mersenne Twister controls and four instrumented runs. Each used six
MPI ranks. The corrected epochs span 28 October 2013 at 21:02:20.192835
through 29 October at 00:00:00 UTC. Only these five states used the new
flight configuration. The archived 100-epoch, six-wall and wind grids
remain legacy diagnostics. The [numerical guide](GOCE_CONVERGENCE.md)
records the build and replay commands, seed allocation and inputs.
Replay currently depends on the archived D3 tree and local study
helpers. Keep those paths available along with the persistent
laboratory and flight data under `/data/vtenishe/goce`.

**Precision at the production injection setting.** Deceleration is
positive opposite the inertial velocity. The three uncertainty columns
use the scatter of eight separately seeded runs, expressed relative
to their mean. The 95% interval uses seven degrees of freedom. These
quantities address Monte Carlo sampling only.

| Epoch | Mean deceleration (µm/s²) | Single-run SD (%) | Mean SE (%) | Pointwise 95% half-width (%) |
|---|---:|---:|---:|---:|
| 001 | 8.627328 | 0.64394 | 0.22767 | 0.53835 |
| 013 | 11.393016 | 0.42185 | 0.14915 | 0.35268 |
| 025 | 8.619691 | 0.45029 | 0.15920 | 0.37645 |
| 038 | 11.237454 | 0.23909 | 0.08453 | 0.19988 |
| 050 | 8.663746 | 0.47797 | 0.16899 | 0.39959 |

The per-run 0.2% target failed at every state. Four of five means met
0.2% at one SE. Only 038 had a 95% interval half-width below 0.2%.
Epoch 001 at N500 also failed the nominal seed-scatter check
(χ² = 19.119 on 7 degrees of freedom, two-sided p = 0.01564).
The remaining 14 cells passed. The pooled p = 0.899 does not remove
this failure. All five independent-hit SD slopes met −0.50 ± 0.05.
Only one of five empirical SD slopes lay within that band, although
all five nominal intervals included −0.50.
[Precision](../test_output/srcOrbiter/goce-convergence-mt-20261221/analysis-final/production-precision.csv)
· [Scaling](../test_output/srcOrbiter/goce-convergence-mt-20261221/analysis-final/scaling.csv).

At 025 the N500 minus N31.25 shift was −0.08815 µm/s², or −2.11
combined empirical SE. This was the one flag among 15 refinement
contrasts. Eight of 30 paired late-window contrasts exceeded two SE,
including 025 at N500. Shared windows and eight replicates limit the
inference. Investigate burn-in and replicate variability before
claiming convergence. The contrasts remain in the
[refinement table](../test_output/srcOrbiter/goce-convergence-mt-20261221/analysis-final/mean-contrasts.csv)
and [window table](../test_output/srcOrbiter/goce-convergence-mt-20261221/analysis-final/late-window-contrasts.csv).

**Transport controls.** The first reflected-particle tracer changed
the particle signature used for cell sorting and consequently changed
the random draw order. The corrected diagnostic restores the padding
byte only in the temporary sort copy. The transported marker remains
at byte 73 of an 84-byte record, before fields at 76 and 80. The
baseline reproduced all seven force windows and component histories
exactly. All four runs closed their total, species and reflected
inventories with zero counted mover errors. At 025 the half-step,
finer cut-cell grid and larger domain changed mean deceleration by
−0.05403, +0.00530 and −0.03475 µm/s², respectively. All 12 component
and projected contrasts were within two conditional SE. The projected
two-SE widths were about 0.83% of the baseline, too wide to establish
0.2% accuracy. The domain change also changed the volume mesh.
Surface tessellation sensitivity remains untested in this set.
[Control contrasts](../test_output/srcOrbiter/goce-numerical-controls-normal-mt-20261221/analysis-final/numerical-force-contrasts.csv).

**Flight interpretation.** Corrected minus legacy flux with the same
generator ranged from −0.377% to +0.983% of corrected deceleration.
Only epoch 025 exceeded two conditional SE. Each legacy state had one
realization. The observed signed differences against the native X
pairs retain bias and other force contributions. The empirical DRIA
convention A at 0.82 gives an equilibrium mean outgoing energy 6%
above the incident mean. Do not infer material parameters from these
residuals. The independent day remains unscored.
[Flux controls](../test_output/srcOrbiter/goce-convergence-mt-legacy-flux-20261221/analysis-final/flux-contrast.csv)
· [Model and raw CCD](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final/corrected-mt-vs-raw-ccd.csv)
· [Observation requirements](GOCE_OBSERVATIONS.md) · [Laboratory limits](GOCE_LABORATORY.md).

**Final checks.** The independent recheck reproduced all 840 printed
species weights to within 4.32 × 10⁻⁷ relative, all 12 numerical
perturbation contrasts, all 64 plate moment checks and ten signed
flight residuals. Reanalysis reproduced the 27 numerical CSV, JSON
and PNG outputs byte for byte. The [shared test run](../test_output/srcOrbiter/goce-phase3-report-20261221-reviewed-final-tests.log)
passed all 65 tests. From the AMPS root, run
`/usr/bin/python3 -B test_output/srcOrbiter/goce-phase3-audit-20261221-33GI0pCA/collect-study.py reviewed-final`
to rebuild the local reading package from the completed study.
Packaging verified 401 input digests, 12 figure sets and 106 ZIP
member checksums. The study scripts and original flight archives
remain separate from the reading package.

### Phase 3A, 3B and 3C concurrent start

**22 December 2026 CST, base revision `38d23ad`.** The three
streams use the corrected normal-flux build or standalone physical
references as appropriate. Each has a separate output directory.

| Stream | Work started | Remaining qualification |
|---|---|---|
| 3A. Convergence and transport | Launched 24 six-rank DRIA runs across 001/N500, 025/N500 and 025/N31.25 at eight new seeds each. The plan retains the previous 1,000-slot window and adds three disjoint 1,000-slot windows at the same time step and particle weights. The first native run passed the audit of all ten windows after correcting a list-versus-tuple comparison of logged steps and weights. The original error receipt is retained. [Protocol and status commands](GOCE_CONVERGENCE.md#longer-burn-in-follow-up) · [First audited snapshot](../test_output/srcOrbiter/goce-phase3a-burn-in-20261222/check-first-native/status.json). | Complete the repeated-window and between-seed audits. The three selected cells address earlier flags. Surface tessellation, isolated injection distance and the full convergence scope remain open. |
| 3B. Advanced wall verification | Six separately sampled 3D-RAW controls with 120,000 trajectories passed all 12 expected-energy and replacement-fraction checks. An independent readback reproduced the threshold sweep and the upper energy bound for replacing any subset of archived trajectories with 373.15 K diffuse emission. The Figure 14 gaps after six sampling standard errors and figure readback allowances were 3.785 kJ/mol for FEP and 2.247 kJ/mol for Alodine. [Results and source limitations](GOCE_RAW3D_FIGURE14.md). | The bound concerns the sampled natural histories. Full Figure 14 reproduction requires the numerical output and exact beam, potential and estimator settings. Diffuse–CLL still needs normalized numerical histogram data and a reciprocal formulation. |
| 3C. Aerodynamic benchmarks | Launched 24 linked finite-temperature slab cases spanning specular and diffuse reflection, three speed ratios and four incidences. The closed-form panel reference and independent quadrature agreed for all 168 species-force vectors. The first completed run, specular at speed ratio 2 and normal incidence, missed the drag gate with total drag 1.982% below the analytical reference. A separate specular replay with longer burn-in and exposure is running with the original gates. [Slab specification and replay](GOCE_SLAB_VERIFICATION.md) · [Live audited results](../test_output/srcOrbiter/goce-v2-slab-20261222-mpi/result-audited.json). Separately archived the TU Delft GOCE SPARTA table and geometry releases. Verified 19,404 coefficient rows, 2,480 geometry facets and a fixed 45-row reference selection. [SPARTA acquisition and matching requirements](GOCE_SPARTA_REFERENCE.md) · [Reference audit](../test_output/srcOrbiter/goce-phase3c-sparta-reference-20261222-YXPsR8ta/reference-audit.json). | Complete the linked slab comparisons, then the remaining analytical cases. The matched spacecraft runs need the source simulation gas states, effective reflection temperatures, angle and mesh conventions. |

**Results audited 22 December 2026 at 10:41 CST.** All 24
six-rank longer-burn-in runs completed. Both high-injection states passed
all six paired late-window deceleration checks. At low-injection epoch
025, one of three deceleration checks failed. The final-window
high-minus-low injection contrast at 025 was +0.01265 µm/s² with a
combined SE of 0.05002 µm/s² and passed the two-SE screen. Pooling the
three later windows gave a mean SE below 0.2% in all three cells. The
pooled impact-based scatter check failed at 025/N500 with p = 0.03429.
The full numerical qualification remains open.
[Final burn-in audit](../test_output/srcOrbiter/goce-phase3a-status-20261222-dact65CG/analysis/).

The original slab grid finished with 18 passes, six failures and zero
execution errors. Five misses were at oxygen speed ratio 2 and one at
speed ratio 10. A separate longer specular replay at speed ratio 2 and
normal incidence passed with total drag 0.015% below the analytical
reference. It used both a longer burn-in and a longer sample. The
original six failures remain recorded.
[Original slab audit](../test_output/srcOrbiter/goce-v2-slab-20261222-mpi/result-audited.json)
· [Longer replay](../test_output/srcOrbiter/goce-v2-slab-startup-20261222/result-audited.json).

### Phase 3 Round 1 follow-up

Started concurrently on 22 December 2026 from revision `0a706ff`.
The follow-up uses the archived original results and records fresh
test plans and outputs in separate directories.

| Stream | Round 1 scope | Evidence required |
|---|---|---|
| 3A.1 and 3A.3 | Re-audit the 24 independent-seed runs and investigate the flagged deceleration windows and seed scatter. Trace production particle transport and develop direct geometry checks for missed hits and penetration, with repeated impacts reported separately. | Preserve the original force histories. Any instrumented replay must preserve the draw order, particle record layout and force histories of the same-seed baseline. Inventory closure alone cannot detect all geometric transport errors. |
| 3B.1 and 3B.2 | Audit the original TU Delft STL, verify the conversion to AMPS geometry and recover the settings behind the SPARTA force table. | Establish the native topology and projected areas. A matched force comparison needs the documented scale, axes, angle signs, gas and reflection conditions, and the distinction between direct simulation and interpolated rows. |
| 3C.1 | Follow up the six original slab misses with the same geometry, gas, wall laws and analytical force references. Isolate the burn-in effect with equal exposure windows and the averaging effect with longer exposures. | Record the native window indices and solver provenance. Keep the original Cartesian and drag criteria and the historical V2 results. |

The 3A re-audit accepted all 24 archived runs. Seventeen of 18 paired
screens passed across the deceleration and impact-rate contrasts. The
flagged 025/N31.25 deceleration contrast was −0.09484 µm/s² with a paired
SE of 0.03045 µm/s². At 025/N500 the pooled seed variance was 0.212 times the
independent-hit estimate (two-sided `p = 0.03429`). The 001/N500 window
corresponding to the earlier scatter flag passed in the fresh-seed campaign
(`p = 0.6003`). These checks identify the cases for follow-up.
[Archive re-audit](../test_output/srcOrbiter/goce-phase3a-round1-analysis-gq7FHbt3/burn-in/).

At 025/N31.25 the symmetric force decomposition assigns −0.09872 µm/s²
to changing species impact counts and +0.00388 µm/s² to changing mean
impulse per hit. The count contribution is mainly atomic oxygen and
its pointwise 95% interval includes zero. For the eight 025/N500 seeds,
including covariance between late windows reduced the pooled empirical
variance to 25.4% of the estimate from empirical window variances alone.
This describes the sampled histories. The cause of the covariance needs
further testing.
[Component and covariance analysis](../test_output/srcOrbiter/goce-phase3a-round1-analysis-gq7FHbt3/attribution-final/).

The 3A transport observer passed eight standalone analytic geometry
checks. A private six-core build started for a same-seed replay of
epoch 025 at N31.25. The observer compares all native face events
and a deterministic sample of other segments with an independent
extended-precision all-facet calculation. It samples particle
locations for winding-number penetration checks and records
edge, near-grazing and repeated-hit counts. The linked result
requires a matching native force history. The six-rank Open MPI
preflight and build passed. The linked replay started on cores 0–5.
[Transport methods](GOCE_PHASE3A_ROUND1.md)
· [Build receipt](../test_output/srcOrbiter/goce-phase3a-transport-20261222/build.json)
· [Native replay log](../test_output/srcOrbiter/goce-phase3a-transport-20261222/replay/two-orbits-025/two-orbits-025/amps.log).
The first linked replay found no strict interior points in 1,097,105
sampled endpoints and no clear discrepancies in 591,002 checked
segments. It included all 41,428 native hits and recorded 20
same-move repeat hits. Its force histories diverged from the archived
same-seed baseline at the first nonempty output, so the combined
replay screen failed. The archived run loaded precomputed normals and
center-node measures that the first observer run regenerated. Matching
those initialization inputs is necessary to test whether the observer
preserves the same particle histories.
[First linked replay audit](../test_output/srcOrbiter/goce-phase3a-transport-20261222/replay-audit.json).

The matched-cache six-rank replay passed. All native final force,
force-history and component-history records were byte-identical to
the original. The observer checked 591,379 segments, including every
one of the 41,520 native face hits. It found zero clear missed,
unexpected or misplaced crossings and zero strict interior locations
among 1,097,781 sampled endpoints. It counted 26 repeat hits in the
same global move. This qualifies the observer for the tested epoch
and seed, within its sampling and geometric margins. Broader transport
and convergence checks remain open.
[Matched-cache replay audit](../test_output/srcOrbiter/goce-phase3a-transport-20261222/replay-matched-cache-audit.json).

The 3B geometry audit retained the 2,480 original facets and found
26 intersecting facet pairs whose contact extends beyond their shared
vertices or edges. The released STL has paired edges and consistent
winding, but it fails the embedded-shell check. The BDF copy preserves
the original coordinates and connectivity for reader diagnostics.
The linked AMPS reader and writer reproduced all 3,726 binary64 coordinates
and all 2,480 ordered facet records. An independent segment and planar
readback found witnesses for all 26 flagged contacts.
The 4,000-pixel AMPS silhouette areas agreed within 0.01084% with
the independent projected union along the native axes and a diagonal.
Published dimensions and projected areas support millimetre coordinates.
The original SPARTA surface, signed transform and per-node solver inputs
are still needed for a matched benchmark.
[Geometry audit](../test_output/srcOrbiter/goce-sparta-mesh-20261222-yMNvVIhr/geometry/mesh-audit.json)
· [Source input checklist](GOCE_SPARTA_REFERENCE.md#inputs-to-request-for-the-archived-082-file).

The 3C follow-up uses three fresh one-rank seeds for each of the six
original misses. The recorded schedule retains the original 200-slot
window after 174 moves and adds 1,000-slot windows after 1,574, 2,574
and 3,574 moves. Compare the later windows at equal exposure and
also pool the last two to estimate the effect of a longer sample.
Comparisons of the early 200 slots against a late 1,000-slot window
change both burn-in and exposure. The original Cartesian and drag
limits apply to each native scored window. Four jobs started on separate
physical cores and the remaining 14 entered the queue.
[Slab follow-up plan](../test_output/srcOrbiter/goce-v2-slab-round1-20261222/plan.json).
The first four jobs reached the scheduled 200-slot output with its
expected native index. All three low-speed-ratio total drag estimates
were below their acceptance intervals. The high-speed-ratio case satisfied both
its atomic-O and total-force limits. These early records are a startup
diagnostic while the corresponding late windows are still running.
[First 200-slot results](../test_output/srcOrbiter/goce-v2-slab-round1-20261222/startup-window-snapshot.json).

**22 December 2026, 11:16 CST.** The slab follow-up has one audited
completion, four running jobs, 13 queued jobs and zero execution errors.
The completed diffuse case at oxygen speed ratio 10 and normal incidence
passed both scored force criteria in the 200-slot window and in the
1,000-slot windows beginning after 2,574 and 3,574 moves. The earlier
1,000-slot window missed the atomic-oxygen drag interval at +2.07 native
standard errors. Its total drag passed, and the two later total drag
estimates were 0.013% and 0.047% above the analytical reference. The
paired between-seed comparison remains pending.
[Slab follow-up status and scores](../test_output/srcOrbiter/goce-v2-slab-round1-20261222/report.json).

**22 December 2026, 12:02 CST.** Eight slab jobs have audited results,
four are running and six are queued. No execution errors are recorded.
Two of eight early 200-slot windows and 12 of 16 late 1,000-slot windows
pass both the total and atomic-oxygen force criteria. All eight early
total drag estimates are below the analytical reference, by 0.15–4.88%.
The 16 late total drag estimates are within 0.74% of the reference.
Four late windows still miss at least one criterion. The paired
between-seed analysis awaits the remaining realizations.

**22 December 2026, 13:35 CST.** All 18 slab follow-up jobs finished and
passed the native output audit. There were zero execution errors.
The original criteria passed in 7 of 18 early 200-slot windows,
16 of 18 earlier 1,000-slot windows and 32 of 36 late 1,000-slot
windows. Late total drag residuals ranged from −0.7345% to +0.3501%.
Pooling the two late windows within each seed gives six condition
means from −0.2446% to +0.0623%. With three independent seeds per
condition, all six pointwise Student-t 95% intervals for the
pooled total drag residual and all six intervals for the paired
equal-length late-window contrast include zero. These intervals
describe limited precision and do not replace the original force
criteria. Four late windows still missed a force criterion. Differences
between the 200-slot startup window and the longer late window include
both elapsed time and exposure. The original V2 grid retains its
18 passes and six failures.
[Completed slab results](../test_output/srcOrbiter/goce-v2-slab-round1-20261222/report.json).

### Phase 3 Round 2

Started three parallel streams on 22 December 2026 from revision
`0a706ff` with the Round 1 verification scripts in the working tree.
The earlier numerical and slab flags remain recorded.

| Stream | Round 2 scope |
|---|---|
| 3A.2 | Repeat the epoch-025 time-step and AMR controls and test coplanar facet subdivision. Compare matched physical averaging times and audited weights. The existing outer-boundary injection changes with the volume mesh when the box is enlarged. Report that coupled contrast separately from any isolated boundary-distance test. |
| 3B.4 | Test further consequences of the archived 3D-RAW and diffuse–CLL formulations. Prepare SPARTA benchmark decks from explicit direct-run inputs and a verified surface. The original release still lacks a clean simulation mesh and per-condition setup, so matched spacecraft scoring remains pending. |
| 3C.2 and 3C.3 | Compare production DRIA and CLL slab forces with independent velocity quadrature and test equal-speed-ratio O, N₂ and He coefficients. Verify the DRIA convention A force law and report the earlier equilibrium-energy limitation. Keep the original force acceptance criteria. |

The 3C plan defines 24 V4 cases and four additional V5 runs sharing
the two V4 oxygen controls. A separate quadrature computes incident
and re-emitted momentum by integrating radial velocity densities.
Its 168 species-force vectors agree with the V4 plan to a maximum
relative vector difference of `1.05e-14`. That check covers the
reference calculations. The AMPS simulation criteria are scored
only from completed native outputs.
[Frozen slab plan](../test_output/srcOrbiter/goce-v4-v5-slab-round2-20261222/plan.json)
· [Independent force check](../test_output/srcOrbiter/goce-phase3-round2-independent-20261222/slab-plan-cross-check.json).

The first four slab simulations started on separate cores 12–15.
V5 uses independently seeded, species-resolved forces from
collisionless mixtures. The archived executable requires positive
densities for all compiled species. The V5 targets use the same
molecular speed ratio and wall-to-gas temperature ratio and match
the nominal nondimensional step and sampling exposure.
[Slab test methods](GOCE_SLAB_VERIFICATION.md).

The 3A six-rank baseline replay passed the exact force and particle
record-layout checks. The conforming split of each original triangle
into four coplanar children preserves the shape through rounding.
The first subdivision probe produced 2,486 AMR blocks, compared
with 2,360 in the baseline, despite identical domain and minimum cell
sizes. Score the automatically refined case as a coupled
tessellation and volume-grid experiment. A separate fixed-topology
diagnostic rebuilds the cut-face lists on the baseline volume grid.
[GOCE invariance plan](../test_output/srcOrbiter/goce-phase3a-round2-20261222/plan.json).

The 3B deep-well test compares time-reversed pairs among the paths
that escaped by 512 collisions at the published FEP and Alodine
well depths. Of 240,000 thermal-flux incidents per material, 199
FEP and 2,954 Alodine paths escaped. Nine Alodine pairs reached
the event minimum and passed. The other 47 pairs across the two
materials were too sparse to score. These are finite-path tests.
They do not determine the eventual escape distribution.
[Deep-well results](../test_output/srcOrbiter/goce-phase3b-round2-AnNbrYcU/raw3d-deep-well.csv).

For the published diffuse–CLL beam, three explicit sign treatments
of the normal velocity produce distinguishable peak-scaled marginal
shapes. Folding the diffuse term before adding the impulsive term
gives an RMS shape residual of 0.0112. Conditioning the signed sum
on outward velocity gives 0.3286, and folding the signed sum gives
0.3674. The unconditioned signed sum has 23.0% non-outward mass.
This identifies which tested convention reproduces the printed
normal marginal most closely. Figure 8 numeric bins and normalization
are unavailable, and the equilibrium issue remains open.
[Normal mapping audit](../test_output/srcOrbiter/goce-phase3b-round2-AnNbrYcU/dcll-normal/normal-mapping.json).

The SPARTA input generator binds explicit direct-run inputs and the
mesh digest to the archived coefficient table. It requires a
closed, outward-wound surface without geometric intersections.
It saves the signed frame rotation and fixed 1 m² normalization
with the decks. Six fixtures passed. A controlled deck passed
linked `--check-all` and `--check-input` on the projection-aware
Orbiter build. The isolated AMPS configuration and source generation
also resolved the emitted species mass, mesh filename and domain
offset fractions in a controlled fixture. The earlier parser rejection
on the older build is preserved. Actual GOCE coefficient scoring awaits the original
simulation surface, signed axes and direct-node inputs.
[Linked parser fixture](../test_output/srcOrbiter/goce-phase3b-round2-AnNbrYcU/linked-parser-fixture/check-all-projection-build.log).

All 12 primary 3A control runs passed the native force and particle
budget audits. The reported statistical weights match the baseline
for all seven species. At matched physical exposure, half-stepping
passed all four force screens. Finer AMR passed the along-track
screen and flagged the Y and Z components at −3.398 × 10⁻⁵ N
and −1.722 × 10⁻⁵ N, respectively. The automatically refined
subdivided surface flagged X and along-track deceleration. The
three along-track contrasts were +0.05234 ± 0.03934,
+0.03832 ± 0.03603 and +0.09499 ± 0.02565 µm/s², respectively,
where the uncertainty is one combined standard error. Their 95%
interval half-widths were 1.233%, 1.101% and 0.701% of baseline.
The contrasts do not establish 0.2% numerical accuracy.
[Primary design and contrasts](../test_output/srcOrbiter/goce-phase3a-round2-20261222/analysis-primary/).

The fixed-topology subdivision probe loaded the archived octree with
its stored cut-face lists marked stale in a private copy. AMPS
redistributed the 1,200 current facets and recomputed surface normals
and cut-cell measures. The resulting volume mesh was byte-identical
to the 2,360-block baseline. Four fresh-seed production replays were
started after this probe. The initial probe that rejected an archive
still marked current is preserved.
[Fixed-topology plan](../test_output/srcOrbiter/goce-phase3a-round2-20261222/fixed-surface-plan.json).

**22 December 2026, 13:57 CST.** The first four slab jobs completed
without execution errors. All three DRIA V5 pairs passed the
four-combined-standard-error criterion. At oxygen speed ratio 5 and
45° incidence, the CLL V4 case passed. The DRIA V4 case passed the
total-force checks and missed the atomic-oxygen drag interval at
−2.021 native standard errors. Four jobs are active and 20 are queued.
[Slab verification results](../test_output/srcOrbiter/goce-v4-v5-slab-round2-20261222/report.json).

**22 December 2026, 14:01 CST.** All 16 fresh GOCE invariance
runs passed native re-audit. The four fixed-topology subdivision
runs reproduced the baseline volume mesh byte for byte. Their mean
along-track deceleration change was −0.01651 ± 0.03263 µm/s²
at one combined standard error, with a Welch 95% interval
from −0.09943 to +0.06642 µm/s². All four force screens passed.
For the subdivided surface, the automatic-grid mean minus the
fixed-grid mean was +0.11149 ± 0.03421 µm/s² in an exploratory
comparison of the two independent seed groups. The 95% interval
was +0.02528 to +0.19771 µm/s². The conditional result indicates
a grid contribution in this control. Numerical accuracy at 0.2%
and isolated injection-boundary distance remain open.
[Final 3A analyses](../test_output/srcOrbiter/goce-phase3a-round2-20261222/analysis-final/).

The slab queue continues on cores 12–15. A separate six-run V5
control is being prepared on the freed cores with O-only, N₂-only
and He-only builds. It uses the same speed and temperature ratios,
specimen, wall settings and force criterion as the species-resolved
comparison. The original 28-job plan remains in use.

All six species-resolved V5 pairs passed. The largest Cartesian or
drag contrast was 2.44 combined standard errors against a limit
of four. The six native outputs reproduced the target speed ratio
and temperature ratio on identical volume-mesh bytes. The spread
in printed `U * dt` was `2.35e-7` relative, with a common interval
after accounting for the printed time step precision.
[Species-resolved runtime audit](../test_output/srcOrbiter/goce-phase3-round2-independent-20261222/v5-mixture-runtime-audit.json).

All six pure-species V5 runs started on cores 0–5. Their isolated builds
retain the corrected flux and Mersenne Twister with gas collisions
disabled. Only the selected species and the inactive self-pair in the
collision card differ. [Pure V5 plan](../test_output/srcOrbiter/goce-v5-pure-round2-20261222/plan.json).

An additional 3A diagnostic is investigating the distance-only control.
It prescribes the same uniform drifting reservoir flux on the six
faces of a smaller box enclosing every spacecraft facet. The native
production sampling callback, volume grid and physical particle weights
are retained. An outgoing collisionless ray continues away from a
convex injection box once it crosses its boundary. That lets the
diagnostic keep the original outer removal boundary. Inflow face
tiling, native rank ownership, physical exposure and particle budgets
must be checked in the linked test before interpreting the contrast.

**22 December 2026, 14:13 CST.** All six pure-species V5 cases completed
and passed their independent force oracles. All six V5 pairs passed.
The largest absolute Cartesian or drag contrast was 2.23 combined
standard errors. All six comparisons with the corresponding
collisionless-mixture species forces also passed. The native mesh
and sampled `U * dt` passed the matched-exposure checks.
[Pure V5 results](../test_output/srcOrbiter/goce-v5-pure-round2-20261222/report.json).

**22 December 2026, 14:22 CST.** The pure-O V4 grid passed all
24 cases, with zero execution errors. It includes 22 fresh runs
and the two previously specified pure-O V5 controls at speed
ratio 5 and 45° incidence. These controls use the same geometry,
velocity, wall parameters and 1,000-slot scoring window as the
corresponding V4 cases. The largest absolute Cartesian residual
was 2.642 native standard errors. The largest absolute drag
residual was 1.867 native standard errors. The seven-species
matrix remains a separate test and continues to run. The pure-O
pass leaves the original mixture misses and the Round 1 V2 results
in place.
[Pure-O V4 results](../test_output/srcOrbiter/goce-v4-pure-o-round2-20261222/report.json).

The six-rank interior-injection probe passed on the baseline volume
mesh. The six faces tiled exactly across 360 blocks, with integrated
per-face number fluxes at 9/16 of the outer-boundary values. The probe
preserved the original particle weights, time step and projected area.
The compile-guard and stale-generator attempts are retained. A clean
regeneration produced the verified linked executable, and the four
seeded comparison runs began.
[Interior-injection plan](../test_output/srcOrbiter/goce-phase3a-interior-injection-20261222/plan.json).

**22 December 2026, 14:26 CST.** All four independent interior-injection
runs passed the native source, force and particle audits. The source
moved inward by 1.3276, 0.5064 and 0.5915 m along the three axes while
the volume grid, time step, particle weights and projected area were
preserved. Actual rank redistribution was exercised. Interior minus
outer along-track deceleration was −0.00425 ± 0.02578 µm/s² at one
combined standard error. The Welch 95% interval was
[−0.06483, +0.05633] µm/s². All four force screens passed.
Mean startup hits in the early 50-slot window rose from 3.875 to
172.75. The along-track interval half-width was 0.706%, so this
local test does not establish 0.2% accuracy. This linked diagnostic
supersedes the skipped distance-only entry in the primary report.
[Interior-injection results](../test_output/srcOrbiter/goce-phase3a-interior-injection-20261222/analysis-final/).

**22 December 2026, 14:28 CST.** The seven-species slab campaign
has 16 scored jobs, four running and eight queued. There are zero
execution errors. The 24-case V4 subset has 11 passes and one
atomic-oxygen drag miss at −2.021 native standard errors. The four
additional V5 jobs have finished. One companion run, CLL with
helium set to the target speed ratio, missed the atomic-oxygen drag
interval at +2.034 standard errors. The helium comparison uses
its own force record. All six prespecified V5 pairwise comparisons
passed their original criteria.
[Seven-species scores](../test_output/srcOrbiter/goce-v4-v5-slab-round2-20261222/report.json).

**22 December 2026, 15:39 CST.** All 28 seven-species slab jobs
finished with native exit status zero. The 24 V4 cases gave 20 passes
and four drag-interval misses. All eight cases at each of oxygen
speed ratios 2 and 10 passed. At speed ratio 5, the four misses were
atomic-O drag for DRIA at 0° and 45° and total drag for CLL at 0°
and 75°. Their absolute drag residuals were 2.021–2.311 native
standard errors. All scored Cartesian components met the original
4-SE criterion, with a maximum absolute residual of 2.376 SE. The
largest absolute total-drag residual was 0.787% of the reference.
All six V5 pairwise comparisons in the mixture passed. The one
additional oxygen miss in the CLL helium companion remains recorded.
The independent pure-O grid retains its 24 passes and the pure V5
grid retains its six pairwise passes. The V4 mixed grid and the
Round 1 V2 criteria misses remain unresolved.
[Completed seven-species slab results](../test_output/srcOrbiter/goce-v4-v5-slab-round2-20261222/report.json).

### Phase 3 Round 3

Started three concurrent streams on 22 December 2026 from revision
`0a706ff` with the Round 1 and Round 2 verification changes in the
working tree. The prior numerical and slab misses remain recorded.

| Stream | Round 3 scope |
|---|---|
| 3A.4 | Specify the corrected numerical configuration supported by the native records. Keep independent sampling precision, grid sensitivity and flight accuracy distinct. Repeat the epoch-025 fine-grid comparison at N125 against existing, matched N125 baseline realizations. |
| 3B.3 | Check whether the original TU Delft GOCE conditions can be matched. Separately compare AMPS and SPARTA for a controlled pure-O CLL slab with the same surface, gas and wall parameters and an analytical reference. |
| 3C.4 and 3C.5 | Compare the dimensional mixture force against summed pure-species forces at identical inflow and wall state. Check specular and diffuse multiple reflections with finite, closed 60° and 90° V-grooves. |

The V7 reference samples the full drifting Maxwellian and integrates
the `abs(v)`-weighted particle flux through the projected disk of
an enclosing sphere. Each ray uses the frozen fixture coordinates
with its finite plate ends and lips. Specular paths follow deterministic
reflection. The diffuse quadrature uses cosine-weighted directions
and integrates the independent effusive speed distribution through
its first moment. The reference sums the first-hit and later-hit
impulses separately and checks their closure. Independent Sobol
scrambles and a second resolution quantify the numerical uncertainty.

The refined V7 reference uses eight independent scrambles of
524,288 incident rays per fixture. Its four drag estimates are
stable within 0.0192% between the two quadrature resolutions.
Their relative standard errors are 0.0070–0.0143%. The expected
drag from second and later hits is 63.07% and 43.03% for 60° and
90° specular reflection, and 4.905% and 2.996% for diffuse
reflection. The mirrored oriented patches prove that the
expected two transverse components vanish. The report keeps the
raw transverse quadrature estimates for review.
[V7 reference forces](../test_output/srcOrbiter/goce-v7-round3-oracle-symmetric-refined-20261222/oracle.json)
· [Resolution comparison](../test_output/srcOrbiter/goce-v7-round3-oracle-symmetric-refined-20261222/quadrature-refinement.json).

The separately defined SPARTA and AMPS comparison completed 16
SPARTA runs on the pure-oxygen CLL slab. All 20 declared force
screens passed. The SPARTA, AMPS and analytical drag coefficients
at a fixed 1 m² reference area were 6.23810 ± 0.00519,
6.19969 ± 0.02818 and 6.23871, respectively. Quoted uncertainties
are individual standard errors. The refined exterior-domain
comparison preserves physical cell widths, and the half-step
and cyclic-axis rotation controls retain their independent seeds.
These results qualify the controlled comparison. The original
GOCE match remains skipped pending the signed transform, original
simulation surface and direct-node inflow and reflection settings.
A complete replay reproduced all 80 coefficient windows byte for byte,
and the independent Decimal readback agreed with the force analysis.
[Method and reproduction](GOCE_SPARTA_CONTROL.md)
· [Controlled solver comparison](../test_output/srcOrbiter/goce-phase3b-round3-CYX5pnzP/controls-verified/comparison.json).

The GOCE development configuration retains corrected normal flux,
Mersenne Twister, six single-threaded MPI ranks and the original
outer injection, 300-facet geometry and AMR setup. The recommended
long N500 development sample pools 3,000 moves after 2,574 burn-in
moves. The archive supports the long sample at 001 and 025. The other
three epochs have seven-species short-window evidence only. The
archive analysis reopens all 144 corrected trajectories and gives
empirical and impact-based covariance separately. A six-seed N125
finer-grid repeat is comparing the earlier transverse differences
at matching physical exposure. Production numerical qualification
remains open.
[Configuration evidence](GOCE_CONFIGURATION_CANDIDATE.md)
· [N125 plan](../test_output/srcOrbiter/goce-phase3a-round3-amr-N125-20261222/plan.json).

The linked V6 campaign started on cores 10–13. Six fresh runs
compare O/N₂/He mixtures and pure N₂ or He companions using the
physical velocity of the original oxygen (S=5), 45° controls.
The two original pure-O cases are reused unchanged in the
dimensional force sum. The linked V7 campaign started on cores
6–9 and 14–17. It retains eight independent realizations for
each angle and law, plus four native controls to verify that the
particle-history observer preserves same-seed force records.
[V6 plan](../test_output/srcOrbiter/goce-v6-round3-native-20261222/plan.json)
· [V7 plan](../test_output/srcOrbiter/goce-v7-round3-native-20261222/plan.json)
· [Independent V7 reference](GOCE_V7_ORACLE.md).

The six new N125 finer-grid GOCE runs passed their native audits
and matched the eight archived baseline realizations in physical
time step, particle weights and exposure. All four force contrasts
passed the two-standard-error screen in this follow-up. The Y and Z
changes were −1.1372 × 10⁻⁵ N and +1.0316 × 10⁻⁵ N, respectively.
Along-track deceleration changed by −0.02117 ± 0.03569 µm/s²
at one combined standard error. Its Welch 95% interval spans
−0.09964 to +0.05730 µm/s², a half-width of 0.9086% of the
baseline. The earlier N31.25 transverse misses remain part of the
evidence. The production 0.2% target remains unresolved.
[Finer-grid results](../test_output/srcOrbiter/goce-phase3a-round3-amr-N125-20261222/analysis-final/)
· [Candidate configuration tables](../test_output/srcOrbiter/goce-phase3a-round3-amr-N125-20261222/candidate-final/).

V6 finished with six successful native runs. DRIA and CLL both
passed the four-combined-standard-error screen for all total
force components and drag. The direct DRIA mixture and summed
pure-species drag were 2.29664 × 10⁻⁴ N and 2.30390 × 10⁻⁴ N
(−0.315%, −0.734 combined standard errors). The corresponding
CLL values were 1.88706 × 10⁻⁴ N and 1.89619 × 10⁻⁴ N
(−0.481%, −1.136 combined standard errors). All six species-level
comparisons passed the same screen. An independent readback from
the native force files reproduced both sums and standardized
total-force contrasts. The two pure-O receipts retained their
frozen input and result digests.
[Mixture comparison](../test_output/srcOrbiter/goce-v6-round3-native-20261222/report.json)
· [Linked test conditions and reproduction](GOCE_SLAB_ROUND3.md).

**22 December 2026, 16:23 CST.** V7 finished all 36 native runs
with zero execution errors. Each of the four groove conditions
used eight independent realizations and one same-seed run with
the uninstrumented executable. All four conditions passed the
original four-combined-standard-error force and drag gate. The
largest absolute residual was 1.977 combined standard errors.
Independent readback reproduced the scores, both force histories
for all four pairs, all 288 instrumented force partitions and
all 32 instrumented particle inventories.

| Wall law | Included angle | AMPS drag (µN, mean ± SE) | Ray reference drag (µN) | AMPS second-and-later drag fraction | Ray reference fraction |
|---|---:|---:|---:|---:|---:|
| Specular | 60° | 66.240 ± 0.100 | 66.257 | 63.073% | 63.071% |
| Diffuse | 60° | 42.433 ± 0.063 | 42.416 | 4.895% | 4.905% |
| Specular | 90° | 86.051 ± 0.083 | 86.167 | 43.012% | 43.030% |
| Diffuse | 90° | 56.399 ± 0.052 | 56.295 | 2.997% | 2.996% |

The later-hit fractions use signed drag impulses. The largest
later-hit force residual was 2.308 combined standard errors, and
the late-versus-previous equal-window drag differences were
within 1.75 between-seed standard errors. These results verify
the tested finite-groove configurations. The 83-test srcOrbiter
Python suite passed. All three Round 3 streams finished. Earlier
V2 and mixed V4 misses remain open, along with production
numerical qualification and the archival GOCE/SPARTA match.
[Native V7 force and inventory results](../test_output/srcOrbiter/goce-v7-round3-native-20261222/report.json)
· [Reference integration and uncertainty](GOCE_V7_ORACLE.md).

### Phase 3 integration round

Started three concurrent workstreams on 22 December 2026 from
revision `0a706ff` with the Round 1–3 development files in the
working tree. The linked checks use isolated source and run
directories. Prior force criteria and outcomes remain part of
the evidence.

| Stream | Integration scope |
|---|---|
| A · GOCE numerical configuration | Build the corrected normal-flux, Mersenne Twister candidate using the normal AMPS build path. Use the documented epoch-025 state to test an exact early-window replay and an independent long sample on six MPI ranks. Keep the configuration and convergence claims distinct. |
| B · External solver and source provenance | Re-audit the pinned SPARTA slab runs and the native AMPS control against the original criteria. Verify the archival GOCE data and preserve the reasons that spacecraft scoring is skipped. Record the advanced wall-model evidence and outstanding source requirements. |
| C · Linked slab and groove verification | Check the frozen V2–V7 receipts against native outputs, characterize the original slab misses, and replay representative V6 and V7 production-path cases. Preserve the archived gate outcomes and same-seed scope. |

Two existing Table tests exercise the backward-compatible
GOCE nightly configuration and wall selection. The shared
integration record links the three technical evidence packages
and the nightly run checks. It keeps the production numerical,
archival spacecraft and flight qualification states explicit.

Workstream B reproduced 80 scored force windows and all 20
comparison screens across the 16 pinned SPARTA cases. It verified
48 scored SPARTA files and confirmed that the AMPS final force
matches its last native history window. The archival audit passed
its integrity checks. It confirmed 26 intersecting mesh-facet pairs
and found no author-identified direct simulation nodes in the
release. The archival spacecraft force comparison remains skipped.
The six negative CLI checks rejected altered or missing evidence
while preserving the other audit branch. The handoff retains the
experimental status of 3D-RAW and diffuse–CLL.
[SPARTA and wall-model handoff](GOCE_PHASE3B_INTEGRATION.md)
· [SPARTA evidence](../test_output/srcOrbiter/goce-phase3b-integration-final-20261222/evidence.json).

Workstream C rechecked 1,698 archived files and reproduced the
historical V2–V7 decisions, including six V2 and four mixed V4
misses. Five early low-speed V2 misses have negative total-drag
residuals. The mixed V4 misses occur at oxygen speed ratio 5
and have both signs. The two sets do not establish a common
mechanism. The V6 DRIA mixture replay and both V7 diffuse 60°
replays reproduced the native force records byte for byte.
The V7 observer replay also matched the original repeated-hit
impulses and particle inventory. These three comparisons
reuse their original seeds. All four deliberate archive
integrity failure checks were rejected.
[Slab and groove handoff](GOCE_SLAB_INTEGRATION.md)
· [Archive readback](../test_output/srcOrbiter/goce-slab-integration-readback-20261222/report.json)
· [Linked replays](../test_output/srcOrbiter/goce-slab-integration-replay-20261222/report.json).

Both existing four-rank GOCE Table tests passed from a clean
`0a706ff` checkout built with GCC 9.4.0 and Open MPI 4.0.3.
Epoch 042 returned a drag coefficient of 3.341895 in the final 1,000-slot
window. The schema-2 wall-selection preflight found 16 distinct
rank seeds and all four wall/epoch combinations completed on
four ranks. Both difference files are empty. All eight comparison
files also match their reference bytes after decompression of
the archived surface file. A second fresh checkout successfully
exercised the automated build procedure.
[Table results](../test_output/srcOrbiter/goce-phase3-integration-20261222/nightly-results.json)
· [Clean build replay](../test_output/srcOrbiter/goce-phase3-integration-nightly-build-replay-20261222/nightly-build.json).

The corrected six-rank candidate built successfully through
the normal configuration and compilation commands. Its historical
control reproduced all five force-history and force-component
windows byte for byte, with the archived initialization caches,
and verified the seven printed time steps and particle weights.
The independent run regenerated the initialization and matched the
archived volume mesh, time steps and particle weights. Its 3,000
pooled moves included 830,341 modeled impacts. Independent readback
reproduced the along-track deceleration of 8.62345 µm/s² and the
conditional per-hit standard error of 0.01923 µm/s² (0.223%).
This run contributes one independent realization at epoch 025.
[Numerical configuration integration](GOCE_CONFIGURATION_CANDIDATE.md#normal-production-build-integration)
· [Native receipts](../test_output/srcOrbiter/goce-phase3-integration-A-20261222/integration-receipt.json).

The linked Mersenne Twister probe reproduced the expected draw
and the reseeded sequence on all six ranks. The first sandboxed
launch could not open its MPI sockets. The approved native
replay passed on each rank.
[Linked RNG log](../test_output/srcOrbiter/goce-phase3-integration-A-20261222/rng-probe-final.log).

**22 December 2026, 20:06 CST.** All three workstreams and both
nightly regressions finished. The integration index reports
10 passing checks and records the digests of all five input
receipts. Rebuilding the index reproduced its bytes. Production
numerical qualification remains open, with no configuration freeze.
The original V2 and mixed V4 failures remain recorded. The archival
GOCE/SPARTA comparison and independent flight scoring remain skipped.
[Integration index](../test_output/srcOrbiter/goce-phase3-integration-20261222/integration-index.json)
· [Build and report reproduction](GOCE_PHASE3_REPORT.md#phase-3-integration-round).

### Linked experimental oxygen beams, 22 December 2026

The experiment starts at `e3438d1`. It uses the existing CEA plate, one
O_NRLMSIS species, Mersenne Twister, the force-free mover and native
surface callback on four single-threaded ranks per case. The new models
require monoenergetic plate input. The material coefficients come from
the archived Figure 14 and Table 3 fits. For 3D-RAW use the explicit
microscopic chain with a fixed plate tangent and follow each history to
escape. An exhausted computational budget invalidates the run. Figure 8
uses the folded diffuse normal with independent phases. Neither experiment
assigns a material to GOCE.

Before comparison, require the exact planned case, beam and parameter
settings, no absorbed, missing or nonoutward events, and closure of
production impulse and energy against the velocity list using the existing
plate tolerances. Test the rigid smooth limit analytically. Compare
diffuse–CLL first and second component moments against the independent
Rice/Gaussian calculation and its energy tail against quadrature using the
existing five-standard-error plate screen. Compare the rough-wall
normal-incidence means to the archived fully escaped AMPS samples as a
reproducibility check. Report discrepancies from the published plots
separately. The 3D-RAW oblique directions are prescribed sensitivity
cases. No equilibrium, flight or material validation follows from these
numerical checks.

**23 December 2026, linked results.** Both experimental models are
available in the single-species AMPS plate build. The [manual](MANUAL.md#experimental-oxygen-beams)
lists the selectors, physical inputs and units, exact build steps,
single-case examples, batch execution and plotting. The [runtime deck](../input/test/beam-oxygen.in)
keeps all four selections in one file. No GOCE deck, reference,
spacecraft material or flight coefficient was changed.

The build used the source changes over `e3438d1`, GCC 9.4.0, Open MPI
4.0.3, the oxygen version of `flat-plate-scattering.input` and the shared
`input/species.input`. The laboratory executable SHA-256 was
`678c19fef10a7a1336fa7d11fc238673a8e802ba3b43840927cd78b73c4d2c9e`.
The [run plan](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/beams/plan.json)
records the executable, mesh and deck digests, disjoint base seeds, angles
and counts. The [runner](test/experimental_beams.py) used `--jobs 5` and
four single-threaded MPI ranks per case. Individual `run.json` files
record commands, elapsed seconds, return codes and native output hashes.
Laboratory inputs remain under
`/data/vtenishe/goce/processed/gas-surface-interaction`.

All 12 runs finished with 1,045,056 outgoing atoms, zero absorbed and
zero missing. The [comparison](tool/compare_experimental_beams.py)
passed 238 of 238 numerical checks, including component momentum,
translational power and the independent distribution tests. The
largest smooth-control velocity component error divided by speed was
`2.42e-16`. Regenerating the analysis gave byte-identical CSV, JSON and
PNG outputs. The standalone silica command in the manual reproduced
the million-shot event file and all three native summary files exactly.

| Incidence from normal | FEP AMPS ± 1 MC SE | AMPS − published model | Alodine AMPS ± 1 MC SE | AMPS − published model |
| ---: | ---: | ---: | ---: | ---: |
| 0° | 0.80796 ± 0.00193 | +0.02308 | 0.83888 ± 0.00191 | +0.01310 |
| 15° | 0.80380 ± 0.00208 | +0.02238 | 0.83589 ± 0.00202 | +0.01506 |
| 30° | 0.77324 ± 0.00253 | +0.02154 | 0.80811 ± 0.00228 | +0.00621 |
| 45° | 0.72071 ± 0.00290 | +0.01859 | 0.76676 ± 0.00265 | +0.00588 |
| 60° | 0.64861 ± 0.00312 | +0.02397 | 0.69295 ± 0.00295 | +0.00315 |

These dimensionless 3D-RAW energy accommodation estimates use 4,096
atoms per row and material, 451.9 kJ/mol and 373.15 K. The differences
refer to the digitized [Jorge et al. Figure 14](https://doi.org/10.1021/acs.jpcc.5c01627)
**model** markers. The digitization bound is 0.000551, and the original
sampling errors are unknown. AMPS gives higher values at all ten points.
The cause remains unresolved. The oblique comparisons use one prescribed
specimen azimuth. The exact authors' treatment of long-lived trajectories
is unknown. AMPS followed every trajectory to physical escape without a
collision-count re-emission rule.

The diffuse–CLL run used one million 5 eV oxygen atoms on silica at
60° and 675 K. The six component moments were within 0.81 standard
errors of their analytical values. The full fraction with `Eout > Ein`
was 0.200266 (binomial SE about 0.000400), 0.75 SE above the midpoint
of the independent quadrature interval [0.19988156, 0.20005395].
All events enter the statistics, including 1,652 outside the energy
histogram. Peak-scaled RMS differences from the published diffuse–CLL
curves were 0.0106, 0.0111, 0.0075 and 0.0222 for the normal, in-plane,
transverse and energy panels. These are descriptive comparisons with
[Appar and Poovathingal Figure 8](https://doi.org/10.1016/j.ast.2025.111550),
which informed the choice of sampler.

**Equilibrium extrapolation failed.** Applying the silica coefficients
algebraically to incident equilibrium flux gives normal and total
tangential energy ratios of 10.756 and 28.5325, respectively, where
both should be one. A separate 200,000-draw C++ diagnostic with seed
2016100400 gave 10.7625 ± 0.0260 and 28.544 ± 0.0781. Only this diagnostic
extends the algebra beyond the beam. The runtime rejects a mismatched
incident energy or angle. Both laws remain experimental. Independent
material and GOCE flight validation are skipped.

[3D-RAW figure](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/report/raw3d-accommodation.pdf)
· [Diffuse–CLL figure](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/report/dcll-figure8.pdf)
· [Beam table](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/report/beam-summary.csv)
· [Numerical checks](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/report/numerical-checks.csv)
· [Results and reference hashes](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/report/results.json).

**Additional checks.** The 16 four-rank input checks passed, including
valid selections, malformed settings, an inconsistent CLI angle,
epoch-042 preflight and rejection of both experimental models by the
flight executable. Reducing `raw-fep` to one microscopic collision and
requesting 64 impacts produced the expected [unresolved-history error](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/limit/amps.log)
with exit code 1 and no sample or force file. The existing oxygen
`dria-45` plate case passed [59/59 checks](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/previous-dria/checks.csv)
at 8,192 impacts using the same executable. The two new offline tests
verify independent rank seed blocks, the full case matrix, specimen
axes, gas mass and the per-particle energies implied by the deck.
The complete [Python suite](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/python-tests-final.log)
passed 97/97. The manual's two physics blocks matched the resolved MPI
input, and all three Bash examples passed syntax checks.

Reproduce the standalone C++ checks from the repository root. Both
passed with undefined-behavior sanitization enabled. The
[adapter test](test/test_surface_beam.cpp) uses prescribed draws,
specimen rotation, a trapped-history limit and a separate equilibrium
diagnostic. The [microscopic tests](test/test_raw3d.cpp) include the
equilibrium, potential-step and projected-slope controls.

```bash
checks=$(mktemp -d)
for test in test_surface_beam test_raw3d
do
  g++ -std=c++17 -O2 -Wall -Wextra -Werror -pedantic \
    -fsanitize=undefined -fno-sanitize-recover=all -Isrc/models/surface \
    "srcOrbiter/test/$test.cpp" -o "$checks/$test" && "$checks/$test" || exit
done
/usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p 'test_*.py'
```

**23 December 2026, 00:45 CST.** Both original GOCE Table regressions
passed on four ranks. The first attempt ended on SIGTERM during iteration
463 of epoch 042. Its [partial log](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/flight/nightly-tree/run_test_GOCE-flight-epoch-042/epoch-042/amps.log)
is retained. A fresh run directory used the same flight executable
(SHA-256 `5ca2b8a6d07c1d02f831b2d425de0ba16a2e654fecc1329cc3d73d0550e7a0ef`)
with `srcOrbiter/test/goce_nightly_integration.py` and `--cpus 4-7`.
Epoch 042 reported `Cd = 3.341895` with statistical standard deviation
`0.01254371`. Both its difference file and the one for the four
wall/epoch selections were empty. These checks establish regression
compatibility with the existing references.
[Nightly results](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/flight-retry/nightly-results.json)
· [Beam figures, tables, result metadata, run plan and input deck](../test_output/srcOrbiter/goce-experimental-walls-9Sw5nwct/beam-comparisons.zip).

### Numerical qualification, laboratory paper section and observation preparation

The three workstreams started concurrently on 23 December 2026 at
02:35 CST at commit `9492906`. The prior integration index was
regenerated byte for byte from its original five receipts, with all ten
technical checks passing. The corrected build and later beam-branch
nightly receipts have different source identities. Each remains linked
to its own source revision.

| Workstream | Scope |
| --- | --- |
| Numerical qualification | Extend the corrected-inflow precision study to the three GOCE states with only short windows. Repeat the four historical V4 mixed-gas slab misses with independent seeds and their original force oracles and sample schedules. |
| Laboratory paper section | Reaudit the 3D-RAW and diffuse–CLL native beam results against the archived references. Prepare methods, results, figures and captions that state the tested scope and physical limits. |
| Observation preparation | Review the exact GOCE acceleration product and acquisition-mode metadata for supported corrections and uncertainty. Keep 30 October at the metadata-only stage while checking the prerequisites. |

[Reproduced integration index](../test_output/srcOrbiter/goce-workstreams-20261223-KMal3kNt/phase3-baseline.json).

The first three longer runs started at epochs 013, 038 and 050. Each
uses six physical cores, the archived corrected-flux Mersenne Twister
N500 executable, 2,574 moves before sampling and 3,000 pooled late
moves. The campaign allocates eight independent rank-seed blocks at
each state. The exact executable also produced the earlier five-state
short-window results. This numerical comparison uses those archived
settings. It supplies neither an independent replicate at earlier
epochs nor a corrected-inflow replay from commit `9492906`.
[Frozen numerical plan](../test_output/srcOrbiter/goce-phase4a-long-n500-20261223/burn-in-plan.json).
The remaining 21 selections are queued behind the three first-wave
native result audits. The continuation owns a single lock and stops if
any first-wave result fails the audit.
[Continuation launcher](../test_output/srcOrbiter/goce-phase4a-long-n500-20261223/launch-remaining.sh).

The mixed V4 follow-up uses eight fresh one-rank runs for each of the
four missed states. The original V4 test scored atomic oxygen and the
seven-species total against independent slab forces. The same four-SE
Cartesian and 1.96-SE drag criteria apply to each new run. The report
also gives pointwise Student-t intervals for the seed-average drag
residual at the four selected states. This follow-up leaves the original
verdicts in the evidence base. It relies on the same archived executable,
flow, mesh, wall coefficients and sample windows, with only the seed
changed in each input deck.
[Repeat driver](test/goce_v4_replicates.py)
· [Frozen 32-run matrix](../test_output/srcOrbiter/goce-workstreams-20261223-KMal3kNt/slab-v4/plan.json)
· [Driver at launch](../test_output/srcOrbiter/goce-workstreams-20261223-KMal3kNt/slab-v4/launch-source/goce_v4_replicates.py).

The laboratory stream reproduced all 238 original oxygen numerical
checks and the CSV, JSON and PNG files byte for byte. The independent
analytic check of the silica sampler passed 21 marginal and eight joint
velocity probability comparisons on one million native impacts. The
largest discrepancy was 1.987 sampling standard errors. These checks
verify the velocity probabilities of the specified sampler. The silica
equilibrium failure and the
differences from the published 3D-RAW energy accommodation remain.
The manuscript section also reaudits 64 nitrogen controls and documents
the four unsupported signed Nocilla fits.
[Manuscript section, tables and captions](GOCE_LABORATORY_PAPER.md)
· [Silica probability results](../test_output/srcOrbiter/goce-lab-paper-20261223-osx3sHrQ/velocity-probabilities-final/results.json).

The observation metadata replay verified all 104 source granules and
reproduced the earlier daily counts and timing exceptions. The revised
reader captured processing lineage for all 50 EGG granules before
reading their record metadata. Their header mode is `EGG Science`
throughout the audit. The October operations report describes
acquisition mode after 21 October. The header alone cannot establish
the instrument's operating mode or the CCD calibration at a specific
epoch. The audit covered headers, timestamps and flags. The 30 October
candidate has zero qualified epochs pending documented calibration and
correction records.
[Metadata and dependencies](../test_output/srcOrbiter/goce-observations-4c-ePVG5ANa/metadata/metadata.json)
· [Input provenance](../test_output/srcOrbiter/goce-observations-4c-ePVG5ANa/metadata/manifest.json)
· [Exact source identifiers and archive requests](GOCE_OBSERVATIONS.md#descent-processing-provenance-and-archive-requests).

The [Orbiter Python suite](../test_output/srcOrbiter/goce-workstreams-20261223-KMal3kNt/python-final.log)
passed all 98 tests with the revised metadata reader and numerical
driver. The independent V4 plan readback matched each of the 32 decks
to its archived specimen input after substituting the seed. The silica
CDF and joint probability report reproduced its JSON and CSV byte for
byte in a second analysis directory.

**23 December 2026, 02:57 CST.** The first three GOCE runs completed
and all three passed the native audit. The initial audit recorded errors
for 013 and 038 because the earlier two-state driver hard-coded
11,000 m/s for the characteristic speed. The sealed predecessor decks
specify 10,800 m/s at 013 and 038 and 11,000 m/s at 050. The driver now
checks the predecessor deck hash and reads its explicit speed before
comparing the native output. Re-audit used the already completed
trajectories and preserved the initial error receipts. The first
supervisor stopped as designed. The restarted supervisor accepted the
three audited native outputs and started the second seed at every
state. Each state needs all eight independent seeds for its precision
statistics. At this checkpoint four of 32 slab repeats passed and the
other repeats are running or queued.
[First-wave native re-audit](../test_output/srcOrbiter/goce-phase4a-long-n500-20261223/first-wave-recovered/status.json)
· [Archived 038 audit error](../test_output/srcOrbiter/goce-phase4a-long-n500-20261223/two-orbits-038/N500-rep1/first-audit-error.json).

**23 December 2026, 11:39 CST.** Both numerical campaigns finished.
All 24 GOCE runs passed the native output audit. The complete report
uses eight independent seeds per state and 3,000 pooled late moves
per seed. A fresh audit regenerated its four CSVs and status JSON
byte for byte.

| GOCE epoch | Mean deceleration (µm/s²) | Single-run SD (%) | Ensemble SE (%) | Pointwise 95% half-width (%) |
| --- | ---: | ---: | ---: | ---: |
| 013 | 11.36292 | 0.254 | 0.090 | 0.212 |
| 038 | 11.22171 | 0.361 | 0.127 | 0.301 |
| 050 | 8.66316 | 0.220 | 0.078 | 0.184 |

All three ensemble standard errors meet 0.2%. Only 050 meets the
0.2% pointwise 95% half-width, and none meets the single-run scatter
target. At 038 the pooled empirical seed variance is 2.39 times
the native independent-hit variance and fails the scatter screen
(nominal two-sided p = 0.0388). Sixteen of 18 paired window screens
passed. The 013 second late-window deceleration and the 038 first
late-window hit rate exceeded two paired standard errors. The 013
pointwise Student-t interval includes zero. The 038 hit-rate interval
excludes zero. Production numerical qualification remains open.
[Complete GOCE disposition](../test_output/srcOrbiter/goce-phase4a-long-n500-20261223/remaining-MOd2KPfv/complete-audit/status.json)
· [Precision](../test_output/srcOrbiter/goce-phase4a-long-n500-20261223/remaining-MOd2KPfv/complete-audit/cell-statistics.csv)
· [Window contrasts](../test_output/srcOrbiter/goce-phase4a-long-n500-20261223/remaining-MOd2KPfv/complete-audit/window-contrasts.csv).

All 32 mixed-gas slab repeats exited normally. Under the original
criteria, 27 passed and five failed. The failures were confined to
the pointwise drag criterion. All Cartesian checks passed. The
three misses for CLL at normal incidence include two positive
total-drag residuals and one negative atomic-oxygen residual.
The other two misses occur at DRIA 45° and CLL 75°. All eight
pointwise seed-mean drag intervals across the four states and two
quantities contain zero. The widths still leave nonzero biases
compatible with these results. The original V4 failures remain
recorded.
[Slab repeat report](../test_output/srcOrbiter/goce-workstreams-20261223-KMal3kNt/slab-v4/report.json).

The laboratory manuscript section and GOCE archive requests are
available above. The 30 October eligibility gate remains skipped
with zero qualified epochs. No AMPS or MPI processes were active at
this checkpoint.

### Publication preparation, Round 1

**23 December 2026, 11:54 CST.** Three concurrent workstreams started
from `6ac1bb53154f3e0f03f36db6e18504cc51fa3baf`. Round 1 addresses the
following questions before selecting a numerical configuration for
the six-wall comparison.

| Stream | Question | Evidence to retain |
| --- | --- | --- |
| A | How much could startup affect the five fixed states, and how reliable are the precision estimates? | Reopen both eight-seed N500 campaigns. Separate slow first arrivals from repeated impacts, examine paired shifts and seed variance, and measure the cost of longer runs. |
| B | Which finite-temperature slab differences can startup or sampling explain? | Reconstruct time-dependent V2 forces and check mixed-gas V4 counts and impulses against independent expectations. Retain all historical verdicts. |
| C | Can AMPS and SPARTA ingest the same GOCE spacecraft surface? | Test the 300-triangle flight BDF, export the identical geometry and verify both native readers. The TU Delft table remains a separate comparison. |

The [extended startup pilot](../test_output/srcOrbiter/goce-round1a-startup-pilot-20261223-6ac1bb5/burn-in-plan.json)
uses the earlier corrected normal-flux Mersenne Twister executable and
one new six-rank trajectory at each of 013 and 038, pinned to cores
0–5 and 6–11 respectively. Two additional 1,000-move windows extend
each trajectory through move 7,574. The pilot measures cost and tests
the longer sampling schedule. It cannot establish repeatability at
either state. This round does not use the candidate 30 October
accelerations or change the production precision criteria.

**Timing diagnostic chosen after the five-state analysis.** Investigate
first arrivals and repeated hits separately. A deterministic estimate
bounds the missing direct flux using the three simultaneous displacement
limits of a backward ray in the source box. For a separate check of
delayed returns, replay the first archived N500 trajectory at 038, where
the mean hit rate shifted between windows. Record the injection move,
impact move, first or later impact, species and native momentum transfer
in a private build. Require unchanged particle layout, byte-identical
force histories and closure of counts and forces against the original
outputs. Compare delays to the 1,574 and 2,574 prior moves of the two
windows. The finite observation time censors long flights. A same-seed
replay diagnoses sampled histories only.

**Readback and restart, 12:18 CST.** The three local MPI launch
sessions ended with status 143 on the first attempts, with no
completed native run records. Both longer pilots had finished the
first additional window. Preserved those attempts and restarted from
empty with the same executable, decks and rank seeds. The timing
replay already reproduces the first seven outputs byte for byte.
Incomplete trajectories add no independent seeds.

* **A**. [Eight-seed estimates and power calculations](GOCE_STARTUP_AND_SCATTER.md)
  preserve the two flagged matched-window and two flagged variance
  screens. [First-arrival bounds and repeated-impact method](GOCE_IMPACT_DELAYS.md)
  exclude direct ballistic startup as a systematic explanation for
  the observed sizes of the two matched-window differences under the
  archived inflow and DRIA assumptions.
* **B**. [Slab analysis and figures](GOCE_SLAB_DISCREPANCIES.md)
  cover 98 previously linked runs and 1,552 window rows after checking
  1,173 file digests. Modeling the empty-box start changes the early
  V2 RMS from 1.680 to 1.048 native standard errors on the original
  grid and 2.903 to 1.128 on repeats. Count fluctuations dominate
  predicted variance in the nine mixed-gas V4 drag misses. All four
  original misses occurred at oxygen speed ratio 5. That concentration
  remains open because the follow-up repeated only those four states.
  A balanced independent speed comparison needs a predefined contrast.
  The original V2 and V4 criteria and verdicts are unchanged. Rendered
  the EPS files and fixed missing negative tick signs in the slab EPS
  by embedding outlines. The regenerated CSVs and PNG match the
  earlier calculation.
* **C**. [Common geometry](GOCE_COMMON_GEOMETRY.md) passed the exact
  triangle and native-reader checks. AMPS and SPARTA preserve all 300
  ordered triangles in the original metre frame. The linked initialized
  outward normals agree to 1.11 × 10⁻¹⁶ per component and the SPARTA
  exterior volume to 4.80 × 10⁻¹² m³. No repairs were needed. A common
  force calculation remains pending. The separate TU Delft coefficient
  comparison remains skipped.

The [Orbiter Python suite](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/python-suite-final.log)
passed 128 tests after correcting the timing reader's handling of a
one-slot initial window. This is offline test evidence. The archived
GOCE wall parameters and the candidate production configuration
remain unqualified for independent flight validation.

**Round 1 completed, 23 December 2026, 12:34 CST.** Both six-rank
[extended pilots](../test_output/srcOrbiter/goce-round1a-startup-pilot-20261223-6ac1bb5/verified-report/pilot.json)
completed all 7,574 moves and passed the native audit. For each pilot
all 11 previously completed force records and all 11 component records
reproduced byte for byte. Comparing the two new 1,000-move windows
with the preceding three of equal length gives the following results.

| Epoch | W1–W3 mean deceleration (µm/s²) | W4–W5 mean deceleration (µm/s²) | Change | Wall seconds including audit |
| --- | ---: | ---: | ---: | ---: |
| 013 | 11.342107 | 11.356515 | +0.127% | 1,045.1 |
| 038 | 11.219677 | 11.181523 | −0.340% | 945.5 |

One new realization per state tests the schedule and estimates runtime.
It cannot establish the population shift or qualify the production
window. In particular the two intervals are disjoint samples in a
single trajectory at each state.

The [six-rank timing replay](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/impact-clock-replay/report/result.json)
completed in 700.5 s. The two histories and final force record match
the original N500 realization at 038 byte for byte. All 70 species and
window counts agree. Of 1,495,536 sampled impacts, only six had delays
in the range affecting W1−W0. All were returns and none involved
helium. The estimated startup contribution was +0.0008634 hits/move,
compared with +0.698 hits/move observed on this trajectory and
+0.290375 averaged over the original eight seeds. A single replay
leaves the population of rare returns unresolved.
[Delay figure](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/impact-clock-replay/report/impact-delays.png)
· [Analysis and reproduction](GOCE_IMPACT_DELAYS.md).

**Reproduce all Round 1 tables and plots.** Use a fresh output path
from the AMPS root. The [driver](tool/goce_publication_round1.py)
uses the local December 23 archives, archived executable and source
trees, the existing Python helpers in `studies/spacecraft_drag/flight`
and the pinned source STL in `/data/vtenishe/goce/raw/aerodynamics-geometry`.
The large native records and study helpers are local dependencies
outside the tracked AMPS sources. The command only reopens solver
outputs. The three linked reports above list the native run commands.

```bash
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcOrbiter/tool/goce_publication_round1.py test_output/srcOrbiter/goce-round1-regeneration
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p 'test*.py' -v
```

The [integrated manifest](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/regenerated/manifest.json)
contains 49 verified file digests. All 24 CSVs and three 300 dpi PNGs
reproduced byte for byte. Ghostscript rendered the EPS partners and
slab PDF. The maximum normal component error in the Python 3.8
[readback](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/regenerated/geometry/native.json)
was 2.22 × 10⁻¹⁶. The Python 3.11 check gave 1.11 × 10⁻¹⁶. Both
pass the unchanged 10⁻¹² limit using identical native file hashes.
[Integrated test log](../test_output/srcOrbiter/goce-publication-round1-mZFHOOae/python-suite-integrated.log)
records 128 tests passing.

**Remaining decisions.** Prespecify the fresh-seed test of the flagged
GOCE windows and variances, the balanced slab speed comparison and
the common-geometry force benchmark with matched flow and wall inputs.
The 64-run power scenario is a proposal. No confirmatory cohort,
six-wall production campaign or independent flight score was launched.

### Publication preparation, Round 2

**23 December 2026, 12:50 CST.** The three concurrent workstreams
started from `75c7fa247267e033244bde0abf4bb1f5ee601c16`. The scope is
numerical verification on fixed GOCE states and controlled benchmarks.
The candidate October 30 flight residuals remain outside this round.

| Stream | Registered comparison to implement | Initial execution allocation |
| --- | --- | --- |
| [A](GOCE_PUBLICATION_ROUND2A.md) | Independent confirmation of the two earlier mean shifts and two pooled variance flags. Use the Round 1 planning scenario of 28 trajectories at 013, 24 at 038 and 12 at 025. Exclude pilot and historical trajectories. | Two concurrent six-rank AMPS jobs on cores 0–5 and 6–11 |
| [B](GOCE_PUBLICATION_ROUND2_SLAB.md) | Compare oxygen speed ratio 5 with ratios 2 and 10 across DRIA and CLL at four angles, with eight new trajectories per cell. Separate the location and dispersion contrasts. Retain pointwise failures as completed scientific outcomes. | Three one-rank AMPS jobs on cores 12–14 |
| [C](GOCE_COMMON_FORCE.md) | Compare signed Cartesian forces and drag on the common 300-triangle spacecraft under the verified pure O CLL slab-control gas and wall conditions. Retain repeated impacts. Use eight fresh trajectories per solver. | Three single-process jobs on cores 15–17 |

This design assigns 592 numeric seed identifiers to 272 trajectories.
Before launch, a cross-check found none of the proposed identifiers
in the 56 earlier GOCE JSON plan files checked through three levels
under the local `test_output/srcOrbiter/goce-*` directories. Distinct
seed identifiers establish disjoint allocations. They do not test RNG
quality. The C geometry-only smoke run used the matched half-span
box, with 94 cut cells and zero cells with unmarked corners. Both
SPARTA exterior volume calculations agreed with box volume minus the
Round 1 mesh volume within 4.41 × 10⁻¹² m³. This check does not
compare spacecraft forces.

**Launch evidence, 13:01 CST.** All three launchers started before
12:58 CST. They run in separate sessions on the same host. The
[launch inventory](../test_output/srcOrbiter/goce-publication-r2-20261223/launch.json)
verified the three plan digests, exact cohort membership, all 592 seed
IDs and 616 input file hashes. This includes a deck, conditions and epoch
ledger per A job, a deck and BDF per B job and all C solver inputs.
The 64 A decks differ from their archived templates only in seed and
stop request. The 192 B decks differ only in seed. Within each C solver
the eight input decks differ only in seed.

| Stream | Frozen execution plan and SHA-256 | Launch evidence |
| --- | --- | --- |
| A | [64 trajectories](../test_output/srcOrbiter/goce-publication-r2a-20261223/plan.json) `47cc2ef223c33b501dab60ad45453071efa9bd3786922f75ea62c430c37fccac` | [Supervisors](../test_output/srcOrbiter/goce-publication-r2a-20261223/supervisors/) and [native launch checks](../test_output/srcOrbiter/goce-publication-r2a-20261223/launch-readback.json). The optional third worker remains off because its assigned cores overlap B and C. |
| B | [192 slab trials](../test_output/srcOrbiter/goce-publication-r2b-20261223/plan.json) `c1e11e6c14f4ac1646c9cb77019c6328f87dead9b15690a8f50eae69fe7643e2` | [Native workers](../test_output/srcOrbiter/goce-publication-r2b-20261223/workers/) and [reporting process](../test_output/srcOrbiter/goce-publication-r2b-20261223/finalizer/). |
| C | [16 spacecraft trials](../test_output/srcOrbiter/goce-publication-r2c-20261223/plan.json) `fe61e4fe58d923e937aa11209ba96480b478c2dd3c8e883b0d177e1e448cd5f8` | [Solver log](../test_output/srcOrbiter/goce-publication-r2c-20261223/supervisor.log) and [first SPARTA receipt](../test_output/srcOrbiter/goce-publication-r2c-20261223/sparta-01/receipt.json). |

A native AMPS time step of 4.809761 × 10⁻⁶ s and particle weight of
8.513768 × 10¹⁰ molecules per model particle agree with the C controls
at printed precision. The first SPARTA trajectory completed its three
scored windows. These execution checks leave the force comparison
pending until both solvers have eight complete audited trajectories.

The B renderer's registered `layout` argument is incompatible with
Matplotlib 3.1.2 on this host. The [report-only process](test/goce_publication_r2b_finalize.py)
requires an exact single replacement with `constrained_layout=True`,
then uses the same registered analysis. It waits for the native
worker exit and cannot launch AMPS. The original worker may log an
error at figure generation after the native jobs finish. Check
`final-report.json` in the B directory for the compatible report
and keep the original exit record. No trajectory is discarded or
repeated for this plotting issue.

From the AMPS root, the [progress reader](tool/goce_publication_round2.py)
inspects the current receipts without computing outcome statistics.

```bash
/usr/bin/python3 -B srcOrbiter/tool/goce_publication_round2.py
/usr/bin/python3 -B srcOrbiter/tool/goce_publication_round2.py --json --check-inputs
```

Started indicates that a native log exists without a terminal receipt.
Compare iterations and log ages over time to check for interruptions.
Finished means an audited A run, a B native verdict of either sign or
a C solver exit of zero. The full checks in each stream remain
necessary before interpretation. Reports are intended under
`complete-report/` in A, the location indexed by `final-report.json`
in B and `report/` in C. No partial cohort supplies a scientific result.

**Integration check, 13:03:48 CST.** Two trajectories finished, eight
were advancing and 262 were queued, with no execution errors. A had
two active trajectories, B and C had three each. The first B trajectory
passed its [independent readback](../test_output/srcOrbiter/goce-publication-r2b-20261223/audit-first-native/report.json).
The [C reporting service](../test_output/srcOrbiter/goce-publication-r2c-20261223/report.log)
was waiting for the native supervisor to finish. The A supervisors
share the final audit and the B report process waits for the native
exit record. All [158 Python tests](../test_output/srcOrbiter/goce-publication-r2-20261223/orbiter-suite-final.log)
passed, including 30 tests for the new campaigns and progress reader.
Reproduce the suite from the AMPS root with

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 nice -n 12 taskset -c 29 \
  /usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p 'test*.py' -v
```

**23 December 2026, 13:46 CST. Stream C completed.** All 16 trajectories
passed the native audit. The [controlled pure O CLL comparison](GOCE_COMMON_FORCE.md)
passed the four prespecified force checks. AMPS mean drag was 44.4114 µN
and SPARTA mean drag was 44.5215 µN. AMPS minus SPARTA was −0.1100 µN
(−0.247% relative to SPARTA), with a pointwise 95% Welch interval of
−0.2917 to +0.0716 µN. The signed differences in combined standard errors
were +1.300, −0.681 and −0.629 for X, Y and Z and −1.300 for drag.
An independent recalculation from the [48 windows](../test_output/srcOrbiter/goce-publication-r2c-20261223/report/windows.csv)
averaged the three windows per seed before comparing eight seeds per solver
and reproduced the [force estimates and intervals](../test_output/srcOrbiter/goce-publication-r2c-20261223/report/contrasts.csv).
The [report](../test_output/srcOrbiter/goce-publication-r2c-20261223/report/comparison.json)
and [figure](../test_output/srcOrbiter/goce-publication-r2c-20261223/report/force-comparison.png)
cover one controlled condition. Equivalence, convergence and flight
validation remain separate questions. A and B were still running.

**23 December 2026, 20:39 CST. Stream A completed.** The
[report](../test_output/srcOrbiter/goce-publication-r2a-20261223/complete-report/report.json)
records 64 successful native audits. Recalculation from the
[sampling windows](../test_output/srcOrbiter/goce-publication-r2a-20261223/complete-report/windows.csv)
using paired Student tests and the conditional chi-square model reproduced
all four adjusted p-values. Of the four historical findings, only the low
pooled deceleration variance at 025 recurred. Its estimated variance was
0.247 times the prediction assuming independent windows (97.5% interval
0.113–0.845, adjusted p = 0.0243). Negative cross-window covariance
contributed to the reduced scatter. The [038 variance](../test_output/srcOrbiter/goce-publication-r2a-20261223/complete-report/scatter.csv)
and the [two primary mean shifts](../test_output/srcOrbiter/goce-publication-r2a-20261223/complete-report/means.csv)
remain unresolved. A separate [pointwise check](../test_output/srcOrbiter/goce-publication-r2a-20261223/complete-report/legacy_matched.csv)
flagged W1 minus W0 deceleration at 013 (−0.0268 µm/s²). The registered
primary comparison at 013 used W2 minus W0. Keep these findings separate.

**24 December 2026, 01:10 CST. Stream B completed.** All 272 Round 2
trajectories finished. The 192 mixed-gas slab runs yielded 182 passes
and 10 failures under the original per-run checks, with zero solver
errors. DRIA had four failures in 96 runs and CLL had six in 96. The
[speed summary](../test_output/srcOrbiter/goce-publication-r2b-20261223/finalizer/20261223T185952496170Z/audit/speed-summary.csv)
records 2, 3 and 5 failures in 64 runs each at oxygen speed ratios 2, 5
and 10, respectively. All 192 runs contributed to the registered tests.

The [final analysis](../test_output/srcOrbiter/goce-publication-r2b-20261223/finalizer/20261223T185952496170Z/audit/report.json)
found no significant shift in signed residuals at speed ratio 5 relative
to the average of ratios 2 and 10 (Holm-adjusted p = 0.80930) and no
evidence of excess dispersion there (adjusted p = 0.84223). These tests
leave the proposed speed effect unresolved. They do not establish
equivalence across speeds or remove the individual failures.

The [exit record](../test_output/srcOrbiter/goce-publication-r2b-20261223/final-report.json)
preserves the original Matplotlib error after the solver jobs finished.
The reporting process changed only the layout keyword and wrote the
[figure](../test_output/srcOrbiter/goce-publication-r2b-20261223/finalizer/20261223T185952496170Z/audit/v4-speed-contrast.png)
and tables. All 192 result hashes and five output hashes matched the
report, and the worker log agreed with every recorded verdict.

### Publication preparation, Round 3

**24 December 2026, 12:04 CST.** Started three concurrent workstreams
from `a0034b622722f39660dea53c66b19b259c7da0bf` after verifying all 272
Round 2 receipts and 616 registered input hashes. The Round 2 results
motivate the following numerical follow-up.

| Stream | Work started | Evidence required |
| --- | --- | --- |
| A | Reassess GOCE sampling uncertainty at the three fixed states. | Use independent trajectory means, quantify covariance between disjoint windows and compare the resulting precision with the native hit-based estimate. Identify which historical cohorts have matching conditions and independent seeds. |
| B | Diagnose the ten mixed-gas slab misses in the complete balanced cohort. | Audit every verdict and compare observed variation with the independent count and impulse predictions. Keep these post hoc diagnostics separate from the prespecified speed-ratio tests. |
| C | Extend the matched AMPS–SPARTA spacecraft force comparison. | Check feasibility of refining only the time step at identical particle weight, grid, physical exposure and gas and wall inputs. Require a registered protocol and native readback before interpreting any new force contrast. Use a second documented control if the time step cannot be isolated. |

This work uses the archived simulation states and verification controls.
The existing acceptance criteria remain in force. Independent flight
validation still requires a qualified arc and documented reductions.

**Initial readback.** Stream A is verifying that the historical and
Round 2 decks share the same physical and numerical settings and have
disjoint rank seeds. Stream B reopened all 192 native attempts and
reproduced 182 passes and 10 failures with zero audit errors.
[Stream B readback](../test_output/srcOrbiter/goce-publication-r3b-20261224/r2-readback/report.json).

Stream C selected the documented pure-oxygen CLL control with speed
ratio 10 after finding that halving the time step in the archived AMPS
build would also halve the particle weight at fixed reference
injections per move. The native output schedule would also prevent
matching the coarse run's physical burn-in and sampling windows
through a deck change alone. The original pure-oxygen AMPS slab at
ratio 10 and 45° passed its analytical force check. Its gas velocity is
twice the Round 2 vector in the same signed axes, with identical gas
and wall temperatures, mass, density and CLL coefficients. Stream C
will qualify the SPARTA slab at those conditions before comparing
forces on the common 300-triangle spacecraft.
[Pure-oxygen reference report](../test_output/srcOrbiter/goce-v4-pure-o-round2-20261222/report.json).

**Archive analyses.** Stream A reopened and reproduced all 744
Round 2 native sampling windows. Its comparison includes 64 fresh
Round 2 and 24 earlier matched trajectories, with 528 distinct rank
seeds. Relative to the native independent-hit variance, the estimated
W1–W3 pooled variance at 025 was 0.247 in Round 2 and 0.212 in the
earlier cohort. The covariance contribution was negative in both
cohorts at 025 and changed sign at 038. Use seed means to estimate
precision for these states. A fixed correction across states lacks
support from these results.
[Stream A summary](../test_output/srcOrbiter/goce-publication-r3a-20261224/results/summary.json).

Stream B reproduced the registered speed contrasts and three tables
from the complete native data. The new exploratory analysis found
that all ten original misses were drag checks and that all ten count
residuals had the same sign as the drag residuals. Count variation can
explain the direction of these excursions. The saved impact records
do not locate the source of the count deviations in the injection
process. Keep the recorded failures and the original inference.
[Stream B diagnostics](../test_output/srcOrbiter/goce-publication-r3b-20261224/final/report.json).

The [Stream C plan](../test_output/srcOrbiter/goce-publication-r3c-20261224/plan.json)
registers four SPARTA slab trials and eight spacecraft trajectories
per solver. Independently calculated the common nominal particle
weight as 1.5299657347 × 10¹¹ molecules per model particle from the
Maxwellian inward flux on all six faces. It agrees with the plan.
The 20 planned seeds are distinct, with no overlaps in the 21 earlier
top-level GOCE plan files checked. The spacecraft ensemble requires the
new slab result to pass both numerical comparisons.

**24 December 2026, 12:08 CST.** All four SPARTA slab trials completed
with zero execution errors. The signed cross-code slab differences
passed the four numerical checks against the archived AMPS result.
SPARTA's mean drag was 243.6893 µN and the analytical value was
243.4971 µN. The 0.0789% drag excess was 25.01 combined standard errors
and the X force difference was −22.27. Both exceeded the prespecified
limits. The [slab qualification](../test_output/srcOrbiter/goce-publication-r3c-20261224/slab-comparison.json)
failed, so all 16 spacecraft runs remain held. The four SPARTA
trajectory means gave a drag standard error of 0.00768 µN. The
small estimated error and the difference require a separate diagnosis.

**24 December 2026, 12:11 CST.** The separate 16-run SPARTA slab
[diagnosis](../test_output/srcOrbiter/goce-publication-r3c-speed-diagnosis-20261224/diagnosis.json)
completed. It used four fresh nominal runs and four per control
for the half time step, larger box at fixed cell width, and cyclic
axis permutation. The fresh nominal drag differed from the analytical
value by +0.0062%, with a standard error of 0.160 µN. The pointwise
95% drag intervals for all four groups included the analytical value.
The exploratory results show the sensitivity of the original
four-seed standard error and leave the source of the discrepancy
unresolved. The original FAIL and the spacecraft hold still apply.
Reproduction commands are recorded in the
[speed benchmark protocol](GOCE_COMMON_FORCE_SPEED.md).

The [integration suite](../test_output/srcOrbiter/goce-publication-r3-integration-20261224-piKz7F/python-suite-final.log)
passed all 166 Orbiter Python tests.

**24 December 2026, 12:57 CST. Stream C failure diagnosis.** At AMPS
`a0034b622722f39660dea53c66b19b259c7da0bf` the speed-ratio-five
[slab](GOCE_SPARTA_CONTROL.md) and [spacecraft](GOCE_COMMON_FORCE.md)
AMPS–SPARTA drag differences were 1.341 and 1.300 combined SE in
magnitude. The new speed-ratio-ten slab difference also passed at
0.657 combined SE. The registered failure was between SPARTA and the
panel integral. All four runs had high counts, accounting for 87.75%
of the original drag excess. The count and per-hit impulse terms
had a sample correlation of −0.967. Their cancellation made the SE
estimate unusually small. A separate 128-run exploration and a fixed
512-run repeat found smaller positive drag differences. The repeat
gave +0.01225% with a pointwise 95% interval of +0.00671 to +0.05295 µN
for the dimensional difference.

Replayed the four original and 512 repeat cases with velocity tallies.
All 516 force-block files matched byte for byte. The native 512-run
incoming contribution after accounting for counts was +0.01298 µN.
The conditional CLL recoil residual was +0.00183 µN with a 95% interval
including zero. In 512 additional diagnostic runs changing only the
inlet random stream, the incoming contribution fell to +0.00227 µN.
The between-stream difference in this component excludes zero. The
total drag contrast remains unresolved at 95%. The next isolation
test should vary emitter seed initialization and draw ordering
separately in the pinned SPARTA build. No production solver,
acceptance limit or reference was changed. The original **FAIL**
and the hold on all 16 spacecraft trajectories remain in effect.

[Methods, launch commands and numerical checks](GOCE_COMMON_FORCE_SPEED.md#why-the-four-seed-control-failed)
· [Seed results](../test_output/srcOrbiter/goce-s10-seed-repeat-20261224/analysis/spread.json)
· [Inlet and recoil figure](../test_output/srcOrbiter/goce-s10-inlet-control-20261224/analysis/inlet-diagnosis.pdf)
· [Attribution](../test_output/srcOrbiter/goce-s10-inlet-control-20261224/analysis/attribution.json)
· [169 passing Python tests](../test_output/srcOrbiter/goce-s10-slab-replay-20261224/suite-final.log).
The two JSON analyses and PNG figure reproduced byte for byte.

### S=10 parallel inlet and force investigations, 24 December 2026

**13:05 CST.** Started the [fixed AMPS campaign](../test_output/srcOrbiter/goce-s10-amps-20261224/plan.json)
under user service `goce-s10-amps-20261224`. Plan SHA-256
`914d20d988c87870b2f839990d6824f5625900d26a0dc0fb0889159e6b81c44d`.
At checkout `a0034b622722f39660dea53c66b19b259c7da0bf` the driver
reuses the same archived pure-O executable from
`079617526077489cacb81b1ac7ac6034b56f854c`, GCC 9.4.0, Open MPI 4.0.3,
one rank and one thread per trajectory. AMPS uses the force-free
cut-surface mover, normal-flux inlet, Mersenne Twister, no gas collisions
and the native CLL kernel. Only run.seed and run.iterations change from
`cll-s10-a45-o-pure`. Every trajectory discards the six startup windows
through move 1,574 and averages 17 subsequent windows of 1,000 moves.

The target is the signed gas-on-body drag in newtons along the inflow,
relative to the full Maxwellian integral at 45° on the closed slab.
AMPS uses Poisson particle births and SPARTA uses stochastic rounding.
Matching estimated precision therefore calls for different particle
counts. The model predicts 51.87222 hits per AMPS move and an ensemble
SE of 0.01152 µN over 512 seeds, comparable to the measured 0.01177 µN
for the 512 unmodified SPARTA runs. The [analysis](test/goce_s10_amps_report.py)
checks the original inputs, native momentum, energy, force and count
ledgers for every window. It computes pointwise Student intervals over
trajectory means and Welch intervals between codes after all 512
trajectories complete. No spacecraft runs are released by this diagnostic.

**13:08 CST.** In parallel the [AMPS inlet test](test/goce_s10_amps_inlet.py)
linked the frozen sampling and RNG objects. For 128 independent streams
and 268,435,456 injected velocities, all 12 pointwise 95% intervals for
first and second moment residuals contained zero. The analytical
conditional drag residuals were +0.00273 µN for consecutive calls and
+0.00061 µN with three additional uniform draws per call. These
[isolated results](../test_output/srcOrbiter/goce-s10-amps-inlet-20261224/report.json)
exclude the actual mover, random wall draws and injection counts.
The [SPARTA emitter study](test/goce_s10_emitter.py) was launched on
a separate set of CPU lanes with 512 common seed identifiers crossed
with two initialization methods and four draw schedules.

**13:22 CST.** All [4,096 SPARTA inlet runs](GOCE_S10_EMITTER.md)
completed. The 54 comparisons retained both identifiers for one
shared generator state and used 511 groups. The independent
[seed audit](../test_output/srcOrbiter/goce-s10-seed-identity-20261224/audit.json)
found 1,159 distinct initial states in 1,160 decks. The shared state
involves only the new inlet experiment. The 648 earlier nominal
trajectories, including the original four and the 512 used for
comparison with AMPS, have distinct initial states.

Changing the scalar seed source gave no detectable velocity change
at fixed draw order in the 12 comparisons after Holm adjustment.
Exchanging the angle and radius draws shifted the mean tangential
components by 0.22–0.28 m/s. Counts, proposal totals and normal
velocity means remained exactly equal in every pair. Reversing
the order of the rejection test draw and proposal also changed
tangential means. These effects occur before any wall interaction.

At 13:19 CST a [controlled generator comparison](test/goce_s10_rng_control.py)
started with the original reset integers, discrete uniform grid and
100 discarded draws, using the same 512 decks and four schedules.
The [plan](../test_output/srcOrbiter/goce-s10-rng-control-20261224/plan.json)
sets 42 comparisons and preserves the shared-state grouping. All
four inlet-only replays reproduced the transported inlet ledgers.
The first 54 AMPS trajectories passed the independent window checks.
The [182 Python tests](../test_output/srcOrbiter/goce-s10-rng-control-20261224/checks/suite.log)
passed. The AMPS drag estimate requires the full roster.

**13:27 CST.** Completed the [generator control](GOCE_S10_EMITTER.md#results-of-the-controlled-generator-change)
with 2,048 additional SPARTA inlet runs and 3,527,082,973 X-high
insertions. At the same reset integers, uniform grid, 100-draw warmup
and original ordering, the native minus alternate mean velocity was
(−0.08007, −0.11404, −0.06760) m/s. All three differences remain
significant after Holm adjustment. All 12 alternate-generator
intervals against theory include zero. The effect of exchanging the
tangent draws differs by generator by +0.2723 m/s in Y and +0.2410 m/s
in Z. These differences occur at injection and identify sensitivity
to how the SPARTA one-pass emitter uses the native random sequence.
The evidence does not single out a specific recurrence lag or
demonstrate a problem with the CLL scattering equation.

The [independent arithmetic check](../test_output/srcOrbiter/goce-s10-rng-control-20261224/checks/arithmetic.log)
reproduced all 42 means, standard errors and decisions. The shared
state changed no decisions. A second read of the archives reproduced
the [results](../test_output/srcOrbiter/goce-s10-rng-control-20261224/analysis/report.json)
and [plot](../test_output/srcOrbiter/goce-s10-rng-control-20261224/analysis/inlet-engines.png)
byte for byte. The comparison is diagnostic. The earlier registered
gate and production solvers are unchanged.

**14:52 CST. Both parallel diagnostics are complete.** The 512 AMPS
trajectories finished at 14:50:43 CST with 451,500,651 scored
surface hits. All 11,776 output windows passed the native ledger
audit. Independent reconstruction recovered all 1,024 AMPS and
SPARTA trajectory forces and counts. Repeating the reader produced
identical JSON, CSV and PNG files. The archived AMPS executable,
surface and CLL parameters remain unchanged.

| S=10 oxygen slab at 45° | Mean drag (µN) | Difference from theory (%) | Difference from theory (µN), pointwise 95% interval |
|---|---:|---:|---:|
| Panel integral | 243.497132 | — | — |
| AMPS, 512 runs | 243.498660 | +0.00063 | +0.00153 [−0.02180, +0.02485] |
| Native SPARTA, 512 runs | 243.526964 | +0.01225 | +0.02983 [+0.00671, +0.05295] |

The AMPS drag and Cartesian force residual intervals include zero.
AMPS minus SPARTA drag is −0.02830 [−0.06110, +0.00450] µN.
The secondary Z difference excludes zero at pointwise 95%.
An exploratory comparison of the impulse terms after removing
count variation gives −0.01590 [−0.02138, −0.01042] µN.
This is consistent with the SPARTA inlet effect seen before wall
contact. The full magnitude of the total drag difference remains
uncertain. The projected-area raster discrepancy of +0.19055%
does not enter the momentum-based force calculation.

The registered four-seed SPARTA control remains **FAIL**. All
16 S=10 spacecraft cases remain held. The results apply to this
specific collisionless slab and provide no flight validation.

[Methods and results](GOCE_COMMON_FORCE_SPEED.md#completed-high-statistics-comparison-24-december-2026)
· [AMPS inlet check](GOCE_S10_AMPS_INLET.md)
· [SPARTA inlet check](GOCE_S10_EMITTER.md)
· [Force figure](../test_output/srcOrbiter/goce-s10-amps-20261224/analysis/force-differences.png)
· [Comparison JSON](../test_output/srcOrbiter/goce-s10-amps-20261224/analysis/comparison.json)
· [Independent readback](../test_output/srcOrbiter/goce-s10-amps-20261224/checks/readback-final.log).

### Round 3 Stream C repeat with the alternate SPARTA inlet

**24 December 2026, 21:13 CST.** Froze a [separate Stream C attempt](GOCE_COMMON_FORCE_SPEED.md#second-attempt-with-the-tested-sparta-inlet-generator)
at AMPS `34139f5`. The plan has SHA-256
`44776bba4dc33da93440e217a9a8b03eaca49840f6ae3f584d92c6eb873bd32d`.
The private serial SPARTA build uses the previously tested
`mt19937_64` inlet generator. It reproduced the original-order
alternate-generator transport fixture's force history byte for byte.
An independent deck check reproduced all 528 qualification and
spacecraft inputs from the original setup by changing only the seeds.
The 512-run slab qualification compares against the panel integral
and the archived high-statistics AMPS ensemble. The 16 spacecraft
runs follow the new gate. The original registered slab is still
recorded as FAIL.

**21:16 CST.** The alternate-inlet SPARTA slab qualification
passed all eight checks after auditing 512 distinct effective
seeds and 101,150,756 scored hits. The mean drag was
243.491465 µN. Its difference from the independent integral was
−0.005666 µN [−0.027772, +0.016439] at pointwise 95%. SPARTA
minus the independent AMPS ensemble was −0.007194 µN
[−0.039291, +0.024902]. All 16 new spacecraft runs launched.
The [182 Orbiter Python tests](../test_output/srcOrbiter/goce-publication-r3c-mt-20261224/checks/python-suite.log)
pass.

**21:26 CST. Stream C complete through the new qualified attempt.**
All eight AMPS and eight alternate-inlet SPARTA spacecraft runs
finished, and all four force checks passed. Mean drag was
155.02266 µN in AMPS and 155.19384 µN in SPARTA. AMPS minus SPARTA
was −0.17119 µN, or −0.1103% of the SPARTA mean, with a pointwise
95% Welch interval of [−0.71973, +0.37736] µN. All Cartesian force
contrast intervals also include zero. Independent reconstruction
reproduced all 48 scored windows, 1,953,281 surface hits and all
four force contrasts. The original separate four-run attempt
retains its recorded FAIL. Round 3 now has completed results for
all three streams.

[Results and reproduction](GOCE_COMMON_FORCE_SPEED.md#spacecraft-comparison-result)
· [Comparison figure](../test_output/srcOrbiter/goce-publication-r3c-mt-20261224/report/force-comparison.png)
· [Force and coefficient contrasts](../test_output/srcOrbiter/goce-publication-r3c-mt-20261224/report/contrasts.csv).

### Publication preparation, Round 4

**24 December 2026, 21:45 CST.** Round 4 uses the schedule supplied
by the study owner. The 50 two-orbit epochs and six prescribed wall
settings are the 300-case matrix. The approved development configuration
uses normal-flux boundary injection, MT random streams, the N500 particle
reference, six MPI ranks, 2,574 burn moves and 3,000 scored moves. This
exposure follows the previous corrected fixed-state study. Production
qualification is open pending an independent bound on startup drift.

| Stream | Executing scope |
| --- | --- |
| A | Seal and execute the corrected 300-case development matrix. Check modern startup evidence and exactly replay the first Round 2 epoch 025 seed through a complete later reference. |
| B | Execute physical sensitivities with controlled, documented conditions. Re-evaluate density and composition using the corrected seven-species cohort and the existing orbital mixtures. Complete the supplemental matched time-step sensitivity on the GOCE spacecraft with both codes. |
| C | Prepare exact-epoch observation reduction and comparison on the two-orbit development grid. Audit October 30 metadata, provenance and availability separately. |

The [numerical readback](GOCE_PUBLICATION_ROUND4A.md) reproduced 744
native windows from the earlier 64 independent trajectories. The
three-state cohort lacks a complete late reference at every state.
The 025 engineering replay started on six cores at 21:40 CST.
That single earlier seed checks reproducibility, later exposure and
cost. Its longer history supplies no independent replicate.

The Round 4 time-step sensitivity holds the physical burn at
0.012380324935648845 s and each scored window at
0.0048097610472606234 s. It compares the qualified Round 3 coarse
ensembles with eight fresh fine runs per solver. The [SPARTA plan](../test_output/srcOrbiter/goce-publication-r4c-sparta-half-20261224/plan.json)
uses the same qualified MT inlet executable, grid and fnum. All eight
SPARTA fine jobs completed and passed native audit. The [AMPS plan](../test_output/srcOrbiter/goce-publication-r4c-amps-half-20261224/plan.json)
uses a private relink that sets the injection target to 250 and sets
sample windows at the same physical ends after halving the time step.
The no-op relink was byte-identical to the archive. The eight AMPS
startup audits verified the same realized mesh and particle weight.
Force contrasts require both complete fine cohorts.

The [flight-readiness result](GOCE_PUBLICATION_ROUND4_OBSERVATIONS.md)
verified all 104 core archives and the 86,400 candidate CCD clocks.
ESA lists six DFACS files and two EGG status packet products spanning
the candidate day. The accessible records do not resolve the dated
pair calibration, axis-specific quality mask, signed GRF corrections
or joint uncertainty. Independent October 30 scoring is **SKIPPED**
with zero qualified epochs. The [development replay](../test_output/srcOrbiter/goce-publication-r4c-development-20261224/reduction/manifest.json)
recomputed the two-orbit raw CCD projections from the archived
source products. The new [comparison pipeline](tool/goce_round4_comparison.py)
reproduced all 12 historical windowed summary rows for the six laws
and two pairs, using the exact fixed grid. It will accept the complete
audited 300-case outputs when available.

**21:50 CST.** The [approved 300-case campaign](../test_output/srcOrbiter/goce-publication-r4a-300-20261224/plan.json)
started on the existing corrected-inflow MT N500 build. The sealed
plan SHA-256 is
`f2bf7e66012939a20a451ed2fdf0ea6db4ee509f62ca9de3d60058b0c8b81d14`.
The linked parser checked all 300 selections and the 1,800 distinct
rank seeds from 2016400000 through 2016401799. Separate linked receipts
verify all six resolved wall models at 025. The first selection
is 001/DRIA on a temporary six-rank lane that shares two of four
physical cores. Normal scheduling uses three nonoverlapping six-core
lanes as the pilot and half-step workloads finish. The estimated
full-throughput runtime from comparable archives is 18–20 hours.

The [development finalizer](tool/goce_round4_finalize.py) is waiting
for the complete native audit. It verifies case and output hashes,
exports the 300 force rows, and writes the development comparison
under `development-final/comparison/`. The status record is
[here](../test_output/srcOrbiter/goce-publication-r4a-300-20261224/development-final/status.json).
No partial cohort is used for model ranking or comparison figures.

The [corrected density and composition study](GOCE_PUBLICATION_ROUND4B.md)
passed readback on all 64 reference trajectories. At 013, 025 and
038 the fixed-density composition-only deceleration ranges span
1.84%, 2.05% and 1.75% of the respective reference. With composition
held fixed, density changes deceleration by −24.49% to +57.87%,
−0.88% to +107.23%, and −22.62% to +61.77%. Uniform density scaling
cancels from the effective drag area in this collisionless fixed-wall
model. These are modeled-atmosphere sensitivities with no flight
parameter calibration.

**22:02 CST.** Started a [direct gas-temperature control](../test_output/srcOrbiter/goce-publication-r4b-f2-temperature-20261224/plan.json)
on the corrected reference state 013. It substitutes the archived
025 gas temperature, 1,028.3333 K, for 932.4411 K. The deck keeps
number densities, flow, shape and DRIA wall fixed. It reuses the
archived nominal case's rank seed identifiers. This change alters
the N500 flux-based statistical weight as well as the physical
distribution. Readback records both. One realization provides
a direct mechanism check.

The [CPU handoff](../test_output/srcOrbiter/goce-publication-r4a-300-20261224/handoff-status.json)
will start the three distinct physical campaign groups as the
overlapping pilot and transition launches exit. The one
low-priority temperature control uses sibling hardware threads
of some of these cores. Its timing and the transition worker's
timing are excluded from the campaign throughput estimate. The
first campaign case has passed 2,574 burn moves and is collecting
its first scored window. Independently verified all 300 sealed mass,
epoch and GRF direction inputs against the archived conditions.

**22:06 CST.** The [matched time-step experiment](GOCE_TIME_STEP_REFINEMENT.md#results)
completed and passed all 12 registered force checks. AMPS drag
changed by −0.01518 µN [−0.60134, +0.57097] and SPARTA drag
changed by −0.23959 µN [−0.61172, +0.13254] at the half step.
The fine AMPS-minus-SPARTA difference was +0.05322 µN
[−0.38670, +0.49315], or +0.0343% of the fine SPARTA mean.
Intervals are pointwise 95%. Independent readback reproduced all
32 trajectory means, 96 contributing windows, force contrasts
and hit totals. All 201 Orbiter Python tests passed.

The first dedicated six-core worker for the 300-case campaign
started on cores 0–5 after the eight AMPS half-step cases released
their lane. The initial 001/DRIA case continues on the transition
lane. The 025 engineering replay reproduced all ten native force
and component records through the original W3 endpoint before
starting the extended sampling windows.

**22:11 CST.** The extended 025 replay passed its audit at move
8,574. The ten-record force and component prefix matched the
archived trajectory byte for byte. The W1–W3 and W4–W6 means
were 8.610453 and 8.618088 µm/s², a difference of +0.007635
µm/s² (+0.0887%). The two intervals contained 829,405 and
828,504 model impacts. The replay took 1,824.62 s while other
round jobs were active. It adds a later sample for one previously
used seed. The numerical qualification of a production window
remains open.

The first 300-case receipt, 001/DRIA, passed with 827,340
scored impacts. Independent GRF readback reproduced its projection
from the three native window means and the sealed epoch mass and
flight direction. All three dedicated six-core groups started
after the preceding native jobs released their cores. The
campaign and automatic development comparison continue under
the existing sealed plans.

**23:26 CST.** The 300-case campaign has 19 audited cases,
three active and 278 queued, with zero recorded run errors.
All six wall laws are audited through epoch 003. The development
comparison finalizer is waiting for the full grid. The first
17 completed jobs on dedicated lanes averaged 761 s per case.
Throughput at this early rate would leave roughly 20 hours.

The corrected gas-temperature mechanism test finished at 22:28 CST
and passed its native audit. The documented 932.4411 to 1,028.3333 K
perturbation raised W1–W3 mean deceleration from 11.38806 to
11.54487 µm/s² (+1.377%) for the single matched realization. Its
report and paired-window CSV reproduced byte for byte.
[Temperature result](GOCE_PUBLICATION_ROUND4B.md#completed-temperature-result).

**25 December 2026, 13:20 CST.** The 300-case campaign has 188
audited cases, three active and 109 queued, with zero recorded
run errors. All six wall laws are audited through epoch 031.
All three workers are advancing on epoch 032. The recent mean
case time across the three lanes is approximately 1,015 s.
At that rate the remaining 112 cases take about 10.5 hours,
putting completion near midnight CST. The development comparison
finalizer is active and waiting for the full grid. The independent
October 30 comparison has zero eligible epochs.

**25 December 2026, 13:54 CST.** The 300-case campaign has 193
audited cases, three active and 104 queued. No run errors are
recorded. All six wall laws passed their native audits through
epoch 032. The three active workers are advancing on epoch 033.
The recent mean case time is approximately 1,085 s per lane.
At that rate the remaining work takes about 10.75 hours, putting
completion near 00:40 CST on 26 December. The automatic development
comparison is waiting for the completed grid.

**25 December 2026, 21:54 CST.** All 300 GOCE cases passed their
native audits with zero run errors. The [force table](../test_output/srcOrbiter/goce-publication-r4a-300-20261224/development-final/audited-model-forces.csv)
contains all 50 epochs for each of the six wall laws. The finalizer
produced 600 epoch comparisons and 12 summary rows against the two
raw CCD accelerometer pairs. Readback verified the four comparison
output hashes. The [figure with relative residuals](../test_output/srcOrbiter/goce-publication-r4a-300-20261224/development-final/comparison/development-comparison.pdf)
and [summary table](../test_output/srcOrbiter/goce-publication-r4a-300-20261224/development-final/comparison/development-summary.csv)
cover the October 28–29 development arc. Production sampling-window
qualification remains open. Independent October 30 scoring remains
SKIPPED with zero eligible epochs.

## 26 December 2026 — Round 5 GOCE numerical audit, mechanisms and manuscript

**01:21 CST.** The three streams used analysis checkout
`8eb29ac20101ee57abd47bb876aa2a664a1d0a7d` with working changes.
The [journal project](../spacecraft_drag/README.md) contains the
[manuscript](../spacecraft_drag/main.tex), [review PDF](../spacecraft_drag/main.pdf),
[figures](../spacecraft_drag/figures/), [tables](../spacecraft_drag/tables/)
and [reduced evidence hashes](../spacecraft_drag/inputs.json). The author
supplied Valeriy Tenishev, MSFC, Research Astrophysicist. No AIAA grade or
funding statement was supplied. The new project preserves the original
`spacecraft_drag.zip` and uses its journal class and bibliography style.
This work changed no AMPS production solver code.

### Independent numerical audit

The [independent reader](tool/goce_publication_round5a.py) reconstructed
the 300 Round 4 trajectories from species momentum records. It checked
3,000 file digests, 1,800 distinct rank seeds, a common mesh and 900 scored
windows containing 244,249,419 model impacts. All 600 diagnostic residuals
and 12 summaries were reproduced. The greatest discrepancies in exported
mean force and deceleration were 8.33 × 10⁻¹⁷ N and 7.82 × 10⁻¹⁴ µm/s².
These numbers measure arithmetic reproducibility. The [audit report](GOCE_PUBLICATION_ROUND5A.md)
records the independent checks, native inputs and replay commands.

The [late-window pilot](tool/goce_publication_round5a_pilot.py) used the
archived normal-flux executable, MT generator, N500, six MPI ranks and one
OpenMP thread per rank. The six new DRIA trajectories ran in three
low-priority groups. A concurrent second start was rejected by all three
worker locks before launching duplicate simulations. All six native records
passed the pilot audit. Mean deceleration for moves 5,575–8,574 exceeded
that for moves 2,575–5,574 in all six runs. The mean increases at 013, 025
and 038 were 0.01433, 0.01035 and 0.03486 µm/s². Two starts per state
provide one variance degree of freedom each. The startup-bias tolerance
remains open pending review of the error budget. The 0.2% statistical
precision goal remains separate. Production-window qualification is open.

| Receipt | SHA-256 |
|---|---|
| Archived AMPS executable | `12ca82934945d2f2a37c17ece90d2cc41383f6d630b0594cdd213689cbeafdde` |
| 300-case plan | `f2bf7e66012939a20a451ed2fdf0ea6db4ee509f62ca9de3d60058b0c8b81d14` |
| Six-start plan | `8d568b15c25b257f6b162cbddab4be2e94d144e3adae22d1abd3f5bf5c5b1c62` |
| Manuscript input manifest | `d0689267c5e155d664b62c5aa43128cf41bd8b018401896ba0e9e858720c028d` |

### Aerodynamic mechanisms and verification

The [force decomposition](tool/goce_publication_round5b.py) and
[mechanism report](GOCE_PUBLICATION_ROUND5B.md) compare six 400 K
scattering laws at 50 matched states from 28 October 2013 at 21:02:20.192835
through 29 October at 00:00 UTC. At energy accommodation 0.76, changing
from CLL to folded cosine reflection preserved the conditional outgoing
speed distribution and raised the time-weighted mean deceleration by
19.56%. The tangential contribution to effective drag area rose 0.875 m²
and the normal contribution fell 0.233 m². Changing folded eccentricity
from 0 to 0.5 lowered mean deceleration 3.06%. Each law has one realization
per state. The controls have prescribed parameters and uniform surfaces.

The [benchmark report](GOCE_PUBLICATION_ROUND5_VERIFICATION.md) retains
182 passing and 10 failing pointwise slab checks. For the pure-O spacecraft
control with the modified SPARTA inlet, fine-step AMPS minus SPARTA drag
was +0.05322 µN with pointwise 95% interval [−0.38670, +0.49315] µN.
The original inlet discrepancy remains documented. The nitrogen forces
and experimental 3D-RAW and diffuse–CLL oxygen comparisons are included.
The raw GOCE Level 1b pair projections share components and retain
calibration and non-drag terms. Their mean difference was 0.5190 µm/s².
They support diagnostic comparison only. Independent 30 October flight
scoring remains **SKIPPED**, with zero candidate epochs inspected.

### Journal project and tests

The [reproduction script](../spacecraft_drag/reproduce.py) checks the
reduced inputs, recomputes the plotted quantities, generates five table
definitions, renders ten figures in EPS, vector PDF and 600 dpi PNG
(3,900 pixels wide), checks the EPS files with Ghostscript, and typesets
the paper for the AIAA Journal of Spacecraft and Rockets. The default
rebuild uses the packaged evidence. The optional `--refresh` reads the
original local archives. The ZIP includes the four plotting modules
needed to rebuild independently of AMPS. Commands from the repository root
were as follows.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /usr/bin/python3 -B -m unittest discover -s srcOrbiter/test -p 'test_*.py'
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B spacecraft_drag/test_reproduce.py
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B spacecraft_drag/reproduce.py --bundle
```

All 210 Orbiter Python tests and seven portable manuscript checks passed.
The review draft has 25 pages and 19 references. It has not been submitted.

**01:22 CST.** The [portable ZIP](../spacecraft_drag_round5.zip)
has SHA-256 `067e94e1f39ba69af1674ce9b28191d646e9a4edc7851376f842ca483d363b2b`.
All 82 members passed CRC verification. The class and bibliography style
match the original template byte for byte. In a fresh extraction outside
the checkout, all seven portable tests passed. Running
`OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B reproduce.py` reproduced
all 30 figure files and five LaTeX tables byte for byte. The only change
in the rebuilt manuscript PDF was the document identifier.

## 27 December 2026 — GOCE Figure 8 evening peaks

Analysis checkout `38882732fee4254b085a7c82a843e4af57616557`.
The [investigation and replay instructions](GOCE_FIGURE8.md) cover the
[data reduction](tool/goce_figure8_peaks.py), [plotting](tool/plot_goce_figure8_peaks.py)
and [diagnostic figure](../studies/spacecraft_drag/figure8/results/figure8-diagnosis.pdf).
The GOCE data manifest at `/data/vtenishe/goce/manifest.json` includes
the added 19 October ESA density product, NASA OMNI and NOAA GOES-15 records.

The 21,320 one-second records cover the two manuscript orbits and two
preceding revolutions. Both large misses on 28 October 2013 occur near
1.4°S, 215.24 km and 19:36 local mean solar time, 22.23° apart in
longitude. All 50 NRLMSIS 2.1 states reproduced within 9 × 10⁻¹¹ relative.
The two raw projections agreed with the archived reduction within
3.35 × 10⁻⁷ µm/s² at the 49 grid times bracketed by native samples.
The final midnight endpoint was outside this check. Reprojecting the
forces from all six laws confirmed that the modeled pressure decrease
dominates the small evening increase in effective drag area.

The evening pattern predates the 20:57 UTC flare. Geomagnetic indices
were quiet. Earlier ESA density estimates support a recurring evening
density excess, but the 28 October background remains unverified.
The raw accelerometry still requires calibration and non-drag reduction.
These are development diagnostics using archived AMPS results. No change
was made to the model, manuscript, or flight-data selection.

## 27 December 2026, 22:31 CST — GOCE GPS, forces and storm response

Checkout `38882732fee4254b085a7c82a843e4af57616557`.
[Analysis, numerical method and replay](GOCE_STORMS.md) ·
[GPS](GOCE_GPS.md) · [Forces](GOCE_FORCES.md) ·
[Flight records](GOCE_STORM_RECORDS.md) ·
[Nine figures](../studies/spacecraft_drag/storm/results/goce-comparisons.pdf).

- The reduced-dynamic GPS orbit reproduces the alternating Figure 8
  peaks. The 10,080 new DRIA estimates averaged over 28 six-minute bins
  fall below GPS by 17.0% and 19.8% at dusk, versus 1.9% and 2.1% in the
  next morning bins. The first dusk maximum lacks continuous kinematic
  support. A 180 s window at the second gives 22.59 µm/s² kinematic GPS,
  21.88 and 22.30 for EGG and 16.34 for the model. Gravity and
  nongravitational forces are treated separately. The arc was quiet.
- The 17 March storm raised ESA density 38.1% and reported thrust 42.1%
  from the first to last six hours. GFZ provided orientation for all
  1,440 states on 16–17 March. The nominal March control showed a mean
  −3.57% change from nominal to measured attitude. On 9 October the two
  21 mN plateaus coincide with negative shifts at both heads and density
  enhancements of 45.6% and 49.6% over the 8 October matched passes.
  October remains a nominal-attitude sensitivity pending the ESA files.
- Independent NRLMSIS and density-scaled calculations used the production
  DRIA kernel in a direct surface integral. The 50-state solver replay
  differed from archived AMPS by 0.226% RMS. All six storm comparison
  tables and the matched-load table reproduced byte for byte. Both GPS
  checks and six force-budget tests passed. The audit verified 67,372
  distinct assigned or reserved seeds including the free-decay controls.
  Raw sensor calibration, other force corrections and shared inputs
  prevent an independent aerodynamic validation. No manuscript changes.
- At 22:32 CST both nominal March checks passed the existing native
  force audit. The six-rank N500 loads were 4.97184 and 6.03855 mN.
  The initial surface differences were +0.865% and +0.743%. Twenty new
  batches per case gave +0.279% and +0.108%. An early interrupted launch
  is excluded. The scaled run completed before its wrapper failed after
  an in-flight script edit. Post-run checks were rerun separately.
  [Full execution record](GOCE_STORMS.md#volumetric-checks-at-10-utc-on-17-march)
  and [review archive](../studies/spacecraft_drag/goce-storm-investigation.zip).

## 28 December 2026, 00:40 CST — GOCE storm figure for three orbits

Base AMPS revision `38882732fee4254b085a7c82a843e4af57616557`. The
[figure](../spacecraft_drag/figures/goce-storm-orbits.pdf),
[EPS](../spacecraft_drag/figures/goce-storm-orbits.eps),
[600 dpi PNG](../spacecraft_drag/figures/goce-storm-orbits.png),
[caption](../spacecraft_drag/goce-storm-orbits.tex),
[JSR page proof](../studies/spacecraft_drag/storm-figure/journal-preview.pdf),
[six-wall table](../studies/spacecraft_drag/storm-figure/summary.csv) and
[reproduction package](../studies/spacecraft_drag/goce-storm-orbits.zip)
are separate from the original Figure 8. Include the new plate with
`\input{goce-storm-orbits}` in the review draft. The existing manuscript
and production solvers remain unchanged.

### Flight interpretation

Use the three consecutive revolutions bounded by the first catalogue
sample south of the equator on descending passages on 9 October 2013 at
07:39:50, 09:09:00, 10:38:00 and 12:07:10 UTC. The last boundary is
exclusive. The inset repeats 09:48–10:02 on the same scales. All 1,604
native 10 s ESA samples passed both quality flags. The plot also uses
2,005 reported thrust magnitudes at 8 s, 8,020 raw X samples per head at
2 s and 268 one-minute AE records. No resampling or baseline adjustment
was applied to the traces. The heat maps use nearest reported thrust
within 3.641 s, including the preceding 07:39:47.639 tag for the first
epoch. The maps show 100 × (modeled drag / reported thrust − 1) in
percent. Positive values mean a larger calculated retarding load.

* ESA mass density peaked at 1.76150 × 10⁻¹⁰ kg/m³ at 09:54:10 UTC,
  2.69° N, 144.59° E and 226.08 km. NRLMSIS 2.1 gave 1.12023 × 10⁻¹⁰
  kg/m³ for the seven gases. Divide ESA mass density by the simultaneous
  modeled mean mass per particle to obtain 5.356 × 10¹⁵ m⁻³, compared with
  3.406 × 10¹⁵ m⁻³ modeled. This +57.2% difference is exactly the mass
  density ratio expressed as a number-density excess. ESA supplies no
  independent count or composition in this file.
* The yellow band spans the first and last 21 mN command tags,
  09:52:03.640–09:58:19.640. Both head signals have local minima at
  09:54:14.180, −1.266 and −1.047 µm/s². The larger short excursion at
  11:48:42 is retained. The telemetry checks support UTC but do not
  establish a precise physical lag. The two channels include sensor
  offsets and the effect of active drag compensation.
* The [geometry-matched 8 October pass](GOCE_FORCES.md#two-intervals-at-the-command-ceiling-on-9-october-2013)
  was at 10:06:30–10:12:30 UTC. Over 37 aligned density tags, median ESA
  density increased 49.6% and median NRLMSIS density increased 19.1%.
  AE ranged from 115 to 129 nT in the earlier pass and 505 to 593 nT in
  the event, using the minutes containing those tags. This contrasts two
  similar passes during different activity levels. Winds, longitude,
  orbital position and local structure remain potential contributors.
  The orbit-wide AE maximum occurred earlier at 08:04 UTC.
* At the peak, the six predicted decelerations span 11.65–14.20 µm/s²
  with NRLMSIS and 18.32–22.33 µm/s² after density scaling. The nearest
  reported thrust divided by mass was 20.95 µm/s². None of the unscaled
  calculations exceeded 21 mN in the 37 event samples. Scaled DRIA and
  folded e = 0 each exceeded it in 36 cases and folded e = 0.5 in 19.
  Diffuse, Maxwell and CLL remained below it. These are estimates based
  on the nominal orientation, with no correction for wind or pointing.
  They cannot identify a best flight wall or validate an atmosphere.

[Flight sources and physical limitations](GOCE_STORMS.md#9-october-with-nominal-attitude)
and [telemetry channels and timing](GOCE_STORM_RECORDS.md) apply here.
The [ESA density retrieval](https://ftp.spacecenter.dk/pub/Ioana/papers/s113_5door.pdf)
uses accelerometry and propulsion information. Reported thrust divided
by mass measures compensation. A calibrated drag measurement still needs
flight attitude, vector thrust, calibrated common-mode acceleration and
other applied forces. The nominal X axis follows inertial velocity. The
preceding weekly mass of 1002.762 kg sets all acceleration scales.
Substituting the following 1002.464 kg raises them by 0.030% and leaves
the thrust ratios unchanged. No mass interpolation was used.

### Model and checks

The [driver](tool/goce_storm_walls.py) checks the archived deck, source,
mesh, track and N500 library SHA-256 values. It generates a separate
translation unit from the unchanged [surface estimator](tool/goce_storm_rays.cpp).
Only the [production scattering callback](tool/goce_storm_walls.h) and
its selection change. Use all six settings from the Figure 8 deck at
400 K for N₂, O₂, O, He, H, Ar and N. These are DRIA with 0.82 energy
accommodation, diffuse, Maxwell with 0.76 diffuse fraction, CLL with
normal energy accommodation 0.76 and tangential momentum accommodation
0.5101020514433644, and folded partial CLL with 0.76 energy accommodation
and eccentricities 0 and 0.5. No coefficients were inferred for additional
laboratory kernels.

Sixteen independent serial workers ran 9,624 stationary free-molecular
integrals with 200,000 trials each on the 300-triangle mesh. There were
1,924,800,000 trials, 1,341,148,624 first impacts and 79,407,297 further
impacts. Incident streams start at 2081000000 plus six times the zero-based
epoch index plus the zero-based wall index. Reflection adds 100000.
The largest pointwise Monte Carlo standard error was 0.253%. These were
surface integrations linked to the AMPS library. They omit the volumetric
mesh and time stepping. The six-law bands show the spread of predictions,
not confidence intervals.

1. The adapter reproduced one archived DRIA state exactly including the
   covariance and hit counts. At the original 50 October 28–29 states and
   all six settings, 500,000 trials each gave +0.025% mean difference,
   0.264% RMS and 0.825% maximum absolute difference relative to the 300
   archived volumetric AMPS runs. See [transport results](../studies/spacecraft_drag/storm-figure/transport-summary.json).
2. At fixed temperature, species fractions, velocity, attitude and wall,
   scaling every concentration by the ESA to modeled mass density ratio
   scales the collisionless force by that ratio. At all 222 plateau cases
   direct scaled-input runs with the same random streams reproduced the
   analytical scaling to 4.05 × 10⁻¹⁴ relative in X and the same counts.
   Independent scaled runs gave 0.987 RMS in combined standard-error
   units. The largest difference was −3.985 at 09:53:20 for diffuse.
   An additional independent pair with two million trials each gave
   +0.735. The original values are retained. See [follow-up](../studies/spacecraft_drag/storm-figure/scaling-check.json).
3. [Independent arithmetic checks](tool/goce_storm_walls_audit.py)
   reproduced all 19,248 contrasts, units, concentration conversions and
   nearest thrust choices. The flight track, temperature and individual
   species densities are archived in `storm/results/october09/track.csv`.
   Build and result hashes are in `storm-figure/build.json` and
   `storm-figure/diagnostics.json` under `studies/spacecraft_drag`.
4. PDF and EPS contain vector text and curves with 600 dpi color fills.
   The 3900 × 4791 PNG carries 600 dpi metadata. The EPS passed Ghostscript
   and the JSR class rendered one page with no overflow.

From the AMPS root, use the [storm input workflow](GOCE_STORMS.md)
and the archived N500 build. Preserve existing outputs before a fresh run.
The last command alone redraws from reduced files.

```bash
py=studies/spacecraft_drag/.venv/bin/python
nice -n 8 /usr/bin/python3 -B srcOrbiter/tool/goce_storm_walls.py --workers 16
nice -n 8 "$py" -B srcOrbiter/tool/goce_storm_walls_check.py
nice -n 8 "$py" -B srcOrbiter/tool/goce_storm_walls_reduce.py
nice -n 8 "$py" -B srcOrbiter/tool/goce_storm_walls_scaling.py
/usr/bin/python3 -B srcOrbiter/tool/goce_storm_walls_audit.py
/usr/bin/python3 -B srcOrbiter/tool/plot_goce_storm_walls.py
```

## 28 December 2026 — 9 October 2013 storm reconstruction

AMPS parent revision `38882732fee4254b085a7c82a843e4af57616557`.
This update supersedes the nominal-attitude storm estimates for the paper.
The earlier experiment is preserved in `studies/spacecraft_drag/storm-figure`.
[Manuscript, Sec. VIII](../spacecraft_drag/main.pdf) ·
[LaTeX](../spacecraft_drag/goce-storm-section.tex) ·
[Fig. 9 EPS](../spacecraft_drag/figures/goce-storm-orbits-uncaptioned.eps) ·
[Fig. 10 EPS](../spacecraft_drag/figures/goce-storm-reconstruction.eps) ·
[Publication ZIP](../spacecraft_drag_storm.zip).

### Flight sources and coverage

The five [ESA archives](../studies/spacecraft_drag/storm-reconstruction/esa-9oct.txt)
supplied in Downloads have persistent copies at
`/data/vtenishe/goce/raw/esa-flight-20131009`. The four EGG_NOM_1b
0202 files supply CCD common modes, GIM rotations and IAQ quaternions.
The SST_PSO_2 0201 archive supplies the IGb08 fitted state, kinematic
positions and PRM terrestrial rotations. This reprocessing has no embedded
orbit quality PDF. Source SHA-256 values and the conditional reduction are
in [flight-summary.json](../studies/spacecraft_drag/storm-reconstruction/precise/flight-summary.json).
Individual raw heads and demanded and reported thrust remain separate
telemetry streams. The density comparison retains the quality-screened ESA
DNS_ACC_2 baseline 0003 and seven-component NRLMSIS 2.1 mixture.

The half-open interval 07:39:50–12:07:10 UTC contains 1,604 model states
and 16,039 native CCD epochs. GPS leads UTC by 16 s. The single CCD/GIM
gap is at 11:22:36.548 UTC. Affected instrument windows stay blank. Of
268 six-minute centers, 262 have complete projected pair and thrust
coverage and 178 have a complete kinematic load. The storm maximum is
covered by both orbit products and both CCD projections.

### Reduction and results

[Flight reduction](tool/goce_storm_flight.py) uses the measured attitude
and the orbit velocities. Inertial flight tangent and relative gas
velocity are separate vectors. [GPS analysis](tool/goce_gps_reconstruction.py)
now accepts a source day, its frame labels and the processing interval.
It retains the original defaults for 28 October. Both GPS branches subtract
gravity from the orbit acceleration before changing the sign to positive
retardation. Gravity includes GOCO03s through degree 250, Sun, Moon and
leading solid Earth tides. The two GPS solutions share tracking data.
[Arnold et al.](https://doi.org/10.1007/s00190-023-01752-y) describe the
empirical acceleration constraints and ionospheric limitations.

The 09:54 UTC six-minute weights are proportional to
`max(0,1-(dt/180 s)^2)^2`, normalized on each native clock. The projected
reported thrust is 20.819 µm/s² using the 7 October mass of 1002.762 kg
and conditional GRF +X pointing. The next weekly mass increases the thrust
term by 0.030%. [Windowed results](../studies/spacecraft_drag/storm-reconstruction/precise/comparison.csv)
are in µm/s². Adjacent minute centers share samples.

| Source | Net retardation | Including projected thrust |
| --- | ---: | ---: |
| EGG 1–4 | 0.810 | 21.628 |
| EGG 3–6 | 0.673 | 21.492 |
| Fitted GPS | 0.451 | 21.270 |
| Kinematic GPS | 0.971 | 21.790 |

The kinematic load varies from 21.844 to 20.521 µm/s² between the
180 s and 900 s responses. At 360 s the alternate gravitational model
GGM05S through degree 150 shifts fitted GPS by −0.00206 µm/s². Changing
quadrature and rotation polynomial orders together shifts it by
0.0000004 µm/s². These checks do not bound omitted tidal effects or
orbit estimation errors. A separate [catalogue coordinate diagnostic](tool/goce_storm_reconstruct.py)
produced implausible excursions of −12.80 to +13.51 µm/s² over the arc.
That method was excluded from flight interpretation. The 28 October
position-versus-velocity check on the same PSO gave 0.031 µm/s² RMS.

[Native-clock means](../studies/spacecraft_drag/storm-reconstruction/precise/blocks.csv)
use the 376 s between limiting commands. The two EGG estimates average
21.537 and 21.535 µm/s², but differ by 0.713 µm/s² immediately before.
[Raw head and unprojected thrust arithmetic](../studies/spacecraft_drag/storm-reconstruction/event.csv)
is a separate diagnostic. Its change from the previous equal interval
is +5.473 µm/s², including +4.700 from thrust and +0.774 from the negative
change of the two-head mean. It does not calibrate a CCD channel.

**Absolute aerodynamic acceleration remains unqualified.** The assumed
direction of thrust follows the zero-cant limit of
[Doornbos et al., Eq. 6.6](https://earth.esa.int/eogateway/documents/20142/1181177/GOCE-theme-3-atbd.pdf).
The files retain both the X and Z projections for an independently
determined engine angle. Pointing, thrust calibration, sensor response,
center-of-mass transfer, Earth radiation and thermal terms remain open.
All 37 ten-second samples during the limit were in full Earth shadow.
No fitted offsets or gains were applied. The ESA retrieval shares flight
information with the reconstructed loads.

### Model and reproducibility checks

- 9,624 direct surface integrations used the previous AMPS wall callbacks,
  16 serial workers and 200,000 trials per case. Seeds start at 2091000000.
  The [summary](../studies/spacecraft_drag/storm-reconstruction/precise/summary.csv)
  separates the single maximum and whole command interval. DRIA at the
  maximum changes from 22.16 to 20.95 µm/s² with measured attitude and
  PSO velocity at the ESA density. The maximum change in gas speed is
  0.0091 m/s. The X-axis offset at the maximum is 5.224 degrees.
- The six-minute scaled model range at 09:54 UTC is 17.23–20.64 µm/s²,
  compared with 11.11–13.30 for NRLMSIS. The full scaled range is below
  the four conditional flight estimates. This comparison carries no
  formal validation score. Independent scaling at 222 event states with
  seed offset 30000 gives a normalized difference RMS of 1.019 and
  maximum absolute difference of 2.728 combined sampling errors.
- GIM and IAQ agree at all retained epochs. The earlier Figure 8 routines
  independently reproduce the flight tangent and gas velocity over 1,604
  states to 5.92e-11 in norm and 7.30e-11 m/s respectively. Both analytical
  GPS estimator tests and all nine manuscript checks pass. The EPS files
  were rendered with Ghostscript. The paper includes Table 6 and both
  storm captions in LaTeX, separate from the artwork.

The following commands start in the AMPS checkout. The full replay needs
the existing storm driver records, verified `storm-figure/storm-walls`
executable and gravity files. The first command runs mathematical checks.
The second regenerates the preliminary coordinate and raw diagnostics.
The third recomputes the flight and model records in `precise/`.
The paper uses frozen reductions in `spacecraft_drag/data/storm/` and
checks them against `inputs.json`. Review new outputs before replacing
any frozen record. The last two commands work from the extracted ZIP.

```bash
export OPENBLAS_NUM_THREADS=1
py=studies/spacecraft_drag/.venv/bin/python
"$py" -B srcOrbiter/tool/goce_gps_checks.py
"$py" -B srcOrbiter/tool/goce_storm_reconstruct.py
"$py" -B srcOrbiter/tool/goce_storm_flight.py
/usr/bin/python3 -B srcOrbiter/tool/plot_goce_storm_walls.py --reconstruction
cd spacecraft_drag
/usr/bin/python3 -B test_reproduce.py
/usr/bin/python3 -B reproduce.py --bundle
```

## 29 December 2026, 16:22 CST — Review of the author’s GOCE manuscript

The review used checkout `38882732fee4254b085a7c82a843e4af57616557` and
the supplied `~/spacecraftdrag.zip` (SHA-256
`9c207d84f80ec6dbb9a3fd06aa8c5de982c5d7f91cfde8fdd95b296df6dcf1a3`).
The separate [working copy](../spacecraftdrag_review/main.tex),
[review notes](../spacecraftdrag_review/REVIEW.md) and
[review package](../spacecraftdrag_review.zip) preserve the submitted
wording through TeX revision commands. The earlier `spacecraft_drag/`
project and its scientific data remain unchanged. The new ZIP has SHA-256
`1a1463522ef52a07bb97c7a600a5df2e1a3061d4f1df4147bcc58907c296f697`.

The two AUTHOR responses identify the source of the prescribed wall
settings in Monteiro et al. (2025), Sec. 2.2, and document the three
realized volume cell sizes. The 63,720 cells in the archived DRIA 001
mesh comprise 10,692, 21,060 and 31,968 cells in decreasing size order.
See the run generator in `studies/spacecraft_drag/flight/goce_snapshot.py`,
the 300-case mesh identity in `spacecraft_drag/data/audit.json` and the
archived volume grid under
`test_output/srcOrbiter/goce-publication-r4a-300-20261224/jobs/dria/two-orbits-001/`.
The storm estimator follows [the surface integration code](tool/goce_storm_rays.cpp).
The added decay-arc figure uses the supplied artwork without modification.

Using the archived reductions reproduced all 30 arc means, 24 residual
statistics, 24 storm predictions and 24 percent differences in Tables 5–7.
All 52 original ZIP entries remain present. Reversing the revision markup
recovered the submitted body wording. Both the 38-page tracked proof and
32-page reading proof compiled from the extracted ZIP with the commands in
REVIEW.md. Their extracted text matched the distributed proofs and all
citation and cross-reference keys resolved. No new simulation or independent
validation was performed. The reserved arc remains unexamined.

## 30 December 2026 — GOCE wall-selection nightly launch mismatch

Passion's `GOCE-wall-selection` failure is separate from the Dec. 28 and
29 core inventory failure. The Table launches `--check-all` with
`MPIRUN`, which uses eight ranks on Passion. The schema 2 input requires
four ranks, so the preflight rejects the communicator before running any
of the four force cases. The nightly summary shows the subsequent
generic preflight failure.

The archived executable reproduced the eight-rank rejection. In an
isolated generated recipe, using the dedicated four-rank launcher at
both launch sites checked four selections and 16 distinct rank seeds.
The four force cases passed the original Check. All four force outputs
were byte-identical to their frozen four-rank references. The nightly
Table still uses the general launcher. See the
[investigation](../test_output/nightly/2026-12-30/INVESTIGATION.md)
and [four-rank run](../test_output/nightly/2026-12-30/goce-wall-selection/four-rank-run.log).

### Four-rank launcher correction

On 30 December 2026, the `GOCE-wall-selection` Table entry was updated
to use `TESTMPIRUN4` in preflight and in all four case launches. Both
commands fall back to `mpirun -np 4` when the override is empty.
Generating the Passion makefile before and after the edit isolated
the change to those two commands and their comment. The Table checker
reported 208 blocks and zero problems.

The generated Rundir, Run and Check passed using the archived linked
GOCE executable and Passion's normal eight-rank default for other
tests. All four GOCE cases used four ranks. Their force records were
byte-identical to the original references, and DiffNum produced an
empty difference file. [Verification logs and recorded hashes](../test_output/nightly/2026-12-30/goce-wall-selection-table-fix/).
The live Dec. 30 run started on `8b82ec6d`, before this workspace edit.

A subsequent one-test trial used the actual Passion GNU `amps-nightly`
runner with `--only legacy --test GOCE-wall-selection --no-upload`.
The isolated trial commit `697f2c0c` added only the Table patch to the
scheduled nightly source `8b82ec6d` and used the same companion
revisions. Compile, Rundir, Run and Check all exited successfully.
The runner recorded PASS in 277.6 s. The newly built executable used
four MPI ranks in every case. All four force outputs matched their
existing references byte for byte. See the
[result record](../test_output/nightly/2026-12-30/goce-wall-selection-runner-trial/results.jsonl)
and [runner log](../test_output/nightly/2026-12-30/goce-wall-selection-runner-trial/logs/legacy/tests/GOCE-wall-selection.log).
