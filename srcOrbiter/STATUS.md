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
