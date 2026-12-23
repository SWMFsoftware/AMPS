# Finite-temperature slab verification

The Phase 3C slab campaign exercises the collisionless Orbiter production path from drifting-reservoir injection through cut-cell transport, wall reflection and force sampling. It uses the existing `plate.mail` rectangular slab from verification case V2, with identical metre coordinates and face connectivity written as NASTRAN cards. All twelve triangles participate, including the slab edges and the thermal flux incident on the rear faces.

## Prespecified test

One case is run for each combination of specular or fully diffuse reflection, oxygen speed ratio 2, 5 or 10, and incidence 0°, 45°, 75° or 85° from the first broad-face inward normal. The incident velocity lies in the plane spanned by that normal and the first triangle edge. Each species in the linked seven-species GOCE executable has a test number density of \(10^{14}\,\mathrm{m}^{-3}\). The gas and wall temperatures are 293 K and 300 K. These are controlled verification inputs. The single-gas V2 reference is evaluated for the atomic-O contribution. The mixture also supplies a total-force check, using each species' own speed ratio in the oracle. Direct single-gas reruns for interpreting V5 and V6 remain separate checks.

The executable uses normal-drift injection, the Mersenne Twister, reference injection number 500, and the regular `ForceFreeCutSurface` mover. Each case has one MPI process, one OpenMP thread, and a distinct seed chosen before launch. The four production force windows are 25, 50, 100 and 200 sample slots. The final 200-slot window is scored. The native output uses the original AMPS projection method. The analytically projected area is reported separately. Scoring \(C_D A\) from the force avoids conflating the wall-force test with the pixel approximation to the projected area.

For each outward unit normal \(\boldsymbol n\), let \(w\) be the inward velocity coordinate of a reservoir molecule. It has mean \(\mu=-\boldsymbol U\cdot\boldsymbol n\) and standard deviation \(\sigma=\sqrt{k_B T_g/m}\). The independent closed form uses

\[
J_1=\mu\Phi(\mu/\sigma)+\sigma\phi(\mu/\sigma),\qquad
J_2=(\mu^2+\sigma^2)\Phi(\mu/\sigma)+\mu\sigma\phi(\mu/\sigma),
\]

where \(J_1\) and \(J_2\) are the first and second moments integrated over \(w>0\) and \(\Phi,\phi\) are the standard normal CDF and PDF. The specular force per unit area is \(-2n_g m J_2\boldsymbol n\). The diffuse force per unit area is \(n_gm[J_1\boldsymbol U_t-(J_2+J_1\sqrt{\pi k_B T_w/(2m)})\boldsymbol n]\), with \(\boldsymbol U_t\) the tangential bulk velocity. Summing the six physical slab faces is exact for this convex collisionless geometry. An outward reflected trajectory clears the slab. The recorded Monte Carlo covariance uses the momentum of each independent hit.

The plan records all reference force vectors, deck and mesh digests, and commands before launch. For both atomic O and the mixture total, all Cartesian components must lie within four native standard errors of their respective reference. The pointwise normal 95% interval for drag must contain its reference, equivalent to the original \(C_D A\) criterion. The other species are diagnostic. Pointwise intervals can miss by chance across a grid of comparisons. Each miss remains visible and is a failed criterion under the current plan. A failed launcher, missing sample or provenance mismatch produces `ERROR`.

## Reproduction and status

Use the existing corrected-injection build receipt or an equivalent audited build. Start from the AMPS root and choose a fresh output directory.

```bash
output=test_output/srcOrbiter/goce-v2-slab-replay
receipt=test_output/srcOrbiter/goce-convergence-normal-mt-builds-20261221/build-N500.json
/usr/bin/python3 -B srcOrbiter/test/goce_drifting_slab.py plan "$output" "$receipt"
/usr/bin/python3 -B srcOrbiter/test/goce_drifting_slab.py run "$output" --jobs 3
```

The 22 December 2026 campaign uses [the frozen input and oracle manifest](../test_output/srcOrbiter/goce-v2-slab-20261222-mpi/plan.json). All 168 analytical species-force vectors agree with a numerical velocity quadrature to a maximum relative vector difference of \(1.03\times10^{-15}\). The earlier output suffix without `-mpi` holds the launcher errors from unavailable local Open MPI sockets. The resubmission at `-mpi` preserves identical physical and statistical inputs.

The first launch requested 375 iterations. AMPS exits at the first output whose zero-based move index strictly exceeds the request, so the jobs continued to an extra 400-slot window. The original test scores the prespecified 200 slots from the saved history. The launcher used during that campaign remains archived as `driver-original.py`. For new runs, the revised request of 373 stops at the 200-slot output. The following command audits completed native cases and leaves the original process logs, windows and result files intact.

```bash
/usr/bin/python3 -B srcOrbiter/test/goce_drifting_slab.py readout \
  test_output/srcOrbiter/goce-v2-slab-20261222-mpi
```

## Startup diagnostic

At the first completed 200-slot native window for specular reflection at \(S_O=2\) and normal incidence, total drag was 1.982% below the oracle (4.796 standard errors). Atomic-O drag was 3.108% below (3.302 standard errors). Diffuse reflection at the same incidence also missed the total-drag interval. The corresponding specular 45° window met both its prescribed atomic-O and total-force criteria. These early checks use stored windows. Final process status is evaluated separately.

The growth in force through the early windows suggests that finite transit time could contribute to the low-speed discrepancy. The same 8,000 m/s characteristic speed fixes the time step across the grid. The [longer diagnostic](../test_output/srcOrbiter/goce-v2-slab-startup-20261222/plan.json) tests this explanation at one fixed normal-incidence specular state with a separate seed. It derives a conservative maximum trajectory length of 5.12956 m from the farthest slab vertex and domain corner, and a conservative lower time step of \(1.20091\times10^{-5}\) s from the native minimum cell diagonal. After 1,574 moves, molecules faster than 271.37 m/s could have reached every face from the boundary. To bound the missing slower contribution, integrate the specular normal-momentum factor over the inbound portion of that velocity ball, bounding its density by the largest value of the analytic drifting Gaussian inside the ball. The resulting bound is 0.0050% of total reference drag and 0.0109% for the atomic-O contribution. The diagnostic adds a 1,000-slot sample after this burn-in. The component and drag acceptance limits remain the same.

```bash
original=test_output/srcOrbiter/goce-v2-slab-20261222-mpi
diagnostic=test_output/srcOrbiter/goce-v2-slab-startup-replay
/usr/bin/python3 -B srcOrbiter/test/goce_slab_startup.py "$original" "$diagnostic"
/usr/bin/python3 -B srcOrbiter/test/goce_drifting_slab.py run "$diagnostic"
```

The remaining slab and geometric work includes independent single-species reproductions, CLL and DRIA slab cases (V4), matched speed-ratio species tests (V5), direct mixture superposition tests (V6), and the V-groove with independently traced trajectories (V7). The GOCE spacecraft comparison uses a separate reference dataset and has separate matching requirements.

## Round 1 follow-up of the six misses

The [original 24-case readout](../test_output/srcOrbiter/goce-v2-slab-20261222-mpi/result-audited.json) recorded 18 passes and six misses. The later 1,000-slot specular startup diagnostic passed. It changed burn-in, force averaging exposure and random seed together. Its one trial cannot resolve which of them accounts for the difference. The new matrix freezes the same six hypotheses and repeats each state with three fresh seeds. It uses the same geometry, wall and flow, executable, particle reference count, time step, one MPI rank per trial, and native force criteria. The two reference quantities remain the atomic-O force and the seven-species sum.

| Window read from native history | Output index, zero based | Sample slots, one based | Burn-in moves |
|---|---:|---:|---:|
| Original 200 slots | 3 | 176–375 | 174 |
| Earlier 1,000 slots | 6 | 1576–2575 | 1574 |
| First late 1,000 slots | 7 | 2576–3575 | 2574 |
| Second late 1,000 slots | 8 | 3576–4575 | 3574 |

Replicates compare later and earlier force estimates within each seed, then use seed-to-seed scatter of the paired differences. The contrast against the original 200 slots changes both time and exposure. The earlier and late 1,000-slot contrasts vary time at equal exposure. Pooling the two equal late windows gives a 2,000-slot estimate, and the report gives its between-seed precision alongside the precision of each component window. The sample sizes remain small. Each native window is also reported against the unchanged pointwise 95% drag and four-standard-error Cartesian criteria. The analyses preserve flight regimes and use no observations or flight residuals.

For each state, the plan uses the saved native AMR grid and supplies the same conservative incident-deficit bound as the startup test. The diffuse version integrates \(|v_n|(|v|+\langle v_{n,\mathrm{out}}\rangle)\) over the velocity ball using the wall's flux-weighted mean normal recoil. At 2,574 completed moves the largest bound across the matrix is 0.01035% of the atomic-O drag. The 1,574-move reference can still contain a startup contribution under this bound, which is precisely what the equal-exposure comparison checks.

An exact early-versus-late comparison at 200 slots would require a read-only observer in an isolated AMPS diagnostic build. The observer would read existing momentum, squared-momentum and hit accumulators before `PIC::TimeStep` at the relevant endpoints. Differences of snapshots within a single native window would recover the chosen 200-slot segment. The normal 1,000-slot output cadence keeps the same sampling buffer swaps and potential rebalancing events. A matched replay would require byte-identical native force histories and particle budgets to the baseline to verify that the observer preserves the simulation path. The current replay uses the audited binary and its unchanged cadence.

```bash
original=test_output/srcOrbiter/goce-v2-slab-20261222-mpi
output=test_output/srcOrbiter/goce-v2-slab-round1-replay
/usr/bin/python3 -B srcOrbiter/test/goce_slab_exposure.py plan "$original" "$output" --cpus 12 13 14 15
/usr/bin/python3 -B srcOrbiter/test/goce_slab_exposure.py run "$output"
/usr/bin/python3 -B srcOrbiter/test/goce_slab_exposure.py report "$output"
```

The [22 December run plan](../test_output/srcOrbiter/goce-v2-slab-round1-20261222/plan.json) records the transit bounds, native window indices, oracle vectors, command lines and input digests. Four ranks were observed executing independently on cores 12–15 as recorded in `placement.json`. AMPS echoed the planned request of 4,573 iterations for each of the first four jobs. The launcher verifies the sequence of native sample indices after each run. The readout reports `RECORDED` for an audited job and records each sampled window's individual scientific result.

## Round 2 DRIA and CLL force and species tests

The V4 slab matrix has 24 combinations. It extends the V2 oxygen speed ratios 2, 5 and 10 and incidence angles 0°, 45°, 75° and 85° to DRIA convention A and CLL. DRIA uses energy parameter 0.82. CLL uses normal energy accommodation 0.76 and tangential momentum accommodation \(1-\sqrt{1-0.76}\). The gas, wall, geometry, corrected normal-flux N500 build and one MPI rank per case are unchanged. A separate seed identifies each state. The original four-standard-error Cartesian criterion and pointwise 95% interval on drag are applied to the atomic-O and total forces.

The independent panel calculation combines the exact incident Gaussian half moments with quadrature of the conditional reflected normal momentum. For DRIA the per-impact temperature is

\[
T_r(\boldsymbol v)=(1-\alpha)\,m|\boldsymbol v|^2/(3k_B)+\alpha T_w.
\]

The outgoing flux Maxwellian gives mean normal velocity \(\sqrt{\pi k_B T_r/(2m)}\). The oracle integrates it over the drifting Gaussian on the incoming normal half-line and over both Cartesian tangential thermal coordinates, with independent Gauss–Legendre and Gauss–Hermite rules. The mean wall energy emitted at each hit is \(2k_B T_r\). At thermal equilibrium this yields a 6% increase in mean energy for \(\alpha=0.82\) under convention A. The force test is conditional on this empirical law. For CLL the oracle integrates the normal Rice mean over incident normal speed and uses the tangential momentum accommodation times the incoming tangential momentum. A separate calculation integrated the radial Rice density and reproduced all 168 V4 gas-force vectors to \(1.05\times10^{-14}\) relative. [Independent quadrature check](../test_output/srcOrbiter/goce-v4-v5-slab-round2-20261222/independent-quadrature-audit.json)

The native test chooses the first complete 1,000-slot force window after the conservative transient bound is met. The DRIA bound follows from \(|\boldsymbol v-\langle\boldsymbol v_{\mathrm{out}}\rangle|\leq v+\sqrt{\pi k_B T_r/(2m)}\). The CLL bound uses the triangle inequality on the noncentral two-dimensional normal-speed Gaussian and the tangential momentum coefficient. These bounds set the exposure before launch. They do not change the native acceptance thresholds.

For V5 both wall laws compare O, N₂ and He at \(S=5\), 45° and the same \(T_w/T_g=300/293\). Flow speed and the characteristic speed in the time-step formula scale by \(\sqrt{m_O/m_s}\). This keeps \(U\Delta t\) fixed on the same AMR grid and gives a common 2,574-move startup and 1,000-slot exposure. All gases have positive densities in the mixture executable, so each species is read through its own momentum record. Independent pure-species builds repeat the comparison below. The V5 comparison takes the signed Cartesian vector and drag coefficient using each selected species' own dynamic pressure and the same exact silhouette. The unchanged criterion is four combined standard errors for each pair, with separate seeds and the two native variances added. The immutable initial plan's inherited `oxygen_speed_ratio` denotes the original velocity grid label on the four scaled rows. `target_species`, `relative_reference_speed`, actual velocities and `dimensionless-exposure-audit.json` identify the true ratios. The replay generator records both actual ratios explicitly.

```bash
original=test_output/srcOrbiter/goce-v2-slab-20261222-mpi
output=test_output/srcOrbiter/goce-v4-v5-slab-round2-replay
/usr/bin/python3 -B srcOrbiter/test/goce_slab_advanced.py plan "$original" "$output" --cpus 12 13 14 15
/usr/bin/python3 -B srcOrbiter/test/goce_slab_advanced.py run "$output"
/usr/bin/python3 -B srcOrbiter/test/goce_slab_advanced.py report "$output"
```

The [frozen Round 2 plan](../test_output/srcOrbiter/goce-v4-v5-slab-round2-20261222/plan.json) contains 28 jobs and 87,100 native sampling slots across both checks. First-wave native startup confirmed the planned corrected flux, CPU placement and iteration request on four running ranks. The realized AMR mesh is byte-identical across these first four runs and matches the bounds. Statistical force gates require the planned late records.

### Pure-species V5 control

The pure-species control builds three copies of the audited corrected-injection N500 tree, selecting exactly one neutral in each copy from the original `input/species.input`. The disabled collision pair card names that neutral twice and retains its ignored numeric cross section. The collision mode remains off. Clean generation and compilation run through the normal AMPS `make` target on four isolated cores per build. Before replay, the build receipt checks the generated mover, boundary injection, surface kernels, input processing and force record against the audited seven-species tree. Native outputs verify the exact gas identity and molecular mass, seed, corrected boundary injection, geometry, wall law and coefficients.

Two runs per executable reuse the original mixture companion's physical DRIA and CLL decks. They preserve the full speed-scaled velocity, time-step setting, temperatures, size and exposure and select only the original neutral's density and coefficients. Six new independent seeds are disjoint from all mixture and earlier slab runs. The scored output remains the last native 1,000-slot window after 2,574 completed moves. The O, N₂ and He force references come from the frozen per-gas panel integration and are independently reevaluated with the same quadrature function before the pure run starts.

The per-case force gate uses the frozen reference with the original component criterion and pointwise 95% drag interval. V5 uses a separate four-standard-error criterion for each species pair at fixed model. The Cartesian and drag coefficients are normalized to each pure gas' dynamic pressure times the exact common silhouette. Optional pure-to-mixture differences compare each species with its own compound run. The report checks realized \(U\Delta t\) across all six using the intersection of intervals implied by the native printed time-step precision (`%e`), coupled with the identical realized volume mesh and the same dimensionless setup. Native sample schedules and total-to-species force and hit sums are verified before any results are scored.

```bash
baseline=test_output/srcOrbiter/goce-convergence-normal-mt-builds-20261221/build-N500.json
builds=test_output/srcOrbiter/goce-v5-pure-builds-replay
mixture=test_output/srcOrbiter/goce-v4-v5-slab-round2-20261222
output=test_output/srcOrbiter/goce-v5-pure-runs-replay
/usr/bin/python3 -B srcOrbiter/test/goce_slab_single_species.py build "$builds" "$baseline"
/usr/bin/python3 -B srcOrbiter/test/goce_slab_single_species.py plan "$builds" "$mixture" "$output"
/usr/bin/python3 -B srcOrbiter/test/goce_slab_single_species.py run "$output"
/usr/bin/python3 -B srcOrbiter/test/goce_slab_single_species.py report "$output"
```

All six 22 December controls completed with 50,194–50,758 modeled surface hits per final window. Each build found the mass and native grid from its matched mixture deck. Both wall laws print global time steps of \(1.200927\times10^{-5}\) s for O, \(1.589087\times10^{-5}\) s for N₂ and \(6.004749\times10^{-6}\) s for He. The rounded time-step intervals give a common \(U\Delta t\) range of 0.0331360651944–0.0331360707127 m. Each test uses the same fixed slab length, flow orientation and number of sample slots, so the nondimensional exposure matches to the precision of the native output.

| Check | Passes | Largest absolute force-component residual in standard errors | Largest absolute drag residual in standard errors |
|---|---:|---:|---:|
| Pure per-case force vs independent panel oracle | 6/6 | 2.642 | 1.728 |
| V5 pure species comparisons at fixed law, \(S\) and \(T_w/T_g\) | 6/6 | 2.229 | 1.878 |
| Pure vs corresponding mixture species, diagnostic | 6/6 | 2.780 | 1.242 |

The per-case drag intervals use each run's native drag standard error. Both pairwise checks use the two native standard errors combined in quadrature. These results cover the specified \(S=5\), 45° state under the implemented DRIA and CLL laws. [Pure build receipts](../test_output/srcOrbiter/goce-v5-pure-round2-20261222-builds/build-plan.json) · [Native startup and step intervals](../test_output/srcOrbiter/goce-v5-pure-round2-20261222/startup-receipt.json) · [Pure V5 comparison report](../test_output/srcOrbiter/goce-v5-pure-round2-20261222/report.json)

### Pure atomic-oxygen V4 grid

The isolated oxygen executable also covers all 24 V4 states. The two \(S=5\), 45° DRIA and CLL oxygen controls were selected before their outcomes for the V5 species comparison, so the grid retains those original native results by hash. It launches 22 additional pure oxygen cases with disjoint seeds and their original frozen pure-gas force vectors and native sample schedules. Each schedule is inherited from the mixture companion and retains its conservative startup allowance. The pure grid and the original seven-species matrix run in separate directories with independent verdicts. The four-standard-error component gate and pointwise 95% drag interval are unchanged.

```bash
builds=test_output/srcOrbiter/goce-v5-pure-round2-20261222-builds
mixture=test_output/srcOrbiter/goce-v4-v5-slab-round2-20261222
controls=test_output/srcOrbiter/goce-v5-pure-round2-20261222
output=test_output/srcOrbiter/goce-v4-pure-o-replay
/usr/bin/python3 -B srcOrbiter/test/goce_slab_single_species.py plan-grid "$builds" "$mixture" "$controls" "$output"
/usr/bin/python3 -B srcOrbiter/test/goce_slab_single_species.py run "$output"
/usr/bin/python3 -B srcOrbiter/test/goce_slab_single_species.py report-grid "$output"
```

The native launcher assigns the pure cases to cores 0–5 and 16–17. The original mixture cases retain their separate lanes on cores 12–15. The compiled gas identity, mass, force model, seed, time step, sample windows and realized grid were checked for each pure state.

All 24 pure states passed on 22 December 2026. The largest Cartesian force residual was 2.642 native standard errors for CLL at \(S=5\), 45°. The largest absolute drag residual was 1.867 standard errors for DRIA at \(S=2\), 85°. The native mass was \(2.6567628751341245\times10^{-26}\) kg and the global step was \(1.200927\times10^{-5}\) s in every case. The final windows recorded 9,383–63,192 modeled oxygen hits. The pure grid supports the production forces for these prescribed wall laws and inflows. The separate mixture study and the original V2 misses retain their recorded dispositions. [Pure V4 plan](../test_output/srcOrbiter/goce-v4-pure-o-round2-20261222/plan.json) · [Pure V4 report](../test_output/srcOrbiter/goce-v4-pure-o-round2-20261222/report.json)

The [Round 3 linked verification](GOCE_SLAB_ROUND3.md) extends these controls to mixture additivity at a common dimensional state and repeated specular and diffuse reflections on finite closed grooves.

The [integration audit](GOCE_SLAB_INTEGRATION.md) independently reads the frozen V2 and V4–V7 native results, preserves their scientific gates and compares the signatures of the historical misses.
