# GCV-02 centre halo witness

This linked fixture exercises `ECSIM::CenterMagnetizationHalo` on the allocated AMPS mesh and MPI decomposition. It covers reverse accumulation and forward replacement at inter-block and periodic faces, edges and corners. The same executable tests the opt-in production S₂ gather, GC marker deposit, Faraday increment and magnetization current in normalized and physically equivalent SI fixtures. The Phase-2 LAGGED cases follow WI-5.

The physical box is `[0, 8]³` with unit cell width and eight blocks of `4³` cells. Each physical cell supplies a prescribed signed vector `−μ_G w b / V` in solver units. A second vector exercises the six-double layout needed when the two magnetization terms are stored separately. The fixture allocates its own centre associated-data slot through `RequestStaticCellData`. No field solve, random numbers or external data are used.

The driver deposits one tensor-product quadratic B-spline per physical cell. The first cycle has three components and particles at the cell centres. The second has six components and particles shifted by `h/4` along each axis. The driver uses exact dyadic weights for both configurations. It writes a record for every centre accessible from each owned block with a one-cell halo, including repeated pointers. The bounded driver folds the first exterior weight back onto the adjacent real centre as in D25. The periodic driver deposits directly into the exterior centre objects.

The oracle independently evaluates the piecewise quadratic B-spline using rational arithmetic on the global physical grid. Its modulo map sends the exterior cell at `−h/2` to `L−h/2` and the one at `L+h/2` to `h/2`, including when two or three coordinates cross a seam. The assembled reference is

```text
M_c = Σ_p S₂,c(X_p) [−μ_G w_p b_p / V_c] .
```

Every owner and replica must equal that reference exactly. All inputs and intermediate sums are dyadic and fit within the binary64 significand. The test also checks `Σ_c V_c M_c = Σ_p (−μ_G w_p b_p)` over the 512 unique owners, with unit volume, and checks that the three-double operation preserves the adjacent three slots. Two successive deposits on one plan test clearing of previously forwarded values. The scorer requires complete working-set coverage, aliases at one rank, every periodic seam type, and remote face, edge and corner views at eight ranks. An oracle or conservation mismatch is FAIL. A runtime failure, unusable layout or incomplete record is ERROR.

Build the bounded and periodic configurations in separate AMPS build trees using the normal project configuration and compiler. Run each at one, two, four and eight MPI ranks, with one OpenMP thread. Use a fresh run directory each time.

```sh
./Config.pl -application=test/gc-center-halo-bounded -spice-path=nospice -spice-kernels=nospice
make -j8 amps
python3 test/srcGCCenterHalo/run_center_halo.py bounded 4 /path/to/bounded/amps \
  input/test/gc-center-halo-bounded.input test_output/gc_pic/GCV-02/<campaign>/bounded-np4
```

Use `gc-center-halo-periodic` for the periodic build. `check_center_halo.py <run-directory> <boundary> <ranks>` rescores an existing run. The run records contain the source revision, code, executable and configuration hashes, MPI command, rank records, logs and `result.json`.

The periodic NORM build also accepts `--field-refresh`. It runs three
ordinary ECSIM field steps on a marker-free mesh with varying E and B.
The test compares both B buffers, both E buffers, the deposit-time E
snapshot and the production S₂ B and gradient gathers against their
physical owners. It distinguishes periodic image owners from replicas of
those images and checks deeper allocated MPI copies. Rank- and
coordinate-specific sentinels protect six unrelated doubles per centre,
one unrelated double per corner and the centre measure. Transferring an
entire associated-data vector or copying cell measure changes the
sentinels and aborts the check. To exercise that detector, run a separate
negative control with `AMPS_CHECK_FULL_VECTOR_NEGATIVE=1` and require the
`FieldOnlyPayloadSentinelChanged` diagnostic.

```sh
python3 test/srcGCCenterHalo/run_center_halo.py periodic 4 /path/to/periodic/amps \
  input/test/gc-center-halo-periodic.input /path/to/campaign/field-refresh-np4 --field-refresh
```

For SI Faraday and quiet-lattice runs, use `gc-center-halo-<boundary>-si`
and add `--physical-unit si` to `--faraday` or `--quiet`. These runs record
SI particle/field inputs and Gaussian solver moments and currents. The
checker converts those records independently using `L₀=1 m`, `B₀=1 G`,
`E₀=cB₀` in SI and `Δt=0.125 L₀/c`. It compares the dimensionless results
against the same exact spline and opposing-face operators as the NORM case.

## Opt-in production cases

- `--production` loads four unequal-weight GC electrons in the same mesh. The field is uniform along +z, E and v∥ are zero, and polarization is off. The independent oracle uses the analytic S₂ shape and opposing centre-face averages to check M, the diagnostic curl, stored corner current and the actual current taps ECSIM reads at the Ampère rows. The marker at `(h/4,h/4,h/4)` gathers a trial increment on the first physical centre. Its value is `(31/32)³` with D25 folding and `(22/32)³` with periodic wrapping. The scorer also checks the trial's analytic gradient and marker-to-grid adjoint work. The limits are `1e-12` for scale-relative metrics and an absolute `1e-12` for this unit trial field and gradient.
- `--faraday` seeds 4096 GC electrons and all periodic fields using stateless SplitMix64 with seed `0x8b972c40d63f2985`. The bounded perturbation about +z keeps the initial field magnitude above one half. The driver calls `UpdateJMassMatrix`, the regular step-13 boundary hook, and production `UpdateB` with a prescribed nonzero corner E at `n+θ`. It records both B levels before using the old buffer for the actual increment and calling the production gather on it. `check_faraday.py` independently forms the S₂ deposit, opposing-face derivatives and Faraday increment `ΔB = −c Δt C₁ E`. It checks the deposited M, gathered B and ΔB, the divergence of the diagnostic curl, and the adjoint and two work identities below. The expected scale-relative limits are `1e-10` for I1, I3 and I4 and `1e-12` for I2 and M. It also checks the pointwise curl and all replica values at `1e-12`.
- `--faraday --baseline <unscaled-run>` doubles every marker weight with the same seed, fields and MPI layout. Every centre M and diagnostic corner J_M component must double bitwise, including signed zeros.
- `--quiet` seeds 4096 equally weighted markers on a face-symmetric K=2 lattice in the bounded box. Then `−μ n = −1`, so the oracle requires uniform `M_z = −1` and vanishing interior curl to an absolute limit of `1e-12`. It checks the diagnostic curl and total stored current. The physical face constraint corners use the declared real-centre curl and are excluded from the zero-interior test.
- `--physical-unit norm|si` tests the four-marker fixture as the same physical problem in both unit modes. This fixture explicitly sets the reference speed to the exact SI light speed, `299792458 m/s`, with `L₀=1 m` and `B₀=1 G`. A normalized moment μ corresponds to `μ B₀[G] L₀[cm]³/1000` J/T. The driver reduces each particle's μ by `2^-60` and increases its statistical weight by `2^60`, preserving μw and keeping the gyroradius small compared with h. The physical time step is `0.125 L₀/c`, and the trial field is `10^-4 T` in SI. The checker verifies the declared conversion values and compares the SI moment in gauss and current in statA/cm² after division by `B₀` and `c_G B₀/L₀`. The Ampère RHS taps and both diagnostic and total stored current use the same current normalization. `--compare-norm` on the checker compares directly to a paired normalized run.
- `--amr-probe` uses `gc-center-halo-amr-norm.input` to build a bounded 2:1 mesh. The single marker is in a coarse cell whose entire 27-centre stencil fits within its block. The driver verifies the two mesh levels before calling `ECSIM::BuildMatrix`. `--amr-rebuild-probe` supplies the production row callback saved by a first matrix build and calls the registered rebuild through `UpdateBlockTable` on the same prescribed AMR mesh. Both variants require the typed `NonUniformResolution` error and a verified one-marker fixture. The registered-path control verifies the rebuild dispatch and guard on the prescribed topology.

```text
I1   Σ_c V_c M_c · (C₁ E)_c  =  Σ_n V_n E_n · (J_M)_n / c
I2   div_h J_M = 0
I3   Σ_p μ_G w b · ΔB_h(X_p)  =  −Σ_c V_c M_c · ΔB_c
I4   Σ_p μ_G w b · ΔB_h(X_p)  =  Δt Σ_n V_n E_n · (J_M)_n
```

All volumes and cell widths are one in the prescribed NORM fixture. Work residuals use sums of the absolute physical contributions for their denominators. The independent centre reference uses rational S₂ weights, correctly rounded products and `math.fsum` for the signed accumulations. The periodic case reports the maximum occupancy and checks that a conservative sequential-sum roundoff bound for the reference is below one tenth of the declared M tolerance. The decomposition comparison requires the same marker inputs, E and Faraday increments, then checks M and J_M against the one-rank values.

```sh
python3 test/srcGCCenterHalo/run_center_halo.py periodic 4 /path/to/periodic/amps \
  input/test/gc-center-halo-periodic.input /path/to/campaign/faraday-np4 --faraday
python3 test/srcGCCenterHalo/check_faraday.py /path/to/campaign/faraday-np4 periodic 4 \
  --compare-np1 /path/to/campaign/faraday-np1
```

## Linked evidence

The eight halo layouts on bounded and periodic boxes passed at one, two, four and eight ranks. Both three- and six-double exchanges gave exactly the reference values at every owner and one-cell stencil replica. The owner sums conserved every component exactly. The eight-rank periodic layout included 768 remote face, 384 remote edge and 64 remote corner views. [Halo campaign](../../test_output/gc_pic/GCV-02/20261130T095023Z-center-halo-and-production-s2/)

The current-cache production campaign passed all ten NORM runs. The four spot-check layouts reproduced the deposit, curl, gather and RHS reference exactly. The quiet folded case gave exact uniform M and zero interior J_M on both layouts. In the periodic Faraday case the field increment was exact. The maximum relative M, discrete-divergence and marker/grid-work errors were `8.83e-16`, `4.72e-16` and `7.33e-17`. The pointwise curl and MPI comparison errors were at most `2.45e-15` and `6.99e-16`. Each weight-doubling run matched all 8,184 tested components bitwise. [Production campaign](../../test_output/gc_pic/GCV-02/20261130T095644Z-s2-faraday-and-quiet-fold/)

The physical SI/NORM spot-check campaign passed all eight runs and all four paired unit comparisons. Centre M and the diagnostic curl were exact. The largest SI-to-NORM relative difference in total stored current or an RHS current tap was `1.72e-16`. Each N-AMR entry point returned the typed `NonUniformResolution` error at one and four ranks. Both one- and four-rank GCV-01 legacy AMR deposits and their rank comparison passed. Its optional matrix probes reported the typed guard, and the GCV-01 scorer retains `SKIPPED / NOT VALIDATED` for the AMR field operator. [Unit and AMR campaign](../../test_output/gc_pic/GCV-02/20261130T100446Z-s2-unit-equivalence-and-amr-guard/)

The SI Faraday and quiet-lattice campaign passed six linked runs and both
rank comparisons. The maximum normalized Faraday-increment error was
`3.79e-15`, the maximum discrete-divergence residual was `5.59e-16`, and the
maximum marker/grid work residual was `1.18e-16`. The doubled magnetic
moment and diagnostic current matched bitwise at both rank counts.
[SI campaign](../../test_output/gc_pic/GCV-02/si-faraday-and-quiet.GjRhX1/)
