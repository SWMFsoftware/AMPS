# GCV-02 centre halo witness

## Composite-nodal hierarchy checks

Configure and build the scalar full-orbit coupled crossing driver with the
deck for the selected topology. [Bounded deck](../../input/test/gc-coupled-amr-norm.input) · [Periodic deck](../../input/test/gc-coupled-amr-periodic-norm.input)

In a fresh run directory, use `mpiexec -n 4 /path/to/amps --nodal-hierarchy`. The fixture
uses a 16-unit cube with nested refined cubes [4,12)³ and [6,10)³. The rank-zero
receipt reports physical leaves and electric masters after the AMPS mesh
reload and ownership setup. Repeat on one rank. Use a periodic coupled build
to check refined periodic images and a bounded build to check affine
interpolation. The `--nodal-hierarchy-invalid` control must stop
with `composite nodal: inconsistent leaf width`.
In the periodic build, setting `AMPS_PERIODIC_COARSE_IMAGE`
deliberately omits one of the finest splits on an image. The block-pair
check must reject the mismatch before an image field can be exchanged.

The standalone check also exercises every face trace, including a mixed
periodic seam, and compares the volume-weighted curl and its transpose.

~~~sh
c++ -std=c++17 -O2 -Isrc test/srcGCCenterHalo/nodal_hierarchy_check.cpp -o /tmp/nodal-hierarchy-check
/tmp/nodal-hierarchy-check
~~~

The bounded full-orbit build also provides the composite-nodal loaded-cavity
and absorbing-sphere entries. Use `--nodal-cavity-uniform`,
`--nodal-cavity-central`, or `--nodal-cavity-wall` on one or four ranks.
The last fixture puts a refinement face on the outer conducting wall. The
scorer checks the surviving wall-normal field, signed wave energy and
particle work. Sphere controls use the production particle contact and
exchange paths and book charge separately for each species.
[Configuration, hypotheses and exact commands](../srcFastWave/NODAL_PRECONDITIONERS.md#bounded-cavity-and-absorbing-sphere)

The full-orbit solver also uses this ownership map to sum deposited moments
and publish smoothed currents. For its packing-storage control, build
`test/gc-center-halo-periodic` and run the following on each layout in a
fresh output directory. The independent integer oracle checks every alias
and neighbouring canary. [Contract](HALO_WORKSPACE.md)

```bash
for ranks in 1 4; do
  python3 test/srcGCCenterHalo/run_center_halo.py periodic "$ranks" /path/to/amps \
    input/test/gc-center-halo-periodic.input "/path/to/new/results/workspace-$ranks" --workspace
done
```

Repeat with nine ranks on the eight-block mesh to exercise MPI participants
with no physical block. The scorer requires a receipt with zero represented
centres and zero packing bytes as well as completion on all nine ranks.

To measure payload on a one-thread-per-rank AMPS run, compile
`mpicc -O2 -fPIC -shared test/srcGCCenterHalo/profile/alltoallv.c -o /absolute/path/payload.so`.
From a fresh case directory, run `mpiexec -n 4 env LD_PRELOAD=/absolute/path/payload.so /path/to/amps ...`.
The rank TSVs list send and receive bytes by peer for every Alltoallv.
Exclude each self entry when totaling inter-rank payload and count sends
once. The timing column includes time waiting inside the MPI call.
Use `python3 test/srcGCCenterHalo/profile/compare.py BASELINE_CASE CANDIDATE_CASE --ranks 4`
to check the sender and receiver counts independently and compare every call
across builds.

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

### Supporting B‑1 periodic marker witness

The opt-in marker build uses the periodic NORM input with
`_PIC_GC_DBDT_MODE__LAGGED_` and the test-only compiler flag
`-DAMPS_GC_PERIODIC_MARKER_WITNESS`. Run `--field-refresh` with
`AMPS_GC_PERIODIC_MARKER_WITNESS=face` or `edge`. Set
`AMPS_GC_MARKER_POLARIZATION=1` for the ON run and leave the variable
unset for the OFF run. Run each case at one and four ranks from a
fresh output directory containing `PT/plots`.

```sh
AMPS_GC_PERIODIC_MARKER_WITNESS=face AMPS_GC_MARKER_POLARIZATION=1 \
  OMP_NUM_THREADS=1 mpiexec -n 4 /path/to/amps --field-refresh
python3 /path/to/AMPS/test/srcGCCenterHalo/check_periodic_marker.py .
```

One GC electron in each run uses (c\Delta t/h=64), weight
\(2^{-40}\), and magnetic moment \(2^{-25}\) in NORM. The starts are
`(1.25, 3.5, 0.5)` and `(1.25, 3.5, 7.5)`, with initial parallel
displacements of (5h) and (6h). The initial (B_y(z)) and
(B_z(y)) consist of a uniform guide field and a periodic triangular
profile. (E_x(y,z)) drives the Faraday increments. Both initial B
levels are equal, which gives zero initial tangent direction rate.
The weak particle load keeps the preflight close to the separable
vacuum Maxwell solution. The linked comparison uses the actual
coupled physical-owner fields as its reference data.

The existing mover observer records both actual R1 samples and the
transport velocity. The test records the local predictor leaf and
S₂ stencil, canonical field owners, field generation, and post-exchange
particle at the next deposit. It requires an interior face and a later
periodic face in the first case and a two-axis periodic wrap in the
second. The four-rank case exercises a predictor whose support reaches
at least two cells beyond the nearest leaf owned by the pushing rank.
The checker evaluates (B^n), its gradient, (E^{n+\theta}) and the
polarization-on (E^n) from the canonical owner records. It also
checks the independent Faraday increment and the committed periodic
endpoint reconstructed from the observed transport segment. The
independent R1 velocity and trajectory errors are reported. Formal
B‑1 qualification requires the wider build and unit matrix, propagation
bounds and linked negative controls from the gap-closure proposal.

The linked `b54dd9a` campaign passed all eight runs. The four-rank face
marker migrated 0→1 through an interior face and 1→2 at the later
periodic face. In the second push its depth-three predictor stencil used
the image of rank 2's physical leaf owned by rank 3. The edge marker
wrapped along y and z in its first push and migrated 2→0. Its predictor
also used a depth-three periodic replica. The next deposit used the
expected owner and generation in every case. The later face predictor
had a stale-B signal of (2.72\times10^{-5}) in NORM, and the ON run
had a polarization speed of (3.89\times10^{-7}c).
[Linked results and build receipts](../../test_output/gc_pic/B-1-20261201T072422Z-marker-linked.urWNYS/summary.json)

The maximum absolute gather and Faraday differences were
(2.91\times10^{-18}) and (4.39\times10^{-19}) in their code units.
The independent R1 predictor difference was at most
(1.31\times10^{-15}h). The largest one-versus-four-rank final
endpoint difference was (2.01\times10^{-11}h). This difference is
reported pending a propagation bound. Two scorer-only trace mutations
rejected a previous B value and a stale saved E sample in the later
predictor. The first linked attempt stopped during fixture setup
because the driver tried to increase the single global timestep after
its first initialization. The correction sets the test interval before
that initialization.
[Decomposition report](../../test_output/gc_pic/B-1-20261201T072422Z-marker-linked.urWNYS/cross-layout-report.json) · [Scorer-only controls](../../test_output/gc_pic/B-1-20261201T072422Z-marker-linked.urWNYS/scorer-only-mutations/summary.json) · [Earlier setup error](../../test_output/gc_pic/B-1-20261201T071406Z-periodic-marker.TCpP0V/summary.json)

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
- `--amr-direct-probe` uses the same mesh and calls `GetGCMagneticFieldAndGradient` without building a matrix. It first gathers the uniform field at an interior point and at a folded physical upper wall, both supported on this mesh. Its marker at `(4.25,0.75,0.75)` has an active S₂ entry at `(3.5,0.5,0.5)`, where the geometric leaf is one level finer than the marker's. A ghost-centre pointer cannot supply that continuation of the marker's uniform stencil. The expected typed result is `NonUniformResolution` before field evaluation or trajectory commitment.
- `--wall-probe decimal` and `--wall-probe translated` exercise a bounded, uniform eight-cell cube using `[-0.1,0.2]` or `[1.13,1.43]` on each axis. Every rank reloads the saved production mesh, including rank zero. The driver counts four leaves on each exact y wall and takes 360 production gathers at 0, 1/4, 1/2, 3/4 and one cell inward, including edge and corner points. For \(B_z=g(y-y_{\min})\), the lower/upper offsets are \(\pm gh(1-s)^2/2\) and the normal derivative is \(gs\), with \(s\) the distance inward in cells. The separate gather witness exercises the physical endpoints that are closed to prescribed field sampling and half-open to particle routing.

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

### GCV-02 folded work in case B

Use the bounded S₂ build with `--folded-work --physical-unit norm` or
`--folded-work --physical-unit si`. Load one equal-weight marker a
quarter-cell inside each box vertex and deposit the centre moment in the
uniform initial field. Then place a unit trial magnetic increment in each
of the six boundary layers, the twelve intersections forming edges, and
the eight intersections forming vertices. Use the production B gather
on each trial and the stored production moment for the grid work.

A marker next to all $d$ selected walls gathers $(31/32)^d$. Each other
marker gathers zero. The independent scorer checks both work sums
against the analytic value as well as against each other at the existing
$10^{-10}$ I3 limit. Every trial includes a high or low wall. Markers,
trial masks and ownership are recorded separately.

### GCV-02 case S

The bounded S₂ build accepts `--case-s` at one, two and four MPI ranks
in NORM and SI. The 8³ cell box has two 4³ blocks per axis. The initial
state has $E=0$, $v_\parallel=0$, one guiding-centre species, and
eight equal-weight markers per cell at quarter-cell offsets. In fixture
coordinates the magnetic field is $B_{\rm ref}\hat z$ and
$\mu=\mu_{\rm ref}[1+\sin(2\pi x/L)\cos(2\pi y/L)/2]$.
The right-handed coordinate map $(x,y,z)=(Z,Y,L-X)$ places the fixture's
$x=L/2$ plane on the actual two-rank Morton split along the mesh $Z$
axis. The scorer verifies the split from the recorded block owners.

The driver calls the production `UpdateJMassMatrix` and reads its final
centre moments, diagnostic curl, stored `CornerJ`, and actual Ampère
current taps. It records the rank and a rank-local object ID for each
corner view. The scorer verifies one object per physical corner per
rank and reports physical boundary and interior errors separately by
one, two, four or eight block views, including cross-rank replicas.
The full curl applies to interior rows. The physical-face comparison
uses the declared scatter from real centres only.

The independent oracle evaluates the sinusoidal load, D25 fold and
quadratic spline, and applies the centre-to-corner curl. The spatially
constant B has zero analytic gradient. The score includes an absolute
bound on the remaining velocity current from gather round-off, using
the uniform-field `grad-B` drift and charge cancellation in $qv_{\nabla B}$.
The normalized forward bound is $7.36\times10^{-14}$ for the current
oracle and $2.99\times10^{-14}$ for the layout comparison. Both precede
the existing $10^{-12}$ comparisons.

```sh
python3 test/srcGCCenterHalo/run_center_halo.py bounded 2 /path/to/amps \
  /path/to/gc-center-halo-bounded.input /path/to/np2 --case-s \
  --physical-unit norm --compare-np1 /path/to/np1 \
  --build-source-tree /path/to/build-checkout
```

### GCV-02 case L

Build the periodic NORM and SI decks with
`DEFINE _PIC_GC_DBDT_MODE_ _PIC_GC_DBDT_MODE__LAGGED_` in the
`#General` section. Use one OpenMP thread and one or two MPI ranks.
The box has eight cells per axis with `h = 1 m`. The two-rank split is
at `z = 4h`. One GC electron sits at each cell centre with physical
weight 2, or 4 in the doubling control. Both initial magnetic buffers
hold `B = (4 G) zhat`. Both electric levels hold `E = E0 xhat` with
`E0/B0 = c/32` in SI. The committed spatial transport drift is
`Vlag = -(c/32) yhat`. The parallel speed is
`(c/4096) sin(2πx/Lx)`, and the uniform magnetic moment is set by
`v_perp = c/4096`. Polarization is off and `c Δt/h = 1/8`.
The ordered pair of equal magnetic buffers gives zero tangent time lag.
This is a one-deposit discrete operator check in the box frame.

Each centre receives the tensor product of `(1,6,1)/8`. The independent
reference sums the uniform transverse weights to one and applies the
remaining convolution in x. In Gaussian solver units its complete
values are

```text
M_mu,z = -w mu_G / h_G³
M_v,y(x) = -(w m_G |Vlag_G| / (B0_G h_G³)) [(1,6,1)/8 * v_parallel_G](x)
J_M,v,z(x) = (c_G/h_G) [M_v,y(x) - M_v,y(x-h)]
J_hat,z(x) = (q_G w / h_G³) [v_parallel_G(x) + v_parallel_G(x-h)]/2
CornerJ = J_hat + J_M,mu + J_M,v
```

The velocity current comes from the explicit affine response. For
constant B, its parallel contribution is exactly the supplied
`v_parallel`. The gradient-B and tangent-lag contributions vanish,
and the uniform E×B drift enters the field-dependent part of the
response. For SI inputs the explicit response velocity is converted
from m/s to cm/s before division by the Gaussian cell volume. Each
incident marker supplies a corner CIC weight of `1/8`. The test also
compares the current tap from the production Ampère RHS row at every
canonical corner.

The checker uses rational arithmetic with independently evaluated sine
values and SI-to-Gaussian conversions. Its preflight checks that
`max|J_M,v|` normalizes a resolvable `1e-12` total-current comparison.
For B held equal at both time levels, the only explicit response
remainder is the round-off gradient of the interpolated constant field.
The absolute error budget adds its parallel force and transverse
grad-B drift bounds to the CIC summation and C₂ curl bounds.
Each centre receives 27 terms and each corner receives eight velocity
and eight curl contributions. The independent round-off limits for
this mesh are `2.58e-14` for the moving curl and `6.50e-14` for the
total stored current, both relative to `max|J_M,v|`. The zero
intrinsic curl has an absolute round-off bound. At `x/h = 0,4` on
the shared face the moving curl is maximal. All 16 selected canonical
corners must appear on both ranks. The frozen round-off bounds are
checked before scoring the linked records. The replacement control
removes only that moving curl from the observed total current and must
fail with both recorded diagnostic curls intact.

The linked runner saves the configuration, provenance and score. Pass
the corresponding one-rank run as `--compare-np1` for each two-rank
comparison. Add `--baseline` with the same-rank unscaled directory to
double the weights. For a manual launch, use `--case-l` or
`--case-l-double` in a fresh directory containing `PT/plots`, save the
exit code as `exit_code`, and use `--layout` for the checker comparison
to a one-rank run.

```sh
python3 test/srcGCCenterHalo/check_case_l.py --out frozen-preflight.json
python3 test/srcGCCenterHalo/run_center_halo.py periodic 2 /path/to/lagged/amps \
  /path/to/modified-periodic.input /path/to/np2 --case-l --physical-unit norm \
  --compare-np1 /path/to/np1 --build-source-tree /path/to/build-checkout
python3 test/srcGCCenterHalo/check_case_l.py /path/to/np2 --omit-moving-current-control \
  --out /path/to/np2/omitted-moving-current.json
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

Case L passed all eight NORM and SI runs at one and two ranks with
both marker weights. The maximum relative errors in the moving curl,
stored total current and Ampère current tap were `1.10e-15`,
`2.79e-15` and `2.79e-15` across the two unit systems. The
one-versus-two-rank stored-current difference was at most
`3.75e-15`. All 16 selected rank-face corners held both replicas.
Each doubled run matched all 23,904 tested components bitwise.
Both scorer controls returned `FAIL` with a stored-current residual
of 1 and correct diagnostic curls. The legacy one-rank NORM
centre-halo trace also matched byte for byte.
[Case-L campaign](../../test_output/gc_pic/GCV-02/case-l.RjgS4Q/campaign-summary.json)

### Bounded 2:1 mesh construction

Build `test/gc-center-halo-amr-norm`. In separate, fresh run directories use
`mpiexec -n 1 /path/to/amps --amr-mesh-only` and
`mpiexec -n 4 /path/to/amps --amr-mesh-only`. The runs stop immediately
after the usual AMPS mesh allocation and volume initialization. The driver
reads each owned leaf cell's volume and bounds. Each half-unit tile in the
8 × 8 × 8 box must have one owner. The two refinement levels must be adjacent,
with unit and half-unit cell widths and total volume 512. Compare the two
`mesh-levels.txt` files byte for byte. Each reports the complete level map in
lexicographic order with x varying fastest. An unrefined construction with
`--amr-mesh-only-flat-control` must terminate with `mesh-only: declared
refinement levels absent`. The existing `--amr-probe` separately tests a
solver refusal on this mesh.

The full-orbit current estimator uses the centre halo to transport mass and the three laboratory momentum components. To verify the four-double record, run the signed taper/shear `--advective-only` nightly under the existing PMPI tracer on each of the two builds. Also run `--fo-charge-advection full moving 2 --first-solve` with `AMPS_SCREEN_CURRENT_ESTIMATOR=local-smoothed` in `strict-1r` and `strict-4r` subdirectories under each output. Use the same ranks and one thread per rank. Run `python3 profile/compare_momentum.py BEFORE AFTER` from this directory. The comparison checks the physical owner records byte for byte and every peer's send and receive counts, including both prepares and every unaffected collective. Report interrank bytes per prepare from the four-rank trace. A single-rank run exercises the same layout through self copies.

### AMPS-linked cochain Maxwell spatial audit

In the bounded nonuniform `test/gc-center-halo-amr-norm` build, the
`--linked-cochain-uniform` and `--linked-cochain-amr` modes allocate
the real AMPS tree and execute the candidate spatial operator on
order-two oriented edge and face fields. Run the uniform mode
first with one and four MPI ranks, then the mixed 2:1 mode. Unique
physical leaves supply the metric contributions and the communicator
reduces them. Each run creates `linked-cochain.tsv` in its own fresh
working directory. The independent oracle checks the keyed arrays,
affine curl, divergence, work and planted faults. These modes stop
before regular ECSIM initialization. [Equations and replay instructions](../srcGCUniformOscillation/FO_AMR_MAXWELL_OPERATORS.md#fixed-interface-cochain-audit-on-the-live-amps-mesh)

### AMPS-linked cochain vacuum advancement

Use the same bounded nonuniform build with `--linked-vacuum-uniform`
and `--linked-vacuum-amr`. Run one and four ranks in fresh directories
and require the uniform histories to pass before the mixed pair. These
modes additionally evolve the candidate edge and face fields in scratch
storage after checking the live mesh. They write all three time
histories to `linked-vacuum.f64` alongside the geometry/order manifest
`linked-cochain.tsv`. The independent scorer checks continuity of the
sample order, both Maxwell update equations, the two Gauss constraints,
energy conservation, and timestep convergence on each fixed topology.
[Equations, commands and results](../srcGCUniformOscillation/FO_AMR_MAXWELL_OPERATORS.md#linked-vacuum-midpoint-advancement)

### Prescribed full-orbit particle crossings

Build `test/gc-center-halo-amr-norm` in a separate build tree. This
NORM, bounded fixture uses the ordinary `Lapenta2017` particle mover and
`ExchangeParticleData()` with one global timestep and a species-global
base weight. The two driver modes compare a flat tree with a fixed 2:1
tree. The latter has a half-unit cell width in `[0,4)^3` and unit width
throughout the rest of the `[0,8)^3` domain. The fixture prescribes E and
B in ordinary field storage and forwards those initial fields through the
mesh. Fixture IDs use the production particle record and survive ordinary
MPI transfer. The stored marker list cell, geometric owner, ID, species,
individual weight and represented charge are checked after each exchange.

The ballistic case has zero fields. It starts paths on either side of
every orientation of the refinement face, edge and corner and checks
`X(t) = X(0) + t v(0)`. At four ranks the mixed layout must send a marker
to a distinct rank in each direction. The magnetic control uses
`B = (0,0,1/2)`, zero E and solver-unit `q = m = 1`. Its gyrofrequency is
`Omega = q B_z/m = 1/2`. With complex perpendicular velocity `u = v_x+i v_y`,
the production midpoint Lorentz rotation followed by the drift gives

    r = exp[-2 i atan(Omega dt/2)]
    u_n = r^n u_0
    X_x(n dt) + i X_y(n dt) = X_x(0) + i X_y(0) + dt u_0 sum_{j=1}^n r^j
    X_z(n dt) = X_z(0) + n dt v_z

The position is stored at integer time and the velocity at the preceding
half-integer time. For each timestep the fixture launches with the exact
physical velocity at `-dt/2`. It compares the discrete result with the
geometric sum and separately compares the final position and time-aligned
velocity with the continuous uniform-field orbit. Each timestep ends at
`t=2`. The scorer requires a physical endpoint-error ratio in `[3.5,4.5]`
when halving dt. The discrete trajectory, momentum and zero-work kinetic
checks have an absolute tolerance of `1e-12`. Represented charge uses
exact dyadic weights. The paired flat and mixed results test the same
physical trajectories and allow the same round-off tolerance.

From the repository root, set `AMPS_EXE` to the absolute path of the fixture
executable and `out` to a new absolute campaign directory.

    set -e
    for case in straight gyro-base gyro-half; do
      for np in 1 4; do
        for mesh in uniform mixed; do
          run="$out/$mesh-$np-$case"
          mkdir -p "$run"
          (cd "$run" && AMPS_AMR_CROSSING_CASE="$case" OMP_NUM_THREADS=1 \
            mpiexec -n "$np" "$AMPS_EXE" "--amr-crossing-$mesh" > run.log 2>&1)
        done
      done
    done
    python3 test/srcGCCenterHalo/check_amr_particle_crossing.py "$out" --output "$out/result.json"

The local campaign passed all 12 linked runs and rejected both a missing
and a duplicated record immediately after a real MPI crossing. It verifies
prescribed particle transit and uniform-field rotation on the fixed mesh.
Adaptive field solve, nonconstant-field work, level-dependent particle
weights, local time stepping and regridding have separate test contracts.
[Card and raw evidence](../../test_output/gc_pic/fo-amr-particle-crossing.VqCpUjhU/README.md)

The opt-in fixed-mesh weight campaign repeats these orbits with unequal
species base weights, real MPI and periodic crossings, controls for newborns
and a native first-deposit check. The card gives the deck/API selections,
separate build commands, launcher and acceptance bounds.
[Owner-published weight transport](HALO_WORKSPACE.md#owner-published-weight-transport-on-the-fixed-amr-hierarchy)

### Compatible charged cavity on the fixed AMPS hierarchy

The bounded NORM centre-halo executable includes two diagnostic families
using the existing edge/face complex. Run each command in a separate
empty case directory with `PT/plots` created. Use the absolute path to
the configured binary as `bin`.

```sh
OMP_NUM_THREADS=1 mpiexec -n 1 "$bin" --linked-charge-cavity-uniform
OMP_NUM_THREADS=1 mpiexec -n 4 "$bin" --linked-charge-cavity-amr
OMP_NUM_THREADS=1 mpiexec -n 1 "$bin" --linked-charge-shell-uniform
OMP_NUM_THREADS=1 mpiexec -n 4 "$bin" --linked-charge-shell-amr
```

The cavity control solves for the step-zero field generated by a known
polynomial source and scalar wall trace, scores its oriented electric
integrals and advances the computed equilibrium through eight steps.
For the imposed signed path it integrates current to a specified contact,
compares the stored weak charge at the first quiet update, and records
the energy of the remaining waves through eight more steps. Omitting the
source or the impulse trips a different check. The shell control measures
the analytic monopole and dipole errors at common interior/exterior probes
and sensitivity to doubling the surface quadrature. These shell results
are numerical diagnostics with the compatible **edge/face** discretization.
The composite-nodal redesign and self-consistent contact solve retain their
own gates. [Design and current work contract](../../src/pic/ecsim/CHARGED_SPHERE_AMR_VERIFICATION_PROPOSAL.md)

### Runtime AMR particle and weight policies

Use the bounded `gc-coupled-amr-norm.input` build. Run each command in
its own empty directory with `PT/plots` created. Set `bin` to the absolute
path to the configured `amps` and `cases` to the absolute path to this
directory in the source checkout.

```sh
OMP_NUM_THREADS=1 mpiexec -n 4 "$bin" --amr-population "$cases/amr-presplit.in"
OMP_NUM_THREADS=1 mpiexec -n 1 "$bin" --amr-population-uniform "$cases/amr-presplit.in"
AMPS_AMR_CROSSING_CASE=straight AMPS_AMR_CROSSING_LOCAL_WEIGHTS=1 \
  AMPS_AMR_WEIGHT_TEST=poison OMP_NUM_THREADS=1 mpiexec -n 4 "$bin" \
  --amr-weight-input "$cases/amr-weight-neighbors.in"
```

The mixed population card places one marker at each of five sites, including
the first and second coarse collar layers and a corner. Exactly three sites
split. Their marker counts go from 1 to 2, 4, 8 and 8. The other sites, and
all sites on the uniform mesh, keep one marker. The binary64 dyadic fixture
checks bitwise conservation of weight, the first position moment, momentum,
kinetic energy and the local CIC weights. It requires a nonzero and
analytically prescribed position variance and a change in a quadratic shape
product. Run with `amr-weight-collective.in` to control the omitted split.
For the weight card, rerun with that same input and compare every
`crossing-rank-*.txt` with the neighbor arm. The stale ghost fixture is
identical in both arms, with the owner-provided weights replacing stale
copies before the particle weight conversion. [Settings and supported scope](../../src/pic/ecsim/SETTINGS.md#fixed-hierarchy-amr-policies)

### Self-consistent fixed-interface crossing

The dedicated host full-orbit fixture couples its edge/face field solve
to the actual AMPS particle lists, weight transport and exchange.
See the [coupled equations and campaign commands](COUPLED_AMR_CROSSING.md).
The same fixture supports runtime method selection. The
[composite nodal test plan](COUPLED_AMR_CROSSING.md#composite-nodal-verification-proposal)
records the bounded checks and the criteria for the nodal method.
Build the periodic configuration and follow the
[triply periodic crossing commands](COUPLED_AMR_CROSSING.md#run-the-triply-periodic-crossing-fixtures)
for the corresponding vacuum, particle and image-refusal checks.

## Mixed AMR charge wiring and vacuum hold

Use the bounded full-orbit `gc-coupled-amr-norm` deck linked with
`test/srcGCCenterHalo`. The launcher writes the MPI command, full run log,
executable hash and result to a fresh case directory.

The same executable can compare both sphere geometries through the
material reader and host mover. The three prescribed paths distinguish
staircase absorption, analytic-radius endpoint reflection, and first
contact followed by the remaining drift. The scorer checks the species
survivor count and full endpoint state on one and four ranks.

```sh
python3 test/srcGCCenterHalo/check_sphere_geometry.py /path/to/amps /path/to/new/sphere-geometry
```

```sh
python3 test/srcFastWave/run_nodal_charge_wiring.py /path/to/amps /path/to/new/static \
  --patch central --ranks 4 --arm present
python3 test/srcFastWave/run_nodal_charge_wiring.py /path/to/amps /path/to/new/contact \
  --patch central --ranks 4 --arm unequal
```

The static control uses `--patch uniform` or `central` and holds a compact
exact field in the PEC cavity for eight steps. Use `--arm omitted` and
`reversed` to check sensitivity to the manufactured source. The contact
control uses `--patch uniform`, `central` or `fine`, and `--arm unequal` or
`miss`. These select a prescribed-path mover and sphere ledger with zero
applied E and B. The logged impulse of the full-step nodal scatter and the
change in the measured mobile-plus-retained dipole expose the untravelled
current tail at impact. The linked body-free static and body-contact arms exercise
different production components. Repeat on one and four ranks.

To compare the same sampled static target on two meshes, build the
geometry exporter and run the independent sparse vacuum advance. The
reference uses one BLAS thread and SciPy. Here `32` is the number of coarse
cells per axis in the 32-unit physical cube. Exporter records use integer
ticks; the hold converts them to physical coordinates before sampling.

```sh
c++ -std=c++17 -O2 -Isrc/pic test/srcFastWave/nodal_preconditioner_check.cpp -o /tmp/nodal-charge-geometry
/tmp/nodal-charge-geometry 32 /tmp/nodal-central.tsv central --charge-study
/tmp/nodal-charge-geometry 32 /tmp/nodal-fine.tsv fine --charge-study
OPENBLAS_NUM_THREADS=1 python3 test/srcFastWave/oracle/nodal_charge_hold.py \
  /tmp/nodal-central.tsv /tmp/nodal-fine.tsv /path/to/new/hold \
  --n 32 --patch central --field z-dipole --dt 0.125 --end 64 --projection-iterations 200
```

The hold records every step and signed maps at regional peaks. Its
numerical scope is a zero-current vacuum with all wall components free.
The source-to-field coupling, charged restart and application force and
impulse budgets remain open.
[Numerical design](../../src/pic/ecsim/README.md#fixed-amr-charge-diagnostics-and-the-static-field-hold)
