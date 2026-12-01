# GCV-24 ECSIM corner assembly

GCV-24 qualifies the current and mass coefficients used by the ECSIM field
assembly on uniform three-dimensional meshes. It is the Step 0 witness for
P2-F9 and D28 in [the Phase 2 design](../../src/pic/gyro/PHASE2_DESIGN.md).
The tool scores the full-orbit path with normalized units, the host deposit,
new ECSIM assembly, and species sampling on corners disabled. The bounded
build uses homogeneous Dirichlet field rows. The periodic build exercises
physical equivalence across period seams as well as MPI block interfaces.

## Production sequence and fixed inputs

Both builds use an 8 × 8 × 8 box with unit cell width and eight physical blocks
of 4 × 4 × 4 cells. The production periodic mesh adds its ghost blocks. The
driver places one full-orbit proton in every cell, independently of rank
decomposition. Its within-cell coordinates are (1/4, 3/8, 5/8). Particle
weights and velocities are dyadic functions of the physical cell index. The
positive charge and nonzero velocity give a nonzero current on every
Ampère row, including rows at interfaces shared by two, four, or eight ranks.

The imposed uniform magnetic field is (1/4, −1/8, 1/2). The electric field
components (1/16, −1/32, 1/8) are nonzero so the production RHS mass tap can
be sampled directly. The time step is 1/8 and θ is 1/2. The source records
the code-unit particle mass, charge and actual configuration. The driver
calls `ECSIM::UpdateJMassMatrix` once, then `ECSIM::BuildMatrix` and the
same `UpdateRhs` and `UpdateMatrixElement` callbacks as
`ECSIM::TimeStep`. It does not push particles. Every run keeps the
per-rank input, row, RHS-support and matrix-support records. Physical
constraint rows are checked for coverage and excluded from the current
comparison.

## Independent reference and acceptance

For `β = q Δt B/(2 m c)`, the Lorentz midpoint equation gives
`α v = (I − [· × β])⁻¹ v`. The Python oracle inverts this three-dimensional
system by Gauss–Jordan elimination in 60-digit decimal arithmetic. It computes
CIC weights from each marker's position using the tensor product of the
one-dimensional linear weights. The corner sums are

```text
Ĵ_c  = Σ_p (w_p q / V) W_c(X_p) α v_p
M_cd = Σ_p (w_p q² Δt / (2 m V)) W_c(X_p) W_d(X_p) α
A_cd = A_vacuum,cd + 4π θ Δt M_cd .
```

The oracle compares Ĵ through the production J sampler. It compares M through
both the RHS's M E sampler and the matrix support pointer. The matrix's
assembled numeric value is also checked from the independent M and the
production vacuum coefficient. It requires the complete row set and separate
support sets for the RHS and matrix. Dirichlet boundary columns contribute
RHS taps and are absent from the compact matrix. Results are broken down by
the number of adjacent ranks, using the ownership recorded by the mesh.

For each deposit scalar the error bound is γ_(104+2n) times the sum of the
magnitudes of its n physical marker contributions. Here
`γ_k = k u/(1 − k u)` and `u = 2⁻⁵³`. Each CIC weight is dyadic and
exact, the fixture enforces `|β| < 1/8` and uses nonzero magnetic
components with well-scaled ratios. The generous 104 includes per-marker
response, normalization and comparison, the bounded mesh reduction and
assembly products. The numeric matrix comparison adds two ulps for the
vacuum-plus-mass addition. The checker confirms these bounds before it applies
them, and requires them to fit below one tenth of the 1e-12 scale-normalized
limit for Ĵ and M. Empty expected sums have zero absolute tolerance. An
oracle mismatch is FAIL. An invalid fixture, incomplete record, or runtime
failure is ERROR.

## Running the witness

Use two configured AMPS build trees with the project's normal shared libraries
and compiler settings. For boundary mode `bounded` or `periodic`, build with

```sh
./Config.pl -application=test/gc-corner-assembly-bounded -spice-path=nospice -spice-kernels=nospice
make -j8 amps
```

Substitute `periodic` in the application name for that build. Then run each
executable at 1, 2, 4 and 8 ranks in separate fresh directories under
`test_output/gc_pic/GCV-24/<UTC>/`. The runner accepts an AMPS executable
and an explicit compile-input file for provenance.

```sh
python3 test/srcGCCornerAssembly/run_gcv24.py bounded 4 /path/to/bounded/amps \
  input/test/gc-corner-assembly-bounded.input test_output/gc_pic/GCV-24/<UTC>/bounded-np4
```

The runner records executable, input, driver and oracle hashes, repository
revision, launcher command, exit code, application logs and checker output.
A failed prerequisite, launcher or unusable checker result produces
`ERROR` in the new run directory. To independently rescore an existing
directory, run `check_gcv24.py <directory> <boundary> <ranks>`.

An independent electric-advance witness is available by setting
`AMPS_GCV24_BOUNDED_E_ADVANCE_PROBE=1` when launching the bounded binary
directly under `mpiexec`. It fills \(E^n\) and \(E^{n+1/2}\) on the
allocated blocks with exactly representable dyadic values, calls the
production `UpdateE` and records every rank's corner view. The reference
at lower cell corners is \(E^{n+1}=2E^{n+1/2}-E^n\). A corner on a physical
upper plane keeps its initial current field in this witness with no
application boundary callback. Compare the results using the global
coordinate in the rank records. The normal launcher selects the GCV-24
deposition and assembly fixture by default.

The stock full-orbit NORM witness matched the exact advance on one rank.
On four ranks the legacy exchange restored the initial field at 288
recorded views, including 120 views on the rank that computed the update.
The largest component difference was `0.65625`. The raw trace records
which block supplies each view, allowing the advance and stale replica
checks to run independently of the GCV-24 assembly test. [Witness results](../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/fo-electric-advance-np4/result.json)

An audit build with `-DAMPS_ECSIM_P15_DIAGNOSTICS` can be launched directly
with `AMPS_ECSIM_UNIT_USES=1`. This mode reports the actual scalar or AVX
deposition operands and calls the regular net-charge deposit. The normal
assembly fixture uses the original command and scorer. The test audit
prints the input SI species masses and charges and the configured SI
normalization bases. `AMPS_GCV24_ALTERNATE_UNIT_BASIS=1` selects a second
NORM basis that separates the actual factors from the old fixed constants.
For the declared SI-form Lorentz normalization the independent relations
are \(m_{\rm NORM}=m_{\rm SI}/M_0\) and
\(q_{\rm NORM}=q_{\rm SI}\sqrt{10^{-7}/(M_0 L_0)}\), with \(M_0\) in kg
and \(L_0\) in m. The SI field solver uses \(m_G=10^3m_{\rm SI}\) and
\(q_G=q_{\rm SI}c_G/10\), with \(c_G\) in cm/s. [Linked unit audit](../../test_output/gc_pic/B-13-20261201T073845Z-si-avx-unit-use.e4IRhV/README.md)

## Linked D28 evidence

The baseline campaign `test_output/gc_pic/GCV-24/20261130T092407Z-pre-d28-confirmed`
passed all four periodic layouts and bounded np1. Bounded np2, np4 and np8
failed on shared corners. At the physical vertex (4, 4, 4), the first
current component read by the bounded RHS changed from 0.8989538084040032
at np1 to 0.3243591229532665, 0.2211733803230245 and 0.1706296298170336.
The self mass coefficient changed from 0.01363639090345313 to
0.04320836141319472 and 0.02435220362608914 at np2 and np4. The faulty
exchange happened to give the correct mass coefficients at np8.

The production campaign `test_output/gc_pic/GCV-24/20261130T092621Z-d28-production`
passed all eight layouts. The largest absolute discrepancies against the
independent oracle were 5.10e-16 in current, 6.29e-18 in the stored mass
coefficient and 1.12e-16 in the assembled matrix coefficient. Direct
comparison with the one-rank counterpart gave maxima of 4.45e-16 for
current and 6.94e-18 for stored mass. The campaign summaries retain the
per-layout and per-interface data.

The fixed default nonperiodic deposit uses the existing corner boundary
manager to exchange Ĵ and M together. When the contributing rank and
receiving rank have (s) and (t) blocks sharing a corner, the (st)
messages contribute (1/(st)) of the source partial each. The manager
packs the local partials before it applies any received increments, so
the assembled corner is the sum of the original local partials. The
periodic solver uses its existing corner reduction.

The `const-field-bc` solar-wind comparison at four ranks completed in
`test_output/gc_pic/GCV-24/20261130T092457Z-solarwind-candidate`. Both
species outputs differ from the frozen pre-D28 reference. The comparison
files are in `np4/compare/`. The frozen reference requires the review
specified by D28.

The one-rank D28 replay in `test_output/gc_pic/GCV-24/d28-solarwind-np1.FYYNLu`
completed. All six electron and proton plot files match the same-input
baseline under `test_output/gc_pic/P-15.sc94Aq/const-field-np1/PT/plots/`
byte for byte.
