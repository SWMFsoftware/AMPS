# GCV-19 boundary and deposit consistency

This driver verifies the Phase 2 WI-1 electric-field snapshot in host ECSIM.
Build either `input/test/gc-boundary-consistency-norm.input` or
`input/test/gc-boundary-consistency-si.input` in a separate AMPS build tree.
The production configuration uses a bounded Cartesian box, an 8³ uniform
mesh with 4³ cells per block, one GC electron species and one full-orbit
proton species. All physical parameters come from the supplied GCV-05 v3
case file. The driver loads 2³ markers per cell per species in the frozen
quiet lattice and assigns weight \(w = n h^3/8\). The nominal run spans 20
production time steps. The driver supports one and four MPI ranks.
The four-rank cases require the bounded assembly qualification GCV-24.

## Time levels and oracle

In transition n the solve consumes the most recently completed deposit.
A startup or topology change can replace the deposit before assembly.
The final deposit within `PIC::TimeStep()` belongs to transition n+1.
The read-only observer records the active deposit's generation at
assembly and attaches it to each mover's midpoint velocity record.
It also saves the raw and captured corner electric fields, centre magnetic
fields, solver residual, actual current/mass support of matrix and RHS,
and the field values immediately before and after each boundary callback.
GC and ion diagnostics run before relocation or deletion. The replay pairs
particles by emitting rank and native buffer index within each generation.
Shared electric field samples are checked bitwise before reconstruction.
The scorer uses every native copy of the deposited corner response for M1
and M3, allowing the existing numerical tolerance to cover differences in
the floating-point sum order of the D28 reduction.

The GCV-19 card specifies the quiet starting population in Inputs and
the contributing marker population at each consumed deposit in
Procedure and Metrics. See [Phase 2 design §3.7](../../src/pic/gyro/PHASE2_DESIGN.md).

The scorer requires a one-to-one marker/push match in each transition.
It independently predicts the population at the next deposit from the
open-box endpoints. It uses the GC R1 midpoint geometry and the same
recorded field levels as M2, including the exterior-predictor fallback.
For ions it advances with \(2\overline v-v^n\). The fixture's boundary
uncertainty band is \(\mathrm{EPS}/h=4.8828125\times10^{-8}\) cells, using
`MaxMeshRefinmentLevel=12` and the mesh's configured scale. A predictor
or endpoint within that band makes its trajectory classification
undecidable. The result records the smallest margin and expected counts.

The solver collects compact maxima for each of the eight field callbacks
by default in bounded GC builds. It samples the physical boundary corner
or centre buffers on the current rank. The relative change is
\(\max \lVert F_{\mathrm{after}}-F_{\mathrm{before}}\rVert_2 /
\max \lVert F\rVert_2\), where the denominator spans both levels. The
fixture reduces the two maxima independently and verifies them against
the full trace. The compact collector adds no MPI exchange. The trailing
availability flag in a `W` record identifies allocated field storage. The
test invokes the corner-B callback in a centre-B run with `called=1` and
`available=0`. Its three data placeholders must be zero, and its relative
change is undefined. Old archived compact records remain readable.

The optional B1 `--owned-e-callbacks` run writes the prescribed drive on
owned blocks. For each of the four E callbacks it captures the raw upper
x-face field independently from each allocated block, including ghost
blocks. The checker reconstructs the unique owner from the 2-by-2-by-2
block grid, requires all physical coordinates from that owner, and compares
all copied vectors bitwise. At four ranks the trace must contain routed
face, edge and vertex coordinates. The normal GCV-19 numerical criteria
also run. `U` records carry the stage, time step, origin block, its owner,
coordinate and actual field value.

The NORM FN/B1 runs at one and four ranks passed with 8,000 and 32,000
matching views across 20 steps. Restoring the previous bounded exchange
in a separate executable produced a stale copy on rank zero at the first
solved half-step callback. [Linked comparison](../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/boundary-FN-B1-owner-np4/result.json) · [Planted fault](../../test_output/gc_pic/phase2-gap-corrections.sKwCyQ/bounded-e-publication-negative/np4-control/result.json)

The runner retains its launcher and checker logs, the supplied build
identity, executable and input hashes, and the checker hash. It writes
`ERROR` for missing prerequisites, MPI failure or an unusable checker
result. A complete scored comparison keeps the checker's verdict.

`check.py` implements the following in code and solver units with the
proper conversions. It obtains the magnetic field by centre CIC with
discard and renormalization at the bounded face. It differences that
interpolant using the stated half-cell probes. The velocity oracle uses

```text
B* = B + (m v_parallel^n/q) curl b
E* = E^{n+theta,push} - (mu/q) grad |B|
v_parallel_bar = v_parallel^n + (q dt/2m) E*.B*/B*_parallel
V_bar = (v_parallel_bar B* + E* × b)/B*_parallel
      + (m/(q |B|² theta dt)) (I-bbᵀ)(E^{n+theta,push} - E^n)
```

The final term applies with polarization ON. For protons it solves
\(\bar v-\bar v\times t=u\), with \(t=q\Delta t B/(2m)\) and
\(u=v^n+(q\Delta t/(2m))E^{n+\theta,\mathrm{push}}\).
It deposits the midpoint currents with CIC shape weights. The L1
mode includes the option-E current of the GC dipoles
\(J_{M,c}=(c/V)\sum_p(-\mu_p w_p b_p)\times\nabla W_c(X_p)\).
The S₂ mode uses the cardinal quadratic basis and its analytic derivative
for the GC magnetic gather. At a face, each exterior centre weight and
its derivative are folded onto the reflected interior centre under D25.
The oracle deposits \(-\mu_p w_p b_p\) with the folded weights and applies
\(c C_1^T\) to those real-centre densities. \(C_1\) is the corner-to-centre
Faraday curl, so the field and magnetization work use adjoint operators.
Full-orbit ions keep their original L1 magnetic gather.

- M1 compares midpoint mover current plus the deposit's magnetization with
  the saved full corner response evaluated at the E field the push used.
- M2 compares the midpoint velocities with the kinematic oracle.
- M3 compares the saved response with an independent current deposit using
  the deposit-time magnetic field.
- M4 tests every corner snapshot against its raw E copy bit for bit.
- S1 compares the mover current with the actual current sampled by the
  assembled Ampère equation. Retained matrix columns add the increment
  from E at RHS evaluation to E saved at solver return. The prediction
  accounts for the imposed half-step field, lagged Neumann terms and
  magnetic field changes. Homogeneous constraint rows contribute only
  their solver residual.

The scorer takes the inclusive limit `1e-10` for M1–M3 and S1 prediction
closure. M1 is reported for B2. S1 is gated for FD/B0 and its nonuniform
N1 counterpart. A forward-error indicator uses field and current
magnitudes, with a ceiling of one tenth of the test tolerance. Campaign
qualification also requires the independently established per-fixture
bounds and predecessor runs in the [Phase 2 design](../../src/pic/gyro/PHASE2_DESIGN.md).
The bounded ECSIM assembly currently omits the three upper physical
corner planes. M1 and M3 include those corners, and S1 covers the
assembled Ampère rows.

B1 checks the time-dependent tangential E on both x faces, including
the runs whose solve uses Neumann rows. B2 checks that the changed centre
B actually has positive gather weight for at least one marker of each
species in every transition. N1 uses the declared quadratic centre B
and reports the change in M3 that analytically sampled corner B would
produce if trilinear interpolation were used for the dipole direction.

The first linked SI campaign exposed a boundary-column assembly error.
The mesh geometry was evaluated as `xmin + i*dx` with `xmin` in
metres and `dx` already in centimetres. The updated code uses mesh-unit
spacing for column classification and Gaussian spacing for the
differential operator. The failed campaign and build identities are
preserved in `test_output/gc_pic/GCV-19/wi1.moyX8C/`, along with the passing
one-step SI result in `si-geometry-first-smoke/`.

The first D28-integrated MPI smoke exposed a second issue. `UpdateE`
advances each cell's lower corner, while the old replace exchange sent
both the advanced value and stale upper-face replicas. Bounded GC runs
now propagate only the corners advanced by each owning block for the
current E buffer. Exterior upper planes retain the physical-boundary
callback convention. The original four-rank traces are preserved in
`20261130T094031Z-d28-smokes.RKSzeL/`.
The scorer independently replays
\(E^{n+1}=(E^{n+\theta}-(1-\theta)E^n)/\theta\) immediately before and
after the advance. It checks every advanced corner against the expected
value, then checks the untouched exterior planes. This detects a wrong
value shared by all replicas as well as a replica disagreement. The
owner-copy candidate passed all 24 short runs in NORM and SI at one and
four ranks. See `20261130T094804Z-compact-owner-smokes.m6Hus6/`.

The steady-count check in the first 20-step replay reported ERROR after
physical electron escape in N1 and C2. The full campaign retains those
original results and writes the count-aware replay in a separate result
file. The snapshot, current, and velocity tolerances are unchanged.

The 20-step runs also exposed stale magnetic data in four-rank C3 FN
and FM fixtures. The R1 predictor entered an allocated neighbor block
and sampled beyond the one-centre-plane send mask. In an SI FN/B1
witness, reconstructing the old mask from the fields reproduced 77
affected endpoints to \(2.1\times10^{-15}\) cells. The bounded GC
exchange now copies both magnetic time levels at all real centres in
each routed block. In that witness the maximum endpoint error fell
from 0.0708 cells to \(2.4\times10^{-15}\) cells. All eight failed
20-step cases passed when replayed with the repair, as did the two
four-rank C1 FD/B0 controls. See
`test_output/gc_pic/GCV-19/20261130T103756Z-transport-halo-recheck.NTSrfS/`.

The 164 planned cases have passing evidence across the staged L1
builds. The original campaign preserves its 156 passes and eight
production failures after scorer replay. The later build covers the eight
exact replays and the two controls. The strong C3 driven and Neumann
fixtures exercise the nonrelativistic discrete arithmetic, including
SI parallel speeds above the physical regime of that model. The
checked halo coverage is the allocated face, edge and corner block
layer of the uniform fixture.

The complete L1 replay on one archived production source snapshot passed
all 164 cases. It scored 3,120 numerical transitions and detected all eight
typed \(\theta\) rejections. All electric snapshots matched exactly. Across
the gated cases the maximum M1, M2, M3 and S1 prediction closure were
\(9.95\times10^{-16}\), \(1.10\times10^{-15}\), \(1.02\times10^{-15}\), and
\(2.19\times10^{-15}\), respectively. The smallest recorded face margin
was \(2.80\times10^{-7}\) cells, above the \(4.88\times10^{-8}\) cell band.
The build receipts, source archive, input manifests and result summary are
in `test_output/gc_pic/GCV-19/20261130T214352Z-same-source.CxeoAW/`.

The bounded SI S₂ variant passed a separate four-rank magnetic
exchange witness. Over ten steps, all 20,480 rank-local centre views
matched the owner's two magnetic time levels bit for bit. The test
also checked the in-domain centre aliases used at each allocated
block's outer faces, edges, and corners. The owner fields changed
in 2,160 deep-centre records. The witness qualifies this exchange
in the uniform box. The S₂ current-oracle qualification has its own
fixture and acceptance procedure. See
`test_output/gc_pic/GCV-19/20261130T104421Z-s2-bounded-witness.6pl7Dg/`.

### Bounded S₂ current-oracle checks

The supporting S₂ campaign used the same boundary production source
snapshot as the same-source L1 campaign. It ran eight 20-step cases
selected before scoring. The N1 field ran in SI and NORM at one and
four ranks. FD/B0 at \(\theta=1\) and C3 FN/B1 ran in both unit systems
at four ranks. All eight passed the existing \(10^{-10}\) checks, with
exact snapshots. The largest M1, M2, M3 and S1 prediction closure values
were \(7.38\times10^{-16}\), \(6.70\times10^{-16}\),
\(6.82\times10^{-16}\), and \(1.21\times10^{-15}\), respectively.
The oracle's affine-field and discrete curl work controls matched
their exact values. See
`test_output/gc_pic/GCV-19/20261130T215615Z-s2-oracle.DCq4tW/`.
These runs establish supporting cross-rank evidence in the uniform box.
The full S₂ matrix and the scope of deeper predictor reach remain open.

The maintained runner passed linked N1, FN/B1 and B2 cases and an S₂
typed \(\theta\) rejection. The default L1 control reproduced all four
rank traces and its result file byte for byte. A wrong executable and
a wrong trace mode both returned the expected errors. See
`test_output/gc_pic/GCV-19/20261130T220949Z-s2-maintained-rebuilt.qiJIxf/summary.json`.

## Running a case

```sh
python3 test/srcGCBoundaryConsistency/run_gcv19.py /absolute/path/to/amps \
  test/srcGCUniformOscillation/gcv05v3_params_norm_c1.txt new-output-dir \
  --build-identity /absolute/path/to/build-manifest.txt --theta 1 --ranks 4
```

To run S₂, configure the fixture with
`define _PIC_GC_BM_PAIR_MODE_ _PIC_GC_BM_PAIR_MODE__S2_CENTRE_` in
its private AMPS build and pass `--magnetic-pair s2` to the runner.
The driver checks this request against the compiled mode and includes
the actual mode in each S₂ rank trace. The checker rejects a mismatched
trace. For a direct S₂ trace replay, pass `--magnetic-pair s2` to
`check.py` as well. The default L1 route retains the original trace
format and accepts the saved Phase 2 WI-1 traces.

The runner records inputs, binary and build-identity hashes, the MPI layout,
logs, raw diagnostic traces and `result.json` in a new directory. The supplied
build identity records the revision and dirty diff hash, compiler, linked
libraries and the AMPS build configuration. Provide the prescribed
independent electric field scale times \(10^{-3}\) as `--drive-amplitude`
in code units for B1. To exercise the stale-generation detector, run
`check.py ... --shift-deposit` on a driven output. Use
`--expect-theta-rejection` with the two binary64 values just beyond the
approved endpoint values to check the production range guard.
To replay just the electric advance from an existing output, run
`check.py TRACE... RESULT --electric-advance-only` with the traces in
ascending rank order.
## Phase 2 native restart layout probe

In a separate NORM/S₂ test build, enable `_PIC_GC_INLET_MODE_` and
`_PIC_GC_MARKER_ID_MODE_` and compile with `-DAMPS_GC_RESTART_LAYOUT_PROBE`.
Use the regular NORM N1 parameter file and `GCV19_MAGNETIC_PAIR=s2`.
`AMPS_GC_RESTART_PADDING=after AMPS_GC_RESTART_ACTION=write` writes the
native checkpoint and compares restored IDs and physical marker state
bitwise. Separate `count` and `read` actions with the same padding must
also succeed. Run both actions again with `AMPS_GC_RESTART_PADDING=before`.
This moves otherwise unrelated application storage before the D36 and
D37 fields. Verify the printed record length stays equal and both
native entry points give `GC particle restart IncompatibleLayout`.
Run on one and four ranks with fresh output directories. The probe uses
the same native checkpoint and reader as production.

## Phase 2 inlet pre-step surface probe

Build a separate bounded NORM/S₂ host configuration with
`_PIC_GC_INLET_MODE_` enabled and `-DAMPS_GC_INLET_SURFACE_PROBE`.
Run `AMPS_GC_INLET_SURFACE_MODE=hit` and `miss` in fresh one-rank
directories with the NORM N1 parameter file. The test uses the production
inlet, particle exchange, owner validation and deposit. The hit starts at
the low x face and intersects a sphere at the first point on the chord.
It requires one absorbing callback, the inlet-stage charge, energy and
momentum, and zero deposited markers. The displaced miss requires one
accepted deposit and no surface loss. The prescribed levels match at
static admission. The instrumented hit sets the unused `B^n=1/2` after
the crossing record, and the miss does so after the accepted verdict.
The contact and deposit must still use `B^{n+1}=1` along x.
