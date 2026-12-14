# P3 uniform absorbing sphere development tests

These tests exercise the full-orbit laboratory-current ECSIM simulation,
the absorbing sphere callback and the position-only Gauss correction. They
use the uniform padded `[0,16]^3` fixture in the
[Uniform pilot and charge-history equations](../../src/pic/ecsim/README.md#measuring-one-gauss-correction-in-the-bounded-sphere-pilot).
The normalized cell width is 1/2. The stationary sphere has centre
(8.125, 7.875, 8.125) and radius 1.0625. Mobile charge and charge retained
at impacts are separate arrays. The physical mover remains responsible for
collection, energy and momentum. Numerical relocation changes positions
after the physical push and charge retention, while leaving marker
velocities, represented numbers and the completed impact count fixed.

## Configuration

The diagnostic is entered by the bounded GCUniformOscillation build
configured with the effective `fo-gauss-bounded.input` and
`BlockCells=8,8,8`. It requires the full-orbit Lapenta2017 mover and
Gaussian NORM. Each MPI rank reads the same launch and runtime input.

```text
#begin gauss_relocation: ecsim
  method = bounded-fit
  movable_species = electrons-and-ions
  passes = 1
  eta = 0.5
  cadence = 0.125
  max_cell_fraction = 0.015625
  level_policy = uniform
  budget_file = budget.txt
#end gauss_relocation
```

```sh
OMP_NUM_THREADS=1 mpiexec -n 4 /absolute/build/amps \
  --fo-charge-cloud sphere relocate-box /absolute/packet.txt 128 trace \
  --settings /absolute/run/runtime.in
```

Run each arm in a separate output directory. For the correction-OFF
control use the `native` mode with the same geometry, packet, timestep
and solve caps. It accepts an omitted settings file or a block with only
`method = off`. The historical `relocate-box` syntax with one scalar
budget argument keeps its original electron-only configuration.

`movable_species` chooses `electrons`, `ions` or
`electrons-and-ions`. The parser resolves these names through the
driver's physical species map. The uniform driver accepts one or three
passes. Use three for a paired live comparison after a frozen-state
endpoint rescue has passed. An extra scratch fit opens only after the
one-pass endpoint fails material admission despite a legal segment and
an admissible original tangent. Each fit re-deposits charge and rebuilds
the Jacobian at the last complete trial endpoint. The total shift stays
in the original displacement box. Each proposal must pass the original
tangent and the actual re-deposit at its tested scale. The first passing
endpoint commits once. A full-box certificate for the original tangent
is conclusive for that event. Cadence
uses normalized physical time and must be an integer number of pushes.
The development packet accepts timesteps 1/8 and 1/16. Set
`max_cell_fraction` to 1/64 or 1/128 as a finite decimal. The cap is on
each displacement component relative to the particle's original physical
endpoint. The matched frequent strength 0.4385857157145715 has the same
unforced decay over two pushes as strength 0.5 every second push. Use the
other prespecified strengths 0.25 and 0.125 for the amplitude study.

The experiment runner hashes an immutable calibration record and the
consumed scalar budget file. Calibrate from OFF seeds 203 and 307 for
each timestep, cadence and strength using the full domain. The reported
allowance is 0.1 times the largest paired stepwise request difference
in volume norm divided by the square root of two. The budget stays in
units of density times the square root of volume. The driver resolves a
relative budget path from the runtime file directory. The legacy scalar
does not itself carry provenance. The recorded calibration and launcher
manifest supply that information for this campaign.

## Cutoff runs and single-event persistence

Use the same input block and add `last_correction_event = 1` to allow
only the first opportunity. The index is inclusive and counts scheduled
opportunities even if the fit is refused. With cadence two pushes, the
cut at opportunity one allows push 2 and first suppresses push 4. The
cutoff must fall within the requested run. Use the explicit OFF control
for a zero-event run. The driver compares settings and calibration
contents across ranks before setup. On later scheduled pushes the
request and support are recorded with status `cutoff-suppressed`. Charge
history, Maxwell and the physical particle step continue at their normal
cadence.

Run the reviewed development campaign from the AMPS root with the
previous seed packets and calibrated inputs. Use a fresh directory for
the new results.

```sh
archive=test_output/gc_pic/p3-relocation.Dg0tXDVR
runs=/absolute/new-results
/usr/bin/python3 -B test/srcGCUniformOscillation/oracle/fo_p3_persistence.py run \
  --binary /absolute/build/amps --archive "$archive" --output "$runs" \
  --jobs 4 --refused-control
/usr/bin/python3 -B test/srcGCUniformOscillation/oracle/fo_p3_persistence.py score \
  --output "$runs"
```

The launcher copies the selected runtime options and budget from their
original cases, changes only the planned intervention, and hashes closed
raw files after each run. It uses one OpenMP thread per rank. The scorer
tests the cutoff receipt against the planned event, verifies the shared
prefix and checks the re-deposited shift before normalizing any
projection. The refused-event control must supply zero displacement.
The full ON comparison and the two adjacent-cutoff differences serve
different measurements. The equations are in the field solver manual.
[Cutoff and charge-history equations](../../src/pic/ecsim/README.md#measuring-one-gauss-correction-in-the-bounded-sphere-pilot)

## Numerical checks

The local correction forms the signed density Jacobian of the actual
cell-centre CIC deposit. Its entry in centre row i and particle coordinate
d is `J[i,pd] = Q_p * dS_i(x_p)/dx_d / V_i`. Represented signed charge
includes the marker weight. Each selected species contributes its own
columns and keeps its own sign. The solver restricts particle coordinates
to a box and preserves the sphere exclusions. Original tangent and exact
re-deposit must both satisfy the smaller of the 5% relative limit and the
independent absolute allowance. The trial also needs a resolved merit
decrease, safe geometry and a post-exchange deposit that agrees within the
existing error enclosure.

On every physical push the old plasma slot must equal the final plasma
deposit from the preceding push. The old retained slot must likewise
equal the preceding final retained density, including impacts. Those
copies can be compared bit for bit in the same MPI run. The linked
observer checks both arrays before the stride return. The scorer derives
the cell divergence from the four corner values on each face, independently
re-deposits charge on every physical push, verifies the driven history
recurrence, checks species and cap, and measures the effect on the full
and active residual. Activity is judged separately
over the entire run and over the common supplied interval.

`oracle/fo_p3_operator.cpp` calls the production tangent solver on eight
small operator fixtures and the frozen external compact state. The
independent Python evaluator differentiates exact rational deposits
within each shape piece. It compares signed columns, row-space action
and the returned displacement with a dense solve. It also requires the
sign, missing-species, stale-shape and multiplier fault controls to be
detectable before accepting a parity result.

`oracle/fo_p3_pilot.py` replays saved states and scores live runs. It
tracks occupied, eligible, entering, returning, sparse and continuously
supported rows. The box-envelope diagnostic widens the set of possible
charge changes by letting each row choose an independent endpoint. A
large excluded norm can establish infeasibility. A small lower bound
gives no feasibility certificate. Leaving out newly supported or sparse
rows is an offline diagnostic and has no effect on live admission.

The development comparison uses seeds 4101 and 4103. Both OFF forecasts
precede the six single-pass A3 ON trajectories. A four-rank 128-push
trajectory can use hundreds of megabytes for its immutable full trace.
The existing 128-event, 32-genuine-request and half-accepted exposure
rules still apply. A completed trajectory with insufficient exposure
leaves efficacy SKIPPED. These cards contain no observational verdict.
