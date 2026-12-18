# Numerical tests leading to the lunar wind pilot

These cards use fixed synthetic **model inputs** for numerical verification.
The simulations have no observational inputs. Keep Gauss particle
relocation off. Use the production bounded-relative current in the
extended absorber runs and the boundary box comparison.

| Test | Method and comparison | Scope |
|---|---|---|
| Translating particle mesh | Periodic 1-D electrostatic particle solve with two live species. Compare the same relative trajectory in stationary and translating coordinates, across uniform and 2:1 charts. | Development of a current law. |
| Reciprocal field near the sphere | On two exported AMPS scalar charts, solve Poisson with live and retained charge and use the same potential interpolation for the mobile witness. Compare trilinear and recovered shapes. | Electrostatic feedback on exported charts. |
| Boundary return | Match a cold-plasma wave against independently advanced incident and reflected spectra. Measure domain-size sensitivity with the linked three-dimensional bounded wind. | The wave surrogate isolates the effect of prescribed walls. The two wind boxes measure the combined boundary and inlet effects. |
| Extended lunar absorber | Compare body-free and absorbing-sphere wind for native constrained ECSIM and composite nodal at 100 s. | Numerical wake and collection benchmark with the existing current law and field charge feedback off. |

## Translating mesh

The mesh moves at a constant speed U. A particle with laboratory velocity
v has coordinate velocity w = v − U, so its longitudinal physical current
through a grid cell uses w. Departing and arriving charge are deposited on
linear nodal hats. In each crossed cell the integral of the path current is
the signed length travelled multiplied by the represented charge and divided
by the cell width. The differences of these integrated currents give the
change in nodal charge, including at the periodic seam and the 2:1 interface.
Solve the longitudinal electric equation with a periodic potential and use
the spatially averaged path field and electric midpoint for the particle
impulse. The nonlinear orbit solve certifies the unpreconditioned equations.

The cold quiet launch uses an independently known two-species plasma
frequency and the exact midpoint phase. The moving launches score the
same initial relative state at U = 0 and 0.37, continuity, Gauss, Ampère,
and electric plus particle energy. An omitted-current control must trip the
continuity and Ampère checks. The stiff controls vary the nondimensional
time step through ωₚΔt = 7.5. The transverse Maxwell and boundary problems
have separate cards.

## Reciprocal sphere field

The archived shell potential supplies the physical field and its
Dirichlet trace. The test solves the independent finite-element
Poisson equation on the same scalar master nodes with a perturbation
from the particles. With scalar interpolation S, a charge q deposits
qS(x), and its force is evaluated from the gradient of the same
interpolated scalar potential. A discrete gradient gives the exact
change of that potential along a finite step. Independently integrate the
derivative of S to evaluate the transported charge. The work done on the
mobile marker equals minus the midpoint potential paired with that impulse.
The second marker follows a prescribed path to the shell. Track its
external work separately. At contact, convert its live charge to a
stationary retained source at the same position on the same rows.

The stale endpoint fault leaves the candidate's Poisson equation internally
consistent while violating the independent continuity and energy checks.
Evaluate physical force error on shared probes against the continuum dipole.
The launch uses a single dynamic witness, with no plasma inlet or outgoing
waves.

## Boundary comparison

The one-dimensional wave uses a centred staggered Maxwell update with
cold-plasma response. Its electric and current perturbations have an odd
extension at each pinned wall. An even extension for the tangential
magnetic field completes the initial data. The discrete Fourier reference
provides the outward packet and its reflected image at the same probe.
The 1% return screen is applied to each declared 65-unit window.

In the linked comparison, pass a final box scale of 1 or 2 to
`--bounded-wind -i`. Use `mixed-wind 16` for scale 1 and
`mixed-wind 32` for scale 2, followed by the step count, 0.1 s, `original`
and seed 8054. Both cases retain the 849 km exterior cells, the 424.5 km
refined cells and the same 6,792 km central patch, with snapshots in a
common centre-relative frame. The deterministic particle-load keys are
computed from the signed position on the common finest lattice. The
transverse coordinates similarly pair draws per inlet tile. The position
of the inlet plane changes with the box. Read the common-volume launch
comparison before interpreting collar differences. Twenty pushes provide
a short sensitivity screen. A physical open-wind qualification also
requires resolved return times, the planned duration and the application
error allocations.

## Extended absorber

Use the pinned executable and the decks from the 10 s reference
configuration. The side length is 13,584 km. Use the same central 2:1
patch, fine-weight loading, wind at 300 km/s, 1.5 nT guide field and
0.1 s step. The analytic sphere has radius 1,737.4 km and collects
particles at first contact. The trajectory store records signed charge
with no source from that store in Maxwell's equations. The planned
window is 1,000 steps. Score the per-step field histories, marker weight,
signed collected charge and interior particle census. Compare upstream,
flank and wake moments in fixed physical regions. The box crossing time
at the launch speed is 45.28 s. Quantities at 100 s support an
absorber comparison at one resolution and source law.

## Commands and evidence

Run from the AMPS root with one BLAS thread. The numerical references,
build hashes, four-rank MPI launchers and raw solver receipts are
recorded in the campaign directory.

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/usr/bin/python3 -B test/srcFastWave/oracle/p3_moving_coordinates_particles.py
/usr/bin/python3 -B test/srcFastWave/oracle/p3_sphere_live_recovery.py "$chart_dir"
/usr/bin/python3 -B test/srcFastWave/oracle/p3_wk_pinned_packet.py
/usr/bin/python3 -B test/srcFastWave/oracle/p3_lunar_campaign_score.py boundary "$campaign/boundary"
/usr/bin/python3 -B test/srcFastWave/oracle/p3_lunar_campaign_score.py absorber "$campaign/absorber"
```

## Bounded magnetic wake comparison

Run the bounded full-orbit NORM fixture with four MPI ranks and one
worker per rank on commit `3814d24`. Use the fixed 2:1 patch,
16-cubed base, comoving current and Gauss relocation off. Set
`reconstruction = level-local` with `boundary = prescribed`, and use
`boundary = x-min` for the paired outlet case. Pair the 100 s runs
at a timestep of 0.1 s. Check the true residual, both work defects,
physical leaf coverage, marker weight, signed impacts and interior
census. Compare velocities along the wind in the same physical outlet
region and normalize wake density by the incident density. The
box-doubling comparison holds the patch and cell widths fixed and runs
the body-free original population through 2 s.

For the population experiment, use seeds 8054–8057 at both eight and
16 markers per fine cell per species. Reuse the archived seed 8054
standard-population run. The fixture adapter writes a new header for
a private build. It preserves the first cohort's launch and inlet keys,
adds an independently sampled cohort, and halves represented weight
to keep initial mass and mean inlet flux fixed. Its output must
replace the wind fixture header in that **private source checkout**
before configuration. Set `RequestedParticleBufferLength=1200000`
for this build. The standard and denser builds use the same field
and mover kernels.

```sh
tools=test/srcFastWave/oracle
python3 -B "$tools/lunar_qualification_fine16.py" \
  test/srcGCUniformOscillation/bounded_wind_comparison.h /tmp/wind-fine16.h
```

For a new campaign, copy the bounded magnetic decks from
`input/test/ecsim-method` to the campaign directory. Put the revision
in its `revision` file and both local executables in `bin`, named
`amps` and `amps-fine16`. Launch each stream with a distinct set of
four local cores. After the initial D queue finishes and the 16-marker
smoke meets the linked limits, use `--population 16` for its second queue.

```sh
python3 -B "$tools/lunar_qualification_run.py" "$campaign" A "$cores_a"
python3 -B "$tools/lunar_qualification_run.py" "$campaign" B "$cores_b"
python3 -B "$tools/lunar_qualification_run.py" "$campaign" C "$cores_c"
python3 -B "$tools/lunar_qualification_run.py" "$campaign" D "$cores_d"
```

Replay the archived evidence from the repository root. The supplied
references are the native endpoint run with the combined magnetic
options and the external solver's 100 s regional history. This
comparison has no observational inputs.

```sh
campaign=test_output/gc_pic/lunar-qualification.RhVbtPxz
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B \
  test/srcFastWave/oracle/lunar_qualification_score.py "$campaign" \
  --native-reference test_output/gc_pic/bounded-magnetic.YapvSGaq/native-wind1000 \
  --external-summary test_output/gc_pic/lunar-wake-attribution.HfdSRLa6/analysis/external.json \
  | cmp - "$campaign/results.json"
```

The [campaign contract](../../test_output/gc_pic/lunar-qualification.RhVbtPxz/CONTRACT.md)
lists the four streams and their criteria. The evidence preserves the
private [build command](../../test_output/gc_pic/lunar-qualification.RhVbtPxz/build-fine16.sh),
per-case input and runtime records, and the [final scores](../../test_output/gc_pic/lunar-qualification.RhVbtPxz/results.json).
