# Conditional piston runs for the C35/45 apex

Two LASCO interpretations provide candidate ejecta contact positions.
The runs prescribe each candidate contact and let the AMPS Lagrangian
piston solver predict the compression and downstream plasma. Treating an
optical candidate as the material contact is an assumption of this
experiment. Both paths start with ambient plasma only at the fitted
anchor. The calculation covers the following 64.35 minutes and has no
earlier swept material. It provides no physical admission of the shock,
downstream solution or observer connection.

## Inputs and model

| Approximate solar time on 14 July 2000 | Lower contact, solar radii | Upper contact, solar radii | Optical lineage |
|---|---:|---:|---|
| 11:33:43.337 | 15.77725 | 15.77725 | Common fitted C35/45 anchor |
| 12:09:21.759 | 19.125 | 23.7125 | Midpoints of the two-method lower interval and the full-circle higher interval, respectively |
| 12:38:04.302 | 23.775 | 30.4875 | Same two methods at the next frame |

The times are on the Sun-centre light-time convention used by the
optical reconstruction. The time origin, reception timestamps,
candidate intervals, source digests and ambient constants are
bound in the [run design](bastille_moving_shock/candidate_piston_v1.json).
See the [full-circle screen](../../test/event_2000_07_14/LASCO_FULL_CIRCLE.md)
and [combined optical analysis](BASTILLE_FRONT_AND_SHEATH_DEVELOPMENT.md)
for the identification limits. The paths are separate hypotheses using
the same anchor. Their two radii in any exposure are not jointly
identified bounding surfaces of a sheath.

The calculation follows the C35/45 apex direction on a radial material
column with a moving impermeable piston and a comoving distant outer
face. Both contact interpolants have continuous position and speed.
The initial derivative equals the ambient speed, 600 km/s. The slope
at the middle image is the harmonic mean of the adjacent contact
secants and the final derivative is the final secant. The interpolation
rejects any intervening reversal. These choices avoid an instantaneous
change in velocity at initialization and are not independent
measurements of contact acceleration.

The controlled ambient has radial field, electron density and total
thermal pressure proportional to radius to the power −2, with
constant outward speed. The reference normalization and electron,
proton and alpha temperatures come from the archived conditional
coronal deck. For this test the field normalization is applied
entirely to the radial component. Using the steady radial solution,
a fixed Eulerian acceleration balances the ambient pressure
gradient and a fixed heating law balances the ambient expansion.
The solver applies those sources also to disturbed material and
records their work. The flux tube does not model Parker obliquity,
transverse transport, coronal topology, or a separate ejecta
thermodynamic state. The factor-two density variant keeps temperature
and field fixed. It scales both density and pressure, so the
gas-dynamic motion stays the same while the Alfvén speed and
fast-shock admission change. This isolates one dependence and does
not span all ambient uncertainty.

The production solver evolves mass, momentum and energy on radial
spherical cells. Each case covers 320 or 640 cells. The independent
diagnostic checks the fixed mass of the complete material column.
It also reconciles the volume enclosed by the numerical shock centroid
with the ambient mass it swept after the first locally supported
sampled cut. The ledger uses the actual centroid displacement relative
to the wind, includes the contact as an impermeable material boundary,
and restarts the diagnostic after a support gap. The sampled cut
anchors are derived from the evolved cells, so closure is conditional
on those model states. No unknown event prehistory enters as zero.
See the [mass audit](BASTILLE_SHEATH_MASS_AUDIT.md).

## Results

Nominal density and 640 cells. The observed inputs are optical contact
hypotheses, and both forward shocks in the table are calculated.

| Contact history | Shock at 12:09 solar UTC, solar radii | Shock at 12:38 solar UTC, solar radii | Final shock speed, km/s | Final sampled density ratio | Ideal local gas jump at final speed | Final relative mass residual |
|---|---:|---:|---:|---:|---:|---:|
| Lower | 19.452 | 24.768 | 2,482 | 4.1950 | 3.9715 | 0.00650% |
| Upper | 25.452 | 34.580 | 3,306 | 4.0289 | 3.9862 | 0.00274% |

At the final exposure the standoffs are about 0.99 and 4.09 solar
radii, respectively. The first endpoint is smaller than the rival
upper optical radius near 30.49 solar radii. Treating the upper
radius as a contact drives an outer compression beyond it. Under
these assumptions the solver does not support the interpretation
that the lower and upper candidate ridges are the contact and
shock of one piston history. This result is conditional on the
ambient, interpolation, absence of initial disturbed material
and radial geometry. It does not rule out that physical association.

At the final time the lower model's sampled density pair is about
194 and 814 electrons per cubic centimetre, and the upper model's
pair is about 101 and 406. These values come from plateau averages
on opposite sides of a resolved grid transition. Both ratios exceed
the local adiabatic strong-shock limit of 4 under this parallel-field
gas reduction. The finer grid moves the ratios toward the independent
ideal values. That trend does not identify how much of the discrepancy
comes from numerical diffusion, gradients across the extraction windows,
or transient thermal sources. Using the independently computed ideal
jump as a replacement would mask this failure in the readback. The
raw ratios, ideal diagnostics and profiles remain in the evidence.

Across the eight histories the 280 sampled rows contain zero eligible
radio density pairs. The export blanks densities wherever the
compression exceeds the ideal limit, a distinct compression zone or
two-sided plateaus are unresolved, or the upstream super-fast and
downstream characteristic inequalities fail. The mass audit can
reconcile material inventory across a numerically detected centroid
even when its plasma cannot be used as a physical shock jump.
The observation and event admission status is **SKIP**.

A physical candidate then needs the same supported shock and contact
through the interval, the swept inventory before the anchor, pressure
and field along the relevant changed tube, and an independently
resolved ray or MHD patch. The one-ray result cannot determine the
shock region emitting type-II radiation.

## Shock-state readback at a common radius

The follow-up reran the two contact histories and two density scales at
320, 640 and 1,280 cells. It used the original radial physics and viscosity.
At each follow-up image cut, separately fit the primitive states outside
the detected artificial-viscosity zone. In spherical cells, remove the
exact volume average of the reference radial factor `(R_sh/r)^2` from
the density and pressure before fitting. Fit linear, one-sided limits
at the same shock radius as that used for the radial field and flow.
The two stencils use four adjacent cells and six cells with a one-cell
gap, respectively. A missing stencil or unresolved compression leaves
an explicit gap.

The independent speed comes from differentiating the centroid positions
at three adjacent cuts, including a backward derivative at the final
cut. The receipt keeps both raw secant speeds. It compares this speed
with the speed implied by the two mass-flux states. It also reports
the mass, normal momentum, energy and radial field jumps and the
characteristic checks separately. The analytic check uses an exact
Mach-three gas shock with radial gradients that make the displaced
cell-average ratio exceed four while the one-sided limits recover three.
The event readback uses the gas jump only as a reference for the
pressure, density and velocity relations. Every fitted value is left
unchanged by the comparison.

Nominal density at the final 12:38:04 solar UTC cut.

| Contact | Cells | Displaced mean | Four cells | Six cells with gap |
|---|---:|---:|---:|---:|
| Lower | 320 | 4.342 | 4.002 | 4.071 |
| Lower | 640 | 4.195 | 4.022 | 3.980 |
| Lower | 1,280 | 4.110 | 3.923 | 4.065 |
| Upper | 320 | 4.070 | 4.023 | 4.055 |
| Upper | 640 | 4.029 | 4.044 | 3.982 |
| Upper | 1,280 | 4.014 | 4.013 | 3.907 |

The strong-shock ceiling is four. At 1,280 cells the two stencils lie
on opposite sides of that ceiling for both histories. The corresponding
absolute mass-flux residuals are **1.72–8.09%** and **3.14–6.29%**. The
centroid speeds are 2,538 and 3,346 km/s, giving ideal gas compressions
of 3.973 and 3.987. A factor-of-two reduction in the time-step bound at
1,280 cells changes the fit by at most 0.000068 in compression and the
centroid speed by at most 0.039 km/s across both epochs and density
scales. The remaining spread is associated with spatial shock capture,
choice of stencil and the definition of the captured centroid. This
test gives no basis for attributing the full spread to a solver error
or for choosing the stencil that places a fit below four. The readback
remains diagnostic. Event admission stays **SKIP**.

~~~sh
p=srcSEP/validation/physics/bastille_moving_shock
out=$(mktemp -d test_output/srcSEP/bastille-piston-readback.XXXXXXXX)
/usr/bin/python3 -B "$p/run_candidate_piston.py" "$out/spatial" --readback-refinement
/usr/bin/python3 -B "$p/run_shock_state_readback.py" "$out/spatial-analysis" --piston "$out/spatial"
/usr/bin/python3 -B "$p/run_candidate_piston.py" "$out/time" --readback-refinement --half-cfl
/usr/bin/python3 -B "$p/run_shock_state_readback.py" "$out/time-analysis" --piston "$out/time"
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --output-dir "$out/registered" --only bastille-piston-shock-readback
~~~

[Spatial readback and source hashes](../../../test_output/srcSEP/bastille-shock-state-20261217-spatial-final/shock-readback.json) ·
[Fixed-grid time-step sensitivity](../../../test_output/srcSEP/bastille-shock-state-20261217-half-cfl-final/shock-readback.json)

## Reproduction and evidence

~~~sh
/usr/bin/python3 -B srcSEP/validation/physics/bastille_moving_shock/run_candidate_piston.py \
  test_output/srcSEP/bastille-candidate-piston/replay
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --only bastille-candidate-piston --output-dir test_output/srcSEP/bastille-piston-check-replay
~~~

- [Campaign receipt with source and input hashes](../../../test_output/srcSEP/bastille-candidate-piston/final/receipt.json)
- [Figure with trajectories, compression and profiles](../../../test_output/srcSEP/bastille-candidate-piston/final/candidate-piston.png)
- [Radio input with explicit support flags](../../../test_output/srcSEP/bastille-candidate-piston/final/radio-density.csv)
- [Nominal lower-contact final plasma profiles](../../../test_output/srcSEP/bastille-candidate-piston/final/lower-contact-density1-n640/profiles.csv)
- [Nominal upper-contact final plasma profiles](../../../test_output/srcSEP/bastille-candidate-piston/final/upper-contact-density1-n640/profiles.csv)
- [Registered numerical verification](../../../test_output/srcSEP/bastille-candidate-piston/registered/run_all_test.json)
