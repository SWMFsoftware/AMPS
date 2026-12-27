# Round 5 verification figures

On 25 December 2026 the [figure script](tool/goce_publication_round5_verification.py)
recomputed the plotted residuals and intervals from five checksummed
tables. The source tables come from the archived analytical and
cross-code benchmarks. These figures reuse those trajectories.

## Seven-species plate

![Plate drag checks](../test_output/srcOrbiter/goce-publication-r5-verification-20261225/slab-drag-checks.png)

Each point gives the signed difference between the AMPS drag and the
independent steady panel integral, divided by the native standard
error. Positive drag follows the bulk gas velocity. The incidence
angle is measured from the inward normal to the broad face. Within
each angle, the horizontal offsets distinguish the eight seeds.
The atomic O and total drag from one seed share the oxygen impacts.
Dashed lines mark the original ±1.959963984540054 limits.

The two wall laws, four angles and three oxygen speed ratios give
24 cells. Among the 192 trajectories, 182 passed and 10 failed.
Five atomic O drag residuals were below the lower limit and five
mixture drag residuals exceeded the upper limit. All scored
Cartesian checks passed. The registered tests of the intermediate
speed ratio yielded Holm-adjusted p values of 0.80930 for signed
location and 0.84223 for increased dispersion. Their outcome leaves
the proposed speed dependence unresolved. The within-run drag
limits apply pointwise.

[Original design](GOCE_PUBLICATION_ROUND2_SLAB.md)
· [Force and count analysis](GOCE_PUBLICATION_ROUND3_SLAB.md)
· [Source records](../test_output/srcOrbiter/goce-publication-r3b-20261224/final/runs.csv)
· [Failed checks](../test_output/srcOrbiter/goce-publication-r3b-20261224/final/failed-gates.csv)
· [Portable table](../test_output/srcOrbiter/goce-publication-r5-verification-20261225/slab-drag-checks.csv)
· [Vector artwork](../test_output/srcOrbiter/goce-publication-r5-verification-20261225/slab-drag-checks.eps)

## Controlled spacecraft comparison

![Time-step benchmark](../test_output/srcOrbiter/goce-publication-r5-verification-20261225/spacecraft-time-step.png)

Panel (a) shows the drag of the 300-facet GOCE surface in pure
atomic oxygen at speed ratio 10. The gas temperature was 293 K
and the CLL wall temperature was 300 K. Coarse and fine steps were
4.809761 and 2.404881 µs at matched statistical weight and physical
exposure. Circles show three-window means from individual
trajectories. Diamonds and bars give the ensemble means and pointwise
95% Student intervals over eight independent trajectories per
solver and step. Panel (b) uses pointwise 95% Welch intervals for
differences of independent ensemble means.

| Drag contrast | Estimate (µN) | Pointwise 95% interval (µN) |
| --- | ---: | ---: |
| AMPS fine minus coarse | −0.01518 | [−0.60134, +0.57097] |
| SPARTA fine minus coarse | −0.23959 | [−0.61172, +0.13254] |
| AMPS minus SPARTA at coarse step | −0.17119 | [−0.71973, +0.37736] |
| AMPS minus SPARTA at fine step | +0.05322 | [−0.38670, +0.49315] |

The matched comparison used the separately qualified SPARTA inlet
with the Mersenne Twister generator for the face emission loop.
The original four-seed SPARTA slab check failed with the original
emitter. Its separate 512-seed repeat gave a drag residual of
+0.02983 µN [+0.00671, +0.05295] against the analytical integral.
The spacecraft contrasts above apply to the subsequent controlled
inlet experiment and one CLL state. A single halving of the time
step leaves the convergence order and zero-step limit unresolved.

[SPARTA inlet and slab qualification](GOCE_COMMON_FORCE_SPEED.md)
· [Matched physical exposure](GOCE_TIME_STEP_REFINEMENT.md)
· [Coarse comparisons](../test_output/srcOrbiter/goce-publication-r3c-mt-20261224/report/contrasts.csv)
· [Refinement comparisons](../test_output/srcOrbiter/goce-publication-r4c-time-step-20261224/contrasts.csv)
· [Trajectory records](../test_output/srcOrbiter/goce-publication-r4c-time-step-20261224/trajectories.csv)
· [Portable table](../test_output/srcOrbiter/goce-publication-r5-verification-20261225/spacecraft-time-step.csv)
· [Vector artwork](../test_output/srcOrbiter/goce-publication-r5-verification-20261225/spacecraft-time-step.eps)

## Reproduction

The following commands run from the AMPS root. They require Python 3,
NumPy, SciPy, Matplotlib and Poppler's `pdftops`. The second command
uses only the plotting script and two CSV files from the first command.

```bash
out=test_output/srcOrbiter/goce-publication-r5-verification-20261225
script=srcOrbiter/tool/goce_publication_round5_verification.py
/usr/bin/python3 -B "$script" "$out"
/usr/bin/python3 -B "$script" "$out/portable" --plot-from "$out"
```

Both modes reproduced the two tables and six graphic files byte for
byte on the development host. Missing trajectories and altered slab
decisions were rejected. Both 6.5-inch-wide figures use vector PDF
and EPS with embedded fonts and 600 dpi PNG (3900 × 2730 and
3900 × 2640 pixels). The EPS files were rendered with Ghostscript
to verify signs, labels, ranges and marker placement. Poppler
conversion preserves the minus signs that the local Matplotlib
3.1.2 Type 42 EPS backend rendered as missing glyphs.
