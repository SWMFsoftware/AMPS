# Tracking radial compressions in the Bastille Day piston histories

The earlier-start radial piston experiment carries a swept sheath into the
64-minute continuation. It can develop two separated regions of artificial
viscosity. The original timeline records only the outermost centroid when
more than one region is present. The new diagnostic follows each region
and evaluates its own local discontinuity on both the carried and reset
histories. The input boundary remains a conditional optical contact and
the plasma remains a radial model.

## Association and local readback

1. Group contiguous cells with artificial pressure divided by total
   pressure greater than 0.02. The independent analysis verifies that the
   compact zone export includes every such group and gives its
   artificial-pressure-weighted centroid. Cells, zones and the original
   timeline must agree at every recorded cut, including an explicit
   zero-zone reset at the join.
2. Compare the edges of each zone with those at the next cut in the same
   arm. Test interval reach with radial speeds of 4,000 and 6,000 km/s in
   either direction. A link must be mutually unique at the wider bound
   and admissible at the narrower bound. These bounds are data
   association choices. They do not bound unresolved acceleration
   between saved cuts. A split, merger or missing cut can terminate a
   segment. Candidate predecessor indices remain in the output.
3. Estimate the heliocentric centroid speed from three cuts in the
   accepted track using a local quadratic. Retain its two secants
   and use all three speeds in the consistency screen. A short track
   supplies positions and profiles with no inferred speed.
4. Read the upstream and downstream limits at the same radius. Use
   four adjacent quiet cells and, separately, six cells with a one-cell
   gap. Neither stencil can cross the domain edge or another
   compression. Account for the spherical radial profile when
   extrapolating density, pressure and radial field.
5. Assign the upstream side from throughgoing flow in the moving shock
   frame. A region can propagate inward relative to its neighbouring
   plasma while its heliocentric radius increases. For a normal field
   and purely radial flow, the fast characteristic is the larger of
   the local sound and Alfvén speeds. Record the upstream and
   downstream sonic, Alfvén and fast Mach numbers. The entropy proxy
   is `ln(p2/p1) − gamma ln(rho2/rho1)`.
6. A cut is tagged `consistent_radial_fast_shock` when both stencils
   and all speed estimates agree on the upstream side, admit the
   parallel fast characteristics, show positive entropy production
   and obey the ideal-gas compression bound. The signed mass,
   normal momentum, energy and normal magnetic-field residuals
   must each have magnitude at most 5% relative to the larger
   flux operand. This is an engineering diagnostic for finite-width
   compression profiles. It supplies no independent observation or
   bound on unresolved transverse fields. A failure retains its
   measured quantities and explicit classification.

The JSON reports both one-sided states in SI in the heliocentric radial
basis. The shock-frame jump results list the designated upstream and
positive-throughgoing-flow orientation. The centroid speed, secants and
mass-derived speed are retained in the heliocentric basis. State-fit
scatter and velocity-stencil variation are descriptive sensitivities.

## Results

The four campaigns cover 16 case pairs and record 1,927 compression
readbacks across both arms. The conditional fast-shock screen passes 99
of these region readbacks. Adjacent cuts and different trial speeds share a model
history and do not provide independent evidence.

| Nominal carried region at 12:38:04 solar UTC | Cells | Radius, solar radii | Centroid speed, km/s | Density ratio across stencils | Largest relative jump residual | Outcome |
|---|---:|---:|---:|---:|---:|---|
| Lower contact, outer region | 1,280 | 32.078 | 2,167 | 3.933–4.016 | 4.30% | Compression limit unresolved |
| Lower contact, outer region | 2,560 | 32.081 | 2,168 | 3.950–3.997 | 3.88% | Consistent on this cut |
| Lower contact, inner region | 1,280 | 24.726 | 2,559 | 2.683–2.786 | 5.47% | Jump residual |
| Lower contact, inner region | 2,560 | 24.724 | 2,568 | 2.725–2.776 | 9.08% | Jump residual |
| Upper contact, merged region | 1,280 | 33.355 | 3,171 | 3.980–4.051 | 4.79% | Compression limit unresolved |
| Upper contact, merged region | 2,560 | 33.356 | 3,184 | 3.943–4.082 | 6.70% | Compression limit unresolved |

In the nominal 2,560-cell lower history, the outer compression links
through 60 cuts beginning at 10:46:52 solar UTC. Its first post-join
state already carries the earlier sheath. The separate inner track
links through 22 cuts beginning at 11:58:52. The outer region passes
the radial shock screen at five cuts and the inner at three. These
include gaps in eligibility. Terminal outer radius, speed and local
jump results remain unchanged to the precision reported above when
changing the contact speed at the first post-join knot by factors
0.75 and 1.25. The inner region then spans 24.706–24.863 solar radii
and 2,419–2,702 km/s at the final cut. Only the 0.75 trial passes
the complete screen for that inner region at that cut. This supports
a persistent leading compression and a separate later response to
the prescribed contact motion in this model.

The nominal upper-contact history loses unique associations around
the merger. Its final carried region fails the joint screen at all
four resolutions. At 2,560 cells the 0.75 speed trial retains two
regions to the endpoint at 31.854 and 34.027 solar radii. Their local
tests fail the jump residual and compression screens, respectively.
The 1.25 trial merges by the endpoint. Its final region at 34.041
solar radii gives a density ratio of 4.009–4.019 across the fitted
windows. A single late centroid in this history cannot establish
which tracked region supplied the earlier observed front.

The event use remains **SKIP**. The numerical results show where
local radial fast-shock conditions can be recovered and where the
diagnostic fails because of resolution or forcing sensitivity.
The event shock, contact and connected downstream field still
require independent support.

[Coarse-grid tracking](../../../test_output/srcSEP/bastille-stream-a-compressions-coarse-20261217.json) ·
[Refined nominal tracking](../../../test_output/srcSEP/bastille-stream-a-compressions-refined-20261217.json) ·
[Refined 0.75 trial](../../../test_output/srcSEP/bastille-stream-a-compressions-slow-20261217.json) ·
[Refined 1.25 trial](../../../test_output/srcSEP/bastille-stream-a-compressions-fast-20261217.json)

## Verification and replay

The four offline tests check the full zone inventory and crowded
readback, conservative association at ambiguity and cadence gaps, an
independently specified Mach-three hydrodynamic jump in both
orientations, and input refusal when the reset profile is missing.

```sh
case_dir=srcSEP/validation/physics/bastille_moving_shock
/usr/bin/python3 -B "$case_dir/test_piston_compression_tracks.py" -v
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --output-dir test_output/srcSEP/bastille-compression-replay-registered \
  --only bastille-compression-tracks
/usr/bin/python3 -B "$case_dir/run_piston_prehistory.py" \
  test_output/srcSEP/bastille-compression-replay --cells 1280 2560 --diagnostics
/usr/bin/python3 -B "$case_dir/piston_compression_tracks.py" \
  test_output/srcSEP/bastille-compression-replay \
  test_output/srcSEP/bastille-compression-replay-tracks.json
```

The analysis verifies each CSV against the numerical campaign receipt
and records the input and analysis source hashes. The earlier-start
sheath and piston forcing assumptions are described in the
[prehistory comparison](BASTILLE_PISTON_PREHISTORY.md). The registered
verification passed all four checks.
[Test receipt](../../../test_output/srcSEP/bastille-stream-a-compression-tests-20261217/run_all_test.json)
