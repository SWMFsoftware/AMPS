# Bastille Day LASCO C3 continuation screen

The new optical packet covers every eligible C3 Clear/Clear exposure from the last fitted exposure through 17:43 UTC reception on 14 July 2000. The first two follow-up frames were already retained. This packet adds the next five in catalogue order and the pre-anchor frame used in the last fitted running difference. One quiet exposure at 09:17 UTC joins the retained 09:41 UTC reference for a pre-event detector control. Source URLs, sizes and SHA-256 hashes are in the [packet manifest](coronal_lasco_rim_screen_v1.json). The screen reads the previously archived cap fits and geometric SOHO vectors, both pinned by that manifest. [NRL Level 1 calibration](https://lasco-www.nrl.navy.mil/content/level_1/lascocal_index.html) · [NASA/JPL Horizons](https://ssd.jpl.nasa.gov/horizons/)

## What the optical record supports

| C3 reception UTC | Approximate solar UTC | Candidate apex intervals per frozen geometry | Outward order from the original terminal apex |
|---|---|---|---|
| 12:17:44.650 | 12:09:21.759 | 9–12 | All eight cases |
| 12:46:27.193 | 12:38:04.302 | 6–12 | All eight cases |
| 14:25:22.217 | 14:16:59.327 | 2–4 | All eight cases |
| 15:19:24.131 | 15:11:01.242 | 2–4 | None of eight |
| 15:58:33.924 | 15:50:11.035 | 0 | Angular shape criterion unavailable |
| 17:03:59.430 | 16:55:36.542 | 9–13 | Interval follows a gap |
| 17:43:19.338 | 17:34:56.450 | 0 | Angular shape criterion unavailable |

Four of the eight original terminal cap projections satisfy the new local criterion at the anchor exposure. The condition for ordering uses a strictly increasing apex at every successive frame. The 15:19 UTC candidates all lie sunward of the preceding candidates in their respective cases. No cap provides a continuous outward set across the full sequence. Individual later arcs could trace a different part of the structure, another brightness feature, or a front leaving the selected sectors or detector annulus. A changed width or direction would require fresh identifiability and association tests.

The published quantities are optical candidate radii conditional on geometry. No candidate is assigned to the shock, and physical continuation admission stays **SKIP**. Even in the first three follow-up frames, the ordering screen retains several choices and has no constraint on acceleration or speed at the join. A narrower observational association would need independent tracing of the diffuse front and bright material in the registered exposures. A scenario that agrees with a later in-situ arrival would still need a non-particle geometric basis between the last image and arrival.

[Candidate figure](../../../test_output/srcSEP/bastille-abcd-b2-20261217/rim-candidates.png) · [Screen receipt](../../../test_output/srcSEP/bastille-abcd-b2-20261217/final/rim-screen.json) · [Original reconstruction](../../validation/physics/BASTILLE_LASCO_RECONSTRUCTION_WORKING_PAPER.md)

## Calculation

1. Apply the pinned FITS scaling and padding, saturation and support masks from the previous C3 reduction. Register each image on a common helioprojective tangent plane. Use the predeclared seven west sectors from 240° to 300°, 21 rays per sector and the existing joint 80% coverage guard.
2. Evaluate positive outward brightness drops over the previous four- and eight-sample radial stencils. Keep all local maxima whose stencil has complete support. Require a nearby drop in the quiet-reference difference and a drop in both differences above the local 95th percentile of absolute quiet-control stencil differences. Evaluate that percentile within two solar radii of the running-difference pick. This is an empirical artifact screen. It carries no statistical confidence or physical class assignment.
3. Preserve the shape and direction of each of the original eight caps. Search apex radii on a 0.025 solar-radius grid from above the original final fitted value to 80 solar radii. Reject any case in which this ceiling would censor a match with at least three visible sectors. Project the outer tangent of the finite spherical-cap slice into the true C3 TAN plane at each reception. Reject missing and rear tangents and locations outside the calibrated annulus.
4. Use two neighbouring fit sectors from 240°, 260°, 280° and 300° and their intervening confirmation sector. Within each candidate triplet require all three sectors to match in both stencil choices. Allow four native radial samples (0.235 apparent solar radii) for matching between brightness differences and between feature and projected radius. The angular checks share the same images. This tolerance and the quiet percentile define a development screen with correlated samples. Keep every surviving interval.
5. Preserve the original SOHO reception time and approximate solar time from subtraction of the Sun-centre light time. The computed outer tangents would shift the approximate solar epoch later by roughly 18–80 s across the retained candidates. Their actual emitting depths remain unknown. Store the offsets as a sensitivity and leave the original fitted clock intact.

The paired optical reductions and quiet reference agree on multiple rims. Allowing more flexible geometry or a wider scoring tolerance solely to obtain a continuous suffix would make the continuation depend on a modelling preference. A.1 can use the reported geometry ranges for scenario design without freezing any of these hypotheses as the event history.

## Replay

Run from the AMPS root. Set `--packet` to the directory containing the pinned exposures and catalogue. The optional `--fetch` retrieves only those exact files. The fit and SOHO ephemeris are existing input products from the two previous development batches.

```sh
p=srcSEP/test/event_2000_07_14
packet=test_output/srcSEP/bastille-abcd-b2-20261217
fit=test_output/srcSEP/bastille-lasco-c23.b1B7QwSk/fits.json
soho=test_output/srcSEP/bastille-abcd-first-20261217/soho-horizons-geometric.txt
/usr/bin/python3 -B "$p/test_lasco_rim_screen.py" -v
/usr/bin/python3 -B "$p/lasco_rim_screen.py" --packet "$packet" \
  --fits "$fit" --soho "$soho" "$packet/another-replay"
/usr/bin/python3 -B "$p/plot_lasco_rim_screen.py" \
  "$packet/another-replay/rim-screen.json" "$packet/another-rim-candidates.png"
```

Four offline checks pass for finite projection, position-angle handedness, masked brightness drops, quiet-control rejection, the held-out sector rule, the optical clock and contiguous outward order. The two full archive replays produced identical JSON and profile array bytes. The new screen uses base revision `66433137b57328619a24c44728076248d7e29284` and the source hashes in the receipt. No particle products are used to choose the geometry.
