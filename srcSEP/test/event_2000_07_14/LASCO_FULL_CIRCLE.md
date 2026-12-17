# Bastille Day C3 rim search around the full annulus

The full-circle screen finds plausible western and flank arcs in the first two images after the terminal fit. The evidence still leaves the front identity open. A single matching arc can give an increasing apparent track through all seven later frames for five of eight cap geometries. Deliberately displaced tracks give similar support. Requiring two separated arcs leaves no candidate in any of the eight geometries at 15:58 or 17:43 UTC. The original western order failure reproduces exactly.

For the [C35/45 geometry](../../validation/physics/BASTILLE_LASCO_RECONSTRUCTION_WORKING_PAPER.md#6-fitting-degeneracy-and-front-kinematics), the first two follow-up exposures each give one radius interval matching western and distinct flank triplets at the same apex. The first is **23.675–23.750 solar radii** at 12:17:44.650 UTC reception. The second is **30.400–30.575 solar radii** at 12:46:27.193 UTC reception. On the approximate solar clock these imply apex secant speeds of about 2,570–2,594 km/s from the join and 2,686–2,787 km/s between the new frames. These are conditional apex speeds and differ from the local shock normal speed. The 11:42 anchor has two separated arcs, with no same-apex western and distinct flank pair by this rule. Displaced controls also produce pairs in both early follow-ups. These intervals can guide independent tracing. They do not supply a physical trajectory or identify two surfaces.

[Radius and time strips](../../../../test_output/srcSEP/bastille-lasco-full-circle-20261217/figures/rim-radius-time.png) · [Overlays on the Level 1 frames](../../../../test_output/srcSEP/bastille-lasco-full-circle-20261217/figures/rim-native-overlays.png) · [Machine-readable receipt](../../../../test_output/srcSEP/bastille-lasco-full-circle-20261217/primary/full-circle.json)

## Angular coverage

Counts are numbers of matching cap cases out of eight. All eight use the same image packet. Clock times in this table are spacecraft reception UTC on 14 July 2000.

| Exposure | At least one full-circle triplet | Two disjoint triplets | West and flank pair | Independent quiet image control with any triplet |
|---|---:|---:|---:|---:|
| 11:17 fitted C3 | 8 | 4 | 1 | 0 |
| 11:42 terminal fitted C3 | 7 | 6 | 2 | 0 |
| 12:17 | 8 | 8 | 7 | 0 |
| 12:46 | 8 | 8 | 7 | 0 |
| 14:25 | 8 | 6 | 3 | 0 |
| 15:19 | 8 | 6 | 3 | 0 |
| 15:58 | 7 | 0 | 0 | 0 |
| 17:03 | 8 | 8 | 7 | 0 |
| 17:43 | 7 | 0 | 0 | 0 |

The two-arc positive outward prefixes cover two or three successive frames after the join depending on geometry. The 15:19 image has individual paired candidates, but none continues the immediately preceding two-arc track. The angular support at 17:03 cannot fill the missing two-arc coverage at 15:58.

There are 236 retained apex grid samples across all geometries for the joint west and flank condition at 12:17. The −2 and +2 apparent solar radius shifts give 230 and 301. At 12:46 the counts are 111, 162 and 80. The counts measure overlapping discretized intervals. Geometry, adjacent radii and frame reductions are correlated and give no trial denominator or significance. The quiet comparison demonstrates that one quiet set has far fewer such structured coincidences. The shifted controls show that event-time arcs can match geometries at wrong projected radii. A density discontinuity, actual sheath, material contact, and fast shock all remain unresolved. The physical continuation status is **SKIP**.

## Method and replay

This packet preserves the [original pinned catalogue and twelve-file western packet](coronal_lasco_rim_screen_v1.json). It adds the two eligible 10:18 and 10:41 lookback frames and two earlier quiet frames. The 10:18 exposure has fixed-reference coverage only. The 10:41 and 11:17 running differences use the immediately preceding eligible C3 exposures. The fitted 10:53 exposure comes from C2 and remains in the original reconstruction. C2 is outside this C3 differencing procedure. Full image SHA-256 hashes and native URLs accompany the [new packet](coronal_lasco_full_circle_v1.json). [NRL Level 1 calibration](https://lasco-www.nrl.navy.mil/content/level_1/lascocal_index.html)

- Apply the existing calibrated pixel and support masks and evaluate all 36 ten-degree sector centres with the same 21 rays and 80% joint valid-ray requirement. Reuse the four- and eight-sample radial median-drop criterion and quiet-screen allowance of four native samples, about 0.235 apparent solar radii. The new match additionally requires a valid projected radial stencil in both references and windows. Take the nearest supported radial sample only for this validity check. Retain invalid samples in the profile arrays.
- Project the fixed archived axes and widths at the verified SOHO HCI vector and native apparent angular scale. Keep the original fitted apex at the two fitted C3 exposures. At later events test a 0.025 solar-radius grid strictly from above the prior terminal apex to 98% of the SOHO distance. The latter bound limits the scan to caps inside the observer sphere. The geometrical triplets at both fitted epochs use a single checked point. All seven post-join scan ceilings lack usable triplet support.
- Use each three consecutive sector centres around the annulus, including crossing PA zero. The western and separate flank requirement uses a western centre at 250°, 270° or 290° and another centre whose three-sector footprint lies completely outside 240°–300°. Fit and confirmation sectors share the same images. A disjoint footprint requirement tests geometric coverage. It does not give independent likelihoods.
- For the quiet control use 09:41 minus 09:17 and 09:41 minus 08:41, with the local threshold from 08:41 minus 08:17. This preserves the shared current exposure and uses a different baseline from the event. The quiet floor shares the 08:41 exposure with the fixed difference. Also shift the event geometry projected radius by separately ±2 apparent solar radii. Both displaced cases apply the same annulus and stencil masks.
- The ordered search requires strictly increasing apex samples in each contiguous epoch. It makes no independent assignment of corresponding optical features, imposes no normal-speed criterion and leaves the apparent emission depth unresolved. The candidate figure shows every admitted interval endpoint for C35/45 and also plots portions of those projected curves away from the matching sectors. The profiles and receipt preserve the entire annulus.

From the AMPS root with Python 3.8, NumPy, SciPy and matplotlib, run the following using a fresh output directory. Use `--fetch` only to retrieve the exact pinned Level 1 bytes if required.

```sh
p=srcSEP/test/event_2000_07_14
out=test_output/srcSEP/bastille-lasco-full-circle-20261217
fit=test_output/srcSEP/bastille-lasco-c23.b1B7QwSk/fits.json
soho=test_output/srcSEP/bastille-abcd-first-20261217/soho-horizons-geometric.txt
west=test_output/srcSEP/bastille-abcd-b2-20261217/final/rim-screen.json
/usr/bin/python3 -B "$p/test_lasco_full_circle.py" -v
/usr/bin/python3 -B "$p/lasco_full_circle.py" --packet "$out/packet" \
  --fits "$fit" --soho "$soho" --west-receipt "$west" "$out/another-reduction"
/usr/bin/python3 -B "$p/plot_lasco_full_circle.py" --packet "$out/packet" \
  --fits "$fit" "$out/another-reduction" "$out/another-figures"
```

The archive replay verifies the previous western candidate intervals at every later exposure. The new executable tests cover circular angular indexing, overlapping sectors, focal mask gaps, dual stencil support and shifted geometry. No SEP intensity enters the screen. The source base is `66433137b57328619a24c44728076248d7e29284` with local additions and pinned script hashes.
