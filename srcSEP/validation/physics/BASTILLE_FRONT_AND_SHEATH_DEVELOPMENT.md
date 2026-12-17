# Bastille Day front and sheath development

17 December 2026 · Base revision `66433137b57328619a24c44728076248d7e29284` with local sources and pinned archive inputs.

The first physical continuation remains **SKIP**. Both optical methods find candidate edges through the proposed 64-minute extension, but they find no cap supported by two disjoint angular triplets in common. The downstream inventory check runs on verified controls. Applying it to the event requires a contact, a flow and the initial swept mass on the same connected tube. The governing assumptions are in the [recommendation](BASTILLE_FRONT_AND_SHEATH_RECOMMENDATION.md).

## LASCO search and independent edge tracing

The full-circle search kept the eight original cap geometries and reproduced the seven previous western results. It recovered strictly increasing apex sequences across all seven post-fit images for five geometries if a single angular triplet sufficed. Offsetting the predicted projected radii by ±2 apparent solar radii also produced long sequences. An independent pre-event image control admitted no triplets. The difference between these controls shows why the quiet images alone cannot establish feature identity once the event fills the aperture. With two disjoint triplets, every ordered sequence stopped after two or three post-fit images. [Full-circle receipt](../../../test_output/srcSEP/bastille-lasco-full-circle-20261217/primary/full-circle.json) · [Images with projected rim overlays](../../../test_output/srcSEP/bastille-lasco-full-circle-20261217/figures/rim-native-overlays.png)

The second method measured the radial brightness drops from the calibrated images using Gaussian derivatives at two scales. It used the same masks and ran without a cap or particle input. It required the drops in both the fixed and running differences and recorded all brighter-inner, fainter-outer pairs separated by at least 0.5 apparent solar radii. At the first exposure the running and fixed references coincide. The 11:42 anchor and its two follow-ups used separate references. The quiet self-control yielded 50 edges and 27 pairs, so these counts are descriptive. Even a physically right outer edge can have several candidate inner edges. [Edge map](../../../test_output/srcSEP/bastille-front-sheath.tEQPaTvR/independent/edge-summary.png) · [Independent edge receipt](../../../test_output/srcSEP/bastille-front-sheath.tEQPaTvR/independent/independent-edges.json)

The comparison used four native radial samples (0.235 apparent solar radii) for the common projected matching allowance and required the same cap apex and sectors for both edge algorithms.

| C3 reception UTC | Cap cases with a common triplet | With a common triplet and a brighter inner candidate in each sector | With two disjoint common triplets |
|---|---:|---:|---:|
| 11:17 | 0 | 0 | 0 |
| 11:42, original join | 2 | 2 | 0 |
| 12:17 | 8 | 7 | 0 |
| 12:46 | 7 | 7 | 0 |
| 14:25 | 5 | 5 | 0 |
| 15:19 | 8 | 6 | 0 |
| 15:58 | 2 | 0 | 0 |
| 17:03 | 8 | 8 | 0 |
| 17:43 | 0 | 0 | 0 |

Only C20/25 and C35/45 had a common triplet at the anchor. For C35/45 at 12:46, the common triplet gives an apex interval of 23.675–23.875 solar radii. The full-circle search alone finds a west and flank match at 30.400–30.575 solar radii at that time. These hypotheses imply different trajectories. Even an outward-ordered list can contain spurious jumps. The common 14:25 candidate for C35/45 is near 177 solar radii and would need about 11,500 km/s averaged since the join. These computations used the same images and establish candidate overlap and ambiguity. They offer no independent measure of distance along the line of sight. [Cross-check script](../../../test_output/srcSEP/bastille-front-sheath.tEQPaTvR/compare_methods.py) · [Cross-check receipt](../../../test_output/srcSEP/bastille-front-sheath.tEQPaTvR/common-optical-candidates.json)

## Downstream mass accounting

The new inventory check compares mass per unit magnetic flux swept through a transverse fast shock with the mass in the tube between its contact and shock. It takes explicit initial inventory, moving-boundary fluxes, face positions, density and field. It refuses missing inputs and invalid tube coverage and reports the numerical residual when a comparison is possible. It is an independently callable diagnostic. The event provider still needs the full downstream flow, including pressure and a supported velocity field.

The oblique analytic fixture gives 24 kg/Wb on both sides and detects a planted 6 kg/Wb error. The planar test uses the AMPS Lagrangian piston solver's evolved shock location and cells. The relative inventory residual decreases from 0.1372% at 300 cells to 0.0620% at 600 and 0.02224% at 1,200. The analytic case verifies the flux projection and boundary ledger. The planar case tests the mass reconstruction and the finite-resolution shock locator. Both cases passed the sanitizer build with address and undefined-behavior checks. [Method and limits](BASTILLE_SHEATH_MASS_AUDIT.md) · [Registered results](../../../test_output/srcSEP/bastille-front-sheath.tEQPaTvR/registered-sheath/run_all_test.json) · [Mass and build receipt](../../../test_output/srcSEP/bastille-front-sheath.tEQPaTvR/registered-sheath/bastille-sheath-inventory/receipt.json)

## Radio data, scintillation and the external MHD volume

The evidence packet pins the Wind/WAVES Level 2 RAD1, RAD2 and TNR spectra and the H1 context product for 14–15 July. For RAD1 and RAD2 it retains native antenna power units, accounts for per-channel receiver timing, and deduplicates repeated freeze-mode samples. Each of the three Level 2 receivers has measurements in all 78 five-minute reception bins from 11:30 to 18:00 UTC on 14 July. The spectra can test the frequency drift of candidate emitting patches once a density and emission mode are specified. The broad emission and reported second burst near 14:00 UTC leave the source assignment open. [Radio and IPS method](../../test/event_2000_07_14/RADIO_IPS_MHD_EVIDENCE.md) · [Wind spectrum](../../../test_output/srcSEP/bastille-radio-mhd-20261217/final-shared-scale/wind-waves-context.png) · [Coverage receipt](../../../test_output/srcSEP/bastille-radio-mhd-20261217/final-shared-scale/receipt.json) · [NASA event notes](https://pwg.gsfc.nasa.gov/istp/events/2000july14/)

The Nagoya catalogue supplies 71 interplanetary scintillation records on 14–15 July. On 14 July the records stop at 06:54 UTC and resume at 23:21 UTC. The catalogue therefore supplies later constraints on the disturbance but leaves the 11:33–18:00 simulation interval uncovered. [Nagoya IPS archive](https://stsw1.isee.nagoya-u.ac.jp/vlist/g/gvalue00) · [Event IPS analysis](https://doi.org/10.1029/2002JA009574)

The public Young et al. products supply EPREM stream-observer output. The data search identified a historical event-specific CORHEL run but did not locate a publicly accessible replay of the parent pressure, field and flow volume. That volume would still need an independent timing and geometry check before use. [Young et al. archive](https://zenodo.org/records/4321563) · [Török et al. simulation](https://arxiv.org/abs/1801.05903)

## Replay

The combined registered run scored 18 PASS, including 14 optical checks, two sheath checks and two radio and IPS reader checks. The two independent edge reductions produced byte-identical profiles and JSON. The radio and IPS replay reproduced both data products byte for byte. Each event receipt pins its input assets. The optical extraction emits reception UTC, and the geometric search retains a separate approximate solar-emission clock. No particle values entered either LASCO search.

```sh
out=$(mktemp -d test_output/srcSEP/bastille-front-sheath.XXXXXXXX)
event=srcSEP/test/event_2000_07_14
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep --output-dir "$out/checks" \
  --only bastille-lasco-continuation --only bastille-lasco-rim-screen \
  --only bastille-lasco-full-circle --only bastille-c3-independent-edges \
  --only bastille-sheath-inventory --only bastille-radio-ips
/usr/bin/python3 -B "$event/trace_c3_edges.py" \
  --packet test_output/srcSEP/bastille-abcd-b2-20261217 \
  --early test_output/srcSEP/bastille-c2-density-20261217/raw "$out/independent"
/usr/bin/python3 -B "$event/plot_c3_edges.py" "$out/independent" "$out/edges.png"
```

[Combined registered results](../../../test_output/srcSEP/bastille-front-sheath.tEQPaTvR/combined-checks/run_all_test.json)
