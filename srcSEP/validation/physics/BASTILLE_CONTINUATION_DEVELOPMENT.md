# Bastille Day controlled continuation

The 64-minute experiment separates transport after the last fitted shock position from continued acceleration of the stored population and continued injection. The observational reconstruction has to supply the front, contact and plasma on the same connected magnetic tube before these histories can be interpreted as Bastille Day predictions. The controlled tube below verifies the branch and restart machinery while the optical, plasma and radio constraints are evaluated.

## Optical identification

The C35/45 fit projected the slow and fast surfaces through the finite-solar-disk Thomson kernel onto the calibrated C3 rays. The fit used models with one layer, two layers and a filled volume bounded by the candidate surfaces. It tested both assignments of the original anchor and estimated nonnegative amplitudes from the earlier images and training position-angle sectors. The later image at 12:46 UTC reception was held out. Single-view brightness constrains a weighted line-of-sight electron column and leaves depth and material identity unresolved.

At that image, the best unshifted candidate left **94.91%** of the fixed-reference RMS signal as residual. The 2-solar-radius outward displacement control left **94.76%**. Every candidate increased RMS against the zero-excess baseline for the running difference. This test leaves the contact and shock identity open for both tracks. [Optical method and replay](../../test/event_2000_07_14/LASCO_THOMSON_FIT.md) · [Held-out image comparison](../../../test_output/srcSEP/bastille-lasco-thomson-20261217/withheld-brightness.png)

## Piston response and radio constraints

Treating each optical path as a possible contact, the shared spherical Lagrangian piston solver evolved eight reduced radial cases across two density normalizations and two cell counts. The two 640-cell runs at nominal density gave final shock radii of **24.768** and **34.580** solar radii. Their estimated mass inventories closed to **6.50 × 10⁻⁵** and **2.74 × 10⁻⁵** relative after the first usable model cut. Both runs start in a prescribed ambient wind, leaving the event's earlier swept mass unconstrained.

The nominal samples at the final cut gave cell-averaged compression ratios of **4.195** and **4.029**. The corresponding ideal gas jumps were **3.972** and **3.986**. The cell estimates compare states at finite separation in the radial flow and exceeded the ideal strong-shock limit of four. The screening retained all 280 timeline rows and withheld all of them as sources of emission densities. [Piston model and replay](BASTILLE_CANDIDATE_PISTON.md) · [Trajectories, compression and profiles](../../../test_output/srcSEP/bastille-candidate-piston/final/candidate-piston.png)

The Wind comparison projected plasma frequencies for the archived arc reconstructions and took the piston output through the emission-density screen. It retained 48 archived snapshots from 16 geometry and magnetic-background variants. At the last fitted epoch, the upstream fundamental spans **0.166–0.640 MHz** and the compressed fundamental **0.252–0.916 MHz** across the modeled patches. Their harmonics add overlapping possibilities for the same measurements. Only 20 of 128 endpoint drift brackets were wholly decreasing, all in the first archived interval. The emitting patch and mode remain unresolved, and the piston rows provide no admitted emission densities beyond the join. [Radio method and replay](../../test/event_2000_07_14/RADIO_DENSITY_COMPARISON.md) · [Wind comparison](../../../test_output/srcSEP/bastille-radio-forward-20261217/final-density-clock/wind-shock-frequency-brackets.png)

## Particle continuation on a controlled tube

The driver calls the shared finite-volume `AdvanceSmoothTube` and `AdvanceTubeShock` operators. It evolves a stationary, planar, constant-area mesh in the shock frame. Prescribed flow velocities and diffusion resistances specify the two active branches. The passive history uses uniform flow and ambient diffusion. All three arms keep the same grid, momentum bins, remote boundaries and synthetic sampler.

| History | Transport after the join | Seed rate |
|---|---|---:|
| R0 | Source-free smooth transport | 0 |
| R1 | Continued shock work | 0 |
| R2 | Same transport as R1 | 100,000 protons/s |
| New-seed control | Same transport as R2, starting with an empty population at the join | 100,000 protons/s |

The common prefix is 90 seconds of active transport from empty inventory. It seeds 9 million protons and ends inside a 300-second synthetic exposure. The subsequent 3,840 seconds inject 384 million additional protons in R2. These are manufactured rates for verification. The checkpoint records the configuration and tube geometry, exact branch epoch, bin-integrated densities, accumulated sample, unfinished exposure and signed ledger operands. The synthetic sampler integrates a fixed cell average in time and reports concentration integrated over exposure in s/m³. The deterministic finite-volume state has one prescribed tube and no random stream.

Each branch resumes from an identical serialized prefix in a fresh process. A separate uninterrupted calculation derives the same prefix in memory. The outputs must agree byte for byte. Changing the time step or truncating the checkpoint must give a controlled refusal without a published output. For each arm the runner closes the total proton number and energy against final inventory, seeds, shock work, spatial exits and momentum exits. The sum of R1 and the new-seed control must reproduce R2, including both completed and unfinished exposures. The bound for cumulative conservation and cohort addition is `1e-10` relative.

| Step size | Largest relative conservation residual | Largest relative cohort-addition residual |
|---|---:|---:|
| 30 s | 4.57 × 10⁻¹⁶ | 1.11 × 10⁻¹⁶ |
| 15 s | 5.36 × 10⁻¹⁶ | 1.31 × 10⁻¹⁶ |

The runs check conservation and restart at each resolution. Event transport convergence, measured detector response, native particle and random-state restart, sheath depth, and the physical connection through the interval remain separate requirements. The event continuation remains **SKIP**.

## Replay

```sh
out=$(mktemp -d test_output/srcSEP/bastille-continuation.XXXXXXXX)
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --output-dir "$out/registered" --only bastille-finite-cap \
  --only bastille-front-projection --only bastille-lasco-continuation \
  --only bastille-lasco-rim-screen --only bastille-lasco-full-circle \
  --only bastille-c3-independent-edges --only bastille-lasco-thomson \
  --only bastille-sheath-inventory --only bastille-candidate-piston \
  --only bastille-radio-ips --only bastille-radio-density \
  --only bastille-particle-branches
/usr/bin/python3 -B srcSEP/validation/physics/bastille_moving_shock/check_particle_branches.py \
  "$out/sanitized" --sanitize
```

[Registered optical, radio, sheath and branch results](../../../test_output/srcSEP/bastille-next-streams.Y2RxbicJ/registered/run_all_test.json) · [Registered piston result](../../../test_output/srcSEP/bastille-piston-suite.3sJqK3FK/registered/run_all_test.json) · [Sanitizer branch receipt](../../../test_output/srcSEP/bastille-branches-sanitize.co0yLtwY/sanitized/receipt.json)

## Four-stream follow-up

The follow-up used source base `66433137b57328619a24c44728076248d7e29284`
with local additions. Each numerical receipt records the actual source
and build hashes. The piston and transport runs were deterministic and
linked the shared kernels in isolated stand-alone builds. The archive
reader checks retained metadata and receiver inputs.

| Stream | Result | Limitation for the event |
|---|---|---|
| Shock readback | At 1,280 cells, correcting for radial separation reduces several excessive compression estimates. The two spatial stencils still straddle four at the final epoch. Halving the time-step bound changes compression by at most 0.000068. | The stencil dependence and local flux residuals leave the inferred jump unresolved. [Shock readback](BASTILLE_CANDIDATE_PISTON.md#shock-state-readback-at-a-common-radius) |
| Downstream history | Six paired radial runs carry a trial piston from 10:44:52 solar UTC or reset the plasma at 11:33:43. Carrying the prefix leaves 7.368 g/Wb at the join against 2.384 g/Wb after reset. | The prefix treats a fitted optical rim as a contact, and swept mass before the first fitted position remains unknown. [Earlier sheath calculation](BASTILLE_PISTON_PREHISTORY.md) |
| Independent reconstruction | Two CCMC particle-product records identify the same parent MAS run. The public density descriptor stops at 15 solar radii and its final display time label is 11:48:48.954. The Wind RAD2 replay preserves coverage around the separately reported second burst. | The fitted apex is already at 15.777 solar radii at the join, and the rendered products lack the full plasma state and verified physical clock mapping. Wind data alone leave source association unresolved. [Independent archive and radio assessment](../../test/event_2000_07_14/INDEPENDENT_RECONSTRUCTION.md) |
| SEP integration | The three branch histories reproduce their uninterrupted output after restart on a moving, expanding curved tube. The spacecraft sampler reproduces an independent fluence integral across the shock. | The plasma history and detector are prescribed fixtures. Limiting in the reconstruction also affects exposure computed for separately sampled cohorts. [Curved continuation verification](BASTILLE_CURVED_CONTINUATION.md) |

The event-specific run remains **SKIP**. The two radial calculations
confirm that the shock and carried inventory depend on the chosen
contact and upstream history. The physical input needs co-registered
front, contact, and time-dependent density, flow, pressure and magnetic
field on the same tube. Compare any recovered model volume against
independent imaging and radio constraints on the native clocks.

~~~sh
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --output-dir test_output/srcSEP/bastille-followup-replay \
  --only bastille-piston-shock-readback --only bastille-piston-prehistory \
  --only bastille-independent-reconstruction --only bastille-curved-particle-branches \
  --only bastille-candidate-piston --only bastille-sheath-inventory \
  --only bastille-particle-branches --only bastille-radio-ips --only bastille-radio-density \
  --only bastille-lasco-thomson --only bastille-spacecraft-observer \
  --only bastille-coronal-transport --only bastille-observer-comparison
~~~

The first combined run recorded 46 passes and one Open MPI socket
permission error under the command sandbox. The approved retry exercised the coronal mover
and restart on one and four ranks. Re-linking with the final observer
header reproduced all eight MPI assertions and the exact rezone
checkpoint. The curved observer also has a grazing-contact test in the
standalone and sanitizer results.

[Combined registered attempt](../../../test_output/srcSEP/bastille-four-streams-followup-20261217/run_all_test.json) ·
[MPI retry](../../../test_output/srcSEP/bastille-branch-moving-20261217/mpi-retry/run_all_test.json) ·
[MPI replay with current observer](../../../test_output/srcSEP/bastille-branch-moving-20261217/current-header-mpi/receipt.json) ·
[Current branch and detector regression](../../../test_output/srcSEP/bastille-branch-moving-20261217/final-registered/run_all_test.json) ·
[Current curved branch sanitizer receipt](../../../test_output/srcSEP/bastille-branch-moving-20261217/final-sanitized/receipt.json)

## Compression identification and conditional coupling

The next four streams ran together on source base `56cb4cd` with
local implementation changes.

| Stream | Result |
|---|---|
| A, compression identification | Track each viscous region and retain splits and mergers explicitly. Of 1,927 candidate regions in the four campaign sets, 99 pass the conditional radial jump screen. The lower 2,560-cell leading region passes at five of 60 tracked epochs. The nominal upper final region fails the joint screen at every resolution. [Compression analysis](BASTILLE_COMPRESSION_TRACKS.md) |
| B, earlier sheath history | Across 12 pairs, retain the pre-join plasma and vary only the first post-join knot speed by ±25% while preserving the heights. At 2,560 cells the lower leading radius remains 32.081 solar radii while the inner radius shifts by 0.156 solar radii. For the upper contact the leading radius shifts by 0.686 solar radii and the region count changes. [Piston histories](BASTILLE_PISTON_PREHISTORY.md) |
| C, independent constraints | Cassini covers the modeled reception window in both relevant frequency ranges. The CCMC byte-range read documents the EPREM archive prefix. The test of the piston profiles embedded in a cap leaves residuals close to the full observed LASCO brightness in both contact cases. [Archive and brightness assessment](../../test/event_2000_07_14/BASTILLE_EXTERNAL_CONSTRAINTS.md) |
| D, coupled SEP controls | Evolve R0, R1 and R2 on both 2,560-cell piston histories through 12:38:04 solar UTC. The maximum relative closure and cohort-addition residual is below \(8\times10^{-16}\). The coarser upper case stops before a one-sided fit is obscured by the adjacent region. [Parker coupling and sensitivity](BASTILLE_PISTON_SEP.md) |

Physical event admission remains **SKIP**. The shock identification
screen passes intermittently and the radial cap brightness has little
power to associate either contact independently. The conditional
transport runs show how the modeled shock and fresh seed choices
affect inventories on the chosen radial column.

~~~sh
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --output-dir test_output/srcSEP/bastille-physical-followup-replay \
  --only bastille-compression-tracks --only bastille-piston-acceleration \
  --only bastille-piston-sep --only bastille-piston-prehistory \
  --only bastille-piston-shock-readback --only bastille-particle-branches \
  --only bastille-curved-particle-branches --only bastille-radio-density \
  --only bastille-independent-reconstruction --only bastille-lasco-thomson \
  --only bastille-external-constraints
~~~

[Combined registered regression](../../../test_output/srcSEP/bastille-physical-followup-combined/run_all_test.json)

## Conservative shock, angular sheath and particle controls

These four developments share the source base `56cb4cd`. The MHD and
Parker fixtures are deterministic stand-alone builds. The angular
calculation and radio replay record the retained inputs and their
checksums.

| Stream | Development result | Limit for the event |
|---|---|---|
| A | The conservative planar ideal-MHD solver propagates independent oblique and perpendicular fast shocks and a material contact. Coarse-to-fine errors decrease and the boundary ledger closes. [Solver and references](BASTILLE_PLANAR_MHD.md) | The fixed downstream plateau criterion fails for both shocks even on the finest exploratory mesh. The radial event model still needs a resolved jump and contact. |
| B | Thirty-two carried/reset pairs span two contact hypotheses, two radial resolutions and both angular quadratures. At 1,280 radial cells, the five-ring integrals give 18–19% less mass and 41–43% less thermal energy than the uniform apex control. [Angular sheath calculation](BASTILLE_PISTON_CAP_COLUMNS.md) | The candidate contact comes from the optical geometry. The radial columns have no lateral MHD stresses or transfer between rings. |
| C | Wind and Cassini jointly cover 965 one-minute channel cells at 15 common frequency centers during the continuation. A source within 35 solar radii permits a differential vacuum delay from about 22 to 27 minutes. [Radio and archive analysis](../../test/event_2000_07_14/BASTILLE_DUAL_RADIO_GEOMETRY.md) | Common receiver support leaves the radio feature association, emission patch and Earth connection unresolved. The parent MHD volume has yet to be recovered. |
| D | With identical scattering, continued shock work adds 1.64–2.00% to the final stored energy in the two conditional tubes. A 100-fold reduction in shock half-cell width has little effect at fixed side resolution, although the lower-contact absolute energy remains spatially sensitive. [Paired Parker controls](BASTILLE_PISTON_SEP.md#shock-work-and-spatial-controls) | The controlled inventory reflects a prescribed acceleration region. It supplies no observational admission or absolute spacecraft intensity. |

Event admission remains **SKIP**. The four controls quantify distinct
effects within the trial model and the available receiver geometry.

~~~sh
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --output-dir test_output/srcSEP/bastille-shock-sheath-controls-replay \
  --only bastille-planar-mhd --only bastille-piston-cap-columns \
  --only bastille-dual-radio-geometry --only bastille-shock-resolvent \
  --only bastille-compression-tracks --only bastille-piston-acceleration \
  --only bastille-piston-sep --only bastille-piston-prehistory \
  --only bastille-piston-shock-readback --only bastille-particle-branches \
  --only bastille-curved-particle-branches --only bastille-radio-density \
  --only bastille-independent-reconstruction --only bastille-lasco-thomson \
  --only bastille-external-constraints
~~~

The combined regression returned 41 PASS rows. The deeper MHD pointwise
probe has its own scored receipt and records both precision failures.
The radio and angular quadrature steps use the system Python with NumPy.

[Registered regression](../../../test_output/srcSEP/bastille-shock-sheath-controls-20261217/run_all_test.json) ·
[Angular runner publication replay](../../../test_output/srcSEP/bastille-piston-cap-final-registered/run_all_test.json) ·
[MHD pointwise probe](../../../test_output/srcSEP/bastille-planar-mhd-plateau-20261217/receipt.json)
