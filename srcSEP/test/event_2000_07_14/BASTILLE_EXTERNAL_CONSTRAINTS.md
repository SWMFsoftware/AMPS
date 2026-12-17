# Independent constraints on the Bastille Day continuation

The independent model and radio sources support further testing of the
conditional piston histories. Event admission and radio-source association
remain **SKIP**. This record extends the
[earlier independent reconstruction audit](INDEPENDENT_RECONSTRUCTION.md).

## Bounded CCMC archive inspection

The NASA CCMC ISEP v5 tarball returned HTTP 206 for bytes 0–1,999,999
of 1,195,749,378. A streaming gzip/tar inventory read 64 member headers
before encountering the expected truncated payload. The headers include
the interactive v5 report, six near-Earth GOES comparison plots, EPREM
parameter and time files, and the beginning of the flux and fluence
stream products. The last listed header does not imply that its full
payload is present. The beginning of the release establishes an EPREM
distribution, with the full MHD model's presence or absence elsewhere
still unresolved. The web directory indexes for the report and results
returned HTTP 403. The linked report and README could be read directly.
The separately served README names stream 154 and documents the EPREM
display clock offset of 0.06693 days. That setting does not determine
the geometry or epoch of an MHD volume. [NASA CCMC ISEP simulation listing](https://ccmc.gsfc.nasa.gov/ISEP/#simulations)

Use the publisher's policy before using those outputs in a publication.
The bounded audit copied neither the full compressed distribution nor
the parent simulation. The Range request, response extent, and hashes
are in the [archive manifest](bastille_archive_coverage_v1.json).

## Cassini radio reception epochs

The PDS low-rate full-resolution product inventory lists 27 HFR mode
files for day 196. The LESIA/Kronos mode summary independently shows
analysis sweeps near the relevant hours. For the executable coverage
test, five selected PDS HFR1/HFR2 products and their detached labels
hold the calibrated electric power data. The binary reader uses the
spacecraft event time day and millisecond fields plus the acquisition
offset for each frequency column. Reject flagged acquisition rows,
non-electric sensors, and negative or missing individual powers.
The timestamp is spacecraft receive UTC and the archived power is in
V² m⁻² Hz⁻¹. The LESIA N2 archive gives a sweep-start timestamp across
its frequency entries, so the PDS sample offsets are used for this
screen. [NASA PDS RPWS collection](https://doi.org/10.17189/1519059) ·
[Cassini RPWS HFR mode summary](https://lesia.obspm.fr/kronos/data/2000_181_270/lis/2000196.lis)

The JPL Horizons Cassini geometric vectors have a one-minute UT cadence
from 11:00 to 17:00. With receiver range r_C(t) and a trial source-radius
envelope of 35 solar radii, the bounding paths are r_C(t) plus or minus
the source-radius envelope. Solving the vacuum retardation relation
with the receiver evaluated at reception gives 11:16:43.129–12:08:16.485
UTC for the earlier optical prefix and 12:05:34.036–13:12:37.602 UTC for
the continuation. These are unions over the stated source times and
distances. The calculation models neither radio propagation delay
beyond vacuum nor association of particular features. [JPL Horizons](https://ssd.jpl.nasa.gov/horizons/)

| Window | Samples at 2–6 MHz | Sampled channels | Largest adjacent sample interval including window edges | Samples at 0.2–2 MHz |
|---|---:|---:|---:|---:|
| Earlier optical prefix | 17,832 | 51 | 369.15 s | 11,560 |
| Continuation | 26,208 | 51 | 23.15 s | 17,136 |

Actual sampled frequency extrema in the continuation are 2.025–5.825
MHz and 0.325–1.975 MHz in the two bands. The intervals in the table
combine the native timestamps from all frequencies and applicable
sensors in the named band. They do not represent cadence at any one
frequency channel. The finding establishes coverage for a future
common-emission-feature check. The separately reported second Wind burst
at 14:00–14:10 reception lies outside the continuation. [Wind team event report](https://pwg.gsfc.nasa.gov/istp/events/2000july14/)

## LASCO brightness from the piston profiles

Use the lower and upper nominal 1,280-cell radial piston histories to
evaluate the three C3 frames at the join, 12:17 UTC, and 12:46 UTC
reception. Each snapshot carries the simulated electron excess above
the model's undisturbed inverse-square ambient, using the piston composition
to convert mass to electron number. Take the modeled extent from the
contact through the outermost compression centroid. Coarsen to 16 and
32 optical layers by preserving the signed electron excess per solid
angle on the apex column. Embed each layer in the existing nested
C35/45 cap geometry with the inverse-square lateral scaling of the
original Thomson templates. The angular filling and the shell truncation
are explicit hypotheses beyond the information in one radial column.

The same calibrated detector masks and paired ray averages are used for
the model and LASCO, both for the fixed pre-event reference and for
successive-image differences. The model electron amplitude is fixed by
the piston run. A value of 1 in relative RMS would come from predicting
zero excess. Relative RMS is descriptive since nearby pixels and
successive differences are correlated.
[Prior optical method and mask](LASCO_THOMSON_FIT.md) ·
[Piston history and composition](../../validation/physics/BASTILLE_PISTON_PREHISTORY.md)

| 12:46 UTC reception | Fixed-reference residual relative RMS | Running-difference residual relative RMS |
|---|---:|---:|
| Lower contact, carried | 0.999065 | 1.000032 |
| Lower contact, reset | 0.999362 | 0.999683 |
| Upper contact, carried | 0.998945 | 1.000405 |
| Upper contact, reset | 0.999335 | 1.000085 |

At 32 layers the sheath model accounts for only 0.18–0.29% of the
observed fixed-reference RMS in amplitude. Changing the radial
aggregation from 16 to 32 layers changes the relative RMS by less
than 0.000005 at 12:46. Repeating the projections on the nominal
2,560-cell piston histories changes the relative RMS by at most
0.00000418 across the frames, histories and comparison types at 32
layers. The two contact hypotheses give very little
departure from the zero-excess comparison. The missing radiance can
come from departures from the assumed angular density, from ejecta
outside the modeled sheath, and from other line-of-sight structures.
This calculation does not determine which contact generated the
physical shock. [Fixed-reference brightness on one physical scale](../../../test_output/srcSEP/bastille-stream-c.fo20OCtl/brightness/brightness.png)

## Replay

The focused tests use manufactured bytes and analytic optical controls.
They cover binary record geometry and quality rejection, channel receive
time, incomplete archive inventory, signed electron count, and finite-disk
Thomson integration. The registration is offline. To repeat the data
audit, fetch the manifest URLs, honoring the recorded header for the
partial tarball. Keep the byte names from the manifest. The brightness
test uses existing pinned optical acquisitions and an earlier retained
piston campaign. A comparison does not rerun or tune the simulated flow.

~~~sh
p=srcSEP/test/event_2000_07_14
c=test_output/srcSEP/bastille-stream-c.fo20OCtl
optics=test_output/srcSEP/bastille-lasco-full-circle-20261217
fits=test_output/srcSEP/bastille-lasco-c23.b1B7QwSk/fits.json
soho=test_output/srcSEP/bastille-abcd-first-20261217/soho-horizons-geometric.txt
piston=test_output/srcSEP/bastille-piston-prehistory.izlrBG36/final
/usr/bin/python3 -B "$p/audit_bastille_archive_coverage.py" "$c" "$c/coverage-replay"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B "$p/compare_piston_lasco_brightness.py" \
  --packet "$optics/packet" --fit-file "$fits" --soho-file "$soho" \
  --full-file "$optics/primary/full-circle.json" --piston "$piston" "$c/brightness-replay"
/usr/bin/python3 -B "$p/plot_piston_lasco_brightness.py" \
  "$c/brightness-replay/piston-thomson-profiles.npz" "$c/brightness-replay/brightness.png"
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --only bastille-external-constraints --only bastille-lasco-thomson \
  --only bastille-independent-reconstruction --output-dir "$c/registered-replay"
~~~

[Native receiver and archive inventory](../../../test_output/srcSEP/bastille-stream-c.fo20OCtl/coverage/receipt.json) ·
[Brightness profiles and scores](../../../test_output/srcSEP/bastille-stream-c.fo20OCtl/brightness/receipt.json) ·
[2,560-cell optical comparison](../../../test_output/srcSEP/bastille-stream-c.fo20OCtl/brightness-2560/receipt.json) ·
[Registered tests](../../../test_output/srcSEP/bastille-stream-c.fo20OCtl/registered/run_all_test.json)
