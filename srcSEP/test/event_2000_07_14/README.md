# Bastille Day event preparation

The offline preparation reads the pinned Bastille Day archive and produces
a JSON receipt containing the verified file digests, measurement coverage,
arrival-time geometry checks and original radiation exposure masks. The
clock starts on 14 July at 10:03 UTC and reports through 15 July at 15:00 UTC.

Run from the AMPS root.

```sh
mkdir -p test_output/srcSEP
out=$(mktemp -d "$PWD/test_output/srcSEP/bastille-event.XXXXXXXX")
python3 -B srcSEP/test/event_2000_07_14/prepare_event.py >"$out/preparation.json"
python3 -B srcSEP/test/event_2000_07_14/test_prepare_event.py
```

The default archive is `/data/vtenishe/sep_validation_data/bastille_day`.
Use `--archive` for another copy with the same manifests. The command
returns exit status 1 for integrity or format errors. With
`--require-ready` an unavailable input returns status 2 and leaves the
reason in the receipt. The archives are read-only.

The observed ACE to SOHO arrival lag of 61–107 s is compatible with the
trial Wind plane at 97.8 s. The local timing check uses GSE positions.
A moving-line deck needs independently supported front-height geometry,
open-field tracing and observer trajectories transformed to the same
inertial model frame. The receipt reports event admission as SKIP. It
records the plasma, HSTOF response, wave-background and transport
dependencies of the comparison in the
[implementation record](../../validation/physics/BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md).

The [particle inventory command](../../validation/physics/README.md#bastille-day-curved-detector-and-archive-exposure-inventory)
seals both GOES EPS series, HEPAD tags and the SIS hourly listing before
reading any model history. It covers 14 July 09:00 through 15 July 18:00
UTC and preserves the 15 July 17:00–18:00 UTC ACE/SIS fill. HSTOF and Wind
remain in the provenance record with their missing exposure or response
requirements.

## C1 coronal observations

[coronal_assets_v1.json](coronal_assets_v1.json) pins the archived data product
URLs, byte counts, SHA-256 values and native uses. The receipt keeps the
original LASCO sky-plane heights, times, position angles and image pixels,
while excluding the two extrapolated onset times from the measurements.
It reads the WSO CR1965 native Schmidt coefficients and preserves the
monopole value for audit. The C2 reconstruction controls amplitude
calibration, removal of the monopole and the Carrington-to-HCI transform.
It also reads the native SOHO EIT 171 Å FITS header and Wind/WAVES DH
catalog endpoints. IZMIRAN's event spectrum, the SOHO eruption context
images and the relevant reference documents are retained as raw assets.
The reported 130 MHz feature gives an emitter density of
5.24 × 10⁷ cm⁻³ under the second-harmonic interpretation.
Converting a receiver time or an emitter constraint into an Earth-connected
shock initial condition requires separate geometry.

Run an offline replay against the retained acquisition. Existing event
archives are used read-only. The script verifies the four earlier archive
manifests and the C1 assets before using them. It carries the previous
GOES-8 and ACE native exposure intervals, fill masks and physical
overlap checks to the 09:00 UTC start. These windows keep the existing
15 July 15:00 UTC archive endpoint, and of themselves imply no qualified
instrument response or coverage for the later simulation.

```sh
c1=test_output/srcSEP/bastille-c1
/usr/bin/python3 -B srcSEP/test/event_2000_07_14/prepare_coronal_inputs.py \
  --assets "$c1/coronal-onset-v1" > "$c1/c1-receipt.json"
```

To acquire a fresh copy, pass `--fetch --assets DIRECTORY`. The option
downloads only the reviewed manifest assets. It verifies bytes before
publishing each asset. The default directory for `--assets` is
`coronal-onset-v1` inside the selected archive. A changed upstream asset
requires a new reviewed manifest. The acquisition snapshot in the workspace
can also be copied into that versioned archive directory for local reuse.

The receipt distinguishes verified coverage from physical admission. The
latter is currently SKIP because calibrated eruption image sequences and
radio lane uncertainties, the MDI cross-check, the patch-specific density
and wind constraint, complete pre-event context and response qualifications
are open. Use `--require-ready` to get exit status 2 when admission is SKIP.
Integrity failures return 1.

```sh
out=$(mktemp -d test_output/srcSEP/bastille-c1-test.XXXXXXXX)
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build \
  --output-dir "$out" --only bastille-coronal-inputs
```

## C2 conditional coronal background

The [background preparation](prepare_coronal_background.py) builds two
diagnostic decks for the maintained AMPS PFSS, open-wind and shock-front
provider. The analytic quadrupole control and observationally anchored
WSO–Wind candidate use the same spherical trial front and inherited
species temperatures. The candidate uses Wind medians from 06:00–09:00 UTC
on 14 July for its outer wind speed, electron density and field magnitude.
It retains 52 of 111 ion fits with native fit flag 10 and 3,594 of 3,600
magnetometer vectors. The medians are 600 km/s, 2.592 cm⁻³ and 4.303 nT.
The WSO map supplies field shape. The Wind magnitude supplies its overall
scale. Relative field orientation uses a pinned JPL Horizons ephemeris and
an approximate apparent-to-geometric correction. Geocentric position is a
proxy at the normalization point. The trial front preserves the historical
499 s subtraction on LASCO epochs for this experiment. The ephemeris
reports the approximately 507.2 s geocentric light time separately.

The [native probe](coronal_candidate_probe.cpp) records every surface
patch, including patches for which the upstream or jump state is missing.
The receipt checks the provider's fast-characteristic speed against the
ideal-MHD relation evaluated from the recorded primitive values. Frequency
uses electron density and applies the jump compression only on solved fast
patches. At the 10:10:41 solar UTC trial corresponding to the 130 MHz
reception pick under the historical clock, neither deck has a solved fast
patch. The maximum harmonic computed on the sampled upstream is 36.38 MHz
for the analytic control and 28.36 MHz for the WSO–Wind candidate. Each
deck has upstream values for 520 of 528 patches. At the later 10:19:41
solar UTC sensitivity epoch, the WSO–Wind deck has two solved fast patches
on open field with a maximum downstream harmonic of 14.37 MHz. That later
timing sensitivity has no assigned observed frequency.

The [imaging manifest](coronal_images_v1.json) pins two original
Level 0.5 exposures each from SOHO LASCO C2, LASCO C3 and EIT 195 Å, with
their NRL detector catalogs. Use `--images` for an offline header and
coverage check. Add `--fetch-images` to retrieve the pinned files when
needed. The files retain their on-board compression. The archived
timestamps are reception times. Independent calibrated front geometry,
emitting density and connectivity still require reconstruction. The
conditional screen uses no particle spectrum or SEP fit. Physical C2
admission remains SKIP. Passing `--require-ready` makes that outcome
return exit status 2 and preserves the receipt.

### Calibrated imaging and density requirements

The [second imaging manifest](coronal_imaging_v2.json) pins 13 files
totaling 16,788,788 bytes. The five NRL LASCO Level 1 total-brightness
exposures are C2 at 09:53:20, 10:29:21 and 10:53:15 UTC, and C3 at
10:17:57 and 10:41:26 UTC on 14 July. These times use the corrected
Level 1 reception clock. The 10:06:04 C2 Level 0.5 exposure has no
corresponding entry in the Level 1 catalog. The receipt verifies the
catalog and FITS header, records the helioprojective axes and roll, and
applies the native floating-point or scaled integer encoding to recover
mean solar brightness. Detector-wide statistics check the decode before
geometric and radiometric masking. Difference images and projected front
picks require a separate image reduction. [NRL Level 1 calibration](https://lasco-www.nrl.navy.mil/content/level_1/lascocal_index.html)

The same packet pins the 13 July C2 Orange sequence at 20:54:05–21:04:16
UTC. It contains the clear reference and three polarizers at +60°, 0°
and −60°. This is a candidate for pre-event outer-corona density
conditioning. Recover calibrated polarized brightness with the
polarizer transmission, stray-light and photometric calibration,
then propagate the line-of-sight and temporal assumptions through a
Thomson-scattering inversion. The sequence is approximately 13 hours
before the metric onset and LASCO C2 starts near 2 solar radii. A
patch density at the inferred metric onset near 1.39 solar radii
requires independent inner-corona information, such as a calibrated
density-sensitive EUV exposure on the relevant structure or an
independently constrained thermodynamic solution. The published harmonic
density constrains the putative emitter and carries the emission-mode
and location uncertainties. [LASCO C2 instrument handbook](https://lasco-www.nrl.navy.mil/handbook/hndbk_3.html) · [Lamy et al. polarimetric calibration](https://doi.org/10.1007/s11207-020-01650-y)

At the 130 MHz trial epoch the harmonic assignment requires
5.239 × 10⁷ electrons cm⁻³ at the emitter. For upstream emission
this exceeds even the densest sampled WSO–Wind patch by 21.0×.
A hypothetical downstream jump at the maximum ideal-gas compression
of four still needs at least 5.25× more upstream electron density.
Holding each patch's field, temperatures, composition and normal
speeds fixed gives a second necessary condition from the fast
dispersion relation. The smallest combined density multipliers
over the sampled WSO–Wind patches are 21.0× for upstream and 11.7×
for downstream emission. The downstream bound is permissive because
the shock would need to attain finite compression at the same patch.
These are requirements on the conditional trial states. No density
normalization uses the radio lane and C2 admission remains SKIP.

Use `horizons.txt` from the retained receipt snapshot or query the
`HORIZONS_URL` in the preparation script. The numeric rows are separately
pinned because the response header carries a request timestamp.

```sh
archive="$PWD/test_output/srcSEP/bastille-c2.jdFpjOLP"
out=$(mktemp -d "$PWD/test_output/srcSEP/bastille-c2-replay.XXXXXXXX")
make -j4 -C src/models/sep_coronal_cme BUILD="$out/coronal" lib
make -j4 -C src/models/sep_corona_swcme BUILD="$out/ambient" lib
c++ -std=c++17 -O2 -Wall -Wextra -Wpedantic -Werror \
  -Isrc/models/sep_corona_swcme -Isrc/models/sep_corona_swcme/include \
  -Isrc/models/sep_coronal_cme/include -Isrc/models/sep_common \
  srcSEP/test/event_2000_07_14/coronal_candidate_probe.cpp \
  "$out/ambient/libsep_corona_swcme.a" "$out/coronal/libsep_coronal_cme.a" \
  -o "$out/coronal-candidate-probe"
/usr/bin/python3 -B srcSEP/test/event_2000_07_14/prepare_coronal_background.py \
  --ephemeris "$archive/horizons.txt" --images "$archive/soho-images-v1" \
  --probe "$out/coronal-candidate-probe" "$out/candidates"
```

To include the calibrated imaging audit, add
`--calibrated-images "$PWD/test_output/srcSEP/bastille-c2-density-20261217/raw"`
to the preparation command. Add `--fetch-calibrated-images` with a fresh
packet directory to retrieve only the versioned files in the second
manifest. The recorded aperture, clocks, emission requirements and missing
inputs are in `calibrated_imaging_context` and the 130 MHz trial row of
`background-receipt.json`.

### Polarized-brightness profile diagnostic

`coronal_pb_profile.py` uses the finite solar disk Thomson response and
a local spherical density power law to fit an already calibrated radial
profile. The input CSV must contain `radius_rsun,pb_msb`. Supply the
product identity, radial or angular selection and limb-darkening coefficient
explicitly. The receipt reports the density in m⁻³ at the geometric mean
of the sampled radii, the slope and residuals of the radiance fit. Density
interpretation is limited to those sampled radii and depends on the stated
line-of-sight model. The code does not perform detector calibration or
use the fit residual as a measurement uncertainty. The July 2000 raw
LASCO sequence still needs calibrated pB before inversion.
[Thomson differential cross section](https://arxiv.org/abs/1512.00651) ·
[Local spherical inversion](https://doi.org/10.1051/0004-6361:20021019)

Run the bounded analytic and numerical checks with
`tools/sep_test_orchestrator.py --app srcsep --only bastille-coronal-pb-profile`
and an explicit `--output-dir`. They are also in the Bastille weekly routine.

## C3 LASCO projection screen

The projection screen checks how prescribed cap directions and widths
affect the inference from the three pinned CDAW leading-edge picks. The
catalog reports a halo and a measurement position angle of 273°. The individual
measurements cover 270.6–275.6°. In the orthographic approximation the
first 5.21 solar-radius pick corresponds to apex radii of 6.95–9.70 solar
radii across the illustrative cases. A cap with a 35° tilt and 25° half
width supplies all three projected picks and misses the Sun–SOHO radial
ray. A 45° half width at the same tilt reaches that ray. These scenarios
show what follows from the measured sector alone. An event fit requires
the rest of the rim, detector geometry and independent identification of
the shock. The radial cut measures angular coverage. Magnetic connection
requires tracing the observer's field line. The receipt retains the
catalog's reception clock and excludes both catalog extrapolations.
[Projection script](screen_front_projection.py) · [CDAW halo catalog](https://cdaw.gsfc.nasa.gov/CME_list/HALO/halo.html)

```sh
out=$(mktemp -d "$PWD/test_output/srcSEP/bastille-c3-projection.XXXXXXXX")
/usr/bin/python3 -B srcSEP/test/event_2000_07_14/screen_front_projection.py \
  "$out/lasco-projection.json"
```

The conditional C2–C3 replay uses the four prescribed caps over the
WSO–Wind background. It uses the
three LASCO knots and the inherited approximate 499 s light-time correction.
The calculation uses a fixed Earth-proxy orientation at the background
reference epoch. Across the 12 surface evaluations there are 377–483 solved
fast-shock cells per 552-cell cap. These evaluations start at the first
LASCO observation. The early 130 MHz constraint precedes their coverage.
The archive retains the deck generator, build identities and patch tables.
[Replay receipt](../../../test_output/srcSEP/bastille-c23-joint-final.0Af7Kkw6/conditional-cap-receipt.json)

## Later LASCO C3 continuation evidence

The extended optical packet covers the later C3 sequence through
17:43 UTC reception. It retains several conditional apex intervals
for each cap and finds no contiguous outward continuation past the
14:25 frame. The method, input checksums, figure and replay command are
in the [LASCO rim screen](LASCO_RIM_SCREEN.md).

The pinned `coronal_lasco_continuation_v1.json` lists the C3 Level 1
catalog and calibrated FITS inputs for reducing the two first eligible
Clear/Clear frames after 11:42:06.228 UTC reception. Select frames by
catalog order. Preserve the native reception times. Calibrate each image
using its own reference pixel, roll and photometric conversion before
differencing on common sky coordinates. Both the last fitted exposure
and the quiet reference are retained. The reducer records the common masks,
input hashes and coverage, without treating a brightness ridge as an
admitted shock.

```sh
/usr/bin/python3 -B srcSEP/test/event_2000_07_14/test_lasco_continuation.py -v
/usr/bin/python3 -B srcSEP/test/event_2000_07_14/lasco_continuation.py \
    --packet "$packet" "$fresh_output_directory"
```

The optional `--fetch` flag retrieves only the manifest inputs and
requires their hashes. Raw frames remain in the evidence packet. See the
[development record](../../validation/physics/BASTILLE_ABCD_DEVELOPMENT.md)
for the local receipt and geometric ephemeris replay.

## Independent plasma archive and radio checks

The [independent reconstruction audit](INDEPENDENT_RECONSTRUCTION.md)
records the public OpenSpace and NASA CCMC products, their coverage
relative to the continuation interval and a native Wind/WAVES control
around the reported second burst. The audit preserves the archive clocks
and distinguishes visualization coverage from usable plasma fields.
