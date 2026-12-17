# Wind and Cassini timing coverage for the Bastille Day continuation

Wind and Cassini sample shared radio channels throughout the continuation.
The vacuum differential travel time for an emitter within 35 solar radii
spans **22 min 11 s to 27 min 13 s**. Its Sun-centre value is **24 min 45 s**.
The stations subtend about **125.8°** at the Sun. The approximately five
minutes of position-dependent lag exceed the 60 s display bins. Radio
source association and admission of an Earth-connected shock remain
**SKIP**.

## Geometry and clocks

The pre-existing optical intervals run 10:44:52.545–11:33:43.337 and
11:33:43.337–12:38:04.302 solar UTC. They are taken from the optical
piston design and Cassini coverage replay. Horizons vectors are
Sun-centred, geometric, and in km. The Earth vector is rotated about
the ICRF x-axis through the IAU 1976 obliquity of 84381.448 arcsec to
match the Cassini J2000 ecliptic vectors. The Wind MFI PGSE vector is
geocentric, in Earth radii defined by its archive as 6,378 km. Its norm
bounds the Earth proxy error in Wind vacuum light time by **1.40 s**
in the continuation. The Horizons query for Wind itself returned no
record. Estimates are conditional on linear interpolation of the
sampled spacecraft ephemerides. Only positions are interpolated.
[Horizons frames](https://ssd.jpl.nasa.gov/horizons/manual.html) ·
[Wind archive](https://wind.nasa.gov/data_sources.php) ·
[Cassini and optical provenance](BASTILLE_EXTERNAL_CONSTRAINTS.md)

For a common emitter x the vacuum Cassini-minus-Wind path difference
is the difference of distances from x to the two receivers. Expand
both distances about the Sun. The linear term is bounded by the source
radius times the magnitude of the difference of the two Sun-to-receiver
unit vectors. Each positive remainder is bounded by the source radius
squared divided by twice the minimum possible path length. The Wind
remainder enters with negative sign and the Cassini remainder with
positive sign. Add the separate displacement bounds for both receivers
over their possible reception intervals. Dispersion, refraction,
scattering and instrumental clock uncertainty require separate treatment.

The tests use an independent Euclidean distance calculation with
manufactured directions and displaced receivers. They check the frame
rotation, native GSE metadata, display clock, exact channel matching
and retention of gaps.

## Native radio overlap

Wind RAD1 and RAD2 use archival quality and per-channel receive offsets,
and report a median receiver contrast in dB with its own file background.
Cassini uses the earlier replay's PDS quality and sample times. The
median in calibrated electric power units V² m⁻² Hz⁻¹ pools the admitted
electric sensors as a coverage diagnostic. Comparing absolute amplitudes
would require an antenna response and source beaming model.

The display clock subtracts Sun-centre vacuum travel time from each
reception epoch. A joint cell requires data from both receivers at
the same native channel centre in the same half-open 60 s display cell.
The count uses no spectral interpolation or automatic peak matching.
Gaps appear as zero counts and blank powers.

| Optical interval | Cassini–Wind lag, s | Joint 2–6 MHz cells | Shared channels in band | Minutes with joint cells |
|---|---:|---:|---:|---:|
| Early prefix | 1330.67–1632.61 | 645 | 15 | 43 of 49 |
| Continuation | 1330.75–1632.80 | 965 | 15 | 65 of 65 |

The shared channel centres in the band span 2.075–5.025 MHz. Under
the cold plasma emission approximation they cover electron densities of
about 5.34×10⁴–3.13×10⁵ cm⁻³ for fundamental emission and
1.33×10⁴–7.83×10⁴ cm⁻³ for harmonic emission. These are coverage ranges
without a recovered emission lane, density jump, or source position.
A measured lag for an independently identified common feature would
give a path-difference locus to intersect with the LASCO surface family.
The Wind team reports overlapping bright and diffuse emission and
a loss of the Sun sensor, which complicates direction finding. The
separately reported Wind burst at 14:00–14:10 UTC is outside these
solar-time windows.
[Wind team event note](https://pwg.gsfc.nasa.gov/istp/events/2000july14/) ·
[Wind receiver and timing documentation](RADIO_IPS_MHD_EVIDENCE.md)

## Plasma archive

The Predictive Science MHDweb API advertises time-dependent lookup and
HDF5 output. Its programmatic catalogue requires an issued key. The
public Török et al. paper describes coronal and heliospheric domains,
and the Young et al. archive distributes EPREM streams and figures.
The CCMC report names the MAS input `bastille_day_cme_event`, and the
known gzip prefix contains EPREM results. Inspecting later parts of
the same compressed stream requires a restart index or the preceding
bytes. The full compressed inventory and the parent MHD volume
remain unverified.
[MHDweb API](https://predsci.com/mhdweb2/api) ·
[Török et al.](https://doi.org/10.3847/1538-4357/aab36d) ·
[Young et al. archive](https://zenodo.org/records/4321563) ·
[Prior bounded archive audit](BASTILLE_EXTERNAL_CONSTRAINTS.md#bounded-ccmc-archive-inspection)

## Replay

The input manifest pins the retained Wind CDFs and MFI trajectory and
metadata, the independently replayable Cassini sample export, and the
Horizons positions. The Earth table is the retained geometric
Horizons result for target 399, center 500@10, ICRF, UTC, KM-S and
one-minute vectors from 09:55 to 18:10 UTC July 14. The real replay
used Python 3.8, NumPy 1.24.4 and cdflib 1.2.6.

~~~sh
p=srcSEP/test/event_2000_07_14
d=/data/vtenishe/sep_validation_data/bastille_day
e=test_output/srcSEP/bastille-abcd-first-20261217
c=test_output/srcSEP/bastille-stream-c.fo20OCtl
w=test_output/srcSEP/bastille-radio-mhd-20261217/raw
o=test_output/srcSEP/bastille-dual-radio-20261217
/usr/bin/python3 -B "$p/test_bastille_dual_radio_geometry.py" -v
PYTHONPATH=/data/vtenishe/sep_validation_data/tools/python \
  /usr/bin/python3 -B "$p/bastille_dual_radio_geometry.py" \
  --earth "$e/earth-horizons-geometric.txt" --cassini "$c/cassini-horizons.txt" \
  --pgse "$d/raw/wind-position-context.csv" --pgse-metadata "$d/metadata/WI_H0_MFI@0.json" \
  --rad1 "$w/wi_l2_wav_rad1_20000714_v01.cdf" --rad2 "$w/wi_l2_wav_rad2_20000714_v01.cdf" \
  --cassini-samples "$c/coverage/cassini-native-samples.csv" "$o/alignment-replay"
~~~

[Input digest manifest](bastille_dual_radio_geometry_v1.json) ·
[Geometry and coverage receipt](../../../test_output/srcSEP/bastille-dual-radio-20261217/alignment/receipt.json) ·
[Sparse cell table](../../../test_output/srcSEP/bastille-dual-radio-20261217/alignment/radio-cells.csv)
