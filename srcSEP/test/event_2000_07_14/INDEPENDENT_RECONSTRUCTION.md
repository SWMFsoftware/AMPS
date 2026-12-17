# Independent Bastille Day plasma and radio evidence

The public archives identify the historical MAS simulation and expose a
processed density visualization. The sampled density descriptors stop at
15 solar radii, inside the fitted C35/45 apex at the start of the 64-minute
continuation. The public products examined supply no qualified shock and
downstream plasma history through the full interval. Event admission
remains **SKIP**.

## Model archive audit

| Source checked | What is available | Use in the pilot |
|---|---|---|
| NASA CCMC ISEP STAT reports | The public v5 and v173 parameter files identify the same MAS input name, `bastille_day_cme_event`, and an input date field of 14 July 2000 00:00. The EPREM stream grids have 8 × 8 and 12 × 12 rows/columns per face respectively. | Identifies the run to request from the model provider. The v5 README describes the report clock and GOES comparisons. The time offset of 0.06693 days from the README applies to the v5 EPREM report. The date field and offset alone cannot align the OpenSpace products with LASCO. |
| OpenSpace version-1 density and field-line collections | Public synchronization manifests returned 109 paired scalar volume and dictionary entries and 117 field-line frames. Times run from 08:33:37.105 to 11:48:48.954 on 14 July in the display metadata. First, pre-join and final sampled density dictionaries match the indexed field-line labels. Eight numbered density steps are absent. | An additional visualization check on eruption morphology before the join. The three sampled dictionaries report a 100 × 100 × 128 spherical grid, (1 \le r/R_\odot \le 15), latitude ([-90^\circ,90^\circ]) and longitude ([0^\circ,360^\circ]). These are rendering coordinates and extent. The release contains no verified density conversion, pressure, full vector field, velocity or persistent contact labels. |
| NASA CCMC CORHEL-CME | The catalog offers a Run-on-Request tool with thermodynamic MHD and a separate public Python reader for MAS file formats. | A route to a new independent simulation, with its own configuration and chronology. The current tool permits two ropes per run. The published Bastille calculation used seven TDm instances to construct its rope, so a new default run would have a different initial magnetic configuration. |

Links for the data and limitations are the [NASA CCMC ISEP listing](https://ccmc.gsfc.nasa.gov/ISEP/#simulations),
[public v5 parameters](https://ccmc.gsfc.nasa.gov/RoR_WWW/isep/stat_runs/cme20000714_v5/results/eprem_params_info.js),
[public v173 parameters](https://ccmc.gsfc.nasa.gov/RoR_WWW/isep/stat_runs/cme20000714_v173_report/results/eprem_params_info.js),
[OpenSpace data description](https://docs.openspaceproject.com/releases-v0.20/getting-started/profiles/bastilleday2000.html),
[OpenSpace synchronization protocol](https://docs.openspaceproject.com/releases-v0.22/building-content/asset-creation/data-synchronization/index.html),
[processing report, §4.1–4.3](https://liu.diva-portal.org/smash/get/diva2%3A1375791/FULLTEXT01.pdf#page=21),
[CORHEL-CME catalog and MAS reader link](https://ccmc.gsfc.nasa.gov/models/CORHEL-CME~1/),
and [Young et al. (2021), §2](https://doi.org/10.3847/1538-4357/abdf5f).

For the three sampled dictionaries the original display unit is
`amu/cm^3` and the stored display scale is 0–1. The OpenSpace processing
report describes copying times from the field-line files to the density
files, omitting erroneous steps, and using a radius-squared density
transformation. The numbers in the display metadata provide no verified
mapping back to the native MAS density or to electron number density. A
ray or surface may intersect the spherical rendering domain even with
its apex outside. That cannot supply two-sided plasma along the required
tube. The archive audit read the catalog and three dictionaries and
left the binary rendering arrays at the source.

Treating the published OpenSpace labels as the pilot's approximate
solar UTC yields an overlap after the 11:33:43.337 join of only
**15 min 5.617 s**. The last label is **49 min 15.348 s** before the
12:38:04.302 end. This is a common-clock diagnostic with no independent
epoch or HCI verification. Usable physical coverage after the join
remains unestablished. The v5 archive metadata responded with
1,195,749,378 bytes. This audit opened the v5 README and public report
parameters and did not inspect the full tarball contents.

To test a delivered parent volume, preserve unreduced grid coordinates,
staggering, full density, pressure or energy, velocity and magnetic field,
model time and an event-epoch mapping. Require snapshots bracketing both
the original fit and the entire 64-minute interval. Extract fast-shock
normal and speed from the native volume and compare two-sided states
and source clocks before computing emission brackets on the same
connected tube. The [prior model audit](RADIO_IPS_MHD_EVIDENCE.md#external-mhd)
documents the native historical access limitation and the published
model–data timing and field differences to retain in that check.

## Wind/WAVES second-burst control

The Wind team reported a second type II from about 6 to 2 MHz between
14:00 and 14:10 UTC reception. The fixed diagnostic uses native,
quality-filtered RAD2 July 14 readings after the original per-channel
receive-time corrections and repeated-sample checks. It compares three
adjacent ten-minute blocks in 2–6 MHz without interpolating samples or
removing gaps. The full export includes a median and a 90th percentile
for each measured frequency and half-open UTC cell. For the aggregate
below, take the 90th percentile of per-cell medians, weighting cells
equally. Contrast measures the ratio of voltage spectral density to the
archived receiver background in decibels. It is a descriptive receiver
statistic and contains other emission. [Wind team event report](https://pwg.gsfc.nasa.gov/istp/events/2000july14/) · [Native receiver and clock processing](RADIO_IPS_MHD_EVIDENCE.md#windwaves-data-and-time)

| Time bin | Before 13:50–14:00 | Reported second burst 14:00–14:10 | After 14:10–14:20 |
|---|---:|---:|---:|
| 30 s | 11.05 dB | 2.10 dB | 0.99 dB |
| 60 s | 10.75 dB | 1.94 dB | 0.97 dB |
| 120 s | 8.70 dB | 1.82 dB | 0.87 dB |

All 80 channels in the selected band have valid samples in every bin,
with 2,960 total samples per ten-minute block. Shorter bins retain the
same ordering as the five-minute context. The aggregate cannot uniquely
identify a narrow drifting lane. The 6–2 MHz span reported by the team,
if from one plasma emission mode, maps to (4.96\times10^4) to
(4.46\times10^5\,\mathrm{cm}^{-3}) for fundamental emission, or
(1.24\times10^4) to (1.12\times10^5\,\mathrm{cm}^{-3}) for the
second harmonic. An emission side and location remain unassigned.
This interval is outside the continuation pilot and stays separate
from the first shock. The Wind team also reported seeing the event at
Cassini, a possible independent viewing direction for an identifiability
check with the [Cassini RPWS HFR collection](https://maser-lira.obspm.fr/publications/doi/cassini-rpws-hfr-lesia-kronos-data-81.html?lang=en).
Such a check needs a common feature, per-channel sweep timestamps,
receiver ephemerides and signal propagation bounds. Cassini coverage and
association were not evaluated here.

## Reproduce

The [input manifest](bastille_independent_reconstruction_v1.json) pins
the nine small public records and the Wind RAD2 CDF. The latter is reused
from the radio archive. The public catalog may change CDN host or URL
ordering. A changed byte hash requires a provenance check before adoption.
The offline parser tests exercise missing pairs, clock conflicts,
fingerprint changes, units and half-open time bins without any network
access. Full replay used Python 3.8, NumPy 1.24.4 and cdflib 1.3.2.
Set `PYTHONPATH` to the installed cdflib module directory if needed.

```sh
d=srcSEP/test/event_2000_07_14
archive=test_output/srcSEP/bastille-independent-20261217
rad=test_output/srcSEP/bastille-radio-mhd-20261217/raw
/usr/bin/python3 -B "$d/test_audit_independent_reconstruction.py" -v
/usr/bin/python3 -B "$d/audit_independent_reconstruction.py" "$archive/raw" "$rad" "$archive/replay"
/usr/bin/python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --only bastille-independent-reconstruction --output-dir "$archive/registered"
```

[Archive audit receipt](../../../test_output/srcSEP/bastille-independent-20261217/primary/receipt.json) ·
[Native 30-second RAD2 cells](../../../test_output/srcSEP/bastille-independent-20261217/primary/rad2-030s.csv)
