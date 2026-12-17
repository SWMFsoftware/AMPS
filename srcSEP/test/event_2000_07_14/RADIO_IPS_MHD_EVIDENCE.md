# Independent radio, IPS and external MHD evidence for 14–15 July 2000

This packet prepares observables that constrain the Bastille Day eruption
independently of its energetic-particle profiles. It contains no fitted
shock positions. Physical continuation of the modeled shock stays **SKIP**
pending identification of the same feature on independently supported
observations and admission of the relevant plasma volume.

## Wind/WAVES data and time

The two exact daily one-minute CDFs **WI_H1_WAV**, and the original-resolution
**WI_L2_WAV_RAD1**, **WI_L2_WAV_RAD2**, and **WI_L2_WAV_TNR** files are retained.
The [NASA data product table](https://wind.nasa.gov/docs/Wind_PDMP.pdf#page=46)
and [archive format description](https://spdf.gsfc.nasa.gov/pub/data/wind/waves/00readme.txt)
describe these products. A [manifest](bastille_radio_ips_v1.json) pins versions,
URLs, byte counts and SHA-256 hashes, with the NASA event report and research
references.

| Product | Variable and units | Receive time and treatment |
|---|---|---|
| H1 archived context | Normalized receiver voltage, dimensionless | 1 min CDF centered Epoch; daily minimum available as metadata. RAD1/RAD2 contain interpolated frequencies. H1 is retained for context and is outside the Level 2 numerical reduction. |
| RAD1 L2 | S-antenna voltage PSD before antenna calibration, V²/Hz | Correct TT2000 receive Epoch by native TIMING_S. Quality flags 3 or 4, valid measured frequency, PSD and mode. Freeze-mode data show repeated parent readings in several sweep rows. Collapse samples at a given frequency only for the same parent NUM within 1 ms and exact PSD agreement. |
| RAD2 L2 | S-antenna voltage PSD before antenna calibration, V²/Hz | Same time and quality rules. The daily products have 5,283 and 5,312 sweep rows, with median sweep spacing about 16.19 s. |
| TNR L2 | Product PSD_V2, V²/Hz | Preserve the TT2000 spectrum Epoch, measurement modes and antenna codes. TNR shares some frequencies with RAD1. Assess the two independently. |

The generic RAD1/RAD2 Epoch VALIDMIN postdates 2000 in these exact files. The
decoder instead checks native TT2000 type, pinned product/date identity,
ordered physically valid receive epochs and event-wide time support. It
checks native fill and validity ranges for measured quantities. A file
labelled for one day can include nearby channel observations from another
day. The reducer uses the measured clock. UTC labels are spacecraft
reception, with no conversion to an emission epoch.

The 5 min display uses the median within each measured frequency and time
bin. Its color is `10 log10(PSD / file background)`. The receiver backgrounds
and antenna responses differ, so the figure supplies qualitative contrast
within each receiver only. It gives no solar flux density, brightness
temperature, calibrated angular acceptance or source direction. Missing
frequency–time cells stay empty. The table gives the sample count behind
each displayed value.

From 11:30 through 18:00 UTC reception on July 14, all 78 five-minute
bins have at least one valid measurement in each receiver. The window
includes the last fitted LASCO exposure. It contains 369,961 RAD2 samples,
8,172 unique RAD1 samples after removing repeated freeze records, and
507,936 TNR samples. Full time-bin coverage does not imply that every
frequency was measured simultaneously or that a type II lane is visible
continuously.

## Shock-association limit

The [NASA DH type II list](https://cdaw.gsfc.nasa.gov/CME_list/radio/waves_type2.html)
gives a July 14 10:30–July 15 14:30 UTC interval. The
[Wind team event note](https://pwg.gsfc.nasa.gov/istp/events/2000july14/)
describes bright intermittent structures in diffuse drifting emission,
overlapping intense type III activity, and a Sun-sensor loss that compromises
spin-modulated direction finding. The note identifies a second burst around
14:00–14:10 UTC July 14 from 6 to 2 MHz. This packet marks that window
separately and reports the 2–6 MHz contrast before, during and after it.
The 90th percentiles of the five-minute display medians are 6.39, 1.50
and 0.87 dB, respectively. Thus the broad summary does not identify the
narrow lane during the reported interval. The native sweeps remain
available for a separate lane analysis.
The [later Wind presentation](https://stereo-ssc.nascom.nasa.gov/meetings/workshop1/MReiner/Reiner_oral.pdf#page=9)
marks several type II structures amid the other radio activity.

A drift check can compare predeclared fundamental and second-harmonic
frequency intervals from independently bounded upstream and compressed
electron density at a candidate shock patch. Density and geometry spread,
emission depth and ray delay belong in the predicted interval. A single
lane fit cannot determine the local density and emitter position together.
There is no automatically identified primary lane, recovered source
direction, or new Earth-connected shock radius. Cassini RPWS may supply
another viewing direction. That replay would require matched signal
association, inspected instrument bands and a geometry-dependent time
conversion.

## Interplanetary scintillation

The [Nagoya ISEE source catalog](https://stsw1.isee.nagoya-u.ac.jp/vlist/g/gvalue00)
contains usable numeric rows for the event even though the corresponding
[UCSD mirror file](https://ips.ucsd.edu/ftp/ccmc/nagoya_data/) lists zero
bytes. The output preserves 35 observations on July 14 and 36 on July 15.
On July 14 the archive has no sample between **06:54 and 23:21 UTC**.
This gives no overlap with the early-afternoon optical gap. Using 10:24 UTC
as the published flare peak, the window 17 ± 3 hours later is July 15
00:24–06:24. Eight published-threshold `g ≥ 1.5` observations in that
window have P-point impact parameters **0.32–0.56 AU** and times
00:34:48–04:55:12 UTC. The displayed seconds follow the archive's decimal
hour convention. The input resolution is 0.01 h.

[Tokumaru et al. (2003)](https://doi.org/10.1029/2002JA009574) infer a broad
0.3–0.7 AU disturbed region near that interval and an east–west elongated
structure. Their interpretation allows both compressed sheath and ejecta.
A P-point is the closest point on a radio source line of sight. It does
not locate the plasma producing enhanced scintillation. The archive's
impact parameters, directional coverage, cadence and response kernel
should inform a forward check of density-turbulence structures. They do
not provide time-resolved front or contact knots for the missing hours.

## External MHD

The public [Young et al. v1 archive](https://doi.org/10.5281/zenodo.4321563)
contains eight EPREM observer streams and six interactive figures
for an EPREM+CORHEL run. The local byte-range audit of streams 352 and 353
found density, velocity and field samples along individual modeled lines.
It found no pressure field, full spatial coverage or verified HCI rotation.
An EPREM line can provide an independent modeled sensitivity after
verification of the epoch and frame. Event downstream admission needs
the parent model's volume, grid, epoch mapping, magnetic and hydrodynamic
state, thermal or total-energy closure and contact support.

[Török et al. (2018)](https://doi.org/10.3847/1538-4357/aab36d), §5.3–5.4
and §6, report arrival and field discrepancies that must be carried even
if the parent volume is recovered. The simulated ejecta at Earth's position
are almost 18 h late and field amplitudes about three times too low. The
simulated cloud at another position has a similar field pattern but arrives
around 8.5 h late and 15–20° north of the observed cloud. Directly shifting
the model clock would conceal a physical error in this comparison.

A [2018 CCMC workshop slide](https://ccmc.gsfc.nasa.gov/publicData/workshops/2018/02_Tuesday_PM/6_Linker_CCMC2018_STAT_dist.opt.pdf#page=8)
identifies a historical bespoke MAS run named **bastille_day** in PSI's
CORHEL-EPREM Designer. The old run-selection URL returned HTTP 404.
[Current MHDweb API documentation](https://predsci.com/mhdweb2/api)
requires credentials to query and retrieve volume fields. The public
[MHDweb standard run interface](https://www.predsci.com/mhdweb/data_access.php)
and [visualization profile](https://docs.openspaceproject.com/releases-v0.20/getting-started/profiles/bastilleday2000.html)
describe available products. They do not establish retrieval of the
Bastille parent run with all primitive histories. No provenance-complete
public parent plasma volume was identified in the catalogs checked.

## Offline replay

Use the manifest to restore exact raw inputs. Run from the AMPS root with
Python 3, NumPy, cdflib and Matplotlib for plotting. The two local numerical
fixtures require system Python and NumPy. The observations retain their raw
hashes and are not changed by the script.

```sh
p=srcSEP/test/event_2000_07_14
work=test_output/srcSEP/bastille-radio-mhd-20261217
python3 -B "$p/test_prepare_radio_ips.py" -v
python3 -B "$p/prepare_radio_ips.py" "$work/raw" "$work/another-replay" --plot
```

The [evidence receipt](../../../test_output/srcSEP/bastille-radio-mhd-20261217/final-shared-scale/receipt.json)
records native sample cadence, masks, file and output hashes.
[Receiver spectrogram](../../../test_output/srcSEP/bastille-radio-mhd-20261217/final-shared-scale/wind-waves-context.png)

The packet acknowledges NASA SPDF and the Wind/WAVES Investigation,
including principal investigators Karine Issautier and Keith Goetz.
IPS observations were made under the solar wind program of the Institute
for Space-Earth Environmental Research, Nagoya University.
