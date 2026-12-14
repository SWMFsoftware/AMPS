# Bastille Day Parker precursor pilot

The run advances one uniform upstream field line in the frame of a planar
shock moving at 1,150 km/s along the published Wind normal. The near-exposure
SOHO wind and ACE field set the along-line drift at 728.8 km/s. A constant
source starts at the 14 July 2000 10:54 UTC CME launch proxy. The 28 h run
ends at 14:54 UTC on 15 July. The detailed spectral comparison uses the
three upstream HSTOF exposures before the SOHO crossing near 14:17:51 UTC.

The standalone finite-volume solver integrates the uniform-upstream Parker
equation for isotropic phase density:

```text
∂f/∂t − U ∂f/∂s = ∂/∂s (κ∥ ∂f/∂s)
κ∥(p) = (v/3) λ₀ (p/p₀)^(1/3)
```

The coordinate increases from the shock into the upstream plasma. The
uniform, constant-area tube has zero flow divergence and no upstream
adiabatic momentum change. The shock supplies an already accelerated
Dirichlet spectrum. The far boundary at 3 AU has zero event phase density.
Time stepping uses a backward-Euler flux balance with upwind advection.
Each of the four MPI ranks owns one contiguous segment with all 48 transport
energy points. Neighboring segments share a face state and a single flux
through a tridiagonal interface solve. The net boundary flux is checked
against total in-domain phase density at each modeled energy.

The historical frozen mean free path is 0.06892 AU at the reference energy
of 0.4834 MeV. The rigidity exponent of one third and the constant source
history are modeling assumptions. The shock normalization and momentum
slope are fitted to the three HSTOF centers at 0.408, 0.483 and 0.557 MeV
in the near exposure through the analytic transient transport and aperture
response. No inner or outer point enters that fit.

The observational comparison uses 13 Figure 2 marker centers from 0.178
to 1.775 MeV in each upstream exposure. The instrument projection includes
the published angular aperture, a spacecraft-frame velocity correction and
the first angular harmonic inferred from the Parker diffusive flux,
`f(μ) ≈ f₀ − μ (3κ∥/v) ∂f₀/∂s`. The dotted curves report the isotropic
projection. The largest harmonic amplitude sampled over all energies and
windows is 0.454. Treat the first-harmonic reconstruction as approximate.
The comparison uses one digitization of the published centers and a
top-hat aperture. Channel response matrices and independent uncertainties
are required for a scored instrument-level comparison. [Bamert et al., Figure 2](https://doi.org/10.1086/381962)

## 14 December 2026 result

At 0.483 MeV the measured and modeled outer-to-near ratios are 0.252 and
0.700. At that energy the Parker prediction exceeds the outer HSTOF marker
by a factor of 2.17. The model gives a smooth change in attenuation with
energy. The observed spectrum and its change with distance have structure
that the assumed smooth shock source and prescribed diffusion cannot
reproduce. A near-only source fit leaves the 0.483 MeV calibration channel
about 22% below its digitized marker, and the outer-to-near ratio makes the
remaining attenuation gap visible independently of overall normalization.

Increasing the mesh from 800 to 1,600 cells and halving the step ceiling
from 64 to 32 s changed exposure spectra by at most 0.428%. The fine result
differs by at most 0.442% from the analytic half-line solution. The
relative per-energy boundary balance residual stays below `1.4e-11`.
The complete job took approximately 7.3 s inside the four-rank simulation.
This conditional comparison used the standalone Parker solver. It exercised
neither the AMPS linked moving-front source path nor self-excited wave
evolution.

## Reproduction

Run from the AMPS root with mpi4py, SciPy, NumPy, Pillow and Matplotlib. Use
a fresh output path. The code checks the external manifest before reading
the observations.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 mpiexec -n 4 \
  --mca oob_tcp_if_include lo --mca btl_tcp_if_include lo \
  /usr/bin/python3 -B srcSEP/validation/physics/run_bastille_parker.py \
  --bundle /data/vtenishe/sep_validation_data/bastille_day \
  --output test_output/srcSEP/bastille-parker-4rank
```

The output contains the image, all 39 compared spectrum points, and a JSON
receipt with the source fit, geometry, data and code hashes, runtime,
verification metrics and both resolution levels.

## Hourly spectra at SOHO

The hourly replay reads the existing source fit and keeps the 28 h trajectory,
prescribed diffusion and four spatial ranks. It places SOHO at its time-varying
distance from the shock and samples 13 energies from 0.178 to 1.775 MeV. Each
one-hour average uses midpoint quadrature with at most five minutes between
samples. The last hour has 23 min 51 s upstream of the shock. It excludes the
downstream part from particle sampling. The isotropic curve is always
available upstream. The directional curve uses ACE/MAG within 8.1 s of each
sample and requires the first harmonic to remain smaller than the isotropic
phase density at every relevant energy and point in that hourly average.

The per-hour PDF overlays Figure 2 measurements only when their published
90-minute exposure overlaps the model hour. It labels each exposure by its
actual UTC limits. The time-energy plot displays those original exposures
as three blocks and leaves the rest of the observational timeline blank.
Both products use the published phase-density convention. The 13-channel
spectra carry the same source fit and single digitization caveats as the
baseline comparison.

The three-band figure uses the broad-band HSTOF curves from Figure 1
(0.25–0.50, 0.50–0.75 and 0.75–1.00 MeV). A review overlay shows where
the curves were digitized. The curve points indicate positions on the
publication raster. Their pixel spacing does not determine the instrument
cadence. The panel limits emphasize the range of measured intensities,
while the CSV retains the smallest modeled fluxes. The model uses an energy-averaged differential intensity over
each stated band, assuming the Figure 2 phase density is the directional
velocity-space density in the documented units. This convention and the
absence of the native response limit the absolute cross-figure comparison.
The data archive lists HSTOF matrix products. A calibrated hourly
13-channel proton spectrum for these dates remains unavailable in the
validation package. [Bamert et al., Figures 1 and 2](https://doi.org/10.1086/381962) · [SOHO archiving plan](https://umbra.nascom.nasa.gov/soho/sr08/soho_map.pdf#page=26)

The added samples reach farther upstream than the original exposure-only
comparison. The baseline mesh exceeded the 1% tolerance against the
analytic solution at some of those earlier locations. The hourly replay
uses 3,200 cells and a 16 s step ceiling. Its analytic comparison covers
hours 22 through the shock crossing, including all three published
spectral exposures. Earlier curves show the extrapolation of the
constant-speed planar shock and uniform-tube approximation.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 mpiexec -n 4 \
  --mca oob_tcp_if_include lo --mca btl_tcp_if_include lo \
  /usr/bin/python3 -B srcSEP/validation/physics/run_bastille_parker_hourly.py \
  --bundle /data/vtenishe/sep_validation_data/bastille_day \
  --baseline test_output/srcSEP/bastille-parker-4rank/results.json \
  --output test_output/srcSEP/bastille-parker-hourly-soho
```

The hourly replay additionally requires Poppler's `pdfimages` to extract the
original Figure 1 raster from the pinned publication.

## HSTOF pulse-height reconstruction

The NASA Virtual Solar Observatory serves the detector matrices, priority
rates and pulse-height analysis (PHA) words for 14–15 July 2000. The older
HSTOF matrix CDFs store 480 scalar elements per record with no energy,
species or gain coordinate. The two companion high-resolution matrix-rate
CDFs advertise variables, but their record listings contain no readable
Epoch records in cdflib. The priority-rate files have data in Hz and do
not provide a calibrated energy spectrum. [CELIAS data inventory](https://www.ieap.uni-kiel.de/et/soho/celias/data.html) · [CDF variable definitions](https://www.ieap.uni-kiel.de/et/soho/celias/downloads/combined_skeletons.pdf)

`reconstruct_bastille_hstof.py` selects the HSTOF proton-priority PHA
events, converts the coincidence ADCs to flight time and deposited
energy, and applies a diagnostic mass window of 0.75–1.25 amu. Using a
proton mass gives a post-foil equivalent energy from time of flight.
The diagnostic window is a pilot selection. A wider 0.65–1.35 amu
window provides a sensitivity count for every bin. The CDF TAI tags
are converted using the event's 32 s offset. The PHA files contain
512,037 HSTOF-tagged words over the two days. The upstream selection
contains 1,174 transmitted proton candidates between 0.15 and 2 MeV
post-foil across all 28 model-hour bins. The wider mass window gives
1,402 candidates. The median hour contains 11 candidates before splitting
into energy bins. [Nominal detector conversion, Jia §3.2](https://macau.uni-kiel.de/servlets/MCRFileNodeServlet/dissertation_derivate_00007708/jia_thesis.pdf#page=35) · [TAI offset, IERS Bulletin C 20](https://datacenter.iers.org/data/html/bulletinc-020.html)

Bamert et al. report that only a subset of PHA words was transmitted at
the Bastille Day event's rates. The archived SolarSoft correction describes
the efficiency algorithm, while the public relative-efficiency table
covers 1996–1998. Converting these recorded counts to incident differential
flux requires the event-era response, including the PHA selection or
the onboard matrix map, live time, background and foil-loss correction.
An eventual calibration must reproduce the published 90-minute spectra
before entering the Parker comparison. [Event-specific analysis](https://doi.org/10.1063/1.1618683) · [SolarSoft flux calibration](https://soho.nascom.nasa.gov/solarsoft/soho/celias/cal/h_s_diff_flux/)

Run with NumPy and cdflib from the AMPS root. Use a fresh output directory.

```sh
python3 -B srcSEP/validation/physics/reconstruct_bastille_hstof.py \
  --archive test_output/srcSEP/bastille-hstof-archive \
  --output test_output/srcSEP/bastille-hstof-reconstruction
```

The output includes native coverage, per-event proton candidates, an hourly
detector count spectrum, and provenance for each archived product. The
energy columns refer to the reconstructed energy immediately behind the
foil. The count columns represent the events received in telemetry.

## Matched comparison of the three broad energy bands

The broad-band replay uses the published Figure 1 curves in
0.25–0.50, 0.50–0.75 and 0.75–1.00 MeV. Every model value and published-curve
average uses the same support within its hour. A printed curve contributes
between consecutive digitized raster columns. The integration clips those
segments at hour and exposure boundaries and leaves obscured or absent
segments empty. The CSV lists the covered minutes, time centroid, intensities
and ratios. Hollow markers in the plot indicate partial coverage. These
digitized values describe the printed curves. They do not constitute
independent native hourly exposures.

The calculation reuses the 3,200-cell Parker transport solver on four
spatial ranks and evaluates at quadrature points on the matched support.
The shock trajectory, source fit and diffusion law come from the existing
pilot. The absolute panel converts the phase-density prediction to
differential intensity under the same convention as the original hourly
replay. The relative panel divides each series by its own mean in the
published outer exposure (09:45–11:15 UTC) over the supported times. That
panel compares time dependence after removing a constant band scale. The
normalization is a display diagnostic and does not modify the source fit
or the absolute result. The scale-audit CSV estimates band intensities
from the Figure 2 channel centers by local log-linear interpolation and
compares them with Figure 1 on the published exposures. It helps
identify uncertainty in an absolute comparison across the two figures.
[Bamert et al., Figures 1 and 2](https://doi.org/10.1086/381962)

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 mpiexec -n 4 \
  --mca oob_tcp_if_include lo --mca btl_tcp_if_include lo \
  /usr/bin/python3 -B srcSEP/validation/physics/compare_bastille_parker_bands.py \
  --bundle /data/vtenishe/sep_validation_data/bastille_day \
  --baseline test_output/srcSEP/bastille-parker-4rank/results.json \
  --output test_output/srcSEP/bastille-parker-matched-bands
```

The replay matched three bands in 18 hourly bins before hour 22, with
900.5 minutes of covered time. The first comparison starts at approximately
15:32 UTC on 14 July (model hour 4.63). In the relative panel the early
median Parker-to-HSTOF ratios are 0.31, 0.52 and 0.41 in order of increasing
energy. The published curves already show appreciable intensities at the
start of their coverage. The Parker curves rise more steadily toward the
outer exposure. The numerical and analytic band averages differ by at
most 3.1% before hour 22 and 0.15% later. The largest early difference
occurs in the lowest band in the first partly covered hour.

Under the current velocity phase-density convention, the approximate band
intensities inferred from Figure 2 are 78–655 times the Figure 1 values
on the three exposure windows. The figures' different time support and
the unverified phase-density and response conventions enter this audit.
The scale of that discrepancy leaves the absolute-intensity comparison
unresolved. The two views in the plotted comparison retain both the
conditional absolute amplitudes and the comparison of time dependence.

## Spacecraft location and event clock

The Parker transport equation is solved on a straight, uniform upstream
line extending 3 AU from the moving planar shock to the upstream boundary.
The model uses this straight segment in place of a heliocentric spiral. The modeled
shock-to-SOHO distance along the line is 0.908 AU at source turn-on and
0.179 AU at model hour 22.

The event clock starts at the adopted CME time, 14 July 2000 at 10:54 UTC.
Hour 22 is 15 July at 08:54 UTC. The first detailed HSTOF spectrum starts
at 09:45 UTC, at model hour 22 h 51 min. The nominal SOHO shock crossing
is 14:17:51 UTC, at model hour 27 h 23 min 51 s. The published broad-band
curves provide comparisons earlier in the run.

The HSTOF comparison samples the model at SOHO's projected position.
Hourly geometric Sun-to-SOHO vectors from JPL Horizons put the spacecraft
at 1.00775–1.00779 AU during this pilot. The extra CSV records the
interpolated heliocentric radius and the model shock-to-SOHO distance at
each supported time centroid. The plot shows the relative time profiles
for all three bands with each series scaled to its own outer-exposure
mean. SOHO's ephemeris annotates the existing comparison and leaves the
transport calculation unchanged. [JPL Horizons API](https://ssd-api.jpl.nasa.gov/doc/horizons.html)

From the AMPS root, replay the annotation with the archived Horizons
vectors and earlier comparison output.

```sh
/usr/bin/python3 -B srcSEP/validation/physics/locate_bastille_soho_comparison.py \
  --comparison test_output/srcSEP/bastille-parker-matched-bands \
  --baseline test_output/srcSEP/bastille-parker-4rank/results.json \
  --ephemeris test_output/srcSEP/bastille-soho-1au-comparison/jpl-soho-heliocentric.txt \
  --output test_output/srcSEP/bastille-soho-1au-comparison
```

## Radiation-energy extension and GOES-8/ACE comparison

The extended pilot covers **0.10–3,000 MeV protons**. It retains the low-energy
HSTOF grid and adds a second grid sharing the 2.60 MeV endpoint. The source
is the same 10:54 UTC step at the planar shock, with the normalization and
invariant momentum slope taken from the original three HSTOF calibration
channels. The high-energy extrapolation uses that single momentum power law
and the same `λ∥ ∝ p^(1/3)` prescription. GOES and ACE enter only the
comparison. The run covers 28 h on four contiguous spatial MPI ranks and
compares each spacecraft only ahead of its adopted shock arrival. The
geometry uses 14:16:27 UTC at ACE from the center of its 16 s magnetic ramp
bracket and 14:37 UTC at GOES-8 from the terrestrial storm commencement
proxy. The latter locates the shock in the model and does not model
geomagnetic access to geosynchronous orbit. [Published arrival times](https://angeo.copernicus.org/articles/20/917/2002/angeo-20-917-2002.pdf) · [Terrestrial shock time](https://angeo.copernicus.org/articles/39/397/2021/index.html)

| Product | Comparison operator |
|---|---|
| NOAA GOES-8 EPS corrected five-minute >10, >30, >50, >60, >100 MeV channels | Integrate the modeled differential intensity from the nominal threshold to 3 GeV in PFU (`p cm⁻² s⁻¹ sr⁻¹`). NOAA's corrected thresholds have an instrument spectral response, so the ideal integral is a nominal comparison. |
| NASA OMNIWeb ACE/SIS hourly >10 and >30 MeV channels | Use the same nominal thresholds and ACE's upstream arrival time. The archive's fill values leave gaps. The SIS Science Center describes this proton quantity as an integral intensity. |
| NOAA GOES-8 HEPAD, nominal 350–420, 420–510 and 510–700 MeV bands | Compare width-averaged model intensities with the reported differential intensities for context. The archive retains galactic background and rear-entry response. The nominal band edges come from the supplied CSV. P11 is excluded because its effective-energy and integral-channel conventions differ. |

[NOAA EPS product and corrections](https://archive.data.noaa.gov/satellite-spaceweather/GOES1-15/docs/reference_documents/datanotes.html) · [ACE/SIS listing](https://omniweb.gsfc.nasa.gov/ftpbrowser/flux_ogg.html) · [ACE/SIS integral intensity convention](https://izw1.caltech.edu/SRLInternalReports/IR-111.pdf#page=21) · [HEPAD processing notes](https://www.ngdc.noaa.gov/stp/satellite/goes/doc/Note%20on%20HEPAD%20Processing.pdf) · [Event-specific GOES response caveats](https://doi.org/10.3847/1538-4357/abdf5f)

The observation table keeps native UTC intervals and raw archive values,
including explicit blanks for missing samples. Only entire intervals
within the upstream model window receive comparisons. Model values are
averaged from one-minute midpoint samples. Orbit-dependent transmission,
view-specific angular response, and detector backgrounds are outside this
pilot. The hourly spectra CSV records each model hour's upstream support in
minutes. The threshold-integral receipt bounds the numerical contribution
omitted above 3 GeV for the assumed source. HEPAD profiles are retained as
context because the nominal energy intervals cannot reproduce the full
detector response.

The high-energy solver uses 30 and 40 AU numerical buffers to check removal
of the far-boundary influence on the half-line solution. These are
shock-frame numerical distances. The focused checks cover global flux
balance, exact band integrals of two analytic power laws, changes under
refinement in space, time, and energy, and the analytic half-line solution at
the spacecraft. This is an exploratory transfer of the low-energy
precursor model to hazard energies. The diffusive equation has no onset
speed limit, the prescribed source has no event-specific high-energy
acceleration or release history, and the model ends at shock passage for
each observer. A radiation dose estimate would need energy-dependent
response or shielding and observations or modeling for the rest of the
event.

The 14 December run yielded 332 matched five-minute GOES intervals per
channel through 15 July at 14:35 UTC and six matched ACE hourly intervals
per channel from 14 July at 11:00–17:00 UTC. The fine-grid maximum
disagreement with the half-line solution was 0.312% of the per-energy
reference peak. Refinement changed a folded channel by at most 0.023% of
its peak. The assumed spectrum beyond 3 GeV contributes at most
0.211 PFU, about 2.0% of the modeled >100 MeV peak. The observed and
modeled GOES peaks are 24,000 and 52.4 PFU (>10 MeV) and 408 and
10.5 PFU (>100 MeV). The ACE >10 MeV peaks on its common coverage are
4,041 and 23.0 PFU. The GOES >100-to->10 MeV fluence ratio is 0.0144 in the
archive and 0.238 in the model over the shared intervals, so the
discrepancy also changes with energy. The HSTOF absolute normalization
remains conditional on the cross-figure phase-density convention described
above. This run measures the combined effect of the extrapolated source
and scattering law.

Use the observation files and rerun the HSTOF baseline as described above.
The extension checks every input against the SHA-256 values recorded in
the script and receipts. From the AMPS root, set `run` to a new output
directory to preserve prior results.

```sh
run=test_output/srcSEP/bastille-parker-radiation-replay
mkdir -p "$run/observations"
archive=https://www.ncei.noaa.gov/data/goes-space-environment-monitor/access/avg/2000/07/goes08/csv
for file in g08_eps_5m_20000701_20000731.csv g08_hepad_5m_20000701_20000731.csv; do
  curl -fsSL "$archive/$file" -o "$run/observations/$file"
done
curl -fsSL 'https://omniweb.gsfc.nasa.gov/cgi/nx1.cgi?spacecraft=omni_goes_sis&res=hourly&start_date=20000714&end_date=20000715&activity=retrieve&vars=12&vars=13' \
  -o "$run/observations/ace_sis_omni_hourly.html"
bundle=/data/vtenishe/sep_validation_data/bastille_day
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 mpiexec -n 4 \
  --mca oob_tcp_if_include lo --mca btl_tcp_if_include lo \
  /usr/bin/python3 -B srcSEP/validation/physics/run_bastille_parker.py \
  --bundle "$bundle" --output "$run/hstof-baseline"
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 mpiexec -n 4 \
  --mca oob_tcp_if_include lo --mca btl_tcp_if_include lo \
  /usr/bin/python3 -B srcSEP/validation/physics/compare_bastille_parker_radiation.py \
  --observations "$run/observations" \
  --baseline "$run/hstof-baseline/results.json" \
  --output "$run/high-energy"
for script in compare_bastille_parker_bands run_bastille_parker_hourly; do
  OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 mpiexec -n 4 \
    --mca oob_tcp_if_include lo --mca btl_tcp_if_include lo \
    /usr/bin/python3 -B "srcSEP/validation/physics/$script.py" \
    --bundle "$bundle" --baseline "$run/hstof-baseline/results.json" \
    --output "$run/$script"
done
```
