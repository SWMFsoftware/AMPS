# Bastille Day single-field-line pilot

This conditional 15 July 2000 comparison evolves the same finite-age proton
source and incoming waves with the compiled Track A resonant collision
generator and Track B resolved rate table. A standalone kinetic finite-volume
driver integrates both along one straight, uniform field line in the upstream
shock frame. Track A evolves both helicities of the occupied propagation
branch. Track B uses the sum for that branch. The AMPS production Track B
exchange currently admits one occupied propagation branch. Both models
therefore use the outward branch. The pilot scope is the compiled collision
kernels with spatial transport and instrument sampling in the standalone
driver. [Production branch guard](../../legacy_b9_exchange.cpp#L402)

## Setup

- The line adopts the near-exposure ACE mean-field direction and magnitude
  (9.86 nT), the near-exposure SOHO proton density (3.77 cm⁻³) and a radial
  582.5 km/s solar wind. It uses the published Wind normal and 1,150 km/s
  normal speed. The resulting shock-frame inward flow along the line is
  728.8 km/s and the outward Alfvén speed relative to the plasma is
  110.8 km/s. Spacecraft sample an approaching shock on the same line
  using the midpoints of their respective ACE and SOHO shock brackets.
- At the shock, prescribe a gyrotropic reservoir over the outgoing
  half-range of transport characteristics. Remove particles that return.
  Use a constant source from the 14 July 10:54 UTC CME launch proxy,
  between 0.15 and 2 MeV in the wave frame. A power law in plasma-frame
  velocity-space phase density uses the published shock slope and a shared
  normalization of 7.32 × 10⁻⁴ s³ km⁻⁶ sr⁻¹ at 0.483 MeV. The normalization
  is the near HSTOF marker extrapolated to the shock with the historical
  frozen diffusion length. The pilot adopts a unit slab fraction and omits
  focusing, cascade and shock return.
- Give both models the accepted magnetic variance density
  `2e5 (k/6.37e-8)^(-5/3) nT^2 m` on the common band
  `[3.5e-8, 8.1005e-7] rad/m` (128 bins, upper edge at `k d_i = 0.095`
  for a proton-only plasma). Start Track A with equal helicity shares.
  Initialize all cells and incoming wave characteristics with this spectrum.
  The far boundary at 0.75 AU has no incoming event particles. Each model
  runs a live wave arm and a frozen arm retaining the initial scattering.
- Apply conservative first-order upwind fluxes for particle and wave
  advection. Apply the compiled pitch generator with backward Euler at
  each position. Use the pitch flux to account for signed `−ΔK/2`
  magnetic energy changes. Check the cached generator against a second
  direct kernel evaluation using perturbed powers. The driver checks the
  collision exchange against independently decoded particle energies and
  checks in-domain particle number and wave power against boundary fluxes.

## Observation comparison

The ACE panels use native 16 s vector records in the three original 90-minute
precursor exposures. They plot the measured one-sided magnetic trace
periodogram and track predictions in spacecraft frequency. Each prediction
is conservatively Doppler-mapped with the local measured field direction and
averaged using squared Hann weights. The reported magnetic power integrates a
9 mHz centered octave. The trace can include non-slab power and waves in both
directions, while the forecast represents the occupied slab branch.

The proton row uses the published 0.483 MeV HSTOF marker in each exposure.
The model averages over the published longitude and latitude acceptance with
a uniform aperture response, using local ACE field direction and a
spacecraft-to-plasma velocity correction. The observations are a single
digitization of the original Figure 2 raster. A calibrated energy response,
an independent replicate digitization and uncertainty in the ambient transfer
remain prerequisites for a scored observational comparison. The historical
distance labels distinguish the windows. The two spacecraft follow their own
geometry and ramp times within each window. [Data and ambient caveats](BASTILLE_20000715_OBSERVATIONAL_VALIDATION_PROPOSAL.md) · [Bamert et al.](https://doi.org/10.1086/381962)

## Reproduction

Run from the AMPS root with GCC-compatible C++14, NumPy, Pillow and Matplotlib.
The runner verifies the external manifest before building. The two model
processes run concurrently and each runs both feedback arms.

```sh
bundle=/data/vtenishe/sep_validation_data/bastille_day
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/validation/physics/run_bastille_line.py \
  --bundle "$bundle" --output test_output/srcSEP/bastille-line-pilot
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/validation/physics/run_bastille_line.py \
  --bundle "$bundle" --output test_output/srcSEP/bastille-line-refined \
  --cells 144 --pitch 64 --energies 24
ASAN_OPTIONS=detect_leaks=0 OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B \
  srcSEP/validation/physics/run_bastille_line.py --bundle "$bundle" \
  --output test_output/srcSEP/bastille-line-sanitized --smoke \
  --cells 12 --pitch 16 --energies 7
```

Use a fresh output directory for each invocation. The driver writes the
shared deck, each original model trace, each ledger, a spectral CSV, a
comparison CSV and a four-panel figure. The results receipt records the build,
input hashes, process durations and the observations used for comparison.
The shortened sanitizer run checks the driver at source turn-on. In the
current sandbox LeakSanitizer requires ptrace and is disabled for that run.

## 14 December 2026 pilot results

| Observable | ACE or SOHO | Track A live | Track B live |
| --- | ---: | ---: | ---: |
| Inner ACE octave power (nT²) | 0.09120 | 0.007100 | 0.007099 |
| Inner octave gain above the respective frozen arm | — | 3.66% | 3.65% |
| HSTOF outer-to-near phase-density ratio | 0.252 | 1.003 | 1.003 |

On the refined grid the live models differ by at most 0.018% in octave power
and 0.024% in phase density across the three windows. Refining the spatial,
pitch and energy grids changed the reported powers by at most 0.011% and the
individual proton phase densities by at most 0.47%. The large deviations from
the data persist on both meshes. The small proton-model differences are below
the mesh sensitivity.

The finite wavenumber band limits outward resonant protons to shock-frame
velocities above about +546 km/s over the trial energy range. The pitch
generator therefore cannot scatter that outward resonant population onto
characteristics traveling back to the shock. Both runs produce little
attenuation between the HSTOF windows despite their wave response. The
numerical rate readback and conservation checks passed on both grids, and
neither model refused a payment. The ASan/UBSan turn-on smoke and the existing
B12 compiled-slab smoke regression also completed.
