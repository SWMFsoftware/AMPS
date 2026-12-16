  Run the qualified case with:

  mpiexec -n 4 ./amps \
    --input srcSEP/examples/reduced-shock/field_line.in \
    --reduced-shock-event srcSEP/examples/reduced-shock/positive_1au.event \
    --total-iterations 208 \
    --coupling off --cascade off --reflection off --shock-injection off

run test:
srcSEP/test/run_step1_tests.sh

=============================================================================
## Bastille Day 48-hour Parker pilot and comparison
commit 33e05082f16c5b76736ed199435ac843c2ff3fc5

Run from the AMPS root with GNU C++17, `make`, Python, NumPy, Matplotlib,
and `cdflib` available. The commands use the retained pre-extension model
receipt and pinned observation bundles at the paths below. The runner
builds and links the pilot in the new run directory, then runs four
independent histories. This is the trial with injection switched off after
the modeled shock passes 1 AU.

```sh
pilot=srcSEP/validation/physics/bastille_moving_shock
evidence=test_output/srcSEP
archive=/data/vtenishe/sep_validation_data/bastille_day
noaa="$evidence/bastille-48h.dkZytiN0/observations/admitted/SHA256SUMS"
context="$evidence/bastille-48h-multi-observer.R3o4hFZo/context/SHA256SUMS"
run=$(mktemp -d "$evidence/bastille-48h.XXXXXXXX")

# Compile the coronal libraries and tube pilot, then run the 48-hour continuation.
MAKEFLAGS=-j6 /usr/bin/python3 -B "$pilot/run_tube_pilot.py" "$run/matrix" \
  --suite decay --passive-hours 48 --jobs 4

# Join the hourly model spectra to the pinned spacecraft data and plot them.
PYTHONPATH="/data/vtenishe/sep_validation_data/tools/python${PYTHONPATH:+:$PYTHONPATH}" \
MPLCONFIGDIR="$run/mpl" /usr/bin/python3 -B "$pilot/compare_decay.py" \
  "$run/matrix" "$evidence/bastille-matched-pilot.UUoRYupU/matrix/results.json" \
  "$noaa" 4b7f1a74dffbaa66318b5af675cd53b3533dcdbfcb5203dba3ac96219925d2a3 \
  "$run/comparison" \
  --event-context "$archive/SHA256SUMS" \
    85db7d2848e777bda9d7ea6cbb8efba2e04feb226ed386541485ee73e01a6f10 \
  --particle-supplement "$context" \
    2bb9e06d19f56f1ae06d9168035d09efd8698ab12519a3100c624d8b9ee56b69 \
  --additional-supplement "$archive/particle-spectra-wind-sampex-goes10-v1/SHA256SUMS" \
    0f4c8f3ae6ea4ffb886c9e7403822e5b202945ec303fb6f966dcc7acdc4e96cb \
  --all-spectra
```

Look in `$run/comparison/` for `bastille-differential-hours.png` (before
shock passage), `bastille-48h-spectra.png` (after passage),
`bastille-hourly-spectra-all.pdf` (all 75 complete UTC hours),
`bastille-48h-integral.png`, and `comparison.csv`.
==============================================================================================

## Bastille Day active shock and post-passage scattering

**Implementation commit** `5fb21cd92dd68b61ddae0360dcb569099b2ebbbc`
(16 December 2026, 17:36:41 CST, UTC−06:00).
**Archived run** 16 December 2026, approximately 16:32–16:40 CST.
The run preceded the commit. Its recorded source digests match the
committed files. [Run provenance](../test_output/srcSEP/bastille-post-passage-pilot-v1/provenance.json)

The active cases continue injecting and accelerating particles after the
shock passes 1 AU. The prescribed resonant scattering removes the large
rebound seen with the broad confinement layer. Between 15–16 and
18–19 UTC on 15 July 2000, the >10 MeV intensity falls to 65% of its
initial value in the resonant/Parker run and to 50% in GOES-8. The model
starts at 1.57 pfu versus 13,333 pfu observed. Tracking the two particle
populations shows that the modeled sheath intensity comes overwhelmingly
from particles already present at passage. [Comparison receipt](../test_output/srcSEP/bastille-post-passage-pilot-v1/figures/comparison.json)

Run from the AMPS root with GNU C++17, `make`, Python 3, NumPy, Matplotlib,
and `cdflib`. Use the pinned observation manifests below. The standalone
launcher builds `tube-pilot`, generates the case inputs, and runs seven
independent single-process histories through 17 July 2000, 14:37 UTC.
The launcher adds `resonant-v1` to the generated `continuation.txt` for
the resonant runs. The main AMPS input file needs no edits.

```sh
pilot=srcSEP/validation/physics/bastille_moving_shock
evidence=test_output/srcSEP
data=/data/vtenishe/sep_validation_data
archive="$data/bastille_day"
run=$(mktemp -d "$evidence/bastille-post-passage.XXXXXXXX")
cp "$pilot/post_passage_pilot_v1.json" "$run/frozen-design.json"

# Build the pilot and run the full histories in parallel.
MAKEFLAGS=-j8 /usr/bin/python3 -B "$pilot/run_beyond_1au.py" "$run/full" \
  --suite post-passage --jobs 7 --case thin-parker --case thin-bohm \
  --case resonant-parker --case resonant-bohm --case resonant-parker-zero-work \
  --case resonant-parker-extended-caps --case broad-parker

# Reuse the executable for the finer-grid run through the nominal sheath.
/usr/bin/python3 -B "$pilot/run_beyond_1au.py" "$run/refined-sheath" \
  --suite post-passage --case resonant-parker-refined \
  --stop-at 2000-07-15T19:00:00Z --executable "$run/full/tube-pilot"

# Check the manifests and plot the comparisons at 1 AU.
PYTHONPATH="$data/tools/python${PYTHONPATH:+:$PYTHONPATH}" MPLCONFIGDIR="$run/mpl" \
  /usr/bin/python3 -B "$pilot/compare_post_passage.py" \
  "$run/full" "$run/frozen-design.json" "$run/figures" \
  --refined "$run/refined-sheath" --all-hours --observations \
  "$evidence/bastille-48h.dkZytiN0/observations/admitted/SHA256SUMS" \
  "$archive/SHA256SUMS" \
  "$evidence/bastille-48h-multi-observer.R3o4hFZo/context/SHA256SUMS" \
  "$archive/particle-spectra-wind-sampex-goes10-v1/SHA256SUMS"
```

The build log is in `$run/full/build.log`. Look in `$run/figures/` for
`post-passage-intensity.pdf`, `post-passage-spectra-sheath.pdf`,
`post-passage-spectra-all-hours.pdf`, `post-passage-cohorts.pdf`, and
`comparison.csv`. The plots compare prescribed-scattering pilot results
with archived data. Formal event validation remains **SKIP**.
