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
