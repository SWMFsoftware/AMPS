# Phase 5 paired snapshot metrics

Run the scorer on the baseline and downstream, lateral, or impulse directories from the [Phase 5 launcher](phase5_cases.py). The input geometry is the fixed central C16 body-free wind mesh. The scorer reads the common physical configuration, archive receipts and all owned-leaf and energy samples. A successful comparison certifies the extraction and pairing. Interpret the results alongside the campaign's response, conservation and activity checks.

```bash
python3 -B test/particle_population/phase5_metrics.py \
  "$baseline" "$active" --statistics "$phase4_statistics" > phase5-metrics.json
python3 -B test/particle_population/phase5_metrics_test.py
```

The expected sample steps are `0, 1, 2` for the two-push screens and every tenth push from launch for 50, 150, 600 and 1200 pushes. The physical step is 0.1 s. A run without a completion receipt is `SKIPPED`. A failed run, wrong configuration, missing or duplicate sample, changed leaf owner, unmatched launch state, or invalid output archive is `ERROR`.

The four Phase 4 body-free primary metrics are the inflow magnetic perturbation RMS, upstream ion speed along the inflow, wake ion density divided by inlet density, and pooled wake electron temperature. The scorer uses the frozen Phase 4 masks and processes each sample independently. `startup` summarizes available paired samples through 40 s. `window_41_60_s` contains the 20 paired one-second samples when available. Supply the archived Phase 4 statistics JSON to compare the absolute mean difference with the corresponding solver's recorded margin for a complete warm 41–60 s history on the matching physical card. These one-pair distances are descriptive.

Each named region and the whole box report both runs' volume-weighted perturbation RMS, species density, velocity, pooled temperature, and local directional temperatures. The pool weights a cell by its represented number from density times physical volume. The pooled scalar temperature includes between-cell bulk variance. The local directional temperatures retain the cell magnetic directions. Anisotropy is their represented-number-weighted perpendicular-to-parallel temperature ratio, with null for a zero parallel denominator or unavailable direction. Directional coverage records the fraction of regional represented number with a defined magnetic direction. Empty cells contribute geometric volume. Empty species have zero density and null velocity and temperature. Individual weights and lineage are unavailable in these files, so effective sample count is null.

`active_minus_baseline` within each region compares the magnetic and electric field vectors and laboratory current at the same physical leaf. It records the volume-weighted vector mean, volume-weighted RMS vector magnitude, peak vector magnitude, and maximum absolute component magnitudes. Field differences use nT and mV/m. Current differences use A/m². The published current is the represented-weight laboratory current in the plasma snapshots. The energy section uses the production kinetic, corner-lumped electric and reduced-light-speed magnetic energies from `science-history.csv`, with differences formed by component before summation and normalized to common launch total when that total is positive.

## Stage report

```bash
python3 -B test/particle_population/phase5_metrics_stage.py \
  "$runs/screen150" "$runs/screen600" --statistics "$phase4_statistics" > stage-metrics.json
python3 -B test/particle_population/phase5_metrics_stage.py \
  "$runs/lateral150" --baselines "$runs/screen150" --arm lateral > stage-metrics-lateral.json
```

The stage report defaults to warm downstream pairs for seeds 8301–8304 and both solvers. Pass `--arm lateral` or `--arm impulse` for the corresponding separate campaign, or `--seeds 8301 --thermal warm cold` for the seed and temperatures in the smoke screens. Supply `--baselines PATH` to use an existing set of matching baseline runs for a single active stage. Each named stage, solver and thermal setting receives its own report. The scoring units are paired seed histories. Within each stage, the tool reports the per-seed window means, sample standard deviation of the paired differences and Pearson correlation of candidate and baseline seed means, when the seed histories vary. Incomplete groups identify the missing seed receipts and preserve the available exploration results.

Each output time also reports the across-seed mean and spread in the regional field and pressure records. Pooled scalar pressure uses the pooled temperature and represented number density. Local directional pressure uses the represented number for which B defines a direction and divides by the full region volume. Its coverage and the perpendicular-to-parallel temperature ratio accompany the pressure estimates. The field histories include changes in the individual arm perturbation RMS and the magnitude of spatially paired field and current differences. The stage report measures neither run time nor statistical qualification.

## Sample inventory and spectrum gate

```bash
python3 -B test/particle_population/phase5_samples.py "$active" > sampled-inventory.json
```

The gate joins each complete 7,680-leaf sample to the corresponding after-transaction census, including the initial launch sample. Per species, it checks the exact count and compares the sum of density times volume with the census converted from solver weight to physical represented number once. The relative bound is `2e-13` of the committed represented number. The sum of the spectrum bins, including the underflow and overflow bins, must agree with the sampled represented number to `1e-12`. A zero reference requires exact zero discrepancy. Body-free samples require the unavailable retained-charge representation and the absence of surface contact and fluence outputs. The campaign's separate physical boundary ledger checks the complete sequence of unsampled pushes.
