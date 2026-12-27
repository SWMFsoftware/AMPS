# RT post-processor: user manual

This file explains how to run the scripts of this directory. The physics, equations, algorithms and parameters are
in [README.md](README.md). The complete I3 workflow, from building AMPS through the q-fit runs and the rescaling to
these RT figures, is in [../LOG.md](../LOG.md).

Commands are given from the AMPS root of the checkout:

```sh
RT=srcHartley2/i3/RT
T=srcHartley2/i3/tools
OUT=/path/to/new/output          # anywhere outside srcHartley2/ and outside existing products
```

---

## 1. Requirements

- Python 3 with numpy and matplotlib. The production run used Python 3.12.9, numpy 2.3.2 and matplotlib 3.10.5.
  No other packages are needed: the process pool is `multiprocessing`.
- The proposal-physics scripts of 2026-12-26 (sections 4.8–4.12) also need scipy (1.16.1 was used). Test T8b of
  `tests/test_rt_full.py` needs g++.
- The converged q-fit runs: `validation_runs/i3_qfit_campaign_20261123/sa1982_vh/case{1..6}_np128/production`
  (outside git), or a rerun made as in [../LOG.md](../LOG.md), section 2. The RT itself reads only cases 3 and 5.
  The common loader opens all six, because it checks them against the campaign reference.
- CPU: `rt_thick_correction.py` and `rt_decomposition.py` are CPU-heavy (see section 6). On the Voyager cluster,
  run them on a compute node (`srun` or `sbatch`), never on the login node, which has 1 CPU. Pass the options
  `--account=general --nice=1000 --partition=normal128cores`.
- Set `MPLBACKEND=Agg` on nodes without a display. Set `PYTHONDONTWRITEBYTECODE=1` to keep `__pycache__` out of the
  source tree.

## 2. Options common to every script

All scripts take these options:

| Option | Default | Meaning |
|---|---|---|
| `--out DIR` | required | output directory; created if needed. Files go to `DIR/data/` and `DIR/figures/`, or directly into `DIR` for the Figure-4 scripts |
| `--force` | off | overwrite existing output files. Without it a script stops before it overwrites anything |
| `--campaign DIR` | `validation_runs/i3_qfit_campaign_20261123` | directory with `sa1982_vh/caseN_np<NP>/production` |
| `--np N` | 128 | rank count in the run directory names |
| `--reference FILE` | `srcHartley2/i3/campaigns/qfit_20261123/expected_results.json` | reference results of the campaign |
| `--no-reference-check` | off | for a rerun of the campaign: use the last output of each run and do not compare with the reference |
| `--user-table FILE` | `srcHartley2/i3/tools/inputs/user_q_h2o_and_g_20261224.csv` | Q(H2O) and g-factors of the plotted model (see 3.1) |
| `--obs FILE` | `srcHartley2/i3/tools/inputs/iuvs_archive122326_digitized.csv` | digitized IUVS profiles (bin edges and radiances) |

**Reference check.** With the default reference check, the loader stops unless both hold:

- each run's last output is the converged output recorded in the reference (6 for cases 1, 2, 3 and 5; 8 for case
  4; 9 for case 6);
- the model/obs ratios equal the reference to 1e-9.

This guarantees that the figures are made from the documented runs. A rerun of the campaign differs
statistically. Use `--no-reference-check` for it, and compare it with `campaigns/qfit_20261123/scripts/compare_results.py`.

These options are taken by every script of this directory, by both RT models and by the 2026-12-26 helpers
(`make_rt_reference.py`, `regime_check.py`, `audit_photolysis_shielding.py`, `make_figure4_rt_compare.py`).

**Exception:** `rt_full.py`, `make_rt_reference.py`, `regime_check.py` and `audit_photolysis_shielding.py` always
refuse to overwrite their outputs. `--force` has no effect on them.

### 2.1 How the scripts find their inputs

- **AMPS root.** It is found from the location of the script file, not from the working directory:
  - the loader in `../tools` uses its own path;
  - `rt_physics_data.py` walks up to the directory that holds
    `src/models/resonance_fluorescence/tools/generate_reference_tables.py`.

  Any working directory works.
- **Runs.** `--campaign DIR` and `--np N` give `DIR/sa1982_vh/case{1..6}_np<N>/production`. Each run directory
  must hold:
  - `PT/plots/pic.<species>.s=*.out=<K>.dat`: profiles and brightness tables. The 12-23 RT reads H and O; the
    12-26 RT also reads H₂O, OH and CO₂.
  - `i3.in`: its `#begin case:` block gives the heliocentric distance and velocity, the solar line fluxes and the
    chemistry rates (12-26 RT).
  - `case<c>.run.log`: the installed SA1982 OH rate and the line "converged after N iterations".
- **Output index K.** It is the last output of each run. Without `--no-reference-check` it must equal the output in
  `--reference`.

  Every run must be SA1982_VH and converged in that output, or the script stops. The figure loader reads all six
  cases; the RT itself reads only cases 3 and 5.
- **Q(H₂O), g and the observations:** `--user-table` and `--obs`.
- **Atomic and solar data** (12-26 RT):
  - `reference/physics_data/` next to the scripts: NIST ASD, Leiden and FISM2 (named `proposal_data/` until
    2026-12-27);
  - the AMPS fluorescence tables under `src/models/resonance_fluorescence/reference/g_factors/`.
- **RT results read by other scripts:** `--rt-json` (12-23 helpers); `--rt-old` and `--rt-new`
  (`make_figure4_rt_compare.py`); `--prod` and `--old-reference` (`make_rt_reference.py`).
- **Provenance.** Each output JSON records the paths and SHA-256 of what it read.
- **No silent fallback.** A missing or ambiguous file (for example two profile files for one species) stops the
  script with the file named.

## 3. Inputs

### 3.1 The Q(H2O) and g-factor table

- **`user_q_h2o_and_g_20261224.csv`** (default) gives the current figures. Its contents:
  - Q(H2O) of "Table 2: Water Production Rates of 3I/ATLAS";
  - the OH(0,0) and H Ly-α g-factors, given by the user on 2026-12-19;
  - the O I 130.4-nm g: 5×10⁻⁶ s⁻¹ for cases 5 and 6 (user requests of 2026-12-19 and 2026-12-21) and
    1.05×10⁻⁶ s⁻¹ for case 3 (user request of 2026-12-24).
- **`user_q_h2o_and_g_20261219.csv`** is the same table without the case-3 O I g. With it, case 3 O is plotted as
  the AMPS O I brightness × Q_user/Q_run. Use it to reproduce the products of 2026-12-21 to 2026-12-23,
  including the production RT run of 2026-12-23.

C does not depend on the O I g, only on Q_user (README.md, section 5). The thin and RT bin values written by
`rt_thick_correction.py` follow the table given.

### 3.2 The RT correction JSON

- `make_figure4_rt.py` reads C from `--rt-json`. The default is `reference/rt_correction_20261223.json`, the
  production run of 2026-12-23. That run used the 20261219 table; its C applies unchanged with the 20261224 table.
- `rt_pixel_average.py`, `rt_decomposition.py` and `rt_check_bins.py` read `--rt-json`, by default
  `<out>/data/rt_correction.json` of the same `--out`.
- `make_figure4_rt_compare.py` reads two RT files:
  - `--rt-old`: an output of `rt_thick_correction.py`; default `reference/rt_correction_20261223.json`;
  - `--rt-new`: a reference written by `make_rt_reference.py --install`; default
    `reference/rt_correction_20261226.json`.

  Both must have been made from the runs and the Q table of the figure, or the bin-1 check stops the script.
  `--rt-new` must be a reference file: the raw `rt_full` output holds many sets per case and line.

## 4. The scripts

### 4.1 `optical_depth.py`: is the coma optically thick?

```sh
python3 $RT/optical_depth.py --out $OUT
```

- Line-of-sight optical depth of H Ly-α, O I 130.4 nm and OH (0,0) (cases 3 and 5) from the run's velocity
  distribution, for the plotted columns.
- Writes `data/optical_depth.json` and `figures/optical_depth.png`.
- Prints, per case and line: the distances inside which τ_mean ≥ 1 and ≥ 0.1, the sunward τ, the column check
  (it must be 1.000), and the brightness-weighted ⟨τ⟩ in the first two bins.
- Runs in about 15 s.

### 4.2 `rt_thick_correction.py`: the Monte Carlo RT

```sh
python3 $RT/rt_thick_correction.py --smoke --out $OUT            # a few minutes, prints only
python3 $RT/rt_thick_correction.py --out $OUT [--processes 11]   # production
```

- **`--smoke`**: case 5 H and O, 32,000 samples each. It prints the timing, the photon budget and C at a few ρ,
  and writes nothing. Use it to check an installation.
- **Production** runs 11 jobs in a process pool: 6 results and 5 checks (README.md, section 8.2). `--processes`
  sets the pool size; 11 runs every job at once.
- **Reproducibility.** The tallies do not depend on the number of processes, but they do depend on the CPU type
  (README.md, section 9.1). node001–024 reproduce the stored run exactly. node025–032 give another Monte Carlo
  realization: case 3 H bin-1 RT/thin 0.777 instead of 0.795. Use `--exclude=node[025-032]` for exact
  reproduction.
- It writes:
  - `data/rt_correction.json`: C(ρ) with errors, bin values, checks and inputs (README.md, section 10);
  - `figures/rt_correction.png`: C(ρ) of the six jobs with the sector selections and the bins.
- It prints, per job:
  - β and the photon imbalance;
  - bin-1 RT/thin for the azimuthal average, the Sun line and the perpendicular sectors;
  - bin-2 RT/thin and the thin-column check.
- Last it prints the checks: the thin-limit max |C − 1| and the M256/M512 differences. Their reading is in
  README.md, section 11.2. They are FAIL as coded, for documented reasons; the bin-level values are the meaningful
  ones (see `rt_check_bins.py`).

### 4.3 `rt_pixel_average.py`: 1-D slit vs 2-D pixel means

```sh
python3 $RT/rt_pixel_average.py --out $OUT [--rt-json FILE]
```

- For each job and bin: RT/thin and RT/obs averaged along the slit (1-D, as in the figures) and over a square
  pixel (2-D).
- Writes `data/rt_pixel_average.json`. Runs in under 1 min.

### 4.4 `rt_decomposition.py`: incoming loss vs multiple scattering

```sh
python3 $RT/rt_decomposition.py --out $OUT [--rt-json FILE]
python3 $RT/rt_decomposition.py --out $OUT --plot-only --force   # redraw the figure only
```

- Reruns the six production jobs with the same random streams and two extra tallies (README.md, section 6).
- Writes `data/rt_decomposition.json` and `figures/rt_decomposition.png`.
- For each job it prints:
  - the bin-1 and bin-2 RT/thin of the three variants;
  - `full vs production max |dC|`, which must be 0.0e+00 when `--rt-json` is the RT run of the same table;
  - the photon imbalance.
- It uses 6 processes; this is fixed in the script.

### 4.5 `rt_check_bins.py`: bin-level Monte Carlo spread

```sh
python3 $RT/rt_check_bins.py --out $OUT [--rt-json FILE]
```

- Prints the bin-mean RT/thin of case 5 H and O for the production job and for the two independent check jobs
  (M256, M512). It writes nothing.
- The spread between the three is the Monte Carlo plus resolution uncertainty of the bin values. It was ±0.015 in
  bin 1 on 2026-12-23.

### 4.6 `make_figure4_rt.py`: Figure 4 with the RT-corrected model

```sh
python3 $RT/make_figure4_rt.py --out $OUT/figure4_rt [--rt-json FILE] [--user-table FILE]
```

- The archive's Figure-4 panels (cases 3 and 5; H Ly-α, O I 130.4 nm, OH) with:
  - the IUVS bins;
  - the thin model (red solid);
  - the RT-corrected model (red dashed; H and O only).
  The legend is below the panels; the bin means are in the JSON.
- It writes:
  - `case{3,5}_{H,O,OH}_rt.png` and `.eps` (linear axes), and `case{3,5}_{H,O,OH}_rt_loglog.png` and `.eps`;
  - `figure4_combined_rt.png` and `figure4_combined_rt_loglog.png`;
  - `figure4_rt_values.json`: per bin thin/obs, RT/thin and RT/obs, and their geometric means.
- **Bin-1 check.** It stops unless its bin-1 RT/thin matches the RT JSON's value to 6×10⁻⁵, for every line whose
  thin model is of the same kind (`thin_model_kind`).
  - With the 20261224 table and the 2026-12-23 reference JSON, case 3 O is of another kind (g × column instead of
    the AMPS brightness), so it is not checked; the other three lines are.
- OH has no RT curve; it is optically thin (README.md, section 7).

### 4.7 The thin-model figures in `../tools`

Run these before the RT figures. They are documented in [../LOG.md](../LOG.md):

- `make_qfit_comparison_linlog.py`: the q-fit runs as run, no rescaling;
- `make_scaled_comparison.py`: rescaled to the user Q and g, all six cases;
- `make_figure4.py`: the archive's Figure 4 with the rescaled thin model.

### 4.8 `rt_full.py`: the proposal-physics RT (2026-12-26; README.md, section 15)

```sh
python3 $RT/rt_full.py --smoke --out $OUT/smoke              # 4 short runs (legacy/full x H/O), prints only
python3 $RT/rt_full.py --out $OUT --tag TAG [--names SET1,SET2] [--lines H|O] [--cases 3,5] \
        [--n-h 2560000] [--n-o 2560000] [--sub-h 64] [--sub-o 32] [--seed 20261226] [--processes 128]
```

- **Feature sets:** `feature_sets()` in the file. The default is all 27; `full` is the configuration of the new
  figures, and `legacy` reproduces the 12-23 physics.
- **Output:** `$OUT/data/rt_full_TAG.json`, one entry per (set, case, line). Each entry holds:
  - C, C_err and the IUVS bin means with errors;
  - the budget;
  - the thin-model factors;
  - the provenance.
  It refuses to overwrite.
- **Seeds:** per entry, seed + 10·case + 1 (H) or 2 (O). Splitting the sets or lines over several jobs gives the same
  numbers.
- **CPU:** run on node001–024. The Monte Carlo reproduces only on the CPU type it was made on.
- **Memory:** about 1 GB per process.
- **Needs** scipy as well as numpy and matplotlib. The production used scipy 1.16.
- **Options:** it takes the common options of section 2 (`--campaign`, `--np`, `--no-reference-check`,
  `--user-table`, …), so it runs on any campaign of the same layout.
- **Reproducibility.** Since 2026-12-26 (after the production run) the sub-jobs are summed in sub-job order. A
  rerun with the same options on node001–024 is then bit-identical, whatever the process count.
  - The production summed in completion order, so a rerun reproduces it to rounding: about 1e-16 relative in the
    totals.
  - The stored C, rounded to 5 decimals, is the same except for rare last-digit ties.

### 4.9 `make_rt_reference.py`: checks K1–K4 and the new reference JSON

```sh
python3 $RT/make_rt_reference.py --prod "$OUT/data/rt_full_*.json" --out $OUT/reference \
        [--campaign DIR --np N --no-reference-check --user-table FILE] \
        [--old-reference FILE] [--install [--install-dir DIR] [--date YYYYMMDD]]
```

- **Run options.** Give the same run options as for the `rt_full.py` run. The bin means use the thin model of
  these runs and Q table.
- **`rt_reference_build.json`** holds:
  - checks K1–K4 (PASS/FAIL/SKIPPED);
  - the feature table (bins 1–3 with ΔC against `legacy`);
  - the thin-model factors;
  - the runs and the Q table used.
- **K4 baseline (`--old-reference`).** K4 compares the `legacy` set with an output of `rt_thick_correction.py`;
  the default is `reference/rt_correction_20261223.json`.
  - If that file was made from other runs (profile SHA-256) or another Q table (q_ratio), K4 is SKIPPED, not
    FAILED.
  - After an AMPS rerun, pass the `rt_thick_correction.py` output of the new runs.
  - The old bin values are recomputed from the old C with the current runs and Q table. Until 2026-12-26 the
    stored bins were used: case 3 O old bin 1 was 0.8674 instead of 0.8670, and K4 passed either way.
- **`--install`** also writes `<install-dir>/rt_correction_<date>.json`: the full set, in the layout of the 12-23
  file, with `thin_model_kind` set from the Q table.
  - The default install directory is `reference/` next to the script; the default date is today.
  - For a rerun, give `--install-dir` outside `srcHartley2/`, and copy the file into `reference/` only once you
    want it as the new default.
  - It refuses to overwrite.

### 4.10 `make_figure4_rt_compare.py`: thin, old RT, new RT, IUVS

```sh
python3 $RT/make_figure4_rt_compare.py --out $OUT/figure4_compare [--rt-old FILE] [--rt-new FILE] [--user-table FILE] \
        [--no-thin-factors]
```

- **Curves:**
  - red solid: thin;
  - red dashed: `reference/rt_correction_20261223.json` (O_J2);
  - blue: thin × Φ × C of `reference/rt_correction_20261226.json` (O = evolved populations);
  - black: IUVS.
  OH is thin.
- **Thin-model factors Φ** (applied since 2026-12-27, user decision; README section 15.10):
  - Φ(ρ) = excitation_per_atom × phase_factor_P / `systematics.g_ref_s-1`, from the `--rt-new` file. It is the
    thin brightness per atom of the new physics relative to one atom at rest at ṙ (H 1s, O ³P2).
  - The script checks that its bin means in bins 1–3 equal `systematics.thin_level_factor_bins` (≤ 1e-6).
  - `--no-thin-factors` sets Φ = 1: the 12-26 figures (blue = thin × C).
  - The values JSON gives Φ, C and Φ × C for each bin (`new_thin_factor`, `new_C_over_thin`, `new_rt_over_thin`).
- **Outputs:**
  - `case{3,5}_{H,O,OH}_rt_compare{,_loglog}.{png,eps}`;
  - `figure4_combined_rt_compare{,_loglog}.png`;
  - `figure4_rt_compare_values.json`.
- **Check:** it stops unless bin-1 RT/thin with C alone equals each JSON's own bin value to 6×10⁻⁵, for lines with
  the same kind of thin model.

### 4.11 `regime_check.py` and `audit_photolysis_shielding.py`

```sh
python3 $RT/regime_check.py                --out $OUT/regime
python3 $RT/audit_photolysis_shielding.py  --out $OUT/audit
```

- **`regime_check.py`:** a τ0, stimulated emission, upper-level quenching and O(³P) fine-structure collision radii
  per case and line.
- **`audit_photolysis_shielding.py`:** shielded vs thin photolysis of H₂O, OH and CO₂, from FISM2 × Leiden on an
  (r, μ) grid. It reports the share of events with τ_J > 0.05 and the event deficit.

- Both take the common run options of section 2 and write one JSON, print a table, and take under a minute.
- The audit's FISM2 spectra are fixed to the case epochs of the 2026-11-23 campaign. Runs for other epochs need
  new FISM2 files and a new entry in its `FISM` table.

### 4.12 `run_rt_postprocessing.sh`: the whole chain as one batch job

```sh
sbatch -o /path/slurm_%j.out $RT/run_rt_postprocessing.sh CAMPAIGN OUT [--np N] [--user-table FILE] [--obs FILE]
```

Submit it from the AMPS root. It runs on one node of node001–024 (128 CPUs, at most 4 h) and writes only below
`OUT`, which must not exist yet.

**Steps** (logs in `OUT/logs/<step>.log`, start and end times in `OUT/logs/steps.txt`, environment in
`OUT/logs/env.txt`):

| Step | Script | Output |
|---|---|---|
| `rt_old` | `rt_thick_correction.py`, 11 processes, in parallel with `rt_new` | `OUT/rt_old/data/rt_correction.json` |
| `rt_new` | `rt_full.py` | `OUT/rt_new/data/rt_full_all.json` |
| `reference` | `make_rt_reference.py`, K4 against `rt_old`, `--install-dir OUT/reference` | `OUT/reference/` |
| `figures` | `make_figure4_rt_compare.py` with the two RT files | `OUT/figure4_compare/` |
| `regime` | `regime_check.py` | `OUT/regime/` |
| `audit` | `audit_photolysis_shielding.py` | `OUT/audit/` |

**Options and environment:**

- `--no-reference-check` is added unless `REFERENCE_CHECK=1`.
- `NAMES`: the `rt_full` feature sets. The default is all 27. For about a quarter of the cost use
  `NAMES=legacy,full,check_thin_limit_full,check_M256_full,check_M512_full`; this still gives the figures and all
  four checks.
- `N_H`, `N_O`: samples per entry; the default is 2.56 M.
- `OLD_RT_JSON`: an existing `rt_thick_correction.py` output of the same runs; it skips step `rt_old`.
- `RT_DATE`: the date in the reference file name.
- `PROCS`: the number of worker processes.

**Exit status:** 0 when every step ran; 1 when a step failed (see `steps.txt`); 2 for a usage error. A check FAIL
inside a step does not stop the chain; read the `checks:` lines at the end of `steps.txt`.

## 5. Run order and examples

### 5.1 Current figures only, with the stored RT run (a few minutes)

```sh
export MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
python3 $T/make_figure4.py      --out $OUT/figure4
python3 $RT/make_figure4_rt.py  --out $OUT/figure4_rt
```

These reproduce the figures of `validation_runs/i3_figure4_122326_20261223/case3_O_g105/`.

### 5.2 The full RT chain (about 50 min on node001–024, 30 min on node025–032; 16 cores)

```sh
srun --partition=normal128cores --account=general --nice=1000 --exclude='node[025-032]' --ntasks=1 \
     --cpus-per-task=16 --mem=64G --time=02:00:00 bash -c "
export MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
python3 $RT/optical_depth.py        --out $OUT --user-table $T/inputs/user_q_h2o_and_g_20261219.csv
python3 $RT/rt_thick_correction.py  --out $OUT --user-table $T/inputs/user_q_h2o_and_g_20261219.csv
python3 $RT/rt_pixel_average.py     --out $OUT --user-table $T/inputs/user_q_h2o_and_g_20261219.csv
python3 $RT/rt_decomposition.py     --out $OUT --user-table $T/inputs/user_q_h2o_and_g_20261219.csv
python3 $RT/rt_check_bins.py        --out $OUT --user-table $T/inputs/user_q_h2o_and_g_20261219.csv
python3 $RT/make_figure4_rt.py      --out $OUT/figure4_rt --rt-json $OUT/data/rt_correction.json
"
```

- With the 20261219 table and on node001–024, `data/rt_correction.json` equals
  `reference/rt_correction_20261223.json` in every number (except the added `thin_model_kind`).
- With the default table, C is the same. The case-3 O thin and RT bin values then follow g × column.
- The last line draws the current figures (default table) with the C of this run.

### 5.3 Same as a batch job

`validation_runs/i3_repo_postprocess_check_20261224/check_job.sbatch` (outside git) runs every script of this
directory and `../tools`, followed by the comparison with the original products. Use it as a template.

### 5.4 The proposal-physics RT and the four-curve figures (about 25 min on 3 nodes of node001–024)

The production of 2026-12-26 ran as three jobs:
`validation_runs/i3_rt_proposal_physics_20261226/runs/prod1/run_prod.sh` (outside git), invoked as
`sbatch run_prod.sh <tag> <lines> <cases>` with `prod_h3 H 3`, `prod_h5 H 5` and `prod_o O 3,5`. Each job runs:

```sh
python3 -B $RT/rt_full.py --out $OUT --tag prod_h3 --lines H --cases 3 --processes 128   # 8 min
python3 -B $RT/rt_full.py --out $OUT --tag prod_h5 --lines H --cases 5 --processes 128   # 21 min
python3 -B $RT/rt_full.py --out $OUT --tag prod_o  --lines O --cases 3,5 --processes 128 # 15 min
```

Then, on one node:

```sh
python3 -B $RT/make_rt_reference.py --prod "$OUT/data/rt_full_prod_*.json" --out $OUT/reference   # 1 min
python3 -B $RT/make_figure4_rt_compare.py --out $OUT/figure4_compare                            # 1 min
```

- The figure script uses the stored `reference/rt_correction_20261226.json` unless `--rt-new` names another file.
  Add `--install --date YYYYMMDD` to `make_rt_reference.py` to write a new dated reference file.
- On node001–024, a rerun with the same options reproduces the stored JSON to rounding (section 4.8): about 1e-16
  relative; C to 5 decimals is the same except for rare last-digit ties.

### 5.5 After an AMPS rerun (both RT models)

1. **Check the run directory.** It must hold `CAMPAIGN/sa1982_vh/case{1..6}_np<N>/production`:
   - every run converged ("converged after N iterations" in `case<c>.run.log`) with SA1982_VH OH loss;
   - the profiles of H, O, H₂O, OH and CO₂, and the brightness tables, in `PT/plots/` for the last output.
2. **Run the chain** (about 55 min; section 4.12):
   ```sh
   cd <AMPS root>
   sbatch -o /path/to/new/slurm_%j.out srcHartley2/i3/RT/run_rt_postprocessing.sh \
          /path/to/new/campaign /path/to/new/postprocessing [--np N] [--user-table FILE]
   ```
   If Q(H₂O) or the g-factors change, write a new table in the format of
   `../tools/inputs/user_q_h2o_and_g_20261224.csv` and pass it with `--user-table`.
3. **Read the outcome:**
   - `OUT/logs/steps.txt`: every step should end with exit 0;
   - the `checks:` lines: K1–K4 should PASS. K4 now compares with the 12-23 model run on the same new runs;
   - the regime and audit JSONs.
4. **Use the products:**
   - `OUT/figure4_compare/`: thin, old RT, new RT (with the thin-model factors) and IUVS; individual png and eps;
     combined png; linear and log-log;
   - `OUT/reference/rt_correction_<date>.json`: the new-physics C of the new runs;
   - `OUT/rt_old/data/rt_correction.json`: the 12-23-physics C of the new runs.

   To make them the repository defaults, copy the two JSONs into `reference/` under new dated names. Then change
   `RT_OLD`/`RT_NEW` in `make_figure4_rt_compare.py` and `RTJSON` in `make_figure4_rt.py`, or pass the files with
   `--rt-old`/`--rt-new`/`--rt-json`. The existing reference files stay unchanged.

The same steps by hand, without the batch script:

```sh
COMMON="--campaign /path/to/new/campaign --no-reference-check"      # + --np N, --user-table FILE
python3 -B $RT/rt_thick_correction.py $COMMON --out $OUT/rt_old                                   # ~25 min, 11 processes
python3 -B $RT/rt_full.py $COMMON --out $OUT/rt_new --tag all --processes 128                     # ~45 min
python3 -B $RT/make_rt_reference.py $COMMON --prod "$OUT/rt_new/data/rt_full_all.json" --out $OUT/reference \
        --old-reference $OUT/rt_old/data/rt_correction.json --install --install-dir $OUT/reference
python3 -B $RT/make_figure4_rt_compare.py $COMMON --out $OUT/figure4_compare \
        --rt-old $OUT/rt_old/data/rt_correction.json --rt-new $OUT/reference/rt_correction_<date>.json
python3 -B $RT/regime_check.py $COMMON --out $OUT/regime
python3 -B $RT/audit_photolysis_shielding.py $COMMON --out $OUT/audit
```

The 12-23 helpers (`optical_depth.py`, `rt_pixel_average.py`, `rt_decomposition.py`, `rt_check_bins.py`,
`make_figure4_rt.py`) take the same `$COMMON` (section 5.2).

## 6. Run times

Measured on 2026-12-24 with 16 CPUs allocated (verification jobs 257302 and 257282):

| Step | node019 (EPYC 7763) | node030 (EPYC 9554) |
|---|---|---|
| `optical_depth.py` | 19 s | 11 s |
| `rt_thick_correction.py` (11 processes) | 23 min 13 s | 15 min 7 s |
| `rt_pixel_average.py` | 30 s | 25 s |
| `rt_decomposition.py` (6 processes) | 23 min 32 s | 15 min 6 s |
| `rt_check_bins.py` | 6 s | 4 s |
| `make_figure4.py`, `make_figure4_rt.py` | 44 s each | 33 s each |

The node025–032 EPYC 9554 nodes are about 1.85 times faster than node001–024 (EPYC 7763).

The proposal-physics RT of 2026-12-26, 128 processes on node001 or node024 (EPYC 7763):

| Step | Wall time |
|---|---|
| `rt_full.py`, H case 3, all sets | 8 min |
| `rt_full.py`, H case 5, all sets | 21 min |
| `rt_full.py`, O cases 3 and 5, all sets | 15 min |
| `make_rt_reference.py`, `make_figure4_rt_compare.py`, `regime_check.py`, `audit_photolysis_shielding.py` | under 1 min each |
| `tests/test_rt_full.py` (2 CPUs) | about 3 min |

## 7. Tests

```sh
python3 -B -m unittest discover -s $RT/tests -v     # 8 tests, a few seconds
```

These are analytic-oracle tests of the kernels (README.md, section 11.1). On 2026-12-24 all 8 passed. The run
prints one harmless numpy warning (`nanstd` of empty batch groups in the tiny synthetic run).

```sh
python3 -B $RT/tests/test_rt_full.py                  # 10 tests of section 15, about 3 min (compute node)
```

- These are plain functions (also runnable with pytest), so `unittest discover` does not run them.
- On 2026-12-26: 7 PASS / 3 FAIL / 0 ERROR (T4c, T4d, T8). The FAILs are recorded with their causes in README.md,
  section 15.5; their criteria were not changed.
- T8b compiles `tests/ikl_driver.cpp` with the unchanged AMPS `resonance_fluorescence.cpp` (g++) in a temporary
  directory under `tests/`, because `/tmp` is mounted noexec on the compute nodes.

## 8. Reproduction record

`validation_runs/i3_repo_postprocess_check_20261224/` (outside git) holds the run of every script of this directory
and of `../tools` from the repository, compared with the original products of 2026-12-21 to 2026-12-24:

- the job script `check_job.sbatch`;
- the comparison script `compare.py`, whose criteria were fixed before the run;
- the log, `result.json` and `README.md` with the outcome.

Outcome:

- **Attempt 4** (job 257302, node019, EPYC 7763, the CPU type of the originals): **16 PASS / 0 FAIL / 0 ERROR**.
  Every CSV and PNG is byte-identical, and every number of the listed JSON sections is equal.
- **Attempt 3** (job 257282, node030, EPYC 9554): **4 PASS / 12 FAIL / 0 ERROR**.
  - CSV and PNG files are byte-identical.
  - JSON numbers differ in the last bits, and the H Monte Carlo realizations differ. The cause is the CPU type
    (README.md, section 9.1).
  - Kept in `attempt3_job257282_node030_FAIL/`.
- **Attempt 1:** infrastructure ERROR (`/usr/bin/time` is missing on the compute nodes).
- **Attempt 2:** stopped on a bug in the repository copies (a string passed to the hash helper), fixed before
  attempt 3.

## 9. Troubleshooting

| Message | Cause and remedy |
|---|---|
| `no output directory (--out)` | give `--out` |
| `refusing to overwrite ... (use --force or another --out)` | the output exists. Choose a new `--out`, or add `--force` if replacing it is intended |
| `case N: last output K, expected K0 (reference expected_results.json)` | the run continued, or is a rerun. For a rerun use `--no-reference-check` |
| `case N SP: ... differs from expected_results.json ...` | the run files are not the documented ones. Check `--campaign` and `--np` |
| `case N: not SA1982_VH (...)`, `output K is not the converged window`, `not the converged SA1982_VH output` | the run directory is not a converged SA1982_VH run of the q-fit campaign |
| `case N: Table-2 interval ... vs observation mid-times ...` | the rows of `--user-table` do not follow the case order of `srcHartley2/i3/reference/i3_cases.csv` |
| `case N: g table (r, V) = (...) is not the run's (...)` | a row of `--user-table` belongs to another case |
| `case N KEY: bin-1 RT/thin ... != ...` (`make_figure4_rt.py`) | `--rt-json` was made for different runs or a different Q table. Use the RT JSON made for the same runs and Q |
| `...: expected one velocity file for SP output K, found [...]` | the run directory is incomplete, or the output index is wrong |
| very slow `rt_thick_correction.py` | it is running on the login node, or with too few CPUs. Use a compute node with ≥ 11 CPUs |
| `RuntimeWarning: Degrees of freedom <= 0` | harmless: `nanstd` over batch groups without photons in a ρ bin |
| files missing on the login node after a job | NFS delay; wait a minute |
| `run (submit) from the AMPS root ...` (`run_rt_postprocessing.sh`) | submit the job from the directory that holds `srcHartley2/` |
| `... exists; choose a new OUT` | `run_rt_postprocessing.sh`, `rt_full.py` and `make_rt_reference.py` never overwrite. Use a new directory |
| `K4 ... SKIPPED` | the `--old-reference` file was made from other runs or another Q table. Pass the `rt_thick_correction.py` output of the same runs |
| `case N KEY new: bin-1 RT/thin ... != ...` (`make_figure4_rt_compare.py`) | `--rt-new` (or `--rt-old`) belongs to other runs or another Q table, or `--rt-new` is a raw `rt_full` output instead of a reference file |
| `... has no thin-model factors ...; use --no-thin-factors` (`make_figure4_rt_compare.py`) | `--rt-new` lacks `systematics` or the azimuthal-average factor arrays. Use a reference from `make_rt_reference.py --install`, or pass `--no-thin-factors` |
| `case N KEY: bin-k Phi ... != ...` (`make_figure4_rt_compare.py`) | the thin model differs from the one of the RT reference (runs, Q table or kind) |
| `KeyError: ('full', 3, 'H')` (`make_rt_reference.py --install`) | the `rt_full` run lacked the set `full` or one of the lines; include `full` and both lines |
| `Permission denied` for `ikl_driver` (T8b) | `/tmp` is noexec on the compute nodes. The test builds in `tests/`; keep that directory writable |
