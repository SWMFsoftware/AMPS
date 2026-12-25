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
  sets the pool size; 11 runs every job at once. The tallies do not depend on the number of processes.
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

## 5. Run order and examples

### 5.1 Current figures only, with the stored RT run (a few minutes)

```sh
export MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
python3 $T/make_figure4.py      --out $OUT/figure4
python3 $RT/make_figure4_rt.py  --out $OUT/figure4_rt
```

These reproduce the figures of `validation_runs/i3_figure4_122326_20261223/case3_O_g105/`.

### 5.2 The full RT chain (about 35-40 min on 16 cores)

```sh
srun --partition=normal128cores --account=general --nice=1000 --ntasks=1 --cpus-per-task=16 --mem=64G \
     --time=02:00:00 bash -c "
export MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
python3 $RT/optical_depth.py        --out $OUT --user-table $T/inputs/user_q_h2o_and_g_20261219.csv
python3 $RT/rt_thick_correction.py  --out $OUT --user-table $T/inputs/user_q_h2o_and_g_20261219.csv
python3 $RT/rt_pixel_average.py     --out $OUT --user-table $T/inputs/user_q_h2o_and_g_20261219.csv
python3 $RT/rt_decomposition.py     --out $OUT --user-table $T/inputs/user_q_h2o_and_g_20261219.csv
python3 $RT/rt_check_bins.py        --out $OUT --user-table $T/inputs/user_q_h2o_and_g_20261219.csv
python3 $RT/make_figure4_rt.py      --out $OUT/figure4_rt --rt-json $OUT/data/rt_correction.json
"
```

- With the 20261219 table, `data/rt_correction.json` equals `reference/rt_correction_20261223.json` in every number
  (except the added `thin_model_kind`).
- With the default table, C is the same. The case-3 O thin and RT bin values then follow g × column.
- The last line draws the current figures (default table) with the C of this run.

### 5.3 Same as a batch job

`validation_runs/i3_repo_postprocess_check_20261224/check_job.sbatch` (outside git) runs every script of this
directory and `../tools`, followed by the comparison with the original products. Use it as a template.

## 6. Run times

Measured on node030, an AMD EPYC 9554 with 16 CPUs allocated, on 2026-12-24:

| Step | Time |
|---|---|
| `optical_depth.py` | ~12 s |
| `rt_thick_correction.py` (11 processes) | see the job log of section 8 (production run of 2026-12-23: about 30 min) |
| `rt_pixel_average.py` | < 1 min |
| `rt_decomposition.py` (6 processes) | about 23 min (job 253279, node019, EPYC 7763) |
| `rt_check_bins.py` | < 1 min |
| `make_figure4.py`, `make_figure4_rt.py` | ~30 s each |

The node025–032 EPYC 9554 nodes are about 1.85 times faster than node001–024 (EPYC 7763).

## 7. Tests

```sh
python3 -B -m unittest discover -s $RT/tests -v     # 8 tests, a few seconds
```

These are analytic-oracle tests of the kernels (README.md, section 11.1). On 2026-12-24 all 8 passed. The run
prints one harmless numpy warning (`nanstd` of empty batch groups in the tiny synthetic run).

## 8. Reproduction record

`validation_runs/i3_repo_postprocess_check_20261224/` (outside git) holds the run of every script of this directory
and of `../tools` from the repository, compared with the original products of 2026-12-21 to 2026-12-24:

- the job script `check_job.sbatch`;
- the comparison script `compare.py`, whose criteria were fixed before the run;
- the log, `result.json` and `README.md` with the outcome.

Earlier attempts are kept there with their logs:

- attempt 1 was an infrastructure ERROR: `/usr/bin/time` is missing on the compute nodes;
- attempt 2 stopped on a bug in the repository copies (a string passed to the hash helper). It was fixed before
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
