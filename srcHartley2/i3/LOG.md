# I3 (3I/ATLAS): how to reproduce the current results

Written 2026-12-24. This file gives the commands that reproduce the current comparisons with MAVEN/IUVS:

1. the q-fit campaign: build, run, and the model-vs-IUVS figures as run (section 2);
2. the rescaling to the user's Q(H2O) and g-factors, and the archive's Figure 4 (section 3);
3. the radiative-transfer (RT) correction of H Ly-α and O I 130.4 nm, and Figure 4 with RT (section 4);
4. separately, the Ni/Fe model `i3_nife` of case 2 (section 5).

Only the procedure that gives the current results is described here; earlier trial scalings are left out. The
physics of I3 is in [README.md](README.md). The run guide is [README_I3_RUN.md](README_I3_RUN.md). The campaign is
in [campaigns/qfit_20261123/README.md](campaigns/qfit_20261123/README.md). The RT model is in [RT/README.md](RT/README.md),
and the RT commands are in [RT/MANUAL.md](RT/MANUAL.md).

## Git commit IDs

**Last q-fit run** (campaign `qfit_20261123`, six cases, jobs 138167–138172, 2026-11-23 to 2026-11-26):

```text
848e9c50ecf16f8de4c8f5c53aae01352b58d54c    2026-11-22 13:08:24 -0600
  fix(pic/hartley2): DIM1 spherical mover calls the domain-boundary callback
```

- The executable (SHA-256 `5c3534f965aef59b…`, `validation_runs/i3_fixed_campaign_20261122/AMPS/amps`) was built
  on 2026-11-22 from `c42b555c1a42dc938311bb0175384f158dca5201` (2026-11-21) plus the inner-boundary fix
  (`patches/inner_boundary_fix.patch`). `848e9c5` commits that fix; its parent is `c42b555`.
- Checked 2026-12-24: all 660 source files (C/C++, Fortran, Perl, makefiles) under `src/` and `srcHartley2/` of
  that build tree are identical to `848e9c5`.
- `campaigns/qfit_20261123/scripts/compile_amps.sh` builds `848e9c5` by default. The build input and deck in that
  folder were committed in `84f0f78eac504cd7ff82110075b3bdc2937486fe` (2026-11-26).
- The current HEAD `f9db6be089054b3e92f727805e2086885c998c3a` gives byte-identical I3 test-mode results
  (section 6.1).

**Ni/Fe run** (`i3_nife`, case 2, `validation_runs/i3_nife_20261130/pubq_nominal`, 2026-11-30):

```text
f9db6be089054b3e92f727805e2086885c998c3a    2026-12-01 13:28:00 -0600
  feat(hartley2/i3): i3_nife, the Ni/Fe model of 3I/ATLAS case 2 compared with MAVEN/IUVS
```

- The executable (SHA-256 `30918f6b5b20…`) was built on 2026-11-30 from
  `84f0f78eac504cd7ff82110075b3bdc2937486fe` (2026-11-26) plus the `i3_nife` changes, before they were committed.
  `f9db6be` commits those changes.
- No commit equals the run tree exactly. `f9db6be` also contains later master commits. Of these, only `e5a1d57`
  touches compiled code that `i3_nife` uses: two runtime switches in `src/pic` and `src/general/input`, whose
  defaults keep the previous behaviour.
- The `i3_nife` sources (`srcHartley2` C++) and `input/i3_nife.conf` of `f9db6be` are identical to those of the
  run. The post-processing of `f9db6be` reproduces the stored comparison (section 6.3).
- Details are in section 5.1.

Commands are given from the AMPS root of the checkout:

```sh
C=srcHartley2/i3/campaigns/qfit_20261123
T=srcHartley2/i3/tools
RT=srcHartley2/i3/RT
CAMP=validation_runs/i3_qfit_campaign_20261123    # the documented runs (outside git), or your rerun
OUT=/path/to/new/output                           # a new directory; the scripts never overwrite without --force
export MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
```

---

## 1. Code versions that reproduce the current results

| Part | Version | Date | Notes |
|---|---|---|---|
| AMPS code of the q-fit runs | **`848e9c5`** | 2026-11-22 13:08 −0600 | `fix(pic/hartley2): DIM1 spherical mover calls the domain-boundary callback`. The campaign executable was built on 2026-11-22 from `c42b555` (2026-11-21) plus this fix before it was committed; the change is the same. Executable SHA-256 `5c3534f9…`, `validation_runs/i3_fixed_campaign_20261122/AMPS/amps` |
| Build input and deck of the runs | `srcHartley2/i3/campaigns/qfit_20261123/` | committed in `84f0f78`, 2026-11-26 | `i3.conf`, `i3.in` (6 cases, `OH_LOSS = SA1982_VH`), scripts and `expected_results.json` |
| Current HEAD | **`f9db6be`** | 2026-12-01 13:28 −0600 | Same I3 results as `848e9c5`: test-mode builds of both gave byte-identical outputs on 2026-12-24 (job 257271; section 6.1) |
| Post-processing: rescaling, Figure 4, RT | `srcHartley2/i3/tools/make_{qfit_comparison_linlog,scaled_comparison,figure4}.py`, `tools/inputs/*`, `srcHartley2/i3/RT/` | written 2026-12-21 to 2026-12-24 | **not yet committed** (2026-12-24). They reproduce the original products (section 6.2). The commit that adds them will be the post-processing version |
| Ni/Fe model `i3_nife` | **`f9db6be`** | 2026-12-01 13:28 −0600 | The case-2 run was built on 2026-11-30 from `84f0f78` plus the then-uncommitted `i3_nife` changes, which `f9db6be` commits (section 5.1) |

**Software of the documented runs and products:**

- Voyager (Slurm); GCC 11.5.0; Open MPI 4.1.7rc1;
- Python 3.12.9, numpy 2.3.2, matplotlib 3.10.5.

Launch MPI with `--mca coll ^hcoll` on Voyager; hcoll breaks run-to-run reproducibility.

---

## 2. q-fit campaign: install, run, comparison plots as run

The campaign holds six I3 cases with the OH loss `SA1982_VH`. Its Q(H2O) were fitted to the MAVEN/IUVS OH profiles.
The six runs used 128 ranks each (jobs 138167–138172) and converged between 2026-11-23 and 2026-11-26. They are in
`validation_runs/i3_qfit_campaign_20261123/sa1982_vh/caseN_np128/production/` (outside git).

| Case | Q_run(H2O) (s⁻¹) | r_h (AU) | ṙ (km s⁻¹) | Converged output (iterations) |
|---|---|---|---|---|
| 1 | 1.853×10²⁸ | 1.75 | −39.7 | 6 (70,000) |
| 2 | 3.775×10²⁸ | 1.66 | −36.2 | 6 (70,000) |
| 3 | 8.893×10²⁸ | 1.54 | −29.6 | 6 (70,000) |
| 4 | 2.102×10²⁹ | 1.36 | −5.8 | 8 (90,000) |
| 5 | 1.527×10²⁹ | 1.36 | 0.4 | 6 (70,000) |
| 6 | 1.483×10²⁹ | 1.37 | 7.1 | 9 (100,000) |

### 2.1 Install (build)

Requirements:

- git access to AMPS and to the SWMF `share` and `util` repositories; share is checked out at `c5f8beef`;
- gfortran, gcc, MPI;
- Python 3 with numpy and matplotlib.

No SPICE is needed. The build goes into a separate clone, so the checkout is not changed:

```sh
$C/scripts/compile_amps.sh --dest /path/to/build_qfit --jobs 32        # default --commit 848e9c5; 1-2 min
```

- The script checks the block layout (`_BLOCK_CELLS_X_ 12`, `_MAX_REFINMENT_LEVEL_ 30`), writes
  `build_provenance.txt`, and compares the build fingerprints with the campaign build.
- `--commit f9db6be` builds the current HEAD, which gives the same I3 results (section 6.1).
- On Voyager, build on a compute node. The login node has one CPU.

### 2.2 Check the inputs

```sh
$C/scripts/validate_inputs.sh --amps /path/to/build_qfit/amps --work /path/to/validate     # 12 checks, < 1 min
```

### 2.3 Run

```sh
# optional short test: 1000 iterations, 8 ranks, about 1 min
MPIRUN="mpiexec --bind-to none --mca coll ^hcoll" $C/scripts/run_case.sh --amps /path/to/build_qfit/amps \
    --case 1 --out /path/to/test --np 8 --short 1000

# production, one Slurm job per case (128 ranks, 1.7-3.1 days each on the 128-core nodes)
for N in 1 2 3 4 5 6; do
  sbatch --partition=<partition> --account=general --time=7-00:00:00 --ntasks=128 --job-name=i3qfit-case$N \
    --export=ALL,CASE=$N,AMPS=/path/to/build_qfit/amps,OUT=/path/to/qfit_rerun $C/scripts/production.sbatch
done
```

- Each run directory is `<OUT>/sa1982_vh/caseN_np128/production`. It holds the executable, deck, build input, the
  SA1982 OH lifetime table, `SHA256SUMS`, `provenance.txt` and the log `caseN.run.log`.
- **Convergence.** A run stops by itself when the relative L1 change of every species' radial profile stays below
  0.05 for 3 consecutive 10,000-iteration windows. The converged output is the last `out=K` written; the table
  above lists the documented values.
- A rerun is statistically equivalent, not bit-identical: random sequences depend on machine and rank count.

### 2.4 Comparison plots as run (no rescaling)

```sh
python3 $T/make_qfit_figures.py --output final --campaign $CAMP --report-dir $OUT/report
python3 $T/make_o_gfactor_figure.py --output final --campaign $CAMP --report-dir $OUT/report
python3 $C/scripts/compare_results.py $OUT/report/data/qfit_numbers_final.json     # a rerun vs the reference (5 % flag)
python3 $T/make_qfit_comparison_linlog.py --campaign $CAMP --out $OUT/linlog       # linear and log-log versions
```

- **`make_qfit_figures.py`:** OH, H and case-5 O against IUVS, the OH/H g-factor figure, and `qfit_numbers_final.json`.
  Always give `--report-dir`; its default is the campaign's existing `report_20261124`.
- **`make_qfit_comparison_linlog.py`** writes:
  - `plots/qfit_vs_iuvs_final_{linear,loglog}.png` and `plots/qfit_model_over_iuvs_final_{linear,loglog}.png`;
  - `data/qfit_vs_iuvs_final_points.csv` and `data/qfit_vs_iuvs_final.json`.
- **Reference check.** With the documented runs, every script checks that each run's last output and model/obs
  ratios equal `$C/expected_results.json`. For a rerun, add `--no-reference-check` to the scripts in `$T` and `$RT`.
- **As-run model/obs:**

| | Case 1 | Case 2 | Case 3 | Case 4 | Case 5 | Case 6 |
|---|---|---|---|---|---|---|
| OH | 1.034 | 1.029 | 1.047 | 0.996 | 1.033 | 1.022 |
| H | 0.621 | 0.794 | 1.148 | 1.083 | 0.776 | 0.842 |

  These are geometric means at the IUVS points. Case 5 O, as the geometric mean of the bin means: 1.154.

The stored products are in `validation_runs/i3_qfit_campaign_20261123/report_20261124/`.

---

## 3. Rescaling to the user's Q(H2O) and g-factors (the current model curves)

The runs are not rerun. Each run's brightness is rescaled after the fact to the water production rate and the
g-factors given by the user.

### 3.1 Sources of Q(H2O) and g

The table is `srcHartley2/i3/tools/inputs/user_q_h2o_and_g_20261224.csv`. It is the default `--user-table` of every
script.

- **Q(H2O):** "Table 2: Water Production Rates of 3I/ATLAS", given by the user in the chat on 2026-12-19. It is
  copied verbatim; the value "18 .9" of the source text is read as 18.9. Its rows are assigned to cases 1–6 in order.
  `make_scaled_comparison.py` checks that the row time intervals agree with the intervals between the
  observation mid-times of `srcHartley2/i3/reference/i3_cases.csv`.
- **g of OH (0,0) and H Ly-α:** the "OH(0,0)" and "H Ly-a" tables of the same user message of 2026-12-19. They are
  given at the (r_h, ṙ) of each case. The script checks that they are the run's (r_h, ṙ).
- **g of O I 130.4 nm:**
  - cases 5 and 6, 5×10⁻⁶ s⁻¹: user requests of 2026-12-19 ("using effective g-factor for O in case 6 of 5E-6 instead
    of the used in the calculations") and 2026-12-21 ("apply g=5e-6 to case 5 O as well");
  - case 3, 1.05×10⁻⁶ s⁻¹: user request of 2026-12-24 ("in addition to that scale to case 3 O brightness to g-factor
    of 1.05e-06 s^-1"). For the formula the user chose "g × column, like case 5";
  - cases 1, 2 and 4: no O observation; the AMPS O I g-factors are kept.

| Case | Q_run (s⁻¹) | Q_user (s⁻¹) | Q_user/Q_run | g OH (0,0) (s⁻¹) | g H Ly-α (s⁻¹) | g O I (s⁻¹) |
|---|---|---|---|---|---|---|
| 1 | 1.853×10²⁸ | 1.07×10²⁸ | 0.577 | 1.79×10⁻⁴ | 9.61×10⁻⁴ | – |
| 2 | 3.775×10²⁸ | 2.40×10²⁸ | 0.636 | 1.89×10⁻⁴ | 9.96×10⁻⁴ | – |
| 3 | 8.893×10²⁸ | 6.69×10²⁸ | 0.7523 | 2.02×10⁻⁴ | 1.00×10⁻³ | 1.05×10⁻⁶ |
| 4 | 2.102×10²⁹ | 2.39×10²⁹ | 1.137 | 1.43×10⁻⁴ | 1.07×10⁻³ | – |
| 5 | 1.527×10²⁹ | 1.89×10²⁹ | 1.2377 | 1.28×10⁻⁴ | 1.06×10⁻³ | 5×10⁻⁶ |
| 6 | 1.483×10²⁹ | 1.96×10²⁹ | 1.322 | 2.26×10⁻⁴ | 1.05×10⁻³ | 5×10⁻⁶ |

`tools/inputs/user_q_h2o_and_g_20261219.csv` is the same table without the case-3 O I g. It reproduces the
products made before 2026-12-24 (section 4.3).

### 3.2 Formula

For OH, H, and O where the table gives an O I g:

```math
B(b) = g_\mathrm{user}\; N_\mathrm{AMPS}(b)\; C_\mathrm{edge}(b)\; \frac{Q_\mathrm{user}}{Q_\mathrm{run}} \times 10^{-10}\ \mathrm R
\qquad (\div 10^3\ \text{for kR: OH and H})
```

- $N_\mathrm{AMPS}(b)$ is the column density (m⁻²) of the converged output at impact parameter b, from
  `pic.<sp>.brightness.s=<i>.out=K.dat`. For O it is the column of the `O_I_1304_KVB2022_DIRECT_J2` record.
- $C_\mathrm{edge}(b) = N_\mathrm{full}/N_\mathrm{truncated}$ adds the atoms that the finite domain (4×10⁶ km)
  removes. It comes from `srcHartley2/visualization/comet_edge_correction.py`; see `srcHartley2/EDGE_CORRECTION.md`.
- Where the table has no O I g, the O I brightness is the AMPS brightness, direct + Ly-β Bowen with the
  velocity-dependent g: $B = B_\mathrm{AMPS}(b)\,C_\mathrm{edge}(b)\,Q_\mathrm{user}/Q_\mathrm{run}$.
- **Linearity.** The scaling with Q is linear. The rescaled runs are taken to have the same density shape. The
  script checks that every AMPS brightness table is exactly $g_\mathrm{eff} N \times 10^{-10}$.
- **Model vs observation.** The model is averaged over each IUVS bin (1-D, along the slit:
  $\bar B = \int_{b_l}^{b_u} B\,db / (b_u - b_l)$) and divided by the observed radiance. Ratios are summarized as
  geometric means.

### 3.3 Commands

```sh
python3 $T/make_scaled_comparison.py --campaign $CAMP --out $OUT/scaled     # six cases, OH, H and O
python3 $T/make_figure4.py           --campaign $CAMP --out $OUT/figure4    # the archive's Figure 4, cases 3 and 5
```

- **`make_scaled_comparison.py`** writes:
  - `plots/scaled_q_g_vs_iuvs_{linear,loglog}.png` and `plots/scaled_q_g_model_over_iuvs_{linear,loglog}.png`;
  - `data/scaled_q_g_vs_iuvs_points.csv` and `data/scaled_q_g_vs_iuvs.json`.
  - The observations are the MAVEN/IUVS profiles of `srcHartley2/visualization/references/i3_brightness_MAVEN/` and,
    for case-5 O, `tools/inputs/iuvs_o1304_case5_digitized.csv`.
- **`make_figure4.py`** redraws the panels of Figure 4 of the archive 122326.zip (`Figure_4.pptx`) with the rescaled
  model. It writes:
  - `case{3,5}_{H,O,OH}.png` and `.eps`, and `case{3,5}_{H,O,OH}_loglog.png` and `.eps`;
  - `figure4_combined.png` and `figure4_combined_loglog.png`;
  - `figure4_model_curves.csv` and `figure4_values.json`.
  - Its observations are `tools/inputs/iuvs_archive122326_digitized.csv`, a raster digitization of the archive's
    slide images. They are not higher-precision source data; the bins without a resolved error bar have no
    uncertainty.
  - Each panel shows the IUVS bins (bars over the bin width, centre dots, error bars where resolved) and the model
    curve. The bin means are in `figure4_values.json`.

**Current model/obs (geometric means of the bin means, Figure 4):**

| Case | H Ly-α | O I | OH (0,0) |
|---|---|---|---|
| 3 | 0.791 | 0.785 (g = 1.05×10⁻⁶) | 0.897 |
| 5 | 0.854 | 1.350 (g = 5×10⁻⁶) | 1.701 |

The current Figure-4 products are in `validation_runs/i3_figure4_122326_20261223/case3_O_g105/` (outside git).

---

## 4. Optically thick correction (RT) and Figure 4 with RT

H Ly-α and O I 130.4 nm are optically thick near the nucleus, and OH (0,0) is thin. A Monte Carlo resonance-line
RT post-processor computes, for cases 3 and 5, the factor C(ρ) = B_RT/B_thin. It uses the run's density × Q_user/Q_run
and its velocity moments. It includes the loss of sunlight on the way in, extinction on the way out, and multiple
scattering with coherent atom-frame redistribution. The model is in [RT/README.md](RT/README.md), and all options are
in [RT/MANUAL.md](RT/MANUAL.md).

### 4.1 Figure 4 with RT from the stored RT run (minutes)

```sh
python3 $RT/make_figure4_rt.py --campaign $CAMP --out $OUT/figure4_rt
```

- It uses C from `RT/reference/rt_correction_20261223.json`, the production RT run of 2026-12-23 (job 248338).
- It writes:
  - `case{3,5}_{H,O,OH}_rt.png` and `.eps` (linear), and `case{3,5}_{H,O,OH}_rt_loglog.png` and `.eps`;
  - `figure4_combined_rt.png` and `figure4_combined_rt_loglog.png`;
  - `figure4_rt_values.json`.
- Each H and O panel shows the IUVS bins, the thin model (red solid) and the RT-corrected model (red dashed). The
  plain-language legend is below the panels. OH has the thin model only. The bin values are in
  `figure4_rt_values.json`.

### 4.2 The RT computation itself (about 35-40 min on a 16-CPU compute node)

```sh
srun --partition=normal128cores --account=general --nice=1000 --ntasks=1 --cpus-per-task=16 --mem=64G \
     --time=02:00:00 bash -c "
export MPLBACKEND=Agg PYTHONDONTWRITEBYTECODE=1
python3 $RT/optical_depth.py        --campaign $CAMP --out $OUT/rt     # is it thick? (H, O, OH)
python3 $RT/rt_thick_correction.py  --campaign $CAMP --out $OUT/rt     # C(rho), 11 jobs, 11 processes
python3 $RT/rt_pixel_average.py     --campaign $CAMP --out $OUT/rt     # 1-D slit vs 2-D pixel means
python3 $RT/rt_decomposition.py     --campaign $CAMP --out $OUT/rt     # incoming loss vs multiple scattering
python3 $RT/rt_check_bins.py        --campaign $CAMP --out $OUT/rt     # bin-level Monte Carlo spread
python3 $RT/make_figure4_rt.py      --campaign $CAMP --out $OUT/figure4_rt_new --rt-json $OUT/rt/data/rt_correction.json
"
```

- **Determinism.** The seeds are fixed (SEED_BASE 20261223), and the tallies do not depend on the number of
  processes. C depends on Q_user (through the optical depth) and not on the O I g. So both tables give the same C
  as the stored run. The case-3 O thin and RT bin values in `rt_correction.json` follow the table used.
- **Unit tests** of the kernels:

  ```sh
  python3 -B -m unittest discover -s $RT/tests -v     # 8 tests; all passed on 2026-12-24
  ```

### 4.3 Reproducing the stored RT run exactly

```sh
python3 $RT/rt_thick_correction.py --campaign $CAMP --out $OUT/rt1219 \
    --user-table $T/inputs/user_q_h2o_and_g_20261219.csv
```

`data/rt_correction.json` then equals `RT/reference/rt_correction_20261223.json` in every number. The only addition
is the key `thin_model_kind`. This was checked on 2026-12-24 (section 6.2).

### 4.4 Current RT results (1-D bin means; azimuthal average; O with all O in J = 2)

| Case, line | thin/obs | RT/obs | Bin 1: thin/obs → RT/obs (RT/thin) | Bin 2 RT/thin |
|---|---|---|---|---|
| 3 H Ly-α | 0.791 | 0.769 | 1.184 → 0.941 (0.795) | 0.960 |
| 3 O I (g = 1.05×10⁻⁶ s⁻¹) | 0.785 | 0.730 | 1.018 → 0.882 (0.867) | 0.924 |
| 5 H Ly-α | 0.854 | 0.807 | 2.547 → 1.851 (0.727) | 0.941 |
| 5 O I (g = 5×10⁻⁶ s⁻¹) | 1.350 | 1.213 | 1.979 → 1.439 (0.727) | 0.859 |

- The correction is mostly the loss of incoming sunlight: decomposition of bin 1 in [RT/README.md](RT/README.md),
  section 12.3.
- The upper-bound OH optical depth is ⟨τ⟩ = 0.07 (case 3) and 0.12 (case 5) in bin 1, so OH is left thin.
- The limitations are in [RT/README.md](RT/README.md), section 13: Gaussian velocity distributions, a flat solar
  line, isotropic scattering, no dust, a spherical coma, and unknown slit orientation and pixel shape.

The current RT figures are in `validation_runs/i3_figure4_122326_20261223/case3_O_g105/*_rt*`. The Word manual of
the RT model is `validation_runs/i3_figure4_122326_20261223/RT_MODEL_MANUAL_122326.docx` (both outside git).

---

## 5. The Ni/Fe model `i3_nife` (case 2): install, run, comparison plots

`i3_nife` follows Fe and Ni from the photolysis of Fe(CO)5 and Ni(CO)4 in the case-2 coma, with H2O as background,
out to 3×10⁵ km. It predicts the MAVEN/IUVS radiances in the windows 227.0–237.0 nm ("Ni") and 245.0–255.5 nm ("Fe").
The full description is in [README_I3_RUN.md](README_I3_RUN.md), section 11, and [nife/README.md](nife/README.md).
The physics is in [README.md](README.md), section "Ni and Fe atoms".

### 5.1 Code version

| Item | Value |
|---|---|
| Commit | **`f9db6be`** (2026-12-01 13:28 −0600), `feat(hartley2/i3): i3_nife, the Ni/Fe model of 3I/ATLAS case 2 compared with MAVEN/IUVS` |
| Documented run | `validation_runs/i3_nife_20261130/pubq_nominal` (outside git), 128 ranks, 70,000 iterations (converged), 9.5 h |
| Its executable | built 2026-11-30 from `84f0f78` plus the then-uncommitted `i3_nife` changes (tree `validation_runs/i3_nife_20261130/AMPS_nife_nominal`), SHA-256 `30918f6b5b20…` |
| Build input | `i3_nife.conf` SHA-256 `24e32466ddb5…`, identical to `input/i3_nife.conf` of `f9db6be` |
| Run deck | `pubq_nominal/i3_nife.in`, SHA-256 `8dd85812b875…`. It has the published carbonyl rates (2.850×10²⁴, 3.622×10²⁴ s⁻¹). `input/i3_nife.in` of `f9db6be` has the eq. 4 rates (3.536×10²⁴, 4.580×10²⁴ s⁻¹) and a surface resolution 0.027 % smaller; nothing else differs |

**Run tree vs `f9db6be`**, compared file by file on 2026-12-24:

- `srcHartley2` (all C++ sources), `src/models`, `src/species` and `src/meshAMR`: identical, apart from files not
  used by `i3_nife`.
- The other differences:
  - `src/pic/pic.{h,cpp}`, `pic_parallel.cpp` and `src/general/input/amps_input.h`, from commit `e5a1d57`. It adds two
    runtime switches whose defaults keep the previous behaviour.
  - the documentation;
  - `nife_postprocess.py` and `prepare_i3_nife.py`, updated after the run;
  - the source table with the eq. 4 rates.
- The I3 test-mode comparison `848e9c5` vs `f9db6be`, which spans `e5a1d57`, was byte-identical (section 6.1). A
  byte comparison of `i3_nife` builds of the run tree and of `f9db6be` was **not** made.
- The post-processing of `f9db6be` reproduces the stored case-2 comparison (section 6.3).

### 5.2 Install (build), in a separate tree

```sh
python3 srcHartley2/i3/nife/prepare_i3_nife.py --check        # exit 0: input/i3_nife.{conf,in} are current
cd /path/to/AMPS_copy                                         # a separate clone or copy at f9db6be
./Config.pl -install -compiler=gfortran,gcc_mpicc
./Config.pl -application=i3_nife -spice-path=nospice -spice-kernels=nospice -amps-test=off
rm -rf -- build
make -j32 EXTRACOMPILEROPTIONS=-O3                            # on a compute node
sha256sum amps
```

- `Config.pl -application=...` reconfigures the whole tree. Never build `i3_nife` in a tree that also serves I3.
- The application name is `i3_nife`.

### 5.3 Check and run

```sh
mpiexec -n 2 ./amps -i input/i3_nife.in -case 2 --validate-runtime-input
# PASS comet runtime input validation file=i3_nife.in case=2
```

The production run uses a frozen run directory: the executable, the deck and the build input are copied in, with
their SHA-256 recorded. On Voyager it is one node, 128 ranks, about 10 h. The full Slurm script is in
[README_I3_RUN.md](README_I3_RUN.md), section 11.4. Its core:

```sh
mkdir $RUN && cp -p $EXE $AMPS/input/i3_nife.in $AMPS/input/i3_nife.conf $RUN/ && cd $RUN
sha256sum amps i3_nife.in i3_nife.conf > SHA256SUMS
mpiexec --bind-to none --mca coll ^hcoll -n 128 ./amps -i i3_nife.in -case 2 > amps.log 2>&1
```

- **Convergence.** The run samples every 10,000 iterations (at most 150,000). It stops when every species' radial
  profile changes by less than 0.05 (relative L1) for 3 consecutive windows; the log says
  `radial simulation converged after N iterations`.
- **Output.** The documented run wrote `out=0` to `out=6`; output 6 is the result.
- **Rates.** Running `input/i3_nife.in` (the eq. 4 rates) gives the same model as the documented run scaled by
  `--eq4-scale`. The metals are trace species: every metal density, column and brightness is proportional to its
  parent's rate.

### 5.4 Comparison plots with IUVS

```sh
P=srcHartley2/i3/nife/tools/nife_postprocess.py
python3 $P speed   $RUN --out 6 --json $OUT/nife/speed_out6.json      # v_AMPS of Fe, Ni at 1e3-1e4 km -> Q_AMPS (eq. 4)
python3 $P budget  $RUN --out 6 --json $OUT/nife/budget_out6.json     # steady-state particle balance
python3 $P compare $RUN --out 6 --eq4-scale --plot $OUT/nife/nife_iuvs_comparison_case2.png \
    --csv $OUT/nife/nife_iuvs_comparison_case2.csv --json $OUT/nife/nife_iuvs_comparison_case2.json
```

- **`compare`:**
  - adds the two atoms of each window, continues every atom beyond 3×10⁵ km, and applies the eq. 4 factors
    (Fe ×1.2407, Ni ×1.2645 for the documented run);
  - averages over the 27,842-km square pixel and computes χ²;
  - writes `P.png` (linear) and `P_loglog.png`, the residuals `P_residuals.png` and `P_residuals_logx.png`, the
    table and the summary.
- **IUVS points:** `srcHartley2/i3/nife/reference/iuvs_case2_ni_fe_profiles_digitized.csv`, digitized from the figure
  supplied on 2026-11-30.
- **Collision-diameter sensitivity** (`overlay`, runs with diameters ×0.7 and ×1.3): [README_I3_RUN.md](README_I3_RUN.md),
  section 11.7.
- **Tests:**

  ```sh
  python3 -B -m unittest srcHartley2/i3/nife/tests/test_prepare_i3_nife.py srcHartley2/i3/nife/tests/test_nife_postprocess.py
  ```

  There are 18 tests.

**Current result** (output 6, eq. 4 rates, pixel average):

| Window | Model, centre pixel | IUVS, centre pixel | χ² per point (points) |
|---|---|---|---|
| Ni, 227.0–237.0 nm | 0.0640 kR | 0.0654 kR | 3.27 (31) |
| Fe, 245.0–255.5 nm | 0.0933 kR | 0.0649 kR | 4.00 (30) |

The stored products are in `validation_runs/i3_nife_20261130/final_out6/` (outside git).

---

## 6. Verification records (outside git)

### 6.1 I3 code: `848e9c5` vs `f9db6be` (2026-12-24, job 257271, node030)

`validation_runs/i3_head_equiv_test_20261224/`: test-mode builds of both commits.

- The input validations passed 12 of 12.
- Case 1 SA1982_VH, case 3 SA1982_VH, case 5 SA1982_VH and case 1 STATE_RESOLVED (2000 iterations, 4 ranks): all
  10 output tables byte-identical in each. **4 PASS / 0 FAIL / 0 ERROR / 0 SKIPPED.**
- A determinism control (the same build run twice) was identical.
- Master's installed `amps` and `build/` were not touched.

### 6.2 Repository post-processing vs the original products (2026-12-24)

`validation_runs/i3_repo_postprocess_check_20261224/` runs every script of `tools/` and `RT/` from the repository
and compares the outputs with the original products of 2026-12-21 to 2026-12-24. The criteria were stated in
`compare.py` before the run: byte-identical CSV files, or every number equal in the listed JSON sections. The
outcome is in that directory's `README.md` and `result.json`.

### 6.3 Ni/Fe post-processing of `f9db6be` vs the stored case-2 products (2026-12-24)

`validation_runs/i3_repo_postprocess_check_20261224/nife_compare_f9db6be/`:

- `nife_iuvs_comparison_case2.csv`, `speed_out6.json` and `budget_out6.json` are byte-identical to
  `final_out6/`.
- In `nife_iuvs_comparison_case2.json`, three floating-point values of the continuation fit differ in the 13th
  significant digit (`slope_ratio` 1.0961107378526 vs 1.0961107378527). Everything else is identical. No tolerance
  had been declared; this is reported, not scored.

---

## 7. Files added for this log (uncommitted, 2026-12-24)

- **`srcHartley2/i3/tools/`:**
  - `make_qfit_comparison_linlog.py`, `make_scaled_comparison.py`, `make_figure4.py`;
  - in `inputs/`: `user_q_h2o_and_g_20261219.csv`, `user_q_h2o_and_g_20261224.csv`, `oh_h_gfactor_cases_final.csv`
    and `iuvs_archive122326_digitized.csv`, with SHA-256 in `inputs/README.md`.
- **`srcHartley2/i3/RT/`:**
  - `optical_depth.py`, `rt_thick_correction.py`, `rt_pixel_average.py`, `rt_decomposition.py`,
    `rt_check_bins.py`, `make_figure4_rt.py`;
  - `reference/rt_correction_20261223.json` and `tests/test_rt_kernels.py`;
  - `README.md` and `MANUAL.md`.
- **This file.**
