# srcMoonPlasma log

Dated entries. Each entry names the commit it describes.

## 2026-12-24: how to compile, run and plot the production case

- Date: 2026-12-24
- Commit described: `9d3a493d52371cade5bd1ce97b177cdf76380721` (branch `master`, "updated input")
- Case: bounded ECSIM model of the solar wind past the Moon, production deck (72,000 steps of 0.0025 s = 180 s).
  Application and deck keywords: `README.md` and `BOUNDARIES.md` in this directory.

Paths used below:

```text
R  = /data001/highresolu_vt/MOON/AMPS                          the checkout
C  = $R/test_output/srcMoonPlasma/production_20261223          campaign: bin, decks, jobs, tools, runs, plots
S3 = $R/test_output/srcMoonPlasma/stage3_20261222              build of the production executable
W  = $R/test_output/srcMoonPlasma/wind_before_c64_20261221     input packet and launcher (packet/)
```

### What is tracked and what is not

- Tracked: `srcMoonPlasma/`, `src/`, `input/moon-plasma-production.input` (compile-time input) and
  `input/moon-plasma-production.in` (run deck).
- Not tracked: all of `$R/test_output`. That is every job script, deck copy, analysis and plotting tool,
  executable copy, build log, run output and figure named in this entry. A fresh clone does not contain them.
- Also not tracked: `share/`, `util/` and `SWMF_data` (separate checkouts; revisions in `$R/gitinfo.txt`), and
  the generated `Makefile.def` and `Makefile.conf`.

### Which code the executable was built from

- All runs used one executable, sha256 `efb3e7dc5f36b4a1c90735a743041db684de64d07ede934f0672f09cc989c762`
  (`$C/bin/amps`, `$C/bin/amps.sha256`). It was built on 2026-12-22 from `ebd8428` plus
  `$S3/build_logs/source.diff` (`$C/bin/source-revision`). The campaign records state that this code equals
  commit `233da6c` (`$C/jobs/production.sbatch`, `$C/SHAKEDOWN_TESTS.md`).
- `233da6c` is not an ancestor of HEAD. `master` has the commit with the same title as `0e9ec68`.
- Checked on 2026-12-24 with `git diff --stat 233da6c HEAD`: no difference in `srcMoonPlasma`, `src/pic`,
  `src/meshAMR`, `src/general`, `src/species`, `src/models/resonance_fluorescence`,
  `test/srcGCUniformOscillation`, `Makefile`, `Makefile.def.amps`, `Config.pl`, `ampsConfig.pl`,
  `ampsConfigLib.pm`, `exosphere.pl` and `input/species.input`.
- The whole-tree diff has 93 files: 89 under `srcOrbiter`, `test/srcGasSurfaceInteractionTest/main.cpp`,
  `src/models/surface/Surface_particle_interaction.cpp` (not among the files compiled in
  `$S3/build_logs/make_amps.log`), the run deck `input/moon-plasma-production.in`, and
  `input/moon-plasma-production.input` (added in `9d3a493`; byte-identical to the file the build used,
  sha256 `477a5fc9...`).
- HEAD should therefore build the same code. A build of HEAD has not been run, and whether a rebuild
  reproduces the sha256 above is not tested.

### 1. Compile

Taken from `$S3/jobs/build.sbatch` (job 245076, 2 min on 16 CPUs) and its logs in `$S3/build_logs/`
(`toolchain.txt`, `share_lib.log`, `config.log`, `make_amps.log`). `$W/jobs/build.sbatch` is the earlier
variant that built in `$R` itself; it uses the same commands.

- Toolchain (`toolchain.txt`): g++ and gfortran (GCC) 11.5.0, Open MPI 4.1.7rc1
  (`/usr/mpi/gcc/openmpi-4.1.7rc1`). The scripts load no modules; `mpicxx`, `mpif90` and `mpiexec` come from
  the default environment.
- Compiler configuration: `$C/bin/config/Makefile.conf` (`Makefile.Linux.gfortran` and `Makefile.gcc_mpicc`).
- Not recorded: the one-time installation of the checkout on 2026-12-21 (the `share/` and `util/`
  checkouts, `Makefile.def`, `Makefile.conf`). No script or log holds that command; see `$R/gitinfo.txt` and
  `$C/bin/config/`.
- The build ran in the scratch tree `/data001/highresolu_vt/MOON/AMPS_stage3_20261222`, not in `$R`.
  `$R/amps` and `$R/build` are from the build of 2026-12-21 (commit `ebd8428`, sha256 `62b85527...`).
  `$R/amps` is not the production executable.

Steps, from the root of the tree to build, on a compute node:

1. Remove the previous build. `build.sbatch` stops if `build/` or `amps` exists and names this command in
   its header.

   ```sh
   rm -rf -- build amps
   ```

2. Check the inputs. `Makefile.def` must name this tree in its `PTDIR` and `MYDIR` lines (a copied tree keeps
   the old root; build 242369 failed that way). The compile-time input must equal the packet's.

   ```sh
   cmp "$W/packet/moon-plasma-production.input" input/moon-plasma-production.input
   ```

3. Build the SHARE library. Produces `share/lib/libSHARE.a`.

   ```sh
   mkdir -p share/lib
   make -C share/Library/src LIB
   ```

4. Configure. Writes `.amps.conf` (`InputFileAMPS=moon-plasma-production.input`,
   `APPLICATION=moon-plasma-production`, `OPENMP=off`, `SPICE=nospice`).

   ```sh
   ./Config.pl -application=moon-plasma-production -amps-test=off -openmp=off \
     -spice-path=nospice -spice-kernels=nospice
   ```

5. Compile. Recreates `build/` and produces `amps` in the tree root.

   ```sh
   make -j"$SLURM_CPUS_PER_TASK" amps
   test -x amps
   ```

6. Freeze the executable where the run script reads it (`P` = the campaign directory). The run script
   needs `bin/amps`, `bin/amps.sha256` and `bin/source-revision`.

   ```sh
   cp -p amps "$P/bin/amps"
   ( cd "$P/bin" && sha256sum amps > amps.sha256 )
   mkdir -p "$P/bin/config"
   cp -p .amps.conf .general.conf Makefile.conf "$P/bin/config/"
   ```

   `$W/jobs/build.sbatch` writes the output of `git rev-parse HEAD` to `bin/source-revision`.
   `$S3/jobs/build.sbatch` writes the tree's HEAD plus the sha256 of its `source.diff`.
   `$C/bin` is a copy of `$S3/bin` (same sha256); the copy command is not recorded.

- Job form: `build.sbatch` requests `--account=general --partition=normal128cores --nodes=1 --ntasks=1
  --cpus-per-task=16 --mem=64G --time=03:00:00 --nice=1000`. It was submitted from `$S3` with
  `sbatch --parsable --exclude=node[025-032] jobs/build.sbatch`.
- Do not resubmit either `build.sbatch` unchanged. Both name a fixed tree and write into an existing `bin/`.
  Copy one to a new campaign directory and change its tree, campaign and log paths.
- Compile-time settings in `input/moon-plasma-production.input` that matter for the runs:
  `RequestedParticleBufferLength=1200000` (particle slots per MPI rank; a change needs a rebuild), and
  `FirstPrintedOutputFile=1000000` with `InitialSampleLength=1000000`, which turn the standard AMPS `.dat`
  output off in practice. `PT/plots` of the production run is empty. The run writes its own CSV snapshots.

### 2. Run

Taken from `$C/jobs/production.sbatch`, `$W/packet/run-moon.sh`, `$C/jobs/submissions.txt`, the job logs
`$C/jobs/*.log`, `runs/*/run-manifest.txt` and the submit lines in Slurm accounting
(`sacct -X -j JOBID -o SubmitLine`).

1. Submit from `$C`. This is the production run, job 246604. `DECK` and `NAME` pass through
   `--export=ALL`. Accounting does not store them; their form is from the header of `production.sbatch` and
   their values from the job log.

   ```sh
   cd /data001/highresolu_vt/MOON/AMPS/test_output/srcMoonPlasma/production_20261223
   DECK=decks/moon-plasma-production-owned.in NAME=prod1-genoa-n8 sbatch --parsable --export=ALL \
     --job-name=prod1-genoa-n8 --partition=long128cores --nodes=8 --ntasks=1024 \
     --exclude='node[001-024]' --time=08:00:00 jobs/production.sbatch
   ```

   - `NAME` is single use: the script refuses an existing `runs/$NAME` (exit 2). A rerun needs a new `NAME`
     and `--job-name`.
   - The script also sets `--account=general --exclusive --mem=0 --nice=1000`. It checks the sha256 of
     `bin/amps`, of the packet and of the decks before launch (exit 3 on a mismatch).
   - The script has the paths of `$C` and `$W` and the revision label `233da6c` written in it. A rebuilt
     executable needs a copy of the script in a new campaign directory with those lines changed. This was
     not done in this campaign.

2. What the job executes (`run-manifest.txt`), through `run-moon.sh`, in the new directory `runs/$NAME`
   with the deck copied to `run.in`, `OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1`:

   ```sh
   mpiexec -n 1024 --bind-to core --map-by core --mca coll ^hcoll $C/bin/amps -i run.in > stdout.log 2>&1
   ```

   - `--mca coll ^hcoll` turns hcoll off. Keep it: the bitwise reproducibility check of the campaign (RP1,
     `$C/PRODUCTION_RUN.md`) was made with hcoll off.
   - Layout: node025 to node032 (EPYC 9554), 128 ranks per node, one thread per rank. The QOS allows 1,024
     CPUs per user (`$C/DIAG_FLUCT_RESULTS.md`).
   - The production run took 4 h 50 min (0.241 s/step). There is no restart: a failed run keeps only the
     samples already written (`$C/PRODUCTION_RUN.md`).

3. Outputs, in `$C/runs/$NAME/` (7.3 GB for the production run). Columns and units:
   `README.md`, "Scientific output".
   - `plasma-STEP-rRANK.csv` and `plane-z0-STEP-rRANK.csv`: cell values every 2,000 steps (5 s), one file
     per rank; `spectrum-STEP.csv`, `surface-STEP.csv`.
   - `science-history.csv`, `boundary-flux.tsv`, `field-boundary-work.tsv`.
   - `run.in`, `run-manifest.txt`, `run-exit.txt`, `stdout.log`; `progress.tsv`, `rss-history.tsv` and
     `rss-peak.tsv` from the monitor in the job script.

4. Check the run on a compute node. Form from the header of `$C/jobs/diag_checks.sbatch`:

   ```sh
   RUN=runs/d1-empty-n8 sbatch --export=ALL --job-name=d1-checks jobs/diag_checks.sbatch
   ```

   It runs the three commands below and writes `$RUN.check.txt`, `$RUN.metrics.txt` and `$RUN.fluct.txt`
   (it refuses to overwrite them). `check_sizing.py` is the acceptance tool; the other two are report only.
   `$C/jobs/checks.sbatch` (`sbatch --job-name=post-checks jobs/checks.sbatch`) did the same for the
   production run with fixed run names. Its output files exist, so it refuses to run again.

   ```sh
   python3 tools/check_sizing.py "$RUN"
   python3 tools/run_metrics.py "$RUN" 6000
   python3 tools/fluct_stats.py "$RUN" 2000 10000 20000 30000
   ```

Runs of the campaign. Decks are in `$C/decks/`; each run's `run.in` equals its deck. Differences are in
non-comment lines against the production deck `moon-plasma-production-owned.in`. That deck and the tracked
`input/moon-plasma-production.in` at HEAD differ in comment lines only.

| Label | Run directory | Deck | Difference | Layout, job, time limit, wall time |
|---|---|---|---|---|
| D0 | `runs/prod1-genoa-n8` | `moon-plasma-production-owned.in` | Production: Moon, 8 markers per species per fine cell, 72,000 steps (180 s) | 8 nodes, 1,024 ranks; 246604; 8 h; 4 h 50 min |
| D1 | `runs/d1-empty-n8` | `diag-empty-30000.in` | `body = off`, `material: sphere` block removed, `steps = 30000` (75 s) | 8 nodes, 1,024 ranks; 246616; 4 h; 1 h 30 min |
| D2 | `runs/d2-m32-n8` | `diag-m32-30000.in` | `markers_per_fine_cell = 32`, `steps = 30000` | 8 nodes, 1,024 ranks; 246617; 6 h; 3 h 12 min |
| M150 | `runs/m150-genoa-n7` | `prod-m150-30000.in` | `markers_per_fine_cell = 150`, `steps = 30000` | 7 nodes, 896 ranks; 247396; 24 h; 12 h 07 min |
| F0 | `runs/f0-noflow-n7` | `diag-noflow-30000.in` | D1 with `wind_km_s = 0 0 0` | 7 nodes, 896 ranks; 252262; 4 h; 1 h 34 min |

- The 7-node jobs replace `--nodes=8 --ntasks=1024 --exclude=node[001-024]` with
  `--nodes=7 --ntasks=896 --nodelist=node[025-028,030-032]`.
- D1, M150 and F0 each started after a 20-step witness run (W1, W3, W2) through `--dependency=afterok:JOBID`.
- Definitions: `$C/PRODUCTION_RUN.md`, `$C/DIAG_FLUCT_TESTS.md`, `$C/M150_TESTS.md`, `$C/NOFLOW_TESTS.md`.

### 3. Plot

Taken from the Slurm accounting submit lines of jobs 253285 and 253287 to 253289, `$C/jobs/submissions.txt`,
`$C/plots/m150_20261224/README.md` and the docstrings of `$C/tools/fluct_series.py` and
`$C/tools/plot_m150.py`.

- Analysis and plotting ran on compute nodes through `sbatch` (partition `normal128cores`), not on the
  login node.
- The recorded commands write `python3`, not a full path. The job logs print Python 3.12.9 and matplotlib
  3.10.5, numpy 2.3.2, pandas 2.3.1 (`$C/jobs/m150-plots_253285.log`). That is `/opt/miniconda3/bin/python3`,
  the first `python3` in `PATH` (checked 2026-12-24). `/usr/bin/python3` has no matplotlib. Write the full
  path if `PATH` may differ.
- Accounting stores the submit line without the shell quotes around the `--wrap` text. Put the text after
  `--wrap=` in quotes when retyping.

1. Extract the plot data and make the figures (job 253285; 7 min with 32 processes). Run from `$C`:

   ```text
   sbatch --parsable --job-name=m150-plots --account=general --partition=normal128cores --nice=1000 -N1 -n1 -c32 --mem=160G --time=01:30:00 --chdir=/data001/highresolu_vt/MOON/AMPS/test_output/srcMoonPlasma/production_20261223 --output=/data001/highresolu_vt/MOON/AMPS/test_output/srcMoonPlasma/production_20261223/jobs/%x_%j.log --wrap=sha256sum tools/fluct_series.py tools/plot_m150.py; python3 -c 'import matplotlib,numpy,pandas;print(matplotlib.__version__,numpy.__version__,pandas.__version__)'; python3 tools/fluct_series.py plots/m150_20261224 32 && python3 tools/plot_m150.py plots/m150_20261224; echo rc=$?
   ```

   - `fluct_series.py OUT_DIR NPROC` reads the `plasma-*` and `plane-z0-*` snapshots of D0, D1, D2, M150 and
     F0 and writes `OUT_DIR/timeseries.csv`, `OUT_DIR/maps.npz` and `OUT_DIR/extract.log`.
   - It refuses an existing `OUT_DIR`. `plots/m150_20261224` exists, so a new extraction needs a new name.

2. Make the figures again from existing data (jobs 253287 to 253289, the last one made the current figures):

   ```text
   sbatch --parsable --job-name=m150-plots4 --account=general --partition=normal128cores --nice=1000 -N1 -n1 -c2 --mem=16G --time=00:20:00 --chdir=/data001/highresolu_vt/MOON/AMPS/test_output/srcMoonPlasma/production_20261223 --output=/data001/highresolu_vt/MOON/AMPS/test_output/srcMoonPlasma/production_20261223/jobs/%x_%j.log --wrap=sha256sum tools/plot_m150.py; python3 tools/plot_m150.py plots/m150_20261224; echo rc=$?
   ```

   - `plot_m150.py DATA_DIR` reads `DATA_DIR/timeseries.csv` and `DATA_DIR/maps.npz`,
     `runs/*/science-history.csv` and `runs/m150-genoa-n7/progress.tsv`. It writes `DATA_DIR/fig*.png`
     (11 files, replaced on each run) and `DATA_DIR/FIGURES.txt`.
   - Before plotting it compares the time series with the `runs/*.fluct*.txt` files of the check jobs and
     writes `DATA_DIR/verify.txt`. It stops without plotting on a mismatch. The check jobs of step 2.4 must
     therefore have run, including the step-0 `fluct_stats.py` output `runs/f0-noflow-n7.fluct_step0.txt`
     (job 252264).

- The run names are written in both scripts (`RUNS` in `fluct_series.py`; `RUNDIR` and `FLUCT` in
  `plot_m150.py`). Runs under other names need those tables changed.
- The files on disk are the ones the recorded jobs used: `fluct_series.py` sha256 `5e77eb73...`,
  `plot_m150.py` sha256 `40f29297...` (job 253289).
- Figures and their content: `$C/plots/m150_20261224/README.md` (linear and log versions of fig01).
- Other tools, usage in their docstrings: `$C/tools/step_rate.py` and `$C/tools/compare_sd1_prod.sh`. The
  tracked `srcMoonPlasma/tools/view_snapshot.py` converts a snapshot to VTK (`README.md`); it was not used
  in this campaign.
- `$C/analysis_interface_20261224` and `$C/tools/extract_cubes.py`, `interface_waves.py` and
  `interface_report.py` belong to an unfinished analysis. They are not described here.

### Results

Not copied here. See `$C/PRODUCTION_RESULTS.md`, `$C/DIAG_FLUCT_RESULTS.md`, `$C/M150_RESULTS.md` and
`$C/NOFLOW_RESULTS.md`. The production run passed its technical checks only; it is not a validated wake
solution (`$C/PRODUCTION_RESULTS.md`).

## 2026-12-27: per-face field closure, ghost-cell wall field, and which boundary set-up to use

- Date: 2026-12-27
- Commit described: the commit that adds this entry. Its parent is
  `6881d015e996da1d6f7d51da730393bc849048c2` (branch `master`, "added a log").
- Paths `R`, `C` and `W` as in the entry of 2026-12-24. Everything under `$C` is not tracked.

### What the commit adds

- Deck key `characteristic_faces` in `lunar_wind: setup`: with `field_boundary = characteristic`, only the
  listed faces use the characteristic closure and the electric field is fixed on the others
  (`lunar_wind_parameters.h`; `BoundedCompositeNodal::Settings::openFaces` in `src/pic/ecsim`).
- Deck key `ghost` in `bounded_magnetic: ecsim`: background ghost cells behind the listed faces for the
  magnetic field the particles see at the wall (`BoundedMagnetic::Settings::ghostFaces`).
- Defaults are unchanged: without the two keys a run is byte-identical to the earlier executable in 20-step
  probes (this code against the MU6 executable: below; the MU6 executable against `$C/bin/amps`:
  `$C/mixed_build_20261227/regression_Ra.txt` and `regression_Rb.txt`). `field_partition = owned` refuses
  both keys.
- Documentation: `BOUNDARIES.md` (keys, equations, "Choosing the set-up"), `README.md`,
  `../src/pic/ecsim/SETTINGS.md` ("Boundary conditions of a bounded wind: field solver and particles") and
  `../src/pic/ecsim/README.md` ("Outer electric closures", "Ghost-cell samples at the box boundary").

### Runs that compare the set-ups

Uniform mesh of 64³ cells, sphere, 64 markers per species per cell, 128 ranks on one node, 20,000 steps
(50 s; MU1 30,000). The table of results is in `BOUNDARIES.md`.

| Run | Deck in `$C/decks` | Executable | Built from |
|---|---|---|---|
| MU1 | `diag-moon-uniform-exitfree-30000.in` | `$C/bin/amps` `efb3e7dc5f36` | entry of 2026-12-24 |
| MU3 | `diag-moon-uniform-sidefree-20000.in` | `$C/bin/amps` `efb3e7dc5f36` | entry of 2026-12-24 |
| MU4 | `diag-moon-uniform-pinned-20000.in` | `$C/bin/amps` `efb3e7dc5f36` | entry of 2026-12-24 |
| MU5 | `diag-moon-uniform-pinned-ghost-20000.in` | `$C/bin_ghostb/amps` `c3660f32ab4a` | that code + the `ghost` key |
| MU6 | `diag-moon-uniform-mixed-20000.in` | `$C/bin_mixed/amps` `35ee8adf9473` | that code + `ghost` + `characteristic_faces` (`$C/mixed_build_20261227/mixed-vs-stage3.diff`) |

Records: `$C/MOON_UNIFORM_MIXED_TESTS.md` and `$C/MOON_UNIFORM_MIXED_RESULTS.md` (MU6),
`$C/MOON_UNIFORM_PINNED_RESULTS.md` (MU4, MU5), `$C/MOON_UNIFORM_SIDEFREE_RESULTS.md` (MU3),
`$C/MOON_UNIFORM_RESULTS.md` (MU1), `$C/SIDE_FACE_ANALYSIS.md`, `$C/EXIT_TESTS.md`.

### Check of the code in this commit

The 50-s runs were made with executables built from a scratch tree, not from this commit. The code of this
commit was therefore built and checked separately on 2026-12-27 (`$C/STAGED_BUILD_TESTS.md`):

- Tree: export of the index with the change staged, plus the untracked build inputs
  (`/data001/highresolu_vt/MOON/AMPS_staged_20261227`). Build: `$C/jobs/build_staged.sbatch`, job 262841,
  same configuration as the campaign build. Executable `$C/bin_staged/amps` `4c0e03853271`.
- Unit checks from that tree: `bounded_magnetic_check.cpp` and `tools/check_boundaries.cpp` exit 0 with the
  same output as for the MU6 executable (`$C/staged_build_20261227/unit_checks.txt`).
- Four 20-step probes (`$C/jobs/staged.sbatch`; the default set-up, fixed E, fixed E with ghost cells, and
  the MU6 set-up): solve lines and 518 output files each are byte-identical to the probes of the MU6
  executable (`$C/staged_build_20261227/probe_checks.txt`).
- Not repeated with this executable: the 50-s runs. Not run at all: the two keys on a refined mesh.

### How to run the recommended set-up

Build as in the entry of 2026-12-24 (or `$C/jobs/build_staged.sbatch` for a copy of the tree). Then, from `$C`:

```sh
DECK=decks/diag-moon-uniform-mixed-20000.in NAME=<new run name> \
  sbatch --export=ALL --job-name=<new run name> --partition=normal128cores --nodes=1 --ntasks=128 \
  jobs/staged.sbatch
```

`jobs/staged.sbatch` uses `$C/bin_staged/amps` and the launcher of `$W/packet`. It refuses an existing run
directory. Figures: `$C/tools/visualize_run.py` (usage in its docstring; MU6 figures in
`$C/plots/mu6_visualization_20261227_v2`).

### Open

- MU6 keeps a slow growth of the cell layer touching the side faces; the cause is not identified. MU3 and
  MU6 were not followed beyond 50 s.
- The production deck `input/moon-plasma-production.in` uses `field_partition = owned`, which admits only
  `boundary = prescribed` on the six faces. It is unchanged by this commit.

## 2026-12-29: the Moon with fixed walls and the wall treatments: compile, run, switch, plot

- Date: 2026-12-29
- Commit described: `d2935dbefc0ef68525886a90644afd20739da93f` (branch `master`, "feat(ecsim): opt-in wall
  treatments for the bounded wind"; author date 2026-12-29 14:57 CST, message amended 15:46 CST). Parent
  `e40e016d89ab2f69664b6df61a6afe1e6a85a25f` (entry of 2026-12-27, rebased), on `origin/master`
  `23afba911789ed5404ae85c9a873f60d044290b4`. Not pushed on 2026-12-29. This entry is not part of that commit.
- Case: the MU6 set-up of the entry of 2026-12-27 (uniform 64³ mesh of 212.25 km cells, Moon, characteristic
  closure on the exit face x-min, E fixed and B0 ghost cells on the other five faces), with or without one wall
  treatment.
- Paths `R`, `C` and `W` as in the entry of 2026-12-24. Everything under `$C` is not tracked.
- Decks of the tests: tracked in `input/test/moon_plasma/` (added with this entry, not part of `d2935db`). They are
  byte-identical copies of `$C/decks/` (sha256 in `$C/decks/SHA256SUMS`); their comment lines name campaign files.

### What the commit adds

- Three optional treatments of the outer faces, chosen in `lunar_wind: setup` and off by default: refill
  (particle filling), relaxation (a sponge that damps E and B in a band next to the faces) and periodic y and z.
  Keys and equations: `BOUNDARIES.md`, "Wall-treatment library". API: `../src/pic/ecsim/SETTINGS.md`,
  "4. Optional wall treatments".
- Why: with E fixed on the side faces of a flowing wind, the field in the cell layers next to those faces grows
  (largest wall-layer rms over the interior rms: 1.51 at 50 s and 4.38 at 100 s in WF0 below). This is the open
  point of the entry of 2026-12-27. The growth needs the flow and does not need the Moon
  (`$C/MOON_WALL_SOURCE_RESULTS.md`, runs WS1 to WS6).
- From the rebase onto `origin/master`: `refill_faces` and `periodic_axes` are refused together with the
  population observer (`population_observer_steps`) or `population_experiment`.

### Which code the runs used

- The runs WF0 to WF4 used `$C/bin_wallfix2/amps` (sha256 `68eba589a229...`, build job 263876), built from the
  scratch tree `/data001/highresolu_vt/MOON/AMPS_wallfix_20261228` (logs in `$C/wallfix_build2_20261228/`).
- The code of the commit was built twice and compared with that executable on the four 20-step probe decks
  `input/test/moon_plasma/wallfix-wf*-probe-20.in`, on one node: receipts and boundary tables identical
  (`$C/MOON_WALL_FIX_PRODUCTION_MOVE.md`).
  - Before the rebase: `$C/bin_prodlib/amps` `49d643510954` (build job 266212, check job 266213).
  - After the rebase conflicts were resolved, from a tree equal to the tree of `d2935db`: `$C/bin_rebase/amps`
    `e9dc1d14e025` (build job 266530, check job 266531).
- Not repeated with a build of the commit: the 100-s runs.

### 1. Compile

The commands and configuration of the entry of 2026-12-24 (steps 1 to 6). The treatments need no compile-time
switch: one executable runs every set-up below. `$R/amps` and `$R/build` are still from 2026-12-21; build in a
copy of the checkout. `$C/jobs/build_rebase.sbatch` does the following (job 266530: 4 min on 16 CPUs of an
EPYC 7763 node, `--partition=normal128cores --cpus-per-task=16 --mem=64G`):

```sh
T=/data001/highresolu_vt/MOON/AMPS_<new name>        # a new tree
rsync -a --exclude=/build --exclude=/amps --exclude=/share/lib --exclude=/test_output \
  --exclude=/moon-plasma-production-cluster.tar.gz /data001/highresolu_vt/MOON/AMPS/ "$T/"
cd "$T"
sed -i -e "s|^PTDIR    = .*|PTDIR    = $T|" -e "s|^MYDIR    = .*|MYDIR    = $T|" Makefile.def
mkdir -p share/lib
make -C share/Library/src LIB
./Config.pl -application=moon-plasma-production -amps-test=off -openmp=off \
  -spice-path=nospice -spice-kernels=nospice
make -j16 amps
```

- On a compute node, sources edited on the login node may show stale NFS attributes for up to 600 s. The script
  reads every source file first (`find src srcMoonPlasma test/srcGCUniformOscillation input -type f -exec cat {} +`)
  and checks file hashes written on the login node.
- `build_rebase.sbatch` refuses an existing tree or `bin_rebase/amps` and checks the source against
  `$C/rebase_build_20261229/source.diff.login`. To reuse it, copy it and change `T`, `L`, `B` and the two
  login-side records.

### 2. Run

Decks, in `input/test/moon_plasma/` (tracked) and `$C/decks/` (the copies the job script reads):

| Deck | Steps | Use |
|---|---:|---|
| `wallfix-wf0-control-40000.in` | 40,000 (100 s) | WF0: the MU6 set-up of 2026-12-27, no treatment |
| `wallfix-wf2-refill3-40000.in` | 40,000 | WF2: WF0 with refill |
| `wallfix-wf3-relax6-40000.in` | 40,000 | WF3: WF0 with relaxation |
| `wallfix-wf4-periodic-yz-40000.in` | 40,000 | WF4: WF0 with periodic y and z |
| `wallfix-wf*-probe-20.in` (four) | 20 | the same four decks with `steps = 20`: start-up probes and the build regressions |

WF0 is the MU6 deck `$C/decks/diag-moon-uniform-mixed-20000.in` with `steps = 40000`. WF2, WF3 and WF4 differ
from WF0 only in the lines of section 3. All are for the uniform 64³ mesh, 64 markers, seed 8054.

Run without the campaign scripts, inside a 128-task allocation on one node (what the job script executes; the
run directory must be new and holds every output):

```sh
R=/data001/highresolu_vt/MOON/AMPS
AMPS_EXE=/path/to/amps                       # built as in section 1
RUN=/path/to/new-run-directory
mkdir "$RUN" && cp "$R/input/test/moon_plasma/wallfix-wf2-refill3-40000.in" "$RUN/run.in" && cd "$RUN"
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  mpiexec -n 128 --bind-to core --map-by core --mca coll ^hcoll "$AMPS_EXE" -i run.in > stdout.log 2>&1
```

The recorded runs used `$C/jobs/wallfix2.sbatch` (1 node, 128 ranks, hcoll off, launcher
`$W/packet/run-moon.sh`, which also writes `run-manifest.txt` and `run-exit.txt`). Submit line from Slurm
accounting; `DECK` and `NAME` from the job log:

```sh
cd /data001/highresolu_vt/MOON/AMPS/test_output/srcMoonPlasma/production_20261223
DECK=decks/wallfix-wf2-refill3-40000.in NAME=wf2-refill3-n1 sbatch --parsable --export=ALL \
  --job-name=wf2-refill3-n1 --account=general --partition=long128cores --nice=1000 --nodes=1 --ntasks=128 \
  --time=1-12:00:00 --no-requeue --exclude=node[002,007] \
  --output=/data001/highresolu_vt/MOON/AMPS/test_output/srcMoonPlasma/production_20261223/runs/wf2-refill3-n1.log \
  jobs/wallfix2.sbatch
```

- The job executes `mpiexec -n 128 --bind-to core --map-by core --mca coll ^hcoll $C/bin_wallfix2/amps -i run.in`
  in the new directory `runs/$NAME` (deck copied to `run.in`).
- `NAME` is single use (exit 2 on an existing directory). The script checks the sha256 of the executable (it must
  be `68eba589...`), of the packet and of the decks (`$C/decks/SHA256SUMS`; a new deck must be added there), exit 3
  on a mismatch.
- To run the code of the commit, copy the script and change `B=$P/bin_wallfix2` to the new executable, its sha256
  line and `AMPS_SOURCE_REVISION`. Not done on 2026-12-29.

| Label | Deck | Treatment | Job, node (EPYC 7763) | Wall time | Time per step |
|---|---|---|---|---|---:|
| WF0 | `wallfix-wf0-control-40000.in` | none (control) | 263881, node003 | 14 h 27 min | 1.300 s |
| WF2 | `wallfix-wf2-refill3-40000.in` | refill, 3 layers | 263882, node004 | 17 h 07 min | 1.540 s |
| WF3 | `wallfix-wf3-relax6-40000.in` | relaxation, 6 layers | 263883, node005 | 24 h 43 min | 2.223 s |
| WF4 | `wallfix-wf4-periodic-yz-40000.in` | periodic y and z | 263884, node006 | 14 h 52 min | 1.338 s |

40,000 steps of 2.5 ms (100 s), 64 markers per species per cell, seed 8054. Option 1 of the test plan (a
face-node deposit as in FLEKS) was not built: SKIPPED / NOT APPLICABLE (`$C/MOON_WALL_FIX_TESTS.md`).

### 3. Switch between the treatments

Start from `input/test/moon_plasma/wallfix-wf0-control-40000.in` and add the lines to its
`#begin lunar_wind: setup` block (this gives the WF2, WF3 and WF4 decks). The tested values:

| Treatment | Lines in `lunar_wind: setup` | Other changes | Time per step against none |
|---|---|---|---:|
| None | — | — | 1.300 s |
| Refill (particle filling) | `refill_faces = y-min y-max z-min z-max`<br>`refill_layers = 3` | — | +18 % |
| Relaxation (sponge filter of E and B) | `relax_faces = y-min y-max z-min z-max`<br>`relax_layers = 6`<br>`relax_electric = 0.1`<br>`relax_magnetic = 0.05` | — | +71 % |
| Periodic y and z | `periodic_axes = y z` | `reservoir_faces = x-min x-max` (WF0: `all`); in `bounded_magnetic: ecsim`, `ghost = x-max` (WF0: the five fixed faces) | +3 % |

- Off: delete the lines (`periodic_axes = none` is the same). Without the keys the output is byte-identical to the
  executable before the library in 20-step probes (B1 of `$C/MOON_WALL_FIX_TESTS.md`).
- What `stdout.log` shows: `LUNAR_WALL_TREATMENT_V1` (only when a key is set); `WALL_REFILL_STEP` every step
  (refill: removed and added count, weight, momentum, energy); `ECSIM_WALL_RELAX_V1` at start-up and
  `ECSIM_WALL_RELAX_STEP` every step (relaxation: removed field energy); `ECSIM_WALL_PERIODIC_V1` and
  `WALL_PERIODIC_STEP` (periodic: wrapped markers).
- Refused at start-up: faces without layers or the reverse; layers outside 1 to 16 or not below half of
  `base_cells`; `relax_electric` outside 0 to 1, `relax_magnetic` outside 0 to 0.1; a face of a periodic axis in
  `reservoir_faces`, `characteristic_faces`, `refill_faces`, `relax_faces`, `ghost` or `prescribed`; `x`
  periodic; relaxation or periodic without `method = native-constrained-amr` and `field_partition = distributed`
  or `replicated`; periodic with `refined_width_km > 0`; refill or periodic with the population observer or
  `population_experiment`.
- Accepted but not run: other faces, layer counts and coefficients, and combinations (for example refill with
  relaxation).

### 4. Check, evaluate and plot

On compute nodes with `/opt/miniconda3/bin/python3`, from `$C`. The recorded jobs used
`srun --partition=normal128cores --account=general --nice=1000 --nodes=1 --ntasks=1 --cpus-per-task=24 --mem=96G`
(jobs 265570, 265574 and 265617).

```sh
PY=/opt/miniconda3/bin/python3
$PY tools/check_sizing.py runs/wf3-relax6-n1 > runs/wf3-relax6-n1.check_sizing.txt          # each run
$PY tools/refill_ledger_check.py runs/wf2-refill3-n1 runs/wf2-refill3-n1.refill_ledger.txt   # refill runs
$PY tools/moon_wall_fix.py eval runs/wallfix.eval_step40000.txt                              # readings
$PY tools/plot_wall_fix.py analysis_wallfix_20261229/figures_v2 runs/wallfix.eval_step40000.txt
$PY tools/visualize_run.py runs/wf2-refill3-n1 analysis_wallfix_20261229/vis_wf2 WF2 "WF2 (refill, 3 layers)" - 20000 40000
```

- `check_sizing.py` does not count refill markers, so a refill run fails its marker ledger and nothing else.
  `refill_ledger_check.py` shows that the gap equals the refill counts (Amendment 2 of
  `$C/MOON_WALL_FIX_TESTS.md`).
- `moon_wall_fix.py` and `plot_wall_fix.py` have the run names WF0 to WF4 written in them. Output files and folders
  must not exist.
- `visualize_run.py RUN_DIR OUT_DIR CODE TITLE RECORD [STEP ...]` works for any run on the 64³ uniform mesh:
  22 maps per run for two steps (density, B, temperature, current, E, cuts through the wake). `$C/jobs/vis_wallfix.sh`
  runs it for the four runs.
- Figures: `$C/analysis_wallfix_20261229/figures_v2` (fig_wf_01 to fig_wf_06, linear and log versions) and
  `vis_wf0`, `vis_wf2`, `vis_wf3`, `vis_wf4`. `figures/` is an earlier rendering with wrong log ticks in fig_wf_06.
- Tracked alternative: `srcMoonPlasma/tools/view_snapshot.py RUN_DIR STEP OUT.vtu` writes VTK (`README.md`). It was
  not used in this campaign.

### Results

From `$C/runs/wallfix.eval_step40000.txt` and `$C/MOON_WALL_FIX_RESULTS.md`:

| Run | Largest wall-layer rms / interior, 50 s / 100 s | Interior noise against WF0 (two measures) | Wake readings |
|---|---|---|---|
| WF0 | 1.51 / 4.38 | — | — |
| WF2 refill | 1.15 / 1.07 | 0.968, 0.721 | as WF0 |
| WF3 relaxation | 1.00 / 0.99 | 0.835, 0.510 | as WF0 |
| WF4 periodic | 1.06 / 1.03 | 0.951, 0.705 | as WF0 |

All three treatments are recommended under the frozen rule. Report only: the refill keeps an excess at start-up
until about 35 s; the relaxation band (6 cells, 1,274 km at each side face) is damped by design and is not solution,
and the E noise far from the walls is about four times lower (11 against 42 mV/m at 100 s); with periodic faces the
Moon has images every 13,584 km in y and z. One seed, 64 markers, 100 s.

### Open

- Not run: a refined mesh (`refined_width_km > 0`), combinations, other values, more markers or seeds, beyond 100 s.
- `field_partition = owned` refuses relaxation and periodic; the production deck `input/moon-plasma-production.in`
  uses `owned` and is unchanged.
- Why the relaxation lowers the far E noise (inferred: it absorbs waves reflected by the fixed walls; not measured).
  The cause of the refill start-up excess.
- `check_sizing.py` does not count refill markers.
- The 100-s runs used `bin_wallfix2`, not a build of this commit. The builds of the commit reproduce it on the
  20-step probes only.
