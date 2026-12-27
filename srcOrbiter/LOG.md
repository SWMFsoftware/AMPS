# GOCE run log

====================================================================================================
Recorded `2026-12-16T21:26:27-06:00` (Central Standard Time) from AMPS checkout `4238650283882c961e3404f7bd83584f87d96ed7`.

## Set up the run

Use [flight-two-orbits-50.in](../input/goce-flight/flight-two-orbits-50.in) for the two-revolution arc from 28 October 2013 21:02:20.193 UTC to 29 October 00:00 UTC. Its cases are `two-orbits-001` through `two-orbits-050`. For the full two-day window, use [flight-50.in](../input/goce-flight/flight-50.in) and [epochs-50.csv](../input/goce-flight/epochs-50.csv).

From the configured AMPS root on `passion`, prepare a fresh campaign directory with the local study scripts. The preparation command writes the shared `flight.in`, the UTC and EGG comparison table `epochs.csv`, and the per-case conditions. The validated build receipt identifies the executable and its SHA-256. [Original build receipt](../test_output/srcOrbiter/goce-two-orbits-50-20261216/build.json)

Preparation hashes the archived pilot mesh. Its contents match the checked-in `goce.bdf` that the run uses. [Pilot mesh](../test_output/srcOrbiter/goce-20131028t1300z-20261214/model-data/goce.bdf) · [Run mesh](../input/goce-flight/goce.bdf)

```bash
campaign=$(mktemp -d "$PWD/test_output/srcOrbiter/goce-two-orbit-replay-XXXXXXXX")
study=studies/spacecraft_drag/flight
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 studies/spacecraft_drag/.venv/bin/python -B \
  "$study/goce_two_orbits.py" "$campaign"
cmp "$campaign/flight.in" input/goce-flight/flight-two-orbits-50.in
cp test_output/srcOrbiter/goce-two-orbits-50-20261216/build.json "$campaign/"
```

For the two-day grid, run `"$study/goce_interval.py" "$campaign" --points 50 --combined` with the same study Python environment and compare the prepared deck against `input/goce-flight/flight-50.in`.

To build AMPS locally, use the `goce-flight` application with the case directory as its model-data path. Record the new executable's absolute path, SHA-256, source commit, compiler and MPI version in `build.json` before launching a fresh campaign. [GOCE build input](../input/goce-flight.conf)

```bash
./Config.pl -application=goce-flight -spice-path=nospice -spice-kernels=nospice \
  -model-data-path=. -amps-test=on -openmp=off
make share_lib
make -j8 amps LINK_SWMF_SHARED_LIB=on
```

## Run and compare

The launcher copies `goce.bdf` into each case directory, selects the case with `-case`, and uses six MPI ranks per case. The command below runs up to three cases at once. Rerun the same command to resume from completed, audited cases. The final force sample covers 1,000 iterations.

```bash
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 /usr/bin/python3 -B \
  "$study/run_goce_interval.py" "$campaign" --build "$campaign/build.json" --jobs 3 --dynamic
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B \
  "$study/plot_goce_interval.py" "$campaign"
```

The comparison reads the EGG along-track acceleration in `epochs.csv` and the audited AMPS results in each case's `metrics.json`, derived from `PT/plots/force.json`. It writes `comparison.csv`, `summary.csv`, and the time-series, agreement, and relative-error figures. [Completed two-orbit comparison](../test_output/srcOrbiter/goce-two-orbits-50-20261216/README.md)

## Comparison data

Read the native ESA products from `/data/vtenishe/goce/raw/esa-flight-20131028-30/`. Use `EGG_CCD_1i` common-mode acceleration from `EGG_NOM_1B` and its `EGG_GIM_1i` and `EGG_IAQ_1i` attitude records. Use `SST_PRD_2` positions and velocities and `SST_PRM_2` Earth rotation from the `SST_PSO_2_` archives. Preparation checks archive hashes and brackets each UTC epoch with native records. It projects the EGG estimates from X pairs 1–4 and 3–6 along the same inertial flight direction as AMPS. EGG Level 1b retains instrument bias and non-drag acceleration. [Archive manifest](../test_output/srcOrbiter/goce-interval-acquisition-20261215/goce-flight-archive-list.csv)

The inflow uses NRLMSIS 2.1 from `/data/vtenishe/nrlmsis/build/` with GFZ solar and geomagnetic indices in `/data/vtenishe/goce/raw/gfz-indices/`. Preparation cross-checks the native Earth rotation with `/data/vtenishe/groops/raw/data/earthRotation/EOP_20C04_IAU2000.txt`. [Development and verification details](STATUS.md)
==========================================================================================

## 26 December 2026 — Reproducing the GOCE manuscript

Recorded `2026-12-26T19:52:30-06:00` (CST) at AMPS commit
`f5b5e3b7a888aacb1f33597fb22755e80cbcf62b` on `passion`.

*Sensitivity of Free-Molecular Spacecraft Drag to Scattering at Matched
Energy Accommodation* uses 50 states from 28 October 2013 at
21:02:20.192835 UTC through 29 October at 00:00 UTC. Each state has six
400 K wall laws. The December 16 instructions above describe an earlier
run with a different sampling window. **To regenerate just the paper and
figures, go directly to [Plot and typeset](#plot-and-typeset).**

### Compile the manuscript configuration

Run the following Bash blocks from the AMPS root. The original run used
GCC 9.4.0, Open MPI 4.0.3, six ranks, one thread per rank, seven neutral
species, the force-free cut-surface mover and 500 reference injection
particles (N500). The [build receipt](../test_output/srcOrbiter/goce-publication-r4a-300-20261224/build.json)
records source base `079617526077489cacb81b1ac7ac6034b56f854c` plus the
normal-flux changes. The commit at the top of this entry identifies the
later analysis and documentation checkout.

On `passion`, the [build helper](tool/goce_convergence_compile.py) copies
the preserved D3 tree referenced by
`test_output/srcOrbiter/goce-stage1-n1-9IMfCTD4/build-N500.json`,
applies the two reviewed injection files, runs `make` and checks the
generated sources. Use a new directory for each rebuild.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base="$PWD/test_output/srcOrbiter"
build=$(mktemp -d "$base/goce-paper-build-XXXXXXXX")
/usr/bin/python3 -B srcOrbiter/tool/goce_convergence_compile.py "$build" 500 \
  --make-jobs 3 --rng mersenne-twister --normal-flux-overlay \
  srcOrbiter/BoundaryInjection.cpp srcOrbiter/NormalFlux.h
# Outputs are tree-N500/amps, build-N500.log and build-N500.json under $build.
```

Without the D3 archive, use a separate configured AMPS checkout with SWMF
`share` and `util`. Copy [goce-flight.conf](../input/goce-flight.conf) to
`input/goce-paper.conf`. Add the following two lines immediately below
`#General` in the copy. Keep `ReferenceInjectionParticleNumber=500` and
the shared [species table](../input/species.input). This preserves the
nightly configuration, which defaults to the legacy inlet.

```text
  RND=MERSENNETWISTER
  define AMPS_ORBITER_NORMAL_FLUX _PIC_MODE_ON_
```

```bash
./Config.pl -application=goce-paper -spice-path=nospice -spice-kernels=nospice \
  -model-data-path=. -amps-test=on -openmp=off
make share_lib
make -j3 amps LINK_SWMF_SHARED_LIB=on
grep '^#define _RND_MODE_ _RND_MODE_MERSENNE_TWISTER_' build/general/rnd.h
grep '^#define AMPS_ORBITER_NORMAL_FLUX _PIC_MODE_ON_' build/pic/picGlobal.dfn
sha256sum amps
```

Keep new build receipts separate. The archived executable has SHA-256
`12ca82934945d2f2a37c17ece90d2cc41383f6d630b0594cdd213689cbeafdde`.

### Run one selection or replay the grid

The [tracked six-wall deck](../input/goce-flight/flight-two-orbits-50-six-walls.in)
requests 1,575 iterations. For the manuscript, use the archived `flight.in`
below or the identical `data/flight.in` from the manuscript ZIP. Its request
of 4,575 stops at the next native output boundary after move 5,574. It
reserves rank seeds 2016400000–2016401799. Replaying them reproduces the
same experiment. Independent replicates need a new disjoint seed block.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
top=$PWD
base="$top/test_output/srcOrbiter"
r4="$base/goce-publication-r4a-300-20261224"
exe="$base/goce-convergence-normal-mt-builds-20261221/tree-N500/amps"
deck="$r4/flight.in"
# For the helper rebuild set exe="$build/tree-N500/amps".
# For a separate checkout set exe="$top/amps" and deck to the absolute
# path of data/flight.in in the extracted ZIP.
mkdir -p "$base"
replay=$(mktemp -d "$base/goce-paper-replay-XXXXXXXX")
cp "$top/input/goce-flight/goce.bdf" "$replay/"
(cd "$replay" && mpiexec -n 6 "$exe" -i "$deck" --check-all)
(cd "$replay" && mpiexec -n 6 "$exe" -i "$deck" -case two-orbits-025 -wall cll --check-input)
```

Expect 300 selections and 1,800 distinct rank seeds. The example resolves
to seeds 2016401044–2016401049. The two checks only parse settings.
Run each simulation in a fresh directory so its `PT/plots` remains separate.

```bash
run_goce_paper_case() (
  set -eu
  case_name="two-orbits-$1"
  wall=$2
  work="$replay/$case_name-$wall"
  mkdir "$work"
  cp "$top/input/goce-flight/goce.bdf" "$work/"
  cd "$work"
  mpiexec -n 6 "$exe" -i "$deck" -case "$case_name" -wall "$wall" >amps.log 2>&1
  grep -F 'GOCE normal-flux injection enabled' amps.log
  test -s PT/plots/force-history.jsonl
  test -s PT/plots/force-components.jsonl
)
run_goce_paper_case 025 cll
```

For all 300 simulations, use this loop **in place of** the example call
in a fresh replay directory. Each invocation uses six ranks. The loop
keeps native files for inspection. The original 300-case archive occupies
about 37 GiB. The [original campaign driver](tool/goce_publication_round4a_campaign.py)
also managed CPU groups, locks, provenance and native audits for the
[registered campaign](GOCE_PUBLICATION_ROUND4A_CAMPAIGN.md).

```bash
(
  set -e
  for epoch in {001..050}; do
    for wall in dria diffuse maxwell cll folded-e0 folded-e05; do
      run_goce_paper_case "$epoch" "$wall"
    done
  done
)
```

Discard the first 2,574 moves. Average the three equal 1,000-move windows
covering moves 2,575–5,574 in `PT/plots/force-history.jsonl`. The final
`force.json` alone covers only the last window. Use `force-components.jsonl`
for species and facet-normal/tangential terms. The [six longer startup runs](GOCE_PUBLICATION_ROUND5A.md)
continue through move 8,574 and are separate from this grid.

### Recheck the archived observation comparison

The following commands read the completed archive on `passion`. The
manual loop above produces native files only. The export also needs the
driver's original plan, hashes and audited `result.json` for each case.
The [observation reduction](GOCE_PUBLICATION_ROUND4_OBSERVATIONS.md) uses
the GOCE Level 1b EGG common-mode pairs 1–4 and 3–6. The orbit, attitude
and instrument files are under `/data/vtenishe/goce/`. The comparison
projects gas-on-spacecraft force onto the inertial flight tangent in the
gradiometer frame and divides by the spacecraft mass with the sign reversed
for positive deceleration.

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
base="$PWD/test_output/srcOrbiter"
r4="$base/goce-publication-r4a-300-20261224"
driver=srcOrbiter/tool/goce_publication_round4a_campaign.py
scratch=$(mktemp -d "$base/goce-paper-check-XXXXXXXX")
/usr/bin/python3 -B "$driver" status "$r4"
/usr/bin/python3 -B "$driver" export "$r4" --output "$scratch/forces.csv"
/usr/bin/python3 -B srcOrbiter/tool/goce_round4_comparison.py \
  "$base/goce-publication-r4c-development-20261224/reduction" \
  "$base/goce-publication-r4-observations-20261224/readiness.json" \
  "$scratch/forces.csv" "$scratch/comparison" --model-sha256 \
  222c645d939f5c4a7fd4fb2dc56e1f2c3876f2738c4cf5959a2c401820e2e589
```

Expect 300 audited cases, 600 pair comparisons and 12 summary rows.
`$scratch/comparison/development-comparison.pdf` includes relative residuals.
The raw accelerations retain instrument and non-drag terms. This arc is
diagnostic. Independent 30 October scoring and the startup-bias tolerance
remain open.

### Plot and typeset

The generator lives outside Git in the [manuscript project](../spacecraft_drag/README.md)
and [portable ZIP](../spacecraft_drag_round5.zip). The ZIP contains the
reduced data, input hashes and plotting modules. No AMPS rerun or network
access is needed. Use Python with NumPy, SciPy, Matplotlib and Pillow,
plus Poppler (`pdftops`), Ghostscript, latexmk, BibTeX and LaTeX.

```bash
paper=$(mktemp -d "${TMPDIR:-/tmp}/goce-paper-XXXXXXXX")
unzip -q spacecraft_drag_round5.zip -d "$paper"
(
  cd "$paper" || exit 1
  set -e
  export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
  /usr/bin/python3 -B test_reproduce.py
  /usr/bin/python3 -B reproduce.py --figures-only
  latexmk -pdf -interaction=nonstopmode -halt-on-error main.tex
)
```

The output is `$paper/main.pdf`, five generated tables under `tables/`
and ten figures under `figures/`, each in vector EPS, vector PDF and
3,900-pixel-wide PNG at 600 dpi. For an existing project, run
`/usr/bin/python3 -B reproduce.py` in its root to plot and typeset in
one step. The optional `--refresh` imports the original archived reductions
in the AMPS checkout and replaces the local reduced inputs. A new solver
run requires its own audit and provenance before inclusion.

### What we found in SPARTA

In the original serial pure-O slab at speed ratio 10, the four-run mean
drag exceeded the analytical integral by 0.07890%. The four runs gave
an unusually small estimate of the standard error. A separate 512-run
repeat with the original generator found a +0.01225% excess. Inlet-only tests
isolated smaller systematic velocity offsets in the one-pass face
emitter using `RanKnuth`. Exchanging the two Box–Muller draws reversed
the tangential offsets before any wall interaction. Two distinct deck
seeds also mapped to the same emitter state in a later diagnostic set.
That duplicate did not occur in the original four runs.

A private SPARTA build changed only the one-pass inlet random stream to
`mt19937_64`, retaining the CLL wall law. Its 512-run slab check passed.
At the finer step, AMPS minus modified SPARTA spacecraft drag was
+0.05322 µN with a pointwise 95% interval of [−0.38670, +0.49315] µN.
The original failed check remains recorded. These findings apply to the
tested generator and emitter configuration. See the [inlet experiments](GOCE_S10_EMITTER.md),
[slab qualification](GOCE_COMMON_FORCE_SPEED.md) and [time-step controls](GOCE_TIME_STEP_REFINEMENT.md).
