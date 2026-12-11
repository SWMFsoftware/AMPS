# Mars-Hot-Oxygen regression

`MakefileTest/Table` defines this test in the `planets` family, initially for
passion/GNU. It builds the current `srcMars` with the normal AMPS configurator,
uses the default run-directory target and the configured MPI launcher, and
calls the shared `share/Scripts/DiffNum.pl` directly. The Table run passes
`-i input/test/mars-hot-oxygen.in -case o2p-dr-permax2` using the deck's
absolute path from the run directory.

The test input selects oxygen, repeatable execution and 100 nightly iterations.
`srcMars/main.cpp` reads `PIC::ModelTestRun::nTotalIteraction`, set by
`TestRunTotalIteration`, when `-amps-test=on`. It logs the requested and completed
counts and writes `PT/plots/test_Mars.dat` after the production time steps.
Normal simulations retain the existing 100000001-step limit.

## Shared application replay

The Mars decks live together in `input/test/`. Oxygen uses
`mars-hot-oxygen.conf` and `mars-hot-oxygen.in`. Carbon uses
`mars-hot-carbon.conf` and `mars-hot-carbon.in`. Each species has one
runtime deck containing its reaction cases and their named environments.
`data_root` sets the directory for relative dataset names. The Carbon
deck uses `data_root = model-data-path`: its M-GITM atmospheres are found
under `PIC::UserModelInputDataPath`, which `./Config.pl
-model-data-path=DIR` compiles in. The nightly uses
`data/input/Mars/MGITM_HotC`; PDCO₂'s map reads
`../MTGCM_equinox_SL/MGITM_PERMAX2.dat` from there. The Oxygen deck still
uses `data_root = checkout`, which resolves paths from the checkout above
the input file. Each dataset's SHA-256 is checked at startup. The
pre-integration Carbon compile deck is archived as
`mars-hot-carbon-legacy.input`.

To build Carbon, select the Mars Carbon deck; nothing is staged before
the build. Every Hot C reaction model is compiled in, and its data are
runtime tables declared in `mars-hot-carbon.in` (`srcMars/README.md`, §6).
The tables are written once from an authorized extraction:
`python3 -B srcMars/C/tools/import_hotc_handoff.py HotC_handoff data/input/Mars/MGITM_HotC/tables`.
The 18 large tables are stored as `*.tbl.gz`. The nightly entries unpack
them in place and keep the `.gz` files. Before running outside the
nightly, use `gunzip -k data/input/Mars/MGITM_HotC/tables/*.tbl.gz`.
Use separate build checkouts for O and C because AMPS compiles the species
list and body radius.

```sh
./Config.pl -application=test/mars-hot-carbon -spice-path=nospice -spice-kernels=nospice -amps-test=on -openmp=off \
  -model-data-path=$PWD/data/input/Mars/MGITM_HotC
make -j4 amps
```

Use `-case NAME` to select a reaction. The selected case also selects its
environment. The same Carbon deck accepts `pdco`, `pdco2`, `pico`,
`copdr`, `eidco2-permax-1561a` and `eidco2-permax-1657a`. The launcher
rejects a missing or unknown case before building the mesh.

The O and COpDR cases select their recombination rate coefficient with
`rate_model`: a library law (`Mehr`, `Hodges`, `Peverall` for O2+;
`Rosen`, `Cloutier`, `Mitchell` for CO+) or a user-defined
`rate_coefficient` block. See
[recombination-rate-coefficients.md](../doc/recombination-rate-coefficients.md);
`rate_coefficients/check_rate_coefficients.py` is its stand-alone test.

```sh
./amps -i input/test/mars-hot-carbon.in -case pdco
./amps -i input/test/mars-hot-oxygen.in -case o2p-dr-permax2
```

Use each command with its corresponding executable. The regression
driver snapshots the species deck and verifies the selected native data
hashes before launching MPI.

```sh
python3 -B srcMars/test/run_merged_regression.py pdco ./amps test_output/srcMars/merged-pdco --ranks 4
python3 -B srcMars/test/run_merged_regression.py copdr ./amps test_output/srcMars/merged-copdr-input --check-input
```

Use `--source-cache DIR` to reuse initialized cell rates and bounds across
independent runs of the same deck, for example:

```sh
./amps -i input/test/mars-hot-carbon.in -case pdco --source-cache /path/to/mars-cache
```

Add the same option to `run_merged_regression.py` to check repeat runs
against frozen references. Cache entries are scoped to the running build,
resolved input, loaded fields, native host format and rank-local mesh order.
Each rank reports a hit or miss. A missing or damaged entry is recomputed
and then replaced atomically. The cache stores initialization data only.

The cell sources are integrated cooperatively by all ranks by default
(`source_balance = cyclic`, srcMars/README.md §3). Two checks show that the
initialization speed-ups of 2026-12-11 left every cell's source bitwise
unchanged:

```sh
# Atmosphere lookups against the verbatim pre-change Interpolate().
mpicxx -O3 -std=c++17 -IsrcMars -Isrc/general srcMars/test/check_interpolation_equivalence.cpp \
    src/general/specfunc.cpp -o check_interpolation_equivalence
./check_interpolation_equivalence result.json hotc:data/input/Mars/MGITM_HotC/MGITM_160704_034036_AEQMAX.dat \
    permax2:data/input/Mars/MTGCM_equinox_SL/MGITM_PERMAX2.dat
# Per-cell rows of two runs (old and new build) written with --source-cache.
python3 -B srcMars/test/compare_source_payloads.py OLD_CACHE NEW_CACHE result.json
python3 -B srcMars/test/compare_source_payloads.py OLD_CACHE NEW_CACHE result.json --any-rank-count
```

The PDCO₂ target writes only the first layer of the historical map
(`startup_maps = first-layer`), which holds the three points it checks.

The first command compares the 100-step model against the existing Hot C
reference. The second resolves the COpDR case and verifies its native input
without starting volume quadrature. COpDR has no frozen reference. To
compare the new O runtime path against the Hot O reference, use the O-only
executable and the case argument `oxygen`. The Table C targets build
`test/mars-hot-carbon` and pass the target's case name to the single Carbon
deck through the CLI. The PDCO₂ target enables the first layer of its
historical diagnostic map in a run-local copy of that deck. The COpDR target checks input
selection before quadrature because its 100-step reference is unavailable.
Their check stages call `DiffNum.pl` directly on the statistics, the
injection rate and the source profile; the
[Hot C README](hot_carbon/README.md) lists the reference files.

Use `-application=test/mars-merged-oc` in a separate checkout to compile
both species at 3,388.25 km. Use the same Carbon runtime deck for the
C-only control:

```sh
./amps -i input/test/mars-hot-carbon.in -case pdco --check-input
```

This checks PDCO and its environment before mesh construction. The loader requires a
qualified common environment and transport checks before enabling both
species in one run.

With the Oxygen-only executable, run the production input validation suite.
It checks the canonical input agreement across two ranks and exercises
separate failure paths before any mesh is built. Pass `--carbon-executable`
with a Carbon-capable build to check all six Carbon cases against the same
runtime deck.

```sh
python3 -B srcMars/test/check_merged_inputs.py ./amps test_output/srcMars/merged-input-checks
```

## Electron-density dayside diagnostic

[dayside.py](dayside.py) reads native Mars M-GITM layers from plain or
gzip-compressed files. Run the analytic self-test from the checkout root:

```sh
python3 srcMars/test/dayside.py --self-test
```

It calls the same dipole estimator used for the atmosphere files on 16
axisymmetric fields with known directions on the native 72 × 36 grid. It
checks the angular errors against the review calculation at four decimal
places. The largest error for these fixtures is 0.1032°. A mismatch exits
nonzero. This test measures numerical error on the supplied analytic profiles.

To inspect the installed O forcing, run the following with the native file:

```sh
python3 srcMars/test/dayside.py data/input/Mars/MTGCM_equinox_SL/MGITM_PERMAX2.dat.gz
```

The path is relative to a local AMPS data installation. Additional positional
arguments may name authorized Hot C atmosphere files. The output gives the
uncompressed SHA-256, electron-density dipole at 118.75 km, and longitude
contrasts at 138.75 km. The dipole describes the plasma distribution. Use the
provider's epoch and frame to establish the physical subsolar latitude.

## Model data

The model-data directory passed to the application is exactly
`${PTDIR}/data/input/Mars/MTGCM_equinox_SL`. The production reader appends only
`MGITM_PERMAX2.dat`. The compile rule uses:

```sh
gunzip -kf ${PTDIR}/data/input/Mars/MTGCM_equinox_SL/MGITM_PERMAX2.dat.gz
```

The `.gz` remains beside the decompressed `.dat`. No processing helper or
additional staging directory is required. Do not substitute PERMED or the
legacy `.h` tables for this PERMAX2 case.

Archive SHA-256:
`d06c0c88e06b22ad7a8aefff262d42f54186a5c316e09717614b40bf3aef9c31`.
Decompressed SHA-256:
`74d6157e8a1a849e0ab515971347080209826f228a914b321b9cf8c4635250ee`.
The native header declares 2003-09-30 00:00:00 UT, Ls=270, F10.7=200, tau=0.5.
This supplied model forcing is not observational validation evidence.

## Comparison and execution

The check compares the production particle statistics directly with
`output/test_Mars-HotO/test_Mars-HotO[3].ref_np<N>`, where `<N>` is the number
of `PT/thread*` files, using the established Table convention. DiffNum defaults
remain unchanged: absolute tolerance `1e-30`, relative tolerance `1e-12`, text
included. An empty `.diff` is the standard nightly PASS result.

The statistics are mean speed and three mean Cartesian velocities in m/s,
weighted by particle statistical weights. For these MPI-only runs, the
runtime deck sets `random_seed = 1` and Mars passes `1 + MPI rank` to
`rnd_seed()`. Nightly balancing uses particle counts.
The `[3]` four-rank and eight-rank references were separately generated after
100 steps and matched independent repeat runs byte for byte. The production
background-particle generator required removal of an invalid background-index
write into the tracked-species field; its caller supplies the tracked index
through the existing conversion table when retaining a background particle.

From a normally installed, dedicated AMPS checkout:

```sh
./Config.pl -install -compiler=gfortran,gcc_mpicc -f-link-option=-lmpi_cxx
make test_Mars-Hot-Oxygen TESTCOMPILEJOBS=12 'MPIRUN=mpirun -np 4'
make test_Mars-Hot-Oxygen TESTCOMPILEJOBS=12 'MPIRUN=mpirun -np 8'
```

Use a distinct `TESTMars-Hot-OxygenDIR` for each run whose evidence must be
retained; the normal run-directory target replaces its directory. The nightly
`legacy` runner selects the same Table entry; passion normally uses eight ranks.
The references are numerical regression baselines, not independent physical
truth or evidence of observational validation. Historical results, hashes and
build/run logs are retained under `test_output/srcMars/`.

The simplified Table entry was rebuilt and rerun on four and eight ranks in
`test_output/srcMars/hot-oxygen-table-20261122T201913Z/`. Both completed 100
iterations and passed the direct DiffNum check with empty `.diff` files;
their output hashes also matched the existing references exactly.
