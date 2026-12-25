# 3I/ATLAS six-case radial campaign

Related documentation: [collisionless reference](../COLLISIONLESS_REFERENCE.md),
[edge-correction method](../EDGE_CORRECTION.md),
[MAVEN/IUVS model comparison](COMPARISON.md), and
[how to compile and run a given chemistry, case, and production or test build](HOW_TO.md). The comparison tables describe
the COMET1D campaign; production archives are separate from this source tree.

This directory owns the observation-derived data and deterministic runtime
input generation for the six MAVEN/IUVS 3I/ATLAS cases supplied in the
source-controlled test artifact
`srcHartley2/tests/data/i3/Archive.zip`. It does not put a 3I constant into
the generic comet C++ application.

Run:

```sh
PYTHONDONTWRITEBYTECODE=1 python3 srcHartley2/i3/prepare_i3_cases.py
PYTHONDONTWRITEBYTECODE=1 python3 -m unittest \
  srcHartley2/i3/tests/test_prepare_i3_cases.py
```

The first command reproduces the single loadable `input/i3.in` file from the
reviewed CSV files under `reference/`. Common model settings appear once;
six direct `case: 1` through `case: 6` sections contain only the values that
vary with the observation. Byte-exact regeneration is required for review.

The executable is compiled once from `input/i3.conf`:

```sh
./Config.pl -application=i3
rm -rf -- build
make -j8 EXTRACOMPILEROPTIONS=-O3
```

`Config.pl` first looks for `input/i3.input`; because this application has no
such file, it selects `input/i3.conf`. The `.conf` file fixes species,
dimension, compiled model/reaction/collision topology, block layout, particle
storage and allocation maxima. It contains no observation case. The runtime
file supplies physical sources, case reaction rates, mesh targets, run
controls, fluorescence geometry and solar conditions:

```sh
mpiexec -n 12 ./amps -i input/i3.in -case 1
```

`-case` is mandatory because `i3.in` contains case sections. Omitting it or
requesting a name outside `1`--`6` terminates before mesh or particle
allocation. All six cases use the same executable; no rebuild is required
when only the selected case or runtime values change. Use a distinct run
directory (or archive its `PT` tree) for every launch.

For a fast executable-level receipt check, add `--validate-runtime-input`.
It resolves the selected case, verifies that all MPI ranks obtained the same
canonical configuration, runs the complete comet/chemistry/collision/cooling/
brightness/radial validation chain, and exits before mesh or particle
allocation:

```sh
mpiexec -n 2 ./amps -i input/i3.in -case 1 --validate-runtime-input
```

## Consistency with MAVEN/IUVS: campaign `qfit_20261123`

Added 2026-11-26 at the user's request. The I3 model is consistent with the MAVEN/IUVS observations of OH
(0-0), H Lyman-alpha and O I 130.4 nm for all six cases. This holds with the OH chemistry that was
implemented later, `OH_LOSS = SA1982_VH` (2026-11-21, section "OH loss variants"), and Q(H2O) fitted to the
IUVS OH.

The table gives edge-corrected model / observation for the converged runs (70000-100000 iterations), as the
geometric mean over the MAVEN/IUVS points:

| Case | 1 | 2 | 3 | 4 | 5 | 6 |
|---|--:|--:|--:|--:|--:|--:|
| Q(H2O) (s^-1) | 1.853e28 | 3.775e28 | 8.893e28 | 2.102e29 | 1.527e29 | 1.483e29 |
| OH (0-0) | 1.03 | 1.03 | 1.05 | 1.00 | 1.03 | 1.02 |
| H Lyman-alpha | 0.62 | 0.79 | 1.15 | 1.08 | 0.78 | 0.84 |
| O I 130.4 nm at 1e5 km (R) | 0.161 | 0.504 | 4.45 | 92.0 | 56.4 | 68.9 |

- **OH:** Q(H2O) was fitted to OH, so OH agrees by construction.
- **H Lyman-alpha:** individual points range from 0.47 to 1.91 of the observations.
- **O I 130.4 nm:** case 5 is the only case with an IUVS O profile. IUVS / model is 0.60-1.23 per bin, with
  geometric mean 0.87. The O values of the other cases are model predictions.
- **O model:** direct (KVB2022) + Ly-beta Bowen, optically thin; see "Chemical model and g-factors in
  detail".

Everything needed to rebuild and rerun this campaign from git on another machine is in
`campaigns/qfit_20261123/`. Its `README.md` gives the steps, resources and reference results. The folder
holds:

- the deck, which carries a comment with this statement;
- the build input, `BlockCells=12`;
- scripts to build, validate, run and compare.

The default deck `input/i3.in` keeps the earlier `STATE_RESOLVED` OH loss with the generator's source rates.
Both variants remain runnable for every case, with either deck: select one with
`--chemistry-variant OH_LOSS=...` (section "OH loss variants").

## Ni and Fe: the separate model `i3_nife`

Added 2026-11-30. The Fe and Ni atoms of case 2 (parents Fe(CO)5 and Ni(CO)4, H2O as the only background gas)
are a separate application, `i3_nife` (`input/i3_nife.conf`, `input/i3_nife.in`). It shares the executable
source with I3; the shared changes are additive and leave the I3 outputs byte-identical (receipt in
[nife/README.md](nife/README.md), section 5).

- Physics, g-factors, the Ni/Fe mixing in the two windows, the continuation beyond the domain and the pixel
  average: section "Ni and Fe atoms: the model `i3_nife` in detail" below.
- Build and run: [README_I3_RUN.md](README_I3_RUN.md), section 11.
- Run record, checks, results and files: [nife/README.md](nife/README.md).

## Nightly regression test

The nightly test `i3` (block `Name=i3` in `MakefileTest/Table`, family
`comet-dust`) runs this application end to end and compares its output with
references:

```sh
make test_i3                            # compile, run directory, run, check (4 MPI processes)
make test_i3 TESTMPIRUN4="mpirun -np 8" # the same with the second reference layout, N = 8
cat 'test_i3[5].diff'                   # empty: the test passed (test_i3.diff without a tag)
```

Since 2026-11-23 the runs use `$(or ${TESTMPIRUN4},mpirun -np 4)`, like the
other Table tests that need a fixed layout, and no longer `${MPIRUN}`. With
`${MPIRUN}` a plain `make test_i3` ran with `NP=2` (`Makefile.def`), and every
result was reported as `reference ... ref_np2.gz is missing`. References exist
only for N = 4 and N = 8. The nightly scripts set `TESTMPIRUN4="mpirun -np 4"`
(`utility/TestScripts/AMPS-gpu/RunGNU.sh`), so the nightly test uses N = 4.

- **Build.** `input/i3.conf` built in test mode (`-amps-test=on`), like the
  other nightly tests, with a removed `build/` directory. Test mode switches
  on the debugger checks (particle lists, particle positions, block
  crossings) and sorts the particle lists after every particle exchange, so
  its results differ from those of a production build. Until 2026-11-16 test
  mode aborted every DIM1 run: the particle-list check
  (`src/pic/pic_pbuffer.cpp`) compared three particle coordinates with
  `node->xmin`/`node->xmax`, which have `_MESH_DIMENSION_` elements, and the
  block-crossing check of the radial mover (`src/pic/pic_mover.cpp`) compared
  the Cartesian x coordinate, not the radius, with the radial block limits.
  Until 2026-11-23 the DIM1 build also gave 47
  `-Waggressive-loop-optimizations` warnings in `src/pic`. They came from
  3D-only code, which indexes `xmin`/`xmax`/`downNode` past their
  `_MESH_DIMENSION_` size, and none of it is reached in i3. Since then:
  - the child-node loops use `(1<<_MESH_DIMENSION_)`;
  - the bodies of 25 3D-only functions are compiled only for
    `_MESH_DIMENSION_ == 3`, and otherwise stop with `exit()`;
  - `Split::Scatter`'s even-block check is done by the preprocessor.

  The build is free of warnings, and the i3 outputs were byte-identical before
  and after this change. Record:
  `test_output/i3/rerun_2026-11-23_baseline/compile_warnings_proposal.md` and
  `test_output/i3/warning_fix_2026-11-23/`.
- **Input.** `input/i3-test.in` holds cases 1 and 5 of `input/i3.in`
  unchanged; the reduced nightly entry selects case 1 in two OH-loss variants.
  Case 5 remains available in the deck for explicit runs. Only three run
  controls of the common block differ:
  `simulation.reference_injection_particles = 8` (59) and
  `simulation.max_iterations = 10000` (150000), with
  `simulation.sampling_length = 10000` as before.
- **Run length (test-mode build).** Like the other applications (e.g. the 3D
  driver `srcHartley2/main.cpp`, `srcCG/main.cpp`), the test-mode build sets
  the run length in the code, not in the input. With
  `_PIC_NIGHTLY_TEST_MODE_ == _PIC_MODE_ON_` (`-amps-test=on`),
  `Comet::RadialSimulation::ApplyNightlyTestRunControls()` (called in
  `RadialMain.cpp` before `RadialSimulation::Validate()`) replaces the
  runtime-input values with the named constants of `RadialSimulation.h`:
  `NightlyTestSamplingLength = 2000`, `NightlyTestMaxIterations = 2000` and,
  when the input interval is positive, `NightlyTestWeightAdaptationInterval =
  2000`. Each case thus runs one sampling window, writes output `out=0` at
  iteration 2000, and then makes one regular weight adaptation (interval =
  window, as in `input/i3.in`). The log line `nightly test mode
  (_PIC_NIGHTLY_TEST_MODE_=on): run controls replaced: ...` gives the
  executed and the runtime-input values. A production build is unaffected.
  So the 10000-iteration controls of `input/i3-test.in` apply only when the
  deck is run with a production build. Until 2026-11-23 the test ran 10000
  iterations. The references were then regenerated for 2000 (see
  "References" below).
  `prepare_i3_cases.py` does not write this file; it is derived from the
  generated `input/i3.in`. It predates the O I 130.4-nm brightness records
  added to `input/i3.in` on 2026-11-19 (three emission records and two solar
  fluxes per case, see "O I 130.4-nm brightness" below) and does not contain
  them; its references therefore hold the H and OH brightness only. The O
  records are optional for the runtime parser, so the deck remains valid.
  Since 2026-11-21 it also has the two OH-loss keys of `input/i3.in`
  (`chemistry.variant.OH_LOSS = STATE_RESOLVED` and
  `chemistry.table.OH_TAU_SA1982.file`, see
  [CHEMISTRY_VARIANTS.md](../CHEMISTRY_VARIANTS.md)). The table path
  `../srcHartley2/i3/reference/oh_lifetime_sa1982.csv` is relative to the
  directory of the deck, and is valid both in `input/` and in the copy in
  `run_test_i3/`; the output headers record it in that relative form, so the
  references do not depend on where the tree is checked out.
- **Run.** The two runs both select case 1. `run_test_i3/case1` uses the
  default OH loss `STATE_RESOLVED`; `case1sa` uses the alternative selected on the
  command line, `--chemistry-variant OH_LOSS=SA1982_VH`, in
  `run_test_i3/case1sa`. Each run's log is in `amps.log` there, and the
  results are copied unchanged to `run_test_i3/res/<run>.<species>.dat` and
  `run_test_i3/res/<run>.<species>.brightness.dat`. That makes 18 files: the
  seven radial profiles and the H and OH brightness profiles of each run.
- **Check.** Each result is compared whole (`share/Scripts/DiffNum.pl`,
  default tolerances) with
  `output/test_i3/<case>.<species>[.brightness]<tag>.ref_np<N>.gz`. These
  references live in SWMF_data under `PT/AMPS/data/output/test_i3`. They are
  the unchanged output files, and N is the number of MPI processes in the
  case's `amps.log`.
  - References stay compressed in SWMF_data. The check uses `gunzip -c` to
    write each unpacked copy to `run_test_i3/res/<output>.ref`, preserving
    the original `.gz` file. A missing or corrupt gzip reference is recorded
    in the corresponding `.diff`; corrupt data are not passed to `DiffNum.pl`.
  - No column is removed. In test mode every column is reproducible: two
    runs per N gave identical files (for N = 4 with two builds), including
    column 3, `Temp_ID` (the allocation counter of the mesh nodes), and
    columns 12 and 13.
  - Columns 12 and 13 are the parallel and tangential translational
    temperatures. Their sampling direction (`src/pic/pic.cpp`) points from the
    origin to the cell centre, whose inactive Cartesian components are zero in
    DIM1. The DIM1 spherical movers keep every particle at x = (r, 0, 0) with
    v[0] the radial velocity, so the parallel temperature is the radial one.
    The sampled cell values satisfy T = (T_parallel + 2 T_tangential)/3; the
    output values, interpolated to the cell corners, agree with it where the
    cells are well sampled, and far from the nucleus T_tangential goes to zero
    (radial free flow).
- **References.** The results depend on N (each rank has its own random
  stream) and on the build, and a run is bit-for-bit reproducible for a given
  executable and N. The references are therefore made per machine and
  compiler. Those of passion (GCC 9.4, Open MPI 4.0.3) carry the tag `[5]`:
  the block's `Ref=5{gcc}@@(0+passion)` sets `$(TESTi3-REF)=[5]` there, as for
  the other tests on passion. Every other machine uses the untagged names, so
  the references of a second machine can be added as untagged files without
  touching those of passion. As of 2026-11-23, however, no untagged `test_i3`
  reference has ever been committed to SWMF_data (none is in its history). On
  any machine other than passion, every result is therefore reported as
  `reference ... is missing` and is not compared.

  **2026-11-23 regeneration (2000-iteration nightly run length).** The 36
  passion files used by the test (`case1`, `case1sa`; N = 4 and 8) were
  regenerated after the nightly run length moved into the code
  (`_PIC_NIGHTLY_TEST_MODE_`, see "Run length" above). Evidence, in this order:
  1. Before the change, a fresh `make test_i3` with N = 8 reproduced the
     previous 10000-iteration references byte for byte (18/18).
  2. The new build (one executable, SHA-256 `5ab92edc…bbe8a51`) gave
     byte-identical results in two independent runs per layout (18/18 for
     N = 4 and for N = 8).
  3. The pre-change executable, run with only the three run controls of a
     copy of `input/i3-test.in` set to 2000 (no line moved), reproduced the
     new N = 4 results byte for byte (18/18). The code change therefore only
     replaces those three run controls.
  4. After installation, `make test_i3_check` passed on all four runs,
     including the two independent repeats.

  No rates, seeds, model inputs or comparison tolerances were changed. The 18
  `case5` files were not touched. The previous files, their SHA-256 sums, the
  logs and the scripts are kept in
  `test_output/i3/refgen_nightly_macro_2026-11-23/` (not committed).
  At iteration 2000 the regular weight adaptation runs but changes no weight
  (adaptation log at iteration 2000: `particles=47544->47544 split=0
  roulette=0`, N = 4). The 10000-iteration
  test exercised actual splits (482 at iteration 10000). The shorter nightly
  run therefore no longer covers a weight change.

  **2026-11-23, second regeneration (comment update of `input/i3-test.in`).**
  The brightness headers record the input line of
  `chemistry.variant.OH_LOSS` (`source=runtime input ../i3-test.in:NN`). The
  comment-only update of the deck moved that key from line 54 to line 71, so
  `case1.H.brightness` and `case1.OH.brightness` changed in that header line.
  The 36 references were therefore made again, with the build that includes
  the DIM<3 warning fix. Evidence:
  1. With the unchanged deck, that build reproduced the installed references
     byte for byte (N = 4 and 8, 18/18 each).
  2. Two independent runs per layout with the updated deck were byte-identical.
  3. Against the installed references, the only difference was `:54` → `:71`
     in those two files. The other 16 outputs per layout were byte-identical.

  Record: `test_output/i3/refgen_comment_update_2026-11-23/`. Adding or
  removing lines above that key in `input/i3-test.in` requires new references.

  The passion references were previously regenerated on
  2026-11-22 from `b4980503e35c498d42a689188e0f6fc2e4913d94`, including
  the DIM1 domain-boundary callback fix `848e9c5`, for all 27 outputs and
  N = 4 and 8 (54 gzip files: 36 replacements and 18 new `case1sa` files).
  A clean test-mode build and the unchanged `input/i3-test.in` were used.
  Independent fresh repeats on both layouts reproduced all files byte for
  byte and passed the standard `make test_i3_check` comparisons, including
  every column and all brightness chemistry-provenance headers. No rates,
  seeds, sampling controls or comparison tolerances were changed. Previous
  references, inputs, executable identity and logs are retained under
  `test_output/srcHartley2/test_i3_references_20261123T004840Z/`.
  The reduced nightly suite uses only `case1` and `case1sa`, so it requires
  18 of those files per layout (36 for N = 4 and 8 together). Case5 references
  from the full generation remain archived and are not selected by the test.
  The untagged references (Voyager: GCC 11.5.0, Open MPI 4.1.7rc1, AMD EPYC
  7763) were remade on 2026-11-21 with the test-mode build for all 27 outputs
  and N = 4 and 8: two runs per N gave byte-identical results, a third check
  run per N passed `make test_i3_check`, and the radial profiles of cases 1
  and 5 are byte-identical to those of the code before the chemistry variants
  (the brightness files differ only in the `Chemistry.*` provenance lines).
  The earlier untagged references, made with the production build, were moved
  aside (not deleted). Record of that work:
  `validation_runs/test_i3_sa1982_20261121/` (not committed).
  That untagged generation predates `848e9c5`; it needs its own regeneration
  on the corresponding machine/compiler. The 2026-11-22 passion results do
  not replace or qualify untagged references.
  To regenerate the references of one machine and one N after a `make test_i3`
  run with that N (`T` is the machine's tag, `[5]` on passion, empty
  elsewhere; N = 4 is `make test_i3`, N = 8 is
  `make test_i3 TESTMPIRUN4="mpirun -np 8"`):

  ```sh
  N=4; T='[5]'
  for f in run_test_i3/res/*.dat; do
    gzip -n -9 -c $f > "data/output/test_i3/$(basename $f .dat)$T.ref_np$N.gz"
  done
  ```

- **Timing of the 2000-iteration test (passion, 2026-11-23).** The complete
  `make test_i3` (N = 4) took 2.6 min. The compilation (8 jobs) took about
  1.9 min, and the two runs 42 s together. With N = 8 the two runs took about
  24 s. The adaptation log line at iteration 2000 reports `particles=47544`
  (N = 4; 240796 at iteration 10000 in the N = 8 baseline).
- **Historical timing measurements (10000 iterations).** These include older
  case5 workloads; the current Table runs only case1 and case1sa. On passion (Intel i9-10980XE,
  18 cores, shared with other jobs;
  2026-11-16) the compilation takes 1.6 min, and the run with 4 MPI
  processes 20 to 22 min (case 1 8 min, case 5 12 to 14 min). With 8
  processes it took 19 and 30 min (case 1 6.4 and 10.3 min) at a load
  average of 40 to 50. On an AMD EPYC 7763 the production build took 3.8 +
  6.7 min with 4 processes and 8 min in all with 8. On Voyager (AMD EPYC 7763,
  2026-11-21, test-mode build, four test runs at once on one node) the
  compilation took 1 min with 32 jobs; with 4 processes case 1, case 5 and
  `case1sa` took 5.4, 8.6 and 4.9 min (19 min in all), with 8 processes 3.8,
  5.0 and 3.7 min (12 min in all). There are about 1.9e5
  model particles at iteration 10000. Each MPI process uses about 1.5 GB of
  memory on passion, whatever the particle number, because `input/i3.conf`
  requests a buffer of 2e7 particles.

## Archived observation table

The supplied archive has SHA-256
`344d33e69c913a5e76d57ddb7c92c1a8d1e52a92a03c06f2f5849f70e45597be`.
Its canonical repository location is
`srcHartley2/tests/data/i3/Archive.zip`; the portable orchestrator verifies
that hash before regenerating the numerical brightness reference.
Its embedded `Model_Table_6cases.pdf` has SHA-256
`a88eadce0b9dbdd3f4fda0974ff00b6a791d516ff6be497e732b57bdb7f34e0c`.
`reference/i3_cases.csv` transcribes its exposure times, heliocentric distance,
radial velocity, spatial resolution, and table production rates. Rates are
interpreted as molecules per second. H2O values inferred from the raster red
curves are retained in the separate `plot_fit_q_h2o_s-1` column for future
comparison and are not used as source rates.

The observations are in 2025. This is independently consistent with the NASA
mission report; the archive file creation date is not an observation date.

## Solar-activity correction and reaction rates

The rate calculation implements the user-selected Moore and Mapaye (2025)
per-channel law

```text
j_1AU = A0 * F10.7P^alpha,
F10.7P = (daily adjusted F10.7 + centered 81-day mean)/2.
```

For every exposure endpoint, Sun-centered J2000 ecliptic vectors for Earth
and 3I were obtained from the NASA/JPL Horizons API (3I packed designation
`K25N010`). The same solar face was found with Carrington sidereal rotation
`360/25.38 deg/day`; the resulting Earth-equivalent interval was averaged
using official NRC adjusted 20-UT daily flux. `solar_activity_audit.csv`
retains endpoint shifts, unshifted controls, final shifted values, and the
method. The source snapshots used during derivation had these hashes:

- NRC daily flux table: `5962ab4b3dda01beab622fcfd75634908aca00b716bfdb6c2f22d5d10119330a`;
- Horizons 3I vectors: `82c17649f9a06df8c6542cc7f741ead0673531d088b113a58cce18a660710aab`;
- Horizons Earth vectors: `d809d1ab766343839afbde35d2ff7a5fe8a1f589a5dd9ea742e15191e3febd93`.

The authoritative services are
`https://www.spaceweather.gc.ca/solar_flux_data/daily_flux_values/fluxtable.txt`
and `https://ssd.jpl.nasa.gov/api/horizons.api`. No runtime network access is
needed. The generated runtime chemistry records contain the calculated 1-AU value;
the existing `HELIOCENTRIC` law then applies the case's inverse-square factor
once.

`photochemistry_channels.csv` contains the full neutral H2O descendant
network selected for this study: three H2O dissociation channels, three
state-labeled OH channels, two H2 dissociation channels, and neutral-system
photoionization/dissociative-ionization sinks for H2O, OH, H2, H, and O. O
electronic products are collapsed into the compiled O species, but reaction
IDs, rates, and excess energies remain distinct. H2O/H2 energies are from
Huebner and Mukherjee (2015) as tabulated by Carberry Mogan et al. (2022).
OH excess energies are state-labeled published values: 1.27 eV for O(3P)
from Bryans and Pesnell (2012), and 7.73/10.0 eV for O(1D)/O(1S) from
Bisikalo et al. (2015), Table 1. Bryans and Pesnell list the close 7.90/9.80
eV alternatives; the generator deliberately uses one cited table rather than
silently averaging the sources.

CO and CO2 are direct collision partners only. No CO/CO2 photochemistry is
invented.

## OH loss variants

The OH loss is a chemistry group with two variants, both compiled into the I3
executable (design, decisions, and tests: `srcHartley2/CHEMISTRY_VARIANTS.md`):

- `STATE_RESOLVED` (default): `OH_O3P_H`, `OH_O1S_H`, `OH_O1D_H`, and `OH_ION`
  with the per-case F10.7P-scaled rates above. All campaigns before
  2026-11-21 used it.
- `SA1982_VH`: one OH -> O + H channel (`OH_O_H_SA1982`, 0.36 eV) with
  k_d = 1/tau_FUV + 1/(S * OHTAUS(v_h)) at 1 AU and OH ionization
  (`OH_ION_SA1982`) at 0.05 k_d, both scaled by (1 AU / r_h)^2 and not by
  solar activity. OHTAUS and tau_FUV = 4.24e5 s come from
  `reference/oh_lifetime_sa1982.csv` (the legacy `BLOCKDATA OHPHOT` table,
  -60..+60 km/s in steps of 2 km/s, linear interpolation, clamped outside);
  S = 0.833e5 s and the fraction 0.05 are fixed in `input/i3.conf`. v_h is the
  case's `brightness.heliocentric_radial_velocity_km_s`. For the six cases the
  OH lifetime at 1 AU is 1.7-2.5 times that of `STATE_RESOLVED`.

`prepare_i3_cases.py` writes `chemistry.variant.OH_LOSS` (option `--oh-loss`,
per case `--oh-loss-case CASE=VARIANT`) and the table path
(`--oh-lifetime-table`, written relative to the output directory) into
`input/i3.in`, and always writes the state-resolved rates, so either variant
can also be chosen at run time with `--chemistry-variant OH_LOSS=...`. Another
solar-activity condition is represented by another table file of the same
format named in the input. `input/i3-test.in` has no variant keys and runs the
default. The edge correction (`srcHartley2/visualization/comet_edge_correction.py`)
takes the variant recorded in the run's brightness header.

## Source distribution, mesh, and collisions

All parents use a uniform 175-K, zero-drift surface source. This does not
sample an ordinary volume Maxwellian. The AMPS boundary injector samples

```text
p(v_vector) proportional to v_normal f_M(v_vector), v_normal > 0.
```

Consequently the speed marginal is `v` times the ordinary Maxwell speed
distribution and the angular marginal is the cosine law `p(mu)=2*mu`.
Residence weighting recovers the outgoing half-volume-Maxwellian used below.

For parent `j`, the surface number density is

```text
n_j = Q_j / [4*pi*R_n^2 * sqrt(2*k*T/(pi*m_j))].
```

For each direct parent `i`, the generator evaluates

```text
lambda_i = 1 / [sqrt(2) * sum_j(n_j*sigma_ij)]
```

with the exact collision records selected by the compiled capability at
175 K. The sampled-temperature floor and occupancy threshold are runtime
model settings in `i3.in`. The requested first-cell width is the minimum of
the H2O, CO, and CO2 mixture paths (CO2 is limiting in every case). It is
floored 1% above the finest cell the compiled AMR tree allows, which is the
radial extent / (BlockCells x 2^MaxMeshRefinmentLevel) = 0.349 m; AMPS
aborts on a finer request. At the current rates, case 1 is resolved at
0.444 m and cases 2--6 (mean free paths 0.076--0.27 m) are floored at
0.353 m, and the generated `i3.in` records each mean free path. The domain's
cometocentric outer radius is 3e9 m (3x10^6 km), with 2,000 ideal radial
cells and a 2.5-km spherical nucleus. The first campaign used 1e9 m, which
removed 14--37% of the H column at the median observation point.

### Production rates

`reference/i3_cases.csv` keeps the archived table rates unchanged. The
generator multiplies all three parent rates of each case by
`parent_rate_factor` in `reference/i3_rate_scaling.csv`. The current factors
(3.95, 4.81, 2.97, 1.74, 1.25, and 1.53 for cases 1--6) match the MAVEN/IUVS
OH(0-0) profiles to the converged AMPS OH, keeping the archive CO/H2O and
CO2/H2O ratios. The derivation is in
`validation_runs/i3_campaign_20261108/analysis_q_scaling/README.md`.

These factors are provisional. They were fitted to runs made before the DIM1
mover fix of 2026-11-22 (`src/pic/pic_mover.cpp`). In those runs the mover
deleted the molecules that returned to the nucleus instead of re-emitting
them thermally, so only 77--80% of the input H2O rate reached the coma; this
was a defect, not a physical return flux. With the fix, every returning
molecule is re-emitted and the steady net outflow is the input rate. The
same factors therefore supply about 1.25--1.3 times as much H2O to the coma
as in the fitted runs, and they must be refitted to runs with the fix. The
evidence is in `validation_runs/inner_boundary_probe_20261121/README.md`.
For the `SA1982_VH` OH loss, the rates refitted to runs with the fix are in the
deck of `campaigns/qfit_20261123/` (section "Consistency with MAVEN/IUVS").

### Time step

Each species' characteristic speed is a conservative upper bound on its
particle speed: 2,500 m/s for the direct parents (the first campaign reached
bulk + 3 sigma = 2.2 km/s), and parent bound plus maximum recoil for each
product. The Courant number of 0.8 therefore limits the fastest particle of
each species to 0.8 cells per step. Compared with the first campaign (400 m/s
bounds at Courant 0.25), the time step is 3.1 times longer for H, 2.9 for H2,
2.2 for O, and 1.6 for OH, which shortens the slow transit of collisionally
slowed H; the parent time step is 0.51 times as long.

The collision hierarchy is explicit. Three CO2-parent pairs retain Rubin et
al. (2011) Table 3. The selected completion adds Combi (1996) H2O/OH/H2/H/O/CO
values, followed only where needed by CHEMKIN-diameter/Lorentz hard-sphere
estimates. The unsupported OH--CO2, O--CO2, H2--CO2, and H--CO2 pairs remain
labeled estimates in the generated compiled capability table. Collision-pair
topology is compile-time because it defines the complete callback database;
no case-specific collision value is hidden in the executable.

The direct-source injection reference is derived for at least 800 particles
per first-cell parent population and is 59 events per parent time step. Regular block-local adaptation keeps the validated 800--3,200
range for directly represented populations; chemically produced species use
the separate 50--200 range, and direct-source weights remain locked outside
emergency common-factor coarsening. These are statistical controls and do not
alter the physical production rates above.

## Brightness scope and limitations

Each case requests 200 logarithmic impact parameters from the nucleus
surface to the finite domain edge (3x10^6 km since campaign 2). The input selects the reusable core
models `OH_AX00_SA1988_LOWELL_UNQUENCHED` and `H_LYA_IKL2020`, and supplies
the observation's heliocentric radial velocity, explicit Sun/comet/observer
geometry, and 1-AU LASP V4 Ly-alpha photon flux. The Lowell source quantity
is an integrated energy rate; each case explicitly selects 308.5 nm to
reproduce the archived photon conversion.

Brightness is sampled from individual model particles during every AMPS
sampling iteration. At each line-of-sight quadrature point, the DIM1 local
three-component velocity is rotated into the physical radial direction and
combined with the comet velocity before evaluating the heliocentric radial
Doppler speed. Thus H Ly-alpha uses the simulated velocity distribution; the
archived table's scalar comet radial velocity only supplies the bulk vector
`V_comet=Vr*e_r`. The velocity-dependent core model is evaluated per particle
without clamping or extrapolation. A conservative line-center cross section
`9.5e-18 m2` with threshold `tau=0.1` flags where optically thin output needs
full frequency-dependent transfer. It does not attenuate the result.

The geometry vectors in `reference/i3_cases.csv` were derived at each
exposure midpoint from geometric J2000-ecliptic JPL Horizons states for the
comet and Mars center: `e_r` points from the Sun to the comet, `LOS` points
from the comet to Mars, and the positive impact direction is the projection
of `e_r` onto the observer sky plane. The vectors are explicit case data, not
compiled constants. They are unit normalized and `LOS dot IMPACT=0` is
enforced by both the generator and runtime parser. The archived scalar radial
velocities remain authoritative; current-solution Horizons velocity was not
substituted for those values.

The frozen LASP source subset used for derivation had SHA-256
`672c9577fad0019d8ee7a6a8198604afd4671a5895ef66ee3e0cc544aee9a5db`.
The authoritative dataset is the LASP/LISIRD Version-4 daily composite
(Machol et al. 2019). OH factors follow Schleicher and A'Hearn (1988), using
the Lowell Observatory service. A Sun-directed H radiation-pressure force is
not applied in exact spherical symmetry; replacing it with a cometocentric
radial force would be physically incorrect. Particle-resolved brightness is
written as ordinary Tecplot data using
`PT/plots/pic.<species>.brightness.s=<species-index>.out=<output-index>.dat`.
The integral stops at the finite domain and performs no unreported outer-tail
continuation. The far-coma (edge) correction used in the comparison plots is
applied only in post-processing; see "What does 'corrected for the 3e9-m edge
(collisionless reference)' mean?" below.

### O I 130.4-nm brightness

Since 2026-11-19 `input/i3.in` also samples the atomic-oxygen 130.4-nm
triplet (130.217 + 130.486 + 130.603 nm), as three additive components of
the same particle-resolved sampler. They are written as three column groups of
`PT/plots/pic.O.brightness.s=2.out=<k>.dat`, each with its own column
density (identical), effective g factor, brightness, and optical-depth flag:

| record | transition label | core model | process |
|---|---|---|---|
| `brightness.emission.O_DIRECT_KVB2022` | `OI_1304_TRIPLET_DIRECT_KVB2022` | `O_I_1304_KVB2022_DIRECT_J2` | direct solar pumping at 130.217 nm, Gladstone (1992) line shape |
| `brightness.emission.O_DIRECT_SUMER2001` | `OI_1304_TRIPLET_DIRECT_SUMER2001` | `O_I_1304_SUMER2001_DIRECT_J2` | the same, SOHO/SUMER atlas line shape |
| `brightness.emission.O_LYB_BOWEN` | `OI_1304_TRIPLET_LYB_BOWEN_SUMER2001` | `O_I_1304_SUMER2001_LYB_BOWEN_J2` | solar Lyman-beta pumping at 102.576 nm and cascade (Bowen fluorescence) |

The total 130.4-nm brightness is one direct component plus the Bowen
component. The two direct components bracket the solar line wings, which no
available full-disk measurement resolves. At the comet's radial velocity, the
1-AU g factors (photons per second per O atom in 2p4 3P2) are:

| case | rdot (km/s) | direct, KVB2022 | direct, SUMER2001 | Lyman-beta (Bowen) |
|---|---|---|---|---|
| 1 | -39.7 | 3.3e-8 | 1.7e-6 | 3.9e-7 |
| 2 | -36.2 | 1.4e-7 | 2.7e-6 | 4.1e-7 |
| 3 | -29.6 | 1.3e-6 | 4.7e-6 | 4.4e-7 |
| 4 | -5.8 | 1.3e-5 | 1.3e-5 | 4.2e-7 |
| 5 | +0.4 | 1.0e-5 | 1.3e-5 | 4.2e-7 |
| 6 | +7.1 | 1.4e-5 | 1.1e-5 | 4.2e-7 |

Near rest (cases 4--6) the two line shapes agree within 30% and the Bowen term
is 3--4% of the total. In cases 1--3 the comet samples the far wing of the
solar lines: the case-1 total is 0.42--2.1e-6 and the Bowen term is a large or
dominant part of it, so the O brightness of these cases carries a factor of
2--5 line-shape uncertainty. See `src/models/resonance_fluorescence/README.md`
for the sources, the 2p4 3P2 ground-level assumption, and the exclusions
(electron impact, prompt emission, optical depth).

Two solar inputs per case come from `reference/solar_fuv_lines.csv`, written by

```sh
PYTHONDONTWRITEBYTECODE=1 python3 srcHartley2/i3/derive_solar_fuv_lines.py          # from the frozen snapshot
PYTHONDONTWRITEBYTECODE=1 python3 srcHartley2/i3/derive_solar_fuv_lines.py --check  # is the CSV current?
```

The source is the LASP/LISIRD FISM2 daily spectrum (`fism_daily_hr`, 0.1-nm
bins), averaged over the same Earth-equivalent interval as F10.7P and Lyman
alpha. `brightness.solar_oi1304_triplet_flux_1au_photon_cm-2_s-1` is the
FISM2 130.1--130.7 nm flux relative to 2009-03-01 (the SORCE SOLSTICE day of
the Killen et al. table), 1.21--1.27, times the triplet flux that table
implies (8.41e9 photons cm^-2 s^-1); the ratio removes the FISM2/SOLSTICE
calibration offset. `brightness.solar_lyb_flux_1au_photon_cm-2_s-1` is the
absolute FISM2 flux in 102.4--102.8 nm, 4.82--4.96e9 photons cm^-2 s^-1.
The frozen LISIRD responses (retrieved 2026-11-19) are in `reference/fism2/`:

- `fism2_daily_hr_1300_1308A_20251001_20251031.csv`: `57d238957a16a6e589038e4ef0aee1b3df987934c477e998e657ef1de4f97634`;
- `fism2_daily_hr_1300_1308A_20090301.csv`: `48d69005b640880277fd33b3b4d926f731e88c381515a4b5eb9c1dabea0eeafb`;
- `fism2_daily_hr_1024_1028A_20251001_20251031.csv`: `291fbd8a1f2a7d3ba555347fc12e09001806665202d8da2c6fd6d069e73ada1c`;
- `fism2_daily_hr_1024_1028A_20090301.csv`: `8eaabfa43b1b3d2dac738392dd0e78223e2b581dd4f75bd11768ca842edc3953`.

The O line-centre optical-depth diagnostic uses the 130.217-nm line
(f = 0.0520) with a 1 km/s Doppler parameter, 1.0e-17 m^2, and flags
tau > 0.1. An O column of 1e17 m^-2 already reaches tau = 1, so the flag is
expected near the nucleus of the high-production cases; as for H, the
output stays optically thin and the flag marks where it is not valid.

### Shared velocity-dependent fluorescence data

The authoritative H, OH, and O reference data and evaluators now live in the
application-independent core module
`src/models/resonance_fluorescence/`. Its manifest records source URLs,
citations, units, valid velocity intervals, retrieval snapshot, and SHA-256
hashes. Runtime values come from the immutable compiled representation: there
is no network or data-file access in a sampling loop.

The H model evaluates the irradiance-dependent IKL equations directly, so a
case-specific H velocity table is neither stored nor needed. The OH model
interpolates all 1,201 reviewed, non-extrapolated Lowell samples from -60 to
+60 km/s. Both models reject velocities outside their supported intervals.
Core tests reproduce the six archived scalar case values (within the stated
rounding tolerances), verify inverse-square scaling, and audit every source
hash. Run them with:

```sh
make -C src/models/resonance_fluorescence test
```

## Chemical model and g-factors in detail

Added 2026-11-26. The three observed emissions depend on two parts of the model:

- **Chemistry and transport.** These set how many OH molecules, H atoms and O atoms are where.
- **The g-factor.** This is the number of photons that one molecule or atom emits per second.

This section describes both as implemented. The sections above give the inputs, files and commands.
The numbers are for the six cases. Q(H2O) does not enter the rates or g-factors.

### Species

`input/i3.conf` compiles seven neutral species: H, H2, O, OH, H2O, CO and CO2.

- **Parents.** H2O, CO and CO2 are injected at the nucleus surface (175 K).
- **Daughters.** OH, H, H2 and O are produced only by the chemistry below.
- **CO and CO2** are collision partners only. They have no photochemistry.
- **Ions** are not tracked. Ionization, and dissociative ionization, remove the neutral; no neutral product
  is created.
- **No UV shielding.** The solar UV is not attenuated in the coma, so every rate below applies everywhere.

### Photolysis network and rates

Each reaction rate is computed at 1 AU from the per-channel solar-activity law of Moore and Mapaye (2025):

```text
k_1AU = A0 * F10.7P^alpha,   F10.7P = (daily adjusted F10.7 + centred 81-day mean) / 2
k(r_h) = k_1AU * (1 AU / r_h)^2
```

F10.7P is averaged over each case's Earth-equivalent interval (section "Solar-activity correction and
reaction rates"). It is 136.2, 142.9, 139.7, 143.6, 150.4 and 138.1 sfu for cases 1--6.

The generator writes `k_1AU` per case as `chemistry.rate.<ID>_1au_s-1`. The `HELIOCENTRIC` law applies
`(1 AU / r_h)^2` once. In the 1-D model, r_h is constant within a case, so each rate is a constant of the
case.

A0, alpha and the excess energies are in `reference/photochemistry_channels.csv`. In the table, "1-AU rate"
gives the range over the six cases. Within a channel the cases differ by 1--12%; the channels with larger
alpha differ more. "Product speeds" are the recoil speeds in the
parent's rest frame (explained after the table).

| ID | Reaction | A0 (s^-1) | alpha | 1-AU rate (s^-1) | Excess energy (eV) | Product speeds (km/s) |
|---|---|--:|--:|---|--:|---|
| `H2O_H_OH` | H2O -> H + OH | 3.60e-6 | 0.24 | 1.17--1.20e-5 | 4.04 | H 27.0, OH 1.60 |
| `H2O_H2_O` | H2O -> H2 + O | 1.80e-7 | 0.36 | 1.06--1.09e-6 | 3.94 | H2 18.3, O 2.31 |
| `H2O_2H_O` | H2O -> 2H + O | 2.40e-7 | 0.36 | 1.41--1.46e-6 | 0.697 | three-body, random split |
| `H2O_OHPLUS_H_ION`, `H2O_OPLUS_H2_ION`, `H2O_HPLUS_OH_ION`, `H2O_ION` | H2O -> sink | see CSV | see CSV | 8.1--8.7e-7 together | 0 | none |
| `OH_O3P_H` | OH -> O(3P) + H | 3.97e-6 | 0.059 | 5.31--5.34e-6 | 1.27 | H 15.1, O 0.95 |
| `OH_O1D_H` | OH -> O(1D) + H | 1.38e-6 | 0.35 | 7.71--7.98e-6 | 7.73 | H 37.3, O 2.35 |
| `OH_O1S_H` | OH -> O(1S) + H | 1.74e-7 | 0.36 | 1.02--1.06e-6 | 10.0 | H 42.4, O 2.67 |
| `OH_ION` | OH -> sink | 1.53e-8 | 0.68 | 4.32--4.63e-7 | 0 | none |
| `H2_2H_EXCITED` | H2 -> 2H | 1.03e-8 | 0.36 | 6.0--6.3e-8 | 0.488 | each H 6.8 |
| `H2_2H` | H2 -> 2H | 6.84e-9 | 0.50 | 8.0--8.4e-8 | 8.22 | each H 28.1 |
| `H2_ION`, `H2_DISS_ION` | H2 -> sink | see CSV | see CSV | 1.4--1.5e-7 together | 0 | none |
| `H_ION` | H -> sink | 1.20e-8 | 0.45 | 1.10--1.15e-7 | 0 | none |
| `O_ION` | O -> sink | 1.81e-8 | 0.67 | 4.87--5.21e-7 | 0 | none |

The energy sources are as follows:

- **H2O and H2 channels:** Huebner and Mukherjee (2015), as tabulated by Carberry Mogan et al. (2022).
- **OH channels:** Bryans and Pesnell (2012) for O(3P), and Bisikalo et al. (2015) for O(1D) and O(1S).
- **Ionization rates:** Moore and Mapaye (2025).

O(1D) and O(1S) are the electronic states at birth. The model has only one O species, so all of them become
ordinary O atoms: there is no O(1D) 630-nm or O(1S) 557.7-nm emission and no quenching. The channels keep
separate IDs, rates and excess energies.

At 1 AU, the lifetimes and branching are:

- **H2O:** total lifetime 6.5--6.7e4 s. The branches are H + OH 78%, 2H + O 9.4%, H2 + O 7.1% and ionization
  5.5%. At the comet this lifetime is 1.2e5 s (cases 4--6) to 2.0e5 s (case 1).
- **OH:** in the default (`STATE_RESOLVED`) OH loss, the lifetime is 6.7--6.9e4 s. The branches are
  O(1D) + H 53--54%, O(3P) + H 36--37%, O(1S) + H 7.1% and ionization 3.0%.
- **Other species:** H lives 8.7--9.1e6 s, O 1.9--2.1e6 s and H2 3.4--3.6e6 s.

**How a reaction is carried out** (`srcHartley2/CometChemistry.cpp`):

1. A parent particle reacts at the total rate of its species, using its species-local time step.
2. One channel is chosen with probability k_i / k_total.
3. All products of that event are created together. In I3, reactions occur stochastically in the ordinary
   way: no forced reactions and no channel biasing.
4. The product velocities are the parent velocity plus an isotropic recoil. The recoil conserves momentum,
   and its kinetic energy in the parent frame equals the channel's full excess energy.

All of the excess energy goes into translation; no internal excitation of OH or H2 is kept. The speeds in
the table follow from this:

- **Two-body channels:** each product's speed is fixed (momentum balance).
- **H2 -> 2H:** the two H atoms share the energy equally.
- **H2O -> 2H + O:** the energy is split at random among the three products.

The parent's own velocity is then added.

### OH loss variants used in the comparisons

The OH loss is the `OH_LOSS` chemistry group (section "OH loss variants" and
`srcHartley2/CHEMISTRY_VARIANTS.md`):

- **`STATE_RESOLVED`** uses the four OH channels above.
- **`SA1982_VH`** replaces them with one lumped channel, `OH_O_H_SA1982` (OH -> O + H, 0.36 eV), plus
  ionization `OH_ION_SA1982`:

```text
k_d(1 AU)   = 1/tau_FUV + 1/(S * OHTAUS(v_h)),   tau_FUV = 4.24e5 s,  S = 0.833e5 s
k_ion(1 AU) = 0.05 * k_d
both * (1 AU / r_h)^2, no solar-activity scaling
```

The terms in this formula are:

- `OHTAUS` is the heliocentric-velocity-dependent part of the OH photodissociation lifetime, from the legacy
  Fortran `BLOCKDATA OHPHOT` (which cites Schleicher and A'Hearn 1982, ApJ 258, 864). It is tabulated in
  `reference/oh_lifetime_sa1982.csv` (-60..+60 km/s, 2 km/s steps, linear interpolation, clamped outside).
- `tau_FUV` is the velocity-independent FUV/EUV part (mostly Lyman-alpha).
- `v_h` is the case's `brightness.heliocentric_radial_velocity_km_s`.

The OH lifetime uses this one bulk value per case. The g-factors below are evaluated per particle.

| Case | v_h (km/s) | OHTAUS (1e5 s) | k_d, 1 AU (s^-1) | k_ion, 1 AU (s^-1) | OH lifetime, 1 AU (s) | `STATE_RESOLVED` lifetime, 1 AU (s) |
|---|--:|--:|--:|--:|--:|--:|
| 1 | -39.7 | 3.755 | 5.56e-6 | 2.78e-7 | 1.71e5 | 6.91e4 |
| 2 | -36.2 | 3.320 | 5.97e-6 | 2.99e-7 | 1.59e5 | 6.83e4 |
| 3 | -29.6 | 2.860 | 6.56e-6 | 3.28e-7 | 1.45e5 | 6.87e4 |
| 4 | -5.8 | 2.035 | 8.26e-6 | 4.13e-7 | 1.15e5 | 6.82e4 |
| 5 | +0.4 | 2.760 | 6.71e-6 | 3.35e-7 | 1.42e5 | 6.74e4 |
| 6 | +7.1 | 3.420 | 5.87e-6 | 2.93e-7 | 1.62e5 | 6.89e4 |

`SA1982_VH` OH lives 1.7--2.5 times longer. Its H atoms from OH leave at 8.0 km/s and its O atoms at
0.51 km/s; the state-resolved channels give 15--42 km/s and 0.95--2.7 km/s. The H2O network is the same in
both variants.

The run log and every brightness header record:

- the active variant (`Chemistry.Variant.OH_LOSS`);
- the table rates (`Chemistry.TableRate.*`);
- the SHA-256 of the table file.

The comparison with MAVEN/IUVS in `validation_runs/i3_qfit_campaign_20261123` uses `SA1982_VH`. Its deck,
build input and scripts are in `campaigns/qfit_20261123/`. Q(H2O) is fitted to the IUVS OH: 1.85e28, 3.78e28, 8.89e28, 2.10e29, 1.53e29 and 1.48e29 s^-1 for cases 1--6. CO and CO2
are as in the generated `input/i3.in`.

### g-factors: what AMPS evaluates

All three emissions are treated as optically thin, isotropic (4 pi) resonance fluorescence. A molecule or
atom moving with heliocentric velocity `V` sees the solar line Doppler-shifted by

```text
v_r = (V_comet + v_particle) . e_r,     V_comet = rdot * e_r
```

where `rdot` is the case's `brightness.heliocentric_radial_velocity_km_s` and `e_r` points from the Sun to
the comet.

The brightness sampler (`srcHartley2/CometBrightness.cpp`) handles each line-of-sight point as follows:

1. It rotates the particle's DIM1 local velocity into the physical frame.
2. It evaluates the g-factor of that particle at its own `v_r`, which includes the Swings effect particle by
   particle.
3. It adds `column x g / 1e10` to the brightness in rayleigh.

No velocity is clamped or extrapolated. A particle outside a model's velocity range is either excluded and
reported, or stops the run, according to `brightness.velocity_domain_policy`.

The output tables `PT/plots/pic.<species>.brightness.s=<i>.out=<k>.dat` record, per impact parameter:

- the column;
- the brightness;
- the "Effective Photon g Factor" (brightness x 1e10 / column), i.e. the column-weighted mean g that was
  applied.

At start-up AMPS also evaluates every line at the bulk `rdot`, as a check of the inputs. All g-factors
scale as `(1 AU / r_h)^2`.

The models live in `src/models/resonance_fluorescence/`:

- its manifest records the sources, URLs, units, velocity ranges and SHA-256;
- its tests check the evaluators against the source data.

The case inputs are in `reference/i3_cases.csv` (OH, H) and `reference/solar_fuv_lines.csv` (O).

#### OH A-X (0-0) band, 308.5 nm (`OH_AX00_SA1988_LOWELL_UNQUENCHED`)

Source: the fluorescence efficiency of Schleicher and A'Hearn (1988, ApJ 331:1058), from the Lowell
Observatory comet g-factor service. The service gives the (0-0) band's energy g-factor at 1 AU
(erg s^-1 molecule^-1) as a function of heliocentric radial velocity. The data were retrieved from -60 to +60
km/s in 0.1 km/s steps; all 1,201 values are reviewed, interpolated linearly and never extrapolated.

- **Unquenched.** These are the collision-free values. Collisions in the inner coma change the OH
  ground-state populations, and with them the g-factor; that effect is not included.
- **Photon conversion.** Energy is converted to photons at the effective band wavelength of 308.5 nm, which
  each case selects explicitly to reproduce the archived conversion.
- **No solar-activity scaling.** The values are for one fixed solar spectrum.

The solar spectrum near 309 nm is full of absorption lines, so g depends strongly on velocity (Swings
effect). Within +-20 km/s it is lowest at -0.3 km/s, 1.49e-15 erg s^-1 at 1 AU. It reaches 2.68e-15 at
+6 km/s and 2.47e-15 at -10 km/s, and its largest value is 5.93e-15 at +15 km/s.

| Case | rdot (km/s) | energy g, 1 AU (erg s^-1) | photon g, 1 AU (s^-1) | photon g at r_h (s^-1) | applied / bulk at 1e5 km | at 1e6 km |
|---|--:|--:|--:|--:|--:|--:|
| 1 | -39.7 | 3.55e-15 | 5.52e-4 | 1.80e-4 | 0.99 | 0.99 |
| 2 | -36.2 | 3.33e-15 | 5.18e-4 | 1.88e-4 | 1.02 | 1.03 |
| 3 | -29.6 | 3.06e-15 | 4.75e-4 | 2.00e-4 | 0.98 | 0.94 |
| 4 | -5.8 | 1.71e-15 | 2.66e-4 | 1.44e-4 | 1.01 | 1.01 |
| 5 | +0.4 | 1.50e-15 | 2.33e-4 | 1.26e-4 | 1.09 | 1.21 |
| 6 | +7.1 | 2.70e-15 | 4.20e-4 | 2.24e-4 | 1.02 | 1.05 |

"Applied / bulk" is the Effective Photon g Factor of the comparison runs (`i3_qfit_campaign_20261123`,
output 4) divided by the g at `rdot`. In case 5 the comet sits at the minimum of the g curve, so the spread
of OH velocities raises the applied g-factor by 9% at 1e5 km and 21% at 1e6 km. The values of the converged
runs, including the applied g at the IUVS points, are in "OH and H: the g-factors applied in the converged
runs" below.

#### H Lyman-alpha, 121.6 nm (`H_LYA_IKL2020`)

Source: the solar Lyman-alpha line model of Kowalska-Leszczynska et al. (2020, ApJS 247:62), the authors'
Table 1 (`table1v4.txt`). The model gives the radiation-pressure factor `mu` (Lyman-alpha radiation pressure
relative to solar gravity) as an analytic function of radial velocity:

- a kappa function for the line;
- minus a Gaussian for its self-reversed core;
- plus a linear background.

Each of the nine coefficients depends linearly on the total solar Lyman-alpha flux. The model covers
-200..+200 km/s and is evaluated directly; no H table is stored.

The flux is the LASP/LISIRD composite Lyman-alpha, version 4 (Machol et al. 2019), averaged over the
case's Earth-equivalent interval: 5.10--5.45e11 photons cm^-2 s^-1 at 1 AU (`h_lya_photon_flux_1au` in
`reference/i3_cases.csv`).

`mu` is converted into a photon scattering rate by momentum balance. Each scattered photon transfers
`h nu / c` of radial momentum, so

```text
g(1 AU) = mu * (G M_sun m_H / AU^2) / (h nu / c),     g(r_h) = g(1 AU) * (1 AU / r_h)^2
```

| Case | rdot (km/s) | Ly-alpha flux, 1 AU (cm^-2 s^-1) | g, 1 AU (s^-1) | g at r_h (s^-1) | applied / bulk at 1e5 km | at 1e6 km |
|---|--:|--:|--:|--:|--:|--:|
| 1 | -39.7 | 5.10e11 | 2.96e-3 | 9.66e-4 | 0.96 | 0.95 |
| 2 | -36.2 | 5.28e11 | 2.95e-3 | 1.07e-3 | 0.97 | 0.95 |
| 3 | -29.6 | 5.44e11 | 2.85e-3 | 1.20e-3 | 0.97 | 0.95 |
| 4 | -5.8 | 5.24e11 | 2.42e-3 | 1.31e-3 | 1.01 | 1.01 |
| 5 | +0.4 | 5.45e11 | 2.54e-3 | 1.37e-3 | 1.01 | 1.02 |
| 6 | +7.1 | 5.45e11 | 2.55e-3 | 1.36e-3 | 1.03 | 1.03 |

At 1 AU the g-factor is highest in cases 1--3, despite their lower flux. At -30 to -40 km/s the comet sees
the brighter part of the solar line instead of its self-reversed centre. The applied ratios above are from
output 4; the converged values follow in "OH and H: the g-factors applied in the converged runs".

The H output stays optically thin. A conservative line-centre cross section (9.5e-18 m^2: b = 8 km/s,
f = 0.4164) flags where tau > 0.1, but the result is not attenuated.

The radiation-pressure acceleration that defines `mu` is not applied to the H trajectories: in exact
spherical symmetry a Sun-directed force cannot be represented.

#### OH and H: the g-factors applied in the converged runs

Added 2026-12-18. The two tables above give the g at the comet's `rdot` and the applied / bulk ratio of
output 4. This subsection gives the values of the converged comparison runs. These are the
`i3_qfit_campaign_20261123` runs: `SA1982_VH`, with Q(H2O) fitted to the IUVS OH. The last output of each
run is used:

- output 6 for cases 1, 2, 3 and 5;
- output 8 for case 4;
- output 9 for case 6.

Three values are given per case. All are photons s^-1 per OH molecule or H atom at the case's r_h.

- **g at `rdot`.** This is the g of a molecule or atom at rest in the comet frame. It sees the solar line
  shifted only by the comet's own `rdot`.
  - OH: the Lowell energy g divided by hc / 308.5 nm.
  - H: IKL2020 with the case's Lyman-alpha flux.
  - Both are multiplied by (1 AU / r_h)^2.
- **Applied, at the IUVS points.** AMPS evaluates g for every particle at its own heliocentric radial
  velocity: `rdot` plus the particle's velocity along the Sun direction. Each brightness table records the
  column-weighted mean along each line of sight (brightness x 1e10 / column, the "Effective Photon g
  Factor"). The table below gives that mean at the MAVEN/IUVS impact parameters of the case. All IUVS points
  lie inside the domain.
- **Applied, whole domain.** This is `1e10 * integral(B b db) / integral(N b db)` over the tabulated b. It
  equals all photons per second of the sampled particles divided by their number. It covers only the
  simulated domain, whose outer radius is 4e9 m in this campaign.

Parentheses give the ratio to the g at `rdot`. The last column gives the number of IUVS points and their
range of impact parameter, in 1e5 km.

OH A-X (0-0):

| Case | r_h (AU) | rdot (km/s) | g at `rdot`, 1 AU | g at `rdot`, r_h | applied, IUVS points | applied, whole domain | IUVS points |
|---|--:|--:|--:|--:|--:|--:|--:|
| 1 | 1.75 | -39.7 | 5.513e-4 | 1.800e-4 | 1.782--1.783e-4 (0.990--0.991) | 1.784e-4 (0.991) | 4 (0.39--1.56) |
| 2 | 1.66 | -36.2 | 5.187e-4 | 1.882e-4 | 1.906--1.916e-4 (1.013--1.018) | 1.920e-4 (1.020) | 8 (0.28--2.24) |
| 3 | 1.54 | -29.6 | 4.768e-4 | 2.010e-4 | 1.930--1.964e-4 (0.960--0.977) | 1.921e-4 (0.956) | 5 (0.53--2.65) |
| 4 | 1.36 | -5.8 | 2.656e-4 | 1.436e-4 | 1.451--1.452e-4 (1.011) | 1.450e-4 (1.010) | 3 (1.60--4.80) |
| 5 | 1.36 | +0.4 | 2.330e-4 | 1.259e-4 | 1.404--1.446e-4 (1.115--1.148) | 1.442e-4 (1.145) | 2 (1.80--3.60) |
| 6 | 1.37 | +7.1 | 4.209e-4 | 2.242e-4 | 2.289--2.311e-4 (1.021--1.030) | 2.311e-4 (1.031) | 2 (2.10--4.20) |

H Lyman-alpha:

| Case | r_h (AU) | rdot (km/s) | g at `rdot`, 1 AU | g at `rdot`, r_h | applied, IUVS points | applied, whole domain | IUVS points |
|---|--:|--:|--:|--:|--:|--:|--:|
| 1 | 1.75 | -39.7 | 2.958e-3 | 9.659e-4 | 9.263--9.340e-4 (0.959--0.967) | 9.166e-4 (0.949) | 11 (0.39--4.29) |
| 2 | 1.66 | -36.2 | 2.954e-3 | 1.072e-3 | 1.028--1.045e-3 (0.959--0.975) | 1.013e-3 (0.945) | 14 (0.28--3.92) |
| 3 | 1.54 | -29.6 | 2.852e-3 | 1.202e-3 | 1.144--1.173e-3 (0.952--0.975) | 1.136e-3 (0.944) | 14 (0.53--7.42) |
| 4 | 1.36 | -5.8 | 2.419e-3 | 1.308e-3 | 1.314--1.315e-3 (1.005) | 1.316e-3 (1.006) | 7 (1.60--11.2) |
| 5 | 1.36 | +0.4 | 2.535e-3 | 1.371e-3 | 1.389--1.394e-3 (1.014--1.017) | 1.395e-3 (1.018) | 8 (1.80--14.4) |
| 6 | 1.37 | +7.1 | 2.548e-3 | 1.357e-3 | 1.395--1.408e-3 (1.028--1.037) | 1.406e-3 (1.035) | 9 (2.10--18.9) |

**Why the applied g differs from the g at `rdot`.**

- **OH, case 5: +12 to +15% at the IUVS points.** `rdot` = +0.4 km/s lies at the minimum of the OH g curve
  (-0.3 km/s), so any spread of OH velocities raises the mean. The effect grows with distance: +3% at 1e3 km
  and +21% at 1e6 km.
- **OH, other cases: -4% to +3%.**
- **H, cases 1--3: 2.5--5% lower at the IUVS points, 5--6% over the whole domain.** The H atoms move at
  tens of km/s. They sample the solar line far on both
  sides of `rdot`, and averaged over that range the line is fainter than at -30 to -40 km/s.
- **H, cases 4--6: 0.5--3.5% higher.** `rdot` is near the self-reversed centre of the line, so the same
  spread raises the mean.

At 1e5 and 1e6 km the converged ratios agree within 0.01 with the output-4 ratios in the two tables above.
The edge-corrected
comparison curves assume the applied g of each ray for the atoms beyond the domain (section "What does
'corrected for the 3e9-m edge (collisionless reference)' mean?").

**How it was computed.** The script is
`validation_runs/i3_qfit_campaign_20261123/report_20261124/scripts/make_oh_h_gfactor_figure.py`, outside git.
Run it from the AMPS root; it takes about 1 minute:

```sh
python3 validation_runs/i3_qfit_campaign_20261123/report_20261124/scripts/make_oh_h_gfactor_figure.py
```

It works as follows:

- **g at `rdot`.** It compiles `scripts/gfactor_oh_h_driver.cpp` with
  `src/models/resonance_fluorescence/resonance_fluorescence.cpp` and calls the same `Evaluate()` that
  `CometBrightness.cpp` calls. The OH photon conversion is the same as `EnergyRateToPhotonRate`. The results
  agree with `reference/i3_cases.csv` within 0.35% for OH and 0.01% for H. That file's OH values were made
  from the energy g rounded to three digits.
- **Applied g.** It reads the converged brightness tables.
- **Checks.**
  - The "Effective Photon g Factor" column equals brightness x 1e10 / column to 1e-9.
  - No particle lies outside a model's velocity range: the excluded column fraction is 0 everywhere.

Outputs, in `validation_runs/i3_qfit_campaign_20261123/report_20261124/`:

- `plots/oh_h_gfactor_final.png` (log distance) and `plots/oh_h_gfactor_final_linear.png` (linear distance).
  Each figure shows:
  - g at 1 AU against radial velocity, with the cases marked;
  - the three values of each case;
  - applied g / g at `rdot` against impact parameter, with the IUVS points marked.
- `data/oh_h_gfactor_cases_final.csv`: one row per case.
- `data/oh_h_gfactor_final.json`: also the g at every IUVS point, the run paths and the SHA-256 of the
  brightness tables and of the fluorescence code.
- `data/oh_h_gfactor_profiles_final.csv`: applied g against b.
- `data/oh_h_gfactor_1au_curves.csv`: the g curves at 1 AU.

#### O I 130.4-nm triplet (`O_I_1304_KVB2022_DIRECT_J2` + `O_I_1304_SUMER2001_LYB_BOWEN_J2`)

The g-factor counts photons of the whole triplet (130.217 + 130.486 + 130.603 nm), which IUVS does not
resolve. It is given per O atom in the 2p4 3P2 ground level; the 3P1 and 3P0 levels relax radiatively within
3.1 h and 16 h. The comparison uses the sum of two terms (section "O I 130.4-nm brightness").

**Direct scattering at 130.217 nm (KVB2022).** The source is the data behind Fig. 14 of Killen, Vervack and
Burger (2022, ApJS 263:37):

- **The source table.** It gives the g-factors of the three lines from -50 to +50 km/s in 0.1 km/s steps, at
  0.352 au. They are computed from Gladstone (1992) two-Gaussian solar line shapes scaled to the SORCE
  SOLSTICE spectrum of 2009-03-01.
- **What we use.** We take the 130.217-nm (3P2 - 3S1) table and multiply it by 0.352^2 to get 1 AU. We use it
  within +-48 km/s, where the generated profiles end.
- **Scaling to the case.** The table is multiplied by the case triplet flux divided by the 8.41e9 photons
  cm^-2 s^-1 that the table implies.
- **The case triplet flux.** It is that reference times the FISM2 130.1--130.7-nm flux of the case's
  Earth-equivalent interval divided by the FISM2 flux of 2009-03-01. The ratio is 1.21--1.27 and cancels the
  FISM2/SOLSTICE calibration offset.

**Lyman-beta (Bowen) fluorescence.** Solar Lyman-beta pumps 3P2 to 3d 3D at 102.576 nm, and the 1128.7-nm and
844.6-nm cascade reaches 3s 3S1 and gives one triplet photon.

- **Line shape.** The solar line shape is from the SOHO/SUMER quiet-Sun disk-centre atlas (Curdt et al. 2001,
  from BASS2000). It is normalized to the case's FISM2 102.4--102.8-nm flux, 4.82--4.96e9 photons cm^-2 s^-1
  at 1 AU.
- **Atomic data.** Oscillator strengths and the branching to 1128.7 nm (0.287--0.289) are from NIST ASD.
- **Size.** The term is about 4.2e-7 s^-1 at 1 AU and almost independent of velocity.

| Case | rdot (km/s) | direct, 1 AU (s^-1) | Bowen, 1 AU (s^-1) | total at r_h (s^-1) | Bowen share | applied / bulk at 1e5 km |
|---|--:|--:|--:|--:|--:|--:|
| 1 | -39.7 | 3.30e-8 | 3.91e-7 | 1.38e-7 | 92% | 1.02 |
| 2 | -36.2 | 1.44e-7 | 4.09e-7 | 2.01e-7 | 74% | 1.05 |
| 3 | -29.6 | 1.29e-6 | 4.42e-7 | 7.30e-7 | 25% | 1.14 |
| 4 | -5.8 | 1.27e-5 | 4.18e-7 | 7.11e-6 | 3% | 0.97 |
| 5 | +0.4 | 1.04e-5 | 4.25e-7 | 5.85e-6 | 4% | 1.01 |
| 6 | +7.1 | 1.40e-5 | 4.17e-7 | 7.66e-6 | 3% | 1.02 |

**Velocity spread.** In cases 1--3, `rdot` lies on the steep wing of the solar line, so the velocity spread
of the O atoms raises the applied g-factor. In case 3 it is 37% higher at 2/3 of the domain radius.

**Line-shape uncertainty.** The direct term of cases 1--3 depends on the far wing of the assumed line shape.
The SUMER-atlas shape (`O_I_1304_SUMER2001_DIRECT_J2`, also written to the output) gives 53, 18 and 3.6 times
the KVB2022 value for cases 1, 2 and 3. Within |v| < 10 km/s the two shapes agree within 30%.

**Not included in the O model:**

- electron impact;
- prompt emission from photodissociation of H2O, CO or CO2;
- optical depth. The 130.217-nm line-centre tau exceeds 0.1 in all IUVS bins of case 5; it is flagged but
  not applied.

### Where the numbers come from

| Quantity | File | Written by |
|---|---|---|
| A0, alpha, excess energies | `reference/photochemistry_channels.csv` | reviewed transcription |
| F10.7P per case | `reference/i3_cases.csv`, `reference/solar_activity_audit.csv` | derivation recorded in this README |
| per-case rates `chemistry.rate.*` | `input/i3.in` | `prepare_i3_cases.py` |
| `SA1982_VH` lifetime table | `reference/oh_lifetime_sa1982.csv` | legacy `BLOCKDATA OHPHOT` |
| OH, H and O g-factor data and evaluators | `src/models/resonance_fluorescence/` | `tools/generate_reference_tables.py` |
| Ly-alpha flux and bulk OH/H g at r_h | `reference/i3_cases.csv` | `prepare_i3_cases.py` inputs |
| O triplet and Ly-beta fluxes | `reference/solar_fuv_lines.csv` | `derive_solar_fuv_lines.py` |
| applied g-factor | "Effective Photon g Factor" columns of the brightness tables | AMPS |
| OH and H g at `rdot` and applied g of the converged runs | `data/oh_h_gfactor_*` of the report below | `scripts/make_oh_h_gfactor_figure.py` of the report below |

The "applied / bulk" ratios and the O table come from the comparison runs; that figure and its data are
in `validation_runs/i3_qfit_campaign_20261123/report_20261124/` (`plots/o1304_gfactor_out4.png`), which is
not in git. The OH and H g-factor figures, data and script of the converged runs are in the same folder.

## What does "corrected for the 3e9-m edge (collisionless reference)" mean?

### Short answer

AMPS deletes every particle that crosses the outer boundary at 3e9 m (3
million km). H atoms travel about 5e11 m before they are ionized, so every
line of sight misses the part of the H coma that lies beyond the boundary.

We estimate the missing part with a separate, much simpler model of the same
coma. It uses the same reaction rates, product energies, and AMPS gas flow,
but has no collisions after photodissociation. That model computes each
column twice: once for an unbounded coma, and once counting only atoms that
stayed inside 3e9 m, which is what AMPS can hold. The corrected curve is the
AMPS brightness multiplied by the ratio of the two.

- For H, the correction is +1–9% at the case-1 points and up to +30–73% at
  the outermost points of cases 4–6.
- OH is unchanged: it never reaches the boundary.

### Detailed answer

**What is missing, and why.** The outer boundary removes two kinds of atoms:

- atoms that would be beyond 3e9 m on the line of sight;
- atoms that would be inside, but whose parent (H2O, OH, or H2) left the
  domain before decaying, so in AMPS they are never born.

How much this matters depends on how far each species travels before it is
destroyed:

| Species | Speed | Lifetime at r_h = 1.36–1.75 au | Distance travelled | Compared with 3e9 m |
| --- | --- | --- | --- | --- |
| H | about 27 km/s | 1.6–2.8e7 s | 4–8e11 m | 150–250 times farther |
| OH | about 1.6 km/s | 1.3–2.1e5 s | about 3e8 m | well inside |

Inside the domain, the H density therefore falls almost exactly as 1/r^2.
For a 1/r^2 coma, the fraction of the column lost at impact parameter b is
1 - (2/pi) arctan(sqrt(R^2 - b^2)/b). That is 2% at b = 1e8 m, 9% at
4e8 m, and 38% at 1.7e9 m.

**The collisionless reference.** It is an independent steady-state Monte
Carlo model built from the run's own files:

- **Inputs:** case rates, nucleus radius, and `mesh.outer_radius_m` from
  `i3.in`; reaction topology and recoil energies from `i3.conf`; the AMPS H2O
  radial speed profile at the same output.
- **Parents:** water molecules leave the nucleus along the AMPS bulk flow
  and decay at sampled radii.
- **Products:** they receive the same recoil law as in AMPS (momentum
  conserved, full excess energy as translation). They fly in straight lines;
  OH -> O + H and H2 -> 2H are followed through the chain.
- **Steady-state density:** obtained by placing each H or OH at a
  log-uniformly sampled age with weight age * ln(1e9) * exp(-beta * age).
  The density is binned in 1,000 spherical shells and projected exactly onto
  each impact parameter.
- **Two columns from the same particles:**
  - N_full(b): every atom;
  - N_trunc(b): only atoms whose whole history (parent decay point, every
    intermediate decay point, and present position) stayed within 3e9 m.

  For straight-line motion this equals the population AMPS contains.

**The factor.** C(b) = N_full(b) / N_trunc(b), and corrected(b) =
AMPS(b) * C(b).

- Only the ratio enters, so the reference model's absolute normalization
  cancels.
- Because both columns share the same random particles, the noise in C is
  small: 0.14% between random seeds with 3e6 parents.
- C is shown only up to 2e9 m, two-thirds of the edge. Near the edge
  N_trunc goes to zero and C diverges.

**Size of the correction.** Median (range) of C at the H observation points,
campaign 2, latest outputs:

| Case | C for H | Model/obs before | Model/obs after |
| ---: | --- | ---: | ---: |
| 1 | 1.051 (1.014–1.094) | 0.55 | 0.60 |
| 2 | 1.046 (1.012–1.085) | 0.72 | 0.75 |
| 3 | 1.086 (1.017–1.175) | 0.94 | 1.02 (not converged) |
| 4 | 1.144 (1.036–1.296) | 1.01 | 1.16 |
| 5 | 1.193 (1.039–1.437) | 0.73 | 0.89 |
| 6 | 1.272 (1.045–1.727) | 0.91 | 1.19 |

C = 1.000 for OH in every case. Cases 4–6 have the largest corrections
because their observations reach 1.1–1.9e9 m.

**Why it can be trusted.**

- **AMPS against the truncated reference.** OH agrees within 2%. H agrees
  within 1–8%, and that excess is the collisional effect AMPS includes and
  the reference omits.
- **Analytic limit.** In the 1/r^2 limit the model reproduces the closed form
  within 0.6% (`srcHartley2/tests/test_comet_edge_correction.py`).
- **Independent implementation.** A separate implementation written for the
  campaign analysis agrees within 0.7%.

**What it is not.**

- It is not AMPS output: the raw AMPS curve is always plotted beside it.
- It does not model collisions.
- It ignores solar radiation pressure. The effect is about 1% at
  b <= 5e8 m and a few percent at the outermost points of cases 5–6.
- It assumes that the missing atoms have the same effective g-factor as the
  included atoms on each ray. That g varies by 1–5% across a case.
- It is a steady state.
- It does not fix differences between the model and the observations inside
  the domain. Case 1 is still 0.60 after correction.

**More detail and reproduction.**

- Method, I3 example, and the 2D/3D extension: `srcHartley2/EDGE_CORRECTION.md`.
- Complete description of the reference model and both implementations:
  `srcHartley2/COLLISIONLESS_REFERENCE.md`.
- Code: `srcHartley2/visualization/comet_edge_correction.py`.

Plot one case with the corrected curve:

```sh
python3 srcHartley2/visualization/plot_i3_brightness_comparison.py --no-show \
  --edge-correction --xmax 30 RUN/PT/plots/pic.H.brightness.s=0.out=K.dat --case N
```

Tabulate C(b):

```sh
python3 srcHartley2/visualization/comet_edge_correction.py \
  RUN/PT/plots/pic.H.brightness.s=0.out=K.dat --case N --csv OUT.csv
```

## Ni and Fe atoms: the model `i3_nife` in detail

Added 2026-12-01. This section describes the Ni + Fe model of case 2 as implemented and run:

- the chemistry and its rates;
- how the window g-factors were computed;
- how the Fe I photons in the Ni window and the Ni I photons in the Fe window are counted;
- the continuation of the coma beyond the 3e5-km domain;
- the average over an IUVS pixel.

How to build and run it: [README_I3_RUN.md](README_I3_RUN.md), section 11. The run record, all checks and the
file list: [nife/README.md](nife/README.md). The physics follows the Ni/Fe proposal of 2026-11-27
(`validation_runs/i3_ni_fe_proposal_20261127/PROPOSAL.md`, outside git); "proposal" below means that document.

### What the model is

`i3_nife` was requested on 2026-11-30. It follows only the Fe and Ni atoms of case 2 (2025-10-03,
r_h = 1.66 AU, ṙ = −36.2 km/s). It compares their brightness with the MAVEN/IUVS radiance profiles of
2025-10-03 07:25 in two windows: "Ni", 227.0–237.0 nm, and "Fe", 245.0–255.5 nm. It is a separate application
built from the same source; I3 itself is unchanged.

| | I3 (`input/i3.conf`, `input/i3.in`) | i3_nife (`input/i3_nife.conf`, `input/i3_nife.in`) |
|---|---|---|
| Cases | 1–6 | 2 only |
| Species | H, H2, O, OH, H2O, CO, CO2 | H2O, CO, FECO5, NICO4, FE, NI |
| Direct sources (175 K, uniform) | H2O, CO, CO2 | H2O, Fe(CO)5, Ni(CO)4 |
| Background gas | H2O, CO, CO2 | H2O only, no photochemistry |
| Chemistry | H2O/OH/H/O network | the four reactions below |
| Outer radius | 3e9 m (4e9 m in campaign `qfit_20261123`) | 3e8 m = 3e5 km (user specification) |
| Emission records | OH 308.5 nm, H Lyman-α, O I 130.4 nm | Ni I and Fe I photons in the two IUVS windows (4 records) |
| g-factor tables | at 1 AU, scaled by (1 AU/r_h)^2 | computed at 1.66 AU and usable only there |
| Initial carriers of the products | `MAXIMUM_DIRECT_SOURCE` (default) | `REACTION_ANCESTORS` (below) |

Common to both:

- H2O–H2O collisions and Gombosi rotational cooling as in I3;
- 2000 radial cells from the surface mean free path;
- 10,000-iteration sampling windows;
- the same convergence test.

With H2O as the only background gas, the coma expands at 741 m/s at 1e3–1e4 km. The I3 case-2 coma, with CO and
CO2, expands at about 600 m/s.

### Chemical reactions and rates

Four reactions. The table `nife/reference/nife_reactions.csv` gives each reaction's rate and its source. The
build records are in `input/i3_nife.conf` and the 1-AU rates in `input/i3_nife.in`. All four use the
`HELIOCENTRIC` law k(r_h) = k(1 AU) (1 AU/r_h)^2 without a solar-activity term (α = 0).

| ID | Reaction | k(1 AU) (s^-1) | k at 1.66 AU (s^-1) | Lifetime at 1.66 AU | Excess energy (eV) |
|---|---|---|---|---|---|
| `FECO5_FE_5CO` | Fe(CO)5 + hν → Fe + 5 CO | 2.941e-3 (= 1/340 s) | 1.067e-3 | 937 s | 1.05 |
| `NICO4_NI_4CO` | Ni(CO)4 + hν → Ni + 4 CO | 2.941e-3 (= 1/340 s) | 1.067e-3 | 937 s | 1.16 |
| `FE_ION` | Fe + hν → Fe⁺ + e⁻ (Fe removed) | 3.790e-6 | 1.375e-6 | 7.27e5 s (8.4 d) | — |
| `NI_ION` | Ni + hν → Ni⁺ + e⁻ (Ni removed) | 8.657e-7 | 3.142e-7 | 3.18e6 s (36.8 d) | — |

**Carbonyl photolysis.** One lumped step replaces the whole CO-stripping chain. The proposal calls this option B:
the seven intermediates of the sequential chain have no known cross sections, and the parent scale length is far
below the IUVS pixel.

- **Rate.** k(1 AU) = 1/(340 s), used for both carbonyls. It is the only measured carbonyl-parent lifetime: the Ni
  parent of 2I/Borisov, 340 (+260/−200) s (Guzik & Drahus 2021).
- **No solar-activity scaling.** The carbonyls absorb in the near UV.
- **Where the atoms are born.** The parent scale length in case 2 is about 0.74 km/s × 937 s ≈ 700 km. The atoms
  are therefore born deep inside the first IUVS pixel and inside the collision zone.

**Excess energy.** Each CO lost in the sequential chain carries ~0.3 eV (Fe) or 0.4 eV (Ni) of translation
(Waller & Hepburn 1988; Schlenker et al. 1990). The bare atom then recoils with an rms speed of 861 m/s (Fe) or
929 m/s (Ni) (proposal Table 5).

- The AMPS K-body generator (`GenerateProductVelocities`) gives the metal atom 20.4% (Fe + 5 CO) or 22.7%
  (Ni + 4 CO) of the channel energy. That is why 1.05 eV and 1.16 eV reproduce those recoils.
- Both are upper bounds.
- Collisions damp the recoil anyway: in case 2 the collision zone of the atoms reaches 3,300–5,600 km (proposal
  Table 9).

**Photoionization.** Cross sections from the Leiden database (Heays et al. 2017, with the Fe resonances of Reed et
al. 2009 and Bautista 1995, and the Verner fits at short wavelengths). They are multiplied by the FISM2 spectrum
averaged over the case-2 Earth-equivalent interval, 2025-10-13T09:37:03Z to 23:29:50Z (proposal eq. 9, Table 6).

- 64% of the Fe rate comes from Lyman-α, where the cross section has an autoionization resonance. The smooth
  Verner cross sections give a 1.7 times lower Fe rate.
- The ions are not followed (product `NONE`).

**CO** from the photolysis is followed as a species and collides, but has no chemistry (user decision).

**Masses** (`input/species.input`): Fe 55.845 and Ni 58.6934 amu. Fe(CO)5 = 195.845 and Ni(CO)4 = 170.6934 amu are
the sums of their products with CO = 28 amu, so every reaction conserves the compiled masses exactly. The chemistry
checks mass conservation of every channel at start-up (0.1% tolerance).

**Scale lengths and losses inside the domain.** Fe is ionized 4.4 times faster than Ni.

- Ionization scale length L = u τ: 6.27e5 km for Fe, 2.73e6 km for Ni. Here u ≈ 860 m/s is the mean radial speed
  of the atoms at 1.5–2.85e5 km.
- Ionized inside 3e5 km: 38% of the Fe and 10% of the Ni atoms (particle budget of the converged run).
- The rest leave the domain. This is why the continuation (below) is needed.

**Source rates.** Q(H2O) = 3.775e28 s^-1, from I3 campaign `qfit_20261123`, case 2. The carbonyl rates come from
the carbonyl-sublimation fit of Hutsemékers et al. (2026b) at 1.66 AU: Q(Fe) = 2.850e24 s^-1 and
Q(Ni) = 3.622e24 s^-1 (proposal Table 3). That fit assumed the outflow speed
v_pub = 0.85 r_h^-1/2 km/s = 659.7 m/s. To keep the measured columns, AMPS uses (proposal eq. 4):

```text
Q_AMPS = Q_pub v_AMPS / v_pub
```

Here v_AMPS is the density-weighted mean radial speed of the atoms at 1e3–1e4 km in the converged AMPS run:

| Parent → atom | v_AMPS (m/s) | v_AMPS / v_pub | Q_pub (s^-1) | Q_AMPS (s^-1) |
|---|---|---|---|---|
| Fe(CO)5 → Fe | 818.6 | 1.2407 | 2.850e24 | 3.536e24 |
| Ni(CO)4 → Ni | 834.3 | 1.2645 | 3.622e24 | 4.580e24 |

**One run, scaled afterwards.** The carbonyls and their products are trace species:

- the carbonyl rates are below 1e-4 of Q(H2O), and the product CO below 1e-3;
- metal–metal collisions are about 1e-4 as frequent as metal–H2O collisions.

They therefore do not change the H2O flow, and every metal density, column and brightness is proportional to its
parent's source rate. The documented result is one run made with Q_pub, multiplied by the two factors above in
post-processing (`compare --eq4-scale`). `input/i3_nife.in` carries Q_AMPS.

**Collision diameters.** Runs with the metal collision diameters ×0.7 and ×1.3 change v_AMPS by ±0.7% (Fe) and
±1.0% (Ni). They change the pixel radiances by ≤ 0.15% at the centre, because eq. 4 keeps the inner column
proportional to Q_AMPS/v_AMPS = Q_pub/v_pub.

**Initial carriers of the products.** I3 starts every product species with the largest carrier rate W/dt of all
direct sources. Here that is H2O, whose carrier rate is 1e4 times the carbonyls'. A photolysis then creates an Fe
carrier only with probability ~1e-4: the first test gave 3–7 Fe carriers from 80,000 photolyses. The new optional
key `simulation.daughter_carrier_initialization = REACTION_ANCESTORS` starts Fe, Ni and CO with the W/dt of
their own parents, so every photolysis makes a carrier. Without the key, I3's rule applies.

**Collisions.** Every pair is listed explicitly (`nife/reference/nife_collisions.csv`, 21 laws).

- H2O–H2O, H2O–CO and CO–CO: as in I3.
- Every pair with a metal species: a hard sphere with d_ij = (d_i + d_j)/2.
  - d(H2O) = 2.605 Å and d(CO) = 3.65 Å.
  - d(Fe(CO)5) = 6.0 Å and d(Fe) = 4.3 Å: the Lennard-Jones σ estimated by Rumminger et al. (1999).
  - Ni(CO)4 and Ni are set equal to Fe(CO)5 and Fe by analogy.
- No measured value exists for any of the four metal species. The ×0.7 and ×1.3 runs above give the
  sensitivity.

### Window g-factors: how they were computed

An IUVS window radiance counts every photon that falls in the window, from every line of the atom. The model
therefore needs, for each atom and window, the photons per second that one atom emits into that window. These are
the four "window g-factors":

| Deck record | Core model (`src/models/resonance_fluorescence`) | Photons counted | g at ṙ = −36.2 km/s (s^-1) |
|---|---|---|---|
| `NI_227` | `NI_I_227_237NM_IUVS_1P66AU` | Ni I in 227.0–237.0 nm | 3.583e-3 |
| `FE_227` | `FE_I_227_237NM_IUVS_1P66AU` | Fe I in 227.0–237.0 nm | 3.037e-4 |
| `FE_245` | `FE_I_245_2555NM_IUVS_1P66AU` | Fe I in 245.0–255.5 nm | 7.516e-3 |
| `NI_245` | `NI_I_245_2555NM_IUVS_1P66AU` | Ni I in 245.0–255.5 nm | 1.928e-5 |

They come from the multilevel fluorescence model of proposal section 5. The model is
`validation_runs/i3_ni_fe_proposal_20261127/scripts/fluorescence.py`, and the table was written by
`scripts/make_window_gfactor_tables.py` in the same directory. Both are outside git; their SHA-256 are in the
provenance file listed under "Files and checks" below. The calculation has seven steps.

1. **Atomic data.** Every NIST ASD line above 100 nm that has a transition probability: Fe I, 2,542 lines and
   435 levels; Ni I, 522 lines and 133 levels.
   - This includes the M1/E2 lines at 2–110 µm between the levels of the ground configuration. They set the
     populations of the metastable levels: Fe I a5F and a3F at 0.86–1.6 eV, Ni I 3d9 4s 3D and 1D.
   - Without them, Ni I 1D2 would hold 3.4 times too many atoms (the JWST check in step 7).
2. **Pumping.** For a line l → u with vacuum wavelength λ, Einstein coefficient A_ul and statistical weights
   g_l, g_u:

   ```text
   f_lu = (m_e c / (8 pi^2 e^2)) lambda^2 (g_u / g_l) A_ul
   P_lu = (pi e^2 / (m_e c^2)) f_lu lambda^2 Phi_lambda(lambda (1 - v/c)) (1 AU / r_h)^2
   ```

   - Φ_λ is the solar photon flux per unit wavelength at 1 AU.
   - v is the atom's heliocentric radial velocity, positive away from the Sun.
   - The atom absorbs, at its rest wavelength λ, the solar light emitted at λ(1 − v/c). This is the Swings
     effect.
3. **Statistical equilibrium** of all levels. The emission is optically thin, there are no collisions, and
   stimulated emission is negligible:

   ```text
   dn_i/dt = sum_j (A_ji + P_ji) n_j - n_i sum_j (A_ij + P_ij) = 0,      sum_i n_i = 1
   g_ul = n_u A_ul                       (photons s^-1 atom^-1 in line u -> l)
   ```

   At case 2 the equilibrium is reached within 48 s (Fe) and 25 s (Ni). That is much less than the age of the
   atoms beyond ~200 km.
4. **Solar spectrum.** Fe I and Ni I absorb inside the cores of the solar Fe and Ni Fraunhofer lines, so the
   spectrum must resolve those cores.
   - TSIS-1 HSRS alone has cores 3–8 times too shallow and up to 6 km/s off. With it, the case-5 g came out 2.4
     (Fe I) and 4.8 (Ni I) times too high.
   - The model therefore uses, from long to short wavelengths:

     | Wavelength (nm) | Source |
     |---|---|
     | 299.2–1000 | Kurucz (2005) irradiance from the Kitt Peak FTS atlas |
     | 225.6–299.2 | disk-integrated flux built from the Kohl, Parkinson & Kurucz (1978) disk-centre and limb atlas (air → vacuum, solar rotation, F = 0.567 I(μ=1) + 0.433 I(μ=0.23)) |
     | 202–225.6 | TSIS-1 HSRS |
     | below 202 | FISM2 of the case-2 Earth-equivalent interval, and WHI 2008 (< 0.06% of the absorbed photons) |

   - The Kurucz and KPK spectra are put on the TSIS-1 HSRS absolute scale in 1-nm bins.
5. **Window.** Each line contributes the fraction of its photons that falls in the window after the 1.2-nm
   (FWHM) Gaussian IUVS line spread (McClintock et al. 2015), s = 1.2 nm / 2.3548:

   ```text
   g_window(v) = sum_lines g_ul(v) [ Phi_N((b - lambda_ul) / s) - Phi_N((a - lambda_ul) / s) ]
   ```

   - [a, b] = [227.0, 237.0] or [245.0, 255.5] nm, vacuum wavelengths.
   - Φ_N is the cumulative normal distribution.
   - A line well inside the window counts fully; a line on an edge counts about half.
   - Air instead of vacuum wavelengths changes the four g by ≤ 0.8%.
   - Sharp window edges (no line spread) change three of them by ≤ 0.4% and `NI_245` by +3.1%: its Ni I
     255.41-nm line sits on the window edge.
6. **Tabulation.** g_window is tabulated for v = −60 … +60 km/s in 0.1-km/s steps (1201 points).
   - **Fixed distance.** The table is computed directly at r_h = 1.66 AU. The window g does not scale exactly as
     r_h^-2: up to 9% between 1 and 1.66 AU, and up to 40% for single lines from metastable levels. The
     forbidden decays that set the metastable populations do not depend on r_h.
   - **No other distance.** The models are therefore valid only at 1.66 AU. `Evaluate()` returns
     `HeliocentricDistanceNotTabulated` when r_h differs from 1.66 AU by more than 1e-9 (relative).
   - **Interpolation.** Linear in v; the error is < 0.1% near ṙ.
7. **Checks** (proposal section 5.3):
   - **JWST.** For [Ni I] 3.119 and 3.952 µm the model gives 1.01–1.05 times the g of Roth et al. (2026c).
   - **Optical Ni I lines.** For the nine lines of Guzik & Drahus (2021), model/published = 0.83 (geometric
     mean).
   - **Atomic data.** Kurucz line lists instead of NIST raise the MUV-band g by 6–9% (Fe I) and 7–56% (Ni I).

**Strongest lines in each window** (case 2, bulk ṙ, from `data/lines_Fe.csv` and `data/lines_Ni.csv` of the
proposal). These lines reproduce the table g above.

- **`NI_227`.** 21 Ni I lines lie inside the window; 29 contribute through the line spread.

  | Line (nm) | Lower level | Share of the window g |
  |---|---|---|
  | 232.075 | 3F4 (ground) | 36.5% |
  | 229.069 | 3F4 | 16.1% |
  | 234.626 | 3F4 | 11.7% |
  | 230.149 | 3D3 | 5.7% |
  | 231.306 | 3F3 | 4.9% |

- **`FE_227`.** 25 Fe I lines lie inside the window; 36 contribute through the line spread. All the strong
  ones go from the a5D ground term to w5D°:

  | Line (nm) | Lower level | Share of the window g |
  |---|---|---|
  | 229.888 | a5D4 | 24.0% |
  | 232.107 | a5D3 | 10.9% |
  | 229.850 | a5D3 | 10.9% |
  | 231.382 | a5D2 | 8.9% |
  | 227.673 | a5D4 | 8.6% (window edge, weight 0.91) |

- **`FE_245`.** 85 Fe I lines lie inside the window; 102 contribute through the line spread.

  | Line (nm) | Lower level | Share of the window g |
  |---|---|---|
  | 248.402 | a5D4 | 19.1% |
  | 248.889 | a5D3 | 13.7% |
  | 252.361 | a5D4 | 8.6% |
  | 252.819 | a5D3 | 7.9% |
  | 249.140 | a5D2 | 6.8% |

- **`NI_245`.** 3 Ni I lines lie inside the window; 4 contribute through the line spread.

  | Line (nm) | Lower level | Share of the window g |
  |---|---|---|
  | 247.762 | 3F4 (ground); intercombination line, A = 2.6e6 s^-1 | 64.0% |
  | 254.079 | 1D2 (metastable, 3410 cm^-1) | 30.4% |
  | 255.415 | 3F3 | 4.9% (window edge, weight 0.57) |

**How AMPS uses them.** `srcHartley2/CometBrightness.cpp` treats these records like the OH, H and O records
(section "g-factors: what AMPS evaluates"):

- each particle's g is evaluated at its own v_r = ṙ + v_particle · e_r, so the Swings effect is included particle
  by particle;
- column × g / 1e10 is added to the brightness in rayleigh;
- the applied g is written as "Effective Photon g Factor".

The atoms' velocity spread around ṙ moves them along g(v). In the converged run the column-weighted applied g
differs from the bulk value of the table by a few per cent:

| Record | Bulk g at ṙ (s^-1) | Over 0.5–0.9 R (s^-1) | Over the centre pixel (s^-1) |
|---|---|---|---|
| `NI_227` | 3.583e-3 | 3.672e-3 (+2.5%) | 3.645e-3 (+1.7%) |
| `FE_227` | 3.037e-4 | 3.025e-4 (−0.4%) | 3.028e-4 (−0.3%) |
| `FE_245` | 7.516e-3 | 7.354e-3 (−2.2%) | 7.399e-3 (−1.6%) |
| `NI_245` | 1.928e-5 | 1.996e-5 (+3.5%) | 1.976e-5 (+2.5%) |

**Optical-depth flag** (diagnostic only; the brightness is never attenuated). Each record carries the
line-centre cross section of the strongest ground-level line in its window, for a Doppler parameter
b = 1 km/s:

```text
sigma_0 = (e^2 / (4 eps_0 m_e c)) f lambda / (sqrt(pi) b),        tau_0(rho) = sigma_0 N(rho)
```

| Record | Line | f | σ_0 (m^2) |
|---|---|---|---|
| `NI_227` | Ni I 232.075 nm | 0.681 | 2.366e-16 |
| `FE_227` | Fe I 229.888 nm | 0.0245 | 8.427e-18 |
| `FE_245` | Fe I 248.402 nm | 0.543 | 2.019e-16 |
| `NI_245` | Ni I 247.762 nm | 0.00186 | 6.904e-19 |

N is the total column of the atom, not the population of the lower level, so τ_0 is an upper estimate. AMPS
flags τ_0 > 0.1 ("Tau Threshold Exceeded").

**Files and checks.**

- The source table and its provenance are in
  `src/models/resonance_fluorescence/reference/g_factors/fe_ni_i_iuvs_windows_1p66au/`. The provenance file records
  the bulk values, the edge sensitivities and the SHA-256 of the generator, the physics module and every raw input.
- `tools/generate_fe_ni_window_tables.py` compiles the table into `generated/fe_ni_window_tables.inc`.
  `make test` runs its `--check`.

### Ni I photons in the Fe window and Fe I photons in the Ni window

The IUVS radiance of a window is all emission in that window (user decision, 2026-11-30). Both atoms have lines in
both windows, so each modelled window radiance is the sum of the two atoms:

```text
B_Ni window(rho) = B[NI_227](rho) + B[FE_227](rho)        Ni I + Fe I photons in 227.0-237.0 nm
B_Fe window(rho) = B[FE_245](rho) + B[NI_245](rho)        Fe I + Ni I photons in 245.0-255.5 nm
```

- **In the AMPS output.** Each atom's brightness table holds both of its window records:
  - `pic.NI.brightness.s=5.out=K.dat` has the column sets `NI_I_227.0-237.0NM_IUVS` and `NI_I_245.0-255.5NM_IUVS`;
  - `pic.FE.brightness.s=4.out=K.dat` has `FE_I_227.0-237.0NM_IUVS` and `FE_I_245.0-255.5NM_IUVS`.
- **In post-processing.** `nife/tools/nife_postprocess.py` adds the two atoms of a window (table `WINDOWS`). Each
  atom first gets its own continuation and eq. 4 factor; the sum is then averaged over the pixel.
- **Why the other atom contributes little.** Per atom, Fe I puts 0.085 of Ni I's photon rate into the Ni window
  (3.04e-4 vs 3.58e-3 s^-1). Ni I puts 0.0026 of Fe I's rate into the Fe window (1.93e-5 vs 7.52e-3 s^-1).
  - The Fe I lines in 227–237 nm are weak ground-term lines (a5D → w5D°, A ≈ 1–3e7 s^-1).
  - The only Ni I lines in 245–255.5 nm are a weak intercombination line from the ground level (247.76 nm) and a
    line from the metastable 1D2 level (254.08 nm).
- **Contribution** in the final model (with the continuation and the eq. 4 rates):

  | Pixel | Fe I share of the Ni-window model | Ni I share of the Fe-window model |
  |---|---|---|
  | comet (centre) | 5.95% (0.0038 of 0.0640 kR) | 0.35% (0.00033 of 0.0933 kR) |
  | 1.1e5 km | 4.6% | 0.46% |
  | 2.2e5 km | 3.8% | 0.57% |
  | 4.7e5 km | 2.6% | 0.83% |

  The Fe I share falls with distance and the Ni I share rises, because Fe is ionized 4.4 times faster than Ni.
- **The window's own atom alone.** The comparison table keeps it in the column `model_pixel_named_atom_kR`, and
  each comparison panel prints the shares at the centre pixel. Counting only the own atom would lower the model
  at the centre by 5.9% (Ni window) and 0.35% (Fe window).

### Continuation beyond the 3e5-km domain

**Why.** The domain ends at R = 3e5 km (user specification), but the atoms travel much farther before they are
ionized. With L = 6.3e5 km (Fe) and 2.7e6 km (Ni), 62% of the Fe and 90% of the Ni atoms leave the domain
un-ionized. AMPS integrates each line of sight only inside R, which has two consequences:

- every line of sight misses the atoms at r > R in front of and behind the comet;
- pixels centred beyond R get no model radiance at all.

The continuation adds these atoms in post-processing (user decision 2026-11-30). The figures show both the
continued and the truncated (AMPS-only) result.

**Model.** Beyond R the atoms are far outside the collision zone (< 1e4 km), so they move on straight lines at
constant speed and are lost at the rate 1/τ. For radial motion at one speed u, the flux through a sphere obeys
d(4π r^2 n u)/dr = −4π r^2 n/τ, so:

```text
n(r) = A exp(-r/L) / r^2,        L = u tau,        r > R
```

**Parameters.** All three come from the converged run (output 6) and its deck, separately for Fe and Ni:

- **τ** = r_h^2 / k_ion(1 AU), the deck's ionization rate.
- **u** is the density-weighted mean radial bulk speed of the atom on the AMPS radial output grid over 0.5–0.95 R
  (1.5e5–2.85e5 km):

  ```text
  u = int n v_r r^2 dr / int n r^2 dr
  ```

- **A** is the mean of n(r) r^2 exp(r/L) over the grid points in 0.5–0.95 R, where the profile already follows the
  collisionless law. The relative scatter of n r^2 exp(r/L) about A measures how well it does.
- **Fit range.** It starts far outside the collision zone and stops at 0.95 R, away from the outer boundary cell.

| Atom | u (m/s) | τ (s) | L (km) | A at Q_pub (m^-1) | Scatter of A | Free slope / (−1/L) |
|---|---|---|---|---|---|---|
| Fe | 861.8 | 7.271e5 | 6.266e5 | 2.619e20 | 0.63% | 1.096 |
| Ni | 857.9 | 3.183e6 | 2.731e6 | 3.357e20 | 0.13% | 1.084 |

A is multiplied by the eq. 4 factor (Fe 1.2407, Ni 1.2645), like everything else.

The last column compares the law with the data. A free straight-line fit of ln(n r^2) against r over the same
range is 9.6% (Fe) and 8.4% (Ni) steeper than −1/L. This is expected: the atoms have a spread of speeds, the slow
ones are lost over shorter distances, and ⟨1/v⟩ ≥ 1/⟨v⟩. Using the free slope instead lowers the outermost pixels
(4.7e5 km) by up to 6.1% (Fe) and 2.0% (Ni).

**Added column and photons.** For a line of sight at impact parameter ρ:

```text
N_out(rho) = 2 int_{z0}^{inf} A exp(-sqrt(rho^2 + z^2) / L) / (rho^2 + z^2) dz
z0 = sqrt(R^2 - rho^2)  for rho < R,        z0 = 0  for rho >= R
B_out(rho) = N_out(rho) g_edge / 1e10                       (rayleigh)
B(rho)     = B_AMPS(rho) + B_out(rho)
```

- **The integral** is evaluated with the trapezoid rule on 4000 logarithmically spaced points from z0 to
  z0 + R + 40 L.
- **g_edge** is the column-weighted g that AMPS applied at 0.5–0.9 R, Swings effect included, for each of the
  four records: NI_227 3.672e-3, FE_227 3.025e-4, FE_245 7.354e-3, NI_245 1.996e-5 s^-1. The I3 edge correction
  uses the same idea.
- **Each atom** is continued with its own A and L, in both of its window records.
- **B_AMPS between impact parameters.** B_AMPS is interpolated between the 200 AMPS impact parameters as
  B / sqrt(1 − (ρ/R)^2) in log-log, and the chord factor is then restored. Near R the inside chord
  2 sqrt(R^2 − ρ^2) goes to zero with an infinite slope, and a plain log-log interpolation of B was up to 100%
  low at 0.95–1.0 R.

**Share of the continuation in the model pixel radiance:**

| Pixel centre | comet | 5.6e4 km | 1.1e5 km | 1.7e5 km | 2.2e5 km | 2.8e5 km | 3.06e5 km | ≥ 3.3e5 km |
|---|---|---|---|---|---|---|---|---|
| Ni window | 1.2% | 8.7% | 19% | 31% | 47% | 72% | 97% | 100% |
| Fe window | 0.6% | 4.9% | 12% | 22% | 38% | no IUVS point | 96% | 100% |

**Sensitivity of the pixel radiances.**

- Fit range 0.3–0.9 R: ≤ 0.15% (Ni) and ≤ 0.46% (Fe).
- Fit range 0.7–0.95 R: ≤ 0.10% and ≤ 0.37%.
- Free slope: see above.

**Not included: radiation pressure** (the model is 1-D). The test-particle test of proposal Table 11 shows how far
the spherical model holds in case 2:

| Agreement | Direction | Ni | Fe |
|---|---|---|---|
| within 10% | in every direction | to 8.7e4 km | to 1.2e5 km |
| within 10% | azimuthally averaged | to 1.2e5 km | to 1.5e5 km |
| within 30% | azimuthally averaged | to 1.5e5 km | to 2.0e5 km |

Farther out, radiation pressure cuts off the sunward side and enhances the anti-sunward side. Neither the outer
AMPS profile nor the continuation includes this.

### Averaging over an IUVS pixel

**Where 27,842 km comes from.** The IUVS figure (`~/Picture1.png`, supplied 2026-11-30, SHA-256
`1b22329a…7889878`) has two horizontal axes:

- spatial element 0–31 at the bottom;
- distance from the comet in units of 1e5 km at the top, with ticks at −2, 0, 2 and 4.

`nife/tools/digitize_iuvs_profiles.py` finds the tick marks in the image and fits a straight line to each axis:
x = a_x e + b_x over the 32 element ticks, and x = a_d d + b_d over the 4 distance ticks. One element is then
a_x/a_d × 1e5 km, and the comet sits at element (b_d − b_x)/a_x:

| Panel | km per element | Comet at element | Largest tick misfit |
|---|---|---|---|
| Ni (left) | 27,842 | 12.998 | 0.42 px |
| Fe (right) | 27,844 | 12.996 | 0.39 px |

- The post-processing uses 27,842 km for both panels; they differ by 0.007%.
- Each element's distance from the comet is (a_x e + b_x − b_d)/a_d × 1e5 km (column `distance_km` of
  `nife/reference/iuvs_case2_ni_fe_profiles_digitized.csv`).
- Rerun on 2026-12-01, the digitizer reproduced the reference table.
- This is the size of an element **along the slit**. The figure does not give its size across the slit.

**The observation operator.** The radiance of an element is the mean over the patch of sky that the element sees.
The model is spherically symmetric, B = B(ρ). For a square patch of side Δ centred at the distance d along the slit:

```text
B_pix(d) = Delta^-2 int int_square B(sqrt(x^2 + y^2)) dx dy = Delta^-2 int_0^inf B(rho) l(rho; d, Delta) d rho
```

- l(ρ) is the length of the arc of the circle of radius ρ (centred on the comet) that lies inside the square. It
  is computed from 7200 points on the circle.
- The ρ integral uses 3000 logarithmically spaced points from the nearest to the farthest point of the square.
- In the centre pixel l = 2πρ for ρ < Δ/2, so the 1/ρ peak at the comet is integrated exactly.
- **Checks.**
  - A brute-force 2-D integration agrees to 1e-4.
  - For B = 1/ρ, the centre-pixel mean is 4 ln(1 + √2)/Δ and the share inside radius r is
    2πr / (4Δ ln(1 + √2)) (test in `nife/tests/test_nife_postprocess.py`).

**Why average rather than take a point value.** Near the comet the model changes steeply across one element. The
value B(|d|) at the element centre would be:

- infinite for the comet pixel;
- 4% low for the first neighbours (0.962 Ni, 0.958 Fe);
- within 1% from the second element outward (0.989 → 0.999).

**Assumption: a square pixel** (user decision 2026-11-30): across-slit size = along-slit size. The across-slit size
depends on three things the figure does not give: the IUVS slit width, the MAVEN–comet distance, and the
observing mode (fixed slit or mirror scan, and any binning across the slit). Model pixel radiance relative to the
square, Ni / Fe:

| Across-slit size | Comet pixel | First neighbours | Second neighbours | 4th element and beyond |
|---|---|---|---|---|
| 0.25 Δ | ×1.72 / ×1.74 | ×1.06 | ×1.01 | ≤ 0.3% |
| 0.5 Δ | ×1.36 / ×1.37 | ×1.04 / ×1.05 | ×1.01 | ≤ 0.3% |
| 2 Δ | ×0.68 / ×0.67 | ×0.89 / ×0.88 | ×0.97 | ≤ 1% |

- **Comet pixel.** The comparison there depends on this assumption.
- **Wings.** From the second element outward the width hardly matters.
- **Flatter observed core.** The width alone does not explain it. For every width in the table, the model's
  neighbour/centre ratio stays at 0.17–0.38; the observed ratio is 0.50–0.60.
- **Not included.** The IUVS spatial response and any pointing drift during the exposure.

**Folding and plotting.** Negative distances are folded onto positive ones (spherical symmetry, user
specification). Both sides are compared with the same model at |d|. On log-log axes each pixel is drawn at its
area-mean distance ⟨ρ⟩: for the comet pixel that is 0.383 Δ = 10,650 km.

### Optical depth

The model is optically thin. The line-centre τ_0 of the window's own atom exceeds 0.1 out to:

- ρ = 3,064 km for Ni I 232.07 nm (τ_max = 2.2);
- ρ = 2,031 km for Fe I 248.40 nm (τ_max = 1.5).

Lines of sight inside these radii give 18% (Ni) and 12% (Fe) of the modelled comet-pixel radiance. That part is an
upper limit, because self-absorption is not modelled. `compare` reports these numbers (`optical_depth` in its JSON).

### Result in brief (2026-12-01)

Converged run `validation_runs/i3_nife_20261130/pubq_nominal` (70,000 iterations; output 6 used), scaled to the
eq. 4 rates. Pixel means in kR, model with the continuation:

| Window | Comet pixel, IUVS / model | First neighbours / comet pixel, IUVS / model | χ² per point |
|---|---|---|---|
| Ni 227.0–237.0 nm | 0.0654 / 0.0640 | 0.60 / 0.29 | 3.27 (31 pixels) |
| Fe 245.0–255.5 nm | 0.0649 / 0.0933 | 0.50 / 0.28 | 4.00 (30 pixels) |

- Both observed profiles are flatter at the centre than the model.
- Beyond 4e4 km the observed Ni is 1.5–2.4 times the model, and the observed Fe lies below it.
- The full tables, figures and limitations are in [nife/README.md](nife/README.md), section 4.

### Effect on I3

- **Shared code.** The changes are additive:
  - direct sources taken from the deck;
  - optional OH and H emission records;
  - the optional carrier initialization;
  - the four Fe/Ni g-factor models;
  - four new entries in `input/species.input`.
- **Receipt (2026-11-30).** All 28 I3 output tables of a test-mode build were byte-identical before and after
  the changes (input/i3-test.in case 1, both OH-loss variants; input/i3.in case 5). `--validate-runtime-input`
  passes for all six cases and both OH-loss variants. Details: [nife/README.md](nife/README.md), section 5.
- **Switching applications.** `./Config.pl -application=i3_nife` reconfigures the whole source tree. To go back
  to I3, reconfigure with `-application=i3` and rebuild from clean ([README_I3_RUN.md](README_I3_RUN.md),
  section 11).

## Validation boundary

The focused generator test verifies all six shifted solar indices, reaction
count and reachability, minimum mixture paths, injection count, recoil-derived
characteristic speeds, brightness records, six named case sections, and
byte-for-byte regeneration of the tracked `input/i3.in`. The generic input
test independently verifies the overlay algorithm and fail-closed selector
rules. Case 1 also has a clean C++17/MPI build from `input/i3.conf`, a runtime
load through `-i input/i3.in -case 1`, a 200,000-sample-per-parent test of the
production crossing-flux injector, and a
20,000-event-per-neutral-reaction compiled chemistry test. All eight neutral
product channels passed mass, momentum, excess-energy, and ensemble checks;
all nine neutral-system ionization channels were recognized as sinks. The
case-1 AMR mesh built 376 blocks/3,008 dyadic cells and resolved the requested
surface width.

The pure brightness tests verify the inverse DIM1 velocity rotation, exact
shell chords, nucleus occultation, Rayleigh units, tau flagging, strict input
policy, velocity-domain policy, geometry, and exact source generation.  The
repaired 12-rank case-1 run has now produced finite, 200-ray H and OH Tecplot
tables at its first completed 10,000-iteration sampling boundary.  The
companion `visualization/plot_i3_brightness_comparison.py` overlays those
profiles on the reviewed numerical raster digitization in
`visualization/references/i3_brightness_MAVEN/`.  The digitization preserves
source-pixel anchors, hashes and limitations and can be rebuilt with
`visualization/extract_i3_brightness_maven.py`; ordinary plotting does not
read the archive. None of this evidence establishes convergence,
optically thin H validity, or agreement with the observations. Those require
later sampling windows, original quantitative uncertainties beyond what can
be resolved in the supplied raster, and review of every H tau flag.
