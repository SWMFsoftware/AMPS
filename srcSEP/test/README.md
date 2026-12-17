# srcSEP standalone component tests

## CME shock evolution regression

Legacy case `SEP--CME-shock-evolution` checks the Python fitter's rejection
of the archived 29 November 2020 CME at the spherical model's width bound.
It runs both the observation preview and packing scripts with their own
offline references before the native test.
It also runs the linked `./amps --test CME01` on the manufactured event. The
checker uses an independent trajectory oracle for the initial shock map
and fifteen 20-minute outputs, with a frozen five-hour numerical reference.
See the [case guide](cme_shock_evolution/README.md) and
[observation package](cme_shock_evolution/observed_2020_11_29/README.md).

## Turbulence-model comparison regression

Legacy case `SEP--turbulence-model-comparison` runs the B12 stationary-slab
comparison every night. The Track A four-spectrum model and Track B's
resolved and integrated legacy stores evolve the same proton shell, with
live and frozen waves, at three numerical levels. The run takes 1-2 minutes
in one process and needs no AMPS build.

`turbulence_model_comparison/regression.py` scores the run:

- reference-independent checks of the energy ledger, growth and damping,
  the sign and size of the A−B contrasts, and the conservative spectral
  mapping and power density;
- every printed value against the frozen
  [reference](turbulence_model_comparison/reference.json), within 10⁻¹⁰
  relative;
- a self-test that plants ten faults and requires each to be caught by its
  own check.

See the [case guide](turbulence_model_comparison/README.md).

## 2013-04-11 real-event tests

Legacy cases `SEP--event-2013-04-11--Parker`, `--FTE-Dmumu` and `--FTE-MFP`
transport protons along the field line through Earth for the SEP event of
11 April 2013 with each production mover. The shock, solar wind and field
come from real observations (Lario et al. 2014 shock heights, the Wind
shock, OMNI plasma, the WSO magnetogram); the comparison data are SOHO/ERNE,
ACE/EPAM and GOES-13. The nightly cases run the first hour on a coarse grid
and compare four products with DiffNum against AMPS references; the
full-event validation tier is proposed separately. See the
[case guide](event_2013_04_11/README.md).

## Stage 13 spherical SWCME3D

`make -C srcSEP test-stage13-cases SEP_EXECUTABLE=/absolute/build/amps`
checks the canonical spherical core, native `.in` selection, boundary values
and observation package integrity. `make -C srcSEP test` invokes it in the
routine sequence and executes linked adapter case `S13AD01`. `S13SC11` and
`S13SC12` cover spatial gradients and the fixed-step material map. The linked
case checks both profile identities and the actual local species states. The [Stage 13
campaign guide](../validation/STAGE13_SPHERICAL_VALIDATION.md) gives the
commands for a single observation or a full campaign.

## Stage-8 backend admission and stage-9 full application

The [support matrix](../validation/STANDALONE_BACKEND_SUPPORT.md) and
[test contract](../validation/STAGES8_9_TEST_CONTRACT.md) distinguish diagnostic
exchange/rejection from actual supported reduced-profile propagation. Run:

```sh
make -C srcSEP test-backend-admission-unit test-standalone-application-runner-unit
python3 -B srcSEP/test/run_backend_admission_tests.py --native --amps /absolute/build/amps --output-dir /fresh/backend-native
python3 -B srcSEP/test/run_standalone_application.py --build-root /absolute/build --output-dir /fresh/application400
```

The latter requires a configured proton reduced-front field-line build whose
generated source, compiler dependencies, objects/archive and standalone main
match this checkout. It copies an immutable executable and runs all three
movers for 400 complete 300-s physical steps. Physical input, finite release
distance, prescribed coefficients, source interpretation, absorbing return,
1800-s per-run deadline and 1e-10 budget criterion are the existing gate.
Missing build/input/output/MPI evidence is ERROR, never a short-run PASS.

Where MPI must be launched directly by the host, use `--prepare-only`, execute
the exact jobs in `launch-plan.json`, preserve each real launcher exit in its
`process-result.json` with matching `argv` and `cwd`, then use `--collect`.
Preparation performs no physical test. The native backend runner supports the
same distinction, using `prepared.json` and its named per-job receipt paths.
Never infer or supply a successful return code without actual execution.

Shared suites are `CORE-SEP-BACKEND-ADMISSION-001` (SBACK01–05),
`CORE-SEP-BACKEND-NATIVE-001` (SBACK06–08) and
`CORE-SEP-FULL-APPLICATION-001` (SAPP01–03). Their individual readers require
the complete catalog and preserve original FAIL/ERROR/SKIP statuses. Existing
source-suite aliases expose `backend-admission`, `backend-admission-native`,
`standalone-application-runner` and `standalone-application-native`.
The orchestrator's `standalone-application-runner` step requires all eleven
software controls individually, including preserved existing evidence and
complete malformed-plan ERROR reports. Expected child diagnostics are captured
and asserted as fixture data, so they cannot be misread as unittest verdicts.
Case identities are preserved across Python's class-only and fully qualified
method output formats.

```sh
python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build --only backend-admission --only backend-admission-native --only standalone-application-runner --only standalone-full-application --output-dir /fresh/sep-gates
```

This orchestrator command runs from the matching configured checkout. The
full application is a long step; `--quick` intentionally omits it and cannot
satisfy stage-9 full-output qualification. Existing native/material/thread
restart, core suites and four AMPS–BATS-R-US profiles remain separate required
campaign roles. No regression reference is regenerated by these procedures.

The correctness amendment adds source sanitizer gates selectable through
`make -C srcSEP test-rng-lifecycle-unit`,
`make -C srcSEP test-background-derivatives-unit`, and
`make -C srcSEP test-wave-normalization-unit`. The exact descriptor callbacks
are also linked into the native catalog under `rng-lifecycle`,
`background-derivatives`, and `wave-normalization`; their pure-kernel evidence
does not certify native particle storage or restart. `POPN01` and `POPN02`,
group `population-native`, exercise actual PIC field-line splitting and
byte-exact particle cloning. All four groups are reachable from the shared
orchestrator. Source and native execution records retain their evidence level.

Current requirements and unresolved qualification gates are maintained in
[`../validation/development_requirements.json`](../validation/development_requirements.json).
External reference locators and their limitations are in
[`../validation/reference_sources.json`](../validation/reference_sources.json).

## Build and run everything: `run_all_test.sh`

`test/run_all_test.sh` performs a clean native srcSEP build (AGENTS.md
preflight, `rm -rf -- build`, `./Config.pl
-application=test/sep_parker_spiral__field_line`, `make -j`) and then runs every
srcSEP test procedure recorded in `srcSEP3D/LOG.md`: `test/run_tests.py --all`
against the new executable (its per-test logs are cut from `test-run.log`),
`test/run_parallel_diffusion_mover_tests.py` (per-suite logs), the generic
input-reader test (`amps-input`: `make -C src/general/input test`), and the
orchestrator self-test. It replaces whatever application `build/` held before.
The script is a thin wrapper around the shared orchestrator
`tools/sep_test_orchestrator.py --app srcsep`.

Each step's complete terminal output goes to `OUTPUT_DIR/NN-step.log`
(`--stream` also shows it live), and everything printed on the terminal is
appended to the run log `OUTPUT_DIR/run_all_test.log` (or `--log FILE`).

**Summary.** After each step, a *result reader* in
`tools/sep_test_orchestrator.py` interprets the report that step's runner
already writes (JSON where available, otherwise the runner's stable text
format) and the script prints, per step and in total, how many tests ran,
passed, failed, were skipped, and errored. "Test executions" is the plain sum;
"unique tests" counts a test that several steps run (same namespace and ID)
once, with its worst status. The build and initialization previews are
counted separately as checks.

**Failed tests.** Every failed or errored test is listed with its name,
status, message, the runner (script and step) that ran it, and its test log:
the runner's own per-test log where one exists, otherwise the test's section
copied from the runner's shared log (or its captured output) into
`OUTPUT_DIR/failed-tests/<step>/<test>.log`, otherwise the step log and line
number (several native tests in one MPI process cannot be separated). The same
list is written to `OUTPUT_DIR/failed_tests.txt`; all records and counts go to
`OUTPUT_DIR/run_all_test.json`, and `--junit FILE` adds JUnit XML. A step
whose report is missing counts as one ERROR (`<step>:results-unavailable`), and
a step that exits nonzero without a failing test record adds an ERROR
(`<step>:exit-status`), so a failure can never look green. The script exits 0
only when every check passed and no test failed or errored.

`tools/test_sep_test_orchestrator.py` (step `orchestrator-selftest`) tests every
result reader, the log extraction, the step guards, and the summary.

```sh
srcSEP/test/run_all_test.sh --help        # options and a description of each step
srcSEP/test/run_all_test.sh               # build + all tests
srcSEP/test/run_all_test.sh --list        # steps and exact commands
srcSEP/test/run_all_test.sh --stream --log my-run.log   # live test output, custom run log
srcSEP/test/run_all_test.sh --skip-build --only pd-mover --junit pd.xml
```

> **Required for new tests:** when a new srcSEP test, test target, or runner
> is developed, add it as a step to the srcSEP step table in
> `tools/sep_test_orchestrator.py` in the same change, with a result reader
> for its report and the location of its per-test logs (and a fixture in
> `tools/test_sep_test_orchestrator.py` for a new report format); the runner's
> output must follow the contract in the next subsection. A test not
> reachable from `run_all_test.sh` is not part of the srcSEP regression series;
> a step without a reader can only count as a single check.

### What a new test runner must output for `run_all_test.sh`

`run_all_test.sh` does not re-implement any test: it runs each step's command
from the AMPS root, captures its stdout and stderr in the step log
`OUTPUT_DIR/NN-<step>.log`, and then a *result reader* in
`tools/sep_test_orchestrator.py` turns the runner's output into one record per
test. A new runner (or native test target) is understood only if its output
follows the contract below. Any output that does not fit is counted as ERROR,
never as PASS.

**1. One record per test, with a stable unique ID and a status.**

- *Test ID*: a stable, unique name such as `CLI07` or `PDB06`. It must not
  change between runs, because de-duplication and the failed-test list are
  keyed on it. Use only `A-Z a-z 0-9 _ . - : /`.
- *Status*: one of `PASS`, `FAIL`, `SKIP`, `ERROR`. The spellings `passed`,
  `ok`, `failed`, `failure` and `skipped` are also accepted (case does not
  matter). Any other word becomes ERROR.
  - `FAIL`: the test ran and an assertion or physics criterion was violated.
  - `ERROR`: the test could not be evaluated, for example because the program
    crashed, timed out or wrote no output.
  - `SKIP`: a declared precondition is missing, such as a data file, a tool,
    MPI or an unbuilt target.
  A missing input must never be reported as `PASS`.
- *Message*: a one-line reason. It is required for `FAIL`, `ERROR` and `SKIP`;
  for `SKIP` it should name the missing precondition. Longer messages are
  collapsed to one line of at most 300 characters.

**2. Preferred format: a JSON report at a path given on the command line.**

The runner takes an output location (`--json FILE` or `--output-dir DIR`) and
writes the report there on every run. It writes the report even when tests
fail, and it writes it after the last test so that the report is complete.
When the report path is fixed rather than given on the command line, the
reader must reject a report older than the step; `reader_coronal_cme` shows
how. The shape below is read unchanged by the existing
`reader_reduced_front(DIR)` (it reads `DIR/summary.json`; despite its name it
is format-generic), so a runner that writes it needs no new reader code:

```json
{
  "results": [
    {"scope": "", "test_id": "CLI07", "status": "PASS", "message": "",
     "log": "/abs/path/OUTPUT/logs/CLI07.log", "report": ""},
    {"scope": "", "test_id": "CLI08", "status": "FAIL",
     "message": "expected mover parker, got fte-dmumu",
     "log": "/abs/path/OUTPUT/logs/CLI08.log",
     "report": "/abs/path/OUTPUT/CLI08.json"}
  ]
}
```

- `scope` (optional) prefixes the ID as `scope/test_id`. Use it when the same
  ID is legitimately run in several configurations, such as 1 rank and
  4 ranks.
- `log` is the test's own log: its complete output and the verdict, written
  for every test and not only for failures. It may be an absolute path or a
  path relative to the AMPS root (steps run from the root); absolute paths are
  safest. It is printed in the failed-test list. When it is empty, the failed
  list falls back to the step log.
- `report` (optional) is a per-test evidence file, listed as evidence.
- A per-suite log shared by several tests is acceptable if each result also
  gives the 1-based `line` of its result line, as
  `run_parallel_diffusion_mover_tests.py` does (`reader_pd_mover`).

**3. Accepted text formats (when a JSON report is impractical).** The reader
then works on the step log, so each test's record points to its line in that
log instead of a separate test log.

- One line per test on stdout, at the start of the line:
  `[ID] PASS|FAIL|SKIP|ERROR message`, or `ID PASS|FAIL|SKIP|ERROR: message`
  (`read_bracket_text`). If the same ID is printed more than once, the worst
  status is kept.
- Several test binaries run by one make recipe: run them with `make -i` and
  use `reader_make_recipe(r"^build/(test_\w+)$")`. Each binary is then counted,
  and a binary that exits nonzero without a `FAIL`/`ERROR` line becomes an
  ERROR.
- Python `unittest` run with verbosity 2 (`read_unittest`). Each failure
  block is copied to that test's own log.
- A native AMPS registry test run as `./amps --test ID --test-json FILE`
  (`reader_native_json`).

**4. Exit status.** The runner exits nonzero when any test FAILed or ERRORed,
and exits 0 otherwise; SKIPs alone do not make the exit nonzero. If the runner
exits nonzero but its report contains no failing test, `run_all_test.sh` adds
the ERROR `<step>:exit-status`. If the report is missing, unreadable or empty,
it records the ERROR `<step>:results-unavailable`. A crashed runner can
therefore never look green, but it also cannot say which test failed.

**5. Registration.** Add a `Step(...)` to this application's step table in
`tools/sep_test_orchestrator.py`, together with any directories the runner
needs (`make_dirs`). For example:

```python
Step("my-runner",
     "one-line description shown by --help and --list",
     [["python3", "srcSEP/test/run_my_tests.py", "--output-dir", str(out / "my-runner")]],
     reader=reader_reduced_front(out / "my-runner"),   # JSON report of section 2
     runner="srcSEP/test/run_my_tests.py",
     long=False),   # True if it takes many minutes; such steps are skipped by --quick
```

Give `namespace=` only if the step re-runs tests that another step also runs,
so that they are counted once as unique tests. A new report format needs its
own reader plus a fixture test in `tools/test_sep_test_orchestrator.py` that
uses a hand-written report rather than one produced by the runner. Then check:

```sh
python3 tools/test_sep_test_orchestrator.py
srcSEP/test/run_all_test.sh --list
srcSEP/test/run_all_test.sh --skip-build --only my-runner
```

The new step's test count must equal the runner's own total. A deliberately
failing test must appear in the failed-test list with its runner and log.

## Run the complete test series

From the `srcSEP` directory, run every test advertised by the linked AMPS
application with:

```sh
test/run_tests.py --amps ../amps --all --output-dir test_output/all
```

When registry source has changed, rebuild the configured enclosing application
before discovery with the single command:

```sh
env MAKEFLAGS="-j16" test/run_tests.py --amps ../amps --all \
  --amps-source .. --make-config ../Makefile.conf --rebuild \
  --output-dir test_output/all
```

`MAKEFLAGS` affects the enclosing clean/build only. Registry callbacks still
run one isolated process at a time so process-global AMPS/SWCME state and each
test's log/report remain deterministic.

The runner discovers the complete native registry, executes every test in an
isolated process, and automatically uses the registered input/reference
workflow for CV, IV, and XM validation cases. A failed, errored, or crashed
test does not prevent later tests from running. The final output reports the
PASS/FAIL/SKIP/ERROR totals and lists every failed or errored test with its
diagnostic. Detailed JSON, JUnit, logs, plots, and per-test artifacts are saved
under `test_output/all`.

Improvements D01 and D02 and the bounded D03 native preflight are now public
C++ registry entries named `D01`, `D02`, and `D03PRE`. Consequently the command
above discovers and executes them automatically; selecting a Make suite is no
longer required to make their results visible. They are marked `extended`
because they reconfigure process-owned SWCME state, so `--routine`/native
`--all-tests` excludes them while the isolated Python `--all` includes them.
`D03PRE` verifies only the linked mover/refresh evidence hooks. The configured
serial/MPI/restart D03 campaign remains the separate external gate documented
below and must pass before a release can claim D03 completion.

Step 1 provides one catalog and result contract for standalone component tests.
The catalog lives in `component_tests.cpp`; generic deterministic selection,
metadata validation, timing, status handling, and output formatting live in
the canonical `src/models/sep_common/sep_test_registry.*`.  The production CLI
remains application-owned in `util/sep_cli.*`.

## Running tests

Use the linked executable directly or the Make wrappers:

```sh
# Dependency-light parser/registry contract test; does not need AMPS or MPI.
make test-cli-unit

# Dependency-light immutable-background and single-clock contract tests.
make test-state-unit

# Dependency-light SI flux-tube geometry and source-normalization tests.
make test-geometry-source-unit

# Dependency-light three-mover registry and CLI contract tests.
make test-mover-api-unit

# Source-scope checks for the field-line-only Step 5 boundary.
make test-field-line-scope-unit

# Step 6 shared state, coordinate, cooling, limits, and RNG kernels.
make test-transport-common-unit

# Step 7 canonical Itô Parker solver.
make test-parker-unit

# Step 8 coefficient-driven focused-transport Dmumu solver.
make test-fte-dmumu-unit

# Step 9 event-driven focused-transport mean-free-path solver.
make test-fte-mfp-unit

# Step 10 coefficient registries, validation, and SI conversions.
make test-coefficients-unit

# WP11-WP20 bounded diffusion, error controls, repaired coefficients,
# species-source normalization, named scales, and ballistic compatibility.
make test-wp11-wp20-unit

# WP21-WP30 shock/source/flux/sampling/output/configuration contracts.
make test-wp21-wp30-unit

# WP31-WP41 stiffness, population, system, statistical, robustness,
# observation, performance, and evidence-governance contracts.
make test-wp31-wp41-unit

# B05 experimental WP42-WP64 mathematical/component contracts. These
# implementations are intentionally not linked into the production archive.
make test-wp42-wp64-experimental

# Native/external WP59, WP60, WP63, and WP64 gates. Without an approved site
# command this produces a first-class SKIP record, never a synthetic PASS.
make test-wp59-wp64-native

# Print the exact 90-row production compatibility matrix from its registry.
make print-configuration-matrix

# Step 11 authoritative turbulence state, ledger, remap, and restart.
make test-turbulence-core-unit

# Step 12 deterministic worker/rank reduction and keyed RNG evidence.
make test-reproducibility-unit

# Step 13 registered background/cross-mover fixtures and JSON/JUnit evidence.
make test-acceptance-unit

# Step 14 docs, public-symbol, archive-hygiene, warning, and analyzer gates.
make test-documentation-unit

# Step 15 numerical, cross-mover/model, SWCME replay, and release-report gates.
make test-scientific-validation

# Canonical SWCME ownership plus srcSEP/build-main path equivalence.
make test-swcme-relocation-unit

# D01 strict SWCME query/preparation status, recovery policy, and counters.
make test-swcme-fail-closed-unit

# D02 canonical presets, units, layers, source/event config, and fingerprint.
make test-swcme-configuration-unit

# D03 manifest/coverage self-test. The configured native command is below.
make test-d03-runner-unit

# Canonical seven-member SEP-common archive, one-definition, consumer-link,
# srcSEP/build-main path equivalence, sibling-AMPS public-header fallback, and
# AMPS-root-only production-source include coverage (including field_line.cpp).
make test-sep-common-ownership-unit

# Dependency-light analytical component catalog. CV01 runs additionally when
# SEP_EXECUTABLE identifies the linked application.
make test-controlled-analytical

# Test 01 / CV01 strict compile gate plus linked end-to-end execution.
make test-cv01-unit SEP_EXECUTABLE=/path/to/amps

# CV02-CV05 strict source/registry gate plus linked end-to-end execution.
make test-cv02-cv05-unit SEP_EXECUTABLE=/path/to/amps

# CV06-CV12 strict source/registry gate plus optional linked execution.
make test-cv06-cv12-unit SEP_EXECUTABLE=/path/to/amps

# IV01-IV06 integrated manufactured source gate plus linked execution.
make test-iv01-iv06-unit SEP_EXECUTABLE=/path/to/amps

# XM01-XM03 cross-model/observation source gate plus linked execution.
make test-xm01-xm03-unit SEP_EXECUTABLE=/path/to/amps

# OV01-OV05 observational registry/fixed-input gate. OV01-OV02 are release
# gates; OV03-OV05 remain diagnostic. Linked execution is optional here.
make test-ov01-ov05-unit SEP_EXECUTABLE=/path/to/amps

# EV01-EV02 training/holdout pilot registration, dispatch, provenance, and
# source-history checks. These cases intentionally remain pilot-incomplete.
make test-ev01-ev02-unit

# Cross-file Stage 3 manifests, retired files, OV/EV roles, and srcSEP3D
# complete compiled-species ownership. This gate needs neither AMPS nor MPI.
make test-stage3-contracts

# Strict four-component source-tree audit and negative controls.
make test-package-hygiene-unit

# All dependency-light ASan/UBSan suites from Steps 3 and 6–13.
make test-sanitizer

# Repeat keyed campaigns and compare physics evidence after timing normalization.
make test-stochastic-repeat

# Discover the catalog without initializing the model.
make test-list

# Run one stable ID, a group, or all bounded routine tests.
make test-case CASE=DXX01
make test-group GROUP=parker
make test-turbulence
make test-stress
make test-mpi MPI_NP=4
make -j test
```

The makefile expects the linked executable at `../amps`.  If the enclosing AMPS
application writes it elsewhere, add
`SEP_EXECUTABLE=/absolute/path/to/executable`.  `CASE` and `GROUP` are required
for their respective targets, and any child failure is returned by Make.

Equivalent CLI examples are:

```sh
../amps --list-tests
../amps --test DXX01
../amps --test=DXX01 --test=TURB01
../amps --test-group parker
../amps --test-group fte-dmumu
../amps --test-group fte-mfp
../amps --test PARK07 --test FTEM08
../amps --test TURB21 --test TURB22 --test TURB23
../amps --test D01
../amps --test D02
../amps --test D03PRE
../amps --test-group swcme-background
../amps --test-group swcme-configuration
../amps --test-group native-integration
../amps --all-tests
../amps --all-tests --test-json results.json --test-junit results.xml
```

`make -j test` intentionally sequences shared-state component execution even
when Make is given `-j`, then runs the canonical
`src/models/swcme/test/run_tests.py --routine` suite. SWCME is not embedded in
srcSEP. Expensive extended tests are not part of `--all-tests`.

The dependency-light D01 gate can also be selected through the Python runner:

```sh
test/run_tests.py --suite d01-background --output-dir test_output/d01
```

This source-only gate compiles the production private adapter and the same
`SwcmeImprovementDescriptors()` factory linked into the application against
the canonical `src/models/swcme` implementation. It covers unprepared state,
boundary and sub-boundary radii, NaN/infinity, negative density, zero speed,
transactional failed preparation, strict/clamp/fallback policy semantics,
recovery counters, complete rank/epoch/location/state diagnostics, and the
unchanged fast/slow preset trajectories. It does not substitute for the D03
native MPI gate, which verifies cross-rank agreement in a configured AMPS run.

The D02 gate is selectable with:

```sh
test/run_tests.py --suite d02-configuration --output-dir test_output/d02
```

It verifies fast/slow equivalence, supported unit conversion, input-to-CLI
precedence, duplicate/unknown/unsupported fields, incompatible shock modes,
data-driven tables, deterministic normalized fingerprints, parser-free host
construction, validity intervals, and explicit rejection of an absolute source
normalization not yet implemented by srcSEP.

The three native entries can be checked directly after rebuilding the linked
application:

```sh
../amps --test D01 --test-json d01.json --test-junit d01.xml
../amps --test D02 --test-json d02.json --test-junit d02.xml
../amps --test D03PRE --test-json d03pre.json --test-junit d03pre.xml
```

`D01` and `D02` run the identical callbacks used by the corresponding focused
Make targets. `D03PRE` checks the exact three canonical movers, their
coefficient contracts, a nonempty canonical SWCME fingerprint, and two
monotonic prepared-state generations. A PASS means the linked executable is
ready to emit the evidence consumed by the outer campaign; it does not claim
that MPI decomposition or checkpoint/restart equivalence was executed.

The D03 gate uses the same runner entry point but requires an enclosing AMPS
configuration and, for execution rather than a development SKIP, a reviewed
site manifest:

```sh
# Development: missing native prerequisites are retained as a structured SKIP.
env MAKEFLAGS="-j16" test/run_tests.py \
  --suite d03-native-integration \
  --amps-source .. --make-config ../Makefile.conf \
  --output-dir test_output/d03

# Release: clean build and complete site campaign are mandatory.
env MAKEFLAGS="-j16" test/run_tests.py \
  --suite d03-native-integration \
  --amps-source .. --make-config ../Makefile.conf \
  --native-manifest test/native_integration_manifest.site.json \
  --rebuild --release --output-dir test_output/d03-release
```

`test/native_integration_manifest.example.json` is a coverage template. Copy it
to a site file, remove `"template_only": true`, and replace all `--site-input`,
`--checkpoint`, and artifact placeholders with the actual AMPS post-compile
input/restart convention. It is intentionally not runnable unchanged. The
validator requires all three movers,
serial plus two distinct MPI decompositions for each, a source state ID of at
least two, at least one completed particle dispatch per case, one exact output
group spanning each mover's decompositions, and uninterrupted/checkpoint/resume
coverage with a shared exact final-output group.

The native executable, not the Python orchestrator, supplies the physics
evidence. At shutdown it compares SWCME state identity and epoch across ranks,
reduces background diagnostics and completed mover dispatches, and prints an
explicit consensus marker. The gate additionally compares configuration
fingerprints and SHA-256 artifacts. Full logs, commands, compiler/MPI versions,
checksums, timings, case results, and equivalence groups are saved in
`native_integration_evidence.json`. See
[`../NATIVE_INTEGRATION.md`](../NATIVE_INTEGRATION.md) for the complete evidence
and claim contract.

```sh
test/run_tests.py --suite swcme-relocation \
  --output-dir test_output/swcme-relocation
```

In the normal AMPS layout it discovers `../src/models/swcme` automatically. A
detached source checkout may set `SWCME_DIR=/absolute/path/to/swcme`; this is an
explicit development override, never a fallback to a directory within srcSEP.

The Step 6–15, WP11–WP20, WP21–WP30, and WP31–WP41 focused targets do not
require the linked executable, AMPS, PIC, MPI, SWMF, or field-line host classes.
Each compiles the exact production numerical cores with C++11,
`-Wall -Wextra -Werror -pedantic`, AddressSanitizer, and
UndefinedBehaviorSanitizer. The B05 WP42–WP64 focused target uses the same
compiler discipline but compiles a deliberately experimental overlay that is
absent from `MAINLIBOBJ`; its result must not be described as production-path
coverage. LeakSanitizer alone is disabled because the managed test environment
does not expose the required `/proc` task data.

## Python runner and analytical-comparison plots

`run_tests.py` provides one Python 3 entry point for native registry tests and
dependency-light Make suites. It does not contain test callbacks, movers, or
analytical physics: stable IDs/groups are discovered from the linked executable
and execution status comes from the registry JSON. Matplotlib is the only
additional runtime dependency for figures.

Native discovery, selected groups, and each `--all` case now run in unique
`native-work/<label>-<unique>/` directories below the requested evidence root.
This includes linked CV/IV/XM/OV/EV realizations and the orchestrator's PNW
group. PIC `PT/thread=*.log`, mesh caches, and incidental files belong to that
directory; concurrent campaigns do not share source-tree scratch names.
Source-only Make suites keep their existing `srcSEP` working directory.

Python-owned `--amps`, `--output-dir`, and `--case-input` paths remain relative
to the caller. Forwarded native path arguments retain their historic `srcSEP`
base and become absolute before launch; no existence-based fallback search is
performed. The reviewed flat native CV/controlled argument manifests and their
`--initial-particles` / `--source-history-csv` leaf inputs are copied byte for
byte into the owned run, then only those declared leaf references are rewritten
to the copied absolute paths. `native-execution.json` records requested and
resolved arguments, the original base, retained input paths, and SHA-256 hashes.
Unknown nested manifest schemas fail explicitly and require a reviewed adapter.
Versioned production `--input` retains its own parser's nested-path contract;
the component-test CLI currently rejects combining it with a test selection.
Bare `--list` uses a disposable temporary working directory. Campaign discovery
retains `discovery.log` and its working directory with the other evidence.

The runner isolation regression uses an actual child that writes PIC-style
scratch before both discovery and execution. It verifies that a source-tree
sentinel and the original relative manifest/CSV remain unchanged, all three
native working directories differ, and the linked portfolio launcher also
owns its discovery and execution scratch. These checks validate infrastructure,
without implying a physical model qualification:

```sh
python3 -B srcSEP/test/test_python_test_runner.py
python3 -B tools/test_sep_test_orchestrator.py
```

Run `python3 test/run_tests.py --help` for annotated, copy-and-paste examples of
every selection mode, MPI execution, report replotting, plot controls, and
forwarding model-specific arguments to the linked executable.

```sh
# Run the first numbered validation case through the linked application.
python3 test/run_tests.py --amps /path/to/amps --validation-case CV01 \
  --output-dir /evidence/srcsep/CV01

# Repeat --validation-case to run any subset of the linked portfolio.
python3 test/run_tests.py --amps /path/to/amps \
  --validation-case CV02 --validation-case CV03 \
  --validation-case CV04 --validation-case CV05 \
  --output-dir /evidence/srcsep/CV02-CV05

# Run CV06-CV12 through the same linked executable and evidence contract.
python3 test/run_tests.py --amps /path/to/amps \
  --validation-case CV06 --validation-case CV07 \
  --validation-case CV08 --validation-case CV09 \
  --validation-case CV10 --validation-case CV11 \
  --validation-case CV12 --output-dir /evidence/srcsep/CV06-CV12

# Run the integrated cases and the Extended scalar IV06 diagnostic.
python3 test/run_tests.py --amps /path/to/amps \
  --validation-case IV01 --validation-case IV02 \
  --validation-case IV03 --validation-case IV04 \
  --validation-case IV05 --validation-case IV06 \
  --output-dir /evidence/srcsep/IV01-IV06

python3 test/run_tests.py --amps /path/to/amps \
  --validation-case XM01 --validation-case XM02 --validation-case XM03 \
  --output-dir /evidence/srcsep/XM01-XM03

# Registered observational comparisons. Their publication-owned defaults are
# immutable, so --case-input is intentionally rejected for these IDs.
python3 test/run_tests.py --amps /path/to/amps \
  --validation-case OV01 --validation-case OV02 \
  --validation-case OV03 --validation-case OV04 --validation-case OV05 \
  --output-dir /evidence/srcsep/OV01-OV05

# Calibration/held-out ensemble pilots. These emit campaign evidence but do
# not acquire release-gate status when they pass.
python3 test/run_tests.py --amps /path/to/amps \
  --validation-case EV01 --validation-case EV02 \
  --output-dir /evidence/srcsep/EV01-EV02

# List all native registry IDs without initializing AMPS.
python3 test/run_tests.py --amps /path/to/amps --list

# Select arbitrary IDs and/or groups. Repeat either selector as needed.
python3 test/run_tests.py --amps /path/to/amps \
  --test PARK01 --test FTED08 --group fte-mfp \
  --output-dir /evidence/srcsep/selected

# Bounded routine registry versus every discoverable routine/extended case.
python3 test/run_tests.py --amps /path/to/amps --routine \
  --output-dir /evidence/srcsep/routine
python3 test/run_tests.py --amps /path/to/amps --all \
  --output-dir /evidence/srcsep/all

# Rebuild the configured binary before discovering the native catalog.
env MAKEFLAGS="-j16" python3 test/run_tests.py --amps /path/to/amps --all \
  --amps-source /path/to/AMPS --make-config /path/to/AMPS/Makefile.conf \
  --rebuild --output-dir /evidence/srcsep/all-rebuilt

# Dependency-light focused suites are repeatable and use the Make build rules.
python3 test/run_tests.py --suite parker --suite fte-dmumu \
  --output-dir /evidence/srcsep/focused
python3 test/run_tests.py --suite controlled-analytical \
  --output-dir /evidence/srcsep/controlled

# Plot a previously archived component-test report without rerunning tests.
python3 test/run_tests.py --from-json /evidence/results.json \
  --output-dir /evidence/srcsep/replot --formats png,eps
```

`--validation-case ID` selects a registered end-to-end case from
`validation/case_registry.json`; `--validation-all` runs the complete currently
implemented portfolio. Both use `--amps PATH` (or `SEP_EXECUTABLE`) and refuse
to run if the linked binary is missing, rejects `--list-tests`, or does not
advertise the selected case. `--case-input PATH` can override one CV/IV case,
but is rejected for XM02/XM03 because those tests have one registered
publication-derived input each. To use sanitizers, build the linked application with the desired
sanitizer flags and pass that executable; the runner never compiles a substitute
driver. These cases retain richer native/model/reference artifacts while using
the same aggregate report and plotting contract as other runner modes.
See [../validation/cases/README.md](../validation/cases/README.md) for the
required structure and the CV01-CV12, IV01-IV06, and XM01-XM03 subdirectory READMEs for their equations,
inputs, gates, outputs, and failure interpretation.

For CV01 the Python runner executes six commands of the form `amps --test CV01
--test-input <generated-native-args> --test-output-dir <isolated-directory>`.
Each command also requests native JSON and JUnit and must return a registry
`PASS` plus a nonempty model CSV before the independent reference runs. The
generated native argument file is an internal, one-token-per-line protocol;
`resolved_input.json` remains the authoritative unit-bearing configuration.
CV02-CV12 use the same protocol once per case. Their C++ callback writes raw
model evidence only; Python then runs an independent analytical or finite-
volume reference and generates both case-specific and common PNG/EPS overlays.
The advanced cases additionally retain modal leakage, event/front statistics,
censored arrival histories, spectral fits, per-bin wave state, and energy ledgers.

### Application runner and build ownership

`srcSEP/test/run_tests.py` is the field-line application runner. Installing the
3-D application's identically named script here produces the reported
`No rule to make target 'test/stage1'` or, with `--rebuild`,
`No rule to make target 'clean-standalone'`. Those targets are intentionally
absent from srcSEP. Restore this application's runner; do not add no-op targets
or use `--no-build` to bypass the error in a mismatched harness.

The supported native command is:

```sh
test/run_tests.py --amps ../amps --all --output-dir test_output/all
```

Without `--rebuild`, it launches `../amps --list-tests` and then one native
process per discovered ID; it does not invoke `make`. With an explicit
`--rebuild`, it validates the enclosing AMPS root and `Makefile.conf`, calls
`make -C <AMPS-root> clean`, and invokes this application's `strict-production`
target with absolute `AMPS_ROOT`/`AMPS_CONFIG`. That target enters the enclosing
`make amps` build and audits the shared model archive before registry discovery.
Use this only when the configured AMPS checkout builds srcSEP; an executable
built for srcSEP3D is not interchangeable with the field-line application.

Source-only work uses `--suite python-runner`, `--suite cli` or the documented
focused Make targets. It has no monolithic `test/stage1` executable. The
subprocess regression in `test_python_test_runner.py` runs the public native
CLI with a literal protocol fixture and checks both build ownership and report
retention. This is an orchestration test, not evidence of native AMPS physics.

`--routine` forwards the native `--all-tests` policy and therefore excludes
extended cases. `--all` first calls `--list-tests`, accepts only identifier
tokens containing a digit (so the printed `ID | ...` heading can never become
a selection), and runs every discovered ID in a separate process. This includes
the extended `D01`, `D02`, and `D03PRE` registry entries. Ordinary
component tests use an explicit command of the form `amps --test PARK01
--test-json ... --test-junit ...`. Registered CV/IV/XM IDs instead use one
isolated `validation/run_case.py --case ID` command so their reviewed input,
native argument manifest, and independent reference are honored. That case
runner prints the exact nested `amps --test ID --test-input ...` command before
starting the linked application.

Isolation means an assertion failure, nonzero exit, timeout, abort, or
segmentation fault produces a `FAIL`/`ERROR` record for only that ID. If the
child could not write JSON, the Python runner creates an explicit synthetic
`ERROR` record, prints it immediately, and proceeds with the next test. At the
end it merges all per-test records into top-level JSON/JUnit and prints
`Overall test summary: TOTAL=... PASS=... FAIL=... SKIP=... ERROR=...`.
After the counts, `Failed tests (N)` and `Error tests (N)` list the affected
IDs and their diagnostics in stable ID order. Both headings are always shown;
a clean category contains `none`. This actionable block is deliberately
printed after the results-directory and plotting messages, so it remains at
the bottom of even a long terminal transcript.
The process exit remains 0 when all non-skipped tests pass, 1 when at least one
test fails, and 2 when at least one test errors. Consequently `--all` always
continues; `--keep-going` controls only repeated source-suite targets.
`--mpi-np N` and `--mpiexec PATH` launch ordinary native selections under MPI;
registered validation cases remain serial. Arguments after a literal `--` are
passed unchanged to direct AMPS invocations. `--timeout` applies per command.

The output directory contains `test-run.log`, `run_manifest.json`,
`srcsep-tests.json`/`srcsep-tests.xml`, `analytical_plot_manifest.json`, and a
`plots/` directory. Isolated `--all` runs additionally retain each native or
validation report beneath `individual/<ID>/`; their run manifest records the
ordered command list rather than a single monolithic command. The manifest
also hashes both the aggregate report and native executable. JSON is
authoritative; images are review aids.

### B04 build and orchestration result records

Every `--suite` selection now creates an outer result even when no C++ test
executable is produced. Its stable ID is `SUITE-<NORMALIZED-SELECTION>` and its
record contains `status`, monotonic elapsed seconds, UTC start/end timestamps,
the exact normalized Make command, raw return code, and a bounded diagnostic
excerpt. The complete interleaved output remains in `test-run.log`; the JSON
excerpt retains only the final 16 KiB so a compiler-error cascade cannot
exhaust runner memory.

The outer record and any child registry records copied through
`SRCSEP_REPORT_DIR` are merged before the terminal summary,
`srcsep-tests.json`, and `srcsep-tests.xml` are written. Thus a compilation
failure cannot disappear merely because the test executable never created its
own report. Reusing an output directory removes only stale focused JSON/JUnit
files before launch, preventing an earlier PASS from masking a current build
failure.

External status classification is explicit:

- return 0 is `PASS`;
- direct return 77 is an intentional `SKIP`;
- the exact output line `SRCSEP_SUITE_RESULT=SKIP` plus return 0 is also
  `SKIP`; this is the supported path through Make, which converts recipe 77
  into its own failure status;
- an ordinary nonzero Make/shell return is `FAIL`;
- launcher/permission errors, timeout, and signal termination are `ERROR`;
- without `--keep-going`, later selected suites receive explicit `SKIP`
  records naming the failed/error suite that blocked them.

Overall status is calculated only from merged records: any `ERROR` gives exit
2; otherwise any `FAIL` gives exit 1; otherwise `PASS` plus optional `SKIP`
gives exit 0. `run_manifest.json` stores that same code, and JUnit recomputes
its counts from the same records rather than trusting copied summary fields.
The Python self-test exercises a real invalid-C++ compile plus synthetic
success, timeout, missing executable, signal, skip, fail-fast blocking, and
cross-format count/identifier checks.

There are two deliberately distinct image types:

- **Solution-series comparison:** a declared artifact CSV has at least two
  finite rows and recognized coordinate (`x`, `time`, `s`, `mu`, and documented
  unit-bearing variants), numerical (`numerical`, `model`, `simulated`), and
  analytical (`analytic`, `analytical`, `exact`, `reference`) columns. The
  figure overlays those two series.
- **Metric-level comparison:** no eligible CSV exists, so reported numerical
  errors, moments, orders, probabilities, or conservation residuals are shown
  against their analytical reference/acceptance tolerance. The title labels
  this explicitly; it is not a fabricated pointwise solution.

Only controlled IDs explicitly classified in `ANALYTICAL_IDS`, or results that
declare a recognizable analytical-series CSV, are plotted by default.
`--plot all` also plots other tests with comparable finite metrics; `--plot
none` disables Matplotlib entirely. `--formats png`, `--formats eps`, or
`--formats png,eps` selects outputs. A failed test retains its figures and the
runner returns the originating status (`1` for FAIL, `2` for ERROR); plots can
never convert a failed registry result to PASS.

The focused Parker, Dmumu, MFP, and turbulence scripts normally delete all
temporary evidence. When invoked through this runner they honor the internal
`SRCSEP_REPORT_DIR` contract and copy only validated JSON/JUnit reports before
cleanup; sanitizer executables and objects are never retained. Source suites
that do not emit child reports still produce their B04 outer result in console,
JSON, and JUnit. They have no physical metrics to plot, but their build status
is part of campaign evidence. Verify orchestration and both figure paths with:

```sh
make test-python-runner-unit
```

## Focused WP21–WP30 tests

`test/run_wp21_wp30_tests.sh` compiles the production dependency-free kernels
and executes one controlled assertion per work package. Coverage includes exact
shock knots/restart partitioning, oriented multi-crossings, normalized spectra,
position-sensitive source keys, relative-normal shock-wave energy and branch
closure, conserved flux/refinement/restart, relativistic Larmor and invalid
exclusion, no-clamp bins plus physical products/uncertainty, transactional
checksum/duplicate/corruption behavior, and run-configuration
precedence/fingerprint/restart mismatch. A final source gate verifies each core
is reached from its production adapter and that sampling output contains no
shell invocation or unchecked `sprintf`.

The target is not a substitute for `test-native-amps-validation`,
`test-swmf-validation`, or `test-observational-validation`.

## Focused WP31–WP41 tests

`test/run_wp31_wp41_tests.sh` compiles the production dependency-light
contracts under C++11, strict warnings, ASan, and UBSan. It checks:

- `WP31`: a shared stiff reflection limit and automatically fitted first-order
  cascade refinement (`p=0.969891` in the delivered environment);
- `WP32`: typed correction/rejection accounting and nonfinite-state failure;
- `WP33`: exact split/merge moments plus stable lineage identifiers;
- `WP34`: refusal to promote a source double to native evidence and validation
  of the complete native-observation record;
- `WP35`: all 90 mover/source/ownership/coupling rows classified, preflighted,
  and rendered from one registry;
- `WP36`: global number/charge/energy/momentum closure and checksummed restart;
- `WP37`: versioned domain-separated seed panels and explicit mean statistics;
- `WP38`: IEEE boundary generation, reproducible counterexamples, and fault hits;
- `WP39`: analytical response-folded instrument counts and uncertainty;
- `WP40`: exact normalized-work and environment-specific timing decisions;
- `WP41`: claim/evidence validation and exactly one queue-flush owner.

WP34 native mover execution, WP36 full PIC seam activation, WP37 scheduled
ensembles, WP38 native adapter fuzzing, WP39 held-out events, and WP40 MPI/OpenMP
scaling require the enclosing application or external evidence. Their absence
is BLOCKED, never converted into a source-only PASS.

## B05 WP42–WP64 disposition and focused tests

`WP42_WP64_DISPOSITION.json` is the authoritative inventory for all 23 work
packages. The checker requires the exact ordered WP42–WP64 set, one approved
status and reason for every entry, a named implementation symbol or evidence
gate, and a concrete promotion condition. It also proves that the four
experimental extension implementations are absent from `MAINLIBOBJ`, that the
accepted supporting contracts are reached by active production code, and that
both runner selections remain exposed. Its negative control mutates a copy of
the manifest and requires the audit to reject that copy.

`test/run_wp42_wp64_tests.sh` compiles the experimental component surface with
C++11, strict warnings, ASan, and UBSan, then executes one stable WP42–WP64
check per identifier. The checks cover persistent turbulence/checkpoint
concepts, transaction and rollback semantics, geometry/measure contracts,
adaptive integration and convergence, validation/evidence records, and
performance accounting. This is deliberately an algorithm/component suite:
`sep_runtime_contracts.cpp`, `sep_physics_extensions.cpp`,
`sep_numerical_extensions.cpp`, and `sep_validation_extensions.cpp` are not
production archive members and have no production selector.

Two narrow supporting changes are production-active and are audited separately:

- canonical `sep_transport_common.h` defines `ParkerMeasure`, making the
  distribution measure explicit instead of relying on an undocumented factor;
- the event-driven MFP core records `resonantBranch` and the actual
  `preWaveMomentumKgMPerS`/`postWaveMomentumKgMPerS` at a completed scattering
  event, and `focused_transport_mfp.cpp` deposits those values only after the
  event/no-event transaction succeeds.

The native/external target covers WP59, WP60, WP63, and WP64. With no reviewed
site command, `run_wp59_wp64_native_gates.sh` emits
`SRCSEP_SUITE_RESULT=SKIP`; B04 therefore records
`SUITE-WP59-WP64-NATIVE` as `SKIP` in terminal, JSON, and JUnit output. A site
may run an approved command explicitly:

```sh
make test-wp59-wp64-native \
  SRCSEP_NATIVE_GATE='/absolute/path/to/reviewed-native-gate --options'
```

That command is responsible for retaining its native AMPS/SWMF, external-data,
or scaling evidence. A successful external gate does not by itself insert the
experimental objects into `mainlib.a`; production promotion additionally
requires a selector/call path, restart compatibility, native observations, and
an explicit reviewed update to the disposition and source manifest.

## Focused WP11--WP20 tests

`test/run_wp11_wp20_tests.sh` compiles the exact dependency-light production
kernels and executes one controlled case per work package:

- `WP11`: stationary isotropic bounded Milstein diffusion, endpoint symmetry,
  and proof that no coefficient call leaves `|mu|<=1`;
- `WP12`: tolerance validation, full-step/two-half-step error estimate,
  accepted-step accounting, and named limiter histogram;
- `WP13`: authoritative source-field perturbation and irrelevant-field
  isolation through the pure coefficient view;
- `WP14`: constant Dmumu value/derivative and invalid-value rejection;
- `WP15`: Jokipii analytic derivative versus finite differences and finite
  endpoint limits;
- `WP16`: Florinskiy branch mirror symmetry, output assignment, and bounded
  derivative behavior;
- `WP17`: adaptive recovery of `kappa=v^2/(6D0)` and explicit resonance-gap
  reject/ballistic states;
- `WP18`: proton/alpha/electron scaling, exact species-abundance closure,
  energy-per-nucleon conversion, and incomplete-definition rejection;
- `WP19`: validation of named turbulence/spectrum scales and removal of the
  sampling hard-coded field;
- `WP20`: typed ballistic lambda, event-mover compatibility, and Parker
  preflight rejection.

The runner adds source gates for production adapter delegation and uses strict
warnings plus ASan/UBSan. It does not link the PIC adapter; native AMPS, real
SWMF, and observational evidence remain separate validation gates.

## Focused Step 15 scientific-validation tests

`test/run_step15_tests.sh` runs four source-distribution cases and assembles an
auditable campaign report:

- `VAL01`: analytical Parker displacement moments and adiabatic cooling;
- `VAL02`: matched `fte-dmumu`/`fte-mfp` pitch moments, diffusion, detector
  onset, peak time, and fluence;
- `VAL03`: production Dmumu particles versus an independently coded
  conservative finite-volume pitch-angle solver;
- `VAL04`: actual `swcme::sep::Interface1D` background/source records consumed
  by immutable srcSEP snapshots and the production Parker core.

The runner also verifies that missing real SWMF and held-out spacecraft inputs
remain `INCOMPLETE`, that `--release` returns nonzero, and that manufactured
labels cannot acquire observational status. Set `STEP15_REPORT_DIR` to an
absolute directory to retain JSON, JUnit, and campaign reports; by default all
outputs are disposable. Full formats and external-manifest requirements are in
[../validation/README.md](../validation/README.md).

## Focused Step 13 acceptance tests

`test/run_step13_tests.sh` compiles the exact descriptors linked into the
production registry and verifies:

- `BG01`: standalone analytic and SWCME snapshots preserve distinct provider,
  epoch, ownership, validity, generation, and configuration identity;
- `BG02`: a mock SWMF snapshot is imported read-only and can become locally
  evolved only through an explicit handoff copy;
- `CROSS01`: `fte-dmumu` at `Dmumu=0` and `fte-mfp` at
  `lambda_parallel=+infinity` produce the same ballistic state;
- `CROSS02`: Parker `kappa`, focused-transport `Dmumu`, and event-driven
  `lambda_parallel` round-trip under their declared isotropic closure;
- `HIDDEN`: a callback cannot return PASS with a retained assertion failure;
- `REPORT`: JSON and JUnit retain every result's diagnostic evidence.

The fixtures are deterministic and small enough for routine acceptance. Large
Monte Carlo checks remain in the explicitly selected Parker/FTE stress cases.

## Focused Step 14 cleanup tests

`test/run_step14_tests.sh` verifies:

- `DOC01`: every documented focused command and structured-report option maps
  to a real Make target or parser option;
- `DOC02`: public headers, dispatch, and build inputs contain only the three
  canonical movers and no retired mutable function-pointer API;
- `DOC03`: the source handoff contains no objects, libraries, coverage data,
  generated test evidence, or nested archive;
- `WARN-FULL-SOURCE`: the root-only sampling writer uses structured control
  flow rather than a jump across initialized C++ objects, and field-line list
  sizes use a `size_t`-compatible output format;
- `WARN01`: every dependency-light Step 13/14 translation unit compiles with
  C++11, `-Wall -Wextra -Wpedantic -Werror`;
- `STATIC01`: GCC's `-fanalyzer` checks the new infrastructure when supported;
- `SAN01`: the exact Step 13 production callbacks pass ASan and UBSan.

The full native `SAN01`/MPI acceptance command is `make test` in an enclosing
AMPS checkout. A source archive cannot emulate generated PIC types or MPI rank
execution and reports that boundary explicitly.

## Focused Step 6 common-transport tests

`test/run_step6_tests.sh` verifies:

- `CORE01`: relativistic SI speed/momentum round trips and rejection of
  luminal input;
- `CORE02`: a physical arc-length advance does not leak host coordinate units;
- `CORE03`: absorbing and reflecting boundary policies are explicit;
- `CORE04`: focusing length is exactly `-1/(d ln|B|/ds)`, including the uniform
  field limit;
- `CORE05`: exact plasma-frame adiabatic momentum evolution;
- `CORE06`: named timestep limits, limiter diagnostics, and explicit underflow;
- `CORE07`: keyed stochastic streams reproduce independently of particle order;
- `CORE-SOURCE`: all three production shells use common loading, advancement,
  commit, and field-line attachment code.

## Focused Step 7 Parker tests

`test/run_step7_tests.sh` verifies:

- `PARK01`: zero-diffusion convection;
- `PARK02`: Gaussian displacement mean and variance `2*kappa*dt` over 120,000
  deterministically keyed samples;
- `PARK03`: the Itô variable-diffusion drift has the `+d(kappa)/ds` sign;
- `PARK04`: the manufactured adiabatic momentum solution;
- `PARK05`: explicit absorbing boundary crossing;
- `PARK06`: refinement convergence for a variable-kappa manufactured drift;
- `PARK07`: absorbing first-passage probability and mean exit time for
  drift-free Brownian transport on a finite interval;
- `PARK-SOURCE`: the public registry selects the canonical provider-driven
  implementation and its source contains no hidden/global random draw.

## Focused Step 8 coefficient-driven FTE tests

`test/run_step8_tests.sh` verifies:

- `FTED01`: constant-`Dmumu` Itô ensemble moments;
- `FTED02`: inclusion and sign of `dDmumu/dmu` drift;
- `FTED03`: the shared magnetic-focusing convention;
- `FTED04`: combined focusing, velocity gradient, streaming, and cooling;
- `FTED05`: regular `mu=0` behavior and arbitrary reflective overshoot;
- `FTED06`: QLT normalization/units plus matching coefficient and turbulence
  identity for wave deposition;
- `FTED07`: refinement convergence of the symmetric split;
- `FTED08`: decay of a Legendre `P2` eigenmode according to
  `<P2>(t)=(a/5) exp(-6 D0 t)`;
- `FTED-SOURCE`: canonical dispatch, coefficient-provider isolation, explicit
  randomness, and deferred wave coupling.

These stable IDs are emitted by the focused test binary. They complement the
linked standalone CLI catalog because they are designed to run from a
source-only handoff; native adapter and coupled-execution evidence remains a
separate gate.

## Focused Step 9 event-driven FTE tests

`test/run_step9_tests.sh` verifies:

- `FTEM01`: exponential waiting-time mean `1/nu`;
- `FTEM02`: Poisson event-count mean `nu*dt`;
- `FTEM03`: infinite-lambda ballistic transport;
- `FTEM04`: wave-frame speed conservation under Lorentz scattering;
- `FTEM05`: magnetic-focusing refinement;
- `FTEM06`: exact adiabatic cooling between events;
- `FTEM07`: combined focus/cooling/streaming event-split refinement;
- `FTEM08`: finite-time persistent-flight mean-square displacement and its
  long-time `kappa_parallel=v*lambda_parallel/3` diffusion limit;
- `FTEM-SOURCE`: canonical dispatch and removal of the legacy MFP object from
  the production archive.

## Focused Step 10 coefficient tests

`test/run_step10_tests.sh` verifies:

- `COEF01`: canonical registry names, SI units, and parameter schemas;
- `COEF02`: invalid parameter/source combinations and conversion cycles;
- `COEF03`: lambda/kappa and isotropic-Dmumu conversion round trips;
- `COEF04`: analytic/imported source identity with identical SI conversion;
- `COEF05`: structured invalid-domain and ownership status;
- `COEF06`: parsed constant Dmumu reaches the same pure provider value;
- `COEF-SOURCE`: all three canonical movers and CLI use the shared registry.

## Focused Step 11 turbulence tests

`test/run_step11_tests.sh` executes registered `TURB02`–`TURB23` plus
`TURBOWN01`: source ownership,
particle-wave closure, units/volume, initialization, integrated/spectral
projection, constant/variable-speed advection, boundary policies, reflection,
cascade/dissipation, growth, resonance/coefficient closure, shock injection,
operator order, positivity limiting, conservative remap, restart,
reproducibility, mover/source separation, and standalone/coupled driver
equivalence. `TURB21` compares nonuniform advection with an exact translated
sine profile at two resolutions; `TURB22` compares every time level of a
linear-in-time wave-energy source with its quadratic integral. `TURB22`
isolates the source-application operator: calculating the source from a
particle distribution remains covered by the native
`growth_rate_validation_test.cpp` path, which requires the full AMPS/PIC/MPI
environment. The focused runner also validates each Step 11 CLI family and
source contract. `TURB23` converts kinetic-energy changes from controlled
outward/minus-branch and inward/plus-branch wave-frame scattering events into
opposite signed wave increments and checks total particle-plus-wave energy and
ledger closure without invoking an external turbulence data source.

## Analytical refinement evidence

`PARK06`, `FTED07`, `FTEM05`, `FTEM07`, and `TURB21` call the common
`EstimateRefinementOrder` helper. Given positive errors `e_c`, `e_f` and
resolutions `h_c>h_f`, it records
`p=log(e_c/e_f)/log(h_c/h_f)` plus both input ratios. Invalid, zero-error, or
reversed-resolution inputs fail instead of producing a manufactured order.
The Step 1 `REFINE` fixture independently checks an exact second-order example
and the invalid-input paths.

## Separate validation gates

Use `make test-controlled-analytical` for dependency-light equation-level
tests. Native AMPS, real SWMF, and held-out spacecraft evidence are separate:

```sh
make test-native-amps-validation SEP_EXECUTABLE=/path/to/amps
make test-swmf-validation SWMF_MANIFEST=/evidence/swmf-replay.json
make test-observational-validation \
  OBSERVATIONAL_MANIFESTS="/evidence/event-1.json /evidence/event-2.json"
```

The latter two commands reopen and hash every manifest input. The
observational command also requires complete onset, anisotropy, spectra,
fluence, decay, and multi-spacecraft-longitude coverage. Missing arguments are
errors, not `SKIP`, and no gate inherits PASS from another evidence class.

## Focused Step 12 reproducibility tests

`test/run_step12_tests.sh` executes:

- `PAR01`: worker-local accumulation followed by a single canonical writer;
- `PAR02`: identical evidence across worker/scheduler layouts;
- `PAR03`: identical evidence across synthetic MPI partitions;
- `PAR04`: mover RNG independence from a diagnostic purpose stream;
- `PAR05`: stable evidence hashes and resettable atomic integer counters.

The source gate confirms that rank/thread IDs are absent from physical keys and
that MPI policy is gather followed by the same canonical reduction.

## Focused Step 3 geometry and source tests

`test/run_step3_tests.sh` builds the production
`util/sep_flux_tube_geometry_core.cpp` with C++11, strict warnings,
AddressSanitizer, and UndefinedBehaviorSanitizer. It requires neither AMPS nor
MPI and verifies:

- `GEOA01`: magnetic-flux conservation, `A|B| = constant`;
- `GEOA02`: fourth-order convergence of segment-volume integration;
- `SRC01`: swept-volume dimensions and numerical value;
- `SRC02`: equal injected physical weight for provider-equivalent shock states;
- `SRC03`: spectral normalization and the MeV-to-joule API boundary.

The PIC-facing adapter is exercised by the native regression gate because its
vertex and segment types are supplied by the enclosing AMPS checkout. See
[../FLUX_TUBE_GEOMETRY.md](../FLUX_TUBE_GEOMETRY.md).

## Focused Step 4 production-mover tests

`test/run_step4_tests.sh` compiles the exact production registry and CLI parser
with C++11 and strict warnings. It verifies:

- `MOVCLI01`: canonical `parker`, `fte-dmumu`, and `fte-mfp` parsing and a
  three-entry help/discovery surface;
- `MOVCLI02`: hard rejection of every retired transition alias;
- `MOVCLI03`: coefficient/state capability reporting and capability-based
  main-loop policy;
- `MOVCLI04`: rejection of ambiguous, direct-wave, legacy, and 3-D movers.

The linked native gate remains responsible for passing a real particle through
each PIC adapter mapping. See
[../PRODUCTION_MOVER_API.md](../PRODUCTION_MOVER_API.md).

## Focused Step 5 field-line-scope tests

`test/run_step5_tests.sh` verifies the source and build boundary without PIC or
MPI:

- `SCOPE01`: transferred Parker3D, 2019 He, Kartavykh, Borovikov, drift, Boris,
  and spatial-neighborhood sampling symbols and object files are absent from
  production sources;
- `SCOPE02`: production mover sources cannot write a Cartesian particle
  position, call a Boris pusher, apply cross-field diffusion, or attach to an
  AMR-node particle list; the adapter enforces segment attachment;
- `SCOPE03`: Cartesian field-line embedding, vector magnetic-field access,
  SI flux-tube geometry, and field-line observer sampling remain present.

The script then runs all `MOVCLI` tests, ensuring the removal leaves exactly the
three canonical public movers. Native srcSEP and receiving-application builds
remain required on a complete AMPS checkout. See
[../STEP5_CHANGE_MANIFEST.md](../STEP5_CHANGE_MANIFEST.md).

## Focused Step 2 state and clock tests

`test/run_step2_tests.sh` builds the exact production
`util/sep_background_snapshot.cpp` implementation in a disposable directory
with C++11, `-Wall -Wextra -Werror`, and pthread support. It verifies:

- `BKG01`: required metadata, validity domains, read-only SWMF ownership, and
  compile-time snapshot non-assignability;
- `BKG02`: one snapshot per particle read phase, mover acquisition, stale-time
  rejection, and no publication while particles are active;
- `BKG03`: cross-provider overwrite rejection and an explicit, provenance-bearing
  SWMF-to-local handoff with a new field-line generation;
- `BKG04`: concurrent scheduler threads acquire the identical const generation;
- `BKG05`: deterministic configuration fingerprints change when background
  configuration changes;
- `CLK01`: production code contains no standalone elapsed-time/launch clock and
  reads `PIC::SimulationTime::Get()` only through the runtime clock adapter.

These checks need neither AMPS nor MPI. The linked native executable is still
required to prove the snapshot boundary around the real `PIC::TimeStep()` in a
standalone and SWMF-coupled run. See
[../BACKGROUND_STATE.md](../BACKGROUND_STATE.md) for the full runtime contract.

## Stage 1–2 integration-boundary gates

`make test-stage1-stage2-contracts` runs
`test/check_stage1_stage2_contracts.py` without AMPS or MPI. The audit checks
properties that equation-level tests cannot infer from numerical output:

- `main_lib.cpp` contains exactly one live turbulence `Advance` call and
  standalone `main.cpp` contains none; the call must belong to common
  `amps_time_step()`, and four negative controls reject duplicate, missing or
  foreign owners;
- `main.cpp` does not include the retired application-local coefficient
  registry after `sep.h` has loaded the canonical `sep_common` registry;
- the legacy unconditional initializer is not executable and local wave
  initialization names only the two sources owned from startup;
- analytic density and SWCME preparation are guarded by the configured
  provider;
- `FTE01`, `PARKER01`, and `PARKER02` acquire `BeginParticleRead` before their
  first production mover call; and
- the CV01–CV12 and IV01–IV06 detached compiles include the canonical
  repository root.

`make test-controlled-analytical` runs this audit before its numerical suites.
`make test-cv01-unit` then strictly compiles the native CV01 model in a
disposable directory. If `SEP_EXECUTABLE` is set to a linked application, the
same target also runs the complete linked comparison; otherwise that portion
is explicitly `SKIP`.

## Stage 3 release, validation, and species gates

`make test-stage3-contracts` runs `test/check_stage3_contracts.py`. This is a
source-structure test for invariants that cannot be inferred from a successful
numerical trajectory. It requires all four `SOURCE_MANIFEST.json` files, proves
that `srcSEP/mover.cpp` is absent and retired, checks the unified runner/Make
and native OV/EV registration, verifies each evidence role and fixed-input
policy, and follows the `srcSEP3D` species index from configuration through
observer selection and injection.

The case-specific targets provide complementary executable evidence:

- `test-ov01-ov05-unit` compiles the production validation callback, verifies
  immutable publication inputs/references and registry metadata, and runs the
  linked cases when `SEP_EXECUTABLE` is available;
- `test-ev01-ev02-unit` verifies production dispatch, the nine-event CCMC
  source/observation provenance, strictly increasing source histories,
  plotting attribution, and campaign-runner syntax; and
- `test-package-hygiene-unit` executes the four-component allowlist audit plus
  positive and negative self-tests.

Evidence labels remain binding. `OV01`/`OV02` are release gates,
`OV03`–`OV05` are diagnostic only, and `EV01`/`EV02` are incomplete pilots.
A source-only linked-case `SKIP` is not converted into a release pass.

## Registered tests

| ID | Group | Class | Initialization | What is asserted | State/artifacts |
|---|---|---|---|---|---|
| `CV01` | `controlled-analytical` | routine | linked srcSEP/AMPS registry | A localized 10 MeV proton packet follows exact ballistic characteristics for four pitch angles, two boundary policies, and three timesteps; packet moments, crossing times, momentum, and active/escaped weight close against an independent solver. | Linked executable hash; case-registry input; seed 10101; native JSON/JUnit and raw model/reference CSV; aggregate JSON/JUnit; PNG/EPS overlay, residual, and four-panel evidence. |
| `CV02` | `controlled-analytical` | routine | linked srcSEP/AMPS registry | Constant spatial diffusion matches Gaussian moments, exact bin probabilities, and fitted kappa across 10 seeds, three particle counts, and three timesteps. | Seed 20202; raw ensemble moments/profiles; exact-bin reference; negative-control ratio; JSON/JUnit, hashes, PNG/EPS. |
| `CV03` | `controlled-analytical` | routine | linked srcSEP/AMPS registry | Sinusoidal diffusion preserves uniform equilibrium and matches an independent conservative finite-volume transient with analytic/numerical derivative paths. | Seed 30303; four seeds; reversed-drift control; refinement/closure metrics; JSON/JUnit, hashes, PNG/EPS. |
| `CV04` | `controlled-analytical` | routine | linked srcSEP/AMPS registry | Constant-divergence and spherical-wind adiabatic momentum changes match exact proton/alpha relativistic characteristics and designed order. | Seed 40404; three energies/species and timesteps; momentum/energy histories; JSON/JUnit, hashes, PNG/EPS. |
| `CV05` | `controlled-analytical` | routine | linked srcSEP/AMPS registry | Zero-scattering magnetic focusing matches exact position/pitch characteristics for both gradient signs while preserving bounds, momentum, angular moments, and invariant. | Seed 50505; endpoint/near-endpoint pitch angles; three timesteps; JSON/JUnit, hashes, PNG/EPS. |
| `CV06` | `controlled-analytical` | extended | linked srcSEP/AMPS registry | Production pitch diffusion evolves Legendre modes 1–6 with the exact eigenvalue decay and bounded leakage. | Seed 60606; three seeds/timesteps; raw modal matrix and boundary counts; JSON/JUnit, hashes, PNG/EPS. |
| `CV07` | `controlled-analytical` | extended | linked srcSEP/AMPS registry | Persistent random flights reproduce telegraph fronts, causal support, MSD, events, and late diffusion. | Seed 70707; three rates, four regimes, ten seeds; profiles/moments; JSON/JUnit, hashes, PNG/EPS. |
| `CV08` | `controlled-analytical` | extended | linked srcSEP/AMPS registry | Absorbing Parker trajectories match the inverse-Gaussian first-passage CDF and overshoot refinement. | Seed 80808; two drifts, three timesteps, ten seeds; censored histories and negative control. |
| `CV09` | `controlled-analytical` | extended | linked srcSEP/AMPS registry | Controlled shock cycles reproduce planar DSA indices and acceleration times for r=2,3,4. | Seed 90909; 50k particles/ratio; spectrum, timing, accounting, diffusion-length evidence. |
| `CV10` | `controlled-analytical` | routine | linked srcSEP/AMPS registry | Both spectral wave branches advect conservatively across fixed, expanding-area, and remapped grids. | Three resolutions; per-bin profiles, invariant/non-negativity/order metrics; PNG/EPS. |
| `CV11` | `controlled-analytical` | routine | linked srcSEP/AMPS registry | One-hot wave energy matches constant and time-dependent exponential growth/damping histories. | Three timesteps; active/inactive bins, cancellation, positivity, second-order rate integration. |
| `CV12` | `controlled-analytical` | routine | linked srcSEP/AMPS registry | Coupled wave-frame scattering closes total energy while uncoupled controls remain fixed and suppressed deposition fails. | Three counts/timesteps; branch exchange and per-step ledger residuals; PNG/EPS. |
| `IV01` | `integrated-manufactured` | routine | linked srcSEP/AMPS registry | Parker-spiral focusing and flight time agree with independent characteristics and are invariant to vertex order. | Two wind speeds; ballistic/weak scattering; three timesteps; per-particle CSV and PNG/EPS. |
| `IV02` | `integrated-manufactured` | routine | linked srcSEP/AMPS registry | Coupled scattering/focusing converges from isotropic and beam states to the zero-flux exponential PDF. | Three focusing ratios; 40-bin PDFs; normalization and first-moment metrics. |
| `IV03` | `integrated-manufactured` | routine | linked srcSEP/AMPS registry | The full smooth manufactured residual converges at second order without loss of positivity. | Exact/operator residual rows at three levels; L2/order evidence. |
| `IV04` | `integrated-manufactured` | routine | linked srcSEP/AMPS registry | Uniform physical state survives conservative remap on translated-shape grids at roundoff. | Four node motions, three resolutions, node/segment/integral/ledger diagnostics. |
| `IV05` | `integrated-manufactured` | routine | linked srcSEP/AMPS registry | Moving and stationary shock frames give the same crossings, momentum, and DSA spectrum. | Two shock speeds, three timesteps, 5k histories, exact-node flag. |
| `IV06` | `integrated-manufactured` | extended | linked srcSEP/AMPS registry | Prescribed scalar growth, pitch scattering, and reservoir bookkeeping retain their software regression. | Frozen/one-way/two-way timelines and scalar ledgers labeled with their diagnostic scope. |
| `XM01` | `cross-model` | extended | linked srcSEP/AMPS registry | Production focused-transport samples agree with an independent conservative PDE solver across isolated and combined operators. | Two sampling refinements; full `(s,mu)` probability, intensity, anisotropy, momentum, JSON/JUnit, and PNG/EPS. |
| `XM02` | `cross-model` | extended | linked srcSEP/AMPS registry | A controlled production-core first-passage ensemble uses the reported 0.05/0.3/1.0 au MFPs and compares unit-peak profiles with Zhao et al. Figure 7. | Fixed publication input, native model CSV, digitized reference/provenance, metrics, and PNG/EPS; no external CSV. |
| `XM03` | `cross-model` | extended | linked srcSEP/AMPS registry | Event-informed one-field-line Parker transport is compared with ACE/EPAM, GOES-13/EPEAD, and SOHO/ERNE Earth spectra in Liu et al. Figure 12. | Fixed paper-derived input/source trace, 80 vector-extracted observations, one global amplitude, metrics, and individual 4/12/36 h publication PNG/EPS figures with in-panel legends; no external CSV. |
| `BG01` | `background` | routine | none | Standalone analytic and SWCME snapshots preserve provider, epoch, ownership, validity, generation, and distinct configuration identity. | Stack-owned immutable snapshots; no external provider or artifact. |
| `BG02` | `background` | routine | none | A mock SWMF import is read-only and becomes locally evolved only through an explicit handoff copy. | Resets the snapshot store before/after; no external SWMF process. |
| `CROSS01` | `cross-mover` | routine | none | `fte-dmumu` and `fte-mfp` agree in the matched ballistic limit. | Keyed seed 1301; stack-owned state; no artifact. |
| `CROSS02` | `cross-mover` | routine | none | Parker `kappa`, FTE `Dmumu`, and event-driven `lambda` round-trip under the declared isotropic closure. | Pure SI conversion; no RNG or artifact. |
| `D01` | `swcme-background` | extended | none | The production SWCME adapter rejects invalid/unprepared state, preserves transactional preparation, and exposes only explicit, counted clamp/fallback recovery. | Deterministic, no RNG; restores fast/strict state; identical callback used by `test-swcme-fail-closed-unit`. |
| `D02` | `swcme-configuration` | extended | none | The canonical resolver enforces presets, units, layer precedence, provenance, validity, supported source modes, and order-independent fingerprints. | Deterministic, no RNG; restores fast/strict state; identical callback used by `test-swcme-configuration-unit`. |
| `D03PRE` | `native-integration` | extended | none | The linked catalog contains the three field-line movers with the expected coefficient contracts, and SWCME refresh exposes a monotonic state ID/epoch plus fingerprint. | Preflight only; full D03 requires `--suite d03-native-integration` with reviewed site inputs. |
| `DXX01` | `diffusion` | routine | field-line model | `GetDxx` agrees with the constant-coefficient analytical result and the existing million-panel independent quadrature at relative tolerance `1e-5`. | Temporarily replaces and restores the pitch-angle diffusion function pointer; no artifact. |
| `FTE01` | `transport` | routine | field-line model | The focused-transport mover follows the expected field-line displacement while preserving velocity in a static-plasma fixture, using the existing `1e-2`/`1e-5` checks. | Uses fixed registry seed 1002; opens one immutable background read phase around all mover calls; then restores vertex data and diffusion pointer, deletes its particle, and clears test lists. |
| `PARKER01` | `parker` | routine | field-line model | Parker convection keeps the line coordinate stationary in the fixture and matches the analytical density-driven momentum update within `1e-5`. | Uses fixed registry seed 1001; opens one immutable background read phase around all mover calls; then restores vertex data and diffusion pointer, deletes its particle, and clears lists. |
| `PARKER02` | `parker` | extended | field-line model | Four million legacy stochastic trials produce at least one in-range displacement sample and rank 0 successfully writes the histogram.  This is an execution/output assertion, not yet a Gaussian-shape validation. | Uses fixed registry seed 1003; holds one immutable generation for the Monte Carlo loop; rank 0 writes `dxParker.dat`; particle/lists are cleaned. |
| `SCAT01` | `scattering` | extended | field-line model | Currently reports `SKIP`: the legacy return-probability diagnostic has no approved reference/tolerance and contains a singular zero-energy case. | Registry path performs no mutation. Historical TestManager may write `rmax-E=...` and `time-E=...` files. |
| `TURB01` | `turbulence` | routine | none | The production 1-AU helper equals the independently evaluated magnetic-pressure closure `delta_B^2/(2 mu_0)` within 32 machine epsilons. | Pure deterministic calculation; no RNG, model state, or artifact. |
| `PARK01`–`PARK07` | `parker` | routine except `PARK02`/`PARK07` extended | none | Controlled convection, Gaussian diffusion, Itô drift, cooling, boundary, refinement, and first-passage references. | Injected providers; fixed seeds where stochastic. |
| `FTED01`–`FTED08` | `fte-dmumu` | routine except `FTED01`/`FTED08` extended | none | Controlled Itô, focusing, cooling, reflection, QLT, refinement, and Legendre-mode references. | Injected providers; fixed seeds where stochastic. |
| `FTEM01`–`FTEM08` | `fte-mfp` | routine except `FTEM01`/`FTEM02`/`FTEM08` extended | none | Waiting-time, Poisson, ballistic, wave-frame, cooling, refinement, persistent-flight, and diffusion-limit references. | Injected providers; fixed seeds where stochastic. |
| `TURB02`–`TURB23`, `TURBOWN01` | `turbulence` | routine | none | Controlled ownership, ledger, operator, restart, translated-profile, time-dependent-growth, and particle-wave total-energy checks. | Stack-owned state; fixed seed only for `TURB23`; JSON/JUnit in disposable focused builds. |
| `VAL01` | `validation` | routine | none | Parker displacement moments and cooling match independent analytical solutions. | Fixed seed 1501001; report only when requested. |
| `VAL02` | `validation` | extended | none | Matched Dmumu/MFP ensembles agree in pitch, diffusion, onset, peak, and fluence. | Fixed seed 1502001; report only when requested. |
| `VAL03` | `validation` | extended | none | Dmumu ensemble agrees with an independent finite-volume solver. | Fixed seed 1503001; report only when requested. |
| `VAL04` | `validation` | routine | none | Actual SWCME SI background/source records drive srcSEP Parker transport. | Fixed API seed 1504001; focused C++17 registry; report only when requested. |

The list printed by native `--list-tests` is authoritative for C++ component
callbacks and also includes supported build modes, seed policy, and
state/isolation notes. End-to-end portfolio cases CV01-CV12, IV01-IV06, and XM01-XM03 are listed by
`python3 validation/run_case.py --list`; both paths are selected through the
common `test/run_tests.py` orchestration interface. Entries are sorted by ID
regardless of construction or registration order.

## WP01--WP10 focused contract gate

Run `./test/run_wp01_wp10_tests.sh` from the srcSEP directory. The disposable
C++11 strict-warning executable checks physical snapshot limits and generations,
physical background epochs, full gyrotropic coefficients, location-aware
midpoint sampling, carried nonhomogeneous optical depth, zero-probability empty
branches, and duplicate physical-key rejection. The same script reuses the
Stage 1–2 ownership audit: the common `amps_time_step()` owns exactly one
turbulence PIC-adapter call and the standalone driver owns none. Four in-memory
negative controls reject duplicate driver/library calls, a missing call and a
foreign owner. Requiring both entry points to advance waves independently would
consume the fixed physical interval twice. All three movers must still publish
self-contained coupling records without a stored particle pointer.

This is a source-only controlled gate. It does not claim a native AMPS build,
MPI decomposition, SWMF coupling, restart continuity, or observational PASS;
those remain separate targets and must run in their configured environments.

## Results, exit codes, and MPI

Each test returns one of `PASS`, `FAIL`, `SKIP`, or `ERROR`, plus a message,
duration, optional seed, metrics/tolerances, and artifact paths.  Exit status is:

- `0`: every requested result is `PASS` or `SKIP`;
- `1`: one or more scientific/test assertions are `FAIL`;
- `2`: one or more tests encounter `ERROR`.

In MPI execution every required rank calls the adapter. Status severity and
duration are reduced deterministically; the most severe rank status and maximum
duration are reported. Before reduction, root gathers each rank's complete
status/message/seed/configuration/metric/artifact evidence for JSON and JUnit.
Only rank 0 prints the registry summary. Shared output
from `PARKER02` is also root-only.  Legacy test bodies may still print detailed
per-rank diagnostics; their removal requires a later test refactor.

Selectors are case-insensitive and de-duplicated.  Unknown IDs/groups, missing
values, `--list-tests` combined with execution, or `--all-tests` combined with
explicit selectors fail before model initialization.  `--help` and
`--list-tests` are pre-initialization success paths.  A new execution selector
always exits before the production loop.

## Focused Step 1 contract tests

`test/run_step1_tests.sh` builds in a temporary directory using `-Wall -Wextra
-Werror`.  It compiles the exact production CLI source with
`SEP_CLI_PARSE_ONLY`, which excludes only the function that writes AMPS globals,
and exercises:

- `CLI01`: help/list mode selection, and acceptance of `-input FILE` as an
  exact synonym of `--input FILE`/`--input=FILE`;
- `CLI02`: both `--test` forms and exactly-once execution;
- `CLI03`: deterministic ordering, de-duplication, groups, routine/extended;
- `CLI04`: malformed/conflicting/unknown selection rejection;
- `CLI05`: result exit propagation and frozen legacy TestManager parsing;
- `CLI06`: mover precedence (`--particle-mover` > schema-6
  `application.sep.transport` > default) and deferred mover-dependent
  validation when an input file (`-input`/`--input`) is given without
  `--particle-mover`;
- `HIDDEN`: positive `assertion_failures` cannot be masked by callback PASS;
- `REPORT`: JSON/JUnit schema, outcome, metric, and artifact preservation;
- registry completeness: required metadata, callbacks, and unique IDs.

`HIDDEN01` is an intentional inner negative control: its fixture falsely marks
itself `PASS` while reporting one failed assertion. The registry must print
that inner result as `FAIL`; the outer `HIDDEN PASS` then confirms that the
contradiction was detected. The script's final summary labels this expected
internal failure explicitly and reports only unexpected outer failures in its
`FAIL` count.

The linked-host targets are still required for final evidence that early exits
precede real AMPS initialization and that test-only execution never enters the
production loop.  A source-only archive cannot substitute static scans for that
runtime evidence.

## Adding a component test

1. Write an adapter returning `SEP::Testing::Result`; never call `exit()` or
   infer PASS from printed output.
2. Add a descriptor in `ComponentTestRegistry()` with a unique stable ID,
   nonempty name/group/description, exact initialization level, supported build
   modes, runtime class, seed policy, and state-isolation contract.
3. Return metrics with comparison operators, tolerances, and units.  List every
   created artifact and make its shared writer MPI-root-only.
4. Restore production globals, function pointers, field-line data, particle
   lists, output settings, and deterministic random state with RAII where
   available.  Otherwise isolate the test and document the limitation.
5. Add focused selection/status tests, run `make test-cli-unit`, then run the
   linked individual/group target and the complete bounded `make -j test` suite.

Self-consistent Alfvén turbulence remains a production provider/evolution
subsystem, not a particle mover.  Its registry group is only a component-test
entry point and does not replace the later dedicated turbulence verification and
validation campaign.

## Initialization input and mesh gates

### Parallel-diffusion / particle-mover runner

`test/run_parallel_diffusion_mover_tests.py` runs, from any directory and
without an AMPS build, the suites that cover the shared parallel-diffusion
library binding and the schema-6 mover key `application.sep.transport`: `library` (library `make verify`,
including PD13-\*), `binding` (PDB01–PDB05), `cli` (CLI01–CLI06), and
`coefficients` (COEF01–COEF06). It parses every per-test result line, prints
per-suite and total PASS/FAIL/SKIP/ERROR/MISSING counts, and lists each failed
test with its suite and message. An expected test that reports nothing is
`MISSING`; a nonzero suite exit not explained by a test failure is recorded as
an `ERROR`; the step-1 suite's intentional `[HIDDEN01] FAIL` negative control
is ignored. Exit status is 0 only when nothing failed. With `--json FILE` (or `--log-dir DIR`) each suite's
complete output is saved to `<json name>-logs/<suite>.log` (or `DIR/<suite>.log`),
and every result in the JSON carries `log` and the 1-based `line` of its result
line, so a failed test can be located directly.

```sh
python3 srcSEP/test/run_parallel_diffusion_mover_tests.py --help   # describes every test
python3 srcSEP/test/run_parallel_diffusion_mover_tests.py          # all suites
python3 srcSEP/test/run_parallel_diffusion_mover_tests.py --suite binding --suite cli
python3 srcSEP/test/run_parallel_diffusion_mover_tests.py --verbose --json report.json
```

`make test-parallel-diffusion-binding-unit` compiles the production
`util/sep_initialization.cpp`, `adapters/parallel_diffusion_adapter.cpp`, the
canonical coefficient registry, and the shared parallel-diffusion library
without AMPS or MPI; its inputs are shared SEP schema-6 files
(`../../src/INPUT_FILE.md` section 5). `PDB01` checks that the schema-6
reader stores the `physics: parallel_diffusion` assignments as `key = value`
records (comments removed by the generic AMPS input reader) with their line
numbers without altering case-sensitive library keys, that the block is
optional, and that a retired schema number (4) and duplicate blocks are
rejected. `PDB02` checks every rejected
selection (block without provider, provider without an input file or block, focused
mover, models needing unavailable host inputs, malformed values with the deck
line number) and that nothing is installed. `PDB03` checks the registry
provider and its Parker-only compatibility. `PDB04` installs models through
the adapter and compares `kappa`/`lambda` returned through
`ActiveParallelDiffusion` with independent closed forms (`v*lambda/3`, the
rigidity/radial power law). `PDB05` checks the schema-6
`application.sep.transport` key: `parker`, `focused-diffusion`, and
`focused-scattering` map to the movers `parker`, `fte-dmumu`, and `fte-mfp`
(expected values written in the test); srcSEP mover names, unknown and empty
values, the retired `application.sep.particle_mover` key ("unknown
configuration key"), a duplicate key, and a missing key are rejected; the
value is part of the startup fingerprint. The PIC sampling wrapper is not
exercised here; it requires a native build.

`make test-initialization-unit` (`test/run_initialization_tests.sh`) compiles
the production `util/sep_initialization.cpp` and the exact native callbacks
without AMPS or MPI, with `-std=c++17` and `-I src/general/input` for the
header-only generic AMPS input reader (`amps_input.h`).  `INIT01` parses a complete schema-6 srcSEP input and checks the installed
values and fingerprint (16 hex digits, independent of SWCME assignment
order); the D4 ownership (Parker winding wind `4.0e5` m/s from
`ambient.wind_speed`, rotation `2.86533e-6` rad/s, SWCME
`source.energy_min = 1.602176634e-14 J` synthesized from `source: shock`);
`application.sep.transport` and the turbulence block (128 spectral bins,
shock efficiency 0.02, diagnostic cadence 100). Eleven negative controls must
each fail with their own diagnosis: a retired schema (`retired`); a
srcSEP3D-only block (`mesh.memory`), key (`run.campaign_seed`), provider value
(`analytic-parker`), and observer kind (`fixed-cartesian`), each `not
supported by srcSEP`; an SWCME `source.*` key in `physics: swcme` (`written in
source: shock`); a `physics: background` / `parker` record; a 3-D SWCME
geometry key; a 3-D SWCME rotation rate different from SWCME1D; the retired
`particle_mover` key (`unknown configuration key`); and an incomplete
turbulence block (missing `spectral_bins`). The SWCME1D rotation rate
written as the 3-D key must be accepted with an identical fingerprint, and
the matched-tube source controls verify that explicit seed settings stay out
of the legacy source layer. They also check alias identity, CLI confirmation
and native admission refusal. The native CLI wrapper's PCLISC01–03 cases
execute the refusal and configuration conflict through the AMPS executable.
Additional tests require that
missing fields, unknown blocks, the retired INI syntax, and an incomplete
SWCME model setting are rejected.  `INIT02` checks requested Parker point
count, configured arc length, the surface resolution identity, and the tube
cross-section identity at its reference radius. `INIT03` writes the production
finite-line Tecplot zone, verifies its unit-qualified schema and configured
point count, and removes the temporary product.

The same callbacks are appended by `ComponentTestRegistry()`.  Consequently a
rebuilt linked executable advertises both IDs through `--list-tests`, and the
normal Python `--all` procedure executes them individually.  Do not remove
them from the native registry or replace their negative controls with a source
scan; the focused gate is fast feedback, while the linked registry proves the
packaged production objects contain the feature.

## Conservative population control and native lifecycle gates

`sh test/run_conservation_resampling_tests.sh` builds the same `CRS01`–`CRS11`
callbacks used by the native registry, with strict C++11 warnings, ASan and
UBSan. Set `SRCSEP_REPORT_DIR` to retain its JSON/JUnit reports. The group is
`conservative-resampling`; these callbacks require no PIC initialization.

| ID | Independent gate |
| --- | --- |
| CRS01 | Both positive weight endpoints preserve number, charge, relativistic kinetic energy, parallel momentum, first/second pitch moments and local spatial moment. |
| CRS02 | Pivoted Householder QR matches an analytical sixth finite-difference null vector and its endpoint probabilities. |
| CRS03 | Full-rank sparse populations return explicit no-reduction; cold/identical constraints retain their actual rank. |
| CRS04 | Every phase point has its original conditional expected weight; endpoint selection obeys a fixed five-sigma frequency gate. |
| CRS05 | SI-scale negative controls reject 50% losses at approximately `1e-14 J` and `1e-19 kg m/s`, including signed-momentum cancellation. |
| CRS06 | Invalid physical/numerical inputs and an unmet zero residual budget reject without substituting another model. |
| CRS07 | Current and stress changes are reported separately; their ensemble expectations remain unchanged. |
| CRS08 | Repeated conservative deletion retains original phase points and stops at the constraint rank. |
| CRS09 | A bounded 1000-to-800 particle stress run retains original SI moments; measured duration is reported without a portable speed claim. |
| CRS10 | A predictable stop retains expected weights; a selective whole-pass rollback negative control demonstrates its bias. |
| CRS11 | Immutable source birth energy is conserved independently of current kinetic energy; an omitted-row control changes the birth measure, and missing/mixed/nonfinite histories reject. |

The weight-only algorithm follows [Gonoskov, CPC 271 (2022) 108200](https://doi.org/10.1016/j.cpc.2021.108200)
([primary preprint](https://arxiv.org/html/1607.03755v2)). Its two nonnegative
endpoints lie along a null direction of the moment matrix. Sampling them with
the derived probabilities preserves each input weight in expectation. Existing
phase points survive or receive zero weight; the algorithm creates no new
positions, velocities, gyrophases, identities, RNG histories or hazard clocks.

The fixed same-species, same-segment basis is
`[1, K_rel, p_parallel, mu, mu^2, local_fraction]`. Charge follows number for a
fixed charge state. Each residual uses its own `sum(abs(weight*quantity))` SI
scale, with no dimensionless `max(1,...)` floor. Current and pressure/stress
moments need additional independent constraints to be exact when energies
vary; preserving `mu^2` alone does not conserve the pressure tensor. Production
reports their signed changes explicitly in `C m/s` and `J`, before any sampling
volume normalization.

The production adapter retains configured spatial/parallel-velocity/normal-
velocity bins, using local segment fractions and ordered tuple keys. It does
not coarsen bins to reach a target. Sparse or rank-limited bins report
`sparse-no-reduction`. Both possible endpoints are checked against the original
whole-segment residual budget before drawing. A numerical stop retains previous
validated updates; the failed attempt changes no weights. This predictable,
bounded stopping preserves unbiasedness. A redundant final-gate inconsistency
terminates explicitly. Population randomness uses the persisted source
scheduler's separate `PopulationControl` channel and physical line/species/
segment keys; it never consumes a retained particle's mover stream.

After a native rebuild, `POPN01`–`POPN03` (group `population-native`) exercise
actual PIC storage and the existing core controllers:

| ID | Native gate |
| --- | --- |
| POPN01 | Actual exact splits from 10 to 12 to 14 records retain the true parent's ID, cached RNG, event/hazard history and persisted split counter; children receive their own keyed future. |
| POPN02 | Ordinary `CloneParticle` retains every requested byte and destination linkage, including split serial and cached-normal continuation. |
| POPN03 | Actual conservative merging on a nonzero segment preserves relativistic energy and every survivor byte except weight/list links; a sparse pass retains the exact population without legacy fallback. |

These fixtures restore original lists, temporary lists, allocations, callback
pointers and source counters. The private population pass cache is regenerated
by the next required `BeginConservativePopulationPass`. Native execution still
requires real serial/MPI reports; these tests alone do not qualify checkpoint
I/O, decomposition invariance or a long physical campaign. Distribution/bin/
particle-count and multi-seed refinement remain required for unpreserved
observables, along with moving/imported geometry once its stable physical-line
identity contract is supplied.

### Native test campaign CLI (DEV01)

The existing parser also accepts a selector union through `--tests`: canonical
IDs, group names, explicit tags, and `id:`, `group:`, or `tag:` prefixes. Commas
or quoted whitespace separate selectors; matches are case insensitive,
deduplicated and sorted by canonical ID. `geometry` and `mover:parker` are
explicit catalog tags. The original plan's complete `all` selection is
`--tests all`, including extended cases. The existing `--all-tests` remains the
bounded routine set for compatibility. A complete catalog selection does not
supply reviewed physical inputs or constitute a successful full validation
campaign.

```sh
./amps --tests 'RNG01,RNG04,group:conservative-resampling' --test-seed 123 --test-repeat 2 --test-output /tmp/sep-cli-seeds
./amps --tests 'tag:geometry,mover:parker' --test-output /tmp/sep-selected-tests
./amps --test CLIEX01 --test-repeat 2 --test-format junit --keep-test-artifacts --test-output /tmp/sep-cli-probe
python3 srcSEP/test/run_native_cli_campaign_tests.py --amps /absolute/path/to/amps --output /tmp/sep-native-cli-proof
```

`--test-seed` is a strict unsigned 64-bit decimal value. `--test-repeat` is a
strict positive 32-bit count. Each converted stochastic callback uses a
versioned case/replicate key independent of selection order, MPI rank and
thread scheduling; `TestSeed(default,purpose)` maps its actual stream seed and
retains that mapping. With no seed/repeat request, historical stream defaults
are unchanged. The catalog records `context`, `deterministic`, or
`fixed-or-unconverted` capability plus explicit repeat support. Unsupported
seed/repeat controls produce `ERROR` without executing that callback. Reviewed
CV/IV/XM/OV/EV campaign inputs retain their declared seeds and cannot be
overridden by generic test controls.

Converted families include RNG lifecycle, conservative resampling, pure
mover/neutral resonant tests, and native population fixtures. RNG07/RNG08 and
deterministic endpoint/mover cases consume no random variates; a supplied
campaign seed is therefore inapplicable to their numerical result. All MFP
fixtures draw a persistent optical-depth clock, including ballistic cases,
and are identified as stochastic. The legacy FTE01/PARKER01/PARKER02 fixtures
map active keys to a positive odd 31-bit seed accepted by `rnd_seed`; the
actual int seed is reported. Their override is qualified only for MPI with
CUDA disabled; hybrid/device builds explicitly reject that unsupported RNG
restoration path. The declared `positive-odd31-v1` bridge avoids even
fixed/short-period states of the legacy multiplicative generator, including
the `2^30` seed whose uniforms are all `0.5`. Historical defaults remain
unchanged. The native SOURCE02 fixture has a private actual-core negative
control for this failure mode.

The default evidence root is a timestamp/process-specific directory below
`test_output`, or use `--test-output`. JSON and JUnit are always retained;
`--test-format text|json|junit` chooses the displayed summary. Legacy
initialization diagnostics may precede that summary on stdout, so use the
committed report file for machine parsing. `--test-json` and `--test-junit`
remain exact report path overrides. Output directories are checked before
model initialization. Root alone commits shared summaries; callback outputs
live under `ID/replicate-N`, with a separate `rank-N` directory for non-root
ranks. Existing reviewed one-case `--test-output-dir` remains exact when no new
campaign controls are requested.

JSON retains one stable aggregate ID with complete `invocations` records;
replicate metrics and seeds are never collapsed into the first run. JUnit
names executed cases `ID[replicate=N]`. `--fail-fast` waits for MPI outcome
reduction, stops every rank on the first `FAIL` or `ERROR`, and records compact
unexecuted ranges with their invocation count. Status exits remain 0 for
PASS/SKIP, 1 for FAIL and 2 for ERROR. Worker joins are required before fixture
execution. Native fixture scopes restore supported complete RNG/cache,
source-scheduler, campaign and background state; failed restoration blocks
dependent callbacks and reports `ERROR`.

Declared artifacts and per-rank `native-log.txt` transcripts remain available.
Harness-owned successful scratch directories are removed by default;
`--keep-test-artifacts` retains them, and failed/error scratch is retained.
This flag does not change a callback's private `tmpfile` lifecycle. The native
CLI subprocess proof checks real file retention rather than a metadata flag.

CLIEX01 (group `cli-infrastructure`, initialization `none`) is an
**infrastructure probe, not physics validation**. It performs actual keyed
uniform/normal draws and transactional per-rank artifact writes. Controlled
fault testing requires explicit `--test-input` with schema
`srcsep-cli-fault-v1` and exactly `fault_rank=N` and `fault_replicate=N`; unknown,
duplicate, malformed or out-of-range input is rejected. The exact input is
archived. The small reviewed fixture
`test/fixtures/cli_fault_rank1_rep0.txt` requests rank 1 to fail on replicate 0
of a two-rank campaign, proving non-root failures drive collective fail-fast.
Normal catalog invocation supplies no fault and passes. Native two-rank
evidence must be produced by the subprocess proof after rebuilding; parser
tests alone do not qualify MPI behavior.

The dependency-light RNG and conservative-resampling sanitizer launchers also
run fixed campaigns with seeds 123 and 456, two replicates, and reversed
execution order. They assert changes in **actual stochastic observables**, not
only reported keys. `SRCSEP_REPORT_DIR` retains all default and seeded JSON /
JUnit reports. Mover/neutral resonant families have a separate actual-draw
trace check. Statistical tolerances and physical invariants are unchanged.

Unsupported fixed/unconverted repeats produce one contract `ERROR` and a
compact range for all remaining requested invocations, including a
`UINT32_MAX` request without fail-fast. Later supported descriptors still run
when fail-fast is disabled. The parser test checks this bound and its exact
not-run count.

`run_native_cli_campaign_tests.py` writes transactional `summary.json` with
stable infrastructure IDs NCLI01–NCLI09, each command, expected/actual process
exit, individual postchecks and process-log path. An expected child failure is
an infrastructure PASS only after its provenance and collective stopping
checks pass. Launch/timeout/postcheck failures are recorded before propagation,
and blocked jobs are SKIP. The `native-cli-campaign` orchestrator step reads
these individual records. Its reader rejects a false PASS containing a failed
postcheck. Independent subprocess negative controls test both launch and exit
failures; they do not count as native model execution.

The `production-cli` native group contains PCLI01–PCLI12. It calls the same
production parser and `ApplyTurbulenceOptions`, then checks the actual coupling,
cascade/reflection, injection count, mover registry, wave representation,
coefficient provider, tolerances and diagnostic cadence. It restores every
changed production variable and requires zero prior mover-dispatch evidence
before mutation, since selecting a mover resets that counter. The tests cover
defaults, help, frozen Boolean aliases, case/value syntax, numeric boundaries,
errors, actual application, input-layer precedence, configuration warnings,
legacy TestManager control mapping, 192 applied option combinations, and parser
repetition.

PCLI09 checks warning output against the preserved advertised capability table.
All three selectable movers currently advertise streaming accumulation, so
the historical missing-capability warning branch is unreachable and remains
explicitly unexercised. That metadata is not proof of physically qualified
four-spectrum streaming; the separate production closure gate remains active.

```sh
python3 srcSEP/test/run_native_production_cli_tests.py --amps /absolute/path/to/amps --output /tmp/sep-production-cli
```

This companion runner executes both MPI ranks twice, retains individual native
PCLI results, checks fresh executable help/errors with a hostile `amps.in`, and
records source hashes for the limited input-order/coupled-ownership callsite
audit. The orchestrator step is `production-cli-compatibility`. **These software
checks do not complete the original PCLI11 production-evolution or PCLI12 full
SWMF-run gates.** Those missing gates remain explicit SKIP records. The heavy
legacy TestManager is not silently executed by a registry test. Its parser
control mapping is covered; executing that historical diagnostic remains a
separate gate. Current canonical mover names follow the documented Step14
migration, while the original misspelled cascade alias remains accepted.

An enabled legacy TestManager and component execution selector now reject as
conflicting modes. Previously, the test-only return silently bypassed that
enabled legacy request. Unmixed legacy diagnostics retain their behavior;
`--run-test-manager --no-test-manager --test PCLI01` remains valid under the
existing last-occurrence-wins rule. Parser and linked PCLI10 checks verify the
conflict without invoking the heavy diagnostic.

### Independent physical normalization and polarized wave values

`make -C srcSEP test-real-wave-normalization-unit` runs RWN01/RWN02, the
independent real-field normalization gates. RWN01 integrates full Lorentz
orbits in declared real circular fields and compares finite-time Kubo variance
and time-step refinement with the one-helicity resonant coefficient. RWN02
uses explicitly balanced independent real L/R fields and positive-wavenumber
spectrum integrals to check the Jokipii and static Florinskiy normalization
against total magnetic variance. These are deterministic prescribed-wave
experiments, not evidence that the native particle-wave adapter is fully
qualified. They are extended native cases in group `resonant-collision`; the
orchestrator source step is `real-wave-normalization`.

`make -C srcSEP test-polarized-wave-state-unit` runs the private immutable-value
tests in group `polarized-wave-state`; the orchestrator step has the same name.

| ID | Value contract |
| --- | --- |
| PWS01 | Missing directional/helicity allocation rejects; polarization must be supplied explicitly. |
| PWS02 | Declared logarithmic centers and width give geometric internal edges and outer half bins. |
| PWS03 | Exact finite-bin integrals preserve initial branch energy with signed rounding residuals. |
| PWS04 | The resonant kernel consumes the authoritative four directional/helicity arrays. |
| PWS05 | Invalid initialization leaves the previously published immutable value unchanged. |
| PWS06 | Native spectral count/grid mismatches reject before source reads or destination mutation, including counts above allocated NK. |
| PWS07 | Restore owns an exact immutable copy of all four arrays and signed ledgers; changed bins, grid, revision or ledger reject. |

These value tests do not prove production ownership across a native coupled
step. In particular, restoring evolved helicities must use the stored arrays;
an initial equal-L/R prescription is not a replacement for evolved state.

### Narrow native Maxwellian birth geometry evidence

SOURCE02, in `source-native`, exercises the existing generic PIC field-line
Maxwellian routine with an explicitly short diagnostic interval and global
time-step/statistical-weight mode. It forces the segment owner to differ from
the AMR endpoint owner on multiple ranks, checks two actual initialized births,
and verifies physical vertex coordinates, attachment, fresh extension state and
post-birth stable identities. The fixture restores geometry, owner, numerics,
full legacy RNG state and allocations. A missing fixed line, nonempty process,
or unsupported local numerical mode is an explicit SKIP.

This is **geometry/initial-owner software evidence only**. It excludes the
physical plasma-versus-lab injection frame, within-step birth-time law,
segment-crossing routing, purpose-keyed Maxwellian sampler, decomposition-
independent sampling and production source normalization. The short interval
prevents a segment crossing; it does not validate crossing behavior. The
production Maxwellian source remains unqualified while those contracts are
unresolved.

### Explicit birth windows and native four-spectrum gates

`bash srcSEP/test/run_birth_window_tests.sh` runs BIRTH01–BIRTH11 with strict warnings,
ASan and UBSan; `SRCSEP_REPORT_DIR` retains its JSON/JUnit. The `birth-window`
orchestrator step reads each stable ID, rather than counting the executable as
one test. These are time-lifecycle value tests, with seconds as the time unit;
they do not qualify an untested native source adapter or choose its physical
birth-time law.

| ID | Time contract |
| --- | --- |
| BIRTH01 | The driver supplies a finite, representable complete host-step window. |
| BIRTH02 | A late birth retains its exact positive remaining duration even when its displayed absolute epoch rounds to the step end. |
| BIRTH03 | First-movement consumption is staged; the original birth history stays unchanged until commit. |
| BIRTH04 | Unknown history, invalid phases, mismatched windows and unequal host durations reject without output mutation. |
| BIRTH05 | Immutable snapshot coverage includes the complete parent window and the birth-relative movement interval. |
| BIRTH06 | An explicit initial condition is distinct from a scheduled source birth. |
| BIRTH07 | A prescribed positive terminal remainder is completed; an accuracy-requested subdivision below the numerical floor still rejects. |
| BIRTH08 | An externally owned clock without an explicit window remains unsupported; standalone clock capability is unchanged. |
| BIRTH09 | A bound external window requires the physical departure, full nominal duration, and the audited nonadvancing PIC clock policy. |
| BIRTH10 | Complete fixed-duration steps follow nondivisible host limits without counting skipped calls as sampling exposure. |
| BIRTH11 | Timestep mutation, premature/duplicate phase transitions, invalid limits and unrepresentable endpoints reject. |

BIRTH09–11 exercise the same value/phase contract used by the SWMF wrapper;
their private exposure counter is a scheduling oracle, not qualification of the
native sampler. The original eight-rank coupled run and unchanged energy and
pitch-angle comparisons remain mandatory. Its configured timestep must not be
changed to fit coupling intervals. A skipped call contributes no physical step
or accumulated particle sample. Real evolving nondivisible backgrounds and full
PT restart continuation require their own explicit provider/restore contracts.

`make -C srcSEP test-maxwell-juttner-volume-unit` runs MJV01–03 with strict
warnings, ASan and UBSan. The same callbacks are linked into the native registry
as group `maxwell-juttner-volume`. MJV01 compares cold and relativistic energy
moments against independent quadrature and the ideal-gas pressure identity;
MJV02 checks the boosted simulation-volume number and stress-energy measure;
MJV03 checks invalid-input rejection without RNG/output mutation. Campaign-seed
controls verify that stochastic callbacks actually consume their declared seed.
These checks qualify the momentum kernel, not a complete native SWMF population.

CP03G05–07, run by `bash srcSEP/test/run_background_derivative_tests.sh`, test
the production receive-time reconstruction kernel on full Cartesian affine
fields, coplanar negative controls and a symmetric cubic convergence sequence.
Its condition-number gate bounds roundoff amplification, not spatial truncation
error on arbitrary imported data. Native packet units, epoch consistency,
initialization, transport, sampling and original reference comparisons remain
separate integration obligations.

The tiny-remainder negative control uses `nextafter(1,0)` at epoch `1e12 s`.
It preserves the positive duration without clipping or redrawing the supplied
phase. Permitting that prescribed remainder does not relax adaptive error
controls.

PNW01–PNW04, group `polarized-wave-native`, require spectral storage to be
registered **before** field-line initialization. The default integrated model
cannot exercise these native buffer contracts. Run the explicitly configured
two-rank gate, also registered as orchestrator step `polarized-wave-native`:

```sh
mpiexec -n 2 ./amps --test-group polarized-wave-native --turbulence-model wave-number-resolved --turbulence-source self-consistent-spectral --coupling off --cascade off --reflection off --test-output /tmp/sep-polarized-native
```

| ID | Native contract |
| --- | --- |
| PNW01 | Actual four-spectrum values reproduce finite-bin and branch moments, initial signed rounding ledgers, and MPI diagnostic readback. |
| PNW02 | Malformed collective initialization rejects before replacing the owner or changing host diagnostic buffers. |
| PNW03 | Staged restore retains the exact evolved four arrays and ledgers; it does not reconstruct initial equal helicities. |
| PNW04 | Invalid amplitudes, terminal magnetic field and radial endpoints reject before host writes; explicit zero amplitude remains zero. |

These are native initialization/restore contracts, not qualification of coupled
physical evolution. The orchestrator expects all four cases in this configured
step. A missing case or prerequisite SKIP becomes a step ERROR while the child
report preserves its original status and explanation; an accidentally omitted
spectral flag cannot produce a green native gate.

### Validation-only warm parallel Maxwellian study

`make -C srcSEP test-warm-parallel-study-unit` runs the Python mathematical
verification suite. The `warm-parallel-study` orchestrator step uses the actual
verbose unittest reader, preserving each test name, status and failure block.
It covers independent Landau-contour integration, signed cold-plasma limits,
the first warm MHD correction, precision/continuation refinement, extreme
neutral cancellation, serialization round trips, winding aliasing, singular
predictor rejection and mandatory equilibrium inputs.

The separate study requires explicit proton/electron densities, temperatures,
rest masses, charge magnitude, magnetic field, zero drifts, physical constants,
distribution, propagation and provenance. The small checked-in manifest is a
declared controlled verification case, not an inferred production equilibrium:

```sh
python3 srcSEP/validation/physics/warm_parallel_maxwellian.py --case srcSEP/validation/physics/controlled_ep_maxwellian_baseline.json --kdi .001 .01 .1 1 --helicities Right Left --digits 40 --verification-digits 70 --output /tmp/sep-warm-controlled.json
```

The example requests study points; it selects no accepted production domain.
The solver retains displacement current, both species' inertia/thermal
responses and the entire Landau continuation. It records convergence-based
frequency uncertainty, output rounding, raw requested points, input hash and a
content-addressed implementation archive. A serialized-frequency regression
checks the emitted values against their reported uncertainty at higher
precision. Winding uses noncommensurate grids plus an independently averaged
analytic logarithmic derivative; a manufactured 65-root negative control
detects the former doubled-grid alias.

Root isolation remains numerical, with no interval-arithmetic proof. Damping
below estimated numerical uncertainty is unresolved, not exact zero. The
Hermitian wave-energy ratio is a weak-damping diagnostic; no damping acceptance
threshold is supplied. The declared model is homogeneous, isotropic,
nonrelativistic and strictly parallel; it does not establish oblique,
inhomogeneous, nonlinear or observational validity. Study artifacts keep
`physical_production_qualified=false` and `domain_limits_selected=false`.

## Frozen accepted-proposal transaction: FCT01–FCT09

`SEP::Transport::FrozenCollisionTransaction::Prepare` is a neutral bookkeeping
component for an explicitly declared frozen-wave operator batch. It accepts
already weighted resonant-collision proposals, pins their snapshot, epoch,
geometry, background, physical cell, parent state, lifecycle token and stable
particle/event key, and calls the canonical `RC::ValidateProposal` for the
elastic orbit and branch/helicity/bin partition. It consumes no random numbers.
The enclosing driver supplies the accepted-event phase identity: this helper
does not reprove stochastic acceptance or neighbor membership in an unspecified
generator, and it does not certify the owner's opaque RNG/hazard token.
Exact encoded parent momenta must match: an approximate inverse Lorentz
transform cannot silently replace the parent's actual stored phase point.
Identity zero remains the native/source missing-identity sentinel; event zero
is the valid first accepted event.

Events reduce in stable particle/event order into canonical physical bins.
Statistical weight is applied once by the collision proposal and checked at
the transaction seam. All net magnetic bin budgets are checked before any
candidate is exposed. A negative budget or an unresolvable nonzero stored
transfer returns `UnresolvedCoefficient`; no clipping, accepted-event removal,
redraw or partial update occurs. The caller supplies a dimensionless numerical
tolerance. Each bin's stored-change roundoff must satisfy that tolerance
relative to its requested net transfer, with no SI floor or reservoir-sized
normalization. Ordinary bounded roundoff has a signed ledger and is not heat.
Total nondispersive Alfvén wave energy is twice magnetic energy. The canonical
proposal's requested invariant increment is kept separate from the actual
energy difference of the encoded before/after particle momenta. That difference
uses a stable relativistic difference-of-squares calculation without subtracting
rest-mass-dominated energies. Every event's particle rounding is signed and must
resolve its requested transfer at the same explicit tolerance. A nonzero
requested increment represented as zero, the wrong sign, or unresolved encoded
energy returns `UnresolvedCoefficient` before any wave debit. The total actual
residual uses actual encoded particle energy plus twice the actual stored
magnetic change and must also pass the explicit numerical tolerance.

The helper returns staged particle records plus an immutable wave candidate
from `Polarized::PrepareEvolutionCandidate`, which alone owns canonical wave
hashing/revision. It has no public commit operation and owns no production
state. A private test-only bundle demonstrates an atomic pointer swap after
precondition checks. Future native publication must coordinate actual PIC
particles, lists, RNG/hazard state and wave ownership in one outer transaction.
Frozen-wave batching does not recompute hazards after intermediate deposits
and is not an exact coupled CTMC or a production-qualified collision driver.

| ID | Actual focused contract |
| --- | --- |
| FCT01 | Weighted SI particle energy agrees with an independent relativistic reference; both propagation branches close against twice-magnetic wave transfer. |
| FCT02 | Ordinary storage roundoff is bounded and signed; sub-ULP debit fails unresolved with no particle or wave candidate. |
| FCT03 | A whole batch containing an over-budget event is rejected after private staging, with unchanged inputs. |
| FCT04 | Stale generation/epoch/identity, mismatched phase/weight/lifecycle, one-ULP wrong parent, and tampered orbit or branch/helicity/bin exchanges fail. |
| FCT05 | Exact chained parent states and consecutive events succeed; duplicate/missing/overflow events and reserved particle identity zero fail. |
| FCT06 | Reversed particle/event input gives identical staged values, signed reductions and canonical snapshot identity. |
| FCT07 | Missing frozen phase, stale snapshot/background contracts and invalid explicit numerical tolerances fail. |
| FCT08 | A private fixture rejects stale wave/particle publication preconditions and swaps one complete immutable bundle. |
| FCT09 | Actual encoded particle energy and signed roundoff are checked; an RC-valid roundoff-scale wire with resolvable wave debit but zero encoded particle transfer fails unresolved. |

```sh
make -C srcSEP test-frozen-collision-transaction-unit
python3 -B srcSEP/test/run_tests.py --suite frozen-collision-transaction --output-dir /tmp/sep-fct-source --plot none
python3 -B srcSEP/test/run_tests.py --amps ./amps --group frozen-collision-transaction --output-dir /tmp/sep-fct-native --plot none
python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build --only frozen-collision-transaction --output-dir /tmp/sep-fct-orchestrator
```

The source command compiles the same native-selectable deterministic callbacks
with C++11 strict warnings, ASan and UBSan in `/tmp`. Native commands require an
executable rebuilt with this factory. The dedicated orchestrator reader retains
individual FCT PASS/FAIL/ERROR/SKIP records; a source PASS makes no PIC-commit claim.
The focused source runner records hashes of all source-owned translation units,
local headers and its own script before compilation and after compilation and
execution. A changed input discards the entire run with nonzero status.

## Native source birth lifecycle: BIRTHN01–BIRTHN06

The `birth-window-native` group retains its six stable required IDs. BIRTHN01,
BIRTHN02 and BIRTHN03 exercise the actual Parker, Dmumu and MFP adapters;
BIRTHN04 retains invalid-window/history/Cartesian atomic rejection and the
strictly positive late interval at epoch `1e12`; BIRTHN05 retains generic
clone, actual MPI exchange and exact split history checks. BIRTHN06 tests the
real completed-state checkpoint boundary. These are lifecycle/operator
regressions, not a qualification of a new source sampler or a different time
integration method.

Use `run_birth_operator_stage_tests.py --amps /absolute/amps --mpi-ranks 2
--output /absolute/new-directory`. Each operator experiment is a fresh process
initialized with the same physical AMPS timestep `D=0.01 s`; no callback writes
`GlobalTimeStep`. For BIRTHN01–03 the runner executes independent `direct`,
`full`, and `actual` roles. All three consume the exact same frozen departure
realization R0: geometry/owner metadata, provider and coefficient identities,
all consumed vertex/segment bytes, and initial particle/RNG/hazard/identity
bytes must match. The actual role freezes the full parent window and creates
a phase-0.75 birth with the unchanged exact remaining duration `h=0.0025 s`.
The direct control calls the existing native diagnostic dispatcher for `h`,
without a physical source window, counter increment or sampling. Its complete
particle image must match the actual pending-birth operator, excluding only
the original birth-record/list-link exclusions. The independent full-`D`
control must differ. Missing controls, changed inputs, native SKIP, contradictory
exit/status/metrics, or unequal byte images fail the gate.

This comparison grades the maintained departure-snapshot/operator-split
method. It does not claim that a fresh physical simulation starting at the
birth epoch uses the same fields. The diagnostic owns the actual declared
nonzero radial wind, and after readers join it publishes the same complete
material map `M_D` through `PrepareGeometryStep`/`CommitGeometryStep` in every
role. Existing vertices, including both endpoints, move; inner extension
traces along the pushed magnetic field, new segments start empty, and normal
outer retirement applies. The initial curved Parker field is pushed using
`B=F B0/J` and number density using `n=n0/J`; full radial strain, independent
Cauchy-field/continuity checks, owner epoch/generation, and exact
`PB::X == GetCartesian(S)` are checked. The Cartesian assertion runs once on
the frozen operator chart and again on the completed material chart. Thermal
and wave evolution are outside this controlled fixture. At epoch `1e12`, the
map captures the explicit physical `D`, retaining the positive birth remainder
separately; rounded endpoint subtraction never supplies either duration.

BIRTHN06 uses the existing explicit reduced-material checkpoint protocol2
startup and its unchanged initialized timestep. It injects genuine source
records, completes their actual mover, absorbing-boundary, source-ledger and
material-geometry transactions, and requires a nonempty surviving source
cohort. A positive completed save establishes ordinary prerequisites. Fault
injection then changes only the pending-first-move bit of those actual birth
records: source identity, birth energy and cohort bytes remain unchanged.
The save must reject for the original unconsumed-movement reason and preserve
both the full particle image and an existing destination. Active-window save
and load retain their separate rejection/nonmutation checks. No source history
or material-checkpoint capability is fabricated.

`--repeat-count N` runs complete independent role groups in fresh processes,
preserving the registry's existing campaign/ID/replicate seed schedule. The
native descriptor retains repeat capability with `repeat:process-isolated`;
a raw in-process repeat request returns an explicit ERROR directing callers to
the runner. Per-role requests/logs/reports and binary images remain under the
owned output, together with detailed `summary.json`, standard
`srcsep-tests.json` and JUnit output. Every requested role and repetition must
pass; no required ID is dropped or converted to SKIP.

## Local numerical MFLAMPA comparison: verified feasibility and required contracts

The local `SWMF_data/SP/MFLAMPA/data` files are archived numerical regression
inputs and outputs. They are distinct from the digitized MFLAMPA publication
curves used by XM02/XM03 and from measured detector observations. A source/build
audit found a clean local MFLAMPA checkout at official commit
`38e9defc9c525bd3d49669bc2e7d8014987de488`; an isolated standalone build from
that commit and pinned local `share`/`util` sources compiled and linked in
`/tmp/srcsep-mflampa-audit-kbou2cbd`. The exact named upstream `test_mflampa`
regression subsequently passed on two MPI ranks with its unchanged parameter
file, full grid/defaults, and all available input states through 600 s. The
actual solver exited zero in 9.79 s; 33 selected output files/blocks passed
75 setup/header/shape/name/time checks, and the upstream
`DiffNum -BLESS=NO -t -r=1e-6 -a=1e-6` comparison exited zero with an empty diff.
The initial wall-time bound was 120 s; no physics or source reductions were
made. Protected source/binary/input/reference hashes remained unchanged.
This is upstream software-regression evidence, with no AMPS cross-model score,
observational validation or adopted polarized-gap qualification.
`validation/reference_sources.json` records the source commits,
executable checksum, binary-input coverage and detailed feasibility evidence.
This new executable is not identified as the historical reference producer.

The [official MFLAMPA Makefile](https://github.com/SWMFsoftware/MFLAMPA/blob/38e9defc9c525bd3d49669bc2e7d8014987de488/Makefile)
maps the local references as follows:

| Upstream target | Parameter realization | Archived numerical output |
| --- | --- | --- |
| `test_mflampa` | `Param/PARAM.in.test`; Parker upwind | `MH_data.ref.gz` |
| `test_poisson` | `Param/PARAM.in.test.poisson`; Parker Poisson brackets | `MH_poisson_data.ref.gz` |
| `test_steady` | steady start and restart parameter files | `MH_steady_data.ref.gz` |
| `test_spectra` | `Param/PARAM.in.test.spectra` | `MH_spectra_data.ref.gz`, `Distr_spectra_data.ref.gz`, `Distraj_spectra_data.ref.gz` |

The existing AMPS `Makefile.test` target
`test_SEP--focused_transport-IH-mflampa-fl` configures a coupled SC/IH/PT build
and compares AMPS energy/pitch histograms against `output/test_SEP3D` references.
It does not establish agreement with these standalone SP numerical references.
Its configuration/build/run recipes modify their build trees, so they must not
be launched in the user's current checkout as an isolated comparison.

The checked local input archive contains 112 numerical files: 16 field lines
at seven actual times, `0,100,...,600 s`. All 112 files passed a source-guided
Fortran-record/header/shape audit: little-endian four-byte record markers,
binary64 arrays, one Lagrangian coordinate, 13 state variables, six scalar
parameters, and 3942–4200 vertices. The control header and tag list declare
13 epochs through 1200 s, but the files after 600 s are absent. The official
two-session stop at 600 s fits the available coverage; the tag list cannot
justify extrapolation or a longer run.

Source-resolved settings also matter. The official test uses
`nVertexMax=20000`, `nMomentum=100`, `nPitchAngle=1`, initial integral flux
`0.01 pfu`, finite kinetic-energy range `10 keV`–`10^7 keV`, default parallel
`sokolov2004` diffusion, and disabled perpendicular diffusion/drift. Its second
session's `MeanFreePath0InAu=0.3` selects an upstream normalization:
`lambda_parallel = 0.3 AU (r/AU) (p c / 1 GeV)^(1/3)` where
`r > 1.1 r(iShock)`. It is not a constant 0.3 AU at every location and energy.
The near-Sun/momentum boundary policies, thermal injection, nonshock injection
floor, solver switches and session transition must be preserved explicitly.
These are verified defaults of the inspected source, not proof of the exact
compiler/dependency tuple that generated each archived reference.
[The upstream diffusion implementation](https://github.com/SWMFsoftware/MFLAMPA/blob/38e9defc9c525bd3d49669bc2e7d8014987de488/src/ModDiffusion.f90)
also consumes `deltaB^2 = mu0 (Wave1 + Wave2)`; units `J/m3` alone do not
identify magnetic versus total wave energy or provide circular polarization.

An equivalent native replay needs a reviewed input contract before scoring:

1. Pin producer/dependency/compiler versions and physical constants. Validate
   every field's units and full Lagrangian vertex/line identity across actual
   snapshots, including offsets, new nodes and three-dimensional geometry.
2. Resolve density/composition and velocity-frame semantics from producer code
   and provenance. The current coupler divides SI mass density by proton mass;
   the archive header's `amu/m3` label cannot independently define the import.
   The current MFLAMPA file reader explicitly treats stored temperature as
   thermal energy in keV. The PT coupling default expects Kelvin, so those
   input arrays cannot be fed directly to that interface without conversion.
   Use explicit UTC/calendar, Julian date and simulation-time provenance;
   `StartTime` is seconds from the compiled 1965 epoch, not Unix seconds.
3. Implement a declared, read-only offline background adapter with immutable
   epochs. Match the initial distribution, both spatial and momentum boundaries,
   represented volume/flux measure, source normalization and observer projection.
4. Approve the common scattering experiment. A prescribed finite-lambda Parker
   diagnostic tests transport numerics; it does not validate the adopted
   four-spectrum finite-band polarized collision law. MFLAMPA's optional FTE
   implementation floors its near-zero-pitch Kolmogorov scattering factor;
   suppressing native gaps or inferring four helicities would change the model.
5. Predeclare matched time/energy/channel bins, sampling uncertainty and
   space/time/momentum refinement gates. Start with separately identified
   upstream regression reproduction, then equivalent-input comparison; neither
   is observational validation. Do not fit an arbitrary global amplitude.

The comparison wrapper must capture the actual solver exit separately from
`tee`, enumerate/sort output files explicitly, and validate headers, shapes and
provenance before numerical tolerances. The upstream aggregate Make target
ignores some child errors, its checks use brace globs under `/bin/sh`, and
`DiffNum -t` ignores text between numbers. A zero Make exit alone is insufficient
evidence. Copies of immutable references must remain outside any `BLESS=YES`
path; the isolated build's `data` directory is deliberately private and empty.

## Flux-owner, controlled WKB and relativistic material-plane source suites

The Python catalog exposes the following source suites. Each invokes the
existing Make target and source runner; none cleans, configures or relinks the
enclosing native AMPS executable. The `run_all_test` orchestrator exposes the
same three step names and retains each callback's bracketed verdict. Its
readers require every listed ID: missing callbacks and SKIP become ERROR for
these explicitly requested source-family gates. Compiler, sanitizer and child
process failures also propagate through the outer step exit status.

| Python suite / orchestrator step | Source runner | Required callback IDs and evidence scope |
| --- | --- | --- |
| `flux-tube-state` | `test/run_flux_tube_state_tests.sh` | FLCP01–04: exact explicit magnetic-flux owner values/provenance, physical-state rejection, transactional codec rejection, and `A=Phi/B` SI area normalization. These are private value/codec tests, without native owner mutation. |
| `polarized-wkb` | `test/run_polarized_wkb_tests.sh` | WKB01–08: immutable incoming four-spectrum reservoirs, controlled ideal-MHD work/ray escape, independent spatial/spectral convergence, ALE geometric conservation, rejection, material side pressure and exact multiscale external accounts. Native material-grid publication remains separate. |
| `maxwell-juttner-flux` | `test/run_maxwell_juttner_flux_tests.sh` | MJ01–06: proper-density normalization, material-plane Lorentz measure, radial/angular sampling, cold limits, atomic numerical rejection and keyed six-draw lifecycle. This is a full-particle mathematical kernel; the gyroaveraged native source bridge remains gated. |

For example, run one source gate or select all three orchestrator steps:

```sh
python3 -B srcSEP/test/run_tests.py --suite flux-tube-state --output-dir /tmp/sep-flux-state --plot none
python3 -B srcSEP/test/run_tests.py --suite polarized-wkb --output-dir /tmp/sep-wkb --plot none
python3 -B srcSEP/test/run_tests.py --suite maxwell-juttner-flux --output-dir /tmp/sep-mj --plot none
python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build --only flux-tube-state --only polarized-wkb --only maxwell-juttner-flux --output-dir /tmp/sep-new-source-gates
```

The FLCP native descriptor group is currently `flux-checkpoint`; the Python
source-suite alias and orchestrator step are `flux-tube-state`. WKB and MJ use
the same group names as their Python aliases. A passing catalog/reader self-test
proves discovery and failure accounting, not the mathematical callback verdicts.
In particular, independent review found an extreme cold-boost encoded-momentum
counterexample now included in MJ05. The kernel must reject a thermal crossing
that binary64 momentum cannot resolve before committing output or RNG. Track
that correction and its actual re-execution in
[`MAXWELL_JUTTNER_FLUX_IMPLEMENTATION.md`](../validation/physics/MAXWELL_JUTTNER_FLUX_IMPLEMENTATION.md)
and [`STATUS.md`](../STATUS.md); historical six-case PASS evidence does not
cover the added negative control.

## Nightly and weekly placement of the Track A and B tests

Every test that a stage of the
[self-excited turbulence validation plan](../validation/physics/SELF_EXCITED_TURBULENCE_VALIDATION_PLAN.md)
executes as evidence runs automatically (plan section 2, user decision
2026-12-02). The srcSEP orchestrator `tools/sep_test_orchestrator.py` runs
the nightly steps in the runner `sep` of `utility/nightly/runners.json`.
Each step's reader rejects a missing case. Verdict-line suites declare their
catalog of checks, and the strict and ASan/UBSan builds must both print
their callback verdicts. Campaign reports must have the declared matrix
size, and mutation runners must include every declared defect.

| Stage | Nightly step | What runs |
|---|---|---|
| A1–A4 | `finite-wave-energy`, `run-tests` | FWE01–FWE21 and FWE23 source (strict, ASan/UBSan) and native cases (unchanged) |
| A3 | `fwe-a3-mutations` | every compiled sharp-interface defect of `run_fwe_a3_mutations.py` fails its named assertion |
| A4 | `fwe-a4-mutations`, `fwe22-layout-checker` | every compiled shared-cell defect of `run_fwe_a4_mutations.py`; unit tests of the FWE22 layout checker |
| A5 | `a5-reference` | `run_a5_reference_tests.sh`: continuum R strict and ASan/UBSan, independent F2 mesh comparison, X1 strict and ASan/UBSan, simulator exact laws and depletion |
| A6.1 | `swcme-material-routine`, `swcme-material-sanitized`, `swcme-material-mutations`, `material-background-sanitized` | SWCME R1/R3/R13 and MAT1D01–MAT1D10 (strict and ASan/UBSan), the compiled material-provider defects, MBC01–MBC20 under ASan/UBSan (the strict MBC step `material-background` already ran) |
| B0–B5 | `run-tests` | CV06–CV12 and the retired scalar IV06 (unchanged) |
| B6 | `b6-legacy-reference`, `b6-native-witness`, `b6-native-guards` | the three B6 reference receipts; B6N01 on one and two ranks (15 cases and their layout comparisons); the four owner/admission guards |
| B7 | `b7-legacy-transport`, `b7-core-mutations`, `b7-transport-mutations`, `b7-native-transport` | the transport source suite; compiled core and reference defects; B7N01 nominal and speed-control matrix (48 cases, 1/2-rank comparisons, unchanged executable) |
| B8 | `b8-legacy-rates`, `b8-native-rates` | the source suite with its three mutants; B8N01 (76 cases and layout checks) |
| B9 | `b9-legacy-exchange`, `b9-native-exchange` | the source suite with its six mutants; B9N01 (58 cases including gap occupants and rounded resolved edges, layout agreement) |
| B10 | `b10-legacy-workflow`, `b10-native-restart` | strict and ASan/UBSan extended-value codec, rounded codec control, B10N01 MPI-only restart and refusal matrix |
| B11 | `b11-legacy-benchmark`, `b11-native-benchmark` | independent slab power and short kinetic histories, then B11N01 one/two-rank FTE and raw particle/wave audits |
| B12 | `b12-paired-models`, `b12-smoke-readiness` | independent paired reference and conservative readbacks. Strict and ASan/UBSan RC/B9 coefficient probes, RC cell-centred onset, and compiled normalization, clock and helicity faults. Native case catalog and prerequisites checked separately. |

The run-tests step also lists B6N01–B11N01. Those Extended descriptors need
the runners' fixtures, so run-tests reports them as SKIP; the native steps
above carry their evidence.

The weekly long routine (`utility/nightly/runners.long.json`, Saturday on
passion) runs the controls that need their own native builds. Its runner
`sep-legacy-native-controls` calls the orchestrator with `--only build --only
legacy-native-controls`. `test/run_legacy_native_controls.py` copies the
configured workspace once per variant and builds it with `make PTDIR=...
MYDIR=... amps`:

| Variant builds | Cases |
|---|---|
| B7 cap-overwrite removals (integrated, resolved; recipe in the B7 section) | 12 boundary cases; the mutants must fail the whole-line ledger and cap readback |
| B9 compiled defects `fixed-host-momentum`, `velocity-only-edge`, `missing-particle-clock` (`b9/plant_native_mutant.py`) | 10 launches that must reach their named assertions |
| B10 compiled faults | 36 cases check the writer's live per-particle Dmumu stream, restore depth, stale waves, replayed work, lost consumed markers, early publication, rounded edge selection, non-root owner history and doubled wave payment |
| B11 compiled faults | Eight cases compare nominal initialization and committed-wave hazards with builds that double host weight, omit the host-time Jacobian or use the original spectrum for live rates after the first cut |
| OpenMP build (`Config.pl -openmp=on`) | 24 B9 layout cases and eight B10 uninterrupted/unsupported-checkpoint cases on one/two ranks and one/two workers |
| Pinned schema-5 writer and current operator reader | CP05OF01–CP05OF03 on one and two ranks require schema 5, an unchanged cut file and byte-identical continued state |

FWE22 runs weekly through its `Tier=long` Table blocks (section "Phase A4
shared cells"). The standalone source runner accepts
`SRCSEP_FWE22_SOURCE_WORKERS=1|2|4|8|16` (default 1). Each worker advances a
whole keyed replica through all three checkpoints. Statistics are reduced in
global replica order. A multiworker run replays a subset serially and checks
the complete strict CSV against the archived serial result before the
sanitizer ensemble starts. MPI layouts still replicate the full ensemble
on each rank. The B9 feedback pilots and the A5 8,192-replica pilot are
sizing campaigns without a frozen pass criterion. They stay manual until
the B9 feedback gate and the A5.9 freeze define one.

To add a later stage, give its source suite a make target and a nightly
step with a reader that declares its catalog (`reader_required_verdict_lines`
for `PASS text` lines, `reader_required_bracket_text` for `[ID] STATUS`, or
`reader_campaign_json` with the declared matrix size). Put native matrices
after `build`, and put controls that need their own builds in the weekly
extended step or a `Tier=long` block. Then extend
`tools/test_sep_test_orchestrator.py` and this table.

## Finite-wave-energy verification

`make -C srcSEP test-finite-wave-energy-unit` selects FWE01–FWE21 and
FWE23 in strict C++11 builds and under ASan/UBSan. The independent reference,
single-particle kernel, and shared-cell callbacks have separate reports.
The Python source suite and SEP
orchestrator step are both named `finite-wave-energy`. The source runner
prints the artifact directory. Set `SRCSEP_REPORT_DIR` to preserve the
per-build JSON, JUnit, and CSV tables under a particular parent directory.

FWE01 checks the absorbing normal form against its exact continuum and
discrete harmonic-tail references and a keyed sampling estimate on the
coarsest mesh. It rejects positive marks outside the keyed RNG grid and
cuts whose hazard cannot reduce the stored residual. FWE02 detects the
wrong total derivative from its exit probabilities and reconstructed
interior drift as the energy ledger closes. FWE03 checks the one-bin scale,
the approach to zero stored magnetic energy, and the absolute exit time
against an independent backward ODE reference. The tests use SI energy
and plasma-frame time.

In a configured SEP build, supply an explicit routine ID list as shown below.
An explicit `--test-group FWE` selection also includes Extended FWE22.
Each rank owns a separate evidence directory. Logical random path keys
are independent of the MPI layout.

FWE04–FWE09 exercise the private one-bin proposal. They check represented
particle and stored-wave ledgers, exact depletion, unequal-step moments,
finite empty-bin pauses, agreement with the independent stopped scale/speed
reference, and rejection of a wrong drift. FWE05 and FWE06
sample the candidate generators on the coarsest pitch mesh using the
stopped-chain harness and solve the same rates deterministically on every
mesh. FWE06 checks each absolute rate in plasma-frame time against the
fixed-wave RC normalization and independent drift ratio. FWE09 verifies
the candidate event clock through exact split/restart replay. These callbacks
verify the private one-bin kernel. Native publication and shared-wave
coupling have their own later gates.

FWE10–FWE16 exercise sharp interfaces between populated bins on both pitch
signs, reflection at zero power, and exact partition of each private jump
to one magnetic bin. FWE10 uses an independently frozen backward ODE and
signed scale and speed. FWE11 and FWE12 solve the held jump rates and sample
the multi-bin event loop. FWE11 also checks the left and right rate arrays
used by RC's event sampler against the fixed-wave scale solution.
FWE13–FWE16 check negative controls, per-bin conservation, typed failures,
and event-clock replay. FWE14 independently rejects wrong-bin labels and
stores in copied staged events. FWE15 verifies successful recovery after
two pitch-step halvings and checks reachability of the sole stop. The A3
mutation runner records the particular callback assertion or kernel guard
that detects each variant.

Use
`python3 -B srcSEP/test/compare_fwe_predecessors.py BASELINE CANDIDATE`
to compare A1/A2 seeds, metrics, and CSV bytes across two source runs or two
native reports of the same layout. [A3 plan](../validation/physics/A3_TWO_BIN_INTERFACE_PLAN.md)

### B6 legacy two-wave physics reference and native witness

From the AMPS root verify the independent receipts, then run the native
guards and witnesses. Both linked commands take the source revision of
the configured executable and a fresh output directory.

```sh
make -C srcSEP test-b6-legacy-reference
python3 -B srcSEP/test/run_b6_native_guards.py \
  --amps /path/to/amps --build-revision BUILD_COMMIT \
  --output-dir test_output/srcSEP/b6-native-guards
python3 -B srcSEP/test/run_b6_native_witness.py \
  --amps /path/to/amps --build-revision BUILD_COMMIT \
  --output-dir test_output/srcSEP/b6-native-witness
```

The candidate represents two parallel, nondispersive Alfvén directions
`σ=±1` relative to **B** in a uniform stationary proton plasma. It uses
the native particle-table proton mass and charge and sets `ρ=n m_p`.
The native diagnostic retains the legacy wave kernel's AMU mass, rounded
charge and corresponding Alfvén speed. It verifies the physical constants
against the actual particle species and reports the two relative differences.
The controlled cases initialize one direction per run, with equal magnetic
energy in its two circular harmonics. In the branch wave frame the
particle distribution is a speed shell with a linear pitch anisotropy
`F(v',μ_σ)=n_SEP δ(v'−v₀)(1+σεμ_σ)/(4πv₀²)`. Battarbee Eq. (10)
uses the pitch derivative at the resonant roots `μ_*=±a/k`, with
`a=|q|B/(m γ(v₀)v₀)`. In this shell the two harmonic rates agree
and `Γᴱ(k)=A(a/k)[1−(a/k)²]` for `k>a`, with
`A=π |q|B n_SEP v₀ σε/(4ρv_A)`. The rate is zero below threshold.
The fraction `Γᴱ=d ln E_B/dt` has units s⁻¹.

The slab deck uses magnetic energy per unit linear k with shape
`S(k)=[1+(kℓ)²]^(-5/6)` on its fixed physical support. In each
clipped bin `J_j`, the energy fraction is
`s_j=∫_Jj S(k)dk / ∫_support S(k)dk` and the fractional energy rate
is `Γᴱ_j=∫_Jj S(k)Γᴱ(k)dk/∫_Jj S(k)dk` for a populated bin.
The resolved equations are `dE_B,j/dt=Γᴱ_j E_B,j` and the
integrated equation is `dE_B/dt=E_B Σ_j s_j Γᴱ_j`. The reference
solves these exactly in time for frozen rates. It checks their common
initial slope, different finite-time histories, and changes of
numerical grid at fixed physical support. Independent quadratures
cross-check the spatial integrals. The source target verifies both the
archived v1 power-law receipt and the slab receipt with its harmonic
and matched-pitch-moment controls.
[Candidate equations](../validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT.md) ·
[Slab spectrum, exposure, and validity domain](../validation/physics/B6_LEGACY_SPECTRUM_PROPOSAL.md)

The native guard runner checks rejection of active production legacy
evolution for both representations. It reuses PNW02 on one and two
MPI ranks to check the fixed grid and the active four-spectrum owner's
protection. It writes the executable SHA-256, declared build revision,
each command, native logs and structured results to the requested fresh
directory.

`B6N01` runs two actual host steps in a fresh process with one
OpenMP worker. The runner selects integrated or resolved wave storage,
one scored direction, and one or two MPI ranks. It exports the signed
reference bundle and stages the exact magnetic-energy fractions in
the scored interior. The FTE-Dmumu mover produces the normal queue
records, and the host reduces them and dispatches the legacy source
manager. Each record's observed sign and bin are checked against the
historical law `k=|q|B/(mγ|v_parallel−σv_A|)` and its native
pitch-sign selection. The observer also reconstructs this step's
unclipped raw deposit in each bin as
`G_σj=Σ_i π³(Ω/B)² w_i p_i² v_i f_i (v_parallel,i−σv_A)/(V Δln(p) k_j)`.
Here `Ω=|q|B/m`, `p_i=γ_i m v_i`, and the path fraction `f_i` is
the length reconstructed from the two intra-cell coordinates divided
by the mover's recorded path length, capped at one. Each record must
satisfy `|2 ΔG_i Δt_i|<0.05` for this unclipped comparison. The
`source` row lists observed, fresh, and excess raw values, the first
step's value, and the difference between the excess and that prior
value. The two-rank test rejects any retained contribution on the
second step. The sign test compares against the Eq. (10) fixture.

The two-rank `no-replay` cases exercise both legacy representations.
After a nonzero first-step source, the witness removes the controlled
cohort and advances a second native host step with coupling still on.
The `empty-source` row reports the rank, its count of nonzero reduced
bins, its new mover-record count, native stage exchange in magnetic J,
the exact wave-state comparison, and the number of reduction callbacks.
The expected values are zero source bins, zero new records, zero
exchange, an unchanged wave state, and one reduction callback.

At fixed probe phase space the next mover's
Jokipii coefficient is proportional to magnetic variance
`δB²=2μ₀(E_B,+ + E_B,−)/V`, so the trace checks publication against
the measured energy ratio. A sensitivity PASS requires the energy ratio
to differ from one by more than twice the coefficient-ratio tolerance.
The blocked resolved backward case is a zero-change control.

For the energy audit, the source-stage particle kinetic change is
decoded from pre/post velocities and statistical weights after the
mover. Under magnetic storage the closed interior residual is
`R=Σ_i w_i ΔK_i+2Σ_j ΔE_B,j` in joules. The runner also executes a
separate 5,000 magnetic J integrated case in each direction on one rank.
This gives `δB/B≈0.71`, within the provider limit. Growth source weights
have no explicit wave-energy factor, but the larger seed changes
scattering, so the source is reconstructed from that case's own mover
intervals. For its single eligible branch recipient, the native request
is `−ΔE_B`; total-energy closure requires `−2ΔE_B`. Because the velocity
update uses `γ=1+K/(mc²)`, the scale for conversion roundoff in represented
energy is `ε w m c²`. Require `|ΔE_B|>64 ε w m c²` before scoring.
Report the raw operands and `unresolved` otherwise. Resolved damping with
no eligible same-bin recipient uses the entire cohort's rest energy for a
conservative bound. Only spectral mode reports same-bin recipients.

The one-rank resolved case puts `|v_parallel|=Ω/k_15` at the historical
recipient center and chooses `v=2|v_parallel|`. The phase-speed and
relativistic deposition shift remains within bin 15. Both directions
verify the actual per-bin magnetic increment against
`E_B,j expm1(2 G_j Δt)`, require the other bins to stay fixed, and audit
the actual kinetic write. A separate one-step integrated case crosses an
interior face. Its `cell-residence` rows report each actual mover
interval's duration and its length fraction in each cell. The source
observer checks both cells before the manager consumes their buffers.
The runner verifies and hashes the slab and closure references before
launching native diagnostics.

The second step exercises
the host's right-boundary accounting. An externally imposed overwrite
has total wave energy change `2Σ_j(E_B,j(after)−E_B,j(before))`.
The resolved manager can include it in its raw magnetic source ledger,
so the witness separates this amount from interior particle exchange. On
both steps compare every rank's stage ledger against the interior wave
change plus the signed magnetic overwrite. Bound double-precision subtraction
error using the pre/post energies and the magnitudes of both contributions.
Owner and non-owner ledger errors are reported separately.
The integrated manager publishes owner magnetic energies before this
ledger is sampled and before the common core imports the field line.
The `exchange` rows give magnetic joules, particle kinetic joules,
the total residual in joules, the probe coefficient in s⁻¹, and the
pre/post magnetic joules. The `exchange-resolution` rows indicate whether
the residual can be interpreted. The `stage-ledger` rows give the local
rank, interior owner, observed and expected magnetic joules, the error and
bound, and the two signed contributions. The `boundary` rows give pre/post backward
magnetic joules, the signed overwrite in total joules, and the native
stage ledger in magnetic joules. A
characterization PASS means the declared path and discrepancy were
observed. B6 closure and physical scoring have their own criteria.
[Native closure and handoff](../validation/physics/B6_LEGACY_TWO_WAVE_CONTRACT_PLAN.md#8-exit-and-downstream-decisions)

### B7 legacy wave transport and B8 particle-driven rates

From the AMPS repository root, run the independent source and linked
diagnostic suites against a fixed proton field-line build.

```sh
make -C srcSEP test-b7-legacy-transport test-b8-legacy-rates
python3 -B srcSEP/test/run_b7_native_transport.py \
  --amps /path/to/amps --build-revision BUILD_COMMIT --ranks 1 2 --jobs 4 \
  --output-dir test_output/srcSEP/b7-transport
python3 -B srcSEP/test/run_b8_native_rates.py \
  --amps /path/to/amps --build-revision BUILD_COMMIT --ranks 1 2 --jobs 4 \
  --output-dir test_output/srcSEP/b8-rates
```

`B7N01` and `B8N01` are Extended descriptors with explicit input protocols.
The runners launch one fresh process per deck, check all rank traces and
return nonzero on FAIL, ERROR or a missing required case. The source targets
also run under `make -C srcSEP test`. Set `--timeout-s` for the available
MPI startup budget. Record the revision and any source overlay in the native
campaign provenance.

The B8 scorer's ulp allowances (`2*ulp(1.0)` on the host wave clock and
`4*ulp(seed) + rtol*|change|` per wave increment) use `binary64_ulp`, an exact
bit-stepping port of `math.ulp`, because the nightly and HPC hosts run Python
3.8 where `math.ulp` does not exist (the step stopped with AttributeError on
2026-12-02). `test_b8_native_rates_ulp.py`, run at the end of
`test-b8-legacy-rates` and required by the nightly as
`B8:native-scorer-ulp`, checks bit-for-bit equality with an independent
`frexp` spacing formula and, on Python >= 3.9, with `math.ulp` itself, so no
allowance is widened or narrowed.

**B7** seeds unequal magnetic branch energies in J on a static tube with
zero plasma velocity. Both propagation senses solve
`∂t(AW)+∂s(c AW)=0`, where `c=σ sign(B·tangent) v_A`. The independent
reference integrates the initial magnetic energy per unit arc length
between back-traced faces. The linked fixture checks both owners, signed
cap fluxes, native backward-reservoir restore, reflection and the retained
integrated and resolved cascade updates. Reflection and cascade run with
both line orientations. For each variable-tube channel the probe face is
nearest to the characteristic image of its initial scale-weighted profile
center. Fixture schema 2 declares the rule and bounds the backtrace margin
below by `0.02 L` and the signed flux error above by `0.003 J` at every
host step. The independent reference freezes the selected faces in its
receipt. The runner archives both documents and checks that linked
reports used those faces and limits.
Both imposed 10% speed errors must fail that flux check in every active
channel. The source fixture checks
grid/time refinement and the donor-face CFL. The core tests separately
exercise full-width centered projection in initialization, refill and
boundary input, plus exact spectral identity and zeros under rescaling.
[B7 verification plan](../validation/physics/B7_LEGACY_WAVE_TRANSPORT_PLAN.md)

#### Reproduce the B7 cap overwrite controls

The B7 cap control skips the actual production assignment in a separate
build for each storage representation. Start from two isolated checkouts
of the same source revision as the unmodified B7 executable. In each
checkout replace the one assignment below with
`// B7 mutant: retain the cap's pre-enforcement energy.`, preserving its
indentation and surrounding code. Review the one-line diff and use the
same native configuration and build options for all three executables.

- Integrated checkout, `EnforceRightBoundaryEminusInitialCondition` in
  `srcSEP/turbulence_advection_kolmogorov.cpp`. Replace
  `wave_data[1] = RightBoundaryInitialEminus[field_line_idx];`.
- Resolved checkout, `EnforceRightBoundarySpectrumInitialCondition` in
  `srcSEP/turbulence_wave_number_resolved/turbulence_wave_number_resolved.cpp`.
  Replace `spectrum[OffsetMinus(j)] = RightBoundaryInitialWminusSpectrum[field_line_idx][j]*volume_last;`.

The runner supplies the same boundary request to all three builds. The
unchanged test predicts the cap receipt from the staged cache and geometry
and compares it with the change summed over unique segment owners. Require
failure of the whole-line ledger and the direct cap readback. The usual B7
run covers the unmodified executable. Include both modified executables for
the overwrite controls. The expected whole-line residual is 1.5 magnetic J
for the integrated mutant and 2.25 magnetic J for the resolved mutant.

```sh
python3 -B srcSEP/test/run_b7_native_transport.py \
  --amps /path/to/amps --build-revision BUILD_COMMIT --ranks 1 2 --modes boundary \
  --overwrite-mutants /path/to/integrated-mutant/amps /path/to/resolved-mutant/amps \
  --output-dir test_output/srcSEP/b7-cap-overwrite-control
```

#### B8 source and native readback

B8 keeps particle payment and other wave operators off. The native
FTE-Dmumu mover uses `D_mumu=0` and emits its actual accepted intervals.
For each segment and wave-frame speed panel the source reduces represented
count-seconds and pitch-count-seconds across MPI before normalization.
The replay evaluates the signed Eq. (10) rate from the same moments and
compares raw rates at the frozen tolerance. A separate comparison against
the smooth distribution scores all 13 resonant signs. The final owner is
then compared with `E_B(t)=E_B(0) exp(g t)` for dimensional fractional
energy rate `g` in s⁻¹. Spectral storage uses the individual bin rates,
and integrated storage uses the prescribed slab-energy-weighted rate.
Crossing cases score residence in both neighboring cells. The history
cases hold the previously qualified rate after the cohort is removed.
They call the native wave driver for the remaining exposure while the
host sampling timestep stays fixed.
An ordinary next step with the cohort removed instead tests that the
queue has no replay. Both modes publish through the normal core. The
bound and output apply to the certified stationary, linear-in-pitch
proton deck. Finite coupled particle exchange belongs to B9.
[B8 verification plan](../validation/physics/B8_LEGACY_PARTICLE_RATES_PLAN.md)

The B8 even and mixed pitch controls are refused by the standalone
evaluator. For the independent B6 shell at `k=3a`, the two separate
harmonic energies satisfy `dE_h/dt=g_h E_h` and their summed history
exceeds the equal-rate prediction by `cosh[(g_1−g_2)t/2]−1`.
The linked negative replays begin with actual accepted host records.
The fixture changes one record to carry an uncertified identity,
changed momentum or a clipped exterior exit. It submits the batch
through the native queue and calls the wave driver directly to inspect
the typed refusal and compare the published wave state on every rank.

The B7 mutation runners build isolated variants and require the named
assertion to detect each defect. The B8 source target includes the compiled
missing-wave-clock control and the independent high-precision replay audit.

```sh
python3 -B srcSEP/test/run_b7_core_mutations.py test_output/srcSEP/b7-core-mutants --jobs 3
python3 -B srcSEP/test/run_b7_transport_mutations.py --output-dir test_output/srcSEP/b7-reference-mutants
```

### B9 finite legacy exchange and feedback pilot

The [12-hour reduced-deck proposal](../validation/physics/B9_TWELVE_HOUR_CAMPAIGN_PROPOSAL.md)
defines a 35-occupancy test. The registered B9 source target checks the
keyed event loop from each of its four starting pitch nodes against
single-batch matrix-exponential probabilities and the ordered product for
two batches with changed rates. A separate exact-cut test checks the
carried depth and direction on either side of the draw threshold. New
B9N01 and feedback qualification result rows record elapsed wall seconds
in `process_wall_s`, including launcher and inline scoring costs. For a
standalone reproduction of the labelled 256-configuration planning check, run
`OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/validation/physics/b9_reduced_campaign_sizing.py`
from the repository root.

**Four-marker native campaign.** The reduced B11N01 input selects one active wave branch in a stationary, homogeneous proton slab. Four stable particle IDs occupy four connected pitch nodes in the same wave frame. During a host batch of length `h = 100 s`, a marker at node `i` spends optical depth `(q_left + q_right) dt`. At a mark it selects the right link with probability `q_right / (q_left + q_right)`. A forbidden wall has zero outward rate. Each jump at fixed wave-frame momentum changes the represented particle energy by `w γ_A v_A p′ Δμ` in the plasma frame. The live magnetic owner pays half the opposite work to the assigned bin or branch total. The code carries unspent depth and publishes the new wave energies after the deterministic batch reduction. The next batch uses the published rates.

The independent ideal calculation propagates all 35 occupancy probabilities. The native census uses 64 fixed keys per propagation direction and includes every marker, interval and realized mark. It compares velocities, node IDs, keyed random words, carried depths, link rates, payments, wave snapshots and the first shared live/frozen interval. The owner-refusal fraction is defined on those fixed keys. The work receipt reports the ideal and finite-key contrasts separately in joules. Eight unscored, one-interval native probes exercise both walls even if a scored key never reaches the opposite wall.

The nightly `b9-reduced-walls` step uses the standard built executable.
The weekly `b9-reduced-receipts` step verifies the archived file hashes
and both representation verdicts. It uses a host-local pointer at
`test_output/srcSEP/b9-reduced-score-index.json` or the file specified by
`SRCSEP_B9_REDUCED_INDEX`. On the host with the original retained archive,
set `SRCSEP_B9_REDUCED_INDEX` to the repository
`srcSEP/validation/physics/b9_reduced_score_index.json` to verify the
accepted archive. An unconfigured reader reports SKIP. A configured
pointer with missing or invalid archive files reports ERROR. The
full-shell powered campaign has separate verdict IDs. [Frozen physical fixture](../validation/physics/b9_reduced_fixture.json) · [Campaign contract and decision](../validation/physics/B9_TWELVE_HOUR_CAMPAIGN_PROPOSAL.md)

For an owner-triggered reproduction, use a fresh campaign directory containing a private configured `build-tree/amps`, its build log, `base-revision` written at the start of the build, and the historical B9/B11 request path list. The entry step checks for key reuse, records generated build inputs, measures pilot throughput, freezes the margins and predicts each marked trajectory. The census and subsequent regressions share eight rank slots. The regression runner uses the archived schema-5 writer for the B10 compatibility check.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
/usr/bin/python3 -B srcSEP/test/run_b9_reduced.py --suite wall --jobs 8 --amps "$D/build-tree/amps" --build-revision "$REV" --output-dir "$D/walls-mpi"
/usr/bin/python3 -B srcSEP/test/run_b9_reduced.py --suite pilot --jobs 8 --amps "$D/build-tree/amps" --build-revision "$REV" --output-dir "$D/pilot"
/usr/bin/python3 -B srcSEP/test/b9_reduced_entry.py --campaign "$D" --walls "$D/walls-mpi" --pilot "$D/pilot" --amps "$D/build-tree/amps" --historical-requests "$REQUESTS"
/usr/bin/python3 -B srcSEP/test/b9_reduced_score.py --campaign "$D" --amps "$D/build-tree/amps" --suite census
/usr/bin/python3 -B srcSEP/test/b9_reduced_regressions.py --campaign "$D" --schema5-writer "$SCHEMA5_WRITER"
/usr/bin/python3 -B srcSEP/test/b9_reduced_receipt.py --campaign "$D"
```

The [10 December qualification record](../validation/physics/B9_FOUR_MARKER_QUALIFICATION.md) gives the measured bounds, finite-key contrasts, fault results and owner review status.

The [B9 lighter-weight pilot](b9/B9_WEIGHT_PILOT.md) compares resolved 30 and 60 representatives per node and integrated 60 and 80 on matched full-window keys.

The [full-window resolved feedback diagnostic](b9/B9_RESOLVED_WINDOW.md) uses the committed particle counts and bin energies to reconstruct work over all 24 host intervals for growth and damping.

The [resolved-growth prefix diagnostic](b9/B9_RESOLVED_GROWTH_PREFIX.md) checks every marked jump and separates wave and particle sampling effects during the first feedback update.

The [December refinement audit](b9/B9_REFINEMENT_AUDIT.md) gives the matched host-step reference, per-arm work histories, full-window refusals and reproduction commands.

The [B9 qualification proposal](../validation/physics/B9_REMAINING_DEVELOPMENT_PROPOSAL.md)
defines the independent batch reference, precision checks and refusal proofs.
The new observer uses the same FTE-Dmumu and wave owner as B9N01. For
each stationary one-active-branch batch, its compact readback records
represented counts by wave-frame momentum `p′` and pitch `μ`. The
reference propagates the row probability with `P=exp(hQ)`, where `h` is
host time in seconds and the reversible nearest-neighbor generator `Q`
has units s⁻¹. Gaps split the generator into reflecting blocks.
If `Ψ_j` sums the pitch increments on links assigned to bin `j`, an
endpoint change gives represented plasma-frame work
`ΔK_j=w γ_A v_A p′ [Ψ_j(end)−Ψ_j(start)]` in J. The live owner pays
`ΔE_B,j=−ΔK_j/2`. The frozen arm retains the magnetic seed and pays
through its independently checked holding account. The compact observer
flushes only the committed prefix before a future host refusal. The
typed owner refusal supplies the attempted bin debit. The bounded
depth observer separately verifies carried optical-depth clocks and
their exact-cut convention.

```sh
make -C srcSEP test-b9-legacy-exchange
python3 -B srcSEP/test/run_b9_feedback_qualification.py --suite smoke \
  --amps /path/to/amps --build-revision BUILD_COMMIT --jobs 4 \
  --timeout-s 120 --budget-s 480 --output-dir test_output/srcSEP/b9-feedback-smoke
python3 -B srcSEP/test/run_b9_feedback_qualification.py --suite pilot \
  --amps /path/to/amps --build-revision BUILD_COMMIT --jobs 4 --keys 2 \
  --representatives 15 --output-dir test_output/srcSEP/b9-feedback-pilot
python3 -B srcSEP/test/b9_feedback_evidence.py \
  --output test_output/srcSEP/b9-precision.json precision test_output/srcSEP/b9-feedback-pilot
```

The nightly `b9-feedback-replay` matrix uses the standard native build and
checks the exact case keys. It compares particle and wave images between
plain, compact and carried-depth readbacks, with one- and two-rank
depth replays. The source tests check a tiny analytic generator,
blocked-wall propagation, first refusal, the effective clock, raw versus
adjusted agreement, and the signed manifest and trial accounting.
SciPy and NumPy are required for the independent replay.

For each integrated arm, the shadow clock advances by
`h W_ref/W_seed` because the fixed spectral shape makes all link rates
linear in the branch total. The independent shadow is a control for
direction and a sizing diagnostic. Raw arm work remains the agreement
coordinate. The resolved reference draws a terminal node per marker per
batch and updates each bin from telescoped work. Use
`b9_feedback_evidence.py resolved --help` for independent finite-marker
histories, bias comparisons, or just the probability enclosure. Its
`--weight-subdivision` splits each represented count among independent
markers at the same initial pitch and leaves the physical density fixed.
The `work_diagnostics` record separates raw native work, independently
conditioned work, and their difference at every completed cut. It reports
native-minus-finite and finite-minus-deterministic intervals for each arm
and the matched-key live-minus-frozen contrast in joules. The 95% Student
and Welch intervals are simultaneous over the declared development family.
An excluded zero identifies a diagnostic cut. These intervals alone do not
establish the frozen per-arm agreement or refusal gate.
The `moment` command separately compares the matched-mesh onset and
evolved work with the weak-form kinetic reference and reports sensitivity
to pitch, speed and the equal-harmonic closure.
The resolved interval calculation bounds the first exit from a weighted
pitch-count and wave-energy tube. Both probability methods report
ideal-clock development scope until a native bridge and other refusal
terms are certified.

For the 250 m⁻³, 60-marker, 24 × 100 s integrated pilot, audit the
archived initialization and numerical clock envelope with the command
below. The preflight checks the cut-zero image for every arm per
preparation, preserves the source and executable hashes, and records an
all-pitch confinement bound. The registered C++ exchange test exercises
zero, seed and 7 J owner states, tests the reachable rate ceiling, and
probes a non-advancing positive carried depth through `Scatter`.

```sh
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/b9_integrated_clock_preflight.py \
  test_output/srcSEP/b9-uncapped.6IYW7D1e/integrated \
  --native-source test_output/srcSEP/b9-remaining-development.7QgOBwDl/native-build/srcSEP \
  --output test_output/srcSEP/b9-integrated-clock-20261209/preflight.json
```

On the 64-bit significand clock, rounding cannot stall a fresh wait at
the enclosed rates. Carried depths can approach zero. The receipt
bounds this clock guard under independent finite-word draws by examining
each possible host cut on the path with that mark withheld. This
probability has conditional scope. The actual native draws share a
deterministic 64-bit campaign key, and its event-specific probability
bridge and the remaining native refusal terms still require evidence.

Replay an existing compact pilot with independently constructed rates,
the original marker IDs and the keyed random stream.

```sh
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/b9_keyed_replay.py \
  test_output/srcSEP/b9-uncapped.6IYW7D1e/integrated \
  --output /tmp/b9-integrated-keyed-replay.json --jobs 8
```

The integrated replay uses \(Q_n=(E_{B,n}/E_{B,0})Q_0\) in each host batch.
The resolved replay rebuilds link rates from the actual spectrum at each
batch start. The replay carries unused optical depth, compares exact
event counts and occupancies, and checks final marker identity and signed
work and wave payments. Compact archives expose only initial/final
individual states. Passing this replay gives development pathwise
evidence. The native-key mean and full-window refusal certificates are
separate conditions. The reduced occupancy oracle covers exponential
clocks and finite wave capacity on source-sized decks.

The 480-marker native admission pilot uses
`--suite pilot --model wave-number-resolved --density 600 --host-step-s 25
--host-steps 2 --representatives 480`, alongside the standard executable,
revision and output flags. Omitting `--host-steps` uses the whole 2,400 s
window. Both use the same physical density and shell shape as the 240-marker
deck and halve each marker's weight. A prefix times admission and early
exchange. Its exposure is 50 s. The weekly `legacy-native-controls`
runner uses the nominal build for the forward growth/damping and
live/frozen prefix matrix with key 882500.

The weekly `b9-weekly-feedback` step reads an archived score index from
`SRCSEP_B9_SCORE_INDEX` (default `validation/physics/b9_score_index.json`).
An index with schema `srcsep-b9-score-index-v1` lists `receipts`. Each
entry pins the `freeze`, `native_manifest`, and `score` as file/SHA-256
pairs. The reader verifies their historical build identities, approval,
reference and refusal hashes, and exact preparation coverage. An absent
representation yields `SKIP`. Native scoring still runs on its pinned
checkout before archiving. A frozen design
must bind its build and source hashes, independent cut references,
approval, case/key matrix, sampling intervals, raw agreement margins
and full-window refusal certificates. Use `b9_scored_feedback.py
--preflight` to verify it without launching. The native runner's
`--suite scored --manifest FILE` mode then records every outcome.
`b9_scored_feedback.py --results DIR` scores the exact receipt set.
The runner applies explicit `--timeout-s` and `--budget-s` when supplied.
The multiweek B9 design was withdrawn. Price the complete replacement
before freezing it.
Each arm writes its receipt and the runner publishes `progress.json`.
An exact-identity retry reuses completed receipts and preserves any
interrupted attempt. A physical refusal stays in the result and retains
its original key.

The standalone target checks the signed B6 one-particle law against a
55-digit reference. It scores capacity, the kinetic floor, exact
wave-limited depletion and adjacent binary64 requests, both pitch sides,
and both branch and line orientations. The resolved open endpoint refuses
exact equality, the integrated closed pole accepts exact equality, and a
physically admissible request smaller than the magnetic storage resolution
returns `Resolution`. Each refusal preserves the input values. The
POSIX-shell runner uses `grep` to verify the detecting assertions for six
compiled variants, including the omitted wave and particle clocks.

```sh
make -C srcSEP test-b9-legacy-exchange
python3 -B srcSEP/test/run_b9_native_exchange.py \
  --amps /path/to/amps --build-revision BUILD_COMMIT \
  --ranks 1 2 --jobs 6 --output-dir test_output/srcSEP/b9-native
```

Use the integrated and resolved legacy owners in a configured stationary
analytic CPU proton build. The native runner selects the Extended
`B9N01` descriptor with explicit fixtures. Positive tests enter through
FTE-Dmumu and the normal host step. The refusal tests stage proposals on a
native particle read phase and call the quiescent driver directly so the
fixture can read the operator's typed refusal before any host fatal-error
handling. The native scope fixes particle and wave ownership to one
stationary line, with no births, exits, or cell migrations in a scored
interval. One active propagation branch sets the elastic frame. The
diagnostic verifies the published particle bytes, magnetic owners and derived
views independently, including an empty interval after a successful payment.

For coupled and frozen-wave runs the observer independently computes the
outgoing hazard of the first particle for each host interval.
The replay uses `D′ = πΩ(1−μ_face²) k′W′/(2γ′ρv_A²)`,
`k′ = |q|B/(p′|μ_face|)`, and
`W′ = (E_B/V) S(k)/(γ_A ∫S(k)dk)`, with `k = γ_A k′`.
Dividing `D′` by the link spacing and node width and multiplying by
`E′/E` gives rates in host s⁻¹. Independent log-wavenumber quadrature
checks the normalization over the whole slab or the live resolved bin.
The raw rate must agree to `1e-13` relative before it contributes to a
rounded magnetic-energy increment. The `gap` cohort must preserve each
encoded velocity and every wave bin while it streams. The resolved `edge`
cohort seeds declared nodes on both pitch sides whose binary64 velocity
encodings decode into the neighboring interval.

To reproduce the compiled native controls, copy the configured nominal
build to a separate directory for each defect. Use
`srcSEP/test/b9/plant_native_mutant.py` to replace the single selected
source site, then rebuild with the usual configured command. Score
`fixed-host-momentum` and `missing-particle-clock` with `--modes coupled`,
and `velocity-only-edge` with `--modes edge`. Supply
`--expect-mutant NAME` to require the case's detecting assertion and a
failing process exit. Save the source and executable SHA-256 for each
variant together with the nominal build and its reports.

The feedback pilot uses the approved density increase. Run the independent
host-time reference with a Python environment providing NumPy and SciPy.
Its continuum evidence sizes the feedback window and bin reserve. Native
paired seeds estimate sampling noise. Rank/worker layouts and smaller host
steps can be selected independently. The pilot is an Extended campaign
and its sample means support sizing for the formal feedback verdict.

```sh
OPENBLAS_NUM_THREADS=1 python3 -B \
  srcSEP/validation/physics/b9_feedback_preflight.py --output /fresh/b9-preflight.json
python3 -B srcSEP/test/run_b9_native_exchange.py \
  --amps /path/to/amps --build-revision BUILD_COMMIT --ranks 1 --host-dt 100 \
  --modes feedback-growth feedback-growth-frozen feedback-damping feedback-damping-frozen \
  --pilot-replicates 4 --replicas-per-node 3 --jobs 4 \
  --output-dir test_output/srcSEP/b9-feedback-pilot
```

[B9 implementation and exit criteria](../validation/physics/B9_LEGACY_EXCHANGE_FEEDBACK_PLAN.md)

To replay the signed single-branch preflight, run the following from the
AMPS checkout. The reader reconstructs paired kinetic work over 2,400 s,
the coupled and held solutions on the actual host mesh, the independent
reference, bin refusals and confidence limits. It preserves all attempted
keys. The sizing estimate uses the measured paired variance and cost. The
nightly B9 source suite also checks that the reader rejects a wrong frozen
law, a missing cut and changes to a supposedly held spectrum.

```sh
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/b9/audit_feedback_pilots.py \
  --archive test_output/srcSEP/b9-review.gVD2J3 \
  --continuum test_output/srcSEP/b9-exchange.br1eK3 \
  --b11-sizing test_output/srcSEP/b11-review/statistics-replay-final.json \
  --output NEW_B9_AUDIT.json
```

### B10 stationary legacy restart

`B10N01` runs in three isolated native processes per admitted case. The
continuous run supplies the cut and the next complete host interval. The
writer saves at the cut and continues from its live state. The reader
starts with the stationary deck and restores the saved particles, waves
and owner-local state before advancing. The runner compares the decoded
live values and the post-cut event times and pitch links. It checks the
file identity after the writer finishes and requires failed operations to
preserve the live state and any existing image. The runner compares the
rank snapshots it can read after a failed role. A written checkpoint
that disappears or changes is an ERROR. The consumed-request fault must show the
saved marker changing from one to zero on restore and the host refusing
the request in the next interval.

The nightly matrix runs 36 triplets and 90 refusal cases. Save probes
exercise an open host window, a proposal pending on a single owner,
unjoined mover lists and a drained but uncommitted exchange generation.
Load probes include CRC-valid changes to the orbit records, frame, grid,
geometry, purpose, ABI and derived wave data. The ABI probes exercise
the outer envelope and the schema-6 significand width separately. The
orbit probes require distinct missing-history, orphan, depth and grid
refusals. The replica probe changes
only the non-owner's active-cell copy on two ranks. Each load refusal
checks that a subsequent valid restore in the same process reproduces
the original writer's cut on every rank.

The native rate check evaluates the independent B9 slab replay in host
s⁻¹ at the resumed pitch node fixed by
`test/b10/restart_fixture.json`. The stale-wave control changes only
the input magnetic spectrum. The fixture records the stable ID, pitch
index, both link bins, both rates and their separation. It also fixes
the two-rank segment map and each owner's active IDs, magnetic bins and
net work at the cut. For each realized link with fixed wave-frame
momentum, the represented energy change is `w γ_A v_A p′ (μ₂−μ₁)` in J.
Its resonant bin receives half the negative change in magnetic J. The
independent check sums these link contributions and measures the total
closed-cell residual `ΔK + 2ΔE_B − H` in J. Here `H` is the external
holding work in the frozen-wave case.

```sh
make -C srcSEP test-b10-legacy-workflow
python3 -B srcSEP/test/run_b10_legacy_workflow.py --amps ./amps \
  --build-revision "$(git rev-parse HEAD)" --ranks 1 2 --workers 1 \
  --output-dir test_output/srcSEP/b10-new
```

Use an MPI-only CPU build for restart. The weekly runner reuses the
OpenMP build for uninterrupted trajectories and checks that the hybrid
executable refuses both save and load. Its compatibility cases build the
operator writer from the pinned predecessor in local Git history. The
current operator reader checks the cut hash and the final continuation
bytes. Source-level codec controls,
decoded native snapshots, raw process reports and hashes are reported
by the separate nightly steps in the placement table.
[B10 plan](../validation/physics/B10_LEGACY_WORKFLOW_RESTART_PLAN.md)

### B11 stationary legacy benchmark

`B11N01` advances the existing FTE-Dmumu mover through
`amps_time_step()` in a stationary single-branch proton slab. The short
suite checks both wave representations on one and two MPI ranks. It
audits coupled, frozen, exchange-off and mirrored preparations, and the
ordinary frozen Jokipii mover. The host-time initial count follows
`H=F/a` with `a=1/[γ_A(1+v_A v′μ/c²)]`. Disconnected particles are
included with their host weights and keep their initial velocities.

The scorer computes each kinetic increment from raw velocities, checks
`ΔK=σ v_A Δp_B` path by path, and independently assigns magnetic work
`−w γ_A v_A p′ Δμ/2` to the bin selected by the midpoint of each marked
link. The frozen-wave holding account is compared against the decoded
kinetic work. The ordinary kick changes pitch at fixed plasma-frame
energy. Its coefficient and pitch derivative are compared to the
finite-band Jokipii law using the measured 1 J branch-total seed.
It reads both wave branches at each cut and checks the inactive branch
against zero. It checks the initial absolute streaming against the
closed full-shell integral with separate speed and pitch quadrature
corrections. The nominal Jokipii control also reads the regularization
counter and records the realized pitch RMS.
After the trajectory audit, the owning rank probes the real provider
with equal-total branch splits, over-limit variance under rejection
and regularization policies, and both finite-band derivative edges.
The limit must leave the wave owners unchanged and increment the
regularization counter exactly once. The out-of-band coefficient
must be zero. These controlled probes restore the wave view and
configuration before returning.

`b11-weekly-benchmark` runs in the weekly long routine as
`sep-b11-weekly-benchmark`. It runs independent speed, time, pitch and
spectral refinements, including split harmonics, and measures integrated
growth/damping pairs at 3, 15 and 60 representatives per stratum. It
uses at most eight MPI slots and gives the registered sizing run 10 minutes
inside the 120-minute runner limit. A reported finite-weight budget
refusal contributes to sizing and has no scored paired contrast.
The same weekly invocation runs the carried-clock replay and
single-branch cascade witness. A signed native replay request writes
`b11-clocks-<rank>.csv` at every committed cut with the stable particle
ID, cell, background generation, represented count, wave-frame
momentum in kg m/s, pitch index, pitch and dimensionless remaining
optical depth. After a prescribed residual wait `depth/(q_left+q_right)`
the independent replay takes the first event with the two rate
fractions, then propagates the remaining host time with the symmetric
birth-death eigensystem. A zero depth draws a fresh exponential.
For each bin, expected work is `Σ w γ_A v_A p′ ΔΨ_j` in J, with
`Ψ_j` the cumulative pitch length of links in that bin. The independent
endpoint decode checks each native debit of `−ΔK_j/2`.
The raw-minus-conditional work is retained by arm. The directional
control fits its coefficient on keys disjoint from its evaluation keys.
Each raw arm still enters absolute agreement.

The resolved bias pilot uses a separate compact observer for the 600 m⁻³
deck, with 240 representatives, 25 s host batches and 96 steps. Its
build-host binary file begins with `srcsep-b11-clock-window-v1\n`.
Each committed cut holds three native `uint64` values (cut, generation,
marker count), then `count` native `uint16` pitch indices and `count`
binary64 dimensionless optical depths. The initial and final orbit
readbacks bind the roster and kinetic work. The streaming reader
rejects missing or extra cuts, invalid depth, and gap crossings. The
separate reducer evaluates raw and conditional work and their difference
at 800, 1,600 and 2,400 s. It preserves same-key live/frozen and
growth/damping pairing and uses both archived matched-mesh solvers.
This diagnostic has its own approved development allocation.

```sh
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/run_b11_resolved_diagnosis.py \
  --amps ./amps --output-dir test_output/srcSEP/b11-resolved-diagnosis \
  --archive-replay "$B11_ARCHIVE_REPLAY" --pairs 32 --jobs 8
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/b11_resolved_diagnosis_summary.py \
  --pilot test_output/srcSEP/b11-resolved-diagnosis --matched-reference "$B11_MATCHED_REFERENCE"
```

For an approved extension, use a fresh `--output-dir` and pass
`--continue-from` with the earlier pilot directory. Supply the same
executable, archive receipt, pair count and slot count. `--wait-seconds`
allows the new runner to wait for the earlier campaign to finish.
`--growth-limit-s` and `--damping-limit-s` give the continuation budgets
in seconds. The continuation verifies the earlier receipts and preserves
typed wave-budget refusals. It reruns keys interrupted by a deadline
and runs keys that were never launched. An unrelated native failure
requires diagnosis before continuation. Reduce the new directory for
the combined result.

The resolved reseed transfers half of the energy in nonresonant bin 15
to resonant bin 39 at fixed branch total. The scorer checks the local
conditional work difference and the realized bin ledger, and requires
identical integrated histories for the same seed. The all-path reserve
uses the largest reachable pitch-work primitive over each particle's
component. An insufficient reserve identifies an inconclusive bound.
Full-window refusal qualification still requires a bound that clears the
approved limit.

The cascade witness advances the B7 native wave owner for 2,400 s at
100, 50 and 25 s per host step. It compares one magnetic joule in the
integrated branch and resolved bins 30 and 127 with cascade-off
controls. The retained operator frequency is
`ν=C_K sqrt(E_B/(ρ_wave V))/λ⊥`, in inverse seconds. The integrated
continuum sink gives `E_B(t)=E_B(0)/(1+ν₀t/2)²`. The resolved
bin-30 impulse redistributes along a one-way bin chain. At these
exposures finite-step work cannot reach the terminal sink. The
independent incompressible nondispersive single-branch physical
reference has zero transfer. The owner approved cascade-off for both
representations in the stationary single-active-branch scope. The
weekly report binds the signed decision and the native receipts in
`development.json`. Its frozen-isotropic control compares the realized
work with an independent endpoint-moment variance and checks native
node weights for the wave-frame equilibrium. The B10 weekly
worker diagnostic uses explicit static segment assignment and records
the stable particle keys dispatched on each worker. Its trajectory,
event and accounting comparison remains part of the regular long
workflow.

The numerical comparison uses one pitch mesh for all wave resolutions
and checks both arm histories and their contrast against the archived
B9 solution. The near-symmetric shell's harmonic difference is a
diagnostic with insufficient sensitivity for a harmonic verdict.
The report includes matched per-arm work diagnostics and an upper-variance
cost projection conditional on pooled `Var=A/N` scaling. The weekly
deadline starts before the build, and `progress.json` preserves partial
native results ahead of the final exact-matrix report.

```sh
make -C srcSEP test-b11-legacy-benchmark
/usr/bin/python3 -B srcSEP/test/run_b11_legacy_benchmark.py --amps ./amps \
  --build-revision "$(git rev-parse HEAD)" --output-dir test_output/srcSEP/b11-smoke
/usr/bin/python3 -B srcSEP/test/run_b11_legacy_benchmark.py --amps ./amps \
  --build-revision "$(git rev-parse HEAD)" --suite controls --jobs 8 \
  --output-dir test_output/srcSEP/b11-weekly
```

The B11 smoke runner now scores the accepted native B8 external source and
initial slope from the same executable and revision. The nightly run reuses the
preceding B8 raw traces; standalone smoke runs select the 48 source cases
or take an explicit `--b8-source-report /path/to/results.json`. Each storage
tests both propagation directions and line orientations, slopes −0.2, 0 and
+0.2, and one/two MPI ranks. At each cut the source replay checks
ΔE_B,j = E_B,j expm1(g_j Δt) in magnetic joules with external drive.
For the initial derivative B11 compares E_B g_int or Σ_j E_B,j g_j (J/s)
with its independently integrated shell power, using B8's certified panel
errors and the B11 quadrature allowance. Resolved runs check every bin.
The measurements apply to one active branch prepared in its own wave frame. Powered histories stay `SKIP` until the
approved bias, refusal probability and power bounds fit the complete
weekly invocation. The signed cascade disposition applies to the
stationary benchmark. Full-matrix qualification is still open.
[B11 implementation and closure criteria](../validation/physics/B11_LEGACY_PHYSICAL_BENCHMARK_PLAN.md)

### B12 paired turbulence reference

Run the independent source suite and the compiled RC control via
`make -C srcSEP test-b12-paired-models`. Set `B12_REPORT_DIR` to retain
the detailed source metrics. The stationary reference advances each
connected pitch interval in host time via `∂t H = −∂μ Jμ`, with
`Jμ = −D′ ∂μ(aH)` and `a = dt′/dt`. A link's magnetic payment is
`−V γ_A v_A p′ Jμ Δμ/2` in J/s. A evolves an independent magnetic bin
on each pitch side, resolved B evolves branch bins with their prescribed
within-bin shape, and integrated B evolves one branch total. All three
share the same pitch cut points. The suite checks initial power, the
short-time feedback coefficient, independent work and magnetic ledgers,
and conservative L/R projection. The feedback check extrapolates
`−Q/t²` to zero on two sets of cuts and repeats the fit at tighter
solver tolerance. The weekly reference requires each paired contrast
gap to exceed its shift under common pitch refinement.

The compiled checks exercise RC's frequency and B9's link rates at
matched local `P_h` on both pitch signs and branches. They verify RC
helicity and the elastic proposal's debit owner, and detect variants
with swapped helicities, doubled A frequency, a missing B9 factor
of one half, or a missing B9 wave clock. An independent cell-centred
integral predicts the initial power of RC's discrete generator. The
continuum integral measures its pitch discretization deficit. These
source probes start from field-aligned momentum. Native line-to-field
conversion is scored by the future linked path.

```sh
python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --only b12-paired-models --only b12-smoke-readiness \
  --only b12-weekly-reference --only b12-weekly-readiness \
  --output-dir test_output/srcSEP/b12
```

The readiness reports enumerate 104 bounded cases and 16 powered cases.
They check every key, units, frame, evidence scope and declared reason.
The [candidate native deck](../validation/physics/b12_native_deck.json)
uses 25 s × 96 steps at 250 m⁻³, with early audits at steps 2 and 4.
The native reader binds the deck digest and checks the schedule of each
covered case. Refusal receipts cover the entire live window for both
models. The warm-plasma and Lorentz-orbit screens characterize the
candidate seed. They supply no bound on the maximum reachable wave power.
Both paired matrices remain SKIP while the stationary Track A transaction,
native domain, paired deck and B11 shell records are pending. The long
routine runs the independent 2400 s history and the weekly prerequisite
check without a build. The 120-minute limit applies to the future
qualified native campaign.

The registered `b12-b-keyed-null` step reuses the native SEP build.
It launches `B11N01` for integrated and wave-number-resolved storage on
one and two MPI ranks. The case starts in the wave-frame isotropic
population, at 1 m⁻³, and advances two 100 s batches with the declared
smoke key. The independent keyed birth–death replay compares each
event direction, bin, endpoint and carried optical depth at both
cuts. It compares the holding reservoir against the replayed work
and separately checks `ΔK = σ v_A Δp_B` from decoded native momenta.
Each path can have finite work while the onset current vanishes.
The result file records per-process wall time, the executable, raw
artifact hashes, and the exact four-case set.

To run just the linked control with an existing configured SEP build:

```sh
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/b12_b_null.py \
  --amps ./amps --build-revision "$(git rev-parse HEAD)" \
  --output-dir test_output/srcSEP/b12-b-null
```

[B12 plan](../validation/physics/B12_PAIRED_MODEL_COMPARISON_PLAN.md)

### B12 same-condition compiled slab demonstrator

The demonstrator runs A's compiled resonant collision generator and B's
compiled legacy rate table on the same streaming proton shell. For each
representation, the live arm updates magnetic energy from the particle
pitch flux and the frozen arm holds the spectrum fixed. The driver solves
the deterministic forward equation, with any accepted pitch flux paying
the opposite particle work to the wave reservoir. It writes the histories,
spectra, energy residual, and a four-panel comparison.
It also writes `spectrum_and_rates.pdf` and `spectral_rates.csv`, with
signed log magnetic-energy change per host second on common bins. The
plot compares the first and last intervals. The CSV retains all four.
The captioned `wave_power_density.pdf` shows the absolute magnetic
variance spectrum in nT² per rad/m, with a companion
`wave_power_density.csv` at all saved cuts. The slab driver exercises
local exchange independently of the Parker-spiral AMPS host step.

```sh
python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --only b12-compiled-slab-smoke --only b12-compiled-slab-demo \
  --output-dir test_output/srcSEP/b12-slab-demo
```

Both steps run in the weekly B12 slot. The smoke compares strict and
ASan/UBSan outputs for the same 10 s exercise. Leak checks are disabled in
the sanitizer invocation because they need process tracing unavailable in
the sandbox. The full run refines pitch, speed and time on the 2,400 s case.
The nightly Table case `SEP--turbulence-model-comparison` runs the same full
case and compares it with a frozen reference
([case guide](turbulence_model_comparison/README.md)). The demonstrator
reads only the B11 benchmark fixture and the two B6 fixtures. It does not
validate B12's native-comparison deck, so changes to that deck cannot fail
either run.
[Physics, numerical method and comparison](../validation/physics/B12_STATIONARY_SLAB_DEMONSTRATOR.md)

### Phase A5 independent reference

The Python reference comparisons require NumPy, SciPy and mpmath.
The nightly runner honors `SRCSEP_A5_PYTHON` and otherwise uses
`/usr/bin/python3`, as does the standalone script. For the make target,
set `A5_PYTHON` to select a different scientific Python installation.

The development check for A5.1 builds only the finite-volume reference R.
It exercises analytic scale and exit time, conservation, the two-branch
chart measure and quadrature, frozen-bin uniformization, and the F2 wall
and domain checks. The A5.7 runner compares the independently implemented
finite-process simulator against the exact G4, G4-2, and G4-D tree laws.
It checks the depletion limit and requires the cached-rate control to
fail G4-D. The optional pilot draws the declared 8,192 replicas per case
using separate keys and writes its seed and digest record before sampling.
The owner accepted the sizing pilot counts under D9 on 2026-11-30.

The reference sampler also accepts `f2-reference BEGIN COUNT N INVERSE_H SEED`
for the §3.3 grids (16, 64, 256 and 1,024 equal-weight particles at each
of `h=1/128,1/256`), and `p1-reference BEGIN COUNT 64 256 SEED` for P1.
Its explicit seed lets the freeze manifest select independent ensembles
without reusing the sizing pilot. At fixed F2 density the represented count
per particle scales as `1/N`; the physical initial spectrum and both cut
times stay fixed. The nightly replays all nine cases as one partition and
as three unequal pieces, checking every keyed row and rejecting wrapped
replica intervals. The explicit samplers report the mean plasma-frame
particle energy change in J per proton from
`ΔE=c²(p₁−p₀)·(p₁+p₀)/(E₁+E₀)`. For the closed F2 cell, the
layout receipt records `w_tot Δ<E>+2Σ_b ΔW_b` at both cuts. The original
pilot routes retain their column layout. The short layout comparison has
no statistical verdict.

Run from the repository root with a C++11 compiler and Python with NumPy,
SciPy, and mpmath.

```sh
mkdir -p test_output/srcSEP
a5_run=$(mktemp -d test_output/srcSEP/a5-reference.XXXXXX)
g++ -std=c++11 -O2 -Wall -Wextra -Wpedantic -Werror -I. -IsrcSEP/util \
  srcSEP/util/sep_finite_wave_a5_reference.cpp \
  srcSEP/util/sep_finite_wave_a5_reference_checks.cpp \
  srcSEP/test/test_finite_wave_a5_reference.cpp -o "$a5_run/continuum"
"$a5_run/continuum" --fwe24-with-development srcSEP "$a5_run"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/compare_a5_continuum_reference.py "$a5_run"

g++ -std=c++11 -O3 -Wall -Wextra -Wpedantic -Werror -IsrcSEP/util \
  srcSEP/util/sep_finite_wave_a5_simulator.cpp \
  srcSEP/test/test_finite_wave_a5_x1.cpp -o "$a5_run/x1"
"$a5_run/x1"

g++ -std=c++11 -O3 -Wall -Wextra -Wpedantic -Werror -IsrcSEP/util \
  srcSEP/util/sep_finite_wave_a5_simulator.cpp \
  srcSEP/test/a5_reference_samples.cpp -o "$a5_run/simulator"
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/check_a5_reference_simulator.py \
  "$a5_run/simulator" "$a5_run/report" --jobs 4 --pilot
```

Omit `--pilot` for the exact-law and depletion checks alone.
`make -C srcSEP test-a5-reference` (script `test/run_a5_reference_tests.sh`)
runs these commands without the pilot, adds ASan/UBSan builds of R and X1,
and prints one `PASS`/`FAIL` verdict per check; the nightly srcSEP runner
runs it as step `a5-reference`. A5's formal
FWE24–FWE31 qualification uses the reviewed A5.9 freeze and the layouts
specified in the [A5 plan](../validation/physics/A5_CONTINUUM_CHRONOLOGY_PLAN.md).
The shared source driver scores the reviewed FWE24 R1/F2 reference once
per build and emits the historical development CSVs from that same solve.
The separate Python development comparison retains its diagnostic allowance
of 1% of the finest F2 mesh correction. The A5.9
comparison uses allowances derived from independent refinement. For R1, the
mesh comparison independently solves the backward equation
`W Σ_j κ_ij (T_i − T_j) = m_i` with zero exit time at both stops,
checks the exact scale-function hit probability and recomputes the continuum
Green integral at 40 digits. All seven stopped-orbit solutions and the
binary64 backward-solve allowance are in
`continuum-strict/r1-independent-comparison.csv`. For W1 and E1,
the standalone R solver also evolves the one-branch flux
`F = W_b κ (n_i/m_i − n_j/m_j)` and each bin's magnetic work
`dW_b/dt = −(w/2) Σ ΔE F` with stopped particles retained at both ends.
The independent Python Radau solution on each of the same two meshes checks
the stopped fraction and every normalized bin energy at three physical times.
See `continuum-strict/shared-orbit-comparison.csv`. To reproduce one
fine-grid reference, create a fresh output directory, then run
`continuum --orbit-faces FACES DIRECTORY` and
`compare_a5_continuum_reference.py DIRECTORY --orbit-faces FACES`.
The six resolutions have 16, 32, 64, 128, 256 and 512 faces on the
half-unit pitch interval, or `h = 1/32` through `1/1024`.
The shared RK5(4) stepper accepts population and magnetic-bin derivatives
with separate absolute tolerances in probability and joules. A directed
transition at constant hazard `λ` checks the analytic absorbing probability
`1 − exp(−λt)` and its magnetic payment `−ΔE [1 − exp(−λt)]/2`.
The
standalone X1 check exports all firing marks, waiting-reader identities and
rates, cell energies in magnetic J, host event times in s, rearmed depths,
final residuals and migrant position for effective seeds 0 through 7 and 64.
The contiguous seed interval exercises all four first marks.
`compare_a5_x1_sequence.py` independently replays every trajectory at
256-bit precision. First it checks the actual initial particle momenta,
bin edges and magnetic energies against the SI fixture within eight
binary64 epsilons, then starts both calculations from the identical
encoded inputs. At each firing it solves
`q_up h_up − q_down h_down = D β` and
`q_up h_up² + q_down h_down² = 2D`, applies the magnetic payment
`−w Γ u p′ Δζ / 2`, and integrates each old hazard up to the firing
before rebuilding the reader rates. It compares every coordinate within
the reference allowance of `1e-13` relative, with exact stream choices,
event identities and true zeros. The C++ reference accumulates the sum
of the four binary64 mark rates, event times and residual optical depth
in long double before rounding the reported fields. In seed 2 the fired
particle has only 0.00167 optical depth left at the cut, so independent
rounding of an absolute event time or input bin changes a significant
fraction of the comparison allowance. The per-coordinate values are saved
in `x1-comparison.csv`. For a specific campaign use
`x1 trace.csv EFFECTIVE_UINT64_SEED` and
`compare_a5_x1_sequence.py trace.csv comparison.csv --seed EFFECTIVE_UINT64_SEED`.
Both arguments use the seed after the FWE campaign transformation, in decimal.
The nightly also tests seed `2^63 + 64`, which differs from the two-event seed
64 in its high bit. These development seeds exercise the reference
ahead of the canonical FWE31 freeze. The exact-tree and
continuum comparison scripts both require
`validation/physics/a5_continuum_chronology_reference.py`. Include that
source with the A5 tests when committing them.

### Phase A5 production lattice development

The [FWE27 candidate](../validation/physics/a5_g4_statistics_candidate.json)
contains 82 event-class probability checks and eight absolute magnetic
moments from G4/G4-2 at two and four host cuts. The [independent
tree](../validation/physics/derive_a5_g4_reference.py) reads the
[stored SI inputs](../validation/physics/a5_g4_fixture.json). Over one
collision interval its exact probability update is
`P(t+dt)=exp(Q dt)P(t)`. Each material half-step multiplies transverse
momentum and magnetic energy by `exp(-H dt/2)`. Truncation depth is six
events for G4 and four for G4-2. Low-count classes and the absorbing
overflow sink are pooled. For each branch the mean of
`Y=W·1(n≤depth)` uses all 65,536 paths. Its reference standard error is
`sqrt((E[Y²]−E[Y]²)/65,536)`; the stored moments are in J and J².

```sh
/usr/bin/python3 -B srcSEP/validation/physics/derive_a5_g4_reference.py \
  --verify srcSEP/validation/physics/a5_g4_statistics_candidate.json
/usr/bin/python3 -B srcSEP/test/check_a5_g4_manifest.py SAMPLES_DIRECTORY OUTPUT.json
```

The nightly `a5-reference` step reuses its independent A5.7 paths for
this comparison. An exact receipt replay uses the versions recorded in
the candidate. FWE27's native driver and predecessor gates are separate.

`make -C srcSEP test-a5-lattice-development` runs the nightly
`a5-lattice-development` source step. To retain all readbacks in a named
location, run `sh srcSEP/test/run_a5_lattice_development.sh NEW_DIRECTORY`.
The one- and two-bin development fixtures use the approved proton orbit at
5 nT and 400 km/s, with stops at wave-frame pitches 1/4 and 3/4, and a
population initially at 1/2. The occupied lower-pitch bin contains
`3a/16` magnetic joules. The upper-pitch bin in the two-bin case contains
`a/12`, where `a = w_tot Γ u p′/2` and `w_tot = 10⁶`. The diagnostic
uses 8 and 256 faces and physical cuts at 7, 91 and 307 s.

At each node the assembler calls `PrepareSupport` and `PrepareMultiBinStep`
with one represented proton. It captures both directed rates, verifies that
both targets reach the exact adjacent nodes, and reads each target's actual
magnetic payment bin. Independent doublings of each occupied bin determine
`Q_ij,b = [q_ij(W + W_b e_b) − q_ij(W)]/W_b` in s⁻¹ J⁻¹. Doubling the full
spectrum checks `q_ij(2W) = 2q_ij(W)`. This also represents the C1 control,
whose interface rates depend on the arithmetic mean of both side
diffusivities even though each move pays just one bin.

The time-dependent directed flux is `F_ij = n_i Σ_b Q_ij,b W_b`. The
A5.1 RK5(4) stepper transfers `F_ij` between the endpoint populations and
adds `−w_tot (Γ u p′ Δζ) F_ij/2` to the traversed magnetic bin's derivative.
Absorbed particles retain their energy. The independent Python comparison
checks the closed-form rates at every development node and power within
128 binary64 epsilons, with exact zeros at the stops. For every directed
link it also checks the actual stored `Q_ij,b` used by the ODE, including
every zero cross-bin derivative, the traversed payment bin and the work
per physical proton. A SciPy Radau solve
checks the stopped fractions and all bin histories. Each case saves the
raw rate operands, magnetic energy ledger and independent differences.
Strict and ASan/UBSan builds reproduce the same CSVs. The nominal FWE25
score requires the separately reviewed A5.9 fixture and its frozen limits.

The W1/E1 temporal study runs an independent C++ FV and closed-form
lattice solver on the stored SI deck. A second integration bisects
every accepted RK5(4) step, then repeats the physical cuts using the
refined state. Its table records both endpoints, absolute changes,
accepted-step counts and the largest fine/coarse step ratio. E1 exercises
both the side-specific coefficient and the C1 arithmetic-mean control.

```sh
/usr/bin/python3 -B srcSEP/test/run_a5_orbit_temporal_study.py NEW_DIRECTORY --jobs 4
/usr/bin/python3 -B srcSEP/validation/physics/review_a5_w1_e1.py \
  --cpp-tables NEW_DIRECTORY --reference RADAU_REFERENCE.json --output NEW_REVIEW.json
```

After the fixture-specific review is accepted, obtain its hash from the
decision record. Build the readback executable and apply the same
independent scorer to each layout. A missing or stale review digest stops
the wrapper before it creates an output directory or calls the kernel.

```sh
sh srcSEP/test/run_a5_lattice_development.sh --build-reviewed NEW_BUILD
/usr/bin/python3 -B srcSEP/test/score_a5_shared_orbit_lattice.py \
  --review NEW_REVIEW.json --reviewed-sha256 "$ACCEPTED_W1_E1_REVIEW_SHA256" \
  --reference RADAU_REFERENCE.json --binary NEW_BUILD/lattice-strict --output NEW_STRICT_RESULTS
ASAN_OPTIONS=detect_leaks=0:halt_on_error=1 UBSAN_OPTIONS=halt_on_error=1 \
  /usr/bin/python3 -B srcSEP/test/score_a5_shared_orbit_lattice.py \
  --review NEW_REVIEW.json --reviewed-sha256 "$ACCEPTED_W1_E1_REVIEW_SHA256" \
  --reference RADAU_REFERENCE.json --binary NEW_BUILD/lattice-sanitized --output NEW_SANITIZED_RESULTS
```

The [W1/E1 numerical review and replay](../validation/physics/a5_reference/README.md)
is frozen. `make -C srcSEP test-a5-reviewed-lattice` runs the strict and
sanitized standalone checks. The linked `--test FWE25` callback verifies
the same immutable inputs and exercises the same A3 preparation calls.
It retains the actual signed rates, magnetic payment bins, extracted
coefficients, stopped fractions and branch histories. Each rank produces
4,880 signed rates, 2,360 ODE coefficients and 72 scored history coordinates.
The arithmetic-mean interface control is required to miss the correct
continuum while matching its own independently computed history.

The maintained routine dispatcher runs FWE25 and WKB01–WKB08 on the same
executable and MPI layout before FWE28. A missing predecessor PASS gives
FWE28 a SKIP and retains the original failing report. Selecting FWE28
alone through `test/run_tests.py` also runs its prerequisites. Whole-phase
qualification additionally requires the A5.11 predecessor comparison.

### Phase A4 shared cells

FWE17–FWE21 and FWE23 exercise private cells in which both branches share
one plasma-frame particle state and each spectral bin has one magnetic
budget. The cases cover signed transfer and Lorentz rebuilds, a shared-bin
master equation, exact small event trees, at-expiry marks, residual clock
replay, and transactional rollback. A bin stores a two-term authoritative
budget in joules and projects it once to binary64 for the rate calculation.
Each event debits one bin by half the opposite of the weighted particle
energy change. Per-particle clocks integrate the sum of reachable rates in
plasma-frame seconds. The shared-bin, drift, and weight-convergence equations
and acceptance rules are in the [A4 plan](../validation/physics/A4_SHARED_WAVES_PLAN.md).
The routine A4 cases check the independent A4.8a record and its source
digests before entering the engine. A missing or changed record yields
ERROR. To locate the same files after moving a native executable, set
`SRCSEP_FWE_A4_ROUTINE_SOURCE_DIR` to the checkout's
`srcSEP/validation/physics` directory. FWE22 alone requires the separate
A4.8b W1 qualification.

FWE20 audits the ledger of each committed K1–K3 control event using the
firing particle's key. Its witness must reach the intended scheduling error
and close both conservation ledgers. FWE23 requires the isolated branch
witnesses before scoring the combined four-mark rollback. A fixture setup
failure yields ERROR.

The near-alignment halving and stop-placement regression can run at the
shared-bin kernel level before the A4.8 freeze. It checks the positive
post-halving residual and rejects an attempted depletion beyond the
binary64 pitch rounding interval.

```sh
srcSEP/test/run_finite_wave_energy_tests.sh --shared-target
```

From the AMPS root, use a fresh evidence directory and a configured
`test/sep_reduced_front__field_line` build for MPI:

```sh
campaign=$(mktemp -d /tmp/sep-a4-results.XXXXXX)
python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build \
  --only finite-wave-energy --output-dir "$campaign/routine"
routine_ids=$(python3 -B -c 'import json; print(",".join(json.load(open("srcSEP/test/finite_wave_a4_report_layouts.json"))["native"]))')
for ranks in 1 2; do
  OMP_NUM_THREADS=1 mpiexec -n "$ranks" ./amps --tests "$routine_ids" \
    --test-output "$campaign/native-n$ranks" --test-json "$campaign/native-n$ranks.json"
done
```

**Where the A4 tests run.** The routine cases, FWE01–FWE21 and FWE23,
take well under an hour and run every night in the srcSEP runner
(`utility/nightly/runners.json`, runner `sep`): the orchestrator step
`finite-wave-energy` runs the strict and ASan/UBSan source builds (1,626 s
in the A4 closure campaign), and the step `run-tests` runs the native
cases (about 520 s per layout). Historical serial estimates for FWE22
were 76 min strict, 4 h under ASan/UBSan and 70 min per native layout.
The weekly Passion source block now reserves eight workers. On the
2026-12-04 full replay, scoring took 11 min 19 s strict and 30 min 52 s
under ASan/UBSan. The complete source block took 47 min 8 s including
builds and prechecks. Each native rank still replays the full ensemble.
FWE22 remains weekly. The nightly `run-tests` step passes
`--exclude FWE22` to `run_tests.py --all`, which refuses to exclude a
Routine ID. The weekly long routine runs FWE22 in all four layouts of the
A4 exit gate through three `MakefileTest/Table` blocks with `Tier=long`:

| Block | Layout | Ranks |
|---|---|---|
| `SEP--A4-FWE22--source` | strict, then ASan/UBSan after a strict PASS (`run_finite_wave_energy_tests.sh --extended`) | 1 |
| `SEP--A4-FWE22--native-np1` | native `test/sep_reduced_front__field_line` build in the nightly runner's configuration (MPI only, no SPICE) | 1 |
| `SEP--A4-FWE22--native-np2` | the same build on two ranks | 2 |

The native blocks build MPI-only, as the nightly srcSEP runner does, and
not with OpenMP as the A4 closure campaign's native build did. The A4 cases
give byte-identical output files in both builds (23 of 23 routine files,
2026-11-30), and the check below requires FWE22 to do the same.

Each block reads the committed W1 reference
[`../validation/physics/a4_w1_reference/`](../validation/physics/a4_w1_reference/README.md),
which `freeze_a4_w1.py --verify-qualified` checks against the qualified
header before the engine draws. Its check,
[`check_fwe22_layout.py`](check_fwe22_layout.py), requires FWE22 PASS on
every build and rank. It also requires every CSV to equal byte for byte the
strict replay of the closure campaign,
[`fwe22_closure_strict.csv`](fwe22_closure_strict.csv) (SHA-256
`1bba5dd5...d8a3`). That file is a reproducibility baseline for the A4
plan's cross-layout identity, not a physics oracle. Its self-tests are
`/usr/bin/python3 -B -m unittest srcSEP/test/test_check_fwe22_layout.py`.
To run one block by hand from a configured AMPS root:

```sh
make test_SEP--A4-FWE22--native-np1 TESTMPILAUNCH='mpirun -np'
```

FWE22 has its own target and requires independently qualified W1 reference
evidence. Run it through `make -C srcSEP test-finite-wave-energy-extended` or
select `--only finite-wave-energy-extended` without `--quick` in the
orchestrator. This step is opt-in. It runs strict first and starts the
sanitized run only after strict passes. Preserve the first FAIL or ERROR
and stop the campaign before launching a later layout.
Set `SRCSEP_FWE22_REFERENCE_DIR` to the accepted evidence directory for
FWE22, normally the committed
`srcSEP/validation/physics/a4_w1_reference`. Set
`SRCSEP_FWE22_REFERENCE_ATTEMPT` if the accepted attempt number differs
from 2, and `SRCSEP_FWE22_PYTHON` if the reference dependencies are
installed under a different Python executable.
The native and standalone callbacks hash the source and evidence files
before entering the engine. A missing or modified file yields ERROR.
For a relocated native executable, `SRCSEP_FWE22_SOURCE_DIR` can point to
the checkout's `srcSEP/validation/physics` directory.

After an accepted freeze, use the same verifier to launch each native
layout with the evidence directory and a fresh artifact directory:

```sh
/usr/bin/python3 -B srcSEP/validation/physics/freeze_a4_w1.py --verify-qualified \
  --evidence W1_EVIDENCE --qualified-header srcSEP/util/sep_finite_wave_a4_w1_frozen.h \
  --attempt 2 --run-verified mpiexec -n 1 /usr/bin/env OMP_NUM_THREADS=1 ./amps \
  --test FWE22 --test-output FRESH_MPI1_ARTIFACTS \
  --test-json FRESH_MPI1_RESULTS.json --test-junit FRESH_MPI1_RESULTS.xml
```

After the one-rank result passes, repeat with two ranks and its own artifact
directory and reports. Each native rank runs the full ensemble. Keep the
registry's default keyed seed and compare the scientific output from both
source builds and each native rank. The preflight is performed once per
frozen input set. A failed reference calibration prevents engine scoring.
See [STATUS.md](../STATUS.md) for the current result.

Compare A4 with a clean `41abac0` campaign by passing the complete source
report trees and exactly one report for each required native layout:

```sh
python3 -B srcSEP/test/compare_fwe_predecessors.py A3_SOURCE A4_SOURCE --a4 \
  --baseline-native A3_NATIVE_N1.json A3_NATIVE_N2.json \
  --candidate-native A4_NATIVE_N1.json A4_NATIVE_N2.json
```

The comparator checks every expected routine report and verdict before comparing
the FWE01–FWE16 subset. It retains numerical JSON lexemes and checks each
rank's metrics and CSV bytes. After the A4.8a freeze and the unmodified routine tests
pass, `python3 -B srcSEP/test/run_fwe_a4_mutations.py FRESH_DIRECTORY`
requires all twelve A4 defects to produce FAIL with named evidence. Native
publication and material chronology are later gates.

### FWE24 continuum reference in the linked registry

FWE24 runs the same independent R1 and F2 finite-volume calculations as its
standalone reference executable. The native callback uses rank-local state
and verifies the published seven R1 mesh tables, three F2 tables and the
invariant table. Each rank computes a SHA-256 over the sorted filenames and
the SHA-256 of their complete scientific contents. A differing digest on
an otherwise passing rank fails the MPI case. Missing or stale reference
assets are setup errors. The callback runs with the default deterministic
fixture and needs no particle or field-line initialization.

```sh
out=$(mktemp -d)
for n in 1 2; do
    mpiexec -n "$n" env OMP_NUM_THREADS=1 ./amps --test FWE24 \
        --test-output "$out/np$n" --test-json "$out/np$n.json" \
        --test-junit "$out/np$n.xml" || exit 1
done
python3 -B srcSEP/test/compare_fwe24_layouts.py \
    --native "$out/np1.json" "$out/np2.json" --output "$out/layouts.json"
```

Pass `--source STRICT_CSV_DIR SANITIZER_CSV_DIR` to include both standalone
builds in the same exact-byte comparison. Native agreement is one part of
the A5 qualification record. The clean FWE01–FWE23 regression and the
remaining new A5 cases have their own required evidence.

To check the real 250-row linked routine descriptor catalog against the
checked-in manifest without running its callbacks, use
`SRCSEP_ROUTINE_CATALOG_AMPS="$PWD/amps" python3 -B srcSEP/test/test_routine_fixtures.py`.

### FWE27 exact law of the coupled chronology

FWE27 runs the assembled `OuterStep` driver on a material tube with a
homogeneous, expanding plasma. Each plasma-time interval applies a
material half-step, the collision step and a second material half-step.
Each material half uses the closed-form particle map and updates magnetic
energy by `W_after = W_before exp(-H Δt/2)`. The driver re-rates the
particles on the mapped momenta, background and wave energies. Between
events it carries the residual optical depth of
each clock. G4 starts one proton. G4-2 starts two protons that read and
exchange energy with the same forward and backward bins.

For each preparation and each of two or four outer steps, the test
uses 65,536 independent paths. Four CSVs retain the exact-tree and
observed joint event-count probabilities, event-count marginals and
per-branch truncated magnetic moments. The statistic is
`Y = W × 1(n ≤ d)` in joules, with `d=6` for G4 and `d=4` for G4-2.
The estimator divides by all 65,536 paths. Its standard error is
`sqrt((E[Y²] − E[Y]²)/65536)`, with both moments from the independent
tree. The four cases supply 82 binomial checks and eight moment checks.
A fifth CSV audits all four marked rates per particle and the four
spectral compression readbacks at every material cut. It hashes the
terminal `(replica, n, n+, W+, W−)` records in ascending replica order,
using big-endian 64-bit words for counts and IEEE binary64 for joules.
Each rank owns a full replica ensemble and reports the effective
`TestSeed(20261129,27)`.

Every layout also writes 17 scientific CSVs under `controls/`. K8, K10
and K14 each repeat the complete four-case ensemble and must fail a
binomial class in every case. The K15 stale wave speed and doubled
compression exponent each need the specified deterministic cut detector
on all four cases, with a passing paired nominal path. The linked callback
compares the scientific hashes, seed, verdict and metric values on every
rank. The comparator reads all 22 scientific files in each layout.

Run `make -C srcSEP test-a5-g4-chronology` for the strict and ASan/UBSan
standalone builds with exact scientific replay. The weekly runner
`sep-fwe27-qualification` includes those builds and full native FWE27 on
one and two ranks. Each rank layout first requires a passing same-build
FWE24.
To compare two native layouts and both source layouts, use
`python3 -B srcSEP/test/compare_fwe24_layouts.py --case FWE27
--native NP1_RESULTS NP2_RESULTS --source STRICT_DIRECTORY SANITIZED_DIRECTORY
--output NEW_REPORT.json`. The exact fixture and its source hashes are
recorded in [the FWE27 limits](../validation/physics/a5_reference/FWE27.limits).

The nightly `A5G4N01` fixture uses keyed replica zero for each of the four
G4 preparations. It checks the single- and shared-cell rate readbacks and
magnetic compression against their independent expectations. K15 and the
doubled-compression control must fail their own check with the other
check still passing. Each rank reads the frozen inputs and publishes
its own scientific CSVs. The nightly source denominator check plants
the retained-count divisor independently. FWE29 and FWE31 require this
bounded fixture in the nightly sweep. An explicit FWE29 or FWE31
qualification request still requires full FWE27 on the same build and layout.

## Paired fresh-process native checkpoint gate

The `fresh-process-checkpoint` orchestrator step runs
`test/run_fresh_process_checkpoint_tests.py` on two MPI ranks. CP05F01, CP05F02
and CP05F03 cover the moving prescribed reduced-front Parker, Dmumu and MFP API
continuations respectively. Each case launches a write job and then a separate
resume job. Each role owns a distinct artifact directory and private PIC cwd;
only the explicitly named checkpoint/final artifacts cross the process boundary.
An ordinary single `--test CP05F01` invocation cannot establish this paired
protocol. A missing material fixture now produces structured ERROR before
allocation; it cannot qualify through an absent role or a frozen nonzero-U line.

```sh
python3 -B srcSEP/test/run_fresh_process_checkpoint_tests.py --amps ./amps --mpi-ranks 2 --output /tmp/sep-fresh-checkpoint
python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build --only fresh-process-checkpoint --output-dir /tmp/sep-fresh-checkpoint-orchestrator
```

Choose new or empty output directories. The runner retains
`summary.json` with schema `srcsep-fresh-process-checkpoint-v1`, the executable's
initial SHA-256, role exit/status/duration, child JSON reports, complete native
logs and owned working directories. Its own per-role postchecks require an
unchanged executable, zero exit and the requested native PASS. Final
`physics.expected` and `physics.resumed` files must exist and match byte for
byte. The summary is published by temporary-file rename after all selected
cases have been recorded.

The orchestrator independently reads that evidence. It requires all three case
IDs exactly once, both write/resume roles in order, integer zero exits, both
role statuses PASS, exactly the requested PASS in each child native report,
the current executable matching the initial hash, the runner's equality check,
and actual final-file byte equality. Missing/unreadable reports or final files,
SKIP, duplicate/missing cases, changed binaries and contradictory PASS labels
cannot satisfy the gate. Keep the binary and retained files available while
reading the result; a removed/replaced binary is explicitly unavailable evidence.
Harness tests damage each prerequisite independently while leaving the summary's
PASS labels intact. These synthetic fixtures test software accounting only.

An independent application of this strict reader to the retained build-8
three-case campaign also passed all three cases, including all six actual
write/resume child reports and final-byte comparisons. Its executable was pinned
outside the mutable build path with SHA-256
`049a1959918dd154e5a81d75ed7ebb18a57764f29c09c3917c81b4068f9c58eb`.
This evidence establishes that campaign's declared diagnostic API scope only.

This gate establishes the declared fresh-process diagnostic API continuation.
It does not establish a production resume CLI, output-file continuation,
MPI repartitioning, material-grid evolution, adopted four-spectrum collision
physics or native relativistic source qualification. Those require their own
input contracts and independently executed gates.

## Fixed analytic radial startup and geometry-only Parker construction

`analytic-radial` is a source suite/orchestrator step using
`test/run_analytic_radial_background_tests.sh`; its strict C++17, ASan and UBSan
gate compiles the actual shared radial helper and initialization builder. It
hashes 23 listed source inputs before compilation, after compilation and after
execution, and discards verdicts if those inputs change. Set
`SRCSEP_REPORT_DIR` to retain its JSON/JUnit reports and input-hash record.
The native `analytic-radial-native` step uses two MPI ranks through the isolated
Python runner and requires all four native cases; missing or skipped native
cases cannot satisfy this explicit gate.

| ID | Scope |
| --- | --- |
| ARB01 | A translated 3-4-5 radial direction with explicit 725 km/s speed, including invariance under a joint point/origin translation. |
| ARB02 | Independent Cartesian projection-matrix tensor, `div U=2v/r`, radial zero strain and transverse `v/r` strain. |
| ARB03 | Central differences of velocity independently recover the full tensor, with a declared displacement and dimensionless truncation/roundoff gate. |
| ARB04 | Invalid speed/origin and undefined radial positions reject without changing output; a legacy-origin/wind mismatch is rejected rather than supplying another provider. |
| ARB05 | Geometry-only Parker construction needs no invented run/source/output fields, while complete configuration validation and rejected-output atomicity remain strict. |
| ARB06 | The existing canonical background hash distinguishes adjacent representable origin/speed values and preserves physical signed-zero equivalence. |
| ARBN01 | Read-only inspection of actual generated analytic startup U and exact current/previous B/U/n agreement with the existing inverse-square density. |
| ARBN02 | Actual translated-origin/nondefault-speed Parker generator and PIC registration, followed by exact retention of arbitrary imported list U; appended fixture lines are deleted and the original registry count restored. |
| ARBN03 | A finite early history sentinel on every rank and bad later current U on only rank one (rank zero in serial) require collective whole-transaction rejection with byte-identical B/U/n arrays everywhere; every modified datum is restored afterward. |
| ARBN04 | Actual frozen run mover values and provenance are varied/restored while the background identity stays fixed; runtime mover selection and dispatch diagnostics remain untouched. |

```sh
make -C srcSEP test-analytic-radial-background-unit
python3 -B srcSEP/test/run_tests.py --suite analytic-radial --output-dir /tmp/sep-radial-source --plot none
python3 -B srcSEP/test/run_tests.py --amps ./amps --group analytic-radial-native --mpi-np 2 --output-dir /tmp/sep-radial-native --plot none
python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build --only analytic-radial --only analytic-radial-native --output-dir /tmp/sep-radial-gates
```

The recorded before-fix native run reached a clean ARBN01/ARBN02 FAIL, exit one:
startup previous B/U did not match current storage, and the configured generator
was blocked by unrelated full-runtime validation. An earlier diagnostic run
also retained that generator's fatal PIC exit/signal-handler failure; it is
failure evidence, not a clean component verdict. The corrected builder uses one
geometry validator shared by full validation and geometry construction. Source
ARB05 failed before that split and passed afterward, while INIT01–03 and the
shipped input still pass their complete configuration gates. Native after-fix
results belong to their actual executable/source manifest in
[`STATUS.md`](../STATUS.md); source passes alone do not establish native PASS.
The build-8 two-rank report now records ARB01–06 and ARBN01–04 PASS, with both
rank dispositions retained. ARBN01 inspected 4001 actual startup vertices with
zero reported velocity error; ARBN03 passed its one-rank invalid-endpoint
collective rejection, and ARBN04 preserved background identity across frozen
mover/provenance changes. The retained build-8 binary hash is given in the paired
checkpoint section above. These are the bounded fixed-background gates, not an
extension to imported/moving backgrounds or production closure.

The helper's explicit wind declaration supplies `U=v rhat` and
`G=(v/r)(I-rhat*rhat)` about the same origin. It creates no mutable background
authority or thermal profile. At native fixed-analytic startup, the whole
realization is validated before the existing `n(1 AU)=5e6 m^-3`, inverse-square
density and identical initial previous B/U/n are committed collectively. The
application background identity schema is version three: a private identity-only
run projection excludes just mover value/source, without changing the complete
run/checkpoint fingerprint or executing its canonical sentinel. Registration retains
imported U but does not infer its derivatives or previous physical epoch. These
tests do not qualify imported/moving material backgrounds, a source frame,
temperature closure, full wave physics or production collision closure. The
existing schema-6 SWCME provider selection is unchanged.

## Controlled material-tube and standard BATSRUS wave-view suites

The source suite `material-tube-kinematics` maps to
`test-material-tube-kinematics-unit` and
`test/run_material_tube_kinematics_tests.sh`. Its shared descriptor group is
`material-tube`, with MTG01–06. These checks cover pointwise Cauchy induction and
Nanson area, exact material dilation/mass/cap-side geometric conservation,
shear/translation/tilted caps, independently integrated curved-reference
geometry, the explicit nonaffine cell limitation, and atomic invalid-geometry
rejection. The `material-tube-native` orchestrator step executes those same six
value callbacks in the linked native registry; that proves packaging/execution
and does not create a PIC material-grid publication path.

The source suite `standard-batsrus-waves` maps to
`test-standard-batsrus-wave-unit` and
`test/run_standard_batsrus_wave_tests.sh`. SBW01–05 use the user-selected
standard BATSRUS producer contract: Wave1/Wave2 contain total Alfvén-wave energy
densities in the along-B/opposite-B branches, with magnetic fraction one half.
The typed view checks conversion, orientation/order, complete endpoint identity,
interpolation numerical limits and atomic rejection. It does not derive four
circular polarizations from two integrated values. SBWN01/02, group
`standard-batsrus-waves-native`, exercise controlled imported native wave buffers
and read-only ownership/rejection. They do not demonstrate a live SWMF producer,
complete imported velocity-gradient/composition contracts or full production
closure. The background fingerprint uses the adapter's single contract identity;
the Python tooling neither duplicates nor selects a different normalization.

```sh
python3 -B srcSEP/test/run_tests.py --suite material-tube-kinematics --output-dir /tmp/sep-material-source --plot none
python3 -B srcSEP/test/run_tests.py --amps ./amps --group material-tube --output-dir /tmp/sep-material-native --plot none
python3 -B srcSEP/test/run_tests.py --suite standard-batsrus-waves --output-dir /tmp/sep-batsrus-source --plot none
python3 -B srcSEP/test/run_tests.py --amps ./amps --group standard-batsrus-waves-native --mpi-np 2 --output-dir /tmp/sep-batsrus-native --plot none
python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build --only material-tube-kinematics --only material-tube-native --only standard-batsrus-waves --only standard-batsrus-waves-native --output-dir /tmp/sep-material-batsrus-gates
```

All four orchestrator steps require complete callback coverage. A source/native
SKIP or missing MTG/SBW/SBWN case becomes ERROR for its explicitly requested
gate, retaining the child's original report. Native steps use two MPI ranks and
owned cwd/output directories. Negative reader tests leave an initial SKIP and
omit the remaining cases to verify that partial or unexercised runs cannot
appear green. These tooling fixtures prove failure accounting; the actual
mathematical/native outcomes are recorded against their tested build separately.
The build-8 six-case material baseline predates the later extreme-shear
flux-precision negative control. That uncovered condition is being corrected
and revalidated within MTG06; the earlier six PASS verdicts do not qualify it.

## Actual host-step birth and analytic source-epoch gates

`analytic-shock-epoch` selects ASE01–05 and the strict/sanitized source runner
`test/run_analytic_shock_epoch_tests.sh`. Independent constant-speed and
linear-speed exponential references check radius and speed at an explicit
departure [s], arbitrary query order, atomic invalid inputs, and mixed-view
provenance rejection. ASE05 rejects unprepared/foreign/stale owners, including
different future knot tables with exactly coincident departure radius and
speed. The helper evaluates the existing trajectory law; it
neither reads PIC's mutable clock nor advances a native owner. All 13 compiled
source/header/launcher inputs are hashed before and after compilation and
execution. A source change discards the verdicts. These five value tests do
not establish that a real PIC timestep dispatches a source or moves a newborn.

HOST01–03 (`host-step-native`) address that separate integration seam, once per
production mover, using the actual `amps_time_step` → `PIC::TimeStep` → source
and mover callbacks. Each ID requires a fresh native process and exactly one
explicit input protocol with repeat one. The ordinary catalog invocation
without the protocol returns SKIP; that SKIP cannot qualify a requested host
gate. The dedicated runner supplies
`test/fixtures/host_step_smoke.json` through the versioned
`SEP_NATIVE_HOST_STEP 1` protocol. Its numerical/source controls are a declared
software diagnostic, not a selected physical thermal, guiding-center, source
frame, or observational model. The fixture uses the retained zero-origin
analytic shock law and explicitly constant source energy/pitch controls,
prescribed frozen waves and disabled wave coupling/evolution.

The native callbacks observe two actual host steps without setting or manually
advancing PIC's clock. They require pending step-start birth records, their
full first movement exactly once, matching initial Cartesian X and field-line
coordinate S, one actual clock increment per step, and completed analytic shock
geometry/ledger endpoints. Public fixture controls are restored; PIC private
first-call/statistics state is contained by process termination. The runner
also proves the existing multiple-input-ID rejection and the additive
exclusive-process repeat rejection before mesh initialization.

Each rank publishes immutable cumulative `host-step-trace-000000.json`,
`host-step-trace-000001.json`, … snapshots and normal transactional manifests.
Trace schema `srcsep-native-host-step-trace-v2` carries the sequence, compiled
counter policy, requested/completed step counts, a final-complete marker, and
the actual source/mover event records. The reader requires contiguous names,
unchanged cumulative prefixes and a complete last snapshot; early files remain
available after a fatal mover exit. It verifies every rank and first-birth
identity coverage. A real native assertion FAIL with exit one remains FAIL;
missing traces, SKIP, changed executable/input, contradictory exits and harness
errors become ERROR. Both outcomes return nonzero from the campaign.
Both the JSON fixture and the actual generated native `fixture.args` are
hashed; the strict reader also requires the latter to be the exact versioned
serialization of the former. A changed native input cannot hide behind an
unchanged higher-level fixture.

```sh
make -C srcSEP test-analytic-shock-epoch-unit
python3 -B srcSEP/test/run_tests.py --suite analytic-shock-epoch --output-dir /tmp/sep-source-epoch --plot none
python3 -B srcSEP/test/run_native_host_step_tests.py --amps ./amps --fixture srcSEP/test/fixtures/host_step_smoke.json --mpi-ranks 2 --output /tmp/sep-real-host-steps
python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build --only analytic-shock-epoch --only host-step-native --output-dir /tmp/sep-host-gates
```

The archived build-10b test-only native run reached all three real host
callbacks, completed two steps and eight first-birth moves per case, and failed
the initial X/S and completed shock-epoch assertions. It also exposed the first
fixture's repeated immutable-output name; the sequenced trace revision corrects
that harness defect without changing the physical assertions. No remote-AMR
block/timestep failure occurred in this run, so no core timestep repair is
claimed or applied. Current native results are recorded against their exact
staged binary in [`STATUS.md`](../STATUS.md); an ASE or harness PASS does not
replace the native gate. The tested native counter policy is ON; an OFF build
requires its own evidence. No full production/source-frame/thermal/material/
polarized closure or source-driven observation comparison is qualified here.

The `coefficient-radius-native` orchestrator step separately invokes
`test/run_native_coefficient_radius_tests.py`, default RADIUSN01. This uses the
tagged schema-6 native startup protocol and the reviewed complete input
template, with declared translated geometry/nondefault wind edits retained in
the manifest. It checks the actual read-only QLT1 provider against an independent
translated-radius law, distinguishes the former global-zero radius, and rejects
an imported radius with no declared origin. No host timestep/source or inferred
SWMF coordinate frame is included. Its strict reader requires native zero exit,
the exact requested PASS with zero assertions, and unchanged executable,
template and owned input hashes. `--prepare-only` is PREPARED and never PASS.
The separate `coefficient-radius-library-native` step requests RADIUSN02 through
`--case RADIUSN02` and the reviewed parallel-diffusion input template. It checks
the actual configured radius/speed-dependent library route with its declared
power-law inputs, using the provider's translated heliocentric position. Its
reader pins that selected ID and its own template hash; a RADIUSN01 result
cannot satisfy the library gate. Neither test invents an origin for imported
data whose coordinate frame is unknown.

```sh
python3 -B srcSEP/test/run_native_coefficient_radius_tests.py --amps ./amps --mpi-ranks 2 --output /tmp/sep-radius-native
python3 -B srcSEP/test/run_native_coefficient_radius_tests.py --amps ./amps --case RADIUSN02 --mpi-ranks 2 --output /tmp/sep-radius-library-native
python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build --only coefficient-radius-native --only coefficient-radius-library-native --output-dir /tmp/sep-radius-gate
```

## Bounded finite-amplitude response study checks

The source-suite alias and orchestrator step `finite-amplitude-study` invoke
`test-finite-amplitude-study-unit` and
`test/run_finite_amplitude_study_tests.sh`. This launches the 16 verbose Python
unit tests in `test_finite_amplitude_response.py`, with before/after hashes of
the listed solver/protocol/plotter/input/test closure. It does not launch the
broad study or choose physical limits. The checks cover independent exact gyro
motion/order, analytic finite-time Lorentz forcing and helicity signs, weak/full
orbit comparison, DOP853 and energy/momentum invariants, separate phase/mode
quadratures, finite-gap semantics, numerical underflow/undefined pitch, explicit
resource failures, raw-coordinate/provenance binding and portable pinned plots.

The result reader uses the actual verbose-unittest class/method IDs and
retains individual failure blocks. All 16 named checks are required; missing or
SKIP prerequisites become ERROR. A source-only success is bounded mathematical
and reproducibility evidence, not a production error budget, kinetic dispersion
qualification, adopted gap bridge or full coupled/native convergence. The
experiment's exact physical/numerical inputs and remaining domain limits are
documented in
[`FINITE_AMPLITUDE_RESPONSE_STUDY.md`](../validation/physics/FINITE_AMPLITUDE_RESPONSE_STUDY.md).

```sh
make -C srcSEP test-finite-amplitude-study-unit
python3 -B srcSEP/test/run_tests.py --suite finite-amplitude-study --output-dir /tmp/sep-finite-bounded --plot none
python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build --only finite-amplitude-study --output-dir /tmp/sep-finite-gate
```

CP03G08–10 extend `bash srcSEP/test/run_background_derivative_tests.sh` with
strict warnings, ASan and UBSan: both focused kernels and Parker follow exact
plasma-comoving ballistic characteristics for every actual provider declaration
(analytic, SWCME, reduced-front, SWMF and local evolution); material-label changes preserve the
fraction under translation/stretching; unknown frames reject; and physical
isotropic compression remains active in all three kernels. Fixed-grid controls
retain bulk convection only in the shared helper outside the srcSEP provider
contract. Unknown provider values reject. These are production-kernel manufactured tests; the
native coupled run and restart/coupling regressions remain separate gates.

## Bastille moving-front checks

The long SEP routine checks the regular oblique fast shock, then replays
the conditional material line through the exact 1 AU passage. On one
and four ranks the geometry and swept-proton tables must agree byte for
byte. The event reader checks archive provenance and coverage
separately. See the [Bastille implementation record](../validation/physics/BASTILLE_MATCHED_SHOCK_IMPLEMENTATION.md#moving-shock-geometry-and-remaining-transport-work)
for the verification commands and their scope.

The Bastille long routine checks input integrity and timing with
`bastille-coronal-inputs` and `bastille-coronal-background`.
`bastille-coronal-pb-profile` checks the finite-disk Thomson response and
the recovery of a radial density profile from calibrated pB. The
`bastille-finite-cap` and `bastille-front-projection` steps verify prescribed
cap motion, local jump and tube intersections, and the LASCO projection
operator. The `bastille-coronal-transport`, `bastille-spacecraft-observer`,
and `bastille-observer-comparison` steps cover smooth coronal transport,
moving-face and shock-passage exposure integration, and the GOES timing
audit. Each reader requires the complete case inventory. The coronal
shock and SEP event qualification require separate evidence.
[Bastille development commands](../validation/physics/README.md#bastille-day-coronal-development)

`bastille-finite-cap` also verifies a prefix-preserving Hermite continuation
with a closed-form suffix. `bastille-lasco-continuation` checks the pinned
C3 sequence, native calibration, clock, roll and common coverage offline.
The LASCO reduction and pB fixtures use system Python with NumPy and SciPy.
`bastille-lasco-rim-screen` checks finite-distance projection, reference
sensitivity and chronological ordering. The coronal transport suite also
checks anisotropic sheath deformation, a passive checkpoint rejection and
retry on multiple ranks, and the curved observer on the accepted material
mesh. `bastille-source-deck` requires INIT01–INIT03 for the shared input
contract. The linked production CLI sweep also requires PCLISC01–PCLISC03
for the matched accelerator guard and deck ownership.
`bastille-lasco-full-circle` checks periodic angular coverage and shifted
projections. `bastille-c3-independent-edges` checks the separate Gaussian
derivative method, including an analytic double rim and missing coverage.
`bastille-lasco-thomson` checks finite-disk brightness against the uniform
disk solution, a cap shell integral and the fit on training sectors.
`bastille-sheath-inventory` scores the differential mass ledger on an
oblique analytic tube and an evolved planar piston.
`bastille-candidate-piston` runs the reduced radial solver on both contact
assumptions and preserves unsupported compression samples in its ledger.
`bastille-piston-shock-readback` tests same-radius one-sided state
reconstruction and local jump residuals with an analytic gas shock and
profiles from the linked spherical piston solver.
`bastille-piston-prehistory` compares continuously evolved material at the
join with an ambient initialization control at the same boundary.
`bastille-piston-acceleration` checks that the acceleration sensitivities
preserve the fitted heights and pre-join piston trajectory.
`bastille-compression-tracks` tests independent region association and
jump diagnostics, including ambiguous or missing support.
`bastille-piston-sep` checks injection quadrature and Parker transport
on prescribed moving plasma profiles at two resolutions. Its paired test
requires the active arms to reproduce exactly when only the passive arm's
scattering changes.
`bastille-shock-resolvent` compares the shared tube solver with the
constant-coefficient shock resolvent and detects an under-resolved shock
cell even when its number and energy ledgers close.
`bastille-planar-mhd` checks conservative planar fast shocks and a moving
material contact. `bastille-piston-cap-columns` checks cap geometry and
integrates independent angular piston histories.
`bastille-particle-branches` verifies a shared checkpoint, partial exposures,
closed number and energy ledgers, and cohort superposition at 30- and
15-second steps in a controlled tube.
`bastille-curved-particle-branches` exercises the branch protocol with
curved moving volumes and spacecraft sampling through a shock passage.
`bastille-radio-ips` verifies repeated Wind/WAVES sample handling and native
Nagoya scintillation fill values on offline reader fixtures.
`bastille-radio-density` checks the plasma-frequency formula, receiver clock
conversion, frequency coverage and separate treatment of the second burst.
`bastille-independent-reconstruction` checks offline catalogue pairing,
archive extent and clock accounting, and native radio time and density bounds.
`bastille-external-constraints` checks Cassini per-channel receive time,
bounded archive reads, and the piston-density brightness projection.
`bastille-dual-radio-geometry` tests the differential vacuum light-time
bounds and shared receiver coverage while preserving gaps.
`bastille-finite-age-return` scores constant-coefficient first-hit probabilities
against the finite-time analytic law. The observer comparison step checks
energy coverage and count folding over energy, pitch and live time.
[Stream A–D commands and scope](../validation/physics/BASTILLE_ABCD_DEVELOPMENT.md)

The observer tests include a translating bent tube, non-nested faces and
a spacecraft radius that crosses the same physical barrier twice inside
a step. The comparison fixtures also check unqualified time tags, archive
fills and response changes during a live exposure.
[Bastille detector test commands](../validation/physics/README.md#bastille-day-curved-detector-and-archive-exposure-inventory)

## Standalone core integration, stages 0–4

`test-standalone-integration-unit` is a prerequisite of `test` and
`test-controlled-analytical`. It runs SINT01–07, SINT07R and SINT10–16 through
production core/adapter/geometry/transport code in an owned temporary source
snapshot. It emits individual JSON/JUnit results, exact commands and input
hashes; strict warnings are errors. `--sanitizers` adds ASan/UBSan to the new
adapter and numerical paths. Fixed statistical seeds, sample counts and
acceptance bounds are in the source and retained logs. LeakSanitizer is not
claimed in a ptrace-managed environment.

`test-standalone-integration-native` requires a clean matching configured
field-line archive selected with `AMPS_FIELD_LINE_NATIVE_BUILD`. Its actual
MPI 1-/4-rank fixture exercises SINT08/09, SINT13N and SINT14N–16N. Every
requested rank count/mode must finish. Startup errors, missing cases, stale
objects and compile failures produce ERROR. No MPI dependency substitute is
accepted. Native testing uses manufactured initial ions and a conditioned
MFP no-event path; existing FTED/FTEM suites independently test scattering,
hazard distributions and conservation. It introduces no production source.

```sh
python3 srcSEP/test/run_tests.py --suite standalone-integration \
  --output-dir /tmp/sep-pure-FRESH --plot none
python3 srcSEP/test/run_tests.py --suite standalone-integration-native \
  --amps-source /path/to/matching/configured/AMPS \
  --output-dir /tmp/sep-native-FRESH --plot none
```

Both suites retain per-case compatibility reports for the existing source
runner, while command/hash files live in owned child directories. The shared
registry names are `CORE-SEP-STANDALONE-INTEGRATION-001` and
`CORE-SEP-STANDALONE-NATIVE-001`; the latter requires the declared
`native-field-line` capability. The application orchestrator steps are
`standalone-core-integration` and `standalone-core-native`, with readers that
require the complete stable ID list. A missing/partial child report cannot
become PASS. Optional capability SKIPs are never native qualification.

SINT20 checks the original net proton rate and the matched supply kernel
against a constant upstream shock patch with an independent relativistic
speed reference. It also checks the incident-energy screen, interval
ownership and rollback by evaluating accepted and rejected candidates from
the same immutable ledger. The reference patch is manufactured for software
verification.

The bounded evidence and known full-volume prerequisite timeout are recorded
in [STANDALONE_INTEGRATION_STATUS.md](../validation/STANDALONE_INTEGRATION_STATUS.md).
Moving restart and AMPS–BATS-R-US coupling remain their separate later-stage
gates; historical runs are not attributed to this source snapshot.
## Moving material checkpoint verification (roadmap stage 7)

The prescribed reduced-core consumer uses checkpoint schema 5. The tests
exercise production material ownership, particle histories, source ledgers,
collective output and segment exposure. They do not promote a frozen-line
analytical fixture or a live-wave subsystem to production qualification.

| ID | Required native check |
| --- | --- |
| MCP01–03 | Parker/Dmumu/MFP: independent continuous, write and fresh-resume jobs on MPI 1, 2, 4 and 8 |
| MCP04–06 | The same movers with MPI ownership changed 1→8 and 8→1 |
| MCP07 | Corrupt-file collective rejection on MPI 1 and 8 with no publication/counter mutation |
| MCP08 | Actual production population-controller reduction of a mixed cooled/fresh source, preserving immutable birth energy as a seventh moment |
| MCP09–11 | Each mover resumes a later save with changed segment count, then advances through the next output |
| MCP12 | Last-rank rejection after a valid nonempty detached replacement is prepared; no live pointer/state/counter changes, then an ordinary retry succeeds |

MCP08 is in `run_native_standalone_integration.py`; the other IDs form
`run_material_checkpoint_tests.py`'s complete 58-job campaign. Every resume
requires nonempty, unique particle identities. Same-decomposition final images
are byte-exact. Changed-MPI comparisons retain every history byte and exact
exposure; only six-decimal native text serialization has its justified 2e-6
comparison bound. SI number, birth-energy and signed current-energy balances
retain their separate 1e-10 bound. No numerical tolerance is enlarged after a
failed run. Unmeasured segments and measured vacuum remain distinct.

Use a freshly configured, clean `test/sep_reduced_front__field_line` native
build, which has the core source's physical proton mass and registered mover
dispatch. The runner audits all PIC-header consumers; selected movers being
fresh is insufficient when another object can supply an old inline pool method.

```sh
make -C srcSEP test-material-checkpoint-unit
make -C srcSEP test-material-checkpoint-native \
  NATIVE_BUILD_ROOT=/path/to/configured/AMPS \
  MATERIAL_CHECKPOINT_OUTPUT=/path/to/FRESH/material-evidence
```

For a site that launches MPI externally, preserve the prepared commands and
record **actual** return codes in each `process-result.json`; missing/crashed
jobs cannot pass. Preparation alone is not execution evidence:

```sh
python3 srcSEP/test/run_native_standalone_integration.py \
  --build-root /path/to/configured/AMPS --ranks 1 2 4 8 \
  --output-dir /path/to/FRESH/native --prepare-only
python3 srcSEP/test/run_material_checkpoint_tests.py \
  --native-prepared /path/to/FRESH/native/prepared.json \
  --output /path/to/FRESH/material --prepare-only
# Execute prepared jobs in dependency order; prepare the isolated CRC control
# after its writer succeeds, using --prepare-corruption. Then collect:
python3 srcSEP/test/run_material_checkpoint_tests.py \
  --output /path/to/FRESH/material --collect
```

The shared test registry exposes `CORE-SEP-MATERIAL-CHECKPOINT-001`; the
application orchestrator exposes `material-checkpoint-native`. Both require
the complete mover/role/decomposition catalog and import individual failures.
`test-material-checkpoint-unit` is a routine `test` prerequisite. Its isolated
negative controls detect changed birth/work accounts, missing/duplicate
histories, wrong/global sampling denominators, missing/deadline/failed process
receipts and changed source identities; four dependency controls detect stale
headers and cross-build PIC authority. These controls are software checks,
not substitute native evidence.

Full-driver CLI restart is additionally checked after a complete physical
step: save at 45 and resume to the same intended 64 steps, with fixed dt 300 s.
The 64-step two-/four-thread worker checks do not complete the separate
400-step production output gate. Current executed results, source snapshots,
and the repaired legacy-fixture initialization are recorded in
[the status report](../validation/STANDALONE_INTEGRATION_STATUS.md).

### Complete material, operator and threaded continuation gate

`test-stage7-checkpoint-native` runs a fixed catalog of **44 real MPI jobs**.
CP05C01–05 are five two-rank material routines; CP05F01–03 have independent
two-rank write/resume roles. Both use the real host step, explicit reduced
event/startup deck, fixed dt 300 s, a nonempty accelerated source population,
and prescribed scattering. MFP continuation must observe a physical scattering
event. The existing malformed-checkpoint, hazard, Cartesian and flux-owner
assertions remain mandatory.

CP05O01–05 and CP05OF01–03 retain the old wave/codec assertions in a separate
native executable. They advance isolated operators and serialization records,
never particles or the host on a frozen nonzero-U line. They qualify codec and
operator state only. No production material-owner guard is bypassed. MCP13
requires a bare material case to exit 2 with a native ERROR report rather than
abort without output.

Material checkpoint records are serialized in immutable-particle-ID order.
Worker arrival and native allocation order carry no physical information in
this keyed model. Every complete normalized history record remains exact;
geometry, samples and ledgers are still compared in full. CP05C01–03 reverse
actual segment lists and require an unchanged complete image, restoring both
link directions before subsequent host steps. MFP requires at least one
multi-record segment. The fixed-line shared-stream operator codec retains its
semantic list order. This is canonical serialization, not a tolerance or a
partial-record comparison.

TCR01–03 run each production mover continuously and through a separate-process
save at step 45/resume to step 64, with two and four actual worker threads.
Dmumu additionally runs on eight MPI ranks with four workers per rank. Final
checkpoints must match byte for byte and every fixed-step number, birth-energy
and signed current-energy ledger must satisfy the unchanged 1e-10 bound.
These short restart tests supplement the separate 400-step output campaign.

```sh
AMPS_FIELD_LINE_NATIVE_BUILD=/path/to/base \
AMPS_FIELD_LINE_THREAD2_BUILD=/path/to/thread2 \
AMPS_FIELD_LINE_THREAD4_BUILD=/path/to/thread4 \
make -C srcSEP test-stage7-checkpoint-native \
  STAGE7_CHECKPOINT_OUTPUT=/path/to/FRESH/stage7
```

Before any job starts, the build-identity gate requires every generated
`build/main` checkpoint source (`main.cpp`, `physics_checkpoint.cpp/.h`,
`util/sep_checkpoint_native_validation.cpp/.h`) to equal the checked-out
`srcSEP` file byte for byte after removing **only** exact
`utility/CheckMacro.pl` guard blocks (`#ifndef M` / `#error "AMPS: M is used
in a preprocessor expression but is not defined"` / `#endif` between the
`AMPS_CHECKMACRO_BEGIN/END` markers, one indentation and newline style per
block). These blocks can only stop compilation; nothing else is normalized,
and marker text anywhere else, or in the checked-out file, is an ERROR. Raw
equality made the gate fail on every default, CheckMacro-on build, so the
nightly never started this campaign (2026-11-22 onwards). The nightly step
`stage7-generated-source-identity` runs the controls in
`test_stage7_generated_source_identity.py`, including the real CheckMacro.pl
output for the five files.

Known nightly limitation: the nightly `stage7-checkpoint-native` step passes
only `--build-root .`. Without `--thread-build2/--thread-build4` (or the
environment variables above) preparation stops with "supply both actual
two- and four-thread builds", so the 44-job campaign, including the MCP13
refusal control, remains unavailable (ERROR) there until those builds are
provided. The identity fix removes the first blocker only.

The `physics-checkpoint-native` Python **suite** alias selects this maintained
gate. The obsolete bare-group orchestrator launch is replaced by
`stage7-checkpoint-native`, preserving every CP05C/F assertion. The shared
registry exposes all 20 logical IDs through `CORE-SEP-STAGE7-CHECKPOINT-001`.
The collector requires the complete role/thread/rank catalog, actual process
receipts, matching source/helper/archive/executable hashes and all native
reports. Missing evidence is ERROR; an evaluated numerical mismatch is FAIL.
`--prepare-only` and `--collect` support externally launched MPI, using each
job's explicit `argv`, `cwd` and dependency list. Preparation is not a pass.

Material fixture requests use the existing test-input channel, with a strict
`SEP_CHECKPOINT_FRESH_PROCESS 2` header followed by quoted `role`, `prefix`,
`startup_input` and `event` values in that order. Paths are absolute. Routine
cases use role `routine`; fresh cases use `write`/`resume`. Operator-only roles
retain protocol 1. The helper supplies the reviewed verification clock and
source/coefficient settings before normal allocation; production defaults do
not change. The material request requires actual reduced ownership, and its
results report material epochs and physical dt.

MCP12's callback receives only staged object counts. It may reject preparation
but cannot publish or modify a replacement. It is rejected in production run
purpose, has no CLI/environment hook, and must not call MPI because another
rank can fail before reaching it. The normal collective agreement discards all
detached replacements before returning the failure. The test checks complete
state equality, caller counters and actual live vertex/segment pointers, then
loads the same valid file normally.

# Reduced source and return-boundary verification

The maintained standalone core suite includes SINT17–SINT24 for source
configuration, the DSA number Jacobian, actual-epoch offset intersections,
proton/tube flux, outward pitch support and analytic first-passage laws.
`make test-standalone-integration-unit` retains strict warning and structured
failure propagation. SINT23 includes independent stationary and moving-front
first-passage CDFs. It also compares surviving Parker pulse weight in finite
detector cells with the integral of the exact absorbed Gaussian, for three
relative drift signs and two launch offsets. The joint Bernstein bounds
account for 36 comparisons. The endpoint-only control exposes missed
returns between sampled endpoints. These local constant-coefficient
checks exercise the existing absorbing mode. SINT26 checks the exact rotation-axis background shortcut
against off-axis dipole/wind identities while preserving every primitive
validity check. SINT27 grades the core's exact parallel RH bracket selection
against independent gas-dynamic identities, including transverse-flow controls
that retain the general scan. No reference regeneration or relaxed tolerance is used.
SINT28 adds exact closed-endpoint MFP clock checks over 4096 fixed-key numerical
durations/early scatters, plus absorbed-clock and no-later-noise controls.
SINT29 checks 64 constant-flow trajectories with short final numerical
intervals against independent endpoints at the unchanged 1-mm tolerance.
It is a positive stress check, not a reproduction of the long MFP failure.
SINT30 retains the exact iteration-84 one-/four-rank trajectory failure and
compares the corrected endpoint against an independent, converged midpoint
oracle. The original position tolerance, maximum numerical step and work
bound remain fixed; only the internal endpoint partition changes.

SINT25N–SINT32N extend the linked native fixture to actual net-source births,
all three movers, signed energy/number ledgers, labelled manufactured monoenergy,
zero efficiency, atomic rejection and finite-front disconnection. The fixture
also rejects a low-energy band with no outward escape: dropping those proposals
would silently change the specified net rate. It
checks actual output metadata against the core apex at a non-cadence epoch,
and checks serialized nanotesla against the native tesla-valued record. It
joins every native destination list after direct dispatch and performs the
production MPI exchange before closing the source window. A separate complete application run
is required to qualify the PIC::TimeStep driver and output sampling sequence.

The native runner supports `--prepare-only` to compile/hash and list launch
jobs when an environment restricts MPI inside Python subprocesses. Preparation
produces no test PASS. Execute every listed real MPI job, retain each process's
actual return code in `process-result.json`, then invoke the same runner/output/
rank selection with `--collect`. Collection checks unchanged source/binary
hashes and complete native results. Missing logs, return codes or case IDs are
ERROR. Ordinary environments should use the default direct runner workflow.

The complete-driver stage-6 gate also has a maintained evidence checker:

```sh
make -C srcSEP test-standalone-integration-application EVIDENCE_DIR=/path/to/application-campaign
```

The campaign directory must contain `launch-plan.json`, `build-sha256.json`,
the immutable executable, and one `parker/`, `fte-dmumu/`, `fte-mfp/` directory
with actual `process-result.json` receipts and `application.rank0.log` output.
SAPP01–03 require all 400 physical 300-s steps, the complete sampling output,
segment lifetimes reconstructed independently from topology commits, active
background metadata, and number/birth/current-energy balances recomputed from
printed measures at the original 1e-10 relative bound. It requires identical
source histories across movers. Missing output, crashes or modified executable/
inputs remain ERROR/FAIL; partial campaigns cannot satisfy the gate. The checker
writes `verified-results.json` and `junit.xml` beside the retained launch evidence.
The same Make target runs eleven negative controls against isolated copies of the
completed output. Wrong physical clocks/cadence, a lost step, broken birth
energy, altered segment dt, inactive shock metadata, nonfinite active fields,
changed executable/source identities and missing/failed process receipts must all be
rejected. Those deliberate corruptions are audit tests, not new simulations.
The gate verifies every recorded source/header/archive hash as well as the
executable and physical inputs; old output cannot certify a changed checkout.

These tests quantify software/numerical behavior for the declared synthetic
event. A manufactured release distance is not a production SEP calibration,
and passing an unsupported-mode rejection is not downstream qualification.


### Shared material contract: stages 10–11

MBC01–20 test exact profile admission, immutable SI/HCI identity and coverage,
explicit species/EOS and all nine derivative entries, canonical samples and
trajectories, local shock limits, descriptor round-trip/rejection and failed
publication rollback. The independent radial trajectory check integrates the
actual accelerating Parker wind; it does not assume constant solar-wind speed.
The metadata controls distinguish an absent geometry generation from the valid
initial value zero; the actual native fixture also checks geometry registration
ownership before permitting publication, without renumbering PIC geometry.
No additional backend, downstream volume or partial physical step is admitted.

The neutral material trajectory has the same Parker-exterior region contract
as a material state query. MBC18 rejects actual open/closed PFSS points, a
zero-duration PFSS query, a verified reverse-time crossing from the Parker
exterior into the PFSS corona, and a foreign adapter descriptor. The wrapper
checks every canonical primitive used by the existing RK controller and its
accepted endpoint; it does not infer that endpoint membership proves the
whole path qualified. Its positive trajectory remains bitwise equal to the
legacy diagnostic mover and satisfies the unchanged independent flight-time
oracle. The generic diagnostic `MoveVertex` API remains available under its
existing broader core-query contract.

MBC02 also exercises the detached Stage 12 SWCME1D interval against its actual
core event. It checks the thermodynamic basis, Cartesian derivatives, parcel
map, local fast-shock limits, radial/time coverage, identity, and rejection of
native binding or a sheath-volume query. The independent physics oracle lives
with the SWCME owner. Its ten cases are individually selectable as
`MAT1D01`–`MAT1D10` and are included alongside the four R1 cases in the existing
bounded SWCME routine. The global extended registry uses IDs
`SWCME-MAT1D01`–`SWCME-MAT1D10`.

```sh
python3 src/models/swcme/test/run_tests.py --group MATERIAL1D --output-dir /tmp/sep-stage12-upstream
```

```sh
make -C srcSEP test-material-background-unit
python3 -B srcSEP/test/run_tests.py --suite material-background --plot none --output-dir /tmp/sep-material-suite
python3 -B srcSEP/test/run_material_background_tests.py --sanitizers --output-dir /tmp/sep-material-asan
python3 -B tools/sep_test_orchestrator.py --app srcsep --skip-build --only material-background --output-dir /tmp/sep-material-orchestrated
python3 -B src/test/run_tests.py --config test/qualification-machine/passion.json --test CORE-SEP-MATERIAL-BACKGROUND-001 --output-dir /tmp/sep-material-shared
```

Use fresh output directories. The maintained runner builds actual canonical
libraries in isolation, enforces `-Werror`, hashes compiled inputs and rejects
changed inputs. It records actual assertion counts, per-case durations, reference residuals,
unchanged tolerances and source configuration in JSON/JUnit; missing build/output is
ERROR for every required case and exits nonzero. Existing evidence is immutable.
The orchestrator self-tests also exercise malformed/missing catalogs, retained
FAIL/ERROR statuses, actual compiler failure and output-directory reuse.
This suite is a prerequisite of routine `test`/`test-controlled-analytical` and
belongs to the shared **extended** campaign. It is not selected by smoke alone.
Native MPI, full output windows and restart/thread gates remain separately
required; source assertions never substitute for them. See the
[qualification record](../validation/STAGE11_MATERIAL_BACKGROUND_CONTRACT.md).

CV01 provenance hashes the canonical shared transport implementation at
`src/models/sep_common/sep_transport_common.cpp`, alongside the actual focused
transport kernel. A missing source remains an error; the former application-local
path cannot silently stand in for that relocated production implementation.
The relocation gate likewise requires the complete six-root canonical include
contract in both source and copied build layouts. Its expectation includes the
shared transport, SWCME, both CME libraries, shared front and generic input
owners; extra or omitted roots fail the exact comparison.

SCOPE02 distinguishes the authoritative one-dimensional field-line coordinate
from PIC's derived Cartesian position cache. `CommitAndAttach` must project the
exact committed coordinate on the particle's own immutable line and commit that
SI position to the same particle; it must not add a separate solar-wind
displacement or perform an independent Cartesian advance. Motion of the line's
vertices already enters this view through the geometry projection, so adding
`U*dt` again would double-count that motion. `check_field_line_position_contract.py` permits
exactly that one projection/commit across the seven audited advance units and
rejects additional position accesses, pointer escapes, changed coordinates or
owners, extra writers and geometry mutation. Its fifteen in-memory negative
controls run as part of `make -C srcSEP test-field-line-scope-unit`; the existing
Boris, perpendicular-diffusion and AMR-list bans remain enforced. These are source
contract controls, not numerical physics evidence. Native SINT08 independently
checks the actual stored Cartesian view against `GetCartesian` after movement
and remains required on the declared MPI decompositions.

### Isolated Routine initialization and material fixture ownership

`make test`, `make test-native-amps-validation`, `make test-mpi`, and the
maintained Python `--routine` entry use `routine_fixtures.py`. The native
`amps --all-tests` CLI retains its existing selection and startup semantics.
The maintained dispatcher reads the actual compiled catalog and requires all
reviewed Routine IDs, including their initialization, seed/repeat,
isolation and tag metadata. Each case receives its declared startup protocol.
CV01–CV12 and IV01–IV05 execute their registered comparisons. The Extended
scalar IV06 diagnostic stays available via `--validation-case IV06` and the
`--all` portfolio, and its result carries its diagnostic scope. Missing fixtures, changed
metadata, duplicate/foreign reports, contradictory child exits and incomplete
role groups are ERROR. Native SKIP remains visible and makes this required
aggregate unsuccessful. Extended cases remain separate explicit campaigns.
The existing `--all` orchestrator surface reuses these Routine results and
continues through **every Extended descriptor** in its existing independent
workflow; it is never replaced with `--routine`. Selected CP05C01–CP05C05 reuse
the same reviewed hashed source/event protocol through the existing Python
`--test` and Make `test-case` interfaces. An explicit native role manifest still
selects the raw native path.

Examples (the linked executable is reused):

```sh
python3 test/run_tests.py --amps ../amps --routine --plot none
make test JSON=/absolute/results.json JUNIT=/absolute/results.xml
make test-case CASE=BIRTHN01
python3 test/run_tests.py --amps ../amps --test BIRTHN01 --plot none
python3 test/run_tests.py --amps ../amps --group birth-window-native --mpi-np 2 --plot none
```

`make test-case CASE=BIRTHN01` and the maintained single-ID selector execute
that ID's complete reviewed operator/control roles. An explicitly forwarded
native `--test-input` retains the raw role-protocol path. Birth roles default
to two MPI ranks, including the real BIRTHN05 migration check. Other native
cases retain the requested/default rank count. Every repeated Birth experiment
uses fresh complete role processes and the existing shared case/replicate seed
law. The context remains bound through registry seed-report stamping, so actual
streams and reported case seeds agree. Physical startup dt is unchanged within
every process. A raw repeated role or multiselection is an explicit error.

JSON/JUNIT Make destinations and Python `--report-json`/`--report-junit` export
the same authoritative aggregate. Repeating an entry retains fresh nested raw
case directories instead of replacing earlier native evidence. The parsed
fixture declaration is saved and hash-bound throughout execution; a changed
manifest blocks dependent callbacks and invalidates every required aggregate
record while preserving raw child reports. Fixture arguments cannot override
the selected callback, hashed input or report destinations. Software boundary
and negative protocol tests exercise these failure paths without pretending
their labelled fake reports are model calculations. They are prerequisites of
`test-python-runner-unit` and therefore of `make test`.

`NativeStorage` preserves the existing initialization enum values and appends a
separate allocation capability. It means native buffers exist; it does not
claim a production particle snapshot, a material map, or the absence of
particle allocation inside a diagnostic. SOURCE02, for example, initializes a
real thermal population under its own tested contract. PNW's explicit
snapshot-only tag requests actual SWCME primitive export and spectral storage.
The orchestrator selects `--shock-model swcme1d` explicitly. Wave inertia uses
actual exported composition/mass density and magnetic/plasma data, rather
than the unconsumed energetic SEP source mass/charge. Production and all other
source hosts retain their original species checks and tolerances. This is
snapshot/export evidence, not admission of SWCME1D material transport.

FTE01 and PARKER01 explicitly select analytical startup and install their
existing manufactured fields before their own production particle preflight.
All three components of U vanish at every centerline vertex, so the exact
centerline material map is the identity. PARKER01 still supplies its full
nonzero transverse velocity-gradient tensor: zero centerline U does not imply
zero divergence or zero adiabatic momentum change. Scoped detached native
lines preserve and restore the exact original owner, pointers, buffers,
geometry and sampling vectors. Negative controls reject nonzero centerline
flow and a foreign registered owner. Provider names, scalar U-dot-B and an
ownership flag cannot substitute for this physical declaration.

BIRTHN01–05 are process-owned frozen-departure operator experiments. Every
role initializes the same fixed physical timestep of .01 s. Actual scheduled
births consume the existing .0025-s first-move remainder; the direct control
calls the existing diagnostic operator with that duration, and the full-step
negative control uses .01 s. These are native operator calls, not shorter
physical host steps or fractional sampling. All roles start with the same
curved Parker realization and publish the same completed full-step material
map. BIRTHN06 instead uses the qualified reduced source/checkpoint host with
its original fixed timestep, genuine injection/ledgers and preserved sampling
contract. The diagnostic role's operator duration and physical clock are
reported separately and truthfully; these tests do not introduce new source
physics or dense-time material transport equations.

After real material publication, restoring an obsolete fixed R0 source
namespace or snapshot over R1 would be invalid. The single-process-owned
protocol validates its final source, clock, geometry and immutable snapshot
before it exits. A fresh empty material source namespace is prepared and
independently validated before any diagnostic birth; existing counters or live
particles cannot be relabeled. Other native callbacks retain exact restoration
and failure propagation. The unsupported generic analytical checkpoint guard
remains intact; BIRTHN06 uses the actual supported reduced source owner. No
production guard or numerical acceptance limit is relaxed by these fixture
boundaries.

## Solar Orbiter qualification

Run the controlled reference and compiled two-frame collision tests with

```sh
make -C srcSEP test-solar-orbiter-qualification test-solar-orbiter-onset test-b9-legacy-exchange
srcSEP/test/run_all_test.sh --skip-build --only solar-orbiter-qualification --only solar-orbiter-onset --only b9-legacy-exchange
```

The following nightly source steps exercise finite-time scattering. Each
entry in the test output must appear once. The two compiled suites use
strict and ASan/UBSan builds.

```sh
srcSEP/test/run_all_test.sh --skip-build --only solar-orbiter-marked-history \
  --only solar-orbiter-pitch-exit --only solar-orbiter-joint-continuum
```

* **Marked histories.** With a common plasma-frame phase point, the next
  collision time solves `∫ Σr dt = −ln U`, and each link is selected with
  probability `r/Σr`. Independently reconstruct the rates, two successive
  marks, particle phase and signed bin work for 128 fixed keys. In the live
  arm the second host interval uses the actually published magnetic energy.
  Compiled faults preserve either an old hazard or an old published wave bin.
  The suite also reconstructs a counterexample for the two-wave off-grid
  rule. Two alternating native nodes have a contracting return map with
  derivative 0.9738136. Their nearest-link rates grow while the competing
  rates stay finite. There is positive probability of infinitely many jumps
  in finite plasma time. The strict and sanitized probes reproduce the
  conditional destination, waiting-time and competing-mark probability for
  96 pairs. `knot-intersection.json` compares both builds with an independent
  80-decimal calculation. This diagnostic leaves the two-branch finite-time
  generator unqualified. [Derivation, scope and reproduction](../validation/physics/SOLAR_ORBITER_TWO_FRAME_KNOT_WITNESS.md)
* **First exit.** Prescribe an SI spectrum that yields constant diffusion
  in the selected wave frame. Convert the compiled host rates to that clock
  and stop the diagnostic at either end of a fixed pitch interval. Compare
  the survival curve from the compiled links with the absorbing heat equation
  at four times, varying the grid from 16 to 128 links. A planted midpoint
  substitution tests sensitivity to the actual off-grid starting pitch.
* **Single-branch initialization.** Run `make -C srcSEP
  test-solar-orbiter-single-branch` from the checkout root. In a frozen,
  homogeneous 250 SEP/m³ shell, initialize every pitch dual volume on the
  native grid and keep the inaccessible gap population stationary. For a
  fixed primed speed, integrate the host density
  `H(μ) ∝ (1+εμ) γ_A (1+v_A v′ μ/c²)` over each volume. The distinct
  discrete isotropic equilibrium has mass proportional to
  `dual_width/(E′/E_plasma)` at each node. Check its linkwise detailed
  balance, and bound the work attributable to replacing it by the exact
  physical cell integrals on asymmetric cells. Apply the 100 s backward
  semigroup of the compiled generator to pitch to obtain branch magnetic
  work `−Σw γ_A v_A p′ [E(μ_t)−μ_0]/2`. Compare the linear preparation
  at three pitch spacings with the independently refined B11 solver.
  A separate sparse isotropic preparation must exceed the work allowance.
  The initializer and the verdict apply to one populated wave branch.
* **Joint continuum.** On a frozen, homogeneous slab evolve one plasma
  population in the two primed energy coordinates. A collision keeps the
  energy in its firing frame fixed. Signed work by branch, the wave-frame
  onset, a one-populated-branch limit and a mirror test check the operator.
  The receipt distinguishes the regression tolerance from the tighter
  uncertainty required to use its histories for model qualification.
* **Joint live reference.** `test-solar-orbiter-joint-live` integrates each
  branch's flux separately inside every physical spectral bin. For each
  host step it holds the waves fixed while particles evolve, accumulates
  `ΔE_B = −ΔK_particle/2` for each recipient, and publishes the candidate
  spectra together if every bin can pay. The independently decoded particle
  energy and parallel impulse check the signed receipts. An externally held
  spectrum provides the frozen comparison at the identical host step.
  A control with one populated branch checks work against B11. Use the
  Python test's `--pilot` option for the three-grid 100 s comparison.

For spatial sizing at the actual 50 s host interval, run
`/usr/bin/python3 -B srcSEP/test/test_solar_orbiter_joint_live.py --refine-space NEW_DIRECTORY`.
From a common initial shell both arms make the same first step. The
second step starts with the same particle population and published versus
fixed waves. Record the signed 100 s kinetic-work difference, its independent
per-bin magnetic payment and its variation under mesh refinement and
wall translations. To diagnose full-window budget refusals, run
`/usr/bin/python3 -B srcSEP/test/compare_solar_orbiter_refused_bins.py PILOT.json --output NEW_DIRECTORY`.
It matches every refused replica to its deterministic bin, branch and host
cut and records the stored, requested and final magnetic joules on each
reference mesh. These optional studies use the controlled slab without
spacecraft data.

**Manual sizing.** To measure finite-particle scatter and infeasible
debits, run the pilot with the probe produced by the onset target. The
following uses a fresh output directory. The early case uses 250 SEP/m³,
four keys per arm and 3, 15 or 60 representatives per phase-space
stratum. Repeat with a 25 or 12.5 s host interval to study step sensitivity.
Record each attempted replica. A refused publication gives a nonzero
exit and preserves its cut, branch, bin and requested magnetic joules
in the report. Frozen particles keep scattering while an external
reservoir holds both spectra fixed.

At fixed particle state the generator exposes the mark rate `r_m` and
the magnetic payment `e_m = −w ΔK_m/2`. The pilot also records the
sum of `residence_time * sum(r_m * e_m)` for each branch, including
the time after the last collision. For complete, unselected fixed-time
histories its expectation equals the mean realized magnetic work. Its
sampling uncertainty can be much smaller. Compare the two estimates and
the independent continuum history separately. The live energy ledger uses
only realized marks. If any replica refuses publication, the pilot retains
the first refused cut and omits that group's ensemble mean.

Add `--retain-bin-ledger` to archive each bin's initial magnetic energy,
cumulative signed payment and independently read published energy, all
in joules. The onset target checks this readback for a common-key live
and frozen pair at their first publication. Exchanging two bin payments
preserves their branch total and must fail the per-bin live readback.

Use `--early-feedback --refine-strata --precision-pilot` for 16 fresh
keys per arm through 100 s. Use `--early-feedback --refine-strata
--full-window-pilot` for four fresh keys per arm through 2,400 s.
Both use 60 representatives per stratum and 50 s host intervals. The
full-window timing pilot runs at most four serial processes concurrently.
Neither pilot establishes a refusal probability below 1%.

To isolate finite-time bias, run `run_solar_orbiter_frozen_mesh_pilot.py
PROBE --output NEW_DIRECTORY` with the same Python environment. It holds
both spectra fixed and measures the 100 s magnetic work by branch. First
it changes the speed and pitch integration used to initialize the shell.
Then it changes the jump spacing at fixed initialization order. Every
case retains the per-seed refusals and finite-time histories. A failed
grid cannot contribute a convergence estimate.

```sh
study=$(mktemp -d)
TMPDIR="$study" make -C srcSEP test-solar-orbiter-onset
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/run_solar_orbiter_slab_pilot.py \
  "$study"/srcsep-so-onset.*/probe --early-feedback --host-step 50 --out "$study/early.json"
```

These targets test a stationary, homogeneous, proton-only slab at 5 nT, with
zero mean flow, no cascade and no injection. The [fixture](../validation/physics/solar_orbiter_20220831_qualification_fixture.json)
pins the proposal and its source records. To reproduce the shell, use
`/usr/bin/python3 -B srcSEP/validation/physics/solar_orbiter_qualification.py --slab-particles 32 16`.
The shell uses the native proton mass and charge. Its primed velocity weight
is proportional to `v′² exp[-1/(1−z²)]` on the finite speed interval.
For each pitch node, the count on a plasma-time slice includes the Jacobian
`E_pl/E′ = γ_A(1+v_A v′ x/c²)`. The tests compare the resulting streaming
moment and total count to independently integrated expressions.

The compiled kernel places the same proton in both wave frames. It preserves
the firing orbit's momentum and retains its exact destination pitch. At an
interior point in the other frame, it uses the two adjacent native nodes
with rates `(E′/E_pl) D′(face)/(m h)`, where `h` is the distance to the
destination and `m` the accessible dual width. A single optical clock
uses the sum of all four rates. A marked jump changes magnetic energy in
one branch and bin by `−w γ_A v_A p′ Δx/2`. The wave coefficients remain
frozen during a host interval. A live batch stages particle updates, clocks
and wave payments before publication. A frozen batch records the requested
payment while holding the spectrum fixed. The strict and ASan/UBSan builds
compare each rate with an independent coefficient calculation, decode
work from the particle velocities, test a jump exactly due at a cut and
check rollback for an infeasible debit. The mutation harness plants a wrong
foreign-frame boost and a double magnetic payment.

The continuum onset uses integration by parts at reflecting resonance walls.
For each branch, the magnetic power is
`V/2 ∫ (∂f/∂x) D′(∂K_pl/∂x) d³p′`, where `∂K_pl/∂x = γ_A v_A p′`.
The opposite branch differentiates the transformed distribution of the same
shell. Its rate can be finite when the prepared branch is isotropic. The
one-branch power is checked against the B6 signed reference at high
precision and the B11 receipt with its original inter-reference allowance.
At one joule the refined work is 5.50296281 × 10⁻⁸ J/s. In the B11
quadrature, changing only the speed-integral absolute tolerance from
10⁻²² to 10⁻³² recovers this value from 5.50296326 × 10⁻⁸ J/s. A separate
killed-chain calculation tests first-exit survival against the analytical
heat kernel at four spatial resolutions. That reference test alone cannot
qualify native collision histories.

The compiled onset regression tests what a whole initialized shell pays.
A smooth quadrature with every particle strictly off-grid samples the interior
derivative of D at the first instant. It misses the boundary term
`[f D′ ∂K_pl/∂x]` in each accessible pitch interval. In the ¾/¼ J case this
made the + and − powers too large in magnitude by 50% and 37%. The
[wall-cell initializer](../validation/physics/solar_orbiter_shell_mesh.py)
integrates the physical shell over the accessible half-cell at each wall.
Its particle starts at the exact native wall on its own branch orbit, with
the represented count integrated over that half-cell. The complementary
interior and gap receive their own weights. Particles in intersecting wall
half-cells cause a refusal, avoiding duplicate allocation. At spacing 0.01
the wall-fitted powers are +4.14081 × 10⁻⁸ and −2.76795 × 10⁻⁸ J/s. The
source test requires each to agree within 2% and the interior-only control
to miss that limit in each branch. The test also reverses the preparation
and the energy fractions, then compares a nonlinear preparation with its
own independent two-frame integral. Its pitch weight is
`(1+0.2x+0.3x²)/(2(1+0.3/3))` on [−1,1]. These are deterministic
initial-power tests. Short histories, finite-weight feedback and per-group
refusal probability have separate criteria.

The optional `--refine-speed` argument to
`run_solar_orbiter_slab_onset.py PROBE --out NEW_RECEIPT` holds pitch
spacing at 0.01 and evaluates the compiled generator at 32, 64, 128 and
1,024 speed nodes. Use the probe in the receipt directory printed by the
onset make target. Near the smooth shell's endpoints the probability
falls as `exp(−1/(1−z²))`, below binary64's representable range. The
probe computes each conditional shell's signed powers with positive counts.
The driver combines those powers using the Gauss weights, speed-squared
Jacobian and bump in arbitrary-exponent arithmetic. A 32-node comparison
against the direct positive-count run checks that factorization.

The optional resolved spectral descriptor supplies its physical support,
bin edges and a continuous, positive, piecewise-linear model shape S(k).
On each knot/bin overlap [l,r] its integral is
`(r−l)(S(l)+S(r))/2`. The kernel uses `(E_B/V) S(k)/∫bin S dk` with the
wave-frame conversion. Multiplying every shape ordinate by a constant
leaves the scattering rates invariant. The source probe checks both the
explicit S(k)=k case and refusal of positive energy with zero normalization.
The descriptor is for an explicitly supplied model shape, with no implied
interpolation of spacecraft spectra.

For a moving planar beam the entering number is
`n A max(v_n − V_face,0) Δt`. The gyrophase test integrates both signs of
`v_parallel b·n + v_perp sqrt(1−(b·n)²) cosφ − V_face`. An oblique HT boost
must satisfy both `n·V_HT=V_sh,n` and `(V_HT−U)×B=0`. An independent
no-kick ODE integrates the tagged proton on the A6 moving spiral and
recovers its 0.666667 s face crossing for both polarities.
For MAG the frequency-bin operator integrates
each branch separately at `f = k |(U−V_sc)·b + σ v_A|/(2π)` and sums the
variance in tesla squared. The particle operator integrates intensity
times response, energy bandwidth, solid angle and live exposure, respecting
the supplied gaps. The [decision code](../validation/physics/solar_orbiter_decisions.py)
calibrates the simultaneous critical value from the maximum standardized
absolute error across the 41 signed coordinates in each joint draw. An
independent pilot supplies the scales. A common nuisance draw and common
readout fluctuations across the arms must stay in the same row. For 41
independent normal errors the exact probability below a critical value
\(c\) is \(\operatorname{erf}(c/\sqrt{2})^{41}\). With perfectly shared
errors it is \(\operatorname{erf}(c/\sqrt{2})\). The regression tests
both limits with disjoint calibration and coverage samples. Other checks
cover interval projection, strict boundaries, component tolerances, missing
components and refusal/CDF sizing. Event-specific error laws and coverage
remain open.

To audit the reviewed external snapshot, run

```sh
/usr/bin/python3 -B srcSEP/validation/physics/solar_orbiter_qualification.py --screen-package /data/vtenishe/self-exited-turbulence/083122-SO
```

It checks the package and geometry-screen receipts, each listed screen
parent and the screen script digest. The returned SKIP rows identify the
missing instrument and model qualifications. Event hold-out residuals are
not used for any of the controlled tests.


To prepare the slab equilibrium, wave coordinates and four signed orbit
controls for the existing physical-domain studies, run
`/usr/bin/python3 -B srcSEP/validation/physics/solar_orbiter_domain_inputs.py NEW_DIRECTORY`.
The proton-only Alfvén speed and local particle boost use the slab's density,
field, proton mass and charge. The independent Maxwellian dispersion and
finite-amplitude studies retain their own numerical and physical diagnostics.
A few probe points cannot bound a detector observable over the whole support.

A subsequent instrument ruling can be checked with the qualification script's
`--input-receipt FILE --input-root DIR --receipt-sha256 DIGEST`. For the
`so-20220831-inputs-v1` format each record identifies its quantity, use,
window, state, and reason. A qualified record additionally names units,
frame, UTC validity, masks, uncertainty, provenance, reviewer, UTC review
time and hashed assets for raw parents, derivation, product and ruling.
Verify the receipt digest against the independent review.


`make -C srcSEP test-solar-orbiter-wave-observer` tests band integration on
qualified regular-cadence transverse MAG samples. The estimator applies each
DPSS taper to the actual mask and uses `2 dt |FFT(w δB)|² / Σ_good w²` on
interior positive frequencies. Its Gaussian calibration draws real time
series from the supplied transverse cross-spectral matrix, applies the same
gaps and tapers, and integrates the same bands. The test uses two known tones
and 256 seeded Gaussian fields with nonzero cross-polarization. It checks
integrated variance, cross-spectrum sign and the log excess relative to a
supplied continuum. An event confidence interval additionally requires the
qualified masks, ambient spectrum, contamination and slope-transfer checks.

### Stationary common-grid prototype

Run the registered strict, ASan/UBSan and independent numerical comparisons together.

```sh
srcSEP/test/run_all_test.sh --skip-build --only solar-orbiter-common-grid
```

The proton state has two integer coordinates on a translated grid of
`yσ = (E′σ − m c²)/(m v₀²)`. A scattering event preserves its energy
in the firing wave frame and moves one coordinate on a fixed graph.
The positive host measure is proportional to γ_pl. Each bin contributes
a symmetric conductance κ, giving the directed rate κ Wσk/γ_pl in s⁻¹.
The total exit rate on the finite graph is bounded for each frozen
spectrum. A jump changes plasma kinetic energy by ΔK = σ v_A Δp∥ and
pays −w ΔK/2 magnetic joules to one marked bin. The host interval commits
all particles, clocks, keyed streams and bins together. The test checks
rollback for an overdraw, the passive resonance gap, reversal, the
single-wave limit and the intersection where the earlier off-grid rule
can accumulate infinitely many events in finite time.

The Python verifier independently assembles the forward master equation
and 256 signed magnetic-work integrals from the exported graph. It checks
both updated and held spectra on a 100 s stationary slab. Two marginal
energy CDFs from 32,768 independently keyed trajectories must agree with
the matrix exponential under a simultaneous 99% DKW band and 0.02
tolerance. A separate one-wave run compares against the B11 pitch-space
solver. Each run writes the probe and input hashes, operands, comparison
and sampler receipts below the artifact directory printed by the runner.

For the higher-resolution work study and the finite-particle sizing
experiment, use the strict binary from this target.

```sh
/usr/bin/python3 -B srcSEP/test/score_solar_orbiter_common_grid.py --probe /path/to/strict --pilot --output NEW_REFINEMENT_DIR
/usr/bin/python3 -B srcSEP/test/pilot_solar_orbiter_common_grid.py --probe /path/to/strict --output NEW_PILOT_DIR
```

The second command preserves all 12 coupled/frozen pairs at 250 SEP/m³,
through 48 host intervals of 50 s. Each occupied initial phase cell has
1, 4 or 16 independently keyed representatives, whose weights sum to its
integrated host count. Wave updates use realized marks. A separately
recorded residence integral Σ∫rₘ(−w ΔKₘ/2) dt estimates branch work
with the same expectation for complete unselected histories. Compare
both with the matrix-exponential reference at the same host and phase
mesh. An overdraw records every infeasible bin and leaves that pair
without a full-window contrast. The largest cohort has four independent
replicas, so even zero refusals yield a 68.4% one-sided 99% upper limit.
The experiment supplies finite-weight and precision information for a
stationary grid-initialized cohort. Native injection, host migration,
restart and an event comparison have separate gates.
[Decision and open numerical questions](../validation/physics/TWO_BRANCH_MARKED_GENERATOR_REVIEW.md)

The nightly `a5-rebase-development` and `a5-material-development` steps also
run directly with `make -C srcSEP test-a5-rebase-development test-a5-material-development`.
The former exercises half-open collision cutoffs, clock re-anchoring and
transactional refusal. The latter checks the static, perpendicular-expansion
and incompressible-extension maps through the focused core in strict and
sanitized builds. These are development fixtures for A5.3 and A5.4.

`test-a5-migration-development` and `test-a5-chronology-development` exercise
particle ownership and the assembled trial step on separate development decks.
The A5 predecessor comparator accepts `--a5 baseline-index.json candidate-index.json`.
Each JSON object maps a layout name to its results file, resolved relative
to that index. The source layouts are strict and sanitized, with the existing
jump-, shared- and extended- report groups. Only the candidate adds the
chronology- reports. Native indices include routine and separate Extended
FWE22 reports at one and two ranks. Extended FWE26/FWE30 use separate sharded
qualification reports. The comparison checks the six new routine IDs as
well as every predecessor's seed, metric lexemes and per-rank CSV bytes.

The independent F2 qualification runner freezes its reference executable,
eight 100,000-replica ensembles, disjoint seed per ensemble and all 80
replica ranges before sampling. Use
`run_a5_f2_reference_qualification.py --binary SIMULATOR --provenance BUILD_MANIFEST --chart CHART_COMPARISON_DIR --output ATTEMPT --workers 6`.
The report tests the six continuum coordinates of A5 §3.3 with their own
lattice allowances, the held-out particle count, and pitch-step refinement.
The two extrapolants share two particle counts. The variance of their
difference uses the difference of their weights before squaring. Full-window
depletions remain in the sample and invalidate the expansion. Infrastructure
retries reuse the frozen seed and global replica range. A completed result
is immutable for that attempt.

### FWE29 bounded outer-step ledger cases

Run `make -C srcSEP test-a5-fwe29-ledgers` for the strict and ASan/UBSan
source checks. Set `SRCSEP_REPORT_DIR` to choose the parent of the new
campaign directory. The runner first verifies the frozen input tables, then
executes each preparation through the assembled A5 transaction. Each run
writes its scientific CSVs under the layout and fixture name. The final
comparison requires byte-identical strict and sanitized tables.

| Case | Physical comparison |
|---|---|
| L1-P | In perpendicular expansion, purely spectral evolution gives magnetic energy `W_after = exp(-H τ) W_before` in each bin over one material half-step of duration `τ`. The full-gyrotropic mover also has the analytic characteristic `p_parallel = constant`, `p_perp ∝ exp(-Ht)`. |
| L1-PI | In the same expanding tube, Alfvén flux enters and leaves through fixed caps. The donor update precedes compression. The lateral pressure work is `(exp(2Hτ) − 1) ΣW_before`; the external mechanical receipt includes this term, while the particle-plus-wave energy balance counts compression only once. |
| L1-X | In a volume-preserving extension, the exact momentum map gives `p_parallel ∝ 1/(1+a₀t)` and `p_perp ∝ sqrt(1+a₀t)`. Eight half-steps score lower, upper and side-wall pressure separately, magnetic energy crossing the spectral edge, and every integer word of its magnetic-energy and wave-action accounts. |
| L1-S | In a static tube with a fixed reservoir, `W_next = (1 − f) W_old + f W_res`, with `f = v_A τ/L`. Starting at the reservoir tests preservation of a nonzero low-order budget limb. An evolved starting image tests full reseeding, restart, and the K12 reservoir-recapture fault. The single tracer has exactly zero collision rate. |
| P1 | A fixed draw of 64 equal-weight protons takes two outer steps with both wave branches active. Both collision intervals run to completion. Reconstruct the weighted kinetic change, compression, and discarded budget tails and check the signed balance against the §3.6 bound. |

L1-P and L1-PI each use the owner-approved single forced plus-branch,
increasing-pitch mark at the start of the first collision interval. All
other marks are suppressed in those two deterministic fixtures. P1 uses the
frozen S8-seeded initial population and freely evolving keyed collision
clocks. In the energy identity each magnetic change carries a factor of two
for the kinetic energy of the Alfvén wave.

The nightly routine runs FWE29 after A5G4N01, MTG01–MTG06 and WKB01–WKB08
on the same executable and rank layout. Formal FWE29 uses full FWE27
in place of A5G4N01. Both G4 selections require FWE24. Use
`python3 -B srcSEP/test/run_tests.py --test FWE29 --amps /path/to/amps`
to run that dependency chain. The raw linked entry point is
`amps --test FWE29`. Each rank runs the same five fixtures and compares
its scientific CSV digest, numeric metrics and verdict with rank zero.
The nightly source step also compares all eight tables between the strict
and ASan/UBSan builds.

In both source builds, the double-WKB controls add a full material interval
before the spectral-only call on L1-P and add spectral work before the full
interval on L1-PI. In each fixture, the independently frozen `wave_after_J`
assertion must detect the extra compression. The L1-PI order control also
checks the case that applies spectral work before spatial donor transport.

For qualification, collect the one-rank and two-rank reports and compare
both source outputs with each native rank. The comparator rehashes the
actual files in every rank's evidence directory and checks the five
individual verdicts. Run from the AMPS root with a fresh output path.

```sh
python3 -B srcSEP/test/compare_fwe24_layouts.py --case FWE29 \
  --source "$source_campaign/strict" "$source_campaign/sanitized" \
  --native "$native_campaign/np1/results.json" "$native_campaign/np2/results.json" \
  --output "$native_campaign/fwe29-cross-layout.json"
```

The qualification replay records scientific equivalence across layouts.
The 8 December decision defers measuring and optimizing the A5 additions
to nightly runtime until after physics acceptance.
[Execution contract](../validation/physics/A5_CONTINUUM_CHRONOLOGY_PLAN.md#7-test-specifications)

| Plan criterion | Executable evidence |
|---|---|
| 1, 8 | Per-step outer energy and momentum readbacks. P1 reconstructs weighted particle work from the momenta at the two ends of the step. Material momentum is reported in kg m/s. |
| 2 | L1-P and L1-X compare the production material map with analytic parallel and perpendicular momenta at four resolutions. The adapter counts coefficient evaluations and RNG draws. |
| 3, 4 | L1-P/PI verify the discarded two-limb tails on reseed. L1-S starts with a nonzero low word and error bound, checks the no-op path, replays the reservoir from its saved state and exercises deliberate recapture. |
| 5, 7 | On L1-PI compression and pressure have separate receipts. L1-X resolves the signed face contributions, the stage cap sum and the cumulative spectral escape as exact integer sums. |
| 6, 9, 13 | Read back the midpoint field, volume, Alfvén speed, epoch and every updated bin. The L1-PI and L1-X references apply donor transport before the spectral update. |
| 10 | At each WKB call the driver reconstructs magnetic balance from incoming, outgoing, compression and escape terms. Both its residual and the stage residual must lie within the §3.6 operand bound. |
| 11 | At the collision projection, compare the actual operation's before/after identities and every exterior-account word and binary64 display with its pre-projection image. The second material stage must consume that exact snapshot. |
| 12 | At the frozen substep speed `u`, recompute `ΔK + 2(ΔW+ + ΔW−)`, `Δp + 2(ΔW+ − ΔW−)/u` and each branch residual `ΔWσ + (ΔK + σuΔp)/4`. Inspect all fields of the new collision ledger for an exact zero baseline. |

### FWE31 chronology, restart and migration

Run `make -C srcSEP test-a5-fwe31-chronology` or
`sh srcSEP/test/run_fwe31_cases.sh /path/to/output` from the AMPS root.
The runner creates a fresh directory and builds the same four fixture groups
with strict compiler warnings and with ASan/UBSan. The linked AMPS descriptor
is `FWE31`. Each group publishes one scientific CSV. The standalone groups
accept the same effective unsigned 64-bit seeds as the linked callback.

- **Replay** compares four cuts of G4, four cuts of static F2 with 64 particles,
  and two expanding P1 cuts with 64 particles. Each interval executes the two
  material half steps around a full interval of shared-wave collisions. At a
  cut the remaining dimensionless optical depth is
  `tau_a - Q_old (t_cut - t_a)`. Only a firing draws a new depth.
  The test saves and restores the committed and suspended driver state, reverses
  the input particle order, and forces a rejected second material half step.
  The CSV records SHA-256 identities of the initial state, event trace and
  accepted final state. The checks use the complete state and trace before hashing.
- **Transitions** compares identity material intervals with the A4 engine and
  exercises a one-ULP mapped momentum, typed rebase refusals and both
  routes to rearming a paused reader after its wave bin refills. The
  refused rebase must preserve the private collision cell and the
  committed outer checkpoint.
- **X1** checks migration, residual clocks, destination rates, wave payments
  and rollback against the independent X1 keyed trajectory. The default
  trajectory also has a frozen high-precision reference.
- **Exact cuts** constructs deadlines equal to the material cuts. A firing at
  the right boundary belongs to the next collision interval, including after
  restart and when several particles become due together.

The source target also plants a clock-redraw fault. For the additional
fourteen qualification controls (including a partially committed rebase
and a missing cap flux), use
`sh srcSEP/test/run_fwe31_cases.sh "$output" --faults`. Each control requires
its own detecting assertion. Routine native selection through
`python3 srcSEP/test/run_tests.py --test FWE31 --amps /path/to/amps`
runs FWE24, FWE27, FWE21 and FWE23 on the selected rank layout first.
For a qualification report comparing all four CSVs across the source and
native layouts, use the FWE29 command above with `--case FWE31` and the
FWE31 output paths. For a seeded replay, `--effective-seed UINT64` selects
the exact native stream key from each repeated report, and `--source` points
to the two source directories for that key. Source and native case timings
exclude predecessors unless explicitly timed together.

### FWE30 material chronology at scale

The scheduled P1 qualification compares two final branch magnetic-energy
means from the assembled chronology with a disjoint independent ensemble.
The short partition test uses a separate seed. The scored campaign runs
in the long tier and checks agreement and achieved power. See
[FWE30 engine qualification](FWE30_ENGINE.md) for layout commands and the
resumption procedure.
