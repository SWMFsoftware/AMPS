# Proposal to run the B12 turbulence comparison nightly

## 1. Decision requested

Add one independently timed nightly runner for the existing **B12
same-condition compiled slab comparison**. Run the full deterministic
comparison, with spectra and plots, immediately after the main SEP runner.
Use a three-minute cap and publish one verdict under the existing `app-sep`
family. Keep the Dec 7 selection file as the record of that night's 80
steps and 286 linked case IDs. The dedicated runner lets the comparison
publish its own result even if the main SEP runner times out during its
final test batch. The Dec 9 run used the expanded SEP step list and
timed out in `run-tests` before writing its aggregate. The 192-minute
measurement is from the original Dec 7 run whose selection was
restored later. [Dec 7 selection](../../test/nightly_selection_20261207.json) ·
[SEP aggregate writer](../../../tools/sep_test_orchestrator.py#L2843)

This regression exercises Track A's compiled resonant collision and
elastic magnetic payment kernels, and Track B's compiled legacy pitch
mesh and rates, under a common stationary-plasma preparation. The slab
driver computes B's deterministic magnetic payment \(-\Delta K/2\) at
the production rate table's link bin in resolved mode and at the branch
reservoir in integrated mode. Coverage of B9's native `Propose` and
`SlabMark` payments comes from `b9-native-exchange`. The full linked Parker-spiral
comparison, observations, and powered native feedback remain governed by
their existing B12 gates. The weekly B12 runner is configured to run
the strict and ASan/UBSan smoke, full slab, independent reference and
readiness checks. The available slab receipts are from local runs.
Confirm the first scheduled weekly run during rollout.
[Slab physics and scope](B12_STATIONARY_SLAB_DEMONSTRATOR.md) ·
[Driver payment](../../test/b9/b12_slab_demo.cpp#L169) ·
[B9 native exchange suite](../../test/run_b9_native_exchange.py) ·
[B12 paired plan](B12_PAIRED_MODEL_COMPARISON_PLAN.md) ·
[Weekly configuration](../../../utility/nightly/runners.long.json#L66)

## 2. Frozen case and quantities compared

Reuse the existing B12 slab inputs and current C++ driver. Freeze their
source and fixture provenance with the regression. A and B start with
the same represented proton distribution, magnetic energy and physical
spectral shape. Each model uses its own admitted projection of that
shape. In each representation, the frozen arm uses the same initial
condition and collision algorithm as its live arm. The live arm updates
the spectrum between host intervals. The frozen arm records the energy
supplied or removed by its holding reservoir.

| Input | Nightly case |
|---|---|
| Plasma | 5 nT homogeneous field, zero bulk flow, proton and electron density 4.7923 cm⁻³, no alpha particles, volume \(10^{15}\) m³ |
| Thermal inputs | 120,000 K for protons and electrons, used in the domain characterization |
| Wave seed | One along-field branch, 1 J of magnetic energy, support \([2\times10^{-8},8\times10^{-7}]\) rad/m, shape \([1+(10^7\,\mathrm m\,k)^2]^{-5/6}\) |
| Energetic protons | 250 m⁻³, smooth wave-frame speed shell centred at 2,000 km/s with 200 km/s half-width, pitch shape \(1+0.2\mu+0.2(\mu^2-1/3)\) |
| Representations and arms | A four-spectrum, B wave-number resolved, and B integrated. Live and frozen for each |
| Saved cuts | 0, 100, 400, 1,200 and 2,400 plasma-frame seconds |
| Numerical levels | 120 pitch cells / 12 speed nodes / 20 s host step, 240 / 24 / 10 s, and 480 / 32 / 5 s |
| Scope | Deterministic pitch evolution and local exchange in a weak, nondispersive regime. There is no spatial transport in this deck |

The seed has \(\delta B/B_0\simeq0.010\) and the energetic protons are
about \(5.2\times10^{-5}\) of the plasma proton population. At the
highest occupied wavenumber, \(kd_i\simeq0.083\). The warm-plasma screen
predicts a phase-speed correction of roughly 6% there. Interpret the
regression within the common nondispersive approximation.
[Slab domain characterization](B12_STATIONARY_SLAB_DEMONSTRATOR.md#physical-conditions)

Initial counts account for wave-frame to plasma-frame simultaneity.
For a pitch-face number flux \(J_i=r_{i\to i+1}N_i-r_{i+1\to i}N_{i+1}\),
the same transferred count updates the two particle pitch states and
drives their wave payment. The single-particle kinetic work is
\(\Delta K=\gamma_A v_A p'\Delta\mu\). Magnetic energy receives half of
the opposite work, with the other half carried by the wave's kinetic
component. Retain particle work \(W_m(t)\), magnetic change \(\Delta E_{B,m}(t)\),
holding work \(Q_{\mathrm{hold},m}(t)\), and streaming for every arm.
Score \(D_m=W_{m,\mathrm{live}}(2400)-W_{m,\mathrm{frozen}}(2400)\) and
\(\delta_{A,B}=D_A-D_B\) for both B representations. Record streaming
as a readback of the pitch population. The wave, work and feedback values
share the same energy ledger. [Compiled driver](../../test/b9/b12_slab_demo.cpp#L202) ·
[Reference deck and governing equations](B12_STATIONARY_SLAB_DEMONSTRATOR.md)

The observed nominal values below are sizing evidence for the regression.
They describe the fixed deck and do not define a physical equivalence
margin between the turbulence models.

| Representation | Live magnetic gain | Live minus frozen work | A minus B work contrast | Last-level shift of A minus B contrast |
|---|---:|---:|---:|---:|
| A four-spectrum | +29.952 mJ | −7.131 mJ | — | — |
| B resolved | +27.718 mJ | −2.652 mJ | −4.478 mJ | 0.0172 mJ |
| B integrated | +26.706 mJ | −0.629 mJ | −6.502 mJ | 0.0231 mJ |

Local sizing receipt SHA-256
`48b14e7fa0f5e00f927e829cdcaf2214fba405df0f11c8150c6635aa8191363c`.
Extract a small reviewed reference table with the full-precision values,
last-level shifts and source and fixture hashes into a tracked regression
fixture. The nightly should resolve every required input from its checkout.
The hash above identifies the historical receipt for review.
[Local sizing receipt](../../../test_output/srcSEP/b12-wave-power-final/b12-compiled-slab-demo/results.json)

### Slab input provenance

Remove the discarded `fixture()` call and its import in
`run_b12_slab_demo.py`. The slab gets its three JSON inputs from
`read_contract()`. Pin the inputs below and record their SHA-256
in the regression fixture and receipt. Include the slab runner, its
initialization, mapping and output helpers, the compiled source units
and compiler-discovered headers in the source digest inventory.
The slab's thermal labels, numerical schedule and model matrix belong
to the slab regression fixture. B12's evolving native deck belongs to
the linked comparison. Add a software control that changes only the
native deck in an isolated copy and verifies that the slab recipe can
start and resolve the same inputs.
[Driver initialization](../../test/run_b12_slab_demo.py#L351) ·
[Slab contract loader](b11_legacy_benchmark_reference.py#L49) ·
[Native-deck validation](../../test/b12_paired_contract.py#L32)

| Consumed input | SHA-256 at proposal review |
|---|---|
| `b11_legacy_benchmark_fixture.json` | `6b2069b2d7954fd531dfc5b6735515fc2d35cd71478a79a8d8827ec9c4167bf3` |
| `b6_legacy_fixture.json` | `67d3886cd739e85535628110ac17aad4e2c8478daac8428e9f6d417fdcf06443` |
| `b6_legacy_slab_fixture.json` | `d0b39d35e85a0a72b514f588feb371370849822fde69f2b150c06b10f97f2f0f` |

## 3. Acceptance checks

The nightly requires both the invariant and representation checks and
exact numerical reproduction on the qualified passion GNU profile.
Each level's raw output was byte-identical in all seven retained full
runs. The four CSVs were byte-identical in all four runs of the current
runner. The two successive refinement shifts differ by factors of about
2.00–2.19. Those shifts measure numerical sensitivity as pitch
resolution, speed quadrature and host step change, with the wave grids
held fixed. Exact reproduction tests repeatability on the fixed deck.

| Gate | Required result |
|---|---|
| Complete run | Each of the three levels has exactly the 30 model × arm × cut rows. Validate exact keys and finite values, including zero-time rows, full native spectrum widths, and the shared input hashes. |
| Population and energy | Preserve the runner's existing relative count tolerance of \(2\times10^{-12}\) and absolute ledger tolerance of \(2\times10^{-10}\) J on every cut. Derive \(W+2\Delta E_B-Q_{\mathrm{hold}}\) from the raw columns and derive \(\Delta E_B\) independently by summing bin changes against the seed. Require nonnegative magnetic energy and zero live holding work. In each frozen arm require the complete spectrum to equal its initial spectrum. |
| Spectral mapping | Conservatively map each A helicity to the existing common clipped B grid, sum the helicities, and check integrated power against the raw owner totals. Require the exact current set of 35 occupied common bins. Check that integrated B reconstructs the fixed seed fractions at each cut. |
| Growth and damping | Verify every \(\bar\Gamma_E=\ln(E_{B,2}/E_{B,1})/(t_2-t_1)\) in s⁻¹ using the two raw cut energies after mapping. Preserve the current reconstruction and integrated-flat-rate allowances. Require positive final branch growth and negative \(D_m\) in each representation. Require net A left-helicity damping and right-helicity growth at 2,400 s. In the first interval require rates below \(-10^{-6}\) s⁻¹ in the A left bin at \([2.76023,3.07744]\times10^{-7}\) rad/m and above \(+10^{-6}\) s⁻¹ in the A right bin at \([3.43110,3.82540]\times10^{-7}\) rad/m. Freeze the exact edges from the fixture. The archived rates there are \(-2.595\times10^{-5}\) and \(+1.351\times10^{-4}\) s⁻¹. |
| Power-density units | Independently check \(P_B=2\mu_0 E_{B,j}/(V\Delta k_j)\) using each clipped linear bin width. Report in nT² per rad/m. Integrating the seed gives about 0.00251 nT². Check the integrated variance against \(2\mu_0 E_B/V\) for every channel and cut. Use \(10^{-12}\) relative on positive totals only for the new CSV and remap cross-checks. Preserve the existing \(32\epsilon\) power integral and \(8\epsilon\) spectral rate reconstruction checks, with \(\epsilon\) the binary64 machine epsilon. |
| Model differences under numerical refinement | Require \(\delta_{A,B}<0\) for both B representations and require each magnitude to exceed ten times its own change between the two finest numerical levels. The archived ratios are about 261 for resolved B and 282 for integrated B. This check covers pitch, speed and host-step refinement on the fixed wave grids. |
| Exact reproduction | Freeze SHA-256 for the three raw outputs (30 records per level) and four numeric CSVs after the clean rehearsals. Require an exact match every admitted night. Record source and build changes for provenance and keep the output check active when the sources change. Diagnose each mismatch by level, model, arm, cut and field, with the old and new values when available. |
| Artifact integrity | Require the three PDF/PNG pairs and the complete receipt and data products in §5. Check each archived file against the hash computed from that run. Decode the PNGs using the installed plotting stack and check the PDF header and end marker. PNG and PDF bytes may vary between runs. |

Use the prior envelope \(\max(0.05\,\mathrm{mJ},10\lvert q_{480}-q_{240}\rvert)\)
as a scale for owner review of a changed baseline. Across the three
models it is about 0.3–0.8% of magnetic gain and 2.9–7.9% of feedback
work. Every exact mismatch fails the nightly and requires disposition,
including a mismatch inside that envelope. A deliberate physics change
requires a reviewed baseline version with before/after results, a mesh
sensitivity check, and an explanation of the expected difference.
Bind exact reproduction to the admitted compiler and floating-point
environment, including architecture, `long double` precision, Python
and scientific library versions, and thread settings. Qualify an
intentional toolchain migration with both profiles. Treat unexpected
profile drift on the scheduled host as an infrastructure error.

At each level the initial distribution and the frozen state are also
active controls. They expose seed normalization and holding-reservoir
errors that would be difficult to detect from final branch energies.
Reuse the existing certified coefficient, clock and helicity mutation
checks in `b12-paired-models` as independent companion evidence.
[Current slab assertions](../../test/run_b12_slab_demo.py#L48) ·
[Existing paired coefficient and history regression](B12_PAIRED_MODEL_COMPARISON_PLAN.md#7-development-implementation-2026-12-03)

## 4. Nightly registration and runtime

| Item | Proposed setting |
|---|---|
| Runner and test ID | `sep-turbulence-comparison` in `utility/nightly/runners.json`, with the existing `B12:compiled-slab-demo` test ID and the `app-sep` family |
| Placement | Immediately after `sep` and before `sep3d`. The runner gets its own worktree, time limit, output directory and aggregate JSON |
| Entry point | `{python} tools/sep_test_orchestrator.py --app srcsep --only b12-compiled-slab-demo --output-dir {out}/run` |
| Build and layout | `workspace: plain`. Compile the existing standalone driver with strict warnings. Use one process and one BLAS thread, no MPI and no configured AMPS build |
| Reporting | Preserve the `sep-orchestrator-json` bridge. Replace the full demo's verdict-line reader with an exact-key receipt and artifact check shared by its nightly and weekly invocations. Declare `B12:compiled-slab-demo` as the expected single nightly result before dispatch |
| Budget | Allow 3 minutes for the isolated runner. Target 60–75 s in its pinned environment and require each of three clean, loaded rehearsal invocations to take at most 120 s from setup through artifact archival |

Successful full comparison steps took **54.6–60.5 s**, including strict
compilation and plot generation. In the final plot run, the three
solver levels used 43.2 s in total. The balance covered compilation,
imports, and plots. The latest source-side paired-model regression
took 256 s on Dec 10 and the independent weekly reference took 68 s.
Those are separate jobs from the proposed one-minute comparison. The
Dec 7 SEP runner used 192 minutes of its 240-minute limit. Keeping this
new runner outside that limit protects the Dec 7 selection even when
the shared host runs slowly. The outer nightly still budgets for the
extra invocation. [Local slab timing](../../../test_output/srcSEP/b12-wave-power-final/run_all_test.json) ·
[Source and weekly reference timing](../../../test_output/srcSEP/b12-execution-20261210/registered-final/run_all_test.json) ·
[Nightly budgets and SEP runner](../../../utility/nightly/runners.json#L157)

Use the existing descriptor's explicit `--only` selection. This lets
the general SEP orchestrator and the 80-step nightly selection keep their
current scheduling behavior. Explicitly list the build and artifact logs
under the new runner, including the full `run_all_test.json`. Change the
slab descriptor to use `sys.executable` so the outer runner's `{python}`
also launches the demo. It resolves to `/usr/bin/python3` on passion,
which is also the path currently hard-coded in the descriptor. Record both
interpreter identities and verify NumPy, SciPy, and headless Matplotlib
during rehearsal.
[Slab descriptor](../../../tools/sep_test_orchestrator.py#L1588) ·
[Passion configuration](../../../utility/nightly/machines/passion.json#L18) ·
[Runner archive implementation](../../../utility/nightly/amps_nightly/orchestrator.py#L484)

Extend command-runner configuration with an optional single
`expect.result_id` and use the declared ID when constructing the runner's
listed item. Use this ID for early setup failures, timeout, missing or
invalid reports, and scheduler SKIPs. For this single-result contract,
accept exactly one report with the declared key and a compatible exit
status. A timeout with a partial receipt yields one infrastructure
failure under that key. This keeps the dashboard history under
`B12:compiled-slab-demo` for every outcome. The current generic command
runner fallback uses its runner ID before a report is available.
[Current command planning](../../../utility/nightly/amps_nightly/plan.py#L190) ·
[Current failure fallback](../../../utility/nightly/amps_nightly/orchestrator.py#L428)

## 5. Results and failure handling

- Write `results.json` atomically with the exact case matrix, source
  revision, compiler version and flags, executable SHA-256, input and
  raw history digests, all threshold operands, the first failing
  assertion, dependency versions and elapsed seconds for build, each
  level and the total invocation. Retain the raw generated deck,
  stdout and stderr from all three levels.
- Archive `history.csv`, `spectrum.csv`, `spectral_rates.csv`, and
  `wave_power_density.csv`. Archive `comparison`, `spectrum_and_rates`
  and `wave_power_density` in both PDF and PNG. Keep the figure
  captions identifying the slab, model, units, and live or frozen arm.
  The present artifacts are roughly 1.2 MB in aggregate excluding the
  executable. Explicit archive patterns must capture all required
  files before workspace cleanup. [Existing products](B12_STATIONARY_SLAB_DEMONSTRATOR.md#reproduce)
- Add a compact comparison table and direct relative links to the plots
  and CSVs in the archived night's runner row for this runner. The
  existing night index links to the runner log. Use the archived
  receipt beneath
  `logs/sep-turbulence-comparison/files/run/b12-compiled-slab-demo/`
  for the table. Read either `results.json` or `results.json.gz`.
  Use browser-viewable plot links for plain files and label compressed
  plot and CSV links as downloads. Each present file is below the
  approximately 1 MiB per-file trim threshold. Verify the archive
  hashes against the uncompressed bytes if files have been gzipped.
  [Current night index](../../../utility/nightly/amps_nightly/report.py#L515) ·
  [Archive handling](../../../utility/nightly/amps_nightly/orchestrator.py#L90)
- Put the three final magnetic gains, three live-minus-frozen work
  values and two A-minus-B contrasts into the result record's message
  in mJ, with an explicit 2,400 s cut and model labels. The existing
  report bridge stores that message in the result row's `reason`
  field. Keep it within 300 characters. Render it as the fallback
  comparison summary when the receipt has expired. By default, prune
  gzips the log tree after 14 days and removes it after 400 days.
  The eight values remain available from the retained result row.
  [Result row reader](../../../utility/nightly/amps_nightly/readers.py#L191) ·
  [Prune lifecycle](../../../utility/nightly/amps_nightly/store.py#L236)
- Report **PASS** when the complete matrices, numerical checks and
  required artifacts pass. Report **FAIL** for a scored criterion
  outside its tolerance or a typed physical refusal on this admitted
  deck. Expose a refusal with the model, arm, level and host interval
  before returning from the driver. Report **ERROR** for an unexpected
  compiler/dependency failure on the admitted host, timeout, malformed or incomplete matrix,
  missing plot, or wrong digest. The nightly display maps ERROR to a
  failed infrastructure row with its reason. An unsupported platform
  or a whole-night deadline reached before dispatch is **SKIP** with the
  specific reason, using the existing scheduler status.

## 6. Implementation and acceptance sequence

1. **Freeze inputs and sizing.** Use the candidate commit on the target
   nightly host. Reproduce the table in §2, run the independent B12
   paired reference once, and verify the arithmetic checks. Store the
   reviewed input hashes, reference output hashes, toolchain profile
   and review envelopes beside the B12 test assets. Run the isolation
   check for edits to the native deck.
2. **Harden the full demo receipt.** Retain the exact 90 raw records,
   common-grid checks and both final-pair contrasts. Prove the exact
   reproduction gate rejects a perturbation small enough to satisfy
   the review envelope with otherwise consistent outputs. Use one
   reader for the same full demo in both schedules. Exercise missing
   and duplicate rows, a corrupted artifact, an absent plot, and
   timeout before or after the aggregate is written. Require one
   result under the declared ID in all cases.
3. **Register the physics fault controls for weekly execution.** Add
   the explicit `b12-compiled-slab-faults` step to the existing weekly
   B12 runner and run it once before nightly promotion. Require an
   exact five-case receipt. Pin the detecting assertion for each
   displaced bin debit, swapped A helicity, wrong magnetic factor of
   two, log-width substitution in spectral conversion and stale live
   rates. Check the displaced debit on a first-interval link payment
   against an independently mapped resonance bin. The five controls
   must reach their named assertions with the baseline hash comparison
   set aside in these fault runs so a generic mismatch cannot mask a
   missing physical check. Measure the combined weekly invocation
   against its existing 20-minute slot and require it to finish in
   at most 15 minutes on the target machine before enabling.
4. **Exercise real scheduling and archives.** Register the isolated
   nightly command in the same change as its reader and tests. Verify
   the main SEP dry run still selects exactly 80 steps and 286 case
   IDs. Verify the isolated runner publishes its result with the main
   SEP runner absent and after a simulated SEP timeout. Check that the
   regular weekly commands select the configured cases. Pack and
   unpack a local archive and render it after workspace cleanup.
   Exercise the plain, gzipped and deleted log states at synthetic
   archive ages of 0, 15 and 401 days using the real prune path in a
   temporary archive. Require a table and correct artifact links for
   both retained states, and all eight headline numbers with expired
   links removed after log deletion.
5. **Measure before enabling.** Run three clean, unuploaded invocations
   under the nightly toolchain and record the measured end-to-end
   totals. Require all physics, artifact, and runtime checks in
   §§3–5. Enable the nightly entry after those rehearsals. Inspect
   the first scheduled archive for the one named verdict, numerical
   summary and linked figures. Verify the first scheduled weekly run
   publishes the full slab, smoke, fault and independent reference
   results with the readiness states.

Use the existing standalone command for the first reproduction.

```sh
python3 -B tools/sep_test_orchestrator.py --app srcsep \
  --only b12-compiled-slab-demo \
  --output-dir test_output/srcSEP/b12-nightly-rehearsal
```

For the rehearsal, point the tool at a copy of the runner catalog with
this entry enabled and pass the candidate commit on the configured
branch. Use a rehearsal machine work directory so the run cannot
replace an active nightly workspace. [Nightly invocation options](../../../utility/nightly/README.md)

```sh
utility/nightly/amps-nightly check
utility/nightly/amps-nightly run --only sep-turbulence-comparison --no-upload \
  --runners "${b12_trial_runners}" --machines "${b12_trial_machines}" \
  --commit "${b12_candidate_revision}"
```

Owner approval covers the stationary slab scope, the isolated
three-minute slot, exact reproduction on the qualified profile,
and the review scale for a deliberate re-freeze. Record the approver,
date, tested revision and frozen fixture hashes before enabling the entry.
