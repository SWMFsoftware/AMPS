# Turbulence-model comparison regression

The legacy AMPS Table entry is `SEP--turbulence-model-comparison` in the
`sep` family. It runs the B12 stationary-slab comparison of the two
wave-turbulence representations every night and compares it with a frozen
reference.

- **Track A** is the four-spectrum model: the compiled resonant collision
  generator, with elastic payment into left- and right-handed bins of both
  propagation directions.
- **Track B** is the legacy pitch mesh and rate table. Its magnetic store
  is either resolved (128 legacy bins) or integrated (a single branch
  total).

The physics, numerical method and sizing are in
[B12_STATIONARY_SLAB_DEMONSTRATOR.md](../../validation/physics/B12_STATIONARY_SLAB_DEMONSTRATOR.md).
The test design is in
[B12_NIGHTLY_TURBULENCE_COMPARISON_PROPOSAL.md](../../validation/physics/B12_NIGHTLY_TURBULENCE_COMPARISON_PROPOSAL.md).

## Case

The case is one closed, stationary cell:

- 5 nT field, background density 4.792×10⁶ m⁻³, volume 10¹⁵ m³;
- a 1 J magnetic seed on 2×10⁻⁸ to 8×10⁻⁷ rad/m;
- a 250 m⁻³ proton shell at 2,000 ± 200 km/s with pitch shape
  `1 + 0.2μ + 0.2(μ² − 1/3)`.

Each of the three models runs with a live arm, which updates its waves,
and a frozen arm, which holds them fixed. Results are saved at 0, 100,
400, 1,200 and 2,400 s, on three numerical levels:

| Level | Pitch cells | Speed nodes | Host step [s] |
| --- | ---: | ---: | ---: |
| 1 | 120 | 12 | 20 |
| 2 | 240 | 24 | 10 |
| 3 | 480 | 32 | 5 |

## Running

From an installed checkout, regenerate the legacy targets after a Table
change, then run the case.

```sh
./Config.pl -install
make test_SEP--turbulence-model-comparison
```

No AMPS build is needed. During the run stage,
`srcSEP/test/run_b12_slab_demo.py` compiles its standalone driver from this
checkout with `$CXX`, or `c++` when unset. On passion the case takes 1-2
minutes in one process, about 60 s of it on the finest level.

The run uses `/usr/bin/python3` with NumPy, SciPy and matplotlib. Set
`SRCSEP_PYTHON` to select another interpreter. The checker itself needs
only the Python standard library.

A successful check leaves an empty `test_SEP--turbulence-model-comparison.diff`.
Otherwise the file holds a one-line reason, for example:

```text
FAIL reference: 648/2375 values beyond 1e-10 rel; worst 0.00052 rel at 480/32/5s B resolved live t=2400 work_j; changed: run_b12_slab_demo.py
```

The nightly report keeps the first 160 characters. The full check log is
in the test's log and in `run_test_SEP--turbulence-model-comparison/`:

- `run.log` and `run.exit` from the run stage;
- `check.err` and `check.json` from the check stage.

Standalone, outside the Table:

```sh
/usr/bin/python3 -B srcSEP/test/run_b12_slab_demo.py --output-dir /path/to/slab
/usr/bin/python3 -B srcSEP/test/turbulence_model_comparison/regression.py check /path/to/slab
/usr/bin/python3 -B srcSEP/test/turbulence_model_comparison/regression.py selftest /path/to/slab
```

`check` exits with 0 for PASS, 1 for FAIL and 2 for ERROR. ERROR means
missing or unreadable products, or a run that ended without a physics
assertion. A physics assertion raised inside `run_b12_slab_demo.py` is
reported as `FAIL run: ...`.

## Checks

The first five checks are independent of the reference values. All six
must pass.

| Check | Criterion | Detects |
| --- | --- | --- |
| `complete` | 3 levels × 3 models × 2 arms × 5 cuts, no duplicate rows. Native widths 256/128/1, all values finite. The `results.json` receipt is a schema-1 PASS whose hashes match the raw outputs and decks. | Truncated or partial runs, store-layout changes, stale receipts. |
| `ledger` | Represented count within 2×10⁻¹² of nV. Recomputed `W + 2ΔE_B − Q_hold` within 2×10⁻¹⁰ J. ΔE_B summed exactly from the printed bins, within 10⁻¹⁴ J of the printed change. Frozen spectra equal the initial spectrum, live holding work is zero, and both arms start from the same state. | Energy leaks, a missing factor of 2 in the payment, frozen arms that update, mismatched initial states. |
| `physics` | On the finest level, for every model: ΔE_B > 0 and `D = W_live − W_frozen < 0`. A's left helicity damps and its right helicity grows. For both B stores, `δ = D_A − D_B < 0` and \|δ\| > 10 × its change from level 2 to 3. Over 0-100 s, rate < −10⁻⁶ s⁻¹ in A-left legacy bin 31 and > +10⁻⁶ s⁻¹ in A-right bin 33 (0-based). | Swapped helicities, stale live rates, a collapsed model contrast, a sign error in the growth/damping split. |
| `mapping` | The common-grid remap preserves each channel's native total (A left, A right, A total, B resolved, B integrated) to 10⁻¹² relative at every cut. Integrated B keeps the seed fractions. `∫P_B dk` over the linear bin widths equals `2μ₀E/V` for every channel and cut, and for the seed. | Non-conservative remaps, log-width or unit errors in `wave_power_density.csv`. |
| `artifacts` | All 4 CSVs and the 3 PNG/PDF plot pairs present. 35 occupied common bins. PNG chunk CRCs valid and image data inflates to the declared size. PDF header and `%%EOF` marker present. | Truncated or missing plots and tables. |
| `reference` | Every printed scalar of every level (work, magnetic change, streaming, count, holding), and every native bin of the finest level's live spectra at all cuts (2,375 values in all), match [reference.json](reference.json) within 10⁻¹⁰ relative. Exact zeros use an absolute floor of 10⁻¹⁵ J, or 10⁻¹⁶ J for bins. | Any change to the physics, numerics or inputs of either model. |

The `selftest` step runs after `check` in the Table. It plants ten faults
in copies of the run, one or more for each check, and requires each fault
to be caught by its own check. Two of the faults (a 10⁻⁸ change to B
resolved work and a 10⁻⁹ bin-to-bin shift) keep the ledger closed. Only
the reference can catch them, so they confirm the gate is not a ledger
check under another name.

The check log also records three items that do not decide the verdict:

- whether the 10 raw outputs, decks and CSVs are byte-identical to the
  reference run;
- which pinned inputs and sources changed since the reference;
- the toolchain (compiler, Python, NumPy/SciPy/matplotlib, glibc, machine).

## Reference and tolerance

`reference.json` is a reviewed regression baseline produced by the
production kernels. It is not an independent physical solution. The
independent evidence is the invariant checks above, the slab's own
assertions, and the B12 coefficient and history regression
`b12-paired-models`.

The 10⁻¹⁰ relative gate is well separated from both kinds of change it
must tell apart:

- **Refinement.** From level 2 to level 3, the 2,400 s magnetic gains move
  by 3–8×10⁻⁴ relative, the live-minus-frozen work D by 3×10⁻³ and the
  model contrasts by 4×10⁻³. Physics or code changes on that scale exceed
  the gate by a factor of about 10⁶.
- **Rebuilds.** On passion the driver runs in `long double` and its raw
  output is byte-identical across repeated runs. A rebuilt toolchain may
  change last bits, and the gate admits that.

The design proposal prefers exact bytes. Byte identity is therefore
reported on every run.

The reference records the generating command, source revision, toolchain,
case, tolerances, and the SHA-256 of the three pinned inputs read by
`read_contract()`:

- `b11_legacy_benchmark_fixture.json`
- `b6_legacy_fixture.json`
- `b6_legacy_slab_fixture.json`

It also records the hashes of the compiled and scripted sources and of the
products. The 2,400 s summary values are:

| Model | Magnetic gain [mJ] | Live − frozen work D [mJ] |
| --- | ---: | ---: |
| A four-spectrum | +29.951987 | −7.130784 |
| B resolved | +27.717954 | −2.652496 |
| B integrated | +26.706297 | −0.629182 |

| Contrast | Value [mJ] |
| --- | ---: |
| A − B resolved | −4.478289 |
| A − B integrated | −6.501603 |

`run_b12_slab_demo.py` reads no other deck. It does not validate B12's
native-comparison deck, which changes with the linked comparison, so edits
to that deck cannot fail this test.

## Regenerating the reference

A failed reference comparison is evidence, not a reason to regenerate.
First find the mechanism. Regenerate only for a reviewed, intended change
of the slab physics, numerics or inputs.

```sh
/usr/bin/python3 -B srcSEP/test/run_b12_slab_demo.py \
  --output-dir test_output/srcSEP/turbulence-model-comparison-reference-<date>/slab
/usr/bin/python3 -B srcSEP/test/turbulence_model_comparison/regression.py generate \
  test_output/srcSEP/turbulence-model-comparison-reference-<date>/slab --replace
git diff srcSEP/test/turbulence_model_comparison/reference.json
```

`generate` behaves as follows:

- It refuses a run that fails any reference-independent check.
- It refuses to overwrite an existing reference without `--replace`.
- It prints the old and new 2,400 s gains and D values with their relative
  change, and writes the file atomically.

Commit the new reference together with the change that caused it, and
record the printed comparison in the commit message.

The current reference was generated on 2026-12-10 from
`test_output/srcSEP/turbulence-model-comparison-reference-20261210/slab`
on passion: GCC 9.4.0, Python 3.8.10, NumPy 1.24.4, SciPy 1.10.1,
matplotlib 3.1.2, glibc 2.31. Its raw outputs and CSVs are byte-identical
to the earlier B12 runs in
`test_output/srcSEP/b12-wave-power-final/b12-compiled-slab-demo`.
The SHA-256 of `reference.json` is
`de8760b8d223f3d5b78013bf35494c66bb8de054ea8ba5fb6fa70ca0d4f82e58`.
Update it here when the reference is regenerated.
