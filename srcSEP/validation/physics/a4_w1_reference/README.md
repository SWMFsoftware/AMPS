# A4 W1 reference for FWE22 (attempt 2)

This directory is the frozen, independent reference of FWE22, the A4
finite-represented-weight convergence test
([A4 plan](../A4_SHARED_WAVES_PLAN.md) sections 6 and 7, task A4.8b). It is
a byte copy of the accepted A4.8b evidence of 2026-11-29, which the A4
closure record cites as `test_output/srcSEP/a4-split/w1/`. It is committed
so that a fresh checkout can run FWE22 in the long routine
(`MakefileTest/Table`, blocks `SEP--A4-FWE22--*`) without that campaign
directory.

Nothing here is engine output. Every file was produced by
[`freeze_a4_w1.py`](../freeze_a4_w1.py) from the independent W1 sources
[`a4_w1_cumulants.cpp`](../a4_w1_cumulants.cpp),
[`a4_w1_counts.cpp`](../a4_w1_counts.cpp) and
[`a4_shared_waves_reference.py`](../a4_shared_waves_reference.py). None of
them links srcSEP engine code.

## How the files are checked

- The qualified header
  [`sep_finite_wave_a4_w1_frozen.h`](../../../util/sep_finite_wave_a4_w1_frozen.h)
  compiles in the SHA-256 of every `attempt-2/` file and of the four
  sources. FWE22 (`W1AssetError`) refuses to draw an engine sample unless
  each file under `SRCSEP_FWE22_REFERENCE_DIR` matches its digest.
- `freeze_a4_w1.py --verify-qualified --evidence <this directory> --attempt 2
  --qualified-header <header>` checks every file below. It recomputes the
  qualification-input digest, which must equal
  `c5c6219a686809ab68dfd7b9db4b2fe1d8a779147bb5e5bc440c5aae79b17778`,
  the value recorded in `attempt-2/result.json` and in the header. It also
  regenerates the header text from these files and requires it to match
  byte for byte. `--run-verified <argv>` then starts FWE22 with this
  directory as `SRCSEP_FWE22_REFERENCE_DIR`.
- Any edit therefore makes FWE22 an ERROR before any engine draw. The files
  are immutable. A new reference is a new attempt under the A4 plan's
  error-spending rule, never an edit here.

## Contents

All quantities are dimensionless counts, probabilities or the occupation
variable `omega` of the W1 fixture, except times in plasma-frame seconds.

| File | Content |
|---|---|
| `exact.json` | exact W1 laws at `N = 4 ... 8` (survivor occupation distributions at the three checkpoints), generator `a4_shared_waves_reference.py` |
| `expansion.json` | the `1/N` cumulant expansion coefficients at the checkpoint times, with refinement and mean/Lyapunov witness errors |
| `calibration.json` | the per-time remainder constants and the local-order, hold-out and term-ordering validations of the twelfth-revision rule |
| `attempt-2/design.json` | attempt number, `alpha_2 = 2.5e-10`, and the keyed stream of every stage |
| `attempt-2/hist-1-8.npy` | stage 1: count-oracle histogram, `N = 8`, 65,536 replicas, shape `(3, 97)`, `uint64` |
| `attempt-2/count-oracle.json` | stage 1 comparison with the exact `N = 8` law |
| `attempt-2/hist-2-{32,128}.npy` | stage 2: scoring-reference histograms, 65,536 replicas each, shapes `(3, 385)` and `(3, 1537)` |
| `attempt-2/hist-3-{32,128}.npy` | stage 3: pilot histograms, 1,048,576 replicas each |
| `attempt-2/hist-4-{32,128}.npy` | stage 4: preflight histograms, 16,777,216 (`N = 32`) and 33,554,432 (`N = 128`) replicas |
| `attempt-2/sizing.json`, `attempt-2/preflight.json` | replica sizing and the twelve simultaneous preflight bounds |
| `attempt-2/scoring-reference.json` | the independent scoring statistics at `N = 32` and `128` |
| `attempt-2/result.json` | the accepted verdict, the qualification-input record and its digest |

Every histogram row is one checkpoint (`t1`, `t2`, `t3`), and column `k`
counts the replicas with occupation index `k`.

## Checksums (SHA-256)

```text
d4a493349f635d7f5ee3fcec684faead87d69e55cd46ee071bc164e7d5b5bfd8  calibration.json
167854094af157810f3bafd69b8b56ec3e0064154495cab8e00c20cb2f2a74e7  exact.json
6cb03c54a680c839e6f9a947664c61d7448596eddac8943085d1b361f1ce526c  expansion.json
937b50563a18c0e83586c2bdd4e79aff3b105cd77fc90e4b3459ad430123fdad  attempt-2/count-oracle.json
aadf0896278b66a343a5900c6d203849e811378f64fc5b4a305fc083be808c7e  attempt-2/design.json
c5d45f1e258e0675727ee2ba7198e6766d2eda3cac5a1fd828bee0fb9de475e6  attempt-2/hist-1-8.npy
da28e3816001f193145a52c777630523c243d2e14a2143c5d49ef1b02e753257  attempt-2/hist-2-128.npy
44a5ae4ec81ab61203c38e5b437982f726e44627e0cdf5366c15cdbfe6afa018  attempt-2/hist-2-32.npy
947f69bfeab7ffdd51e4a8787b102820225eb767c03a51d91462536a3e472d00  attempt-2/hist-3-128.npy
064bfbe274cadbb557ef765b8e5f4801dc0b0250d84fa377a2ef950c36218896  attempt-2/hist-3-32.npy
0c2929705c93598c8f992536cdd1fe1e8aaa5659c80caff893e689c906cd3010  attempt-2/hist-4-128.npy
48058180c18d5fa736700c65b587548c8b5b8ddd7ad0dc555c8b790a1623bdad  attempt-2/hist-4-32.npy
ecbffe29a3c0cb39acdd4b3068a3b5db335eb64d5fd332ff526562084e7b5a61  attempt-2/preflight.json
91d1007c5036d49a1188666aec73ffeec87f54364316776164e514b0722d2d03  attempt-2/result.json
9df1b7dab703a44f8a422a57964831df408d74fea4bb642e89ef50ea2ee24c14  attempt-2/scoring-reference.json
f8dff280353ba442b5c53d9ffc854e2121e3dc63e82049cfe7fd40b585c825f4  attempt-2/sizing.json
```
