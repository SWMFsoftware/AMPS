# B9 lighter-weight pilot

The resolved experiment holds the forward branch, physical density (600 m⁻³), wave seed (1 J magnetic), mesh, 100 s host step and 2,400 s horizon fixed. Doubling from 30 to 60 representatives per occupied node halves each particle's statistical weight. The eight archival seed keys are paired across the weight change. Growth and damping are opposite initial particle anisotropies. This is a development measurement: the scoring accuracy and maximum refusal probability have yet to be frozen.

A parallel analysis applies the same interval-work estimator to the integrated 250 m⁻³ deck at 60 and 80 representatives. Here there is one magnetic-energy owner. Before propagating the counts over an interval, each bin receives E_j = E_total I_j / ΣI, where I_j is the integral of the prescribed spectral shape over bin j. The master equation uses that local power, whereas the scalar owner pays −Σ_j ΔK_j / 2. Updating each bin independently would instead implement the resolved model.

The [full-window work diagnostic](B9_RESOLVED_WINDOW.md) defines the measured, conditioned and infinite-marker mean-field work. For each preparation the primary development estimate of finite-weight excess is conditioned live-minus-frozen work minus matched mean-field live-minus-frozen work, in joules. Its standard error is calculated across the eight independent full-window keys. Differences across weights keep the same keys paired. The stochastic work minus its conditional expectation provides a separate check. Intervals are marginal, two-sided Student intervals; none is a simultaneous qualification bound. A live batch refusal remains a trial outcome and prevents estimating a whole-ensemble work contrast from the survivors.

## Resolved result, 5 December 2026

All 32 native arms completed in 8.47 minutes wall time on eight slots. The two preparations each supplied eight complete live/frozen pairs. The upper one-sided 99% refusal probability per preparation is still 43.8%. Both new mean-field comparisons agreed with the independent B11 solver at all three cuts.

| Preparation, 60 representatives | Measured (mJ) | Conditioned (mJ) | Mean field (mJ) | Conditioned excess and marginal 95% interval (mJ) | Change in excess from 30, paired 95% interval (mJ) |
|---|---:|---:|---:|---:|---:|
| Growth | −3.85 | −5.28 | −15.19 | +9.91 [6.21, 13.62] | −20.34 [−31.26, −9.43] |
| Damping | −2.15 | −4.69 | −13.51 | +8.82 [3.96, 13.67] | −4.67 [−11.86, +2.52] |

The growth excess decreased from +61.52 to +30.26 to +9.91 mJ at 12, 30 and 60 representatives. The conditioned feedback regains the reference sign at 60. For damping the 12-representative ensemble had a refusal and the 30-to-60 shift remains uncertain. At 60 both excess point estimates are about 65% of the respective mean-field contrasts. The unconditioned measured contrasts have wide marginal intervals including zero. No asymptotic error law or small refusal limit is established by these data.

[Resolved results](../../../test_output/srcSEP/b9-weight-pilot.feqt7C7v/resolved-audit/results.json) · [Build provenance](../../../test_output/srcSEP/b9-weight-pilot.feqt7C7v/provenance.json)

## Integrated result

All 64 integrated arms completed and reproduced the archived native traces byte for byte. Native replay took 16.31 minutes on eight slots. At 80 representatives the estimated conditioned excess was +0.004 mJ (marginal 95% interval −0.480 to +0.489) for growth and −0.248 mJ (−0.609 to +0.112) for damping. The independent matched contrasts were −0.607 and −0.600 mJ respectively.

| 60→80 change in work contrast | From realized work, mJ (marginal 95% interval) | From conditional expected work, mJ (marginal 95% interval) | Standard error reduction |
|---|---:|---:|---:|
| Growth | +0.047 [−2.490, +2.584] | −0.055 [−0.682, +0.573] | 1.073 to 0.265 mJ (4.0×) |
| Damping | +0.230 [−1.526, +1.986] | −0.098 [−0.783, +0.586] | 0.743 to 0.290 mJ (2.6×) |

Thus the estimator improves precision on this pilot, but the paired intervals still allow a weight effect as large as the physical signal. A powered native verdict requires predeclared accuracy and refusal limits, disjoint scoring seeds and a complete resource budget. The 24.79 minutes of native wall time here measure the two diagnostic campaigns, excluding build, analysis and formal scoring overhead.

[Integrated results](../../../test_output/srcSEP/b9-weight-pilot.feqt7C7v/integrated-audit/results.json) · [Passing B9 source suite](../../../test_output/srcSEP/b9-weight-pilot.feqt7C7v/source-final.log)

The first source run exposed an arithmetic-order difference of 2.65 × 10⁻²² J in a new exact-equality unit check. The test now constructs the normalized shape once, following its declared fixture, and retains exact equality. The complete B9 source target subsequently passed, including the strict and sanitizer exchange runs and all eight existing planted faults.

## 120-representative follow-up

The second resolved doubling uses the same eight keys and 32 live/frozen arms. Its 141,840 markers occupy one cell. The diagnostic population-control ceiling is set to 200,000 for this case so the normal merge controller leaves the cohort intact. The work audit independently checks identity, weight, endpoints, and the energy paid by each bin. It reconstructs the previous 60-representative contrasts from the hashed per-seed arrays before subtracting them from the new results.

To reproduce this follow-up, pass `--resolved-count 120` to the resolved native runner and supply the previous 60-representative audit directory as the comparison baseline:

```sh
python3 -B srcSEP/test/b9/run_weight_pilot.py /path/to/amps /tmp/b9-r120-native resolved --resolved-count 120
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/b9/audit_weight_pilot.py \
  /tmp/b9-r120-native test_output/srcSEP/b9-refinement.9KZCP5LP/paired \
  test_output/srcSEP/b9-weight-pilot.feqt7C7v/resolved-audit /tmp/b9-r120-audit
```

All 32 native arms and their audits completed. Native wall time was 10.76 minutes on eight slots. The entries below are live minus frozen at 2,400 s. Excess is the conditional expected work contrast minus the matched mean-field contrast. Intervals are marginal, paired across the eight seed keys where levels are compared.

| Preparation | Measured work (mJ) | Conditioned work (mJ) | Mean field (mJ) | Excess at 120, marginal 95% interval (mJ) | Change from 60, marginal 95% interval (mJ) |
|---|---:|---:|---:|---:|---:|
| Growth | −13.52 | −11.40 | −15.19 | +3.79 [−0.19, +7.77] | −6.12 [−9.25, −2.99] |
| Damping | −7.08 | −8.50 | −13.51 | +5.01 [+1.69, +8.32] | −3.81 [−10.60, +2.97] |

Growth shows a resolved reduction with lighter markers. Damping retains a positive excess and its paired change includes zero. Eight live samples per preparation with zero refusals still allow a 43.8% one-sided 99% upper refusal probability. Formal bias and refusal gates remain open.

[120-representative results](../../../test_output/srcSEP/b9-r120.dTbUXypj/audit/results.json) · [Build provenance](../../../test_output/srcSEP/b9-r120.dTbUXypj/provenance.json)

## 240-representative follow-up

The 240-representative case halves each marker's statistical weight at fixed physical density. It uses the same eight keys as the 120-representative campaign, the same 24 intervals of 100 s, and both signs of anisotropy. There are 283,680 markers in the cell. This diagnostic sets the merge ceiling to 400,000 and counts the initial marker records in the first live arm. That arm runs alone under GNU time. The runner records its peak resident memory and compares the estimated eight-process demand with available memory before launching the remaining arms. The first arm is included once in the paired analysis. The audit checks the actual endpoint cohorts and applies the existing work and refusal criteria.

```sh
python3 -B srcSEP/test/b9/run_weight_pilot.py /path/to/amps /tmp/b9-r240-native resolved --resolved-count 240
OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/b9/audit_weight_pilot.py \
  /tmp/b9-r240-native test_output/srcSEP/b9-refinement.9KZCP5LP/paired \
  test_output/srcSEP/b9-r120.dTbUXypj/audit /tmp/b9-r240-audit
```

All 32 native arms completed in 23.82 minutes, including the serial capacity check. Peak resident memory in that first arm was 7.66 GiB. All 32 work audits passed; both mean-field histories agreed with the independent B11 solver at the three diagnostic cuts.

| Preparation | Measured work (mJ) | Conditioned work (mJ) | Mean field (mJ) | Excess at 240, marginal 95% interval (mJ) | Change from 120, marginal 95% interval (mJ) |
|---|---:|---:|---:|---:|---:|
| Growth | −12.31 | −10.87 | −15.19 | +4.31 [+1.83, +6.80] | +0.52 [−4.80, +5.85] |
| Damping | −16.53 | −11.17 | −13.51 | +2.34 [−0.34, +5.03] | −2.66 [−5.49, +0.16] |

Both weight-shift intervals include zero. Growth retains a positive conditioned excess at 240. Damping's excess point estimate fell, but its paired interval allows a small increase. Each preparation had zero refusals among eight live trials, giving the same one-sided 99% upper refusal probability of 43.8%.

[240-representative results](../../../test_output/srcSEP/b9-r240.nyloXNYQ/audit/results.json) · [Capacity](../../../test_output/srcSEP/b9-r240.nyloXNYQ/native/capacity.json) · [Build provenance](../../../test_output/srcSEP/b9-r240.nyloXNYQ/provenance.json)

## Independent damping replication and growth localization

The damping replication uses keys 372605000–372605007 at both marker levels and in both wave arms. These development keys are disjoint from the previous eight keys. The native executable is identical to the 240-representative pilot. The primary observable in joules at 2,400 s is the paired 240-minus-120 shift of the conditioned work excess. Report this new cohort first. The secondary estimate combines independent per-seed shifts across the two cohorts with a marginal Student interval on 16 pairs. Record every refused live trial. Any such refusal prevents estimating its full-cohort work contrast and the corresponding pooled contrast.

All 32 fresh native runs completed in 16.32 minutes on eight slots. All 32 work audits passed. Excess and paired shifts below are in mJ at 2,400 s, with marginal two-sided 95% intervals.

| Damping cohort | Excess at 120 | Excess at 240 | Paired 240-minus-120 shift |
|---|---:|---:|---:|
| Fresh eight | +2.15 | +4.24 | +2.09 [−0.06, +4.23] |
| Original eight | +5.01 | +2.34 | −2.66 [−5.49, +0.16] |
| Pooled sixteen | +3.58 | +3.29 | −0.29 [−2.31, +1.73] |

The fresh shift has the opposite sign from the original estimate. The pooled excess at 240 remains positive (+1.35 to +5.24 mJ). Zero full-window refusals among 16 live seeds at each level give a marginal 99% upper refusal probability of 25.0% at that level. [Fresh and pooled results](../../../test_output/srcSEP/b9-damping-repeat.lnOo38BW/damping-summary.json) · [Bin and time attribution](../../../test_output/srcSEP/b9-damping-repeat.lnOo38BW/growth-attribution.json)

The growth calculation uses the eight original keys. For each native bin and 100 s interval, subtract the matched mean-field work from the conditional work in each arm, then subtract frozen from live. Check that the wave, population and interaction terms sum to that excess and that summing over bins reproduces the archived cumulative history. Rank signed bin contributions by absolute magnitude; the resulting ranking is exploratory. At 120 representatives the three successive 800 s windows contributed +1.44, +1.48 and +0.87 mJ. At 240 they contributed +0.48, +2.12 and +1.71 mJ. Bin 36 contributed +3.06 and +1.17 mJ respectively. The largest contribution at 240 was bin 34 (+1.82 mJ, marginal 95% interval −1.58 to +5.22 mJ).

```sh
low=test_output/srcSEP/b9-r120.dTbUXypj/audit
high=test_output/srcSEP/b9-r240.nyloXNYQ/audit
q=$(mktemp -d test_output/srcSEP/b9-damping-repeat.XXXXXXXX)
python3 -B srcSEP/test/b9/run_weight_pilot.py /path/to/amps "$q/native" resolved --fresh-damping
export OPENBLAS_NUM_THREADS=1
/usr/bin/python3 -B srcSEP/test/b9/audit_weight_pilot.py "$q/native" test_output/srcSEP/b9-refinement.9KZCP5LP/paired "$low" "$q/audit"
/usr/bin/python3 -B srcSEP/test/b9/analyze_weight_repeat.py "$low" "$high" "$q/growth-attribution.json"
# Pool only when all required live and frozen arms completed.
/usr/bin/python3 -B srcSEP/test/b9/analyze_weight_repeat.py "$low" "$high" "$q/damping-summary.json" --repeat "$q/audit"
```

## Resolved 100-to-50 s host-step refinement

At 240 representatives and 600 m⁻³, compare the original eight full-window live/frozen keys for each preparation. The new arm holds the wave coefficients fixed for each 50 s host interval and publishes twice as often. Particle work and opposite wave payments use the unchanged B9 exchange. Discrete mean-field propagation uses the actual host interval, with conditional occupations propagated by exp(Δt Q). The measured work still comes from net crossings recovered from endpoint populations. Check the mean-field work of each arm against the independent B11 integrator at 800, 1,600 and 2,400 s.

Let C be the conditional live-minus-frozen work in joules and M the corresponding matched mean-field contrast. At common physical cuts compute the per-seed difference (C₅₀ − M₅₀) − (C₁₀₀ − M₁₀₀) before calculating its marginal Student interval. Report M₅₀ − M₁₀₀ separately. The primary cut is 2,400 s; the other two cuts describe when the difference develops. Any refused arm stays in the refusal tally and prevents estimating a whole-cohort work contrast from that group's survivors.

```sh
q=$(mktemp -d test_output/srcSEP/b9-host50.XXXXXXXX)
old=test_output/srcSEP/b9-r240.nyloXNYQ
archive=test_output/srcSEP/b9-refinement.9KZCP5LP/paired
export OPENBLAS_NUM_THREADS=1
/usr/bin/python3 -B srcSEP/test/b9/audit_weight_pilot.py "$old/native" "$archive" test_output/srcSEP/b9-r120.dTbUXypj/audit "$q/replay100"
python3 -B srcSEP/test/b9/run_weight_pilot.py /path/to/amps "$q/native" resolved --resolved-count 240 --host-s 50
/usr/bin/python3 -B srcSEP/test/b9/audit_weight_pilot.py "$q/native" "$archive" "$q/replay100" "$q/audit50"
```

The first 50 s audit exposed a BDF accuracy failure at the 2,400 s damping live cut: with solver relative tolerance 10⁻⁹, its work differed from the generator exponential by 1.373×10⁻⁸ J. Tightening relative tolerance to 10⁻¹¹ reduced the difference to 1.69×10⁻¹⁰ J; a check at 10⁻¹² gave 1.71×10⁻¹¹ J. The 50 s audit uses 10⁻¹¹ with the original 10⁻⁸ J absolute acceptance bound. The 100 s replay retains the archived reference settings. [Solver precision study](../../../test_output/srcSEP/b9-host50.r1uf1J5a/reference-precision.json)

All 32 native arms and final work audits passed. Native wall time was 48.34 minutes, including the 8.25-minute serial timing arm. Each sign had eight full-window live trials and zero refusals (one-sided 99% upper bound 43.8% per sign). The table gives changes from 100 to 50 s in mJ. Intervals on excess shifts are paired, marginal 95% Student intervals.

| Cut (s) | Growth mean-field shift | Growth excess shift | Damping mean-field shift | Damping excess shift |
|---:|---:|---:|---:|---:|
| 800 | −0.144 | +0.417 [+0.060, +0.774] | −0.122 | +0.486 [−0.015, +0.986] |
| 1,600 | −0.266 | +0.376 [−0.302, +1.055] | −0.195 | +0.169 [−0.842, +1.179] |
| 2,400 | −0.365 | +0.859 [−0.053, +1.771] | −0.240 | +0.370 [−1.242, +1.982] |

At 50 s the remaining 2,400 s excess was +5.173 mJ for growth and +2.711 mJ for damping. Both primary shift intervals include zero. The 800 s growth interval is descriptive and has no multiple-cut adjustment. [Final audit](../../../test_output/srcSEP/b9-host50.r1uf1J5a/audit50-refined/results.json) · [Provenance](../../../test_output/srcSEP/b9-host50.r1uf1J5a/provenance-final.json)

## Resolved 25 s host step

The third time level keeps the same 240 representatives, 600 m⁻³ density, single forward wave branch and eight paired seed keys as the 50 s run. Only the duration of a frozen-wave host interval changes. The 96 intervals span 2,400 s, with 800 and 1,600 s as secondary cuts. Compare the paired 25-minus-50 s shift in conditioned excess using each arm's own step-matched mean-field work. An independent nodal generator exponential and the B11 BDF reference must agree to 10⁻⁸ J for both preparations, both arms and all three cuts. If a native arm refuses, retain its reason and withhold the corresponding whole-cohort contrast. A third same-sign level permits an observed reference order log₂[(M₁₀₀ − M₅₀)/(M₅₀ − M₂₅)], where M is the mean-field live-minus-frozen work at the same physical time. Estimating an order for sampled native excess additionally requires resolved successive changes.

```sh
q=$(mktemp -d test_output/srcSEP/b9-host25.XXXXXXXX)
export OPENBLAS_NUM_THREADS=1
python3 -B srcSEP/test/b9/run_weight_pilot.py /path/to/amps "$q/native" resolved --resolved-count 240 --host-s 25 --slots 8
/usr/bin/python3 -B srcSEP/test/b9/audit_weight_pilot.py "$q/native" test_output/srcSEP/b9-refinement.9KZCP5LP/paired test_output/srcSEP/b9-host50.r1uf1J5a/audit50-refined "$q/audit25"
```

[Preflight](../../../test_output/srcSEP/b9-host25.b2QPleHq/reference-check.json) · [Native run manifest](../../../test_output/srcSEP/b9-host25.b2QPleHq/native/manifest.json)

32/32 native arms completed and passed the particle/wave audit; 0 refused. Native time was 81.64 minutes, including the serial timing arm. Growth final paired excess change +0.685 mJ [+0.067, +1.303]. Damping final paired excess change +0.276 mJ [-1.093, +1.645]. Marginal 95% intervals are paired across the eight full-window keys.

| Preparation | Time (s) | Mean-field 25−50 shift (mJ) | Excess at 25 s (mJ) | Paired excess change (mJ) | Mean-field order |
|---|---:|---:|---:|---:|---:|
| Growth | 800 | -0.072 | +1.041 | +0.146 [-0.143, +0.435] | 0.994 |
| Growth | 1600 | -0.133 | +3.546 | +0.568 [+0.171, +0.965] | 0.995 |
| Growth | 2400 | -0.183 | +5.858 | +0.685 [+0.067, +1.303] | 0.996 |
| Damping | 800 | -0.061 | +1.460 | +0.086 [-0.462, +0.634] | 1.010 |
| Damping | 1600 | -0.097 | +2.285 | -0.126 [-1.061, +0.809] | 1.009 |
| Damping | 2400 | -0.119 | +2.987 | +0.276 [-1.093, +1.645] | 1.008 |

[Three-level results](../../../test_output/srcSEP/b9-host25.b2QPleHq/three-level-results.json) · [Full audit](../../../test_output/srcSEP/b9-host25.b2QPleHq/audit25/results.json)

## Replay and checks

Each native preparation uses one MPI rank and one thread. The runner uses at most eight concurrent slots. Run the two native campaigns sequentially to measure wall time with the same slot count. Each result needs a new destination. The audit can overlap completed trials via the optional `--follow` switch.

```sh
archive=test_output/srcSEP/b9-refinement.9KZCP5LP/paired
baseline=test_output/srcSEP/b9-bin-window.JNLiqO86/audit
for storage in resolved integrated; do
  python3 -B srcSEP/test/b9/run_weight_pilot.py /path/to/amps "/tmp/native-$storage" "$storage"
  OPENBLAS_NUM_THREADS=1 /usr/bin/python3 -B srcSEP/test/b9/audit_weight_pilot.py \
    "/tmp/native-$storage" "$archive" "$baseline" "/tmp/audit-$storage"
done
make -C srcSEP test-b9-legacy-exchange B11_PYTHON=/usr/bin/python3
```

For the new resolved setting the audit checks particle velocities, weights, plasma-frame kinetic work, wave readbacks and the initial cohort using the B11 artifact scorer. For integrated storage it requires byte-identical endpoint particle, wave and aggregate work files against the archived runs. For both representations it independently reconstructs occupation at the endpoints, verifies each interval's work against the appropriate wave owner, checks that the arms agree before the first update and compares the mean-field solver against the independent B11 integrator at 800, 1,600 and 2,400 s. The NPZ files retain per-seed interval and resonant-bin work. The native manifest, outcomes, runtimes, hashes and matched-key statistics are retained alongside them.
