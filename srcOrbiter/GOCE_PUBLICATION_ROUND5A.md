# Round 5A. GOCE numerical audit and late-window pilot

## Scope and decision

The independent calculation reproduced the archived arithmetic on all 300
development trajectories. The production sampling window remains open for
review of the numerical error budget. The October 30 independent comparison
remains **SKIPPED** with zero epochs evaluated.

The audit reads native files from the [Round 4 campaign](GOCE_PUBLICATION_ROUND4A_CAMPAIGN.md).
It uses Python's standard library. It reconstructs the spacecraft force from
the per-species momentum accumulators with compensated summation, computes
signed projections and integrates adjacent UTC intervals directly. The
campaign's native reader and comparison routines are excluded from this
calculation. Both computations use the original archived physical states,
flight tangent and October 28–29 CCD reduction. Their agreement measures
reproducibility of the numerical operations. Calibration, flight corrections
and orbital state reconstruction require their own evidence.

## What was checked

The [audit](tool/goce_publication_round5a.py) fixes the original plan digest
and checks the archived build, linked executable, normal-flux source files,
species input, BDF, two-orbit runtime deck, geophysical inputs, 50 original
states, and all 300 case-specific condition hashes. It cross-checks 1,800
rank identifiers, six MPI ranks and one OpenMP thread per rank, the case and
wall selection, the six models' coefficient echoes, the neutral gas inputs,
and the identity of the realized AMR mesh. All 3,000 per-run file digests
matched. All 300 volume meshes had the same SHA-256 digest.

At every epoch the archived ECEF-to-GRF transform must be a proper rotation.
With the declared co-rotation and zero relative wind, the gas velocity is
the negative rotated ECEF velocity. The archived inertial flight direction
in the gradiometer frame (GRF) must be a unit vector. Its projection of the
gas-on-body force in newtons gives positive deceleration in µm/s² after
multiplication by −10⁶ and division by the archived mass of 1,002.152 kg.
The distinct gas-direction projection gives drag. The audit recomputes
density from all seven species and verifies the native drag coefficient
with that density, relative speed and projected area.

The 3,000 native records include startup. Sampling slot one precedes the
first particle move. The 900 scored records span moves 2,575–5,574 in
three equal windows of 1,000 moves per trajectory. They contain 244,249,419
model impacts. The checks include species and normal/tangential force
closure, hit counts and opposite gas and wall translational power signs.

| Recomputed quantity | Largest absolute discrepancy |
|---|---:|
| Species momentum sum and native Cartesian force, all windows | 1.3531 × 10⁻¹⁶ N |
| Species momentum sum and normal plus tangential total force | 4.1634 × 10⁻¹⁷ N |
| Exported three-window Cartesian mean | 8.3267 × 10⁻¹⁷ N |
| Along-track deceleration | 7.8160 × 10⁻¹⁴ µm/s² |
| Time-weighted mean deceleration residual | 1.3323 × 10⁻¹⁴ µm/s² |
| Time-weighted root mean square residual | 1.0659 × 10⁻¹⁴ µm/s² |
| Integral of the signed acceleration residual | 1.4572 × 10⁻¹⁶ m/s |

Each accelerometer pair contributes 50 epochs per wall law. The resulting
600 diagnostic comparisons span 10,659.807165 s. Trapezoidal integration
uses adjacent UTC intervals of 217.547085 s. Relative residuals divide
the difference of modeled and raw CCD decelerations by the raw CCD
deceleration at each epoch. All denominators were positive. The signed
along-track acceleration integral reverses the deceleration sign. All
12 time-weighted rows were reproduced. The discrepancies above quantify
floating-point readback agreement. They cannot estimate Monte Carlo
uncertainty or physical prediction error.

[Audit manifest](../test_output/srcOrbiter/goce-publication-r5a-20261225/independent/summary.json)
· [Independent force table](../test_output/srcOrbiter/goce-publication-r5a-20261225/independent/forces.csv)
· [Recomputed comparison metrics](../test_output/srcOrbiter/goce-publication-r5a-20261225/independent/metrics.csv).

## Independent late-window variance pilot

The [pilot plan](../test_output/srcOrbiter/goce-publication-r5a-20261225/plan.json)
was frozen at 04:13:57 UTC on December 26, 2026. Its SHA-256 digest is
`8d568b15c25b257f6b162cbddab4be2e94d144e3adae22d1abd3f5bf5c5b1c62`.
The [launcher](tool/goce_publication_round5a_pilot.py) uses the archived
corrected normal-drift inlet, MT generator, N500 particle setting and
400 K DRIA control with energy accommodation 0.82. Physical conditions
follow the Round 2 reference states at 013, 025 and 038. Only seed and
requested stopping iteration change from their long-window templates.
The first 36 new rank identifiers run from 2016500000 through 2016500035.
No overlap was found in the earlier GOCE plan reservations or the scanned
archive input and seed ledgers. Each trajectory runs on six MPI ranks with
one OpenMP thread per rank.

Each state receives two new trajectories, the minimum for a sample
variance of the paired contrast. Each trajectory supplies one signed
difference of later minus earlier mean deceleration. The early block
(W1–W3) spans moves 2,575–5,574. The late block (W4–W6) spans moves
5,575–8,574. Pairing preserves covariance between blocks. The measured
standard deviation of the two differences at a state has one degree of
freedom. Its sampling uncertainty precludes a stable estimate of the
required confirmatory exposure. The prior 0.2% scale concerns statistical
precision. Selection of a startup-bias margin awaits review of the error
budget. Neither the pilot nor the campaign establishes window equivalence
across all 50 states and six wall laws.

The three lower-priority workers started at 04:26:43 UTC on December 26. They used
disjoint six-core groups 0–5, 6–11 and 12–17. A concurrent second start
exited on the three lane locks before creating any duplicate MPI jobs.
All six trajectories passed native audit by 05:50:00 UTC (23:50 CST
on December 25). A fresh readback reproduced the force-window table,
paired contrasts, three-state summary and provenance manifest byte for
byte. An independent calculation summing native species momentum rates
over each 3,000-move block reproduced all six paired differences and
the state means and sample standard deviations within 10⁻¹² µm/s².

| Epoch | Replicate 1 | Replicate 2 | Mean difference | Sample SD |
|---|---:|---:|---:|---:|
| 013 | +0.010192 | +0.018472 | +0.014332 | 0.005855 |
| 025 | +0.013800 | +0.006904 | +0.010352 | 0.004876 |
| 038 | +0.014266 | +0.055454 | +0.034860 | 0.029124 |

All entries are in µm/s². The later block gave higher deceleration in
all six runs. At 038 the two shifts differ by 0.041188 µm/s², so the
larger mean shift there warrants a particularly cautious interpretation.
The small sample leaves the population shift and production qualification
unresolved. The startup-bias tolerance remains open for error-budget review.

[Matched pilot runs](../test_output/srcOrbiter/goce-publication-r5a-20261225/report/pairs.csv)
· [State summary](../test_output/srcOrbiter/goce-publication-r5a-20261225/report/summary.csv)
· [Pilot manifest](../test_output/srcOrbiter/goce-publication-r5a-20261225/report/manifest.json).

## Reproduction

Run from the AMPS root with the archived input trees available. Use fresh
directories for readback. A completed archive is required for reporting.

```bash
root=test_output/srcOrbiter/goce-publication-r5a-20261225
/usr/bin/python3 -B srcOrbiter/test/test_goce_publication_round5a.py
/usr/bin/python3 -B srcOrbiter/tool/goce_publication_round5a.py "$root/independent-replay"
/usr/bin/python3 -B srcOrbiter/tool/goce_publication_round5a_pilot.py verify "$root"
/usr/bin/python3 -B srcOrbiter/tool/goce_publication_round5a_pilot.py report "$root" --output "$root/report-replay"
```

The registered native invocation used `prepare` then `start` with the same
pilot root. Preparation reserves the fixed seed block once. Starting
against the same frozen plan checks existing job locks and audited receipts.
A failed native attempt can be preserved and retried using
`start "$root" --lane N --retry-errors` with its original lane number.
Five focused checks cover projection sign and units, the UTC integral,
roster and finite-value rejection, window offsets and rank-seed separation.
