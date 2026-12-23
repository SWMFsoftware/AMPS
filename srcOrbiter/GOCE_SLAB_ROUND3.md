# Linked mixture superposition and V-groove verification

Round 3 tests the original V6 mixture additivity and V7 repeated-reflection requirements. Both use the Orbiter force-free cut-surface mover, corrected normal-drift flux and Mersenne Twister. Gas–gas collisions are disabled. The builds and output directories are isolated from prior slab and GOCE flight work.

## V6 mixture superposition at identical dimensional inflow

One pure gas calculation for each of O, N₂ and He is compared with a direct three-species mixture calculation. The velocity vector, gas temperature of 293 K, wall temperature of 300 K, physical number density of \(10^{14}\,\mathrm{m}^{-3}\) per gas, slab, time step and sampled window agree across the four calculations. The original oxygen state with \(S_O=5\) and 45° defines the common dimensional velocity. The N₂ and He speed ratios follow from their respective masses at that velocity. The exact DRIA and CLL coefficients remain those used in V4 and V5. Each case uses the final 1,000 native slots after 2,574 moves. The two pure O cases already used this exact flow and are reused by receipt with their original statistical results. The pure N₂ and He runs and both mixtures receive new independent seeds.

In the absence of intermolecular collisions and surface coupling, the expected force contributions add in newtons. Each force component and drag must satisfy \(|F_{\mathrm{mix}}-\sum_s F_s|\le 4\sqrt{\sigma_{\mathrm{mix}}^2+\sum_s\sigma_s^2}\). An independent-seed variance is available from the native per-hit statistics for these convex-slab estimators. The mixture's species-resolved forces are also compared with the corresponding pure runs using the two standard errors in quadrature. The runner audits the native mesh, species set, density, temperatures, coefficients, molecular masses, sample windows and physical time-step echoes. All active species retain the same density within the corresponding pure and mixture pressure sums.

All six fresh native cases passed their build, input, output and force-bookkeeping audits. Both original pure-O cases retained their receipt hashes. The two DRIA and CLL total-force comparisons passed all Cartesian and drag criteria. The direct mixture and pure-sum drag estimates were \(2.29664\times10^{-4}\) and \(2.30390\times10^{-4}\) N for DRIA and \(1.88706\times10^{-4}\) and \(1.89619\times10^{-4}\) N for CLL. Their signed drag differences were −0.734 and −1.136 combined standard errors. All six species-level comparisons passed. [V6 native force report](../test_output/srcOrbiter/goce-v6-round3-native-20261222/report.json)

## V7 finite V-grooves

Each model/angle pair uses a closed one-metre-wide mitered pair of plates of thickness 0.10 m and finite span 1.50 m. The included angles are 60° and 90°. Two triangulated end regions at each y boundary close the solid volume. The inward panels, lips, end faces and rear faces are present in both the native calculation and the independent finite-body oracle. At the finite ends particles may escape, scatter from the material, or enter on a trajectory that reaches the cavity. The same BDF and its exact triangulation and normals are shared by the linked and reference setups. The runner compares the complete loaded connectivity and the actual mover normals from the native binary normals file with the fixture. See the [independent oracle derivation and convergence](GOCE_V7_ORACLE.md).

Pure O enters with \(\boldsymbol U=(0,0,-5\sqrt{2k_BT_g/m_O})\), \(T_g=293\) K and \(n=10^{14}\,\mathrm{m}^{-3}\). Specular reflection and fully accommodating thermal diffuse reflection at 300 K are tested separately. Each case uses a 1,000-slot force sample after 3,574 moves. The preceding disjoint 1,000-slot window provides an equal-exposure startup contrast. Each angle and law has eight independent AMPS seeds. Total force components and drag are compared to the independent ray quadrature with a combined four-standard-error gate. The standard errors are the between-seed error of the AMPS mean and the independent quadrature error. Impulses from the same multiply reflected molecule can be correlated. The per-impact covariance remains available as a diagnostic.

The diagnostic-only build reuses the GOCE convergence inventory's padding-byte marker and checksum normalization. It classifies the existing production callback's signed impulse as first or later and writes a force partition at the native force sampling boundary. It neither redraws scattering angles nor changes the mover or force reduction. The first seed for each of the four conditions is replayed with the uninstrumented pure O executable and compared by the SHA-256 of both native histories. In every instrumented sample the force and hit totals must close. The end-of-run molecular and reflected-particle inventories also must close. Report later-hit counts, force and the signed later fraction of total drag against the finite-groove oracle. The original V7 force criterion remains the formal acceptance test.

All 36 native runs completed and passed their audits on 22 December 2026. All four same-seed pairs produced byte-identical force and force-component histories. The eight-seed force comparisons passed the four-standard-error criterion in both angles and laws. The largest late-versus-previous drag change was 1.747 empirical paired standard errors, for the 90° specular groove. An independent Decimal readback of the native force and repeat records reproduced the drag contrasts and later-hit fractions. [Native report](../test_output/srcOrbiter/goce-v7-round3-native-20261222/report.json) · [Independent readback](../test_output/srcOrbiter/goce-v7-round3-native-20261222/independent-decimal-readback.json)

| Case | AMPS drag (µN) | Reference drag (µN) | Signed drag difference (combined SE) | Later-hit drag fraction, AMPS | Later-hit drag fraction, reference |
|---|---:|---:|---:|---:|---:|
| 60° specular | 66.240 | 66.257 | −0.170 | 63.073% | 63.071% |
| 60° diffuse | 42.433 | 42.416 | +0.269 | 4.895% | 4.905% |
| 90° specular | 86.051 | 86.167 | −1.389 | 43.012% | 43.030% |
| 90° diffuse | 56.399 | 56.295 | +1.977 | 2.997% | 2.996% |

## Reproduction

The commands run from the AMPS source root and use fresh output directories. The linked driver currently assigns V6 to cores 10–13 and V7 to cores 6–9 and 14–17.

```bash
archived=test_output/srcOrbiter/goce-convergence-normal-mt-builds-20261221/build-N500.json
purebuilds=test_output/srcOrbiter/goce-v5-pure-round2-20261222-builds
round2=test_output/srcOrbiter/goce-v4-v5-slab-round2-20261222
controls=test_output/srcOrbiter/goce-v5-pure-round2-20261222
builds=test_output/srcOrbiter/goce-slab-round3-build-replay
fixtures=test_output/srcOrbiter/goce-v7-round3-fixtures-ready-20261222
oracle=test_output/srcOrbiter/goce-v7-round3-oracle-symmetric-refined-20261222/oracle.json
v6=test_output/srcOrbiter/goce-v6-round3-replay
v7=test_output/srcOrbiter/goce-v7-round3-replay
/usr/bin/python3 -B srcOrbiter/test/goce_slab_round3.py build "$builds" "$archived" "$purebuilds/build-O_NRLMSIS.json"
/usr/bin/python3 -B srcOrbiter/test/goce_slab_round3_runs.py plan-v6 "$v6" "$builds" "$purebuilds" "$round2" "$controls"
/usr/bin/python3 -B srcOrbiter/test/goce_slab_round3_runs.py plan-v7 "$v7" "$builds" "$purebuilds" "$fixtures" "$oracle"
/usr/bin/python3 -B srcOrbiter/test/goce_slab_round3_runs.py run "$v6" &
/usr/bin/python3 -B srcOrbiter/test/goce_slab_round3_runs.py run "$v7" &
wait
```

Use the `report` subcommand with either native output directory to regenerate its current readout from the stored receipts. The separate geometry generator is `srcOrbiter/test/goce_groove_geometry.py`. Replaying the exact existing fixtures maintains their SHA-256 values and keeps the native and independent reference geometry aligned.
