# Warm full-orbit wind energy attribution

This read-only diagnostic explains the existing 32-step periodic SW-1 physical screen. It uses the frozen paired experiment described in [FO_WIND_AND_FINE_EDGE.md](FO_WIND_AND_FINE_EDGE.md), including the previously reported failed arms. Its analysis contract was written after the terminal thermal verdicts were known and before computing the new stepwise partition. It adds no physical acceptance threshold.

## Inputs and procedure

Use all three laboratory, local-smoothed and advective currents at 16 and 64 markers/species/cell, seeds 101 and 203, moving and rest. Retain the original production source, binary, receipts and physical input identity. Compare at the same integer time and on the same seed, count and frame. Require identical starting field and particle fingerprints across estimators on each rank. Compare each moving run with its own rest evolution starting from the corresponding thermal draw; the two frames have different initial flow. Use the separately archived same-executable repeat of advective/moving/64/101 to describe the observed numerical spread. Two seeds give descriptive ranges only.

In Gaussian NORM units (c=1) let N=sum(w), u=sum(w v)/N and m be the species mass. Compute K_bulk=m N |u|²/2 and K_spread=m sum(w |v−u|²)/2 from independent raw second moments. Here the velocity variance is taken over the whole species in the periodic box; organized spatial variations in velocity contribute. Record all components of u and the fixed-launch-axis parallel and perpendicular temperatures. Report the recorded local-B parallel variance separately. The two projections use different directions whenever B fluctuates. Compare K_bulk+K_spread to the independently printed particle kinetic energy. Compare the change in electron kinetic energy over each push to the measured sum of w q dt E_mid·v_mid (SW1_ORBIT). The full-orbit monitor archives this particle work for electrons. Its ion counterpart is available as a kinetic-energy change.

Use the uniform initial B0 and E0=−u×B0 to initialize the electromagnetic energy. The production integer-state field energy after UpdateB and UpdateE is in APP_STATE at steps 1–32. Independently integrate the rank-owned corner E and centre B endpoint snapshots using delta F·(delta F+2F0) V/(8 pi), reporting E and B separately. Validate unique ownership. Check each step's change in species plus field energy against the solver's signed cumulative work −dt sum(V E_mid·(J_used−J_lab)); the laboratory correction is identically zero. Require a defect below 1e−10 of total initial kinetic plus electromagnetic energy as a bookkeeping check. Missing rows, inconsistent launches, failed certificates and incomplete ownership are errors. Compare the first step at which the difference of cumulative energy change across arms exceeds the greater of twice the maximum same-binary repeat difference for that channel and 1e−10 times the two runs' common initial total energy. This is an operational resolution for onset. Also report the first crossing of the existing 5% local or fixed-axis temperature limit as a diagnostic; the physical gate still scores step 32.

The existing rank snapshots contain full E and B only at 0 and 32. To separate the early electric and magnetic energy response, replay four steps at seed 101 and 64 markers with the same frozen executable, once per moving/rest and advective/local-smoothed combination. Only the duration and snapshot stride change (to four steps and one step). Require matching starting states and agreement in the recovered step-4 energy/temperature history with the longer parent run to 1e−8 of the initial total energy and 1e−6 percentage point, respectively. Preserve all four snapshots plus step zero and archive the exact changed parameters. This replay can distinguish field-energy uptake from species heating and ion deceleration. The integrated current-work record cannot by itself identify individual spatial source terms or a growing eigenmode.

## Replay

Run the following commands from the AMPS root with a Python interpreter providing NumPy. ARCHIVE points to the completed fo-priority1 campaign, and OUT is a fresh writable directory.

```bash
oracle=test/srcGCUniformOscillation/oracle/fo_wind_heating.py
python3 "$oracle" replay "$ARCHIVE" "$OUT"
python3 "$oracle" score "$ARCHIVE" "$OUT" "$OUT/attribution.json"
```

The replay uses four MPI ranks and one thread. PASS describes completed identities, provenance and replay checks. Preserve physical temperature failures from the original screen. Record observed channel differences individually; they are measurements, not criteria for promoting an estimator.
