# Phase 6 paired field trajectories

The absorbing-sphere impulse study uses the `srcMoonPlasma` C16 trajectory absorber and the native constrained AMR and composite nodal solvers. Each warm seed 8501–8508 uses an OFF trajectory, a downstream charge-diagonal single-sweep trajectory and a separately launched ordinary OFF duplicate. Compare seeds within the same solver. A separate phase gates live charge, response, counts and absorption. This analysis describes recorded field and current differences after those checks. The same program can inspect the short continuous arms and archived body-free cases.

## Recorded quantities

Read the ordinary cell-centre magnetic field in T, corner-average electric field in V/m and laboratory particle current in A/m². Check the setup and solver log, launch and inlet tuples, seed, executable, source revision, MPI/OpenMP layout, sample clock, complete leaf tiling and SHA-256 seals. Read edit times from the global population receipt. The mover and field solve precede the edit at completed push $k$. The sampled particle current may respond at $k$. The next solve can first respond at $k+1$. The two edited trajectories are compared with their own matched OFF controls. A case with no edit followed by a solve lacks exposure for the field comparison.

Use the Phase 4 fixed physical regions and complete simulation leaf volumes. Sphere regions exclude cells with centres inside or on the sphere. The `exterior` mask includes all remaining leaves. Use the same leaf IDs and rank owners in all arms. Scalar field values use the Moon-centred frame. The output reports B in nT, E in mV/m and J in A/m². Velocities, energetic quantities and collection are reported by the companion plasma and surface checks.

The paired difference at each leaf is active minus OFF. Retain its volume-weighted signed mean by Cartesian component, component and vector RMS, absolute component peaks and pointwise vector peak. Subtract the regional mean vector before computing the centred RMS to expose spatial variation hidden by cancellation. Independently centre and normalize each arm's spatial field pattern to unit weighted RMS. Half the squared distance between the resulting patterns equals one minus their spatial cosine, with 0 for proportional patterns of the same sign and 2 for opposite patterns. Null indicates at least one centred field below storage resolution. These pattern metrics describe snapshots and carry no detection decision. Report the maximum duplicate spatial pattern distance where it is defined.

## Numerical resolution and sensitivity

For each stored component, allow one binary64 spacing at each endpoint, calculated on the native SI values before unit conversion. The diagnostic writes the field doubles with 17 significant digits. The laboratory current is parsed into binary64 for analysis. Propagate the spacing allowance through the weighted norm or peak. For the centred RMS use the same RMS allowance, since spatial centring is an orthogonal projection in the volume-weighted norm. Pad the reductions for accumulated arithmetic. The empirical OFF envelope takes the largest observed absolute difference over the complete matched duplicate history for each quantity, region and metric. At a given stored time, a difference exceeds the descriptive floor if its magnitude is strictly greater than both its local arithmetic allowance and the corresponding empirical OFF envelope. An analysis with no matched duplicate retains all field differences and arithmetic allowances, with empirical assessments marked SKIPPED.

The JSON retains full per-seed histories, the earliest sampled maximum when values tie, the signed value at each absolute peak, threshold crossings after the first eligible push, and medians and ranges across paired seeds by solver. `PASS` in a metric assessment means both floors were available and assessed. The separate `over_floor_samples` field gives the count. Interpret threshold crossings as sampled numerical differences, which may reflect divergence with changing signed patterns. Arrival, propagation speeds and null bounds require linked sensitivity and transport evidence. The duplicate envelope applies to this solver, seed, fixture and layout.

The offline plant adds either a common positive $B_y$ offset or a volume-balanced opposite-sign $B_y$ pattern to stored baseline arrays. Both patterns have known signed mean and centred RMS before storage arithmetic. Test the fixed amplitude multipliers 0.25, 1, 4 and 16 applied to the greater applicable arithmetic and duplicate floor. The first eligible field sample supplies the input, with launch used when there is no later sampled exposure. Recovery must agree within the calculated resolution, including the 16-fold test above the relevant floor. No simulation state is changed. A linked zero-net-charge displacement intervention has its own result and requires its own controlled execution.

## Run the analysis

Use `/usr/bin/python3` with NumPy; no new AMPS build is required for the analysis. `BASELINE`, `ACTIVE` and `DUPLICATE` are completed and sealed run directories. `--event-push` optionally checks an independently known first edit against the receipt.

```bash
p=test/particle_population/phase6_sensitivity.py
/usr/bin/python3 -B "$p" pair "$BASELINE" "$ACTIVE" --duplicate "$DUPLICATE"
/usr/bin/python3 -B "$p" campaign "$RUNS" --workers 4 > "$OUT/impulse-sensitivity.json"
/usr/bin/python3 -B test/particle_population/phase6_sensitivity_test.py -v
```

The campaign uses `SOLVER-warm-SEED-baseline`, `SOLVER-warm-SEED-impulse` and `SOLVER-warm-SEED-ordinary` under `RUNS` by default. Use `--baselines` or `--duplicates` for separate roots, `--baseline-arm`, `--active-arm` or `--duplicate-arm` for explicit suffixes, and `--seeds` to select a documented subset. Two separately launched OFF arms are enough for an OFF-only repeatability check. A missing arm gives SKIPPED. An available arm with a damaged receipt or configuration mismatch gives ERROR. A violated numerical gate or failed analytic recovery gives FAIL. Case paths, manifests and numerical identities are preserved in the JSON.
