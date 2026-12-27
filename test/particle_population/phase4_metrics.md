# Phase 4 unchanged M0 history extraction

Use this extractor for the 60 s numerical precision study in [the population-control proposal §5–6](../../src/pic/ecsim/PARTICLE_POPULATION_CONTROL_PROPOSAL.md). It covers the native constrained AMR and composite nodal ECSIM advances in the Moon-centred frame, for both the empty domain and trajectory-absorbing sphere. The ordinary [lunar plasma sampler](../../srcMoonPlasma/README.md) supplies post-push owned-leaf moments and cumulative surface fluence. The shared wind adapter logs the corresponding boundary and solver events after each production push. This is a numerical check of unchanged M0. No external datasets or lunar exosphere tests enter the score.

## Run and verify

From the AMPS checkout, use Python 3.8 or later with the standard library.

```sh
out="$PWD/test_output/gc_pic/pc4.D2RqekEM"
case_dir="$out/runs/nodal-wind/8101"
/usr/bin/python3 -B test/particle_population/phase4_metrics.py "$case_dir" > "$out/B/nodal-wind-8101.json"
```

The strict case uses C16, a central 2:1 patch, four MPI ranks, one thread per rank, eight fine-volume markers per species, conservative weight transport and characteristic walls with all six reservoirs. Both solvers use the prescribed upstream wind and magnetic field, relative field current and standard disabled population control. The extractor cross-checks the linked setup receipt against the hashed input deck, and checks the linked executable fingerprint. It expects a successful process exit. When the Phase 4 launcher supplies a completed ordinary-data seal, the extractor verifies the seal and each consumed file. The run manifest and linked build retain the revision, executable, layout and RNG seed. Use a fresh result location for a distinct audit.

Read ordinary `plasma-STEP-rRANK.csv`, `science-history.csv`, `boundary-flux.tsv`, `field-boundary-work.tsv`, `spectrum-STEP.csv`, and the sphere's `surface-STEP.csv`, together with the startup, step solve and cumulative contact log. An observer-enabled case and its observer-disabled duplicate have the same ordinary metrics interface. The extractor runs after removal of temporary `population_*` tapes without checking their presence. The campaign launcher separately checks its emitted RNG receipts and preserves ordinary output fingerprints for duplicate comparison.

Run the arithmetic and rejection controls on an archived ordinary case with the absorber. The tests use the laboratory arithmetic of closed-form mixtures and perturb copies of numerical run files to exercise rejection. These copies are explicitly test inputs.

```sh
archive="$PWD/test_output/gc_pic/pc2.ThwK6ero/D/final/nodal-sphere/ordinary"
/usr/bin/python3 -B test/particle_population/phase4_metrics_test.py --archive "$archive" -v
/usr/bin/python3 -B test/particle_population/phase4_metrics.py --diagnostic "$archive"
```

Diagnostic mode audits a complete archived clock and mesh using the same calculations. Its output uses `SKIPPED` for Phase 4 scoring even if the mechanical checks meet their limits. A run without an exit receipt also returns `SKIPPED`. A completed mechanical gate exceedance returns `FAIL`. A nonzero process exit, malformed or incomplete output after a successful exit, wrong schema or corrupted hash returns `ERROR`. The strict CLI exits with 0 for `PASS`, 1 for `FAIL`, 2 for `ERROR` and 3 for `SKIPPED`. Diagnostic mode returns 0 for `SKIPPED`.

## Metrics and window

- The scoring unit is a complete seed history. `primary` contains the arithmetic mean of each `primary_series` over the 20 samples at seconds 41–60. Every primary sample is required. Full `history` includes launch through 60 s at the ordinary cadence and identifies the startup portion separately.
- Sample masks use complete validated Cartesian leaf tiling. The nightly wake, outer wake, upstream and outlet definitions apply independently. The six patch-face slabs, patch core, downstream, lateral and combined union, and geometric surface band follow the proposal. The sphere case removes solid-centred leaves from these region averages. The whole-box ledgers include all leaves, and the solid-centre rule has no bearing on the accounting of cut cells.
- The inflow magnetic score is the square root of the full cell-volume mean of `|B-B0|²` in the positive-x patch-face slab. Regional density divides the total represented particle number by the full selected volume, including empty exterior leaves. Regional velocity weights each cell mean by its represented number. Upstream ion speed reports `-u_x` in km/s, along the prescribed wind.
- Pooled scalar temperature adds the represented-number-weighted variance of cell bulk velocities to the local scalar temperature using the simulation species mass. The local parallel and perpendicular temperatures retain the production cell-center magnetic directions, with their represented-weight coverage reported separately. A region with no particles has zero density and unavailable thermal and velocity estimates. A region with no cells is unavailable.
- Surface collection uses the area-integrated difference of consecutive cumulative fluence bins. Each difference is divided by the physical sampling interval. The 40 s sample is required as the first anchor for the 20 per-second increments over `(40,60]` s. Electron and proton rates use represented particles per second, and raw hit counts are computed separately from the cumulative contact ledger. Body-free collection is unavailable.
- `count_series` records the matching regional macro counts, equivalent effective counts and species hit increments. Effective count uses the unchanged equal-fine-weight M0 model, its production setup receipt, and the cross-check on represented weights. Per-cell count distributions keep empty cells visible. The ordinary sampler does not expose individual weights or ancestry, so effective-count estimates for adaptive or lineage-correlated populations require different records.

The independent accounting checks require exact macro count closure, signed face and store charge, and represented-number closure to 2 × 10⁻¹³ times initial inventory plus gross throughput. The spectrum includes both overflow bins and closes to 10⁻¹² of the represented inventory. Surface bin charge and the area-integrated fluence close against signed collection and total collected number. The true solve residual limit is 10⁻¹⁰. The normalized field and source work limits are 2 × 10⁻¹¹ per push. The output records the worst errors, limits, locations and failed gate counts. This audit covers ordinary M0 conservation, solver receipts and sampling. Production charge continuity, ancestry and convergence have their own campaign checks.
