# Long-window diagonal charge replay

The replay links the production diagonal merge planner and consumes unchanged `population_*_v1` observer tapes. It uses the Phase 3 tape parser, trajectory IDs, fixed-field reset and evolving forecasts, SI charge deposit, independent laboratory-midpoint witness, and directed-rounding interval decisions. It leaves the tape and the linked simulation untouched.

The long replay accepts four-rank C16 fixed 2:1 AMR runs with 600 pushes at 0.1 s and ordinary outputs every 10 pushes. The linked manifest and deck must identify the requested solver, body, seed and disabled population policy. The campaign expects 8101–8108 and 8201–8208 for each of `native-wind`, `native-sphere`, `nodal-wind` and `nodal-sphere`. Same-seed observer-off controls are evaluated separately from the charge replay.

## Window and status contract

- Read the launch and each consecutive post-transport state. Independently check the recorded current with the actual pre/post velocities, validate tape lineage and event order, and assemble the OFF defect on the actual independent-master trace.
- Replay M1b and M2b, each as reset and evolving. Preserve the existing diagonal 16-to-15, three-attempt, ratio-four policy with target 27. Repeat the signed sum on each assembled master before any magnitude or maximum.
- Evaluate 600 single pushes, 600 prefixes from push 1, and 200 prefixes from push 401, with inclusive push indices. The two full windows are `[1, 600]` and `[401, 600]`. Their Phase 3-style leaf interval and master-prefix maps are retained separately.
- Apply the original provisional 10% criterion to every leaf for each trial and channel, using its complete constrained master support. Relative distributions use only positive baseline maxima. Retain zero denominators and unresolved intervals explicitly. Direct same-master comparisons are additional diagnostics. The original criterion uses the full leaf support.
- `charge-windows.tsv` retains all interval summary groups, counts, regional and global distributions, worst ratios and largest prefix charge witnesses. `charge-steps.tsv` and `charge-activity.tsv` reconcile accepted groups, removals, scope membership, suppression and the original midpoint gate. The runner independently checks window coverage, regional count closure and the exported terminal leaf decisions. It records the exact input hashes, linked deck, offline executable identity, log and `result.json`. The long layout gives 129,024,000 leaf checks and 133,476,000 master checks per history, before regional breakdowns.
- Exit 0 means the fixed-field leaf diagnostic passed. Exit 1 reports a resolved charge exceedance or laboratory midpoint discrepancy. Exit 2 reports an execution or evidence error. Exit 77 reports missing input or unresolved charge intervals. A completed diagnostic remains provisional and outside live intervention qualification.

## Run

Use a fresh build and fresh output path. `TAPE` is the completed observer-on directory containing `run.in`, `run_manifest.json`, `science-history.csv` and the observer files.

```sh
here=/absolute/path/to/AMPS/test/particle_population
exe=$(bash "$here/phase4_charge_compile.sh" /absolute/path/to/new-charge-build)
/usr/bin/python3 -B "$here/phase4_charge_run.py" TAPE NEW_OUTPUT \
  --case native-sphere --seed 8101 --executable "$exe"
/usr/bin/python3 -B "$here/phase4_charge_audit.py" ALL_CHARGE_OUTPUTS NEW_CAMPAIGN_JSON
```

The build uses GCC with C++17, `-O3`, link-time optimization, and fast math and FP contraction disabled. The replay is single-process and needs neither an MPI library nor a new linked run. Campaign aggregation checks all 64 case/seed identities and preserves missing receipts as SKIPPED. Its JSON can also be produced before the campaign finishes.

The explicit `--short-fixture` option expects the Phase 2 three-push layout with sampling every push. It produces an engineering check only and is excluded from the 64-history aggregation.
