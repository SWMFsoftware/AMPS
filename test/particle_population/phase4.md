# Phase 4 · disabled population baselines and charge replay

The four concurrent streams measure the natural spread of the C16 wind problem and test the immediate charge changes of one candidate on saved trajectories. This is a numerical development study. The reduced parameters describe a test plasma in the Moon-centred frame. These runs do not measure agreement with observations or predict an operational speedup.

| Stream | Field solver | Geometry | Live population policy |
|---|---|---|---|
| A | Constrained native | Wind without a sphere | None |
| B | Composite nodal | Wind without a sphere | None |
| C | Constrained native | Trajectory absorption on a sphere | None |
| D | Composite nodal | Trajectory absorption on a sphere | None |

All streams run the registered lunar application. The generated inputs use 16 coarse cells per axis on a 13,584 km cube. The fixed central 6,792 km patch replaces 512 coarse cells by 4,096 fine cells for a total of 7,680 leaves. Each exterior fine tile is loaded with eight independent marker sites per species, and every coarse cell covers eight such tiles. A launch site is shared by the electron and proton. The two species draw their velocities separately. In the two sphere streams the initial solid is excluded and the mover records first trajectory contact. The launch charge is paired. The downstream wake develops dynamically from the initially filled exterior.

The six faces supply the wind reservoir. The field advance uses the comoving current, characteristic electric closure, prescribed magnetic boundary and level-local reconstruction. Population edits and Gauss relocation remain off. The recorder samples every push separately from the ordinary one-second plasma outputs. Preserve the nightly inputs and their references.

## Launch and monitor

Start at a configured AMPS root with the normal SHARE checkout and build dependencies. The single-host launcher also uses Linux CPU topology, Open MPI, taskset, rsync, Python 3.8 or later and NumPy. Select a fresh output path on a large filesystem. A full capture takes tens of GiB per seed. Budget about a TiB of working space plus room for other applications. The initial launch requires four sets of four distinct physical cores. Replays add up to eight single-process jobs. Set REPLAY_WORKERS between 1 and 8 to limit the latter. The recorded elapsed times include shared-host interference, observation and file I/O.

```sh
campaign="$PWD/test_output/gc_pic/pc4.$(date -u +%Y%m%dT%H%M%SZ)"
bash test/particle_population/run_phase4.sh "$campaign"
```

The runner makes a private source copy, builds through the ordinary moon-plasma Table compile target and compiles the [offline charge evaluator](phase4_charge.md) separately. It checks the generated inputs and key domain before opening the four lanes. Use a second shell for the monitor with the same campaign path.

```sh
/usr/bin/python3 -B test/particle_population/phase4_status.py "$campaign"
tail -n 20 "$campaign/initial.log" "$campaign/pipeline.log"
```

The pipeline refreshes `STATUS.md` once a minute. A push count measures progress only. Inspect both logs and process IDs if progress stops. A completed exercise has a top-level `result.json`. Missing histories cannot be replaced by another seed, a short capture or a repeat from a different rank layout.

## Synchronization and evidence

1. Build one MPI-only executable. Record the source and SHARE revisions, hashes of the working source files, binary and libraries. The [key audit](phase4_keys.py) enumerates the exact C16 domain of the application generator, including all octant and reservoir clocks. The positions, velocities and injections give 262,144, 524,288 and 7,372,800 generator keys per seed. Compare the full sorted set across seeds, before sphere masking. The run also writes the observed count, sum and XOR fingerprint of every launch and inlet in `rng.json`. At fixed seed the two solvers must match on the launch in each geometry, and all four runs must agree on the injected tuples. These checks detect reused keys and misplaced inputs. They do not prove random variates are statistically independent.
2. Start both body-free jobs and then both sphere jobs concurrently. In each lane run seed 8101 with the observer, then repeat the same layout, solver, seed and time labels with the observer omitted. Authenticate the regular data. Require every ordinary CSV and TSV file, deterministic solver and particle receipts, counts and primary series to agree exactly before spending the remaining seeds in that lane. This repeat is a side-effect check.
3. Alternate 8101–8108 with 8201–8208 by pair index, counting the initial 8101 only once. Each trajectory uses four MPI ranks and one thread, 600 pushes of 0.1 s, and 61 ordinary samples including launch. The [extractor](phase4_metrics.md) verifies the complete history, per-species accounting, boundary work, field solver receipts, regional integration and energy records. A missing critical observable or unresolved scale withholds its margin.
4. Run the diagonal 16-to-15 ion planner on copies of those histories, for the downstream and expanded scopes independently. Reset and evolving replays answer different questions. The first starts each push from the unmodified particles. The second carries marker removals and changes of statistical weight forward along recorded trajectories. Neither feeds its new current or charge back to the next field solve. Archive 600 single-push windows, 600 prefixes from launch and 200 prefixes from push 401, including the full and late terminal maps. Keep the provisional 10% maximum-to-baseline comparison separate from the measured noise of the plasma statistics.
5. Pool only after the input and repeat checks. For each method and geometry, one complete seed history supplies one observation of each numerical metric. Ordinary samples at 41 through 60 s contribute to its average. Collection uses the increments over (40,60] s. Report time autocorrelation and effective sample counts as diagnostics. Do not count seconds, cells or the duplicate as independent seeds.

## Statistical decision

The [statistical scorer](phase4_statistics.py) forms eight differences by index and records the reverse differences too. For each metric it checks the sample dispersion and the variance identity using the group covariance. The fixed numerical margins use the two groups together, with equal weight per history.

| Metric | Margin |
|---|---|
| Inflow RMS of the magnetic perturbation | 0.03 nT |
| Upstream proton bulk speed | 2 km/s |
| Wake proton density divided by inlet density | Smaller of 0.003 or 5% of the pooled mean |
| Wake electron temperature | 5% of the smaller of the inlet temperature or the pooled mean, in kelvin |
| Electron and proton collection rates, separately | 1% of each species' pooled represented rate, sphere only |

For a descriptive independent-noise forecast, multiply the paired sample standard deviation by the one-sided chi-square factor for seven degrees of freedom. Include the repeat floor and use the Student critical value at upper tail probability 0.025/20. Report how many independent pairs the half-margin rule would require, including the 64-pair checkpoint. A future paired ON/OFF experiment must estimate its own shared-seed scatter and arithmetic uncertainty. The forecast cannot qualify that comparison.

## Storage and results

The pipeline uses at most two pending replays per lane and checks the free-space reserve before the next observed history. Keep all four complete 8101 tapes. For subsequent successful tapes, retain the inputs, executable, rank binding, ordinary outputs, charge maps and summaries, hashes of every replay input, trajectory endpoints and selected worst-event particle records. Only hashed transient arrays from a completed passing replay are retired. If a replay needs investigation, retain its inputs. Regenerate a retired tape from its archived `run.in`, executable and command in a fresh directory and verify its generated population files against `charge/input.sha256`. The full changing log and start timestamps are provenance for the original invocation.

The campaign saves `statistics.json`, `charge.json`, `charge-audit.json`, `A/realized-inputs.json` and `result.json`. The individual directories contain the detailed run and replay receipts. A scientific miss is FAIL. Malformed data or an execution failure is ERROR. Missing coverage is SKIPPED. A PASS on these diagnostics alone does not authorize live intervention or a change in any solver default.
