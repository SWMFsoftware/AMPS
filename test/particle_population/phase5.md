# Phase 5 · live ion population control in a body-free wind

This numerical development test uses the `srcMoonPlasma` full-orbit executable. It closes the transition from particle-only replay to active feedback in the two bounded solvers. In the original [population proposal](../../src/pic/ecsim/PARTICLE_POPULATION_CONTROL_PROPOSAL.md) this work is part of PC4. The sphere study called PC5 in that document is separate. Production lunar decks still use `particle_population = none`. No validation observation or lunar exosphere model is involved.

## What is compared

The experiment keeps the Phase 4 upstream parameters in the Moon-centred frame. A 13,584 km cube has 16 coarse cells per axis and a fixed central patch of width 6,792 km. The cell widths are 849 and 424.5 km. Replacing the central 512 cells with their eight children gives 7,680 physical leaves. The exterior starts filled with plasma. The uniform control uses 32 cells per axis and the same physical sampling tiles. Each species starts with 262,144 markers. The launch puts eight markers per species in each fine-cell volume and independently samples velocities for the two species.

Use the registered reduced plasma, flow of −300 km/s along x, guide field of 1.5 nT along y, reduced light speed of 3,000 km/s and mass ratio 16. Warm means 60,000 K for both species. Cold sets both input temperatures to zero. The timestep is 0.1 s. The comoving current, six-face reservoir, characteristic treatment of perturbations, conservative weight conversion, angular conventions and field reconstruction stay fixed. There is no absorbing body and no Gauss relocation. The four-rank runs use one thread per rank.

| Stream | Numerical responsibility | Independent check |
|---|---|---|
| A | [Owner transaction](phase5_wind_ledger.md) after transport, arrivals and MPI exchange | Reread surviving slots, sum all rank and layer receipts and close each species against physical face events |
| B | Constrained native sparse response and its cached generation | [Direct redeposition](response.md) and three actions of the real assembled rows, including the last prepared generation |
| C | Composite nodal factored response | Reread the committed particle lists before every solve, verify source, drift and constrained actions without assembling the native matrix |
| D | [Decision code](phase5_gate.py) and [paired plasma statistics](phase5_metrics.md) | Compare sealed runs with the same launch and inlet tuples, six-face transport, per-cell charge bounds, sampled inventory and spectrum |

The ordinary and instrumented OFF runs must agree byte for byte on all ordinary CSV and TSV records and on the deterministic solve trace. The uniform control has different field degrees of freedom. Compare launch and inlet hashes between meshes, without requiring identical field histories. On U32 the face-tile origin can round the last coordinate bits differently from C16. Keep the ordinary U32 record. The `uniform-control` arm evaluates the position using C16's parent origin, local tile parity and the same offset. The [independent inlet replay](phase5_wind_inlet.cpp) checks both versions against the linked outputs.

## Activation and interpretation

The [input manual](../../src/pic/ecsim/SETTINGS.md#7-body-free-wind-experiment) gives a complete pair of runtime blocks. The ordinary AMR configuration API still refuses unrestricted adaptive operation. Only the explicit wind adapter registers an owner transaction. The baseline counts both spatial masks without drawing or editing. A continuous case tries to merge after every push. An impulse case stops at the first globally nonempty sweep. The driver checks the exact generation even on an empty rank. A generation advances after each complete post-exchange census, including the disabled tail of an impulse.

Use the charge-diagonal survivor weights. The original fast 16-to-10 method did not meet the early charge screen. The diagonal method keeps 15 of 16 positions and velocities. The eight corner charges, momentum and Cartesian velocity second moments constrain the new weights. Use base 27, trigger above 40 eligible ions, three attempts and weight factor parameter 4. A new inlet ion contributes to density and the next response immediately but is protected for its arrival push. The downstream mask contains 512 cells. The wider mask also includes 1,120 lateral coarse cells. Neither mask reaches the refinement interface. Electrons are untouched. A reduction applies to the selected ion sample, not to the total memory, reserved particle slots or wall time.

## Independent charge budget

Let $D^0_{i,t}$ be the laboratory-current continuity defect of the paired unedited plasma at a constrained master, including actual inlet and exit impulses. Use [the charge replay](charge_replay.md) to recover this quantity. The live ledger records outward-rounded intervals for each edited leaf's corner change in units of normalized marker weight. The positive charge conversion is $eW_0$ in coulombs per solver unit. Only ions change, so the signed change equals the ion change and the electron change is exactly zero.

For the window beginning at $s$ the following two inequalities allow a short, conservative test of every leaf $K$ through push $N$.

$$
P_{K} = \\max_{i\\in I(K),s\\le j\\le N}\\left|\\sum_{t=s}^j \\delta Q_{i,t}\\right|
\\le 8 e W_0\\sum_{t=s}^N \\max_{L,c} \\max(|\\ell_{Lct}|,|u_{Lct}|),
$$

$$
D_{K}^0 = \\max_{i\\in I(K),s\\le j\\le N}\\left|\\sum_{t=s}^j D^0_{i,t}\\right|
\\ge \\max_{i\\in I(K)} |D^0_{i,s}|.
$$

Every changed corner belongs to a regular coarse master. At most eight eligible leaves contribute to it. The first bound sums absolute values without relying on cancellation. The scorer validates the eligible coordinates and unique cell/push keys before applying this bound. A general interface algorithm would need a different treatment of the hanging-node transpose. Each independent OFF map contains 7,680 lower bounds per channel. Require the upper bound on $P$ to fit within 10% of the smallest lower bound on $D^0$ for both ion and signed charge. Add no storage allowance. An insufficient bound requires a complete per-master calculation and the result remains SKIPPED until resolved. A zero edit needs no denominator.

Check from push 1 and, in the 600-push experiment, independently from push 401. Start the second recorder at completed state 400. A late tape uses two local snapshots while the simulation runs from launch with the physical clock. Compare every physical inlet and solve receipt up through the anchor with the unedited trajectory. The short parity test compares the rebased tape with the corresponding push in a full tape and with an ordinary run.

## Order and decisions

1. Check configuration refusals, impulse shutoff and startup reference maps. Run cold and warm seed 8301 for 2 pushes, then 50. A no-edit case checks the no-op path only. Require actual response exposure in warm tests.
2. Run matched warm seeds 8301–8304 for 150 pushes. For each seed sum **all** ions in the fixed mask, including protected arrivals, over pushes 76–150. Compute $1-\\sum N_{\\rm active}/\\sum N_{\\rm OFF}$ per pair. Require the arithmetic mean over the four seed pairs to be at least 5% for eligibility. Report each layer and the idle fraction of triggered cell sweeps.
3. Repeat for the wider mask after downstream checks. The same baseline records both regions. Do not pool the two masks. The supplied multi-scope script stops if a prerequisite fails. A stopped run does not authorize another method.
4. For eligible methods, acquire the late OFF reference and run the paired 600-push histories. Inspect the 20 one-second samples from 41 through 60 s against the frozen Phase 4 scales. A four-pair exploratory estimate establishes neither statistical equivalence nor production safety. A short run cannot supply this comparison.
5. The optional impulse study uses independent seeds 8501–8508, with paired unedited and single-sweep histories. The paired report measures field, laboratory current, energy and plasma changes at the stored cadence. It cannot resolve propagation earlier than the sample interval, follow individual ancestry, or give a null-transmission bound without a separate noise and sensitivity study. Never mix this series into the repeated-edit decision.

Require scaled true residual at most $10^{-10}$, both normalized work defects and independent response errors at most $2\\times10^{-11}$, exact marker accounting per push, represented balance within $2\\times10^{-13}$ of launch plus gross transport, and sampled spectrum totals within $10^{-12}$ including end bins. Require the original per-transaction moment tolerance of $2\\times10^{-13}$. A numerical miss is FAIL. A malformed execution or receipt is ERROR. Missing evidence is SKIPPED. Zero edits have no live exposure even when the mechanical checks pass. Timing includes independent probes, extra assembly, MPI and logging, so these are engineering runs without a speedup decision.

## Reproduction

Build in a separate configured checkout with SHARE, Open MPI, C++17, Python 3.8 or newer with NumPy, and Linux CPU affinity support. The first command reconfigures the active application in that checkout. Both methods run in one executable. Supply the Phase 4 statistics file for the frozen physical card. Keep the same compiler, standard library and rank layout. The controller launches up to four simultaneous four-rank cases, using one hardware thread per physical core. Every output root must be new.

```bash
make test_moon-plasma-native_compile TESTCOMPILEJOBS=6
t=test/particle_population
out="$PWD/test_output/gc_pic/phase5-$(date -u +%Y%m%dT%H%M%SZ)"
bash "$t/run_phase5.sh" "$PWD/amps" "$pc4/statistics.json" "$out" short
```

Use `explore` in place of `short` for the full repeated-intervention sequence, or `impulse` to follow that sequence with the independent impulse runs. Continue from completed short screens using a new output directory.

```bash
bash "$t/run_phase5_long.sh" "$PWD/amps" "$pc4/statistics.json" \\
    "$out/anchors" "$out/anchors/charge-build/charge_replay" \\
    "$out/checks/downstream150.json" "$out/checks/lateral150.json" "$out/long" explore
```

To inspect one stage independently, use the paired scorer and the separately generated plasma report. Omit `--baselines` for an active and OFF pair in the same directory.

```bash
/usr/bin/python3 -B "$t/phase5_gate.py" "$out/runs/lateral150" --arm lateral \\
    --baselines "$out/runs/screen150" --steps 150 --anchors "$out/anchors" \\
    --seeds 8301 8302 8303 8304 --workers 2
/usr/bin/python3 -B "$t/phase5_metrics_stage.py" "$out/runs/lateral150" --arm lateral \\
    --baselines "$out/runs/screen150" --statistics "$pc4/statistics.json"
```

Keep the per-case input, manifest, complete log, exit status, SHA-256 file, rank tables, plasma samples, spectra and stage JSON. Check the charge, response, activity and sampled-inventory outcomes separately. A successful Python extraction reports that the requested quantities were computed. It supplies no observation-based lunar validation.

The short comparison writes `checks/summary.json`. The long comparison records stage changes in `progress`, launcher output in `launch.log` and the two continuous arms in `summary.json`. Both summaries use the same pushes 76–150 to calculate activity. Their timing and error maxima cover the entire respective run. Timings include validation and output costs. The independent impulse histories have their own score and do not enter the continuous-arm summary.
