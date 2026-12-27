# Bounded particle response checks

These numerical development tests check populations used by the constrained native and composite-nodal full-orbit solvers. Phase 3 checks the population at field solve and measures changes from offline edit replay. Phase 5 also checks the preparation after a live owner transaction in the fixed body-free experiment.

## Which state the solver sees

The [wind driver](../srcGCUniformOscillation/bounded_wind_comparison.h) calls `PIC::ParticlePopulation::Response::Enable(steps)` collectively before the first field preparation. A normal run leaves the observation window at zero. The [bounded driver](../../src/pic/ecsim/bounded_composite_nodal.cpp) saves old magnetic inputs after drift preparation and checks the response after gathering mover fields, before publication and motion. The native driver's end-of-step preparation belongs to the next push. Each solve numbered k consumes exactly one preparation of particle state k−1. An extra native look-ahead after the last observed push does not count as a solve.

Use the solver's Cartesian frame and Gaussian NORM units with c = 1. Each physical leaf uses trilinear interpolation S and the actual trace P from independent master nodes to corners. The particle shape in the solver is H = SP. A hanging corner generally receives more than one master contribution. The [reference](../../src/pic/particle_population/population_response.h) uses a long-double elimination of the three unsquared Lorentz equations, with

\[
a_p = \frac{q_p \Delta t}{2m_p},\quad
R_p = [I-a_p(\cdot\times B_p^n)]^{-1},\quad
\bar v_p = R_p(v_p^n + a_p E_p^{n+1/2}).
\]

The electric field includes the prescribed lift exactly once. For the comoving current subtract the gap velocity

\[
g_p = R_p(H_p U + a_p S_p E_{m,\mathrm{corner}}).
\]

Here the motional term is the trace of \(B^n\times U\) computed on masters. At a level-local override, form the cross product from the overridden old magnetic field and the traced velocity on that side. The particle push uses the full laboratory velocity. Only the field source subtracts the gap. This order matters when the drift and magnetic field vary across the interface.

The [driver checks](../../src/pic/particle_population/population_response_driver.h) compare live gathered samples, the signed current and the plasma response to independent particle sums

\[
J = \sum_p H_p^T q_p w_p(\bar v_p-g_p),\qquad
K z = \sum_p H_p^T q_p w_p a_p R_p H_p z.
\]

Three master probes exercise a constant, an affine field and a parity pattern on both spacings. Test the per-leaf action for both solvers. For native, also multiply the assembled scaled rows and undo the row scaling. For \(s=\Delta t/2\) the reference action includes electric volume, \(s^2 L^T V_B L\), characteristic wall impedance and \(4\pi s K\). The scale for the curl term uses absolute contributions before cancellation, \(s^2 |L|^T V_B |L| |z|\). A constant field can have zero curl after large terms cancel.

The maximum numerical discrepancy is bounded by 2e−11 times the gross absolute contributions. Zero scale requires exact zero difference. The true relative residual limit is 1e−10 and each absolute normalized work defect is bounded by 2e−11. Numerical disagreement is FAIL. Missing or corrupted inputs and bad generation or ownership are ERROR. A missing predecessor is SKIPPED. Only the specified numerical checks can pass.

## Phase 5 preparation check

The fixed body-free wind experiment checks the actual deposit before each solve. Both experiment arms advance the owner transaction generation after every push, including pushes with zero accepted edits. Preparation and solve independently compare that generation with the expected push clock. The check rereads the committed owner records and uses zero midpoint perturbation for the affine current source J0, with the prescribed electric lift retained. It checks the raw drift mass and momentum deposited by the production drift pass using the independently evaluated particle shapes and the master trace. The source reference then uses the resulting smoothed drift and old magnetic field, including the leaf-specific interface overrides.

In this experiment the native solver assembles the CSR in `Prepare` and reuses those exact rows for GMRES. The preparation probe actions do not enter the solve action count. This checks the native cache after the final push as well as each consumed cache. Composite nodal prepares on entry to each solve. The experiment writes `population_next_response_v1-rN.tsv` with one row per preparation on every rank. It includes the target push, the committed generation, marker coverage, and normalized gather, affine source, plasma, CSR and drift-moment discrepancies. The existing per-solve wind records carry actual residual and work defects.

## Files and independent replay

All rank tables use the prefix `population_` and suffix `_v1-rN.tsv`. The observer serializes physical owner leaves once. Shared master IDs are global. The linked files carry full precision with no interpolation in time.

| Table | Contents |
|---|---|
| `nodes`, `trace` | Global master coordinates, leaf bounds in integer ticks, corner bit order x/y/z and every positive trace coefficient. |
| `vertices` | Old total B, drift U, motional field, midpoint perturbation and level override flag by leaf and corner. |
| `current` | Integrated \(\sum_p S_{pc} q_p w_p \bar v_p\) and \(\sum_p S_{pc} q_p w_p g_p\) per corner and raw species. These precede trace transpose, volume division and time integration. Use the first vector for physical transport. |
| `response` | Push, particle state, solver, step size, counts, maximum defects, electric lift and signed represented charge by raw species. Sparse-row columns are NA for composite nodal. |

`check_response.py` joins owner snapshots by physical cell bounds. It checks completeness, master identity, affine trace reproduction and solve records, then uses a closed-form magnetic inverse in NumPy to recompute all laboratory and gap currents. Recorded vertex fields are its inputs. Binary snapshot species 0 and 1 mean electron and ion. The current table uses compiled species IDs. Read `species_e` and `species_i` from `population_config` when joining. The post-transaction replay separately rebuilds old magnetic fields and the mass-weighted smoothed drift with the production two-chart routines.

## Reproduction

Run from the repository root. Set `tree` to a configured, built lunar source copy containing the current headers. Set `linked` to a folder containing the four native/nodal, wind/sphere observer directories, and `post` to the four edited owner binaries for native body-free state 1. Use a new output directory. The Python commands require NumPy.

```bash
t=test/particle_population
out=$(mktemp -d)
g++ -O3 -Isrc/pic -std=c++17 -Wall -Wextra -pedantic "$t/response_cases.cpp" -o "$out/local"
"$out/local"
bash "$t/run_response.sh" "$tree" "$out/mpi"
export OPENBLAS_NUM_THREADS=1
/usr/bin/python3 -B "$t/check_response.py" "$linked"/*-wind/observer
/usr/bin/python3 -B "$t/check_response.py" "$linked"/*-sphere/observer
/usr/bin/python3 -B "$t/test_response_faults.py" "$linked/native-wind/observer"
bash "$t/run_response_shadow.sh" "$tree" "$linked/native-wind/observer" "$post" 1 "$out/shadow"
```

The standalone examples cover the Hall sign, interpolation order, stale clock, a nonzero pressure and alternating-response disturbance at constant energy, and a 2:1 interface. The linked one- and four-rank fixture builds real sparse rows before and after a manufactured split. It must detect the stale rows and accept the rebuilt rows. Five additional faults in private copies check generation, sparse action, trace, lab and gap records.

The body-free shadow requires prescribed, level-local magnetic reconstruction, the comoving current and a two-level box. It checks that only eligible downstream ions disappear or change weight. At a common midpoint E and old B it replays the edited population first with frozen drift, then with reconstructed drift. The original vertex fields must reproduce before scoring. The laboratory charge, laboratory current and plasma response of the edited list must be identical between the two drift treatments. The reported changes use global Euclidean norms of integrated nodal quantities and absolute component peaks. A small change relative to ion density can be large relative to the nearly cancelled net charge. These disturbances have no acceptance threshold here. They supply no live feedback, cumulative charge allowance, wake bias assessment or production qualification.

Phase 3 uses the same replay for the fast, charge-constrained and
charge-plus-diagonal downstream ion exports. For either charge method,
`verify_ensemble_export.py` independently checks local corner charge before
the replay applies the mixed-level trace. The diagonal check also verifies
the three weighted Cartesian squares of the saved velocities. Charge
conservation at the recorded position fixes the corresponding instantaneous
master charge. The held-field laboratory and comoving currents and the
constant, affine and alternating response metrics still measure the effect
of changed quadrature weights on velocity- and field-dependent quantities.

## Live C16 charge-diagonal response

Run the live verification with the body-free mixed C16 deck and the shared
constrained-native or composite-nodal solver. The compact response observer
checks each preparation by reading the current committed owner lists and
applying the same independent magnetic inverse and master probes described
above. Each rank writes `population_next_response_v1-r<N>.tsv`, including
ranks with no work. The generation for preparation `k` is `k−1`. Native
prepares generation `N` after the last completed push, while the nodal path
prepares when it enters the next solve.

The reader joins each preparation to the committed marker census and checks
the total against the following mover count when that solve exists. It uses
the gross-normalized response and drift-moment limit of `2e-11`, the scaled
true residual limit of `1e-10` and the two normalized work limits of `2e-11`.
The transaction receipt gives removal counts, both species' total solver
weights and the local corner and diagonal moment checks at the `2e-13`
relative limit. It also carries the signed corner-prefix storage envelopes.
The result records which edit pushes had a subsequent audited preparation.
An enabled run without that exposure has a `SKIPPED` live-edit exposure
result. Threshold violations are `FAIL`. Missing or malformed receipts and
unexpected solver or generation keys are `ERROR`.

The negative controls copy only the mutated receipt into a private
directory. They check stale generations, response actions, census, missing
ranks, each solver/work limit and the native-only terminal preparation.

```bash
/usr/bin/python3 -B test/particle_population/phase5_response.py "$case"
/usr/bin/python3 -B test/particle_population/phase5_response_faults.py "$case"
```

Generate controller-off charge anchors with the archived ordinary wind
executable using the command below. Each solver runs one warm push per seed
on four MPI ranks. The command builds and runs the independent charge replay
in diagonal mode and preserves the build, input, observer, and replay logs.
Each case contains `observer/` and `replay/charge-cells-from-1.tsv` with the
one-push lower and upper defect bounds in coulombs. These are startup
diagnostics. A multi-push charge comparison requires its declared paired
history and scoring window.

```bash
/usr/bin/python3 -B test/particle_population/phase5_anchors.py \
    --binary "$ordinary_amps" --out "$new_anchor_dir"
```

For a late-window lower bound, record only the two states surrounding its
first push. The ordinary wind still advances from launch with the same seed
and rank layout. `population_observer_start_state` activates owner identity
tracking after the declared completed state. The field observer starts at
the next physical preparation so that the first native audit uses the same
generation. The tape rebases physical state 400 and push 401 to state zero
and push one. The `population_window_v1` receipts preserve the physical clock.

The existing charge replay measures the first actual baseline prefix of the
401–600 window. Its lower interval endpoint bounds the maximum absolute
prefix over that window from below. Use the late form with an executable
built from the documented observer sources and the existing replay binary.
Omit the optional ordinary parity arm for the long baseline prefix.

```bash
/usr/bin/python3 -B test/particle_population/phase5_late_anchors.py \
    --binary "$wind_with_range_observer" --replay "$charge_replay" \
    --out "$new_anchor_dir" --start-state 400
```

For a short parity test, use state 2 and one seed. Supply the ordinary
executable with `--verify-ordinary`. The launcher also records a full
three-push tape. It requires matching solve, random-stream, and sampled
outputs, and checks the complete compact OFF map against the physical
third-push window in that full tape.
