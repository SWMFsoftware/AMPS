# Local particle population statistics

## Phase 2 Stream B verification contract

This offline experiment checks how changing the represented particle sample
changes a unit-cell deposition. It uses the production
`PIC::ParticlePopulation::Plan`, `BuildTarget` and `KeyedDraws` in
`src/pic/particle_population`. The diagnostic five-bin variant uses
`SweepAmps(VelocityFloorTriplet)` because it has no live input setting.
The old, local and phase-space paths share immutable input banks. Every
sweep runs on a private copy. No live particle, field, reference or
observation is changed.

Generate independent equal-weight synthetic *numerical controls* in
[0,1)^3 at counts 41,48,64,96. Weights are represented numbers with unit
base, velocities in one thermal standard deviation and zero bulk in the
Maxwellian frame. Test isotropic, x-variance doubled, equal y streams at
±2 and position-correlated velocities. Keep synthetic and any imported
M0 records separate. The imposed nonzero anisotropy test applies to the
x-anisotropic bank. Track the two beams separately. Test frozen and
remixed ensembles, matching displacement draws by original identity in
each baseline twin. Use a fresh independent redraw at the achieved count
for the noise comparison. Repeat a deterministic case byte for byte.

Score 1,2,5,10,60 sweeps with the numerical controls, starting at 400 cells
per population. For each eligible distribution score response bias at
sweeps 1 and 60 on the same initially active cohort. Require at least 200
active cells and at most 5% relative change in each ensemble mean alternating
response per unit weight and imposed nonzero anisotropy excess. Retain cells
which stop changing. Increase the bank up to 20,000 before a final decision
on low activity. In implementation smoke runs, explicit smaller caps imply
SKIPPED where exposure is insufficient. Report per-cell 20% Frobenius
exceedances as diagnostics only. No sampling-noise margin has been approved.

Independent checks use exact shape moments, the analytical conditional
mean and variance for independent uniform positions, a sharp alternating
field and pressure witness, deterministic permutation checks, and rejection
of invalid inputs. An unmet numerical or bias criterion is FAIL. Malformed
records, invalid configuration and build or execution errors are ERROR.
Missing geometry, launch, S0 or M0 history is SKIPPED for the respective
question. Neither control draws nor reference counts are observational
evidence. Evidence directories hold the source and input hashes, compiler,
commands, controls, seed, measurements and results.

## Commands

Use a fresh directory for each execution. The local adapter requires a
C++17 compiler. The scoring program needs NumPy. Use a Python environment
that provides it. All paths below start at the AMPS root.

```sh
out=$(mktemp -d "$PWD/test_output/gc_pic/ensemble.XXXXXXXX")
t=test/particle_population
bash "$t/compile_ensemble.sh" "$out"
python3 -B "$t/run_ensemble.py" "$out/ensemble" "$out/ions" --species 1 --workers 2
python3 -B "$t/score_ensemble.py" "$out/ions" "$out/ions-scores"
python3 -B "$t/run_ensemble.py" "$out/ensemble" "$out/electrons" --species 0 --workers 2
python3 -B "$t/score_ensemble.py" "$out/electrons" "$out/electrons-scores"
```

Each run saves the commands, executable digest, compressed raw records
and a hash for each bank. A command such as
`"$out/ensemble" sources 64 isotropic 1 400 8054` emits the corresponding
unmodified source cells in original key order, with hexadecimal floats.
The synthetic species identifiers serve as two independent draw
namespaces following the output naming convention, 0 for electrons and
1 for ions. The two synthetic banks have the same normalized velocity
laws. They are not two physically scaled species from a solar-wind run.
For actual AMPS snapshots the shadow program reads the mapping from
output species to the compiled AMPS IDs before calling the planner.

Use `--max-cells 20000` to let each low-activity trial extend until 200
cells have changed after its first sweep or the bank reaches the limit.
The common prefix always has 400 cells unless a smaller smoke size was
requested. To specify a fixed-size diagnostic, set both `--min-cells`
and `--max-cells` to that size. Extension changes neither the first
records nor an already archived result. The `--methods` choices are

| Method | Purpose |
|---|---|
| `none` | Matched, unchanged mixing control |
| `legacy`, `local` | AMPS triplets using the broad search or velocity bins intersected with position octants |
| `five` | Five-bin floor without octants, diagnostic only |
| `accurate` | Six-to-five phase-space merge with proximity guard |
| `fast`, `strict` | Up to 16 inputs, 10 survivors and 3 attempts. Ratio 4 or 1.5, respectively |
| `fast8`, `local8` | Coarse-cell stress with target 8. The other merge banks use target 27 |

The ordinary merge trigger is 41 eligible markers. Use `--counts`,
`--shapes` and `--modes` to select a subset. The numerical control
`stratified` is available only for 64 initial markers, one in each of
the 64 subvolumes. This matches the occupancy geometry of a C16 fully
populated coarse cell. The actual random draws and inlet flux come only
from the separately identified M0 snapshot experiment. The other
distributions are `isotropic`, `anisotropic`, `beams`, `correlated`.
In the fourth case the initial x velocity combines 0.6 times a standard
normal with 0.8 times the centred, unit-variance x coordinate. Remixes
break this association while retaining the velocity distribution.

## Interpreting the numbers

For a cell of dimensions \(h_d\), form the trilinear corner value
\(H_{pi}=\prod_d [i_d u_{pd}+(1-i_d)(1-u_{pd})]\) with local coordinates
\(u_{pd}=(x_{pd}-x_{0d})/h_d\). The shape product
\(G=\sum_p w_p H_p^T H_p\) measures how the location distribution affects
the linear plasma response in the absence of magnetic rotation.
For an alternating pattern on some set of axes, each nodal coefficient
is +1 or −1 according to the parity of the selected corner bits. The
response per unit weight is \(z^TGz/W\). At fixed independent weights
and uniform independent positions this has mean \(3^{-d}\) and variance
\((5^{-d}-9^{-d})/N_{eff}\) for \(d\) selected axes. Here
\(N_{eff}=(\sum w)^2/\sum w^2\). The code uses a centred velocity
covariance, retaining all independent pressure components. The axial
excess uses x for the doubled-variance bank and y for the two beams.
Each half-beam diagnostic gives population fraction, mean, RMS thermal
spread and histogram peak. The last bin contains the tail beyond 8
thermal units. The beam diagnostics follow the measured sign of velocity.

* In the frozen trial there is no motion between sweeps. Remixed trials
  replace positions before each sweep after the first. An edit reuses its
  survivor slots in input order. Their original keys select the same new
  positions as in the unchanged control. Both laws are numerical probes.
* `summary.tsv` gives one line per sweep checkpoint and method. A
  relative response change of −0.05 means 5% loss. The bias columns use
  the initial active cohort only. Changes at intermediate sweeps and
  disabled banks are diagnostic. The output preserves each FAIL or SKIPPED
  result even when the script exits normally after scoring.
* `statistics.jsonl.gz` gives all-cell and initially active results.
  A paired standard error is the sample standard deviation of paired
  changes divided by the square root of cohort size and the absolute
  reference mean. It supplies context for the fixed bias screen and
  does not change the criterion. A missing denominator is unresolved.
  The integer zero for `first_below` means the trigger has never been
  crossed at or before that checkpoint.
* Per-node numbers and fluxes are in signed unit charge per represented
  weight, in the synthetic thermal frame. For noise, compute each node's
  variance across samples and average across the eight nodes. Compare
  with an independent equal-weight sample at the same achieved count
  and total weight. Both pooled populations therefore use the same count
  histogram. A changed or remixed stratified population has an explicitly
  uniform redraw whenever the original lattice no longer applies.
  `overlap.tsv` lists per-method cohort sizes at the same removal count.
  Missing arms have no overlap at that removal count.

## One-pass observer replay

For each completed recorder directory use the matching generation numbers.
The code checks the rank, lattice, IDs, base weights, arrival labels and
observer totals. It computes the fast and local ion and electron merge
forecasts to private cell copies. The electron eligibility mask is the
complement of the imposed and local field veto union. Results retain
vetoed cells, every arrival and the coarse-cell denominator. Record
`downstream`, `lateral_only` and `union` without counting intersections
twice. Report upstream and wake as unchanged geographical controls.

```sh
python3 -B "$t/ensemble_shadow.py" "$out/ensemble_shadow" "$observer" "$out/shadow" 0 1 2 3
POPULATION_RESPONSE_EXPORT="$out/post" "$out/ensemble_shadow" "$observer" 1 > "$out/post.tsv"
python3 -B "$t/verify_ensemble_export.py" "$observer" "$out/post" 1
```

The optional export requires one body-free transported state and a fresh
directory. It defaults to FAST downstream **ions** and contains the
reweighted survivors and untouched markers. The independent verifier checks
the original slots, positions, velocities and arrivals, exclusion masks and
all five moments by cell. Use the exported tuples for a held-field response
calculation through `run_response_shadow.sh`.

## Charge-constrained comparison

Use `--methods fast charge diagonal` in the bank runner to compare the
production fast, charge and charge-plus-diagonal planners. The candidates
remove one marker from each accepted 16-record group at ratio bound 4.
They preserve survivor phase-space positions and the eight trilinear
corner deposits of a physical cell. The diagonal variant also preserves
all three diagonal kinetic moments. A candidate's reordered input keys
identify its retained slots exactly as in the ordinary production plan.
The remix and independent redraw streams still use the original bank keys.

The original 5% thresholds, 400-cell minimum and 200-initially-active
cohort minimum apply to the new methods. Run `verify_ensemble_charge_inputs.py`
against the Phase 2 source archive to verify all 34 common initial banks.
`--charge` and `--diagonal` add the corresponding method and count
histograms to the one-pass replay. To export that candidate, also set
`POPULATION_RESPONSE_EXPORT_METHOD=charge` or `diagonal` for the C++
adapter. The export verifier accepts the matching flag and checks the
additional conserved quantities independently. `POPULATION_SHADOW_TIMING=1`
prints triggered-cell `Plan` call counts, removals and summed steady-clock
nanoseconds to stderr, grouped by method, species and region. These
measurements exclude edit application and file I/O. The tests replay
detached copies with fixed history and supply no live performance estimate.
