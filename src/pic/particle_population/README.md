# Particle population control on a fixed mesh

**Development status.** The default wind configuration keeps the initial and incoming fine-weight sampling with `particle_population = none`. [The body-free comparison](../../../test/particle_population/phase5.md) and the [trajectory absorber](#phase-6--trajectory-absorber) separately enable a restricted ion merge in the constrained native and composite nodal solvers. Both experiments keep electron editing off. Legacy calls, interface presplitting and the ordinary adaptive guard retain their original behavior.

## Observing an unchanged run and replaying a possible edit

1. Enable the [wind recorder](../../../test/particle_population/wind_observer.md) in the lunar setup. Start with three pushes and compare against the same deck with the observer omitted. A separate ID stream follows MPI transfers without changing the particle sort key. The audit reconstructs the physical event ledger, mask coverage, weighted thermal moments and field-line exclusions.
2. Use the [response checks](../../../test/particle_population/response.md) to reproduce the old-field rotation, constrained shape, relative source and operator actions before moving any marker. One comparison measures the effect of a proposed edit at fixed fields. Another recomputes the drift. Neither feeds an edited source back into a live solver.
3. Use the [ensemble tests](../../../test/particle_population/ensemble.md) for activity, statistical weight, pressure and shape-product response. Holding the initial records fixed tests repeated selection. Remixing tests continued exposure. A one-sweep replay on a transported list is a different experiment again.
4. Use the [charge replay](../../../test/particle_population/charge_replay.md) to measure cumulative signed changes and the unedited laboratory-current continuity defect per cell. Propagate survivor weights and deletions through later recorded trajectories. A successful conservation test for a velocity tuple cannot certify its spatial charge distribution.

**Why the live experiment uses charge-diagonal.** In the Phase 2 three-push C16 smoke experiment the fast method in both downstream ion scopes exceeded the provisional per-cell charge allowance for both solvers, with and without the absorber. The ratio-four fast merge also missed one 400-cell response screen. In Phase 3 both [charge-constrained methods](#charge-constrained-merging) passed the corresponding short charge checks. The scalar-energy method missed two anisotropy screens. The diagonal variant passed all 136 local screens and the same 136 on a second seed. Phase 4 measured the unedited baseline. Phase 5 checks the actual update on the changing plasma against the paired unedited history. These numerical tests do not establish lunar accuracy, sustained memory savings or runtime gains.

## Choosing a method for an isolated test

The [fast group](../../../test/particle_population/owner-fast.in), [AMPS triplet](../../../test/particle_population/owner-amps.in), [charge](../../../test/particle_population/owner-charge.in) and [charge-diagonal](../../../test/particle_population/owner-charge-diagonal.in) inputs drive the same bounded, body-free AMPS lists. Build the ordinary 200,000-slot test configuration in a private checkout. The build regenerates the working tree for that application.

```sh
./Config.pl -application=test/gc-coupled-amr-norm -openmp=off -spice-path=nospice -spice-kernels=nospice
make -j6 amps
out=$(mktemp -d "$PWD/test_output/gc_pic/population.XXXXXXXX")
bash test/particle_population/run_policy.sh "$out/local"
bash test/particle_population/run_policy_mpi.sh "$PWD" "$out/wire"
bash test/particle_population/run_selected.sh "$PWD/amps" "$out/selected"
```

The last command runs `--population-policy` with each file at one and four ranks. It reads a single block on rank zero, broadcasts it, builds the same plan twice, checks that shadow has no side effects, and commits once. This is a single operation on real owner lists, with no field advance. The test uses the diagnostic coarse scope because its patch is a refined octant. Passing a downstream deck here would silently assume the wrong geometry, so the fixture refuses it.

```ini
#begin amr: ecsim
weight_transport = conservative
weight_exchange = neighbors
particle_population = adaptive
population_backend = phase-space
population_action = merge-only
population_species = ions
population_scope = coarse
base_particles_per_cell = 27
merge_method = fast
merge_old = 16
merge_new = 10
merge_tries = 3
merge_ratio_max = 4
#end amr
```

To use the AMPS triplet test, select `population_backend = amps`, remove the five `merge_*` lines above and set `amps_merge_locality = legacy`. Keep the base, action, scope and species fixed. A target of 27 triggers merging at 41 eligible markers. The fast algorithm makes a single sweep, so 27 is not a promised final count. The older AMPS search may use progressively coarser velocity bins to reach its goal.

### Input reference

[ParseBlock](../ecsim/amr_policy_input.h) handles the existing keys. [The adaptive reader](../ecsim/amr_population_input.h) resolves the mode before checking presence and ranges. [The typed validator](population_policy.h) is shared with direct API calls. Reject unknown, duplicate, invalid and unused assignments, including a default value written for an inactive method.

| Key | Values and effect |
|---|---|
| `weight_transport` | The adaptive block requires explicit `conservative`. Transport updates the statistical correction on a block change before population control. |
| `weight_exchange` | `collective` by default or `neighbors`. Selects the publication of block weights. |
| `particle_population` | Omission or `none` leaves the lists alone. `interface-presplit` is the existing restricted stage. `adaptive` selects the development policy described here. |
| `population_backend` | `amps` by default or `phase-space`. Dispatches the local tuple algorithm. |
| `population_action` | Required. `merge-only` disables both split passes. `split-only` disables merges. `both` recounts after each stage. |
| `population_species` | Required. `ions`, `electrons` or `both`. Pass explicit species IDs. The two signs never share one tuple. Restricted electron operations are shadow forecasts only. |
| `population_scope` | Required. `downstream-coarse` and `downstream-lateral-coarse` require a central patch and negative x flow. `coarse` and `all` are diagnostic. |
| `amps_merge_locality` | AMPS merging only. `local` by default, with two velocity partitions and eight spatial octants, or `legacy` to reproduce the broad search. |
| `base_particles_per_cell` | Required positive integer per species. A perfect cube for phase-space and constant-volume policies. |
| `target_policy` | `level` by default, `constant-volume` or `interface`. Affects count thresholds and split distance, leaving the initial distribution intact. |
| `level_ratio` | Level map only. Finite positive multiplier, default 1.2. |
| `min_per_axis` | Constant volume only. Integer 1 through the cube root of the base, default 1. |
| `collar_cells` | Interface map or legacy presplit. Use 1 or 2 coarse cells, default 2. Include face, edge and corner neighbors. |
| `split_limit`, `merge_limit` | Enabled directions only. Split fraction in (0,1], default 0.8. Merge fraction at least 1, default 1.5. |
| `split_density_floor_cm3` | Any enabled split. Finite nonnegative species number density in cm⁻³. Default 0. A value below the floor suppresses both split passes. |
| `split_method` | Phase-space splitting only. `spatial` by default or `velocity`. |
| `max_weight_ratio` | Phase-space splitting only. Default 1 disables the heavy pass. Values greater than 1 set its threshold relative to mean weight. |
| `merge_method` | Required for phase-space merging. `accurate` uses a six-to-five solve. `fast` selects a group and a constrained least-change solve. [Charge-constrained merging](#charge-constrained-merging) uses `charge` or `charge-diagonal` for one weight-only elimination. |
| `merge_old`, `merge_new`, `merge_tries`, `merge_ratio_max` | All four required for fast or charge-constrained merging. Fast accepts a new count of 5–16 with a larger old count. Both charge options require exactly 16 old and 15 new. Attempts are positive integers. The ratio is finite and at least 1. |
| `merge_light`, `light_ratio_max` | Fast only. `off` by default. `on` restricts selection to a light subset with a maximum weight spread, default 10 and minimum 1. |

The wire consists of 29 explicitly ordered 64-bit integers. Floating-point entries carry their binary64 bit patterns. The digest uses SHA-256 of the words in big-endian order. The first word is the format version and the last identifies the draw algorithm. The receiver validates and re-encodes the entire value. The typed configuration path requires agreement on every word even when a rank owns no eligible cells. A malformed input or mismatched rank is an error. The digest identifies the policy. Record the solver, units, seed, mesh and executable separately. Integer enum fields in `ECSIM_ADAPTIVE_V2` follow declaration order from zero in [population_types.h](population_types.h). `merge_method` uses 0 for unset, 1 for accurate, 2 for fast, 3 for charge and 4 for charge-diagonal. Each target entry gives the nominal count, last splitting count, last nonmerging count and count-split goal.

## From owner lists to a candidate plan

[The owner controller](population_controller.cpp) requires completed particle exchange, completed claims, a common step, a stable owner generation, local mesh revision and policy identity. An insertion is ineligible on its arrival push, even if it reuses a deleted slot or exactly matches an older marker. Arrival tags in the isolated fixture are explicit test inputs. The Phase 5 driver records newly inserted slots on the receiving owner and clears those tags immediately after the post-exchange transaction.

The [selection layer](population_selection.h) resolves the scope and species. For a central patch of half-width $a$ and coarse spacing $h_c$, use $b=a+2h_c$. Select a downstream leaf only when $x_{max}\le-b$. The lateral extension also admits leaves with $x_{max}\le a$ whose entire y or z interval lies at or beyond $\pm b$. Count their union once. [Geometry checks](population_geometry.cpp) use a closed-box intersection for electron connectivity. Expand each half-width by half the corresponding cell width and trace the infinite line through its centre. Either a local or imposed field line touching this box vetoes the cell. Zero, nonfinite or ambiguous directions cannot authorize an electron edit. The owner controller refuses bodies outside the dedicated trajectory experiment with its checked contact and field mask.

[Plan](population_dispatch.cpp) receives a read-only view. Positions are half-open in each coordinate. Velocities are in the stored simulation frame. For each species use the positive represented number $w_i=W_{block,s} c_i$ rather than signed charge. If `numberUnit` is the physical particle count per solver weight and $V$ is in m³, then the eligible density is $10^{-6}\,\mathrm{numberUnit}\sum_i w_i/V$ in cm⁻³. A stored correction must be finite and at least $10^{-50}$. Relative weights are converted back through the actual binary64 storage convention before a later edit consumes them. The comparison velocity scale converts stored units to the units of the selector's small-speed tests.

Adaptive order uses positions, velocities, weights and indistinguishable occurrence keys. The caller can preserve original order for a trace replay. [Keyed draws](population_draws.h) use seed, global cell, species, push, stage, group, attempt and ordinal. Their upper 53 bits yield a uniform variate in $[0,1)$. No rank or slot number enters that key. A recorded tape must finish exactly. A missing draw, wrong order or unused tail invalidates the plan. Original list calls retain their original process RNG.

### Targets and pass order

For relative level $\ell=0,1$, base $N_0$, ratio $r$ and limits $s,u$, split for $0<N\le L$ and merge for $N>U$. The production arithmetic of the level map is

$$
T=N_0r^\ell,\quad L=\lfloor (N_0s)r^\ell\rfloor,\quad
U=\lfloor(N_0u)r^\ell\rfloor,\quad G=\max(N_0,L).
$$

The parentheses matter at integer boundaries. The constant-volume target is $T=\max(k_{min},\lfloor k/2^\ell\rfloor)^3$ for $N_0=k^3$. The interface map uses $8N_0$ on a coarse collar and $N_0$ elsewhere. Both integer maps take $G=T$ and apply one multiplication by each enabled limit. Empty cells stay empty.

When enabled, the heavy pass selects weights at least `max_weight_ratio` times $W/\min(N,\max(1,T))$ for the level map or $W/T$ otherwise, with $W=\sum w_i$. Recount, attempt one count-split pass, then recount for one permitted merge sweep. The phase-space count pass selects at most $\min(N,\max(0,G-N))$ parents. Splitting and merging on the same push are separate edits. A later edit may consume only the current version of a marker.

## Reconstruction and conservation

For a fixed species the five scalar constraints are the sums of $w_i(1,v_x,v_y,v_z,|v|^2/2)$. Multiplication by species charge or mass gives physical charge, momentum and kinetic energy in consistent units. [The stored-state check](population_weights.cpp) uses the absolute difference in each row divided by the gross absolute contributions before and after, with a limit of $2\times10^{-13}$. Zero gross scale permits only zero change. A failed proposed tuple leaves the original markers in place.

**AMPS.** [The original list adapters](../pic_particle_spliting.cpp) share [the kernel](population_amps.cpp) with the adaptive planner. They retain AMPS allocation, list order, random draws and internal-state handling. Pair splitting searches 10, 8, 6, 4, 2 and 1 velocity bins per axis. Exclude weights below $10^{-4}$ of the maximum and reject a pair with $2|\mathbf u|/(|\mathbf v_1|+|\mathbf v_2|)<0.2$, where $\mathbf u$ is the weighted mean. Adaptive mode declines an undefined ratio. Scale the two velocity deviations by $\sqrt{3/2}$, retain two thirds of each weight and put the remaining third at $\mathbf u$. All outputs occupy the weighted mean position.

The triplet merge returns two half-total weights at the weighted mean position with velocities $\mathbf u\pm a\mathbf e$, where $a^2=\sum_i w_i |\mathbf v_i-\mathbf u|^2/W$ and $\mathbf e$ is an isotropic unit direction for a full orbit. Legacy partitions have 10, 5, 2 and 1 velocity bins per axis and permit survivor reuse. The local variant stops after 10 and 5, separates spatial octants and uses an original at most once. This can greatly reduce activity. The separate [legacy presplit](population_presplit.h) halves one correction and keeps both velocities. It uses a symmetric one-axis displacement bounded by $h/16$ and half the clearance to a face or centre knot. It preserves a linear shape along that piece. The rank-local buffer check uses signed local occupancy before converting the difference to a slot count.

**Phase-space splits.** [Spatial halving](population_phase_space.cpp) offsets the copies along the velocity and clamps positions just inside the cell. The ordinary distance is $0.1h/k$, halved for count splits on a raised collar. Constant volume uses $0.1h/\max(1,\sqrt[3]{T})$. The interface heavy pass uses $4h/\sqrt T$. Clipping may change the first spatial moment. Clones alone do not create independent velocities. The velocity method pairs neighbors in Morton order on an eight-bin-per-axis velocity grid. With $p_i=w_i/W$, set $a=\sqrt{p_1p_2}|\mathbf v_1-\mathbf v_2|$. Give each child $W/4$. Assign two opposite deviations along the relative velocity and two along a sampled direction, all of magnitude $a$. Directly computing this variance avoids cancellation of the bulk drift energy. The centered cold check accounts separately for the rounding of each stored velocity.

**Phase-space merges.** An unweighted velocity mean and RMS spread define a randomly shifted, overlapping velocity grid. Accurate selection uses a compact six-particle neighborhood and the 0.6 normalized proximity test, then removes the lighter of the closest pair. Fast selection samples a bounded group, possibly smaller than the requested old count. A survivor's position and velocity remain fixed. A group cannot be consumed twice. The limited retry count and validity gates can leave excess particles.

With $A$ the five-row survivor matrix, $b$ the pre-merge sums for the entire group, and $D=\mathrm{diag}(w_i)$ for the retained inputs, solve

$$
\min_{Aw'=b}\sum_i (w'_i-w_i)^2/w_i,\qquad
B=AD^{1/2},\qquad By=b-Aw,\qquad w'=w+D^{1/2}y.
$$

Five independent survivor columns determine the accurate solution uniquely. For the fast method choose the minimum-norm $y$. Shift the velocity origin to the first survivor and scale every constraint by its survivor norm. Use long-double column-pivoted Householder QR on $B^T$, solve the triangular transpose system, set all free coordinates to zero, and apply the reflectors in reverse. Reject unresolved directions at $64p\epsilon_{64}$ for $p$ survivors. No constraint is dropped. Require positive stored weights and, for fast groups of actual input size $m$, reciprocal weight changes bounded by $(m/p)$ times `merge_ratio_max`. Recheck all original unshifted equations after storage conversion. The reported pivot spread is a diagnostic, not a singular-value estimate.

Conservation of these five rows alone cannot guarantee an unchanged electric response. One exact witness reduces 16 unit markers to 10, reaches objective 6 and conserves energy, while the pressure diagonal changes from $(8,2,2)$ to $(4,4,4)$ and the alternating-y response falls from 3.84 to zero. Bias, sampling noise and cumulative charge need their own assessment.

### Charge-constrained merging

The fixed-mesh tests support two additional settings, `charge` and
`charge-diagonal`. Both modify only statistical weights. The discarded
marker disappears and each surviving marker keeps its position, velocity
and slot lineage. In the [isolated input](../../../test/particle_population/owner-charge-diagonal.in)
the required group settings are

```ini
merge_method = charge-diagonal
merge_old = 16
merge_new = 15
merge_tries = 3
merge_ratio_max = 4
```

Use these lines **in place of** the corresponding five lines in the
phase-space example. Use [the scalar version](../../../test/particle_population/owner-charge.in)
to isolate the effect of conserving only the total kinetic energy.
The group counts are fixed. Both options require `population_action = merge-only`.
Omit `merge_light` and `light_ratio_max`. Neither option changes the
particle mover, the interpolation used by the Maxwell solve or the
configuration of Gauss correction.

#### Quantities preserved at the instant of an edit

For marker $p$ in a rectangular leaf let $\xi_{pd}=(x_{pd}-x_{\min,d})/h_d$,
and let the three bits of $c$ select the upper ends of the shape functions.
For one species with signed charge $q_s$ and positive physical marker weights
$w_p$ the local corner deposition is

$$
H_{cp}=\prod_{d=1}^3\left[c_d\xi_{pd}+(1-c_d)(1-\xi_{pd})\right],
\qquad Q_c=q_s\sum_p H_{cp}w_p .
$$

A corner on an AMR transition can depend on several independent electric
nodes. If $P$ interpolates their values to local corners, the assembled
charge contribution is $P^T Q$. Keeping $H\,\delta w=0$ in each leaf
preserves every such contribution before summing between cells or ranks.
The partition of unity already fixes the total represented particle
number. This proof applies to the **nodal trilinear** deposit in the
audit. A different centre stencil or an evolved discrete Gauss residual
needs a separate check.

Append the three components of $v_p-v_0$ and either one or three kinetic
rows to $H$. The kernel uses the first input velocity for $v_0$ so even
a large uniform drift cancels before the squares are formed. The following
table gives the dimension at full row rank.

| Method | Kinetic rows | Total constraints | Free directions with 16 inputs |
|---|---|---:|---:|
| `charge` | $\lvert v_p-v_0\rvert^2/2$ | 12 | 4 |
| `charge-diagonal` | $(v_{pd}-v_{0d})^2/2$ for each Cartesian axis | 14 | 2 |

Conserving number and momentum makes the translation reversible. Both
methods conserve kinetic energy in the simulation frame. The second also
preserves each cell's diagonal thermal pressure, proportional to
$\sum_p w_p(v_{pd}-\bar v_d)^2$. The first permits energy transfer between
axes, and even unbiased noisy component estimates can bias their ratio.
Neither constrains shear stress. In a magnetic field oblique to the axes,
parallel temperature can depend on those off-diagonal components.
The second method has fewer directions available and can refuse more
groups. Prescribing only ten survivors would generally leave too few
weights to satisfy either set of rows.

#### Resolving peculiar energy in a drifting ion group

The diagonal method checks whether the total thermal energy is resolved
relative to the raw kinetic energy before normalizing the rows. With
$\bar{\mathbf v}=\sum_p w_p\mathbf v_p/\sum_p w_p$, refuse the tuple if

$$
\sum_p w_p\lVert\mathbf v_p-\bar{\mathbf v}\rVert^2
\le 2^{-52}\sum_p w_p\lVert\mathbf v_p\rVert^2.
$$

Both sums are proportional to energy, with the common factor $m/2$
removed. The right side uses one binary64 relative spacing at unity.
Compute the left side in extended precision from velocities relative
to the first tuple member. Subtracting bulk energy from raw energy
directly would lose the small difference of interest. The eligibility
test depends on the simulation frame but is invariant under a common
change of velocity or weight units. It imposes no minimum temperature.

In a cold beam two almost identical velocities can differ slightly
after the first field update. Normalizing rows of those differences
and their squares can make the group appear well conditioned. Tiny
changes in stored weights can then dominate the signed charge defect
of co-moving species. A rejected tuple produces no replacement weights.
Other candidates still have to pass the rank, positivity, ratio and
moment tests. This rule is specific to the diagonal method.

#### Two admissible endpoints and the draw

The [weight solver](population_charge_merge.h) constructs the row matrix
$A$ above. Write $D=\operatorname{diag}(\sqrt{w_p})$. Row normalization
followed by column-pivoted Householder QR of $(AD)^T$ gives an orthonormal
basis $Z$ for $\ker(AD)$. The last columns of the orthogonal factor
supply $Z$ without forming normal equations. A zero row or a pivot at or
below $64\cdot16\,\epsilon_{64}$ after normalization refuses this tuple.
The search never silently removes a failed constraint.

Write $r_p=Z_{p,:}/\sqrt{w_p}$. For each pair $i,j$ the solver tests the
direction $u=r_i-r_j$ with $g_p=r_p\cdot u$. The weights along the line
are $w_p(t)=w_p(1+t g_p)$. Since $\delta w=tDZu$, all constraints hold
along it. For $g_i>0$ and $g_j<0$ the endpoints are

$$
w^+=w(t_+),\qquad w^-=w(-t_-),\qquad t_+=-1/g_j,\quad t_-=1/g_i.
$$

The positive step deletes $j$ and the negative step deletes $i$. Every
other weight must stay positive at **both** endpoints and its ratio to
its own input must lie in $[1/R,R]$, where
$R=(16/15)\,\texttt{merge_ratio_max}$. Choose the admissible pair of
greatest $\lVert r_i-r_j\rVert^2$, using input order for exact ties.
This favors separation of fractional weight changes. The search covers
the 120 pair directions and makes no claim of a global optimum over
arbitrary directions.

Select $w^+$ with probability $t_-/(t_++t_-)$ and $w^-$ otherwise.
The conditional mean weight of every original, counting a deletion as
zero, is then its input weight in exact arithmetic. Both endpoints must
pass the storage and moment checks regardless of the random draw.
Recheck binary64 individual corrections against the $10^{-50}$ floor,
the reciprocal ratio limit and the reconstructed physical weights. Require
each original laboratory moment, each constraint row and the thermal
energy about the original weighted mean to agree within $2\times10^{-13}$
of gross contributions, with exact agreement at zero scale. A refusal
leaves the group unchanged.

The [planner](population_phase_space.cpp) shuffles eligible originals
within the leaf using keyed Fisher–Yates draws. It uses disjoint groups
of 16 without velocity binning. The next attempt reshuffles only the
unconsumed remainder. At most $\lfloor N/16\rfloor$ markers can disappear
in one sweep. For 64 eligible originals this is four. Three attempts do
not triple that bound. The deleted input goes last in each edit, allowing
each surviving output to reuse its own slot. The owner checks the result
again after writing the isolated fixture. The [independent oracle](../../../test/particle_population/charge_merge_oracle.md)
checks both endpoints and the geometric scatter.

An unchanged charge deposit still permits a change in the resolved
current $q_s\sum_p w_p H_{cp}v_p$ and in the shape products of the
implicit plasma response. The shared [field check](../../../test/particle_population/response.md)
measures these separately. A replay holds the trajectory and fields
fixed. Deciding whether the next solve, wake, or collection rate is
accurate requires coupled runs with independent controls.

## Ownership and evidence

[Owner preparation](population_owner.cpp) checks versions, species, protected arrivals, topology, links, weights, tuple moments and the maximum cumulative excess of allocations over guaranteed earlier releases. It checks each rank against its own capacity, including the worker pools available after a hybrid join. One collective refusal prevents every rank from committing. Shadow leaves the lists, allocator, fields and process RNG alone. A post-commit inconsistency terminates the run. Development preflight temporarily snapshots the entire local particle buffer. This is a material memory cost on a large mesh.

The [replay guide](../../../test/particle_population/phase_space_replay.md) covers the independent high-precision comparison, tied bin orders and selector traces. The [owner test guide](../../../test/particle_population/owner.md) covers reservations, failure injection, MPI and OpenMP. Successful isolated tests do not qualify field-response accuracy, steady-wake statistics, collection, performance or observational agreement. Those decisions require later phases.

### Checking the unchanged lunar tests

After the normal Table checks have completed, pass one or more directories containing the actual `run.in`, `stdout.log` and plasma files to the [independent balance audit](../../../test/particle_population/audit_disabled.py).

```sh
python3 -B test/particle_population/audit_disabled.py "$native_wake" "$nodal_wake"
```

The audit requires the fixed, centred 2:1 sphere case with population control off. It enumerates the cells geometrically at each saved step and checks for missing ranks, covered parents, duplicate leaves and incomplete face records. It integrates each species density over leaf volume in SI units. Every incoming face adds its represented number and every outgoing face subtracts it, including particles that enter and exit on the same push. The face table uses solver weights, so the audit multiplies by the logged marker weight unit once. The surface fluence integral and the full speed histogram already use physical counts.

For each species the expected inventory is the initial inventory plus net inward transport minus cumulative collection. Divide the absolute discrepancy by the initial inventory plus gross transport and collection. The limit is `2e-13`. The independent histogram limit is `1e-12`. Six in-memory rejection checks exercise duplicate leaves, missing ranks or steps, schema corruption, species sign and weight units. The audit uses the common launch weight only as a consistency check on the disabled case. A future adaptive observer must follow each marker's actual weight, births, deletions and transfers.

## Phase 4 · long wind histories

The [four-stream campaign](../../../test/particle_population/phase4.md) runs the ordinary C16 application for 60 physical seconds with the population controller disabled. The two field solvers use the same launch and reservoir draws in the body-free and trajectory-absorbing geometries. A separate observer-off repeat checks that saving phase-space records leaves the numerical trajectory unchanged. See the [wind metrics](../../../test/particle_population/phase4_metrics.md) for the one-second regional and flux measurements and the [charge replay](../../../test/particle_population/phase4_charge.md) for the per-push diagnostic. The diagonal planner operates on copies. Its predicted changes do not affect the live field or plasma evolution.

## Phase 5 · body-free numerical experiment

After the 600-push single-sweep study, run
`/usr/bin/python3 -B test/particle_population/wind_impulse.py "$out/long/gate-impulse.json" --workers 4 > components.json`
from the repository root. Use the path to the actual impulse gate in the
campaign directory. The [component diagnostic](../../../test/particle_population/wind_impulse.py)
reads each seed's paired three-dimensional fields on the same leaves.
For each geographic region it saves signed spatial means, pointwise
maxima for x, y and z, and the peak and volume-weighted RMS of the vector
difference. Magnetic field is in nT, electric field in mV/m and laboratory
current density in A/m². The maximum vector norm is computed on one leaf
before taking the maximum over the region. Independent component maxima
can occur on different leaves.

Each component history uses the saved one-second times. A first nonzero
sample can reflect roundoff. Equal maxima retain the earliest sample and
an entirely zero series has no reported peak time. The diagnostic leaves
the physical detection floor unqualified. Establishing a propagation
speed or a null-transmission limit requires separate reproducibility and
sensitivity controls.

The [wind adapter](population_wind.h) registers one post-exchange transaction per push through `ConfigureWindExperiment`. The [policy restriction](population_policy.h) is shared by configuration and execution. The transaction waits for the mover, exchange and successful boundary insertion. Each owner reads its final physical lists. New arrivals contribute to diagnostics and to the next field solve but cannot be merged until the next push. The [storage audit](population_wind_audit.h) reads the surviving positions, velocities and rounded weights from those lists. The controller keeps no persistent clone of the plasma.

The diagonal merge conserves the eight trilinear corner charges locally and the three components each of momentum and diagonal velocity second moment. It can change a velocity-weighted corner current, a pressure cross term and the two-shape plasma response. The [independent verification](../../../test/particle_population/response.md#phase-5-preparation-check) therefore reads the edited plasma at the next preparation. A match proves that the solver used the edited population correctly. The difference between edited and untouched wind solutions remains a scientific measurement.

See the [input manual](../ecsim/SETTINGS.md#7-body-free-wind-experiment), [rank and layer checks](../../../test/particle_population/phase5_wind_ledger.md) and [paired fields and moments](../../../test/particle_population/phase5_metrics.md).

## Phase 6 · trajectory absorber

The [lunar wind application](../../../srcMoonPlasma/README.md#experimental-control-of-the-wind-ion-population)
accepts `sphere-baseline`, `sphere-continuous` or `sphere-impulse` only for
the C16 trajectory sphere. The baseline uses the normal `none` policy.
Both active modes use the same charge-diagonal ion policy and downstream
or downstream-plus-lateral scope as Phase 5. The ordinary and instrumented
OFF runs have distinct roles. Use the ordinary run for a replay tape.
The instrumented baseline records the post-exchange census without
planning any edits or drawing random numbers.

At setup [the adapter](population_wind.h) checks the uniform contact
store and reads the replicated AMPS leaf geometry. A contact CIC tap is
within one fine spacing of the sphere along every axis. The entire
4,096-cell fine patch is protected. [SphereMask](population_wind_audit.h)
uses the solver's bounded corner traces to find every master shared with
that patch, including hanging-node parents. Eligible coarse cells must
have eight regular corners, share no such master and stay clear of
the sphere after expansion by two coarse spacings per side. The check
refuses any change to the 512 downstream or 1,632 combined eligible
cells. A successful setup prints one `WIND_POPULATION_SPHERE` receipt.

Collection transfers signed weight to the stationary centre store
before the post-exchange census. Let $H_s$ count trajectory hits during
a push and $M_s$ count merge deletions. With $I_s$ entries and $O_s$
exits, the count change is $I_s-O_s-H_s-M_s$. For represented number,
subtract the sum of the actual incident weights and assign zero physical
flux to merges. A new arrival that reuses an absorbed marker's slot
stays protected until the following push. A merge cannot move a survivor
or produce an impact. Check the cumulative count and signed weights
in `WIND_SPHERE_STEP`, the retained charge integral and the surface
fluence independently of the owner and boundary ledgers.

Run the [local geometry and planner controls](../../../test/particle_population/phase6_wind_control.cpp)
and then the [linked admission tests](../../../test/particle_population/phase5_wind_guard.py)
from the AMPS root. Supply the normal MPI-only lunar binary. Both output
directories must be fresh.

```bash
scratch=$(mktemp -d)
t=test/particle_population
bash "$t/run_phase6_wind_control.sh" "$scratch/local"
python3 -B "$t/phase5_wind_guard.py" "$binary" "$scratch/guards" --sphere
```

The local controls check the eligible lattice, malformed geometry, a warm
merge, an arrival, and the observer clock. The linked test uses four MPI
ranks for each solver and checks baseline, repeated and single-sweep
behavior over three warm pushes. Each deliberately invalid deck must
fail for its expected reason before a solve or owner census. These checks
do not measure long-time plasma changes or observational agreement.

The [Phase 6 results](../../../test/particle_population/sphere_population_results.md)
give the separate marker reductions, conservative charge checks, wake
temperature differences, collection rates and instrumented timing for both
solvers. The wider scope reduced the live inventory most in this test.
The temperature difference requires independent confirmation.
