# ECSIM optimization manual

This manual covers the current bounded full-orbit driver and the two fixed-AMR methods, `native-constrained-amr` and `composite-nodal`. Use the qualified host Lapenta2017 build with NORM field units and a single global timestep. The [proposed simpler settings](#proposed-simpler-settings) are at the end.

Start with a [runnable input](#run-the-current-configurations), look up a key in the [command reference](#runtime-input-reference), or compare the [measured costs and savings](#expected-acceleration-by-option). In particular, [`weight_transport`](#weight_transport) controls how many physical particles a simulation marker continues to represent after it moves into another block.

## Run the current configurations

### MPI-only with compact storage

Save this as `native-mpi.in` for a qualified MPI-only executable. The `amr` block preserves represented marker weight as particles cross between blocks. The `bounded_openmp` block in `reference` mode selects the two compact storage options and runs the field work on one thread per rank.

```ini
#begin ecsim_method: full_orbit
  method = native-constrained-amr
#end ecsim_method

#begin native_source: ecsim
  current = bounded-relative
  compare_reference = off
#end native_source

#begin amr: ecsim
  weight_transport = conservative
  weight_exchange = neighbors
  particle_population = none
#end amr

#begin bounded_openmp: ecsim
  mode = reference
  deposit = serial
  operator = serial
  mover = blocks
  diagnostics = summary
  shape = compact
  curl = packed
#end bounded_openmp
```

For MPI-only composite nodal, set `method = composite-nodal` and omit the `native_source: ecsim` block. To restore the ordered-map storage for either method, set `shape = ordered-map` and `curl = ordered-map`. These two values are also the current defaults when the corresponding keys are omitted.

```sh
mkdir -p PT/plots
mpiexec -n 4 /path/to/amps --bounded-wind -i native-mpi.in mixed-body 16 2 .1 fine 8054
```

### MPI+OpenMP with threaded field work and GMRES

Start with the current [constrained native deck](../../../input/test/ecsim-method/native-constrained-amr-openmp.in) or [composite-nodal deck](../../../input/test/ecsim-method/composite-nodal-bounded-openmp.in). Both enable compact storage, threaded field work, the cell mover, and four AMPS GMRES workers per rank. They select the same options as the following blocks for constrained native. The composite deck uses `assembly = serial`.

```ini
#begin bounded_openmp: ecsim
  mode = hybrid
  deposit = cells
  gather = samples
  operator = threaded
  assembly = threaded
  field_threads = 4
  mover = cells
  diagnostics = summary
  shape = compact
  curl = packed
#end bounded_openmp

#begin linear_solver: ecsim
  gmres_implementation = amps
  orthogonalization = cgs2_block4
  gmres_threads = 4
  max_iter_per_call = 60
  max_restarts = 4
#end linear_solver
```

Build the qualified bounded case with OpenMP enabled. Set `AMPS_EXE` to the executable path and `CASE_IN` to the current runtime deck path. The following Open MPI example binds each rank to four physical cores.

```sh
mkdir -p PT/plots
export OMP_NUM_THREADS=4 OMP_PLACES=cores OMP_PROC_BIND=close
export OMP_DYNAMIC=false OMP_MAX_ACTIVE_LEVELS=1
mpiexec -n 2 --map-by slot:PE=4 --bind-to core --report-bindings \
  "$AMPS_EXE" --bounded-wind -i "$CASE_IN" mixed-body 16 2 .1 fine 8054
```

- `--bounded-wind` selects this driver. `-i` reads the runtime deck.
- `mixed-body` selects a bounded box with a refined patch around the absorbing sphere. `16` sets the base grid to 16³ cells. `2` and `.1` advance two steps of 0.1 s. `fine` selects the fine-weight particle loading. `8054` is the reproducible loading and inlet seed.
- `mpiexec -n 2` launches two MPI processes. `PE=4` with core binding reserves four cores per process. `--report-bindings` prints the allocation.
- `OMP_NUM_THREADS=4` gives each mover team four workers. `OMP_PLACES=cores` and `OMP_PROC_BIND=close` place the workers on nearby cores within their rank's binding. `OMP_DYNAMIC=false` requests a fixed team and `OMP_MAX_ACTIVE_LEVELS=1` limits active parallel nesting.

`field_threads`, `OMP_NUM_THREADS`, and `gmres_threads` size the field, mover, and GMRES teams respectively. The teams run in different phases of the timestep. Allocate enough cores for the largest requested team per rank. Use [the compile deck setup](SETTINGS.md#build-and-launch-a-hybrid-case) for the AMPS build flags and the qualified bounded mesh configuration.

## Runtime input reference

### File syntax

- `#begin KIND: NAME` opens a named block and `#end KIND` closes it. A bounded-wind file may contain each block below once at its root.
- `key = value` assigns one value to a key inside its owning block. Put one assignment on each line. Rank zero reads the file, checks the options and their combinations, then broadcasts the case settings before field initialization.
- `!` introduces a comment that ends at the newline. A trailing `\` continues a statement onto the next line.
- `#include "parts/solver.in"` inserts another file. A relative path starts at the directory of the file that contains the include. The included text follows the same block and assignment rules.

[AMPS runtime grammar](../../INPUT_FILE.md#3-grammar) · [Bounded-wind parser and dispatch](../../../test/srcGCUniformOscillation/bounded_wind_comparison.h)

### `ecsim_method: full_orbit`

#### `method`

**Required.** Selects how the solver represents and applies the electric field equation. It takes effect when the field advance is initialized.

- `native-constrained-amr` builds an assembled sparse matrix on the MPI ranks that own its rows. GMRES imports off-rank field values for each matrix–vector product. Include `native_source: ecsim` with this method.
- `composite-nodal` applies the curl and the particle response as separate operations on the composite nodal grid. Each rank has the full field vector for the factored action. The driver uses the comoving current for this method. Omit `native_source: ecsim`.

### `amr: ecsim`

This block controls particle representation and transport on the fixed hierarchy. The refinement geometry is selected by the driver scenario. If you include this block in bounded wind, set `weight_transport = conservative` explicitly.

#### `weight_transport`

**Controls how much plasma a marker represents after it crosses into a block with a different nominal weight.** Each simulation marker stands in for a number of physical particles. AMPS stores that number as the product of the block's nominal weight for the marker's species, $W_b$, and a dimensionless correction carried by the marker, $a_p$. The represented particle number is $N_p=W_ba_p$.

With `conservative`, the mover applies one conversion to a surviving marker, after it knows the final destination and before inserting it in a local list or forwarding it to another rank. It replaces the individual correction with

$$
a_{p,\mathrm{dest}}=a_{p,\mathrm{source}}\frac{W_{\mathrm{source}}}{W_{\mathrm{dest}}}.
$$

For example, a coarse block has a nominal weight of **8 physical particles per marker**, and a fine block has a nominal weight of **1**. A marker with correction **1** starts out representing **8 particles**. After the move, the correction becomes **8**, so the marker still represents **8 particles** on the fine block. Carrying the correction of **1** across unchanged would reduce that marker's represented particle number from **8 to 1**. The converted weight is what the next deposit uses to calculate charge, current, and plasma response.

- `conservative` enables this conversion using published weights from the real block owners. It operates between the physical push and particle exchange, without changing the marker's position, velocity, or count. Bounded wind requires this value.
- `legacy` disables the general conservative conversion. An ordinary migrant carries its stored individual correction to the destination, where the local species weight determines its represented particle number.
- `build-default` inherits the application's or build's weight transport policy. This is the shared parser's default **inside a supplied `amr` block**. Bounded wind selects `conservative` if the entire block is omitted, and rejects `build-default` and `legacy` when the block is supplied.

[Owner weight publication and conversion](particle_weight_transport.cpp)

#### `weight_exchange`

**Default `collective`.** Selects how MPI ranks obtain the source and destination block weights needed by `weight_transport = conservative`. Before the push, a rank obtains the nominal weights of the remote-owned blocks it may forward markers to. The mover then reads those published values during conversion.

- `collective` publishes the remote block weights with `MPI_Alltoallv`.
- `neighbors` sends the same records to the ranks in the cached peer plan with point-to-point MPI. Its cost depends on the number of participating peers.

The payload contains one nominal weight per species for each requested block. Particle migration and the electric solver's field exchanges have their own MPI paths.

#### `particle_population`

**Default `none`.** Controls whether AMPS changes the number of simulation markers near a refinement boundary.

- `none` keeps the existing marker population through transport. The inlet and physical losses still add and remove markers in their normal stages. This is the only value qualified for bounded wind.
- `interface-presplit` is accepted by the shared AMR parser. In drivers that support it, after particle exchange and before the next deposit, AMPS splits eligible markers in nearby coarse cells. The daughter weights sum to the parent weight. This increases the sample count without increasing represented charge or mass. The children inherit the parent's velocity. Bounded wind rejects this option at startup.

#### `base_particles_per_cell`

**Default unset.** Required only when `particle_population = interface-presplit` is enabled by a supporting driver. A positive integer up to `INT_MAX / 8` sets the nominal fine-cell marker target **per species**. At a 2:1 interface a coarse cell has eight fine-cell volumes, so a value of `8` gives the presplit coarse cell a target of `64` markers of that species. This is a target for splitting existing eligible markers, subject to their availability. Bounded wind uses its established unsplit loading.

#### `collar_cells`

**Default `2` for presplitting.** Allowed values are `1` and `2` when `particle_population = interface-presplit`. The number is the search distance in coarse-cell widths used at mesh setup to mark coarse cells near a finer leaf. Only the marked owner cells participate when the presplit stage runs. Omit this key with the bounded wind's `particle_population = none`.

[AMR parser](amr_policy_input.h) · [Presplit and transport policies](amr_policies.cpp)

### `native_source: ecsim`

The two keys in this block configure the constrained native source and its matrix verification.

#### `current`

**Required in the native source block.** Selects the background-flow convention used when depositing the electric solver's particle current source before GMRES.

- `laboratory` forms the source from the body-frame particle velocities and the prescribed electric lift.
- `bounded-relative` first deposits mass and momentum to infer the local bulk flow $U$. The solver smooths $U$, forms the motional electric field $-U\times B/c$, and uses the particle velocity relative to that flow and the corresponding electric lift in the current source. This removes the modeled bulk transport contribution from the field-visible source. The mover still evaluates the actual total midpoint electric field and old magnetic field in the body frame.

#### `compare_reference`

**Default `off`.** Controls a same-state check of the constrained native electric matrix. `on` applies an independent factored operator to a probe and runs a shadow solve on the same frozen field and particles. Before publishing the native result it checks matrix action, residual, and recovered midpoint agreement. `off` runs the selected solver alone. Use `on` for checking matrix assembly and `off` for timing.

### `material: sphere`

This optional block supplies the particle policy and material for `body` or `mixed-body`. The driver defines the sphere position and radius. The current field advance uses homogeneous Maxwell coefficients through the body.

#### `particle_boundary`

**Default `absorb`.** Decides what happens once the mover finds a sphere impact. `absorb` deletes the marker and records the collected particle. The shared parser also accepts `reflect`, which returns the marker to the exterior using the boundary law, and `ambipolar`, which selects collection or reflection with a local charge budget. Bounded wind accepts `absorb`. The general sphere parser disallows ambipolar collection with endpoint geometry.

#### `particle_geometry`

**Default `trajectory`.** Selects which region counts as solid when loading particles and when checking their drift for absorption.

- `trajectory` checks the complete drift segment against the analytic sphere and absorbs at the first surface contact. A chord can produce a hit even when the drift ends outside. The contact position is used for the surface-charge ledger.
- `endpoint` locates the destination cell after the full drift. A cell counts as solid when its centre is strictly within the analytic radius. The marker is collected at its endpoint if the destination cell is solid. A drift that crosses the sphere and ends in a cell classified as exterior survives that test. This choice counts collected charge without storing a surface contact.

#### `relative_permittivity`

**Default `1`.** The sphere's dimensionless dielectric constant, $\epsilon_{\mathrm{inside}}/\epsilon_0$. The material parser reads a positive finite number at startup. Bounded wind requires `1`, which uses the same field coefficients inside and outside the sphere. The particle absorption geometry is controlled by `particle_geometry`.

[Sphere material input](sphere_material_input.h) · [Particle contact and endpoint implementation](SETTINGS.md#spherical-particle-collection-in-full-orbit-ecsim)

### `bounded_openmp: ecsim`

This block controls the work done by each rank and its threads. In the current interface a supplied block requires `mode`, `deposit`, `operator`, `mover`, and `diagnostics`. When the whole block is absent, the MPI-only driver uses serial field phases, the original storage and ordinary exchange ordering. An OpenMP build for the bounded conservative particle path uses `mode = hybrid` even in a one-worker control.

#### `mode`

**Required in a supplied block.** `reference` uses one worker per rank with `mover = blocks` and serial field phases. Choose it for the MPI-only comparison. `hybrid` enables the qualified OpenMP execution path, so the field phases and mover can each use their selected teams. The check occurs at startup and requires fixed, unnested teams and the supported mover and particle-list configuration.

#### `deposit`

**Required in a supplied block. Effective default `serial` without the block.** Selects how the solver prepares particle current and the field-dependent response before solving for the electric field. `serial` traverses cells on the initiating thread. `cells` distributes complete cells to workers, then combines the contributions in reference order before MPI completes the source. This is the deposition half of T1.

#### `gather`

**Default `serial`.** Selects how the updated midpoint electric field is interpolated to the particles after GMRES and before the push. `serial` evaluates the samples on the initiating thread. `samples` evaluates independent groups of particles on workers and then accumulates the work audit in particle order. This is the gather half of T1.

#### `operator`

**Required in a supplied block. Effective default `serial` without the block.** Controls execution of the action that takes a trial electric field and returns its matrix–vector product. `serial` evaluates the local action on the initiating thread. `threaded` shares native sparse rows or the composite curl, transpose and response across workers. Composite nodal also uses those kernels in field preparation and recovery. Its threaded action requires `curl = packed`. The physical residual check retains its separate serial action.

#### `assembly`

**Default `serial`.** Controls who fills the numerical coefficients of the constrained native sparse matrix before GMRES. `serial` accumulates the particle response blocks on the initiating thread. `threaded` assigns whole 3×3 destination blocks to workers and keeps the original order within each block. MPI combines remote contributions at their row owners. Composite nodal applies its factored operator and requires `assembly = serial`.

#### `field_threads`

**Default inherits the mover team size when a field phase is threaded.** Enter a positive integer. A threaded field phase requires at least two workers and the corresponding core allocation and OpenMP capacity. This team runs deposit, gather, operator, or assembly regions selected above. When all these phases are serial, the effective field team is one. `field_threads = 4` with `OMP_NUM_THREADS=1` exercises threaded field work while holding the particle push to one worker.

#### `mover`

**Required in a supplied block. Effective default `blocks` without the block.** Partitions the particle push after the field has been gathered. `blocks` gives each worker a range of complete mesh blocks. `cells` builds work ranges from local cells and their marker counts, so one heavily populated block can be shared. Both use the team set by `OMP_NUM_THREADS`. The numerical push and sphere policy are selected separately.

#### `diagnostics`

**Required in a supplied block. Effective default `summary` without the block.** `summary` prints the normal run summary. `trace` adds rank-local elapsed times and call counts for the field and mover phases. `witness` also checks the optimized storage actions and writes field time levels, particle digests, and available body-charge slots at each step. Use `witness` with sorted lists for numerical comparisons and `summary` for launch-to-exit timing.

#### `shape`

**Default `ordered-map`.** Controls how particle interpolation weights are stored and accumulated across coarse–fine constraints. `ordered-map` constructs the reference ordered map of master-node weights for each sample. `compact` builds each leaf's slot map once and reuses arrays for the particle weights. It affects the comoving mass and momentum deposit when active and the midpoint force gather on each push. [Compact shape details](#compact-particle-shapes)

#### `curl`

**Default `ordered-map`.** Controls the representation of the discrete curl and its transpose. `ordered-map` traverses the original maps. `packed` builds contiguous row arrays at setup and applies the same coefficients in the reference order. It serves field preparation and recovery for both methods, and every factored GMRES product for composite nodal. [Packed curl details](#packed-curl)

#### `field_partition`

**Default `replicated`.** `replicated` evaluates the curl, its transpose, the nodal magnetic projection and the comoving drift filter over the whole mesh on every MPI rank. `distributed` gives each rank a contiguous share of the operator outputs (leaves for the curl, electric masters for the transpose and the projection) and a box of each drift chart widened by the 7-node reach of the filter. `MPI_Allgatherv` then restores the full vectors that the rest of the step reads. Each output keeps its terms, summation order and arithmetic, so the results are bitwise identical to `replicated`. With `distributed`, the residual check, Faraday update and midpoint current share one midpoint curl and one response. Requires `method = native-constrained-amr`, `curl = packed` and `operator = serial`. Startup stops with `ECSIM_BOUNDED_FIELD_PARTITION_REQUIRES_NATIVE_PACKED_SERIAL_CURL` otherwise. `owned` runs the whole field step (prepare, comoving drift, right-hand side, midpoint, curl, response, residual and update) on the entries each rank owns plus the ghosts its work reads, and replaces the gathers by point-to-point folds and halos; no full-length vector operation remains, and the native solve is unchanged. The results are bitwise those of `distributed` with `field_sums = owner` on the same rank count. It requires `field_sums = owner` and the production lunar wind configuration: `mode = reference`, `operator`, `deposit` (and `gather`, `assembly`, `krylov_vectors` if given) `serial`, `mover = blocks`, `shape = compact`, `curl = packed`, `method = native-constrained-amr` with `current = bounded-relative` and `compare_reference` off, `reconstruction = level-local`, `boundary = prescribed`, `field_boundary = characteristic`, `refined_width_km > 0`, `gmres_diagnostics` off and two or more ranks. Each other setting stops with `field_partition = owned requires ...`. [Partitioned field operators](README.md#partitioned-field-operators), [Owned field step](README.md#owned-field-step)

#### `field_sums`

**Default `allreduce`.** `ordered` replaces the `MPI_Allreduce` of the source current, the plasma response and the comoving moments by a fixed-order sum: each rank sends the masters its leaves touch to the owner of their contiguous range, the owner adds them in ascending source rank, and `MPI_Allgatherv` rebuilds the vector. Reruns are bitwise identical and independent of the collective algorithm, but the result is generally not bitwise equal to `allreduce`; on the lunar wind deck they agree to rounding level. An exact integer self-test runs at startup. `owner` does everything `ordered` does and also replaces the six scalar sums of the field step (the norms of the scaled right-hand side and of the final residual, the field and residual works, the field-energy change and the six outgoing face works) by owner-blocked sums: each rank adds the terms of the entries it owns in long double, and every rank adds the gathered per-rank partials in rank order. Totals are rounded to double where the sequential sums are. Reruns are bitwise identical; against `ordered` the scalars differ at rounding level, and since the right-hand-side norm sets the GMRES stopping target, a solve can rarely take one column more or fewer. `owner` also builds and self-tests the owned field layout and prints `ECSIM_BOUNDED_OWNED_LAYOUT_V1` and `ECSIM_BOUNDED_OWNER_SUMS_V1`. Both values require `field_partition = distributed` or `owned`, and `owned` requires `owner`. [Ordered field sums](README.md#ordered-field-sums)

#### `particle_order`

**Default `exchange`.** `exchange` keeps the build's ordinary exchange order. `sorted` sorts particles after MPI exchange, so the next step deposits contributions in a deterministic list order. Use `sorted` when checking bitwise agreement between variants. When timing, keep the order policy identical in both runs.

#### `krylov_vectors`

**Default `serial`.** The bounded execution parser also recognizes `fixed_chunks` as a reserved value. Startup refuses that value in this implementation. The working control for threaded GMRES projections is `gmres_threads` in the separate `linear_solver: ecsim` block.

[Execution parser and defaults](bounded_openmp.cpp) · [Execution policy](bounded_openmp.h)

### `linear_solver: ecsim`

This optional block selects the linear algebra kernel and its budget. The application supplies the tolerance, field equation, and preconditioner. The bounded step checks the true residual of the recovered midpoint before accepting it.

#### `gmres_implementation`

**Default `share`.** `share` selects the linked Fortran GMRES implementation from SHARE. `amps` selects the AMPS C++ implementation. The choice controls Arnoldi arithmetic and Krylov storage during the electric solve. Constrained native uses rank-owned rows with either backend. In bounded composite nodal, SHARE stores rank-owned slices and gathers trial vectors for the factored action. AMPS stores the basis on each rank and evaluates its dot products locally.

#### `orthogonalization`

**Default `cgs2_block4` with AMPS.** This key chooses how a new Arnoldi direction is made orthogonal to the previous basis. `cgs2_block4` calculates projections in groups of four and applies two classical Gram–Schmidt passes. `mgs2` calculates and subtracts one projection at a time in two modified Gram–Schmidt passes. Values of `gmres_threads` above one require `cgs2_block4`.

#### `krylov_dot`

**Default `original` with AMPS.** Controls the local sum order in the dot products that produce GMRES projections and norms. `original` uses an ascending-index sum. `ordered_chunks` uses fixed chunks of 1,024 entries and merges them in order. `interleaved4` advances four chunk sums together and keeps the same within-chunk and merge order. The two chunked choices require `orthogonalization = mgs2`.

#### `gmres_threads`

**Default `1` with AMPS.** A positive integer giving the number of workers per rank for AMPS Arnoldi projection coefficients and vector updates. A value above one requires a host OpenMP build, available pinned cores, and `cgs2_block4`. The threads share a rank's Krylov basis. This setting does not select workers for sparse multiplication, deposit, gather, or particle pushing.

#### `initial_guess`

**Default `previous_field`.** At the start of the electric solve, use the previous accepted full-step electric field as the first estimate. Constrained native represents that start as a zero increment. Composite nodal loads it as a starting midpoint vector. On a restart, GMRES keeps the accumulated estimate and computes another correction.

`zero_perturbation` is accepted by `native-constrained-amr` only. It starts from a zero perturbation field on the free rows, so only the fixed background lift remains and the first residual equals the scaled right-hand side. Every other solve path stops with `ECSIM_NATIVE_AMR_OPTION_OUTSIDE_NATIVE_AMR`. The receipts `ECSIM_NATIVE_CONSTRAINED_AMR_V1` and `ECSIM_GMRES_V1` print the applied start.

#### `native_preconditioner`

**Default `none`.** Right preconditioner P of the `native-constrained-amr` electric solve; no other solve path accepts a value other than `none`. The solve works in the volume-scaled unknown $y=D^{1/2}e_{\rm mid}$, and P is block diagonal with one $3\times3$ block per owned electric master, refactored from the assembled matrix before every solve. It needs no MPI communication to apply.

| Value | Block $P_{cc}$ | Note |
|---|---|---|
| `none` | $I$ | The original solve. |
| `block_jacobi_mass` | $I+s\Gamma_{cc}+4\pi s K_{cc}$ | Identity, radiation impedance and assembled plasma response of the master with itself. Omits the curl term. |
| `block_jacobi_full` | $A_{cc}$ | The complete assembled self block, adding $s^2(L^TV_BL)_{cc}$ to the mass block. |

GMRES applies $AP^{-1}$ with either `gmres_implementation`. The stop test and the `1e-10` certificate still use the true residual of the original equations, so P changes the Krylov path and column count, not the accepted accuracy. A numerically singular block stops all ranks with `ECSIM_NATIVE_AMR_SINGULAR_DIAGONAL_BLOCK`. `ECSIM_GMRES_V1` reports `preconditioner`, `pc_setup_seconds` (rank-0 factorization time), `pc_apply_seconds` (included in `seconds`) and `pc_inverse_defect`, the global maximum of $|B_cB_c^{-1}-I|$. Implementation: [native_amr_operator.h](native_amr_operator.h), [bounded_composite_nodal.cpp](bounded_composite_nodal.cpp).

#### `max_iter_per_call`

**Default `60` columns for either bounded method.** Limits the number of Arnoldi columns in one GMRES cycle, including a correction cycle. Increasing it lets the solver search a larger space before restarting and uses more basis memory. The parser accepts a positive integer through `INT_MAX - 2`. Composite nodal limits the cycle and total solve to 250 columns. Constrained native checks that the cycle length times the allowed call count fits in an integer.

#### `max_restarts`

**Default `4` additional calls for constrained native.** Bounded composite nodal allows up to 250 calls including the first by default, subject to its 250-column total. An explicit value is a nonnegative integer through `INT_MAX - 1`. `0` permits only the first call. When a cycle ends above tolerance, another allowed cycle solves for a correction using the current true residual. The previous estimate carries forward. Composite caps the call count at 250 and native checks the total column budget.

#### `gmres_diagnostics`

**Default `off`.** `on` prints extra solve records. On bounded methods it also evaluates residuals for alternate starting fields on the same state before the actual solve. These actions provide a diagnostic comparison. The actual solve starts from `previous_field`. `off` avoids the extra diagnostic actions when timing.

Ordinary native applications that read this block use the same backend and arithmetic keys. Their budget comes from their own build and application setup. The built-in limits are 30 columns and zero restarts. The registered standard fast-wave deck sets 200 and zero. [Linear solver parser](linear_solver_input.h) · [GMRES algorithm and examples](../../utilities/gmres/README.md) · [Ordinary native budgets](SETTINGS.md#setting-the-gmres-iteration-budget)

## How the optimizations work

### Compact particle shapes

Let $S_p$ contain the eight position-dependent trilinear weights for particle $p$. The hanging-node map $P$ expresses each leaf corner in terms of independent electric master nodes. The effective particle gather is $H_p=S_p P$. Multiple leaf corners can contribute to the same master near a refinement interface.

The compact plan computes each leaf's sorted master indices and the destination slot of each trace term at setup. At a particle position, the kernel recomputes the eight weights and accumulates the products into reusable contiguous scratch in the reference order. This removes per-particle map construction in the mass and momentum scatter for the comoving drift and in the midpoint electric gather. In application terms, the gathered force field uses the same hanging-node weights, including wall values. [Shape storage](bounded_field_storage.h) · [Field advance](bounded_composite_nodal.cpp)

### Packed curl

Let $C$ be the leaf curl stencil, $L=CP$ its constrained form, and $V_B$ the diagonal matrix of leaf volumes. The packed plan stores row offsets, master-component indices, and coefficients in contiguous arrays. The forward operation applies $Le$ and the transpose applies $L^T V_B b$. The volume factor is part of the work identity $b^T V_B Le=e^T L^T V_B b$.

Composite nodal uses these passes inside its factored $L^T V_B L$ operator during each electric solve. Constrained native uses them for the right-hand side, physical field update, and factored residual while applying the assembled electric matrix in GMRES. The arrays trade setup time and resident plan bytes for cheaper recurrent traversal of the same operator. [Curl storage](bounded_field_storage.h) · [Numerical operator and assembly](README.md#matrix-assembly-and-matrixvector-product-for-another-linear-solver)

### T1 particle deposit and gather

The implicit field step freezes old magnetic field samples and each cell's particle list during deposition. A count and prefix sum assign disjoint sample intervals to workers. Each worker owns complete cells, computes the old-field rotation and current, and fills the cell's 36 unordered corner-pair response blocks. Each block retains the full 3×3 Cartesian response. The workers stage eight current triples per cell. An ordered reverse trace gives each electric master one writer and preserves that master's leaf/corner accumulation order. The initiating thread performs the MPI sum after the workers join.

For the midpoint gather, workers own disjoint particle samples and use private compact-shape scratch. They evaluate the midpoint perturbation and add the prescribed field lift before the normal particle push. Work audit terms are buffered in batches of at most 16,384 samples and accumulated by the initiating thread in the original particle order. [T1 numerical design](README.md#openmp-deposition-assembly-and-matrix-action-on-fixed-amr)

### T2 electric operator and native assembly

The normalized midpoint electric equation has a volume term $D$, a curl term $s^2 L^T V_B L$, and a plasma response $4\pi s K$, where $s=\Delta t/2$ in the bounded NORM fixture. Constrained native solves for the scaled midpoint increment $D^{1/2}(e_m-e^n)$. Composite nodal solves for the scaled midpoint $D^{1/2}e_m$. On the same particle state these forms describe the same midpoint field.

- **Constrained native.** Workers assemble whole destination 3×3 blocks from ordered lists of incident cell responses. The existing MPI exchange and receive merge complete the owner rows. For a matrix product, the initiating thread receives the nonlocal inputs. Workers then multiply disjoint ranges of complete block rows, partitioned by the number of nonzeros. Row and component summation order stays fixed within each owned output.
- **Composite nodal.** Workers apply independent packed forward curl rows and use reverse lists to give each transpose output a single writer. The particle response is evaluated per leaf and scattered through the ordered reverse trace. The initiating thread sums the rank-local plasma response. The vacuum action runs on the replicated vectors, and the physical residual is checked with an independent serial action.

[Native block rows](native_amr_operator.h) · [Composite operator and residual](bounded_composite_nodal.cpp)

### OpenMP mover and GMRES

The cell mover partitions the push by particle count over local cells. Block scheduling is also available. Threads keep separate temporary lists, and the initiating thread merges ordered sphere-hit records and completes exchanges. This lets the mover use the same force samples and impact rules as the reference sweep. [Bounded mover behavior](SETTINGS.md#select-phase-policies)

AMPS GMRES supports two-pass classical Gram–Schmidt (`cgs2_block4`) and two-pass modified Gram–Schmidt (`mgs2`). The classical variant batches projection coefficients and can use OpenMP for both coefficient evaluation and vector updates. Workers reuse a rank's common basis and update disjoint tiles. With identity preconditioning, AMPS reuses the orthonormal directions to form the correction, saving storage for a second full set. AMPS retains the full basis on every rank for replicated composite nodal. SHARE uses owned Krylov slices there and gathers the trial vector for its factored field action. Use the true residual with either backend to judge convergence. [GMRES algorithm, storage and restart behavior](../../utilities/gmres/README.md#arnoldi-least-squares-and-restarting)

## Expected acceleration by option

The percentages below show reductions in elapsed time against the stated control. A phase reduction applies to that phase, while a launch reduction includes setup, MPI, and the rest of the step. For a first estimate on another case, a phase that occupies 10% of elapsed time and runs in 40% less time saves about 4% of the job before added overhead. Use a nonoverlapping phase profile for this estimate. The measurements use the bounded sphere fixture on one workstation. The benefit on another mesh depends on its marker count, refinement, Krylov columns, rank layout, and memory bandwidth. Use separate baselines for storage, field threads, the mover, and GMRES when combining the options.

### Storage options

The one-option comparisons use the 10-step C16 trace with eight MPI ranks, one worker per rank, and `ordered-map` for both storage controls as the baseline. C16 and C32 denote the 16³ and 32³ base meshes with the refinement patch.

| Option | Effect on the calculation | Observed launch-time reduction |
|---|---|---|
| `shape = compact` | Reuses the hanging-node indices and scratch in the particle drift moment scatter and the midpoint gather. It reduces map allocations and traversal in these particle loops. The benefit grows with the number of particle samples per rank and the fraction of time in these loops. | About **17% constrained native** (3.33 → 2.75 s) and **5% composite nodal** (13.50 → 12.80 s). |
| `curl = packed` | Reuses contiguous coefficient and index arrays for forward curl and its transpose. Composite nodal benefits on every factored electric action. Constrained native uses packed curl in a smaller part of the step because GMRES uses its assembled matrix. | About **8% constrained native** (3.33 → 3.08 s) and **61% composite nodal** (13.50 → 5.24 s). |
| `storage = optimized` (proposed) | Selects both options as a pair. Setup builds both plans once for the fixed mesh. | The underlying pair saved **40.7% constrained native** (21.71 → 12.87 s) and **69.9% composite nodal** (126.72 → 38.18 s) in the **100-step** C16 comparison. |
| `storage = ordered-map` (proposed) | Selects the map implementation for particle shapes and curl. It restores the timing reference and avoids allocating the compact shape and packed curl plans. The individual `ordered-map` values opt out of one plan at a time. | **Reference** for the storage comparisons. The two optimized plans together occupied about **12 MiB per rank** on C16 and **83 MiB per rank** on C32. |

The sorted storage witnesses matched the reference histories bit for bit. The measurements include the setup cost of the selected plans. [Storage measurements](../../../test_output/gc_pic/bounded-field-optimization.Xq9LrPdK/REPORT.md#local-timing-measurements)

### Field threading, mover, and GMRES

The isolated C16 T1/T2 percentages below compare two reversed 10-step rounds on two MPI ranks. The selected phase uses four workers per rank. The baseline uses serial field phases, and both arms use compact shapes, packed curl, a one-worker mover, and one-worker AMPS GMRES. For each pair of percentages, constrained native is listed first and composite nodal second. [T1/T2 phase and launch measurements](../../../test_output/gc_pic/bounded-t1-t2.8wHxdQ5A/Verification.md#results)

| Option | Effect and principal cost | Observed reduction and expected scope |
|---|---|---|
| `deposit = cells` | Workers build cell current and 36 particle response blocks. A count and prefix pass and ordered scatter introduce shared staging. The sample map insertion and MPI sum still use the initiating thread. | **37.0% / 37.4%** less time in deposit and **6.8% / 4.6%** less launch time on C16. This is the larger of the two isolated T1 gains. |
| `gather = samples` | Workers evaluate midpoint force samples in batches. The initiating thread replays the per-marker work terms in order, which limits the gain. | **23.9% / 19.4%** less gather time and **2.4% / 1.5%** less launch time on C16. |
| `operator = threaded` | Native shares complete sparse block rows after the value halo is ready. Composite shares the packed curl rows, ordered transpose, and factored plasma response. MPI work and some memory traffic limit both paths. | **43.0% / 44.6%** less electric-action time and **2.3% / 11.9%** less launch time on C16. The composite transpose alone took **30% longer** on C16. Forward curl and plasma response provided the net gain. |
| `assembly = threaded` | Constrained native shares numerical assembly by destination block. The setup builds a reverse incidence list, and the existing MPI block exchange and receive merge complete the matrix. | **35.3%** less assembly time and **0.3%** less launch time in the isolated native C16 test. Assembly is a small part of the job. `assembly = serial` is the comparison setting and the supported choice for composite nodal. |
| `mover = cells` with multiple `OMP_NUM_THREADS` | Balances marker updates by cell, which helps when blocks carry very different populations around the refinement patch or body. `mover = blocks` splits whole blocks and can reduce partition overhead when block loads are similar. Exchange, list completion, and the ordered hit replay limit mover scaling. | The earlier fixed-four-rank C16 comparison of one-worker MPI and the two-worker cell mover reduced the **mover phase by 22.3% / 22.7%**. Launch times were nearly equal. That shared-host diagnostic varied both the build and worker layout, so a same-team cell-versus-block gain remains unmeasured. [Mover timings](../../../test_output/gc_pic/bounded-openmp-implementation.8N2HepMI/REPORT.md#diagnostic-timing-results-on-c16) |
| `gmres_implementation = amps` with `orthogonalization = cgs2_block4` and `gmres_threads = 4` | Batches the classical Gram–Schmidt projection coefficients and shares the local projection and update work across the team. Ranks still apply the electric operator and, for distributed rows, reduce the coefficients. Threads share the Krylov basis. | In a separate two-rank C32 comparison against **one AMPS CGS2 worker**, four workers reduced the GMRES phase by **27.3% / 14.2%** and launch time by **3.9% / 6.3%**. The same-layout SHARE reference times were within **1.2%** of the four-worker AMPS medians. [GMRES timings](../../../test_output/gc_pic/amps-gmres-openmp.5lN3z5j8/Verification.md#fixed-rank-timings) · [SHARE comparison](../../../test_output/gc_pic/amps-gmres-openmp.5lN3z5j8/Verification.md#same-layout-share-references) |
| `field_phases = threaded` (proposed) | Selects the T1 and T2 phases along with their packed plans. Mover and GMRES workers are selected separately. | The equivalent explicit T1/T2 selection saved **10.0% / 17.0%** on C16 and **8.8% / 17.6%** in the four-step C32 screen, relative to the same optimized storage with serial field phases. C32 sampled aggregate rank memory rose by **144 MiB / 114 MiB**. |

`mode = hybrid` selects the execution path. `field_threads`, `OMP_NUM_THREADS`, and `gmres_threads` assign workers to the selected phases. Increasing a team only changes that phase's work partition. Larger teams can saturate shared memory bandwidth or spend more time synchronizing on small jobs. The published four-worker results are for four physical cores per rank on the tested allocations. For `gmres_threads = 1`, choose `cgs2_block4` to batch projection sums or `mgs2` to use modified Gram–Schmidt. With `mgs2`, `ordered_chunks` sums fixed chunks in order and `interleaved4` advances four such sums together with the same within-chunk and merge order. Among the AMPS variants in the C16 serial comparisons, batched CGS2 was fastest for native and interleaved MGS2 was fastest for composite nodal on the tested layouts. [Serial GMRES comparison](../../../test_output/gc_pic/amps-gmres-implementation.TostllUU/Verification.md#c16-performance-and-memory)

For benchmarking use `diagnostics = summary` for launch time and `trace` for phase attribution. Use `diagnostics = witness` and `particle_order = sorted` to compare numerical histories. These settings change reporting or exchange ordering, and the corresponding costs belong in both arms if they are enabled. `compare_reference = on` adds a native shadow solve for verification. Keep it off in both arms of a performance measurement.

## Proposed simpler settings

The next two keys describe a proposed interface. Use the explicit current inputs above with the existing executable.

#### `storage`

**Proposed MPI-only default `optimized`.** `optimized` selects compact particle shapes and packed curl. `ordered-map` restores the reference storage for both operations. This choice is resolved at startup before either plan is allocated. Individually set `shape` or `curl` to override one layout.

#### `field_phases`

**Proposed default omitted.** The value `threaded` in `mode = hybrid` selects optimized storage, cell deposit, sample gather, and the threaded electric action. It selects threaded numerical assembly for constrained native. Mover and GMRES worker settings are chosen separately. Explicit per-phase settings override the shortcut.

### MPI-only defaults

For either supported method, use compact shapes and packed curl by default in an MPI-only build, including when the `bounded_openmp` block is absent. Each field phase executes on its MPI rank's initiating thread. `storage = ordered-map` restores today's reference storage for both operations. `storage = optimized` explicitly requests the new pair. The existing `shape` and `curl` keys can override either member of the pair.

### Hybrid shortcut

Use `mode = hybrid` to select the qualified hybrid path. Add `field_phases = threaded` to select compact shapes, packed curl, threaded deposition and gather, and the threaded electric operator. This shortcut also enables numerical block assembly for constrained native. Composite nodal uses its factored action. Select the mover and GMRES separately.

Resolve each setting in this order, from highest to lowest priority.

1. Apply explicit per-phase or per-storage keys such as `gather = serial` and `curl = ordered-map`.
2. For storage, apply an explicit `storage = optimized` or `storage = ordered-map`.
3. Apply the defaults supplied by `field_phases = threaded` when present.
4. Apply the execution mode defaults. MPI-only uses optimized storage. Hybrid cases without the shortcut or an explicit storage selection keep their current per-key defaults.

Support a block containing just `storage = ordered-map` in an MPI-only job. Existing full blocks continue to parse and explicit settings keep their meaning. For a shortened hybrid block, omitted mover and diagnostic keys use `blocks` and `summary` respectively. The field team inherits the mover team size unless `field_threads` is set. Rank zero should resolve the effective selection after the field method is known, then broadcast it and validate the actual teams. Print the effective storage, phases, and team sizes even when a default selected them.

Require a packed curl for a threaded composite-nodal operator. Require `assembly = serial` for composite nodal. A threaded field phase requires at least two field workers in a qualified hybrid build. A GMRES team above one requires the AMPS backend and `cgs2_block4`. Check those combinations before the advance or its storage plans are initialized. Preserve the existing fixed-mesh, boundary, particle transport, and mover checks.

### MPI+OpenMP controls

The individual keys below are available today. The shortcut column describes the proposed input policy.

| Optimization | Selected by `field_phases = threaded` | Explicit selection in MPI+OpenMP |
|---|---|---|
| Compact particle shapes | Both methods | Set `shape = compact` in `bounded_openmp: ecsim`. Use `shape = ordered-map` for the map layout. |
| Packed curl | Both methods | Set `curl = packed` in the same block. Use `curl = ordered-map` when the composite-nodal operator is serial. |
| T1 current and response deposition | Both methods | Set `deposit = cells` for whole-cell work or `deposit = serial`. |
| T1 midpoint force gather | Both methods | Set `gather = samples` for particle-sample work or `gather = serial`. |
| T2 electric operator | Both methods | Set `operator = threaded` for native sparse row products or the composite factored action. Use `operator = serial` for the serial action. |
| T2 numerical block assembly | Constrained native | Set `assembly = threaded` for constrained native or `assembly = serial`. Composite nodal requires `serial`. |
| OpenMP mover scheduling | Selected separately | Use `mover = cells` or `mover = blocks`. Set `OMP_NUM_THREADS` at launch to size the mover team. |
| AMPS GMRES with threaded projections | Selected separately | In `linear_solver: ecsim`, set `gmres_implementation = amps`, `orthogonalization = cgs2_block4` and `gmres_threads` to the requested team size. SHARE is the default backend and can run with threaded field phases. |

Use `field_threads = 4` for four workers per rank in T1 and T2, even when the mover uses one. For a field-only comparison, set `OMP_NUM_THREADS=1`, `field_threads=4`, and use one GMRES worker. To isolate GMRES, select serial field phases and vary `gmres_threads`. Reserve enough physical cores per rank for the largest of the three requested teams. The phases execute sequentially and the initiating thread makes MPI calls under `MPI_THREAD_FUNNELED` or greater support. [GMRES worker control](../../utilities/gmres/README.md#openmp-workers-per-mpi-rank)

### Proposed input files

#### Proposed MPI-only constrained native input

The absence of a `bounded_openmp` block selects compact shapes and packed curl on the proposed MPI-only path. Use the corresponding `method = composite-nodal` and omit `native_source: ecsim` to make the same selection for bounded composite nodal.

```ini
#begin ecsim_method: full_orbit
  method = native-constrained-amr
#end ecsim_method

#begin native_source: ecsim
  current = bounded-relative
  compare_reference = off
#end native_source

#begin amr: ecsim
  weight_transport = conservative
  weight_exchange = neighbors
  particle_population = none
#end amr
```

Append this block to reproduce today's reference storage. To retain compact shapes alone, use `storage = optimized` and add `curl = ordered-map` in the same block.

```ini
#begin bounded_openmp: ecsim
  storage = ordered-map
#end bounded_openmp
```

#### Proposed MPI+OpenMP composite-nodal input

This example requests four field workers, the cell mover, and four AMPS GMRES workers per rank. The constrained native version uses the `ecsim_method: full_orbit` and `native_source: ecsim` blocks from the first example, with these same AMR, OpenMP and GMRES blocks. To keep SHARE, omit `linear_solver: ecsim` or select `gmres_implementation = share` and omit the AMPS-only arithmetic and worker keys.

```ini
#begin ecsim_method: full_orbit
  method = composite-nodal
#end ecsim_method

#begin amr: ecsim
  weight_transport = conservative
  weight_exchange = neighbors
  particle_population = none
#end amr

#begin bounded_openmp: ecsim
  mode = hybrid
  field_phases = threaded
  field_threads = 4
  mover = cells
#end bounded_openmp

#begin linear_solver: ecsim
  gmres_implementation = amps
  orthogonalization = cgs2_block4
  gmres_threads = 4
#end linear_solver
```

The launch command is the same as in the [current MPI+OpenMP example](#mpiopenmp-with-threaded-field-work-and-gmres). Add `gather = serial` to isolate the gather, or `assembly = serial` on native to isolate the assembly.

### Verification before changing defaults

Before changing defaults, compare the omitted MPI-only selection, explicit optimized selection, and explicit ordered-map selection on both methods at C16 and C32. Use sorted particle exchange for bitwise comparisons of both field time levels, particle digests, and surface charge. Repeat a longer case with ordinary exchange and score the existing residual and work gates.

For hybrid builds, compare the proposed shortcut with each current explicit deck and check effective phase and worker receipts on every rank. Compare bitwise witnesses under sorted lists and test the incompatible options above. Run the applicable registered field-solver regressions with their normal inputs. Time the shortcut, mover, and threaded GMRES separately and together with fixed rank placement, then compare with the best MPI-only layout that fits the node. Include setup and sampled peak memory in the decision.
