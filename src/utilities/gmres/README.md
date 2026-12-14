# GMRES for AMPS electric-field solves

The AMPS implementation lives in [gmres.h](gmres.h). Its C++17 templates
operate on local vectors of real doubles. The application supplies the
matrix action, right preconditioner, sum operation and true residual
certificate. The host ECSIM adapters use the same assembled or factored
Maxwell operator, particle response, field units and field publication
as their SHARE counterparts.

## Selecting the implementation

Ordinary native ECSIM, constrained native AMR and bounded composite nodal
use SHARE when the implementation key is omitted. To select AMPS, add
the following block to the application runtime file.

```ini
#begin linear_solver: ecsim
  gmres_implementation = amps
  orthogonalization = cgs2_block4
  initial_guess = previous_field
  max_iter_per_call = 60
  max_restarts = 4
#end linear_solver
```

The limits in the example allow five cycles of up to 60 columns. The
composite adapter additionally limits the sum of the columns to 250.
Absent limits retain the defaults of the application. Ordinary fast-wave
decks set 200 and zero at compile time. The runtime block overrides those
values when supplied. The relative tolerance and preconditioner come
from the application.

Set `gmres_implementation = share` and omit the arithmetic keys to
explicitly select SHARE. The legacy ordinary-native SHARE invocation
retains its original first call and restart arithmetic. The bounded
adapters use SHARE on corrections to a nonzero field estimate.

The ordinary and analytic native fast-wave drivers accept
`--linear-solver FILE.in`. A bounded wind deck puts the block alongside
the method and AMR blocks. For example, edit the linear solver block in
`input/test/ecsim-method/native-constrained-amr-wind.in` and run the
configured bounded wind executable.

```bash
mpiexec -n 4 ./amps --bounded-wind -i wind.in mixed-body 16 100 .1 fine 8054
mpiexec -n 4 ./amps --linear-solver solver.in
```

The second command uses an ordinary native fast-wave executable and a
file containing just the solver block. Each run directory also needs
the input and output directories expected by its application. Unknown
names, duplicate settings and mixed SHARE/AMPS arithmetic controls
produce input errors. Opt-in arithmetic changes can change the
iteration history and cause differences from rounding-level historical
reference files. Use the true residual, energy/work and analytic
verification gates for the opt-in comparison.

## Arnoldi, least squares and restarting

With residual $r_k=b-Ax_k$, initialize $v_0=r_k/\|r_k\|_2$. For each
column form $z_j=P^{-1}v_j$ and $w=A z_j$. Orthogonalize against the basis
$v_0,\ldots,v_j$ twice and accumulate both passes into the upper
Hessenberg column. The final norm sets $h_{j+1,j}$ and normalizes the
next basis vector. Each prior Givens rotation acts on the new column.
A new rotation removes the subdiagonal and updates the least-squares
residual estimate. One back substitution gives coefficients $y_j$.
The cycle updates $x_k$ by $\sum_j y_j z_j$ in reverse column order.

* `cgs2_block4` computes all coefficients in a pass against the same
  incoming vector. Four independent long-double accumulators are
  advanced together. For an owner-distributed vector a single MPI sum
  completes the coefficients for the whole pass. Then subtract each
  projection in basis order and repeat on the new residual. A separate
  scalar reduction obtains the norm.
* `mgs2` subtracts each projection immediately and repeats the sweep.
  Its `original` dot evaluates a single ascending-index sum.
  `ordered_chunks` sums blocks of 1,024 entries and merges the partials
  in ascending block order. `interleaved4` advances four such sums at
  once while preserving the within-block and merge orders.
* Identity preconditioning uses the orthonormal directions directly.
  A nonidentity preconditioner retains the applied directions, so the
  correction uses the proper coordinates. Upper Hessenberg and
  Givens data require $O(m^2)$ auxiliary entries for cycle length $m$.
  The principal vector storage is $(m+1)n_{local}$ doubles for identity
  or $(2m+1)n_{local}$ with separate preconditioned directions.

The projected residual controls when to end an Arnoldi cycle. The
caller recomputes $b-Ax$ using the original system after the update.
The true residual and fixed physical normalization determine
acceptance. A rank-local empty range contributes zero to the AMPS
scalar sums. Nonfinite values, exhausted columns and unusable
breakdown directions are reported to the caller. The caller owns
its failure policy. A restart builds a new basis for the current
residual. It uses the accumulated estimate from the preceding cycle.

Ordinary native and constrained AMR rows are owned by rank. The
matrix action exchanges its existing halos and GMRES reduces only
projection coefficients and norms. Replicated composite AMPS performs
the reductions locally because every rank has the complete vector.
The bounded composite SHARE adapter partitions that same vector into
disjoint owned slices, gathers trial vectors on every rank for the
existing factored action and gathers the accepted correction. There
is no central rank holding the solve. The composite SHARE gathers
add communication per operator action. MPI calls are made by the
initiating thread.

## OpenMP workers per MPI rank

Set `gmres_threads` in the same block to use an OpenMP team for the
AMPS classical Gram–Schmidt projections and updates. For example,
allocate four physical cores per MPI rank and use

```ini
#begin linear_solver: ecsim
  gmres_implementation = amps
  orthogonalization = cgs2_block4
  gmres_threads = 4
  initial_guess = previous_field
#end linear_solver
```

Use a host OpenMP build, a fixed team and MPI initialized with
`MPI_THREAD_FUNNELED` or greater support. The default of one GMRES
worker preserves single-worker execution. Leave the application's
`OMP_NUM_THREADS` at one when isolating GMRES timing from mover
timing. Set `OMP_DYNAMIC=false`, `OMP_PLACES=cores`,
`OMP_PROC_BIND=close` and bind each rank to a disjoint set of cores
large enough for the requested team. The startup check reports each
rank's actual team in `ECSIM_GMRES_OPENMP`. The per-solve receipt
reports the smallest team observed in its nonempty Arnoldi cycles.
The input parser requires explicitly selected AMPS and batched CGS2
for multiple GMRES workers.

Each column creates a team for both classical projection passes.
Workers compute disjoint groups of four complete coefficients.
Every accumulation still traverses scalar rows in increasing
index order. After all coefficient writers finish, the primary
thread performs the MPI reduction for an owned vector or uses the
coefficients directly for a replicated vector. A barrier then
publishes the coefficients. Workers update disjoint tiles of the
new basis vector. Each scalar receives projection subtractions in
ascending basis order. The update barrier makes the new vector
available to the second pass. One-worker CGS2 uses the same tile
and coefficient loops.

The operator action, preconditioner, scalar norm and Givens solve
execute outside these OpenMP regions. In particular, the matrix
action retains its own execution policy. Workers share the basis
and target vector, with a few coefficient accumulators per worker.
There are no per-worker copies of field-length Krylov vectors.
The OpenMP runtime may still reserve worker stacks. A larger team
can compete for bandwidth and synchronization can outweigh the
saved work for short vectors. Compare fixed-rank jobs with the
same mover team, affinity, tolerances and arithmetic.

## Calling the library directly

Prepare scratch once for the largest local shape and cycle length.
Construct the right-hand side and initial residual in the same
coordinates as the operator. For a local diagonal system $A=2I$
and identity right preconditioning, a complete one-cycle example is

```cpp
#include "gmres/gmres.h"

namespace G = AMPS::GMRES;
G::Vector rhs{2., 4.}, x(2, 0.), residual = rhs;
G::Workspace workspace;
workspace.Prepare(x.size(), 2, true);

auto apply = [](const G::Vector& in, G::Vector& out) {
  for (std::size_t i = 0; i < in.size(); ++i) out[i] = 2. * in[i];
};
auto identity = [](const G::Vector& in, G::Vector& out) { out = in; };
auto localSum = [](double*, int) {};
const auto cycle = G::SolveCycle(residual, x, 2, 1.e-13, {}, true,
                                  workspace, apply, identity, localSum);
apply(x, residual);
for (std::size_t i = 0; i < x.size(); ++i) residual[i] = rhs[i] - residual[i];
const double trueNorm = std::sqrt(G::DotLocal(residual, residual, G::DotOrder::Original));
```

This yields $x=(1,2)$ with a residual at roundoff. For multiple ranks the
sum callback must perform an all-reduce over unique owners, with
identical scalar counts on all ranks. The output vector from the
operator must have the same local layout as the input.

## Diagnostics and predictor experiment

On bounded wind fixtures `gmres_diagnostics = on` records true initial
residuals, column counts and a same-state comparison with alternative
guesses. The diagnostic uses extra operator actions and explicit
history. Use a separate diagnostic run before timing. When the
midpoint update is valid and $\theta=1/2$ at constant timestep,
$E^{n-1}=2E^{n-1/2}-E^n$ and the extrapolated stage is
$2E^n-E^{n-1/2}$. The diagnostic compares that construction with the
explicit previous endpoint. The runtime starts at the previous
accepted field. The equivalent ordinary native increment starts
at zero. The screening and acceptance protocol is in the bounded
threading proposal.

The manufactured MPI verification is in [test/srcGMRES](../../../test/srcGMRES).
Link it against the same configured SHARE library used by AMPS.

From a configured checkout with `share/lib/libSHARE.a` available,
the standalone test can be built with the same compiler family as AMPS.

```bash
mpicxx -std=c++17 -O3 -Isrc/utilities -Ishare/Library/src \
  -c test/srcGMRES/verify.cpp -o /tmp/amps-gmres-verify.o
mpif90 -o /tmp/amps-gmres-verify /tmp/amps-gmres-verify.o \
  share/lib/libSHARE.a -lstdc++ -lmpi_cxx share/lib/libSHARE.a
mpiexec -n 1 /tmp/amps-gmres-verify
mpiexec -n 2 /tmp/amps-gmres-verify
mpiexec -n 4 /tmp/amps-gmres-verify
```

The last link line uses the Open MPI libraries of the verification
build. Use the configured AMPS MPI link options for other toolchains.
The test checks a nonsymmetric tridiagonal matrix with an independently
constructed solution, uneven ownership, identity and diagonal right
preconditioning, repeated corrections and a deliberate one-column
exhaustion. The column cap control succeeds when the remaining
residual exceeds the target. The exact-start control requires zero
columns and checks that no operator evaluation occurred inside Arnoldi.

The bounded solve receipt counts coefficient reductions executed
through the AMPS callback. SHARE's internal reductions are outside
that counter. The receipt separately counts all-rank trial and
correction gathers made by the bounded composite SHARE adapter.

Build `verify.cpp` with `-fopenmp` on both compile and link commands
to exercise the threaded variants. Its OpenMP witness runs two and
four workers against a one-worker reference. It checks bitwise
identity of the basis and correction, the projected residual and
the reduction count for both owned and replicated vectors.
