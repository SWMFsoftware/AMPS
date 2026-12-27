# Phase 5 body-free C16 population checks

The [owner adapter](../../src/pic/particle_population/population_wind.h) runs only
under the wind experiment switch. The program remains MPI-only and uses a fixed
central 2:1 patch, the relative-current formulation and the ordinary moving
plasma reservoirs. The body is absent. The merge never reassigns charge to a
surface or changes an electron. This exercise tests numerical conservation and
execution order. It cannot establish lunar physics or production applicability.

## One push

After the mover and reservoir complete particle exchange, each owner sees its
final lists and the exact slots occupied by this push's successful arrivals.
The normal wind solver then invokes the controller before preparing the next
particle response. Newly arrived markers count toward inventory but cannot
participate in that sweep. With a base target of 27 and merge ratio 1.5, an
eligible count greater than 40 triggers the charge-diagonal algorithm. The
[planner](../../src/pic/particle_population/population_wind_audit.h) uses
the existing keyed permutation and charge solver. An accepted group of 16
original ions gives 15 surviving positions and velocities and one deletion.
It changes only statistical weights and consumes each original at most once.
A failed group can enter another permutation, up to three tries per cell.
Consequently a refusal counts a group attempt, while an idle cell counts a
triggered cell with no successful deletion.

The first push uses the launched particle set. In continuous mode edits after
push 1 first affect the response in push 2. Impulse mode stops after the first
push with at least one deletion across all ranks. All later pushes take the
same read-only census as the baseline. This walk makes no random draws and
does not advance the owner transaction counter. The
[next-response checker](phase5_response.py) verifies the actual response.

Before accepting the audit receipt, the adapter walks the changed owner lists,
checking each surviving trajectory, order and stored weight. At local corner
$c$ it records the signed solver-weight change

$$
\delta q_{Kc} = \sum_{p\in K}(w_p^{\rm stored}-w_p^{\rm old})S_{Kc}(x_p).
$$

Here $S$ is the tensor product of the three linear corner weights and deletion
means zero final weight. Unchanged terms cancel exactly. The input is the
actual stored binary64 weight, including conversion through block weight.
The current ion, electron and energy response is tested independently.
Keeping eight trilinear charges and the three diagonal kinetic moments
does not fix the full current distribution.

The charge files contain central, lower and upper values per corner. The
global table reports the largest single-push absolute change, plus the
largest absolute signed prefix since launch and since push 401. Its auxiliary
storage diagnostic uses $3u/(1-3u)$ times the gross corner weight, where
$u=2^{-53}$. That diagnostic cannot substitute for the much narrower
arithmetic intervals in the [paired charge certificate](phase5_gate.py).

## Independent ledgers

[phase5_wind_ledger.py](phase5_wind_ledger.py) checks a completed linked
run against its initial physical load and its six-face flux history.
The C16 box has 32 physical fine tiles along each axis. Each tile starts
with eight markers per species, including the eight tiles making up a
single coarse cell. The launch therefore has 262,144 markers per species.
For a box of width $L$ in metres, physical density $n_s$ in inverse cubic
metres and physical particles per unit solver weight $W$, the initial solver
weight is $Q_{s,0}=n_sL^3/W$.

For each species and each prefix ending on push $t$ the checker reconstructs

$$
N_{s,t} = N_{s,0} + \sum_{j\le t}(N^{in}_{s,j}-N^{out}_{s,j}-M_{s,j}),
\qquad
Q_{s,t} = Q_{s,0} + \sum_{j\le t}(Q^{in}_{s,j}-Q^{out}_{s,j}).
$$

$M$ counts actual marker deletions and vanishes for electrons. Before the
current commit, omit only $M_{s,t}$ from the count. Require exact counts on
both sides of every commit. Compare the corresponding represented weights
with a tolerance of $2\times10^{-13}$ times launch plus cumulative gross
inward and outward transport. Both in and out count positively in this
scale. A new particle that immediately crosses a second wall contributes two
fluxes, zero net markers and no arrival slot. This explains why the gross
inward count can exceed the protected arrival count.

The ledger also reconciles each MPI rank's before, arrival, removal, draw,
active-cell and refusal counts. Layer indices run from 0 at the negative
$x$ wall to 15 at the positive wall. The downstream mask covers two full
$16\times16$ planes. The lateral extension adds ten disjoint outer rings of
$16^2-12^2=112$ cells each. A baseline records both regions, with trigger
diagnostics for downstream only. Compare summed post-commit inventories
including arrivals over pushes 76–150. The four-seed activity decision is
separate from the individual-run ledger.

## Running the checks

Run from the AMPS root with a fresh scratch path, a normally built
`srcMoonPlasma` MPI executable and completed [campaign](phase5_cases.py)
directories. The local numerical tests compile the same planner and
charge-diagonal implementation used by the wind. The guard launches two
three-push tests and twelve expected rejections, all on four MPI ranks.

```bash
scratch=$(mktemp -d)
testdir=test/particle_population
bash "$testdir/run_phase5_wind_control.sh" "$scratch/local"
python3 -B "$testdir/phase5_wind_guard.py" "$binary" "$scratch/guards"
python3 -B "$testdir/phase5_wind_ledger.py" "$scratch/guards/"*-impulse
python3 -B "$testdir/phase5_wind_ledger_faults.py" "$scratch/guards/native-impulse"
python3 -B "$testdir/phase5_wind_ledger_faults.py" "$scratch/guards/nodal-impulse"
bash "$testdir/run_phase5_wind_inlet.sh" "$reference2" "$scratch/inlet" "$grouped"
```

The last check requires both solvers at cold and warm temperatures, seed
8301 and two pushes. Supply `ordinary` C16 and legacy `uniform` U32 cases
under `reference2`, with `uniform-control` cases under `grouped`. Omitting
the final argument skips the linked grouped check. Build with the same C++
standard library used for the runs to reproduce its random distributions.

The [standalone inlet replay](phase5_wind_inlet.cpp) shares the normal-speed
sampler. It enumerates physical face tiles independently of the AMPS tree.
With fine spacing $h$, tangential tile $k$ and random fraction $u$, U32
normally uses $kh+hu$. A coarse cell containing two adjacent tiles uses
$2\lfloor k/2\rfloor h+h((k\bmod2)+u)$. Those expressions are equal in
real arithmetic but can round differently at odd $k$. The control evaluates
the latter on the uniform mesh too. Require an identical retained tuple
digest across the grouped control and C16, including coordinates after
fractional flight. Preserve the unmodified U32 digest as a separate test.
The replay also checks that neither grouping changes a rim-exit decision.

A numerical mismatch is FAIL. A missing file, bad schema or failed launcher
is ERROR. A missing optional dependency is SKIPPED. Passing a receipt check
alone does not demonstrate effective, safe or fast population control.
