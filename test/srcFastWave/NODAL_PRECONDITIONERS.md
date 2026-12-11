# Composite-nodal preconditioner experiments

These tests check whether an approximate inverse gives the same midpoint
fields, particle work and sphere collection, and whether it reduces elapsed
time once setup and applications are included. The periodic and small bounded
fixtures measure those effects locally. For an application-scale decision,
use matched eight-step runs on both target resolutions with distributed
field and Krylov vectors.

## What changes in a solve

In Gaussian NORM units with light speed one and $s=\Delta t/2$, GMRES solves the free master-node equations

$$
 A E_m=f,\qquad
 A=M_E+s^2 C^T M_B C+
 4\pi s^2\sum_p (W_p q_p^2/m_p) H_p^T R_p H_p .
$$

$M_E$ repeats the lumped master volume on its free electric components. $M_B$ is the leaf volume. $C$ includes the hanging-node trace. $H_p$ is the trilinear electric gather at the marker. With $t=sq_pB^n_p/m_p$, the rotation acts on $u$ as $(u+u\times t+t(t\cdot u))/(1+t\cdot t)$. The skew part matters in a magnetized plasma. The particle contribution to each original matrix-vector product uses the actual markers, their represented populations and their old gathered magnetic fields. The midpoint then drives Faraday's law and the full-orbit push.

The candidate is a right inverse applied to a Krylov vector. It approximates the symmetric part of the particle response with frozen per-leaf populations and the guide field. Products of trilinear shape functions have one-dimensional mean $1/3$ for equal local ends and $1/6$ for opposite ends. Both corner weights include the actual hanging-node trace before contributions are assembled on a master. Empty plasma leaves keep their Maxwell terms. On a perfectly conducting outer wall, tangential electric components are prescribed. The wall-normal component at a face interior remains an unknown.

| Arm | Action on a residual |
| --- | --- |
| Identity, volume | Identity control or componentwise division by the electric volume. The latter is the existing mixed-mesh baseline. |
| Vacuum, scalar, point Jacobi | Invert the vacuum Maxwell diagonal, the loaded symmetric diagonal, or its full principal block at each node. At a wall retain only the free components. |
| Two weighted sweeps | Apply damped point-block relaxation twice to the same positive reference system. |
| C-point, C-patch | Apply one pre-sweep, correct the coarse residual with $Q(Q^TA_{ref}Q)^{-1}Q^T$, then apply one post-sweep. Both arms use the same trilinear prolongation $Q$, adjoint restriction and coarse solve. C-point uses node blocks. C-patch adds overlapping solves on potentially truncated vertex stars with inverse-square-root multiplicity weights on both sides. |
| D-Schwarz | Add overlapping subdomain solves and a global coarse correction. The frozen bounded-operator screen records local factor fill. |

The relaxation bound uses the infinity norm of $S A_{ref}$ with an allowance for sparse product and row-sum rounding. The weighted step is at most $1.8/\lambda_{upper}$ and at most one. The actual linear system retains the nonsymmetric rotation for every arm. [Local C++ inverses](nodal_point_preconditioner.h) · [Constrained operators, smoothers and residual certification](oracle/nodal_preconditioners.py) · [Linked bounded cycle](../srcGCCenterHalo/nodal_cavity_cycle.h)

## Run the comparisons

Use the Table target
`make test_analytic_fast_wave_amr_composite_nodal_preconditioners` for
the compact slab with all five explicit local choices. This builds once
and checks the wave history and the applied arm for each tracked input.
Use the development commands below for the signed interface pair and
archived-state replay. [Table commands and output](README.md#run-the-table-preconditioner-comparison)

Use separate configured build directories for the periodic fast wave and the bounded full-orbit application. The linked runs use a scalar CPU build and one OpenMP thread per MPI rank. Python reference tools require NumPy and SciPy, and the independent residual enclosure requires a wider `long double` than binary64. Run the following from the AMPS root. Set `work` to a new results directory, `periodic_amps` and `bounded_amps` to the corresponding built executables. Set `weak` to the archived weak launch directory and `interface` to the archive containing the signed `plus` and `minus` launches.

```sh
mkdir -p "$work"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
c++ -std=c++17 -O2 -I src/pic test/srcFastWave/nodal_preconditioner_check.cpp -o "$work/geometry"
for n in 4 8; do
  "$work/geometry" "$n" "$work/bounded-$n.tsv"
  for dt in 0.5 1; do
    python3 test/srcFastWave/oracle/nodal_preconditioners.py "$work/bounded-$n.tsv" "$work/screen-$n-$dt.json" --dt "$dt"
    python3 test/srcFastWave/oracle/nodal_preconditioners.py "$work/bounded-$n.tsv" "$work/fallback-$n-$dt.json" --dt "$dt" --fallback
    python3 test/srcFastWave/oracle/nodal_preconditioners.py "$work/bounded-$n.tsv" "$work/components-$n-$dt.json" --dt "$dt" --diagnostics
  done
done
python3 test/srcFastWave/run_nodal_preconditioners.py "$periodic_amps" "$work/linked" \
    --weak-reference "$weak" --interface-reference "$interface"
python3 test/srcFastWave/oracle/replay_nodal_preconditioners.py "$work/linked/archived" "$work/replay"
```

The manufactured screen returns a nonzero exit if an individual arm misses. Its JSON retains all arms and right-hand sides. The diagnostics separate the electric mass, vacuum and plasma response, quantify the principal-block contributions lost by omitting the fine level at interface masters, and record error energy after one sweep and one cycle. A seed of 34027 fixes the broadband load. At a nonzero right-hand side, the offline solves independently enclose both $\|f-Ax\|_2/\|f\|_2$ and $\|f-Ax\|_{M_E^{-1}}/\|f\|_{M_E^{-1}}$ at $4.5\times10^{-13}$. They allow 60 GMRES columns per restart and 1,200 overall. A zero right-hand side requires explicit absolute limits with the units of each norm.

The periodic launcher copies the selected `composite-nodal-<arm>.in` to
each run directory as `method.in` and records its SHA-256 hash. The six
files are in `input/test/ecsim-method/`. For example, the explicit
volume-inverse file contains the following block.
[Tracked method inputs](../../input/test/ecsim-method)

```text
#begin ecsim_method: full_orbit
  method = composite-nodal
  preconditioner = volume
#end ecsim_method
```

The `archived` input selects the existing baseline and sets
`dump_pre_solve = on` for the replay. Before reusing either saved step,
the replay checks the raw archived field-record hash and the geometry,
field and owner-particle files. It reconstructs the original operator
and checks its RHS independently. The periodic replay also applies the
two Galerkin cycles, which the bounded executable can apply live.
[Periodic test launcher](run_nodal_preconditioners.py) · [Particle-state replay](oracle/replay_nodal_preconditioners.py)

## Bounded cavity and absorbing sphere

Use the bounded executable configured for `input/test/gc-coupled-amr-norm.input`. The cavity has six PEC walls and either a uniform mesh, an interior patch, or a patch meeting the x wall. In the cube $[0,16]^3$, the initial $E_y$ is proportional to $\sin(\pi x/16)\sin(\pi z/16)$. Its normal value on the y walls is essential. The cold ions and electrons start at two Gauss points per axis per leaf. A separate sparse direct reference advances the linearized current and fields. The linked driver advances the actual moving markers, with a four-step signed wave and a half-amplitude repeat. The history gate is $10^{-6}$ of the carrier. The independent step and cumulative work checks use $10^{-10}$ of the initial wave energy, including the signed solver-residual work. The scorer plants a clamped y-wall normal and positive and negative missing work. [Bounded driver](../srcGCCenterHalo/nodal_pc_cavity.h) · [Independent cavity evolution](oracle/nodal_pc_cavity.py) · [Cavity and sphere scorer](run_nodal_cavity.py)

```sh
for patch in uniform central wall; do
  "$work/geometry" 16 "$work/cavity-$patch.tsv" "$patch"
  python3 test/srcFastWave/oracle/nodal_pc_cavity.py "$work/cavity-$patch.tsv" "$work/cavity-$patch.npz"
  for gather in volume affine; do
    for ranks in 1 4; do
      python3 test/srcFastWave/run_nodal_cavity.py "$bounded_amps" "$work" "$work/cavity" \
        --patch "$patch" --gather "$gather" --ranks "$ranks"
    done
  done
done
python3 test/srcFastWave/oracle/nodal_pc_cavity.py "$work/cavity-central.tsv" \
  "$work/central-companion.npz" --cycles "$work/cycles"
python3 test/srcFastWave/oracle/nodal_pc_cavity.py "$work/cavity-central.tsv" \
  "$work/sphere-companion.npz" --cycles "$work/sphere-cycles" --sphere-cycles
for arm in C-point C-patch; do
  python3 test/srcFastWave/run_nodal_cavity.py "$bounded_amps" "$work" "$work/cavity" \
    --patch central --gather affine --ranks 4 --arm "$arm" --cycle-dir "$work/cycles"
done
for ranks in 1 4; do
  for arm in volume C-point C-patch; do
    python3 test/srcFastWave/run_nodal_cavity.py "$bounded_amps" "$work" "$work/sphere" \
      --patch central --gather affine --ranks "$ranks" --sphere --arm "$arm" --cycle-dir "$work/sphere-cycles"
  done
done
```

At a physical wall the affine magnetic gather extends the incident-leaf support inward by one vertex ring. The weighted reconstruction reproduces a constant and all three first moments, including at wall edges, corners and the refinement join. Some wall weights are negative. A smooth quadratic test measures the remainder. A separate driven orbit compares nonuniform gathered B and the velocity update against the independent crossing reference. [Nodal magnetic projection](../../src/pic/ecsim/composite_nodal.h) · [Crossing reference](../srcGCUniformOscillation/oracle/fo_amr_nodal_crossing.py)

In the small sphere companion, fields extend through a sphere of radius 1.0625 centred at $(8.125,7.875,4.125)$. Geometry removes initial particle sites inside the sphere. A co-drifting pair hits the mathematical surface in the first step. Charge of each sign, absorbed kinetic energy, surviving marker counts and the response of exterior markers on interior field masters are checked. The sphere has its own frozen surrogate. Each MPI rank verifies its geometry, wall elimination, normalization and a sampled reference action before applying it. Absorption exercises numerical bookkeeping. Dielectric response, sheath structure and application collection rates require separate physical benchmarks.

## Evidence and decisions

The December 10 run retained the existing volume inverse as the mixed-mesh baseline. Both V-cycles reduced Arnoldi columns in the compact interface replay and in the small sphere case. Their additional work outweighed those savings in the measured implementations. Both also exceeded the proposed 1.25 fine/base column ratio in parts of the manufactured stress screen. Timings come from replicated fields with shared-machine execution. PC-3 requires the full-size bounded sphere and wake on both declared resolutions. PC-4 requires distributed fine fields, Krylov vectors and hierarchy storage and controlled paired timings. [Measurements, failures and outstanding gates](../../test_output/gc_pic/nodal-preconditioners.6gVkkIhd/REPORT.md)
