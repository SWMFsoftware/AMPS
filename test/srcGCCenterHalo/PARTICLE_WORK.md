# Fixed 2:1 AMR particle-work audit

The linked test adapter in
[linked_cochain_particle_work.h](linked_cochain_particle_work.h)
runs after AMPS allocates the mesh. It uses the physical leaf tree and
checks each prescribed position with AMPS's live block lookup. It
compares the uniform mesh and the fixed 2:1 mesh, each on one and four
MPI ranks. The cochain arrays are private to the test. The diagnostic
combines rank-local accumulated contributions using a replicated
catalogue and MPI reduction. A sparse distributed halo implementation
and production ECSIM advancement are outside this test's scope.

## Equations and units

Each oriented electric degree is a line integral and each magnetic
degree a face flux. On a leaf of width \(h\), the Cartesian evaluations
\(S_1\) and \(S_2\) use \(h^{-1}\) and \(h^{-2}\), respectively. The
orientation of an ascending xz face points along \(-y\). The shapes
use quadratic nodal factors transverse to each oriented axis and
integral factors with unit moments on their own oriented half-intervals.
\(P_1\) and \(P_2\) restrict fine interface traces from coarse master
cochains. Thus \(E_p=G_p e\), with \(G_p=S_{1,p}P_1\), and
\(B_p=S_{2,p}P_2 b\), use the same field degrees as the candidate
vacuum advance.

The prescribed test uses nonrelativistic Gaussian normalized units,
\(c=1\), \(\Delta t=1/8\). The same physical charge \(q_p\) and
represented marker count \(W_p\) weight the field current and the kinetic
energy change. At a fixed position, let
\(a_p=\Delta t\,q_p/(2m_p)\) and \(T_p v=a_p v\times B_p/c\). The magnetic
rotation and midpoint from one implicit velocity step are

\[
A_p=(I-T_p)^{-1},
\qquad
\bar v_p=A_p(v_p^n+a_p G_p e),
\qquad
v_p^{n+1}=2\bar v_p-v_p^n .
\]

The integrated dual current and its electric response are

\[
J(e)=\sum_p G_p^Tq_pW_p\,\bar v_p,\qquad
K=\sum_p G_p^T\left(\frac{\Delta t\,q_p^2W_p}{2m_p}\right)A_pG_p.
\]

The linked test applies \(K\) matrix-free, by gather, local rotation
and transpose scatter. Both master transfers matter even when the
deposit is collected to the correct rank. The sparse oracle explicitly
forms \(G^T\operatorname{diag}(q_p W_p a_p A_p)G\) and solves the
individual Cartesian rotations by direct linear algebra. Magnetic
rotation makes \(K\) generally nonsymmetric. Since \(T_p\) is skew,
\((A_pg)\cdot g=\lVert A_pg\rVert^2\) for a real particle vector \(g\).
This gives the nonnegative electric quadratic form independently of
symmetry.

The pairing is \(\Delta t\,e^TJ=\sum_p\Delta t\,q_pW_p E_p\cdot\bar v_p\),
which equals the marker kinetic energy change. The scatter has no extra
cell-volume multiplier. When the Maxwell update uses a primal electric
current, it uses \(M_1^{-1}J\) with the consistent electric metric
\(M_1\), so the work contraction is \(e^T M_1(M_1^{-1}J)\). The
independent test checks both contraction paths and every master
component of the resulting current. Charge continuity requires its
own trajectory-based diagnostic.

## Evidence and replay

The [frozen card](../../test_output/gc_pic/fo-amr-particle-work.k3hAuN6l/card.md)
specifies the markers, unit conventions, transfer faults and declared
limits. The [evidence and exact build recipe](../../test_output/gc_pic/fo-amr-particle-work.k3hAuN6l/README.md)
give the archived first-run adapter diff, actual run commands, hashes
and raw receipts. The common centre-halo source also exposes the two
particle-work CLI modes for a new bounded NORM build. The independent
[scorer](../srcGCUniformOscillation/oracle/fo_amr_particle_work.py)
reads the receipts and compares physical cochain keys across layouts.
The reference is an independently assembled numerical operator.

Use the regular bounded NORM centre-halo configuration with non-uniform
mesh support and four cells per block per axis. Run both mesh modes
with the same executable.
Set AMPS_EXE to the absolute executable path and out to a new absolute
campaign directory before running from the source root.

```bash
set -e
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for mesh in uniform mixed; do
  mode=--linked-particle-work-uniform
  if [ "$mesh" = mixed ]; then mode=--linked-particle-work-amr; fi
  for np in 1 4; do
    run="$out/$mesh-$np"
    mkdir -p "$run"
    (cd "$run" && mpiexec -n "$np" "$AMPS_EXE" "$mode" >run.log 2>&1)
  done
done
/usr/bin/python3 -B test/srcGCUniformOscillation/oracle/fo_amr_particle_work.py \
  "$out" "$out/score.json"
```
