# Reusing the ECSIM current-preparation halo buffers

## Local verification contract

Compare the current-preparation exchange at revision `4670f45` with an implementation that retains its two packing arrays for the lifetime of the comoving mesh plan. Run the same periodic 1- and 4-rank meshes, input, compiler, one thread, native MPI collective and peer order. Each solve still sums deposited partials onto the owner and publishes the owner value, or publishes directly for a copy-only pass. A scratch record contains 3, 4, 6 or 8 doubles according to the physical field requested. No external data or stochastic sampling enter the communication control.

1. Use the linked `gc-center-halo-periodic` mesh. In a dedicated `--workspace` control, alternate widths 8, 3, 6 and 4 twice, using both copy and sum followed by copy. Compare every local owner and replica with a fresh exact-sized workspace, bit for bit. Independently check copy and sum using integer-exact component values and a global count of **distinct** data objects for each periodic key. Put canaries on either side and after the selected components. A reused narrow message must never resend stale components from the preceding wide message. Check that exchange can also run with a separate workspace. Measure allocated capacity over the repeated sweeps. Run the established GC magnetization component test as a separate consumer.
2. Compare the baseline and new full-orbit taper/shear nightly with their existing physical gates and rank-local mesh invalidation test. Compare every row of their first-solve charge files at the same rank count on deterministic loads. Include the two-step strict-comoving temperature/work nightly on the full-orbit warm fixture. Preserve the existing numerical tolerances for that MPI particle evolution.
3. Record `MPI_Alltoallv` payload by direction, excluding self traffic when reporting inter-rank bytes. Include datatype and distinct send/receive peer counts. For a frozen call sequence the count vector, collective order and payload must match between implementations. Record timings as local observations on this shared machine. Comparing whole-step speed on the target cluster requires the paired timings in the full-orbit proposal.

Store stdout, existing scorer results, baseline and candidate source and binary hashes, and the communication and canary comparisons under `test_output/gc_pic/`. A differing copied bit, stale component, changed peer payload or failed regression is a failure. A missing case or failed process is recorded separately. These cases qualify workspace reuse on the stated meshes. They do not establish scaling or test an alternative MPI transport.

## Real uniform-mesh redistribution and measured allocations

The pure full-orbit sparse-current fixture now accepts
`--fo-charge-advection taper moving 1 --first-solve --repartition` with
`AMPS_SCREEN_CURRENT_ESTIMATOR=support-normalized` and four ranks. It
captures the actual owner, particle and Maxwell source before and
after moving blocks through the standard AMPS repartitioner, with
the timestep frozen. The stale-plan arm uses
`--stale-halo-after-repartition` to exercise the production generation
guard. The rank-local generation values are invalidation keys, and
one redistribution can increment them several times.

The local profile uses [a private build overlay](profile/install_p4_workspace_profile.py).
Its allocator accounts only for vectors used to pack and unpack the
halo. It measures real allocation and release requests and separately
times the packing loops, MPI calls, and unpack loops. Run the
instrumented variants serially on matching core bindings. Use the
PMPI byte trace in a separate run. Both dense and sparse cases
measured 62 allocations per rank per steady preparation in the
per-call build and zero in the cached build. The two layouts in the
cluster timing contract supply the formal performance decision.
[Local build and run evidence](../../test_output/gc_pic/fo-p4-local-closeout.BsT8yTHP/README.md) · [Independent scorer](profile/score_p4_workspace_local.py) · [Cluster timing contract](../srcGCUniformOscillation/FO_P4_TIMING.md)

## Particle transport across a change of resolution

Build the bounded AMR test with
`ParticleWeightMode=SpeciesLocalParticleWeight` and individual weighting
enabled. Set `AMPS_AMR_CROSSING_LOCAL_WEIGHTS=1` and run the existing
`--amr-crossing-mixed` fixture on one and four ranks. Choose
`straight`, `gyro-base` or `gyro-half` using
`AMPS_AMR_CROSSING_CASE`. The fixture sets a coarse-to-fine base-weight
ratio of (2:8) and holds represented launch charge equal to the
equal-weight control. The MPI endpoint ledger records both the
individual correction and the represented number.

The crossing check compares the production trajectory and ownership
with its analytic prescribed-field solution. The independent charge
oracle integrates the same paths over virtual fine centre-CIC faces,
then sums the extensive charge and shared-face subtile flux into the
physical leaf cells. A weight jump gives the separate destination
source ((q_1-q_0)S_i(X_1)). The linked test observed that jump on
ordinary transit in both directions. This charge oracle exercises
prescribed motion. Qualification of charge in the coupled adaptive
field solve requires a linked Maxwell test.
[Contract and result](../../test_output/gc_pic/fo-three-local.4amDN8Vl/amr/card.md) · [Face flux scorer](../../test_output/gc_pic/fo-three-local.4amDN8Vl/amr/score_transport.py)

### Owner-published weight transport on the fixed AMR hierarchy

The full-orbit Lapenta mover can carry the physical number represented by a
marker across a change of block base weight. For an existing marker with
individual correction $c$, species base $W_s$, and unchanged velocity
across a numerical block boundary, its represented number is $N=W_sc$.
The surviving marker leaves the push with
$c_{\rm dest}=c_{\rm src}(W_{s,\rm src}/W_{s,\rm dest})$.
This keeps $q_sN$, $m_sN$, the momentum and the kinetic energy associated
with that velocity continuous at a numerical interface. A physical wall
can change the velocity and a physical collection can remove the marker.

In a host, single-mover-thread MPI full-orbit ECSIM deck, select
`TimeStepMode=SingleGlobalTimeStep`,
`ParticleWeightMode=SpeciesLocalParticleWeight` and
`ParticleWeightCorrectionMode=on`. Add this line to `#General` to
enable the transport at configuration/build time.

    define _PIC_ECSIM_CONSERVATIVE_WEIGHT_TRANSPORT_ _PIC_MODE_ON_

The option defaults to OFF. An application may instead call
`PIC::FieldSolver::Electromagnetic::ECSIM::ParticleWeightTransport::Enable()`
on every MPI rank after species/mover selection and before the first
particle sweep. The fixed-hierarchy contract covers the global timestep,
physical full-orbit species, and the ordinary Lapenta2017 mover route.
The solver rejects a late selection, a stale mesh generation, an invalid
owner weight and an unreachable destination. The existing ambipolar sphere
calls the same final-destination operation on its previously supported path.

`MoveParticles()` snapshots the current owner weights once per sweep. On
first use it resolves periodic images to real blocks and requests the species
weight vector from every needed owner. Later publications reuse the peer
layout. The floating-point records carry only species base weights. On a
reflection, the final block after the reflected drift determines the
conversion. A physical birth during the sweep keeps the birth weight chosen
by its source or wall policy. An unchanged base has an exact no-op. Each
surviving marker retains its trajectory and its independent identity.
Determining particle sampling resolution on the refined side requires a
separate loading or splitting study.

### Running the fixed-mesh weight tests

Use two separately configured copies of the bounded
`input/test/gc-center-halo-amr-norm.input` fixture. Set
`ParticleWeightMode=SpeciesLocalParticleWeight` in both. Retain the input
default for bounded transport and let its driver select the candidate through
the API. In the second deck change the existing periodic macro to
`_PIC_BC__PERIODIC_MODE_ON_` and select conservative transport with the
`#General` line above. Build each with the normal AMPS `make amps` target.
From the source root, run the following with Python 3.10 or later.

    bash test/srcGCCenterHalo/run_amr_weight_transport.sh \
      /absolute/path/to/bounded/amps /absolute/path/to/periodic/amps \
      /absolute/path/to/new-campaign

Set `AMPS_AMR_EQUAL_ARCHIVE` to the original 12-case equal-weight campaign
directory to add a byte comparison against the old linked output at each
MPI layout. The suite preserves exit status, stdout and all per-marker
records. Its independent scorer checks trajectories before integrating
the observed paths on the virtual fine lattice. It checks each sign in a
co-moving neutral pair independently. It also verifies the $W_f=1/4$
reversed assignment, a poisoned nonowner base of 64, exact dyadic
represented charge, a $2\times10^{-12}$ extensive per-leaf continuity
bound and the $[3.5,4.5]$ second-order gyro refinement interval. In the
periodic topology 24 markers cross the six faces with variable owner bases
and every image assigned base 256. The callback, stale-generation,
disabled-route and stale-owner controls require distinct refused inputs
and the expected diagnostic. Two corrupted copies of a real interrank
receipt deliberately omit or duplicate one conversion and must fail the
charge gate.

The newborn test also runs the native centre charge deposit independently
of the allocator control. In a uniform unit-cell mesh, the otherwise empty
domain receives one new positive marker. A prescribed, field-free dispatch
during an active sweep moves it from one cell centre to the next. Their
base weights are 2 and 8. The source specifies correction 0.5 in the
destination representation. The first ECSIM `ComputeNetCharge(false)`
must integrate to exactly $8(0.5)q_s=4q_s$, entirely on that destination
cell. Reverse its velocity between observations to force the normal next
global push back across the face. The owner must now read base 2,
correction 2 and the second deposit $4q_s$. The four-rank path crosses a
real MPI boundary both ways. Raw full-orbit trajectories, the independent path-flux
diagnostic, and adaptive Maxwell field accuracy have separate scopes.
[Crossing and fault scorer](check_amr_weight_transport.py) · [Linked launcher](run_amr_weight_transport.sh)
