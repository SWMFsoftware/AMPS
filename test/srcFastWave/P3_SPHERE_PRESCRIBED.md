# P3 prescribed insulating sphere verification

S-A checks the radius-four insulating shell on a fixed cube of side 32 in
Gaussian NORM. S-B checks first-contact charge delivery along prescribed paths
in the same stationary body frame. The shell is a stationary signed sheet.
The field extends through it with unit permittivity on both sides. There is
no redistribution, conduction or emission in these fixtures. There are no
observational inputs and no self-consistent particle force calculation.

## Linked fixture

Build the standalone full-orbit NORM application on the normal AMPS
configuration path. Use two cells per block direction, a bounded mesh, the
Lapenta2017 mover, `AMPS_LINKED_COCHAIN_PUSH` and
`AMPS_B1_PRESCRIBED_PULSE`. The driver selects the assembled constrained
native route or the factored composite nodal route. Each run uses
`PIC::TimeStep` and the B1 divergence-constrained Maxwell advance. The actual
AMPS mesh contains uniform leaves of width four, a centred 2:1 patch or a
shifted 2:1 patch that intersects the sphere. The linked matrix covers one
and four MPI ranks. All data in the verification decks are deterministic.

The electric representation is

```math
E=N u+G_f p+G_D p_D,\qquad p_D=-\phi_D.
```

Here $u$ is constrained by the cell-mean divergence rows, $G_f$ contains
the interior scalar gradients, and $G_D$ carries the fixed wall potential.
The candidate builds the scalar stiffness by integrating products of
constrained Q1 gradients. It solves
$G_f^T W G_f p=-4\pi q_f-G_f^T W G_D p_D$ for the initial field. The
Dirichlet trace comes from a surface projection of the analytic potential.
Its gradient has zero curl, and its constant contribution cancels between
Ampère endpoints.

S-A uses a signed monopole and three Cartesian dipoles. The candidate reads
quadrature points with signed doses and scatters them on physical leaf owners
through the hanging-node transpose. The checker uses a different quadrature
order and pole orientation. It independently assembles and factors the
scalar Poisson matrix. It scores the charge, weak Gauss rows and electric
energy norm at step zero and the eight subsequent midpoint steps at
$10^{-11}$. Source omission, reversed dipole and doubled dose are planted
in the supplied quadrature. Offline analytic comparisons report fixed
interior, smooth exterior, interface and first exterior bands, plus closed
cap flux. The cap includes both radial sides and its conical side. Scalar
wall data integrate to zero around a closed loop. The offline oracle also
checks the incompatible sampled vector trace on a wall loop.

S-B uses a grounded cavity. The linked driver calls the same first inward
sphere intersection used by the mover for each prescribed straight path.
The last moving segment stops at the contact time. Each real leaf owner
deposits one contribution from its part of the path, using three-point
Gauss quadrature. The laboratory impulse in the scalar test rows is
$(I_{\rm lab})_g=Q_p[w_f(x_c)-w_f(x_0)]$. Grid crossings split the path before
quadrature. The trajectory fault cases preserve the correct contact event
while changing the current or the retained deposit. The linked fixture
keeps the signed contact record and the charge on its constrained hats for
the rest of the run. The trajectories remain prescribed. The S-B matrix
uses uninterrupted histories, and the separate restart card below checks
checkpointing.

The checker uses an independent continuous root, independently rebuilds
the impulses and endpoint weights, and directly solves the full mixed
electric Gram system. It checks the discrete field history, signed work,
and physical curl-free projection through eight quiet steps. The field
gates are $10^{-11}$, and the charge/history ledger gates use
$2\times10^{-12}$ of gross incident or moving charge. The all-relative
drift control must give the prescribed signed held-charge miss. Laboratory
and split delivery use the same grounded walls, paths and reviewed
arithmetic budgets. The static uniform-fine reference measures physical
witness differences at common exterior locations. The existing
full-step-current behavior is represented by the overshoot control.

## Reproduction

From the AMPS source root, set `OPENBLAS_NUM_THREADS=1` and
`OMP_NUM_THREADS=1`. Use a separate output directory for each test group.

```bash
python3 -B test/srcFastWave/oracle/p3_sphere_ab.py prepare static "$sa" \
  --executable "$amps" --exports "$chart_exports"
python3 -B test/srcFastWave/oracle/p3_sphere_ab.py prepare delivery "$sb" \
  --executable "$amps"
python3 -B test/srcFastWave/oracle/p3_sphere_ab.py run static "$sa" --jobs 2 &
static_pid=$!
python3 -B test/srcFastWave/oracle/p3_sphere_ab.py run delivery "$sb" --jobs 3 &
delivery_pid=$!
wait "$static_pid"
wait "$delivery_pid"
python3 -B test/srcFastWave/oracle/p3_sphere_ab.py score static "$sa"
python3 -B test/srcFastWave/oracle/p3_sphere_ab.py score delivery "$sb" \
  --exports "$chart_exports"
```

Each case preserves its command, generated input, linked mesh, signed
history, log and exit status. PASS means all registered checks passed or
the designated detector caught a planted fault. A ran-and-missed numerical
gate is FAIL, a launch or receipt failure is ERROR, and unsupported
qualification is SKIPPED. Fine-grid continuum comparisons are separate from
the compact linked gate. Near-sheet force, physical duration, charged
restart, nonlinear contacts and a solar-wind sphere calculation require
additional evidence.

## Quiet endurance after contact

The sphere driver accepts an optional final `quiet-steps` argument.
Use 4,096 at `dt = 0.125` or 8,192 at `dt = 0.0625` for 512 normalized
time units. Add the number of prescribed flight steps to the requested
total steps. Omitting the final argument retains the original eight-step
hold. The fixture creates no moving AMPS particles and applies no Gauss
relocation. The extended hold uses a compact centred or shifted chart
and the same prescribed laboratory-current path as S-B.

At the end of the prescribed flight, solve independently for the
curl-free field of the final total charge. The free electric energy
relative to that held field and the magnetic energy define the
transient energy. It bounds the subsequent electric excursions in the
grounded cavity. The independent check reconstructs the weak charge and
the Ampère and Faraday rows. It compares the measured energy drift with
the accumulated residual work and floating-point allowance. Restart
equivalence has its own gate.

Append `scalar` after `quiet-steps` to test scalar constraint preservation
during the unforced hold. This mode requires an ordinary laboratory-current
delivery. With the vector field fixed, it reconstructs the new scalar
coefficients from the signed charge inventory using the cached scalar
stiffness factor. The corrected coefficients enter the check of the
original midpoint equation. The associated gradient has zero discrete
curl, so the magnetic update uses the same vector field.

Append `save=step checkpoint=file` to write a verification checkpoint at
the designated completed step. Pass `resume=step checkpoint=file` with the
same physical inputs, solver method, and final step count to resume.
The state includes the electric and magnetic coefficients and the
absolute contact clock. Contact IDs are the immutable input order.
The payload checksum, configuration identity, and expected epoch are
checked at read time. Compare the continued fields, deposition and hit
sequence to an uninterrupted run. The same card covers redistribution
between one and four MPI ranks. The general production restart path
has its own format and qualification.

Use the linked campaign runner from the AMPS root. Each group writes to
its own case directories and preserves the commands, inputs, field history,
checkpoint controls and scored results.

```bash
python3 -B test/srcFastWave/oracle/p3_sphere_resume_campaign.py smoke \
  --executable "$amps" --output "$sphere_runs"
python3 -B test/srcFastWave/oracle/p3_sphere_resume_campaign.py restart \
  --executable "$amps" --output "$sphere_runs"
python3 -B test/srcFastWave/oracle/p3_sphere_resume_campaign.py long \
  --executable "$amps" --output "$sphere_runs"
```

The [reciprocal recovery oracle](oracle/p3_sphere_reciprocal_recovery.py)
accepts the centred and shifted NPZ references produced by
`p3_sphere_static.py --reference`. It compares the local field fit,
the charge change and the path-integrated current on the exterior side.
The [moving-coordinate oracle](oracle/p3_moving_coordinates_periodic.py)
checks continuity, Gauss law, energy and phase on a uniform periodic
line with prescribed charge transport and constant coordinate velocity.
