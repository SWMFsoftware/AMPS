# P3 loaded bounded field verification

The compact loaded case exercises the B1 divergence-constrained electric
space with actual particles. Build the bounded full-orbit NORM fixture
described in [P3_B1_LINKED_PULSE.md](P3_B1_LINKED_PULSE.md). Use the
opt-in `AMPS_B1_PRESCRIBED_PULSE` and `AMPS_LINKED_COCHAIN_PUSH` build.

```sh
mpiexec -n 4 /absolute/build/amps --fo-b1-loaded \
    native central face x 1 0.125 electron laboratory none
OPENBLAS_NUM_THREADS=1 python3 -B \
    test/srcFastWave/oracle/score_p3_b1_loaded.py /absolute/run/directory --steps 9
```

Run the MPI command inside a fresh directory containing `PT/plots`.
Replace `native` with `composite` to use the projected operator. The
geometry accepts `uniform` and `central`. Use `face`, `edge` or
`corner` to move the launch near the corresponding part of the patch.
The following arguments set the orientation, drift sign and time step.
The final three arguments select the particle loading, current law and
planted fault. The compiled fixture validates these values.

The two markers begin at the same point with equal represented number
and opposite unit charges. Their masses are $1/16$ and $1$, respectively.
The cold pair is force free in the constant lift $E_0=-U\times B_0$.
The `electron` or `ion` launch adds a signed velocity increment of
$1/64$ parallel to the guide field to just one species. The resulting
current exercises the gradient response as the particles move through
the mesh. Each case runs nine steps with no replenishment.

At each stored half-position the field uses the leaf containing the
marker. The perturbation electric field is

$$
E'=\Psi z,\qquad \Psi=[ND^{-1/2},G_f],\qquad Hz=0.
$$

Here $N$ interpolates the vector field from independent nodes and $D$ is
the lumped nodal volume. The constrained gradient $G_f$ is evaluated
within the leaf. Its trace can have a different normal derivative on
either side of an interface. $H$ enforces the cell-average divergence
constraint on the vector coefficients. The prescribed wall potential
supplies the affine lift. The independent scorer reconstructs the mesh
and basis from the chart geometry.

For signed represented charge $Q_p$ and physical charge-to-mass factor
$a_p=\Delta t\,q_s/(2m_s)$, let $R_p$ solve
$v=R_p w$ if $v=w+a_p v\times B_p^n$. The physical midpoint velocity
and field current on the same launch sample are

$$
\bar v_p=R_p[v_p^n+a_p(E_0+\Psi_p z_m)],\qquad
j=\sum_p Q_p\Psi_p^T(\bar v_p-s_p).
$$

The laboratory current has $s_p=0$. The relative current uses the
smoothed drift and its nodal motional field to form
$s_p=R_p(U_p+a_p E_{u,p})$. The compact split control applies this
subtraction to the vector rows while the gradient rows see the physical
laboratory current. The physical mover always receives $E_0+\Psi_p z_m$
and the old magnetic field.

Write $s=\Delta t/2$, $M=\int\Psi^T\Psi\,dV$ and let $C$ act as the
volume-scaled mean curl. Eliminating the magnetic midpoint gives

$$
(M+s^2 C^T C+4\pi sK)z_m+H^T\lambda
=Mz^n+sC^T b^n-4\pi s j_0,\qquad
K=\sum_p Q_p a_p\Psi_p^T R_p\Psi_p.
$$

The rebuilt compact native saddle matrix includes the full
nonsymmetric particle response. The composite action applies the
particle rotation and gather transpose between projections onto
$\ker H$. Its AMPS GMRES uses five cycles of up to 60 columns with
an independently recomputed field receipt. Advance the two endpoints
with $z^{n+1}=2z_m-z^n$ and $b^{n+1}=b^n-\Delta t C z_m$.

The run exports the mesh in `b1-chart.tsv` and the fields, consumed and
laboratory currents, and owner particle launch/push records in
`b1-loaded.tsv`. Particle records include the velocity produced by
Lapenta before boundary handling. A rank and buffer-slot key identifies
that observed push. The seed has one marker per species so the independent
verifier can also compare consecutive free flights across AMR.

The independent scorer measures source and field actions, original
Ampère and Faraday rows, field and kinetic work, constraints, the old-B
and midpoint-E gathers and the actual mover update. It compares to a
compact direct reference and checks planted faults separately. The wind
and source-history cases require the completed-boundary ledgers of W2.

## Completed-push charge and sources

The optional final argument `no-source`, `inflow`, `reverse-escape` or
`corner-rim` opens the charge inventory. The marker record carries an
immutable integer through rank and level changes. The inflow fixture
inserts an electron on push two and an ion on push four, with prescribed
face positions and ages. The rim control rejects draws whose free-flight
endpoints cross the tangential wall. The escape control uses the ordinary
mover to remove a marker in the first push.

The linked finish callback deposits after physical motion, exchange and
injection. The independent verifier reads `b1-sources-<rank>.tsv` and
`b1-ledger.tsv`. It recomputes the free-row time-centred charge and signed
transport omitted from the field current. It reports the original Gauss
residual, the time integral of the omitted gradient current and their
sum. The separate weak wall reaction includes the affine lift. The
initial charge deposit supplies both previous slots at startup.

```sh
mpiexec -n 4 /absolute/build/amps --fo-b1-loaded \
    composite central face x 1 0.125 electron relative none inflow
OPENBLAS_NUM_THREADS=1 python3 -B \
    test/srcFastWave/oracle/score_p3_b1_sources.py /absolute/run/directory --case inflow
```

## Body-free wind sizing

The nonperiodic four-cell-block deck enables the same linked field and
mover definitions. The body-free `bounded_field_space: ecsim` block
selects `representation = enriched-divergence`, `wall = scalar-lift`
and `source = bounded-relative`. Keep the conservative AMR weight
transport and use `method = off` in `gauss_relocation: ecsim`.

The wind-scale native path assembles the electric block $A$ and its
constraint rows. With $P=I-H^T(HH^T)^{-1}H$, GMRES uses
$(PAP+I-P)y=Pf$ and the inverse of the electric diagonal projected on
both sides. The electric diagonal includes the current push's particle
response, and the constraint factor is reused on the fixed mesh.
Recover $z_m=Py$ and $\lambda=(HH^T)^{-1}H(f-Az_m)$ after the solve.
Check both original assembled saddle rows and the independent
field and particle ledger at the same 300-column limit. The compact
native reference uses the direct saddle factorization.

Composite retains its projected response and collective owner
contributions. The setup first tries the full unshifted constraint
Gram. When the unpivoted factor does not have finite positive pivots,
a pivoted factor can be used if it passes the projection witnesses.
The fallback proposes independent rows from a shifted Gram matrix,
factors the unshifted selected system and checks that its retained span
contains each omitted row. Sparse QR is available if this test fails.
During the solve the original divergence rows are checked, including
any rows removed from the linear system.

Report setup time, solve columns, independently checked residuals and
evidence volume before scheduling longer trajectories. The rank-zero
assembly and replicated vectors are development paths.

## Grounded cold-plasma cavity

The compact WK fixture uses the same full-orbit PIC time step, enriched
field solver and Lapenta mover on a uniform or centred 2:1 mesh. Use
the two-cell-block build from the loaded response test. In a fresh
working directory with `PT/plots`, run for example

```sh
mpiexec -n 4 /absolute/build/amps --fo-b1-cavity native central 2 none
```

Repeat with `native` and `composite`, `uniform` and `central`, one
and four ranks and all four values of the amplitude index
`-2`, `-1`, `1`, `2`. The amplitude is the signed index times half
the carrier of $3.125\times10^{-6}$ Gaussian NORM. The `gradient`
control changes the reciprocal gradient coupling and should fail the
independent physical gather or current gate.

The physical chart is a cube of side 32. The vector part has all three
components pinned on the walls, and the scalar part has a grounded
Dirichlet trace. The gradient may therefore have a nonzero wall-normal
electric component. This is the constrained comparison space for B1.
The launch samples the curl of a polynomial vector potential with
vanishing trace and first derivative, then projects the normalized
vector coefficients into the kernel of the interior mean-divergence
rows. The scalar coefficient is initially zero. The launch has zero
magnetic perturbation on a guide field $B_z=1/8$. The weak scalar Gauss
diagnostic and the vector divergence restriction are distinct.

Each leaf has two Gauss sites per coordinate, with a cold electron and
ion at each site. Co-location and equal represented particle number
make the initial deposited charge zero. Two-point quadrature integrates
the local products of vector shapes and scalar shape derivatives in the
linear plasma response. The linked run treats the physical particle
position and the old magnetic field as dynamic. It advances four steps
with $\Delta t=1/8$, laboratory current and relocation disabled.

The independent reference freezes the equilibrium positions and
uses the constant guide for the linear magnetic rotation. It rebuilds
the hanging traces, electric Gram, curl and independent divergence rows
from the exported mesh and advances its own fields and particle
velocities with a sparse saddle solve. Compare the odd parts of both
signed-amplitude pairs and use their difference to bound finite-amplitude
effects. At each linked step independently rebuild the particle gathers,
current and Maxwell rows using the recorded moving positions. The
kinetic-work ledger and the field-work residual use the perturbation
energy scale. The normal wall samples, wall tangent and adjacent AMR
face, edge and corner samples are checked separately.

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B \
    test/srcFastWave/oracle/score_p3_wk_cavity.py /absolute/campaign
```

The scorer expects one directory under `campaign/runs` per run, named
`METHOD-GEOMETRY-RANKS-AMPLITUDE-FAULT`, with the raw AMPS reports and a
`status` file containing the exit code. The characteristic detector
control in `oracle/p3_wk_characteristics.py` plants known incoming and
outgoing vacuum signals on all six face orientations, including overlap.
The detector control uses vacuum characteristics. An actual plasma
return measurement needs the appropriate dispersive impedance and
linked probe records.

## Linked periodic pilot

Configure `test/fo-b1-periodic` in a private tree and build with
`make amps`. The deck inherits the ordinary periodic full-orbit
configuration and enables the B1 research fixture. Its physical
4³ torus has unit leaf width and two cells per block. For example,
launch inside a directory containing `PT/plots` with

```sh
mpiexec -n 4 /absolute/build/amps --fo-b1-periodic oblique 2
```

The available modes are `axial` and `oblique`. Run the amplitude indices
`-2`, `-1`, `1`, `2` on one and four MPI ranks. These select both signs
at full and half amplitude of a $10^{-6}$ normalized electric carrier.
Each fixture advances four pushes at $\Delta t=1/8$. The species start
cold on the two-point tensor Gauss sites. The selected Fourier field
and a constant electric vector share the launch. The fitted mean E
history therefore tests all three harmonic vector components.

The production periodic octree supplies physical owner leaves to the
composite nodal trace. Its image blocks still support ordinary AMPS
particle exchanges. The enriched field advance identifies masters
across each periodic seam and imposes the volume-averaged vector
divergence on every physical leaf. The scalar potential satisfies
$\sum_i V_i\phi_i=0$, where $V_i$ is the integrated nodal hat weight.
That gauge removes the constant scalar direction while retaining the
three constant electric vectors. The geometry and fields use the
periodic cochains and the mover receives their old magnetic and
midpoint electric gathers through the linked dispatch.

The independent scorer integrates the periodic Q1 field and response
functions in one leaf and advances the Fourier and uniform blocks
separately. It certifies the actual leaf chart, physical fields, marker
motion, charge-current scatter and Maxwell work. Use
`oracle/score_p3_wk_periodic.py CAMPAIGN` with one BLAS thread and raw
directories named `runs/MODE-RANKS-AMPLITUDE` under the campaign.
This compact check precedes periodic AMR scattering and physical wall
return tests.

## Linked mixed periodic pilot

Use `test/fo-b1-periodic-mixed` for the companion mixed grid.
The physical torus has side 8, with width-2 cells outside the
`[0,4)^3` patch and width-1 cells inside it. The startup mesh hook
splits each of the seven periodic copies of the patch before AMPS
allocates blocks or forms the owner lists. AMPS verifies that every
image is congruent with its physical partner. The physical torus
has 120 leaf cells, 90 canonical nodal masters and 1,920 cold markers.
The deck uses a species-global base weight and a per-marker multiplier
proportional to physical leaf volume.

```sh
mpiexec -n 4 /absolute/build/amps --fo-b1-periodic mixed 2
```

Use the same signed/half-amplitude indices as the uniform pilot.
The oblique carrier has mode `(2,1,1)`. The candidate projects its
nodal vector seed in square-root nodal-volume coordinates to enforce
every periodic leaf-average divergence row. The independent scorer
reconstructs the wrapped coarse-cell restrictions and applies its own
volume-weighted projection. It advances the resulting mixed linear
response in the 251-dimensional constrained space and checks the
runtime trajectory and particle record. Score with
`oracle/score_p3_wk_periodic_mixed.py CAMPAIGN` using one BLAS thread
and case directories `runs/mixed-RANKS-AMPLITUDE`. Four early pushes
test the common field and particle path near the seams. Long-distance
transmission and reflection require resolved-packet measurements.
