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

For sizing, native assembles the multiplier system on rank zero. GMRES
uses the electric diagonal $D_A$ and the Schur
complement $S=HD_A^{-1}H^T$ of the approximate saddle system. For a
residual $(r_z,r_H)$, first form $a=D_A^{-1}r_z$, solve
$S\lambda=Ha-r_H$, and return $(a-D_A^{-1}H^T\lambda,\lambda)$.
The numeric Schur factor is rebuilt with the particle response on
each push. The physical residual is checked against the original
assembled system at the same 300-column limit.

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
