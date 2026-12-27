# Cylindrical finite-volume reference for `magnetic-ring-1`

Independent reference ("oracle") for the fully coupled lateral-motion test of
the axisymmetric MHD library (proposal v3, Section 12 "Test meridional
induction and finite lateral motion", items 2 and 3, and Appendix B2).  It
solves the same physical problem as the spherical solver under test with a
different coordinate system, mesh, flux, reconstruction, induction scheme and
time integrator, and delivers the comparison data: conservative bin integrals
of the perturbation and the time-integrated flank transport, together with
its own refinement and domain uncertainty.

Namespace `AMPS::MHD::Reference::Cylindrical`.  SI units throughout.
Laboratory (inertial) frame, cylindrical coordinates (R, phi, z), z along the
background field, axisymmetric.

Independence: nothing here includes, links or was derived from the solver
under test (`src/models/axisymmetric_mhd/include`, `src`, `problems`, `analysis`,
`tests`, `archive`).  The only file used from outside this directory is the
shared reference error type (`../include/amps_mhd_reference/error.hpp`,
`../src/error.cpp`).  The equations below were derived from the conservation
form of ideal MHD and are verified against three independent analytic
solutions (Section 7).

## 1. Problem

Ideal single-fluid MHD, gamma = 5/3, mu0 = 1.25663706212e-6 H/m, no gravity,
no heating.  r0 = 1 m.  Background: rho0 = 1 kg/m^3 at rest, uniform
B_z0 = sqrt(mu0 rho0) vA with vA = 1 m/s, p0 = rho0 a^2 / gamma with
a = 1.5 m/s.  At t = 0, at constant density,

    p = p0 (1 + 0.2 exp(-[(R - 1.4 r0)^2 + (z - 0.5 r0)^2] / (2 (0.04 r0)^2))).

Compared at t_end = 0.1 r0 / sqrt(a^2 + vA^2) = 0.0554700196225229 s.

The azimuthal components v_phi and B_phi are **omitted** (not stored): they
vanish initially and stay zero by symmetry.

## 2. Equations and their derivation

Ideal MHD in conservation form, with P_t = p + |B|^2/(2 mu0) and
E = p/(gamma-1) + rho |v|^2/2 + |B|^2/(2 mu0):

    d(rho)/dt   + div(rho v) = 0
    d(rho v)/dt + div(T) = 0,     T = rho v v + P_t I - B B / mu0
    dE/dt       + div((E + P_t) v - (v.B) B / mu0) = 0
    dB/dt       = curl(v x B),    div B = 0.

**Divergences in cylindrical coordinates.**  For a vector F with
d/dphi = 0, div F = (1/R) d(R F_R)/dR + dF_z/dz.  For the symmetric tensor T
the unit vectors depend on phi (d e_R/dphi = e_phi, d e_phi/dphi = -e_R), so
the phi-derivative of T_phiphi e_phi e_phi contributes -(T_phiphi/R) e_R:

    (div T)_R = (1/R) d(R T_RR)/dR + dT_zR/dz - T_phiphi / R
    (div T)_z = (1/R) d(R T_Rz)/dR + dT_zz/dz.

With v_phi = B_phi = 0, T_phiphi = P_t.  Moving it to the right-hand side
gives the **geometric source P_t / R** of the R-momentum equation (the hoop
term of the total pressure; there is no source in the z-momentum, mass or
energy equations):

    d(rho)/dt     + (1/R) d(R rho v_R)/dR + d(rho v_z)/dz = 0
    d(rho v_R)/dt + (1/R) d(R [rho v_R^2 + P_t - B_R^2/mu0])/dR
                  + d(rho v_R v_z - B_R B_z/mu0)/dz = P_t / R
    d(rho v_z)/dt + (1/R) d(R [rho v_R v_z - B_R B_z/mu0])/dR
                  + d(rho v_z^2 + P_t - B_z^2/mu0)/dz = 0
    dE/dt         + (1/R) d(R [(E + P_t) v_R - (v.B) B_R/mu0])/dR
                  + d((E + P_t) v_z - (v.B) B_z/mu0)/dz = 0.

The magnetic tension is the -B B/mu0 part of the stress, the magnetic
pressure is inside P_t; both are physical (no equilibrium subtraction).

**Flux function.**  The poloidal field is B = curl(A_phi e_phi).  With
psi = R A_phi (the poloidal flux per radian, Psi = 2 pi psi; the uniform
field has psi = B_z0 R^2 / 2, i.e. Psi = pi R^2 B_z),

    B_R = -(1/R) dpsi/dz,     B_z = (1/R) dpsi/dR.

Uncurling the induction equation (the axisymmetric gauge has no azimuthal
potential gradient): dA_phi/dt = (v x B)_phi = v_z B_R - v_R B_z, hence

    dpsi/dt = -v_R dpsi/dR - v_z dpsi/dz:

psi is advected with the fluid (flux freezing).  The magnetic flux per radian
through an R-face is -[psi(R_f, z_{m+1}) - psi(R_f, z_m)], through a z-face
psi(R_{f+1}, z_m) - psi(R_f, z_m); the four fluxes of a cell telescope to zero
identically, so div B = 0 holds to round-off by construction.  No divergence
cleaning exists in this code.

**Finite-volume form** (per radian of azimuth, volume element R dR dz).  The
stored unknown of cell (i, j) is the plain average of R U,
q = (1/(dr dz)) int int U R dR dz, U = (rho, rho v_R, rho v_z, E):

    dq/dt = -[R_{f+1} Fbar_{f+1} - R_f Fbar_f]/dr - [Gbar_{m+1} - Gbar_m]/dz + Sbar,
    Fbar_f = (1/dz) int F_R(R_f, z) dz,   Gbar_m = (1/dr) int R F_z(R, z_m) dR,
    Sbar   = (1/(dr dz)) int int P_t dR dz   (R-momentum only).

For a uniform state at rest Fbar = P_t and -(R_{f+1} - R_f) P_t/dr + P_t = 0:
the hoop balance holds for any quadrature exact for constants.

## 3. Numerical method

| item | this reference | solver under test |
|---|---|---|
| coordinates, mesh | cylindrical (R, z), uniform cells, axis excluded | spherical (r, theta) |
| unknowns | cell averages of R U (conserved), nodal psi | - |
| reconstruction | unlimited fifth-order upwind-biased, conserved variables, through the R-weighted primitive function | MC-limited linear, primitive variables |
| face flux | global Lax-Friedrichs (Rusanov with one global speed) at face centres | HLLD |
| transverse accuracy | fourth-order average/point conversions (second differences, factor 1/24) for cell centres, faces and the source | - |
| induction | nodal flux function, d psi/dt = -v.grad psi, sixth-order central derivative plus Lax-Friedrichs sixth-difference dissipation; B is the discrete curl of psi | upwind constrained transport with HLLD coefficients |
| time | classical four-stage fourth-order Runge-Kutta, fixed step | SSP-RK2 |
| exterior | analytic state in 3 exterior layers | - |

Steps of one right-hand side (formulas in `stencils.hpp`, each verified on
monomials by `test_operators`):

1. Cell-centre point values of R U from the averages (deconvolution, 4th
   order), divided by R_i.  Field at centres and faces from the nodal psi:
   four-point midpoint interpolation and fourth-order staggered/central
   differences; the same field value is used on both sides of a face.
2. On each face, the two one-sided fifth-order values of the transversely
   averaged R U from five cell averages each, converted to face-centre point
   values with the transverse second difference and divided by the face radius.
3. Lax-Friedrichs flux at the face centre,
   F = (F(U_L) + F(U_R))/2 - (alpha/2)(U_R - U_L), alpha = max over the mesh
   of |v| + sqrt(a^2 + vA^2), recomputed at every stage.  Because
   U_R - U_L = O(h^5) the dissipation is a sixth-derivative term.
4. Face-averaged flux from the face-centre fluxes (transverse second
   difference); geometric source as the fourth-order area mean of P_t.
5. Nodal psi: velocity at the node by 4 x 4 interpolation of centre values,
   sixth-order central derivatives, dissipation (alpha/60) h^5 d^6 psi/dx^6
   per direction (the same dissipation the fifth-order upwind operator has).

The scheme has no limiter, floor or fallback: it is meant for smooth
solutions.  A non-positive density or pressure or a too large time step
throws `ReferenceError`; the reference is then unavailable (never a pass).

**Time step.**  CFL number = dt alpha (1/dr + 1/dz).  The default is 0.8.
The von Neumann limit of the fifth-order upwind operator with RK4 is about
1.4 per unit of this number (an estimate from the known one-dimensional
limit, not a proof for the coupled system); the solver refuses more than 1.2.
Halving the step changes the ring result by 1.3 % of what refining the mesh
changes (Section 7).

## 4. Comparison data

**Bins.**  Window 1.15 <= R/r0 <= 1.65, 0.25 <= z/r0 <= 0.75, 32 x 32 uniform
bins (bin width r0/64).  The mesh must have cell edges on the bin edges:
`--cells-per-r0` a multiple of 64 on the default domain; a misaligned mesh is
refused.  Each row holds the bin volume pi (R_hi^2 - R_lo^2)(z_hi - z_lo) and
the **volume integrals** over the full ring bin (dV = 2 pi R dR dz) of the
perturbation relative to the uniform state:
(p - p0), rho v_R, rho v_z, B_R, (B_z - B_z0), (rho - rho0), (E - E0).

How a cell integral follows from the stored unknowns (a bin integral is the
plain sum over its cells):

* rho - rho0, rho v_R, rho v_z, E - E0: the cell integral **is** the stored
  unknown, int U dV = 2 pi dr dz q; the background rho0 R_i (E0 R_i) is
  subtracted cell by cell before summation.  No reconstruction is involved.
* p - p0 (not a conserved variable): fourth-order cell quadrature of the
  centre point values, int f R dR dz = dr dz [w + (1/24)(second differences
  of w in R and z)], w = R_i (p_c - p0).
* B_R: by Stokes' theorem int B_R R dR dz = -int [psi(R, z_hi) - psi(R, z_lo)] dR,
  exact in z; the R-integral along the two bin edges uses the four-point
  interval rule (-1, 13, 13, -1)/24 on the nodal psi.
* B_z - B_z0: int (B_z - B_z0) R dR dz = int [dpsi(R_hi, z) - dpsi(R_lo, z)] dz
  with dpsi = psi - B_z0 R^2/2, exact in R, same interval rule in z.

**Norms.**  N_q = sum over the 1024 bins of |bin integral|.

**Flank transport.**  Time integral over [0, t_end] and area integral over
the cylinders R = 1.34 r0 and R = 1.46 r0, 0.4 <= z/r0 <= 0.6, full 2 pi, of
the flux along the normal pointing **away from the ring**: -R at 1.34 r0, +R
at 1.46 r0.  Energy flux (E + P_t) v_R - (v.B) B_R/mu0 (the full flux; the
stationary state has zero flux, so this is the perturbation flux); mass flux
rho v_R and z-momentum flux rho v_R v_z - B_R B_z/mu0 are recorded as
diagnostics.  The flanks do not coincide with faces of bin-aligned meshes
(that would need 1600 cells per r0), so the pointwise fluxes at cell centres
are interpolated to the flank with a 6 x 6 Lagrange interpolant and
integrated with a composite Gauss-Legendre rule (40 panels x 6 points) in z
and the Runge-Kutta weights in time.  On meshes whose faces do coincide with
the flanks the exact time integral of the scheme's own face fluxes is
recorded in addition; the two agree to 2.7e-5 (100 cells per r0) and 8.6e-7
(200 cells per r0).

## 5. Programs

    amhd-cylindrical-ring --output FILE [--cells-per-r0 N] [--r-min X] [--r-max X]
                          [--z-min X] [--z-max X] [--cfl C] [--steps N]
                          [--amplitude A] [--overwrite] [--progress]

Defaults: 512 cells per r0, domain [0.9, 1.9] x [0, 1] r0, CFL 0.8.  Domain
bounds are in units of r0.  Exit codes: 0 success; 1 usage or configuration
error (unknown option, misaligned mesh, existing output without
`--overwrite`), nothing written; 2 run failure (non-physical state, I/O),
nothing written; 3 output written but at least one self-check failed (the
file then carries `self_checks=FAILED: ...`).  The file is written to
`FILE.partial` and renamed.

    amhd-cylindrical-ring-compare FILE1 FILE2 [FILE3 ...] [--max-refinement X]
                                  [--max-domain X] [--summary FILE] [--overwrite]

Consecutive files are compared pairwise, the second file of a pair being the
reference.  For each pair it classifies the difference (refinement, temporal,
domain) and prints, per quantity, N_q, sum|difference|, their ratio and the
change of the norm, and the flank energies.  For consecutive ratio-2
refinement pairs it prints the observed order and Richardson error estimates
of the finer file (with the observed order and with the formal order 4).
Gates: the last refinement (or temporal) pair must differ by at most
`--max-refinement` (default 0.01) of every norm; every domain pair by at most
`--max-domain` (default 0.001); every file must carry `self_checks=OK`.
Exit codes: 0 gates pass; 1 usage; 2 unreadable or incompatible files;
3 a gate failed.

## 6. Output schema `amhd-ring-reference-1`

Plain text.  Metadata lines `# key=value`, then one tab-separated table with
a header row and one row per bin (iR outer, iz inner).  All numbers `%.17g`.

Columns: `iR iz R_lo_m R_hi_m z_lo_m z_hi_m volume_m3 int_dp_Pa_m3
int_rho_vR_kg_m_s int_rho_vz_kg_m_s int_BR_T_m3 int_dBz_T_m3 int_drho_kg
int_dE_J`.

Metadata groups (every physical and numerical parameter is recorded; units
are in the key names):

* identity: `schema`, `generator`, `problem`, `units`, `frame`, `equations`,
  `azimuthal_components`;
* physics: `r0_m`, `rho0_kg_m3`, `alfven_speed_m_s`, `sound_speed_m_s`,
  `gamma`, `mu0_H_m`, `Bz0_T`, `p0_Pa`, `E0_J_m3`, `fast_speed_m_s`,
  `amplitude`, `ring_R_m`, `ring_z_m`, `sigma_m`, `t_end_s`, `t_final_s`;
* mesh and time: `r_min_m`, `r_max_m`, `z_min_m`, `z_max_m`, `cells_per_r0`,
  `nr`, `nz`, `dr_m`, `dz_m`, `steps`, `dt_s`, `cfl_initial`,
  `max_cfl_observed`;
* scheme description: `mesh`, `unknowns`, `reconstruction`, `flux`,
  `face_quadrature`, `source_quadrature`, `induction`, `divergence_control`,
  `integrator`, `exterior`;
* comparison geometry: `window_*_m`, `bins_r`, `bins_z`, `cells_per_bin_*`,
  `flank_*`;
* results: `flank_inner_energy_J`, `flank_outer_energy_J` (positive = away
  from the ring), `flank_*_mass_kg`, `flank_*_z_momentum_kg_m_s`,
  `norm_<quantity>_<units>` for the seven quantities;
* self-checks with their limits: `max_rel_divergence`, `mass_budget_rel`,
  `z_momentum_budget_rel`, `r_momentum_budget_rel`, `energy_budget_rel`
  (limit `roundoff_tolerance` = 8 eps per step), `boundary_max_rel_perturbation`
  (limit 1e-12: the largest relative deviation from the unperturbed state in
  the outermost interior cells and boundary nodes over the whole run),
  `initial_window_dp_rel_error` (bins of p - p0 at t = 0 against the closed
  form), `z_mirror_asymmetry`, `self_checks`;
* provenance: `source_sha256` (digest of CMakeLists.txt, include, src, apps),
  `source_git_head`, `compiler`, `command`, `wall_time_s`.

The comparison summary written by `--summary` uses the schema
`amhd-ring-reference-convergence-1` (`# key=value` lines only).

## 7. Verification

Build and run (CTest 3.16 has no `--test-dir`):

    cmake -S src/models/axisymmetric_mhd/reference/cylindrical -B <build> -DCMAKE_BUILD_TYPE=Release
    cmake --build <build> --parallel 2
    cd <build> && ctest -L '^reference$' --output-on-failure      # about 4 minutes
    cd <build> && ctest -L '^reference-ladder$'                   # about 8 minutes

Flags: `-O3 -Wall -Wextra -Werror -pedantic -fno-fast-math -ffp-contract=off`,
C++17.  Debug build with sanitizers and range-checked arrays (the tests then
run in their reduced `--quick` form and report the skipped gates as NOT RUN):

    cmake -S src/models/axisymmetric_mhd/reference/cylindrical -B <build-asan> \
          -DCMAKE_BUILD_TYPE=Debug -DAMHD_CYLINDRICAL_SANITIZE=ON

Every test program prints one PASS/FAIL line per check and a summary, and
exits 0 or 1.  Measured results (g++ 9.4.0, Release):

| test | what it checks | measured |
|---|---|---|
| `operators` | every stencil exact to its stated degree, with the stated leading error coefficient; Gauss-Legendre; Bessel J0, J1; analytic fields against the PDEs by finite differences | stencils to 1e-13; Bessel 8e-16 against 300-digit series values; homologous field satisfies the nonlinear equations to 6e-11; eigenmode residual is second order in the amplitude (ratio 0.100 for amplitude/10) |
| `background` (a) | uniform state at rest with uniform B_z for 2000 steps on four meshes/states (ring mesh, R from 0.15 m, vA = 6 m/s, anisotropic cells) | largest relative change 1.9e-14, 6.6e-15, 9.6e-13, 4.5e-14 (limit 3.6e-12); B_R exactly 0; div B exactly 0 |
| `conservation` (b, c) | div B and budgets of mass, z-momentum, energy (and R-momentum with the geometric source) with non-trivial boundary receipts: ring pulse leaving a small domain, finite-amplitude Bessel mode, homologous expansion (49 % of the mass leaves) | div B = 0 exactly; budgets <= 2.5e-16 relative (limit 8 eps per step) |
| `homologous` (d) | exact nonlinear solution with a non-uniform field: temporal order on a fixed mesh; order at fixed dt/h | temporal order 4.05, 4.03; with exact frame 4.85, 4.06; error 9.9e-11 |
| `bessel_mode` (d) | fast and slow magnetosonic Bessel eigenmodes, antisymmetrised amplitudes +-1e-5, L1 error on 32/64/128 | orders: fast 3.97, 4.04 (frame), 3.94, 3.95 (built-in exterior); slow 4.20, 4.22 (frame), 3.79, 3.86 (built-in) |
| `linear_ring` (d) | the ring problem itself at small amplitude against the Hankel-Fourier solution: all seven bin norms and four flank transports | worst difference 4.6e-4 (128), 2.4e-5 (256), 1.4e-6 (512); orders 4.25, 4.15 |
| `ring` (e, f) | self-convergence 128/256/512; z-mirror symmetry; amplitude scaling 0.2/0.1/0.05; flank interpolation against face receipts; three domains; halved time step | orders 4.29 to 4.81; asymmetry 2e-12; nonlinear correction 3.1 to 4.3 % at A = 0.2, halving ratio 0.509 to 0.517; domain change 1.6e-12; time step 6.1e-6 |
| `cli_*` | exit codes and messages of both programs | - |

Each analytic comparison has a control that must fail (wrong frequency, wrong
adiabatic index, wrong sound speed, pressure mismatch at the boundary).

Recorded runs (logs next to the result files, Section 8):

* Release, label `reference`: 17 of 17 tests pass; 138 checks pass, 0 fail,
  2 not run (the array range check exists only in Debug builds; the 512
  cells per r0 comparison with the linear solution belongs to the ladder).
* Release, label `reference-ladder`: 7 of 7 tests pass (256, 512, 1024 and
  the larger domain, the refinement and domain gates, the 512 comparison
  with the linear solution).
* Debug with `-fsanitize=address,undefined` and range-checked arrays, label
  `reference` in `--quick` form: 17 of 17 tests pass; 119 checks pass, 0
  fail, 8 order gates not run (they need the fine meshes); no sanitizer
  report.

Exit code 2 of `amhd-cylindrical-ring` (run failure) is not covered by a
registered test; it was checked by hand with `--cells-per-r0 64 --steps 2`
(time step beyond the stability bound: exit 2, nothing written).

### Linear eigenmodes

Linearised ideal MHD about (rho0, p0, B0 e_z) for the displacement xi:
rho0 d2xi/dt2 = -grad(dP_t) + (B0.grad) dB/mu0, dB = curl(xi x B0),
dp = -gamma p0 div xi, drho = -rho0 div xi.  With

    xi_R = X J1(k R) cos(kappa z) T(t),   xi_z = Z J0(k R) sin(kappa z) T(t),

and (1/R) d(R J1(kR))/dR = k J0(kR), dJ0(kR)/dR = -k J1(kR):
div xi = (k X + kappa Z) J0 cos T, dB_R = B0 dxi_R/dz = -B0 kappa X J1 sin T,
dB_z = -B0 (1/R) d(R xi_R)/dR = -B0 k X J0 cos T, dpsi = -R B0 xi_R.  The two
momentum equations give, with T'' = -omega^2 T,

    omega^2 X = (a^2 k^2 + vA^2 (k^2 + kappa^2)) X + a^2 k kappa Z
    omega^2 Z = a^2 k kappa X + a^2 kappa^2 Z

(the magnetic terms cancel in the z-equation), i.e.
omega^4 - omega^2 (k^2 + kappa^2)(a^2 + vA^2) + a^2 vA^2 (k^2 + kappa^2) kappa^2 = 0:
the fast and slow magnetosonic branches.  Both magnetic pressure and tension
and the cylindrical operators enter at leading order.

### Homologous expansion (exact, nonlinear)

v = x/(t + t0) about the point (0, z_c) has Dv/Dt = 0, so it is a solution if
the force vanishes: uniform pressure and a current-free field.  Continuity
with div v = 3/(t + t0) gives rho = rho0 s^3, s = t0/(t + t0); the adiabatic
law p = p0 s^(3 gamma).  Flux freezing along x(t) = x0/s gives
psi(x, t) = psi0(s x).  With psi0 = B_z0 R^2/2 - g R^2 (z - z_c) (uniform plus
potential cusp field): psi = B_z0 s^2 R^2/2 - g s^3 R^2 (z - z_c),
B_R = g s^3 R, B_z = B_z0 s^2 - 2 g s^3 (z - z_c), which is curl free and
divergence free.  All terms of the equations are active while the solution is
polynomial in space, so the measured error is that of the time integration.

### Linear solution of the ring problem

Each Hankel-Fourier component J0(k R) cos(kappa (z - z_c)) of the initial
Gaussian overpressure excites the fast and slow eigenmode of that (k, kappa)
with zero initial velocity; the closed-form amplitudes are in
`linear_ring.hpp`.  The bin integrals and the flank transport (first-order
energy flux (E0 + P_t0) v_R, so the time integral is (E0 + P_t0) times the
displacement) are evaluated by Gauss-Legendre quadrature in k, kappa and R
(converged to 1.5e-14 against independent quadrature controls; at t = 0 the
bins reproduce the closed-form Gaussian integrals to 5e-15; mass, axial flux
and energy are conserved to 5e-14).  Linear response per unit amplitude:
flank energy 0.0495434 J (inner) and 0.0538774 J (outer), both away from the
ring.

## 8. Reference result

Production runs (g++ 9.4.0, Release, CFL 0.8, amplitude 0.2), kept in
`test_output/axisymmetric_mhd/part2-stage-a/ring-reference/`:

| file | cells per r0 | domain [r0] | steps | wall time |
|---|---|---|---|---|
| `ring_cyl_n0256_default.txt` | 256 | [0.9, 1.9] x [0, 1] | 69 | 4 s |
| `ring_cyl_n0512_default.txt` | 512 | [0.9, 1.9] x [0, 1] | 137 | 30 s |
| `ring_cyl_n1024_default.txt` (**recommended reference**) | 1024 | [0.9, 1.9] x [0, 1] | 274 | 250 s |
| `ring_cyl_n0512_large.txt` | 512 | [0.65, 2.15] x [-0.25, 1.25] | 137 | 67 s |
| `ring_cyl_n0512_small.txt` | 512 | [0.99375, 1.80625] x [0.09375, 0.90625] | 137 | 20 s |
| `ring_cyl_n1024_small.txt` | 1024 | [0.99375, 1.80625] x [0.09375, 0.90625] | 274 | 159 s |
| `ring_cyl_n0512_default_halfdt.txt` | 512 | [0.9, 1.9] x [0, 1] | 274 | 62 s |

All runs: `self_checks=OK`; div B exactly 0; budgets of mass, momenta and
energy <= 1.3e-15 (limit 8 eps per step); largest boundary perturbation
5.1e-14 (limit 1e-12).

Norms N_q of the recommended file and uncertainty, as fractions of N_q
(`sum|q_a - q_b| / N_q`):

| quantity | N_q (1024) | 256 vs 512 | 512 vs 1024 | observed order | Richardson estimate of the 1024 error (p = 4) | domain (512: default vs large) | time step halved (512) |
|---|---|---|---|---|---|---|---|
| p - p0 [Pa m^3] | 2.5651310546150899e-02 | 1.04e-05 | 4.53e-07 | 4.52 | 3.0e-08 | 5.9e-13 | 2.4e-08 |
| rho v_R [kg m/s] | 1.3927034501171944e-02 | 1.33e-05 | 6.69e-07 | 4.32 | 4.5e-08 | 8.8e-13 | 2.6e-08 |
| rho v_z [kg m/s] | 1.4950536907708513e-02 | 8.56e-06 | 3.87e-07 | 4.47 | 2.6e-08 | 9.8e-13 | 1.5e-08 |
| B_R [T m^3] | 6.8975610863298451e-06 | 2.36e-05 | 1.31e-06 | 4.17 | 8.7e-08 | 2.2e-12 | 1.7e-08 |
| B_z - B_z0 [T m^3] | 1.1471392351059771e-05 | 1.38e-05 | 7.46e-07 | 4.21 | 5.0e-08 | 1.3e-12 | 1.7e-08 |
| rho - rho0 [kg] | 1.7387914320489504e-02 | 6.63e-06 | 2.69e-07 | 4.63 | 1.8e-08 | 4.0e-13 | 1.5e-08 |
| E - E0 [J] | 4.4086449766890572e-02 | 1.02e-05 | 4.32e-07 | 4.56 | 2.9e-08 | 2.7e-13 | 2.5e-08 |

The reference numerical uncertainty to quote is the raw difference between
the two finest resolutions, at most **1.31e-06 of N_q** (requirement: below
1e-02).  The domain change is at most 2.2e-12 (512, three domains) and
1.5e-12 (1024, two domains) of N_q (requirement: below 1e-03): the
disturbance does not reach any of the boundaries, so only rounding differs.

Time-integrated energy transport through the flanks (positive = along the
normal pointing away from the ring), 1024 cells per r0:

| flank | normal | energy [J] | 512 vs 1024 | mass [kg] |
|---|---|---|---|---|
| R = 1.34 r0 | -R | +9.8858114514603686e-03 | 5.1e-09 | 2.1824359104140457e-03 |
| R = 1.46 r0 | +R | +1.0754754567889555e-02 | 1.0e-08 | 2.3756728900177410e-03 |

Both are positive: energy leaves the ring through both flanks.  The
z-momentum transport vanishes by symmetry (measured 3e-15 of N_rho_vz).
The successive differences of the flank energies are not monotonic (two error
contributions of opposite sign), so their formal order estimate is not
meaningful; the differences themselves are at the 1e-8 level.  The linear
solution gives 0.2 x 0.0495434 = 9.9087e-03 J and 0.2 x 0.0538774 =
1.07755e-02 J: the nonlinear run is 0.23 % and 0.19 % lower.

Regenerate:

    amhd-cylindrical-ring --cells-per-r0 1024 --output ring_cyl_n1024_default.txt
    amhd-cylindrical-ring --cells-per-r0 512 --output ring_cyl_n0512_default.txt
    amhd-cylindrical-ring --cells-per-r0 256 --output ring_cyl_n0256_default.txt
    amhd-cylindrical-ring --cells-per-r0 512 --r-min 0.65 --r-max 2.15 --z-min -0.25 --z-max 1.25 \
                          --output ring_cyl_n0512_large.txt
    amhd-cylindrical-ring --cells-per-r0 512 --r-min 0.99375 --r-max 1.80625 --z-min 0.09375 \
                          --z-max 0.90625 --output ring_cyl_n0512_small.txt
    amhd-cylindrical-ring --cells-per-r0 1024 --r-min 0.99375 --r-max 1.80625 --z-min 0.09375 \
                          --z-max 0.90625 --output ring_cyl_n1024_small.txt
    amhd-cylindrical-ring --cells-per-r0 512 --steps 274 --output ring_cyl_n0512_default_halfdt.txt
    amhd-cylindrical-ring-compare ring_cyl_n0256_default.txt ring_cyl_n0512_default.txt \
                                  ring_cyl_n1024_default.txt --summary summary_refinement_256_512_1024.txt
    amhd-cylindrical-ring-compare ring_cyl_n0512_small.txt ring_cyl_n0512_default.txt \
                                  ring_cyl_n0512_large.txt --summary summary_domain_n0512.txt
    amhd-cylindrical-ring-compare ring_cyl_n1024_small.txt ring_cyl_n1024_default.txt \
                                  --summary summary_domain_n1024.txt
    amhd-cylindrical-ring-compare ring_cyl_n0512_default.txt ring_cyl_n0512_default_halfdt.txt \
                                  --summary summary_timestep_n0512.txt

The test logs of the Release build, the production ladder and the sanitised
Debug build are kept next to the result files (`ctest_reference_release.log`,
`ctest_reference_ladder_release.log`, `ctest_reference_debug_asan_ubsan.log`).

## 9. Limits

* Smooth solutions only: no limiter, no shock capturing.  The ring pulse
  (amplitude 0.2, compared at 0.1 r0 / c_f) stays smooth.
* The axis R = 0 must lie outside the exterior layers; there is no axis
  treatment.
* v_phi and B_phi are not evolved.
* Time-dependent exterior data: the exterior cells are advanced with the
  analytic time derivative of the exterior state.  At the third and fourth
  Runge-Kutta stage this differs by O(dt^3) from the stage values of the
  scheme, which reduces the order in the maximum norm near the boundary
  (measured 2.80 and 2.47 at fixed dt/h on the homologous solution, against 4
  when the exact solution is imposed in a six-cell frame; in L1 the loss is a
  few tenths of an order).  The magnetic-ring problem has a **stationary**
  exterior, for which the stage values are exact, and is not affected.
* The exterior is the unperturbed state, not a non-reflecting boundary: the
  result is valid only while the disturbance has not reached the boundary.
  This is monitored (`boundary_max_rel_perturbation`, limit 1e-12) and a
  violation fails the self-check (exit code 3).
* The comparison window is left by about 1e-4 of the pulse at t_end (the
  fast front is 3.75 sigma from the window edge); this is part of the
  solution, not an error, and is contained in the bins.
* The uniform state is preserved to rounding, not bitwise: in a magnetically
  dominated state the density drifts by about 5e-16 per step.
* The total energy is conserved by the flux form while the field is advanced
  through psi; the thermal pressure is the difference E - kinetic - magnetic
  energy and inherits the fourth-order truncation error of both.
* The flank transport is an interpolated quadrature unless the mesh faces
  coincide with the flanks.
