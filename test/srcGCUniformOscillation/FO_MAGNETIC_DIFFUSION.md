# Full-orbit periodic magnetic EMF operator test

This one-step, deterministic vacuum test exercises the lagged magnetic EMF
on the ordinary NEW laboratory-current ECSIM path. It measures the EMF,
the electric solve, Faraday update, and work. Coupled front, thermal-wind
and long-term dissipation trials have separate physical acceptance gates.

## Frozen local card

Use the full-orbit screen driver, uniform periodic 32 × 32 × 16 cells, one
and four MPI ranks, one thread, zero particles, θ = 1/2, and normalized
h = 2, c = 1. For the SI similarity control use storage length h = 2 m,
fields scaled to unit Gaussian B and E, and the same c Δt / h.
Freeze this card before generating linked measurements. No external data
are required. Preserve deck, executable and card hashes, stdout, every
owner's index, EMF, E and B, incremental magnetic work, and scorer results.

Launch constant, axial alternating, double-Nyquist, and 3-D mixed fields.
The 3-D initial B has components 0.5 cos(k·x), -0.75 sin(k·x),
0.25 cos(k·x + 0.3) at centres with integer wave index (3,2,1).
Initial E is zero except in the signed axial amplification control, where
B_y at centres and E_z at lower corners both equal (-1)^i. Use directional
speeds a/c=(1/8,0,0) for axial and double-Nyquist launches, and
(1/8,1/8,1/8) for the constant and isotropic mixed cases. Add a 3-D
anisotropic minmod control with speeds (1/8,1/16,1/32). Set c Δt / h=2
for both axial controls, 1/8 for the other cases. Repeat mixed data with
the native operator disabled to provide a solve-path control.

Independently build centre-to-corner and corner-to-centre curl Fourier
symbols with the half-cell phase. For the isotropic piecewise-constant
case, E_u=(a h/2c) curl_h^dagger B^n. In the minmod case, construct face
states independently on periodic arrays before solving both coupled vacuum
Maxwell midpoint equations in Fourier space. Test owner-complete fields
including MPI interfaces. In scaled field units use maximum absolute error
2e-11 per component; the coupled solve must meet a true relative residual
of 1e-12 for nonzero RHS. Verify zero EMF on a constant and the designated
double-Nyquist pattern. Compare split work against the independently
evaluated old and midpoint magnetic pairings with absolute tolerance 2e-11
in 8π work units per unit volume. In the axial fixture with E_z=B_y,
8π W_old/V=-1, 8π W_change/V=5/4 and 8π W_total/V=1/4. With E_z=0
the total is -3/20. A passing diagnostic must report the positive gain.
Reversing the jump or omitting the electric RHS in the independent negative
controls must exceed the field tolerance on a nonzero mode. A mismatch
with a complete active run is FAIL, malformed/failed runs are ERROR, and
unexecuted configurations are SKIPPED. Preserve each failed attempt.

## Exact midpoint, constant-coefficient local card

Use the same periodic full-orbit host NORM deck, mesh, h=2 and theta=1/2.
Use one and four ranks. Select the ordinary laboratory current. The signed
gain and mixed vacuum launches above also run with E_u=kappa C†B_theta,
kappa/h=1/16 in every direction. Repeat the mixed launch with kappa=0
and with the native option off. Repeat the gain launch with the old-time
EMF to reproduce the +1/4 control. Add a constant magnetic field and the
two-direction null mode with the midpoint operator. Test a second consecutive
step of the mixed launch to exercise increment reuse and the electric history.

The loaded case uses one stationary electron and ion per cell at the centre,
unit represented weight each, q=(-1,+1), m=(1,25), uniform B_z=1 and
E=(1,1/2,-1/4) cos(2π(3i/32+2j/32+k/16)) at the corners. Use c dt/h=1/2.
The uniform guide field makes the actual deposited response translation
invariant. Derive H from the species midpoint rotation, density 1/h³ and
the CIC gather/scatter symbol Π cos²(k_d h/2). No current is imposed.
Independently solve the original 6-by-6 complex Fourier block per excited
mode, including its longitudinal component. For the loaded negative control,
reverse the order of H and I+s kappa C†C in the electric operator.

For every owner compare the midpoint EMF, midpoint E and integer E/B to
the block solution within 2e-11 absolute in Gaussian NORM units. Check both
original equation residuals to the same maximum-component bound, the actual
relative increment-solve residual at 1e-12 for nonzero RHS, and the change
of discrete magnetic divergence within 2e-11 in cell units. Measure the
two signed work terms and their sum independently from returned fields.
In units 8π/V require agreement with -2c dt kappa mean(|C†B_theta|²)
within 2e-11; resolve strictly negative work in the gain, mixed and loaded
nonzero-diffusion controls. For vacuum also close actual field-energy
change against the work. Zero coefficient must reproduce the native mixed
fields within 2e-11 on each layout. The loaded reversed-order control must
miss the electric field bound, and archives must retain all attempts. Use
the parent card's ERROR/FAIL/SKIPPED meanings. These are one-step/full-orbit
field-operator tests (two steps for the history control), using manufactured
inputs and no external observations. Record deck, source and binary hashes,
rank layout, transient field records and independent results.
