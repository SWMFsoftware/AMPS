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
