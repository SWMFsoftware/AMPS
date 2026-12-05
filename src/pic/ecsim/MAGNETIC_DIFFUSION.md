# Experimental magnetic EMF for the periodic full-orbit Maxwell step

The optional lagged EMF modifies the electromotive force in Faraday's law. It targets ringing around magnetic jumps. The discrete work can have either sign during a coupled implicit Maxwell step. The verification card covers lagged vacuum steps and the separate constant-coefficient midpoint benchmark with vacuum and loaded cases. The paired transport test measures front overshoot and wave damping for the midpoint option. Warm solar-wind qualification remains open. [Paired transport card](../../../test/srcGCUniformOscillation/FO_FRONT_WAVE.md)

## Collective startup API

Include `ecsim/magnetic_diffusion.h` in the application and configure all ranks after MPI initialization and before the first ECSIM field solve. The dimensionless vector specifies nonnegative directional speeds divided by the solver light speed. For example:

```cpp
namespace MD = PIC::FieldSolver::Electromagnetic::ECSIM::MagneticDiffusion;
MD::Configure(MD::Reconstruction::Minmod, {0.125, 0.0625, 0.03125});
```

`Off` is the default. `PiecewiseConstant` reconstructs both face values from cell means and is the linear operator control. `Minmod` reconstructs each magnetic component independently in each direction. The first implementation uses fixed speeds. The experimental path requires periodic 3-D uniform host ECSIM with the NEW 81-entry matrix, centre B, full-orbit Lapenta2017, the laboratory current, a single global time step, midpoint centring, and both forms of Gauss correction off. Internal surfaces, field filters and external couplers are outside its current support. For the lagged reconstructions, configure the homogeneous speed bound so every cell satisfies sum(a_d dt/h_d) ≤ 1.

## Discrete field coupling and diagnostics

At a corner, average the four incident jumps in each direction and accumulate

    E_u = (1/2) sum_d (a_d/c) e_d × average(B_right − B_left).

B and the resulting electric field are in Gaussian solver units, including for an SI-storage build. For a uniform periodic mesh, common a_d h_d = ah and piecewise-constant face states give E_u = ah C†B^n/(2c). Here C is the production face-averaged Faraday curl and C† its periodic volume-weighted adjoint. Minmod first extrapolates both adjacent states halfway toward their shared face, using slopes limited against the two adjacent differences. Its response depends on the waveform.

`Prepare` publishes the owner's three magnetic components, the required reconstructed slopes and face jumps, the resulting corner EMF and its final centre increment through the field-only centre halo. It uses the centre and its lower corner as corresponding integer indices on the uniform periodic lattice. Geometry and message maps are reused until any rank's mesh-generation counter changes. Only active speed directions need face records. One frozen increment

    dB_u = −c dt C E_u

serves both equations. The native electric right-hand side samples B^n + θ dB_u only in its Ampère curl. The contribution to the eliminated electric equation is therefore −(θ c dt)² C† C E_u. The field solve retains its native matrix. The Faraday update adds exactly dB_u to the ordinary magnetic increment. Particles retain the laboratory electric field and the ordinary magnetic gather.

The source receipt gives the effective reconstruction. Each active step prints `ECSIM_MAGNETIC_EMF_V1 method ax/c ay/c az/c W_old W_change`. The terms are integrated over physical cell volumes and include 1/(4π). Their sum is the step's magnetic EMF work:

    W_old    = sum V B^n · dB_u / (4π)
    W_change = sum V (B^{n+1} − B^n) · dB_u / (8π).

An explicit magnetic Courant check alone cannot establish dissipation. In the card's axial control the stored fields gain 1/4 in units of 8π times the energy change per volume. This sign restricts claims about the method for moving plasmas and shocks. The constant-coefficient midpoint EMF has an independent dissipativity identity. The coupled operator test and paired transport test below exercise its implementation.

## Running the local operator tests

Build the ordinary full-orbit screen using `input/test/fo-application-screen-norm.input`. For the SI similarity build use a fresh private tree with the field-input unit changed to `_PIC_FIELD_SOLVER_INPUT_UNIT_SI_` in that deck. The magnetic driver scales the time, fields and physical cell width to keep c dt/h fixed. See the [frozen test card](../../../test/srcGCUniformOscillation/FO_MAGNETIC_DIFFUSION.md). Run each signed-work control and each mixed, null and constant field in its own new directory. For example:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mpiexec -n 4 "$AMPS_BINARY" --fo-magnetic-diffusion gain >run.log 2>&1
/usr/bin/python3 -B "$AMPS_ROOT/test/srcGCUniformOscillation/oracle/fo_magnetic_diffusion.py" . gain 4 NORM
```

The six active fixture names are `constant`, `gain`, `loss`, `null`, `mixed` and `limited`; `off` repeats the mixed launch on native ECSIM. Supply `SI` when scoring the SI build and repeat on one and four ranks. The scorer checks every returned owner against the independently solved Fourier equations, the actual solver receipt and residual, the signed work, the field energy and the change in discrete magnetic divergence. The local analytic, omission, sign and sparse-midpoint controls run with `python3 -B -m unittest test_fo_magnetic_diffusion` from that oracle directory.

## Exact midpoint EMF on a uniform periodic lattice

To select the constant-coefficient midpoint variant, call
`MagneticDiffusion::Configure(MagneticDiffusion::Reconstruction::MidpointConstant, fractions)`
collectively before the first solve, using the namespace and host full-orbit
prerequisites above. On a cubic grid `{0.125,0.125,0.125}` selects
κ = h/16. On a rectangular grid choose each fraction so
κ = (a_d/c) h_d/2 is the same on all three axes, with cell widths in solver
length units. A zero vector gives κ=0. The first-solve configuration receipt
identifies `midpoint-constant`. This method has no explicit diffusion
Courant restriction; accuracy still depends on the physical timestep and
on convergence of the field solve.

Let C take corner E to the centre curl, C† be its periodic volume adjoint,
L=C†C, s=c Δt/2, g=2π Δt, H=I+gM, and f=Eⁿ−g Jhat. M is the full particle
mass response deposited by ECSIM. All fields here are in Gaussian solver
units. Ampère and Faraday at the midpoint are

    H E_mid − s C† B_mid = f
    s C E_mid + (I + s κ C C†) B_mid = Bⁿ.

Left-multiplying Ampère by I+sκL gives the native electric operator H+s²L
plus sκL H. For the solver's increment E_mid−Eⁿ, the extra RHS is
sκL(f−H Eⁿ) = −sκL g(Jhat+M Eⁿ). The matrix-vector callback applies H first,
including the off-diagonal particle response, and then the two curls. Each
compact stencil publishes a triplet per shared site. This retains native
matrix storage; the midpoint path incurs additional mass products and halo
exchanges. A selected native block-Jacobi preconditioner approximates the
original rows. GMRES and its residual use the transformed operator.

After solving, recover E_u=(κ/s)(H E_mid−f) and apply −cΔt C E_u once in
Faraday. Particles gather the solved E_mid. With converged fields the
additional work equals −(cΔt κ/4π) Σ V |C† B_mid|². It vanishes on the
curl null space and has a definite sign for κ≥0. The signed old-field and
field-change terms are still recorded separately. The two original Maxwell
residuals, measured work and field storage are verified independently in
the local benchmark. Slope limiting and variable κ would require a
different derivation. [Local verification card](../../../test/srcGCUniformOscillation/FO_MAGNETIC_DIFFUSION.md)

The front/wave card also exercises the existing old-time minmod branch against a nonlinear, all-harmonic reference. The independent MC forecast and the design for selective midpoint diffusion are documented separately. [Spatial reconstructions and signed-work requirements](MAGNETIC_RECONSTRUCTION_DESIGN.md)

The production lagged methods share the signed face-jump kernel. Its C++ and runtime-file selectors enter the same validated configuration. The separate selective-midpoint experiment uses a bounded vector sensor on three successive magnetic increments and solves with the resulting coefficient inside the curl. [Runtime configuration](SETTINGS.md#runtime-reconstruction-file-and-typed-startup-api) · [Selective model and results](MAGNETIC_RECONSTRUCTION_DESIGN.md#frozen-first-selective-midpoint-trial)
