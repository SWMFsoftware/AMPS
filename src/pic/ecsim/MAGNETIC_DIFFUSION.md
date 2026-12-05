# Experimental magnetic EMF for the periodic full-orbit Maxwell step

The optional lagged EMF modifies the electromotive force in Faraday's law. It targets ringing around magnetic jumps. The discrete work can have either sign during a coupled implicit Maxwell step. At present, the verification card covers individual vacuum steps. The application tests for transported fronts, resolved waves and warm solar wind remain open.

## Collective startup API

Include `ecsim/magnetic_diffusion.h` in the application and configure all ranks after MPI initialization and before the first ECSIM field solve. The dimensionless vector specifies nonnegative directional speeds divided by the solver light speed. For example:

```cpp
namespace MD = PIC::FieldSolver::Electromagnetic::ECSIM::MagneticDiffusion;
MD::Configure(MD::Reconstruction::Minmod, {0.125, 0.0625, 0.03125});
```

`Off` is the default. `PiecewiseConstant` reconstructs both face values from cell means and is the linear operator control. `Minmod` reconstructs each magnetic component independently in each direction. The first implementation uses fixed speeds. The experimental path requires periodic 3-D uniform host ECSIM with the NEW 81-entry matrix, centre B, full-orbit Lapenta2017, the laboratory current, a single global time step, midpoint centring, and both forms of Gauss correction off. Internal surfaces, field filters and external couplers are outside its current support. Configure the homogeneous speed bound so every cell satisfies sum(a_d dt/h_d) ≤ 1.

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

An explicit magnetic Courant check alone cannot establish dissipation. In the card's axial control the stored fields gain 1/4 in units of 8π times the energy change per volume. This sign restricts claims about the method for moving plasmas and shocks. A constant-coefficient *midpoint* EMF has an independent exact dissipativity identity; only its small algebraic fallback control is included here.

## Running the local operator tests

Build the ordinary full-orbit screen using `input/test/fo-application-screen-norm.input`. For the SI similarity build use a fresh private tree with the field-input unit changed to `_PIC_FIELD_SOLVER_INPUT_UNIT_SI_` in that deck. The magnetic driver scales the time, fields and physical cell width to keep c dt/h fixed. See the [frozen test card](../../../test/srcGCUniformOscillation/FO_MAGNETIC_DIFFUSION.md). Run each signed-work control and each mixed, null and constant field in its own new directory. For example:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mpiexec -n 4 "$AMPS_BINARY" --fo-magnetic-diffusion gain >run.log 2>&1
/usr/bin/python3 -B "$AMPS_ROOT/test/srcGCUniformOscillation/oracle/fo_magnetic_diffusion.py" . gain 4 NORM
```

The six active fixture names are `constant`, `gain`, `loss`, `null`, `mixed` and `limited`; `off` repeats the mixed launch on native ECSIM. Supply `SI` when scoring the SI build and repeat on one and four ranks. The scorer checks every returned owner against the independently solved Fourier equations, the actual solver receipt and residual, the signed work, the field energy and the change in discrete magnetic divergence. The local analytic, omission, sign and sparse-midpoint controls run with `python3 -B -m unittest test_fo_magnetic_diffusion` from that oracle directory.
