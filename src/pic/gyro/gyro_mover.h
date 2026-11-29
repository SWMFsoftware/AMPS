//======================================================================================
// pic_gyrokinetic_movers.h
//
// 3-D guiding-center (gyrokinetic) particle movers for AMPS / PIC
//
// This header declares the public API for the gyrokinetic / guiding-center module:
//
//   * Per-species routing table: which species are advanced with guiding-center mover
//   * Per-particle reduced state storage:
//       - v_parallel (signed scalar)  : component along local magnetic field direction
//       - v_normal   (>=0 scalar)     : perpendicular speed magnitude |v_perp|
//       - v_drift    (3-vector)       : perpendicular guiding-center drift velocity
//   * 1st- and 2nd-order movers (explicit Euler and RK2-midpoint)
//   * Optional dispatcher Mover() to route by species table
//
// Notes / design assumptions:
//   - 3-D only: these movers are intended for 3-D simulations and do NOT rely on
//     _PIC_FIELD_LINE_MODE_.
//   - Non-relativistic: the implemented guiding-center model advances v_parallel using
//     non-rel equations. (If your build enables relativistic full-orbit movers,
//     this GC module remains non-rel unless you explicitly extend it.)
//   - Units: mass/charge conversion for normalized fields should match your Boris mover.
//     The conversion itself is performed in the implementation file.
//
// Integration contract:
//   - PIC::GYROKINETIC::Init() MUST be called before creating/using particles with these
//     movers because it extends the particle record layout by requesting storage offsets.
//   - At the end of each mover call the implementation commits:
//       (1) v_parallel, v_normal (stored in GC slots)
//       (2) particle 3-D velocity v = b*v_parallel (parallel-only vector)
//       (3) v_drift via SetV_drift()
//
//======================================================================================

#ifndef _PIC_GYROKINETIC_MOVERS_H_
#define _PIC_GYROKINETIC_MOVERS_H_

#include "pic.h"

namespace PIC {
namespace GYROKINETIC {
  /* Typed validity result for the field-local guiding-center closure. The
   * reduced model requires a charged species, finite state/fields, nonnegative
   * magnetic moment, and a nonzero magnetic field. Inputs use the provider's
   * established unit system (SI: E V/m, B T, gradB T/m, velocity m/s, magnetic
   * moment J/T); outputs are |B|, unit b, drift m/s, and parallel acceleration
   * m/s^2. Invalid inputs produce zero outputs and a status; they are never
   * converted into an apparently valid zero-drift particle.
   */
  enum cGuidingCenterRhsStatus {
    GUIDING_CENTER_RHS_OK = 0,
    GUIDING_CENTER_RHS_NEUTRAL_SPECIES,
    GUIDING_CENTER_RHS_ZERO_MAGNETIC_FIELD,
    GUIDING_CENTER_RHS_NONFINITE_INPUT,
    GUIDING_CENTER_RHS_NONFINITE_OUTPUT
  };

  cGuidingCenterRhsStatus EvaluateRhsFromFields(
      const double electric_field[3], const double magnetic_field[3],
      const double magnetic_gradient[9], double parallel_velocity,
      double magnetic_moment, int species, double& magnetic_field_magnitude,
      double magnetic_direction[3], double drift_velocity[3],
      double& parallel_acceleration);

  //----------------------------------------------------------------------------
  // Guiding-center movers (3-D only)
  //   - First order  : explicit Euler
  //   - Second order : RK2 midpoint
  //
  // Signature and particle-list handling are intended to match existing movers.
  //----------------------------------------------------------------------------
  int Mover_FirstOrder (long int ptr,double dtTotal,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode);
  int Mover_SecondOrder(long int ptr,double dtTotal,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode);

  //----------------------------------------------------------------------------
  // Implicit guiding-centre push for the ECSIM field solver
  // (src/pic/gyro/PHASE1_DESIGN.md section 2.5; the response is the shared kernel
  //  PIC::GYROKINETIC::Implicit::ComputeImplicitResponse in gc_implicit_response.h).
  //
  //   X^{n+1/2} -> X^{n+3/2},  v_par^n -> v_par^{n+1},  mu unchanged,
  //   fields: B^n (ECSIM PrevBOffset buffer during the push), E^{n+theta}, E^{n+1}.
  //   transport: rule R1 (PHASE1_DESIGN.md section 2.5, corrected 2026-11-28): the response is re-evaluated at the
  //   predictor X* = X + (dt/2) V'(X) with v_par^{n+1}, and X^{n+3/2} = X + dt V_t(X*); documented fallback
  //   V'(X) when X* is outside the domain.
  //
  // It is the only push that is consistent with the GC branch of the ECSIM deposit
  // (the same kernel, the same X, B memory and field-access function), so in an
  // ECSIM build with _PIC_GYROKINETIC_MODEL_MODE_ ON every marker of a species with
  // PIC::GYROKINETIC::IsGuidingCenterSpecies(spec)==true is moved by it
  // (PIC::Mover::DispatchParticleMover and the ECSIM mover loops in pic_mover.cpp).
  //
  // Contract (stops the run with exit() otherwise):
  //   * _PIC_GYROKINETIC_MODEL_MODE_ ON and the ECSIM field solver (compile time);
  //   * the species of ptr is a GC species;
  //   * dtTotal equals PIC::FieldSolver::Electromagnetic::ECSIM::dtTotal to 1e-12
  //     relative (a partial-step push is not consistent with the implicit deposit);
  //   * the kernel returns Status::Success (|B|>0, B*par>0, finite state and fields).
  // Particle-list protocol, boundary handling, deletion and return codes are those of
  // PIC::Mover::Lapenta2017 (src/pic/pic_mover_boris.cpp).
  //----------------------------------------------------------------------------
  int Mover_ECSIM_Implicit(long int ptr,double dtTotal,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode);

} // namespace GYROKINETIC
} // namespace PIC

#endif

