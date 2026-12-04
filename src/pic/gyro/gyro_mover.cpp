//====================================================================================
//  PIC::GYROKINETIC guiding-center (GC) particle movers — 3-D, non-relativistic
//====================================================================================
//
// OVERVIEW
// --------
// This file provides a clean, self-contained implementation of guiding-center
// particle advance for strongly magnetized species (e.g., electrons in ECSIM),
// where the fast gyromotion is not resolved. The particle state is represented by
//  - position: x(t) in 3-D
//  - parallel velocity: v_parallel(t) = v · b
//  - perpendicular speed magnitude: v_normal(t) = |v_perp|
//
// with magnetic moment µ assumed invariant:
//
//   µ = (m * v_perp^2) / (2 |B|)          (non-relativistic)
//
// The gyro-phase is not represented and not needed. The mover advances x and v_parallel;
// v_normal is reconstructed from µ and |B| at the evaluation point.
//
//
// GOVERNING EQUATIONS (NON-REL GC MODEL)
// -------------------------------------
// Let b = B/|B| be the unit vector along the magnetic field.
// Let v_parallel be the signed velocity component along b.
// Let v_drift be the perpendicular drift velocity of the guiding center.
//
// Guiding-center velocity decomposition:
//   dx/dt = v_gc = v_drift + b * v_parallel
//
// Drift velocity modeled as sum of:
//   (1) E×B drift:
//       v_E = (E × B) / |B|^2
//
//   (2) grad-B drift:
//       v_∇B = (µ / q) * (B × ∇|B|) / |B|^2
//
//   (3) curvature drift (non-rel form consistent with legacy AMPS algebra):
//       v_curv = (m v_parallel^2 / q) * ( B × ( (B · ∇) B ) ) / |B|^4
//
// Parallel acceleration (Lorentz + mirror force):
//   dv_parallel/dt = (q/m) * E_parallel  -  (µ/m) * (b · ∇|B|)
//
// where E_parallel = E · b.
//
//
// NUMERICS (TIME INTEGRATION)
// ---------------------------
// Two explicit integrators are provided:
//
// 1) First-order (Euler / Forward Euler)
//    ----------------------------------
//    Evaluate RHS at time level n and update:
//      x^{n+1}      = x^n      + dt * ( v_drift^n + b^n * vpar^n )
//      vpar^{n+1}   = vpar^n   + dt * ( dvpar_dt^n )
//
//    This is first-order accurate in time. It is cheap but more dissipative and
//    sensitive to dt. Use when you want robust baseline behavior or very small dt.
//
// 2) Second-order (RK2 midpoint / explicit midpoint)
//    -----------------------------------------------
//    Stage A (at n):
//      kx0   = v_drift(x^n,vpar^n) + b(x^n)*vpar^n
//      kv0   = dvpar_dt(x^n,vpar^n)
//
//    Predict midpoint:
//      x^{n+1/2}    = x^n    + (dt/2) * kx0
//      vpar^{n+1/2} = vpar^n + (dt/2) * kv0
//
//    Stage B (at n+1/2):
//      kxH   = v_drift(xH,vparH) + b(xH)*vparH
//      kvH   = dvpar_dt(xH,vparH)
//
//    Full update:
//      x^{n+1}      = x^n      + dt * kxH
//      vpar^{n+1}   = vpar^n   + dt * kvH
//
//    This is second-order accurate in time for smooth fields and sufficiently small dt.
//
//
// IMPLEMENTATION DETAILS / CONTRACTS
// ---------------------------------
// A) 3-D ONLY, NO FIELD-LINE MODE
//    This mover is strictly 3-D. We do not rely on _PIC_FIELD_LINE_MODE_. We treat
//    particle velocity as a true 3-vector in the standard particle buffer layout.
//
// B) REDUCED STATE STORAGE AND COMMIT REQUIREMENTS
//    The project intent requires we store v_parallel and v_normal as dedicated fields
//    in the particle buffer (via PIC::GYROKINETIC offsets and getters/setters).
//
//    At the end of the mover call we MUST:
//      - commit v_parallel  (SetVParallel)
//      - commit v_normal    (SetVNormal)      [reconstructed from µ and |B|]
//      - compute and commit full 3D velocity vector v = b*v_parallel
//      - compute and commit drift velocity (SetV_drift)
//
// C) FIELD ACCESS
//    This code supports two field sources:
//
//    1) ECSIM field solver:
//         PIC::FieldSolver::Electromagnetic::ECSIM::GetElectricField(E,x,node)
//         PIC::FieldSolver::Electromagnetic::ECSIM::GetMagneticField(B,x,node)
//         PIC::FieldSolver::Electromagnetic::ECSIM::GetMagneticFieldGradient(gradB,x,node)
//
//    2) Coupler (CPLR) background fields:
//         PIC::CPLR::InitInterpolationStencil(x,node)
//         PIC::CPLR::GetBackgroundElectricField(E)
//         PIC::CPLR::GetBackgroundMagneticField(B)
//         PIC::CPLR::GetBackgroundMagneticFieldGradient(gradB,NAN)
//
//    The gradient tensor layout is assumed to be:
//         gradB[3*i + j] = ∂B_i / ∂x_j      (i component, j coordinate)
//
//    This is consistent with the algebra used in legacy code in this codebase.
//
// D) OUT-OF-DOMAIN / INVALID FIELD HANDLING
//    If node==NULL or |B|<=0 or non-finite results occur, we set the RHS terms to zero.
//    For the actual mover, if the new position cannot be located inside the mesh,
//    we delete the particle and return _PARTICLE_LEFT_THE_DOMAIN_ (same style as other movers).
//
// E) UNITS / NORMALIZATION
//    Species tables are stored in SI. If your solver uses normalized field units
//    (_PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_),
//    we convert q and m to normalized units using picunits::si2no_q/m exactly like
//    the Boris mover does.
//
// F) INTERNAL BOUNDARY / TRAJECTORY TRACKER
//    The code mirrors the standard internal-boundary check and particle tracker
//    recording logic used by other movers.
//
// G) PARTICLE MOVING LIST PLACEMENT
//    At the end of a successful move, the particle is inserted into the block’s
//    temp moving list using the same logic as the reference mover:
//
//      FindCellIndex -> tempParticleMovingListTable insertion with compilation-mode branches.
//
//====================================================================================


#include "../pic.h"

// Shared implicit GC response (PHASE1_DESIGN.md sections 2.2-2.3), used by Mover_ECSIM_Implicit below and by
// the GC branch of the ECSIM deposit.  Dependency-light header (no AMPS headers).
#include "gc_implicit_response.h"
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
#include "../ecsim/boundary_diagnostics.h"
#include "../ecsim/gc_inlet.h"
#include "../ecsim/gc_surface_loss.h"
#endif

//----------------------------------------------------------------------------------
// Polarization-drift switch of the implicit GC response (PHASE1_DESIGN.md section 2.2, proposal D8).
// Declared in gc_implicit_response.h and defined once here (interface contract, PHASE1_DESIGN.md section 6).
// The ECSIM deposit (ECSIM::ProcessCell, end of step n-1) and the GC push (Mover_ECSIM_Implicit, step n)
// both read this one variable, so the current assumed by the field solve and the current produced by the push
// use the same response.  Default ON.  An application may change it only before the first deposit or between
// complete time steps: a change between the deposit of step n-1 and the push of step n breaks the identity
// J_solve = J_push (PHASE1_DESIGN.md section 4) for that step.
//----------------------------------------------------------------------------------
bool PIC::GYROKINETIC::Implicit::PolarizationEnabled=true;

namespace PIC {
namespace GYROKINETIC {

namespace Dbdt {
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
TransportObserver ObserveTransport=nullptr;

namespace {
// The particle buffer zeroes new records and exchanges and checkpoints
// the entire record. Use explicit offsets so padding is never serialized
// as part of a C++ object or read from an unaligned packet.
constexpr std::size_t DirectionOffset=0;
constexpr std::size_t VelocityOffset=3*sizeof(double);
constexpr std::size_t FlagsOffset=6*sizeof(double);
constexpr std::size_t StateBytes=FlagsOffset+1;
constexpr unsigned char VelocityCommitted=1,DirectionPrepared=2;
long int Offset=-1;
double PreviousDt=0.0;
bool ParticleOnlyRestart=false;

[[noreturn]] void Invalid(const char* message) {
  exit(__LINE__,__FILE__,message);
  std::abort();
}

void RequireStorage(const ParticleBuffer::byte* particle) {
  if (!particle || Offset<0)
    Invalid("Error: ECSIM GC DBDT UnregisteredParticleStorage");
}

void RequireFieldHistorySource() {
  if (ParticleOnlyRestart)
    Invalid("Error: ECSIM GC DBDT ParticleOnlyRestartMissingPrescribedHistory");
}

void SetMagneticHistoryInterval(double previousDt) {
  if (!std::isfinite(previousDt) || !(previousDt>0.0))
    Invalid("Error: ECSIM GC DBDT InvalidPreviousTimeStep");
  PreviousDt=previousDt;
}
}

void RegisterParticleData() {
  ParticleBuffer::RequestDataStorage(Offset,StateBytes,alignof(double));
}

std::uint64_t ParticleLayoutTag() {
  if (Offset<0) Invalid("Error: ECSIM GC DBDT UnregisteredParticleStorage");
  return PersistentFormat::LayoutIdentity({0x4743444244540001ULL,
      static_cast<std::uint64_t>(Offset),StateBytes,DirectionOffset,VelocityOffset,
      FlagsOffset,VelocityCommitted,DirectionPrepared,sizeof(double)});
}

void DeclareMagneticHistory(double previousDt) {
  RequireFieldHistorySource();
  SetMagneticHistoryInterval(previousDt);
}

void InvalidateMagneticHistory() {
  // Generic field initialization cannot certify the provenance of the
  // two levels used by a resumed particle population.
  PreviousDt=0.0;
}

void MarkParticleOnlyRestart() {
  InvalidateMagneticHistory();
  ParticleOnlyRestart=true;
}

void RestorePrescribedMagneticHistory(double previousDt) {
  if (!ParticleOnlyRestart)
    Invalid("Error: ECSIM GC DBDT PrescribedRestoreRequiresParticleRestart");
  // This entry point trusts the prescribed-field provider to verify time
  // labels and install both levels independently of the particle file.
  SetMagneticHistoryInterval(previousDt);
  ParticleOnlyRestart=false;
}

double CheckMagneticHistory(double dt) {
  RequireFieldHistorySource();
  if (!(PreviousDt>0.0)) Invalid("Error: ECSIM GC DBDT MissingMagneticHistory");
  // The discrete work and lag have the fixed step qualified by G-2b.
  // Never divide an old magnetic increment by a different time interval.
  if (!std::isfinite(dt) || !(dt>0.0) || std::fabs(dt-PreviousDt)>1.0e-12*std::fabs(dt))
    Invalid("Error: ECSIM GC DBDT MismatchedMagneticHistoryTimeStep");
  return PreviousDt;
}

void CommitGCVelocity(ParticleBuffer::byte* particle,const double velocity[3]) {
  RequireStorage(particle);
  if (!velocity || !Implicit::finite3(velocity))
    Invalid("Error: ECSIM GC DBDT NonFiniteCommittedVelocity");
  std::memcpy(particle+Offset+VelocityOffset,velocity,3*sizeof(double));
  // A new transport state must be prepared by the next deposit. A
  // restarted record retains the two validity bits as written.
  particle[Offset+FlagsOffset]=VelocityCommitted;
}

void ReadCommittedGCVelocity(const ParticleBuffer::byte* particle,double velocity[3]) {
  RequireStorage(particle);
  if (!(particle[Offset+FlagsOffset]&VelocityCommitted))
    Invalid("Error: ECSIM GC DBDT MissingCommittedVelocity");
  std::memcpy(velocity,particle+Offset+VelocityOffset,3*sizeof(double));
  if (!Implicit::finite3(velocity)) Invalid("Error: ECSIM GC DBDT NonFiniteCommittedVelocity");
}

void PrepareDirectionRate(ParticleBuffer::byte* particle,const double rate[3]) {
  RequireStorage(particle);
  if (!(particle[Offset+FlagsOffset]&VelocityCommitted))
    Invalid("Error: ECSIM GC DBDT MissingCommittedVelocity");
  if (!rate || !Implicit::finite3(rate)) Invalid("Error: ECSIM GC DBDT NonFiniteDirectionRate");
  std::memcpy(particle+Offset+DirectionOffset,rate,3*sizeof(double));
  particle[Offset+FlagsOffset]=VelocityCommitted|DirectionPrepared;
}

void ReadPreparedDirectionRate(const ParticleBuffer::byte* particle,double rate[3]) {
  RequireStorage(particle);
  if (particle[Offset+FlagsOffset]!=(VelocityCommitted|DirectionPrepared))
    Invalid("Error: ECSIM GC DBDT MissingPreparedDirectionRate");
  std::memcpy(rate,particle+Offset+DirectionOffset,3*sizeof(double));
  if (!Implicit::finite3(rate)) Invalid("Error: ECSIM GC DBDT NonFiniteDirectionRate");
}
#else
void RegisterParticleData() {}
std::uint64_t ParticleLayoutTag() {return 0;}
void DeclareMagneticHistory(double) {}
void InvalidateMagneticHistory() {}
void MarkParticleOnlyRestart() {}
void RestorePrescribedMagneticHistory(double) {}
double CheckMagneticHistory(double dt) {return dt;}
void CommitGCVelocity(ParticleBuffer::byte*,const double[3]) {}
#endif
}

  //----------------------------------------------------------------------------------
  // Helper: get species mass/charge in the same unit system as fields
  //----------------------------------------------------------------------------------
  inline void GetSpeciesMassCharge(double &m,double &q,int spec) {
    // The AMPS species property tables are SI by default.
    // When the field solver input is normalized, convert m and q consistently.
    const auto units=PIC::FieldSolver::Electromagnetic::ECSIM::Units::ParticleChargeMass(spec);
    q=units.qCode;
    m=units.mCode;
  }

  //----------------------------------------------------------------------------------
  // Helper: get E, B, and gradB at position x inside node
  //----------------------------------------------------------------------------------
  inline bool GetEBandGradB(double E[3],double B[3],double gradB[9],
                           const double *x,
                           cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* node) {
    // If node is null, the point is outside domain.
    if (node==NULL) return false;

    // ECSIM path: fields come from field solver directly.
    if (_PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_) {
      PIC::FieldSolver::Electromagnetic::ECSIM::GetElectricField(E,(double*)x,node);
      PIC::FieldSolver::Electromagnetic::ECSIM::GetMagneticField(B,(double*)x,node);
      PIC::FieldSolver::Electromagnetic::ECSIM::GetMagneticFieldGradient(gradB,(double*)x,node);
      return true;
    }

    // Coupler path: use background interpolation stencil (must be initialized here).
    if (_PIC_COUPLER_MODE_==_PIC_COUPLER_MODE__OFF_) {
      // This mover expects either ECSIM or CPLR fields. If neither is available, abort.
      exit(__LINE__,__FILE__,"PIC::GYROKINETIC::GetEBandGradB(): neither ECSIM nor CPLR is available");
    }

    PIC::CPLR::InitInterpolationStencil((double*)x,node);
    PIC::CPLR::GetBackgroundElectricField(E);
    PIC::CPLR::GetBackgroundMagneticField(B);

    // No explicit time input in this module; pass NAN (DATAFILE interprets as "current").
    PIC::CPLR::GetBackgroundMagneticFieldGradient(gradB,NAN);

    return true;
  }

  //----------------------------------------------------------------------------------
  // Helper: compute |B| and unit vector b = B/|B|
  //----------------------------------------------------------------------------------
  inline bool GetAbsBAndUnitB(const double B[3],double &absB,double b[3]) {
    const double absB2 = B[0]*B[0] + B[1]*B[1] + B[2]*B[2];
    if (absB2<=0.0) {
      absB=0.0;
      b[0]=0.0; b[1]=0.0; b[2]=0.0;
      return false;
    }

    absB = sqrt(absB2);
    const double inv = 1.0/absB;
    b[0]=B[0]*inv; b[1]=B[1]*inv; b[2]=B[2]*inv;
    return true;
  }

  //----------------------------------------------------------------------------------
  // Helper: compute grad(|B|) from gradB and B
  //   gradB[3*i + j] = dB_i/dx_j
  //   grad|B|_j = (B · dB/dx_j) / |B|
  //----------------------------------------------------------------------------------
  inline void GetGradAbsB(double gradAbsB[3],const double B[3],const double gradB[9],double absB) {
    if (absB<=0.0) {
      gradAbsB[0]=0.0; gradAbsB[1]=0.0; gradAbsB[2]=0.0;
      return;
    }

    const double invAbsB = 1.0/absB;
    for (int j=0;j<3;j++) {
      // gradAbsB[j] = (B0 dB0/dxj + B1 dB1/dxj + B2 dB2/dxj) / |B|
      gradAbsB[j] =
        (B[0]*gradB[0*3+j] + B[1]*gradB[1*3+j] + B[2]*gradB[2*3+j]) * invAbsB;
    }
  }

  cGuidingCenterRhsStatus EvaluateRhsFromFields(
      const double E[3],const double B[3],const double gradB[9],double vpar,
      double mu,int spec,double &absB,double b[3],double vdrift[3],
      double &dvpar_dt) {
    /* First-order guiding-centre closure in the simulation/inertial frame.
     * For SI applications E [V/m], B [T], gradB[3*i+j]=dB_i/dx_j [T/m],
     * vpar [m/s], and mu=m*v_perp^2/(2|B|) [J/T]. The returned terms are
     *
     *   dvpar/dt = (q/m) E.b - (mu/m) b.grad|B|,
     *   v_d = E x B/|B|^2
     *       + (mu/q) B x grad|B|/|B|^2
     *       + (m*vpar^2/q) B x ((B.grad)B)/|B|^4.
     *
     * This local closure assumes a charged particle, |B|>0, slowly varying
     * fields, and nonnegative adiabatic invariant mu. It does not itself test
     * gyro-radius/gradient scale separation; the owning mover/provider must
     * establish that model-domain condition. Invalid numerical domains return
     * a typed status and exact zero outputs, never a plausible valid drift. */
    absB=0.0;
    b[0]=b[1]=b[2]=0.0;
    vdrift[0]=vdrift[1]=vdrift[2]=0.0;
    dvpar_dt=0.0;

    if (!isfinite(vpar) || !isfinite(mu) || mu<0.0) {
      return GUIDING_CENTER_RHS_NONFINITE_INPUT;
    }
    for (int i=0;i<3;i++) {
      if (!isfinite(E[i]) || !isfinite(B[i]))
        return GUIDING_CENTER_RHS_NONFINITE_INPUT;
    }
    for (int i=0;i<9;i++) if (!isfinite(gradB[i]))
      return GUIDING_CENTER_RHS_NONFINITE_INPUT;

    double m,q;
    GetSpeciesMassCharge(m,q,spec);
    if (q==0.0) return GUIDING_CENTER_RHS_NEUTRAL_SPECIES;
    if (GetAbsBAndUnitB(B,absB,b)==false)
      return GUIDING_CENTER_RHS_ZERO_MAGNETIC_FIELD;

    const double absB2=absB*absB;
    const double invAbsB2=1.0/absB2;
    double gradAbsB[3];
    GetGradAbsB(gradAbsB,B,gradB,absB);
    const double Epar=E[0]*b[0]+E[1]*b[1]+E[2]*b[2];
    const double bDotGradAbsB=b[0]*gradAbsB[0]+b[1]*gradAbsB[1]+
        b[2]*gradAbsB[2];
    dvpar_dt=(q/m)*Epar-(mu/m)*bDotGradAbsB;

    // Vector3D::CrossProduct predates const-correct field APIs.  Form the
    // three products explicitly here so the public diagnostic closure can
    // accept immutable prescribed fields without casting away constness.
    double ExB[3]={E[1]*B[2]-E[2]*B[1],
        E[2]*B[0]-E[0]*B[2],E[0]*B[1]-E[1]*B[0]};
    for (int i=0;i<3;i++) vdrift[i]=ExB[i]*invAbsB2;

    if (mu!=0.0) {
      double BxGradAbsB[3]={B[1]*gradAbsB[2]-B[2]*gradAbsB[1],
          B[2]*gradAbsB[0]-B[0]*gradAbsB[2],
          B[0]*gradAbsB[1]-B[1]*gradAbsB[0]};
      const double coefficient=(mu/q)*invAbsB2;
      for (int i=0;i<3;i++) vdrift[i]+=coefficient*BxGradAbsB[i];
    }

    if (vpar!=0.0) {
      // gradB[3*i+j]=dB_i/dx_j. Thus BB=(B.grad)B is formed
      // component-by-component before the curvature cross product.
      double BB[3];
      for (int i=0;i<3;i++)
        BB[i]=B[0]*gradB[3*i]+B[1]*gradB[3*i+1]+B[2]*gradB[3*i+2];
      double BxBB[3]={B[1]*BB[2]-B[2]*BB[1],
          B[2]*BB[0]-B[0]*BB[2],B[0]*BB[1]-B[1]*BB[0]};
      const double coefficient=(m*vpar*vpar/q)/(absB2*absB2);
      for (int i=0;i<3;i++) vdrift[i]+=coefficient*BxBB[i];
    }

    if (!isfinite(dvpar_dt) || !isfinite(vdrift[0]) ||
        !isfinite(vdrift[1]) || !isfinite(vdrift[2])) {
      absB=0.0;
      b[0]=b[1]=b[2]=0.0;
      vdrift[0]=vdrift[1]=vdrift[2]=0.0;
      dvpar_dt=0.0;
      return GUIDING_CENTER_RHS_NONFINITE_OUTPUT;
    }
    return GUIDING_CENTER_RHS_OK;
  }

  //----------------------------------------------------------------------------------
  // Helper: evaluate RHS terms for guiding-center ODE system
  //
  // Inputs:
  //   x, node         : evaluation location (must be inside domain)
  //   vpar, mu, spec  : GC state parameters
  //
  // Outputs:
  //   absB, b         : |B| and unit vector b
  //   vdrift          : perpendicular drift velocity (E×B + grad-B + curvature)
  //   dvpar_dt        : parallel acceleration (q/m E_parallel - mu/m b·grad|B|)
  //
  // Safety:
  //   If evaluation fails or yields invalid values, outputs are set to zero.
  //----------------------------------------------------------------------------------
  inline void EvalRHS(const double *x,
                      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* node,
                      double vpar,double mu,int spec,
                      double &absB,double b[3],
                      double vdrift[3],double &dvpar_dt) {
    // Initialize outputs defensively.
    absB=0.0;
    b[0]=0.0; b[1]=0.0; b[2]=0.0;
    vdrift[0]=0.0; vdrift[1]=0.0; vdrift[2]=0.0;
    dvpar_dt=0.0;

    double E[3],B[3],gradB[9];

    // If we cannot evaluate fields here, keep RHS as zeros.
    if (GetEBandGradB(E,B,gradB,x,node)==false) return;

    // The field-local closure is also the public analytical test seam. Its
    // typed status prevents zero-B, neutral, or non-finite states from being
    // mistaken for a physically valid zero drift. Existing mover behavior is
    // conservative: an invalid RHS remains zero and the caller decides the
    // particle-level terminal action.
    EvaluateRhsFromFields(E,B,gradB,vpar,mu,spec,absB,b,vdrift,dvpar_dt);
  }

  //----------------------------------------------------------------------------------
  // Helper: commit reduced state and required outputs after a successful move
  //----------------------------------------------------------------------------------
  inline void CommitReducedStateAndVelocity(long int ptr,
                                            PIC::ParticleBuffer::byte *ParticleData,
                                            int spec,
                                            const double *x,
                                            cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* node,
                                            double vpar,
                                            double mu,
                                            const double vdrift_to_store[3]) {
    namespace PB = PIC::ParticleBuffer;
    // Evaluate B at final position to reconstruct v_perp from µ and to construct v=b*vpar.
    double absB=0.0,b[3]={0.0,0.0,0.0};
    double vdrift_dummy[3]={0.0,0.0,0.0};
    double dvpar_dt_dummy=0.0;

    EvalRHS(x,node,vpar,mu,spec,absB,b,vdrift_dummy,dvpar_dt_dummy);

    // Species mass for v_perp reconstruction
    double m,q;
    GetSpeciesMassCharge(m,q,spec);

    // v_perp = sqrt( 2 µ |B| / m )
    double vperp = 0.0;
    if (absB>0.0 && mu>0.0) {
      const double v2 = 2.0*mu*absB/m;
      vperp = (v2>0.0) ? sqrt(v2) : 0.0;
    }

    // Commit reduced state
    PB::SetVParallel(vpar,ParticleData);
    PB::SetVNormal(vperp,ParticleData);

    // Commit full 3D velocity vector v = b*v_parallel (requested)
    // Note: this is the *parallel* velocity vector, not including drifts.
    // If you want total GC velocity, add vdrift separately in diagnostics.
    double v[3];
    PB::GetV(v,ParticleData);
    v[0]=b[0]*vpar+vdrift_to_store[0];
    v[1]=b[1]*vpar+vdrift_to_store[1];
    v[2]=b[2]*vpar+vdrift_to_store[2];
    PB::SetV(v,ParticleData);

    // Commit drift velocity (requested)
    SetV_drift((double*)vdrift_to_store,ParticleData);
  }

  //==================================================================================
  // Mover_FirstOrder: Explicit Euler, 1st order accurate
  //==================================================================================
  int Mover_FirstOrder(long int ptr,double dtTotal,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode) {
  namespace PB = PIC::ParticleBuffer;
    //--------------------------------------------------------------------------
    // 1) Load particle state and ensure GC reduced-state fields are initialized
    //--------------------------------------------------------------------------
    PIC::ParticleBuffer::byte *ParticleData = PIC::ParticleBuffer::GetParticleDataPointer(ptr);
    double *x = PIC::ParticleBuffer::GetX(ParticleData);
    int spec  = PIC::ParticleBuffer::GetI(ParticleData);

    // µ is invariant in this model
    const double mu   = PB::GetMagneticMoment(ptr);

    // Current v_parallel (stored in gyrokinetic slots)
    double vpar = PB::GetVParallel(ParticleData);

    //--------------------------------------------------------------------------
    // 2) Evaluate RHS at (x^n, vpar^n)
    //--------------------------------------------------------------------------
    double absB=0.0,b[3]={0.0,0.0,0.0};
    double vdrift[3]={0.0,0.0,0.0};
    double dvpar_dt=0.0;

    EvalRHS(x,startNode,vpar,mu,spec,absB,b,vdrift,dvpar_dt);

    //--------------------------------------------------------------------------
    // 3) Euler update
    //--------------------------------------------------------------------------
    // Position update:
    //   x^{n+1} = x^n + dt * (vdrift^n + b^n*vpar^n)
    const double xStepStart[3]={x[0],x[1],x[2]};  //start of the step, for the sphere-contact test (finding F26)

    x[0] += dtTotal*(vdrift[0] + b[0]*vpar);
    x[1] += dtTotal*(vdrift[1] + b[1]*vpar);
    x[2] += dtTotal*(vdrift[2] + b[2]*vpar);

    // Parallel velocity update:
    //   vpar^{n+1} = vpar^n + dt * dvpar_dt^n
    vpar += dtTotal*dvpar_dt;

    //--------------------------------------------------------------------------
    // 4) Check domain and locate new node
    //--------------------------------------------------------------------------
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* newNode = PIC::Mesh::Search::FindBlock(x);
    if (newNode==NULL) {
      // Particle left computational domain: delete and return standard code
      PIC::ParticleBuffer::DeleteParticle(ptr);
      return _PARTICLE_LEFT_THE_DOMAIN_;
    }

    //--------------------------------------------------------------------------
    // 5) Re-evaluate drift at final position and commit required fields
    //--------------------------------------------------------------------------
    // We store drift velocity evaluated at the final point (x^{n+1}, vpar^{n+1}).
    double absB1=0.0,b1[3]={0.0,0.0,0.0};
    double vdrift1[3]={0.0,0.0,0.0};
    double dvpar_dt_dummy=0.0;

    EvalRHS(x,newNode,vpar,mu,spec,absB1,b1,vdrift1,dvpar_dt_dummy);

    // Commit:
    //   - v_parallel
    //   - v_normal reconstructed from µ and |B|
    //   - velocity vector v=b*vpar
    //   - drift velocity storage SetV_drift(vdrift1)
    CommitReducedStateAndVelocity(ptr,ParticleData,spec,x,newNode,vpar,mu,vdrift1);

    //--------------------------------------------------------------------------
    // 6) Internal boundary handling (mirrors other movers)
    //--------------------------------------------------------------------------
    #if defined(_TARGET_) 
    if  ((_TARGET_ID_(_TARGET_) != _TARGET_NONE__ID_) && (_INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_)) {
      // first contact of the step xStepStart -> x with the target sphere (finding F26, Phase 1c: only the end point
      // was tested before, so a chord through the sphere was missed); the contact point itself is not used here
      static const double TargetSphereCenter[3]={0.0,0.0,0.0};
      double xContact[3]={x[0],x[1],x[2]};
      if (PIC::Mover::SphereContactPoint(xStepStart,xContact,TargetSphereCenter,_RADIUS_(_TARGET_))==true) {
        // The reference movers often return _PARTICLE_DELETED_ON_THE_FACE_ logic here.
        // If your boundary handler differs, adjust accordingly.
        PIC::ParticleBuffer::DeleteParticle(ptr);
        return _PARTICLE_LEFT_THE_DOMAIN_;
      }
      else {
        newNode=PIC::Mesh::mesh->findTreeNode(x,startNode);
      }
    }
    else {
      newNode=PIC::Mesh::mesh->findTreeNode(x,startNode);
    }
    #else 
    newNode=PIC::Mesh::mesh->findTreeNode(x,startNode);
    #endif
    
    startNode=newNode;

    //--------------------------------------------------------------------------
    // 7) Trajectory tracker (if enabled)
    //--------------------------------------------------------------------------
    if (_PIC_PARTICLE_TRACKER_MODE_ == _PIC_MODE_ON_) {
      double v[3];
      PIC::ParticleBuffer::GetV(v,ParticleData);
      PIC::ParticleTracker::RecordTrajectoryPoint(x,v,spec,ParticleData,(void*)startNode);

      if (_PIC_PARTICLE_TRACKER__TRACKING_CONDITION_MODE__DYNAMICS_ == _PIC_MODE_ON_) {
        PIC::ParticleTracker::ApplyTrajectoryTrackingCondition(x,v,spec,ParticleData,(void*)startNode);
      }
    }

    //--------------------------------------------------------------------------
    // 8) Insert particle into temp moving list (same as reference movers)
    //--------------------------------------------------------------------------
    int i,j,k;
    PIC::Mesh::cDataBlockAMR *block;

    if (PIC::Mesh::mesh->FindCellIndex(x,i,j,k,newNode,false)==-1) {
      exit(__LINE__,__FILE__,"PIC::GYROKINETIC::Mover_FirstOrder(): cannot find cell index for moved particle");
    }

    if ((block=newNode->block)==NULL) {
      exit(__LINE__,__FILE__,"PIC::GYROKINETIC::Mover_FirstOrder(): destination block is empty; dt may be too large");
    }

#if _PIC_MOVER__MPI_MULTITHREAD_ == _PIC_MODE_ON_
    PIC::ParticleBuffer::SetPrev(-1,ParticleData);

    long int tempFirstCellParticle = atomic_exchange(
      block->tempParticleMovingListTable + i + _BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k),
      ptr
    );

    PIC::ParticleBuffer::SetNext(tempFirstCellParticle,ParticleData);
    if (tempFirstCellParticle!=-1) PIC::ParticleBuffer::SetPrev(ptr,tempFirstCellParticle);

#elif _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_
    long int tempFirstCellParticle,*tempFirstCellParticlePtr;

    tempFirstCellParticlePtr = block->tempParticleMovingListTable + i + _BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k);
    tempFirstCellParticle    = (*tempFirstCellParticlePtr);

    PIC::ParticleBuffer::SetNext(tempFirstCellParticle,ParticleData);
    PIC::ParticleBuffer::SetPrev(-1,ParticleData);

    if (tempFirstCellParticle!=-1) PIC::ParticleBuffer::SetPrev(ptr,tempFirstCellParticle);
    *tempFirstCellParticlePtr = ptr;

#elif _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
    PIC::Mesh::cDataBlockAMR::cTempParticleMovingListMultiThreadTable *ThreadTemp =
      block->GetTempParticleMovingListMultiThreadTable(omp_get_thread_num(),i,j,k);

    PIC::ParticleBuffer::SetNext(ThreadTemp->first,ParticleData);
    PIC::ParticleBuffer::SetPrev(-1,ParticleData);

    if (ThreadTemp->last==-1) ThreadTemp->last=ptr;
    if (ThreadTemp->first!=-1) PIC::ParticleBuffer::SetPrev(ptr,ThreadTemp->first);
    ThreadTemp->first=ptr;

#else
#error The option is unknown
#endif

    return _PARTICLE_MOTION_FINISHED_;
  }

  //==================================================================================
  // Mover_SecondOrder: Explicit midpoint RK2, 2nd order accurate
  //==================================================================================
  int Mover_SecondOrder(long int ptr,double dtTotal,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode) {
  namespace PB = PIC::ParticleBuffer;
    //--------------------------------------------------------------------------
    // 1) Load particle state and ensure reduced state is initialized
    //--------------------------------------------------------------------------
    PIC::ParticleBuffer::byte *ParticleData = PIC::ParticleBuffer::GetParticleDataPointer(ptr);
    double x[3];
    PB::GetX(x,ParticleData);
    int spec  = PB::GetI(ParticleData);

    const double mu   = PB::GetMagneticMoment(ptr);
    const double vpar0 = PB::GetVParallel(ParticleData);

    if (PB::IsParticleAllocated(ptr)==false) exit(__LINE__,__FILE__,"error: a particle is not allocated");

    // Save initial position (x^n)
    const double x0[3] = {x[0],x[1],x[2]};

    //--------------------------------------------------------------------------
    // 2) Stage A: evaluate RHS at (x^n, vpar^n)
    //--------------------------------------------------------------------------
    double absB0=0.0,b0[3]={0.0,0.0,0.0};
    double vdrift0[3]={0.0,0.0,0.0};
    double dvpar_dt0=0.0;

    EvalRHS(x0,startNode,vpar0,mu,spec,absB0,b0,vdrift0,dvpar_dt0);

    //--------------------------------------------------------------------------
    // 3) Midpoint prediction (x^{n+1/2}, vpar^{n+1/2})
    //--------------------------------------------------------------------------
    double xHalf[3];
    xHalf[0] = x0[0] + 0.5*dtTotal*(vdrift0[0] + b0[0]*vpar0);
    xHalf[1] = x0[1] + 0.5*dtTotal*(vdrift0[1] + b0[1]*vpar0);
    xHalf[2] = x0[2] + 0.5*dtTotal*(vdrift0[2] + b0[2]*vpar0);

    const double vparHalf = vpar0 + 0.5*dtTotal*dvpar_dt0;

    // Midpoint must be inside domain to evaluate fields there
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* nodeHalf = PIC::Mesh::Search::FindBlock(xHalf);
    if (nodeHalf==NULL) {
      PIC::ParticleBuffer::DeleteParticle(ptr);
      return _PARTICLE_LEFT_THE_DOMAIN_;
    }

    //--------------------------------------------------------------------------
    // 4) Stage B: evaluate RHS at midpoint
    //--------------------------------------------------------------------------
    double absBH=0.0,bH[3]={0.0,0.0,0.0};
    double vdriftH[3]={0.0,0.0,0.0};
    double dvpar_dtH=0.0;

    EvalRHS(xHalf,nodeHalf,vparHalf,mu,spec,absBH,bH,vdriftH,dvpar_dtH);

    //--------------------------------------------------------------------------
    // 5) Full update using midpoint slope
    //--------------------------------------------------------------------------
    x[0] = x0[0] + dtTotal*(vdriftH[0] + bH[0]*vparHalf);
    x[1] = x0[1] + dtTotal*(vdriftH[1] + bH[1]*vparHalf);
    x[2] = x0[2] + dtTotal*(vdriftH[2] + bH[2]*vparHalf);
    PB::SetX(x,ParticleData);

    const double vpar1 = vpar0 + dtTotal*dvpar_dtH;

    //--------------------------------------------------------------------------
    // 6) Check domain and locate final node
    //--------------------------------------------------------------------------
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* newNode = PIC::Mesh::Search::FindBlock(x);
    if (newNode==NULL) {
      PIC::ParticleBuffer::DeleteParticle(ptr);
      return _PARTICLE_LEFT_THE_DOMAIN_;
    }

    //--------------------------------------------------------------------------
    // 7) Re-evaluate drift at final point and commit required outputs
    //--------------------------------------------------------------------------
    double absB1=0.0,b1[3]={0.0,0.0,0.0};
    double vdrift1[3]={0.0,0.0,0.0};
    double dvpar_dt_dummy=0.0;

    EvalRHS(x,newNode,vpar1,mu,spec,absB1,b1,vdrift1,dvpar_dt_dummy);

    CommitReducedStateAndVelocity(ptr,ParticleData,spec,x,newNode,vpar1,mu,vdrift1);

    

    //--------------------------------------------------------------------------
    // 8) Internal boundary handling (same style as other movers)
    //--------------------------------------------------------------------------
    #if defined(_TARGET_) 
    if  ((_TARGET_ID_(_TARGET_) != _TARGET_NONE__ID_) && (_INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_)) {
      // first contact of the step x0 -> x with the target sphere (finding F26, Phase 1c: only the end point was tested
      // before); the contact point itself is not used here
      static const double TargetSphereCenter[3]={0.0,0.0,0.0};
      double xContact[3]={x[0],x[1],x[2]};
      if (PIC::Mover::SphereContactPoint(x0,xContact,TargetSphereCenter,_RADIUS_(_TARGET_))==true) {
        PIC::ParticleBuffer::DeleteParticle(ptr);
        return _PARTICLE_LEFT_THE_DOMAIN_;
      }
      else {
        newNode=PIC::Mesh::mesh->findTreeNode(x,startNode);
      }
    }
    else {
      newNode=PIC::Mesh::mesh->findTreeNode(x,startNode);
    }
    #else  
    newNode=PIC::Mesh::mesh->findTreeNode(x,startNode);
    #endif

    startNode=newNode;

    //--------------------------------------------------------------------------
    // 9) Trajectory tracker (if enabled)
    //--------------------------------------------------------------------------
    if (_PIC_PARTICLE_TRACKER_MODE_ == _PIC_MODE_ON_) {
      double v[3];
      PIC::ParticleBuffer::GetV(v,ParticleData);
      PIC::ParticleTracker::RecordTrajectoryPoint(x,v,spec,ParticleData,(void*)startNode);

      if (_PIC_PARTICLE_TRACKER__TRACKING_CONDITION_MODE__DYNAMICS_ == _PIC_MODE_ON_) {
        PIC::ParticleTracker::ApplyTrajectoryTrackingCondition(x,v,spec,ParticleData,(void*)startNode);
      }
    }

    //--------------------------------------------------------------------------
    // 10) Insert into temp moving list (same as reference movers)
    //--------------------------------------------------------------------------
    int i,j,k;
    PIC::Mesh::cDataBlockAMR *block;

    if (PIC::Mesh::mesh->FindCellIndex(x,i,j,k,newNode,false)==-1) {
      exit(__LINE__,__FILE__,"PIC::GYROKINETIC::Mover_SecondOrder(): cannot find cell index for moved particle");
    }

    if ((block=newNode->block)==NULL) {
      exit(__LINE__,__FILE__,"PIC::GYROKINETIC::Mover_SecondOrder(): destination block is empty; dt may be too large");
    }

#if _PIC_MOVER__MPI_MULTITHREAD_ == _PIC_MODE_ON_
    PIC::ParticleBuffer::SetPrev(-1,ParticleData);

    long int tempFirstCellParticle = atomic_exchange(
      block->tempParticleMovingListTable + i + _BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k),
      ptr
    );

    PIC::ParticleBuffer::SetNext(tempFirstCellParticle,ParticleData);
    if (tempFirstCellParticle!=-1) PIC::ParticleBuffer::SetPrev(ptr,tempFirstCellParticle);

#elif _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_
    long int tempFirstCellParticle,*tempFirstCellParticlePtr;

    tempFirstCellParticlePtr = block->tempParticleMovingListTable + i + _BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k);
    tempFirstCellParticle    = (*tempFirstCellParticlePtr);

    PIC::ParticleBuffer::SetNext(tempFirstCellParticle,ParticleData);
    PIC::ParticleBuffer::SetPrev(-1,ParticleData);

    if (tempFirstCellParticle!=-1) PIC::ParticleBuffer::SetPrev(ptr,tempFirstCellParticle);
    *tempFirstCellParticlePtr = ptr;

#elif _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
    PIC::Mesh::cDataBlockAMR::cTempParticleMovingListMultiThreadTable *ThreadTemp =
      block->GetTempParticleMovingListMultiThreadTable(omp_get_thread_num(),i,j,k);

    PIC::ParticleBuffer::SetNext(ThreadTemp->first,ParticleData);
    PIC::ParticleBuffer::SetPrev(-1,ParticleData);

    if (ThreadTemp->last==-1) ThreadTemp->last=ptr;
    if (ThreadTemp->first!=-1) PIC::ParticleBuffer::SetPrev(ptr,ThreadTemp->first);
    ThreadTemp->first=ptr;

#else
#error The option is unknown
#endif

    return _PARTICLE_MOTION_FINISHED_;
  }

} // namespace GYROKINETIC
} // namespace PIC


//====================================================================================
//  PIC::GYROKINETIC::Mover_ECSIM_Implicit -- implicit GC push consistent with the ECSIM solve
//====================================================================================
//
// SPECIFICATION
// -------------
// src/pic/gyro/PHASE1_DESIGN.md section 2.5 (frozen 2026-11-27); interface contract in section 6.
//
// TIME LEVELS (ECSIM staggering, PHASE1_DESIGN.md section 1).  The push of step n is called after
// ECSIM::TimeStep() has solved for E^{n+theta}, advanced B (UpdateB swaps the B buffers) and advanced E
// (UpdateE).  At that moment
//   PrevBOffset           -> B^n          (centre nodes; the memory that the deposit of step n-1 read through
//                                          CurrentBOffset),
//   OffsetE_HalfTimeStep  -> E^{n+theta}  (corner nodes; the solution of the implicit solve),
//   CurrentEOffset        -> E^{n+1} = (E^{n+theta} - (1-theta) E^n)/theta   (UpdateE),
//   OffsetE_DepositSnapshot -> E^n      (corner nodes captured by the deposit, Phase 2 D15),
// and the marker holds X = X^{n+1/2}, v_par = v_par^n and the invariant mu.
//
// EQUATIONS (SI form in the mover's code units; first-order Littlejohn/Cary-Brizard GC linearized at v_par^n,
// PHASE1_DESIGN.md sections 2.1-2.3).  The response and v_par are evaluated at the fixed old position
// X = X^{n+1/2}:
//   B, gradB           : ECSIM::GetGCMagneticFieldAndGradient(B,gradB,X,node,PrevBOffset)  [L1 function shared
//                        with the deposit], gradB[i][j] = dB_j/dx_i,
//   E = E^{n+theta}(X) : ECSIM::GetGCElectricField(E,X,node,OffsetE_HalfTimeStep),
//   E^n(X)             : ECSIM::GetGCElectricField(En,X,node,OffsetE_DepositSnapshot), for polarization
//                        v_pol = (m/(q |B|^2 theta dt)) (I-bb^T)(E^{n+theta}(X)-E^n(X)).
//   (p_hat,a,V_hat,A,B*,B*par) = Implicit::ComputeImplicitResponse(B,gradB,v_par^n,mu,q,m,dt,theta,E^n,pol)
//                        [L3 kernel shared with the deposit],
//   v_par_bar   = p_hat + a.E ,   V_bar = V_hat + A E                    (Implicit::Evaluate),
//   v_par^{n+1} = 2 v_par_bar - v_par^n ,
//   V'          = V_bar + (v_par^{n+1} - v_par_bar) B*/B*par            (transport velocity at X^{n+1/2}: the
//                 parallel part uses v_par^{n+1}, like the ECSIM full-orbit push x^{n+3/2} = x^{n+1/2} + dt v^{n+1}).
// TRANSPORT, rule R1 (PHASE1_DESIGN.md section 2.5, corrected 2026-11-28; explicit midpoint geometry):
//   V_t(Y)      = V_bar(Y) + (v_par^{n+1} - v_par_bar(Y)) B*(Y)/B*par(Y), the kernel at Y with v_par_n := v_par^{n+1}
//                 and E^{n+theta}(Y), E^n(Y), B^n(Y), gradB^n(Y) from the same L1 functions and buffers
//                 (= v_par^{n+1} B*/B*par + E* x b/B*par + v_pol, B* built from v_par^{n+1}),
//   X*          = X^{n+1/2} + (dt/2) V'(X^{n+1/2}),
//   X^{n+3/2}   = X^{n+1/2} + dt V_t(X*) .
//   Documented fallback: if X* is outside the domain (no node, or both half-cell L1 gradient probes of a direction
//   outside the domain), X^{n+3/2} = X^{n+1/2} + dt V'(X^{n+1/2}) and the marker leaves through the normal boundary
//   processing.  V'(X^{n+1/2}) is not used as the transport velocity in any other case.
//   (The first-draft rule X^{n+3/2} = X^{n+1/2} + dt V'(X^{n+1/2}) takes b at the start of the step; it leaves a
//   curved field line by kappa (v_par dt)^2/2 per step, a spurious first-order drift found by GCV-04.)
// The current of this push, q w V_bar(E^{n+theta}) at X^{n+1/2}, equals the current J_hat + M E^{n+theta} that the
// deposit of step n-1 gave the solve, to round-off (PHASE1_DESIGN.md section 4): same kernel, same X, same B memory
// and L1 function, same v_par^n and mu, and the same E^n snapshot. Boundary callbacks that change B^n after
// the deposit or E^{n+theta} after the solve can still change the mover current relative to the assembled solve
// (Phase 2 D23). R1 affects the position update without changing v_par^{n+1} or this V_bar.
//
// UNITS (PHASE1_DESIGN.md section 2): q, m from GetSpeciesMassCharge() (NORM: picunits::si2no_q/si2no_m with
// PIC::Units::Factors; SI: C, kg); E, B, x, v, dt and mu in the field solver's particle units (SI: V/m, T, m,
// m/s, s, J/T; NORM: normalized).  These are the units of PIC::Mover::Lapenta2017 and of the stored GC state.
//
// COMMITTED STATE (PHASE1_DESIGN.md section 2.5)
//   x       = X^{n+3/2}                                    (SetX)
//   v_par   = v_par^{n+1}                                  (SetVParallel)
//   v       = V_t(X*)  (V'(X^{n+1/2}) in the fallback)      (SetV; diagnostics, CFL, trajectory output)
//   v_drift = V_t - v_par^{n+1} b(X*)  (b(X^{n+1/2}) in the fallback)   (SetV_drift)
//   v_perp  = sqrt(2 mu |B^n(X^{n+1/2})| / m)              (SetVNormal; diagnostics)
//   mu      unchanged.
//
// DECLARED LIMITATIONS (PHASE1_DESIGN.md sections 2.3, 2.4): the db/dt term of E* is omitted; mu|B(X)| along
// the displacement is conserved only to O(dt^2); the AVX and GPU paths do not support GC species.  R1 evaluates
// the fields at X* with findTreeNode only: an internal boundary (sphere) is tested at X^{n+3/2}, as in Lapenta2017,
// not at X*.
//
// FAILURE BEHAVIOUR: every condition under which this push would not be the matching push of the implicit
// deposit, or would produce a non-finite state, stops the run through exit() with the species, the position and
// the reason (Phase 1: no silent deletion, PHASE1_DESIGN.md section 3; the only fallback is the documented R1
// transport fallback for a predictor X* outside the domain).
//
// PARTICLE LISTS AND BOUNDARIES: the protocol of PIC::Mover::Lapenta2017 (src/pic/pic_mover_boris.cpp) is
// followed step by step (see the comments at each step), so that the ECSIM mover loops, the MPI particle
// exchange and the periodic ghost-block exchange treat a GC marker exactly like a full-orbit particle.
// Lapenta2017 keeps the old state in the particle buffer until the particle is linked into the temporary list
// of its new cell and only then writes x and v; the same order is used here.  Boundary interactions that are
// defined only for a full-orbit velocity (reflection etc.) have no GC meaning; for GC markers only the deleting
// outcome is accepted (Lapenta2017 itself stops with "not implemented" for every non-deleting outcome of the
// external-boundary processing).
//====================================================================================

// _TARGET_ (exosphere-model configuration) selects the internal-boundary branch below exactly as in
// src/pic/pic_mover_boris.cpp (PIC::Mover::Lapenta2017), which includes the same file.  It is included here,
// after the explicit GC movers above, so that their '#if defined(_TARGET_)' branches are not changed.
#include "Exosphere.dfn"

namespace {
  // Name of a kernel status (diagnostic messages only)
  const char* GCImplicitStatusName(PIC::GYROKINETIC::Implicit::Status s) {
    using PIC::GYROKINETIC::Implicit::Status;

    switch (s) {
    case Status::Success:             return "Success";
    case Status::InvalidArgument:     return "InvalidArgument";
    case Status::ZeroMagneticField:   return "ZeroMagneticField";
    case Status::NonPositiveBstarPar: return "NonPositiveBstarPar";
    case Status::NonFiniteInput:      return "NonFiniteInput";
    case Status::NonFiniteOutput:     return "NonFiniteOutput";
    case Status::ReversedMagneticDirectionHistory: return "ReversedMagneticDirectionHistory";
    }

    return "Unknown";
  }

#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_ && _PIC_FIELD_SOLVER_MODE_ == _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
  namespace GCField=PIC::FieldSolver::Electromagnetic::ECSIM;
  namespace Loss=GCField::SurfaceLoss;

  // Segment geometry is the same first-contact primitive as the full-orbit
  // movers. Collect the immutable physical state before the application
  // callback can change the record or the point, and book only confirmed
  // absorption. The two stages use the same terminal v_parallel and the
  // push's time levels at the point each actually intercepted the surface.
  bool GCImplicitBodyContact(int spec,long int ptr,const double *xA,double *xB,double *vB,double dt,
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *startNode,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* &newNode,
      Loss::Stage stage,double vpar,double mu,double mass,double charge,bool polarization) {
    cInternalSphericalData* sphere=nullptr;
    const double* center=nullptr;
    double radius=0.0;

#if  _TARGET_ID_(_TARGET_) != _TARGET_NONE__ID_ && _INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_
    static const double TargetSphereCenter[3]={0.0,0.0,0.0};
    center=TargetSphereCenter;
    radius=_RADIUS_(_TARGET_);
    if (!PIC::Mesh::mesh->InternalBoundaryList.empty())
      sphere=static_cast<cInternalSphericalData*>(PIC::Mesh::mesh->InternalBoundaryList.front().BoundaryElement);
#elif _CUDA_MODE_ == _OFF_
    sphere=PIC::Mover::GetRegisteredInternalSphere();
    if (sphere) {
      center=sphere->OriginPosition;
      radius=sphere->Radius;
    }
#endif
    if (!center) {
      newNode=PIC::Mesh::mesh->findTreeNode(xB,startNode);
      return false;
    }

    Loss::Contact record{ptr,spec,stage,{xA[0],xA[1],xA[2]},{xB[0],xB[1],xB[2]},
        {vB[0],vB[1],vB[2]},{}};
    const bool hit=PIC::Mover::SphereContactPoint(xA,xB,center,radius);
    newNode=PIC::Mesh::mesh->findTreeNode(xB,startNode);
    if (!hit) {
      if (Loss::ObserveContact) Loss::ObserveContact(record);
      return false;
    }

    char msg[380];
    auto error=[&](const char* reason) {
      snprintf(msg,sizeof(msg),"Error: GC SurfaceLoss %s: species %d, stage %d at x=(%.17g,%.17g,%.17g)",
          reason,spec,static_cast<int>(stage),xB[0],xB[1],xB[2]);
      exit(__LINE__,__FILE__,msg);
    };
    if (!sphere || !sphere->ParticleSphereInteraction) error("MissingAbsorbingCallback");
    if (!newNode || !newNode->block) error("ContactFieldsUnavailable");

    double B[3],gradB[3][3],E[3];
    GCField::GetGCMagneticFieldAndGradient(B,gradB,xB,newNode,GCField::PrevBOffset);
    GCField::GetGCElectricField(E,xB,newNode,GCField::CurrentEOffset);
    const double absB=std::sqrt(B[0]*B[0]+B[1]*B[1]+B[2]*B[2]);
    if (!(absB>0.0) || !std::isfinite(absB) || !std::isfinite(E[0]) || !std::isfinite(E[1]) || !std::isfinite(E[2]))
      error("InvalidContactFields");

    // X_c on the sphere, E^{n+1} and B^n of the push. The absorbed marker
    // transfers w times the GC energy and the parallel-plus-E-cross-B
    // momentum. The unresolved magnetic drifts carry no additional kinetic
    // energy at this order. Polarization only controls the E-cross-B energy.
    const double weight=startNode->block->GetLocalParticleWeight(spec)*PIC::ParticleBuffer::GetIndividualStatWeightCorrection(ptr);
    const double b[3]={B[0]/absB,B[1]/absB,B[2]/absB};
    const double vE[3]={(E[1]*b[2]-E[2]*b[1])/absB,(E[2]*b[0]-E[0]*b[2])/absB,(E[0]*b[1]-E[1]*b[0])/absB};
    auto& budget=record.budget;
    budget.charge=weight*charge;
    budget.energy=weight*(0.5*mass*vpar*vpar+mu*absB);
    if (polarization) budget.energy+=weight*0.5*mass*(vE[0]*vE[0]+vE[1]*vE[1]+vE[2]*vE[2]);
    for (int d=0;d<3;++d) {
      record.point[d]=xB[d];
      budget.momentum[d]=weight*mass*(vpar*b[d]+vE[d]);
      if (!std::isfinite(budget.momentum[d])) error("NonFiniteBudget");
    }
    if (!std::isfinite(budget.energy) || !std::isfinite(budget.charge)) error("NonFiniteBudget");
    if (sphere->GetTotalSurfaceElementsNumber()>0) {
      long zenith,azimuth;
      sphere->GetSurfaceElementProjectionIndex(xB,zenith,azimuth);
      record.element=sphere->GetLocalSurfaceElementNumber(zenith,azimuth);
    }

    const int code=sphere->ParticleSphereInteraction(spec,ptr,xB,vB,dt,(void*)newNode,(void*)sphere);
    if (code!=_PARTICLE_DELETED_ON_THE_FACE_) error("NonAbsorbingCallback");
    record.absorbed=true;
    budget.absorbed=1;
    Loss::Record(record);
    PIC::ParticleBuffer::DeleteParticle(ptr);
    return true;
  }
#endif

  inline bool GCImplicitFinite3(const double v[3]) {
    return std::isfinite(v[0]) && std::isfinite(v[1]) && std::isfinite(v[2]);
  }
}

int PIC::GYROKINETIC::Mover_ECSIM_Implicit(long int ptr,double dtTotal,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode) {
  return Mover_ECSIM_ImplicitWithStencilCache(ptr,dtTotal,startNode,nullptr);
}

int PIC::GYROKINETIC::Mover_ECSIM_ImplicitWithStencilCache(long int ptr,double dtTotal,
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode,
    PIC::FieldSolver::Electromagnetic::ECSIM::GCFieldStencilCache* cache) {
#if (_PIC_GYROKINETIC_MODEL_MODE_ != _PIC_MODE_ON_) || (_PIC_FIELD_SOLVER_MODE_ != _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_)
  // The implicit GC push exists only in ECSIM builds with the gyrokinetic model.  In every other build the GC
  // code is compiled out (the full-orbit paths are unchanged) and a call is a configuration error.
  (void)ptr; (void)dtTotal; (void)startNode;
  exit(__LINE__,__FILE__,"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit() requires _PIC_GYROKINETIC_MODEL_MODE_==_PIC_MODE_ON_ and _PIC_FIELD_SOLVER_MODE_==_PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_");
  return _PARTICLE_MOTION_FINISHED_; //not reached: exit() terminates the run
#elif (_USE_MAGNETIC_MOMENT_ != _PIC_MODE_ON_) || (_USE_PARTICLE_V_PARALLEL_NORM_ != _PIC_MODE_ON_)
  // mu and v_par are the GC state; without their particle-buffer slots the push is undefined.
  (void)ptr; (void)dtTotal; (void)startNode;
  exit(__LINE__,__FILE__,"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit() requires _USE_MAGNETIC_MOMENT_ and _USE_PARTICLE_V_PARALLEL_NORM_ (the mu and v_par particle-buffer slots)");
  return _PARTICLE_MOTION_FINISHED_; //not reached: exit() terminates the run
#else
  namespace PB=PIC::ParticleBuffer;
  namespace GCI=PIC::GYROKINETIC::Implicit;
  namespace FS=PIC::FieldSolver::Electromagnetic::ECSIM;

  char msg[1024];
  int idim,i,j,k;

  PB::byte *ParticleData=PB::GetParticleDataPointer(ptr);
  const int spec=PB::GetI(ParticleData);

  double xInit[3];
  PB::GetX(xInit,ParticleData);

  //--------------------------------------------------------------------------
  // 0) Preconditions
  //--------------------------------------------------------------------------
  // (a) The ECSIM deposit treats a species that is not flagged as GC as full orbit (q alpha v and the alpha
  //     mass-matrix block); the GC push is not the matching push of that deposit.
  if (PIC::GYROKINETIC::IsGuidingCenterSpecies(spec)==false) {
    snprintf(msg,sizeof(msg),"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit() called for species %d at x=(%.17e,%.17e,%.17e), which is not a "
        "guiding-centre species (IsGuidingCenterSpecies()==false): the ECSIM deposit treats it as full orbit, so this push would not match the field solve",
        spec,xInit[0],xInit[1],xInit[2]);
    exit(__LINE__,__FILE__,msg);
  }

  // (b) The deposit of step n-1 built the response with ECSIM::dtTotal.  A push over another interval (e.g. the
  //     fractional step of a newly injected particle) would not produce the current assumed by the solve.
  //     Relative tolerance 1e-12: round-off of the time-step bookkeeping only.
  const double dt=FS::dtTotal;
  const double theta=FS::theta;
  const bool polarization=GCI::PolarizationEnabled;
  FS::CheckGuidingCenterTheta();
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
  Dbdt::CheckMagneticHistory(dt);
#endif

  if (!(fabs(dtTotal-dt)<=1.0e-12*fabs(dt))) {
    snprintf(msg,sizeof(msg),"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit(): species %d at x=(%.17e,%.17e,%.17e): the requested interval dtTotal=%.17e "
        "differs from ECSIM::dtTotal=%.17e by more than 1e-12 relative; a partial or different time step is not consistent with the implicit GC deposit",
        spec,xInit[0],xInit[1],xInit[2],dtTotal,dt);
    exit(__LINE__,__FILE__,msg);
  }

  //--------------------------------------------------------------------------
  // 1) GC state at the start of the push: X^{n+1/2}, v_par^n, mu
  //--------------------------------------------------------------------------
  const double vparInit=PB::GetVParallel(ParticleData);
  const double mu=PB::GetMagneticMoment(ParticleData);

  //--------------------------------------------------------------------------
  // 2) Fields at the fixed old position X^{n+1/2} (L1 functions, ECSIM code units)
  //--------------------------------------------------------------------------
  double B[3],gradB[3][3],E[3],En[3];
  const double *EnPtr=NULL;

  // B^n and gradB from the buffer that holds B^n during the push (the deposit read the same memory)
  // X* can select a different block or cell. Only the X^{n+1/2}
  // gathers share addresses with the other markers in the start cell.
  FS::GetGCMagneticFieldAndGradient(B,gradB,xInit,startNode,FS::PrevBOffset,cache);

  // E^{n+theta}: the solution of the implicit solve
  FS::GetGCElectricField(E,xInit,startNode,FS::OffsetE_HalfTimeStep,cache);

  if (GCImplicitFinite3(E)==false) {
    // Implicit::Evaluate() has no status; the finiteness of E is checked here
    snprintf(msg,sizeof(msg),"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit(): species %d at x=(%.17e,%.17e,%.17e): non-finite E^{n+theta}=(%e,%e,%e)",
        spec,xInit[0],xInit[1],xInit[2],E[0],E[1],E[2]);
    exit(__LINE__,__FILE__,msg);
  }

  if (polarization==true) {
    FS::GetGCElectricField(En,xInit,startNode,FS::OffsetE_DepositSnapshot,cache);
    EnPtr=En;
  }

  //--------------------------------------------------------------------------
  // 3) Implicit response (the kernel of the deposit) and its evaluation at E^{n+theta}
  //--------------------------------------------------------------------------
  double m,q;
  GetSpeciesMassCharge(m,q,spec);

  const double* sdot=nullptr;
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
  double preparedDirectionRate[3];
  Dbdt::ReadPreparedDirectionRate(ParticleData,preparedDirectionRate);
  // The last deposit projected the chord at X^{n+1/2}. Keep that
  // value for both response evaluations, including across a rank seam.
  sdot=preparedDirectionRate;
#endif
  GCI::cResponse r;
  const GCI::Status status=GCI::ComputeImplicitResponse(B,gradB,vparInit,mu,q,m,dt,theta,EnPtr,polarization,r,sdot);

  if (status!=GCI::Status::Success) {
    snprintf(msg,sizeof(msg),"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit(): invalid GC response, status=%s (%d), species %d at x=(%.17e,%.17e,%.17e): "
        "v_par=%e mu=%e q=%e m=%e dt=%e theta=%e B=(%e,%e,%e)",
        GCImplicitStatusName(status),(int)status,spec,xInit[0],xInit[1],xInit[2],vparInit,mu,q,m,dt,theta,B[0],B[1],B[2]);
    exit(__LINE__,__FILE__,msg);
  }

  // v_par_bar = (v_par^n + v_par^{n+1})/2 = p_hat + a.E,   V_bar = V_hat + A E
  double vparBar,Vbar[3];
  GCI::Evaluate(r,E,vparBar,Vbar);
  FS::BoundaryDiagnostics::RecordPush(FS::BoundaryDiagnostics::PushKind::GuidingCenter,ptr,spec,xInit,Vbar,startNode);

  //--------------------------------------------------------------------------
  // 4) New parallel velocity and the transport velocity at X^{n+1/2}
  //--------------------------------------------------------------------------
  // v_par^{n+1} = 2 v_par_bar - v_par^n   (v_par_bar and V_bar at X^{n+1/2} are the deposited response: unchanged
  // by the transport rule below, so the consistency of PHASE1_DESIGN.md section 4 is not affected)
  const double vparFinal=2.0*vparBar-vparInit;

  // V'(X^{n+1/2}) = V_bar + (v_par^{n+1} - v_par_bar) B*/B*par   (used only by the predictor, and by the fallback)
  double vPrime[3];
  const double inv_Bstar_par=1.0/r.Bstar_par;

  for (idim=0;idim<3;idim++) vPrime[idim]=Vbar[idim]+(vparFinal-vparBar)*r.Bstar[idim]*inv_Bstar_par;

  if ((std::isfinite(vparFinal)==false)||(GCImplicitFinite3(vPrime)==false)) {
    snprintf(msg,sizeof(msg),"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit(): non-finite new GC state at X^{n+1/2}, species %d at x=(%.17e,%.17e,%.17e): "
        "v_par^{n+1}=%e V'=(%e,%e,%e)",spec,xInit[0],xInit[1],xInit[2],vparFinal,vPrime[0],vPrime[1],vPrime[2]);
    exit(__LINE__,__FILE__,msg);
  }
  FS::Inlet::MarkTimeAdvanceStarted();
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
  if (Dbdt::ObserveTransport) Dbdt::ObserveTransport(false,xInit,B,gradB,EnPtr,E,sdot,vPrime);
#endif

  //--------------------------------------------------------------------------
  // 5) Transport: rule R1 (PHASE1_DESIGN.md section 2.5, corrected 2026-11-28), explicit midpoint geometry
  //--------------------------------------------------------------------------
  // Transport velocity field (the kernel evaluated at a point Y with v_par_n := v_par^{n+1}, the same L1 functions
  // and field buffers as at X^{n+1/2}):
  //   V_t(Y) = V_bar(Y) + (v_par^{n+1} - v_par_bar(Y)) B*(Y)/B*par(Y)
  //          = v_par^{n+1} B*/B*par + E* x b/B*par + v_pol      (B* built from v_par^{n+1}),
  // with E^{n+theta}(Y), the deposited snapshot E^n(Y), B^n(Y), and gradB^n(Y).
  // Update:
  //   X*        = X^{n+1/2} + (dt/2) V'(X^{n+1/2})
  //   X^{n+3/2} = X^{n+1/2} + dt V_t(X*)
  // (The first-draft rule X^{n+3/2} = X^{n+1/2} + dt V'(X^{n+1/2}) takes b at the start of the step and leaves a
  //  curved field line by kappa (v_par dt)^2/2 per step: a spurious first-order drift, PHASE1_DESIGN.md 2.5.)
  //
  // Documented fallback (the only case in which V'(X^{n+1/2}) is the transport velocity): X* outside the domain,
  // i.e. (a) findTreeNode(X*)==NULL, or (b) in Phase-1 P1, both half-cell gradient probes in some direction are
  // outside the domain. The S2 analytic gradient evaluates at X* itself. The step
  // is then X^{n+3/2} = X^{n+1/2} + dt V'(X^{n+1/2}), and the marker leaves through the normal boundary processing
  // below (or, if the full step ends inside the domain, it continues from there).  Every other failure at X*
  // stops the run: a predictor in a block without field data on this rank (block==NULL, which also means that the
  // time step is too large for the block decomposition) or not used in the calculation, a kernel status other than
  // Success, or non-finite fields.
  double xStar[3],vFinal[3],xFinal[3],bTransport[3];
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
  double polarizationTransport[3]={0.0,0.0,0.0};
#endif

  for (idim=0;idim<3;idim++) xStar[idim]=xInit[idim]+0.5*dt*vPrime[idim];

  // Body contact of the predictor half step X^{n+1/2} -> X* (finding F26, Phase 1c).  If the predictor path enters
  // the body sphere (or X* lies inside it) the fields at X* would be read inside the body, where they are not
  // defined by the solution; the marker is then absorbed at the first contact of X^{n+1/2} -> X*, the path on
  // which it reaches the surface at this order (rule declared in the proposal, section 18).  Copies are passed:
  // the contact search may move the end point.
  {
    double xStarContact[3]={xStar[0],xStar[1],xStar[2]},vStarContact[3]={vPrime[0],vPrime[1],vPrime[2]};
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *nodeContact=NULL;

    if (GCImplicitBodyContact(spec,ptr,xInit,xStarContact,vStarContact,dt,startNode,nodeContact,
        Loss::Stage::Predictor,vparFinal,mu,m,q,polarization)) return _PARTICLE_LEFT_THE_DOMAIN_;
  }

  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *nodeStar=PIC::Mesh::mesh->findTreeNode(xStar,startNode);
  bool PredictorOutsideDomain=(nodeStar==NULL);

#if _PIC_GC_BM_PAIR_MODE_ != _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
  if (PredictorOutsideDomain==false) {
    // (b) the L1 probe condition, evaluated with the probes of GetGCMagneticFieldAndGradient (x +- d_i e_i,
    //     d_i = half the cell size of the block of x): a probe inside the block of X* is in the domain; for a probe
    //     outside that block the same findTreeNode search as in L1 decides
    const int nCells[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};

    for (idim=0;(idim<3)&&(PredictorOutsideDomain==false);idim++) {
      const double d=0.5*(nodeStar->xmax[idim]-nodeStar->xmin[idim])/nCells[idim];
      double xProbePlus[3]={xStar[0],xStar[1],xStar[2]},xProbeMinus[3]={xStar[0],xStar[1],xStar[2]};

      xProbePlus[idim]+=d;
      xProbeMinus[idim]-=d;

      const bool plusOutside=(xProbePlus[idim]>nodeStar->xmax[idim]) && (PIC::Mesh::mesh->findTreeNode(xProbePlus,nodeStar)==NULL);
      const bool minusOutside=(xProbeMinus[idim]<nodeStar->xmin[idim]) && (PIC::Mesh::mesh->findTreeNode(xProbeMinus,nodeStar)==NULL);

      if (plusOutside && minusOutside) PredictorOutsideDomain=true;
    }
  }
#endif

  if (PredictorOutsideDomain==true) {
    // documented fallback: transport with V'(X^{n+1/2}); the committed v_drift uses b(X^{n+1/2})
    for (idim=0;idim<3;idim++) {
      vFinal[idim]=vPrime[idim];
      bTransport[idim]=r.geo.b[idim];
    }
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
    if (polarization) GCI::EvaluatePolarizationVelocity(r,E,En,q,m,dt,theta,polarizationTransport);
#endif
  }
  else {
    if ((nodeStar->block==NULL)||(nodeStar->IsUsedInCalculationFlag==false)) {
      snprintf(msg,sizeof(msg),"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit(): species %d at x=(%.17e,%.17e,%.17e): the transport predictor "
          "X*=(%.17e,%.17e,%.17e) lies in a block that %s on this process; the fields at X* are not available (most probably the time step is too large)",
          spec,xInit[0],xInit[1],xInit[2],xStar[0],xStar[1],xStar[2],(nodeStar->block==NULL) ? "is not allocated" : "is not used in the calculation");
      exit(__LINE__,__FILE__,msg);
    }

    // fields at X*: the same L1 functions and buffers as at X^{n+1/2}
    double BStar[3],gradBStar[3][3],EStar[3],EnStar[3];
    const double *EnStarPtr=NULL;

    FS::GetGCMagneticFieldAndGradient(BStar,gradBStar,xStar,nodeStar,FS::PrevBOffset);
    FS::GetGCElectricField(EStar,xStar,nodeStar,FS::OffsetE_HalfTimeStep);

    if (GCImplicitFinite3(EStar)==false) {
      snprintf(msg,sizeof(msg),"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit(): species %d: non-finite E^{n+theta}=(%e,%e,%e) at the transport predictor X*=(%.17e,%.17e,%.17e)",
          spec,EStar[0],EStar[1],EStar[2],xStar[0],xStar[1],xStar[2]);
      exit(__LINE__,__FILE__,msg);
    }

    if (polarization==true) {
      FS::GetGCElectricField(EnStar,xStar,nodeStar,FS::OffsetE_DepositSnapshot);
      EnStarPtr=EnStar;
    }

    // kernel at X* with v_par_n := v_par^{n+1}
    GCI::cResponse rStar;
    const GCI::Status statusStar=GCI::ComputeImplicitResponse(BStar,gradBStar,vparFinal,mu,q,m,dt,theta,EnStarPtr,polarization,rStar,sdot);
    // Sample the actual off-centre predictor with its advanced v_parallel.
    // A completed-position resample can miss this minimum near a seam.
    if (FS::BoundaryDiagnostics::ObserveMargin && statusStar==GCI::Status::Success)
      FS::BoundaryDiagnostics::ObserveMargin(FS::BoundaryDiagnostics::MarginSite::Predictor,xStar,rStar.Bstar_par/rStar.geo.absB);
    if (FS::BoundaryDiagnostics::ObserveMarginDetail && (statusStar==GCI::Status::Success ||
        statusStar==GCI::Status::NonPositiveBstarPar)) {
      const auto& g=rStar.geo;
      const double tau=g.b[0]*g.curl_b[0]+g.b[1]*g.curl_b[1]+g.b[2]*g.curl_b[2];
      FS::BoundaryDiagnostics::ObserveMarginDetail(FS::BoundaryDiagnostics::MarginSite::Predictor,xStar,
          rStar.Bstar_par/g.absB,vparFinal,g.absB,tau);
    }

    if (statusStar!=GCI::Status::Success) {
      snprintf(msg,sizeof(msg),"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit(): invalid GC response at the transport predictor, status=%s (%d), species %d "
          "at x=(%.17e,%.17e,%.17e), X*=(%.17e,%.17e,%.17e): v_par^{n+1}=%e mu=%e q=%e m=%e dt=%e theta=%e B(X*)=(%e,%e,%e)",
          GCImplicitStatusName(statusStar),(int)statusStar,spec,xInit[0],xInit[1],xInit[2],xStar[0],xStar[1],xStar[2],
          vparFinal,mu,q,m,dt,theta,BStar[0],BStar[1],BStar[2]);
      exit(__LINE__,__FILE__,msg);
    }

    double vparBarStar,VbarStar[3];
    GCI::Evaluate(rStar,EStar,vparBarStar,VbarStar);

    // V_t(X*) = V_bar* + (v_par^{n+1} - v_par_bar*) h*,  h* = B*(X*)/B*par(X*)
    const double inv_Bstar_par_star=1.0/rStar.Bstar_par;

    for (idim=0;idim<3;idim++) {
      vFinal[idim]=VbarStar[idim]+(vparFinal-vparBarStar)*rStar.Bstar[idim]*inv_Bstar_par_star;
      bTransport[idim]=rStar.geo.b[idim];
    }
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
    if (polarization) GCI::EvaluatePolarizationVelocity(rStar,EStar,EnStar,q,m,dt,theta,polarizationTransport);
    if (Dbdt::ObserveTransport) Dbdt::ObserveTransport(true,xStar,BStar,gradBStar,EnStarPtr,EStar,sdot,vFinal);
#endif
  }

  // X^{n+3/2} = X^{n+1/2} + dt V_t
  for (idim=0;idim<3;idim++) xFinal[idim]=xInit[idim]+dt*vFinal[idim];

  // diagnostics committed with the state:
  //   v_drift = V_t - v_par^{n+1} b(X*)    (b(X^{n+1/2}) in the fallback),
  //   v_perp  = sqrt(2 mu |B^n(X^{n+1/2})| / m)
  double vdrift[3];
  for (idim=0;idim<3;idim++) vdrift[idim]=vFinal[idim]-vparFinal*bTransport[idim];

  const double vperp=sqrt(2.0*mu*r.geo.absB/m);

  if ((GCImplicitFinite3(vFinal)==false)||(GCImplicitFinite3(xFinal)==false)||(GCImplicitFinite3(vdrift)==false)||(std::isfinite(vperp)==false)) {
    snprintf(msg,sizeof(msg),"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit(): non-finite new GC state, species %d at x=(%.17e,%.17e,%.17e): "
        "v_par^{n+1}=%e V_t=(%e,%e,%e) v_perp=%e",spec,xInit[0],xInit[1],xInit[2],vparFinal,vFinal[0],vFinal[1],vFinal[2],vperp);
    exit(__LINE__,__FILE__,msg);
  }

  //--------------------------------------------------------------------------
  // 6) New block and internal boundary (as Lapenta2017)
  //--------------------------------------------------------------------------
  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *newNode=NULL;

  // Internal body sphere: first contact of the transport step X^{n+1/2} -> X^{n+3/2} (finding F26, Phase 1c; before,
  // only the end point was tested).  _TARGET_ builds use the target sphere as Lapenta2017, builds without a target the
  // first registered sphere (PIC::Mover::RegisteredInternalSphereInteraction, also used by PIC::Mover::Boris); only
  // an absorbing interaction is defined for a GC marker (GCImplicitBodyContact).
  if (GCImplicitBodyContact(spec,ptr,xInit,xFinal,vFinal,dt,startNode,newNode,
      Loss::Stage::Transport,vparFinal,mu,m,q,polarization)) return _PARTICLE_LEFT_THE_DOMAIN_;

  //--------------------------------------------------------------------------
  // 7) External boundary (as Lapenta2017)
  //--------------------------------------------------------------------------
  if (newNode==NULL) {
    //the marker left the computational domain
    int code=_PARTICLE_DELETED_ON_THE_FACE_;

    switch (_PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_) {
    case _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__DELETE_:
      code=_PARTICLE_DELETED_ON_THE_FACE_;
      break;

    case _PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE__USER_FUNCTION_: {
      // The face through which the marker left: the GC displacement is the straight segment X^{n+1/2} + t V_t,
      // 0 <= t <= dt (Lapenta2017 uses (v^n+v^{n+1})/2 here; for the GC the segment velocity is V_t exactly,
      // vFinal holds V_t, or V' in the R1 fallback).
      // The face search and the face-extent test are those of Lapenta2017.
      int nIntersectionFace=-1;
      double dtIntersection=-1.0,xFace[3],vFace[3];

      for (int nface=0;nface<6;nface++) {
        double r0[3],cx=0.0,cv=0.0;

        for (idim=0;idim<3;idim++) {
          r0[idim]=xInit[idim]-PIC::Mover::ExternalBoundaryFaceTable[nface].x0[idim];
          cx+=r0[idim]*PIC::Mover::ExternalBoundaryFaceTable[nface].norm[idim];
          cv+=vFinal[idim]*PIC::Mover::ExternalBoundaryFaceTable[nface].norm[idim];
        }

        if (cv>0.0) {
          const double dtFace=-cx/cv;

          if ((dtIntersection<0.0)||((dtFace<dtIntersection)&&(dtFace>0.0))) {
            double cE0=0.0,cE1=0.0;

            for (idim=0;idim<3;idim++) {
              const double c=r0[idim]+dtFace*vFinal[idim];

              cE0+=c*PIC::Mover::ExternalBoundaryFaceTable[nface].e0[idim],cE1+=c*PIC::Mover::ExternalBoundaryFaceTable[nface].e1[idim];
            }

            if ((cE0<-PIC::Mesh::mesh->EPS)||(cE0>PIC::Mover::ExternalBoundaryFaceTable[nface].lE0+PIC::Mesh::mesh->EPS) ||
                (cE1<-PIC::Mesh::mesh->EPS)||(cE1>PIC::Mover::ExternalBoundaryFaceTable[nface].lE1+PIC::Mesh::mesh->EPS)) continue;

            nIntersectionFace=nface,dtIntersection=dtFace;
          }
        }
      }

      if (nIntersectionFace==-1) exit(__LINE__,__FILE__,"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit(): cannot find the face of the intersection");

      for (idim=0;idim<3;idim++) {
        xFace[idim]=xInit[idim]+dtIntersection*vFinal[idim]-PIC::Mover::ExternalBoundaryFaceTable[nIntersectionFace].norm[idim]*PIC::Mesh::mesh->EPS;
        vFace[idim]=vFinal[idim];
      }

      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *faceNode=PIC::Mesh::mesh->findTreeNode(xFace,startNode);

      if (faceNode==NULL) {
        //the point is outside of the domain -> move it inside (as Lapenta2017)
        for (int ii=0;ii<3;ii++) {
          if (PIC::Mesh::mesh->xGlobalMin[ii]>=xFace[ii]) xFace[ii]=PIC::Mesh::mesh->xGlobalMin[ii]+PIC::Mesh::mesh->EPS;
          if (PIC::Mesh::mesh->xGlobalMax[ii]<=xFace[ii]) xFace[ii]=PIC::Mesh::mesh->xGlobalMax[ii]-PIC::Mesh::mesh->EPS;
        }

        faceNode=PIC::Mesh::mesh->findTreeNode(xFace,startNode);
        if (faceNode==NULL) exit(__LINE__,__FILE__,"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit(): cannot find the node");
      }

      code=PIC::Mover::ProcessOutsideDomainParticles(ptr,xFace,vFace,nIntersectionFace,faceNode);
      break;
    }

    default:
      // periodic (handled by the ghost-block layer, never reached here) and specular reflection: Lapenta2017
      // stops with "not implemented" for both; a specular reflection has no GC meaning
      snprintf(msg,sizeof(msg),"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit(): species %d left the domain at x=(%.17e,%.17e,%.17e); the external-boundary "
          "processing mode %d is not implemented for guiding-centre markers (only deletion)",spec,xFinal[0],xFinal[1],xFinal[2],
          (int)_PIC_PARTICLE_DOMAIN_BOUNDARY_INTERSECTION_PROCESSING_MODE_);
      exit(__LINE__,__FILE__,msg);
    }

    if (code==_PARTICLE_DELETED_ON_THE_FACE_) {
      PIC::ParticleBuffer::DeleteParticle(ptr);
      return _PARTICLE_LEFT_THE_DOMAIN_;
    }

    // as Lapenta2017: a marker that left the domain must be deleted
    exit(__LINE__,__FILE__,"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit(): not implemented: the external-boundary processing kept a guiding-centre marker that left the domain");
  }
  else if (newNode->IsUsedInCalculationFlag==false) {
    PIC::ParticleBuffer::DeleteParticle(ptr);
    return _PARTICLE_IN_NOT_IN_USE_NODE_;
  }

  //--------------------------------------------------------------------------
  // 8) Trajectory tracker (as Lapenta2017; the recorded velocity is V_t)
  //--------------------------------------------------------------------------
  if (_PIC_PARTICLE_TRACKER_MODE_ == _PIC_MODE_ON_) {
    PIC::ParticleTracker::RecordTrajectoryPoint(xFinal,vFinal,spec,ParticleData,(void*)newNode);

    if (_PIC_PARTICLE_TRACKER__TRACKING_CONDITION_MODE__DYNAMICS_ == _PIC_MODE_ON_) {
      PIC::ParticleTracker::ApplyTrajectoryTrackingCondition(xFinal,vFinal,spec,ParticleData,(void*)newNode);
    }
  }

  //--------------------------------------------------------------------------
  // 9) Cell of the new position and the temporary moving list of its block (as Lapenta2017)
  //--------------------------------------------------------------------------
  PIC::Mesh::cDataBlockAMR *block;

  if (PIC::Mesh::mesh->FindCellIndex(xFinal,i,j,k,newNode,false)==-1) exit(__LINE__,__FILE__,"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit(): cannot find the cell where the particle is located");

  if ((block=newNode->block)==NULL) {
    if (_PIC_MOVER__UNKNOWN_ERROR_IN_PARTICLE_MOTION__STOP_EXECUTION_ == _PIC_MODE_OFF_) {
      const double Rate=startNode->block->GetLocalParticleWeight(spec)*PIC::ParticleBuffer::GetIndividualStatWeightCorrection(ptr)/
          startNode->block->GetLocalTimeStep(spec);

      PIC::Mover::Sampling::Errors::AddRemovedParticleData(Rate,spec,__LINE__,__FILE__);

      //remove the particle
      PIC::ParticleBuffer::DeleteParticle(ptr);
      return _PARTICLE_LEFT_THE_DOMAIN_;
    }
    else exit(__LINE__,__FILE__,"Error: PIC::GYROKINETIC::Mover_ECSIM_Implicit(): the block is empty. Most probably the time step is too large");
  }

#if _PIC_MOVER__MPI_MULTITHREAD_ == _PIC_MODE_ON_
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  long int tempFirstCellParticle=atomic_exchange(block->tempParticleMovingListTable+i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k),ptr);

  PIC::ParticleBuffer::SetNext(tempFirstCellParticle,ParticleData);
  if (tempFirstCellParticle!=-1) PIC::ParticleBuffer::SetPrev(ptr,tempFirstCellParticle);

#elif _COMPILATION_MODE_ == _COMPILATION_MODE__MPI_
  long int tempFirstCellParticle,*tempFirstCellParticlePtr;

  tempFirstCellParticlePtr=block->tempParticleMovingListTable+i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k);
  tempFirstCellParticle=(*tempFirstCellParticlePtr);

  PIC::ParticleBuffer::SetNext(tempFirstCellParticle,ParticleData);
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  if (tempFirstCellParticle!=-1) PIC::ParticleBuffer::SetPrev(ptr,tempFirstCellParticle);
  *tempFirstCellParticlePtr=ptr;

#elif _COMPILATION_MODE_ == _COMPILATION_MODE__HYBRID_
  PIC::Mesh::cDataBlockAMR::cTempParticleMovingListMultiThreadTable* ThreadTempParticleMovingData=block->GetTempParticleMovingListMultiThreadTable(omp_get_thread_num(),i,j,k);

#if _PIC_TEMP_PARTICLE_LIST_MODE_ == _PIC_TEMP_PARTICLE_LIST_MODE__SHARED_
  PIC::Mesh::cDataCenterNode *CenterNode=block->GetCenterNode(i,j,k);

  while (CenterNode->lock_associated_data.test_and_set(std::memory_order_acquire)==true);
#endif

  PIC::ParticleBuffer::SetNext(ThreadTempParticleMovingData->first,ParticleData);
  PIC::ParticleBuffer::SetPrev(-1,ParticleData);

  if (ThreadTempParticleMovingData->last==-1) ThreadTempParticleMovingData->last=ptr;
  if (ThreadTempParticleMovingData->first!=-1) PIC::ParticleBuffer::SetPrev(ptr,ThreadTempParticleMovingData->first);
  ThreadTempParticleMovingData->first=ptr;

#if _PIC_TEMP_PARTICLE_LIST_MODE_ == _PIC_TEMP_PARTICLE_LIST_MODE__SHARED_
  CenterNode->lock_associated_data.clear(std::memory_order_release);
#endif

#else
#error The option is unknown
#endif

  //--------------------------------------------------------------------------
  // 10) Commit the new GC state (after the list insertion, as Lapenta2017 writes v and x last)
  //--------------------------------------------------------------------------
  PB::SetVParallel(vparFinal,ParticleData);
  PB::SetVNormal(vperp,ParticleData);
  PIC::GYROKINETIC::SetV_drift(vdrift,ParticleData);
  PB::SetV(vFinal,ParticleData);
  PB::SetX(xFinal,ParticleData);
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
  // D34 uses V_t - v_pol, with the same field geometry as V_t above.
  // Moving polarization itself into this dipole would add a secular
  // work term to the continuous model already used by the response.
  double committedVelocity[3];
  for (int d=0;d<3;++d) committedVelocity[d]=vFinal[d]-polarizationTransport[d];
  Dbdt::CommitGCVelocity(ParticleData,committedVelocity);
#endif

  return _PARTICLE_MOTION_FINISHED_;
#endif
}
