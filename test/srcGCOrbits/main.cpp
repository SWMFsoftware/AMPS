/*
 * GCV-04 (provisional label) -- single-marker guiding-centre (GC) orbits through the production implicit GC push
 *     int PIC::GYROKINETIC::Mover_ECSIM_Implicit(long int ptr,double dtTotal,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>* startNode)
 * (src/pic/gyro/PHASE1_DESIGN.md sections 2.5 and 6) in prescribed static fields.
 *
 * The full specification (purpose, oracle, units, acceptance) is in README.md next to this file.
 *
 * What this driver does (thin adapter: no field solve, no deposit, no test-only physics):
 *   1. builds a production AMPS mesh (non-periodic, uniform, 2x2x2 blocks of 8^3 cells, cell size h) for the case;
 *      checks the geometry;
 *   2. writes the analytic static field of the case into ALL field storage the push reads:
 *        B (cell centres):  both centre buffers CurrentBOffset and PrevBOffset,
 *        E (cell corners):  both time levels CurrentEOffset (E^{n+1}) and OffsetE_HalfTimeStep (E^{n+theta}),
 *      at every allocated centre/corner node of every allocated block (real cells, ghost cells, and the blocks of the
 *      boundary layer of the other MPI processes), using the node's own position; no exchange is applied afterwards;
 *   3. creates ONE GC electron marker (GC species flag set) with X^{1/2}=x0, v_par^0, mu = m v_perp0^2/(2|B(x0)|);
 *   4. per step: calls the production push for the marker (direct path, default) and applies the particle-list
 *      update of the production ECSIM mover loop (pic_mover.cpp, MPI-only path), then the production
 *      PIC::Parallel::ExchangeParticleData();  OR (-push-path moveparticles, a non-gated dispatch diagnostic) calls the
 *      production PIC::Mover::MoveParticles() + PIC::Parallel::ExchangeParticleData() exactly as the ECSIM time step;
 *   5. records after every step X, v_par, mu, the committed V, v_drift, v_normal, the owner rank and the push return
 *      code (traj.dat, 17 significant digits) and writes meta.json with every fixture number in code units.
 *
 * Units (README section 7): the scenario is defined in SI (B_ref = 10 nT, v_perp0 = 1000 km/s, electron); the push
 * works in the SI-form code units of gc_implicit_response.h.  SI build: SI.  NORM build: q, m, B, v converted with
 * the production picunits functions (si2no_q, si2no_m, si2no_B, si2no_v) of PIC::Units::Factors built from
 * (1 km, 100 km/s, m_p); all other numbers are derived in code units from these (rho0 = v_perp0/Omega0, ...), so the
 * dimensionless fixture is identical in both builds.  The oracle re-derives the NORM factors independently.
 *
 * Failure behaviour: an inconsistent fixture or mesh stops the run through AMPS exit() (-> ERROR, no meta.json).
 * A marker that disappears is recorded (driver_status=marker_lost) and classified by the oracle.
 *
 * Case s (README addendum A2, finding F26 of Phase 1c): an ABSORBING INTERNAL SPHERE.  For the cases
 * sa|sb|sc|sd|sdp|se1|se2 the driver, before the mesh is initialized (AMPS requires every internal surface to be
 * registered before PIC::Mesh::mesh->init()), registers one sphere with the production
 * PIC::BC::InternalBoundary::Sphere::RegisterInternalSphere() (centre and radius from SphereCaseTable) and installs
 * the absorbing interaction callback AbsorbingSphereInteraction() as its ParticleSphereInteraction.  The production
 * push then reaches the registered sphere through GCImplicitBodyContact() and the shared first-contact geometry
 * (the branch of builds without _TARGET_; the _TARGET_ branch is not exercised).  The callback returns
 * _PARTICLE_DELETED_ON_THE_FACE_ (the application's boundary condition: absorption) and records what it receives:
 * the push index, the point x, the velocity v, dt, the species, the block and the sphere pointer.  These records are
 * written to sphere.json; the GC physics of the push is not touched.  The other cases register no sphere, and their
 * mesh, fields, marker and outputs are those of the driver before addendum A2.
 * Case sdp uses a uniform B and a LINEAR E, E(x) = E0 e1 + B0 kappa (g.(x - X^{1/2})) e1 (FieldUniformBLinearE),
 * which the trilinear corner interpolation represents exactly (README A2.5).
 * A case s that the build cannot run (internal boundaries off, a _TARGET_ build or a CUDA build: another or no
 * production branch) writes meta.json/sphere.json with capability.available=false and stops (-> SKIPPED).
 *
 * Command line:
 *   -case a1|a2|a3|b1|b2|c|d1|d2   case of README section 5
 *   -case sa|sb|sc|sd|sdp|se1|se2  case s of README addendum A2 (absorbing internal sphere)
 *   -level K                       refinement level (c: dx level, d1/d2: dt level); 0 for a*, b*, s*
 *   -out DIR                       output directory (default ".")
 *   -push-path direct|moveparticles  (default direct)
 *   -case e17                       prescribed rotating B, GCV-17
 *   -gcv17-restart                  round-trip the particle at the middle deposit
 *   -x0 X Y Z                      start X^{1/2} in code units, overriding the table start (README addendum A1: case c
 *                                  with the R1 transport point on the lattice corner; computed by gcv04_oracle.py startpoint);
 *                                  mu = m v_perp0^2/(2|B(X0)|) is evaluated at this start
 */

#include "pic.h"
#include "ecsim/gc_magnetization.h"
#include "ecsim/gc_surface_loss.h"
#include "constants.h"

#include <algorithm>
#include <cerrno>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#include "meshAMRcutcell.h"
#include "cCutBlockSet.h"
#include "meshAMRgeneric.h"

#include "GCOrbits.dfn"

#include "Exosphere.dfn"
#include "Exosphere.h"

#include "gyro/gc_implicit_response.h"   // PIC::GYROKINETIC::Implicit::PolarizationEnabled (recorded in meta.json)

// PIC::GYROKINETIC::Mover_ECSIM_Implicit is declared in src/pic/gyro/gyro_mover.h (included by pic.h).

#if _PIC_FIELD_SOLVER_MODE_ != _PIC_FIELD_SOLVER_MODE__ELECTROMAGNETIC__ECSIM_
#error "GCV-04 requires the ECSIM field solver"
#endif
#if _PIC_GYROKINETIC_MODEL_MODE_ != _PIC_MODE_ON_
#error "GCV-04 requires _PIC_GYROKINETIC_MODEL_MODE_ ON"
#endif
#if _PIC_FIELD_SOLVER_B_MODE_ != _PIC_FIELD_SOLVER_B_CENTER_BASED_
#error "GCV-04 writes B at the cell centres: _PIC_FIELD_SOLVER_B_MODE_ must be CENTER_BASED"
#endif
#if _COMPILATION_MODE_ != _COMPILATION_MODE__MPI_
#error "GCV-04: the direct push path replicates the MPI-only list update of the ECSIM mover loop"
#endif
#if _PIC_BC__PERIODIC_MODE_ != _PIC_BC__PERIODIC_MODE_OFF_
#error "GCV-04 uses a non-periodic box (the analytic fields are not periodic)"
#endif

//======================================================================================================
// Frozen case table (README section 5; identical to CASES in gcv04_oracle.py, checked by the oracle, I3)
//======================================================================================================
namespace GCV04 {
  const double BrefSI   = 1.0e-8;   // [T]
  const double VperpSI  = 1.0e6;    // [m/s]
  const int NCells      = 16;       // cells per direction (2 blocks of 8)

#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
  const char *UnitMode = "NORM";
  double NormLengthSI = 1.0e3;               // [m]
  double NormSpeedSI  = 1.0e5;               // [m/s]
  double NormMassSI   = 1.67262192369e-27;   // [kg] (proton mass, as GCV-01)
#elif _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_SI_
  const char *UnitMode = "SI";
#else
#error "GCV-04: unknown _PIC_FIELD_SOLVER_INPUT_UNIT_"
#endif

  // FieldUniformBLinearE: case sdp of addendum A2 only (uniform B as FieldUniform, E linear in x, see AnalyticE)
  enum eField {FieldUniform=0,FieldSlab=1,FieldVacuumPhi=2,FieldBottle=3,FieldUniformBLinearE=4,FieldMirrorLinear=5,FieldRotating=6};
  const char *FieldName[]={"uniform","slab","vacuum_phi","bottle","uniform_B_linear_E","mirror_linear","rotating_planar"};

  struct cCase {
    const char *name;
    eField field;
    double b[3],e[3];        // B direction; uniform: E_perp direction; slab: gradient direction n
    double vE,dvpar;         // (a): |E_perp| = vE v_perp0 B0;  v_par increment per step = dvpar v_perp0
    double vpar0;            // v_par^0 / v_perp0
    double OmegaDt;          // Omega0 dt  (a, b, c)
    double hScale;           // a: h/rho0;  b, d: h/L;  c: unused (levels)
    double Lrho;             // b, d: L/rho0;  c: R0/rho0
    int nsteps;              // a, b, c
    int nLevels; double levels[4];   // c: h/R0;  d: omega_b dt
    double periods;          // d: bounce periods simulated
    double lo_h[3],x0_h[3];  // lower domain corner and marker start in units of h
  };

  const double s3=1.0/3.0;
  const cCase CaseTable[]={
    {"a1",FieldUniform,{0,0,1},{1,0,0},0.1,0.0,  0.2,10.0,4.0,0.0,12,1,{0,0,0,0},0.0,{-8,-8,-8},{0.3,5.1,-4.3}},
    {"a2",FieldUniform,{0,0,1},{1,0,0},0.1,-0.05,0.2,10.0,4.0,0.0,12,1,{0,0,0,0},0.0,{-8,-8,-8},{0.3,5.1,2.1}},
    {"a3",FieldUniform,{s3,2*s3,2*s3},{2*s3,s3,-2*s3},0.1,-0.05,0.2,10.0,4.0,0.0,12,1,{0,0,0,0},0.0,{-8,-8,-8},{-2.3,3.7,1.9}},
    {"b1",FieldSlab,{0,0,1},{1,0,0},0.0,0.0,0.02,100.0,1.0/32.0,100.0,12,1,{0,0,0,0},0.0,{-8,-8,-8},{1.3,-0.7,-4.1}},
    {"b2",FieldSlab,{s3,2*s3,2*s3},{2*s3,s3,-2*s3},0.0,0.0,0.02,100.0,1.0/32.0,100.0,12,1,{0,0,0,0},0.0,{-8,-8,-8},{0.6,-1.2,-3.4}},
    {"c", FieldVacuumPhi,{0,0,0},{0,0,0},0.0,0.0,1.0,1.0,0.0,100.0,8,4,{1.0/16.0,1.0/32.0,1.0/64.0,1.0/128.0},0.0,{-7,-3,-13},{0,0,0}},
    {"d1",FieldBottle,{0,0,0},{0,0,0},0.0,0.0,0.5,0.0,1.0/8.0,100.0,0,4,{0.2,0.1,0.05,0.025},9.25,{-4,-4,-7},{0,0,0}},
    {"d2",FieldBottle,{0,0,0},{0,0,0},0.0,0.0,0.5,0.0,1.0/8.0,100.0,0,4,{0.2,0.1,0.05,0.025},9.25,{-4,-4,-7},{0.5,0,0}},

    // GCV-10 prescribed mirrors, independent of the frozen GCV-04 matrix.
    // The base step count doubles while dt halves, so every level reaches
    // the same time. Both paths start on the symmetry axis away from folds.
    {"m-lin",FieldMirrorLinear,{0,0,0},{0,0,0},0.0,0.0,0.25,16.0,1.0/16.0,100.0,4,5,{0,0,0,0},0.0,{-8,-8,-8},{0,0,0}},
    {"m-bot",FieldBottle,{0,0,0},{0,0,0},0.0,0.0,0.5,0.0,1.0/8.0,100.0,291,5,{0,0,0,0},9.25,{-4,-4,-7},{0,0,0}},
    {"e17",FieldRotating,{0,0,0},{0,0,0},0.0,0.0,1.0/512.0,0.0,0.0,0.0,128,4,{0,0,0,0},0.0,{-8,-8,-8},{0,0,0}},

    // ---- case s (README addendum A2): absorbing internal sphere.  Uniform B = B0 (1,2,2)/3, E0 (2,1,-2)/3 with
    //      v_E = 0.12 v_perp0, v_par0 = 0.16 v_perp0 (|V| = 0.2 v_perp0), Omega0 dt = 10, h = rho0: one step = 2 h along
    //      (10,2,11)/15.  Starts x0_h = SPHERE_CASES[...]["x0_h"] of gcv04_oracle.py (the geometric design, README A2.5)
    {"sa", FieldUniform,{s3,2*s3,2*s3},{2*s3,s3,-2*s3},0.12,0.0,0.16,10.0,1.0,0.0,5,1,{0,0,0,0},0.0,{-8,-8,-8},
           {-2.72658648922981683e+00,-1.53139117726622409e+00,-4.31466843210630646e+00}},
    {"sb", FieldUniform,{s3,2*s3,2*s3},{2*s3,s3,-2*s3},0.12,0.0,0.16,10.0,1.0,0.0,5,1,{0,0,0,0},0.0,{-8,-8,-8},
           {-3.38919364701743486e+00,-6.43863528913777294e-01,-4.69184877018164226e+00}},
    {"sc", FieldUniform,{s3,2*s3,2*s3},{2*s3,s3,-2*s3},0.12,0.0,0.16,10.0,1.0,0.0,5,1,{0,0,0,0},0.0,{-8,-8,-8},
           {-3.17124430253320533e+00,-4.69602682987376729e-02,-2.81669422164276906e+00}},
    {"sd", FieldUniform,{s3,2*s3,2*s3},{2*s3,s3,-2*s3},0.12,0.0,0.16,10.0,1.0,0.0,5,1,{0,0,0,0},0.0,{-8,-8,-8},
           {-3.47379907665757326e+00,-1.43771748432741364e+00,-3.10696129679722022e+00}},
    {"sdp",FieldUniformBLinearE,{s3,2*s3,2*s3},{2*s3,s3,-2*s3},0.12,0.0,0.16,10.0,1.0,0.0,1,1,{0,0,0,0},0.0,{-8,-8,-8},
           {-7.99999999999997380e-02,-1.15000000000000013e+00,-7.89999999999999925e-01}},
    {"se1",FieldUniform,{s3,2*s3,2*s3},{2*s3,s3,-2*s3},0.12,0.0,0.16,10.0,1.0,0.0,3,1,{0,0,0,0},0.0,{-8,-8,-8},
           {1.03666666673333330e+00,-7.66666666533332986e-02,8.63333333406666736e-01}},
    {"se2",FieldUniform,{s3,2*s3,2*s3},{2*s3,s3,-2*s3},0.12,0.0,0.16,10.0,1.0,0.0,3,1,{0,0,0,0},0.0,{-8,-8,-8},
           {1.28068360252295910e+00,1.45341801261479636e-01,-8.06836025229590303e-02}}
  };
  const int nCases=sizeof(CaseTable)/sizeof(CaseTable[0]);

  // case s (README addendum A2): the sphere of each case and the linear E of sdp (= SPHERE_C_H, SPHERE_R_H,
  // kappa_Omega, SPHERE_SHEAR_DIR of gcv04_oracle.py; checked by the oracle, I3)
  struct cSphereCase {
    const char *name;
    double c_h[3];       // sphere centre / h
    double R_h;          // sphere radius / h
    double kappaOmega;   // sdp: kappa/Omega0 of E(x) = E0 e1 + B0 kappa (g.(x - X^{1/2})) e1;  0: no E gradient
    double g[3];         // direction of the E gradient (normalized in BuildFixture)
  };

  const cSphereCase SphereCaseTable[]={
    {"sa", {0.37,-0.21,0.13},1.0,0.0,{10.0,2.0,11.0}},
    {"sb", {0.37,-0.21,0.13},1.0,0.0,{10.0,2.0,11.0}},
    {"sc", {0.37,-0.21,0.13},1.0,0.0,{10.0,2.0,11.0}},
    {"sd", {0.37,-0.21,0.13},1.0,0.0,{10.0,2.0,11.0}},
    {"sdp",{0.37,-0.21,0.13},1.0,0.1,{10.0,2.0,11.0}},
    {"se1",{0.37,-0.21,0.13},1.0,0.0,{10.0,2.0,11.0}},
    {"se2",{0.37,-0.21,0.13},1.0,0.0,{10.0,2.0,11.0}}
  };
  const int nSphereCases=sizeof(SphereCaseTable)/sizeof(SphereCaseTable[0]);

  // The production branch of GCImplicitBodyContact() (src/pic/gyro/gyro_mover.cpp) that case s exercises: builds
  // without _TARGET_, host code, internal boundaries compiled in: the first registered sphere.
#if (_INTERNAL_BOUNDARY_MODE_ == _INTERNAL_BOUNDARY_MODE_ON_) && (_CUDA_MODE_ == _OFF_) && (_TARGET_ID_(_TARGET_) == _TARGET_NONE__ID_)
  const bool SphereCapability=true;
#else
  const bool SphereCapability=false;
#endif
  const char *SphereBranch="GCImplicitBodyContact: no _TARGET_, _CUDA_MODE_ off, first registered sphere";

  // fixture of the run, code units (README section 5)
  struct cFixture {
    const cCase *c;
    int level;
    double qSI,mSI,q,m;        // species charge/mass: SI table values and the code units used by the push (section 6)
    double B0,vperp0,Omega0,rho0;
    double h,dt,L,R0,omega_b;
    double b[3],n[3],E[3],Epar;
    double axis[2];
    double lo[3],hi[3],x0[3];
    double vpar0,mu,Bref;
    int nsteps;

    double rotationRate,rotationPhase; // code inverse time and dimensionless phase, GCV-17

    // case s (addendum A2); unused (zero/NULL) in the other cases
    double e1[3];            // unit direction of E_perp (FieldUniform, FieldUniformBLinearE)
    double Eshear,g[3];      // FieldUniformBLinearE: E(x) = E + Eshear (g.(x - x0)) e1, Eshear = B0 kappa
    const cSphereCase *sphere;
    double sc[3],sR;         // sphere centre and radius, code units
  } fx;

  int eSpec=-1;
  std::string OutDir=".";
  std::string PushPath="direct";
  const char *CaseName=NULL;
  int Level=0;
  bool X0Cli=false;          // -x0 given (README addendum A1)
  double X0CliValue[3]={0.0,0.0,0.0};
  bool OmitMagneticHistory=false,OmitCommittedVelocity=false;
  bool RestartRotatingMarker=false,OmitRestartHistory=false;
  bool UnprovenRestartHistory=false;
  enum class HistoryFault {None,Reversed,Zero,Swapped,WrongInterval};
  HistoryFault RotatingHistoryFault=HistoryFault::None;
  FILE* RotatingTrace=nullptr;

  // case s (addendum A2): the registered sphere and the records of its interaction callback on this process
  cInternalSphericalData *Sphere=NULL;
  int CurrentStep=0;                      // index k of the push in progress (1..nsteps), read by the callback
  const int nCallbackRecordMax=8;         // records kept per process (a correct run has at most one)
  const int nCallbackRecordLength=16;     // step, x[3], v[3], dt, spec, node!=NULL, x in node box, sphere ok, rank, node local, -, -
  int nCallbackLocal=0;                   // callbacks on this process (all of them, also beyond nCallbackRecordMax)
  double CallbackRecord[nCallbackRecordMax][nCallbackRecordLength];

  // the user domain (mesh->init) and the resolution function use the fixture
  double xmin[3],xmax[3];
}

//------------------------------------------------------------------------------------------------------
// Analytic field (README 6.1), code units.  gradB[i][j] = dB_j/dx_i (only B is written to the mesh; gradB is used for
// the read-back check of the stored field).
void AnalyticB(const double *x,double *B,double gradB[3][3]) {
  using namespace GCV04;
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) gradB[i][j]=0.0;

  switch (fx.c->field) {
  case FieldUniform:
  case FieldUniformBLinearE:
    for (int d=0;d<3;d++) B[d]=fx.B0*fx.b[d];
    break;
  case FieldSlab: {
    // B = B0 (1 + n.x/L) b   (n.b = 0 -> div B = 0)
    double s=fx.B0*(1.0+(fx.n[0]*x[0]+fx.n[1]*x[1]+fx.n[2]*x[2])/fx.L);
    for (int d=0;d<3;d++) B[d]=s*fx.b[d];
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) gradB[i][j]=fx.B0/fx.L*fx.n[i]*fx.b[j];
    break;
  }
  case FieldVacuumPhi: {
    // B = B0 R0 (-Y, X, 0)/r^2, (X,Y) relative to the axis (vacuum field, B_phi = B0 R0/r)
    double X=x[0]-fx.axis[0],Y=x[1]-fx.axis[1],r2=X*X+Y*Y,k=fx.B0*fx.R0,r4=r2*r2;
    B[0]=-k*Y/r2,B[1]=k*X/r2,B[2]=0.0;
    gradB[0][0]=2.0*k*X*Y/r4;
    gradB[1][0]=-k*(X*X-Y*Y)/r4;
    gradB[0][1]=k*(Y*Y-X*X)/r4;
    gradB[1][1]=-2.0*k*X*Y/r4;
    break;
  }
  case FieldBottle: {
    // B = B0 [ -x z/L^2, -y z/L^2, 1 + z^2/L^2 ]  (paraxial bottle; div B = 0 exactly)
    double L2=fx.L*fx.L;
    B[0]=-fx.B0*x[0]*x[2]/L2,B[1]=-fx.B0*x[1]*x[2]/L2,B[2]=fx.B0*(1.0+x[2]*x[2]/L2);
    gradB[0][0]=-fx.B0*x[2]/L2; gradB[2][0]=-fx.B0*x[0]/L2;
    gradB[1][1]=-fx.B0*x[2]/L2; gradB[2][1]=-fx.B0*x[1]/L2;
    gradB[2][2]=2.0*fx.B0*x[2]/L2;
    break;
  }
  case FieldMirrorLinear: {
    // Static affine vacuum mirror: div B=0, and on the axis
    // |B|=B0(1+z/L), grad|B|=(B0/L) ez. S2 reproduces the affine
    // field on the declared interior stencil.
    const double g=fx.B0/fx.L;
    B[0]=-0.5*g*x[0]; B[1]=-0.5*g*x[1]; B[2]=fx.B0+g*x[2];
    gradB[0][0]=gradB[1][1]=-0.5*g;
    gradB[2][2]=g;
    break;
  }
  case FieldRotating:
    B[0]=fx.B0*std::cos(fx.rotationPhase);
    B[1]=fx.B0*std::sin(fx.rotationPhase);
    B[2]=0.0;
    break;
  }
}

//------------------------------------------------------------------------------------------------------
// Analytic E (code units) at x.  Every case except sdp: the uniform fixture value fx.E (zero for b, c, d), i.e. the
// value the driver wrote before addendum A2.  Case sdp (FieldUniformBLinearE, README A2.5):
//   E(x) = fx.E + Eshear (g.(x - x0)) e1,   Eshear = B0 kappa,  x0 = X^{1/2}, g and e1 unit vectors (E.b = 0),
// a linear field, which the trilinear corner interpolation of GetGCElectricField reproduces to round-off.
void AnalyticE(const double *x,double *E) {
  using namespace GCV04;
  for (int d=0;d<3;d++) E[d]=fx.E[d];

  if (fx.c->field==FieldUniformBLinearE) {
    double s=fx.Eshear*((x[0]-fx.x0[0])*fx.g[0]+(x[1]-fx.x0[1])*fx.g[1]+(x[2]-fx.x0[2])*fx.g[2]);
    for (int d=0;d<3;d++) E[d]+=s*fx.e1[d];
  }
  if (fx.c->field==FieldRotating) {
    // E_z = omega B0 [cos(omega t) x + sin(omega t) y].
    // It is perpendicular to every magnetic level seen by the marker.
    E[2]=fx.rotationRate*fx.B0*(std::cos(fx.rotationPhase)*x[0]+std::sin(fx.rotationPhase)*x[1]);
  }
}

//------------------------------------------------------------------------------------------------------
// Build the fixture of -case/-level (README section 5)
void BuildFixture() {
  using namespace GCV04;
  fx.c=NULL;
  for (int i=0;i<nCases;i++) if (strcmp(CaseTable[i].name,CaseName)==0) fx.c=CaseTable+i;
  if (fx.c==NULL) exit(__LINE__,__FILE__,"GCV-04 ERROR: unknown -case");
  if ((Level<0)||(Level>=fx.c->nLevels)) exit(__LINE__,__FILE__,"GCV-04 ERROR: -level out of range for this case");
  fx.level=Level;

  // species: production table (SI) and the code units of the push (PHASE1_DESIGN.md section 6)
  fx.qSI=PIC::MolecularData::GetElectricCharge(eSpec);
  fx.mSI=PIC::MolecularData::GetMass(eSpec);
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
  fx.q=picunits::si2no_q(fx.qSI,PIC::Units::Factors);
  fx.m=picunits::si2no_m(fx.mSI,PIC::Units::Factors);
  fx.B0=picunits::si2no_B(BrefSI,PIC::Units::Factors);
  fx.vperp0=picunits::si2no_v(VperpSI,PIC::Units::Factors);
#else
  fx.q=fx.qSI,fx.m=fx.mSI,fx.B0=BrefSI,fx.vperp0=VperpSI;
#endif
  if (!(fx.q<0.0)) exit(__LINE__,__FILE__,"GCV-04 ERROR: the electron charge must be negative");

  fx.Omega0=fabs(fx.q)*fx.B0/fx.m;
  fx.rho0=fx.vperp0/fx.Omega0;
  fx.L=0.0,fx.R0=0.0,fx.omega_b=0.0,fx.Epar=0.0;
  for (int d=0;d<3;d++) fx.E[d]=0.0,fx.b[d]=0.0,fx.n[d]=0.0;
  fx.axis[0]=fx.axis[1]=0.0;
  fx.Eshear=0.0,fx.sphere=NULL,fx.sR=0.0;
  for (int d=0;d<3;d++) fx.e1[d]=0.0,fx.g[d]=0.0,fx.sc[d]=0.0;

  auto unit=[](const double *a,double *u) {
    double s=sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]);
    for (int d=0;d<3;d++) u[d]=a[d]/s;
  };

  const cCase *c=fx.c;
  switch (c->field) {
  case FieldUniform:
  case FieldUniformBLinearE: {                // (the E gradient of FieldUniformBLinearE is set below, case s)
    fx.h=c->hScale*fx.rho0;
    fx.dt=c->OmegaDt/fx.Omega0;
    double e1[3];
    unit(c->b,fx.b);
    unit(c->e,e1);
    double E0=c->vE*fx.vperp0*fx.B0;          // |E_perp| = v_E B0  (SI-form code units)
    double dv=c->dvpar*fx.vperp0;             // (q/m) E_par dt
    fx.Epar=dv*fx.m/(fx.q*fx.dt);
    for (int d=0;d<3;d++) fx.E[d]=E0*e1[d]+fx.Epar*fx.b[d];
    for (int d=0;d<3;d++) fx.e1[d]=e1[d];
    fx.nsteps=c->nsteps;
    break;
  }
  case FieldSlab:
    fx.L=c->Lrho*fx.rho0;
    fx.h=c->hScale*fx.L;
    fx.dt=c->OmegaDt/fx.Omega0;
    unit(c->b,fx.b);
    unit(c->e,fx.n);
    fx.nsteps=c->nsteps;
    break;
  case FieldVacuumPhi:
    fx.R0=c->Lrho*fx.rho0;
    fx.h=c->levels[Level]*fx.R0;
    fx.dt=c->OmegaDt/fx.Omega0;
    fx.axis[0]=-fx.R0,fx.axis[1]=0.0;
    fx.nsteps=c->nsteps;
    break;
  case FieldBottle:
  case FieldMirrorLinear:
    fx.L=c->Lrho*fx.rho0;
    fx.h=c->hScale*fx.L;
    if (c->field==FieldBottle) fx.omega_b=fx.vperp0/fx.L; // sqrt(2 mu B0/(m L^2)) on the axis
    if (c->nsteps>0) {
      fx.nsteps=c->nsteps*(1<<Level);
      const double duration=c->field==FieldBottle ? c->periods*2.0*Pi/fx.omega_b : c->nsteps*c->OmegaDt/fx.Omega0;
      fx.dt=duration/fx.nsteps;
    }
    else {
      fx.dt=c->levels[Level]/fx.omega_b;
      fx.nsteps=(int)ceil(c->periods*2.0*Pi/c->levels[Level]);
    }
    break;
  case FieldRotating: {
#if _PIC_GC_BM_PAIR_MODE_ != _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
    exit(__LINE__,__FILE__,"GCV-17 requires S2_CENTRE");
#endif
    if (PIC::nTotalThreads!=1 || X0Cli) exit(__LINE__,__FILE__,"GCV-17 requires one rank and the analytic start");
    constexpr double sigma=-672.0;
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
    fx.rotationRate=1.0/picunits::si2no_t(1.0,PIC::Units::Factors);
#else
    fx.rotationRate=1.0;
#endif
    fx.rotationPhase=0.0;
    fx.Omega0=std::fabs(sigma)*fx.rotationRate;
    fx.B0=fx.m*fx.Omega0/std::fabs(fx.q);
    fx.rho0=fx.vperp0/fx.Omega0;
    fx.nsteps=c->nsteps*(1<<Level);
    fx.dt=(0.5*Pi)/(fx.nsteps*fx.rotationRate);
    fx.h=0.04*fx.vperp0/(NCells*fx.rotationRate);
    break;
  }
  }

  for (int d=0;d<3;d++) {
    fx.lo[d]=c->lo_h[d]*fx.h;
    fx.hi[d]=fx.lo[d]+NCells*fx.h;
    fx.x0[d]=c->x0_h[d]*fx.h;
    xmin[d]=fx.lo[d],xmax[d]=fx.hi[d];
  }

  if (X0Cli==true) for (int d=0;d<3;d++) fx.x0[d]=X0CliValue[d];   // README addendum A1
  if (c->field==FieldRotating) {
    const double halfPhase=0.5*fx.rotationRate*fx.dt;
    const double length=fx.vperp0/fx.rotationRate;
    const double radial=c->vpar0*(0.25*Pi-halfPhase);
    const double azimuth=-2.0*c->vpar0;
    fx.x0[0]=length*(radial*std::cos(halfPhase)-azimuth*std::sin(halfPhase));
    fx.x0[1]=length*(radial*std::sin(halfPhase)+azimuth*std::cos(halfPhase));
    fx.x0[2]=length*c->vpar0*halfPhase/672.0;
  }

  // case s (addendum A2): the sphere (code units) and the E gradient of sdp
  for (int i=0;i<nSphereCases;i++) if (strcmp(SphereCaseTable[i].name,CaseName)==0) fx.sphere=SphereCaseTable+i;

  if (fx.sphere!=NULL) {
    if (X0Cli==true) exit(__LINE__,__FILE__,"GCV-04 ERROR: -x0 is not defined for case s");
    if ((c->field!=FieldUniform)&&(c->field!=FieldUniformBLinearE)) exit(__LINE__,__FILE__,"GCV-04 ERROR: case s needs a uniform B");

    for (int d=0;d<3;d++) fx.sc[d]=fx.sphere->c_h[d]*fx.h;
    fx.sR=fx.sphere->R_h*fx.h;
    unit(fx.sphere->g,fx.g);
    fx.Eshear=fx.B0*fx.sphere->kappaOmega*fx.Omega0;   // B0 kappa: E gradient along g [E per code length]
  }

  if ((c->field==FieldUniformBLinearE)&&((fx.sphere==NULL)||(fx.Eshear==0.0))) exit(__LINE__,__FILE__,"GCV-04 ERROR: the linear E is defined for case sdp only");
  if ((c->field==FieldUniform)&&(fx.Eshear!=0.0)) exit(__LINE__,__FILE__,"GCV-04 ERROR: an E gradient needs FieldUniformBLinearE");

  double B[3],gB[3][3];
  AnalyticB(fx.x0,B,gB);
  fx.Bref=sqrt(B[0]*B[0]+B[1]*B[1]+B[2]*B[2]);
  fx.vpar0=c->vpar0*fx.vperp0;
  fx.mu=fx.m*fx.vperp0*fx.vperp0/(2.0*fx.Bref);   // mu = m v_perp0^2 / (2 |B(x0)|)
}

//------------------------------------------------------------------------------------------------------
// Requested resolution: (sqrt(3)+0.1) h as GCV-01/srcFastWave -> the 16h cube is refined once (8 blocks, cells h).
double LocalResolution(double *x) {
  return (sqrt(3.0)+0.1)*GCV04::fx.h;
}

double localTimeStep(int spec,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *startNode) {
  return GCV04::fx.dt;
}

//------------------------------------------------------------------------------------------------------
// Write the analytic static field into every allocated centre/corner node of every allocated block (README 5.3):
//   B -> both centre buffers (CurrentBOffset, PrevBOffset);  E -> both corner levels (CurrentEOffset,
//   OffsetE_HalfTimeStep).  Node positions: centre (i+1/2) dx, corner i dx from the block's xmin, i over the ghost range.
enum class FieldWrite {All, Electric, BoundaryMagnetic};

void WriteFields(FieldWrite mode=FieldWrite::All) {
  using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
  using namespace GCV04;

  const bool rotating=fx.c->field==FieldRotating;
  const double phaseStep=fx.rotationRate*fx.dt;
  long int nCenter=0,nCorner=0;

  for (cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::Mesh::mesh->BranchBottomNodeList;node!=NULL;node=node->nextBranchBottomNode) if (node->block!=NULL) {
    double dx[3];
    for (int d=0;d<3;d++) dx[d]=(node->xmax[d]-node->xmin[d])/((d==0) ? _BLOCK_CELLS_X_ : ((d==1) ? _BLOCK_CELLS_Y_ : _BLOCK_CELLS_Z_));

    if (mode!=FieldWrite::Electric)
    for (int k=-_GHOST_CELLS_Z_;k<_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++) for (int j=-_GHOST_CELLS_Y_;j<_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++) for (int i=-_GHOST_CELLS_X_;i<_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
      PIC::Mesh::cDataCenterNode *center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      if (center==NULL) continue;

      double x[3]={node->xmin[0]+(i+0.5)*dx[0],node->xmin[1]+(j+0.5)*dx[1],node->xmin[2]+(k+0.5)*dx[2]},B[3],gB[3][3];
      if (mode==FieldWrite::BoundaryMagnetic) {
        bool physicalBoundary=false;
        for (int d=0;d<3;++d) physicalBoundary|=(x[d]<=fx.lo[d]+fx.h || x[d]>=fx.hi[d]-fx.h);
        if (!physicalBoundary) continue;
      }
      AnalyticB(x,B,gB);

      char *offset=center->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
      double *Bcur=(double*)(offset+CurrentBOffset),*Bprev=(double*)(offset+PrevBOffset);
      Bcur[BxOffsetIndex]=B[0],Bcur[ByOffsetIndex]=B[1],Bcur[BzOffsetIndex]=B[2];
      if (mode==FieldWrite::All) {
        if (rotating) {
          Bprev[BxOffsetIndex]=fx.B0*std::cos(fx.rotationPhase-phaseStep);
          Bprev[ByOffsetIndex]=fx.B0*std::sin(fx.rotationPhase-phaseStep);
          Bprev[BzOffsetIndex]=0.0;
          if (RotatingHistoryFault==HistoryFault::Reversed || RotatingHistoryFault==HistoryFault::Zero) {
            const double factor=RotatingHistoryFault==HistoryFault::Reversed ? -1.0 : 0.0;
            for (int d=0;d<3;++d) Bprev[d]=factor*Bcur[d];
          }
          if (RotatingHistoryFault==HistoryFault::Swapped)
            for (int d=0;d<3;++d) std::swap(Bcur[d],Bprev[d]);
        }
        else Bprev[BxOffsetIndex]=B[0],Bprev[ByOffsetIndex]=B[1],Bprev[BzOffsetIndex]=B[2];
      }
      nCenter++;
    }

    if (mode!=FieldWrite::BoundaryMagnetic)
    for (int k=-_GHOST_CELLS_Z_;k<=_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++) for (int j=-_GHOST_CELLS_Y_;j<=_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++) for (int i=-_GHOST_CELLS_X_;i<=_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
      PIC::Mesh::cDataCornerNode *corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
      if (corner==NULL) continue;

      // E at the corner's own position (AnalyticE returns fx.E itself for every case but sdp)
      double x[3]={node->xmin[0]+i*dx[0],node->xmin[1]+j*dx[1],node->xmin[2]+k*dx[2]},E[3];
      AnalyticE(x,E);

      char *offset=corner->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
      double *Ecur=(double*)(offset+CurrentEOffset),*Ehalf=(double*)(offset+OffsetE_HalfTimeStep);
      Ecur[ExOffsetIndex]=E[0],Ecur[EyOffsetIndex]=E[1],Ecur[EzOffsetIndex]=E[2];
      if (rotating) {
        // The exact interval average at fixed corner produces the
        // intended Faraday increment without a midpoint forcing error.
        const double mid=fx.rotationPhase+0.5*phaseStep;
        const double sinc=std::sin(0.5*phaseStep)/(0.5*phaseStep);
        E[2]=fx.rotationRate*fx.B0*sinc*(std::cos(mid)*x[0]+std::sin(mid)*x[1]);
      }
      Ehalf[ExOffsetIndex]=E[0],Ehalf[EyOffsetIndex]=E[1],Ehalf[EzOffsetIndex]=E[2];
      nCorner++;
    }
  }

  if ((mode!=FieldWrite::Electric && nCenter==0)||(mode!=FieldWrite::BoundaryMagnetic && nCorner==0))
    exit(__LINE__,__FILE__,"GCV-04 ERROR: no requested field node was written");
}

// ECSIM SetIC callback used by the production Init_IC()
void SetIC() {WriteFields();}

void CheckRotatingMagneticBuffers(bool record=true) {
  using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
  using namespace GCV04;
  const double phases[2]={fx.rotationPhase,fx.rotationPhase-fx.rotationRate*fx.dt};
  const int offsets[2]={CurrentBOffset,PrevBOffset};
  double error=0.0;
  for (auto* node=PIC::Mesh::mesh->BranchBottomNodeList;node;node=node->nextBranchBottomNode) if (node->block) {
    for (int k=-_GHOST_CELLS_Z_;k<_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;++k)
      for (int j=-_GHOST_CELLS_Y_;j<_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;++j)
        for (int i=-_GHOST_CELLS_X_;i<_BLOCK_CELLS_X_+_GHOST_CELLS_X_;++i) {
          auto* center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
          if (!center) continue;
          const auto* data=center->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
          for (int level=0;level<2;++level) {
            const auto* B=reinterpret_cast<const double*>(data+offsets[level]);
            const double dx=B[BxOffsetIndex]/fx.B0-std::cos(phases[level]);
            const double dy=B[ByOffsetIndex]/fx.B0-std::sin(phases[level]);
            if (!std::isfinite(dx) || !std::isfinite(dy) || B[BzOffsetIndex]!=0.0)
              exit(__LINE__,__FILE__,"GCV-17 invalid planar magnetic buffer");
            error=std::max(error,std::hypot(dx,dy));
          }
        }
  }
  if (error>1.0e-12) exit(__LINE__,__FILE__,"GCV-17 magnetic buffers differ from the prescribed Faraday history");
  if (record) fprintf(RotatingTrace,"B %d %.17e\n",CurrentStep,error);
}

#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
void ObserveRotatingTransport(bool predictor,const double x[3],const double B[3],
    const double gradB[3][3],const double* En,const double E[3],const double rate[3],const double velocity[3]) {
  using namespace GCV04;
  if (!En) exit(__LINE__,__FILE__,"GCV-17 requires polarization");
  fprintf(RotatingTrace,"R %d %d",CurrentStep,static_cast<int>(predictor));
  const double length=fx.vperp0/fx.rotationRate;
  const double electric=fx.B0*fx.vperp0;
  for (int d=0;d<3;++d) fprintf(RotatingTrace," %.17e",x[d]/length);
  for (int d=0;d<3;++d) fprintf(RotatingTrace," %.17e",B[d]/fx.B0);
  for (int d=0;d<3;++d) for (int j=0;j<3;++j) fprintf(RotatingTrace," %.17e",gradB[d][j]*length/fx.B0);
  for (int d=0;d<3;++d) fprintf(RotatingTrace," %.17e",En[d]/electric);
  for (int d=0;d<3;++d) fprintf(RotatingTrace," %.17e",E[d]/electric);
  for (int d=0;d<3;++d) fprintf(RotatingTrace," %.17e",rate[d]/fx.rotationRate);
  for (int d=0;d<3;++d) fprintf(RotatingTrace," %.17e",velocity[d]/fx.vperp0);
  fprintf(RotatingTrace,"\n");
}

void RecordMovingMoment() {
  using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
  using namespace GCV04;
  const double width=fx.h*length_conv;
  const double volume=width*width*width;
  const double momentUnit=Units::MuToGaussian(Units::ActiveParticleUnits())*fx.m*fx.vperp0*fx.vperp0/fx.B0;
  double moving[3]={0.0,0.0,0.0};
  double fieldWork=0.0;
  for (auto* node:Magnetization::GetHalo().PhysicalBlocks()) {
    for (int k=0;k<_BLOCK_CELLS_Z_;++k) for (int j=0;j<_BLOCK_CELLS_Y_;++j) for (int i=0;i<_BLOCK_CELLS_X_;++i) {
      auto* center=node->block->GetCenterNode(_getCenterNodeLocalNumber(i,j,k));
      const double* moment=Magnetization::MomentSlot(center);
      for (int d=0;d<3;++d) moving[d]+=moment[3+d]*volume/momentUnit;
      // The marker's whole current stencil is interior. The half-open
      // corner sets sum each owner once, and the unused upper faces
      // have zero magnetization current.
      auto* corner=node->block->GetCornerNode(_getCornerNodeLocalNumber(i,j,k));
      const auto* data=corner->GetAssociatedDataBufferPointer();
      const auto* E=reinterpret_cast<const double*>(data+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+OffsetE_HalfTimeStep);
      const auto* J=reinterpret_cast<const double*>(data+Magnetization::CornerCurrentOffset);
      fieldWork-=fx.dt*E_conv*(E[ExOffsetIndex]*J[0]+E[EyOffsetIndex]*J[1]+E[EzOffsetIndex]*J[2])
          *volume/(momentUnit*fx.B0*B_conv);
    }
  }
  fprintf(RotatingTrace,"M %d %.17e %.17e %.17e %.17e\n",CurrentStep,moving[0],moving[1],moving[2],fieldWork);
}
#endif

//------------------------------------------------------------------------------------------------------
// Geometry check (README 5.2): every allocated block of the tree has 8^3 cells of size h (|dx-h| <= 1e-12 h) and lies
// inside [lo,hi]; 8 blocks in total.
bool CheckGeometry(int &nBlocks) {
  const int nCell[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
  if ((nCell[0]!=8)||(nCell[1]!=8)||(nCell[2]!=8)) exit(__LINE__,__FILE__,"GCV-04 ERROR: BlockCells must be 8,8,8");

  nBlocks=0;
  for (cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::Mesh::mesh->BranchBottomNodeList;node!=NULL;node=node->nextBranchBottomNode) {
    nBlocks++;
    for (int d=0;d<3;d++) {
      double dx=(node->xmax[d]-node->xmin[d])/nCell[d];
      if (fabs(dx-GCV04::fx.h)>1.0e-12*GCV04::fx.h) exit(__LINE__,__FILE__,"GCV-04 ERROR: the cell size differs from h");
      if ((node->xmin[d]<GCV04::fx.lo[d]-1.0e-9*GCV04::fx.h)||(node->xmax[d]>GCV04::fx.hi[d]+1.0e-9*GCV04::fx.h)) exit(__LINE__,__FILE__,"GCV-04 ERROR: a block lies outside the box");
    }
  }

  if (nBlocks!=8) exit(__LINE__,__FILE__,"GCV-04 ERROR: expected 8 blocks (2 per direction)");
  return true;
}

//------------------------------------------------------------------------------------------------------
// Read-back of the stored field at x0 with the existing production accessors (ECSIM::GetMagneticField and
// GetMagneticFieldGradient read the CurrentBOffset buffer; GetElectricField reads CurrentEOffset).  Fixture check
// (README 12.0, I7): (a),(b) must reproduce the analytic field to round-off; (c),(d) report the O(h^2) difference.
// FieldReadBackAt(): the same at the point xp (case s: also at the sphere centre, README A2.12.0).
void FieldReadBackAt(const double *xp,double *Bi,double gBi[3][3],double *Ei,int &owner) {
  double x[3]={xp[0],xp[1],xp[2]};   // the accessors take a non-const position
  for (int d=0;d<3;d++) Bi[d]=0.0,Ei[d]=0.0;
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) gBi[i][j]=0.0;
  owner=-1;

  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::Mesh::mesh->findTreeNode(x);
  double buf[16];
  for (int i=0;i<16;i++) buf[i]=0.0;

  if ((node!=NULL)&&(node->Thread==PIC::ThisThread)&&(node->block!=NULL)) {
    double g9[9];
    PIC::FieldSolver::Electromagnetic::ECSIM::GetMagneticField(buf,x,node);
    PIC::FieldSolver::Electromagnetic::ECSIM::GetMagneticFieldGradient(g9,x,node);
    PIC::FieldSolver::Electromagnetic::ECSIM::GetElectricField(buf+3,x,node);
    // g9[3*j+i] = d B_j / d x_i  ->  gradB[i][j]
    for (int i=0;i<3;i++) for (int j=0;j<3;j++) buf[6+3*i+j]=g9[3*j+i];
    buf[15]=PIC::ThisThread+1;
  }

  double res[16];
  MPI_Allreduce(buf,res,16,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  for (int d=0;d<3;d++) Bi[d]=res[d],Ei[d]=res[3+d];
  for (int i=0;i<3;i++) for (int j=0;j<3;j++) gBi[i][j]=res[6+3*i+j];
  owner=(int)res[15]-1;
}

void FieldReadBack(double *Bi,double gBi[3][3],double *Ei,int &owner) {
  FieldReadBackAt(GCV04::fx.x0,Bi,gBi,Ei,owner);
}

//------------------------------------------------------------------------------------------------------
// Case s (README addendum A2): the absorbing internal sphere.
//
// AbsorbingSphereInteraction() is the ParticleSphereInteraction of the registered sphere: the application's
// boundary condition (absorption, as srcConstFieldBC's ParticleSphereInteraction_Absorb).  The production
// GCImplicitBodyContact() calls it with the contact point x (on the sphere), the
// velocity v of the tested segment, dt, the block of x and the sphere; it returns _PARTICLE_DELETED_ON_THE_FACE_
// and the production deletes the marker.  The callback only records its arguments (no physics).
int AbsorbingSphereInteraction(int spec,long int ptr,double *x,double *v,double &dtTotal,void *NodeDataPointer,void *SphereDataPointer) {
  using namespace GCV04;
  (void)ptr;

  if (nCallbackLocal<nCallbackRecordMax) {
    double *r=CallbackRecord[nCallbackLocal];
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>*)NodeDataPointer;
    bool inBox=(node!=NULL);

    if (inBox) for (int d=0;d<3;d++) if ((x[d]<node->xmin[d])||(x[d]>node->xmax[d])) inBox=false;

    for (int i=0;i<nCallbackRecordLength;i++) r[i]=0.0;
    r[0]=CurrentStep;
    for (int d=0;d<3;d++) r[1+d]=x[d],r[4+d]=v[d];
    r[7]=dtTotal;
    r[8]=spec;
    r[9]=(node!=NULL) ? 1.0 : 0.0;
    r[10]=inBox ? 1.0 : 0.0;
    r[11]=(SphereDataPointer==(void*)Sphere) ? 1.0 : 0.0;
    r[12]=PIC::ThisThread;
    r[13]=((node!=NULL)&&(node->Thread==PIC::ThisThread)) ? 1.0 : 0.0;
  }

  nCallbackLocal++;
  return _PARTICLE_DELETED_ON_THE_FACE_;
}

// Register the sphere of the case with the production internal-boundary machinery.  Must precede mesh->init().
// The surface mesh (8 x 16 elements) only sizes the sampling buffers of the sphere, which are not used.
void RegisterSphere() {
  using namespace GCV04;

  cInternalSphericalData::SetGeneralSurfaceMeshParameters(8,16);
  PIC::BC::InternalBoundary::Sphere::Init();

  cInternalBoundaryConditionsDescriptor d=PIC::BC::InternalBoundary::Sphere::RegisterInternalSphere();
  Sphere=(cInternalSphericalData*)d.BoundaryElement;
  if (Sphere==NULL) exit(__LINE__,__FILE__,"GCV-04 ERROR: the sphere was not registered");

  Sphere->SetSphereGeometricalParameters(fx.sc,fx.sR);
  Sphere->ParticleSphereInteraction=AbsorbingSphereInteraction;
  Sphere->InjectionRate=NULL;
  Sphere->InjectionBoundaryCondition=NULL;
  Sphere->localResolution=NULL;   // no mesh refinement at the sphere: the mesh stays the 8 uniform blocks
}

// sphere.json (rank 0): capability, sphere, field read-back at the centre, the callback records of all processes.
// Collective: every process must call it.
void WriteSphereJson(const char *status,int lostStep,const double *Bc,const double *Ec,int ownerC) {
  using namespace GCV04;
  namespace Loss=PIC::FieldSolver::Electromagnetic::ECSIM::SurfaceLoss;
  const int L=nCallbackRecordMax*nCallbackRecordLength;
  int nLocal=nCallbackLocal;
  std::vector<int> nAll(PIC::nTotalThreads,0);
  std::vector<double> buf(L,0.0),all((size_t)L*PIC::nTotalThreads,0.0);

  for (int i=0;i<std::min(nCallbackLocal,nCallbackRecordMax);i++) for (int j=0;j<nCallbackRecordLength;j++) buf[i*nCallbackRecordLength+j]=CallbackRecord[i][j];

  MPI_Gather(&nLocal,1,MPI_INT,nAll.data(),1,MPI_INT,0,MPI_GLOBAL_COMMUNICATOR);
  MPI_Gather(buf.data(),L,MPI_DOUBLE,all.data(),L,MPI_DOUBLE,0,MPI_GLOBAL_COMMUNICATOR);

  // The one-marker prescribed sphere fixture reads the same rank-local
  // ledgers maintained by the production step/mover. A miss has zero loss.
  double localLoss[2][2][6]={},loss[2][2][6]={};
  const Loss::Report* reports[2]={&Loss::StepReport(),&Loss::CumulativeReport()};
  for (int report=0;report<2;++report) for (int stage=0;stage<2;++stage) {
    const auto& b=reports[report]->stages[stage];
    auto& row=localLoss[report][stage];
    row[0]=static_cast<double>(b.absorbed);
    row[1]=b.charge;
    row[2]=b.energy;
    for (int d=0;d<3;++d) row[3+d]=b.momentum[d];
  }
  MPI_Reduce(localLoss,loss,24,MPI_DOUBLE,MPI_SUM,0,MPI_GLOBAL_COMMUNICATOR);

  if (PIC::ThisThread!=0) return;

  char fname[4096];
  snprintf(fname,sizeof(fname),"%s/sphere.json",OutDir.c_str());
  FILE *f=fopen(fname,"w");
  if (f==NULL) exit(__LINE__,__FILE__,"GCV-04 ERROR: cannot open sphere.json");

  int nTotal=0;
  for (int t=0;t<PIC::nTotalThreads;t++) nTotal+=nAll[t];

  fprintf(f,"{\n  \"test\": \"GCV-04\",\n  \"addendum\": \"A2\",\n  \"case\": \"%s\",\n",fx.c->name);
  fprintf(f,"  \"capability\": {\"available\": %s, \"branch\": \"%s\", \"_INTERNAL_BOUNDARY_MODE_\": %d, \"_INTERNAL_BOUNDARY_MODE_ON_\": %d, \"_CUDA_MODE_\": %d, \"_OFF_\": %d, \"_TARGET_ID_\": %d, \"_TARGET_NONE__ID_\": %d},\n",
    SphereCapability ? "true" : "false",SphereBranch,_INTERNAL_BOUNDARY_MODE_,_INTERNAL_BOUNDARY_MODE_ON_,_CUDA_MODE_,_OFF_,_TARGET_ID_(_TARGET_),_TARGET_NONE__ID_);
  fprintf(f,"  \"sphere_registered\": %s,\n  \"n_internal_boundaries\": %d,\n",(Sphere!=NULL) ? "true" : "false",(int)PIC::Mesh::mesh->InternalBoundaryList.size());
  fprintf(f,"  \"sphere_center\": [%.17e, %.17e, %.17e],\n  \"sphere_radius\": %.17e,\n",fx.sc[0],fx.sc[1],fx.sc[2],fx.sR);
  fprintf(f,"  \"e1\": [%.17e, %.17e, %.17e],\n  \"g\": [%.17e, %.17e, %.17e],\n  \"Eshear\": %.17e,\n",fx.e1[0],fx.e1[1],fx.e1[2],fx.g[0],fx.g[1],fx.g[2],fx.Eshear);
  fprintf(f,"  \"field_check_center_B_interp\": [%.17e, %.17e, %.17e],\n",Bc[0],Bc[1],Bc[2]);
  fprintf(f,"  \"field_check_center_E_interp\": [%.17e, %.17e, %.17e],\n",Ec[0],Ec[1],Ec[2]);
  fprintf(f,"  \"field_check_center_owner_rank\": %d,\n",ownerC);
  fprintf(f,"  \"callback_return_code\": %d,\n  \"code_left_domain\": %d,\n  \"code_motion_finished\": %d,\n",
    _PARTICLE_DELETED_ON_THE_FACE_,_PARTICLE_LEFT_THE_DOMAIN_,_PARTICLE_MOTION_FINISHED_);
  fprintf(f,"  \"driver_status\": \"%s\",\n  \"absorbed_step\": %d,\n  \"callback_count\": %d,\n",status,
    (strcmp(status,"absorbed")==0) ? lostStep : -1,nTotal);
  fprintf(f,"  \"callbacks\": [");

  bool first=true;
  for (int t=0;t<PIC::nTotalThreads;t++) for (int i=0;i<std::min(nAll[t],nCallbackRecordMax);i++) {
    const double *r=all.data()+(size_t)t*L+i*nCallbackRecordLength;
    fprintf(f,"%s\n    {\"step\": %d, \"x\": [%.17e, %.17e, %.17e], \"v\": [%.17e, %.17e, %.17e], \"dt\": %.17e, \"spec\": %d, "
      "\"node_found\": %d, \"x_in_node_box\": %d, \"sphere_pointer_ok\": %d, \"rank\": %d, \"node_is_local\": %d}",first ? "" : ",",
      (int)r[0],r[1],r[2],r[3],r[4],r[5],r[6],r[7],(int)r[8],(int)r[9],(int)r[10],(int)r[11],(int)r[12],(int)r[13]);
    first=false;
  }

  fprintf(f,"\n  ],\n  \"surface_loss\": {\n");
  for (int report=0;report<2;++report) {
    fprintf(f,"    \"%s\": [",report==0 ? "step" : "cumulative");
    for (int stage=0;stage<2;++stage) {
      const auto& row=loss[report][stage];
      fprintf(f,"%s[%.0f,%.17e,%.17e,%.17e,%.17e,%.17e]",stage ? ", " : "",row[0],row[1],row[2],row[3],row[4],row[5]);
    }
    fprintf(f,"]%s\n",report==0 ? "," : "");
  }
  fprintf(f,"  }\n}\n");
  fclose(f);
}

// case s that this build cannot run: minimal meta.json + sphere.json (capability.available=false) -> SKIPPED
void WriteSphereSkipped() {
  using namespace GCV04;
  if (PIC::ThisThread!=0) return;

  char fname[4096];
  snprintf(fname,sizeof(fname),"%s/meta.json",OutDir.c_str());
  FILE *f=fopen(fname,"w");
  if (f==NULL) exit(__LINE__,__FILE__,"GCV-04 ERROR: cannot open meta.json");
  fprintf(f,"{\n  \"test\": \"GCV-04\",\n  \"case\": \"%s\",\n  \"level_index\": 0,\n  \"unit_mode\": \"%s\",\n  \"push_path\": \"%s\",\n  \"n_ranks\": %d,\n  \"driver_status\": \"skipped_no_capability\"\n}\n",
    fx.c->name,UnitMode,PushPath.c_str(),PIC::nTotalThreads);
  fclose(f);

  snprintf(fname,sizeof(fname),"%s/sphere.json",OutDir.c_str());
  f=fopen(fname,"w");
  if (f==NULL) exit(__LINE__,__FILE__,"GCV-04 ERROR: cannot open sphere.json");
  fprintf(f,"{\n  \"test\": \"GCV-04\",\n  \"addendum\": \"A2\",\n  \"case\": \"%s\",\n  \"capability\": {\"available\": false, \"branch\": \"%s\", \"_INTERNAL_BOUNDARY_MODE_\": %d, \"_CUDA_MODE_\": %d, \"_TARGET_ID_\": %d, \"_TARGET_NONE__ID_\": %d}\n}\n",
    fx.c->name,"not built: case s needs _INTERNAL_BOUNDARY_MODE_ ON, _CUDA_MODE_ off and no _TARGET_",_INTERNAL_BOUNDARY_MODE_,_CUDA_MODE_,_TARGET_ID_(_TARGET_),_TARGET_NONE__ID_);
  fclose(f);
}

//------------------------------------------------------------------------------------------------------
// The marker: one GC electron at x0 on the process that owns the block of x0
void CreateMarker() {
  namespace PB=PIC::ParticleBuffer;
  using namespace GCV04;

  cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::Mesh::mesh->findTreeNode(fx.x0);
  if (node==NULL) exit(__LINE__,__FILE__,"GCV-04 ERROR: x0 is outside the domain");
  if (node->Thread!=PIC::ThisThread) return;

  double B[3],gB[3][3],b[3],v[3],f=1.0;
  AnalyticB(fx.x0,B,gB);
  for (int d=0;d<3;d++) b[d]=B[d]/fx.Bref,v[d]=fx.vpar0*b[d];
  int spec=eSpec;

  long int ptr=PB::InitiateParticle(fx.x0,v,&f,&spec,NULL,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,(void*)node);
  PB::byte *pd=PB::GetParticleDataPointer(ptr);

  PB::SetVParallel(fx.vpar0,pd);
  PB::SetVNormal(fx.vperp0,pd);                 // = sqrt(2 mu |B(x0)| / m)
  PB::SetMagneticMoment(fx.mu,pd);
  double vdrift[3]={0.0,0.0,0.0};
  PIC::GYROKINETIC::SetV_drift(vdrift,pd);
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
  if (fx.c->field==FieldRotating && !OmitCommittedVelocity) {
    // At phase zero b=e_x and bdot=omega e_y. Use the declared
    // unpolarized startup velocity at the loaded half-time position.
    const double committed[3]={fx.vpar0,fx.rotationRate*fx.x0[0],-fx.vpar0/672.0};
    PIC::GYROKINETIC::Dbdt::CommitGCVelocity(pd,committed);
  }
#endif

  if ((PB::GetVParallel(pd)!=fx.vpar0)||(PB::GetMagneticMoment(pd)!=fx.mu)||(PB::GetI(pd)!=eSpec)) {
    exit(__LINE__,__FILE__,"GCV-04 ERROR: particle state read-back mismatch");
  }
}

#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
void RoundTripRotatingMarker() {
  namespace PB=PIC::ParticleBuffer;
  namespace Dbdt=PIC::GYROKINETIC::Dbdt;
  auto markerCell=[]() -> long int& {
    long int* found=nullptr;
    for (int ib=0;ib<PIC::DomainBlockDecomposition::nLocalBlocks;++ib) {
      auto* block=PIC::DomainBlockDecomposition::BlockTable[ib]->block;
      if (!block) continue;
      for (int cell=0;cell<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;++cell) {
        long int& head=block->FirstCellParticleTable[cell];
        if (head==-1) continue;
        if (found || PB::GetNext(head)!=-1) exit(__LINE__,__FILE__,"GCV-17 restart found multiple markers");
        found=&head;
      }
    }
    if (!found) exit(__LINE__,__FILE__,"GCV-17 restart found no marker");
    return *found;
  };
  const std::string filename=GCV04::OutDir+"/gcv17-particle.restart";
  PIC::Restart::SaveParticleData(filename.c_str());
  long int& head=markerCell();
  double before[3],after[3];
  Dbdt::ReadCommittedGCVelocity(PB::GetParticleDataPointer(head),before);
  PB::DeleteParticle(head,head);
  PIC::Restart::ReadParticleData(filename.c_str());
  Dbdt::ReadCommittedGCVelocity(PB::GetParticleDataPointer(markerCell()),after);
  if (std::memcmp(before,after,sizeof(before))!=0)
    exit(__LINE__,__FILE__,"GCV-17 restart changed the committed GC velocity");
  // A particle checkpoint does not restore field history. This prescribed
  // fixture retains the analytic buffers and verifies their ordered time
  // levels independently of the particle file before explicitly rearming.
  if (GCV04::UnprovenRestartHistory) {
    Dbdt::InvalidateMagneticHistory();  // same history reset as field initialization
    Dbdt::DeclareMagneticHistory(GCV04::fx.dt);
  }
  if (!GCV04::OmitRestartHistory) {
    CheckRotatingMagneticBuffers(false);
    Dbdt::RestorePrescribedMagneticHistory(GCV04::fx.dt);
  }
  printf("GCV-17: native particle restart retained the committed GC velocity at step %d\n",GCV04::CurrentStep);
}
#endif

//------------------------------------------------------------------------------------------------------
// One production push of every local GC marker followed by the particle-list update of the ECSIM mover loop
// (pic_mover.cpp, MoveParticles(), MPI-only path: the moved particles are linked into tempParticleMovingListTable of
// their new block by the push; FirstCellParticleTable <- tempParticleMovingListTable, temp <- -1 for the local blocks
// and the boundary-layer blocks of the other processes).  Returns the max push return code on this process (-100: none).
int PushDirect() {
  int code=-100;
  std::vector<std::pair<long int,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR>*> > todo;

  for (int ib=0;ib<PIC::DomainBlockDecomposition::nLocalBlocks;ib++) {
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[ib];
    if (node->block==NULL) continue;

    long int *FirstCellParticleTable=node->block->FirstCellParticleTable;
    for (int i=0;i<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;i++) {
      // detach the cell list as the production mpi_move_block() does (head <- next) before the push relinks the particle
      while (FirstCellParticleTable[i]!=-1) {
        long int ptr=FirstCellParticleTable[i];
        FirstCellParticleTable[i]=PIC::ParticleBuffer::GetNext(ptr);
        todo.push_back(std::make_pair(ptr,node));
      }
    }
  }

  for (auto &t : todo) {
    int s=PIC::ParticleBuffer::GetI(t.first);
    if ((s!=GCV04::eSpec)||(PIC::GYROKINETIC::IsGuidingCenterSpecies(s)==false)) exit(__LINE__,__FILE__,"GCV-04 ERROR: a non-GC particle in the domain");

    int c=PIC::GYROKINETIC::Mover_ECSIM_Implicit(t.first,PIC::FieldSolver::Electromagnetic::ECSIM::dtTotal,t.second);
    if (c>code) code=c;
  }

  // list update (production MoveParticles(), MPI-only)
  for (int thread=0;thread<PIC::Mesh::mesh->nTotalThreads;thread++) {
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=(thread==PIC::Mesh::mesh->ThisThread) ?
      PIC::Mesh::mesh->ParallelNodesDistributionList[PIC::Mesh::mesh->ThisThread] : PIC::Mesh::mesh->DomainBoundaryLayerNodesList[thread];

    for (;node!=NULL;node=node->nextNodeThisThread) {
      PIC::Mesh::cDataBlockAMR *block=node->block;
      if (block==NULL) continue;

      for (int i=0;i<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;i++) {
        if (block->FirstCellParticleTable[i]!=-1) exit(__LINE__,__FILE__,"GCV-04 ERROR: a cell list was not emptied by the sweep");
        block->FirstCellParticleTable[i]=block->tempParticleMovingListTable[i];
        block->tempParticleMovingListTable[i]=-1;
      }
    }
  }

  return code;
}

//------------------------------------------------------------------------------------------------------
// Gather the marker state to rank 0.  row: k t x y z vpar mu Vx Vy Vz vdx vdy vdz vnormal rank code count
void GatherState(int k,int code,double *row) {
  namespace PB=PIC::ParticleBuffer;
  double buf[17],res[17];
  for (int i=0;i<17;i++) buf[i]=0.0;
  int count=0;

  for (int ib=0;ib<PIC::DomainBlockDecomposition::nLocalBlocks;ib++) {
    cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[ib];
    if (node->block==NULL) continue;

    for (int i=0;i<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;i++) for (long int ptr=node->block->FirstCellParticleTable[i];ptr!=-1;ptr=PB::GetNext(ptr)) {
      PB::byte *pd=PB::GetParticleDataPointer(ptr);
      count++;
      if (count>1) continue;

      double *x=PB::GetX(pd),*V=PB::GetV(pd),*vd=PIC::GYROKINETIC::GetV_drift(pd);
      for (int d=0;d<3;d++) buf[2+d]=x[d],buf[7+d]=V[d],buf[10+d]=vd[d];
      buf[5]=PB::GetVParallel(pd);
      buf[6]=PB::GetMagneticMoment(pd);
      buf[13]=PB::GetVNormal(pd);
      buf[14]=PIC::ThisThread;
    }
  }

  buf[16]=count;
  MPI_Allreduce(buf,res,17,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
  int cmax;
  MPI_Allreduce(&code,&cmax,1,MPI_INT,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);

  for (int i=0;i<17;i++) row[i]=res[i];
  row[0]=k;
  row[1]=k*GCV04::fx.dt;
  row[15]=cmax;
}

void WriteRow(FILE *f,const double *row) {
  fprintf(f,"%d %.17e",(int)row[0],row[1]);
  for (int i=2;i<14;i++) fprintf(f," %.17e",row[i]);
  fprintf(f," %d %d %d\n",(int)row[14],(int)row[15],(int)row[16]);
}

//------------------------------------------------------------------------------------------------------
void WriteMeta(const char *status,int lostStep,int nBlocks,const double *Bi,const double gBi[3][3],const double *Ei,int fieldOwner) {
  using namespace GCV04;
  if (PIC::ThisThread!=0) return;

  char fname[4096];
  snprintf(fname,sizeof(fname),"%s/meta.json",OutDir.c_str());
  FILE *f=fopen(fname,"w");
  if (f==NULL) exit(__LINE__,__FILE__,"GCV-04 ERROR: cannot open meta.json");

  auto v3=[f](const char *name,const double *a,bool comma=true) {
    fprintf(f,"  \"%s\": [%.17e, %.17e, %.17e]%s\n",name,a[0],a[1],a[2],comma ? "," : "");
  };

  double Ba[3],gBa[3][3];
  AnalyticB(fx.x0,Ba,gBa);

  fprintf(f,"{\n  \"test\": \"GCV-04\",\n  \"case\": \"%s\",\n  \"level_index\": %d,\n  \"unit_mode\": \"%s\",\n",fx.c->name,fx.level,UnitMode);
  fprintf(f,"  \"field\": \"%s\",\n  \"push_path\": \"%s\",\n  \"n_ranks\": %d,\n",FieldName[fx.c->field],PushPath.c_str(),PIC::nTotalThreads);
  fprintf(f,"  \"q_SI\": %.17e,\n  \"m_SI\": %.17e,\n  \"q\": %.17e,\n  \"m\": %.17e,\n",fx.qSI,fx.mSI,fx.q,fx.m);
  fprintf(f,"  \"B0\": %.17e,\n  \"vperp0\": %.17e,\n  \"Omega0\": %.17e,\n  \"rho0\": %.17e,\n",fx.B0,fx.vperp0,fx.Omega0,fx.rho0);
  fprintf(f,"  \"h\": %.17e,\n  \"dt\": %.17e,\n  \"dtTotal\": %.17e,\n  \"theta\": %.17e,\n",fx.h,fx.dt,
    PIC::FieldSolver::Electromagnetic::ECSIM::dtTotal,PIC::FieldSolver::Electromagnetic::ECSIM::theta);
  fprintf(f,"  \"light_speed_code\": %.17e,\n",PIC::FieldSolver::Electromagnetic::ECSIM::LightSpeed);
#if defined(_PIC_GC_BM_PAIR_MODE_) && defined(_PIC_GC_BM_PAIR_MODE__S2_CENTRE_) && _PIC_GC_BM_PAIR_MODE_ == _PIC_GC_BM_PAIR_MODE__S2_CENTRE_
  fprintf(f,"  \"magnetic_pair\": \"s2\",\n");
#else
  fprintf(f,"  \"magnetic_pair\": \"phase1\",\n");
#endif
  fprintf(f,"  \"L\": %.17e,\n  \"R0\": %.17e,\n  \"omega_b\": %.17e,\n  \"Epar\": %.17e,\n",fx.L,fx.R0,fx.omega_b,fx.Epar);
  v3("b",fx.b); v3("n",fx.n); v3("E",fx.E); v3("lo",fx.lo); v3("hi",fx.hi); v3("x0",fx.x0);
  fprintf(f,"  \"axis\": [%.17e, %.17e],\n",fx.axis[0],fx.axis[1]);
  fprintf(f,"  \"vpar0\": %.17e,\n  \"mu\": %.17e,\n  \"Bref\": %.17e,\n  \"nsteps\": %d,\n",fx.vpar0,fx.mu,fx.Bref,fx.nsteps);
  fprintf(f,"  \"x0_cli\": %s,\n",X0Cli ? "true" : "false");

#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
  const picunits::Factors &F=PIC::Units::Factors;
  fprintf(f,"  \"norm_scales_SI\": [%.17e, %.17e, %.17e],\n",NormLengthSI,NormSpeedSI,NormMassSI);
  fprintf(f,"  \"factors\": {\"Si2NoL\": %.17e, \"Si2NoV\": %.17e, \"Si2NoB\": %.17e, \"Si2NoE\": %.17e, \"Si2NoT\": %.17e, \"Si2NoM\": %.17e, \"Si2NoQ\": %.17e},\n",
    F.Si2NoL,F.Si2NoV,F.Si2NoB,F.Si2NoE,F.Si2NoT,F.Si2NoM,F.Si2NoQ);
#else
  fprintf(f,"  \"factors\": {\"Si2NoL\": 1.0, \"Si2NoV\": 1.0, \"Si2NoB\": 1.0, \"Si2NoE\": 1.0, \"Si2NoT\": 1.0, \"Si2NoM\": 1.0, \"Si2NoQ\": 1.0},\n");
#endif

  // fixture read-back of the stored field at x0 (I7)
  v3("field_check_B_interp",Bi); v3("field_check_B_analytic",Ba);
  v3("field_check_E_interp",Ei);
  fprintf(f,"  \"field_check_gradB_interp\": [[%.17e, %.17e, %.17e], [%.17e, %.17e, %.17e], [%.17e, %.17e, %.17e]],\n",
    gBi[0][0],gBi[0][1],gBi[0][2],gBi[1][0],gBi[1][1],gBi[1][2],gBi[2][0],gBi[2][1],gBi[2][2]);
  fprintf(f,"  \"field_check_gradB_analytic\": [[%.17e, %.17e, %.17e], [%.17e, %.17e, %.17e], [%.17e, %.17e, %.17e]],\n",
    gBa[0][0],gBa[0][1],gBa[0][2],gBa[1][0],gBa[1][1],gBa[1][2],gBa[2][0],gBa[2][1],gBa[2][2]);
  fprintf(f,"  \"field_check_owner_rank\": %d,\n",fieldOwner);

  fprintf(f,"  \"polarization_enabled\": %s,\n",PIC::GYROKINETIC::Implicit::PolarizationEnabled ? "true" : "false");
  fprintf(f,"  \"gc_coupling_opt_in\": %s,\n",PIC::FieldSolver::Electromagnetic::ECSIM::AllowExperimentalGuidingCenterCoupling ? "true" : "false");
  fprintf(f,"  \"electron_spec\": %d,\n  \"electron_is_gc_species\": %s,\n",eSpec,PIC::GYROKINETIC::IsGuidingCenterSpecies(eSpec) ? "true" : "false");
  fprintf(f,"  \"code_motion_finished\": %d,\n",_PARTICLE_MOTION_FINISHED_);
  fprintf(f,"  \"n_blocks\": %d,\n  \"geometry_ok\": true,\n",nBlocks);
  fprintf(f,"  \"macros\": {\"_PIC_GYROKINETIC_MODEL_MODE_\": %d, \"_USE_MAGNETIC_MOMENT_\": %d, \"_USE_PARTICLE_V_PARALLEL_NORM_\": %d, \"_PIC_FIELD_SOLVER_B_MODE_\": %d, \"_AVX_INSTRUCTIONS_USAGE_MODE_\": %d, \"_COMPILATION_MODE_\": %d, \"_PIC_BC__PERIODIC_MODE_\": %d, \"_PIC_DEBUGGER_MODE_\": %d, \"_PIC_MOVER__MPI_MULTITHREAD_\": %d},\n",
    _PIC_GYROKINETIC_MODEL_MODE_,_USE_MAGNETIC_MOMENT_,_USE_PARTICLE_V_PARALLEL_NORM_,_PIC_FIELD_SOLVER_B_MODE_,_AVX_INSTRUCTIONS_USAGE_MODE_,_COMPILATION_MODE_,_PIC_BC__PERIODIC_MODE_,_PIC_DEBUGGER_MODE_,_PIC_MOVER__MPI_MULTITHREAD_);
  fprintf(f,"  \"rnd_seed\": 100,\n  \"lost_step\": %d,\n  \"driver_status\": \"%s\"\n}\n",lostStep,status);
  fclose(f);
}

//======================================================================================================
int main(int argc,char **argv) {
  PIC::InitMPI();

  for (int i=1;i<argc;i++) {
    if ((strcmp(argv[i],"-out")==0)&&(i+1<argc)) GCV04::OutDir=argv[++i];
    else if ((strcmp(argv[i],"-case")==0)&&(i+1<argc)) GCV04::CaseName=argv[++i];
    else if ((strcmp(argv[i],"-level")==0)&&(i+1<argc)) GCV04::Level=atoi(argv[++i]);
    else if ((strcmp(argv[i],"-push-path")==0)&&(i+1<argc)) GCV04::PushPath=argv[++i];
    else if ((strcmp(argv[i],"-gcv13-norm-scales")==0)&&(i+3<argc)) {
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
      auto scale=[](const char *arg) {
        char *end=nullptr;
        const double value=strtod(arg,&end);
        if (end==arg || *end!='\0' || !(value>0.0) || !std::isfinite(value))
          exit(__LINE__,__FILE__,"GCV-13 ERROR: invalid normalization scale");
        return value;
      };
      GCV04::NormLengthSI=scale(argv[++i]);
      GCV04::NormSpeedSI=scale(argv[++i]);
      GCV04::NormMassSI=scale(argv[++i]);
      if (GCV04::NormSpeedSI!=PIC::FieldSolver::Electromagnetic::ECSIM::Units::LightSpeedSI)
        exit(__LINE__,__FILE__,"GCV-13 ERROR: normalization speed must equal the exact SI speed of light");
#else
      exit(__LINE__,__FILE__,"GCV-13 ERROR: normalization scales require a NORM executable");
#endif
    }
    else if ((strcmp(argv[i],"-x0")==0)&&(i+3<argc)) {
      GCV04::X0Cli=true;
      for (int d=0;d<3;d++) GCV04::X0CliValue[d]=strtod(argv[++i],NULL);
    }
    else if (strcmp(argv[i],"-gcv17-omit-history")==0) GCV04::OmitMagneticHistory=true;
    else if (strcmp(argv[i],"-gcv17-omit-commit")==0) GCV04::OmitCommittedVelocity=true;
    else if (strcmp(argv[i],"-gcv17-restart")==0) GCV04::RestartRotatingMarker=true;
    else if (strcmp(argv[i],"-gcv17-omit-restart-history")==0)
      GCV04::RestartRotatingMarker=GCV04::OmitRestartHistory=true;
    else if (strcmp(argv[i],"-gcv17-unproven-restart-history")==0)
      GCV04::RestartRotatingMarker=GCV04::UnprovenRestartHistory=true;
    else if (strcmp(argv[i],"-gcv17-reverse-history")==0) GCV04::RotatingHistoryFault=GCV04::HistoryFault::Reversed;
    else if (strcmp(argv[i],"-gcv17-zero-history")==0) GCV04::RotatingHistoryFault=GCV04::HistoryFault::Zero;
    else if (strcmp(argv[i],"-gcv17-swap-history")==0) GCV04::RotatingHistoryFault=GCV04::HistoryFault::Swapped;
    else if (strcmp(argv[i],"-gcv17-wrong-history-dt")==0) GCV04::RotatingHistoryFault=GCV04::HistoryFault::WrongInterval;
    else exit(__LINE__,__FILE__,"GCV-04 ERROR: unknown command-line argument");
  }
  if (GCV04::CaseName==NULL) exit(__LINE__,__FILE__,"GCV-04 ERROR: -case is required");
  if ((GCV04::PushPath!="direct")&&(GCV04::PushPath!="moveparticles")) exit(__LINE__,__FILE__,"GCV-04 ERROR: -push-path direct|moveparticles");

#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
  if (strcmp(GCV04::CaseName,"e17")==0)
    PIC::FieldSolver::Electromagnetic::ECSIM::Magnetization::KeepMagnetizationCurrent=true;
#endif
  PIC::Init_BeforeParser();

#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
  PIC::Units::Factors=picunits::build({GCV04::NormLengthSI,GCV04::NormSpeedSI,GCV04::NormMassSI});
#endif

  rnd_seed(100);

  // the fixture needs the species table (available after Init_BeforeParser)
  GCV04::eSpec=_ELECTRON_SPEC_;
  if ((GCV04::eSpec<0)||(GCV04::eSpec>=PIC::nTotalSpecies)) exit(__LINE__,__FILE__,"GCV-04 ERROR: no electron species");
  BuildFixture();
  const bool rotating=GCV04::fx.c->field==GCV04::FieldRotating;
  const auto historyFault=GCV04::RotatingHistoryFault;
  const bool historyControl=GCV04::OmitMagneticHistory || GCV04::OmitCommittedVelocity ||
      GCV04::RestartRotatingMarker || historyFault!=GCV04::HistoryFault::None;
  if (!rotating && historyControl)
    exit(__LINE__,__FILE__,"GCV-17 controls require case e17");
#if _PIC_GC_DBDT_MODE_ != _PIC_GC_DBDT_MODE__LAGGED_
  if (historyControl)
    exit(__LINE__,__FILE__,"GCV-17 history controls require a LAGGED build");
#endif

  // case s (addendum A2): SKIPPED when the build does not contain the production branch; otherwise register the
  // sphere now (every internal surface must be registered before mesh->init())
  if (GCV04::fx.sphere!=NULL) {
    if (GCV04::SphereCapability==false) {
      WriteSphereSkipped();
      if (PIC::ThisThread==0) printf("GCV-04: case=%s SKIPPED: the build does not contain the production branch of case s\n",GCV04::fx.c->name);
      MPI_Finalize();
      return EXIT_SUCCESS;
    }

    RegisterSphere();
  }

  // production mesh: non-periodic box [lo,hi], uniform cells h (always rebuilt; no cached mesh file)
  PIC::Mesh::mesh->AllowBlockAllocation=false;
  PIC::Mesh::mesh->init(GCV04::xmin,GCV04::xmax,LocalResolution);

  if (PIC::Mesh::mesh->ThisThread==0) {
    PIC::Mesh::mesh->buildMesh();
    PIC::Mesh::mesh->saveMeshFile("mesh.msh");
    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  }
  else {
    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
    PIC::Mesh::mesh->readMeshFile("mesh.msh");
  }
  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);

  PIC::Mesh::initCellSamplingDataBuffer();
  PIC::Mesh::mesh->CreateNewParallelDistributionLists();
  PIC::Mesh::mesh->AllowBlockAllocation=true;
  PIC::Mesh::mesh->AllocateTreeBlocks();
  PIC::Mesh::mesh->InitCellMeasure();

  PIC::Init_AfterParser();
  PIC::Mover::Init();

  // GC species: electrons only (H+ is declared, never loaded)
  for (int s=0;s<PIC::nTotalSpecies;s++) PIC::GYROKINETIC::SetGuidingCenterSpecies(s,s==GCV04::eSpec);
  if (PIC::GYROKINETIC::IsGuidingCenterSpecies(GCV04::eSpec)==false) exit(__LINE__,__FILE__,"GCV-04 ERROR: electron GC flag not set");

  PIC::ParticleWeightTimeStep::LocalTimeStep=localTimeStep;
  PIC::ParticleWeightTimeStep::initTimeStep();
  for (int s=0;s<PIC::nTotalSpecies;s++) PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(s,1.0);  // irrelevant for the push

  PIC::DomainBlockDecomposition::UpdateBlockTable();
  PIC::Mesh::mesh->ParallelBlockDataExchange();

  // production ECSIM initial condition: Init_IC() sets dtTotal = GlobalTimeStep[0] and calls SetIC() = WriteFields()
  if (rotating) {
    auto& domain=PIC::FieldSolver::Electromagnetic::DomainBC;
    domain.SetAll(PIC::Mesh::BCTypeDirichlet);
    domain.RecomputeBCType();
  }
  PIC::FieldSolver::Electromagnetic::ECSIM::SetIC=SetIC;
  PIC::FieldSolver::Electromagnetic::ECSIM::Init_IC();
  WriteFields();   // idempotent; no exchange afterwards (the analytic value is already in every allocated node)
  // The direct mover path has no UpdateJMassMatrix. Here the prescribed static
  // electric field supplies E^n at every push, so one copy covers the run.
  PIC::FieldSolver::Electromagnetic::ECSIM::CaptureDepositElectricField();
  if (rotating) {
    GCV04::RotatingTrace=fopen((GCV04::OutDir+"/gcv17.dat").c_str(),"w");
    if (!GCV04::RotatingTrace) exit(__LINE__,__FILE__,"GCV-17 could not open its trace");
    fprintf(GCV04::RotatingTrace,"# GCV-17 %s %d %.17e %.17e %.17e\n",
        GCV04::UnitMode,GCV04::fx.nsteps,GCV04::fx.dt*GCV04::fx.rotationRate,
        GCV04::fx.vperp0,GCV04::fx.vperp0/GCV04::fx.rotationRate);
    // These two controls exercise the production deposit before it can
    // prepare a lag. The independent labelled-buffer check handles the
    // swapped pair, which is finite and cannot be identified by angle alone.
    if (historyFault!=GCV04::HistoryFault::Reversed && historyFault!=GCV04::HistoryFault::Zero)
      CheckRotatingMagneticBuffers();
    if (!GCV04::OmitMagneticHistory) PIC::GYROKINETIC::Dbdt::DeclareMagneticHistory(
        historyFault==GCV04::HistoryFault::WrongInterval ? 2.0*GCV04::fx.dt : GCV04::fx.dt);
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
    PIC::GYROKINETIC::Dbdt::ObserveTransport=ObserveRotatingTransport;
#endif
  }

  if (PIC::FieldSolver::Electromagnetic::ECSIM::dtTotal!=GCV04::fx.dt) exit(__LINE__,__FILE__,"GCV-04 ERROR: ECSIM::dtTotal differs from the fixture dt");
  if (PIC::FieldSolver::Electromagnetic::ECSIM::theta!=0.5) exit(__LINE__,__FILE__,"GCV-04 ERROR: ECSIM::theta != 0.5");

  int nBlocks=0;
  CheckGeometry(nBlocks);

  double Bi[3],gBi[3][3],Ei[3];
  int fieldOwner;
  FieldReadBack(Bi,gBi,Ei,fieldOwner);

  // the GC + ECSIM coupling is guarded (proposal D1).  GCV-04 examines only the push in prescribed fields (no solve,
  // no deposit), so it opts in explicitly, as GCV-01 does; the guard prints its warning if it is consulted.
  PIC::FieldSolver::Electromagnetic::ECSIM::AllowExperimentalGuidingCenterCoupling=true;

  CreateMarker();

  if (PIC::ThisThread==0) {
    printf("GCV-04: case=%s level=%d unit=%s ranks=%d path=%s h=%.17e dt=%.17e nsteps=%d Omega0*dt=%.6e\n",GCV04::fx.c->name,
      GCV04::fx.level,GCV04::UnitMode,PIC::nTotalThreads,GCV04::PushPath.c_str(),GCV04::fx.h,GCV04::fx.dt,GCV04::fx.nsteps,GCV04::fx.Omega0*GCV04::fx.dt);
  }

  FILE *ftraj=NULL;
  if (PIC::ThisThread==0) {
    char fname[4096];
    snprintf(fname,sizeof(fname),"%s/traj.dat",GCV04::OutDir.c_str());
    ftraj=fopen(fname,"w");
    if (ftraj==NULL) exit(__LINE__,__FILE__,"GCV-04 ERROR: cannot open traj.dat");
    fprintf(ftraj,"# GCV-04 trajectory: case=%s level=%d unit=%s ranks=%d path=%s\n",GCV04::fx.c->name,GCV04::fx.level,GCV04::UnitMode,PIC::nTotalThreads,GCV04::PushPath.c_str());
    fprintf(ftraj,"# row k: state after k pushes: X^{k+1/2}, v_par^k, mu; V, v_drift, v_normal committed by push k (k=0: initial)\n");
    fprintf(ftraj,"# columns: k t x y z vpar mu Vx Vy Vz vdx vdy vdz vnormal owner_rank push_code marker_count\n");
  }

  double row[17];
  GatherState(0,-100,row);
  if (PIC::ThisThread==0) WriteRow(ftraj,row);
  if ((int)row[16]!=1) exit(__LINE__,__FILE__,"GCV-04 ERROR: the marker was not created");

  const char *status="complete";
  int lostStep=-1;

  for (int k=1;k<=GCV04::fx.nsteps;k++) {
    int code=-100;

    GCV04::CurrentStep=k;   // case s: the push index recorded by the sphere callback
    if (rotating) {
      using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
      if (GCV04::RestartRotatingMarker && k==GCV04::fx.nsteps/2+1) RoundTripRotatingMarker();
#endif
      GCV04::fx.rotationPhase=(k-1)*GCV04::fx.rotationRate*GCV04::fx.dt;
      WriteFields(FieldWrite::Electric);
      UpdateJMassMatrix();
#if _PIC_GC_DBDT_MODE_ == _PIC_GC_DBDT_MODE__LAGGED_
      RecordMovingMoment();
#endif
      UpdateB();
      GCV04::fx.rotationPhase=k*GCV04::fx.rotationRate*GCV04::fx.dt;
      WriteFields(FieldWrite::BoundaryMagnetic);
      Magnetization::SynchronizeBoundedTransportField();
      CheckRotatingMagneticBuffers();
    }
    if (GCV04::fx.sphere) PIC::FieldSolver::Electromagnetic::ECSIM::SurfaceLoss::BeginStep();

    if (GCV04::PushPath=="direct") code=PushDirect();
    else PIC::Mover::MoveParticles();   // non-gated dispatch diagnostic: production ECSIM mover loop

    PIC::Parallel::ExchangeParticleData();

    GatherState(k,code,row);
    if (PIC::ThisThread==0) WriteRow(ftraj,row);

    if ((int)row[16]!=1) {
      status="marker_lost",lostStep=k;

      if (GCV04::fx.sphere!=NULL) {
        // case s: the marker was removed by the sphere when the callback was called (on any process)
        int nLocal=GCV04::nCallbackLocal,nAll=0;
        MPI_Allreduce(&nLocal,&nAll,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
        if (((int)row[16]==0)&&(nAll>0)) status="absorbed";
      }

      break;
    }
  }

  if (PIC::ThisThread==0) fclose(ftraj);
  if (rotating) fclose(GCV04::RotatingTrace);
  WriteMeta(status,lostStep,nBlocks,Bi,gBi,Ei,fieldOwner);

  if (GCV04::fx.sphere!=NULL) {
    // case s: field read-back at the sphere centre (the region of the predictor points) and the callback records
    double Bc[3],gBc[3][3],Ec[3];
    int ownerC;

    FieldReadBackAt(GCV04::fx.sc,Bc,gBc,Ec,ownerC);
    WriteSphereJson(status,lostStep,Bc,Ec,ownerC);

    if (PIC::ThisThread==0) printf("GCV-04: case s: sphere centre=(%.17e,%.17e,%.17e) R=%.17e status=%s step=%d\n",
      GCV04::fx.sc[0],GCV04::fx.sc[1],GCV04::fx.sc[2],GCV04::fx.sR,status,lostStep);
  }

  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  if (PIC::ThisThread==0) printf("GCV-04: driver finished (%s)\n",status);

  MPI_Finalize();
  return EXIT_SUCCESS;
}
