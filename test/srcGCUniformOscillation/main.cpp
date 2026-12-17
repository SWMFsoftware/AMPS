/*
 * GCV-05 / GCV-03 (provisional labels) -- production-path driver for the uniform (k = 0) cold
 * magnetized plasma of guiding-centre (GC) electrons and full-orbit protons, advanced by the full
 * production ECSIM step with the Phase-1 implicit GC coupling (src/pic/gyro/PHASE1_DESIGN.md):
 *   theta = 1/2 field solve (ECSIM::TimeStep) with the GC response deposited by the non-AVX
 *   ECSIM::ProcessCell, the GC push PIC::GYROKINETIC::Mover_ECSIM_Implicit (called by the production
 *   ECSIM mover loops for GC species) and PIC::Mover::Lapenta2017 for the protons.
 *
 * The full test specification (derivation, oracle, criteria, status semantics) is README.md in this
 * directory.  The acceptance criteria were frozen before the first run.
 *
 * What this driver does (thin adapter; no force law, deposition, field update or push is duplicated)
 * -------------------------------------------------------------------------------------------------
 *  - It builds the production periodic mesh (PIC::BC::ExternalBoundary::Periodic), sets a uniform B0
 *    (centre nodes, both B levels) and E = 0 (corner nodes, both E levels), flags the electrons as a GC
 *    species (PIC::GYROKINETIC::SetGuidingCenterSpecies), sets the polarization option
 *    (PIC::GYROKINETIC::Implicit::PolarizationEnabled) and opts in to the experimental GC + ECSIM
 *    coupling (ECSIM::AllowExperimentalGuidingCenterCoupling, proposal D1 run-time guard).
 *  - Quiet start: every cell holds the same regular sub-lattice of N_l^3 markers per species; all GC
 *    electrons carry v_par0 and mu (stored transport velocity V = v_par0 b), all protons carry v_i0.
 *  - It advances the system ONLY through PIC::TimeStep().
 *  - Diagnostics (read-only, rank 0 writes):
 *      gcv05_diag.dat    one row per time level n = 0..n_steps: means and largest deviations of the
 *                        corner E^n, the GC v_par^n and transport velocity V', the ion v^n, E^{n-1+theta},
 *                        B uniformity, particle counts, and the energies ECSIM reports;
 *      gcv05_gcv03.dat   one row per transition n -> n+1 (GCV-03): the current assumed by the field
 *                        solve, J_solve,c = Jhat_c + sum_d M_cd E_conv E^{n+theta}_d, at every real corner c,
 *                        from the Jhat/M deposited for that transition (read from the corner storage
 *                        before the step) and the E^{n+theta} the step produced (read after it).
 *                        For n = 0 the deposit is obtained by one extra call of the production
 *                        ECSIM::UpdateJMassMatrix() before the first PIC::TimeStep() (README section 8;
 *                        ECSIM::TimeStep repeats the identical deposit in its first call).  For n >= 1 it
 *                        is the deposit made at the end of the previous PIC::TimeStep(), unchanged.
 *      gcv05_gcv03_v2.dat (v2 definition, README section 18.2) one row per transition: the push current
 *                        sum_p q w V_bar_p W_c / V deposited per marker with the CIC weights of its deposit
 *                        position, compared with J_solve,c at every real corner (pre-step marker snapshot).
 *      gcv05_code_manifest.txt  the values the executable actually uses (cross-checked by the checker).
 *      gcv05_solver.dat  (README sections 21.4, 21.8; only in builds with the ECSIM linear-solver controls of
 *                        PHASE1B_SOLVER_DESIGN.md section 2) one row per step: the true relative residual of
 *                        the field solve, the number of GMRES calls and iterations, the convergence flag, the
 *                        solve index, the calls at the iteration cap, the preconditioner's min rcond and the
 *                        status, as reported by ECSIM::LinearSolverReport (read-only).
 *
 * v3 solver configuration (README section 21.1): if the parameter file declares the keys
 * solver_preconditioner, solver_max_restarts and solver_residual_policy, the driver sets them, together with
 * solver_tol and solver_max_iter, in the production ECSIM linear-solver settings before the first step and
 * records the values read back in the manifest.  A build without those settings stops with an error (ERROR),
 * it never runs a v3 configuration with the default solver.  Without the keys (v1, v2) the solver settings are
 * left at their production defaults.
 *
 * Inputs: the run-time parameter file gcv05.params (run_gcv05.sh copies gcv05_params_<mode>_<case>.txt),
 * or the file named by the environment variable GCV05_PARAMS.  The SAME file is read by the oracle.
 *
 * Units: those of the build (NORM: normalized; SI: m, s, m/s, m^-3, T, J/T, V/m).  The corner current
 * and the mass matrix are in the Gaussian units of the ECSIM field equations (README section 3.3).
 * Frame: Cartesian frame of the periodic box.  Time: row n of gcv05_diag.dat is the state after n calls
 * of PIC::TimeStep().
 *
 * Failure behaviour: any inconsistency of the fixture or mesh (geometry, counts, missing nodes, flags,
 * non-unique corner indices) stops the run through AMPS exit() with a message; the checker classifies a
 * non-zero exit as ERROR.
 */

#include "pic.h"
#include "constants.h"

#include <cerrno>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <cmath>
#include <map>
#include <unordered_map>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>
#include <iostream>
#include <fstream>
#ifdef AMPS_GCV10_WAVE
#ifndef AMPS_GCV10_PREFLIGHT
#error "AMPS_GCV10_WAVE also requires AMPS_GCV10_PREFLIGHT."
#endif
#include <array>
#include <complex>
#include <limits>
#endif

#include "meshAMRcutcell.h"
#include "cCutBlockSet.h"
#include "meshAMRgeneric.h"

#include "../../srcInterface/LinearSystemCornerNode.h"
#include "linear_solver_wrapper_c.h"

// PIC::GYROKINETIC::Implicit::PolarizationEnabled (Phase-1 option, defined in src/pic/gyro/gyro_mover.cpp)
#include "gyro/gc_implicit_response.h"
#ifdef AMPS_GCV10_PREFLIGHT
#include "ecsim/boundary_diagnostics.h"
#include "ecsim/gc_magnetization.h"
#include <mutex>
#endif

#include "GCUniformOscillation.dfn"

#include "Exosphere.dfn"
#include "Exosphere.h"

//GCV05_ECSIM_SOLVER_API = 1 if the build provides the Phase-1b ECSIM linear-solver controls
//(src/pic/gyro/PHASE1B_SOLVER_DESIGN.md section 2, src/pic/ecsim/README.md section 5: ECSIM::LinearSolverSettings,
//ECSIM::LinearSolverReport).  The test makefile sets it (1 if the build's pic.h declares cLinearSolverSettings,
//else 0; README section 21.8).  0: the driver compiles against a tree without the controls, runs the v1/v2
//configurations unchanged and refuses a v3 configuration (README section 21.1).
//The block marked "SOLVER-API ADAPTER" is the only code that names the API.
#ifndef GCV05_ECSIM_SOLVER_API
#define GCV05_ECSIM_SOLVER_API 0
#endif

#ifdef AMPS_SW1_PURE_ORBIT
// Independent compile-time control. Share the launch and grid setup and
// advance the ordinary GC-disabled production timestep on the same state.
#include "application_screen.h"
#include "fo_sparse_current.h"
#include "fo_configuration_guards.h"
#include "fo_magnetic_diffusion.h"
#include "fo_s1_maxwell.h"
#include "fo_front_wave.h"
#include "fo_current_ledger.h"
#include "fo_loading_refinement.h"
#include "fo_gauss_diagnostic.h"
#include "fo_gauss_projection.h"
#include "fo_gauss_relocation.h"
#include "fo_body_charge.h"
#include "fo_fixed_transport.h"
#include "fo_cell_continuity.h"
#include "fo_face_orbits.h"
#include "fo_charge_cloud.h"
#include "fo_sphere_particles.h"
#include "fo_gauss_pilot.h"
#ifdef AMPS_LINKED_COCHAIN_PUSH
#include "bounded_wind_comparison.h"
#endif
#if defined(AMPS_LINKED_COCHAIN_PUSH) && defined(AMPS_B1_PRESCRIBED_PULSE)
#include "fo_b1_prescribed_pulse.h"
#include "fo_b1_periodic_wave.h"
#endif
int main(int argc,char** argv) {
#if defined(AMPS_LINKED_COCHAIN_PUSH) && defined(AMPS_B1_PRESCRIBED_PULSE)
  if(argc==2 && !std::strcmp(argv[1],"--fo-b1-relocation-routes"))
    return FullOrbitB1Pulse::RunRelocationRoutes();
  if(argc>1 && !std::strcmp(argv[1],"--fo-b1-pulse"))
    return FullOrbitB1Pulse::Run(argc-1,argv+1);
  if(argc>1 && !std::strcmp(argv[1],"--fo-b1-sphere"))
    return FullOrbitB1Pulse::RunSphere(argc-1,argv+1);
  if(argc>1 && !std::strcmp(argv[1],"--fo-b1-loaded"))
    return FullOrbitB1Pulse::RunLoaded(argc-1,argv+1);
  if(argc>1 && !std::strcmp(argv[1],"--fo-b1-cavity"))
    return FullOrbitB1Pulse::RunCavity(argc-1,argv+1);
  if(argc>1 && !std::strcmp(argv[1],"--fo-b1-periodic"))
    return FullOrbitB1Pulse::PeriodicWave::Run(argc-1,argv+1);
#endif
#ifdef AMPS_LINKED_COCHAIN_PUSH
  if (argc>1 && !std::strcmp(argv[1],"--bounded-wind"))
    return BoundedWindComparison::Run(argc-1,argv+1);
#endif
  if (argc>1 && !std::strcmp(argv[1],"--fo-s1-maxwell")) return FullOrbitS1Maxwell::Run(argc,argv);
  if (argc>1 && !std::strcmp(argv[1],"--fo-magnetic-diffusion")) return FullOrbitMagnetic::Run(argc,argv);
  // The magnetic similarity test rescales length, time, E and B explicitly.
  // Historical sparse, wind and ledger fixtures specify their launches in NORM.
  if (_PIC_FIELD_SOLVER_INPUT_UNIT_!=_PIC_FIELD_SOLVER_INPUT_UNIT_NORM_) {
    std::fprintf(stderr,"This full-orbit diagnostic driver requires NORM for this fixture.\n");
    return 2;
  }
  // The guard checks dispatch and the prescribed cold case inspects the
  // first deposited RHS. The ledger advances two normal field/particle
  // steps to measure continuity and work. The wind screen follows the
  // thermal plasma for its configured physical duration.
  if (argc>1 && !std::strcmp(argv[1],"--fo-front-wave")) return FullOrbitTransport::Run(argc,argv);
  if (argc>1 && !std::strcmp(argv[1],"--fo-loading-refinement")) return FullOrbitRefinement::Run(argc,argv);
  if (argc>1 && !std::strcmp(argv[1],"--fo-gauss-deposit")) return FullOrbitGauss::Run(argc,argv);
  if (argc>1 && !std::strcmp(argv[1],"--fo-gauss-pilot")) return FullOrbitGaussPilot::Run(argc,argv);
  if (argc>1 && !std::strcmp(argv[1],"--fo-body-charge")) return FullOrbitBodyCharge::Run(argc,argv);
  if (argc>1 && !std::strcmp(argv[1],"--fo-cell-continuity")) return FullOrbitCellContinuity::Run(argc,argv);
  if (argc>1 && !std::strcmp(argv[1],"--fo-face-orbit")) return FullOrbitFaceOrbits::Run(argc,argv);
  if (argc>1 && !std::strcmp(argv[1],"--fo-charge-cloud")) return FullOrbitChargeCloud::Run(argc,argv);
  if (argc>1 && !std::strcmp(argv[1],"--fo-fixed-transport")) return FullOrbitFixedTransport::Run(argc,argv);
  if (argc>1 && !std::strcmp(argv[1],"--fo-sphere-particles")) return FullOrbitSphereParticles::Run(argc,argv);
  if (argc>1 && !std::strcmp(argv[1],"--fo-gauss-relocation")) return FullOrbitGaussRelocation::Run(argc,argv);
  if (argc>1 && !std::strcmp(argv[1],"--fo-gauss-transaction")) return FullOrbitGaussProjection::Run(argc,argv);
  if (argc>1 && !std::strcmp(argv[1],"--fo-gauss-projection")) return FullOrbitGaussProjection::Run(argc,argv);
  if (argc>1 && !std::strcmp(argv[1],"--fo-current-ledger")) return FullOrbitLedger::Run(argc,argv);
  if (argc>1 && !std::strcmp(argv[1],"--fo-guard")) return FullOrbitGuards::Run(argc,argv);
  if (argc>1 && !std::strcmp(argv[1],"--fo-charge-advection"))
    return FullOrbitSparse::Run(argc,argv);
  return ApplicationScreen::Run(argc,argv);
}
#else
#if _PIC_GYROKINETIC_MODEL_MODE_ != _PIC_MODE_ON_ || _USE_MAGNETIC_MOMENT_ != _PIC_MODE_ON_ || _USE_PARTICLE_V_PARALLEL_NORM_ != _PIC_MODE_ON_
#error "GCV-05: the build must enable _PIC_GYROKINETIC_MODEL_MODE_, _USE_MAGNETIC_MOMENT_ and _USE_PARTICLE_V_PARALLEL_NORM_"
#endif

//energies reported by ECSIM (file-scope globals of src/pic/pic_field_solver_ecsim.cpp; valid on rank 0); information only
extern double TotalParticleEnergy;
extern double TotalWaveEnergy;

//domain limits used by the periodic mesh generator (set from the parameter file before the mesh is built)
double xmin[3]={0.0,0.0,0.0};
double xmax[3]={0.0,0.0,0.0};

namespace GCV05 {

  //---------------------------------------------------------------------------------------------
  //declared run-time inputs (units of the build)
  struct cParams {
    std::string unit_mode,case_label,polarization;
    int n_steps=-1;
    double dt=-1.0;
    double xmin=0.0,xmax=0.0;
    int cells_per_dim=-1;
    int particles_per_cell_dim=-1;
    double lattice_offset_electron[3]={-1,-1,-1},lattice_offset_ion[3]={-1,-1,-1};
    double number_density=-1.0;
    double B0[3]={0.0,0.0,0.0};
    double v_parallel0_electron=0.0;
    double mu_electron=-1.0;
    double v0_ion[3]={0.0,0.0,0.0};
    double solver_tol=-1.0;
    int solver_max_iter=-1;
    // GCV-13 NORM runs declare the identical SI fixture and these base scales.
    bool gcv13_norm=false;
    picunits::NormScalesSI gcv13_scales{};
    //v3 (README section 21.1): optional; all three keys or none
    bool v3_solver=false;
    std::string solver_preconditioner,solver_residual_policy;
    int solver_max_restarts=-1;
#ifdef AMPS_GCV10_PREFLIGHT
    bool thermal=false;
    std::uint64_t thermalSeed=0;
    double thermalFactor[2]={};
#endif
  } P;

  double h=0.0;              //cell size
  double absB0=0.0,b0[3];    //|B0| and b = B0/|B0|
  int iElectron=-1,iIon=-1;  //species indices (charge < 0 and > 0)
  long int nExpectedParticlesPerSpecies=0;
  int nGlobalCorners=0;      //cells_per_dim^3 (real corner nodes of the periodic box)

  void Fatal(int line,const std::string& msg) {
    exit(line,__FILE__,("GCV05: "+msg).c_str());
  }

  //read "key value [value value]" lines; '#' starts a comment; duplicate keys are an error
  void ReadParams(const char* fname) {
    std::ifstream fin(fname);
    if (!fin.good()) Fatal(__LINE__,std::string("cannot open the parameter file ")+fname);

    std::map<std::string,std::vector<std::string> > kv;
    std::string line;

    while (std::getline(fin,line)) {
      size_t c=line.find('#');
      if (c!=std::string::npos) line=line.substr(0,c);
      std::istringstream ss(line);
      std::string key,tok;
      if (!(ss>>key)) continue;
      std::vector<std::string> v;
      while (ss>>tok) v.push_back(tok);
      if (kv.find(key)!=kv.end()) Fatal(__LINE__,"duplicate parameter "+key);
      kv[key]=v;
    }

    auto get=[&](const char* key,size_t n)->const std::vector<std::string>& {
      auto it=kv.find(key);
      if (it==kv.end() || it->second.size()!=n) Fatal(__LINE__,std::string("missing/invalid parameter ")+key);
      return it->second;
    };
    auto num=[&](const std::string& s)->double {
      char *end=NULL;
      errno=0;
      double v=strtod(s.c_str(),&end);
      if (errno!=0 || end==s.c_str() || *end!='\0' || !std::isfinite(v)) Fatal(__LINE__,"cannot parse number '"+s+"'");
      return v;
    };

    P.unit_mode=get("unit_mode",1)[0];
    P.case_label=get("case",1)[0];
#ifdef AMPS_GCV10_PREFLIGHT
    P.thermal=P.case_label=="U";
#ifdef AMPS_GCV10_WAVE
    const bool wave=P.case_label=="W" || P.case_label=="W-db";
    P.thermal=P.thermal || wave;
#endif
    const bool thermalKeys=kv.count("gcv10_thermal_seed") || kv.count("gcv10_temperature_factors");
#ifdef AMPS_GCV10_WAVE
    if (P.thermal!=thermalKeys) Fatal(__LINE__,"thermal inputs must match the declared case");
#else
    if (P.thermal!=thermalKeys) Fatal(__LINE__,"thermal inputs are required only for case U");
#endif
    if (P.thermal) {
      const auto &seed=get("gcv10_thermal_seed",1)[0];
      if (seed.find_first_not_of("0123456789")!=std::string::npos)
        Fatal(__LINE__,"invalid unsigned thermal seed");
      char *tail=nullptr;
      errno=0;
      P.thermalSeed=std::strtoull(seed.c_str(),&tail,10);
      if (errno || tail==seed.c_str() || *tail) Fatal(__LINE__,"invalid unsigned thermal seed");
      const auto &factors=get("gcv10_temperature_factors",2);
      for (int s=0;s<2;++s) {
        P.thermalFactor[s]=num(factors[s]);
#ifdef AMPS_GCV10_WAVE
        // The wave fixture also exposes a zero-temperature, cold
        // eigenmode control. The legacy warm U input still requires T>0.
        if (wave && P.thermalFactor[s]==0.0) continue;
#endif
        if (!(P.thermalFactor[s]>0)) Fatal(__LINE__,"thermal temperature factor must be positive");
      }
    }
#endif
    P.polarization=get("polarization",1)[0];
    P.n_steps=(int)num(get("n_steps",1)[0]);
    P.dt=num(get("dt",1)[0]);
    P.xmin=num(get("xmin",1)[0]);
    P.xmax=num(get("xmax",1)[0]);
    P.cells_per_dim=(int)num(get("cells_per_dim",1)[0]);
    P.particles_per_cell_dim=(int)num(get("particles_per_cell_dim",1)[0]);
    P.number_density=num(get("number_density",1)[0]);
    P.v_parallel0_electron=num(get("v_parallel0_electron",1)[0]);
    P.mu_electron=num(get("mu_electron",1)[0]);
    P.solver_tol=num(get("solver_tol",1)[0]);
    P.solver_max_iter=(int)num(get("solver_max_iter",1)[0]);

    //v3 solver configuration (README section 21.1): the three keys together or none of them
    const int nv3=(int)kv.count("solver_preconditioner")+(int)kv.count("solver_max_restarts")+(int)kv.count("solver_residual_policy");
    if (nv3!=0 && nv3!=3) Fatal(__LINE__,"solver_preconditioner, solver_max_restarts and solver_residual_policy must be declared together");
    if (nv3==3) {
      P.v3_solver=true;
      P.solver_preconditioner=get("solver_preconditioner",1)[0];
      P.solver_residual_policy=get("solver_residual_policy",1)[0];
      P.solver_max_restarts=(int)num(get("solver_max_restarts",1)[0]);
      if (P.solver_preconditioner!="None" && P.solver_preconditioner!="BlockJacobiMass" && P.solver_preconditioner!="BlockJacobiFull") Fatal(__LINE__,"unknown solver_preconditioner "+P.solver_preconditioner);
      if (P.solver_residual_policy!="Report" && P.solver_residual_policy!="Warn" && P.solver_residual_policy!="Error") Fatal(__LINE__,"unknown solver_residual_policy "+P.solver_residual_policy);
      if (P.solver_max_restarts<0) Fatal(__LINE__,"solver_max_restarts must be >= 0");
    }

    for (int d=0;d<3;d++) {
      P.lattice_offset_electron[d]=num(get("lattice_offset_electron",3)[d]);
      P.lattice_offset_ion[d]=num(get("lattice_offset_ion",3)[d]);
      P.B0[d]=num(get("B0",3)[d]);
      P.v0_ion[d]=num(get("v0_ion",3)[d]);
      if (!(P.lattice_offset_electron[d]>0.0 && P.lattice_offset_electron[d]<1.0 &&
            P.lattice_offset_ion[d]>0.0 && P.lattice_offset_ion[d]<1.0)) Fatal(__LINE__,"lattice offsets must be in (0,1)");
    }

    if (P.n_steps<1 || !(P.dt>0.0) || !(P.xmax>P.xmin) || P.cells_per_dim<1 || P.particles_per_cell_dim<1 ||
        !(P.number_density>0.0) || !(P.mu_electron>=0.0) || !(P.solver_tol>0.0) || P.solver_max_iter<1) Fatal(__LINE__,"invalid parameter values");
    if (P.polarization!="on" && P.polarization!="off") Fatal(__LINE__,"polarization must be 'on' or 'off'");

#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
    if (P.unit_mode!="NORM") Fatal(__LINE__,"the executable is built with _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_ but the parameter file declares "+P.unit_mode);
#elif _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_SI_
    if (P.unit_mode!="SI") Fatal(__LINE__,"the executable is built with _PIC_FIELD_SOLVER_INPUT_UNIT_SI_ but the parameter file declares "+P.unit_mode);
#else
#error "GCV05: unknown _PIC_FIELD_SOLVER_INPUT_UNIT_"
#endif

    if (kv.count("gcv13_norm_scales")) {
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
      const auto& values=get("gcv13_norm_scales",3);
      P.gcv13_scales={num(values[0]),num(values[1]),num(values[2])};
      if (!(P.gcv13_scales.lSI_m>0.0 && P.gcv13_scales.mSI_kg>0.0) ||
          P.gcv13_scales.uSI_mps!=PIC::FieldSolver::Electromagnetic::ECSIM::Units::LightSpeedSI)
        Fatal(__LINE__,"GCV-13 requires positive length and mass scales and the exact SI speed of light");
      P.gcv13_norm=true;
      PIC::Units::Factors=picunits::build(P.gcv13_scales);
      const auto& f=PIC::Units::Factors;
      const double length=P.gcv13_scales.lSI_m;
      const double speed=P.gcv13_scales.uSI_mps;
      P.xmin=picunits::si2no_L(P.xmin,f);
      P.xmax=picunits::si2no_L(P.xmax,f);
      P.dt=picunits::si2no_t(P.dt,f);
      // Preserve marker count w = n*h^3/Nppc as h changes from metres
      // to code units. The scale for mu follows mu*B = energy.
      P.number_density*=length*length*length;
      P.mu_electron*=f.No2SiB/(P.gcv13_scales.mSI_kg*speed*speed);
      P.v_parallel0_electron=picunits::si2no_v(P.v_parallel0_electron,f);
      for(int d=0;d<3;++d) {
        P.B0[d]=picunits::si2no_B(P.B0[d],f);
        P.v0_ion[d]=picunits::si2no_v(P.v0_ion[d],f);
      }
#else
      Fatal(__LINE__,"GCV-13 normalization scales require a NORM executable");
#endif
    }

    h=(P.xmax-P.xmin)/P.cells_per_dim;
    absB0=sqrt(P.B0[0]*P.B0[0]+P.B0[1]*P.B0[1]+P.B0[2]*P.B0[2]);
    if (!(absB0>0.0)) Fatal(__LINE__,"|B0| must be positive");
    for (int d=0;d<3;d++) b0[d]=P.B0[d]/absB0;
    nGlobalCorners=P.cells_per_dim*P.cells_per_dim*P.cells_per_dim;
  }

#ifdef AMPS_GCV10_PREFLIGHT
  int GlobalCornerIndex(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node,int i,int j,int k);
#endif

  //---------------------------------------------------------------------------------------------
  //'ghost' blocks of the periodic boundary conditions are the blocks at the boundary of the extended domain
  bool IsPeriodicGhostBlock(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
    for (int iface=0;iface<6;iface++) if (node->GetNeibFace(iface,0,0,PIC::Mesh::mesh)==NULL) return true;
    return false;
  }

#ifdef AMPS_GCV10_WAVE
#include "gcv10_wave_seed.h"
#endif

  //the periodic mesh generator makes 4 blocks per direction in the extended domain, i.e. 2x2x2 real blocks
  //of _BLOCK_CELLS_^3 cells with cell size h (as test/srcECSIMUniformOscillation; verified in CheckMesh())
  double LocalResolution(double *x) {
    return 1.05*sqrt(3.0)*h;
  }

  double LocalTimeStep(int spec,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *startNode) {
    return P.dt;
  }

  void CheckMesh() {
    int nRealLocal=0,nRealGlobal=0,nBadLocal=0,nBadGlobal=0;
    const int nCell[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL || IsPeriodicGhostBlock(node)) continue;
      nRealLocal++;

      for (int d=0;d<3;d++) {
        double dxBlock=(node->xmax[d]-node->xmin[d])/nCell[d];
        if (fabs(dxBlock-h)>1.0e-12*h) nBadLocal++;
        if (node->xmin[d]<P.xmin-1.0e-12*h || node->xmax[d]>P.xmax+1.0e-12*h) nBadLocal++;
      }
    }

    MPI_Allreduce(&nRealLocal,&nRealGlobal,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(&nBadLocal,&nBadGlobal,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);

    const int nExpectedBlocks=(P.cells_per_dim/_BLOCK_CELLS_X_)*(P.cells_per_dim/_BLOCK_CELLS_Y_)*(P.cells_per_dim/_BLOCK_CELLS_Z_);

    if (nRealGlobal!=nExpectedBlocks || nBadGlobal!=0 ||
        P.cells_per_dim%_BLOCK_CELLS_X_!=0 || P.cells_per_dim%_BLOCK_CELLS_Y_!=0 || P.cells_per_dim%_BLOCK_CELLS_Z_!=0) {
      char msg[400];
      sprintf(msg,"the generated mesh is not the declared one: real blocks=%i (expected %i), inconsistent block geometries=%i",
          nRealGlobal,nExpectedBlocks,nBadGlobal);
      Fatal(__LINE__,msg);
    }
  }

  //---------------------------------------------------------------------------------------------
  //initial fields: E=0 at every corner node (both levels), B=B0 at every centre node (both levels), all allocated
  //nodes of the local blocks including ghost cells (a uniform state is its own periodic image)
  void SetIC() {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL) continue;

      for (int k=-_GHOST_CELLS_Z_;k<=_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++) for (int j=-_GHOST_CELLS_Y_;j<=_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++) for (int i=-_GHOST_CELLS_X_;i<=_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
        PIC::Mesh::cDataCornerNode *CornerNode=node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(i,j,k));
        if (CornerNode==NULL) continue;

        char *offset=CornerNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
#ifdef AMPS_GCV10_WAVE
        if (WaveSeed::Enabled()) {
          WaveSeed::SetCorner(offset,GlobalCornerIndex(node,i,j,k));
          continue;
        }
#endif
        for (int d=0;d<3;d++) {
          ((double*)(offset+CurrentEOffset))[d]=0.0;
          ((double*)(offset+OffsetE_HalfTimeStep))[d]=0.0;
        }
      }

      for (int k=-_GHOST_CELLS_Z_;k<_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++) for (int j=-_GHOST_CELLS_Y_;j<_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++) for (int i=-_GHOST_CELLS_X_;i<_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
        PIC::Mesh::cDataCenterNode *CenterNode=node->block->GetCenterNode(PIC::Mesh::mesh->getCenterNodeLocalNumber(i,j,k));
        if (CenterNode==NULL) continue;

        char *offset=CenterNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
#ifdef AMPS_GCV10_WAVE
        if (WaveSeed::Enabled()) {
          WaveSeed::SetCentre(offset,GlobalCornerIndex(node,i,j,k));
          continue;
        }
#endif
        double *Bc=(double*)(offset+CurrentBOffset),*Bp=(double*)(offset+PrevBOffset);
        Bc[BxOffsetIndex]=P.B0[0],Bc[ByOffsetIndex]=P.B0[1],Bc[BzOffsetIndex]=P.B0[2];
        Bp[BxOffsetIndex]=P.B0[0],Bp[ByOffsetIndex]=P.B0[1],Bp[BzOffsetIndex]=P.B0[2];
      }
    }

    PIC::BC::ExternalBoundary::UpdateData();
  }

  //---------------------------------------------------------------------------------------------
  //code-unit mass of a species (the mover/deposit convention of PHASE1_DESIGN.md section 6)
  double CodeMass(int spec) {
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
    return picunits::si2no_m(PIC::MolecularData::GetMass(spec),PIC::Units::Factors);
#else
    return PIC::MolecularData::GetMass(spec);
#endif
  }

#ifdef AMPS_GCV10_PREFLIGHT
#include "gcv10_thermal_load.h"
#endif

  //---------------------------------------------------------------------------------------------
  //quiet start: in every cell of every real block, N_l^3 markers per species at
  //   x_d = x_cell_min_d + h*(i_d + f_d)/N_l,  i_d = 0..N_l-1,  f_d = lattice offset of the species.
  //GC electrons: V = v_par0 b (stored transport velocity), v_par = v_par0, mu, v_drift = 0,
  //v_normal = sqrt(2 mu |B0|/m) (diagnostic slot).  Ions: v = v0_ion.  Weight w = n h^3/N_l^3 (global).
  long int PrepopulateDomain() {
    namespace PB=PIC::ParticleBuffer;
    const int nCell[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
    const int Nl=P.particles_per_cell_dim;
    const double vperp=sqrt(2.0*P.mu_electron*absB0/CodeMass(iElectron));
    long int nLocal=0,nGlobal=0;

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL || node->Thread!=PIC::ThisThread || IsPeriodicGhostBlock(node)) continue;

      for (int kc=0;kc<nCell[2];kc++) for (int jc=0;jc<nCell[1];jc++) for (int ic=0;ic<nCell[0];ic++) {
        const int ind[3]={ic,jc,kc};

        for (int s=0;s<2;s++) {
          int spec=(s==0) ? iElectron : iIon;
          const double *f=(s==0) ? P.lattice_offset_electron : P.lattice_offset_ion;

          for (int c=0;c<Nl;c++) for (int b=0;b<Nl;b++) for (int a=0;a<Nl;a++) {
            const int sub[3]={a,b,c};
            double x[3],vp[3];
            double vpar=P.v_parallel0_electron,mu=P.mu_electron,normal=vperp;

            for (int d=0;d<3;d++) {
              x[d]=node->xmin[d]+h*(ind[d]+(sub[d]+f[d])/Nl);
              vp[d]=(s==0) ? P.v_parallel0_electron*b0[d] : P.v0_ion[d];
            }

#ifdef AMPS_GCV10_PREFLIGHT
            if (P.thermal) {
              const std::uint64_t cell=GlobalCornerIndex(node,ic,jc,kc);
              const std::uint64_t n=P.cells_per_dim, nl=Nl;
              const auto key=(cell+s*n*n*n)*nl*nl*nl+a+nl*(b+nl*c);
              const double temperature=P.thermalFactor[s]*P.mu_electron*absB0;
              const double mass=CodeMass(spec);
              EnergyThermal::Load(P.thermalSeed,key,s==0,temperature,mass,absB0,b0,vp,vpar,mu,normal);
            }
#endif

#ifdef AMPS_GCV10_WAVE
            const bool seededIon=(s==1 && WaveSeed::Enabled());
            const int waveCell=seededIon ? GlobalCornerIndex(node,ic,jc,kc) : 0;
            const int waveSite=a+Nl*(b+Nl*c);
            if (seededIon) WaveSeed::SeedIonVelocity(waveCell,waveSite,vp);
#endif
            long int ptr=PB::InitiateParticle(x,vp,NULL,&spec,NULL,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,(void*)node);
#ifdef AMPS_GCV10_WAVE
            if (seededIon) WaveSeed::TagIon(ptr,waveCell,waveSite);
#endif

            if (s==0) {
              PB::byte *pd=PB::GetParticleDataPointer(ptr);
              double vdrift[3]={0.0,0.0,0.0};

              PB::SetVParallel(vpar,pd);
              PB::SetVNormal(normal,pd);
              PB::SetMagneticMoment(mu,pd);
              PIC::GYROKINETIC::SetV_drift(vdrift,pd);

              if (PB::GetVParallel(pd)!=vpar || PB::GetMagneticMoment(pd)!=mu) {
                Fatal(__LINE__,"GC marker state read-back mismatch");
              }
            }

            nLocal++;
          }
        }
      }
    }

    MPI_Allreduce(&nLocal,&nGlobal,1,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    return nGlobal;
  }

  //---------------------------------------------------------------------------------------------
  //global lattice index (0..cells_per_dim-1 per axis) of local corner (i,j,k) of a real block
  int GlobalCornerIndex(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node,int i,int j,int k) {
    const int ind[3]={i,j,k};
    int g[3];
    for (int d=0;d<3;d++) {
      long int t=lround((node->xmin[d]+ind[d]*h-P.xmin)/h);
      g[d]=(int)(((t%P.cells_per_dim)+P.cells_per_dim)%P.cells_per_dim);
    }
    return g[0]+P.cells_per_dim*(g[1]+P.cells_per_dim*g[2]);
  }

  //---------------------------------------------------------------------------------------------
  //GCV-03 adapter: snapshot of the deposited Jhat and mass matrix M at the real corners of this rank
  //(each real corner once: local i,j,k in [0,_BLOCK_CELLS_) of a real block), and the evaluation of the
  //current assumed by the field solve with the E^{n+theta} that the following step produced.
  //Mass-matrix layout (pic_field_solver_ecsim.cpp: computeMassMatrixOffsetTable, ProcessCell IndexMatrix):
  //block n = ii+3*jj+9*kk couples the corner to its neighbour at offset (a[ii],a[jj],a[kk]), a={0,-1,1};
  //element [9*n+3*r+c] is the coefficient of E_c of that neighbour in row r of the corner equation.
  struct cCornerSnapshot {
    int g;              //global lattice index
    int gx,gy,gz;
    double J[3];        //Jhat (Gaussian)
    double M[243];      //mass matrix (Gaussian, multiplies E_conv*E_code)
  };
  std::vector<cCornerSnapshot> Snapshot;

  void TakeSnapshot() {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
    Snapshot.clear();

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL || node->Thread!=PIC::ThisThread || IsPeriodicGhostBlock(node)) continue;

      for (int k=0;k<_BLOCK_CELLS_Z_;k++) for (int j=0;j<_BLOCK_CELLS_Y_;j++) for (int i=0;i<_BLOCK_CELLS_X_;i++) {
        PIC::Mesh::cDataCornerNode *CornerNode=node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(i,j,k));
        if (CornerNode==NULL) Fatal(__LINE__,"missing corner node in a real block");

        double *base=(double*)(CornerNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset);
        cCornerSnapshot s;

        s.g=GlobalCornerIndex(node,i,j,k);
        s.gx=s.g%P.cells_per_dim;
        s.gy=(s.g/P.cells_per_dim)%P.cells_per_dim;
        s.gz=s.g/(P.cells_per_dim*P.cells_per_dim);
        for (int d=0;d<3;d++) s.J[d]=base[JxOffsetIndex+d];
        for (int l=0;l<243;l++) s.M[l]=base[MassMatrixOffsetIndex+l];
        Snapshot.push_back(s);
      }
    }
  }

  //all real-corner values of the E level at byte offset EOffset, gathered on every rank, indexed by the
  //global lattice index; every index must be filled exactly once
  void GatherCornerE(int EOffset,std::vector<double>& Eglobal) {
    std::vector<double> loc;   //g, Ex, Ey, Ez

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL || node->Thread!=PIC::ThisThread || IsPeriodicGhostBlock(node)) continue;

      for (int k=0;k<_BLOCK_CELLS_Z_;k++) for (int j=0;j<_BLOCK_CELLS_Y_;j++) for (int i=0;i<_BLOCK_CELLS_X_;i++) {
        PIC::Mesh::cDataCornerNode *CornerNode=node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(i,j,k));
        if (CornerNode==NULL) Fatal(__LINE__,"missing corner node in a real block");
        double *E=(double*)(CornerNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+EOffset);

        loc.push_back(GlobalCornerIndex(node,i,j,k));
        for (int d=0;d<3;d++) loc.push_back(E[d]);
      }
    }

    int nloc=(int)loc.size();
    std::vector<int> counts(PIC::nTotalThreads),displs(PIC::nTotalThreads,0);
    MPI_Allgather(&nloc,1,MPI_INT,counts.data(),1,MPI_INT,MPI_GLOBAL_COMMUNICATOR);
    int ntot=0;
    for (int r=0;r<PIC::nTotalThreads;r++) displs[r]=ntot,ntot+=counts[r];
    std::vector<double> all(ntot);
    MPI_Allgatherv(loc.data(),nloc,MPI_DOUBLE,all.data(),counts.data(),displs.data(),MPI_DOUBLE,MPI_GLOBAL_COMMUNICATOR);

    if (ntot!=4*nGlobalCorners) Fatal(__LINE__,"the real corners do not tile the periodic lattice");
    Eglobal.assign(3*nGlobalCorners,0.0);
    std::vector<int> filled(nGlobalCorners,0);

    for (int l=0;l<ntot;l+=4) {
      int g=(int)all[l];
      if (g<0 || g>=nGlobalCorners || filled[g]++!=0) Fatal(__LINE__,"non-unique global corner index");
      for (int d=0;d<3;d++) Eglobal[3*g+d]=all[l+1+d];
    }
  }

  //GCV-03 row of transition n -> n+1: statistics over all real corners of
  //   J_solve,c = Jhat_c + E_conv * sum_{blocks} M_c E^{n+theta}_{neighbour}
  //   Jhat_c, (E_conv * M E^{n+theta})_c, K_c = sum_blocks M_c (uniform-field response, 3x3, Gaussian)
  FILE *fgcv03=NULL;
  std::vector<double> JsolveGlobal;   //J_solve,c of the last WriteGCV03Row(), 3 per global corner (Gaussian)

  void WriteGCV03Row(int n) {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
    std::vector<double> Eth;
    GatherCornerE(OffsetE_HalfTimeStep,Eth);

    const int a[3]={0,-1,1};
    const int Nc=P.cells_per_dim;
    // sums: 0-2 J_solve, 3-5 Jhat, 6-8 E_conv*M E, 9-17 K, 18 count
    double sum[19],sumG[19];
    for (int l=0;l<19;l++) sum[l]=0.0;
    std::vector<double> Js(3*Snapshot.size()),Ks(9*Snapshot.size()),Jh(3*Snapshot.size());

    for (size_t ic=0;ic<Snapshot.size();ic++) {
      const cCornerSnapshot &s=Snapshot[ic];
      double ME[3]={0.0,0.0,0.0},K[9];
      for (int l=0;l<9;l++) K[l]=0.0;

      for (int kk=0;kk<3;kk++) for (int jj=0;jj<3;jj++) for (int ii=0;ii<3;ii++) {
        const int nb=ii+3*jj+9*kk;
        const int gx=((s.gx+a[ii])%Nc+Nc)%Nc,gy=((s.gy+a[jj])%Nc+Nc)%Nc,gz=((s.gz+a[kk])%Nc+Nc)%Nc;
        const double *E=&Eth[3*(gx+Nc*(gy+Nc*gz))];

        for (int r=0;r<3;r++) for (int c=0;c<3;c++) {
          ME[r]+=s.M[9*nb+3*r+c]*E[c];
          K[3*r+c]+=s.M[9*nb+3*r+c];
        }
      }

      for (int d=0;d<3;d++) {
        Js[3*ic+d]=s.J[d]+E_conv*ME[d];
        Jh[3*ic+d]=s.J[d];
        sum[d]+=Js[3*ic+d];
        sum[3+d]+=s.J[d];
        sum[6+d]+=E_conv*ME[d];
      }
      for (int l=0;l<9;l++) Ks[9*ic+l]=K[l],sum[9+l]+=K[l];
      sum[18]+=1.0;
    }

    MPI_Allreduce(sum,sumG,19,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    if ((int)sumG[18]!=nGlobalCorners) Fatal(__LINE__,"GCV-03: the snapshot does not cover all real corners");

    double mean[18];
    for (int l=0;l<18;l++) mean[l]=sumG[l]/sumG[18];

    //largest deviations from the means: J_solve, Jhat (vector norms), K (Frobenius)
    double dev[3]={0.0,0.0,0.0},devG[3];
    for (size_t ic=0;ic<Snapshot.size();ic++) {
      double t0=0.0,t1=0.0,t2=0.0;
      for (int d=0;d<3;d++) t0+=pow(Js[3*ic+d]-mean[d],2),t1+=pow(Jh[3*ic+d]-mean[3+d],2);
      for (int l=0;l<9;l++) t2+=pow(Ks[9*ic+l]-mean[9+l],2);
      dev[0]=std::max(dev[0],sqrt(t0));
      dev[1]=std::max(dev[1],sqrt(t1));
      dev[2]=std::max(dev[2],sqrt(t2));
    }
    MPI_Allreduce(dev,devG,3,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);

    //v2 (README section 18): J_solve at every real corner, indexed by the global lattice index, on every rank
    {
      std::vector<double> loc(3*nGlobalCorners,0.0);
      for (size_t ic=0;ic<Snapshot.size();ic++) for (int d=0;d<3;d++) loc[3*Snapshot[ic].g+d]=Js[3*ic+d];
      JsolveGlobal.assign(3*nGlobalCorners,0.0);
      MPI_Allreduce(loc.data(),JsolveGlobal.data(),3*nGlobalCorners,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    }

    if (PIC::ThisThread==0) {
      fprintf(fgcv03,"%d",n);
      for (int l=0;l<3;l++) fprintf(fgcv03," %.17e",mean[l]);
      fprintf(fgcv03," %.17e",devG[0]);
      for (int l=3;l<9;l++) fprintf(fgcv03," %.17e",mean[l]);
      fprintf(fgcv03," %.17e",devG[1]);
      for (int l=9;l<18;l++) fprintf(fgcv03," %.17e",mean[l]);
      fprintf(fgcv03," %.17e\n",devG[2]);
      fflush(fgcv03);
    }
  }


  //---------------------------------------------------------------------------------------------
  //GCV-03 v2 adapter (README section 18.2; PHASE1_DESIGN.md section 5 GCV-03 row): the current implied by the
  //push, deposited per marker with the CIC weights of the deposit position, compared with J_solve at every
  //real corner.  Per marker (species s, weight w = GlobalParticleWeight*IndividualStatWeightCorrection):
  //   GC electron: V_bar_p = V'_p - (v_par,p^{n+1} - v_par_bar,p) h_p,  v_par_bar,p = (v_par,p^n + v_par,p^{n+1})/2,
  //                h_p = B*/B*par of the push: B^n and grad B^n at X^{n+1/2} from the production L1 accessor
  //                GetGCMagneticFieldAndGradient (buffer CurrentBOffset before the step = PrevBOffset in the push),
  //                geometry from the shared kernel ComputeLocalGeometry, B* = B + (m v_par^n/q) curl b
  //                (README section 19: amendment of the v2 adapter after its shakedown; it replaces b0);
  //                deposit position X^{n+1/2} = X^{n+3/2} - dt V'_p;
  //   ion:         v_bar_p = (v_p^n + v_p^{n+1})/2;   deposit position x^n = x^{n+1} - dt v_p^{n+1};
  //   J_push,c = sum_p q_G w length_conv V_bar_p W_c(X_p)/(h length_conv)^3,  W_c trilinear CIC in the cell of
  //   X_p (global lattice coordinates, periodic), q_G = si2no_q(q) (NORM) or q charge_conv (SI) -- the charge,
  //   velocity and volume conversions of ProcessCell.
  //The pre-step state (v_par^n, v^n and the deposit position) is taken from a snapshot of all markers made
  //before the step; each marker after the step is paired with the snapshot record of the same species whose
  //position is nearest (minimum image) to its reconstructed deposit position.  The markers sit on distinct
  //lattice sites h/N_l apart, so the pairing is unique as long as the reconstruction error is < h/(4 N_l);
  //the largest pairing distance is reported (it is round-off if the stored V' is the transport velocity).
  const int NREC=11;                    //doubles per snapshot record
  std::vector<double> MarkerSnapshot;   //NREC doubles per marker: spec, x[3], v_par (electrons), v[3] (ions), h[3] (electrons)
  std::unordered_map<long long,std::vector<int> > MarkerHash;
  FILE *fgcv03v2=NULL;

  long long MarkerHashKey(int spec,const double *x) {
    const int Nq=P.cells_per_dim*P.particles_per_cell_dim;
    const double hq=h/P.particles_per_cell_dim;
    long long key=spec;
    for (int d=0;d<3;d++) {
      long long q=(long long)floor((x[d]-P.xmin)/hq);
      q=((q%Nq)+Nq)%Nq;
      key=key*Nq+q;
    }
    return key;
  }

  //wrap a position into the periodic box [xmin,xmax)
  void WrapPosition(double *x) {
    const double L=P.xmax-P.xmin;
    for (int d=0;d<3;d++) {
      double u=(x[d]-P.xmin)/L;
      x[d]=P.xmin+L*(u-floor(u));
    }
  }

  //code-unit charge of a species (the mover/deposit convention of PHASE1_DESIGN.md section 6)
  double CodeCharge(int spec) {
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
    return picunits::si2no_q(PIC::MolecularData::GetElectricCharge(spec),PIC::Units::Factors);
#else
    return PIC::MolecularData::GetElectricCharge(spec);
#endif
  }

  void TakeMarkerSnapshot() {
    namespace PB=PIC::ParticleBuffer;
    namespace GCI=PIC::GYROKINETIC::Implicit;
    std::vector<double> loc;
    const double qe=CodeCharge(iElectron),me=CodeMass(iElectron);

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL || node->Thread!=PIC::ThisThread || IsPeriodicGhostBlock(node)) continue;

      for (int ic=0;ic<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;ic++) {
        for (long int ptr=node->block->FirstCellParticleTable[ic];ptr!=-1;ptr=PB::GetNext(ptr)) {
          PB::byte *pd=PB::GetParticleDataPointer(ptr);
          int spec=PB::GetI(pd);
          double x[3],v[3];
          PB::GetX(x,pd);
          PB::GetV(v,pd);
          loc.push_back(spec);
          for (int d=0;d<3;d++) loc.push_back(x[d]);
          const double vpar=(spec==iElectron) ? PB::GetVParallel(pd) : 0.0;
          loc.push_back(vpar);
          for (int d=0;d<3;d++) loc.push_back(v[d]);

          //h = B*/B*par at the deposit position (GC electrons); B^n is CurrentBOffset now and PrevBOffset in the push
          double hp[3]={0.0,0.0,0.0};
          if (spec==iElectron) {
            double B[3],gradB[3][3];
            GCI::cLocalGeometry geo;
            PIC::FieldSolver::Electromagnetic::ECSIM::GetGCMagneticFieldAndGradient(B,gradB,x,node,PIC::FieldSolver::Electromagnetic::ECSIM::CurrentBOffset);
            if (GCI::ComputeLocalGeometry(B,gradB,geo)!=GCI::Status::Success) Fatal(__LINE__,"v2 adapter: invalid local B geometry");
            double Bs[3],Bsp=0.0;
            for (int d=0;d<3;d++) Bs[d]=B[d]+(me*vpar/qe)*geo.curl_b[d];
            for (int d=0;d<3;d++) Bsp+=geo.b[d]*Bs[d];
            if (!(Bsp>0.0)) Fatal(__LINE__,"v2 adapter: B*par <= 0");
            for (int d=0;d<3;d++) hp[d]=Bs[d]/Bsp;
          }
          for (int d=0;d<3;d++) loc.push_back(hp[d]);
        }
      }
    }

    int nloc=(int)loc.size();
    std::vector<int> counts(PIC::nTotalThreads),displs(PIC::nTotalThreads,0);
    MPI_Allgather(&nloc,1,MPI_INT,counts.data(),1,MPI_INT,MPI_GLOBAL_COMMUNICATOR);
    int ntot=0;
    for (int r=0;r<PIC::nTotalThreads;r++) displs[r]=ntot,ntot+=counts[r];
    MarkerSnapshot.assign(ntot,0.0);
    MPI_Allgatherv(loc.data(),nloc,MPI_DOUBLE,MarkerSnapshot.data(),counts.data(),displs.data(),MPI_DOUBLE,MPI_GLOBAL_COMMUNICATOR);

    MarkerHash.clear();
    for (int r=0;NREC*r<ntot;r++) MarkerHash[MarkerHashKey((int)MarkerSnapshot[NREC*r],&MarkerSnapshot[NREC*r+1])].push_back(r);
  }

  //index of the snapshot record of species spec nearest to x (minimum image), -1 if none within 0.25 h/N_l
  int FindMarkerRecord(int spec,const double *x,double &dist) {
    const int Nq=P.cells_per_dim*P.particles_per_cell_dim;
    const double hq=h/P.particles_per_cell_dim,L=P.xmax-P.xmin;
    long long q[3];
    for (int d=0;d<3;d++) q[d]=(long long)floor((x[d]-P.xmin)/hq);
    int best=-1;
    double bestd=1.0e300;

    for (int a=-1;a<=1;a++) for (int bb=-1;bb<=1;bb++) for (int c=-1;c<=1;c++) {
      const long long qq[3]={q[0]+a,q[1]+bb,q[2]+c};
      long long key=spec;
      for (int d=0;d<3;d++) key=key*Nq+(((qq[d]%Nq)+Nq)%Nq);
      auto it=MarkerHash.find(key);
      if (it==MarkerHash.end()) continue;

      for (int r : it->second) {
        double dd=0.0;
        for (int d=0;d<3;d++) {
          double t=x[d]-MarkerSnapshot[NREC*r+1+d];
          t-=L*std::round(t/L);
          dd+=t*t;
        }
        if (dd<bestd) bestd=dd,best=r;
      }
    }

    dist=sqrt(bestd);
    return (best>=0 && dist<=0.25*hq) ? best : -1;
  }

#ifdef AMPS_GCV10_PREFLIGHT
#include "gcv10_preflight.h"
#endif
#ifdef AMPS_GCV10_DBDT_WITNESS
#ifndef AMPS_GCV10_PREFLIGHT
#error "AMPS_GCV10_DBDT_WITNESS also requires AMPS_GCV10_PREFLIGHT."
#endif
#include "gcv10_dbdt_witness.h"
#endif

  void WriteGCV03v2Row(int n) {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
    namespace PB=PIC::ParticleBuffer;
    const int Nc=P.cells_per_dim;
    const double hq=h/P.particles_per_cell_dim;
    const int nRecords=(int)(MarkerSnapshot.size()/NREC);
    std::vector<double> Jp(3*nGlobalCorners,0.0),JpE(3*nGlobalCorners,0.0);
    std::vector<int> used(nRecords,0);
    double qG[2];
    long int cnt[3]={0,0,0};   //paired electrons, paired ions, markers without a record
    double maxdist=0.0;

    for (int s=0;s<2;s++) {
      const int spec=(s==0) ? iElectron : iIon;
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
      qG[s]=picunits::si2no_q(PIC::MolecularData::GetElectricCharge(spec),PIC::Units::Factors);
#else
      qG[s]=PIC::MolecularData::GetElectricCharge(spec)*charge_conv;
#endif
    }
    const double vol=pow(h*length_conv,3);

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL || node->Thread!=PIC::ThisThread || IsPeriodicGhostBlock(node)) continue;

      for (int ic=0;ic<_BLOCK_CELLS_X_*_BLOCK_CELLS_Y_*_BLOCK_CELLS_Z_;ic++) {
        for (long int ptr=node->block->FirstCellParticleTable[ic];ptr!=-1;ptr=PB::GetNext(ptr)) {
          PB::byte *pd=PB::GetParticleDataPointer(ptr);
          const int spec=PB::GetI(pd);
          const bool el=(spec==iElectron);
          double x[3],v[3],xo[3],Vb[3],dist;
          PB::GetX(x,pd);
          PB::GetV(v,pd);
          for (int d=0;d<3;d++) xo[d]=x[d]-P.dt*v[d];
          WrapPosition(xo);

          int r=FindMarkerRecord(spec,xo,dist);
          if (r<0) {cnt[2]++; continue;}
#ifdef AMPS_GCV10_PREFLIGHT
          EnergyTrace::EndMarker(r,spec,x,pd,node);
#endif
          used[r]++;
          cnt[el ? 0 : 1]++;
          maxdist=std::max(maxdist,dist);

          if (el) {
            const double dvpar=PB::GetVParallel(pd)-MarkerSnapshot[NREC*r+4];
            for (int d=0;d<3;d++) Vb[d]=v[d]-0.5*dvpar*MarkerSnapshot[NREC*r+8+d];
          }
          else {
            for (int d=0;d<3;d++) Vb[d]=0.5*(v[d]+MarkerSnapshot[NREC*r+5+d]);
          }

          //deposit at the snapshot position (the deposit position itself), trilinear CIC, periodic lattice
          const double *xd=&MarkerSnapshot[NREC*r+1];
          const double w=PIC::ParticleWeightTimeStep::GlobalParticleWeight[spec]*PB::GetIndividualStatWeightCorrection(pd);
          const double fac=qG[el ? 0 : 1]*w*length_conv/vol;
          int i0[3];
          double xi[3];
          for (int d=0;d<3;d++) {
            double u=(xd[d]-P.xmin)/h;
            int ii=(int)floor(u);
            xi[d]=u-ii;
            i0[d]=((ii%Nc)+Nc)%Nc;
          }
          for (int c=0;c<2;c++) for (int bb=0;bb<2;bb++) for (int a=0;a<2;a++) {
            const int g=((i0[0]+a)%Nc)+Nc*(((i0[1]+bb)%Nc)+Nc*((i0[2]+c)%Nc));
            const double W=(a ? xi[0] : 1.0-xi[0])*(bb ? xi[1] : 1.0-xi[1])*(c ? xi[2] : 1.0-xi[2]);
            for (int d=0;d<3;d++) {
              Jp[3*g+d]+=fac*W*Vb[d];
              if (el) JpE[3*g+d]+=fac*W*Vb[d];
            }
          }
        }
      }
    }

    std::vector<double> JpG(3*nGlobalCorners),JpEG(3*nGlobalCorners);
    std::vector<int> usedG(nRecords);
    long int cntG[3];
    double maxdistG;
    MPI_Allreduce(Jp.data(),JpG.data(),3*nGlobalCorners,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(JpE.data(),JpEG.data(),3*nGlobalCorners,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(used.data(),usedG.data(),nRecords,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(cnt,cntG,3,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(&maxdist,&maxdistG,1,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);

    if (PIC::ThisThread==0) {
      long int nUnused=0,nMulti=0;
      for (int r=0;r<nRecords;r++) {
        if (usedG[r]==0) nUnused++;
        if (usedG[r]>1) nMulti++;
      }
      double maxD=0.0,maxJs=0.0,mean[3]={0.0,0.0,0.0},meanE[3]={0.0,0.0,0.0},dev=0.0;
      for (int g=0;g<nGlobalCorners;g++) {
        double t=0.0,u=0.0;
        for (int d=0;d<3;d++) {
          t+=pow(JsolveGlobal[3*g+d]-JpG[3*g+d],2);
          u+=pow(JsolveGlobal[3*g+d],2);
          mean[d]+=JpG[3*g+d]/nGlobalCorners;
          meanE[d]+=JpEG[3*g+d]/nGlobalCorners;
        }
        maxD=std::max(maxD,sqrt(t));
        maxJs=std::max(maxJs,sqrt(u));
      }
      for (int g=0;g<nGlobalCorners;g++) {
        double t=0.0;
        for (int d=0;d<3;d++) t+=pow(JpG[3*g+d]-mean[d],2);
        dev=std::max(dev,sqrt(t));
      }

      fprintf(fgcv03v2,"%d %.17e  %.17e %.17e %.17e %.17e  %.17e %.17e %.17e  %ld %ld %ld %ld %ld %.17e %.17e\n",
          n,maxD,mean[0],mean[1],mean[2],dev,meanE[0],meanE[1],meanE[2],
          cntG[0],cntG[1],nUnused,nMulti,cntG[2],maxdistG/hq,maxJs);
      fflush(fgcv03v2);
    }
  }

  //---------------------------------------------------------------------------------------------
  //read-only diagnostics of the state after time level n
  FILE *fdiag=NULL;

  void Diagnostics(int n) {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
    namespace PB=PIC::ParticleBuffer;

    //pass 1: sums
    //  0-2 sum E_c   3 sum|E_c|^2   4 sum (E_c.b)^2   5 N_corners   6-8 sum E^theta_c
    //  9 sum v_par   10 sum v_par^2   11-13 sum V'(e)   14 N_e
    //  15-17 sum v_i   18 sum |v_i|^2   19 N_i   20 particles in periodic ghost blocks
    //  21 markers with a wrong GC flag/state (electron not GC, ion GC)
    const int NS=22;
    double sum[NS],sumG[NS];
    double mx[3]={0.0,0.0,0.0},mxG[3];   //max|B_cur-B0|, max|B_prev-B0|, max|mu-mu0|
    for (int i=0;i<NS;i++) sum[i]=0.0;

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL) continue;
      const bool ghost=IsPeriodicGhostBlock(node);

      for (int k=0;k<_BLOCK_CELLS_Z_;k++) for (int j=0;j<_BLOCK_CELLS_Y_;j++) for (int i=0;i<_BLOCK_CELLS_X_;i++) {
        long int ptr=node->block->FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];

        while (ptr!=-1) {
          if (ghost) sum[20]+=1.0;
          else {
            PB::byte *pd=PB::GetParticleDataPointer(ptr);
            int spec=PB::GetI(pd);
            double v[3];
            PB::GetV(v,pd);

            if (spec==iElectron) {
              double vpar=PB::GetVParallel(pd);
              sum[9]+=vpar;
              sum[10]+=vpar*vpar;
              for (int d=0;d<3;d++) sum[11+d]+=v[d];
              sum[14]+=1.0;
              mx[2]=std::max(mx[2],fabs(PB::GetMagneticMoment(pd)-P.mu_electron));
              if (!PIC::GYROKINETIC::IsGuidingCenterSpecies(spec)) sum[21]+=1.0;
            }
            else {
              for (int d=0;d<3;d++) sum[15+d]+=v[d];
              sum[18]+=v[0]*v[0]+v[1]*v[1]+v[2]*v[2];
              sum[19]+=1.0;
              if (PIC::GYROKINETIC::IsGuidingCenterSpecies(spec)) sum[21]+=1.0;
            }
          }

          ptr=PB::GetNext(ptr);
        }

        if (ghost) continue;

        //corner (i,j,k): each real corner once (the corner at i=_BLOCK_CELLS_X_ belongs to the next block)
        PIC::Mesh::cDataCornerNode *CornerNode=node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(i,j,k));
        char *eoff=CornerNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
        double *E=(double*)(eoff+CurrentEOffset),*Eth=(double*)(eoff+OffsetE_HalfTimeStep);
        double Eb=E[0]*b0[0]+E[1]*b0[1]+E[2]*b0[2];

        for (int d=0;d<3;d++) sum[d]+=E[d],sum[6+d]+=Eth[d];
        sum[3]+=E[0]*E[0]+E[1]*E[1]+E[2]*E[2];
        sum[4]+=Eb*Eb;
        sum[5]+=1.0;

        PIC::Mesh::cDataCenterNode *CenterNode=node->block->GetCenterNode(PIC::Mesh::mesh->getCenterNodeLocalNumber(i,j,k));
        char *boff=CenterNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;
        double *Bc=(double*)(boff+CurrentBOffset),*Bp=(double*)(boff+PrevBOffset);
        double dc=0.0,dp=0.0;
        for (int d=0;d<3;d++) dc+=pow(Bc[d]-P.B0[d],2),dp+=pow(Bp[d]-P.B0[d],2);
        mx[0]=std::max(mx[0],sqrt(dc));
        mx[1]=std::max(mx[1],sqrt(dp));
      }
    }

    MPI_Allreduce(sum,sumG,NS,MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(mx,mxG,3,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);

    double Em[3],Ethm[3],vpm,Vpm[3],vim[3];
    for (int d=0;d<3;d++) {
      Em[d]=sumG[d]/sumG[5];
      Ethm[d]=sumG[6+d]/sumG[5];
      Vpm[d]=sumG[11+d]/sumG[14];
      vim[d]=sumG[15+d]/sumG[19];
    }
    vpm=sumG[9]/sumG[14];

    //pass 2: largest deviations from the domain means
    //  0 E^n   1 E^theta   2 v_par   3 V'   4 v_i
    double dev[5]={0.0,0.0,0.0,0.0,0.0},devG[5];

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL || IsPeriodicGhostBlock(node)) continue;

      for (int k=0;k<_BLOCK_CELLS_Z_;k++) for (int j=0;j<_BLOCK_CELLS_Y_;j++) for (int i=0;i<_BLOCK_CELLS_X_;i++) {
        long int ptr=node->block->FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];

        while (ptr!=-1) {
          PB::byte *pd=PB::GetParticleDataPointer(ptr);
          double v[3],t=0.0;
          PB::GetV(v,pd);

          if (PB::GetI(pd)==iElectron) {
            dev[2]=std::max(dev[2],fabs(PB::GetVParallel(pd)-vpm));
            for (int d=0;d<3;d++) t+=pow(v[d]-Vpm[d],2);
            dev[3]=std::max(dev[3],sqrt(t));
          }
          else {
            for (int d=0;d<3;d++) t+=pow(v[d]-vim[d],2);
            dev[4]=std::max(dev[4],sqrt(t));
          }

          ptr=PB::GetNext(ptr);
        }

        PIC::Mesh::cDataCornerNode *CornerNode=node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(i,j,k));
        char *eoff=CornerNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;
        double *E=(double*)(eoff+CurrentEOffset),*Eth=(double*)(eoff+OffsetE_HalfTimeStep);
        double t0=0.0,t1=0.0;
        for (int d=0;d<3;d++) t0+=pow(E[d]-Em[d],2),t1+=pow(Eth[d]-Ethm[d],2);
        dev[0]=std::max(dev[0],sqrt(t0));
        dev[1]=std::max(dev[1],sqrt(t1));
      }
    }

    MPI_Allreduce(dev,devG,5,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);

    if (PIC::ThisThread==0) {
      double t=n*PIC::ParticleWeightTimeStep::GlobalTimeStep[0];
      double codeParticleEnergy=(n==0) ? 0.0 : TotalParticleEnergy;
      double codeWaveEnergy=(n==0) ? 0.0 : TotalWaveEnergy;

      fprintf(fdiag,"%d %.17e",n,t);
      fprintf(fdiag,"  %.17e %.17e %.17e %.17e %.17e %.17e",Em[0],Em[1],Em[2],devG[0],sumG[3]/sumG[5],sumG[4]/sumG[5]);
      fprintf(fdiag,"  %.17e %.17e %.17e",vpm,devG[2],sumG[10]);
      fprintf(fdiag,"  %.17e %.17e %.17e %.17e",Vpm[0],Vpm[1],Vpm[2],devG[3]);
      fprintf(fdiag,"  %.17e %.17e %.17e %.17e %.17e",vim[0],vim[1],vim[2],devG[4],sumG[18]);
      fprintf(fdiag,"  %.17e %.17e %.17e %.17e",Ethm[0],Ethm[1],Ethm[2],devG[1]);
      fprintf(fdiag,"  %.0f %.0f %.0f %.0f %.0f",sumG[14],sumG[19],sumG[20],sumG[5],sumG[21]);
      fprintf(fdiag,"  %.17e %.17e %.17e",mxG[0],mxG[1],mxG[2]);
      fprintf(fdiag,"  %.17e %.17e\n",codeParticleEnergy,codeWaveEnergy);
      fflush(fdiag);
    }
  }

  //---------------------------------------------------------------------------------------------
  //v3 (README sections 21.1, 21.4): production ECSIM linear-solver settings and the report of the last solve.
  //The values read back from the settings go to the manifest; the checker compares them with the declared ones.
  struct cSolverReadBack {
    bool api_available=false,v3_applied=false;
    std::string preconditioner="unavailable",residual_policy="unavailable";
    int max_restarts=-1,max_iter_per_call=-1;    //max_iter_per_call: effective value (EffectiveMaxIterPerCall())
    double tol=-1.0;                             //effective value (EffectiveTol())
    double raw_tol=-1.0;                         //the stored fields (<= 0 means EFieldTol / EFieldIter)
    int raw_max_iter_per_call=-1;
  } SolverReadBack;

  FILE *fsolver=NULL;

#if GCV05_ECSIM_SOLVER_API
  //======================== SOLVER-API ADAPTER (src/pic/pic.h, src/pic/ecsim/README.md section 5) ========================
  namespace SolverApi {
    namespace EC=PIC::FieldSolver::Electromagnetic::ECSIM;

    void Apply() {
      auto &S=EC::LinearSolverSettings;
      S.Tol=P.solver_tol;                  //relative tolerance; converged <=> true rho <= Tol (restarts target Tol ||b||)
      S.MaxIterPerCall=P.solver_max_iter;  //GMRES iterations (matvecs) per call
      S.MaxRestarts=P.solver_max_restarts; //iterative-refinement restarts after the first call

      if (P.solver_preconditioner=="None") S.Preconditioner=EC::LinearSolverPreconditioner::None;
      else if (P.solver_preconditioner=="BlockJacobiMass") S.Preconditioner=EC::LinearSolverPreconditioner::BlockJacobiMass;
      else S.Preconditioner=EC::LinearSolverPreconditioner::BlockJacobiFull;

      if (P.solver_residual_policy=="Report") S.ResidualPolicy=EC::LinearSolverResidualPolicy::Report;
      else if (P.solver_residual_policy=="Warn") S.ResidualPolicy=EC::LinearSolverResidualPolicy::Warn;
      else S.ResidualPolicy=EC::LinearSolverResidualPolicy::Error;
    }

    void ReadBack(cSolverReadBack& r) {
      const auto &S=EC::LinearSolverSettings;
      r.api_available=true;
      r.tol=S.EffectiveTol();
      r.max_iter_per_call=S.EffectiveMaxIterPerCall();
      r.raw_tol=S.Tol;
      r.raw_max_iter_per_call=S.MaxIterPerCall;
      r.max_restarts=S.MaxRestarts;
      r.preconditioner=EC::LinearSolverPreconditionerName(S.Preconditioner);
      r.residual_policy=EC::LinearSolverResidualPolicyName(S.ResidualPolicy);
    }

    //report of the last solve (identical on every rank): true relative residual rho = ||b - A x||_2/||b||_2,
    //GMRES calls (1 + restarts), GMRES iterations summed over the calls, converged (Status == Converged), rho after
    //the first call, 0-based solve index, calls that stopped at MaxIterPerCall, min rcond of the preconditioner
    //blocks (-1 without preconditioner), status code (0 NotRun, 1 Converged, 2 NotConverged, 3 NonFinite)
    void LastSolve(double& rho,int& nCalls,int& nIter,int& converged,double& rhoFirst,long int& iSolve,int& nCap,
                   double& minRcond,int& status) {
      const auto &R=EC::LinearSolverReport;
      rho=R.RelativeResidual;
      nCalls=R.nGmresCalls;
      nIter=R.nGmresIterations;
      converged=(R.Status==EC::LinearSolverStatus::Converged) ? 1 : 0;
      rhoFirst=R.RelativeResidualFirstCall;
      iSolve=R.iSolve;
      nCap=R.nCallsAtIterationCap;
      minRcond=R.PreconditionerMinRcond;
      switch (R.Status) {
      case EC::LinearSolverStatus::NotRun: status=0; break;
      case EC::LinearSolverStatus::Converged: status=1; break;
      case EC::LinearSolverStatus::NotConverged: status=2; break;
      case EC::LinearSolverStatus::NonFinite: status=3; break;
      default: status=-1;
      }
    }
  }
  //====================================================================================================================
#endif

  //set the declared v3 solver configuration (or leave the defaults for v1/v2) and read the settings back
  void ApplySolverConfiguration() {
#if GCV05_ECSIM_SOLVER_API
    if (P.v3_solver) {
      SolverApi::Apply();
      SolverReadBack.v3_applied=true;
    }
    SolverApi::ReadBack(SolverReadBack);
#else
    if (P.v3_solver) Fatal(__LINE__,"the parameter file declares the v3 solver configuration (README section 21.1), but this build "
        "has no ECSIM linear-solver settings (GCV05_ECSIM_SOLVER_API=0); a v3 configuration is never run with the default solver");
#endif
  }

  //one row of gcv05_solver.dat after step n (rank 0; the report is MPI-global)
  void WriteSolverRow(int n) {
#if GCV05_ECSIM_SOLVER_API
    double rho,rhoFirst,minRcond;
    int nCalls,nIter,converged,nCap,status;
    long int iSolve;
    SolverApi::LastSolve(rho,nCalls,nIter,converged,rhoFirst,iSolve,nCap,minRcond,status);
    if (PIC::ThisThread==0 && fsolver!=NULL) {
      fprintf(fsolver,"%d %.17e %d %d %d %.17e %ld %d %.17e %d\n",n,rho,nCalls,nIter,converged,rhoFirst,iSolve,nCap,minRcond,status);
      fflush(fsolver);
    }
#endif
  }

  //---------------------------------------------------------------------------------------------
  //record what the executable actually uses (cross-checked against the declared inputs by gcv05_check.py)
  void WriteManifest() {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
    if (PIC::ThisThread!=0) return;

    FILE *f=fopen("gcv05_code_manifest.txt","w");
    if (f==NULL) Fatal(__LINE__,"cannot create gcv05_code_manifest.txt");

    char sym[2][_MAX_STRING_LENGTH_PIC_];
    PIC::MolecularData::GetChemSymbol(sym[0],iElectron);
    PIC::MolecularData::GetChemSymbol(sym[1],iIon);

    fprintf(f,"unit_mode %s\n",P.unit_mode.c_str());
    fprintf(f,"case %s\n",P.case_label.c_str());
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
    fprintf(f,"compiled_unit_mode NORM\n");
#else
    fprintf(f,"compiled_unit_mode SI\n");
#endif
    fprintf(f,"avx_instructions_usage_mode %d\n",(int)_AVX_INSTRUCTIONS_USAGE_MODE_);
    fprintf(f,"avx_instructions_usage_mode_off %d\n",(int)_AVX_INSTRUCTIONS_USAGE_MODE__OFF_);
    fprintf(f,"ecsim_mode %d\n",(int)_PIC_ECSIM_MODE_);
    fprintf(f,"ecsim_mode_new %d\n",(int)_PIC_ECSIM_MODE_NEW_);
    fprintf(f,"stencil_number %d\n",(int)_PIC_STENCIL_NUMBER_);
    fprintf(f,"field_solver_b_mode_center %d\n",(int)(_PIC_FIELD_SOLVER_B_MODE_==_PIC_FIELD_SOLVER_B_CENTER_BASED_));
    fprintf(f,"gyrokinetic_model_mode_on %d\n",(int)(_PIC_GYROKINETIC_MODEL_MODE_==_PIC_MODE_ON_));
    fprintf(f,"use_magnetic_moment_on %d\n",(int)(_USE_MAGNETIC_MOMENT_==_PIC_MODE_ON_));
    fprintf(f,"use_particle_v_parallel_norm_on %d\n",(int)(_USE_PARTICLE_V_PARALLEL_NORM_==_PIC_MODE_ON_));
    fprintf(f,"compilation_mode_mpi %d\n",(int)(_COMPILATION_MODE_==_COMPILATION_MODE__MPI_));
    fprintf(f,"cuda_mode_off %d\n",(int)(_CUDA_MODE_==_OFF_));
    fprintf(f,"block_cells %d %d %d\n",_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_);
    fprintf(f,"ghost_cells %d %d %d\n",_GHOST_CELLS_X_,_GHOST_CELLS_Y_,_GHOST_CELLS_Z_);
    fprintf(f,"mpi_ranks %d\n",PIC::nTotalThreads);
    fprintf(f,"electron_species %d %s\n",iElectron,sym[0]);
    fprintf(f,"ion_species %d %s\n",iIon,sym[1]);
    fprintf(f,"electron_is_gc %d\n",(int)PIC::GYROKINETIC::IsGuidingCenterSpecies(iElectron));
    fprintf(f,"ion_is_gc %d\n",(int)PIC::GYROKINETIC::IsGuidingCenterSpecies(iIon));
    fprintf(f,"polarization_enabled %d\n",(int)PIC::GYROKINETIC::Implicit::PolarizationEnabled);
    fprintf(f,"allow_experimental_gc_coupling %d\n",(int)AllowExperimentalGuidingCenterCoupling);
    fprintf(f,"electron_mass_kg %.17e\n",PIC::MolecularData::GetMass(iElectron));
    fprintf(f,"electron_charge_C %.17e\n",PIC::MolecularData::GetElectricCharge(iElectron));
    fprintf(f,"ion_mass_kg %.17e\n",PIC::MolecularData::GetMass(iIon));
    fprintf(f,"ion_charge_C %.17e\n",PIC::MolecularData::GetElectricCharge(iIon));
    fprintf(f,"electron_weight %.17e\n",PIC::ParticleWeightTimeStep::GlobalParticleWeight[iElectron]);
    fprintf(f,"ion_weight %.17e\n",PIC::ParticleWeightTimeStep::GlobalParticleWeight[iIon]);
    fprintf(f,"global_time_step %.17e\n",PIC::ParticleWeightTimeStep::GlobalTimeStep[0]);
    fprintf(f,"ecsim_dtTotal %.17e\n",dtTotal);
    fprintf(f,"ecsim_cDt %.17e\n",cDt);
    fprintf(f,"ecsim_theta %.17e\n",theta);
    fprintf(f,"ecsim_LightSpeed %.17e\n",LightSpeed);
    fprintf(f,"ecsim_E_conv %.17e\n",E_conv);
    fprintf(f,"ecsim_B_conv %.17e\n",B_conv);
    fprintf(f,"ecsim_mass_conv %.17e\n",mass_conv);
    fprintf(f,"ecsim_charge_conv %.17e\n",charge_conv);
    fprintf(f,"ecsim_length_conv %.17e\n",length_conv);
    if (P.gcv13_norm) {
      const auto& factors=PIC::Units::Factors;
      fprintf(f,"gcv13_norm_scales %.17e %.17e %.17e\n",factors.L0_cm/100.0,factors.U0_cms/100.0,factors.M0_g/1000.0);
      fprintf(f,"gcv13_normalized_density %.17e\n",P.number_density);
    }
    fprintf(f,"units_Si2NoQ %.17e\n",PIC::Units::Factors.Si2NoQ);
    fprintf(f,"units_Si2NoM %.17e\n",PIC::Units::Factors.Si2NoM);
    fprintf(f,"units_si2no_q_electron %.17e\n",picunits::si2no_q(PIC::MolecularData::GetElectricCharge(iElectron),PIC::Units::Factors));
    fprintf(f,"units_si2no_m_electron %.17e\n",picunits::si2no_m(PIC::MolecularData::GetMass(iElectron),PIC::Units::Factors));
    fprintf(f,"units_si2no_q_ion %.17e\n",picunits::si2no_q(PIC::MolecularData::GetElectricCharge(iIon),PIC::Units::Factors));
    fprintf(f,"units_si2no_m_ion %.17e\n",picunits::si2no_m(PIC::MolecularData::GetMass(iIon),PIC::Units::Factors));
    fprintf(f,"solver_EFieldTol %.17e\n",PIC::CPLR::FLUID::EFieldTol);
    fprintf(f,"solver_EFieldIter %.17e\n",PIC::CPLR::FLUID::EFieldIter);
    //v3 (README section 21.1): solver settings read back from the production ECSIM linear-solver settings
    fprintf(f,"solver_api_available %d\n",(int)SolverReadBack.api_available);
    fprintf(f,"solver_v3_configuration_applied %d\n",(int)SolverReadBack.v3_applied);
    fprintf(f,"solver_settings_preconditioner %s\n",SolverReadBack.preconditioner.c_str());
    fprintf(f,"solver_settings_residual_policy %s\n",SolverReadBack.residual_policy.c_str());
    fprintf(f,"solver_settings_max_restarts %d\n",SolverReadBack.max_restarts);
    fprintf(f,"solver_settings_max_iter_per_call %d\n",SolverReadBack.max_iter_per_call);
    fprintf(f,"solver_settings_tol %.17e\n",SolverReadBack.tol);
    fprintf(f,"solver_settings_raw_tol %.17e\n",SolverReadBack.raw_tol);
    fprintf(f,"solver_settings_raw_max_iter_per_call %d\n",SolverReadBack.raw_max_iter_per_call);
    fprintf(f,"cell_size %.17e\n",h);
    fprintf(f,"n_steps %d\n",P.n_steps);
    fprintf(f,"particles_per_species %ld\n",nExpectedParticlesPerSpecies);
    fprintf(f,"real_corners %d\n",nGlobalCorners);
    fprintf(f,"B0 %.17e %.17e %.17e\n",P.B0[0],P.B0[1],P.B0[2]);
    fprintf(f,"v_parallel0_electron %.17e\n",P.v_parallel0_electron);
    fprintf(f,"mu_electron %.17e\n",P.mu_electron);
#ifdef AMPS_GCV10_PREFLIGHT
    if (P.thermal) {
      fprintf(f,"gcv10_thermal_seed %llu\n",static_cast<unsigned long long>(P.thermalSeed));
      fprintf(f,"gcv10_thermal_energies %.17e %.17e\n",
          P.thermalFactor[0]*P.mu_electron*absB0,P.thermalFactor[1]*P.mu_electron*absB0);
    }
#endif
    fprintf(f,"v0_ion %.17e %.17e %.17e\n",P.v0_ion[0],P.v0_ion[1],P.v0_ion[2]);
    fclose(f);
  }
}

using namespace GCV05;

#ifdef AMPS_SLAB_EQ_FIXTURE
#include "slab_eq_fixture.h"
#endif
#ifdef AMPS_APPLICATION_SCREEN
// This opt-in deck owns initialization and diagnostics for the periodic
// application screen. Its adapter advances the normal PIC::TimeStep path.
#include "application_screen.h"
#endif

int main(int argc,char **argv) {
#ifdef AMPS_APPLICATION_SCREEN
  return ApplicationScreen::Run(argc,argv);
#endif
#ifdef AMPS_SLAB_EQ_FIXTURE
  return SlabEquilibrium::Run();
#endif
  PIC::InitMPI();
#ifdef AMPS_GCV22_FIXTURE
  // The repeated-layout fixture controls particle-list ordering before
  // comparing floating-point corner sums across ECSIM mover threads.
  PIC::Parallel::DeterministicParticleExchangeOrder=true;
#endif

  // Read the GCV-13 normalization before AMPS installs its default factors.
  const char *fparams=getenv("GCV05_PARAMS");
  ReadParams((fparams!=NULL) ? fparams : "gcv05.params");
#ifdef AMPS_GCV10_WAVE
  if (WaveSeed::Enabled()) WaveSeed::Read();
#endif
#ifdef AMPS_GCV10_PREFLIGHT
  PIC::FieldSolver::Electromagnetic::ECSIM::Magnetization::KeepMagnetizationCurrent=true;
#endif
  PIC::Init_BeforeParser();

  for (int d=0;d<3;d++) xmin[d]=P.xmin,xmax[d]=P.xmax;

  //deterministic run: no random numbers are used by the fixture; the seed is fixed anyway
  rnd_seed(100);

  //mesh: periodic boundary conditions (the generator adds the layer of 'ghost' blocks around the domain)
  PIC::Mesh::mesh->AllowBlockAllocation=false;
  PIC::BC::ExternalBoundary::Periodic::Init(xmin,xmax,LocalResolution);

  if (PIC::Mesh::mesh->ThisThread==0) {
    PIC::Mesh::mesh->buildMesh();
    PIC::Mesh::mesh->saveMeshFile("gcv05_mesh.msh");
    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  }
  else {
    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
    PIC::Mesh::mesh->readMeshFile("gcv05_mesh.msh");
  }

  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);

  PIC::Mesh::initCellSamplingDataBuffer();
  PIC::Mesh::mesh->CreateNewParallelDistributionLists();
  PIC::Mesh::mesh->AllowBlockAllocation=true;
  PIC::Mesh::mesh->AllocateTreeBlocks();
  PIC::Mesh::mesh->InitCellMeasure();

  PIC::Init_AfterParser();
  PIC::Mover::Init();

  //species: exactly one negative (GC electron) and one positive (full-orbit ion) species
  if (PIC::nTotalSpecies!=2) Fatal(__LINE__,"exactly two species are expected");
  for (int s=0;s<2;s++) {
    if (PIC::MolecularData::GetElectricCharge(s)<0.0) iElectron=s;
    if (PIC::MolecularData::GetElectricCharge(s)>0.0) iIon=s;
  }
  if (iElectron<0 || iIon<0) Fatal(__LINE__,"one negative and one positive species are expected");

  //guiding-centre electrons, full-orbit ions (production flags read by the deposit and the mover dispatch)
  PIC::GYROKINETIC::SetGuidingCenterSpecies(iElectron,true);
  PIC::GYROKINETIC::SetGuidingCenterSpecies(iIon,false);
  if (!PIC::GYROKINETIC::IsGuidingCenterSpecies(iElectron) || PIC::GYROKINETIC::IsGuidingCenterSpecies(iIon)) Fatal(__LINE__,"GC species flags not set");

  //Phase-1 polarization option (shared by the deposit and the GC push); production default ON
  PIC::GYROKINETIC::Implicit::PolarizationEnabled=(P.polarization=="on");

  //GC + ECSIM is blocked by the production run-time guard (proposal D1) unless explicitly allowed; this
  //verification test of the Phase-1 coupling opts in (the guard prints its warning once)
  PIC::FieldSolver::Electromagnetic::ECSIM::AllowExperimentalGuidingCenterCoupling=true;

  //time step
  PIC::ParticleWeightTimeStep::LocalTimeStep=LocalTimeStep;
  PIC::ParticleWeightTimeStep::initTimeStep();

  PIC::BC::ExternalBoundary::Periodic::InitBlockPairTable();

  //marker weight w = n h^3 / N_l^3
  const double Nppc=pow((double)P.particles_per_cell_dim,3);
  PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(iElectron,P.number_density*h*h*h/Nppc);
  PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(iIon,P.number_density*h*h*h/Nppc);

  PIC::DomainBlockDecomposition::UpdateBlockTable();
  PIC::BC::ExternalBoundary::UpdateData();

  CheckMesh();

  if (PIC::ParticleWeightTimeStep::GlobalTimeStep[0]!=P.dt) Fatal(__LINE__,"the global time step differs from the declared dt");

  //fields: production ECSIM initialization with the user IC callback
  PIC::FieldSolver::Electromagnetic::ECSIM::SetIC=SetIC;
  PIC::FieldSolver::Electromagnetic::ECSIM::Init_IC();

  //linear-solver controls of the test (production defaults in src/pic/pic_fluid.cpp are not edited)
  PIC::CPLR::FLUID::EFieldTol=P.solver_tol;
  PIC::CPLR::FLUID::EFieldIter=P.solver_max_iter;

  //v3 (README section 21.1): preconditioner, restarts, residual policy (stops here without the solver API)
  ApplySolverConfiguration();

  PIC::BC::ExternalBoundary::UpdateData();

  //particles
  nExpectedParticlesPerSpecies=(long int)P.cells_per_dim*P.cells_per_dim*P.cells_per_dim*(long int)Nppc;
  long int nInjected=PrepopulateDomain();
  if (nInjected!=2*nExpectedParticlesPerSpecies) Fatal(__LINE__,"unexpected number of injected particles");

  PIC::BC::ExternalBoundary::UpdateData();
#ifdef AMPS_GCV10_DBDT_WITNESS
#ifdef AMPS_GCV10_WAVE
  if (WaveSeed::Enabled()) DirectionWitness::CommitTransport();
  else
#endif
    DirectionWitness::Prepare();
#endif

  WriteManifest();

  if (PIC::ThisThread==0) {
    fdiag=fopen("gcv05_diag.dat","w");
    fgcv03=fopen("gcv05_gcv03.dat","w");
    fgcv03v2=fopen("gcv05_gcv03_v2.dat","w");
    if (fdiag==NULL || fgcv03==NULL || fgcv03v2==NULL) Fatal(__LINE__,"cannot create the diagnostic files");

    if (SolverReadBack.api_available) {
      fsolver=fopen("gcv05_solver.dat","w");
      if (fsolver==NULL) Fatal(__LINE__,"cannot create gcv05_solver.dat");
      fprintf(fsolver,"# GCV-05 solver report (README section 21.4), one row per step n = 1..n_steps, as reported by the ECSIM solver after it\n");
      fprintf(fsolver,"# settings: preconditioner %s, residual policy %s, max restarts %d, max iterations per call %d, tol %.17e\n",
          SolverReadBack.preconditioner.c_str(),SolverReadBack.residual_policy.c_str(),SolverReadBack.max_restarts,
          SolverReadBack.max_iter_per_call,SolverReadBack.tol);
      fprintf(fsolver,"# columns: 1 n  2 true relative residual ||b-Ax||/||b||  3 GMRES calls  4 GMRES iterations (all calls)  5 converged (1/0)  6 rho after the first call\n");
      fprintf(fsolver,"#          7 solve index iSolve (0-based)  8 calls at the iteration cap  9 preconditioner min rcond (-1: none)  10 status (0 NotRun 1 Converged 2 NotConverged 3 NonFinite)\n");
    }

    fprintf(fdiag,"# GCV-05 diagnostics (units of the build: %s, case %s, polarization %s). Row n = state after n calls of PIC::TimeStep().\n",
        P.unit_mode.c_str(),P.case_label.c_str(),P.polarization.c_str());
    fprintf(fdiag,"# columns:\n");
    fprintf(fdiag,"#  1 n   2 t\n");
    fprintf(fdiag,"#  3-5 <E> over real corners (CurrentE = E^n)   6 max_c|E_c-<E>|   7 <|E|^2>   8 <(E.b)^2>\n");
    fprintf(fdiag,"#  9 <v_par> (GC electrons)   10 max_p|v_par-<v_par>|   11 sum_p v_par^2\n");
    fprintf(fdiag,"# 12-14 <V'> (stored GC transport velocity)   15 max_p|V'-<V'>|\n");
    fprintf(fdiag,"# 16-18 <v_i>   19 max_p|v_i-<v_i>|   20 sum_p |v_i|^2\n");
#ifdef AMPS_GCV10_WAVE
    if (WaveSeed::Enabled()) {
      fprintf(fdiag,"# 21-23 <E^theta> (OffsetE_HalfTimeStep = E^{n-1+theta}; seeded from the previous wave half-step at n=0)   24 max_c|E^theta_c-<E^theta>|\n");
    }
    else
#endif
      fprintf(fdiag,"# 21-23 <E^theta> (OffsetE_HalfTimeStep = E^{n-1+theta}; 0 at n=0)   24 max_c|E^theta_c-<E^theta>|\n");
    fprintf(fdiag,"# 25 N_e  26 N_i  27 particles in periodic ghost blocks  28 real corners  29 markers with a wrong GC flag\n");
    fprintf(fdiag,"# 30 max|B-B0| (CurrentB)  31 max|B-B0| (PrevB) over real centre nodes  32 max_p|mu-mu0| (GC electrons)\n");
    fprintf(fdiag,"# 33 TotalParticleEnergy  34 TotalWaveEnergy as reported by ECSIM on rank 0 (information only; 0 at n=0)\n");

    fprintf(fgcv03,"# GCV-03 rows (units: Gaussian current of the ECSIM field equations; build %s). Row n = transition n -> n+1.\n",P.unit_mode.c_str());
    fprintf(fgcv03,"# J_solve,c = Jhat_c + E_conv sum_d M_cd E^{n+theta}_d at every real corner c (Jhat, M deposited for this transition)\n");
    fprintf(fgcv03,"# columns: 1 n   2-4 <J_solve>   5 max_c|J_solve,c-<J_solve>|   6-8 <Jhat>   9-11 <E_conv M E^theta>   12 max_c|Jhat_c-<Jhat>|\n");
    fprintf(fgcv03,"#          13-21 <K> = <sum_d M_cd> (row-major 3x3)   22 max_c ||K_c-<K>||_F\n");

    fprintf(fgcv03v2,"# GCV-03 v2 rows (README section 18.2; Gaussian current of the field equations; build %s). Row n = transition n -> n+1.\n",P.unit_mode.c_str());
    fprintf(fgcv03v2,"# J_push,c = sum_p q_G w length_conv V_bar_p W_c(X_p^deposit)/(h length_conv)^3 (CIC, per marker); J_solve,c as in gcv05_gcv03.dat\n");
    fprintf(fgcv03v2,"# columns: 1 n   2 max_c|J_solve,c-J_push,c|   3-5 <J_push>   6 max_c|J_push,c-<J_push>|   7-9 <J_push> of the GC electrons\n");
    fprintf(fgcv03v2,"#          10 paired electrons  11 paired ions  12 snapshot records not paired  13 records paired more than once\n");
    fprintf(fgcv03v2,"#          14 markers without a record  15 max pairing distance/(h/N_l)  16 max_c|J_solve,c|\n");
  }

  //time level 0
  Diagnostics(0);
#ifdef AMPS_GCV10_WAVE
  if (WaveSeed::Enabled()) WaveSeed::Observe(0);
#endif

  //GCV-03, transition 0 -> 1: the deposit that ECSIM::TimeStep makes in its first call, obtained with the same
  //production calls in the same order as PIC::TimeStep (periodic particle exchange, ghost-block update, deposit)
  PIC::BC::ExternalBoundary::Periodic::ExchangeParticles();
  PIC::Parallel::UpdateGhostBlockData();
  PIC::FieldSolver::Electromagnetic::ECSIM::UpdateJMassMatrix();
  TakeSnapshot();
  TakeMarkerSnapshot();   //v2: pre-step marker state (deposit positions, v_par^0, v^0)
#ifdef AMPS_GCV10_PREFLIGHT
  EnergyTrace::Open();
  EnergyTrace::State(0);
#endif

  for (int n=1;n<=P.n_steps;n++) {
#ifdef AMPS_GCV10_PREFLIGHT
    EnergyTrace::step=n-1;
#endif
    PIC::TimeStep();

    //as in the existing periodic ECSIM drivers (test/srcFastWave/main.cpp): refresh the periodic 'ghost' blocks
    PIC::BC::ExternalBoundary::UpdateData();

    WriteGCV03Row(n-1);   //uses the snapshot taken before this step and E^{n-1+theta} of this step
    WriteGCV03v2Row(n-1); //v2: per-marker push current (marker snapshot before this step + state after it)
    WriteSolverRow(n);    //v3: true residual and iterations of the field solve of this step (read-only)
    Diagnostics(n);
#ifdef AMPS_GCV10_WAVE
    if (WaveSeed::Enabled()) WaveSeed::Observe(n);
#endif
#ifdef AMPS_GCV10_PREFLIGHT
    EnergyTrace::State(n);
#endif
    TakeSnapshot();       //deposit made at the end of this step, used by the next one
    TakeMarkerSnapshot(); //v2: marker state at that deposit
  }
#ifdef AMPS_GCV10_PREFLIGHT
  EnergyTrace::Close();
#endif

  if (PIC::ThisThread==0) {
    fprintf(fdiag,"# GCV05_COMPLETED %d\n",P.n_steps);
    fprintf(fgcv03,"# GCV05_COMPLETED %d\n",P.n_steps);
    fprintf(fgcv03v2,"# GCV05_COMPLETED %d\n",P.n_steps);
    fclose(fdiag);
    fclose(fgcv03);
    fclose(fgcv03v2);
    if (fsolver!=NULL) {
      fprintf(fsolver,"# GCV05_COMPLETED %d\n",P.n_steps);
      fclose(fsolver);
    }
    printf("GCV05: completed %d steps\n",P.n_steps);
  }

  MPI_Finalize();
  return EXIT_SUCCESS;
}

#endif // AMPS_SW1_PURE_ORBIT
