/*
 * GCV-06 (provisional label) -- production-path driver for the parallel-propagating (k || B0)
 * transverse (whistler) mode with implicit guiding-centre (GC) electrons and full-orbit cold ions
 * in AMPS/ECSIM (Phase 1, src/pic/gyro/PHASE1_DESIGN.md).  Specification: README.md (this directory).
 *
 * What the driver does (and does NOT do)
 * --------------------------------------
 *  - Triply periodic box (production periodic-mesh generator), cells h^3, NX x NY x NZ real cells,
 *    uniform B0 || z at the centre nodes plus a transverse perturbation that varies only along z,
 *    E at the corner nodes, quiet start: every cell holds the same regular sub-lattice of particles of
 *    each species (ppc_x * ppc_y * ppc_z, declared lattice offsets).
 *  - Initial condition: a single Fourier mode exp(i k (z - zmin)) whose complex amplitudes (E_perp,
 *    B_perp, and the velocity of each FO sub-lattice plane) are read from the parameter file written by
 *    oracle/gcv06_oracle.py (an eigenvector of the discrete propagator, or an E-only state).
 *    GC electrons start with v_par = 0, mu = 0, V = 0, v_drift = 0.
 *  - It advances the system ONLY through PIC::TimeStep() (ECSIM::TimeStep, the mover loop, the
 *    periodic exchange and ECSIM::UpdateJMassMatrix).  GC species are routed by the production ECSIM
 *    mover dispatch; the driver contains no force law, no deposit, no field update and no push.
 *  - Read-only diagnostics after every step: x-y plane averages of E (corners), B (centres) and of the
 *    particle velocities per z sub-lattice plane, the x-y non-uniformity, particle accounting, and raw
 *    quadratic sums from which the checker forms the discrete energy.
 *
 * Production switches set by the driver (thin adapter, documented in README section 2):
 *  - PIC::GYROKINETIC::SetGuidingCenterSpecies(electron, electron_model==GC)
 *  - PIC::GYROKINETIC::Implicit::PolarizationEnabled = (polarization==on)          (GC runs only)
 *  - PIC::FieldSolver::Electromagnetic::ECSIM::AllowExperimentalGuidingCenterCoupling = true (GC runs only)
 *  - PIC::CPLR::FLUID::EFieldTol / EFieldIter (GMRES controls of the test)
 *  - definition v3 only (README section 14): the Phase-1b production solver settings
 *    ECSIM::LinearSolverSettings (tolerance, iterations per GMRES call, restarts by iterative refinement,
 *    BlockJacobiMass right preconditioner, ResidualPolicy Error).  The code that names that API is compiled
 *    only with -D_GCV06_SOLVER_V3_API_ (set by run_gcv06.sh when the tree provides the API); without it the
 *    driver is the v2 driver and a v3 parameter file is refused (exit -> ERROR).
 *
 * Inputs: gcv06.params in the working directory (or $GCV06_PARAMS).
 * Outputs (rank 0): gcv06_code_manifest.txt, gcv06_diag.dat, gcv06_prof.dat (formats in the headers);
 * v3 also gcv06_solver.dat (one row per step from the production LinearSolverReport).
 */

#include "pic.h"
#include "constants.h"
#include "gyro/gc_implicit_response.h"

#include <cerrno>
#include <cstdio>
#include <cstring>
#include <cstdlib>
#include <cmath>
#include <complex>
#include <map>
#include <sstream>
#include <string>
#include <vector>
#include <algorithm>
#include <iostream>
#include <fstream>

#include "meshAMRcutcell.h"
#include "cCutBlockSet.h"
#include "meshAMRgeneric.h"

#include "../../srcInterface/LinearSystemCornerNode.h"
#include "linear_solver_wrapper_c.h"

#include "GCWhistler.dfn"

#include "Exosphere.dfn"
#include "Exosphere.h"

//the energies the ECSIM solver itself reports (pic_field_solver_ecsim.cpp); recorded for information only
extern double TotalParticleEnergy;
extern double TotalWaveEnergy;

//domain limits used by the periodic mesh generator
double xmin[3]={0.0,0.0,0.0};
double xmax[3]={0.0,0.0,0.0};

namespace GCV06 {

  typedef std::complex<double> cplx;

  //---------------------------------------------------------------------------------------------
  //declared run-time inputs (code units of the build: normalized in NORM, SI in SI mode)
  struct cParams {
    std::string case_id,unit_mode,electron_model,polarization,init;
    int n_steps=-1;
    double dt=-1.0;
    double xmin[3]={0,0,0},xmax[3]={0,0,0};
    int cells[3]={-1,-1,-1};
    int ppc[3]={-1,-1,-1};
    double lattice_offset_electron[3]={-1,-1,-1},lattice_offset_ion[3]={-1,-1,-1};
    double number_density=-1.0;
    double B0[3]={0,0,0};
    double k=0.0;
    double solver_tol=-1.0;
    int solver_max_iter=-1;
    //definition v3 (README section 14): production solver configuration; v2 keeps the production defaults
    std::string definition="v2";
    int solver_max_restarts=0;
    std::string solver_preconditioner="None",solver_residual_policy="Report";
    cplx icE[2],icB[2];
    std::vector<cplx> icV[2][2];  //[species 0=electron,1=ion][component x,y][sub-lattice plane c]
  } P;

  double h=0.0;              //cell size (cubic cells)
  int iElectron=-1,iIon=-1;  //species indices
  bool ElectronGC=false;
  long int nExpected[2]={0,0};

  void Fatal(int line,const std::string& msg) {
    exit(line,__FILE__,("GCV06: "+msg).c_str());
  }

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

    auto get=[&](const std::string& key,size_t n)->const std::vector<std::string>& {
      auto it=kv.find(key);
      if (it==kv.end() || it->second.size()!=n) Fatal(__LINE__,"missing/invalid parameter "+key);
      return it->second;
    };
    auto num=[&](const std::string& s)->double {
      char *end=NULL;
      errno=0;
      double v=strtod(s.c_str(),&end);
      if (errno!=0 || end==s.c_str() || *end!='\0' || !std::isfinite(v)) Fatal(__LINE__,"cannot parse number '"+s+"'");
      return v;
    };
    auto inum=[&](const std::string& s)->int {
      double v=num(s);
      if (v!=floor(v)) Fatal(__LINE__,"integer expected: '"+s+"'");
      return (int)v;
    };

    P.case_id=get("case_id",1)[0];
    P.unit_mode=get("unit_mode",1)[0];
    P.electron_model=get("electron_model",1)[0];
    P.polarization=get("polarization",1)[0];
    P.init=get("init",1)[0];
    P.n_steps=inum(get("n_steps",1)[0]);
    P.dt=num(get("dt",1)[0]);
    P.number_density=num(get("number_density",1)[0]);
    P.k=num(get("wave_number",1)[0]);
    P.solver_tol=num(get("solver_tol",1)[0]);
    P.solver_max_iter=inum(get("solver_max_iter",1)[0]);

    //definition v3: all solver keys required; v2: none of them may appear (nothing is silently ignored)
    if (kv.find("definition")!=kv.end()) P.definition=get("definition",1)[0];
    if (P.definition!="v2" && P.definition!="v3") Fatal(__LINE__,"definition must be v2 or v3");

    const char *v3keys[3]={"solver_max_restarts","solver_preconditioner","solver_residual_policy"};
    for (int i=0;i<3;i++) {
      bool present=(kv.find(v3keys[i])!=kv.end());
      if (present!=(P.definition=="v3")) Fatal(__LINE__,std::string("parameter ")+v3keys[i]+((P.definition=="v3") ? " missing (definition v3)" : " is allowed only with definition v3"));
    }

    if (P.definition=="v3") {
      P.solver_max_restarts=inum(get("solver_max_restarts",1)[0]);
      P.solver_preconditioner=get("solver_preconditioner",1)[0];
      P.solver_residual_policy=get("solver_residual_policy",1)[0];
      if (P.solver_max_restarts<0) Fatal(__LINE__,"solver_max_restarts must be >= 0");
      if (P.solver_preconditioner!="None" && P.solver_preconditioner!="BlockJacobiMass" && P.solver_preconditioner!="BlockJacobiFull")
        Fatal(__LINE__,"solver_preconditioner must be None, BlockJacobiMass or BlockJacobiFull");
      if (P.solver_residual_policy!="Report" && P.solver_residual_policy!="Warn" && P.solver_residual_policy!="Error")
        Fatal(__LINE__,"solver_residual_policy must be Report, Warn or Error");
    }

    for (int d=0;d<3;d++) {
      P.xmin[d]=num(get("xmin",3)[d]);
      P.xmax[d]=num(get("xmax",3)[d]);
      P.cells[d]=inum(get("cells",3)[d]);
      P.ppc[d]=inum(get("ppc",3)[d]);
      P.lattice_offset_electron[d]=num(get("lattice_offset_electron",3)[d]);
      P.lattice_offset_ion[d]=num(get("lattice_offset_ion",3)[d]);
      P.B0[d]=num(get("B0",3)[d]);
      if (!(P.lattice_offset_electron[d]>0.0 && P.lattice_offset_electron[d]<1.0 &&
            P.lattice_offset_ion[d]>0.0 && P.lattice_offset_ion[d]<1.0)) Fatal(__LINE__,"lattice offsets must be in (0,1)");
    }

    for (int d=0;d<2;d++) {
      const std::vector<std::string>& e=get("ic_E",4);
      const std::vector<std::string>& b=get("ic_B",4);
      P.icE[d]=cplx(num(e[2*d]),num(e[2*d+1]));
      P.icB[d]=cplx(num(b[2*d]),num(b[2*d+1]));
    }

    for (int s=0;s<2;s++) for (int c=0;c<P.ppc[2];c++) {
      char key[64];
      sprintf(key,"ic_v_%s_%d",(s==0) ? "electron" : "ion",c);
      const std::vector<std::string>& v=get(key,4);
      for (int d=0;d<2;d++) P.icV[s][d].push_back(cplx(num(v[2*d]),num(v[2*d+1])));
    }

    if (P.n_steps<1 || !(P.dt>0.0) || !(P.number_density>0.0) || !(P.solver_tol>0.0) || P.solver_max_iter<1 || !(P.k>0.0))
      Fatal(__LINE__,"invalid parameter values");
    if (P.electron_model!="GC" && P.electron_model!="FO") Fatal(__LINE__,"electron_model must be GC or FO");
    if (P.polarization!="on" && P.polarization!="off") Fatal(__LINE__,"polarization must be on or off");
    if (P.B0[0]!=0.0 || P.B0[1]!=0.0 || !(P.B0[2]>0.0)) Fatal(__LINE__,"B0 must be along +z (k || B0)");

    //the compiled unit mode must be the declared one
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
    if (P.unit_mode!="NORM") Fatal(__LINE__,"executable built with _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_ but the parameter file declares "+P.unit_mode);
#elif _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_SI_
    if (P.unit_mode!="SI") Fatal(__LINE__,"executable built with _PIC_FIELD_SOLVER_INPUT_UNIT_SI_ but the parameter file declares "+P.unit_mode);
#else
#error "GCV06: unknown _PIC_FIELD_SOLVER_INPUT_UNIT_"
#endif

    //cubic cells, mesh of the declared size
    h=(P.xmax[2]-P.xmin[2])/P.cells[2];
    for (int d=0;d<3;d++) {
      double hd=(P.xmax[d]-P.xmin[d])/P.cells[d];
      if (fabs(hd-h)>1.0e-12*h) Fatal(__LINE__,"the cells must be cubic");
      if (P.cells[d]!=2*((d==0) ? _BLOCK_CELLS_X_ : ((d==1) ? _BLOCK_CELLS_Y_ : _BLOCK_CELLS_Z_)))
        Fatal(__LINE__,"cells per direction must be 2*BlockCells (2 real blocks per direction of the periodic mesh)");
    }

    //k must be a Fourier mode of the periodic box
    double m=P.k*(P.xmax[2]-P.xmin[2])/(2.0*Pi);
    if (fabs(m-floor(m+0.5))>1.0e-9) Fatal(__LINE__,"wave_number is not a Fourier mode of the box");
  }

  //---------------------------------------------------------------------------------------------
  //Phase-1b solver API adapter (README sections 14.2 and 15).  This block is the ONLY code that names the
  //production settings/report objects (ECSIM::LinearSolverSettings, ECSIM::LinearSolverReport, src/pic/pic.h);
  //it is compiled only when the tree provides them (-D_GCV06_SOLVER_V3_API_).
  //Nothing here changes a solver result: it sets the declared configuration and reads the report back.
#ifdef _GCV06_SOLVER_V3_API_
  namespace SolverAPI {
    //names of the integrated Phase-1b API (src/pic/pic.h, src/pic/ecsim/README.md section 5; README section 15)
    namespace E=PIC::FieldSolver::Electromagnetic::ECSIM;

    void Apply() {
      E::LinearSolverSettings.Tol=P.solver_tol;                  //> 0: used as is (<= 0 would mean EFieldTol)
      E::LinearSolverSettings.MaxIterPerCall=P.solver_max_iter;  //> 0: used as is (<= 0 would mean EFieldIter)
      E::LinearSolverSettings.MaxRestarts=P.solver_max_restarts;

      if (P.solver_preconditioner=="None") E::LinearSolverSettings.Preconditioner=E::LinearSolverPreconditioner::None;
      else if (P.solver_preconditioner=="BlockJacobiMass") E::LinearSolverSettings.Preconditioner=E::LinearSolverPreconditioner::BlockJacobiMass;
      else E::LinearSolverSettings.Preconditioner=E::LinearSolverPreconditioner::BlockJacobiFull;

      if (P.solver_residual_policy=="Report") E::LinearSolverSettings.ResidualPolicy=E::LinearSolverResidualPolicy::Report;
      else if (P.solver_residual_policy=="Warn") E::LinearSolverSettings.ResidualPolicy=E::LinearSolverResidualPolicy::Warn;
      else E::LinearSolverSettings.ResidualPolicy=E::LinearSolverResidualPolicy::Error;
    }

    //read back what the production code will use (manifest; the checker compares with the declaration)
    void ReadBack(double& tol,int& maxit,int& maxrest,std::string& prec,std::string& pol) {
      tol=E::LinearSolverSettings.EffectiveTol();
      maxit=E::LinearSolverSettings.EffectiveMaxIterPerCall();
      maxrest=E::LinearSolverSettings.MaxRestarts;
      prec=E::LinearSolverPreconditionerName(E::LinearSolverSettings.Preconditioner);
      pol=E::LinearSolverResidualPolicyName(E::LinearSolverSettings.ResidualPolicy);
    }

    //report of the last solve (MPI-global, identical on every rank): true relative residual |b-Ax|_2/|b|_2,
    //GMRES calls (1 + restarts used), GMRES iterations summed over the calls, status (0 Converged,
    //1 NotConverged, 2 NonFinite, 3 NotRun), true residual after the first call, calls stopped at the
    //per-call cap, |b|_2, index of the solve
    void Report(double& rho,int& ncalls,int& niter,int& status,double& rho_first,int& ncap,double& rhsnorm,long int& isolve) {
      const E::cLinearSolverReport& R=E::LinearSolverReport;

      rho=R.RelativeResidual;
      ncalls=R.nGmresCalls;
      niter=R.nGmresIterations;
      switch (R.Status) {
      case E::LinearSolverStatus::Converged: status=0; break;
      case E::LinearSolverStatus::NotConverged: status=1; break;
      case E::LinearSolverStatus::NonFinite: status=2; break;
      default: status=3;
      }
      rho_first=R.RelativeResidualFirstCall;
      ncap=R.nCallsAtIterationCap;
      rhsnorm=R.RhsNorm;
      isolve=R.iSolve;
    }
  }
#endif

  //apply the declared solver configuration (v2: the production defaults stay, except EFieldTol/EFieldIter)
  void ConfigureSolver() {
    PIC::CPLR::FLUID::EFieldTol=P.solver_tol;
    PIC::CPLR::FLUID::EFieldIter=P.solver_max_iter;

    if (P.definition=="v3") {
#ifdef _GCV06_SOLVER_V3_API_
      SolverAPI::Apply();
#else
      Fatal(__LINE__,"definition v3 requires the Phase-1b solver API (build with -D_GCV06_SOLVER_V3_API_ in a tree that provides ECSIM::LinearSolverSettings)");
#endif
    }
  }

  //v3: one row per step from the production solver report (rank 0); flushed so that a run stopped by
  //ResidualPolicy Error keeps the rows up to the failing step
  FILE *fsolver=NULL;

  void WriteSolverReport(int n) {
#ifdef _GCV06_SOLVER_V3_API_
    if (P.definition!="v3" || PIC::ThisThread!=0) return;
    double rho,rho_first,rhsnorm;
    int ncalls,niter,status,ncap;
    long int isolve;

    SolverAPI::Report(rho,ncalls,niter,status,rho_first,ncap,rhsnorm,isolve);
    fprintf(fsolver,"%d %.17e %d %d %d %.17e %d %.17e %ld\n",n,rho,ncalls,niter,status,rho_first,ncap,rhsnorm,isolve);
    fflush(fsolver);
#endif
  }

  //---------------------------------------------------------------------------------------------
  bool IsPeriodicGhostBlock(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node) {
    for (int iface=0;iface<6;iface++) if (node->GetNeibFace(iface,0,0,PIC::Mesh::mesh)==NULL) return true;
    return false;
  }

  double LocalResolution(double *x) {
    return 1.05*sqrt(3.0)*h;
  }

  double LocalTimeStep(int spec,cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *startNode) {
    return P.dt;
  }

  //---------------------------------------------------------------------------------------------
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
        if (node->xmin[d]<P.xmin[d]-1.0e-9*h || node->xmax[d]>P.xmax[d]+1.0e-9*h) nBadLocal++;
      }
    }

    MPI_Allreduce(&nRealLocal,&nRealGlobal,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(&nBadLocal,&nBadGlobal,1,MPI_INT,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);

    if (nRealGlobal!=8 || nBadGlobal!=0) {
      char msg[400];
      sprintf(msg,"the generated mesh is not the declared one: real blocks=%i (expected 8), inconsistent block geometries=%i",nRealGlobal,nBadGlobal);
      Fatal(__LINE__,msg);
    }
  }

  //---------------------------------------------------------------------------------------------
  //single Fourier mode: Re(a exp(i k (z - zmin)))
  inline double Mode(const cplx& a,double z) {
    return std::real(a*std::exp(cplx(0.0,P.k*(z-P.xmin[2]))));
  }

  //initial fields on every allocated node of the local blocks (ghost cells and periodic ghost blocks
  //included: the mode is periodic in z, so each image takes its own value); UpdateData() afterwards
  void SetIC() {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL) continue;
      const double dz=(node->xmax[2]-node->xmin[2])/_BLOCK_CELLS_Z_;

      for (int k=-_GHOST_CELLS_Z_;k<=_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++) for (int j=-_GHOST_CELLS_Y_;j<=_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++) for (int i=-_GHOST_CELLS_X_;i<=_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
        PIC::Mesh::cDataCornerNode *CornerNode=node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(i,j,k));
        if (CornerNode==NULL) continue;

        const double z=node->xmin[2]+k*dz;
        const double E[3]={Mode(P.icE[0],z),Mode(P.icE[1],z),0.0};
        char *offset=CornerNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset;

        for (int d=0;d<3;d++) {
          ((double*)(offset+CurrentEOffset))[d]=E[d];
          ((double*)(offset+OffsetE_HalfTimeStep))[d]=E[d];
        }
      }

      for (int k=-_GHOST_CELLS_Z_;k<_BLOCK_CELLS_Z_+_GHOST_CELLS_Z_;k++) for (int j=-_GHOST_CELLS_Y_;j<_BLOCK_CELLS_Y_+_GHOST_CELLS_Y_;j++) for (int i=-_GHOST_CELLS_X_;i<_BLOCK_CELLS_X_+_GHOST_CELLS_X_;i++) {
        PIC::Mesh::cDataCenterNode *CenterNode=node->block->GetCenterNode(PIC::Mesh::mesh->getCenterNodeLocalNumber(i,j,k));
        if (CenterNode==NULL) continue;

        const double z=node->xmin[2]+(k+0.5)*dz;
        const double B[3]={P.B0[0]+Mode(P.icB[0],z),P.B0[1]+Mode(P.icB[1],z),P.B0[2]};
        char *offset=CenterNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset;

        ((double*)(offset+CurrentBOffset))[BxOffsetIndex]=B[0];
        ((double*)(offset+CurrentBOffset))[ByOffsetIndex]=B[1];
        ((double*)(offset+CurrentBOffset))[BzOffsetIndex]=B[2];
        ((double*)(offset+PrevBOffset))[BxOffsetIndex]=B[0];
        ((double*)(offset+PrevBOffset))[ByOffsetIndex]=B[1];
        ((double*)(offset+PrevBOffset))[BzOffsetIndex]=B[2];
      }
    }

    PIC::BC::ExternalBoundary::UpdateData();
  }

  //---------------------------------------------------------------------------------------------
  //quiet start: in every cell of every real block ppc_x*ppc_y*ppc_z particles per species at
  //x_d = x_cell_min_d + h (i_d + f_d)/ppc_d;  FO: v = Re(u_c exp(i k (z_p - zmin))) (x,y), v_z = 0
  //(c = z sub-lattice index);  GC: v = 0, v_par = 0, mu = 0, v_normal = 0, v_drift = 0
  long int PrepopulateDomain() {
    namespace PB=PIC::ParticleBuffer;
    const int nCell[3]={_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_};
    long int nLocal=0,nGlobal=0;

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL || node->Thread!=PIC::ThisThread || IsPeriodicGhostBlock(node)) continue;

      for (int kc=0;kc<nCell[2];kc++) for (int jc=0;jc<nCell[1];jc++) for (int ic=0;ic<nCell[0];ic++) {
        const int ind[3]={ic,jc,kc};

        for (int s=0;s<2;s++) {
          int spec=(s==0) ? iElectron : iIon;
          const bool gc=(s==0) && ElectronGC;
          double *f=(s==0) ? P.lattice_offset_electron : P.lattice_offset_ion;

          for (int c=0;c<P.ppc[2];c++) for (int b=0;b<P.ppc[1];b++) for (int a=0;a<P.ppc[0];a++) {
            const int sub[3]={a,b,c};
            double x[3],v[3]={0.0,0.0,0.0};

            for (int d=0;d<3;d++) x[d]=node->xmin[d]+h*(ind[d]+(sub[d]+f[d])/P.ppc[d]);

            if (!gc) {
              v[0]=Mode(P.icV[s][0][c],x[2]);
              v[1]=Mode(P.icV[s][1][c],x[2]);
            }

            long int ptr=PB::InitiateParticle(x,v,NULL,&spec,NULL,_PIC_INIT_PARTICLE_MODE__ADD2LIST_,(void*)node);

#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_
            if (gc) {
              PB::byte *pd=PB::GetParticleDataPointer(ptr);
              double vdrift[3]={0.0,0.0,0.0};

              PB::SetVParallel(0.0,pd);
              PB::SetVNormal(0.0,pd);
              PB::SetMagneticMoment(0.0,pd);
              PIC::GYROKINETIC::SetV_drift(vdrift,pd);
            }
#endif

            nLocal++;
          }
        }
      }
    }

    MPI_Allreduce(&nLocal,&nGlobal,1,MPI_LONG,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    return nGlobal;
  }

  //---------------------------------------------------------------------------------------------
  //read-only diagnostics of the state after time level n
  FILE *fdiag=NULL,*fprof=NULL;

  //global z-plane index of a node-local index k (cells/corners/centres of a real block)
  inline int PlaneIndex(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node,int k) {
    return (int)floor((node->xmin[2]-P.xmin[2])/h+0.5)+k;
  }

  //z plane and sub-lattice plane of a particle: jz = floor((z-zmin)/h), c = floor(frac*ppc_z)
  inline void ParticlePlane(double z,int& jz,int& c) {
    double s=(z-P.xmin[2])/h;
    jz=(int)floor(s);
    c=(int)floor((s-jz)*P.ppc[2]);
    if (jz<0) jz=0;
    if (jz>=P.cells[2]) jz=P.cells[2]-1;
    if (c<0) c=0;
    if (c>=P.ppc[2]) c=P.ppc[2]-1;
  }

  //trilinear interpolation of the corner E at x (cell (i,j,k) of node); diagnostic only
  void CornerE(cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node,int i,int j,int k,double *x,double *E) {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
    double w[3];
    w[0]=(x[0]-(node->xmin[0]+i*h))/h;
    w[1]=(x[1]-(node->xmin[1]+j*h))/h;
    w[2]=(x[2]-(node->xmin[2]+k*h))/h;
    for (int d=0;d<3;d++) E[d]=0.0;

    for (int c=0;c<2;c++) for (int b=0;b<2;b++) for (int a=0;a<2;a++) {
      double wt=((a==0) ? 1.0-w[0] : w[0])*((b==0) ? 1.0-w[1] : w[1])*((c==0) ? 1.0-w[2] : w[2]);
      PIC::Mesh::cDataCornerNode *cn=node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(i+a,j+b,k+c));
      double *e=(double*)(cn->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+CurrentEOffset);
      for (int d=0;d<3;d++) E[d]+=wt*e[d];
    }
  }

  void Diagnostics(int n) {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
    const int Nz=P.cells[2],Nc=P.ppc[2];

    //plane accumulators: E[Nz][3]+count, B[Nz][3]+count, particles [s][Nz][Nc][3 v + vpar + count]
    const int nE=4*Nz,nB=4*Nz,nPart=2*Nz*Nc*5;
    //scalars: 0 sumE2, 1 sumdB2, 2 sum|v|^2 ion, 3 sum|v|^2 electron(FO), 4 sum|E_perp(X)|^2 GC,
    //5 sum v_par^2 GC, 6 N_e, 7 N_i, 8 ghost-block particles, 9 real corners
    const int nS=10;
    std::vector<double> buf(nE+nB+nPart+nS,0.0),bufG(nE+nB+nPart+nS,0.0);
    double *sE=buf.data(),*sB=sE+nE,*sP=sB+nB,*sS=sP+nPart;
    double mx[4]={0,0,0,0},mxG[4];  //max |E_z|, max |B_z-B0z|, max |v_z| (FO), max |v_par| (GC)

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL) continue;
      const bool ghost=IsPeriodicGhostBlock(node);

      for (int k=0;k<_BLOCK_CELLS_Z_;k++) for (int j=0;j<_BLOCK_CELLS_Y_;j++) for (int i=0;i<_BLOCK_CELLS_X_;i++) {
        long int ptr=node->block->FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];

        while (ptr!=-1) {
          if (ghost) sS[8]+=1.0;
          else {
            double v[3],x[3];
            int spec=PIC::ParticleBuffer::GetI(ptr);
            int s=(spec==iElectron) ? 0 : 1;
            int jz,c;

            PIC::ParticleBuffer::GetV(v,ptr);
            PIC::ParticleBuffer::GetX(x,ptr);
            ParticlePlane(x[2],jz,c);
            double *a=sP+5*((s*Nz+jz)*Nc+c);
            for (int d=0;d<3;d++) a[d]+=v[d];
            a[4]+=1.0;
            sS[6+s]+=1.0;

            if (s==0 && ElectronGC) {
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_
              double vpar=PIC::ParticleBuffer::GetVParallel(ptr);
              a[3]+=vpar;
              sS[5]+=vpar*vpar;
              mx[3]=std::max(mx[3],fabs(vpar));
#endif
              double E[3];
              CornerE(node,i,j,k,x,E);
              sS[4]+=E[0]*E[0]+E[1]*E[1];   //b0 = z: |E x b0|^2 = E_x^2 + E_y^2
            }
            else {
              sS[(s==1) ? 2 : 3]+=v[0]*v[0]+v[1]*v[1]+v[2]*v[2];
              mx[2]=std::max(mx[2],fabs(v[2]));
            }
          }

          ptr=PIC::ParticleBuffer::GetNext(ptr);
        }

        if (ghost) continue;
        const int jz=PlaneIndex(node,k);

        PIC::Mesh::cDataCornerNode *CornerNode=node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(i,j,k));
        double *E=(double*)(CornerNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+CurrentEOffset);
        for (int d=0;d<3;d++) sE[4*jz+d]+=E[d];
        sE[4*jz+3]+=1.0;
        sS[0]+=E[0]*E[0]+E[1]*E[1]+E[2]*E[2];
        sS[9]+=1.0;
        mx[0]=std::max(mx[0],fabs(E[2]));

        PIC::Mesh::cDataCenterNode *CenterNode=node->block->GetCenterNode(PIC::Mesh::mesh->getCenterNodeLocalNumber(i,j,k));
        double *B=(double*)(CenterNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+CurrentBOffset);
        const double dB[3]={B[BxOffsetIndex]-P.B0[0],B[ByOffsetIndex]-P.B0[1],B[BzOffsetIndex]-P.B0[2]};
        for (int d=0;d<3;d++) sB[4*jz+d]+=dB[d];
        sB[4*jz+3]+=1.0;
        sS[1]+=dB[0]*dB[0]+dB[1]*dB[1]+dB[2]*dB[2];
        mx[1]=std::max(mx[1],fabs(dB[2]));
      }
    }

    MPI_Allreduce(buf.data(),bufG.data(),(int)buf.size(),MPI_DOUBLE,MPI_SUM,MPI_GLOBAL_COMMUNICATOR);
    MPI_Allreduce(mx,mxG,4,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);
    double *gE=bufG.data(),*gB=gE+nE,*gP=gB+nB,*gS=gP+nPart;

    //plane means
    std::vector<double> mE(3*Nz),mB(3*Nz),mP(2*Nz*Nc*4,0.0);
    for (int jz=0;jz<Nz;jz++) for (int d=0;d<3;d++) {
      mE[3*jz+d]=(gE[4*jz+3]>0) ? gE[4*jz+d]/gE[4*jz+3] : 0.0;
      mB[3*jz+d]=(gB[4*jz+3]>0) ? gB[4*jz+d]/gB[4*jz+3] : 0.0;
    }
    for (int l=0;l<2*Nz*Nc;l++) for (int d=0;d<4;d++) mP[4*l+d]=(gP[5*l+4]>0) ? gP[5*l+d]/gP[5*l+4] : 0.0;

    //pass 2: largest deviation from the x-y plane means (E, B, ion v, electron v/V)
    double dev[4]={0,0,0,0},devG[4];

    for (int nLocalNode=0;nLocalNode<PIC::DomainBlockDecomposition::nLocalBlocks;nLocalNode++) {
      cTreeNodeAMR<PIC::Mesh::cDataBlockAMR> *node=PIC::DomainBlockDecomposition::BlockTable[nLocalNode];
      if (node->block==NULL || IsPeriodicGhostBlock(node)) continue;

      for (int k=0;k<_BLOCK_CELLS_Z_;k++) for (int j=0;j<_BLOCK_CELLS_Y_;j++) for (int i=0;i<_BLOCK_CELLS_X_;i++) {
        long int ptr=node->block->FirstCellParticleTable[i+_BLOCK_CELLS_X_*(j+_BLOCK_CELLS_Y_*k)];

        while (ptr!=-1) {
          double v[3],x[3],t=0.0;
          int spec=PIC::ParticleBuffer::GetI(ptr);
          int s=(spec==iElectron) ? 0 : 1;
          int jz,c;

          PIC::ParticleBuffer::GetV(v,ptr);
          PIC::ParticleBuffer::GetX(x,ptr);
          ParticlePlane(x[2],jz,c);
          double *m=mP.data()+4*((s*Nz+jz)*Nc+c);
          for (int d=0;d<3;d++) t+=pow(v[d]-m[d],2);
          dev[(s==1) ? 2 : 3]=std::max(dev[(s==1) ? 2 : 3],sqrt(t));

          ptr=PIC::ParticleBuffer::GetNext(ptr);
        }

        const int jz=PlaneIndex(node,k);
        PIC::Mesh::cDataCornerNode *CornerNode=node->block->GetCornerNode(PIC::Mesh::mesh->getCornerNodeLocalNumber(i,j,k));
        double *E=(double*)(CornerNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::ElectricField.RelativeOffset+CurrentEOffset);
        double t=0.0;
        for (int d=0;d<3;d++) t+=pow(E[d]-mE[3*jz+d],2);
        dev[0]=std::max(dev[0],sqrt(t));

        PIC::Mesh::cDataCenterNode *CenterNode=node->block->GetCenterNode(PIC::Mesh::mesh->getCenterNodeLocalNumber(i,j,k));
        double *B=(double*)(CenterNode->GetAssociatedDataBufferPointer()+PIC::CPLR::DATAFILE::Offset::MagneticField.RelativeOffset+CurrentBOffset);
        t=pow(B[BxOffsetIndex]-P.B0[0]-mB[3*jz],2)+pow(B[ByOffsetIndex]-P.B0[1]-mB[3*jz+1],2)+pow(B[BzOffsetIndex]-P.B0[2]-mB[3*jz+2],2);
        dev[1]=std::max(dev[1],sqrt(t));
      }
    }

    MPI_Allreduce(dev,devG,4,MPI_DOUBLE,MPI_MAX,MPI_GLOBAL_COMMUNICATOR);

    if (PIC::ThisThread==0) {
      double t=n*PIC::ParticleWeightTimeStep::GlobalTimeStep[0];
      double codeParticleEnergy=(n==0) ? 0.0 : TotalParticleEnergy;
      double codeWaveEnergy=(n==0) ? 0.0 : TotalWaveEnergy;

      fprintf(fdiag,"%d %.17e",n,t);
      for (int i=0;i<6;i++) fprintf(fdiag," %.17e",gS[i]);
      fprintf(fdiag," %.0f %.0f %.0f %.0f",gS[6],gS[7],gS[8],gS[9]);
      for (int i=0;i<4;i++) fprintf(fdiag," %.17e",devG[i]);
      for (int i=0;i<4;i++) fprintf(fdiag," %.17e",mxG[i]);
      fprintf(fdiag," %.17e %.17e\n",codeParticleEnergy,codeWaveEnergy);
      fflush(fdiag);

      fprintf(fprof,"%d",n);
      for (int i=0;i<3*Nz;i++) fprintf(fprof," %.17e",mE[i]);
      for (int i=0;i<3*Nz;i++) fprintf(fprof," %.17e",mB[i]);
      for (int i=0;i<2*Nz*Nc*4;i++) fprintf(fprof," %.17e",mP[i]);
      for (int l=0;l<2*Nz*Nc;l++) fprintf(fprof," %.0f",gP[5*l+4]);
      fprintf(fprof,"\n");
      fflush(fprof);
    }
  }

  //---------------------------------------------------------------------------------------------
  void WriteManifest() {
    using namespace PIC::FieldSolver::Electromagnetic::ECSIM;
    if (PIC::ThisThread!=0) return;

    FILE *f=fopen("gcv06_code_manifest.txt","w");
    if (f==NULL) Fatal(__LINE__,"cannot create gcv06_code_manifest.txt");

    char sym[2][_MAX_STRING_LENGTH_PIC_];
    PIC::MolecularData::GetChemSymbol(sym[0],iElectron);
    PIC::MolecularData::GetChemSymbol(sym[1],iIon);

    fprintf(f,"case_id %s\n",P.case_id.c_str());
    fprintf(f,"unit_mode %s\n",P.unit_mode.c_str());
#if _PIC_FIELD_SOLVER_INPUT_UNIT_ == _PIC_FIELD_SOLVER_INPUT_UNIT_NORM_
    fprintf(f,"compiled_unit_mode NORM\n");
#else
    fprintf(f,"compiled_unit_mode SI\n");
#endif
    fprintf(f,"electron_model %s\n",P.electron_model.c_str());
    fprintf(f,"electron_is_gc_species %d\n",(int)ElectronGC);
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_
    fprintf(f,"gyrokinetic_model_mode_on 1\n");
    fprintf(f,"gc_polarization_enabled %d\n",(int)PIC::GYROKINETIC::Implicit::PolarizationEnabled);
    fprintf(f,"allow_experimental_gc_coupling %d\n",(int)AllowExperimentalGuidingCenterCoupling);
#else
    fprintf(f,"gyrokinetic_model_mode_on 0\n");
#endif
    fprintf(f,"avx_instructions_usage_mode %d\n",(int)_AVX_INSTRUCTIONS_USAGE_MODE_);
    fprintf(f,"avx_instructions_usage_mode_off %d\n",(int)_AVX_INSTRUCTIONS_USAGE_MODE__OFF_);
    fprintf(f,"ecsim_mode %d\n",(int)_PIC_ECSIM_MODE_);
    fprintf(f,"ecsim_mode_new %d\n",(int)_PIC_ECSIM_MODE_NEW_);
    fprintf(f,"stencil_number %d\n",(int)_PIC_STENCIL_NUMBER_);
    fprintf(f,"field_solver_b_mode_center %d\n",(int)(_PIC_FIELD_SOLVER_B_MODE_==_PIC_FIELD_SOLVER_B_CENTER_BASED_));
    fprintf(f,"block_cells %d %d %d\n",_BLOCK_CELLS_X_,_BLOCK_CELLS_Y_,_BLOCK_CELLS_Z_);
    fprintf(f,"ghost_cells %d %d %d\n",_GHOST_CELLS_X_,_GHOST_CELLS_Y_,_GHOST_CELLS_Z_);
    fprintf(f,"mpi_ranks %d\n",PIC::nTotalThreads);
    fprintf(f,"electron_species %d %s\n",iElectron,sym[0]);
    fprintf(f,"ion_species %d %s\n",iIon,sym[1]);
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
    fprintf(f,"ecsim_corrCoeff %.17e\n",corrCoeff);
    fprintf(f,"ecsim_LightSpeed %.17e\n",LightSpeed);
    fprintf(f,"ecsim_E_conv %.17e\n",E_conv);
    fprintf(f,"ecsim_B_conv %.17e\n",B_conv);
    fprintf(f,"ecsim_mass_conv %.17e\n",mass_conv);
    fprintf(f,"ecsim_charge_conv %.17e\n",charge_conv);
    fprintf(f,"ecsim_length_conv %.17e\n",length_conv);
    fprintf(f,"units_Si2NoQ %.17e\n",PIC::Units::Factors.Si2NoQ);
    fprintf(f,"units_Si2NoM %.17e\n",PIC::Units::Factors.Si2NoM);
    fprintf(f,"units_si2no_q_electron %.17e\n",picunits::si2no_q(PIC::MolecularData::GetElectricCharge(iElectron),PIC::Units::Factors));
    fprintf(f,"units_si2no_m_electron %.17e\n",picunits::si2no_m(PIC::MolecularData::GetMass(iElectron),PIC::Units::Factors));
    fprintf(f,"units_si2no_q_ion %.17e\n",picunits::si2no_q(PIC::MolecularData::GetElectricCharge(iIon),PIC::Units::Factors));
    fprintf(f,"units_si2no_m_ion %.17e\n",picunits::si2no_m(PIC::MolecularData::GetMass(iIon),PIC::Units::Factors));
    fprintf(f,"solver_EFieldTol %.17e\n",PIC::CPLR::FLUID::EFieldTol);
    fprintf(f,"solver_EFieldIter %.17e\n",PIC::CPLR::FLUID::EFieldIter);
    fprintf(f,"solver_definition %s\n",P.definition.c_str());
#ifdef _GCV06_SOLVER_V3_API_
    if (P.definition=="v3") {
      double tol;
      int maxit,maxrest;
      std::string prec,pol;

      SolverAPI::ReadBack(tol,maxit,maxrest,prec,pol);
      fprintf(f,"solver_settings_tol %.17e\n",tol);
      fprintf(f,"solver_settings_max_iter_per_call %d\n",maxit);
      fprintf(f,"solver_settings_max_restarts %d\n",maxrest);
      fprintf(f,"solver_settings_preconditioner %s\n",prec.c_str());
      fprintf(f,"solver_settings_residual_policy %s\n",pol.c_str());
    }
#endif
    fprintf(f,"cell_size %.17e\n",h);
    fprintf(f,"cells %d %d %d\n",P.cells[0],P.cells[1],P.cells[2]);
    fprintf(f,"ppc %d %d %d\n",P.ppc[0],P.ppc[1],P.ppc[2]);
    fprintf(f,"n_steps %d\n",P.n_steps);
    fprintf(f,"particles_electron %ld\n",nExpected[0]);
    fprintf(f,"particles_ion %ld\n",nExpected[1]);
    fprintf(f,"B0 %.17e %.17e %.17e\n",P.B0[0],P.B0[1],P.B0[2]);
    fprintf(f,"wave_number %.17e\n",P.k);
    fclose(f);
  }
}

using namespace GCV06;

int main(int argc,char **argv) {
  PIC::InitMPI();
  PIC::Init_BeforeParser();

  const char *fparams=getenv("GCV06_PARAMS");
  ReadParams((fparams!=NULL) ? fparams : "gcv06.params");

  for (int d=0;d<3;d++) xmin[d]=P.xmin[d],xmax[d]=P.xmax[d];

  //deterministic run: no random numbers are used; the seed is fixed anyway
  rnd_seed(100);

  PIC::Mesh::mesh->AllowBlockAllocation=false;
  PIC::BC::ExternalBoundary::Periodic::Init(xmin,xmax,LocalResolution);

  if (PIC::Mesh::mesh->ThisThread==0) {
    PIC::Mesh::mesh->buildMesh();
    PIC::Mesh::mesh->saveMeshFile("gcv06_mesh.msh");
    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
  }
  else {
    MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);
    PIC::Mesh::mesh->readMeshFile("gcv06_mesh.msh");
  }

  MPI_Barrier(MPI_GLOBAL_COMMUNICATOR);

  PIC::Mesh::initCellSamplingDataBuffer();
  PIC::Mesh::mesh->CreateNewParallelDistributionLists();
  PIC::Mesh::mesh->AllowBlockAllocation=true;
  PIC::Mesh::mesh->AllocateTreeBlocks();
  PIC::Mesh::mesh->InitCellMeasure();

  PIC::Init_AfterParser();
  PIC::Mover::Init();

  //species: exactly one negative (electron) and one positive (ion) species
  if (PIC::nTotalSpecies!=2) Fatal(__LINE__,"exactly two species are expected");
  for (int s=0;s<2;s++) {
    if (PIC::MolecularData::GetElectricCharge(s)<0.0) iElectron=s;
    if (PIC::MolecularData::GetElectricCharge(s)>0.0) iIon=s;
  }
  if (iElectron<0 || iIon<0) Fatal(__LINE__,"one negative and one positive species are expected");

  //GC electrons (production flag); the ions are always full orbit (Lapenta2017)
  ElectronGC=(P.electron_model=="GC");
#if _PIC_GYROKINETIC_MODEL_MODE_ == _PIC_MODE_ON_
  for (int s=0;s<PIC::nTotalSpecies;s++) PIC::GYROKINETIC::SetGuidingCenterSpecies(s,(s==iElectron) && ElectronGC);
  if (PIC::GYROKINETIC::IsGuidingCenterSpecies(iElectron)!=ElectronGC || PIC::GYROKINETIC::IsGuidingCenterSpecies(iIon))
    Fatal(__LINE__,"GC species flags were not set as declared");

  //Phase-1 polarization switch (PHASE1_DESIGN.md section 6); read by both the deposit and the GC push
  PIC::GYROKINETIC::Implicit::PolarizationEnabled=(P.polarization=="on");

  //GC species with ECSIM are blocked by the production run-time guard (proposal D1) until the Phase-1
  //gates are qualified; this verification test opts in explicitly (the guard prints its warning once)
  if (ElectronGC) PIC::FieldSolver::Electromagnetic::ECSIM::AllowExperimentalGuidingCenterCoupling=true;
#else
  if (ElectronGC) Fatal(__LINE__,"GC electrons requested but _PIC_GYROKINETIC_MODEL_MODE_ is OFF");
#endif

  PIC::ParticleWeightTimeStep::LocalTimeStep=LocalTimeStep;
  PIC::ParticleWeightTimeStep::initTimeStep();

  PIC::BC::ExternalBoundary::Periodic::InitBlockPairTable();

  //particle weight w = n h^3 / ppc (n = declared number density of each species)
  const double Nppc=(double)P.ppc[0]*P.ppc[1]*P.ppc[2];
  PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(iElectron,P.number_density*h*h*h/Nppc);
  PIC::ParticleWeightTimeStep::SetGlobalParticleWeight(iIon,P.number_density*h*h*h/Nppc);

  PIC::DomainBlockDecomposition::UpdateBlockTable();
  PIC::BC::ExternalBoundary::UpdateData();

  CheckMesh();

  if (PIC::ParticleWeightTimeStep::GlobalTimeStep[0]!=P.dt) Fatal(__LINE__,"the global time step differs from the declared dt");

  PIC::FieldSolver::Electromagnetic::ECSIM::SetIC=SetIC;
  PIC::FieldSolver::Electromagnetic::ECSIM::Init_IC();

  ConfigureSolver();

  PIC::BC::ExternalBoundary::UpdateData();

  for (int s=0;s<2;s++) nExpected[s]=(long int)P.cells[0]*P.cells[1]*P.cells[2]*(long int)Nppc;
  long int nInjected=PrepopulateDomain();
  if (nInjected!=nExpected[0]+nExpected[1]) Fatal(__LINE__,"unexpected number of injected particles");

  PIC::BC::ExternalBoundary::UpdateData();

  WriteManifest();

  if (PIC::ThisThread==0) {
    const int Nz=P.cells[2],Nc=P.ppc[2];
    fdiag=fopen("gcv06_diag.dat","w");
    fprof=fopen("gcv06_prof.dat","w");
    if (fdiag==NULL || fprof==NULL) Fatal(__LINE__,"cannot create the diagnostic files");

    fprintf(fdiag,"# GCV-06 diagnostics, case %s (code units of the %s build). Row n = state after n calls of PIC::TimeStep().\n",P.case_id.c_str(),P.unit_mode.c_str());
    fprintf(fdiag,"# columns: 1 n  2 t  3 sum_c|E_c|^2 (real corners)  4 sum_centres|B-B0|^2  5 sum_ion|v|^2  6 sum_electron|v|^2 (FO electrons)\n");
    fprintf(fdiag,"#  7 sum_GC|E_perp(X_p)|^2 (E^n trilinear at the GC position, b0=z)  8 sum_GC v_par^2\n");
    fprintf(fdiag,"#  9 N_electron 10 N_ion 11 particles in periodic ghost blocks 12 real corners\n");
    fprintf(fdiag,"# 13 max|E-<E>_plane| 14 max|B-<B>_plane| 15 max|v-<v>_plane| ions 16 same electrons\n");
    fprintf(fdiag,"# 17 max|E_z| 18 max|B_z-B0z| 19 max|v_z| (FO) 20 max|v_par| (GC)  21 TotalParticleEnergy 22 TotalWaveEnergy (ECSIM, info)\n");

    fprintf(fprof,"# GCV-06 x-y plane averages, case %s. Row: n, <E_x,E_y,E_z>(z_j) j=0..%d (corners, z_j=zmin+j h),\n",P.case_id.c_str(),Nz-1);
    fprintf(fprof,"#  <B-B0>(z_j+h/2) x,y,z j=0..%d, then for s=electron,ion, j=0..%d, c=0..%d: <v_x,v_y,v_z,v_par> of the particles with\n",Nz-1,Nz-1,Nc-1);
    fprintf(fprof,"#  floor((z-zmin)/h)=j and floor(frac*ppc_z)=c (GC: stored transport V and v_par; FO: v and 0), then the particle counts of those planes\n");

    if (P.definition=="v3") {
      fsolver=fopen("gcv06_solver.dat","w");
      if (fsolver==NULL) Fatal(__LINE__,"cannot create gcv06_solver.dat");
      fprintf(fsolver,"# GCV-06 v3 production solver report (ECSIM::LinearSolverReport after each PIC::TimeStep()), case %s\n",P.case_id.c_str());
      fprintf(fsolver,"# columns: 1 n  2 true relative residual |b-Ax|_2/|b|_2  3 GMRES calls (1+restarts)  4 GMRES iterations (total)  5 status (0 Converged, 1 NotConverged, 2 NonFinite, 3 NotRun)\n");
      fprintf(fsolver,"#  6 true relative residual after the first GMRES call  7 calls stopped at MaxIterPerCall  8 |b|_2 (code units of E_conv*E)  9 iSolve (0-based)\n");
    }
  }

  Diagnostics(0);

  for (int n=1;n<=P.n_steps;n++) {
    PIC::TimeStep();
    WriteSolverReport(n);

    //as in the existing periodic ECSIM drivers: refresh the periodic 'ghost' blocks
    PIC::BC::ExternalBoundary::UpdateData();

    Diagnostics(n);
  }

  if (PIC::ThisThread==0) {
    fprintf(fdiag,"# GCV06_COMPLETED %d\n",P.n_steps);
    fprintf(fprof,"# GCV06_COMPLETED %d\n",P.n_steps);
    fclose(fdiag);
    fclose(fprof);
    if (fsolver!=NULL) {
      fprintf(fsolver,"# GCV06_COMPLETED %d\n",P.n_steps);
      fclose(fsolver);
    }
    printf("GCV06: completed %d steps\n",P.n_steps);
  }

  MPI_Finalize();
  return EXIT_SUCCESS;
}
